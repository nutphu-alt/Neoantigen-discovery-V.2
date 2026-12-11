#!/usr/bin/env python3
"""
hollow_intermediates.py -- free the disk space of the pipeline's intermediate FASTQ / BAM files
WHILE a run is going.

Nextflow keeps every task's outputs in the work dir until the run is deleted, which can
reach several TB for a large run. This script runs every few minutes next to Nextflow (launch.sh starts it) and, once
EVERY task that reads a file has finished, "hollows" that file:

    fallocate --punch-hole over the whole file, then the old modification time is restored.

The file keeps its name, its apparent size and its mtime, but uses no disk blocks. Nextflow's
-resume compares exactly path + size + mtime of task inputs, and only checks that a cached task's
outputs exist -- so finished tasks stay cached. A task that would have to READ a hollowed file
again (only if its own code or inputs changed) gets zeros and fails loudly: every hollowed file is
gzip / BGZF (FASTQ.gz, BAM, BAI), which no tool accepts as all-zero bytes.

Safety rules
  * only regular files are touched -- never symlinks, so the raw reads (staged into trim_reads
    as symlinks) and storeDir caches can never be reached;
  * only files whose real path lies inside --work;
  * only in task dirs whose .exitcode is 0;
  * a producer's files are hollowed only when ALL of its consumer tasks appear in trace.txt as
    COMPLETED or CACHED (a consumer not yet in the trace = not done).

--final (after the run ended with exit 0): hollow every FASTQ / SAM / BAM / BAI in every
successful task dir of --work, whatever the rules say.

--min-free-gb / --stop-pid: if the work disk or the results disk (outdir) has less free space
than this, Nextflow is stopped with SIGTERM (it can be resumed) instead of letting the disk fill.

--keep (set by the launch script when params.keep_intermediates = true): hollow
nothing, not even with --final; only the disk guard and the status line run.
"""
import argparse
import csv
import glob
import os
import shutil
import signal
import stat
import subprocess
import sys
import time

DONE = {"COMPLETED", "CACHED"}
BRANCHES = ["P1_deepsomatic_rna_dna", "P2_neusomatic_rna_dna", "P3_muse_rna_dna",
            "P4_deepsomatic_dna_only", "P5_neusomatic_dna_only", "P6_muse_dna_only"]
FASTQ = (".fastq.gz", ".fq.gz", ".fastq", ".fq")
BAM = (".bam", ".bai", ".sam", ".cram", ".crai")
KEEP_SCRATCH = (".vcf", ".vcf.gz", ".tbi", ".csi", ".idx", ".log", ".txt", ".json", ".html")
SCRATCH_MIN_BYTES = 50 * 1024 ** 2


class HollowError(Exception):
    """A file could not be hollowed safely; stop hollowing, keep the disk guard."""


def log(fh, msg):
    line = f"{time.strftime('%Y-%m-%d %H:%M:%S')} {msg}"
    print(line, file=fh, flush=True)


def read_trace(path):
    """(process, tag) -> list of rows. Missing / half-written trace -> empty."""
    idx = {}
    if not os.path.exists(path):
        return idx
    with open(path, newline="") as f:
        for row in csv.DictReader(f, delimiter="\t"):
            if not row.get("process") or not row.get("hash"):
                continue
            proc = row["process"].split(":")[-1]          # strip workflow prefixes, if any
            idx.setdefault((proc, row.get("tag", "")), []).append(row)
    return idx


def done(idx, proc, tag):
    return any(r.get("status") in DONE for r in idx.get((proc, tag), []))


def task_dir(work, row):
    """Work dir of a trace row: <work>/<ab>/<cdef12...> with .exitcode 0, unique, else None."""
    h = row["hash"]
    if "/" not in h:
        return None
    a, b = h.split("/", 1)
    good = []
    for d in glob.glob(os.path.join(work, a, b + "*")):
        try:
            with open(os.path.join(d, ".exitcode")) as f:
                if f.read().strip() == "0":
                    good.append(d)
        except OSError:
            pass
    return good[0] if len(good) == 1 else None


def done_dir(work, idx, proc, tag):
    for r in idx.get((proc, tag), []):
        if r.get("status") in DONE:
            d = task_dir(work, r)
            if d:
                return d
    return None


def hollow_file(path, work_real, dry, fh):
    """Punch out every block of one regular file; keep size and mtime. Returns bytes freed."""
    try:
        st = os.lstat(path)
    except OSError:
        return 0
    # < 1 MiB allocated = already hollow (ext4 keeps a few extent-tree blocks) or too small to matter
    if not stat.S_ISREG(st.st_mode) or st.st_size == 0 or st.st_blocks * 512 < 1024 * 1024:
        return 0
    real = os.path.realpath(path)
    if not real.startswith(work_real + os.sep):
        log(fh, f"SKIP outside work dir: {path}")
        return 0
    freed = st.st_blocks * 512
    if dry:
        log(fh, f"DRY   {freed / 1024**3:8.2f} GB  {path}")
        return freed
    # A failure raises HollowError: main() then stops hollowing for this pass but still runs
    # the disk guard (a filesystem without punch-hole support, e.g. NFS or WSL's /mnt/c, must
    # not switch off the low-disk stop).
    r = subprocess.run(["fallocate", "--punch-hole", "--offset", "0", "--length", str(st.st_size), path],
                       capture_output=True, text=True)
    if r.returncode != 0:
        raise HollowError(f"fallocate --punch-hole failed on {path}: {r.stderr.strip()} "
                          f"(does this filesystem support punch-hole?)")
    os.utime(path, ns=(st.st_atime_ns, st.st_mtime_ns), follow_symlinks=False)
    after = os.lstat(path)
    if after.st_size != st.st_size or after.st_mtime_ns != st.st_mtime_ns:
        raise HollowError(f"size/mtime changed: {path}")
    log(fh, f"HOLLOW {freed / 1024**3:8.2f} GB  {path}")
    return freed


def files_in(d, suffixes=None, scratch=False):
    """Regular files under task dir d (no symlink following). scratch = big non-result files."""
    out = []
    for root, dirs, names in os.walk(d, followlinks=False):
        for n in names:
            if n.startswith(".command") or n == ".exitcode":
                continue
            p = os.path.join(root, n)
            try:
                st = os.lstat(p)
            except OSError:
                continue
            if not stat.S_ISREG(st.st_mode):
                continue
            if scratch:
                if st.st_size >= SCRATCH_MIN_BYTES and not n.endswith(KEEP_SCRATCH):
                    out.append(p)
            elif n.endswith(suffixes):
                out.append(p)
    return out


def build_rules(rna, dna_t, dna_n, human):
    """[(producer (proc, tag), kind, [consumer (proc, tag), ...])] -- mirrors main.nf's wiring."""
    rules = []
    tumours = [("tumor_rna", s) for s in rna] + [("tumor_dna", s) for s in dna_t]
    pooled_users = [(c, f"{t}_{s}_vs_normal") for t, s in tumours
                    for c in ("strelka_somatic", "deepsomatic_call", "neusomatic_call", "muse_call")]
    seqz = [("sequenza_seqz", f"{s}_vs_normal") for s in dna_t] if human else []
    # recalibrated BAMs: read by every caller and by read_support (the last step), all branches
    recal_users = ([("read_support", b) for b in BRANCHES] + seqz + pooled_users
                   + [("gatk_mutect2", f"{t}_{s}_vs_normal") for t, s in tumours]
                   + [("merge_normal_bams", "normal_pooled")]
                   + [("calmd_rna", f"tumor_rna_{s}") for s in rna])

    for s in rna:
        k = f"tumor_rna_{s}"
        rules += [
            (("trim_reads", k),       FASTQ, [("star_align_reads", k), ("star_quant", k)]),
            (("star_align_reads", k), BAM,   [("remove_duplicate", k)]),
            (("star_quant", k),       BAM,   [("salmon_quant", s)]),
            (("remove_duplicate", k), BAM,   [("split_n_cigar", k), ("apply_bqsr_rna", k)]),
            (("split_n_cigar", k),    BAM,   [("BQSR", k)]),
            (("calmd_rna", k),        BAM,   [("neusomatic_call", f"{k}_vs_normal")]),
            (("apply_bqsr_rna", k),   BAM,   [("muse_call", f"{k}_vs_normal")]),
            (("BQSR", k),             BAM,   recal_users),
        ]
    for t, ids, aligner in (("tumor_dna", dna_t, "bwa_tumor"), ("normal_dna", dna_n, "bwa_normal")):
        for s in ids:
            k = f"{t}_{s}"
            rules += [
                (("trim_reads", k),       FASTQ, [(aligner, k)]),
                ((aligner, k),            BAM,   [("remove_duplicate", k)]),
                (("remove_duplicate", k), BAM,   [("BQSR", k)]),
                (("BQSR", k),             BAM,   recal_users),
            ]
    rules.append((("merge_normal_bams", "normal_pooled"), BAM, pooled_users + seqz))
    # callers' own scratch (DeepSomatic examples, NeuSomatic candidates): not task outputs
    for t, s in tumours:
        for c in ("deepsomatic_call", "neusomatic_call"):
            rules.append(((c, f"{t}_{s}_vs_normal"), "scratch", []))
    return rules


def disk_guard(args, fh):
    low = []
    for p in (args.work, args.outdir_fs):
        if p and os.path.exists(p):
            free_gb = shutil.disk_usage(p).free / 1024 ** 3
            if free_gb < args.min_free_gb:
                low.append(f"{p} {free_gb:.0f} GB free")
    if low:
        log(fh, "ALERT low disk: " + "; ".join(low))
        if args.stop_pid and not args.dry_run:
            try:
                os.kill(args.stop_pid, signal.SIGTERM)
                log(fh, f"ALERT sent SIGTERM to Nextflow pid {args.stop_pid} -- resume with launch.sh after freeing space")
            except ProcessLookupError:
                pass
        return False
    return True


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--work", required=True)
    ap.add_argument("--trace", required=True)
    ap.add_argument("--rna", nargs="*", default=[])
    ap.add_argument("--dna-tumor", nargs="*", default=[])
    ap.add_argument("--dna-normal", nargs="*", default=[])
    ap.add_argument("--human", action="store_true", help="Sequenza runs (species Homo_sapiens)")
    ap.add_argument("--final", action="store_true", help="hollow every FASTQ/BAM in every successful task dir")
    ap.add_argument("--dry-run", action="store_true")
    ap.add_argument("--keep", action="store_true",
                    help="params.keep_intermediates = true: free nothing, only watch free disk space")
    ap.add_argument("--log", default="-")
    ap.add_argument("--min-free-gb", type=float, default=50)
    ap.add_argument("--outdir-fs", default=None, help="a path on the results disk, for the free-space check")
    ap.add_argument("--stop-pid", type=int, default=0)
    args = ap.parse_args()

    fh = sys.stdout if args.log == "-" else open(args.log, "a")
    work_real = os.path.realpath(args.work)
    total = 0

    failed = False
    try:
        if args.keep:
            pass                               # keep_intermediates = true: no file is touched
        elif args.final:
            for exitcode in glob.glob(os.path.join(work_real, "*", "*", ".exitcode")):
                d = os.path.dirname(exitcode)
                try:
                    with open(exitcode) as f:
                        if f.read().strip() != "0":
                            continue
                except OSError:
                    continue
                for p in files_in(d, FASTQ + BAM):
                    total += hollow_file(p, work_real, args.dry_run, fh)
            log(fh, f"FINAL pass: {total / 1024**3:.1f} GB freed")
        else:
            idx = read_trace(args.trace)
            for (proc, tag), kind, consumers in build_rules(args.rna, args.dna_tumor, args.dna_normal, args.human):
                d = done_dir(work_real, idx, proc, tag)
                if not d:
                    continue
                if not all(done(idx, cp, ct) for cp, ct in consumers):
                    continue
                paths = files_in(d, scratch=True) if kind == "scratch" else files_in(d, kind)
                for p in paths:
                    total += hollow_file(p, work_real, args.dry_run, fh)
            if total:
                log(fh, f"pass: {total / 1024**3:.1f} GB freed")
    except (HollowError, OSError) as e:
        failed = True
        log(fh, f"ERROR {e} -- hollowing stopped for this pass ({total / 1024**3:.1f} GB freed); the disk guard still runs")

    ok = disk_guard(args, fh)
    # work dir may not exist yet in the first second after launch: measure its parent then
    free = shutil.disk_usage(work_real if os.path.exists(work_real) else os.path.dirname(work_real)).free / 1024 ** 3
    log(fh, f"status: work disk free {free:.0f} GB" + (" (keep_intermediates: nothing freed)" if args.keep else "")
        + ("" if ok else " (LOW)"))
    if failed:
        sys.exit(2)


if __name__ == "__main__":
    main()
