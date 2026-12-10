#!/usr/bin/env python3
"""Gene-level TPM table from Salmon quant.sf files.

Usage: salmon_tpm.py <tx2gene.tsv> <tpm_threshold> <all_genes.csv> <expressed_genes.csv> <quant_dir> [<quant_dir> ...]

  tx2gene.tsv   transcript_id <TAB> gene_id <TAB> gene_name   (salmon_reference)
  quant_dir     Salmon output folder named by sample id, holding quant.sf (and lib_format_counts.json)

Gene TPM = sum of the gene's transcript TPMs (tximport summarizeToGene, abundance), grouped by
gene_name (gene_id when a transcript has no gene_name). Output columns:
gene_symbol, Length, TPM_<sample> (samples sorted by id), mean_TPM. Length = TPM-weighted mean effective length per sample (tximport's length; plain mean
of the effective lengths when the gene's TPM is 0), averaged over samples.
Expressed = mean_TPM >= tpm_threshold (a threshold <= 0 keeps every gene).
Stops if a quant.sf transcript is missing from tx2gene, or a sample's TPM does not sum to ~1e6.
"""
import csv, json, os, sys


def die(msg):
    sys.exit(f"salmon_tpm: ERROR: {msg}")


def main(argv):
    if len(argv) < 6:
        die("usage: salmon_tpm.py <tx2gene.tsv> <tpm_threshold> <all.csv> <expressed.csv> <quant_dir>...")
    tx2gene_path, thr_s, out_all, out_expr = argv[1:5]
    dirs = sorted(argv[5:], key=lambda d: os.path.basename(d.rstrip('/')))
    try:
        threshold = float(thr_s)
    except ValueError:
        die(f"tpm_threshold is not numeric: '{thr_s}'")

    tx_gene, genes = {}, []          # transcript -> gene key; genes in first-seen (GTF) order
    seen = set()
    with open(tx2gene_path) as f:
        for line in f:
            p = line.rstrip('\n').split('\t')
            if len(p) < 2 or not p[0]:
                continue
            key = p[2] if len(p) > 2 and p[2] else p[1]
            tx_gene[p[0]] = key
            if key not in seen:
                seen.add(key); genes.append(key)
    if not tx_gene:
        die(f"{tx2gene_path} is empty")

    samples, tpm, length = [], [], []
    for d in dirs:
        sid = os.path.basename(d.rstrip('/'))
        qf = os.path.join(d, 'quant.sf')
        if not os.path.isfile(qf):
            die(f"{qf} not found")
        g_tpm, g_wlen, g_len, g_n = {}, {}, {}, {}
        missing, total = 0, 0.0
        with open(qf) as f:
            head = f.readline().rstrip('\n').split('\t')
            try:
                i_name, i_eff, i_tpm = head.index('Name'), head.index('EffectiveLength'), head.index('TPM')
            except ValueError:
                die(f"{qf}: unexpected header {head}")
            for line in f:
                p = line.rstrip('\n').split('\t')
                g = tx_gene.get(p[i_name])
                if g is None:
                    missing += 1
                    continue
                t, el = float(p[i_tpm]), float(p[i_eff])
                total += t
                g_tpm[g] = g_tpm.get(g, 0.0) + t
                g_wlen[g] = g_wlen.get(g, 0.0) + t * el
                g_len[g] = g_len.get(g, 0.0) + el
                g_n[g] = g_n.get(g, 0) + 1
        if missing:
            die(f"{sid}: {missing} transcript(s) in quant.sf are not in {tx2gene_path} -- different GTFs?")
        if abs(total - 1e6) > 1.0:
            die(f"{sid}: transcript TPMs sum to {total:.1f}, not 1e6")
        lens = {g: (g_wlen[g] / g_tpm[g]) if g_tpm[g] > 0 else (g_len[g] / g_n[g]) for g in g_n}
        samples.append(sid); tpm.append(g_tpm); length.append(lens)

        lf = os.path.join(d, 'lib_format_counts.json')
        if os.path.isfile(lf) and os.path.getsize(lf) > 0:
            with open(lf) as fh:
                info = json.load(fh)
            ratio = info.get('compatible_fragment_ratio')
            print(f"salmon_tpm: {sid}: library type {info.get('expected_format', '?')}, "
                  f"compatible fragment ratio {ratio}, assigned fragments {info.get('num_assigned_fragments', '?')}")
            if isinstance(ratio, (int, float)) and ratio < 0.8:
                print(f"salmon_tpm: WARNING: {sid}: only {ratio:.1%} of fragments fit library type "
                      f"{info.get('expected_format')} -- check params.salmon_libtype", file=sys.stderr)

    header = ['gene_symbol', 'Length'] + [f'TPM_{s}' for s in samples] + ['mean_TPM']
    rows, n_expr = [], 0
    for g in genes:
        vals = [tp.get(g, 0.0) for tp in tpm]
        ls = [l[g] for l in length if g in l]
        mean = sum(vals) / len(vals)
        rows.append([g, (sum(ls) / len(ls)) if ls else 0.0] + vals + [mean])
    for path, keep in ((out_all, lambda r: True), (out_expr, lambda r: r[-1] >= threshold)):
        with open(path, 'w', newline='') as f:
            w = csv.writer(f, quoting=csv.QUOTE_NONNUMERIC)
            w.writerow(header)
            for r in rows:
                if keep(r):
                    w.writerow(r)
                    if path == out_expr:
                        n_expr += 1
    print(f"salmon_tpm: {len(rows)} genes x {len(samples)} sample(s); {n_expr} pass mean_TPM >= {thr_s}")


if __name__ == '__main__':
    main(sys.argv)
