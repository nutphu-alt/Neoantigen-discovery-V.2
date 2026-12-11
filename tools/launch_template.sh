#!/usr/bin/env bash
# Launch template for long runs (Linux; needs `nextflow`, Java and python3 on PATH).
# Copy into a new run folder as launch.sh, set the lines under "EDIT", and put a run.config beside it
# with any settings for this run (it may be empty).
#
# Starts Nextflow (always -resume, into the SAME dated results folder) and, beside it,
# tools/hollow_intermediates.py every 10 min:
#   params.keep_intermediates = false (default): frees the disk blocks of intermediate FASTQ / BAM
#       files once every task that reads them is done; after EXIT=0 a final pass frees the rest.
#       Size + mtime are kept, so -resume of finished tasks still works.
#   params.keep_intermediates = true: frees nothing.
# Either way it stops Nextflow (SIGTERM, resumable) if the work disk or the results disk drops below
# MIN_FREE_GB. The keep_intermediates value is read from nextflow.config +
# run.config with `nextflow config`, so set it in one of those files (run.config for one run).
#
# usage: bash launch.sh            start, or resume, the run
#        bash launch.sh preview    check the workflow wiring only (nextflow -preview, runs nothing)
#        bash launch.sh new        start a NEW dated results folder (today's date)
# Logs:  ./run.stdout, ./.nextflow.log, ./hollow.log
set -euo pipefail

# --- EDIT for each run -------------------------------------------------------------------------
RUN=/path/to/run_folder                  # this folder (launch.sh, run.config, work/)
PIPE=/path/to/pipeline                   # the folder that holds main.nf
RAW=$PIPE/data/raw_reads                 # holds tumor_rna/ tumor_dna/ normal_dna/ (as in nextflow.config)
RESULTS_PREFIX=results_                  # must match params.outdir in nextflow.config (+ run date)
PROFILE=docker                           # docker | apptainer | singularity
MIN_FREE_GB=100
# ------------------------------------------------------------------------------------------------

export NXF_VER=26.04.6
export NXF_OPTS='-Xms1g -Xmx4g'
cd "$RUN"

[ "${1:-}" = "new" ] && rm -f run_date.txt
[ -s run_date.txt ] || date +%F > run_date.txt
RUN_DATE=$(cat run_date.txt)
OUTDIR=$PIPE/${RESULTS_PREFIX}$RUN_DATE                 # mode 3 results go to $OUTDIR/mode_3/

# Apptainer only: its temporary files go beside the run, because /tmp is often too small
if [ "$PROFILE" = "apptainer" ]; then
  export APPTAINER_TMPDIR="$RUN/apptainer_tmp"
  mkdir -p "$APPTAINER_TMPDIR"
fi

ARGS=(run "$PIPE/main.nf" -profile "$PROFILE" -c "$RUN/run.config" -w "$RUN/work" --mode 3 --run_date "$RUN_DATE")

if [ "${1:-}" = "preview" ]; then
  nextflow "${ARGS[@]}" -preview
  exit $?
fi

# effective params (nextflow.config + run.config); stop rather than guess if they cannot be read
CFG=$(nextflow -c "$RUN/run.config" config "$PIPE" -flat -profile "$PROFILE")
param() { printf '%s\n' "$CFG" | sed -n "s/^params\.$1 = //p" | tr -d "'\" " | tr '[:upper:]' '[:lower:]'; }
KEEP=$(param keep_intermediates)
SPECIES=$(param species)
case "$KEEP" in
  true)  KEEP_ARG=(--keep) ;;
  false) KEEP_ARG=() ;;
  *)     echo "ERROR: params.keep_intermediates must be true or false (got '$KEEP')" >&2; exit 1 ;;
esac
HUMAN_ARG=(); [ "$SPECIES" = "homo_sapiens" ] && HUMAN_ARG=(--human)    # Sequenza steps run for human only

# sample ids from the read folders (same globs as nextflow.config)
ids() { ls "$RAW/$1" | sed -n 's/_1\.fastq\.gz$//p' | sort | tr '\n' ' '; }
# shellcheck disable=SC2046
HOLLOW=(python3 "$PIPE/tools/hollow_intermediates.py" --work "$RUN/work"
        --trace "$OUTDIR/mode_3/pipeline_info/trace.txt" "${HUMAN_ARG[@]}" "${KEEP_ARG[@]}"
        --rna $(ids tumor_rna) --dna-tumor $(ids tumor_dna) --dna-normal $(ids normal_dna)
        --log "$RUN/hollow.log" --outdir-fs "$PIPE" --min-free-gb "$MIN_FREE_GB")

echo "run $(basename "$RUN"), results folder date $RUN_DATE, keep_intermediates=$KEEP -- log: $RUN/run.stdout"
set +e
nextflow "${ARGS[@]}" -resume > "$RUN/run.stdout" 2>&1 &
NF_PID=$!
echo "$NF_PID" > "$RUN/nextflow.pid"
echo "$(date '+%F %T') launch: nextflow pid $NF_PID, date $RUN_DATE, keep_intermediates=$KEEP" >> "$RUN/hollow.log"

( while kill -0 "$NF_PID" 2>/dev/null; do
    "${HOLLOW[@]}" --stop-pid "$NF_PID" || echo "$(date '+%F %T') ERROR hollow pass failed" >> "$RUN/hollow.log"
    sleep 600
  done ) &
LOOP_PID=$!

wait "$NF_PID"
EXIT=$?
kill "$LOOP_PID" 2>/dev/null
wait "$LOOP_PID" 2>/dev/null
echo "EXIT=$EXIT $(date)" >> "$RUN/run.stdout"

if [ "$EXIT" -eq 0 ]; then
  "${HOLLOW[@]}"            # last rule pass (with --keep: status line only)
  "${HOLLOW[@]}" --final    # every remaining FASTQ / SAM / BAM / BAI in ./work (with --keep: nothing)
fi
rm -f "$RUN/nextflow.pid"
