#!/usr/bin/env Rscript
# Sequenza fit for ONE tumour DNA replicate (human samples only; see main.nf).
#
# Usage: run_sequenza.R <small.seqz.gz> <sample_id> <cores>
#
# Fits every chromosome in the seqz file. Which chromosomes those are (autosomes
# only) is decided once, upstream, in modules/sequenza/sequenza_seqz.nf.
#
# Writes (Sequenza's own sequenza.results output, prefixed with <sample_id>_):
#   <id>_confints_CP.txt          purity ("cellularity") and ploidy: row 2 is the
#                                 point estimate used downstream, rows 1/3 the bounds
#   <id>_segments.txt             per segment: chromosome, start.pos, end.pos, CNt
#                                 (total copies), A (major), B (minor), ...
#   <id>_alternative_solutions.txt other purity/ploidy fits, best first -- ploidy is
#                                 Sequenza's known weak point, so check these when
#                                 the two replicates disagree
#   plus Sequenza's PDF plots
#
# Runs in sequenza_r_env.yaml (R 3.6 + iotools 0.2-5): see that file for why.
#
# Note on `assembly`: sequenza.extract passes it to the copynumber package only to
# split chromosome arms at the centromere during segmentation. copynumber knows
# hg16-hg19 only, so the default "hg19" is kept for GRCh38 too: the p/q split then
# falls a few Mb off near centromeres, where there are no exons.

args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 3L) {
  stop("Usage: run_sequenza.R <small.seqz.gz> <sample_id> <cores>", call. = FALSE)
}
seqz_file <- args[1]
sample_id <- args[2]
cores     <- suppressWarnings(as.integer(args[3]))
if (is.na(cores) || cores < 1L) cores <- 1L

suppressPackageStartupMessages(library(sequenza))

ext  <- sequenza.extract(seqz_file, verbose = FALSE)
chrs <- names(ext$ratio)        # the autosomes sequenza_seqz put in the file
if (length(chrs) == 0L) {
  stop(sprintf("no chromosome with data in %s", seqz_file), call. = FALSE)
}
cat(sprintf("run_sequenza: %s -- %d chromosome(s): %s\n",
            sample_id, length(chrs), paste(chrs, collapse = " ")))

cp <- sequenza.fit(ext, chromosome.list = chrs, mc.cores = cores)
sequenza.results(sequenza.extract = ext, cp.table = cp, sample.id = sample_id,
                 out.dir = ".", chromosome.list = chrs)

ci <- read.delim(sprintf("%s_confints_CP.txt", sample_id))
cat(sprintf("run_sequenza: %s purity %.2f, ploidy %.1f\n",
            sample_id, ci$cellularity[2], ci$ploidy.estimate[2]))
