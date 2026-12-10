#!/usr/bin/env Rscript

# Cross-branch comparison tables. Base R only.
#
# Usage: compare_branches.R        (no arguments; run in a directory holding the inputs)
#
# Inputs, found by file name in the working directory:
#   <branch>_consensus_callers.tsv                    one per branch, from consensus_callers:
#                                                     CHROM POS REF ALT n_callers callers consensus
#   <sample>_vs_normal_<caller>_snp.vcf.gz            Mutect2      (caller = mutect2)
#   <sample>_vs_normal_<caller>_pass_snp.vcf.gz       Strelka2, DeepSomatic, NeuSomatic, MuSE
#
# Outputs
#   caller_pass_counts.tsv        one row per tumour sample, one column per caller: PASS SNVs
#   branch_summary.tsv            per branch: sites every caller agrees on, sites with a
#                                 majority only, and the total
#   branch_site_matrix.tsv        one row per site seen in any branch; one column per branch
#                                 holding "3-of-3", "2-of-3" or "-" (not in that branch)
#   branch_overlap_unanimous.tsv  branch x branch counts of shared unanimous sites
#                                 (diagonal = the branch's own count)
#   branch_overlap_voted.tsv      the same for all voted sites
#
# These are counts for a first look. Nothing is scored against a truth set.

write_tsv <- function(x, path) {
  write.table(x, file = path, sep = "\t", quote = FALSE, row.names = FALSE, col.names = TRUE)
}

# ---------------------------------------------------------------- per-caller PASS counts
vcfs <- sort(list.files(pattern = "_vs_normal_[A-Za-z0-9]+_(pass_)?snp\\.vcf\\.gz$"))
if (length(vcfs) == 0L) {
  stop("No per-caller VCFs (<sample>_vs_normal_<caller>_[pass_]snp.vcf.gz) found", call. = FALSE)
}
count_records <- function(path) {
  con <- gzfile(path, open = "rt")
  on.exit(close(con))
  n <- 0L
  repeat {
    chunk <- readLines(con, n = 50000L, warn = FALSE)
    if (length(chunk) == 0L) break
    n <- n + sum(!startsWith(chunk, "#") & nzchar(chunk))
  }
  n
}
vcf_sample <- sub("_vs_normal_[A-Za-z0-9]+_(pass_)?snp\\.vcf\\.gz$", "", vcfs)
vcf_caller <- sub("^.*_vs_normal_([A-Za-z0-9]+)_(pass_)?snp\\.vcf\\.gz$", "\\1", vcfs)
vcf_n      <- vapply(vcfs, count_records, integer(1))

callers <- unique(vcf_caller)
first   <- c("mutect2", "strelka")                       # shared callers first, then the rest
callers <- c(intersect(first, callers), sort(setdiff(callers, first)))
samples <- sort(unique(vcf_sample))
pass <- data.frame(sample = samples, stringsAsFactors = FALSE)
for (cl in callers) {
  hit <- match(paste(samples, cl), paste(vcf_sample, vcf_caller))
  pass[[cl]] <- ifelse(is.na(hit), NA_integer_, vcf_n[hit])
}
write_tsv(pass, "caller_pass_counts.tsv")

# ---------------------------------------------------------------- per-branch consensus
tabs <- sort(list.files(pattern = "_consensus_callers\\.tsv$"))
if (length(tabs) == 0L) {
  stop("No <branch>_consensus_callers.tsv files found", call. = FALSE)
}
branches <- sub("_consensus_callers\\.tsv$", "", tabs)

read_branch <- function(path) {
  d <- read.delim(path, header = TRUE, check.names = FALSE, stringsAsFactors = FALSE,
                  colClasses = "character")
  need <- c("CHROM", "POS", "REF", "ALT", "consensus")
  if (!all(need %in% names(d))) {
    stop(sprintf("%s is missing column(s): %s", path,
                 paste(setdiff(need, names(d)), collapse = ", ")), call. = FALSE)
  }
  d$key <- paste(d$CHROM, d$POS, d$REF, d$ALT, sep = ":")[seq_len(nrow(d))]
  # unanimous = "N-of-N"
  got  <- sub("-of-.*$", "", d$consensus)
  outof <- sub("^.*-of-", "", d$consensus)
  d$unanimous <- (got == outof)[seq_len(nrow(d))]
  d
}
sites <- lapply(tabs, read_branch)
names(sites) <- branches

summary_tab <- data.frame(
  branch               = branches,
  sites_unanimous      = vapply(sites, function(d) sum(d$unanimous), integer(1)),
  sites_majority_only  = vapply(sites, function(d) sum(!d$unanimous), integer(1)),
  sites_total          = vapply(sites, nrow, integer(1)),
  stringsAsFactors = FALSE
)
write_tsv(summary_tab, "branch_summary.tsv")

# site x branch matrix
all_sites <- do.call(rbind, lapply(sites, function(d) d[, c("CHROM", "POS", "REF", "ALT", "key"), drop = FALSE]))
all_sites <- all_sites[!duplicated(all_sites$key), , drop = FALSE]
if (nrow(all_sites) > 0L) {
  all_sites <- all_sites[order(all_sites$CHROM, as.numeric(all_sites$POS), all_sites$ALT), , drop = FALSE]
}
matrix_tab <- all_sites[, c("CHROM", "POS", "REF", "ALT"), drop = FALSE]
for (b in branches) {
  d <- sites[[b]]
  i <- match(all_sites$key, d$key)
  matrix_tab[[b]] <- ifelse(is.na(i), "-", d$consensus[i])[seq_len(nrow(all_sites))]
}
n_un <- rep(0L, nrow(all_sites)); n_any <- rep(0L, nrow(all_sites))
for (b in branches) {
  d <- sites[[b]]
  n_un  <- n_un  + as.integer(all_sites$key %in% d$key[d$unanimous])
  n_any <- n_any + as.integer(all_sites$key %in% d$key)
}
matrix_tab$branches_unanimous <- n_un
matrix_tab$branches_voted     <- n_any
rownames(matrix_tab) <- NULL
write_tsv(matrix_tab, "branch_site_matrix.tsv")

# branch x branch overlap
overlap <- function(pick) {
  sets <- lapply(sites, pick)
  m <- matrix(0L, nrow = length(branches), ncol = length(branches), dimnames = list(branches, branches))
  for (a in branches) for (b in branches) m[a, b] <- length(intersect(sets[[a]], sets[[b]]))
  data.frame(branch = branches, m, check.names = FALSE, stringsAsFactors = FALSE)
}
write_tsv(overlap(function(d) d$key[d$unanimous]), "branch_overlap_unanimous.tsv")
write_tsv(overlap(function(d) d$key), "branch_overlap_voted.tsv")

cat(sprintf("compare_branches: %d branch(es), %d site(s) in any branch, %d caller VCF(s)\n",
            length(branches), nrow(all_sites), length(vcfs)))
