#!/usr/bin/env Rscript

# Join VEP variant annotation to cohort gene expression, on gene symbol.
#
# Usage: merge_annotation.R <vep.txt> <expressed_genes.csv> <out.csv> <out_by_variant.csv>
#                           <allele_depths.tsv> <sample_types.tsv>
#                           <tumor_purity> <clonal_pvalue> <clonal_min_depth>
#                           <consensus_callers.tsv> <keep_unmatched: true|false>
#                           <sequenza_confints|none> <sequenza_segments|none>
#
# Caller vote and expression filter:
#   consensus_callers.tsv  from the consensus_callers process: which callers called each
#                          site. Adds the Consensus ("3-of-3" / "2-of-3") and Callers
#                          columns to BOTH output tables.
#   keep_unmatched         true when params.tpm_threshold <= 0 (no expression filter):
#                          variants whose gene symbol has no row in the expression table
#                          are kept with NA in the TPM columns instead of being dropped.
#
#   ... <sequenza_confints> <sequenza_segments>      (always the LAST two arguments)
#
# sequenza_confints / sequenza_segments: comma-separated lists of
# Sequenza's <id>_confints_CP.txt and <id>_segments.txt, one per tumour DNA
# replicate, or "none" when Sequenza did not run (mouse samples). With Sequenza,
# Clonal uses each replicate's purity and copy number instead of tumor_purity / 2.
#
# allele_depths.tsv / sample_types.tsv come from the read_support process
# (bcftools mpileup at the consensus sites over every recalibrated BAM) and feed
# the read-support columns of out_by_variant.csv; see add_read_support().
#
# Outputs
#   out.csv             one row per variant per TRANSCRIPT (VEP's own granularity) --
#                       the full record, and what a later pMHC prediction step needs,
#                       because isoforms can put the mutation at different protein
#                       positions with different flanking residues
#   out_by_variant.csv  one row per variant per GENE, for reading and
#                       ranking (see collapse_by_variant())
#
# The expression table is salmon_tpm.py's expressed-genes output: one row per
# gene symbol, already filtered to mean_TPM >= params.tpm_threshold.

args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 13L) {
  stop(paste("Usage: merge_annotation.R <vep.txt> <expressed_genes.csv> <out.csv> <out_by_variant.csv>",
             "<allele_depths.tsv> <sample_types.tsv> <tumor_purity> <clonal_pvalue> <clonal_min_depth>",
             "<consensus_callers.tsv> <keep_unmatched: true|false>",
             "<sequenza_confints|none> <sequenza_segments|none>"),
       call. = FALSE)
}
vep_file     <- args[1]
expr_file    <- args[2]
out_csv      <- args[3]
out_by_var   <- args[4]
depth_file   <- args[5]
types_file   <- args[6]
tumor_purity <- suppressWarnings(as.numeric(args[7]))
clonal_alpha <- suppressWarnings(as.numeric(args[8]))
clonal_min_n <- suppressWarnings(as.numeric(args[9]))
consensus_file <- args[10]
if (!args[11] %in% c("true", "false")) {
  stop(sprintf("keep_unmatched must be 'true' or 'false': '%s'", args[11]), call. = FALSE)
}
keep_unmatched <- args[11] == "true"
if (is.na(tumor_purity) || tumor_purity <= 0 || tumor_purity > 1) {
  stop(sprintf("tumor_purity must be a number in (0, 1]: '%s'", args[7]), call. = FALSE)
}
if (is.na(clonal_alpha) || clonal_alpha <= 0 || clonal_alpha >= 1) {
  stop(sprintf("clonal_pvalue must be a number in (0, 1): '%s'", args[8]), call. = FALSE)
}
if (is.na(clonal_min_n) || clonal_min_n < 0) {
  stop(sprintf("clonal_min_depth must be a non-negative number: '%s'", args[9]), call. = FALSE)
}
seqz_cp_arg  <- args[length(args) - 1L]     # Sequenza: always the last two arguments
seqz_seg_arg <- args[length(args)]

# A VEP --tab file starts with many '##' metadata lines and then a header line
# beginning with a single '#'. read.delim(header=TRUE) took the FIRST '##' line
# as the header, so every column name was wrong. Find the real header instead.
read_vep_tab <- function(path) {
  lines <- readLines(path, warn = FALSE)
  if (length(lines) == 0L) stop("VEP output is empty", call. = FALSE)

  hdr <- which(grepl("^#[^#]", lines))
  if (length(hdr) == 0L) {
    stop("No VEP header line found (expected a line starting with a single '#')",
         call. = FALSE)
  }
  hdr <- hdr[1]

  body <- lines[hdr:length(lines)]
  if (length(body) < 2L) {
    # header but no records: return a correctly-shaped empty frame
    cols <- strsplit(sub("^#", "", body[1]), "\t", fixed = TRUE)[[1]]
    empty <- as.data.frame(
      setNames(replicate(length(cols), character(0), simplify = FALSE), cols),
      check.names = FALSE, stringsAsFactors = FALSE)
    return(empty)
  }

  # colClasses = "character": without it R guesses column types, and a
  # REF_ALLELE / Allele (or SYMBOL) column whose every value is "T" or "F" was read as
  # logical TRUE / FALSE -- REF_allele = TRUE, and an ALT of TRUE that no longer matched
  # the mpileup ALT, so the read-support columns came out 0. Every VEP column is text.
  df <- read.delim(text = paste(body, collapse = "\n"),
                   header = TRUE, check.names = FALSE, comment.char = "",
                   stringsAsFactors = FALSE, colClasses = "character")
  names(df)[1] <- sub("^#", "", names(df)[1])
  df
}

vep <- read_vep_tab(vep_file)
# gene_symbol forced to text for the same reason as read_vep_tab(): a
# symbol such as "T" must not become logical TRUE and miss the join. TPM columns stay numeric.
bm  <- read.csv(expr_file, header = TRUE, check.names = FALSE,
                stringsAsFactors = FALSE, colClasses = c(gene_symbol = "character"))

if (!"SYMBOL" %in% names(vep)) {
  stop(paste("VEP output has no SYMBOL column -- was vep run with --symbol?",
             "Columns present:", paste(names(vep), collapse = ", ")),
       call. = FALSE)
}
if (!"gene_symbol" %in% names(bm)) {
  stop("Expression table has no 'gene_symbol' column", call. = FALSE)
}

# Drop the positional coordinate columns if present. The old script used
# select(-1,-2,-3,-4,-5), which silently removed whichever five columns
# happened to come first.
drop_cols <- intersect(c("Chr", "Start", "End", "Strand", "Length"), names(bm))
if (length(drop_cols) > 0L) {
  bm <- bm[, setdiff(names(bm), drop_cols), drop = FALSE]
}

# keep_unmatched (no expression filter): a left join, so a variant whose
# SYMBOL has no expression row stays in the table with NA TPM. Otherwise an inner
# join.
merged <- merge(vep, bm, by.x = "SYMBOL", by.y = "gene_symbol", all.x = keep_unmatched, all.y = FALSE)

cat(sprintf(paste("merge_annotation: %d VEP record(s), %d expressed gene(s)",
                  "-> %d joined row(s)\n"),
            nrow(vep), nrow(bm), nrow(merged)))

if (keep_unmatched) {
  n_no_expr <- sum(!(vep$SYMBOL %in% bm$gene_symbol))
  if (n_no_expr > 0L) {
    message(sprintf(paste("%d VEP record(s) have a SYMBOL with no row in the expression table;",
                          "kept with NA TPM (keep_unmatched)."), n_no_expr))
  }
}

if (nrow(merged) == 0L) {
  # Not fatal, but it is almost always a sign of an identifier mismatch rather
  # than a genuinely empty result, so say so loudly.
  message("WARNING: no variant matched an expressed gene. ",
          "Check that VEP SYMBOL values and the GTF gene_name values use the ",
          "same nomenclature (both should come from Ensembl/GENCODE for one build).")
}

# The old script tested `merged_data$SYMBOL == merged_data$mgi_symbol` here.
# merge(by.y=) consumes the right-hand key, so mgi_symbol no longer existed:
# the comparison produced logical(0) and `if (all(matched))` was trivially
# TRUE. The check was a no-op and has been removed rather than repaired --
# merge() already guarantees the keys are equal.

n_multi <- sum(duplicated(merged$SYMBOL))
if (n_multi > 0L) {
  message(sprintf(paste("%d row(s) are repeat hits on a gene already seen;",
                        "expected -- VEP writes one row per variant per transcript,",
                        "and a gene may carry several variants."), n_multi))
}

# ---------------------------------------------------------------------------
# Caller vote. consensus_callers.tsv has one row per consensus site:
#   CHROM POS REF ALT n_callers callers consensus
# Matched on chromosome, position and ALT allele (SNVs, so VEP's Allele is the
# VCF ALT). A site missing from the table gives NA -- it should not happen,
# because VEP annotated exactly the sites in that table.
# ---------------------------------------------------------------------------
read_consensus <- function(path) {
  d <- read.delim(path, header = TRUE, check.names = FALSE, stringsAsFactors = FALSE,
                  colClasses = "character")
  need <- c("CHROM", "POS", "ALT", "callers", "consensus")
  if (!all(need %in% names(d))) {
    stop(sprintf("consensus table is missing column(s): %s",
                 paste(setdiff(need, names(d)), collapse = ", ")), call. = FALSE)
  }
  if (nrow(d) > 0L) {
    alts <- strsplit(d$ALT, ",", fixed = TRUE)          # one row per ALT allele
    d <- d[rep(seq_len(nrow(d)), lengths(alts)), , drop = FALSE]
    d$ALT <- unlist(alts)
  }
  d$key <- paste(d$CHROM, d$POS, d$ALT, sep = "|")[seq_len(nrow(d))]
  d
}
consensus_tab <- read_consensus(consensus_file)

add_consensus <- function(df, chrom, pos, alt) {
  if (nrow(df) == 0L) {
    df$Consensus <- character(0)
    df$Callers   <- character(0)
    return(df)
  }
  i <- match(paste(chrom, pos, alt, sep = "|"), consensus_tab$key)
  if (anyNA(i)) {
    message(sprintf("WARNING: %d row(s) have no entry in the consensus table (Consensus = NA)", sum(is.na(i))))
  }
  df$Consensus <- consensus_tab$consensus[i]
  df$Callers   <- consensus_tab$callers[i]
  df
}

vep_loc <- if ("Location" %in% names(merged)) as.character(merged$Location) else rep(NA_character_, nrow(merged))
vep_alt <- if ("Allele"   %in% names(merged)) as.character(merged$Allele)   else rep(NA_character_, nrow(merged))
merged_out <- add_consensus(merged,
                            sub(":.*$", "", vep_loc),
                            sub("-.*$", "", sub("^.*:", "", vep_loc)),
                            vep_alt)

write.csv(merged_out, file = out_csv, row.names = FALSE)

# ---------------------------------------------------------------------------
# One row per variant per gene.
#
# The representative transcript is chosen AFTER the missense filter, from the
# rows that are left:
#   1. PICK == 1        VEP --flag_pick_allele_gene (one per variant per gene;
#                       MANE > canonical > APPRIS > TSL > biotype > ...)
#   2. CANONICAL == YES if the picked transcript was not missense and so was
#                       filtered out
#   3. otherwise the most common protein change, first transcript
# VEP's --pick / --per_gene are NOT used: they choose before the missense
# filter, so a variant missense only on a non-canonical isoform would vanish.
# Other isoforms' protein changes are listed (other_protein_changes), because the
# peptide -- and so the epitope -- can differ between isoforms.
# ---------------------------------------------------------------------------
collapse_by_variant <- function(m) {
  # Column layout. Feature, cDNA/CDS/Protein
  # position, Codons, Amino_acids, Strand and CANONICAL describe the
  # REPRESENTATIVE transcript. REF_allele / ALT_allele are genomic (+ strand,
  # as in the VCF); Codons and Amino_acids are on the transcript strand, so for
  # a Strand -1 gene the codon change is the complement of REF>ALT.
  # TPM columns: one per RNA replicate, whatever their number, in natural order.
  tpm_cols <- grep("^TPM_", names(m), value = TRUE)
  if (length(tpm_cols)) {
    stem <- sub("[0-9]+$", "", tpm_cols)
    hit  <- regexpr("[0-9]+$", tpm_cols)
    num  <- rep(NA_real_, length(tpm_cols))
    num[hit > 0] <- as.numeric(regmatches(tpm_cols, hit))
    tpm_cols <- tpm_cols[order(stem, num, tpm_cols)]
  }
  out_cols <- c("SYMBOL", "Gene", "Feature", "Chromosome", "Position", "cDNA_position",
                "CDS_position", "Protein_position", "REF_allele", "ALT_allele",
                "Codons", "Amino_acids", "Strand", "CANONICAL",
                tpm_cols, "mean_TPM", "n_transcripts",
                "other_protein_changes", "NMD_flag", "representative_from")
  if (nrow(m) == 0L) {
    return(as.data.frame(setNames(replicate(length(out_cols), character(0), simplify = FALSE),
                                  out_cols), check.names = FALSE, stringsAsFactors = FALSE))
  }
  col <- function(df, name) if (name %in% names(df)) as.character(df[[name]]) else rep("-", nrow(df))
  prot <- ifelse(grepl("/", col(m, "Amino_acids")),
                 paste0(sub("/.*", "", col(m, "Amino_acids")),
                        col(m, "Protein_position"),
                        sub(".*/", "", col(m, "Amino_acids"))),
                 "-")
  # REF: VEP --show_ref_allele; fallback for older outputs: the "chr_pos_REF/ALT"
  # id VEP builds when the VCF ID is "."
  ref <- col(m, "REF_ALLELE")
  from_id <- ifelse(grepl("^.+_[0-9]+_[^_/]+/[^_/]+$", col(m, "Uploaded_variation")),
                    sub("^.+_[0-9]+_([^_/]+)/.*$", "\\1", col(m, "Uploaded_variation")), "-")
  ref <- ifelse(ref %in% c("-", "", NA), from_id, ref)
  loc <- col(m, "Location")                                   # chr19:5162857 or chr19:5162857-5162858
  key <- paste(col(m, "Uploaded_variation"), col(m, "Allele"), col(m, "Gene"), sep = "|")
  groups <- split(seq_len(nrow(m)), factor(key, levels = unique(key)))

  # Representative transcript, chosen AFTER the missense filter:
  # PICK == 1 (VEP --flag_pick_allele_gene) > CANONICAL == YES > most common protein change
  rows <- lapply(groups, function(i) {
    g  <- m[i, , drop = FALSE]
    gp <- prot[i]
    pick  <- which(col(g, "PICK") == "1")
    canon <- which(col(g, "CANONICAL") == "YES")
    if (length(pick)) {
      r <- pick[1];  from <- "PICK"
    } else if (length(canon)) {
      r <- canon[1]; from <- "CANONICAL"
    } else {
      r <- which(gp == names(sort(table(gp), decreasing = TRUE))[1])[1]; from <- "most_common"
    }
    k <- i[r]
    # Protein changes seen on OTHER isoforms (different position = different peptide)
    others <- setdiff(unique(gp), gp[r])
    # NMD_flag: is the mutant transcript a nonsense-mediated-decay target?
    #   representative  the representative transcript is NMD_transcript_variant
    #   other_isoforms  only some other transcripts are
    #   no              none are
    nmd <- grepl("NMD_transcript_variant", col(g, "Consequence"))
    nmd_flag <- if (nmd[r]) "representative" else if (any(nmd)) "other_isoforms" else "no"
    data.frame(
      SYMBOL           = col(m, "SYMBOL")[k],
      Gene             = col(m, "Gene")[k],
      Feature          = col(m, "Feature")[k],
      Chromosome       = sub(":.*$", "", loc[k]),
      Position         = sub("-.*$", "", sub("^.*:", "", loc[k])),
      cDNA_position    = col(m, "cDNA_position")[k],
      CDS_position     = col(m, "CDS_position")[k],
      Protein_position = col(m, "Protein_position")[k],
      REF_allele       = ref[k],
      ALT_allele       = col(m, "Allele")[k],
      Codons           = col(m, "Codons")[k],
      Amino_acids      = col(m, "Amino_acids")[k],
      Strand           = col(m, "STRAND")[k],
      CANONICAL        = col(m, "CANONICAL")[k],
      m[k, c(tpm_cols, "mean_TPM"), drop = FALSE],
      n_transcripts    = length(i),
      other_protein_changes = if (length(others)) paste(others, collapse = ";") else "-",
      NMD_flag         = nmd_flag,
      representative_from = from,
      check.names = FALSE, stringsAsFactors = FALSE, row.names = NULL)
  })
  out <- do.call(rbind, rows)[, out_cols, drop = FALSE]
  out <- out[order(-as.numeric(out$mean_TPM)), , drop = FALSE]   # most expressed first
  rownames(out) <- NULL
  out
}

# ---------------------------------------------------------------------------
# Read-support columns, inserted after n_transcripts:
#   DNA_ALT_reads     ALT reads summed over tumour DNA replicates
#   RNA_ALT_reads     ALT reads summed over tumour RNA replicates
#   DNA_VAF_mean      mean over tumour DNA replicates of ALT / depth
#   RNA_VAF_mean      the same over tumour RNA replicates
#   Clonal            clonal / subclonal / low_depth -- one-sided binomial test of the
#                     POOLED tumour DNA reads against the VAF a clonal mutation would have:
#                     subclonal if p < clonal_pvalue.
#                     * no Sequenza (mouse): expected VAF = tumor_purity / 2 (diploid)
#                     * Sequenza (human): per tumour DNA replicate, from ITS purity p and
#                       the copy number of the segment holding the site (CNt total, A major):
#                       expected VAF = p*m / (p*CNt + 2*(1-p)), m = mutant copies in 1..A
#                       that best fit the observed reads; replicates pooled, depth-weighted.
#                       Extra labels: no_cnv_data (site outside the fitted segments, e.g.
#                       chrX/chrY) and cnv_conflict (CNt = 0 but the mutation has reads).
# depth = every read mpileup counted at the site (REF + all ALTs); ALT = the
# consensus ALT only. Sample types come from sample_types.tsv (input folders).
# ---------------------------------------------------------------------------
read_allele_depths <- function(depth_path, types_path) {
  types <- read.delim(types_path, header = FALSE, col.names = c("sample", "type"),
                      stringsAsFactors = FALSE, colClasses = "character")
  lines <- readLines(depth_path, warn = FALSE)
  if (length(lines) < 2L) return(list(types = types, sites = NULL))   # header only: no covered site
  d <- read.delim(text = paste(lines, collapse = "\n"), header = TRUE, check.names = FALSE,
                  comment.char = "", stringsAsFactors = FALSE, colClasses = "character")
  # bcftools query -H writes "# [1]CHROM  [2]POS ... [5]tumor_DNA1:AD"
  names(d) <- sub(":AD$", "", sub("^#? *\\[[0-9]+\\]", "", names(d)))
  list(types = types, sites = d)
}

# Sequenza results per tumour DNA replicate: list(<sample id> = list(purity, seg))
# <id>_confints_CP.txt: row 2 = point estimate. <id>_segments.txt: chromosome,
# start.pos, end.pos, CNt, A, B. NULL when Sequenza did not run.
read_sequenza <- function(cp_arg, seg_arg) {
  if (identical(cp_arg, "none") || identical(seg_arg, "none")) return(NULL)
  cps  <- strsplit(cp_arg,  ",", fixed = TRUE)[[1]]
  segs <- strsplit(seg_arg, ",", fixed = TRUE)[[1]]
  ids_cp  <- sub("_confints_CP\\.txt$", "", basename(cps))
  ids_seg <- sub("_segments\\.txt$",    "", basename(segs))
  out <- list()
  for (id in ids_cp) {
    ci <- read.delim(cps[match(id, ids_cp)], stringsAsFactors = FALSE)
    if (!"cellularity" %in% names(ci) || nrow(ci) < 2L) {
      stop(sprintf("unexpected Sequenza confints file for %s", id), call. = FALSE)
    }
    k <- match(id, ids_seg)
    if (is.na(k)) stop(sprintf("no Sequenza segments file for %s", id), call. = FALSE)
    sg <- read.delim(segs[k], stringsAsFactors = FALSE)
    need <- c("chromosome", "start.pos", "end.pos", "CNt", "A")
    if (!all(need %in% names(sg))) {
      stop(sprintf("Sequenza segments for %s miss column(s): %s", id,
                   paste(setdiff(need, names(sg)), collapse = ", ")), call. = FALSE)
    }
    out[[id]] <- list(purity = as.numeric(ci$cellularity[2]), seg = sg)
  }
  cat(sprintf("merge_annotation: Sequenza purity %s\n",
              paste(sprintf("%s=%.2f", names(out), vapply(out, function(r) r$purity, 0)),
                    collapse = ", ")))
  out
}

add_read_support <- function(bv, ad, purity, alpha, min_n, cnv = NULL) {
  new_cols <- c("DNA_ALT_reads", "RNA_ALT_reads", "DNA_VAF_mean", "RNA_VAF_mean", "Clonal")
  at <- match("n_transcripts", names(bv))
  if (nrow(bv) == 0L) {
    empty <- setNames(replicate(length(new_cols), character(0), simplify = FALSE), new_cols)
    return(cbind(bv[, seq_len(at), drop = FALSE], as.data.frame(empty, check.names = FALSE),
                 bv[, -seq_len(at), drop = FALSE]))
  }
  of_type <- function(t) intersect(ad$types$sample[ad$types$type == t], names(ad$sites))
  dna <- of_type("tumor_dna"); rna <- of_type("tumor_rna")   # normals are not reported

  # per variant: matrix of (alt, depth) per sample
  counts <- function(chrom, pos, alt, samples) {
    out <- matrix(NA_real_, nrow = 2L, ncol = length(samples), dimnames = list(c("alt", "depth"), samples))
    if (is.null(ad$sites) || !length(samples)) return(out)
    hit <- which(ad$sites$CHROM == chrom & ad$sites$POS == pos)
    if (!length(hit)) return(out)
    site <- ad$sites[hit[1], , drop = FALSE]
    alts <- strsplit(site$ALT, ",", fixed = TRUE)[[1]]
    j <- match(alt, alts)                       # NA if mpileup saw no read with this ALT
    for (s in samples) {
      v <- suppressWarnings(as.numeric(strsplit(site[[s]], ",", fixed = TRUE)[[1]]))
      if (!length(v) || all(is.na(v))) next
      out["depth", s] <- sum(v, na.rm = TRUE)
      out["alt",   s] <- if (is.na(j)) 0 else v[j + 1L]
    }
    out
  }
  mean_vaf <- function(x) {
    ok <- !is.na(x["depth", ]) & x["depth", ] > 0
    if (!any(ok)) return(NA_real_)
    round(mean(x["alt", ok] / x["depth", ok]), 3)
  }
  clonal_call <- function(x, chrom, pos) {
    alt <- sum(x["alt", ], na.rm = TRUE); n <- sum(x["depth", ], na.rm = TRUE)
    if (!ncol(x) || n < max(min_n, 1)) return("low_depth")
    if (is.null(cnv)) {                                  # no Sequenza: diploid, tumor_purity
      return(if (pbinom(alt, n, purity / 2) < alpha) "subclonal" else "clonal")
    }
    pos <- as.numeric(pos)
    a_use <- 0; n_use <- 0; e_sum <- 0; conflict <- FALSE
    for (s in colnames(x)) {
      d_s <- x["depth", s]; a_s <- x["alt", s]
      if (is.na(d_s) || d_s <= 0 || is.null(cnv[[s]])) next
      sg  <- cnv[[s]]$seg
      hit <- which(sg$chromosome == chrom & sg$start.pos <= pos & sg$end.pos >= pos)
      if (!length(hit)) next
      p   <- cnv[[s]]$purity
      cnt <- as.numeric(sg$CNt[hit[1]]); maj <- as.numeric(sg$A[hit[1]])
      if (is.na(cnt) || is.na(p)) next
      if (cnt == 0) { if (a_s > 0) conflict <- TRUE; next }
      ms  <- seq_len(max(1, if (is.na(maj)) 1 else maj))
      ev  <- p * ms / (p * cnt + 2 * (1 - p))         # expected clonal VAF for each m
      e_s <- ev[which.max(dbinom(a_s, d_s, pmin(ev, 1)))]
      a_use <- a_use + a_s; n_use <- n_use + d_s; e_sum <- e_sum + d_s * e_s
    }
    if (conflict && n_use == 0) return("cnv_conflict")
    if (n_use == 0) return("no_cnv_data")
    if (n_use < max(min_n, 1)) return("low_depth")
    if (pbinom(a_use, n_use, min(e_sum / n_use, 1)) < alpha) "subclonal" else "clonal"
  }
  sum_alt <- function(x) if (all(is.na(x["alt", ]))) NA_real_ else sum(x["alt", ], na.rm = TRUE)

  vals <- t(vapply(seq_len(nrow(bv)), function(i) {
    ch <- bv$Chromosome[i]; ps <- bv$Position[i]; al <- bv$ALT_allele[i]
    xd <- counts(ch, ps, al, dna); xr <- counts(ch, ps, al, rna)
    c(DNA_ALT_reads    = as.character(sum_alt(xd)),
      RNA_ALT_reads    = as.character(sum_alt(xr)),
      DNA_VAF_mean     = as.character(mean_vaf(xd)),
      RNA_VAF_mean     = as.character(mean_vaf(xr)),
      Clonal           = clonal_call(xd, ch, ps))
  }, character(5)))
  rs <- as.data.frame(vals, check.names = FALSE, stringsAsFactors = FALSE)
  for (cn in setdiff(new_cols, "Clonal")) rs[[cn]] <- as.numeric(rs[[cn]])
  cbind(bv[, seq_len(at), drop = FALSE], rs, bv[, -seq_len(at), drop = FALSE])
}

by_variant <- collapse_by_variant(merged)
by_variant <- add_read_support(by_variant, read_allele_depths(depth_file, types_file),
                               tumor_purity, clonal_alpha, clonal_min_n,
                               cnv = read_sequenza(seqz_cp_arg, seqz_seg_arg))
# Consensus / Callers: the last two columns
by_variant <- add_consensus(by_variant, by_variant$Chromosome, by_variant$Position, by_variant$ALT_allele)
write.csv(by_variant, file = out_by_var, row.names = FALSE)
cat(sprintf("merge_annotation: %d transcript row(s) -> %d variant-gene row(s)\n",
            nrow(merged), nrow(by_variant)))
