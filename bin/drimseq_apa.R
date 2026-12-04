#!/usr/bin/env Rscript
# drimseq_apa.R
# Differential poly(A) site usage from 3' end count tables (DRIMSeq + stageR).
#
# Counts come either from per-sample count BEDs plus a PAS atlas (--counts-dir, --atlas)
# or from one PAS x sample matrix (--count-matrix, the QuantSeq pipeline's pas_counts.tsv).
#
# Example:
#   Rscript drimseq_apa.R \
#     --metadata   tso_seq_metadata.txt \
#     --atlas      merged_polya.filteredunique.annotated.bed \
#     --counts-dir counts/ \
#     --contrasts  contrasts_cell_lines.tsv \
#     --count-suffix _1.polya_trimmed_window_merged_polya.bed \
#     --outdir     Data/Figure_2_S5_S6/CSV_files/panel_of_cancer_lines \
#     --utr3-only --threads 4
#
# Contrasts file (tab-separated, header required):
#   contrast   control     treatment
#   GP2D       GP2D_DMSO   GP2D_SDMAi_ADMAi
# 'control' and 'treatment' must match values in the metadata Condition column.
# 'contrast' is used in output file names.

suppressPackageStartupMessages({
  library(optparse)
  library(data.table)
  library(DRIMSeq)
  library(stageR)
  library(BiocParallel)
  library(dplyr)
  library(tidyr)
  library(readr)
})

# ---- Arguments ---------------------------------------------------------------
option_list <- list(
  make_option("--metadata", dest = "metadata", type = "character",
              help = "Sample sheet (tab-separated) with columns SampleName and Condition [required]"),
  make_option("--atlas", dest = "atlas", type = "character",
              help = "PAS atlas BED (9 columns: chr, start, end, id, score, strand, ensg, hgnc, region) [required unless --count-matrix]"),
  make_option("--counts-dir", dest = "counts_dir", type = "character",
              help = "Directory containing per-sample count BED files [required unless --count-matrix]"),
  make_option("--count-matrix", dest = "count_matrix", type = "character", default = NULL,
              help = paste("PAS x sample count matrix, e.g. pas_counts.tsv from the QuantSeq pipeline:",
                           "columns pas_id, chr, start, end, strand, gene_id, gene_name, region, then one",
                           "column per sample. Replaces --atlas and --counts-dir")),
  make_option("--contrasts", dest = "contrasts", type = "character",
              help = "Contrasts file (tab-separated) with columns contrast, control, treatment [required]"),
  make_option("--outdir", dest = "outdir", type = "character",
              help = "Output directory (created if absent) [required]"),
  make_option("--count-suffix", dest = "count_suffix", type = "character",
              default = "_r1.polya_trimmed_window_merged_polya.bed",
              help = "Suffix appended to SampleName to locate count files [default: %default]"),
  make_option("--utr3-only", dest = "utr3_only", action = "store_true", default = FALSE,
              help = "Restrict analysis to PAS annotated as UTR3 in the atlas"),
  make_option("--min-gene-expr", dest = "min_gene_expr", type = "double", default = 10,
              help = "dmFilter min_gene_expr [default: %default]"),
  make_option("--min-feature-expr", dest = "min_feature_expr", type = "double", default = 5,
              help = "dmFilter min_feature_expr [default: %default]"),
  make_option("--padj", dest = "padj", type = "double", default = 0.05,
              help = "Two-stage adjusted p-value threshold [default: %default]"),
  make_option("--min-change", dest = "min_change", type = "double", default = 0.1,
              help = "Minimum absolute change in PAS usage for significance [default: %default]"),
  make_option("--threads", dest = "threads", type = "integer", default = 1,
              help = "Number of cores for DRIMSeq [default: %default]"),
  make_option("--seed", dest = "seed", type = "integer", default = 42,
              help = "Random seed [default: %default]")
)

parser <- OptionParser(option_list = option_list,
                       description = "Differential PAS usage analysis with DRIMSeq and stageR.")
opt <- parse_args(parser)

use_matrix <- !is.null(opt$count_matrix)
required <- c("metadata", "contrasts", "outdir", if (!use_matrix) c("atlas", "counts_dir"))
missing_args <- required[vapply(required, function(x) is.null(opt[[x]]), logical(1))]
if (length(missing_args) > 0) {
  print_help(parser)
  stop("Missing required argument(s): ",
       paste0("--", gsub("_", "-", missing_args), collapse = ", "), call. = FALSE)
}
for (f in c("metadata", "contrasts", if (use_matrix) "count_matrix" else "atlas")) {
  if (!file.exists(opt[[f]])) stop("File not found: ", opt[[f]], call. = FALSE)
}
if (!use_matrix && !dir.exists(opt$counts_dir)) stop("Counts directory not found: ", opt$counts_dir, call. = FALSE)

BPPARAM <- if (opt$threads > 1) MulticoreParam(workers = opt$threads) else SerialParam()

# ---- Metadata and contrasts --------------------------------------------------
# header = TRUE and fill = TRUE: a stray trailing tab on some lines otherwise makes fread
# mistake the first sample row for the header
metadata <- fread(opt$metadata, header = TRUE, fill = TRUE)
if (!all(c("SampleName", "Condition") %in% names(metadata))) {
  stop("Metadata must contain columns 'SampleName' and 'Condition'.", call. = FALSE)
}
metadata <- metadata[SampleName != "" & !is.na(SampleName)]
if (anyDuplicated(metadata$SampleName)) {
  stop("Duplicated SampleName(s) in metadata.", call. = FALSE)
}
# DRIMSeq's proportions() returns a data.frame with check.names = TRUE, which turns
# characters such as '-' into '.' in sample columns (e.g. Wt-Mut -> Wt.Mut), so selecting
# them by SampleName fails. Use syntactic IDs inside the analysis; names that are already
# syntactic are unchanged. The original SampleNames are kept to find the count files.
samples <- data.frame(sample_id = make.names(metadata$SampleName, unique = TRUE),
                      group     = metadata$Condition,
                      stringsAsFactors = FALSE)
file_ids <- setNames(metadata$SampleName, samples$sample_id)

contrasts <- fread(opt$contrasts)
if (!all(c("contrast", "control", "treatment") %in% names(contrasts))) {
  stop("Contrasts file must contain columns 'contrast', 'control' and 'treatment'.", call. = FALSE)
}
if (anyDuplicated(contrasts$contrast)) {
  stop("Contrast names must be unique.", call. = FALSE)
}
if (any(grepl("[^A-Za-z0-9_.-]", contrasts$contrast))) {
  stop("Contrast names may only contain letters, digits, '_', '.', '-'.", call. = FALSE)
}
used_groups <- unique(c(contrasts$control, contrasts$treatment))
absent_groups <- setdiff(used_groups, samples$group)
if (length(absent_groups) > 0) {
  stop("Condition(s) in contrasts file not found in metadata: ",
       paste(absent_groups, collapse = ", "), call. = FALSE)
}

# ---- PAS atlas ---------------------------------------------------------------
if (use_matrix) {
  # The matrix carries the atlas: every PAS cluster of the run, with its gene and region
  count_matrix <- fread(opt$count_matrix, sep = "\t", header = TRUE)
  anno_cols <- c("pas_id", "chr", "start", "end", "strand", "gene_id", "gene_name", "region")
  absent_cols <- setdiff(anno_cols, names(count_matrix))
  if (length(absent_cols) > 0) {
    stop("Count matrix lacks column(s): ", paste(absent_cols, collapse = ", "), call. = FALSE)
  }
  count_matrix[, gene_name := as.character(gene_name)]
  pas_data <- count_matrix[, .(seqnames = chr, start, end, id = pas_id, score = 0L,
                               strand, ensg = gene_id, hgnc = gene_name, region)]
} else {
  pas_data <- fread(opt$atlas,
                    col.names = c("seqnames", "start", "end", "id", "score",
                                  "strand", "ensg", "hgnc", "region"))
}
if (opt$utr3_only) pas_data <- pas_data[region == "UTR3"]
pas_data[, num_pas := .N, by = ensg]
multi_pas_ids <- pas_data[num_pas > 1, id]

polyA_coords <- as.data.frame(
  pas_data[, .(chr = seqnames, start, end, feature_id = id, strand)]
)

# ---- Counts ------------------------------------------------------------------
used_samples <- samples$sample_id[samples$group %in% used_groups]
if (use_matrix) {
  # The QuantSeq pipeline names samples with every character outside [A-Za-z0-9_.-]
  # replaced by '_', so look sample sheet names up the same way
  matrix_names <- gsub("[^A-Za-z0-9_.-]", "_", file_ids[used_samples])
  if (anyDuplicated(matrix_names)) {
    stop("Sample names become identical in the count matrix: ",
         paste(unique(file_ids[used_samples][duplicated(matrix_names) |
                                             duplicated(matrix_names, fromLast = TRUE)]),
               collapse = ", "), call. = FALSE)
  }
  absent_samples <- file_ids[used_samples][!matrix_names %in% names(count_matrix)]
  if (length(absent_samples) > 0) {
    stop("Sample(s) not found in the count matrix: ", paste(absent_samples, collapse = ", "),
         "\n  Matrix samples: ", paste(setdiff(names(count_matrix), c(anno_cols, "pas_pos")),
                                       collapse = ", "), call. = FALSE)
  }
  message("Reading ", length(used_samples), " samples from the count matrix...")
  count_data <- count_matrix[, c("pas_id", "gene_id", "gene_name", matrix_names), with = FALSE]
  setnames(count_data, c("PAS", "ensg", "hgnc", used_samples))
} else {
  count_files  <- file.path(opt$counts_dir, paste0(file_ids[used_samples], opt$count_suffix))
  absent_files <- count_files[!file.exists(count_files)]
  if (length(absent_files) > 0) {
    stop("Count file(s) not found:\n  ", paste(absent_files, collapse = "\n  "), call. = FALSE)
  }

  message("Reading ", length(count_files), " count files...")
  count_list <- Map(function(f, s) {
    fread(f, select = c(4, 7, 8, 10), col.names = c("PAS", "ensg", "hgnc", s))
  }, count_files, used_samples)

  count_data <- Reduce(function(x, y) merge(x, y, by = c("PAS", "ensg", "hgnc")), count_list)
  max_rows <- max(vapply(count_list, nrow, integer(1)))
  if (nrow(count_data) < max_rows) {
    warning(max_rows - nrow(count_data),
            " PAS were not present in every count file and were dropped by the merge.")
  }
}

count_data <- count_data[ensg != "intergenic" & PAS %in% multi_pas_ids]

# stageR joins gene and PAS IDs with ':' and splits them again, so an ID containing ':'
# (the QuantSeq pas_id, chr:pos:strand) loses everything after it and no PAS survives the
# joins below. Use '|' inside the analysis and restore ':' in the output files.
id_cols <- c(count_data$PAS, count_data$ensg, count_data$hgnc)
has_colon <- any(grepl(":", id_cols, fixed = TRUE))
if (has_colon && any(grepl("|", id_cols, fixed = TRUE))) {
  stop("PAS or gene IDs contain both ':' and '|', which stageR cannot handle.", call. = FALSE)
}
encode_id  <- if (has_colon) function(x) chartr(":", "|", x) else identity
restore_id <- if (has_colon) function(x) chartr("|", ":", x) else identity
count_data[, `:=`(PAS = encode_id(PAS), ensg = encode_id(ensg), hgnc = encode_id(hgnc))]
polyA_coords$feature_id <- encode_id(polyA_coords$feature_id)
count_data[, gene_id := paste0(hgnc, "_", ensg)]
count_data[, feature_id := PAS]
counts_df <- as.data.frame(count_data[, c("gene_id", "feature_id", used_samples), with = FALSE])

# ---- Per-contrast analysis ---------------------------------------------------
run_contrast <- function(groups, counts_df, samples) {
  samples_cond <- samples[samples$group %in% groups, ]
  samples_cond$group <- factor(samples_cond$group, levels = groups)

  counts_cond <- counts_df[, c("gene_id", "feature_id", samples_cond$sample_id)]
  d <- dmDSdata(counts = counts_cond, samples = samples_cond)

  d <- dmFilter(d,
                min_samps_gene_expr    = floor(nrow(samples_cond) * 0.75),
                min_samps_feature_expr = floor(min(table(samples_cond$group)) * 0.75),
                min_gene_expr          = opt$min_gene_expr,
                min_feature_expr       = opt$min_feature_expr)

  design <- model.matrix(~ group, data = DRIMSeq::samples(d))
  set.seed(opt$seed)
  d <- dmPrecision(d, design = design, BPPARAM = BPPARAM, verbose = 1)
  d <- dmFit(d, design = design, BPPARAM = BPPARAM, verbose = 1)
  d <- dmTest(d, coef = colnames(design)[2], BPPARAM = BPPARAM, verbose = 1)

  res_genes <- results(d)
  res_sites <- results(d, level = "feature")
  res_genes$pvalue[is.na(res_genes$pvalue)] <- 1
  res_sites$pvalue[is.na(res_sites$pvalue)] <- 1

  # Two-stage testing (stageR)
  pScreen <- setNames(res_genes$pvalue, res_genes$gene_id)
  pConfirmation <- matrix(res_sites$pvalue, ncol = 1,
                          dimnames = list(res_sites$feature_id, NULL))
  stageR_obj <- stageRTx(pScreen = pScreen, pConfirmation = pConfirmation,
                         pScreenAdjusted = FALSE,
                         tx2gene = res_sites[, c("feature_id", "gene_id")])
  stageR_obj <- stageWiseAdjustment(stageR_obj, method = "dtu", alpha = opt$padj)
  two_stage_padj <- getAdjustedPValues(stageR_obj, order = FALSE, onlySignificantGenes = FALSE)
  colnames(two_stage_padj) <- c("gene_id", "feature_id", "twostep_gene_padj", "twostep_feature_padj")

  # Change in PAS usage
  props <- proportions(d)
  ctrl  <- samples_cond$sample_id[samples_cond$group == groups[1]]
  trt   <- samples_cond$sample_id[samples_cond$group == groups[2]]
  props$pA_usage_control   <- rowMeans(props[, ctrl, drop = FALSE], na.rm = TRUE)
  props$pA_usage_treatment <- rowMeans(props[, trt,  drop = FALSE], na.rm = TRUE)
  props$change_in_usage    <- props$pA_usage_treatment - props$pA_usage_control

  res_sites <- left_join(
    res_sites,
    props[, c("gene_id", "feature_id", "pA_usage_control", "pA_usage_treatment", "change_in_usage")],
    by = c("gene_id", "feature_id")
  )

  all_sites <- inner_join(two_stage_padj, res_sites, by = c("gene_id", "feature_id")) %>%
    inner_join(polyA_coords, by = "feature_id") %>%
    # split on the last underscore so gene symbols containing '_' stay intact
    separate(gene_id, into = c("gene_name", "ensembl_ID"), sep = "_(?=[^_]+$)") %>%
    mutate(gene_name = restore_id(gene_name), ensembl_ID = restore_id(ensembl_ID),
           feature_id = restore_id(feature_id))
  if (nrow(all_sites) == 0 && nrow(res_sites) > 0) {
    stop("No tested PAS could be matched back to the atlas; check the PAS IDs.", call. = FALSE)
  }

  sig_sites <- all_sites %>%
    filter(twostep_feature_padj <= opt$padj & abs(change_in_usage) >= opt$min_change)

  list(all_sites = all_sites, sig_sites = sig_sites)
}

# Top two most-used PAS per gene, labelled proximal/distal, with usage shift.
# Genes with fewer than two PAS after filtering are excluded.
top2_positional <- function(all_sites, contrast_name) {
  all_sites %>%
    mutate(mean_usage = (pA_usage_control + pA_usage_treatment) / 2) %>%
    group_by(gene_name, ensembl_ID) %>%
    slice_max(order_by = mean_usage, n = 2, with_ties = FALSE) %>%
    filter(n() == 2, n_distinct(start) == 2) %>%
    mutate(
      pA_type = if_else((strand == "+" & start == max(start)) |
                        (strand == "-" & start == min(start)),
                        "distal pA", "proximal pA"),
      prox_to_dist_shift = change_in_usage[pA_type == "distal pA"] -
                           change_in_usage[pA_type == "proximal pA"]
    ) %>%
    ungroup() %>%
    mutate(condition = contrast_name) %>%
    arrange(gene_name, pA_type)
}

# ---- Run ---------------------------------------------------------------------
pos_dir <- file.path(opt$outdir, "positional_info")
dir.create(pos_dir, recursive = TRUE, showWarnings = FALSE)

failed <- character(0)
for (i in seq_len(nrow(contrasts))) {
  name   <- contrasts$contrast[i]
  groups <- c(contrasts$control[i], contrasts$treatment[i])
  message("\n=== ", name, ": ", groups[2], " vs ", groups[1], " ===")

  res <- tryCatch(run_contrast(groups, counts_df, samples),
                  error = function(e) {
                    message("ERROR in contrast '", name, "': ", conditionMessage(e))
                    NULL
                  })
  if (is.null(res)) { failed <- c(failed, name); next }

  write_csv(res$all_sites,
            file.path(opt$outdir, paste0("all_polyA_sites_", name, "_with_change_in_usage.csv")))
  write_csv(res$sig_sites,
            file.path(opt$outdir, paste0("sig_polyA_sites_", name, "_with_change_in_usage.csv")))
  write_csv(top2_positional(res$all_sites, name),
            file.path(pos_dir, paste0("top2_", name, "_sites_with_positional_info.csv")))

  message(name, ": ", nrow(res$sig_sites), " significant PAS")
}

# Record parameters and session for reproducibility
writeLines(c(paste0(names(opt), ": ", vapply(opt, function(x) paste(x, collapse = ","), "")),
             "", capture.output(sessionInfo())),
           file.path(opt$outdir, "run_info.txt"))

if (length(failed) > 0) {
  message("\nFailed contrasts: ", paste(failed, collapse = ", "))
  quit(status = 1)
}
message("\nDone. Results written to ", normalizePath(opt$outdir))
