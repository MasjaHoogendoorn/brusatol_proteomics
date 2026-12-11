#!/usr/bin/env Rscript
# proDA fits for NS001 (Ahlmann-Eltze and Anders, proDA, Bioconductor).
#
# Usage:  Rscript proda.R <design> <folder>
#   design  three_condition  one model of WT, A and B (15 runs), reference level WT.
#                            The primary analysis uses it with median normalisation (common reference).
#           pairwise         one model per comparison, fitted to its two conditions (10 runs).
#                            Used only in the methodological evaluation.
#   folder  holds metadata.tsv and matrix_all_proteins.tsv, matrix_common_reference.tsv
#           (written by scripts/fit_models.py); results are written to the same folder.
#
# Every fit: proDA defaults, data already log2-transformed and normalised, missing values
# passed as NA (never imputed), set.seed(1) before the fit, Benjamini-Hochberg adjustment
# over all protein groups within each comparison.
suppressPackageStartupMessages(library(proDA))
args <- commandArgs(trailingOnly = TRUE)
design <- args[[1]]; dir <- args[[2]]
stopifnot(design %in% c("three_condition", "pairwise"))

meta <- read.delim(file.path(dir, "metadata.tsv"), colClasses = "character")
read_matrix <- function(norm) {
  df <- read.delim(file.path(dir, sprintf("matrix_%s.tsv", norm)), check.names = FALSE, na.strings = "NA")
  stopifnot(colnames(df)[1] == "protein_id")
  m <- as.matrix(df[, -1]); rownames(m) <- df$protein_id; storage.mode(m) <- "double"
  stopifnot(identical(colnames(m), meta$sample), !anyDuplicated(rownames(m)))
  m
}
mats <- list(all_proteins = read_matrix("all_proteins"), common_reference = read_matrix("common_reference"))
write_tsv <- function(x, name) {
  con <- if (grepl("\\.gz$", name)) gzfile(file.path(dir, name)) else file.path(dir, name)
  write.table(x, con, sep = "\t", quote = FALSE, row.names = FALSE, na = "NA")
}
priors <- function(fit, extra) {
  hp <- fit$hyper_parameters
  cbind(extra, data.frame(variance_prior_scale = hp$variance_prior_scale, variance_prior_df = hp$variance_prior_df,
                          location_prior_mean = hp$location_prior_mean, location_prior_scale = hp$location_prior_scale))
}
out <- list(); info <- list()

if (design == "three_condition") {
  contrasts <- list(A_vs_WT = quote(conditionA), B_vs_WT = quote(conditionB), A_vs_B = quote(conditionA - conditionB))
  for (norm in names(mats)) {
    cd <- data.frame(condition = factor(meta$condition, levels = c("WT", "A", "B")), row.names = meta$sample)
    set.seed(1)
    fit <- proDA(mats[[norm]], design = ~condition, col_data = cd,
                 reference_level = "WT", data_is_log_transformed = TRUE, verbose = FALSE)
    stopifnot(identical(colnames(coefficients(fit)), c("Intercept", "conditionA", "conditionB")))
    for (cn in names(contrasts)) {
      r <- eval(bquote(test_diff(fit, contrast = .(contrasts[[cn]]), pval_adjust_method = "BH", sort_by = NULL)))
      out[[paste(norm, cn)]] <- data.frame(
        protein_id = as.character(r$name), normalisation = norm, contrast = cn, log2fc = r$diff, se = r$se,
        t_statistic = r$t_statistic, df = r$df, pvalue = r$pval, qvalue = r$adj_pval,
        avg_abundance = r$avg_abundance, n_obs = r$n_obs, n_approx = r$n_approx)
    }
    info[[norm]] <- priors(fit, data.frame(normalisation = norm, n_runs = ncol(mats[[norm]])))
  }
}

if (design == "pairwise") {
  pairs <- list(A_vs_WT = c("A", "WT"), B_vs_WT = c("B", "WT"), A_vs_B = c("A", "B"))
  for (norm in names(mats)) for (cn in names(pairs)) {
    lv <- pairs[[cn]]
    keep <- meta$condition %in% lv          # the comparison's 10 runs of the 15-run normalised matrix
    cd <- data.frame(condition = factor(meta$condition[keep], levels = rev(lv)), row.names = meta$sample[keep])
    set.seed(1)
    fit <- proDA(mats[[norm]][, keep], design = ~condition, col_data = cd,
                 reference_level = lv[2], data_is_log_transformed = TRUE)
    coef <- paste0("condition", lv[1])
    r <- eval(bquote(test_diff(fit, contrast = .(as.name(coef)), pval_adjust_method = "BH", sort_by = NULL)))
    out[[paste(norm, cn)]] <- data.frame(
      protein_id = r$name, normalisation = norm, contrast = cn, log2fc = r$diff, se = r$se,
      df = r$df, pvalue = r$pval, qvalue = r$adj_pval, n_obs = r$n_obs, n_approx = r$n_approx)
    info[[paste(norm, cn)]] <- priors(fit, data.frame(normalisation = norm, contrast = cn, n_runs = sum(keep)))
  }
}

write_tsv(do.call(rbind, out), sprintf("proda_%s.tsv.gz", design))
write_tsv(do.call(rbind, info), sprintf("proda_%s_priors.tsv", design))
writeLines(c(paste("proDA", as.character(packageVersion("proDA"))), R.version.string),
           file.path(dir, "software_versions.txt"))
