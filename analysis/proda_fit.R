#!/usr/bin/env Rscript
# Fit one proDA model and export all three contrasts.
#
# proDA models left-censored missingness explicitly instead of imputing, so the
# matrix handed to it must keep genuine missing measurements as NA. It does NOT
# normalise internally (median_normalization is a separate exported function),
# so the matrix must arrive already normalised - which it does, from
# 06_normalisation.py.
#
# Usage:
#   proda_fit.R --matrix M.tsv --metadata S.tsv --outdir DIR --label TAG [--drop 008]
#
# Contrast convention, with reference_level = WT the coefficients are
# (Intercept), conditionA, conditionB, so:
#   A_vs_WT  = conditionA                 (positive means higher in A)
#   B_vs_WT  = conditionB
#   A_vs_B   = conditionA - conditionB
suppressPackageStartupMessages(library(proDA))

args <- commandArgs(trailingOnly = TRUE)
getarg <- function(flag, default = NA) {
  i <- match(flag, args)
  if (is.na(i)) default else args[[i + 1L]]
}
matrix_path <- getarg("--matrix")
meta_path   <- getarg("--metadata")
outdir      <- getarg("--outdir")
label       <- getarg("--label")
drop_sample <- getarg("--drop", NA)
stopifnot(!is.na(matrix_path), !is.na(meta_path), !is.na(outdir), !is.na(label))
dir.create(outdir, showWarnings = FALSE, recursive = TRUE)

# ---- read, keeping identifiers as the only join key -------------------------
mat_df <- read.delim(matrix_path, check.names = FALSE, na.strings = "NA")
stopifnot(colnames(mat_df)[1] == "protein_id")
protein_id <- as.character(mat_df[[1]])
mat <- as.matrix(mat_df[, -1, drop = FALSE])
rownames(mat) <- protein_id
storage.mode(mat) <- "double"

meta <- read.delim(meta_path, colClasses = "character")
stopifnot(all(c("sample", "condition") %in% colnames(meta)))

if (!is.na(drop_sample)) {
  keep <- meta$short != drop_sample
  if (!any(!keep)) stop("--drop named a sample that is not present: ", drop_sample)
  meta <- meta[keep, , drop = FALSE]
  mat <- mat[, meta$sample, drop = FALSE]
}
# columns must follow the metadata order, matched by name, never by position
stopifnot(identical(colnames(mat), meta$sample))
stopifnot(!anyDuplicated(rownames(mat)))

col_data <- data.frame(
  condition = factor(meta$condition, levels = c("WT", "A", "B")),
  row.names = meta$sample
)

message(sprintf("[%s] %d proteins x %d samples | NA cells: %d (%.2f%%) | %s",
                label, nrow(mat), ncol(mat), sum(is.na(mat)),
                100 * mean(is.na(mat)),
                paste(sprintf("%s=%d", levels(col_data$condition),
                              tabulate(col_data$condition)), collapse = " ")))

# ---- fit ---------------------------------------------------------------------
set.seed(1)
fit <- proDA(mat, design = ~condition, col_data = col_data,
             reference_level = "WT", data_is_log_transformed = TRUE,
             verbose = FALSE)
stopifnot(identical(colnames(coefficients(fit)),
                    c("Intercept", "conditionA", "conditionB")))

contrasts <- list(A_vs_WT = quote(conditionA),
                  B_vs_WT = quote(conditionB),
                  A_vs_B  = quote(conditionA - conditionB))

# test_diff() captures `contrast` with substitute(), so the expression is spliced
# into the call rather than passed as a value.
res <- do.call(rbind, lapply(names(contrasts), function(nm) {
  r <- eval(bquote(test_diff(fit, contrast = .(contrasts[[nm]]),
                             pval_adjust_method = "BH", sort_by = NULL)))
  data.frame(protein_id = as.character(r$name), contrast = nm,
             log2fc = r$diff, se = r$se, t_statistic = r$t_statistic,
             df = r$df, pvalue = r$pval, qvalue = r$adj_pval,
             avg_abundance = r$avg_abundance, n_obs = r$n_obs,
             n_approx = r$n_approx, stringsAsFactors = FALSE)
}))
stopifnot(nrow(res) == 3L * nrow(mat))

fp <- feature_parameters(fit)
feat <- data.frame(protein_id = rownames(mat),
                   n_obs = fp$n_obs, n_approx = fp$n_approx,
                   df = fp$df, s2 = fp$s2,
                   stringsAsFactors = FALSE)

write.table(res, file.path(outdir, paste0("proda_", label, "_results.tsv")),
            sep = "\t", quote = FALSE, row.names = FALSE, na = "NA")
write.table(feat, file.path(outdir, paste0("proda_", label, "_features.tsv")),
            sep = "\t", quote = FALSE, row.names = FALSE, na = "NA")

info <- data.frame(
  label = label, matrix = basename(matrix_path),
  dropped_sample = ifelse(is.na(drop_sample), "none", drop_sample),
  n_proteins = nrow(mat), n_samples = ncol(mat),
  n_na_cells = sum(is.na(mat)),
  hyper_location_prior_mean = fit$hyper_parameters$location_prior_mean,
  hyper_location_prior_scale = fit$hyper_parameters$location_prior_scale,
  hyper_variance_prior_scale = fit$hyper_parameters$variance_prior_scale,
  hyper_variance_prior_df = fit$hyper_parameters$variance_prior_df,
  dropout_curve_position = paste(round(fit$hyper_parameters$dropout_curve_position, 4),
                                 collapse = ";"),
  dropout_curve_scale = paste(round(fit$hyper_parameters$dropout_curve_scale, 4),
                              collapse = ";"),
  proDA_version = as.character(packageVersion("proDA")),
  R_version = paste(R.version$major, R.version$minor, sep = "."),
  stringsAsFactors = FALSE
)
write.table(info, file.path(outdir, paste0("proda_", label, "_fitinfo.tsv")),
            sep = "\t", quote = FALSE, row.names = FALSE)
message(sprintf("[%s] done; %d rows written", label, nrow(res)))
