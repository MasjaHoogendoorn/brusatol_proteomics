#!/usr/bin/env Rscript
# Sensitivity check: proDA fitted separately per contrast (pairwise design).
#
# Input: the two normalised matrices the 3-condition 2x2 fits used
# (results/two_by_two/input/matrix_{all,cc}.tsv), read-only. The normalised
# abundances are NOT recomputed: each pairwise fit uses the same values, restricted
# to the contrast's 10 runs, so only the statistical design changes.
# Settings match analysis/proda_fit.R (defaults, set.seed(1), BH over all 3582).
#
# Also records, per protein, the feature-level df that proDA computes but does not
# use in test_diff(), so the df question can be examined without refitting.
#
# Usage: Rscript pairwise_proda.R <results_dir> <out_dir>
suppressPackageStartupMessages(library(proDA))
args <- commandArgs(trailingOnly = TRUE)
res_dir <- args[[1]]; out_dir <- args[[2]]
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)
meta <- read.delim(file.path(res_dir, "two_by_two/input/metadata.tsv"), colClasses = "character")
contrasts <- list(A_vs_WT = c("A", "WT"), B_vs_WT = c("B", "WT"), A_vs_B = c("A", "B"))
out <- list(); info <- list()
for (norm in c("all", "cc")) {
  df <- read.delim(file.path(res_dir, sprintf("two_by_two/input/matrix_%s.tsv", norm)),
                   check.names = FALSE, na.strings = "NA")
  mat <- as.matrix(df[, -1]); rownames(mat) <- df$protein_id; storage.mode(mat) <- "double"
  stopifnot(identical(colnames(mat), meta$sample))
  for (cn in names(contrasts)) {
    lv <- contrasts[[cn]]
    keep <- meta$condition %in% lv
    cd <- data.frame(condition = factor(meta$condition[keep], levels = rev(lv)),
                     row.names = meta$sample[keep])
    set.seed(1)
    fit <- proDA(mat[, keep], design = ~condition, col_data = cd,
                 reference_level = lv[2], data_is_log_transformed = TRUE)
    coef <- paste0("condition", lv[1])
    r <- eval(bquote(test_diff(fit, contrast = .(as.name(coef)),
                               pval_adjust_method = "BH", sort_by = NULL)))
    fp <- feature_parameters(fit)
    out[[paste(norm, cn)]] <- data.frame(
      protein_id = r$name, normalisation = norm, contrast = cn, design = "pairwise",
      log2fc = r$diff, se = r$se, df_test = r$df, feature_df = fp$df,
      n_obs = r$n_obs, n_approx = r$n_approx, pvalue = r$pval, qvalue = r$adj_pval)
    hp <- fit$hyper_parameters
    info[[paste(norm, cn)]] <- data.frame(
      normalisation = norm, contrast = cn, n_samples = sum(keep),
      variance_prior_scale = hp$variance_prior_scale, variance_prior_df = hp$variance_prior_df,
      location_prior_mean = hp$location_prior_mean, location_prior_scale = hp$location_prior_scale)
    message(sprintf("[%s %s] q<0.05: %d", norm, cn, sum(r$adj_pval < 0.05, na.rm = TRUE)))
  }
}
write.table(do.call(rbind, out), gzfile(file.path(out_dir, "pairwise_proda_results.tsv.gz")),
            sep = "\t", quote = FALSE, row.names = FALSE)
write.table(do.call(rbind, info), file.path(out_dir, "pairwise_proda_fitinfo.tsv"),
            sep = "\t", quote = FALSE, row.names = FALSE)
writeLines(c(paste("proDA", as.character(packageVersion("proDA"))),
             paste("R", R.version.string)), file.path(out_dir, "pairwise_proda_versions.txt"))
