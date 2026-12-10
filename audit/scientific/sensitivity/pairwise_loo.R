#!/usr/bin/env Rscript
# Leave-one-run-out stability for the PRIMARY model: pairwise proDA.
#
# For each normalisation (all, cc) and contrast, each of the contrast's 10 runs is
# left out in turn and proDA is refitted on the remaining 9 runs. Settings are
# identical to pairwise_proda.R (defaults, set.seed(1), BH over all 3582 proteins),
# and the input matrices are the same read-only normalised matrices. The existing
# three-condition leave-one-out (results/differential/loo/) is left untouched.
#
# Usage: Rscript pairwise_loo.R <results_dir> <out_dir> [cores] [contrast]
# With a contrast, only that contrast is fitted and the output is suffixed with it
# (used to run the three contrasts as separate processes under a memory cap).
suppressPackageStartupMessages({library(proDA); library(parallel)})
args <- commandArgs(trailingOnly = TRUE)
res_dir <- args[[1]]; out_dir <- args[[2]]
cores <- if (length(args) >= 3) as.integer(args[[3]]) else 1L
only <- if (length(args) >= 4) args[[4]] else NULL
meta <- read.delim(file.path(res_dir, "two_by_two/input/metadata.tsv"), colClasses = "character")
contrasts <- list(A_vs_WT = c("A", "WT"), B_vs_WT = c("B", "WT"), A_vs_B = c("A", "B"))
if (!is.null(only)) contrasts <- contrasts[only]
mats <- lapply(c(all = "all", cc = "cc"), function(norm) {
  df <- read.delim(file.path(res_dir, sprintf("two_by_two/input/matrix_%s.tsv", norm)),
                   check.names = FALSE, na.strings = "NA")
  m <- as.matrix(df[, -1]); rownames(m) <- df$protein_id; storage.mode(m) <- "double"
  stopifnot(identical(colnames(m), meta$sample)); m
})
jobs <- list()
for (norm in names(mats)) for (cn in names(contrasts)) {
  for (s in meta$sample[meta$condition %in% contrasts[[cn]]]) jobs[[length(jobs) + 1]] <- list(norm = norm, cn = cn, drop = s)
}
run_one <- function(j) {
  lv <- contrasts[[j$cn]]
  keep <- meta$condition %in% lv & meta$sample != j$drop
  cd <- data.frame(condition = factor(meta$condition[keep], levels = rev(lv)), row.names = meta$sample[keep])
  set.seed(1)
  fit <- proDA(mats[[j$norm]][, keep], design = ~condition, col_data = cd,
               reference_level = lv[2], data_is_log_transformed = TRUE)
  coef <- paste0("condition", lv[1])
  r <- eval(bquote(test_diff(fit, contrast = .(as.name(coef)), pval_adjust_method = "BH", sort_by = NULL)))
  data.frame(protein_id = r$name, normalisation = j$norm, contrast = j$cn, left_out = j$drop,
             log2fc = r$diff, se = r$se, pvalue = r$pval, qvalue = r$adj_pval)
}
res <- if (cores > 1) mclapply(jobs, run_one, mc.cores = cores, mc.preschedule = FALSE) else lapply(jobs, run_one)
bad <- vapply(res, inherits, logical(1), "try-error")
if (any(bad)) stop("failed fits: ", sum(bad))
write.table(do.call(rbind, res), gzfile(file.path(out_dir, if (is.null(only)) "pairwise_loo_results.tsv.gz" else sprintf("pairwise_loo_results_%s.tsv.gz", only))),
            sep = "\t", quote = FALSE, row.names = FALSE)
message("fits: ", length(res))
