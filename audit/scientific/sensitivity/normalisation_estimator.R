#!/usr/bin/env Rscript
# Apply proDA::median_normalization(spike_in_rows = complete-case rows) to the
# unnormalised log2 matrix (layers['lognorm'], exported by
# normalisation_estimator.py). Writes the per-sample offsets proDA applies.
# Usage: Rscript normalisation_estimator.R <lognorm.tsv> <out_offsets.tsv>
suppressPackageStartupMessages(library(proDA))
a <- commandArgs(trailingOnly = TRUE)
d <- read.delim(a[[1]], check.names = FALSE, na.strings = "NA")
X <- as.matrix(d[, -1]); rownames(X) <- d$protein_id; storage.mode(X) <- "double"
cc <- rowSums(is.na(X)) == 0
N <- median_normalization(X, spike_in_rows = cc)
off <- apply(N - X, 2, function(v) unique(round(v[is.finite(v)], 10)))
stopifnot(all(lengths(off) == 1))   # one additive shift per sample
write.table(data.frame(sample = colnames(X), proda_shift = unlist(off), n_reference = sum(cc)),
            a[[2]], sep = "\t", quote = FALSE, row.names = FALSE)
