#!/usr/bin/env Rscript
# Run from the TrajTF repository root to regenerate the four example inputs.
out <- file.path("inst", "extdata", "example")
dir.create(out, recursive = TRUE, showWarnings = FALSE)
cells <- sprintf("cell%02d", seq_len(36L))
pt <- 0:35
rise <- function(center, width, scale) scale / (1 + exp(-(pt - center) / width))
ids <- seq_len(20L)
tfs <- sprintf("TF%02d", ids)
target_a_names <- sprintf("Target%02dA", ids)
target_b_names <- sprintf("Target%02dB", ids)
onset <- 4 + (ids - 1L) * 0.5
make_rows <- function(delay, width, scale) {
  t(vapply(ids, function(i) rise(onset[i] + delay, width, scale + i / 10),
           numeric(length(pt))))
}
tf_expression <- make_rows(0, 2.2, 8)
motif <- make_rows(7.5, 2.2, 5)
target_a <- make_rows(15, 2.3, 7)
target_b <- make_rows(15.8, 2.3, 7)
rownames(tf_expression) <- rownames(motif) <- tfs
rownames(target_a) <- target_a_names
rownames(target_b) <- target_b_names
gene <- rbind(tf_expression, target_a, target_b)
colnames(gene) <- colnames(motif) <- cells
saveRDS(gene, file.path(out, "gene_expression.rds"))
saveRDS(motif, file.path(out, "motif_activity.rds"))
utils::write.table(data.frame(cell = cells, pseudotime = pt),
                   file.path(out, "trajectory.tsv"), sep = "\t",
                   row.names = FALSE, quote = FALSE)
utils::write.table(data.frame(
  TF = rep(tfs, each = 2L),
  Target = as.vector(rbind(target_a_names, target_b_names))),
  file.path(out, "tf_target_pairs.tsv"), sep = "\t",
  row.names = FALSE, quote = FALSE)
cat("Wrote four synthetic example inputs to ", out, "\n", sep = "")
