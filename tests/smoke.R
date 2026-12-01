library(TrajTF)
tmp <- tempfile("tfcre-package-")
dir.create(tmp)
cells <- paste0("cell", seq_len(10L))
gene <- rbind(TF1 = c(0, 0, 1, rep(2, 7)),
              target1 = c(rep(0, 4), 1, rep(2, 5)))
motif <- rbind(TF1 = c(rep(0, 3), 1, rep(2, 6)))
colnames(gene) <- colnames(motif) <- cells
saveRDS(gene, file.path(tmp, "gene.rds"))
saveRDS(motif, file.path(tmp, "motif.rds"))
write.table(data.frame(cell = cells, pseudotime = c(0, seq(1.2, 9.2, by = 1))),
            file.path(tmp, "trajectory.tsv"), sep = "\t", row.names = FALSE,
            quote = FALSE)
write.table(data.frame(TF = "TF1", Target = "target1"),
            file.path(tmp, "pairs.tsv"), sep = "\t", row.names = FALSE,
            quote = FALSE)
config <- tfcre_config("example_cell")
stopifnot(identical(config$binning$n_breaks, 50L))
stopifnot(all(vapply(config$clip, identical, logical(1L), c(-1.5, 1.5))))
stopifnot(all(vapply(config$plot[c("tf_gene_clip", "motif_clip", "target_clip")],
                     identical, logical(1L), c(-1.5, 1.5))))
fit <- tfcre_run(file.path(tmp, "gene.rds"), file.path(tmp, "motif.rds"),
                 file.path(tmp, "trajectory.tsv"), file.path(tmp, "pairs.tsv"),
                 config, file.path(tmp, "results"))
stopifnot(nrow(fit$scores) == 1L, identical(fit$selected$TF, "TF1"),
          file.exists(file.path(tmp, "results", "run_manifest.json")))
matrices <- readRDS(file.path(tmp, "results", "heatmap_matrices.rds"))
stopifnot(identical(names(matrices),
                    c("tf_expression", "motif_activity", "mean_target_expression")),
          all(vapply(matrices, nrow, integer(1L)) == 1L),
          all(vapply(matrices, ncol, integer(1L)) == nrow(fit$profiles$gene)),
          all(vapply(matrices, function(x) identical(rownames(x), "TF1"), logical(1L))))
plot_config <- config
plot_config$plot$tf_gene_clip <- c(-0.25, 0.25)
plot_config$plot$motif_clip <- c(-0.5, 0.5)
plot_config$plot$target_clip <- c(-0.75, 0.75)
plot_fit <- tfcre_run(file.path(tmp, "gene.rds"), file.path(tmp, "motif.rds"),
                      file.path(tmp, "trajectory.tsv"), file.path(tmp, "pairs.tsv"),
                      plot_config, file.path(tmp, "different_plot_clips"))
plot_matrices <- readRDS(file.path(tmp, "different_plot_clips", "heatmap_matrices.rds"))
stopifnot(identical(fit$scores, plot_fit$scores),
          max(abs(plot_matrices$tf_expression)) <= 0.25,
          max(abs(plot_matrices$motif_activity)) <= 0.5,
          max(abs(plot_matrices$mean_target_expression)) <= 0.75,
          !identical(matrices$tf_expression, plot_matrices$tf_expression),
          !identical(matrices$motif_activity, plot_matrices$motif_activity),
          !identical(matrices$mean_target_expression, plot_matrices$mean_target_expression))
if (requireNamespace("ComplexHeatmap", quietly = TRUE) &&
    requireNamespace("RColorBrewer", quietly = TRUE)) {
  config$plot$enabled <- TRUE
  tfcre_run(file.path(tmp, "gene.rds"), file.path(tmp, "motif.rds"),
            file.path(tmp, "trajectory.tsv"), file.path(tmp, "pairs.tsv"),
            config, file.path(tmp, "plotted"))
  stopifnot(file.exists(file.path(tmp, "plotted", "selected_tf_heatmaps.pdf")))
}

example_dir <- system.file("extdata", "example", package = "TrajTF")
stopifnot(nzchar(example_dir))
example_config <- tfcre_config()
example_fit <- tfcre_run(
  file.path(example_dir, "gene_expression.rds"),
  file.path(example_dir, "motif_activity.rds"),
  file.path(example_dir, "trajectory.tsv"),
  file.path(example_dir, "tf_target_pairs.tsv"),
  example_config, file.path(tmp, "bundled_example"))
stopifnot(identical(example_fit$selected$TF, sprintf("TF%02d", seq_len(20L))))
