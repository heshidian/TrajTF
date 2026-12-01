# Source this file in R or RStudio after installing TrajTF.
library(TrajTF)
example_dir <- system.file("extdata", "example", package = "TrajTF")
if (!nzchar(example_dir)) stop("Example data files are missing")

config <- tfcre_config()
config$plot$enabled <- TRUE
config$plot$top_n <- 20
output_dir <- file.path(getwd(), "TrajTF_example_output")

fit <- tfcre_run(
  gene_file = file.path(example_dir, "gene_expression.rds"),
  motif_file = file.path(example_dir, "motif_activity.rds"),
  trajectory_file = file.path(example_dir, "trajectory.tsv"),
  pairs_file = file.path(example_dir, "tf_target_pairs.tsv"),
  config = config,
  outdir = output_dir,
  gene_measure = "synthetic expression",
  motif_measure = "synthetic motif activity")

print(fit$selected[, c("TF", "n_targets", "selected")])
cat("Heatmap: ", file.path(output_dir, "selected_tf_heatmaps.pdf"), "\n", sep = "")
