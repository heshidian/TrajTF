# TrajTF

TrajTF is an R package for pseudotime-resolved TF–CRE–target association analysis. It is based on the biological hypothesis that TF-mediated transcriptional activation follows a temporal cascade: TF expression precedes TF binding to accessible CREs, which in turn precedes target-gene expression. To evaluate this sequence along pseudotime, TrajTF compares TF expression, motif activity, and candidate target-gene expression.

The main analysis takes four files: a gene expression matrix, a TF motif activity matrix, cell pseudotime, and a TF–target pair table. It compares TF expression, motif activity, and mean candidate target-gene expression along the trajectory.

## Algorithm schematic

![TrajTF algorithm schematic](docs/workflow.png)

## Installation

Run the following commands in R or the RStudio Console:

```r
if (!requireNamespace("remotes", quietly = TRUE)) install.packages("remotes")
remotes::install_github("heshidian/TrajTF", dependencies = c("Depends", "Imports"), upgrade = "never")
library(TrajTF)
```

The scoring functions use `data.table`, `jsonlite`, `matrixStats`, and `Matrix`. To generate heatmaps, also install the optional plotting packages in R or RStudio:

```r
if (!requireNamespace("BiocManager", quietly = TRUE)) install.packages("BiocManager")
BiocManager::install("ComplexHeatmap", ask = FALSE, update = FALSE)
if (!requireNamespace("RColorBrewer", quietly = TRUE)) install.packages("RColorBrewer")
```

## Four-file scoring input

| File | Format |
| --- | --- |
| `genes_by_cells.rds` | Numeric expression matrix; **rows = genes, columns = cells**. Include TF genes and target genes. |
| `motifs_by_cells.rds` | Numeric matrix; **rows = TF names, columns = cells**. Use a single motif activity measure. |
| `trajectory.tsv` | `cell` and numeric `pseudotime` columns; one row per cell. |
| `tf_target_pairs.tsv` | `TF` and `Target` columns; one candidate pair per row. |

Cell IDs must match exactly across the two matrices and trajectory. Each `TF` in the pair table must match a row name in both the gene and motif matrices. By default, each `Target` must match a gene row name; `errors.missing_targets = "drop"` can omit absent targets if enough remain. The TFs present in the pair table determine which TFs are scored. The four files should already represent the chosen trajectory; the package does not infer branch membership.

## Worked example

The package includes four small, synthetic input files in [`inst/extdata/example`](inst/extdata/example): gene expression, motif activity, cell pseudotime, and TF–Target pairs. They describe 36 cells and 20 TFs, each with two target genes. After installing the plotting packages above, run this directly in R or RStudio:

```r
library(TrajTF)
example_dir <- system.file("extdata", "example", package = "TrajTF")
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
  motif_measure = "synthetic motif activity"
)
fit$selected[, c("TF", "n_targets")]
file.path(output_dir, "selected_tf_heatmaps.pdf")
```

The example is designed to select all 20 TFs (`TF01`–`TF20`). The resulting [three-panel heatmap preview (20 TFs)](examples/example_heatmap.png) shows TF expression on the left, motif activity in the middle, and mean target-gene expression on the right. The same code is available in [`examples/run_example.R`](examples/run_example.R).

To analyze your own data, replace the four example file paths in `tfcre_run()` with your files, choose an `output_dir`, and adjust `config` using the parameter table below.

`tfcre_run(..., check_only = TRUE)` validates the inputs without scoring or writing files. A full run returns scores, selected TFs, running-score matrices and binned profiles invisibly. It writes `all_tf_scores.tsv`, `all_tf_scores.rds`, `selected_tfs.tsv`, `running_scores.rds`, `binned_profiles.rds`, `bin_counts.tsv`, `excluded_cells.tsv`, `input_report.tsv` and `run_manifest.json`. When TFs are selected, `heatmap_matrices.rds` contains three aligned TF-by-pseudotime matrices: TF expression, TF motif activity and mean target-gene expression. Setting `config$plot$enabled <- TRUE` also writes `selected_tf_heatmaps.pdf` with these panels from left to right.

## Parameters and defaults

`tfcre_config()` loads the bundled `example_cell` configuration. The table lists its package defaults.

| Configuration parameter | Default | Meaning |
| --- | --- | --- |
| `binning.n_breaks` | `50` | Number of equal-width pseudotime intervals, spanning `floor(min(pseudotime))` to `ceiling(max(pseudotime))`; must be at least 3. |
| `binning.boundary` | `"include_min"` | Include cells at the minimum break in the first bin. `"exclude_min"` omits cells exactly on that break. Other bins use `(lower, upper]`. |
| `binning.drop_empty` | `TRUE` | Remove bins containing no cells. If `FALSE`, an empty bin stops the run. At least three nonempty bins are required. |
| `preprocessing.gene_normalization` | `"none"` | After summing gene values within each bin, either keep the sums (`"none"`) or apply `log2(value / bin total × scale_to + 1)` (`"depth_log2"`). |
| `preprocessing.motif_normalization` | `"none"` | Apply the same choice independently to summed motif activity. `"depth_log2"` requires nonnegative values and a positive total in every bin; signed motif scores usually need `"none"`. |
| `preprocessing.scale_to` | `10000` | Multiplier in `"depth_log2"` normalization; has no effect when both normalization choices are `"none"`. |
| `preprocessing.smooth_window` | `1` | Number of consecutive bins used for a moving mean after aggregation and normalization. `1` means no smoothing; the window cannot exceed the number of nonempty bins. |
| `clip.tf_gene` | `c(-1.5, 1.5)` | Lower and upper limits for the TF expression z-score before its running score is calculated. |
| `clip.motif` | `c(-1.5, 1.5)` | Lower and upper limits for the motif activity z-score before its running score is calculated. |
| `clip.target` | `c(-1.5, 1.5)` | Lower and upper limits for the mean target-gene expression z-score before its running score is calculated. |
| `screen.pairwise_rho_min` | `0.5` | Strict lower bound for all three Spearman correlations between the TF, motif and target running-score curves. |
| `screen.time_rho_min` | `0.5` | Strict lower bound for each running-score curve's Spearman correlation with pseudotime-bin order; applied only when `require_time_trend` is `TRUE`. |
| `screen.require_time_trend` | `TRUE` | Require all three running-score curves to pass `time_rho_min`. |
| `screen.require_auc_order` | `TRUE` | Require the running-score areas under the curves to satisfy `TF expression > motif activity > mean target expression`. |
| `errors.missing_targets` | `"error"` | Stop if a target gene from the pair table is absent from the gene matrix. `"drop"` ignores absent targets, subject to `min_targets`. |
| `errors.invalid_curve` | `"error"` | Stop on too few usable targets or a zero-variance/constant curve. `"skip"` records the TF as unselected and continues. |
| `errors.min_targets` | `1` | Minimum number of target genes still present in the gene matrix for a TF to be scored. |
| `plot.enabled` | `FALSE` | Write `selected_tf_heatmaps.pdf` when at least one TF is selected. Plotting requires `ComplexHeatmap` and `RColorBrewer`. |
| `plot.top_n` | `12` | Maximum number of selected TF rows shown in the heatmap, in pair-table TF order. It does not limit scoring or the selected-TF output table. |
| `plot.tf_gene_clip` | `c(-1.5, 1.5)` | Lower and upper z-score limits for the TF-expression heatmap panel. |
| `plot.motif_clip` | `c(-1.5, 1.5)` | Lower and upper z-score limits for the motif-activity heatmap panel. |
| `plot.target_clip` | `c(-1.5, 1.5)` | Lower and upper z-score limits for the mean target-expression heatmap panel. |

## Functions

| Function | What it does | Required parameters | Optional parameters and defaults |
| --- | --- | --- | --- |
| `tfcre_config()` | Load the bundled configuration as an editable R list. | None. | `preset = "example_cell"` (the only bundled preset). |
| `tfcre_read_config()` | Read and validate a configuration from JSON. | `path`: JSON configuration file. | None. |
| `tfcre_read_four()` | Read the four input files into a cell-level input bundle. | `gene_file`: gene-by-cell RDS matrix; `motif_file`: TF-by-cell RDS matrix; `trajectory_file`: cell/pseudotime TSV; `pairs_file`: TF/Target TSV. | `gene_measure = "user-supplied gene matrix; measure unspecified"`; `motif_measure = "user-supplied motif activity; measure unspecified"` (descriptive labels). |
| `tfcre_run()` | Validate inputs, score TFs and write results to the output directory. | The same four file paths; `config`: configuration list or JSON path; `outdir`: result directory. | `gene_measure = "user-supplied gene matrix; measure unspecified"`; `motif_measure = "user-supplied motif activity; measure unspecified"` (descriptive labels); `check_only = FALSE` (`TRUE` validates without scoring or writing files). |
