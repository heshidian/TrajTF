\name{tfcre_run}
\alias{tfcre_run}
\alias{tfcre_read_four}
\title{Score TF motif and candidate-target timing along pseudotime}
\usage{
tfcre_run(gene_file, motif_file, trajectory_file, pairs_file,
          config, outdir,
          gene_measure = "user-supplied gene matrix; measure unspecified",
          motif_measure = "user-supplied motif activity; measure unspecified",
          check_only = FALSE)
tfcre_read_four(gene_file, motif_file, trajectory_file, pairs_file,
                gene_measure = "user-supplied gene matrix; measure unspecified",
                motif_measure = "user-supplied motif activity; measure unspecified")
}
\arguments{
\item{gene_file}{RDS numeric matrix, genes in rows and cells in columns.}
\item{motif_file}{RDS numeric matrix, TF motifs in rows and cells in columns.}
\item{trajectory_file}{TSV with cell and numeric pseudotime columns.}
\item{pairs_file}{TSV with TF and Target columns, one pair per row.}
\item{config}{A parameter list or JSON configuration path.}
\item{outdir}{Directory for result files.}
\item{gene_measure}{Label describing the gene matrix measurement.}
\item{motif_measure}{Label describing the motif activity measurement.}
\item{check_only}{Validate inputs without scoring or writing output.}
}
\description{Validate four aligned single-cell inputs, aggregate them along
pseudotime, calculate running scores, correlations and AUC, and select TFs.}
\value{\code{tfcre_read_four} returns an input bundle. \code{tfcre_run}
invisibly returns a list of scores, selected TFs, running-score matrices
and binned profiles. With \code{check_only = TRUE}, it returns the
validated input bundle invisibly.}
\examples{
example_dir <- system.file("extdata", "example", package = "TrajTF")
cfg <- tfcre_config()
fit <- tfcre_run(
  gene_file = file.path(example_dir, "gene_expression.rds"),
  motif_file = file.path(example_dir, "motif_activity.rds"),
  trajectory_file = file.path(example_dir, "trajectory.tsv"),
  pairs_file = file.path(example_dir, "tf_target_pairs.tsv"),
  config = cfg,
  outdir = file.path(tempdir(), "trajtf-example"))
fit$selected$TF
}
