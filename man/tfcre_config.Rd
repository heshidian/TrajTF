\name{tfcre_config}
\alias{tfcre_config}
\alias{tfcre_read_config}
\title{Load a TF-CRE-target scoring configuration}
\usage{
tfcre_config(preset = "example_cell")
tfcre_read_config(path)
}
\arguments{
\item{preset}{Name of a configuration bundled with the package.}
\item{path}{Path to a JSON configuration file.}
}
\description{Load and, for a user file, validate the binning, preprocessing,
curve clipping, screening, error-handling and plotting parameters.}
\value{A named list of configuration parameters.}
\examples{
cfg <- tfcre_config("example_cell")
cfg$binning$n_breaks
}
