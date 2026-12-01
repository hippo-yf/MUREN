\name{rat_tox_thi}
\alias{rat_tox_thi}
\docType{data}
\title{Rat Toxicogenomics RNA-seq Counts}
\description{
Example RNA-seq read counts from the rat toxicogenomics data described by
Munro et al. (2014), used to demonstrate MUREN normalization.
}
\usage{data(rat_tox_thi)}
\format{
A data.frame with 16,590 rows and seven columns:
\describe{
  \item{Feature}{Feature identifier, including ERCC spike-in identifiers.}
  \item{THI_1, THI_2, THI_3}{Raw read counts for three treatment samples.}
  \item{CTL_1, CTL_2, CTL_3}{Raw read counts for three control samples.}
}
Rows represent measured features; count columns are unnormalized read counts.
}
\source{
Munro SA, Lund SP, Pine PS, et al. (2014). Assessing technical performance in
differential gene expression experiments with external spike-in RNA control
ratio mixtures. Nature Communications 5, 5125.
\doi{10.1038/ncomms6125}
}
\examples{
data(rat_tox_thi)
dim(rat_tox_thi)
head(rat_tox_thi)
}
\keyword{datasets}
