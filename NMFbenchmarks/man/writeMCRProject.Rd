\name{writeMCRProject}
\alias{writeMCRProject}
\title{Open the same observations in the original MCR-ALS 2.0 graphical workflow}
\usage{writeMCRProject(Y, directory, toolbox = NULL)}
\arguments{
\item{Y}{One scan-by-ion matrix or an ordered list with common channels.}
\item{directory}{Directory in which to create \file{window.mat} and \file{open_window.m}.}
\item{toolbox}{Path to an installation of the full MATLAB toolbox.}
}
\description{Run the generated script in MATLAB to open the authors' graphical
interface, choose matrix \code{D} from the workspace and inspect the native
SVD or EFA options. The vector \code{row_end} records the sample boundaries
of the vertically augmented matrix. The R benchmark can reproduce a chosen
rank by accepting that integer.}
\value{Named paths to the script and data file, returned invisibly.}
