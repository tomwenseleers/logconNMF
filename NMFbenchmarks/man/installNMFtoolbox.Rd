\name{installNMFtoolbox}
\alias{installNMFtoolbox}
\title{Install an optional original MATLAB benchmark backend}
\usage{
installNMFtoolbox(method = c("MCR-ALS", "PARAFAC2"), dest = tool_cache(),
  file = NULL)
}
\arguments{
\item{method}{The Jaumot, de Juan and Tauler MCR-ALS 2.0 toolbox or Cohen and Bro's flexible PARAFAC2 script.}
\item{dest}{Installation parent directory, defaulting to the per-user R data directory.
Set \code{options(NMFbenchmarks.toolbox_dir = path)} for shared or custom installations.}
\item{file}{Optional local copy of the upstream RAR archive or MATLAB script for offline installation.}
}
\description{Reuse an existing installation or download the pinned author release, verify its
SHA-256 digest and install in the user cache. MCR-ALS requires a RAR-capable extractor,
such as bsdtar, 7-Zip or unar. MATLAB must be installed and licensed separately.
Set \env{MCR_ALS_TOOLBOX} or \env{PARAFAC2_TOOLBOX} to use a custom installation.}
\value{Invisibly returns the directory containing the solver entry point.}
\examples{
\dontrun{
installNMFtoolbox("MCR-ALS")
benchmarkNMFWindow(2, "MCR-ALS", rank = 8, unimodal = TRUE)
}
}
