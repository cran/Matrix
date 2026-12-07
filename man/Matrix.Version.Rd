\name{Matrix.Version}
\alias{Matrix.Version}
\title{Version Information}
\description{
  \code{Matrix.Version} provides detailed information about the version
  of package \pkg{Matrix} currently loaded.  It is inspired by
  \code{\link{R.Version}}.
}
\usage{
Matrix.Version()
}
\value{
  A list with components:
  \item{package}{the version of \pkg{Matrix} currently loaded}
  \item{abi}{the corresponding ABI version, to be considered by any
    package that lists \pkg{Matrix} in the \code{LinkingTo} field of its
    \file{DESCRIPTION} file and any package that calls \proglang{C}
    routines registered by \pkg{Matrix}.}
  \item{suitesparse}{the version of the SuiteSparse collection of
    libraries from which internal library sources were derived.}
  \code{package}, \code{abi}, and \code{suitesparse} are represented as
  \code{\link{numeric_version}} objects.  The same version numbers are
  available as \proglang{C} preprocessor macros from an installed header
  file; see \sQuote{Examples}.
}
\examples{
\dontdiff{
(Mv <- Matrix.Version())
stopifnot(identical(Mv[["package"]], packageVersion("Matrix")))

(Mvh <- system.file("include", "Matrix", "version.h",
                    package = "Matrix", mustWork = TRUE))
\dontrun{
file.show(Mvh)
}
}
}
\keyword{programming}
