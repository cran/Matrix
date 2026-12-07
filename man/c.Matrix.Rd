\name{c.sparseVector} % change to c.Matrix once that is exported
%% \alias{c.Matrix} % not yet
\alias{c.sparseVector}
%% \alias{cbind.Matrix} % not yet
%% \alias{rbind.Matrix} % not yet
\title{Concatenate Vectors}
\description{
  Function \code{\link{c}} is primitive and internally generic but it
  dispatches only on its first argument.  A corollary is that
  \code{c(x, \dots)} does \emph{not} dispatch the S4 method with
  signature \code{x="\linkS4class{sparseVector}"} if \code{x} is not a
  \code{sparseVector} object, even if a \code{sparseVector} object
  appears later in the call as a component of \code{\dots}.

  S3 method \code{c.sparseVector} is registered \emph{and exported} to
  enable users to bypass internal dispatch.
}
\usage{
\method{c}{sparseVector}(\dots)
}
\arguments{
  \item{\dots}{
    objects inheriting from virtual class
    \code{\linkS4class{sparseVector}}; objects that can be so coerced,
    such as traditional vectors of logical, numeric, or complex type;
    or \code{NULL}.  \code{NULL} arguments are ignored.}
}
\value{
  A \code{\linkS4class{sparseVector}} object representing the
  concatenation of the non-\code{NULL} arguments (after coercion).  The
  data type of the return value is the data type with the greatest range
  among the data types of the arguments.  The sequence is pattern <
  logical < integer < double < complex.

  The return value is \code{NULL} if there is no non-\code{NULL}
  argument.
}
\examples{
(x <- new("dsparseVector", length=6L, i=c(2L, 3L), x=c(2, 3)))
(y <- c(FALSE, TRUE, FALSE))
(xy <- c.sparseVector(x, y))
(yx <- c.sparseVector(y, x))
c(x, y) # dispatches 'c.sparseVector'
c(y, x) # dispatches internal default method

xy. <- new("dsparseVector", length=9L, i=c(x@i, 6L+2L), x=c(x@x, 1))
yx. <- new("dsparseVector", length=9L, i=c(2L, 3L+x@i), x=c(1, x@x))
stopifnot(identical(xy, xy.),
          identical(yx, yx.),
          identical(yx, c.sparseVector(NULL, NULL, y, NULL, x)),
          is.null(c.sparseVector(NULL, NULL, NULL)))
}
%% \keyword{array} % not yet
\keyword{manip}
