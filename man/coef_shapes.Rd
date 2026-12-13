\name{coef_shapes}
\alias{coef_shapes}
\title{Summarize common directions among the fitted coefficient functions}
\description{Factor the fitted coefficient curves into shapes and predictor loadings.}
\usage{coef_shapes(object, metric = c("L2", "RKHS"), tol = 1e-6)}
\arguments{
\item{object}{A fitted \code{\link{mflr}} or \code{\link{cv_mflr}} model.}
\item{metric}{Use quadrature-weighted L2 geometry on the observation grid, or the fitted reproducing kernel Hilbert space geometry.}
\item{tol}{Relative singular-value cutoff for displaying directions, in \eqn{[0,1)}.}
}
\details{
The reported rank counts singular values strictly greater than \code{tol} times the largest. It is a numerical summary, not an estimator of predictor support. A rank-one coefficient can have every predictor active. Individual directions are not identified within a tied singular subspace. The signs in this display make the largest absolute loading in each direction positive.
}
\value{A list with \code{rank}, \code{singular_values}, \code{share} (each squared singular value divided by their sum), \code{shapes} (one column per retained direction on the grid), \code{loadings} (predictors by directions), \code{metric}, and \code{grid}. \code{tcrossprod(shapes, loadings)} reconstructs the coefficient curves up to the omitted directions. Shares describe coefficient energy, not variance explained in the response; shares of a zero coefficient are undefined.}
\examples{
d <- simulate_mflr(25, seed = 4, modes = 12, n_grid = 19)
f <- mflr(d$x, d$y, d$grid, "EN", ratio = .1, u = 1)
coef_shapes(f)$share
}
