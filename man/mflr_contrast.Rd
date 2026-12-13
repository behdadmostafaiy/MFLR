\name{mflr_contrast}
\alias{mflr_contrast}
\title{Estimate one prespecified integrated coefficient contrast}
\description{Cross-fit a regular linear functional using unrestricted spectral pilots and an empirical Riesz score. This implements the original-pilot corollary for a single fixed integrated contrast.}
\usage{
mflr_contrast(x, y, weights, b, constant = 1, grid = NULL,
              method = c("SF", "UF", "EN"), u = 1, kernel = "sobolev",
              fold_id = NULL, level = 0.95, control = mflr_control())
}
\arguments{
\item{x,y,grid,method,u,kernel,control}{As in \code{\link{mflr}}. Choose one fixed kernel and, for EN, a fixed shape in advance.}
\item{weights}{Fixed contrast functions on the grid (time by predictor), or a vector for a single predictor. The target is the sum of integrals of these functions times their respective coefficient curves.}
\item{b}{Prespecified spectral decay exponent, strictly greater than one, as assumed for the original-pilot corollary. Not the kernel bandwidth.}
\item{constant}{Positive constant multiplying the deterministic training penalty.}
\item{fold_id}{Prespecified fold labels, independent of the observations, with training and validation fractions bounded away from zero in the asymptotic construction. Default: cyclic labels in at most five folds.}
\item{level}{Nominal confidence level.}
}
\details{
On a training fold of size \eqn{s}, the pilot uses \eqn{\mu=c s^{-b/(b+1)}}. The dual score uses centered empirical covariance plus \eqn{I/s}. On each held-out observation the correction is the product of its score and residual. The standard error uses the mean of the squared corrections divided by the total sample size, followed by a square root.
The paper assumes independent and identically distributed observations, the specified moment and spectral conditions, \eqn{h\in\mathrm{Ran}(A^{1/2})} for the population contrast representer, and positive asymptotic variance. These conditions are not verified by software. Coverage is not asserted for post-selection contrasts, dependent time series, or arbitrary discretization error. Supply different inference methods for such settings.
}
\value{A list with \code{estimate}, \code{std_error}, \code{conf_int}, \code{level}, fold \code{diagnostics}, and the per-observation \code{score}, \code{residual}, \code{plugin} and \code{fold_id}. A zero variance estimate produces an unavailable interval.}
\examples{
set.seed(12)
z <- rnorm(30)
X <- outer(z, rep(1, 5))
ans <- mflr_contrast(X, 1 + .6*z + rnorm(30), rep(1, 5), b = 2,
                     kernel = matrix(1, 5, 5), method = "UF")
ans$estimate
}
