\name{simulate_mflr}
\alias{simulate_mflr}
\title{Simulate the six-predictor designs from the paper}
\description{Generate curves, responses, and a known coefficient operator under any of the four coefficient structures and either of two covariance models.}
\usage{
simulate_mflr(n = 100L, structure = c("dense_shared", "sparse_independent",
              "sparse_shared", "dense_full"), design = c("columnwise", "nonseparable"),
              seed = NULL, modes = 64L, n_grid = 257L, snr = 3)
}
\arguments{
\item{n}{Number of observations. The paper uses 100, 200, and 400.}
\item{structure}{Dense shared (rank two); sparse independent (rank three); sparse shared (rank one); or dense full (rank six). In each sparse design only predictors 1, 3, 5 are active.}
\item{design}{Independent predictor channels by mode, or Toeplitz channel correlations alternating between 0.2 and 0.6 by mode.}
\item{seed}{Optional nonnegative integer for the observation sample. With a seed, the caller's random state is restored. The truth is fixed separately by structure.}
\item{modes}{Number of predictor sine modes (at least 12).}
\item{n_grid}{Number of equally spaced time points, at least \code{modes + 2}.}
\item{snr}{Positive ratio of population signal variance to error variance.}
}
\value{A list with \code{x}, \code{y}, \code{grid}, \code{beta} (true coefficient curves), \code{B} (true RKHS coefficient coordinates in the sine basis), \code{rank}, \code{active}, \code{signal} (conditional mean), \code{signal_variance}, \code{noise_variance}, \code{structure} and \code{design}. The simulator does not use the true rank to fit an estimator. To fit the paper's simulation kernel, use \code{kernel = "sine"}.}
\seealso{\code{\link{mflr_kernel}} for the simulation and application kernels.}
\examples{
z <- simulate_mflr(20, "sparse_shared", "nonseparable", seed = 101)
c(z$rank, z$active)
}
