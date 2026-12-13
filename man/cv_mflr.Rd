\name{cv_mflr}
\alias{cv_mflr}
\alias{print.cv_mflr}
\alias{mflr_grid}
\alias{forward_splits}
\title{Select penalties and optionally a kernel using validation observations}
\description{Compare configurations on identical splits using mean squared prediction error, then refit the selected configuration on every development observation supplied.}
\usage{
cv_mflr(x, y, grid = NULL, method = c("SF", "UF", "EN"),
        kernels = "sobolev", ratios = mflr_grid()$ratios, u = mflr_grid()$u,
        folds = 5L, fold_id = NULL, splits = NULL, control = mflr_control())
\method{print}{cv_mflr}(x, ...)
mflr_grid(study = c("general", "simulation", "acetone", "ozone"))
forward_splits(period, validate = NULL)
}
\arguments{
\item{x,y,grid,method,control}{As in \code{\link{mflr}}; for printing, \code{x} is a validated fit.}
\item{kernels}{A vector of built-in kernel names or a named list of fixed Gram matrices, names or grid functions. Functions must depend only on the supplied grid and fixed hyperparameters.}
\item{ratios}{Positive relative penalty strengths.}
\item{u}{Nonnegative shapes for EN. Ignored for the two Frobenius fits.}
\item{folds}{Number of random balanced folds if no splits or fold labels are supplied. Set the random seed for repeatability.}
\item{fold_id}{One fold label per observation. Equal labels stay together.}
\item{splits}{Alternatively, a list of lists with integer vectors \code{train} and \code{validation}. Rows need not all be validated but each must occur somewhere. Never pass the external test set.}
\item{period}{Numeric periods or dates, one per observation.}
\item{validate}{Distinct periods to validate; training includes only strictly earlier periods. By default, all periods after the earliest.}
\item{study}{The short general-purpose grid or one of the three grids from the paper.}
\item{...}{Unused.}
}
\details{
Let \eqn{G=2D' y_c/n} in matrix form on each training split; \eqn{D} and \eqn{y_c} are centered using that split. The scale is the Frobenius norm of \eqn{G} for SF and EN, and the Schatten-4 norm of \eqn{G} for UF. Each scale is bounded below by \eqn{10^{-12}}. The effective penalty is the ratio times this scale; EN divides the result by \eqn{h_u(1)}. A kernel matrix can be computed once because its entries only involve the common time grid. Data-adaptive preprocessing is not an argument: do not estimate preprocessing on validation or test rows.
The criterion pools the squared errors over validation observations, counting each appearance if splits overlap across folds. A candidate is eligible only when all its fits reach their numerical target. Exact ties use the first kernel, then the first supplied shape, then the largest ratio. The full-sample penalty is recalibrated from the selected ratio. Comparing kernels is an optional predictive extension; it is not part of the fixed-kernel rate theorems.
}
\value{\code{cv_mflr} returns a fitted \code{mflr} with additional fields \code{selected}, \code{cv} (all configurations), \code{fold_sse}, \code{fold_errors}, \code{validation_sizes}, and \code{splits}. \code{mflr_grid} returns vectors \code{ratios} and \code{u}; \code{forward_splits} returns a split list.}
\examples{
d <- simulate_mflr(24, seed = 11, modes = 12, n_grid = 17)
f <- cv_mflr(d$x, d$y, d$grid, "UF", kernels = c("sobolev", "sine"),
             ratios = c(.3, .1), fold_id = rep(1:3, 8))
f$selected
forward_splits(rep(2018:2020, each = 3))
}
