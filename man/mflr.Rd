\name{mflr}
\alias{mflr}
\alias{coef.mflr}
\alias{predict.mflr}
\alias{print.mflr}
\title{Fit a multiple functional linear model}
\description{Estimate a scalar response from several curves observed on one grid. The three penalties act on singular values of the matrix of coefficient functions in a common reproducing kernel Hilbert space (RKHS).}
\usage{
mflr(x, y, grid = NULL, method = c("SF", "UF", "EN"), mu = NULL,
     u = 1, kernel = "sobolev", control = mflr_control(), ratio = NULL)
\method{coef}{mflr}(object, ...)
\method{predict}{mflr}(object, newdata, grid = object$grid, ...)
\method{print}{mflr}(x, ...)
}
\arguments{
\item{x}{A numeric array (observations by time points by predictors), a matrix for one predictor, or a list of equally sized observations-by-time matrices. For the print method, a fitted model. Curves and responses must be finite.}
\item{y}{Numeric vector of scalar responses.}
\item{grid}{Strictly increasing observation times, common to every curve. If omitted in a fit, an equally spaced grid from zero to one.}
\item{method}{Squared Frobenius (SF), unsquared Frobenius (UF), or matrix elastic net (EN).}
\item{mu}{Positive effective coefficient in front of the profiled penalty. Supply either \code{mu} or \code{ratio}.}
\item{u}{Nonnegative EN shape parameter. Zero gives SF. Ignored for SF and UF.}
\item{kernel}{A built-in name, a fixed positive semidefinite Gram matrix on the grid, or a function of the grid returning that matrix. See \code{\link{mflr_kernel}}.}
\item{control}{Numerical controls from \code{\link{mflr_control}}.}
\item{ratio}{Positive multiplier of the training gradient scale, as in \code{\link{cv_mflr}}.}
\item{object}{A fitted model.}
\item{newdata}{New curves in the training format on the same grid. Named predictors are matched by name; if training used unnamed predictors, preserve their order. Omit for fitted values.}
\item{...}{Unused.}
}
\details{
The objective is centered mean squared error plus \eqn{\mu P(B)}. For singular values \eqn{s_j} of the RKHS coefficient matrix, SF uses \eqn{\sum_j s_j^{4/3}} and UF uses \eqn{(\sum_j s_j^{4/3})^{3/4}}. EN uses \eqn{\sum_j h_u(s_j)} with
\eqn{h_u(s)=\min_{l\ge 0} (2s^2/(3l)+l^2/3+ul)}; the value at zero is zero. At positive \eqn{s}, \eqn{l^3+3ul^2/2=s^2}. The intercept is unpenalized. Curve integrals use trapezoidal weights in the units of \code{grid}; predictor units are otherwise unchanged. The package does not fit sparsely observed subject-specific grids or select a coordinate support.
}
\value{An object of class \code{mflr}. \code{coef()} gives grid-by-predictor coefficient values; \code{predict()} gives scalar predictions. Fields include \code{B} (coefficient matrix in RKHS coordinates), \code{coupling} (the fitted coupling matrix at the paper's scale \eqn{a=1}), \code{intercept}, \code{mu}, \code{u}, \code{kernel_rank}, \code{discarded_positive}, \code{certificate} (primal, dual, gap, roundoff allowance), \code{zero_rule} (gradient norm at zero, threshold and whether the exact discretized zero condition holds, evaluated in floating point), \code{target}, \code{iterations}, \code{converged}, and fitted values and residuals. An uncertified fixed-parameter fit is returned with a warning.}
\examples{
d <- simulate_mflr(25, seed = 12, modes = 12, n_grid = 19)
fit <- mflr(d$x, d$y, d$grid, "UF", ratio = .1, kernel = "sine")
head(predict(fit))
dim(coef(fit))
}
\seealso{\code{\link{cv_mflr}}, \code{\link{coef_shapes}}}
