\name{mflr_kernel}
\alias{mflr_kernel}
\alias{mflr_control}
\title{Kernel matrices and numerical controls}
\description{Construct a common time-domain kernel or set stopping and eigenspace tolerances.}
\usage{
mflr_kernel(grid, type = c("sobolev", "sine", "gaussian", "matern32"),
            bandwidth = 0.25, modes = NULL)
mflr_control(tol = 1e-8, maxit = 5000L, eigen_tol = 1e-12)
}
\arguments{
\item{grid}{Strictly increasing common times.}
\item{type}{Name of the kernel.}
\item{bandwidth}{Positive length scale for Gaussian or Matern 3/2, in fractions of the observed time span.}
\item{modes}{Number of sine modes. Default: number of grid points minus two, with a minimum of one.}
\item{tol}{Positive relative numerical tolerance.}
\item{maxit}{Maximum number of iterations per fit.}
\item{eigen_tol}{Relative threshold for retaining kernel eigenvalues; in \eqn{[0,1)}.}
}
\details{
Built-in kernels rescale time to \eqn{[0,1]}.
The \code{"sobolev"} kernel used in the two applications is the reproducing kernel of the full space \eqn{H^1[0,1]} with squared norm \eqn{\int_0^1 f(t)^2\,dt + \pi^{-2}\int_0^1 f'(t)^2\,dt}{integral(f^2) + integral((f')^2)/pi^2}.
The first term controls magnitude and the second controls variation over time; neither endpoint value is fixed.
Rescaling the kernel in Tutaj (2019, Section 2.2, equation (12)) from \eqn{[0,\pi]} to \eqn{[0,1]} and using symmetry gives
\deqn{K(s,t)=\frac{\pi\cosh(\pi\min(s,t))\cosh(\pi(1-\max(s,t)))}{\sinh(\pi)}.}{K(s,t) = pi * cosh(pi * min(s,t)) * cosh(pi * (1 - max(s,t))) / sinh(pi).}
Indeed, for \eqn{g(x)=f(x/\pi)} the usual squared Sobolev norm of \eqn{g} on \eqn{[0,\pi]} is \eqn{\pi} times the squared norm above, giving the factor \eqn{\pi} in the kernel.
The factor \eqn{\pi^{-2}} in the norm gives eigenvalues \eqn{1/(1+j^2)} in the orthonormal cosine basis, starting at \eqn{j=0} for the constant function.

The \code{"sine"} kernel used for the simulation is a finite expansion in \eqn{\sqrt{2}\sin(j\pi t)}, with the same weights \eqn{1/(1+j^2)} for \eqn{j\ge 1}{j >= 1}.
Its infinite counterpart has the same Sobolev norm on the subspace \eqn{H_0^1[0,1]} of functions that vanish at both endpoints.
On the paper's 257 equally spaced grid points, the first 255 sine modes form a complete orthonormal system on the interior points under trapezoidal quadrature.
This includes the 64 modes used to generate predictors, without confining the fit to the 12 modes used for the true coefficients.

The Gaussian kernel is \eqn{\exp(-d^2/2)} and Matern 3/2 is \eqn{(1+\sqrt{3}d)\exp(-\sqrt{3}d)} for scaled distance \eqn{d}.
Custom kernels are evaluated on original times.
Small positive eigenvalues below the numerical cutoff and roundoff-level negative eigenvalues are dropped; materially indefinite matrices are rejected.
A fit is certified when both the nonnegative primal-dual gap and its roundoff allowance are no greater than \code{tol} times the mean squared centered response (floored at \eqn{10^{-12}}). This measures optimization error for the discretized problem, not error from numerical integration or prediction uncertainty.
}
\value{\code{mflr_kernel} returns a symmetric grid-by-grid matrix; \code{mflr_control} returns a list.}
\references{
Tutaj, E. (2019). Some Particular Norm in the Sobolev Space \eqn{H^1[a,b]}.
\emph{Complex Analysis and Operator Theory}, \bold{13}, 1931--1947.
\doi{10.1007/s11785-019-00893-3}.
}
\examples{
t <- seq(0, 1, length.out = 15)
K <- mflr_kernel(t, "matern32", bandwidth = .3)
dim(K)
}
