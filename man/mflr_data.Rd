\name{mflr_data}
\alias{mflr_data}
\title{Prepared acetone and Sacramento ozone application data}
\description{Read either application dataset used in the paper. No download is needed.}
\usage{mflr_data(study = c("acetone", "ozone"))}
\arguments{\item{study}{The acetone gas sensor experiment or the Sacramento ozone forecast.}}
\value{A list with \code{x} (observations by times by predictors), \code{y}, \code{grid}, \code{unit}, the original \code{split} labels and observation metadata \code{meta}. Ozone also includes \code{sites} and \code{hours}.}
\details{Acetone has 58 exposures, 75 time bins and 16 sensors. The response is acetone concentration (volume percent). Three batches (39 exposures) supplied the initial fit, 11 exposures supplied validation, and 8 exposures formed the test set. Sacramento has 262 days, 15 hourly readings and five sites. Each row predicts the next afternoon's mean ozone (ppb) at Del Paso Manor. Validate summers 2006 through 2008 on earlier summers, refit on 195 pre-2009 days and test on the 67 days in 2009. See the installed \file{examples/applications.R} for the fitting and scoring code.}
\source{Acetone: A. Ziyatdinov and J. Fonollosa, Gas sensor array under flow modulation, UCI Machine Learning Repository, \doi{10.24432/C5BG7G} (CC BY 4.0). Each group of 100 raw readings per sensor and exposure was averaged here. Related article: Ziyatdinov et al. (2015), \doi{10.1016/j.dib.2015.02.016}. Ozone: US EPA, Air Quality System, hourly ozone records for 2005--2009. Data sources, license and modifications are recorded in the installed \file{extdata/NOTICE}.}
\examples{
a <- mflr_data("acetone")
dim(a$x)
table(a$split)
o <- mflr_data("ozone")
table(o$meta$year)
}
