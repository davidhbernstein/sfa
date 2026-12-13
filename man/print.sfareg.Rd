\name{print.sfareg}
\alias{print.sfareg}
\title{Print method for "sfareg" objects}
\description{Compact display of a stochastic frontier fit, as returned by \code{\link{sfm}}, \code{\link{psfm}}, \code{\link{zsfm}} or \code{\link{ttsfm}}.}
\usage{\method{print}{sfareg}(x, \dots)}
\arguments{
\item{x}{An object of class \code{"sfareg"}, as returned by \code{\link{sfm}}, \code{\link{psfm}}, \code{\link{zsfm}} or \code{\link{ttsfm}}.}
\item{\dots}{Additional arguments passed to other methods}
}
\details{Prints the model name, the formula, the time the fit took, the \code{out} matrix of estimates with their standard errors and t-values, and the value of the objective at the optimum, labelled as a log likelihood only where it is one (a robust fit's divergence, a penalised log likelihood and TTNLS's residual sum of squares are named as such). Notes follow where they apply: the optimizer's convergence code, a variance scale on the zero boundary, and parameters that have no standard error. \code{\link{summary.sfareg}} prints the same display, without the model name line.}
\value{Invisibly returns \code{x}, having printed it as a side effect.}
\author{David H. Bernstein}
\seealso{\code{\link{summary.sfareg}}, \code{\link{sfareg-methods}}}
\examples{
\donttest{
library(sfa)     

cs_data_trial   <- data_gen_cs(N= 1000, rand   = 1,  sig_u  = 0.3, sig_v  = 0.3, 
cons   = 0.5,       beta1  = 0.5,   beta2  = 0.5, a      = 4, mu     = 1)

cs.nhnz     <-  sfm(formula    = y_pcs_z ~ x1 +x2| z,    model_name = "NHN_Z",
                    data       = cs_data_trial,          PSopt      = TRUE)
print(cs.nhnz)
}
}
