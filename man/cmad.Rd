\name{cmad}
\alias{cmad}
\title{Corrected mean absolute deviation frontier}
\description{
Fits a deterministic frontier without assuming a distribution for inefficiency: a median (least absolute deviations) regression whose intercept is then moved until every observation lies on or below the frontier, or on or above it for a cost frontier.
}
\usage{cmad(formula, data, inefdec = TRUE)}
\arguments{
\item{formula}{A two-sided formula with an intercept, usually with the response in logs. There is no second equation, so \code{|} is refused.}
\item{data}{A data.frame. Rows with missing values are dropped with a warning.}
\item{inefdec}{Logical. \code{TRUE} (default) for a production frontier, \code{FALSE} for a cost frontier.}
}
\value{
An object of class \code{"dfsfa"}, which is not an \code{"sfareg"}: there is no likelihood, \eqn{\sigma_u} or \eqn{\sigma_v}. It has \code{print}, \code{summary}, \code{coef}, \code{fitted}, \code{residuals}, \code{nobs} and \code{\link{efficiency}} methods, and holds
\item{coefficients}{The frontier: the shifted intercept, then the median-regression slopes.}
\item{lad_coefficients}{The median regression before the shift.}
\item{shift}{The shift: the largest residual, or the smallest for a cost frontier.}
\item{u_hat}{Distance from the frontier, zero for the observation that sets it.}
\item{te}{\code{exp(-u_hat)}, the efficiency when the response is in logs.}
\item{fitted.values, residuals}{The frontier at each observation, and the response minus it.}
\item{rows}{The rows of \code{data} used.}
}
\details{
This is corrected OLS with a median regression in place of least squares (Kumbhakar, Wang and Horncastle 2015, section 3.3.2), and they suggest it as a check on corrected OLS. It is not \code{sfm(estimator = "cols")}, which estimates variance parameters from the residual moments under an assumed distribution.

\bold{All deviation counts as inefficiency.} The model has no noise, and one observation sets the frontier. With noise in the data the intercept is too high and the efficiencies too low, and a larger sample makes this worse. Mean errors over 500 replications of \eqn{y = 1 + 0.5x + v - u}, with half-normal \eqn{u} and \eqn{\sigma_u = 0.5}:

\tabular{llll}{
  \eqn{\sigma_v} \tab \eqn{n} \tab intercept \tab efficiency \cr
  0 \tab 200 \tab 0.021 \tab -0.015 \cr
  0 \tab 5000 \tab 0.008 \tab -0.006 \cr
  0.3 \tab 200 \tab 0.627 \tab -0.305 \cr
  0.3 \tab 5000 \tab 0.929 \tab -0.409
}

The slopes are unaffected (mean error below 0.002 throughout). The ranking of firms holds up better than the level: its rank correlation with the true efficiencies is 0.99 or more without noise and 0.67 with \eqn{\sigma_v = 0.3}. Use \code{\link{sfm}} when noise matters.

\bold{No standard errors} are given, because the shift is an extreme order statistic.

\bold{Efficiency.} \code{efficiency(fit)} returns \code{te}. \code{type} is refused, since there is no conditional distribution of \eqn{u}. With \code{logDepVar = FALSE} it returns the response over the frontier, or the frontier over the response for a cost frontier. \code{newdata} must contain the response; a new observation beyond the frontier scores above one.

The median regression is solved exactly, by an exchange method after Barrodale and Roberts (1973). When several lines fit equally well, one of them is returned.
}
\references{
Barrodale, I. and Roberts, F.D.K. (1973). An improved algorithm for discrete \eqn{l_1} linear approximation. \emph{SIAM Journal on Numerical Analysis}, 10(5), 839--848.

Kumbhakar, S.C., Wang, H.-J. and Horncastle, A.P. (2015). \emph{A Practitioner's Guide to Stochastic Frontier Analysis Using Stata}. Cambridge University Press.
}
\seealso{\code{\link{tfa}}, \code{\link{sfm}}, \code{\link{efficiency}}}
\examples{
d <- data_gen_cs(N = 200, rand = 1, sig_u = 0.5, sig_v = 0.05, cons = 0.5,
                 beta1 = 0.5, beta2 = 0.5, a = 5, mu = 0.1)
fit <- cmad(y_pcs ~ x1 + x2, data = d)
fit
summary(efficiency(fit))
}
