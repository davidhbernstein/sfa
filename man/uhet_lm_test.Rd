\name{uhet_lm_test}
\alias{uhet_lm_test}
\alias{uhet_nls_test}
\title{Score and distribution-free tests of whether inefficiency depends on firm characteristics}
\usage{
uhet_lm_test(object, z, data = NULL)

uhet_nls_test(object, z, data = NULL)
}
\arguments{
\item{object}{An \code{"sfareg"} fit from \code{\link{sfm}}. For
\code{uhet_lm_test()} a homoskedastic \code{model_name = "NE"} or
\code{"NHN"} fit by unweighted maximum likelihood (fits with \code{weights},
a \code{robust} divergence, a moment \code{estimator}, variance determinants
or a variance on its boundary are refused). For \code{uhet_nls_test()} only
the formula and data of the fit are used, so any cross-sectional fit with a
single-part frontier formula will do.}
\item{z}{A one-sided formula (e.g. \code{~ z1 + z2}) or a numeric matrix of
the characteristics being tested. An intercept and constant columns are
dropped.}
\item{data}{The data the model was fitted to. Defaults to the data stored on
the fit.}
}
\value{
A data frame with one row per statistic: \code{test}, \code{statistic},
\code{df} (the number of columns of \code{z}) and \code{p.value} from the
\eqn{\chi^2} distribution. \code{uhet_lm_test()} returns the statistic with
the Hessian information and with the outer product of the scores, and attaches
the score for \eqn{\delta} as attribute \code{"score"}.
\code{uhet_nls_test()} attaches the coefficients of \code{z} and their
robust standard errors as attributes \code{"coefficients"} and \code{"se"}.
}
\description{
Two tests of \eqn{H_0: \delta = 0} that complement the two-step test of
\code{\link{uhet_test}}, after Kim and Schmidt (2008).
\code{uhet_lm_test()} is the score (Lagrange multiplier) test for the scaling
model \eqn{u_i = \exp(z_i'\delta) u_i^*}. \code{uhet_nls_test()} uses only
the conditional mean, so it needs no distribution for \eqn{u} or \eqn{v}.
}
\details{
\bold{Score test.} Under the scaling model with an exponential or half-normal
\eqn{u^*}, \eqn{\sigma_{u,i} = \sigma_u \exp(z_i'\delta)}, which is the
\code{"NE_Z"} or \code{"NHN_Z"} model. The score for \eqn{\delta} is taken
at the homoskedastic fit, so only the null model is estimated. The columns of
\code{z} are centred, which leaves the statistic unchanged and keeps
\eqn{\sigma_u} the scale at the average \eqn{z}. The function first checks
that the fit is the maximum of the homoskedastic likelihood and refuses if it
is not.

\bold{Distribution-free test.} Under the scaling model
\eqn{E[y_i \mid x_i, z_i] = x_i'\beta - \mu^* \exp(z_i'\delta)}, which can be
estimated by nonlinear least squares. At \eqn{\delta = 0} the intercept
absorbs \eqn{\mu^*}, so the score form of the nonlinear least squares test
is the test that \eqn{z} has no coefficient in the regression of \eqn{y} on
\eqn{x} and \eqn{z}. It is computed with heteroskedasticity-robust (HC1)
standard errors. It detects any dependence of \eqn{E[u]} on \eqn{z}, not only
scaling, and has no power against a \eqn{z} that changes the shape of
\eqn{u} but not its mean.

\bold{Size and power.} In 2,000 replications with \eqn{\rho = 0.5} between
\eqn{x} and \eqn{z} (the design of the \code{uhet_test()} tests), the score
test with the Hessian information rejected 0.044 to 0.069 of the time at 5\%
for \eqn{N = 200, 400, 800}, close to the likelihood-ratio test from the
\code{_Z} fit, and its power against \eqn{\delta = 0.2} rose to 0.996 or
more at \eqn{N = 800}. The outer-product version over-rejects at small
\eqn{N} (up to 0.076). The distribution-free test rejected 0.038 to 0.064 of
the time under the null and is less powerful, as a test that uses only the
mean must be.
}
\references{
Kim, M. and Schmidt, P. (2008). Valid tests of whether technical inefficiency
depends on firm characteristics. \emph{Journal of Econometrics} \bold{144},
409--427.
}
\seealso{\code{\link{uhet_test}}, \code{\link{sfm}} (its \code{"NE_Z"} and
\code{"NHN_Z"} models fit the alternative directly)}
\examples{
set.seed(2)
n <- 400
x1 <- rnorm(n); x2 <- rnorm(n)
z <- 0.5 * x1 + sqrt(1 - 0.25) * rnorm(n)
y <- 0.5 + 0.5 * x1 + 0.5 * x2 + rnorm(n, 0, 0.5) - exp(0.3 * z) * rexp(n)
d <- data.frame(y, x1, x2, z)

f <- sfm(y ~ x1 + x2, model_name = "NE", data = d)
uhet_lm_test(f, ~z, data = d)
uhet_nls_test(f, ~z, data = d)
}
