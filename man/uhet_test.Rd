\name{uhet_test}
\alias{uhet_test}
\title{Test whether technical inefficiency depends on firm characteristics}
\usage{
uhet_test(object, z, data = NULL)
}
\arguments{
\item{object}{An \code{"sfareg"} fit from \code{\link{sfm}} with
\code{model_name = "NHN"} or \code{"NE"}, homoskedastic (fitted
\emph{without} \code{uhet}, \code{vhet} or any other variance determinant;
such a fit is refused) and with \code{keep_objective = TRUE}. This is the
first step, estimated under the null by unweighted maximum likelihood: fits
with \code{weights}, a \code{robust} divergence or a moment
\code{estimator} are refused, because the correction takes the outer product
of the likelihood scores as the information matrix.}
\item{z}{A one-sided formula (e.g. \code{~ z1 + z2}) or a numeric matrix of
the characteristics whose effect on inefficiency is being tested.}
\item{data}{The data the model was fitted to.}
}
\value{
A data frame with the corrected and naive statistics, their common degrees of
freedom and p-values. The second-step coefficients and both sets of standard
errors are attached as attributes.
}
\description{
The two-step test of Kim and Schmidt (2008): regress the JLMS predictor on
firm characteristics and test the slopes, with the variance correction that
makes the test valid.
}
\details{
The procedure applied research actually runs is: fit the frontier, take
\eqn{\hat u_i = E[u_i \mid \varepsilon_i]}, regress it on \eqn{z_i}, and test
the slopes. \bold{As usually performed that test is invalid.} \eqn{\hat u} is
a \emph{generated} dependent variable, so the first-step estimation error in
\eqn{\psi} enters the second-step variance; the naive test omits it. Kim and
Schmidt show the omitted term is \eqn{G r_i} with
\eqn{G = E[z_i \nabla_\psi b_i]}, so the naive test is valid only when
\eqn{G = 0}, which holds when \eqn{z} is independent of \eqn{x}, and
generally fails when they are correlated, the case applied work is usually in.
There is no distribution-free correction, which is why only the two cases the
paper works through are implemented.

\bold{What the correction buys.} With \eqn{z} independent of \eqn{x} the two
tests agree, as the theory says they must. With \eqn{z} strongly correlated
with \eqn{x} (\eqn{\rho = 0.9}) the naive standard error is about 50\% too
large and the naive test's size falls to 0.001 to 0.004 at a nominal 5\%. A
test that never rejects also has no power against local alternatives.

\bold{Size.} The first-step term needs \eqn{G = E[z \nabla_\psi b']}. Its
sample analogue carries the same sampling noise in \eqn{z} that drives
\eqn{\hat\gamma}, so a large \eqn{|\hat\gamma|} came with a large standard
error and the test under-rejected (0.017 at \eqn{N = 200} on Kim and
Schmidt's base case: exponential \eqn{u} with mean 1, \eqn{\sigma_v = 1},
\eqn{\rho = 0.5}). Under the null \eqn{E[\nabla_\psi b \mid x]} is linear in
the frontier design, so \eqn{G} is formed from the fitted values of that
regression. In 2,000 replications this gives size 0.050, 0.045 and 0.043 on
the base case at \eqn{N = 200, 400, 800} (the paper reports 0.0495 at
\eqn{N = 200}), and 0.045 to 0.061 for a half-normal \eqn{u} with
\eqn{\rho} up to 0.5. With \eqn{\rho = 0.9} and a half-normal \eqn{u} the
test is still somewhat conservative (0.024 to 0.047), so read a
non-rejection there as weak evidence.

Fits sitting on the wrong-skew boundary are refused rather than answered:
\eqn{\hat u} is then identical for every firm, so there is no estimated
inefficiency for \eqn{z} to explain, and the information matrix is singular
there (Waldman 1982).
}
\references{
Kim, M. and Schmidt, P. (2008). Valid tests of whether technical inefficiency
depends on firm characteristics. \emph{Journal of Econometrics} \bold{144},
409--427.

Wooldridge, J. M. (2002). \emph{Econometric Analysis of Cross Section and
Panel Data}, pp. 139--141.
}
\seealso{\code{\link{sfm}} (its \code{uhet} argument fits the alternative
directly), \code{\link{marginal_effects}}, \code{\link{skewness_test}}}
\examples{
set.seed(2)
n <- 400
x1 <- rnorm(n); x2 <- rnorm(n)
z <- 0.9 * x1 + sqrt(1 - 0.81) * rnorm(n)   # correlated with x: G != 0
y <- 0.5 + 0.5 * x1 + 0.5 * x2 + rnorm(n, 0, 0.5) - abs(rnorm(n, 0, 1))
d <- data.frame(y, x1, x2, z)

f <- sfm(y ~ x1 + x2, model_name = "NHN", data = d, keep_objective = TRUE)
uhet_test(f, ~z, data = d)
}
