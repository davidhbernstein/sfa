\name{inefficiency_test}
\alias{inefficiency_test}
\title{Test whether there is any technical inefficiency}
\usage{
inefficiency_test(object, test = "lr_1sided",
                  level = 0.05)
}
\arguments{
\item{object}{An \code{"sfareg"} fit from \code{\link{sfm}}, with
\code{model_name = "NHN"} or \code{"NTN"}, fitted by maximum likelihood
(\code{estimator = "mle"}, the default) and without \code{vhet},
\code{uhet}, \code{muhet} or \code{scaling}: with \code{vhet} the model under
the null is not OLS, and the coefficients on inefficiency's determinants are not
identified under it. For other fits, \code{\link{skewness_test}} tests for
inefficiency from the OLS residuals.}
\item{test}{Which statistics to compute: any subset of \code{"lr_1sided"},
\code{"lr"}, \code{"wald"} and \code{"m3t"}. The default is the one-sided LR
test alone, which is Coelli's recommendation; the naive LR and Wald tests are
mis-sized (see Details) and are computed only when asked for.}
\item{level}{Significance level used for the \code{reject} column.}
}
\value{
A data frame with one row per test: \code{test}, \code{statistic},
\code{null} (the reference distribution), \code{p.value} and \code{reject}.
The log-likelihoods under both hypotheses are attached as attributes.
}
\description{
Tests \eqn{H_0}: no technical inefficiency, i.e. \eqn{\gamma = 0} in the
Battese-Corra parameterization \eqn{\gamma = \sigma_u^2/(\sigma_u^2 +
\sigma_v^2)}, following Section 3 of Coelli (1995).
}
\details{
\bold{The two tests most often reported are the two with the wrong size.}
\eqn{H_0} puts \eqn{\gamma} on the boundary of the parameter space, so the
usual asymptotics fail. The likelihood ratio statistic is not
\eqn{\chi^2(1)} but the Gourieroux, Holly and Monfort (1982) mixture
\eqn{\tfrac12\chi^2(0) + \tfrac12\chi^2(1)}, whose 5\% critical value is
2.71 rather than 3.84; using the \eqn{\chi^2(1)} value makes the naive LR
test conservative. The Wald ratio \eqn{\hat\gamma/s_{\hat\gamma}} is worse:
it is not asymptotically standard normal at the boundary at all.

Measured in this package on 400 replications per cell, half-normal data with
\eqn{\sigma_u = 0} and a nominal 5\% level:

\tabular{lrrrr}{
\eqn{n} \tab LR one-sided \tab LR naive \tab Wald \tab M3T \cr
100 \tab 0.060 \tab 0.030 \tab 0.230 \tab 0.055 \cr
200 \tab 0.060 \tab 0.033 \tab 0.203 \tab 0.050 \cr
400 \tab 0.055 \tab 0.033 \tab 0.217 \tab 0.045 \cr
800 \tab 0.060 \tab 0.035 \tab 0.182 \tab 0.062
}

The one-sided LR test and the third-moment test hold their size; the naive
LR test rejects about half as often as it should; the Wald test rejects
three to four times too often and does not improve with \eqn{n}. Under the
alternative (\eqn{\sigma_u = \sigma_v = 1}) the one-sided LR test has the
better power of the two valid tests at every sample size, which is Coelli's
recommendation. \bold{The Wald column's apparently high power is not
comparable, because its size is wrong.}

For \code{model_name = "NTN"} the null restricts both \eqn{\gamma} and
\eqn{\mu}. Only \eqn{\gamma} sits on the boundary (\eqn{\mu} may take
either sign), so the mixture is
\eqn{\tfrac12\chi^2(1) + \tfrac12\chi^2(2)}, whose 5\% critical value is
5.138 (Kodde and Palm 1986, Table 1). Because
\eqn{\mu} is not identified when \eqn{\gamma = 0}, no fixed mixture is
exact: in simulation (\eqn{n} from 200 to 2000) the test rejects a true null
about 11\% of the time at the 5\% level. For a test of the right size, test
the half-normal fit (\code{model_name = "NHN"}) instead, or bootstrap the LR
statistic under the OLS fit.

The \code{"m3t"} statistic is the same one \code{\link{skewness_test}}
reports as \code{test = "coelli"}; it is repeated here so the four tests can
be compared in a single table by naming all four in \code{test}.

The likelihood-ratio tests need a log likelihood, so they are refused for
\code{sfm}'s robust divergence estimators (\code{robust = "mlqe"},
\code{"psi"} or \code{"mdpd"}), and a statistic that cannot be computed
gets an \code{NA} p-value rather than a non-rejection. The restricted model
and the third moment are computed from the fit's unweighted OLS residuals,
so for a fit with \code{weights} only \code{test = "wald"} is available.
A fit with \code{vhet}, \code{uhet}, \code{muhet} or \code{scaling} is
refused: its restricted model is not the homoskedastic OLS fit.
}
\references{
Coelli, T. (1995). Estimators and hypothesis tests for a stochastic frontier
function: A Monte Carlo analysis. \emph{Journal of Productivity Analysis}
\bold{6}, 247--268.

Gourieroux, C., Holly, A. and Monfort, A. (1982). Likelihood ratio test,
Wald test, and Kuhn-Tucker test in linear models with inequality constraints
on the regression parameters. \emph{Econometrica} \bold{50}, 63--80.

Kodde, D. A. and Palm, F. C. (1986). Wald criteria for jointly testing
equality and inequality restrictions. \emph{Econometrica} \bold{54},
1243--1248.

Self, S. G. and Liang, K.-Y. (1987). Asymptotic properties of maximum
likelihood estimators and likelihood ratio tests under nonstandard
conditions. \emph{Journal of the American Statistical Association}
\bold{82}, 605--610.
}
\seealso{\code{\link{skewness_test}}, \code{\link{spec_test}}, \code{\link{sfm}}, \code{\link{lr_test}} for other nested comparisons}
\examples{
d <- data_gen_cs(N = 300, rand = 7, sig_u = 1, sig_v = 0.5, cons = 0.5,
                 beta1 = 0.5, beta2 = 0.5, a = 5, mu = 0.1)
f <- sfm(y_pcs ~ x1 + x2, model_name = "NHN", data = as.data.frame(d))
inefficiency_test(f)
## all four, for comparison; the Wald row is oversized
inefficiency_test(f, test = c("lr_1sided", "lr", "wald", "m3t"))
}
