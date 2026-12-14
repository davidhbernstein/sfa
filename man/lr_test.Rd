\name{lr_test}
\alias{lr_test}
\title{Likelihood-ratio test between two nested fits, with boundary restrictions}
\description{
Compares two nested maximum likelihood fits of the same data. The null distribution depends on how many of the restrictions put a parameter on the edge of its space, such as a variance at zero, and you say how many with \code{boundary}: there is no default, because the fits alone do not tell.
}
\usage{
lr_test(fit0, fit1, boundary, level = 0.05)
}
\arguments{
\item{fit0}{The restricted fit, an object of class \code{"sfareg"}.}
\item{fit1}{The unrestricted fit, an object of class \code{"sfareg"} with more parameters than \code{fit0}, fitted to the same rows of the same response with the same weights.}
\item{boundary}{The number of the \eqn{q} restrictions that set a parameter to the edge of its space, from 0 to \eqn{q}. See \sQuote{Details} for which case applies.}
\item{level}{Significance level for the \code{critical} values and the \code{conclusion}.}
}
\value{
An object of class \code{"htest"}, so it prints like any other R test. Besides \code{statistic} (\eqn{LR = 2(\ell_1 - \ell_0)}), \code{parameter} (the number of restrictions \code{df} and \code{boundary}) and \code{p.value}, it carries
\item{null.distribution}{The null distribution used, in words.}
\item{p.value.bounds}{The lower and upper bounds on the p-value. They are equal unless \code{boundary} is 2 or more, and \code{p.value} is the upper one.}
\item{critical}{The lower and upper critical values at \code{level}, equal unless \code{boundary} is 2 or more.}
\item{conclusion}{\code{"reject"} when \eqn{LR} is above the upper critical value, \code{"do not reject"} when it is below the lower one, and \code{"inconclusive"} in between.}
\item{logLik}{The two log likelihoods.}
\item{same_response}{\code{TRUE} when the two fits' responses were compared and agree, \code{NA} when they could not be compared.}
}
\details{
\bold{Which boundary case applies.} Count the restrictions that \code{fit0} imposes on \code{fit1}. A restriction is on the boundary when it sets a parameter to a value it cannot go past: a standard deviation such as \eqn{\sigma_u} at zero is one; a coefficient at zero, or \eqn{\mu = 0} in \code{"NTN"}, is not, because those can take either sign.

\tabular{lll}{
  \emph{fit0 against fit1} \tab \emph{q} \tab \code{boundary} \cr
  frontier coefficients set to zero \tab number set \tab 0 \cr
  \code{"NHN"} against \code{"NTN"} (\eqn{\mu = 0}) \tab 1 \tab 0 \cr
  coefficients of \code{vhet} or \code{uhet} determinants set to zero, constant kept \tab number set \tab 0 \cr
  one variance component set to zero, others kept \tab 1 \tab 1 \cr
  one variance component and some coefficients set to zero \tab 1 + number set \tab 1 \cr
  two variance components set to zero, such as a firm effect and persistent inefficiency \tab 2 \tab 2
}

\bold{The null distributions.} With \code{boundary = 0} the statistic is \eqn{\chi^2_q}. With \code{boundary = 1} it is \eqn{\frac{1}{2}\chi^2_{q-1} + \frac{1}{2}\chi^2_q}, with \eqn{\chi^2_0} a point mass at zero, whatever the correlation between the estimates (Self and Liang 1987). With \code{boundary} \eqn{= k \ge 2} the weights of the mixture depend on the information matrix, so the function reports the bounds of Kodde and Palm (1986) instead: with \eqn{q - k} interior restrictions the tail probability lies between that of \eqn{\frac{1}{2}\chi^2_{q-k} + \frac{1}{2}\chi^2_{q-k+1}} and that of \eqn{\frac{1}{2}\chi^2_{q-1} + \frac{1}{2}\chi^2_q}. The upper critical value is the one in Kodde and Palm's Table 1 (for example 5.138, 7.045 and 8.761 at 5\% for \eqn{q} = 2, 3 and 4); their lower value, 2.706 at 5\%, is the case \eqn{k = q}. Between the two the test is \code{"inconclusive"}.

\bold{How well it holds its size.} In 500 simulated samples of 300 firms with normal-half normal errors, dropping a regressor whose coefficient is zero (\code{boundary = 0}, \eqn{q = 1}) rejected 3.8\% of the time at 5\% and 9.4\% at 10\%. Testing \code{"NHN"} against \code{"NTN"} together with that regressor (\eqn{q = 2}) rejected 10.6\% at 5\% and 16.4\% at 10\%: the \eqn{\chi^2} is the right limit, but \eqn{\mu} is weakly identified at this sample size and the test over-rejects, so read a rejection near the critical value with care.

\bold{When no fixed mixture is right.} All of the above assumes the parameters left free under the null are identified there. They are not when a restriction removes the component they belong to: \eqn{\mu} in \code{"NTN"} when \eqn{\sigma_u = 0}, the \code{uhet} coefficients when inefficiency is zero, or the parameters of a dropped latent class. Then no chi-square or chi-bar-square mixture is exact. For no inefficiency against OLS, use \code{\link{inefficiency_test}}, which treats \code{"NHN"} and \code{"NTN"} and states its size; \code{lr_test()} refuses an \code{lm} fit as \code{fit0} and points there. It also refuses two \code{\link{lcsfm}} fits with different numbers of classes; compare those with \code{BIC()}.

\bold{Checks.} The fits must have the same number of observations, the same weights and, where both can report it as \code{fitted() + residuals()}, the same response in the same order. A fit without a log likelihood, such as a robust divergence fit or a moment estimator, is refused. When \code{fit1} has the lower log likelihood the function warns and sets the p-value to 1: the models are not nested, or \code{fit1} stopped short of its maximum. Simulated likelihoods, such as \code{\link{psfm}}'s \code{"TRE"} and \code{"GTRE"} with Halton draws, carry simulation noise that the test does not account for; see \code{\link{simulation_se}}.
}
\references{
Kodde, D.A. and Palm, F.C. (1986). Wald criteria for jointly testing equality and inequality restrictions. \emph{Econometrica}, 54(5), 1243--1248.

Self, S.G. and Liang, K.-Y. (1987). Asymptotic properties of maximum likelihood estimators and likelihood ratio tests under nonstandard conditions. \emph{Journal of the American Statistical Association}, 82(398), 605--610.
}
\seealso{\code{\link{inefficiency_test}} for no inefficiency against OLS, \code{\link{vuong}} for models that are not nested, \code{\link{sfm}}}
\examples{
\donttest{
cs <- data_gen_cs(N = 300, rand = 1, sig_u = 0.5, sig_v = 0.3, cons = 0.5,
                  beta1 = 0.5, beta2 = 0.5, a = 5, mu = 0.1)
fit0 <- sfm(y_pcs_e ~ x1, model_name = "NHN", data = cs)
fit1 <- sfm(y_pcs_e ~ x1 + x2, model_name = "NHN", data = cs)

## Dropping x2 restricts a coefficient, which is interior.
lr_test(fit0, fit1, boundary = 0)
}
}
