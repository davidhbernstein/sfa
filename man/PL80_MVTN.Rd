\name{PL80_MVTN}
\alias{PL80_MVTN}
\title{Pitt and Lee (1981) Model III: the multivariate truncated normal panel likelihood}
\description{Notes on \code{psfm(model_name = "PL80_MVTN")}, which fits the likelihood derived in Appendix 2 of Pitt and Lee (1981) but never used there.}
\details{
The model is
\deqn{y_{it} = x_{it}'\beta + u_{it} + v_{it}, \qquad u_{it} \le 0,}
with the firm's inefficiency vector \eqn{u_i = (u_{i1},\dots,u_{iT})'} drawn from a \eqn{T}-variate normal \eqn{N(0,\Sigma)} \bold{truncated to the negative orthant}, and \eqn{v_{it}} iid \eqn{N(0,\sigma_v^2)} independent of \eqn{u}. Unlike \code{model_name = "PL80"}, which holds inefficiency fixed over time, here it varies across periods \emph{and} is correlated within a firm: \eqn{\Sigma} carries that dependence.

\bold{Why it was never used.} Pitt and Lee derived this likelihood and then set it aside, writing that it \dQuote{is difficult to evaluate since the quantities \eqn{P_0} and \eqn{P(y_i - x_i\beta)} involve \eqn{T}-dimensional numerical integrals}, and estimating Model III by Zellner seemingly-unrelated regression instead. Those quantities are orthant probabilities of a multivariate normal, and with the equicorrelated \eqn{\Sigma} below they are not \eqn{T}-dimensional at all. Every covariance that appears is of the form \eqn{rI + q\mathbf{1}\mathbf{1}'}{rI + q11'}. For \eqn{q \ge 0} a vector with that covariance is \eqn{m + \sqrt{r}z + \sqrt{q}c\mathbf{1}}{m + sqrt(r) z + sqrt(q) c 1} with \eqn{c} a single standard normal, so given \eqn{c} the \eqn{T} coordinates are independent and the orthant probability is the one-dimensional integral \eqn{\int \phi(c)\prod_t \Phi(-(m_t + \sqrt{q}c)/\sqrt{r})\,dc}{INT phi(c) prod_t Phi(-(m_t + sqrt(q) c)/sqrt(r)) dc}. It is computed by adaptive Gauss-Hermite quadrature, centred at the integrand's mode, to about twelve significant digits even far in the tail. \eqn{\rho \ge 0} gives \eqn{q \ge 0} for every quantity in the likelihood. For \eqn{\rho < 0} some \eqn{q < 0}, and the same integral holds with \eqn{\sqrt{q} = i\sqrt{-q}}{sqrt(q) = i sqrt(-q)}: it is taken by the trapezoid rule along the line through its saddle point, with the normal distribution function of a complex argument computed from the Faddeeva function (Weideman 1994). It agrees with an exact reference to about nine digits up to 99 percent of the way to the positive-definiteness bound, and it costs well under a millisecond per firm at any \eqn{T} (Miwa's cost grew about tenfold per period, a minute per firm at \eqn{T = 10}). A row whose integral fails its own accuracy checks falls back to \pkg{mvtnorm}'s Miwa rule (GenzBretz when \eqn{T > 8}).

Writing \eqn{Q^{-1} = \Sigma^{-1} + I/\sigma_v^2} and \eqn{\mu_i = Q\varepsilon_i/\sigma_v^2}, the per-firm log density is
\deqn{\log f(\varepsilon_i) = -\tfrac{T}{2}\log 2\pi - T\log\sigma_v - \tfrac{1}{2}\log|\Sigma| + \tfrac{1}{2}\log|Q| - \log P_0 - \tfrac{1}{2}\left(\tfrac{\varepsilon_i'\varepsilon_i}{\sigma_v^2} - \tfrac{\varepsilon_i'Q\varepsilon_i}{\sigma_v^4}\right) + \log P_i,}
where \eqn{P_0 = \Pr(w \le 0)} for \eqn{w \sim N(0,\Sigma)} is the truncation constant and \eqn{P_i = \Pr(w \le 0)} for \eqn{w \sim N(\mu_i, Q)}.

\bold{\eqn{\Sigma} is equicorrelated, not unrestricted.} It is parameterized as \eqn{\Sigma = \sigma_u^2[(1-\rho)I + \rho \mathbf{1}\mathbf{1}']}, costing two parameters. An unrestricted \eqn{\Sigma} costs \eqn{T(T+1)/2} (21 at \eqn{T=6}, 55 at \eqn{T=10}) on top of \eqn{\beta} and \eqn{\sigma_v}, every one identified only through orthant probabilities. The equicorrelated form captures what the general \eqn{\Sigma} was introduced for: dependence of a firm's inefficiency across periods. \eqn{\rho = 0} gives inefficiency independent over time; \eqn{\rho \to 1} approaches the time-invariant \code{"PL80"} case. Because the form is equicorrelated every matrix quantity above is closed form (Sherman-Morrison), so only the orthant probabilities are numerical.

\bold{Requirements and limits.} A \bold{balanced} panel with \eqn{T \ge 2}: \eqn{\Sigma} is a single \eqn{T \times T} matrix shared by every firm, and with \eqn{T = 1} there is no cross-period dependence for it to describe. An unbalanced panel is an error pointing at \code{"PL80"}. Reported parameters are \code{sigv}, \code{sigu}, \code{rho} and the frontier coefficients.

\code{u_hat} is \eqn{E[-u_{it}\mid\varepsilon_i]}{E[-u_it | e_i]} and \code{exp_u_hat} is \eqn{E[\exp(u_{it})\mid\varepsilon_i]}{E[exp(u_it) | e_i]}, both under the exact posterior: \eqn{u_i \mid \varepsilon_i} is \eqn{N(Q\varepsilon_i/\sigma_v^2, Q)}{N(Q e_i / sigma_v^2, Q)} truncated to the negative orthant. The first is Tallis's (1961) formula, whose \eqn{(T-1)}-dimensional conditional orthants are again equicorrelated; the second is the truncated normal's moment generating function, a ratio of two orthant probabilities. Before 1.3.0 \code{u_hat} was the Gaussian-part mean floored at zero, an approximation where the truncation binds, and \code{exp_u_hat} was \code{exp(-u_hat)}.
}
\references{
Pitt, M.M. and Lee, L.-F. (1981) 'The measurement and sources of technical inefficiency in the Indonesian weaving industry', \emph{Journal of Development Economics}, 9(1), pp. 43-64. See Appendix 2 for the likelihood.

Tallis, G.M. (1961) 'The moment generating function of the truncated multi-normal distribution', \emph{Journal of the Royal Statistical Society, Series B}, 23(1), pp. 223-229.

Weideman, J.A.C. (1994) 'Computation of the complex error function', \emph{SIAM Journal on Numerical Analysis}, 31(5), pp. 1497-1518.
}
\seealso{\code{\link{psfm}}, \code{\link{data_gen_p}} for the \code{y_pl_mvtn} column that tests it.}
\author{David H. Bernstein}
\examples{
\donttest{
library(sfa)
d <- data_gen_p(t = 4, N = 60, rand = 5, sig_u = 1, sig_v = 0.3, sig_r = 0.2,
                sig_h = 0.4, cons = 0.5, beta1 = 0.5, beta2 = 0.5)
f <- psfm(y_pl_mvtn ~ x1 + x2, model_name = "PL80_MVTN",
          data = as.data.frame(d), individual = "name")
f$out
}
}
