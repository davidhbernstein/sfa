\name{efficiency}
\alias{efficiency}
\title{Technical Efficiency Scores}
\description{
Extracts observation-specific technical efficiency from a fitted frontier,
choosing among the three usual point predictors and between the two scales the
dependent variable may be on.
}
\usage{
efficiency(object, type = c("bc", "jlms", "mode"), logDepVar = TRUE,
           newdata = NULL, component = c("transient", "persistent"))
}
\arguments{
\item{object}{An \code{"sfareg"} fit, or an \code{"npsfareg"} fit from \code{\link{npsfm}}. For the latter, \code{type = "bc"} and \code{"jlms"} return its stored \code{exp_u_hat} and \code{exp(-u_hat)}, which exist where it was fitted with \code{eff = TRUE} and \code{dist = "hn"} or \code{"exp"}; \code{type = "mode"} and \code{newdata} are not available. New in 1.3.0. A \code{"dfsfa"} fit is also accepted: from \code{\link{cmad}} it returns \code{exp(-u_hat)} and takes no \code{type}; from \code{\link{tfa}} it needs \code{type = "group"}.}
\item{type}{Which predictor of \eqn{u_i} to use. \code{"bc"} (the default) is
  Battese--Coelli, \eqn{E[\exp(-u_i) \mid \varepsilon_i]}; \code{"jlms"} is
  Jondrow \emph{et al.}, \eqn{\exp(-E[u_i \mid \varepsilon_i])}; \code{"mode"}
  uses the mode of the posterior of \eqn{u_i} (truncated-normal models and \code{"NNAK"};
  see \sQuote{Details}).}
\item{logDepVar}{\code{TRUE} (the default) if the dependent variable is on a
  log scale, so that efficiency is \eqn{\exp(-u_i)}; \code{FALSE} if it is on a
  level scale, giving \eqn{1 - u_i / f(x_i)} for a production frontier and
  \eqn{f(x_i) / (f(x_i) + u_i)} for a cost frontier (\code{inefdec = FALSE}).
  On this scale \code{type = "bc"} uses \eqn{E[u_i \mid \varepsilon_i]}, as
  \code{"jlms"} does: \eqn{E[\exp(-u_i) \mid \varepsilon_i]} has no meaning
  when \eqn{u_i} is in units of \eqn{y}. For a production frontier this makes
  the score \eqn{E[1 - u_i / f(x_i) \mid \varepsilon_i]}. A fit that stores
  no \eqn{E[u_i \mid \varepsilon_i]} gives an error.}
\item{newdata}{Data to rebuild the fitted frontier from, needed only when
  \code{logDepVar = FALSE}. Supply it when the data used for the fit can no
  longer be recovered from the stored call. It must hold one row per
  observation of the fit: efficiency is scored for the estimation sample only.}
\item{component}{Which efficiency, for the four-component panel models that
  report two. \code{"transient"} (the default) is \eqn{E[\exp(-u_{it}) \mid
  \cdot]}, one value per observation; \code{"persistent"} is
  \eqn{E[\exp(-h_i) \mid \cdot]}, one value per \emph{firm}. Only
  \code{psfm()}'s \code{"GTRE"}, \code{"GTRE_FML"} and \code{"GTRE_Z"} have
  a persistent component; asking any other fit for one is an error rather than
  a silent fall back to the transient score. Those fits store the persistent
  score as \eqn{E[\exp(-h_i) \mid \cdot]} only, so \code{"persistent"} is
  available with \code{type = "bc"}; with \code{"jlms"} or \code{"mode"} it
  is an error.}
}
\details{
\bold{Which predictor.} The three differ in what they report about the same
posterior, not in how well they are estimated.
\eqn{E[\exp(-u)] \ge \exp(-E[u])} by Jensen's inequality, so \code{"bc"} is
never below \code{"jlms"}; the gap widens as the posterior spreads out.
\code{"mode"} is the only one that can equal exactly 1, and it does so for every
observation whose \code{mu_star}, the location of the normal that the posterior
of \eqn{u} truncates at zero, is negative, typically much of the efficient
tail. (The posterior mean itself is always positive.) That is a property of the
predictor rather than a defect: where that location is negative the single most
likely value really is the boundary. It is available for the models whose posterior is a truncated
normal (\code{"NHN"}, \code{"NHN_Z"}, \code{"NE"}, \code{"NTN"}), and for \code{"NNAK"}.

For \code{"NNAK"} with shape \eqn{m} the posterior of \eqn{u} is proportional to
\eqn{u^{2m-1}\exp(-m u^2/\sigma_u^2 - (\varepsilon + u)^2/(2\sigma_v^2))} on \eqn{u > 0}.
For \eqn{m \ge 1/2} it has a single peak, at the positive root of
\eqn{(2m/\sigma_u^2 + 1/\sigma_v^2)u^2 + (\varepsilon/\sigma_v^2)u - (2m - 1) = 0}, so the
mode is unique and reported in closed form; at \eqn{m = 1/2} it is the half-normal mode. For
\eqn{m < 1/2} the density is unbounded at \eqn{u = 0}, which makes \eqn{u = 0} the mode of every
observation even where a second, interior peak exists, so \code{type = "mode"} refuses such a fit.
With \code{shapehet} the shape, and so this rule, applies observation by observation.

\bold{Which component.} A four-component panel fit has two efficiencies and
not one: a transient \eqn{u_{it}} that varies within firm and a persistent
\eqn{h_i} that does not. \code{efficiency()} returns the transient score by
default, matching \code{\link{predict.sfareg}}, and says so once per call
when the fit has both and the caller did not choose. \code{"TRE"} and
\code{"TRE_Z"} have a persistent random \emph{effect} but no persistent
\emph{inefficiency}, so they have no second score.

Note the lengths differ: a persistent score has one value per firm, so it
cannot be placed beside observation-level quantities without expanding it, and
\code{logDepVar = FALSE} is refused for it outright: the fitted frontier is
observation-level and there is no ratio to form.
It is also refused for the models that remove the firm effects (\code{"TFE"},
\code{"TFE_WMLE"}, \code{"FD"}, \code{"SSFE"}, \code{"CSS"}, \code{"LS"},
\code{"KSS"}): their fitted values are the slope part alone, not the frontier.

\bold{Which scale.} The package elsewhere assumes throughout that the
dependent variable is logged, which is the usual case and makes \eqn{u} a
proportional shortfall. \code{logDepVar = FALSE} instead forms
\eqn{(f(x_i) - u_i)/f(x_i)} for a production frontier, and for a cost frontier,
where \eqn{y = f(x) + u + v}, cost efficiency \eqn{f(x_i)/(f(x_i) + u_i)}:
minimum over actual cost, the level-scale counterpart of \eqn{\exp(-u_i)}. The
orientation is read from the fit's \code{inefdec}, including when it was passed
as a variable. That is a ratio of two estimated quantities and is
less well behaved than the log version: it is undefined where the fitted
frontier is zero and negative where \eqn{u} exceeds it, both of which happen
near zero output. A warning is issued if any score comes back negative or
non-finite, since silence there would be the real failure.
}
\value{
A numeric vector of efficiency scores: one per observation used in the fit, or
one per firm when \code{component = "persistent"}.
}
\seealso{
\code{\link{efficiency_ci}} for interval estimates of the same quantity.
}
\examples{
\donttest{
set.seed(2)
n  <- 400
x1 <- rnorm(n); x2 <- rnorm(n)
y  <- 6 + 0.5 * x1 + 0.5 * x2 + rnorm(n, 0, 0.3) - abs(rnorm(n, 0, 0.8))
d  <- data.frame(y = y, x1 = x1, x2 = x2)

fit <- sfm(y ~ x1 + x2, model_name = "NHN", data = d)

summary(efficiency(fit))                      # Battese-Coelli, log scale
summary(efficiency(fit, type = "jlms"))       # never above the above
summary(efficiency(fit, type = "mode"))       # reaches exactly 1
summary(efficiency(fit, logDepVar = FALSE, newdata = d))
}
}
\keyword{models}
