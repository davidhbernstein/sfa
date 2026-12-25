\name{productivity_change}
\alias{productivity_change}
\title{Decompose Productivity Change on a Panel Frontier}
\description{
Splits each firm's productivity change between consecutive periods into
technical change, technical efficiency change and scale change, following
Kumbhakar, Wang and Horncastle (2015, ch. 11). It is post-estimation
arithmetic on a fitted production frontier \eqn{\ln y_{it} = f(x_{it}, t) + v_{it} - u_{it}},
with the inputs \eqn{x} in logs.

\tabular{ll}{
  \strong{Fit} \tab \strong{Elasticities and technical change from} \cr
  \code{psfm()}, any model with a frontier and efficiency scores \tab the frontier evaluated at shifted inputs and periods \cr
  \code{npsfm()} with a stored \code{frontier.grad} \tab that gradient, the trend being one of the covariates
}
}
\usage{
productivity_change(object, inputs = NULL, trend = NULL, data = NULL,
                    individual = NULL, time = NULL,
                    type = c("bc", "jlms"), logged = TRUE, h = 1e-4)
}
\arguments{
  \item{object}{a production frontier fit from \code{\link{psfm}}, or from
    \code{\link{npsfm}} with \code{individual} and \code{time} given. A
    cross-sectional \code{\link{sfm}} fit and a cost frontier are refused.}
  \item{inputs}{names of the input columns in the frontier formula. Default:
    every variable on its right-hand side except the trend and the panel
    columns.}
  \item{trend}{names of the columns through which time enters the frontier
    (a numeric trend, or the period factor itself). Every one of them is moved
    together when the period changes, so a trend that also enters a squared or
    interaction term, e.g. \code{tt + I(tt^2) + I(x1 * tt)}, is handled by
    naming \code{"tt"}. Default: the \code{time} column, if the formula uses
    it; otherwise the function stops and asks. \code{character(0)} declares a
    frontier with no technical change.}
  \item{data}{the data. Default: the data stored with the fit. A
    \code{psfm()} fit always uses its stored rows, in the order and with the
    column types of the fit; \code{data} given with it must hold the same
    firm-periods, or the call stops.}
  \item{individual, time}{names of the firm and period columns. Default: the
    ones given to \code{psfm()}. Required for an \code{npsfm()} fit.}
  \item{type}{the efficiency predictor behind the efficiency change, as in
    \code{\link{efficiency}}: \code{"bc"} (the default,
    \eqn{E[e^{-u} \mid \varepsilon]}) or \code{"jlms"}
    (\eqn{e^{-E[u \mid \varepsilon]}}). Some panel models store only one of
    them.}
  \item{logged}{\code{TRUE} (the default) if the input columns already hold
    logs; \code{FALSE} if they hold levels that the formula logs itself, e.g.
    \code{log(K)}. Must be \code{TRUE} for an \code{npsfm()} fit.}
  \item{h}{step, in log units, of the central differences that give the
    elasticities of a \code{psfm()} frontier.}
}
\details{
Each observation is paired with the same firm's previous observed period. With
\eqn{f_s(x)} the frontier in period \eqn{s}, the change in the frontier splits
into a technical change and an input part,
\deqn{TC = \tfrac12\{f_t(x_t) - f_{t-1}(x_t) + f_t(x_{t-1}) - f_{t-1}(x_{t-1})\},}
the input elasticities \eqn{\bar\varepsilon_j} are averaged over the two
periods, \eqn{RTS = \sum_j \bar\varepsilon_j} and
\eqn{w_j = \bar\varepsilon_j / RTS}. Then
\deqn{SEC = (RTS - 1) \sum_j w_j \Delta \ln x_j,\qquad
      TEC = \Delta \ln TE,\qquad TFP = TC + TEC + SEC.}
For a Cobb-Douglas or translog frontier (any frontier quadratic in the logged
inputs and the trend) these discrete formulas are exact, so the input part of
the frontier change equals \eqn{\sum_j \bar\varepsilon_j \Delta \ln x_j} to
rounding. Column \code{approx} reports the gap, which is nonzero only for other
forms. For \code{npsfm()} technical change is the trend derivative averaged
over the two periods times the change in the trend, so \code{approx} carries
the curvature the gradient misses.

The observed change, \eqn{\Delta \ln y - \sum_j w_j \Delta \ln x_j}, equals
\eqn{TFP + approx + noise}, where \code{noise} is the change in the composed
error not explained by \eqn{TEC} (the noise \eqn{\Delta v} when \code{type =
"jlms"}). The decomposition uses no prices, so it has no allocative
component, and the profitability decomposition of the same chapter is not
provided.

The efficiency change is only as good as the model's account of how
\eqn{u} moves over time. Where \eqn{u} is time-invariant (\code{"PL80"}, \code{"SSRE"},
the persistent part of \code{"GTRE"}),
\eqn{TEC} is zero and a trend in efficiency shows up in \eqn{TC}. Where
\eqn{u} is drawn afresh each period (\code{"TRE"}, \code{"TFE"}, an \code{npsfm()} fit,
which treats the panel as a cross-section), \eqn{TEC} carries the
period-to-period noise of each prediction and a common trend in efficiency
again goes to \eqn{TC}. \code{"BC92"}, \code{"K1990"} and \code{"LS"} give
\eqn{u} a time path of its own.

Time-invariant parts of the frontier, such as the firm effects of
\code{"TFE"} or \code{"TRE"}, cancel from every component; so does the
persistent inefficiency of \code{"GTRE"}, so \eqn{TEC} is the change in the
transient efficiency.
}
\value{
A data frame with one row per firm and period after the firm's first:
the firm and period (named after their columns), \code{<time>_from} (the
earlier period), \code{tc}, \code{tec}, \code{sec}, \code{tfp}
(\code{tc + tec + sec}), \code{rts}, \code{approx} and \code{noise}. The
averaged elasticities are attached as the \code{"elasticities"} attribute
(one column per input), and the inputs and trend used as \code{"inputs"} and
\code{"trend"}.
}
\references{
Kumbhakar, S. C., Wang, H.-J. and Horncastle, A. P. (2015).
\emph{A Practitioner's Guide to Stochastic Frontier Analysis Using Stata}.
Cambridge University Press, chapter 11.
}
\seealso{\code{\link{psfm}}, \code{\link{npsfm}}, \code{\link{efficiency}},
  \code{\link{marginal_effects}}}
\examples{
\donttest{
dp <- as.data.frame(data_gen_p(t = 5, N = 40, rand = 1, sig_u = 0.5,
  sig_v = 0.2, sig_r = 0.2, sig_h = 0.3, cons = 0.5, beta1 = 0.5,
  beta2 = 0.4))
fit <- psfm(y_pcs ~ x1 + x2 + year, model_name = "BC92", data = dp,
  individual = "name", time = "year", verbose = FALSE)
pc <- productivity_change(fit)
head(pc)
colMeans(pc[, c("tc", "tec", "sec", "tfp")])
}
}
\keyword{models}
