\name{predict.sfareg}
\alias{predict.sfareg}
\alias{fitted.sfareg}
\alias{residuals.sfareg}
\title{Predictions, fitted values and residuals for stochastic frontier fits}
\description{Standard modelling generics for objects of class \code{"sfareg"}, as returned by \code{\link{sfm}}, \code{\link{psfm}}, \code{\link{zsfm}} and \code{\link{ttsfm}}.}
\usage{
\method{predict}{sfareg}(object, newdata = NULL,
        type = c("frontier", "response", "efficiency"), ...)
\method{fitted}{sfareg}(object, ...)
\method{residuals}{sfareg}(object, ...)
}
\arguments{
\item{object}{An object of class \code{"sfareg"}.}
\item{newdata}{Optional data frame containing the frontier regressors at which to predict. If omitted, the data the model was fitted to is used.}
\item{type}{\code{"frontier"} (default) returns the deterministic frontier \eqn{x'\beta}. \code{"response"} shifts it by the predicted inefficiency \eqn{E[u \mid \varepsilon]} (Jondrow et al. 1982), the same \eqn{u} that \code{\link{efficiency}(type = "jlms")} reports, with the sign following the production/cost convention the model was fitted under. That is each observation's frontier less its own predicted inefficiency, \eqn{x'\beta - E[u \mid \varepsilon]} for a production frontier; it is not \eqn{E[y \mid x] = x'\beta - E[u]}, which uses the unconditional mean of \eqn{u}. \code{"efficiency"} returns the predicted technical efficiency \eqn{E[\exp(-u) \mid \varepsilon]}.}
\item{...}{Ignored.}
}
\details{Only the first part of a pipe formula (\code{y ~ x | z | zp}) describes the frontier; later parts parameterize variances and take no part in prediction.

Frontier coefficients are identified by matching the fitted coefficient names against the frontier design matrix, so these methods work for every model in the package without depending on where a given model happens to place its auxiliary parameters (\code{lambda}/\code{sigma} for \code{NHN}, \code{sigv}/\code{sigu} for \code{NE}, \code{sigmaSq}/\code{gamma} for \code{PL80}, and so on).

With \code{newdata}, factor levels and the constants behind terms such as \code{poly()} and \code{scale()} come from the estimation sample.

\code{type = "efficiency"} with \code{newdata} builds the composed residual from the response and regressors in \code{newdata} and evaluates the fit's own efficiency predictor on it at the fitted parameters, so \code{newdata} must contain the response. Rows with a missing value return \code{NA}. This is available for cross-section \code{\link{sfm}} fits by maximum likelihood with the models \code{"NHN"}, \code{"NHN_Z"}, \code{"NE"}, \code{"NE_Z"}, \code{"NTN"}, \code{"NU"}, \code{"NGE"}, \code{"NGB2"}, \code{"NLN"} and \code{"NW"} (with \code{integration = "quadrature"}), \code{"NR"}, \code{"tHN"}, \code{"THT"}, \code{"TSL"}, \code{"NG"} and \code{"NNAK"}; for \code{"NHN_Z"} and \code{"NE_Z"} the variance determinants are read from \code{newdata} too. It is also available for \code{\link{psfm}} fits with \code{model_name} \code{"PL80"}, \code{"BC92"}, \code{"K1990"} or \code{"K1990modified"}: \code{newdata} must hold the firm identifier and, for the three decay models, the period, and each firm's rows in \code{newdata} give its score. Only firms in the estimation sample are scored; a period not seen in estimation is placed by value when the fit read its periods as numbers or dates, and refused when it ordered labels. Other fits (other panels, \code{vhet}/\code{uhet}/\code{muhet}/\code{shapehet}, moment estimators, simulated \code{"NLN"}/\code{"NW"} and the other entry points) are refused with the reason. \code{type = "response"} is available only for the estimation sample. Without \code{newdata}, \code{"efficiency"} returns the scores stored with the fit. \code{"efficiency"} additionally requires a model that returns an efficiency prediction; see \code{\link{sfm}} for which ones do. \code{"response"} requires \eqn{E[u \mid \varepsilon]} itself: a fit that stores only \eqn{E[\exp(-u) \mid \varepsilon]} (for example \code{sfm("NG")}) is refused, since \eqn{-\log E[\exp(-u) \mid \varepsilon]} is not \eqn{E[u \mid \varepsilon]}.}
\value{A numeric vector, one element per observation.}
\seealso{\code{\link{sfm}}, \code{\link{psfm}}, \code{\link{sfareg-methods}}}
\author{David H. Bernstein}
\examples{
\donttest{
library(sfa)
d <- data_gen_cs(N = 200, rand = 1, sig_u = 0.8, sig_v = 0.3,
                 cons = 1, beta1 = 0.5, beta2 = 0.5, a = 5, mu = 0.5)
f <- sfm(y_pcs ~ x1 + x2, model_name = "NHN", data = d)

head(fitted(f))
head(residuals(f))
head(predict(f, type = "efficiency"))
head(predict(f, newdata = d[1:5, ]))
predict(f, newdata = d[1:5, ], type = "efficiency")
}
}
