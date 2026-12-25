\name{tfa}
\alias{tfa}
\title{Thick frontier approach}
\description{
Compares the most and least efficient groups of firms, as in Berger and Humphrey (1991). Firms are sorted by a performance measure and split into groups; the frontier is fitted by OLS to the best and to the worst group; and the gap between the two is the worst group's inefficiency relative to the best.
}
\usage{tfa(formula, data, sort_by, groups = 4, inefdec = TRUE)}
\arguments{
\item{formula}{A two-sided formula with an intercept and the response in logs. There is no second equation, so \code{|} is refused.}
\item{data}{A data.frame. Rows with missing values are dropped with a warning.}
\item{sort_by}{The performance measure: a column name, or a one-sided formula such as \code{~ cost / output}. High values are best for a production frontier and low values for a cost frontier.}
\item{groups}{Number of groups. Default 4, quartiles. Firms with equal values of \code{sort_by} stay in one group, so ties can make the groups uneven.}
\item{inefdec}{Logical. \code{TRUE} (default) for a production frontier, \code{FALSE} for a cost frontier.}
}
\value{
An object of class \code{"dfsfa"}, with \code{print}, \code{summary}, \code{coef}, \code{fitted}, \code{residuals}, \code{nobs} and \code{\link{efficiency}} methods. It holds
\item{coef_best, coef_worst}{Each group's OLS estimates, with columns \code{par}, \code{st_err} and \code{t-val}. The standard errors belong to that group's regression, not to the gap.}
\item{sigma}{The two residual standard deviations.}
\item{group}{Each observation's group, from 1 (best) to \code{groups} (worst).}
\item{gap}{For each observation in the worst group, how far its group's fitted line is from the best group's, on the log scale; positive when the worst group does worse. \code{NA} for the other groups.}
\item{gap_mean}{The mean of \code{gap}, which equals the gap at the worst group's mean regressors.}
\item{fitted.values, residuals}{From each observation's own group regression; \code{NA} for the middle groups.}
\item{rows}{The rows of \code{data} used.}
}
\details{
\code{gap} is the inefficiency part of the decomposition in Kumbhakar, Wang and Horncastle (2015, eq. 4.31), in logs. Their other part, the difference between the groups that is explained by their regressors, is not reported.

\bold{What the gap means.} It compares groups, not firms with a frontier, so it understates inefficiency to the extent that the best group is itself inefficient. It also grows with \code{groups}, and any difference in technology between the groups counts as inefficiency.

\bold{Choose \code{sort_by} with care.} A measure built from the response, such as average cost, sorts firms on their luck as well as their inefficiency, and the gap then includes both. In 500 replications of \eqn{y = 1 + 0.5x + v - u} with \eqn{n = 1000}, half-normal \eqn{u}, \eqn{\sigma_u = 0.5} and \eqn{\sigma_v = 0.3}, the gap was compared with the true difference in mean \eqn{u} between the two groups:

\tabular{lll}{
  \code{sort_by} \tab true difference \tab mean gap \cr
  a separate noisy measure of \eqn{u} \tab 0.528 \tab 0.528 \cr
  output net of the regressors, \eqn{v - u} \tab 0.528 \tab 1.073
}

\bold{Efficiency.} The approach does not score firms, so \code{efficiency(fit)} is refused. \code{efficiency(fit, type = "group")} returns \code{exp(-gap)} for the worst group's observations and \code{NA} for the rest.
}
\references{
Berger, A.N. and Humphrey, D.B. (1991). The dominance of inefficiencies over scale and product mix economies in banking. \emph{Journal of Monetary Economics}, 28(1), 117--148.

Kumbhakar, S.C., Wang, H.-J. and Horncastle, A.P. (2015). \emph{A Practitioner's Guide to Stochastic Frontier Analysis Using Stata}. Cambridge University Press.
}
\seealso{\code{\link{cmad}}, \code{\link{sfm}}, \code{\link{efficiency}}}
\examples{
set.seed(1)
d <- data.frame(x = rnorm(400), u = rexp(400, 2))
d$logq <- 1 + 0.5 * d$x + rnorm(400, 0, 0.1) - d$u
d$rating <- -d$u + rnorm(400, 0, 0.2)

fit <- tfa(logq ~ x, data = d, sort_by = "rating")
summary(fit)
summary(efficiency(fit, type = "group"))
}
