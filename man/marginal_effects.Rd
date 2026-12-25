\name{marginal_effects}
\alias{marginal_effects}
\title{Marginal Effects of the Variance Determinants on Inefficiency}
\description{
For a model whose inefficiency scale depends on covariates (the \code{_Z}
models), the marginal effects of those covariates on the mean and variance of
the inefficiency term, \eqn{\partial E[u]/\partial z_k} and
\eqn{\partial \mathrm{Var}[u]/\partial z_k}. A dummy or categorical
determinant gets a discrete change instead, \eqn{E[u \mid z_k = 1] - E[u \mid z_k = 0]}
(see \code{discrete}).

\tabular{lll}{
  \strong{Fit} \tab \strong{Link on \eqn{\sigma_u}} \tab \strong{Covariates reported} \cr
  \code{sfm()} \code{"NHN_Z"}, \code{"NE_Z"} \tab SD (default) or \code{z_link = "var"} \tab those in \code{z} \cr
  \code{sfm()} \code{"NTN"} with \code{uhet}/\code{muhet} \tab SD (default) or \code{z_link = "var"} \tab those in either design \cr
  \code{sfm()} \code{"NTN"} with \code{scaling} \tab one factor \eqn{h(z)} \tab those in \code{scaling} \cr
  \code{psfm()} \code{"TRE_Z"}, \code{"GTRE_Z"} \tab variance \tab those in \code{z} (or \code{zp}, \code{component = "h"})
}
}
\usage{
marginal_effects(object, average = FALSE, component = c("u", "h"),
                 discrete = "auto", se = c("none", "delta"), level = 0.95)
}
\arguments{
  \item{object}{an object of class \code{"sfareg"} from \code{\link{sfm}}
    (\code{"NHN_Z"}, \code{"NE_Z"}, or \code{"NTN"} fitted with
    \code{uhet}/\code{muhet}) or \code{\link{psfm}}
    (\code{"TRE_Z"}, \code{"GTRE_Z"}), fitted with a variance-determinant
    formula such as \code{y ~ x1 + x2 | z}.}
  \item{component}{which inefficiency component to differentiate. \code{"u"}
    (the default) is the only choice for every model except
    \code{psfm(model_name = "GTRE_Z")}, where it is the \emph{transient}
    component; \code{"h"} selects that model's \emph{persistent} component,
    parameterized by the third formula segment \code{y ~ x | z | zp}. The
    output columns are named after the component, so a table cannot be misread
    once separated from the call that produced it.}
  \item{discrete}{which determinants get a discrete change rather than a
    derivative. \code{"auto"} (the default) treats every 0/1 column of the
    design as a dummy. A character vector names columns instead: a named 0/1
    column is a dummy, and a named column with more values (an ordinal such as
    an age class coded 1, 2, 3, entering the index linearly) gets the change
    per unit across its observed range. Include \code{"auto"} in the vector to
    add the 0/1 columns as well, e.g. \code{discrete = c("auto", "Age")}.
    \code{NULL} (or \code{FALSE}) reports derivatives throughout, which is
    the output of releases before 1.3.0. See \sQuote{Discrete determinants}.}
  \item{average}{if \code{TRUE}, return only the named vector of average
    marginal effects. Default \code{FALSE}, which returns the full
    per-observation table with that vector attached as the \code{"average"}
    attribute.}
  \item{se}{\code{"none"} (the default) reports point estimates only.
    \code{"delta"} adds delta-method standard errors and Wald intervals,
    built from \code{vcov(object)} for the variance-block parameters and a
    numerical Jacobian of the effects. The bounds are not truncated, so an
    interval for a positive quantity can cross zero. A fit whose covariance is
    missing for those parameters (for example a fit at a boundary) is refused
    rather than given an interval.}
  \item{level}{confidence level of the intervals, a single number strictly
    between 0 and 1. Used only with \code{se = "delta"}.}
}
\details{
A \eqn{\delta} coefficient is not interpretable on its own: it sits in a log
link for a scale parameter, so its units are neither those of \eqn{u} nor
those of \eqn{z}, and its magnitude is not comparable across models whose link
differs. The marginal effect is on the scale of \eqn{u}, and is what applied
work reports.

Writing \eqn{s = \sigma_u(z)}, every derivative reduces to
\eqn{\partial s/\partial z_k} times a constant that cancels back into the
moment itself. For the half-normal and the exponential alike:

\deqn{\textrm{SD link:} \quad \partial E[u]/\partial z_k = \delta_k E[u],
      \qquad \partial \mathrm{Var}[u]/\partial z_k = 2\delta_k \mathrm{Var}[u]}
\deqn{\textrm{variance link:} \quad \partial E[u]/\partial z_k = (\delta_k/2) E[u],
      \qquad \partial \mathrm{Var}[u]/\partial z_k = \delta_k \mathrm{Var}[u]}

\strong{The truncated normal does not reduce this way.} For
\code{model_name = "NTN"} the pre-truncation mean \eqn{\mu} enters
\eqn{E[u]} alongside the scale, so \eqn{E[u]} is not proportional to
\eqn{\sigma_u} and the one-line forms above do not apply. With
\eqn{a = \mu/\sigma_u} and \eqn{\lambda(a) = \phi(a)/\Phi(a)},

\deqn{E[u] = \mu + \sigma_u \lambda(a), \qquad
      \mathrm{Var}[u] = \sigma_u^2 \left(1 - \lambda(a)(\lambda(a) + a)\right)}

and, since \eqn{\lambda'(a) = -\lambda(a)(\lambda(a) + a)},

\deqn{\partial E[u]/\partial \mu = 1 - \lambda(\lambda + a), \qquad
      \partial E[u]/\partial \sigma_u = \lambda + a\lambda(\lambda + a).}

The reported effect is the chain rule through \emph{both} designs, since
\eqn{\mu} and \eqn{\sigma_u} may depend on different covariates:
\eqn{\partial \mu/\partial z_k = \delta^{\mu}_k} (an identity link) and
\eqn{\partial \sigma_u/\partial z_k} as above. A covariate appearing in one
design but not the other contributes only through that one, and every
non-constant covariate of either design gets a column, so \code{muhet = ~ z}
alone, with a constant \eqn{\sigma_u}, still reports \eqn{z}. Note that
\eqn{\delta^{\mu}} is therefore \emph{not} a semi-elasticity, unlike the
scale coefficients.

\strong{The scaling property is exact and needs no family branch.} Under
\code{sfm(scaling = ~ z)} --- implemented for \code{model_name = "NTN"} only,
since for a half-normal \eqn{h|N(0,\sigma^2)|} \emph{is}
\eqn{|N(0,(h\sigma)^2)|} and \code{uhet} already fits it --- one factor
\eqn{h(z) = \exp(z'\delta_s)} multiplies both the scale and the
pre-truncation mean. So \eqn{a = \mu/\sigma_u} is constant in \eqn{z},
\eqn{E[u] = h\,E[u^*]}, and

\deqn{\partial E[u]/\partial z_k = \delta_{s,k} E[u], \qquad
      \partial \mathrm{Var}[u]/\partial z_k = 2\delta_{s,k} \mathrm{Var}[u]}

whatever the inefficiency family is. Here \eqn{\delta_{s,k}} \emph{is} the
semi-elasticity \eqn{\partial \log E[u]/\partial z_k}, so
\code{dE\_u.dz / E\_u} is constant across observations by construction.

\strong{The factor of two matters.} \code{sfm()}'s \code{"NHN_Z"} and
\code{"NE_Z"} place the linear predictor on the standard deviation,
\eqn{\sigma_u = \exp(z'\delta)}, while \code{psfm()}'s \code{"TRE_Z"} and
\code{"GTRE_Z"} place it on the variance,
\eqn{\sigma_u = \sqrt{\exp(z'\delta)}}. Reading a \eqn{\delta} from one family
with the other's convention in mind is wrong by exactly this factor. Reporting
the marginal effect instead of the coefficient removes the trap, since the
effect is on the scale of \eqn{u} either way.

The link is read from the fit rather than assumed, so a \code{\link{sfm}}
model fitted with \code{z_link = "var"} and a \code{\link{psfm}} model are
handled the same way and their effects are directly comparable.

\code{psfm(model_name = "GTRE_Z")} separates \emph{persistent} inefficiency
\eqn{h_i} from \emph{transient} \eqn{u_{it}} and gives each its own
determinant block, so both are available: \code{component = "u"} for the
transient effects and \code{component = "h"} for the persistent ones. Each
block is located by NAME rather than by position, because the \eqn{\sigma_h}
coefficients are the trailing ones and a positional rule would report them
under a \eqn{\sigma_u} label.

Effects are per observation, because \eqn{\sigma_u} varies with \eqn{z}.
Constant columns of the \eqn{z} design are dropped: the derivative with
respect to an intercept is not a marginal effect.

\strong{Discrete determinants.} A derivative with respect to a dummy describes
a change that cannot happen. For a 0/1 column the reported effect is the
first difference

\deqn{\Delta E[u]_i = E[u \mid z_{ik} = 1, z_{i,-k}] - E[u \mid z_{ik} = 0, z_{i,-k}],}

per observation, with every other determinant at its observed value, and the
same for \eqn{\mathrm{Var}[u]}; \code{average = TRUE} averages it over
observations. Both moments are recomputed from the full formula at each value,
through every design the column appears in. For the truncated normal that
moves \eqn{\mu} and \eqn{\sigma_u} together, a column in the \eqn{\mu}
design alone included; under the scaling property it moves \eqn{h(z)}. For a
named ordinal column \eqn{z_k} with observed range \eqn{[a, b]} the effect is
\eqn{(E[u \mid z_k = b] - E[u \mid z_k = a]) / (b - a)}, the average change
for a one-unit step, computed for every observation. For a class coded 1 to 3
this is \eqn{(E[u \mid 3] - E[u \mid 1])/2}.

When several dummies come from one \code{factor()}, each level is compared
with the reference level, with that factor's other dummies held at zero, so no
impossible combination is evaluated. Designs built from \code{uhet},
\code{muhet} or \code{scaling} record which dummies belong together. A pipe
segment's design (\code{y ~ x | z}) does not, so the record is rebuilt from
the fit's formula and stored data; if that is not possible (no data stored on
the fit), each 0/1 column is switched on its own, holding the others at their
observed values.
Discrete columns are named \code{DeltaE_u.<z>} and \code{DeltaVar_u.<z>}
rather than \code{dE_u.d<z>}, and the \code{"effect_type"} attribute says
which kind each column is.

Standard errors are deliberately not reported. The effect is a nonlinear
function of both \eqn{\delta} and \eqn{z}, so its sampling distribution
requires the delta method through the full covariance matrix or a bootstrap;
a number printed without one would be read as inference.
}
\value{
With \code{average = FALSE}, a data frame with one row per observation:
\code{sigma_u}, \code{E_u}, \code{Var_u}, then one \code{dE_u.d<z>} and one
\code{dVar_u.d<z>} column per non-constant variance determinant, or, for a
discrete determinant, one \code{DeltaE_u.<z>} and one \code{DeltaVar_u.<z>}
column. With
\code{component = "h"} the same columns are named \code{sigma_h},
\code{E_h}, \code{Var_h}, \code{dE_h.d<z>} and \code{dVar_h.d<z>}.
Attributes \code{"average"} (the average marginal effects), \code{"link"},
\code{"family"} and \code{"component"} record the convention used, and
\code{"effect_type"} gives each effect column's kind: \code{"derivative"},
\code{"discrete"} (a 0/1 dummy), \code{"one step"} (a named ordinal) or
\code{"factor level"}.

With \code{average = TRUE}, just the named vector of average marginal effects.

With \code{se = "delta"} and \code{average = TRUE}, a data frame with columns
\code{effect}, \code{estimate}, \code{se}, \code{lower} and \code{upper}, one
row per effect, and attribute \code{"level"}. With \code{se = "delta"} and
\code{average = FALSE}, the per-observation data frame above with extra
attributes \code{"se"}, \code{"lower"} and \code{"upper"} (data frames with
one column per effect) and \code{"level"}.
}
\seealso{
\code{\link{sfm}}, \code{\link{efficiency_ci}}
}
\examples{
dat <- data_gen_cs(N = 300, rand = 1, sig_u = 1, sig_v = 0.3,
                   cons = 0.5, beta1 = 0.5, beta2 = 0.5, a = 5, mu = 0.5)
fit <- sfm(y_pcs_z ~ x1 + x2 | z, data = dat, model_name = "NHN_Z")

me <- marginal_effects(fit)
head(me)

## The conventional summary.
marginal_effects(fit, average = TRUE)
}
\keyword{models}
