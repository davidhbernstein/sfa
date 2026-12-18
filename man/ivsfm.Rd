\name{ivsfm}
\alias{ivsfm}
\title{Stochastic Frontier Models with Endogenous Regressors}
\description{
Fits the stochastic frontier model of Amsler, Prokhorov and Schmidt (2016) in
which one or more regressors is endogenous: correlated with the noise
\eqn{v}, not with the inefficiency. With \code{uhet} the model becomes that of
Amsler, Prokhorov and Schmidt (2017), in which environmental variables
entering the inefficiency scale may themselves be endogenous. Three
estimators are provided:

\tabular{lll}{
  \bold{\code{model_name}} \tab \bold{estimator} \tab \bold{when to use it} \cr
  \code{"IVLIML"} (default) \tab full-information maximum likelihood \tab efficient, and its standard errors are correct as reported \cr
  \code{"IVCF"} \tab two-step control function (Kutlu, 2010) \tab cheaper; its standard errors are too small when the endogeneity is real \cr
  \code{"C2SLS"} \tab corrected 2SLS \tab closed form, no likelihood; no \code{uhet}
}
}
\usage{
ivsfm(formula, endogenous, instruments, data,
      model_name = c("IVLIML", "IVCF", "C2SLS"), uhet = NULL,
      inefdec = TRUE, maxit.bobyqa = 10000, maxit.psoptim = 1000,
      maxit.optim = 1000, start_val = FALSE, PSopt = FALSE,
      optHessian = TRUE, Method = "L-BFGS-B", verbose = FALSE,
      keep_objective = FALSE, rand.psoptim = NULL)
}
\arguments{
\item{formula}{The structural frontier, \code{y ~ x1 + x2}, listing all
  regressors including the endogenous ones.}
\item{endogenous}{One-sided formula naming the endogenous regressors,
  \code{~ x2}. Each term must appear, written the same way, in
  \code{formula} or in \code{uhet}: a frontier term \code{log(x2)} is
  declared endogenous with \code{~ log(x2)}. A frontier term built from an
  endogenous variable, such as \code{I(x2^2)} or \code{x1:x2} beside
  \code{~ x2}, is endogenous too and must be listed as well; leaving it out
  is an error, since it would otherwise serve as its own instrument.}
\item{instruments}{One-sided formula of the \emph{excluded} instruments,
  \code{~ w1 + w2}. The included exogenous regressors are added automatically,
  those of the frontier and the exogenous \code{uhet} variables alike, so
  only the outside instruments are listed here. There must be at least as
  many as there are endogenous variables.}
\item{data}{A \code{data.frame} holding every variable in the four formulas.}
\item{model_name}{\code{"IVLIML"} (the default), \code{"IVCF"} or
  \code{"C2SLS"}; see \sQuote{Details}.}
\item{uhet}{Optional one-sided formula of environmental variables, giving
  \eqn{\sigma_{U,i} = \sigma_U \exp(q_i'\delta)}. Supplying it selects the
  2017 model; omitting it gives the 2016 one. Variables may appear in both
  \code{uhet} and \code{endogenous}. A \code{uhet} term built from an
  endogenous variable, such as \code{I(q2^2)} beside \code{~ q2}, must be
  listed in \code{endogenous} too; leaving it out is an error. Not available for \code{"C2SLS"},
  whose moment correction is homoskedastic; supplying it there is an error.}
\item{inefdec}{\code{TRUE} (default) for a production frontier, where
  inefficiency is subtracted; \code{FALSE} for a cost frontier.}
\item{maxit.bobyqa, maxit.psoptim, maxit.optim}{Iteration caps for the three
  optimizer stages. Ignored by \code{"C2SLS"}, which is closed-form.}
\item{start_val}{\code{TRUE} names the starting-value vector returned as \code{$start_v}. Starting values cannot be supplied: they are built from 2SLS, and a numeric vector is an error.}
\item{PSopt}{Run the particle-swarm stage between BOBYQA and \code{optim}.}
\item{optHessian}{Compute the Hessian, and with it the standard errors. With \code{FALSE} the final \code{optim} stage is not run at all, so the estimates reported are the preceding stage's and can differ from the default fit's wherever that stage had not already converged.}
\item{Method}{Method passed to \code{optim} for the final stage. Must be
\code{"L-BFGS-B"}: it is the only \code{optim} method that applies the lower
and upper bounds this package uses to keep scale parameters positive, and any
other value is refused with an error rather than quietly optimized without
them.}
\item{verbose}{Report optimizer progress.}
\item{keep_objective}{Logical. Retain the likelihood closure on the fitted object as \code{$objective}, so the score-based tools can difference it: \code{vcov(type = "bhhh")} (OPG/BHHH standard errors), \code{\link{influence_sfa}}, the \pkg{sandwich} methods, \code{\link{TIC}} and \code{vuong}. New in 1.3.0, for \code{"IVLIML"} and \code{"IVCF"}. It has no effect for \code{"C2SLS"}, which is two-stage least squares with a corrected intercept rather than maximum likelihood and so has no score; that case warns. For \code{"IVCF"} the reduced-form parameters are held at their OLS values, so the resulting standard errors (like the Hessian ones) condition on the first stage rather than correcting for it. \code{FALSE} by default, because a closure carries its enclosing environment.}
\item{rand.psoptim}{Optional seed for the particle-swarm stage.}
}
\details{
\subsection{Formula syntax}{
Unlike the rest of the package neither \code{formula} nor \code{endogenous} nor
\code{instruments} takes a \code{|} segment. A pipe means \dQuote{variance
determinant} in \code{\link{sfm}} and \code{\link{psfm}}, and reusing it here
for \pkg{ivreg}-style instrument syntax would give the same character two
meanings across entry points, so a pipe is an error rather than being
reinterpreted.
}

\subsection{The model}{
Writing \eqn{p_i} for the endogenous block and \eqn{z_i} for
the instruments,
\deqn{y_i = \beta'x_i + v_i - u_i, \qquad p_i = \Pi'z_i + \xi_i}
\deqn{u_i = \sigma_{U,i}|U_i|, \quad U_i \sim N(0,1), \qquad
      (v_i, \xi_i') \sim N(0, \Omega)}
with \eqn{u_i} independent of \eqn{(v_i, \xi_i)}. Endogeneity is the
correlation between \eqn{\xi} and \eqn{v}: the regressors are correlated with
the \emph{noise}, not with the inefficiency.

Conditioning \eqn{v} on \eqn{\xi} turns this into an ordinary normal--half-normal
frontier in a shifted residual with a smaller noise variance,
\deqn{\mu_{c,i} = \Sigma_{v\xi}\Sigma_{\xi\xi}^{-1}\xi_i, \qquad
      \sigma_c^2 = \sigma_V^2 - \Sigma_{v\xi}\Sigma_{\xi\xi}^{-1}\Sigma_{\xi v}}
which is what makes the likelihood closed-form and needs no simulation.
}

\subsection{The estimators}{
\describe{
  \item{\code{"IVLIML"}}{APS (2016) Equation (13): maximum likelihood over the
    frontier and the reduced form jointly, so \eqn{\Pi} and
    \eqn{\Sigma_{\xi\xi}} are estimated alongside \eqn{\beta}. Efficient, and
    its standard errors are correct as reported. It is \bold{seeded from the
    \code{"IVCF"} solution} rather than from \eqn{t = 0}, which is why fitting
    it runs a cheap control-function fit first. \eqn{t = 0} is
    \eqn{\rho = 0} exactly (the point where the frontier and reduced-form
    blocks are independent, so the likelihood has no gradient in \eqn{\rho}
    there) and it is also the centre of the search box, which put the corner
    \eqn{\rho = -10/\sqrt{101}} exactly as far from the start as the true
    optimum. Through version 1.2.0 the optimizer took that corner on a minority
    of samples and reported the result as an ordinary fit. Since \code{"IVCF"}
    is this same likelihood with \eqn{\Pi} and \eqn{\Sigma_{\xi\xi}} held
    at least squares, its answer is a point of \code{"IVLIML"}'s own parameter
    space, not an approximation carried in from elsewhere.}
  \item{\code{"IVCF"}}{The two-step control function of Kutlu (2010), described
    in APS (2016) Section 4.4. \eqn{\Pi} and \eqn{\Sigma_{\xi\xi}} are fixed at
    their reduced-form least-squares values and only the frontier block is
    maximized. Cheaper, still consistent, but it discards the information about
    the reduced form carried in the frontier likelihood; its conventional
    standard errors understate the true ones unless \eqn{\Sigma_{v\xi} = 0}.
    Measured over 30 replications at \eqn{n = 1000}: with \eqn{\rho = 0.6}
    the mean reported standard error on the endogenous coefficient is 0.912 of
    the Monte Carlo standard deviation, while \code{"IVLIML"}'s is 1.005; with
    \eqn{\rho = 0} the two are identical, as the theory says they should be.
    Bootstrap, or use \code{"IVLIML"}, when the standard errors matter.}
  \item{\code{"C2SLS"}}{APS (2016) Section 4.1: 2SLS, then \eqn{\sigma_U} and
    \eqn{\sigma_V} from the second and third moments of the residuals, then the
    intercept corrected by \eqn{\sqrt{2/\pi}\,\hat\sigma_U}. The residuals use
    the \emph{actual} endogenous regressors, not their fitted values, which the
    paper flags explicitly. Moment-based rather than likelihood-based, so the
    fit carries no \code{$opt} and \code{\link{logLik}} returns \code{NA} with
    a warning: the same footing as \code{psfm}'s \code{"GTRE_SEQ1"}. It
    estimates no \eqn{\rho}, since it never models the correlation it corrects
    for.}
}
}

\subsection{Inefficiency}{
\code{jlms} implements APS (2016) Equations (14)--(15),
which condition on \eqn{\xi} as well as on \eqn{\varepsilon}. Since \eqn{\xi}
is correlated with \eqn{v} it carries information about \eqn{u} even though
\eqn{u} is independent of \eqn{\xi}, so this is a strictly better predictor
than the plain Jondrow et al. (1982) formula.
}

\subsection{What is assumed, and what is not covered}{
\eqn{u} is assumed independent
of \eqn{(v, \xi)}. The case where the reduced-form error is correlated with the
inefficiency as well requires the copula likelihood of APS (2016) Section 4.5
and is \emph{not} implemented; the paper notes there that two intuitive
approaches to that case do not work.
}

\subsection{Standard errors for \eqn{\rho}}{
Standard errors for \eqn{\rho} arrived in 1.2.0. They were previously
reported as \code{NA}, on the ground that \eqn{\rho = t/\sqrt{1+t't}} has a
non-diagonal Jacobian and a delta-method value computed as though it were
diagonal would be wrong. That much was true, but the Jacobian itself is short (\eqn{J = (I - \rho\rho')/s} with \eqn{s = \sqrt{1+t't}}), so
\eqn{\mathrm{Var}(\hat\rho) = J\,\mathrm{Var}(\hat t)\,J'} is available
exactly. Checked against a numerical Jacobian in the tests, and validated
end-to-end by the size of \code{\link{endogeneity_test}}, which is 0.046 at a
nominal 5\% over 1000 replications.
}
}
\value{
An object of class \code{"sfareg"}. \code{out} is a \code{p x 3} matrix, one
row per parameter, columns \code{par}, \code{st_err} and \code{t-val}.
For \code{"IVLIML"} and \code{"IVCF"} the parameters are the frontier
coefficients, \code{sigma_u}, \code{sigma_v}, any \code{delta_} terms from
\code{uhet}, and one \code{rho_} per endogenous variable. For \code{"C2SLS"}
they are \code{sigma_u} and \code{sigma_v} first, then the frontier
coefficients, all with \code{NA} standard errors; it reports no \code{rho_},
and the fit carries no \code{rho}, \code{vcov_rho} or \code{sigma_c}.
Alongside the usual components:
\item{Pi}{Reduced-form coefficient matrix: estimated jointly for
  \code{"IVLIML"}, the least-squares value for \code{"IVCF"} and
  \code{"C2SLS"}.}
\item{Sigma_xi}{Reduced-form error covariance, on the same footing as
  \code{Pi}.}
\item{rho}{Correlation of each reduced-form error with \eqn{v}, for a
  cost frontier (\code{inefdec = FALSE}) as for a production one. The
  \code{rho_} rows are named after the columns of the \code{endogenous}
  design, for example \code{rho_log(x2)}.}
\item{sigma_c}{The conditional noise standard deviation \eqn{\sigma_c}, which
  is smaller than \code{sigma_v} whenever \eqn{\rho \ne 0}.}
\item{b_2sls}{The 2SLS coefficients, which seed the likelihood and are the
  estimate \code{"C2SLS"} corrects.}
\item{wrong_skew}{Whether the 2SLS residuals are skewed the wrong way.}
\item{jlms, efficiency}{\eqn{E[u_i \mid \varepsilon_i, \xi_i]} and
  \code{exp(-jlms)}. For \code{"C2SLS"}, which estimates no \eqn{\rho},
  \code{jlms} is \eqn{E[u_i \mid \varepsilon_i]}.}
\item{exp_u_hat}{\eqn{E[\exp(-u_i) \mid \cdot]} (Battese and Coelli 1988)
  under the same posterior; this, not \code{efficiency}, is what
  \code{\link{efficiency}(type = "bc")} returns.}
\item{vcov_rho}{The full \eqn{q \times q} covariance of \eqn{\hat\rho}, which
  \code{\link{endogeneity_test}} needs for the joint Wald statistic.}
\item{inefdec}{The orientation this fit used, as a scalar logical: \code{TRUE} for a production frontier, \code{FALSE} for a cost one. Recorded at fit time so that post-estimation functions (\code{\link{efficiency}} with \code{logDepVar = FALSE}, the robust accessors, the composed CDF) do not have to re-evaluate the \code{inefdec} argument of the recorded call, which fails when it was passed as a variable that is no longer in scope.}
\item{used_rows}{The rows of \code{data} the fit used: those complete in
  the frontier, \code{endogenous}, \code{instruments} and \code{uhet}
  together. \code{fitted()}, \code{residuals()} and \code{predict()} read
  it, so a missing value in an instrument alone no longer misaligns them.}
\item{data}{The \code{data} argument as supplied, so that \code{fitted()}, \code{residuals()}, \code{predict()} and \code{efficiency(logDepVar = FALSE)} do not have to find it again, which fails once it is out of scope (for example, a fit made inside a function from a formula built outside it). \code{NULL} when no \code{data} was given.}
}
\references{
Amsler, C., Prokhorov, A. and Schmidt, P. (2016). Endogeneity in stochastic
frontier models. \emph{Journal of Econometrics}, \bold{190}(2), 280--288.

Amsler, C., Prokhorov, A. and Schmidt, P. (2017). Endogenous environmental
variables in stochastic frontier models. \emph{Journal of Econometrics},
\bold{199}(2), 131--140.

Kutlu, L. (2010). Battese-Coelli estimator with endogenous regressors.
\emph{Economics Letters}, \bold{109}(2), 79--81.
}
\seealso{\code{\link{endogeneity_test}} for the Wald test of whether the
correction was needed at all; \code{\link{sfm}} for the frontier without one.}
\examples{
\donttest{
set.seed(1)
n   <- 600
w1  <- rnorm(n); w2 <- rnorm(n); x1 <- rnorm(n)
eta <- rnorm(n)
v   <- 0.5 * (0.6 * eta + sqrt(1 - 0.6^2) * rnorm(n))
x2  <- 0.9 * w1 - 0.7 * w2 + 0.5 * x1 + eta
y   <- 0.5 + 0.8 * x1 - 0.6 * x2 + v - abs(rnorm(n))
dat <- data.frame(y = y, x1 = x1, x2 = x2, w1 = w1, w2 = w2)

fit <- ivsfm(y ~ x1 + x2, endogenous = ~x2, instruments = ~ w1 + w2,
             data = dat)
fit$out

## Ignoring the endogeneity biases the coefficient on x2 toward zero.
sfm(y ~ x1 + x2, model_name = "NHN", data = dat)$out
}
}
\keyword{models}
