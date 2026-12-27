\name{ttsfm}
\alias{ttsfm}
\title{Two-Tier Stochastic Frontier Model}
\description{
Fits the two-tier stochastic frontier model (2TSF): the composed error is a symmetric noise term plus two one-sided components pulling in opposite directions, \eqn{\varepsilon = v - u + w} (for example buyer and seller informational rents).
\itemize{
\item \code{"TTNE"}: \eqn{u} and \eqn{w} exponential.
\item \code{"TTHN"}: \eqn{u} and \eqn{w} half-normal.
\item \code{"TTNLS"}: nonlinear least squares, with no distributional assumption. It estimates the frontier slopes only; see \sQuote{Details}.
}
}
\usage{ttsfm(formula, model_name = c("TTNE", "TTHN", "TTNLS"),
data, z_link = c("sd", "var"), maxit.bobyqa = 80000,
maxit.psoptim = 1000, maxit.optim = 1000,
REPORT = 1, trace = 0, pgtol = 0, start_val = FALSE, PSopt = FALSE,
optHessian = TRUE, inefdec = TRUE, upper = NA,
Method = "L-BFGS-B", logit = TRUE, verbose = FALSE,
keep_objective = FALSE, rand.psoptim = NULL, uhet = NULL, whet = NULL,
                    vhet = NULL)}
\arguments{
\item{formula}{A symbolic description of the frontier, \code{y ~ x1 + x2}. Use \code{y ~ x | zu | zw} to allow determinants \code{zu} of the first one-sided component and \code{zw} of the second.}
\item{model_name}{\code{"TTNE"}, \code{"TTHN"} or \code{"TTNLS"}; see \sQuote{Description}. Matching ignores case, so \code{"ttne"} and \code{"TTNE"} are the same choice.}
\item{data}{A data frame containing the variables named in \code{formula}.}
\item{z_link}{Scale on which the variance-determinant linear predictors are placed. \code{"sd"} (the default, and \code{ttsfm}'s historical convention) sets \eqn{\sigma_u = \exp(z_u'\delta)} and likewise for \eqn{\sigma_w}; \code{"var"} sets \eqn{\sigma_u = \sqrt{\exp(z_u'\delta)}}, matching \code{\link{psfm}} and the competing packages. The two are reparameterizations of the same model, with identical maximised log-likelihood and frontier coefficients, but \eqn{\delta} under the SD link is exactly \bold{half} \eqn{\delta} under the variance link, so a \eqn{\delta} from \code{ttsfm} is not comparable with one from \code{psfm} or \pkg{sfaR} unless the same convention is used. See \code{\link{sfm}}, which gained the same argument.}
\item{maxit.bobyqa}{Maximum number of iterations for the bobyqa optimization routine.}
\item{maxit.psoptim}{Maximum number of iterations for the psoptim optimization routine.}
\item{maxit.optim}{Maximum number of iterations for the optim optimization routine.}
\item{REPORT, trace, pgtol, upper}{Accepted but not used by \code{ttsfm()}: the optimizer's own tracing is controlled by \code{verbose}, and its bounds are set internally.}
\item{start_val}{\code{FALSE} (the default) to build starting values from the data, or a numeric vector giving them directly, in the optimizer's parameter order.}
\item{PSopt}{Logical. Run the particle-swarm stage (\code{pso::psoptim}) between \code{bobyqa} and \code{optim}. \code{FALSE} by default. The swarm is the only stochastic step in \code{ttsfm()}: with the default, a fit is fully deterministic given the data and does not depend on the session's random-number state. See \code{rand.psoptim}.}
\item{optHessian}{Logical. Finish with \code{optim()} and a numerically differentiated Hessian? Standard errors and t-values require \code{TRUE}, the default. With \code{FALSE} the final \code{optim} stage is not run at all, so the estimates reported are the preceding stage's and can differ from the default fit's wherever that stage had not already converged.}
\item{inefdec}{Has no effect in \code{ttsfm()}: the composed error is \eqn{v - u + w} whichever value is given, and \code{TRUE} and \code{FALSE} return identical fits. Read \code{sigma_u} as the component that lowers \eqn{y} and \code{sigma_w} as the one that raises it.}
\item{Method}{Method passed to \code{optim} for the final stage. Must be
\code{"L-BFGS-B"}: it is the only \code{optim} method that applies the lower
and upper bounds this package uses to keep scale parameters positive, and any
other value is refused with an error rather than quietly optimized without
them.}
\item{logit}{Accepted but not used by \code{ttsfm()}.}
\item{verbose}{Logical. Print optimization progress messages? Default is \code{FALSE}.}
\item{keep_objective}{Logical. Retain the likelihood closure on the fitted object as \code{$objective}, so the score-based tools can difference it: \code{vcov(type = "bhhh")} (OPG/BHHH standard errors), \code{\link{influence_sfa}}, the \pkg{sandwich} methods, \code{\link{TIC}} and \code{vuong}. New in 1.3.0, for \code{"TTNE"} and \code{"TTHN"}. It has no effect for \code{"TTNLS"}, which is nonlinear least squares rather than maximum likelihood and so has no score; that case warns. \code{FALSE} by default, because a closure carries its enclosing environment.}
\item{rand.psoptim}{Integer seed for the particle-swarm stage, used only when \code{PSopt = TRUE}. The seed is applied to that stage alone and the caller's random-number state is restored afterwards. With \code{PSopt = TRUE} and the default \code{NULL} the swarm draws from the session's random-number state, so set a seed whenever a result must be reproducible across sessions or package versions.}
\item{uhet}{Optional one-sided formula for the determinants of \eqn{\sigma_u}, as in \code{uhet = ~ z1 + z2}. The same block as the formula's first pipe segment, writing the same model; give it one way or the other, not both. New in 1.3.0; see \sQuote{Pipes or named arguments}.}
\item{whet}{Optional one-sided formula for the determinants of \eqn{\sigma_w}, the SECOND one-sided component. The same block as the formula's second pipe segment. Usable on its own, in which case \eqn{\sigma_u} stays homoskedastic exactly as \code{y ~ x | 1 | zp} means. New in 1.3.0.}
\item{vhet}{Optional one-sided formula for the determinants of \eqn{\sigma_v}, the NOISE scale, as in \code{vhet = ~ zv}. There is no pipe segment for this block and deliberately so: a fourth segment would give one character a third meaning in one formula. The predictor is on the log standard-deviation scale, \eqn{\sigma_{v,i} = \exp(z_v'\delta_v)}, matching the slot it replaces rather than \code{z_link}. Implemented for \code{model_name} \code{"TTNE"} and \code{"TTHN"}; \code{"TTNLS"} is refused, since nonlinear least squares targets \eqn{E[e] = \sigma_u - \sigma_w} and \eqn{\sigma_v} never enters its objective. With \code{vhet} given there is no single \eqn{\sigma_v} to report, so those rows become coefficients named \code{Zv.}, and the fitted per-observation scale is returned as \code{$sigma_v}. New in 1.3.0.

\bold{Read the standard errors.} \eqn{\sigma_v} is weakly identified in a two-tier model: separating a small symmetric component from the difference of two one-sided ones is intrinsically hard, and the determinants of \eqn{\sigma_v} inherit that. On a 1200-observation design with \eqn{\sigma_v} running from 0.30 to 0.67 against \eqn{\sigma_u = 1} and \eqn{\sigma_w = 0.8}, a single sample returned a slope of 2.33 where the truth was 0.80, with a standard error of 0.93, so the estimate and the truth are not in conflict. The estimator is centred (bias under one Monte Carlo standard error over 40 replications); it is the per-sample precision that is low. A \code{Zv.} coefficient read without its standard error, or a likelihood-ratio test against the homoskedastic fit, will overstate what one sample can establish.}
}
\details{
\subsection{The model}{
The two-tier stochastic frontier model (Polachek and Yoon, 1987) writes the composed error as \eqn{\varepsilon = v - u + w}, with \eqn{v} symmetric normal noise and \eqn{u}, \eqn{w} independent one-sided components: \eqn{u} lowers \eqn{y} below the frontier and \eqn{w} raises it above. \code{"TTNE"} assumes \eqn{u} and \eqn{w} are exponential; \code{"TTHN"} assumes they are half-normal.

Determinants of \eqn{u} and \eqn{w} enter through the second and third parts of a two-pipe formula, \code{y ~ x | zu | zw}, which parameterize \eqn{\sigma_u} and \eqn{\sigma_w} through a log link (see \code{z_link}).
}

\subsection{\code{"TTNLS"}}{
Nonlinear least squares makes no distributional assumption, and the price is that it identifies only the frontier slopes and a composite intercept. \eqn{E[y \mid x] = x'\beta - E[u] + E[w]}, so the sum of squares cannot separate \eqn{\sigma_u}, \eqn{\sigma_w} and the intercept. \code{ttsfm()} therefore:
\itemize{
\item reports an intercept that absorbs \eqn{E[w] - E[u]}, with standard errors for the intercept and slopes from the least-squares covariance \eqn{s^2 (X'X)^{-1}}. TTNLS is then ordinary least squares, and its coefficients and standard errors equal those of \code{lm()};
\item returns \code{NA} for \code{sigma_v}, \code{sigma_u} and \code{sigma_w}, with a warning;
\item returns \code{metrics} whose entries are all \code{NA}, since they are functions of those scales.
}
Determinants of \eqn{\sigma_u} or \eqn{\sigma_w} are refused with an error: with them the mean \eqn{x'\beta - \sigma_u(z) + \sigma_w(z_w)} does not identify the intercept apart from the scales' constants. Use \code{"TTNE"} or \code{"TTHN"} when the individual scales or their determinants are needed.
}

\subsection{Boundary fits and \code{metrics}}{
Like the other composed-error models in this package, \code{"TTNE"} and \code{"TTHN"} can have a genuine (non-error) boundary mode where a variance component is estimated near its numerical floor in some samples; spot-check fits before serious use. \code{"TTHN"}'s information-deficiency metrics (the \code{metrics} component) involve a large number of bivariate-normal-CDF evaluations and are more experimental than the parameter estimates themselves; they are \code{NULL} if that calculation fails.
}

\subsection{Iteration defaults}{
Like \code{sfm()} and \code{zsfm()}, \code{ttsfm()}'s likelihoods are closed-form, so its optimization defaults are much higher than \code{psfm()}'s, which uses simulated maximum likelihood for several models. See \code{\link{psfm}}'s Details.
}
\subsection{Pipes or named arguments}{
A determinant block may be written either as a pipe segment in \code{formula}
or as its own named argument, and the two write the \emph{same} model: the
named form is spliced into its pipe position before anything else runs, so both
routes are one code path and give bit-identical fits. Pipes are unchanged and
remain fully supported; nothing existing has to be rewritten.

The named form exists because pipe POSITION means different things in different
families. The second right-hand-side part is \eqn{\sigma_u} throughout, but the
third is \eqn{\sigma_w} in \code{\link{ttsfm}} and \eqn{\sigma_h} in
\code{\link{psfm}}'s \code{"GTRE_Z"}, and in \code{\link{zsfm}}'s
\code{"ZISF_Z"} the second part is not a variance at all but the mixing
probability's linear predictor. \code{y ~ x | z | zp} therefore cannot be read
without knowing which family it belongs to, while
\code{uhet = ~z, whet = ~zp} says it.

Giving one block both ways is an error rather than a silently resolved
conflict, since the formula a reader sees would otherwise differ from the model
that was fitted. A named argument is accepted exactly where its pipe segment
is: it is another spelling, not a way to add a determinant block to a model
that has none.
}
}
\references{Polachek, S. and Yoon, B.J. (1987). A Two-Tiered Earnings Frontier Estimation of Employer and Employee Information in the Labor Market. \emph{The Review of Economics and Statistics}.}
\author{David H. Bernstein and Christopher F. Parmeter}
\note{Standard errors require \code{optHessian = TRUE}.

\bold{\code{"TTHN"} will drive \eqn{\sigma_v} to zero when \eqn{\sigma_u} and \eqn{\sigma_w} are close, and that is the maximum likelihood estimate rather than a failure of the optimizer.} With \eqn{\sigma_u = \sigma_w} the difference \eqn{w - u} is already symmetric and heavy-tailed, so a small normal \eqn{v} underneath it is very nearly invisible: on a 2,000-observation draw at \eqn{\sigma_u = \sigma_w = 1} the \eqn{\sigma_v} profile is flat to 0.000 log units from \eqn{10^{-6}} upward and decreasing above 0.01, with no interior maximum, and the collapsed fit beats the true parameter values by 1.29 log units. The two-tier structure is identified; the noise underneath two equal and opposite tiers is not. Asymmetric \eqn{(\sigma_u, \sigma_w)} does not show this.

\bold{A non-zero L-BFGS-B code of 51 or 52 warns only when the point is not stationary.} That code depends on floating-point details, so it can come and go across platforms at one and the same optimum. The warning now checks the point instead: it stays silent when a Newton step from the returned estimates would improve the objective by less than \eqn{\sqrt{\epsilon}} times its value, using the fit's own Hessian, and it still warns when that Hessian is not positive definite. The estimates and the stored \code{opt$convergence} are unchanged.}

\value{
An object of class \code{"sfareg"} containing the following components:

\item{out}{A matrix with parameter estimates, standard errors, and t-values, one row per parameter.

\bold{Scale parameters are reported on their natural scale and named, as of 1.3.0.} The rows are \code{sigma_v}, \code{sigma_u} and \code{sigma_w}. Before 1.3.0 this matrix held raw optimizer values: the row labelled \code{sigv} was \eqn{\log\sigma_v}, and in the homoskedastic case the two one-sided scales were \emph{both} labelled \code{(Intercept)}, so \eqn{u} and \eqn{w} could not be told apart. Code that exponentiated these rows must stop doing so.

Where \eqn{\sigma_u} or \eqn{\sigma_w} carries determinants there is no single scale to report, so those rows stay as \emph{coefficients} on the link and take the prefixes \code{Zu.} and \code{Zw.}, which is also what makes the two blocks distinguishable when they share a covariate name. \code{sigma_v} is homoskedastic in every case and is always reported directly.

\bold{A t-value on a scale parameter is not a conventional test.} The null it corresponds to sits on the boundary of the parameter space, where the usual normal reference distribution does not apply. The column is reported for consistency with the rest of the package; read it as a rough magnitude, not as a p-value.}
\item{opt}{A list containing the optimization results from the final optimization procedure.}
\item{total_time}{The total computation time for model estimation, in seconds.}
\item{start_v}{The parameter vector at the end of the optimization, which for most models equals the first column of \code{out}. The name is historical: it is not the vector the optimization started from.}
\item{model_name}{\code{"TTNE"}, \code{"TTHN"} or \code{"TTNLS"}.}
\item{formula}{The formula used in the model specification.}
\item{coefficients}{A vector of estimated parameters.}
\item{std.errors}{A vector of standard errors for the estimated parameters (NA if \code{optHessian = FALSE}).}
\item{t.values}{A vector of t-values for the estimated parameters (NA if \code{optHessian = FALSE}).}
\item{metrics}{A list of information-deficiency measures (M1, M2, M5, M6, M7, M10; see Polachek and Yoon) evaluated at the final parameter estimates. \code{NULL} if the underlying calculation failed, and all \code{NA} for \code{"TTNLS"}; see \sQuote{Details}.}
\item{call}{The matched call.}
\item{used_rows}{Present only with \code{vhet}: the rows of \code{data} the fit used, complete in \code{formula} and \code{vhet} together, which \code{fitted()}, \code{residuals()} and \code{predict()} read so that a row dropped only for a missing \code{vhet} variable does not misalign them.}
\item{data}{The \code{data} argument as supplied, so that \code{fitted()}, \code{residuals()}, \code{predict()} and \code{efficiency(logDepVar = FALSE)} do not have to find it again, which fails once it is out of scope (for example, a fit made inside a function from a formula built outside it). \code{NULL} when no \code{data} was given.}
\item{inefdec}{The orientation this fit used, as a scalar logical: \code{TRUE} for a production frontier, \code{FALSE} for a cost one. Recorded at fit time so that post-estimation functions (\code{\link{efficiency}} with \code{logDepVar = FALSE}, the robust accessors, the composed CDF) do not have to re-evaluate the \code{inefdec} argument of the recorded call, which fails when it was passed as a variable that is no longer in scope.}
\item{nobs}{The number of observations used in the fit.}
\item{objective}{The likelihood closure, when \code{keep_objective = TRUE} (\code{"TTNE"} and \code{"TTHN"} only).}
\item{se_unresolved}{Present, for \code{"TTNE"} and \code{"TTHN"} fitted with \code{optHessian = TRUE}, only when at least one reported standard error could not be computed. A list naming those parameters (\code{parameters}, \code{n_missing} of \code{n_par}), the Hessian's \code{min_eigenvalue} and \code{max_eigenvalue}, whether it is \code{indefinite} (\code{NA} when the Hessian could not be read), and the \code{message} the fit warned with. An indefinite Hessian means the estimated variance of those parameters is negative, so no standard error exists for them at that point; it is \emph{either} a point that is not a maximum \emph{or} a boundary solution, where the Hessian in the full parameter space need not be positive definite, and this component does not distinguish the two; see \code{\link{tt_boundary_report}} for a collapsed scale. The standard errors that are reported are conditional on the same point. Printed by \code{print()} and \code{summary()}, because a warning does not survive \code{saveRDS()}.}
}
\examples{
\donttest{
library(sfa)

data <- data_gen_cs(N = 200, rand = 1, sig_u = 0.3, sig_v = 0.2,
                     cons = 2, beta1 = 0.5, beta2 = 0.3, a = 5, mu = 0)

eq <- y_pcs ~ x1 + x2

ttsfm(formula    = eq,
      model_name = "TTNE",
      data       = data)
}
}
