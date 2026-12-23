\name{psfm_bootstrap}
\alias{psfm_bootstrap}
\title{Parametric Bootstrap for \code{psfm()} Panel Stochastic Frontier Models}
\description{
Parametric bootstrap standard errors for a panel frontier fitted by
\code{\link[sfa]{psfm}}. For each of \code{BOOT} replications a new response
is simulated from the fitted parameters, with a data-generating process
specific to the model, and the model is refitted in parallel. Bootstrap
standard errors and t-values are returned for every parameter in
\code{psfm_object$out}.

Supported models: \code{"GTRE_Z"}, \code{"TRE_Z"}, \code{"GTRE"},
\code{"GTRE_FML"}, \code{"TRE"}, \code{"TFE"}, \code{"TFE_WMLE"} and
\code{"FD"}. See \sQuote{Supported models} in Details for why the others are
refused.
}
\usage{
psfm_bootstrap(psfm_object,
               numCores,
               BOOT,
               individual,
               h_type        = c("auto", "none", "scalar", "parametric"),
               maxit.psoptim = 1000,
               seed_offset   = 0,
               write_back    = TRUE,
               pkgs          = c("sfa", "Formula", "truncnorm"),
               inefdec,
               rand.gtre     = NULL,
               rand.psoptim  = NULL,
               maxit.bobyqa  = NULL,
               maxit.optim   = NULL)
}
\arguments{
  \item{psfm_object}{A fitted model object of class \code{"sfareg"} returned by
    \code{\link[sfa]{psfm}}, with \code{model_name \%in\% c("GTRE_Z", "TRE_Z",
    "GTRE", "GTRE_FML", "TRE", "TFE", "TFE_WMLE", "FD")}. Note that
    \code{psfm(model_name = "GTRE")} returns \code{model_name = "GTRE_FML"}
    under its default \code{estimator = "fiml"}, which is why that value is
    supported here rather than only \code{"GTRE"}. Must contain \code{$out},
    \code{$data}, \code{$formula}, and \code{$model_name}; \code{$H} is
    additionally required for \code{"GTRE"}/\code{"GTRE_FML"}/\code{"GTRE_Z"}
    (the only models that return it) and \code{$r_hat_m} is additionally
    required for \code{"TFE"} and \code{"TFE_WMLE"}.}
  \item{numCores}{Integer. Number of cores for the parallel cluster created
    internally via \code{\link[parallel]{makeCluster}}.}
  \item{BOOT}{Integer. Number of bootstrap replications (e.g. 199, 399, 999).}
  \item{individual}{Character. Name of the individual/panel-ID column in
    \code{psfm_object$data} (e.g. \code{"firm.id"}).}
  \item{h_type}{One of \code{"auto"}, \code{"none"}, \code{"scalar"}, or
    \code{"parametric"}. Only meaningful for \code{model_name \%in\%
    c("GTRE_Z", "TRE_Z", "GTRE", "GTRE_FML", "TRE")} (ignored for \code{"TFE"}/\code{"TFE_WMLE"}/\code{"FD"},
    which have no random persistent-inefficiency \code{h} term); controls how
    the individual-specific, time-invariant inefficiency term \code{h} is
    simulated:
    \describe{
      \item{\code{"none"}}{The model has no \code{h} term at all (\code{TRE},
        \code{TRE_Z}).}
      \item{\code{"scalar"}}{\code{h_i ~ abs(N(0, sigma_h))}, a single scalar
        standard deviation; used automatically for bare \code{"GTRE"} (which
        has no \code{h}-covariates at all, only a single fitted
        \code{sigh}).}
      \item{\code{"parametric"}}{\code{h_i ~ abs(N(0, sigma_h_i))}, where
        \code{sigma_h_i} is the firm's mean over its rows of
        \code{sqrt(exp(data_h \%*\% h_vec))}, as in \code{"GTRE_Z"}'s
        likelihood (until 1.3.0 the firm's first row was used),
        using the third right-hand-side part of the model formula as the
        \code{h}-covariates; used automatically for \code{"GTRE_Z"}.}
      \item{\code{"auto"}}{(Default) Resolves per \code{model_name}:
        \code{"parametric"} for \code{"GTRE_Z"}, \code{"scalar"} for bare
        \code{"GTRE"} and \code{"GTRE_FML"}, \code{"none"} for
        \code{"TRE_Z"}/\code{"TRE"}.}
    }
  }
  \item{maxit.psoptim}{Integer. Passed through to \code{psfm()} as
    \code{maxit.psoptim} on each bootstrap re-estimation. Default \code{1000}.}
  \item{seed_offset}{Whole number selecting a block of seeds: replication
    \code{b} is seeded with \code{set.seed(b + seed_offset * 100000)}, so runs
    with different \code{seed_offset} never share a seed (for \code{BOOT} up to
    100000) and can be pooled as independent. Default \code{0}, which seeds
    replication \code{b} with \code{b}, as before. Through 1.2.0 the seed was
    \code{b + seed_offset}, so consecutive offsets repeated all but one
    replication of each other.}
  \item{write_back}{Logical. If \code{TRUE} (default), the returned list
    includes \code{model}, a copy of \code{psfm_object} with the bootstrap
    standard errors and t-values written into \code{$out[,2]} and
    \code{$out[,3]}, and into \code{$std.errors} and \code{$t.values}, and
    the bootstrap covariance stored as \code{$boot_vcov}, which
    \code{vcov()}, and so \code{confint()}, then return in place of the
    inverse Hessian. If \code{FALSE}, only the raw bootstrap results are
    returned.}
  \item{pkgs}{Character vector of package names to load on each cluster
    worker via \code{\link[parallel]{clusterCall}}. Default
    \code{c("sfa", "Formula", "truncnorm")}: \pkg{truncnorm} is
    only actually used when bootstrapping an \code{"FD"} fit, but is included
    in the default so a single default works for every supported model.}
  \item{inefdec}{Logical: \code{TRUE} for a production frontier, \code{FALSE}
    for cost. Sets the sign of the simulated inefficiency and is passed through
    to \code{psfm()} on each bootstrap re-estimation. \bold{Leave it out}: it is
    recovered from \code{psfm_object$call}, so it matches the fit. Supplying a
    value that differs from the fit's resamples from a frontier of the opposite
    orientation, and nothing downstream reports that. It is needed only when
    the value cannot be recovered, for example when the fit passed a variable
    that no longer exists, and then the function says so.}
  \item{rand.gtre}{Passed through to \code{psfm()} as \code{rand.gtre} on each
    bootstrap re-estimation. Default \code{NULL}.}
  \item{rand.psoptim}{Passed through to \code{psfm()} as \code{rand.psoptim} on
    each bootstrap re-estimation. Default \code{NULL}.}
  \item{maxit.bobyqa}{Integer or \code{NULL}. Passed through to \code{psfm()} as
    \code{maxit.bobyqa} on each bootstrap re-estimation. \code{NULL} (the
    default) uses \code{psfm()}'s own default, so each refit is an ordinary
    fit. Until 1.3.0 the default was 1, with \code{maxit.optim = 1}: a refit
    could not leave its starting values (the fitted estimates) when the
    particle swarm was off, so every \code{"TFE_WMLE"} bootstrap standard
    error was 0, and with the swarm on it could not leave the swarm's box
    around them, which truncated the bootstrap distribution.}
  \item{maxit.optim}{Integer or \code{NULL}. Passed through to \code{psfm()} as
    \code{maxit.optim}; \code{NULL} uses \code{psfm()}'s default, as for \code{maxit.bobyqa}.}
}
\details{
\subsection{Supported models}{
Any other \code{model_name} is refused with an error. The moment-based,
sequential and LSDV estimators (\code{"GTRE_SEQ1"}, \code{"GTRE_SEQ2"},
\code{"SSFE"}, \code{"SSRE"}, \code{"SSCRE"}, \code{"CSS"}, \code{"LS"},
\code{"KSS"}) are not maximum likelihood, so there is no fitted likelihood to
resample from in the same sense. The time-pattern models (\code{"PL80"},
\code{"PL80_MVTN"}, \code{"BC92"}, \code{"K1990"}, \code{"K1990modified"}) do
not return the \code{$U}/\code{$H} structure this function relies on.
}

\subsection{How each model is simulated}{
The supported models fall into three families, each with its own
data-generating process and \code{$out} row layout. The header comment of
\code{R/psfm_bootstrap.R} gives the full derivation, including how each was
cross-checked against that model's own likelihood in \code{psfm.R}.


\describe{
  \item{\code{"randeff"} family (\code{GTRE_Z}, \code{TRE_Z}, \code{GTRE},
    \code{TRE})}{\code{y* = X \%*\% beta_hat + v + u + r + h} (sign per
    \code{inefdec}), with \code{v ~ N(0, sigma_v^2)}, \code{u} half-normal
    (covariate-driven sigma for \code{GTRE_Z}/\code{TRE_Z}, a single
    homoskedastic scalar for bare \code{GTRE}/\code{TRE}, which have no
    \code{z} pipe at all), \code{r ~ N(0, sigma_r^2)} (one draw per
    individual, repeated over time), and \code{h} per \code{h_type}
    (\code{GTRE}/\code{GTRE_Z} only). \code{$out} row layout: \code{sigv,
    sigr, [x-block], [z-block], [h-block]} for \code{GTRE_Z}/\code{TRE_Z};
    \code{lambda, sigma, sigr, [sigh], [x-block]} for bare
    \code{GTRE}/\code{TRE} (note the different reparameterization; see
    \code{\link[sfa]{psfm}}'s own model-family sigma-link inconsistency
    note).}
  \item{\code{"tfe"} family (\code{TFE}, \code{TFE_WMLE})}{Fixed-effects model: the individual
    effects are held FIXED at \code{psfm_object$r_hat_m}'s original point
    estimates across every replication (not redrawn: redrawing them would
    contradict treating them as fixed rather than random), and only
    \code{v ~ N(0, sigma_v^2)} and \code{u ~ |N(0, sigma_u^2)|} (both derived
    from the fitted \code{lambda}/\code{sig}, or \code{gamma}/\code{sig} if
    the original fit used \code{psfm(..., gamma = TRUE)}) are redrawn.
    \code{$out} row layout: \code{lambda (or gamma), sig, [x-block]} (no
    intercept row: the within-transformation removes it).}
  \item{\code{"fd"} family (\code{FD})}{Wang and Ho (2010) first-difference
    estimator: a single time-invariant \code{u_i ~ TruncatedNormal(mean =
    mu, sd = sqrt(sig_u2), lower = 0)} draw per individual (via
    \code{\link[truncnorm]{rtruncnorm}}), scaled by a deterministic
    time-varying factor \code{h_it = exp(z_it \%*\% delta)}, plus
    \code{v_it ~ N(0, sig_v2)}. \code{$out} row layout: \code{sig_u2, sig_v2,
    mu, [x-block], [z-block]} (no intercept row in either the x- or z-block).
    A fit with \code{vhet} has a block of \code{Zv.} rows in place of
    \code{sig_v2}; the noise is then drawn with variance
    \code{exp(z_v \%*\% delta_v)} per observation and \code{vhet} is passed to
    each refit.}
}
}

\subsection{Checks before the first replication}{
\code{psfm_bootstrap} validates that \code{nrow(psfm_object$out)} matches the
expected layout for the resolved model/\code{h_type} before running any
bootstrap replications, and stops with an informative error if it does not.
For \code{GTRE}/\code{GTRE_Z} it similarly validates up front that
\code{length(psfm_object$H)} equals the number of unique individuals implied
by the \code{individual} column (\code{$H} is one value per individual, not
one per observation); \code{TRE}/\code{TRE_Z}/\code{TFE}/\code{TFE_WMLE}/\code{FD} do not
return \code{$H} at all, so \code{boot_eff_h} is simply \code{NULL} for those
five models (not an error).
}

\subsection{Refitting, and replications that fail}{
The model is re-estimated on each simulated dataset via \code{sfa::psfm()},
executed in parallel across replications using
\code{\link[parallel]{parLapply}} (or \code{\link[pbapply]{pblapply}} for a
live progress bar, when the \pkg{pbapply} package is installed). Whether the
\code{psoptim} (particle-swarm) optimizer stage is used on each refit is
model-dependent: it is enabled for the \code{"randeff"} family (matching this
function's original behavior, tested clean), but disabled for \code{"TFE"} and \code{"TFE_WMLE"}: testing found \code{psoptim}'s wide exploration made \code{TFE}
repeatedly collapse onto a degenerate variance-boundary solution (reproduced
even refitting the SAME real data across different \code{psoptim} seeds), a
problem that disappeared entirely once that stage was skipped (matching
\code{psfm()}'s own default of \code{PSopt = FALSE}). As a defense-in-depth
safety net across every family, any replication whose refit still lands on a
degenerate variance-boundary mode (a scale parameter pinned near zero, below
\eqn{10^{-3}} of the model's total scale: the same well-understood boundary-mode phenomenon
documented for \code{ttsfm()}'s \code{TTNE}/\code{TTHN} models) is treated
as a per-replication FAILURE rather than silently corrupting the bootstrap
standard error with a meaningless draw. Where \code{$out} reports
\code{(lambda, sigma)} (\code{"GTRE"}, \code{"TRE"}, \code{"TFE"},
\code{"TFE_WMLE"}), \eqn{\sigma_u} and \eqn{\sigma_v} are each tested against
\eqn{\sigma}, since the total stays away from zero when one of them collapses;
the test is the same whether the fit reports \eqn{\lambda} or, with
\code{gamma = TRUE}, \eqn{\gamma}. For \code{"GTRE_FML"} \code{sigv}, \code{sigu}
and \code{sigh} are each tested against \eqn{\sqrt{\sigma_u^2 + \sigma_v^2}}, for
\code{"FD"} \eqn{\sigma_u} and \eqn{\sigma_v} against their total, and for
\code{"TRE_Z"} and \code{"GTRE_Z"}, whose \eqn{\sigma_u} varies with \eqn{z},
\code{sigv} against the standard deviation of the response. (Until 1.3.0 the
test was an absolute floor of \eqn{10^{-6}}, which depended on the units of the
response and on the parameterization, and for \code{"GTRE_FML"} checked
\code{sigv} only.) For
\code{"TFE"}, \eqn{\lambda} at \code{tfe_lambda_max} is that boundary
(\eqn{\sigma_v \to 0}, where Greene's likelihood always has its supremum), and
counts as a failure too. When most replications fail, as \code{"TFE"} does on
short panels, the bootstrap has little to say, and the closing warning shows
how many failed.

Each refit uses the fit's own settings, read from its call: its estimator (a
\code{"GTRE"} fit from \code{estimator = "sml"} is refitted by simulated ML,
not by \code{psfm()}'s default \code{"fiml"}; until 1.3.0 it was refitted by
\code{"fiml"} and the results were read in the wrong parameter order),
\code{halton_num}, the simulation settings, \code{gamma},
\code{tfe_lambda_max} and \code{Method}.

Re-estimation failures (optimizer errors, or the degenerate-mode check just
described) are caught per replication, recorded with their message, and set
to \code{NA} in the output matrices rather than stopping the bootstrap; a
single \code{\link{warning}} at the end lists every failed replication index
together with its message. Bootstrap standard errors are computed with
\code{na.rm = TRUE}, so they remain well-defined even when some replications
failed.
}

\subsection{Requirements}{
Requires the \pkg{parallel} and \pkg{Formula} packages (and \pkg{truncnorm}
when bootstrapping an \code{"FD"} fit), and requires \pkg{sfa} (and any other
packages named in \code{pkgs}) to be installed and loadable on each cluster
worker.
}
}
\value{
A list with components:
  \item{boot_par}{A \code{BOOT} x (\code{nrow(psfm_object$out)} + 2) matrix of
    bootstrapped parameter draws, with the final two columns \code{"loglik"}
    (the refit's log-likelihood, as \code{logLik()} reports it; until 1.3.0 this
    column held the negative log-likelihood) and \code{"hours"}. Rows corresponding to failed replications are
    \code{NA}.}
  \item{boot_eff}{A \code{BOOT} x \code{nrow(psfm_object$data)} matrix of
    bootstrapped per-observation efficiency-score draws (\code{$U} for the
    \code{"randeff"} family, \code{$exp_u_hat} for \code{"TFE"}/\code{"TFE_WMLE"}/\code{"FD"}: the field is named differently across these models in \code{psfm.R},
    but always collected into this same \code{boot_eff} matrix here). Rows
    corresponding to failed replications are \code{NA}.}
  \item{boot_eff_h}{Only non-\code{NULL} for \code{model_name \%in\%
    c("GTRE", "GTRE_FML", "GTRE_Z")} (the only models that return \code{$H} at all);
    \code{NULL} otherwise. A \code{BOOT} x \code{length(psfm_object$H)}
    matrix of bootstrapped time-invariant, individual-specific
    inefficiency-score (\code{$H}) draws: one column per unique individual
    (not one column per observation; \code{$H} does not vary over time
    within an individual). Columns are named by the individual ID values.
    Rows corresponding to failed replications are \code{NA}.}
  \item{se}{Named numeric vector of bootstrap standard errors for every
    parameter in \code{psfm_object$out}.}
  \item{tval}{Named numeric vector of bootstrap t-values
    (\code{estimate / boot SE}) for every parameter in \code{psfm_object$out}.}
  \item{vcov}{The covariance matrix of the parameter draws over the
    replications that succeeded.}
  \item{failures}{Integer vector of replication indices \code{b} for which
    re-estimation failed, or \code{NULL} if none failed.}
  \item{model}{Only present when \code{write_back = TRUE}. A copy of
    \code{psfm_object} with \code{$out[,2]} and \code{$out[,3]} replaced by
    the bootstrap standard errors and t-values, \code{$std.errors} and
    \code{$t.values} to match, and \code{$boot_vcov}, which \code{vcov()}
    returns.}
}
\author{David H. Bernstein and Christopher F. Parmeter}
\seealso{
\code{\link[sfa]{psfm}}, \code{\link[parallel]{parLapply}},
\code{\link[pbapply]{pblapply}}, \code{\link[Formula]{Formula}}
}
\examples{
\dontrun{
## Not run: a meaningful bootstrap needs BOOT in the hundreds, each
## replication refitting the model on a PSOCK cluster, so this takes
## minutes rather than seconds.

data_trial <- data_gen_p(t = 5, N = 50, rand = 100,
                         sig_u = 1,   sig_v = 0.3,
                         sig_r = 0.2, sig_h = 0.4,
                         cons  = 0.5, beta1 = 0.5, beta2 = 0.5)

GTRE_ZZ <- psfm(y_gtre_zz ~ x1 + x2 | z_gtre | zp_gtre,
                model_name = "GTRE_Z",
                data       = data_trial,
                individual = "name")

boot_results <- psfm_bootstrap(
  psfm_object = GTRE_ZZ,
  numCores    = 2,
  BOOT        = 199,
  individual  = "name",
  h_type      = "auto"
)
## inefdec is left out on purpose: it is recovered from the fit, which used
## psfm()'s default inefdec = TRUE because y_gtre_zz is a production frontier.

## Bootstrap standard errors / t-values for every model parameter
boot_results$se
boot_results$tval

## Bootstrap draws of time-varying (U) and time-invariant (H)
## efficiency/inefficiency scores, one row per replication
boot_results$boot_eff
boot_results$boot_eff_h

## Fitted object with bootstrap SEs/t-values written into $out
boot_results$model$out
}
}

\keyword{models}
\keyword{htest}
