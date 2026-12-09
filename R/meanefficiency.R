## meanefficiency(): the model-implied mean efficiency, and mean efficiency
## among the most efficient p of the distribution. Gap G6.
## See notes/code_history/meanefficiency.md.
##
## This is a DIFFERENT quantity from the average of the per-observation
## conditional predictions that print()/summary() report. That average is a
## property of this sample; E[exp(-U)] is a property of the fitted model, which
## is what a reader comparing two studies wants.
##
## Every closed form below is checked against numerical integration of the same
## density in test-meanefficiency.R. That is the point of keeping the numeric
## engine even where a closed form exists: the two must agree, and a wrong
## algebraic simplification cannot survive the comparison.

## Distribution of u implied by a fit, as (density, quantile, closed form).
## Parameterizations are the ones the package REPORTS, which are not always the
## ones the generator uses -- `NHN` and `NTN` report lambda/sigma, so sigma_u
## has to be reconstructed as lambda*sigma/sqrt(1+lambda^2).
.u_spec <- function(object) {
  p <- object$out[, "par"]
  nm <- names(p)
  g <- function(k) if (k %in% nm) unname(p[[k]]) else NA_real_

  su_from_lamsig <- function() {
    lam <- g("lambda"); sg <- g("sigma")
    if (!is.finite(lam) || !is.finite(sg)) return(NA_real_)
    lam * sg / sqrt(1 + lam^2)
  }

  m <- object$model_name
  switch(m,
    NHN = , NHN_Z = {
      su <- if ("sigu" %in% nm) g("sigu") else su_from_lamsig()
      list(dist = "half-normal", par = c(sigma_u = su),
           pdf = function(u) 2 * stats::dnorm(u, 0, su),
           qf  = function(pr) stats::qnorm((1 + pr) / 2, 0, su),
           closed = function() exp(log(2) + su^2 / 2 + stats::pnorm(-su, log.p = TRUE)))
    },
    NE = , NE_Z = {
      su <- g("sigu")
      list(dist = "exponential", par = c(sigma_u = su),
           pdf = function(u) stats::dexp(u, rate = 1 / su),
           qf  = function(pr) stats::qexp(pr, rate = 1 / su),
           closed = function() 1 / (1 + su))
    },
    NTN = {
      su <- if ("sigu" %in% nm) g("sigu") else su_from_lamsig()
      mu <- g("mu")
      Z <- stats::pnorm(mu / su)
      list(dist = "truncated normal", par = c(sigma_u = su, mu = mu),
           pdf = function(u) stats::dnorm(u, mu, su) / Z,
           qf  = function(pr) stats::qnorm((1 - Z) + pr * Z, mu, su),
           closed = function() {
             exp(-mu + su^2 / 2 + stats::pnorm(mu / su - su, log.p = TRUE) -
               stats::pnorm(mu / su, log.p = TRUE))
           })
    },
    NR = {
      su <- g("sigu")
      list(dist = "Rayleigh", par = c(sigma_u = su),
           pdf = function(u) (u / su^2) * exp(-u^2 / (2 * su^2)),
           qf  = function(pr) su * sqrt(-2 * log(1 - pr)),
           ## 1 - su * Phi(-su) / phi(su), taken in logs through .log_nr_g().
           closed = function() exp(.log_nr_g(su) - stats::dnorm(su, log = TRUE)))
    },
    NG = {
      sh <- g("mu"); sc <- g("sigu")   # sfm reports mu as SHAPE, sigu as SCALE
      list(dist = "gamma", par = c(shape = sh, scale = sc),
           pdf = function(u) stats::dgamma(u, shape = sh, scale = sc),
           qf  = function(pr) stats::qgamma(pr, shape = sh, scale = sc),
           closed = function() (1 + sc)^(-sh))
    },
    NU = {
      th <- g("theta")
      list(dist = "uniform", par = c(theta = th),
           pdf = function(u) ifelse(u >= 0 & u <= th, 1 / th, 0),
           qf  = function(pr) pr * th,
           closed = function() (1 - exp(-th)) / th)
    },
    NGE = {
      su <- g("sigu")
      list(dist = "generalized exponential", par = c(sigma_u = su),
           pdf = function(u) (2 / su) * (1 - exp(-u / su)) * exp(-u / su),
           qf  = function(pr) -su * log(1 - sqrt(pr)),
           ## F(u) = (1 - e^{-u/s})^2, so the density is a DIFFERENCE of two
           ## exponentials and the transform is 2/((s+1)(s+2)).
           closed = function() 2 / ((su + 1) * (su + 2)))
    },
    NLN = {
      sd <- g("sigu"); ml <- g("mu")
      list(dist = "lognormal", par = c(meanlog = ml, sdlog = sd),
           pdf = function(u) stats::dlnorm(u, meanlog = ml, sdlog = sd),
           qf  = function(pr) stats::qlnorm(pr, meanlog = ml, sdlog = sd),
           closed = NULL)   # no closed form
    },
    NW = {
      sc <- g("sigu"); k <- g("k")
      list(dist = "Weibull", par = c(shape = k, scale = sc),
           pdf = function(u) stats::dweibull(u, shape = k, scale = sc),
           qf  = function(pr) stats::qweibull(pr, shape = k, scale = sc),
           closed = NULL)   # no closed form
    },
    ## GB2 (Makiela and Mazur 2022). The density and the quantile are both
    ## available in closed form, so this is the same two lines as the rest --
    ## and the quantile is the one that matters, since every quantity here is
    ## an integral over p.
    NGB2 = {
      su <- g("sigu"); nu <- g("nu"); ps <- g("psi"); ta <- g("tau")
      list(dist = "GB2", par = c(sigma = su, nu = nu, psi = ps, tau = ta),
           pdf = function(u) exp(.gb2_ld(u, su, nu, ps, ta)),
           qf  = function(pr) .gb2_q(pr, su, nu, ps, ta),
           closed = NULL)   # no closed form for E[exp(-u)]
    },
    NNAK = {
      mm <- g("mu"); om <- g("sigu")^2
      ## u = sqrt(G) with G ~ Gamma(m, scale = Omega/m), so f(u) = 2u * g(u^2).
      list(dist = "Nakagami", par = c(m = mm, Omega = om),
           pdf = function(u) 2 * u * stats::dgamma(u^2, shape = mm, scale = om / mm),
           qf  = function(pr) sqrt(stats::qgamma(pr, shape = mm, scale = om / mm)),
           closed = NULL)   # parabolic cylinder function; integrated instead
    },
    NULL
  )
}

meanefficiency <- function(object,
                           p = c(0.01, 0.05, 0.10, 0.25, 0.50, 0.75, 0.90, 0.95, 0.99),
                           use_closed_form = TRUE) {
  if (!inherits(object, "sfareg")) {
    stop("`object` must be an \"sfareg\" fit.", call. = FALSE)
  }
  if (!is.numeric(p) || any(!is.finite(p)) || any(p <= 0) || any(p > 1)) {
    stop("`p` must be numbers in (0, 1].", call. = FALSE)
  }
  ## Covariate-dependent u (the _Z models, uhet/muhet/scaling): the sample's u
  ## is a mixture over observations, so average the per-observation closed forms.
  obs <- .u_obs_spec(object)
  if (!is.null(obs)) return(.meaneff_mixture(object, obs, p))
  spec <- .u_spec(object)
  if (is.null(spec)) {
    stop("meanefficiency(): no distribution of u is implemented for ",
      "model_name \"",
      if (is.null(object$model_name)) "unknown" else object$model_name,
      "\". Supported: NHN, NHN_Z, NE, NE_Z, NTN, NR, NG, NU, NGE, NLN, NW, NGB2, NNAK.",
      call. = FALSE
    )
  }
  if (any(!is.finite(spec$par))) {
    stop("meanefficiency(): the fitted parameters of the ", spec$dist,
      " distribution are not all finite, so its mean efficiency is undefined.",
      call. = FALSE
    )
  }

  integrand <- function(u) exp(-u) * spec$pdf(u)
  sum_pieces <- function(br, tail = FALSE) {
    br <- sort(br[is.finite(br) & br >= 0])
    if (tail) br <- c(br, Inf)
    sum(vapply(seq_len(length(br) - 1L), function(i) {
      stats::integrate(integrand, br[i], br[i + 1L], rel.tol = 1e-10,
        stop.on.error = FALSE
      )$value
    }, numeric(1)))
  }
  num_mean <- function() {
    ## Split at quantiles of u: over (0, Inf) in one piece the quadrature can
    ## step over a density concentrated on a short interval.
    sum_pieces(unique(c(0, spec$qf(c(1e-8, 1e-4, 0.01, 0.25, 0.5, 0.75, 0.99,
      1 - 1e-4, 1 - 1e-8)))), tail = TRUE)
  }

  closed_ok <- isTRUE(use_closed_form) && !is.null(spec$closed)
  te <- if (closed_ok) spec$closed() else num_mean()
  method <- if (closed_ok) "closed form" else "numerical integration"

  ## Supra-percentile: mean efficiency among the most efficient p of the
  ## distribution -- that is, conditioning on the SMALLEST p of u, since
  ## efficiency is decreasing in u. Always integrated: only the unconditional
  ## mean has a closed form worth having.
  supra <- vapply(p, function(pr) {
    if (pr >= 1) return(te)
    hi <- spec$qf(pr)
    if (!is.finite(hi) || hi <= 0) return(NA_real_)
    v <- sum_pieces(unique(c(0, spec$qf(pr * c(1e-6, 1e-3, 0.1, 0.5, 0.9)), hi)))
    v / pr
  }, numeric(1))

  list(
    model = object$model_name,
    distribution = spec$dist,
    parameters = spec$par,
    mean_efficiency = te,
    method = method,
    supra = data.frame(p = p, mean_efficiency = supra)
  )
}

## Per-observation parameters of u for a fit whose u depends on covariates,
## read from the blocks the fitter attaches (z_spec, mu_spec, s_spec), in the
## same arithmetic as het.R's .parts(). NULL for a homoskedastic fit.
.u_obs_spec <- function(object) {
  zs <- object$z_spec
  m <- object$model_name
  if (is.null(zs) || !(m %in% c("NHN", "NHN_Z", "NE", "NE_Z", "NTN"))) return(NULL)
  fam <- if (is.null(zs$family)) {
    if (m %in% c("NE", "NE_Z")) "exponential" else "halfnormal"
  } else zs$family
  cl <- .SFA_CONSTANTS$EXP_CLIP_UPPER
  eta <- function(b) pmin(pmax(as.numeric(as.matrix(b$Z) %*% b$delta), -cl), cl)
  su <- if (identical(zs$link, "var")) sqrt(exp(eta(zs))) else exp(eta(zs))
  h <- if (is.null(object$s_spec)) 1 else exp(eta(object$s_spec))
  mu <- if (is.null(object$mu_spec)) 0 else as.numeric(as.matrix(object$mu_spec$Z) %*% object$mu_spec$delta)
  n <- length(su)
  list(family = fam, su = su * h, mu = rep_len(mu * h, n))
}

## Mean efficiency, and supra-percentile means, of the sample mixture of
## per-observation distributions of u. Closed forms throughout:
##   truncated normal (half-normal at mu = 0), a = q - mu + s^2:
##     int_0^q e^{-u} f(u) du = e^{-mu + s^2/2} [Phi(a/s) - Phi((s^2 - mu)/s)] / Phi(mu/s)
##   exponential: (1 - e^{-q(1 + s)/s}) / (1 + s).
.meaneff_mixture <- function(object, obs, p) {
  s <- obs$su; mu <- obs$mu
  if (!all(is.finite(s)) || any(s <= 0) || !all(is.finite(mu))) {
    stop("meanefficiency(): the fitted per-observation parameters of u are not ",
      "all finite and positive, so its mean efficiency is undefined.", call. = FALSE)
  }
  expo <- identical(obs$family, "exponential")
  ## log Phi(b) - log Phi(a) for upper-tail arguments, as log(-expm1(.)).
  lgap <- function(la, lb) log(-expm1(pmin(la - lb, 0)))
  part <- function(q) {
    if (expo) return(if (is.infinite(q)) 1 / (1 + s) else -expm1(-q * (1 + s) / s) / (1 + s))
    lb <- stats::pnorm((mu - s^2) / s, log.p = TRUE)
    la <- if (is.infinite(q)) -Inf else stats::pnorm(-(q - mu + s^2) / s, log.p = TRUE)
    exp(-mu + s^2 / 2 + lb + lgap(la, lb) - stats::pnorm(mu / s, log.p = TRUE))
  }
  cdf <- function(q) {
    if (expo) return(mean(-expm1(-q / s)))
    mean(-expm1(stats::pnorm(-(q - mu) / s, log.p = TRUE) - stats::pnorm(mu / s, log.p = TRUE)))
  }
  te <- mean(part(Inf))
  supra <- vapply(p, function(pr) {
    if (pr >= 1) return(te)
    hi <- 1
    while (cdf(hi) < pr && hi < 1e8) hi <- hi * 2
    q <- stats::uniroot(function(x) cdf(x) - pr, c(0, hi), tol = 1e-12)$root
    mean(part(q)) / pr
  }, numeric(1))
  par <- c(sigma_u_mean = mean(s), sigma_u_min = min(s), sigma_u_max = max(s))
  if (any(mu != 0)) par <- c(par, mu_mean = mean(mu))
  list(
    model = object$model_name,
    distribution = paste0(if (expo) "exponential" else if (any(mu != 0)) "truncated normal" else "half-normal",
      ", observation-specific parameters (sample mixture of ", length(s), ")"),
    parameters = par,
    mean_efficiency = te,
    method = "closed form, averaged over observations",
    supra = data.frame(p = p, mean_efficiency = supra)
  )
}
