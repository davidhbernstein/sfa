## Chen and Wang (2012), Econometric Reviews 31(6):625-653.

## Theoretical moments, E[cos(tau eps_c)] and E[sin(tau eps_c)] of the centred
## composed
## error (Chen and Wang eqs 35, 39), over the composed CDF's own u-quadrature.
.cw_theory <- function(model_name, par, taus, kmax = 3L, n_nodes = 256L) {
  sp <- .composed_u_spec(model_name, par)
  if (!identical(sp$noise$type, "normal") || !is.null(sp$mix_df)) {
    stop("cw_test(): the sine/cosine restriction uses E[sin(tau v)] = 0, ",
      "which needs symmetric noise with a closed-form characteristic ",
      "function. model_name = ", dQuote(model_name), " has Student-t noise.",
      call. = FALSE
    )
  }
  sv <- sp$noise$sigma_v
  nd <- .composed_u_nodes(sp, n_nodes)
  u <- nd$u
  w <- nd$w

  ## E[u^k], k = 0..kmax
  mu <- vapply(0:kmax, function(k) sum(w * u^k), numeric(1))
  mu1 <- mu[2]
  ## Central moments of u, then of eps_c = v - (u - mu1).
  uc <- vapply(0:kmax, function(s) {
    sum(vapply(
      0:s, function(l) (-1)^l * choose(s, l) * mu[s - l + 1] * mu1^l,
      numeric(1)
    ))
  }, numeric(1))
  ## E[v^m] for v ~ N(0, sv^2): 0 for odd m, sv^m (m-1)!! for even m.
  nv <- function(m) {
    if (m == 0L) {
      return(1)
    }
    if (m %% 2L == 1L) {
      return(0)
    }
    sv^m * prod(seq.int(1L, m - 1L, by = 2L))
  }
  eps_m <- vapply(2:kmax, function(k) {
    sum(vapply(
      0:k, function(s) (-1)^s * choose(k, s) * nv(k - s) * uc[s + 1],
      numeric(1)
    ))
  }, numeric(1))

  Ecv <- exp(-sv^2 * taus^2 / 2) ## E[cos(tau v)]
  Ecu <- vapply(taus, function(t) sum(w * cos(t * u)), numeric(1))
  Esu <- vapply(taus, function(t) sum(w * sin(t * u)), numeric(1))
  hc <- Ecu * cos(taus * mu1) + Esu * sin(taus * mu1)
  hs <- Ecu * sin(taus * mu1) - Esu * cos(taus * mu1)

  list(
    mu1 = mu1, moments = eps_m, Ecos = Ecv * hc, Esin = Ecv * hs,
    sigma_v = sv
  )
}

## The two shape parameters, in the order (sigma_v, second), for the models
## this is implemented for. Everything else about the model comes from the
## registry, so this is only the naming.
.cw_par_names <- function(model_name) {
  switch(model_name,
    "NHN" = c("lambda", "sigma"),
    "NE" = ,
    "NR" = ,
    "NGE" = c("sigv", "sigu"),
    ## Refused: a symmetric u leaves the moments uninformative (A93).
    "NU" = stop("cw_test(): not available for model_name = \"NU\". A uniform ",
      "inefficiency is symmetric, so the third central moment of the composed ",
      "error is zero for every theta, and Chen and Wang's estimator (which ",
      "matches the second and third moments) cannot identify the model. The ",
      "test would never reject.",
      call. = FALSE
    ),
    stop("cw_test(): implemented for the two-parameter normal-noise models ",
      "NHN, NE, NR and NGE. Got model_name = ", dQuote(model_name), ".",
      call. = FALSE
    )
  )
}

## Build a named par vector of the model's own shape parameters from the
## working vector (sigma_v, second_scale), so .composed_u_spec() can read it.
.cw_build_par <- function(model_name, th) {
  sv <- th[1]
  s2 <- th[2]
  switch(model_name,
    "NHN" = c(lambda = s2 / sv, sigma = sqrt(sv^2 + s2^2)),
    "NU" = c(sigv = sv, theta = s2),
    c(sigv = sv, sigu = s2)
  )
}

## Solve (1/n) sum psi_1 = 0.
.cw_estimate <- function(m_hat, model_name, start, n_nodes = 256L) {
  obj <- function(l) {
    th <- exp(l)
    tt <- tryCatch(.cw_theory(model_name, .cw_build_par(model_name, th),
      taus = 1, kmax = length(m_hat) + 1L, n_nodes = n_nodes
    ), error = function(e) NULL)
    if (is.null(tt)) {
      return(1e10)
    }
    d <- (tt$moments - m_hat) / pmax(abs(m_hat), 1e-8)
    sum(d^2)
  }
  op <- stats::optim(log(pmax(start, 1e-6)), obj,
    method = "Nelder-Mead",
    control = list(reltol = 1e-12, maxit = 2000)
  )
  list(theta = exp(op$par), value = op$value, convergence = op$convergence)
}

## Chen and Wang (2012) centered-residuals moment estimator and test.
cw_test <- function(x, model_name = NULL, tau = 1,
                    type = c("cosine", "sine"), data = NULL, n_nodes = 256L) {
  type <- match.arg(type)
  if (inherits(x, "sfareg")) {
    ## The moments below are those of one homoskedastic composed error; a fit
    ## with determinants has a different distribution for every observation,
    ## and testing the pooled residuals against one of them rejects the very
    ## model that was fitted.
    if (!is.null(x$het) || !is.null(x$z_spec) || !is.null(x$v_spec) ||
      !is.null(x$mu_spec) || !is.null(x$s_spec)) {
      stop("cw_test(): implemented for homoskedastic fits only. This fit ",
        "models its variances or the mean of u with determinants (uhet, vhet, ",
        "muhet or scaling), so its residuals do not share one distribution.",
        call. = FALSE
      )
    }
    if (is.null(model_name)) model_name <- x$model_name
    e <- .sfa_eps_hat(x, data, parent.frame())
    ## .sfa_eps_hat() returns y - x'b; the moments below are for v - u.
    if (!.sfa_inefdec(x)) e <- -e
  } else {
    if (!is.numeric(x)) {
      stop("`x` must be an \"sfareg\" fit or a numeric residual vector.",
        call. = FALSE
      )
    }
    if (is.null(model_name)) {
      stop("cw_test(): `model_name` is required when `x` is a residual vector.",
        call. = FALSE
      )
    }
    e <- as.numeric(x)
  }
  .cw_par_names(model_name) ## validates the model early
  if (!length(tau) || !all(is.finite(tau)) || any(tau <= 0)) {
    stop("cw_test(): `tau` must be positive and finite.", call. = FALSE)
  }
  ec <- e - mean(e) ## the centred residual: this is the whole point
  n <- length(ec)
  q <- length(tau)

  m_hat <- c(mean(ec^2), mean(ec^3))
  ## m3 >= 0 is the wrong skew for a production frontier (Olson, Schmidt and
  ## Waldman
  ## 1980): the moment equations then have no admissible solution.
  if (!is.finite(m_hat[2]) || m_hat[2] >= 0) {
    stop("cw_test(): the third central moment of the residuals is ",
      format(m_hat[2], digits = 3), " >= 0, so the residuals are skewed the ",
      "wrong way for a production frontier and the moment equations have no ",
      "admissible solution. See skewness_test() for whether the sign is wrong ",
      "by more than sampling noise.",
      call. = FALSE
    )
  }
  ## Start from the closed-form moment inversion, which for NHN and NE is
  ## exactly Chen and Wang's (32).
  k3 <- switch(model_name,
    "NHN" = (1 - 4 / pi) * sqrt(2 / pi),
    "NE" = -2,
    NA_real_
  )
  s_start <- if (is.finite(k3) && m_hat[2] < 0) {
    su <- (m_hat[2] / k3)^(1 / 3)
    c(sqrt(max(m_hat[1] - su^2 * (1 - 2 / pi) * (model_name == "NHN") -
      su^2 * (model_name == "NE"), 1e-4)), su)
  } else {
    c(stats::sd(ec) / sqrt(2), stats::sd(ec) / sqrt(2))
  }
  fitm <- .cw_estimate(m_hat, model_name, s_start, n_nodes)
  ## Unmatched moments: the model cannot produce these residuals (A94).
  if (!is.finite(fitm$value) || fitm$value > 1e-6) {
    stop("cw_test(): model_name = ", dQuote(model_name), " cannot reproduce ",
      "the residuals' second and third moments (skewness ",
      format(m_hat[2] / m_hat[1]^1.5, digits = 3), "), so the moment ",
      "equations have no admissible solution and the test is undefined. That ",
      "is itself evidence against this inefficiency distribution; a heavier-",
      "tailed one (for example \"NE\" or \"NGE\") may fit.",
      call. = FALSE
    )
  }
  th <- fitm$theta
  par <- .cw_build_par(model_name, th)

  th_fun <- function(t) {
    .cw_theory(model_name, .cw_build_par(model_name, t),
      taus = tau, kmax = 3L, n_nodes = n_nodes
    )
  }
  TT <- th_fun(th)

  ## psi_1 and psi_2 at the estimate.
  psi1 <- cbind(ec^2 - TT$moments[1], ec^3 - TT$moments[2])
  Mth <- if (type == "cosine") TT$Ecos else TT$Esin
  psi2 <- outer(ec, tau, function(
    a,
    b) {
    if (type == "cosine") cos(a * b) else sin(a * b)
  })
  psi2 <- sweep(psi2, 2, Mth, "-")
  Mbar <- colMeans(psi2)

  ## The centering correction: xi = psi - E[d psi / d eps_c] * eps_c.
  ## For psi_1 that is (0, 3*mu2); for the cosine it is -tau*E[sin(tau eps_c)],
  ## for the sine +tau*E[cos(tau eps_c)]. Dropping it oversizes the test.
  xi1 <- psi1
  xi1[, 2] <- xi1[, 2] - 3 * TT$moments[1] * ec
  dpsi2 <- if (type == "cosine") -tau * TT$Esin else tau * TT$Ecos
  xi2 <- psi2 - outer(ec, dpsi2, "*")

  ## K_j = E[d psi_j / d theta']; the sign is carried by differentiating the
  ## theoretical term, which enters psi with a minus.
  ## In log theta, so no finite-difference step can make a scale negative (A94).
  lth <- log(th)
  K1 <- -sweep(
    numDeriv::jacobian(function(l) th_fun(exp(l))$moments, lth), 2,
    th, "/"
  )
  K2 <- -sweep(numDeriv::jacobian(function(l) {
    z <- th_fun(exp(l))
    if (type == "cosine") z$Ecos else z$Esin
  }, lth), 2, th, "/")
  if (q == 1L) K2 <- matrix(K2, nrow = 1L)

  A <- tryCatch(K2 %*% solve(K1), error = function(err) NULL)
  if (is.null(A)) {
    stop("cw_test(): the moment Jacobian K1 is singular at the estimate.",
      call. = FALSE
    )
  }
  Z <- xi2 - xi1 %*% t(A)
  Om <- crossprod(Z) / n
  Oi <- tryCatch(solve(Om), error = function(err) NULL)
  if (is.null(Oi)) {
    stop("cw_test(): the covariance matrix is singular; try fewer or better ",
      "separated `tau` values.",
      call. = FALSE
    )
  }
  D <- as.numeric(n * t(Mbar) %*% Oi %*% Mbar)

  sigmas <- c(sigma_v = unname(th[1]), sigma_u = unname(th[2]))
  out <- list(
    statistic = D, df = q, p.value = stats::pchisq(D,
      df = q,
      lower.tail = FALSE
    ),
    type = type, tau = tau, model_name = model_name,
    estimate = sigmas, moment_fit = fitm, nobs = n, Mbar = Mbar
  )
  class(out) <- "cw_test"
  out
}

#' @export
print.cw_test <- function(x, ...) {
  cat("Chen and Wang (2012) ", x$type, " test\n", sep = "")
  cat("  H0: composed error is ", x$model_name, "\n", sep = "")
  cat("  tau = ", paste(format(x$tau), collapse = ", "),
    "   n = ", x$nobs, "\n",
    sep = ""
  )
  cat("  moment estimates: sigma_v = ", format(x$estimate[["sigma_v"]],
    digits = 4
  ),
  ", sigma_u = ", format(x$estimate[["sigma_u"]], digits = 4), "\n",
  sep = ""
  )
  cat("  D = ", format(x$statistic, digits = 5), " on ", x$df,
    " df,  p = ", format.pval(x$p.value, digits = 4), "\n",
    sep = ""
  )
  invisible(x)
}
