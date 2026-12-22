## Kumbhakar, Tsionas and Sipilainen (2009), J Prod Anal 31:151-161: technology
## choice
## and technical efficiency estimated jointly, the choice depending on u itself
## (delta).
## See notes/code_history/selsfm_kts.md.

## Half-normal-weighted integral over u >= 0, mapped to [0,1] by the half-
## normal's own CDF.
.kts_nodes <- function(n_nodes) {
  gl <- .gauss_legendre_01(as.integer(n_nodes))
  list(z = stats::qnorm((1 + gl$nodes) / 2), w = gl$weights)
}

## The joint density of (y_i, I_i), the paper's equation (14): a phi_i-weighted
## mixture
## of the two regimes' inner integrals J(sigma_u1) and J(sigma_u0).
.kts_loglik <- function(theta, y, X0, X1, Z, I, nd, S = 1) {
  k <- ncol(X0)
  m <- ncol(Z)
  b0 <- theta[1:k]
  b1 <- theta[(k + 1):(2 * k)]
  sv0 <- exp(theta[2 * k + 1])
  sv1 <- exp(theta[2 * k + 2])
  su0 <- exp(theta[2 * k + 3])
  su1 <- exp(theta[2 * k + 4])
  gam <- theta[(2 * k + 5):(2 * k + 4 + m)]
  del <- theta[2 * k + 5 + m]

  a <- as.numeric(Z %*% gam) # n
  ## u values on the quadrature grid, one column per node, per regime scale.
  u0 <- outer(rep(1, length(y)), su0 * nd$z) # n x q
  u1 <- outer(rep(1, length(y)), su1 * nd$z)

  ## log Phi(a + delta u) and its complement, at both sets of nodes.
  lF <- function(uu) {
    arg <- pmin(
      pmax(a + del * uu, .SFA_CONSTANTS$CLIP_Z1_LOWER),
      .SFA_CONSTANTS$CLIP_Z1_UPPER
    )
    list(
      hi = stats::pnorm(arg, log.p = TRUE),
      lo = stats::pnorm(arg, log.p = TRUE, lower.tail = FALSE)
    )
  }
  F0 <- lF(u0)
  F1 <- lF(u1)

  ## A(sigma^2): the choice probability marginalised over inefficiency.
  A0 <- as.numeric(exp(F0$hi) %*% nd$w)
  A1 <- as.numeric(exp(F1$hi) %*% nd$w)
  den <- 1 + A0 - A1
  den[abs(den) < .SFA_CONSTANTS$MIN_POSITIVE] <- .SFA_CONSTANTS$MIN_POSITIVE
  phi <- pmin(pmax(A0 / den, 0), 1)

  ## The frontier residual uses the regime's OWN coefficients and scale.
  mu <- ifelse(I == 1, as.numeric(X1 %*% b1), as.numeric(X0 %*% b0))
  sv <- ifelse(I == 1, sv1, sv0)
  ## NOT ifelse(): it returns the shape of its test, collapsing these n x q
  ## matrices to
  ## their first column and removing the u-dependence of the choice probability.
  sel_rows <- function(FF) {
    m <- FF$hi
    if (any(I != 1)) m[I != 1, ] <- FF$lo[I != 1, , drop = FALSE]
    m
  }
  Jof <- function(uu, FF) {
    e <- (y - (mu - S * uu)) / sv
    lg <- -0.5 * e^2 - log(sv) - .SFA_CONSTANTS$LOG_SQRT_2PI + sel_rows(FF)
    .log_row_sum_exp(sweep(lg, 2L, log(nd$w), "+"))
  }
  J0 <- Jof(u0, F0)
  J1 <- Jof(u1, F1)

  ## In logs: a floor on the density itself capped the penalty for a poor fit.
  .log_add2(log(phi) + J1, log1p(-phi) + J0)
}

## E[u | y_i, I_i], by the same quadrature.
.kts_jlms <- function(theta, y, X0, X1, Z, I, nd, S = 1, g = identity) {
  k <- ncol(X0)
  m <- ncol(Z)
  b0 <- theta[1:k]
  b1 <- theta[(k + 1):(2 * k)]
  sv0 <- exp(theta[2 * k + 1])
  sv1 <- exp(theta[2 * k + 2])
  su0 <- exp(theta[2 * k + 3])
  su1 <- exp(theta[2 * k + 4])
  gam <- theta[(2 * k + 5):(2 * k + 4 + m)]
  del <- theta[2 * k + 5 + m]
  a <- as.numeric(Z %*% gam)
  mu <- ifelse(I == 1, as.numeric(X1 %*% b1), as.numeric(X0 %*% b0))
  sv <- ifelse(I == 1, sv1, sv0)
  ## The mixture weight phi_i, formed exactly as .kts_loglik() forms it. The
  ## regimes enter with weights 1 - phi_i (sigma_u0) and phi_i (sigma_u1);
  ## adding them with equal weight was A106.
  Abar <- function(su) {
    arg <- pmin(pmax(
      outer(a, su * nd$z, function(x, y) x + del * y),
      .SFA_CONSTANTS$CLIP_Z1_LOWER
    ), .SFA_CONSTANTS$CLIP_Z1_UPPER)
    as.numeric(stats::pnorm(arg) %*% nd$w)
  }
  A0 <- Abar(su0)
  A1 <- Abar(su1)
  d_a <- 1 + A0 - A1
  d_a[abs(d_a) < .SFA_CONSTANTS$MIN_POSITIVE] <- .SFA_CONSTANTS$MIN_POSITIVE
  phi <- pmin(pmax(A0 / d_a, 0), 1)
  num <- 0
  den <- 0
  for (j in seq_along(nd$z)) {
    for (reg in 1:2) {
      su <- if (reg == 1) su0 else su1
      pw <- if (reg == 1) 1 - phi else phi
      uu <- su * nd$z[j]
      arg <- pmin(
        pmax(a + del * uu, .SFA_CONSTANTS$CLIP_Z1_LOWER),
        .SFA_CONSTANTS$CLIP_Z1_UPPER
      )
      lf <- ifelse(I == 1, stats::pnorm(arg, log.p = TRUE),
        stats::pnorm(arg, log.p = TRUE, lower.tail = FALSE)
      )
      e <- (y - (mu - S * uu)) / sv
      wgt <- pw * exp(-0.5 * e^2 - log(sv) + lf) * nd$w[j]
      num <- num + wgt * g(uu)
      den <- den + wgt
    }
  }
  num / pmax(den, .SFA_CONSTANTS$MIN_POSITIVE)
}

## Fit the KTS model. Both regimes contribute, so unlike Greene's branch this
## uses every row: the likelihood is a joint density of (y, I), not a density
## for the selected subsample.
.selsfm_kts_fit <- function(selection, frontier, data, n_nodes, inefdec,
                            maxit.bobyqa, maxit.psoptim, maxit.optim,
                            start_val, PSopt, optHessian, Method, verbose,
                            rand.psoptim, call, data_supplied = NULL) {
  start_time <- Sys.time()
  S <- if (isTRUE(inefdec)) 1 else -1

  mf_s <- stats::model.frame(selection, data = data, na.action = stats::na.pass)
  mf_f <- stats::model.frame(frontier, data = data, na.action = stats::na.pass)
  Z <- stats::model.matrix(stats::terms(mf_s), mf_s)
  X <- stats::model.matrix(stats::terms(mf_f), mf_f)
  I_raw <- stats::model.response(mf_s)
  y <- as.numeric(stats::model.response(mf_f))

  I <- if (is.factor(I_raw)) as.numeric(I_raw) - 1 else as.numeric(I_raw)
  ok <- stats::complete.cases(cbind(y, I, X, Z))
  if (!all(ok)) {
    y <- y[ok]
    I <- I[ok]
    X <- X[ok, , drop = FALSE]
    Z <- Z[ok, , drop = FALSE]
  }
  if (!all(I %in% c(0, 1))) {
    stop("selsfm(model_name = \"kts\"): the technology indicator must be ",
      "binary.",
      call. = FALSE
    )
  }
  ## The Greene branch tolerates a missing y for the unselected because it never
  ## uses them. Here both regimes enter the likelihood, so a missing outcome is
  ## a dropped observation and the user should know which model they asked for.
  if (min(sum(I), sum(1 - I)) < ncol(X) + 2L) {
    stop("selsfm(model_name = \"kts\"): each technology needs more ",
      "observations ",
      "than it has frontier parameters; got ", sum(1 - I), " and ", sum(I),
      " for ", ncol(X), " coefficients. This model fits a separate frontier ",
      "to ",
      "each regime, unlike Greene's, which fits one.",
      call. = FALSE
    )
  }

  nd <- .kts_nodes(n_nodes)
  k <- ncol(X)
  m <- ncol(Z)

  ## Starting values.
  st_reg <- function(sel) {
    fit <- stats::lm.fit(X[sel, , drop = FALSE], y[sel])
    list(b = fit$coefficients, s = stats::sd(fit$residuals))
  }
  r0 <- st_reg(I == 0)
  r1 <- st_reg(I == 1)
  pb <- suppressWarnings(stats::glm.fit(Z, I,
    family = stats::binomial(link = "probit")
  ))
  uy <- .unit_of(min(r0$s, r1$s))
  .fl <- 1e-3 * min(uy, 1)
  start_v <- c(
    r0$b, r1$b,
    log(max(0.6 * r0$s, .fl)), log(max(0.6 * r1$s, .fl)),
    log(max(0.8 * r0$s, .fl)), log(max(0.8 * r1$s, .fl)),
    pb$coefficients, 0
  )
  if (isTRUE(is.numeric(start_val))) {
    ## A wrong length used to stop inside bobyqa() with "length(lower) == n is
    ## not TRUE".
    if (length(start_val) != length(start_v) || any(!is.finite(start_val))) {
      stop("selsfm(model_name = \"kts\"): `start_val` must be ",
        length(start_v), " finite numbers (", 2L * k, " frontier ",
        "coefficients, the four log scales, ", m, " choice coefficients and ",
        "delta); it has length ", length(start_val), ".",
        call. = FALSE
      )
    }
    start_v <- as.numeric(start_val)
  }
  start_v[!is.finite(start_v)] <- 0

  like_fn <- function(th, per_obs = FALSE) {
    ll <- tryCatch(.kts_loglik(th, y, X, X, Z, I, nd, S),
      error = function(e) NULL
    )
    if (is.null(ll) || any(!is.finite(ll))) {
      return(if (isTRUE(per_obs)) rep(-1e12 / length(y), length(y)) else 1e12)
    }
    if (isTRUE(per_obs)) {
      return(ll)
    }
    -sum(ll)
  }

  ## delta multiplies u, so it is measured in 1 / the response's unit.
  like_fn <- .with_units(like_fn, c(
    rep(.unit_beta(X, uy), 2), rep(1, 4),
    .unit_z(Z), 1 / uy
  ))
  lower <- c(rep(-Inf, 2 * k), rep(log(1e-6 * uy), 4), rep(-Inf, m + 1))
  opt_bobyqa <- .opt_bobyqa(
    fn = like_fn, start_v = start_v,
    lower_bobyqa = lower, maxit.bobyqa = maxit.bobyqa, bob_tf = TRUE,
    verbose = verbose
  )
  start_v <- opt_bobyqa$start_v
  L1 <- .lower_start(start_v, "NHN", differ = 1)
  stages_ps <- .opt_psoptim(
    fn = like_fn, start_v, lower_psoptim = lower,
    rand.psoptim = rand.psoptim, upper_psoptim = Inf,
    maxit.psoptim = maxit.psoptim, psopt_tf = PSopt, rand.order = FALSE,
    verbose = verbose
  )
  start_v <- stages_ps$start_v
  opt_optim <- .opt_optim(
    fn = like_fn, start_v = start_v, lower_optim = lower,
    upper_optim = Inf, maxit.optim = maxit.optim, opt.TF = optHessian,
    method = Method, optHessian = TRUE, verbose = verbose
  )
  opt <- opt_optim$opt
  th <- opt_optim$start_v

  nm <- c(
    paste0("t0.", colnames(X)), paste0("t1.", colnames(X)),
    "sigma_v0", "sigma_v1", "sigma_u0", "sigma_u1",
    paste0("choice.", colnames(Z)), "delta"
  )
  se <- tryCatch(.sfa_se_from_var(diag(.solve_hessian(opt$hessian))),
    error = function(e) rep(NA_real_, length(th))
  )
  ## The four scales are estimated as logs and reported on the natural scale,
  ## so their standard errors move with them: d(exp b)/db = exp(b).
  iss <- (2 * k + 1):(2 * k + 4)
  par <- th
  par[iss] <- exp(th[iss])
  se[iss] <- se[iss] * par[iss]

  out <- rbind(par, se, par / se)
  rownames(out) <- c("par", "st_err", "t-val")
  colnames(out) <- nm

  jlms <- .kts_jlms(th, y, X, X, Z, I, nd, S)
  results <- list(
    t(out), c(opt), .end_time(start_time), start_v, "KTS", frontier, selection,
    jlms, exp(-jlms), like_fn, n_nodes, length(y), sum(I), S,
    out["par", ], out["st_err", ], out["t-val", ], call
  )
  class(results) <- "sfareg"
  names(results) <- c(
    "out", "opt", "total_time", "start_v", "model_name",
    "formula", "selection_formula", "jlms", "efficiency", "objective",
    "n_nodes", "nobs", "n_selected", "S",
    "coefficients", "std.errors", "t.values", "call"
  )
  results$inefdec <- isTRUE(inefdec)
  ## The four scales are estimated as logs and reported as sigmas.
  results$par_scale <- replace(rep(1, length(par)), iss, par[iss])
  ## E[exp(-u) | y, I] for efficiency(type = "bc"); `efficiency` is exp(-jlms)
  ## (A102).
  results$exp_u_hat <- .kts_jlms(th, y, X, X, Z, I, nd, S,
    g = function(u) exp(-u)
  )
  ## Rows of `data` complete in both equations, which the fit used.
  results$used_rows <- which(ok)
  .sfa_keep_data(results, data_supplied)
}
