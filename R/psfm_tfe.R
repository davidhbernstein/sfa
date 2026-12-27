## psfm("TFE"): true fixed effects, by the profile likelihood.
.psfm_tfe <- function(
  formula, model_name, data, maxit.bobyqa, maxit.nlminb, maxit.psoptim,
  maxit.optim, individual, start_val, gamma, PSopt, optHessian, inefdec,
  Method, verbose, rand.psoptim, tfe_lambda_max, call, .ub, .uy, formula_x,
  inefdec_n, intercept, N, n_x_vars, x_vars_vec, y_var
) {
  ## Greene's (2005) true fixed effects stochastic frontier.
  starts_tfe <- .start_tfe(formula_x, data, model_name, start_val, intercept,
    x_vars_vec, gamma, individual, N, y_var, n_x_vars,
    inefdec_n = inefdec_n
  )

  out <- starts_tfe$out
  start_v <- starts_tfe$start_v

  ## Work in the production orientation throughout: e = inefdec_n*(y - x'b)
  ## - alpha is v - u whichever frontier was requested.
  Xmat <- as.matrix(data[, x_vars_vec, drop = FALSE])
  y_s <- inefdec_n * as.numeric(data[, y_var])
  X_s <- inefdec_n * Xmat

  ## Group id built by match() against unique(), NOT by assuming the rows
  ## arrive sorted by individual.
  id_chr <- as.character(data[, individual])
  indiv <- unique(id_chr)
  gid <- match(id_chr, indiv)

  like_tfe_greene <- function(x) {
    lambda_eff <- if (gamma == FALSE) x[1] else .gamma_to_lambda(x[1])
    sig <- x[2]
    ## Same guard as like.tfe(): optim()'s numerical Hessian steps outside
    ## the optimizer's own bounds, so gamma can exceed 1 there.
    if (!is.finite(lambda_eff) || !is.finite(sig) || lambda_eff <= 0 || sig <=
      0) {
      return(1e12)
    }

    r <- y_s - as.vector(X_s %*% x[3:as.numeric(n_x_vars + 2)])
    alpha <- .tfe_alpha_profile(r, gid, N, lambda_eff, sig)
    if (is.null(alpha)) {
      return(1e12)
    }

    z <- (r - alpha[gid]) / sig
    ## Evaluated entirely in logs: pnorm(log.p = TRUE) stays accurate for
    ## arguments far into the lower tail.
    ll <- sum(log(2) - log(sig) + dnorm(z, log = TRUE) +
      pnorm(-lambda_eff * z, log.p = TRUE))
    if (!is.finite(ll)) {
      return(1e12)
    }
    -ll
  }

  like_tfe_greene <- .with_units(like_tfe_greene, c(1, .uy, .ub))
  start_time <- .start_time()

  ## ---- the sigma_v -> 0 degeneracy, and why lambda is capped -----------
  ## Because alpha_i is unrestricted.
  if (!is.numeric(tfe_lambda_max) || length(tfe_lambda_max) != 1 ||
    !is.finite(tfe_lambda_max) || tfe_lambda_max <= 0) {
    stop("tfe_lambda_max must be a single finite positive number.",
      call. = FALSE
    )
  }

  ## Same cap expressed in whichever parameterization x[1] carries.
  gamma_cap <- if (gamma) {
    min(
      tfe_lambda_max^2 / (1 + tfe_lambda_max^2),
      1 - .SFA_CONSTANTS$MIN_POSITIVE
    )
  } else {
    tfe_lambda_max
  }
  lower_g <- c(rep(.SFA_CONSTANTS$MIN_POSITIVE, 2), rep(-Inf, n_x_vars))
  upper_g <- c(gamma_cap, Inf, rep(Inf, n_x_vars))

  ## .start_tfe() derives its lambda from a within regression that knows
  ## nothing about the cap.
  start_v <- pmin(pmax(start_v, lower_g), upper_g)

  ## nlminb leads the stack here (as in the PL80/BC92 branch): the profile
  ## likelihood is smooth.
  ## The four-stage search, from `sv`.
  .run_tfe <- function(sv) {
    sv <- .opt_nlminb(
      fn = like_tfe_greene, start_v = sv, lower_nlminb = lower_g,
      upper_nlminb = upper_g, maxit.nlminb = maxit.nlminb, nlminb_tf = TRUE,
      verbose = verbose
    )$start_v
    opt_bobyqa <- .opt_bobyqa(
      fn = like_tfe_greene, start_v = sv, lower_bobyqa = lower_g,
      upper_bobyqa = upper_g, maxit.bobyqa = maxit.bobyqa,
      bob_tf = TRUE, verbose = verbose
    )
    sv <- opt_bobyqa$start_v
    box <- .search_box(sv, .SFA_CONSTANTS$BOX_PANEL, lower_g, upper_g)
    opt_psoptim <- .opt_psoptim(
      fn = like_tfe_greene, sv, lower_psoptim = box$lower,
      rand.psoptim = rand.psoptim, upper_psoptim = box$upper,
      maxit.psoptim = maxit.psoptim, psopt_tf = PSopt, verbose = verbose
    )
    sv <- opt_psoptim$start_v
    box <- .search_box(sv, .SFA_CONSTANTS$BOX_PANEL, lower_g, upper_g,
      below = FALSE
    )
    opt_optim <- .opt_optim(
      fn = like_tfe_greene, start_v = sv, lower_optim = box$lower,
      upper_optim = box$upper, maxit.optim = maxit.optim,
      opt.TF = optHessian, method = Method, optHessian = optHessian,
      verbose = verbose
    )
    opt <- opt_optim$opt
    if (optHessian == FALSE && PSopt == FALSE) {
      opt <- .as_optim(opt_bobyqa$bob1)
    }
    if (optHessian == FALSE && PSopt == TRUE) {
      opt <- opt_psoptim$opt00
    }
    list(opt = opt, start_v = opt_optim$start_v)
  }
  .fit_tfe <- .run_tfe(start_v)
  ## Stopped below the cap where the likelihood still rises in log lambda,
  ## so not a maximum: rerun from the cap, keep it if better (#288).
  .lam <- function(p1) if (gamma) .gamma_to_lambda(p1) else p1
  .p1 <- function(l) if (gamma) l^2 / (1 + l^2) else l
  .dll <- function(p) {
    f <- function(t) {
      q <- p
      q[1] <- .p1(.lam(p[1]) * exp(t))
      -like_tfe_greene(q)
    }
    (f(1e-3) - f(-1e-3)) / 2e-3
  }
  .p <- .fit_tfe$opt$par
  if (!isTRUE(is.numeric(start_val)) &&
    isTRUE(.lam(.p[1]) < tfe_lambda_max * (1 - 1e-6)) &&
    isTRUE(.dll(.p) > 0.01)) {
    .rc <- tryCatch(.run_tfe(c(gamma_cap, .p[-1])), error = function(e) NULL)
    if (!is.null(.rc) && isTRUE(like_tfe_greene(.rc$opt$par) <
      like_tfe_greene(.p) - 1e-6)) {
      .fit_tfe <- .rc
    }
  }
  opt <- .fit_tfe$opt
  start_v <- .fit_tfe$start_v

  end_time <- .end_time(start_time)

  beta <- opt$par[-c(1:2)]
  lamb <- if (gamma == FALSE) {
    opt$par[1]
  } else {
    sqrt(opt$par[1] / (1 -
      opt$par[1]))
  }
  sig <- opt$par[2]
  sig_u <- (lamb * sig) / sqrt(1 + lamb^2)
  sig_v <- sig_u / lamb

  ## Pinned at the cap => the search left the interior basin for the
  ## deterministic-frontier boundary described above.
  if (isTRUE(lamb >= tfe_lambda_max * (1 - 1e-6))) {
    warning("psfm(model_name = \"TFE\"): lambda converged to its upper ",
      "bound (",
      format(tfe_lambda_max), "), i.e. sigma_v -> 0. Greene's true fixed ",
      "effects likelihood always has a supremum on that boundary (the ",
      "deterministic frontier alpha_i = max_t(y_it - x_it'beta)), and for ",
      "these data no interior maximum was found below the bound. Treat the ",
      "reported lambda as the constraint rather than an estimate; consider ",
      "model_name = \"TFE_WMLE\", which is not subject to this degeneracy.",
      call. = FALSE
    )
  }

  ## Firm effects at the final estimates.
  r <- y_s - as.vector(X_s %*% beta)
  alpha_hat <- .tfe_alpha_profile(r, gid, N, lamb, sig)
  if (is.null(alpha_hat)) alpha_hat <- rep(NA_real_, N)
  r_hat_m <- inefdec_n * alpha_hat
  names(r_hat_m) <- indiv

  eps_hat <- r - alpha_hat[gid]
  exp_u_hat <- .te_battese_coelli(
    mu_star = -eps_hat * sig_u^2 / sig^2,
    sigma_star = sig_u * sig_v / sig
  )
  u_hat <- .jlms_u(
    mu_star = -eps_hat * sig_u^2 / sig^2,
    sigma_star = sig_u * sig_v / sig
  )

  .ft <- .psfm_fill_out(out, opt, optHessian, model_name,
    unusable = .hessian_unusable(opt$hessian),
    capped = if (isTRUE(lamb >= tfe_lambda_max * (1 - 1e-6))) 1L
  )
  out <- .ft$out
  .sm <- .ft$sm

  results <- list(
    t(out), c(opt), end_time, start_v, r_hat_m, exp_u_hat, u_hat, model_name,
    formula, data, .out_row(out, "par"), .out_row(out, "st_err"),
    .out_row(out, "t-val"), call
  )
  class(results) <- "sfareg"
  names(results) <- c(
    "out", "opt", "total_time", "start_v", "r_hat_m", "exp_u_hat", "u_hat",
    "model_name",
    "formula", "data", "coefficients", "std.errors", "t.values", "call"
  )
  results$inefdec <- isTRUE(inefdec)
  ## Appended, not rebuilt: re-listing a long value vector against a
  ## long name vector to add one field is how a misalignment gets in.
  if (!is.null(.sm)) results$se_unresolved <- .sm
  if (!is.null(.ft$se_at_bound)) results$se_at_bound <- .ft$se_at_bound
  results
}

## psfm("TFE_WMLE"): the within maximum likelihood estimator.
.psfm_tfe_wmle <- function(
  formula, model_name, data, maxit.bobyqa, maxit.psoptim, maxit.optim,
  individual, start_val, gamma, PSopt, optHessian, inefdec, Method, verbose,
  rand.psoptim, keep_objective, call, .ub, .uy, formula_x, inefdec_n,
  intercept, N, n_x_vars, x_vars_vec, y_var
) {
  starts_tfe <- .start_tfe(formula_x, data, model_name, start_val, intercept,
    x_vars_vec, gamma, individual, N, y_var, n_x_vars,
    inefdec_n = inefdec_n
  )

  data_i <- starts_tfe$data_i
  data_i_vars_dm <- starts_tfe$data_i_vars_dm
  indiv <- starts_tfe$indiv
  out <- starts_tfe$out
  start_v <- starts_tfe$start_v
  t <- starts_tfe$t
  Y <- starts_tfe$Y

  ## The within transformation leaves nothing of a firm observed once.
  if (any(t < 2L)) {
    stop("psfm(model_name = \"TFE_WMLE\"): unit ", indiv[which(t < 2L)[1L]],
      paste0(
        " has only one usable observation, so the within ",
        "transformation leaves "
      ),
      "nothing of it. Drop units observed once, or use model_name = \"TFE\".",
      call. = FALSE
    )
  }

  ## Gauss-Legendre nodes for the rank-one CDF below, computed once per fit.
  gl_tfe <- .gauss_legendre_01(10L)

  like_tfe <- function(x, per_obs = FALSE) {
    x_x_vec <- x[3:as.numeric(n_x_vars + 2)]
    ## The domain test comes BEFORE the sqrt rather than after it.
    lambda_eff <- if (gamma == FALSE) x[1] else .gamma_to_lambda(x[1])
    if (!is.finite(lambda_eff)) {
      ## Keep the penalty's length under per_obs, or estfun()'s central
      ## difference recycles a scalar against a length-N vector.
      return(if (isTRUE(per_obs)) rep(-1e12 / N, N) else 1e12)
    }

    fn1 <- function(i) {
      eps_t <- Y[[i]]

      ## Was demean(as.numeric(data_i_vars[[i]][,qq])) recomputed here on
      ## every likelihood evaluation.
      for (qq in seq_len(n_x_vars)) {
        eps_t <- eps_t - x_x_vec[qq] * data_i_vars_dm[[i]][, qq]
      }
      eps_t <- eps_t * inefdec_n
      eps_t1 <- eps_t[1:t[[i]] - 1]

      ## l1 and l2 exploit the rank-one/equicorrelated structure of their
      ## covariances rather than inverting them directly.
      log_l1 <- .log_within_mvn_density(eps_t1, x[2] * x[2])
      log_l2 <- .log_mvn_cdf_rank1_panels(upper = -(lambda_eff / x[2]) *
        eps_t, c = (lambda_eff * lambda_eff) / t[[i]], gl = gl_tfe)

      prod_vec_n <- log_l1 + log_l2 ## Log likelihood
      -prod_vec_n
    }
    fn1_apply <- unlist(lapply(1:N, fn1))
    if (isTRUE(per_obs)) {
      ## fn1() returns the NEGATIVE contribution; flip it back, one per firm.
      ll_i <- -fn1_apply
      ll_i[!is.finite(ll_i)] <- -sqrt(.SFA_CONSTANTS$MAX_VALUE / length(ll_i))
      return(unname(ll_i))
    }
    fn1_apply[!is.finite(fn1_apply)] <- .SFA_CONSTANTS$NONFINITE_PENALTY /
      length(fn1_apply)
    sum(fn1_apply)
  }

  like_tfe <- .with_units(like_tfe, c(1, .uy, .ub))
  start_time <- .start_time()

  ## x[1] is gamma = sigma_u^2/sigma^2 in (0,1) when gamma==TRUE, vs.
  gamma_cap <- if (gamma) 1 - .SFA_CONSTANTS$MIN_POSITIVE else Inf

  opt_bobyqa <- .opt_bobyqa(
    fn = like_tfe, start_v = start_v,
    lower_bobyqa = c(rep(.SFA_CONSTANTS$MIN_POSITIVE, 2), rep(
      -Inf,
      n_x_vars
    )),
    upper_bobyqa = c(gamma_cap, Inf, rep(Inf, n_x_vars)),
    maxit.bobyqa = maxit.bobyqa, bob_tf = TRUE, verbose = verbose
  )
  start_v <- opt_bobyqa$start_v
  bob1 <- opt_bobyqa$bob1

  lower_w <- c(rep(.SFA_CONSTANTS$MIN_POSITIVE, 2), rep(-Inf, n_x_vars))
  upper_w <- c(gamma_cap, rep(Inf, 1 + n_x_vars))
  box <- .search_box(start_v, .SFA_CONSTANTS$BOX_PANEL, lower_w, upper_w)
  opt_psoptim <- .opt_psoptim(
    fn = like_tfe, start_v, lower_psoptim = box$lower,
    rand.psoptim = rand.psoptim,
    upper_psoptim = box$upper,
    maxit.psoptim = maxit.psoptim, psopt_tf = PSopt,
    verbose = verbose
  )
  start_v <- opt_psoptim$start_v
  opt00 <- opt_psoptim$opt00

  box <- .search_box(start_v, .SFA_CONSTANTS$BOX_PANEL, lower_w, upper_w,
    below = FALSE
  )
  opt_optim <- .opt_optim(
    fn = like_tfe, start_v = start_v, lower_optim = box$lower,
    upper_optim = box$upper, maxit.optim = maxit.optim, opt.TF = optHessian,
    method = Method, optHessian = optHessian, verbose = verbose
  )
  start_v <- opt_optim$start_v
  opt <- opt_optim$opt

  end_time <- .end_time(start_time)

  if (optHessian == FALSE && PSopt == FALSE) {
    opt <- .as_optim(bob1)
  }

  if (optHessian == FALSE && PSopt == TRUE) {
    opt <- opt00
  }

  beta <- opt$par[-c(1:2)] ## estimate the r_i's and then e(exp(u)|eps)'s
  lamb <- if (gamma == FALSE) opt$par[1] else .gamma_to_lambda(opt$par[1])
  sig <- opt$par[2]
  sig_u <- (lamb * sig) / sqrt(1 + lamb^2)
  sig_v <- sig_u / lamb
  Y_mean <- rep(0, N)
  X_mean <- matrix(0, N, ncol = length(x_vars_vec))
  colnames(X_mean) <- x_vars_vec

  ## data_i[[ii]] is already the correct per-individual subset from
  ## .start_tfe() (same `indiv` ordering).
  for (ii in seq_len(N)) {
    Y_mean[ii] <- mean(as.numeric(data_i[[ii]][, y_var]))
    X_mean[ii, ] <- colMeans(data.frame(data_i[[ii]][, c(x_vars_vec)]))
  }

  r_hat_m <- Y_mean - rowSums(t(beta * t(X_mean))) + inefdec_n * sqrt(2 /
    pi) * sig_u
  ## Named by unit, as ?psfm says and as "TFE"'s are.
  names(r_hat_m) <- as.character(indiv)
  r_hat_m_exp <- rep(0, sum(t))
  t_cum <- c(cumsum(t))

  for (m in seq_along(t)) {
    B <- t_cum[m]
    A <- B + 1 - t[m]
    r_hat_m_exp[A:B] <- rep(r_hat_m[m], t[m])
  }

  ## Not clamped at zero: Battese-Coelli at the recovered effect is defined
  ## for a positive residual too (A98).
  eps_hat <- inefdec_n * (
    data[, y_var] - rowSums(t(t(data[, c(x_vars_vec)]) * beta)) -
      r_hat_m_exp
  )
  sig_star <- sig_u * sig_v / sig
  exp_u_hat <- .te_battese_coelli(-eps_hat * sig_u^2 / sig^2, sig_star)

  .ft <- .psfm_fill_out(out, opt, optHessian, model_name,
    unusable = .hessian_unusable(opt$hessian),
    lower = c(rep(.SFA_CONSTANTS$MIN_POSITIVE, 2), rep(
      -Inf,
      length(opt$par) - 2L
    )),
    units = .units(like_tfe, length(opt$par))
  )
  out <- .ft$out
  .sm <- .ft$sm
  results <- list(
    t(out), c(opt), end_time, start_v, r_hat_m, exp_u_hat,
    model_name, formula, data, .out_row(out, "par"), .out_row(out, "st_err"),
    .out_row(out, "t-val"), call
  )
  class(results) <- "sfareg"
  names(results) <- c(
    "out", "opt", "total_time", "start_v", "r_hat_m",
    "exp_u_hat", "model_name", "formula", "data", "coefficients",
    "std.errors", "t.values", "call"
  )
  results$inefdec <- isTRUE(inefdec)
  ## Appended, not rebuilt: re-listing a long value vector against a
  ## long name vector to add one field is how a misalignment gets in.
  if (!is.null(.sm)) results$se_unresolved <- .sm
  if (!is.null(.ft$se_at_bound)) results$se_at_bound <- .ft$se_at_bound
  if (isTRUE(keep_objective)) {
    results$objective <- like_tfe
    results$n_units <- N
  }
  results
}
