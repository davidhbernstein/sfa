## psfm("SSFE"): Schmidt and Sickles (1984) fixed effects.
.psfm_ssfe <- function(
  formula, model_name, data, individual, inefdec, call, formula_x, x_vars_vec
) {
  ## Schmidt & Sickles (1984, JBES) fixed-effects (LSDV) stochastic frontier
  ## estimator -- a genuinely different.
  start_time <- .start_time()

  ## index = individual is required: by this point `data` has been through
  ## data_proc2() and is a plain data.frame.
  plm_ss <- .quiet_time_index(plm(formula_x, data,
    effect = "individual", model = "within",
    index = individual
  ), formula_x)

  beta_hat_ss <- plm_ss$coefficients[x_vars_vec]
  beta_se_ss <- summary(plm_ss)$coefficients[x_vars_vec, "Std. Error"]

  alpha_hat <- as.numeric(fixef(plm_ss))
  names(alpha_hat) <- names(fixef(plm_ss))

  ## Firm-specific inefficiency from the fixed effects (Schmidt &
  ## Sickles, 1984): distance from the best-performing firm.
  if (isTRUE(inefdec)) {
    u_i <- max(alpha_hat) - alpha_hat
  } else {
    u_i <- alpha_hat - min(alpha_hat)
  }
  ## One value per firm, expanded to one per observation as SSRE does, so
  ## efficiency() and predict() line up with the rows of the data.
  u_hat <- unname(u_i[match(as.character(data[[individual]]), names(u_i))])
  exp_u_hat <- exp(-u_hat)

  end_time <- .end_time(start_time)

  out <- matrix(0, nrow = 3, ncol = length(beta_hat_ss))
  rownames(out) <- c("par", "st_err", "t-val")
  colnames(out) <- x_vars_vec
  out[1, ] <- beta_hat_ss
  out[2, ] <- beta_se_ss
  out[3, ] <- out[1, ] / out[2, ]

  ## No log-likelihood or opt object: SSFE is not maximum likelihood, so
  ## logLik()/AIC()/BIC() return NA with a warning.
  results <- list(
    t(out), end_time, model_name, formula, data, alpha_hat, u_hat, exp_u_hat,
    .out_row(out, "par"), .out_row(out, "st_err"), .out_row(out, "t-val"),
    call
  )
  class(results) <- "sfareg"
  names(results) <- c(
    "out", "total_time", "model_name", "formula", "data", "alpha_hat",
    "u_hat", "exp_u_hat",
    "coefficients", "std.errors", "t.values", "call"
  )
  results$inefdec <- isTRUE(inefdec)
  results$vcov_coef <- .vcov_named(
    tryCatch(stats::vcov(plm_ss), error = function(e) NULL),
    x_vars_vec
  )
  results
}

## Schmidt and Sickles (1984) random effects and correlated random effects.
.psfm_ss_re <- function(
  formula, model_name, data, individual, inefdec, mundlak, call, .mund,
  formula_x, data_x
) {
  start_time <- .start_time()
  data <- data[rownames(data_x), , drop = FALSE]
  RE <- .fit_ss_re(formula_x, data, individual, model_name, inefdec,
    mundlak_added = if (!is.null(mundlak)) .mund$added else character(0)
  )
  end_time <- .end_time(start_time)

  out <- matrix(0, nrow = 3, ncol = length(RE$beta))
  rownames(out) <- c("par", "st_err", "t-val")
  colnames(out) <- names(RE$beta)
  out[1, ] <- RE$beta
  out[2, ] <- RE$se[names(RE$beta)]
  out[3, ] <- out[1, ] / out[2, ]

  results <- list(
    t(out), end_time, model_name, formula, data, RE$alpha_i,
    RE$u_hat, RE$exp_u_hat,
    .out_row(out, "par"), .out_row(out, "st_err"), .out_row(out, "t-val"),
    call
  )
  class(results) <- "sfareg"
  names(results) <- c(
    "out", "total_time", "model_name", "formula", "data", "alpha_hat",
    "u_hat", "exp_u_hat",
    "coefficients", "std.errors", "t.values", "call"
  )
  results$inefdec <- isTRUE(inefdec)
  results$nobs <- nrow(data)
  results$theta <- RE$theta
  results$ercomp <- RE$ercomp
  results$plm_fit <- RE$plm_fit
  results$vcov_coef <- .vcov_named(
    tryCatch(stats::vcov(RE$plm_fit), error = function(e) NULL),
    names(RE$beta)
  )
  if (length(RE$mundlak)) results$mundlak_terms <- RE$mundlak
  results
}

## psfm("CSS") and psfm("LS").
.psfm_css_ls <- function(
  formula, model_name, data, individual, inefdec, time, call, formula_x,
  y_var, data_x
) {
  start_time <- .start_time()
  ## data_proc2() has not run yet.
  data <- data[rownames(data_x), , drop = FALSE]
  setup <- .classical_panel_setup(
    formula_x, data, individual, time, y_var,
    model_name
  )
  FT <- if (identical(model_name, "CSS")) {
    .fit_css90(setup, inefdec)
  } else {
    .fit_ls93(setup, inefdec)
  }
  SC <- .classical_panel_scores(FT$alpha_it, setup$t, inefdec)
  end_time <- .end_time(start_time)

  out <- matrix(0, nrow = 3, ncol = length(FT$beta))
  rownames(out) <- c("par", "st_err", "t-val")
  colnames(out) <- names(FT$beta)
  out[1, ] <- FT$beta
  out[2, ] <- FT$se
  out[3, ] <- out[1, ] / out[2, ]

  results <- list(
    t(out), end_time, model_name, formula, data, FT$alpha_it,
    SC$u_hat, SC$exp_u_hat,
    .out_row(out, "par"), .out_row(out, "st_err"), .out_row(out, "t-val"),
    call
  )
  class(results) <- "sfareg"
  names(results) <- c(
    "out", "total_time", "model_name", "formula", "data", "alpha_hat",
    "u_hat", "exp_u_hat",
    "coefficients", "std.errors", "t.values", "call"
  )
  results$inefdec <- isTRUE(inefdec)
  results$nobs <- length(setup$y)
  results$sigma_v <- sqrt(FT$sigma2)
  results$vcov_coef <- .vcov_named(FT$vc, names(FT$beta))
  results$residuals <- FT$residuals
  results$df.residual <- FT$df
  results$frontier_alpha <- SC$frontier
  if (identical(model_name, "CSS")) {
    results$theta <- FT$theta
  } else {
    results$delta <- FT$delta
    results$alpha_i <- FT$alpha
    results$ls_iterations <- FT$iterations
    results$ls_converged <- FT$converged
  }
  results
}

## psfm("KSS").
.psfm_kss <- function(
  formula, model_name, data, individual, inefdec, time, kss_L, kss_smooth,
  kss_L_max, call, formula_x, y_var, data_x
) {
  start_time <- .start_time()
  data <- data[rownames(data_x), , drop = FALSE]
  su <- .classical_panel_setup(
    formula_x, data, individual, time, y_var,
    model_name
  )
  .kss_check_l(
    kss_L, kss_L_max, nlevels(droplevels(as.factor(su$id))),
    length(unique(su$t))
  )
  KS <- .fit_kss(su$y, su$X, su$id, su$t, kss_L, kss_smooth, kss_L_max)
  SC <- .classical_panel_scores(KS$alpha_it, su$t, inefdec)
  end_time <- .end_time(start_time)

  out <- matrix(0, nrow = 3, ncol = length(KS$beta))
  rownames(out) <- c("par", "st_err", "t-val")
  colnames(out) <- names(KS$beta)
  out[1, ] <- KS$beta
  out[2, ] <- KS$se
  out[3, ] <- out[1, ] / out[2, ]

  results <- list(
    t(out), end_time, model_name, formula, data, KS$alpha_it,
    SC$u_hat, SC$exp_u_hat,
    .out_row(out, "par"), .out_row(out, "st_err"), .out_row(out, "t-val"),
    call
  )
  class(results) <- "sfareg"
  names(results) <- c(
    "out", "total_time", "model_name", "formula", "data", "alpha_hat",
    "u_hat", "exp_u_hat",
    "coefficients", "std.errors", "t.values", "call"
  )
  results$inefdec <- isTRUE(inefdec)
  results$nobs <- length(su$y)
  results$sigma_v <- sqrt(KS$sigma2)
  results$vcov_coef <- .vcov_named(KS$vc, names(KS$beta))
  results$residuals <- KS$residuals
  results$df.residual <- KS$df
  results$frontier_alpha <- SC$frontier
  results$kss <- list(
    L = KS$L, kappa = KS$kappa, basis = KS$basis, loadings = KS$loadings,
    eigenvalues = KS$eigenvalues, iterations = KS$iterations,
    converged = KS$converged, smooth_auto_off = KS$smooth_auto_off
  )
  results
}
