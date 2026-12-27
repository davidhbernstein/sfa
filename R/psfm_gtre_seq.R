## psfm("GTRE", estimator = "seq1"): the GTRE in steps.
.psfm_gtre_seq1 <- function(
  formula, model_name, data, individual, inefdec, call, alpha_hat, beta_0_st,
  beta_hat, beta_se_named, data_x, epsilon_hat, inefdec_n, intercept, N,
  .seq_gid, .seq_resid
) {
  start_time <- .start_time()
  .gtre_seq_finite_t_warning(N, nrow(data), "GTRE_SEQ1")

  ## Sequential Method -- each stage is an ordinary cross-sectional
  ## intercept-only normal-half-normal fit of one composite residual.
  fit_eps <- .fit_nhn_intercept(as.numeric(epsilon_hat),
    inefdec_n = inefdec_n
  )
  fit_alp <- .fit_nhn_intercept(as.numeric(alpha_hat), inefdec_n = inefdec_n)

  reparam_gs <- function(p) {
    sv <- p[1]
    su <- p[2]
    c(gamma = (su * su) / (sv * sv + su * su), sigmaSq = sv * sv + su * su)
  }
  gs_se <- function(fit) {
    p <- fit$par[1:2]
    if (.hessian_unusable(fit$hessian)) {
      return(c(NA_real_, NA_real_))
    }
    jac <- tryCatch(numDeriv::jacobian(reparam_gs, p),
      error = function(e) NULL
    )
    vc <- tryCatch(.solve_hessian(fit$hessian)[1:2, 1:2],
      error = function(e) NULL
    )
    if (is.null(jac) || is.null(vc)) {
      c(NA_real_, NA_real_)
    } else {
      suppressWarnings(.sfa_se_from_var(diag(jac %*% vc %*% t(jac))))
    }
  }

  sigma_v <- fit_eps$par[1]
  sigma_u <- fit_eps$par[2]
  ## .fit_nhn_intercept() returns (TWO-sided sd, ONE-sided sd, intercept).
  sigma_r <- fit_alp$par[1]
  sigma_h <- fit_alp$par[2]
  exp_u <- fit_eps$par[3]
  exp_eta <- fit_alp$par[3]
  beta_0 <- beta_0_st + exp_u + exp_eta
  lambda_ratio <- sigma_u / sigma_v
  Sigma <- sqrt(sigma_u^2 + sigma_v^2)
  gs_eps <- reparam_gs(fit_eps$par[1:2])
  gs_alp <- reparam_gs(fit_alp$par[1:2])
  gamma_uv <- gs_eps[["gamma"]]
  sigmaSq_uv <- gs_eps[["sigmaSq"]]
  gamma_hr <- gs_alp[["gamma"]]
  sigmaSq_hr <- gs_alp[["sigmaSq"]]
  se_eps <- gs_se(fit_eps)
  se_alp <- gs_se(fit_alp)
  .no_uv <- .no_composite_variance(sigmaSq_uv, sigmaSq_hr)
  .no_hr <- .no_composite_variance(sigmaSq_hr, sigmaSq_uv)
  if (.no_uv) {
    gamma_uv <- lambda_ratio <- NA_real_
    sigmaSq_uv <- Sigma <- 0
    se_eps[] <- NA_real_
  }
  if (.no_hr) {
    gamma_hr <- NA_real_
    sigmaSq_hr <- 0
    se_alp[] <- NA_real_
  }
  .warn_no_composite_variance("GTRE_SEQ1", .no_uv, .no_hr)
  gamma_uv_se <- se_eps[1]
  sigma_sq_uv_se <- se_eps[2]
  gamma_hr_se <- se_alp[1]
  sigma_sq_hr_se <- se_alp[2]

  other_parms <- as.matrix(c(lambda_ratio, Sigma, beta_0))
  rownames(other_parms) <- c("lambda", "sigma", "beta_0")
  start_v <- unname(c(gamma_uv, sigmaSq_uv, gamma_hr, sigmaSq_hr, beta_hat))
  out <- matrix(0, nrow = 3, ncol = length(start_v))
  rownames(out) <- c("par", "st_err", "t-val")
  .out_cols(out) <- if (isTRUE(intercept == 0)) {
    c("gamma_uv", "sigmaSq_uv", "gamma_hr", "sigmaSq_hr", colnames(data_x))
  } else {
    c(
      "gamma_uv", "sigmaSq_uv", "gamma_hr", "sigmaSq_hr",
      colnames(data_x)[-c(1)]
    )
  }

  end_time <- .end_time(start_time)
  ## Align by NAME, not by position.
  st_err <- c(
    gamma_uv_se, sigma_sq_uv_se, gamma_hr_se, sigma_sq_hr_se,
    .expand_start_se(beta_se_named, colnames(out)[-c(1:4)])
  )
  t_val <- start_v / st_err
  out[1, ] <- start_v
  out[2, ] <- st_err
  out[3, ] <- t_val
  results <- list(
    t(out), end_time, other_parms, model_name, formula, data,
    .out_row(out, "par"), .out_row(out, "st_err"), .out_row(out, "t-val"),
    call
  )
  class(results) <- "sfareg"
  names(results) <- c(
    "out", "total_time", "other_parms", "model_name",
    "formula", "data", "coefficients", "std.errors", "t.values", "call"
  )
  results$inefdec <- isTRUE(inefdec)
  .te <- .gtre_seq_te(
    e = inefdec_n * (as.numeric(epsilon_hat) - exp_u),
    a = inefdec_n * (as.numeric(alpha_hat) - exp_eta),
    resid = .seq_resid(beta_0),
    gid = .seq_gid,
    sig_u = if (.no_uv) 0 else sigma_u, sig_v = if (.no_uv) 0 else sigma_v,
    sig_r = if (.no_hr) 0 else sigma_r, sig_h = if (.no_hr) 0 else sigma_h,
    indiv = unique(as.character(data[, individual]))
  )
  results[c("U", "H", "posterior")] <- .te
  results
}

## psfm("GTRE", estimator = "seq2"): the GTRE in steps.
.psfm_gtre_seq2 <- function(
  formula, model_name, data, individual, inefdec, call, alpha_hat, beta_0_st,
  beta_hat, beta_se, beta_se_named, data_x, epsilon_hat, inefdec_n, intercept,
  N, .seq_gid, .seq_resid
) {
  start_time <- .start_time()
  .gtre_seq_finite_t_warning(N, nrow(data), "GTRE_SEQ2")
  ## Sequential Method following 1995 paper: invert the second and third
  ## moments of alpha_hat and epsilon_hat. The moment inversion lives in
  ## .gtre_two_step() so GTRE_FML can seed its FIML search from the same
  ## decomposition.
  .ts <- .gtre_two_step(epsilon_hat, alpha_hat, beta_0_st, inefdec_n)
  gamma_uv <- .ts$gamma_uv
  gamma_hr <- .ts$gamma_hr
  sigmaSq_uv <- .ts$sigmaSq_uv
  sigmaSq_hr <- .ts$sigmaSq_hr
  beta_0 <- .ts$beta_0

  ## Delta-method SEs for the moment inversion (see .gtre_two_step_se).
  .se5 <- .gtre_two_step_se(
    ## in the production orientation, as .gtre_two_step() takes them
    inefdec_n * as.numeric(epsilon_hat), inefdec_n * as.numeric(alpha_hat),
    ## lengths of the two series, not nrow(data)/N: the starting-value
    ## design can drop incomplete rows, and n enters the moment variances.
    n_eps = length(as.numeric(epsilon_hat)),
    n_alp = length(as.numeric(alpha_hat)),
    beta_se1 = if (length(beta_se)) beta_se[1] else NA_real_
  )
  gamma_uv_se <- .se5[["gamma_uv"]]
  sigma_sq_uv_se <- .se5[["sigmaSq_uv"]]
  gamma_hr_se <- .se5[["gamma_hr"]]
  sigma_sq_hr_se <- .se5[["sigmaSq_hr"]]
  beta_0_se <- .se5[["beta_0"]]

  start_v <- if (is.na(beta_0_st)) {
    unname(c(gamma_uv, sigmaSq_uv, gamma_hr, sigmaSq_hr, beta_hat))
  } else {
    unname(c(gamma_uv, sigmaSq_uv, gamma_hr, sigmaSq_hr, beta_0, beta_hat))
  }
  end_time <- .end_time(start_time)
  out <- matrix(0, nrow = 3, ncol = length(start_v))
  rownames(out) <- c("par", "st_err", "t-val")
  .out_cols(out) <- if (isTRUE(intercept == 0)) {
    c("gamma_uv", "sigmaSq_uv", "gamma_hr", "sigmaSq_hr", colnames(data_x))
  } else {
    c("gamma_uv", "sigmaSq_uv", "gamma_hr", "sigmaSq_hr", colnames(data_x))
  }

  ## Name-aligned for the same reason as GTRE_SEQ1 above.
  st_err <- if (is.na(beta_0_st)) {
    c(
      gamma_uv_se, sigma_sq_uv_se, gamma_hr_se, sigma_sq_hr_se,
      .expand_start_se(beta_se_named, colnames(out)[-c(1:4)])
    )
  } else {
    c(
      gamma_uv_se, sigma_sq_uv_se, gamma_hr_se, sigma_sq_hr_se, beta_0_se,
      .expand_start_se(beta_se_named, colnames(out)[-c(1:5)])
    )
  }
  t_val <- start_v / st_err
  out[1, ] <- start_v
  out[2, ] <- st_err
  out[3, ] <- t_val

  ## look at individual sigmas
  sd_u <- sqrt(gamma_uv * sigmaSq_uv)
  sd_v <- sqrt((1 - gamma_uv) * sigmaSq_uv)
  sd_h <- sqrt(gamma_hr * sigmaSq_hr)
  sd_r <- sqrt((1 - gamma_hr) * sigmaSq_hr)
  .no_uv <- .no_composite_variance(sigmaSq_uv, sigmaSq_hr)
  .no_hr <- .no_composite_variance(sigmaSq_hr, sigmaSq_uv)
  if (.no_uv) sd_u <- sd_v <- 0
  if (.no_hr) sd_h <- sd_r <- 0
  .warn_no_composite_variance("GTRE_SEQ2", .no_uv, .no_hr)
  ## Was sigma_u/sigma_v -- the start_panel() values from a DIFFERENT
  ## (likelihood) decomposition, reported beside SEQ2's own moment sigmas.
  lambda_ratio <- if (.no_uv) NA_real_ else sd_u / sd_v
  Sigma <- sqrt(sigmaSq_uv)

  other_parms <- as.matrix(c(
    sd_u, sd_v, sd_h, sd_r, lambda_ratio,
    Sigma
  ))
  rownames(other_parms) <- c(
    "sigma_u", "sigma_v", "sigma_h", "sigma_r",
    "lambda", "sigma"
  )

  results <- list(
    t(out), end_time, other_parms, model_name, formula, data,
    .out_row(out, "par"), .out_row(out, "st_err"), .out_row(out, "t-val"),
    call
  )
  class(results) <- "sfareg"
  names(results) <- c(
    "out", "total_time", "other_parms", "model_name",
    "formula", "data", "coefficients", "std.errors", "t.values", "call"
  )
  results$inefdec <- isTRUE(inefdec)
  ## .gtre_two_step() leaves mean-zero series, so step 3 subtracts the means.
  .te <- .gtre_seq_te(
    e = inefdec_n * as.numeric(epsilon_hat) - sqrt(2 / pi) * sd_u,
    a = inefdec_n * as.numeric(alpha_hat) - sqrt(2 / pi) * sd_h,
    resid = .seq_resid(beta_0),
    gid = .seq_gid, sig_u = sd_u, sig_v = sd_v, sig_r = sd_r, sig_h = sd_h,
    indiv = unique(as.character(data[, individual]))
  )
  results[c("U", "H", "posterior")] <- .te
  results
}
