## Corrected ordinary least squares, in either of its two moment forms.
.sfm_cols <- function(
  formula, model_name, inefdec, estimator, cols_boot, rand.cols, call,
  data_supplied, cols_moment, inefdec_n, x_vars_vec, Y, data_i_vars
) {
  start_time <- .start_time()
  Xc <- as.matrix(data_i_vars)
  Yc <- inefdec_n * as.numeric(Y)
  ## data_i_vars carries make.names()-mangled labels ("X.Intercept."), while
  ## x_vars_vec keeps the real ones.
  icol <- match("(Intercept)", x_vars_vec)
  if (is.na(icol)) {
    .const <- which(apply(Xc, 2, function(z) length(unique(z)) == 1L))
    icol <- if (length(.const)) .const[[1]] else NA_integer_
  }
  CF <- .cols_fit(Yc, Xc, model_name,
    intercept_col = icol,
    moment = cols_moment
  )

  if (isTRUE(CF$wrong_skew) && identical(model_name, "NB")) {
    ## For a binomial u a positive residual skew is not "wrong" -- it is
    ## p > 1/2 -- so the failure here is Carree's infeasible region rather
    ## than the Olson-Schmidt-Waldman boundary.
    warning("sfm(model_name = \"NB\", estimator = \"cols\"): the residual ",
      "moments admit no binomial solution. Carree (2002) shows this happens ",
      "when the excess fourth moment exceeds the third in absolute value ",
      "(here m4 - 3 m2^2 = ",
      signif(CF$moments[["m4"]] - 3 * CF$moments[["m2"]]^2, 3),
      " against m3 = ", signif(CF$moments[["m3"]], 3), "), which drives the ",
      "implied n negative. Read this as evidence AGAINST a binomial ",
      "inefficiency in these data, not as an estimate. Unlike the other ",
      "distributions, a positive m3 is admissible here and means p > 1/2.",
      call. = FALSE
    )
  } else if (isTRUE(CF$wrong_skew) && identical(cols_moment, "absolute")) {
    ## ACOLS never looks at m3, so the failure is not "wrong skew".
    warning("sfm(estimator = \"acols\"): the absolute-moment equation of ",
      "Parmeter and Zhao (2023) has no solution in these data, so the ",
      "reported sigma_u is the closest admissible value rather than a root. ",
      "The residual third moment (", signif(CF$moments[["m3"]], 3), ") is ",
      "reported for reference but is not used by this estimator. Read this ",
      "as no evidence of inefficiency rather than as an estimate.",
      call. = FALSE
    )
  } else if (isTRUE(CF$wrong_skew)) {
    sf <- .skew_frame(inefdec_n < 0)
    warning("sfm(estimator = \"cols\"): the OLS residuals are skewed the ",
      "wrong ",
      "way (", sf$moment, " ", signif(CF$moments[["m3"]], 3), " >= 0). ",
      sf$implies, ", so the moment ",
      "equations have no admissible solution and sigma_u is reported as 0",
      "; read this as no evidence of inefficiency in these data rather ",
      "than as an estimate of zero. This is the Type I failure of Olson, ",
      "Schmidt and Waldman (1980) and is common in small samples.",
      call. = FALSE
    )
  } else if (isTRUE(CF$ng_k4_bad)) {
    warning("sfm(model_name = \"NG\", estimator = \"cols\"): the excess ",
      "fourth moment of the OLS residuals (m4 - 3 m2^2 = ",
      signif(CF$moments[["m4"]] - 3 * CF$moments[["m2"]]^2, 3), ") is not ",
      "positive, which no gamma inefficiency can produce, so the moment ",
      "equations have no admissible solution. sigma_u is reported as 0 and ",
      "the shape mu as NA; read this as no estimate, not as an estimate of ",
      "zero inefficiency. Inspect $moments_inadmissible.",
      call. = FALSE
    )
  } else if (isTRUE(CF$type_ii)) {
    warning("sfm(estimator = \"cols\"): the variance of u implied by the ",
      "third moment exceeds the variance of the OLS residuals (m2 = ",
      signif(CF$moments[["m2"]], 3), "), so sigma_v^2 would be negative. ",
      "This is the Type II failure of Olson, Schmidt and Waldman (1980): ",
      "the moment equations have no admissible solution, and sigv is ",
      "reported at its lower bound (", signif(CF$sigma_v, 3), ") rather ",
      "than estimated. Inspect $moments_inadmissible.",
      call. = FALSE
    )
  }

  ## The moment path fits on Yc = inefdec_n * Y.
  par_v <- c(CF$sigma_v, CF$sigma_u, CF$extra, inefdec_n * CF$beta)
  ## Coelli (1995, App. 1) delta-method SEs for the variance parameters (NHN
  ## only).
  .cse <- if (identical(model_name, "NHN") && identical(
    cols_moment,
    "third"
  )) {
    .cols_se_nhn(CF$sigma_u, CF$sigma_v, length(Yc))
  } else {
    c(sigma_v = NA_real_, sigma_u = NA_real_, eu = NA_real_)
  }
  se_beta_c <- CF$se_beta
  ## The intercept carries the OLS error PLUS the error in the E[u] shift.
  if (!is.na(icol) && icol >= 1 && icol <= length(se_beta_c) &&
    is.finite(.cse[["eu"]])) {
    .v_ols <- tryCatch(
      diag(chol2inv(qr.R(stats::lm.fit(Xc, Yc)$qr)))[icol] *
        sum((CF$residuals - mean(CF$residuals))^2) / (length(Yc) - ncol(Xc)),
      error = function(e) NA_real_
    )
    se_beta_c[icol] <- sqrt(.v_ols + .cse[["eu"]]^2)
  }
  ## rep(), not a bare NA: "NB" carries TWO extra parameters and a single NA
  ## would silently shorten se_v against par_v.
  se_v <- c(
    .cse[["sigma_v"]], .cse[["sigma_u"]],
    if (is.null(CF$extra)) NULL else rep(NA_real_, length(CF$extra)),
    se_beta_c
  )
  nm_v <- c("sigv", "sigu", names(CF$extra), x_vars_vec)

  ## Optional nonparametric bootstrap.
  boot_mat <- NULL
  if (is.numeric(cols_boot) && length(cols_boot) == 1L && cols_boot >= 1) {
    .rng_state <- .rng_snapshot()
    on.exit(.rng_restore(.rng_state), add = TRUE)
    if (!is.null(rand.cols)) set.seed(rand.cols)
    nobs <- length(Yc)
    boot_mat <- matrix(NA_real_,
      nrow = as.integer(cols_boot),
      ncol = length(par_v)
    )
    for (bb in seq_len(as.integer(cols_boot))) {
      idx <- sample.int(nobs, nobs, replace = TRUE)
      bfit <- tryCatch(.cols_fit(Yc[idx], Xc[idx, , drop = FALSE], model_name,
        intercept_col = icol, moment = cols_moment
      ), error = function(e) NULL)
      if (!is.null(bfit)) {
        boot_mat[bb, ] <- c(
          bfit$sigma_v, bfit$sigma_u, bfit$extra,
          inefdec_n * bfit$beta
        )
      }
    }
    se_v <- apply(boot_mat, 2, function(z) stats::sd(z, na.rm = TRUE))
    colnames(boot_mat) <- nm_v
  }

  out <- matrix(NA_real_, nrow = 3, ncol = length(par_v))
  rownames(out) <- c("par", "st_err", "t-val")
  colnames(out) <- nm_v
  out[1, ] <- par_v
  out[2, ] <- se_v
  out[3, ] <- par_v / se_v

  ## Efficiency at the COLS parameters, using the same predictor the ML path
  ## uses FOR THAT DISTRIBUTION.
  eps_c <- CF$residuals
  u_post <- .cols_u_posterior(model_name, eps_c, CF$sigma_u, CF$sigma_v)
  if (CF$sigma_u > 0) {
    exp_u_hat <- switch(model_name,
      "NHN" = ,
      "NE" = .te_battese_coelli(u_post$mu_star, u_post$sigma_star),
      "NG" = {
        ## The same parabolic-cylinder form the ML branch uses, at the moment
        ## estimates.
        zg <- eps_c / CF$sigma_v + CF$sigma_v / CF$sigma_u
        mg <- unname(CF$extra[["mu"]])
        pmin(pmax(exp(.log_pcf_scaled_ratio(-mg, zg, CF$sigma_v)), 0), 1)
      },
      ## Carree's u is DISCRETE, so its posterior is a finite sum rather than
      ## an integral.
      "NB" = {
        nb <- max(1L, as.integer(round(unname(CF$extra[["n_bin"]]))))
        pb <- unname(CF$extra[["p_bin"]])
        j <- 0:nb
        lw <- outer(eps_c, j, function(e, jj) {
          stats::dbinom(jj, nb, pb, log = TRUE) +
            stats::dnorm(e + jj, 0, CF$sigma_v, log = TRUE)
        })
        W <- exp(lw - .log_row_sum_exp(lw))
        pmin(pmax(as.numeric(W %*% exp(-j)), 0), 1)
      },
      rep(NA_real_, length(eps_c))
    )
  } else {
    exp_u_hat <- rep(NA_real_, length(eps_c))
  }

  end_time <- .end_time(start_time)
  results <- list(
    t(out), NULL, end_time, NULL, model_name, formula, exp_u_hat,
    CF$wrong_skew, CF$moments, boot_mat, estimator,
    out["par", ], out["st_err", ], out["t-val", ], call
  )
  class(results) <- "sfareg"
  names(results) <- c(
    "out", "opt", "total_time", "start_v", "model_name", "formula",
    "exp_u_hat", "wrong_skew", "residual_moments", "cols_boot_draws",
    "estimator", "coefficients", "std.errors", "t.values", "call"
  )
  results$moments_inadmissible <- isTRUE(CF$wrong_skew) ||
    isTRUE(CF$ng_k4_bad) || isTRUE(CF$type_ii)
  results$inefdec <- isTRUE(inefdec)
  results$nobs <- length(Yc)
  if (CF$sigma_v > 0) results$u_posterior <- u_post
  results$ols_residuals <- .sfm_ols_residuals(Y, data_i_vars, inefdec_n)
  .sfa_keep_data(results, data_supplied)
}

## Moment-constrained maximum likelihood (Zhao and Parmeter 2022).
.sfm_cmle <- function(
  formula, model_name, maxit.bobyqa, maxit.optim, inefdec, verbose, call,
  data_supplied, inefdec_n, x_vars_vec, Y, data_i_vars
) {
  start_time <- .start_time()
  Xc <- as.matrix(data_i_vars)
  Yc <- inefdec_n * as.numeric(Y)
  icol <- match("(Intercept)", x_vars_vec)
  if (is.na(icol)) {
    .const <- which(apply(Xc, 2, function(z) length(unique(z)) == 1L))
    icol <- if (length(.const)) .const[[1]] else NA_integer_
  }
  MF <- .cmle_fit(Yc, Xc, model_name,
    intercept_col = icol,
    maxit.bobyqa = maxit.bobyqa, maxit.optim = maxit.optim, verbose = verbose
  )

  if (isTRUE(MF$boundary)) {
    warning("sfm(estimator = \"cmle\"): the fit sits on the edge of the ",
      "admissible set: the two moment constraints of Zhao and Parmeter ",
      "(2022) cannot both hold in the interior for these data, so one of ",
      "sigma_u, sigma_v is at its boundary. The constraints make this ",
      "outcome much rarer than under plain maximum likelihood but, as the ",
      "paper notes, they do not rule it out.",
      call. = FALSE
    )
  }

  ## Same orientation flip as the corrected-OLS branch above, and for the
  ## same reason: .cmle_fit() works on Yc, which is always production form.
  par_v <- c(MF$sigma_v, MF$sigma_u, inefdec_n * MF$beta)
  se_v <- c(MF$se_sigma_v, MF$se_sigma_u, MF$se_beta)
  nm_v <- c("sigv", "sigu", x_vars_vec)

  out <- matrix(NA_real_, nrow = 3, ncol = length(par_v))
  rownames(out) <- c("par", "st_err", "t-val")
  colnames(out) <- nm_v
  out[1, ] <- par_v
  out[2, ] <- se_v
  out[3, ] <- par_v / se_v

  ## Already production-oriented: the engine fits Yc = inefdec_n * Y (A107).
  eps_c <- MF$residuals
  u_post <- if (MF$sigma_v > 0) {
    .cols_u_posterior(model_name, eps_c, MF$sigma_u, MF$sigma_v)
  }
  exp_u_hat <- if (!is.null(u_post)) {
    .te_battese_coelli(u_post$mu_star, u_post$sigma_star)
  } else {
    rep(NA_real_, length(eps_c))
  }

  end_time <- .end_time(start_time)
  results <- list(
    t(out), list(value = -MF$loglik, convergence = 0L), end_time, NULL,
    model_name, formula, exp_u_hat, MF$boundary, MF$moments, "cmle",
    out["par", ], out["st_err", ], out["t-val", ], call
  )
  class(results) <- "sfareg"
  names(results) <- c(
    "out", "opt", "total_time", "start_v", "model_name", "formula",
    "exp_u_hat", "boundary", "residual_moments", "estimator",
    "coefficients", "std.errors", "t.values", "call"
  )
  results$inefdec <- isTRUE(inefdec)
  results$nobs <- length(Yc)
  results$u_posterior <- u_post
  results$ols_residuals <- .sfm_ols_residuals(Y, data_i_vars, inefdec_n)
  .sfa_keep_data(results, data_supplied)
}
