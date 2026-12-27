## The fitted object, with its bound and convergence reports.
.sfm_results <- function(
  formula, model_name, data, optHessian, inefdec, robust, c_mlqe, eta, alpha,
  z_link, keep_objective, integration, corner, call, data_supplied, .z_sigma,
  .wts, inefdec_n, n_x_vars, n_z_vars, z_vars, out, start_v, Zsh, i_sh, Y,
  data_i_vars, end_time, exp_u_hat, u_post, like_fn, thn_starts, ng_starts,
  opt, .corner_adopted, stationarity, .corner_info, .su_of, .se_bound,
  vcov_robust, med_u_hat, u_hat, ntn_exp_limit, ntn_sigma_v_at_bound,
  thn_nu_unidentified, thn_sigma_u_at_bound, sd_exp_u_hat
) {
  ## NHN_Z/NE_Z/NR: sigma_v on its bound is the deterministic-frontier corner,
  ## where a polished Hessian still inverts to meaningless SEs (A63, A27).
  sigma_v_at_bound <- NA
  if (model_name %in% c("NHN_Z", "NE_Z", "NR")) {
    .su <- if (model_name == "NR") {
      opt$par[2]
    } else {
      .z_sigma(as.matrix(data.frame(subset(data, select = z_vars))) %*%
        opt$par[(n_x_vars + 2):(n_x_vars + n_z_vars + 1)])
    }
    sigma_v_at_bound <- .sigma_v_corner(opt$par[1], stats::median(.su))
    if (sigma_v_at_bound) {
      out[2:3, ] <- NA_real_
      .warn_sigma_v_corner(model_name, opt$par[1])
    }
  }

  if (model_name %in% c("NHN")) {
    robust_c_report <- if (robust == "mle") {
      NA_real_
    } else {
      switch(robust,
        mlqe = c_mlqe,
        psi = eta,
        mdpd = alpha
      )
    }
    results <- list(
      t(out), c(opt), end_time, start_v, model_name, formula, exp_u_hat,
      med_u_hat,
      out["par", ], out["st_err", ], out["t-val", ], call, robust,
      robust_c_report
    )
    class(results) <- "sfareg"
    names(results) <- c(
      "out", "opt", "total_time", "start_v", "model_name", "formula",
      "exp_u_hat", "med_u_hat",
      "coefficients", "std.errors", "t.values", "call", "robust", "robust_c"
    )
    results$inefdec <- isTRUE(inefdec)
  }

  if (model_name %in% c("NHN_Z", "NR", "NNAK")) {
    results <- list(
      t(out), c(opt), end_time, start_v, model_name, formula, exp_u_hat,
      out["par", ], out["st_err", ], out["t-val", ], call
    )
    class(results) <- "sfareg"
    names(results) <- c(
      "out", "opt", "total_time", "start_v", "model_name", "formula",
      "exp_u_hat",
      "coefficients", "std.errors", "t.values", "call"
    )
    results$inefdec <- isTRUE(inefdec)
    ## Appended, not rebuilt: NR alone of the three has a closed-form E[u | e]
    ## (A104).
    if (model_name == "NR") results$u_hat <- u_hat
  }

  ## NG additionally reports its starting-value search, which is what decides
  ## whether the fit lands at the optimum or in the sigma_u = 0 corner.
  if (model_name == "NG") {
    results <- list(
      t(out), c(opt), end_time, start_v, model_name, formula, exp_u_hat,
      ng_starts,
      out["par", ], out["st_err", ], out["t-val", ], call
    )
    class(results) <- "sfareg"
    names(results) <- c(
      "out", "opt", "total_time", "start_v", "model_name", "formula",
      "exp_u_hat", "ng_starts",
      "coefficients", "std.errors", "t.values", "call"
    )
    results$inefdec <- isTRUE(inefdec)
  }

  ## NE/NTN additionally return u_hat (the JLMS E[u|e] point predictor)
  ## alongside exp_u_hat.
  if (model_name %in% c(
    "NE", "NE_Z", "NTN", "NU", "NGE", "NLN", "NW", "TSL",
    "NGB2"
  )) {
    results <- list(
      t(out), c(opt), end_time, start_v, model_name, formula, exp_u_hat,
      u_hat,
      out["par", ], out["st_err", ], out["t-val", ], call
    )
    class(results) <- "sfareg"
    names(results) <- c(
      "out", "opt", "total_time", "start_v", "model_name", "formula",
      "exp_u_hat", "u_hat",
      "coefficients", "std.errors", "t.values", "call"
    )
    results$inefdec <- isTRUE(inefdec)
  }

  ## NTN additionally reports its sigma_v boundary flag.
  if (model_name == "NTN") {
    results$ntn_sigma_v_at_bound <- ntn_sigma_v_at_bound
    results$ntn_exponential_limit <- ntn_exp_limit
  }

  ## NLN and NW record how u was integrated out, which simulation_se() reads.
  if (model_name %in% c("NLN", "NW")) {
    results$integration <- integration
  }
  ## NW at its shape cap is on the no-maximum ridge (A91).
  if (model_name == "NW") {
    .k_hat <- unname(opt$par[3L])
    results$nw_on_ridge <- isTRUE(is.finite(.k_hat) && .k_hat > 0.99 *
      .NW_K_RIDGE)
    if (results$nw_on_ridge) {
      warning("sfm(model_name = \"NW\"): the Weibull shape k = ",
        signif(.k_hat, 4), " is at its upper limit of ", .NW_K_RIDGE,
        ". The ",
        paste0(
          "likelihood is still rising along a ridge where u is ",
          "nearly constant "
        ),
        "and the intercept absorbs it, so it has no finite maximum, and ",
        paste0(
          "sigma_u, the intercept and the efficiency scores are not ",
          "identified. "
        ),
        paste0(
          "Consider sfm(model_name = \"NHN\") or another ",
          "inefficiency distribution."
        ),
        call. = FALSE
      )
    }
  }

  ## tHN additionally reports the boundary flag and the multi-start
  ## diagnostic.
  if (model_name == "tHN") {
    results <- list(
      t(out), c(opt), end_time, start_v, model_name, formula, exp_u_hat,
      u_hat,
      thn_sigma_u_at_bound, thn_nu_unidentified, thn_starts,
      out["par", ], out["st_err", ], out["t-val", ], call
    )
    class(results) <- "sfareg"
    names(results) <- c(
      "out", "opt", "total_time", "start_v", "model_name", "formula",
      "exp_u_hat", "u_hat",
      "thn_sigma_u_at_bound", "thn_nu_unidentified", "thn_starts",
      "coefficients", "std.errors", "t.values", "call"
    )
    results$inefdec <- isTRUE(inefdec)
  }

  ## THT additionally reports sd_exp_u_hat, the standard deviation of
  ## exp(-u) given the residual (Tancredi 2002, section 2.2).
  if (model_name == "THT") {
    results <- list(
      t(out), c(opt), end_time, start_v, model_name, formula, exp_u_hat,
      u_hat, sd_exp_u_hat,
      out["par", ], out["st_err", ], out["t-val", ], call
    )
    class(results) <- "sfareg"
    names(results) <- c(
      "out", "opt", "total_time", "start_v", "model_name", "formula",
      "exp_u_hat", "u_hat", "sd_exp_u_hat",
      "coefficients", "std.errors", "t.values", "call"
    )
    results$inefdec <- isTRUE(inefdec)
  }

  ## Fallback for a model with no efficiency predictor (none at present).
  if (!(model_name %in% c(
    "NHN", "NHN_Z", "NR", "NG", "NNAK", "NE", "NE_Z",
    "NTN", "NU", "NGE", "NLN", "NW", "THT", "tHN", "TSL", "NGB2"
  ))) {
    results <- list(
      t(out), c(opt), end_time, start_v, model_name, formula,
      out["par", ], out["st_err", ], out["t-val", ], call
    )
    class(results) <- "sfareg"
    names(results) <- c(
      "out", "opt", "total_time", "start_v", "model_name", "formula",
      "coefficients", "std.errors", "t.values", "call"
    )
    results$inefdec <- isTRUE(inefdec)
  }

  ## Rows actually used, which is not the row count of the supplied `data`
  ## once data_proc2() has dropped incomplete cases; nobs() feeds BIC().
  results$nobs <- length(as.numeric(Y))
  if (!is.null(vcov_robust)) results$vcov_robust <- vcov_robust

  ## The shape block's design, so meanefficiency() can rebuild each
  ## observation's shape.
  if (length(i_sh)) {
    results$shape_spec <- list(Z = Zsh, delta = stats::setNames(
      opt$par[i_sh],
      colnames(Zsh)
    ))
  }

  ## Optionally retain the objective, so sfa_diagnostics() can profile the
  ## likelihood and difference it for a gradient after the fact.
  if (isTRUE(keep_objective) && exists("like_fn", inherits = FALSE)) {
    results$objective <- like_fn
  }
  ## The weights the objective multiplied in, so vcov(type = "bhhh") can
  ## form sum(w s s') from the weighted scores estfun() returns.
  if (!is.null(.wts)) results$weights <- .wts

  ## Appended here rather than threaded through each per-model list,
  ## which are built positionally and renamed separately.
  if (!is.null(u_post)) {
    results$u_posterior <- u_post
  }

  ## A one-sided scale on the zero boundary under wrong skew is a local
  ## maximum, usually but not always the MLE.
  pv <- out["par", ]
  scale_nm <- intersect(c("sigu", "lambda"), names(pv))
  ## The skew diagnostic is about the OLS residuals, exactly as the COLS path
  ## uses -- taking them from lm() avoids depending on how the fitted
  ## coefficient vector happens to be named for each model.
  ols_resid <- tryCatch(
    as.numeric(inefdec_n * stats::lm.fit(
      as.matrix(data_i_vars),
      as.numeric(Y)
    )$residuals),
    error = function(e) NULL
  )
  ## Kept so skewness_test() works on the residuals the fit actually saw,
  ## rather than re-deriving them from the recorded call -- which is exactly
  ## the fragility that made nobs() wrong.
  if (!is.null(ols_resid)) results$ols_residuals <- ols_resid
  if (length(scale_nm) && !is.null(ols_resid)) {
    ref <- if (identical(scale_nm[1], "lambda")) 1 else stats::sd(ols_resid)
    ## NLN's sigu is the sd of log(u); u collapses when E[u] does.
    .sc_hat <- if (identical(model_name, "NLN")) {
      exp(unname(pv[["mu"]]) + unname(pv[["sigu"]])^2 / 2)
    } else {
      unname(pv[[scale_nm[1]]])
    }
    ws <- .wrong_skew_boundary(ols_resid, .sc_hat, ref, model_name)
    results$wrong_skew <- ws$wrong_skew
    results$sigma_u_at_bound <- ws$at_bound
    results$residual_m3 <- ws$m3
    if (isTRUE(ws$wrong_skew) && isTRUE(ws$at_bound)) {
      .warn_wrong_skew_boundary(ws, model_name, scale_nm[1],
        cost = inefdec_n < 0
      )
    } else if (isFALSE(ws$wrong_skew) && isTRUE(ws$at_bound) &&
      !identical(model_name, "tHN")) {
      ## Correct skew means the boundary should NOT be the answer, so this
      ## is the suspect case. tHN excluded; notes/code_history/sfm.md (A60).
      .warn_boundary_correct_skew(ws, model_name, scale_nm[1],
        conv = tryCatch(as.integer(results$opt$convergence),
          error = function(e) NA_integer_
        ),
        cost = inefdec_n < 0
      )
    }
  }

  ## Appended after every results block, so no rebuild can drop it.
  if (model_name %in% c("NHN_Z", "NE_Z", "NR")) {
    results$sigma_v_at_bound <- sigma_v_at_bound
  }
  if (identical(corner, "always")) {
    results$corner <- if (!is.null(.corner_info)) {
      .corner_info
    } else {
      list(
        option = "always", interior_loglik = NA_real_,
        probe_loglik = NA_real_,
        corner_loglik = NA_real_, walked = FALSE, adopted = .corner_adopted,
        moved = FALSE, improved = FALSE
      )
    }
    ## Moved from an interior fit to the corner: reported as NR's corner is.
    if (isTRUE(results$corner$moved)) {
      .cl2 <- .sv_corner_layout(
        opt$par, model_name, as.matrix(data_i_vars),
        as.numeric(Y), inefdec_n, .su_of
      )
      .sv_hat <- if (.cl2$is_lam) {
        opt$par[2] / sqrt(1 + opt$par[1]^
          2)
      } else {
        opt$par[.cl2$i_sv]
      }
      results$sigma_v_at_bound <- TRUE
      results$out[, 2:3] <- NA_real_
      results$std.errors[] <- NA_real_
      results$t.values[] <- NA_real_
      .warn_sigma_v_corner(model_name, .sv_hat)
    }
  }

  ## Still not a maximum after the A62 polish, and no boundary flag explains
  ## it.
  .st <- stationarity
  if (!is.null(.st)) results$stationarity <- .st
  if (!is.null(.st) && is.finite(.st$decrement) && abs(.st$decrement) >
    1e-4 &&
    !(isTRUE(.st$polished) && isTRUE(abs(.st$decrement_after) <= 1e-4)) &&
    !isTRUE(results$sigma_u_at_bound) &&
    !isTRUE(results$ntn_sigma_v_at_bound) &&
    !isTRUE(results$sigma_v_at_bound) &&
    !isTRUE(results$thn_sigma_u_at_bound)) {
    .now <- if (isTRUE(.st$polished)) .st$decrement_after else .st$decrement
    ## A NEGATIVE decrement is not a gain: it says the reduced Hessian is
    ## indefinite, which is a stronger statement and gets its own wording.
    .dtxt <- if (!is.finite(.now)) {
      paste0(
        "the Newton decrement could not be evaluated at the polished ",
        "point (it was ", signif(abs(.st$decrement), 3), " before the polish)"
      )
    } else if (.now < 0) {
      paste0(
        "the Hessian over the coordinates clear of a bound is not ",
        "positive definite there (Newton decrement ", signif(.now, 3),
        "), so the point is a saddle rather than a maximum"
      )
    } else {
      paste0(
        "a Newton step from the returned point still predicts a gain of ",
        signif(abs(.now), 3)
      )
    }
    .btxt <- if (isTRUE(.st$n_at_bound > 0)) {
      paste0(
        " ", .st$n_at_bound, " parameter(s) sit on a lower bound and ",
        "were judged by the sign of a one-sided slope instead",
        if (isFALSE(.st$bound_ok)) ", which the fit fails" else "", "."
      )
    } else {
      ""
    }
    warning("sfm(model_name = \"", model_name, "\"): the optimizer stopped ",
      "at a ",
      "point that is not a maximum. ", if (isTRUE(.st$polished)) {
        paste0(
          "A polish gained ", signif(.st$gain, 3), " in log-likelihood but ",
          "did ",
          "not reach one"
        )
      } else {
        "A polish from it did not improve it"
      },
      "; ", .dtxt, ". The estimates and standard errors are not ",
      "those of an MLE.", .btxt, " Refit ",
      paste0(
        "from other starting values via `start_val`, and inspect ",
        "$stationarity."
      ),
      call. = FALSE
    )
  }

  ## A standard error lost with no boundary flag to explain it (A75, as A65).
  if (optHessian == TRUE &&
    !isTRUE(results$sigma_u_at_bound) &&
    !isTRUE(results$ntn_sigma_v_at_bound) &&
    !isTRUE(results$sigma_v_at_bound) &&
    !isTRUE(results$thn_sigma_u_at_bound) &&
    !.corner_adopted) {
    .se_chk <- out["st_err", ]
    .se_chk[.se_bound] <- 0
    .sm <- .se_missing_report(
      .se_chk, colnames(out), opt$hessian,
      paste0("sfm(model_name = \"", model_name, "\"): ")
    )
    if (!is.null(.sm)) {
      warning(.sm$message, call. = FALSE)
      results$se_unresolved <- .sm
    }
  }
  if (optHessian == TRUE && robust == "mle" && any(.se_bound) &&
    !.corner_adopted &&
    !isTRUE(results$sigma_v_at_bound) &&
    !isTRUE(results$ntn_sigma_v_at_bound)) {
    results$se_at_bound <- colnames(out)[.se_bound]
    warning("sfm(model_name = \"", model_name, "\"): ",
      paste(results$se_at_bound, collapse = ", "),
      if (model_name == "NGB2" && any(.se_bound[3:4])) {
        " is at a limit of its range, "
      } else {
        " lies on its lower bound, "
      },
      paste0(
        "so it has no standard error. The other standard errors are ",
        "conditional "
      ),
      "on it. Inspect $se_at_bound.",
      call. = FALSE
    )
  }

  ## The variance-determinant block, kept so marginal_effects() can report d
  ## E[u]/d z and d Var[u]/d z without re-deriving the design matrix from.
  if (model_name %in% c("NHN_Z", "NE_Z") && isTRUE(n_z_vars > 0)) {
    Zm <- tryCatch(as.matrix(data.frame(subset(data, select = z_vars))),
      error = function(e) NULL
    )
    ## data.frame() mangles names such as I(k^2); keep the formula's.
    if (!is.null(Zm) && ncol(Zm) == length(z_vars)) colnames(Zm) <- z_vars
    dl <- tryCatch(opt$par[(n_x_vars + 2):length(opt$par)],
      error = function(e) NULL
    )
    if (!is.null(Zm) && !is.null(dl) && ncol(Zm) == length(dl)) {
      names(dl) <- colnames(Zm)
      results$z_spec <- list(
        Z = Zm, delta = dl,
        ## Whichever scale this fit actually used, so marginal_effects()
        ## differentiates the right function.
        link = z_link,
        family = if (model_name == "NHN_Z") "halfnormal" else "exponential"
      )
    }
  }
  .sfa_keep_data(results, data_supplied)
}
