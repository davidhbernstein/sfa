## psfm("GTRE", estimator = "sml") and psfm("TRE") without `vhet`: simulated
## likelihood, or exact quadrature for "TRE".
.psfm_gtre <- function(
  formula, model_name, data, maxit.bobyqa, maxit.nlminb, maxit.psoptim,
  maxit.optim, individual, start_val, PSopt, optHessian, inefdec, Method,
  verbose, rand.psoptim, keep_objective, integration, derivatives, optimizer,
  call, .gh_quad, .torch_setup, .cs_coef, .ub, .uy, data_i_vars, DR2,
  inefdec_n, intercept, N, n_x_vars, start_v, x_vars_vec, Y, y_var
) {
  t <- DR2$t
  D1 <- DR2$d1
  D2 <- DR2$d2
  data_x <- DR2$data_x

  ## ---- stacked copies for the vectorized likelihood ---------------------
  ## Built once per fit from the same per-firm lists.
  .yv <- unlist(Y, use.names = FALSE)
  .Xall <- do.call(rbind, data_i_vars)
  .gid <- rep(seq_len(N), times = lengths(Y))
  ## Per-firm draws (row ii of D1/D2 is firm ii's block, gap J1), stacked to
  ## one row per OBSERVATION: a firm reuses its draws across its own periods.
  .H1 <- D1[.gid, , drop = FALSE]
  .H2 <- D2[.gid, , drop = FALSE]

  ## The per-firm simulated likelihood, evaluated for all firms at once with
  ## the per-firm arithmetic (.re_sim_logmean_stacked): the same numbers as
  ## one call per firm, without N trips through the interpreter.
  .first1 <- cumsum(c(1L, as.integer(t[-N])))
  .Ymat1 <- matrix(.yv, length(.yv), ncol(D1))
  fn_1_loop <- function(x, per_obs = FALSE) {
    GTRE <- model_name == "GTRE"
    x_x_vec <- if (GTRE) {
      x[5:as.numeric(n_x_vars +
        4)]
    } else {
      x[4:as.numeric(n_x_vars + 3)]
    }
    xb <- .per_firm_matvec(data_i_vars, x_x_vec)
    half <- function(e, clip) {
      e <- inefdec_n * (e - xb)
      .re_sim_logmean_stacked(e, x[1], x[2], .first1, t,
        floor = e * 0 + .Machine$double.xmin, clip = clip
      )
    }
    if (GTRE) {
      ## The draw and its reflection, averaged on the DENSITY scale: the
      ## mean of the logs is the geometric mean, a finite-R downward bias.
      hterm <- (x[4] * D2 * inefdec_n)[.gid, , drop = FALSE]
      a1 <- (x[3] * D1)[.gid, , drop = FALSE]
      prod_vec_n <- .log_mean_exp2(
        half(.Ymat1 - a1 + hterm, clip = TRUE),
        half(.Ymat1 - (-a1) + hterm, clip = FALSE)
      )
    } else {
      ## The draw term follows the orientation, so that a cost fit of -y is
      ## exactly the mirror of the production fit of y (A108): alpha is
      ## symmetric, but a finite set of draws is not.
      prod_vec_n <- half(.Ymat1 - (inefdec_n * x[3] * D1)[.gid, ,
        drop = FALSE
      ], clip = TRUE)
    }

    fn1_apply <- -prod_vec_n
    if (isTRUE(per_obs)) {
      return(-fn1_apply)
    }
    fn1_apply[is.nan(fn1_apply)] <- sqrt(.SFA_CONSTANTS$MAX_VALUE / length(x))
    fn1_apply[is.infinite(fn1_apply)] <- sqrt(.SFA_CONSTANTS$MAX_VALUE /
      length(x))

    sum(fn1_apply[is.finite(fn1_apply)])
  }

  ## Vectorized equivalent: one dnorm/pnorm pair over the whole stacked (n x
  ## R) matrix instead of N pairs over Ti x R blocks.
  fn_1_vec <- function(x, per_obs = FALSE) {
    x_x_vec <- if (model_name == "GTRE") {
      x[5:as.numeric(n_x_vars + 4)]
    } else {
      x[4:as.numeric(n_x_vars + 3)]
    }
    lam <- x[1]
    sig <- x[2]
    if (!is.finite(lam) || !is.finite(sig) || sig <= 0) {
      return(if (isTRUE(per_obs)) {
        rep(
          -sqrt(.SFA_CONSTANTS$MAX_VALUE),
          N
        )
      } else {
        sqrt(.SFA_CONSTANTS$MAX_VALUE)
      })
    }

    base <- .yv - as.vector(.Xall %*% x_x_vec)
    ## `base` is length n and the draw matrices are n x R, so adding them
    ## recycles down each column.
    c_pos <- if (model_name == "GTRE") {
      -x[3] * .H1 + x[4] * .H2 *
        inefdec_n
    } else {
      -inefdec_n * x[3] * .H1
    }
    ll <- .gtre_sim_logdens((base + c_pos) * inefdec_n, lam, sig, .gid, N)

    if (model_name == "GTRE") {
      ## Second half of the +/- r mixture.
      c_neg <- x[3] * .H1 + x[4] * .H2 * inefdec_n
      ll <- .log_mean_exp2(ll, .gtre_sim_logdens(
        (base + c_neg) * inefdec_n,
        lam, sig, .gid, N
      ))
    }
    if (isTRUE(per_obs)) {
      return(unname(ll))
    }
    ll[!is.finite(ll)] <- -sqrt(.SFA_CONSTANTS$MAX_VALUE / length(x))
    -sum(ll[is.finite(ll)])
  }

  ## torch: the same stacked likelihood as fn_1_vec, evaluated on the device
  ## chosen by .sim_torch_setup(). The draws are moved there once, here.
  if (!is.null(.torch_setup)) {
    .tprep <- .sim_torch_prep(
      .torch_setup, .yv, .Xall, .H1,
      if (model_name == "GTRE") .H2 else NULL, .gid, N
    )
    fn_1_torch <- function(x, per_obs = FALSE) {
      if (!all(is.finite(x)) || x[2] <= 0) {
        return(if (isTRUE(per_obs)) {
          rep(
            -sqrt(.SFA_CONSTANTS$MAX_VALUE),
            N
          )
        } else {
          sqrt(.SFA_CONSTANTS$MAX_VALUE)
        })
      }
      ll <- .gtre_sim_ll_torch(x, .tprep, model_name, inefdec_n, n_x_vars)
      if (isTRUE(per_obs)) {
        return(ll)
      }
      ll[!is.finite(ll)] <- -sqrt(.SFA_CONSTANTS$MAX_VALUE / length(x))
      -sum(ll)
    }
  }

  ## integration = "quadrature" (TRE only): the exact likelihood, the same
  ## integral as fn_1_vec without the draws.
  fn_1_quad <- if (is.null(.gh_quad)) {
    NULL
  } else {
    .tre_quad_objective(
      unpack = function(x) {
        list(
          beta = x[4:as.numeric(n_x_vars + 3)],
          lam = x[1], sig = x[2], sig_r = x[3]
        )
      },
      positive = 2L, y = .yv, X = .Xall, gid = .gid, N = N,
      inefdec_n = inefdec_n, gh = .gh_quad,
      bail = sqrt(.SFA_CONSTANTS$MAX_VALUE),
      cap = function(x) sqrt(.SFA_CONSTANTS$MAX_VALUE / length(x))
    )
  }

  fn_1 <- function(x, per_obs = FALSE) {
    if (!is.null(.gh_quad)) {
      return(fn_1_quad(x, per_obs))
    }
    if (!is.null(.torch_setup)) {
      return(fn_1_torch(x, per_obs))
    }
    if (isTRUE(getOption("sfa.gtre_vectorized", FALSE))) {
      fn_1_vec(
        x,
        per_obs
      )
    } else {
      fn_1_loop(x, per_obs)
    }
  }

  ## Before the search: this also refuses a `start_val` of the wrong length.
  out <- matrix(0, nrow = 3, ncol = length(start_v))
  rownames(out) <- c("par", "st_err", "t-val")
  .out_cols(out) <- if (model_name == "GTRE") {
    c("lambda", "sigma", "sigr", "sigh", colnames(data_x))
  } else {
    c("lambda", "sigma", "sigr", colnames(data_x))
  }

  fn_1 <- .with_units(fn_1, c(
    1, rep(.uy, if (model_name == "GTRE") 3 else 2),
    .ub
  ))
  start_time <- .start_time()

  ## ---- phased start: efficiency block first.
  if (isTRUE(getOption("sfa.phased_start", FALSE))) {
    ## Efficiency block, then the frontier intercept: for GTRE the layout is
    ## (lambda, sigma, sigma_r, sigma_h, beta_0, x...).
    .eff_idx <- if (model_name == "GTRE") 1:4 else 1:3
    .int_idx <- if (isTRUE(intercept == 1)) max(.eff_idx) + 1L else NULL
    start_v <- .phased_start(
      fn = fn_1, start_v = start_v, idx = .eff_idx,
      int_idx = .int_idx, lower = .SFA_CONSTANTS$MIN_POSITIVE,
      grid = c(0.5, 0.75, 1.5, 2), verbose = verbose
    )
  }

  ## Exact gradient and Hessian of fn_1 by autograd (derivatives =
  ## "autograd").
  .ad <- if (identical(derivatives, "autograd")) {
    .sim_torch_autograd(.tprep, model_name, inefdec_n, n_x_vars)
  } else {
    NULL
  }
  .newton <- NULL

  if (identical(optimizer, "newton")) {
    ## Multistart Newton in place of the three-stage pipeline. Only the
    ## scales are bounded (at the same floor as .lower_start()).
    .k0 <- if (model_name == "GTRE") 4L else 3L
    .lo <- c(rep(.0000001, .k0), rep(-Inf, length(start_v) - .k0))
    .newton <- .sfa_newton_multistart(fn_1, .ad$gr, .ad$he,
      starts = .sfa_newton_starts_panel(start_v, model_name),
      lower = .lo, maxit = maxit.nlminb, optHessian = optHessian
    )
    if (is.null(.newton)) {
      stop("optimizer = \"newton\": no starting point gave a finite ",
        "objective. ",
        "Try optimizer = \"pipeline\" (the default).",
        call. = FALSE
      )
    }
    opt <- .newton$opt
    end_time <- .end_time(start_time)
  } else {
    .run_pipe <- function(sv) {
      lower_start <- .lower_start(sv, model_name,
        width = .SFA_CONSTANTS$BOX_BOBYQA_GTRE
      )
      opt_bobyqa <- .opt_bobyqa(
        fn = fn_1, start_v = sv,
        lower_bobyqa = lower_start$lower1, maxit.bobyqa = maxit.bobyqa,
        bob_tf = TRUE, verbose = verbose
      )
      sv <- opt_bobyqa$start_v

      lower_start <- .lower_start(sv, model_name,
        width = .SFA_CONSTANTS$BOX_PANEL
      )
      opt_psoptim <- .opt_psoptim(
        fn = fn_1, start_v = sv, lower_psoptim = lower_start$lower1,
        rand.psoptim = rand.psoptim, upper_psoptim = lower_start$upper1,
        maxit.psoptim, psopt_tf = PSopt,
        verbose = verbose
      )
      sv <- opt_psoptim$start_v

      lower_start <- .lower_start(sv, model_name,
        width = .SFA_CONSTANTS$BOX_FINAL
      )
      opt_optim <- .opt_optim(
        fn = fn_1, start_v = sv, lower_optim = lower_start$lower1,
        upper_optim = lower_start$upper1_open,
        maxit.optim = maxit.optim, opt.TF = optHessian, method = Method,
        optHessian = optHessian, verbose = verbose,
        gr = .ad$gr, hess_fn = .ad$he
      )
      opt <- opt_optim$opt
      if (optHessian == FALSE && PSopt == FALSE) {
        opt <-
          .as_optim(opt_bobyqa$bob1)
      }
      if (optHessian == FALSE && PSopt == TRUE) opt <- opt_psoptim$opt00
      list(
        opt = opt, start_v = opt_optim$start_v,
        start_feval = opt_optim$start_feval
      )
    }
    start0 <- start_v
    .fit <- .run_pipe(start_v)
    ## Below the nested NHN fit: rerun from it (#284).
    if (!is.null(.cs_coef) && model_name %in% c("TRE", "GTRE")) {
      .k <- if (model_name == "GTRE") 2L else 1L
      .mk <- function(s) c(.cs_coef[1:2], s, .cs_coef[-(1:2)])
      .rn <- .cs_nested_restart(.fit$opt, fn_1, .run_pipe,
        probe = .mk(rep(.SFA_CONSTANTS$MIN_POSITIVE, .k)),
        starts = list(
          .mk(abs(start0[2L + seq_len(.k)])),
          .mk(rep(0.1 * .cs_coef[2] / sqrt(1 + .cs_coef[1]^2), .k))
        )
      )
      if (!is.null(.rn)) .fit <- .rn
    }
    ## TRE's sigma_r (layout lambda, sigma, sigr, ...) collapsed to 0: restart
    ## off the boundary (A113). GTRE's two persistent scales are left alone.
    if (model_name == "TRE" && isFALSE(is.numeric(start_val))) {
      .rs <- .tre_sigr_restart(.fit$opt, fn_1, .run_pipe,
        idx = 3L, ref = abs(.fit$opt$par[2]),
        cands = c(
          abs(start0[3]), 0.5 * abs(.fit$opt$par[2]),
          abs(.fit$opt$par[2])
        )
      )
      if (!is.null(.rs)) .fit <- .rs
    }
    opt <- .fit$opt
    start_v <- .fit$start_v

    end_time <- .end_time(start_time)
  }
  ## A single-precision evaluator finds the optimum, but its rounding error.
  if (!is.null(.torch_setup) && identical(
    .torch_setup$dtype_name,
    "float32"
  )) {
    opt$value <- fn_1_vec(opt$par)
    if (isTRUE(optHessian)) {
      .h64 <- tryCatch(stats::optimHess(opt$par, fn_1_vec),
        error = function(e) NULL
      )
      opt$hessian <- if (is.null(.h64) || !all(is.finite(.h64))) {
        matrix(NA_real_, length(opt$par), length(opt$par))
      } else {
        .h64
      }
    }
  }

  .ft <- .psfm_fill_out(out, opt, optHessian, model_name,
    unusable = .hessian_unusable(opt$hessian),
    ## layout (lambda, sigma, sigr, sigh, ...)
    ## TRE's sigr too: it got a standard error on its bound (#272).
    collapsed = 2L + which(vapply(
      opt$par[if (model_name == "GTRE") 3:4 else 3L],
      function(s) isTRUE(.panel_scale_at_bound(s, opt$par[2])), logical(1)
    ))
  )
  out <- .ft$out
  .sm <- .ft$sm
  .se_at_bound <- .ft$se_at_bound

  ## TE Measurements : GTRE
  if (model_name == "GTRE") {
    beta <- opt$par[-c(1:4)]
    lamb <- opt$par[1]
    sig <- opt$par[2]
    sig_u <- (lamb * sig) / sqrt(1 + lamb^2)
    sig_v <- sig_u / lamb
    sig_r <- opt$par[3]
    sig_h <- opt$par[4]

    ## Residuals per firm, production-oriented and NOT clamped: e_it =
    ## alpha_i - h_i + v_it - u_it is positive for a sizeable share of
    ## observations under the model itself (A95).
    e_i <- as.list(rep(0, N))
    for (i in seq_len(N)) {
      e_i[[i]] <- inefdec_n * (Y[[i]] - rowSums(t(t(data_i_vars[[i]]) *
        beta)))
    }
    .te <- .gtre_csn_te(e_i, t, sig_u, sig_v, sig_r, sig_h)
    H <- .te$H
    U <- .te$U
  }
  ## TE Measurements : TRE
  if (model_name == "TRE") {
    beta <- opt$par[-c(1:3)]
    lamb <- opt$par[1]
    sig <- opt$par[2]
    sig_u <- (lamb * sig) / sqrt(1 + lamb^2)
    sig_v <- sig_u / lamb

    sig_r <- opt$par[3]
    ## The TRE posterior, integrating over alpha_i (A96): not a plug-in
    ## firm mean with a clamp.
    eps_hat <- inefdec_n * (
      data[, y_var] - rowSums(t(t(data[, c(x_vars_vec)]) * beta))
    )
    .te <- .tre_posterior_te(eps_hat, data[, individual], sig_u, sig_v, sig_r)
    U <- .te$U
    u_hat <- .te$u
  }

  results <- .psfm_re_results(out, opt, data, end_time, start_v, model_name,
    formula,
    U = U, H = if (model_name == "GTRE") H else NULL, call = call
  )
  results$inefdec <- isTRUE(inefdec)
  # E[u_it | e_i], same posterior as U
  if (model_name == "TRE") results$u_hat <- u_hat
  if (!is.null(.sm)) results$se_unresolved <- .sm
  if (!is.null(.se_at_bound)) results$se_at_bound <- .se_at_bound

  ## A persistent scale on the zero boundary. Reported, not suppressed: it is
  ## frequently the correct MLE rather than a failure -- see
  ## .panel_scale_at_bound() for the measurement behind that claim.
  if (model_name == "GTRE") {
    .pv <- out["par", ]
    .ref <- tryCatch(unname(.pv[["sigma"]]), error = function(e) NA_real_)
    .sh <- tryCatch(unname(.pv[["sigh"]]), error = function(e) NA_real_)
    .sr <- tryCatch(unname(.pv[["sigr"]]), error = function(e) NA_real_)
    results <- .report_panel_boundary(results, model_name, .sh, .sr, .ref)
  }

  ## Retained so sfa_diagnostics() can profile the likelihood after the fact,
  ## and so the simulated log-likelihood can be evaluated at parameter values
  ## other than the optimum -- which is what a profile in sigh needs.
  if (isTRUE(keep_objective)) results$objective <- fn_1
  if (isTRUE(keep_objective)) results$n_units <- N
  ## Which evaluator produced the fit, so a single-precision GPU fit is
  ## never mistaken for a double-precision one.
  results$sim_backend <- if (is.null(.torch_setup)) {
    list(backend = "R", device = "cpu", dtype = "float64")
  } else {
    list(
      backend = "torch", device = .torch_setup$device,
      dtype = .torch_setup$dtype_name
    )
  }
  if (model_name == "TRE") results$integration <- integration
  results$derivatives <- derivatives
  results$optimizer <- optimizer
  if (!is.null(.newton)) {
    results$newton <- list(
      starts = .newton$starts, chosen = .newton$chosen,
      start_points = .newton$start_points
    )
  }

  results
}

## TRE with `vhet`: the exact likelihood with sigma_v per observation (#184).
## Layout (sigu, Zv block, sigr, beta), the Zv block on log(sigma_v^2) as in
## "FD".
.psfm_tre_vhet <- function(
  formula, model_name, data, maxit.bobyqa, maxit.psoptim, maxit.optim,
  individual, start_val, PSopt, optHessian, inefdec, Method, verbose,
  rand.psoptim, keep_objective, vhet, integration, call, .gh_quad, .ub, .uy,
  data_x, inefdec_n, N, n_x_vars, start_v, x_vars_vec, y_var
) {
  Zv <- .het_design(vhet, data, "vhet", caller = "psfm")
  nzv <- ncol(Zv)
  .yt <- as.numeric(data[, y_var])
  .Xt <- as.matrix(data[, x_vars_vec, drop = FALSE])
  .idt <- data[, individual]
  .gt <- match(.idt, unique(.idt))
  .sv_of <- function(d) {
    sqrt(exp(pmin(
      as.numeric(Zv %*% d),
      .SFA_CONSTANTS$EXP_CLIP_UPPER
    )))
  }
  .bi <- nzv + 2L + seq_len(n_x_vars)
  if (isTRUE(is.numeric(start_val))) {
    start_v <- start_val
  } else {
    .su0 <- start_v[1] * start_v[2] / sqrt(1 + start_v[1]^2)
    start_v <- unname(c(
      .su0, .het_block_start(Zv, .su0 / start_v[1], "var"), start_v[3],
      start_v[-(1:3)]
    ))
  }
  if (length(start_v) != 2L + nzv + n_x_vars) {
    stop("psfm(): `start_val` for \"TRE\" with `vhet` needs ",
      2L + nzv + n_x_vars,
      " values (sigu, the ", nzv, " Zv coefficients, sigr, then the ",
      "frontier), not ",
      length(start_v), ".",
      call. = FALSE
    )
  }
  out <- matrix(0, nrow = 3, ncol = length(start_v))
  rownames(out) <- c("par", "st_err", "t-val")
  .out_cols(out) <- c(
    "sigu", paste0("Zv.", colnames(Zv)), "sigr",
    colnames(data_x)
  )

  fn <- .tre_quad_objective(
    unpack = function(x) {
      sv <- .sv_of(x[1L + seq_len(nzv)])
      list(
        beta = x[.bi], lam = x[1] / sv, sig = sqrt(x[1]^2 + sv^2),
        sig_r = x[nzv + 2L]
      )
    },
    positive = 1L, y = .yt, X = .Xt, gid = .gt, N = N, inefdec_n = inefdec_n,
    gh = .gh_quad,
    bail = sqrt(.SFA_CONSTANTS$MAX_VALUE),
    cap = function(x) sqrt(.SFA_CONSTANTS$MAX_VALUE / length(x))
  )
  fn <- .with_units(fn, c(.uy, .unit_z(Zv), .uy, .ub))
  .lo_fix <- c(
    .SFA_CONSTANTS$MIN_POSITIVE, rep(-Inf, nzv), .SFA_CONSTANTS$MIN_POSITIVE,
    rep(-Inf, n_x_vars)
  )
  .run_tre_v <- function(sv) {
    .sfa_staged_optimize(fn, sv,
      lower = .lo_fix,
      maxit.bobyqa = maxit.bobyqa, rand.psoptim = rand.psoptim,
      maxit.psoptim = maxit.psoptim, PSopt = PSopt, maxit.optim = maxit.optim,
      optHessian = optHessian, Method = Method, verbose = verbose
    )
  }
  start_time <- .start_time()
  start0 <- start_v
  stages <- .run_tre_v(start_v)
  ## sigma_r collapsed to 0: restart off the boundary (A113).
  if (isFALSE(is.numeric(start_val))) {
    .rs <- .tre_sigr_restart(stages$opt, fn, .run_tre_v,
      idx = nzv + 2L, ref = abs(stages$opt$par[1]),
      cands = c(
        abs(start0[nzv + 2L]), 0.5 * abs(stages$opt$par[1]),
        abs(stages$opt$par[1])
      )
    )
    if (!is.null(.rs)) stages <- .rs
  }
  opt <- stages$opt
  start_v <- stages$start_v
  end_time <- .end_time(start_time)

  .ft <- .psfm_fill_out(out, opt, optHessian, model_name,
    unusable = .hessian_unusable(opt$hessian),
    lower = .lo_fix, units = .units(fn, length(opt$par))
  )
  out <- .ft$out
  .sm <- .ft$sm

  ## The TRE posterior with each observation's own sigma_v.
  .sv_hat <- .sv_of(opt$par[1L + seq_len(nzv)])
  eps_hat <- inefdec_n * (.yt - as.vector(.Xt %*% opt$par[.bi]))
  .te <- .tre_posterior_te(
    eps_hat, .idt, opt$par[1], .sv_hat,
    opt$par[nzv + 2L]
  )

  results <- .psfm_re_results(out, opt, data, end_time, start_v, model_name,
    formula,
    U = .te$U, call = call
  )
  results$inefdec <- isTRUE(inefdec)
  results$u_hat <- .te$u
  results$vhet <- vhet
  results$sigma_v <- .sv_hat
  if (!is.null(.sm)) results$se_unresolved <- .sm
  if (!is.null(.ft$se_at_bound)) results$se_at_bound <- .ft$se_at_bound
  results$integration <- integration
  if (isTRUE(keep_objective)) {
    results$objective <- fn
    results$n_units <- N
  }
  results
}

## psfm("TRE_Z") without `vhet`: "TRE" with determinants of sigma_u.
.psfm_tre_z <- function(
  formula, model_name, data, maxit.bobyqa, maxit.psoptim, maxit.optim,
  individual, halton_num, start_val, PSopt, optHessian, inefdec, Method,
  verbose, rand.gtre, rand.psoptim, keep_objective, integration, call,
  sim_ctrl, .gh_quad, .cs_coef, .delta0, .ub, .uy, beta_0, beta_0_st,
  beta_hat, data_x, inefdec_n, N, n_x_vars, n_z_vars, sigma_r, sigma_v,
  start_v, x_vars_vec, y_var, z_vars
) {
  .Zu <- .make_var_design(data, z_vars)
  delta <- .delta0(.Zu, 2 * log(.uy))

  if (isTRUE(is.numeric(start_val))) {
    start_v <- start_val
  }
  if (isFALSE(is.numeric(start_val))) {
    start_v <- if (is.na(beta_0_st)) {
      unname(c(sigma_v, sigma_r, beta_hat, delta))
    } else {
      unname(c(sigma_v, sigma_r, beta_0, beta_hat, delta))
    }
  }

  out <- matrix(0, nrow = 3, ncol = length(start_v))
  rownames(out) <- c("par", "st_err", "t-val")
  .out_cols(out) <- c("sigv", "sigr", colnames(data_x), z_vars)

  FD <- .re_firm_data(data, individual, N, y_var, halton_num, rand.gtre,
    sim_ctrl,
    blocks = list(x = x_vars_vec, z = z_vars)
  )
  t <- FD$t
  Y <- FD$y
  D1 <- FD$d1
  data_i_vars <- FD$blocks$x
  data_z_vars <- FD$blocks$z

  ## Stacked copies, one row per observation; the likelihood is evaluated for
  ## all firms at once with the per-firm loop's arithmetic
  ## (.re_sim_logmean_stacked), so the same numbers.
  .gs <- rep(seq_len(N), times = t)
  .first_s <- cumsum(c(1L, as.integer(t[-N])))
  .Ys <- matrix(unlist(Y, use.names = FALSE), length(.gs), ncol(D1))

  fn <- function(x, per_obs = FALSE) {
    x_x_vec <- x[3:as.numeric(n_x_vars + 2)]
    z_z_vec <- x[(n_x_vars + 3):(n_x_vars + 2 + n_z_vars)]

    # orientation-equivariant (A108)
    e <- .Ys - (inefdec_n * x[2] * D1)[.gs, , drop = FALSE]
    e <- inefdec_n * (e - .per_firm_matvec(data_i_vars, x_x_vec))
    sigma_u_fun <- sqrt(exp(.per_firm_matvec(data_z_vars, z_z_vec)))
    fn1_apply <- -.re_sim_logmean_stacked(e, sigma_u_fun / x[1],
      sqrt(x[1]^2 + sigma_u_fun^2),
      .first_s, t,
      floor = .Machine$double.xmin
    )
    if (isTRUE(per_obs)) {
      return(-fn1_apply)
    }

    fn1_apply[which(fn1_apply == Inf)] <- (.SFA_CONSTANTS$MAX_VALUE)^.1
    fn1_apply[which(fn1_apply == -Inf)] <- -(.SFA_CONSTANTS$MAX_VALUE)^.1
    fn1_apply[!is.finite(fn1_apply)] <- .SFA_CONSTANTS$NONFINITE_PENALTY /
      length(fn1_apply)

    sum(fn1_apply)
  }

  ## integration = "quadrature": the exact likelihood, sigma_u per row.
  if (!is.null(.gh_quad)) {
    .yz <- unlist(lapply(FD$data_i, function(d) d[, y_var]))
    .Xz <- do.call(rbind, data_i_vars)
    .Zz <- do.call(rbind, data_z_vars)
    .gz <- rep(seq_len(N), times = t)
    fn <- .tre_quad_objective(
      unpack = function(x) {
        su <- sqrt(exp(as.vector(.Zz %*% x[(n_x_vars + 3):(n_x_vars + 2 +
          n_z_vars)])))
        list(
          beta = x[3:as.numeric(n_x_vars + 2)], lam = su / x[1],
          sig = sqrt(x[1]^2 + su^2), sig_r = x[2]
        )
      },
      positive = 1L, y = .yz, X = .Xz, gid = .gz, N = N,
      inefdec_n = inefdec_n, gh = .gh_quad,
      bail = (.SFA_CONSTANTS$MAX_VALUE)^.1,
      cap = function(x) (.SFA_CONSTANTS$MAX_VALUE)^.1
    )
  }

  start_time <- .start_time()

  fn <- .with_units(fn, c(.uy, .uy, .ub, .unit_z(.Zu)))
  ## sigma_v and sigma_r are floored here, not left at -Inf.
  .run_tre_z <- function(sv) {
    .sfa_staged_optimize(fn, sv,
      lower = .lo_z(sv),
      maxit.bobyqa = maxit.bobyqa, rand.psoptim = rand.psoptim,
      maxit.psoptim = maxit.psoptim, PSopt = PSopt, maxit.optim = maxit.optim,
      optHessian = optHessian, Method = Method, verbose = verbose
    )
  }
  start0 <- start_v
  stages <- .run_tre_z(start_v)
  ## Below the nested NHN_Z fit: rerun from it (#284).
  if (!is.null(.cs_coef)) {
    .mk <- function(s) c(.cs_coef[1], s, .cs_coef[-1])
    .rn <- .cs_nested_restart(stages$opt, fn, .run_tre_z,
      probe = .mk(.SFA_CONSTANTS$MIN_POSITIVE),
      starts = list(.mk(abs(start0[2])), .mk(0.1 * abs(.cs_coef[1])))
    )
    if (!is.null(.rn)) stages <- .rn
  }
  ## sigma_r collapsed to 0: restart off the boundary (A113).
  if (isFALSE(is.numeric(start_val))) {
    .rs <- .tre_sigr_restart(stages$opt, fn, .run_tre_z,
      idx = 2L, ref = abs(stages$opt$par[1]),
      cands = c(
        abs(start0[2]), 0.5 * abs(stages$opt$par[1]),
        abs(stages$opt$par[1])
      )
    )
    if (!is.null(.rs)) stages <- .rs
    ## sigma_v far below its start: a worse local maximum the search can
    ## end in (#280). Kept only if strictly better.
    .rv <- .tre_sigr_restart(stages$opt, fn, .run_tre_z,
      idx = 1L, ref = abs(start0[1]), cands = abs(start0[1]) * c(1, 0.5),
      rel_tol = 0.25
    )
    if (!is.null(.rv)) stages <- .rv
  }
  opt <- stages$opt
  start_v <- stages$start_v
  end_time <- .end_time(start_time)

  .ft <- .psfm_fill_out(out, opt, optHessian, model_name,
    unusable = .hessian_unusable(opt$hessian),
    lower = c(rep(.SFA_CONSTANTS$MIN_POSITIVE, 2), rep(
      -Inf,
      length(opt$par) - 2L
    )),
    units = .units(fn, length(opt$par))
  )
  out <- .ft$out
  .sm <- .ft$sm

  if (length(colnames(out)[which(colnames(out) == "(Intercept)")]) == 2) {
    colnames(out)[which(colnames(out) == "(Intercept)")] <- c(
      "(Intercept x)",
      "(Intercept u)"
    )
  }

  ## TE Measurements
  NX <- n_x_vars + 2
  NZ1 <- n_x_vars + 3
  NZ2 <- n_x_vars + n_z_vars + 2

  beta <- opt$par[c(3:NX)]
  delta <- opt$par[c(NZ1:NZ2)]

  sig_v <- opt$par[1]
  sig_u <- sqrt(exp((as.matrix(data.frame(data[, c(z_vars)]))) %*% delta))

  ## The TRE posterior, integrating over alpha_i (A97): the random effect
  ## is part of the residual, not inefficiency.
  eps_hat <- inefdec_n * (
    data[, y_var] -
      rowSums(t(t(data.frame(data[, c(x_vars_vec)])) * beta))
  )
  .te <- .tre_posterior_te(
    eps_hat, data[, individual], sig_u, sig_v,
    opt$par[2]
  )
  U <- .te$U
  u_hat <- .te$u

  ## Results
  results <- .psfm_re_results(out, opt, data, end_time, start_v, model_name,
    formula,
    U = U, call = call
  )
  results$inefdec <- isTRUE(inefdec)
  results$u_hat <- u_hat # E[u_it | e_i], same posterior as U
  ## Appended, not rebuilt: re-listing a long value vector against a
  ## long name vector to add one field is how a misalignment gets in.
  if (!is.null(.sm)) results$se_unresolved <- .sm
  if (!is.null(.ft$se_at_bound)) results$se_at_bound <- .ft$se_at_bound
  ## The variance-determinant block.
  results$z_spec <- .psfm_z_spec(data, z_vars, out["par", ], "halfnormal",
    anchor = 3L + n_x_vars
  )
  results$integration <- integration

  if (isTRUE(keep_objective)) results$objective <- fn
  if (isTRUE(keep_objective)) results$n_units <- N
  results
}

## TRE_Z with `vhet` (#184): layout (Zv block, sigr, beta, z), the Zv block in
## "TRE_Z"'s sigv slot, on log(sigma_v^2) like the z block.
.psfm_tre_z_vhet <- function(
  formula, model_name, data, maxit.bobyqa, maxit.psoptim, maxit.optim,
  individual, start_val, PSopt, optHessian, inefdec, Method, verbose,
  rand.psoptim, keep_objective, vhet, integration, call, .gh_quad, .delta0,
  .ub, .uy, beta_0, beta_0_st, beta_hat, data_x, inefdec_n, N, n_x_vars,
  n_z_vars, sigma_r, sigma_v, x_vars_vec, y_var, z_vars
) {
  .Zu <- .make_var_design(data, z_vars)
  Zv <- .het_design(vhet, data, "vhet", caller = "psfm")
  nzv <- ncol(Zv)
  .yt <- as.numeric(data[, y_var])
  .Xt <- as.matrix(data[, x_vars_vec, drop = FALSE])
  .Zt <- .Zu
  .idt <- data[, individual]
  .gt <- match(.idt, unique(.idt))
  .sv_of <- function(d) {
    sqrt(exp(pmin(
      as.numeric(Zv %*% d),
      .SFA_CONSTANTS$EXP_CLIP_UPPER
    )))
  }
  .ri <- nzv + 1L
  .bi <- nzv + 1L + seq_len(n_x_vars)
  .zi <- nzv + 1L + n_x_vars + seq_len(n_z_vars)
  if (isTRUE(is.numeric(start_val))) {
    start_v <- start_val
  } else {
    start_v <- unname(c(
      .het_block_start(Zv, sigma_v, "var"), sigma_r,
      if (!is.na(beta_0_st)) beta_0, beta_hat, .delta0(.Zu, 2 * log(.uy))
    ))
  }
  if (length(start_v) != 1L + nzv + n_x_vars + n_z_vars) {
    stop("psfm(): `start_val` for \"TRE_Z\" with `vhet` needs ",
      1L + nzv + n_x_vars + n_z_vars, " values (the ", nzv,
      " Zv coefficients, sigr, ",
      "the frontier, then the z block), not ", length(start_v), ".",
      call. = FALSE
    )
  }
  out <- matrix(0, nrow = 3, ncol = length(start_v))
  rownames(out) <- c("par", "st_err", "t-val")
  .out_cols(out) <- c(
    paste0("Zv.", colnames(Zv)), "sigr", colnames(data_x),
    z_vars
  )

  fn <- .tre_quad_objective(
    unpack = function(x) {
      sv <- .sv_of(x[seq_len(nzv)])
      su <- sqrt(exp(as.vector(.Zt %*% x[.zi])))
      list(
        beta = x[.bi], lam = su / sv, sig = sqrt(sv^2 + su^2),
        sig_r = x[.ri]
      )
    },
    positive = .ri, y = .yt, X = .Xt, gid = .gt, N = N, inefdec_n = inefdec_n,
    gh = .gh_quad,
    bail = (.SFA_CONSTANTS$MAX_VALUE)^.1,
    cap = function(x) (.SFA_CONSTANTS$MAX_VALUE)^.1
  )
  fn <- .with_units(fn, c(.unit_z(Zv), .uy, .ub, .unit_z(.Zu)))
  .lo_fix <- c(rep(-Inf, nzv), .SFA_CONSTANTS$MIN_POSITIVE, rep(
    -Inf,
    n_x_vars + n_z_vars
  ))
  .run_tre_zv <- function(sv) {
    .sfa_staged_optimize(fn, sv,
      lower = .lo_fix,
      maxit.bobyqa = maxit.bobyqa, rand.psoptim = rand.psoptim,
      maxit.psoptim = maxit.psoptim, PSopt = PSopt, maxit.optim = maxit.optim,
      optHessian = optHessian, Method = Method, verbose = verbose
    )
  }
  start_time <- .start_time()
  start0 <- start_v
  stages <- .run_tre_zv(start_v)
  ## sigma_r collapsed to 0: restart off the boundary (A113), against the
  ## median sigma_v.
  if (isFALSE(is.numeric(start_val))) {
    .svm <- stats::median(.sv_of(stages$opt$par[seq_len(nzv)]))
    .rs <- .tre_sigr_restart(stages$opt, fn, .run_tre_zv,
      idx = .ri, ref = .svm,
      cands = c(abs(start0[.ri]), 0.5 * .svm, .svm)
    )
    if (!is.null(.rs)) stages <- .rs
  }
  opt <- stages$opt
  start_v <- stages$start_v
  end_time <- .end_time(start_time)

  .ft <- .psfm_fill_out(out, opt, optHessian, model_name,
    unusable = .hessian_unusable(opt$hessian),
    lower = .lo_fix, units = .units(fn, length(opt$par))
  )
  out <- .ft$out
  .sm <- .ft$sm
  if (length(colnames(out)[which(colnames(out) == "(Intercept)")]) == 2) {
    colnames(out)[which(colnames(out) == "(Intercept)")] <- c(
      "(Intercept x)",
      "(Intercept u)"
    )
  }

  .sv_hat <- .sv_of(opt$par[seq_len(nzv)])
  .su_hat <- sqrt(exp(as.vector(.Zt %*% opt$par[.zi])))
  eps_hat <- inefdec_n * (.yt - as.vector(.Xt %*% opt$par[.bi]))
  .te <- .tre_posterior_te(eps_hat, .idt, .su_hat, .sv_hat, opt$par[.ri])

  results <- .psfm_re_results(out, opt, data, end_time, start_v, model_name,
    formula,
    U = .te$U, call = call
  )
  results$inefdec <- isTRUE(inefdec)
  results$u_hat <- .te$u
  results$vhet <- vhet
  results$sigma_v <- .sv_hat
  if (!is.null(.sm)) results$se_unresolved <- .sm
  if (!is.null(.ft$se_at_bound)) results$se_at_bound <- .ft$se_at_bound
  results$z_spec <- .psfm_z_spec(data, z_vars, out["par", ], "halfnormal",
    anchor = 2L + nzv + n_x_vars
  )
  results$integration <- integration
  if (isTRUE(keep_objective)) {
    results$objective <- fn
    results$n_units <- N
  }
  results
}
