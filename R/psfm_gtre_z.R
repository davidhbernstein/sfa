## psfm("GTRE_Z"): the four-component model with determinants of both
## inefficiency scales, by simulated maximum likelihood.
.psfm_gtre_z <- function(
  formula, model_name, data, maxit.bobyqa, maxit.psoptim, maxit.optim,
  individual, halton_num, start_val, PSopt, optHessian, inefdec, Method,
  verbose, rand.gtre, rand.psoptim, OPG_calc, keep_objective, call, sim_ctrl,
  .cs_coef, .delta0, .ub, .uy, .Xu, beta_0, beta_0_st, beta_hat, exp_eta,
  inefdec_n, N, n_x_vars, sigma_h, sigma_r, sigma_u, sigma_v, x_vars_vec,
  y_var, z_vars, zp_vars
) {
  ## Default starting values for variance equations
  .Zu <- .make_var_design(data, z_vars)
  .Zp <- .make_var_design(data, zp_vars)

  ## Start from the decomposition's own scales, with the persistent term's
  ## mean in the intercept (#282).
  .user_start <- isTRUE(is.numeric(start_val))
  .s0 <- if (.user_start) {
    c(start_val[1:2], .uy, .uy)
  } else {
    c(sigma_v, sigma_r, sigma_u, sigma_h)
  }
  .s0 <- replace(.s0, !is.finite(.s0) | .s0 < 0, 0)
  .stot <- sqrt(sum(.s0^2))
  if (!(.stot > 0)) .stot <- .uy
  .s0 <- pmax(.s0, 0.05 * .stot)
  start_v <- if (.user_start) {
    start_val
  } else {
    unname(c(
      .s0[1:2], if (!is.na(beta_0_st)) beta_0 + exp_eta, beta_hat,
      .delta0(.Zu, 2 * log(.s0[3])), .delta0(.Zp, 2 * log(.s0[4]))
    ))
  }
  ## The size of a natural step in each parameter, for bobyqa.
  .zsc <- function(Z) {
    sd_z <- apply(as.matrix(Z), 2L, stats::sd)
    unname(ifelse(is.finite(sd_z) & sd_z > 0, 1 / sd_z, 1))
  }
  .xsd <- apply(as.matrix(.Xu), 2L, stats::sd)
  .xsd <- ifelse(is.finite(.xsd) & .xsd > 0, .xsd, 1)
  .step_scale <- unname(c(
    .s0[1:2], .stot / .xsd, .zsc(.Zu), .zsc(.Zp)
  ))

  ## Output label matrix
  out <- matrix(0, nrow = 3, ncol = length(start_v))
  rownames(out) <- c("par", "st_err", "t-val")
  .out_cols(out) <- c("sigv", "sigr", colnames(data[, x_vars_vec,
    drop = FALSE
  ]), z_vars, zp_vars)

  ## Draws and firm-level lists
  FD <- .re_firm_data(data, individual, N, y_var, halton_num, rand.gtre,
    sim_ctrl,
    blocks = list(x = x_vars_vec, z = z_vars, zp = zp_vars)
  )
  t <- FD$t
  Y <- FD$y
  D1 <- FD$d1
  D2 <- FD$d2
  data_i_vars <- FD$blocks$x
  data_z_vars <- FD$blocks$z
  data_zp_vars <- FD$blocks$zp

  n_z_vars <- length(z_vars)
  n_zp_vars <- length(zp_vars)
  ## A block that is only an intercept is a constant log variance. Anything
  ## else, a lone covariate written with -1 included, goes through its design
  ## column; testing n_z_vars > 1 alone treated that covariate as a constant.
  .z_const <- identical(as.character(z_vars), "(Intercept)")
  .zp_const <- identical(as.character(zp_vars), "(Intercept)")

  ## Stacked copies, one row per observation, built once per fit.
  .gz <- rep(seq_len(N), times = t)
  .yz <- unlist(Y, use.names = FALSE)
  .first <- cumsum(c(1L, as.integer(t[-N])))
  .rows_of <- lapply(
    seq_len(N),
    function(ii) .first[ii] + seq_len(t[ii]) - 1L
  )
  .Ymat <- matrix(.yz, length(.yz), ncol(D1))
  ## A firm with any non-finite variance predictor gets this contribution.
  .bail <- (.SFA_CONSTANTS$MAX_VALUE)^0.1
  .firm_any <- function(v) {
    rowsum(as.numeric(v), .gz, reorder = FALSE)[, 1] > 0
  }

  ## GTRE simulated negative log-likelihood, all firms at once. Same
  ## arithmetic, element for element, as the per-firm loop it replaced
  ## (.re_sim_logmean_stacked), so the same numbers.
  fn <- function(x, per_obs = FALSE) {
    beta_start <- 3
    beta_end <- beta_start + n_x_vars - 1

    delta_start <- beta_end + 1
    delta_end <- delta_start + n_z_vars - 1

    deltap_start <- delta_end + 1
    deltap_end <- deltap_start + n_zp_vars - 1

    beta <- x[beta_start:beta_end]
    delta <- x[delta_start:delta_end]
    delta_p <- x[deltap_start:deltap_end]

    ## Enforce positivity on sigma_v and sigma_r
    sig_v <- max(x[1], .SFA_CONSTANTS$MIN_POSITIVE)
    sig_r <- max(x[2], .SFA_CONSTANTS$MIN_POSITIVE)

    ## Bound the variance linear predictors before exponentiating.
    eta_bound <- 40
    bad <- logical(N)

    ## Persistent inefficiency scale: one per firm, the mean over its rows.
    if (!.zp_const) {
      eta_h <- .per_firm_matvec(data_zp_vars, delta_p)
      bad <- bad | .firm_any(!is.finite(eta_h))
      eta_h <- pmin(pmax(eta_h, -eta_bound), eta_bound)
      sh_row <- sqrt(exp(eta_h))
      sigma_h <- vapply(.rows_of, function(r) mean(sh_row[r]), numeric(1))
    } else {
      eta_h <- x[deltap_end]
      if (!is.finite(eta_h)) bad[] <- TRUE
      sigma_h <- sqrt(exp(pmin(pmax(eta_h, -eta_bound), eta_bound)))
    }

    ## Transient inefficiency scale: one per row.
    if (!.z_const) {
      eta_u <- .per_firm_matvec(data_z_vars, delta)
      bad <- bad | .firm_any(!is.finite(eta_u))
    } else {
      eta_u <- rep(x[delta_end], length(.gz))
      if (!is.finite(x[delta_end])) bad[] <- TRUE
    }
    sigma_u <- sqrt(exp(pmin(pmax(eta_u, -eta_bound), eta_bound)))

    ## epsilon_it draw by draw; the alpha draw term follows the orientation,
    ## as h's does, so a cost fit of -y mirrors the production fit (A108).
    E <- .Ymat - (inefdec_n * sig_r * D1)[.gz, , drop = FALSE] +
      (sigma_h * D2 * inefdec_n)[.gz, , drop = FALSE]
    E <- inefdec_n * (E - .per_firm_matvec(data_i_vars, beta))

    ll_vec <- -.re_sim_logmean_stacked(E, sigma_u / sig_v,
      sqrt(sig_v^2 + sigma_u^2),
      .first, t,
      floor = .Machine$double.xmin
    )
    ll_vec[bad] <- .bail
    if (isTRUE(per_obs)) {
      return(-ll_vec)
    }

    ll_vec[which(ll_vec == Inf)] <- .bail
    ll_vec[which(ll_vec == -Inf)] <- -.bail

    ll_vec[!is.finite(ll_vec)] <- .SFA_CONSTANTS$NONFINITE_PENALTY /
      length(ll_vec)
    sum(ll_vec)
  }

  ## Staged optimization for GTRE
  start_time <- .start_time()

  fn <- .with_units(fn, c(.uy, .uy, .ub, .unit_z(.Zu), .unit_z(.Zp)))
  .run_gtre_z <- function(sv) {
    .sfa_staged_optimize(fn, sv,
      lower = .lo_z(sv),
      maxit.bobyqa = maxit.bobyqa, rand.psoptim = rand.psoptim,
      maxit.psoptim = maxit.psoptim, PSopt = PSopt,
      maxit.optim = maxit.optim, optHessian = optHessian, Method = Method,
      verbose = verbose, scale = .step_scale
    )
  }
  start0 <- start_v
  stages <- .run_gtre_z(start_v)
  ## Restarts for sigr on 0, or sigma_v far below its start (#280, #282),
  ## each kept only if better.
  if (isFALSE(is.numeric(start_val))) {
    ## With sigr on 0 the persistent term has absorbed the firm effect, so
    ## raising sigr alone can slide back. Halve sigma_h^2 with it, and keep
    ## the persistent term's mean in the frontier intercept.
    .run_split <- function(z) {
      ih <- length(z) - ncol(as.matrix(.Zp)) + 1L
      sh <- sqrt(mean(exp(as.vector(as.matrix(.Zp) %*% z[ih:length(z)]))))
      z[ih] <- z[ih] - log(2)
      if (!is.na(beta_0_st)) {
        z[3] <- z[3] - inefdec_n * sqrt(2 / pi) * sh * (1 - sqrt(0.5))
      }
      .run_gtre_z(z)
    }
    .rs <- .tre_sigr_restart(stages$opt, fn, .run_split,
      idx = 2L, ref = abs(stages$opt$par[1]),
      cands = c(
        abs(start0[2]), 0.5 * abs(stages$opt$par[1]),
        abs(stages$opt$par[1])
      )
    )
    if (!is.null(.rs)) stages <- .rs
    .rv <- .tre_sigr_restart(stages$opt, fn, .run_gtre_z,
      idx = 1L, ref = abs(start0[1]), cands = abs(start0[1]) * c(1, 0.5),
      rel_tol = 0.25
    )
    if (!is.null(.rv)) stages <- .rv
    ## Below the nested NHN_Z fit (sigr = sigma_h = 0): rerun from it (#284).
    .ip <- match("(Intercept)", zp_vars)
    if (!is.null(.cs_coef) && !is.na(.ip) &&
      length(.cs_coef) + 1L + n_zp_vars == length(start0)) {
      .mkz <- function(sr, zp) c(.cs_coef[1], sr, .cs_coef[-1], zp)
      .zp0 <- replace(numeric(n_zp_vars), .ip, 2 * log(1e-3 * .uy))
      .rn <- .cs_nested_restart(stages$opt, fn, .run_gtre_z,
        probe = .mkz(.SFA_CONSTANTS$MIN_POSITIVE, .zp0),
        starts = list(
          .mkz(0.1 * abs(.cs_coef[1]), .zp0),
          .mkz(0.1 * abs(.cs_coef[1]), .zp0 / 2)
        )
      )
      if (!is.null(.rn)) stages <- .rn
    }
    ## There can be several maxima. Also run from both inefficiency scales at
    ## the total spread, which reaches some that the runs above miss (#309).
    ## Last, so the fit is never below theirs. Not .uy: that is 1 for most data,
    ## so the start would depend on y's units.
    .flat <- unname(c(
      .s0[1:2], if (!is.na(beta_0_st)) beta_0, beta_hat,
      .delta0(.Zu, 2 * log(.stot)), .delta0(.Zp, 2 * log(.stot))
    ))
    .alt <- tryCatch(.run_gtre_z(.flat), error = function(e) NULL)
    if (!is.null(.alt) &&
      isTRUE(fn(.alt$opt$par) < fn(stages$opt$par) - 1e-6)) {
      stages <- .alt
    }
  }
  ## The likelihood can be nearly flat in the sigma_h equation, where optim()
  ## stops up to 0.1 short of the maximum.
  opt <- .climb_fit(fn, stages$opt, .lo_z(stages$opt$par), optHessian)
  opt <- .polish_fit(fn, opt, .lo_z(opt$par), optHessian, tol = 1e-7)
  start_v <- stages$start_v
  end_time <- .end_time(start_time)

  ## Post-estimation technical efficiency: the closed-skew-normal posterior
  ## of the GTRE, with sigma_u per row and sigma_h per firm.
  beta <- opt$par[3:(n_x_vars + 2)]
  delta <- opt$par[(n_x_vars + 3):(n_x_vars + 2 + n_z_vars)]
  delta_p <- opt$par[(n_x_vars + n_z_vars + 3):(n_x_vars + n_z_vars + 2 +
    n_zp_vars)]
  id_obs <- rep(seq_len(N), t)

  eta_u <- as.numeric(.make_var_design(data, z_vars,
    rows = NULL,
    int_name = "int_u"
  ) %*% delta)
  ## Every row, not the firm's first: the likelihood sets sigma_h,i to the
  ## firm MEAN of sqrt(exp(zp_it'delta_h)), so the predictor must too (A101).
  eta_h <- as.numeric(.make_var_design(data, zp_vars,
    rows = NULL,
    int_name = "int_h"
  ) %*% delta_p)
  if (any(!is.finite(eta_u)) || any(!is.finite(eta_h))) {
    stop("psfm(model_name = \"GTRE_Z\"): non-finite variance linear ",
      "predictor. ",
      "Check Z*delta and Zp*delta_p.",
      call. = FALSE
    )
  }
  ## Bound before exponentiating to prevent numerical overflow.
  sd_of <- function(eta) sqrt(exp(pmin(pmax(eta, -40), 40)))
  sig_u_all <- pmax(sd_of(eta_u), 1e-8)
  sig_h_all <- pmax(as.numeric(tapply(sd_of(eta_h), id_obs, mean)), 1e-8)

  e_i <- Map(
    function(Yi, Xi) inefdec_n * (Yi - rowSums(t(t(Xi) * beta))), Y,
    data_i_vars
  )
  .te <- .gtre_csn_te(e_i, t,
    sig_u = unlist(split(sig_u_all, id_obs), use.names = FALSE),
    sig_v = max(opt$par[1], 1e-8), sig_r = max(opt$par[2], 1e-8),
    sig_h = sig_h_all, na_on_failure = TRUE
  )
  ## A firm whose posterior cannot be computed (gap A36) gets NA efficiencies
  ## rather than taking the whole fit down with it.
  if (length(.te$failed)) {
    warning(sprintf(paste0(
      "psfm(model_name = \"GTRE_Z\"): the efficiency posterior could not ",
      "be computed for firm(s) %s, so their U and H are NA. The parameter ",
      "estimates are unaffected."
    ), paste(.te$failed, collapse = ", ")), call. = FALSE)
  }
  U <- .te$U
  H <- .te$H

  .ft <- .psfm_fill_out(out, opt, optHessian, model_name,
    unusable = is.null(opt$hessian) || any(diag(opt$hessian) <= 0),
    ## layout (sigv, sigr, ...): sigr on its bound has no SE (#272).
    collapsed = if (isTRUE(.panel_scale_at_bound(opt$par[2], opt$par[1]))) {
      2L
    }
  )
  out <- .ft$out
  .sm <- .ft$sm

  ## Rename intercept labels if needed
  ## By block, so that two intercepts are told apart as well as three.
  .blk <- rep(c("", "", "x", "u", "h"), c(
    1L, 1L, n_x_vars, n_z_vars,
    n_zp_vars
  ))
  .int <- colnames(out) == "(Intercept)"
  if (sum(.int) > 1L) {
    colnames(out)[.int] <- paste0("(Intercept ", .blk[.int], ")")
  }

  ## OPG (outer product of gradients) standard errors

  out_opg <- out_sandwich <- NA

  if (OPG_calc == TRUE) {
    out_opg <- out_sandwich <- out
    ## Declared here so the sandwich block below can reuse the same meat
    ## without a second jacobian() call.
    OPG_meat <- NULL

    opg_se <- tryCatch(
      {
        ## Per-firm negative log-likelihood, non-finite values capped.
        fn_vec <- function(x) {
          ll_vec <- -fn(x, per_obs = TRUE)
          ll_vec[!is.finite(ll_vec)] <- (.SFA_CONSTANTS$MAX_VALUE)^0.1
          ll_vec
        }

        ## Score matrix: N x p, each row is per-firm gradient of the
        ## *negative* log-likelihood. Negate to get score contributions.
        score_mat <- -numDeriv::jacobian(func = fn_vec, x = opt$par)

        ## OPG meat and variance
        OPG_meat <- crossprod(score_mat) ## the score cross-product
        OPG_vcov <- tryCatch(
          solve(OPG_meat),
          error = function(e) {
            ## Fall back to pseudoinverse -- handles rank-deficient OPG meat
            warning("OPG matrix singular, using pseudoinverse ",
              "(Moore-Penrose). ",
              "Some SEs may be unreliable.",
              call. = FALSE
            )
            tryCatch(.ginv(OPG_meat), error = function(e2) NULL)
          }
        )

        if (is.null(OPG_vcov)) {
          warning("OPG matrix is singular; OPG standard errors set to NA.",
            call. = FALSE
          )
          rep(NA_real_, length(opt$par))
        } else {
          .sfa_se_from_var(diag(OPG_vcov))
        }
      },
      error = function(e) {
        warning("OPG SE computation failed: ", conditionMessage(e),
          ". OPG standard errors set to NA.",
          call. = FALSE
        )
        rep(NA_real_, length(opt$par))
      }
    )

    out_opg[2, ] <- opg_se
    out_opg[3, ] <- opt$par / opg_se
    colnames(out_opg) <- colnames(out)

    ## Sandwich SE: H^{-1} OPG H^{-1}  (only when Hessian is usable)
    ## Re-uses OPG_meat already computed above -- no second Jacobian call.
    sandwich_se <- tryCatch(
      {
        if (is.null(opt$hessian) || any(diag(opt$hessian) <= 0) ||
          all(is.na(opg_se))) {
          rep(NA_real_, length(opt$par))
        } else {
          H_inv <- tryCatch(.solve_hessian(opt$hessian),
            error = function(e) NULL
          )
          if (is.null(H_inv)) {
            rep(NA_real_, length(opt$par))
          } else {
            sw_vcov <- H_inv %*% OPG_meat %*% H_inv
            .sfa_se_from_var(diag(sw_vcov))
          }
        }
      },
      error = function(e) {
        warning("Sandwich SE computation failed: ", conditionMessage(e),
          ". Sandwich standard errors set to NA.",
          call. = FALSE
        )
        rep(NA_real_, length(opt$par))
      }
    )

    out_sandwich[2, ] <- sandwich_se
    out_sandwich[3, ] <- opt$par / sandwich_se
    colnames(out_sandwich) <- colnames(out)
  }

  results <- .psfm_re_results(out, opt, data, end_time, start_v, model_name,
    formula,
    U = U, H = H, call = call
  )
  if (!is.null(.ft$se_at_bound) && is.matrix(out_opg)) {
    out_opg[2:3, 2L] <- NA_real_
    out_sandwich[2:3, 2L] <- NA_real_
  }
  results$out_opg <- t(out_opg)
  results$out_sandwich <- t(out_sandwich)
  results$inefdec <- isTRUE(inefdec)
  if (!is.null(.sm)) results$se_unresolved <- .sm
  if (!is.null(.ft$se_at_bound)) results$se_at_bound <- .ft$se_at_bound

  ## Both determinant blocks.
  results$z_spec <- .psfm_z_spec(data, z_vars, results$out[, "par"],
    "halfnormal",
    anchor = 3L + n_x_vars
  )
  results$z_spec_h <- .psfm_z_spec(data, zp_vars, results$out[, "par"],
    "halfnormal",
    anchor = 3L + n_x_vars + n_z_vars
  )

  if (isTRUE(keep_objective)) results$objective <- fn
  if (isTRUE(keep_objective)) results$n_units <- N
  results
}
