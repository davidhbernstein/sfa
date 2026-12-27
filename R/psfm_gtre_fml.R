## psfm("GTRE", estimator = "fiml"): the closed-skew-normal likelihood.
.psfm_gtre_fml <- function(
  formula, model_name, data, maxit.bobyqa, maxit.nlminb, maxit.psoptim,
  maxit.optim, individual, start_val, PSopt, optHessian, inefdec, Method,
  verbose, rand.psoptim, keep_objective, call, .ub, .uy, alpha_hat, beta_0,
  beta_0_st, beta_hat, epsilon_hat, inefdec_n, intercept, N, sigma_h, sigma_r,
  sigma_u, sigma_v, x_vars_vec, y_var
) {
  ## Four-component GTRE by FULL information maximum likelihood, via the
  ## model's closed-skew-normal representation.
  start_time <- .start_time()

  ## The CSN derivation fixes T across firms (A, V and Sigma are built once
  ## at a single dimension).
  id_chr <- as.character(data[, individual])
  indiv <- unique(id_chr)
  gid <- match(id_chr, indiv)
  t_i <- as.numeric(table(gid))
  if (length(unique(t_i)) != 1L) {
    stop("psfm(model_name = \"GTRE_FML\") requires a balanced panel: the ",
      "closed-skew-normal representation is built at a single T. Found ",
      "T ranging from ", min(t_i), " to ", max(t_i), " after incomplete ",
      "rows are ",
      paste0(
        "dropped. Use model_name = \"GTRE\" with estimator = \"sml\" ",
        "(simulated ML), "
      ),
      "which handles unbalanced panels.",
      call. = FALSE
    )
  }
  BigT <- t_i[1]

  Xmat <- as.matrix(data[, setdiff(x_vars_vec, "(Intercept)"), drop = FALSE])
  Y_vec <- inefdec_n * as.numeric(data[, y_var])
  X_s <- inefdec_n * Xmat
  Kx <- ncol(Xmat)
  ## A frontier without an intercept ("- 1") has no intercept parameter: the
  ## likelihood is evaluated with it fixed at zero.
  has_int <- !isTRUE(intercept == 0)
  nb <- Kx + has_int

  ## Starting values. Two candidates are built and the better one is chosen
  ## by the likelihood itself, below, once like.fml exists.
  if (isTRUE(is.numeric(start_val))) {
    start_cands <- list(start_val)
  } else {
    b0_re <- if (is.na(beta_0)) mean(data[, y_var]) else unname(beta_0)
    cand_re <- unname(c(
      if (has_int) b0_re, beta_hat[seq_len(Kx)],
      max(sigma_r, 0.05 * .uy), max(sigma_v, 0.05 * .uy),
      max(sigma_h, 0.05 * .uy), max(sigma_u, 0.05 * .uy)
    ))

    cand_ts <- tryCatch(
      {
        ts <- .gtre_two_step(epsilon_hat, alpha_hat, beta_0_st, inefdec_n)
        b0 <- if (is.na(ts$beta_0)) mean(data[, y_var]) else unname(ts$beta_0)
        unname(c(
          if (has_int) b0, beta_hat[seq_len(Kx)],
          sqrt(max(ts$sigmaSq_hr * (1 - ts$gamma_hr), 2.5e-3 * .uy^2)),
          sqrt(max(ts$sigmaSq_uv * (1 - ts$gamma_uv), 2.5e-3 * .uy^2)),
          sqrt(max(ts$sigmaSq_hr * ts$gamma_hr, 2.5e-3 * .uy^2)),
          sqrt(max(ts$sigmaSq_uv * ts$gamma_uv, 2.5e-3 * .uy^2))
        ))
      },
      error = function(e) NULL
    )

    start_cands <- Filter(
      function(z) !is.null(z) && all(is.finite(z)),
      list(cand_re, cand_ts)
    )
    if (!length(start_cands)) start_cands <- list(cand_re)
  }
  start_cands <- lapply(start_cands, function(z) {
    z[!is.finite(z)] <- 0.1
    z
  })
  start_v <- start_cands[[1]]

  out <- matrix(0, nrow = 3, ncol = length(start_v))
  rownames(out) <- c("par", "st_err", "t-val")
  .out_cols(out) <- c(
    if (has_int) "(Intercept)", setdiff(x_vars_vec, "(Intercept)"),
    "sigr", "sigv", "sigh", "sigu"
  )

  ## The intercept is carried in the frontier's own orientation: the
  ## likelihood's residual is inefdec_n * (y - b0 - X b), so a cost fit
  ## reports the cost frontier's intercept, not its negative (A107).
  like_fml <- function(x, per_obs = FALSE) {
    if (!has_int) x <- c(0, x)
    x[1] <- inefdec_n * x[1]
    .csn_gtre_loglik(x,
      Y = Y_vec, X = X_s, gid = gid,
      ngroups = N, BigT = BigT,
      per_obs = per_obs
    )
  }

  like_fml <- .with_units(like_fml, c(
    if (isTRUE(intercept == 0)) c(.uy, .ub) else .ub, rep(.uy, 4)
  ))

  ## Pick between the random-effects and two-step starts on the likelihood
  ## itself.
  if (length(start_cands) > 1L) {
    .cand_obj <- vapply(
      start_cands,
      function(z) tryCatch(like_fml(z), error = function(e) Inf),
      numeric(1)
    )
    if (any(is.finite(.cand_obj))) {
      start_v <-
        start_cands[[which.min(.cand_obj)]]
    }
    fml_starts <- list(
      n_tried = length(start_cands),
      loglik = -.cand_obj,
      chosen = c("random-effects", "two-step")[which.min(.cand_obj)]
    )
  } else {
    fml_starts <- NULL
  }

  ## Phased start, as in the GTRE/TRE branch: the four variance components
  ## are the last four entries here (sigr, sigv, sigh, sigu).
  if (isTRUE(getOption("sfa.phased_start", FALSE))) {
    ## GTRE_FML layout is (beta_0, x..., sigr, sigv, sigh, sigu): variance
    ## block last, intercept first.
    .eff_idx_fml <- (length(start_v) - 3L):length(start_v)
    start_v <- .phased_start(
      fn = like_fml, start_v = start_v, idx = .eff_idx_fml,
      int_idx = if (has_int) 1L, lower = .SFA_CONSTANTS$MIN_POSITIVE,
      grid = c(0.5, 0.75, 1.5, 2), verbose = verbose
    )
  }

  lower_f <- c(rep(-Inf, nb), rep(.SFA_CONSTANTS$MIN_POSITIVE, 4))
  upper_f <- rep(Inf, length(start_v))
  start_v <- pmin(pmax(start_v, lower_f), upper_f)

  ## Deterministic likelihood, so a quasi-Newton method is well behaved
  ## here; bobyqa follows as a derivative-free safety net.
  opt_nlminb <- .opt_nlminb(
    fn = like_fml, start_v = start_v, lower_nlminb = lower_f,
    upper_nlminb = upper_f, maxit.nlminb = maxit.nlminb, nlminb_tf = TRUE,
    verbose = verbose
  )
  start_v <- opt_nlminb$start_v

  opt_bobyqa <- .opt_bobyqa(
    fn = like_fml, start_v = start_v, lower_bobyqa = lower_f,
    upper_bobyqa = upper_f, maxit.bobyqa = maxit.bobyqa,
    bob_tf = TRUE, verbose = verbose
  )
  start_v <- opt_bobyqa$start_v
  bob1 <- opt_bobyqa$bob1

  box <- .search_box(start_v, .SFA_CONSTANTS$BOX_PANEL, lower_f)
  opt_psoptim <- .opt_psoptim(
    fn = like_fml, start_v,
    lower_psoptim = box$lower, upper_psoptim = box$upper,
    rand.psoptim = rand.psoptim,
    maxit.psoptim = maxit.psoptim, psopt_tf = PSopt, verbose = verbose
  )
  start_v <- opt_psoptim$start_v
  opt00 <- opt_psoptim$opt00

  box <- .search_box(start_v, .SFA_CONSTANTS$BOX_PANEL, lower_f, upper_f,
    below = FALSE
  )
  opt_optim <- .opt_optim(
    fn = like_fml, start_v = start_v, lower_optim = box$lower,
    upper_optim = box$upper,
    maxit.optim = maxit.optim, opt.TF = optHessian, method = Method,
    optHessian = optHessian, verbose = verbose
  )
  start_v <- opt_optim$start_v
  opt <- opt_optim$opt

  ## Before the boundary check below, which reads opt$par.
  if (optHessian == FALSE && PSopt == FALSE) {
    opt <- .as_optim(bob1)
  }
  if (optHessian == FALSE && PSopt == TRUE) {
    opt <- opt00
  }

  ## L-BFGS-B can stop short on the sigr/sigh ridge; polish as sfm() does
  ## (A62). Not at a collapsed scale: there the decrement is the domain
  ## penalty's, and a re-differenced Hessian would report SEs that do not
  ## exist.
  stationarity <- NULL
  .scales <- opt$par[(length(opt$par) - 3L):length(opt$par)]
  ## Layout (sigr, sigv, sigh, sigu); the 1% rule is the one the reported
  ## flags use.
  .ref <- sqrt(.scales[4]^2 + .scales[2]^2)
  .scale_at_bound <- any(.scales - .SFA_CONSTANTS$MIN_POSITIVE <=
    1e-4 * abs(.scales) + 1e-4 * (abs(.scales) < sqrt(.Machine$double.eps /
      7e-7))) ||
    isTRUE(.panel_scale_at_bound(.scales[3], .ref)) ||
    isTRUE(.panel_scale_at_bound(.scales[1], .ref))
  if (optHessian == TRUE && !.scale_at_bound && !is.null(opt$hessian) &&
    all(is.finite(opt$hessian))) {
    .sp <- .stationarity_polish(like_fml, opt, lower_f)
    opt <- .sp$opt
    stationarity <- .sp$info
  }

  end_time <- .end_time(start_time)

  .ft <- .psfm_fill_out(out, opt, optHessian, model_name,
    unusable = .hessian_unusable(opt$hessian),
    ## the last four are (sigr, sigv, sigh, sigu)
    collapsed = length(opt$par) - 4L + c(1L, 3L)[c(
      isTRUE(.panel_scale_at_bound(.scales[1], .ref)),
      isTRUE(.panel_scale_at_bound(.scales[3], .ref))
    )]
  )
  out <- .ft$out
  .sm <- .ft$sm

  ## Transient (time-varying) and persistent (time-invariant) efficiency.
  np <- length(opt$par)
  sig_r <- opt$par[np - 3]
  sig_v <- opt$par[np - 2]
  sig_h <- opt$par[np - 1]
  sig_u <- opt$par[np]
  ## Already production-oriented: Y_vec and X_s carry inefdec_n (A107).
  b0_hat <- if (has_int) opt$par[1] else 0
  eps <- as.numeric(Y_vec - inefdec_n * b0_hat - X_s %*% opt$par[has_int +
    seq_len(Kx)])
  ## Both efficiencies from the closed-skew-normal posterior (Colombi et al.
  ## 2014).
  e_i <- split(eps, gid)
  .te <- .gtre_csn_te(e_i, rep(BigT, N), sig_u, sig_v, sig_r, sig_h)
  U <- .te$U
  H <- .te$H
  names(H) <- indiv

  results <- list(
    t(out), c(opt), end_time, start_v, U, H, model_name, formula, data,
    .out_row(out, "par"), .out_row(out, "st_err"), .out_row(out, "t-val"),
    call, fml_starts
  )
  class(results) <- "sfareg"
  names(results) <- c(
    "out", "opt", "total_time", "start_v", "U", "H", "model_name", "formula",
    "data",
    "coefficients", "std.errors", "t.values", "call", "start_search"
  )
  results$inefdec <- isTRUE(inefdec)
  ## Appended, not rebuilt: re-listing a long value vector against a
  ## long name vector to add one field is how a misalignment gets in.
  if (!is.null(.sm)) results$se_unresolved <- .sm
  if (!is.null(.ft$se_at_bound)) results$se_at_bound <- .ft$se_at_bound
  if (!is.null(stationarity)) results$stationarity <- stationarity

  ## Same persistent-boundary check as the "sml" branch above. It matters
  ## MORE here, because this is the estimator psfm(model_name = "GTRE")
  ## reaches by default.
  results <- .report_panel_boundary(
    results, model_name, sig_h, sig_r, sqrt(sig_u^2 + sig_v^2)
  )
  if (isTRUE(keep_objective)) {
    results$objective <- like_fml
    results$n_units <- N
  }
  results
}
