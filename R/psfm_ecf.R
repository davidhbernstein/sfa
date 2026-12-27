## psfm("PL80"), "BC92", "K1990" and "K1990modified": error components with a
## time pattern on u.
.psfm_ecf <- function(
  formula, model_name, data, maxit.bobyqa, maxit.nlminb, maxit.psoptim,
  maxit.optim, individual, start_val, PSopt, optHessian, inefdec, Method,
  verbose, rand.psoptim, time, keep_objective, call, .uy, formula_x,
  inefdec_n, y_var
) {
  ## Time-invariant panel stochastic frontier (Pitt and Lee, 1980, JoE) and
  ## three time-decay generalizations of it.
  start_time <- .start_time()

  time_var <- if (is.null(time)) {
    ave(seq_len(nrow(data)), data[[individual]], FUN = seq_along)
  } else {
    ## data[[time]] can come back as a factor/pseries here.
    .panel_time_numeric(data[[time]])
  }
  ## Periods counted from 1 at the panel's first, so K1990's logistic path
  ## means the same for calendar years as for t = 1..T. BC92 and
  ## K1990modified use only differences of t and are unchanged by this.
  time_min_pl <- min(time_var)
  time_var <- time_var - time_min_pl + 1
  Tref_pl <- max(time_var)

  X_pl <- model.matrix(formula_x, data = data)
  y_pl <- as.numeric(data[[y_var]])
  K_pl <- ncol(X_pl)
  idx_by_firm <- split(seq_len(nrow(data)), data[[individual]], drop = TRUE)
  time_by_firm <- lapply(idx_by_firm, function(idx) time_var[idx])

  ## Number and names of this model's extra (decay) parameters beyond
  ## (sigma_v, sigma_u, beta).
  n_decay <- c(
    PL80 = 0L, BC92 = 1L, K1990 = 2L,
    K1990modified = 2L
  )[[model_name]]
  decay_names <- switch(model_name,
    PL80 = character(0),
    BC92 = "time",
    K1990 = c("b", "c"),
    K1990modified = c("d", "e")
  )

  like_pl <- function(x, per_obs = FALSE) {
    sigma_v <- x[1]
    sigma_u <- x[2]
    beta <- x[3:(2 + K_pl)]
    decay_par <- if (n_decay > 0) {
      x[(3 + K_pl):(2 + K_pl +
        n_decay)]
    } else {
      numeric(0)
    }

    ## The penalty has to keep its length when per-firm contributions are
    ## asked for: estfun() differences this, and a length-1 return next to a
    ## length-N one silently recycles into a nonsense score column.
    .bail <- function() {
      if (isTRUE(per_obs)) {
        rep(
          -1e12 / length(idx_by_firm),
          length(idx_by_firm)
        )
      } else {
        1e12
      }
    }

    if (!all(is.finite(c(
      sigma_v, sigma_u,
      decay_par
    ))) || sigma_v <= 0 || sigma_u <= 0) {
      return(.bail())
    }

    resid_all <- inefdec_n * (y_pl - as.vector(X_pl %*% beta))

    ll_i <- function(idx, t_i) {
      e_i <- resid_all[idx]
      Ti <- length(e_i)
      B_it <- .build_bit(model_name, t_i, Tref_pl, decay_par)
      SSE <- sum(e_i * e_i)
      S1 <- sum(B_it * e_i)
      S2 <- sum(B_it * B_it)
      denom <- pmax(
        S2 * sigma_u * sigma_u + sigma_v * sigma_v,
        .SFA_CONSTANTS$MIN_POSITIVE
      )
      z <- -sigma_u * S1 / (sigma_v * sqrt(denom))
      log(2) - (Ti / 2) * log(2 * pi) - (Ti - 1) * log(sigma_v) - 0.5 *
        log(denom) -
        SSE / (2 * sigma_v * sigma_v) + sigma_u * sigma_u * S1 * S1 / (2 *
          sigma_v * sigma_v * denom) +
        pnorm(z, log.p = TRUE)
    }
    ll_vec <- mapply(ll_i, idx_by_firm, time_by_firm)
    if (isTRUE(per_obs)) {
      ## Positive, full length, non-finite floored rather than dropped --
      ## the score matrix needs one row per firm in firm order.
      ll_vec[!is.finite(ll_vec)] <- -sqrt(.SFA_CONSTANTS$MAX_VALUE /
        length(ll_vec))
      return(unname(ll_vec))
    }
    ll_vec[!is.finite(ll_vec)] <- -.SFA_CONSTANTS$NONFINITE_PENALTY /
      length(ll_vec)
    -sum(ll_vec)
  }

  like_pl <- .with_units(like_pl, c(.uy, .uy, .unit_beta(X_pl, .uy), rep(
    1,
    n_decay
  )))

  ## Starting values: OLS beta, and the residual variance split evenly
  ## between sigma_u^2 and sigma_v^2.
  ols_pl <- lm.fit(X_pl, y_pl)
  resid_var <- max(
    mean((inefdec_n * ols_pl$residuals)^2),
    .SFA_CONSTANTS$MIN_POSITIVE
  )
  ## sigma_u starts ABOVE sigma_v rather than at an equal split of the
  ## residual variance.
  start_v <- c(
    sqrt(resid_var) / 2, sqrt(resid_var), unname(coef(ols_pl)),
    rep(0, n_decay)
  )
  n_par <- length(start_v)
  if (isTRUE(is.numeric(start_val))) {
    ## In the optimizer's layout: sigma_v, sigma_u, beta, then the decay.
    if (length(start_val) != n_par) {
      stop("psfm(model_name = \"", model_name, "\"): `start_val` needs ",
        n_par,
        " values (sigma_v, sigma_u, the ", K_pl, " frontier coefficients",
        if (n_decay) paste0(", ", paste(decay_names, collapse = ", ")),
        "), not ",
        length(start_val), ".",
        call. = FALSE
      )
    }
    start_v <- as.numeric(start_val)
  }

  lower_pl <- c(
    .SFA_CONSTANTS$MIN_POSITIVE, .SFA_CONSTANTS$MIN_POSITIVE,
    rep(-Inf, n_par - 2)
  )

  ## The four-stage search, from `sv` on objective `fn`.
  .run_pl <- function(fn, sv) {
    lo <- lower_pl[seq_along(sv)]
    sv <- .opt_nlminb(
      fn = fn, start_v = sv, lower_nlminb = lo,
      maxit.nlminb = maxit.nlminb, nlminb_tf = TRUE, verbose = verbose
    )$start_v
    opt_bobyqa <- .opt_bobyqa(
      fn = fn, start_v = sv, lower_bobyqa = lo,
      maxit.bobyqa = maxit.bobyqa, bob_tf = TRUE, verbose = verbose
    )
    sv <- opt_bobyqa$start_v
    box <- .search_box(sv, .SFA_CONSTANTS$BOX_PANEL, lo)
    opt_psoptim <- .opt_psoptim(
      fn = fn, sv, lower_psoptim = box$lower,
      rand.psoptim = rand.psoptim, upper_psoptim = box$upper,
      maxit.psoptim = maxit.psoptim,
      psopt_tf = PSopt, verbose = verbose
    )
    sv <- opt_psoptim$start_v
    opt_optim <- .opt_optim(
      fn = fn, start_v = sv, lower_optim = lo,
      upper_optim = rep(Inf, length(sv)),
      maxit.optim = maxit.optim, opt.TF = TRUE, method = Method,
      optHessian = optHessian, verbose = verbose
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
  .fit_pl <- .run_pl(like_pl, start_v)
  ## The decay models nest PL80 (B_it constant): fit it and rerun from it,
  ## keeping that fit only if better (#286).
  if (n_decay > 0 && !isTRUE(is.numeric(start_val))) {
    .null <- rep(0, n_decay)
    .b0 <- .build_bit(model_name, 1, Tref_pl, .null)
    .fn0 <- .with_units(
      function(x, ...) like_pl(c(x, .null), ...),
      .units(like_pl, n_par)[seq_len(n_par - n_decay)]
    )
    .p0 <- tryCatch(.run_pl(.fn0, start_v[seq_len(n_par - n_decay)]),
      error = function(e) NULL
    )
    if (!is.null(.p0)) {
      .q <- .p0$opt$par
      .s0 <- c(.q[1], .q[2] / .b0, .q[-(1:2)], .null)
      .f2 <- tryCatch(.run_pl(like_pl, .s0), error = function(e) NULL)
      if (!is.null(.f2) && isTRUE(like_pl(.f2$opt$par) <
        like_pl(.fit_pl$opt$par) - 1e-6)) {
        .fit_pl <- .f2
      }
    }
  }
  opt <- .fit_pl$opt
  start_v <- .fit_pl$start_v

  par_hat <- opt$par
  sigma_v_hat <- par_hat[1]
  sigma_u_hat <- par_hat[2]
  beta_hat_pl <- par_hat[3:(2 + K_pl)]
  decay_hat <- if (n_decay > 0) {
    par_hat[(3 + K_pl):(2 + K_pl +
      n_decay)]
  } else {
    numeric(0)
  }

  ## Delta-method Jacobian from the optimizer's own.
  par_names <- c(colnames(X_pl), "sigmaSq", "gamma", decay_names)
  reparam <- function(p) {
    sv <- p[1]
    su <- p[2]
    b <- p[3:(2 + K_pl)]
    dcy <- if (n_decay > 0) p[(3 + K_pl):(2 + K_pl + n_decay)] else NULL
    c(b, sv^2 + su^2, su^2 / (sv^2 + su^2), dcy)
  }
  out <- matrix(0, nrow = 3, ncol = length(par_names))
  rownames(out) <- c("par", "st_err", "t-val")
  .out_cols(out) <- par_names
  out[1, ] <- reparam(par_hat)

  ## Built here rather than inside the st_err branch below, because vcov()
  ## needs it too.
  jac_rep <- tryCatch(numDeriv::jacobian(reparam, par_hat),
    error = function(e) NULL
  )

  st_err <- if (.hessian_unusable(opt$hessian) || optHessian == FALSE) {
    rep(NA, length(par_names))
  } else {
    vc <- tryCatch(.solve_hessian(opt$hessian), error = function(e) NULL)
    if (is.null(jac_rep) || is.null(vc)) {
      rep(NA, length(par_names))
    } else {
      suppressWarnings(.sfa_se_from_var(diag(jac_rep %*% vc %*% t(jac_rep))))
    }
  }
  out[2, ] <- st_err
  out[3, ] <- out[1, ] / out[2, ]

  ## Per-observation predicted efficiency, E[exp(-B_it*u_i)|eps_i].
  resid_hat_all <- inefdec_n * (y_pl - as.vector(X_pl %*% beta_hat_pl))
  exp_u_hat <- rep(NA_real_, nrow(data))
  u_hat <- exp_u_hat
  for (nm in names(idx_by_firm)) {
    idx <- idx_by_firm[[nm]]
    t_i <- time_by_firm[[nm]]
    e_i <- resid_hat_all[idx]
    B_it <- .build_bit(model_name, t_i, Tref_pl, decay_hat)
    S1 <- sum(B_it * e_i)
    S2 <- sum(B_it * B_it)
    denom <- pmax(
      S2 * sigma_u_hat^2 + sigma_v_hat^2,
      .SFA_CONSTANTS$MIN_POSITIVE
    )
    sigma_star2 <- (sigma_v_hat^2 * sigma_u_hat^2) / denom
    sigma_star <- sqrt(sigma_star2)
    mu_star <- -sigma_star2 * S1 / sigma_v_hat^2
    exp_u_hat[idx] <- .te_battese_coelli(B_it * mu_star, B_it * sigma_star)
    u_hat[idx] <- .jlms_u(B_it * mu_star, B_it * sigma_star)
  }

  end_time <- .end_time(start_time)

  results <- list(
    t(out), opt, end_time, model_name, formula, data, exp_u_hat,
    .out_row(out, "par"), .out_row(out, "st_err"), .out_row(out, "t-val"),
    call
  )
  class(results) <- "sfareg"
  names(results) <- c(
    "out", "opt", "total_time", "model_name", "formula", "data", "exp_u_hat",
    "coefficients", "std.errors", "t.values", "call"
  )
  results$inefdec <- isTRUE(inefdec)
  results$u_hat <- u_hat ## E[B_it u_i | e_i] (#255)
  ## The row keeps frontier's name "time"; this is the same row as "eta".
  if (model_name == "BC92") results$eta <- t(out)["time", ]
  ## The panel index as the likelihood read it, for
  ## predict(type = "efficiency", newdata =).
  ## time_map ties each period label to the index the likelihood used, and
  ## Ti_own keeps each firm's last period for K1990modified.
  id_chr_pl <- as.character(data[[individual]])
  results$panel_index <- list(
    individual = individual, time = time, time_min = time_min_pl,
    Tref = Tref_pl,
    time_map = if (!is.null(time)) {
      lab <- as.character(data[[time]])
      keep <- !duplicated(lab)
      stats::setNames(time_var[keep], lab[keep])
    },
    Ti_own = tapply(time_var, id_chr_pl, max)
  )
  if (!is.null(jac_rep)) results$par_scale <- jac_rep
  if (isTRUE(keep_objective)) {
    results$objective <- like_pl
    results$n_units <- length(idx_by_firm)
  }
  results
}
