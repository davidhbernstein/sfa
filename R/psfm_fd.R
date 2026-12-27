## psfm("FD"): the first-difference estimator of Wang and Ho (2010).
.psfm_fd <- function(
  formula, model_name, data, maxit.bobyqa, maxit.psoptim, maxit.optim,
  individual, start_val, PSopt, optHessian, inefdec, Method, verbose,
  rand.psoptim, keep_objective, vhet, call, .ms_k, .delta0, .ub, .uy,
  inefdec_n, N, n_x_vars, n_z_vars, plm_fd, x_vars_vec, y_var, z_vars,
  x_x_vec, z_z_vec
) {
  start_time <- .start_time()

  ## The sigma_v design, and its per-firm slices.
  Zv <- .het_design(vhet, data, "vhet", caller = "psfm")
  n_zv_vars <- ncol(Zv)
  .fd_sv2 <- function(d) {
    exp(pmin(as.numeric(Zv %*% d), .SFA_CONSTANTS$EXP_CLIP_UPPER))
  }

  ## Var(D v_i) for one firm, from that firm's per-period noise variances.
  .fd_dvar <- function(sv2) {
    m <- length(sv2) - 1L
    S <- matrix(0, m, m)
    diag(S) <- sv2[-1L] + sv2[-length(sv2)]
    if (m > 1L) {
      off <- -sv2[2:m]
      S[cbind(seq_len(m - 1L), 2:m)] <- off
      S[cbind(2:m, seq_len(m - 1L))] <- off
    }
    S
  }

  ## The sigma_v block's starting value: the moment estimate of sigma_v^2 on
  ## the block's intercept, slopes at zero, so the fit begins from the
  ## homoskedastic model.
  .sv2_block <- NULL
  .Zu <- as.matrix(as.data.frame(data)[, z_vars, drop = FALSE])
  if (.ms_k > 0L && !ncol(.Zu)) {
    stop("psfm(model_name = \"FD\"): multistart searches the flat ridge in ",
      "(sig_u2, mu, delta), and this fit has no scaling variable, so there ",
      "is no delta to search over. Add a scaling variable after the pipe ",
      "(or in `scaling`), or leave multistart = FALSE.",
      call. = FALSE
    )
  }
  if (isTRUE(is.numeric(start_val))) {
    start_v <- start_val
  } else {
    beta_hat <- plm_fd$coefficients[c(x_vars_vec)]
    epsilon_hat <- plm_fd$residuals
    sfa_eps <- pcs_c(
      Y = as.numeric(epsilon_hat),
      inefdec = inefdec_n > 0
    )[[1]]$par

    sigma_v <- sqrt(sfa_eps[2]^2 / (1 + sfa_eps[1]^2))
    sigma_u <- sigma_v * sfa_eps[1]

    sigma_sq_u <- sigma_u^2
    sigma_sq_v <- sigma_v^2
    mu <- 0.1 * .uy
    delta <- .delta0(.Zu)
    .sv2_block <- if (is.null(vhet)) {
      sigma_sq_v
    } else {
      ## log(sigma_v^2) on the intercept, because this block IS the
      ## variance (see the note where Zv is built).
      .het_block_start(Zv, sqrt(sigma_sq_v), "var")
    }
    start_v <- unname(c(sigma_sq_u, .sv2_block, mu, beta_hat, delta))
  }


  out <- matrix(0, nrow = 3, ncol = length(start_v))
  rownames(out) <- c("par", "st_err", "t-val")
  .out_cols(out) <- c(
    "sig_u2",
    if (is.null(vhet)) "sig_v2" else paste0("Zv.", colnames(Zv)),
    "mu", x_vars_vec, z_vars
  )


  indiv <- noquote(as.vector(unique(data[, c(individual)])))
  t <- rep(0, N)
  data_i <- as.list(rep(0, N))
  Y <- as.list(rep(0, N))
  Y_diff <- as.list(rep(0, N))
  data_i_vars <- as.list(rep(0, N))
  data_i_vars_diff <- as.list(rep(0, N))
  SIGMA <- as.list(rep(0, N))
  data_z_vars <- as.list(rep(0, N))
  Zv_i <- as.list(rep(0, N))

  .firm_r <- .firm_rows(data[, c(individual)], indiv)
  for (ii in seq_len(N)) {
    .rows <- .firm_r[[ii]]
    Zv_i[[ii]] <- Zv[.rows, , drop = FALSE]
    data_i[[ii]] <- data[.rows, ]
    t[ii] <- nrow(data_i[[ii]])
    Y[[ii]] <- as.numeric(data_i[[ii]][, y_var])
    ## Precomputed once.
    Y_diff[[ii]] <- diff(Y[[ii]], lag = 1)
    data_i_vars[[ii]] <- data.frame(data_i[[ii]][, c(x_vars_vec)])
    data_i_vars_diff[[ii]] <- diff(as.matrix(data_i_vars[[ii]]), lag = 1)
    data_z_vars[[ii]] <- data.frame(data_i[[ii]][, c(z_vars)])

    if (t[ii] < 2L) {
      stop("psfm(model_name = \"FD\"): unit ", indiv[ii], " has only one ",
        "usable observation, so it has no first difference. Drop units ",
        "observed once.",
        call. = FALSE
      )
    }
    if (t[ii] == 2) {
      SIGMA[[ii]] <- 2
    }
    if (t[ii] == 3) {
      SIGMA[[ii]] <- matrix(c(2, -1, -1, 2), 2, 2)
    }
    if (t[ii] > 3) {
      SIGMA[[ii]] <- matrix(0, nrow = t[ii] - 1, ncol = t[ii] - 1)
      diag(SIGMA[[ii]]) <- 2
      diag(SIGMA[[ii]][-1, ]) <- -1
      diag(SIGMA[[ii]][, -1]) <- -1
    }
  }

  ## u_i enters as h_it u_i; with h constant within every firm, differencing
  ## removes it and sig_u2, mu are not identified.
  .fd_h_varies <- n_z_vars > 0L && any(vapply(data_z_vars, function(zz) {
    any(vapply(zz, function(col) length(unique(col)) > 1L, logical(1)))
  }, logical(1)))
  if (!.fd_h_varies) {
    warning("psfm(model_name = \"FD\"): no scaling variable varies within ",
      "a firm, so h_it is constant and first-differencing removes the ",
      "inefficiency term. sig_u2 and mu are not identified (they are ",
      "reported at or near their starting values) and the efficiency ",
      "scores are not meaningful. Give the scaling function a ",
      "time-varying determinant, as y ~ x | z or scaling = ~ z.",
      call. = FALSE
    )
  }
  .fd_t_first <- vapply(split(seq_len(N), t), `[`, 1L, 1L)
  like_fd <- function(x, per_obs = FALSE) {
    ## Width of the sigma_v block; 1 unless `vhet` was given. The layout is
    ## (sigma_u^2, <sigma_v block>, mu, beta, delta), so everything after
    ## the block shifts by nzv - 1 and by nothing at all when it is absent.
    nzv <- n_zv_vars
    .mu <- x[2L + nzv]
    for (q in seq_len(n_x_vars)) {
      v <- q + 2L + nzv
      x_x_vec[q] <- x[v]
    }

    for (qq in seq_len(n_z_vars)) {
      m <- v + qq
      z_z_vec[qq] <- x[m]
    }

    ## The firm's noise variances, once per likelihood evaluation.
    .sv2 <- if (is.null(vhet)) NULL else .fd_sv2(x[1L + seq_len(nzv)])
    ## Without `vhet`, SIG depends on the firm only through T: solve once per
    ## T.
    .SIGi_T <- if (is.null(vhet)) {
      lapply(.fd_t_first, function(i) qr.solve(x[2] * SIGMA[[i]]))
    }

    fn1 <- function(i) {
      ## Y_diff[[i]]/data_i_vars_diff[[i]] precomputed once above.
      eps_t <- Y_diff[[i]]
      eps_h <- rep(0, t[i])

      for (qq in seq_len(n_x_vars)) {
        eps_t <- eps_t - x_x_vec[qq] * data_i_vars_diff[[i]][, qq]
      }
      for (qq in seq_len(n_z_vars)) {
        eps_h <- eps_h + z_z_vec[qq] * as.numeric(data_z_vars[[i]][, qq])
      }

      eps_h <- diff(exp(eps_h), lag = 1)
      ## Production-oriented: D(v - h u) for either orientation.
      eps_t <- eps_t * inefdec_n
      SIG <- if (is.null(vhet)) NULL else .fd_dvar(.sv2[.firm_r[[i]]])
      ## One solve, reused by all three quadratic forms.
      SIGi <-
        if (is.null(vhet)) .SIGi_T[[as.character(t[i])]] else qr.solve(SIG)
      sig_star2 <- (t(eps_h) %*% SIGi %*% eps_h + (1 / x[1]))^-1
      mu_star <- ((.mu / x[1]) - t(eps_t) %*% SIGi %*% eps_h) * sig_star2

      l1 <- -0.5 * (t[i] - 1) * log(2 * pi)
      ## l2 + l3 is -0.5 log det(SIG).
      if (is.null(vhet)) {
        l2 <- -0.5 * log(t[i])
        l3 <- -0.5 * (t[i] - 1) * log(x[2])
      } else {
        l2 <- -0.5 * as.numeric(determinant(SIG, logarithm = TRUE)$modulus)
        l3 <- 0
      }
      l4 <- -0.5 * t(eps_t) %*% SIGi %*% eps_t
      l5 <- 0.5 * ((mu_star^2 / sig_star2) - ((.mu^2) / x[1]))
      l6 <- log(sqrt(sig_star2) * max(
        pnorm(mu_star / sqrt(sig_star2)),
        .SFA_CONSTANTS$MIN_POSITIVE
      ))
      l7 <- -log(sqrt(x[1]) * max(
        pnorm(.mu / sqrt(x[1])),
        .SFA_CONSTANTS$MIN_POSITIVE
      ))


      prod_vec_n <- sum(l1, l2, l3, l4, l5, l6, l7)
      -prod_vec_n
    }

    ## Off the domain (the Hessian steps there at a bound) sqrt() yields NaN.
    fn1_apply <- suppressWarnings(unlist(lapply(1:N, fn1)))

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

  ## h = exp(z'delta) has no intercept, so u* carries the response's units.
  like_fd <- .with_units(like_fd, c(
    .uy^2, if (is.null(vhet)) .uy^2 else .unit_z(Zv),
    .uy, .ub, .unit_z(.Zu)
  ))

  ## Lower bounds.
  .fd_lower <- function(free) {
    c(
      0.000001,
      if (is.null(vhet)) 0.000001 else rep(free, n_zv_vars),
      rep(-Inf, n_x_vars + 1), rep(-Inf, length(z_vars))
    )
  }
  .fd_pipeline <- function(start_v) {
    opt_bobyqa <- .opt_bobyqa(
      fn = like_fd, start_v = start_v, lower_bobyqa = .fd_lower(-Inf),
      maxit.bobyqa = maxit.bobyqa, bob_tf = TRUE, verbose = verbose
    )
    start_v <- opt_bobyqa$start_v
    bob1 <- opt_bobyqa$bob1

    box <- .search_box(start_v, .SFA_CONSTANTS$BOX_PANEL, .fd_lower(-Inf))
    opt_psoptim <- .opt_psoptim(
      fn = like_fd, start_v = start_v, lower_psoptim = box$lower,
      rand.psoptim = rand.psoptim, upper_psoptim = box$upper,
      maxit.psoptim, psopt_tf = PSopt,
      verbose = verbose
    )
    start_v <- opt_psoptim$start_v
    opt00 <- opt_psoptim$opt00

    box <- .search_box(start_v, .SFA_CONSTANTS$BOX_PANEL, .fd_lower(-Inf),
      below = FALSE
    )
    opt_optim <- .opt_optim(
      fn = like_fd, start_v = start_v, lower_optim = box$lower,
      upper_optim = box$upper, maxit.optim = maxit.optim,
      opt.TF = optHessian, method = Method, optHessian = optHessian,
      verbose = verbose
    )
    start_v <- opt_optim$start_v
    opt <- opt_optim$opt

    if (optHessian == FALSE && PSopt == FALSE) opt <- .as_optim(bob1)
    if (optHessian == FALSE && PSopt == TRUE) opt <- opt00
    list(opt = opt, start_v = start_v)
  }
  .fd_start0 <- start_v
  .fd_fit <- .fd_pipeline(start_v)
  .fd_ms <- NULL
  if (.ms_k > 0L) {
    .fd_ms <- .fd_multistart(
      .fd_fit, .fd_pipeline, like_fd, .ms_k, .fd_start0,
      .Zu, n_zv_vars, n_x_vars
    )
    .fd_fit <- .fd_ms$fit
  }
  opt <- .fd_fit$opt
  start_v <- .fd_fit$start_v

  end_time <- .end_time(start_time)

  ## TE Measurements: ui's
  .nzv <- n_zv_vars
  NX <- n_x_vars + 2L + .nzv
  NZ1 <- NX + 1L
  NZ2 <- NX + n_z_vars
  beta <- opt$par[(2L + .nzv) + seq_len(n_x_vars)]
  delta <- opt$par[NZ1:NZ2]
  sigu2 <- opt$par[1]
  sigv2 <- if (is.null(vhet)) opt$par[2] else NA_real_
  .sv2_hat <- if (is.null(vhet)) {
    NULL
  } else {
    .fd_sv2(opt$par[1L +
      seq_len(.nzv)])
  }
  mu <- opt$par[2L + .nzv]
  u_hat <- rep(0, sum(t))
  exp_u_hat <- rep(0, sum(t))
  h_hat <- exp(as.matrix(data.frame(subset(data, select = z_vars))) %*% delta)

  ## eps_t/eps_h/SIG/sig_star2/mu_star below do not depend on `tt` at all
  ## (only the final u_hat[num] line does, via h_hat[num]).
  for (i in seq_len(N)) {
    eps_t <- Y_diff[[i]]

    ## `beta` and `delta` are the SAME vectors h_hat is built from.
    for (qq in seq_len(n_x_vars)) {
      eps_t <- eps_t - beta[qq] * data_i_vars_diff[[i]][, qq]
    }

    ## eps_h is diff(exp(z'delta)), formed EXACTLY as like.fd() forms it.
    eps_h <- rep(0, t[i])
    for (qq in seq_len(n_z_vars)) {
      eps_h <- eps_h + delta[qq] * as.numeric(data_z_vars[[i]][, qq])
    }
    eps_h <- diff(exp(eps_h), lag = 1)

    eps_t <- eps_t * inefdec_n
    SIG <- if (is.null(vhet)) {
      sigv2 * SIGMA[[i]]
    } else {
      .fd_dvar(.sv2_hat[.firm_r[[i]]])
    }
    SIGi <- qr.solve(SIG)
    sig_star2 <- (t(eps_h) %*% SIGi %*% eps_h + (1 / sigu2))^-1
    mu_star <- ((mu / sigu2) - t(eps_t) %*% SIGi %*% eps_h) * sig_star2

    for (tt in seq_len(t[i])) {
      num <- if (i > 1) {
        cumsum(t)[i - 1] + tt
      } else {
        tt
      }
      u_hat[num] <- h_hat[num] * .jlms_u(
        as.numeric(mu_star),
        sqrt(as.numeric(sig_star2))
      )
      ## E[exp(-h_it u*_i) | e_i], Battese-Coelli under the u* posterior,
      ## not exp(-E[u_it | e_i]) (A99).
      exp_u_hat[num] <- .te_battese_coelli(
        h_hat[num] * as.numeric(mu_star),
        h_hat[num] * sqrt(as.numeric(sig_star2))
      )
    }
  }

  .ft <- .psfm_fill_out(out, opt, optHessian, model_name,
    unusable = .hessian_unusable(opt$hessian),
    inverse = function(h,
                       units) {
      if (is.null(units)) qr.solve(h) else .solve_hessian(h, units)
    },
    lower = .unit_box(.fd_lower(-Inf), opt$par, .units(
      like_fd,
      length(opt$par)
    )),
    units = .units(like_fd, length(opt$par))
  )
  out <- .ft$out
  .sm <- .ft$sm
  results <- list(
    t(out), c(opt), end_time, start_v, model_name, formula,
    u_hat, h_hat, exp_u_hat, data, .out_row(out, "par"), .out_row(
      out,
      "st_err"
    ), .out_row(out, "t-val"), call
  )
  class(results) <- "sfareg"
  names(results) <- c(
    "out", "opt", "total_time", "start_v", "model_name",
    "formula", "u_hat", "h_hat", "exp_u_hat", "data", "coefficients",
    "std.errors", "t.values", "call"
  )
  results$inefdec <- isTRUE(inefdec)
  ## With `vhet` given there is no single sig_v2 row in out[, "par"], so the
  ## fitted per-observation noise scale is stored rather than left to be
  ## rebuilt from the deltas.
  if (!is.null(vhet)) {
    results$vhet <- vhet
    results$sigma_v <- sqrt(.sv2_hat)
  }
  ## Appended, not rebuilt: re-listing a long value vector against a
  ## long name vector to add one field is how a misalignment gets in.
  if (!is.null(.sm)) results$se_unresolved <- .sm
  if (!is.null(.ft$se_at_bound)) results$se_at_bound <- .ft$se_at_bound
  if (isTRUE(keep_objective)) {
    results$objective <- like_fd
    results$n_units <- N
  }
  if (!is.null(.fd_ms)) {
    results$multistart <- list(
      starts = .fd_ms$starts, chosen = .fd_ms$chosen,
      start_points = .fd_ms$start_points
    )
  }
  results
}
