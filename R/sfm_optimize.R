## The nlminb, bobyqa, psoptim and optim stages, then the reruns that guard
## against a fit stopping at the wrong point, each kept only if better.
.sfm_optimize <- function(
  model_name, maxit.bobyqa, maxit.nlminb, maxit.psoptim, maxit.optim,
  start_val, PSopt, use.nlminb, use.bobyqa, optHessian, Method, robust,
  verbose, rand.psoptim, corner, .z_sigma, het_on, inefdec_n, n_x_vars,
  n_z_vars, starts_cs, beta_0_st, beta_hat, epsilon_hat, lower_bob, out,
  start_v, start_v_nhn, Y, data_i_vars, start_time, .Zz, like_fn, grad_fn,
  .drop3, .ne_ref, .nhn_ref, .wts
) {
  st_err <- NULL
  .su_of <- NULL
  ## The start the stages below are handed -- for NG, NNAK and NW, the
  ## polished multistart point -- kept so the fit can be checked against it
  ## (gap A25).
  .start_ref <- start_v

  opt_nlminb <- .opt_nlminb(
    fn = like_fn, start_v = start_v, lower_nlminb = lower_bob,
    gr = grad_fn, maxit.nlminb = maxit.nlminb,
    nlminb_tf = use.nlminb, verbose = verbose
  )
  start_v <- opt_nlminb$start_v

  opt_bobyqa <- .opt_bobyqa(
    fn = like_fn, start_v = start_v,
    lower_bobyqa = lower_bob, maxit.bobyqa = maxit.bobyqa,
    bob_tf = use.bobyqa, verbose = verbose
  )
  start_v <- opt_bobyqa$start_v
  bob1 <- opt_bobyqa$bob1

  lower_start <- .lower_start(start_v, model_name,
    width = .SFA_CONSTANTS$BOX_WIDE
  )

  opt_psoptim <- .opt_psoptim(
    fn = like_fn, start_v, lower_psoptim = lower_start$lower1,
    rand.psoptim = rand.psoptim,
    upper_psoptim = lower_start$upper1, maxit.psoptim, psopt_tf = PSopt,
    rand.order = FALSE, verbose = verbose
  )
  start_v <- opt_psoptim$start_v
  opt00 <- opt_psoptim$opt00

  lower_start <- .lower_start(start_v, model_name,
    width = .SFA_CONSTANTS$BOX_FINAL
  )
  opt_optim <- .opt_optim(
    fn = like_fn, start_v = start_v, lower_optim = lower_start$lower1,
    upper_optim = lower_start$upper1_open, maxit.optim = maxit.optim,
    opt.TF = optHessian, method = Method, optHessian = TRUE, verbose = verbose
  )
  start_v <- opt_optim$start_v
  opt <- opt_optim$opt

  end_time <- .end_time(start_time)

  if (optHessian == FALSE && PSopt == FALSE) {
    ## Exactly one of nlminb and bobyqa runs.
    opt <- .as_optim(if (!is.null(bob1)) bob1 else opt_nlminb$nlm1)
    st_err <- rep(NA, length(opt$par))
  }

  if (optHessian == FALSE && PSopt == TRUE) {
    opt <- opt00
    st_err <- rep(NA, length(opt$par))
  }

  ## NG/NNAK: never return worse than the start; polish from it too.
  if (optHessian == TRUE && model_name %in% c("NG", "NNAK", "NTN", "NW")) {
    for (.ref in Filter(Negate(is.null), list(
      .start_ref, .ne_ref,
      .nhn_ref
    ))) {
      .ref_val <- tryCatch(like_fn(.ref), error = function(e) NA_real_)
      if (is.finite(.ref_val) && (!is.finite(opt$value) || opt$value >
        .ref_val + 1e-6)) {
        .lr <- .lower_start(.ref, model_name,
          width = .SFA_CONSTANTS$BOX_FINAL
        )
        .or <- .opt_optim(
          fn = like_fn, start_v = .ref, lower_optim = .lr$lower1,
          upper_optim = .lr$upper1_open, maxit.optim = maxit.optim,
          opt.TF = optHessian,
          method = Method, optHessian = TRUE, verbose = verbose
        )
        if (is.finite(.or$opt$value) && (!is.finite(opt$value) ||
          .or$opt$value < opt$value)) {
          opt <- .or$opt
          start_v <- .or$start_v
        }
      }
    }
  }

  ## NNAK: bobyqa's first step is set by the largest parameter, so a constant
  ## added to y could change the maximum reached. When the intercept is the
  ## largest, rerun from the same start with the step set without it (#297).
  .i0 <- match("(Intercept)", colnames(out))
  if (model_name == "NNAK" && robust == "mle" && optHessian == TRUE &&
    isTRUE(use.bobyqa) && isFALSE(is.numeric(start_val)) &&
    is.finite(opt$value) && !is.na(.i0)) {
    .u <- .units(like_fn, length(.start_ref))
    .z <- abs(.start_ref / if (is.null(.u)) 1 else .u)
    .step <- function(z) min(0.95, 0.2 * max(z))
    if (.step(.z[-.i0]) < .step(.z)) {
      .rb <- tryCatch(
        .opt_bobyqa(
          fn = like_fn, start_v = .start_ref, lower_bobyqa = lower_bob,
          maxit.bobyqa = maxit.bobyqa, bob_tf = TRUE,
          rhobeg = .step(.z[-.i0]), rhoend = 1e-6 * .step(.z[-.i0]),
          verbose = verbose
        ),
        error = function(e) NULL
      )
      if (!is.null(.rb) && is.finite(.rb$start_feval) &&
        .rb$start_feval < opt$value - 1e-6) {
        .lr <- .lower_start(.rb$start_v, model_name,
          width = .SFA_CONSTANTS$BOX_FINAL
        )
        .or <- tryCatch(
          .opt_optim(
            fn = like_fn, start_v = .rb$start_v, lower_optim = .lr$lower1,
            upper_optim = .lr$upper1_open, maxit.optim = maxit.optim,
            opt.TF = optHessian, method = Method, optHessian = TRUE,
            verbose = verbose
          ),
          error = function(e) NULL
        )
        if (!is.null(.or) && is.finite(.or$opt$value) &&
          .or$opt$value < opt$value - 1e-6) {
          opt <- .or$opt
          start_v <- .or$start_v
        }
      }
    }
  }

  ## NR: the single moment start can land in the basin of the sigma_v -> 0
  ## corner while a higher interior maximum exists, so try a few splits of
  ## the residual variance between v and u, as NTN's seeds do, and keep the
  ## best fit before the corner is weighed against it.
  if (model_name == "NR" && robust == "mle" && optHessian == TRUE &&
    isFALSE(is.numeric(start_val)) && is.finite(opt$value)) {
    .k2 <- mean((epsilon_hat - mean(epsilon_hat))^2)
    .nr_fits <- lapply(c(0.1, 0.3, 0.5, 0.7, 0.9), function(w) {
      su <- sqrt((1 - w) * .k2 / (1 - pi / 4))
      z <- c(
        sqrt(w * .k2), su,
        if (!is.na(beta_0_st)) {
          unname(beta_0_st) + inefdec_n * su * sqrt(pi) /
            2
        },
        unname(beta_hat)
      )
      if (length(z) != length(opt$par) || any(!is.finite(z))) {
        return(NULL)
      }
      z <- pmax(z, lower_bob + 1e-10)
      tryCatch(
        suppressWarnings(stats::optim(z, like_fn,
          method = "L-BFGS-B", lower = lower_bob + 1e-10,
          control = list(maxit = 500)
        )),
        error = function(e) NULL
      )
    })
    .nr_fits <- Filter(
      function(o) !is.null(o) && is.finite(o$value),
      .nr_fits
    )
    if (length(.nr_fits)) {
      .nb <- .nr_fits[[which.min(vapply(
        .nr_fits, function(o) o$value,
        numeric(1)
      ))]]
      if (.nb$value < opt$value - 1e-6) {
        .lr <- .lower_start(.nb$par, model_name,
          width = .SFA_CONSTANTS$BOX_FINAL
        )
        .or <- .opt_optim(
          fn = like_fn, start_v = .nb$par, lower_optim = .lr$lower1,
          upper_optim = .lr$upper1_open, maxit.optim = maxit.optim,
          opt.TF = optHessian,
          method = Method, optHessian = TRUE, verbose = verbose
        )
        if (is.finite(.or$opt$value) && .or$opt$value < opt$value) {
          opt <- .or$opt
          start_v <- .or$start_v
        }
      }
    }
  }

  ## NR's supremum is often the sigma_v -> 0 corner while the fit stops
  ## inside.
  .corner_adopted <- FALSE
  if (model_name %in% c(
    "NR",
    "NTN"
  ) && robust == "mle" && is.finite(opt$value)) {
    .nc <- if (model_name == "NR") {
      .nr_corner_probe(like_fn, opt$par, as.matrix(data_i_vars), Y, inefdec_n)
    } else {
      .ntn_lambda_ladder(like_fn, opt$par,
        X = as.matrix(data_i_vars), Y = Y,
        inefdec_n = inefdec_n
      )
    }
    ## NR's probe is at the corner by construction; NTN's ladder may not be.
    .at_corner <- !is.null(.nc) && (model_name == "NR" ||
      .sigma_v_corner(.nc$par[2] / sqrt(1 + .nc$par[1]^2), .nc$par[2]))
    if (.at_corner && .nc$value < opt$value - 1e-4) {
      opt$par <- .nc$par
      opt$value <- .nc$value
      opt$hessian <- matrix(0, length(opt$par), length(opt$par))
      .corner_adopted <- TRUE
    }
  }

  ## NHN's flat start is in fixed units, so a rescaled y could end at OLS;
  ## also start from the residual scale and keep the better fit (#296).
  .i0 <- match("(Intercept)", colnames(out))
  if (model_name == "NHN" && robust == "mle" && optHessian == TRUE &&
    !het_on && isFALSE(is.numeric(start_val)) && is.finite(opt$value) &&
    ncol(out) == length(opt$par)) {
    .sd_e <- stats::sd(epsilon_hat)
    z <- c(1, sqrt(2) * .sd_e / sqrt(1 + (1 - 2 / pi)), opt$par[-(1:2)])
    if (!is.na(.i0)) {
      z[.i0] <- unname(beta_0_st) + inefdec_n * z[2] / sqrt(pi)
      z[-c(1:2, .i0)] <- unname(beta_hat)
    } else {
      z[-(1:2)] <- unname(beta_hat)
    }
    .np <- length(z)
    .or <- if (all(is.finite(z)) && z[2] > 0) {
      tryCatch(
        .opt_optim(
          fn = like_fn, start_v = z,
          lower_optim = c(rep(1e-7, 2), rep(-Inf, .np - 2)),
          upper_optim = rep(Inf, .np), maxit.optim = maxit.optim,
          opt.TF = optHessian, method = Method, optHessian = TRUE,
          verbose = verbose, gr = grad_fn
        ),
        error = function(e) NULL
      )
    }
    if (!is.null(.or) && is.finite(.or$opt$value) &&
      .or$opt$value < opt$value - 1e-6) {
      opt <- .or$opt
      start_v <- .or$start_v
    }
  }

  ## THT: heavy-tailed noise can absorb u, so a collapsed sigma_u may hide
  ## a higher interior point; restart inside with lighter tails (#291).
  .iu <- match(c("sigu", "a"), colnames(out))
  .sd_e <- stats::sd(epsilon_hat)
  if (model_name == "THT" && robust == "mle" && optHessian == TRUE &&
    isFALSE(is.numeric(start_val)) && is.finite(opt$value) &&
    !anyNA(.iu) && is.finite(.sd_e) && opt$par[.iu[1]] / .sd_e < 1e-2) {
    .i0 <- match("(Intercept)", colnames(out))
    for (.st in list(c(0.25, 10), c(1, 10), c(0.25, 30))) {
      z <- opt$par
      z[.iu] <- c(.st[1] * .sd_e, .st[2])
      if (!is.na(.i0)) {
        z[.i0] <- z[.i0] + inefdec_n * .st[1] * .sd_e * sqrt(2 / pi)
      }
      .lr <- .lower_start(z, model_name, width = .SFA_CONSTANTS$BOX_FINAL)
      .or <- tryCatch(
        .opt_optim(
          fn = like_fn, start_v = z, lower_optim = .lr$lower1,
          upper_optim = .lr$upper1_open, maxit.optim = maxit.optim,
          opt.TF = optHessian, method = Method, optHessian = TRUE,
          verbose = verbose
        ),
        error = function(e) NULL
      )
      if (!is.null(.or) && is.finite(.or$opt$value) &&
        .or$opt$value < opt$value - 1e-6) {
        opt <- .or$opt
        start_v <- .or$start_v
      }
    }
  }

  ## NGB2: the stages above stall on the ridge between its three shapes, so
  ## climb from the fit with the exact gradient, from the default start, and
  ## from that start with a heavy tail, nu = 4 (#305).
  if (model_name == "NGB2" && robust == "mle" && optHessian == TRUE &&
    is.finite(opt$value)) {
    .z0 <- list(opt$par)
    if (isFALSE(is.numeric(start_val))) {
      .z0 <- c(.z0, list(.start_ref, replace(.start_ref, 3L, 4)))
    }
    for (.st in .z0) {
      z <- tryCatch(
        .gb2_climb(.st, data_i_vars, Y, inefdec_n, .wts),
        error = function(e) NULL
      )
      .val <- if (is.null(z)) NA_real_ else like_fn(z)
      if (is.finite(.val) && .val < opt$value - 1e-6) {
        .h <- tryCatch(.hess_u(z, like_fn), error = function(e) NULL)
        if (!is.null(.h) && all(is.finite(.h))) {
          opt$par <- z
          opt$value <- .val
          opt$hessian <- .h
          opt$convergence <- 0L
          opt$message <- "climbed with the exact gradient"
          start_v <- z
        }
      }
    }
  }

  ## optim() can stop with code 0 short of a maximum on a flat ridge (A62).
  stationarity <- NULL
  if (optHessian == TRUE && robust == "mle" && !is.null(opt$hessian) &&
    all(is.finite(opt$hessian)) && !.corner_adopted &&
    !(model_name == "NGB2" && opt$par[4] > 0.99 * .GB2_PSI_MAX)) {
    .sp <- .stationarity_polish(like_fn, opt, lower_bob)
    opt <- .sp$opt
    stationarity <- .sp$info
  }

  ## THT nests NHN as a -> Inf; rerun from that fit when higher (#302).
  if (model_name == "THT" && robust == "mle" && optHessian == TRUE &&
    !het_on && isFALSE(is.numeric(start_val)) && is.finite(opt$value) &&
    length(start_v_nhn) == length(opt$par) - 1L &&
    all(is.finite(start_v_nhn[1:2])) && all(start_v_nhn[1:2] > 0)) {
    .lh <- start_v_nhn[1:2]
    .sg <- .lh[2] / sqrt(1 + .lh[1]^2)
    .z0 <- c(.lh[1] * .sg, .sg, start_v_nhn[-(1:2)])
    .z0 <- pmax(.z0, lower_bob[-3] + 1e-10)
    .nh0 <- tryCatch(
      suppressWarnings(.optim_u(.z0, .drop3(1e7),
        method = "L-BFGS-B", lower = lower_bob[-3] + 1e-10,
        control = list(maxit = 500)
      )),
      error = function(e) NULL
    )
    if (!is.null(.nh0) && is.finite(.nh0$value) &&
      .nh0$value < opt$value - 1e-6) {
      .lr <- .lower_start(append(.nh0$par, 1e7, after = 2L), model_name,
        width = .SFA_CONSTANTS$BOX_FINAL
      )
      .or <- tryCatch(
        .opt_optim(
          fn = like_fn, start_v = append(.nh0$par, 1e7, after = 2L),
          lower_optim = .lr$lower1, upper_optim = .lr$upper1_open,
          maxit.optim = maxit.optim, opt.TF = optHessian, method = Method,
          optHessian = TRUE, verbose = verbose
        ),
        error = function(e) NULL
      )
      if (!is.null(.or) && is.finite(.or$opt$value) &&
        .or$opt$value < opt$value - 1e-6 &&
        !is.null(.or$opt$hessian) && all(is.finite(.or$opt$hessian))) {
        opt <- .or$opt
        start_v <- .or$start_v
        .sp <- .stationarity_polish(like_fn, opt, lower_bob)
        opt <- .sp$opt
        stationarity <- .sp$info
      }
    }
  }

  ## sigma_v collapsed: walk sigma_v down and keep the better point. With
  ## corner = "always", an interior fit also gets a probe and a walk.
  .corner_info <- NULL
  if (robust == "mle" && (isFALSE(is.numeric(start_val)) || corner ==
    "always") &&
    is.finite(opt$value) && !.corner_adopted) {
    .su_of <- if (model_name %in% c("NHN_Z", "NE_Z")) {
      function(p) {
        stats::median(.z_sigma(.Zz %*% p[n_x_vars + 1 + seq_len(n_z_vars)]))
      }
    }
    .sc <- .sv_corner_search(
      like_fn, opt, model_name,
      as.matrix(data_i_vars), as.numeric(Y), inefdec_n, lower_bob, .su_of
    )
    .cl <- if (corner == "always") {
      .sv_corner_layout(
        opt$par, model_name, as.matrix(data_i_vars), as.numeric(Y),
        inefdec_n, .su_of
      )
    }
    if (!is.null(.cl)) {
      .corner_info <- list(
        option = "always", interior_loglik = -opt$value,
        probe_loglik = NA_real_, corner_loglik = NA_real_, walked = FALSE,
        adopted = FALSE, moved = FALSE, improved = FALSE
      )
      if (is.null(.sc) && is.finite(.cl$ratio) && .cl$ratio > 0.02) {
        .pr <- .sv_corner_probe(
          like_fn, opt, model_name, as.matrix(data_i_vars),
          as.numeric(Y), inefdec_n, lower_bob, .su_of
        )
        if (!is.null(.pr)) .corner_info$probe_loglik <- -.pr$value
        .corner_info$walked <- TRUE
        .sw <- .sv_corner_search(like_fn, opt, model_name,
          as.matrix(data_i_vars), as.numeric(Y), inefdec_n, lower_bob, .su_of,
          interior = TRUE
        )
        if (!is.null(.pr) && (is.null(.sw) || .pr$value < .sw$value)) {
          .sw <-
            .pr
        }
        if (!is.null(.sw) && .sw$value < opt$value - 1e-4) {
          ## The walk ends with sigma_v free, so it can climb back to a
          ## higher interior point. Only a point at the corner is one.
          .clw <- .sv_corner_layout(
            .sw$par, model_name, as.matrix(data_i_vars),
            as.numeric(Y), inefdec_n, .su_of
          )
          if (.sigma_v_corner(.clw$ratio, 1)) {
            .sc <- .sw
            .corner_info$moved <- TRUE
          } else {
            ## A better interior optimum: keep it, with its standard errors.
            opt$par <- .sw$par
            opt$value <- .sw$value
            opt$convergence <- 0L
            opt$message <- paste0(
              "interior optimum reached by the corner ",
              "= \"always\" walk"
            )
            if (isTRUE(optHessian)) {
              opt$hessian <- tryCatch(.hess_u(opt$par, like_fn),
                error = function(e) NULL
              )
              if (is.null(opt$hessian) || !all(is.finite(opt$hessian))) {
                opt$hessian <- matrix(
                  NA_real_, length(opt$par),
                  length(opt$par)
                )
              } else {
                .sp2 <- .stationarity_polish(like_fn, opt, lower_bob)
                opt <- .sp2$opt
                stationarity <- .sp2$info
              }
            }
            .corner_info$improved <- TRUE
          }
        }
      }
      if (!is.null(.sc)) {
        .corner_info$corner_loglik <- -.sc$value
        .corner_info$adopted <- TRUE
      }
    }
    if (!is.null(.sc)) {
      ## Not re-run through optim(): its box floors sigma_v at 1e-7, above
      ## the walk's point. At the corner sigma_v has no standard error anyway.
      opt$par <- .sc$par
      opt$value <- .sc$value
      opt$convergence <- 0L
      opt$message <- "sigma_v -> 0 corner, reached by a walk in sigma_v"
      if (isTRUE(optHessian)) {
        opt$hessian <- tryCatch(.hess_u(opt$par, like_fn),
          error = function(e) NULL
        )
        if (is.null(opt$hessian) || !all(is.finite(opt$hessian))) {
          opt$hessian <- matrix(NA_real_, length(opt$par), length(opt$par))
        } else {
          .sp2 <- .stationarity_polish(like_fn, opt, lower_bob)
          opt <- .sp2$opt
          stationarity <- .sp2$info
        }
      }
    }
  }

  ## TSL nests NE at lambda = 0; rerun from that fit when higher (#300).
  if (model_name == "TSL" && robust == "mle" && optHessian == TRUE &&
    !het_on && isFALSE(is.numeric(start_val)) && is.finite(opt$value) &&
    length(starts_cs$start_v_ne) == length(opt$par) - 1L) {
    .z0 <- pmax(starts_cs$start_v_ne, lower_bob[-3] + 1e-10)
    .ne0 <- tryCatch(
      suppressWarnings(.optim_u(.z0, .drop3(1e-7),
        method = "L-BFGS-B", lower = lower_bob[-3] + 1e-10,
        control = list(maxit = 500)
      )),
      error = function(e) NULL
    )
    if (!is.null(.ne0) && is.finite(.ne0$value) &&
      .ne0$value < opt$value - 1e-6) {
      .np <- length(opt$par)
      .or <- tryCatch(
        .opt_optim(
          fn = like_fn, start_v = append(.ne0$par, 1e-3, after = 2L),
          lower_optim = c(rep(1e-7, 3), rep(-Inf, .np - 3)),
          upper_optim = rep(Inf, .np), maxit.optim = maxit.optim,
          opt.TF = optHessian, method = Method, optHessian = TRUE,
          verbose = verbose
        ),
        error = function(e) NULL
      )
      if (!is.null(.or) && is.finite(.or$opt$value) &&
        .or$opt$value < opt$value - 1e-6 &&
        !is.null(.or$opt$hessian) && all(is.finite(.or$opt$hessian))) {
        opt <- .or$opt
        start_v <- .or$start_v
        .sp <- .stationarity_polish(like_fn, opt, lower_bob)
        opt <- .sp$opt
        stationarity <- .sp$info
      }
    }
  }

  list(
    start_v = start_v, opt = opt, end_time = end_time, st_err = st_err,
    .corner_adopted = .corner_adopted, stationarity = stationarity,
    .corner_info = .corner_info, .su_of = .su_of
  )
}
