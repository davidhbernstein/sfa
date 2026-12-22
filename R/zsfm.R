zsfm <- function(formula,
                 model_name = c("ZISF", "ZISF_Z"),
                 data,
                 maxit.bobyqa = 10000,
                 maxit.psoptim = 1000,
                 maxit.optim = 1000,
                 REPORT = 1,
                 trace = 0,
                 pgtol = 0,
                 start_val = FALSE,
                 PSopt = FALSE,
                 optHessian = TRUE,
                 inefdec = TRUE,
                 upper = NA,
                 Method = "L-BFGS-B",
                 logit = TRUE,
                 verbose = FALSE,
                 keep_objective = FALSE,
                 rand.psoptim = NULL,
                 ghet = NULL,
                 vhet = NULL,
                 ...) {
  .sfa_reject_dots(match.call(expand.dots = FALSE)$..., "zsfm", parent.frame())
  ## call/model_name resolution moved ahead of .check_model_formula_pipes() --
  ## see sfm.R's identical fix for why.
  call <- match.call()
  data_supplied <- if (!missing(data)) data
  model_name <- .match_model_name(model_name, eval(formals()$model_name))

  ## HETEROSKEDASTIC NOISE, as a named argument rather than a further pipe
  ## segment.
  if (!is.null(vhet) && !inherits(vhet, "formula")) {
    stop("zsfm(): `vhet` must be a one-sided formula, e.g. ~ z1 + z2.",
      call. = FALSE
    )
  }

  .validate_sfa_call(formula, data, "zsfm",
    maxit = list(
      maxit.bobyqa = maxit.bobyqa, maxit.psoptim = maxit.psoptim,
      maxit.optim = maxit.optim
    ),
    flags = list(optHessian = optHessian, PSopt = PSopt, inefdec = inefdec)
  )

  ## A determinant block may be written as a pipe segment or as a named
  ## argument.
  formula <- .sfa_splice_het_formula(
    formula, model_name, list(ghet = ghet),
    "zsfm"
  )
  .check_model_formula_pipes(formula, model_name)
  .check_optim_method(Method)

  ## Complete cases over `vhet` BEFORE data_proc(), so its row bookkeeping and
  ## the Zv design cannot fall out of step -- same ordering as sfm().
  if (!is.null(vhet)) data <- .het_prefilter(data, list(vhet))

  DR1 <- data_proc(formula, data, model_name, individual = NULL, inefdec)

  data_orig <- DR1$data_orig
  data <- data_orig ## carries a transformed response as its own column
  form_parts <- DR1$form_parts
  formula_x <- DR1$formula_x
  y_var <- DR1$y_var
  model_name <- DR1$model_name
  data_x <- DR1$data_x
  intercept <- DR1$intercept
  inefdec_n <- DR1$inefdec_n
  inefdec_TF <- DR1$inefdec_TF
  x_vars_vec <- DR1$x_vars_vec
  n_x_vars <- DR1$n_x_vars
  x_vars <- DR1$x_vars
  x_x_vec <- DR1$x_x_vec
  fancy_vars <- DR1$fancy_vars
  fancy_vars_z <- DR1$fancy_vars_z
  n_z_vars <- DR1$n_z_vars
  N <- DR1$N
  data_z <- DR1$data_z
  if (length(unlist(form_parts)) > 3) {
    formula_z <- DR1$formula_z
    intercept_z <- DR1$intercept_z
    n_z_vars <- DR1$n_z_vars
    z_vars <- DR1$z_vars
    z_vars_vec <- DR1$z_vars_vec
    z_z_vec <- DR1$z_z_vec
  }


  starts_cs <- start_cs(
    formula_x, data_orig, x_vars_vec, intercept, model_name,
    n_x_vars, start_val, n_z_vars, z_vars
  )

  beta_0 <- starts_cs$beta_0
  beta_0_st <- starts_cs$beta_0_st
  beta_hat <- starts_cs$beta_hat
  epsilon_hat <- starts_cs$epsilon_hat
  lambda <- starts_cs$lambda
  lower_bob <- starts_cs$lower_bob
  mu <- starts_cs$mu
  out <- starts_cs$out
  plm_lm <- starts_cs$plm_lm
  sigma <- starts_cs$sigma
  sigma_u <- starts_cs$sigma_u
  sigma_v <- starts_cs$sigma_v
  start_v <- starts_cs$start_v
  start_v_ne <- starts_cs$start_v_ne
  start_v_ng <- starts_cs$start_v_ng
  start_v_nhn <- starts_cs$start_v_nhn
  start_v_nnak <- starts_cs$start_v_nnak
  start_v_nr <- starts_cs$start_v_nr
  start_v_ntn <- starts_cs$start_v_ntn
  start_v_t <- starts_cs$start_v_t

  DR2 <- data_proc2(data, data_x, fancy_vars, fancy_vars_z, data_z, y_var,
    x_vars_vec,
    halton_num = NA, individual = NA, N, model_name, rand.gtre = NULL
  )

  data <- DR2$data
  Y <- DR2$Y
  data_i_vars <- DR2$data_i_vars

  ## The sigma_v design. Intercept-only when `vhet` is NULL, which is the
  ## homoskedastic case. Built after data_proc2(), the step that settles which
  ## rows survive.
  Zv <- .het_design(vhet, data, "vhet", caller = "zsfm")
  n_zv_vars <- ncol(Zv)

  ## sigma_v and its square from the block.
  .zi_sigv <- function(d) {
    if (is.null(vhet)) {
      sigvsq <- d[1L]^2
      list(sigv = sqrt(sigvsq), sigvsq = sigvsq)
    } else {
      sv <- exp(pmin(as.numeric(Zv %*% d), .SFA_CONSTANTS$EXP_CLIP_UPPER))
      list(sigv = sv, sigvsq = sv^2)
    }
  }

  ## Where the sigma_v block sits: ZISF's layout is (gamma, sigv, sigu, beta),
  ## ZISF_Z's is (sigv, sigu, beta, gamma-block). sigma_u follows the block.
  .i_sv <- if (identical(model_name, "ZISF")) 2L else 1L
  .i_su <- .i_sv + n_zv_vars

  ## Splice the block into the layout start_cs() built.
  if (!is.null(vhet)) {
    .nm0 <- colnames(out)
    .splice <- function(v, new) append(v[-.i_sv], new, after = .i_sv - 1L)
    ## A supplied start_val is already in the spliced layout (the rows of
    ## `out`); splicing it again lengthened it and the fit stopped with
    ## "length of 'dimnames' [2] not equal to array extent".
    if (!isTRUE(is.numeric(start_val))) {
      .blk <- .het_block_start(Zv, start_v[.i_sv], "sd")
      start_v <- .splice(start_v, .blk)
    }
    ## The homoskedastic slot was bounded positive because it held sigma_v
    ## directly. The block holds a log-scale linear predictor, which is
    ## unbounded by construction, so the bound is dropped rather than widened.
    lower_bob <- .splice(lower_bob, rep(-Inf, n_zv_vars))
    out <- matrix(0, nrow = 3, ncol = length(start_v))
    colnames(out) <- .splice(.nm0, paste0("Zv.", colnames(Zv)))
    rownames(out) <- c("par", "st_err", "t-val")
  }
  if (isTRUE(is.numeric(start_val)) &&
    (length(start_val) != ncol(out) || any(!is.finite(start_val)))) {
    stop("zsfm(): `start_val` must be ", ncol(out), " finite numbers, in the ",
      "order ", paste(colnames(out), collapse = ", "), "; it has length ",
      length(start_val), ".",
      call. = FALSE
    )
  }

  if (model_name %in% c("ZISF", "ZISF_Z")) {
    ## `per_obs = TRUE` returns per-observation log-likelihoods (estfun, BHHH).
    like_fn <- function(x, per_obs = FALSE) {
      ## Width of the sigma_v block; 1 unless `vhet` was given, in which case
      ## every index after it shifts by nzv - 1.
      nzv <- n_zv_vars
      if (model_name %in% c("ZISF")) {
        x_x_vec <- x[(nzv + 2L) + seq_len(n_x_vars)]
      }
      if (model_name %in% c("ZISF_Z")) {
        x_x_vec <- x[(nzv + 1L) + seq_len(n_x_vars)]
      }

      eps <- (inefdec_n * (Y - as.matrix(data_i_vars) %*% x_x_vec))

      if (model_name == "ZISF") {
        gamma <- x[1]
        ## exp(-|gamma|), so the likelihood is EXACTLY symmetric in gamma and
        ## the optimizer may legitimately return either sign.
        prob <- exp(-abs(gamma))
        .sv <- .zi_sigv(x[1L + seq_len(nzv)])
        sigv <- .sv$sigv
        sigvsq <- .sv$sigvsq
        sigusq <- x[1L + nzv + 1L]^2
        sigu <- sqrt(sigusq)

        lambda <- sigu / sigv
        sigsq <- sigvsq + sigusq
        sig <- sqrt(sigsq)

        f1 <- -0.5 * log(2 * pi * sigvsq) - (0.5 / sigvsq) * eps^2
        f2 <- log(2 / sig) + dnorm(-eps / sig,
          log = TRUE
        ) + pnorm(-eps * lambda / sig, log.p = TRUE)
        ## Mixed on the LOG scale.
        like <- .log_add2(log(prob) + f1, log1p(-prob) + f2)
      }

      if (model_name == "ZISF_Z") {
        ## lets put gammas last
        gamma <- x[(nzv + 1L + n_x_vars) + seq_len(n_z_vars)]

        ## plogis(), not exp(eta)/(1+exp(eta)): the explicit form overflows to
        ## Inf/Inf = NaN once eta passes ~710.
        if (logit) {
          prob <- plogis(data_z %*% gamma)
        }
        ## NOTE: this is pnorm(eta)/(1+pnorm(eta)), which is bounded ABOVE BY
        ## 0.5 -- it is not the probit link.
        if (!logit) {
          prob <- pnorm(data_z %*% gamma) / (1 + pnorm(data_z %*% gamma))
        }

        .sv <- .zi_sigv(x[seq_len(nzv)])
        sigv <- .sv$sigv
        sigvsq <- .sv$sigvsq
        sigusq <- x[nzv + 1L]^2
        sigu <- sqrt(sigusq)

        lambda <- sigu / sigv
        sigsq <- sigvsq + sigusq
        sig <- sqrt(sigsq)

        f1 <- -0.5 * log(2 * pi * sigvsq) - (0.5 / sigvsq) * eps^2
        f2 <- log(2 / sig) + dnorm(-eps / sig,
          log = TRUE
        ) + pnorm(-eps * lambda / sig, log.p = TRUE)
        like <- .log_add2(log(prob) + f1, log1p(-prob) + f2)
      }


      like[like == -Inf] <- -.SFA_CONSTANTS$NONFINITE_PENALTY / length(like)
      like[like == Inf] <- -.SFA_CONSTANTS$NONFINITE_PENALTY / length(like)
      like[is.nan(like)] <- -.SFA_CONSTANTS$NONFINITE_PENALTY / length(like)
      ## The barrier above leaves NA untouched; per_obs must return one row
      ## per observation, so anything still non-finite is floored here rather
      ## than dropped the way the summed branch drops it.
      if (isTRUE(per_obs)) {
        like[!is.finite(like)] <- -.SFA_CONSTANTS$NONFINITE_PENALTY /
          length(like)
        return(like)
      }

      return(-sum(like[is.finite(like)]))
    }

    .u <- starts_cs$units
    if (!is.null(vhet)) .u <- .splice(.u, .unit_z(Zv))
    like_fn <- .with_units(like_fn, .u)
    start_time <- .start_time()

    ## Multi-start over the mixing parameter, for the same reason NG has one.
    if (identical(model_name, "ZISF") && isFALSE(is.numeric(start_val))) {
      .zi_cand <- lapply(c(0.1, 0.3, 0.7, 1.5), function(g) {
        replace(
          start_v, 1L,
          g
        )
      })
      .zi_cand <- c(list(start_v), .zi_cand)
      .zi_obj <- vapply(.zi_cand, function(z) {
        tryCatch(
          {
            v <- like_fn(z)
            if (is.finite(v)) v else Inf
          },
          error = function(e) Inf
        )
      }, numeric(1))
      if (any(is.finite(.zi_obj))) {
        .zi_fits <- Filter(Negate(is.null), lapply(
          order(.zi_obj)[seq_len(min(3L, sum(is.finite(.zi_obj))))],
          function(i) {
            tryCatch(suppressWarnings(.optim_u(.zi_cand[[i]], like_fn,
              method = "L-BFGS-B", lower = lower_bob,
              control = list(maxit = 200)
            )), error = function(e) NULL)
          }
        ))
        .zi_fits <- Filter(function(o) is.finite(o$value), .zi_fits)
        if (length(.zi_fits)) {
          start_v <- .zi_fits[[which.min(vapply(
            .zi_fits, function(o) o$value,
            numeric(1)
          ))]]$par
        }
      }
    }

    ## ZISF_Z has the same problem through its regime link: a spurious basin
    ## about 40 log-likelihood units low (gap A31). Try several link intercepts
    ## with zero slopes, polish the best three, keep the best.
    if (identical(model_name, "ZISF_Z") && isFALSE(is.numeric(start_val))) {
      .gi <- (n_zv_vars + 1L + n_x_vars) + seq_len(n_z_vars)
      .zz_cand <- lapply(c(-2, -0.4, 0.4, 2), function(g0) {
        replace(start_v, .gi, c(g0, rep(0, length(.gi) - 1L)))
      })
      .zz_cand <- c(list(start_v), .zz_cand)
      .zz_obj <- vapply(.zz_cand, function(z) {
        tryCatch(
          {
            v <- like_fn(z)
            if (is.finite(v)) v else Inf
          },
          error = function(e) Inf
        )
      }, numeric(1))
      if (any(is.finite(.zz_obj))) {
        .zz_fits <- Filter(Negate(is.null), lapply(
          order(.zz_obj)[seq_len(min(3L, sum(is.finite(.zz_obj))))],
          function(i) {
            tryCatch(suppressWarnings(.optim_u(.zz_cand[[i]], like_fn,
              method = "L-BFGS-B", lower = lower_bob,
              control = list(maxit = 200)
            )), error = function(e) NULL)
          }
        ))
        .zz_fits <- Filter(function(o) is.finite(o$value), .zz_fits)
        if (length(.zz_fits)) {
          start_v <- .zz_fits[[which.min(vapply(
            .zz_fits, function(o) o$value,
            numeric(1)
          ))]]$par
        }
      }
    }

    opt_bobyqa <- .opt_bobyqa(
      fn = like_fn, start_v = start_v,
      lower_bobyqa = lower_bob, maxit.bobyqa = maxit.bobyqa, bob_tf = TRUE,
      verbose = verbose
    )
    start_v <- opt_bobyqa$start_v
    start_feval <- opt_bobyqa$start_feval
    bob1 <- opt_bobyqa$bob1

    ## .lower_start() lays its bound vectors out from the HOMOSKEDASTIC
    ## parameter
    ## order.
    .ls_het <- function(differ) {
      lo <- start_v - differ
      lo[.i_su] <- .0000001
      up <- start_v + differ
      list(
        lower1 = lo, upper1 = up,
        upper1_open = replace(up, .i_su, Inf)
      )
    }
    lower_start <- if (is.null(vhet)) {
      .lower_start(start_v, model_name, differ = 1)
    } else {
      .ls_het(1)
    }

    opt_psoptim <- .opt_psoptim(
      fn = like_fn, start_v, lower_psoptim = lower_start$lower1,
      rand.psoptim = rand.psoptim,
      upper_psoptim = lower_start$upper1, maxit.psoptim, psopt_tf = PSopt,
      rand.order = FALSE, verbose = verbose
    )
    start_v <- opt_psoptim$start_v
    start_feval <- opt_psoptim$start_feval
    opt00 <- opt_psoptim$opt00

    lower_start <- if (is.null(vhet)) {
      .lower_start(start_v, model_name, differ = 0.5)
    } else {
      .ls_het(0.5)
    }
    opt_optim <- .opt_optim(
      fn = like_fn, start_v = start_v, lower_optim = lower_start$lower1,
      upper_optim = lower_start$upper1_open, maxit.optim = maxit.optim,
      opt.TF = optHessian, method = Method, optHessian = TRUE, verbose = verbose
    )
    start_v <- opt_optim$start_v
    start_feval <- opt_optim$start_feval
    opt <- .polish_fit(like_fn, opt_optim$opt, lower_bob, optHessian)

    ## The panel89 "ZISF_Z" example stopped 169 log-likelihood units short on
    ## this box, with an uncentred z.
    if (optHessian == TRUE) {
      .ob <- .polish_off_box(
        opt, lower_start, lower_bob, like_fn, maxit.optim,
        Method, verbose
      )
      if (!is.null(.ob)) {
        opt <- .ob$opt
        start_v <- .ob$start_v
        start_feval <- .ob$start_feval
      }
    }

    end_time <- .end_time(start_time)
    if (optHessian == FALSE & PSopt == FALSE) {
      opt <- .as_optim(bob1)
      st_err <- rep(NA, length(opt$par))
    }

    if (optHessian == FALSE & PSopt == TRUE) {
      opt <- opt00
      st_err <- rep(NA, length(opt$par))
    }

    if (optHessian == TRUE) {
      ## The colMeans test catches an all-zero Hessian only; a singular but
      ## non-zero one made solve() error and discard a finished fit (A65).
      st_err <- if (isTRUE(as.numeric(sum(colMeans(opt$hessian))) == 0)) {
        rep(NA, length(opt$par))
      } else {
        tryCatch(suppressWarnings(sqrt(diag(.solve_hessian(opt$hessian)))),
          error = function(e) rep(NA_real_, length(opt$par))
        )
      }
    }
    t_val <- opt$par / st_err
    out[1, ] <- opt$par
    out[2, ] <- st_err
    out[3, ] <- t_val

    ## suppressWarnings() above discards R's own "NaNs produced", which was the
    ## only signal that a standard error had gone missing (A65).
    .sm <- if (optHessian == TRUE) {
      .se_missing_report(
        out["st_err", ], colnames(out), opt$hessian,
        paste0("zsfm(model_name = \"", model_name, "\"): ")
      )
    } else {
      NULL
    }
    if (!is.null(.sm)) warning(.sm$message, call. = FALSE)

    ## JLMS
    if (model_name %in% c("ZISF", "ZISF_Z")) {
      ## Branch on the MODEL, not on is.na(n_z_vars).
      nzv <- n_zv_vars
      if (model_name == "ZISF") {
        beta <- opt$par[-seq_len(nzv + 2L)]
        z <- 1
        gamma <- opt$par[1]
        ## exp(-|gamma|), matching the likelihood that was actually maximised.
        prob <- exp(-abs(gamma))

        .sv <- .zi_sigv(opt$par[1L + seq_len(nzv)])
        sigvsq <- .sv$sigvsq
        sigusq <- opt$par[1L + nzv + 1L]^2
      }

      if (model_name == "ZISF_Z") {
        beta <- opt$par[(nzv + 1L) + seq_len(n_x_vars)]
        ## lets put gammas last
        gamma <- opt$par[(nzv + 1L + n_x_vars) + seq_len(n_z_vars)]

        if (logit) {
          prob <- plogis(data_z %*% gamma)
        }
        if (!logit) {
          prob <- pnorm(data_z %*% gamma) / (1 + pnorm(data_z %*% gamma))
        }

        .sv <- .zi_sigv(opt$par[seq_len(nzv)])
        sigvsq <- .sv$sigvsq
        sigusq <- opt$par[nzv + 1L]^2
      }

      eps <- (inefdec_n * (Y - as.matrix(data_i_vars) %*% beta))
      sigv <- .sv$sigv
      sigu <- sqrt(sigusq)

      ## Reparametrize the log-likelihood function
      lambda <- sigu / sigv
      sigsq <- sigvsq + sigusq
      sig <- sqrt(sigsq)

      ## Now the likelihood function, on the log scale as above so that the
      ## posterior probability stays a ratio of quantities that cannot
      ## underflow.
      f1 <- -0.5 * log(2 * pi * sigvsq) - (0.5 / sigvsq) * eps^2
      f2 <- log(2 / sig) + dnorm(-eps / sig,
        log = TRUE
      ) + pnorm(-eps * lambda / sig, log.p = TRUE)
      l_eff <- log(prob) + f1 ## efficient-regime contribution
      l_ineff <- log1p(-prob) + f2 ## inefficient-regime contribution
      log_f <- .log_add2(l_eff, l_ineff)

      post.prob <- exp(l_eff - log_f)
      mustar <- -eps * sigusq / sigsq
      sigstarsq <- sigusq * sigvsq / (sigusq + sigvsq)
      sigstar <- sqrt(sigstarsq)
      zz <- mustar / sigstar
      ## In logs: dnorm(zz) / pnorm(zz) is 0 / 0 below zz ~ -37 (gap A30).
      jlms <- .jlms_u(mustar, sigstar)
      ## Over BOTH regimes (gap A88)
      u_hat <- as.numeric((1 - post.prob) * jlms)
      exp_u_hat <- as.numeric(post.prob + (1 - post.prob) *
        .te_battese_coelli(mustar, sigstar))
    }

    if (model_name %in% c("ZISF", "ZISF_Z")) {
      results <- list(
        ## Plain vectors: as n x 1 matrices with column name "y" they named
        ## their column "y" in a data.frame().
        t(out), c(opt), end_time, start_v, model_name, formula,
        as.numeric(jlms), as.numeric(post.prob),
        out["par", ], out["st_err", ], out["t-val", ], call
      )
      class(results) <- "sfareg"
      names(results) <- c(
        "out", "opt", "total_time", "start_v", "model_name", "formula", "jlms",
        "post.prob",
        "coefficients", "std.errors", "t.values", "call"
      )
      results$inefdec <- isTRUE(inefdec)
      ## Appended, not rebuilt: re-listing twelve values against twelve names
      ## to add one field is how a misalignment gets introduced.
      if (!is.null(.sm)) results$se_unresolved <- .sm
      results$u_hat <- u_hat
      results$exp_u_hat <- exp_u_hat
      ## Rows actually used, not rows supplied: bread() scales by this.
      results$nobs <- length(as.numeric(Y))
      results$anchor_resid <- .sfa_anchor_resid(data_i_vars, Y)
      ## Optionally retain the objective, so estfun()/vcov(type = "bhhh") and
      ## sfa_diagnostics() can difference it after the fact.
      if (isTRUE(keep_objective)) results$objective <- like_fn
      ## With `vhet` given there is no single sigma_v row in out[, "par"] --
      ## those rows are COEFFICIENTS -- so the fitted per-observation scale is
      ## stored rather than left to be rebuilt from the deltas.
      if (!is.null(vhet)) {
        results$vhet <- vhet
        results$sigma_v <- as.numeric(sigv)
      }
    }
    return(.sfa_keep_data(results, data_supplied))
  } else {
    stop(paste0(
      "model_name '", model_name, "' is a recognized choice for zsfm() but ",
      "has no implementation branch. ",
      "Valid choices are: \"ZISF\", \"ZISF_Z\"."
    ), call. = FALSE)
  }
}
