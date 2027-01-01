lcsfm <- function(formula,
                  model_name = c("LCM", "LCM_Z", "LCM_CN"),
                  data,
                  n_class = 2,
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
                  penalty_c = 0,
                  upper = NA,
                  Method = "L-BFGS-B",
                  verbose = FALSE,
                  keep_objective = FALSE,
                  rand.psoptim = NULL,
                  classhet = NULL,
                  ...) {
  .sfa_reject_dots(match.call(expand.dots = FALSE)$..., "lcsfm", parent.frame())
  ## call/model_name resolution ahead of .check_model_formula_pipes() -- see
  ## sfm.R's identical fix for why.
  call <- match.call()
  data_supplied <- if (!missing(data)) data
  model_name <- .match_model_name(model_name, eval(formals()$model_name))

  if (length(n_class) != 1L || !is.finite(n_class) ||
    n_class != as.integer(n_class) || n_class < 2L) {
    stop("lcsfm(): `n_class` must be a single integer >= 2; got ",
      paste(deparse(n_class), collapse = " "), ".",
      call. = FALSE
    )
  }
  n_class <- as.integer(n_class)

  .validate_sfa_call(formula, data, "lcsfm",
    maxit = list(
      maxit.bobyqa = maxit.bobyqa, maxit.psoptim = maxit.psoptim,
      maxit.optim = maxit.optim
    ),
    flags = list(optHessian = optHessian, PSopt = PSopt, inefdec = inefdec)
  )

  ## A determinant block may be written as a pipe segment or as a named
  ## argument.
  formula <- .sfa_splice_het_formula(
    formula, model_name, list(classhet = classhet),
    "lcsfm"
  )
  .check_model_formula_pipes(formula, model_name)
  .check_optim_method(Method)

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
  x_vars_vec <- DR1$x_vars_vec
  n_x_vars <- DR1$n_x_vars
  fancy_vars <- DR1$fancy_vars
  fancy_vars_z <- DR1$fancy_vars_z
  n_z_vars <- DR1$n_z_vars
  N <- DR1$N
  data_z <- DR1$data_z
  if (length(unlist(form_parts)) > 3) {
    n_z_vars <- DR1$n_z_vars
    z_vars <- DR1$z_vars
  }

  starts_cs <- start_cs(formula_x, data_orig, x_vars_vec, intercept, model_name,
    n_x_vars, start_val, n_z_vars, z_vars,
    n_class = n_class
  )

  lower_bob <- starts_cs$lower_bob
  out <- starts_cs$out
  start_v <- starts_cs$start_v
  ## A wrong length used to stop inside the optimizer with "length(lower) == n
  ## is not TRUE".
  if (isTRUE(is.numeric(start_val)) &&
    (length(start_val) != ncol(out) || any(!is.finite(start_val)))) {
    stop("lcsfm(): `start_val` must be ", ncol(out), " finite numbers, in the ",
      "order ", paste(colnames(out), collapse = ", "), "; it has length ",
      length(start_val), ".",
      call. = FALSE
    )
  }

  DR2 <- data_proc2(data, data_x, fancy_vars, fancy_vars_z, data_z, y_var,
    x_vars_vec,
    halton_num = NA, individual = NA, N, model_name, rand.gtre = NULL
  )

  data <- DR2$data
  Y <- DR2$Y
  data_i_vars <- DR2$data_i_vars

  ## Latent class frontier (Greene 2005; Orea and Kumbhakar 2004; Caudill 2003):
  ## J technologies, class unobserved, log L_i = log sum_j P(j | q_i)
  ## f_j(eps_ij). "LCM" fixes the class probabilities, "LCM_Z" models them. The
  ## note is the file notes/code_history/lcsfm.md.
  if (length(penalty_c) != 1L || !is.numeric(penalty_c) ||
    !is.finite(penalty_c) ||
    penalty_c < 0) {
    stop("lcsfm(): `penalty_c` must be a single finite number >= 0.",
      call. = FALSE
    )
  }
  if (penalty_c > 0 && identical(model_name, "LCM_Z")) {
    stop("lcsfm(): `penalty_c` applies to the unconditional class ",
      "probabilities, which \"LCM_Z\" makes depend on covariates. The ",
      "modified-likelihood result of Chen et al. (2001) is stated for a ",
      "scalar mixing proportion, so it is offered for \"LCM\" only.",
      call. = FALSE
    )
  }

  ## LCM_CN, the contaminated normal frontier.
  if (identical(model_name, "LCM_CN")) {
    J <- n_class
    Xm <- as.matrix(data_i_vars)
    n_b <- n_x_vars
    ## Layout: [sigv_1..sigv_J, sigu, beta(1..n_b), logit(1..J-1)].
    .lcm_pos <- c(rep(TRUE, J + 1L), rep(FALSE, n_b + (J - 1L)))

    .cn_logf <- function(x) {
      sigv <- pmax(abs(x[seq_len(J)]), .SFA_CONSTANTS$MIN_POSITIVE)
      sigu <- max(abs(x[J + 1L]), .SFA_CONSTANTS$MIN_POSITIVE)
      b <- x[(J + 2L):(J + 1L + n_b)]
      eps <- inefdec_n * (Y - Xm %*% b)
      lf <- matrix(0, nrow = length(Y), ncol = J)
      for (j in seq_len(J)) {
        sig <- sqrt(sigv[j]^2 + sigu^2)
        lam <- sigu / sigv[j]
        z2 <- pmin(pmax(
          -eps * lam / sig,
          .SFA_CONSTANTS$CLIP_Z1_LOWER
        ), .SFA_CONSTANTS$CLIP_Z1_UPPER)
        lf[, j] <- log(2) - log(sig) +
          stats::dnorm(eps / sig, log = TRUE) +
          stats::pnorm(z2, log.p = TRUE)
      }
      lf
    }

    ## Constant class probabilities: the contamination share is a scalar, which
    ## is the whole point of the restriction.
    .cn_logpi <- function(x) {
      d0 <- J + 1L + n_b
      eta <- matrix(0, nrow = length(Y), ncol = J)
      if (J > 1L) {
        for (j in seq_len(J - 1L)) {
          eta[, j] <- pmin(pmax(
            x[d0 + j],
            -.SFA_CONSTANTS$EXP_CLIP_UPPER
          ), .SFA_CONSTANTS$EXP_CLIP_UPPER)
        }
      }
      eta - .log_row_sum_exp(eta)
    }

    .cn_penalty <- function(x) {
      if (!isTRUE(penalty_c > 0)) {
        return(0)
      }
      penalty_c * (J * log(J) + sum(.cn_logpi(x)[1L, ]))
    }

    like_fn <- function(x, per_obs = FALSE) {
      like <- .log_row_sum_exp(.cn_logpi(x) + .cn_logf(x))
      like[!is.finite(like)] <- -.SFA_CONSTANTS$NONFINITE_PENALTY / length(like)
      if (isTRUE(per_obs)) {
        return(like)
      }
      -(sum(like[is.finite(like)]) + .cn_penalty(x))
    }

    like_fn <- .with_units(like_fn, starts_cs$units)
    start_time <- .start_time()
    opt_bobyqa <- .opt_bobyqa(
      fn = like_fn, start_v = start_v, lower_bobyqa = lower_bob,
      maxit.bobyqa = maxit.bobyqa, bob_tf = TRUE, verbose = verbose
    )
    start_v <- opt_bobyqa$start_v
    bob1 <- opt_bobyqa$bob1

    attr(start_v, "lcm_pos") <- .lcm_pos
    lower_start <- .lower_start(start_v, "LCM", width = .SFA_CONSTANTS$BOX_WIDE)
    opt_psoptim <- .opt_psoptim(
      fn = like_fn, start_v, lower_psoptim = lower_start$lower1,
      rand.psoptim = rand.psoptim, upper_psoptim = lower_start$upper1,
      maxit.psoptim, psopt_tf = PSopt, rand.order = FALSE, verbose = verbose
    )
    start_v <- opt_psoptim$start_v
    opt00 <- opt_psoptim$opt00

    attr(start_v, "lcm_pos") <- .lcm_pos
    lower_start <- .lower_start(start_v, "LCM",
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

    ## Without the final stage there is no optim() result; keep the stage that
    ## did run, as the LCM/LCM_Z block below does (gap A52).
    if (optHessian == FALSE) {
      opt <- if (PSopt == TRUE) opt00 else .as_optim(bob1)
    }

    ## The scales enter through abs(), so their sign is not identified and the
    ## optimizer may return either. Report the magnitude.
    .scale_at <- which(.lcm_pos)
    start_v[.scale_at] <- abs(start_v[.scale_at])
    st_err <- if (is.null(opt$hessian) || all(!is.finite(opt$hessian)) ||
      isTRUE(as.numeric(sum(colMeans(opt$hessian))) == 0)) {
      rep(NA_real_, length(start_v))
    } else {
      ## Those tests catch a missing or all-zero Hessian only; a singular but
      ## non-zero one made solve() error and discard a finished fit (A65).
      tryCatch(suppressWarnings(sqrt(diag(.solve_hessian(opt$hessian)))),
        error = function(e) rep(NA_real_, length(start_v))
      )
    }
    out[1, ] <- start_v
    out[2, ] <- st_err
    out[3, ] <- out[1, ] / out[2, ]
    rownames(out) <- c("par", "st_err", "t-val")

    ## suppressWarnings() above discards R's own "NaNs produced".
    .sm <- if (optHessian == TRUE) {
      .se_missing_report(
        out["st_err", ], colnames(out), opt$hessian,
        paste0("lcsfm(model_name = \"", model_name, "\"): ")
      )
    } else {
      NULL
    }
    if (!is.null(.sm)) warning(.sm$message, call. = FALSE)

    lpi <- .cn_logpi(start_v)
    class_prob <- colMeans(exp(lpi))
    names(class_prob) <- paste0("class", seq_len(J))
    post <- exp(lpi + .cn_logf(start_v) -
      .log_row_sum_exp(lpi + .cn_logf(start_v)))
    colnames(post) <- paste0("class", seq_len(J))
    .pen <- .cn_penalty(start_v)

    ## Efficiency: each component is an NHN posterior with its own sigma_v and
    ## the common sigma_u, so E[u | e] and E[exp(-u) | e] are the
    ## component-probability-weighted mixtures of the closed forms.
    sigv_cn <- pmax(abs(start_v[seq_len(J)]), .SFA_CONSTANTS$MIN_POSITIVE)
    sigu_cn <- max(abs(start_v[J + 1L]), .SFA_CONSTANTS$MIN_POSITIVE)
    eps_cn <- as.numeric(inefdec_n * (Y - Xm %*% start_v[(J + 2L):(J + 1L +
      n_b)]))
    jlms_class <- bc_class <- matrix(0, nrow = length(Y), ncol = J)
    for (j in seq_len(J)) {
      ss <- sigv_cn[j]^2 + sigu_cn^2
      ms <- -eps_cn * sigu_cn^2 / ss
      st <- sqrt(sigu_cn^2 * sigv_cn[j]^2 / ss)
      jlms_class[, j] <- .jlms_u(ms, st)
      bc_class[, j] <- .te_battese_coelli(ms, st)
    }

    results <- list(
      t(out), c(opt), end_time, start_v, model_name, formula, post, J,
      ## MINUS .pen, not plus -- see the identical correction in the
      ## LCM/LCM_Z block below. like_fn returns -(L + P), so -opt$value is
      ## L + P and the plain log-likelihood is -opt$value - P.
      class_prob, .pen, -opt$value - .pen, penalty_c,
      out["par", ], out["st_err", ], out["t-val", ], call
    )
    class(results) <- "sfareg"
    names(results) <- c(
      "out", "opt", "total_time", "start_v", "model_name", "formula",
      "post.prob", "n_class", "class_prob",
      "penalty", "logLik_unpenalised", "penalty_c",
      "coefficients", "std.errors", "t.values", "call"
    )
    results$inefdec <- isTRUE(inefdec)
    results$jlms <- rowSums(post * jlms_class)
    results$exp_u_hat <- rowSums(post * bc_class)
    ## Appended, not rebuilt: re-listing a long vector against a long name
    ## vector to add one field is how a misalignment gets introduced.
    if (!is.null(.sm)) results$se_unresolved <- .sm
    ## Rows actually used, not rows supplied: bread() scales by this.
    results$nobs <- length(as.numeric(Y))
    ## Optionally retain the objective.
    if (isTRUE(keep_objective)) results$objective <- like_fn
    return(.sfa_keep_data(results, data_supplied))
  }

  if (model_name %in% c("LCM", "LCM_Z")) {
    J <- n_class
    blk <- 2L + n_x_vars ## sigv, sigu, beta for one class
    Xm <- as.matrix(data_i_vars)
    Qm <- if (model_name == "LCM") {
      matrix(1, nrow = length(Y), ncol = 1L)
    } else {
      as.matrix(data_z)
    }
    n_q <- ncol(Qm)
    ## Which entries of the parameter vector are scales, and so bounded below
    ## by zero. .lower_start() reads this off the attribute rather than by
    ## index,
    ## because the layout depends on J and on the number of regressors.
    .lcm_pos <- c(
      rep(c(TRUE, TRUE, rep(FALSE, n_x_vars)), J),
      rep(FALSE, (J - 1L) * n_q)
    )

    ## Class-wise log densities: an N x J matrix of log f_j(eps_ij).
    .lcm_logf <- function(x) {
      lf <- matrix(0, nrow = length(Y), ncol = J)
      for (j in seq_len(J)) {
        i0 <- (j - 1L) * blk
        sigv <- abs(x[i0 + 1L])
        sigu <- abs(x[i0 + 2L])
        b_j <- x[(i0 + 3L):(i0 + blk)]
        sigv <- max(sigv, .SFA_CONSTANTS$MIN_POSITIVE)
        sigu <- max(sigu, .SFA_CONSTANTS$MIN_POSITIVE)
        sig <- sqrt(sigv^2 + sigu^2)
        lam <- sigu / sigv
        eps <- inefdec_n * (Y - Xm %*% b_j)
        z2 <- pmin(pmax(
          -eps * lam / sig,
          .SFA_CONSTANTS$CLIP_Z1_LOWER
        ), .SFA_CONSTANTS$CLIP_Z1_UPPER)
        ## log.p / log = TRUE rather than log(pnorm(.))
        lf[, j] <- log(2) - log(sig) +
          stats::dnorm(eps / sig, log = TRUE) +
          stats::pnorm(z2, log.p = TRUE)
      }
      lf
    }

    ## Multinomial-logit log class probabilities, class J the reference.
    .lcm_logpi <- function(x) {
      eta <- matrix(0, nrow = length(Y), ncol = J)
      if (J > 1L) {
        d0 <- J * blk
        for (j in seq_len(J - 1L)) {
          d_j <- x[(d0 + (j - 1L) * n_q + 1L):(d0 + j * n_q)]
          eta[, j] <- pmin(pmax(
            Qm %*% d_j,
            -.SFA_CONSTANTS$EXP_CLIP_UPPER
          ), .SFA_CONSTANTS$EXP_CLIP_UPPER)
        }
      }
      eta - .log_row_sum_exp(eta)
    }

    ## Chen et al. (2001)'s penalty c log(J^J prod p_j), for L3's modified LR
    ## test: keeps every class probability off 0 and 1, and is exactly 0 at
    ## equal probabilities. "LCM" only.
    .lcm_penalty <- function(x) {
      if (!isTRUE(penalty_c > 0)) {
        return(0)
      }
      lp <- .lcm_logpi(x)[1L, ]
      penalty_c * (J * log(J) + sum(lp))
    }

    like_fn <- function(x, per_obs = FALSE) {
      like <- .log_row_sum_exp(.lcm_logpi(x) + .lcm_logf(x))
      like[!is.finite(like)] <- -.SFA_CONSTANTS$NONFINITE_PENALTY / length(like)
      if (isTRUE(per_obs)) {
        return(like)
      }
      -(sum(like[is.finite(like)]) + .lcm_penalty(x))
    }

    like_fn <- .with_units(like_fn, starts_cs$units)
    start_time <- .start_time()

    ## The three-stage pipeline from one start, as a function so the boundary
    ## restart below can rerun it.
    .run_pipe <- function(sv) {
      opt_bobyqa <- .opt_bobyqa(
        fn = like_fn, start_v = sv, lower_bobyqa = lower_bob,
        maxit.bobyqa = maxit.bobyqa, bob_tf = TRUE, verbose = verbose
      )
      sv <- opt_bobyqa$start_v
      ## .lower_start() needs the block structure back; the optimizer stages
      ## return a bare numeric and drop attributes, so re-attach it at each
      ## call.
      attr(sv, "lcm_pos") <- .lcm_pos
      lower_start <- .lower_start(sv, model_name,
        width = .SFA_CONSTANTS$BOX_WIDE
      )
      opt_psoptim <- .opt_psoptim(
        fn = like_fn, sv, lower_psoptim = lower_start$lower1,
        rand.psoptim = rand.psoptim, upper_psoptim = lower_start$upper1,
        maxit.psoptim, psopt_tf = PSopt, rand.order = FALSE, verbose = verbose
      )
      sv <- opt_psoptim$start_v
      attr(sv, "lcm_pos") <- .lcm_pos
      lower_start <- .lower_start(sv, model_name,
        width = .SFA_CONSTANTS$BOX_FINAL
      )
      opt_optim <- .opt_optim(
        fn = like_fn, start_v = sv, lower_optim = lower_start$lower1,
        upper_optim = lower_start$upper1_open, maxit.optim = maxit.optim,
        opt.TF = optHessian, method = Method, optHessian = TRUE,
        verbose = verbose
      )
      opt <- opt_optim$opt
      list(
        start_v = if (isTRUE(optHessian)) opt$par else opt_optim$start_v,
        bob1 = opt_bobyqa$bob1, opt00 = opt_psoptim$opt00, opt = opt
      )
    }
    start0 <- start_v
    ## The first fit is polished as before; restarts run unpolished and only
    ## the best is polished (#224).
    .pol <- function(r) {
      if (isTRUE(optHessian)) {
        r$opt <- .polish_fit(like_fn, r$opt, lower_bob, optHessian)
        r$start_v <- r$opt$par
      }
      r
    }
    .fit <- .pol(.run_pipe(start_v))

    ## A class whose final sigma_u or sigma_v has collapsed to ~0 is restarted
    ## off the boundary three ways; the best objective is kept (gap A111).
    if (isFALSE(is.numeric(start_val))) {
      .x <- .fit$start_v
      .col <- vapply(seq_len(J), function(j) {
        sc <- abs(.x[(j - 1L) * blk + 1:2])
        min(sc) < 0.02 * sqrt(sum(sc^2))
      }, logical(1))
      if (any(.col)) {
        .best_f <- like_fn(.x)
        .best_r <- NULL
        .best_rf <- Inf
        for (k in 1:3) {
          z <- as.numeric(.x)
          for (j in which(.col)) {
            ii <- (j - 1L) * blk + 1:2
            sc <- abs(z[ii])
            z[ii] <- switch(k,
              rep(sqrt(sum(sc^2) / 2), 2), # split the composed scale evenly
              abs(start0[ii]), # this class's default start
              rev(sc)
            ) # swap sigma_v and sigma_u
          }
          r <- tryCatch(.run_pipe(z), error = function(e) NULL)
          f <- if (is.null(r)) Inf else like_fn(r$start_v)
          if (is.finite(f) && f < .best_rf) {
            .best_r <- r
            .best_rf <- f
          }
        }
        if (!is.null(.best_r)) {
          .best_r <- .pol(.best_r)
          f <- like_fn(.best_r$start_v)
          if (is.finite(f) && f < .best_f) .fit <- .best_r
        }
      }
    }
    start_v <- .fit$start_v
    bob1 <- .fit$bob1
    opt00 <- .fit$opt00
    opt <- .fit$opt

    end_time <- .end_time(start_time)

    if (optHessian == FALSE && PSopt == FALSE) {
      opt <- .as_optim(bob1)
      st_err <- rep(NA, length(opt$par))
    }
    if (optHessian == FALSE && PSopt == TRUE) {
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
    ## The two scales per class enter the likelihood through abs(), so their
    ## sign is not identified and the optimizer may return either. Report the
    ## magnitude, which is what the model is about.
    .scale_at <- which(.lcm_pos)
    opt$par[.scale_at] <- abs(opt$par[.scale_at])

    t_val <- opt$par / st_err
    out[1, ] <- opt$par
    out[2, ] <- st_err
    out[3, ] <- t_val

    ## As above: the only signal was the warning suppressWarnings() ate (A65).
    .sm <- if (optHessian == TRUE) {
      .se_missing_report(
        out["st_err", ], colnames(out), opt$hessian,
        paste0("lcsfm(model_name = \"", model_name, "\"): ")
      )
    } else {
      NULL
    }
    if (!is.null(.sm)) warning(.sm$message, call. = FALSE)

    ## Posterior class probabilities P(j | i), which weight the
    ## class-conditional JLMS scores: the firm's frontier is uncertain, so no
    ## single modal-class score is reported.
    lf <- .lcm_logf(opt$par)
    lpi <- .lcm_logpi(opt$par)
    log_f <- .log_row_sum_exp(lpi + lf)
    post.prob <- exp((lpi + lf) - log_f)
    colnames(post.prob) <- paste0("class", seq_len(J))

    jlms_class <- bc_class <- matrix(0, nrow = length(Y), ncol = J)
    for (j in seq_len(J)) {
      i0 <- (j - 1L) * blk
      sigv <- max(abs(opt$par[i0 + 1L]), .SFA_CONSTANTS$MIN_POSITIVE)
      sigu <- max(abs(opt$par[i0 + 2L]), .SFA_CONSTANTS$MIN_POSITIVE)
      b_j <- opt$par[(i0 + 3L):(i0 + blk)]
      eps <- inefdec_n * (Y - Xm %*% b_j)
      sigsq <- sigv^2 + sigu^2
      mustar <- -eps * sigu^2 / sigsq
      sigstar <- sqrt(sigu^2 * sigv^2 / sigsq)
      jlms_class[, j] <- .jlms_u(mustar, sigstar)
      bc_class[, j] <- .te_battese_coelli(mustar, sigstar)
    }
    colnames(jlms_class) <- paste0("class", seq_len(J))
    jlms <- rowSums(post.prob * jlms_class)
    ## E[exp(-u) | e] over the class mixture, for efficiency(type = "bc").
    exp_u_hat <- rowSums(post.prob * bc_class)
    class_assign <- max.col(post.prob, ties.method = "first")
    ## Prior (unconditional) class shares, averaged over the sample -- the
    ## number a reader wants when asking how big each technology group is.
    class_prob <- colMeans(exp(lpi))
    names(class_prob) <- paste0("class", seq_len(J))

    ## With penalty_c > 0 the optimizer maximised the MODIFIED likelihood.
    .pen <- .lcm_penalty(opt$par)
    results <- list(
      t(out), c(opt), end_time, start_v, model_name, formula, jlms, post.prob,
      jlms_class, class_assign, class_prob, J,
      ## MINUS .pen, not plus.
      .pen, -opt$value - .pen, penalty_c,
      out["par", ], out["st_err", ], out["t-val", ], call
    )
    class(results) <- "sfareg"
    names(results) <- c(
      "out", "opt", "total_time", "start_v", "model_name", "formula", "jlms",
      "post.prob", "jlms_class", "class", "class_prob", "n_class",
      "penalty", "logLik_unpenalised", "penalty_c",
      "coefficients", "std.errors", "t.values", "call"
    )
    results$inefdec <- isTRUE(inefdec)
    results$exp_u_hat <- exp_u_hat
    ## Appended, not rebuilt: re-listing a long vector against a long name
    ## vector to add one field is how a misalignment gets introduced.
    if (!is.null(.sm)) results$se_unresolved <- .sm
    ## Rows actually used, not rows supplied: bread() scales by this.
    results$nobs <- length(as.numeric(Y))
    ## Optionally retain the objective.
    if (isTRUE(keep_objective)) results$objective <- like_fn
    return(.sfa_keep_data(results, data_supplied))
  }


  stop(paste0(
    "model_name '", model_name, "' is a recognized choice for lcsfm() but has ",
    "no implementation branch. Valid choices are: \"LCM\", \"LCM_Z\"."
  ), call. = FALSE)
}
