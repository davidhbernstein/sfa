## Starting values: which optimizer leads, and the model-specific searches that
## improve on the moment starts.
.sfm_starts <- function(
  model_name, maxit.nlminb, maxit.optim, start_val, use.nlminb, use.bobyqa,
  robust, start_from, z_link, .z_sigma, .wts, inefdec_n, x_vars_vec, n_z_vars,
  starts_cs, beta_0_st, beta_hat, epsilon_hat, lower_bob, start_v, Zsh, i_sh,
  start_v_nhn, Y, data_i_vars, .Zz, like_fn
) {
  like_fn <- .with_units(like_fn, c(
    starts_cs$units,
    if (length(i_sh)) .unit_z(Zsh)
  ))
  start_time <- .start_time()

  ## NHN_Z/NE_Z: an uncentred z leaves a ridge between the delta intercept
  ## and slope that the bounded scaffold does not climb. Seed it from the
  ## unbounded log-scale fit of the same model (notes/code_history/sfm.md).
  if (model_name %in% c("NHN_Z", "NE_Z") && robust == "mle" &&
    !is.numeric(start_val) && is.null(start_from)) {
    .one <- matrix(1,
      nrow = length(as.numeric(Y)), 1L,
      dimnames = list(NULL, "(Intercept)")
    )
    .hf <- tryCatch(.sfm_het_fit(
      family = if (model_name == "NHN_Z") "halfnormal" else "exponential",
      Y = Y, X = as.matrix(data_i_vars), Zu = .Zz, Zv = .one, Zmu = .one,
      inefdec_n = inefdec_n, z_sigma = .z_sigma, z_link = z_link,
      x_names = x_vars_vec, maxit.nlminb = maxit.nlminb,
      maxit.optim = maxit.optim, optHessian = FALSE, wts = .wts
    ), error = function(e) NULL)
    if (!is.null(.hf)) {
      .p <- unname(.hf$opt$par)
      .nb <- ncol(as.matrix(data_i_vars))
      .cand <- c(
        .z_sigma(.p[.nb + 1]), .p[seq_len(.nb)],
        .p[.nb + 1 + seq_len(n_z_vars)]
      )
      .fc <- tryCatch(like_fn(.cand), error = function(e) NA_real_)
      if (length(.cand) == length(start_v) && is.finite(.fc) && .fc <
        like_fn(start_v)) {
        start_v <- .cand
      }
    }
    if (identical(use.nlminb, "auto")) use.nlminb <- TRUE
    if (identical(use.bobyqa, "auto")) use.bobyqa <- FALSE
  }

  ## Stage 1: nlminb.
  .nlminb_safe <- c("NHN", "NE", "NTN", "NU")
  if (identical(
    use.nlminb,
    "auto"
  )) {
    use.nlminb <- model_name %in% .nlminb_safe
  }
  if (identical(
    use.bobyqa,
    "auto"
  )) {
    use.bobyqa <- !(model_name %in% .nlminb_safe)
  }

  grad_fn <- if (model_name == "NHN" && robust == "mle") {
    function(p) .grad_nhn(p, Y, data_i_vars, inefdec_n, .wts)
  } else {
    NULL
  }

  ## tHN: multi-start is mandatory, not a refinement.
  thn_starts <- NULL
  if (model_name == "tHN") {
    .thn_try <- function(sv) {
      sv <- pmax(sv, lower_bob + 1e-8)
      o <- tryCatch(suppressWarnings(
        .optim_u(sv, like_fn,
          method = "L-BFGS-B", lower = lower_bob,
          control = list(maxit = 300)
        )
      ), error = function(e) NULL)
      if (is.null(o) || !is.finite(o$value)) NULL else o
    }
    .cand <- list(
      start_v, # OLS/moment start
      # inefficiency-heavy, heavy tail
      replace(start_v, 2:3, c(start_v[2] * 3.0, 4)),
      # near-normal, light inefficiency
      replace(start_v, 2:3, c(start_v[2] * 0.25, 25)),
      replace(start_v, 2:3, c(start_v[2] * 8.0, 2.5))
    ) # extreme one-sided
    .fits <- Filter(Negate(is.null), lapply(.cand, .thn_try))
    if (length(.fits)) {
      .obj <- vapply(.fits, function(o) o$value, numeric(1))
      .best <- .fits[[which.min(.obj)]]
      ## distinct optima, to within a tolerance on the objective
      .ndist <- length(unique(round(.obj - min(.obj), 4)))
      thn_starts <- list(
        n_tried = length(.cand), n_converged = length(.fits),
        objectives = -.obj, n_distinct = .ndist,
        best = -min(.obj)
      )
      if (.ndist > 1) {
        warning("sfm(model_name = \"tHN\"): the ", length(.fits),
          " starting ",
          "values that ",
          "converged reached ", .ndist, " distinct optima (log-likelihoods ",
          paste(signif(sort(-.obj, decreasing = TRUE), 8), collapse = ", "),
          "). The tHN likelihood is known to be bimodal in nu. The best is ",
          "returned; inspect $thn_starts and consider profiling over a grid ",
          "of fixed nu rather than reporting a single selected value.",
          call. = FALSE
        )
      }
      start_v <- .best$par
    }
  }

  ## Normal-gamma and normal-Nakagami multi-start. NNAK joined in issue #30:
  ## its likelihood has a mode at small shape that its single moment start
  ## (the half-normal point, m = 0.5) does not reach.
  ng_starts <- NULL
  ## The objective with its third parameter fixed, units carried along.
  .drop3 <- function(v) {
    u3 <- .units(like_fn, length(start_v))
    .with_units(function(p) like_fn(append(p, v, after = 2L)), u3[-3])
  }
  .ne_ref <- NULL
  ## NTN nests NHN at mu = 0, which is INTERIOR here.
  .nhn_ref <- NULL
  if (model_name == "NTN" && isFALSE(is.numeric(start_val))) {
    .k2 <- mean((epsilon_hat - mean(epsilon_hat))^2)
    .seeds <- c(list(append(start_v_nhn, 0, after = 2L)), lapply(
      c(0.1, 0.3, 0.5, 0.7, 0.9), function(w) {
        z <- start_v
        z[1:3] <- c(sqrt(w / (1 - w)), sqrt(.k2), 0)
        if (!is.na(beta_0_st)) {
          z[4] <- unname(beta_0_st) + inefdec_n * sqrt(w * .k2) * sqrt(2 / pi)
        }
        z
      }
    ))
    .nhn_fits <- lapply(.seeds, function(z) {
      z <- pmax(z, lower_bob + 1e-10)
      tryCatch(
        suppressWarnings(.optim_u(z[-3],
          .drop3(0),
          method = "L-BFGS-B", lower = lower_bob[-3] + 1e-10,
          control = list(maxit = 500)
        )),
        error = function(e) NULL
      )
    })
    .nhn_fits <- Filter(
      function(o) !is.null(o) && is.finite(o$value),
      .nhn_fits
    )
    if (length(.nhn_fits)) {
      .nh <- .nhn_fits[[which.min(vapply(
        .nhn_fits, function(o) o$value,
        numeric(1)
      ))]]
      .nhn_ref <- append(.nh$par, 0, after = 2L)
    }
  }
  if (model_name %in% c(
    "NG", "NNAK",
    "NW"
  ) && isFALSE(is.numeric(start_val))) {
    ## The builders assume a production frontier: give them the mirrored
    ## problem for a cost frontier and mirror the frontier part back.
    .cand <- switch(model_name,
      NG = .ng_start_candidates(
        inefdec_n * epsilon_hat,
        inefdec_n * beta_0_st, inefdec_n * beta_hat
      ),
      NNAK = .nnak_start_candidates(
        inefdec_n * epsilon_hat,
        inefdec_n * beta_0_st, inefdec_n * beta_hat
      ),
      NW = .nw_start_candidates(
        inefdec_n * epsilon_hat,
        inefdec_n * beta_0_st, inefdec_n * beta_hat
      )
    )
    .nf <- length(beta_hat) + !is.na(beta_0_st)
    .cand <- structure(lapply(.cand, function(z) {
      i <- length(z) - .nf + seq_len(.nf)
      z[i] <- inefdec_n * z[i]
      z
    }), n_main = attr(.cand, "n_main"))
    ## NNAK's variance-share candidates are ranked apart from the rest.
    .n_main <- attr(.cand, "n_main")
    .n_main <- if (is.null(.n_main)) length(.cand) else .n_main
    ## The candidates know nothing of the shape block; it starts at zero, not
    ## at whatever pmax() would recycle into it below.
    if (length(i_sh)) {
      .cand <- lapply(.cand, function(z) {
        c(z, rep(
          0,
          length(i_sh)
        ))
      })
    }
    .cand <- c(list(start_v), .cand)
    .is_extra <- seq_along(.cand) > 1L + .n_main
    .cand <- lapply(.cand, function(z) pmax(z, lower_bob + 1e-10))
    ## NG nests NE at shape 1 (issue #45).
    if (model_name == "NG") {
      .k2 <- mean((epsilon_hat - mean(epsilon_hat))^2)
      .ne_fits <- lapply(c(0.1, 0.3, 0.5, 0.7), function(w) {
        z <- start_v
        z[1:3] <- c(sqrt((1 - w) * .k2), sqrt(w * .k2), 1)
        if (!is.na(beta_0_st)) z[4] <- unname(beta_0_st) + inefdec_n * z[2]
        z <- pmax(z, lower_bob + 1e-10)
        tryCatch(
          suppressWarnings(.optim_u(z[-3],
            .drop3(1),
            method = "L-BFGS-B", lower = lower_bob[-3] + 1e-10,
            control = list(maxit = 500)
          )),
          error = function(e) NULL
        )
      })
      .ne_fits <- Filter(
        function(o) !is.null(o) && is.finite(o$value),
        .ne_fits
      )
      if (length(.ne_fits)) {
        .ne <- .ne_fits[[which.min(vapply(
          .ne_fits, function(o) o$value,
          numeric(1)
        ))]]
        .ne_ref <- append(.ne$par, 1, after = 2L)
      }
    }
    .obj <- vapply(.cand, function(z) {
      tryCatch(
        {
          v <- like_fn(z)
          if (is.finite(v)) v else Inf
        },
        error = function(e) Inf
      )
    }, numeric(1))
    if (any(is.finite(.obj))) {
      ## Polish the most promising few before choosing: a candidate can start
      ## in the right basin yet score worse than one that starts nearer a
      ## corner.
      .top <- function(idx, k) {
        idx <- idx[is.finite(.obj[idx])]
        idx[order(.obj[idx])][seq_len(min(k, length(idx)))]
      }
      .ord <- c(.top(which(!.is_extra), 3L), .top(which(.is_extra), 2L))
      ## NW: polished with k capped at .NW_K_RIDGE (A91).
      .up_ms <- if (model_name == "NW") {
        replace(
          rep(Inf, length(lower_bob)),
          3L, .NW_K_RIDGE
        )
      } else {
        Inf
      }
      .fits <- Filter(Negate(is.null), lapply(.ord, function(i) {
        tryCatch(
          suppressWarnings(
            .optim_u(pmin(.cand[[i]], .up_ms), like_fn,
              method = "L-BFGS-B",
              lower = lower_bob, upper = .up_ms, control = list(maxit = 200)
            )
          ),
          error = function(e) NULL
        )
      }))
      .fits <- Filter(function(o) is.finite(o$value), .fits)
      if (length(.fits)) {
        .fo <- vapply(.fits, function(o) o$value, numeric(1))
        .best <- .fits[[which.min(.fo)]]
        ng_starts <- list(
          n_tried = length(.cand), n_polished = length(.fits),
          loglik_at_start = -.obj, best = -min(.fo)
        )
        start_v <- .best$par
      }
    }
  }

  list(
    like_fn = like_fn, start_time = start_time, start_v = start_v,
    use.bobyqa = use.bobyqa, use.nlminb = use.nlminb, grad_fn = grad_fn,
    thn_starts = thn_starts, ng_starts = ng_starts, .drop3 = .drop3,
    .ne_ref = .ne_ref, .nhn_ref = .nhn_ref
  )
}
