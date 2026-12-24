## psfm_bootstrap() Parametric bootstrap for panel stochastic frontier models
## fit with psfm() from the sfa package.

## Both GTRE arms below reach this, and they must say the same thing.
.warn_boot_boundary <- function(sig_h_hat, sigr_hat) {
  warning("psfm_bootstrap(): this fit has a persistent scale on the zero ",
    "boundary (sigh = ", signif(sig_h_hat, 4), ", sigr = ",
    signif(sigr_hat, 4), "). A parametric bootstrap draws from the fitted ",
    "model, so it will resample from a data-generating process with that ",
    "component absent, and the bootstrap is in any case inconsistent on the ",
    "boundary of the parameter space. The resulting intervals will understate ",
    "the uncertainty in the persistent split. See ",
    "?psfm on what a collapsed scale means. It is frequently the correct ",
    "maximum likelihood estimate, but it is not a point to bootstrap around.",
    call. = FALSE
  )
}

psfm_bootstrap <- function(psfm_object,
                           numCores,
                           BOOT,
                           individual,
                           h_type = c("auto", "none", "scalar", "parametric"),
                           maxit.psoptim = 1000,
                           seed_offset = 0,
                           write_back = TRUE,
                           pkgs = c("sfa", "Formula", "truncnorm"),
                           inefdec,
                           rand.gtre = NULL,
                           rand.psoptim = NULL,
                           maxit.bobyqa = NULL,
                           maxit.optim = NULL) {
  h_type <- match.arg(h_type)
  .caller <- parent.frame()

  ## Restore the caller's random stream on the way out.
  .rng_state <- .rng_snapshot()
  on.exit(.rng_restore(.rng_state), add = TRUE)

  ## ---- 0. Basic validation -------------------------------------------------
  required_fields <- c("out", "data", "formula", "model_name")
  missing_fields <- setdiff(required_fields, names(psfm_object))
  if (length(missing_fields) > 0) {
    stop("psfm_object is missing required component(s): ",
      paste(missing_fields, collapse = ", "),
      call. = FALSE
    )
  }

  ## `inefdec` says whether the frontier is a production frontier.
  if (missing(inefdec)) {
    .cl <- psfm_object$call
    .arg <- if (!is.null(.cl)) as.list(.cl)[["inefdec"]] else NULL
    inefdec <- if (is.null(.arg)) {
      ## the fit did not name it, so it took psfm()'s default
      formals(psfm)$inefdec
    } else {
      tryCatch(eval(.arg, envir = parent.frame()), error = function(e) {
        stop("psfm_bootstrap(): `inefdec` was not supplied, and the value ",
          "used ",
          "for the original fit could not be recovered from psfm_object$call ",
          "(it reads `", paste(deparse(.arg), collapse = ""), "`, which no ",
          "longer evaluates here). Pass `inefdec` explicitly; it must match ",
          paste0(
            "the fit, or the bootstrap will resample from a ",
            "differently oriented "
          ),
          "frontier.",
          call. = FALSE
        )
      })
    }
    if (!isTRUE(inefdec) && !isFALSE(inefdec)) {
      stop("psfm_bootstrap(): recovered `inefdec` is not TRUE or FALSE. ",
        "Pass it explicitly.",
        call. = FALSE
      )
    }
  }

  for (.nm in c("numCores", "BOOT", "individual")) {
    if (eval(call("missing", as.name(.nm)))) {
      stop("psfm_bootstrap(): `", .nm, "` has no default and was not supplied.",
        call. = FALSE
      )
    }
  }
  if (!isTRUE(inefdec) && !isFALSE(inefdec)) {
    stop("psfm_bootstrap(): `inefdec` must be TRUE or FALSE.", call. = FALSE)
  }
  if (!is.numeric(BOOT) || length(BOOT) != 1L || !is.finite(BOOT) ||
    BOOT < 2 || BOOT != round(BOOT)) {
    stop("psfm_bootstrap(): `BOOT` must be a whole number of at least 2.",
      call. = FALSE
    )
  }

  ## Replication b of a run is seeded with b + seed_offset * seed_stride.
  seed_stride <- 100000L
  if (!is.numeric(seed_offset) || length(seed_offset) != 1L ||
    !is.finite(seed_offset) || seed_offset != round(seed_offset)) {
    stop("psfm_bootstrap(): `seed_offset` must be a single whole number.",
      call. = FALSE
    )
  }
  if (BOOT > seed_stride) {
    stop("psfm_bootstrap(): BOOT = ", BOOT, " exceeds ", seed_stride,
      ", the spacing that keeps runs with different `seed_offset` from ",
      "sharing seeds.",
      call. = FALSE
    )
  }
  if (abs(seed_offset) * seed_stride + BOOT > .Machine$integer.max) {
    stop("psfm_bootstrap(): `seed_offset` must lie between ",
      -floor((.Machine$integer.max - BOOT) / seed_stride), " and ",
      floor((.Machine$integer.max - BOOT) / seed_stride), ".",
      call. = FALSE
    )
  }

  if (!requireNamespace("Formula", quietly = TRUE)) {
    stop("Package 'Formula' is required to parse the multi-part model ",
      "formula.",
      call. = FALSE
    )
  }
  if (!requireNamespace("parallel", quietly = TRUE)) {
    stop("Package 'parallel' is required to run the bootstrap in parallel.",
      call. = FALSE
    )
  }

  model_name <- psfm_object$model_name
  ## Refit with the likelihood the fit used. TRE/TRE_Z default to quadrature
  ## since 1.3.0; a fit without the field predates it and was simulated.
  ## NULL for every other model, which then never sees the argument.
  integration_use <- if (model_name %in% c("TRE", "TRE_Z")) {
    if (identical(
      psfm_object$integration,
      "quadrature"
    )) {
      "quadrature"
    } else {
      "simulate"
    }
  }
  supported_models <- c(
    "GTRE_Z", "TRE_Z", "GTRE", "GTRE_FML", "TRE", "TFE",
    "TFE_WMLE", "FD"
  )
  if (!(model_name %in% supported_models)) {
    stop("psfm_bootstrap() does not support model_name = '", model_name, "'. ",
      "Supported: ", paste(supported_models, collapse = ", "), ". ",
      "(GTRE_SEQ1/GTRE_SEQ2/SSFE are moment-based, not MLE; PL80/BC92 ",
      "don't expose the $U/$H structure this function relies on.)",
      call. = FALSE
    )
  }

  ## TRE and TRE_Z with `vhet` carry a Zv block in place of sig_v, which the
  ## refits below don't read (#184).
  if (model_name %in% c("TRE", "TRE_Z") && !is.null(psfm_object$vhet)) {
    stop("psfm_bootstrap() does not support model_name = '", model_name,
      "' with `vhet`: ",
      paste0(
        "sigma_v is a function of the vhet variables there, a ",
        "parameter layout the bootstrap "
      ),
      "does not refit. For standard errors that need no Hessian, refit with ",
      "keep_objective = TRUE and use vcov(type = \"sandwich\").",
      call. = FALSE
    )
  }

  data <- psfm_object$data
  out <- psfm_object$out
  n_par <- nrow(out)

  if (!(individual %in% names(data))) {
    stop("Column '", individual, "' (the `individual` argument) was not ",
      "found in psfm_object$data.",
      call. = FALSE
    )
  }

  ## ---- 1. Panel bookkeeping (shared across every family) --------------------
  ids <- data[[individual]]
  uniq_ids <- unique(ids)
  n_id <- length(uniq_ids)
  ## preserves uniq_ids order
  timez <- as.integer(table(factor(ids, levels = uniq_ids)))
  n_obs <- nrow(data)

  form <- Formula::as.Formula(.plain_response(psfm_object$formula))
  n_rhs <- length(form)[2]

  ## Response variable name.
  y_name <- .response_name(formula(form, lhs = 1, rhs = 0))

  ## H is only returned by GTRE/GTRE_Z -- see header note.
  H_available <- model_name %in% c("GTRE", "GTRE_FML", "GTRE_Z")
  if (H_available) {
    n_h <- length(psfm_object$H)
    if (n_h != n_id) {
      stop("length(psfm_object$H) (", n_h, ") does not match the number of ",
        "unique ",
        "individuals implied by the `individual` column (", n_id, "). ",
        paste0(
          "Check that `individual` is correct and that $H is one value ",
          "per individual."
        ),
        call. = FALSE
      )
    }
  } else {
    n_h <- 0L
  }

  ## Per-observation efficiency score field name differs by family: the
  ## randeff family (GTRE_Z/TRE_Z/GTRE/TRE) returns it as $U.
  U_field <- if (model_name %in% c(
    "TFE", "TFE_WMLE",
    "FD"
  )) {
    "exp_u_hat"
  } else {
    "U"
  }

  ## Whether to run the psoptim (particle-swarm) stage during each bootstrap
  ## refit.
  PSopt_use <- if (model_name %in% c("TFE", "TFE_WMLE")) FALSE else TRUE

  ## Refit budgets: psfm()'s own. A budget of 1 left a refit at its start
  ## (TFE_WMLE: every one) or inside the swarm's box around it.
  if (is.null(maxit.bobyqa)) maxit.bobyqa <- formals(psfm)$maxit.bobyqa
  if (is.null(maxit.optim)) maxit.optim <- formals(psfm)$maxit.optim

  ## Refit the model the fit used: its estimator and draw settings come from
  ## its call. psfm(model_name = "GTRE") now defaults to "fiml", so a
  ## simulated-ML GTRE fit refitted without this came back in GTRE_FML's layout.
  .fit_arg <- function(nm) {
    a <-
      if (!is.null(psfm_object$call)) as.list(psfm_object$call)[[nm]] else NULL
    if (is.null(a)) {
      return(NULL)
    }
    tryCatch(eval(a, envir = .caller), error = function(e) {
      stop("psfm_bootstrap(): the fit's `", nm, "` (", paste(deparse(a),
        collapse = ""
      ),
      ") no longer evaluates here, so the refits cannot match the fit.",
      call. = FALSE
      )
    })
  }
  refit_extra <- list()
  for (nm in c(
    "halton_num", "gamma", "tfe_lambda_max", "sim_type", "antithetics",
    "sim_burn", "sim_scrambling", "sim_prime", "Method", "time", "vhet"
  )) {
    v <- .fit_arg(nm)
    if (!is.null(v)) refit_extra[[nm]] <- v
  }
  if (identical(model_name, "GTRE")) refit_extra$estimator <- "sml"
  lam_cap <- if (identical(model_name, "TFE")) {
    if (is.null(refit_extra$tfe_lambda_max)) {
      formals(
        psfm
      )$tfe_lambda_max
    } else {
      refit_extra$tfe_lambda_max
    }
  } else {
    Inf
  }
  lam_sig <- model_name %in% c("GTRE", "TRE", "TFE", "TFE_WMLE")
  gamma_row <- identical(rownames(out)[1], "gamma")

  ## Row index of this family's "total scale" parameter in $out.
  scale_row <- switch(model_name,
    "GTRE_Z" = ,
    "TRE_Z" = 1, ## sigv
    "GTRE" = ,
    "TRE" = 2, ## sigma (total SD, not lambda itself)
    ## GTRE_FML reports raw scales in a different order.
    "GTRE_FML" = NA_integer_,
    "TFE" = ,
    "TFE_WMLE" = 2, ## sig
    "FD" = c(1, 2) ## sig_u2, sig_v2
  )
  ## A scale is degenerate when it is below this share of the model's total
  ## scale. Judged relative, not against an absolute floor, so the test does
  ## not depend on the units of y or on whether $out reports lambda or gamma
  ## (gamma = lambda^2 / (1 + lambda^2) lets an optimizer run much closer to
  ## the same boundary).
  degenerate_scale_ratio <- 1e-3
  ## The reference for the models with no single total scale in $out (TRE_Z
  ## and GTRE_Z, whose sigma_u varies with z, and FD with `vhet`).
  y_scale <- suppressWarnings(tryCatch(stats::sd(as.numeric(data[[y_name]])),
    error = function(e) NA_real_
  ))
  if (!is.finite(y_scale) || y_scale <= 0) y_scale <- 1

  ## A refit on a degenerate boundary, or NULL. Where $out holds (lambda,
  ## sigma) the total sigma never nears zero when ONE component collapses, so
  ## both components are tested; TFE's lambda cap is its sigma_v -> 0 boundary.
  degenerate_reason <- function(p) {
    rl <- degenerate_scale_ratio
    if (lam_sig) {
      l <- p[1]
      s <- p[2]
      lam <- if (gamma_row) sqrt(l / (1 - l)) else l
      su <- lam * s / sqrt(1 + lam^2)
      sv <- su / lam
      if (!is.finite(su) || !is.finite(sv) || su < rl * s || sv < rl * s) {
        return(paste0("sigma_u or sigma_v below ", rl, " of sigma"))
      }
      if (lam >= lam_cap * (1 - 1e-6)) {
        return(paste0("lambda at its cap of ", lam_cap))
      }
      return(NULL)
    }
    if (identical(model_name, "GTRE_FML")) {
      ## The transient scales and the persistent inefficiency scale, each
      ## against sigma = sqrt(sigu^2 + sigv^2), as GTRE's lambda/sigma are.
      sc <- abs(p[scale_row])
      ref <- sqrt(p[["sigu"]]^2 + p[["sigv"]]^2)
      lab <- "sigma"
    } else if (identical(model_name, "FD")) {
      ## sig_u2 and sig_v2 are variances.
      sc <- sqrt(pmax(p[scale_row], 0))
      ref <- if (length(scale_row) == 2L) {
        sqrt(sum(pmax(
          p[scale_row],
          0
        )))
      } else {
        y_scale
      }
      lab <- if (length(scale_row) == 2L) "the total scale" else "sd(y)"
    } else {
      sc <- p[scale_row]
      ref <- y_scale
      lab <- "sd(y)"
    }
    if (!is.finite(ref) || any(!is.finite(sc)) || any(sc < rl * ref)) {
      return(paste0(
        paste(names(p)[scale_row], collapse = "/"), " below ", rl,
        " of ", lab
      ))
    }
    NULL
  }

  data_x <- model.matrix(form, data = data, rhs = 1)
  ## TFE and FD drop the intercept from their frontier (x) block entirely.
  if (model_name %in% c("TFE", "TFE_WMLE", "FD") &&
    attr(terms(formula(form, rhs = 1)), "intercept") == 1) {
    data_x <- data_x[, -1, drop = FALSE]
  }
  beta_x_hat <- NULL ## set inside each family block below

  ## ---- 2.

  if (model_name %in% c("GTRE_Z", "TRE_Z", "GTRE", "GTRE_FML", "TRE")) {
    ## ---- 2a. "randeff" family --------------------------------------------
    if (model_name %in% c("GTRE_Z", "TRE_Z")) {
      ## Original (unchanged) extraction: z-covariate-driven u, optional
      ## z-covariate-driven h (GTRE_Z only).
      if (h_type == "auto") {
        h_type <- if (model_name == "GTRE_Z") "parametric" else "none"
      }
      if (h_type == "parametric" && n_rhs < 3) {
        stop("h_type = 'parametric' requires a 3-part formula (y ~ x | z | ",
          "h), ",
          "but the model formula only has ", n_rhs, " RHS part(s).",
          call. = FALSE
        )
      }

      data_z <- model.matrix(form, data = data, rhs = 2)
      data_h <- if (n_rhs >= 3) {
        model.matrix(form,
          data = data,
          rhs = 3
        )
      } else {
        NULL
      }

      Kx <- ncol(data_x)
      Kz <- ncol(data_z)
      Kh <- if (h_type == "parametric") ncol(data_h) else 0L

      expected_n_par <- 2 + Kx + Kz + Kh
      if (h_type == "scalar") expected_n_par <- expected_n_par + 1L

      if (n_par != expected_n_par) {
        stop("Row count of psfm_object$out (", n_par, ") does not match the ",
          "expected layout ",
          "(2 + Kx + Kz", if (h_type != "none") " + Kh" else "", " = ",
          expected_n_par, "). ",
          "Check that `h_type` matches how this model was actually specified.",
          call. = FALSE
        )
      }

      sigv_row <- 1
      sigr_row <- 2
      x_rows <- (2 + 1):(2 + Kx)
      z_rows <- (2 + Kx + 1):(2 + Kx + Kz)
      h_rows <- if (h_type == "parametric") {
        (2 + Kx + Kz + 1):(2 + Kx + Kz + Kh)
      } else if (h_type == "scalar") {
        2 + Kx + Kz + 1
      } else {
        integer(0)
      }

      beta_x_hat <- out[x_rows, 1]
      beta_z_hat <- out[z_rows, 1]
      beta_h_hat <- if (h_type != "none") out[h_rows, 1] else NULL
      sigv_hat <- out[sigv_row, 1]
      sigr_hat <- out[sigr_row, 1]
    } else if (model_name == "GTRE_FML") {
      ## Same four-component data-generating process as GTRE.
      h_type <- "scalar"
      Kx <- ncol(data_x)
      expected_n_par <- Kx + 4L
      if (n_par != expected_n_par) {
        stop("Row count of psfm_object$out (", n_par, ") does not match the ",
          "expected ",
          "layout for model_name = 'GTRE_FML' (", expected_n_par, "). ",
          paste0(
            "This usually means psfm_object was not actually fit with ",
            "this model_name."
          ),
          call. = FALSE
        )
      }
      x_rows <- seq_len(Kx)
      sigr_hat <- out[Kx + 1L, 1]
      sigv_hat <- out[Kx + 2L, 1]
      sig_h_hat <- out[Kx + 3L, 1]
      sig_u_hat <- out[Kx + 4L, 1]
      scale_row <- Kx + c(2L, 4L, 3L) ## sigv, sigu, sigh

      ## Identical warning to the GTRE arm, and it matters more here: this is
      ## the estimator psfm(model_name = "GTRE") reaches by default.
      if (isTRUE(.panel_scale_at_bound(
        sig_h_hat,
        sqrt(sig_u_hat^2 + sigv_hat^2)
      )) ||
        isTRUE(.panel_scale_at_bound(
          sigr_hat,
          sqrt(sig_u_hat^2 + sigv_hat^2)
        ))) {
        .warn_boot_boundary(sig_h_hat, sigr_hat)
      }

      beta_x_hat <- out[x_rows, 1]
      data_z <- matrix(1, nrow = n_obs, ncol = 1)
      beta_z_hat <- 2 * log(sig_u_hat)
      beta_h_hat <- 2 * log(sig_h_hat)
      data_h <- NULL
    } else {
      ## Bare GTRE/TRE: homoskedastic u (and h, for GTRE), no z pipe at all.
      h_type <- if (model_name == "GTRE") "scalar" else "none"

      Kx <- ncol(data_x)
      lambda_hat <- out[1, 1]
      sigma_hat <- out[2, 1]
      sigr_hat <- out[3, 1]
      sig_u_hat <- (lambda_hat * sigma_hat) / sqrt(1 + lambda_hat^2)
      sigv_hat <- sig_u_hat / lambda_hat

      if (model_name == "GTRE") {
        sig_h_hat <- out[4, 1]
        ## A parametric bootstrap resamples from the FITTED model.
        .ref_scale <- sigma_hat
        if (isTRUE(.panel_scale_at_bound(sig_h_hat, .ref_scale)) ||
          isTRUE(.panel_scale_at_bound(sigr_hat, .ref_scale))) {
          .warn_boot_boundary(sig_h_hat, sigr_hat)
        }
        x_rows <- 5:(4 + Kx)
        expected_n_par <- 4 + Kx
      } else {
        x_rows <- 4:(3 + Kx)
        expected_n_par <- 3 + Kx
      }
      if (n_par != expected_n_par) {
        stop("Row count of psfm_object$out (", n_par, ") does not match the ",
          "expected ",
          "layout for model_name = '", model_name, "' (", expected_n_par, "). ",
          paste0(
            "This usually means psfm_object was not actually fit with ",
            "this model_name."
          ),
          call. = FALSE
        )
      }

      beta_x_hat <- out[x_rows, 1]
      data_z <- matrix(1, nrow = n_obs, ncol = 1)
      beta_z_hat <- 2 * log(sig_u_hat)
      beta_h_hat <- if (model_name == "GTRE") 2 * log(sig_h_hat) else NULL
      data_h <- NULL
    }

    simulate_dgp <- function(b) {
      v <- rnorm(n_obs, 0, sigv_hat)

      sigma_u <- sqrt(exp(as.vector(data_z %*% beta_z_hat)))
      u <- abs(rnorm(n_obs, 0, sigma_u))

      r_i <- rnorm(n_id, 0, sigr_hat)
      r <- rep(r_i, times = timez)

      h <- switch(h_type,
        "none" = 0,
        "scalar" = {
          sigma_h <- sqrt(exp(unname(beta_h_hat)))
          h_i <- abs(rnorm(n_id, 0, sigma_h))
          rep(h_i, times = timez)
        },
        "parametric" = {
          ## One scale per firm, the mean over its rows of sqrt(exp(z'delta)),
          ## as GTRE_Z's likelihood has it (not the firm's first row).
          sh_row <- sqrt(exp(as.vector(data_h %*% beta_h_hat)))
          sigma_h_i <- as.vector(tapply(
            sh_row, factor(ids, levels = uniq_ids),
            mean
          ))
          h_i <- abs(rnorm(n_id, 0, sigma_h_i))
          rep(h_i, times = timez)
        }
      )

      if (inefdec == FALSE) {
        as.vector(data_x %*% beta_x_hat) + v + u + r + h
      } else {
        as.vector(data_x %*% beta_x_hat) + v - u + r - h
      }
    }
  } else if (model_name %in% c("TFE", "TFE_WMLE")) {
    ## ---- 2b.
    if (is.null(psfm_object$r_hat_m)) {
      stop("psfm_object$r_hat_m not found; it is required to bootstrap a TFE ",
        "fit ",
        "(the individual fixed effects are held fixed at their original ",
        "point estimates, not redrawn; see this function's header comment).",
        call. = FALSE
      )
    }
    ## one value per individual, uniq_ids order
    r_hat_m_orig <- psfm_object$r_hat_m
    if (length(r_hat_m_orig) != n_id) {
      stop("length(psfm_object$r_hat_m) (", length(r_hat_m_orig), ") does ",
        "not match ",
        "the number of unique individuals (", n_id, ").",
        call. = FALSE
      )
    }
    r_fixed <- rep(r_hat_m_orig, times = timez)

    ## rownames(out)[1] is "gamma" instead of "lambda" if the original fit
    ## used psfm(..., gamma = TRUE).
    gamma_used <- identical(rownames(out)[1], "gamma")

    Kx <- ncol(data_x)
    lambda_hat <- out[1, 1] ## "gamma" value directly if gamma_used -- see below
    sigma_hat <- out[2, 1]
    x_rows <- 3:(2 + Kx)
    expected_n_par <- 2 + Kx
    if (n_par != expected_n_par) {
      stop("Row count of psfm_object$out (", n_par, ") does not match the ",
        "expected ",
        "TFE layout (2 + Kx = ", expected_n_par, ").",
        call. = FALSE
      )
    }
    beta_x_hat <- out[x_rows, 1]

    if (gamma_used) {
      ## gamma = sigma_u^2 / sigma^2 (see .start_tfe()'s start_v[1] assignment
      ## in starting.values.R) -- invert to sigma_u.
      sig_u_hat <- sqrt(lambda_hat) * sigma_hat
      sig_v_hat <- sigma_hat * sqrt(1 - lambda_hat)
    } else {
      sig_u_hat <- (lambda_hat * sigma_hat) / sqrt(1 + lambda_hat^2)
      sig_v_hat <- sig_u_hat / lambda_hat
    }

    simulate_dgp <- function(b) {
      v <- rnorm(n_obs, 0, sig_v_hat)
      u <- abs(rnorm(n_obs, 0, sig_u_hat))
      if (inefdec == FALSE) {
        as.vector(data_x %*% beta_x_hat) + v + u + r_fixed
      } else {
        as.vector(data_x %*% beta_x_hat) + v - u + r_fixed
      }
    }
  } else if (model_name == "FD") {
    ## ---- 2c.
    if (!requireNamespace("truncnorm", quietly = TRUE)) {
      stop("Package 'truncnorm' is required to bootstrap an FD fit ",
        "(u_i is drawn from a truncated normal).",
        call. = FALSE
      )
    }

    data_z <- model.matrix(form, data = data, rhs = 2)
    ## FD's z-block ALSO drops its intercept.
    if (attr(terms(formula(form, rhs = 2)), "intercept") == 1) {
      data_z <- data_z[, -1, drop = FALSE]
    }
    Kx <- ncol(data_x)
    Kz <- ncol(data_z)
    ## With `vhet` the sig_v2 row is a block of log-variance coefficients.
    vhet_f <- refit_extra$vhet
    data_zv <- if (is.null(vhet_f)) {
      NULL
    } else {
      .het_design(vhet_f, data, "vhet", caller = "psfm_bootstrap")
    }
    Kv <- if (is.null(data_zv)) 1L else ncol(data_zv)

    expected_n_par <- 2 + Kv + Kx + Kz
    if (n_par != expected_n_par) {
      stop("Row count of psfm_object$out (", n_par, ") does not match the ",
        "expected ",
        "FD layout (2 + ", if (is.null(data_zv)) "1" else "Kv", " + Kx + Kz = ",
        expected_n_par, ").",
        if (is.null(data_zv) && any(startsWith(rownames(out), "Zv."))) {
          paste0(
            " The fit has `vhet` rows, but its `vhet` could not be read from ",
            "psfm_object$call."
          )
        },
        call. = FALSE
      )
    }

    sig_u2_hat <- out[1, 1]
    sig_v_it <- if (is.null(data_zv)) {
      rep(sqrt(out[2, 1]), n_obs)
    } else {
      sqrt(exp(as.vector(data_zv %*% out[1L + seq_len(Kv), 1])))
    }
    mu_hat <- out[2 + Kv, 1]
    x_rows <- (3 + Kv):(2 + Kv + Kx)
    ## Empty when the fit has no inefficiency determinants (#202).
    z_rows <- 2 + Kv + Kx + seq_len(Kz)
    beta_x_hat <- out[x_rows, 1]
    delta_hat <- out[z_rows, 1]
    if (is.null(data_zv)) scale_row <- c(1, 2) else scale_row <- 1

    h_it <- as.vector(exp(data_z %*% delta_hat)) ## deterministic given the data

    simulate_dgp <- function(b) {
      v <- rnorm(n_obs, 0, sig_v_it)
      u_i <- truncnorm::rtruncnorm(n_id,
        a = 0, mean = mu_hat,
        sd = sqrt(sig_u2_hat)
      )
      u <- rep(u_i, times = timez) * h_it

      if (inefdec == FALSE) {
        as.vector(data_x %*% beta_x_hat) + v + u
      } else {
        as.vector(data_x %*% beta_x_hat) + v - u
      }
    }
  }

  ## ---- 3. Set up output containers ------------------------------------------
  boot_par <- matrix(0, nrow = BOOT, ncol = n_par + 2)
  colnames(boot_par) <- c(rownames(out), "loglik", "hours")
  boot_eff <- matrix(0, nrow = BOOT, ncol = n_obs)
  rownames(boot_par) <- rownames(boot_eff) <- seq_len(BOOT)
  if (H_available) {
    boot_eff_h <- matrix(0, nrow = BOOT, ncol = n_h)
    rownames(boot_eff_h) <- seq_len(BOOT)
    colnames(boot_eff_h) <- uniq_ids
  } else {
    boot_eff_h <- NULL
  }

  ## ---- 4. The per-replication worker function (generic across families) ----
  boot_one <- function(b) {
    set.seed(b + seed_offset * seed_stride)

    data_b <- data
    data_b[[y_name]] <- simulate_dgp(b)

    MOD <- tryCatch(
      do.call(sfa::psfm, c(
        list(
          formula       = form,
          model_name    = model_name,
          data          = data_b,
          maxit.psoptim = maxit.psoptim,
          maxit.bobyqa  = maxit.bobyqa,
          maxit.optim   = maxit.optim,
          individual    = individual,
          inefdec       = inefdec,
          PSopt         = PSopt_use,
          optHessian    = FALSE,
          rand.gtre     = rand.gtre,
          rand.psoptim  = rand.psoptim,
          start_val     = out[, 1]
        ), refit_extra,
        if (!is.null(integration_use)) list(integration = integration_use)
      )),
      error = function(e) e
    )

    if (inherits(MOD, "error")) {
      return(list(sim = b, ok = FALSE, msg = conditionMessage(MOD)))
    }

    MOD_U <- MOD[[U_field]]
    if (length(MOD_U) != n_obs) {
      return(list(
        sim = b, ok = FALSE,
        msg = paste0(
          "length(MOD$", U_field, ") = ", length(MOD_U),
          " does not match n_obs = ", n_obs
        )
      ))
    }
    if (H_available && length(MOD$H) != n_h) {
      return(list(
        sim = b, ok = FALSE,
        msg = paste0(
          "length(MOD$H) = ", length(MOD$H),
          " does not match n_h = ", n_h
        )
      ))
    }

    why <- degenerate_reason(stats::setNames(MOD$out[, 1], rownames(MOD$out)))
    if (!is.null(why)) {
      return(list(
        sim = b, ok = FALSE,
        msg = paste0(
          "refit landed on a degenerate variance-boundary mode (", why,
          "); excluded, or it would corrupt the bootstrap SE"
        )
      ))
    }

    ## MOD$opt is the raw object from whichever optimizer stage psfm()'s own
    ## internal fallback logic ended up using (see e.g.
    ## Its value is the minimised NEGATIVE log-likelihood; the "loglik" column
    ## holds the log-likelihood itself, as logLik() reports it.
    obj_val <- -(if (!is.null(MOD$opt$value)) MOD$opt$value else MOD$opt$fval)

    list(
      sim = b,
      ok = TRUE,
      eff = MOD_U,
      eff_h = if (H_available) MOD$H else NULL,
      par_row = c(MOD$out[, 1], obj_val, as.numeric(MOD$total_time,
        units = "hours"
      ))
    )
  }

  ## ---- 5. Run in parallel
  ## ----------------------------------------------------
  cl <- parallel::makeCluster(numCores)
  on.exit(parallel::stopCluster(cl), add = TRUE)

  ## PSOCK workers start as fresh R sessions with the default library path,
  ## not the parent's.
  .set_worker_lib(cl)

  parallel::clusterExport(
    cl,
    varlist = c(
      "data", "form", "model_name", "out", "simulate_dgp",
      "H_available", "U_field", "scale_row", "degenerate_scale_ratio",
      "y_scale", "PSopt_use",
      "timez", "uniq_ids", "ids", "n_id", "n_obs", "n_h",
      "y_name", "individual", "maxit.psoptim", "seed_offset", "seed_stride",
      "maxit.bobyqa", "maxit.optim", "inefdec", "rand.gtre", "rand.psoptim",
      "integration_use", "refit_extra", "degenerate_reason", "lam_sig",
      "gamma_row",
      "lam_cap"
    ),
    envir = environment()
  )
  for (p in pkgs) {
    parallel::clusterCall(
      cl, function(pkg) library(pkg, character.only = TRUE),
      p
    )
  }

  if (requireNamespace("pbapply", quietly = TRUE)) {
    results <- pbapply::pblapply(X = seq_len(BOOT), FUN = boot_one, cl = cl)
  } else {
    message(
      "Package 'pbapply' not installed; running without a progress bar. ",
      "Install it (install.packages(\"pbapply\")) to see live progress."
    )
    results <- parallel::parLapply(cl = cl, X = seq_len(BOOT), fun = boot_one)
  }

  ## ---- 6. Assemble results, flag failures -----------------------------------
  failures <- vapply(results, function(r) !isTRUE(r$ok), logical(1))

  for (b in seq_len(BOOT)) {
    if (!failures[b]) {
      boot_par[b, ] <- results[[b]]$par_row
      boot_eff[b, ] <- results[[b]]$eff
      if (H_available) boot_eff_h[b, ] <- results[[b]]$eff_h
    } else {
      boot_par[b, ] <- NA
      boot_eff[b, ] <- NA
      if (H_available) boot_eff_h[b, ] <- NA
    }
  }

  failed_idx <- which(failures)
  if (length(failed_idx) > 0) {
    failed_msgs <- vapply(results[failed_idx], function(r) r$msg, character(1))
    warning(length(failed_idx), " of ", BOOT, " bootstrap replications ",
      "failed to ",
      "re-estimate and were set to NA.\n",
      paste0("  [b=", failed_idx, "]: ", failed_msgs, collapse = "\n"),
      call. = FALSE
    )
  }

  ## ---- 7. Bootstrap SEs / t-values for each parameter in $out ---------------
  boot_se <- apply(boot_par[, seq_len(n_par), drop = FALSE], 2, sd,
    na.rm = TRUE
  )
  boot_tval <- out[, 1] / boot_se
  names(boot_se) <- names(boot_tval) <- rownames(out)

  result <- list(
    boot_par   = boot_par,
    boot_eff   = boot_eff,
    boot_eff_h = boot_eff_h,
    se         = boot_se,
    tval       = boot_tval,
    failures   = if (length(failed_idx) > 0) failed_idx else NULL
  )

  ## Covariance over the replications that succeeded, for vcov() and confint().
  ok_rows <- stats::complete.cases(boot_par[, seq_len(n_par), drop = FALSE])
  boot_vcov <- if (sum(ok_rows) >= 2L) {
    stats::cov(boot_par[ok_rows, seq_len(n_par), drop = FALSE])
  } else {
    matrix(NA_real_, n_par, n_par)
  }
  dimnames(boot_vcov) <- list(rownames(out), rownames(out))
  result$vcov <- boot_vcov

  if (write_back) {
    model_out <- psfm_object
    model_out$out[, 2] <- boot_se
    model_out$out[, 3] <- boot_tval
    ## The copies of $out's columns, and the covariance vcov() reads, follow.
    model_out$std.errors <- stats::setNames(boot_se, rownames(out))
    model_out$t.values <- stats::setNames(boot_tval, rownames(out))
    model_out$boot_vcov <- boot_vcov
    result$model <- model_out
  }

  result
}

## Gives the workers this session's library path. Sent as a call to a base
## function: a function defined here carries this namespace (by its environment
## or its source reference), and to receive it the worker would load sfa from
## its own default library, before the path is set.
.set_worker_lib <- function(cl) {
  parallel::clusterCall(cl, eval, call(".libPaths", .libPaths()))
}
