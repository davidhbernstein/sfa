## A large FINITE penalty for an unusable parameter draw, NOT
## .Machine$double.xmax.
.TT_PENALTY <- 1e12

## rho reaches exactly +-1 once sigma_v is small enough relative to the two
## one-sided scales -- measured at sigma_v = 2.2e-16 with sigma_u = sigma_w = 1
## -- and pmnorm() is then handed a singular varcov. Hold it strictly inside.
.TT_RHO_MAX <- 1 - 1e-12

## Turn per-observation log-densities into the objective, or refuse.
.tt_objective <- function(ll, per_obs = FALSE) {
  if (is.null(ll) || !length(ll) || any(!is.finite(ll))) {
    ## A refused draw has to keep its length under per_obs.
    if (isTRUE(per_obs) && !is.null(ll) && length(ll)) {
      return(rep(-.TT_PENALTY / length(ll), length(ll)))
    }
    return(.TT_PENALTY)
  }
  if (isTRUE(per_obs)) {
    return(ll)
  }
  -sum(ll)
}

## Phi2(x, y; rho) at n points, without a per-observation loop.
.tt_biv <- function(xvec, yvec, rhovec) {
  n <- max(length(xvec), length(yvec), length(rhovec))
  xvec <- rep_len(xvec, n)
  yvec <- rep_len(yvec, n)
  rhovec <- rep_len(rhovec, n)
  ru <- unique(rhovec)
  ## Grouping only pays when the groups are large.
  if (length(ru) > 0.5 * n) {
    return(mapply(function(xx, yy, rr) {
      mnormt::pmnorm(c(xx, yy),
        mean = c(0, 0),
        varcov = matrix(c(1, rr, rr, 1), 2, 2)
      )
    }, xvec, yvec, rhovec))
  }
  out <- numeric(n)
  for (r in ru) {
    i <- which(rhovec == r)
    out[i] <- mnormt::pmnorm(cbind(xvec[i], yvec[i]),
      mean = c(0, 0),
      varcov = matrix(c(1, r, r, 1), 2, 2)
    )
  }
  out
}


## Keep whichever optimizer stage actually attained the lowest objective.
.tt_best_stage <- function(
  fn, cands, model_name, verbose = FALSE,
  optHessian = TRUE
) {
  cands <- Filter(function(z) {
    !is.null(z) && !is.null(z$par) &&
      all(is.finite(z$par))
  }, cands)
  if (!length(cands)) {
    return(NULL)
  }
  vals <- vapply(cands, function(z) {
    v <- suppressWarnings(tryCatch(fn(z$par), error = function(e) NA_real_))
    if (is.null(v) || length(v) != 1L || !is.finite(v)) NA_real_ else v
  }, numeric(1))
  if (all(is.na(vals))) {
    return(NULL)
  }
  k <- which.min(vals)
  ## optim() is the stage the chain ends on and the one with an exact Hessian.
  ko <- match("optim", names(cands))
  if (!is.na(ko) && !is.na(vals[[ko]]) && k != ko &&
    vals[[k]] >= vals[[ko]] - sqrt(.Machine$double.eps) * max(
      1,
      abs(vals[[ko]])
    )) {
    k <- ko
  }
  if (isTRUE(verbose)) {
    message(sprintf(
      "ttsfm() %s: stage objectives %s; keeping %s.", model_name,
      paste(sprintf("%s = %.4f", names(cands), vals), collapse = ", "),
      names(cands)[k]
    ))
  }
  ## Stages 1 and 2 return their OWN shapes, not optim()'s.
  list(
    opt = .tt_as_optim(cands[[k]], fn, vals[[k]], names(cands)[k], optHessian,
      ref = if (!is.na(ko)) cands[[ko]]
    ),
    which = names(cands)[k], values = vals
  )
}

## Put a non-optim stage into optim()'s shape.
.tt_as_optim <- function(z, fn, val, stage, optHessian, ref = NULL) {
  if (identical(stage, "optim")) {
    return(z)
  }
  h <- NULL
  if (isTRUE(optHessian)) {
    h <- .sfa_substitute_hessian(fn, z$par, ref = ref)
    if (is.null(h)) {
      h <- matrix(NA_real_, length(z$par), length(z$par))
    }
  }
  list(
    par = z$par,
    value = val,
    counts = c(`function` = NA_integer_, gradient = NA_integer_),
    ## The reported stage converged on its own terms; the non-zero-code warning
    ## below is about optim(), which is not what is being reported here.
    convergence = 0L,
    message = sprintf(
      paste0(
        "the stage-3 optim() result was not the best of the three ",
        "stages; the %s result is reported"
      ),
      stage
    ),
    hessian = h
  )
}

## Report the three scales on their NATURAL scale.
.tt_report <- function(par, se, nr, nzu, nzw, x_vars_vec, z_vars, zp_vars,
                       z_link = "sd", zv_names = NULL) {
  zs <- if (identical(z_link, "sd")) {
    function(e) exp(e)
  } else {
    function(e) sqrt(exp(e))
  }
  ## d sigma / d eta is sigma under the "sd" link and sigma/2 under "var".
  dfac <- if (identical(z_link, "sd")) 1 else 0.5

  nzv <- if (is.null(zv_names)) 1L else length(zv_names)
  i_v <- nr + seq_len(nzv)
  i_u <- nr + nzv + seq_len(nzu)
  i_w <- nr + nzv + nzu + seq_len(nzw)

  p2 <- par
  s2 <- se
  ## d(reported)/d(estimated), one factor per parameter. Built here beside the
  ## standard errors it scales so the two cannot drift apart: vcov(type =
  ## "bhhh") applies exactly this vector to the OPG.
  jac <- rep(1, length(par))
  hom_v <- is.null(zv_names)
  if (hom_v) {
    sv <- exp(par[i_v])
    p2[i_v] <- sv
    s2[i_v] <- sv * se[i_v]
    jac[i_v] <- sv
  }

  hom_u <- nzu == 1L && identical(as.character(z_vars), "(Intercept)")
  hom_w <- nzw == 1L && identical(as.character(zp_vars), "(Intercept)")
  if (hom_u) {
    su <- zs(par[i_u])
    p2[i_u] <- su
    s2[i_u] <- su * dfac * se[i_u]
    jac[i_u] <- su * dfac
  }
  if (hom_w) {
    sw <- zs(par[i_w])
    p2[i_w] <- sw
    s2[i_w] <- sw * dfac * se[i_w]
    jac[i_w] <- sw * dfac
  }

  list(
    par = p2, se = s2, tval = p2 / s2, jac = jac,
    names = c(
      x_vars_vec,
      if (hom_v) "sigma_v" else paste0("Zv.", zv_names),
      if (hom_u) "sigma_u" else paste0("Zu.", z_vars),
      if (hom_w) "sigma_w" else paste0("Zw.", zp_vars)
    )
  )
}


ttsfm <- function(formula,
                  model_name = c("TTNE", "TTHN", "TTNLS"),
                  data,
                  z_link = c("sd", "var"),
                  maxit.bobyqa = 80000,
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
                  uhet = NULL,
                  whet = NULL,
                  vhet = NULL) {
  ## call/model_name resolution moved ahead of .check_model_formula_pipes() --
  ## see sfm.R's identical fix for why.
  call <- match.call()
  data_supplied <- if (!missing(data)) data
  model_name <- .match_model_name(model_name, eval(formals()$model_name))
  ## TTNLS is nonlinear least squares, not maximum likelihood, so it has no
  ## score. Say so rather than silently returning a fit whose score-based
  ## tools are unavailable (the same reason psfm() warns).
  if (isTRUE(keep_objective) && identical(model_name, "TTNLS")) {
    warning("keep_objective = TRUE has no effect for model_name = \"TTNLS\": ",
      "it is estimated by nonlinear least squares, not maximum likelihood, ",
      "so it has no log-likelihood to retain and no score. Score-based tools ",
      "(influence_sfa(), vcov(type = \"bhhh\"), the sandwich methods, TIC(), ",
      "vuong()) are unavailable for this fit.",
      call. = FALSE
    )
  }
  ## Scale the variance-determinant predictor sits on.
  z_link <- match.arg(z_link)
  .z_sigma <- if (identical(
    z_link,
    "sd"
  )) {
    function(eta) exp(eta)
  } else {
    function(eta) sqrt(exp(eta))
  }

  ## HETEROSKEDASTIC NOISE.
  if (!is.null(vhet)) {
    if (!inherits(vhet, "formula")) {
      stop("ttsfm(): `vhet` must be a one-sided formula, e.g. ~ z1 + z2.",
        call. = FALSE
      )
    }
    if (identical(model_name, "TTNLS")) {
      stop("ttsfm(): `vhet` has no meaning for model_name \"TTNLS\". That ",
        "estimator is nonlinear least squares on E[e] = sigma_u - sigma_w, ",
        "and sigma_v never enters its objective, so there is nothing for ",
        "`vhet` to parameterize. Use \"TTNE\" or \"TTHN\", whose ",
        "likelihoods do carry sigma_v.",
        call. = FALSE
      )
    }
  }

  .validate_sfa_call(formula, data, "ttsfm",
    maxit = list(
      maxit.bobyqa = maxit.bobyqa, maxit.psoptim = maxit.psoptim,
      maxit.optim = maxit.optim
    ),
    flags = list(optHessian = optHessian, PSopt = PSopt, inefdec = inefdec)
  )

  ## A determinant block may be written as a pipe segment or as a named
  ## argument.
  formula <- .sfa_splice_het_formula(
    formula, model_name, list(uhet = uhet, whet = whet),
    "ttsfm"
  )
  .check_model_formula_pipes(formula, model_name)
  .check_optim_method(Method)

  ## Complete cases over `vhet` BEFORE data_proc(), so its row bookkeeping
  ## and the Zv design cannot fall out of step -- same ordering as sfm().
  ## Record which rows of `data` survive, since fitted() / residuals() /
  ## predict() would otherwise look only at the formula's variables.
  used_rows <- NULL
  if (!is.null(vhet)) {
    .d0 <- as.data.frame(data)
    .vs <- intersect(unique(c(all.vars(formula), all.vars(vhet))), names(.d0))
    used_rows <- which(stats::complete.cases(.d0[, .vs, drop = FALSE]))
    data <- .het_prefilter(data, list(vhet))
  }

  DR1 <- data_proc(formula, data, model_name, individual = NULL, inefdec)

  formula <- DR1$formula
  data_orig <- DR1$data_orig
  data <- data_orig ## carries a transformed response as its own column
  form_parts <- DR1$form_parts
  formula_x <- DR1$formula_x
  y_var <- DR1$y_var
  model_name <- DR1$model_name
  data_x <- DR1$data_x
  intercept <- DR1$intercept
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
  if (length(unlist(form_parts)) > 4) { ## might need to incorporate this above
    n_zp_vars <- DR1$n_zp_vars
    zp_vars <- DR1$zp_vars
  }


  ## Default starting values for variance equations
  plm_lm <- lm(formula_x, data_orig)
  uy <- .unit_of(stats::sd(plm_lm$residuals))
  ## log of the response's unit on each block's intercept, on that block's link.
  .lu <- if (identical(z_link, "sd")) log(uy) else 2 * log(uy)
  beta_0_st <- if (isTRUE(intercept == 0)) {
    NA
  } else {
    plm_lm$coefficients[c(1)]
  }
  beta_hat <- if (isTRUE(intercept == 0)) {
    plm_lm$coefficients[x_vars_vec]
  } else {
    plm_lm$coefficients[x_vars_vec][-1]
  }
  beta_0 <- beta_0_st
  ## The likelihood reads this slot as log(sigma_v) -- every branch below forms
  ## sigv as exp(p[nr + 1]).
  sigma_v <- log(0.2 * uy)

  DR2 <- data_proc2(data, data_x, fancy_vars, fancy_vars_z, data_z, y_var,
    x_vars_vec,
    halton_num = NA, individual = NA, N, model_name, rand.gtre = NULL,
    fancy_vars_zp = DR1$fancy_vars_zp, data_zp = DR1$data_zp
  )

  data <- DR2$data
  Y <- DR2$Y

  data_i_vars <- DR2$data_i_vars
  data_z_vars <- as.matrix(data.frame(subset(data, select = z_vars)))
  data_zp_vars <- as.matrix(data.frame(subset(data, select = zp_vars)))
  ## With determinants the TTNLS intercept trades off against the scales'
  ## constants, and fitted() dropped the determinant term (#263).
  .varies <- function(Z) {
    any(apply(Z, 2L, function(col) length(unique(col)) > 1L))
  }
  if (identical(model_name, "TTNLS") &&
    (.varies(data_z_vars) || .varies(data_zp_vars))) {
    stop("ttsfm(): model_name \"TTNLS\" takes no determinants of sigma_u or ",
      "sigma_w. With them its mean, b0 + x'b - sigma_u(z) + sigma_w(zw), ",
      "does not identify the intercept apart from the scales' constants, ",
      "so the reported intercept depended on the starting values, and ",
      "fitted(), residuals() and predict() left out the determinant term. ",
      "Use \"TTNE\" or \"TTHN\", or drop the determinants.",
      call. = FALSE
    )
  }

  .delta0 <- function(Z) {
    u <- .unit_z(Z)
    const <- apply(Z, 2L, function(z) all(z == z[1L]))
    0.1 * u + ifelse(const, .lu, 0)
  }
  delta <- .delta0(data_z_vars)
  delta_p <- .delta0(data_zp_vars)

  ## The sigma_v design.
  Zv <- .het_design(vhet, data, "vhet", caller = "ttsfm")
  n_zv_vars <- ncol(Zv)

  ## sigma_v from its block, for both likelihoods and both metric functions.
  ## On the log-SD scale with or without `vhet`, whatever `z_link` says: the
  ## block replaces the log(sigma_v) slot, and z_link governs only sigma_u and
  ## sigma_w.
  .tt_sigv <- function(d, clip = FALSE) {
    eta <- as.numeric(Zv %*% d)
    if (isTRUE(clip)) eta <- pmin(eta, .SFA_CONSTANTS$EXP_CLIP_UPPER)
    exp(eta)
  }

  ## Starting vector and labels depend on Zv, so they are built here.
  sigma_v_block <- if (is.null(vhet)) {
    sigma_v
  } else {
    ## A given `vhet` keeps the slot's log-SD scale, not `z_link`'s.
    .het_block_start(Zv, exp(sigma_v), "sd")
  }

  if (isTRUE(is.numeric(start_val))) {
    ## Checked here: a wrong length used to surface as R's "length of
    ## 'dimnames' [2] not equal to array extent" from the label matrix below.
    .n_par <- n_x_vars + ncol(Zv) + length(z_vars) + length(zp_vars)
    if (length(start_val) != .n_par || any(!is.finite(start_val))) {
      stop("ttsfm(): `start_val` must be ", .n_par, " finite numbers in the ",
        paste0(
          "optimizer's order (frontier, log sigma_v or the Zv. block, ",
          "the sigma_u "
        ),
        "block, the sigma_w block); it has length ", length(start_val), ".",
        call. = FALSE
      )
    }
    start_v <- start_val
  } else {
    start_v <- if (is.na(beta_0_st)) {
      unname(c(beta_hat, sigma_v_block, delta, delta_p))
    } else {
      unname(c(beta_0, beta_hat, sigma_v_block, delta, delta_p))
    }
  }

  .tt_units <- c(
    .unit_beta(data_i_vars, uy), .unit_z(Zv), .unit_z(data_z_vars),
    .unit_z(data_zp_vars)
  )

  ## Output label matrix
  out <- matrix(0, nrow = 3, ncol = length(start_v))
  rownames(out) <- c("par", "st_err", "t-val")
  colnames(out) <- c(
    x_vars_vec,
    if (is.null(vhet)) "sigv" else paste0("Zv.", colnames(Zv)),
    z_vars, zp_vars
  )


  ## The rest of TTNE and TTHN, which report identically.
  .finish <- function(fn, out, opt, RP, end_time, start_v, metrics) {
    ## A fit that could not report a standard error used to say nothing about
    ## it, however long it had taken to get there (A53).
    .sm <- if (optHessian == TRUE) {
      .se_missing_report(
        out["st_err", ], colnames(out), opt$hessian,
        paste0("ttsfm(model_name = \"", model_name, "\"): ")
      )
    } else {
      NULL
    }
    if (!is.null(.sm)) warning(.sm$message, call. = FALSE)

    results <- list(
      t(out), c(opt), end_time, start_v, model_name, formula,
      out["par", ], out["st_err", ], out["t-val", ], metrics, call
    )
    class(results) <- "sfareg"
    names(results) <- c(
      "out", "opt", "total_time", "start_v", "model_name",
      "formula", "coefficients", "std.errors", "t.values", "metrics", "call"
    )
    results$inefdec <- isTRUE(inefdec)
    results$z_link <- z_link
    ## Appended, not rebuilt: re-listing eleven values against eleven names to
    ## add one field is how a misalignment gets introduced (see sfm.R).
    if (!is.null(.sm)) results$se_unresolved <- .sm
    ## Rows actually used; bread() scales by this.
    results$nobs <- length(as.numeric(Y))
    results$anchor_resid <- .sfa_anchor_resid(data_i_vars, Y)
    ## Optionally retain the objective for estfun()/vcov(type = "bhhh").
    results$par_scale <- RP$jac
    ## Provenance for a heteroskedastic-noise fit, and the fitted vector itself.
    if (!is.null(vhet)) {
      results$vhet <- vhet
      if (length(used_rows) == results$nobs) results$used_rows <- used_rows
      results$sigma_v <- as.numeric(
        .tt_sigv(opt$par[n_x_vars + seq_len(n_zv_vars)],
          clip = identical(model_name, "TTHN")
        )
      )
    }
    if (isTRUE(keep_objective)) results$objective <- fn
    .sfa_keep_data(results, data_supplied)
  }

  if (model_name == "TTNE") {
    ## `per_obs = TRUE` returns per-observation log-likelihoods (estfun, BHHH).
    fn <- function(p, per_obs = FALSE) {
      nr <- n_x_vars ## number of regressors in regression
      nzu <- n_z_vars ## number of determinants for u component
      nzw <- n_zp_vars ## number of determinants for w component

      nzv <- n_zv_vars ## width of the sigma_v block; 1 unless `vhet` was given
      sigv <- .tt_sigv(p[nr + seq_len(nzv)])
      sigu <- .z_sigma((data_z_vars %*% p[nr + nzv + seq_len(nzu)]))
      sigw <- .z_sigma((data_zp_vars %*% p[nr + nzv + nzu + seq_len(nzw)]))


      ## Numerical safety (added to fix a real "non-finite value supplied by
      ## optim" error reported from the TTNE example).
      sigu <- pmax(sigu, .SFA_CONSTANTS$MIN_POSITIVE)
      sigw <- pmax(sigw, .SFA_CONSTANTS$MIN_POSITIVE)

      e <- Y - data_i_vars %*% p[1:nr]
      denom <- sigu + sigw

      a <- (sigv^2) / (2 * sigw^2) - e / sigw
      b <- e / sigv - sigv / sigw

      alpha <- e / sigu + (sigv^2) / (2 * sigu^2)
      beta <- -e / sigv - sigv / sigu

      ## log(pnorm(beta) e^alpha + pnorm(b) e^a) by log-sum-exp: nothing to
      ## clip and neither pnorm() can underflow (gap A32). Where a tilt is
      ## large its two terms cancel, so those entries go through .log_exp_phi().
      l1 <- pnorm(beta, log.p = TRUE) + alpha
      l2 <- pnorm(b, log.p = TRUE) + a
      .b1 <- which(!is.finite(alpha) | abs(alpha) > 50)
      .b2 <- which(!is.finite(a) | abs(a) > 50)
      if (length(.b1)) {
        l1[.b1] <- .log_exp_phi(
          as.numeric(e)[.b1], rep_len(sigv, length(e))[.b1],
          rep_len(as.numeric(1 / sigu), length(e))[.b1]
        )
      }
      if (length(.b2)) {
        l2[.b2] <- .log_exp_phi(
          -as.numeric(e)[.b2], rep_len(sigv, length(e))[.b2],
          rep_len(as.numeric(1 / sigw), length(e))[.b2]
        )
      }
      ll <- -log(denom) + pmax(l1, l2) + log1p(exp(-abs(l1 - l2)))

      ## NOTE: fn is passed to minimizers (bobyqa/psoptim/optim all minimize
      ## by default, see opts.R -- none of them flip the sign).
      .tt_objective(ll, per_obs)
    }

    start_time <- .start_time()

    fn <- .with_units(fn, .tt_units)
    stages <- .tt_optimize(fn, start_v, formula, n_x_vars, n_z_vars, n_zp_vars,
      n_zv_vars,
      maxit.bobyqa = maxit.bobyqa, rand.psoptim = rand.psoptim,
      maxit.psoptim = maxit.psoptim, PSopt = PSopt, maxit.optim = maxit.optim,
      optHessian = optHessian, Method = Method, verbose = verbose
    )
    opt <- stages$opt
    start_v <- stages$start_v

    end_time <- .end_time(start_time)

    .tt_warn_convergence(opt, optHessian, model_name, fn)
    st_err <- .hessian_se(opt, optHessian)
    ## Natural scale and distinct names; see .tt_report() above.
    RP <- .tt_report(opt$par, st_err, n_x_vars, n_z_vars, n_zp_vars,
      x_vars_vec, z_vars, zp_vars, z_link,
      zv_names = if (is.null(vhet)) NULL else colnames(Zv)
    )
    colnames(out) <- RP$names
    t_val <- RP$tval
    out[1, ] <- RP$par
    out[2, ] <- RP$se
    out[3, ] <- t_val

    ## metrics
    metrics_ne <- function(p, e = NULL, y = Y, xx = data_i_vars,
                           zu = data_z_vars, zw = data_zp_vars,
                           alphahat = NULL) {
      if (is.null(e)) {
        nr <- ncol(xx) ## Calculate number of regressors in regression
        nzu <- ncol(zu) ## Calculate number of determinants for u component
        nzw <- ncol(zw) ## Calculate number of determinants for w component

        ep_hat <- y - xx %*% p[1:nr]

        if (!is.null(alphahat)) {
          ## Was `alpha.hat` (an undefined global -- flagged by R CMD check's
          ## "no visible binding for global variable" NOTE).
          ep_hat <- y - xx %*% p[1:nr] - alphahat
        }


        nzv <- n_zv_vars
        sig_v <- .tt_sigv(p[nr + seq_len(nzv)])
        sig_u <- .z_sigma((zu %*% p[nr + nzv + seq_len(nzu)]))
        sig_w <- .z_sigma((zw %*% p[nr + nzv + nzu + seq_len(nzw)]))
      } else {
        ep_hat <- e

        sig_v <- exp(p[1])
        sig_u <- exp(p[2])
        sig_w <- exp(p[3])

        ## Have to correct for the shift in our residuals to begin with
        ep_hat <- e - sig_u + sig_w
      }
      ## Use 8.23 and 8.26 to construct metrics
      ## Setup necessary parameters needed.
      lambda <- 1 / sig_w + 1 / sig_u
      a1 <- sig_v^2 / (2 * sig_u^2) + ep_hat / sig_u
      b1 <- -(ep_hat / sig_v + sig_v / sig_u)
      a2 <- sig_v^2 / (2 * sig_w^2) - ep_hat / sig_w
      b2 <- ep_hat / sig_v - sig_v / sig_w
      chi1 <- pnorm(b2) + exp(a1 - a2) * pnorm(b1)
      chi2 <- exp(a2 - a1) * chi1

      Eew.cond <- (lambda / (chi2 * (lambda - 1))) * (pnorm(b1) +
        exp(0.5 * ((b2 + sig_v)^2 - b1^2)) * pnorm(b2 + sig_v))

      Eemw.cond <- (lambda / (chi2 * (1 + lambda))) * (pnorm(b1) +
        exp(a2 - a1 - b2 * sig_v + 0.5 * sig_v^2) * pnorm(b2 - sig_v))

      Eeu.cond <- (lambda / (chi1 * (lambda - 1))) * (pnorm(b2) +
        exp(0.5 * ((b1 + sig_v)^2 - b2^2)) * pnorm(b1 + sig_v))

      Eemu.cond <- (lambda / (chi1 * (1 + lambda))) * (pnorm(b2) +
        exp(a1 - a2 - b1 * sig_v + 0.5 * sig_v^2) * pnorm(b1 - sig_v))

      Eewmu.cond <- (exp((1 + sig_u) * (a1 + sig_v^2 / 2 / sig_u)) * pnorm(b1 -
        sig_v) +
        exp((1 - sig_w) * (a2 - sig_v^2 / 2 / sig_w)) *
          pnorm(b2 + sig_v)) / (exp(a1) * pnorm(b1) +
        exp(a2) * pnorm(b2))

      Eeumw.cond <- (exp((1 - sig_u) * (a1 - sig_v^2 / 2 / sig_u)) * pnorm(b1 +
        sig_v) +
        exp((1 + sig_w) * (a2 + sig_v^2 / 2 / sig_w)) *
          pnorm(b2 - sig_v)) / (exp(a1) * pnorm(b1) +
        exp(a2) * pnorm(b2))

      ## Now calculate the M1 and M2 metrics (these are information deficiency
      ## relative to the actual price) and M5 and M6 metrics.
      m1_ne <- 1 - Eemw.cond
      m2_ne <- Eeu.cond - 1

      m5_ne <- Eew.cond - 1
      m6_ne <- 1 - Eemu.cond

      m7_ne <- Eewmu.cond - 1
      m10_ne <- 1 - Eeumw.cond

      list(
        M1 = m1_ne, M2 = m2_ne, M5 = m5_ne, M6 = m6_ne, M7 = m7_ne,
        M10 = m10_ne, Eew.cond = Eew.cond, Eemw.cond = Eemw.cond,
        Eeu.cond = Eeu.cond, Eemu.cond = Eemu.cond, Eewmu.cond = Eewmu.cond,
        Eeumw.cond = Eeumw.cond
      )
    }

    metric_ne_res <- metrics_ne(p = opt$par)

    .finish(fn, out, opt, RP, end_time, start_v, metric_ne_res)
  } else if (model_name == "TTHN") {
    ## Normal - Half Normal - Half Normal two-tier stochastic frontier.
    fn <- function(p, per_obs = FALSE) {
      nr <- n_x_vars ## number of regressors in regression
      nzu <- n_z_vars ## number of determinants for u component
      nzw <- n_zp_vars ## number of determinants for w component

      ## Clip the linear predictors BEFORE exponentiating.
      ec <- .SFA_CONSTANTS$EXP_CLIP_UPPER
      nzv <- n_zv_vars ## width of the sigma_v block; 1 unless `vhet` was given
      sigv <- .tt_sigv(p[nr + seq_len(nzv)], clip = TRUE)
      sigu <- .z_sigma(pmin((data_z_vars %*% p[nr + nzv + seq_len(nzu)]), ec))
      sigw <- .z_sigma(pmin(
        (data_zp_vars %*% p[nr + nzv + nzu + seq_len(nzw)]),
        ec
      ))

      ## Numerical safety, same rationale as the analogous fix in the TTNE
      ## branch above: theta1/theta2/omega1/omega2 below divide by sigv.
      sigv <- pmax(sigv, .SFA_CONSTANTS$MIN_POSITIVE)
      sigu <- pmax(sigu, .SFA_CONSTANTS$MIN_POSITIVE)
      sigw <- pmax(sigw, .SFA_CONSTANTS$MIN_POSITIVE)

      e <- Y - data_i_vars %*% p[1:nr]

      theta1 <- sigw / sigv
      theta2 <- sigu / sigv
      s <- sqrt(sigv^2 + sigw^2 + sigu^2)
      omega1 <- s * sqrt(1 + theta2^2) / theta1
      omega2 <- s * sqrt(1 + theta1^2) / theta2
      lambda1 <- (theta2 / theta1) * sqrt(1 + theta1^2 + theta2^2)
      lambda2 <- (theta1 / theta2) * sqrt(1 + theta1^2 + theta2^2)

      rho1 <- pmin(
        pmax(lambda1 / sqrt(1 + lambda1^2), -.TT_RHO_MAX),
        .TT_RHO_MAX
      )
      rho2 <- pmin(
        pmax(-lambda2 / sqrt(1 + lambda2^2), -.TT_RHO_MAX),
        .TT_RHO_MAX
      )

      x1 <- e / omega1
      x2 <- e / omega2

      ## Bivariate standard normal CDF Phi2(x, 0; rho); see .tt_biv() above for
      ## why this is not a per-observation loop.
      biv_cdf <- function(xvec, rhovec) .tt_biv(xvec, 0, rhovec)

      ## Defensive tryCatch: a pathological parameter draw during optimization
      ## can make pmnorm() itself throw.
      PP <- suppressWarnings(tryCatch(
        list(p1 = biv_cdf(x1, rho1), p2 = biv_cdf(x2, rho2)),
        error = function(e) NULL
      ))
      if (is.null(PP)) {
        return(.tt_objective(NULL, per_obs))
      }
      D <- PP$p1 - PP$p2

      ## D is a difference of two bivariate normal CDFs of the same order of
      ## magnitude.
      dtol <- 8 * .Machine$double.eps * pmax(abs(PP$p1), abs(PP$p2))
      if (any(!is.finite(D)) || any(D <= pmax(dtol, .Machine$double.xmin))) {
        ## Refuse the draw, but keep one entry per observation under per_obs.
        if (isTRUE(per_obs)) {
          return(rep(-.TT_PENALTY / length(D), length(D)))
        }
        return(.TT_PENALTY)
      }

      ll <- log(2 * sqrt(2) / sqrt(pi)) - log(s) - (e^2) / (2 * s^2) + log(D)

      ## Same minimizer-sign convention as the TTNE branch above: return the
      ## NEGATIVE summed log-likelihood (bobyqa/psoptim/optim all minimize fn).
      .tt_objective(ll, per_obs)
    }

    start_time <- .start_time()

    fn <- .with_units(fn, .tt_units)
    stages <- .tt_optimize(fn, start_v, formula, n_x_vars, n_z_vars, n_zp_vars,
      n_zv_vars,
      maxit.bobyqa = maxit.bobyqa, rand.psoptim = rand.psoptim,
      maxit.psoptim = maxit.psoptim, PSopt = PSopt, maxit.optim = maxit.optim,
      optHessian = optHessian, Method = Method, verbose = verbose
    )
    opt <- stages$opt
    start_v <- stages$start_v

    end_time <- .end_time(start_time)

    ## Stage comparison. Only when the full chain ran -- the two branches above
    ## deliberately return an earlier stage when the later ones were switched
    ## off, and that is a request, not an accident.
    if (optHessian == TRUE) {
      .bs <- .tt_best_stage(fn, list(
        bobyqa = stages$bob1, psoptim = stages$opt00,
        optim = opt
      ),
      model_name,
      verbose = verbose, optHessian = optHessian
      )
      if (!is.null(.bs) && !identical(.bs$which, "optim")) {
        warning(sprintf(
          paste0(
            "ttsfm() %s: the final optimizer stage did not attain the ",
            paste0(
              "best objective: %s reached %.10g against optim()'s %s, ",
              paste0(
                "so the %s result is returned instead. The TTHN ",
                paste0(
                  "log-likelihood has a nearly flat direction in ",
                  paste0(
                    "sigma_v (see ?ttsfm), and a later stage can ",
                    "travel along it without improving."
                  )
                )
              )
            )
          ),
          model_name, .bs$which, .bs$values[[.bs$which]],
          if ("optim" %in% names(.bs$values) &&
            is.finite(.bs$values[["optim"]])) {
            sprintf("%.10g", .bs$values[["optim"]])
          } else {
            "a non-finite value"
          },
          .bs$which
        ), call. = FALSE)
        opt <- .bs$opt
      }
    }

    .tt_warn_convergence(opt, optHessian, model_name, fn)
    st_err <- .hessian_se(opt, optHessian)
    ## Natural scale and distinct names; see .tt_report() above.
    RP <- .tt_report(opt$par, st_err, n_x_vars, n_z_vars, n_zp_vars,
      x_vars_vec, z_vars, zp_vars, z_link,
      zv_names = if (is.null(vhet)) NULL else colnames(Zv)
    )
    colnames(out) <- RP$names
    t_val <- RP$tval
    out[1, ] <- RP$par
    out[2, ] <- RP$se
    out[3, ] <- t_val

    ## Information-deficiency metrics, generalized to a parameter-vector input
    ## the same way metrics.ne() above is.
    metrics_hn <- function(p, e = NULL, y = Y, xx = data_i_vars,
                           zu = data_z_vars, zw = data_zp_vars) {
      nr <- ncol(xx)
      nzu <- ncol(zu)
      nzw <- ncol(zw)

      if (is.null(e)) {
        ep_hat <- y - xx %*% p[1:nr]
      } else {
        ep_hat <- e
      }

      nzv <- n_zv_vars
      sig_v <- .tt_sigv(p[nr + seq_len(nzv)])
      ## Offset by the sigma_v block's WIDTH, as fn() and metrics.ne() are
      ## (gap A89): with `vhet` the block is nzv slots, and positions fixed
      ## at nr + 2 built sigma_u from a Zv. coefficient.
      sig_u <- .z_sigma((zu %*% p[nr + nzv + seq_len(nzu)]))
      sig_w <- .z_sigma((zw %*% p[nr + nzv + nzu + seq_len(nzw)]))

      theta1 <- sig_w / sig_v
      theta2 <- sig_u / sig_v
      s <- sqrt(sig_v^2 + sig_u^2 + sig_w^2)
      omega1 <- s * sqrt(1 + theta2^2) / theta1
      omega2 <- s * sqrt(1 + theta1^2) / theta2
      lambda1 <- (theta2 / theta1) * sqrt(1 + theta1^2 + theta2^2)
      lambda2 <- (theta1 / theta2) * sqrt(1 + theta1^2 + theta2^2)

      rho1 <- lambda1 / sqrt(1 + lambda1^2)
      rho2 <- -lambda2 / sqrt(1 + lambda2^2)

      ## General bivariate standard normal CDF Phi2(x, y; rho).
      .biv2 <- function(xvec, yvec, rhovec) {
        n <- max(length(xvec), length(yvec), length(rhovec))
        suppressWarnings(tryCatch(.tt_biv(xvec, yvec, rhovec),
          error = function(e) rep(NA_real_, n)
        ))
      }

      ## Each of these was being computed twice -- Di differenced the same two
      ## terms F1i and F2i are built from -- so the branch paid for six passes
      ## over the data where two suffice.
      .b1 <- .biv2(ep_hat / omega1, 0, rho1)
      .b2 <- .biv2(ep_hat / omega2, 0, rho2)
      Di <- .b1 - .b2
      F1i <- 2 * .b1
      F2i <- 2 * .b2

      s1 <- sqrt(sig_v^2 + sig_w^2)
      s2 <- sqrt(sig_v^2 + sig_u^2)

      omega_w <- sig_w * s2 / s
      omega_u <- sig_u * s1 / s

      rho_uw <- -sig_w * sig_u / s1 / s2

      Eew.cond <- 2 * (F1i - F2i)^(-1) * exp(0.5 * omega_w^2 + (omega_w /
        omega1) * ep_hat) *
        (pnorm(-(ep_hat - sig_w^2) / omega2) - .biv2(-(ep_hat - sig_w^2) /
          omega2, -(omega_w + (ep_hat / omega1)), rho_uw))

      Eemw.cond <- 2 * (F1i - F2i)^(-1) * exp(0.5 * omega_w^2 - (omega_w /
        omega1) * ep_hat) *
        (pnorm(-(ep_hat + sig_w^2) / omega2) - .biv2(-(ep_hat + sig_w^2) /
          omega2, (omega_w - (ep_hat / omega1)), rho_uw))

      Eeu.cond <- 2 * (F1i - F2i)^(-1) * exp(0.5 * omega_u^2 - (omega_u /
        omega2) * ep_hat) *
        (pnorm((ep_hat + sig_u^2) / omega1) - .biv2(
          (ep_hat + sig_u^2) / omega1,
          ((ep_hat / omega2) - omega_u), rho_uw
        ))

      Eemu.cond <- 2 * (F1i - F2i)^(-1) * exp(0.5 * omega_u^2 + (omega_u /
        omega2) * ep_hat) *
        (pnorm((ep_hat - sig_u^2) / omega1) - .biv2(
          (ep_hat - sig_u^2) / omega1,
          ((ep_hat / omega2) + omega_u), rho_uw
        ))

      Eewmu.cond <- exp(((sig_w^2 + sig_u^2) / s^2) * (ep_hat + 0.5 * sig_v^
        2)) *
        (.biv2(
          (ep_hat + sig_v^2) / omega1, 0,
          rho1
        ) - .biv2((ep_hat + sig_v^2) / omega2, 0, rho2)) / Di

      Eeumw.cond <- exp(((sig_w^2 + sig_u^2) / s^2) * (0.5 * sig_v^2 -
        ep_hat)) *
        (.biv2(
          (ep_hat - sig_v^2) / omega1, 0,
          rho1
        ) - .biv2((ep_hat - sig_v^2) / omega2, 0, rho2)) / Di

      M1 <- 1 - Eemw.cond
      M2 <- Eeu.cond - 1
      M5 <- Eew.cond - 1
      M6 <- 1 - Eemu.cond
      M7 <- Eewmu.cond - 1
      M10 <- 1 - Eeumw.cond

      list(
        M1 = M1, M2 = M2, M5 = M5, M6 = M6, M7 = M7, M10 = M10,
        Eew.cond = Eew.cond, Eemw.cond = Eemw.cond,
        Eeu.cond = Eeu.cond, Eemu.cond = Eemu.cond, Eewmu.cond = Eewmu.cond,
        Eeumw.cond = Eeumw.cond
      )
    }

    metric_hn_res <- tryCatch(metrics_hn(p = opt$par), error = function(e) NULL)

    .finish(fn, out, opt, RP, end_time, start_v, metric_hn_res)
  } else if (model_name == "TTNLS") {
    ## Two-tier stochastic frontier via nonlinear least squares.
    fn <- function(p, per_obs = FALSE) {
      if (isTRUE(per_obs)) {
        stop("TTNLS is estimated by nonlinear least squares and has no ",
          "log-likelihood, so it has no per-observation contributions.",
          call. = FALSE
        )
      }
      nr <- n_x_vars
      nzu <- n_z_vars
      nzw <- n_zp_vars

      sigu <- .z_sigma(data_z_vars %*% p[(nr + 2):(nr + nzu + 1)])
      sigw <- .z_sigma(data_zp_vars %*% p[(nr + nzu + 2):(nr + nzu + nzw + 1)])

      e <- Y - data_i_vars %*% p[1:nr] + sigu - sigw
      ss <- e^2

      if (any(is.na(ss))) {
        return(.TT_PENALTY)
      }
      if (is.null(ss)) {
        return(.TT_PENALTY)
      }

      ss[is.infinite(ss)] <- sqrt(.Machine$double.xmax / length(ss))
      ss[is.nan(ss)] <- sqrt(.Machine$double.xmax / length(ss))

      sum(ss)
    }

    start_time <- .start_time()

    fn <- .with_units(fn, .tt_units)
    stages <- .tt_optimize(fn, start_v, formula, n_x_vars, n_z_vars, n_zp_vars,
      n_zv_vars,
      maxit.bobyqa = maxit.bobyqa, rand.psoptim = rand.psoptim,
      maxit.psoptim = maxit.psoptim, PSopt = PSopt, maxit.optim = maxit.optim,
      optHessian = optHessian, Method = Method, verbose = verbose
    )
    opt <- stages$opt
    start_v <- stages$start_v

    end_time <- .end_time(start_time)

    .tt_warn_convergence(opt, optHessian, model_name, fn)
    st_err <- rep(NA, length(opt$par))

    ## The scale parameters are NOT IDENTIFIED by this objective, so they
    ## are reported as NA rather than as numbers.
    nls_unident <- (n_x_vars + 1):length(opt$par)

    if (optHessian == TRUE) {
      st_err <- rep(NA_real_, length(opt$par))
      if (!isTRUE(as.numeric(sum(colMeans(opt$hessian))) == 0)) {
        ## Standard errors for the frontier coefficients only.
        H_b <- opt$hessian[1:n_x_vars, 1:n_x_vars, drop = FALSE]
        df_res <- length(as.numeric(Y)) - n_x_vars
        s2 <- if (df_res > 0) as.numeric(opt$value) / df_res else NA_real_
        st_err[1:n_x_vars] <- tryCatch(
          suppressWarnings(sqrt(diag(2 * s2 *
            solve(H_b)))),
          error = function(e) rep(NA_real_, n_x_vars)
        )
      }
    }

    if (any(is.finite(opt$par[nls_unident]))) {
      warning("ttsfm(model_name = \"TTNLS\"): nonlinear least squares ",
        "identifies the ",
        paste0(
          "frontier slopes and the composite (intercept + sigma_w - ",
          "sigma_u) only. "
        ),
        "sigma_v, sigma_u and sigma_w are not separately identified by the ",
        paste0(
          "sum-of-squares objective and are returned as NA; the ",
          "reported intercept "
        ),
        paste0(
          "absorbs sigma_w - sigma_u. Use model_name = \"TTNE\" or ",
          "\"TTHN\" if the "
        ),
        "individual scales are needed.",
        call. = FALSE
      )
    }
    opt$par[nls_unident] <- NA_real_
    st_err[nls_unident] <- NA_real_

    ## Natural scale and distinct names; see .tt_report() above.
    RP <- .tt_report(opt$par, st_err, n_x_vars, n_z_vars, n_zp_vars,
      x_vars_vec, z_vars, zp_vars, z_link,
      zv_names = if (is.null(vhet)) NULL else colnames(Zv)
    )
    colnames(out) <- RP$names
    t_val <- RP$tval
    out[1, ] <- RP$par
    out[2, ] <- RP$se
    out[3, ] <- t_val

    ## Information-deficiency metrics: unlike TTNE/TTHN these are direct
    ## functions of sigma_u/sigma_w only, not conditional on epsilon.
    metrics_nls <- function(p, zu = data_z_vars, zw = data_zp_vars) {
      nr <- ncol(data_i_vars)
      nzu <- ncol(zu)
      nzw <- ncol(zw)
      sig_u <- .z_sigma(zu %*% p[(nr + 2):(nr + nzu + 1)])
      sig_w <- .z_sigma(zw %*% p[(nr + nzu + 2):(nr + nzu + nzw + 1)])

      list(
        M1  = 1 - exp(-sig_w),
        M2  = exp(sig_u) - 1,
        M5  = exp(sig_w) - 1,
        M6  = 1 - exp(-sig_u),
        M7  = exp(sig_w - sig_u) - 1,
        M10 = 1 - exp(sig_u - sig_w)
      )
    }

    metric_nls_res <- tryCatch(metrics_nls(p = opt$par),
      error = function(e) NULL
    )

    results <- list(
      t(out), c(opt), end_time, start_v, model_name, formula,
      out["par", ], out["st_err", ], out["t-val", ], metric_nls_res, call
    )
    class(results) <- "sfareg"
    names(results) <- c(
      "out", "opt", "total_time", "start_v", "model_name",
      "formula", "coefficients", "std.errors", "t.values", "metrics", "call"
    )
    results$inefdec <- isTRUE(inefdec)
    results$z_link <- z_link
    results$nobs <- length(as.numeric(Y))
    results$anchor_resid <- .sfa_anchor_resid(data_i_vars, Y)
    .sfa_keep_data(results, data_supplied)
  } else {
    stop(paste0(
      "model_name '", model_name, "' is a recognized choice for ttsfm() but ",
      "has no implementation branch. ",
      "Valid, implemented options are: 'TTNE', 'TTHN', 'TTNLS'."
    ), call. = FALSE)
  }
}

## The three optimizer stages of every ttsfm() model. Each slot outside the
## sigma_v block takes the window [min(those slots) - differ, start_v[j] +
## differ].
.tt_optimize <- function(
  fn, start_v, formula, n_x_vars, n_z_vars, n_zp_vars,
  n_zv_vars, ...
) {
  prep <- list(n_x_vars = n_x_vars, n_z_vars = n_z_vars, n_zp_vars = n_zp_vars)
  iv <- n_x_vars + seq_len(n_zv_vars)
  .sfa_staged_optimize(fn, start_v, lower = function(s, differ) {
    ## .generate_sfa_bounds() leads with two slots for sigma_v and sigma_r.
    base <- .generate_sfa_bounds(formula, prep,
      inf_sub = if (is.null(differ)) -Inf else min(s[-iv]) - differ
    )[-c(1:2)]
    append(base, if (is.null(differ)) rep(-Inf, n_zv_vars) else s[iv] - differ,
      after = n_x_vars
    )
  }, ...)
}

## A non-zero code is reported, not a reason to discard the fit: .opt_optim()
## already rebuilds a FAILED stage 3, and L-BFGS-B returns code 52 at a
## discontinuity having improved the objective.
.tt_warn_convergence <- function(opt, optHessian, model_name, fn = NULL) {
  if (optHessian == TRUE && !is.null(opt$convergence) && opt$convergence != 0) {
    ## Codes 51/52 vary by platform at one optimum (#190): skip a stationary
    ## one.
    if (opt$convergence %in% c(51L, 52L) && !is.null(fn) &&
      isTRUE(.tt_stationary(fn, opt$par, opt$hessian, opt$value))) {
      return(invisible(FALSE))
    }
    warning(sprintf(
      paste0(
        "ttsfm() %s: the final optimizer stage returned a non-zero ",
        paste0(
          "convergence code (optim() message: \"%s\"). L-BFGS-B ",
          paste0(
            "reports this whenever its line search meets a ",
            paste0(
              "discontinuity, usually having improved the objective, ",
              paste0(
                "so the estimates below are reported rather than ",
                paste0(
                  "discarded. Check them, and consider a different ",
                  "formula, starting values or seed."
                )
              )
            )
          )
        )
      ),
      model_name, if (!is.null(opt$message)) opt$message else "unknown"
    ), call. = FALSE)
  }
  invisible(TRUE)
}

## Stationary when a Newton step promises a gain below sqrt(eps) * |objective|
## (the Newton decrement g' H^-1 g / 2); needs a positive definite Hessian.
.tt_stationary <- function(fn, par, hess, val) {
  np <- length(par)
  if (!np || !all(is.finite(par)) || !is.matrix(hess) || any(dim(hess) != np) ||
    !all(is.finite(hess)) || length(val) != 1L || !is.finite(val)) {
    return(FALSE)
  }
  u <- .units(fn, np)
  h <- 1e-5 * pmax(abs(par), if (is.null(u)) 1 else u)
  f1 <- function(p) {
    v <- suppressWarnings(tryCatch(fn(p), error = function(e) NA_real_))
    if (length(v) == 1L && is.numeric(v)) v else NA_real_
  }
  g <- vapply(seq_len(np), function(i) {
    e <- replace(numeric(np), i, h[i])
    (f1(par + e) - f1(par - e)) / (2 * h[i])
  }, numeric(1))
  ch <- tryCatch(chol((hess + t(hess)) / 2), error = function(e) NULL)
  if (!all(is.finite(g)) || is.null(ch)) {
    return(FALSE)
  }
  dec <- sum(backsolve(ch, g, transpose = TRUE)^2) / 2
  is.finite(dec) && dec <= sqrt(.Machine$double.eps) * max(1, abs(val))
}
