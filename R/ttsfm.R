## A large FINITE penalty for an unusable parameter draw, NOT
## .Machine$double.xmax. optim() differences the objective to get its gradient,
## and differencing 1.8e308 overflows to a non-finite value -- which does not
## steer the search away, it aborts the fit. sfm.R was converted to a finite
## penalty for exactly this reason after NGE died on 3 of 45 fits at N = 150;
## ttsfm.R was not, and its guard test only ever grepped sfm.R. See
## notes/code_history/ttsfm.md.
.TT_PENALTY <- 1e12

## rho reaches exactly +-1 once sigma_v is small enough relative to the two
## one-sided scales -- measured at sigma_v = 2.2e-16 with sigma_u = sigma_w = 1
## -- and pmnorm() is then handed a singular varcov. Hold it strictly inside.
.TT_RHO_MAX <- 1 - 1e-12

## Turn per-observation log-densities into the objective, or refuse.
##
## A non-finite entry means the draw could not be evaluated, and the only
## honest answer is the finite barrier the optimisers already understand. What
## this replaces substituted -sqrt(.Machine$double.xmax / n) for each one --
## about -9.5e152 at n = 200 -- which is 140 orders of magnitude past
## .TT_PENALTY and undid the very thing that penalty was introduced for. It
## also mapped a +Inf log-density to a huge NEGATIVE one, hiding the cause.
.tt_objective <- function(ll, per_obs = FALSE) {
  if (is.null(ll) || !length(ll) || any(!is.finite(ll))) {
    ## A refused draw has to keep its length under per_obs, or estfun()
    ## silently collapses the score matrix to one row. With no usable `ll`
    ## there is no length to keep, so the scalar barrier stands and the
    ## caller surfaces it.
    if (isTRUE(per_obs) && !is.null(ll) && length(ll)) {
      return(rep(-.TT_PENALTY / length(ll), length(ll)))
    }
    return(.TT_PENALTY)
  }
  if (isTRUE(per_obs)) return(ll)
  -sum(ll)
}

## Phi2(x, y; rho) at n points, without a per-observation loop.
##
## mnormt::pmnorm() vectorises over the ROWS of x for one varcov, but not over
## varcov, so the obvious mapply() costs one special-function call per
## observation: 2n per TTHN likelihood evaluation, and with a NUMERICAL gradient
## that is 2n(2p+1) per optimiser iteration. rho enters only through sigma_u and
## sigma_w, so with homoskedastic u and w -- the default, and the whole
## convergence design -- it is one number repeated n times and the entire vector
## costs a single call. Heteroskedastic z is handled by grouping on the distinct
## values of rho, which is never worse than the loop it replaces.
##
## Verified against the per-observation form: identical to the last bit.
.tt_biv <- function(xvec, yvec, rhovec) {
  n <- max(length(xvec), length(yvec), length(rhovec))
  xvec <- rep_len(xvec, n)
  yvec <- rep_len(yvec, n)
  rhovec <- rep_len(rhovec, n)
  ru <- unique(rhovec)
  ## Grouping only pays when the groups are large. With rho genuinely varying
  ## per observation each group is one row, and a 1-row matrix call costs MORE
  ## than the plain vector call -- measured at 0.60x, i.e. slower than the loop
  ## it replaced. So fall back to that loop when there is nothing to group.
  if (length(ru) > 0.5 * n) {
    return(mapply(function(xx, yy, rr) {
      mnormt::pmnorm(c(xx, yy), mean = c(0, 0),
        varcov = matrix(c(1, rr, rr, 1), 2, 2))
    }, xvec, yvec, rhovec))
  }
  out <- numeric(n)
  for (r in ru) {
    i <- which(rhovec == r)
    out[i] <- mnormt::pmnorm(cbind(xvec[i], yvec[i]), mean = c(0, 0),
      varcov = matrix(c(1, r, r, 1), 2, 2)
    )
  }
  out
}


## Keep whichever optimizer stage actually attained the lowest objective.
##
## Chris Parmeter, 2026-09-10, on TTHN: asked whether "comparison across
## optimization stages" had been implemented. It had not -- the three stages
## are CHAINED, each seeded from the last, and the final one is returned
## whatever it did. On a surface with a nearly flat direction that is a real
## hazard: stage 3 can wander a long way along the flat and come back with a
## worse objective than stage 1 or 2 reached, and nothing notices.
##
## The objective is RE-EVALUATED here rather than read off each stage's own
## `value`. That distinction is the whole safety of this: an earlier attempt at
## cross-stage comparison elsewhere in the package trusted the reported values
## and picked a stage whose value was +3.6e17, which is why it was reverted.
## A stage whose parameters do not evaluate finitely is simply not a candidate.
.tt_best_stage <- function(fn, cands, model_name, verbose = FALSE, optHessian = TRUE) {
  cands <- Filter(function(z) !is.null(z) && !is.null(z$par) && all(is.finite(z$par)), cands)
  if (!length(cands)) return(NULL)
  vals <- vapply(cands, function(z) {
    v <- suppressWarnings(tryCatch(fn(z$par), error = function(e) NA_real_))
    if (is.null(v) || length(v) != 1L || !is.finite(v)) NA_real_ else v
  }, numeric(1))
  if (all(is.na(vals))) return(NULL)
  k <- which.min(vals)
  ## optim() is the stage the chain ends on and the one with an exact Hessian,
  ## so another stage displaces it only by a margin optim() itself would have
  ## called an improvement: its own default relative tolerance, reltol =
  ## sqrt(.Machine$double.eps). A bare which.min() was deciding on ties -- on
  ## one TTHN seed a 2.8e-14 difference at an objective of 189, one unit in the
  ## last place, between two stages at the same point to 1e-10 -- which made
  ## the reported numbers platform-dependent and the warning a false alarm
  ## (gap A51).
  ko <- match("optim", names(cands))
  if (!is.na(ko) && !is.na(vals[[ko]]) && k != ko &&
    vals[[k]] >= vals[[ko]] - sqrt(.Machine$double.eps) * max(1, abs(vals[[ko]]))) {
    k <- ko
  }
  if (isTRUE(verbose)) {
    message(sprintf("ttsfm() %s: stage objectives %s; keeping %s.", model_name,
      paste(sprintf("%s = %.4f", names(cands), vals), collapse = ", "), names(cands)[k]))
  }
  ## Stages 1 and 2 return their OWN shapes, not optim()'s: bobyqa() gives
  ## par/fval/feval/ierr/msg and psoptim() gives par/value/counts/convergence/
  ## message. Neither carries a hessian. Returning one of them raw is gap A50.
  ## See notes/code_history/ttsfm.md.
  list(opt = .tt_as_optim(cands[[k]], fn, vals[[k]], names(cands)[k], optHessian,
                          ref = if (!is.na(ko)) cands[[ko]]),
       which = names(cands)[k], values = vals)
}

## Put a non-optim stage into optim()'s shape, with a Hessian of its own so the
## reported standard errors describe the point actually being reported -- the
## same requirement opt.optim()'s A42 guard imposes on its substitution.
## The Hessian comes from optim()'s own estimator, or is optim()'s at a tie (A53).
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
      "the stage-3 optim() result was not the best of the three stages; the %s result is reported",
      stage
    ),
    hessian = h
  )
}

## Report the three scales on their NATURAL scale, with names that tell the two
## one-sided components apart.  Chris Parmeter, 2026-09-11.
##
## ttsfm() used to put RAW OPTIMIZER VALUES in out[, "par"]: the row labelled
## "sigv" held log sigma_v, and the two variance-determinant rows were BOTH
## labelled "(Intercept)" in the homoskedastic case, so a reader could not tell
## u from w and none of the three numbers was on the scale the label implied.
## Reading that table without exponentiating is how one TTHN diagnosis went
## wrong.
##
## Where determinants ARE present there is no single sigma_u to report, so
## those rows stay as COEFFICIENTS and take the Zu./Zw. prefixes that sfm()'s
## heteroskedastic path already uses -- which also makes the two blocks
## distinguishable when both carry the same covariate names.
##
## The t-value stays par/se, as everywhere else in the package. Note that a
## t-statistic on a scale parameter is testing a BOUNDARY null and is not a
## conventional test; ?ttsfm says so.
## `zv_names` is NULL in the homoskedastic case and holds the sigma_v design's
## column names when `vhet` was given. It does double duty: it says how wide
## the sigma_v block is and whether there is a single sigma_v to report on its
## natural scale at all. With a `vhet` there is not -- those rows stay
## COEFFICIENTS and take a Zv. prefix, exactly as the u and w blocks already do
## when they carry determinants.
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
    names = c(x_vars_vec,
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
  ## Scale the variance-determinant predictor sits on. ttsfm() has always used
  ## the standard deviation, like sfm(); "var" matches psfm() and the competing
  ## packages, so a delta can be compared across entry points. The default
  ## preserves existing behaviour. See gap C1.
  z_link <- match.arg(z_link)
  .z_sigma <- if (identical(z_link, "sd")) function(eta) exp(eta) else function(eta) sqrt(exp(eta))

  ## HETEROSKEDASTIC NOISE. sigma_v may be driven by its own covariates,
  ## through a named argument rather than a further pipe segment -- the
  ## decision sfm() already made for `vhet`, for the reason recorded in
  ## notes/SIGMA_V_DESIGN_PROPOSAL.md: a pipe POSITION already means two
  ## different things across the entry points and a fourth would make it
  ## three.
  ##
  ## Both closed-form two-tier likelihoods are written elementwise in e, with
  ## sigma_v the only scalar left in them, so this changes what sigma_v IS and
  ## nothing about how either density is formed.
  ##
  ## WITH `vhet` NULL NOTHING BELOW CHANGES. The sigma_v block is then the
  ## single log-scale slot it has always been, reached by the identical
  ## expressions, so an existing call cannot be moved by this feature.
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
  ## argument, and the named one is spliced into its pipe position here, so
  ## everything below this line sees one canonical formula and no likelihood,
  ## data_proc() tier or bounds section had to change.
  ##
  ## PIPES ARE UNCHANGED. With no named argument given this returns `formula`
  ## itself -- the identical object -- so an existing pipe call does not enter
  ## the new path at all and cannot be affected by it.
  formula <- .sfa_splice_het_formula(formula, model_name, list(uhet = uhet, whet = whet),
                                     "ttsfm")
  .check_model_formula_pipes(formula, model_name)
  .check_optim_method(Method)

  ## Complete cases over `vhet` BEFORE data_proc(), so its row bookkeeping
  ## and the Zv design cannot fall out of step -- same ordering as sfm().
  if (!is.null(vhet)) data <- .het_prefilter(data, list(vhet))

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
  if (length(unlist(form_parts)) > 4) { ## might need to incorporate this above
    formula_zp <- DR1$formula_zp
    intercept_zp <- DR1$intercept_zp
    n_zp_vars <- DR1$n_zp_vars
    zp_vars <- DR1$zp_vars
    zp_vars_vec <- DR1$zp_vars_vec
    zp_zp_vec <- DR1$zp_zp_vec
  }


  ## Default starting values for variance equations
  delta <- rep(0.1, length(z_vars))
  delta_p <- rep(0.1, length(zp_vars))
  plm_lm <- lm(formula_x, data_orig)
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
  ## sigv as exp(p[nr + 1]). The value 0.2 was carried over from the reference
  ## implementation in `base code/ttsfm/2TierR.Rnw`, which parameterises sigma_v
  ## DIRECTLY, so the optimiser was in fact starting at exp(0.2) = 1.22 rather
  ## than at 0.2 -- four times the truth on the package's own TTHN design.
  sigma_v <- log(0.2)

  DR2 <- data_proc2(data, data_x, fancy_vars, fancy_vars_z, data_z, y_var, x_vars_vec, halton_num = NA, individual = NA, N, model_name, rand.gtre = NULL,
    fancy_vars_zp = DR1$fancy_vars_zp, data_zp = DR1$data_zp)

  data <- DR2$data
  Y <- DR2$Y

  data_i_vars <- DR2$data_i_vars
  data_z_vars <- as.matrix(data.frame(subset(data, select = z_vars)))
  data_zp_vars <- as.matrix(data.frame(subset(data, select = zp_vars)))

  ## The sigma_v design. Intercept-only when `vhet` is NULL, which IS the
  ## homoskedastic case: one column of ones times one coefficient is the
  ## single slot the likelihood has always read, so both cases are one code
  ## path rather than two that have to be kept in step.
  ##
  ## Built here, after data_proc2(), because that is the step that settles
  ## which rows survive; building it from the pre-processed frame would give a
  ## design matrix with more rows than Y.
  Zv <- .het_design(vhet, data, "vhet", caller = "ttsfm")
  n_zv_vars <- ncol(Zv)

  ## sigma_v from its block, for both likelihoods and both metric functions.
  ##
  ## With `vhet` NULL, Zv is one column of ones and `Zv %*% d` is d exactly
  ## -- multiplying by 1 is exact in floating point -- so this is the same
  ## exp(p[nr + 1]) the branches below have always formed, returned as a
  ## length-n vector of one repeated value. Every expression that consumes it
  ## is elementwise, so it treats that vector exactly as it treated the scalar.
  ##
  ## `clip` is passed by the TTHN branch only, because that branch clips its
  ## predictor and the TTNE branch does not. Clipping where TTNE never did
  ## would change which draws it refuses, so the asymmetry is deliberate.
  .tt_sigv <- function(d, clip = FALSE) {
    eta <- as.numeric(Zv %*% d)
    if (isTRUE(clip)) eta <- pmin(eta, .SFA_CONSTANTS$EXP_CLIP_UPPER)
    if (is.null(vhet)) exp(eta) else .z_sigma(eta)
  }

  ## The starting vector and the label matrix are built HERE rather than above
  ## because both now depend on Zv.
  ##
  ## The sigma_v block occupies the slot the single `sigv` parameter used to,
  ## so every index below shifts by n_zv_vars - 1 and by nothing at all in the
  ## homoskedastic case.
  sigma_v_block <- if (is.null(vhet)) {
    sigma_v
  } else {
    ## A given `vhet` puts the block on `z_link`'s scale, like `uhet` and
    ## `whet`; the NULL case keeps log(sigma_v) whatever `z_link` says,
    ## because that is what the homoskedastic parameterization has always
    ## been and changing it would move existing fits.
    .het_block_start(Zv, exp(sigma_v), z_link)
  }

  if (isTRUE(is.numeric(start_val))) {
    start_v <- start_val
  } else {
    start_v <- if (is.na(beta_0_st)) {
      unname(c(beta_hat, sigma_v_block, delta, delta_p))
    } else {
      unname(c(beta_0, beta_hat, sigma_v_block, delta, delta_p))
    }
  }

  ## Output label matrix
  out <- matrix(0, nrow = 3, ncol = length(start_v))
  rownames(out) <- c("par", "st_err", "t-val")
  colnames(out) <- c(
    x_vars_vec,
    if (is.null(vhet)) "sigv" else paste0("Zv.", colnames(Zv)),
    z_vars, zp_vars
  )


  if (model_name == "TTNE") {
    ## `per_obs = TRUE` returns the per-observation log-likelihood
    ## contributions instead of the negative sum, for estfun.sfareg() and
    ## vcov(type = "bhhh"). p holds LOG sigmas; vcov() delta-corrects onto
    ## the reported scale with `par_scale`.
    fn <- function(p, per_obs = FALSE) {
      nr <- n_x_vars ## number of regressors in regression
      nzu <- n_z_vars ## number of determinants for u component
      nzw <- n_zp_vars ## number of determinants for w component

      nzv <- n_zv_vars ## width of the sigma_v block; 1 unless `vhet` was given
      sigv <- .tt_sigv(p[nr + seq_len(nzv)])
      sigu <- .z_sigma((data_z_vars %*% p[nr + nzv + seq_len(nzu)]))
      sigw <- .z_sigma((data_zp_vars %*% p[nr + nzv + nzu + seq_len(nzw)]))

      # if (sigv<= 1e-6){stop("Variance too small")}

      ## Numerical safety (added to fix a real "non-finite value supplied by
      ## optim" error reported from the TTNE example).
      sigu <- pmax(sigu, .SFA_CONSTANTS$MIN_POSITIVE)
      sigw <- pmax(sigw, .SFA_CONSTANTS$MIN_POSITIVE)

      e <- Y - data_i_vars %*% p[1:nr]
      a <- (sigv^2) / (2 * sigw^2) - e / sigw
      b <- e / sigv - sigv / sigw

      alpha <- e / sigu + (sigv^2) / (2 * sigu^2)
      beta <- -e / sigv - sigv / sigu

      denom <- sigu + sigw

      ## log(pnorm(beta) e^alpha + pnorm(b) e^a) by log-sum-exp: nothing to
      ## clip and neither pnorm() can underflow (gap A32).
      l1 <- pnorm(beta, log.p = TRUE) + alpha
      l2 <- pnorm(b, log.p = TRUE) + a
      ll <- -log(denom) + pmax(l1, l2) + log1p(exp(-abs(l1 - l2)))

      ## NOTE: fn is passed to minimizers (bobyqa/psoptim/optim all minimize
      ## by default, see opts.R -- none of them flip the sign).
      return(.tt_objective(ll, per_obs))
    }

    Start.Time <- start.time()

    prep <- list(n_x_vars, n_z_vars, n_zp_vars)
    names(prep) <- c("n_x_vars", "n_z_vars", "n_zp_vars")

    ## Bounds: .generate_sfa_bounds() returns one lower bound per beta/delta/
    ## delta_p slot.
    lower.BOB0 <- .generate_sfa_bounds(formula, prep)[-c(1:2)]
    lower.BOB <- append(lower.BOB0, rep(-Inf, n_zv_vars), after = n_x_vars)


    ## ---- Stage 1: bobyqa
    Opt.Bobyqa <- opt.bobyqa(
      fn = fn,
      start_v = start_v,
      lower.bobyqa = lower.BOB,
      maxit.bobyqa = maxit.bobyqa,
      bob.TF = TRUE,
      verbose = verbose
    )

    start_v <- Opt.Bobyqa$start_v
    start_feval <- Opt.Bobyqa$start_feval
    bob1 <- Opt.Bobyqa$bob1

    ## ---- Stage 2: psoptim Every OTHER parameter's window here is
    ## [min(start_v of all other slots) - differ, start_v[j] + differ].
    differ <- 10
    .iv_s <- n_x_vars + seq_len(n_zv_vars)
    lower1_0 <- .generate_sfa_bounds(formula, prep, inf_sub = min(start_v[-.iv_s]) - differ)[-c(1:2)]
    lower1 <- append(lower1_0, start_v[.iv_s] - differ, after = n_x_vars)

    Opt.Psoptim <- opt.psoptim(
      fn = fn,
      start_v,
      lower.psoptim = lower1,
      upper.psoptim = c(start_v + differ),
      rand.psoptim = rand.psoptim,
      maxit.psoptim = maxit.psoptim,
      psopt.TF = PSopt,
      verbose = verbose
    )

    start_v <- Opt.Psoptim$start_v
    start_feval <- Opt.Psoptim$start_feval
    opt00 <- Opt.Psoptim$opt00

    ## ---- Stage 3: optim
    differ <- 1
    .iv_s <- n_x_vars + seq_len(n_zv_vars)
    lower1_0 <- .generate_sfa_bounds(formula, prep, inf_sub = min(start_v[-.iv_s]) - differ)[-c(1:2)]
    lower1 <- append(lower1_0, start_v[.iv_s] - differ, after = n_x_vars)

    Opt.Optim <- opt.optim(
      fn = fn,
      start_v = start_v,
      lower.optim = lower1,
      upper.optim = c(start_v + differ),
      maxit.optim = maxit.optim,
      opt.TF = optHessian,
      method = Method,
      optHessian = optHessian,
      verbose = verbose
    )

    start_v <- Opt.Optim$start_v
    start_feval <- Opt.Optim$start_feval
    opt <- Opt.Optim$opt

    End.Time <- end.time(Start.Time)

    ## Preserve current fallback logic
    if (optHessian == FALSE && PSopt == FALSE) {
      opt <- .as_optim(bob1)
    }

    if (optHessian == FALSE && PSopt == TRUE) {
      opt <- opt00
    }

    ## Was a stop(); now a warning. The bug it was written for -- accepting a
    ## FAILED stage 3 whose par/value/hessian were garbage -- is handled
    ## upstream now: opt.optim() rebuilds at the stage-2 point whenever the
    ## value or the Hessian is non-finite. What was left was over-strict, and it
    ## was throwing away GOOD fits. L-BFGS-B returns code 52
    ## (ABNORMAL_TERMINATION_IN_LNSRCH) whenever its line search meets a
    ## discontinuity -- for TTHN, the -708 cliff the D floor used to create --
    ## and it does so HAVING IMPROVED the objective. Measured: N = 400 seed 23
    ## and N = 800 seed 23 both returned code 52 with usable estimates where
    ## the stop() had aborted the fit outright. A non-zero code is information
    ## worth printing, not a reason to discard the answer.
    if (optHessian == TRUE && !is.null(opt$convergence) && opt$convergence != 0) {
      warning(sprintf(
        "ttsfm() %s: the final optimizer stage returned a non-zero convergence code (optim() message: \"%s\"). L-BFGS-B reports this whenever its line search meets a discontinuity, usually having improved the objective, so the estimates below are reported rather than discarded. Check them, and consider a different formula, starting values or seed.",
        model_name, if (!is.null(opt$message)) opt$message else "unknown"
      ), call. = FALSE)
    }


    ## now for st errs
    if (optHessian == FALSE & PSopt == FALSE) {
      opt <- .as_optim(bob1)
      st_err <- rep(NA, length(opt$par))
    }

    if (optHessian == FALSE & PSopt == TRUE) {
      opt <- opt00
      st_err <- rep(NA, length(opt$par))
    }

    if (optHessian == TRUE) {
      ## solve() on a singular Hessian errors outright, which threw away a fit
      ## that had already taken minutes; report it as missing instead (A53).
      st_err <- if (isTRUE(as.numeric(sum(colMeans(opt$hessian))) == 0)) {
        rep(NA, length(opt$par))
      } else {
        tryCatch(suppressWarnings(sqrt(diag(solve(opt$hessian)))),
          error = function(e) rep(NA_real_, length(opt$par))
        )
      }
    }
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
    metrics.ne <- function(p, e = NULL, y = Y, xx = data_i_vars, zu = data_z_vars, zw = data_zp_vars, alphahat = NULL) {
      if (is.null(e)) {
        nr <- ncol(xx) ## Calculate number of regressors in regression
        nzu <- ncol(zu) ## Calculate number of determinants for u component
        nzw <- ncol(zw) ## Calculate number of determinants for w component

        ep.hat <- y - xx %*% p[1:nr]

        if (!is.null(alphahat)) {
          ## Was `alpha.hat` (an undefined global -- flagged by R CMD check's
          ## "no visible binding for global variable" NOTE).
          ep.hat <- y - xx %*% p[1:nr] - alphahat
        }


        nzv <- n_zv_vars
        sig.v <- .tt_sigv(p[nr + seq_len(nzv)])
        sig.u <- .z_sigma((zu %*% p[nr + nzv + seq_len(nzu)]))
        sig.w <- .z_sigma((zw %*% p[nr + nzv + nzu + seq_len(nzw)]))
      } else {
        ep.hat <- e

        sig.v <- exp(p[1])
        sig.u <- exp(p[2])
        sig.w <- exp(p[3])

        ## Have to correct for the shift in our residuals to begin with
        ep.hat <- e - sig.u + sig.w
      }
      ## Use 8.23 and 8.26 to construct metrics
      ## Setup necessary parameters needed.
      lambda <- 1 / sig.w + 1 / sig.u
      a1 <- sig.v^2 / (2 * sig.u^2) + ep.hat / sig.u
      b1 <- -(ep.hat / sig.v + sig.v / sig.u)
      a2 <- sig.v^2 / (2 * sig.w^2) - ep.hat / sig.w
      b2 <- ep.hat / sig.v - sig.v / sig.w
      chi1 <- pnorm(b2) + exp(a1 - a2) * pnorm(b1)
      chi2 <- exp(a2 - a1) * chi1

      Eew.cond <- (lambda / (chi2 * (lambda - 1))) * (pnorm(b1) +
        exp(0.5 * ((b2 + sig.v)^2 - b1^2)) * pnorm(b2 + sig.v))

      Eemw.cond <- (lambda / (chi2 * (1 + lambda))) * (pnorm(b1) +
        exp(a2 - a1 - b2 * sig.v + 0.5 * sig.v^2) * pnorm(b2 - sig.v))

      Eeu.cond <- (lambda / (chi1 * (lambda - 1))) * (pnorm(b2) +
        exp(0.5 * ((b1 + sig.v)^2 - b2^2)) * pnorm(b1 + sig.v))

      Eemu.cond <- (lambda / (chi1 * (1 + lambda))) * (pnorm(b2) +
        exp(a1 - a2 - b1 * sig.v + 0.5 * sig.v^2) * pnorm(b1 - sig.v))

      Eewmu.cond <- (exp((1 + sig.u) * (a1 + sig.v^2 / 2 / sig.u)) * pnorm(b1 - sig.v) +
        exp((1 - sig.w) * (a2 - sig.v^2 / 2 / sig.w)) *
          pnorm(b2 + sig.v)) / (exp(a1) * pnorm(b1) +
        exp(a2) * pnorm(b2))

      Eeumw.cond <- (exp((1 - sig.u) * (a1 - sig.v^2 / 2 / sig.u)) * pnorm(b1 + sig.v) +
        exp((1 + sig.w) * (a2 + sig.v^2 / 2 / sig.w)) *
          pnorm(b2 - sig.v)) / (exp(a1) * pnorm(b1) +
        exp(a2) * pnorm(b2))

      ## Now calculate the M1 and M2 metrics (these are information deficiency
      ## relative to the actual price) and M5 and M6 metrics.
      M1.ne <- 1 - Eemw.cond
      M2.ne <- Eeu.cond - 1

      M5.ne <- Eew.cond - 1
      M6.ne <- 1 - Eemu.cond

      M7.ne <- Eewmu.cond - 1
      M10.ne <- 1 - Eeumw.cond

      return(list(
        M1 = M1.ne, M2 = M2.ne, M5 = M5.ne, M6 = M6.ne, M7 = M7.ne, M10 = M10.ne, Eew.cond = Eew.cond, Eemw.cond = Eemw.cond,
        Eeu.cond = Eeu.cond, Eemu.cond = Eemu.cond, Eewmu.cond = Eewmu.cond, Eeumw.cond = Eeumw.cond
      ))
    }

    metric.ne.res <- metrics.ne(p = opt$par)

    ## A fit that could not report a standard error used to say nothing about
    ## it, however long it had taken to get there (A53).
    .sm <- if (optHessian == TRUE) {
      .se_missing_report(out["st_err", ], colnames(out), opt$hessian,
        paste0("ttsfm(model_name = \"", model_name, "\"): ")
      )
    } else {
      NULL
    }
    if (!is.null(.sm)) warning(.sm$message, call. = FALSE)

    results <- list(t(out), c(opt), End.Time, start_v, model_name, formula, out["par", ], out["st_err", ], out["t-val", ], metric.ne.res, call)
    class(results) <- "sfareg"
    names(results) <- c("out", "opt", "total_time", "start_v", "model_name", "formula", "coefficients", "std.errors", "t.values", "metrics", "call")
    results$inefdec <- isTRUE(inefdec)
    results$z_link <- z_link
    ## Appended, not rebuilt: re-listing eleven values against eleven names to
    ## add one field is how a misalignment gets introduced (see sfm.R).
    if (!is.null(.sm)) results$se_unresolved <- .sm
    ## Rows actually used; bread() scales by this.
    results$nobs <- length(as.numeric(Y))
    results$anchor_resid <- .sfa_anchor_resid(data_i_vars, Y)
    ## Optionally retain the objective for estfun()/vcov(type = "bhhh").
    ## `fn` is a function of the ESTIMATION-scale vector (log sigmas), so the
    ## Jacobian .tt_report() already built for the Hessian standard errors is
    ## stored beside it and reused verbatim by vcov(); there is no second copy
    ## of the transform to fall out of step.
    results$par_scale <- RP$jac
    ## Provenance for a heteroskedastic-noise fit, and the fitted vector
    ## itself. With `vhet` given there is no single sigma_v row in
    ## out[, "par"] for a downstream tool to read -- those rows are
    ## COEFFICIENTS -- so the per-observation scale is stored here rather than
    ## left to be reconstructed from the deltas, which is where a link
    ## convention gets misremembered.
    if (!is.null(vhet)) {
      results$vhet <- vhet
      results$sigma_v <- as.numeric(
        .tt_sigv(opt$par[n_x_vars + seq_len(n_zv_vars)],
                 clip = identical(model_name, "TTHN"))
      )
    }
    if (isTRUE(keep_objective)) results$objective <- fn
    return(.sfa_keep_data(results, data_supplied))
  } else if (model_name == "TTHN") {
    ## Normal - Half Normal - Half Normal two-tier stochastic frontier.
    ## `per_obs = TRUE` returns the per-observation log-likelihood
    ## contributions instead of the negative sum, for estfun.sfareg() and
    ## vcov(type = "bhhh"). p holds LOG sigmas; vcov() delta-corrects onto
    ## the reported scale with `par_scale`.
    fn <- function(p, per_obs = FALSE) {
      nr <- n_x_vars ## number of regressors in regression
      nzu <- n_z_vars ## number of determinants for u component
      nzw <- n_zp_vars ## number of determinants for w component

      ## Clip the linear predictors BEFORE exponentiating. The TTNE branch
      ## above already clips its exponentials at EXP_CLIP_UPPER; this branch
      ## did not, so an eta above 709 gave sigu = Inf and every quantity below
      ## it became NaN -- reaching the objective as a fabricated number rather
      ## than as a refusal.
      ec <- .SFA_CONSTANTS$EXP_CLIP_UPPER
      nzv <- n_zv_vars ## width of the sigma_v block; 1 unless `vhet` was given
      sigv <- .tt_sigv(p[nr + seq_len(nzv)], clip = TRUE)
      sigu <- .z_sigma(pmin((data_z_vars %*% p[nr + nzv + seq_len(nzu)]), ec))
      sigw <- .z_sigma(pmin((data_zp_vars %*% p[nr + nzv + nzu + seq_len(nzw)]), ec))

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

      rho1 <- pmin(pmax(lambda1 / sqrt(1 + lambda1^2), -.TT_RHO_MAX), .TT_RHO_MAX)
      rho2 <- pmin(pmax(-lambda2 / sqrt(1 + lambda2^2), -.TT_RHO_MAX), .TT_RHO_MAX)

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
      ## magnitude, and in parts of the parameter space it cancels completely:
      ## at sigma_v = 0.3, sigma_u = 1, sigma_w = 0.2 on a 400-observation draw,
      ## one observation's D comes back as exactly 0 while both CDFs are O(0.1).
      ##
      ## pmax(D, .Machine$double.xmin) does NOT repair that. It invents
      ## log(D) = -708.4 for the observation, and one such observation moved the
      ## summed objective by 715 log-units in a surface whose real curvature is
      ## a few units per 0.1 step in log sigma. That cliff is what L-BFGS-B
      ## reports as ABNORMAL_TERMINATION_IN_LNSRCH. It also treated a legitimate
      ## small D, a rounded zero and a negative rounding artefact identically.
      ##
      ## So: refuse the draw instead. The tolerance is the rounding error of the
      ## subtraction itself, which leaves genuinely tiny probabilities alone --
      ## a D of 6e-94 where both CDFs are also ~1e-94 has full significance and
      ## is kept.
      dtol <- 8 * .Machine$double.eps * pmax(abs(PP$p1), abs(PP$p2))
      if (any(!is.finite(D)) || any(D <= pmax(dtol, .Machine$double.xmin))) {
        ## Refuse the draw, but keep one entry per observation under per_obs.
        if (isTRUE(per_obs)) return(rep(-.TT_PENALTY / length(D), length(D)))
        return(.TT_PENALTY)
      }

      ll <- log(2 * sqrt(2) / sqrt(pi)) - log(s) - (e^2) / (2 * s^2) + log(D)

      ## Same minimizer-sign convention as the TTNE branch above: return the
      ## NEGATIVE summed log-likelihood (bobyqa/psoptim/optim all minimize fn).
      return(.tt_objective(ll, per_obs))
    }

    Start.Time <- start.time()

    prep <- list(n_x_vars, n_z_vars, n_zp_vars)
    names(prep) <- c("n_x_vars", "n_z_vars", "n_zp_vars")

    lower.BOB0 <- .generate_sfa_bounds(formula, prep)[-c(1:2)]
    lower.BOB <- append(lower.BOB0, rep(-Inf, n_zv_vars), after = n_x_vars)


    ## ---- Stage 1: bobyqa
    Opt.Bobyqa <- opt.bobyqa(
      fn = fn,
      start_v = start_v,
      lower.bobyqa = lower.BOB,
      maxit.bobyqa = maxit.bobyqa,
      bob.TF = TRUE,
      verbose = verbose
    )

    start_v <- Opt.Bobyqa$start_v
    start_feval <- Opt.Bobyqa$start_feval
    bob1 <- Opt.Bobyqa$bob1

    ## ---- Stage 2: psoptim
    differ <- 10
    .iv_s <- n_x_vars + seq_len(n_zv_vars)
    lower1_0 <- .generate_sfa_bounds(formula, prep, inf_sub = min(start_v[-.iv_s]) - differ)[-c(1:2)]
    lower1 <- append(lower1_0, start_v[.iv_s] - differ, after = n_x_vars)

    Opt.Psoptim <- opt.psoptim(
      fn = fn,
      start_v,
      lower.psoptim = lower1,
      upper.psoptim = c(start_v + differ),
      rand.psoptim = rand.psoptim,
      maxit.psoptim = maxit.psoptim,
      psopt.TF = PSopt,
      verbose = verbose
    )

    start_v <- Opt.Psoptim$start_v
    start_feval <- Opt.Psoptim$start_feval
    opt00 <- Opt.Psoptim$opt00

    ## ---- Stage 3: optim
    differ <- 1
    .iv_s <- n_x_vars + seq_len(n_zv_vars)
    lower1_0 <- .generate_sfa_bounds(formula, prep, inf_sub = min(start_v[-.iv_s]) - differ)[-c(1:2)]
    lower1 <- append(lower1_0, start_v[.iv_s] - differ, after = n_x_vars)

    Opt.Optim <- opt.optim(
      fn = fn,
      start_v = start_v,
      lower.optim = lower1,
      upper.optim = c(start_v + differ),
      maxit.optim = maxit.optim,
      opt.TF = optHessian,
      method = Method,
      optHessian = optHessian,
      verbose = verbose
    )

    start_v <- Opt.Optim$start_v
    start_feval <- Opt.Optim$start_feval
    opt <- Opt.Optim$opt

    End.Time <- end.time(Start.Time)

    if (optHessian == FALSE && PSopt == FALSE) {
      opt <- .as_optim(bob1)
    }

    if (optHessian == FALSE && PSopt == TRUE) {
      opt <- opt00
    }

    ## Stage comparison. Only when the full chain ran -- the two branches above
    ## deliberately return an earlier stage when the later ones were switched
    ## off, and that is a request, not an accident.
    if (optHessian == TRUE) {
      .bs <- .tt_best_stage(fn, list(bobyqa = bob1, psoptim = opt00, optim = opt),
                            model_name, verbose = verbose, optHessian = optHessian)
      if (!is.null(.bs) && !identical(.bs$which, "optim")) {
        warning(sprintf(
          "ttsfm() %s: the final optimizer stage did not attain the best objective: %s reached %.10g against optim()'s %s, so the %s result is returned instead. The TTHN log-likelihood has a nearly flat direction in sigma_v (see ?ttsfm), and a later stage can travel along it without improving.",
          model_name, .bs$which, .bs$values[[.bs$which]],
          if ("optim" %in% names(.bs$values) && is.finite(.bs$values[["optim"]]))
            sprintf("%.10g", .bs$values[["optim"]]) else "a non-finite value",
          .bs$which), call. = FALSE)
        opt <- .bs$opt
      }
    }

    ## See the identical guard in the TTNE branch above for the full
    ## explanation.
    if (optHessian == TRUE && !is.null(opt$convergence) && opt$convergence != 0) {
      warning(sprintf(
        "ttsfm() %s: the final optimizer stage returned a non-zero convergence code (optim() message: \"%s\"). L-BFGS-B reports this whenever its line search meets a discontinuity, usually having improved the objective, so the estimates below are reported rather than discarded. Check them, and consider a different formula, starting values or seed.",
        model_name, if (!is.null(opt$message)) opt$message else "unknown"
      ), call. = FALSE)
    }

    if (optHessian == FALSE & PSopt == FALSE) {
      opt <- .as_optim(bob1)
      st_err <- rep(NA, length(opt$par))
    }

    if (optHessian == FALSE & PSopt == TRUE) {
      opt <- opt00
      st_err <- rep(NA, length(opt$par))
    }

    if (optHessian == TRUE) {
      ## solve() on a singular Hessian errors outright, which threw away a fit
      ## that had already taken minutes; report it as missing instead (A53).
      st_err <- if (isTRUE(as.numeric(sum(colMeans(opt$hessian))) == 0)) {
        rep(NA, length(opt$par))
      } else {
        tryCatch(suppressWarnings(sqrt(diag(solve(opt$hessian)))),
          error = function(e) rep(NA_real_, length(opt$par))
        )
      }
    }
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
    metrics.hn <- function(p, e = NULL, y = Y, xx = data_i_vars, zu = data_z_vars, zw = data_zp_vars) {
      nr <- ncol(xx)
      nzu <- ncol(zu)
      nzw <- ncol(zw)

      if (is.null(e)) {
        ep.hat <- y - xx %*% p[1:nr]
      } else {
        ep.hat <- e
      }

      nzv <- n_zv_vars
      sig.v <- .tt_sigv(p[nr + seq_len(nzv)])
      ## Offset by the sigma_v block's WIDTH, as fn() and metrics.ne() are
      ## (gap A89): with `vhet` the block is nzv slots, and positions fixed
      ## at nr + 2 built sigma_u from a Zv. coefficient.
      sig.u <- .z_sigma((zu %*% p[nr + nzv + seq_len(nzu)]))
      sig.w <- .z_sigma((zw %*% p[nr + nzv + nzu + seq_len(nzw)]))

      theta1 <- sig.w / sig.v
      theta2 <- sig.u / sig.v
      s <- sqrt(sig.v^2 + sig.u^2 + sig.w^2)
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
      .b1 <- .biv2(ep.hat / omega1, 0, rho1)
      .b2 <- .biv2(ep.hat / omega2, 0, rho2)
      Di <- .b1 - .b2
      F1i <- 2 * .b1
      F2i <- 2 * .b2

      s1 <- sqrt(sig.v^2 + sig.w^2)
      s2 <- sqrt(sig.v^2 + sig.u^2)

      omega.w <- sig.w * s2 / s
      omega.u <- sig.u * s1 / s

      rho.uw <- -sig.w * sig.u / s1 / s2

      Eew.cond <- 2 * (F1i - F2i)^(-1) * exp(0.5 * omega.w^2 + (omega.w / omega1) * ep.hat) *
        (pnorm(-(ep.hat - sig.w^2) / omega2) - .biv2(-(ep.hat - sig.w^2) / omega2, -(omega.w + (ep.hat / omega1)), rho.uw))

      Eemw.cond <- 2 * (F1i - F2i)^(-1) * exp(0.5 * omega.w^2 - (omega.w / omega1) * ep.hat) *
        (pnorm(-(ep.hat + sig.w^2) / omega2) - .biv2(-(ep.hat + sig.w^2) / omega2, (omega.w - (ep.hat / omega1)), rho.uw))

      Eeu.cond <- 2 * (F1i - F2i)^(-1) * exp(0.5 * omega.u^2 - (omega.u / omega2) * ep.hat) *
        (pnorm((ep.hat + sig.u^2) / omega1) - .biv2((ep.hat + sig.u^2) / omega1, ((ep.hat / omega2) - omega.u), rho.uw))

      Eemu.cond <- 2 * (F1i - F2i)^(-1) * exp(0.5 * omega.u^2 + (omega.u / omega2) * ep.hat) *
        (pnorm((ep.hat - sig.u^2) / omega1) - .biv2((ep.hat - sig.u^2) / omega1, ((ep.hat / omega2) + omega.u), rho.uw))

      Eewmu.cond <- exp(((sig.w^2 + sig.u^2) / s^2) * (ep.hat + 0.5 * sig.v^2)) *
        (.biv2((ep.hat + sig.v^2) / omega1, 0, rho1) - .biv2((ep.hat + sig.v^2) / omega2, 0, rho2)) / Di

      Eeumw.cond <- exp(((sig.w^2 + sig.u^2) / s^2) * (0.5 * sig.v^2 - ep.hat)) *
        (.biv2((ep.hat - sig.v^2) / omega1, 0, rho1) - .biv2((ep.hat - sig.v^2) / omega2, 0, rho2)) / Di

      M1 <- 1 - Eemw.cond
      M2 <- Eeu.cond - 1
      M5 <- Eew.cond - 1
      M6 <- 1 - Eemu.cond
      M7 <- Eewmu.cond - 1
      M10 <- 1 - Eeumw.cond

      list(
        M1 = M1, M2 = M2, M5 = M5, M6 = M6, M7 = M7, M10 = M10, Eew.cond = Eew.cond, Eemw.cond = Eemw.cond,
        Eeu.cond = Eeu.cond, Eemu.cond = Eemu.cond, Eewmu.cond = Eewmu.cond, Eeumw.cond = Eeumw.cond
      )
    }

    metric.hn.res <- tryCatch(metrics.hn(p = opt$par), error = function(e) NULL)

    ## A fit that could not report a standard error used to say nothing about
    ## it, however long it had taken to get there (A53).
    .sm <- if (optHessian == TRUE) {
      .se_missing_report(out["st_err", ], colnames(out), opt$hessian,
        paste0("ttsfm(model_name = \"", model_name, "\"): ")
      )
    } else {
      NULL
    }
    if (!is.null(.sm)) warning(.sm$message, call. = FALSE)

    results <- list(t(out), c(opt), End.Time, start_v, model_name, formula, out["par", ], out["st_err", ], out["t-val", ], metric.hn.res, call)
    class(results) <- "sfareg"
    names(results) <- c("out", "opt", "total_time", "start_v", "model_name", "formula", "coefficients", "std.errors", "t.values", "metrics", "call")
    results$inefdec <- isTRUE(inefdec)
    results$z_link <- z_link
    ## Appended, not rebuilt: re-listing eleven values against eleven names to
    ## add one field is how a misalignment gets introduced (see sfm.R).
    if (!is.null(.sm)) results$se_unresolved <- .sm
    ## Rows actually used; bread() scales by this.
    results$nobs <- length(as.numeric(Y))
    results$anchor_resid <- .sfa_anchor_resid(data_i_vars, Y)
    ## Optionally retain the objective for estfun()/vcov(type = "bhhh").
    ## `fn` is a function of the ESTIMATION-scale vector (log sigmas), so the
    ## Jacobian .tt_report() already built for the Hessian standard errors is
    ## stored beside it and reused verbatim by vcov(); there is no second copy
    ## of the transform to fall out of step.
    results$par_scale <- RP$jac
    ## Provenance for a heteroskedastic-noise fit, and the fitted vector
    ## itself. With `vhet` given there is no single sigma_v row in
    ## out[, "par"] for a downstream tool to read -- those rows are
    ## COEFFICIENTS -- so the per-observation scale is stored here rather than
    ## left to be reconstructed from the deltas, which is where a link
    ## convention gets misremembered.
    if (!is.null(vhet)) {
      results$vhet <- vhet
      results$sigma_v <- as.numeric(
        .tt_sigv(opt$par[n_x_vars + seq_len(n_zv_vars)],
                 clip = identical(model_name, "TTHN"))
      )
    }
    if (isTRUE(keep_objective)) results$objective <- fn
    return(.sfa_keep_data(results, data_supplied))
  } else if (model_name == "TTNLS") {
    ## Two-tier stochastic frontier via nonlinear least squares.
    ## The `per_obs` formal is here only so all three of ttsfm()'s closures
    ## share one signature -- R CMD check flags local functions of the same
    ## name with different formals. TTNLS minimises a sum of squares, not a
    ## log-likelihood, so it has no per-observation log-likelihood
    ## contributions and refuses rather than inventing some; nothing calls it
    ## this way, because TTNLS never stores its objective.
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

      return(sum(ss))
    }

    Start.Time <- start.time()

    prep <- list(n_x_vars, n_z_vars, n_zp_vars)
    names(prep) <- c("n_x_vars", "n_z_vars", "n_zp_vars")

    lower.BOB0 <- .generate_sfa_bounds(formula, prep)[-c(1:2)]
    lower.BOB <- append(lower.BOB0, rep(-Inf, n_zv_vars), after = n_x_vars)

    ## ---- Stage 1: bobyqa
    Opt.Bobyqa <- opt.bobyqa(
      fn = fn,
      start_v = start_v,
      lower.bobyqa = lower.BOB,
      maxit.bobyqa = maxit.bobyqa,
      bob.TF = TRUE,
      verbose = verbose
    )

    start_v <- Opt.Bobyqa$start_v
    start_feval <- Opt.Bobyqa$start_feval
    bob1 <- Opt.Bobyqa$bob1

    ## ---- Stage 2: psoptim
    differ <- 10
    .iv_s <- n_x_vars + seq_len(n_zv_vars)
    lower1_0 <- .generate_sfa_bounds(formula, prep, inf_sub = min(start_v[-.iv_s]) - differ)[-c(1:2)]
    lower1 <- append(lower1_0, start_v[.iv_s] - differ, after = n_x_vars)

    Opt.Psoptim <- opt.psoptim(
      fn = fn,
      start_v,
      lower.psoptim = lower1,
      upper.psoptim = c(start_v + differ),
      rand.psoptim = rand.psoptim,
      maxit.psoptim = maxit.psoptim,
      psopt.TF = PSopt,
      verbose = verbose
    )

    start_v <- Opt.Psoptim$start_v
    start_feval <- Opt.Psoptim$start_feval
    opt00 <- Opt.Psoptim$opt00

    ## ---- Stage 3: optim
    differ <- 1
    .iv_s <- n_x_vars + seq_len(n_zv_vars)
    lower1_0 <- .generate_sfa_bounds(formula, prep, inf_sub = min(start_v[-.iv_s]) - differ)[-c(1:2)]
    lower1 <- append(lower1_0, start_v[.iv_s] - differ, after = n_x_vars)

    Opt.Optim <- opt.optim(
      fn = fn,
      start_v = start_v,
      lower.optim = lower1,
      upper.optim = c(start_v + differ),
      maxit.optim = maxit.optim,
      opt.TF = optHessian,
      method = Method,
      optHessian = optHessian,
      verbose = verbose
    )

    start_v <- Opt.Optim$start_v
    start_feval <- Opt.Optim$start_feval
    opt <- Opt.Optim$opt

    End.Time <- end.time(Start.Time)

    if (optHessian == FALSE && PSopt == FALSE) {
      opt <- .as_optim(bob1)
    }

    if (optHessian == FALSE && PSopt == TRUE) {
      opt <- opt00
    }

    ## See the identical guard in the TTNE branch above for the full
    ## explanation.
    if (optHessian == TRUE && !is.null(opt$convergence) && opt$convergence != 0) {
      warning(sprintf(
        "ttsfm() %s: the final optimizer stage returned a non-zero convergence code (optim() message: \"%s\"). L-BFGS-B reports this whenever its line search meets a discontinuity, usually having improved the objective, so the estimates below are reported rather than discarded. Check them, and consider a different formula, starting values or seed.",
        model_name, if (!is.null(opt$message)) opt$message else "unknown"
      ), call. = FALSE)
    }

    if (optHessian == FALSE & PSopt == FALSE) {
      opt <- .as_optim(bob1)
      st_err <- rep(NA, length(opt$par))
    }

    if (optHessian == FALSE & PSopt == TRUE) {
      opt <- opt00
      st_err <- rep(NA, length(opt$par))
    }

    ## The scale parameters are NOT IDENTIFIED by this objective, so they
    ## are reported as NA rather than as numbers.
    nls_unident <- (n_x_vars + 1):length(opt$par)

    if (optHessian == TRUE) {
      st_err <- rep(NA_real_, length(opt$par))
      if (!isTRUE(as.numeric(sum(colMeans(opt$hessian))) == 0)) {
        ## Standard errors for the frontier coefficients only. Two things
        ## used to be wrong here. The Hessian kept the unidentified sigma_u
        ## and sigma_w directions, along which the intercept trades off one
        ## for one, so the intercept's "standard error" depended only on n
        ## (40.8 at n = 300, 12.9 at n = 3000), whatever the data. And it
        ## was inverted as if it were an information matrix: the objective
        ## is a sum of squares, whose Hessian in beta is exactly 2 X'X, so
        ## Var(beta) = 2 s^2 H^-1 with s^2 = SS / (n - k). Without that
        ## factor the slopes' errors did not depend on the noise in the
        ## data at all. Where sigma_u and sigma_w carry determinants these
        ## are conditional on the fitted determinant coefficients.
        H_b <- opt$hessian[1:n_x_vars, 1:n_x_vars, drop = FALSE]
        df_res <- length(as.numeric(Y)) - n_x_vars
        s2 <- if (df_res > 0) as.numeric(opt$value) / df_res else NA_real_
        st_err[1:n_x_vars] <- tryCatch(suppressWarnings(sqrt(diag(2 * s2 * solve(H_b)))),
          error = function(e) rep(NA_real_, n_x_vars)
        )
      }
    }

    if (any(is.finite(opt$par[nls_unident]))) {
      warning("ttsfm(model_name = \"TTNLS\"): nonlinear least squares identifies the ",
        "frontier slopes and the composite (intercept + sigma_w - sigma_u) only. ",
        "sigma_v, sigma_u and sigma_w are not separately identified by the ",
        "sum-of-squares objective and are returned as NA; the reported intercept ",
        "absorbs sigma_w - sigma_u. Use model_name = \"TTNE\" or \"TTHN\" if the ",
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
    metrics.nls <- function(p, zu = data_z_vars, zw = data_zp_vars) {
      nr <- ncol(data_i_vars)
      nzu <- ncol(zu)
      nzw <- ncol(zw)
      sig.u <- .z_sigma(zu %*% p[(nr + 2):(nr + nzu + 1)])
      sig.w <- .z_sigma(zw %*% p[(nr + nzu + 2):(nr + nzu + nzw + 1)])

      list(
        M1  = 1 - exp(-sig.w),
        M2  = exp(sig.u) - 1,
        M5  = exp(sig.w) - 1,
        M6  = 1 - exp(-sig.u),
        M7  = exp(sig.w - sig.u) - 1,
        M10 = 1 - exp(sig.u - sig.w)
      )
    }

    metric.nls.res <- tryCatch(metrics.nls(p = opt$par), error = function(e) NULL)

    results <- list(t(out), c(opt), End.Time, start_v, model_name, formula, out["par", ], out["st_err", ], out["t-val", ], metric.nls.res, call)
    class(results) <- "sfareg"
    names(results) <- c("out", "opt", "total_time", "start_v", "model_name", "formula", "coefficients", "std.errors", "t.values", "metrics", "call")
    results$inefdec <- isTRUE(inefdec)
    results$z_link <- z_link
    results$nobs <- length(as.numeric(Y))
    results$anchor_resid <- .sfa_anchor_resid(data_i_vars, Y)
    return(.sfa_keep_data(results, data_supplied))
  } else {
    stop(paste0(
      "model_name '", model_name, "' is a recognized choice for ttsfm() but has no implementation branch. ",
      "Valid, implemented options are: 'TTNE', 'TTHN', 'TTNLS'."
    ), call. = FALSE)
  }
}
