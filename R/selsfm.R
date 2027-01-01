## Greene (2010), J Prod Anal 34:15-24.
selsfm <- function(selection,
                   frontier,
                   data,
                   model_name = c("greene", "kts"),
                   n_nodes = 64,
                   integration = c("simulate", "closed"),
                   udist = c("hnormal", "tnormal"),
                   Nsim = "auto",
                   sim_type = c("halton", "sobol", "torus", "uniform"),
                   antithetics = FALSE,
                   seed = NULL,
                   inefdec = TRUE,
                   maxit.bobyqa = 10000,
                   maxit.psoptim = 1000,
                   maxit.optim = 1000,
                   start_val = FALSE,
                   PSopt = FALSE,
                   optHessian = TRUE,
                   Method = "L-BFGS-B",
                   verbose = FALSE,
                   keep_objective = FALSE,
                   rand.psoptim = NULL) {
  .check_optim_method(Method)
  call <- match.call()
  sim_given <- c(
    Nsim = !missing(Nsim), sim_type = !missing(sim_type),
    antithetics = !missing(antithetics), seed = !missing(seed)
  )
  data_supplied <- if (!missing(data)) data
  model_name <- match.arg(model_name)
  integration <- match.arg(integration)
  udist <- match.arg(udist)
  ## Truncated-normal u (Lai 2015) has a closed form; the simulated path draws
  ## half-normals only.
  tn <- identical(udist, "tnormal")
  if (tn && (!identical(model_name, "greene") ||
    !identical(integration, "closed"))) {
    stop("selsfm(udist = \"tnormal\"): truncated-normal inefficiency is ",
      "available for model_name = \"greene\" with integration = \"closed\".",
      call. = FALSE
    )
  }
  sim_type <- match.arg(sim_type)
  start_time <- Sys.time()

  if (missing(selection) || !inherits(selection, "formula")) {
    stop("selsfm(): `selection` must be a two-sided formula, e.g. d ~ z1 + z2.",
      call. = FALSE
    )
  }
  if (missing(frontier) || !inherits(frontier, "formula")) {
    stop("selsfm(): `frontier` must be a two-sided formula, e.g. y ~ x1 + x2.",
      call. = FALSE
    )
  }
  .reject_offset(selection, "selsfm")
  .reject_offset(frontier, "selsfm")
  if (length(selection) != 3L || length(frontier) != 3L) {
    stop("selsfm(): both `selection` and `frontier` must have a left-hand ",
      "side.",
      call. = FALSE
    )
  }
  if (missing(data) || !is.data.frame(data)) {
    stop("selsfm(): `data` must be a data.frame.", call. = FALSE)
  }
  if (length(inefdec) != 1L || !is.logical(inefdec) || is.na(inefdec)) {
    stop("selsfm(): `inefdec` must be TRUE or FALSE.", call. = FALSE)
  }
  for (nm in c("maxit.bobyqa", "maxit.psoptim", "maxit.optim")) {
    v <- get(nm)
    if (length(v) != 1L || !is.numeric(v) || !is.finite(v) || v < 1) {
      stop("selsfm(): `", nm, "` must be a single positive number.",
        call. = FALSE
      )
    }
  }

  ## The pipe syntax parameterizes variance in the rest of the package; here the
  ## two equations are separate arguments, so a pipe is an error rather than
  ## something quietly ignored.
  for (nm in c("selection", "frontier")) {
    if (any(grepl("|", deparse(get(nm)), fixed = TRUE))) {
      stop("selsfm(): `", nm, "` must not contain a `|` segment. The ",
        "selection ",
        "and frontier equations are supplied as separate arguments.",
        call. = FALSE
      )
    }
  }

  ## Greene's branch builds its own starting values; a numeric start_val used
  ## to be accepted and silently ignored.
  if (identical(model_name, "greene") && is.numeric(start_val)) {
    stop("selsfm(model_name = \"greene\"): starting values cannot be ",
      "supplied; ",
      "`start_val` takes only TRUE or FALSE here (TRUE names $start_v). A ",
      "numeric `start_val` is used by model_name = \"kts\".",
      call. = FALSE
    )
  }

  ## Kumbhakar, Tsionas and Sipilainen (2009) is a different model, not a
  ## variant of Greene's, so it gets its own likelihood rather than a branch
  ## inside this one. See R/selsfm_kts.R.
  if (identical(integration, "closed")) {
    if (identical(model_name, "kts")) {
      stop("selsfm(): integration = \"closed\" is for model_name = ",
        "\"greene\"; ",
        "\"kts\" already integrates by quadrature.",
        call. = FALSE
      )
    }
    if (any(sim_given)) {
      stop("selsfm(integration = \"closed\"): the likelihood uses no draws, ",
        "so `",
        paste(names(sim_given)[sim_given], collapse = "`, `"), "` does ",
        "nothing here.",
        call. = FALSE
      )
    }
  }
  if (identical(model_name, "kts")) {
    return(.selsfm_kts_fit(
      selection, frontier, data, n_nodes, inefdec,
      maxit.bobyqa, maxit.psoptim, maxit.optim, start_val, PSopt, optHessian,
      Method, verbose, rand.psoptim, call, data_supplied
    ))
  }

  ## ---- selection equation, estimated on the FULL sample -------------------
  mf_s <- stats::model.frame(selection, data = data, na.action = stats::na.omit)
  d_raw <- stats::model.response(mf_s)
  Z <- stats::model.matrix(stats::terms(mf_s), mf_s)
  .stop_if_aliased(Z, "the selection equation", "selsfm()")

  d_num <- if (is.logical(d_raw)) {
    as.numeric(d_raw)
  } else if (is.factor(d_raw)) {
    if (nlevels(d_raw) != 2L) {
      stop("selsfm(): the selection response is a factor with ", nlevels(d_raw),
        " levels; it must be binary.",
        call. = FALSE
      )
    }
    as.numeric(d_raw) - 1
  } else {
    as.numeric(d_raw)
  }
  if (!all(d_num %in% c(0, 1))) {
    stop("selsfm(): the selection response must be binary (0/1, TRUE/FALSE, ",
      "or a two-level factor). Found values: ",
      paste(utils::head(sort(unique(d_num)), 5), collapse = ", "), ".",
      call. = FALSE
    )
  }
  if (sum(d_num) < 2L || sum(1 - d_num) < 1L) {
    stop("selsfm(): the selection indicator must contain both selected and ",
      "unselected observations; got ", sum(d_num), " selected of ",
      length(d_num), ".",
      call. = FALSE
    )
  }

  probit <- stats::glm.fit(
    x = Z, y = d_num,
    family = stats::binomial(link = "probit")
  )
  if (!isTRUE(probit$converged)) {
    warning("selsfm(): the first-stage probit did not converge; the selection ",
      "index it supplies to the frontier stage is unreliable.",
      call. = FALSE
    )
  }
  alpha_hat <- probit$coefficients
  a_full <- as.numeric(Z %*% alpha_hat)

  ## Frontier equation on the selected subsample only.
  keep_s <- .kept_rows(mf_s, nrow(data))
  sel_rows <- keep_s[d_num == 1]

  mf_f <- stats::model.frame(frontier,
    data = data[sel_rows, , drop = FALSE],
    na.action = stats::na.omit
  )
  y <- as.numeric(stats::model.response(mf_f))
  X <- stats::model.matrix(stats::terms(mf_f), mf_f)
  .stop_if_aliased(X, "the frontier", "selsfm()")

  ## Rows the frontier lost to missing x line up back to the selection index.
  f_rows <- sel_rows[.kept_rows(mf_f, length(sel_rows))]
  a_i <- a_full[match(f_rows, keep_s)]

  n_sel <- length(y)
  n_beta <- ncol(X)
  if (n_sel <= n_beta + 3L + tn) {
    stop("selsfm(): ", n_sel, " selected observations cannot identify ",
      n_beta + 3L + tn, " parameters.",
      call. = FALSE
    )
  }
  if (anyNA(a_i)) {
    stop("selsfm(): could not align the selection index with the frontier ",
      "rows. Check that `data` has unique row names.",
      call. = FALSE
    )
  }

  ## Production frontier subtracts inefficiency, cost frontier adds it, so
  ## v = (y - x'b) + S * sigma_u * |U|.
  S <- if (isTRUE(inefdec)) 1 else -1

  ## ---- simulation draws ---------------------------------------------------
  closed <- identical(integration, "closed")
  if (!closed) {
    .auto_nsim <- function(n) max(200L, as.integer(ceiling(3 * sqrt(n))))
    Nsim_floor <- .auto_nsim(n_sel)
    R <- if (identical(Nsim, "auto")) {
      Nsim_floor
    } else {
      if (length(Nsim) != 1L || !is.numeric(Nsim) || !is.finite(Nsim)) {
        stop("selsfm(): `Nsim` must be \"auto\" or a single number.",
          call. = FALSE
        )
      }
      max(as.integer(Nsim), 10L)
    }
    if (R < Nsim_floor) {
      warning("selsfm(): Nsim = ", R, " is below the ", Nsim_floor,
        " that this sample size calls for. Simulated ML is consistent only if ",
        "the draw count grows with n.",
        call. = FALSE
      )
    }

    abs_u <- abs(stats::qnorm(.sml_draws(
      n_units = n_sel, n_draws = R, dim = 1L, sim_type = sim_type,
      antithetics = antithetics, seed = seed
    )[[1L]]))
  } else {
    R <- NA_integer_
    sim_type <- NA_character_
  }

  ## ---- starting values: OLS plus Olson's moment estimators ----------------
  ols <- stats::lm.fit(x = X, y = y)
  e0 <- as.numeric(ols$residuals)
  m2 <- mean(e0^2)
  m3 <- mean(e0^3)
  ## Olson inverts the second and third central moments of the composed error.
  k3 <- sqrt(2 / pi) * (1 - 4 / pi)
  su0 <- if (S * m3 < 0) (S * m3 / k3)^(1 / 3) else 0.5 * stats::sd(e0)
  uy <- .unit_of(stats::sd(e0))
  .fl <- 1e-3 * min(uy, 1)
  su0 <- if (is.finite(su0)) max(su0, .fl) else max(0.5 * stats::sd(e0), .fl)
  sv0 <- sqrt(max(m2 - (1 - 2 / pi) * su0^2, .fl^2))
  b0 <- as.numeric(ols$coefficients)
  if (attr(stats::terms(mf_f), "intercept") == 1L) {
    b0[1L] <- b0[1L] + S * su0 * sqrt(2 / pi)
  }
  start_v <- c(su0, sv0, 0, if (tn) 0, b0)

  par_names <- c("sigma_u", "sigma_v", "rho", if (tn) "mu", colnames(X))
  if (isTRUE(start_val)) names(start_v) <- par_names

  ## ---- simulated log-likelihood -------------------------------------------
  ## Greene's (15). Everything is kept in logs: the summand underflows to zero
  ## in the tails long before the log-sum-exp does.
  cz <- .SFA_CONSTANTS
  ## `per_obs = TRUE` returns the vector of per-observation log-likelihood
  ## contributions.
  like_fn <- function(theta, per_obs = FALSE) {
    ## A refused draw has to keep its shape under per_obs: returning the
    ## scalar barrier would hand estfun() a length-1 "score" and silently
    ## collapse the matrix.
    .bail <- function() {
      if (isTRUE(per_obs)) rep(-cz$MAX_VALUE / n_sel, n_sel) else cz$MAX_VALUE
    }
    su <- abs(theta[1L])
    sv <- abs(theta[2L])
    rho <- theta[3L]
    mu <- if (tn) theta[4L] else NULL
    beta <- theta[(4L + tn):length(theta)]

    if (!all(is.finite(theta))) {
      return(.bail())
    }
    su <- max(su, cz$MIN_POSITIVE)
    sv <- max(sv, cz$MIN_POSITIVE)
    if (abs(rho) >= 1) {
      return(.bail())
    }

    r0 <- as.numeric(y - X %*% beta)
    if (closed) {
      ll_i <- .selsfm_greene_closed_ll(r0, a_i, su, sv, rho, S, mu)
      if (any(!is.finite(ll_i))) {
        return(.bail())
      }
      if (isTRUE(per_obs)) {
        return(ll_i)
      }
      return(-sum(ll_i))
    }
    ## v_ir, one column per draw.
    v <- r0 + S * su * abs_u
    root <- sqrt(1 - rho^2)

    log_dens <- -0.5 * (v / sv)^2 - log(sv) - cz$LOG_SQRT_2PI
    zarg <- (rho * (v / sv) + a_i) / root
    zarg <- pmin(pmax(zarg, cz$CLIP_Z1_LOWER), cz$CLIP_Z1_UPPER)
    log_phi <- stats::pnorm(zarg, log.p = TRUE)

    ll_i <- .log_row_sum_exp(log_dens + log_phi) - log(R)
    if (any(!is.finite(ll_i))) {
      return(.bail())
    }
    if (isTRUE(per_obs)) {
      return(ll_i)
    }
    ## The scaffold MINIMIZES; every likelihood in this package returns the
    ## negative summed log-likelihood.
    -sum(ll_i)
  }

  ## ---- three-stage minimizer ----------------------------------------------
  ## Bounds are built here rather than through .lower_start(), whose layout is
  ## keyed to model_name; rho is the only parameter with a natural box.
  b_span <- pmax(10 * abs(b0), 10)
  mu_box <- if (tn) max(10 * su0, 10)
  lower1 <- c(1e-6, 1e-6, -0.995, if (tn) -mu_box, b0 - b_span)
  upper1 <- c(
    max(10 * su0, 10), max(10 * sv0, 10), 0.995, mu_box, b0 + b_span
  )

  like_fn <- .with_units(
    like_fn, c(uy, uy, 1, if (tn) uy, .unit_beta(X, uy))
  )
  stages <- .sfa_box_optimize(like_fn, start_v, lower1, upper1,
    maxit.bobyqa = maxit.bobyqa, rand.psoptim = rand.psoptim,
    maxit.psoptim = maxit.psoptim, PSopt = PSopt, maxit.optim = maxit.optim,
    optHessian = optHessian, Method = Method, verbose = verbose
  )
  opt <- stages$opt
  start_v <- stages$start_v
  end_time <- .end_time(start_time)
  st_err <- .hessian_se(opt, optHessian)

  ## Both scales enter through abs(), so their sign is not identified.
  opt$par[1:2] <- abs(opt$par[1:2])

  out <- matrix(NA_real_, 3L, length(opt$par))
  rownames(out) <- c("par", "st_err", "t-val")
  colnames(out) <- par_names
  out[1, ] <- opt$par
  out[2, ] <- st_err
  out[3, ] <- opt$par / st_err

  ## suppressWarnings() above discards R's own "NaNs produced", which was the
  ## only signal that a standard error had gone missing (A65). The report is
  ## conditional on alpha_hat, exactly as the stored Hessian is.
  .sm <- if (optHessian == TRUE) {
    .se_missing_report(
      out["st_err", ], colnames(out), opt$hessian,
      paste0("selsfm(model_name = \"", model_name, "\"): ")
    )
  } else {
    NULL
  }
  if (!is.null(.sm)) warning(.sm$message, call. = FALSE)

  ## Observation-specific inefficiency by quadrature (A105).
  su <- abs(opt$par[1L])
  sv <- abs(opt$par[2L])
  rho <- opt$par[3L]
  mu <- if (tn) opt$par[4L] else 0
  beta <- opt$par[(4L + tn):length(opt$par)]
  r0 <- as.numeric(y - X %*% beta)
  .post <- .selsfm_greene_posterior(r0, a_i, su, sv, rho, S, mu = mu)
  jlms <- .post$u
  eff <- exp(-jlms)
  results <- list(
    t(out), c(opt), end_time, start_v, "SEL", frontier, selection, jlms, eff,
    alpha_hat, probit, R, sim_type, n_sel, length(d_num), S, n_sel,
    out["par", ], out["st_err", ], out["t-val", ], call
  )
  class(results) <- "sfareg"
  names(results) <- c(
    "out", "opt", "total_time", "start_v", "model_name", "formula",
    "selection_formula", "jlms", "efficiency", "alpha", "probit", "Nsim",
    "sim_type", "n_selected", "n_total", "S", "nobs",
    "coefficients", "std.errors", "t.values", "call"
  )
  results$inefdec <- isTRUE(inefdec)
  if (closed) results$integration <- "closed"
  if (tn) results$udist <- "tnormal"
  ## E[exp(-u) | e] under the same posterior as jlms, for
  ## efficiency(type = "bc"); `efficiency` is exp(-jlms) (A102).
  results$exp_u_hat <- .post$bc
  ## Appended, not rebuilt: re-listing a long value vector against a long name
  ## vector to add one field is how a misalignment gets introduced.
  if (!is.null(.sm)) results$se_unresolved <- .sm
  ## Optionally retain the objective for estfun()/vcov(type = "bhhh").
  results$used_rows <- f_rows
  if (isTRUE(keep_objective)) results$objective <- like_fn
  ## `nobs` is the SELECTED count, not the rows supplied.
  .sfa_keep_data(results, data_supplied)
}


## Posterior of u_i in Greene's (2010) selection frontier (A105).
.selsfm_greene_posterior <- function(r0, a_i, su, sv, rho, S, n_nodes = 16L,
                                     mu = 0) {
  n <- length(r0)
  s2 <- su^2 + sv^2
  ss <- su * sv / sqrt(s2)
  root <- sqrt(1 - rho^2)
  k <- rho * S / (sv * root) # the derivative of x in u
  xf <- function(u) (rho * (r0 + S * u) / sv + a_i) / root
  lk <- function(u) {
    -(u - mu)^2 / (2 * su^2) - (r0 + S * u)^2 / (2 * sv^2) +
      stats::pnorm(xf(u), log.p = TRUE)
  }
  ## mode
  u <- pmax(
    if (mu == 0) -S * r0 * su^2 / s2 else (mu * sv^2 - S * r0 * su^2) / s2, 0
  )
  gu <- lk(u)
  for (it in 1:100) {
    x <- xf(u)
    M <- exp(stats::dnorm(x, log = TRUE) - stats::pnorm(x, log.p = TRUE))
    g1 <- -(u - mu) / su^2 - S * (r0 + S * u) / sv^2 + k * M
    g2 <- -1 / ss^2 - k^2 * .mills_curv(M, x)
    step <- -g1 / g2
    for (h in 1:60) {
      un <- pmax(u + step, 0)
      gn <- lk(un)
      bad <- !(gn >= gu - 1e-13 * abs(gu))
      if (!any(bad)) break
      step[bad] <- step[bad] / 2
    }
    done <- max(abs(un - u)) < 1e-13 * max(1, max(abs(u)))
    u <- un
    gu <- gn
    if (done) break
  }
  ## Local scale at the mode.
  x <- xf(u)
  M <- exp(stats::dnorm(x, log = TRUE) - stats::pnorm(x, log.p = TRUE))
  g1 <- -(u - mu) / su^2 - S * (r0 + S * u) / sv^2 + k * M
  g2 <- -1 / ss^2 - k^2 * .mills_curv(M, x)
  sl <- 1 / sqrt(-g2)
  sl <- ifelse(u <= 0 & g1 < 0, pmin(sl, 1 / abs(g1)), sl)
  lo <- pmax(u - 9 * ss, 0)
  hi <- u + 9 * ss
  ust <- if (rho != 0) S * (-a_i * sv / rho - r0) else rep(NA_real_, n)
  ust <- ifelse(is.finite(ust), pmin(pmax(ust, lo), hi), u)
  off <- sl %o% 2^(0:14)
  brk <- cbind(lo, pmax(u - off, lo), u, ust, pmin(u + off, hi), hi)
  brk <- t(apply(brk, 1L, sort))
  gl <- .gauss_legendre_01(as.integer(n_nodes))
  U <- NULL
  LW <- NULL
  for (j in seq_len(ncol(brk) - 1L)) {
    A <- brk[, j]
    L <- brk[, j + 1L] - A
    U <- cbind(U, A + outer(L, gl$nodes))
    LW <- cbind(LW, log(L) %o% rep(1, n_nodes) +
      matrix(log(gl$weights), n, n_nodes, byrow = TRUE))
  }
  lw <- matrix(lk(as.numeric(U)), n) + LW # lk recycles r0/a_i by row
  lw[!is.finite(lw)] <- -Inf
  w <- exp(lw - apply(lw, 1L, max))
  w <- w / rowSums(w)
  list(u = rowSums(w * U), bc = rowSums(w * exp(-U)))
}


## Greene's (2010) per-observation log-likelihood in closed skew-normal form;
## with `tmu`, Lai's (2015) truncated-normal u of pre-truncation mean tmu.
.selsfm_greene_closed_ll <- function(r0, a_i, su, sv, rho, S, tmu = NULL) {
  sig <- sqrt(su^2 + sv^2)
  ss <- su * sv / sig
  root <- sqrt(1 - rho^2)
  mu <- if (is.null(tmu)) {
    -S * r0 * su^2 / sig^2
  } else {
    (tmu * sv^2 - S * r0 * su^2) / sig^2
  }
  c1 <- rho * S / (sv * root)
  c0 <- (rho * r0 / sv + a_i) / root
  q <- sqrt(1 + (c1 * ss)^2)
  lead <- if (is.null(tmu)) {
    log(2) - log(sig) + stats::dnorm(r0 / sig, log = TRUE)
  } else {
    -stats::pnorm(tmu / su, log.p = TRUE) - log(sig) +
      stats::dnorm((r0 + S * tmu) / sig, log = TRUE)
  }
  lead + .log_pbvn(mu / ss, (c0 + c1 * mu) / q, c1 * ss / q)
}

## log P(X <= h, Y <= k) for a standard bivariate normal with scalar correlation
## r.
.log_pbvn <- function(h, k, r) {
  p <- .genz_bvnu(-h, -k, r)
  out <- suppressWarnings(log(p))
  tail <- !is.finite(out) | p < 1e-10
  if (any(tail)) out[tail] <- .log_pbvn_quad(h[tail], k[tail], r)
  out
}

## Genz (2004) BVNU: P(X > dh, Y > dk; r), vectorised in dh and dk.
.genz_bvnu <- function(dh, dk, r) {
  if (abs(r) < 0.3) {
    w <- c(0.1713244923791705, 0.3607615730481384, 0.4679139345726904)
    x <- c(-0.9324695142031522, -0.6612093864662647, -0.2386191860831970)
  } else if (abs(r) < 0.75) {
    w <- c(
      .04717533638651177, .1069393259953183, .1600783285433464,
      .2031674267230659, .2334925365383547, .2491470458134029
    )
    x <- c(
      -.9815606342467191, -.9041172563704750, -.7699026741943050,
      -.5873179542866171, -.3678314989981802, -.1252334085114692
    )
  } else {
    w <- c(
      .01761400713915212, .04060142980038694, .06267204833410906,
      .08327674157670475, .1019301198172404, .1181945319615184,
      .1316886384491766,
      .1420961093183821, .1491729864726037, .1527533871307259
    )
    x <- c(
      -.9931285991850949, -.9639719272779138, -.9122344282513259,
      -.8391169718222188, -.7463319064601508, -.6360536807265150,
      -.5108670019508271, -.3737060887154196, -.2277858511416451,
      -.07652652113349733
    )
  }
  h <- dh
  k <- dk
  hk <- h * k
  bvn <- 0
  if (abs(r) < 0.925) {
    hs <- (h * h + k * k) / 2
    asr <- asin(r)
    for (i in seq_along(x)) {
      for (is in c(-1, 1)) {
        sn <- sin(asr * (is * x[i] + 1) / 2)
        bvn <- bvn + w[i] * exp((sn * hk - hs) / (1 - sn * sn))
      }
    }
    return(bvn * asr / (4 * pi) + stats::pnorm(-h) * stats::pnorm(-k))
  }
  if (r < 0) {
    k <- -k
    hk <- -hk
  }
  as <- (1 - r) * (1 + r)
  a <- sqrt(as)
  bs <- (h - k)^2
  c <- (4 - hk) / 8
  d <- (12 - hk) / 16
  asr <- -(bs / as + hk) / 2
  bvn <- ifelse(asr > -100,
    a * exp(asr) * (1 - c * (bs - as) * (1 - d * bs / 5) / 3 + c * d * as * as /
      5), 0
  )
  b <- sqrt(bs)
  bvn <- bvn - ifelse(-hk < 100,
    exp(-hk / 2) * sqrt(2 * pi) * stats::pnorm(-b / a) * b *
      (1 - c * bs * (1 - d * bs / 5) / 3), 0
  )
  a <- a / 2
  for (i in seq_along(x)) {
    for (is in c(-1, 1)) {
      xs <- (a * (is * x[i] + 1))^2
      rs <- sqrt(1 - xs)
      asr <- -(bs / xs + hk) / 2
      bvn <- bvn + ifelse(asr > -100, a * w[i] * exp(asr) *
        (exp(-hk * (1 - rs) / (2 * (1 + rs))) / rs - (1 + c * xs * (1 + d *
          xs))), 0)
    }
  }
  bvn <- -bvn / (2 * pi)
  if (r > 0) {
    return(bvn + stats::pnorm(-pmax(h, k)))
  }
  pmax(-bvn + ifelse(k > h, stats::pnorm(k) - stats::pnorm(h), 0), 0)
}

## Tail fallback in logs: integrate over the variable with the smaller bound.
.log_pbvn_quad <- function(h, k, r, n = 16L) {
  m <- pmin(h, k)
  M <- pmax(h, k)
  s <- sqrt(1 - r * r)
  gl <- .gauss_legendre_01(n)
  br <- c(0, 2^(-10:4))
  lw <- NULL
  for (j in seq_len(length(br) - 1L)) {
    L <- br[j + 1L] - br[j]
    X <- outer(m, br[j] + L * gl$nodes, "-")
    lw <- cbind(lw, stats::dnorm(X, log = TRUE) + stats::pnorm((M - r * X) / s,
      log.p = TRUE
    ) +
      matrix(log(L * gl$weights), length(m), n, byrow = TRUE))
  }
  mx <- apply(lw, 1L, max)
  mx + log(rowSums(exp(lw - mx)))
}
