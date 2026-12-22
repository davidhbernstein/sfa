## Amsler, Prokhorov and Schmidt (2016) JoE 190:280-288, and (2017) JoE
## 199:131-140.
ivsfm <- function(formula,
                  endogenous,
                  instruments,
                  data,
                  model_name = c("IVLIML", "IVCF", "C2SLS"),
                  uhet = NULL,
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
  data_supplied <- if (!missing(data)) data
  model_name <- .match_model_name(model_name, eval(formals()$model_name))
  ## C2SLS is 2SLS with a corrected intercept, not maximum likelihood, so it
  ## has no score. Say so rather than returning a fit whose score-based tools
  ## are silently unavailable.
  if (isTRUE(keep_objective) && identical(model_name, "C2SLS")) {
    warning("keep_objective = TRUE has no effect for model_name = \"C2SLS\": ",
      "it is two-stage least squares with a corrected intercept, not maximum ",
      "likelihood, so it has no log-likelihood to retain and no score. Use ",
      "\"IVLIML\" or \"IVCF\" for score-based tools (influence_sfa(), ",
      "vcov(type = \"bhhh\"), the sandwich methods, TIC(), vuong()).",
      call. = FALSE
    )
  }
  ## C2SLS is 2SLS plus a homoskedastic moment correction: nothing in it can
  ## carry sigma_u,i = sigma_u exp(q_i'delta). It used to accept `uhet` and
  ## return the homoskedastic fit unchanged, with no delta_ rows.
  if (!is.null(uhet) && identical(model_name, "C2SLS")) {
    stop("ivsfm(): `uhet` is not supported for model_name = \"C2SLS\", which ",
      "corrects 2SLS with homoskedastic moments and has no delta to estimate. ",
      "Use \"IVLIML\" or \"IVCF\" for the APS (2017) model with ",
      "environmental variables.",
      call. = FALSE
    )
  }
  ## Starting values are built from 2SLS; a numeric start_val used to be
  ## accepted and silently ignored.
  if (is.numeric(start_val)) {
    stop("ivsfm(): starting values cannot be supplied; `start_val` takes only ",
      "TRUE or FALSE (TRUE names $start_v).",
      call. = FALSE
    )
  }
  start_time <- Sys.time()

  for (nm in c("formula", "endogenous", "instruments")) {
    if (eval(call("missing", as.name(nm))) || !inherits(get(nm), "formula")) {
      stop("ivsfm(): `", nm, "` must be a formula.", call. = FALSE)
    }
  }
  .reject_offset(formula, "ivsfm")
  if (length(formula) != 3L) {
    stop("ivsfm(): `formula` must have a left-hand side, e.g. y ~ x1 + x2.",
      call. = FALSE
    )
  }
  if (missing(data) || !is.data.frame(data)) {
    stop("ivsfm(): `data` must be a data.frame.", call. = FALSE)
  }
  if (length(inefdec) != 1L || !is.logical(inefdec) || is.na(inefdec)) {
    stop("ivsfm(): `inefdec` must be TRUE or FALSE.", call. = FALSE)
  }
  ## Every other entry point reads `|` as a variance segment. Here the equations
  ## are separate arguments, so a pipe is an error rather than a silent
  ## reinterpretation of the user's formula.
  for (nm in c("formula", "endogenous", "instruments")) {
    if (any(grepl("|", deparse(get(nm)), fixed = TRUE))) {
      stop("ivsfm(): `", nm, "` must not contain a `|` segment. The frontier, ",
        paste0(
          "the endogenous regressors and the instruments are separate ",
          "arguments; "
        ),
        "environmental variables go in `uhet`.",
        call. = FALSE
      )
    }
  }

  S <- if (isTRUE(inefdec)) 1 else -1
  cz <- .SFA_CONSTANTS

  ## ---- design matrices ----------------------------------------------------
  ## Rows complete in every equation.
  data <- as.data.frame(data)
  for (f in Filter(Negate(is.null), list(endogenous, instruments, uhet))) {
    miss <- setdiff(all.vars(f), names(data))
    if (length(miss)) {
      stop("ivsfm(): variable(s) not found in `data`: ",
        paste(miss, collapse = ", "), ".",
        call. = FALSE
      )
    }
  }
  .ok <- Reduce(`&`, lapply(
    Filter(Negate(is.null), list(formula, endogenous, instruments, uhet)),
    function(f) {
      stats::complete.cases(
        stats::model.frame(f, data = data, na.action = stats::na.pass)
      )
    }
  ))
  used_rows <- which(.ok)
  dsub <- data[used_rows, , drop = FALSE]
  mf <- stats::model.frame(formula, data = dsub, na.action = stats::na.omit)
  y <- as.numeric(stats::model.response(mf))
  X <- stats::model.matrix(stats::terms(mf), mf)

  endog_v <- all.vars(endogenous)
  inst_v <- all.vars(instruments)
  q_v <- if (is.null(uhet)) character(0) else all.vars(uhet)

  ## Q: environmental variables, giving sigma_u,i = sigma_u * exp(q_i'delta).
  ## Without them this is the 2016 model; with them, the 2017 one.
  Q <- if (length(q_v)) {
    .rhs_design(uhet, dsub)
  } else {
    NULL
  }

  ## P: the endogenous block. Both papers put the endogenous regressors of the
  ## frontier AND of the variance function into one vector p = (x2, q2), which
  ## is exactly why one likelihood serves both. It is built from the
  ## `endogenous` formula's own design, so a transformed regressor such as
  ## log(x2) is matched to the frontier column of the same name.
  P <- .rhs_design(endogenous, dsub)
  m <- ncol(P)
  if (m == 0L) {
    stop("ivsfm(): `endogenous` names no regressor.", call. = FALSE)
  }
  bad <- setdiff(colnames(P), c(colnames(X), colnames(Q)))
  if (length(bad)) {
    stop("ivsfm(): endogenous regressor(s) ", paste(bad, collapse = ", "),
      paste0(
        " appear in neither the frontier nor `uhet`. An endogenous ",
        "regressor must "
      ),
      "be a regressor somewhere in the model, written in `endogenous` exactly ",
      "as it is in the frontier or `uhet`, e.g. ~log(x2) for a frontier term ",
      "log(x2).",
      call. = FALSE
    )
  }
  if (any(inst_v %in% endog_v)) {
    stop("ivsfm(): ", paste(intersect(inst_v, endog_v), collapse = ", "),
      " listed as both endogenous and an instrument.",
      call. = FALSE
    )
  }
  ## A frontier term built from an endogenous variable, such as I(x2^2) or
  ## x1:x2 beside endogenous = ~x2, is endogenous too. Left out of
  ## `endogenous` it would be used as its own instrument.
  tl <- attr(stats::terms(mf), "term.labels")
  tv <- lapply(tl, function(l) {
    tryCatch(all.vars(str2lang(l)), error = function(e) character(0))
  })
  x_term <- attr(X, "assign")
  hid <- vapply(seq_along(x_term), function(j) {
    x_term[j] > 0L && any(tv[[x_term[j]]] %in% endog_v)
  }, logical(1))
  hid <- colnames(X)[hid & !(colnames(X) %in% colnames(P))]
  if (length(hid)) {
    stop("ivsfm(): frontier term(s) ", paste(hid, collapse = ", "),
      " use the endogenous variable(s) ",
      paste(intersect(endog_v, unlist(tv[x_term[match(hid, colnames(X))]])),
        collapse = ", "
      ),
      " but are not listed in `endogenous`, so they would be treated as ",
      "exogenous and used as their own instruments. List them in `endogenous` ",
      paste0(
        "too (with enough excluded instruments), or remove them from ",
        "the frontier."
      ),
      call. = FALSE
    )
  }

  ## The same for a `uhet` term: I(q2^2) beside endogenous = ~q2 would
  ## otherwise enter the reduced form below as an instrument.
  if (!is.null(Q)) {
    tq <- stats::terms(uhet, data = dsub)
    attr(tq, "intercept") <- 1L # as .rhs_design() builds Q
    tlq <- attr(tq, "term.labels")
    tvq <- lapply(tlq, function(l) {
      tryCatch(all.vars(str2lang(l)), error = function(e) character(0))
    })
    q_term <- attr(
      stats::model.matrix(stats::delete.response(tq), dsub),
      "assign"
    )
    q_term <- q_term[q_term > 0L]
    hidq <- vapply(seq_along(q_term), function(j) {
      any(tvq[[q_term[j]]] %in% endog_v)
    }, logical(1))
    hidq <- colnames(Q)[hidq & !(colnames(Q) %in% colnames(P))]
    if (length(hidq)) {
      stop("ivsfm(): `uhet` term(s) ", paste(hidq, collapse = ", "),
        " use an endogenous variable but are not listed in `endogenous`, so ",
        paste0(
          "they would be treated as exogenous and used as their own ",
          "instruments. "
        ),
        "List them in `endogenous` too (with enough excluded instruments).",
        call. = FALSE
      )
    }
  }

  n_q <- if (is.null(Q)) 0L else ncol(Q)

  ## Z: instruments = the INCLUDED exogenous regressors plus the EXCLUDED ones.
  X_exog <- X[, setdiff(colnames(X), colnames(P)), drop = FALSE]
  ## The exogenous environmental variables are included exogenous regressors
  ## of the system too (APS 2017), so they belong in the reduced form. Left
  ## out, xi absorbs their effect on p, mu_c = E[v | xi] is misstated, and
  ## delta, sigma_u and rho are biased.
  Q_exog <- if (is.null(Q)) {
    NULL
  } else {
    Q[, setdiff(colnames(Q), colnames(P)),
      drop = FALSE
    ]
  }
  ## Before R 4.4, reformulate(character(0)) is an error of its own, which
  ## pre-empted the order-condition message below for `instruments = ~1`.
  W <- if (length(inst_v)) {
    .rhs_design(instruments, dsub)
  } else {
    matrix(0, nrow(dsub), 0L)
  }
  Z <- cbind(X_exog, Q_exog, W)
  Z <- Z[, !duplicated(t(Z)), drop = FALSE]
  L <- ncol(Z)
  n <- length(y)

  if (ncol(W) < m) {
    stop("ivsfm(): ", ncol(W), " excluded instrument(s) for ", m,
      " endogenous variable(s). The order condition needs at least as many ",
      "excluded instruments as endogenous variables.",
      call. = FALSE
    )
  }
  if (n <= ncol(X) + L * m + m + 2L) {
    stop("ivsfm(): ", n, " observations cannot identify this specification.",
      call. = FALSE
    )
  }

  ## ---- reduced form, and 2SLS --------------------------------------------
  ## .safe_inverse() returns a list; $value is the inverse.
  ZtZi <- .safe_inverse(crossprod(Z))$value
  Pi_ols <- ZtZi %*% crossprod(Z, P) # L x m
  Xi_ols <- P - Z %*% Pi_ols # reduced-form residuals
  Sxx_ols <- crossprod(Xi_ols) / n

  Xhat <- Z %*% (ZtZi %*% crossprod(Z, X))
  b_2sls <- as.numeric(.safe_inverse(crossprod(
    Xhat,
    X
  ))$value %*% crossprod(Xhat, y))

  ## APS (2016) Eq (11): the residual uses the ACTUAL endogenous regressors,
  ## not their fitted values. Using x-hat here is the classic mistake and
  ## produces the wrong second and third moments.
  e_2sls <- as.numeric(y - X %*% b_2sls)

  ## Olson's moment estimators. k3 is negative (1 - 4/pi = -0.273), so the
  ## wrong-skew case is S * m3 >= 0.
  m2 <- mean(e_2sls^2)
  m3 <- mean(e_2sls^3)
  k3 <- sqrt(2 / pi) * (1 - 4 / pi)
  wrong_skew <- !(S * m3 < 0)
  su0 <- if (!wrong_skew) (S * m3 / k3)^(1 / 3) else 0.5 * stats::sd(e_2sls)
  uy <- .unit_of(stats::sd(e_2sls))
  .fl <- 1e-3 * min(uy, 1)
  su0 <- if (is.finite(su0)) {
    max(su0, .fl)
  } else {
    max(
      0.5 * stats::sd(e_2sls),
      .fl
    )
  }
  sv0 <- sqrt(max(m2 - (1 - 2 / pi) * su0^2, .fl^2))

  has_int <- attr(stats::terms(mf), "intercept") == 1L

  ## ---- C2SLS: 2SLS, then correct the intercept ---------------------------
  if (model_name == "C2SLS") {
    if (wrong_skew) {
      warning("ivsfm(): the 2SLS residuals are skewed the wrong way for a ",
        model_name, " fit, so the moment estimator of sigma_u has no real ",
        "solution and a fallback was used. Treat sigma_u and the corrected ",
        "intercept as uninformative.",
        call. = FALSE
      )
    }
    par <- b_2sls
    if (has_int) par[1L] <- par[1L] + S * su0 * sqrt(2 / pi)
    par <- c(su0, sv0, par)
    nm_par <- c("sigma_u", "sigma_v", colnames(X))

    out <- matrix(NA_real_, 3L, length(par))
    rownames(out) <- c("par", "st_err", "t-val")
    colnames(out) <- nm_par
    out[1, ] <- par

    eps <- S * (y - X %*% par[-(1:2)])
    ssq <- su0^2 + sv0^2
    mus <- -as.numeric(eps) * su0^2 / ssq
    sst <- sqrt(su0^2 * sv0^2 / ssq)
    zz <- mus / sst
    jlms <- .jlms_u(mus, sst)

    results <- list(
      t(out), NULL, .end_time(start_time), par, model_name, formula, endogenous,
      instruments, jlms, exp(-jlms), Pi_ols, Sxx_ols, b_2sls, wrong_skew, S, n,
      out["par", ], out["st_err", ], out["t-val", ], call
    )
    class(results) <- "sfareg"
    names(results) <- c(
      "out", "opt", "total_time", "start_v", "model_name", "formula",
      "endogenous", "instruments", "jlms", "efficiency", "Pi", "Sigma_xi",
      "b_2sls", "wrong_skew", "S", "nobs",
      "coefficients", "std.errors", "t.values", "call"
    )
    results$inefdec <- isTRUE(inefdec)
    ## Rows of `data` the fit used, for fitted() / residuals() / predict().
    results$used_rows <- used_rows
    ## E[exp(-u) | e], which efficiency(type = "bc") reads before the
    ## exp(-jlms) `efficiency` slot (A102).
    results$exp_u_hat <- .te_battese_coelli(mus, sst)
    return(.sfa_keep_data(results, data_supplied))
  }

  ## LIML / control-function likelihood; see code_history for the parameter
  ## layout.
  k <- ncol(X)
  i_b <- 1:k
  i_su <- k + 1L
  i_sv <- k + 2L
  i_d <- if (n_q) (k + 3L):(k + 2L + n_q) else integer(0)
  i_t <- (k + 3L + n_q):(k + 2L + n_q + m)
  n_base <- k + 2L + n_q + m
  full <- identical(model_name, "IVLIML")
  i_pi <- if (full) (n_base + 1L):(n_base + L * m) else integer(0)
  i_ch <- if (full) {
    (n_base + L * m + 1L):(n_base + L * m + m * (m + 1L) /
      2L)
  } else {
    integer(0)
  }

  # units of the endogenous regressors
  up <- .unit_of(sqrt(diag(as.matrix(Sxx_ols))))
  .chol_from <- function(v) {
    A <- matrix(0, m, m)
    A[lower.tri(A, diag = TRUE)] <- v
    diag(A) <- exp(pmin(diag(A), 12 + log(max(up, 1))))
    A
  }
  Lc_ols <- t(chol(Sxx_ols + diag(1e-8 * pmin(up, 1)^2, m)))
  ch0 <- Lc_ols
  diag(ch0) <- log(pmax(diag(ch0), 1e-6 * pmin(up, 1)))
  ch0 <- ch0[lower.tri(ch0, diag = TRUE)]

  ## `per_obs = TRUE` returns per-observation log-likelihoods (estfun, BHHH).
  like_core <- function(th, use_full, per_obs = FALSE) {
    ## A refused draw keeps one entry per observation under per_obs; the
    ## scalar barrier would collapse estfun()'s score matrix.
    .bail <- function() {
      if (isTRUE(per_obs)) rep(-cz$MAX_VALUE / n, n) else cz$MAX_VALUE
    }
    if (!all(is.finite(th))) {
      return(.bail())
    }
    beta <- th[i_b]
    su <- exp(pmin(th[i_su], 12 + log(uy)))
    sv <- exp(pmin(th[i_sv], 12 + log(uy)))
    tt <- th[i_t]
    r <- tt / sqrt(1 + sum(tt^2))

    Pim <- if (use_full) matrix(th[i_pi], L, m) else Pi_ols
    Lc <- if (use_full) .chol_from(th[i_ch]) else Lc_ols
    Xi <- P - Z %*% Pim

    ## L^{-1} xi, by triangular solve rather than an explicit inverse.
    Zi <- tryCatch(forwardsolve(Lc, t(Xi)), error = function(e) NULL)
    if (is.null(Zi)) {
      return(.bail())
    }
    Zi <- t(Zi) # n x m

    ## mu_c,i = Sigma_v,xi Sigma_xixi^{-1} xi_i  =  sigma_v * r' L^{-1} xi_i
    mu_c <- sv * as.numeric(Zi %*% r)
    sc <- sv * sqrt(max(1 - sum(r^2), cz$MIN_POSITIVE))

    su_i <- if (n_q) {
      su * exp(pmin(
        as.numeric(Q %*% th[i_d]),
        cz$EXP_CLIP_UPPER / 4
      ))
    } else {
      su
    }
    s_i <- sqrt(su_i^2 + sc^2)
    lam_i <- su_i / sc

    ## mu_c is E[v | xi], so it comes off y - x'beta before the sign flip;
    ## subtracting it after would make rho the correlation of -v for a cost
    ## frontier.
    eps <- S * (as.numeric(y - X %*% beta) - mu_c)
    z1 <- pmin(pmax(-lam_i * eps / s_i, cz$CLIP_Z1_LOWER), cz$CLIP_Z1_UPPER)

    ll1 <- log(2) - log(s_i) - cz$LOG_SQRT_2PI - 0.5 * (eps / s_i)^2 +
      stats::pnorm(z1, log.p = TRUE)
    ## Reduced form: log |Sigma_xixi|^{-1/2} = -sum(log(diag(L))).
    ll2 <- -m * cz$LOG_SQRT_2PI - sum(log(diag(Lc))) - 0.5 * rowSums(Zi^2)

    tot <- ll1 + ll2
    if (any(!is.finite(tot))) {
      return(.bail())
    }
    if (isTRUE(per_obs)) {
      return(tot)
    }
    -sum(tot)
  }

  .base_units <- c(.unit_beta(X, uy), 1, 1, if (n_q) .unit_z(Q), rep(1, m))
  .chol_units <- matrix(up, m, m)
  diag(.chol_units) <- 1
  .full_units <- c(.base_units, if (full) {
    c(as.numeric(vapply(up, function(v) {
      .unit_beta(Z, v)
    }, numeric(L))), .chol_units[lower.tri(.chol_units, diag = TRUE)])
  })
  like_fn <- .with_units(
    function(th, per_obs = FALSE) like_core(th, full, per_obs),
    .full_units
  )

  start_v <- c(b_2sls, log(su0), log(sv0), rep(0, n_q), rep(0, m))
  if (has_int) start_v[1L] <- start_v[1L] + S * su0 * sqrt(2 / pi)

  ## IVLIML is seeded from the IVCF solution rather than from t = 0.
  if (full) {
    like_cf <- .with_units(function(th) like_core(th, FALSE), .base_units)
    span0 <- pmax(10 * abs(start_v), 10)
    lo0 <- start_v - span0
    up0 <- start_v + span0
    lo0[c(i_su, i_sv)] <- log(1e-6 * uy)
    up0[c(i_su, i_sv)] <- log(1e4 * uy)
    cf <- tryCatch(
      {
        b <- .opt_bobyqa(
          fn = like_cf, start_v = start_v, lower_bobyqa = lo0,
          upper_bobyqa = up0, maxit.bobyqa = maxit.bobyqa, bob_tf = TRUE,
          rhobeg = NA, rhoend = NA, verbose = FALSE
        )$start_v
        .opt_optim(
          fn = like_cf, start_v = b, lower_optim = lo0,
          upper_optim = up0, maxit.optim = maxit.optim, opt.TF = FALSE,
          method = Method, optHessian = FALSE, verbose = FALSE
        )$start_v
      },
      error = function(e) NULL
    )
    ## Only accept a seed that is finite and actually better than where we
    ## started; a failed sub-fit must not make the main fit worse than before.
    if (!is.null(cf) && all(is.finite(cf)) &&
      is.finite(like_cf(cf)) && like_cf(cf) <= like_cf(start_v)) {
      start_v <- cf
    }
    start_v <- c(start_v, as.numeric(Pi_ols), ch0)
  }

  nm_par <- c(
    colnames(X), "log_sigma_u", "log_sigma_v",
    if (n_q) paste0("delta_", colnames(Q)) else NULL,
    paste0("t_", seq_len(m))
  )
  if (full) {
    nm_par <- c(
      nm_par,
      paste0("Pi_", rep(seq_len(L), m), "_", rep(seq_len(m), each = L)),
      paste0("chol_", seq_along(ch0))
    )
  }
  if (isTRUE(start_val)) names(start_v) <- nm_par

  span <- pmax(10 * abs(start_v), 10)
  lower1 <- start_v - span
  upper1 <- start_v + span
  lower1[c(i_su, i_sv)] <- log(1e-6 * uy)
  upper1[c(i_su, i_sv)] <- log(1e4 * uy)

  stages <- .sfa_box_optimize(like_fn, start_v, lower1, upper1,
    maxit.bobyqa = maxit.bobyqa, rand.psoptim = rand.psoptim,
    maxit.psoptim = maxit.psoptim, PSopt = PSopt, maxit.optim = maxit.optim,
    optHessian = optHessian, Method = Method, verbose = verbose
  )
  opt <- stages$opt
  start_v <- stages$start_v
  end_time <- .end_time(start_time)
  st_err <- .hessian_se(opt, optHessian)

  ## Report on the scale users think in.
  th <- opt$par
  su <- exp(th[i_su])
  sv <- exp(th[i_sv])
  tt <- th[i_t]
  ss <- sqrt(1 + sum(tt^2))
  rho <- tt / ss

  V <- if (optHessian == TRUE) {
    suppressWarnings(tryCatch(.solve_hessian(opt$hessian),
      error = function(e) NULL
    ))
  } else {
    NULL
  }
  J_rho <- (diag(m) - tcrossprod(rho)) / ss
  V_rho <- if (!is.null(V) && all(is.finite(V[i_t, i_t, drop = FALSE]))) {
    J_rho %*% V[i_t, i_t, drop = FALSE] %*% t(J_rho)
  } else {
    matrix(NA_real_, m, m)
  }
  se_rho <- suppressWarnings(sqrt(diag(V_rho)))

  par <- c(th[i_b], su, sv, if (n_q) th[i_d] else NULL, rho)
  se <- c(
    st_err[i_b], su * st_err[i_su], sv * st_err[i_sv],
    if (n_q) st_err[i_d] else NULL, se_rho
  )
  rep_names <- c(
    colnames(X), "sigma_u", "sigma_v",
    if (n_q) paste0("delta_", colnames(Q)) else NULL,
    paste0("rho_", colnames(P))
  )

  out <- matrix(NA_real_, 3L, length(par))
  rownames(out) <- c("par", "st_err", "t-val")
  colnames(out) <- rep_names
  out[1, ] <- par
  out[2, ] <- se
  out[3, ] <- par / se

  ## On the reported scale and names: the delta method above carries a missing
  ## estimation-scale standard error straight through (A65). IVLIML estimates
  ## more than it reports, so the count here is of REPORTED parameters.
  .sm <- if (optHessian == TRUE) {
    .se_missing_report(
      out["st_err", ], colnames(out), opt$hessian,
      paste0("ivsfm(model_name = \"", model_name, "\"): ")
    )
  } else {
    NULL
  }
  if (!is.null(.sm)) warning(.sm$message, call. = FALSE)

  ## Inefficiency predictor conditioning on eta as well as eps (APS 2016, Eqs
  ## 14-15).
  Pim <- if (full) matrix(th[i_pi], L, m) else Pi_ols
  Lc <- if (full) .chol_from(th[i_ch]) else Lc_ols
  Xi <- P - Z %*% Pim
  Zi <- t(forwardsolve(Lc, t(Xi)))
  mu_c <- sv * as.numeric(Zi %*% rho)
  sc <- sv * sqrt(max(1 - sum(rho^2), cz$MIN_POSITIVE))
  su_i <- if (n_q) su * exp(as.numeric(Q %*% th[i_d])) else rep(su, n)
  s_i <- sqrt(su_i^2 + sc^2)
  eps_t <- S * (as.numeric(y - X %*% th[i_b]) - mu_c)

  mus <- -eps_t * su_i^2 / s_i^2
  sst <- su_i * sc / s_i
  zz <- mus / sst
  jlms <- .jlms_u(mus, sst)

  ## vcov_rho travels with the fit so endogeneity_test() can form the JOINT
  ## Wald statistic; the diagonal alone would only give one-at-a-time t-ratios.
  dimnames(V_rho) <- list(paste0("rho_", colnames(P)), paste0(
    "rho_",
    colnames(P)
  ))

  results <- list(
    t(out), c(opt), end_time, start_v, model_name, formula, endogenous,
    instruments, jlms, exp(-jlms), Pim, tcrossprod(Lc), rho, V_rho, sc, b_2sls,
    wrong_skew, S, n, uhet,
    out["par", ], out["st_err", ], out["t-val", ], call
  )
  class(results) <- "sfareg"
  names(results) <- c(
    "out", "opt", "total_time", "start_v", "model_name", "formula",
    "endogenous", "instruments", "jlms", "efficiency", "Pi", "Sigma_xi",
    "rho", "vcov_rho", "sigma_c", "b_2sls", "wrong_skew", "S", "nobs", "uhet",
    "coefficients", "std.errors", "t.values", "call"
  )
  results$inefdec <- isTRUE(inefdec)
  results$used_rows <- used_rows
  ## E[exp(-u) | e] for efficiency(type = "bc"); `efficiency` is exp(-jlms)
  ## (A102).
  results$exp_u_hat <- .te_battese_coelli(mus, sst)
  ## Appended, not rebuilt: re-listing a long value vector against a long name
  ## vector to add one field is how a misalignment gets introduced.
  if (!is.null(.sm)) results$se_unresolved <- .sm
  ## Optionally retain the objective, with a full delta-method Jacobian.
  {
    p_rep <- length(par)
    Jm <- matrix(0, p_rep, length(th))
    Jm[cbind(seq_along(i_b), i_b)] <- 1
    Jm[length(i_b) + 1L, i_su] <- su
    Jm[length(i_b) + 2L, i_sv] <- sv
    if (n_q) {
      Jm[cbind(length(i_b) + 2L + seq_along(i_d), i_d)] <- 1
    }
    Jm[(p_rep - m + 1L):p_rep, i_t] <- J_rho
    results$par_scale <- Jm
  }
  if (isTRUE(keep_objective)) results$objective <- like_fn
  .sfa_keep_data(results, data_supplied)
}
