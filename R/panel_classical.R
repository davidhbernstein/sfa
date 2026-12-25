## Two classical time-varying fixed-effects frontier estimators.

## A period column as numbers. Numbers, strings of numbers and dates keep their
## values. An ordered factor, or a factor whose levels were set out of sorted
## order, is numbered by its levels. Any other label is numbered by a
## digit-aware sort ("t2" before "t10"; "2001Q4" before "2002Q1"); labels with
## no digits at all ("Jan") are refused, since no sort recovers their order.
.panel_time_numeric <- function(z) {
  if (inherits(z, c("Date", "POSIXt"))) {
    return(as.numeric(z))
  }
  if (is.numeric(z) && !is.factor(z)) {
    return(as.numeric(z))
  }
  num <- suppressWarnings(as.numeric(as.character(z)))
  if (!anyNA(num[!is.na(z)])) {
    return(num)
  }
  if (is.factor(z)) {
    lv <- levels(z)
    if (is.ordered(z) || !identical(lv, sort(lv, method = "radix"))) {
      return(as.numeric(as.integer(z)))
    }
  }
  lab <- as.character(z)
  u <- unique(lab[!is.na(lab)])
  if (!all(grepl("[0-9]", u))) {
    stop("The period labels are not numbers and some contain no digits (",
      paste(utils::head(u[!grepl("[0-9]", u)], 3), collapse = ", "),
      "), so their time order cannot be inferred. Supply `time` as numbers, ",
      "dates, or a factor with its levels in time order.",
      call. = FALSE
    )
  }
  key <- vapply(u, function(s) {
    m <- gregexpr("[0-9]+", s)
    regmatches(s, m) <- lapply(regmatches(s, m), function(d) {
      d <- sub("^0+(?=[0-9])", "", d, perl = TRUE)
      paste0(strrep("0", pmax(0L, 30L - nchar(d))), d)
    })
    s
  }, character(1))
  u <- u[order(key, method = "radix")]
  as.numeric(match(lab, u))
}

## Without `time`, a row's period is its position within its unit, as psfm()
## already warns for BC92 and K1990.
.warn_row_period <- function(model_name, individual, id) {
  n_i <- tabulate(id)
  short <- sum(n_i < max(n_i))
  extra <- ""
  if (short > 0L) {
    extra <- paste0(
      " Here ", short, " of ", length(n_i), " units have fewer rows than ",
      "the longest, and each is taken to start in the first period."
    )
  }
  warning("psfm(): no `time` given, so model_name = \"", model_name,
    "\" takes each row's period from its position within its `", individual,
    "` group. The fit is wrong if rows are not in chronological order within ",
    "each unit, a unit has a gap, or a unit starts after the first period.",
    extra, " Pass `time = \"<period column>\"` or a plm::pdata.frame.",
    call. = FALSE
  )
}

## Shared setup: the response, the regressors with any intercept removed, and
## a firm/period index. The intercept goes because both estimators absorb it
## into the firm effect, exactly as psfm()'s SSFE does.
.classical_panel_setup <- function(formula_x, data, individual, time, y_var,
                                   model_name) {
  X <- stats::model.matrix(formula_x, data = data)
  icol <- match("(Intercept)", colnames(X))
  if (!is.na(icol)) X <- X[, -icol, drop = FALSE]
  if (!ncol(X)) {
    stop("psfm(model_name = \"", model_name, "\"): the frontier has no ",
      "regressors once the intercept is absorbed into the firm effect.",
      call. = FALSE
    )
  }
  y <- as.numeric(data[[y_var]])
  id <- droplevels(as.factor(data[[individual]]))
  tv <- if (is.null(time)) {
    .warn_row_period(model_name, individual, id)
    stats::ave(seq_len(nrow(data)), id, FUN = seq_along)
  } else {
    .panel_time_numeric(data[[time]])
  }
  list(X = X, y = y, id = id, t = tv, idx = split(seq_len(nrow(data)), id,
    drop = TRUE
  ))
}

## Cornwell, Schmidt and Sickles (1990): firm-specific quadratic in time.
.fit_css90 <- function(setup, inefdec) {
  X <- setup$X
  y <- setup$y
  idx <- setup$idx
  n <- length(y)
  K <- ncol(X)

  ## Fewer than four periods and the firm's own quadratic is saturated: it
  ## contributes nothing to beta and its residuals are identically zero.
  short <- vapply(idx, length, integer(1)) < 4L
  if (all(short)) {
    stop("psfm(model_name = \"CSS\"): every firm has fewer than 4 periods. ",
      "The firm-specific quadratic has three parameters, so T_i >= 4 is ",
      "needed before a firm can contribute to beta. Use SSFE or PL80 for ",
      "short panels.",
      call. = FALSE
    )
  }
  if (any(short)) {
    warning("psfm(model_name = \"CSS\"): ", sum(short), " of ", length(idx),
      " firms have fewer than 4 periods and are absorbed exactly by their own ",
      "quadratic; they contribute nothing to beta and their fitted ",
      "inefficiency is zero by construction.",
      call. = FALSE
    )
  }

  ## Residualize y and X on each firm's own (1, t, t^2) rather than building
  ## 3N dummy columns.
  Wl <- lapply(idx, function(ii) cbind(1, setup$t[ii], setup$t[ii]^2))
  My <- numeric(n)
  MX <- matrix(0, n, K)
  rk <- integer(length(idx))
  for (k in seq_along(idx)) {
    ii <- idx[[k]]
    W <- Wl[[k]]
    Q <- qr(W)
    rk[k] <- Q$rank
    My[ii] <- qr.resid(Q, y[ii])
    MX[ii, ] <- qr.resid(Q, X[ii, , drop = FALSE])
  }

  ## A regressor entirely spanned by the firm quadratics -- a pure time trend,
  ## say -- leaves a zero column here, which is a rank failure, not a small
  ## coefficient.
  keep <- apply(MX, 2, function(z) max(abs(z)) > 1e-10)
  if (!all(keep)) {
    stop("psfm(model_name = \"CSS\"): regressor(s) ",
      paste(sQuote(colnames(X)[!keep]), collapse = ", "),
      " are spanned by the firm-specific quadratics in time and are not ",
      "separately identified. Drop them; their effect is absorbed into the ",
      "firm trajectories.",
      call. = FALSE
    )
  }

  fit <- stats::lm.fit(MX, My)
  beta <- fit$coefficients
  names(beta) <- colnames(X)
  ## K, plus the rank of each firm's (1, t, t^2): 3 from four periods on, but
  ## T_i for a shorter firm, whose rows its own quadratic fits exactly.
  ## Counting 3 for every firm left df too small and the standard errors
  ## too large whenever a firm had fewer than three periods.
  df <- n - K - sum(rk)
  s2 <- sum(fit$residuals^2) / max(df, 1L)
  XtX <- crossprod(MX)
  vc <- tryCatch(s2 * solve(XtX), error = function(e) NULL)
  se <- if (is.null(vc)) rep(NA_real_, K) else .sfa_se_from_var(diag(vc))

  ## The firm trajectories, recovered from the residual of the frontier.
  r <- y - as.numeric(X %*% beta)
  alpha_it <- numeric(n)
  theta <- matrix(NA_real_,
    nrow = length(idx), ncol = 3L,
    dimnames = list(names(idx), c("const", "t", "t2"))
  )
  for (k in seq_along(idx)) {
    ii <- idx[[k]]
    th <- qr.coef(qr(Wl[[k]]), r[ii])
    th[!is.finite(th)] <- 0
    theta[k, ] <- th
    alpha_it[ii] <- as.numeric(Wl[[k]] %*% th)
  }

  list(
    beta = beta, se = se, vc = vc, df = df, alpha_it = alpha_it,
    theta = theta,
    sigma2 = s2, residuals = r - alpha_it
  )
}

## Residualize W on the LS factor's own derivatives, delta_t for alpha_i and
## alpha_i for delta_t.
.ls93_resid_factor <- function(W, id, tf, alpha, delta, idx) {
  W <- as.matrix(W)
  d_i <- delta[as.integer(tf)]
  a_i <- alpha[as.integer(id)]

  ## Firm i contributes a SINGLE column of Z, delta on its own rows, so the
  ## firm block is a projection on one vector per firm.
  sweep_firm <- function(M) {
    for (ii in idx) {
      d <- d_i[ii]
      dd <- sum(d * d)
      if (!is.finite(dd) || dd <= .SFA_CONSTANTS$MIN_POSITIVE) next
      M[ii, ] <- M[ii, , drop = FALSE] -
        outer(d, colSums(d * M[ii, , drop = FALSE]) / dd)
    }
    M
  }

  ti <- as.integer(tf)
  keep <- seq_len(nlevels(tf))[-which.max(abs(delta))]
  Zt <- matrix(0, nrow(W), length(keep))
  for (k in seq_along(keep)) {
    sel <- ti == keep[k]
    Zt[sel, k] <- a_i[sel]
  }

  MW <- sweep_firm(W)
  MZt <- sweep_firm(Zt)
  Q <- qr(MZt)
  r <- if (isTRUE(Q$rank > 0L)) qr.resid(Q, MW) else MW
  if (is.null(dim(r))) r <- matrix(r, ncol = ncol(W))
  colnames(r) <- colnames(W)
  r
}

## Lee and Schmidt (1993): one common time pattern, scaled per firm.
.fit_ls93 <- function(setup, inefdec, maxit = 500L, tol = 1e-10) {
  X <- setup$X
  y <- setup$y
  id <- setup$id
  n <- length(y)
  K <- ncol(X)
  tf <- as.factor(setup$t)
  Tn <- nlevels(tf)
  if (Tn < 2L) {
    stop("psfm(model_name = \"LS\"): needs at least two distinct periods.",
      call. = FALSE
    )
  }

  ## Start from the time-invariant solution, delta_t == 1, which is exactly
  ## Schmidt and Sickles (1984); the iteration then relaxes it.
  delta <- rep(1, Tn)
  names(delta) <- levels(tf)
  b <- stats::lm.fit(X, y)$coefficients
  b[!is.finite(b)] <- 0
  r <- y - as.numeric(X %*% b)
  alpha <- as.numeric(tapply(r, id, mean))
  names(alpha) <- levels(id)

  ssr_old <- Inf
  it <- 0L
  ## Tracked rather than inferred from `it`.
  it <- 0L
  converged <- FALSE
  for (it in seq_len(maxit)) {
    d_i <- delta[as.integer(tf)]
    a_i <- alpha[as.integer(id)]

    ## beta, given the current factor.
    fb <- stats::lm.fit(X, y - d_i * a_i)
    b <- fb$coefficients
    b[!is.finite(b)] <- 0
    r <- y - as.numeric(X %*% b)

    ## alpha, given delta: a per-firm regression of the residual on delta_t.
    num <- as.numeric(tapply(r * d_i, id, sum))
    den <- as.numeric(tapply(d_i^2, id, sum))
    alpha <- num / pmax(den, .SFA_CONSTANTS$MIN_POSITIVE)
    a_i <- alpha[as.integer(id)]

    ## delta, given alpha: a per-period regression of the residual on alpha_i.
    numd <- as.numeric(tapply(r * a_i, tf, sum))
    dend <- as.numeric(tapply(a_i^2, tf, sum))
    delta <- numd / pmax(dend, .SFA_CONSTANTS$MIN_POSITIVE)

    ## alpha_i*delta_t is unchanged by rescaling one against the other, so fix
    ## the scale.
    sc <- delta[1L]
    if (!is.finite(sc) || abs(sc) < 1e-8) sc <- sqrt(sum(delta^2) / Tn)
    if (is.finite(sc) && abs(sc) > 1e-12) {
      delta <- delta / sc
      alpha <- alpha * sc
    }
    names(delta) <- levels(tf)
    names(alpha) <- levels(id)

    ssr <- sum((r - delta[as.integer(tf)] * alpha[as.integer(id)])^2)
    if (is.finite(ssr) && abs(ssr_old - ssr) <= tol * (abs(ssr) + tol)) {
      ssr_old <- ssr
      converged <- TRUE
      break
    }
    ssr_old <- ssr
  }
  if (!converged) {
    warning("psfm(model_name = \"LS\"): the alternating least-squares ",
      "iteration hit maxit = ", maxit, " without meeting its tolerance. ",
      "Treat delta and the inefficiency scores as provisional.",
      call. = FALSE
    )
  }

  alpha_it <- delta[as.integer(tf)] * alpha[as.integer(id)]
  resid <- y - as.numeric(X %*% b) - alpha_it
  ## N + T - 1 free factor parameters after the scale normalization.
  df <- n - K - (nlevels(id) + Tn - 1L)
  s2 <- sum(resid^2) / max(df, 1L)

  ## On the residualized X, not the raw one: crossprod(X) understates these
  ## badly (measured at mean(se)/sd = 0.40 before 1.3.0). .fit_css90() above
  ## does the same against each firm's (1, t, t^2).
  MX <- tryCatch(
    .ls93_resid_factor(X, id, tf, alpha, delta, setup$idx),
    error = function(e) NULL
  )
  vc <- if (is.null(MX)) {
    NULL
  } else {
    tryCatch(s2 * solve(crossprod(MX)), error = function(e) NULL)
  }
  se <- if (is.null(vc)) rep(NA_real_, K) else .sfa_se_from_var(diag(vc))
  names(b) <- colnames(X)

  list(
    beta = b, se = se, vc = vc, df = df, alpha_it = as.numeric(alpha_it),
    alpha = alpha, delta = delta, sigma2 = s2, residuals = resid,
    iterations = it, converged = converged, ssr = ssr_old
  )
}

## Both estimators identify inefficiency only RELATIVE to the best firm in each
## period.
.classical_panel_scores <- function(alpha_it, tvec, inefdec) {
  best <- if (isTRUE(inefdec)) {
    stats::ave(alpha_it, tvec, FUN = max)
  } else {
    stats::ave(alpha_it, tvec, FUN = min)
  }
  u_hat <- if (isTRUE(inefdec)) best - alpha_it else alpha_it - best
  u_hat <- pmax(u_hat, 0)
  list(u_hat = u_hat, exp_u_hat = exp(-u_hat), frontier = best)
}

## Schmidt and Sickles (1984), the random-effects side.
.fit_ss_re <- function(formula_x, data, individual, model_name, inefdec,
                       mundlak_added = character(0)) {
  cre <- identical(model_name, "SSCRE")
  ## psfm()'s `mundlak` means, already in formula_x. They make plm's
  ## Swamy-Arora step singular on an unbalanced panel just as SSCRE's own do.
  ext <- intersect(mundlak_added, attr(stats::terms(formula_x), "term.labels"))
  form <- formula_x
  mund <- character(0)

  if (cre) {
    ## Group means of the time-varying regressors.
    X <- stats::model.matrix(formula_x, data = data)
    icol <- match("(Intercept)", colnames(X))
    if (!is.na(icol)) X <- X[, -icol, drop = FALSE]
    id <- droplevels(as.factor(data[[individual]]))
    varies <- vapply(seq_len(ncol(X)), function(j) {
      any(tapply(X[, j], id, function(z) stats::var(z) > 1e-12), na.rm = TRUE)
    }, logical(1))
    if (!any(varies)) {
      stop("psfm(model_name = \"SSCRE\"): no regressor varies within firm, so ",
        "there is nothing for the Mundlak means to correct. Use ",
        "model_name = \"SSRE\".",
        call. = FALSE
      )
    }
    Xm <- X[, varies, drop = FALSE]
    mund <- paste0(".mean_", make.names(colnames(Xm)))
    gm <- apply(Xm, 2, function(z) as.numeric(stats::ave(z, id, FUN = mean)))
    gm <- matrix(gm, nrow = nrow(X), dimnames = list(NULL, mund))
    ## A mean that is the same for every firm (a time dummy on a balanced
    ## panel: 1/T everywhere) is collinear with the intercept and carries no
    ## between-firm information, so it is left out.
    across <- apply(gm, 2, function(z) diff(range(z)) > 1e-10 * max(1, abs(z)))
    gm <- gm[, across, drop = FALSE]
    mund <- mund[across]
    data <- cbind(data, as.data.frame(gm))
    form <- stats::update(
      stats::formula(formula_x),
      stats::reformulate(c(".", mund))
    )
  }

  ## Muffle plm's warning about the time column the package itself created.
  unbal <- (cre || length(ext)) &&
    length(unique(as.integer(table(as.character(data[[individual]]))))) > 1L
  ## The model without any of the means, whose Swamy-Arora components these are.
  formula_0 <- if (length(ext)) {
    stats::update(
      stats::formula(formula_x),
      stats::as.formula(paste(". ~ . -", paste(ext, collapse = " - ")))
    )
  } else {
    formula_x
  }
  fit <- tryCatch(
    .quiet_time_index(plm::plm(form, data,
      effect = "individual", model = "random", index = individual,
      random.method = if (unbal) "walhus" else NULL
    ), form),
    error = function(e) {
      if (!grepl("singular", conditionMessage(e), ignore.case = TRUE)) stop(e)
      stop(.ss_re_singular_message(e, formula_x, data, individual, model_name),
        call. = FALSE
      )
    }
  )
  if (unbal) {
    e0 <- tryCatch(
      .quiet_time_index(plm::ercomp(stats::formula(formula_0), data,
        effect = "individual", index = individual
      ), formula_0),
      error = function(e) NULL
    )
    if (is.null(e0) || !isTRUE(all.equal(plm::ercomp(fit)$sigma2, e0$sigma2,
      tolerance = 1e-8
    ))) {
      if (!cre) {
        stop("psfm(model_name = \"SSRE\") with `mundlak`: on this unbalanced ",
          paste0(
            "panel the variance components could not be matched to ",
            "Swamy-Arora's "
          ),
          "for the model without the means (they match when every ",
          "time-varying regressor has its mean, as in mundlak = ~ .), so the ",
          "model is not fitted. Use model_name = \"SSCRE\", or mundlak = ~ .",
          call. = FALSE
        )
      }
      stop("psfm(model_name = \"SSCRE\"): on this unbalanced panel the ",
        "variance ",
        paste0(
          "components could not be matched to Swamy-Arora's for the ",
          "model without "
        ),
        paste0(
          "the Mundlak means, so SSCRE is not fitted. model_name = ",
          "\"SSFE\" gives "
        ),
        "the same slopes on time-varying regressors.",
        call. = FALSE
      )
    }
  }
  cf <- stats::coef(fit)
  se <- summary(fit)$coefficients[, "Std. Error"]

  ## The BLUPs of the firm effects. Under CRE these are the effects NET of the
  ## part the Mundlak means explain, which is the point: what is left is the
  ## component not predictable from input use.
  alpha_hat <- plm::ranef(fit)
  alpha_hat <- stats::setNames(as.numeric(alpha_hat), names(alpha_hat))

  u_i <- if (isTRUE(inefdec)) {
    max(alpha_hat) - alpha_hat
  } else {
    alpha_hat - min(alpha_hat)
  }
  ## One value per firm, expanded to one per observation so the return shape
  ## matches CSS/LS and every other panel model here.
  key <- as.character(data[[individual]])
  u_hat <- unname(u_i[match(key, names(u_i))])

  list(
    beta = cf, se = se, alpha_i = alpha_hat,
    u_hat = u_hat, exp_u_hat = exp(-u_hat),
    mundlak = mund, theta = plm::ercomp(fit)$theta,
    ercomp = plm::ercomp(fit), plm_fit = fit
  )
}


## Message for a singular random-effects variance-component step in SSRE/SSCRE.
.ss_re_singular_message <- function(
  err, formula_x, data, individual,
  model_name
) {
  head <- paste0(
    "psfm(model_name = \"", model_name, "\"): the random-effects ",
    "variance components cannot be estimated.\n"
  )
  chk <- tryCatch(.check_collinearity(formula_x, data, individual),
    error = function(e) NULL
  )
  if (!is.null(chk) && length(chk$between_drop)) {
    return(paste0(
      head,
      "  The between-firm design is rank deficient: ", chk$between_cols,
      " columns, rank ", chk$between_rank, ".\n",
      "  Collinear between firms: ", paste(chk$between_drop, collapse = ", "),
      "\n",
      "  ", model_name, " is a GLS estimator whose variance components come ",
      "from ",
      "that between regression,\n",
      paste0(
        "  so unlike the ML models this cannot be repaired at the ",
        "starting values.\n"
      ),
      paste0(
        "  Options: remove or merge those columns (for factor(year) in ",
        "an unbalanced "
      ),
      "panel,\n",
      paste0(
        "  broader period groups or a time trend), or use model_name = ",
        "\"SSFE\", "
      ),
      "whose within\n",
      "  estimator does not use the between regression."
    ))
  }
  paste0(
    head,
    "  The variance-component step failed on a singular system (",
    conditionMessage(err), ").\n",
    "  No exact collinearity was found in the between-firm design, so it is ",
    "likely near-\n",
    "  singular; check for regressors that barely vary between firms, or use ",
    "model_name = \"SSFE\"."
  )
}
