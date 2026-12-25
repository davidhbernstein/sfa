## KSS: firm effects in a data-estimated L-dimensional basis over time (Kneip et
## al. 2012).

## Fewest periods at which kss_smooth = "auto" smooths by GCV; below it the
## default is no smoothing (see .fit_kss()).
.KSS_SMOOTH_MIN_T <- 40L

## Discrete penalized smoother over the time grid.
.kss_smoother <- function(Tn, kappa) {
  if (Tn < 3L || kappa <= 0) {
    return(diag(Tn))
  }
  D <- diff(diag(Tn), differences = 2L)
  solve(diag(Tn) + kappa * crossprod(D))
}

## Generalized cross-validation for the smoothing parameter, pooled over firms.
## The curves share a smoother, so the GCV score sums over them.
.kss_gcv <- function(R, kappa_grid) {
  Tn <- ncol(R)
  n <- nrow(R)
  sc <- vapply(kappa_grid, function(k) {
    S <- .kss_smoother(Tn, k)
    tr <- sum(diag(S))
    if (Tn - tr <= .Machine$double.eps) {
      return(Inf)
    }
    rss <- sum((R - R %*% t(S))^2) / n
    rss / (1 - tr / Tn)^2
  }, numeric(1))
  if (all(!is.finite(sc))) {
    return(0)
  }
  kappa_grid[which.min(sc)]
}

## Bai and Ng (2002) IC_p2 for the number of factors.
.kss_select_l <- function(R, G_full, L_max) {
  n <- nrow(R)
  Tn <- ncol(R)
  nt <- n * Tn
  pen <- ((n + Tn) / nt) * log(min(n, Tn))
  ic <- vapply(seq_len(L_max), function(L) {
    G <- G_full[, seq_len(L), drop = FALSE]
    V <- sum((R - R %*% G %*% t(G))^2) / nt
    if (!is.finite(V) || V <= 0) Inf else log(V) + L * pen
  }, numeric(1))
  if (all(!is.finite(ic))) 1L else which.min(ic)
}

## Fit the KSS model. Follows the book's equations 74-76: cross-sectional
## centering by period first, which imposes sum_i u_i(t) = 0 and removes the
## common function beta_0(t), then the factor structure on what is left.
.fit_kss <- function(y, X, id, tv, kss_L, kss_smooth, kss_L_max,
                     maxit = 200L, tol = 1e-10) {
  idf <- as.factor(id)
  tf <- as.factor(tv)
  n <- nlevels(idf)
  Tn <- nlevels(tf)
  K <- ncol(X)

  ## KSS is defined on a balanced panel, as is the reference Stata
  ## implementation. Silently unbalancing it would change the estimator, so
  ## this refuses instead.
  if (length(y) != n * Tn || any(table(idf, tf) != 1L)) {
    stop("psfm(model_name = \"KSS\"): needs a balanced panel, with every firm ",
      "observed in every period. Found ", length(y), " rows against ",
      n, " firms x ", Tn, " periods. Use CSS or LS, which do not require it.",
      call. = FALSE
    )
  }
  if (Tn < 3L) {
    stop("psfm(model_name = \"KSS\"): needs at least 3 periods to estimate a ",
      "temporal basis. Use SSFE or SSRE.",
      call. = FALSE
    )
  }
  ## Two caps, because they answer different questions.
  L_hard <- max(1L, min(as.integer(kss_L_max), Tn - 1L, n - 1L))
  L_auto_cap <- max(1L, min(L_hard, Tn %/% 2L))

  ## Equation 74: centre by PERIOD, across firms.
  ymat <- matrix(0, n, Tn)
  ymat[cbind(as.integer(idf), as.integer(tf))] <- y
  Xa <- array(0, c(n, Tn, K))
  for (k in seq_len(K)) {
    Xa[cbind(as.integer(idf), as.integer(tf), k)] <- X[, k]
  }
  yc <- ymat - matrix(colMeans(ymat), n, Tn, byrow = TRUE)
  Xc <- Xa
  for (k in seq_len(K)) {
    Xc[, , k] <- Xa[, , k] - matrix(colMeans(Xa[, , k]), n, Tn, byrow = TRUE)
  }
  Xflat <- matrix(0, n * Tn, K, dimnames = list(NULL, colnames(X)))
  for (k in seq_len(K)) Xflat[, k] <- as.numeric(Xc[, , k])
  yflat <- as.numeric(yc)

  ## Step 1: an initial beta, then alternate.
  b <- stats::lm.fit(Xflat, yflat)$coefficients
  b[!is.finite(b)] <- 0
  kappa_grid <- c(0, 10^seq(-3, 2, length.out = 40))
  ## "auto" chooses the penalty by GCV only from .KSS_SMOOTH_MIN_T periods,
  ## and does not smooth below that; "gcv" always chooses it by GCV. On short
  ## panels the GCV-chosen penalty flattens the basis, and the part of the firm
  ## effects it misses stays in the residual, correlated with x: in simulation
  ## (n = 100, one factor a sine over the panel, x correlated with the effects)
  ## the slope was biased by 0.1 to 0.3 for a true 0.5 at T = 6 to 16, and 95%
  ## intervals covered 0% to 36%; at T = 30 coverage was 0.82 to 0.95 and at
  ## T = 40 0.94 to 0.99. Without smoothing the slope was unbiased at every T
  ## tried, with a similar spread.
  ## L is chosen on the unsmoothed fit too. Choosing it on the smoothed fit and
  ## then fitting unsmoothed was tried: with a noisy panel (unit noise and
  ## loadings, n = 40, true rank 2 or 3, T = 8 to 20) the smoothed criterion
  ## chose too few factors in 32% to 95% of draws (mean slope 0.60 to 0.98 for
  ## 0.5), the unsmoothed one in 0% to 51% (0.51 to 0.78). Unsmoothed it chose
  ## too many more often, and too many factors leave the slope unbiased (Moon
  ## and Weidner 2015). It also gave scores closer to the truth in every noisy
  ## design tried.
  if (!(identical(kss_smooth, "auto") || identical(kss_smooth, "gcv") ||
    (is.numeric(kss_smooth) && length(kss_smooth) == 1L &&
      is.finite(kss_smooth) && kss_smooth >= 0))) {
    stop("psfm(model_name = \"KSS\"): kss_smooth must be \"auto\", \"gcv\" ",
      "or a single non-negative number.",
      call. = FALSE
    )
  }
  if (identical(kss_smooth, "auto")) {
    smooth_auto_off <- Tn < .KSS_SMOOTH_MIN_T
    kss_smooth <- if (smooth_auto_off) 0 else "gcv"
  } else {
    smooth_auto_off <- FALSE
  }
  kappa <- if (identical(
    kss_smooth,
    "gcv"
  )) {
    NA_real_
  } else {
    as.numeric(kss_smooth)
  }
  L <- if (identical(kss_L, "auto")) NA_integer_ else as.integer(kss_L)
  alpha <- matrix(0, n, Tn)
  ssr_old <- Inf
  it <- 0L

  for (it in seq_len(maxit)) {
    R <- yc - matrix(Xflat %*% b, n, Tn)

    ## Step 2 of KSS.
    if (identical(kss_smooth, "gcv")) kappa <- .kss_gcv(R, kappa_grid)
    S <- .kss_smoother(Tn, kappa)
    Rs <- R %*% t(S)

    ev <- eigen(crossprod(Rs) / n, symmetric = TRUE)
    G_full <- ev$vectors[, seq_len(L_hard), drop = FALSE]

    ## Score the criterion on the RAW residuals.
    if (identical(kss_L, "auto")) L <- .kss_select_l(R, G_full, L_auto_cap)
    L <- max(1L, min(as.integer(L), L_hard))
    G <- G_full[, seq_len(L), drop = FALSE]

    ## Step 2b/3: loadings by least squares on the estimated basis, then the
    ## effects rebuilt from them. G is orthonormal, so the projection is the
    ## least-squares fit.
    theta <- R %*% G
    alpha <- theta %*% t(G)

    ## beta given the effects.
    fb <- stats::lm.fit(Xflat, yflat - as.numeric(alpha))
    b <- fb$coefficients
    b[!is.finite(b)] <- 0

    ssr <- sum((yflat - Xflat %*% b - as.numeric(alpha))^2)
    if (is.finite(ssr) && abs(ssr_old - ssr) <= tol * (abs(ssr) + tol)) {
      ssr_old <- ssr
      break
    }
    ssr_old <- ssr
  }
  ## A selection that lands ON the cap did not choose freely, so say so rather
  ## than reporting it as though the criterion settled on it.
  if (identical(kss_L, "auto") && L >= L_auto_cap && L_auto_cap < L_hard) {
    warning("psfm(model_name = \"KSS\"): the dimension criterion selected ",
      L, ", which is the largest it is allowed to consider at T = ", Tn,
      " (floor(T/2)). The factor space may be richer than this fit reports. ",
      "Inspect $kss$eigenvalues, and set kss_L explicitly if a larger ",
      "dimension is warranted; a longer panel is the real remedy.",
      if (smooth_auto_off) {
        paste0(
          " Without smoothing (kss_smooth = \"auto\" does not smooth below ",
          .KSS_SMOOTH_MIN_T, " periods) the criterion often reaches the cap ",
          "on a short panel. Too many factors leave the slope unbiased but ",
          "make the scores noisier; kss_smooth = \"gcv\" tends to choose ",
          "fewer, at the risk of biasing the slope."
        )
      },
      call. = FALSE
    )
  }

  converged <- it < maxit
  if (!converged) {
    warning("psfm(model_name = \"KSS\"): the iteration hit maxit = ", maxit,
      " without meeting its tolerance. Treat the basis and the scores as ",
      "provisional.",
      call. = FALSE
    )
  }
  names(b) <- colnames(X)

  resid <- yflat - as.numeric(Xflat %*% b) - as.numeric(alpha)
  ## K slopes, plus L loadings per firm and L basis functions of length T,
  ## less L^2 for the orthonormality normalization.
  df <- n * Tn - K - (n * L + Tn * L - L^2)
  s2 <- sum(resid^2) / max(df, 1L)
  ## The fixed point of the alternation is beta = (sum X_i' M_G X_i)^-1 sum
  ## X_i' M_G y_i, so the regressors that identify beta are the ones left after
  ## projecting off the estimated basis -- and, since the loadings are
  ## estimated too, off the loadings in the cross-section: Bai (2009,
  ## Econometrica 77, Theorem 3), Z_i = M_G X_i - (1/n) sum_k a_ik M_G X_k.
  ## Using X'X here understated the standard errors whenever x moves with the
  ## effects.
  PG <- G %*% t(G)
  tq <- tryCatch(qr(theta), error = function(e) NULL)
  Zflat <- Xflat
  for (k in seq_len(K)) {
    Mk <- Xc[, , k] - Xc[, , k] %*% PG
    if (!is.null(tq)) Mk <- Mk - qr.fitted(tq, Mk)
    Zflat[, k] <- as.numeric(Mk)
  }
  vc <- tryCatch(s2 * solve(crossprod(Zflat)), error = function(e) NULL)
  se <- if (is.null(vc)) rep(NA_real_, K) else .sfa_se_from_var(diag(vc))

  ## Back to the original row order.
  ## Everything above works on the (firm x period) matrix; `ord` maps it back
  ## to the order the rows arrived in.
  ord <- cbind(as.integer(idf), as.integer(tf))
  list(
    beta = b, se = se, vc = vc, df = df, sigma2 = s2,
    alpha_it = alpha[ord],
    residuals = matrix(resid, n, Tn)[ord],
    basis = G, loadings = theta, L = L, kappa = kappa,
    smooth_auto_off = smooth_auto_off,
    eigenvalues = ev$values, iterations = it, converged = converged
  )
}
