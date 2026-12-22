## Formal tests for wrong skewness in the OLS residuals.

## Central moments with the n-denominator, which is what both tests assume.
.skew_moments <- function(e) {
  e <- as.numeric(e)
  e <- e[is.finite(e)]
  n <- length(e)
  ec <- e - mean(e)
  list(n = n, m2 = mean(ec^2), m3 = mean(ec^3))
}

## Coelli (1995): M3T = m3 / sqrt(6 m2^3 / n), asymptotically standard normal
## under the null of zero skewness. Simple, and the one to quote when n is
## comfortable.
.skew_coelli <- function(e) {
  M <- .skew_moments(e)
  if (M$n < 3L || !is.finite(M$m2) || M$m2 <= 0) {
    return(list(stat = NA_real_, n = M$n, m3 = M$m3, b1 = NA_real_))
  }
  list(
    stat = M$m3 / sqrt(6 * M$m2^3 / M$n), n = M$n, m3 = M$m3,
    b1 = M$m3 / M$m2^1.5
  )
}

## D'Agostino (1970), as in Schmidt and Lin (1984): transforms sqrt(b1) to
## normality and
## holds its size below n = 100, where Coelli's is conservative -- hence the
## default.
.skew_agostino <- function(e) {
  M <- .skew_moments(e)
  n <- M$n
  if (n < 8L || !is.finite(M$m2) || M$m2 <= 0) {
    return(list(stat = NA_real_, n = n, m3 = M$m3, b1 = NA_real_))
  }
  b1 <- M$m3 / M$m2^1.5
  Y <- b1 * sqrt((n + 1) * (n + 3) / (6 * (n - 2)))
  beta2 <- 3 * (n^2 + 27 * n - 70) * (n + 1) * (n + 3) /
    ((n - 2) * (n + 5) * (n + 7) * (n + 9))
  W2 <- -1 + sqrt(2 * (beta2 - 1))
  if (!is.finite(W2) || W2 <= 1) {
    return(list(stat = NA_real_, n = n, m3 = M$m3, b1 = b1))
  }
  W <- sqrt(W2)
  delta <- 1 / sqrt(log(W))
  alpha <- sqrt(2 / (W2 - 1))
  list(stat = delta * asinh(Y / alpha), n = n, m3 = M$m3, b1 = b1)
}

## Why an "sfareg" fit carries no `ols_residuals`, for the error messages of
## the tests that read them. Refitting under the current version does not help
## for the paths that never store them.
.no_ols_residuals_why <- function(object) {
  est <- object$estimator
  if (!is.null(object$het)) {
    "; sfm() does not store them for a fit with vhet, uhet, muhet or scaling."
  } else if (!is.null(est) && !identical(est, "mle")) {
    paste0("; sfm() does not store them for estimator = \"", est, "\".")
  } else if (identical(object$call[[1L]], as.name("sfm")) ||
    identical(deparse(object$call[[1L]]), "sfa::sfm")) {
    "; sfm() stores them from version 1.2.0, so refit."
  } else {
    "; they are stored by sfm() and esfm() only."
  }
}

## Robust test of zero third moment (Bai and Ng 2005). The asymptotic variance
## of m3 is estimated from the data rather than set to the normal-theory
## 6 m2^3: under normal noise the two agree, under heavier-tailed or
## heteroskedastic noise 6 m2^3 is too small and the M3T test over-rejects.
## psi_i is the influence function of m3, including the term from estimating
## the location: with residuals from a regression on X, ehat = e - x'(bhat - b)
## and d m3 / d b = -3 E[e^2 x], so psi_i = e_i^3 - m3 - 3 h_i e_i with
## h_i = x_i' (X'X/n)^{-1} E[e^2 x]. With X a column of ones (or no X) h_i is
## m2, Bai and Ng's correction for the estimated mean; with heteroskedastic
## noise E[e^2 x] is not m2 E[x], and the regressors enter as well.
.skew_robust <- function(e, X = NULL) {
  e <- as.numeric(e)
  ok <- is.finite(e)
  if (!is.null(X)) ok <- ok & stats::complete.cases(X)
  e <- e[ok]
  n <- length(e)
  ec <- e - mean(e)
  m2 <- mean(ec^2)
  m3 <- mean(ec^3)
  if (n < 8L || !is.finite(m2) || m2 <= 0) {
    return(list(stat = NA_real_, n = n, m3 = m3, b1 = NA_real_))
  }
  if (is.null(X)) {
    h <- rep(m2, n)
  } else {
    X <- cbind(1, as.matrix(X)[ok, , drop = FALSE])
    q <- qr(X)
    X <- X[, q$pivot[seq_len(q$rank)], drop = FALSE]
    g <- colMeans(ec^2 * X)
    h <- as.numeric(X %*% solve(crossprod(X) / n, g))
  }
  psi <- ec^3 - m3 - 3 * h * ec
  s2 <- mean(psi^2)
  if (!is.finite(s2) || s2 <= 0) {
    return(list(stat = NA_real_, n = n, m3 = m3, b1 = m3 / m2^1.5))
  }
  list(stat = sqrt(n) * m3 / sqrt(s2), n = n, m3 = m3, b1 = m3 / m2^1.5)
}

## The frontier design an sfm() fit's OLS residuals came from, or NULL when it
## cannot be rebuilt to match them (then the robust test corrects for the mean
## only, and says so).
.skew_ols_design <- function(object, e) {
  X <- tryCatch(
    {
      dat <- .sfa_complete_rows(object, .sfa_data(object))
      f1 <- stats::formula(Formula::Formula(object$formula), lhs = 1, rhs = 1)
      tt <- stats::delete.response(stats::terms(f1, data = dat))
      stats::model.matrix(tt, data = dat)
    },
    error = function(err) NULL
  )
  if (is.null(X) || nrow(X) != length(e) || any(!is.finite(X))) {
    return(NULL)
  }
  ## OLS residuals are orthogonal to the design they came from; if these are
  ## not, the rebuilt design is not that one.
  sc <- sqrt(colSums(X^2)) * sqrt(sum(e^2))
  if (any(abs(crossprod(X, e)) > 1e-6 * pmax(sc, 1e-300))) {
    return(NULL)
  }
  X
}

## skewness_test(object, test, alternative)
skewness_test <- function(object,
                          test = c("agostino", "coelli", "robust"),
                          alternative = c(
                            "auto", "less", "greater",
                            "two.sided"
                          )) {
  test <- match.arg(test)
  alternative <- match.arg(alternative)

  ## Accept a fit or a bare residual vector. From a fit, use the OLS residuals
  ## the fit itself recorded.
  prod_frontier <- TRUE
  cost_fit <- FALSE ## wording only: the residuals are production-oriented
  if (inherits(object, "sfareg")) {
    e <- object$ols_residuals
    if (is.null(e)) {
      stop("skewness_test(): this fit does not carry its OLS residuals. ",
        "sfm() stores them (from version 1.2.0; refit an older fit), but ",
        "the other entry points do not. Pass the residuals directly as a ",
        "numeric vector, e.g. skewness_test(residuals(lm(y ~ x, data))) ",
        "with the frontier's own formula, negated for a cost frontier.",
        call. = FALSE
      )
    }
    ## sfm() stores them already multiplied by inefdec_n, so a cost frontier's
    ## residuals arrive on the production-frontier orientation.
    cost_fit <- isTRUE(.is_cost_fit(object))
    nm <- if (!cost_fit) {
      "the fitted model's OLS residuals"
    } else {
      "the fitted model's OLS residuals, sign-flipped for a cost frontier"
    }
  } else if (is.numeric(object)) {
    e <- object
    nm <- deparse(substitute(object))
  } else {
    stop("skewness_test(): `object` must be an \"sfareg\" fit or a numeric ",
      "vector of residuals.",
      call. = FALSE
    )
  }

  design_note <- NULL
  if (identical(test, "robust")) {
    X <- if (inherits(object, "sfareg")) .skew_ols_design(object, e) else NULL
    if (inherits(object, "sfareg") && is.null(X)) {
      design_note <- paste0(
        "the fit's design matrix could not be rebuilt, so ",
        "the variance corrects for the estimated mean only"
      )
    }
  }
  res <- switch(test,
    coelli = .skew_coelli(e),
    agostino = .skew_agostino(e),
    robust = .skew_robust(e, X)
  )
  if (!is.finite(res$stat)) {
    stop("skewness_test(): the statistic is not computable: ",
      if (res$n < 8L) {
        paste0("only ", res$n, " usable residuals")
      } else {
        "the residuals have zero variance"
      },
      ".",
      call. = FALSE
    )
  }

  ## "auto" is the one-sided test the model implies: a production frontier
  ## predicts negative skew, so evidence FOR the model is a negative statistic
  ## and the null of zero skew is rejected downward.
  alt <- if (identical(alternative, "auto")) {
    if (prod_frontier) "less" else "greater"
  } else {
    alternative
  }
  p <- switch(alt,
    less = stats::pnorm(res$stat),
    greater = stats::pnorm(res$stat, lower.tail = FALSE),
    two.sided = 2 * stats::pnorm(-abs(res$stat))
  )

  method <- switch(test,
    coelli = "Coelli (1995) M3T test for wrong skewness",
    agostino = "D'Agostino (1970) skewness test (Schmidt and Lin 1984)",
    robust = "Bai and Ng (2005) robust third-moment test"
  )
  if (!is.null(design_note)) {
    warning("skewness_test(test = \"robust\"): ", design_note, ".",
      call. = FALSE
    )
  }
  structure(
    list(
      statistic = c(z = unname(res$stat)),
      p.value = unname(p),
      estimate = c(`sample skewness` = unname(res$b1)),
      alternative = switch(alt,
        less = if (!cost_fit) {
          "residuals are negatively skewed, as a production frontier implies"
        } else {
          paste0(
            "sign-flipped residuals are negatively skewed, as a cost ",
            "frontier implies"
          )
        },
        greater = "residuals are positively skewed",
        two.sided = "residuals are skewed in either direction"
      ),
      method = method,
      data.name = nm,
      m3 = res$m3, nobs = res$n,
      wrong_skew = res$m3 >= 0
    ),
    class = "htest"
  )
}
