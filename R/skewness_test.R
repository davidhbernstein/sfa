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
  list(stat = M$m3 / sqrt(6 * M$m2^3 / M$n), n = M$n, m3 = M$m3,
       b1 = M$m3 / M$m2^1.5)
}

## D'Agostino (1970), as in Schmidt and Lin (1984): transforms sqrt(b1) to normality and
## holds its size below n = 100, where Coelli's is conservative -- hence the default.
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

## skewness_test(object, test, alternative)
skewness_test <- function(object,
                          test = c("agostino", "coelli"),
                          alternative = c("auto", "less", "greater", "two.sided")) {
  test <- match.arg(test)
  alternative <- match.arg(alternative)

  ## Accept a fit or a bare residual vector. From a fit, use the OLS residuals
  ## the fit itself recorded.
  prod_frontier <- TRUE
  cost_fit <- FALSE ## wording only: the residuals are production-oriented
  if (inherits(object, "sfareg")) {
    e <- object$ols_residuals
    if (is.null(e)) {
      stop("skewness_test(): this fit does not carry its OLS residuals",
        .no_ols_residuals_why(object), " Pass the OLS residuals directly as ",
        "a numeric vector.",
        call. = FALSE
      )
    }
    ## sfm() stores them already multiplied by inefdec_n, so a cost frontier's
    ## residuals arrive on the production-frontier orientation.
    cost_fit <- isTRUE(.is_cost_fit(object))
    nm <- if (!cost_fit) "the fitted model's OLS residuals" else
      "the fitted model's OLS residuals, sign-flipped for a cost frontier"
  } else if (is.numeric(object)) {
    e <- object
    nm <- deparse(substitute(object))
  } else {
    stop("skewness_test(): `object` must be an \"sfareg\" fit or a numeric ",
      "vector of residuals.",
      call. = FALSE
    )
  }

  res <- switch(test, coelli = .skew_coelli(e), agostino = .skew_agostino(e))
  if (!is.finite(res$stat)) {
    stop("skewness_test(): the statistic is not computable: ",
      if (res$n < 8L) paste0("only ", res$n, " usable residuals") else
        "the residuals have zero variance",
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
    agostino = "D'Agostino (1970) skewness test (Schmidt and Lin 1984)"
  )
  structure(
    list(
      statistic = c(z = unname(res$stat)),
      p.value = unname(p),
      estimate = c(`sample skewness` = unname(res$b1)),
      alternative = switch(alt,
        less = if (!cost_fit) {
          "residuals are negatively skewed, as a production frontier implies"
        } else {
          "sign-flipped residuals are negatively skewed, as a cost frontier implies"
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
