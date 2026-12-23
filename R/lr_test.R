## Likelihood-ratio test between two nested maximum likelihood fits, with the
## null distribution chosen by how many of the restrictions put a parameter on
## the boundary of its space.
##
## boundary = 0: every restriction is interior, chi2(q).
## boundary = 1: one restriction on the boundary, the rest interior,
##   0.5 chi2(q - 1) + 0.5 chi2(q). Exact whatever the correlation between the
##   estimates (Self and Liang 1987).
## boundary = k >= 2: the mixture weights depend on the information matrix, so
##   only the bounds of Kodde and Palm (1986) are reported. With q - k interior
##   restrictions, the tail probability lies between the mixture with d = q - k
##   and the one with d = q - 1 (see .chi_bar_half_p()).

## Critical value of 0.5 chi2(d) + 0.5 chi2(d + 1) at `level`.
.chi_bar_half_crit <- function(level, d) {
  if (d == 0L) {
    return(stats::qchisq(1 - 2 * level, df = 1))
  }
  hi <- stats::qchisq(1 - level, df = d + 1)
  stats::uniroot(function(c) .chi_bar_half_p(c, d) - level,
    c(stats::qchisq(1 - level, df = d), hi + 1),
    tol = 1e-12
  )$root
}

## Log likelihood of a fit, refusing where it is not one.
.lr_loglik <- function(fit, which) {
  why <- NULL
  ll <- withCallingHandlers(
    tryCatch(stats::logLik(fit), error = function(e) {
      why <<- conditionMessage(e)
      NULL
    }),
    warning = function(w) {
      why <<- conditionMessage(w)
      invokeRestart("muffleWarning")
    }
  )
  if (is.null(ll) || !is.finite(as.numeric(ll))) {
    stop("lr_test(): `", which, "` has no log likelihood",
      if (!is.null(why)) paste0(". logLik() says: ", why) else ".",
      call. = FALSE
    )
  }
  ll
}

## y = fitted + residuals for every sfareg fit; NULL where either fails.
.lr_response <- function(fit) {
  y <- tryCatch(stats::fitted(fit) + stats::residuals(fit),
    error = function(e) NULL,
    warning = function(w) NULL
  )
  if (is.numeric(y) && all(is.finite(y))) unname(as.numeric(y)) else NULL
}

lr_test <- function(fit0, fit1, boundary, level = 0.05) {
  if (inherits(fit0, "lm") && inherits(fit1, "sfareg")) {
    stop("lr_test(): `fit0` is an OLS fit. To test for no inefficiency ",
      "against ",
      paste0(
        "OLS, use inefficiency_test(fit1), which takes the restricted ",
        "model from "
      ),
      "the OLS residuals the fit stores and handles the boundary for ",
      "\"NHN\" and \"NTN\".",
      call. = FALSE
    )
  }
  if (!inherits(fit0, "sfareg") || !inherits(fit1, "sfareg")) {
    stop("lr_test(): `fit0` and `fit1` must both be \"sfareg\" fits.",
      call. = FALSE
    )
  }
  if (missing(boundary)) {
    stop("lr_test(): give `boundary`, the number of restrictions that put a ",
      "parameter on the edge of its space (a variance at zero, a probability ",
      "at 0 or 1). Use 0 when every restricted parameter is interior, such as ",
      "slope coefficients set to zero or mu = 0 in \"NTN\"; 1 for one ",
      "variance at zero, such as sigma_u = 0; more for several. See ?lr_test.",
      call. = FALSE
    )
  }
  if (!is.numeric(level) || length(level) != 1L || !is.finite(level) ||
    level <= 0 || level >= 0.5) {
    stop("lr_test(): `level` must be a single number between 0 and 0.5.",
      call. = FALSE
    )
  }
  nc0 <- fit0$n_class
  nc1 <- fit1$n_class
  if (is.numeric(nc0) && is.numeric(nc1) && !isTRUE(nc0 == nc1)) {
    stop("lr_test(): the fits have ", nc0, " and ", nc1, " latent classes. ",
      "Dropping a class is not a regular restriction: the dropped class's ",
      "parameters are not identified under the null, so neither a chi-square ",
      paste0(
        "nor a chi-bar-square gives the null distribution. Compare the ",
        "fits with "
      ),
      "BIC() instead.",
      call. = FALSE
    )
  }
  ll0 <- .lr_loglik(fit0, "fit0")
  ll1 <- .lr_loglik(fit1, "fit1")
  df0 <- attr(ll0, "df")
  df1 <- attr(ll1, "df")
  q <- as.integer(df1 - df0)
  if (length(q) != 1L || is.na(q) || q < 1L) {
    stop("lr_test(): `fit1` must have more parameters than `fit0` (it has ",
      df1, " against ", df0, "). Pass the restricted model as `fit0`.",
      call. = FALSE
    )
  }
  if (!is.numeric(boundary) || length(boundary) != 1L || is.na(boundary) ||
    boundary != round(boundary) || boundary < 0 || boundary > q) {
    stop("lr_test(): `boundary` must be a whole number from 0 to ", q,
      ", the number of restrictions between the two fits.",
      call. = FALSE
    )
  }
  k <- as.integer(boundary)

  n0 <- stats::nobs(fit0)
  n1 <- stats::nobs(fit1)
  if (!isTRUE(n0 == n1)) {
    stop("lr_test(): the two fits use different numbers of observations (",
      n0, " and ", n1, "), so their likelihoods are not comparable. Fit both ",
      "to the same rows.",
      call. = FALSE
    )
  }
  if (!identical(deparse(fit0$call$weights), deparse(fit1$call$weights))) {
    stop("lr_test(): the two fits are weighted differently, so their ",
      "likelihoods are not comparable.",
      call. = FALSE
    )
  }
  y0 <- .lr_response(fit0)
  y1 <- .lr_response(fit1)
  same_y <- NA
  if (!is.null(y0) && !is.null(y1) && length(y0) == length(y1)) {
    same_y <- max(abs(y0 - y1)) <= 1e-8 * max(1, abs(y0))
    if (!same_y) {
      stop("lr_test(): the two fits are of different responses, or of the ",
        "same response in a different row order, so their likelihoods are ",
        "not comparable.",
        call. = FALSE
      )
    }
  }

  LR <- 2 * (as.numeric(ll1) - as.numeric(ll0))
  tol <- 1e-6 * max(1, abs(as.numeric(ll1)))
  if (LR < -2 * tol) {
    warning("lr_test(): `fit1` has a lower log likelihood than `fit0` (",
      format(as.numeric(ll1), digits = 8), " against ",
      format(as.numeric(ll0), digits = 8), "). Either the models are not ",
      "nested or `fit1` stopped short of its maximum; refit it, starting from ",
      "`fit0`'s estimates. The p-value is set to 1.",
      call. = FALSE
    )
  }

  if (k == 0L) {
    p <- if (LR <= 0) 1 else stats::pchisq(LR, df = q, lower.tail = FALSE)
    p_bounds <- c(p, p)
    crit <- rep(stats::qchisq(1 - level, df = q), 2L)
    null <- paste0("chi2(", q, ")")
    method <- "Likelihood ratio test, no restriction on the boundary"
  } else if (k == 1L) {
    p <- .chi_bar_half_p(LR, q - 1L)
    p_bounds <- c(p, p)
    crit <- rep(.chi_bar_half_crit(level, q - 1L), 2L)
    null <- if (q == 1L) {
      "0.5 chi2(0) + 0.5 chi2(1)"
    } else {
      paste0("0.5 chi2(", q - 1L, ") + 0.5 chi2(", q, ")")
    }
    method <- "Likelihood ratio test, one restriction on the boundary"
  } else {
    p_bounds <- c(.chi_bar_half_p(LR, q - k), .chi_bar_half_p(LR, q - 1L))
    p <- p_bounds[2L]
    crit <- c(.chi_bar_half_crit(level, q - k), .chi_bar_half_crit(
      level,
      q - 1L
    ))
    null <- paste0(
      "chi-bar-square, ", k, " of ", q,
      " restrictions on the boundary (Kodde and Palm bounds)"
    )
    method <- paste0(
      "Likelihood ratio test, ", k, " restrictions on the boundary; ",
      "the p-value is the upper Kodde and Palm (1986) bound"
    )
  }
  names(crit) <- c("lower", "upper")
  names(p_bounds) <- c("lower", "upper")
  conclusion <- if (is.na(LR)) {
    NA_character_
  } else if (LR > crit[["upper"]]) {
    "reject"
  } else if (LR < crit[["lower"]]) {
    "do not reject"
  } else {
    "inconclusive"
  }

  structure(list(
    statistic = c(LR = LR),
    parameter = c(df = q, boundary = k),
    p.value = p,
    method = method,
    data.name = paste(
      deparse1(substitute(fit0)), "against",
      deparse1(substitute(fit1))
    ),
    null.distribution = null,
    p.value.bounds = p_bounds,
    critical = crit,
    level = level,
    conclusion = conclusion,
    logLik = c(fit0 = as.numeric(ll0), fit1 = as.numeric(ll1)),
    same_response = same_y
  ), class = "htest")
}
