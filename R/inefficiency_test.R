## Coelli (1995), Journal of Productivity Analysis 6:247-268.

## Battese-Corra gamma from (lambda, sigma), with its delta-method derivative.
.coelli_gamma <- function(object) {
  cf <- object$out[, "par"]
  if (!"lambda" %in% names(cf)) {
    return(NULL)
  }
  lam <- unname(cf[["lambda"]])
  g <- lam^2 / (1 + lam^2)
  se <- NA_real_
  V <- tryCatch(stats::vcov(object), error = function(e) NULL)
  if (!is.null(V) && "lambda" %in% rownames(V)) {
    d <- 2 * lam / (1 + lam^2)^2
    v <- V["lambda", "lambda"]
    if (is.finite(v) && v >= 0) se <- sqrt(d^2 * v)
  }
  list(gamma = g, se = se, lambda = lam)
}

## Gaussian log-likelihood of the RESTRICTED model, which under H0: gamma = 0
## is just the OLS fit. Computed from the residuals sfm() already stored, so
## this never refits anything.
.coelli_ll0 <- function(e) {
  n <- length(e)
  s2 <- sum((e - mean(e))^2) / n
  -0.5 * n * (log(2 * pi) + log(s2) + 1)
}

## p-value under the Gourieroux, Holly and Monfort (1982) chi-bar-square
## mixture.
## NHN (q = 1): gamma = 0 is the one restriction, on the boundary, so
## 0.5 chi2(0) + 0.5 chi2(1). NTN (q = 2): the null also sets mu = 0, but mu is
## unrestricted in sign, so only gamma sits on the boundary and the mixture is
## 0.5 chi2(1) + 0.5 chi2(2) (Self and Liang 1987; the Kodde and Palm 1986
## upper bound for two restrictions, 5% critical value 5.138). The
## 0.25/0.5/0.25 mixture used before treated mu as a second boundary parameter.
## mu is not identified under the null, so no fixed mixture is exact; in
## simulation this one over-rejects less (about 11% at 5%, against 15%).
.chi_bar_p <- function(stat, q) {
  .chi_bar_half_p(stat, if (q == 1L) 0L else 1L)
}

## Upper-tail probability of 0.5 chi2(d) + 0.5 chi2(d + 1), where chi2(0) is a
## point mass at zero. This is the null distribution of an LR statistic with
## exactly one restriction on the boundary and d interior ones (Self and Liang
## 1987), and the bounds of Kodde and Palm (1986) are this mixture at two
## values of d. Shared by inefficiency_test() and lr_test().
.chi_bar_half_p <- function(stat, d) {
  if (is.na(stat)) {
    return(NA_real_)
  }
  if (!is.finite(stat) || stat <= 0) {
    return(1)
  }
  if (d == 0L) {
    0.5 * stats::pchisq(stat, df = 1, lower.tail = FALSE)
  } else {
    0.5 * stats::pchisq(stat, df = d, lower.tail = FALSE) +
      0.5 * stats::pchisq(stat, df = d + 1, lower.tail = FALSE)
  }
}

## Test whether there is any technical inefficiency.
inefficiency_test <- function(object,
                              test = "lr_1sided",
                              level = 0.05) {
  if (!inherits(object, "sfareg")) {
    stop("`object` must be an \"sfareg\" fit.", call. = FALSE)
  }
  test <- match.arg(test, c("lr_1sided", "lr", "wald", "m3t"),
    several.ok = TRUE
  )
  mn <- object$model_name
  if (!identical(mn, "NHN") && !identical(mn, "NTN")) {
    stop("inefficiency_test(): Coelli (1995) is derived for the half-normal ",
      "model, and the chi-bar-square mixture below is stated for half-normal ",
      "(one boundary restriction) and truncated normal (two). This fit is ",
      "model_name = ", dQuote(mn), ". ",
      if (!is.null(object$ols_residuals)) {
        paste0(
          "skewness_test(fit) tests ",
          "the same null, no inefficiency, from the skewness of the OLS ",
          "residuals, whatever the distribution of u; or "
        )
      } else {
        "Instead, "
      },
      "fit sfm(..., model_name = \"NHN\") or \"NTN\" to the same data and ",
      "test that fit.",
      call. = FALSE
    )
  }
  ## vhet/uhet/muhet: under H0 the restricted model is not OLS (vhet), and the
  ## determinants of u are not identified (uhet, muhet), so the mixture fails.
  if (!is.null(object$het)) {
    given <- intersect(
      c("vhet", "uhet", "muhet", "scaling"),
      names(object$call)
    )
    why <- c(
      if ("vhet" %in% given) "with vhet the model under H0 is not OLS",
      if (any(c("uhet", "muhet", "scaling") %in% given)) {
        paste0(
          "the coefficients on inefficiency's determinants are not ",
          "identified under H0"
        )
      }
    )
    stop("inefficiency_test(): this fit has ",
      if (length(given)) {
        paste(given,
          collapse = " and "
        )
      } else {
        "covariate-dependent scales"
      },
      ". The test is stated only for the model without ",
      if (length(given) == 1L) "it" else "them",
      if (length(why)) {
        paste0(
          ": ", paste(why, collapse = ", and "), ", so the ",
          "chi-bar-square mixture does not hold"
        )
      } else {
        ""
      },
      ". Fit the same model without ",
      if (length(given) == 1L) "it" else "them",
      " and test that fit; skewness_test() on that fit checks the OLS ",
      "residuals, which do not depend on ",
      if (length(given) == 1L) "it" else "them", ".",
      call. = FALSE
    )
  }
  ## With determinants the model under H0 is a heteroskedastic normal
  ## regression, not the homoskedastic OLS fit .coelli_ll0() is, and gamma has
  ## no single value to test.
  if (!is.null(object$het) || !is.null(object$z_spec) ||
    !is.null(object$v_spec) ||
    !is.null(object$mu_spec) || !is.null(object$s_spec)) {
    stop("inefficiency_test(): implemented for the homoskedastic ", mn,
      " model. This fit has variance or mean determinants (vhet, uhet, muhet ",
      "or scaling), so the restricted model is not the OLS fit the test ",
      "compares against; test the determinant coefficients instead.",
      call. = FALSE
    )
  }
  ## COLS has no likelihood and CMLE maximises a constrained one, so neither
  ## the LR mixture nor the Wald statistic of Coelli (1995) applies.
  est <- object$estimator
  if (!is.null(est) && !identical(est, "mle")) {
    stop("inefficiency_test(): the test is stated for maximum likelihood, ",
      "and this fit used estimator = ", dQuote(est, FALSE), ". ",
      "skewness_test(fit) tests the same null, no inefficiency, from the ",
      "skewness of the OLS residuals; or refit with estimator = \"mle\" and ",
      "test that fit.",
      call. = FALSE
    )
  }
  q <- if (identical(mn, "NTN")) 2L else 1L
  lr_tests <- intersect(test, c("lr_1sided", "lr"))
  if (length(lr_tests) && !is.null(object$robust) && !identical(
    object$robust,
    "mle"
  )) {
    stop("inefficiency_test(): the likelihood-ratio tests need the fit's log ",
      "likelihood, and a robust divergence fit (robust = ",
      dQuote(object$robust, FALSE), ") has none. Use test = \"wald\" or ",
      "\"m3t\", or refit with robust = \"mle\".",
      call. = FALSE
    )
  }
  ## The restricted model is fitted from the stored OLS residuals, which are
  ## unweighted, as is the third moment; against a weighted log likelihood
  ## the LR statistic would compare two different objectives.
  uw_tests <- intersect(test, c("lr_1sided", "lr", "m3t"))
  if (length(uw_tests) && !is.null(object$call$weights)) {
    stop("inefficiency_test(): ", paste(uw_tests, collapse = ", "), " ",
      if (length(uw_tests) > 1L) "are" else "is", " not available for a ",
      "weighted fit: the restricted (OLS) model it compares against is ",
      "unweighted. Use test = \"wald\", or refit without weights.",
      call. = FALSE
    )
  }

  e <- object$ols_residuals
  if (is.null(e)) {
    stop("inefficiency_test(): this fit did not store its OLS residuals",
      .no_ols_residuals_why(object),
      call. = FALSE
    )
  }
  n <- length(e)
  ll1 <- if (!is.null(object$robust) && !identical(object$robust, "mle")) {
    NA_real_
  } else {
    tryCatch(as.numeric(stats::logLik(object)), error = function(err) NA_real_)
  }
  ll0 <- .coelli_ll0(e)
  LR <- 2 * (ll1 - ll0)

  rows <- list()

  if ("lr_1sided" %in% test) {
    rows[[length(rows) + 1L]] <- data.frame(
      test = "LR (one-sided)", statistic = LR,
      null = if (q ==
        1L) {
        "0.5 chi2(0) + 0.5 chi2(1)"
      } else {
        "0.5 chi2(1) + 0.5 chi2(2)"
      },
      p.value = .chi_bar_p(LR, q), stringsAsFactors = FALSE
    )
  }
  if ("lr" %in% test) {
    rows[[length(rows) + 1L]] <- data.frame(
      test = "LR (naive, two-sided)", statistic = LR,
      null = paste0("chi2(", q, ")"),
      p.value = stats::pchisq(LR, df = q, lower.tail = FALSE),
      stringsAsFactors = FALSE
    )
  }
  if ("wald" %in% test) {
    g <- .coelli_gamma(object)
    W <- if (is.null(g) || !is.finite(g$se) || g$se <=
      0) {
      NA_real_
    } else {
      g$gamma / g$se
    }
    rows[[length(rows) + 1L]] <- data.frame(
      test = "Wald on gamma (one-sided)", statistic = W, null = "N(0,1)",
      p.value = if (is.na(W)) NA_real_ else stats::pnorm(W, lower.tail = FALSE),
      stringsAsFactors = FALSE
    )
  }
  if ("m3t" %in% test) {
    m2 <- mean((e - mean(e))^2)
    m3 <- mean((e - mean(e))^3)
    M3T <- m3 / sqrt(6 * m2^3 / n)
    ## Production: inefficiency makes the composed error NEGATIVELY skewed, so
    ## the alternative is one-sided in that direction.
    rows[[length(rows) + 1L]] <- data.frame(
      test = "M3T (third moment)", statistic = M3T, null = "N(0,1)",
      p.value = stats::pnorm(M3T, lower.tail = TRUE), stringsAsFactors = FALSE
    )
  }

  out <- do.call(rbind, rows)
  out$reject <- !is.na(out$p.value) & out$p.value < level
  attr(out, "logLik_H1") <- ll1
  attr(out, "logLik_H0") <- ll0
  attr(out, "level") <- level
  rownames(out) <- NULL
  out
}
