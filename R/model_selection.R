## TIC() and vuong(): non-nested model choice (Lai and Huang 2010).

## tr[H(theta) I(theta)^-1], the Takeuchi penalty.
.tic_penalty <- function(object) {
  if (is.null(object$opt) || is.null(object$opt$hessian)) {
    stop("TIC(): this fit stores no Hessian, so the Takeuchi penalty cannot ",
      "be formed. ",
      if (inherits(object, "esfm")) {
        paste0(
          "esfm() keeps neither its Hessian nor the per-observation ",
          paste0(
            "likelihood the penalty needs; compare esfm() fits with ",
            "AIC() or BIC()."
          )
        )
      } else if (identical(object$estimator, "cmle")) {
        paste0(
          "sfm(estimator = \"cmle\") reports moment-constrained ",
          "standard errors and keeps no Hessian of the likelihood."
        )
      } else if (identical(
        object$optHessian,
        FALSE
      ) || isFALSE(object$call$optHessian)) {
        "Refit with optHessian = TRUE."
      } else {
        paste0(
          "A maximum-likelihood fit can lose it to a failed third ",
          "optimizer stage (convergence code 99); refit with different ",
          "starting values."
        )
      },
      call. = FALSE
    )
  }
  G <- estfun.sfareg(object)
  I_sum <- .safe_symmetrize(object$opt$hessian)
  if (any(!is.finite(I_sum))) {
    stop("TIC(): the stored Hessian is not finite, so the Takeuchi penalty ",
      "is undefined for this fit.",
      call. = FALSE
    )
  }
  ## At a parameter bound, or with a Hessian that is not positive definite.
  ev <- eigen(I_sum, symmetric = TRUE, only.values = TRUE)$values
  if (!all(is.finite(ev)) || min(ev) <= 0) {
    stop("TIC(): the Hessian is not positive definite (smallest eigenvalue ",
      format(min(ev), digits = 3), "), as happens when a parameter sits on a ",
      "bound; the Takeuchi penalty is undefined for this fit.",
      call. = FALSE
    )
  }
  H_sum <- crossprod(G)
  Iinv <- .safe_inverse(I_sum, name = "Hessian")$value
  pen <- sum(diag(H_sum %*% Iinv))
  if (!is.finite(pen) || pen <= 0) {
    stop("TIC(): the Takeuchi penalty is not positive (", format(pen,
      digits = 3
    ),
    "), so it is undefined for this fit.",
    call. = FALSE
    )
  }
  pen
}

TIC <- function(object, detail = FALSE) {
  if (!inherits(object, "sfareg")) {
    stop("`object` must be an \"sfareg\" fit.", call. = FALSE)
  }
  ll <- as.numeric(suppressWarnings(stats::logLik(object)))
  if (!is.finite(ll)) {
    stop("TIC(): this fit has no log-likelihood (",
      if (!is.null(object$robust) && !identical(object$robust, "mle")) {
        paste0("robust = \"", object$robust, "\" minimises a divergence")
      } else if (identical(object$model_name, "TTNLS")) {
        "ttsfm(\"TTNLS\") is least squares"
      } else {
        .sfa_not_ml_reason(object)
      },
      "), so no likelihood-based criterion applies to it.",
      call. = FALSE
    )
  }
  pen <- .tic_penalty(object)
  val <- -2 * ll + 2 * pen
  if (!isTRUE(detail)) {
    return(val)
  }
  ## `ratio` is the diagnostic worth reading.
  df <- .sfa_npar(object)
  list(
    TIC = val,
    AIC = -2 * ll + 2 * df,
    logLik = ll,
    df = df,
    penalty = pen,
    ratio = pen / df
  )
}

## Per-observation log-likelihood, which both routines below are built on.
.ll_i <- function(object, what = "vuong()") {
  if (is.null(object$objective)) {
    stop(what, ": this fit does not retain its likelihood, so per-observation ",
      "log-likelihoods are unavailable. Refit with keep_objective = TRUE.",
      call. = FALSE
    )
  }
  par <- object$opt$par
  if (is.null(par)) {
    stop(what, ": this fit has no parameter vector.", call. = FALSE)
  }
  v <- tryCatch(object$objective(par, per_obs = TRUE), error = function(e) NULL)
  if (is.null(v)) {
    stop(what, ": the stored likelihood does not accept `per_obs`. It was ",
      "retained by a version older than 1.2.0; refit.",
      call. = FALSE
    )
  }
  as.numeric(v)
}

## Vuong's (1989) non-nested likelihood ratio test, in the form Lai and Huang.
vuong <- function(object1, object2,
                  correction = c("none", "aic", "tic"),
                  level = 0.05) {
  correction <- match.arg(correction)
  for (o in list(object1, object2)) {
    if (!inherits(o, "sfareg")) {
      stop("`object1` and `object2` must both be \"sfareg\" fits.",
        call. = FALSE
      )
    }
  }
  if (length(level) != 1L || !is.finite(level) || level <= 0 || level >= 1) {
    stop("`level` must be a single number in (0, 1).", call. = FALSE)
  }

  ## Vuong's limit is for the likelihood ratio at the (quasi-) maximum
  ## likelihood estimates. A robust divergence fit evaluates the likelihood at
  ## other estimates, which biases the comparison toward the ML fit.
  for (o in list(object1, object2)) {
    if (!is.null(o$robust) && !identical(o$robust, "mle")) {
      stop("vuong(): one fit minimises a robust divergence (robust = ",
        dQuote(o$robust, FALSE), "), so its log-likelihood is not at a ",
        "maximum-likelihood estimate and Vuong's statistic does not apply. ",
        "Refit with robust = \"mle\".",
        call. = FALSE
      )
    }
  }
  ## A weighted fit's per-observation contributions are weighted ones; set
  ## against an unweighted fit's they compare two different objectives.
  w1 <- object1$call$weights
  w2 <- object2$call$weights
  if (xor(is.null(w1), is.null(w2))) {
    stop("vuong(): only one of the two fits has `weights`, so their ",
      "per-observation log-likelihoods are on different scales. Fit both ",
      "with the same weights, or both without.",
      call. = FALSE
    )
  }
  if (!is.null(w1) && (!identical(deparse(w1), deparse(w2)) ||
    !identical(deparse(object1$call$wscale), deparse(object2$call$wscale)))) {
    warning("vuong(): the two fits name different `weights` (",
      paste(deparse(w1), collapse = ""), " and ", paste(deparse(w2),
        collapse = ""
      ),
      ") or `wscale`. The test is only meaningful when both weight the ",
      "observations the same way.",
      call. = FALSE
    )
  }

  m1 <- .ll_i(object1)
  m2 <- .ll_i(object2)
  if (length(m1) != length(m2)) {
    stop("vuong(): the two fits use different numbers of observations (",
      length(m1), " and ", length(m2), "). Vuong's test compares two models ",
      "on the same data, observation by observation; a difference here ",
      "usually means one fit dropped rows to missingness that the other kept.",
      call. = FALSE
    )
  }
  ## Same length is necessary but not sufficient -- two fits on different
  ## datasets of equal size would pass it and produce a meaningless number.
  d1 <- if (is.null(object1$call$data)) "" else deparse(object1$call$data)
  d2 <- if (is.null(object2$call$data)) "" else deparse(object2$call$data)
  if (nzchar(d1) && nzchar(d2) && !identical(d1, d2)) {
    warning("vuong(): the two fits name different `data` arguments (",
      d1, " and ", d2, "). The test is only meaningful when both models are ",
      "fitted to the same observations.",
      call. = FALSE
    )
  }

  n <- length(m1)
  m <- m1 - m2
  if (any(!is.finite(m))) {
    stop("vuong(): ", sum(!is.finite(m)), " of ", n, " per-observation ",
      "log-likelihood differences are not finite.",
      call. = FALSE
    )
  }
  lr <- sum(m)
  ## Equation (14): the ML variance, dividing by n.
  omega <- sqrt(mean((m - mean(m))^2))
  if (!is.finite(omega) || omega <= 0) {
    stop("vuong(): the two models give identical per-observation ",
      "log-likelihoods, so the test statistic is 0/0. This happens when the ",
      "same model is passed twice, or when two model_names are ",
      "reparameterizations of one another.",
      call. = FALSE
    )
  }

  ## Lai and Huang note that the plain statistic penalizes nothing.
  pen1 <- pen2 <- 0
  if (correction == "aic") {
    pen1 <- .sfa_npar(object1)
    pen2 <- .sfa_npar(object2)
  } else if (correction == "tic") {
    pen1 <- .tic_penalty(object1)
    pen2 <- .tic_penalty(object2)
  }
  lr_adj <- lr - (pen1 - pen2)
  stat <- lr_adj / (sqrt(n) * omega)
  crit <- stats::qnorm(1 - level / 2)
  p <- 2 * stats::pnorm(-abs(stat))

  nm1 <- if (is.null(object1$model_name)) "model 1" else object1$model_name
  nm2 <- if (is.null(object2$model_name)) "model 2" else object2$model_name
  decision <- if (stat > crit) {
    nm1
  } else if (stat < -crit) {
    nm2
  } else {
    "neither"
  }

  out <- list(
    statistic = stat, p.value = p, n = n,
    lr = lr, lr_adjusted = lr_adj, omega = omega,
    correction = correction, penalty = c(pen1, pen2),
    critical = crit, level = level,
    models = c(nm1, nm2), favoured = decision,
    exact_null = correction == "none"
  )
  class(out) <- "sfa_vuong"
  out
}

print.sfa_vuong <- function(x, ...) {
  cat("\nVuong test for non-nested stochastic frontier models\n")
  cat("Lai and Huang (2010), J Prod Anal 34:3-13, eq. (13)\n\n")
  cat("  model 1:      ", x$models[1], "\n", sep = "")
  cat("  model 2:      ", x$models[2], "\n", sep = "")
  cat("  observations: ", x$n, "\n", sep = "")
  cat("  correction:   ", x$correction, "\n\n", sep = "")
  cat(sprintf("  log-likelihood difference : %.4f\n", x$lr))
  if (!identical(x$correction, "none")) {
    cat(sprintf(
      "  after bias correction     : %.4f  (penalties %.2f, %.2f)\n",
      x$lr_adjusted, x$penalty[1], x$penalty[2]
    ))
  }
  cat(sprintf("  z                         : %.4f\n", x$statistic))
  cat(sprintf("  p-value (two-sided)       : %.4g\n", x$p.value))
  cat(sprintf(
    "  critical value at %.0f%%     : +/- %.4f\n\n",
    100 * x$level, x$critical
  ))
  if (identical(x$favoured, "neither")) {
    cat("  Neither model is favoured: the data does not distinguish them.\n")
  } else {
    cat("  Favoured: ", x$favoured, "\n", sep = "")
  }
  if (!x$exact_null) {
    cat("\n  NOTE: the bias-corrected statistic shifts the mean of the test.\n")
    cat("  Lai and Huang derive the N(0, 1) limit for the uncorrected\n")
    cat("  statistic only, and state that the corrected one needs further\n")
    cat("  investigation. Read this p-value as indicative, not exact.\n")
  }
  cat("\n")
  invisible(x)
}
