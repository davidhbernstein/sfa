## Distribution-free frontiers: cmad() and tfa(). Kumbhakar, Wang and
## Horncastle (2015), sections 3.3.2, 3.3.3 and 4.3.3.

cmad <- function(formula, data, inefdec = TRUE) {
  cl <- match.call()
  .df_check_flag(inefdec, "cmad")
  m <- .df_design(formula, data, "cmad")
  b <- .lad_fit(m$X, m$y)
  e <- as.numeric(m$y - m$X %*% b)
  shift <- if (inefdec) max(e) else min(e)
  coefs <- b
  coefs[["(Intercept)"]] <- b[["(Intercept)"]] + shift
  u <- if (inefdec) shift - e else e - shift
  fv <- as.numeric(m$X %*% coefs)
  structure(list(
    coefficients = coefs, lad_coefficients = b, shift = shift,
    fitted.values = fv, residuals = as.numeric(m$y) - fv,
    u_hat = u, te = exp(-u), inefdec = inefdec, method = "cmad",
    formula = formula, terms = m$terms, xlevels = m$xlevels,
    contrasts = m$contrasts, rows = m$rows, call = cl, data = data
  ), class = "dfsfa")
}

tfa <- function(formula, data, sort_by, groups = 4, inefdec = TRUE) {
  cl <- match.call()
  .df_check_flag(inefdec, "tfa")
  if (!is.numeric(groups) || length(groups) != 1L || !is.finite(groups) ||
    groups < 2 || groups != round(groups)) {
    stop("tfa(): `groups` must be a whole number of at least 2.", call. = FALSE)
  }
  if (missing(sort_by)) {
    stop("tfa(): `sort_by` has no default. Give the performance measure that ",
      "sorts firms into groups, as a column name or a one-sided formula: ",
      "output per unit of input for a production frontier, average cost for ",
      "a cost frontier.",
      call. = FALSE
    )
  }
  s <- .tfa_sort_values(sort_by, data, formula)
  m <- .df_design(formula, data, "tfa", extra = s)
  s <- m$extra
  ## Tied values share a group. Group 1 is the best: high for production, low
  ## for cost.
  r <- rank(if (inefdec) -s else s, ties.method = "average")
  g <- pmin(pmax(ceiling(groups * r / length(r)), 1L), groups)
  g <- as.integer(g)
  fit <- lapply(c(best = 1L, worst = as.integer(groups)), function(k) {
    .tfa_ols(
      m$X[g == k, , drop = FALSE], m$y[g == k],
      if (k == 1L) "best" else "worst"
    )
  })
  worst <- g == groups
  fv <- matrix(NA_real_, length(g), 2L,
    dimnames = list(NULL, c("best", "worst"))
  )
  fv[, "best"] <- m$X %*% fit$best$coef[, "par"]
  fv[, "worst"] <- m$X %*% fit$worst$coef[, "par"]
  gap <- rep(NA_real_, length(g))
  gap[worst] <- (if (inefdec) 1 else -1) * (fv[worst, 1L] - fv[worst, 2L])
  own <- ifelse(g == 1L, fv[, 1L], ifelse(worst, fv[, 2L], NA_real_))
  structure(list(
    coef_best = fit$best$coef, coef_worst = fit$worst$coef,
    sigma = c(best = fit$best$sigma, worst = fit$worst$sigma),
    group = g, groups = as.integer(groups), gap = gap,
    gap_mean = mean(gap[worst]), fitted.values = own,
    residuals = as.numeric(m$y) - own, inefdec = inefdec, method = "tfa",
    formula = formula, sort_by = sort_by, terms = m$terms,
    xlevels = m$xlevels, contrasts = m$contrasts, rows = m$rows,
    call = cl, data = data
  ), class = "dfsfa")
}

.df_check_flag <- function(inefdec, fun) {
  if (!is.logical(inefdec) || length(inefdec) != 1L || is.na(inefdec)) {
    stop(fun, "(): `inefdec` must be TRUE (production) or FALSE (cost).",
      call. = FALSE
    )
  }
}

## Response and design matrix on the complete rows.
.df_design <- function(formula, data, fun, extra = NULL) {
  if (!inherits(formula, "formula") || length(formula) != 3L) {
    stop(fun, "(): `formula` must be a two-sided formula, y ~ x1 + x2.",
      call. = FALSE
    )
  }
  if ("|" %in% all.names(formula[[3L]])) {
    stop(fun, "() has no second equation, so `formula` cannot contain `|`.",
      call. = FALSE
    )
  }
  if (!is.data.frame(data)) {
    stop(fun, "(): `data` must be a data.frame.", call. = FALSE)
  }
  data <- as.data.frame(data)
  mf <- stats::model.frame(formula, data, na.action = stats::na.pass)
  tt <- attr(mf, "terms")
  if (attr(tt, "intercept") == 0L) {
    stop(fun, "() needs an intercept.", call. = FALSE)
  }
  if (!is.null(attr(tt, "offset"))) {
    stop(fun, "() does not take an offset.", call. = FALSE)
  }
  ok <- stats::complete.cases(mf)
  if (!is.null(extra)) ok <- ok & !is.na(extra)
  y <- stats::model.response(mf)
  if (!is.numeric(y) || is.matrix(y)) {
    stop(fun, "(): the response must be a numeric vector.", call. = FALSE)
  }
  mf <- droplevels(mf[ok, , drop = FALSE])
  X <- stats::model.matrix(tt, mf)
  y <- as.numeric(y[ok])
  if (!all(is.finite(X)) || !all(is.finite(y))) {
    stop(fun, "(): the response or a regressor is infinite. Was a zero ",
      "logged?",
      call. = FALSE
    )
  }
  if (any(!ok)) {
    warning(fun, "(): dropped ", sum(!ok), " row(s) with missing values.",
      call. = FALSE
    )
  }
  if (nrow(X) <= ncol(X)) {
    stop(fun, "(): ", nrow(X), " complete rows for ", ncol(X),
      " coefficients is too few.",
      call. = FALSE
    )
  }
  .df_full_rank(X, paste0(fun, "()"))
  list(
    X = X, y = y, terms = tt, xlevels = stats::.getXlevels(tt, mf),
    contrasts = attr(X, "contrasts"), rows = which(ok), extra = extra[ok]
  )
}

.df_full_rank <- function(X, where) {
  q <- qr(X)
  if (q$rank < ncol(X)) {
    stop(where, ": collinear regressor(s): ",
      paste(colnames(X)[q$pivot[-seq_len(q$rank)]], collapse = ", "),
      ". Drop them from the formula.",
      call. = FALSE
    )
  }
  q
}

## Least absolute deviations by exchanging one interpolated observation at a
## time (Barrodale and Roberts 1973). The fit passes through ncol(X)
## observations and is optimal when every dual value is within [-1, 1].
.lad_fit <- function(X, y) {
  p <- ncol(X)
  n <- nrow(X)
  Q <- qr.Q(qr(X))
  e0 <- as.numeric(y - Q %*% crossprod(Q, y))
  ## A tiny fixed perturbation breaks ties, which could otherwise cycle.
  sdy <- max(stats::sd(y), .Machine$double.eps)
  yp <- y + 1e-9 * sdy * sin(seq_len(n)^2)
  ord <- order(abs(e0))
  h <- ord[qr(t(Q[ord, , drop = FALSE]))$pivot[seq_len(p)]]
  done <- FALSE
  for (it in seq_len(50L * (n + p))) {
    Bi <- solve(Q[h, , drop = FALSE])
    r <- as.numeric(yp - Q %*% (Bi %*% yp[h]))
    r[h] <- 0
    dual <- as.numeric(crossprod(Bi, crossprod(Q, sign(r))))
    j <- which.max(abs(dual))
    if (abs(dual[j]) <= 1 + 1e-9) {
      done <- TRUE
      break
    }
    ## Moving the j-th interpolated value by t moves the residuals by -t * z.
    z <- as.numeric(Q %*% Bi[, j]) * sign(dual[j])
    z[h] <- 0
    k <- which(r * z > 0)
    if (!length(k)) break
    k <- k[order(r[k] / z[k])]
    slope <- 1 - abs(dual[j]) + 2 * cumsum(abs(z[k]))
    h[j] <- k[which(slope >= 0)[1L]]
  }
  if (!done) {
    warning("cmad(): the median regression stopped before its optimum was ",
      "confirmed.",
      call. = FALSE
    )
  }
  b <- solve(X[h, , drop = FALSE], y[h])
  names(b) <- colnames(X)
  b
}

.tfa_sort_values <- function(sort_by, data, formula) {
  if (!is.data.frame(data)) {
    stop("tfa(): `data` must be a data.frame.", call. = FALSE)
  }
  if (is.character(sort_by) && length(sort_by) == 1L) {
    if (!sort_by %in% names(data)) {
      stop("tfa(): `sort_by` column \"", sort_by, "\" is not in `data`.",
        call. = FALSE
      )
    }
    s <- data[[sort_by]]
  } else if (inherits(sort_by, "formula") && length(sort_by) == 2L) {
    s <- eval(sort_by[[2L]], as.data.frame(data), environment(sort_by))
  } else {
    stop("tfa(): `sort_by` must be a column name or a one-sided formula, ",
      "such as ~ cost / output.",
      call. = FALSE
    )
  }
  if (!is.numeric(s) || length(s) != nrow(data)) {
    stop("tfa(): `sort_by` must give one number per row of `data`.",
      call. = FALSE
    )
  }
  as.numeric(s)
}

.tfa_ols <- function(X, y, which) {
  if (nrow(X) <= ncol(X)) {
    stop("tfa(): the ", which, " group has ", nrow(X), " observations for ",
      ncol(X), " coefficients. Use fewer `groups`.",
      call. = FALSE
    )
  }
  q <- .df_full_rank(X, paste0("tfa(), ", which, " group"))
  b <- qr.coef(q, y)
  s2 <- sum((y - X %*% b)^2) / (nrow(X) - ncol(X))
  se <- sqrt(s2 * diag(chol2inv(qr.R(q))))
  list(
    coef = cbind(par = b, st_err = se, "t-val" = b / se),
    sigma = sqrt(s2)
  )
}

.efficiency_dfsfa <- function(object, type, logDepVar, newdata, persistent) {
  if (length(logDepVar) != 1L || !is.logical(logDepVar) || is.na(logDepVar)) {
    stop("`logDepVar` must be TRUE or FALSE.", call. = FALSE)
  }
  fun <- object$method
  if (persistent) {
    stop("efficiency(component = \"persistent\"): a ", fun, "() fit has no ",
      "persistent component.",
      call. = FALSE
    )
  }
  if (identical(fun, "tfa")) {
    if (!identical(type, "group")) {
      stop("efficiency(): the thick frontier approach compares groups and ",
        "does not score firms. efficiency(fit, type = \"group\") returns ",
        "exp(-gap) for the worst group's observations; see ?tfa.",
        call. = FALSE
      )
    }
    if (!is.null(newdata)) {
      stop("efficiency(type = \"group\"): `newdata` has no group, so it ",
        "cannot be scored.",
        call. = FALSE
      )
    }
    if (logDepVar) {
      return(exp(-object$gap))
    }
    best <- object$fitted.values +
      (if (object$inefdec) 1 else -1) * object$gap
    return(.df_level_te(best, object$fitted.values, object$inefdec))
  }
  if (!is.null(type)) {
    stop("efficiency(): CMAD has no conditional distribution of u, so type = ",
      "\"", type[1L], "\" does not exist. Leave `type` out; the score is ",
      "exp(-u_hat).",
      call. = FALSE
    )
  }
  if (is.null(newdata)) {
    fv <- object$fitted.values
    y <- fv + object$residuals
  } else {
    tt <- object$terms
    mf <- stats::model.frame(tt, as.data.frame(newdata),
      na.action = stats::na.pass, xlev = object$xlevels
    )
    X <- stats::model.matrix(tt, mf, contrasts.arg = object$contrasts)
    fv <- as.numeric(X %*% object$coefficients)
    y <- as.numeric(stats::model.response(mf))
  }
  if (logDepVar) {
    return(exp(if (object$inefdec) y - fv else fv - y))
  }
  .df_level_te(fv, y, object$inefdec)
}

## Efficiency when the response is in levels: y / frontier for production,
## frontier / y for cost.
.df_level_te <- function(frontier, y, inefdec) {
  if (any(frontier <= 0 | y <= 0, na.rm = TRUE)) {
    stop("efficiency(logDepVar = FALSE): the response and the frontier must ",
      "be positive for a ratio of levels to be an efficiency.",
      call. = FALSE
    )
  }
  if (inefdec) y / frontier else frontier / y
}

print.dfsfa <- function(x, digits = 4, ...) {
  side <- if (x$inefdec) "production" else "cost"
  if (identical(x$method, "cmad")) {
    cat("\nCorrected mean absolute deviation (CMAD) ", side, " frontier\n\n",
      sep = ""
    )
    print(round(cbind(
      frontier = x$coefficients, LAD = x$lad_coefficients
    ), digits))
    cat("\nobservations: ", nobs(x), "   mean efficiency: ",
      format(round(mean(x$te), digits)), "\n",
      sep = ""
    )
    cat("No standard errors: the frontier is set by one observation.\n")
  } else {
    cat("\nThick frontier approach (TFA), ", side, "\n", sep = "")
    cat("groups: ", x$groups, "   best: n = ", sum(x$group == 1L),
      "   worst: n = ", sum(x$group == x$groups), "\n\n",
      sep = ""
    )
    print(round(cbind(
      best = x$coef_best[, "par"], worst = x$coef_worst[, "par"]
    ), digits))
    cat("\nmean gap, worst group against the best group's frontier: ",
      format(round(x$gap_mean, digits)), "\n",
      sep = ""
    )
  }
  invisible(x)
}

summary.dfsfa <- function(object, ...) {
  structure(list(fit = object), class = "summary.dfsfa")
}

print.summary.dfsfa <- function(x, digits = 4, ...) {
  f <- x$fit
  print(f, digits = digits)
  if (identical(f$method, "cmad")) {
    cat("\nEfficiency, exp(-u_hat):\n")
    print(round(summary(f$te), digits))
  } else {
    cat("\nBest group, OLS:\n")
    print(round(f$coef_best, digits))
    cat("\nWorst group, OLS:\n")
    print(round(f$coef_worst, digits))
    cat("\nThe standard errors are those of each group's regression, not of ",
      "the gap.\n",
      sep = ""
    )
    cat("\nGap over the worst group:\n")
    print(round(summary(f$gap[f$group == f$groups]), digits))
  }
  invisible(x)
}

coef.dfsfa <- function(object, ...) {
  if (identical(object$method, "cmad")) {
    return(object$coefficients)
  }
  cbind(best = object$coef_best[, "par"], worst = object$coef_worst[, "par"])
}

fitted.dfsfa <- function(object, ...) object$fitted.values

residuals.dfsfa <- function(object, ...) object$residuals

nobs.dfsfa <- function(object, ...) length(object$rows)
