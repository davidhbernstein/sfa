## Kim and Schmidt (2008): the score test for a scaling sigma_u and the
## distribution-free mean test.

## Per-observation log-likelihood with sigma_u_i = sigma_u * exp(z_i'delta).
.ks_scaled_ll <- function(theta, eps_fun, Zs, mn, k) {
  eps <- eps_fun(theta[seq_len(k)])
  sv <- exp(theta[k + 1L])
  su <- exp(theta[k + 2L] + drop(Zs %*% theta[-seq_len(k + 2L)]))
  if (identical(mn, "NHN")) {
    s <- sqrt(sv^2 + su^2)
    log(2) - log(s) + stats::dnorm(eps / s, log = TRUE) +
      stats::pnorm(-eps * su / (sv * s), log.p = TRUE)
  } else {
    -log(su) + sv^2 / (2 * su^2) + eps / su +
      stats::pnorm(-eps / sv - sv / su, log.p = TRUE)
  }
}

## Frontier design, response and z on the rows the fit used.
.ks_prep <- function(object, z, data, what) {
  if (!inherits(object, "sfareg")) {
    stop("`object` must be an \"sfareg\" fit.", call. = FALSE)
  }
  if (is.null(data)) data <- object[["data", exact = TRUE]]
  if (is.null(data)) {
    stop(what, " needs the data the model was fitted to; pass `data =`.",
      call. = FALSE
    )
  }
  data <- as.data.frame(data)
  fx <- stats::formula(Formula::Formula(object$formula), lhs = 1, rhs = 1)
  mf <- stats::model.frame(fx, data = data)
  Y <- as.numeric(stats::model.response(mf))
  X <- stats::model.matrix(fx, data = data)
  keep <- match(rownames(mf), rownames(data))
  if (inherits(z, "formula")) {
    zf <- stats::model.frame(z,
      data = data[keep, , drop = FALSE], na.action = stats::na.pass
    )
    if (anyNA(zf)) {
      stop(what, ": `z` has missing values on rows the fit used.",
        call. = FALSE
      )
    }
    Z <- stats::model.matrix(z, data = zf)
  } else {
    Z <- as.matrix(z)
    if (nrow(Z) == nrow(data) && nrow(Z) != length(Y)) {
      Z <- Z[keep, , drop = FALSE]
    }
    if (is.null(colnames(Z))) colnames(Z) <- paste0("z", seq_len(ncol(Z)))
  }
  if (nrow(Z) != length(Y)) {
    stop(what, ": `z` has ", nrow(Z), " rows but the fit has ", length(Y),
      ".",
      call. = FALSE
    )
  }
  if (anyNA(Z) || !is.numeric(Z)) {
    stop(what, ": `z` must be numeric with no missing values on rows the ",
      "fit used.",
      call. = FALSE
    )
  }
  varies <- apply(Z, 2, function(c) any(c != c[1]))
  Z <- Z[, colnames(Z) != "(Intercept)" & varies, drop = FALSE]
  if (!ncol(Z)) {
    stop(what, ": `z` must contain at least one non-constant variable.",
      call. = FALSE
    )
  }
  n_fit <- tryCatch(as.integer(stats::nobs(object)),
    error = function(e) NA_integer_
  )
  if (is.finite(n_fit) && n_fit != length(Y)) {
    stop(what, ": `data` has ", length(Y), " usable rows but the fit used ",
      n_fit, ". Pass the data the model was fitted to.",
      call. = FALSE
    )
  }
  list(Y = Y, X = X, Z = Z)
}

## Score (LM) test of delta = 0 in sigma_u_i = sigma_u * exp(z_i'delta), from
## the homoskedastic fit.
uhet_lm_test <- function(object, z, data = NULL) {
  what <- "uhet_lm_test()"
  if (!inherits(object, "sfareg")) {
    stop("`object` must be an \"sfareg\" fit.", call. = FALSE)
  }
  mn <- object$model_name
  if (!mn %in% c("NHN", "NE")) {
    stop(what, ": the score test is implemented for the homoskedastic \"NE\" ",
      "(Kim and Schmidt's scaled exponential) and \"NHN\" models. Got ",
      "model_name = ", dQuote(mn), ". For \"NHN_Z\" or \"NE_Z\" test the ",
      "coefficients of the fit itself.",
      call. = FALSE
    )
  }
  if ((!is.null(object$robust) && !identical(object$robust, "mle")) ||
    (!is.null(object$estimator) && !identical(object$estimator, "mle")) ||
    !is.null(object$call$weights)) {
    stop(what, ": the score test is taken at the unweighted maximum-",
      "likelihood fit. Refit with estimator = \"mle\", robust = \"mle\" and ",
      "no weights.",
      call. = FALSE
    )
  }
  if (isTRUE(object$wrong_skew) || isTRUE(object$sigma_u_at_bound) ||
    isTRUE(object$sigma_v_at_bound)) {
    stop(what, ": this fit sits on a boundary (sigma_u or sigma_v at zero), ",
      "where the score test has no standard distribution.",
      call. = FALSE
    )
  }
  p <- .ks_prep(object, z, data, what)
  psi <- object$out[, "par"]
  ix <- .frontier_index(colnames(p$X), names(psi))
  scale_nm <- if (identical(mn, "NHN")) {
    c("lambda", "sigma")
  } else {
    c("sigv", "sigu")
  }
  if (!is.null(object$het) || length(ix) != ncol(p$X) ||
    length(psi) != length(scale_nm) + ncol(p$X) ||
    !all(scale_nm %in% names(psi))) {
    stop(what, ": implemented for the homoskedastic ", mn, " model only.",
      call. = FALSE
    )
  }
  X <- p$X[, names(ix), drop = FALSE]
  k <- ncol(X)
  if (identical(mn, "NHN")) {
    lam <- psi[["lambda"]]
    sv <- psi[["sigma"]] / sqrt(1 + lam^2)
    su <- sv * lam
  } else {
    sv <- psi[["sigv"]]
    su <- psi[["sigu"]]
  }
  sgn <- if (isTRUE(.sfa_inefdec(object))) 1 else -1
  eps_fun <- function(b) sgn * (p$Y - drop(X %*% b))
  Zs <- scale(p$Z, center = TRUE, scale = FALSE)
  theta <- c(unname(psi[unname(ix)]), log(sv), log(su), rep(0, ncol(Zs)))
  ll <- function(t) .ks_scaled_ll(t, eps_fun, Zs, mn, k)
  S <- numDeriv::jacobian(ll, theta)
  g <- colSums(S)
  H <- numDeriv::hessian(function(t) sum(ll(t)), theta)
  ## The fit has to be the restricted maximum here too, or the statistic is
  ## not a score test.
  nui <- seq_len(k + 2L)
  Hn <- tryCatch(solve(-H[nui, nui]), error = function(e) NULL)
  if (is.null(Hn) || any(!is.finite(Hn)) ||
    sqrt(abs(sum(g[nui] * drop(Hn %*% g[nui])))) > 1e-3) {
    stop(what, ": the fit is not at the maximum of the homoskedastic ",
      "likelihood (gradient too large), so the score test cannot be formed. ",
      "Check convergence.",
      call. = FALSE
    )
  }
  q <- ncol(Zs)
  lm_h <- tryCatch(sum(g * solve(-H, g)), error = function(e) NA_real_)
  lm_o <- tryCatch(sum(g * solve(crossprod(S), g)),
    error = function(e) NA_real_
  )
  out <- data.frame(
    test = c("LM (Hessian)", "LM (outer product)"),
    statistic = c(lm_h, lm_o), df = q,
    p.value = stats::pchisq(c(lm_h, lm_o), df = q, lower.tail = FALSE),
    stringsAsFactors = FALSE
  )
  attr(out, "score") <- stats::setNames(g[-nui], colnames(p$Z))
  out
}

## Distribution-free test: under the null E[u | x, z] is constant, so z has no
## coefficient in the regression of y on the frontier design and z.
uhet_nls_test <- function(object, z, data = NULL) {
  what <- "uhet_nls_test()"
  fn <- if (inherits(object, "sfareg") && is.call(object$call)) {
    deparse(object$call[[1]])
  } else {
    ""
  }
  if (!fn %in% c("sfm", "sfa::sfm")) {
    stop(what, ": implemented for cross-sectional sfm() fits. In a panel the ",
      "errors of one firm are correlated, which the robust variance here ",
      "ignores.",
      call. = FALSE
    )
  }
  p <- .ks_prep(object, z, data, what)
  if (!is.null(object$call$weights)) {
    stop(what, ": not available for a fit with `weights`.", call. = FALSE)
  }
  X <- p$X
  if (!any(apply(X, 2, function(c) all(c == c[1])))) {
    X <- cbind("(Intercept)" = 1, X)
  }
  W <- cbind(X, p$Z)
  N <- nrow(W)
  qw <- qr(W)
  if (qw$rank < ncol(W)) {
    stop(what, ": `z` is collinear with the frontier design.", call. = FALSE)
  }
  coefs <- qr.coef(qw, p$Y)
  res <- qr.resid(qw, p$Y)
  Bi <- solve(crossprod(W))
  meat <- crossprod(W * res)
  V <- Bi %*% meat %*% Bi * N / (N - ncol(W))
  iz <- ncol(X) + seq_len(ncol(p$Z))
  gz <- coefs[iz]
  stat <- tryCatch(sum(gz * solve(V[iz, iz, drop = FALSE], gz)),
    error = function(e) NA_real_
  )
  out <- data.frame(
    test = "regression on z (robust Wald)", statistic = stat,
    df = length(iz),
    p.value = stats::pchisq(stat, length(iz), lower.tail = FALSE),
    stringsAsFactors = FALSE
  )
  attr(out, "coefficients") <- stats::setNames(gz, colnames(p$Z))
  attr(out, "se") <- stats::setNames(sqrt(diag(V)[iz]), colnames(p$Z))
  out
}
