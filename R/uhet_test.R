## Kim and Schmidt (2008), Journal of Econometrics 144:409-427.

## b(psi) = E[u | eps] - E[u], as an explicit function of the parameter vector,
## so its Jacobian in psi can be taken. Demeaning by the MODEL's E[u] rather
## than by the sample mean is what makes b a clean function of psi.
.ks_b_of_psi <- function(psi, Y, X, model_name, inefdec, ix) {
  ## The scales by name, the slopes by their positions in psi: a regressor may
  ## be called "sigma" too, and then only the first "sigma" is the scale.
  beta <- psi[ix]
  eps <- as.numeric(Y - X %*% beta)
  if (!isTRUE(inefdec)) eps <- -eps

  if (identical(model_name, "NHN")) {
    lam <- psi[["lambda"]]
    sg <- psi[["sigma"]]
    s2 <- sg^2
    su <- sg * lam / sqrt(1 + lam^2)
    sv <- sg / sqrt(1 + lam^2)
    mu_star <- -eps * su^2 / s2
    sig_star <- su * sv / sg
    Eu <- su * sqrt(2 / pi)
  } else {
    sv <- psi[["sigv"]]
    su <- psi[["sigu"]]
    mu_star <- -eps - sv^2 / su
    sig_star <- rep_len(sv, length(eps))
    Eu <- su
  }
  .jlms_u(mu_star, sig_star) - Eu
}

## Test whether inefficiency depends on firm characteristics.
uhet_test <- function(object, z, data = NULL) {
  if (!inherits(object, "sfareg")) {
    stop("`object` must be an \"sfareg\" fit.", call. = FALSE)
  }
  mn <- object$model_name
  ## The _Z models already let sigma_u depend on z; telling the user that the
  ## half-normal is not implemented would be wrong.
  if (mn %in% c("NHN_Z", "NE_Z")) {
    stop("uhet_test(): this fit already models sigma_u with determinants (",
      mn, "), so test them by their own coefficients in the fit. ",
      "uhet_test() is for the homoskedastic ", sub("_Z$", "", mn), " model.",
      call. = FALSE
    )
  }
  if (!mn %in% c("NHN", "NE")) {
    stop("uhet_test(): the correction is not distribution-free: it depends ",
      "on the assumed distribution of u through both the JLMS predictor and ",
      "the score. Kim and Schmidt work through the half-normal and ",
      "exponential cases, and those are what is implemented. Got model_name = ",
      dQuote(mn), ".",
      call. = FALSE
    )
  }
  ## The first-step correction treats the outer product of the scores as the
  ## information, which holds for the unweighted maximum-likelihood fit only.
  if (!is.null(object$robust) && !identical(object$robust, "mle")) {
    stop("uhet_test(): the first-step correction needs maximum-likelihood ",
      "scores, and a robust divergence fit (robust = ",
      dQuote(object$robust, FALSE), ") has none. Refit with robust = \"mle\".",
      call. = FALSE
    )
  }
  if (!is.null(object$estimator) && !identical(object$estimator, "mle")) {
    stop("uhet_test(): the first-step correction needs maximum-likelihood ",
      "scores, and this fit uses estimator = ", dQuote(object$estimator, FALSE),
      ". Refit with estimator = \"mle\".",
      call. = FALSE
    )
  }
  if (!is.null(object$call$weights)) {
    stop("uhet_test(): not available for a fit with `weights`. The ",
      "first-step correction takes the outer product of the scores as the ",
      "information matrix, which is not the curvature of a weighted ",
      "likelihood, and the auxiliary regression is unweighted. Refit without ",
      "weights.",
      call. = FALSE
    )
  }
  ## At the wrong-skew boundary b-hat is zero for every firm and the information
  ## matrix is singular (Waldman 1982): nothing to test, and the variance blows
  ## up.
  if (isTRUE(object$wrong_skew) || isTRUE(object$sigma_u_at_bound)) {
    stop("uhet_test(): this fit sits on the wrong-skew boundary, where ",
      "sigma_u is zero, every E[u | eps] is identical and the information ",
      "matrix is singular (Waldman 1982). There is no estimated inefficiency ",
      "for `z` to explain. See skewness_test().",
      call. = FALSE
    )
  }
  if (is.null(data)) data <- object[["data", exact = TRUE]]
  if (is.null(data)) {
    data <- tryCatch(eval(object$call$data, envir = parent.frame()),
      error = function(e) NULL
    )
  }
  if (is.null(data)) {
    stop("uhet_test() needs the data the model was fitted to; pass `data =`.",
      call. = FALSE
    )
  }
  data <- as.data.frame(data)

  ## Step 1 quantities.
  psi <- object$out[, "par"]
  fx <- stats::formula(Formula::Formula(object$formula), lhs = 1, rhs = 1)
  mf <- stats::model.frame(fx, data = data)
  Y <- as.numeric(stats::model.response(mf))
  X <- stats::model.matrix(fx, data = data)
  ix <- .frontier_index(colnames(X), names(psi))
  bn <- names(ix)
  if (length(bn) != ncol(X)) {
    stop("uhet_test(): could not match the design to the fitted coefficients.",
      call. = FALSE
    )
  }
  X <- X[, bn, drop = FALSE]
  ## Homoskedastic fits only: with uhet, vhet or the like the scales are
  ## determinant coefficients, and the half-normal or exponential E[u | eps]
  ## below would read the wrong parameters.
  scale_nm <- if (identical(mn, "NHN")) {
    c("lambda", "sigma")
  } else {
    c(
      "sigv",
      "sigu"
    )
  }
  if (!is.null(object$het) || length(psi) != length(scale_nm) + ncol(X) ||
    !identical(names(psi)[seq_along(scale_nm)], scale_nm)) {
    stop("uhet_test(): implemented for the homoskedastic ", mn, " model, ",
      "whose scales are ", paste(scale_nm, collapse = " and "), ". This fit ",
      "models the variances with determinants (uhet, vhet or the like), so ",
      "test them by their own coefficients in the fit instead.",
      call. = FALSE
    )
  }
  ix <- unname(ix)
  inefdec <- .sfa_inefdec(object)
  N <- length(Y)
  ## `data` has to be the data the model was FITTED to, not merely a data frame
  ## with the right columns.
  n_fit <- tryCatch(as.integer(stats::nobs(object)),
    error = function(e) NA_integer_
  )
  if (is.finite(n_fit) && n_fit != N) {
    stop("uhet_test(): `data` has ", N, " usable rows but the fit used ",
      n_fit, ". Pass the data the model was fitted to.",
      call. = FALSE
    )
  }

  ## The characteristics, with an intercept: b is demeaned in the population
  ## but not in the sample, and Kim and Schmidt's own motivation is an F test
  ## on the coefficients OTHER than the intercept.
  ## The rows of `data` the frontier used (those complete in its formula), so
  ## that z is read on the same rows when the fit dropped some for an NA.
  keep <- match(rownames(mf), rownames(as.data.frame(data)))
  Z <- if (inherits(z, "formula")) {
    zf <- stats::model.frame(z,
      data = as.data.frame(data)[keep, , drop = FALSE],
      na.action = stats::na.pass
    )
    if (anyNA(zf)) {
      stop("uhet_test(): `z` has missing values on rows the fit used.",
        call. = FALSE
      )
    }
    stats::model.matrix(z, data = zf)
  } else {
    zz <- as.matrix(z)
    if (nrow(zz) == nrow(as.data.frame(data)) && nrow(zz) != N) {
      zz <- zz[keep, ,
        drop = FALSE
      ]
    }
    if (is.null(colnames(zz))) colnames(zz) <- paste0("z", seq_len(ncol(zz)))
    cbind("(Intercept)" = 1, zz)
  }
  if (nrow(Z) != N) {
    stop("uhet_test(): `z` has ", nrow(Z), " rows but the fit has ", N, ".",
      call. = FALSE
    )
  }
  if (!"(Intercept)" %in% colnames(Z)) Z <- cbind("(Intercept)" = 1, Z)
  keep <- setdiff(colnames(Z), "(Intercept)")
  q <- length(keep)
  if (q < 1L) {
    stop("uhet_test(): `z` must contain at least one non-constant variable.",
      call. = FALSE
    )
  }

  bhat <- .ks_b_of_psi(psi, Y, X, mn, inefdec, ix)
  B <- crossprod(Z) / N
  Bi <- tryCatch(solve(B), error = function(e) NULL)
  if (is.null(Bi)) {
    stop("uhet_test(): `z` is collinear.", call. = FALSE)
  }
  gam <- as.numeric(Bi %*% (crossprod(Z, bhat) / N))
  names(gam) <- colnames(Z)

  ## The naive variance treats bhat as if it were observed.
  res <- as.numeric(bhat - Z %*% gam)
  A_naive <- crossprod(Z * res) / N

  ## The correction. G = E[z grad_psi b'], r_i = Iinv s_i with I the OPG
  ## information, and the relevant score is the FIRST-step one -- which is
  ## exactly what estfun() builds.
  S <- tryCatch(estfun.sfareg(object), error = function(e) NULL)
  if (is.null(S)) {
    stop("uhet_test(): the corrected test needs the first-step score, which ",
      "needs the fitted likelihood. Refit with keep_objective = TRUE.",
      call. = FALSE
    )
  }
  if (!identical(colnames(S), names(psi))) S <- S[, names(psi), drop = FALSE]
  Io <- crossprod(S) / N
  ## Near the boundary the OPG information is not merely singular but close
  ## enough to it that solve() succeeds and returns nonsense, so test the
  ## conditioning rather than waiting for an error.
  rc <- tryCatch(rcond(Io), error = function(e) 0)
  if (!is.finite(rc) || rc < 1e-10) {
    stop("uhet_test(): the outer-product information matrix is numerically ",
      "singular (reciprocal condition number ", format(rc, digits = 3),
      "), so the first-step correction cannot be computed. This usually means ",
      "the fit is at or near a boundary; see sfa_diagnostics().",
      call. = FALSE
    )
  }
  Ii <- solve(Io)
  R <- S %*% t(Ii) ## r_i', one row per observation

  Jb <- numDeriv::jacobian(
    function(t) .ks_b_of_psi(t, Y, X, mn, inefdec, ix),
    psi
  )
  ## G under H0: E[d b / d psi | x] is linear in the frontier design, and the
  ## fitted part keeps G free of the sample noise in z that also drives
  ## gamma-hat.
  W <- if (any(apply(X, 2, function(c) all(c == c[1])))) X else cbind(1, X)
  G <- crossprod(Z, qr.fitted(qr(W), Jb)) / N ## k x p
  U <- Z * res + R %*% t(G)
  A_corr <- crossprod(U) / N

  vc <- function(A) (Bi %*% A %*% Bi) / N
  stat <- function(V) {
    Vk <- V[keep, keep, drop = FALSE]
    Vi <- tryCatch(solve(Vk), error = function(e) NULL)
    if (is.null(Vi)) {
      return(NA_real_)
    }
    as.numeric(t(gam[keep]) %*% Vi %*% gam[keep])
  }
  Vc <- vc(A_corr)
  Vn <- vc(A_naive)
  dimnames(Vc) <- dimnames(Vn) <- list(colnames(Z), colnames(Z))
  Dc <- stat(Vc)
  Dn <- stat(Vn)

  out <- data.frame(
    test = c("two-step (corrected)", "two-step (naive)"),
    statistic = c(Dc, Dn), df = q,
    p.value = stats::pchisq(c(Dc, Dn), df = q, lower.tail = FALSE),
    stringsAsFactors = FALSE
  )
  attr(out, "gamma") <- gam[keep]
  attr(out, "se_corrected") <- .sfa_se_from_var(diag(Vc)[keep])
  attr(out, "se_naive") <- .sfa_se_from_var(diag(Vn)[keep])
  rownames(out) <- NULL
  out
}
