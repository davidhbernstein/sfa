## Helper: column-wise products of a matrix (replaces matrixStats::colProds)
.col_prods <- function(x) {
  x <- as.matrix(x)
  cp <- x[1, ]
  if (nrow(x) > 1) {
    for (r in 2:nrow(x)) cp <- cp * x[r, ]
  }
  cp
}


## Helper: column-wise (or vector) demeaning (replaces Jmisc::demean)
.demean <- function(x) {
  if (is.vector(x)) {
    return(x - mean(x))
  }
  apply(x, 2, function(col) col - mean(col))
}


## Helper: validate the arguments common to every exported model fitter
.validate_sfa_call <- function(formula, data, fn, n_min = 1L,
                               maxit = list(), flags = list()) {
  if (missing(formula) || !inherits(formula, "formula")) {
    stop(fn, "(): `formula` must be a formula, e.g. y ~ x1 + x2. ",
      if (missing(formula)) {
        "It was not supplied."
      } else {
        paste0(
          "Got an object of class ",
          paste(class(formula), collapse = "/"), "."
        )
      },
      call. = FALSE
    )
  }
  .reject_offset(formula, fn)
  if (missing(data) || is.null(data)) {
    stop(fn, "(): `data` must be supplied.", call. = FALSE)
  }
  if (!inherits(data, "data.frame")) {
    stop(fn, "(): `data` must be a data.frame (a tibble, data.table or ",
      "plm::pdata.frame is fine). Got an object of class ",
      paste(class(data), collapse = "/"), ".",
      call. = FALSE
    )
  }
  if (nrow(data) < n_min) {
    stop(fn, "(): `data` has ", nrow(data), " row",
      if (nrow(data) == 1L) "" else "s",
      "; at least ", n_min, " is required to fit a model.",
      call. = FALSE
    )
  }

  for (nm in names(maxit)) {
    v <- maxit[[nm]]
    if (!is.numeric(v) || length(v) != 1L || is.na(v) || v < 1) {
      stop(fn, "(): `", nm, "` must be a single positive number of iterations. ",
        "Got ", paste(utils::capture.output(utils::str(v)), collapse = " "), ".",
        call. = FALSE
      )
    }
  }
  for (nm in names(flags)) {
    v <- flags[[nm]]
    if (!is.logical(v) || length(v) != 1L || is.na(v)) {
      stop(fn, "(): `", nm, "` must be TRUE or FALSE. Got ",
        paste(utils::capture.output(utils::str(v)), collapse = " "), ".",
        call. = FALSE
      )
    }
  }
  invisible(TRUE)
}


## Helpers: leave the caller's random number stream as we found it
## Inverse error function, as pracma::erfinv computes it, so draws are unchanged
## without the dependency. Arguments outside [-1, 1] are NA.
.erfinv <- function(y) {
  y[abs(y) > 1] <- NA
  sqrt(stats::qchisq(abs(y), 1) / 2) * sign(y)
}

## Moore-Penrose pseudo-inverse of a real matrix, as MASS::ginv computes it.
.ginv <- function(X, tol = sqrt(.Machine$double.eps)) {
  if (!is.matrix(X)) X <- as.matrix(X)
  Xsvd <- svd(X)
  Positive <- Xsvd$d > max(tol * Xsvd$d[1L], 0)
  if (all(Positive)) {
    Xsvd$v %*% (1 / Xsvd$d * t(Xsvd$u))
  } else if (!any(Positive)) {
    array(0, dim(X)[2L:1L])
  } else {
    Xsvd$v[, Positive, drop = FALSE] %*% ((1 / Xsvd$d[Positive]) * t(Xsvd$u[, Positive, drop = FALSE]))
  }
}

## sqrt() of a variance estimate, with a NEGATIVE estimate reported as NA.
## pmax(v, 0) reported it as 0 -- an infinitely precise estimate (A64).
.sfa_se_from_var <- function(v) {
  v[!is.finite(v) | v < 0] <- NA_real_
  sqrt(v)
}

## No Hessian to invert: absent, non-finite (a skipped stage's all-NA
## placeholder) or all zero (an adopted corner). A single zero ENTRY is not
## this -- a scale flat at its bound has exact zero cross-derivatives (A76).
.hessian_unusable <- function(h) {
  is.null(h) || !is.matrix(h) || !all(is.finite(h)) || all(h == 0)
}

## Coordinates within optim()'s Hessian stencil of a finite lower bound:
## optimHess() steps ndeps = 1e-3 twice, so its differences reach 2e-3 below.
.hessian_stencil_at_bound <- function(par, lower, ndeps = 1e-3) {
  if (length(lower) != length(par)) return(rep(FALSE, length(par)))
  is.finite(lower) & (par - lower) <= 2 * ndeps
}

## Why a reported standard error is missing, in the fit's own names. An
## indefinite Hessian puts negative entries on the inverse diagonal (A53).
.se_missing_report <- function(se, nms, hessian = NULL, label = "") {
  bad <- which(!is.finite(se))
  if (!length(bad)) {
    return(NULL)
  }
  if (length(nms) != length(se)) nms <- paste0("[", seq_along(se), "]")
  ev <- if (is.matrix(hessian) && all(is.finite(hessian))) {
    tryCatch(eigen(hessian, symmetric = TRUE, only.values = TRUE)$values,
      error = function(e) NULL
    )
  } else {
    NULL
  }
  info <- list(
    parameters = nms[bad], n_missing = length(bad), n_par = length(se),
    min_eigenvalue = if (is.null(ev)) NA_real_ else min(ev),
    max_eigenvalue = if (is.null(ev)) NA_real_ else max(ev),
    indefinite = if (is.null(ev)) NA else any(ev < 0)
  )
  ## The conditioning, when it could be read, and otherwise nothing: a claim
  ## about eigenvalues that were never computed is worse than silence.
  cond <- if (isTRUE(info$indefinite)) {
    paste0(
      " The Hessian at the reported point is not positive definite (its ",
      "smallest eigenvalue is ", signif(info$min_eigenvalue, 3), " against a ",
      "largest of ", signif(info$max_eigenvalue, 3), "), so the estimated ",
      "variance of those parameters is negative and no standard error exists ",
      "for them there."
    )
  } else if (is.null(ev)) {
    paste0(
      " The Hessian could not be read, so the estimated variance of those ",
      "parameters is unavailable rather than merely imprecise."
    )
  } else {
    paste0(
      " The Hessian's smallest eigenvalue is ", signif(info$min_eigenvalue, 3),
      " against a largest of ", signif(info$max_eigenvalue, 3), ", so it is ",
      "positive definite but close enough to singular that inverting it lost ",
      "those entries."
    )
  }
  ## tt_boundary_report() refits two-tier fits only; elsewhere point to
  ## sfa_diagnostics(), which reads the Hessian of any sfareg fit.
  boundary_hint <- if (startsWith(label, "ttsfm(")) {
    "For a scale that has collapsed onto its lower bound see tt_boundary_report(). "
  } else {
    "sfa_diagnostics() shows which parameters the Hessian fails to identify. "
  }
  info$message <- paste0(
    label, "no standard error could be computed for ",
    paste(info$parameters, collapse = ", "), " (", info$n_missing, " of ",
    info$n_par, " parameters).", cond,
    " This is either a point that is not a maximum or a boundary solution, ",
    "where the Hessian in the full parameter space need not be positive ",
    "definite; the two readings differ and are not distinguished by this ",
    "check. The standard errors that ARE reported are conditional on this ",
    "point. ", boundary_hint, "For a covariance that needs no Hessian, refit ",
    "with keep_objective = TRUE and use vcov(type = \"bhhh\"). Inspect ",
    "$se_unresolved."
  )
  info
}

## log(phi(z) - z * Phi(-z)), the normal-Rayleigh density's one-sided factor.
## Direct below z = 3; above, the two terms cancel, so use the continued
## fraction for the Mills ratio (see notes/code_history/matrix_utils.md, A26).
.log_nr_g <- function(z, K = 80L) {
  z <- as.numeric(z)
  out <- rep(NA_real_, length(z))
  lo <- !is.na(z) & z < 3
  hi <- !is.na(z) & z >= 3
  if (any(lo)) out[lo] <- log(stats::dnorm(z[lo]) - z[lo] * stats::pnorm(-z[lo]))
  if (any(hi)) {
    zz <- z[hi]
    t <- zz
    for (k in K:2) t <- zz + k / t
    D <- 1 / t
    out[hi] <- stats::dnorm(zz, log = TRUE) + log(D) - log(zz + D)
  }
  out
}

.rng_snapshot <- function() {
  if (exists(".Random.seed", envir = globalenv(), inherits = FALSE)) {
    get(".Random.seed", envir = globalenv(), inherits = FALSE)
  } else {
    NULL
  }
}

.rng_restore <- function(state) {
  if (is.null(state)) {
    ## There was no stream before we seeded; leave none behind.
    if (exists(".Random.seed", envir = globalenv(), inherits = FALSE)) {
      rm(".Random.seed", envir = globalenv())
    }
  } else {
    assign(".Random.seed", state, envir = globalenv())
  }
  invisible(NULL)
}


## Helper: physicists' Gauss-Hermite quadrature nodes/weights
.gauss_hermite_nodes <- function(n = 64L) {
  n <- as.integer(n)
  if (n < 5L) stop("n must be at least 5.", call. = FALSE)
  i <- seq_len(n - 1L)
  J <- matrix(0, n, n)
  off <- sqrt(i / 2)
  J[cbind(i, i + 1L)] <- off
  J[cbind(i + 1L, i)] <- off
  eg <- eigen(J, symmetric = TRUE)
  nodes <- eg$values
  weights <- sqrt(pi) * (eg$vectors[1L, ]^2)
  ord <- order(nodes)
  list(nodes = nodes[ord], weights = weights[ord])
}


## Helper: Gauss-Legendre quadrature nodes/weights on (0, 1)
## Gauss-Legendre nodes and weights on (0, 1), MEMOISED on n.
##
## The rule depends on nothing but n, and building it is an eigendecomposition
## of an n x n matrix -- which numDeriv, differencing a quadrature-based moment
## function, would otherwise repeat hundreds of times per call. Caching also
## keeps eigen() out of forked workers: on macOS the threaded BLAS is not
## fork-safe and mclapply() segfaulted inside eigen() before this was added.
.GL_CACHE <- new.env(parent = emptyenv())

.gauss_legendre_01 <- function(n = 64L) {
  n <- as.integer(n)
  if (n < 5L) stop("n must be at least 5.", call. = FALSE)
  key <- as.character(n)
  hit <- .GL_CACHE[[key]]
  if (!is.null(hit)) {
    return(hit)
  }
  i <- seq_len(n - 1L)
  J <- matrix(0, n, n)
  off <- i / sqrt(4 * i^2 - 1)
  J[cbind(i, i + 1L)] <- off
  J[cbind(i + 1L, i)] <- off
  eg <- eigen(J, symmetric = TRUE)
  ord <- order(eg$values)
  out <- list(
    nodes = (eg$values[ord] + 1) / 2,
    weights = eg$vectors[1L, ord]^2
  )
  assign(key, out, envir = .GL_CACHE)
  out
}


## Helper: Student-t--half-normal (tHN) composed-error density
.thn_m_for <- function(lambda) {
  ## The optimizer WILL visit sigma_v -> 0, so lambda arrives as Inf or NaN.
  lambda <- suppressWarnings(as.numeric(lambda))
  if (!is.finite(lambda) || lambda < 1) lambda <- 1
  lambda <- min(lambda, 200)
  max(96L, min(4096L, as.integer(64 * ceiling(24 * lambda / 64))))
}

.thn_nodes <- local({
  cache <- list()
  function(m = 96L, s_max = 8) {
    key <- paste(m, s_max, sep = "_")
    if (is.null(cache[[key]])) {
      gl <- .gauss_legendre_01(m)
      ## .gauss_legendre_01() weights sum to 1 on (0,1); rescale to [0, s_max].
      cache[[key]] <<- list(s = s_max * gl$nodes, w = s_max * gl$weights)
    }
    cache[[key]]
  }
})

## Returns the quadrature pieces shared by the density and the efficiency
## predictor.
.thn_parts <- function(e, sigma_v, sigma_u, nu) {
  nd <- .thn_nodes(.thn_m_for(sigma_u / sigma_v))
  s <- nd$s
  ## The t density is written out rather than calling dt() on the whole
  ## observations-by-nodes matrix.
  x <- outer(as.numeric(e), sigma_u * s, "+") / sigma_v
  kc <- exp(lgamma((nu + 1) / 2) - lgamma(nu / 2)) / (sqrt(nu * pi) * sigma_v)
  list(
    fv = kc * exp(-((nu + 1) / 2) * log1p(x * x / nu)),
    wu = nd$w * sqrt(2 / pi) * exp(-s^2 / 2),
    s = s
  )
}

## Largest lambda = sigma_u/sigma_v the quadrature is validated at.
.THN_LAMBDA_MAX <- 170

.log_d_thn <- function(e, sigma_v, sigma_u, nu) {
  n <- length(e)
  lam <- suppressWarnings(sigma_u / sigma_v)
  if (!is.finite(lam) || lam > .THN_LAMBDA_MAX) {
    return(rep(-1e6, n))
  }
  p <- .thn_parts(e, sigma_v, sigma_u, nu)
  log(pmax(as.numeric(p$fv %*% p$wu), .Machine$double.xmin))
}

## E[exp(-u)|e] and E[u|e] by the same node set -- numerator and denominator
## share it, so the Bayes rule is exact up to the quadrature error above.
.thn_eff <- function(e, sigma_v, sigma_u, nu) {
  p <- .thn_parts(e, sigma_v, sigma_u, nu)
  den <- pmax(as.numeric(p$fv %*% p$wu), .Machine$double.xmin)
  u <- sigma_u * p$s
  list(
    exp_u_hat = pmin(pmax(as.numeric(p$fv %*% (p$wu * exp(-u))) / den, 0), 1),
    u_hat = pmax(as.numeric(p$fv %*% (p$wu * u)) / den, 0)
  )
}


## Helper: log MVN CDF for the rank-one/equicorrelated covariance Sigma = I_T
## + c*11' (replaces mnormt::pmnorm() for this special case)
.log_mvn_cdf_rank1 <- function(upper, c, gh) {
  upper <- as.numeric(upper)
  if (length(upper) == 0L) {
    return(0)
  }
  if (c < 1e-14) {
    return(sum(pnorm(upper, log.p = TRUE)))
  }

  sc <- sqrt(c)
  s_nodes <- sqrt(2) * gh$nodes
  log_terms <- numeric(length(s_nodes))
  for (r in seq_along(s_nodes)) {
    log_terms[r] <- log(gh$weights[r]) + sum(pnorm(upper - sc * s_nodes[r], log.p = TRUE))
  }
  m <- max(log_terms)
  (m + log(sum(exp(log_terms - m)))) - 0.5 * log(pi)
}


## Helper: log density of the within-transformed disturbance vector for
## psfm()'s TFE model (replaces mnormt::dmnorm() for this special case)
.log_within_mvn_density <- function(eps_star, sigma2) {
  m <- length(eps_star)
  q <- sum(eps_star^2) + sum(eps_star)^2
  -0.5 * m * log(2 * pi) - 0.5 * m * log(sigma2) + 0.5 * log(m + 1) - q / (2 * sigma2)
}


## Helper: cross-sectional intercept-only normal-half-normal (Aigner, Lovell &
## Schmidt 1977) MLE, with Hessian-based standard errors.
.fit_nhn_intercept <- function(y, inefdec_n = 1, maxit.bobyqa = 200, maxit.psoptim = 20,
                               maxit.optim = 100, PSopt = FALSE, verbose = FALSE) {
  like_fn <- function(x) {
    sigma_v <- x[1]
    sigma_u <- x[2]
    intercept <- x[3]
    if (!is.finite(sigma_v) || !is.finite(sigma_u) || sigma_v <= 0 || sigma_u <= 0) {
      return(1e12)
    }
    eps <- inefdec_n * (y - intercept)
    sigmaSq <- sigma_v * sigma_v + sigma_u * sigma_u
    z <- -sigma_u * eps / (sigma_v * sqrt(sigmaSq))
    ll <- log(2) - 0.5 * log(2 * pi) - 0.5 * log(sigmaSq) - (eps * eps) / (2 * sigmaSq) + pnorm(z, log.p = TRUE)
    -sum(ll[is.finite(ll)])
  }
  ## A constant y (all-zero firm effects from a boundary random-effects fit)
  ## gave bobyqa a zero trust region and an error (gap A24).
  s0 <- sd(y) / sqrt(2)
  if (!is.finite(s0) || s0 < 1e-6) s0 <- 1e-3 * max(1, abs(mean(y)))
  start_v <- c(s0, s0, mean(y))
  lower_v <- c(.SFA_CONSTANTS$MIN_POSITIVE, .SFA_CONSTANTS$MIN_POSITIVE, -Inf)

  Opt.Bobyqa <- opt.bobyqa(
    fn = like_fn, start_v = start_v, lower.bobyqa = lower_v,
    maxit.bobyqa = maxit.bobyqa, bob.TF = TRUE, verbose = verbose
  )
  start_v <- Opt.Bobyqa$start_v

  differ <- 2
  Opt.Psoptim <- opt.psoptim(
    fn = like_fn, start_v, lower.psoptim = c(lower_v[1:2], start_v[3] - differ),
    upper.psoptim = c(start_v[1:2] + differ, start_v[3] + differ),
    maxit.psoptim = maxit.psoptim, psopt.TF = PSopt, verbose = verbose
  )
  start_v <- Opt.Psoptim$start_v

  Opt.Optim <- opt.optim(
    fn = like_fn, start_v = start_v, lower.optim = lower_v, upper.optim = rep(Inf, 3),
    maxit.optim = maxit.optim, opt.TF = TRUE, method = "L-BFGS-B", optHessian = TRUE, verbose = verbose
  )
  opt <- Opt.Optim$opt
  list(par = opt$par, hessian = opt$hessian, value = opt$value)
}


## Helper: time-decay pattern B_it for psfm()'s error-components-frontier
## models (PL80/BC92/K1990/K1990modified), y_it = x_it'beta + v_it - B_it*u_i.
.build_Bit <- function(model_name, t_i, Tref = NA_real_, decay_par = numeric(0)) {
  switch(model_name,
    "PL80" = rep(1, length(t_i)),
    "BC92" = exp(-decay_par[1] * (t_i - Tref)),
    "K1990" = 1 / (1 + exp(decay_par[1] * t_i + decay_par[2] * t_i^2)),
    "K1990modified" = {
      Ti_own <- max(t_i)
      1 + decay_par[1] * (t_i - Ti_own) + decay_par[2] * (t_i - Ti_own)^2
    },
    stop("Unknown decay model_name: ", model_name, call. = FALSE)
  )
}


## Helper: pre-estimation collinearity diagnostic for panel models.
.check_collinearity <- function(formula, data, individual, tol = 1e-8) {
  vars_needed <- intersect(unique(c(all.vars(formula), individual)), names(data))
  df_est <- data[stats::complete.cases(as.data.frame(data)[, vars_needed, drop = FALSE]), ,
    drop = FALSE
  ]

  X <- tryCatch(stats::model.matrix(formula, data = df_est), error = function(e) NULL)
  if (is.null(X) || !ncol(X)) {
    return(NULL)
  }

  qx <- qr(X, tol = tol)
  pooled_drop <- if (qx$rank < ncol(X)) colnames(X)[qx$pivot[(qx$rank + 1L):ncol(X)]] else character(0)

  ## Between-individual means of each column -- the design plm's
  ## error-components step actually inverts.
  idv <- as.character(df_est[[individual]])
  if (length(idv) != nrow(X)) {
    return(NULL)
  }
  Z <- rowsum(as.data.frame(X), group = idv, reorder = FALSE)
  Z <- as.matrix(Z / as.numeric(table(idv)[rownames(Z)]))

  qz <- qr(Z, tol = tol)
  between_drop <- if (qz$rank < ncol(Z)) colnames(Z)[qz$pivot[(qz$rank + 1L):ncol(Z)]] else character(0)

  list(
    pooled_rank = qx$rank, pooled_cols = ncol(X), pooled_drop = pooled_drop,
    between_rank = qz$rank, between_cols = ncol(Z), between_drop = between_drop,
    between_condition_number = tryCatch(kappa(Z), error = function(e) NA_real_)
  )
}

## Human-readable rendering of the above, used by psfm()'s error/warning.
.collinearity_message <- function(chk, action) {
  paste0(
    "Collinearity detected in the random-effects starting-value regression ",
    "used to initialize this model.\n",
    "  The requested frontier design matrix has ", chk$pooled_cols,
    " columns (rank ", chk$pooled_rank, ").\n",
    "  The between-individual starting-value matrix has ", chk$between_cols,
    " columns but rank ", chk$between_rank,
    if (is.finite(chk$between_condition_number)) {
      paste0(" (condition number ", format(chk$between_condition_number, digits = 3), ")")
    } else {
      ""
    },
    ".\n",
    "  Linearly dependent in the starting-value step: ",
    paste(chk$between_drop, collapse = ", "), "\n",
    switch(action,
      "error" = paste0(
        "  Estimation stopped (collinear_action = \"error\"). Options: simplify the\n",
        "  time controls (e.g. broader period groups or a time trend), supply\n",
        "  start_val manually, or use collinear_action = \"start_only\" to keep the\n",
        "  requested formula and drop these columns from initialization only."
      ),
      "warn_drop" = paste0(
        "  These columns were dropped from the model (collinear_action = \"warn_drop\")."
      ),
      "warn_drop_partial" = paste0(
        "  collinear_action = \"warn_drop\" could not remove these: they are some\n",
        "  (not all) of the columns of a single factor term, and a formula can only\n",
        "  drop the term whole, which would discard identified columns too.\n",
        "  They were therefore kept in the likelihood and dropped from the\n",
        "  starting-value regression only. To remove them from the model, replace\n",
        "  the factor with explicit dummies for the periods you want, or use\n",
        "  broader period groups / a time trend."
      ),
      "start_only" = paste0(
        "  The likelihood is still estimated using the requested formula; these\n",
        "  columns were dropped only from the starting-value regression, and their\n",
        "  starting values were taken from a pooled OLS fit."
      )
    )
  )
}


## Map offending MODEL-MATRIX column names back to the FORMULA TERMS that
## produced them.
.terms_for_columns <- function(formula, data, cols) {
  if (!length(cols)) {
    return(character(0))
  }
  X <- tryCatch(stats::model.matrix(formula, data = data), error = function(e) NULL)
  if (is.null(X)) {
    return(character(0))
  }
  asg <- attr(X, "assign")
  tl <- attr(stats::terms(formula), "term.labels")
  if (is.null(asg) || !length(tl)) {
    return(character(0))
  }
  hit <- match(cols, colnames(X))
  hit <- hit[!is.na(hit)]
  if (!length(hit)) {
    return(character(0))
  }
  out <- character(0)
  for (k in unique(asg[hit])) {
    if (k == 0L) next ## intercept, never dropped here
    cols_k <- which(asg == k)
    if (all(cols_k %in% hit)) out <- c(out, tl[k])
  }
  out
}

## Re-expand a reduced starting-value coefficient vector to the full set of
## requested regressors.
.expand_start_beta <- function(beta_raw, x_vars_vec, formula, data) {
  if (is.null(x_vars_vec) || !length(x_vars_vec)) {
    return(beta_raw)
  }
  out <- stats::setNames(rep(NA_real_, length(x_vars_vec)), x_vars_vec)
  common <- intersect(names(beta_raw), x_vars_vec)
  out[common] <- beta_raw[common]
  if (anyNA(out)) {
    pooled <- tryCatch(stats::coef(stats::lm(formula, data = as.data.frame(data))),
      error = function(e) NULL
    )
    miss <- names(out)[is.na(out)]
    if (!is.null(pooled)) {
      got <- intersect(miss, names(pooled))
      out[got] <- pooled[got]
    }
    out[is.na(out)] <- 0
  }
  out
}


## Helper: coerce user data into the panel form psfm() needs.
.as_panel_data <- function(data, individual, time = NULL) {
  if (missing(individual) || is.null(individual)) {
    stop("psfm() needs `individual`: the name of the column identifying each ",
      "cross-sectional unit (firm, region, ...).",
      call. = FALSE
    )
  }

  is_indexed <- inherits(data, "pdata.frame")
  if (!is_indexed) data <- as.data.frame(data)

  if (!(is.character(individual) && length(individual) == 1L)) {
    stop("`individual` must be a single column name given as a character string.",
      call. = FALSE
    )
  }
  if (!(individual %in% names(data))) {
    stop("`individual` column '", individual, "' was not found in `data`. ",
      "Available columns: ", paste(names(data), collapse = ", "),
      call. = FALSE
    )
  }

  has_time <- !is.null(time) && !identical(time, FALSE)
  if (has_time) {
    if (!(is.character(time) && length(time) == 1L)) {
      stop("`time` must be a single column name given as a character string.",
        call. = FALSE
      )
    }
    if (!(time %in% names(data))) {
      stop("`time` column '", time, "' was not found in `data`. ",
        "Available columns: ", paste(names(data), collapse = ", "),
        call. = FALSE
      )
    }
  }

  ## Already indexed: the names are checked above, the data left alone.
  if (is_indexed) {
    return(data)
  }

  ## Sort numerically where the column is numeric, so that period 10 follows
  ## period 9 rather than period 1.
  .norm_index <- function(v) {
    if (is.factor(v)) v <- as.character(v)
    if (is.numeric(v)) {
      return(factor(v, levels = sort(unique(v))))
    }
    num <- suppressWarnings(as.numeric(v))
    if (!anyNA(num)) {
      return(factor(v, levels = as.character(sort(unique(num)))))
    }
    factor(v)
  }

  data[[individual]] <- .norm_index(data[[individual]])
  if (has_time) data[[time]] <- .norm_index(data[[time]])

  idx <- if (has_time) c(individual, time) else individual
  out <- tryCatch(plm::pdata.frame(data, index = idx),
    error = function(e) {
      stop("Could not construct a panel index from `individual`='",
        individual,
        if (has_time) paste0("' and `time`='", time) else "",
        "': ", conditionMessage(e),
        ". Check for duplicate individual-time pairs.",
        call. = FALSE
      )
    }
  )
  ## pdata.frame() sorts by the index, and every per-row result follows it.
  same <- function(v) identical(as.character(out[[v]]), as.character(data[[v]]))
  if (nrow(out) == nrow(data) && !(same(individual) && (!has_time || same(time)))) {
    message("psfm(): the rows were sorted by `", individual, "`",
      if (has_time) paste0(" and `", time, "`") else "",
      ". Efficiency scores and residuals follow the rows of $data on the fit, ",
      "not the order of the data supplied."
    )
  }
  out
}


## Helper: analytic gradient of the normal/half-normal negative summed
## log-likelihood, in sfm()'s own (lambda, sigma, beta) parameterization.
.grad_nhn <- function(x, Y, data_i_vars, inefdec_n = 1, wts = NULL) {
  lam <- x[1]
  sig <- x[2]
  beta <- x[-c(1, 2)]
  if (!is.finite(lam) || !is.finite(sig) || lam <= 0 || sig <= 0) {
    return(rep(0, length(x)))
  }
  Xm <- as.matrix(data_i_vars)
  eps <- as.numeric(inefdec_n * (Y - Xm %*% beta))
  a <- eps / sig
  b <- -lam * a
  m <- exp(dnorm(b, log = TRUE) - pnorm(b, log.p = TRUE))
  w <- if (is.null(wts)) 1 else wts
  g <- c(
    sum(w * a * m),
    -sum(w * (a^2 - 1 + lam * a * m) / sig),
    -colSums((inefdec_n * Xm / sig) * (w * (a + lam * m)))
  )
  g[!is.finite(g)] <- 0
  g
}


## Helper: conditional inefficiency predictors.
.log_pnorm_diff <- function(a, b) {
  use_upper <- (a + b) > 0
  la <- ifelse(use_upper, pnorm(-b, log.p = TRUE), pnorm(a, log.p = TRUE))
  lb <- ifelse(use_upper, pnorm(-a, log.p = TRUE), pnorm(b, log.p = TRUE))
  lb + log(-expm1(pmin(la - lb, -.Machine$double.eps)))
}

## Draws for simulated maximum likelihood.
.sml_draws <- function(n_units, n_draws, dim = 1L,
                       sim_type = c("halton", "sobol", "torus", "uniform"),
                       antithetics = FALSE,
                       burn = .SFA_CONSTANTS$HALTON_DISCARD,
                       scrambling = 0L, prime = NULL, seed = NULL,
                       clamp = 1e-6) {
  sim_type <- match.arg(sim_type)
  ## Checked before coercion: as.integer(NULL) is integer(0) and
  ## as.integer(NA) is NA.
  for (nm in c("n_units", "n_draws", "dim")) {
    v <- get(nm)
    if (is.null(v) || length(v) != 1L || !is.numeric(v) || !is.finite(v)) {
      stop("`", nm, "` must be a single positive number.", call. = FALSE)
    }
  }
  n_units <- as.integer(n_units)
  n_draws <- as.integer(n_draws)
  dim <- as.integer(dim)
  if (n_units < 1L || n_draws < 1L || dim < 1L) {
    stop("`n_units`, `n_draws` and `dim` must all be at least 1.", call. = FALSE)
  }

  ## Antithetics halve the number of INDEPENDENT draws needed: take n_base and
  ## mirror them.
  n_base <- if (antithetics) as.integer(ceiling(n_draws / 2)) else n_draws
  n_need <- n_units * n_base

  if (!is.null(seed)) {
    .st <- .rng_snapshot()
    on.exit(.rng_restore(.st), add = TRUE)
    set.seed(seed)
  }

  raw <- switch(sim_type,
    "halton"  = randtoolbox::halton(n_need + burn, dim = dim, start = 1, normal = FALSE),
    "sobol"   = randtoolbox::sobol(n_need + burn, dim = dim, scrambling = scrambling,
                                   seed = if (is.null(seed)) 4711L else as.integer(seed),
                                   normal = FALSE, init = TRUE),
    "torus"   = if (is.null(prime)) {
                  randtoolbox::torus(n_need + burn, dim = dim, normal = FALSE)
                } else {
                  randtoolbox::torus(n_need + burn, dim = dim, prime = prime, normal = FALSE)
                },
    "uniform" = matrix(stats::runif((n_need + burn) * dim), ncol = dim)
  )
  raw <- matrix(as.numeric(raw), ncol = dim)
  if (burn > 0L && nrow(raw) > burn) raw <- raw[-seq_len(burn), , drop = FALSE]
  raw <- raw[seq_len(n_need), , drop = FALSE]

  ## RANDOMIZE BY SHIFTING, for the deterministic sequences.
  ##
  ## halton() and torus() ignore set.seed() entirely -- they are fixed lattices
  ## -- so before this, passing `seed` with the default sim_type did precisely
  ## nothing while looking as though it controlled the draws. Worse, it left
  ## the cross-sectional simulated-ML models with UNrandomized draws, so the
  ## asymptotic theory for simulation-based estimators (which assumes random
  ## draws) was formally unjustified for them, even though the panel path had
  ## been randomized since 1.2.0 by .gtre_halton_draws().
  ##
  ## A shift mod 1 rather than a permutation: it preserves the lattice
  ## structure the sequence exists for, which is Train's (9.3.4) recommended
  ## randomization and exactly what the panel path already does. With seed
  ## NULL nothing shifts, so the default draws are unchanged.
  ## No snapshot/restore here: the `seed` block above already took one and
  ## registered its on.exit. A second pair would run AFTER that one and restore
  ## the post-set.seed(seed) state instead of the caller's, quietly leaking the
  ## seed into the caller's stream -- which is what a first attempt at this did.
  if (!is.null(seed) && sim_type %in% c("halton", "torus")) {
    set.seed(seed)
    sh <- stats::runif(dim)
    for (d in seq_len(dim)) raw[, d] <- (raw[, d] + sh[d]) %% 1
  }

  lapply(seq_len(dim), function(d) {
    ## byrow = TRUE is essential, not cosmetic: filling column-major hands
    ## unit i the stride-n subsequence of a van der Corput sequence.
    M <- matrix(raw[, d], nrow = n_units, ncol = n_base, byrow = TRUE)
    if (antithetics) {
      M <- cbind(M, 1 - M)[, seq_len(n_draws), drop = FALSE]
    }
    ## Clamped away from 0 and 1: the callers apply qnorm() or -log1p(-u), and
    ## an exact endpoint sends those to +/-Inf and kills the optimizer.
    pmin(pmax(M, clamp), 1 - clamp)
  })
}


.te_battese_coelli <- function(mu_star, sigma_star) {
  sigma_star <- pmax(sigma_star, .SFA_CONSTANTS$MIN_POSITIVE)
  z <- mu_star / sigma_star
  out <- exp(-mu_star + 0.5 * sigma_star^2 +
    pnorm(z - sigma_star, log.p = TRUE) - pnorm(z, log.p = TRUE))
  pmin(pmax(out, 0), 1)
}


## G2/I3: seed a hard model from a simpler one already fitted.
##
## Matching is BY PARAMETER NAME, not by position. Position would be actively
## dangerous here: `NHN` reports (lambda, sigma) where `NE` reports
## (sigv, sigu), so a positional copy would slide a variance ratio into a
## standard deviation and produce a confidently wrong start. By name, the two
## documented idioms both work -- NE -> NG shares sigv/sigu, NHN -> NTN shares
## lambda/sigma -- and a pair that shares nothing but the betas carries only
## the betas, which is the honest answer rather than a silent misalignment.
##
## Anything not matched keeps the start the package computed for it.
.start_from <- function(start_v, out, from, model_name, quiet = FALSE) {
  if (!inherits(from, "sfareg")) {
    stop("`start_from` must be a fitted \"sfareg\" object.", call. = FALSE)
  }
  tgt <- colnames(out)
  src <- from$out
  if (is.null(tgt) || length(tgt) != length(start_v) ||
      is.null(src) || is.null(rownames(src)) || !("par" %in% colnames(src))) {
    warning("start_from: could not read parameter names from one of the two ",
      "fits, so the supplied fit was ignored and the default starting values ",
      "were used.", call. = FALSE)
    return(start_v)
  }

  vals <- stats::setNames(as.numeric(src[, "par"]), rownames(src))
  vals <- vals[is.finite(vals)]
  hit <- intersect(tgt, names(vals))

  if (!length(hit)) {
    warning("start_from: the fitted ", from$model_name, " model shares no ",
      "parameter NAMES with ", model_name, " (", paste(tgt, collapse = ", "),
      "), so nothing could be carried over and the default starting values ",
      "were used.", call. = FALSE)
    return(start_v)
  }
  start_v[match(hit, tgt)] <- vals[hit]
  if (!quiet) {
    message("start_from: carried ", length(hit), " of ", length(tgt),
      " starting values from the ", from$model_name, " fit (",
      paste(hit, collapse = ", "), ").")
  }
  start_v
}

.jlms_u <- function(mu_star, sigma_star) {
  sigma_star <- pmax(sigma_star, .SFA_CONSTANTS$MIN_POSITIVE)
  z <- mu_star / sigma_star
  pmax(mu_star + sigma_star * exp(dnorm(z, log = TRUE) - pnorm(z, log.p = TRUE)), 0)
}


## Helper: the composed density of normal noise and a one-sided inefficiency,
## by multiple importance sampling. Half the draws come from the noise and half
## from the inefficiency, each weighted by the balance heuristic, so the
## estimate stays accurate whichever of the two densities is the narrower.
.sml_mis <- function(eps, sigma_v, FiMat, ldens, qdens) {
  m <- ncol(FiMat) %/% 2L
  e_v <- as.numeric(eps)
  n <- length(e_v)
  ## Kept in logs: p_hi underflows for a very efficient unit.
  lp_hi <- pnorm(e_v / sigma_v, lower.tail = FALSE, log.p = TRUE)
  Tm <- qnorm(lp_hi + log1p(-FiMat[, seq_len(m), drop = FALSE]),
    lower.tail = FALSE, log.p = TRUE
  )
  u <- cbind(sigma_v * Tm - e_v, qdens(FiMat[, m + seq_len(m), drop = FALSE]))
  ## A non-finite draw is given zero weight rather than aborting, so the
  ## efficiency predictor can always be formed; `ok` lets the likelihood steer
  ## the optimizer away from the region instead.
  ok_u <- all(is.finite(u))

  ## Balance-heuristic weight for equal counts from the two proposals. With
  ## a = log of the noise kernel and b = log p_hi + log f_u, the algebra
  ## collapses to a + b - logsumexp(a, b) -- one exp and one log1p per draw.
  zz <- (e_v + u) / sigma_v
  a <- -0.5 * zz * zz - .SFA_CONSTANTS$LOG_SQRT_2PI - log(sigma_v)
  b <- lp_hi + ldens(u)
  w_log <- pmin(a, b) - log1p(exp(-abs(a - b)))
  w_log[!is.finite(w_log)] <- -Inf

  ## Row log-sum-exp gives the density; the same weights give any posterior
  ## mean, so likelihood and efficiency predictor cannot drift apart.
  mx <- w_log[cbind(seq_len(n), max.col(w_log, ties.method = "first"))]
  ok <- is.finite(mx)
  w <- exp(w_log - ifelse(ok, mx, 0))
  w[!is.finite(w)] <- 0
  ldens_hat <- rep(-Inf, n)
  if (any(ok)) {
    ldens_hat[ok] <- mx[ok] + log(rowSums(w[ok, , drop = FALSE])) - log(m)
  }
  list(u = u, w = w, ldens = ldens_hat, ok = ok_u)
}

## Helper: a posterior mean over the draws .sml_mis() already weighted
.sml_mis_mean <- function(mis, gu) {
  den <- pmax(rowSums(mis$w), .Machine$double.xmin)
  rowSums(mis$w * gu) / den
}

## Helper: Horrace and Schmidt (1996) intervals for u_i
.horrace_schmidt_ci <- function(mu_star, sigma_star, level = 0.95) {
  if (!is.numeric(level) || length(level) != 1L || !is.finite(level) ||
    level <= 0 || level >= 1) {
    stop("`level` must be a single number strictly between 0 and 1.", call. = FALSE)
  }
  sigma_star <- pmax(sigma_star, .SFA_CONSTANTS$MIN_POSITIVE)
  n <- max(length(mu_star), length(sigma_star))
  mu_star <- rep_len(mu_star, n)
  sigma_star <- rep_len(sigma_star, n)

  alpha <- 1 - level
  log_A <- pnorm(mu_star / sigma_star, log.p = TRUE)

  lower <- mu_star + sigma_star *
    qnorm(log(1 - alpha / 2) + log_A, lower.tail = FALSE, log.p = TRUE)
  upper <- mu_star + sigma_star *
    qnorm(log(alpha / 2) + log_A, lower.tail = FALSE, log.p = TRUE)

  ## u is non-negative by construction; only rounding can push the lower bound
  ## below zero, and the ordering can only invert the same way.
  lower <- pmax(lower, 0)
  upper <- pmax(upper, lower)
  list(lower = lower, upper = upper)
}


## Helpers: Greene (2005) true fixed effects stochastic frontier

## Group sums by an integer group id in 1..ngroups, independent of the order
## in which the groups happen to appear in the data.
.gsum <- function(x, gid, ngroups) {
  s <- rowsum(as.numeric(x), gid, reorder = FALSE)
  out <- numeric(ngroups)
  out[as.integer(rownames(s))] <- s[, 1L]
  out
}

## Concentrated firm effects for the TFE profile likelihood.
.tfe_alpha_profile <- function(r, gid, ngroups, lambda, sigma,
                               tol = 1e-11, maxit = 100L) {
  if (!is.finite(lambda) || !is.finite(sigma) || lambda <= 0 || sigma <= 0) {
    return(NULL)
  }

  s2 <- sigma * sigma
  ls <- lambda / sigma

  score_curv <- function(alpha) {
    e <- r - alpha[gid]
    a <- -ls * e
    m <- exp(dnorm(a, log = TRUE) - pnorm(a, log.p = TRUE))
    m[!is.finite(m)] <- 0
    ## m(a + m) is the truncated-normal variance factor, in [0, 1] on paper.
    w <- m * (a + m)
    w[!is.finite(w)] <- 0
    w <- pmin(pmax(w, 0), 1)
    list(
      g = .gsum(e / s2 + ls * m, gid, ngroups),
      h = .gsum(-1 / s2 - (ls * ls) * w, gid, ngroups)
    )
  }

  n_i <- .gsum(rep(1, length(r)), gid, ngroups)
  lo <- .gsum(r, gid, ngroups) / pmax(n_i, 1) ## score > 0 here, by construction
  hi <- lo
  need <- rep(TRUE, ngroups) ## still to be bracketed from above
  step <- max(4 * sigma * (1 + lambda), 1e-6)
  for (k in seq_len(80L)) {
    hi[need] <- hi[need] + step
    need <- score_curv(hi)$g >= 0
    if (!any(need)) break
    step <- step * 2
  }

  alpha <- 0.5 * (lo + hi)
  for (it in seq_len(maxit)) {
    sc <- score_curv(alpha)
    pos <- sc$g > 0
    lo[pos] <- pmax(lo[pos], alpha[pos])
    hi[!pos] <- pmin(hi[!pos], alpha[!pos])

    stp <- ifelse(is.finite(sc$h) & sc$h < 0, -sc$g / sc$h, 0)
    new <- alpha + stp
    bad <- !is.finite(new) | new <= lo | new >= hi
    new[bad] <- 0.5 * (lo[bad] + hi[bad])

    done <- max(abs(new - alpha)) < tol * (1 + max(abs(alpha)))
    alpha <- new
    if (done) break
  }
  if (!all(is.finite(alpha))) {
    return(NULL)
  }
  alpha
}


## Helper: construct variance-design matrices
.make_var_design <- function(data, vars, rows = NULL, int_name = "int") {
  if (length(vars) == 0) {
    n_rows <- if (is.null(rows)) nrow(data) else length(rows)
    out <- matrix(1, nrow = n_rows, ncol = 1)
    colnames(out) <- int_name
    return(out)
  }

  out <- as.matrix(data[, vars, drop = FALSE])

  if (!is.null(rows)) {
    out <- out[rows, , drop = FALSE]
  }

  out
}


## Helper: numerical symmetry enforcement
.safe_symmetrize <- function(M) {
  S <- 0.5 * (M + t(M))
  if (!is.null(dimnames(S)) &&
    !isTRUE(isSymmetric(S, tol = sqrt(.Machine$double.eps))) &&
    isTRUE(isSymmetric(S, tol = sqrt(.Machine$double.eps), check.attributes = FALSE))) {
    dimnames(S) <- NULL
  }
  S
}


## Helper: safe inverse for covariance-type matrices
.safe_inverse <- function(M,
                          base_ridge = 1e-10,
                          ridge_mult = 10,
                          max_tries = 8,
                          name = "matrix") {
  M <- .safe_symmetrize(M)
  p <- nrow(M)
  I_p <- diag(p)

  ## First try: Cholesky path
  for (k in 0:max_tries) {
    ridge <- if (k == 0) 0 else base_ridge * ridge_mult^(k - 1)
    M_try <- if (ridge == 0) M else M + ridge * I_p

    chol_obj <- tryCatch(chol(M_try), error = function(e) NULL)

    if (!is.null(chol_obj)) {
      M_inv <- chol2inv(chol_obj)
      return(list(
        value   = .safe_symmetrize(M_inv),
        ridge   = ridge,
        success = TRUE,
        method  = if (ridge == 0) "chol" else "chol_ridge"
      ))
    }
  }

  ## Second try: direct solve fallback
  for (k in 0:max_tries) {
    ridge <- if (k == 0) 0 else base_ridge * ridge_mult^(k - 1)
    M_try <- if (ridge == 0) M else M + ridge * I_p

    sol <- tryCatch(solve(M_try), error = function(e) NULL)

    if (!is.null(sol)) {
      return(list(
        value   = .safe_symmetrize(sol),
        ridge   = ridge,
        success = TRUE,
        method  = if (ridge == 0) "solve" else "solve_ridge"
      ))
    }
  }

  stop(sprintf("Unable to invert %s even after ridging.", name), call. = FALSE)
}


## Helper: compute Lambda_i and ARR_i robustly
.safe_linear_combo <- function(VEE_i, A_i, SIG_i,
                               base_ridge = 1e-10,
                               ridge_mult = 10,
                               max_tries = 8,
                               name = "posterior system") {
  invVEE <- .safe_inverse(VEE_i,
    base_ridge = base_ridge,
    ridge_mult = ridge_mult,
    max_tries  = max_tries,
    name       = "VEE_i"
  )

  invSIG <- .safe_inverse(SIG_i,
    base_ridge = base_ridge,
    ridge_mult = ridge_mult,
    max_tries  = max_tries,
    name       = "SIG_i"
  )

  K <- .safe_symmetrize(invVEE$value + t(A_i) %*% invSIG$value %*% A_i)

  invK <- .safe_inverse(K,
    base_ridge = base_ridge,
    ridge_mult = ridge_mult,
    max_tries  = max_tries,
    name       = name
  )

  ARR <- invK$value %*% t(A_i) %*% invSIG$value

  list(
    LAM = .tmv_sigma(.safe_symmetrize(invK$value), name = name),
    ARR = ARR,
    invVEE_method = invVEE$method,
    invSIG_method = invSIG$method,
    invK_method = invK$method,
    ridge_VEE = invVEE$ridge,
    ridge_SIG = invSIG$ridge,
    ridge_K = invK$ridge
  )
}

## An orthant probability of the GTRE posterior needs a covariance that is
## symmetric with a positive diagonal and det > 0 (tmvtnorm, used until gap A25,
## refused anything else). It is positive definite in theory; when rounding
## breaks that (gap A38) the eigenvalues are clipped at a relative floor. A
## defect larger than rounding is refused, not repaired.
.tmv_sigma <- function(L, name = "posterior system", floor_rel = 1e-10,
                       tol_rel = sqrt(.Machine$double.eps)) {
  ok <- function(M) {
    all(is.finite(M)) && isSymmetric(M, tol = sqrt(.Machine$double.eps)) &&
      all(diag(M) > 0) && det(M) > 0
  }
  if (ok(L)) {
    return(L)
  }
  if (!all(is.finite(L))) {
    stop(name, ": the posterior covariance is not finite.", call. = FALSE)
  }
  eg <- eigen(.safe_symmetrize(L), symmetric = TRUE)
  top <- max(eg$values)
  if (!(top > 0) || min(eg$values) < -tol_rel * top) {
    stop(sprintf("%s: the posterior covariance is not positive definite (smallest eigenvalue %.3g, largest %.3g).",
      name, min(eg$values), top), call. = FALSE)
  }
  R <- .safe_symmetrize(eg$vectors %*% (pmax(eg$values, floor_rel * top) * t(eg$vectors)))
  if (!ok(R)) {
    stop(name, ": the posterior covariance could not be made positive definite.", call. = FALSE)
  }
  R
}

## n draws from N(0, Sigma) truncated to the negative orthant (gap A25, replacing
## tmvtnorm::rtmvnorm()). One Gibbs chain per draw, so the draws are independent:
## each coordinate's full conditional is a normal truncated at zero, drawn with
## truncnorm, for `burn` sweeps. Checked against the exact truncated moments.
.rtmvn_neg_orthant <- function(n, Sigma, burn = 100L) {
  d <- nrow(Sigma)
  P <- solve(Sigma)
  sd_c <- 1 / sqrt(diag(P))
  X <- matrix(-sqrt(diag(Sigma)), n, d, byrow = TRUE)
  for (s in seq_len(burn)) {
    for (j in seq_len(d)) {
      mu <- -as.numeric(X[, -j, drop = FALSE] %*% P[-j, j]) / P[j, j]
      X[, j] <- truncnorm::rtruncnorm(n, a = -Inf, b = 0, mean = mu, sd = sd_c[j])
    }
  }
  X
}


## Function for extending user formulas
.format_formula <- function(input_val) {
  # Convert formula object to a single string
  input_string <- paste(format(input_val), collapse = "")

  # Split by pipes
  parts <- trimws(strsplit(input_string, "\\|")[[1]])

  # Replace empty parts with "1"
  parts[parts == ""] <- "1"

  # Pad with "1" until there are 3 components
  while (length(parts) < 3) {
    parts <- c(parts, "1")
  }

  # Return as a formula
  return(as.formula(paste(parts, collapse = " | ")))
}


## No model here has an offset slot: the design matrices are built by name, so an
## offset() term would be dropped without a word.
.reject_offset <- function(formula, fn) {
  if (inherits(formula, "formula") && "offset" %in% all.names(formula)) {
    stop(fn, "(): offset() terms are not supported. Subtract the offset from ",
      "the response instead, e.g. I(y - z) ~ x.",
      call. = FALSE
    )
  }
  invisible(NULL)
}

## Positions of the frontier coefficients in `nm`, by matching the whole run of
## design columns. A regressor may share a name with a scale parameter ("sigma",
## "lambda", "gamma", "mu"), and a lookup by name would return the scale.
.frontier_index <- function(cols, nm) {
  nm[nm == "(Intercept x)"] <- "(Intercept)" ## psfm("TRE_Z"), ("GTRE_Z")
  runs <- function(cc) {
    k <- length(cc)
    if (!k || length(nm) < k) return(integer(0))
    Filter(function(i) identical(nm[i - 1L + seq_len(k)], cc),
      seq_len(length(nm) - k + 1L)
    )
  }
  for (cc in unique(list(cols, setdiff(cols, "(Intercept)")))) {
    r <- runs(cc)
    if (length(r)) {
      ## More than one run needs a frontier with no intercept. The scales lead
      ## the vector except where sigmaSq follows the slopes (PL80 and its kin).
      lead <- !any(c("sigmaSq", "sigmaSq_uv") %in% nm) || "sigmaSq_uv" %in% nm
      i <- r[[if (lead) length(r) else 1L]]
      return(stats::setNames(i - 1L + seq_along(cc), cc))
    }
  }
  hit <- intersect(cols, nm)
  stats::setNames(match(hit, nm), hit)
}

## Positions, in a data set of `n` rows, of the rows a na.omit model frame kept.
.kept_rows <- function(mf, n) {
  drop <- attr(mf, "na.action")
  if (is.null(drop)) seq_len(n) else seq_len(n)[-as.integer(drop)]
}

## Design of a one-sided formula as written, less its intercept.
.rhs_design <- function(f, data) {
  tt <- stats::terms(f, data = data)
  attr(tt, "intercept") <- 1L
  M <- stats::model.matrix(stats::delete.response(tt), data)
  M[, colnames(M) != "(Intercept)", drop = FALSE]
}

## Row `what` of the 3 x p matrix `out`, keeping the names when p = 1.
.out_row <- function(out, what) stats::setNames(out[what, ], colnames(out))

## Single, robust entry point for parsing sfa's pipe-delimited formula syntax
## (y ~ x1 + x2 | z1 + z2 | zp1).
.parse_pipe_formula <- function(formula) {
  f <- Formula::Formula(formula)
  n_parts <- length(f)[2]

  formula_x <- formula(f, lhs = 1, rhs = 1)
  formula_z <- if (n_parts >= 2) formula(f, lhs = 1, rhs = 2) else NULL
  formula_zp <- if (n_parts >= 3) formula(f, lhs = 1, rhs = 3) else NULL

  y_var <- .response_name(formula_x)

  list(
    n_parts    = n_parts,
    y_var      = y_var,
    formula_x  = formula_x,
    formula_z  = formula_z,
    formula_zp = formula_zp
  )
}


## The response as written: a column name, or the deparsed left-hand side
## when it is transformed (log(q) ~ ... gives "log(q)", not "q").
.response_name <- function(formula) {
  lhs <- formula[[2L]]
  if (is.name(lhs)) as.character(lhs) else paste(deparse(lhs, width.cutoff = 500L), collapse = "")
}

## Evaluate a transformed response once and carry it as a column named by
## .response_name(), so code that looks the response up by name finds it.
.add_response_column <- function(formula, data, y_var = .response_name(formula)) {
  if (y_var %in% names(data)) {
    return(data)
  }
  data[[y_var]] <- eval(formula[[2L]], as.data.frame(data), environment(formula))
  data
}

## For bootstraps that write simulated responses into the data: the draws are
## already on the fitted scale, so a transformed left-hand side becomes a
## plain placeholder column rather than being transformed a second time.
.plain_response <- function(formula) {
  if (!is.name(formula[[2L]])) {
    formula[[2L]] <- as.name(".sfa_y")
  }
  formula
}


## function to handle gtre lower bounds for sigmas
.generate_sfa_bounds <- function(input_formula, prep, inf_sub = -Inf) {
  # 1. Split formula into parts
  f_char <- paste(format(input_formula), collapse = "")
  parts <- trimws(strsplit(f_char, "\\|")[[1]])
  while (length(parts) < 3) parts <- c(parts, "1")
  parts[parts == ""] <- "1"

  # 2. Start with Variance Components (2 params)
  lower_bounds <- rep(.SFA_CONSTANTS$MIN_POSITIVE, 2)

  # 3. Beta Section (prep$n_x_vars params)
  lower_bounds <- c(lower_bounds, rep(inf_sub, prep$n_x_vars))

  # 4. Delta Section
  # If "1", it's 1 param. If variables, it's n_z_eff params.
  if (parts[2] == "1") {
    # lower_bounds <- c(lower_bounds, .SFA_CONSTANTS$MIN_POSITIVE)
    lower_bounds <- c(lower_bounds, inf_sub)
  } else {
    lower_bounds <- c(lower_bounds, rep(inf_sub, prep$n_z_vars))
  }

  # 5. Delta_p Section
  # If "1", it's 1 param. If variables, it's n_zp_eff params.
  if (parts[3] == "1") {
    # lower_bounds <- c(lower_bounds, .SFA_CONSTANTS$MIN_POSITIVE)
    lower_bounds <- c(lower_bounds, inf_sub)
  } else {
    lower_bounds <- c(lower_bounds, rep(inf_sub, prep$n_zp_vars))
  }

  return(lower_bounds)
}


## optim() applies lower/upper for "L-BFGS-B" only. Every opt.optim() call in
## this package passes bounds that hold the scale parameters positive, so any
## other method makes optim() warn and then search UNBOUNDED (gap A57). That is
## invisible on an interior optimum and lets a standard deviation reach or cross
## zero on a boundary fit. Relax this once G8's log reparameterization removes
## the need for bounds. See notes/code_history/matrix_utils.md.
.SFA_OPTIM_BOUNDED_METHODS <- "L-BFGS-B"

.check_optim_method <- function(Method) {
  if (!is.character(Method) || length(Method) != 1L || is.na(Method)) {
    stop("`Method` must be a single character string, and \"L-BFGS-B\" is the ",
      "only value this package can use; see ?sfm.",
      call. = FALSE
    )
  }
  if (!Method %in% .SFA_OPTIM_BOUNDED_METHODS) {
    stop("Method = \"", Method, "\" cannot be used. optim() applies the lower ",
      "and upper bounds this package relies on only for \"L-BFGS-B\"; with any ",
      "other method it warns and then optimizes WITHOUT them, which can drive a ",
      "scale parameter to or below zero. Use Method = \"L-BFGS-B\".",
      call. = FALSE
    )
  }
  invisible(Method)
}

## ---------------------------------------------------------------------------
## Pipe segments and named determinant arguments are two ways of writing the
## same thing, and as of 1.3.0 a caller may use either.
##
## WHY BOTH. Pipe POSITION carries different meanings in different families:
## the second RHS part is sigma_u everywhere, but the third is sigma_w in
## ttsfm() and sigma_h in psfm()'s GTRE_Z, and in zsfm("ZISF_Z") the second
## part is not a variance at all -- it is the mixing probability's linear
## predictor. A caller who writes `y ~ x | z | zp` has to remember which
## family they are in to know what they just said. The named form says it:
## `uhet = ~z, whet = ~zp`. sfm() has offered exactly this choice for sigma_u
## since the heteroskedasticity engine landed (see the guard in R/sfm.R), and
## SIGMA_V_DESIGN_PROPOSAL.md left the question of which syntax to standardise
## on explicitly open. The answer is both, which is why this is an alias
## layer and not a second mechanism.
##
## HOW. The named formula is spliced into the pipe position its model reads
## that block from, and everything downstream sees one canonical formula. So
## no likelihood, no data_proc() tier and no bounds section changes, the two
## routes are the same code path by construction, and a test can assert the
## two give bit-identical fits. Nothing here adds a determinant block to a
## model that did not have one: a named argument is accepted exactly where its
## pipe segment is accepted, and refused elsewhere with a message naming the
## model that does have it.
##
## Slot k means RHS part k + 1, i.e. the k-th determinant segment.
.sfa_het_pipe_slots <- list(
  NHN_Z  = c(uhet = 1L),
  NE_Z   = c(uhet = 1L),
  TRE_Z  = c(uhet = 1L),
  GTRE_Z = c(uhet = 1L, hhet = 2L),
  FD     = c(scaling = 1L),
  ZISF_Z = c(ghet = 1L),
  LCM_Z  = c(classhet = 1L),
  TTNE   = c(uhet = 1L, whet = 2L),
  TTHN   = c(uhet = 1L, whet = 2L),
  TTNLS  = c(uhet = 1L, whet = 2L)
)

## Which models offer a given named argument, for the error message.
.sfa_het_models_for <- function(arg) {
  hit <- names(Filter(function(sl) arg %in% names(sl), .sfa_het_pipe_slots))
  if (!length(hit)) character(0) else hit
}

## One RHS part of a formula, as text.
.sfa_rhs_text <- function(f, k) {
  paste(deparse(stats::formula(f, lhs = 0, rhs = k)[[2L]], width.cutoff = 500L),
        collapse = " ")
}

.sfa_splice_het_formula <- function(formula, model_name, het, entry) {
  given <- het[!vapply(het, is.null, logical(1))]
  if (!length(given)) {
    return(formula)
  }
  slots <- .sfa_het_pipe_slots[[model_name]]

  ## An argument this model has no block for. Say which models do, because the
  ## usual cause is reaching for the heteroskedastic variant by its plain name
  ## (`"GTRE"` for `"GTRE_Z"`, `"TTNE"` is fine, `"NHN"` for `"NHN_Z"`).
  bad <- setdiff(names(given), names(slots))
  if (length(bad)) {
    msg <- vapply(bad, function(a) {
      m <- .sfa_het_models_for(a)
      paste0("`", a, "`", if (length(m)) {
        paste0(" is for model_name ", paste(dQuote(m), collapse = ", "))
      } else " is not a determinant argument")
    }, character(1))
    stop(entry, "(): ", paste(msg, collapse = "; "), ", not ",
      dQuote(model_name), ". A determinant argument is accepted exactly where ",
      "its pipe segment is: it is another way to write the same formula, not ",
      "a way to add a block to a model that has none.",
      call. = FALSE
    )
  }

  for (a in names(given)) {
    if (!inherits(given[[a]], "formula") || length(given[[a]]) != 2L) {
      stop(entry, "(): `", a, "` must be a one-sided formula, as in `", a,
        " = ~ z1 + z2`.", call. = FALSE)
    }
  }

  f <- Formula::Formula(formula)
  n_parts <- length(f)[2]

  ## Both routes for one block. Refusing is the only safe answer -- silently
  ## preferring one would make the formula a caller reads differ from the
  ## model that was fitted. Same wording as sfm()'s own guard.
  for (a in names(given)) {
    if (n_parts >= slots[[a]] + 1L) {
      stop(entry, "(): the determinants of this block are given twice, once in ",
        "`formula` as pipe segment ", slots[[a]], " and once by `", a,
        "`. Give it once.", call. = FALSE)
    }
  }

  n_slots <- max(slots[names(given)])
  rhs <- character(n_slots + 1L)
  rhs[1L] <- .sfa_rhs_text(f, 1L)
  for (k in seq_len(n_slots)) {
    a <- names(slots)[match(k, slots)]
    rhs[k + 1L] <- if (!is.null(a) && a %in% names(given)) {
      paste(deparse(given[[a]][[2L]], width.cutoff = 500L), collapse = " ")
    } else if (n_parts >= k + 1L) {
      .sfa_rhs_text(f, k + 1L)
    } else {
      ## An omitted segment means `1`, which is what the pipe syntax already
      ## means, so `whet` alone gives `y ~ x | 1 | zp` and not an error.
      "1"
    }
  }

  out <- stats::as.formula(
    paste(.response_name(formula), "~", paste(rhs, collapse = " | ")),
    env = environment(formula)
  )
  out
}

## What to write instead, when a formula has a pipe segment the model cannot use
## but a sibling model or a named argument can. "" when there is no such call.
.pipe_fix_hint <- function(f, model_name, rhs_parts) {
  twin <- c(NHN = "NHN_Z", NE = "NE_Z", ZISF = "ZISF_Z", LCM = "LCM_Z",
            TRE = "TRE_Z", GTRE = "GTRE_Z")
  max_twin <- if (identical(model_name, "GTRE")) 3L else 2L
  if (rhs_parts > max_twin || !model_name %in% c(names(twin), "NTN")) {
    return("")
  }
  z <- paste(deparse(stats::formula(f, lhs = 0, rhs = 2)[[2]]), collapse = " ")
  out <- character(0)
  if (model_name %in% names(twin)) {
    what <- switch(model_name,
      NHN = , NE = , TRE = "sigma_u",
      ZISF = "the probability of full efficiency",
      LCM = "the class probabilities",
      GTRE = "sigma_u and, in a third part, sigma_h"
    )
    out <- paste0("For determinants of ", what, ", keep the formula and use model_name = \"",
                  twin[[model_name]], "\".")
  }
  if (model_name == "NTN") {
    out <- paste0("For determinants of sigma_u, drop the pipe and use uhet = ~ ", z, ".")
  }
  if (model_name %in% c("NHN", "NE", "NTN")) {
    out <- c(out, paste0("For determinants of the mean of inefficiency (Battese and Coelli 1995, ",
                         "the meaning of frontier's pipe), drop the pipe and use ",
                         "model_name = \"NTN\" with muhet = ~ ", z, "."))
  }
  paste0("\n", paste(out, collapse = "\n"))
}


.check_model_formula_pipes <- function(formula, model_name, named_z = FALSE) {
  ## 1. Map model names to their maximum ALLOWED RHS parts (pipes + 1) 1 pipe
  ## = 2 parts, 2 pipes = 3 parts, 0 pipes = 1 part
  max_parts_map <- c(
    # --- 0 Pipes Allowed (1 Part) ---
    "TFE"        = 1,     "TFE_WMLE"   = 1,   "GTRE_SEQ1"     = 1,
    "GTRE_SEQ2"  = 1,     "SSFE"       = 1,   "PL80"          = 1,
    "BC92"       = 1,     "K1990"      = 1,   "K1990modified" = 1,
    "PL80_MVTN"  = 1,
    "NR"         = 1,     "THT"        = 1,   "NTN"           = 1,
    "NG"         = 1,     "ZISF"       = 1,   "NNAK"          = 1,
    "LCM"        = 1,    "LCM_CN"     = 1,
    "NHN"        = 1,     "NE"         = 1,   "NU"            = 1,
    "NGE"        = 1,     "NLN"        = 1,   "NW"            = 1,
    "tHN"        = 1,     "TSL"        = 1,   "NB"            = 1,
    "NGB2"       = 1,
    "TRE"        = 1,     "GTRE"       = 1,   "GTRE_FML"      = 1,

    "CSS"        = 1,     "LS"         = 1,
    "SSRE"       = 1,     "SSCRE"      = 1,   "KSS"           = 1,

    # --- 1 Pipe Allowed (2 Parts) ---
    "TRE_Z"      = 2,     "FD"         = 2,   "ZISF_Z"        = 2,
    "NHN_Z"      = 2,     "NE_Z"       = 2,   "LCM_Z"         = 2,

    # --- 2 Pipes Allowed (3 Parts) ---
    "GTRE_Z"     = 3,     "TTNE"       = 3,   "TTHN"          = 3,
    "TTNLS"      = 3
  )

  # 2. Check if the provided model name is valid
  if (!(model_name %in% names(max_parts_map))) {
    stop(paste("Unknown model_name:", model_name), call. = FALSE)
  }

  # 3. Parse the formula and count RHS parts separated by '|'
  f <- Formula::Formula(formula)
  rhs_parts <- length(f)[2] # Index 2 extracts the RHS parts vector length

  # 4. Get the max allowed parts for this specific model
  allowed_parts <- max_parts_map[model_name]

  # 5. Enforce the limit
  if (rhs_parts > allowed_parts) {
    formula_str <- paste(deparse(formula), collapse = " ")
    max_pipes <- allowed_parts - 1

    stop(paste0(
      "Invalid formula structure for model '", model_name, "'!\n",
      "Formula provided: ", formula_str, "\n",
      "The '", model_name, "' model allows a maximum of ", max_pipes, " pipe separator(s) (", allowed_parts, " parts).\n",
      "Found ", (rhs_parts - 1), " pipe separator(s) (", rhs_parts, " parts) instead.",
      .pipe_fix_hint(f, model_name, rhs_parts)
    ), call. = FALSE)
  }

  ## These models are defined by their determinant block, which comes from the
  ## second RHS part or from the named argument spliced into it.
  needs_z <- list(
    NHN_Z  = c("sigma_u", "uhet", "NHN"),
    NE_Z   = c("sigma_u", "uhet", "NE"),
    ZISF_Z = c("the probability of full efficiency", "ghet", "ZISF"),
    LCM_Z  = c("the class probabilities", "classhet", "LCM")
  )
  if (model_name %in% names(needs_z) && rhs_parts < 2L && !isTRUE(named_z)) {
    nz <- needs_z[[model_name]]
    stop("model_name = \"", model_name, "\" needs determinants of ", nz[1],
      ", and the formula has none. Give them as a pipe segment, ",
      "y ~ x | z, or as ", nz[2], " = ~ z. For the model without ",
      "determinants use model_name = \"", nz[3], "\".",
      call. = FALSE
    )
  }

  return(invisible(TRUE))
}


## Parmeter and Zhao (2023), "An alternative corrected ordinary least squares
## estimator for the stochastic frontier model", Empirical Economics 64:2831.
## Gap L29.  See notes/code_history/matrix_utils.md for why the root selection
## below is what it is.
.abs_mom_nhn <- function(su, e, r2) {
  mean(abs(sqrt(pi / 2) * e - su)) - sqrt(r2 + (2 / pi) * su^2)
}

.abs_mom_ne <- function(lam, e, r2) {
  mean(abs(e * sqrt((1 + lam^2) / r2) - 1)) -
    2 * exp(lam^2 / 2 + stats::pnorm(-lam, log.p = TRUE)) - sqrt(2 / pi) * lam
}

## Profile log-likelihoods at the OLS slopes, used ONLY to break ties between
## multiple exact roots of the moment equation -- never optimized.
.abs_mom_ll_nhn <- function(su, e, r2) {
  sv2 <- r2 - su^2 * (1 - 2 / pi)
  if (!is.finite(sv2) || sv2 <= 0) return(-Inf)
  sg <- sqrt(sv2 + su^2)
  ep <- (e - sqrt(2 / pi) * su) / sg
  sum(stats::dnorm(ep, log = TRUE) +
    stats::pnorm(-(su / sqrt(sv2)) * ep, log.p = TRUE)) - length(e) * log(sg)
}

.abs_mom_ll_ne <- function(lam, e, r2) {
  su <- sqrt(r2 / (1 + lam^2))
  sv <- lam * su
  if (!is.finite(su) || su <= 0 || sv <= 0) return(-Inf)
  ep <- e - su
  sum(-log(su) + ep / su + sv^2 / (2 * su^2) +
    stats::pnorm(-ep / sv - sv / su, log.p = TRUE))
}

## Solve g(t) = 0 on [lo, hi] by a grid sweep and bracketed refinement.
##
## The moment equation has more than one root in roughly a quarter of samples
## (measured: 18% at lambda = 0.2 up to 36% at lambda = 1.5, n = 200), and the
## paper's recipe -- minimize g^2 from many starting values -- does not say
## which to keep, because every root attains the same objective of zero. The
## rule here is to keep the root with the highest profile likelihood. It
## reproduces the paper's failure rates and, unlike "always the first" or
## "always the last", is never far off its mean squared errors at either end
## of the lambda range.
##
## No sign change at all means the moment equation has no solution; the
## minimizer of g^2 is returned instead, exactly as the paper does, and
## `n_roots` is 0 so the caller can report the boundary.
.abs_mom_solve <- function(g, ll, e, r2, lo, hi, ngrid = 257L) {
  gr <- seq(lo, hi, length.out = ngrid)
  gv <- vapply(gr, g, 0, e = e, r2 = r2)
  gv[!is.finite(gv)] <- NA_real_
  s <- which(diff(sign(gv)) != 0 & !is.na(gv[-ngrid]) & !is.na(gv[-1L]))
  if (!length(s)) {
    j <- which.min(gv^2)
    if (!length(j)) return(list(root = lo, n_roots = 0L))
    a <- gr[max(1L, j - 1L)]
    b <- gr[min(ngrid, j + 1L)]
    r <- if (b <= a) gr[j] else {
      stats::optimize(function(z) g(z, e, r2)^2, c(a, b), tol = 1e-10)$minimum
    }
    return(list(root = r, n_roots = 0L))
  }
  rt <- vapply(s, function(i) {
    stats::uniroot(g, c(gr[i], gr[i + 1L]), e = e, r2 = r2, tol = 1e-10)$root
  }, 0)
  r <- if (length(rt) == 1L) rt else {
    rt[which.max(vapply(rt, ll, 0, e = e, r2 = r2))]
  }
  list(root = r, n_roots = length(rt))
}


## Helper: corrected ordinary least squares (COLS)
.cols_fit <- function(Y, X, model_name, intercept_col = 1L,
                      moment = c("third", "absolute")) {
  moment <- match.arg(moment)
  Y <- as.numeric(Y)
  X <- as.matrix(X)
  fit <- stats::lm.fit(X, Y)
  b <- fit$coefficients
  e <- as.numeric(fit$residuals)
  n <- length(e)
  k <- sum(!is.na(b))
  e <- e - mean(e)

  m2 <- mean(e^2)
  m3 <- mean(e^3)
  m4 <- mean(e^4)

  ## "Wrong" skew is model-specific. For every positively skewed u a positive
  ## m3 has no admissible solution; for the binomial it merely means p > 1/2,
  ## and the flag is set below from whether the inversion actually succeeded.
  wrong <- !is.finite(m3) || m3 >= 0
  n_roots <- NA_integer_

  ## ACOLS (Parmeter and Zhao 2023): the same second moment, but the FIRST
  ## absolute moment of the composed error in place of the third. The third
  ## moment is what fails in small samples -- it is the only ingredient that
  ## can send sigma_u to the boundary -- and E|eps| carries the same
  ## information about the mix without cubing the residuals.
  if (identical(moment, "absolute")) {
    if (!model_name %in% c("NHN", "NE")) {
      stop("estimator = \"acols\" is implemented for model_name \"NHN\" and ",
        "\"NE\" only; Parmeter and Zhao (2023) give the absolute-moment ",
        "condition for those two. Got \"", model_name, "\".",
        call. = FALSE
      )
    }
    if (model_name == "NHN") {
      ## Eq. (8): sigma_u in [0, (pi m2 / (pi - 2))^(1/2)], the interval on
      ## which sigma_v^2 stays non-negative.
      sol <- .abs_mom_solve(.abs_mom_nhn, .abs_mom_ll_nhn, e, m2,
        0, sqrt(pi * m2 / (pi - 2))
      )
      su <- sol$root
      pars <- list(
        sigma_v = sqrt(max(m2 - su^2 * (1 - 2 / pi), .Machine$double.eps)),
        sigma_u = su, extra = NULL, eu = su * sqrt(2 / pi)
      )
    } else {
      ## Eq. (13), solved for lambda_I = sigma_v / sigma_u rather than for
      ## sigma_u, which is how the paper writes it. The upper end of 200
      ## corresponds to sigma_u below half a percent of the residual scale.
      sol <- .abs_mom_solve(.abs_mom_ne, .abs_mom_ll_ne, e, m2, 0, 200)
      lam <- sol$root
      su <- sqrt(m2 / (1 + lam^2))
      pars <- list(sigma_v = lam * su, sigma_u = su, extra = NULL, eu = su)
    }
    ## "Wrong" for ACOLS is not the sign of m3 -- that moment is not used. It
    ## is the absence of any solution to the moment equation, which is where
    ## the Type I and Type II failures of this estimator live.
    wrong <- sol$n_roots == 0L
    n_roots <- sol$n_roots
  } else {
    pars <- switch(model_name,
      "NHN" = {
        su <- if (wrong) 0 else (m3 / (sqrt(2 / pi) * (1 - 4 / pi)))^(1 / 3)
        list(
          sigma_v = sqrt(max(m2 - su^2 * (1 - 2 / pi), .Machine$double.eps)),
          sigma_u = su, extra = NULL, eu = su * sqrt(2 / pi)
        )
      },
      "NE" = {
        su <- if (wrong) 0 else (-m3 / 2)^(1 / 3)
        list(
          sigma_v = sqrt(max(m2 - su^2, .Machine$double.eps)),
          sigma_u = su, extra = NULL, eu = su
        )
      },
      "NG" = {
        k4 <- m4 - 3 * m2^2
        bad <- wrong || !is.finite(k4) || k4 <= 0
        su <- if (bad) 0 else -k4 / (3 * m3)
        sh <- if (bad || su <= 0) 1 else -m3 / (2 * su^3)
        list(
          sigma_v = sqrt(max(m2 - sh * su^2, .Machine$double.eps)),
          sigma_u = su, extra = c(mu = sh), eu = sh * su
        )
      },
      ## Carree (2002): u ~ Binomial(n, p). Gap L19.
      ##
      ## The only inefficiency distribution in the package that can be skewed
      ## EITHER way, and the reason it is here. Every other one-sided law -- half
      ## normal, exponential, gamma, truncated normal -- is positively skewed, so
      ## a production frontier implies a negatively skewed composed error and a
      ## positive residual skew has nowhere to go but sigma_u = 0. Carree's point
      ## is that "no inefficiency" is not the only reading of that: a binomial
      ## with p > 1/2 is negatively skewed, which says most firms carry
      ## considerable inefficiency and only a few sit near the frontier. Same
      ## sample moment, opposite economics.
      ##
      ## Inverting the second, third and fourth central moments (his Eq. 7):
      ##
      ##   m2 = sigma_v^2 + n p (1-p)
      ##   m3 = -n p (1-p) (1 - 2p)
      ##   m4 - 3 m2^2 = n p (1-p) (1 - 6p + 6p^2)
      ##
      ## whose ratio x = (m4 - 3 m2^2) / m3 = (6p^2 - 6p + 1)/(2p - 1) is a
      ## quadratic in p with the two roots of his Eq. (8). This uses the FOURTH
      ## moment, so it is markedly more fragile than the NHN and NE inversions
      ## above -- as Greene's gamma estimator is, and for the same reason.
      "NB" = {
        k4 <- m4 - 3 * m2^2
        xr <- if (is.finite(m3) && m3 != 0) k4 / m3 else NA_real_
        pp <- NA_real_
        if (is.finite(xr)) {
          rt <- sqrt(xr^2 + 3) / 6
          p1 <- 0.5 + xr / 6 + rt
          p2 <- 0.5 + xr / 6 - rt
          ## Outside [-1, 1] only one root lands in (0, 1); inside it, the sign
          ## of the residual skew picks the branch.
          pp <- if (xr < -1) p1 else if (xr > 1) p2 else if (m3 > 0) p1 else p2
        }
        nb <- if (is.finite(pp) && pp > 0 && pp < 1 && pp != 0.5) {
          -m3 / (pp * (1 - pp) * (1 - 2 * pp))
        } else {
          NA_real_
        }
        ## The infeasible region is Carree's: k4 > |m3| > 0 drives n negative.
        ## Reported as "no admissible solution", never as an estimate of zero.
        bad <- !is.finite(nb) || nb <= 0 || !is.finite(pp) ||
          m2 <= nb * pp * (1 - pp)
        if (bad) {
          list(sigma_v = sqrt(max(m2, .Machine$double.eps)), sigma_u = 0,
            extra = c(n_bin = NA_real_, p_bin = NA_real_), eu = 0)
        } else {
          list(sigma_v = sqrt(max(m2 - nb * pp * (1 - pp), .Machine$double.eps)),
            sigma_u = sqrt(nb * pp * (1 - pp)),
            extra = c(n_bin = nb, p_bin = pp), eu = nb * pp)
        }
      },
      stop("COLS is implemented for model_name \"NHN\", \"NE\", \"NG\" and ",
        "\"NB\" only. The moment inversion is distribution-specific and no ",
        "closed form is available for \"", model_name, "\".",
        call. = FALSE
      )
    )

    if (identical(model_name, "NB")) wrong <- !is.finite(pars$extra[["n_bin"]])
  }

  ## The only coefficient COLS corrects. OLS slopes are already consistent.
  b_cols <- b
  if (!is.na(intercept_col) && intercept_col >= 1 && intercept_col <= length(b)) {
    b_cols[intercept_col] <- b[intercept_col] + pars$eu
  }

  ## Slope standard errors are the ordinary OLS ones and are valid as such.
  s2 <- sum(e^2) / (n - k)
  R <- qr.R(fit$qr)
  V <- tryCatch(chol2inv(R) * s2, error = function(err) matrix(NA_real_, k, k))
  se_b <- .sfa_se_from_var(diag(V))
  if (!is.na(intercept_col) && intercept_col >= 1 && intercept_col <= length(se_b)) {
    se_b[intercept_col] <- NA_real_
  }

  list(
    beta = b_cols, se_beta = se_b, sigma_v = pars$sigma_v,
    sigma_u = pars$sigma_u, extra = pars$extra, eu = pars$eu,
    residuals = as.numeric(Y - X %*% b_cols), wrong_skew = wrong,
    moments = c(m2 = m2, m3 = m3, m4 = m4), moment = moment, n_roots = n_roots
  )
}


## log Phi(z) + z^2/2, without ever forming either term.
##
## Every exponentially tilted Gaussian in this package (NE, NGE, and the
## two-tier likelihoods) needs log Phi(z) added to a tilt that equals z^2/2 up
## to terms in eps^2/sigma_v^2.  Computed separately the two diverge with
## opposite signs as the one-sided scale goes to zero, and their sum is a
## catastrophic cancellation: at z = -5.9e9 the terms are -/+1.7e19, where
## consecutive doubles are 2048 apart, so the sum returns rounding noise --
## positive noise, which an optimiser will happily maximise.
##
## For z -> -Inf,
##   log Phi(z) = -z^2/2 - log(2 pi)/2 - log(-z) + log1p(-1/z^2 + 3/z^4 - ...)
## so the z^2/2 cancels analytically and nothing large is ever formed.  The
## direct form is exact for moderate z and is kept there; the switch at -1e3
## is conservative (the naive sum only starts losing digits near |z| ~ 1e6).
.log_phi_tilt <- function(z, z_switch = -1e3) {
  out <- numeric(length(z))
  ok <- z > z_switch
  if (any(ok)) {
    out[ok] <- stats::pnorm(z[ok], log.p = TRUE) + z[ok]^2 / 2
  }
  if (any(!ok)) {
    zz <- z[!ok]
    z2 <- zz^2
    out[!ok] <- -0.5 * log(2 * pi) - log(-zz) +
      log1p(-1 / z2 + 3 / z2^2 - 15 / z2^3)
  }
  out
}

## log[exp(c e + c^2 sv^2/2) Phi(-e/sv - c sv)], with NE's switch so no large
## terms cancel as sv -> 0. notes/code_history/matrix_utils.md (A92).
.log_exp_phi <- function(e, sv, cc) {
  n <- max(length(e), length(sv), length(cc))
  e <- rep_len(e, n); sv <- rep_len(sv, n); cc <- rep_len(cc, n)
  z <- -e / sv - cc * sv
  hi <- z > .SFA_CONSTANTS$NE_TILT_SWITCH
  out <- numeric(n)
  if (any(!hi)) out[!hi] <- -e[!hi]^2 / (2 * sv[!hi]^2) + .log_phi_tilt(z[!hi])
  if (any(hi)) {
    out[hi] <- cc[hi] * e[hi] + cc[hi]^2 * sv[hi]^2 / 2 + stats::pnorm(z[hi], log.p = TRUE)
  }
  out
}


## log(exp(a) + exp(b)), elementwise, without leaving the log scale.
.log_add2 <- function(a, b) {
  m <- pmax(a, b)
  out <- m + log(exp(a - m) + exp(b - m))
  ## m = -Inf means both terms are -Inf; the arithmetic above gives NaN there.
  out[!is.finite(m)] <- m[!is.finite(m)]
  out
}

## log(sum_j exp(M[i, j])) for each row of a matrix -- the J-class
## generalisation of .log_add2, used to mix the latent-class components and to
## normalise the multinomial-logit class probabilities. Kept on the log scale
## throughout: a class contribution can easily underflow to zero in absolute
## terms while still carrying the posterior weight for that observation.
.log_row_sum_exp <- function(M) {
  M <- as.matrix(M)
  mx <- do.call(pmax, c(lapply(seq_len(ncol(M)), function(j) M[, j]), na.rm = TRUE))
  ## An all -Inf row is a genuine zero density; the shift below would make it
  ## NaN, so carry the -Inf through untouched.
  bad <- !is.finite(mx)
  mx[bad] <- 0
  out <- mx + log(rowSums(exp(M - mx)))
  out[bad] <- -Inf
  out
}

## Helper: starting values for the normal-Rayleigh model
.nr_start <- function(epsilon_hat, beta_0_st, beta_hat) {
  e <- as.numeric(epsilon_hat)
  if (!length(e) || any(!is.finite(e))) {
    return(NULL)
  }
  e <- e - mean(e)
  m2 <- mean(e^2)
  m3 <- mean(e^3)
  if (!is.finite(m2) || !is.finite(m3) || m2 <= 0 || m3 >= 0) {
    return(NULL)
  }

  g1 <- 2 * sqrt(pi) * (pi - 3) / (4 - pi)^1.5 ## 0.6311, Rayleigh skewness
  vu <- (-m3 / g1)^(2 / 3) ## Var(u)
  su <- sqrt(vu / (1 - pi / 4))
  ## A wrong-skew-free sample can still put all of the spread in u.
  sv <- sqrt(max(m2 - vu, 0.01 * m2))
  if (!is.finite(su) || !is.finite(sv) || su <= 0) {
    return(NULL)
  }

  ## OLS puts the intercept E[u] below the frontier; shift it back up.
  b0 <- if (is.na(beta_0_st)) NA else unname(beta_0_st) + su * sqrt(pi) / 2
  out <- if (is.na(beta_0_st)) {
    unname(c(sv, su, beta_hat))
  } else {
    unname(c(sv, su, b0, beta_hat))
  }
  if (any(!is.finite(out))) {
    return(NULL)
  }
  out
}

## Largest Weibull shape an NW fit may take: past it the likelihood can rise
## forever along a ridge. notes/code_history/sfm.md (A91).
.NW_K_RIDGE <- 20

## Helper: starting values for the normal-Weibull model (A91).
## notes/code_history/sfm.md.
.nw_start_candidates <- function(epsilon_hat, beta_0_st, beta_hat,
                                 k_grid = c(1, 1.5, 2, 3, 5)) {
  e <- as.numeric(epsilon_hat)
  e <- e - mean(e)
  if (!length(e) || any(!is.finite(e))) {
    return(list())
  }
  k2 <- mean(e^2)
  k3 <- mean(e^3)
  sd_e <- sqrt(max(k2, .Machine$double.eps))
  kk <- sqrt(2 / pi) * (1 - 4 / pi) ## < 0
  eu_hn <- if (is.finite(k3) && k3 < 0) sqrt(2 / pi) * (k3 / kk)^(1 / 3) else NA_real_
  eu <- if (is.finite(eu_hn) && eu_hn > 0) eu_hn else 0.5 * sd_e
  eu <- min(max(eu, 1e-3), 10 * sd_e)
  mk <- function(sv, su, k) {
    if (!all(is.finite(c(sv, su, k))) || sv <= 0 || su <= 0 || k <= 0) {
      return(NULL)
    }
    b0 <- if (is.na(beta_0_st)) NULL else unname(beta_0_st) + su * gamma(1 + 1 / k)
    unname(c(sv, su, k, b0, beta_hat))
  }
  cands <- list()
  for (k in k_grid) {
    g1 <- gamma(1 + 1 / k)
    vk <- gamma(1 + 2 / k) - g1^2 ## Var(u) / sigma_u^2
    su <- eu / g1
    cands <- c(cands, list(mk(sqrt(max(k2 - vk * su^2, (0.05 * sd_e)^2)), su, k)))
    cands <- c(cands, list(mk(0.05 * sd_e, sqrt(k2 / vk), k)))
  }
  Filter(Negate(is.null), cands)
}

## Helper: starting values for the normal-gamma model
.ng_start_candidates <- function(epsilon_hat, beta_0_st, beta_hat,
                                 mu_grid = c(0.5, 1, 2, 4, 8)) {
  e <- as.numeric(epsilon_hat)
  e <- e - mean(e)
  n <- length(e)
  if (!n || any(!is.finite(e))) {
    return(list())
  }

  k2 <- mean(e^2)
  k3 <- mean(e^3)
  k4 <- mean(e^4) - 3 * k2^2
  sd_e <- sqrt(max(k2, .Machine$double.eps))

  ## Anchor for E[u].
  kk <- sqrt(2 / pi) * (1 - 4 / pi) ## < 0
  eu_hn <- if (is.finite(k3) && k3 < 0) sqrt(2 / pi) * (k3 / kk)^(1 / 3) else NA_real_
  eu <- if (is.finite(eu_hn) && eu_hn > 0) eu_hn else 0.5 * sd_e
  eu <- min(max(eu, 1e-3), 10 * sd_e)

  mk <- function(sv, su, m) {
    if (!is.finite(sv) || !is.finite(su) || !is.finite(m) ||
      sv <= 0 || su <= 0 || m <= 0) {
      return(NULL)
    }
    b0 <- if (is.na(beta_0_st)) NULL else unname(beta_0_st) + m * su
    unname(c(sv, su, m, b0, beta_hat))
  }

  cands <- list()

  ## The gamma-cumulant solution, when the moments admit one.
  if (is.finite(k3) && k3 < 0 && is.finite(k4) && k4 > 0) {
    th <- -k4 / (3 * k3)
    P <- -k3 / (2 * th^3)
    sv <- sqrt(max(k2 - P * th^2, (0.05 * sd_e)^2))
    cands <- c(cands, list(mk(sv, th, P)))
  }

  ## Along the ridge: E[u] fixed at the anchor, shape swept over the grid, and
  ## sigma_v taking whatever variance the gamma component does not explain.
  for (m in mu_grid) {
    su <- eu / m
    sv <- sqrt(max(k2 - m * su^2, (0.05 * sd_e)^2))
    cands <- c(cands, list(mk(sv, su, m)))
  }

  Filter(function(z) !is.null(z) && all(is.finite(z)), cands)
}


## Starting values for the normal-Nakagami model (issue #30). NNAK's u has
## u^2 ~ Gamma(m, sigma_u^2 / m), so E[u] = sigma_u sqrt(1/m) Gamma(m + 1/2) / Gamma(m)
## and Var(u) = sigma_u^2 - E[u]^2. Its default start is the half-normal moment
## point (m = 0.5); with the likelihood exact (.log_pcf_w()), NNAK often has a
## second, higher mode at small shape that the stages do not reach from there.
## As for NG, E[u] is held at a moment anchor and the shape swept along that
## ridge -- here down to small shapes, where a Nakagami u is a spike near zero
## with a long tail. Where a small shape's variance would exceed the residual
## variance, sigma_u is shrunk to leave sigma_v a tenth of it.
.nnak_start_candidates <- function(epsilon_hat, beta_0_st, beta_hat,
                                   mu_grid = c(0.01, 0.03, 0.1, 0.25, 0.5, 1, 2),
                                   small_mu = c(0.001, 0.003, 0.01, 0.03),
                                   omega_share = c(0.1, 0.2, 0.4)) {
  e <- as.numeric(epsilon_hat)
  e <- e - mean(e)
  n <- length(e)
  if (!n || any(!is.finite(e))) {
    return(list())
  }
  k2 <- mean(e^2)
  k3 <- mean(e^3)
  sd_e <- sqrt(max(k2, .Machine$double.eps))

  ## Anchor for E[u], as in .ng_start_candidates().
  kk <- sqrt(2 / pi) * (1 - 4 / pi) ## < 0
  eu_hn <- if (is.finite(k3) && k3 < 0) sqrt(2 / pi) * (k3 / kk)^(1 / 3) else NA_real_
  eu <- if (is.finite(eu_hn) && eu_hn > 0) eu_hn else 0.5 * sd_e
  eu <- min(max(eu, 1e-3), 10 * sd_e)

  cands <- list()
  for (m in mu_grid) {
    ## E[u] / sigma_u for this shape, in logs: Gamma(m) is ~1/m near zero.
    r <- exp(lgamma(m + 0.5) - lgamma(m) - 0.5 * log(m))
    su <- eu / r
    vu <- su^2 - eu^2
    if (vu > 0.9 * k2) {
      su <- sqrt(0.9 * k2 / (1 - r^2))
      vu <- 0.9 * k2
    }
    sv <- sqrt(max(k2 - vu, (0.05 * sd_e)^2))
    if (!is.finite(sv) || !is.finite(su) || sv <= 0 || su <= 0) next
    b0 <- if (is.na(beta_0_st)) NULL else unname(beta_0_st) + su * r
    cands <- c(cands, list(unname(c(sv, su, m, b0, beta_hat))))
  }
  ## The E[u] anchor above makes sigma_u tiny at small shape, which misses a
  ## mode where u is mostly near zero with a long tail: E[u^2] = sigma_u^2 a
  ## sizeable share of the residual variance and the shape near 0.001. On two
  ## issue #30 samples that mode is 10-14 log-likelihood units above NHN. So
  ## for small shapes also anchor sigma_u^2 on a share of the variance.
  cands <- Filter(function(z) all(is.finite(z)), cands)
  n_main <- length(cands)
  for (m in small_mu) {
    r <- exp(lgamma(m + 0.5) - lgamma(m) - 0.5 * log(m))
    for (w in omega_share) {
      su <- sqrt(w * k2)
      sv <- sqrt(max(k2 - su^2 * (1 - r^2), (0.05 * sd_e)^2))
      if (!is.finite(sv) || !is.finite(su) || sv <= 0 || su <= 0) next
      b0 <- if (is.na(beta_0_st)) NULL else unname(beta_0_st) + su * r
      cands <- c(cands, list(unname(c(sv, su, m, b0, beta_hat))))
    }
  }
  ## The caller ranks the two families separately (attribute "n_main"), so
  ## the variance-share candidates add to what is polished rather than
  ## displacing the E[u]-anchored ones.
  keep <- vapply(cands, function(z) all(is.finite(z)), logical(1))
  structure(cands[keep], n_main = sum(keep[seq_len(n_main)]))
}


## Helper: the GTRE two-step (moment) decomposition
.gtre_two_step <- function(epsilon_hat, alpha_hat, beta_0_st) {
  ## pi - 4 < 0, so k < 0 and k*m3 >= 0 given the min(0, .) truncation below;
  ## the fractional powers stay real.
  k <- sqrt(pi / 2) * (pi / (pi - 4))
  lvl <- function(z) {
    z <- as.numeric(z)
    m2 <- mean(z^2)
    m3 <- min(0, mean(z^3)) ## wrong-skew draws carry no inefficiency signal
    list(
      gamma = min(1, 1 / (m2 * (k * m3)^(-2 / 3) + (2 / pi))),
      sigmaSq = m2 + (2 / pi) * (k * m3)^(2 / 3),
      shift = sqrt(2 / pi) * (k * m3)^(1 / 3)
    )
  }
  e <- lvl(epsilon_hat)
  a <- lvl(alpha_hat)
  list(
    gamma_uv = e$gamma, sigmaSq_uv = e$sigmaSq,
    gamma_hr = a$gamma, sigmaSq_hr = a$sigmaSq,
    beta_0 = beta_0_st + e$shift + a$shift
  )
}


## Helpers: GTRE by full information maximum likelihood (GTRE_FML)

## Build the CSN pieces that do not vary across firms. Returns NULL if the
## parameters put Sigma or Sig outside the positive-definite region.
.csn_gtre_parts <- function(sig_r, sig_v, sig_h, sig_u, BigT) {
  if (any(!is.finite(c(sig_r, sig_v, sig_h, sig_u))) ||
    sig_v <= 0 || sig_r < 0 || sig_h <= 0 || sig_u <= 0) {
    return(NULL)
  }

  a <- sig_v^2 + sig_u^2 ## Sig = a I + b 11'
  b <- sig_r^2 + sig_h^2
  if (a <= 0 || a + BigT * b <= 0) {
    return(NULL)
  }

  ## Sig^{-1} = (1/a) I - cc 11'   (Sherman-Morrison on the equicorrelated form)
  cc <- b / (a * (a + BigT * b))

  ## Lambda blocks, from V - (AV)' Sig^{-1} (AV) with AV = -[sig_h^2 1, sig_u^2 I]
  s2h <- sig_h^2
  s2u <- sig_u^2
  p <- s2h - s2h^2 * (BigT / a - cc * BigT^2) ## Lambda[1,1]
  q <- -s2h * s2u * (1 / a - cc * BigT) ## Lambda[1, j+1]
  ## The T-block of Lambda is (d + e) on the diagonal and e off it.
  d <- s2u - s2u^2 / a ## Lambda[2,2] - e
  e <- s2u^2 * cc ## off-diagonal of the T-block
  if (!is.finite(e) || e <= 0) {
    return(NULL)
  }

  w <- c(q / sqrt(e), rep(sqrt(e), BigT))
  D <- c(p - q^2 / e, rep(d, BigT))
  if (any(!is.finite(D)) || any(D <= 0)) {
    return(NULL)
  }

  ## R = Lambda A' Sigma^{-1}, still needed to form the CDF argument.
  OneT <- matrix(1, BigT, 1)
  EyeT <- diag(BigT)
  A <- -cbind(OneT, EyeT)
  V <- diag(c(s2h, rep(s2u, BigT)))
  Sigma <- sig_v^2 * EyeT + sig_r^2 * tcrossprod(OneT)
  Sig <- a * EyeT + b * tcrossprod(OneT)
  Sigma_i <- tryCatch(solve(Sigma), error = function(err) NULL)
  if (is.null(Sigma_i)) {
    return(NULL)
  }
  ## Guard this the same way as solve(Sigma) directly above.
  Sig_i <- tryCatch(solve(Sig), error = function(err) NULL)
  if (is.null(Sig_i)) {
    return(NULL)
  }
  Lambda <- V - V %*% t(A) %*% Sig_i %*% A %*% V
  R <- Lambda %*% t(A) %*% Sigma_i

  list(
    Sig = .safe_symmetrize(Sig), R = R, w = w, D = D,
    log_c = -(BigT + 1) * log(2)
  )
}

## log Phi_q(z; 0, D + w w') for every firm at once, by the rank-one reduction:
## with X = sqrt(D) xi + w eta, Pr(X <= z) = E_eta[ prod_j Phi((z_j - w_j eta)/sqrt(D_j)) ].
.log_csn_cdf_rank1 <- function(Z, w, D, gh) {
  n <- nrow(Z)
  SD <- rep(sqrt(D), each = n)
  nodes <- sqrt(2) * gh$nodes
  lw <- log(gh$weights) - 0.5 * log(pi)
  acc <- matrix(NA_real_, n, length(nodes))
  for (r in seq_along(nodes)) {
    ## Shift each column by its node offset (rep(), not sweep(): same numbers,
    ## no aperm), then sum log Phi along each row.
    acc[, r] <- lw[r] + rowSums(pnorm((Z - rep(w * nodes[r], each = n)) / SD,
      log.p = TRUE))
  }
  m <- acc[cbind(seq_len(n), max.col(acc, ties.method = "first"))]
  m + log(rowSums(exp(acc - m)))
}

## Negative summed log-likelihood. `gid` is an integer group id in 1..ngroups
## whose rows are already ordered within firm; the panel must be balanced.
.csn_gtre_loglik <- function(par, Y, X, gid, ngroups, BigT, gh, per_obs = FALSE) {
  ## The penalty keeps its length under per_obs: estfun() central-differences
  ## this, and a scalar returned beside a length-ngroups vector would recycle.
  .bail <- function() {
    if (isTRUE(per_obs)) rep(-1e12 / ngroups, ngroups) else 1e12
  }
  k <- ncol(X)
  b0 <- par[1]
  beta <- par[2:(k + 1)]
  sig_r <- par[k + 2]
  sig_v <- par[k + 3]
  sig_h <- par[k + 4]
  sig_u <- par[k + 5]

  P <- .csn_gtre_parts(sig_r, sig_v, sig_h, sig_u, BigT)
  if (is.null(P)) {
    return(.bail())
  }

  eps <- as.numeric(Y - b0 - X %*% beta)
  E <- matrix(eps[order(gid)], nrow = ngroups, ncol = BigT, byrow = TRUE)

  ## Density term: same covariance for every firm, so evaluate all at once on
  ## the centred residuals rather than once per firm.
  ld <- tryCatch(mnormt::dmnorm(E, mean = rep(0, BigT), varcov = P$Sig, log = TRUE),
    error = function(e) NULL
  )
  if (is.null(ld) || any(!is.finite(ld))) {
    return(.bail())
  }

  ## CDF term. Rank-one reduction, evaluated for all firms at once.
  Z <- E %*% t(P$R) ## ngroups x (T+1)
  lp <- tryCatch(.log_csn_cdf_rank1(Z, P$w, P$D, gh), error = function(e) NULL)
  if (is.null(lp) || any(!is.finite(lp))) {
    return(.bail())
  }

  ll_i <- ld + lp - P$log_c
  if (isTRUE(per_obs)) {
    ## Positive, one entry per FIRM, non-finite floored rather than dropped.
    ll_i[!is.finite(ll_i)] <- -sqrt(.SFA_CONSTANTS$MAX_VALUE / length(ll_i))
    return(as.numeric(ll_i))
  }
  ll <- sum(ll_i)
  if (!is.finite(ll)) {
    return(.bail())
  }
  -ll
}


## Helper: phased starting values for the expensive panel likelihoods
.phased_start <- function(fn, start_v, idx, lower = .SFA_CONSTANTS$MIN_POSITIVE,
                          grid = c(0.5, 1, 2), int_idx = NULL, max_pts = 81L,
                          polish = TRUE, maxit = 60L, verbose = FALSE) {
  if (!length(idx)) {
    return(start_v)
  }
  base <- start_v

  ## Profile the intercept at a candidate point.
  prof <- function(cand) {
    if (is.null(int_idx)) {
      return(list(par = cand, val = tryCatch(fn(cand), error = function(e) Inf)))
    }
    b0 <- cand[int_idx]
    w <- max(abs(b0), 1) * 2
    o <- tryCatch(
      stats::optimize(
        function(v) {
          cc <- cand
          cc[int_idx] <- v
          vv <- tryCatch(fn(cc), error = function(e) Inf)
          if (is.finite(vv)) vv else 1e12
        },
        interval = c(b0 - w, b0 + w), tol = 1e-4
      ),
      error = function(e) NULL
    )
    if (is.null(o)) {
      return(list(par = cand, val = tryCatch(fn(cand), error = function(e) Inf)))
    }
    cand[int_idx] <- o$minimum
    list(par = cand, val = o$objective)
  }

  p0 <- prof(base)
  best <- p0$par
  fbest <- if (is.finite(p0$val)) p0$val else Inf

  ## --- stage 1: COORDINATE-WISE grid over the efficiency block -------------
  ## One parameter varied at a time rather than a full factorial.
  g <- setdiff(unique(grid), 1)
  for (j in idx) {
    for (fac in g) {
      cand <- best
      cand[j] <- max(best[j] * fac, lower)
      pj <- prof(cand)
      if (is.finite(pj$val) && pj$val < fbest) {
        fbest <- pj$val
        best <- pj$par
      }
    }
  }
  if (verbose) cat(sprintf("  phased: grid -> %.4f\n", fbest))

  ## --- stage 2: optimize the efficiency block AND the intercept together ---
  if (polish) {
    blk <- c(idx, int_idx)
    sub_fn <- function(p) {
      cand <- best
      cand[blk] <- p
      v <- tryCatch(fn(cand), error = function(e) Inf)
      if (is.finite(v)) v else 1e12
    }
    lo <- c(rep_len(lower, length(idx)), rep(-Inf, length(int_idx)))
    op <- tryCatch(
      stats::nlminb(
        start = best[blk], objective = sub_fn, lower = lo,
        control = list(iter.max = maxit, eval.max = 2L * maxit)
      ),
      error = function(e) NULL
    )
    if (!is.null(op) && is.finite(op$objective) && op$objective < fbest) {
      best[blk] <- op$par
      fbest <- op$objective
      if (verbose) cat(sprintf("  phased: block polish -> %.4f\n", fbest))
    }
  }
  best
}


## Helper: per-firm simulated log-density for psfm()'s GTRE/TRE likelihood,
## evaluated for EVERY firm at once.
## Average two log-densities on the DENSITY scale: log((A + B) / 2), not
## 0.5 * (log A + log B). The two are equal only when A == B, and the second is
## the geometric mean, which AM-GM puts strictly below the first. Used to
## combine the +r and -r halves of GTRE's antithetic simulation, where they are
## two draws of the same density and belong under one average. Done by
## log-sum-exp so neither half has to be exponentiated on its own.
.log_mean_exp2 <- function(a, b) {
  m <- pmax(a, b)
  ## Both halves -Inf: the mean is -Inf too, and exp(-Inf - -Inf) is NaN.
  out <- m + log((exp(a - m) + exp(b - m)) / 2)
  out[!is.finite(m)] <- m[!is.finite(m)]
  out
}

## X_i %*% v for every firm, stacked. Kept per firm on purpose: an optimized
## BLAS rounds one tall product differently from many short ones, and these
## must reproduce the per-firm likelihoods exactly.
.per_firm_matvec <- function(Mlist, v) {
  unlist(lapply(Mlist, function(M) as.vector(M %*% v)), use.names = FALSE)
}

## Each firm's simulated density, all firms at once: the mean over draws of the
## product over periods of the normal/half-normal density at E. E is n x R
## (production-oriented) with each firm's rows contiguous (first row `first`,
## t rows); lam and sig are scalars or one per row. The product runs row by
## row and each firm's mean is mean() itself, so the numbers are those of one
## call per firm (the per-firm form this replaced).
.re_sim_mean_stacked <- function(E, lam, sig, first, t, floor, clip = FALSE) {
  z1 <- E / sig
  z2 <- -E * lam / sig
  if (clip) {
    z1[z1 > .SFA_CONSTANTS$CLIP_Z1_UPPER] <- .SFA_CONSTANTS$CLIP_Z1_UPPER
    z1[z1 < .SFA_CONSTANTS$CLIP_Z1_LOWER] <- .SFA_CONSTANTS$CLIP_Z1_LOWER
    z2[z2 > .SFA_CONSTANTS$CLIP_Z2_UPPER] <- .SFA_CONSTANTS$CLIP_Z2_UPPER
    z2[z2 < .SFA_CONSTANTS$CLIP_Z2_LOWER] <- .SFA_CONSTANTS$CLIP_Z2_LOWER
  }
  M <- (2 / sig) * dnorm(z1) * pmax(pnorm(z2), floor)
  cp <- M[first, , drop = FALSE]
  for (k in seq_len(max(t))[-1L]) {
    f <- which(t >= k)
    cp[f, ] <- cp[f, , drop = FALSE] * M[first[f] + k - 1L, , drop = FALSE]
  }
  vapply(seq_len(nrow(cp)), function(i) mean(cp[i, ]), numeric(1))
}

.gtre_sim_logdens <- function(E, lambda, sigma, gid, ngroups) {
  z1 <- E / sigma
  z2 <- -E * lambda / sigma
  z1[z1 > .SFA_CONSTANTS$CLIP_Z1_UPPER] <- .SFA_CONSTANTS$CLIP_Z1_UPPER
  z1[z1 < .SFA_CONSTANTS$CLIP_Z1_LOWER] <- .SFA_CONSTANTS$CLIP_Z1_LOWER
  z2[z2 > .SFA_CONSTANTS$CLIP_Z2_UPPER] <- .SFA_CONSTANTS$CLIP_Z2_UPPER
  z2[z2 < .SFA_CONSTANTS$CLIP_Z2_LOWER] <- .SFA_CONSTANTS$CLIP_Z2_LOWER

  lt <- log(2 / sigma) + dnorm(z1, log = TRUE) + pnorm(z2, log.p = TRUE)
  lp <- rowsum(lt, gid, reorder = FALSE) ## N x R, log product over t
  m <- do.call(pmax, as.data.frame(lp)) ## row maxima, no apply()
  m + log(rowMeans(exp(lp - m)))
}



## log D_nu(z) for nu < 0 by integrate(), one element at a time: too slow for a
## likelihood, kept as the independent reference .log_pcf() is tested against.
## It can miss a very narrow peak (large |z|); see test-log-pcf.R.
.log_pcf_integral <- function(nu, z) {
  z <- as.numeric(z)
  nu <- rep_len(as.numeric(nu), length(z))
  a_v <- -nu
  vapply(seq_along(z), function(i) {
    zz <- z[i]
    a <- a_v[i]
    if (!is.finite(zz) || !is.finite(a) || a <= 0) return(NA_real_)
    g <- function(t) (a - 1) * log(t) - t^2 / 2 - zz * t
    ## g'(t) = (a-1)/t - t - z. For a > 1 that has one positive root and the
    ## integrand has an interior peak worth factoring out. For a <= 1 it has
    ## none -- g is decreasing on (0, Inf) and diverges as t -> 0 -- so there is
    ## no finite maximum to factor, and none is needed: a small shape keeps the
    ## integrand at moderate values and the plain integral is safe.
    hi_t <- 0
    if (a > 1) {
      tstar <- (-zz + sqrt(zz^2 + 4 * (a - 1))) / 2
      if (!is.finite(tstar) || tstar <= 0) tstar <- .Machine$double.eps
      gmax <- g(tstar)
      ## The integrand is log-concave, so a generous window either side of the
      ## peak captures it to well past double precision.
      w <- 40 * max(sqrt(1 / (a + zz^2 + 1)), 1) + 12
      lo_t <- max(tstar - w, .Machine$double.eps)
      hi_t <- tstar + w
    } else {
      gmax <- 0
      lo_t <- 0
      hi_t <- 40 + 8 * max(zz, 0)
    }
    val <- tryCatch(
      stats::integrate(function(t) exp(g(t) - gmax), lo_t, hi_t,
        rel.tol = 1e-10, stop.on.error = FALSE
      )$value,
      error = function(e) NA_real_
    )
    if (!is.finite(val) || val <= 0) return(NA_real_)
    -zz^2 / 4 - lgamma(a) + gmax + log(val)
  }, numeric(1))
}

## log D_nu(z) for nu < 0, in pure R (gap A25 retired gsl). With p = -nu,
## D_nu(z) = exp(-z^2/4) / Gamma(p) * int_0^Inf t^(p-1) exp(-t^2/2 - z t) dt. The
## integral is a power series in z where that does not cancel, and otherwise a
## peak-centred trapezoid in log t. See notes/code_history/matrix_utils.md.
.log_pcf <- function(nu, z) {
  z <- as.numeric(z)
  ## nu may be a vector, one order per observation (gap G5); a scalar recycles.
  nu <- rep_len(as.numeric(nu), length(z))
  p <- -nu
  out <- rep(NA_real_, length(z))
  ok <- which(is.finite(z) & is.finite(p) & p > 0)
  if (!length(ok)) {
    return(out)
  }
  zz <- z[ok]
  pp <- p[ok]
  val <- rep(NA_real_, length(ok))
  ## Below z = -sqrt(2 * EXP_CLIP_UPPER) this used to reproduce the gsl code it
  ## replaced, which evaluated its series at a CLIPPED argument: at nu = -1,
  ## z = -42.9 that gave log D = 240.9 against the true 461.0 (issue #30). The
  ## peak form below is exact there, so nothing is special-cased any more.
  ## Series where its cancellation ratio is small, binned by |z| so that a few
  ## large arguments do not set the series length for every observation.
  cand <- which(zz >= -10 & zz <= 12)
  az <- abs(zz[cand])
  for (b in list(cand[az <= 3], cand[az > 3 & az <= 6], cand[az > 6])) {
    if (!length(b)) next
    s <- .pcf_series(pp[b], zz[b])
    good <- is.finite(s$ratio) & s$ratio > 0 & s$ratio < 1e5
    val[b[good]] <- s$val[good]
  }
  r <- which(is.na(val))
  if (length(r)) {
    sub <- r[zz[r] > 0 & pp[r] < 4]
    pk <- setdiff(r, sub)
    if (length(sub)) val[sub] <- .pcf_subtract(pp[sub], zz[sub])
    if (length(pk)) val[pk] <- .pcf_peak(pp[pk], zz[pk])
  }
  out[ok] <- val
  out
}

## log D_nu(z) + z^2/4, for nu < 0: the combination NG's and NNAK's densities
## actually use (gap A49). .log_pcf() returns -z^2/4 + (a term of order
## log z), so adding z^2/4 back cancels catastrophically once z is large -- and
## in NG z is about sigma_v / sigma_u, so it is large exactly when sigma_u
## approaches its lower bound. Measured on 200 observations: the summed NG
## log-likelihood was off by 0.03 at sigma_u = 1e-7, by +117 (spuriously
## BETTER) at 1e-9, and exactly 0 at 1e-10 and below -- a finite value the
## non-finite guard cannot catch, and a strong attractor for the optimizer.
##
## For large z the asymptotic expansion (Abramowitz and Stegun 19.8.1) gives
## the combination directly, with nothing to cancel:
##   D_nu(z) e^(z^2/4) = z^nu sum_s (-1)^s nu(nu-1)...(nu-2s+1) / (s! (2 z^2)^s),
## whose term ratio for p = -nu is -(p + 2s)(p + 2s + 1) / (2 (s + 1) z^2).
## Where z^2 exceeds 1e3 (p + 2)^2 the first term dropped is below 1e-18
## relative within ten terms. Elsewhere z^2/4 is small enough that the plain
## sum loses nothing that matters, and .log_pcf() is used unchanged.
.log_pcf_scaled <- function(nu, z) {
  z <- as.numeric(z)
  nu <- rep_len(as.numeric(nu), length(z))
  p <- -nu
  big <- is.finite(z) & is.finite(p) & p > 0 & z > 1e3 & z^2 > 1e3 * (p + 2)^2
  out <- rep(NA_real_, length(z))
  small <- which(!big)
  if (length(small)) out[small] <- .log_pcf(nu[small], z[small]) + z[small]^2 / 4
  b <- which(big)
  if (length(b)) {
    pb <- p[b]
    zb2 <- z[b]^2
    term <- rep(1, length(b))
    s_sum <- term
    for (s in 0:9) {
      term <- -term * (pb + 2 * s) * (pb + 2 * s + 1) / (2 * (s + 1) * zb2)
      s_sum <- s_sum + term
    }
    out[b] <- -pb * log(z[b]) + log(s_sum)
  }
  out
}

## log D_nu(z) - z^2/4, for nu < 0: what NG and NNAK need where z < 0 (issue
## #30). There .log_pcf_scaled() is about z^2/2, and the densities add it to
## -eps^2/(2 sigma_v^2), which is about -z^2/2: with sigma_v near its floor both
## are ~1e14 and the sum was rounding noise (NG came out 18 log-likelihood
## units too HIGH at sigma_v = 1e-7). The z^2/2 part is instead combined with
## the eps^2 term in closed form by the caller, and this returns the rest,
##   -lgamma(p) + log int_0^Inf t^(p-1) exp(-(t + z)^2 / 2) dt,
## which for z far below zero is a peak-centred trapezoid with nothing to cancel.
## Elsewhere z^2/4 is small enough to subtract from .log_pcf() directly.
.log_pcf_w <- function(nu, z) {
  z <- as.numeric(z)
  nu <- rep_len(as.numeric(nu), length(z))
  p <- -nu
  out <- rep(NA_real_, length(z))
  far <- is.finite(z) & is.finite(p) & p > 0 & z < -30
  near <- which(!far)
  if (length(near)) out[near] <- .log_pcf(nu[near], z[near]) - z[near]^2 / 4
  f <- which(far)
  if (length(f)) {
    pf <- p[f]
    zf <- z[f]
    t0 <- (-zf + sqrt(zf^2 + 4 * pf)) / 2
    kfun <- function(S) pf * S - (exp(S) + zf)^2 / 2
    out[f] <- -lgamma(pf) + .pcf_trap(kfun, log(t0), 1 / sqrt(t0^2 + pf))
  }
  out
}

## log of [e^((z+a)^2/4) D_nu(z+a)] / [e^(z^2/4) D_nu(z)], the ratio NG's and
## NNAK's efficiency predictions take. Where z < 0 it is formed as
## W(z + a) - W(z) + a z + a^2/2 through .log_pcf_w(), for the reason given
## there; elsewhere as the difference of .log_pcf_scaled() values, as before.
.log_pcf_scaled_ratio <- function(nu, z, a) {
  z <- as.numeric(z)
  a <- rep_len(as.numeric(a), length(z))
  nu <- rep_len(as.numeric(nu), length(z))
  out <- rep(NA_real_, length(z))
  neg <- which(z < 0)
  pos <- which(!(z < 0))
  if (length(neg)) {
    out[neg] <- .log_pcf_w(nu[neg], z[neg] + a[neg]) - .log_pcf_w(nu[neg], z[neg]) +
      a[neg] * z[neg] + a[neg]^2 / 2
  }
  if (length(pos)) {
    out[pos] <- .log_pcf_scaled(nu[pos], z[pos] + a[pos]) - .log_pcf_scaled(nu[pos], z[pos])
  }
  out
}

## The integral as a series in z: sum_k (-z)^k / k! 2^((p+k)/2 - 1) Gamma((p+k)/2),
## even and odd terms each by T_(k+2) = T_k z^2 (p+k) / ((k+1)(k+2)). Returns
## the log D value and the cancellation ratio sum|terms| / |sum|.
.pcf_series <- function(p, z) {
  a <- abs(z)
  K <- 2L * ceiling(max(z^2 / 2 + sqrt(z^4 / 4 + p * z^2) + 12 * a + 12 * sqrt(p) + 60) / 2)
  lT0 <- (p / 2 - 1) * log(2) + lgamma(p / 2)
  lT1 <- ifelse(a > 0, log(pmax(a, 1e-300)) + (p - 1) / 2 * log(2) + lgamma((p + 1) / 2), -Inf)
  m <- pmax(lT0, lT1)
  se <- exp(lT0 - m)
  so <- exp(lT1 - m)
  te <- se
  to <- so
  z2 <- a^2
  for (k in seq(0L, K - 2L, by = 2L)) {
    te <- te * z2 * (p + k) / ((k + 1) * (k + 2))
    to <- to * z2 * (p + k + 1) / ((k + 2) * (k + 3))
    se <- se + te
    so <- so + to
  }
  net <- se - sign(z) * so
  list(val = -z^2 / 4 - lgamma(p) + m + log(pmax(net, 0)), ratio = (se + so) / net)
}

## log of int exp(k(s)) ds by the trapezoid rule on s = s0 + sig * x, x on a
## fixed grid; s0 is at (or near) the peak of k, sig its curvature scale.
.pcf_trap <- function(k, s0, sig, H = 0.1, L = 14, R = 10) {
  x <- seq(-L, R, by = H)
  K <- k(outer(sig, x) + s0)
  k0 <- K[, which.min(abs(x))]
  k0 + log(sig) + log(as.numeric(exp(K - k0) %*% rep(H, length(x))))
}

## The integrand in s = log t has one interior peak, at t0 below, for any p > 0.
.pcf_peak <- function(p, z) {
  t0 <- ifelse(z > 0, 2 * p / (z + sqrt(z^2 + 4 * p)), (-z + sqrt(z^2 + 4 * p)) / 2)
  kfun <- function(S) {
    E <- exp(S)
    p * S - E * (E / 2 + z)
  }
  -z^2 / 4 - lgamma(p) + .pcf_trap(kfun, log(t0), 1 / sqrt(t0^2 + p))
}

## For z > 0 and small p the peak form converges slowly (a left tail of rate p),
## so subtract int t^(p-1) e^(-zt) dt = Gamma(p) z^-p exactly and integrate the
## remainder J, whose left tail decays at rate p + 2.
.pcf_subtract <- function(p, z) {
  lA <- lgamma(p) - p * log(z)
  kfun <- function(S) p * S - z * exp(S) + log(-expm1(-exp(2 * S) / 2))
  s <- log((p + 1) / z)
  curv <- function(s) {
    e <- exp(s)
    u <- exp(2 * s) / 2
    r <- 2 * u * exp(-u) / (-expm1(-u))
    list(g1 = p - z * e + r, g2 = -z * e + 2 * r * (1 - u / (-expm1(-u))))
  }
  for (i in 1:30) {
    d <- curv(s)
    s <- s - pmax(pmin(d$g1 / d$g2, 2), -2)
  }
  sig <- 1 / sqrt(pmax(-curv(s)$g2, 1e-3))
  lJ <- .pcf_trap(kfun, s, sig)
  -z^2 / 4 - lgamma(p) + lA + log1p(-exp(lJ - lA))
}


## Case-insensitive matching for model / estimator names.
.match_model_name <- function(x, choices, arg = "model_name", aliases = NULL) {
  if (missing(x) || is.null(x) || !length(x)) {
    return(choices[1])
  }
  ## The unevaluated default is the whole choice vector; match.arg() treats
  ## that as "take the first", and so must this.
  if (length(x) > 1L) {
    if (identical(as.character(x), as.character(choices))) {
      return(choices[1])
    }
    stop("'", arg, "' must be a single value, not ", length(x), ".", call. = FALSE)
  }
  x <- as.character(x)
  if (is.na(x)) {
    stop("'", arg, "' must not be NA.", call. = FALSE)
  }

  lo <- tolower(choices)
  hit <- match(tolower(x), lo)
  if (!is.na(hit)) {
    return(choices[hit])
  }
  ## Preserve match.arg()'s partial matching, folded to lower case.
  p <- pmatch(tolower(x), lo)
  if (!is.na(p)) {
    return(choices[p])
  }

  ## A distribution name ("hnormal", "half-normal", ...) where a model name
  ## belongs: name the model.
  a <- if (is.function(aliases)) aliases(x) else NA_character_
  if (!is.na(a) && a %in% choices) {
    stop("'", arg, "' = \"", x, "\" names a distribution, not an sfa model. ",
      "In sfa write ", arg, " = \"", a, "\" (normal noise, ", .SFA_DIST_LABEL[[a]],
      " inefficiency).\n  Valid choices (case does not matter): ", paste(choices, collapse = ", "),
      call. = FALSE
    )
  }

  ## Rank suggestions by edit distance and offer at most two.
  dd <- utils::adist(tolower(x), lo)[1, ]
  near <- choices[order(dd)][seq_len(min(2L, length(choices)))]
  near <- near[sort(dd)[seq_along(near)] <= max(2, ceiling(nchar(x) / 2))]
  stop("'", arg, "' = \"", x, "\" is not a recognized choice.",
    if (length(near)) paste0(" Did you mean ", paste0("\"", near, "\"", collapse = " or "), "?") else "",
    "\n  Valid choices (case does not matter): ", paste(choices, collapse = ", "),
    call. = FALSE
  )
}

## log(1 + e^x), overflowing at neither end.
.log1pexp <- function(x) ifelse(x > 0, x + log1p(exp(-x)), log1p(exp(x)))

## ---------------------------------------------------------------------------
## Generalized beta of the second kind. Gap L20.
## ---------------------------------------------------------------------------
##
## Makiela and Mazur (2022), Eq. 4:
##
##   f(u) = (psi/sigma) / [B(tau/psi, nu/psi) nu^(tau/psi)] (u/sigma)^(tau-1)
##          [1 + (1/nu) (u/sigma)^psi]^(-(tau+nu)/psi)
##
## sigma is a scale; nu governs tail thickness (and therefore which moments
## exist, like the degrees of freedom of a t); psi and tau are shape. The
## reason for carrying four parameters on ONE error component is that the
## limits are the rest of the package:
##
##   nu -> Inf                       generalized gamma  (their Eq. 9)
##   nu -> Inf, tau = 1, psi = 2     half-normal        -> model_name "NHN"
##   nu -> Inf, tau = psi = 1        exponential        -> model_name "NE"
##   tau = 1, psi = 2                half-Student t
##   nu -> Inf, psi = 1              gamma              -> model_name "NG"
##
## so a single fit says which of them the data want, instead of a table of
## separate fits saying it by their likelihoods.
##
## Everything is in logs. nu^(tau/psi) overflows long before nu is large
## enough to reach the generalized-gamma limit, and that limit is the whole
## point of the parameter.
.gb2_ld <- function(u, sigma, nu, psi, tau) {
  lz <- log(u) - log(sigma)
  log(psi) - log(sigma) - lbeta(tau / psi, nu / psi) - (tau / psi) * log(nu) +
    (tau - 1) * lz - ((tau + nu) / psi) * .log1pexp(psi * lz - log(nu))
}

## The quantile, through the beta. With w = (u/sigma)^psi / [nu + (u/sigma)^psi]
## the density above is exactly a Beta(tau/psi, nu/psi) in w, so
## u = sigma [nu w / (1 - w)]^(1/psi) and no root-finding is needed -- which is
## what makes the GB2 usable by the simulated-ML path at all.
.gb2_q <- function(p, sigma, nu, psi, tau) {
  ## 1 - w is taken from the MIRRORED beta rather than by subtracting w from 1.
  ## For a heavy tail (nu below about 1) qbeta returns exactly 1 well before
  ## the quantile is actually infinite, and u = sigma (nu w/(1-w))^(1/psi)
  ## would then divide by zero -- which reaches the likelihood as a non-finite
  ## draw and steers the optimizer away from the very region nu is there to fit.
  ## Whichever of w and 1 - w is the SMALL one is taken from qbeta directly and
  ## the other by subtraction, so the ratio w/(1-w) never divides by a
  ## catastrophically cancelled number. Doing it only one way round leaves the
  ## opposite tail wrong: with nu below about 1, qbeta returns exactly 1 well
  ## before the quantile is genuinely infinite, and the resulting non-finite
  ## draw steers the optimizer away from the very region nu exists to fit.
  a <- tau / psi; b <- nu / psi
  lo <- p <= 0.5
  ## Seeded from `p` rather than allocated with numeric(): the simulated-ML
  ## path hands this a MATRIX of draws, and numeric(length(p)) silently drops
  ## the dimensions. cbind() then recycles the vector against the other
  ## proposal and the importance weights are formed from misaligned draws --
  ## no error, just a wrong likelihood.
  w <- p; omw <- p
  if (any(lo)) { w[lo] <- stats::qbeta(p[lo], a, b); omw[lo] <- 1 - w[lo] }
  if (any(!lo)) {
    omw[!lo] <- stats::qbeta(p[!lo], b, a, lower.tail = FALSE)
    w[!lo] <- 1 - omw[!lo]
  }
  sigma * (nu * w / omw)^(1 / psi)
}

.gb2_p <- function(q, sigma, nu, psi, tau) {
  zp <- (pmax(q, 0) / sigma)^psi
  ## w and 1 - w each formed directly, so neither is a difference of nearly
  ## equal numbers, and pbeta is handed whichever tail it can resolve.
  w <- ifelse(is.finite(zp), zp / (nu + zp), 1)
  omw <- ifelse(is.finite(zp), nu / (nu + zp), 0)
  ifelse(w <= 0.5,
    stats::pbeta(w, tau / psi, nu / psi),
    stats::pbeta(omw, nu / psi, tau / psi, lower.tail = FALSE)
  )
}

## The composed density for the GB2 inefficiency:
##
##   f_eps(eps) = int_0^inf phi(eps + u; 0, sigma_v) f_U(u) du
##
## by DETERMINISTIC quadrature with TWO node sets, combined by the balance
## heuristic. One node set will not do, and the reason is worth stating.
##
## Reparameterizing by u's own quantiles, u = Q(p), turns the integral into
## int_0^1 phi(eps + Q(p)) dp with a bounded integrand -- but the bump in p is
## narrow whenever sigma_v is small relative to how fast Q moves, and Q moves
## arbitrarily fast in the tails for a spiky GB2. Measured on a grid of 243
## (sigma_v, sigma_u, nu, psi, tau) settings, that scheme was wrong by up to
## 12 in log f AT THE PEAK of the density, not merely in the tails.
## Reparameterizing by the noise instead fails in the mirror image: it misses a
## concentrated u.
##
## So use both. Proposal A puts nodes at the quantiles of u; proposal B puts
## them at the quantiles of the noise truncated to u > 0 -- the same
## construction .sml_mis() uses for NLN and NW, but with quadrature nodes and
## their weights rather than random draws. Weighting each node set by
## a/(a+b) and b/(a+b), which sum to 1 pointwise, makes the combination exact
## whenever either set alone would be, and the algebra collapses: BOTH sets
## contribute w * a(u) phi(eps+u) / (a(u) + b(u)), differing only in where
## their nodes are.
##
## This model was first written on the simulated-ML path, alongside NLN and
## NW, and that was wrong in a way worth recording. With 100 draws per proposal
## the simulated likelihood is biased UPWARD, and the optimizer chases the
## bias: on n = 400 generated from the half-normal it walked to psi = 88,
## tau = 0.22 -- a near point mass, where importance sampling from the
## inefficiency overstates the density badly -- and reported a log-likelihood
## of -336.9 where the exact value at those parameters is -458.7. Simulated ML
## rewards whatever parameters maximise its own simulation error, and a
## four-parameter family gives it room to find them.

## Nodes per proposal. Fixed rather than adaptive: the whole point of carrying
## two node sets is that neither has to be widened to cover the other's regime,
## and a Gauss-Legendre rule costs O(m^3) to build (0.18 s at 1024 nodes).
##
## 512 measured against a 4096-node reference over 243 (sigma_v, sigma_u, nu,
## psi, tau) settings. Where the density is not negligible (log f > -20) the
## largest error is 3.2e-1 at 128 nodes, 1.2e-1 at 256, 3.4e-2 at 512 and
## 6.7e-3 at 1024. What is left at 512 sits entirely in the extreme lower
## tail -- an observation whose composed density is e^-20 -- and adaptive
## integrate() disagrees with ITSELF by up to 0.9 in that same region, so it is
## not a reference that would justify going further.
.GB2_NODES <- 512L

## The pieces shared by the density and the efficiency predictor, so the two
## cannot come to disagree about the model. Returns the per-node log terms,
## whose row log-sum-exp is log f, and the u they sit at.
.gb2_parts <- function(e, sigma_v, sigma_u, nu, psi, tau, m = .GB2_NODES) {
  e <- as.numeric(e)
  n <- length(e)
  gl <- .gauss_legendre_01(as.integer(m))
  lw <- log(gl$weights)

  ## Proposal A: the quantiles of u. The SAME nodes for every observation, so
  ## f_U is evaluated m times and not n*m times -- which is most of the cost,
  ## since .gb2_ld() carries an lbeta and a log1pexp.
  uAv <- .gb2_q(gl$nodes, sigma_u, nu, psi, tau)
  laAv <- .gb2_ld(uAv, sigma_u, nu, psi, tau)
  uA <- matrix(uAv, n, m, byrow = TRUE)
  laA <- matrix(laAv, n, m, byrow = TRUE)

  ## Proposal B: the quantiles of the noise, conditioned on u > 0. With
  ## v = eps + u, u > 0 is v > eps, whose log probability is lC; the node sits
  ## at the quantile of that truncated normal. Kept in logs throughout: lC
  ## underflows for a very efficient unit.
  lC <- stats::pnorm(e / sigma_v, lower.tail = FALSE, log.p = TRUE)
  Tm <- stats::qnorm(lC + log1p(-matrix(gl$nodes, n, m, byrow = TRUE)),
    lower.tail = FALSE, log.p = TRUE)
  uB <- sigma_v * Tm - e

  u <- cbind(uA, uB)
  la <- cbind(laA, .gb2_ld(uB, sigma_u, nu, psi, tau))     # log a(u) = log f_U
  lphi <- stats::dnorm(e + u, 0, sigma_v, log = TRUE)
  lb <- lphi - lC                                          # log b(u)
  ## log[a phi / (a + b)] = la + lphi - logsumexp(la, lb)
  mx <- pmax(la, lb)
  lterm <- la + lphi - (mx + log1p(exp(-abs(la - lb))))
  lterm <- sweep(lterm, 2, c(lw, lw), "+")
  lterm[!is.finite(lterm)] <- -Inf
  list(u = u, lterm = lterm)
}

.log_d_gb2 <- function(e, sigma_v, sigma_u, nu, psi, tau) {
  p <- .gb2_parts(e, sigma_v, sigma_u, nu, psi, tau)
  if (all(!is.finite(p$u))) return(rep(-1e6, length(e)))
  out <- .log_row_sum_exp(p$lterm)
  ifelse(is.finite(out), out, -1e6)
}

## E[exp(-u)|e] and E[u|e] over the same nodes and weights the density used.
.gb2_eff <- function(e, sigma_v, sigma_u, nu, psi, tau) {
  p <- .gb2_parts(e, sigma_v, sigma_u, nu, psi, tau)
  W <- exp(p$lterm - .log_row_sum_exp(p$lterm))
  W[!is.finite(W)] <- 0
  uu <- p$u
  uu[!is.finite(uu)] <- 0
  list(
    exp_u_hat = pmin(pmax(rowSums(W * exp(-uu)), 0), 1),
    u_hat = pmax(rowSums(W * uu), 0)
  )
}

## Helpers: the inefficiency density and quantile for the simulated-ML models
.nsml_ldens <- function(model_name, sigma_u, shape) {
  if (model_name == "NLN") {
    function(u) dlnorm(u, meanlog = shape, sdlog = sigma_u, log = TRUE)
  } else {
    function(u) dweibull(u, shape = shape, scale = sigma_u, log = TRUE)
  }
}

.nsml_qdens <- function(model_name, sigma_u, shape) {
  if (model_name == "NLN") {
    function(p) qlnorm(p, meanlog = shape, sdlog = sigma_u)
  } else {
    function(p) qweibull(p, shape = shape, scale = sigma_u)
  }
}

## Gauss-Legendre nodes per panel for the NLN/NW quadrature (issue #65).
.NSML_GL_NODES <- 8L

.nsml_pdens <- function(model_name, sigma_u, shape) {
  if (model_name == "NLN") {
    function(u) stats::plnorm(u, meanlog = shape, sdlog = sigma_u)
  } else {
    function(u) stats::pweibull(u, shape = shape, scale = sigma_u)
  }
}

## Helper: the NLN/NW composed density by composite Gauss-Legendre (issue #65).
## Returns per-node log terms, whose row log-sum-exp is log f, and the u they
## sit at, so the density and the efficiency predictor share one set of nodes.
.nsml_quad_parts <- function(e, sigma_v, model_name, sigma_u, shape,
                             m = .NSML_GL_NODES) {
  e <- as.numeric(e)
  n <- length(e)
  ld <- .nsml_ldens(model_name, sigma_u, shape)
  qf <- .nsml_qdens(model_name, sigma_u, shape)
  pf <- .nsml_pdens(model_name, sigma_u, shape)
  gl <- .gauss_legendre_01(as.integer(m))
  sv <- sigma_v

  ## log integrand in t = log u, Jacobian included
  lg <- function(t, ee) {
    u <- exp(t)
    v <- dnorm(ee + u, 0, sv, log = TRUE) + ld(u) + t
    v[is.na(v)] <- -Inf
    v
  }

  ## Breakpoints that follow the inefficiency density (its quantiles) and the
  ## noise kernel (around its peak u* and, for e > 0, its decay from u = 0).
  pq <- c(10^-(12:2), .03, .05, .1, .15, .3, .5,
          .7, .85, .95, .99, 1 - 1e-3, 1 - 1e-6, 1 - 1e-9, 1 - 1e-12)
  med <- qf(0.5)
  off <- c(-8, -6, -4, -3, -2, -1.5, -1, -.75, -.5, -.25, 0,
           .25, .5, .75, 1, 1.5, 2, 3, 4, 6, 8)
  ustar <- pmax(0, -e)
  B0 <- cbind(
    matrix(qf(pq), n, length(pq), byrow = TRUE),
    outer(ustar, rep(1, length(off))) + outer(rep(1, n), off * sv),
    outer(rep(1, n), sv * 2^-(0:14)),
    outer(sv^2 / pmax(e, sv), c(.25, .5, 1, 2, 4, 8, 16, 32, 64)) * (e > 0)
  )
  B0[!is.finite(B0) | B0 <= 0] <- NA

  ## Breakpoints that follow the product: its mode in t, found by golden
  ## section from the best breakpoint, and its curvature scale there.
  T0 <- log(B0)
  T0[is.na(T0)] <- -Inf
  V0 <- matrix(lg(as.vector(T0), rep(e, ncol(T0))), n)
  ord <- matrix(order(row(T0), T0), n, byrow = TRUE)
  Ts <- matrix(T0[ord], n)
  Vs <- matrix(V0[ord], n)
  jm <- max.col(Vs, ties.method = "first")
  tj <- Ts[cbind(seq_len(n), jm)]
  lo <- Ts[cbind(seq_len(n), pmax(jm - 1L, 1L))]
  hi <- Ts[cbind(seq_len(n), pmin(jm + 1L, ncol(Ts)))]
  lo[!is.finite(lo) | lo >= tj] <- tj[!is.finite(lo) | lo >= tj] - 5
  hi[!is.finite(hi) | hi <= tj] <- tj[!is.finite(hi) | hi <= tj] + 5
  gr <- (sqrt(5) - 1) / 2
  x1 <- hi - gr * (hi - lo)
  x2 <- lo + gr * (hi - lo)
  f1 <- lg(x1, e)
  f2 <- lg(x2, e)
  for (it in seq_len(40L)) {
    lft <- which(f1 >= f2)
    rgt <- which(f1 < f2)
    hi[lft] <- x2[lft]
    x2[lft] <- x1[lft]
    f2[lft] <- f1[lft]
    x1[lft] <- hi[lft] - gr * (hi[lft] - lo[lft])
    f1[lft] <- lg(x1[lft], e[lft])
    lo[rgt] <- x1[rgt]
    x1[rgt] <- x2[rgt]
    f1[rgt] <- f2[rgt]
    x2[rgt] <- lo[rgt] + gr * (hi[rgt] - lo[rgt])
    f2[rgt] <- lg(x2[rgt], e[rgt])
  }
  t0 <- (lo + hi) / 2
  h <- 1e-3
  c2 <- (lg(t0 + h, e) - 2 * lg(t0, e) + lg(t0 - h, e)) / h^2
  s <- 1 / sqrt(pmax(-c2, 1e-12))
  s[!is.finite(s)] <- 1
  s <- pmin(pmax(s, 1e-10), 5)
  cm <- c(-12, -8, -6, -4, -3, -2, -1.5, -1, -.5, 0, .5, 1, 1.5, 2, 3, 4, 6, 8, 12)
  Bm <- exp(outer(t0, rep(1, length(cm))) + outer(s, cm))
  Bm[!is.finite(t0), ] <- NA

  B <- cbind(B0, Bm, 0)
  B[!is.finite(B) | B < 0] <- 0
  B <- matrix(B[order(row(B), B)], n, byrow = TRUE)
  A <- B[, -ncol(B), drop = FALSE]
  Bb <- B[, -1L, drop = FALSE]
  P <- ncol(A)

  ## Each panel in p = F(u) where the inefficiency density is the sharp
  ## factor, otherwise in t = log u. See notes/code_history for why.
  inwin <- Bb > pmax(0, ustar - 8 * sv) & A < ustar + 8 * sv
  inmode <- is.finite(t0) & Bb > exp(t0 - 12 * s) & A < exp(t0 + 12 * s)
  wide <- Bb > A
  pa_all <- pf(A)
  hp_all <- pf(Bb) - pa_all
  pspace <- (Bb <= med & !inwin & !inmode) | A <= 0
  pspace[pspace & A > 0 & !(hp_all > 0)] <- FALSE

  ip <- which(pspace & wide)
  it <- which(!pspace & wide)
  pa <- pa_all[ip]
  hp <- hp_all[ip]
  ta <- log(A[it])
  ht <- log(Bb[it]) - ta
  rows <- row(A)
  e_p <- e[rows[ip]]
  e_t <- e[rows[it]]

  U <- matrix(0, n, P * m)
  L <- matrix(-Inf, n, P * m)
  for (g in seq_len(m)) {
    at <- (g - 1L) * n * P
    lw <- log(gl$weights[g])
    up <- qf(pa + hp * gl$nodes[g])
    U[at + ip] <- up
    L[at + ip] <- log(hp) + lw + dnorm(e_p + up, 0, sv, log = TRUE)
    ut <- exp(ta + ht * gl$nodes[g])
    U[at + it] <- ut
    L[at + it] <- log(ht) + lw + dnorm(e_t + ut, 0, sv, log = TRUE) +
      ld(ut) + log(ut)
  }
  L[!is.finite(L)] <- -Inf
  U[!is.finite(U)] <- 0
  list(u = U, lterm = L)
}

.log_d_nsml <- function(e, sigma_v, model_name, sigma_u, shape) {
  .log_row_sum_exp(.nsml_quad_parts(e, sigma_v, model_name, sigma_u, shape)$lterm)
}

## E[exp(-u)|e] and E[u|e] over the same nodes and weights the density used.
.nsml_eff <- function(e, sigma_v, model_name, sigma_u, shape) {
  p <- .nsml_quad_parts(e, sigma_v, model_name, sigma_u, shape)
  W <- exp(p$lterm - .log_row_sum_exp(p$lterm))
  W[!is.finite(W)] <- 0
  list(
    exp_u_hat = pmin(pmax(rowSums(W * exp(-p$u)), 0), 1),
    u_hat = pmax(rowSums(W * p$u), 0)
  )
}

## Helper: is a fitted one-sided scale sitting on the zero boundary because the
## residuals are skewed the wrong way?
##
## sigma_u = 0 under wrong skew is the CORRECT maximum likelihood estimate, not
## a numerical failure -- Waldman (1982) showed the likelihood has a stationary
## point there, and Olson, Schmidt and Waldman (1980) call it the Type I
## failure. It is common in small samples: at lambda = 0.75 with N = 100, 13.2%
## of samples come out wrongly skewed and 17.7% of THOSE put sigma_u on the
## boundary, while not one correctly skewed sample does. So the right response
## is to say so, not to bound sigma_u away from zero -- a bound would corrupt
## the very samples where the boundary is the answer.
##
## `scale_hat` is the fitted one-sided scale (or lambda), `ref` the residual
## scale it is judged against.
## `rel_tol` is how small the one-sided scale has to be, relative to the
## residual SD, to count as collapsed. 1e-2 rather than the 1e-3 this used at
## first: on the NE design the test uses, the collapsed sample sits at
## 8.6e-4 and the five non-collapsed ones at 0.47-0.71. 1e-3 therefore cleared
## the boundary case by a factor of 1.16 while clearing the others by 470 --
## knife-edge on the side that matters, and the optimizer's stopping point
## moves by more than 16% between BLAS implementations. It passed here and
## failed R CMD check on CI's macOS. 1e-2 sits in the middle of a gap spanning
## nearly three orders of magnitude: 12x clear of the boundary case, 47x clear
## of the nearest interior one.
##
## Loosening this is low-risk because it is only ever the SECOND condition.
## The warning needs wrong skew (m3 >= 0) as well, and that is a deterministic
## function of the data.
.wrong_skew_boundary <- function(resid, scale_hat, ref, model_name,
                                 rel_tol = 1e-2) {
  e <- as.numeric(resid)
  e <- e[is.finite(e)]
  if (length(e) < 4L || !is.finite(scale_hat) || !is.finite(ref) || ref <= 0) {
    return(list(wrong_skew = NA, at_bound = NA, m3 = NA_real_))
  }
  m3 <- mean((e - mean(e))^3)
  list(wrong_skew = m3 >= 0,
       at_bound = scale_hat / ref < rel_tol,
       m3 = m3)
}

## The skew messages report m3 of the production-oriented residuals, so on a
## cost fit they must say that the sign was flipped.
.skew_frame <- function(cost = FALSE) {
  if (isTRUE(cost)) {
    list(
      moment = "third central moment of the sign-flipped residuals",
      implies = paste0("A cost frontier implies positive skew in its residuals, ",
        "which is negative skew once they are sign-flipped"),
      right_way = "right way for a cost frontier"
    )
  } else {
    list(
      moment = "third central moment",
      implies = "A production frontier implies negative skew",
      right_way = "right way for a production frontier"
    )
  }
}

## Helper: the warning text for the case above
.warn_wrong_skew_boundary <- function(ws, model_name, scale_name = "sigma_u",
                                      cost = FALSE) {
  sf <- .skew_frame(cost)
  warning("sfm(model_name = \"", model_name, "\"): ", scale_name,
    " has collapsed to the boundary and the OLS residuals are skewed the wrong ",
    "way (", sf$moment, " ", signif(ws$m3, 3), " >= 0). ", sf$implies,
    ", so there is no interior maximum and the ",
    "boundary is the maximum likelihood estimate; this is the Type I failure ",
    "of Olson, Schmidt and Waldman (1980), not a numerical problem. Read it as ",
    "no evidence of inefficiency in these data rather than as an estimate of ",
    "zero, and treat the efficiency scores as uninformative. Inspect ",
    "$wrong_skew and $sigma_u_at_bound.",
    call. = FALSE
  )
}

## Helper: is the returned point a maximum? Newton decrement 0.5 g'H^-1 g over
## the coordinates clear of a bound; if a step predicts a real gain, polish (A62).
.stationarity_polish <- function(fn, opt, lower, tol = 1e-4) {
  pr <- opt$par
  ## numDeriv's own step, so a coordinate the stencil cannot straddle without
  ## leaving the box is differenced forward and judged by its sign instead.
  h <- 1e-4 * abs(pr) + 1e-4 * (abs(pr) < sqrt(.Machine$double.eps / 7e-7))
  at_bound <- is.finite(lower) & (pr - lower) <= h
  sides <- rep(NA_real_, length(pr))
  sides[at_bound] <- 1
  g <- tryCatch(numDeriv::grad(fn, pr, side = sides), error = function(e) NULL)
  free <- which(!at_bound)
  dec <- if (is.null(g) || !all(is.finite(g))) {
    NA_real_
  } else if (!length(free)) {
    0
  } else {
    tryCatch(0.5 * sum(g[free] * solve(opt$hessian[free, free, drop = FALSE], g[free])),
      error = function(e) NA_real_
    )
  }
  ## A minimum of the negative log-likelihood at a lower bound needs a
  ## non-negative one-sided slope. Recorded, not acted on: see the note.
  info <- list(decrement = dec, grad_max = if (is.null(g)) NA_real_ else max(abs(g)),
               n_at_bound = sum(at_bound), at_bound = at_bound,
               bound_ok = if (is.null(g) || !any(at_bound)) TRUE else
                 all(g[at_bound] >= -tol * max(1, abs(opt$value))),
               polished = FALSE, gain = 0)
  if (!is.finite(dec) || abs(dec) <= tol) return(list(opt = opt, info = info))

  ## Log scale for the positive parameters, where a ridge to a scale's infinity
  ## is walkable. Gradient only: a numDeriv Hessian on that ridge stalls it.
  pos <- which(is.finite(lower) & lower >= 0 & opt$par > 0)
  to_x <- function(z) { x <- z; x[pos] <- exp(z[pos]); x }
  fz <- function(z) fn(to_x(z))
  zl <- lower
  zl[pos] <- log(pmax(lower[pos], .Machine$double.xmin))
  ## Restarted while it gains: nlminb's "false convergence" stops are frequent here.
  for (round in 1:3) {
    z0 <- opt$par
    z0[pos] <- log(opt$par[pos])
    pol <- tryCatch(suppressWarnings(stats::nlminb(z0, fz,
      gradient = function(z) numDeriv::grad(fz, z), lower = zl,
      control = list(eval.max = 400, iter.max = 200))), error = function(e) NULL)
    if (is.null(pol) || !is.finite(pol$objective) || pol$objective >= opt$value - 1e-6) break
    info$gain <- info$gain + opt$value - pol$objective
    info$polished <- TRUE
    opt$par <- to_x(pol$par)
    opt$value <- pol$objective
    opt$convergence <- pol$convergence
    opt$message <- paste("polished by nlminb after a non-stationary stop:", pol$message)
  }
  if (info$polished) {
    opt$hessian <- tryCatch(stats::optimHess(opt$par, fn), error = function(e)
      matrix(NA_real_, length(opt$par), length(opt$par)))
    ## The polish can have walked INTO a bound, so the free set is recomputed.
    pr2 <- opt$par
    h2 <- 1e-4 * abs(pr2) + 1e-4 * (abs(pr2) < sqrt(.Machine$double.eps / 7e-7))
    ab2 <- is.finite(lower) & (pr2 - lower) <= h2
    sd2 <- rep(NA_real_, length(pr2))
    sd2[ab2] <- 1
    g2 <- tryCatch(numDeriv::grad(fn, pr2, side = sd2), error = function(e) NULL)
    fr2 <- which(!ab2)
    info$n_at_bound_after <- sum(ab2)
    info$decrement_after <- if (is.null(g2) || !all(is.finite(g2))) {
      NA_real_
    } else if (!length(fr2)) {
      0
    } else {
      tryCatch(0.5 * sum(g2[fr2] * solve(opt$hessian[fr2, fr2, drop = FALSE], g2[fr2])),
        error = function(e) NA_real_
      )
    }
  }
  list(opt = opt, info = info)
}

## Helper: the OPPOSITE case -- the boundary reached with CORRECT skew (A60).
## Suspect rather than correct, so this asks the user to check.
.warn_boundary_correct_skew <- function(ws, model_name, scale_name = "sigma_u",
                                        conv = NA_integer_, cost = FALSE) {
  sf <- .skew_frame(cost)
  conv_txt <- if (is.finite(conv) && !identical(as.integer(conv), 0L)) {
    paste0(" optim() also returned convergence code ", as.integer(conv),
      ", so it did not converge.")
  } else {
    ""
  }
  warning("sfm(model_name = \"", model_name, "\"): ", scale_name,
    " has collapsed to the boundary, but the OLS residuals are skewed the ",
    sf$right_way, " (", sf$moment, " ",
    signif(ws$m3, 3), " < 0), which is evidence that inefficiency is present. ",
    "The boundary is therefore unlikely to be the maximum likelihood estimate ",
    "and this fit may not be a maximum.", conv_txt,
    " Do not read it as no evidence of inefficiency: that reading applies ",
    "only under wrong skew (the Type I case of Olson, Schmidt and Waldman ",
    "1980), which is not what these residuals show. Refit from different ",
    "starting values via `start_val`, and inspect $opt$convergence, ",
    "$wrong_skew, $sigma_u_at_bound and $residual_m3.",
    call. = FALSE
  )
}

## Helper: the variance-determinant block of a psfm() _Z fit, in the shape
## marginal_effects() expects. psfm() places z'delta on the VARIANCE, so the
## link is "var"; sfm()'s default is "sd". The delta coefficients are the
## trailing n_z entries of the parameter vector, named "(Intercept u)" and then
## the z variables.
.psfm_z_spec <- function(data, z_vars, par, family = "halfnormal",
                        anchor = "(Intercept u)") {
  if (!length(z_vars)) {
    return(NULL)
  }
  ## data_proc() returns z_vars WITH "(Intercept)" in it, which is not a column
  ## of `data`; build the intercept column rather than looking it up.
  dd <- data.frame(data, check.names = FALSE)
  has_int <- "(Intercept)" %in% z_vars
  zc <- setdiff(z_vars, "(Intercept)")
  if (!all(zc %in% names(dd))) {
    return(NULL)
  }
  Z <- as.matrix(dd[, zc, drop = FALSE])
  if (has_int) {
    Z <- cbind(`(Intercept)` = 1, Z)
  }
  if (!ncol(Z)) {
    return(NULL)
  }
  k <- ncol(Z)
  ## Locate the block BY NAME, not by position. TRE_Z ends with the sigma_u
  ## block, but GTRE_Z carries two -- "(Intercept u)", z..., "(Intercept h)",
  ## zp... -- so taking the trailing k entries would silently return the
  ## sigma_h coefficients for GTRE_Z.
  ## A numeric anchor is the block's first position, which also finds a
  ## block written without an intercept (no "(Intercept u)" to match).
  nm <- names(par)
  start <- if (is.numeric(anchor)) {
    as.integer(anchor)
  } else if (!is.null(nm)) {
    match(anchor, nm)
  } else {
    NA_integer_
  }
  if (is.na(start) || start + k - 1L > length(par)) {
    return(NULL)
  }
  delta <- unname(par[seq.int(start, start + k - 1L)])
  if (!all(is.finite(delta))) {
    return(NULL)
  }
  list(Z = Z, delta = delta, link = "var", family = family)
}

## Halton draws for the panel simulated-ML models, one INDEPENDENT block per
## firm. See notes/code_history/matrix_utils.md.
##
## Two departures from what psfm() did before, both fixing defects recorded as
## gaps J1 and J2.
##
## J1: every firm used to be integrated against the SAME R draws, because a
## single R x 2 block was built once and recycled. Train (2002, p. 228) is
## explicit that Halton's advantage comes from its coverage *and the negative
## correlation it induces across observations* -- and that second half only
## exists when observations get different blocks of the sequence. Sharing one
## block also means each firm's simulation error is the same realization
## rather than an independent one, so the errors cannot average out as N
## grows. sfm() already blocks by observation and says why; this makes psfm()
## consistent with it.
##
## J2: the old code drew 9999 random permutations of dimension 1 and kept
## whichever correlated least with dimension 2. A 2-d Halton sequence is worth
## having because the PAIRS cover the unit square evenly; permuting one column
## preserves each margin, destroys the pairing, and leaves joint coverage no
## better than random. Measured at R = 150 with primes 2 and 3 and 1000
## discarded -- psfm()'s exact configuration -- joint discrepancy went from
## 0.0217 to 0.0550 against purely random pairing's 0.1400, to remove a
## correlation of 0.008 that was never a problem. The randomization here is
## instead a uniform shift modulo 1 (Tuffin 1996; Train 9.3.4), which moves the
## lattice without disturbing its structure: same measurement, 0.0250.
.gtre_halton_draws <- function(N, R, rand.gtre = NULL,
                               burn = .SFA_CONSTANTS$HALTON_DISCARD,
                               clamp = 1e-6, sim_type = "halton",
                               antithetics = FALSE, scrambling = 0L,
                               prime = NULL) {
  ## Same uniforms as .sml_draws(dim = 2) -- contiguous per-firm blocks, a shift
  ## by runif(2) under rand.gtre, clamped -- so the panel models share the
  ## cross-sectional draw controls (gap H10). Defaults reproduce the previous
  ## draws exactly; see notes/code_history/matrix_utils.md.
  UU <- .sml_draws(n_units = N, n_draws = R, dim = 2L, sim_type = sim_type,
                   antithetics = antithetics, burn = burn,
                   scrambling = scrambling, prime = prime, seed = rand.gtre,
                   clamp = clamp)
  lapply(seq_len(N), function(ii) {
    cbind(stats::qnorm(UU[[1]][ii, ]), sqrt(2) * .erfinv(UU[[2]][ii, ]))
  })
}

## A persistent scale sitting on the zero boundary in a panel fit.
##
## The panel analogue of the cross-sectional wrong-skew case. There, negative
## skew is absent and sigma_u = 0 is the CORRECT maximum likelihood estimate
## (Waldman 1982), which sfm() reports rather than suppresses. Here, the
## likelihood can prefer to merge the two persistent components -- setting
## sigma_h to zero and letting sigma_r absorb the persistent variation -- and
## that too can be the genuine maximum.
##
## Measured on a GTRE replication whose realized sigma_h scale was 0.3695, so
## persistent inefficiency was certainly present: the boundary solution beat
## the TRUE parameter vector by 3.66 log units, a likelihood ratio of about 39.
## It is not an optimizer failure and must not be reported as one.
##
## The tell is that sigma_r comes back inflated whenever this happens: 0.30-0.34
## against a true 0.20 in every collapsed replication observed.
## sigma_v on its lower bound in a cross-sectional fit: the deterministic
## frontier corner. Same 1e-3 rule as NTN's. notes/code_history/sfm.md (A63).
.sigma_v_corner <- function(sig_v, sig_u) {
  isTRUE(sig_v / sqrt(sig_u^2 + sig_v^2) < 1e-3)
}

## NR: the likelihood with sigma_v fixed near zero, maximized over sigma_u and
## beta from a start with every residual on or below the frontier (A27).
.nr_corner_probe <- function(like.fn, par, X, Y, inefdec_n) {
  sv0 <- 1e-6 * par[2]
  b <- par[-(1:2)]
  j <- which(apply(X, 2, function(x) all(x == x[1])))[1]
  if (!is.na(j)) {
    e <- inefdec_n * (as.numeric(Y) - as.numeric(X %*% b))
    b[j] <- b[j] + inefdec_n * max(e)
  }
  o <- tryCatch(
    stats::nlminb(c(par[2], b), function(th) like.fn(c(sv0, th)),
      lower = c(1e-8, rep(-Inf, length(b)))
    ),
    error = function(e) NULL
  )
  if (is.null(o) || !is.finite(o$objective)) return(NULL)
  list(par = c(sv0, o$par), value = o$objective)
}

## NTN: profile lambda upward from the fit, at fixed lambda (A59). Each rung
## starts from the last rung, the fit, and (given X, Y) the fit moved onto the
## deterministic frontier, and keeps the best; a failed start skips, not stops.
.ntn_lambda_ladder <- function(like.fn, par, mults = 10^seq(1, 11, by = 2),
                               X = NULL, Y = NULL, inefdec_n = 1) {
  q0 <- par[-1]
  lower <- c(1e-8, rep(-Inf, length(q0) - 1))
  starts0 <- list(q0)
  ## Layout (sigma, mu, beta): only the plain model, with an intercept column.
  if (!is.null(X) && ncol(X) == length(q0) - 2L && all(X[, 1] == 1)) {
    b <- q0[-(1:2)]
    eps <- as.numeric(inefdec_n * (Y - X %*% b))
    qc <- q0
    qc[3] <- qc[3] + inefdec_n * max(eps)
    starts0 <- c(starts0, list(qc))
  }
  climb <- function(start, g) {
    best_o <- NULL
    for (k in 1:3) {
      o <- tryCatch(stats::nlminb(start, g, lower = lower),
        error = function(e) NULL)
      if (is.null(o) || !is.finite(o$objective)) break
      if (is.null(best_o) || o$objective < best_o$objective) best_o <- o
      start <- o$par
    }
    best_o
  }
  q <- q0
  best <- NULL
  for (lam in par[1] * mults) {
    g <- function(th) like.fn(c(lam, th))
    cands <- lapply(c(list(q), starts0), climb, g = g)
    cands <- Filter(Negate(is.null), cands)
    if (!length(cands)) next
    o <- cands[[which.min(vapply(cands, function(x) x$objective, 0))]]
    q <- o$par
    if (is.null(best) || o$objective < best$value) {
      best <- list(par = c(lam, o$par), value = o$objective)
    }
  }
  best
}

.warn_sigma_v_corner <- function(model_name, sig_v) {
  warning("sfm(model_name = \"", model_name, "\"): sigma_v has collapsed to ",
    "its lower bound (", signif(sig_v, 3), "), so the fit is a deterministic ",
    "frontier: it attributes all variation to inefficiency and none to noise. ",
    "The optimizer found no interior point with a higher likelihood, so on ",
    "this sample the boundary is the maximum likelihood estimate rather than ",
    "a numerical failure. No standard error exists at that point, so every ",
    "standard error is NA. Read it as \"no noise component identified in ",
    "these data\", compare against a model that constrains the noise, and ",
    "inspect $sigma_v_at_bound. See ?sfm.",
    call. = FALSE
  )
}

.panel_scale_at_bound <- function(scale_hat, ref, rel_tol = 1e-2) {
  if (!is.finite(scale_hat) || !is.finite(ref) || ref <= 0) {
    return(NA)
  }
  scale_hat / ref < rel_tol
}

## Set $sigh_at_bound / $sigr_at_bound on a fitted GTRE object and warn if
## either persistent scale has collapsed.
##
## Factored out because psfm() reaches this point by two different routes with
## two different parameter layouts: estimator = "sml" reports the
## lambda/sigma reparameterization with sigh and sigr alongside, while
## estimator = "fiml" -- the DEFAULT -- reports the four raw scales. The check
## used to live only in the "sml" branch, so the default estimator carried no
## boundary flag at all. `ref` is the transient scale sqrt(su^2 + sv^2) under
## both layouts, which is what makes the 1% rule mean the same thing in each.
## TRE / TRE_Z: sigma_r enters the likelihood only through |sigma_r|, so
## sigma_r = 0 is a stationary point for any data, and the staged optimizer can
## stop there with a higher interior maximum available (gap A113). When the
## finished fit has |sigma_r| below 2% of `ref`, rerun from it with sigma_r reset
## to each of `cands` and return the best rerun if its objective is strictly
## lower; otherwise NULL. `run(start)` returns a list with $opt.
.tre_sigr_restart <- function(opt, fn, run, idx, ref, cands) {
  if (!isTRUE(.panel_scale_at_bound(abs(opt$par[idx]), ref, rel_tol = 0.02))) {
    return(NULL)
  }
  best <- NULL
  best_f <- fn(opt$par)
  if (!is.finite(best_f)) best_f <- Inf
  for (s in cands[is.finite(cands) & cands > 0]) {
    z <- opt$par
    z[idx] <- s
    r <- tryCatch(run(z), error = function(e) NULL)
    f <- if (is.null(r)) Inf else fn(r$opt$par)
    if (is.finite(f) && f < best_f - 1e-8) {
      best <- r
      best_f <- f
    }
  }
  best
}

.report_panel_boundary <- function(results, model_name, sig_h, sig_r, ref) {
  results$sigh_at_bound <- .panel_scale_at_bound(sig_h, ref)
  results$sigr_at_bound <- .panel_scale_at_bound(sig_r, ref)
  if (isTRUE(results$sigh_at_bound)) {
    .warn_panel_boundary(model_name, "sigh", "sigr", sig_r)
  } else if (isTRUE(results$sigr_at_bound)) {
    .warn_panel_boundary(model_name, "sigr", "sigh", sig_h)
  }
  results
}

.warn_panel_boundary <- function(model_name, scale_name, absorber = NULL,
                                 absorber_value = NA_real_) {
  msg <- paste0(
    "psfm(model_name = \"", model_name, "\"): ", scale_name, " has collapsed ",
    "to the zero boundary. For a panel with two persistent components this is ",
    "often the CORRECT maximum likelihood estimate rather than a numerical ",
    "failure, because the likelihood can prefer to merge them, so it is ",
    "reported rather than suppressed, in the same spirit as sfm()'s ",
    "wrong-skew boundary (Waldman 1982 is the cross-sectional analogue)."
  )
  if (!is.null(absorber) && is.finite(absorber_value)) {
    msg <- paste0(msg, " Note that ", absorber, " = ", signif(absorber_value, 4),
      ", which typically comes back inflated in this situation: the persistent ",
      "variation is not lost but reclassified. Read the two persistent scales ",
      "together rather than separately, and treat the split between them as ",
      "unidentified in this sample."
    )
  }
  ## The intercept is not a bystander here. E[y] = beta0 - E[h] - E[u], so
  ## moving mass between sigma_h and sigma_r moves E[h] = sigma_h*sqrt(2/pi)
  ## and the fitted intercept absorbs the difference -- measured at -0.30
  ## against a predicted -0.319 when sigma_h collapses from a true 0.40. A user
  ## reading a level off coef() needs to be told that, not just the scales.
  msg <- paste0(msg, " The frontier intercept has shifted with it: it carries ",
    "E[h] = sigh*sqrt(2/pi), so a collapsed persistent scale displaces the ",
    "estimated intercept by roughly that amount. Treat levels from coef() ",
    "with the same caution as the split itself."
  )
  warning(msg, call. = FALSE)
}


## Build the reduced random-effects starting-value regression at COLUMN
## granularity. Dropping whole formula TERMS cannot express "keep 13 of a
## factor's 24 dummies", which is exactly what factor(year) in an unbalanced
## panel needs, so the reduced design is assembled from the model matrix and
## handed to plm() under placeholder names. Returns NULL if it cannot be built,
## in which case the caller keeps the unreduced formula.
.re_start_design <- function(formula_x, data, drop_cols) {
  df <- as.data.frame(data)
  idx <- tryCatch(as.data.frame(plm::index(data)), error = function(e) NULL)
  if (is.null(idx) || nrow(idx) != nrow(df) || ncol(idx) < 2L) {
    return(NULL)
  }
  yname <- .response_name(formula_x)
  df <- tryCatch(.add_response_column(formula_x, df, yname), error = function(e) NULL)
  if (is.null(df)) {
    return(NULL)
  }
  vars_needed <- intersect(all.vars(formula_x), names(df))
  ok <- stats::complete.cases(df[, vars_needed, drop = FALSE])
  if (!any(ok)) {
    return(NULL)
  }
  X <- tryCatch(stats::model.matrix(formula_x, data = df[ok, , drop = FALSE]),
    error = function(e) NULL
  )
  if (is.null(X) || !ncol(X) || nrow(X) != sum(ok)) {
    return(NULL)
  }
  keep <- setdiff(colnames(X), c("(Intercept)", drop_cols))
  if (!length(keep)) {
    return(NULL)
  }
  safe <- paste0(".v", seq_along(keep))
  nd <- data.frame(
    .id = idx[ok, 1], .time = idx[ok, 2], .y = df[[yname]][ok],
    X[, keep, drop = FALSE], check.names = FALSE
  )
  names(nd) <- c(".id", ".time", ".y", safe)
  pd <- tryCatch(plm::pdata.frame(nd, index = c(".id", ".time")),
    error = function(e) NULL
  )
  if (is.null(pd)) {
    return(NULL)
  }
  list(
    data = pd,
    formula = stats::reformulate(safe, response = ".y"),
    map = stats::setNames(keep, safe)
  )
}

## Rename a plm coefficient/SE vector fitted on .re_start_design()'s
## placeholder columns back to the original model-matrix column names.
.remap_start_names <- function(v, map) {
  if (is.null(v) || !length(v)) {
    return(v)
  }
  nm <- names(v)
  hit <- !is.na(match(nm, names(map)))
  nm[hit] <- unname(map[nm[hit]])
  stats::setNames(v, nm)
}

## Align a named SE vector to the requested coefficient names, leaving NA for
## columns the starting-value regression could not identify. The point
## estimates for those come from a pooled OLS fit (.expand_start_beta), which
## carries no comparable standard error, so NA is the honest entry.
.expand_start_se <- function(se_named, target) {
  out <- stats::setNames(rep(NA_real_, length(target)), target)
  if (!is.null(se_named) && length(se_named) && !is.null(names(se_named))) {
    common <- intersect(names(se_named), target)
    out[common] <- se_named[common]
  }
  out
}


## Delta-method standard errors for the GTRE two-step (moment) decomposition.
## Extracted from psfm()'s GTRE_SEQ2 branch so the algebra is unit-testable.
## `n_eps`/`n_alp` are the counts the two moment sets are averaged over.
##
## Note the maintained assumption: the moment variances below are the iid ones,
## so they describe sampling variability around the estimator's PROBABILITY
## LIMIT, and for fixed T that plim is not the truth (see the GTRE_SEQ note in
## ?psfm). They are also optimistic for the epsilon side, whose n residuals are
## correlated within firm.
.gtre_two_step_se <- function(eps_hat, alp_hat, n_eps, n_alp, beta_se1 = NA_real_) {
  k <- sqrt(pi / 2) * (pi / (pi - 4))
  na5 <- stats::setNames(rep(NA_real_, 5), c(
    "gamma_uv", "sigmaSq_uv", "gamma_hr", "sigmaSq_hr", "beta_0"
  ))

  side <- function(z, nn) {
    z <- as.numeric(z)
    m2 <- mean(z^2)
    m3 <- min(0, mean(z^3))
    ## m3 == 0 is the wrong-skew boundary: the inversion is not differentiable
    ## there and every derivative below diverges, so report NA rather than Inf.
    if (!is.finite(m2) || !is.finite(m3) || m3 >= 0 || nn <= 0) {
      return(NULL)
    }
    g <- min(1, 1 / (m2 * (k * m3)^(-2 / 3) + (2 / pi)))
    ssq <- m2 + (2 / pi) * (k * m3)^(2 / 3)

    ## Central moments of the implied normal-half-normal composite, shared with
    ## the COLS standard errors (.cols_se_nhn) so there is one derivation.
    .m <- .nhn_central_moments(g, ssq)
    mu2 <- .m[["mu2"]]; mu3 <- .m[["mu3"]]; mu4 <- .m[["mu4"]]
    mu5 <- .m[["mu5"]]; mu6 <- .m[["mu6"]]

    var_m2 <- (mu4 - mu2^2) / nn
    var_m3 <- (mu6 - mu3^2 - 6 * mu2 * mu4 + 9 * mu2^3) / nn
    cov_23 <- (mu5 - 4 * mu2 * mu3) / nn

    ## gamma = 1/(m2 A + 2/pi), A = (k m3)^(-2/3); sigmaSq = m2 + (2/pi)(k m3)^(2/3)
    A <- (k * m3)^(-2 / 3)
    gg <- 1 / (m2 * A + (2 / pi))
    d_g_m2 <- -A * gg^2
    d_g_m3 <- (2 / 3) * m2 * k * (k * m3)^(-5 / 3) * gg^2
    d_s_m2 <- 1
    d_s_m3 <- sqrt(2 / pi) * (pi / (pi - 4)) * (2 / 3) * (k * m3)^(-1 / 3)
    d_b_m3 <- (pi / (pi - 4)) * (1 / 3) * (k * m3)^(-2 / 3)

    dm <- function(a, b) a^2 * var_m2 + b^2 * var_m3 + 2 * a * b * cov_23
    list(
      gamma = sqrt(max(0, dm(d_g_m2, d_g_m3))),
      sigmaSq = sqrt(max(0, dm(d_s_m2, d_s_m3))),
      var_b = d_b_m3^2 * var_m3
    )
  }

  e <- side(eps_hat, n_eps)
  a <- side(alp_hat, n_alp)
  if (is.null(e) || is.null(a)) {
    return(na5)
  }
  vb <- if (is.finite(beta_se1)) beta_se1^2 else NA_real_
  c(
    gamma_uv = e$gamma, sigmaSq_uv = e$sigmaSq,
    gamma_hr = a$gamma, sigmaSq_hr = a$sigmaSq,
    beta_0 = sqrt(vb + e$var_b + a$var_b)
  )
}


## GTRE_SEQ1/GTRE_SEQ2 are LARGE-T estimators. Both take plm's random-effects
## decomposition and treat the two generated series as if they were draws from
## the latent composite errors, which they are not at finite T:
##
##   alpha_hat is the shrunken BLUP  c * (alpha_i + ebar_i),
##       c = T s2a / (T s2a + s2e)
##   eps_hat   is the quasi-demeaned residual  (1-th) alpha_i + e_it - th ebar_i,
##       th = 1 - s2e^0.5 / (T s2a + s2e)^0.5
##
## so the second stage inverts the moments of the PREDICTORS. Measured against
## the latent draws this attenuates the third central moment by
## (1 - th/T)^3 + (T-1)(-th/T)^3 on the epsilon side (0.81 at T = 10) and
## scales the alpha side by c^2 and c^3. Neither factor goes to 1 as N grows
## with T held fixed, so the estimators converge to the wrong constants.
.gtre_seq_finiteT_warning <- function(N, n, model_name) {
  Tbar <- if (is.finite(N) && N > 0) n / N else NA_real_
  warning(
    model_name, " is a large-T estimator and is not consistent for fixed T.\n",
    "  Its two stages treat plm's random-effects output as if it were the\n",
    "  latent composite errors, but alpha_hat is a SHRUNKEN predictor and\n",
    "  eps_hat is a QUASI-DEMEANED residual. Their second and third moments\n",
    "  are attenuated by factors that depend on T and do not vanish as N grows,\n",
    "  so the variance components are biased toward zero",
    if (is.finite(Tbar)) paste0(" (mean T = ", format(Tbar, digits = 3), ")") else "",
    ".\n",
    "  sigmaSq_hr is affected most. Increasing N tightens these estimates\n",
    "  around the wrong values; only larger T removes the bias.\n",
    "  For a consistent alternative use model_name = \"GTRE\" (estimator =\n",
    "  \"fiml\" on a balanced panel, \"sml\" otherwise), which estimates all\n",
    "  four variance components jointly by maximum likelihood.",
    call. = FALSE
  )
}


## Central moments 2..6 of the normal-half-normal composite error, in the
## (gamma, sigmaSq) parameterization. Factored out of .gtre_two_step_se() so
## the COLS standard errors below use the SAME expressions rather than a second
## hand-derivation of the same algebra.
.nhn_central_moments <- function(g, ssq) {
  mu2 <- ssq * ((1 - g) + g * ((pi - 2) / pi))
  mu3 <- ssq^(3 / 2) * (sqrt(2 / pi) * (1 - (4 / pi)) * g^(3 / 2))
  mu4 <- ssq^2 * (3 * (1 - g)^2 + ((6 * (pi - 2) * g * (1 - g)) / pi) +
    g^2 * (3 - (4 / pi) - (12 / pi^2)))
  mu5 <- ssq^(5 / 2) * g^(3 / 2) * sqrt(2 / pi) *
    (10 * (1 - (4 / pi)) * (1 - g) + (7 - (20 / pi) - (16 / pi^2)) * g)
  mu6 <- ssq^3 * (15 * (1 - g)^3 + (45 * (pi - 2) * (1 - g)^2 * g / pi) +
    15 * (3 - (4 / pi) - (12 / pi^2)) * (1 - g) * g^2 +
    (15 - (6 / pi) - (100 / pi^2) - (40 / pi^3)) * g^3)
  c(mu2 = mu2, mu3 = mu3, mu4 = mu4, mu5 = mu5, mu6 = mu6)
}

## Coelli (1995, Appendix 1) standard errors for COLS, expressed in the
## (sigma_v, sigma_u) parameterization sfm(estimator = "cols") reports rather
## than the (gamma, sigma^2) one the paper writes them in.
##
## Most applications of COLS quote the OLS standard errors for the variance
## parameters. Those are not appropriate: sigma_u and sigma_v are non-linear
## functions of the residual moments m2 and m3, not regression coefficients.
## The delta method on (m2, m3) is, with all of these divided by n,
##
##   V(m2) = mu4 - mu2^2,  V(m3) = mu6 - mu3^2 - 6 mu2 mu4 + 9 mu2^3,
##   C(m2, m3) = mu5 - 4 mu2 mu3,
##
## and the higher central moments evaluated at the estimates themselves.
## HALF-NORMAL ONLY: the paper derives it for that case and the moment
## inversion is distribution-specific, so NE and NG keep NA and the bootstrap.
.cols_se_nhn <- function(sigma_u, sigma_v, n) {
  na3 <- c(sigma_v = NA_real_, sigma_u = NA_real_, eu = NA_real_)
  if (!is.finite(sigma_u) || !is.finite(sigma_v) ||
    sigma_u <= 0 || sigma_v <= 0 || !is.finite(n) || n < 5) {
    return(na3)
  }
  s2u <- sigma_u^2
  ssq <- s2u + sigma_v^2
  g <- s2u / ssq
  ## The shared formula ALREADY returns the production-frontier signs: its
  ## (1 - 4/pi) factor is negative, so mu3 and mu5 come back negative. Flipping
  ## them here would be wrong twice over.
  m <- .nhn_central_moments(g, ssq)
  mu2 <- m[["mu2"]]; mu3 <- m[["mu3"]]; mu4 <- m[["mu4"]]
  mu5 <- m[["mu5"]]; mu6 <- m[["mu6"]]

  Vm2 <- (mu4 - mu2^2) / n
  Vm3 <- (mu6 - mu3^2 - 6 * mu2 * mu4 + 9 * mu2^3) / n
  Cm <- (mu5 - 4 * mu2 * mu3) / n

  ## sigma_u = (c m3)^(1/3) with c = 1/(sqrt(2/pi)(1 - 4/pi)); it depends on
  ## m3 alone, which is why the wrong-skew boundary is a m3 condition.
  ## cst is NEGATIVE, because 1 - 4/pi is, so cst^(1/3) is NaN in R even though
  ## (cst * m3)^(1/3) is perfectly real. Write the derivative through sigma_u
  ## instead: sigma_u^3 = cst * m3, so d sigma_u / d m3 = cst / (3 sigma_u^2),
  ## which never takes a fractional power of a negative number.
  cst <- 1 / (sqrt(2 / pi) * (1 - 4 / pi))
  du_m3 <- cst / (3 * s2u)
  ## sigma_v = sqrt(m2 - (1 - 2/pi) sigma_u^2)
  cc <- 1 - 2 / pi
  dv_m2 <- 1 / (2 * sigma_v)
  dv_m3 <- -cc * sigma_u * du_m3 / sigma_v

  var_u <- du_m3^2 * Vm3
  var_v <- dv_m2^2 * Vm2 + dv_m3^2 * Vm3 + 2 * dv_m2 * dv_m3 * Cm
  var_eu <- (2 / pi) * var_u ## E[u] = sigma_u sqrt(2/pi) shifts the intercept
  c(
    sigma_v = sqrt(max(0, var_v)), sigma_u = sqrt(max(0, var_u)),
    eu = sqrt(max(0, var_eu))
  )
}


## Suppress plm's "column 'time' overwritten by time index" -- but only when
## `time` is not a variable of the model, in which case plm is overwriting a
## column the package itself created and the warning carries no information.
## See notes/code_history/matrix_utils.md.
.quiet_time_index <- function(expr, formula_x) {
  if ("time" %in% all.vars(formula_x)) {
    return(expr)
  }
  withCallingHandlers(expr, warning = function(w) {
    if (grepl("overwritten by time index", conditionMessage(w), fixed = TRUE)) {
      invokeRestart("muffleWarning")
    }
  })
}


## gamma = sigma_u^2/sigma^2 in [0,1) -> lambda = sigma_u/sigma_v. Behaves
## exactly as sqrt(g/(1-g)) did, minus the "NaNs produced" warning: the domain
## is tested before the sqrt rather than after it. Note the interval is
## HALF-OPEN. g = 0 has to return 0 rather than NaN, because sqrt(0/1) is 0
## and finite, so the old code carried on with lambda = 0 there; returning NaN
## would have turned that into an infeasible point and changed the fit. Every
## other input the old form sent to NaN, Inf or NA -- g <= -0, g >= 1, NA,
## NaN, Inf -- still comes back non-finite, which is the only property the
## callers test.
.gamma_to_lambda <- function(g) {
  if (isTRUE(g >= 0 && g < 1)) sqrt(g / (1 - g)) else NaN
}


## Zhao and Parmeter (2022), "The 'wrong skewness' problem: Moment constrained
## maximum likelihood estimation of the stochastic frontier model", Economics
## Letters 221:110901.  Gap L30.
##
## The two constraints pin the variance parameters GIVEN beta, so the
## constrained problem is a profile over beta alone and needs no augmented
## Lagrangian: for the half normal both sigmas are closed forms of the residual
## moments, for the exponential one scalar root-find supplies them. Clamping at
## the edge of the admissible set rather than rejecting keeps the profile
## continuous in beta, which is what the minimizer scaffold needs; a fit that
## ends up clamped is a boundary solution and is flagged as such.

## Eq. (2.2) and (2.3): E|eps| = sigma sqrt(2/pi) and
## Var(eps) = sigma_v^2 + (pi-2)/pi sigma_u^2.
.cmle_sig_nhn <- function(m1, s2) {
  sg2 <- pi * m1^2 / 2
  raw <- (pi / 2) * (sg2 - s2)
  su2 <- min(max(raw, 0), sg2)
  list(sigma_u = sqrt(su2), sigma_v = sqrt(max(sg2 - su2, .Machine$double.eps)),
    bind = !is.finite(raw) || raw < 0 || raw > sg2
  )
}

## Eq. (2.7) and (2.8), written in lambda_I = sigma_v / sigma_u after
## substituting sigma_u = (Var(eps) / (1 + lambda_I^2))^(1/2).
.cmle_g_ne <- function(lam, m1, s2) {
  m1 * sqrt((1 + lam^2) / s2) -
    2 * exp(lam^2 / 2 + stats::pnorm(-lam, log.p = TRUE)) - sqrt(2 / pi) * lam
}

.cmle_sig_ne <- function(m1, s2, lam_max = 200) {
  gr <- c(0, exp(seq(log(1e-3), log(lam_max), length.out = 128L)))
  gv <- vapply(gr, .cmle_g_ne, 0, m1 = m1, s2 = s2)
  s <- which(diff(sign(gv)) != 0)
  if (!length(s)) {
    ## No root: the constraint cannot be met, so sit on whichever end of the
    ## lambda range comes closest and report a boundary solution.
    lam <- gr[which.min(abs(gv))]
    bind <- TRUE
  } else {
    ## The smallest root, always -- a rule that does not switch branches as
    ## beta moves, so the profile stays continuous.
    i <- s[1L]
    lam <- stats::uniroot(.cmle_g_ne, c(gr[i], gr[i + 1L]),
      m1 = m1, s2 = s2, tol = 1e-10
    )$root
    bind <- FALSE
  }
  su <- sqrt(s2 / (1 + lam^2))
  list(sigma_u = su, sigma_v = max(lam * su, .Machine$double.eps), bind = bind)
}

.cmle_sig <- function(model_name, m1, s2) {
  if (identical(model_name, "NHN")) .cmle_sig_nhn(m1, s2) else .cmle_sig_ne(m1, s2)
}

## Unconstrained log-likelihoods, shared by the profile and by the standard
## errors. eps is already in production orientation (v - u).
.cmle_ll <- function(model_name, eps, su, sv) {
  if (!is.finite(su) || !is.finite(sv) || su <= 0 || sv <= 0) return(-Inf)
  if (identical(model_name, "NHN")) {
    sg <- sqrt(su^2 + sv^2)
    z <- eps / sg
    sum(stats::dnorm(z, log = TRUE) +
      stats::pnorm(-(su / sv) * z, log.p = TRUE)) +
      length(eps) * (log(2) - log(sg))
  } else {
    sum(stats::pnorm(-eps / sv - sv / su, log.p = TRUE)) +
      sum(eps) / su + length(eps) * (sv^2 / (2 * su^2) - log(su))
  }
}

.cmle_fit <- function(Y, X, model_name, intercept_col = 1L,
                      maxit.bobyqa = 10000, maxit.optim = 1000,
                      verbose = FALSE) {
  Y <- as.numeric(Y)
  X <- as.matrix(X)
  n <- length(Y)
  if (!model_name %in% c("NHN", "NE")) {
    stop("estimator = \"cmle\" is implemented for model_name \"NHN\" and ",
      "\"NE\" only; Zhao and Parmeter (2022) give the moment constraints for ",
      "those two. Got \"", model_name, "\".",
      call. = FALSE
    )
  }

  PEN <- 1e12
  nll <- function(bb) {
    if (!all(is.finite(bb))) return(PEN)
    eps <- as.numeric(Y - X %*% bb)
    m1 <- mean(abs(eps))
    s2 <- mean((eps - mean(eps))^2)
    if (!is.finite(m1) || !is.finite(s2) || s2 <= 0) return(PEN)
    sg <- .cmle_sig(model_name, m1, s2)
    v <- .cmle_ll(model_name, eps, sg$sigma_u, sg$sigma_v)
    if (!is.finite(v)) PEN else -v
  }

  ## Start from ACOLS, which already satisfies the same two moment conditions
  ## at the OLS slopes and is therefore inside the admissible set.
  st <- .cols_fit(Y, X, model_name, intercept_col = intercept_col,
    moment = "absolute"
  )$beta
  st[!is.finite(st)] <- 0

  o1 <- tryCatch(
    minqa::bobyqa(par = st, fn = nll,
      control = list(iprint = if (verbose) 2 else 0, maxfun = maxit.bobyqa)
    ),
    error = function(e) NULL
  )
  b <- if (!is.null(o1) && all(is.finite(o1$par)) && o1$fval < nll(st)) o1$par else st
  o2 <- tryCatch(
    stats::optim(b, nll, method = "Nelder-Mead",
      control = list(maxit = maxit.optim, reltol = 1e-12)
    ),
    error = function(e) NULL
  )
  if (!is.null(o2) && all(is.finite(o2$par)) && o2$value <= nll(b)) b <- o2$par

  eps <- as.numeric(Y - X %*% b)
  m1 <- mean(abs(eps))
  s2 <- mean((eps - mean(eps))^2)
  sg <- .cmle_sig(model_name, m1, s2)

  ## Standard errors from the UNCONSTRAINED information at the constrained
  ## estimate. Zhao and Parmeter show the two estimators are asymptotically
  ## identical, so this is the right large-sample variance; it is not a
  ## finite-sample variance for the constrained problem, and the constraints
  ## themselves are not differenced.
  th <- c(b, log(sg$sigma_v), log(sg$sigma_u))
  fn2 <- function(tt) {
    -.cmle_ll(model_name, as.numeric(Y - X %*% tt[seq_len(ncol(X))]),
      exp(tt[length(tt)]), exp(tt[length(tt) - 1L])
    )
  }
  se <- rep(NA_real_, length(th))
  H <- tryCatch(stats::optimHess(th, fn2), error = function(e) NULL)
  if (!is.null(H) && all(is.finite(H))) {
    V <- tryCatch(solve(H), error = function(e) NULL)
    if (!is.null(V) && all(is.finite(diag(V))) && all(diag(V) >= 0)) {
      se <- sqrt(diag(V))
      ## delta method back from log sigma to sigma
      se[length(se) - 1L] <- se[length(se) - 1L] * sg$sigma_v
      se[length(se)] <- se[length(se)] * sg$sigma_u
    }
  }

  list(beta = b, se_beta = se[seq_len(ncol(X))],
    sigma_v = sg$sigma_v, sigma_u = sg$sigma_u,
    se_sigma_v = se[length(se) - 1L], se_sigma_u = se[length(se)],
    eu = if (identical(model_name, "NHN")) sg$sigma_u * sqrt(2 / pi) else sg$sigma_u,
    residuals = eps, boundary = isTRUE(sg$bind), loglik = -nll(b),
    moments = c(m1 = m1, m2 = s2, m3 = mean((eps - mean(eps))^3))
  )
}

## Closed-skew-normal posterior efficiencies for the four-component panel
## model, following Colombi, Kumbhakar, Martini and Vittadini (2014).
##
## Extracted from psfm()'s "GTRE" branch so that BOTH routes to the
## four-component model can use it. Before this, estimator = "fiml"
## (model_name "GTRE_FML") predicted transient efficiency with
## .te_battese_coelli() -- the TWO-component normal/half-normal posterior --
## applied to the raw residual, which still carries the persistent components.
## It therefore charged persistent inefficiency to the transient term and
## reported a different estimand from the one the model defines, with neither
## sigma_r nor sigma_h entering the calculation at all.
##
## The caller supplies the residuals it already uses, so each branch keeps its
## own sign and clamping conventions, and extraction leaves "GTRE" numerically
## unchanged.
##
##   e_i    list of length N: firm i's residuals, already oriented for
##          production/cost, NOT clamped (A95)
##   t      per-firm number of periods (length N)
##   sig_u, sig_v, sig_r, sig_h   on the natural (standard-deviation) scale
##
## Returns list(H = one persistent efficiency per FIRM,
##              U = one transient efficiency per OBSERVATION), each capped at 1.
## sig_u is a scalar or one per row (stacked by firm), sig_h a scalar or one per
## firm. `na_on_failure` gives a firm whose posterior cannot be formed NA scores
## and lists it in `failed`, instead of stopping.
.gtre_csn_te <- function(e_i, t, sig_u, sig_v, sig_r, sig_h, na_on_failure = FALSE) {
  N <- length(e_i)
  n <- sum(t)
  sig_u <- split(rep_len(sig_u, n), rep(seq_len(N), t))
  sig_h <- rep_len(sig_h, N)
  failed <- integer(0)
  ## mvtnorm::pmvnorm() integrates by randomized quasi-Monte Carlo: fix its
  ## draws and restore the caller's stream (notes/code_history/psfm.md, A23).
  .rng_state <- .rng_snapshot()
  on.exit(.rng_restore(.rng_state), add = TRUE)
  set.seed(20260914L)

  A <- SIG <- VEE <- LAM <- ARR <- vector("list", N)
  for (i in seq_len(N)) {
    A[[i]]   <- -cbind(rep(1, t[i]), diag(t[i]))
    SIG[[i]] <- sig_v^2 * diag(t[i]) + sig_r^2 * rep(1, t[i]) %*% t(rep(1, t[i]))
    VEE[[i]] <- rbind(c(sig_h[i]^2, rep(0, t[i])),
                      cbind(rep(0, t[i]), diag(sig_u[[i]]^2, nrow = t[i])))
    ## Non-finite inputs are an error either way; only the inversion may fail.
    if (na_on_failure && !all(is.finite(VEE[[i]]), is.finite(SIG[[i]]))) {
      stop(sprintf("Non-finite posterior input for firm %s (Ti = %s).", i, t[i]), call. = FALSE)
    }
    lc <- tryCatch(.safe_linear_combo(VEE_i = VEE[[i]], A_i = A[[i]], SIG_i = SIG[[i]]),
      error = function(e) if (na_on_failure) NULL else stop(e))
    if (is.null(lc)) {
      failed <- c(failed, i)
      lc <- list(LAM = matrix(NA_real_, t[i] + 1L, t[i] + 1L), ARR = matrix(NA_real_, t[i] + 1L, t[i]))
    }
    LAM[[i]] <- lc$LAM
    ARR[[i]] <- lc$ARR
  }

  orthant <- function(i, shift) {
    if (i %in% failed) return(NA_real_)
    mvtnorm::pmvnorm(
      lower = rep(0, t[i] + 1), upper = rep(Inf, t[i] + 1),
      mean = as.numeric(ARR[[i]] %*% e_i[[i]] + if (is.null(shift)) 0 else LAM[[i]] %*% shift),
      sigma = LAM[[i]]
    )[1]
  }
  ratio <- function(num, den, sel, i) {
    (max(num, .SFA_CONSTANTS$MIN_POSITIVE) / max(den, .SFA_CONSTANTS$MIN_POSITIVE)) *
      exp(t(sel) %*% ARR[[i]] %*% e_i[[i]] + 0.5 * t(sel) %*% LAM[[i]] %*% sel)
  }

  res_d <- vapply(seq_len(N), function(i) orthant(i, NULL), numeric(1))

  ## Persistent: the selector picks the FIRST element of (h_i, u_i1..u_iT).
  H <- vapply(seq_len(N), function(i) {
    sel <- c(-1, rep(0, t[i]))
    as.numeric(ratio(orthant(i, sel), res_d[i], sel, i))
  }, numeric(1))
  H <- pmin(H, 1)

  ## Transient: one selector per observation, picking that period's u.
  U <- numeric(n)
  t_cum <- cumsum(t)
  for (i in seq_len(N)) {
    base <- t_cum[i] - t[i]
    for (j in seq_len(t[i])) {
      sel <- rep(0, t[i] + 1); sel[j + 1] <- -1
      U[base + j] <- as.numeric(ratio(orthant(i, sel), res_d[i], sel, i))
    }
  }
  U <- pmin(U, 1)
  list(H = H, U = U, failed = failed)
}


## -d^2/dx^2 log Phi(x) = M (x + M), M the inverse Mills ratio, held to its
## exact range (0, 1) against cancellation for very negative x.
.mills_curv <- function(M, x) pmin(pmax(M * (x + M), 0), 1)


## Exact per-firm log-likelihood of the true random-effects frontier (TRE,
## TRE_Z), integration = "quadrature" (gap N4). With d ~ N(0, 1) the
## standardised firm effect, alpha = sig_r d,
##   L_i = INT phi(d) prod_t (2/sig_t) phi(z_t) Phi(-lam_t z_t) dd,
##   z_t = (e_t - sig_r d) / sig_t,
## the integral the simulated likelihood averages over draws of d. The log
## integrand is concave, so: damped Newton to each firm's mode, vectorised over
## firms (as in .equi_log_orthant()), then Gauss-Hermite at the mode scaled by
## the curvature there. 24 nodes reach machine precision against integrate().
##
##   e         residuals inefdec_n * (y - X b), stacked; gid firm (1..N) per row
##   lam, sig  scalars (TRE) or one per row (TRE_Z); sig_r scalar
.tre_quad_loglik <- function(e, gid, N, lam, sig, sig_r, gh) {
  n <- length(e)
  lam <- rep_len(as.numeric(lam), n)
  sig <- rep_len(as.numeric(sig), n)
  sig_r <- abs(as.numeric(sig_r))     # alpha's sign is not identified
  cc <- sig_r / sig
  lconst <- log(2 / sig)
  rs <- function(v) unname(rowsum(v, gid, reorder = FALSE)[, 1])
  g <- function(d) {
    z1 <- (e - sig_r * d[gid]) / sig
    -d^2 / 2 + rs(lconst + dnorm(z1, log = TRUE) + pnorm(-lam * z1, log.p = TRUE))
  }
  curv <- function(d) {
    z1 <- (e - sig_r * d[gid]) / sig
    z2 <- -lam * z1
    M <- exp(dnorm(z2, log = TRUE) - pnorm(z2, log.p = TRUE))   # Mills ratio
    list(g1 = -d + rs(cc * (z1 + lam * M)),
         g2 = -1 - rs(cc^2 * (1 + lam^2 * .mills_curv(M, z2))))
  }
  d <- rep(0, N)
  gd <- g(d)
  for (it in 1:100) {
    k <- curv(d)
    step <- -k$g1 / k$g2
    step[!is.finite(step)] <- 0
    for (h in 1:40) {                  # damped: never step downhill
      dn <- d + step
      gn <- g(dn)
      bad <- !(gn >= gd - 1e-12 * abs(gd))
      bad[is.na(bad)] <- TRUE
      if (!any(bad)) break
      step[bad] <- step[bad] / 2
    }
    d <- dn
    gd <- gn
    if (max(abs(step)) < 1e-10) break
  }
  sd_d <- 1 / sqrt(-curv(d)$g2)
  L <- vapply(seq_along(gh$nodes), function(k)
    g(d + sqrt(2) * sd_d * gh$nodes[k]) + gh$nodes[k]^2 + log(gh$weights[k]),
    numeric(N))
  if (!is.matrix(L)) L <- matrix(L, nrow = N)
  mx <- apply(L, 1L, max)
  mx + log(rowSums(exp(L - mx))) + log(sqrt(2) * sd_d) - 0.5 * log(2 * pi)
}


## Transient efficiency for the true random-effects frontier (TRE, TRE_Z):
## E[exp(-u_it) | e_i] and E[u_it | e_i] under y_it = x'b + alpha_i + v_it - u_it,
## alpha_i ~ N(0, sig_r^2), v ~ N(0, sig_v^2), u_it ~ N+(0, sig_u,it^2) (A96, A97).
## Given alpha_i the firm's observations are independent normal-half-normal, so
## the posterior is a 1-D integral over alpha_i. Its density is log-concave
## (normal prior times log-concave NHN terms), so adaptive Gauss-Hermite centred
## at the mode, scaled by the curvature there, converges fast.
##
##   e       residuals y - x'b, oriented so u enters negatively, any row order
##   id      firm of each row
##   sig_u   scalar or one per row (TRE_Z); sig_v, sig_r scalars
## Returns list(U = E[exp(-u)|e_i], u = E[u|e_i]), one per row, in e's order.
.tre_posterior_te <- function(e, id, sig_u, sig_v, sig_r, n_nodes = 64L) {
  n <- length(e)
  su <- rep_len(as.numeric(sig_u), n)
  s <- sqrt(su^2 + sig_v^2)
  lam <- su / sig_v
  sig_r <- abs(as.numeric(sig_r))     # the likelihood is symmetric in its sign
  if (!(sig_r > 1e-8 * max(s))) {     # alpha degenerate at 0: cross-sectional NHN
    mu <- -e * su^2 / s^2; ss <- su * sig_v / s
    return(list(U = .te_battese_coelli(mu, ss), u = .jlms_u(mu, ss)))
  }
  gh <- .gauss_hermite_nodes(n_nodes)
  U <- u <- rep(NA_real_, n)
  for (r in split(seq_len(n), factor(id, levels = unique(id)))) {
    ei <- e[r]; si <- s[r]; li <- lam[r]; ui <- su[r]
    ## log posterior kernel of alpha, and its curvature
    lk <- function(a) dnorm(a, 0, sig_r, log = TRUE) +
      vapply(a, function(aa) {
        z <- (ei - aa) / si
        sum(dnorm(z, log = TRUE) - log(si) + pnorm(-li * z, log.p = TRUE))
      }, 1)
    B <- max(abs(ei)) + 10 * (sig_r + max(si))
    m <- stats::optimize(lk, c(-B, B), maximum = TRUE, tol = 1e-10)$maximum
    z <- li * (m - ei) / si
    M <- exp(dnorm(z, log = TRUE) - pnorm(z, log.p = TRUE))
    sd_a <- 1 / sqrt(1 / sig_r^2 + sum(1 / si^2 + (li / si)^2 * .mills_curv(M, z)))
    a <- m + sqrt(2) * sd_a * gh$nodes
    lw <- lk(a) + gh$nodes^2 + log(gh$weights)
    p <- exp(lw - max(lw)); p <- p / sum(p)
    ## given alpha: u_it | e_it - alpha ~ N+(mu*, sig*^2)
    ss <- ui * sig_v / si
    mu <- -outer(ei, a, "-") * (ui^2 / si^2)      # T x K
    U[r] <- as.numeric(.te_battese_coelli(mu, ss) %*% p)
    u[r] <- as.numeric(.jlms_u(mu, ss) %*% p)
  }
  list(U = U, u = u)
}


## ---- shared by psfm()'s TRE / TRE_Z / GTRE / GTRE_Z branches --------------

## The bobyqa -> psoptim -> optim stages of psfm()'s "_Z" models and ttsfm(). `lower(s, differ)`
## gives the lower bounds around s; differ = NULL means unbounded slopes.
.sfa_staged_optimize <- function(fn, start_v, lower, maxit.bobyqa, rand.psoptim, maxit.psoptim,
                             PSopt, maxit.optim, optHessian, Method, verbose) {
  bob <- opt.bobyqa(
    fn = fn, start_v = start_v, lower.bobyqa = lower(start_v, NULL),
    maxit.bobyqa = maxit.bobyqa, bob.TF = TRUE, verbose = verbose
  )
  s <- bob$start_v
  pso <- opt.psoptim(
    fn = fn, s, lower.psoptim = lower(s, 10), upper.psoptim = c(s + 10),
    rand.psoptim = rand.psoptim, maxit.psoptim = maxit.psoptim,
    psopt.TF = PSopt, verbose = verbose
  )
  s <- pso$start_v
  fin <- opt.optim(
    fn = fn, start_v = s, lower.optim = lower(s, 1), upper.optim = c(s + 1),
    maxit.optim = maxit.optim, opt.TF = optHessian, method = Method,
    optHessian = optHessian, verbose = verbose
  )
  opt <- fin$opt
  if (optHessian == FALSE) {
    opt <- if (PSopt == TRUE) pso$opt00 else .as_optim(bob$bob1)
  }
  list(opt = opt, start_v = fin$start_v, bob1 = bob$bob1, opt00 = pso$opt00)
}

## Fill the 3 x p table; the missing-SE warning is raised here (A65).
.psfm_fill_out <- function(out, opt, optHessian, model_name, unusable, inverse = solve) {
  st_err <- if (unusable || optHessian == FALSE) {
    rep(NA, length(opt$par))
  } else {
    ## A singular but non-zero Hessian makes solve() error; keep the fit (A65).
    tryCatch(suppressWarnings(.sfa_se_from_var(diag(inverse(opt$hessian)))),
      error = function(e) rep(NA_real_, length(opt$par))
    )
  }
  out[1, ] <- opt$par
  out[2, ] <- st_err
  out[3, ] <- opt$par / st_err
  sm <- if (optHessian == TRUE) {
    .se_missing_report(out["st_err", ], colnames(out), opt$hessian,
      paste0("psfm(model_name = \"", model_name, "\"): ")
    )
  } else {
    NULL
  }
  if (!is.null(sm)) warning(sm$message, call. = FALSE)
  list(out = out, sm = sm)
}

.psfm_re_results <- function(out, opt, data, total_time, start_v, model_name, formula,
                             U, H = NULL, call) {
  structure(c(
    list(out = t(out), opt = c(opt), data = data, total_time = total_time,
         start_v = start_v, model_name = model_name, formula = formula, U = U),
    if (!is.null(H)) list(H = H),
    list(coefficients = .out_row(out, "par"), std.errors = .out_row(out, "st_err"),
         t.values = .out_row(out, "t-val"), call = call)
  ), class = "sfareg")
}

## bobyqa -> psoptim -> optim inside one fixed box, for selsfm() and ivsfm().
.sfa_box_optimize <- function(fn, start_v, lower, upper, maxit.bobyqa, rand.psoptim,
                              maxit.psoptim, PSopt, maxit.optim, optHessian, Method, verbose) {
  bob <- opt.bobyqa(
    fn = fn, start_v = start_v, lower.bobyqa = lower, upper.bobyqa = upper,
    maxit.bobyqa = maxit.bobyqa, bob.TF = TRUE, rhobeg = NA, rhoend = NA, verbose = verbose
  )
  pso <- opt.psoptim(
    fn = fn, bob$start_v, lower.psoptim = lower, upper.psoptim = upper,
    rand.psoptim = rand.psoptim, maxit.psoptim = maxit.psoptim,
    psopt.TF = PSopt, rand.order = FALSE, verbose = verbose
  )
  fin <- opt.optim(
    fn = fn, start_v = pso$start_v, lower.optim = lower, upper.optim = upper,
    maxit.optim = maxit.optim, opt.TF = optHessian, method = Method,
    optHessian = TRUE, verbose = verbose
  )
  opt <- fin$opt
  if (optHessian == FALSE) {
    opt <- if (PSopt == TRUE) pso$opt00 else .as_optim(bob$bob1)
  }
  list(opt = opt, start_v = fin$start_v)
}

## Standard errors from the inverse Hessian. A singular Hessian makes solve()
## error; the fit is kept and the errors reported as missing (A53, A65).
.hessian_se <- function(opt, optHessian) {
  if (optHessian == FALSE || isTRUE(as.numeric(sum(colMeans(opt$hessian))) == 0)) {
    return(rep(NA, length(opt$par)))
  }
  tryCatch(suppressWarnings(sqrt(diag(solve(opt$hessian)))),
    error = function(e) rep(NA_real_, length(opt$par))
  )
}

## Draws and firm-level lists for the simulated panel models. One INDEPENDENT
## block of draws per firm, randomized by shift rather than permutation (gaps J1
## and J2); within a firm the same draws serve every period. R_H is firm 1's
## block. `blocks` names the columns of each design matrix.
##
## Kept compact: y is one vector per firm and the draws one N x R matrix per
## component (d2 already absolute). .re_draw_eps() expands a firm's T x R
## matrix inside the likelihood, so a fit no longer holds 3 n x R copies.
.re_firm_data <- function(data, individual, N, y_var, halton_num, rand.gtre, sim_ctrl, blocks) {
  R <- if (isTRUE(is.numeric(halton_num))) halton_num else ceiling(sqrt(nrow(data))) + 100
  draws <- do.call(.gtre_halton_draws, c(list(N = N, R = R, rand.gtre = rand.gtre), sim_ctrl))
  indiv <- noquote(as.vector(unique(data[, c(individual)])))
  rows <- .firm_rows(data[, c(individual)], indiv)
  data_i <- lapply(rows, function(r) data[r, , drop = FALSE])
  t <- as.numeric(lengths(rows))
  comp <- function(k) matrix(unlist(lapply(draws, function(D) D[, k]), use.names = FALSE), N, R, byrow = TRUE)
  list(
    R = R, R_H = draws[[1L]], indiv = indiv, t = t, data_i = data_i, rows = rows,
    d1 = comp(1L), d2 = abs(comp(2L)),
    y = lapply(data_i, function(d) d[, y_var]),
    blocks = lapply(blocks, function(v) lapply(data_i, function(d) as.matrix(d[, v, drop = FALSE])))
  )
}

## Row indices of each firm, in the order of `indiv`: the same sets, in the same
## order, as which(id == indiv[ii]) for each ii, in one pass instead of N.
## unclass() keeps match() from deparsing a "noquote" numeric table to strings;
## a missing id matches no firm, as `==` gives NA for it.
.firm_rows <- function(id, indiv) {
  g <- match(id, unclass(indiv))
  g[is.na(id)] <- NA_integer_
  unname(split(seq_along(id), factor(g, levels = seq_along(indiv))))
}

## A firm's T x R error matrix y - a * d1 + b * d2 (b = NULL drops the d2 term),
## element for element the arithmetic the stored T x R copies used to give:
## (y_t - a*d1_r) + b*d2_r, with a and b the scalar products the caller forms.
.re_draw_eps <- function(y, a_d1, b_d2 = NULL) {
  Ti <- length(y)
  e <- matrix(y, Ti, length(a_d1)) - rep(a_d1, each = Ti)
  if (is.null(b_d2)) e else e + rep(b_d2, each = Ti)
}

## The exact objective of TRE and TRE_Z, around .tre_quad_loglik(). `unpack` maps
## the model's own parameters to (beta, lam, sig, sig_r); x[positive] must be > 0.
.tre_quad_objective <- function(unpack, positive, y, X, gid, N, inefdec_n, gh, bail, cap) {
  function(x, per_obs = FALSE) {
    if (!all(is.finite(x)) || x[positive] <= 0) {
      return(if (isTRUE(per_obs)) rep(-bail, N) else bail)
    }
    p <- unpack(x)
    e <- inefdec_n * (y - as.vector(X %*% p$beta))
    ll <- .tre_quad_loglik(e, gid, N, p$lam, p$sig, p$sig_r, gh)
    if (isTRUE(per_obs)) return(ll)
    ll[!is.finite(ll)] <- -cap(x)
    -sum(ll)
  }
}
