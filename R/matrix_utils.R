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
      stop(fn, "(): `", nm, "` must be a single positive number of ",
        "iterations. ",
        "Got ", paste(utils::capture.output(utils::str(v)), collapse = " "),
        ".",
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
  positive <- Xsvd$d > max(tol * Xsvd$d[1L], 0)
  if (all(positive)) {
    Xsvd$v %*% (1 / Xsvd$d * t(Xsvd$u))
  } else if (!any(positive)) {
    array(0, dim(X)[2L:1L])
  } else {
    Xsvd$v[, positive, drop = FALSE] %*% ((1 / Xsvd$d[positive]) * t(Xsvd$u[,
      positive,
      drop = FALSE
    ]))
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
.hessian_stencil_at_bound <- function(par, lower, ndeps = 1e-3, units = NULL) {
  if (length(lower) != length(par)) {
    return(rep(FALSE, length(par)))
  }
  if (!is.null(units)) ndeps <- ndeps * units
  is.finite(lower) & (par - lower) <= 2 * ndeps
}

## solve(), in the parameters' units where .opt_optim() recorded any, so that
## very different units alone do not make a Hessian look singular.
.solve_hessian <- function(h, units = attr(h, "units")) {
  if (is.null(units)) {
    return(solve(h))
  }
  uu <- outer(units, units)
  solve(h * uu) * uu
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
    paste0(
      "For a scale that has collapsed onto its lower bound see ",
      "tt_boundary_report(). "
    )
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
  if (any(lo)) {
    out[lo] <- log(stats::dnorm(z[lo]) - z[lo] * stats::pnorm(-
      z[lo]))
  }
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


## Gauss-Legendre nodes and weights on (0, 1), memoised on n.
.GL_CACHE <- new.env(parent = emptyenv())

.gauss_legendre_01 <- function(n = 64L) {
  n <- as.integer(n)
  if (n < 5L) stop("n must be at least 5.", call. = FALSE)
  key <- as.character(n)
  hit <- .GL_CACHE[[key]]
  if (!is.null(hit)) {
    return(hit)
  }
  ## Newton's method on P_n from the Tricomi starting points, O(n^2), with
  ## weights 2 / ((1 - x^2) P_n'(x)^2). The Golub-Welsch eigen() this replaces
  ## is O(n^3): .thn_m_for() asks for up to 4096 nodes, one size per lambda
  ## band, and a tHN fit that wandered to large lambda spent minutes in
  ## eigen() (about 80 s for n = 4096 alone).
  .legendre <- function(x) {
    p0 <- rep(1, length(x))
    p1 <- x
    for (j in 2:n) {
      p2 <- ((2 * j - 1) * x * p1 - (j - 1) * p0) / j
      p0 <- p1
      p1 <- p2
    }
    list(p = p1, dp = n * (x * p1 - p0) / (x * x - 1))
  }
  x <- cos(pi * (seq_len(n) - 0.25) / (n + 0.5))
  for (it in seq_len(100L)) {
    L <- .legendre(x)
    dx <- L$p / L$dp
    x <- x - dx
    if (max(abs(dx)) < 1e-15) break
  }
  dp <- .legendre(x)$dp
  w <- 2 / ((1 - x * x) * dp * dp)
  ord <- order(x)
  out <- list(
    nodes = (x[ord] + 1) / 2,
    weights = w[ord] / 2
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
    log_terms[r] <- log(gh$weights[r]) + sum(pnorm(upper - sc * s_nodes[r],
      log.p = TRUE
    ))
  }
  m <- max(log_terms)
  (m + log(sum(exp(log_terms - m)))) - 0.5 * log(pi)
}


## log P(Z <= upper) for Z ~ N(0, I + c 11') as the integral over z of phi(z)
## prod_t Phi(upper_t - sqrt(c) z), by 10-node Gauss-Legendre on panels doubling
## out from the log-concave integrand's mode.
.log_mvn_cdf_rank1_panels <- function(upper, c, gl) {
  upper <- as.numeric(upper)
  if (length(upper) == 0L) {
    return(0)
  }
  if (c < 1e-14) {
    return(sum(pnorm(upper, log.p = TRUE)))
  }
  sc <- sqrt(c)
  g <- function(z) {
    stats::dnorm(z, log = TRUE) +
      if (length(z) == 1L) {
        sum(stats::pnorm(upper - sc * z, log.p = TRUE))
      } else {
        colSums(matrix(stats::pnorm(outer(upper, sc * z, "-"), log.p = TRUE),
          nrow = length(upper)
        ))
      }
  }
  z <- 0
  for (it in 1:100) {
    x <- upper - sc * z
    M <- exp(stats::dnorm(x, log = TRUE) - stats::pnorm(x, log.p = TRUE))
    g1 <- -z - sc * sum(M)
    g2 <- -1 - c * sum(.mills_curv(M, x))
    step <- -g1 / g2
    g0 <- g(z)
    while (g(z + step) < g0 - 1e-12 * abs(g0) && abs(step) > 1e-14) {
      step <-
        step / 2
    }
    z <- z + step
    if (abs(step) < 1e-11) break
  }
  x <- upper - sc * z
  s <- 1 / sqrt(1 + c * sum(.mills_curv(exp(stats::dnorm(x,
    log = TRUE
  ) - stats::pnorm(x, log.p = TRUE)), x)))
  gz <- g(z)
  ## Panel edges at z +- s (2^j - 1); each side stops at the first edge 35 log
  ## units below the mode.
  J <- vapply(c(-1, 1), function(sd) {
    ed <- g(z + sd * s * (2^(1:60) - 1))
    k <- which(!(ed > gz - 35))
    if (length(k)) k[1L] else 60L
  }, 1L)
  zz <- ww <- NULL
  for (sd in 1:2) {
    for (j in seq_len(J[sd])) {
      w <- s * 2^(j - 1)
      zz <- c(zz, z + c(-1, 1)[sd] * (w - s + w * gl$nodes))
      ww <- c(ww, w * gl$weights)
    }
  }
  L <- g(zz) + log(ww)
  m <- max(L)
  m + log(sum(exp(L - m)))
}


## Helper: log density of the within-transformed disturbance vector for
## psfm()'s TFE model (replaces mnormt::dmnorm() for this special case)
.log_within_mvn_density <- function(eps_star, sigma2) {
  m <- length(eps_star)
  q <- sum(eps_star^2) + sum(eps_star)^2
  -0.5 * m * log(2 * pi) - 0.5 * m * log(sigma2) + 0.5 * log(m + 1) - q / (2 *
    sigma2)
}


## Helper: cross-sectional intercept-only normal-half-normal (Aigner, Lovell &
## Schmidt 1977) MLE, with Hessian-based standard errors.
.fit_nhn_intercept <- function(
  y, inefdec_n = 1, maxit.bobyqa = 200,
  maxit.psoptim = 20,
  maxit.optim = 100, PSopt = FALSE,
  verbose = FALSE
) {
  like_fn <- function(x) {
    sigma_v <- x[1]
    sigma_u <- x[2]
    intercept <- x[3]
    if (!is.finite(sigma_v) || !is.finite(sigma_u) || sigma_v <= 0 || sigma_u <=
      0) {
      return(1e12)
    }
    eps <- inefdec_n * (y - intercept)
    sigmaSq <- sigma_v * sigma_v + sigma_u * sigma_u
    z <- -sigma_u * eps / (sigma_v * sqrt(sigmaSq))
    ll <- log(2) - 0.5 * log(2 * pi) - 0.5 * log(sigmaSq) - (eps * eps) / (2 *
      sigmaSq) + pnorm(z, log.p = TRUE)
    -sum(ll[is.finite(ll)])
  }
  ## A constant y (all-zero firm effects from a boundary random-effects fit)
  ## gave bobyqa a zero trust region and an error (gap A24).
  like_fn <- .with_units(like_fn, rep(.unit_of(sd(y)), 3))
  s0 <- sd(y) / sqrt(2)
  if (!is.finite(s0) || s0 < 1e-6 * min(1, .unit_of(sd(y)))) {
    s0 <- 1e-3 * max(
      1,
      abs(mean(y))
    )
  }
  start_v <- c(s0, s0, mean(y))
  lower_v <- c(.SFA_CONSTANTS$MIN_POSITIVE, .SFA_CONSTANTS$MIN_POSITIVE, -Inf)

  opt_bobyqa <- .opt_bobyqa(
    fn = like_fn, start_v = start_v, lower_bobyqa = lower_v,
    maxit.bobyqa = maxit.bobyqa, bob_tf = TRUE, verbose = verbose
  )
  start_v <- opt_bobyqa$start_v

  box <- .search_box(start_v, .SFA_CONSTANTS$BOX_PANEL, lower_v)
  opt_psoptim <- .opt_psoptim(
    fn = like_fn, start_v, lower_psoptim = box$lower, upper_psoptim = box$upper,
    maxit.psoptim = maxit.psoptim, psopt_tf = PSopt, verbose = verbose
  )
  start_v <- opt_psoptim$start_v

  opt_optim <- .opt_optim(
    fn = like_fn, start_v = start_v, lower_optim = lower_v,
    upper_optim = rep(Inf, 3),
    maxit.optim = maxit.optim, opt.TF = TRUE, method = "L-BFGS-B",
    optHessian = TRUE, verbose = verbose
  )
  opt <- opt_optim$opt
  list(par = opt$par, hessian = opt$hessian, value = opt$value)
}


## Helper: time-decay pattern B_it for psfm()'s error-components-frontier
## models (PL80/BC92/K1990/K1990modified), y_it = x_it'beta + v_it - B_it*u_i.
.build_bit <- function(
  model_name, t_i, Tref = NA_real_,
  decay_par = numeric(0)
) {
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
  vars_needed <- intersect(
    unique(c(all.vars(formula), individual)),
    names(data)
  )
  rows_ok <- stats::complete.cases(
    as.data.frame(data)[, vars_needed, drop = FALSE]
  )
  df_est <- data[rows_ok, , drop = FALSE]

  X <- tryCatch(stats::model.matrix(formula, data = df_est),
    error = function(e) NULL
  )
  if (is.null(X) || !ncol(X)) {
    return(NULL)
  }

  qx <- qr(X, tol = tol)
  pooled_drop <- if (qx$rank < ncol(X)) {
    colnames(X)[qx$pivot[(qx$rank +
      1L):ncol(X)]]
  } else {
    character(0)
  }

  ## Between-individual means of each column -- the design plm's
  ## error-components step actually inverts.
  idv <- as.character(df_est[[individual]])
  if (length(idv) != nrow(X)) {
    return(NULL)
  }
  Z <- rowsum(as.data.frame(X), group = idv, reorder = FALSE)
  Z <- as.matrix(Z / as.numeric(table(idv)[rownames(Z)]))

  qz <- qr(Z, tol = tol)
  between_drop <- if (qz$rank < ncol(Z)) {
    colnames(Z)[qz$pivot[(qz$rank +
      1L):ncol(Z)]]
  } else {
    character(0)
  }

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
      paste0(" (condition number ", format(chk$between_condition_number,
        digits = 3
      ), ")")
    } else {
      ""
    },
    ".\n",
    "  Linearly dependent in the starting-value step: ",
    paste(chk$between_drop, collapse = ", "), "\n",
    switch(action,
      "error" = paste0(
        paste0(
          "  Estimation stopped (collinear_action = \"error\"). ",
          "Options: simplify the\n"
        ),
        paste0(
          "  time controls (e.g. broader period groups or a time ",
          "trend), supply\n"
        ),
        paste0(
          "  start_val manually, or use collinear_action = ",
          "\"start_only\" to keep the\n"
        ),
        "  requested formula and drop these columns from initialization only."
      ),
      "warn_drop" = paste0(
        paste0(
          "  These columns were dropped from the model ",
          "(collinear_action = \"warn_drop\")."
        )
      ),
      "warn_drop_partial" = paste0(
        paste0(
          "  collinear_action = \"warn_drop\" could not remove these: ",
          "they are some\n"
        ),
        paste0(
          "  (not all) of the columns of a single factor term, and a ",
          "formula can only\n"
        ),
        "  drop the term whole, which would discard identified columns too.\n",
        "  They were therefore kept in the likelihood and dropped from the\n",
        paste0(
          "  starting-value regression only. To remove them from the ",
          "model, replace\n"
        ),
        "  the factor with explicit dummies for the periods you want, or use\n",
        "  broader period groups / a time trend."
      ),
      "start_only" = paste0(
        paste0(
          "  The likelihood is still estimated using the requested ",
          "formula; these\n"
        ),
        paste0(
          "  columns were dropped only from the starting-value ",
          "regression, and their\n"
        ),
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
  X <- tryCatch(stats::model.matrix(formula, data = data),
    error = function(e) NULL
  )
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
    pooled <- tryCatch(
      stats::coef(stats::lm(formula,
        data = as.data.frame(data)
      )),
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
    stop("`individual` must be a single column name given as a character ",
      "string.",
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

  ## A row with no unit, or no period when `time` is given, belongs to no
  ## panel cell. Kept, it became a unit of its own in some models (with NA
  ## scores) and stopped others with plm's or optim()'s message.
  .na_key <- is.na(as.vector(data[[individual]]))
  if (has_time) .na_key <- .na_key | is.na(as.vector(data[[time]]))
  if (all(.na_key)) {
    stop("every row of `data` has a missing `individual`",
      if (has_time) " or `time`" else "", " value.",
      call. = FALSE
    )
  }
  if (any(.na_key)) {
    warning("psfm(): dropped ", sum(.na_key), " row(s) with a missing `",
      individual, "`", if (has_time) paste0(" or `", time, "`") else "",
      " value.",
      call. = FALSE
    )
    data <- data[!.na_key, , drop = FALSE]
  }
  ## A unit observed twice in one period stopped with plm's or R's message
  ## ("duplicate 'row.names'", "incompatible dimensions") (#274).
  if (has_time) {
    .cell <- paste(as.vector(data[[individual]]), as.vector(data[[time]]),
      sep = "\r"
    )
    .dup <- anyDuplicated(.cell)
    if (.dup > 0L) {
      .rows <- which(.cell == .cell[.dup])
      stop("psfm(): unit `", individual, "` = ",
        format(as.vector(data[[individual]])[.dup]), " appears ",
        length(.rows), " times in period `", time, "` = ",
        format(as.vector(data[[time]])[.dup]), " (rows ",
        paste(rownames(data)[.rows], collapse = ", "), " of `data`). ",
        "Each unit can have one row per period.",
        call. = FALSE
      )
    }
  }

  ## Sort numerically where the column is numeric, so that period 10 follows
  ## period 9 rather than period 1.
  .time_rank <- function(v) {
    o <- tryCatch(.panel_time_numeric(v), error = function(e) NULL)
    if (is.null(o) || anyNA(o[!is.na(v)])) NULL else o
  }
  .norm_index <- function(v, time_like = FALSE) {
    ## A period column goes in time order, "t2" before "t10" and a factor's
    ## deliberate levels kept, wherever .panel_time_numeric() can tell it.
    if (time_like && !is.numeric(v)) {
      o <- .time_rank(v)
      if (!is.null(o)) {
        cv <- as.character(v)
        u <- unique(cv[!is.na(cv)])
        return(factor(cv, levels = u[order(o[match(u, cv)])]))
      }
    }
    if (is.factor(v)) v <- as.character(v)
    if (is.numeric(v)) {
      return(factor(v, levels = sort(unique(v))))
    }
    num <- suppressWarnings(as.numeric(v))
    if (!anyNA(num)) {
      ## Levels are the strings themselves, ordered by their value: rebuilt
      ## from the numbers, "001" became "1" and matched nothing.
      u <- unique(v)
      return(factor(v, levels = u[order(as.numeric(u))]))
    }
    factor(v)
  }

  ## Already indexed: the names are checked above and the data kept, but put
  ## in panel order. A pdata.frame subset by a permutation keeps that
  ## permutation, and "FD" and "TFE_WMLE" place their per-row scores by each
  ## unit's position among the stacked units, which needs every unit's rows
  ## contiguous. The index's own factors give plm's order; a column that is
  ## not part of the index is ordered as for a plain data frame.
  if (is_indexed) {
    .pidx <- attr(data, "index")
    .key <- function(col, pos) {
      if (length(.pidx) >= pos && identical(names(.pidx)[pos], col)) {
        as.integer(.pidx[[pos]])
      } else {
        as.integer(.norm_index(as.vector(data[[col]])))
      }
    }
    .ki <- .key(individual, 1L)
    .kt <- if (has_time) {
      .tcol <- if (length(.pidx) >= 2L && identical(
        names(.pidx)[2L],
        time
      )) {
        .pidx[[2L]]
      } else {
        data[[time]]
      }
      .tr <- .time_rank(.tcol)
      if (is.null(.tr)) .key(time, 2L) else .tr
    } else if (length(.pidx) >= 2L) {
      as.integer(.pidx[[2L]])
    } else {
      seq_len(nrow(data))
    }
    ord <- order(.ki, .kt)
    if (!identical(ord, seq_len(nrow(data)))) {
      data <- data[ord, , drop = FALSE]
      message(
        "psfm(): the rows were sorted by `", individual, "`",
        if (has_time) paste0(" and `", time, "`") else "",
        paste0(
          ". Efficiency scores and residuals follow the rows of $data ",
          "on the fit, "
        ),
        "not the order of the data supplied."
      )
    }
    return(data)
  }

  data[[individual]] <- .norm_index(data[[individual]])
  if (has_time) data[[time]] <- .norm_index(data[[time]], time_like = TRUE)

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
  if (nrow(out) == nrow(data) && !(same(individual) && (!has_time ||
    same(time)))) {
    message(
      "psfm(): the rows were sorted by `", individual, "`",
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
## `w` is b - a, passed by a caller that knows it exactly: a narrow interval
## is phi(midpoint) * w, where the two log-CDFs would cancel.
.log_pnorm_diff <- function(a, b, w = b - a) {
  use_upper <- (a + b) > 0
  la <- ifelse(use_upper, pnorm(-b, log.p = TRUE), pnorm(a, log.p = TRUE))
  lb <- ifelse(use_upper, pnorm(-a, log.p = TRUE), pnorm(b, log.p = TRUE))
  out <- lb + log(-expm1(pmin(la - lb, -.Machine$double.eps)))
  w <- rep_len(w, length(out))
  nar <- which(is.finite(w) & w > 0 & w < 1e-6 & w * abs(a) < 1e-4)
  out[nar] <- stats::dnorm((a[nar] + b[nar]) / 2, log = TRUE) + log(w[nar])
  out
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
    stop("`n_units`, `n_draws` and `dim` must all be at least 1.",
      call. = FALSE
    )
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
    "halton" = randtoolbox::halton(n_need + burn,
      dim = dim, start = 1,
      normal = FALSE
    ),
    "sobol" = randtoolbox::sobol(n_need + burn,
      dim = dim, scrambling = scrambling,
      seed = if (is.null(seed)) 4711L else as.integer(seed),
      normal = FALSE, init = TRUE
    ),
    "torus" = if (is.null(prime)) {
      randtoolbox::torus(n_need + burn, dim = dim, normal = FALSE)
    } else {
      randtoolbox::torus(n_need + burn,
        dim = dim, prime = prime,
        normal = FALSE
      )
    },
    "uniform" = matrix(stats::runif((n_need + burn) * dim), ncol = dim)
  )
  raw <- matrix(as.numeric(raw), ncol = dim)
  if (burn > 0L && nrow(raw) > burn) raw <- raw[-seq_len(burn), , drop = FALSE]
  raw <- raw[seq_len(n_need), , drop = FALSE]

  ## RANDOMIZE BY SHIFTING, for the deterministic sequences.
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
  ## Below z = -40 the two log-CDFs cancel; there the Mills-ratio series gives
  ## the same ratio stably.
  far <- !is.na(z) & z < -40
  if (any(far)) {
    zf <- rep_len(z, length(out))[far]
    sf <- rep_len(sigma_star, length(out))[far]
    ser <- function(x) {
      w <- 1 / (x * x)
      log1p(w * (-1 + w * (3 + w * (-15 + 105 * w))))
    }
    out[far] <- exp(-log1p(-sf / zf) + ser(zf - sf) - ser(zf))
  }
  pmin(pmax(out, 0), 1)
}


## Seed a hard model from a simpler fitted one, matching parameters by name.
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
      "were used.",
      call. = FALSE
    )
    return(start_v)
  }

  vals <- stats::setNames(as.numeric(src[, "par"]), rownames(src))
  vals <- vals[is.finite(vals)]
  hit <- intersect(tgt, names(vals))

  if (!length(hit)) {
    warning("start_from: the fitted ", from$model_name, " model shares no ",
      "parameter NAMES with ", model_name, " (", paste(tgt, collapse = ", "),
      "), so nothing could be carried over and the default starting values ",
      "were used.",
      call. = FALSE
    )
    return(start_v)
  }
  start_v[match(hit, tgt)] <- vals[hit]
  if (!quiet) {
    message(
      "start_from: carried ", length(hit), " of ", length(tgt),
      " starting values from the ", from$model_name, " fit (",
      paste(hit, collapse = ", "), ")."
    )
  }
  start_v
}

## Truncated-normal posterior of u at moment-based (COLS, CMLE) estimates of an
## NHN or NE model; NULL for other models or a zero inefficiency scale.
.cols_u_posterior <- function(model_name, eps, sigma_u, sigma_v) {
  if (!(model_name %in% c("NHN", "NE")) || !(sigma_u > 0)) {
    return(NULL)
  }
  s2u <- sigma_u^2
  s2v <- sigma_v^2
  if (model_name == "NHN") {
    list(
      mu_star = -eps * s2u / (s2u + s2v),
      sigma_star = rep_len(sigma_u * sigma_v / sqrt(s2u + s2v), length(eps))
    )
  } else {
    list(mu_star = -eps - s2v / sigma_u, sigma_star = rep_len(
      sigma_v,
      length(eps)
    ))
  }
}

.jlms_u <- function(mu_star, sigma_star) {
  sigma_star <- pmax(sigma_star, .SFA_CONSTANTS$MIN_POSITIVE)
  z <- mu_star / sigma_star
  out <- mu_star + sigma_star * exp(dnorm(z, log = TRUE) - pnorm(z,
    log.p = TRUE
  ))
  ## Below z = -40, mu* and sigma* lambda(z) cancel; the Mills-ratio series
  ## gives sigma* (z + lambda(z)).
  far <- !is.na(z) & z < -40
  if (any(far)) {
    zf <- rep_len(z, length(out))[far]
    sf <- rep_len(sigma_star, length(out))[far]
    w <- 1 / (zf * zf)
    tt <- 1 + w * (-3 + w * (15 + w * (-105 + w * (945 - 10395 * w))))
    out[far] <- sf * tt / (-zf * (1 - w * tt))
  }
  pmax(out, 0)
}


## Composed density by multiple importance sampling over both components.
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
    stop("`level` must be a single number strictly between 0 and 1.",
      call. = FALSE
    )
  }
  sigma_star <- pmax(sigma_star, .SFA_CONSTANTS$MIN_POSITIVE)
  n <- max(length(mu_star), length(sigma_star))
  mu_star <- rep_len(mu_star, n)
  sigma_star <- rep_len(sigma_star, n)

  alpha <- 1 - level
  log_a <- pnorm(mu_star / sigma_star, log.p = TRUE)

  lower <- mu_star + sigma_star *
    qnorm(log(1 - alpha / 2) + log_a, lower.tail = FALSE, log.p = TRUE)
  upper <- mu_star + sigma_star *
    qnorm(log(alpha / 2) + log_a, lower.tail = FALSE, log.p = TRUE)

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

  ## rowsum(reorder = FALSE) returns the groups in order of appearance.
  ids <- as.integer(unique(gid))
  score_curv <- function(alpha, curv = TRUE) {
    e <- r - alpha[gid]
    a <- -ls * e
    m <- exp(dnorm(a, log = TRUE) - pnorm(a, log.p = TRUE))
    m[!is.finite(m)] <- 0
    g <- numeric(ngroups)
    if (!curv) {
      g[ids] <- rowsum(e / s2 + ls * m, gid, reorder = FALSE)[, 1L]
      return(list(g = g))
    }
    ## m(a + m) is the truncated-normal variance factor, in [0, 1] on paper.
    w <- m * (a + m)
    w[!is.finite(w)] <- 0
    w[w < 0] <- 0
    w[w > 1] <- 1
    sums <- rowsum(cbind(e / s2 + ls * m, -1 / s2 - (ls * ls) * w), gid,
      reorder = FALSE
    )
    h <- g
    g[ids] <- sums[, 1L]
    h[ids] <- sums[, 2L]
    list(g = g, h = h)
  }

  n_i <- .gsum(rep(1, length(r)), gid, ngroups)
  lo <- .gsum(r, gid, ngroups) / pmax(n_i, 1) ## score > 0 here, by construction
  hi <- lo
  need <- rep(TRUE, ngroups) ## still to be bracketed from above
  step <- max(4 * sigma * (1 + lambda), 1e-6)
  for (k in seq_len(80L)) {
    hi[need] <- hi[need] + step
    need <- score_curv(hi, curv = FALSE)$g >= 0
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
    isTRUE(isSymmetric(S,
      tol = sqrt(.Machine$double.eps),
      check.attributes = FALSE
    ))) {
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

## n draws from N(0, Sigma) truncated to the negative orthant.
.rtmvn_neg_orthant <- function(n, Sigma, burn = 100L) {
  d <- nrow(Sigma)
  P <- solve(Sigma)
  sd_c <- 1 / sqrt(diag(P))
  X <- matrix(-sqrt(diag(Sigma)), n, d, byrow = TRUE)
  for (s in seq_len(burn)) {
    for (j in seq_len(d)) {
      mu <- -as.numeric(X[, -j, drop = FALSE] %*% P[-j, j]) / P[j, j]
      X[, j] <- truncnorm::rtruncnorm(n,
        a = -Inf, b = 0, mean = mu,
        sd = sd_c[j]
      )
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

  # Return as a formula, in the caller's formula environment so variables local
  # to the calling function still resolve
  as.formula(paste(parts, collapse = " | "),
    env = environment(input_val)
  )
}


## No model here has an offset slot: the design matrices are built by name, so
## an offset() term would be dropped without a word. Only a call to offset()
## counts: a data column named `offset` is a regressor.
.reject_offset <- function(formula, fn) {
  has_offset_call <- function(e) {
    is.call(e) && (identical(e[[1L]], as.name("offset")) ||
      identical(e[[1L]], quote(stats::offset)) ||
      any(vapply(as.list(e), has_offset_call, logical(1))))
  }
  if (inherits(formula, "formula") && has_offset_call(formula)) {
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
    if (!k || length(nm) < k) {
      return(integer(0))
    }
    Filter(
      function(i) identical(nm[i - 1L + seq_len(k)], cc),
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
  if (is.name(lhs)) {
    as.character(lhs)
  } else {
    paste(deparse(lhs,
      width.cutoff = 500L
    ), collapse = "")
  }
}

## Evaluate a transformed response once and carry it as a column named by
## .response_name(), so code that looks the response up by name finds it.
.add_response_column <- function(
  formula, data,
  y_var = .response_name(formula)
) {
  if (y_var %in% names(data)) {
    return(data)
  }
  data[[y_var]] <- eval(
    formula[[2L]], as.data.frame(data),
    environment(formula)
  )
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


## optim() applies lower/upper for "L-BFGS-B" only.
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
      paste0(
        "and upper bounds this package relies on only for ",
        "\"L-BFGS-B\"; with any "
      ),
      paste0(
        "other method it warns and then optimizes WITHOUT them, which ",
        "can drive a "
      ),
      "scale parameter to or below zero. Use Method = \"L-BFGS-B\".",
      call. = FALSE
    )
  }
  invisible(Method)
}

## Pipe segments and named determinant arguments are two ways of writing the
## same thing.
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
    collapse = " "
  )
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
      } else {
        " is not a determinant argument"
      })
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
        " = ~ z1 + z2`.",
        call. = FALSE
      )
    }
  }

  f <- Formula::Formula(formula)
  n_parts <- length(f)[2]

  ## Both routes for one block. Refusing is the only safe answer -- silently
  ## preferring one would make the formula a caller reads differ from the
  ## model that was fitted. Same wording as sfm()'s own guard.
  for (a in names(given)) {
    if (n_parts >= slots[[a]] + 1L) {
      stop(entry, "(): the determinants of this block are given twice, once ",
        "in ",
        "`formula` as pipe segment ", slots[[a]], " and once by `", a,
        "`. Give it once.",
        call. = FALSE
      )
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
  twin <- c(
    NHN = "NHN_Z", NE = "NE_Z", ZISF = "ZISF_Z", LCM = "LCM_Z",
    TRE = "TRE_Z", GTRE = "GTRE_Z"
  )
  max_twin <- if (identical(model_name, "GTRE")) 3L else 2L
  if (rhs_parts > max_twin || !model_name %in% c(names(twin), "NTN")) {
    return("")
  }
  z <- paste(deparse(stats::formula(f, lhs = 0, rhs = 2)[[2]]), collapse = " ")
  out <- character(0)
  if (model_name %in% names(twin)) {
    what <- switch(model_name,
      NHN = ,
      NE = ,
      TRE = "sigma_u",
      ZISF = "the probability of full efficiency",
      LCM = "the class probabilities",
      GTRE = "sigma_u and, in a third part, sigma_h"
    )
    out <- paste0(
      "For determinants of ", what, ", keep the formula and use model_name = ",
      "\"",
      twin[[model_name]], "\"."
    )
  }
  if (model_name == "NTN") {
    out <- paste0(
      "For determinants of sigma_u, drop the pipe and use uhet = ",
      "~ ", z, "."
    )
  }
  if (model_name %in% c("NHN", "NE", "NTN")) {
    out <- c(out, paste0(
      "For determinants of the mean of inefficiency (Battese and Coelli 1995, ",
      "the meaning of frontier's pipe), drop the pipe and use ",
      "model_name = \"NTN\" with muhet = ~ ", z, "."
    ))
  }
  paste0("\n", paste(out, collapse = "\n"))
}


.check_model_formula_pipes <- function(formula, model_name, named_z = FALSE) {
  ## 1. Map model names to their maximum ALLOWED RHS parts (pipes + 1) 1 pipe
  ## = 2 parts, 2 pipes = 3 parts, 0 pipes = 1 part
  max_parts_map <- c(
    # --- 0 Pipes Allowed (1 Part) ---
    "TFE" = 1, "TFE_WMLE" = 1, "GTRE_SEQ1" = 1,
    "GTRE_SEQ2" = 1, "SSFE" = 1, "PL80" = 1,
    "BC92" = 1, "K1990" = 1, "K1990modified" = 1,
    "PL80_MVTN" = 1,
    "NR" = 1, "THT" = 1, "NTN" = 1,
    "NG" = 1, "ZISF" = 1, "NNAK" = 1,
    "LCM" = 1, "LCM_CN" = 1,
    "NHN" = 1, "NE" = 1, "NU" = 1,
    "NGE" = 1, "NLN" = 1, "NW" = 1,
    "tHN" = 1, "TSL" = 1, "NB" = 1,
    "NGB2" = 1,
    "TRE" = 1, "GTRE" = 1, "GTRE_FML" = 1,
    "CSS" = 1, "LS" = 1,
    "SSRE" = 1, "SSCRE" = 1, "KSS" = 1,

    # --- 1 Pipe Allowed (2 Parts) ---
    "TRE_Z" = 2, "FD" = 2, "ZISF_Z" = 2,
    "NHN_Z" = 2, "NE_Z" = 2, "LCM_Z" = 2,

    # --- 2 Pipes Allowed (3 Parts) ---
    "GTRE_Z" = 3, "TTNE" = 3, "TTHN" = 3,
    "TTNLS" = 3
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
      "The '", model_name, "' model allows a maximum of ", max_pipes,
      " pipe separator(s) (", allowed_parts, " parts).\n",
      "Found ", (rhs_parts - 1), " pipe separator(s) (", rhs_parts, " parts) ",
      "instead.",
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

  invisible(TRUE)
}


## ACOLS root selection (Parmeter and Zhao 2023).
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
  if (!is.finite(sv2) || sv2 <= 0) {
    return(-Inf)
  }
  sg <- sqrt(sv2 + su^2)
  ep <- (e - sqrt(2 / pi) * su) / sg
  sum(stats::dnorm(ep, log = TRUE) +
    stats::pnorm(-(su / sqrt(sv2)) * ep, log.p = TRUE)) - length(e) * log(sg)
}

.abs_mom_ll_ne <- function(lam, e, r2) {
  su <- sqrt(r2 / (1 + lam^2))
  sv <- lam * su
  if (!is.finite(su) || su <= 0 || sv <= 0) {
    return(-Inf)
  }
  ep <- e - su
  sum(-log(su) + ep / su + sv^2 / (2 * su^2) +
    stats::pnorm(-ep / sv - sv / su, log.p = TRUE))
}

## Solve g(t) = 0 on [lo, hi] by a grid sweep and bracketed refinement.
.abs_mom_solve <- function(g, ll, e, r2, lo, hi, ngrid = 257L) {
  gr <- seq(lo, hi, length.out = ngrid)
  gv <- vapply(gr, g, 0, e = e, r2 = r2)
  gv[!is.finite(gv)] <- NA_real_
  s <- which(diff(sign(gv)) != 0 & !is.na(gv[-ngrid]) & !is.na(gv[-1L]))
  if (!length(s)) {
    j <- which.min(gv^2)
    if (!length(j)) {
      return(list(root = lo, n_roots = 0L))
    }
    a <- gr[max(1L, j - 1L)]
    b <- gr[min(ngrid, j + 1L)]
    r <- if (b <= a) {
      gr[j]
    } else {
      stats::optimize(function(z) g(z, e, r2)^2, c(a, b), tol = 1e-10)$minimum
    }
    return(list(root = r, n_roots = 0L))
  }
  rt <- vapply(s, function(i) {
    stats::uniroot(g, c(gr[i], gr[i + 1L]), e = e, r2 = r2, tol = 1e-10)$root
  }, 0)
  r <- if (length(rt) == 1L) {
    rt
  } else {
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

  ## ACOLS: first absolute moment in place of the third.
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
      sol <- .abs_mom_solve(
        .abs_mom_nhn, .abs_mom_ll_nhn, e, m2,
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
          sigma_u = su, extra = NULL, eu = su * sqrt(2 / pi),
          vu = su^2 * (1 - 2 / pi)
        )
      },
      "NE" = {
        su <- if (wrong) 0 else (-m3 / 2)^(1 / 3)
        list(
          sigma_v = sqrt(max(m2 - su^2, .Machine$double.eps)),
          sigma_u = su, extra = NULL, eu = su, vu = su^2
        )
      },
      "NG" = {
        k4 <- m4 - 3 * m2^2
        bad <- wrong || !is.finite(k4) || k4 <= 0
        su <- if (bad) 0 else -k4 / (3 * m3)
        ## No admissible solution: the shape is not estimated, so NA rather
        ## than a placeholder that reads as an estimate.
        sh <- if (bad || su <= 0) NA_real_ else -m3 / (2 * su^3)
        vu <- if (is.na(sh)) 0 else sh * su^2
        list(
          sigma_v = sqrt(max(m2 - vu, .Machine$double.eps)),
          sigma_u = su, extra = c(mu = sh), eu = if (is.na(sh)) 0 else sh * su,
          vu = vu, k4_bad = !wrong && bad
        )
      },
      ## Carree (2002) binomial inefficiency, by corrected OLS.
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
          list(
            sigma_v = sqrt(max(m2, .Machine$double.eps)), sigma_u = 0,
            extra = c(n_bin = NA_real_, p_bin = NA_real_), eu = 0
          )
        } else {
          list(
            sigma_v = sqrt(max(m2 - nb * pp * (1 - pp), .Machine$double.eps)),
            sigma_u = sqrt(nb * pp * (1 - pp)),
            extra = c(n_bin = nb, p_bin = pp), eu = nb * pp
          )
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

  ## No admissible solution although the skew is right: NG's fourth cumulant
  ## is not positive, or (the Type II failure of Olson, Schmidt and Waldman)
  ## the implied Var(u) exceeds m2, so sigma_v^2 would be negative and
  ## sigma_v is only its floor.
  ng_k4_bad <- isTRUE(pars$k4_bad)
  type_ii <- !wrong && !ng_k4_bad && isTRUE(pars$vu > m2)

  ## The only coefficient COLS corrects. OLS slopes are already consistent.
  b_cols <- b
  shifted <- integer(0)
  if (!is.na(intercept_col) && intercept_col >= 1 && intercept_col <=
    length(b)) {
    b_cols[intercept_col] <- b[intercept_col] + pars$eu
    shifted <- intercept_col
  } else if (n > 0L && ncol(X) > 0L && all(!is.na(b)) && is.finite(pars$eu)) {
    ## No intercept column, but the columns may still span a constant, as a
    ## full set of factor dummies does (`y ~ 0 + f + x`). The frontier then
    ## moves up by E[u] all the same, through the combination of coefficients
    ## that represents the constant; without it a cell-means frontier stayed
    ## at the OLS line.
    c1 <- stats::lm.fit(X, rep(1, n))
    if (max(abs(c1$residuals)) < 1e-8) {
      cc <- c1$coefficients
      cc[!is.finite(cc) | abs(cc) < 1e-10] <- 0
      b_cols <- b + pars$eu * cc
      shifted <- which(cc != 0)
    }
  }

  ## Slope standard errors are the ordinary OLS ones and are valid as such.
  s2 <- sum(e^2) / (n - k)
  R <- qr.R(fit$qr)
  V <- tryCatch(chol2inv(R) * s2, error = function(err) matrix(NA_real_, k, k))
  se_b <- .sfa_se_from_var(diag(V))
  if (length(shifted)) se_b[shifted] <- NA_real_

  list(
    beta = b_cols, se_beta = se_b, sigma_v = pars$sigma_v,
    sigma_u = pars$sigma_u, extra = pars$extra, eu = pars$eu,
    residuals = as.numeric(Y - X %*% b_cols), wrong_skew = wrong,
    ng_k4_bad = ng_k4_bad, type_ii = type_ii,
    moments = c(m2 = m2, m3 = m3, m4 = m4), moment = moment, n_roots = n_roots
  )
}


## log Phi(z) + z^2/2, without ever forming either term.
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
  e <- rep_len(e, n)
  sv <- rep_len(sv, n)
  cc <- rep_len(cc, n)
  z <- -e / sv - cc * sv
  hi <- z > .SFA_CONSTANTS$NE_TILT_SWITCH
  out <- numeric(n)
  if (any(!hi)) out[!hi] <- -e[!hi]^2 / (2 * sv[!hi]^2) + .log_phi_tilt(z[!hi])
  if (any(hi)) {
    out[hi] <- cc[hi] * e[hi] + cc[hi]^2 * sv[hi]^2 / 2 + stats::pnorm(z[hi],
      log.p = TRUE
    )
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

## log(sum_j exp(M[i, j])) for each row of a matrix.
.log_row_sum_exp <- function(M) {
  M <- as.matrix(M)
  ## Row maxima; max.col() is exact under "first" and about 4x faster (#191).
  mx <- if (nrow(M) && ncol(M) && !anyNA(M)) {
    M[cbind(seq_len(nrow(M)), max.col(M, ties.method = "first"))]
  } else {
    do.call(pmax, c(lapply(seq_len(ncol(M)), function(j) M[, j]), na.rm = TRUE))
  }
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
  vu <- (-m3 / g1)^(2 / 3) ## the variance of u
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
## See the note in notes/code_history/sfm.md.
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
  eu_hn <- if (is.finite(k3) && k3 < 0) {
    sqrt(2 / pi) * (k3 / kk)^(1 /
      3)
  } else {
    NA_real_
  }
  eu <- if (is.finite(eu_hn) && eu_hn > 0) eu_hn else 0.5 * sd_e
  eu <- min(max(eu, 1e-3 * min(1, .unit_of(sd_e))), 10 * sd_e)
  mk <- function(sv, su, k) {
    if (!all(is.finite(c(sv, su, k))) || sv <= 0 || su <= 0 || k <= 0) {
      return(NULL)
    }
    b0 <- if (is.na(beta_0_st)) {
      NULL
    } else {
      unname(beta_0_st) + su * gamma(1 + 1 /
        k)
    }
    unname(c(sv, su, k, b0, beta_hat))
  }
  cands <- list()
  for (k in k_grid) {
    g1 <- gamma(1 + 1 / k)
    vk <- gamma(1 + 2 / k) - g1^2 ## the variance of u over sigma_u^2
    su <- eu / g1
    cands <- c(cands, list(mk(
      sqrt(max(k2 - vk * su^2, (0.05 * sd_e)^2)), su,
      k
    )))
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
  eu_hn <- if (is.finite(k3) && k3 < 0) {
    sqrt(2 / pi) * (k3 / kk)^(1 /
      3)
  } else {
    NA_real_
  }
  eu <- if (is.finite(eu_hn) && eu_hn > 0) eu_hn else 0.5 * sd_e
  eu <- min(max(eu, 1e-3 * min(1, .unit_of(sd_e))), 10 * sd_e)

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


## Starting values for the normal-Nakagami model (issue #30).
.nnak_start_candidates <- function(epsilon_hat, beta_0_st, beta_hat,
                                   mu_grid = c(
                                     0.01, 0.03, 0.1, 0.25, 0.5, 1,
                                     2
                                   ),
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
  eu_hn <- if (is.finite(k3) && k3 < 0) {
    sqrt(2 / pi) * (k3 / kk)^(1 /
      3)
  } else {
    NA_real_
  }
  eu <- if (is.finite(eu_hn) && eu_hn > 0) eu_hn else 0.5 * sd_e
  eu <- min(max(eu, 1e-3 * min(1, .unit_of(sd_e))), 10 * sd_e)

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
  ## The E[u] anchor above makes sigma_u tiny at small shape.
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


## TRUE when one composite error of a two-step GTRE fit has no variance, up to
## rounding error relative to the other.
.no_composite_variance <- function(s2, other) {
  is.finite(s2) && s2 <= 1e-12 * max(other, 0, na.rm = TRUE)
}

.warn_no_composite_variance <- function(model_name, uv, hr) {
  one <- function(what, gamma, s2, scales) {
    warning("psfm(model_name = \"", model_name, "\"): the ", what, " ",
      "variance is estimated as zero in this sample, so ", s2, " and both ",
      "scales behind it (", scales, ") are zero and ", gamma, ", the ",
      "inefficiency share of that variance, is not identified. It is ",
      "reported as NA.",
      call. = FALSE
    )
  }
  if (hr) {
    one(
      "between-firm (persistent)", "gamma_hr", "sigmaSq_hr",
      "sigma_h and sigma_r"
    )
  }
  if (uv) {
    one(
      "within-firm (transient)", "gamma_uv", "sigmaSq_uv",
      "sigma_u and sigma_v"
    )
  }
}

## Helper: the GTRE two-step (moment) decomposition
.gtre_two_step <- function(epsilon_hat, alpha_hat, beta_0_st, inefdec_n = 1) {
  ## pi - 4 < 0, so k < 0 and k*m3 >= 0 given the min(0, .) truncation below;
  ## the fractional powers stay real.
  ## The moments are taken in the production orientation: a cost frontier's
  ## residuals (inefdec_n = -1) are flipped first, so their inefficiency shows
  ## as negative skew, and the intercept shift is flipped back.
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
  e <- lvl(inefdec_n * as.numeric(epsilon_hat))
  a <- lvl(inefdec_n * as.numeric(alpha_hat))
  ## No variation in a series: its inefficiency share is 0/0.
  if (.no_composite_variance(e$sigmaSq, a$sigmaSq)) e$gamma <- NA_real_
  if (.no_composite_variance(a$sigmaSq, e$sigmaSq)) a$gamma <- NA_real_
  list(
    gamma_uv = e$gamma, sigmaSq_uv = e$sigmaSq,
    gamma_hr = a$gamma, sigmaSq_hr = a$sigmaSq,
    beta_0 = beta_0_st + inefdec_n * (e$shift + a$shift)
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
  ab <- a + BigT * b
  s2h <- sig_h^2
  s2u <- sig_u^2

  ## Lambda = V - V A' Sig^{-1} A V in closed form, with no differences of
  ## near-equal terms: they lost every digit once sig_v / sig_u fell to 1e-7.
  q <- -s2h * s2u / ab ## first row, off the diagonal
  e <- s2u^2 * b / (a * ab) ## off-diagonal of the T-block
  if (!is.finite(e) || e <= 0) {
    return(NULL)
  }
  w <- c(q / sqrt(e), rep(sqrt(e), BigT))
  D <- c(s2h * sig_r^2 / b, rep(s2u * sig_v^2 / a, BigT))
  if (any(!is.finite(D)) || any(D <= 0)) {
    return(NULL)
  }

  ## R = V A' Sig^{-1}: equal to Lambda A' Sigma^{-1}, without inverting the
  ## noise covariance Sigma, which is singular as sig_v goes to zero.
  OneT <- matrix(1, BigT, 1)
  EyeT <- diag(BigT)
  A <- -cbind(OneT, EyeT)
  V <- diag(c(s2h, rep(s2u, BigT)))
  Sig <- a * EyeT + b * tcrossprod(OneT)
  sig_i <- EyeT / a - (b / (a * ab)) * tcrossprod(OneT)
  R <- V %*% t(A) %*% sig_i

  list(
    Sig = .safe_symmetrize(Sig), R = R, w = w, D = D,
    log_c = -(BigT + 1) * log(2)
  )
}

## log Phi_q(z; 0, D + w w') for every firm at once, by the rank-one reduction:
## with X = sqrt(D) xi + w eta, Pr(X <= z) = E_eta[ prod_j Phi((z_j - w_j
## eta)/sqrt(D_j)) ].
##
## Trapezoid rule on each firm's support. The integrand's log is concave with
## curvature between 1 and K = 1 + sum(w^2 / D), so at spacing h the error is
## about 2 exp(-2 pi^2 / (h^2 K)); h sqrt(K) = 0.85 puts it near 1e-11. NULL
## when that takes more than `max_nodes`.
.log_csn_cdf_rank1 <- function(Z, w, D, max_nodes = 400) {
  n <- nrow(Z)
  sd <- sqrt(D)
  a <- w / sd
  K <- 1 + sum(a * a)
  if (!is.finite(K) || sqrt(K) > max_nodes) {
    return(NULL)
  }
  Zs <- Z / rep(sd, each = n)
  g <- function(eta) {
    x <- Zs - outer(eta, a)
    lp <- stats::pnorm(x, log.p = TRUE)
    M <- exp(stats::dnorm(x, log = TRUE) - lp)
    list(
      g0 = -0.5 * eta^2 + rowSums(lp), g1 = -eta - as.vector(M %*% a),
      g2 = -1 - as.vector(.mills_curv(M, x) %*% (a * a))
    )
  }
  ## The mode, roughly: it only places the support.
  eta <- numeric(n)
  for (it in 1:25) {
    d <- g(eta)
    step <- -d$g1 / d$g2
    if (!all(is.finite(step))) {
      return(NULL)
    }
    eta <- eta + step
    if (max(abs(step) * sqrt(-d$g2)) < 0.05) break
  }
  top <- g(eta)$g0
  ## Where the log falls 37 below the top. Curvature of at least 1 puts 8.7
  ## outside that, and Newton on a concave function stays outside.
  end <- function(side) {
    e <- eta + side * 8.7
    for (i in 1:3) {
      d <- g(e)
      s <- which(d$g0 < top - 37)
      e[s] <- e[s] - ((d$g0 - top + 37) / d$g1)[s]
    }
    e
  }
  lo <- end(-1)
  wd <- end(1) - lo
  m <- ceiling(max(wd) * sqrt(K) / 0.85)
  if (!is.finite(m) || m > max_nodes) {
    return(NULL)
  }
  e <- lo + outer(wd, (0:m) / m)
  L <- -0.5 * e * e - top
  for (j in seq_along(a)) {
    L <- L + stats::pnorm(Zs[, j] - a[j] * e, log.p = TRUE)
  }
  log(rowSums(exp(L))) + top + log(wd / m) - 0.5 * log(2 * pi)
}

## The same probability for every firm by composite quadrature over eta, on the
## log-concave integrand's support (35 log units below its mode) broken at every
## factor's step; stays accurate as sqrt(D) shrinks.
.log_csn_cdf_rank1_panels <- function(Z, w, D) {
  n <- nrow(Z)
  sd <- sqrt(D)
  ## A factor whose step is narrower than 1e-8 in eta acts as a bound on eta,
  ## not as a factor.
  hard <- w != 0 & sd / abs(w) < 1e-8
  lo <- rep(-Inf, n)
  hi <- rep(Inf, n)
  for (jj in which(hard)) {
    b <- Z[, jj] / w[jj]
    if (w[jj] > 0) hi <- pmin(hi, b) else lo <- pmax(lo, b)
  }
  ws <- w[!hard]
  sds <- sd[!hard]
  Zs <- Z[, !hard, drop = FALSE]
  a <- ws / sds
  g_r <- function(r, eta) {
    stats::dnorm(eta, log = TRUE) + rowSums(matrix(stats::pnorm(
      (Zs[r, , drop = FALSE] - outer(eta, ws)) / rep(sds, each = length(r)),
      log.p = TRUE
    ), length(r)))
  }
  g <- function(eta) g_r(seq_len(n), eta)
  grad <- function(eta) {
    x <- (Zs - outer(eta, ws)) / rep(sds, each = n)
    M <- exp(stats::dnorm(x, log = TRUE) - stats::pnorm(x, log.p = TRUE))
    list(g1 = -eta - as.vector(M %*% a), g2 = -1 - as.vector(.mills_curv(
      M,
      x
    ) %*% (a * a)))
  }
  eta <- rep(0, n)
  ge <- g(eta)
  for (it in 1:100) {
    d <- grad(eta)
    step <- -d$g1 / d$g2
    step[!is.finite(step)] <- 0
    for (k in 1:40) {
      gn <- g(eta + step)
      bad <- !(gn >= ge - 1e-12 * abs(ge))
      bad[is.na(bad)] <- TRUE
      if (!any(bad)) break
      step[bad] <- step[bad] / 2
    }
    eta <- eta + step
    ge <- gn
    if (max(abs(step)) < 1e-10) break
  }
  ## The log-concave integrand's maximum on [lo, hi] is its mode clamped there;
  ## the first panel is no wider than the curvature's scale or, at a bound, the
  ## slope's.
  eta <- pmin(pmax(eta, lo), hi)
  ge <- g(eta)
  d <- grad(eta)
  s <- pmin(1 / sqrt(-d$g2), ifelse(eta == lo | eta == hi, 1 / abs(d$g1), Inf))
  s[!is.finite(s) | s <= 0] <- 1
  edge <- function(sd_i, j) eta + c(-1, 1)[sd_i] * s * (2^j - 1)
  J <- matrix(60L, n, 2L)
  for (sd_i in 1:2) {
    open <- rep(TRUE, n)
    for (j in 1:60) {
      e <- edge(sd_i, j)
      drop <- (!(g(e) > ge - 35) | e <= lo | e >= hi) & open
      J[drop, sd_i] <- j
      open <- open & !drop
      if (!any(open)) break
    }
  }
  ## Composite Gauss-Legendre on the support found above, broken at the mode and
  ## 1 to 30 curvature scales from it, and at each factor's step and 1 to 100
  ## step widths (sd_j /
  ## |w_j|) either side.
  a0 <- pmax(eta - s * (2^J[, 1] - 1), lo)
  b0 <- pmin(eta + s * (2^J[, 2] - 1), hi)
  k_br <- c(-100, -10, -1, 0, 1, 10, 100)
  B <- cbind(a0, b0, eta + outer(s, c(-30, -10, -3, -1, 1, 3, 10, 30)))
  for (jj in which(ws != 0)) {
    B <- cbind(
      B,
      Zs[, jj] / ws[jj] + outer(rep(sds[jj] / abs(ws[jj]), n), k_br)
    )
  }
  B <- pmin(pmax(B, a0), b0)
  B <- t(apply(B, 1L, sort))
  integ <- function(r, q) {
    gq <- .gauss_legendre_01(q)
    lw <- B[r, -1L, drop = FALSE] - B[r, -ncol(B), drop = FALSE]
    L <- lapply(seq_along(gq$nodes), function(k) {
      ETA <- B[r, -ncol(B), drop = FALSE] + lw * gq$nodes[k]
      G <- stats::dnorm(ETA, log = TRUE)
      for (jj in seq_along(ws)) {
        G <- G + stats::pnorm(
          (Zs[r, jj] - ws[jj] * ETA) / sds[jj],
          log.p = TRUE
        )
      }
      G + log(lw * gq$weights[k])
    })
    L <- do.call(cbind, L)
    m <- apply(L, 1L, max)
    m + log(rowSums(exp(L - m)))
  }
  out <- integ(seq_len(n), 10L)
  prev <- integ(seq_len(n), 5L)
  ## Gauss-Legendre error falls so fast in q that 5 and 10 nodes agreeing to
  ## 1e-6 leaves 10 within 1e-10.
  for (q in c(20L, 40L)) {
    r <- which(!(abs(out - prev) < if (q == 20L) 1e-6 else 1e-10))
    if (!length(r)) break
    prev <- out
    out[r] <- integ(r, q)
  }
  out[!(a0 < b0)] <- -Inf
  out[lo >= hi] <- -Inf
  out
}

## Negative summed log-likelihood. `gid` is an integer group id in 1..ngroups
## whose rows are already ordered within firm; the panel must be balanced.
.csn_gtre_loglik <- function(
  par, Y, X, gid, ngroups, BigT,
  per_obs = FALSE
) {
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
  ## dmnorm() prints the error of its own chol() even inside tryCatch(), so
  ## the same factorization is tried quietly first (#316).
  pd <- tryCatch(
    is.matrix(chol((P$Sig + t(P$Sig)) / 2)),
    error = function(e) FALSE
  )
  if (!pd) {
    return(.bail())
  }
  ld <- tryCatch(
    mnormt::dmnorm(E,
      mean = rep(0, BigT), varcov = P$Sig,
      log = TRUE
    ),
    error = function(e) NULL
  )
  if (is.null(ld) || any(!is.finite(ld))) {
    return(.bail())
  }

  ## CDF term. Rank-one reduction, evaluated for all firms at once.
  Z <- E %*% t(P$R) ## ngroups x (T+1)
  ## The panels where a small sigma_v would need too many nodes.
  lp <- tryCatch(
    {
      l <- .log_csn_cdf_rank1(Z, P$w, P$D)
      if (is.null(l)) .log_csn_cdf_rank1_panels(Z, P$w, P$D) else l
    },
    error = function(e) NULL
  )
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
      return(list(par = cand, val = tryCatch(fn(cand),
        error = function(e) Inf
      )))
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
      return(list(par = cand, val = tryCatch(fn(cand),
        error = function(e) Inf
      )))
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


## log((A + B)/2) for two log-densities, on the density scale.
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

## Log of each firm's simulated density, all firms at once. The products are
## formed in levels, and a firm whose mean underflows is redone in logs.
.re_sim_logmean_stacked <- function(
  E, lam, sig, first, t, floor,
  clip = FALSE
) {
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
  m <- vapply(seq_len(nrow(cp)), function(i) mean(cp[i, ]), numeric(1))
  out <- log(m)
  low <- which(is.finite(m) & m < 1e-280)
  if (length(low)) {
    gid <- rep(seq_along(first), times = t)
    k <- gid %in% low
    z <- E / sig
    ll <- log(2 / sig) + dnorm(z, log = TRUE) + pnorm(-E * lam / sig,
      log.p = TRUE
    )
    lp <- rowsum(ll[k, , drop = FALSE], gid[k], reorder = FALSE)
    out[low] <- .log_row_sum_exp(lp) - log(ncol(E))
  }
  out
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
    if (!is.finite(zz) || !is.finite(a) || a <= 0) {
      return(NA_real_)
    }
    g <- function(t) (a - 1) * log(t) - t^2 / 2 - zz * t
    ## g'(t) = (a-1)/t - t - z.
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
    if (!is.finite(val) || val <= 0) {
      return(NA_real_)
    }
    -zz^2 / 4 - lgamma(a) + gmax + log(val)
  }, numeric(1))
}

## log D_nu(z) for nu < 0, in pure R (gap A25 retired gsl).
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
  ## replaced.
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

## log D_nu(z) + z^2/4, for nu < 0.
.log_pcf_scaled <- function(nu, z) {
  z <- as.numeric(z)
  nu <- rep_len(as.numeric(nu), length(z))
  p <- -nu
  big <- is.finite(z) & is.finite(p) & p > 0 & z > 1e3 & z^2 > 1e3 * (p + 2)^2
  out <- rep(NA_real_, length(z))
  small <- which(!big)
  if (length(small)) {
    out[small] <- .log_pcf(
      nu[small],
      z[small]
    ) + z[small]^2 / 4
  }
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

## log D_nu(z) - z^2/4, for nu < 0.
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

## log of [e^((z+a)^2/4) D_nu(z+a)] / [e^(z^2/4) D_nu(z)].
.log_pcf_scaled_ratio <- function(nu, z, a) {
  z <- as.numeric(z)
  a <- rep_len(as.numeric(a), length(z))
  nu <- rep_len(as.numeric(nu), length(z))
  out <- rep(NA_real_, length(z))
  neg <- which(z < 0)
  pos <- which(!(z < 0))
  if (length(neg)) {
    out[neg] <- .log_pcf_w(nu[neg], z[neg] + a[neg]) - .log_pcf_w(
      nu[neg],
      z[neg]
    ) +
      a[neg] * z[neg] + a[neg]^2 / 2
  }
  if (length(pos)) {
    out[pos] <- .log_pcf_scaled(
      nu[pos],
      z[pos] + a[pos]
    ) - .log_pcf_scaled(nu[pos], z[pos])
  }
  out
}

## The integral as a series in z: the sum over k of
## (-z)^k / k! 2^((p+k)/2 - 1) Gamma((p+k)/2), with the
## even and odd terms each by T_(k+2) = T_k z^2 (p+k) / ((k+1)(k+2)). Returns
## the log D value and the cancellation ratio sum|terms| / |sum|.
.pcf_series <- function(p, z) {
  a <- abs(z)
  K <- 2L * ceiling(max(z^2 / 2 + sqrt(z^4 / 4 + p * z^2) + 12 * a + 12 *
    sqrt(p) + 60) / 2)
  l_t0 <- (p / 2 - 1) * log(2) + lgamma(p / 2)
  l_t1 <- ifelse(a > 0, log(pmax(
    a,
    1e-300
  )) + (p - 1) / 2 * log(2) + lgamma((p + 1) / 2), -Inf)
  m <- pmax(l_t0, l_t1)
  se <- exp(l_t0 - m)
  so <- exp(l_t1 - m)
  te <- se
  to <- so
  z2 <- a^2
  for (k in seq(0L, K - 2L, by = 2L)) {
    te <- te * z2 * (p + k) / ((k + 1) * (k + 2))
    to <- to * z2 * (p + k + 1) / ((k + 2) * (k + 3))
    ## Stop once no sum can change: every term is below its sum's last bit,
    ## and the terms at least halve from here on (their ratio falls in k for
    ## k >= 2). The rest of the loop would add nothing, to the last digit.
    if (k %% 16L == 14L) {
      last <- se + te == se & so + to == so &
        z2 * (p + k + 1) < 0.5 * (k + 1) * (k + 2)
      if (isTRUE(all(last))) break
    }
    se <- se + te
    so <- so + to
  }
  net <- se - sign(z) * so
  list(
    val = -z^2 / 4 - lgamma(p) + m + log(pmax(net, 0)),
    ratio = (se + so) / net
  )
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
  t0 <- ifelse(z > 0, 2 * p / (z + sqrt(z^2 + 4 * p)),
    (-z + sqrt(z^2 + 4 * p)) / 2
  )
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
  l_a <- lgamma(p) - p * log(z)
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
  l_j <- .pcf_trap(kfun, s, sig)
  -z^2 / 4 - lgamma(p) + l_a + log1p(-exp(l_j - l_a))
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
    stop("'", arg, "' must be a single value, not ", length(x), ".",
      call. = FALSE
    )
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
      "In sfa write ", arg, " = \"", a, "\" (normal noise, ",
      .SFA_DIST_LABEL[[a]],
      " inefficiency).\n  Valid choices (case does not matter): ",
      paste(choices, collapse = ", "),
      call. = FALSE
    )
  }

  ## Rank suggestions by edit distance and offer at most two.
  dd <- utils::adist(tolower(x), lo)[1, ]
  near <- choices[order(dd)][seq_len(min(2L, length(choices)))]
  near <- near[sort(dd)[seq_along(near)] <= max(2, ceiling(nchar(x) / 2))]
  stop("'", arg, "' = \"", x, "\" is not a recognized choice.",
    if (length(near)) {
      paste0(" Did you mean ", paste0("\"", near, "\"",
        collapse = " or "
      ), "?")
    } else {
      ""
    },
    "\n  Valid choices (case does not matter): ", paste(choices,
      collapse = ", "
    ),
    call. = FALSE
  )
}

## log(1 + e^x), overflowing at neither end. Same values as the ifelse() form,
## each branch computed only where it is used (#191).
.log1pexp <- function(x) {
  out <- log1p(exp(x))
  pos <- !is.na(x) & x > 0
  out[pos] <- x[pos] + log1p(exp(-x[pos]))
  out[is.na(x)] <- NA_real_
  out
}

## Generalized beta of the second kind.
.gb2_ld <- function(u, sigma, nu, psi, tau, log_u = log(u)) {
  lz <- log_u - log(sigma)
  log(psi) - log(sigma) - lbeta(tau / psi, nu / psi) - (tau / psi) * log(nu) +
    (tau - 1) * lz - ((tau + nu) / psi) * .log1pexp(psi * lz - log(nu))
}

## log(qbeta(p, a, b)) far in the lower tail, from p = w^a / (a B(a, b)), and
## NA elsewhere. qbeta() itself loses digits there and then underflows, though
## w^(1 / psi) need not be small (#305).
.log_qbeta_low <- function(p, a, b) {
  lw <- (log(p) + log(a) + lbeta(a, b)) / a
  lw[!(lw < -40 - log1p(b))] <- NA
  lw
}

## The quantile, through the beta.
.gb2_q <- function(p, sigma, nu, psi, tau) {
  ## 1 - w is taken from the MIRRORED beta rather than by subtracting w from 1.
  a <- tau / psi
  b <- nu / psi
  ## Split where w reaches 1/2, not where p does: with the beta piled up at 0,
  ## 1 - (1 - w) left few digits of w and the likelihood was jagged (#305).
  lo <- p <= stats::pbeta(0.5, a, b)
  ## Keep p's dimensions: the simulated path passes a matrix of draws.
  w <- p
  omw <- p
  if (any(lo)) {
    w[lo] <- suppressWarnings(stats::qbeta(p[lo], a, b))
    omw[lo] <- 1 - w[lo]
  }
  if (any(!lo)) {
    omw[!lo] <- suppressWarnings(
      stats::qbeta(p[!lo], b, a, lower.tail = FALSE)
    )
    w[!lo] <- 1 - omw[!lo]
  }
  out <- sigma * (nu * w / omw)^(1 / psi)
  ## Far down the lower tail qbeta() warns and is not used.
  lw <- .log_qbeta_low(p, a, b)
  z <- which(!is.na(lw))
  out[z] <- sigma * exp((log(nu) + lw[z]) / psi)
  out
}

## Its log, which stays finite where the quantile itself underflows.
.gb2_log_q <- function(p, sigma, nu, psi, tau) {
  out <- log(.gb2_q(p, sigma, nu, psi, tau))
  lw <- .log_qbeta_low(p, tau / psi, nu / psi)
  z <- which(!is.na(lw))
  out[z] <- log(sigma) + (log(nu) + lw[z]) / psi
  out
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

## The composed density for the GB2 inefficiency.

## Nodes per proposal.
.GB2_NODES <- 512L

## Where the climb stops raising psi. Its limit is a density cut off at
## sigma_u, and the likelihood is nearly flat well before this.
.GB2_PSI_MAX <- 100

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
  u_av <- .gb2_q(gl$nodes, sigma_u, nu, psi, tau)
  ## On the log scale, so a node whose u underflows keeps its mass (#305).
  lu_av <- .gb2_log_q(gl$nodes, sigma_u, nu, psi, tau)
  la_av <- .gb2_ld(u_av, sigma_u, nu, psi, tau, log_u = lu_av)
  u_a <- matrix(rep(u_av, each = n), n, m)
  la_a <- matrix(rep(la_av, each = n), n, m)

  ## Proposal B. log1p() once per node, not once per cell (#191).
  l_c <- stats::pnorm(e / sigma_v, lower.tail = FALSE, log.p = TRUE)
  Tm <- stats::qnorm(l_c + matrix(rep(log1p(-gl$nodes), each = n), n, m),
    lower.tail = FALSE, log.p = TRUE
  )
  ## Rounding can leave this just below 0.
  u_b <- pmax(sigma_v * Tm - e, 0)

  u <- cbind(u_a, u_b)
  la <- cbind(la_a, .gb2_ld(u_b, sigma_u, nu, psi, tau)) # log a(u) = log f_U
  lphi <- stats::dnorm(e + u, 0, sigma_v, log = TRUE)
  lb <- lphi - l_c # log b(u)
  ## log[a phi / (a + b)] = la + lphi - logsumexp(la, lb)
  mx <- pmax(la, lb)
  lterm <- la + lphi - (mx + log1p(exp(-abs(la - lb))))
  lterm <- lterm + rep(c(lw, lw), each = n)
  lterm[!is.finite(lterm)] <- -Inf
  list(u = u, lterm = lterm, log_u_a = lu_av)
}

.log_d_gb2 <- function(e, sigma_v, sigma_u, nu, psi, tau) {
  p <- .gb2_parts(e, sigma_v, sigma_u, nu, psi, tau)
  if (all(!is.finite(p$u))) {
    return(rep(-1e6, length(e)))
  }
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

## Minus the log-likelihood of an NGB2 fit and its gradient, at z = (logs of
## the five positive parameters, beta). Each score is a posterior mean over
## the likelihood's own nodes (Fisher's identity).
.gb2_value_grad <- function(z, X, Y, inefdec_n, wts = NULL) {
  p <- exp(z[1:5])
  sv <- p[1]
  a <- p[5] / p[4]
  b <- p[3] / p[4]
  e <- as.numeric(inefdec_n * (Y - X %*% z[-(1:5)]))
  q <- suppressWarnings(.gb2_parts(e, sv, p[2], p[3], p[4], p[5]))
  lf <- .log_row_sum_exp(q$lterm)
  if (!all(is.finite(lf))) {
    return(list(value = 1e12, grad = rep(0, length(z))))
  }
  W <- exp(q$lterm - lf)
  u <- q$u
  lz <- cbind(
    matrix(rep(q$log_u_a, each = nrow(u)), nrow(u)),
    suppressWarnings(log(u[, -seq_along(q$log_u_a), drop = FALSE]))
  ) - log(p[2])
  off <- W == 0 | !is.finite(u) | !is.finite(lz)
  W[off] <- 0
  u[off] <- 0
  lz[off] <- 0
  L <- p[4] * lz - log(p[3])
  pl <- stats::plogis(L)
  E <- function(M) rowSums(W * M)
  e_l1 <- E(.log1pexp(L))
  e_pl <- E(pl)
  dg <- digamma(a + b)
  da <- digamma(a) - dg
  db <- digamma(b) - dg
  score <- cbind(
    E((e + u)^2) / sv^2 - 1,
    (p[5] + p[3]) * e_pl - p[5],
    (a + b) * e_pl - b * db - a - b * e_l1,
    1 + a * da + b * db + a * log(p[3]) + (a + b) * (e_l1 - p[4] * E(lz * pl)),
    p[5] * E(lz) - a * (da + log(p[3]) + e_l1),
    X * (inefdec_n * E(e + u) / sv^2)
  )
  w <- if (is.null(wts)) 1 else wts
  g <- -colSums(w * score)
  list(value = -sum(w * lf), grad = if (all(is.finite(g))) g else 0 * g)
}

## Climb the NGB2 likelihood from `par` with that gradient. The coefficients
## are searched in units of sigma_v over the size of their column, so the path
## does not depend on the units of y or x.
.gb2_climb <- function(par, X, Y, inefdec_n, wts = NULL, rounds = 4L) {
  X <- as.matrix(X)
  unit <- c(rep(1, 5), par[1] / sqrt(colMeans(X^2)))
  z <- c(log(par[1:5]), par[-(1:5)]) / unit
  if (!all(is.finite(z))) {
    return(NULL)
  }
  last <- list(z = NULL)
  at <- function(z) {
    if (!identical(z, last$z)) {
      last <<- c(
        list(z = z),
        .gb2_value_grad(z * unit, X, Y, inefdec_n, wts)
      )
    }
    last
  }
  k <- ncol(X)
  s <- log(par[1:5])
  lo <- pmin(c(s[1:2] - 20, log(c(1e-2, 1e-2, 1e-3))), s)
  hi <- pmax(c(s[1:2] + 20, log(c(1e8, .GB2_PSI_MAX, 100))), s)
  best <- NULL
  for (r in seq_len(rounds)) {
    o <- stats::nlminb(z,
      objective = function(z) at(z)$value,
      gradient = function(z) at(z)$grad * unit,
      lower = c(lo, rep(-Inf, k)), upper = c(hi, rep(Inf, k)),
      control = list(iter.max = 200, eval.max = 400)
    )
    if (!is.null(best) && o$objective > best$objective - 1e-6) break
    best <- o
    z <- o$par
  }
  z <- best$par * unit
  c(exp(z[1:5]), z[-(1:5)])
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
  pq <- c(
    10^-(12:2), .03, .05, .1, .15, .3, .5,
    .7, .85, .95, .99, 1 - 1e-3, 1 - 1e-6, 1 - 1e-9, 1 - 1e-12
  )
  med <- qf(0.5)
  off <- c(
    -8, -6, -4, -3, -2, -1.5, -1, -.75, -.5, -.25, 0,
    .25, .5, .75, 1, 1.5, 2, 3, 4, 6, 8
  )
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
  cm <- c(
    -12, -8, -6, -4, -3, -2, -1.5, -1, -.5, 0, .5, 1, 1.5, 2, 3, 4, 6, 8,
    12
  )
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
  .log_row_sum_exp(.nsml_quad_parts(
    e, sigma_v, model_name, sigma_u,
    shape
  )$lterm)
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

## Is a one-sided scale on zero because of wrong skew?
.wrong_skew_boundary <- function(resid, scale_hat, ref, model_name,
                                 rel_tol = 1e-2) {
  e <- as.numeric(resid)
  e <- e[is.finite(e)]
  if (length(e) < 4L || !is.finite(scale_hat) || !is.finite(ref) || ref <= 0) {
    return(list(wrong_skew = NA, at_bound = NA, m3 = NA_real_))
  }
  m3 <- mean((e - mean(e))^3)
  list(
    wrong_skew = m3 >= 0,
    at_bound = scale_hat / ref < rel_tol,
    m3 = m3
  )
}

## The skew messages report m3 of the production-oriented residuals, so on a
## cost fit they must say that the sign was flipped.
.skew_frame <- function(cost = FALSE) {
  if (isTRUE(cost)) {
    list(
      moment = "third central moment of the sign-flipped residuals",
      implies = paste0(
        "A cost frontier implies positive skew in its residuals, ",
        "which is negative skew once they are sign-flipped"
      ),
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
    paste0(
      " has collapsed to the boundary and the OLS residuals are skewed ",
      "the wrong "
    ),
    "way (", sf$moment, " ", signif(ws$m3, 3), " >= 0). ", sf$implies,
    ", and sfm() found no interior point with a higher likelihood from its ",
    "starts: the Type I failure of Olson, Schmidt and Waldman (1980). Wrong ",
    "skew makes the boundary a local maximum, not necessarily the global ",
    "one, so other starts (`start_val`) can still find a higher interior ",
    "maximum. Read it as ",
    "no evidence of inefficiency in these data rather than as an estimate of ",
    "zero, and treat the efficiency scores as uninformative. Inspect ",
    "$wrong_skew and $sigma_u_at_bound.",
    call. = FALSE
  )
}

## Helper: is the returned point a maximum? Newton decrement 0.5 g'H^-1 g over
## the coordinates clear of a bound; if a step predicts a real gain, polish
## (A62).
.stationarity_polish <- function(fn, opt, lower, tol = 1e-4) {
  u <- .units(fn, length(opt$par))
  if (!is.null(u)) {
    ## Work in par / units, so the differencing steps fit every coordinate.
    z <- opt
    z$par <- opt$par / u
    z$hessian <- matrix(opt$hessian, length(u)) * outer(u, u)
    r <- .stationarity_polish(function(p) fn(p * u), z, lower / u, tol)
    r$opt$par <- r$opt$par * u
    r$opt$hessian <- if (isTRUE(r$info$polished)) {
      structure(r$opt$hessian / outer(u, u), units = u)
    } else {
      opt$hessian
    }
    return(r)
  }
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
    tryCatch(
      0.5 * sum(g[free] * solve(
        opt$hessian[free, free, drop = FALSE],
        g[free]
      )),
      error = function(e) NA_real_
    )
  }
  ## A minimum of the negative log-likelihood at a lower bound needs a
  ## non-negative one-sided slope. Recorded, not acted on: see the note.
  info <- list(
    decrement = dec, grad_max = if (is.null(g)) NA_real_ else max(abs(g)),
    n_at_bound = sum(at_bound), at_bound = at_bound,
    bound_ok = if (is.null(g) || !any(at_bound)) {
      TRUE
    } else {
      all(g[at_bound] >= -tol * max(1, abs(opt$value)))
    },
    polished = FALSE, gain = 0
  )
  if (!is.finite(dec) || abs(dec) <= tol) {
    return(list(opt = opt, info = info))
  }

  ## Log scale for the positive parameters, where a ridge to a scale's infinity
  ## is walkable. Gradient only: a numDeriv Hessian on that ridge stalls it.
  pos <- which(is.finite(lower) & lower >= 0 & opt$par > 0)
  to_x <- function(z) {
    x <- z
    x[pos] <- exp(z[pos])
    x
  }
  fz <- function(z) fn(to_x(z))
  zl <- lower
  zl[pos] <- log(pmax(lower[pos], .Machine$double.xmin))
  ## Restarted while it gains: nlminb's "false convergence" stops are frequent
  ## here.
  for (round in 1:3) {
    z0 <- opt$par
    z0[pos] <- log(opt$par[pos])
    pol <- tryCatch(suppressWarnings(stats::nlminb(z0, fz,
      gradient = function(z) numDeriv::grad(fz, z), lower = zl,
      control = list(eval.max = 400, iter.max = 200)
    )), error = function(e) NULL)
    if (is.null(pol) || !is.finite(pol$objective) || pol$objective >=
      opt$value - 1e-6) {
      break
    }
    info$gain <- info$gain + opt$value - pol$objective
    info$polished <- TRUE
    opt$par <- to_x(pol$par)
    opt$value <- pol$objective
    opt$convergence <- pol$convergence
    opt$message <- paste(
      "polished by nlminb after a non-stationary stop:",
      pol$message
    )
  }
  if (info$polished) {
    opt$hessian <- tryCatch(stats::optimHess(opt$par, fn), error = function(e) {
      matrix(NA_real_, length(opt$par), length(opt$par))
    })
    ## The polish can have walked INTO a bound, so the free set is recomputed.
    pr2 <- opt$par
    h2 <- 1e-4 * abs(pr2) + 1e-4 * (abs(pr2) < sqrt(.Machine$double.eps / 7e-7))
    ab2 <- is.finite(lower) & (pr2 - lower) <= h2
    sd2 <- rep(NA_real_, length(pr2))
    sd2[ab2] <- 1
    g2 <- tryCatch(numDeriv::grad(fn, pr2, side = sd2),
      error = function(e) NULL
    )
    fr2 <- which(!ab2)
    info$n_at_bound_after <- sum(ab2)
    info$decrement_after <- if (is.null(g2) || !all(is.finite(g2))) {
      NA_real_
    } else if (!length(fr2)) {
      0
    } else {
      tryCatch(
        0.5 * sum(g2[fr2] * solve(
          opt$hessian[fr2, fr2, drop = FALSE],
          g2[fr2]
        )),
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
    paste0(
      " optim() also returned convergence code ", as.integer(conv),
      ", so it did not converge."
    )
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

## Variance-determinant block of a psfm() _Z fit, for marginal_effects().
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
  ## Locate the block BY NAME, not by position.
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
## firm.
.gtre_halton_draws <- function(N, R, rand.gtre = NULL,
                               burn = .SFA_CONSTANTS$HALTON_DISCARD,
                               clamp = 1e-6, sim_type = "halton",
                               antithetics = FALSE, scrambling = 0L,
                               prime = NULL) {
  ## Per-firm Halton uniforms, shared with the cross-sectional draw controls.
  UU <- .sml_draws(
    n_units = N, n_draws = R, dim = 2L, sim_type = sim_type,
    antithetics = antithetics, burn = burn,
    scrambling = scrambling, prime = prime, seed = rand.gtre,
    clamp = clamp
  )
  lapply(seq_len(N), function(ii) {
    cbind(stats::qnorm(UU[[1]][ii, ]), sqrt(2) * .erfinv(UU[[2]][ii, ]))
  })
}

## A persistent scale sitting on the zero boundary in a panel fit.
.sigma_v_corner <- function(sig_v, sig_u) {
  isTRUE(sig_v / sqrt(sig_u^2 + sig_v^2) < 1e-3)
}

## NR: the likelihood with sigma_v fixed near zero, maximized over sigma_u and
## beta from a start with every residual on or below the frontier (A27).
.nr_corner_probe <- function(like_fn, par, X, Y, inefdec_n) {
  sv0 <- 1e-6 * par[2]
  b <- par[-(1:2)]
  j <- which(apply(X, 2, function(x) all(x == x[1])))[1]
  if (!is.na(j)) {
    e <- inefdec_n * (as.numeric(Y) - as.numeric(X %*% b))
    b[j] <- b[j] + inefdec_n * max(e)
  }
  o <- tryCatch(
    .nlminb_u(c(par[2], b), function(th) like_fn(c(sv0, th)),
      lower = c(1e-8, rep(-Inf, length(b))), units = .units(
        like_fn,
        length(par)
      )[-1]
    ),
    error = function(e) NULL
  )
  if (is.null(o) || !is.finite(o$objective)) {
    return(NULL)
  }
  list(par = c(sv0, o$par), value = o$objective)
}

## The best fit near the sigma_v -> 0 corner, for a fit that already sits
## there. The log-CDF terms act as a barrier that keeps the frontier above the
## data, so sigma_v is walked down a grid, each fit seeding the next. NULL when
## the fit is not at the corner, the model has its own probe, or nothing beats
## it. See notes/code_history/sfm.md.
## Where sigma_v, sigma_u and the frontier sit in p, plus a start shifted above
## every observation. NULL for a model the corner walk does not cover.
.sv_corner_layout <- function(p, model_name, X, Y, inefdec_n, su_of = NULL) {
  i_sv <- switch(model_name,
    NHN = 1L,
    NE = ,
    NU = ,
    NGE = ,
    TSL = ,
    tHN = ,
    NHN_Z = ,
    NE_Z = 1L,
    THT = 2L,
    NULL
  )
  if (is.null(i_sv)) {
    return(NULL)
  }
  ## NHN carries lambda = sigma_u / sigma_v; the others sigma_v itself.
  is_lam <- identical(model_name, "NHN")
  su <- if (is_lam) {
    p[2]
  } else if (!is.null(su_of)) {
    su_of(p)
  } else {
    p[if (i_sv ==
      1L) {
      2L
    } else {
      1L
    }]
  }
  ratio <- if (is_lam) 1 / p[1] else p[i_sv] / su
  k <- ncol(X)
  i_b <- switch(model_name,
    THT = ,
    TSL = ,
    tHN = 3L + seq_len(k),
    NHN_Z = ,
    NE_Z = 1L + seq_len(k),
    2L + seq_len(k)
  )
  j0 <- which(apply(X, 2L, function(x) all(x == x[1L])))[1L]
  ## Start on the frontier side of every observation, or the first rung is flat.
  q <- p
  if (!is.na(j0)) {
    e <- inefdec_n * (Y - as.numeric(X %*% p[i_b]))
    q[i_b[j0]] <- q[i_b[j0]] + inefdec_n * max(e)
  }
  list(
    i_sv = i_sv, is_lam = is_lam, su = su, ratio = ratio, q = q,
    at = function(r) if (is_lam) 1 / r else r * su
  )
}

## corner = "always": one fit with sigma_v pinned near zero from the shifted
## start, as .nr_corner_probe() does.
.sv_corner_probe <- function(fn, opt, model_name, X, Y, inefdec_n, lower,
                             su_of = NULL, ratio = 1e-6) {
  L <- .sv_corner_layout(opt$par, model_name, X, Y, inefdec_n, su_of)
  if (is.null(L) || !is.finite(L$su) || L$su <= 0) {
    return(NULL)
  }
  r_lo <- if (L$is_lam) {
    1e-7
  } else {
    max(
      lower[L$i_sv],
      .Machine$double.xmin
    ) * (1 + 1e-6) / L$su
  }
  v <- L$at(max(ratio, r_lo))
  i_sv <- L$i_sv
  g <- function(z) fn(append(z, v, after = i_sv - 1L))
  u <- .units(fn, length(opt$par))
  o <- NULL
  for (pass in 1:3) {
    o1 <- tryCatch(suppressWarnings(.nlminb_u(
      if (is.null(o)) {
        L$q[-
          i_sv]
      } else {
        o$par
      }, g,
      lower = lower[-i_sv], units = u[-i_sv]
    )), error = function(e) NULL)
    if (is.null(o1) || !is.finite(o1$objective)) break
    done <- !is.null(o) && o1$objective > o$objective - 1e-6
    if (is.null(o) || o1$objective < o$objective) o <- o1
    if (done) break
  }
  if (is.null(o)) {
    return(NULL)
  }
  list(par = append(o$par, v, after = i_sv - 1L), value = o$objective)
}

.sv_corner_search <- function(fn, opt, model_name, X, Y, inefdec_n, lower,
                              su_of = NULL, ratios = c(
                                0.1, 0.03, 0.01, 3e-3,
                                1e-3, 1e-4, 1e-5
                              ),
                              interior = FALSE) {
  ## ratios: sigma_v / sigma_u along the walk, continued by decades to the
  ## bound. interior = TRUE walks from a fit that has not collapsed (corner =
  ## "always").
  p <- opt$par
  L <- .sv_corner_layout(p, model_name, X, Y, inefdec_n, su_of)
  if (is.null(L)) {
    return(NULL)
  }
  i_sv <- L$i_sv
  is_lam <- L$is_lam
  su <- L$su
  ratio <- L$ratio
  if (!is.finite(ratio) || (!interior && ratio > 0.02) || !is.finite(su) ||
    su <= 0) {
    return(NULL)
  }
  u <- .units(fn, length(p))
  at <- L$at
  q <- L$q
  ## The last rung is the bound itself.
  r_lo <- if (is_lam) {
    1e-7
  } else {
    max(
      lower[i_sv],
      .Machine$double.xmin
    ) * (1 + 1e-6) / su
  }
  ratios <- c(ratios[ratios > r_lo], 10^seq(-6, log10(max(r_lo, 1e-12)),
    by = -1
  ), r_lo)
  ratios <- unique(ratios[ratios >= r_lo])
  best <- NULL
  for (start in list(q, p)) {
    th <- start[-i_sv]
    for (r in ratios) {
      g <- function(z) fn(append(z, at(r), after = i_sv - 1L))
      o <- NULL
      for (pass in 1:3) {
        o1 <- tryCatch(suppressWarnings(.nlminb_u(if (is.null(o)) th else o$par,
          g,
          lower = lower[-i_sv], units = u[-i_sv]
        )), error = function(e) NULL)
        if (is.null(o1) || !is.finite(o1$objective)) break
        done <- !is.null(o) && o1$objective > o$objective - 1e-6
        if (is.null(o) || o1$objective < o$objective) o <- o1
        if (done) break
      }
      if (is.null(o)) next
      th <- o$par
      if (is.null(best) || o$objective < best$value) {
        best <- list(
          par = append(o$par, at(r), after = i_sv - 1L),
          value = o$objective
        )
      }
    }
  }
  if (is.null(best)) {
    return(NULL)
  }
  ## Last, sigma_v free on a log scale, so the walk can end on the bound itself.
  lo_sv <- if (is_lam) NA else max(lower[i_sv], .Machine$double.xmin)
  to_p <- function(z) {
    x <- z[-1L]
    v <- if (is_lam) exp(z[1L]) else exp(z[1L])
    append(x, v, after = i_sv - 1L)
  }
  z0 <- c(log(best$par[i_sv]), best$par[-i_sv])
  fr <- tryCatch(suppressWarnings(.nlminb_u(z0, function(z) fn(to_p(z)),
    lower = c(if (is_lam) -Inf else log(lo_sv), lower[-i_sv]),
    units = if (is.null(u)) NULL else c(1, u[-i_sv])
  )), error = function(e) NULL)
  if (!is.null(fr) && is.finite(fr$objective) && fr$objective < best$value) {
    best <- list(par = to_p(fr$par), value = fr$objective)
  }
  if (best$value > opt$value - 1e-4) NULL else best
}

## Continue a fit with nlminb from where the last stage stopped, kept only if
## better. Unlike .polish_fit() it needs no Hessian, which on a flat ridge can
## be unusable on one platform and not on another.
.climb_fit <- function(fn, opt, lower, optHessian) {
  if (!isTRUE(optHessian) || !is.finite(opt$value)) {
    return(opt)
  }
  r <- .opt_nlminb(fn, opt$par, rep_len(lower, length(opt$par)))
  if (!isTRUE(r$start_feval < opt$value)) {
    return(opt)
  }
  opt$par <- r$start_v
  opt$value <- r$start_feval
  if (identical(as.integer(r$nlm1$convergence), 0L)) opt$convergence <- 0L
  u <- .units(fn, length(opt$par))
  hess <- if (is.null(u)) stats::optimHess else .hess_u
  opt$hessian <- tryCatch(hess(opt$par, fn), error = function(e) {
    matrix(NA_real_, length(opt$par), length(opt$par))
  })
  opt
}

## .stationarity_polish() for the fitters outside sfm(): the fit is returned
## untouched unless a Newton step still predicts a gain.
.polish_fit <- function(fn, opt, lower, optHessian, tol = 1e-4) {
  if (!isTRUE(optHessian) || .hessian_unusable(opt$hessian) ||
    !is.finite(opt$value)) {
    return(opt)
  }
  r <- tryCatch(
    suppressWarnings(.stationarity_polish(fn, opt, rep_len(
      lower,
      length(opt$par)
    ), tol = tol)),
    error = function(e) NULL
  )
  if (is.null(r) || !isTRUE(r$info$polished) ||
    !is.finite(r$opt$value)) {
    opt
  } else {
    r$opt
  }
}

## Newton steps for a fit .polish_fit() left short of its maximum. On a narrow
## ridge the gradient-only optimizers meet their stopping rules far from the
## top: the panel89 "ZISF_Z" example stopped 30 log-likelihood units low on one
## platform (#322). Only a step that raises the likelihood is taken, and a fit
## within `tol` of a maximum is returned untouched. `info` says where it ended.
.newton_finish <- function(fn, opt, lower, tol = 1e-4, maxit = 50L) {
  np <- length(opt$par)
  u <- .units(fn, np)
  if (is.null(u)) u <- rep(1, np)
  lo <- rep_len(lower, np) / u
  f <- function(z) fn(z * u)
  ## Half the squared Newton step length over the coordinates clear of a bound:
  ## the gain a quadratic predicts. `step` uses |eigenvalues|, so that it still
  ## climbs where the Hessian is not positive definite.
  look <- function(z, h) {
    free <- !(is.finite(lo) & (z - lo) <= 1e-4 * abs(z) + 1e-4)
    g <- tryCatch(numDeriv::grad(f, z, side = ifelse(free, NA, 1)),
      error = function(e) NULL
    )
    if (is.null(g) || !all(is.finite(g)) || !any(free) ||
      .hessian_unusable(h)) {
      return(NULL)
    }
    e <- eigen((h + t(h))[free, free, drop = FALSE] / 2, symmetric = TRUE)
    d <- pmax(abs(e$values), 1e-10 * max(abs(e$values)))
    w <- drop(crossprod(e$vectors, g[free]))
    step <- numeric(np)
    step[free] <- -drop(e$vectors %*% (w / d))
    list(step = step, gain = 0.5 * sum(w^2 / d), pd = all(e$values > 0))
  }
  z <- opt$par / u
  v <- opt$value
  h <- as.matrix(opt$hessian) * outer(u, u)
  start <- v
  at <- look(z, h)
  status <- if (is.null(at)) "unknown" else "short"
  for (i in seq_len(maxit)) {
    if (is.null(at) || at$gain <= tol) break
    moved <- FALSE
    ## 40 halvings: along a nearly flat direction the step can be 1e9 long.
    for (k in 0:40) {
      zn <- pmax(z + at$step / 2^k, lo)
      vn <- tryCatch(f(zn), error = function(e) NA_real_)
      if (is.finite(vn) && vn < v - 1e-9) {
        moved <- TRUE
        break
      }
    }
    if (!moved) {
      ## No fraction of the step delivers the predicted gain: the direction is
      ## flat to working precision, as when the regime link separates.
      status <- "flat"
      break
    }
    ## A point whose Hessian or gradient cannot be read is not moved to, so
    ## `at` always describes the last point reached.
    hn <- tryCatch(stats::optimHess(zn, f), error = function(e) NULL)
    an <- look(zn, hn)
    if (is.null(an)) break
    z <- zn
    v <- vn
    h <- hn
    at <- an
  }
  if (!is.null(at) && at$gain <= tol) status <- "maximum"
  ## A gain within `tol` is not worth a move: along a flat direction it buys
  ## nothing and can cost the standard errors.
  if (start - v > tol) {
    opt$par <- replace(opt$par, seq_len(np), z * u)
    opt$value <- v
    opt$hessian <- structure(h / outer(u, u),
      units = if (!is.null(.units(fn, np))) u
    )
    opt$convergence <- if (status == "short") 1L else 0L
    opt$message <- "finished by Newton steps after a non-stationary stop"
  }
  list(opt = opt, info = list(
    status = status, gain = start - opt$value,
    decrement = if (is.null(at)) NA_real_ else at$gain
  ))
}

## NTN: profile lambda upward from the fit, at fixed lambda (A59). Each rung
## starts from the last rung, the fit, and (given X, Y) the fit moved onto the
## deterministic frontier, and keeps the best; a failed start skips, not stops.
.ntn_lambda_ladder <- function(like_fn, par, mults = 10^seq(1, 11, by = 2),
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
      o <- tryCatch(
        .nlminb_u(start, g, lower = lower, units = .units(
          like_fn,
          length(par)
        )[-1]),
        error = function(e) NULL
      )
      if (is.null(o) || !is.finite(o$objective)) break
      if (is.null(best_o) || o$objective < best_o$objective) best_o <- o
      start <- o$par
    }
    best_o
  }
  q <- q0
  best <- NULL
  for (lam in par[1] * mults) {
    g <- function(th) like_fn(c(lam, th))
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

## Flag and warn on collapsed GTRE persistent scales.
.tre_sigr_restart <- function(opt, fn, run, idx, ref, cands,
                              rel_tol = 0.02) {
  if (!isTRUE(.panel_scale_at_bound(abs(opt$par[idx]), ref, rel_tol))) {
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
    msg <- paste0(
      msg, " Note that ", absorber, " = ", signif(absorber_value, 4),
      paste0(
        ", which typically comes back inflated in this situation: the ",
        "persistent "
      ),
      "variation is not lost but reclassified. Read the two persistent scales ",
      "together rather than separately, and treat the split between them as ",
      "unidentified in this sample."
    )
  }
  ## The intercept is not a bystander here.
  msg <- paste0(
    msg, " The frontier intercept has shifted with it: it carries ",
    "E[h] = sigh*sqrt(2/pi), so a collapsed persistent scale displaces the ",
    "estimated intercept by roughly that amount. Treat levels from coef() ",
    "with the same caution as the split itself."
  )
  warning(msg, call. = FALSE)
}


## Build the reduced random-effects starting-value regression at COLUMN
## granularity.
.re_start_design <- function(formula_x, data, drop_cols) {
  df <- as.data.frame(data)
  idx <- tryCatch(as.data.frame(plm::index(data)), error = function(e) NULL)
  if (is.null(idx) || nrow(idx) != nrow(df) || ncol(idx) < 2L) {
    return(NULL)
  }
  yname <- .response_name(formula_x)
  df <- tryCatch(.add_response_column(formula_x, df, yname),
    error = function(e) NULL
  )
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

## Random-effects GLS (Swamy and Arora; Baltagi and Chang 1994 for unbalanced
## panels) when the between design is rank deficient, as with firm means or
## year dummies. plm inverts the between cross-product, so it stops on an
## unbalanced panel; here every degree of freedom is a rank. NULL when a
## coefficient is not identified.
.re_gls_rank <- function(formula_x, data) {
  df <- as.data.frame(data)
  idx <- tryCatch(as.data.frame(plm::index(data)), error = function(e) NULL)
  if (is.null(idx) || nrow(idx) != nrow(df)) {
    return(NULL)
  }
  yname <- .response_name(formula_x)
  df <- tryCatch(.add_response_column(formula_x, df, yname),
    error = function(e) NULL
  )
  if (is.null(df)) {
    return(NULL)
  }
  vars_needed <- intersect(all.vars(formula_x), names(df))
  ok <- stats::complete.cases(df[, c(vars_needed, yname), drop = FALSE])
  X <- tryCatch(stats::model.matrix(formula_x, data = df[ok, , drop = FALSE]),
    error = function(e) NULL
  )
  if (is.null(X) || !ncol(X) || nrow(X) != sum(ok)) {
    return(NULL)
  }
  y <- as.numeric(df[[yname]][ok])
  id <- as.character(idx[ok, 1])
  firm <- match(id, unique(id))
  t_i <- tabulate(firm)
  n <- length(y)
  n_firms <- length(t_i)
  mean_x <- rowsum(X, firm) / t_i
  mean_y <- as.numeric(rowsum(y, firm)) / t_i

  within <- stats::lm.fit(
    X - mean_x[firm, , drop = FALSE], y - mean_y[firm]
  )
  df_w <- n - n_firms - within$rank
  between <- stats::lm.fit(sqrt(t_i) * mean_x, sqrt(t_i) * mean_y)
  if (df_w <= 0 || n_firms <= between$rank) {
    return(NULL)
  }
  s2_e <- sum(within$residuals^2) / df_w
  ## trace of (sum T xx')^- (sum T^2 xx') over an orthonormal between basis
  basis <- qr.Q(between$qr)[, seq_len(between$rank), drop = FALSE]
  s2_a <- max(0, (sum(between$residuals^2) - (n_firms - between$rank) * s2_e) /
    (n - sum(t_i * basis^2)))

  theta <- 1 - sqrt(s2_e / (t_i * s2_a + s2_e))
  gls <- stats::lm.fit(
    X - (theta * mean_x)[firm, , drop = FALSE], y - (theta * mean_y)[firm]
  )
  if (gls$rank < ncol(X) || !all(is.finite(gls$coefficients))) {
    return(NULL)
  }
  se <- sqrt(diag(chol2inv(gls$qr$qr)) * sum(gls$residuals^2) / (n - gls$rank))
  raw <- as.numeric(mean_y - mean_x %*% gls$coefficients)
  list(
    coefficients = gls$coefficients,
    std_err = stats::setNames(se, colnames(X)),
    residuals = gls$residuals,
    ranef = stats::setNames((1 - (1 - theta)^2) * raw, unique(id))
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

## Align a named SE vector to the requested coefficient names.
.expand_start_se <- function(se_named, target) {
  out <- stats::setNames(rep(NA_real_, length(target)), target)
  if (!is.null(se_named) && length(se_named) && !is.null(names(se_named))) {
    common <- intersect(names(se_named), target)
    out[common] <- se_named[common]
  }
  out
}


## Delta-method standard errors for the GTRE two-step (moment) decomposition.
.gtre_two_step_se <- function(
  eps_hat, alp_hat, n_eps, n_alp,
  beta_se1 = NA_real_
) {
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
    mu2 <- .m[["mu2"]]
    mu3 <- .m[["mu3"]]
    mu4 <- .m[["mu4"]]
    mu5 <- .m[["mu5"]]
    mu6 <- .m[["mu6"]]

    var_m2 <- (mu4 - mu2^2) / nn
    var_m3 <- (mu6 - mu3^2 - 6 * mu2 * mu4 + 9 * mu2^3) / nn
    cov_23 <- (mu5 - 4 * mu2 * mu3) / nn

    ## gamma = 1/(m2 A + 2/pi), A = (k m3)^(-2/3); sigmaSq = m2 + (2/pi)(k
    ## m3)^(2/3)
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


## GTRE_SEQ1/GTRE_SEQ2 are LARGE-T estimators.
.gtre_seq_finite_t_warning <- function(N, n, model_name) {
  Tbar <- if (is.finite(N) && N > 0) n / N else NA_real_
  warning(
    model_name, " is a large-T estimator and is not consistent for fixed T.\n",
    "  Its two stages treat plm's random-effects output as if it were the\n",
    "  latent composite errors, but alpha_hat is a SHRUNKEN predictor and\n",
    "  eps_hat is a QUASI-DEMEANED residual. Their second and third moments\n",
    paste0(
      "  are attenuated by factors that depend on T and do not vanish ",
      "as N grows,\n"
    ),
    "  so the variance components are biased toward zero",
    if (is.finite(Tbar)) {
      paste0(
        " (mean T = ", format(Tbar, digits = 3),
        ")"
      )
    } else {
      ""
    },
    ".\n",
    "  sigmaSq_hr is affected most. Increasing N tightens these estimates\n",
    "  around the wrong values; only larger T removes the bias.\n",
    "  For a consistent alternative use model_name = \"GTRE\" (estimator =\n",
    "  \"fiml\" on a balanced panel, \"sml\" otherwise), which estimates all\n",
    "  four variance components jointly by maximum likelihood.",
    call. = FALSE
  )
}


## Central moments 2-6 of the normal-half-normal error, (gamma, sigmaSq) form.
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

## Coelli (1995) COLS standard errors in (sigma_v, sigma_u) form.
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
  mu2 <- m[["mu2"]]
  mu3 <- m[["mu3"]]
  mu4 <- m[["mu4"]]
  mu5 <- m[["mu5"]]
  mu6 <- m[["mu6"]]

  Vm2 <- (mu4 - mu2^2) / n
  Vm3 <- (mu6 - mu3^2 - 6 * mu2 * mu4 + 9 * mu2^3) / n
  Cm <- (mu5 - 4 * mu2 * mu3) / n

  ## sigma_u = (c m3)^(1/3) with c = 1/(sqrt(2/pi)(1 - 4/pi))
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


## Suppress plm's "column 'time' overwritten by time index".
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


## gamma = sigma_u^2/sigma^2 in [0,1) -> lambda = sigma_u/sigma_v.
.gamma_to_lambda <- function(g) {
  if (isTRUE(g >= 0 && g < 1)) sqrt(g / (1 - g)) else NaN
}


## Moment-constrained MLE for wrong skewness (Zhao and Parmeter 2022).

## Eq. (2.2) and (2.3): E|eps| = sigma sqrt(2/pi) and
## Var(eps) = sigma_v^2 + (pi-2)/pi sigma_u^2.
.cmle_sig_nhn <- function(m1, s2) {
  sg2 <- pi * m1^2 / 2
  raw <- (pi / 2) * (sg2 - s2)
  su2 <- min(max(raw, 0), sg2)
  list(
    sigma_u = sqrt(su2), sigma_v = sqrt(max(sg2 - su2, .Machine$double.eps)),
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
  if (identical(model_name, "NHN")) {
    .cmle_sig_nhn(m1, s2)
  } else {
    .cmle_sig_ne(
      m1,
      s2
    )
  }
}

## Unconstrained log-likelihoods, shared by the profile and by the standard
## errors. eps is already in production orientation (v - u).
.cmle_ll <- function(model_name, eps, su, sv) {
  if (!is.finite(su) || !is.finite(sv) || su <= 0 || sv <= 0) {
    return(-Inf)
  }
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
  if (!model_name %in% c("NHN", "NE")) {
    stop("estimator = \"cmle\" is implemented for model_name \"NHN\" and ",
      "\"NE\" only; Zhao and Parmeter (2022) give the moment constraints for ",
      "those two. Got \"", model_name, "\".",
      call. = FALSE
    )
  }

  PEN <- 1e12
  nll <- function(bb) {
    if (!all(is.finite(bb))) {
      return(PEN)
    }
    eps <- as.numeric(Y - X %*% bb)
    m1 <- mean(abs(eps))
    s2 <- mean((eps - mean(eps))^2)
    if (!is.finite(m1) || !is.finite(s2) || s2 <= 0) {
      return(PEN)
    }
    sg <- .cmle_sig(model_name, m1, s2)
    v <- .cmle_ll(model_name, eps, sg$sigma_u, sg$sigma_v)
    if (!is.finite(v)) PEN else -v
  }

  ## Start from ACOLS, which already satisfies the same two moment conditions
  ## at the OLS slopes and is therefore inside the admissible set.
  st <- .cols_fit(Y, X, model_name,
    intercept_col = intercept_col,
    moment = "absolute"
  )$beta
  st[!is.finite(st)] <- 0

  o1 <- tryCatch(
    minqa::bobyqa(
      par = st, fn = nll,
      control = list(iprint = if (verbose) 2 else 0, maxfun = maxit.bobyqa)
    ),
    error = function(e) NULL
  )
  b <- if (!is.null(o1) && all(is.finite(o1$par)) && o1$fval <
    nll(st)) {
    o1$par
  } else {
    st
  }
  o2 <- tryCatch(
    stats::optim(b, nll,
      method = "Nelder-Mead",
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
  ## estimate.
  th <- c(b, log(sg$sigma_v), log(sg$sigma_u))
  fn2 <- function(tt) {
    -.cmle_ll(
      model_name, as.numeric(Y - X %*% tt[seq_len(ncol(X))]),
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

  list(
    beta = b, se_beta = se[seq_len(ncol(X))],
    sigma_v = sg$sigma_v, sigma_u = sg$sigma_u,
    se_sigma_v = se[length(se) - 1L], se_sigma_u = se[length(se)],
    eu = if (identical(
      model_name,
      "NHN"
    )) {
      sg$sigma_u * sqrt(2 / pi)
    } else {
      sg$sigma_u
    },
    residuals = eps, boundary = isTRUE(sg$bind), loglik = -nll(b),
    moments = c(m1 = m1, m2 = s2, m3 = mean((eps - mean(eps))^3))
  )
}

## log density of v - u, v ~ N(0, sv^2), u half-normal(su); and its derivative.
.log_nhn <- function(e, sv, su) {
  s <- sqrt(sv^2 + su^2)
  log(2) - log(s) + dnorm(e / s, log = TRUE) +
    pnorm(-e * su / (s * sv), log.p = TRUE)
}

.dlog_nhn <- function(e, sv, su) {
  s2 <- sv^2 + su^2
  k <- su / (sqrt(s2) * sv)
  x <- -e * k
  far <- x < -1e3
  mills <- ifelse(far, -x - 1 / x,
    exp(dnorm(x, log = TRUE) - pnorm(x, log.p = TRUE))
  )
  -e / s2 - k * mills
}

## E[exp(-u) | v - u = e]; 1 when there is no inefficiency.
.te_nhn <- function(e, sv, su) {
  s2 <- sv^2 + su^2
  .te_battese_coelli(-e * su^2 / s2, su * sv / sqrt(s2))
}
## Posterior efficiencies E[exp(-h_i) | e_i] and E[exp(-u_it) | e_i] of the
## four-component model. Given a_i = r_i - h_i the errors e_it - a_i are
## independent, so both are one-dimensional integrals over a_i (#210).
## `sig_u` and `sig_v` may vary by observation, `sig_r` and `sig_h` by firm.
.gtre_csn_te <- function(
  e_i, t, sig_u, sig_v, sig_r, sig_h,
  na_on_failure = FALSE
) {
  N <- length(e_i)
  n <- sum(t)
  g <- rep(seq_len(N), t)
  r <- as.numeric(unlist(e_i, use.names = FALSE))
  su <- rep_len(as.numeric(sig_u), n)
  sv <- rep_len(as.numeric(sig_v), n)
  sr <- rep_len(as.numeric(sig_r), N)
  sh <- rep_len(as.numeric(sig_h), N)
  by_firm <- function(z) as.numeric(rowsum(z, g, reorder = FALSE))

  finite <- by_firm(as.numeric(!is.finite(r + su + sv))) == 0 &
    is.finite(sr + sh)
  if (!all(finite) && !na_on_failure) {
    stop("Non-finite posterior input for firm ", which(!finite)[1L], ".",
      call. = FALSE
    )
  }
  bad <- !finite
  r[bad[g]] <- 0
  su[bad[g]] <- sv[bad[g]] <- sr[bad] <- sh[bad] <- 1

  ## A scale at zero is the limit of a small one: floor each pair relative to
  ## the firm's total, and the noise relative to its own pair.
  tot <- sqrt(sr^2 + sh^2 + by_firm(su^2 + sv^2) / t)
  tot[tot == 0] <- 1
  sr <- pmax(sr, 1e-7 * sh, 1e-7 * tot)
  sv <- pmax(sv, 1e-7 * su, 1e-7 * tot[g])

  ## log of g(a) prod_t f(r_t - a), a = r_i - h_i; concave in a.
  psi <- function(a) .log_nhn(a, sr, sh) + by_firm(.log_nhn(r - a[g], sv, su))
  dpsi <- function(a) {
    .dlog_nhn(a, sr, sh) - by_firm(.dlog_nhn(r - a[g], sv, su))
  }
  s_rh <- sqrt(sr^2 + sh^2)
  s_uv <- sqrt(su^2 + sv^2)
  lo <- pmin(-s_rh, as.numeric(tapply(r, g, min)))
  hi <- pmax(0, as.numeric(tapply(r + s_uv, g, max)))
  for (it in seq_len(80L)) {
    mid <- (lo + hi) / 2
    up <- dpsi(mid) > 0
    lo[up] <- mid[up]
    hi[!up] <- mid[!up]
  }
  a0 <- (lo + hi) / 2
  top <- psi(a0)
  ## Out to where the integrand is exp(-40) of its peak.
  reach <- function(sgn) {
    d <- 1e-9 * tot
    for (it in seq_len(200L)) {
      near <- psi(a0 + sgn * d) > top - 40
      if (!any(near)) break
      d[near] <- 1.5 * d[near]
    }
    d
  }
  left <- a0 - reach(-1)
  right <- a0 + reach(1)

  gl <- .gauss_legendre_01(12L)
  H <- numeric(N)
  U <- numeric(n)
  rows <- split(seq_len(n), g)
  step <- c(-8, -5, -3, -1, 0, 1, 3, 5, 8)
  for (i in seq_len(N)) {
    k <- rows[[i]]
    ## Each factor turns over a width of (noise / inefficiency) x its scale.
    at <- c(0, r[k])
    wd <- c(sr[i] * s_rh[i] / sh[i], sv[k] * s_uv[k] / su[k])
    sharp <- wd < (right[i] - left[i]) / 8
    b <- c(
      seq(left[i], a0[i], length.out = 9L),
      seq(a0[i], right[i], length.out = 9L)[-1L],
      as.numeric(outer(wd[sharp], step) + at[sharp])
    )
    b <- sort(unique(b[b >= left[i] & b <= right[i]]))
    len <- diff(b)
    a <- as.numeric(outer(gl$nodes, len) + rep(b[-length(b)], each = 12L))
    w <- as.numeric(outer(gl$weights, len))
    e <- outer(r[k], a, "-")
    lp <- .log_nhn(a, sr[i], sh[i]) + colSums(.log_nhn(e, sv[k], su[k]))
    w <- w * exp(lp - top[i])
    w <- w / sum(w)
    H[i] <- sum(w * .te_nhn(a, sr[i], sh[i]))
    U[k] <- as.numeric(matrix(.te_nhn(e, sv[k], su[k]), length(k)) %*% w)
  }
  failed <- which(bad | !is.finite(H) | !is.finite(by_firm(U)))
  H[failed] <- NA_real_
  U[g %in% failed] <- NA_real_
  list(H = pmin(H, 1), U = pmin(U, 1), failed = failed)
}

## Efficiencies of a two-step GTRE fit. U and H are step 3 of Kumbhakar, Lien
## and Hardaker (2014): Battese-Coelli applied to each second-stage residual.
## `posterior` holds the predictor of the likelihood routes at the same scales.
.gtre_seq_te <- function(e, a, resid, gid, sig_u, sig_v, sig_r, sig_h, indiv) {
  step3 <- function(z, noise, ineff) {
    if (!is.finite(ineff) || ineff <= 0) {
      return(rep(1, length(z)))
    }
    .te_nhn(as.numeric(z), max(noise, 1e-7 * ineff), ineff)
  }
  post <- tryCatch(
    .gtre_csn_te(split(resid, gid), tabulate(gid), sig_u, sig_v, sig_r, sig_h),
    error = function(e) NULL
  )
  list(
    U = step3(e, sig_v, sig_u),
    H = stats::setNames(step3(a, sig_r, sig_h), indiv),
    posterior = if (!is.null(post)) {
      list(U = post$U, H = stats::setNames(post$H, indiv))
    }
  )
}


## -d^2/dx^2 log Phi(x) = M (x + M), M the inverse Mills ratio, held to its
## exact range (0, 1) against cancellation for very negative x.
.mills_curv <- function(M, x) pmin(pmax(M * (x + M), 0), 1)


## Exact per-firm log-likelihood of the true random-effects frontier.
.tre_quad_loglik <- function(e, gid, N, lam, sig, sig_r, gh) {
  n <- length(e)
  lam <- rep_len(as.numeric(lam), n)
  sig <- rep_len(as.numeric(sig), n)
  sig_r <- abs(as.numeric(sig_r)) # alpha's sign is not identified
  cc <- sig_r / sig
  lconst <- log(2 / sig)
  rs <- function(v) unname(rowsum(v, gid, reorder = FALSE)[, 1])
  g <- function(d) {
    z1 <- (e - sig_r * d[gid]) / sig
    -d^2 / 2 + rs(lconst + dnorm(z1, log = TRUE) + pnorm(-lam * z1,
      log.p = TRUE
    ))
  }
  curv <- function(d) {
    z1 <- (e - sig_r * d[gid]) / sig
    z2 <- -lam * z1
    M <- exp(dnorm(z2, log = TRUE) - pnorm(z2, log.p = TRUE)) # Mills ratio
    list(
      g1 = -d + rs(cc * (z1 + lam * M)),
      g2 = -1 - rs(cc^2 * (1 + lam^2 * .mills_curv(M, z2)))
    )
  }
  d <- rep(0, N)
  gd <- g(d)
  for (it in 1:100) {
    k <- curv(d)
    step <- -k$g1 / k$g2
    step[!is.finite(step)] <- 0
    for (h in 1:40) { # damped: never step downhill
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
  L <- vapply(
    seq_along(gh$nodes), function(k) {
      g(d + sqrt(2) * sd_d * gh$nodes[k]) + gh$nodes[k]^2 + log(gh$weights[k])
    },
    numeric(N)
  )
  if (!is.matrix(L)) L <- matrix(L, nrow = N)
  mx <- apply(L, 1L, max)
  mx + log(rowSums(exp(L - mx))) + log(sqrt(2) * sd_d) - 0.5 * log(2 * pi)
}


## Transient efficiency for the true random-effects frontier (TRE, TRE_Z)
.tre_posterior_te <- function(e, id, sig_u, sig_v, sig_r, n_nodes = 64L) {
  n <- length(e)
  su <- rep_len(as.numeric(sig_u), n)
  sig_v <- rep_len(as.numeric(sig_v), n) # per observation under `vhet` (#184)
  s <- sqrt(su^2 + sig_v^2)
  lam <- su / sig_v
  sig_r <- abs(as.numeric(sig_r)) # the likelihood is symmetric in its sign
  if (!(sig_r > 1e-8 * max(s))) { # alpha degenerate at 0: cross-sectional NHN
    mu <- -e * su^2 / s^2
    ss <- su * sig_v / s
    return(list(U = .te_battese_coelli(mu, ss), u = .jlms_u(mu, ss)))
  }
  gh <- .gauss_hermite_nodes(n_nodes)
  U <- u <- rep(NA_real_, n)
  for (r in split(seq_len(n), factor(id, levels = unique(id)))) {
    ei <- e[r]
    si <- s[r]
    li <- lam[r]
    ui <- su[r]
    ## log posterior kernel of alpha, and its curvature
    lk <- function(a) {
      dnorm(a, 0, sig_r, log = TRUE) +
        vapply(a, function(aa) {
          z <- (ei - aa) / si
          sum(dnorm(z, log = TRUE) - log(si) + pnorm(-li * z, log.p = TRUE))
        }, 1)
    }
    B <- max(abs(ei)) + 10 * (sig_r + max(si))
    m <- stats::optimize(lk, c(-B, B), maximum = TRUE, tol = 1e-10)$maximum
    z <- li * (m - ei) / si
    M <- exp(dnorm(z, log = TRUE) - pnorm(z, log.p = TRUE))
    sd_a <- 1 / sqrt(1 / sig_r^2 + sum(1 / si^2 + (li / si)^2 * .mills_curv(
      M,
      z
    )))
    a <- m + sqrt(2) * sd_a * gh$nodes
    lw <- lk(a) + gh$nodes^2 + log(gh$weights)
    p <- exp(lw - max(lw))
    p <- p / sum(p)
    ## given alpha: u_it | e_it - alpha ~ N+(mu*, sig*^2)
    ss <- ui * sig_v[r] / si
    mu <- -outer(ei, a, "-") * (ui^2 / si^2) # T x K
    U[r] <- as.numeric(.te_battese_coelli(mu, ss) %*% p)
    u[r] <- as.numeric(.jlms_u(mu, ss) %*% p)
  }
  list(U = U, u = u)
}


## ---- shared by psfm()'s TRE / TRE_Z / GTRE / GTRE_Z branches --------------

## The bobyqa -> psoptim -> optim stages of psfm()'s "_Z" models and ttsfm().
## `lower` holds the parameters' true lower bounds.
.sfa_staged_optimize <- function(
  fn, start_v, lower, maxit.bobyqa, rand.psoptim,
  maxit.psoptim,
  PSopt, maxit.optim, optHessian, Method,
  verbose, scale = NULL
) {
  bob <- .opt_bobyqa(
    fn = fn, start_v = start_v, lower_bobyqa = lower,
    maxit.bobyqa = maxit.bobyqa, bob_tf = TRUE, verbose = verbose,
    scale = scale
  )
  s <- bob$start_v
  box <- .search_box(s, .SFA_CONSTANTS$BOX_WIDE_PANEL_Z, lower)
  pso <- .opt_psoptim(
    fn = fn, s, lower_psoptim = box$lower, upper_psoptim = box$upper,
    rand.psoptim = rand.psoptim, maxit.psoptim = maxit.psoptim,
    psopt_tf = PSopt, verbose = verbose
  )
  s <- pso$start_v
  box <- .search_box(s, .SFA_CONSTANTS$BOX_FINAL_PANEL_Z, lower)
  fin <- .opt_optim(
    fn = fn, start_v = s, lower_optim = box$lower, upper_optim = box$upper,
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
.psfm_fill_out <- function(
  out, opt, optHessian, model_name, unusable,
  inverse = .solve_hessian,
  lower = NULL, units = attr(opt$hessian, "units"), collapsed = NULL,
  capped = NULL
) {
  ## A coordinate within optim()'s Hessian stencil of its lower bound was
  ## differenced across the domain penalty: no SE for it, the rest conditional
  ## on it (A56, as in sfm()).
  at_bound <- if (is.null(lower)) {
    rep(FALSE, length(opt$par))
  } else {
    .hessian_stencil_at_bound(opt$par, lower, units = units)
  }
  ## Scales the caller found on the zero boundary by the relative rule that
  ## sets $sigh_at_bound and $sigr_at_bound.
  if (!is.null(collapsed)) at_bound[collapsed] <- TRUE
  ## Parameters pinned at an upper cap, such as TFE's lambda (#278).
  at_cap <- rep(FALSE, length(opt$par))
  if (!is.null(capped)) at_cap[capped] <- TRUE
  at_bound <- at_bound | at_cap
  st_err <- if (unusable || optHessian == FALSE) {
    rep(NA, length(opt$par))
  } else {
    free <- which(!at_bound)
    se <- rep(NA_real_, length(opt$par))
    ## A singular but non-zero Hessian makes solve() error; keep the fit (A65).
    se[free] <- tryCatch(
      suppressWarnings(.sfa_se_from_var(diag(as.matrix(inverse(
        opt$hessian[free, free, drop = FALSE], units[free]
      ))))),
      error = function(e) rep(NA_real_, length(free))
    )
    se
  }
  out[1, ] <- opt$par
  out[2, ] <- st_err
  out[3, ] <- opt$par / st_err
  label <- paste0("psfm(model_name = \"", model_name, "\"): ")
  sm <- NULL
  se_at_bound <- NULL
  if (optHessian == TRUE) {
    se_chk <- out["st_err", ]
    se_chk[at_bound] <- 0
    sm <- .se_missing_report(se_chk, colnames(out), opt$hessian, label)
    if (!unusable && any(at_bound)) se_at_bound <- colnames(out)[at_bound]
  }
  if (!is.null(sm)) warning(sm$message, call. = FALSE)
  if (!is.null(se_at_bound)) {
    .lo <- intersect(se_at_bound, colnames(out)[!at_cap])
    .up <- intersect(se_at_bound, colnames(out)[at_cap])
    .where <- c(
      if (length(.lo)) paste(paste(.lo, collapse = ", "), "lies on its lower"),
      if (length(.up)) paste(paste(.up, collapse = ", "), "lies on its upper")
    )
    warning(label, paste(.where, collapse = " bound and "), " bound, so it ",
      "has no standard error. The other standard errors are conditional on ",
      "it. Inspect $se_at_bound.",
      call. = FALSE
    )
  }
  list(out = out, sm = sm, se_at_bound = se_at_bound)
}

.psfm_re_results <- function(
  out, opt, data, total_time, start_v, model_name,
  formula,
  U, H = NULL, call
) {
  structure(c(
    list(
      out = t(out), opt = c(opt), data = data, total_time = total_time,
      start_v = start_v, model_name = model_name, formula = formula, U = U
    ),
    if (!is.null(H)) list(H = H),
    list(
      coefficients = .out_row(out, "par"), std.errors = .out_row(out, "st_err"),
      t.values = .out_row(out, "t-val"), call = call
    )
  ), class = "sfareg")
}

## bobyqa -> psoptim -> optim inside one fixed box, for selsfm() and ivsfm().
.sfa_box_optimize <- function(
  fn, start_v, lower, upper, maxit.bobyqa,
  rand.psoptim,
  maxit.psoptim, PSopt, maxit.optim, optHessian,
  Method, verbose
) {
  bob <- .opt_bobyqa(
    fn = fn, start_v = start_v, lower_bobyqa = lower, upper_bobyqa = upper,
    maxit.bobyqa = maxit.bobyqa, bob_tf = TRUE, rhobeg = NA, rhoend = NA,
    verbose = verbose
  )
  pso <- .opt_psoptim(
    fn = fn, bob$start_v, lower_psoptim = lower, upper_psoptim = upper,
    rand.psoptim = rand.psoptim, maxit.psoptim = maxit.psoptim,
    psopt_tf = PSopt, rand.order = FALSE, verbose = verbose
  )
  fin <- .opt_optim(
    fn = fn, start_v = pso$start_v, lower_optim = lower, upper_optim = upper,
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
  if (optHessian == FALSE || isTRUE(as.numeric(sum(colMeans(opt$hessian))) ==
    0)) {
    return(rep(NA, length(opt$par)))
  }
  tryCatch(suppressWarnings(sqrt(diag(.solve_hessian(opt$hessian)))),
    error = function(e) rep(NA_real_, length(opt$par))
  )
}

## Draws and firm-level lists for the simulated panel models.
.re_firm_data <- function(
  data, individual, N, y_var, halton_num, rand.gtre,
  sim_ctrl, blocks
) {
  R <-
    if (isTRUE(is.numeric(halton_num))) {
      halton_num
    } else {
      ceiling(sqrt(nrow(
        data
      ))) + 100
    }
  draws <- do.call(.gtre_halton_draws, c(list(
    N = N, R = R,
    rand.gtre = rand.gtre
  ), sim_ctrl))
  indiv <- noquote(as.vector(unique(data[, c(individual)])))
  rows <- .firm_rows(data[, c(individual)], indiv)
  data_i <- lapply(rows, function(r) data[r, , drop = FALSE])
  t <- as.numeric(lengths(rows))
  comp <- function(k) {
    matrix(unlist(lapply(draws, function(D) D[, k]),
      use.names = FALSE
    ), N, R, byrow = TRUE)
  }
  list(
    R = R, R_H = draws[[1L]], indiv = indiv, t = t, data_i = data_i,
    rows = rows,
    d1 = comp(1L), d2 = abs(comp(2L)),
    y = lapply(data_i, function(d) d[, y_var]),
    blocks = lapply(blocks, function(v) {
      lapply(data_i, function(d) {
        as.matrix(d[,
          v,
          drop = FALSE
        ])
      })
    })
  )
}

## Row indices of each firm, in the order of `indiv`.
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

## The exact objective of TRE and TRE_Z, around .tre_quad_loglik(). `unpack`
## maps the model's own parameters to (beta, lam, sig, sig_r); the entries
## x[positive] must be positive.
.tre_quad_objective <- function(
  unpack, positive, y, X, gid, N, inefdec_n, gh,
  bail, cap
) {
  function(x, per_obs = FALSE) {
    if (!all(is.finite(x)) || x[positive] <= 0) {
      return(if (isTRUE(per_obs)) rep(-bail, N) else bail)
    }
    p <- unpack(x)
    e <- inefdec_n * (y - as.vector(X %*% p$beta))
    ll <- .tre_quad_loglik(e, gid, N, p$lam, p$sig, p$sig_r, gh)
    if (isTRUE(per_obs)) {
      return(ll)
    }
    ll[!is.finite(ll)] <- -cap(x)
    -sum(ll)
  }
}
