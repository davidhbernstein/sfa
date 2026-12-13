## pcomposed()/dcomposed(): CDF and density of the composed error.

## The composed density, which is closed form.
dcomposed <- function(x, sigma_u, sigma_v, inefdec = TRUE, log = FALSE) {
  .check_scales(sigma_u, sigma_v, "dcomposed")
  if (!is.numeric(x)) stop("`x` must be numeric.", call. = FALSE)
  s <- sqrt(sigma_u^2 + sigma_v^2)
  lam <- sigma_u / sigma_v
  e <- if (isTRUE(inefdec)) -x else x
  out <- log(2) - log(s) + stats::dnorm(e / s, log = TRUE) +
    stats::pnorm(lam * e / s, log.p = TRUE)
  if (isTRUE(log)) out else exp(out)
}

.check_scales <- function(sigma_u, sigma_v, what) {
  if (length(sigma_u) != 1L || !is.finite(sigma_u) || sigma_u < 0) {
    stop(what, "(): `sigma_u` must be a single finite number >= 0.",
      call. = FALSE
    )
  }
  if (length(sigma_v) != 1L || !is.finite(sigma_v) || sigma_v <= 0) {
    stop(what, "(): `sigma_v` must be a single finite positive number.",
      call. = FALSE
    )
  }
  invisible(TRUE)
}

## P(eps <= q), computed as an expectation over u rather than as a double
## integral.
pcomposed <- function(q, sigma_u, sigma_v, inefdec = TRUE,
                      lower.tail = TRUE, log.p = FALSE,
                      method = c("quadrature", "simulate"),
                      n_nodes = 128, R = 1e6, seed = NULL) {
  method <- match.arg(method)
  .check_scales(sigma_u, sigma_v, "pcomposed")
  if (!is.numeric(q)) stop("`q` must be numeric.", call. = FALSE)
  if (length(n_nodes) != 1L || !is.finite(n_nodes) || n_nodes < 16) {
    stop("pcomposed(): `n_nodes` must be a single number >= 16.", call. = FALSE)
  }
  ## Validated up here rather than inside the simulate branch, which the
  ## sigma_u = 0 and lambda = 1 shortcuts below can skip entirely -- an
  ## argument check that a fast path can jump over is not a check.
  if (identical(method, "simulate") &&
    (length(R) != 1L || !is.finite(R) || R < 1000)) {
    stop("pcomposed(): `R` must be a single number >= 1000.", call. = FALSE)
  }

  ## Production has eps = v - u, so a LARGER u makes eps smaller: u enters the
  ## lower-tail argument with a plus sign. Cost is the mirror.
  s <- if (isTRUE(inefdec)) 1 else -1
  sgn <- if (isTRUE(lower.tail)) 1 else -1

  ## sigma_u = 0 is the no-inefficiency boundary, where the composed error is
  ## just the noise. Worth handling exactly rather than sending a degenerate
  ## half-normal through the quadrature: sfm() reports fits on this boundary.
  if (sigma_u == 0) {
    return(stats::pnorm(q / sigma_v,
      lower.tail = lower.tail, log.p = log.p
    ))
  }

  ## The lambda = 1 closed form is deliberately not used as a fast path.

  if (method == "simulate") {
    if (!is.null(seed)) {
      st <- .rng_snapshot()
      on.exit(.rng_restore(st), add = TRUE)
      set.seed(seed)
    }
    u <- abs(stats::rnorm(as.integer(R))) * sigma_u
    out <- vapply(q, function(qi) {
      if (is.na(qi)) return(as.numeric(qi))
      lg <- stats::pnorm(sgn * (qi + s * u) / sigma_v, log.p = TRUE)
      .logmeanexp(lg)
    }, numeric(1))
    return(if (isTRUE(log.p)) out else exp(out))
  }

  ## Gauss-Legendre on (0, 1), mapped to u = sigma_u t/(1 - t).
  gl <- .gauss_legendre_01(as.integer(n_nodes))
  tt <- gl$nodes
  zz <- tt / (1 - tt)
  uu <- sigma_u * zz
  ## log of weight * jacobian * half-normal density at each node.
  lw <- log(gl$weights) - 2 * log1p(-tt) +
    log(2) + stats::dnorm(zz, log = TRUE)
  ## When sigma_v is small against sigma_u the noise CDF is a near-step these
  ## nodes cannot resolve; .composed_lcdf_one() then switches to panels.
  sp <- list(
    ldens = function(u) log(2) + stats::dnorm(u, 0, sigma_u, log = TRUE),
    scale = sigma_u, upper = Inf,
    noise = list(type = "normal", sigma_v = sigma_v, df = NA_real_)
  )
  nd <- list(u = uu, lw = lw)

  out <- vapply(q, function(qi) {
    ## .logsumexp() drops non-finite terms, which would turn NA into 0.
    if (is.na(qi)) return(as.numeric(qi))
    .composed_lcdf_one(qi, sp, s, sgn, n_nodes, nd, normalise = FALSE)
  }, numeric(1))
  ## The weights sum to 1 only to rounding, so far in the tail the rule can
  ## return a probability a few ulps above 1. A probability is at most 1.
  out <- pmin(out, 0)
  if (isTRUE(log.p)) out else exp(out)
}

## Stable log(sum(exp(x))) and log(mean(exp(x))). The whole point of this file
## is the far tail, where every term underflows to zero if exponentiated first.
.logsumexp <- function(x) {
  x <- x[is.finite(x)]
  if (!length(x)) return(-Inf)
  m <- max(x)
  m + log(sum(exp(x - m)))
}

.logmeanexp <- function(x) {
  n <- length(x)
  x <- x[is.finite(x)]
  if (!length(x)) return(-Inf)
  m <- max(x)
  m + log(sum(exp(x - m))) - log(n)
}
