## Copula stochastic frontier.

## Copula densities on the unit square, in LOGS.
.cop_logc <- function(w1, w2, par, family, q1 = 1 - w1, q2 = 1 - w2) {
  switch(family,
    independent = rep(0, length(w1)),
    gaussian = {
      ## rho in (-1, 1). a = Phi^-1(w1), b = Phi^-1(w2):
      ## c = (1-rho^2)^-1/2 exp{ [2 rho a b - rho^2 (a^2 + b^2)] / [2(1-rho^2)]
      ## }
      rho <- par
      if (abs(rho) >= 1) {
        return(rep(NA_real_, length(w1)))
      }
      a <- stats::qnorm(pmin(w1, q1))
      a[w1 >= 0.5] <- -a[w1 >= 0.5]
      b <- stats::qnorm(pmin(w2, q2))
      b[w2 >= 0.5] <- -b[w2 >= 0.5]
      om <- 1 - rho^2
      -0.5 * log(om) + (2 * rho * a * b - rho^2 * (a^2 + b^2)) / (2 * om)
    },
    fgm = {
      ## Farlie-Gumbel-Morgenstern.
      th <- par
      if (abs(th) > 1) {
        return(rep(NA_real_, length(w1)))
      }
      v <- 1 + th * (1 - 2 * w1) * (1 - 2 * w2)
      ifelse(v > 0, log(v), NA_real_)
    },
    ## Frank.
    frank = {
      th <- par
      if (!is.finite(th)) {
        return(rep(NA_real_, length(w1)))
      }
      if (abs(th) < 1e-8) {
        return(rep(0, length(w1)))
      }
      em <- -expm1(-th) # 1 - exp(-th), signed like th
      D <- em - (-expm1(-th * w1)) * (-expm1(-th * w2))
      ok <- is.finite(D) & D != 0
      out <- rep(NA_real_, length(w1))
      out[ok] <- log(th * em) - th * (w1[ok] + w2[ok]) - 2 * log(abs(D[ok]))
      out
    },
    ## Clayton: lower-tail dependence, theta > 0, independence as theta -> 0.
    clayton = {
      th <- par
      if (!is.finite(th) || th <= 0) {
        return(if (isTRUE(all.equal(th, 0))) {
          rep(
            0,
            length(w1)
          )
        } else {
          rep(NA_real_, length(w1))
        })
      }
      l1 <- log(w1)
      l2 <- log(w2)
      z <- exp(-th * l1) + exp(-th * l2) - 1
      out <- log1p(th) - (1 + th) * (l1 + l2) - (2 + 1 / th) * log(z)
      out[!(is.finite(z) & z > 0)] <- NA_real_
      out
    },
    ## Gumbel: upper-tail dependence, theta >= 1, independence at theta = 1.
    gumbel = {
      th <- par
      if (!is.finite(th) || th < 1) {
        return(rep(NA_real_, length(w1)))
      }
      if (abs(th - 1) < 1e-12) {
        return(rep(0, length(w1)))
      }
      x <- -log(w1)
      h <- w1 >= 0.5
      x[h] <- -log1p(-q1[h])
      y <- -log(w2)
      h <- w2 >= 0.5
      y[h] <- -log1p(-q2[h])
      A <- (x^th + y^th)^(1 / th)
      ok <- is.finite(A) & A > 0 & x > 0 & y > 0
      out <- rep(NA_real_, length(w1))
      out[ok] <- -A[ok] + (th - 1) * (log(x[ok]) + log(y[ok])) +
        (1 - 2 * th) * log(A[ok]) + log(A[ok] + th - 1) -
        log(w1[ok]) - log(w2[ok])
      out
    },
    ## Joe: upper-tail dependence, heavier than Gumbel; theta >= 1.
    joe = {
      th <- par
      if (!is.finite(th) || th < 1) {
        return(rep(NA_real_, length(w1)))
      }
      if (abs(th - 1) < 1e-12) {
        return(rep(0, length(w1)))
      }
      a <- q1^th
      b <- q2^th
      z <- a + b - a * b
      ok <- is.finite(z) & z > 0
      out <- rep(NA_real_, length(w1))
      out[ok] <- (1 / th - 2) * log(z[ok]) +
        (th - 1) * (log(q1[ok]) + log(q2[ok])) +
        log(th - 1 + z[ok])
      out
    },
    NA_real_
  )
}

## Rotations.
.COP_ROT <- c(
  gaussian = NA, fgm = NA, frank = NA, independent = NA,
  clayton = 0, gumbel = 0, joe = 0,
  clayton90 = 90, clayton180 = 180, clayton270 = 270,
  gumbel90 = 90, gumbel180 = 180, gumbel270 = 270,
  joe90 = 90, joe180 = 180, joe270 = 270
)

.cop_base <- function(family) sub("(90|180|270)$", "", family)

.cop_logc_rot <- function(w1, w2, par, family, q1 = 1 - w1, q2 = 1 - w2) {
  rot <- .COP_ROT[[family]]
  base <- .cop_base(family)
  if (is.null(rot) || is.na(rot) || rot == 0) {
    return(.cop_logc(w1, w2, par, base, q1, q2))
  }
  if (rot == 90) {
    return(.cop_logc(q1, w2, par, base, w1, q2))
  }
  if (rot == 180) {
    return(.cop_logc(q1, q2, par, base, w1, w2))
  }
  .cop_logc(w1, q2, par, base, q1, w2)
}

## Independence value of each family's parameter, and its admissible range.
.cop_spec <- function(family) {
  ## Upper limits are where the density stops being computable in double
  ## precision.
  base <- .cop_base(family)
  switch(base,
    gaussian = list(par0 = 0, lo = -0.95, hi = 0.95, name = "rho"),
    fgm = list(par0 = 0, lo = -0.99, hi = 0.99, name = "theta"),
    frank = list(par0 = 1e-4, lo = -35, hi = 35, name = "theta"),
    clayton = list(par0 = 0.05, lo = 1e-6, hi = 28, name = "theta"),
    gumbel = list(par0 = 1.0001, lo = 1, hi = 17, name = "theta"),
    joe = list(par0 = 1.0001, lo = 1, hi = 30, name = "theta"),
    list(par0 = 0, lo = -0.95, hi = 0.95, name = "par")
  )
}

## Families that keep the single start at independence and do not warn.
.COP_VERIFIED <- c("gaussian", "fgm", "frank", "clayton")

## The rest, refitted to 25 samples of their own data at n = 400, theta = 2:
## the 10% and 90% quantiles of the estimates, and the percentage of fits on
## the independence bound.
.COP_RECOVERY <- rbind(
  clayton90 = c(1.2, 9.9, 0),
  clayton180 = c(0.5, 2.1, 0),
  clayton270 = c(0.3, 5.7, 8),
  gumbel = c(1.0, 3.2, 28),
  gumbel90 = c(1.0, 17.0, 32),
  gumbel180 = c(1.6, 4.2, 0),
  gumbel270 = c(1.3, 3.2, 0),
  joe = c(1.5, 4.2, 4),
  joe90 = c(1.0, 3.5, 8),
  joe180 = c(1.6, 2.6, 0),
  joe270 = c(1.7, 14.4, 0)
)

.cop_warn_family <- function(family) {
  if (!(family %in% rownames(.COP_RECOVERY))) {
    return(invisible(NULL))
  }
  r <- .COP_RECOVERY[family, ]
  warning("copsfm(copula = \"", family, "\"): the dependence parameter of ",
    "this family is weakly identified. On 25 samples generated from it at ",
    "n = 400 with theta = 2, the middle 80% of the estimates ran from ",
    format(r[[1L]], nsmall = 1), " to ", format(r[[2L]], nsmall = 1), ", and ",
    r[[3L]], "% of the fits were on the independence bound. Prefer copula = ",
    "\"frank\" or \"clayton\", and treat an estimate from this family as ",
    "exploratory. See ?copsfm.",
    call. = FALSE
  )
  invisible(NULL)
}

## A free shape in u beside a copula. From the expected information at
## n = 2000: under the gaussian copula the standard error of E[u] exceeds E[u]
## at every shape tried; under the families in .COP_SHAPE_OK it is at most 21%.
.COP_SHAPE_OK <- c("independent", "clayton", "gumbel180", "joe180")

.cop_check_shape <- function(family, udist) {
  if (family %in% .COP_SHAPE_OK) {
    return(invisible(NULL))
  }
  if (identical(family, "gaussian")) {
    stop("copsfm(udist = \"", udist, "\", copula = \"gaussian\"): this pair ",
      "is not identified in samples of any usual size. At n = 2000 the ",
      "expected standard error of the mean inefficiency is larger than the ",
      "mean itself. Use copula = \"clayton\" or \"independent\", or udist = ",
      "\"hnormal\" or \"exponential\". See ?copsfm.",
      call. = FALSE
    )
  }
  warning("copsfm(udist = \"", udist, "\", copula = \"", family, "\"): the ",
    "shape of u, the dependence parameter and the level of inefficiency are ",
    "weakly identified together. Compare with udist = \"hnormal\" or ",
    "\"exponential\", or with copula = \"independent\", before reading any ",
    "of them. See ?copsfm.",
    call. = FALSE
  )
  invisible(NULL)
}

## Starts for a free shape in u beside a copula, one row each: the mean, scale
## and shape of u, the noise scale and the copula parameter. The likelihood has
## several local optima there, and a start at independence often ends in a
## worse one. `s` is the residual standard deviation.
.cop_shape_starts <- function(udist, copula, vdist, s) {
  cpar <- switch(.cop_base(copula),
    fgm = c(-0.6, 0.6),
    frank = c(-4, 4),
    clayton = 1.5,
    gumbel = 1.75,
    2
  )
  shape <- if (identical(udist, "gamma")) c(1, 3) else c(0, 1.5)
  g <- expand.grid(cpar = cpar, shape = shape, sd_u = c(0.9, 1.2) * s)
  m <- lapply(g$shape, function(a) .sd_u_moments(1, udist, a))
  su <- g$sd_u / sqrt(vapply(m, `[[`, 0, "var"))
  cbind(
    mean = su * vapply(m, `[[`, 0, "mean"), su = su,
    au = if (identical(udist, "gamma")) log(g$shape) else g$shape * su,
    sv = 0.5 * s / sqrt(.cop_v_v2(vdist)), cpar = g$cpar
  )
}

## Second and third starts, at weak and at strong dependence with a small
## sigma_u, for the families whose default start, at independence, often ends
## in a worse local optimum (#244). `s` is the residual standard deviation.
.cop_dep_starts <- function(copula, udist, vdist, s) {
  cpar <- switch(.cop_base(copula),
    clayton = c(0.7, 4),
    gumbel = c(1.3, 3.5),
    joe = c(1.4, 4)
  )
  if (is.null(cpar) || copula %in% .COP_VERIFIED) {
    return(NULL)
  }
  sd1 <- if (identical(udist, "exponential")) 1 else sqrt(1 - 2 / pi)
  list(su = 0.6 * s / sd1, sv = 0.5 * s / sqrt(.cop_v_v2(vdist)), cpar = cpar)
}

## Marginal distributions for the two error components.

## Generalized logistic GL(alpha, delta), in Bonanno and Domma's centred
## parameterization.
.gl_z <- function(v, alpha, delta) v / delta + (digamma(alpha) - digamma(1))

.gl_ld <- function(v, alpha, delta) {
  z <- .gl_z(v, alpha, delta)
  log(alpha) - log(delta) - z - (alpha + 1) * .log1pexp(-z)
}

.gl_lp <- function(v, alpha, delta) -alpha * .log1pexp(-.gl_z(v, alpha, delta))

.gl_q <- function(p, alpha, delta) {
  delta * (-log(p^(-1 / alpha) - 1) - (digamma(alpha) - digamma(1)))
}

## Bounds on mu for "tnormal", in residual units, and on the "gamma" shape.
.TN_MU <- 10
.GAMMA_K <- c(0.1, 50)

## alpha is bounded away from 0 rather than merely from below.
.GL_ALPHA <- c(0.05, 20)

## (log density, CDF) of each marginal. Both take the SCALE parameter; the
## shape argument is ignored except by the generalized logistic, and `au` (mu
## for "tnormal", the shape for "gamma") except by the two shaped marginals.
.cop_u_ld <- function(u, su, udist, au = NULL) {
  if (identical(udist, "exponential")) {
    stats::dexp(u, rate = 1 / su, log = TRUE)
  } else if (identical(udist, "tnormal")) {
    stats::dnorm(u, au, su, log = TRUE) - stats::pnorm(au / su, log.p = TRUE)
  } else if (identical(udist, "gamma")) {
    stats::dgamma(u, shape = au, scale = su, log = TRUE)
  } else {
    log(2) + stats::dnorm(u, 0, su, log = TRUE)
  }
}

## (F_U, 1 - F_U), each computed without cancellation.
.cop_u_pq <- function(u, su, udist, au = NULL) {
  x <- u / su
  if (identical(udist, "tnormal")) {
    return(.cop_tn_pq(x, au / su))
  }
  if (identical(udist, "gamma")) {
    return(list(
      p = stats::pgamma(x, au), q = stats::pgamma(x, au, lower.tail = FALSE)
    ))
  }
  if (identical(udist, "exponential")) {
    return(list(p = -expm1(-x), q = exp(-x)))
  }
  q <- 2 * stats::pnorm(-x)
  p <- 1 - q
  sm <- which(x < 0.25)
  if (length(sm)) {
    xs <- x[sm]
    t <- xs * xs / 2
    p[sm] <- sqrt(2 / pi) * xs * (1 + t * (-1 / 3 + t * (1 / 10 + t * (-1 / 42 +
      t * (1 / 216 + t * (-1 / 1320 + t * (1 / 9360 + t * (-1 / 75600))))))))
  }
  list(p = p, q = q)
}
.cop_u_p <- function(u, su, udist, au = NULL) .cop_u_pq(u, su, udist, au)$p
.cop_u_q <- function(u, su, udist, au = NULL) .cop_u_pq(u, su, udist, au)$q

## The same for N(t, 1) truncated to x > 0.
.cop_tn_pq <- function(x, t) {
  lt <- stats::pnorm(t, log.p = TRUE)
  z <- x - t
  q <- exp(stats::pnorm(-z, log.p = TRUE) - lt)
  p <- 1 - q
  lo <- which(z < 0)
  if (length(lo)) {
    lz <- stats::pnorm(z[lo], log.p = TRUE)
    p[lo] <- -exp(lz - lt) * expm1(stats::pnorm(-t, log.p = TRUE) - lz)
  }
  ## Near zero both forms cancel; integrate the density there.
  sm <- which(x * max(1, abs(t)) < 0.25)
  if (length(sm)) {
    gl <- .gauss_legendre_01(8L)
    s <- outer(x[sm], gl$nodes)
    p[sm] <- x[sm] * exp(stats::dnorm(t, log = TRUE) - lt) *
      as.numeric(exp(t * s - s^2 / 2) %*% gl$weights)
  }
  list(p = pmin(pmax(p, 0), 1), q = pmin(q, 1))
}

.cop_v_ld <- function(v, sv, av, vdist) {
  switch(vdist,
    normal = stats::dnorm(v, 0, sv, log = TRUE),
    laplace = -log(2 * sv) - abs(v) / sv,
    .gl_ld(v, av, sv)
  )
}

## (F_V, 1 - F_V), likewise: the smaller tail is computed, the other is its
## complement.
.cop_v_pq <- function(v, sv, av, vdist) {
  if (!(vdist %in% c("normal", "laplace"))) {
    lp <- .gl_lp(v, av, sv)
    return(list(p = exp(lp), q = -expm1(lp)))
  }
  r <- if (identical(
    vdist,
    "normal"
  )) {
    stats::pnorm(-abs(v) / sv)
  } else {
    0.5 * exp(-abs(v) / sv)
  }
  p <- r
  q <- 1 - r
  up <- which(v > 0)
  p[up] <- q[up]
  q[up] <- r[up]
  list(p = p, q = q)
}
.cop_v_p <- function(v, sv, av, vdist) .cop_v_pq(v, sv, av, vdist)$p
.cop_v_q <- function(v, sv, av, vdist) .cop_v_pq(v, sv, av, vdist)$q

## Moments the starting values need: the coefficient of sigma_u^3 in the third
## central moment of -u, the coefficient of sigma_u^2 in Var(u), E[u]/sigma_u,
## and the coefficient of delta_v^2 in Var(v) at alpha = 1.
.cop_u_k3 <- function(udist) {
  if (identical(
    udist,
    "exponential"
  )) {
    -2
  } else {
    sqrt(2 / pi) * (1 - 4 / pi)
  }
}
.cop_u_v2 <- function(udist) {
  if (identical(
    udist,
    "exponential"
  )) {
    1
  } else {
    1 - 2 / pi
  }
}
.cop_u_m1 <- function(udist) {
  if (identical(
    udist,
    "exponential"
  )) {
    1
  } else {
    sqrt(2 / pi)
  }
}
.cop_v_v2 <- function(vdist) {
  switch(vdist,
    normal = 1,
    laplace = 2,
    pi^2 / 3
  )
}

## Starting sigma_v from the moments, or half the residual SD where they do
## not identify Var(v). notes/code_history/copsfm.md (A90).
.cop_sv_start <- function(m2, su0, sd_e, udist, vdist) {
  sv2 <- (m2 - .cop_u_v2(udist) * su0^2) / .cop_v_v2(vdist)
  if (is.finite(sv2) && sv2 > (0.05 * sd_e)^2) {
    sqrt(sv2)
  } else {
    0.5 * sd_e /
      sqrt(.cop_v_v2(vdist))
  }
}

## ---------------------------------------------------------------------------
## The integral over u (A74). See notes/code_history/copsfm.md.
## ---------------------------------------------------------------------------

## Log integrand of f_eps at nodes U, one eps per node. NULL when the copula
## density is not computable at the parameter.
.cop_node_ld <- function(U, eps, S, su, sv, av, udist, vdist, copula, cpar,
                         parts = FALSE, au = NULL) {
  vv <- S * (eps + U)
  lv <- .cop_v_ld(vv, sv, av, vdist)
  lu <- .cop_u_ld(U, su, udist, au)
  if (identical(copula, "independent") || is.null(cpar) || is.na(cpar)) {
    return(if (parts) list(lv = lv, lu = lu, lc = 0 * lu) else lv + lu)
  }
  cl <- function(w) {
    w[w < 1e-12] <- 1e-12
    w[w > 1 - 1e-12] <- 1 - 1e-12
    w
  }
  a <- .cop_v_pq(vv, sv, av, vdist)
  b <- .cop_u_pq(U, su, udist, au)
  lc <- .cop_logc_rot(cl(a$p), cl(b$p), cpar, copula, cl(a$q), cl(b$q))
  if (any(!is.finite(lc))) {
    return(NULL)
  }
  if (parts) list(lv = lv, lu = lu, lc = lc) else lv + lu + lc
}

## Log-odds of the marginals, used only to place breakpoints.
.cop_u_lo <- function(u, su, udist, au = NULL) {
  x <- u / su
  if (identical(udist, "tnormal")) {
    lq <- stats::pnorm(au / su - x, log.p = TRUE) -
      stats::pnorm(au / su, log.p = TRUE)
    return(log(.cop_u_p(u, su, udist, au)) - lq)
  }
  if (identical(udist, "gamma")) {
    return(stats::pgamma(x, au, log.p = TRUE) -
      stats::pgamma(x, au, lower.tail = FALSE, log.p = TRUE))
  }
  lq <- if (identical(udist, "exponential")) {
    -x
  } else {
    log(2) + stats::pnorm(-x,
      log.p = TRUE
    )
  }
  log(.cop_u_p(u, su, udist)) - lq
}
.cop_v_lo <- function(v, sv, av, vdist) {
  switch(vdist,
    normal = stats::pnorm(v / sv, log.p = TRUE) - stats::pnorm(-v / sv,
      log.p = TRUE
    ),
    laplace = {
      x <- -abs(v) / sv
      sign(v) * (log1p(-0.5 * exp(x)) - log(0.5) - x)
    },
    {
      lp <- .gl_lp(v, av, sv)
      lp - log(-expm1(lp))
    }
  )
}

## Breakpoint levels, in log-odds. Dense where a marginal's bulk is, sparse in
## its tails, and +-27.63 is where the copula arguments are clamped at 1e-12.
.COP_LEV <- local({
  k <- log(1e-12) - log1p(-1e-12)
  l <- c(1, 2.5, 4.5, 7, 10, 14, 19, 24, -k, 34)
  c(rev(-l), 0, l)
})

.COP_REL <- c(1, 2.5, 4.5, 7, 10, 14, 19, 24, 34)

## u (resp. v) at which the log-odds of F_U (resp. F_V) equal each level.
.cop_u_at_lev <- function(su, udist, au = NULL) {
  a <- .COP_LEV
  if (identical(udist, "gamma")) {
    return(su * ifelse(a < 0,
      stats::qgamma(stats::plogis(a, log.p = TRUE), au, log.p = TRUE),
      stats::qgamma(stats::plogis(-a, log.p = TRUE), au,
        lower.tail = FALSE, log.p = TRUE
      )
    ))
  }
  if (identical(udist, "tnormal")) {
    t <- au / su
    lt <- stats::pnorm(t, log.p = TRUE)
    x <- t - stats::qnorm(stats::plogis(-a, log.p = TRUE) + lt, log.p = TRUE)
    ## Close to zero: the inverse of the CDF without the -x^2 / 2 term.
    g <- stats::plogis(a) * exp(lt - stats::dnorm(t, log = TRUE))
    x0 <- if (abs(t) < 1e-8) g else log1p(pmax(t * g, -1 + 1e-16)) / t
    sm <- is.finite(x0) & x0 < 0.1
    x[sm] <- x0[sm]
    return(su * pmax(x, .Machine$double.xmin))
  }
  if (identical(udist, "exponential")) {
    return(su * ifelse(a > 30, a, log1p(exp(a))))
  }
  lp <- stats::plogis(a, log.p = TRUE)
  lq <- stats::plogis(-a, log.p = TRUE)
  su * sqrt(ifelse(a < 0, stats::qchisq(lp, 1, log.p = TRUE),
    stats::qchisq(lq, 1, lower.tail = FALSE, log.p = TRUE)
  ))
}
.cop_v_at_lev <- function(sv, av, vdist, b = .COP_LEV) {
  lp <- stats::plogis(b, log.p = TRUE)
  lq <- stats::plogis(-b, log.p = TRUE)
  switch(vdist,
    normal = sv * ifelse(b < 0, stats::qnorm(lp, log.p = TRUE),
      -stats::qnorm(lq, log.p = TRUE)
    ),
    laplace = sv * ifelse(b < 0, log(2) + lp, ifelse(b == 0, 0,
      -(log(2) + lq)
    )),
    {
      x <- -lp / av
      sv * (-ifelse(x > 30, x + log1p(-exp(-x)),
        log(expm1(x))
      ) - (digamma(av) - digamma(1)))
    }
  )
}

## How fast the log copula density can change per unit of log-odds of either
## argument; it sets how finely a piece is cut.
.cop_kappa <- function(copula, cpar) {
  if (identical(copula, "independent") || is.null(cpar) || is.na(cpar)) {
    return(0)
  }
  switch(.cop_base(copula),
    gaussian = 2 * abs(cpar) / (1 - cpar^2),
    fgm = 1,
    frank = abs(cpar) / 2,
    clayton = 1 + cpar,
    cpar
  )
}

## Gauss-Legendre on (0, 1) for any n, including the 2- and 3-point rules
## .gauss_legendre_01() does not serve.
.cop_gl01 <- function(n) {
  if (n >= 5L) {
    return(.gauss_legendre_01(as.integer(n)))
  }
  x <- switch(n,
    0,
    c(-1, 1) / sqrt(3),
    c(-1, 0, 1) * sqrt(3 / 5),
    c(-1, -1, 1, 1) * sqrt(3 / 7 + c(2, -2, -2, 2) / 7 * sqrt(6 / 5))
  )
  w <- switch(n,
    2,
    c(1, 1),
    c(5, 8, 5) / 9,
    (18 + c(-1, 1, 1, -1) * sqrt(30)) / 36
  )
  o <- order(x)
  list(nodes = (x[o] + 1) / 2, weights = w[o] / 2)
}

## Nodes and log weights for the integral over u, per observation.
.cop_quad <- function(eps, S, su, sv, av, udist, vdist, copula, cpar,
                      tol = 1e-10, u_a = .cop_u_at_lev(su, udist, au), m = 8L,
                      au = NULL) {
  n <- length(eps)
  L <- .COP_LEV
  nl <- length(L)
  v_b <- .cop_v_at_lev(sv, av, vdist)
  UB <- outer(-eps, S * v_b, "+")
  ## Where the noise at u = 0 is already past the last level, its density
  ## falls by about one log unit per unit of log-odds, so the same steps are
  ## taken from where it starts.
  B0 <- .cop_v_lo(S * eps, sv, av, vdist)
  far <- which(abs(B0) > 30)
  RL <- matrix(NA_real_, n, length(.COP_REL))
  if (length(far)) RL[far, ] <- outer(B0[far], S * .COP_REL, "+")
  UR <- matrix(Inf, n, length(.COP_REL))
  if (length(far)) {
    UR[far, ] <- S * .cop_v_at_lev(
      sv, av, vdist,
      RL[far, ]
    ) - eps[far]
  }
  UB <- cbind(UB, UR)
  BR <- cbind(matrix(u_a, n, nl, byrow = TRUE), UB)
  Aval <- cbind(matrix(L, n, nl, byrow = TRUE), matrix(NA_real_, n, ncol(UB)))
  Bval <- cbind(matrix(NA_real_, n, nl), matrix(L, n, nl, byrow = TRUE), RL)
  pos <- is.finite(UB) & UB > 0
  Aval[, nl + seq_len(ncol(UB))][pos] <- .cop_u_lo(UB[pos], su, udist, au)
  Bval[, seq_len(nl)] <- .cop_v_lo(S * (eps + BR[, seq_len(nl)]), sv, av, vdist)
  BR[!(BR > 0)] <- Inf
  K <- ncol(BR)
  rr <- rep(seq_len(n), K)
  o <- order(rr, as.vector(BR))
  BR <- matrix(as.vector(BR)[o], n, K, byrow = TRUE)
  Aval <- pmin(
    pmax(matrix(as.vector(Aval)[o], n, K, byrow = TRUE), -1e100),
    1e100
  )
  Bval <- pmin(
    pmax(matrix(as.vector(Bval)[o], n, K, byrow = TRUE), -1e100),
    1e100
  )
  fin <- is.finite(BR)
  ## Scout: the integrand, per unit of log u, at every breakpoint.
  sc <- matrix(-Inf, n, K)
  ld <- .cop_node_ld(BR[fin], matrix(eps, n, K)[fin], S, su, sv, av, udist,
    vdist, copula, cpar,
    parts = TRUE, au = au
  )
  if (is.null(ld)) {
    return(NULL)
  }
  sc[fin] <- ld$lv + ld$lu + ld$lc + log(BR[fin])
  sc[is.nan(sc)] <- -Inf
  ## Each component at each breakpoint, for the variation inside a piece.
  cmp <- lapply(list(ld$lv, ld$lu, ld$lc, log(BR[fin])), function(x) {
    out <- matrix(0, n, K)
    out[fin] <- x
    out[!is.finite(out)] <- 0
    out
  })
  ## Interior pieces.
  j1 <- seq_len(K - 1L)
  j2 <- j1 + 1L
  ok <- fin[, j2, drop = FALSE]
  lo <- log(BR[, j1, drop = FALSE])
  wd <- log(BR[, j2, drop = FALSE]) - lo
  ok <- ok & wd > 0
  A1 <- Aval[, j1, drop = FALSE]
  A2 <- Aval[, j2, drop = FALSE]
  B1 <- Bval[, j1, drop = FALSE]
  B2 <- Bval[, j2, drop = FALSE]
  d_ab <- abs(A2 - A1) + abs(B2 - B1)
  ## A copula ridge lies along A = B or A = -B; a piece that crosses one can
  ## hide a peak that neither end shows.
  cross <- (A1 - B1) * (A2 - B2) <= 0 | (A1 + B1) * (A2 + B2) <= 0 |
    pmin(abs(A1 - B1), abs(A2 - B2), abs(A1 + B1), abs(A2 + B2)) < 2
  ## Monotone components that move in opposite directions can peak inside a
  ## piece by up to the smaller of their total rise and total fall.
  up <- 0
  dn <- 0
  for (x in cmp) {
    d <- x[, j2, drop = FALSE] - x[, j1, drop = FALSE]
    up <- up + pmax(d, 0)
    dn <- dn - pmin(d, 0)
  }
  lam <- abs(sc[, j2, drop = FALSE] - sc[, j1, drop = FALSE]) +
    2 * pmin(up, dn) + d_ab * .cop_kappa(copula, cpar) * cross
  lam[!is.finite(lam)] <- 80
  score <- pmax(sc[, j1, drop = FALSE], sc[, j2, drop = FALSE]) + log(wd)
  score[!ok] <- -Inf
  ## Head piece (0, b_1) and tail piece (b_last, Inf); both in the deep tail
  ## of F_U, so a single piece each.
  nfin <- rowSums(fin)
  b1 <- BR[, 1L]
  b_l <- BR[cbind(seq_len(n), nfin)]
  s_l <- sc[cbind(seq_len(n), nfin)]
  h_l <- pmin(
    switch(udist,
      exponential = ,
      gamma = rep_len(su, n),
      tnormal = su^2 / pmax(b_l - au, su),
      su^2 / b_l
    ),
    sv
  )
  M <- pmax(apply(score, 1L, max), sc[, 1L], s_l + log(h_l / b_l))
  M[!is.finite(M)] <- 0
  ## Prune, then cut.
  rowk <- (seq_along(score) - 1L) %% n + 1L
  lp <- pmin(score - M[rowk], 0)
  keep <- which(ok & lp + lam - abs(sc[, j2, drop = FALSE] - sc[, j1,
    drop = FALSE
  ]) > -40)
  lp <- lp[keep]
  lmk <- lam[keep]
  ms <- sort(unique(c(2L, 3L, 5L, m)))
  cost <- vapply(ms, function(mm) {
    lk <- log(2 * mm + 1) + 3 * lfactorial(2 * mm) - (2 * mm + 1) * log(2) - 4 *
      lfactorial(mm)
    Lam <- 2 * exp((log(tol) - lp + lk) / (2 * mm + 1))
    pmin(pmax(ceiling(lmk / Lam), 1), 1e6) * mm
  }, numeric(length(keep)))
  cost <- matrix(cost, ncol = length(ms))
  pick <- max.col(-cost, ties.method = "first")
  kk <- pmin(cost[cbind(seq_along(keep), pick)] / ms[pick], 64)
  row <- rowk[keep]
  Ul <- list()
  LWl <- list()
  Rl <- list()
  for (g in unique(pick)) {
    sel <- which(pick == g)
    mm <- ms[g]
    gl <- .cop_gl01(mm)
    sub <- rep(sel, kk[sel])
    hw <- wd[keep][sub] / kk[sub]
    slo <- lo[keep][sub] + (sequence(kk[sel]) - 1) * hw
    t_mat <- outer(hw, gl$nodes) + slo
    Ul[[g]] <- as.vector(exp(t_mat))
    LWl[[g]] <- as.vector(outer(log(hw), log(gl$weights), "+") + t_mat)
    Rl[[g]] <- rep(row[sub], mm)
  }
  U <- unlist(Ul)
  LW <- unlist(LWl)
  R <- unlist(Rl)
  gl <- .gauss_legendre_01(as.integer(m))
  ## Head and tail pieces: m nodes each.
  Uh <- outer(b1, gl$nodes)
  LWh <- log(outer(b1, gl$weights))
  tt <- gl$nodes / (1 - gl$nodes)
  Ut <- b_l + outer(h_l, tt)
  LWt <- log(outer(h_l, gl$weights / (1 - gl$nodes)^2))
  list(
    U = c(as.vector(U), as.vector(Uh), as.vector(Ut)),
    LW = c(as.vector(LW), as.vector(LWh), as.vector(LWt)),
    row = c(R, rep(seq_len(n), 2L * m)), M = M
  )
}

## log f_eps by .cop_quad(); with `parts = TRUE`, also the nodes and their
## normalized weights, for the efficiency predictors.
.cop_log_dens <- function(eps, S, su, sv, av, udist, vdist, copula, cpar,
                          tol = 1e-10, u_a = .cop_u_at_lev(su, udist, au),
                          parts = FALSE, au = NULL) {
  q <- .cop_quad(eps, S, su, sv, av, udist, vdist, copula, cpar, tol, u_a,
    au = au
  )
  if (is.null(q)) {
    return(NULL)
  }
  ld <- .cop_node_ld(q$U, eps[q$row], S, su, sv, av, udist, vdist, copula, cpar,
    au = au
  )
  if (is.null(ld)) {
    return(NULL)
  }
  lg <- ld + q$LW
  lg[is.nan(lg)] <- -Inf
  s <- rowsum(exp(lg - q$M[q$row]), q$row, reorder = TRUE)[, 1L]
  out <- log(s) + q$M
  if (!parts) {
    return(out)
  }
  list(logf = out, U = q$U, row = q$row, w = exp(lg - out[q$row]))
}

copsfm <- function(formula,
                   data,
                   copula = c(
                     "gaussian", "fgm", "frank",
                     "clayton", "clayton90", "clayton180", "clayton270",
                     "gumbel", "gumbel90", "gumbel180", "gumbel270",
                     "joe", "joe90", "joe180", "joe270",
                     "independent"
                   ),
                   inefdec = TRUE,
                   udist = c("hnormal", "exponential", "tnormal", "gamma"),
                   vdist = c("normal", "logistic", "glogistic", "laplace"),
                   n_nodes = 128,
                   maxit.bobyqa = 10000,
                   maxit.psoptim = 1000,
                   maxit.optim = 1000,
                   start_val = FALSE,
                   PSopt = FALSE,
                   optHessian = TRUE,
                   Method = "L-BFGS-B",
                   verbose = FALSE,
                   keep_objective = FALSE,
                   rand.psoptim = NULL) {
  .check_optim_method(Method)
  call <- match.call()
  data_supplied <- if (!missing(data)) data
  copula <- match.arg(copula)
  udist <- match.arg(udist)
  vdist <- match.arg(vdist)
  has_cop <- !identical(copula, "independent")
  has_au <- udist %in% c("tnormal", "gamma")
  if (has_au) .cop_check_shape(copula, udist) else .cop_warn_family(copula)
  start_time <- Sys.time()

  if (missing(formula) || !inherits(
    formula,
    "formula"
  ) || length(formula) != 3L) {
    stop("copsfm(): `formula` must be a two-sided formula, e.g. y ~ x1 + x2.",
      call. = FALSE
    )
  }
  .reject_offset(formula, "copsfm")
  if (any(grepl("|", deparse(formula), fixed = TRUE))) {
    stop("copsfm(): `formula` must not contain a `|` segment. Determinants of ",
      "the variance are not yet supported alongside a copula.",
      call. = FALSE
    )
  }
  if (missing(data) || !is.data.frame(data)) {
    stop("copsfm(): `data` must be a data.frame.", call. = FALSE)
  }
  if (length(inefdec) != 1L || !is.logical(inefdec) || is.na(inefdec)) {
    stop("copsfm(): `inefdec` must be TRUE or FALSE.", call. = FALSE)
  }
  if (length(n_nodes) != 1L || !is.numeric(n_nodes) || n_nodes < 16) {
    stop("copsfm(): `n_nodes` must be a single number >= 16.", call. = FALSE)
  }

  mf <- stats::model.frame(formula, data = data, na.action = stats::na.omit)
  y <- as.numeric(stats::model.response(mf))
  X <- stats::model.matrix(stats::terms(mf), mf)
  .stop_if_aliased(X, "the frontier", "copsfm()")
  n <- length(y)
  k <- ncol(X)
  np <- k + 2L + has_au + (vdist == "glogistic") + has_cop
  if (n <= np) {
    stop("copsfm(): ", n, " observations cannot identify ", np,
      " parameters.",
      call. = FALSE
    )
  }
  S <- if (isTRUE(inefdec)) 1 else -1
  cs <- if (has_cop) .cop_spec(copula) else NULL

  ## The integral over u is by Gauss-Legendre on pieces placed per
  ## observation (.cop_quad(), A74). n_nodes sets the target error in log f:
  ## 1e-10 at the default 128, tenfold looser or tighter per 32 nodes.
  q_tol <- min(max(1e-10 * 10^((128 - n_nodes) / 32), 1e-14), 1e-6)
  c_a <- if (!has_au) .cop_u_at_lev(1, udist)
  .log_dens <- function(eps, su, sv, av, cpar, au = NULL, parts = FALSE) {
    out <- .cop_log_dens(eps, S, su, sv, av, udist, vdist,
      if (has_cop) copula else "independent", cpar, q_tol,
      u_a = if (has_au) .cop_u_at_lev(su, udist, au) else su * c_a,
      parts = parts, au = au
    )
    if (is.null(out)) {
      return(if (parts) NULL else rep(NA_real_, length(eps)))
    }
    out
  }

  ## Starting values.
  ols <- stats::lm.fit(x = X, y = y)
  e0 <- as.numeric(ols$residuals)
  m2 <- mean(e0^2)
  m3 <- mean(e0^3)
  k3 <- .cop_u_k3(udist)
  su0 <- if (S * m3 < 0) (S * m3 / k3)^(1 / 3) else 0.5 * stats::sd(e0)
  uy <- .unit_of(stats::sd(e0))
  .fl <- 1e-3 * min(uy, 1)
  su0 <- if (is.finite(su0)) max(su0, .fl) else max(0.5 * stats::sd(e0), .fl)
  ## Var(eps) = Var(v) + Var(u), and for a generalized logistic at alpha = 1
  ## Var(v) is delta_v^2 pi^2/3 rather than delta_v^2.
  ## Not floored at 0.001 where dependence breaks the moment identity (A90).
  sv0 <- .cop_sv_start(m2, su0, stats::sd(e0), udist, vdist)
  b0 <- as.numeric(ols$coefficients)
  if (attr(stats::terms(mf), "intercept") == 1L) {
    b0[1L] <- b0[1L] + S * su0 * .cop_u_m1(udist)
  }

  ## Layout: beta, log sigma_u, log delta_v, then mu or the log shape of u,
  ## then log alpha_v where the noise carries a shape, then the copula
  ## parameter where there is a copula.
  i_b <- seq_len(k)
  i_su <- k + 1L
  i_sv <- k + 2L
  i_au <- NA_integer_
  i_av <- NA_integer_
  i_c <- NA_integer_
  start_v <- c(b0, log(su0), log(sv0))
  par_names <- c(
    colnames(X), "sigma_u",
    if (identical(vdist, "normal")) "sigma_v" else "delta_v"
  )
  span <- pmax(10 * abs(b0), 10)
  lower1 <- c(b0 - span, rep(log(1e-6 * uy), 2))
  upper1 <- c(b0 + span, rep(log(1e4 * uy), 2))
  if (has_au) {
    ## Starts at the marginal it nests: half-normal, exponential.
    i_au <- length(start_v) + 1L
    start_v <- c(start_v, 0)
    tn <- identical(udist, "tnormal")
    par_names <- c(par_names, if (tn) "mu" else "shape_u")
    lower1 <- c(lower1, if (tn) -.TN_MU * uy else log(.GAMMA_K[1L]))
    upper1 <- c(upper1, if (tn) .TN_MU * uy else log(.GAMMA_K[2L]))
  }
  if (identical(vdist, "glogistic")) {
    i_av <- length(start_v) + 1L
    start_v <- c(start_v, 0) # alpha_v = 1, the symmetric case
    par_names <- c(par_names, "alpha_v")
    lower1 <- c(lower1, log(.GL_ALPHA[1L]))
    upper1 <- c(upper1, log(.GL_ALPHA[2L]))
  }
  if (has_cop) {
    i_c <- length(start_v) + 1L
    start_v <- c(start_v, cs$par0)
    par_names <- c(par_names, cs$name)
    lower1 <- c(lower1, cs$lo)
    upper1 <- c(upper1, cs$hi)
  }
  ## A numeric start_val is in the order and on the scale of the rows of
  ## `out`, the scales as scales; they are mapped here to the log scale the
  ## optimizer works on. It used to be ignored without a word.
  if (is.numeric(start_val)) {
    if (length(start_val) != length(start_v) || any(!is.finite(start_val))) {
      stop("copsfm(): `start_val` must be ", length(start_v), " finite ",
        "numbers, in the order ", paste(par_names, collapse = ", "),
        "; it has length ", length(start_val), ".",
        call. = FALSE
      )
    }
    .is_sc <- c(
      i_su, i_sv, if (identical(udist, "gamma")) i_au,
      if (!is.na(i_av)) i_av
    )
    if (any(start_val[.is_sc] <= 0)) {
      stop("copsfm(): the starting values for ",
        paste(par_names[.is_sc], collapse = ", "), " must be positive.",
        call. = FALSE
      )
    }
    start_v <- as.numeric(start_val)
    start_v[.is_sc] <- log(start_v[.is_sc])
    ## The frontier box is centred on OLS; widen it to hold the supplied
    ## coefficients. The other parameters keep their fixed ranges.
    lower1[i_b] <- pmin(lower1[i_b], start_v[i_b] - span)
    upper1[i_b] <- pmax(upper1[i_b], start_v[i_b] + span)
    start_v <- pmin(pmax(start_v, lower1), upper1)
  }
  if (isTRUE(start_val)) names(start_v) <- par_names

  ## A large FINITE penalty, not .Machine$double.xmax.
  .PEN <- 1e12

  ## mu or the shape of u, clamped to its box; NULL without one.
  .au_of <- function(th) {
    if (!has_au) {
      return(NULL)
    }
    a <- min(max(th[i_au], lower1[i_au]), upper1[i_au])
    if (identical(udist, "gamma")) exp(a) else a
  }

  ## `per_obs = TRUE` returns per-observation log-likelihoods (estfun, BHHH).
  like_fn <- function(th, per_obs = FALSE) {
    ## A refused draw must keep its length under per_obs; the scalar barrier
    ## would collapse estfun()'s matrix to a single row.
    .bail <- function() if (isTRUE(per_obs)) rep(-.PEN / n, n) else .PEN
    if (!all(is.finite(th))) {
      return(.bail())
    }
    su <- exp(pmin(th[i_su], 12 + log(uy)))
    sv <- exp(pmin(th[i_sv], 12 + log(uy)))
    ## CLAMPED, not rejected.
    av <- if (is.na(i_av)) {
      1
    } else {
      exp(min(max(th[i_av], log(.GL_ALPHA[1L])), log(.GL_ALPHA[2L])))
    }
    au <- .au_of(th)
    ## CLAMPED, not rejected -- the same reasoning as alpha_v above.
    cpar <- if (has_cop) min(max(th[i_c], cs$lo), cs$hi) else NULL
    eps <- S * as.numeric(y - X %*% th[i_b])
    ll <- .log_dens(eps, su, sv, av, cpar, au)
    if (any(!is.finite(ll))) {
      return(.bail())
    }
    if (isTRUE(per_obs)) {
      return(ll)
    }
    ## The scaffold MINIMIZES; every likelihood here returns the negative sum.
    -sum(ll)
  }

  like_fn <- .with_units(
    like_fn,
    c(
      .unit_beta(X, uy), 1, 1, if (has_au) if (udist == "gamma") 1 else uy,
      rep(1, length(start_v) - k - 2L - has_au)
    )
  )
  if (has_au && has_cop && !is.numeric(start_val)) {
    st <- .cop_shape_starts(udist, copula, vdist, stats::sd(e0))
    cand <- lapply(seq_len(nrow(st)), function(j) {
      z <- start_v
      if (attr(stats::terms(mf), "intercept") == 1L) {
        z[1L] <- ols$coefficients[[1L]] + S * st[j, "mean"]
      }
      z[c(i_su, i_sv, i_au, i_c)] <- c(
        log(st[j, "su"]), log(st[j, "sv"]), st[j, "au"], st[j, "cpar"]
      )
      pmin(pmax(z, lower1), upper1)
    })
    start_v <- cand[[which.min(vapply(cand, like_fn, 0))]]
  }
  opt_bobyqa <- .opt_bobyqa(
    fn = like_fn, start_v = start_v,
    lower_bobyqa = lower1, upper_bobyqa = upper1,
    maxit.bobyqa = maxit.bobyqa, bob_tf = TRUE, rhobeg = NA, rhoend = NA,
    verbose = verbose
  )
  ## Searches from dependence, kept only where better by more than rounding.
  st <- if (has_cop && !is.numeric(start_val)) {
    .cop_dep_starts(copula, udist, vdist, stats::sd(e0))
  }
  for (cp0 in st$cpar) {
    z <- start_v
    z[i_b] <- as.numeric(ols$coefficients)
    if (attr(stats::terms(mf), "intercept") == 1L) {
      z[1L] <- z[1L] + S * st$su * .cop_u_m1(udist)
    }
    z[c(i_su, i_sv, i_c)] <- c(log(st$su), log(st$sv), cp0)
    uz <- .units(like_fn, length(z))
    nlm2 <- tryCatch(
      .nlminb_u(z, like_fn,
        lower = .unit_box(lower1, z, uz), units = uz,
        upper = .unit_box(upper1, z, uz) / if (is.null(uz)) 1 else uz,
        control = list(iter.max = maxit.bobyqa, eval.max = maxit.bobyqa)
      ),
      error = function(e) NULL
    )
    if (isTRUE(nlm2$objective < .as_optim(opt_bobyqa$bob1)$value - 1e-6)) {
      opt_bobyqa <- list(start_v = nlm2$par, bob1 = nlm2)
    }
  }
  start_v <- opt_bobyqa$start_v
  bob1 <- opt_bobyqa$bob1

  opt_psoptim <- .opt_psoptim(
    fn = like_fn, start_v,
    lower_psoptim = lower1, rand.psoptim = rand.psoptim,
    upper_psoptim = upper1, maxit.psoptim, psopt_tf = PSopt,
    rand.order = FALSE, verbose = verbose
  )
  start_v <- opt_psoptim$start_v
  opt00 <- opt_psoptim$opt00

  opt_optim <- .opt_optim(
    fn = like_fn, start_v = start_v,
    lower_optim = lower1, upper_optim = upper1, maxit.optim = maxit.optim,
    opt.TF = optHessian, method = Method, optHessian = TRUE, verbose = verbose
  )
  start_v <- opt_optim$start_v
  opt <- opt_optim$opt
  end_time <- .end_time(start_time)

  if (optHessian == FALSE && PSopt == FALSE) {
    opt <- .as_optim(bob1)
    st_err <- rep(NA, length(opt$par))
  }
  if (optHessian == FALSE && PSopt == TRUE) {
    opt <- opt00
    st_err <- rep(NA, length(opt$par))
  }
  if (optHessian == TRUE) {
    ## The colMeans test catches an all-zero Hessian only; a singular but
    ## non-zero one made solve() error and discard a finished fit -- minutes of
    ## one, this being simulated ML (A65).
    st_err <- if (isTRUE(as.numeric(sum(colMeans(opt$hessian))) == 0)) {
      rep(NA, length(opt$par))
    } else {
      tryCatch(suppressWarnings(sqrt(diag(.solve_hessian(opt$hessian)))),
        error = function(e) rep(NA_real_, length(opt$par))
      )
    }
  }

  th <- opt$par
  su <- exp(th[i_su])
  sv <- exp(th[i_sv])
  av <- if (is.na(i_av)) 1 else exp(th[i_av])
  cpar <- if (has_cop) th[i_c] else NA_real_
  par <- c(th[i_b], su, sv)
  se <- c(st_err[i_b], su * st_err[i_su], sv * st_err[i_sv])
  au <- .au_of(th)
  au_sc <- if (identical(udist, "gamma")) au else 1
  if (has_au) {
    par <- c(par, au)
    se <- c(se, au_sc * st_err[i_au])
  }
  ## alpha_v is estimated as log alpha_v and reported on its own scale, so its
  ## standard error carries the same delta-method factor the two scales do.
  if (!is.na(i_av)) {
    par <- c(par, av)
    se <- c(se, av * st_err[i_av])
  }
  if (has_cop) {
    par <- c(par, cpar)
    se <- c(se, st_err[i_c])
  }

  out <- matrix(NA_real_, 3L, length(par))
  rownames(out) <- c("par", "st_err", "t-val")
  colnames(out) <- par_names
  out[1, ] <- par
  out[2, ] <- se
  out[3, ] <- par / se

  ## Reported on the reported scale and names: the delta-method factors above
  ## carry a missing estimation-scale standard error straight through (A65).
  .sm <- if (optHessian == TRUE) {
    .se_missing_report(
      out["st_err", ], colnames(out), opt$hessian,
      paste0("copsfm(copula = \"", copula, "\"): ")
    )
  } else {
    NULL
  }
  if (!is.null(.sm)) warning(.sm$message, call. = FALSE)
  .au_at <- if (has_au) {
    .near <- 1e-3 * (upper1[i_au] - lower1[i_au])
    c(lower = th[i_au] < lower1[i_au] + .near, upper = th[i_au] >
      upper1[i_au] - .near)
  }
  if (any(.au_at)) {
    warning("copsfm(udist = \"", udist, "\"): ", par_names[i_au],
      " reached its ", names(which(.au_at))[1L], " bound, so these data do ",
      "not determine it",
      if (tn && .au_at[["lower"]]) {
        ". There u is close to exponential; try udist = \"exponential\""
      } else if (.au_at[["upper"]]) {
        ". There u is close to normal, and cannot be told from the noise"
      },
      ". Read `u` through its mean, not through this parameter.",
      call. = FALSE
    )
  }

  ## The efficiency predictors, by the same quadrature -- and from the same
  ## closure -- that the likelihood used.
  eps <- S * as.numeric(y - X %*% th[i_b])
  qp <- .log_dens(eps, su, sv, av, if (has_cop) cpar else NULL, au,
    parts = TRUE
  )
  jlms <- as.numeric(rowsum(qp$w * qp$U, qp$row, reorder = TRUE))
  ## Battese-Coelli, E[exp(-u) | eps]. Free here, and it is the quantity the
  ## copula literature reports; exp(-jlms) is kept as `efficiency` because that
  ## is what this function has always returned under that name.
  exp_u_hat <- as.numeric(rowsum(qp$w * exp(-qp$U), qp$row, reorder = TRUE))

  results <- list(
    t(out), c(opt), end_time, start_v, "COP", formula, copula, cpar,
    udist, vdist, av, jlms, exp(-jlms), exp_u_hat, S, n, as.integer(n_nodes),
    out["par", ], out["st_err", ], out["t-val", ], call
  )
  class(results) <- "sfareg"
  names(results) <- c(
    "out", "opt", "total_time", "start_v", "model_name", "formula", "copula",
    "copula_par", "udist", "vdist", "alpha_v", "jlms", "efficiency",
    "exp_u_hat", "S", "nobs", "n_nodes",
    "coefficients", "std.errors", "t.values", "call"
  )
  results$inefdec <- isTRUE(inefdec)
  if (has_au) {
    results$shape_u <- unname(au)
    results$shape_u_at_bound <- any(.au_at)
  }
  ## Appended, not rebuilt: re-listing twenty-one values against twenty-one
  ## names to add one field is how a misalignment gets introduced.
  if (!is.null(.sm)) results$se_unresolved <- .sm
  ## Optionally retain the objective for estfun()/vcov(type = "bhhh").
  results$par_index <- c(
    i_b, i_su, i_sv, if (has_au) i_au,
    if (!is.na(i_av)) i_av else NULL,
    if (has_cop) i_c else NULL
  )
  results$par_scale <- c(
    rep(1, length(i_b)), su, sv, if (has_au) au_sc,
    if (!is.na(i_av)) av else NULL,
    if (has_cop) 1 else NULL
  )
  if (isTRUE(keep_objective)) results$objective <- like_fn
  .sfa_keep_data(results, data_supplied)
}
