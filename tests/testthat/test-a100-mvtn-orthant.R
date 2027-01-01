## A100: psfm("PL80_MVTN")'s orthant probabilities and scores. The likelihood
## meets only equicorrelated covariances r I + q J; for q >= 0 the orthant is a
## 1-D integral over the common factor, so each piece is pinned against
## integrate() on that integral, not against a fit.

.orth_by_integrate <- function(m, r, q) {
  lw <- function(c) {
    dnorm(c, log = TRUE) +
      vapply(c, function(cc) {
        sum(pnorm(-(m + sqrt(q) * cc) / sqrt(r),
          log.p = TRUE
        ))
      }, 1)
  }
  md <- optimize(lw, c(-60, 60), maximum = TRUE)$maximum
  l0 <- lw(md)
  l0 + log(integrate(function(c) exp(lw(c) - l0), -Inf, Inf,
    rel.tol = 1e-13
  )$value)
}

test_that(paste0(
  "the equicorrelated orthant is exact for q >= 0, deep in ",
  "the tail too"
), {
  set.seed(1)
  cases <- list(
    list(rnorm(6), 0.5, 0.3), list(rnorm(6, 2), 0.2, 0.5),
    list(rep(4, 6), 0.3, 0.1), list(rnorm(10, -1), 1, 2),
    list(rnorm(3), 0.4, 0)
  )
  for (a in cases) {
    expect_equal(.equi_log_orthant(a[[1]], a[[2]], a[[3]]),
      .orth_by_integrate(a[[1]], a[[2]], a[[3]]),
      tolerance = 1e-10
    )
  }
  ## rows are independent problems
  M <- rbind(cases[[1]][[1]], rnorm(6, 1))
  expect_equal(.equi_log_orthant(M, 0.5, 0.3),
    c(.orth_by_integrate(M[1, ], 0.5, 0.3), .orth_by_integrate(
      M[2, ], 0.5,
      0.3
    )),
    tolerance = 1e-10
  )
})

## q < 0 (A112): exact T = 2 reference by conditioning on w_1, whose conditional
## law is N(m_2 + q/v (w_1 - m_1), r + q - q^2/v), v = r + q.
.orth2_exact <- function(m, r, q) {
  v <- r + q
  cv <- sqrt(v - q^2 / v)
  lf <- function(x) {
    dnorm(x, m[1], sqrt(v), log = TRUE) +
      pnorm(0, m[2] + q / v * (x - m[1]), cv, log.p = TRUE)
  }
  md <- optimize(lf, c(min(m[1], 0) - 40 * sqrt(v), 0), maximum = TRUE)$maximum
  l0 <- lf(md)
  l0 + log(integrate(function(x) exp(lf(x) - l0), -Inf, 0,
    rel.tol = 1e-13
  )$value)
}

test_that("q < 0 (rho < 0) is exact, up to the edge of positive-definiteness", {
  skip_on_cran()
  for (frac in c(0.05, 0.5, 0.9, 0.99)) {
    r <- 0.8
    q <- -frac * r / 2
    for (m in list(c(0, 0), c(-1, 0.4), c(0.8, 1.5), c(-3, -2))) {
      expect_equal(.equi_log_orthant(m, r, q), .orth2_exact(m, r, q),
        tolerance = 1e-9
      )
    }
  }
  ## T = 6 against Miwa at its finest grid. Row 3 is in the tail (log P =
  ## -34.8), where Miwa levels off 7e-5 low however fine its grid, so it is
  ## pinned against a tight GenzBretz instead (its own error estimate 2e-7).
  set.seed(2)
  M <- matrix(rnorm(18), 3)
  pm <- function(m, alg) {
    log(as.numeric(mvtnorm::pmvnorm(
      upper = rep(0, 6),
      mean = m, sigma = diag(0.5, 6) - 0.05, algorithm = alg
    )))
  }
  ref <- apply(M[1:2, ], 1, pm, alg = mvtnorm::Miwa(steps = 4096))
  expect_equal(.equi_log_orthant(M[1:2, ], 0.5, -0.05), ref, tolerance = 1e-9)
  set.seed(1)
  expect_equal(.equi_log_orthant(M[3, ], 0.5, -0.05),
    pm(M[3, ], mvtnorm::GenzBretz(maxpts = 5e7, abseps = 0, releps = 1e-9)),
    tolerance = 1e-6
  )
  ## outside positive-definiteness: NA, never a number
  expect_true(is.na(.equi_log_orthant(M[1, ], 0.5, -0.2)))
})

test_that(paste0(
  "q < 0 at long T is fast (A112: Miwa took ~64 s per ",
  "orthant at T = 10)"
), {
  set.seed(3)
  M <- matrix(rnorm(101 * 12, -0.3), 101)
  t0 <- proc.time()[[3]]
  v <- .equi_log_orthant(M, 1, -0.5 / 12)
  expect_true(all(is.finite(v)))
  expect_lt(proc.time()[[3]] - t0, 10)
  ## no row needed the pmvnorm fallback
  expect_false(anyNA(.equi_log_orthant_neg(-M, sqrt(0.5 / 12), 0.5)))
})

test_that(paste0(
  "u_hat and exp_u_hat are the exact truncated-normal ",
  "posterior moments"
), {
  r <- 0.3
  q <- 0.2
  mu <- c(-0.4, 0.3, 0.8, -1, 0.1, 0.5)
  ss <- sqrt(r)
  sc <- .pl_mvtn_scores(matrix(mu, 1), r, q)
  lw <- function(c) {
    dnorm(c, log = TRUE) +
      vapply(c, function(cc) {
        sum(pnorm(-(mu + sqrt(q) * cc) / ss,
          log.p = TRUE
        ))
      }, 1)
  }
  den <- integrate(function(c) exp(lw(c)), -Inf, Inf, rel.tol = 1e-13)$value
  ## given c the coordinates are independent N(mu_t + sqrt(q) c, r) on (-Inf, 0]
  mom <- function(f) {
    sapply(seq_along(mu), function(t) {
      integrate(
        function(c) {
          exp(lw(c)) * vapply(c, function(cc) f(mu[t] + sqrt(q) * cc), 1)
        },
        -Inf, Inf,
        rel.tol = 1e-12
      )$value / den
    })
  }
  Ew <- mom(function(m) {
    m - ss * exp(dnorm(m / ss, log = TRUE) - pnorm(-m / ss,
      log.p = TRUE
    ))
  })
  Ee <- mom(function(m) {
    exp(m + r / 2 + pnorm((-m - r) / ss,
      log.p = TRUE
    ) - pnorm(-m / ss, log.p = TRUE))
  })
  expect_equal(as.numeric(sc$u_hat), -Ew, tolerance = 1e-10)
  expect_equal(as.numeric(sc$exp_u_hat), Ee, tolerance = 1e-10)
  ## and they are different functionals: exp_u_hat is not exp(-u_hat)
  expect_true(all(sc$exp_u_hat > exp(-sc$u_hat)))
})

test_that("psfm('PL80_MVTN') stores the scores at its own parameters", {
  skip_on_cran()
  d <- as.data.frame(data_gen_p(
    t = 4, N = 40, rand = 7, sig_u = 1, sig_v = 0.3,
    sig_r = 0.2, sig_h = 0.4, cons = 0.5, beta1 = 0.5, beta2 = 0.5
  ))
  f <- suppressWarnings(psfm(y_pl_mvtn ~ x1 + x2,
    model_name = "PL80_MVTN",
    data = d, individual = "name"
  ))
  p <- f$out[, "par"]
  pr <- .pl_mvtn_parts(p[["sigu"]], p[["rho"]], p[["sigv"]], 4L)
  E <- matrix(
    d$y_pl_mvtn - p[["(Intercept)"]] - p[["x1"]] * d$x1 - p[["x2"]] *
      d$x2,
    ncol = 4, byrow = TRUE
  )
  sc <- .pl_mvtn_scores(E %*% pr$Q / p[["sigv"]]^2, pr$r_Q, pr$q_Q)
  expect_equal(f$u_hat, as.numeric(t(sc$u_hat)), tolerance = 1e-8)
  expect_equal(f$exp_u_hat, as.numeric(t(sc$exp_u_hat)), tolerance = 1e-8)
})
