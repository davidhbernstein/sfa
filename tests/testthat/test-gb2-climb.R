## Issue 305. sfm("NGB2") stopped short of its maximum: the quantile lost
## digits when the beta was piled up at 0, which made the likelihood jagged,
## and the search stalled on the ridge between the three shapes.

test_that("the GB2 likelihood is smooth where the beta is piled up at 0", {
  set.seed(305)
  e <- rnorm(60, 0, 0.18) - rexp(60, 3)
  ll <- function(d) {
    sum(sfa:::.log_d_gb2(e, 0.18, 1.3, 30 * exp(d), 3.1, 0.07))
  }
  h <- 1e-6 * (-10:10)
  v <- vapply(h, ll, numeric(1))
  ## What is left after the straight line; about 1e-6 before the fix.
  expect_lt(max(abs(stats::resid(stats::lm(v ~ h)))), 5e-8)
})

test_that("the GB2 quantile still inverts its CDF on both branches", {
  p <- c(0.001, 0.2, 0.499, 0.501, 0.67, 0.9, 0.999)
  for (s in list(c(30, 3.1, 0.07), c(0.05, 2, 1), c(4, 2, 1), c(1e6, 1, 2))) {
    q <- sfa:::.gb2_q(p, 1.3, s[1], s[2], s[3])
    expect_equal(sfa:::.gb2_p(q, 1.3, s[1], s[2], s[3]), p, tolerance = 1e-8)
  }
})

test_that("a node that rounds below 0 leaks no warning", {
  e <- 0.1 * (1 + (0:20) / 97)
  for (sv in 10^-(8:11)) {
    expect_silent(sfa:::.log_d_gb2(e, sv, 0.95, 30, 2, 1))
  }
})

test_that("the exact NGB2 gradient matches a numerical one", {
  skip_on_cran()
  skip_if_not_installed("numDeriv")
  set.seed(306)
  n <- 40
  X <- cbind(1, rnorm(n))
  y <- X %*% c(0.5, 0.8) + rnorm(n, 0, 0.4) - rexp(n, 2)
  w <- runif(n, 0.5, 1.5)
  for (p in list(c(0.4, 0.6, 8, 1.5, 1.2), c(0.3, 1, 1e5, 2, 1))) {
    for (s in c(1, -1)) {
      z <- c(log(p), 0.6, 0.7)
      f <- function(z) sfa:::.gb2_value_grad(z, X, y, s, w)$value
      expect_equal(sfa:::.gb2_value_grad(z, X, y, s, w)$grad,
        numDeriv::grad(f, z),
        tolerance = 1e-4
      )
    }
  }
})

test_that("nodes whose u underflows keep their mass", {
  ## Three of the 512 quantiles are 0 in double precision here.
  p <- c(sv = 0.18, su = 1.44, nu = 60, psi = 5.71, tau = 0.0665)
  e <- c(-1, -0.3, 0, 0.1, 0.4)
  ld <- sfa:::.log_d_gb2(e, p[[1]], p[[2]], p[[3]], p[[4]], p[[5]])
  ## The same integral in log(u), by a fine trapezoid.
  t <- seq(-600, 4, length.out = 2e5)
  lf <- sfa:::.gb2_ld(exp(t), p[[2]], p[[3]], p[[4]], p[[5]], log_u = t) + t
  want <- vapply(e, function(ee) {
    log(sum(exp(lf) * dnorm(ee + exp(t), 0, p[[1]])) * (t[2] - t[1]))
  }, numeric(1))
  expect_equal(ld, want, tolerance = 1e-5)
})

test_that("NGB2 fits reach the maximum in any units, with standard errors", {
  skip_on_cran()
  set.seed(1)
  n <- 80
  d <- data.frame(x = rnorm(n))
  d$y <- 0.5 + 0.8 * d$x + rnorm(n, 0, 0.35) - rexp(n)
  X <- cbind(1, d$x)
  fit <- function(d) {
    suppressWarnings(sfm(y ~ x,
      model_name = "NGB2", data = d, PSopt = FALSE,
      maxit.bobyqa = 150, maxit.optim = 20
    ))
  }
  f <- fit(d)
  ll <- as.numeric(logLik(f))
  s <- stats::sd(d$y)
  best <- vapply(list(c(30, 1, 1), c(4, 2, 1), c(30, 1, 0.4)), function(k) {
    z <- sfa:::.gb2_climb(c(0.5 * s, s, k, 1, 0.8), X, d$y, 1)
    -sfa:::.gb2_value_grad(c(log(z[1:5]), z[-(1:5)]), X, d$y, 1)$value
  }, numeric(1))
  expect_gt(ll, max(best) - 1e-3)
  ## Only nu and psi may lack a standard error, when at their limits.
  expect_true(all(is.finite(f$out[-(3:4), "st_err"])))
  g <- fit(transform(d, y = 100 * y))
  expect_equal(as.numeric(logLik(g)) + n * log(100), ll, tolerance = 1e-5)
})

test_that("the psi warning reports where psi ended, not a search limit", {
  skip_on_cran()
  set.seed(2)
  n <- 60
  d <- data.frame(x = rnorm(n))
  d$y <- 1 + 0.5 * d$x + rnorm(n, 0, 0.2) - runif(n, 0, 1.5)
  w <- capture_warnings(f <- sfm(y ~ x,
    model_name = "NGB2", data = d, PSopt = FALSE,
    start_val = c(0.2, 1.4, 30, 2000, 0.8, 1, 0.5),
    maxit.bobyqa = 100, maxit.optim = 10
  ))
  psi <- f$opt$par[4]
  expect_gt(psi, 99)
  expect_true(any(grepl(paste("psi ended at", signif(psi, 4)), w,
    fixed = TRUE
  )))
  expect_false(any(grepl("largest value searched", w)))
  expect_true(is.na(f$out["psi", "st_err"]))
})
