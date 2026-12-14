## 1.3.0 review pass, group M: copsfm() start_val, npsfm()'s bandwidths and
## covariate types, lcsfm_homogeneity()'s print method.

rp_m_data <- function(seed, n = 200) {
  set.seed(seed)
  x <- rnorm(n)
  y <- 1 + 0.5 * x + rnorm(n, 0, 0.3) - abs(rnorm(n, 0, 0.6))
  data.frame(y = y, x = x)
}

test_that("copsfm() uses a numeric start_val, on the scale of out", {
  skip_on_cran()
  d <- rp_m_data(12)
  ## One bobyqa stage of three evaluations cannot leave its start, so the
  ## reported values are the start: before the fix the default start was used
  ## whatever start_val said.
  st <- c(0.9, 0.4, 0.5, 0.35)
  f1 <- suppressWarnings(copsfm(y ~ x, data = d, copula = "independent",
    optHessian = FALSE, maxit.bobyqa = 3, start_val = st))
  f0 <- suppressWarnings(copsfm(y ~ x, data = d, copula = "independent",
    optHessian = FALSE, maxit.bobyqa = 3))
  expect_false(isTRUE(all.equal(f0$out[, "par"], f1$out[, "par"])))
  ## A full fit from its own estimates returns to them.
  ff <- copsfm(y ~ x, data = d, copula = "independent")
  fs <- copsfm(y ~ x, data = d, copula = "independent",
    start_val = unname(ff$out[, "par"]))
  expect_equal(as.numeric(logLik(fs)), as.numeric(logLik(ff)), tolerance = 1e-6)
  expect_equal(fs$out[, "par"], ff$out[, "par"], tolerance = 1e-3)
  expect_error(copsfm(y ~ x, data = d, copula = "independent", start_val = 1:3),
    "must be 4 finite numbers")
  expect_error(copsfm(y ~ x, data = d, copula = "independent",
    start_val = c(1, 0.5, -0.1, 0.3)), "must be positive")
})

test_that("npsfm(method = \"SVKZ\") uses a supplied bw", {
  skip_on_cran()
  skip_if_not_installed("np")
  set.seed(11)
  n <- 120
  x <- runif(n, 1, 3)
  d <- data.frame(x = x, y = log(x) + 1 + rnorm(n, 0, 0.2) - abs(rnorm(n, 0, 0.4)))
  a <- npsfm(y ~ x, data = d, method = "SVKZ", bw = 0.3)
  b <- npsfm(y ~ x, data = d, method = "SVKZ", bw = 3)
  expect_equal(as.numeric(a$bws$r1$bw), 0.3)
  expect_equal(as.numeric(a$bws$r3$bw), 0.3)
  expect_equal(as.numeric(b$bws$r2$bw), 3)
  expect_false(isTRUE(all.equal(a$frontier, b$frontier)))
})

test_that("npsfm() refuses a factor covariate for PSZ and MY with a clear error", {
  skip_if_not_installed("np")
  set.seed(11)
  n <- 60
  d <- data.frame(x = runif(n, 1, 3), g = factor(sample(c("a", "b"), n, TRUE)))
  d$y <- log(d$x) + rnorm(n, 0, 0.2) - abs(rnorm(n, 0, 0.4))
  expect_error(npsfm(y ~ x + g, data = d, method = "PSZ"), "must be numeric")
  expect_error(npsfm(y ~ x + g, data = d, method = "MY"), "must be numeric")
})

test_that("print.sfa_mlrt() does not call a rounding-level negative statistic an optimizer failure", {
  skip_on_cran()
  set.seed(5)
  n <- 300
  x <- rnorm(n)
  d <- data.frame(x = x, y = 1 + 0.5 * x + rnorm(n, 0, 0.3) - abs(rnorm(n, 0, 0.6)))
  f <- suppressWarnings(lcsfm(y ~ x, "LCM_CN", data = d))
  h <- suppressWarnings(lcsfm_homogeneity(f, null = "chisq01"))
  h$statistic[] <- -5.4e-10
  expect_false(any(grepl("optimizer failure", capture.output(print(h)))))
  h$statistic[] <- -2
  expect_true(any(grepl("optimizer failure", capture.output(print(h)))))
})

test_that("zsfm() takes a start_val with vhet, in the order of out", {
  skip_on_cran()
  set.seed(2)
  n <- 500
  x <- rnorm(n)
  z <- rnorm(n)
  eff <- rbinom(n, 1, 0.4)
  d <- data.frame(y = 1 + 0.5 * x + rnorm(n, 0, 0.3) - abs(rnorm(n, 0, 0.8)) * (1 - eff),
    x = x, z = z)
  f <- suppressWarnings(zsfm(y ~ x, "ZISF", data = d, vhet = ~z))
  ## Spliced a second time, this stopped with a dimnames error.
  g <- suppressWarnings(zsfm(y ~ x, "ZISF", data = d, vhet = ~z,
    start_val = unname(f$out[, "par"])))
  expect_identical(colnames(g$out), colnames(f$out))
  expect_equal(as.numeric(logLik(g)), as.numeric(logLik(f)), tolerance = 1e-6)
  expect_error(zsfm(y ~ x, "ZISF", data = d, start_val = c(1, 2)),
    "must be 5 finite numbers")
})

test_that("ttsfm() and lcsfm() refuse a start_val of the wrong length with a message", {
  d <- rp_m_data(8, n = 100)
  expect_error(ttsfm(y ~ x, "TTNE", data = d, start_val = c(1, 2)),
    "must be 5 finite numbers")
  expect_error(lcsfm(y ~ x, "LCM", data = d, start_val = c(1, 2)),
    "must be 9 finite numbers")
  expect_error(lcsfm(y ~ x, "LCM_CN", data = d, start_val = c(1, 2)),
    "must be 6 finite numbers")
})
