## Review pass d (1.3.0): two fixes found by the second pass's regression
## review and methods review.

test_that("a TFE cost frontier starts from the production-oriented residuals", {
  skip_on_cran()
  d <- as.data.frame(data_gen_p(t = 6, N = 40, rand = 11, sig_u = 1, sig_v = 0.6,
    sig_r = 0.4, sig_h = 0.8, cons = 0.5, beta1 = 0.5, beta2 = 0.5))
  d$ny <- -d$y_tfe
  p <- suppressWarnings(psfm(y_tfe ~ x1 + x2, "TFE", data = d, individual = "name"))
  c <- suppressWarnings(psfm(ny ~ x1 + x2, "TFE", data = d, individual = "name",
    inefdec = FALSE))
  ## Before, the cost fit started with lambda near 0 and stayed there
  ## (logLik -272.2 against the production fit's -244.5).
  expect_equal(as.numeric(logLik(c)), as.numeric(logLik(p)), tolerance = 1e-3)
  expect_gt(c$out[1, 1], 1)
})

test_that("uhet_test() reads z on the rows the fit used when it dropped an NA row", {
  set.seed(5)
  n <- 300
  d <- data.frame(x = rnorm(n), z = rnorm(n))
  d$y <- 1 + 0.5 * d$x + rnorm(n, sd = 0.4) - abs(rnorm(n))
  d$x[7] <- NA
  f <- sfm(y ~ x, "NHN", data = d, keep_objective = TRUE)
  r <- uhet_test(f, ~z, data = d)
  ## The same test on the complete rows only.
  d2 <- d[-7, ]
  f2 <- sfm(y ~ x, "NHN", data = d2, keep_objective = TRUE)
  r2 <- uhet_test(f2, ~z, data = d2)
  expect_equal(r$statistic, r2$statistic, tolerance = 1e-8)
  ## A z vector the length of the data is subset the same way.
  r3 <- uhet_test(f, d$z, data = d)
  expect_equal(unname(r3$statistic), unname(r2$statistic), tolerance = 1e-8)
})
