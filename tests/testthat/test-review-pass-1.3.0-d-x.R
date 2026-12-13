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

test_that("KSS kss_smooth = \"auto\" does not smooth below 40 periods", {
  skip_on_cran()
  set.seed(3)
  fit_T <- function(Tn, ...) {
    n <- 40
    g2 <- sin(2 * pi * seq_len(Tn) / Tn)
    alpha <- outer(stats::rnorm(n), rep(1, Tn)) + outer(stats::rnorm(n), g2)
    x <- 0.8 * alpha + matrix(stats::rnorm(n * Tn), n, Tn)
    y <- 1 + 0.5 * x + alpha + matrix(stats::rnorm(n * Tn), n, Tn)
    d <- data.frame(name = rep(seq_len(n), Tn), year = rep(seq_len(Tn), each = n),
      y = as.numeric(y), x1 = as.numeric(x))
    list(d = d, f = suppressWarnings(psfm(y ~ x1, "KSS", data = d,
      individual = "name", time = "year", ...)))
  }
  a <- fit_T(12)
  expect_true(a$f$kss$smooth_auto_off)
  expect_identical(a$f$kss$kappa, 0)
  z <- suppressWarnings(psfm(y ~ x1, "KSS", data = a$d, individual = "name",
    time = "year", kss_smooth = 0))
  expect_equal(a$f$out, z$out, tolerance = 1e-10)
  ## A number is still used as given on a short panel.
  s <- suppressWarnings(psfm(y ~ x1, "KSS", data = a$d, individual = "name",
    time = "year", kss_smooth = 5))
  expect_identical(s$kss$kappa, 5)
  expect_false(s$kss$smooth_auto_off)
  ## "gcv" smooths on a short panel; a bad value is refused.
  g <- suppressWarnings(psfm(y ~ x1, "KSS", data = a$d, individual = "name",
    time = "year", kss_smooth = "gcv"))
  expect_false(g$kss$smooth_auto_off)
  expect_true(is.finite(g$kss$kappa))
  for (bad in list("yes", -1, c(1, 2), NA_real_)) {
    expect_error(suppressWarnings(psfm(y ~ x1, "KSS", data = a$d,
      individual = "name", time = "year", kss_smooth = bad)), "kss_smooth must be")
  }
  ## From 40 periods "auto" chooses the penalty by GCV.
  b <- fit_T(40)
  expect_false(b$f$kss$smooth_auto_off)
  expect_true(is.finite(b$f$kss$kappa))
})
