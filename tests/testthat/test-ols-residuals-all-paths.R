## sfm()'s heteroskedastic, COLS and CMLE paths return early and used to skip
## storing the OLS residuals, so skewness_test() refused those fits and told
## the user to refit with a version that already had them.

.olsr_data <- function() {
  set.seed(5)
  n <- 300
  d <- data.frame(x1 = rnorm(n), x2 = runif(n), z1 = rnorm(n))
  d$y <- 1 + 0.5 * d$x1 - 0.3 * d$x2 + rnorm(n, sd = .3) -
    abs(rnorm(n, sd = .5 * exp(.3 * d$z1)))
  d
}

test_that("skewness_test() works on uhet, vhet, cols and cmle fits", {
  skip_on_cran()
  d <- .olsr_data()
  ref <- skewness_test(as.numeric(residuals(lm(y ~ x1 + x2,
    data = d
  ))))$statistic
  q <- function(e) suppressWarnings(e)
  fits <- list(
    q(sfm(y ~ x1 + x2, uhet = ~z1, data = d, verbose = FALSE)),
    q(sfm(y ~ x1 + x2, vhet = ~z1, data = d, verbose = FALSE)),
    q(sfm(y ~ x1 + x2, estimator = "cols", data = d, verbose = FALSE)),
    q(sfm(y ~ x1 + x2, estimator = "cmle", data = d, verbose = FALSE))
  )
  for (f in fits) {
    expect_equal(unname(skewness_test(f)$statistic), unname(ref),
      tolerance = 1e-10
    )
  }
})

test_that("a cost frontier's uhet fit stores production-oriented residuals", {
  skip_on_cran()
  d <- .olsr_data()
  f <- suppressWarnings(sfm(I(-y) ~ x1 + x2,
    uhet = ~z1, inefdec = FALSE,
    data = d, verbose = FALSE
  ))
  expect_equal(f$ols_residuals,
    as.numeric(residuals(lm(y ~ x1 + x2, data = d))),
    tolerance = 1e-10
  )
})

test_that("inefficiency_test() refuses estimators other than mle", {
  skip_on_cran()
  d <- .olsr_data()
  for (est in c("cols", "cmle")) {
    f <- suppressWarnings(sfm(y ~ x1 + x2,
      estimator = est, data = d,
      verbose = FALSE
    ))
    expect_error(inefficiency_test(f), "stated for maximum likelihood")
  }
})

test_that("skewness_test() on a fit without OLS residuals names the fix", {
  skip_on_cran()
  d <- .olsr_data()
  f <- suppressWarnings(zsfm(y ~ x1 + x2, data = d, verbose = FALSE))
  expect_error(skewness_test(f), "other entry points do not")
})

test_that(paste0(
  "latent class and _Z fits get a clear refusal from the ",
  "residual tests"
), {
  skip_on_cran()
  d <- .olsr_data()
  f <- suppressWarnings(lcsfm(y ~ x1 + x2,
    data = d, n_class = 2,
    verbose = FALSE
  ))
  expect_error(gof_test(f, B = 19), "one frontier per class")
  expect_error(cw_test(f), "one frontier per class")
  fz <- suppressWarnings(sfm(y ~ x1 + x2 | z1,
    model_name = "NHN_Z", data = d,
    verbose = FALSE
  ))
  expect_error(uhet_test(fz, ~z1, data = d), "already models sigma_u")
})

test_that(paste0(
  "residual-based tests say why a fit has no OLS residuals, ",
  "and inefficiency_test() refuses determinants"
), {
  skip_on_cran()
  set.seed(1)
  d <- data.frame(x = runif(200), z = rnorm(200))
  d$y <- 1 + d$x + rnorm(200, 0, 0.3) - abs(rnorm(200, 0, 0.5))
  fc <- suppressWarnings(sfm(y ~ x,
    model_name = "NHN", data = d,
    estimator = "cols"
  ))
  ## Every sfm() path now stores the OLS residuals, so the residual tests run
  ## on these fits; inefficiency_test() still refuses them.
  expect_s3_class(skewness_test(fc), "htest")
  expect_error(inefficiency_test(fc), "estimator = \"cols\"")
  fh <- suppressWarnings(sfm(y ~ x, model_name = "NHN", data = d, vhet = ~z))
  expect_equal(fh$ols_residuals, fc$ols_residuals)
  expect_error(inefficiency_test(fh), "model under H0 is not OLS")
})
