## Review pass 1.3.0-e, group E: post-estimation and inference.

test_that("scaling: a factor's dummies are switched as a group in marginal_effects()", {
  skip_on_cran()
  set.seed(19)
  n <- 600
  x <- runif(n); z1 <- rnorm(n)
  f <- factor(sample(c("a", "b", "c"), n, TRUE))
  h <- exp(0.3 * z1 + 0.2 * (f == "b") - 0.3 * (f == "c"))
  us <- abs(rnorm(n, 0.2, 0.5))
  d <- data.frame(x = x, z1 = z1, f = f, y = 1 + 0.5 * x + rnorm(n, 0, 0.2) - h * us)
  fit <- suppressWarnings(sfm(y ~ x, model_name = "NTN", data = d, scaling = ~ z1 + f))
  me <- marginal_effects(fit)
  expect_identical(unname(attr(me, "effect_type")["DeltaE_u.fb"]), "factor level")
  cf <- coef(fit)
  Eu <- function(zz, fb, fc) {
    hh <- exp(cf[["scale.z1"]] * zz + cf[["scale.fb"]] * fb + cf[["scale.fc"]] * fc)
    s <- exp(cf[["Zu.(Intercept)"]]) * hh
    m <- cf[["Zmu.(Intercept)"]] * hh
    a <- m / s
    m + s * exp(dnorm(a, log = TRUE) - pnorm(a, log.p = TRUE))
  }
  ## Level b against the reference with fc held at 0, also for rows in level c.
  expect_equal(me[["DeltaE_u.fb"]], Eu(z1, 1, 0) - Eu(z1, 0, 0), tolerance = 1e-8)
  expect_equal(me[["DeltaE_u.fc"]], Eu(z1, 0, 1) - Eu(z1, 0, 0), tolerance = 1e-8)
})

test_that("residual-based tests say why a fit has no OLS residuals, and inefficiency_test() refuses determinants", {
  skip_on_cran()
  set.seed(1)
  d <- data.frame(x = runif(200), z = rnorm(200))
  d$y <- 1 + d$x + rnorm(200, 0, 0.3) - abs(rnorm(200, 0, 0.5))
  fc <- suppressWarnings(sfm(y ~ x, model_name = "NHN", data = d, estimator = "cols"))
  ## Every sfm() path now stores the OLS residuals, so the residual tests run
  ## on these fits; inefficiency_test() still refuses them.
  expect_s3_class(skewness_test(fc), "htest")
  expect_error(inefficiency_test(fc), "estimator = \"cols\"")
  fh <- suppressWarnings(sfm(y ~ x, model_name = "NHN", data = d, vhet = ~ z))
  expect_equal(fh$ols_residuals, fc$ols_residuals)
  expect_error(inefficiency_test(fh), "model under H0 is not OLS")
})
