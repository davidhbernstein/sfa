## TTNLS with determinants reported an intercept that moved with the starting
## values at the same objective, and fitted() dropped the determinant term.
tt_data <- function() {
  set.seed(5)
  n <- 600
  x1 <- rnorm(n)
  z1 <- rnorm(n)
  y <- 1 + 0.5 * x1 + rnorm(n, 0, 0.3) - rexp(n, 1) * 0.6 * exp(0.5 * z1) +
    rexp(n, 1) * 0.3
  data.frame(y, x1, z1)
}

test_that("TTNLS refuses determinants of sigma_u and of sigma_w", {
  d <- tt_data()
  expect_error(
    ttsfm(y ~ x1 | z1, model_name = "TTNLS", data = d),
    "takes no determinants"
  )
  expect_error(
    ttsfm(y ~ x1 | 1 | z1, model_name = "TTNLS", data = d),
    "takes no determinants"
  )
})

test_that("TTNLS without determinants still equals lm()", {
  d <- tt_data()
  f <- suppressWarnings(ttsfm(y ~ x1, model_name = "TTNLS", data = d))
  l <- stats::lm(y ~ x1, data = d)
  expect_equal(unname(coef(f)[1:2]), unname(coef(l)), tolerance = 1e-6)
  expect_equal(unname(residuals(f)), unname(residuals(l)), tolerance = 1e-6)
})

test_that("TTNE still takes the determinants that TTNLS refuses", {
  skip_on_cran()
  d <- tt_data()
  f <- suppressWarnings(ttsfm(y ~ x1 | z1, model_name = "TTNE", data = d))
  expect_true(all(is.finite(coef(f))))
})
