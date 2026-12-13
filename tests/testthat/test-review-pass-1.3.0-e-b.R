## Review pass e, group B: the cross-sectional core and the shared methods.

test_that("sfm() refuses a start_val of the wrong length with a message", {
  skip_on_cran()
  set.seed(1)
  d <- data.frame(x1 = rnorm(150))
  d$y <- 1 + 0.5 * d$x1 + rnorm(150, 0, 0.3) - abs(rnorm(150, 0, 0.5))
  expect_error(
    sfm(y ~ x1, data = d, model_name = "NE", start_val = c(0.3, 0.5, 1)),
    "`start_val` has length 3, but this fit has 4 parameters: sigv, sigu"
  )
  expect_error(
    sfm(y ~ x1, data = d, model_name = "NHN", start_val = c(1, 0.5, 1, 0.5, 9)),
    "`start_val` has length 5, but this fit has 4 parameters"
  )
  ## The right length still fits.
  f <- sfm(y ~ x1, data = d, model_name = "NE", start_val = c(0.3, 0.5, 1, 0.5))
  expect_length(coef(f), 4L)
})

test_that("predict(newdata) on a `y ~ .` fit takes its terms from the estimation data", {
  skip_on_cran()
  set.seed(1)
  n <- 300
  d <- data.frame(x1 = rnorm(n), f = factor(sample(c("a", "b", "c"), n, TRUE)))
  d$y <- 1 + 0.5 * d$x1 + 0.8 * (d$f == "b") + rnorm(n, 0, 0.3) -
    abs(rnorm(n, 0, 0.5))
  f_dot <- sfm(y ~ ., data = d, model_name = "NHN")
  cf <- coef(f_dot)
  ## An extra column, and a factor carrying only some of the levels: the
  ## prediction used to drop the "fb" effect from the first row.
  nd <- data.frame(x1 = c(0, 0), f = factor(c("b", "c")), id = 1:2)
  want <- cf[["(Intercept)"]] + c(cf[["fb"]], cf[["fc"]])
  expect_equal(predict(f_dot, newdata = nd), want, tolerance = 1e-10)
  expect_equal(predict(f_dot, newdata = nd[, 1:2]), want, tolerance = 1e-10)
})

test_that("residuals() on a `y ~ .` fit drops the rows the fit dropped", {
  skip_on_cran()
  set.seed(2)
  n <- 200
  d <- data.frame(x1 = rnorm(n), x2 = rnorm(n))
  d$y <- 1 + 0.5 * d$x1 + rnorm(n, 0, 0.3) - abs(rnorm(n, 0, 0.5))
  d$x1[c(4, 9)] <- NA
  f_dot <- sfm(y ~ ., data = d, model_name = "NE")
  f_exp <- sfm(y ~ x1 + x2, data = d, model_name = "NE")
  expect_equal(nobs(f_dot), n - 2L)
  r <- expect_no_warning(residuals(f_dot))
  expect_length(r, n - 2L)
  expect_equal(r, residuals(f_exp), tolerance = 1e-6)
  expect_length(predict(f_dot, type = "response"), n - 2L)
})
