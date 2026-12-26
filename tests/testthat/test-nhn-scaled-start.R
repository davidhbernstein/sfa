## NHN's flat start is in fixed units: with y in other units the fit could end
## at OLS or short of the maximum (#296). Rescaling y must only add n log(k).
test_that("NHN gives the same fit whatever the units of y", {
  skip_on_cran()
  set.seed(607)
  n <- 150
  x1 <- rnorm(n)
  x2 <- runif(n)
  v <- rnorm(n, 0, 0.3)
  u <- abs(rnorm(n, 0, 0.15))
  y <- 1 + 0.5 * x1 + 0.3 * x2 + v - u
  ll <- vapply(c(0.01, 1, 100), function(k) {
    d <- data.frame(y = k * y, x1 = x1, x2 = x2)
    f <- suppressWarnings(sfm(y ~ x1 + x2, model_name = "NHN", data = d))
    as.numeric(logLik(f)) + n * log(k)
  }, numeric(1))
  ## main: 1.55 short at k = 0.01 and k = 100
  expect_equal(ll[1], ll[2], tolerance = 1e-6)
  expect_equal(ll[3], ll[2], tolerance = 1e-6)
})
