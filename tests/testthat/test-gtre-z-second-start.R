## From the decomposition's scales alone, GTRE_Z stopped at -109.99 on this
## panel; a second run, from both scales at the total spread, reaches -108.12
## (#309).
test_that("psfm(\"GTRE_Z\") also finds the maximum its first start misses", {
  skip_on_cran()
  set.seed(30047)
  id <- rep(1:50, each = 10)
  x <- rnorm(500)
  z <- rnorm(500)
  w <- rep(rnorm(50), each = 10)
  r <- rep(rnorm(50, 0, 0.3), each = 10)
  h <- rep(abs(rnorm(50)), each = 10) * sqrt(exp(log(0.16) + 0.5 * w))
  u <- abs(rnorm(500)) * sqrt(exp(log(0.09) + 0.5 * z))
  d <- data.frame(id,
    tt = rep(1:10, 50), x, z, w,
    y = 1 + 0.5 * x + r - h + rnorm(500, 0, 0.2) - u
  )
  f <- psfm(y ~ x | z | w,
    model_name = "GTRE_Z", data = d, individual = "id", time = "tt"
  )
  expect_gt(as.numeric(logLik(f)), -108.5)
})
