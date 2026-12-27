## THT nests NHN as its degrees of freedom go to infinity. On this sample it
## ended 0.11 below the NHN fit (#302); it now reruns from the nested fit,
## which it matches to 1e-6 at a = 1e7.
test_that("sfm(\"THT\") ends no lower than the NHN fit it nests", {
  skip_on_cran()
  set.seed(3204)
  n <- 150
  x1 <- rnorm(n)
  x2 <- runif(n)
  u <- abs(rnorm(n, 0, 0.3))
  d <- data.frame(y = 1 + 0.5 * x1 + 0.3 * x2 + rnorm(n, 0, 0.2) + u, x1, x2)
  th <- suppressWarnings(sfm(y ~ x1 + x2,
    model_name = "THT", data = d,
    inefdec = FALSE
  ))
  nh <- suppressWarnings(sfm(y ~ x1 + x2,
    model_name = "NHN", data = d,
    inefdec = FALSE
  ))
  expect_gt(as.numeric(logLik(th)), as.numeric(logLik(nh)) - 1e-4)
})
