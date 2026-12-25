## TRE_Z with small noise ended far below the NHN_Z fit it nests (sigr = 0),
## with no warning (#284). A fit of either orientation must reach it.
test_that("TRE_Z reaches the NHN_Z fit it nests", {
  skip_on_cran()
  set.seed(302)
  n <- 300
  x <- rnorm(n)
  z <- rnorm(n)
  v <- rnorm(n, 0, 0.01)
  u <- abs(rnorm(n, 0, 0.4) * exp(0.3 * z))
  d <- data.frame(
    x = x, z = z, y = 1 + 0.5 * x + v - u,
    id = rep(1:60, each = 5), tt = rep(1:5, 60)
  )
  dc <- d
  dc$y <- -d$y
  cs <- sfm(y ~ x | z, data = d, model_name = "NHN_Z")
  p <- suppressWarnings(psfm(y ~ x | z,
    data = d, model_name = "TRE_Z",
    individual = "id", time = "tt"
  ))
  k <- suppressWarnings(psfm(y ~ x | z,
    data = dc, model_name = "TRE_Z",
    individual = "id", time = "tt", inefdec = FALSE
  ))
  expect_gt(as.numeric(logLik(p)), as.numeric(logLik(cs)) - 0.01)
  expect_gt(as.numeric(logLik(k)), as.numeric(logLik(cs)) - 0.01)
})
