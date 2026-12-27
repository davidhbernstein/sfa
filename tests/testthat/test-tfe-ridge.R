## TFE stopped partway up the ridge toward lambda's cap, where the likelihood
## still rises, and reported that point with no warning (#288).
test_that("TFE does not stop where the likelihood still rises in lambda", {
  skip_on_cran()
  set.seed(915)
  N <- 50
  Tt <- 5
  id <- rep(1:N, each = Tt)
  n <- N * Tt
  d <- data.frame(id = id, tt = rep(1:Tt, N), x = rnorm(n))
  d$y <- rep(rnorm(N), each = Tt) + 0.5 * d$x + rnorm(n, 0, 0.2) -
    abs(rnorm(n, 0, 0.4))
  expect_warning(
    f <- psfm(y ~ x,
      data = d, model_name = "TFE", individual = "id",
      time = "tt"
    ),
    "upper bound"
  )
  expect_equal(unname(coef(f)[1]), 100, tolerance = 1e-6)
})
