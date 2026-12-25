## #282: GTRE_Z ended far below GTRE, a model it contains.
test_that("GTRE_Z reaches the nested GTRE fit on a small panel", {
  skip_on_cran()
  n_firms <- 15
  n_t <- 6
  set.seed(415)
  d <- data.frame(
    id = rep(seq_len(n_firms), each = n_t), tt = rep(seq_len(n_t), n_firms),
    x = rnorm(n_firms * n_t), z = rnorm(n_firms * n_t)
  )
  a <- rep(rnorm(n_firms, 0, 0.15) - abs(rnorm(n_firms, 0, 0.2)), each = n_t)
  v <- rnorm(n_firms * n_t, 0, 0.2)
  u <- abs(rnorm(n_firms * n_t, 0, 0.4))
  d$y <- a + 1 + 0.5 * d$x + v - u
  f <- suppressWarnings(suppressMessages(psfm(y ~ x | z | 1,
    data = d, model_name = "GTRE_Z",
    individual = "id", time = "tt"
  )))
  ## main: -52.9993; psfm("GTRE", estimator = "sml") reaches -40.9456.
  expect_gt(as.numeric(logLik(f)), -41.5)
})

test_that("GTRE_Z no longer ends with sigma_v on 0 on this panel", {
  skip_on_cran()
  set.seed(96)
  n <- 400
  d <- data.frame(x = rnorm(n), z = rnorm(n))
  d$id <- rep(1:80, each = 5)
  d$tt <- rep(1:5, 80)
  a <- rep(rnorm(80, 0, 0.15) - abs(rnorm(80, 0, 0.2)), each = 5)
  v <- rnorm(n, 0, 0.2)
  u <- abs(rnorm(n, 0, 0.4) * exp(0.3 * d$z))
  d$y <- a + 1 + 0.5 * d$x + v - u
  f <- suppressWarnings(suppressMessages(psfm(y ~ x | z | 1,
    data = d, model_name = "GTRE_Z",
    individual = "id", time = "tt"
  )))
  ## main: sigv 2.2e-16 and logLik -213.9042 (#280).
  expect_gt(unname(coef(f)["sigv"]), 0.05)
  expect_gt(as.numeric(logLik(f)), -172)
})
