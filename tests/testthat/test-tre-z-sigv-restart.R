## #280: TRE_Z could stop in a local maximum with sigma_v near 0.
tre_z_cost_data <- function() {
  set.seed(92)
  n <- 400
  d <- data.frame(x = rnorm(n), z = rnorm(n))
  v <- rnorm(n, 0, 0.2)
  u <- abs(rnorm(n, 0, 0.4) * exp(0.3 * d$z))
  d$y <- 1 + 0.5 * d$x + v - u
  d$id <- rep(1:80, each = 5)
  d$tt <- rep(1:5, 80)
  d
}

fit_tre_z <- function(d, inefdec) {
  suppressWarnings(suppressMessages(psfm(y ~ x | z,
    data = d, model_name = "TRE_Z",
    individual = "id", time = "tt", inefdec = inefdec
  )))
}

test_that("a TRE_Z cost fit reaches the mirrored production maximum", {
  skip_on_cran()
  d <- tre_z_cost_data()
  dc <- d
  dc$y <- -d$y
  p <- fit_tre_z(d, TRUE)
  k <- fit_tre_z(dc, FALSE)
  expect_equal(as.numeric(logLik(k)), as.numeric(logLik(p)), tolerance = 1e-6)
  expect_equal(unname(coef(k)["sigv"]), unname(coef(p)["sigv"]),
    tolerance = 1e-4
  )
  expect_gt(unname(coef(k)["sigv"]), 0.1)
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
  ## main: sigv 2.2e-16 and logLik -213.9042.
  expect_gt(unname(coef(f)["sigv"]), 0.05)
  expect_gt(as.numeric(logLik(f)), -172)
})
