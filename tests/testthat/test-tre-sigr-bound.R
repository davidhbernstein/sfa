## TRE without vhet gave sigr a standard error on its lower bound, with no
## warning, unlike every other random-effects branch (#272).
test_that("TRE flags sigr on its bound and gives it no standard error", {
  skip_on_cran()
  set.seed(65)
  N <- 100
  Tt <- 5
  x <- rnorm(N * Tt)
  d <- data.frame(
    id = rep(1:N, each = Tt), tt = rep(1:Tt, N), x = x,
    y = 1 + 0.5 * x + rnorm(N * Tt, 0, 0.25) - abs(rnorm(N * Tt, 0, 0.4))
  )
  expect_warning(
    f <- psfm(y ~ x,
      data = d, model_name = "TRE", individual = "id",
      time = "tt"
    ),
    "sigr lies on its lower bound"
  )
  expect_identical(f$se_at_bound, "sigr")
  expect_true(is.na(f$out["sigr", "st_err"]))
  expect_true(all(is.finite(f$out[c("lambda", "sigma", "x"), "st_err"])))
  ## The estimate is the pooled half-normal fit's.
  p <- suppressWarnings(sfm(y ~ x, data = d, model_name = "NHN"))
  expect_equal(as.numeric(logLik(f)), as.numeric(logLik(p)), tolerance = 1e-6)
})

test_that("GTRE_Z flags sigr on its bound too", {
  skip_on_cran()
  set.seed(66)
  N <- 100
  Tt <- 5
  x <- rnorm(N * Tt)
  z <- rnorm(N * Tt)
  d <- data.frame(
    id = rep(1:N, each = Tt), tt = rep(1:Tt, N), x = x, z = z,
    y = 1 + 0.5 * x + rnorm(N * Tt, 0, 0.25) - abs(rnorm(N * Tt, 0, 0.4))
  )
  expect_warning(
    f <- psfm(y ~ x | z | z,
      data = d, model_name = "GTRE_Z",
      individual = "id", time = "tt"
    ),
    "sigr lies on its lower bound"
  )
  expect_identical(f$se_at_bound, "sigr")
  expect_true(is.na(f$out["sigr", "st_err"]))
})
