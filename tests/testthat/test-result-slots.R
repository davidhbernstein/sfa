test_that("zsfm()'s post.prob and jlms are plain vectors", {
  skip_on_cran()
  set.seed(1)
  n <- 200
  z <- rnorm(n)
  x1 <- rnorm(n)
  y <- 1 + 0.5 * x1 + rnorm(n, 0, 0.2) - abs(rnorm(n)) * 0.6 * rbinom(n, 1, 0.6)
  d <- data.frame(y, x1, z)
  fits <- list(
    zsfm(y ~ x1, model_name = "ZISF", data = d),
    zsfm(y ~ x1 | z, model_name = "ZISF_Z", data = d)
  )
  for (f in fits) {
    expect_null(dim(f$post.prob))
    expect_null(dim(f$jlms))
    expect_length(f$post.prob, n)
    expect_named(data.frame(p = f$post.prob, u = f$jlms), c("p", "u"))
    expect_equal(f$u_hat, (1 - f$post.prob) * f$jlms)
  }
})

test_that("BC92 exposes eta, which is the row called time", {
  skip_on_cran()
  d <- data_gen_p(
    t = 5, N = 40, rand = 1, sig_u = 0.5, sig_v = 0.3,
    sig_r = 0.2, sig_h = 0.4, cons = 0.5, beta1 = 0.5, beta2 = 0.5
  )
  b <- psfm(y_bc92 ~ x1 + x2,
    model_name = "BC92", data = d,
    individual = "name"
  )
  expect_identical(b$eta, b$out["time", ])
  expect_identical(b$eta[["par"]], coef(b)[["time"]])
  expect_output(print(b), "decay parameter eta")
  expect_output(summary(b), "decay parameter eta")
  p <- psfm(y_bc92 ~ x1 + x2,
    model_name = "PL80", data = d,
    individual = "name"
  )
  expect_null(p$eta)
  expect_false(any(grepl("decay parameter", capture.output(print(p)))))
})
