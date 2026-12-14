## Review pass e, group C: the extended estimators (zsfm, lcsfm, selsfm,
## ivsfm, endogeneity_test, copsfm).

test_that("ivsfm(): an exogenous uhet variable is an instrument in the reduced form", {
  skip_on_cran()
  ## APS (2017): the reduced form of the endogenous block is on ALL exogenous
  ## variables of the system. An exogenous environmental variable was left out
  ## of it, so xi absorbed its effect on x2 and delta, sigma_u and rho were
  ## biased (delta 0.71 against a true 0.5 at n = 5000).
  set.seed(8)
  n <- 1500
  x1 <- rnorm(n); w <- rnorm(n); q1 <- rnorm(n)
  xi <- rnorm(n)
  v <- 0.3 * (0.6 * xi + 0.8 * rnorm(n))
  x2 <- 0.5 * w + 1.0 * q1 + 0.3 * x1 + xi
  u <- abs(rnorm(n)) * 0.5 * exp(0.5 * q1)
  d <- data.frame(y = 1 + 0.5 * x1 + 0.7 * x2 + v - u, x1, x2, w, q1)

  f <- ivsfm(y ~ x1 + x2, ~x2, ~w, data = d, uhet = ~q1, model_name = "IVCF")
  ## Listing q1 among the instruments as well changes nothing: it is already
  ## there.
  g <- ivsfm(y ~ x1 + x2, ~x2, ~ w + q1, data = d, uhet = ~q1,
    model_name = "IVCF")
  expect_equal(coef(f), coef(g), tolerance = 1e-6)
  expect_equal(nrow(f$Pi), 4L) # intercept, x1, q1, w
  expect_equal(unname(coef(f)["delta_q1"]), 0.5, tolerance = 0.15)

  ## A uhet term built from an endogenous variable must itself be declared
  ## endogenous, as a frontier term must.
  set.seed(9)
  d$q2 <- 0.5 * d$w + rnorm(n)
  expect_error(
    ivsfm(y ~ x1, ~q2, ~w, data = d, uhet = ~ q2 + I(q2^2), model_name = "IVCF"),
    "I\\(q2\\^2\\).*endogenous"
  )
})

test_that("ivsfm() and selsfm(greene) refuse a numeric start_val they would ignore", {
  d <- data.frame(y = rnorm(20), x1 = rnorm(20), x2 = rnorm(20), w = rnorm(20),
    s = rep(0:1, 10), z = rnorm(20))
  expect_error(ivsfm(y ~ x1 + x2, ~x2, ~w, data = d, start_val = c(1, 2)),
    "cannot be supplied")
  expect_error(selsfm(s ~ z, y ~ x1, data = d, start_val = c(1, 2)),
    "cannot be supplied")
})

test_that("selsfm(kts) checks the length of start_val", {
  set.seed(1)
  d <- data.frame(y = rnorm(60), x1 = rnorm(60), s = rep(0:1, 30), z = rnorm(60))
  ## 4 frontier coefficients, 4 log scales, 2 choice coefficients, delta.
  expect_error(selsfm(s ~ z, y ~ x1, data = d, model_name = "kts",
    start_val = c(1, 2, 3)), "must be 11 finite numbers")
})

test_that("lcsfm(LCM_CN): fitted(), residuals() and predict() use its one frontier", {
  skip_on_cran()
  ## LCM_CN's classes share one frontier, but the methods refused it with
  ## "a latent class fit has one frontier per class".
  set.seed(4)
  n <- 400
  x1 <- rnorm(n); cl <- rbinom(n, 1, 0.8)
  g <- factor(sample(c("a", "b"), n, TRUE))
  y <- 1 + 0.5 * x1 + 0.2 * (g == "b") + rnorm(n, 0, ifelse(cl == 1, 0.15, 0.6)) -
    abs(rnorm(n, 0, 0.5))
  d <- data.frame(y, x1, g)
  d$x1[4] <- NA
  f <- lcsfm(y ~ x1 + g, model_name = "LCM_CN", data = d)
  dd <- d[-4, ]
  xb <- as.numeric(cbind(1, dd$x1, dd$g == "b") %*%
    coef(f)[c("(Intercept)", "x1", "gb")])
  expect_equal(predict(f), xb)
  expect_equal(as.numeric(fitted(f)), xb)
  expect_equal(as.numeric(residuals(f)), dd$y - xb)
  expect_equal(predict(f, type = "response"), xb - f$jlms)
  expect_equal(predict(f, newdata = dd[1:3, ]), xb[1:3])
  ## The per-class frontiers of "LCM" are still refused.
  f2 <- lcsfm(y ~ x1, model_name = "LCM", data = dd, optHessian = FALSE)
  expect_error(fitted(f2), "one frontier per class")
})
