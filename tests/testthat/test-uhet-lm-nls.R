## uhet_lm_test() and uhet_nls_test(): the score and distribution-free tests
## of Kim and Schmidt (2008).

.ks_lm_data <- function(n, seed, rho = 0.5, delta = 0, dgp = c("NE", "NHN")) {
  dgp <- match.arg(dgp)
  set.seed(seed)
  x1 <- rnorm(n)
  x2 <- rnorm(n)
  z <- rho * x1 + sqrt(1 - rho^2) * rnorm(n)
  us <- if (dgp == "NHN") abs(rnorm(n)) else rexp(n)
  y <- 0.5 + 0.5 * x1 + 0.5 * x2 + rnorm(n, 0, 0.5) - exp(z * delta) * us
  data.frame(y, x1, x2, z)
}

test_that("the score test matches the likelihood-ratio test of the _Z model", {
  skip_on_cran()
  for (mn in c("NE", "NHN")) {
    d <- .ks_lm_data(800, 5, delta = 0.25, dgp = mn)
    f <- sfm(y ~ x1 + x2, model_name = mn, data = d)
    fz <- sfm(y ~ x1 + x2 | z, model_name = paste0(mn, "_Z"), data = d)
    lr <- 2 * (as.numeric(logLik(fz)) - as.numeric(logLik(f)))
    t <- uhet_lm_test(f, ~z, data = d)
    expect_identical(t$test, c("LM (Hessian)", "LM (outer product)"))
    expect_equal(t$df, c(1L, 1L))
    ## Score and LR tests agree to first order under local alternatives.
    expect_equal(t$statistic[1], lr, tolerance = 0.25, info = mn)
    expect_lt(t$p.value[1], 0.01)
    expect_named(attr(t, "score"), "z")
  }
})

test_that("the score is the gradient of the _Z likelihood at the null", {
  skip_on_cran()
  d <- .ks_lm_data(500, 8, delta = 0)
  f <- sfm(y ~ x1 + x2, model_name = "NE", data = d)
  t <- uhet_lm_test(f, ~z, data = d)
  ## Rebuild the NE_Z log-likelihood at delta = 0 and difference it in delta.
  b <- coef(f)[c("(Intercept)", "x1", "x2")]
  eps <- d$y - drop(cbind(1, d$x1, d$x2) %*% b)
  sv <- coef(f)[["sigv"]]
  su0 <- coef(f)[["sigu"]]
  zc <- d$z - mean(d$z)
  ll <- function(dl) {
    su <- su0 * exp(dl * zc)
    sum(-log(su) + sv^2 / (2 * su^2) + eps / su +
      pnorm(-eps / sv - sv / su, log.p = TRUE))
  }
  h <- 1e-5
  expect_equal(unname(attr(t, "score")), (ll(h) - ll(-h)) / (2 * h),
    tolerance = 1e-5
  )
})

test_that("the distribution-free test is the robust Wald test of z", {
  skip_on_cran()
  d <- .ks_lm_data(600, 2, delta = 0.3)
  f <- sfm(y ~ x1 + x2, model_name = "NE", data = d)
  t <- uhet_nls_test(f, ~z, data = d)
  o <- lm(y ~ x1 + x2 + z, data = d)
  X <- model.matrix(o)
  e <- resid(o)
  n <- nrow(X)
  B <- solve(crossprod(X))
  V <- B %*% crossprod(X * e) %*% B * n / (n - ncol(X))
  expect_equal(unname(attr(t, "coefficients")), unname(coef(o)["z"]),
    tolerance = 1e-10
  )
  expect_equal(unname(attr(t, "se")), sqrt(V[4, 4]), tolerance = 1e-10)
  expect_equal(t$statistic, unname(coef(o)["z"]^2 / V[4, 4]),
    tolerance = 1e-10
  )
  ## two columns give 2 df, and a matrix works as well as a formula
  t2 <- uhet_nls_test(f, cbind(z = d$z, w = d$x1^2), data = d)
  expect_equal(t2$df, 2L)
})

test_that("unsupported fits are refused", {
  skip_on_cran()
  d <- .ks_lm_data(400, 3)
  ft <- sfm(y ~ x1 + x2, model_name = "NTN", data = d)
  expect_error(
    uhet_lm_test(ft, ~z, data = d), "implemented for the homoskedastic"
  )
  fz <- sfm(y ~ x1 + x2 | z, model_name = "NE_Z", data = d)
  expect_error(uhet_lm_test(fz, ~z, data = d), "test the coefficients")
  f <- sfm(y ~ x1 + x2, model_name = "NE", data = d)
  expect_error(uhet_lm_test(f, ~1, data = d), "non-constant")
  expect_error(uhet_nls_test(f, ~x1, data = d), "collinear")
  expect_error(uhet_lm_test(f, d$z[-1], data = d), "rows")
  zna <- d$z
  zna[5] <- NA
  expect_error(uhet_lm_test(f, cbind(zna), data = d), "no missing values")
  expect_error(uhet_nls_test(f, cbind(zna), data = d), "no missing values")
  bad <- f
  bad$out["sigu", "par"] <- 2 * bad$out["sigu", "par"]
  expect_error(uhet_lm_test(bad, ~z, data = d), "not at the maximum")
})
