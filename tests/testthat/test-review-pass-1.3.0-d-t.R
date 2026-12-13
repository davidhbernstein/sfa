## Review pass 1.3.0-d, group T: hypothesis tests, inference and
## post-estimation tools.

.rpdt_cs <- function(n = 300, seed = 1) {
  set.seed(seed)
  x1 <- stats::rnorm(n)
  z <- stats::rnorm(n)
  u <- abs(stats::rnorm(n))
  y <- 1 + 0.5 * x1 + stats::rnorm(n, 0, 0.5) - u
  data.frame(y = y, x1 = x1, z = z)
}

test_that("gof_test() bootstraps a COLS half-normal fit instead of crashing", {
  skip_on_cran()
  d <- .rpdt_cs()
  f <- sfm(y ~ x1, model_name = "NHN", data = d, estimator = "cols")
  r <- gof_test(f, B = 9, seed = 1)
  expect_true(all(is.finite(r$p.value)))
  expect_true(all(r$B > 0))
})

test_that("gof_test() refits with the fit's own estimator, robust divergence and weights", {
  skip_on_cran()
  d <- .rpdt_cs()
  w <- seq(0.5, 1.5, length.out = nrow(d))
  fw <- sfm(y ~ x1, model_name = "NHN", data = d, weights = w)
  a <- sfa:::.gof_refit_args(fw, environment())
  expect_equal(a$weights, w)
  fr <- sfm(y ~ x1, model_name = "NHN", data = d, robust = "mdpd")
  expect_identical(sfa:::.gof_refit_args(fr, environment())$robust, "mdpd")
  fc <- sfm(y ~ x1, model_name = "NHN", data = d, estimator = "cols")
  expect_identical(sfa:::.gof_refit_args(fc, environment())$estimator, "cols")
  ## A weights vector the caller cannot see is an error, not a silent
  ## unweighted bootstrap.
  mk <- function() {
    ww <- w
    sfm(y ~ x1, model_name = "NHN", data = d, weights = ww)
  }
  fh <- mk()
  expect_error(gof_test(fh, B = 9), "`weights`")
})

test_that("gof_test() refuses a fit with variance determinants clearly", {
  skip_on_cran()
  d <- .rpdt_cs()
  fu <- suppressWarnings(sfm(y ~ x1, model_name = "NHN", data = d, uhet = ~z))
  expect_error(gof_test(fu, test = "chisq", null = "asymptotic"),
    "homoskedastic fits only")
})

test_that("uhet_test() refuses weighted, robust and moment-estimator fits", {
  skip_on_cran()
  d <- .rpdt_cs(500, 5)
  ## Constant weights without rescaling leave every estimate unchanged, and
  ## used to change the corrected statistic.
  fw <- sfm(y ~ x1, model_name = "NHN", data = d, keep_objective = TRUE,
    weights = rep(2, nrow(d)), wscale = FALSE)
  expect_error(uhet_test(fw, ~z), "weights")
  fr <- sfm(y ~ x1, model_name = "NHN", data = d, keep_objective = TRUE,
    robust = "mdpd")
  expect_error(uhet_test(fr, ~z), "robust divergence")
  fc <- sfm(y ~ x1, model_name = "NHN", data = d, estimator = "cols")
  expect_error(uhet_test(fc, ~z), "estimator = \"cols\"")
  ## The unweighted ML fit still works.
  f <- sfm(y ~ x1, model_name = "NHN", data = d, keep_objective = TRUE)
  expect_true(all(is.finite(uhet_test(f, ~z)$statistic)))
})

test_that("cw_test() refuses a fit with variance determinants", {
  skip_on_cran()
  set.seed(6)
  n <- 1000
  x1 <- stats::rnorm(n)
  z <- stats::rnorm(n)
  y <- 1 + 0.5 * x1 + stats::rnorm(n, 0, 0.5) - abs(stats::rnorm(n, 0, exp(0.8 * z)))
  d <- data.frame(y, x1, z)
  f <- suppressWarnings(sfm(y ~ x1, model_name = "NHN", data = d, uhet = ~z))
  expect_error(cw_test(f), "homoskedastic fits only")
})

test_that("KSS standard errors use the regressors projected off basis and loadings", {
  set.seed(21)
  n <- 60
  Tn <- 10
  g2 <- sin(2 * pi * seq_len(Tn) / Tn)
  th1 <- stats::rnorm(n)
  th2 <- stats::rnorm(n)
  alpha <- outer(th1, rep(1, Tn)) + outer(th2, g2)
  x <- 0.8 * alpha + matrix(stats::rnorm(n * Tn), n, Tn)
  y <- 1 + 0.5 * x + alpha + matrix(stats::rnorm(n * Tn), n, Tn)
  id <- rep(seq_len(n), Tn)
  tv <- rep(seq_len(Tn), each = n)
  fk <- sfa:::.fit_kss(as.numeric(y), cbind(x1 = as.numeric(x)), id, tv,
    kss_L = 2L, kss_smooth = 0, kss_L_max = 7L)
  xc <- x - matrix(colMeans(x), n, Tn, byrow = TRUE)
  Z <- xc - xc %*% fk$basis %*% t(fk$basis)
  Z <- Z - qr.fitted(qr(fk$loadings), Z)
  expect_equal(unname(fk$se), sqrt(fk$sigma2 / sum(Z^2)), tolerance = 1e-8)
  ## Larger than the unprojected value it replaced, here by a wide margin.
  expect_gt(unname(fk$se), 1.3 * sqrt(fk$sigma2 / sum(xc^2)))
})

test_that("vuong() refuses robust fits and a weighted/unweighted pair", {
  skip_on_cran()
  d <- .rpdt_cs(500, 5)
  f1 <- sfm(y ~ x1, model_name = "NHN", data = d, keep_objective = TRUE)
  f2 <- sfm(y ~ x1, model_name = "NE", data = d, keep_objective = TRUE)
  fr <- sfm(y ~ x1, model_name = "NHN", data = d, keep_objective = TRUE,
    robust = "mdpd")
  expect_error(vuong(fr, f2), "robust divergence")
  ## Constant weights of 2 doubled every contribution of one fit only.
  fw <- sfm(y ~ x1, model_name = "NHN", data = d, keep_objective = TRUE,
    weights = rep(2, nrow(d)), wscale = FALSE)
  expect_error(vuong(fw, f2), "only one of the two fits has `weights`")
  expect_true(is.finite(vuong(f1, f2)$statistic))
})
