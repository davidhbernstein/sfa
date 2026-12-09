## psfm_bootstrap() refits (1.3.0 review pass): each refit must be the model
## the fit used, must be allowed to move off its start, and must not count a
## degenerate boundary refit as a draw.

.bt_data <- function(seed = 11, N = 30, t = 5) {
  as.data.frame(data_gen_p(t = t, N = N, rand = seed, sig_u = 1, sig_v = 0.3,
    sig_r = 0.4, sig_h = 0.8, cons = 0.5, beta1 = 0.5, beta2 = 0.5))
}

test_that("TFE_WMLE refits move off their start, so the SEs are not 0", {
  skip_on_cran()
  f <- suppressWarnings(psfm(y_tfe ~ x1 + x2, "TFE_WMLE", .bt_data(), individual = "name"))
  b <- suppressWarnings(psfm_bootstrap(f, numCores = 1, BOOT = 4, individual = "name"))
  expect_true(all(b$se > 0))
  expect_false(any(apply(b$boot_par[, rownames(f$out)], 1, function(p) identical(unname(p), unname(f$out[, 1])))))
})

test_that("a simulated-ML GTRE fit is refitted by simulated ML, in its own layout", {
  skip_on_cran()
  f <- suppressWarnings(psfm(y_gtre ~ x1 + x2, "GTRE", .bt_data(), individual = "name",
    estimator = "sml", halton_num = 30))
  expect_identical(f$model_name, "GTRE")
  b <- suppressWarnings(psfm_bootstrap(f, numCores = 1, BOOT = 2, individual = "name"))
  P <- b$boot_par[, rownames(f$out), drop = FALSE]
  ## Read in GTRE_FML's order, "sigma" held x1's value and "x2" held sigma_u's.
  ok <- is.finite(P[, "sigma"])
  expect_true(any(ok))
  expect_true(all(abs(P[ok, "sigma"] / f$out["sigma", 1] - 1) < 0.5))
  expect_true(all(abs(P[ok, "x2"] - f$out["x2", 1]) < 0.3))
})

test_that("a TFE refit on the lambda cap is excluded, not counted as a draw", {
  skip_on_cran()
  f <- suppressWarnings(psfm(y_tfe ~ x1 + x2, "TFE", .bt_data(N = 40, t = 6), individual = "name"))
  w <- character(0)
  b <- withCallingHandlers(psfm_bootstrap(f, numCores = 1, BOOT = 4, individual = "name"),
    warning = function(x) { w <<- c(w, conditionMessage(x)); invokeRestart("muffleWarning") })
  lam <- b$boot_par[, "lambda"]
  expect_false(any(lam >= 100 * (1 - 1e-6), na.rm = TRUE))
  if (any(is.na(lam))) expect_true(any(grepl("lambda at its cap", w)))
})
