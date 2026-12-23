## psfm_bootstrap() refits (1.3.0 review pass): each refit must be the model
## the fit used, must be allowed to move off its start, and must not count a
## degenerate boundary refit as a draw.

.bt_data <- function(seed = 11, N = 30, t = 5) {
  as.data.frame(data_gen_p(
    t = t, N = N, rand = seed, sig_u = 1, sig_v = 0.3,
    sig_r = 0.4, sig_h = 0.8, cons = 0.5, beta1 = 0.5, beta2 = 0.5
  ))
}

test_that("TFE_WMLE refits move off their start, so the SEs are not 0", {
  skip_on_cran()
  f <- suppressWarnings(psfm(y_tfe ~ x1 + x2, "TFE_WMLE", .bt_data(),
    individual = "name"
  ))
  b <- suppressWarnings(psfm_bootstrap(f,
    numCores = 1, BOOT = 4,
    individual = "name"
  ))
  expect_true(all(b$se > 0))
  expect_false(any(apply(
    b$boot_par[, rownames(f$out)], 1,
    function(p) identical(unname(p), unname(f$out[, 1]))
  )))
})

test_that(paste0(
  "a simulated-ML GTRE fit is refitted by simulated ML, in ",
  "its own layout"
), {
  skip_on_cran()
  f <- suppressWarnings(psfm(y_gtre ~ x1 + x2, "GTRE", .bt_data(),
    individual = "name",
    estimator = "sml", halton_num = 30
  ))
  expect_identical(f$model_name, "GTRE")
  b <- suppressWarnings(psfm_bootstrap(f,
    numCores = 1, BOOT = 2,
    individual = "name", maxit.psoptim = 5
  ))
  P <- b$boot_par[, rownames(f$out), drop = FALSE]
  ## Read in GTRE_FML's order, "sigma" held x1's value and "x2" held sigma_u's.
  ok <- is.finite(P[, "sigma"])
  expect_true(any(ok))
  expect_true(all(abs(P[ok, "sigma"] / f$out["sigma", 1] - 1) < 0.5))
  expect_true(all(abs(P[ok, "x2"] - f$out["x2", 1]) < 0.3))
})

test_that("a TFE refit on the lambda cap is excluded, not counted as a draw", {
  skip_on_cran()
  f <- suppressWarnings(psfm(y_tfe ~ x1 + x2, "TFE", .bt_data(N = 40, t = 6),
    individual = "name"
  ))
  w <- character(0)
  b <- withCallingHandlers(
    psfm_bootstrap(f,
      numCores = 1, BOOT = 4,
      individual = "name"
    ),
    warning = function(x) {
      w <<- c(w, conditionMessage(x))
      invokeRestart("muffleWarning")
    }
  )
  lam <- b$boot_par[, "lambda"]
  expect_false(any(lam >= 100 * (1 - 1e-6), na.rm = TRUE))
  if (any(is.na(lam))) expect_true(any(grepl("lambda at its cap", w)))
})

test_that("psfm_bootstrap() validates BOOT and inefdec before any work", {
  d <- .rp2_panel()
  f <- suppressWarnings(psfm(y ~ x,
    data = d, model_name = "TRE",
    individual = "id"
  ))
  expect_error(
    psfm_bootstrap(f, numCores = 1, BOOT = 1, individual = "id"),
    "at least 2"
  )
  expect_error(
    psfm_bootstrap(f, numCores = 1, BOOT = 2.5, individual = "id"),
    "whole number"
  )
  expect_error(psfm_bootstrap(f,
    numCores = 1, BOOT = 4, individual = "id",
    inefdec = NA
  ), "TRUE or FALSE")
})

test_that(paste0(
  "psfm_bootstrap(): loglik is the log-likelihood, and gamma ",
  "= TRUE filters as FALSE does (B7, B8)"
), {
  skip_on_cran()
  d <- .rpc_b(t = 4, N = 25)
  d$name <- as.numeric(as.character(d$name))
  d$year <- as.numeric(as.character(d$year))
  bp <- list()
  for (g in c(FALSE, TRUE)) {
    f <- suppressWarnings(psfm(y_tfe ~ x1_w + x2_w,
      model_name = "TFE_WMLE", data = d,
      individual = "name", gamma = g
    ))
    b <- suppressWarnings(psfm_bootstrap(f,
      numCores = 1, BOOT = 4,
      individual = "name"
    ))
    bp[[as.character(g)]] <- b$boot_par
  }
  ## The same draws are degenerate (sigma_u collapsed) whichever way $out
  ## reports the split; before, the lambda fit kept them and the gamma fit
  ## dropped them. One allowance: the log-likelihood is flat to third order in
  ## a collapsing sigma_u, so where L-BFGS-B stops on that boundary mode
  ## differs by platform (on R 4.6 the lambda refit of one draw stopped just
  ## above the 1e-3 cut, on R 4.3 below it). A draw may be filtered one way and
  ## not the other only when the refit that was kept sits in that band, with a
  ## sigma_u share of at least the cut (below it, keeping the draw is the old
  ## bug) and well short of an interior value.
  na_f <- is.na(bp[["FALSE"]][, "sig"])
  na_t <- is.na(bp[["TRUE"]][, "sig"])
  share_f <- bp[["FALSE"]][, "lambda"] / sqrt(1 + bp[["FALSE"]][, "lambda"]^2)
  share_t <- sqrt(bp[["TRUE"]][, "gamma"])
  differ <- na_f != na_t
  kept_share <- ifelse(na_f, share_t, share_f)[differ]
  expect_true(all(kept_share >= 1e-3 & kept_share < 0.1))
  ok <- !na_f & !na_t
  expect_true(any(ok))
  ## A log-likelihood, as logLik() reports it, not its negative.
  expect_true(all(bp[["FALSE"]][ok, "loglik"] < 0))
  expect_equal(bp[["FALSE"]][ok, "loglik"], bp[["TRUE"]][ok, "loglik"],
    tolerance = 1e-4
  )
})

test_that("TRE_Z and FD fits bootstrap to finite standard errors (#178)", {
  skip_on_cran()
  d <- .bt_data(N = 20, t = 4)
  d$z <- seq(0, 1, length.out = nrow(d))
  f <- suppressWarnings(psfm(y_tre ~ x1 + x2 | z, "TRE_Z", d,
    individual = "name"
  ))
  b <- suppressWarnings(psfm_bootstrap(f,
    numCores = 1, BOOT = 2,
    individual = "name", maxit.psoptim = 5
  ))
  expect_named(b$se, rownames(f$out))
  expect_true(all(is.finite(b$se)))
  ## FD on the smaller panel sits at sig_u2 = 0, so it uses the default one.
  g <- suppressWarnings(psfm(y_fd ~ x_fd | z_fd, "FD", .bt_data(),
    individual = "name",
    time = "year"
  ))
  bg <- suppressWarnings(psfm_bootstrap(g,
    numCores = 1, BOOT = 2,
    individual = "name", maxit.psoptim = 5
  ))
  expect_named(bg$se, rownames(g$out))
  expect_true(any(is.finite(bg$boot_par[, "x_fd"])))
})

test_that("an FD fit with no inefficiency determinants bootstraps (#202)", {
  skip_on_cran()
  g <- suppressWarnings(psfm(y_fd ~ x_fd, "FD", .bt_data(),
    individual = "name",
    time = "year"
  ))
  bg <- suppressWarnings(psfm_bootstrap(g,
    numCores = 1, BOOT = 4,
    individual = "name", maxit.psoptim = 5
  ))
  expect_named(bg$se, rownames(g$out))
  ## sig_u2 and mu are weakly identified without z, so a refit can be excluded
  ## at the bound.
  expect_true(is.finite(bg$se[["x_fd"]]))
})
