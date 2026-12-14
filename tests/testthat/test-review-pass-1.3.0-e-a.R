## Review pass e, group A: panel models (psfm(), mundlak, the classical panel
## estimators, psfm_bootstrap()).

.rpe_a_panel <- function(t = 6, N = 40, rand = 1) {
  as.data.frame(data_gen_p(t = t, N = N, rand = rand, sig_u = .5, sig_v = .2,
    sig_r = .3, sig_h = .3, cons = 1, beta1 = .5, beta2 = .3))
}

test_that("psfm(y ~ .) does not take the panel index columns as regressors", {
  d <- .rpe_a_panel()[, c("name", "year", "y_tre", "x1", "x2")]
  dot <- psfm(y_tre ~ ., "SSRE", data = d, individual = "name", time = "year")
  ref <- psfm(y_tre ~ x1 + x2, "SSRE", data = d, individual = "name", time = "year")
  expect_identical(rownames(dot$out), c("(Intercept)", "x1", "x2"))
  expect_equal(dot$out, ref$out)

  ## Without `time`, plm's index adds a column "time" of its own.
  d2 <- d[, c("name", "y_tre", "x1", "x2")]
  dot2 <- psfm(y_tre ~ ., "SSFE", data = d2, individual = "name")
  expect_identical(rownames(dot2$out), c("x1", "x2"))

  ## A pdata.frame's index, and the variance segments, are left alone.
  pd <- plm::pdata.frame(d, c("name", "year"))
  dot3 <- psfm(y_tre ~ ., "SSRE", data = pd)
  expect_equal(dot3$out, ref$out)
  f <- sfa:::.expand_dot_panel(log(y_tre) ~ . | x1 | x2, d, c("name", "year"))
  expect_identical(paste(deparse(f), collapse = ""), "log(y_tre) ~ x1 + x2 | x1 | x2")
})

test_that("mundlak leaves out a mean that is collinear with the frontier", {
  d <- .rpe_a_panel()
  set.seed(3)
  e <- rnorm(nrow(d))
  d$x3 <- e - ave(e, d$name) # firm means 0 up to rounding
  e <- rnorm(nrow(d))
  d$x4 <- d$x1 + d$x2 + e - ave(e, d$name) # mean(x4) = mean(x1) + mean(x2)
  d$yr <- as.numeric(as.character(d$year))

  pd <- sfa:::.as_panel_data(d, "name", NULL)
  m3 <- sfa:::.apply_mundlak(y_tre ~ x1 + x2 + x3, pd, as.character(pd$name), ~ .)
  expect_identical(m3$added, c("mbar_x1", "mbar_x2"))
  m4 <- sfa:::.apply_mundlak(y_tre ~ x1 + x2 + x4, pd, as.character(pd$name), ~ .)
  expect_identical(m4$added, c("mbar_x1", "mbar_x2"))
  expect_false("mbar_x4" %in% names(m4$data))
  ## Period dummies on a balanced panel: every firm's mean is 1/T.
  my <- sfa:::.apply_mundlak(y_tre ~ x1 + factor(yr), pd, as.character(pd$name), ~ .)
  expect_identical(my$added, "mbar_x1")
  expect_message(
    sfa:::.apply_mundlak(y_tre ~ x1 + x3, pd, as.character(pd$name), ~ ., verbose = TRUE),
    "mbar_x3"
  )
  expect_error(
    sfa:::.apply_mundlak(y_tre ~ x1 + x3, pd, as.character(pd$name), ~ x3),
    "collinear with the frontier"
  )

  ## These used to stop with "non-conformable arguments".
  f3 <- psfm(y_tre ~ x1 + x2 + x3, "SSRE", data = d, individual = "name", mundlak = ~ .)
  expect_true(all(is.finite(f3$out[, 2])))
  fy <- psfm(y_tre ~ x1 + x2 + factor(yr), "SSRE", data = d, individual = "name",
    mundlak = ~ .)
  cre <- psfm(y_tre ~ x1 + x2 + factor(yr), "SSCRE", data = d, individual = "name")
  expect_equal(unname(fy$out[, 1:2]), unname(cre$out[, 1:2]), tolerance = 1e-8)
})

test_that("psfm('TRE', mundlak) with a collinear mean reports usable standard errors", {
  skip_on_cran()
  d <- .rpe_a_panel()
  set.seed(3)
  e <- rnorm(nrow(d))
  d$x4 <- d$x1 + d$x2 + e - ave(e, d$name)
  f <- suppressWarnings(psfm(y_tre ~ x1 + x2 + x4, "TRE", data = d,
    individual = "name", mundlak = ~ ., trace = 0))
  expect_false("mbar_x4" %in% rownames(f$out))
  ## The mean coefficients' standard errors were in the thousands.
  expect_true(all(is.finite(f$out[, 2])))
  expect_true(all(f$out[c("mbar_x1", "mbar_x2"), 2] < 1))
})

test_that("psfm('SSRE', mundlak = ~ .) fits an unbalanced panel, as SSCRE does", {
  d <- .rpe_a_panel()
  set.seed(4)
  du <- d[-sample(nrow(d), 30), ]
  re <- psfm(y_tre ~ x1 + x2, "SSRE", data = du, individual = "name", mundlak = ~ .)
  cre <- psfm(y_tre ~ x1 + x2, "SSCRE", data = du, individual = "name")
  expect_equal(unname(re$out), unname(cre$out), tolerance = 1e-8)
  expect_equal(re$u_hat, cre$u_hat, tolerance = 1e-8)

  ## A row dropped for a missing value makes the panel unbalanced too.
  dn <- d
  dn$x2[c(3, 50)] <- NA
  expect_error(
    psfm(y_tre ~ x1 + x2, "SSRE", data = dn, individual = "name", mundlak = ~ .),
    NA
  )
  ## A subset of the regressors does not reproduce the components: a clear
  ## refusal rather than plm's singular between regression.
  expect_error(
    psfm(y_tre ~ x1 + x2, "SSRE", data = du, individual = "name", mundlak = ~ x1),
    "SSCRE"
  )
})

test_that("psfm('KSS') refuses a kss_L or kss_L_max it cannot use", {
  d <- .rpe_a_panel(t = 6, N = 20)
  kss <- function(...) {
    psfm(y_tre ~ x1 + x2, "KSS", data = d, individual = "name", time = "year", ...)
  }
  expect_error(kss(kss_L = 0), "whole number of at least 1")
  expect_error(kss(kss_L = "x"), "whole number of at least 1")
  expect_error(kss(kss_L = 2.5), "whole number of at least 1")
  expect_error(kss(kss_L = c(1, 2)), "whole number of at least 1")
  expect_error(kss(kss_L = 6), "exceeds the largest dimension")
  expect_error(kss(kss_L = 5, kss_L_max = 3), "Raise kss_L_max")
  expect_error(kss(kss_L_max = 0), "kss_L_max must be")
  expect_error(kss(kss_L_max = NA), "kss_L_max must be")
  f <- kss(kss_L = 2)
  expect_identical(f$kss$L, 2L)
})

test_that("psfm('CSS') counts a short firm's own parameters in df.residual", {
  d <- .rpe_a_panel(t = 6, N = 30, rand = 2)
  d$t <- as.numeric(as.character(d$year))
  d$id <- factor(d$name)
  d <- d[!(as.integer(d$id) <= 8 & d$t > 2), ] # 8 firms observed twice
  f <- suppressWarnings(psfm(y_tre ~ x1 + x2, "CSS", data = d,
    individual = "name", time = "year"))
  ## The same estimator as least squares on firm-specific quadratics.
  l <- stats::lm(y_tre ~ x1 + x2 + id + id:t + id:I(t^2) - 1, data = d)
  expect_identical(as.integer(f$df.residual), as.integer(stats::df.residual(l)))
  expect_equal(unname(f$out[, 1]), unname(stats::coef(l)[c("x1", "x2")]), tolerance = 1e-8)
  expect_equal(unname(f$out[, 2]),
    unname(summary(l)$coefficients[c("x1", "x2"), 2]), tolerance = 1e-8)
})

test_that("psfm('TFE_WMLE')'s r_hat_m is named by unit", {
  skip_on_cran()
  d <- .rpe_a_panel(t = 5, N = 30, rand = 11)
  d$cid <- paste0("f", d$name)
  f <- suppressMessages(suppressWarnings(psfm(y_tfe ~ x1_w + x2_w, "TFE_WMLE",
    data = d, individual = "cid", trace = 0)))
  expect_setequal(names(f$r_hat_m), unique(d$cid))
  ## Each name labels its own unit's effect: the unit's residual mean plus
  ## E[u].
  b <- f$out[c("x1_w", "x2_w"), 1]
  su <- f$out["lambda", 1] * f$out["sig", 1] / sqrt(1 + f$out["lambda", 1]^2)
  r <- d$y_tfe - b[1] * d$x1_w - b[2] * d$x2_w
  expect_equal(f$r_hat_m[names(f$r_hat_m)],
    tapply(r, d$cid, mean)[names(f$r_hat_m)] + sqrt(2 / pi) * su,
    tolerance = 1e-8, ignore_attr = TRUE)
})

test_that("psfm() says when it ignores start_val", {
  d <- .rpe_a_panel(t = 5, N = 30, rand = 11)
  sv <- c(1, 1, 1, .5, .3, .1)
  warns <- function(expr) {
    w <- character(0)
    val <- withCallingHandlers(expr, warning = function(cnd) {
      w <<- c(w, conditionMessage(cnd))
      invokeRestart("muffleWarning")
    })
    list(value = val, warnings = w)
  }
  ## "GTRE_SEQ1"/"GTRE_SEQ2" stopped with "NAs are not allowed in subscripted
  ## assignments" / "argument is of length zero".
  for (m in c("GTRE_SEQ1", "GTRE_SEQ2")) {
    r <- warns(psfm(y_gtre ~ x1 + x2, m, data = d, individual = "name", start_val = sv))
    expect_true(any(grepl("`start_val` is ignored", r$warnings, fixed = TRUE)))
    ref <- suppressWarnings(psfm(y_gtre ~ x1 + x2, m, data = d, individual = "name"))
    expect_equal(r$value$out, ref$out)
  }
  for (m in c("SSFE", "SSRE", "CSS", "PL80")) {
    r <- warns(psfm(y_gtre ~ x1 + x2, m, data = d, individual = "name", time = "year",
      start_val = sv, trace = 0))
    expect_true(any(grepl("`start_val` is ignored", r$warnings, fixed = TRUE)))
  }
})

## Units: dividing y (and x) by k leaves the fit the same up to the units, and
## shifts the log-likelihood by n log(k). These fits used to stop at absolute
## floors or starts tuned to y of order one.
.rpe_a_units <- function() {
  as.data.frame(data_gen_p(t = 5, N = 60, rand = 3, sig_u = .5, sig_v = .2,
    sig_r = .3, sig_h = .3, cons = 1, beta1 = .5, beta2 = .3, mu = .2, rho_mvtn = .5))
}

test_that("psfm('TRE_Z')'s variance intercept starts on the scale of y", {
  ## Ordinary units (composed sd in [0.1, 10]) keep the old start exactly.
  expect_equal(sfa:::.z_var_start(c("(Intercept)", "z"), 0.5, 0.2), c(0.1, 0.1))
  ## Small units: the intercept starts at the log of the starting variance.
  d <- sfa:::.z_var_start(c("(Intercept)", "z"), 0.05, 0.02)
  expect_equal(d, c(log(0.0025), 0.1))
  expect_equal(sfa:::.z_var_start("z", 0.05, 0.02), 0.1)
  ## A starting sd near zero falls back to the composed sd.
  expect_equal(sfa:::.z_var_start("(Intercept)", 0, 0.02), log(0.0004))
  expect_equal(sfa:::.psfm_unit(0.5), 1)
  expect_equal(sfa:::.psfm_unit(0.04), 0.1)
  expect_equal(sfa:::.psfm_unit(3000), 1000)

  skip_on_cran()
  k <- 20
  d <- .rpe_a_units()
  d$ys <- d$y_tre / k; d$x1s <- d$x1 / k; d$x2s <- d$x2 / k
  f1 <- suppressWarnings(psfm(y_tre ~ x1 + x2 | z_gtre, "TRE_Z", data = d,
    individual = "name", time = "year", trace = 0))
  f2 <- suppressWarnings(psfm(ys ~ x1s + x2s | z_gtre, "TRE_Z", data = d,
    individual = "name", time = "year", trace = 0))
  ## Before the fix the scaled fit ended about 73 log-likelihood points lower.
  expect_lt(abs(as.numeric(logLik(f2)) - nrow(d) * log(k) - as.numeric(logLik(f1))), 1)
})

test_that("psfm('FD') can hold an optimum whose variances are below 1e-6", {
  skip_on_cran()
  k <- 1000
  d <- .rpe_a_units()
  d$ys <- d$y_fd / k; d$xs <- d$x_fd / k
  f1 <- suppressWarnings(psfm(y_fd ~ x_fd | z_fd, "FD", data = d,
    individual = "name", time = "year", trace = 0))
  sc <- c(k^2, k^2, k, 1, 1)
  ## Started at the same optimum in thousands, the fit stays there; it used
  ## to be pushed up to the floor 1e-6 on both variances.
  f2 <- suppressWarnings(psfm(ys ~ xs | z_fd, "FD", data = d,
    individual = "name", time = "year", trace = 0, start_val = f1$out[, 1] / sc))
  n_d <- nrow(d) - length(unique(d$name))
  expect_equal(as.numeric(logLik(f2)) - n_d * log(k), as.numeric(logLik(f1)), tolerance = 1e-3)
  expect_equal(f2$out[1:3, 1] * sc[1:3], f1$out[1:3, 1], tolerance = 1e-2)
})

test_that("psfm('PL80_MVTN') gives the same fit with y in thousands", {
  skip_on_cran()
  k <- 1000
  d <- .rpe_a_units()
  d$ys <- d$y_pl_mvtn / k; d$x1s <- d$x1 / k; d$x2s <- d$x2 / k
  f1 <- psfm(y_pl_mvtn ~ x1 + x2, "PL80_MVTN", data = d, individual = "name", time = "year")
  f2 <- psfm(ys ~ x1s + x2s, "PL80_MVTN", data = d, individual = "name", time = "year")
  expect_equal(as.numeric(logLik(f2)) - nrow(d) * log(k), as.numeric(logLik(f1)), tolerance = 1e-3)
  expect_equal(unname(f2$out[, 1] * c(k, k, 1, k, 1, 1)), unname(f1$out[, 1]), tolerance = 1e-3)
})

test_that("psfm('GTRE_FML') gives the same fit with y in thousands", {
  skip_on_cran()
  k <- 1000
  d <- .rpe_a_units()
  d$ys <- d$y_gtre / k; d$x1s <- d$x1 / k; d$x2s <- d$x2 / k
  f1 <- suppressWarnings(psfm(y_gtre ~ x1 + x2, "GTRE_FML", data = d,
    individual = "name", time = "year", trace = 0))
  f2 <- suppressWarnings(psfm(ys ~ x1s + x2s, "GTRE_FML", data = d,
    individual = "name", time = "year", trace = 0))
  ## Before the fix: an intercept of 131 for 0.71, and 327 points lower.
  expect_equal(as.numeric(logLik(f2)) - nrow(d) * log(k), as.numeric(logLik(f1)), tolerance = 1e-3)
  expect_equal(unname(f2$out[c(1, 4, 5, 7), 1] * k), unname(f1$out[c(1, 4, 5, 7), 1]), tolerance = 1e-2)
})
