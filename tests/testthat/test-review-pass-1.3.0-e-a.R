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
