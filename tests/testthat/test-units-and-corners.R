## Fits must not depend on the units of the data, and a sigma_v -> 0 fit must
## reach the corner's best point.

.dcs <- function(rand = 3, n = 600, ...) {
  data_gen_cs(
    N = n, rand = rand, sig_u = 1, sig_v = 0.3, cons = 0.5,
    beta1 = 0.5, beta2 = 0.5, a = 5, mu = 0.1, ...
  )
}

test_that(paste0(
  ".unit_of() is exactly 1 between 0.1 and 10 and a power of ",
  "ten outside"
), {
  expect_identical(sfa:::.unit_of(c(0.1, 0.5, 1, 9.99, 10)), rep(1, 5))
  expect_equal(
    sfa:::.unit_of(c(0.03, 2e-4, 40, 3e6, NA, 0, -1)),
    c(0.01, 1e-4, 100, 1e6, 1, 1, 1)
  )
})

test_that("an objective with all-unit units is returned untouched", {
  f <- function(x) sum(x^2)
  expect_identical(sfa:::.with_units(f, c(1, 1)), f)
  expect_null(attr(sfa:::.with_units(f, c(1, 1)), "units"))
  expect_equal(attr(sfa:::.with_units(f, c(1, 1e3)), "units"), c(1, 1e3))
})

test_that("sfm('NHN') rescales with y and with a regressor, SEs included", {
  d <- .dcs()
  d$y <- d$y_pcs
  d$w <- d$x1
  f0 <- suppressWarnings(sfm(y ~ w + x2, model_name = "NHN", data = d))
  for (cy in c(1e-6, 1e3, 1e6)) {
    for (cx in c(1, 1e4)) {
      d$y <- d$y_pcs * cy
      d$w <- d$x1 * cx
      f <- suppressWarnings(sfm(y ~ w + x2, model_name = "NHN", data = d))
      u <- c(1, cy, cy, cy / cx, cy)
      expect_equal(unname(coef(f) / u), unname(coef(f0)), tolerance = 1e-4)
      expect_equal(unname(f$std.errors / u), unname(f0$std.errors),
        tolerance = 1e-3
      )
      expect_equal(-f$opt$value, -f0$opt$value - length(d$y) * log(cy),
        tolerance = 1e-6
      )
    }
  }
})

test_that("rescaling y leaves ZISF, NE_Z and TTNE fits invariant", {
  skip_on_cran()
  d <- .dcs(rand = 2, n = 500)
  specs <- list(
    list(fn = zsfm, f = y ~ x1 + x2, m = "ZISF", col = "y_zisf"),
    list(fn = sfm, f = y ~ x1 + x2 | z, m = "NE_Z", col = "y_pcs_ez"),
    list(fn = ttsfm, f = y ~ x1 + x2, m = "TTNE", col = "y_ttne")
  )
  for (s in specs) {
    d$y <- d[[s$col]]
    f0 <- suppressWarnings(s$fn(s$f, model_name = s$m, data = d))
    d$y <- d[[s$col]] * 1000
    f1 <- suppressWarnings(s$fn(s$f, model_name = s$m, data = d))
    expect_equal(-f1$opt$value, -f0$opt$value - nrow(d) * log(1000),
      tolerance = 1e-3, info = s$m
    )
  }
})

test_that("psfm('PL80') rescales with y and uses start_val", {
  p <- as.data.frame(data_gen_p(
    t = 6, N = 40, rand = 4, sig_u = 1, sig_v = 0.3,
    sig_r = 0.2, sig_h = 0.4, cons = 0.5, beta1 = 0.5, beta2 = 0.5, eta = 0.1
  ))
  f0 <- suppressWarnings(psfm(y_ssfe ~ x1 + x2,
    model_name = "PL80", data = p,
    individual = "name"
  ))
  p$y_big <- p$y_ssfe * 1e4
  f1 <- suppressWarnings(psfm(y_big ~ x1 + x2,
    model_name = "PL80", data = p,
    individual = "name"
  ))
  expect_equal(-f1$opt$value, -f0$opt$value - nrow(p) * log(1e4),
    tolerance = 1e-6
  )
  expect_equal(unname(f1$std.errors[1:3] / 1e4), unname(f0$std.errors[1:3]),
    tolerance = 1e-3
  )
  expect_error(psfm(y_ssfe ~ x1 + x2,
    model_name = "PL80", data = p,
    individual = "name", start_val = c(0.3, 1)
  ), "start_val. needs 5 values")
  f2 <- suppressWarnings(psfm(y_ssfe ~ x1 + x2,
    model_name = "PL80", data = p,
    individual = "name", start_val = f0$opt$par, maxit.optim = 1
  ))
  expect_equal(f2$opt$value, f0$opt$value, tolerance = 1e-6)
})

test_that("a sigma_v -> 0 THT fit reaches the corner's best point", {
  skip_on_cran()
  d <- data_gen_cs(
    N = 400, rand = 2, sig_u = 1, sig_v = 0.02, cons = 0.5,
    beta1 = 0.5, beta2 = 0.5, a = 5, mu = 0.1
  )
  f <- suppressWarnings(sfm(y_pcs_st ~ x1 + x2, model_name = "THT", data = d))
  ## the pipeline alone stopped at -383.28; restarts reach -376.22
  expect_lt(f$opt$value, 376.5)
})

test_that(".log_pnorm_diff() keeps a narrow interval's width", {
  a <- c(-3, 0, 2, -40)
  w <- 1e-9
  expect_equal(sfa:::.log_pnorm_diff(a, a + w, w), dnorm(a + w / 2,
    log = TRUE
  ) + log(w),
  tolerance = 1e-10
  )
  ## wide intervals are untouched
  expect_equal(sfa:::.log_pnorm_diff(-1, 1), log(pnorm(1) - pnorm(-1)))
})

test_that(paste0(
  "NE_Z and TTNE likelihoods stay finite and bounded at ",
  "extreme scales"
), {
  d <- .dcs(rand = 5, n = 300)
  f <- suppressWarnings(sfm(y_pcs_ez ~ x1 + x2 | z,
    model_name = "NE_Z", data = d,
    keep_objective = TRUE
  ))
  p <- f$opt$par
  p[length(p) - 1L] <- -30 # sigma_u is exp(-30)
  v <- f$objective(p)
  expect_true(is.finite(v))
  expect_gt(v, f$opt$value)
  g <- suppressWarnings(ttsfm(y_ttne ~ x1 + x2,
    model_name = "TTNE", data = d,
    keep_objective = TRUE
  ))
  q <- g$opt$par
  q[length(q)] <- -30
  expect_gt(g$objective(q), g$opt$value)
})

test_that(paste0(
  ".re_sim_logmean_stacked() survives a firm whose density ",
  "underflows"
), {
  set.seed(1)
  t <- c(40L, 40L)
  E <- matrix(rnorm(80 * 5, sd = 0.3), 80, 5)
  E[1:40, ] <- E[1:40, ] + 12 # firm 1 far above the frontier
  first <- c(1L, 41L)
  l <- sfa:::.re_sim_logmean_stacked(E, 2, 1, first, t,
    floor = .Machine$double.xmin
  )
  ref <- vapply(1:2, function(i) {
    r <- if (i == 1) 1:40 else 41:80
    lt <- colSums(log(2) + dnorm(E[r, ], log = TRUE) + pnorm(-2 * E[r, ],
      log.p = TRUE
    ))
    m <- max(lt)
    m + log(mean(exp(lt - m)))
  }, 1)
  expect_true(all(is.finite(l)))
  expect_equal(l, ref, tolerance = 1e-10)
})

test_that("psfm('TRE_Z')'s variance intercept starts on the scale of y", {
  skip_on_cran()
  k <- 20
  d <- .rpe_a_units()
  d$ys <- d$y_tre / k
  d$x1s <- d$x1 / k
  d$x2s <- d$x2 / k
  f1 <- suppressWarnings(psfm(y_tre ~ x1 + x2 | z_gtre, "TRE_Z",
    data = d,
    individual = "name", time = "year", trace = 0
  ))
  f2 <- suppressWarnings(psfm(ys ~ x1s + x2s | z_gtre, "TRE_Z",
    data = d,
    individual = "name", time = "year", trace = 0
  ))
  ## Before the fix the scaled fit ended about 73 log-likelihood points lower.
  expect_lt(abs(as.numeric(logLik(f2)) - nrow(d) * log(k) -
    as.numeric(logLik(f1))), 1)
})

test_that("psfm('FD') can hold an optimum whose variances are below 1e-6", {
  skip_on_cran()
  k <- 1000
  d <- .rpe_a_units()
  d$ys <- d$y_fd / k
  d$xs <- d$x_fd / k
  f1 <- suppressWarnings(psfm(y_fd ~ x_fd | z_fd, "FD",
    data = d,
    individual = "name", time = "year", trace = 0
  ))
  sc <- c(k^2, k^2, k, 1, 1)
  ## Started at the same optimum in thousands, the fit stays there; it used
  ## to be pushed up to the floor 1e-6 on both variances.
  f2 <- suppressWarnings(psfm(ys ~ xs | z_fd, "FD",
    data = d,
    individual = "name", time = "year", trace = 0, start_val = f1$out[, 1] / sc
  ))
  n_d <- nrow(d) - length(unique(d$name))
  expect_equal(as.numeric(logLik(f2)) - n_d * log(k), as.numeric(logLik(f1)),
    tolerance = 1e-3
  )
  expect_equal(f2$out[1:3, 1] * sc[1:3], f1$out[1:3, 1], tolerance = 1e-2)
})

test_that("psfm('PL80_MVTN') gives the same fit with y in thousands", {
  skip_on_cran()
  k <- 1000
  d <- .rpe_a_units()
  d$ys <- d$y_pl_mvtn / k
  d$x1s <- d$x1 / k
  d$x2s <- d$x2 / k
  f1 <- psfm(y_pl_mvtn ~ x1 + x2, "PL80_MVTN",
    data = d, individual = "name",
    time = "year"
  )
  f2 <- psfm(ys ~ x1s + x2s, "PL80_MVTN",
    data = d, individual = "name",
    time = "year"
  )
  expect_equal(as.numeric(logLik(f2)) - nrow(d) * log(k),
    as.numeric(logLik(f1)),
    tolerance = 1e-3
  )
  expect_equal(unname(f2$out[, 1] * c(k, k, 1, k, 1, 1)), unname(f1$out[, 1]),
    tolerance = 1e-3
  )
})

test_that("psfm('GTRE_FML') gives the same fit with y in thousands", {
  skip_on_cran()
  k <- 1000
  d <- .rpe_a_units()
  d$ys <- d$y_gtre / k
  d$x1s <- d$x1 / k
  d$x2s <- d$x2 / k
  f1 <- suppressWarnings(psfm(y_gtre ~ x1 + x2, "GTRE_FML",
    data = d,
    individual = "name", time = "year", trace = 0
  ))
  f2 <- suppressWarnings(psfm(ys ~ x1s + x2s, "GTRE_FML",
    data = d,
    individual = "name", time = "year", trace = 0
  ))
  ## Before the fix: an intercept of 131 for 0.71, and 327 points lower.
  expect_equal(as.numeric(logLik(f2)) - nrow(d) * log(k),
    as.numeric(logLik(f1)),
    tolerance = 1e-3
  )
  expect_equal(unname(f2$out[c(1, 4, 5, 7), 1] * k), unname(f1$out[c(
    1, 4, 5,
    7
  ), 1]), tolerance = 1e-2)
})
