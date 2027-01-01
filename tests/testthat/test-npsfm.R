## npsfm(): nonparametric stochastic frontier models.
## Every test needs np, which is only in Suggests.
##
## Deliberately does NOT call library(np). npsfm() must work with np merely
## installed, not attached -- attaching it here once hid a bug where np's own
## generic gradients() was called unqualified and only resolved because the
## test harness had put np on the search path.

np_data <- function(n = 120, seed = 42, su = 0.6, sv = 0.25) {
  set.seed(seed)
  x1 <- runif(n, 1, 4)
  x2 <- runif(n, 1, 4)
  m <- 1 + 0.6 * log(x1) + 0.4 * sqrt(x2)
  list(
    d = data.frame(
      y = m + rnorm(n, 0, sv) - abs(rnorm(n, 0, su)), x1 = x1,
      x2 = x2
    ),
    m = m, su = su, sv = sv
  )
}

test_that("npsfm() rejects bad input before doing any work", {
  skip_if_not_installed("np")
  g <- np_data(30)
  ## a pipe formula is an error, not silently ignored
  expect_error(
    npsfm(y ~ x1 | x2, data = g$d, method = "FLW"),
    "single-part formula"
  )
  ## SVKZ is half-normal only
  expect_error(
    npsfm(y ~ x1 + x2, data = g$d, method = "SVKZ", dist = "exp"),
    "normal-half normal"
  )
  ## since 1.1.4 the message comes from .match_model_name(), not match.arg()
  expect_error(
    npsfm(y ~ x1 + x2, data = g$d, method = "nope"),
    "not a recognized choice"
  )
  ## and method is case-insensitive like model_name
  expect_equal(
    sfa:::.match_model_name("flw", c("FLW", "SVKZ"), arg = "method"),
    "FLW"
  )
})

test_that(paste0(
  ".flw_neg_cll is finite, positive-lambda only, and ",
  "minimized near truth"
), {
  set.seed(3)
  e <- rnorm(400, 0, 0.25) - abs(rnorm(400, 0, 0.6))
  e <- e - mean(e)
  expect_equal(sfa:::.flw_neg_cll(-1, e), sfa:::.SFA_CONSTANTS$MAX_VALUE)
  expect_equal(sfa:::.flw_neg_cll(0, e), sfa:::.SFA_CONSTANTS$MAX_VALUE)
  expect_true(is.finite(sfa:::.flw_neg_cll(2.4, e)))
  best <- optimize(sfa:::.flw_neg_cll, c(1e-4, 50), e = e)$minimum
  ## true lambda is 2.4; the concentrated likelihood should land in the region
  expect_gt(best, 0.8)
  expect_lt(best, 8)
})

test_that("FLW recovers a known normal-half normal frontier", {
  skip_if_not_installed("np")
  skip_on_cran()
  g <- np_data(250, seed = 11)
  f <- npsfm(y ~ x1 + x2, data = g$d, method = "FLW", dist = "hn")

  expect_s3_class(f, "npsfareg")
  expect_equal(f$sigma.u, g$su, tolerance = 0.30)
  expect_equal(f$sigma.v, g$sv, tolerance = 0.40)
  expect_equal(f$lambda, g$su / g$sv, tolerance = 0.50)
  ## the frontier tracks the truth
  expect_gt(cor(f$frontier, g$m), 0.85)
  ## and lies above the conditional mean (production frontier)
  expect_true(all(f$frontier >= f$conditional.mean))
  ## efficiency predictions are on (0, 1]
  expect_true(all(f$exp_u_hat > 0 & f$exp_u_hat <= 1))
  expect_true(all(f$u_hat >= 0))
  expect_equal(nobs(f), nrow(g$d))
  expect_length(fitted(f), nrow(g$d))
  expect_equal(residuals(f), g$d$y - f$frontier, ignore_attr = TRUE)
})

test_that("SVKZ returns per-observation sigmas and flags wrong skew", {
  skip_if_not_installed("np")
  skip_on_cran()
  g <- np_data(250, seed = 11)
  f <- npsfm(y ~ x1 + x2, data = g$d, method = "SVKZ")

  expect_length(f$sigma.u, nrow(g$d))
  expect_length(f$sigma.v, nrow(g$d))
  expect_true(all(f$sigma.u >= 0))
  expect_true(all(f$sigma.v >= 0))
  expect_type(f$wrong.skew, "logical")
  ## wrong-skew points are floored at zero and contribute no gradient
  expect_true(all(f$sigma.u[f$wrong.skew] == 0))
  expect_true(all(f$sigma.u.grad[f$wrong.skew, ] == 0))
  expect_equal(dim(f$frontier.grad), c(nrow(g$d), 2L))
})

test_that(paste0(
  "cost frontiers recover a cost DGP and sit below the ",
  "conditional mean"
), {
  skip_if_not_installed("np")
  skip_on_cran()
  ## A cost frontier adds inefficiency: y = m(x) + v + u.
  set.seed(5)
  n <- 250
  x1 <- runif(n, 1, 4)
  x2 <- runif(n, 1, 4)
  m <- 1 + 0.6 * log(x1) + 0.4 * sqrt(x2)
  dcost <- data.frame(
    y = m + rnorm(n, 0, 0.25) + abs(rnorm(n, 0, 0.6)),
    x1 = x1, x2 = x2
  )
  f <- npsfm(y ~ x1 + x2,
    data = dcost, method = "FLW", dist = "hn",
    cost = TRUE
  )
  expect_equal(f$sigma.u, 0.6, tolerance = 0.40)
  ## the cost frontier is the lower envelope: below the conditional mean
  expect_true(all(f$frontier <= f$conditional.mean))
  expect_gt(cor(f$frontier, m), 0.85)
})

test_that(paste0(
  "the wrong orientation warns instead of silently returning ",
  "sigma_u = 0"
), {
  skip_if_not_installed("np")
  skip_on_cran()
  g <- np_data(150, seed = 5) # production data
  expect_warning(
    f <- npsfm(y ~ x1 + x2,
      data = g$d, method = "FLW", dist = "hn",
      cost = TRUE
    ),
    "not negatively skewed"
  )
  expect_lt(f$sigma.u, 0.05)
})

test_that("supplying bandwidths skips cross-validation and changes the fit", {
  skip_if_not_installed("np")
  skip_on_cran()
  g <- np_data(120, seed = 8)
  f1 <- npsfm(y ~ x1 + x2,
    data = g$d, method = "FLW", dist = "hn",
    bw = c(0.5, 0.5)
  )
  f2 <- npsfm(y ~ x1 + x2,
    data = g$d, method = "FLW", dist = "hn",
    bw = c(5, 5)
  )
  expect_false(isTRUE(all.equal(f1$frontier, f2$frontier)))
  expect_equal(as.numeric(f1$bws$bw), c(0.5, 0.5))
})

test_that("the exponential branch inverts its moments", {
  skip_if_not_installed("np")
  skip_on_cran()
  set.seed(21)
  n <- 250
  x1 <- runif(n, 1, 4)
  x2 <- runif(n, 1, 4)
  m <- 1 + 0.6 * log(x1) + 0.4 * sqrt(x2)
  d <- data.frame(
    y = m + rnorm(n, 0, 0.25) - rexp(n, rate = 1 / 0.6), x1 = x1,
    x2 = x2
  )
  f <- npsfm(y ~ x1 + x2, data = d, method = "FLW", dist = "exp")
  expect_equal(f$sigma.u, 0.6, tolerance = 0.45)
  expect_equal(1 / f$theta, f$sigma.u, tolerance = 1e-8)
  expect_true(all(f$exp_u_hat > 0 & f$exp_u_hat <= 1))
})

test_that("PSZ returns per-observation sigmas and a convergence code", {
  skip_if_not_installed("np")
  skip_on_cran()
  g <- np_data(80, seed = 3)
  f <- npsfm(y ~ x1 + x2, data = g$d, method = "PSZ")
  expect_s3_class(f, "npsfareg")
  expect_length(f$sigma.u, nrow(g$d))
  expect_length(f$sigma.v, nrow(g$d))
  expect_true(all(f$sigma.u > 0))
  expect_length(f$convergence, nrow(g$d))
  expect_equal(dim(f$frontier.grad), c(nrow(g$d), 2L))
  ## "KPST" is an accepted alias and must give the identical fit
  f2 <- npsfm(y ~ x1 + x2, data = g$d, method = "KPST")
  expect_equal(f$frontier, f2$frontier)
  expect_equal(f2$method, "PSZ")
})

test_that("MY iterates and reports its convergence state", {
  skip_if_not_installed("np")
  skip_on_cran()
  g <- np_data(80, seed = 3)
  w <- character(0)
  f <- withCallingHandlers(
    npsfm(y ~ x1 + x2, data = g$d, method = "MY", iter = 5),
    warning = function(z) {
      w <<- c(w, conditionMessage(z))
      invokeRestart("muffleWarning")
    }
  )
  ## A stop at `iter` short of `tol` is said, not only stored.
  warned <- any(grepl("without meeting `tol`", w, fixed = TRUE))
  expect_identical(warned, !f$converged)
  expect_length(f$sigma.u, 1L)
  expect_true(f$iterations >= 1L && f$iterations <= 5L)
  expect_type(f$converged, "logical")
  expect_true(is.finite(f$lambda) && f$lambda > 0)
  expect_equal(f$sigma.u / f$sigma.v, f$lambda, tolerance = 1e-6)
})

test_that("local-likelihood frontiers carry no half-normal mean shift", {
  skip_if_not_installed("np")
  skip_on_cran()
  ## PSZ/MY maximize the composed-error likelihood, so their local intercept
  ## IS the frontier. Adding sqrt(2/pi)*sigma_u on top of it -- as the
  ## least-squares methods require -- biases the frontier up by about E[u].
  ## Guard against that regression: the fitted frontier must sit close to the
  ## truth, not a systematic ~E[u] above it.
  g <- np_data(150, seed = 701)
  for (meth in c("PSZ", "MY")) {
    f <- npsfm(y ~ x1 + x2, data = g$d, method = meth)
    bias <- mean(f$frontier - g$m)
    expect_lt(abs(bias), 0.35)
    ## and the conditional mean must sit BELOW the frontier by E[u]
    expect_true(all(f$conditional.mean <= f$frontier + 1e-8))
  }
})

test_that("non-half-normal distributions are refused by every method but FLW", {
  skip_if_not_installed("np")
  g <- np_data(40)
  for (meth in c("SVKZ", "PSZ", "MY", "SZ")) {
    expect_error(
      npsfm(y ~ x1 + x2, data = g$d, method = meth, dist = "exp"),
      "normal-half normal"
    )
  }
})

test_that("SZ monotonizes a prior fit and refuses cost frontiers", {
  skip_if_not_installed("np")
  skip_if_not_installed("DEA")
  skip_on_cran()
  g <- np_data(60, seed = 9)
  expect_error(
    npsfm(y ~ x1 + x2, data = g$d, method = "SZ", cost = TRUE),
    "production frontiers only"
  )
  f <- npsfm(y ~ x1 + x2, data = g$d, method = "SZ")
  expect_length(f$dea.efficiency, nrow(g$d))
  ## output-oriented DEA efficiencies are >= 1, so the DEA frontier is never
  ## below the smooth fit it monotonizes
  expect_true(all(f$dea.efficiency >= 1 - 1e-8))
  expect_true(all(f$frontier >= f$prior.fit - 1e-8))
  ## a supplied prior fit of the wrong length is rejected
  expect_error(
    npsfm(y ~ x1 + x2, data = g$d, method = "SZ", prior.fit = c(1, 2, 3)),
    "one fitted value per observation"
  )
})

test_that(paste0(
  "half-normal scores at a floored sigma_v are the sigma_v ",
  "-> 0 limit"
), {
  e <- c(-1.5, -0.4, -0.01, 0, 0.01, 0.7, 2)
  s0 <- sfa:::.npsfm_hn_scores(e, 1, 0)
  expect_equal(s0$u, pmax(e, 0))
  expect_equal(s0$te, exp(-pmax(e, 0)))
  ## approached from above, through the ordinary formula
  for (sv in c(1e-3, 1e-4)) {
    s <- sfa:::.npsfm_hn_scores(e, 1, sv)
    expect_lt(max(abs(s$u - s0$u)), 2 * sv)
    expect_lt(max(abs(s$te - s0$te)), 2 * sv)
  }
  ## both scales floored: no inefficiency
  expect_equal(sfa:::.npsfm_hn_scores(e, 0, 0), list(u = 0 * e, te = 1 + 0 * e))
  ## one floored point leaves every other score as it was
  su <- seq(0.5, 1.1, length.out = 7)
  sv <- rep(0.3, 7)
  a <- sfa:::.npsfm_hn_scores(e, su, sv)
  sv[6] <- 0
  b <- sfa:::.npsfm_hn_scores(e, su, sv)
  expect_identical(a$u[-6], b$u[-6])
  expect_identical(a$te[-6], b$te[-6])
  ## and the ordinary formula is the textbook posterior mean
  i <- integrate(
    function(u) u * dnorm(-0.7 + u, 0, 0.3) * dnorm(u), 0,
    10
  )$value /
    integrate(function(u) dnorm(-0.7 + u, 0, 0.3) * dnorm(u), 0, 10)$value
  expect_equal(sfa:::.npsfm_hn_scores(0.7, 1, 0.3)$u, i, tolerance = 1e-6)
})

test_that("SVKZ reports a score for every observation, floored or not", {
  skip_if_not_installed("np")
  skip_on_cran()
  g <- np_data(80, seed = 3)
  for (cost in c(FALSE, TRUE)) {
    d <- g$d
    if (cost) d$y <- -d$y
    f <- npsfm(y ~ x1 + x2, data = d, method = "SVKZ", cost = cost)
    expect_length(f$u_hat, nrow(d))
    expect_true(all(is.finite(f$u_hat) & f$u_hat >= 0))
    expect_true(all(f$exp_u_hat > 0 & f$exp_u_hat <= 1))
    k <- f$sigma.v == 0 & f$sigma.u > 0
    expect_equal(f$u_hat[k], pmax(
      if (cost) f$residuals[k] else -f$residuals[k],
      0
    ))
  }
})

test_that("efficiency() and plot() work on an npsfm fit", {
  skip_if_not_installed("np")
  set.seed(5)
  n <- 200
  x <- runif(n, 1, 5)
  d <- data.frame(
    y = log(x) + rnorm(n, sd = 0.1) - abs(rnorm(n, sd = 0.3)),
    x = x
  )
  f <- suppressWarnings(npsfm(y ~ x, data = d))
  skip_if(is.null(f$exp_u_hat), "this npsfm model stores no efficiency scores")
  expect_equal(efficiency(f), f$exp_u_hat)
  expect_error(efficiency(f, "mode"), "mode")
  pdf(NULL)
  on.exit(dev.off())
  expect_no_error(plot(f))
})

## ---- plot.npsfareg() ------------------------------------------------------

test_that("plot.npsfareg() plots the transformed response on the rows kept", {
  skip_if_not_installed("np")
  set.seed(12)
  n <- 120
  x <- runif(n, 1, 4)
  d <- data.frame(
    q = exp(1 + 0.5 * log(x) + rnorm(n, 0, 0.1) - abs(rnorm(n, 0, 0.3))),
    x = x
  )
  d$x[3] <- NA
  f <- npsfm(log(q) ~ x, data = d, method = "FLW", bw = 0.5)
  expect_equal(f$frontier + f$residuals, log(d$q[-3]))
  grDevices::pdf(NULL)
  on.exit(grDevices::dev.off(), add = TRUE)
  ## It used to read the raw q column of the full data and fail on the length.
  expect_no_error(plot(f))
})

test_that("npsfm(method = \"SVKZ\") uses a supplied bw", {
  skip_on_cran()
  skip_if_not_installed("np")
  set.seed(11)
  n <- 120
  x <- runif(n, 1, 3)
  d <- data.frame(x = x, y = log(x) + 1 + rnorm(n, 0, 0.2) - abs(rnorm(
    n, 0,
    0.4
  )))
  a <- npsfm(y ~ x, data = d, method = "SVKZ", bw = 0.3)
  b <- npsfm(y ~ x, data = d, method = "SVKZ", bw = 3)
  expect_equal(as.numeric(a$bws$r1$bw), 0.3)
  expect_equal(as.numeric(a$bws$r3$bw), 0.3)
  expect_equal(as.numeric(b$bws$r2$bw), 3)
  expect_false(isTRUE(all.equal(a$frontier, b$frontier)))
})

test_that(paste0(
  "npsfm() refuses a factor covariate for PSZ and MY with a ",
  "clear error"
), {
  skip_if_not_installed("np")
  set.seed(11)
  n <- 60
  d <- data.frame(x = runif(n, 1, 3), g = factor(sample(c("a", "b"), n, TRUE)))
  d$y <- log(d$x) + rnorm(n, 0, 0.2) - abs(rnorm(n, 0, 0.4))
  expect_error(npsfm(y ~ x + g, data = d, method = "PSZ"), "must be numeric")
  expect_error(npsfm(y ~ x + g, data = d, method = "MY"), "must be numeric")
})

test_that("npsfm(FLW, dist = 'gamma') refuses wrong-skew residuals", {
  skip_on_cran()
  skip_if_not_installed("np")
  set.seed(2)
  n <- 300
  x <- runif(n, 1, 3)
  ## Positively skewed composed error: a cost-type sample fitted as production.
  d <- data.frame(x = x, y = log(x) + rnorm(n, 0, 0.2) + abs(rnorm(n, 0, 0.4)))
  expect_warning(
    f <- npsfm(y ~ x, data = d, dist = "gamma", bw = 0.3),
    "do not identify a gamma"
  )
  ## Used to be sigma_u < 0 and a NEGATIVE mean correction.
  expect_true(is.na(f$theta))
  expect_true(is.na(f$sigma.u))
  expect_equal(f$mean.correction, 0)
  expect_equal(f$frontier, f$conditional.mean)
})

test_that(paste0(
  "npsfm() refuses a bad `cores` and a formula with no ",
  "covariate (#178)"
), {
  skip_if_not_installed("np")
  g <- np_data(30)
  expect_error(npsfm(y ~ x1, data = g$d, cores = 0), paste0(
    "`cores` must ",
    "be a positive whole number"
  ))
  expect_error(npsfm(y ~ 1, data = g$d), "needs at least one covariate")
})
