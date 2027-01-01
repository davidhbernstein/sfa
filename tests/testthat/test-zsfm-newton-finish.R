## zsfm("ZISF_Z") on the panel89 help-page example could stop 30 log-likelihood
## units below its maximum with no warning (#322). On some R builds optim()
## reported convergence partway up a narrow ridge in the regime link, and the
## nlminb() polish gained 0.006 in 600 iterations. Newton steps finish it.

## A curved valley: nearly flat along b = a^2, steep across. Minimum (1, 1).
ridge <- function(p) 100 * (p[2] - p[1]^2)^2 + (1 - p[1])^2

as_opt <- function(fn, p) {
  list(
    par = p, value = fn(p), hessian = stats::optimHess(p, fn),
    convergence = 0L, message = ""
  )
}

test_that(".newton_finish() climbs a ridge and leaves a maximum alone", {
  lower <- c(-Inf, -Inf)
  r <- sfa:::.newton_finish(ridge, as_opt(ridge, c(-1.2, 1)), lower)
  ## The stop is on the objective, so the flat direction is known less well.
  expect_equal(r$opt$par, c(1, 1), tolerance = 0.02)
  expect_lt(r$opt$value, 1e-4)
  expect_lt(r$info$decrement, 1e-4)
  expect_equal(r$info$status, "maximum")
  expect_equal(r$opt$convergence, 0L)
  expect_equal(r$info$gain, ridge(c(-1.2, 1)) - r$opt$value)

  again <- sfa:::.newton_finish(ridge, r$opt, lower)
  expect_identical(again$opt, r$opt)
  expect_equal(again$info$gain, 0)
})

test_that(".newton_finish() reports a climb that runs out of steps", {
  r <- sfa:::.newton_finish(ridge, as_opt(ridge, c(-1.2, 1)), c(-Inf, -Inf),
    maxit = 1L
  )
  expect_gt(r$info$gain, 0)
  expect_gt(r$info$decrement, 1e-4)
  expect_equal(r$opt$convergence, 1L)
  expect_equal(r$info$status, "short")
})

test_that(".newton_finish() does not move a fit for a negligible gain", {
  ## The first decrement is above `tol` because the Hessian is understated.
  ## Moving for a gain like this one cost a fit its standard errors.
  fn <- function(p) sum((p - 1)^2)
  o <- list(
    par = c(1, 1 + 5e-3), value = 2.5e-5, hessian = diag(0.1, 2),
    convergence = 0L, message = ""
  )
  r <- sfa:::.newton_finish(fn, o, c(-Inf, -Inf))
  expect_identical(r$opt, o)
  expect_equal(r$info$gain, 0)
  expect_equal(r$info$status, "maximum")
})

test_that("a separated regime link keeps its fit and is not called short", {
  skip_on_cran()
  ## The link runs off to -1e5, where the likelihood is flat.
  set.seed(3)
  n <- 400
  x <- rnorm(n)
  z <- rnorm(n, 3.8)
  zv <- rnorm(n)
  u <- abs(rnorm(n, 0, 0.3)) * (runif(n) > plogis(-20 + 5 * z))
  d <- data.frame(y = 1 + 0.5 * x + rnorm(n, 0, 0.2) * exp(0.2 * zv) - u, x, z)
  ## Whether the Hessian there is positive definite is down to rounding, so the
  ## existing standard-error warning can come or go between platforms. What must
  ## hold everywhere: no "not a maximum" warning, and a fit that gains nothing
  ## is returned as it came in.
  finish <- sfa:::.newton_finish
  seen <- NULL
  testthat::local_mocked_bindings(
    .newton_finish = function(fn, opt, lower, ...) {
      r <- finish(fn, opt, lower, ...)
      seen <<- list(before = opt, after = r$opt, gain = r$info$gain)
      r
    },
    .package = "sfa"
  )
  w <- testthat::capture_warnings(
    f <- zsfm(y ~ x | z, model_name = "ZISF_Z", data = d, logit = FALSE)
  )
  expect_false(any(grepl("stopped at a point that is not a maximum", w)))
  expect_false(identical(f$stationarity$status, "short"))
  expect_equal(as.numeric(logLik(f)), -28.0748, tolerance = 1e-5)
  expect_true(seen$gain > 1e-4 || identical(seen$before, seen$after))
})

test_that(".newton_finish() climbs a slope with no curvature", {
  ## The Newton step is about 1e9 long here; 20 halvings left it 0.5 short and
  ## called the fit flat.
  fn <- function(p) (p[1] - 1)^2 - 0.1 * p[2] + 1e-4 * p[2]^4
  best <- (0.1 / 4e-4)^(1 / 3)
  r <- sfa:::.newton_finish(fn, as_opt(fn, c(0, 0)), c(-Inf, -Inf))
  expect_equal(r$info$status, "maximum")
  expect_equal(r$opt$value, fn(c(1, best)), tolerance = 1e-3)
})

test_that(".newton_finish() respects a lower bound", {
  fn <- function(p) (p[1] + 1)^2 + (p[2] - 3)^2
  r <- sfa:::.newton_finish(fn, as_opt(fn, c(0.5, 0)), c(0, -Inf))
  expect_gte(r$opt$par[1], 0)
  expect_equal(r$opt$par[2], 3, tolerance = 1e-3)
})

test_that(".newton_finish() does not move to a point it cannot differentiate", {
  fn <- function(p) if (p[1] > 0.5) NaN else (p[1] - 1)^2
  o <- list(
    par = 0, value = 1, hessian = matrix(2), convergence = 0L, message = ""
  )
  r <- sfa:::.newton_finish(fn, o, -Inf)
  expect_lte(r$opt$par, 0.5)
  expect_true(is.finite(r$opt$value))
  expect_gt(r$info$decrement, 1e-4)
})

test_that("zsfm() warns when the fit it returns is not a maximum", {
  skip_on_cran()
  set.seed(1)
  n <- 300
  x <- rnorm(n)
  u <- abs(rnorm(n)) * (runif(n) > 0.4)
  d <- data.frame(y = 1 + 0.5 * x + rnorm(n, 0, 0.3) - u, x = x)
  f <- zsfm(y ~ x, model_name = "ZISF", data = d)
  expect_lt(f$stationarity$decrement, 1e-4)
  testthat::local_mocked_bindings(
    .newton_finish = function(fn, opt, lower, ...) {
      list(opt = opt, info = list(
        status = "short", gain = 0, decrement = 17.8
      ))
    },
    .package = "sfa"
  )
  expect_warning(
    g <- zsfm(y ~ x, model_name = "ZISF", data = d),
    "not a maximum"
  )
  expect_equal(g$stationarity$decrement, 17.8)
})

test_that("the panel89 example reaches its maximum from along the ridge", {
  skip_on_cran()
  data(panel89, package = "sfa", envir = environment())
  set.seed(42)
  f <- zsfm(
    y ~ q1 + q2 + q3 + q4 + q5 + w1 + w2 + w3 + w4 | z,
    model_name = "ZISF_Z", data = panel89, logit = TRUE, keep_objective = TRUE
  )
  expect_equal(as.numeric(logLik(f)), 878.7053, tolerance = 1e-6)
  expect_lt(f$stationarity$decrement, 1e-4)

  ## The regime link where R 4.3.3 on Linux stopped.
  p <- f$opt$par
  k <- length(p)
  p[c(k - 1, k)] <- c(-11.708, 2.909)
  r <- sfa:::.newton_finish(
    f$objective, as_opt(f$objective, p),
    c(rep(1e-8, 2), rep(-Inf, k - 2))
  )
  expect_gt(r$info$gain, 1)
  expect_equal(-r$opt$value, 878.7053, tolerance = 1e-6)
})
