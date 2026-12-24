## vcov() on an esfm() fit fell back to diag(SE^2): esfm() computed the
## Hessian for its standard errors but did not keep it, so every covariance
## came out 0 (#258).

test_that("vcov() on an esfm() fit carries the covariances", {
  set.seed(11)
  n <- 300
  d <- data.frame(x1 = rnorm(n), x2 = rnorm(n))
  d$y <- 1 + 0.5 * d$x1 + 0.3 * d$x2 + rnorm(n, 0, 0.3) -
    abs(rnorm(n, 0, 0.6))
  f <- suppressWarnings(esfm(y ~ x1 + x2, data = d))
  p <- coef(f)
  expect_gt(p[["gamma"]], 0)
  ## With gamma > 0 the half-normal density is the normal-half-normal one with
  ## sigma_u = gamma, so the covariance can be checked independently.
  nll <- function(th) {
    w <- d$y - th[3] - th[4] * d$x1 - th[5] * d$x2
    s <- sqrt(th[1]^2 + th[2]^2)
    -sum(log(2) - log(s) + dnorm(w / s, log = TRUE) +
      pnorm(-(w / s) * (th[1] / th[2]), log.p = TRUE))
  }
  want <- solve(numDeriv::hessian(nll, unname(p)))
  V <- vcov(f)
  expect_equal(unname(V), want, tolerance = 1e-4)
  expect_equal(sqrt(diag(V)), f$std.errors, ignore_attr = TRUE)
  expect_gt(abs(stats::cov2cor(V)["gamma", "(Intercept)"]), 0.5)
})

test_that("a fit with only standard errors warns of its zero covariances", {
  set.seed(3)
  d <- expand.grid(year = 1:5, id = 1:20)
  d$x1 <- rnorm(nrow(d))
  d$x2 <- rnorm(nrow(d))
  d$y <- 1 + 0.5 * d$x1 + 0.3 * d$x2 + rnorm(nrow(d), 0, 0.2) -
    abs(rnorm(20, 0, 0.4))[d$id]
  f <- suppressWarnings(
    psfm(y ~ x1 + x2,
      model_name = "CSS", data = d, individual = "id",
      time = "year"
    )
  )
  expect_warning(V <- vcov(f), "diagonal matrix")
  expect_equal(sqrt(diag(V)), f$std.errors, ignore_attr = TRUE)
})
