## Defects found by the 1.3.0 review pass (December 2026).

.rp_data <- function(n = 200, seed = 42) {
  set.seed(seed)
  x1 <- rnorm(n)
  x2 <- runif(n)
  z <- rnorm(n)
  data.frame(
    y = 1 + 0.5 * x1 + 0.5 * x2 + rnorm(n,
      sd = 0.3
    ) - abs(rnorm(n)) * exp(0.4 * z),
    ye = 1 + 0.5 * x1 + 0.5 * x2 + rnorm(n, sd = 0.3) - rexp(n) * exp(0.4 * z),
    x1 = x1, x2 = x2, z = z
  )
}

test_that("a `y ~ .` formula fits the same model as the spelled-out one", {
  d <- .rp_data()[, c("y", "x1", "x2")]
  a <- sfm(y ~ x1 + x2, data = d, model_name = "NHN")
  b <- sfm(y ~ ., data = d, model_name = "NHN")
  expect_identical(coef(a), coef(b))
  expect_equal(fitted(a), fitted(b))
})

## Brute force: integrate each observation's density, average, and invert the
## averaged CDF numerically.
.rp_brute <- function(fit, pr) {
  o <- .u_obs_spec(fit)
  pdf_i <- function(u, i) {
    if (o$family == "exponential") {
      stats::dexp(u, 1 / o$su[i])
    } else {
      stats::dnorm(u, o$mu[i], o$su[i]) / stats::pnorm(o$mu[i] / o$su[i])
    }
  }
  ii <- seq_along(o$su)
  m <- mean(vapply(ii, function(i) {
    stats::integrate(function(u) exp(-u) * pdf_i(u, i),
      0, Inf,
      rel.tol = 1e-12
    )$value
  }, 0))
  cdf <- function(q) {
    mean(vapply(ii, function(i) {
      stats::integrate(function(u) pdf_i(u, i),
        0, q,
        rel.tol = 1e-12
      )$value
    }, 0))
  }
  q <- stats::uniroot(function(q) cdf(q) - pr, c(0, 50), tol = 1e-12)$root
  s <- mean(vapply(ii, function(i) {
    stats::integrate(function(u) exp(-u) * pdf_i(u, i),
      0, q,
      rel.tol = 1e-12
    )$value
  }, 0)) / pr
  c(m, s)
}

test_that(paste0(
  "meanefficiency() handles covariate-dependent u (it used ",
  "to always error)"
), {
  d <- .rp_data(n = 60)
  fits <- list(
    suppressWarnings(sfm(y ~ x1 + x2 | z, data = d, model_name = "NHN_Z")),
    suppressWarnings(sfm(ye ~ x1 + x2 | z, data = d, model_name = "NE_Z")),
    suppressWarnings(sfm(y ~ x1 + x2, muhet = ~z, data = d, model_name = "NTN"))
  )
  for (f in fits) {
    me <- meanefficiency(f, p = c(0.5, 1))
    bf <- .rp_brute(f, 0.5)
    expect_equal(me$mean_efficiency, bf[1], tolerance = 1e-8)
    expect_equal(me$supra$mean_efficiency[1], bf[2], tolerance = 1e-7)
    expect_equal(me$supra$mean_efficiency[2], me$mean_efficiency)
  }
})

test_that("predict() on a latent class fit says why it cannot", {
  skip_on_cran()
  d <- .rp_data()
  f <- suppressWarnings(lcsfm(y ~ x1 + x2, data = d, model_name = "LCM"))
  expect_error(predict(f), "latent class")
  expect_error(fitted(f), "latent class")
})

test_that("NG and NNAK fits leak no NaN warning from the Hessian's probes", {
  skip_on_cran()
  d <- .rp_data()
  for (m in c("NG", "NNAK")) {
    msgs <- character(0)
    withCallingHandlers(sfm(y ~ x1 + x2, data = d, model_name = m),
      warning = function(w) {
        msgs <<- c(msgs, conditionMessage(w))
        invokeRestart("muffleWarning")
      }
    )
    expect_false(any(grepl("NaNs produced", msgs)), info = m)
  }
})
