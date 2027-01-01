## selsfm(integration = "closed"): Greene's (2010) likelihood in closed
## skew-normal form.

sel_data <- function(n = 300, seed = 1, rho = 0.6, su = 1, sv = 0.5, S = 1) {
  set.seed(seed)
  z1 <- rnorm(n)
  x1 <- rnorm(n)
  w <- rnorm(n)
  d <- as.numeric(0.2 + 0.8 * z1 + w > 0)
  v <- sv * (rho * w + sqrt(1 - rho^2) * rnorm(n))
  y <- 0.5 + 0.8 * x1 + v - S * su * abs(rnorm(n))
  y[d == 0] <- NA
  data.frame(y = y, x1 = x1, z1 = z1, d = d)
}

## Per-observation log-likelihood by adaptive integration over u.
sel_ref_ll <- function(fit, th) {
  e <- environment(fit$objective)
  su <- th[1]
  sv <- th[2]
  rho <- th[3]
  r0 <- as.numeric(e$y - e$X %*% th[-(1:3)])
  vapply(seq_along(r0), function(i) {
    f <- function(u) {
      v <- r0[i] + e$S * u
      2 / su * dnorm(u / su) * dnorm(v / sv) / sv *
        pnorm((rho * v / sv + e$a_i[i]) / sqrt(1 - rho^2))
    }
    log(integrate(f, 0, Inf, rel.tol = 1e-12, abs.tol = 0)$value)
  }, numeric(1))
}

test_that(paste0(
  "the bivariate normal CDF matches mvtnorm, and its tail ",
  "stays finite"
), {
  g <- expand.grid(h = seq(-5, 5, 1.25), k = seq(-5, 5, 1.25))
  for (r in c(-0.99, -0.6, -0.1, 0, 0.4, 0.8, 0.95)) {
    ref <- mapply(function(h, k) {
      mvtnorm::pmvnorm(
        upper = c(h, k), corr = matrix(c(1, r, r, 1), 2),
        algorithm = mvtnorm::TVPACK(abseps = 1e-14)
      )
    }, g$h, g$k)
    mine <- exp(sfa:::.log_pbvn(g$h, g$k, r))
    expect_lt(max(abs(mine - ref)), 1e-12)
  }
  lt <- sfa:::.log_pbvn(c(-30, -40, -12), c(-30, 5, -12), -0.7)
  expect_true(all(is.finite(lt)))
  expect_equal(sfa:::.log_pbvn(-40, 5, 0), pnorm(-40, log.p = TRUE) + pnorm(5,
    log.p = TRUE
  ),
  tolerance = 1e-10
  )
})

test_that("the closed form equals the integral it replaces", {
  skip_on_cran()
  for (S in c(1, -1)) {
    dat <- sel_data(S = S)
    f <- selsfm(d ~ z1, y ~ x1,
      data = dat, integration = "closed",
      inefdec = S == 1, keep_objective = TRUE
    )
    th <- f$coefficients
    ll <- f$objective(th, per_obs = TRUE)
    expect_equal(ll, sel_ref_ll(f, th), tolerance = 1e-10)
    expect_equal(-f$opt$value, sum(ll), tolerance = 1e-10)
  }
})

test_that(paste0(
  "with rho = 0 it is the normal-half normal density times ",
  "the probit"
), {
  dat <- sel_data()
  f <- suppressWarnings(selsfm(d ~ z1, y ~ x1,
    data = dat, integration = "closed",
    keep_objective = TRUE, optHessian = FALSE, maxit.bobyqa = 1, maxit.optim = 1
  ))
  e <- environment(f$objective)
  th <- c(0.9, 0.4, 0, 0.5, 0.8)
  r0 <- as.numeric(e$y - e$X %*% th[4:5])
  s <- sqrt(th[1]^2 + th[2]^2)
  als <- log(2 / s) + dnorm(r0 / s, log = TRUE) + pnorm(-r0 * th[1] / th[2] / s,
    log.p = TRUE
  )
  expect_equal(f$objective(th, per_obs = TRUE), als + pnorm(e$a_i,
    log.p = TRUE
  ),
  tolerance = 1e-12
  )
})

test_that(paste0(
  "the closed form agrees with the simulated likelihood to ",
  "Monte Carlo error"
), {
  skip_on_cran()
  dat <- sel_data()
  fc <- selsfm(d ~ z1, y ~ x1,
    data = dat, integration = "closed",
    keep_objective = TRUE
  )
  fs <- suppressWarnings(selsfm(d ~ z1, y ~ x1,
    data = dat, Nsim = 20000, seed = 1,
    keep_objective = TRUE, optHessian = FALSE, maxit.bobyqa = 1, maxit.optim = 1
  ))
  th <- fc$coefficients
  ls <- fs$objective(th, per_obs = TRUE)
  lc <- fc$objective(th, per_obs = TRUE)
  expect_lt(abs(sum(ls) - sum(lc)), 0.05)
  expect_lt(mean(abs(ls - lc)), 1e-3)
})

test_that("a closed-form fit records itself and refuses what it does not use", {
  skip_on_cran()
  dat <- sel_data()
  f <- selsfm(d ~ z1, y ~ x1, data = dat, integration = "closed")
  expect_identical(f$integration, "closed")
  expect_true(is.na(f$Nsim))
  expect_true(all(is.finite(f$coefficients)))
  expect_true(all(f$efficiency > 0 & f$efficiency <= 1))
  expect_error(simulation_se(f, K = 2, quiet = TRUE), paste0(
    "not estimated ",
    "by simulation"
  ))
  expect_error(
    selsfm(d ~ z1, y ~ x1, data = dat, integration = "closed", Nsim = 500),
    "`Nsim` does nothing"
  )
  expect_error(
    selsfm(d ~ z1, y ~ x1, data = dat, integration = "closed", seed = 1),
    "`seed` does nothing"
  )
  expect_error(
    selsfm(d ~ z1, y ~ x1,
      data = dat, integration = "closed",
      model_name = "kts"
    ),
    "greene"
  )
  g <- selsfm(d ~ z1, y ~ x1, data = dat, Nsim = 200, seed = 1)
  expect_null(g$integration)
})
