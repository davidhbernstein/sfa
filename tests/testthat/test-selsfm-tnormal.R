## Issue 189, step 2: selsfm() with udist = "tnormal", Lai's (2015)
## truncated-normal inefficiency in closed form.

seltn_data <- function(n = 400, seed = 1, rho = 0.6, su = 0.8, sv = 0.4,
                       mu = 0.5, S = 1) {
  set.seed(seed)
  z1 <- rnorm(n)
  x1 <- rnorm(n)
  w <- rnorm(n)
  d <- as.numeric(0.2 + 0.8 * z1 + w > 0)
  v <- sv * (rho * w + sqrt(1 - rho^2) * rnorm(n))
  u <- mu + su * qnorm(runif(n, pnorm(-mu / su), 1))
  y <- 0.5 + 0.8 * x1 + v - S * u
  y[d == 0] <- NA
  data.frame(y = y, x1 = x1, z1 = z1, d = d)
}

## Per-observation log-likelihood by adaptive integration over u.
seltn_ref_ll <- function(fit, th) {
  e <- environment(fit$objective)
  su <- th[1]
  sv <- th[2]
  rho <- th[3]
  mu <- th[4]
  r0 <- as.numeric(e$y - e$X %*% th[-(1:4)])
  vapply(seq_along(r0), function(i) {
    f <- function(u) {
      v <- r0[i] + e$S * u
      dnorm((u - mu) / su) / (su * pnorm(mu / su)) * dnorm(v / sv) / sv *
        pnorm((rho * v / sv + e$a_i[i]) / sqrt(1 - rho^2))
    }
    log(integrate(f, 0, Inf, rel.tol = 1e-12, abs.tol = 0)$value)
  }, numeric(1))
}

test_that("udist = 'tnormal' is refused where it has no likelihood", {
  dat <- seltn_data(200)
  expect_error(
    selsfm(d ~ z1, y ~ x1, data = dat, udist = "tnormal"),
    "integration = \"closed\""
  )
  expect_error(
    selsfm(d ~ z1, y ~ x1, data = dat, model_name = "kts", udist = "tnormal"),
    "model_name = \"greene\""
  )
})

test_that(paste0(
  "the truncated-normal closed form equals the integral, and mu = 0 ",
  "is the half normal"
), {
  skip_on_cran()
  for (S in c(1, -1)) {
    dat <- seltn_data(S = S)
    f <- selsfm(
      d ~ z1, y ~ x1,
      data = dat, integration = "closed", udist = "tnormal",
      inefdec = S == 1, keep_objective = TRUE
    )
    expect_identical(
      names(f$coefficients),
      c("sigma_u", "sigma_v", "rho", "mu", "(Intercept)", "x1")
    )
    expect_identical(f$udist, "tnormal")
    th <- f$coefficients
    for (m in c(0.5, -0.7, 1.5)) {
      th2 <- th
      th2[1:4] <- c(0.8, 0.4, 0.6, m)
      expect_equal(
        f$objective(th2, per_obs = TRUE), seltn_ref_ll(f, th2),
        tolerance = 1e-10
      )
    }
    g <- selsfm(
      d ~ z1, y ~ x1,
      data = dat, integration = "closed", inefdec = S == 1,
      keep_objective = TRUE, optHessian = FALSE, maxit.bobyqa = 1,
      maxit.optim = 1
    )
    th0 <- th
    th0[["mu"]] <- 0
    expect_equal(
      f$objective(th0, per_obs = TRUE), g$objective(th0[-4], per_obs = TRUE),
      tolerance = 1e-12
    )
    expect_true(all(f$efficiency > 0 & f$efficiency <= 1))
    expect_true(all(f$exp_u_hat >= f$efficiency - 1e-12))
  }
})

test_that("the default fit and the half-normal closed form are unchanged", {
  dat <- seltn_data(200)
  a <- selsfm(d ~ z1, y ~ x1, data = dat, integration = "closed")
  b <- selsfm(
    d ~ z1, y ~ x1,
    data = dat, integration = "closed", udist = "hnormal"
  )
  expect_identical(a$coefficients, b$coefficients)
  expect_identical(a$exp_u_hat, b$exp_u_hat)
  expect_null(a$udist)
})
