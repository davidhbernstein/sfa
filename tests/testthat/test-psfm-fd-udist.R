## #185: psfm("FD", fd_udist =) with half-normal, exponential and gamma u*.

.fd_ud_data <- function(N = 40, T = 5, fd_udist = "hnormal", seed = 3) {
  set.seed(seed)
  id <- rep(seq_len(N), each = T)
  alpha <- rnorm(N)
  x <- 0.5 * alpha[id] + rnorm(N * T)
  z <- rnorm(N * T)
  us <- switch(fd_udist, hnormal = abs(rnorm(N)), exponential = rexp(N),
    gamma = rgamma(N, shape = 2, scale = 0.5))
  y <- 0.5 * x + alpha[id] + rnorm(N * T, 0, 0.3) - exp(0.5 * z) * us[id]
  data.frame(id = id, yr = rep(seq_len(T), N), y = y, x = x, z = z)
}

test_that("fd_udist is refused outside FD, and lognormal is refused", {
  d <- .fd_ud_data()
  expect_error(psfm(y ~ x, model_name = "TRE", data = d, individual = "id",
    time = "yr", fd_udist = "hnormal"), "for model_name = \"FD\" only")
  expect_error(psfm(y ~ x | z, model_name = "FD", data = d, individual = "id",
    time = "yr", fd_udist = "lognormal"), "is not available")
  expect_error(psfm(y ~ x | z, model_name = "FD", data = d, individual = "id",
    time = "yr", fd_udist = "weibull"), "should be one of")
})

test_that("the closed forms match numerical integration over u*", {
  num <- function(fd_udist, a, c, s2) {
    lf <- if (fd_udist == "hnormal") function(u) log(2) + dnorm(u, 0, sqrt(s2), log = TRUE) else
      function(u) dexp(u, 1 / sqrt(s2), log = TRUE)
    aa <- a + (fd_udist == "hnormal") / s2
    m <- max(0, -(c + (fd_udist == "exponential") / sqrt(s2)) / aa)
    lg <- function(u) -c * u - a * u^2 / 2 + lf(u)
    M <- lg(m)
    f <- function(u) exp(lg(u) - M)
    w <- 1 / sqrt(aa)
    log(integrate(f, 0, max(m, 1e-12), rel.tol = 1e-12)$value +
      integrate(f, m, m + 60 * w, rel.tol = 1e-12)$value) + M
  }
  for (ud in c("hnormal", "exponential")) for (a in c(0.05, 1, 20)) for (c in c(-8, -1, 0, 3)) {
    for (s2 in c(0.01, 1, 9)) {
      expect_lt(abs(sfa:::.fd_u_term(ud, a, c, s2) - num(ud, a, c, s2)), 1e-9)
    }
  }
  ## The far tail stays finite, and a = 0 (h constant within the firm) gives the prior's mass.
  expect_true(is.finite(sfa:::.fd_u_term("exponential", 1e-3, 0, 1e-6)))
  expect_identical(sfa:::.fd_u_term("exponential", 0, 0, 4), 0)
})

test_that("fd_udist = 'hnormal' is the truncated normal at mu = 0, without the mu row", {
  skip_on_cran()
  d <- .fd_ud_data()
  f <- suppressWarnings(psfm(y ~ x | z, model_name = "FD", data = d, individual = "id",
    time = "yr", fd_udist = "hnormal", keep_objective = TRUE))
  expect_identical(rownames(f$out), c("sig_u2", "sig_v2", "x", "z"))
  expect_identical(f$fd_udist, "hnormal")
  g <- suppressWarnings(psfm(y ~ x | z, model_name = "FD", data = d, individual = "id",
    time = "yr", keep_objective = TRUE))
  expect_null(g$fd_udist)
  p <- f$opt$par
  expect_equal(f$objective(p, per_obs = TRUE),
    g$objective(append(p, 0, after = 2L), per_obs = TRUE), tolerance = 1e-10)
  expect_true(all(f$exp_u_hat > 0 & f$exp_u_hat < 1))
  expect_true(all(is.finite(vcov(f, type = "bhhh"))))
})

test_that("fd_udist = 'exponential' fits, predicts, and works with multistart", {
  skip_on_cran()
  d <- .fd_ud_data(fd_udist = "exponential")
  f <- suppressWarnings(psfm(y ~ x | z, model_name = "FD", data = d, individual = "id",
    time = "yr", fd_udist = "exponential", multistart = 1))
  expect_identical(rownames(f$out), c("sig_u2", "sig_v2", "x", "z"))
  expect_identical(f$fd_udist, "exponential")
  expect_true(all(is.finite(coef(f))))
  expect_true(all(f$u_hat >= 0))
  expect_true(all(f$exp_u_hat > 0 & f$exp_u_hat < 1))
  expect_identical(nrow(f$multistart$starts), 2L)
  expect_false(any(f$multistart$start_points[, 1] <= 0))
})

test_that("the gamma integral matches numerical integration, and k = 1 is the exponential", {
  num <- function(a, b, k) {
    y <- if (b >= 0) 2 * k / (b + sqrt(b^2 + 4 * a * k)) else (sqrt(b^2 + 4 * a * k) - b) / (2 * a)
    M <- (k - 1) * log(y) - b * y - a * y^2 / 2
    f <- function(u) exp((k - 1) * log(u) - b * u - a * u^2 / 2 - M)
    log(integrate(f, 0, y, rel.tol = 1e-13, subdivisions = 5000L)$value +
      integrate(f, y, Inf, rel.tol = 1e-13, subdivisions = 5000L)$value) + M
  }
  for (a in c(1e-3, 0.5, 40)) for (b in c(-5, -0.5, 0, 2)) for (k in c(0.3, 1, 2.5, 8)) {
    expect_lt(abs(sfa:::.fd_log_gamma_int(a, b, k) - num(a, b, k)), 1e-8)
  }
  expect_equal(sfa:::.fd_log_gamma_int(0, 2, 1.5), lgamma(1.5) - 1.5 * log(2), tolerance = 1e-10)
  for (c in c(-3, 0, 2)) {
    expect_lt(abs(sfa:::.fd_u_term("gamma", 0.7, c, 2.25, 1) -
      sfa:::.fd_u_term("exponential", 0.7, c, 2.25)), 1e-9)
  }
})

test_that("fd_udist = 'gamma' recovers its shape and puts it after the scaling coefficients", {
  skip_on_cran()
  d <- .fd_ud_data(N = 150, fd_udist = "gamma", seed = 5)
  f <- suppressWarnings(psfm(y ~ x | z, model_name = "FD", data = d, individual = "id",
    time = "yr", fd_udist = "gamma", keep_objective = TRUE))
  expect_identical(rownames(f$out), c("sig_u2", "sig_v2", "x", "z", "shape"))
  expect_identical(f$fd_udist, "gamma")
  expect_true(abs(log(f$out["shape", "par"] / 2)) < 3 * f$out["shape", "st_err"] / 2)
  expect_true(all(f$u_hat >= 0))
  expect_true(all(f$exp_u_hat > 0 & f$exp_u_hat < 1))
  ## At shape 1 the gamma likelihood is the exponential one.
  e <- suppressWarnings(psfm(y ~ x | z, model_name = "FD", data = d, individual = "id",
    time = "yr", fd_udist = "exponential", keep_objective = TRUE))
  p <- e$opt$par
  expect_equal(f$objective(c(p, 1), per_obs = TRUE), e$objective(p, per_obs = TRUE),
    tolerance = 1e-8)
  expect_lte(f$opt$value, e$opt$value + 1e-6)
})
