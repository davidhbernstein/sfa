## 1.3.0 review pass, group A: cost-frontier starts, the NR multistart,
## meanefficiency(), composed_cdf(), pcomposed(), efficiency(component), het
## starting values, and the COLS inadmissible cases.

rp_a_data <- function(seed) {
  set.seed(seed)
  n <- 300
  x <- runif(n)
  u <- rexp(n, 1 / 0.4)
  y <- 1 + 0.5 * x + rnorm(n, 0, 0.25) - u
  data.frame(y = y, yc = -y, x = x)
}

test_that("start_cs() mirrors its moment starts for a cost frontier", {
  d <- rp_a_data(4)
  xv <- c("(Intercept)", "x")
  for (m in c("NR", "NE", "NNAK", "TSL")) {
    p <- sfa:::start_cs(y ~ x, d, xv, 1, m, 2, FALSE, NA, NULL)$start_v
    cc <- sfa:::start_cs(yc ~ x, d, xv, 1, m, 2, FALSE, NA, NULL, inefdec_n = -1)$start_v
    k <- length(p)
    expect_equal(cc, c(p[1:(k - 2)], -p[(k - 1):k]), tolerance = 1e-10, info = m)
  }
})

test_that("a cost NR, NE and NG fit equals the mirrored production fit", {
  d <- rp_a_data(4)
  for (m in c("NR", "NE")) {
    p <- suppressWarnings(sfm(y ~ x, data = d, model_name = m))
    cc <- suppressWarnings(sfm(yc ~ x, data = d, model_name = m, inefdec = FALSE))
    expect_equal(-cc$opt$value, -p$opt$value, tolerance = 1e-6, info = m)
    expect_equal(unname(coef(cc)), unname(coef(p)) * c(1, 1, -1, -1),
      tolerance = 1e-3, info = m)
  }
  ## The reviewer's repro: the cost NR fit stopped at -214.1150.
  expect_equal(-suppressWarnings(sfm(yc ~ x, data = d, model_name = "NR",
    inefdec = FALSE))$opt$value, -204.3164, tolerance = 1e-6)
  skip_on_cran()
  p <- suppressWarnings(sfm(y ~ x, data = d, model_name = "NG"))
  cc <- suppressWarnings(sfm(yc ~ x, data = d, model_name = "NG", inefdec = FALSE))
  expect_equal(-cc$opt$value, -p$opt$value, tolerance = 1e-5)
})

test_that("NR does not adopt the sigma_v = 0 corner below an interior maximum", {
  d <- rp_a_data(7)
  f <- sfm(y ~ x, data = d, model_name = "NR")
  ## Corner -199.33; interior -197.04 from c(0.114, 1.01, 1.394, 0.611).
  expect_equal(-f$opt$value, -197.0445, tolerance = 1e-5)
  expect_gt(coef(f)[["sigv"]], 0.05)
})

test_that("meanefficiency() reads NR's sigu as sqrt(2) times the Rayleigh scale", {
  f <- structure(list(model_name = "NR",
    out = cbind(par = c(sigv = 0.3, sigu = 1, "(Intercept)" = 1))),
    class = "sfareg")
  b <- 1 / sqrt(2)
  want <- integrate(function(u) exp(-u) * (u / b^2) * exp(-u^2 / (2 * b^2)),
    0, Inf, rel.tol = 1e-12)$value
  expect_equal(meanefficiency(f)$mean_efficiency, want, tolerance = 1e-10)
  expect_equal(meanefficiency(f, use_closed_form = FALSE)$mean_efficiency, want,
    tolerance = 1e-8)
  ## E[u^2] = sigu^2, as in the NR likelihood and composed_cdf().
  qf <- sfa:::.u_spec(f)$qf
  expect_equal(integrate(function(p) qf(p)^2, 0, 1)$value, 1, tolerance = 1e-6)
})

test_that("meanefficiency() averages NG shapes under shapehet and refuses NNAK", {
  set.seed(2)
  z <- rnorm(50)
  par <- c(sigv = 0.2, sigu = 0.4, mu = 1.5, "(Intercept)" = 1, shape.z = 0.3)
  f <- structure(list(model_name = "NG", out = cbind(par = par),
    shape_spec = list(Z = cbind(z = z), delta = c(z = 0.3))), class = "sfareg")
  sh <- 1.5 * exp(0.3 * z)
  r <- meanefficiency(f, p = c(0.25, 1))
  expect_equal(r$mean_efficiency, mean((1 + 0.4)^(-sh)), tolerance = 1e-12)
  q <- uniroot(function(q) mean(pgamma(q, sh, scale = 0.4)) - 0.25, c(0, 50),
    tol = 1e-12)$root
  want <- mean(vapply(sh, function(m) integrate(function(u) exp(-u) *
    dgamma(u, m, scale = 0.4), 0, q, rel.tol = 1e-10)$value, 0)) / 0.25
  expect_equal(r$supra$mean_efficiency, c(want, r$mean_efficiency), tolerance = 1e-6)
  f$model_name <- "NNAK"
  expect_error(meanefficiency(f), "shapehet")
  expect_error(composed_cdf(f, q = 0), "covariate-dependent")
})

test_that("an NG shapehet fit stores its shape design and honours start_val", {
  skip_on_cran()
  set.seed(5)
  n <- 300
  x <- rnorm(n); k <- rnorm(n); z <- rnorm(n)
  d <- data.frame(x, k, z,
    y = 1 + 0.5 * x + 0.5 * k + rnorm(n, 0, 0.2) - rgamma(n, 2 * exp(0.4 * z), scale = 0.3))
  f <- suppressWarnings(sfm(y ~ x + k, d, model_name = "NG", shapehet = ~z))
  p <- coef(f)
  expect_equal(meanefficiency(f)$mean_efficiency,
    mean((1 + p[["sigu"]])^(-p[["mu"]] * exp(p[["shape.z"]] * z))), tolerance = 1e-10)
  g <- suppressWarnings(sfm(y ~ x + k, d, model_name = "NG", shapehet = ~z,
    start_val = unname(p)))
  expect_equal(unname(coef(g)), unname(p), tolerance = 1e-4)
  expect_error(sfm(y ~ x + k, d, model_name = "NG", shapehet = ~z,
    start_val = unname(p)[-7]), "has length 6")
})

test_that("start_val is honoured and start_from refused by the het fitter", {
  set.seed(14)
  n <- 300
  x <- runif(n); z <- rnorm(n)
  d <- data.frame(y = 1 + 0.5 * x + rnorm(n, 0, 0.3) - abs(rnorm(n, 0, 0.5)), x = x, z = z)
  expect_error(sfm(y ~ x, model_name = "NTN", muhet = ~z, data = d,
    start_val = rep(99, 17)), "must be 6 finite numbers")
  g <- sfm(y ~ x, model_name = "NHN", data = d)
  expect_error(sfm(y ~ x, model_name = "NHN", vhet = ~z, data = d, start_from = g),
    "`start_from` cannot be combined")
  a <- sfm(y ~ x, model_name = "NHN", vhet = ~z, data = d)
  b <- sfm(y ~ x, model_name = "NHN", vhet = ~z, data = d, start_val = unname(coef(a)))
  expect_equal(b$opt$value, a$opt$value, tolerance = 1e-6)
})

test_that("efficiency(component = \"persistent\") is never ignored", {
  fk <- function(...) structure(list(model_name = "GTRE", ...), class = "sfareg")
  f <- fk(U = c(0.8, 0.6), H = 0.7, u_hat = c(0.2, 0.5))
  expect_equal(efficiency(f, component = "persistent"), 0.7)
  expect_error(efficiency(f, type = "jlms", component = "persistent"),
    "Use type = \"bc\"")
  expect_error(efficiency(f, type = "mode", component = "persistent"),
    "Use type = \"bc\"")
  ne <- structure(list(model_name = "NE", u_hat = c(0.2, 0.5),
    u_posterior = list(mu_star = c(0.1, 0.2), sigma_star = 0.1)), class = "sfareg")
  for (ty in c("jlms", "mode")) {
    expect_error(efficiency(ne, type = ty, component = "persistent"),
      "stores no persistent efficiency", info = ty)
  }
})

test_that("composed_cdf() takes NHN COLS scales and refuses het fits", {
  set.seed(10)
  n <- 300
  x <- runif(n)
  d <- data.frame(y = 1 + 0.5 * x + rnorm(n, 0, 0.3) - abs(rnorm(n, 0, 0.5)),
    x = x, z = rnorm(n))
  f <- sfm(y ~ x, model_name = "NHN", estimator = "cols", data = d)
  p <- coef(f)
  e <- d$y - p[["(Intercept)"]] - p[["x"]] * d$x
  expect_equal(composed_cdf(f, data = d),
    pcomposed(e, p[["sigu"]], p[["sigv"]]), tolerance = 1e-8)
  h <- sfm(y ~ x, model_name = "NHN", uhet = ~z, data = d)
  expect_error(composed_cdf(h, data = d), "not supported for covariate-dependent")
})

test_that("pcomposed() and pcomposed_model() return NA for NA quantiles", {
  expect_identical(is.na(pcomposed(c(NA, 0, NaN), 1, 1)), c(TRUE, FALSE, TRUE))
  expect_true(is.na(pcomposed(NA_real_, 1, 1, method = "simulate", R = 1e4, seed = 1)))
  expect_identical(is.na(pcomposed_model(c(NA, 0, NaN), "NE", c(sigv = 1, sigu = 1))),
    c(TRUE, FALSE, TRUE))
  expect_true(is.na(pcomposed_model(NA_real_, "THT", c(sigu = 1, sigv = 1, a = 5))))
})

test_that("the NHN_Z z design keeps the formula's names", {
  set.seed(26)
  n <- 300
  x <- runif(n); k <- sample(1:3, n, TRUE)
  d <- data.frame(y = 1 + 0.5 * x + rnorm(n, 0, 0.3) - abs(rnorm(n, 0, exp(-0.9 + 0.3 * k))),
    x = x, k = k)
  a <- sfm(y ~ x | I(k^2), model_name = "NHN_Z", data = d)
  expect_true("I(k^2)" %in% colnames(a$z_spec$Z))
  expect_true("I(k^2)" %in% names(a$z_spec$delta))
})

test_that("COLS flags the inadmissible cases instead of reporting placeholders", {
  set.seed(1)
  n <- 400
  x <- runif(n)
  ## Negative skew but negative excess kurtosis: no gamma solution.
  d <- data.frame(y = 1 + 0.5 * x + rnorm(n, 0, 0.01) - 2 * rbeta(n, 1, 2), x = x)
  expect_warning(f <- sfm(y ~ x, model_name = "NG", estimator = "cols", data = d),
    "excess fourth moment")
  expect_true(is.na(coef(f)[["mu"]]))
  expect_equal(coef(f)[["sigu"]], 0)
  expect_false(f$wrong_skew)
  expect_true(f$moments_inadmissible)
  ## Type II: the implied Var(u) exceeds m2.
  d$y <- 1 + 0.5 * x + rnorm(n, 0, 0.02) - rexp(n, 1 / 0.5)
  expect_warning(g <- sfm(y ~ x, model_name = "NHN", estimator = "cols", data = d),
    "Type II")
  expect_false(g$wrong_skew)
  expect_true(g$moments_inadmissible)
  ## The ordinary case is not flagged.
  d$y <- 1 + 0.5 * x + rnorm(n, 0, 0.3) - abs(rnorm(n, 0, 0.5))
  h <- sfm(y ~ x, model_name = "NHN", estimator = "cols", data = d)
  expect_false(h$moments_inadmissible)
  expect_true(all(is.finite(h$std.errors)))
})
