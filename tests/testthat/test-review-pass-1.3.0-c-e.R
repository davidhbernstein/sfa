## Third 1.3.0 review pass, group E: formula handling, robust vcov, row
## alignment of the methods, and the diagnostic tests' orientation and scope.

.rpe_data <- function(n = 300, seed = 11) {
  set.seed(seed)
  x <- rnorm(n); w <- rnorm(n); z <- rnorm(n)
  u <- abs(rnorm(n, 0, 0.6)); v <- rnorm(n, 0, 0.3)
  data.frame(x = x, w = w, z = z, yp = 1 + 0.5 * x + v - u, yc = 1 + 0.5 * x + v + u)
}

test_that("log(y) ~ . does not put log(y) on its own right-hand side", {
  set.seed(1)
  n <- 200
  d <- data.frame(x = rnorm(n), w = rnorm(n))
  d$y <- exp(1 + 0.5 * d$x + 0.2 * d$w + rnorm(n, 0, 0.2) - abs(rnorm(n, 0, 0.4)))
  f <- sfm(log(y) ~ ., data = d, model_name = "NHN")
  g <- sfm(log(y) ~ x + w, data = d, model_name = "NHN")
  expect_equal(coef(f), coef(g))
  expect_equal(fitted(f), fitted(g))
  expect_equal(predict(f, newdata = d[1:3, c("x", "w")]), fitted(g)[1:3])
  ## The expansion is the one terms() gives, so it still excludes the response.
  expect_identical(
    sfa:::.expand_dot(log(y) ~ ., d),
    stats::formula(stats::terms(log(y) ~ ., data = d))
  )
  expect_identical(sfa:::.expand_dot(y ~ x, d), y ~ x)
  ## Another entry point through data_proc().
  z1 <- suppressWarnings(zsfm(log(y) ~ ., data = d[c("y", "x", "w")], model_name = "ZISF"))
  expect_false(any(grepl("log(y)", names(coef(z1)), fixed = TRUE)))
})

test_that("an intercept-only fit runs on one-column data", {
  set.seed(2)
  d <- data.frame(y = 1 + rnorm(200, 0, 0.3) - abs(rnorm(200, 0, 0.6)))
  f <- sfm(y ~ 1, data = d, model_name = "NHN")
  expect_true("(Intercept)" %in% names(coef(f)))
  expect_length(fitted(f), 200L)
})

test_that(".format_formula() keeps the formula's environment", {
  g <- function() {
    local_var <- 1:3
    sfa:::.format_formula(y ~ local_var | z)
  }
  f <- g()
  expect_identical(get("local_var", environment(f)), 1:3)
  expect_equal(length(Formula::Formula(f))[2], 3L)
})

test_that("ttsfm() finds a regressor defined inside the calling function", {
  skip_on_cran()
  d <- as.data.frame(data_gen_cs(N = 200, rand = 1, sig_u = 0.5, sig_v = 0.2, cons = 1,
    beta1 = 0.5, beta2 = 0.3, a = 5, mu = 0.1))
  g <- function(dd) {
    w2 <- dd$x2
    ttsfm(y_tthn ~ x1 + w2, data = dd[c("y_tthn", "x1")], model_name = "TTHN")
  }
  f <- suppressWarnings(g(d))
  expect_true("w2" %in% names(coef(f)))
})

test_that("a data column named offset is a regressor; offset() is still refused", {
  d <- .rpe_data()
  d$offset <- d$w
  f <- sfm(yp ~ x + offset, data = d, model_name = "NHN")
  expect_true("offset" %in% names(coef(f)))
  expect_error(sfm(yp ~ x + offset(z), data = d, model_name = "NHN"), "offset")
  expect_error(sfa:::.reject_offset(y ~ x + stats::offset(z), "sfm"), "offset")
  expect_null(sfa:::.reject_offset(y ~ x + offset, "sfm"))
})

test_that("psfm(seed = ) points to rand.gtre", {
  expect_error(psfm(y ~ x, data = data.frame(y = 1, x = 1), seed = 3), "rand.gtre",
    fixed = TRUE)
  expect_error(sfm(y ~ x, data = data.frame(y = 1, x = 1), seed = 3), "sim_seed",
    fixed = TRUE)
})

test_that("print() returns the fit invisibly and names the model", {
  d <- .rpe_data()
  f <- sfm(yp ~ x, data = d, model_name = "NHN")
  out <- capture.output(r <- withVisible(print(f)))
  expect_false(r$visible)
  expect_identical(r$value, f)
  expect_true(any(grepl("Model: NHN", out, fixed = TRUE)))
})

test_that("vcov() on a robust fit is the sandwich its reported SEs come from", {
  d <- .rpe_data()
  for (r in c("mlqe", "psi", "mdpd")) {
    f <- sfm(yp ~ x, data = d, model_name = "NHN", robust = r)
    V <- vcov(f)
    expect_identical(dimnames(V), list(names(coef(f)), names(coef(f))), info = r)
    expect_equal(sqrt(diag(V)), f$out[, "st_err"], tolerance = 1e-10, info = r)
    expect_equal(unname(confint(f)[, 2] - coef(f)),
      unname(stats::qnorm(0.975) * f$out[, "st_err"]), tolerance = 1e-10, info = r)
  }
  ## A robust fit saved without the sandwich falls back, with a warning.
  f$vcov_robust <- NULL
  expect_warning(V <- vcov(f), "no sandwich covariance")
  expect_equal(sqrt(diag(V)), f$std.errors, tolerance = 1e-10, ignore_attr = TRUE)
})

test_that("fitted/residuals/predict drop the rows a determinant argument dropped", {
  d <- .rpe_data()
  d$z[c(5, 17)] <- NA
  d$w[c(3, 40)] <- NA
  check <- function(f, info) {
    n <- nobs(f)
    expect_length(fitted(f), n)
    expect_length(residuals(f), n)
    expect_no_warning(r <- predict(f, type = "response"))
    expect_length(r, n)
  }
  fu <- sfm(yp ~ x, data = d, model_name = "NHN", uhet = ~z)
  expect_equal(nobs(fu), 298L)
  check(fu, "uhet")
  fv <- sfm(yp ~ x, data = d, model_name = "NHN", vhet = ~w)
  check(fv, "vhet")
  dz <- as.data.frame(data_gen_cs(N = 200, rand = 1, sig_u = 0.5, sig_v = 0.2, cons = 1,
    beta1 = 0.5, beta2 = 0.3, a = 5, mu = 0.1))
  set.seed(9)
  dz$w <- rnorm(200)
  dz$w[c(5, 6)] <- NA
  fz <- suppressWarnings(zsfm(y_zisf ~ x1 + x2, data = dz, model_name = "ZISF", vhet = ~w))
  expect_equal(nobs(fz), 198L)
  expect_length(fitted(fz), 198L)
  expect_length(residuals(fz), 198L)
})

test_that("ttsfm(vhet = ) methods drop the rows vhet dropped", {
  skip_on_cran()
  dz <- as.data.frame(data_gen_cs(N = 200, rand = 1, sig_u = 0.5, sig_v = 0.2, cons = 1,
    beta1 = 0.5, beta2 = 0.3, a = 5, mu = 0.1))
  set.seed(9)
  dz$w <- rnorm(200)
  dz$w[c(5, 6)] <- NA
  ft <- suppressWarnings(ttsfm(y_tthn ~ x1 + x2, data = dz, model_name = "TTHN", vhet = ~w))
  expect_length(fitted(ft), nobs(ft))
  expect_length(residuals(ft), nobs(ft))
})

test_that("uhet_test() refuses a heteroskedastic fit and reads scales by name", {
  d <- .rpe_data()
  fv <- sfm(yp ~ x, data = d, model_name = "NHN", vhet = ~w, keep_objective = TRUE)
  expect_error(uhet_test(fv, ~z, data = d), "homoskedastic")
  fu <- sfm(yp ~ x, data = d, model_name = "NHN", uhet = ~w, keep_objective = TRUE)
  expect_error(uhet_test(fu, ~z, data = d), "homoskedastic")
  ## A regressor named sigma is a slope, not the scale.
  d$sigma <- d$w
  fs <- sfm(yp ~ x + sigma, data = d, model_name = "NHN", keep_objective = TRUE)
  expect_true(all(is.finite(uhet_test(fs, ~z, data = d)$p.value)))
})

test_that("inefficiency_test(): no LR on robust fits, NA for NA statistics", {
  d <- .rpe_data()
  fr <- sfm(yp ~ x, data = d, model_name = "NHN", robust = "mlqe")
  expect_error(inefficiency_test(fr), "robust divergence")
  tt <- expect_no_warning(inefficiency_test(fr, test = c("wald", "m3t")))
  expect_equal(nrow(tt), 2L)
  expect_true(is.na(sfa:::.chi_bar_p(NA_real_, 1L)))
  expect_true(is.na(sfa:::.chi_bar_p(NA_real_, 2L)))
  expect_equal(sfa:::.chi_bar_p(-1, 1L), 1)
})

test_that("inefficiency_test() refuses the unweighted tests on a weighted fit", {
  d <- .rpe_data()
  set.seed(4)
  wt <- runif(nrow(d), 0.2, 3)
  fw <- sfm(yp ~ x, data = d, model_name = "NHN", weights = wt)
  expect_error(inefficiency_test(fw), "weighted fit")
  expect_error(inefficiency_test(fw, test = "m3t"), "weighted fit")
  expect_equal(nrow(inefficiency_test(fw, test = "wald")), 1L)
})

test_that("simulation_se() treats only selsfm(\"greene\") as simulated", {
  fake <- structure(list(model_name = "KTS",
    call = quote(selsfm(I ~ z, y ~ x, model_name = "kts"))), class = "sfareg")
  expect_null(sfa:::.sim_seed_arg(fake))
  expect_error(simulation_se(fake), "not estimated by simulation")
  fake$model_name <- "SEL"
  fake$call <- quote(selsfm(I ~ z, y ~ x))
  expect_identical(sfa:::.sim_seed_arg(fake), "seed")
})

test_that("skewness_decomp() decomposes v + u for a cost fit", {
  d <- .rpe_data()
  fc <- sfm(yc ~ x, data = d, model_name = "NHN", inefdec = FALSE)
  s <- skewness_decomp(fc)
  cf <- coef(fc)
  sv <- cf[["sigma"]] / sqrt(1 + cf[["lambda"]]^2)
  su <- cf[["lambda"]] * sv
  ## v + u, half-normal u: m3 = su^3 sqrt(2/pi) (4/pi - 1), mean = su sqrt(2/pi).
  expect_equal(s$total, su^3 * sqrt(2 / pi) * (4 / pi - 1), tolerance = 1e-8)
  expect_gt(s$components[["inefficiency"]], 0)
  expect_equal(s$mean, su * sqrt(2 / pi), tolerance = 1e-8)
  expect_gt(s$median, 0)
  fp <- sfm(yp ~ x, data = d, model_name = "NHN")
  expect_lt(skewness_decomp(fp)$total, 0)
})

test_that("cw_test() accepts a correctly skewed cost frontier", {
  d <- .rpe_data(n = 500)
  fc <- sfm(yc ~ x, data = d, model_name = "NHN", inefdec = FALSE)
  r <- cw_test(fc, data = d)
  expect_true(is.finite(r$statistic))
  e <- -as.numeric(d$yc - cbind(1, d$x) %*% coef(fc)[c("(Intercept)", "x")])
  expect_equal(r$statistic, cw_test(e, model_name = "NHN")$statistic, tolerance = 1e-8)
})

test_that("calibrate_c() reports the ratio actually reached", {
  msg <- NULL
  r <- withCallingHandlers(
    calibrate_c(0.3, 0.6, "mlqe", target = 100, range = c(0.01, 0.05)),
    warning = function(w) {
      msg <<- conditionMessage(w)
      invokeRestart("muffleWarning")
    }
  )
  reached <- sfa:::.weight_ratio("mlqe", 0.3, 0.6, as.numeric(r), 3)
  expect_lt(reached, 100)
  expect_match(msg, format(reached, digits = 4), fixed = TRUE)
})
