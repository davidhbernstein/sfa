## Second 1.3.0 review pass: moment-based fits, npsfm efficiency, messages.

.rp2_data <- function(n = 400) {
  set.seed(3)
  x1 <- rnorm(n); x2 <- runif(n)
  data.frame(y = 1 + 0.5 * x1 + 0.5 * x2 + rnorm(n, sd = 0.3) - abs(rnorm(n)), x1, x2)
}

test_that("COLS, ACOLS and CMLE fits answer every truncated-normal predictor", {
  d <- .rp2_data()
  for (m in c("NHN", "NE")) for (e in c("cols", "acols", "cmle")) {
    if (m == "NE" && e == "cmle") next
    f <- suppressWarnings(sfm(y ~ x1 + x2, data = d, model_name = m, estimator = e))
    post <- f$u_posterior
    expect_false(is.null(post), info = paste(m, e))
    ## The stored Battese-Coelli score is the one this posterior implies.
    expect_equal(f$exp_u_hat, .te_battese_coelli(post$mu_star, post$sigma_star),
      tolerance = 1e-12, info = paste(m, e))
    expect_equal(efficiency(f, "jlms"), exp(-.jlms_u(post$mu_star, post$sigma_star)),
      tolerance = 1e-12, info = paste(m, e))
    expect_equal(efficiency(f, "mode"), exp(-pmax(post$mu_star, 0)),
      tolerance = 1e-12, info = paste(m, e))
    ci <- efficiency_ci(f)
    expect_true(all(ci$te_lower <= f$exp_u_hat & f$exp_u_hat <= ci$te_upper), info = paste(m, e))
  }
})

test_that("the NHN COLS posterior is the textbook one at the moment estimates", {
  d <- .rp2_data()
  f <- sfm(y ~ x1 + x2, data = d, model_name = "NHN", estimator = "cols")
  su <- f$out["sigu", "par"]; sv <- f$out["sigv", "par"]
  e <- unname(d$y - drop(model.matrix(~ x1 + x2, d) %*% f$out[c("(Intercept)", "x1", "x2"), "par"]))
  expect_equal(f$u_posterior$mu_star, -e * su^2 / (su^2 + sv^2), tolerance = 1e-8)
  expect_equal(unique(f$u_posterior$sigma_star), su * sv / sqrt(su^2 + sv^2), tolerance = 1e-12)
})

test_that("logLik() and TIC() name the estimator that has no likelihood", {
  d <- .rp2_data()
  f <- sfm(y ~ x1 + x2, data = d, model_name = "NHN", estimator = "cols")
  expect_warning(logLik(f), "estimator = \"cols\"")
  expect_error(TIC(f), "estimator = \"cols\"")
  expect_no_warning(try(TIC(f), silent = TRUE))
  g <- sfm(y ~ x1 + x2, data = d, model_name = "NHN", estimator = "cmle")
  expect_error(TIC(g), "cmle")
})

test_that("efficiency() and plot() work on an npsfm fit", {
  set.seed(5); n <- 200
  x <- runif(n, 1, 5)
  d <- data.frame(y = log(x) + rnorm(n, sd = 0.1) - abs(rnorm(n, sd = 0.3)), x = x)
  f <- suppressWarnings(npsfm(y ~ x, data = d))
  skip_if(is.null(f$exp_u_hat), "this npsfm model stores no efficiency scores")
  expect_equal(efficiency(f), f$exp_u_hat)
  expect_error(efficiency(f, "mode"), "mode")
  pdf(NULL); on.exit(dev.off())
  expect_no_error(plot(f))
})

test_that("efficiency() refuses a newdata that is not the estimation sample", {
  d <- .rp2_data()
  f <- sfm(y ~ x1 + x2, data = d, model_name = "NHN")
  expect_error(efficiency(f, newdata = d[1:10, ]), "estimation sample only")
  expect_equal(efficiency(f, newdata = d), efficiency(f))
})
