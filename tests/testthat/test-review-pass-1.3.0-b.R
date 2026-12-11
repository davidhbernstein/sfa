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

.rp2_panel <- function(N = 40, T = 5) {
  set.seed(4)
  id <- rep(seq_len(N), each = T); t <- rep(seq_len(T), N)
  x <- rnorm(N * T); z <- rnorm(N * T); zi <- rep(rnorm(N), each = T)
  data.frame(id, t, x, z, zi,
    y = 1 + 0.5 * x + rnorm(N * T, sd = 0.2) - abs(rnorm(N * T, sd = 0.4)) * exp(0.3 * z))
}

test_that("psfm(\"FD\") warns when no scaling variable varies within a firm", {
  d <- .rp2_panel()
  msg <- "no scaling variable varies within"
  for (fm in list(y ~ x, y ~ x | 1, y ~ x | zi)) {
    w <- character(0)
    withCallingHandlers(psfm(fm, data = d, model_name = "FD", individual = "id", time = "t"),
      warning = function(c) { w <<- c(w, conditionMessage(c)); invokeRestart("muffleWarning") })
    expect_true(any(grepl(msg, w)), info = deparse(fm))
  }
  w <- character(0)
  withCallingHandlers(psfm(y ~ x | z, data = d, model_name = "FD", individual = "id", time = "t"),
    warning = function(c) { w <<- c(w, conditionMessage(c)); invokeRestart("muffleWarning") })
  expect_false(any(grepl(msg, w)))
})

test_that("efficiency() refuses a short newdata on a panel fit", {
  d <- .rp2_panel()
  f <- suppressWarnings(psfm(y ~ x, data = d, model_name = "TRE", individual = "id", time = "t"))
  expect_error(efficiency(f, newdata = d[1:10, ]), "estimation sample only")
})

test_that(".psfm_fill_out() withholds the SE of a coordinate on its bound (A56)", {
  H <- matrix(c(4, 1, 0, 1, 3, 0.5, 0, 0.5, 2), 3, 3)
  out <- matrix(0, 3, 3, dimnames = list(c("par", "st_err", "t-val"), c("a", "b", "c")))
  opt <- list(par = c(1e-6 + 1e-4, 0.5, 1), hessian = H)
  ## No bound given: the full inverse, as before.
  r0 <- .psfm_fill_out(out, opt, TRUE, "FD", unusable = FALSE)
  expect_equal(unname(r0$out["st_err", ]), sqrt(diag(solve(H))))
  expect_null(r0$se_at_bound)
  ## First coordinate within the stencil of its bound: NA there, the rest from
  ## the free block.
  expect_warning(r1 <- .psfm_fill_out(out, opt, TRUE, "FD", unusable = FALSE,
    lower = c(1e-6, -Inf, -Inf)), "lies on its lower bound")
  expect_true(is.na(r1$out["st_err", "a"]))
  expect_equal(unname(r1$out["st_err", c("b", "c")]), sqrt(diag(solve(H[2:3, 2:3]))))
  expect_identical(r1$se_at_bound, "a")
})

test_that("psfm(\"FD\")'s objective penalises a failed firm instead of dropping it", {
  d <- .rp2_panel()
  f <- suppressWarnings(psfm(y ~ x | z, data = d, model_name = "FD", individual = "id",
    time = "t", keep_objective = TRUE))
  p <- f$opt$par
  q <- p; q[1] <- -abs(p[1]) - 1e-3   # sig_u2 < 0: every firm's term is NaN
  expect_equal(f$objective(q), .SFA_CONSTANTS$NONFINITE_PENALTY)
  expect_true(f$objective(q) > f$objective(p))
})

test_that("psfm_bootstrap() validates BOOT and inefdec before any work", {
  d <- .rp2_panel()
  f <- suppressWarnings(psfm(y ~ x, data = d, model_name = "TRE", individual = "id"))
  expect_error(psfm_bootstrap(f, numCores = 1, BOOT = 1, individual = "id"), "at least 2")
  expect_error(psfm_bootstrap(f, numCores = 1, BOOT = 2.5, individual = "id"), "whole number")
  expect_error(psfm_bootstrap(f, numCores = 1, BOOT = 4, individual = "id", inefdec = NA), "TRUE or FALSE")
})
