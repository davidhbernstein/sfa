## Review pass e, group B: the cross-sectional core and the shared methods.

test_that("sfm() refuses a start_val of the wrong length with a message", {
  skip_on_cran()
  set.seed(1)
  d <- data.frame(x1 = rnorm(150))
  d$y <- 1 + 0.5 * d$x1 + rnorm(150, 0, 0.3) - abs(rnorm(150, 0, 0.5))
  expect_error(
    sfm(y ~ x1, data = d, model_name = "NE", start_val = c(0.3, 0.5, 1)),
    "`start_val` has length 3, but this fit has 4 parameters: sigv, sigu"
  )
  expect_error(
    sfm(y ~ x1, data = d, model_name = "NHN", start_val = c(1, 0.5, 1, 0.5, 9)),
    "`start_val` has length 5, but this fit has 4 parameters"
  )
  ## The right length still fits.
  f <- sfm(y ~ x1, data = d, model_name = "NE", start_val = c(0.3, 0.5, 1, 0.5))
  expect_length(coef(f), 4L)
})

test_that("predict(newdata) on a `y ~ .` fit takes its terms from the estimation data", {
  skip_on_cran()
  set.seed(1)
  n <- 300
  d <- data.frame(x1 = rnorm(n), f = factor(sample(c("a", "b", "c"), n, TRUE)))
  d$y <- 1 + 0.5 * d$x1 + 0.8 * (d$f == "b") + rnorm(n, 0, 0.3) -
    abs(rnorm(n, 0, 0.5))
  f_dot <- sfm(y ~ ., data = d, model_name = "NHN")
  cf <- coef(f_dot)
  ## An extra column, and a factor carrying only some of the levels: the
  ## prediction used to drop the "fb" effect from the first row.
  nd <- data.frame(x1 = c(0, 0), f = factor(c("b", "c")), id = 1:2)
  want <- cf[["(Intercept)"]] + c(cf[["fb"]], cf[["fc"]])
  expect_equal(predict(f_dot, newdata = nd), want, tolerance = 1e-10)
  expect_equal(predict(f_dot, newdata = nd[, 1:2]), want, tolerance = 1e-10)
})

test_that("residuals() on a `y ~ .` fit drops the rows the fit dropped", {
  skip_on_cran()
  set.seed(2)
  n <- 200
  d <- data.frame(x1 = rnorm(n), x2 = rnorm(n))
  d$y <- 1 + 0.5 * d$x1 + rnorm(n, 0, 0.3) - abs(rnorm(n, 0, 0.5))
  d$x1[c(4, 9)] <- NA
  f_dot <- sfm(y ~ ., data = d, model_name = "NE")
  f_exp <- sfm(y ~ x1 + x2, data = d, model_name = "NE")
  expect_equal(nobs(f_dot), n - 2L)
  r <- expect_no_warning(residuals(f_dot))
  expect_length(r, n - 2L)
  expect_equal(r, residuals(f_exp), tolerance = 1e-6)
  expect_length(predict(f_dot, type = "response"), n - 2L)
})

test_that("COLS, ACOLS and CMLE shift a cell-means frontier by E[u]", {
  skip_on_cran()
  ## `y ~ 0 + f + x1` spans the same frontier as `y ~ f + x1`; the moment
  ## estimators used to move only an "(Intercept)" column up by E[u], so the
  ## cell-means fit stayed at the OLS line (and CMLE started from there).
  set.seed(1)
  n <- 600
  d <- data.frame(x1 = rnorm(n), f = factor(sample(c("a", "b", "c"), n, TRUE)))
  u <- abs(rnorm(n, 0, 0.7))
  v <- rnorm(n, 0, 0.3)
  d$y <- 1 + 0.5 * d$x1 + 0.4 * (d$f == "b") + v - u
  d$yc <- 1 + 0.5 * d$x1 + 0.4 * (d$f == "b") + v + u
  for (est in c("cols", "acols", "cmle")) {
    for (cost in c(FALSE, TRUE)) {
      fy <- if (cost) "yc" else "y"
      a <- suppressWarnings(sfm(stats::as.formula(paste(fy, "~ f + x1")),
        data = d, model_name = "NHN", estimator = est, inefdec = !cost))
      b <- suppressWarnings(sfm(stats::as.formula(paste(fy, "~ 0 + f + x1")),
        data = d, model_name = "NHN", estimator = est, inefdec = !cost))
      tol <- if (est == "cmle") 1e-4 else 1e-8
      expect_equal(unname(fitted(b)), unname(fitted(a)), tolerance = tol,
        info = paste(est, cost))
      expect_equal(b$exp_u_hat, a$exp_u_hat, tolerance = tol,
        info = paste(est, cost))
      expect_equal(coef(b)[["sigu"]], coef(a)[["sigu"]], tolerance = tol,
        info = paste(est, cost))
    }
  }
})

test_that("score-based vcov() types give the real reason a fit has no scores", {
  skip_on_cran()
  ## vcov() swallowed estfun()'s error and always advised refitting with
  ## keep_objective = TRUE, which changes nothing for a robust or a moment fit.
  set.seed(2)
  n <- 300
  x1 <- rnorm(n)
  d <- data.frame(x1 = x1,
    y = 1 + 0.5 * x1 + rnorm(n, 0, 0.3) - abs(rnorm(n, 0, 0.6)))
  fr <- suppressWarnings(sfm(y ~ x1, data = d, model_name = "NHN",
    robust = "mlqe", keep_objective = TRUE))
  for (tp in c("bhhh", "sandwich")) {
    expect_error(vcov(fr, type = tp), "do not maximise a log-likelihood")
  }
  fc <- suppressWarnings(sfm(y ~ x1, data = d, model_name = "NHN",
    estimator = "cmle", keep_objective = TRUE))
  expect_error(vcov(fc, type = "bhhh"), "keeps no likelihood")
  expect_error(sfa:::estfun.sfareg(fc), "keeps no likelihood")
  ## The ordinary case keeps its advice.
  fm <- sfm(y ~ x1, data = d, model_name = "NHN")
  expect_error(vcov(fm, type = "bhhh"), "keep_objective = TRUE")
})
