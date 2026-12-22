## The first stage of GTRE_SEQ1/GTRE_SEQ2 with regressors that are collinear
## between firms (#236), and a zero composite variance (#216).

.seq_mundlak_data <- function(s = 1, n = 100, balanced = TRUE) {
  set.seed(s)
  t_i <- if (balanced) rep(6, n) else sample(3:8, n, replace = TRUE)
  id <- rep(seq_len(n), t_i)
  m <- length(id)
  x1 <- rnorm(m) + rnorm(n)[id]
  xb <- ave(x1, id)
  firm <- rnorm(n, 0, 0.1) - abs(rnorm(n, 0, 0.2))
  y <- 1 + 0.5 * x1 + 0.5 * xb + firm[id] +
    rnorm(m, 0, 0.05) - abs(rnorm(m, 0, 0.2))
  data.frame(name = id, year = sequence(t_i), y, x1, xb)
}

.quiet_seq <- function(...) suppressWarnings(psfm(..., individual = "name"))

test_that(".re_gls_rank() equals plm where the between design has full rank", {
  for (bal in c(TRUE, FALSE)) {
    d <- .seq_mundlak_data(balanced = bal)
    pd <- plm::pdata.frame(d, index = c("name", "year"))
    r <- plm::plm(y ~ x1, pd, effect = "individual", model = "random")
    o <- .re_gls_rank(y ~ x1, pd)
    expect_equal(o$coefficients, coef(r), tolerance = 1e-10)
    expect_equal(o$std_err, summary(r)$coefficients[, 2], tolerance = 1e-10)
    re <- plm::ranef(r)
    expect_equal(as.numeric(o$ranef[names(re)]), as.numeric(re),
      tolerance = 1e-10
    )
    expect_equal(sort(as.numeric(o$residuals)), sort(as.numeric(r$residuals)),
      tolerance = 1e-10
    )
  }
})

test_that("SEQ fits estimate firm means in the first stage", {
  d <- .seq_mundlak_data()
  pd <- plm::pdata.frame(d, index = c("name", "year"))
  full <- coef(plm::plm(y ~ x1 + xb, pd,
    effect = "individual",
    model = "random"
  ))
  for (est in c("seq1", "seq2")) {
    a <- .quiet_seq(y ~ x1, model_name = "GTRE", estimator = est, data = d)
    b <- .quiet_seq(y ~ x1 + xb, model_name = "GTRE", estimator = est, data = d)
    expect_equal(coef(b)[c("x1", "xb")], full[c("x1", "xb")], tolerance = 1e-8)
    expect_true(all(is.finite(b$std.errors[c("x1", "xb")])))
    ## The variance components move too: they come from the new residuals.
    expect_false(isTRUE(all.equal(
      a$out["sigmaSq_hr", "par"],
      b$out["sigmaSq_hr", "par"]
    )))
  }
})

test_that("SEQ fits handle an unbalanced panel, where plm stops", {
  d <- .seq_mundlak_data(s = 2, balanced = FALSE)
  w <- testthat::capture_warnings(
    f <- psfm(y ~ x1 + xb,
      model_name = "GTRE", estimator = "seq2", data = d,
      individual = "name"
    )
  )
  expect_false(any(grepl("Collinearity detected", w)))
  expect_equal(unname(coef(f)[c("x1", "xb")]), c(0.5, 0.5), tolerance = 0.15)
})

test_that("a zero between-firm variance gives zero scales and an NA share", {
  set.seed(6021001)
  n <- 100
  m <- 3 * n
  x1 <- log(2) - log(runif(m, 1, 2))
  x2 <- log(10) - log(runif(m, 1, 10))
  u <- abs(rnorm(m, 0, 0.2))
  v <- rnorm(m, 0, 0.2)
  eta <- abs(rnorm(n, 0, 0.04))
  mu <- rnorm(n, 0, 0.04)
  id <- rep(seq_len(n), each = 3)
  d <- data.frame(name = id, x1, x2)
  d$y <- 0.3 + 0.4 * x1 + 0.6 * x2 + (mu - eta)[id] + v - u
  for (est in c("seq1", "seq2")) {
    w <- testthat::capture_warnings(
      f <- psfm(y ~ x1 + x2,
        model_name = "GTRE", estimator = est, data = d,
        individual = "name"
      )
    )
    expect_true(any(grepl("gamma_hr, the inefficiency share", w)))
    expect_false(any(is.nan(f$out)))
    expect_true(is.na(f$out["gamma_hr", "par"]))
    expect_identical(unname(f$out["sigmaSq_hr", "par"]), 0)
    expect_true(is.finite(f$out["gamma_uv", "par"]))
    expect_output(print(f))
  }
  expect_identical(unname(f$other_parms[c("sigma_h", "sigma_r"), 1]), c(0, 0))
})
