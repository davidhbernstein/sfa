## #190. L-BFGS-B's code 52 (ABNORMAL_TERMINATION_IN_LNSRCH) came and went
## across CI platforms at one and the same TTHN optimum, and with it the
## convergence warning. The warning now asks whether the point is stationary.

.q190 <- function(A, b) {
  force(A)
  force(b)
  function(p, per_obs = FALSE) 0.5 * sum(p * (A %*% p)) - sum(b * p) + 100
}
.A190 <- matrix(c(4, 1, 0, 1, 3, 0.5, 0, 0.5, 2), 3, 3)
.b190 <- c(1, -2, 0.5)
.p190 <- solve(.A190, .b190)

test_that(".tt_stationary() accepts a minimum and refuses a point beside it", {
  fn <- .q190(.A190, .b190)
  expect_true(sfa:::.tt_stationary(fn, .p190, .A190, fn(.p190)))
  p <- .p190 + c(1e-2, 0, 0)
  expect_false(sfa:::.tt_stationary(fn, p, .A190, fn(p)))
})

test_that(".tt_stationary() says no when it cannot tell", {
  fn <- .q190(.A190, .b190)
  v <- fn(.p190)
  expect_false(sfa:::.tt_stationary(fn, .p190, -.A190, v))
  expect_false(sfa:::.tt_stationary(fn, .p190, .A190 * NA, v))
  expect_false(sfa:::.tt_stationary(fn, .p190, NULL, v))
  expect_false(sfa:::.tt_stationary(fn, .p190, .A190[1:2, 1:2], v))
  expect_false(sfa:::.tt_stationary(function(p) NA_real_, .p190, .A190, v))
})

test_that("codes 51 and 52 warn only away from a stationary point", {
  fn <- .q190(.A190, .b190)
  opt <- function(p, code) {
    list(
      par = p, value = fn(p), convergence = code,
      message = "ERROR: ABNORMAL_TERMINATION_IN_LNSRCH", hessian = .A190
    )
  }
  for (code in c(51L, 52L)) {
    expect_silent(sfa:::.tt_warn_convergence(
      opt(.p190, code), TRUE, "TTHN",
      fn
    ))
    expect_warning(
      sfa:::.tt_warn_convergence(
        opt(.p190 + c(0, 0.05, 0), code), TRUE, "TTHN",
        fn
      ),
      "non-zero convergence code"
    )
  }
  ## Other codes, and calls without an objective, warn as before.
  expect_warning(
    sfa:::.tt_warn_convergence(opt(.p190, 1L), TRUE, "TTHN", fn),
    "non-zero convergence code"
  )
  expect_warning(
    sfa:::.tt_warn_convergence(opt(.p190, 52L), TRUE, "TTHN"),
    "non-zero convergence code"
  )
  expect_silent(sfa:::.tt_warn_convergence(
    opt(.p190 + 1, 52L), FALSE, "TTHN",
    fn
  ))
})

## The invariant: a last-bit change to the data, as between platforms, leaves
## the same optimum and the same warnings.
test_that("a TTHN fit is the same optimum under a last-bit perturbation", {
  skip_on_cran()
  d <- data_gen_cs(
    N = 120, rand = 42, sig_u = 0.5, sig_v = 0.2, cons = 5,
    beta1 = 1.5, beta2 = 2.0, a = 5, mu = 0.1
  )
  d2 <- d
  d2$y_tthn <- d$y_tthn * (1 + 4 * .Machine$double.eps)
  fit <- function(dd) {
    w <- character()
    f <- withCallingHandlers(
      ttsfm(y_tthn ~ x1 + x2, model_name = "TTHN", data = dd),
      warning = function(x) {
        w <<- c(w, conditionMessage(x))
        invokeRestart("muffleWarning")
      }
    )
    list(f = f, w = w)
  }
  a <- fit(d)
  b <- fit(d2)
  expect_equal(a$f$opt$value, b$f$opt$value, tolerance = 1e-7)
  expect_equal(unname(coef(a$f)), unname(coef(b$f)), tolerance = 1e-3)
  expect_identical(
    any(grepl("non-zero convergence code", a$w)),
    any(grepl("non-zero convergence code", b$w))
  )
})
