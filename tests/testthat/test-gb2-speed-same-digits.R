## Issue 191. Faster forms of .log1pexp(), .log_row_sum_exp() and the GB2 node
## matrices. Each must give the same doubles as the form it replaced.

.old_log1pexp <- function(x) ifelse(x > 0, x + log1p(exp(-x)), log1p(exp(x)))
.old_lrse <- function(M) {
  M <- as.matrix(M)
  mx <- do.call(pmax, c(lapply(seq_len(ncol(M)), function(j) M[, j]),
    na.rm = TRUE
  ))
  bad <- !is.finite(mx)
  mx[bad] <- 0
  out <- mx + log(rowSums(exp(M - mx)))
  out[bad] <- -Inf
  out
}

test_that(".log1pexp() gives the ifelse() form's doubles", {
  set.seed(191)
  x <- c(
    -800, -40, -1e-300, 0, 1e-300, 3, 40, 800, NA, NaN, Inf, -Inf,
    rnorm(500, 0, 30)
  )
  expect_identical(sfa:::.log1pexp(x), .old_log1pexp(x))
  m <- matrix(x[1:12], 3, dimnames = list(letters[1:3], NULL))
  expect_identical(sfa:::.log1pexp(m), .old_log1pexp(m))
  expect_identical(sfa:::.log1pexp(1:5), .old_log1pexp(1:5))
})

test_that(".log_row_sum_exp() gives the pmax() form's doubles", {
  set.seed(192)
  M <- matrix(rnorm(400 * 64, -5, 10), 400)
  M[sample(length(M), 500)] <- -Inf
  M[7, ] <- -Inf
  M[9, 3] <- Inf
  Ms <- list(
    M, matrix(rnorm(60), 6, dimnames = list(letters[1:6], NULL)),
    matrix(c(1, NA, 3, 4, NaN, 6), 2), matrix(1:12, 3), matrix(
      numeric(0), 0,
      3
    ),
    as.data.frame(matrix(rnorm(20), 4)), rnorm(5)
  )
  for (A in Ms) expect_identical(sfa:::.log_row_sum_exp(A), .old_lrse(A))
})

test_that("the GB2 density still matches a Monte Carlo integral", {
  set.seed(193)
  e <- c(rnorm(40, 0, 0.3) - abs(rnorm(40, 0, 0.6)), -50, 50, 0)
  d <- sfa:::.log_d_gb2(e, 0.3, 0.6, 2, 1.5, 1.2)
  ## A Monte Carlo check of the density, independent of the quadrature.
  set.seed(194)
  u <- sfa:::.gb2_q(runif(2e5), 0.6, 2, 1.5, 1.2)
  mc <- vapply(e[1:5], function(ee) mean(dnorm(ee + u, 0, 0.3)), numeric(1))
  expect_equal(exp(d[1:5]), mc, tolerance = 0.02)
  eff <- sfa:::.gb2_eff(e, 0.3, 0.6, 2, 1.5, 1.2)
  expect_true(all(eff$exp_u_hat >= 0 & eff$exp_u_hat <= 1))
})
