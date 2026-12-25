## ?influence_sfa described `scale` backwards (#260). scale = FALSE is the
## change an observation brings, theta_hat - theta_hat(-i); TRUE is n times it.

test_that("scale = FALSE approximates the change from deleting a row", {
  set.seed(4)
  n <- 200
  d <- data.frame(x1 = rnorm(n))
  d$y <- 1 + 0.5 * d$x1 + rnorm(n, 0, 0.3) - abs(rnorm(n, 0, 0.6))
  f <- suppressWarnings(
    sfm(y ~ x1, model_name = "NHN", data = d, keep_objective = TRUE)
  )
  i0 <- influence_sfa(f, scale = FALSE)$influence
  i1 <- influence_sfa(f)$influence
  expect_equal(i1, n * i0)
  for (i in c(14, 66, 101)) {
    g <- suppressWarnings(sfm(y ~ x1, model_name = "NHN", data = d[-i, ]))
    drop_i <- coef(f) - coef(g)
    expect_equal(unname(i0[i, ]), unname(drop_i), tolerance = 0.2)
  }
})
