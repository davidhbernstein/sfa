## Review pass e: fixes made while combining the group branches.

test_that("psfm() names the parameters when start_val has the wrong length", {
  skip_on_cran()
  dp <- data_gen_p(t = 5, N = 60, rand = 1, sig_u = .5, sig_v = .3, sig_r = .2,
    sig_h = .2, cons = 1, beta1 = .5, beta2 = .3)
  for (m in c("TRE", "TFE", "FD")) {
    expect_error(
      suppressWarnings(psfm(y_tre ~ x1 + x2, m, dp, individual = "name",
        time = "year", start_val = c(.5, .5, .5))),
      "`start_val` has length 3, but this model has",
      info = m
    )
  }
})

test_that("sfm()'s refusal of start_from with het terms says what would match", {
  d <- data.frame(x = stats::rnorm(50), z = stats::rnorm(50))
  d$y <- 1 + d$x + stats::rnorm(50)
  expect_error(
    sfm(y ~ x, d, model_name = "NHN", uhet = ~z, start_from = list()),
    "Only the frontier coefficients could be matched"
  )
})
