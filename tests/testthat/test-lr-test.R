## lr_test(): Self and Liang (1987) for one boundary restriction, Kodde and
## Palm (1986) bounds for more.

.lr_data <- function(N = 300, seed = 1) {
  as.data.frame(data_gen_cs(
    N = N, rand = seed, sig_u = 0.5, sig_v = 0.3,
    cons = 0.5, beta1 = 0.5, beta2 = 0.5, a = 5, mu = 0.1
  ))
}

test_that("the critical values are Kodde and Palm's Table 1", {
  ## Upper bounds at 5% for q = 2..10, and at 1% and 10% for q = 2..5.
  up05 <- c(5.138, 7.045, 8.761, 10.371, 11.911, 13.401, 14.853, 16.274, 17.670)
  expect_equal(vapply(1:9, function(d) .chi_bar_half_crit(0.05, d), 0),
    up05,
    tolerance = 5e-4
  )
  expect_equal(vapply(1:4, function(d) .chi_bar_half_crit(0.01, d), 0),
    c(8.273, 10.501, 12.483, 14.325),
    tolerance = 5e-4
  )
  expect_equal(vapply(1:4, function(d) .chi_bar_half_crit(0.10, d), 0),
    c(3.808, 5.528, 7.094, 8.574),
    tolerance = 5e-4
  )
  ## Lower bound, and q = 1: the chi2(1) critical value at twice the level.
  expect_equal(.chi_bar_half_crit(0.05, 0L), 2.705543, tolerance = 1e-6)
  ## Each critical value has exactly `level` above it, up to q = 40.
  for (d in c(0L, 1L, 7L, 39L)) {
    expect_equal(.chi_bar_half_p(.chi_bar_half_crit(0.05, d), d), 0.05,
      tolerance = 1e-8
    )
  }
})

test_that("inefficiency_test()'s mixture is unchanged by the shared helper", {
  for (s in c(0.3, 2.705543, 5.138, 11)) {
    expect_identical(.chi_bar_p(s, 1L), 0.5 * pchisq(s,
      df = 1,
      lower.tail = FALSE
    ))
    expect_identical(.chi_bar_p(s, 2L), 0.5 * pchisq(s,
      df = 1,
      lower.tail = FALSE
    ) +
      0.5 * pchisq(s, df = 2, lower.tail = FALSE))
  }
})

test_that("lr_test() gives the statistic and each null distribution", {
  d <- .lr_data()
  f0 <- suppressWarnings(sfm(y_pcs_e ~ x1, model_name = "NHN", data = d))
  f1 <- suppressWarnings(sfm(y_pcs_e ~ x1 + x2, model_name = "NHN", data = d))
  LR <- 2 * (as.numeric(logLik(f1)) - as.numeric(logLik(f0)))

  r0 <- lr_test(f0, f1, boundary = 0)
  expect_s3_class(r0, "htest")
  expect_equal(unname(r0$statistic), LR)
  expect_equal(unname(r0$parameter), c(1, 0))
  expect_equal(r0$p.value, pchisq(LR, 1, lower.tail = FALSE))
  expect_identical(r0$same_response, TRUE)

  r1 <- lr_test(f0, f1, boundary = 1)
  expect_equal(r1$p.value, 0.5 * pchisq(LR, 1, lower.tail = FALSE))
  expect_equal(unname(r1$critical), rep(qchisq(0.9, 1), 2))
})

test_that(paste0(
  "with two or more boundary restrictions lr_test() reports ",
  "the bounds"
), {
  d <- .lr_data()
  f0 <- suppressWarnings(sfm(y_pcs_e ~ 1, model_name = "NHN", data = d))
  f1 <- suppressWarnings(sfm(y_pcs_e ~ x1 + x2, model_name = "NHN", data = d))
  ## Not a real boundary case; it exercises the arithmetic on q = 2.
  r <- lr_test(f0, f1, boundary = 2)
  LR <- unname(r$statistic)
  expect_equal(
    unname(r$p.value.bounds),
    c(
      0.5 * pchisq(LR, 1, lower.tail = FALSE),
      0.5 * pchisq(LR, 1, lower.tail = FALSE) + 0.5 * pchisq(LR, 2,
        lower.tail = FALSE
      )
    )
  )
  expect_equal(r$p.value, r$p.value.bounds[["upper"]])
  expect_equal(unname(r$critical), c(qchisq(0.9, 1), 5.138), tolerance = 1e-3)
  expect_identical(r$conclusion, "reject")

  ## The decision is inconclusive between the two critical values.
  r$statistic[] <- 4
  expect_true(4 > r$critical[["lower"]] && 4 < r$critical[["upper"]])
})

test_that("lr_test() refuses what it cannot test", {
  d <- .lr_data()
  f0 <- suppressWarnings(sfm(y_pcs_e ~ x1, model_name = "NHN", data = d))
  f1 <- suppressWarnings(sfm(y_pcs_e ~ x1 + x2, model_name = "NHN", data = d))
  expect_error(lr_test(f0, f1), "give `boundary`")
  expect_error(lr_test(f1, f0, boundary = 0), paste0(
    "Pass the restricted ",
    "model as `fit0`"
  ))
  expect_error(lr_test(f0, f1, boundary = 2), "from 0 to 1")
  expect_error(lr_test(f0, f1, boundary = 0.5), "whole number")
  expect_error(
    lr_test(lm(y_pcs_e ~ x1, data = d), f1, boundary = 1),
    "inefficiency_test\\(fit1\\)"
  )
  g1 <- suppressWarnings(sfm(y_pcs_e ~ x1 + x2,
    model_name = "NHN",
    data = d[-1, ]
  ))
  expect_error(lr_test(f0, g1, boundary = 0), paste0(
    "different numbers of ",
    "observations"
  ))
  d2 <- d
  d2$y_pcs_e <- d2$y_pcs_e + 1
  h1 <- suppressWarnings(sfm(y_pcs_e ~ x1 + x2, model_name = "NHN", data = d2))
  expect_error(lr_test(f0, h1, boundary = 0), "different responses")
})

test_that(paste0(
  "lr_test() refuses latent class fits with different ",
  "numbers of classes"
), {
  a <- structure(list(n_class = 2L), class = "sfareg")
  b <- structure(list(n_class = 3L), class = "sfareg")
  expect_error(lr_test(a, b, boundary = 1), "BIC\\(\\)")
})

test_that("a lower log likelihood in fit1 warns and gives p = 1", {
  d <- .lr_data()
  f0 <- suppressWarnings(sfm(y_pcs_e ~ x1, model_name = "NHN", data = d))
  f1 <- suppressWarnings(sfm(y_pcs_e ~ x1 + x2, model_name = "NHN", data = d))
  f1$opt$value <- f1$opt$value + 50
  ll <- suppressWarnings(as.numeric(logLik(f1)))
  skip_if_not(ll < as.numeric(logLik(f0)), "logLik() does not read $opt$value")
  expect_warning(r <- lr_test(f0, f1, boundary = 0), "lower log likelihood")
  expect_equal(r$p.value, 1)
})

test_that("lr_test() checks its arguments and the fits' weights (#178)", {
  d <- .lr_data(N = 150)
  f0 <- suppressWarnings(sfm(y_pcs_e ~ x1, model_name = "NHN", data = d))
  f1 <- suppressWarnings(sfm(y_pcs_e ~ x1 + x2, model_name = "NHN", data = d))
  expect_error(lr_test(f0, list(), boundary = 0),
    "`fit0` and `fit1` must both be \"sfareg\" fits",
    fixed = TRUE
  )
  for (lv in list(0, 0.5, c(0.05, 0.1), NA_real_, "0.05")) {
    expect_error(lr_test(f0, f1, boundary = 0, level = lv),
      "`level` must be a single number between 0 and 0.5",
      fixed = TRUE
    )
  }
  w1 <- suppressWarnings(sfm(y_pcs_e ~ x1 + x2,
    model_name = "NHN", data = d,
    weights = rep(1, nrow(d))
  ))
  expect_error(lr_test(f0, w1, boundary = 0),
    "the two fits are weighted differently",
    fixed = TRUE
  )
  ## A fit whose log likelihood is gone is named.
  b0 <- f0
  b0$opt$value <- NA_real_
  b0$loglik <- NA_real_
  ll <- tryCatch(suppressWarnings(as.numeric(logLik(b0))),
    error = function(e) NA
  )
  skip_if(is.finite(ll), "logLik() does not read the fields cleared here")
  expect_error(lr_test(b0, f1, boundary = 0),
    "`fit0` has no log likelihood",
    fixed = TRUE
  )
})
