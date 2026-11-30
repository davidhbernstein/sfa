## The skew messages report m3 of the PRODUCTION-oriented residuals. On a cost
## fit they used to say "production frontier" anyway, which read as if the
## orientation had been ignored.

test_that("the wrong-skew warnings name the orientation they report", {
  ws <- list(m3 = 0.01)
  expect_warning(.warn_wrong_skew_boundary(ws, "NHN", "lambda"),
                 "third central moment 0.01 >= 0). A production frontier", fixed = TRUE)
  w <- tryCatch(.warn_wrong_skew_boundary(ws, "NHN", "lambda", cost = TRUE),
                warning = function(w) conditionMessage(w))
  expect_match(w, "sign-flipped residuals 0.01 >= 0", fixed = TRUE)
  expect_match(w, "A cost frontier implies positive skew", fixed = TRUE)
  expect_false(grepl("production", w))

  ws <- list(m3 = -0.01)
  w <- tryCatch(.warn_boundary_correct_skew(ws, "NHN", cost = TRUE),
                warning = function(w) conditionMessage(w))
  expect_match(w, "right way for a cost frontier", fixed = TRUE)
  expect_false(grepl("production", w))
  expect_warning(.warn_boundary_correct_skew(ws, "NHN"),
                 "right way for a production frontier", fixed = TRUE)
})

test_that("skewness_test() on a cost fit changes the wording, not the test", {
  set.seed(3)
  n <- 200; x <- rnorm(n)
  d <- data.frame(c = 1 + x + rnorm(n, sd = .3) + abs(rnorm(n, sd = .4)), x = x)
  f <- suppressWarnings(sfm(c ~ x, data = d, model_name = "NHN", inefdec = FALSE))
  st <- skewness_test(f)
  ## The stored residuals are already sign-flipped, so the fit and the bare
  ## vector must give the same one-sided test.
  sv <- skewness_test(f$ols_residuals)
  expect_identical(st$p.value, sv$p.value)
  expect_identical(st$statistic, sv$statistic)
  expect_match(st$alternative, "as a cost frontier implies", fixed = TRUE)
  expect_match(st$data.name, "sign-flipped for a cost frontier", fixed = TRUE)
  expect_match(sv$alternative, "as a production frontier implies", fixed = TRUE)
})
