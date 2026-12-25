## On the Nerlove data NTN's lambda runs away because mu -> -Inf, with
## sigma_v interior: the exponential limit, not a sigma_v collapse (#293).
test_that("NTN at its exponential limit says so, not that sigma_v collapsed", {
  skip_on_cran()
  d <- nerlove_1955()
  w <- character(0)
  f <- withCallingHandlers(
    sfm(lnC ~ lnY + lnPl + lnPk + qyy,
      model_name = "NTN", data = d,
      inefdec = FALSE
    ),
    warning = function(x) {
      w <<- c(w, conditionMessage(x))
      invokeRestart("muffleWarning")
    }
  )
  ne <- suppressWarnings(sfm(lnC ~ lnY + lnPl + lnPk + qyy,
    model_name = "NE", data = d, inefdec = FALSE
  ))
  expect_true(isTRUE(f$ntn_exponential_limit))
  expect_true(any(grepl("exponential limit", w, fixed = TRUE)))
  expect_false(any(grepl("sigma_v has collapsed", w, fixed = TRUE)))
  expect_equal(as.numeric(logLik(f)), as.numeric(logLik(ne)), tolerance = 1e-4)
})
