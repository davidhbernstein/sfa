## THT's default start collapsed sigma_u on the Nerlove data although an
## interior maximum is 0.46 higher (#291).
test_that("THT escapes a sigma_u collapse that hides an interior maximum", {
  skip_on_cran()
  d <- nerlove_1955()
  w <- character(0)
  f <- withCallingHandlers(
    sfm(lnC ~ lnY + lnPl + lnPk + qyy,
      model_name = "THT", data = d,
      inefdec = FALSE
    ),
    warning = function(x) {
      w <<- c(w, conditionMessage(x))
      invokeRestart("muffleWarning")
    }
  )
  ## Main stopped at -14.992 with sigu = 1e-7; the interior point is -14.532.
  expect_gt(as.numeric(logLik(f)), -14.6)
  expect_gt(f$out["sigu", "par"], 0.1)
  expect_false(isTRUE(f$sigma_u_at_bound))
  expect_false(any(grepl("Olson, Schmidt and Waldman", w)))
})

test_that("the wrong-skew warning no longer says the boundary is the MLE", {
  ws <- list(wrong_skew = TRUE, at_bound = TRUE, m3 = 0.003)
  a <- tryCatch(sfa:::.warn_wrong_skew_boundary(ws, "NE", "sigu"),
    warning = function(e) conditionMessage(e)
  )
  expect_false(grepl("no interior maximum", a, fixed = TRUE))
  expect_match(a, "local maximum, not necessarily the global", fixed = TRUE)
})
