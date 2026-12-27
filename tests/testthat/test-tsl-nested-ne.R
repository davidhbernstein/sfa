## TSL nests NE at lambda = 0. On the Nerlove data it ended 0.05 below the NE
## fit (#300); it now reruns from the nested fit when that is higher.
test_that("TSL ends no lower than the NE fit it nests", {
  skip_on_cran()
  d <- nerlove_1955()
  f <- lnC ~ lnY + lnPl + lnPk + qyy
  ne <- suppressWarnings(sfm(f, model_name = "NE", data = d, inefdec = FALSE))
  ts <- suppressWarnings(sfm(f, model_name = "TSL", data = d, inefdec = FALSE))
  ## main: -22.2049 against NE's -22.1544
  expect_gt(as.numeric(logLik(ts)), as.numeric(logLik(ne)) - 1e-6)
  ## The polish reruns at the new point, so no stale "not a maximum" warning.
  ## $decrement is from before a polish, $decrement_after from after it.
  st <- ts$stationarity
  dec <- if (isTRUE(st$polished)) st$decrement_after else st$decrement
  expect_lt(abs(dec), 1e-4)
})
