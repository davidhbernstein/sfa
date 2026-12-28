## Issue 314. Sys.time() - start picks its own unit, so a fit longer than a
## minute was stored in minutes and printed without a unit.

test_that("run times are stored in seconds whatever their length", {
  for (s in c(2, 105, 7200)) {
    x <- sfa:::.end_time(Sys.time() - s)
    expect_s3_class(x, "difftime")
    expect_identical(units(x), "secs")
    expect_equal(as.numeric(x), s, tolerance = 0.05)
  }
})

test_that("print() and summary() name the unit", {
  set.seed(314)
  d <- data.frame(x = rnorm(60))
  d$y <- 1 + d$x + rnorm(60, 0, 0.3) - abs(rnorm(60, 0, 0.5))
  f <- suppressWarnings(sfm(y ~ x, model_name = "NHN", data = d))
  expect_identical(units(f$total_time), "secs")
  expect_output(print(f), "Total time: [0-9.]+ seconds")
  ## A fit saved by an older version can hold minutes.
  f$total_time <- as.difftime(1.75, units = "mins")
  expect_output(print(f), "Total time: 105 seconds")
  expect_output(summary(f), "Total time: 105 seconds")
})
