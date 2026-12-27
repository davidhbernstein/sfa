## A constant added to y only moves the intercept, but it also set the size of
## bobyqa's first step, so on this sample the default NNAK fit stopped 1.23
## lower on y + 5 than on y (#297).
test_that("sfm(\"NNAK\") ends higher when a constant is added", {
  skip_on_cran()
  d <- nerlove_1970()
  d$lnC <- d$lnC + 5
  g <- suppressWarnings(sfm(
    lnC ~ lnY + lnPl + lnPk + qyy + qll + qkk + qlk + qyl + qyk,
    model_name = "NNAK", data = d, inefdec = FALSE
  ))
  ## The old stop was 70.0674. The fit now ends at 71.3011, or at 70.1879 when
  ## rounding sends the search there.
  expect_gt(as.numeric(logLik(g)), 70.1)
})
