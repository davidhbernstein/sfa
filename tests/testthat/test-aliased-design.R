## #276: a design column that is a linear combination of the others is
## refused by name, in the frontier and in every determinant design.
alias_data <- function() {
  set.seed(79)
  n <- 200
  d <- data.frame(x = rnorm(n), z1 = rnorm(n))
  d$x2 <- 2 * d$x
  d$z2 <- 2 * d$z1
  d$k <- 3
  d$y <- 1 + 0.5 * d$x + rnorm(n, 0, 0.2) - abs(rnorm(n, 0, 0.4))
  d$id <- rep(1:40, each = 5)
  d$tt <- rep(1:5, 40)
  d
}

quiet <- function(expr) suppressWarnings(suppressMessages(expr))

fit_panel <- function(d, m) {
  psfm(y ~ x + x2, data = d, model_name = m, individual = "id", time = "tt")
}

test_that("a collinear frontier column is named in every fitting function", {
  d <- alias_data()
  msg <- "column `x2` is a linear combination of the other columns"
  fits <- list(
    function() sfm(y ~ x + x2, data = d, model_name = "NHN"),
    function() sfm(y ~ x + x2, data = d, model_name = "NE"),
    function() sfm(y ~ x + x2 | z1, data = d, model_name = "NHN_Z"),
    function() zsfm(y ~ x + x2, data = d, model_name = "ZISF"),
    function() ttsfm(y ~ x + x2, data = d, model_name = "TTNE"),
    function() lcsfm(y ~ x + x2, data = d, model_name = "LCM"),
    function() copsfm(y ~ x + x2, data = d),
    function() esfm(y ~ x + x2, data = d),
    function() fit_panel(d, "TRE"),
    function() fit_panel(d, "BC92")
  )
  for (i in seq_along(fits)) {
    expect_error(quiet(fits[[i]]()), msg, fixed = TRUE, info = i)
  }
})

test_that("a constant frontier column next to the intercept is named", {
  d <- alias_data()
  expect_error(
    quiet(sfm(y ~ x + k, data = d, model_name = "NHN")),
    "column `k` is a linear combination",
    fixed = TRUE
  )
})

test_that("collinear determinants are named in each design", {
  d <- alias_data()
  expect_error(
    quiet(sfm(y ~ x | z1 + z2, data = d, model_name = "NHN_Z")),
    "in the second formula segment, column `z2`",
    fixed = TRUE
  )
  expect_error(
    quiet(sfm(y ~ x | z1 + k, data = d, model_name = "NE_Z")),
    "in the second formula segment, column `k`",
    fixed = TRUE
  )
  expect_error(
    quiet(zsfm(y ~ x | z1 + z2, data = d, model_name = "ZISF_Z")),
    "column `z2`",
    fixed = TRUE
  )
  expect_error(
    quiet(sfm(y ~ x, data = d, model_name = "NHN", uhet = ~ z1 + z2)),
    "in `uhet`, column `z2`",
    fixed = TRUE
  )
  expect_error(
    quiet(sfm(y ~ x, data = d, model_name = "NHN", vhet = ~ z1 + k)),
    "in `vhet`, column `k`",
    fixed = TRUE
  )
})

test_that("a full-rank design is unaffected", {
  d <- alias_data()
  f <- quiet(sfm(y ~ x | z1, data = d, model_name = "NHN_Z"))
  expect_true(all(is.finite(coef(f))))
})
