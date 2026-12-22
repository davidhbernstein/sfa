## sfm() argument refusals that no other test reaches (#178). Each one stops
## before any optimisation, so these run in well under a second each.

.sr_data <- function(n = 120, seed = 178) {
  set.seed(seed)
  d <- data.frame(x = rnorm(n), z = rnorm(n), w = runif(n))
  d$y <- 1 + 0.5 * d$x + rnorm(n, sd = 0.3) - abs(rnorm(n, sd = 0.5))
  d
}

test_that("sfm() refuses a malformed or misplaced shapehet", {
  d <- .sr_data()
  expect_error(sfm(y ~ x, "NG", data = d, shapehet = "z"),
    "`shapehet` must be a one-sided formula",
    fixed = TRUE
  )
  expect_error(sfm(y ~ x, "NHN", data = d, shapehet = ~z),
    "`shapehet` parameterizes the shape of u",
    fixed = TRUE
  )
  expect_error(sfm(y ~ x, "NG", data = d, shapehet = ~1),
    "`shapehet` must contain at least one covariate",
    fixed = TRUE
  )
})

test_that("sfm() refuses weights it cannot use", {
  d <- .sr_data()
  n <- nrow(d)
  expect_error(sfm(y ~ x, "NHN", data = d, weights = c(NA, rep(1, n - 1))),
    "`weights` must all be finite",
    fixed = TRUE
  )
  expect_error(sfm(y ~ x, "NHN", data = d, weights = c(Inf, rep(1, n - 1))),
    "`weights` must all be finite",
    fixed = TRUE
  )
  expect_error(sfm(y ~ x, "NHN", data = d, weights = c(-1, rep(1, n - 1))),
    "`weights` must be non-negative",
    fixed = TRUE
  )
  expect_error(sfm(y ~ x, "NHN", data = d, weights = rep(0, n)),
    "`weights` cannot all be zero",
    fixed = TRUE
  )
  expect_error(
    sfm(y ~ x, "NHN",
      data = d, weights = rep(1, n),
      estimator = "cols"
    ),
    "`weights` are not implemented for estimator = \"cols\"",
    fixed = TRUE
  )
  expect_error(
    sfm(y ~ x, "NHN",
      data = d, weights = rep(1, n),
      robust = "mdpd"
    ),
    "`weights` cannot be combined with a robust divergence",
    fixed = TRUE
  )
  expect_error(sfm(y ~ x, "NHN", data = d, weights = rep(1, n - 1)),
    "`weights` has length",
    fixed = TRUE
  )
})

test_that("sfm() refuses scaling outside the truncated normal or beside uhet", {
  d <- .sr_data()
  expect_error(sfm(y ~ x, "NTN", data = d, scaling = "z"),
    "`scaling` must be a one-sided formula",
    fixed = TRUE
  )
  expect_error(sfm(y ~ x, "NHN", data = d, scaling = ~z),
    "the scaling property is implemented for model_name \"NTN\" only",
    fixed = TRUE
  )
  expect_error(sfm(y ~ x, "NTN", data = d, scaling = ~z, uhet = ~w),
    "`scaling` cannot be combined with `uhet` or `muhet`",
    fixed = TRUE
  )
  expect_error(sfm(y ~ x, "NTN", data = d, scaling = ~z, muhet = ~w),
    "`scaling` cannot be combined with `uhet` or `muhet`",
    fixed = TRUE
  )
})

test_that("sfm() refuses heteroskedasticity where it has no closed form", {
  d <- .sr_data()
  expect_error(sfm(y ~ x, "NG", data = d, vhet = ~z),
    "`vhet`/`muhet` are implemented for model_name",
    fixed = TRUE
  )
  expect_error(sfm(y ~ x, "NHN", data = d, muhet = ~z),
    "`muhet` parameterizes the pre-truncation mean of u",
    fixed = TRUE
  )
  expect_error(sfm(y ~ x, "NHN", data = d, vhet = ~z, estimator = "cols"),
    "The moment estimators have no heteroskedastic form",
    fixed = TRUE
  )
  expect_error(sfm(y ~ x, "NHN", data = d, vhet = ~z, estimator = "cmle"),
    "written for homoskedastic scale parameters",
    fixed = TRUE
  )
  expect_error(sfm(y ~ x, "NHN", data = d, vhet = ~z, robust = "mdpd"),
    "`robust` is implemented for the homoskedastic NHN",
    fixed = TRUE
  )
  expect_error(
    sfm(y ~ x, "NHN",
      data = d, uhet = ~z, vhet = ~w,
      start_from = sfm(y ~ x, "NHN", data = d)
    ),
    "`start_from` cannot be combined with `vhet`",
    fixed = TRUE
  )
})

test_that("sfm() checks its simulation and robust controls", {
  d <- .sr_data()
  expect_error(sfm(y ~ x, "NLN", data = d, sim_burn = -1),
    "`sim_burn` must be a single non-negative number",
    fixed = TRUE
  )
  expect_error(sfm(y ~ x, "NLN", data = d, sim_burn = c(1, 2)),
    "`sim_burn` must be a single non-negative number",
    fixed = TRUE
  )
  expect_error(sfm(y ~ x, "NLN", data = d, antithetics = NA),
    "`antithetics` must be TRUE or FALSE",
    fixed = TRUE
  )
  expect_error(sfm(y ~ x, "NHN", data = d, estimator = "cols", robust = "mdpd"),
    "`robust` applies to the maximum-likelihood estimator only",
    fixed = TRUE
  )
})
