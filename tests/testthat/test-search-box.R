## Each optimizer stage searches a box around the current point. The box is a
## guard, not a constraint, so a fit must not end on its edge.
test_that(".search_box() keeps true bounds and boxes the rest", {
  b <- .search_box(c(2, 5, 1), 0.5,
    lower = c(1e-7, -Inf, -Inf), upper = c(Inf, Inf, 1.2),
    open = c(TRUE, FALSE, FALSE)
  )
  expect_equal(as.numeric(b$lower), c(1e-7, 4.5, 0.5))
  expect_equal(as.numeric(b$upper), c(Inf, 5.5, 1.2))
  expect_equal(attr(b$lower, "domain"), c(1e-7, -Inf, -Inf))
  expect_equal(attr(b$upper, "domain"), c(Inf, Inf, 1.2))
  one <- .search_box(c(2, 5), 0.5, lower = c(0, -Inf), below = FALSE)
  expect_equal(as.numeric(one$lower), c(0, -Inf))
})

test_that(".lower_start() marks a slope as unbounded and a scale as positive", {
  b <- .lower_start(c(1, 1, 3, -2), "NHN", width = 0.5)
  expect_equal(attr(b$lower1, "domain"), c(1e-7, 1e-7, -Inf, -Inf))
  expect_equal(attr(b$upper1_open, "domain"), rep(Inf, 4))
})

opt_from <- function(fn, start, box, method = "L-BFGS-B") {
  .opt_optim(
    fn = fn, start_v = start, lower_optim = box$lower,
    upper_optim = box$upper, maxit.optim = 500, opt.TF = TRUE,
    method = method, optHessian = TRUE, verbose = FALSE
  )
}

test_that("a fit that ends on the box goes on to the maximum", {
  fn <- function(x) (x[1] - 7)^2 + (x[2] + 9)^2
  for (units in list(NULL, c(100, 1))) {
    f <- if (is.null(units)) fn else .with_units(fn, units)
    r <- opt_from(f, c(0, 0), .search_box(c(0, 0), 0.5))
    expect_equal(r$opt$par, c(7, -9), tolerance = 1e-4)
    expect_equal(diag(r$opt$hessian), c(2, 2), tolerance = 1e-3)
  }
})

test_that("a true bound still holds, and a plain bound is left alone", {
  fn <- function(x) (x[1] + 3)^2 + (x[2] - 9)^2
  r <- opt_from(fn, c(1, 0), .search_box(c(1, 0), 0.5, lower = c(0.1, -Inf)))
  expect_equal(r$opt$par, c(0.1, 9), tolerance = 1e-4)
  plain <- opt_from(fn, c(1, 0), list(lower = c(0.1, -1), upper = c(2, 1)))
  expect_equal(plain$opt$par, c(0.1, 1), tolerance = 1e-6)
})
