## On a flat ridge the last optim() run can stop short, and whether its Hessian
## is usable depends on the platform, so .climb_fit() must not need it (#299).
test_that(".climb_fit() finishes a fit whose Hessian is unusable", {
  fn <- function(p) (p[1] - 1)^2 + 1e-4 * (p[2] - p[1] - 3)^2
  opt <- list(
    par = c(1, 1), value = fn(c(1, 1)), convergence = 0L,
    hessian = matrix(NA_real_, 2, 2)
  )
  r <- .climb_fit(fn, opt, -Inf, TRUE)
  expect_equal(r$par, c(1, 4), tolerance = 1e-4)
  expect_true(all(is.finite(r$hessian)))
  ## Nothing to gain, or no Hessian asked for: the fit is untouched.
  top <- list(par = c(1, 4), value = 0, convergence = 0L, hessian = diag(2))
  expect_identical(.climb_fit(fn, top, -Inf, TRUE), top)
  expect_identical(.climb_fit(fn, opt, -Inf, FALSE), opt)
})
