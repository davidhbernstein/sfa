## npsfm("MY") was silent both when it stopped unconverged and when lambda
## ended on its lower bound (sigma_u = 0, every score 1).
my_data <- function(seed) {
  set.seed(seed)
  n <- 200
  x1 <- runif(n, 1, 5)
  data.frame(x1, y = 1 + log(x1) + rnorm(n, 0, 0.2) - abs(rnorm(n, 0, 0.5)))
}

my_warnings <- function(...) {
  w <- character(0)
  f <- withCallingHandlers(npsfm(...), warning = function(z) {
    w <<- c(w, conditionMessage(z))
    invokeRestart("muffleWarning")
  })
  list(fit = f, w = w)
}

test_that("MY warns when lambda ends on its lower bound", {
  skip_on_cran()
  r <- my_warnings(y ~ x1, data = my_data(7), method = "MY")
  expect_equal(r$fit$lambda, 1e-4)
  expect_true(any(grepl("lambda ended on its lower bound", r$w)))
  expect_true(any(grepl("conditional mean", r$w)))
})

test_that("MY warns when it stops at iter without meeting tol", {
  skip_on_cran()
  r <- my_warnings(y ~ x1, data = my_data(7), method = "MY", iter = 2)
  expect_false(r$fit$converged)
  expect_true(any(grepl("stopped after `iter` = 2 rounds", r$w, fixed = TRUE)))
})

test_that("an interior, converged MY fit gives neither warning", {
  skip_on_cran()
  r <- my_warnings(y ~ x1, data = my_data(1), method = "MY")
  expect_true(r$fit$converged)
  expect_gt(r$fit$lambda, 1)
  expect_false(any(grepl("lower bound|without meeting", r$w)))
})
