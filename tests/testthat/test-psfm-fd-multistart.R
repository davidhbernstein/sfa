## Issue 177: psfm("FD", multistart =) refits from the best points of a grid in
## (sig_u2, mu, delta) and keeps the best fit. The default must not change.

.fd_ms_data <- function(s = 7, N = 30) {
  as.data.frame(data_gen_p(
    t = 6, N = N, rand = s, sig_u = 1, sig_v = 0.3,
    sig_r = 0.2, sig_h = 0.4, cons = 0.5, beta1 = 0.5, beta2 = 0.5,
    mu = 0, delta_fd = 0.1
  ))
}

test_that("multistart is refused outside FD and for values it cannot use", {
  d <- .fd_ms_data()
  expect_error(
    psfm(y_gtre ~ x1 + x2,
      model_name = "TRE", data = d,
      individual = "name", time = "year", multistart = TRUE
    ),
    "multistart is available for model_name = \"FD\" only"
  )
  for (bad in list(0, -1, 2.5, NA, "yes", c(2, 3))) {
    expect_error(
      psfm(y_fd ~ x_fd | z_fd,
        model_name = "FD", data = d,
        individual = "name", time = "year", multistart = bad
      ),
      "multistart must be FALSE, TRUE"
    )
  }
})

test_that("multistart = FALSE is the default and leaves the FD fit unchanged", {
  skip_on_cran()
  d <- .fd_ms_data()
  a <- suppressWarnings(psfm(y_fd ~ x_fd | z_fd,
    model_name = "FD", data = d,
    individual = "name", time = "year"
  ))
  b <- suppressWarnings(psfm(y_fd ~ x_fd | z_fd,
    model_name = "FD", data = d,
    individual = "name", time = "year", multistart = FALSE
  ))
  expect_identical(a$coefficients, b$coefficients)
  expect_identical(a$std.errors, b$std.errors)
  expect_identical(a$opt$value, b$opt$value)
  expect_identical(a$exp_u_hat, b$exp_u_hat)
  expect_null(a$multistart)
})

test_that(paste0(
  "multistart is never worse, reports its starts, and leaves ",
  "the RNG alone"
), {
  skip_on_cran()
  d <- .fd_ms_data()
  a <- suppressWarnings(psfm(y_fd ~ x_fd | z_fd,
    model_name = "FD", data = d,
    individual = "name", time = "year"
  ))
  set.seed(11)
  before <- .Random.seed
  b <- suppressWarnings(psfm(y_fd ~ x_fd | z_fd,
    model_name = "FD", data = d,
    individual = "name", time = "year", multistart = 2
  ))
  expect_identical(.Random.seed, before)
  expect_lte(b$opt$value, a$opt$value + 1e-8)
  st <- b$multistart$starts
  expect_identical(st$start, c("default", "grid 1", "grid 2"))
  expect_equal(st$objective[1], a$opt$value)
  expect_identical(sum(st$chosen), 1L)
  expect_identical(which(st$chosen), b$multistart$chosen)
  expect_equal(b$opt$value, st$objective[st$chosen])
  expect_identical(nrow(b$multistart$start_points), 3L)
  ## The grid points are scored by the objective before any refit.
  expect_true(all(is.finite(st$grid_objective[-1])))
  expect_true(all(diff(st$grid_objective[-1]) >= 0))
  set.seed(999)
  b2 <- suppressWarnings(psfm(y_fd ~ x_fd | z_fd,
    model_name = "FD", data = d,
    individual = "name", time = "year", multistart = 2
  ))
  expect_identical(coef(b), coef(b2))
})

test_that("multistart works with two scaling variables", {
  skip_on_cran()
  d <- .fd_ms_data(s = 3)
  d$z2 <- d$z_fd^2
  b <- suppressWarnings(psfm(y_fd ~ x_fd | z_fd + z2,
    model_name = "FD", data = d,
    individual = "name", time = "year", multistart = 1
  ))
  expect_identical(nrow(b$multistart$starts), 2L)
  expect_true(all(is.finite(coef(b))))
})

test_that("multistart is refused when there is no scaling variable (#225)", {
  d <- .fd_ms_data()
  expect_error(
    suppressWarnings(psfm(y_fd ~ x_fd,
      model_name = "FD", data = d,
      individual = "name", time = "year", multistart = 2
    )),
    "this fit has no scaling variable"
  )
})
