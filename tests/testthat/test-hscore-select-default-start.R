## With the ML fit in the sigma_u -> 0 corner, both of hscore_select()'s
## starts were in that basin and c = 0.20 was scored at an inferior fit (#266).
test_that("hscore_select() also starts each candidate from sfm()'s default", {
  skip_on_cran()
  set.seed(11)
  n <- 300
  x <- rnorm(n)
  v <- rnorm(n, 0, 0.3)
  v[1:15] <- v[1:15] + 2.5
  d <- data.frame(x, y = 1 + 0.5 * x + v - abs(rnorm(n, 0, 0.6)))
  f <- suppressWarnings(sfm(y ~ x, data = d, model_name = "NHN"))
  s <- suppressWarnings(hscore_select(f, "mlqe",
    coarse = 0.05, fine = 0.01, half_width = 0.05
  ))
  ## Every candidate on 0, 0.01, ..., 0.6 refitted from the default start and
  ## scored with hscore() has its minimum here.
  expect_equal(s$c, 0.18)
  expect_equal(s$hscore, -4.467156, tolerance = 1e-5)
  g <- suppressWarnings(sfm(y ~ x,
    data = d, model_name = "NHN",
    robust = "mlqe", c_mlqe = 0.2
  ))
  p <- g$out[, "par"]
  su <- p[["sigma"]] * p[["lambda"]] / sqrt(1 + p[["lambda"]]^2)
  sv <- p[["sigma"]] / sqrt(1 + p[["lambda"]]^2)
  e <- d$y - p[["(Intercept)"]] - p[["x"]] * d$x
  expect_equal(s$path$hscore[abs(s$path$c - 0.2) < 1e-9],
    hscore(e, sv, su, 0.2),
    tolerance = 1e-6
  )
})
