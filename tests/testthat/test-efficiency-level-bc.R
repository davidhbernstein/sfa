## efficiency(logDepVar = FALSE) with the default type = "bc" used
## u = -log E[exp(-u) | e]. With y in levels u is in units of y, so that
## falls far below E[u | e] and the score came out too high (#255).

.lvl_data <- function(cost) {
  set.seed(5)
  n <- 300
  x1 <- runif(n, 1, 5)
  u <- abs(rnorm(n, 0, 20))
  y <- 100 + 10 * x1 + rnorm(n, 0, 8) + if (cost) u else -u
  data.frame(x1 = x1, y = y)
}

## E[u | e] by hand for "NHN", from the reported coefficients.
.lvl_jlms <- function(f, d, cost) {
  p <- coef(f)
  sv <- p[["sigma"]] / sqrt(1 + p[["lambda"]]^2)
  su <- p[["lambda"]] * sv
  fx <- p[["(Intercept)"]] + p[["x1"]] * d$x1
  e <- (d$y - fx) * if (cost) -1 else 1
  ms <- -e * su^2 / (sv^2 + su^2)
  ss <- su * sv / sqrt(sv^2 + su^2)
  list(u = ms + ss * dnorm(ms / ss) / pnorm(ms / ss), fx = fx)
}

test_that("the level-scale bc score is the mean of 1 - u/f given e", {
  d <- .lvl_data(cost = FALSE)
  f <- suppressWarnings(sfm(y ~ x1, model_name = "NHN", data = d))
  h <- .lvl_jlms(f, d, cost = FALSE)
  te <- as.numeric(efficiency(f, logDepVar = FALSE))
  expect_equal(te, 1 - h$u / h$fx, tolerance = 1e-8)
  expect_equal(te, as.numeric(efficiency(f, "jlms", logDepVar = FALSE)))
  ## On main the mean was 0.945; the data's own 1 - u/f averages 0.875.
  expect_lt(abs(mean(te) - 0.869), 0.005)
  ## The log scale is unchanged.
  expect_equal(
    as.numeric(efficiency(f)),
    as.numeric(f$exp_u_hat)
  )
})

test_that("the level-scale bc score on a cost frontier uses E[u | e]", {
  d <- .lvl_data(cost = TRUE)
  f <- suppressWarnings(
    sfm(y ~ x1, model_name = "NHN", data = d, inefdec = FALSE)
  )
  h <- .lvl_jlms(f, d, cost = TRUE)
  te <- as.numeric(efficiency(f, logDepVar = FALSE))
  expect_equal(te, h$fx / (h$fx + h$u), tolerance = 1e-8)
})

test_that("a fit with no E[u | e] refuses the level-scale bc score", {
  d <- .lvl_data(cost = FALSE)
  f <- suppressWarnings(sfm(y ~ x1, model_name = "NHN", data = d))
  f$u_hat <- NULL
  f$jlms <- NULL
  f$u_posterior <- NULL
  expect_error(efficiency(f, logDepVar = FALSE), "but not E\\[u \\| e\\]")
  expect_equal(
    as.numeric(efficiency(f)),
    as.numeric(f$exp_u_hat)
  )
})

test_that("npsfm() fits score the level scale by E[u | e] too", {
  np_fit <- list(
    exp_u_hat = exp(-c(0.5, 2, 9)), u_hat = c(1, 4, 12),
    frontier = c(50, 60, 80), cost = FALSE
  )
  class(np_fit) <- "npsfareg"
  expect_equal(
    efficiency(np_fit, logDepVar = FALSE),
    1 - c(1, 4, 12) / c(50, 60, 80)
  )
  np_fit$cost <- TRUE
  expect_equal(
    efficiency(np_fit, logDepVar = FALSE),
    c(50, 60, 80) / (c(50, 60, 80) + c(1, 4, 12))
  )
  np_fit$u_hat <- NULL
  expect_error(efficiency(np_fit, logDepVar = FALSE), "but not E\\[u \\| e\\]")
})
