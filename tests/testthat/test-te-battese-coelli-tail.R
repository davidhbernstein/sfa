## E[exp(-u) | e] stays accurate when z = mu*/sigma* is far in the left tail,
## where the two log normal CDFs it is built from cancel.

test_that("the Battese-Coelli predictor is accurate far in the left tail", {
  bc <- sfa:::.te_battese_coelli
  ## Reference: E[exp(-u)] for u ~ N(mu, s^2) truncated at 0, by integrate() on the
  ## scale of the truncated normal's mass, where the direct formula is still accurate.
  ref <- function(mu, s) {
    w <- s^2 / -mu
    f <- function(u, k) u^k * exp(dnorm(u, mu, s, log = TRUE) - dnorm(0, mu, s, log = TRUE))
    num <- integrate(function(u) exp(-u) * f(u, 0), 0, 60 * w, rel.tol = 1e-13)$value
    num / integrate(function(u) f(u, 0), 0, 60 * w, rel.tol = 1e-13)$value
  }
  for (mu in c(-1, -0.2)) for (s in c(1e-3, 1e-4)) {
    expect_lt(abs(bc(mu, s) - ref(mu, s)), 1e-12)
  }
  ## Deep in the tail E[exp(-u)] = 1 - s^2 / |mu| + O(s^4): the old form was off by up to 3%.
  for (mu in c(-1, -0.2)) for (s in 10^-(5:9)) {
    expect_lt(abs(bc(mu, s) - (1 - s^2 / -mu)), 1e-12)
  }
  ## Continuous across the switch at z = -40, vectorised, and unchanged above it.
  s <- 0.05
  expect_lt(abs(bc(-40 * s * (1 + 1e-12), s) - bc(-40 * s * (1 - 1e-12), s)), 1e-12)
  z <- c(-39.9, -10, 0, 3)
  expect_identical(bc(z * s, rep(s, 4)),
    pmin(pmax(exp(-z * s + 0.5 * s^2 + pnorm(z - s, log.p = TRUE) - pnorm(z, log.p = TRUE)), 0), 1))
  v <- bc(c(-1, -1, 0.5), c(1e-7, 0.5, 0.2))
  expect_equal(v[1], 1 - 1e-14, tolerance = 1e-14)
  expect_identical(v[2:3], c(bc(-1, 0.5), bc(0.5, 0.2)))
  expect_identical(bc(-Inf, 0.3), 1)
})
