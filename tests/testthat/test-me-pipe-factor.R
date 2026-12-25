## A factor with 3+ levels in a pipe segment: each level against the
## reference, never two of its dummies on at once (#270).
test_that("pipe-segment factor levels are compared with the reference", {
  set.seed(44)
  n <- 800
  x <- rnorm(n)
  g <- factor(sample(c("a", "b", "c"), n, TRUE))
  su <- exp(-0.7 + c(a = 0, b = 0.5, c = -0.4)[as.character(g)])
  d <- data.frame(x, g, y = 1 + 0.5 * x + rnorm(n, 0, 0.25) -
    abs(rnorm(n, 0, su)))
  f <- suppressWarnings(sfm(y ~ x | g, data = d, model_name = "NHN_Z"))
  me <- marginal_effects(f)
  dl <- f$z_spec$delta
  eu <- function(eta) exp(eta) * sqrt(2 / pi)
  b_vs_a <- eu(dl[["(Intercept)"]] + dl[["gb"]]) - eu(dl[["(Intercept)"]])
  c_vs_a <- eu(dl[["(Intercept)"]] + dl[["gc"]]) - eu(dl[["(Intercept)"]])
  ## With only the factor in z, every observation has the same level effect.
  expect_equal(me$DeltaE_u.gb, rep(b_vs_a, n), tolerance = 1e-10)
  expect_equal(me$DeltaE_u.gc, rep(c_vs_a, n), tolerance = 1e-10)
  expect_equal(unname(attr(me, "effect_type")[["DeltaE_u.gb"]]), "factor level")
})

test_that("a two-level factor and a continuous determinant are unchanged", {
  set.seed(45)
  n <- 500
  x <- rnorm(n)
  z <- rnorm(n)
  h <- factor(sample(c("p", "q"), n, TRUE))
  d <- data.frame(x, z, h, y = 1 + 0.5 * x + rnorm(n, 0, 0.25) -
    abs(rnorm(n, 0, exp(-0.7 + 0.3 * z + 0.4 * (h == "q")))))
  f <- suppressWarnings(sfm(y ~ x | z + h, data = d, model_name = "NHN_Z"))
  me <- marginal_effects(f)
  dl <- f$z_spec$delta
  eta <- dl[["(Intercept)"]] + dl[["z"]] * z + dl[["hq"]] * (h == "q")
  eu <- function(e) exp(e) * sqrt(2 / pi)
  expect_equal(me$dE_u.dz, dl[["z"]] * eu(eta), tolerance = 1e-10)
  expect_equal(me$DeltaE_u.hq,
    eu(eta - dl[["hq"]] * (h == "q") + dl[["hq"]]) -
      eu(eta - dl[["hq"]] * (h == "q")),
    tolerance = 1e-10
  )
})
