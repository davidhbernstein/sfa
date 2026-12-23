## meanefficiency(): model-implied E[exp(-U)] and supra-percentile means (G6).

me_data <- function() {
  data_gen_cs(
    N = 150, rand = 1, sig_u = 1, sig_v = 0.3, cons = 0.5,
    beta1 = 0.5, beta2 = 0.5, a = 1, mu = 0.5
  )
}
me_cols <- c(
  NHN = "y_pcs", NE = "y_pcs_e", NTN = "y_pcs_tn", NR = "y_pcs_r",
  NG = "y_pcs_g", NU = "y_pcs_u", NGE = "y_pcs_ge",
  NLN = "y_pcs_ln", NW = "y_pcs_wb", NNAK = "y_pcs_nak"
)

## Two tests need every model's fit; each is computed once.
.me_fits <- new.env()
me_fit <- function(m) {
  if (is.null(.me_fits[[m]])) {
    d <- me_data()
    .me_fits[[m]] <- suppressWarnings(
      sfm(stats::as.formula(paste0(me_cols[[m]], "~ x1 + x2")),
        model_name = m, data = d, optHessian = FALSE
      )
    )
  }
  .me_fits[[m]]
}

test_that("every closed form agrees with integrating the same density", {
  skip_on_cran()
  ## This is the reason the numeric engine is kept even where a closed form
  ## exists. An algebraic slip in a transform cannot survive being compared
  ## against the integral of the density it was derived from.
  for (m in names(me_cols)) {
    f <- me_fit(m)
    a <- meanefficiency(f, use_closed_form = TRUE)$mean_efficiency
    b <- meanefficiency(f, use_closed_form = FALSE)$mean_efficiency
    expect_equal(a, b, tolerance = 1e-6, info = m)
    expect_true(a > 0 && a < 1, info = m)
  }
})

test_that(paste0(
  "the density and the quantile function describe the same ",
  "distribution"
), {
  skip_on_cran()
  ## A shared parameter-extraction error would make the closed form and the
  ## integral agree with each other and both be wrong. Drawing through the
  ## QUANTILE function and averaging exp(-u) is independent of the density, so
  ## it catches that.
  set.seed(99)
  U <- runif(2e5)
  for (m in names(me_cols)) {
    f <- me_fit(m)
    r <- meanefficiency(f)
    mc <- mean(exp(-.u_spec(f)$qf(U)))
    expect_equal(r$mean_efficiency, mc, tolerance = 0.01, info = m)
  }
})

test_that("supra-percentile means decrease in p and exceed the overall mean", {
  skip_on_cran()
  d <- me_data()
  f <- sfm(y_pcs ~ x1 + x2, model_name = "NHN", data = d)
  r <- meanefficiency(f, p = c(0.05, 0.10, 0.25, 0.50, 0.90))

  ## Conditioning on the most efficient p: a smaller p is a more select group,
  ## so mean efficiency must fall as p rises, and every one of them must sit
  ## above the unconditional mean.
  expect_true(all(diff(r$supra$mean_efficiency) < 0))
  expect_true(all(r$supra$mean_efficiency > r$mean_efficiency))
  expect_true(all(r$supra$mean_efficiency <= 1))
  ## p = 1 is the whole distribution, so it IS the unconditional mean.
  expect_equal(meanefficiency(f, p = 1)$supra$mean_efficiency,
    r$mean_efficiency,
    tolerance = 1e-8
  )
})

test_that("it reports what it did, and refuses what it cannot do", {
  skip_on_cran()
  d <- me_data()
  f <- sfm(y_pcs ~ x1 + x2, model_name = "NHN", data = d)
  r <- meanefficiency(f)
  expect_identical(r$distribution, "half-normal")
  expect_identical(r$method, "closed form")
  expect_identical(
    meanefficiency(f, use_closed_form = FALSE)$method,
    "numerical integration"
  )

  ## Lognormal has no closed form, and says so rather than inventing one.
  g <- me_fit("NLN")
  expect_identical(meanefficiency(g)$method, "numerical integration")

  expect_error(meanefficiency(list()), "must be an \"sfareg\" fit")
  expect_error(meanefficiency(f, p = 0), "must be numbers")
  expect_error(meanefficiency(f, p = 1.5), "must be numbers")

  ## A model whose u-distribution is not implemented is named, not guessed at.
  h <- sfm(y_pcs_t ~ x1 + x2, model_name = "THT", data = d)
  expect_error(meanefficiency(h), "no distribution of u is implemented")
  ## THT has firm-level scores, so the error points to their average.
  expect_error(meanefficiency(h), "mean(efficiency(fit))", fixed = TRUE)
})

test_that(paste0(
  "meanefficiency() reads NR's sigu as sqrt(2) times the ",
  "Rayleigh scale"
), {
  f <- structure(
    list(
      model_name = "NR",
      out = cbind(par = c(sigv = 0.3, sigu = 1, "(Intercept)" = 1))
    ),
    class = "sfareg"
  )
  b <- 1 / sqrt(2)
  want <- integrate(function(u) exp(-u) * (u / b^2) * exp(-u^2 / (2 * b^2)),
    0, Inf,
    rel.tol = 1e-12
  )$value
  expect_equal(meanefficiency(f)$mean_efficiency, want, tolerance = 1e-10)
  expect_equal(meanefficiency(f, use_closed_form = FALSE)$mean_efficiency, want,
    tolerance = 1e-8
  )
  ## E[u^2] = sigu^2, as in the NR likelihood and composed_cdf().
  qf <- sfa:::.u_spec(f)$qf
  expect_equal(integrate(function(p) qf(p)^2, 0, 1)$value, 1, tolerance = 1e-6)
})

test_that(paste0(
  "meanefficiency() averages NG shapes under shapehet and ",
  "refuses NNAK"
), {
  set.seed(2)
  z <- rnorm(50)
  par <- c(sigv = 0.2, sigu = 0.4, mu = 1.5, "(Intercept)" = 1, shape.z = 0.3)
  f <- structure(list(
    model_name = "NG", out = cbind(par = par),
    shape_spec = list(Z = cbind(z = z), delta = c(z = 0.3))
  ), class = "sfareg")
  sh <- 1.5 * exp(0.3 * z)
  r <- meanefficiency(f, p = c(0.25, 1))
  expect_equal(r$mean_efficiency, mean((1 + 0.4)^(-sh)), tolerance = 1e-12)
  q <- uniroot(function(q) mean(pgamma(q, sh, scale = 0.4)) - 0.25, c(0, 50),
    tol = 1e-12
  )$root
  want <- mean(vapply(sh, function(m) {
    integrate(function(u) {
      exp(-u) *
        dgamma(u, m, scale = 0.4)
    }, 0, q, rel.tol = 1e-10)$value
  }, 0)) / 0.25
  expect_equal(r$supra$mean_efficiency, c(want, r$mean_efficiency),
    tolerance = 1e-6
  )
  f$model_name <- "NNAK"
  expect_error(meanefficiency(f), "shapehet")
  expect_error(composed_cdf(f, q = 0), "covariate-dependent")
})
