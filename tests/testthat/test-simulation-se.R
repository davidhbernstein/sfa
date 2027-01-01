## simulation_se(): how much of a standard error is simulation noise (J4).

ss_data <- function() {
  data_gen_cs(
    N = 150, rand = 1, sig_u = 1, sig_v = 0.3, cons = 0.5,
    beta1 = 0.5, beta2 = 0.5, a = 1, mu = 0.5
  )
}

## Two tests need the noise at 100 draws; its six refits are run once.
.ss <- new.env()
ss_low <- function() {
  if (is.null(.ss$r)) {
    d <- ss_data()
    .ss$f <- suppressWarnings(sfm(y_pcs_wb ~ x1 + x2,
      model_name = "NW", data = d,
      integration = "simulate", Nsim = 100
    ))
    .ss$r <- suppressMessages(simulation_se(.ss$f, K = 6))
  }
  .ss
}

test_that(paste0(
  "simulation noise is small for the slopes and larger for ",
  "the scales"
), {
  skip_on_cran()
  f <- ss_low()$f
  r <- ss_low()$r

  expect_s3_class(r, "data.frame")
  expect_identical(r$parameter, names(f$coefficients))
  expect_true(all(r$simulation_se >= 0))
  expect_equal(attr(r, "seed_arg"), "sim_seed")
  expect_gte(attr(r, "n_refits"), 2L)

  ## One log-likelihood per successful refit, named by the seed that made it.
  ll <- attr(r, "loglik")
  expect_length(ll, attr(r, "n_refits"))
  expect_true(all(is.finite(ll)))
  expect_false(is.null(names(ll)))
  expect_equal(attr(r, "loglik_sd"), stats::sd(ll))

  ## Independently reproduces a documented property of these estimators: too
  ## few draws move everything EXCEPT the frontier slopes. So the slopes should
  ## carry markedly less simulation noise, relative to their sampling error,
  ## than the variance and shape parameters do.
  slope <- r$ratio[r$parameter %in% c("x1", "x2")]
  scale <- r$ratio[r$parameter %in% c("sigv", "sigu", "k")]
  expect_lt(max(slope), min(scale))
})

test_that("more draws mean less simulation noise", {
  skip_on_cran()
  ## The property that makes the number meaningful. If it did not fall with
  ## Nsim it would be measuring something else.
  d <- ss_data()
  hi <- suppressWarnings(sfm(y_pcs_wb ~ x1 + x2,
    model_name = "NW", data = d,
    integration = "simulate", Nsim = 400
  ))
  a <- ss_low()$r
  b <- suppressMessages(simulation_se(hi, K = 6))
  expect_lt(median(b$simulation_se / a$simulation_se), 0.6)
})

test_that("it refuses fits that do no simulation", {
  skip_on_cran()
  d <- ss_data()
  g <- sfm(y_pcs ~ x1 + x2, model_name = "NHN", data = d)
  ## A closed-form fit has no simulation variance. Reporting a column of zeros
  ## would look like a measurement; saying so is the honest answer.
  expect_error(simulation_se(g), "not estimated by simulation")

  f <- suppressWarnings(sfm(y_pcs_wb ~ x1 + x2,
    model_name = "NW", data = d,
    integration = "simulate", Nsim = 100
  ))
  expect_error(simulation_se(f, K = 1), "at least two refits")
  expect_error(simulation_se(list()), "must be an \"sfareg\" fit")
})

test_that(paste0(
  "a quadrature fit has no simulation variance; a ",
  "pre-quadrature fit is refit by simulation"
), {
  ## .sim_seed_arg() decides from the fit alone, so no refit is needed here.
  fake <- structure(
    list(model_name = "NW", call = quote(sfm(y ~ x,
      model_name = "NW"
    ))),
    class = "sfareg"
  )
  fake$integration <- "quadrature"
  expect_null(sfa:::.sim_seed_arg(fake))
  expect_error(simulation_se(fake), "not estimated by simulation")
  fake$integration <- "simulate"
  expect_identical(sfa:::.sim_seed_arg(fake), "sim_seed")
  ## A fit saved before `integration` existed was simulated.
  fake$integration <- NULL
  expect_identical(sfa:::.sim_seed_arg(fake), "sim_seed")
})

test_that("simulation_se() treats only selsfm(\"greene\") as simulated", {
  fake <- structure(list(
    model_name = "KTS",
    call = quote(selsfm(I ~ z, y ~ x, model_name = "kts"))
  ), class = "sfareg")
  expect_null(sfa:::.sim_seed_arg(fake))
  expect_error(simulation_se(fake), "not estimated by simulation")
  fake$model_name <- "SEL"
  fake$call <- quote(selsfm(I ~ z, y ~ x))
  expect_identical(sfa:::.sim_seed_arg(fake), "seed")
})
