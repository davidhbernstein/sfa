## Gap A113: psfm("TRE_Z") could stop at sigma_r = 0 -- a stationary point for
## any data, because sigma_r enters only through |sigma_r| -- while a higher
## interior maximum was reachable. The default fit now restarts sigma_r off the
## boundary and keeps the best objective.
##
## Asserted: the property the fix guarantees -- the default fit is not worse
## than a fit started off the boundary. Not asserted: where either one lands.

## The convergence harness's TRE_Z design, N = 100 firms, T = 10, draw 2: the
## default start used to end at sigma_r ~ 1e-5, 0.015 log-likelihood units
## below the interior maximum (sigma_r ~ 0.05).
.a113_data <- function(rand = 2) {
  as.data.frame(data_gen_p(
    t = 10, N = 100, rand = rand, sig_u = 1, sig_v = 0.3,
    sig_r = 0.2, sig_h = 0.4, cons = 0.5, beta1 = 0.5, beta2 = 0.5, eta = 0.1
  ))
}

test_that(paste0(
  "the default TRE_Z fit is not left at sigma_r = 0 below a ",
  "reachable maximum (A113)"
), {
  skip_on_cran()
  d <- .a113_data()
  f <- suppressWarnings(psfm(y_tre_z ~ x1 + x2 | z_gtre,
    data = d,
    model_name = "TRE_Z", individual = "name"
  ))
  sv <- as.numeric(f$coefficients)
  sv[2] <- 0.2
  g <- suppressWarnings(psfm(y_tre_z ~ x1 + x2 | z_gtre,
    data = d,
    model_name = "TRE_Z", individual = "name", start_val = sv
  ))
  expect_gte(as.numeric(logLik(f)), as.numeric(logLik(g)) - 1e-3)
})
