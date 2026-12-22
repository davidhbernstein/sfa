## Gap A111: lcsfm("LCM"/"LCM_Z") could stop at a local optimum with one
## class's sigma_u at 0, its sigma_v absorbing the composed error, several
## log-likelihood units below a maximum the same fitter reaches from a better
## start. The default fit now restarts such a class off the boundary.
##
## Asserted: the property the fix guarantees -- the default fit is not worse
## than a fit started at the true parameters. Not asserted: where either one
## lands.

## Two well-separated classes, class-1 prior plogis(0.5 + 1.2 z). The draw
## (seed 10, n = 1000) is one on which the default start used to end with
## class 1's sigma_u at 0.002, 9.7 log-likelihood units low.
.a111_data <- function(seed = 10, n = 1000) {
  set.seed(seed)
  x1 <- rnorm(n)
  x2 <- rnorm(n)
  z <- rnorm(n)
  cls <- ifelse(runif(n) < plogis(0.5 + 1.2 * z), 1L, 2L)
  B <- rbind(c(1.0, 0.5, 0.5), c(3.0, 1.0, 0.2))
  v <- rnorm(n, 0, c(0.2, 0.2)[cls])
  u <- abs(rnorm(n, 0, c(0.5, 1.0)[cls]))
  data.frame(
    y = B[cls, 1] + B[cls, 2] * x1 + B[cls, 3] * x2 + v - u,
    x1 = x1, x2 = x2, z = z
  )
}

test_that(paste0(
  "the default LCM_Z fit is not left below a reachable ",
  "maximum (A111)"
), {
  skip_on_cran()
  d <- .a111_data()
  f <- suppressWarnings(lcsfm(y ~ x1 + x2 | z, "LCM_Z", d, n_class = 2))
  ## Truth, in lcsfm()'s layout: (sigv, sigu, b) per class, then the logit
  ## block.
  sv <- c(0.2, 0.5, 1.0, 0.5, 0.5, 0.2, 1.0, 3.0, 1.0, 0.2, 0.5, 1.2)
  g <- suppressWarnings(lcsfm(y ~ x1 + x2 | z, "LCM_Z", d,
    n_class = 2,
    start_val = sv
  ))
  expect_gte(as.numeric(logLik(f)), as.numeric(logLik(g)) - 1e-3)
})
