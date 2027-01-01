## zsfm()'s final optim() is boxed at +/- 0.5 around bobyqa's point. When
## bobyqa stopped short, a parameter ended on that box and the fit was
## reported as converged below its maximum; the panel89 "ZISF_Z" example
## stopped 169 log-likelihood units short with a regime intercept of -0.92
## against -22.1 at the maximum.

test_that("a ZISF_Z fit does not stop on the final optimizer's box", {
  skip_on_cran()
  set.seed(4)
  n <- 800
  x <- rnorm(n)
  z <- rnorm(n, 3.8, 1)
  u <- abs(rnorm(n, 0, 0.3)) * (runif(n) > plogis(-20 + 5 * z))
  d <- data.frame(y = 1 + 0.5 * x + rnorm(n, 0, 0.2) - u, x = x, z = z)
  f0 <- suppressWarnings(zsfm(y ~ x | z,
    model_name = "ZISF_Z", data = d,
    logit = TRUE
  ))

  ## Start the regime link at zero and let bobyqa run only briefly, so the
  ## final stage starts far from the maximum; before the fix the intercept
  ## stopped at exactly -0.5.
  st <- f0$out[, "par"]
  st[c("Zgamma.(Intercept)", "Zgamma.z")] <- 0
  f1 <- suppressWarnings(zsfm(y ~ x | z,
    model_name = "ZISF_Z", data = d,
    logit = TRUE, start_val = st, maxit.bobyqa = 20
  ))
  expect_equal(as.numeric(logLik(f1)), as.numeric(logLik(f0)), tolerance = 1e-4)
  expect_false(isTRUE(abs(f1$out["Zgamma.(Intercept)", "par"] + 0.5) < 1e-4))
})
