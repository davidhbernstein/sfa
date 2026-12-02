## lcsfm()'s Battese-Coelli score E[exp(-u) | e] (1.3.0). Before it, LCM and
## LCM_Z stored only E[u | e] and LCM_CN stored no score at all, so
## efficiency(type = "bc") -- the default -- refused every latent class fit.
##
## Each check rebuilds the posterior by direct numerical integration of the
## model's own joint density at the FIT's parameters. The fits start at the
## true parameters: the arithmetic is what is tested, and a default start can
## end with a class's sigma_v near 0 on some platforms (CI, 2026-12-01), where
## integrate() over u steps over the posterior's spike and the reference, not
## the package, goes wrong.

## E[g(u) | e] for a mixture of NHN classes, by integrate(): weights w_j are
## the PRIOR class shares, so the class posterior falls out of the integral.
.lc_post <- function(e, w, sv, su, g) {
  num <- den <- 0
  for (j in seq_along(w)) {
    k <- function(u) dnorm(e + u, 0, sv[j]) * 2 * dnorm(u, 0, su[j])
    num <- num + w[j] * integrate(function(u) g(u) * k(u), 0, Inf, rel.tol = 1e-12)$value
    den <- den + w[j] * integrate(k, 0, Inf, rel.tol = 1e-12)$value
  }
  num / den
}

test_that("LCM stores E[exp(-u) | e] over the class mixture", {
  set.seed(3)
  n <- 300
  x1 <- rnorm(n)
  cls <- rbinom(n, 1, 0.4) + 1L
  y <- c(1, 3)[cls] + c(0.5, 1)[cls] * x1 + rnorm(n, 0, 0.2) -
    abs(rnorm(n, 0, c(0.5, 1)[cls]))
  ## (sigv, sigu, b0, b1) per class, then logit P(class 1) = qlogis(0.6).
  f <- lcsfm(y ~ x1, "LCM", data.frame(y, x1), n_class = 2,
             start_val = c(0.2, 0.5, 1, 0.5, 0.2, 1, 3, 1, qlogis(0.6)))
  p <- f$out[, "par"]

  te <- efficiency(f)
  expect_equal(te, as.numeric(f$exp_u_hat), tolerance = 1e-14)
  expect_identical(predict(f, type = "efficiency"), as.numeric(f$exp_u_hat))
  expect_true(all(te > 0 & te <= 1))
  ## Jensen: E[exp(-u)] >= exp(-E[u]) observation by observation.
  expect_true(all(te >= exp(-f$jlms) - 1e-12))

  sv <- abs(p[c("sigv_class1", "sigv_class2")])
  su <- abs(p[c("sigu_class1", "sigu_class2")])
  w1 <- plogis(p[["logit_(Intercept)_class1"]])
  for (i in c(1, 50, 120, 200, 299)) {
    e <- y[i] - c(p[["(Intercept)_class1"]] + p[["x1_class1"]] * x1[i],
                  p[["(Intercept)_class2"]] + p[["x1_class2"]] * x1[i])
    ## Class-specific residuals, so integrate each class with its own e.
    num <- den <- 0
    for (j in 1:2) {
      k <- function(u) dnorm(e[j] + u, 0, sv[j]) * 2 * dnorm(u, 0, su[j])
      wj <- if (j == 1) w1 else 1 - w1
      num <- num + wj * integrate(function(u) exp(-u) * k(u), 0, Inf, rel.tol = 1e-12)$value
      den <- den + wj * integrate(k, 0, Inf, rel.tol = 1e-12)$value
    }
    expect_equal(te[i], num / den, tolerance = 1e-8)
  }
})

test_that("LCM_CN stores both E[u | e] and E[exp(-u) | e]", {
  set.seed(5)
  n <- 600
  x1 <- rnorm(n)
  cont <- rbinom(n, 1, 0.2)
  y <- 1 + 0.5 * x1 + ifelse(cont == 1, rnorm(n, 0, 1.2), rnorm(n, 0, 0.3)) -
    abs(rnorm(n, 0, 0.8))
  f <- lcsfm(y ~ x1, model_name = "LCM_CN", data = data.frame(y, x1), n_class = 2,
             start_val = c(0.3, 1.2, 0.8, 1, 0.5, qlogis(0.8)))
  p <- unname(f$out[, "par"])        # [sigv_1, sigv_2, sigu, beta0, beta1, logit]

  expect_length(f$exp_u_hat, n)
  expect_length(f$jlms, n)
  expect_equal(efficiency(f), as.numeric(f$exp_u_hat), tolerance = 1e-14)
  expect_equal(efficiency(f, type = "jlms"), exp(-f$jlms))
  expect_true(all(f$exp_u_hat >= exp(-f$jlms) - 1e-12))

  sv <- abs(p[1:2]); su <- abs(p[3]); w1 <- plogis(p[6])
  for (i in c(2, 77, 300, 555)) {
    e <- y[i] - p[4] - p[5] * x1[i]
    expect_equal(f$exp_u_hat[i],
                 .lc_post(e, c(w1, 1 - w1), sv, c(su, su), function(u) exp(-u)),
                 tolerance = 1e-8)
    expect_equal(f$jlms[i],
                 .lc_post(e, c(w1, 1 - w1), sv, c(su, su), identity),
                 tolerance = 1e-8)
  }
})
