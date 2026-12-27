## bobyqa's first step replaced starts below 0.95 for sigma_v and sigma_r by
## 0.95, so where GTRE_Z stopped depended on the units of y: on USUtilities the
## fits were up to 8.75 log-likelihood units apart (#299).
test_that("psfm(\"GTRE_Z\") barely depends on the units of y", {
  skip_on_cran()
  data("USUtilities", package = "sfa", envir = environment())
  d <- USUtilities
  for (v in c("K", "L", "F")) {
    d[[paste0("l", v)]] <- log(d[[v]]) - mean(log(d[[v]]))
  }
  ll <- function(k) {
    d$y <- k * log(d$q)
    g <- suppressWarnings(psfm(y ~ lK + lL + lF + trend | lK | lK,
      model_name = "GTRE_Z", data = d, individual = "firmID", time = "year"
    ))
    as.numeric(logLik(g)) + nrow(d) * log(k)
  }
  a <- ll(1)
  ## The old fit stopped at 647.44 or 652.83, by platform.
  expect_gt(a, 652)
  ## There are several maxima, and rounding error can decide which one the
  ## search reaches: by platform, the gap is 0, 0.063 or 0.95 (#309). The
  ## fits of #299 were 3.4 to 8.75 apart.
  expect_lt(abs(ll(0.01) - a), 1.5)
})

test_that("psfm(\"GTRE_Z\") starts from a supplied `start_val`", {
  skip_on_cran()
  d <- as.data.frame(data_gen_p(
    t = 5, N = 40, rand = 3, sig_u = 1, sig_v = 0.3,
    sig_r = 0.2, sig_h = 0.4, cons = 0.5, beta1 = 0.5, beta2 = 0.5
  ))
  fit <- function(s) {
    suppressWarnings(psfm(y_gtre_z ~ x1 + x2 | z_gtre | zp_gtre,
      model_name = "GTRE_Z", data = d, individual = "name", halton_num = 30,
      rand.gtre = 7, start_val = s
    ))
  }
  P <- c(0.3, 0.2, 0.5, 0.5, 0.5, 0.33, 0.61, -1, 0.5)
  g <- fit(P)
  again <- fit(g$opt$par)
  expect_gt(as.numeric(logLik(again)), as.numeric(logLik(g)) - 1e-4)
})

test_that("a natural scale keeps bobyqa from discarding a small start", {
  run <- function(scale) {
    seen <- new.env()
    seen$sig <- numeric()
    fn <- function(p) {
      seen$sig <- c(seen$sig, p[1])
      sum((p - c(0.05, 3))^2)
    }
    .opt_bobyqa(fn, c(0.08, 3.1),
      lower_bobyqa = c(1e-7, -Inf), maxit.bobyqa = 500,
      bob_tf = TRUE, verbose = FALSE, scale = scale
    )
    max(seen$sig[2:4])
  }
  expect_gt(run(NULL), 0.6)
  expect_lt(run(c(0.08, 1)), 0.13)
})
