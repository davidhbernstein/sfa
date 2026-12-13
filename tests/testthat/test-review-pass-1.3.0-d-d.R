## Review pass 1.3.0-d, group D: methods, documentation and vignettes.

test_that("texreg::extract() dispatches on an esfm() fit (class c('esfm', 'sfareg'))", {
  skip_on_cran()
  skip_if_not_installed("texreg")
  set.seed(3)
  n <- 200
  lx1 <- rnorm(n, 1.5, 0.3)
  lx2 <- rnorm(n, 1.8, 0.3)
  y <- 0.9 + 0.6 * lx1 + 0.5 * lx2 + rnorm(n, 0, 0.25) - abs(rnorm(n, 0, 0.5))
  d <- data.frame(y, lx1, lx2)
  f <- esfm(y ~ lx1 + lx2, data = d)
  tr <- texreg::extract(f)
  expect_s4_class(tr, "texreg")
  expect_equal(tr@coef.names, rownames(f$out))
  expect_equal(tr@coef, unname(f$out[, "par"]))
})

test_that("vcov(type = 'bhhh') on a frequency-weighted sfm() fit matches the replicated rows", {
  skip_on_cran()
  set.seed(11)
  n <- 200
  d <- data.frame(x1 = rnorm(n), x2 = rnorm(n), z = rnorm(n))
  d$y <- 1 + 0.5 * d$x1 + 0.3 * d$x2 + rnorm(n, 0, 0.3) -
    abs(rnorm(n, 0, exp(0.3 * d$z) * 0.6))
  w <- sample(1:3, n, TRUE)
  dr <- d[rep(seq_len(n), w), ]
  for (spec in list(
    list(f = y ~ x1 + x2, m = "NHN"),
    list(f = y ~ x1 + x2 | z, m = "NHN_Z")
  )) {
    a <- sfm(spec$f, model_name = spec$m, data = d, weights = w,
      wscale = FALSE, keep_objective = TRUE)
    b <- sfm(spec$f, model_name = spec$m, data = dr, keep_objective = TRUE)
    ## The two fits maximise the same function, so they agree to optimizer
    ## tolerance; the OPG at either point must then agree too.
    expect_equal(unname(coef(a)), unname(coef(b)), tolerance = 1e-4)
    sa <- sqrt(diag(vcov(a, type = "bhhh")))
    sb <- sqrt(diag(vcov(b, type = "bhhh")))
    expect_equal(unname(sa), unname(sb), tolerance = 1e-3)
    expect_equal(a$weights, as.numeric(w))
  }
})
