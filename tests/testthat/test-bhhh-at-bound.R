## Issue 248: vcov(type = "bhhh") conditions on a parameter at its bound, as
## the Hessian and sandwich covariances do since #239.

test_that("bhhh leaves out a parameter at its bound", {
  skip_on_cran()
  d <- as.data.frame(data_gen_p(
    t = 6, N = 80, rand = 5, sig_u = 0.8, sig_v = 0.3, sig_r = 0.4,
    sig_h = 1e-4, cons = 0.5, beta1 = 0.5, beta2 = 0.5
  ))
  f <- suppressWarnings(psfm(y_gtre ~ x1 + x2,
    model_name = "GTRE", data = d, individual = "name", keep_objective = TRUE
  ))
  expect_identical(f$se_at_bound, "sigh")
  vh <- suppressWarnings(vcov(f))
  vb <- vcov(f, type = "bhhh")
  free <- setdiff(names(coef(f)), "sigh")
  expect_true(all(is.na(vb["sigh", ])) && all(is.na(vb[, "sigh"])))
  expect_true(all(is.finite(vb[free, free])))
  ## OPG and Hessian estimate the same information: same order of magnitude.
  r <- diag(vb)[free] / diag(vh)[free]
  expect_true(all(r > 0.3 & r < 3))
  ## The default vcov() says why sigh is NA, and no longer points to bhhh.
  expect_warning(vcov(f), "sits at its bound")
})

test_that("a fit with no parameter at a bound is unchanged", {
  skip_on_cran()
  d <- as.data.frame(cs_small(N = 300))
  f <- suppressWarnings(sfm(y_pcs ~ x1 + x2,
    data = d, model_name = "NHN", keep_objective = TRUE
  ))
  expect_null(f$se_at_bound)
  G <- sandwich::estfun(f)
  vb <- vcov(f, type = "bhhh")
  expect_true(all(is.finite(vb)))
  expect_equal(unname(vb), unname(solve(crossprod(G))), tolerance = 1e-6)
})
