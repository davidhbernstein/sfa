## marginal_effects(se = "delta"): standard errors for the effects on E[u] and Var[u].

test_that("se = \"none\" is the default and leaves the result unchanged", {
  skip_on_cran()
  d <- cs_small(N = 300, rand = 1)
  fit <- sfm(y_pcs_z ~ x1 + x2 | z, data = d, model_name = "NHN_Z")
  expect_identical(marginal_effects(fit, se = "none"), marginal_effects(fit))
  expect_identical(marginal_effects(fit, average = TRUE, se = "none"),
                   marginal_effects(fit, average = TRUE))
})

test_that("average effects carry delta-method intervals around the usual estimates", {
  skip_on_cran()
  d <- cs_small(N = 300, rand = 1)
  for (mn in c("NHN_Z", "NE_Z")) {
    y <- if (mn == "NE_Z") "y_pcs_ez" else "y_pcs_z"
    fit <- sfm(stats::as.formula(paste(y, "~ x1 + x2 | z")), data = d, model_name = mn)
    a <- marginal_effects(fit, average = TRUE, se = "delta", level = 0.9)
    expect_s3_class(a, "data.frame")
    expect_identical(names(a), c("effect", "estimate", "se", "lower", "upper"))
    expect_identical(a$effect, c("dE_u.dz", "dVar_u.dz"))
    expect_equal(a$estimate, unname(marginal_effects(fit, average = TRUE)[a$effect]),
                 tolerance = 1e-12, info = mn)
    expect_true(all(is.finite(a$se) & a$se > 0), info = mn)
    q <- stats::qnorm(0.95)
    expect_equal(a$upper - a$estimate, q * a$se, tolerance = 1e-12)
    expect_equal(attr(a, "level"), 0.9)
  }
})

test_that("the delta standard error agrees with a draw from the parameters' normal", {
  skip_on_cran()
  d <- cs_small(N = 300, rand = 1)
  fit <- sfm(y_pcs_z ~ x1 + x2 | z, data = d, model_name = "NHN_Z")
  a <- marginal_effects(fit, average = TRUE, se = "delta")
  map <- sfa:::.sfa_me_param_map(fit, "u")
  V <- vcov(fit)[map$idx, map$idx]
  th <- coef(fit)[map$idx]
  set.seed(42)
  R <- t(chol(V))
  sims <- t(vapply(seq_len(2000), function(r) {
    o <- sfa:::.sfa_me_set_params(fit, map, th + drop(R %*% stats::rnorm(length(th))))
    marginal_effects(o, average = TRUE)[a$effect]
  }, numeric(2)))
  expect_equal(a$se, unname(apply(sims, 2, stats::sd)), tolerance = 0.1)
})

test_that("per-observation effects get se, lower and upper of the same shape", {
  skip_on_cran()
  d <- cs_small(N = 200, rand = 1)
  fit <- sfm(y_pcs_ez ~ x1 + x2 | z, data = d, model_name = "NE_Z")
  m <- marginal_effects(fit, se = "delta")
  base <- marginal_effects(fit)
  expect_equal(as.data.frame(m), as.data.frame(base), ignore_attr = TRUE)
  for (k in c("se", "lower", "upper")) {
    expect_identical(dim(attr(m, k)), c(nrow(d), 2L), info = k)
    expect_identical(names(attr(m, k)), c("dE_u.dz", "dVar_u.dz"), info = k)
  }
  expect_true(all(attr(m, "lower") <= base[, c("dE_u.dz", "dVar_u.dz")]))
})

test_that("both GTRE_Z blocks are covered", {
  skip_on_cran()
  dp <- as.data.frame(data_gen_p(t = 6, N = 60, rand = 1, sig_u = 1, sig_v = 0.3,
                                 sig_r = 0.2, sig_h = 0.4, cons = 0.5,
                                 beta1 = 0.5, beta2 = 0.5, eta = 0.1))
  f <- suppressWarnings(psfm(y_gtre_zz ~ x1 + x2 | z_gtre | zp_gtre,
                             model_name = "GTRE_Z", data = dp,
                             individual = "name", halton_num = 40))
  expect_identical(marginal_effects(f, se = "none"), marginal_effects(f))
  au <- marginal_effects(f, average = TRUE, se = "delta")
  ah <- marginal_effects(f, average = TRUE, component = "h", se = "delta")
  expect_identical(au$effect, c("dE_u.dz_gtre", "dVar_u.dz_gtre"))
  expect_identical(ah$effect, c("dE_h.dzp_gtre", "dVar_h.dzp_gtre"))
  expect_false(isTRUE(all.equal(au$se, ah$se)))
})

test_that("bad level values and fits without a covariance are refused", {
  skip_on_cran()
  d <- cs_small(N = 200, rand = 1)
  fit <- sfm(y_pcs_z ~ x1 + x2 | z, data = d, model_name = "NHN_Z")
  for (lv in list(0, 1, -0.5, 2, NA_real_, c(0.9, 0.95), "0.95")) {
    expect_error(marginal_effects(fit, se = "delta", level = lv), "level")
  }
  expect_error(marginal_effects(fit, se = "bootstrap"), "should be one of")
  nh <- fit
  nh$opt$hessian <- NULL
  nh$std.errors[] <- NA
  expect_error(suppressWarnings(marginal_effects(nh, average = TRUE, se = "delta")),
               "no standard errors for this fit")
})
