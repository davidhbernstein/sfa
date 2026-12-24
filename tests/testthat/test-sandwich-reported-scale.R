## sandwich::sandwich(), vcovCL() and lmtest::coeftest() on fits whose
## estimation scale is not the reported one (#253). Before, the registered
## methods returned estimation-scale numbers under the reported names.

test_that("sandwich() and vcovCL() match vcov()'s own types, named as coef()", {
  skip_on_cran()
  skip_if_not_installed("sandwich")
  d <- as.data.frame(data_gen_p(
    t = 6, N = 40, rand = 3, sig_u = 0.8, sig_v = 0.3,
    sig_r = 0.3, sig_h = 0.3, cons = 0.5, beta1 = 0.5, beta2 = 0.5,
    eta = 0.1
  ))
  set.seed(3)
  dc <- data.frame(x1 = rnorm(300))
  dc$y <- 1 + 0.5 * dc$x1 + rnorm(300, 0, 0.3) - abs(rnorm(300, 0, 0.6))
  fits <- suppressWarnings(list(
    bc92 = psfm(y_bc92 ~ x1 + x2,
      model_name = "BC92", data = d,
      individual = "name", time = "year", keep_objective = TRUE
    ),
    copsfm = copsfm(y ~ x1, data = dc, copula = "frank", keep_objective = TRUE),
    tthn = ttsfm(y ~ x1, model_name = "TTHN", data = dc, keep_objective = TRUE)
  ))
  for (nm in names(fits)) {
    f <- fits[[nm]]
    ## Each of these fits has a scale map, or the test would show nothing.
    expect_false(is.null(f$par_scale), info = nm)
    G <- suppressWarnings(sandwich::estfun(f))
    expect_identical(colnames(G), names(coef(f)), info = nm)
    expect_equal(suppressWarnings(sandwich::sandwich(f)),
      suppressWarnings(vcov(f, type = "sandwich")),
      tolerance = 1e-8, info = nm
    )
    g <- rep_len(seq_len(10L), nrow(G))
    expect_equal(unname(suppressWarnings(sandwich::vcovCL(f, cluster = g))),
      unname(suppressWarnings(vcov(f, type = "clustered", cluster = g))),
      tolerance = 1e-8, info = nm
    )
  }
  ## The BC92 intercept's robust error was sigma_v's, 0.012 instead of 0.080.
  se <- sqrt(diag(suppressWarnings(sandwich::sandwich(fits$bc92))))
  expect_gt(se[["(Intercept)"]], 0.05)
})
