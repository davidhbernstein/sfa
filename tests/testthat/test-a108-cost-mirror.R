## A108: a cost fit of -y is the mirror of the production fit of y. With the
## starting values oriented and the simulated firm-effect draws following the
## orientation, the cost objective at mirrored parameters IS the production
## objective, and the cost starts are the mirrored production starts, so the
## whole procedure is equivariant: this asserts that property of the
## procedure, not where any optimizer lands.

.mirror <- function(model, formula, d, y, ...) {
  dn <- d
  dn[[y]] <- -dn[[y]]
  p <- suppressWarnings(psfm(formula,
    model_name = model, data = d,
    individual = "name", ...
  ))
  cst <- suppressWarnings(psfm(formula,
    model_name = model, data = dn,
    individual = "name", inefdec = FALSE, ...
  ))
  list(p = p, c = cst)
}

test_that("TRE, TRE_Z and GTRE_Z cost fits mirror the production fits (A108)", {
  skip_on_cran()
  d <- as.data.frame(data_gen_p(
    t = 5, N = 30, rand = 4, sig_u = 1, sig_v = 0.3,
    sig_r = 0.3, sig_h = 0.4, cons = 0.5, beta1 = 0.5, beta2 = 0.5
  ))
  cases <- list(
    list("TRE", y_tre ~ x1 + x2, "y_tre", fr = c("(Intercept)", "x1", "x2")),
    list("TRE_Z", y_tre ~ x1 + x2 | z_gtre, "y_tre", fr = c(
      "(Intercept x)",
      "x1", "x2"
    )),
    list("GTRE_Z", y_gtre_z ~ x1 + x2 | z_gtre | zp_gtre, "y_gtre_z",
      fr = c("(Intercept x)", "x1", "x2")
    )
  )
  for (k in cases) {
    ## A108 is about the simulated draws, so pin simulation (TRE/TRE_Z default
    ## to quadrature since 1.3.0, where the mirror is exact by construction).
    m <- .mirror(k[[1]], k[[2]], d, k[[3]],
      halton_num = 30,
      integration = "simulate"
    )
    bp <- m$p$out[, "par"]
    bc <- m$c$out[, "par"]
    ## GTRE_Z's maximum on this fixture is flat along the sigma_h equation, so
    ## its parameters are compared at 1e-2; its log-likelihood stays strict.
    gz <- k[[1]] == "GTRE_Z"
    expect_equal(unname(bc[k$fr]), unname(-bp[k$fr]),
      tolerance = if (gz) 1e-2 else 1e-5,
      info = k[[1]]
    )
    sc <- setdiff(names(bp), k$fr)
    ## 1e-4 for the scales: TRE_Z's sigr sits on its zero boundary here, and the
    ## flat direction there amplifies last-bit differences between y and -y
    ## arithmetic to ~3e-5 in the z block. Before A108 these were 1e-2 to 1e-1.
    expect_equal(unname(abs(bc[sc])), unname(abs(bp[sc])),
      tolerance = if (gz) 1e-2 else 1e-4,
      info = k[[1]]
    )
    expect_equal(as.numeric(logLik(m$c)), as.numeric(logLik(m$p)),
      tolerance = 1e-7, info = k[[1]]
    )
  }
})

test_that("start_cs() mirrors its moment starts for a cost frontier", {
  d <- rp_a_data(4)
  xv <- c("(Intercept)", "x")
  for (m in c("NR", "NE", "NNAK", "TSL")) {
    p <- sfa:::start_cs(y ~ x, d, xv, 1, m, 2, FALSE, NA, NULL)$start_v
    cc <- sfa:::start_cs(yc ~ x, d, xv, 1, m, 2, FALSE, NA, NULL,
      inefdec_n = -1
    )$start_v
    k <- length(p)
    expect_equal(cc, c(p[1:(k - 2)], -p[(k - 1):k]),
      tolerance = 1e-10,
      info = m
    )
  }
})

test_that("a cost NR, NE and NG fit equals the mirrored production fit", {
  d <- rp_a_data(4)
  for (m in c("NR", "NE")) {
    p <- suppressWarnings(sfm(y ~ x, data = d, model_name = m))
    cc <- suppressWarnings(sfm(yc ~ x,
      data = d, model_name = m,
      inefdec = FALSE
    ))
    expect_equal(-cc$opt$value, -p$opt$value, tolerance = 1e-6, info = m)
    expect_equal(unname(coef(cc)), unname(coef(p)) * c(1, 1, -1, -1),
      tolerance = 1e-3, info = m
    )
  }
  ## The reviewer's repro: the cost NR fit stopped at -214.1150.
  expect_equal(-suppressWarnings(sfm(yc ~ x,
    data = d, model_name = "NR",
    inefdec = FALSE
  ))$opt$value, -204.3164, tolerance = 1e-6)
  skip_on_cran()
  p <- suppressWarnings(sfm(y ~ x, data = d, model_name = "NG"))
  cc <- suppressWarnings(sfm(yc ~ x,
    data = d, model_name = "NG",
    inefdec = FALSE
  ))
  expect_equal(-cc$opt$value, -p$opt$value, tolerance = 1e-5)
})

test_that("GTRE_SEQ2 on a cost frontier mirrors the production fit (B1)", {
  d <- .rpc_b(N = 60, rand = 42)
  d$n_y <- -d$y_gtre
  p <- suppressWarnings(psfm(y_gtre ~ x1 + x2,
    model_name = "GTRE", estimator = "seq2",
    data = d, individual = "name"
  ))
  cst <- suppressWarnings(psfm(n_y ~ x1 + x2,
    model_name = "GTRE", estimator = "seq2",
    data = d, individual = "name", inefdec = FALSE
  ))
  fr <- c("(Intercept)", "x1", "x2")
  sc <- c("gamma_uv", "sigmaSq_uv", "gamma_hr", "sigmaSq_hr")
  expect_equal(unname(cst$out[fr, "par"]), unname(-p$out[fr, "par"]),
    tolerance = 1e-8
  )
  expect_equal(unname(cst$out[sc, "par"]), unname(p$out[sc, "par"]),
    tolerance = 1e-8
  )
  expect_equal(unname(cst$out[, "st_err"]), unname(p$out[, "st_err"]),
    tolerance = 1e-8
  )
  ## Before the fix the cost fit read the positive skew as "no inefficiency".
  expect_gt(cst$out["gamma_uv", "par"], 0.5)
})

test_that(paste0(
  "the GTRE two-step decomposition is equivariant to the ",
  "orientation (B1)"
), {
  set.seed(1)
  e <- rnorm(400, sd = 0.3) - abs(rnorm(400))
  a <- rnorm(80, sd = 0.2) - abs(rnorm(80, sd = 0.4))
  p <- .gtre_two_step(e, a, 1)
  cst <- .gtre_two_step(-e, -a, -1, inefdec_n = -1)
  expect_equal(cst[1:4], p[1:4])
  expect_equal(cst$beta_0, -p$beta_0)
})

test_that("a TFE cost frontier starts from the production-oriented residuals", {
  skip_on_cran()
  d <- as.data.frame(data_gen_p(
    t = 6, N = 40, rand = 11, sig_u = 1, sig_v = 0.6,
    sig_r = 0.4, sig_h = 0.8, cons = 0.5, beta1 = 0.5, beta2 = 0.5
  ))
  d$ny <- -d$y_tfe
  p <- suppressWarnings(psfm(y_tfe ~ x1 + x2, "TFE",
    data = d,
    individual = "name"
  ))
  c <- suppressWarnings(psfm(ny ~ x1 + x2, "TFE",
    data = d, individual = "name",
    inefdec = FALSE
  ))
  ## Before, the cost fit started with lambda near 0 and stayed there
  ## (logLik -272.2 against the production fit's -244.5).
  expect_equal(as.numeric(logLik(c)), as.numeric(logLik(p)), tolerance = 1e-3)
  expect_gt(c$out[1, 1], 1)
})
