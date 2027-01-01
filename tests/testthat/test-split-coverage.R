## Branches of sfm() and psfm() that no other test ran on main 7afee6b
## (covr, list item 1). The split is checked by comparing fits across the suite.

sc_panel <- function(n_firm, n_t, seed, intercept = 1) {
  set.seed(seed)
  id <- rep(seq_len(n_firm), each = n_t)
  tt <- rep(seq_len(n_t), n_firm)
  x <- rnorm(n_firm * n_t)
  z <- rnorm(n_firm * n_t)
  w <- rep(rnorm(n_firm), each = n_t)
  r <- rep(rnorm(n_firm, 0, 0.3), each = n_t)
  h <- rep(abs(rnorm(n_firm, 0, 0.4)), each = n_t)
  v <- rnorm(n_firm * n_t, 0, 0.2)
  u <- abs(rnorm(n_firm * n_t, 0, 0.3))
  data.frame(id, tt, y = intercept + 0.5 * x + r - h + v - u, x, z, w)
}

sc_cross <- function(n, seed, sign = 1, intercept = 1) {
  set.seed(seed)
  x <- rnorm(n)
  u <- abs(rnorm(n, 0, 0.4))
  data.frame(y = intercept + 0.5 * x + rnorm(n, 0, 0.2) - sign * u, x)
}

test_that("sfm() with PSopt and no Hessian returns the psoptim point", {
  d <- sc_cross(120, 11)
  f <- sfm(y ~ x,
    model_name = "NHN", data = d, optHessian = FALSE,
    PSopt = TRUE
  )
  expect_true(all(is.na(f$out[, "st_err"])))
  expect_true(is.finite(as.numeric(logLik(f))))
  expect_equal(rownames(f$out), c("lambda", "sigma", "(Intercept)", "x"))
})

test_that("sfm(\"NHN\") fits a frontier with no intercept", {
  d <- sc_cross(120, 12, intercept = 0)
  f <- suppressWarnings(sfm(y ~ x - 1, model_name = "NHN", data = d))
  expect_equal(rownames(f$out), c("lambda", "sigma", "x"))
  expect_true(is.finite(as.numeric(logLik(f))))
  expect_lt(abs(coef(f)[["x"]] - 0.5), 0.15)
})

test_that("sfm(estimator = \"acols\") warns on wrong skew", {
  set.seed(11)
  x <- rnorm(120)
  v <- rnorm(120, 0, 0.1)
  u <- abs(rnorm(120, 0, 0.6))
  d <- data.frame(y = 1 + 0.5 * x + v + u, x)
  expect_warning(
    sfm(y ~ x, model_name = "NHN", data = d, estimator = "acols"),
    "absolute-moment"
  )
})

test_that("psfm(\"GTRE_Z\") from start_val reports OPG and sandwich errors", {
  skip_on_cran()
  d <- sc_panel(30, 4, 1)
  sv <- c(0.2, 0.3, 1, 0.5, log(0.09), 0, log(0.16), 0)
  f <- suppressWarnings(psfm(y ~ x | z | w,
    model_name = "GTRE_Z", data = d,
    individual = "id", time = "tt", start_val = sv, OPG_calc = TRUE
  ))
  expect_equal(dim(f$out_opg), c(8L, 3L))
  expect_equal(dim(f$out_sandwich), c(8L, 3L))
  expect_true(is.finite(f$out_opg["x", 2]))
  expect_true(is.finite(f$out_sandwich["x", 2]))
  expect_equal(unname(f$out_opg[, 1]), unname(f$out[, 1]))
})

test_that("psfm(\"GTRE_Z\") fits with no frontier or sigma_u intercept", {
  skip_on_cran()
  d <- sc_panel(30, 4, 2, intercept = 0)
  f <- suppressWarnings(psfm(y ~ x - 1 | -1 + z | w,
    model_name = "GTRE_Z", data = d,
    individual = "id", time = "tt"
  ))
  expect_false(any(c("(Intercept x)", "(Intercept u)") %in% rownames(f$out)))
  expect_true(is.finite(as.numeric(logLik(f))))
})

test_that("psfm(\"TRE_Z\", vhet =) takes start_val and keeps its objective", {
  skip_on_cran()
  d <- sc_panel(40, 4, 1)
  expect_error(
    psfm(y ~ x | z,
      model_name = "TRE_Z", vhet = ~w, data = d,
      individual = "id", time = "tt", start_val = c(0.2, 0.3)
    ),
    "needs 7 values"
  )
  f <- suppressWarnings(psfm(y ~ x | z,
    model_name = "TRE_Z", vhet = ~w, data = d,
    individual = "id", time = "tt",
    start_val = c(log(0.04), 0, 0.3, 1, 0.5, log(0.09), 0),
    keep_objective = TRUE
  ))
  expect_true(is.function(f$objective))
  expect_true(is.finite(as.numeric(logLik(f))))
})

test_that("psfm() PL80 and BC92 with PSopt and no Hessian", {
  skip_on_cran()
  d <- sc_panel(40, 4, 1)
  for (m in c("PL80", "BC92")) {
    f <- suppressWarnings(psfm(y ~ x,
      model_name = m, data = d,
      individual = "id", time = "tt", optHessian = FALSE, PSopt = TRUE
    ))
    expect_true(all(is.na(f$out[, "st_err"])), info = m)
    expect_true(is.finite(as.numeric(logLik(f))), info = m)
  }
})

test_that("psfm(\"FD\") takes a firm with two periods and refuses one", {
  d <- sc_panel(40, 4, 1)
  d2 <- d[!(d$id == 3 & d$tt > 2), ]
  f <- suppressWarnings(psfm(y ~ x | z,
    model_name = "FD", data = d2,
    individual = "id", time = "tt"
  ))
  expect_true(is.finite(as.numeric(logLik(f))))
  d1 <- d[!(d$id == 3 & d$tt > 1), ]
  expect_error(
    psfm(y ~ x | z,
      model_name = "FD", data = d1, individual = "id",
      time = "tt"
    ),
    "only one usable observation"
  )
})

test_that("psfm(\"GTRE_SEQ2\") by name reports the step-two variances", {
  d <- sc_panel(40, 6, 3)
  f <- suppressWarnings(psfm(y ~ x,
    model_name = "GTRE_SEQ2", data = d,
    individual = "id", time = "tt"
  ))
  expect_equal(
    rownames(f$out)[1:4],
    c("gamma_uv", "sigmaSq_uv", "gamma_hr", "sigmaSq_hr")
  )
})

test_that("psfm() refuses an unbalanced GTRE_FML panel and a string vhet", {
  d <- sc_panel(40, 4, 1)
  d2 <- d[!(d$id == 3 & d$tt > 2), ]
  expect_error(
    psfm(y ~ x,
      model_name = "GTRE_FML", data = d2, individual = "id",
      time = "tt"
    ),
    "balanced panel"
  )
  expect_error(
    psfm(y ~ x,
      model_name = "TRE", vhet = "w", data = d,
      individual = "id", time = "tt"
    ),
    "one-sided formula"
  )
})
