## Issue 176: sfm(corner = "always") also checks the sigma_v -> 0 corner for
## fits that end inside. The default must stay exactly as it was.

.corner_data <- function(s, N = 200, sv = 0.02) {
  as.data.frame(data_gen_cs(
    N = N, rand = s, sig_u = 1, sig_v = sv, cons = 0.5,
    beta1 = 0.5, beta2 = 0.5, a = 5, mu = 0.5
  ))
}

test_that(paste0(
  "corner = \"collapsed\" is the default and leaves the fit ",
  "unchanged"
), {
  skip_on_cran()
  d <- .corner_data(2)
  for (m in c("NHN", "NE")) {
    fo <- if (m == "NHN") y_pcs ~ x1 + x2 else y_pcs_e ~ x1 + x2
    a <- suppressWarnings(sfm(fo, data = d, model_name = m))
    b <- suppressWarnings(sfm(fo,
      data = d, model_name = m,
      corner = "collapsed"
    ))
    expect_identical(a$coefficients, b$coefficients)
    expect_identical(a$opt$value, b$opt$value)
    expect_identical(a$std.errors, b$std.errors)
    expect_null(a$corner)
  }
  dp <- as.data.frame(data_gen_p(
    t = 5, N = 40, rand = 4, sig_u = 1, sig_v = 0.3,
    sig_r = 0.2, sig_h = 0.4, cons = 0.5, beta1 = 0.5, beta2 = 0.5
  ))
  a <- suppressWarnings(sfm(y_gtre ~ x1 + x2, data = dp, model_name = "NHN"))
  b <- suppressWarnings(sfm(y_gtre ~ x1 + x2,
    data = dp, model_name = "NHN",
    corner = "collapsed"
  ))
  expect_identical(a$coefficients, b$coefficients)
  expect_identical(a$opt$value, b$opt$value)
  expect_error(sfm(y_pcs ~ x1 + x2, data = d, corner = "sometimes"), paste0(
    "should be ",
    "one of"
  ))
})

test_that("corner = \"always\" refuses the fits it does not cover", {
  d <- .corner_data(2)
  expect_error(
    sfm(y_pcs ~ x1 + x2, data = d, vhet = ~x1, corner = "always"),
    "corner = \"always\" is not available"
  )
  expect_error(
    sfm(y_pcs ~ x1 + x2, data = d, robust = "mlqe", corner = "always"),
    "corner = \"always\" is not available"
  )
})

test_that("corner = \"always\" moves an interior NHN fit to a higher corner", {
  skip_on_cran()
  ## Seed 1: the default stops at lambda near 39; the corner is about 1.3
  ## higher.
  d <- .corner_data(1)
  a <- suppressWarnings(sfm(y_pcs ~ x1 + x2, data = d, model_name = "NHN"))
  expect_warning(
    b <- sfm(y_pcs ~ x1 + x2, data = d, model_name = "NHN", corner = "always"),
    "collapsed to its lower bound"
  )
  expect_false(isTRUE(a$sigma_v_at_bound))
  expect_gt(as.numeric(logLik(b)) - as.numeric(logLik(a)), 1)
  expect_true(b$corner$walked)
  expect_true(b$corner$adopted)
  expect_true(b$corner$moved)
  expect_equal(b$corner$interior_loglik, as.numeric(logLik(a)),
    tolerance = 1e-6
  )
  expect_equal(b$corner$corner_loglik, as.numeric(logLik(b)), tolerance = 1e-8)
  expect_true(b$sigma_v_at_bound)
  expect_true(all(is.na(b$out[, 2])))
  expect_true(all(is.na(suppressWarnings(vcov(b)))))
  expect_output(print(b))
  expect_output(print(summary(b)))
  e <- efficiency(b)
  expect_true(all(is.finite(e) | is.na(e)))
  expect_true(all(e[is.finite(e)] > 0 & e[is.finite(e)] <= 1))
})

test_that("corner = \"always\" never lowers the likelihood", {
  skip_on_cran()
  spec <- list(
    NHN = y_pcs ~ x1 + x2, NE = y_pcs_e ~ x1 + x2, NU = y_pcs_u ~ x1 + x2,
    NHN_Z = y_pcs_z ~ x1 + x2 | z
  )
  for (s in 2:3) {
    d <- .corner_data(s, sv = 0.1)
    for (m in names(spec)) {
      a <- suppressWarnings(sfm(spec[[m]], data = d, model_name = m))
      b <- suppressWarnings(sfm(spec[[m]],
        data = d, model_name = m,
        corner = "always"
      ))
      expect_gte(as.numeric(logLik(b)), as.numeric(logLik(a)) - 1e-8)
      expect_type(b$corner$adopted, "logical")
      if (!isTRUE(b$corner$moved)) {
        expect_identical(
          a$coefficients,
          b$coefficients
        )
      }
    }
  }
})

test_that("corner = \"always\" changes nothing for NR and NTN", {
  skip_on_cran()
  d <- .corner_data(3, N = 150, sv = 0.5)
  a <- suppressWarnings(sfm(y_pcs_tn ~ x1 + x2, data = d, model_name = "NTN"))
  b <- suppressWarnings(sfm(y_pcs_tn ~ x1 + x2,
    data = d, model_name = "NTN",
    corner = "always"
  ))
  expect_identical(a$coefficients, b$coefficients)
  expect_identical(a$opt$value, b$opt$value)
  expect_false(b$corner$walked)
})

test_that(paste0(
  "corner = \"always\" keeps a higher interior point as an ",
  "interior fit"
), {
  skip_on_cran()
  ## The walk ends with sigma_v free, so it can return a better point that is
  ## not at the corner. That point keeps its standard errors and no corner flag.
  d <- .corner_data(11, N = 400, sv = 0.3)
  a <- suppressWarnings(sfm(y_pcs_e ~ x1 + x2, data = d, model_name = "NE"))
  real_search <- sfa:::.sv_corner_search
  local_mocked_bindings(
    .sv_corner_probe = function(...) NULL,
    .sv_corner_search = function(fn, opt, ..., interior = FALSE) {
      if (!isTRUE(interior)) {
        return(real_search(fn, opt, ..., interior = interior))
      }
      list(par = opt$par, value = opt$value - 0.01)
    }
  )
  b <- sfm(y_pcs_e ~ x1 + x2, data = d, model_name = "NE", corner = "always")
  expect_true(b$corner$walked)
  expect_false(b$corner$moved)
  expect_false(b$corner$adopted)
  expect_true(b$corner$improved)
  expect_false(isTRUE(b$sigma_v_at_bound))
  expect_true(all(is.finite(b$std.errors)))
  expect_equal(b$std.errors, a$std.errors, tolerance = 1e-6)
})

test_that("corner = \"always\" refuses every model it cannot walk (#226)", {
  d <- .corner_data(2)
  covered <- c(
    "NHN", "NE", "NU", "NGE", "TSL", "tHN", "THT", "NHN_Z", "NE_Z", "NR", "NTN"
  )
  for (m in setdiff(eval(formals(sfm)$model_name), covered)) {
    expect_error(
      sfm(y_pcs ~ x1 + x2, data = d, model_name = m, corner = "always"),
      "corner = \"always\" is not available for model_name",
      info = m
    )
  }
})
