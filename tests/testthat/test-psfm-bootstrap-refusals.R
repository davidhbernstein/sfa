## psfm_bootstrap() refusals that stop before any refit (#178). A stub list
## stands in for the fit, since every check here reads only its fields.

.pb_stub <- function(model_name = "TRE", call = NULL) {
  list(out = matrix(0, 1, 1), data = data.frame(), formula = y ~ x,
    model_name = model_name, call = call)
}

test_that("psfm_bootstrap() names the fields a fit object lacks", {
  expect_error(psfm_bootstrap(list(out = 1), numCores = 1, BOOT = 2,
    individual = "id", inefdec = TRUE),
  "psfm_object is missing required component(s): data, formula, model_name",
  fixed = TRUE)
})

test_that("psfm_bootstrap() asks for inefdec when the fit's call no longer evaluates", {
  f <- .pb_stub(call = quote(psfm(y ~ x, inefdec = .no_such_object_178)))
  expect_error(psfm_bootstrap(f, numCores = 1, BOOT = 2, individual = "id"),
    "`inefdec` was not supplied, and the value used", fixed = TRUE)
  g <- .pb_stub(call = quote(psfm(y ~ x, inefdec = "yes")))
  expect_error(psfm_bootstrap(g, numCores = 1, BOOT = 2, individual = "id"),
    "recovered `inefdec` is not TRUE or FALSE", fixed = TRUE)
})

test_that("psfm_bootstrap() names a required argument that is missing", {
  f <- .pb_stub()
  expect_error(psfm_bootstrap(f, BOOT = 2, individual = "id", inefdec = TRUE),
    "`numCores` has no default and was not supplied", fixed = TRUE)
  expect_error(psfm_bootstrap(f, numCores = 1, individual = "id", inefdec = TRUE),
    "`BOOT` has no default and was not supplied", fixed = TRUE)
  expect_error(psfm_bootstrap(f, numCores = 1, BOOT = 2, inefdec = TRUE),
    "`individual` has no default and was not supplied", fixed = TRUE)
})

test_that("psfm_bootstrap() refuses a model it cannot resample", {
  for (m in c("PL80", "BC92", "GTRE_SEQ1")) {
    expect_error(psfm_bootstrap(.pb_stub(m), numCores = 1, BOOT = 2,
      individual = "id", inefdec = TRUE),
    paste0("does not support model_name = '", m, "'"), fixed = TRUE)
  }
})
