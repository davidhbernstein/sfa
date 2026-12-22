## A `_Z` model with no determinant block used to fail inside start_cs() with
## R's bare "invalid 'times' argument", and sfm("NHN_Z"/"NE_Z") failed the same
## way when the block came from `uhet` instead of a pipe.

zdat <- function(n = 200, seed = 1) {
  set.seed(seed)
  x <- rnorm(n)
  z <- rnorm(n)
  y <- 1 + x + rnorm(n, sd = .3) - abs(rnorm(n, sd = exp(.2 * z)))
  data.frame(y = y, x = x, z = z)
}

test_that("a _Z model with no determinant block says what is missing", {
  d <- zdat()
  cases <- list(
    NHN_Z = list(
      function() sfm(y ~ x, data = d, model_name = "NHN_Z"), "uhet",
      "\"NHN\""
    ),
    NE_Z = list(
      function() sfm(y ~ x, data = d, model_name = "NE_Z"), "uhet",
      "\"NE\""
    ),
    ZISF_Z = list(
      function() zsfm(y ~ x, data = d, model_name = "ZISF_Z"),
      "ghet", "\"ZISF\""
    ),
    LCM_Z = list(
      function() lcsfm(y ~ x, data = d, model_name = "LCM_Z"),
      "classhet", "\"LCM\""
    )
  )
  for (m in names(cases)) {
    cs <- cases[[m]]
    err <- tryCatch(cs[[1]](), error = function(e) conditionMessage(e))
    expect_match(err, paste0("model_name = \"", m, "\" needs determinants"),
      fixed = TRUE, info = m
    )
    expect_match(err, paste0(cs[[2]], " = ~ z"), fixed = TRUE, info = m)
    expect_match(err, cs[[3]], fixed = TRUE, info = m)
    expect_false(grepl("invalid 'times'", err, fixed = TRUE), info = m)
  }
})

test_that("the check is skipped once the block is given either way", {
  f <- y ~ x | z
  for (m in c("NHN_Z", "NE_Z", "ZISF_Z", "LCM_Z")) {
    expect_true(.check_model_formula_pipes(f, m), info = m)
  }
  expect_true(.check_model_formula_pipes(y ~ x, "NHN_Z", named_z = TRUE))
  ## Models whose segment is optional are untouched.
  for (m in c("TRE_Z", "GTRE_Z", "FD", "TTNE", "NHN")) {
    expect_true(.check_model_formula_pipes(y ~ x, m), info = m)
  }
})

test_that(paste0(
  "sfm(\"NHN_Z\"/\"NE_Z\", uhet = ) fits, on the same engine ",
  "as the base model"
), {
  ## With `uhet` the fit runs on the heteroskedastic engine, whose family is the
  ## same for NHN_Z and NHN, so the two calls are one computation.
  d <- zdat()
  for (pair in list(c("NHN_Z", "NHN"), c("NE_Z", "NE"))) {
    a <- suppressWarnings(sfm(y ~ x, data = d, model_name = pair[1], uhet = ~z))
    b <- suppressWarnings(sfm(y ~ x, data = d, model_name = pair[2], uhet = ~z))
    expect_identical(coef(a), coef(b), info = pair[1])
    expect_identical(a$model_name, pair[1])
  }
})
