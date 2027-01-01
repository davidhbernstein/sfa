## A transformed response (log(y) ~ ...) must be fitted as transformed. Until
## 1.3.0 every entry point built on data_proc() took the response as
## all.vars(formula)[1] -- the raw column -- while the regressors went through
## model.frame(), so log(q) ~ log(K) fitted q in levels on log(K).

expect_same_fit <- function(a, b, tol = 1e-6) {
  expect_equal(unname(a$coefficients), unname(b$coefficients), tolerance = tol)
  expect_equal(-a$opt$value, -b$opt$value, tolerance = tol)
}

test_that(".response_name() keeps a transformed left-hand side as written", {
  expect_identical(.response_name(y ~ x), "y")
  expect_identical(.response_name(log(q) ~ log(K) | z), "log(q)")
  expect_identical(.response_name(.plain_response(log(q) ~ x | z)), ".sfa_y")
  expect_identical(.plain_response(y ~ x | z), y ~ x | z)
  d <- .add_response_column(log(q) ~ x, data.frame(q = c(1, exp(2)), x = 1:2))
  expect_equal(d[["log(q)"]], c(0, 2))
})

test_that("psfm() fits log(y) ~ x as the pre-transformed y ~ x", {
  skip_on_cran()
  d <- panel_small(t = 6, N = 50)
  d$ey <- exp(d$y_ssfe)
  d$l_ey <- log(d$ey)
  d$eyt <- exp(d$y_tfe)
  d$l_eyt <- log(d$eyt)
  d$eyb <- exp(d$y_bc92)
  d$l_eyb <- log(d$eyb)
  expect_same_fit(
    psfm(log(ey) ~ x1 + x2, model_name = "PL80", data = d, individual = "name"),
    psfm(l_ey ~ x1 + x2, model_name = "PL80", data = d, individual = "name")
  )
  expect_same_fit(
    psfm(log(eyb) ~ x1 + x2,
      model_name = "BC92", data = d,
      individual = "name", time = "year"
    ),
    psfm(l_eyb ~ x1 + x2,
      model_name = "BC92", data = d,
      individual = "name", time = "year"
    )
  )
  ## The TFE family reads the response by name inside its own starting values.
  expect_same_fit(
    fit_tfe_quietly(psfm(log(eyt) ~ x1_w + x2_w,
      model_name = "TFE_WMLE",
      data = d, individual = "name"
    )),
    fit_tfe_quietly(psfm(l_eyt ~ x1_w + x2_w,
      model_name = "TFE_WMLE", data = d,
      individual = "name"
    ))
  )
})

test_that(paste0(
  "psfm() on USUtilities: log() in the formula equals ",
  "pre-logged columns"
), {
  skip_on_cran()
  data(USUtilities, package = "sfa", envir = environment())
  U <- as.data.frame(USUtilities)
  # F is a column of U (the data), not FALSE.
  # nolint start: T_and_F_symbol_linter.
  U <- transform(U, lq = log(q), lK = log(K), lL = log(L), lF = log(F))
  # nolint end
  a <- psfm(log(q) ~ log(K) + log(L) + log(F),
    model_name = "PL80", data = U, individual = "firmID"
  )
  b <- psfm(lq ~ lK + lL + lF,
    model_name = "PL80", data = U,
    individual = "firmID"
  )
  expect_same_fit(a, b)
  expect_lt(max(abs(a$coefficients)), 100)
})

test_that(paste0(
  "sfm(), zsfm(), ttsfm() and lcsfm() fit a transformed ",
  "response as transformed"
), {
  skip_on_cran()
  d <- cs_small()
  d$ey <- exp(d$y_pcs)
  d$l_ey <- log(d$ey)
  d$ez <- exp(d$y_pcs_z)
  d$l_ez <- log(d$ez)
  d$eyz <- exp(d$y_zisf)
  d$l_eyz <- log(d$eyz)
  d$eyt <- exp(d$y_ttne)
  d$l_eyt <- log(d$eyt)
  expect_same_fit(
    sfm(log(ey) ~ x1 + x2, model_name = "NHN", data = d),
    sfm(l_ey ~ x1 + x2, model_name = "NHN", data = d)
  )
  expect_same_fit(
    suppressWarnings(sfm(log(ez) ~ x1 + x2 | z,
      model_name = "NHN_Z",
      data = d
    )),
    suppressWarnings(sfm(l_ez ~ x1 + x2 | z, model_name = "NHN_Z", data = d))
  )
  expect_same_fit(
    suppressWarnings(zsfm(log(eyz) ~ x1 + x2, data = d)),
    suppressWarnings(zsfm(l_eyz ~ x1 + x2, data = d))
  )
  expect_same_fit(
    suppressWarnings(ttsfm(log(eyt) ~ x1 + x2, model_name = "TTNE", data = d)),
    suppressWarnings(ttsfm(l_eyt ~ x1 + x2, model_name = "TTNE", data = d))
  )
  expect_same_fit(
    suppressWarnings(lcsfm(log(ey) ~ x1 + x2, data = d)),
    suppressWarnings(lcsfm(l_ey ~ x1 + x2, data = d))
  )
})

test_that("residuals() of a log-response fit are on the log scale", {
  skip_on_cran()
  d <- cs_small()
  d$ey <- exp(d$y_pcs)
  d$l_ey <- log(d$ey)
  a <- sfm(log(ey) ~ x1 + x2, model_name = "NHN", data = d)
  b <- sfm(l_ey ~ x1 + x2, model_name = "NHN", data = d)
  expect_equal(residuals(a), residuals(b), tolerance = 1e-6)
})

test_that("gof_test() bootstraps a log-response fit on the fitted scale", {
  skip_on_cran()
  d <- cs_small()
  d$ey <- exp(d$y_pcs)
  d$l_ey <- log(d$ey)
  a <- sfm(log(ey) ~ x1 + x2, model_name = "NHN", data = d)
  b <- sfm(l_ey ~ x1 + x2, model_name = "NHN", data = d)
  expect_equal(gof_test(a, B = 5, seed = 1), gof_test(b, B = 5, seed = 1))
})

test_that("an I() response fits as the same column made by hand (B12)", {
  skip_on_cran()
  d <- .rpc_b()
  d$ny_tfe <- -d$y_tfe
  d$ny_ssfe <- -d$y_ssfe
  d$ny_tre <- -d$y_tre
  cases <- list(
    list("SSFE", I(-y_ssfe) ~ x1 + x2, ny_ssfe ~ x1 + x2),
    list("SSRE", I(-y_ssfe) ~ x1 + x2, ny_ssfe ~ x1 + x2),
    list("TFE_WMLE", I(-y_tfe) ~ x1_w + x2_w, ny_tfe ~ x1_w + x2_w),
    list("TRE", I(-y_tre) ~ x1 + x2, ny_tre ~ x1 + x2)
  )
  for (k in cases) {
    a <- suppressWarnings(psfm(k[[2]],
      model_name = k[[1]], data = d, individual = "name",
      inefdec = FALSE
    ))
    b <- suppressWarnings(psfm(k[[3]],
      model_name = k[[1]], data = d, individual = "name",
      inefdec = FALSE
    ))
    expect_equal(a$out, b$out, tolerance = 1e-8, info = k[[1]])
    expect_equal(suppressMessages(efficiency(a)),
      suppressMessages(efficiency(b)),
      tolerance = 1e-8, info = k[[1]]
    )
    expect_equal(unname(residuals(a)), unname(residuals(b)),
      tolerance = 1e-8,
      info = k[[1]]
    )
    ## The user's label is kept for display.
    expect_identical(deparse(a$formula[[2]]), deparse(k[[2]][[2]]),
      info = k[[1]]
    )
  }
})

test_that("log(y) ~ . does not put log(y) on its own right-hand side", {
  set.seed(1)
  n <- 200
  d <- data.frame(x = rnorm(n), w = rnorm(n))
  d$y <- exp(1 + 0.5 * d$x + 0.2 * d$w + rnorm(n, 0, 0.2) - abs(rnorm(
    n, 0,
    0.4
  )))
  f <- sfm(log(y) ~ ., data = d, model_name = "NHN")
  g <- sfm(log(y) ~ x + w, data = d, model_name = "NHN")
  expect_equal(coef(f), coef(g))
  expect_equal(fitted(f), fitted(g))
  expect_equal(predict(f, newdata = d[1:3, c("x", "w")]), fitted(g)[1:3])
  ## The expansion is the one terms() gives, so it still excludes the response.
  expect_identical(
    sfa:::.expand_dot(log(y) ~ ., d),
    stats::formula(stats::terms(log(y) ~ ., data = d))
  )
  expect_identical(sfa:::.expand_dot(y ~ x, d), y ~ x)
  ## Another entry point through data_proc().
  z1 <- suppressWarnings(zsfm(log(y) ~ .,
    data = d[c("y", "x", "w")],
    model_name = "ZISF"
  ))
  expect_false(any(grepl("log(y)", names(coef(z1)), fixed = TRUE)))
})
