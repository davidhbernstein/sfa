## start_from: seed a hard model from a simpler fit already in hand (G2/I3).

sf_data <- function(seed, n = 300) {
  set.seed(seed)
  x1 <- rnorm(n)
  x2 <- rnorm(n)
  y <- 2 + 0.5 * x1 + 0.5 * x2 + rnorm(n, 0, 0.3) - rgamma(n,
    shape = 2,
    scale = 0.4
  )
  data.frame(y = y, x1 = x1, x2 = x2)
}

test_that(paste0(
  "matching is by NAME, so shared scale names carry and ",
  "others do not"
), {
  skip_on_cran()
  d <- sf_data(1)
  ne <- sfm(y ~ x1 + x2, model_name = "NE", data = d)
  nhn <- sfm(y ~ x1 + x2, model_name = "NHN", data = d)

  ## NE and NG both call their scales sigv/sigu, so five of six carry.
  expect_message(
    sfm(y ~ x1 + x2, model_name = "NG", data = d, start_from = ne),
    "carried 5 of 6"
  )
  ## NHN calls them lambda/sigma. Those must NOT be poured into NG's sigv/sigu
  ## -- a positional copy would slide a variance ratio into a standard
  ## deviation. Only the three frontier coefficients are shared.
  expect_message(
    sfm(y ~ x1 + x2, model_name = "NG", data = d, start_from = nhn),
    "carried 3 of 6"
  )
  ## NHN -> NTN shares lambda and sigma, which is the documented idiom.
  expect_message(
    sfm(y ~ x1 + x2, model_name = "NTN", data = d, start_from = nhn),
    "carried 5 of 6"
  )
})

test_that("seeding never makes the fit worse", {
  skip_on_cran()
  ## "Never worse" is the only property of start_from that holds everywhere, so
  ## it is the only one asserted. The SIZE of any rescue does not travel: over
  ## seeds 1-40 on this machine, thirty-nine give an indistinguishable optimum
  ## either way and seed 4 gains 176.70 log-likelihood points. On the CI
  ## platforms seed 4 converges to the same optimum from both starts. Asserting
  ## the gain would pin a BLAS/optimizer path rather than the feature.
  ##
  ## Re-derived 2026-09-04. An earlier version of this comment said seeds 7 and
  ## 10 made the UNSEEDED fit fail outright in optim. That is no longer true:
  ## the I12 guard in opts.R catches a non-finite third-stage objective and
  ## falls back, and all forty seeds now converge from both starts. What
  ## remains is the quiet one -- seed 4 converging to a much worse optimum with
  ## nothing in the returned object to flag it.
  ##
  ## The error-tolerating branch below is KEPT even though nothing currently
  ## triggers it: it exists so that NG's start-value fragility cannot be misread
  ## as a start_from defect on some other platform, and that reason has not
  ## expired just because this machine no longer reproduces the failure.
  ll <- function(e) if (inherits(e, "error")) NA_real_ else -e$opt$value
  for (s in c(1, 2, 4)) {
    d <- sf_data(s)
    ne <- sfm(y ~ x1 + x2, model_name = "NE", data = d)
    a <- tryCatch(sfm(y ~ x1 + x2, model_name = "NG", data = d),
      error = function(e) e
    )
    b <- tryCatch(
      suppressMessages(
        sfm(y ~ x1 + x2, model_name = "NG", data = d, start_from = ne)
      ),
      error = function(e) e
    )
    expect_false(inherits(b, "error"))
    ## 0.01, not 1e-6: since gap A40 both starts reach the same optimum here,
    ## and two optimizer runs to one optimum agree only to their convergence
    ## precision -- 7e-4 apart on the macOS runner for seed 4. A worse optimum
    ## is far larger: the rescue this test exists for was 176 points.
    if (!is.na(ll(a))) expect_gte(ll(b), ll(a) - 0.01)
  }
})

test_that("start_from rejects what is not a fit", {
  d <- sf_data(2)
  expect_error(
    sfm(y ~ x1 + x2, model_name = "NG", data = d, start_from = list(a = 1)),
    "must be a fitted"
  )
  expect_error(
    sfm(y ~ x1 + x2, model_name = "NG", data = d, start_from = 1:5),
    "must be a fitted"
  )
})

test_that("start_val is honoured and start_from refused by the het fitter", {
  set.seed(14)
  n <- 300
  x <- runif(n)
  z <- rnorm(n)
  d <- data.frame(
    y = 1 + 0.5 * x + rnorm(n, 0, 0.3) - abs(rnorm(n, 0, 0.5)),
    x = x, z = z
  )
  expect_error(sfm(y ~ x,
    model_name = "NTN", muhet = ~z, data = d,
    start_val = rep(99, 17)
  ), "must be 6 finite numbers")
  g <- sfm(y ~ x, model_name = "NHN", data = d)
  expect_error(
    sfm(y ~ x, model_name = "NHN", vhet = ~z, data = d, start_from = g),
    "`start_from` cannot be combined"
  )
  a <- sfm(y ~ x, model_name = "NHN", vhet = ~z, data = d)
  b <- sfm(y ~ x,
    model_name = "NHN", vhet = ~z, data = d,
    start_val = unname(coef(a))
  )
  expect_equal(b$opt$value, a$opt$value, tolerance = 1e-6)
})

test_that(paste0(
  "ttsfm() and lcsfm() refuse a start_val of the wrong ",
  "length with a message"
), {
  d <- rp_m_data(8, n = 100)
  expect_error(
    ttsfm(y ~ x, "TTNE", data = d, start_val = c(1, 2)),
    "must be 5 finite numbers"
  )
  expect_error(
    lcsfm(y ~ x, "LCM", data = d, start_val = c(1, 2)),
    "must be 9 finite numbers"
  )
  expect_error(
    lcsfm(y ~ x, "LCM_CN", data = d, start_val = c(1, 2)),
    "must be 6 finite numbers"
  )
})

test_that("psfm() says when it ignores start_val", {
  d <- .rpe_a_panel(t = 5, N = 30, rand = 11)
  sv <- c(1, 1, 1, .5, .3, .1)
  warns <- function(expr) {
    w <- character(0)
    val <- withCallingHandlers(expr, warning = function(cnd) {
      w <<- c(w, conditionMessage(cnd))
      invokeRestart("muffleWarning")
    })
    list(value = val, warnings = w)
  }
  ## "GTRE_SEQ1"/"GTRE_SEQ2" stopped with "NAs are not allowed in subscripted
  ## assignments" / "argument is of length zero".
  for (m in c("GTRE_SEQ1", "GTRE_SEQ2")) {
    r <- warns(psfm(y_gtre ~ x1 + x2, m,
      data = d, individual = "name",
      start_val = sv
    ))
    expect_true(any(grepl("`start_val` is ignored", r$warnings, fixed = TRUE)))
    ref <- suppressWarnings(psfm(y_gtre ~ x1 + x2, m,
      data = d,
      individual = "name"
    ))
    expect_equal(r$value$out, ref$out)
  }
  for (m in c("SSFE", "SSRE", "CSS")) {
    r <- warns(psfm(y_gtre ~ x1 + x2, m,
      data = d, individual = "name", time = "year",
      start_val = sv, trace = 0
    ))
    expect_true(any(grepl("`start_val` is ignored", r$warnings, fixed = TRUE)))
  }
})

test_that("sfm() refuses a start_val of the wrong length with a message", {
  skip_on_cran()
  set.seed(1)
  d <- data.frame(x1 = rnorm(150))
  d$y <- 1 + 0.5 * d$x1 + rnorm(150, 0, 0.3) - abs(rnorm(150, 0, 0.5))
  expect_error(
    sfm(y ~ x1, data = d, model_name = "NE", start_val = c(0.3, 0.5, 1)),
    "`start_val` has length 3, but this fit has 4 parameters: sigv, sigu"
  )
  expect_error(
    sfm(y ~ x1, data = d, model_name = "NHN", start_val = c(1, 0.5, 1, 0.5, 9)),
    "`start_val` has length 5, but this fit has 4 parameters"
  )
  ## The right length still fits.
  f <- sfm(y ~ x1, data = d, model_name = "NE", start_val = c(0.3, 0.5, 1, 0.5))
  expect_length(coef(f), 4L)
})

test_that(paste0(
  "ivsfm() and selsfm(greene) refuse a numeric start_val ",
  "they would ignore"
), {
  d <- data.frame(
    y = rnorm(20), x1 = rnorm(20), x2 = rnorm(20), w = rnorm(20),
    s = rep(0:1, 10), z = rnorm(20)
  )
  expect_error(
    ivsfm(y ~ x1 + x2, ~x2, ~w, data = d, start_val = c(1, 2)),
    "cannot be supplied"
  )
  expect_error(
    selsfm(s ~ z, y ~ x1, data = d, start_val = c(1, 2)),
    "cannot be supplied"
  )
})

test_that("psfm() names the parameters when start_val has the wrong length", {
  skip_on_cran()
  dp <- data_gen_p(
    t = 5, N = 60, rand = 1, sig_u = .5, sig_v = .3, sig_r = .2,
    sig_h = .2, cons = 1, beta1 = .5, beta2 = .3
  )
  for (m in c("TRE", "TFE", "FD")) {
    expect_error(
      suppressWarnings(psfm(y_tre ~ x1 + x2, m, dp,
        individual = "name",
        time = "year", start_val = c(.5, .5, .5)
      )),
      "`start_val` has length 3, but this model has",
      info = m
    )
  }
  ## Too short for TRE's own quadrature start, and GTRE named as typed (#307).
  for (m in c("TRE", "GTRE")) {
    expect_error(
      psfm(y_tre ~ x1 + x2, m, dp,
        individual = "name",
        time = "year", start_val = c(.5, .5)
      ),
      paste0("model_name = \"", m, "\".*`start_val` has length 2, but"),
      info = m
    )
  }
})

test_that(paste0(
  "sfm()'s refusal of start_from with het terms says what ",
  "would match"
), {
  d <- data.frame(x = stats::rnorm(50), z = stats::rnorm(50))
  d$y <- 1 + d$x + stats::rnorm(50)
  expect_error(
    sfm(y ~ x, d, model_name = "NHN", uhet = ~z, start_from = list()),
    "Only the frontier coefficients could be matched"
  )
})
