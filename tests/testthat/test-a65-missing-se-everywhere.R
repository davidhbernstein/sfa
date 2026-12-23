## A65. zsfm(), lcsfm(), copsfm(), ivsfm() and selsfm() reported a NaN standard
## error with no signal whatsoever: suppressWarnings() discarded R's own "NaNs
## produced", which was the only thing said about it, nothing set a flag, and
## the convergence code read 0. They now use .se_missing_report(), the
## model-agnostic helper PR #63 added for ttsfm(), and guard solve() so a
## singular-but-nonzero Hessian stops discarding a finished fit.
##
## Whether a given design LANDS on an indefinite Hessian is platform-dependent
## -- the optimizer's stopping point, and the sign of a small eigenvalue there,
## is BLAS-dependent arithmetic -- so nothing below pins which parameters lose
## a standard error, or how many. Every expectation is derived from the fit in
## front of it, and the regime itself is a skip condition rather than an
## assertion. The helper's own contract is unit-tested deterministically in
## test-a53-missing-se-report.R, where the input is constructed.

.a65_zisf <- function(N, seed) {
  as.data.frame(data_gen_cs(
    N = N, rand = seed, sig_u = 1, sig_v = 0.3,
    cons = 0.5, beta1 = 0.5, beta2 = 0.5,
    mu = 0.5, a = 5
  ))
}

test_that("zsfm('ZISF') names the standard errors it could not compute", {
  skip_on_cran()
  ## N = 25, seed 8. On macOS arm64, where this was found, the Hessian at the
  ## reported point has one negative eigenvalue (-1474 against a largest of
  ## 3.48e6), two of six standard errors go missing -- one of them the slope
  ## x2, whose true value is 0.5 -- and conv is 0, so nothing else in the
  ## output flags it. Half a second to fit.
  w <- character(0)
  f <- withCallingHandlers(
    zsfm(y_zisf ~ x1 + x2, model_name = "ZISF", data = .a65_zisf(25, 8)),
    warning = function(cnd) {
      w <<- c(w, conditionMessage(cnd))
      invokeRestart("muffleWarning")
    }
  )
  se <- f$out[, "st_err"]
  bad <- names(se)[!is.finite(se)]
  skip_if_not(
    length(bad) > 0L,
    paste0(
      "every standard error is finite on this platform, so there is ",
      "nothing to report"
    )
  )

  r <- f$se_unresolved
  expect_false(is.null(r))
  ## Named for exactly the parameters that lost one, however many that is here.
  expect_setequal(r$parameters, bad)
  expect_identical(r$n_missing, length(bad))
  expect_identical(r$n_par, length(se))
  ## The warning fired, and it is the one this change adds.
  expect_true(any(grepl("no standard error could be computed", w,
    fixed = TRUE
  )))
  expect_match(r$message, "zsfm(model_name = \"ZISF\")", fixed = TRUE)
  ## The two readings are not distinguished, and the message says so.
  expect_match(r$message, "either a point that is not a maximum or a boundary")
  ## Internally consistent: "indefinite" iff a negative eigenvalue was read.
  expect_identical(isTRUE(r$indefinite), isTRUE(r$min_eigenvalue < 0))

  ## The flag, not just the warning: a warning does not survive saveRDS().
  out <- paste(capture.output(print(f)), collapse = " ")
  expect_match(out, "no standard error could be computed for", fixed = TRUE)
  expect_match(out, paste0(length(bad), " of ", length(se), " parameters"),
    fixed = TRUE
  )
})

test_that("psfm('GTRE_FML') names the standard errors it could not compute", {
  skip_on_cran()
  ## A64's own design, which is why no search was needed: on macOS arm64 three
  ## of seven parameters have a NEGATIVE variance estimate here, so since #62
  ## they report NA -- and until now nothing said why. 3 seconds to fit.
  ##
  ## Platform-dependent in exactly the way A64's end-to-end case was: that one
  ## had to be gated after all five CI platforms disagreed with this Mac, so
  ## this is gated from the start.
  d <- as.data.frame(data_gen_p(
    t = 5, N = 40, rand = 1, sig_u = 1,
    sig_v = 0.3, sig_r = 0.2, sig_h = 0.4,
    cons = 0.5, beta1 = 0.5, beta2 = 0.5,
    eta = 0.1
  ))
  w <- character(0)
  f <- withCallingHandlers(
    psfm(y_gtre ~ x1 + x2,
      model_name = "GTRE_FML", data = d,
      individual = "name"
    ),
    warning = function(cnd) {
      w <<- c(w, conditionMessage(cnd))
      invokeRestart("muffleWarning")
    }
  )
  se <- f$out[, "st_err"]
  ## A scale on its zero bound is reported in $se_at_bound instead (#209).
  bad <- setdiff(names(se)[!is.finite(se)], f$se_at_bound)
  skip_if_not(
    length(bad) > 0L,
    paste0(
      "every standard error is finite on this platform, so there is ",
      "nothing to report"
    )
  )

  r <- f$se_unresolved
  expect_false(is.null(r))
  expect_setequal(r$parameters, bad)
  expect_identical(r$n_missing, length(bad))
  expect_identical(r$n_par, length(se))
  expect_true(any(grepl("no standard error could be computed", w,
    fixed = TRUE
  )))
  expect_match(r$message, "psfm(model_name = \"GTRE_FML\")", fixed = TRUE)
  expect_identical(isTRUE(r$indefinite), isTRUE(r$min_eigenvalue < 0))
  out <- paste(capture.output(print(f)), collapse = " ")
  expect_match(out, "no standard error could be computed for", fixed = TRUE)
})

test_that("an ordinary ZISF fit is left alone", {
  skip_on_cran()
  ## The same design at N = 300: on this Mac the min eigenvalue is 37.1 and all
  ## six standard errors are finite. The claim being tested is that a HEALTHY
  ## fit gets no flag, so a platform whose fit is not healthy skips instead of
  ## failing -- that case is the test above, not this one.
  f <- suppressWarnings(
    zsfm(y_zisf ~ x1 + x2, model_name = "ZISF", data = .a65_zisf(300, 1))
  )
  skip_if_not(
    all(is.finite(f$out[, "st_err"])),
    "this platform's N = 300 fit lost a standard error of its own"
  )
  expect_null(f$se_unresolved)
  out <- paste(capture.output(print(f)), collapse = " ")
  expect_false(grepl("no standard error could be computed", out, fixed = TRUE))
})
