## #278: TFE's lambda on its cap of 100 gets no standard error.
tfe_cap_data <- function() {
  set.seed(90)
  n_units <- 60
  ti <- c(rep(1, 10), sample(2:6, 50, TRUE))
  id <- rep(seq_len(n_units), ti)
  n <- length(id)
  d <- data.frame(id = id, tt = unlist(lapply(ti, seq_len)), x = rnorm(n))
  d$y <- rep(rnorm(n_units, 0, 0.3), ti) + 1 + 0.5 * d$x +
    rnorm(n, 0, 0.2) - abs(rnorm(n, 0, 0.4))
  d
}

fit_tfe <- function(d) {
  psfm(y ~ x, data = d, model_name = "TFE", individual = "id", time = "tt")
}

test_that("lambda on TFE's cap has no standard error", {
  skip_on_cran()
  w <- character(0)
  f <- withCallingHandlers(
    suppressMessages(fit_tfe(tfe_cap_data())),
    warning = function(cnd) {
      w <<- c(w, conditionMessage(cnd))
      invokeRestart("muffleWarning")
    }
  )
  expect_true(any(grepl("lambda lies on its upper bound", w, fixed = TRUE)))
  expect_identical(f$se_at_bound, "lambda")
  expect_true(is.na(f$out["lambda", "st_err"]))
  expect_true(all(is.finite(f$out[c("sig", "x"), "st_err"])))
})
