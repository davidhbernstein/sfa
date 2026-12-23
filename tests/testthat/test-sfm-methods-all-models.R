## Every quick sfm() model_name, production and cost, through every method
## (#178). The simulated (NLN, NW, tHN) and slow (NG, NGB2) families take from
## seconds to minutes per fit and are covered by their own files.

.ma_data <- function(n = 200, seed = 178) {
  set.seed(seed)
  d <- data.frame(x = rnorm(n), z = rnorm(n))
  v <- rnorm(n, sd = 0.3)
  u <- abs(rnorm(n, sd = 0.6))
  d$yp <- 1 + 0.5 * d$x + v - u
  d$yc <- 1 + 0.5 * d$x + v + u
  d
}

test_that("each quick model answers every method in both orientations", {
  skip_on_cran()
  d <- .ma_data()
  mods <- c(
    "NHN", "NHN_Z", "NE", "NE_Z", "NR", "THT", "NTN", "NNAK", "NU",
    "NGE", "TSL", "NB"
  )
  for (m in mods) {
    for (ine in c(TRUE, FALSE)) {
      lhs <- if (ine) "yp" else "yc"
      rhs <- if (m %in% c("NHN_Z", "NE_Z")) "x | z" else "x"
      args <- list(as.formula(paste(lhs, "~", rhs)),
        model_name = m, data = d,
        inefdec = ine
      )
      if (m == "NB") args$estimator <- "cols"
      f <- suppressWarnings(do.call(sfm, args))
      lab <- paste(m, if (ine) "production" else "cost")
      expect_s3_class(f, "sfareg")
      expect_true(length(capture.output(print(f))) > 0, label = lab)
      expect_true(length(capture.output(summary(f))) > 0, label = lab)
      b <- coef(f)
      expect_true(is.numeric(b) && length(b) > 0, label = lab)
      V <- suppressWarnings(vcov(f))
      expect_equal(dim(V), rep(length(b), 2), label = lab)
      expect_s3_class(suppressWarnings(logLik(f)), "logLik")
      eff <- suppressWarnings(efficiency(f))
      expect_true(NROW(eff) == nrow(d), label = lab)
      expect_length(predict(f), nrow(d))
      pe <- suppressWarnings(predict(f, type = "efficiency"))
      expect_true(NROW(pe) == nrow(d), label = lab)
      r <- residuals(f)
      expect_length(r, nrow(d))
      ## y = fitted + residuals in both orientations.
      expect_equal(unname(fitted(f) + r), d[[lhs]],
        tolerance = 1e-8,
        label = lab
      )
      expect_equal(nobs(f), nrow(d))
    }
  }
})
