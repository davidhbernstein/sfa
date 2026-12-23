## Every quick psfm() model_name, production and cost, through every method
## (#178). The likelihood models that integrate over a persistent effect
## (TRE, GTRE, their _Z forms, FD, TFE) take seconds per fit and have their
## own files. The cost data mirror each response about its frontier, so v
## keeps its law and u changes sign.

.pa_data <- function() {
  d <- as.data.frame(data_gen_p(
    t = 5, N = 40, rand = 42, sig_u = 1,
    sig_v = 0.3, sig_r = 0.2, sig_h = 0.4, cons = 0.5, beta1 = 0.5, beta2 = 0.5
  ))
  d$xb <- 0.5 + 0.5 * d$x1 + 0.5 * d$x2
  d
}

test_that("each quick panel model answers every method in both orientations", {
  skip_on_cran()
  d <- .pa_data()
  spec <- c(
    SSFE = "y_ssfe", PL80 = "y_ssfe", BC92 = "y_bc92",
    K1990modified = "y_k1990m", CSS = "y_ssfe", LS = "y_ssfe",
    SSRE = "y_ssfe", SSCRE = "y_ssfe", KSS = "y_ssfe"
  )
  for (m in names(spec)) {
    for (ine in c(TRUE, FALSE)) {
      d$yy <- if (ine) d[[spec[[m]]]] else 2 * d$xb - d[[spec[[m]]]]
      f <- suppressWarnings(psfm(yy ~ x1 + x2,
        model_name = m, data = d,
        individual = "name", inefdec = ine
      ))
      lab <- paste(m, if (ine) "production" else "cost")
      expect_s3_class(f, "sfareg")
      expect_true(length(capture.output(print(f))) > 0, label = lab)
      expect_true(length(capture.output(summary(f))) > 0, label = lab)
      b <- coef(f)
      expect_true(is.numeric(b) && length(b) > 0, label = lab)
      expect_no_error(suppressWarnings(vcov(f)))
      expect_no_error(suppressWarnings(logLik(f)))
      expect_true(NROW(suppressWarnings(efficiency(f))) > 0, label = lab)
      expect_length(predict(f), nrow(d))
      expect_true(NROW(suppressWarnings(predict(f, type = "efficiency"))) > 0,
        label = lab
      )
      expect_length(residuals(f), nrow(d))
      expect_length(fitted(f), nrow(d))
      expect_equal(nobs(f), nrow(d))
    }
  }
})

test_that(paste0(
  "the two-step GTRE estimators return both efficiencies in ",
  "either orientation"
), {
  skip_on_cran()
  d <- .pa_data()
  for (m in c("GTRE_SEQ1", "GTRE_SEQ2")) {
    for (ine in c(TRUE, FALSE)) {
      d$yy <- if (ine) d$y_gtre else 2 * d$xb - d$y_gtre
      f <- suppressWarnings(psfm(yy ~ x1 + x2,
        model_name = m, data = d,
        individual = "name", inefdec = ine
      ))
      expect_true(length(capture.output(summary(f))) > 0)
      expect_length(residuals(f), nrow(d))
      te <- suppressMessages(efficiency(f))
      expect_length(te, nrow(d))
      expect_true(all(te > 0 & te <= 1))
      h <- efficiency(f, component = "persistent")
      expect_length(h, length(unique(d$name)))
      expect_true(all(h > 0 & h <= 1))
      expect_length(suppressMessages(predict(f, type = "efficiency")), nrow(d))
    }
  }
})
