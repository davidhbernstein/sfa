## lcsfm(), esfm(), zsfm(), ivsfm(), ttsfm() and selsfm(), production and
## cost, through every method (#178). What a model cannot answer, it refuses
## by name. TTHN and selsfm("kts") take from 20 s to minutes per fit and have
## their own files.

.oe_data <- function(n = 300, seed = 178) {
  set.seed(seed)
  d <- data.frame(
    x = rnorm(n), z = rnorm(n), w1 = rnorm(n), w2 = rnorm(n),
    s1 = rnorm(n)
  )
  eta <- rnorm(n)
  d$x2 <- 0.8 * d$w1 - 0.6 * d$w2 + eta
  v <- 0.3 * (0.5 * eta + sqrt(0.75) * rnorm(n))
  u <- abs(rnorm(n, sd = 0.6)) * rbinom(n, 1, 0.8)
  d$yp <- 1 + 0.5 * d$x + 0.5 * d$x2 + v - u
  d$yc <- 1 + 0.5 * d$x + 0.5 * d$x2 + v + u
  d$sel <- as.integer(0.3 + 0.8 * d$s1 + 0.5 * d$x + rnorm(n) > 0)
  d
}

.oe_check <- function(f, n, lab, frontier = TRUE, eff = TRUE) {
  expect_true(length(capture.output(print(f))) > 0, label = lab)
  expect_true(length(capture.output(summary(f))) > 0, label = lab)
  b <- coef(f)
  expect_true(is.numeric(b) && length(b) > 0, label = lab)
  expect_no_error(suppressWarnings(vcov(f)))
  expect_no_error(suppressWarnings(logLik(f)))
  expect_equal(nobs(f), n)
  if (frontier) {
    expect_length(predict(f), n)
    expect_length(residuals(f), n)
    expect_length(fitted(f), n)
  } else {
    for (g in list(predict, residuals, fitted)) {
      expect_error(g(f), "no single frontier to predict from", fixed = TRUE)
    }
  }
  if (eff) {
    expect_true(NROW(suppressWarnings(efficiency(f))) == n, label = lab)
    expect_true(NROW(suppressWarnings(predict(f, type = "efficiency"))) == n,
      label = lab
    )
  } else {
    expect_error(efficiency(f), "stores no E[exp(-u) | e]", fixed = TRUE)
    expect_error(predict(f, type = "efficiency"),
      "does not return an efficiency prediction",
      fixed = TRUE
    )
  }
}

test_that(paste0(
  "lcsfm(), esfm() and zsfm() answer every method in both ",
  "orientations"
), {
  skip_on_cran()
  d <- .oe_data()
  for (ine in c(TRUE, FALSE)) {
    fy <- if (ine) "yp ~ x + x2" else "yc ~ x + x2"
    lab <- if (ine) "production" else "cost"
    f <- suppressWarnings(lcsfm(as.formula(fy), "LCM", data = d, inefdec = ine))
    .oe_check(f, nrow(d), paste("LCM", lab), frontier = FALSE)
    f <- suppressWarnings(lcsfm(as.formula(fy), "LCM_CN",
      data = d,
      inefdec = ine
    ))
    .oe_check(f, nrow(d), paste("LCM_CN", lab))
    for (dist in c("halfnormal", "exponential")) {
      f <- suppressWarnings(esfm(as.formula(fy),
        data = d, dist = dist,
        inefdec = ine
      ))
      .oe_check(f, nrow(d), paste("esfm", dist, lab))
    }
    f <- suppressWarnings(zsfm(as.formula(fy), "ZISF", data = d, inefdec = ine))
    .oe_check(f, nrow(d), paste("ZISF", lab))
    f <- suppressWarnings(zsfm(as.formula(paste(fy, "| z")), "ZISF_Z",
      data = d,
      inefdec = ine
    ))
    .oe_check(f, nrow(d), paste("ZISF_Z", lab))
  }
})

test_that(paste0(
  "ivsfm(), ttsfm() and selsfm() answer every method in both ",
  "orientations"
), {
  skip_on_cran()
  d <- .oe_data()
  for (ine in c(TRUE, FALSE)) {
    fy <- if (ine) "yp ~ x + x2" else "yc ~ x + x2"
    lab <- if (ine) "production" else "cost"
    for (m in c("IVLIML", "IVCF", "C2SLS")) {
      f <- suppressWarnings(ivsfm(as.formula(fy), ~x2, ~ w1 + w2,
        data = d,
        model_name = m, inefdec = ine
      ))
      .oe_check(f, nrow(d), paste(m, lab))
    }
    ## A two-tier model's composed error is not a single inefficiency.
    for (m in c("TTNE", "TTNLS")) {
      f <- suppressWarnings(ttsfm(as.formula(fy), m, data = d, inefdec = ine))
      .oe_check(f, nrow(d), paste(m, lab), eff = FALSE)
    }
    f <- suppressWarnings(selsfm(sel ~ s1 + x, as.formula(fy),
      data = d,
      model_name = "greene", inefdec = ine
    ))
    expect_true(length(capture.output(summary(f))) > 0)
    expect_no_error(suppressWarnings(vcov(f)))
    expect_no_error(suppressWarnings(efficiency(f)))
  }
})
