## predict(type = "efficiency", newdata =) (issue #164, item B3).
##
## R/predict_efficiency.R repeats, model by model, the arithmetic sfm() uses
## for $exp_u_hat. The identity checks below pin each branch to the stored
## scores with newdata = the estimation data, so a change to either side that
## the other does not follow fails here. The two differ only by rounding: the
## frontier is x'b from a matrix product here and a row sum in sfm(). Measured
## on 400 observations, all 16 models, both orientations: at most 2.4e-13 (NG)
## and about 1e-15 for most. NGB2 matched to 7.8e-16 in that sweep but takes
## about twenty minutes to fit, so it is not repeated here.

b3_data <- function(N = 200, seed = 7) {
  set.seed(seed)
  d <- data.frame(
    x1 = rnorm(N), x2 = runif(N), z1 = rnorm(N),
    f = factor(sample(c("a", "b", "c"), N, replace = TRUE))
  )
  d$y <- 1 + 0.5 * d$x1 - 0.3 * d$x2 + 0.2 * (d$f == "b") +
    rnorm(N, 0, 0.2) - abs(rnorm(N, 0, 0.4 * exp(0.3 * d$z1)))
  d$Y <- exp(d$y)
  d
}

b3_fit <- function(model_name, data, inefdec = TRUE) {
  f <- if (model_name %in% c("NHN_Z", "NE_Z")) {
    log(Y) ~ x1 + x2 + f | z1
  } else {
    log(Y) ~ x1 + x2 + f
  }
  suppressWarnings(sfm(f, data = data, model_name = model_name, trace = 0,
    inefdec = inefdec))
}

b3_identity <- function(model_name, inefdec = TRUE) {
  d <- b3_data()
  if (!inefdec) d$Y <- exp(2 - d$y)
  fit <- b3_fit(model_name, d, inefdec)
  p <- predict(fit, newdata = d, type = "efficiency")
  expect_length(p, nrow(d))
  expect_equal(p, as.numeric(fit$exp_u_hat), tolerance = 1e-10,
    label = paste(model_name, if (inefdec) "production" else "cost"))
}

test_that("newdata = the estimation data reproduces the stored scores (closed forms)", {
  for (m in c("NHN", "NE", "NTN", "NR", "NHN_Z", "NE_Z")) {
    b3_identity(m, inefdec = TRUE)
    b3_identity(m, inefdec = FALSE)
  }
})

test_that("newdata = the estimation data reproduces the stored scores (other models)", {
  skip_on_cran()
  for (m in c("NU", "NGE", "TSL", "NG", "NNAK", "THT", "tHN", "NLN", "NW")) {
    b3_identity(m, inefdec = TRUE)
  }
})

test_that("a subset of rows, a factor level subset and a reordering line up", {
  d <- b3_data()
  fit <- b3_fit("NHN", d)
  te <- as.numeric(fit$exp_u_hat)

  idx <- c(5, 1, 17, 3)
  expect_equal(predict(fit, newdata = d[idx, ], type = "efficiency"), te[idx],
    tolerance = 1e-10)

  ## Only level "b" in newdata: the factor columns still come from the
  ## estimation sample, so "b" keeps its own coefficient.
  ib <- which(d$f == "b")
  expect_equal(predict(fit, newdata = d[ib, ], type = "efficiency"), te[ib],
    tolerance = 1e-10)

  ## Fresh observations: same formula as the stored scores, on new residuals.
  d2 <- b3_data(N = 30, seed = 99)
  p2 <- predict(fit, newdata = d2, type = "efficiency")
  expect_length(p2, 30)
  expect_true(all(p2 > 0 & p2 <= 1))
  cf <- fit$coefficients
  sig_u <- cf[["lambda"]] * cf[["sigma"]] / sqrt(1 + cf[["lambda"]]^2)
  sig_v <- sig_u / cf[["lambda"]]
  xb <- predict(fit, newdata = d2, type = "frontier")
  e <- log(d2$Y) - xb
  ms <- -e * sig_u^2 / cf[["sigma"]]^2
  ss <- sig_u * sig_v / cf[["sigma"]]
  bc <- pnorm(ms / ss - ss) / pnorm(ms / ss) * exp(-ms + ss^2 / 2)
  expect_equal(p2, bc, tolerance = 1e-10)
})

test_that("a missing value gives NA in that row and leaves the others alone", {
  d <- b3_data()
  fit <- b3_fit("NE", d)
  nd <- d[1:6, ]
  nd$x1[2] <- NA
  nd$Y[4] <- NA
  p <- predict(fit, newdata = nd, type = "efficiency")
  expect_true(is.na(p[2]) && is.na(p[4]))
  expect_equal(p[-c(2, 4)], as.numeric(fit$exp_u_hat)[c(1, 3, 5, 6)], tolerance = 1e-10)
})

test_that("newdata without the response is refused, naming the column", {
  d <- b3_data()
  fit <- b3_fit("NHN", d)
  expect_error(predict(fit, newdata = d[1:5, c("x1", "x2", "f")], type = "efficiency"),
    "no column \"Y\"")
  ## The frontier needs no response, as before.
  expect_length(predict(fit, newdata = d[1:5, c("x1", "x2", "f")]), 5)
})

test_that("a Z model without its determinant in newdata is refused", {
  d <- b3_data()
  fit <- b3_fit("NHN_Z", d)
  expect_error(predict(fit, newdata = d[1:5, c("x1", "x2", "f", "Y")], type = "efficiency"),
    "no column \"z1\"")
})

test_that("fits with no newdata predictor are refused with the reason", {
  d <- b3_data()
  fit <- b3_fit("NHN", d)

  cols <- suppressWarnings(sfm(log(Y) ~ x1 + x2 + f, data = d, model_name = "NHN",
    estimator = "cols", trace = 0))
  expect_error(predict(cols, newdata = d, type = "efficiency"), "estimator = \"mle\" only")

  ## The entry point is read from the call, so a relabelled copy stands in for
  ## a panel fit without the cost of one.
  other <- fit
  other$call[[1L]] <- as.name("psfm")
  expect_error(predict(other, newdata = d, type = "efficiency"),
    "cross-section sfm\\(\\) fits only")

  het <- fit
  het$het <- list(family = "halfnormal")
  expect_error(predict(het, newdata = d, type = "efficiency"), "vhet")

  sim <- fit
  sim$model_name <- "NLN"
  sim$integration <- "simulate"
  expect_error(predict(sim, newdata = d, type = "efficiency"), "integration = \"simulate\"")

  ## Without newdata nothing changed: the stored scores, as before.
  expect_identical(predict(fit, type = "efficiency"), as.numeric(fit$exp_u_hat))
})
