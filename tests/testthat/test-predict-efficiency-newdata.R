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

b3_fit <- function(model_name, data, inefdec = TRUE, ...) {
  f <- if (model_name %in% c("NHN_Z", "NE_Z")) {
    log(Y) ~ x1 + x2 + f | z1
  } else {
    log(Y) ~ x1 + x2 + f
  }
  suppressWarnings(sfm(f,
    data = data, model_name = model_name, trace = 0,
    inefdec = inefdec, ...
  ))
}

b3_identity <- function(model_name, inefdec = TRUE, N = 200) {
  d <- b3_data(N)
  if (!inefdec) d$Y <- exp(2 - d$y)
  fit <- b3_fit(model_name, d, inefdec, optHessian = FALSE)
  p <- predict(fit, newdata = d, type = "efficiency")
  expect_length(p, nrow(d))
  expect_equal(p, as.numeric(fit$exp_u_hat),
    tolerance = 1e-10,
    label = paste(model_name, if (inefdec) "production" else "cost")
  )
}

test_that(paste0(
  "newdata = the estimation data reproduces the stored ",
  "scores (closed forms)"
), {
  skip_on_cran()
  for (m in c("NHN", "NE", "NTN", "NR", "NHN_Z", "NE_Z")) {
    b3_identity(m, inefdec = TRUE)
    b3_identity(m, inefdec = FALSE)
  }
})

test_that(paste0(
  "newdata = the estimation data reproduces the stored ",
  "scores (other models)"
), {
  skip_on_cran()
  for (m in c("NU", "NGE", "TSL", "NG", "NNAK", "THT", "tHN", "NLN", "NW")) {
    b3_identity(m, inefdec = TRUE, N = 80)
  }
})

test_that("a subset of rows, a factor level subset and a reordering line up", {
  d <- b3_data()
  fit <- b3_fit("NHN", d)
  te <- as.numeric(fit$exp_u_hat)

  idx <- c(5, 1, 17, 3)
  expect_equal(predict(fit, newdata = d[idx, ], type = "efficiency"), te[idx],
    tolerance = 1e-10
  )

  ## Only level "b" in newdata: the factor columns still come from the
  ## estimation sample, so "b" keeps its own coefficient.
  ib <- which(d$f == "b")
  expect_equal(predict(fit, newdata = d[ib, ], type = "efficiency"), te[ib],
    tolerance = 1e-10
  )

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
  expect_equal(p[-c(2, 4)], as.numeric(fit$exp_u_hat)[c(1, 3, 5, 6)],
    tolerance = 1e-10
  )
})

test_that("newdata without the response is refused, naming the column", {
  d <- b3_data()
  fit <- b3_fit("NHN", d)
  expect_error(
    predict(fit, newdata = d[1:5, c("x1", "x2", "f")], type = "efficiency"),
    "no column \"Y\""
  )
  ## The frontier needs no response, as before.
  expect_length(predict(fit, newdata = d[1:5, c("x1", "x2", "f")]), 5)
})

test_that("a Z model without its determinant in newdata is refused", {
  d <- b3_data()
  fit <- b3_fit("NHN_Z", d)
  expect_error(
    predict(fit,
      newdata = d[1:5, c("x1", "x2", "f", "Y")],
      type = "efficiency"
    ),
    "no column \"z1\""
  )
})

test_that("fits with no newdata predictor are refused with the reason", {
  d <- b3_data()
  fit <- b3_fit("NHN", d)

  cols <- suppressWarnings(sfm(log(Y) ~ x1 + x2 + f,
    data = d, model_name = "NHN",
    estimator = "cols", trace = 0
  ))
  expect_error(predict(cols, newdata = d, type = "efficiency"), paste0(
    "estimator ",
    "= \"mle\" only"
  ))

  ## The entry point is read from the call, so a relabelled copy stands in for
  ## a panel fit without the cost of one.
  other <- fit
  other$call[[1L]] <- as.name("psfm")
  expect_error(
    predict(other, newdata = d, type = "efficiency"),
    "psfm\\(\\) fits with model_name = \"PL80\""
  )

  het <- fit
  het$het <- list(family = "halfnormal")
  expect_error(predict(het, newdata = d, type = "efficiency"), "vhet")

  sim <- fit
  sim$model_name <- "NLN"
  sim$integration <- "simulate"
  expect_error(
    predict(sim, newdata = d, type = "efficiency"),
    "integration = \"simulate\""
  )

  ## Without newdata nothing changed: the stored scores, as before.
  expect_identical(predict(fit, type = "efficiency"), as.numeric(fit$exp_u_hat))
})


## Panels: psfm() with PL80, BC92, K1990 and K1990modified. psfm() scores a
## firm from all of its rows, so the identity below feeds the estimation data
## back; the predictor here and the loop in psfm() run the same arithmetic.

b3p_data <- function() {
  set.seed(11)
  d <- as.data.frame(data_gen_p(
    t = 5, N = 30, rand = 5, sig_u = 0.5,
    sig_v = 0.25, sig_r = 0.3, sig_h = 0.4, cons = 1, beta1 = 0.5,
    beta2 = 0.3, mu = 0.5
  ))
  d$name <- as.integer(as.character(d$name))
  d$year <- as.integer(as.character(d$year)) + 2000L
  d
}

b3p_fit <- function(model_name, d, inefdec = TRUE, time = "year") {
  suppressWarnings(psfm(y_bc92 ~ x1 + x2,
    data = d, model_name = model_name,
    individual = "name", time = time, inefdec = inefdec
  ))
}

test_that(paste0(
  "panel fits: newdata = the estimation data reproduces the ",
  "stored scores"
), {
  skip_on_cran()
  d <- b3p_data()
  for (m in c("PL80", "BC92", "K1990", "K1990modified")) {
    for (ie in c(TRUE, FALSE)) {
      dd <- d
      if (!ie) dd$y_bc92 <- 3 - dd$y_bc92
      fit <- b3p_fit(m, dd, ie)
      p <- predict(fit, newdata = fit$data, type = "efficiency")
      expect_equal(p, as.numeric(fit$exp_u_hat),
        tolerance = 1e-10,
        label = paste(m, if (ie) "production" else "cost")
      )
      ## Row order does not matter: each firm is grouped by its identifier.
      o <- rev(seq_len(nrow(fit$data)))
      expect_equal(predict(fit, newdata = fit$data[o, ], type = "efficiency"),
        as.numeric(fit$exp_u_hat)[o],
        tolerance = 1e-10
      )
    }
  }
})

test_that("panel fits: a firm's score uses only its rows in newdata", {
  d <- b3p_data()
  fit <- b3p_fit("BC92", d)
  ## Firm 1 alone, with its last period dropped: the score is psfm()'s
  ## formula on the four remaining rows, at the fitted parameters.
  nd <- d[d$name == 1 & d$year < max(d$year), ]
  p <- predict(fit, newdata = nd, type = "efficiency")
  par <- fit$opt$par
  sv <- par[1]
  su <- par[2]
  eta <- par[length(par)]
  e <- nd$y_bc92 - predict(fit, newdata = nd, type = "frontier")
  t_i <- nd$year - min(d$year) + 1
  B <- exp(-eta * (t_i - fit$panel_index$Tref))
  den <- sum(B^2) * su^2 + sv^2
  s2 <- sv^2 * su^2 / den
  mu <- -s2 * sum(B * e) / sv^2
  expect_equal(p, sfa:::.te_battese_coelli(B * mu, B * sqrt(s2)),
    tolerance = 1e-12
  )

  ## A missing response drops that row from its firm and returns NA there.
  nd2 <- d[d$name == 1, ]
  nd2$y_bc92[2] <- NA
  p2 <- predict(fit, newdata = nd2, type = "efficiency")
  expect_true(is.na(p2[2]))
  expect_equal(p2[-2], predict(fit, newdata = nd2[-2, ], type = "efficiency"))
})

test_that("panel fits: firms or periods that cannot be placed are refused", {
  skip_on_cran()
  d <- b3p_data()
  fit <- b3p_fit("K1990", d)
  ## psfm() keeps its data as a pdata.frame with factor columns; the user's
  ## own data frame, with integer firms and years, is what newdata usually is.
  nd <- d
  nd$name[nd$name == 1] <- 999L
  expect_error(
    predict(fit, newdata = nd, type = "efficiency"),
    "only firms in the estimation sample.*\"999\""
  )
  expect_error(predict(fit,
    newdata = d[, names(d) != "year"],
    type = "efficiency"
  ), "no column \"year\"")
  expect_error(predict(fit,
    newdata = d[, names(d) != "name"],
    type = "efficiency"
  ), "no column \"name\"")
  ## The user's data frame scores the same as the stored copy.
  expect_equal(predict(fit, newdata = d, type = "efficiency"),
    as.numeric(fit$exp_u_hat),
    tolerance = 1e-10
  )

  ## Numeric periods are placed by value, so a later year extends the path.
  nd <- d[d$name == 2, ]
  nd$year <- nd$year + 1L
  expect_true(all(is.finite(predict(fit, newdata = nd, type = "efficiency"))))

  ## Label-ordered periods can only be matched to labels seen in estimation.
  dl <- d
  dl$per <- paste0("p", dl$year - 2000L)
  fl <- b3p_fit("BC92", dl, time = "per")
  expect_equal(predict(fl, newdata = fl$data, type = "efficiency"),
    as.numeric(fl$exp_u_hat),
    tolerance = 1e-10
  )
  nl <- fl$data[1:2, ]
  nl$per <- "p99x"
  expect_error(predict(fl, newdata = nl, type = "efficiency"), "\"p99x\"")

  ## A decay model fitted on row order has no period to match newdata to.
  fr <- b3p_fit("BC92", d, time = NULL)
  expect_error(predict(fr, newdata = fr$data, type = "efficiency"), paste0(
    "time = ",
    "NULL"
  ))

  ## PL80 needs no period.
  f0 <- b3p_fit("PL80", d, time = NULL)
  expect_equal(predict(f0,
    newdata = f0$data[, names(f0$data) != "year"],
    type = "efficiency"
  ), as.numeric(f0$exp_u_hat), tolerance = 1e-10)

  ## A fit from before the panel index was stored asks for a refit.
  old <- fit
  old$panel_index <- NULL
  expect_error(predict(old, newdata = fit$data, type = "efficiency"), "Refit")

  ## Other panel models keep the refusal.
  tre <- fit
  tre$model_name <- "TRE"
  expect_error(
    predict(tre, newdata = fit$data, type = "efficiency"),
    "this fit used model_name = \"TRE\""
  )
})
