## TIC() and vuong(): non-nested model selection (L1).
##
## What is asserted here is the THEORY, not a measured number. The Takeuchi
## penalty equals the parameter count exactly when the information matrix
## equality holds, and the equality holds exactly when the model is correctly
## specified -- so a correctly specified fit is a case where the right answer
## is known in advance and does not depend on the platform's optimizer path.

ms_data <- function(seed = 42, n = 1500, u = c("hn", "exp")) {
  u <- match.arg(u)
  set.seed(seed)
  x1 <- rnorm(n)
  x2 <- rnorm(n)
  ui <- if (u == "hn") abs(rnorm(n, 0, 1)) else rexp(n, rate = 1)
  data.frame(
    y = 1 + 0.5 * x1 + 0.5 * x2 + rnorm(n, 0, 0.4) - ui,
    x1 = x1, x2 = x2
  )
}

ms_fit <- function(d, nm) {
  sfm(y ~ x1 + x2, model_name = nm, data = d, keep_objective = TRUE)
}

test_that("the per-observation log-likelihood sums to the fitted value", {
  skip_on_cran()
  ## Everything below is built on this. If per_obs did not decompose the
  ## objective, TIC and vuong would both be quietly wrong rather than broken.
  d <- ms_data()
  f <- ms_fit(d, "NHN")
  expect_equal(sum(f$objective(f$opt$par, per_obs = TRUE)), -f$opt$value,
    tolerance = 1e-8
  )
  expect_length(f$objective(f$opt$par, per_obs = TRUE), nrow(d))
})

test_that("the Takeuchi penalty collapses to df under correct specification", {
  skip_on_cran()
  ## H = I when the model is right, so tr[H I^-1] = p. This is the property
  ## that makes TIC correct; a bug in either matrix breaks it immediately.
  ## The tolerance is loose because the penalty is a sampling quantity, not an
  ## identity -- at n = 1500 it lands within a few percent.
  d <- ms_data(u = "hn")
  z <- TIC(ms_fit(d, "NHN"), detail = TRUE)
  expect_equal(z$penalty, z$df, tolerance = 0.15)
  expect_equal(z$ratio, 1, tolerance = 0.15)
  ## And TIC therefore nearly equals AIC in this case, which is the sense in
  ## which TIC "generalizes" AIC rather than disagreeing with it.
  expect_equal(z$TIC, z$AIC, tolerance = 0.01)
})

test_that("TIC's pieces are internally consistent", {
  skip_on_cran()
  d <- ms_data()
  f <- ms_fit(d, "NHN")
  z <- TIC(f, detail = TRUE)
  expect_equal(z$TIC, -2 * z$logLik + 2 * z$penalty)
  expect_equal(z$AIC, unname(AIC(f)))
  expect_equal(z$logLik, as.numeric(logLik(f)))
  expect_equal(z$df, length(coef(f)))
  ## The bare call returns just the number.
  expect_equal(TIC(f), z$TIC)
})

test_that("vuong points at the correctly specified model", {
  skip_on_cran()
  ## The DIRECTION of the statistic is the property: whichever model is true,
  ## the statistic must lean toward it. SIGNIFICANCE is not asserted here --
  ## it is a sampling outcome, and on this DGP at n = 1500 the half-normal
  ## case lands at z = 1.95 against a critical value of 1.96, which would flip
  ## from platform to platform for reasons that have nothing to do with the
  ## code. Two runs with different true distributions, so a routine that
  ## always answered "model 1" could not pass both.
  d_hn <- ms_data(u = "hn")
  v1 <- vuong(ms_fit(d_hn, "NHN"), ms_fit(d_hn, "NE"))
  expect_s3_class(v1, "sfa_vuong")
  expect_gt(v1$statistic, 0)

  d_ex <- ms_data(u = "exp")
  v2 <- vuong(ms_fit(d_ex, "NHN"), ms_fit(d_ex, "NE"))
  expect_lt(v2$statistic, 0)
})

test_that("vuong can actually reject, and names the winner when it does", {
  skip_on_cran()
  ## The exponential case is the well-powered one on this DGP (z is around
  ## -3.7, nowhere near the boundary), so it is the one used to check that a
  ## verdict is reached rather than only that a number comes back.
  d <- ms_data(u = "exp")
  v <- vuong(ms_fit(d, "NHN"), ms_fit(d, "NE"))
  expect_lt(v$statistic, -v$critical)
  expect_identical(v$favoured, "NE")
  expect_lt(v$p.value, 0.05)
})

test_that("vuong is antisymmetric in its arguments", {
  skip_on_cran()
  ## Swapping the models must negate the statistic and leave the p-value
  ## alone. A sign error would otherwise be invisible whenever the favoured
  ## model happened to be passed first.
  d <- ms_data()
  a <- ms_fit(d, "NHN")
  b <- ms_fit(d, "NE")
  v1 <- vuong(a, b)
  v2 <- vuong(b, a)
  expect_equal(v1$statistic, -v2$statistic)
  expect_equal(v1$p.value, v2$p.value)
  expect_equal(v1$lr, -v2$lr)
  expect_identical(v1$favoured, v2$favoured)
})

test_that(paste0(
  "the log-likelihood difference is the sum of the ",
  "per-observation ones"
), {
  skip_on_cran()
  d <- ms_data()
  a <- ms_fit(d, "NHN")
  b <- ms_fit(d, "NE")
  v <- vuong(a, b)
  expect_equal(v$lr, as.numeric(logLik(a)) - as.numeric(logLik(b)),
    tolerance = 1e-6
  )
  expect_equal(v$n, nobs(a))
})

test_that("the corrections shift the statistic and are flagged as inexact", {
  skip_on_cran()
  ## Lai and Huang derive the N(0,1) limit for the UNCORRECTED statistic only,
  ## and say the corrected one needs further investigation. The object must
  ## carry that distinction so print() can report it.
  d <- ms_data()
  a <- ms_fit(d, "NHN")
  b <- ms_fit(d, "NE")
  plain <- vuong(a, b)
  aic_c <- vuong(a, b, correction = "aic")
  tic_c <- vuong(a, b, correction = "tic")

  expect_true(plain$exact_null)
  expect_false(aic_c$exact_null)
  expect_false(tic_c$exact_null)
  ## Equal parameter counts, so the AIC correction is exactly a no-op here --
  ## which is itself the check that the penalty enters as a difference.
  expect_equal(aic_c$lr_adjusted, plain$lr)
  expect_equal(tic_c$penalty, c(
    TIC(a, detail = TRUE)$penalty,
    TIC(b, detail = TRUE)$penalty
  ))
  expect_output(print(tic_c), "further")
})

test_that("print reports the models, the verdict and the p-value", {
  skip_on_cran()
  d <- ms_data()
  v <- vuong(ms_fit(d, "NHN"), ms_fit(d, "NE"))
  expect_output(print(v), "NHN")
  expect_output(print(v), "NE")
  expect_output(print(v), "Vuong")
  expect_output(print(v), "p-value")
})

test_that("the refusals name the fix", {
  skip_on_cran()
  d <- ms_data()
  bare <- sfm(y ~ x1 + x2, model_name = "NHN", data = d) # no keep_objective

  expect_error(vuong(bare, bare), "keep_objective")
  expect_error(TIC(list(a = 1)), "sfareg")
  expect_error(vuong(ms_fit(d, "NHN"), "not a fit"), "sfareg")

  ## Same model twice: the differences are identically zero, so the statistic
  ## is 0/0 and must be refused rather than returned as NaN.
  f <- ms_fit(d, "NHN")
  expect_error(vuong(f, f), "identical")

  ## Different numbers of observations.
  f2 <- ms_fit(ms_data(n = 900), "NE")
  expect_error(vuong(f, f2), "different numbers of observations")
})

test_that("a moment-based fit has no likelihood-based criterion", {
  skip_on_cran()
  ## C2SLS maximises nothing, so logLik() is NA and TIC must say so rather
  ## than return -2*NA + 2*penalty.
  set.seed(3)
  n <- 600
  w1 <- rnorm(n)
  w2 <- rnorm(n)
  x1 <- rnorm(n)
  eta <- rnorm(n)
  v <- 0.5 * (0.6 * eta + sqrt(1 - 0.36) * rnorm(n))
  x2 <- 0.9 * w1 - 0.7 * w2 + 0.5 * x1 + eta
  d <- data.frame(
    y = 0.5 + 0.8 * x1 - 0.6 * x2 + v - abs(rnorm(n)),
    x1 = x1, x2 = x2, w1 = w1, w2 = w2
  )
  f <- ivsfm(y ~ x1 + x2,
    endogenous = ~x2, instruments = ~ w1 + w2,
    data = d, model_name = "C2SLS"
  )
  expect_error(suppressWarnings(TIC(f)))
})

## Gap A37. At a fit with a parameter on its bound the Takeuchi penalty is
## undefined; it came out as -2.6e14 for NR on this data and gave NR all of
## sfma()'s TIC weight although NE fits better.
test_that(paste0(
  "TIC() refuses a fit whose Hessian is not positive ",
  "definite, and sfma's TIC weights are sane"
), {
  skip_on_cran()
  set.seed(3)
  n <- 400
  x1 <- rnorm(n)
  x2 <- rnorm(n)
  ui <- rexp(n, 1)
  d <- data.frame(
    y = 1 + 0.5 * x1 + 0.5 * x2 + rnorm(n, 0, 0.4) - ui, x1 = x1,
    x2 = x2
  )
  fe <- suppressWarnings(sfm(y ~ x1 + x2,
    model_name = "NE", data = d,
    keep_objective = TRUE
  ))
  expect_true(is.finite(TIC(fe)) && TIC(fe) > 0)
  msgs <- character(0)
  a <- withCallingHandlers(
    suppressWarnings(sfma(y ~ x1 + x2,
      data = d, models = c("NHN", "NE", "NR"),
      weights = "tic"
    )),
    message = function(cnd) {
      msgs <<- c(msgs, conditionMessage(cnd))
      invokeRestart("muffleMessage")
    }
  )
  expect_identical(names(which.max(a$weights)), "NE")
  ## The excluded candidate is named rather than dropped silently.
  expect_true(any(grepl("NR gets no TIC weight", msgs, fixed = TRUE)))
})

## ---------------------------------------------------------------------------
## Degrees of freedom are the number of parameters ESTIMATED, not reported.

test_that(paste0(
  "df counts estimated parameters, so AIC cannot ",
  "under-penalise IVLIML"
), {
  skip_on_cran()
  set.seed(9)
  n <- 300
  w1 <- rnorm(n)
  w2 <- rnorm(n)
  x1 <- rnorm(n)
  x2 <- 0.7 * w1 + 0.5 * w2 + rnorm(n)
  y <- 1 + 0.5 * x1 + 0.5 * x2 - abs(rnorm(n, 0, 0.8)) + rnorm(n, 0, 0.3)
  di <- data.frame(y = y, x1 = x1, x2 = x2, w1 = w1, w2 = w2)

  L <- suppressWarnings(ivsfm(y ~ x1 + x2,
    endogenous = ~x2,
    instruments = ~ w1 + w2, model_name = "IVLIML", data = di,
    keep_objective = TRUE
  ))

  ## IVLIML maximises over the reduced-form nuisance parameters it never
  ## reports: 11 estimated, 6 reported. Taking length(coefficients) as df
  ## charged AIC and BIC for 6, a free 2 * 5 = 10 AIC points against any model
  ## that reports what it estimates -- enough to reverse the choice against
  ## IVCF on this data.
  expect_gt(length(L$opt$par), length(coef(L)))
  expect_equal(attr(logLik(L), "df"), length(L$opt$par))
  expect_equal(AIC(L), -2 * as.numeric(logLik(L)) + 2 * length(L$opt$par),
    tolerance = 1e-8
  )
  expect_equal(BIC(L),
    -2 * as.numeric(logLik(L)) + log(nobs(L)) * length(L$opt$par),
    tolerance = 1e-8
  )

  C <- suppressWarnings(ivsfm(y ~ x1 + x2,
    endogenous = ~x2,
    instruments = ~ w1 + w2, model_name = "IVCF", data = di,
    keep_objective = TRUE
  ))
  expect_equal(length(C$opt$par), length(coef(C)))
  ## The two log-likelihoods are near-identical here, so the ranking is
  ## decided by the penalty alone. The model that estimates 11 must not win.
  expect_lt(abs(as.numeric(logLik(L)) - as.numeric(logLik(C))), 1)
  expect_gt(AIC(L), AIC(C))

  ## TIC's penalty is a trace on the ESTIMATION scale, so its ratio has to be
  ## read against the estimated df. Against the reported 6 it came out near 2
  ## and looked like a gross violation of the information matrix equality;
  ## against 11 it sits near 1, which is what a correctly specified model
  ## should give.
  td <- TIC(L, detail = TRUE)
  expect_equal(td$df, length(L$opt$par))
  expect_equal(td$AIC, AIC(L), tolerance = 1e-8)
  expect_lt(abs(td$ratio - 1), 0.5)
})

test_that("df falls back to the reported count when a fit has no optimizer", {
  skip_on_cran()
  dp <- panel_small(t = 6, N = 40)
  f <- suppressWarnings(psfm(y_ssfe ~ x1 + x2,
    model_name = "SSFE",
    data = dp, individual = "name"
  ))
  expect_null(f$opt$par)
  ll <- suppressWarnings(logLik(f))
  expect_true(is.na(as.numeric(ll)))
  expect_equal(attr(ll, "df"), length(coef(f)))
})

test_that("logLik() and TIC() name the estimator that has no likelihood", {
  d <- .rp2_data()
  f <- sfm(y ~ x1 + x2, data = d, model_name = "NHN", estimator = "cols")
  expect_warning(logLik(f), "estimator = \"cols\"")
  expect_error(TIC(f), "estimator = \"cols\"")
  expect_no_warning(try(TIC(f), silent = TRUE))
  g <- sfm(y ~ x1 + x2, data = d, model_name = "NHN", estimator = "cmle")
  expect_error(TIC(g), "cmle")
})

test_that("vuong() refuses robust fits and a weighted/unweighted pair", {
  skip_on_cran()
  d <- .rpdt_cs(500, 5)
  f1 <- sfm(y ~ x1, model_name = "NHN", data = d, keep_objective = TRUE)
  f2 <- sfm(y ~ x1, model_name = "NE", data = d, keep_objective = TRUE)
  fr <- sfm(y ~ x1,
    model_name = "NHN", data = d, keep_objective = TRUE,
    robust = "mdpd"
  )
  expect_error(vuong(fr, f2), "robust divergence")
  ## Constant weights of 2 doubled every contribution of one fit only.
  fw <- sfm(y ~ x1,
    model_name = "NHN", data = d, keep_objective = TRUE,
    weights = rep(2, nrow(d)), wscale = FALSE
  )
  expect_error(vuong(fw, f2), "only one of the two fits has `weights`")
  expect_true(is.finite(vuong(f1, f2)$statistic))
})

test_that("TIC() and vuong() name what they need (#178)", {
  d <- ms_data(n = 300)
  f <- ms_fit(d, "NHN")
  ## No Hessian on the fit.
  g <- f
  g$opt$hessian <- NULL
  g$optHessian <- FALSE
  expect_error(TIC(g), "this fit stores no Hessian", fixed = TRUE)
  expect_error(TIC(g), "Refit with optHessian = TRUE", fixed = TRUE)
  ## A Hessian that is not finite.
  h <- f
  h$opt$hessian[1, 1] <- NA_real_
  expect_error(TIC(h), "the stored Hessian is not finite", fixed = TRUE)
  ## vuong()'s level.
  e <- ms_fit(d, "NE")
  for (lv in list(0, 1, c(0.05, 0.1), NA_real_)) {
    expect_error(vuong(f, e, level = lv),
      "`level` must be a single number in (0, 1)",
      fixed = TRUE
    )
  }
})

test_that("vuong() warns when the fits name different data or weights (#178)", {
  skip_on_cran()
  d <- ms_data(n = 300)
  d2 <- d
  f <- ms_fit(d, "NHN")
  e <- sfm(y ~ x1 + x2, model_name = "NE", data = d2, keep_objective = TRUE)
  expect_warning(vuong(f, e), "the two fits name different `data` arguments",
    fixed = TRUE
  )
  w1 <- rep(1, nrow(d))
  w2 <- rep(1, nrow(d))
  fw <- sfm(y ~ x1 + x2,
    model_name = "NHN", data = d, keep_objective = TRUE,
    weights = w1
  )
  ew <- sfm(y ~ x1 + x2,
    model_name = "NE", data = d, keep_objective = TRUE,
    weights = w2
  )
  expect_warning(vuong(fw, ew), "the two fits name different `weights`",
    fixed = TRUE
  )
})

test_that("vuong() names a stored likelihood it cannot use (#178)", {
  set.seed(178)
  n <- 150
  d <- data.frame(x1 = runif(n), x2 = runif(n))
  d$y <- 1 + 0.5 * d$x1 + 0.3 * d$x2 + rnorm(n, 0, 0.2) - abs(rnorm(n, 0, 0.4))
  a <- sfm(y ~ x1 + x2, model_name = "NHN", data = d, keep_objective = TRUE)
  b <- sfm(y ~ x1 + x2, model_name = "NE", data = d, keep_objective = TRUE)
  g <- a
  g$opt$par <- NULL
  expect_error(vuong(g, b), "this fit has no parameter vector")
  g <- a
  g$objective <- function(par, per_obs = FALSE) {
    if (per_obs) stop("old closure") else 0
  }
  expect_error(vuong(g, b), "does not accept `per_obs`")
  g <- a
  ob <- a$objective
  g$objective <- function(par, per_obs = FALSE) {
    v <- ob(par, per_obs = per_obs)
    if (per_obs) v[3] <- NaN
    v
  }
  expect_error(vuong(g, b), paste0(
    "1 of 150 per-observation log-likelihood ",
    "differences are not finite"
  ),
  fixed = TRUE
  )
})
