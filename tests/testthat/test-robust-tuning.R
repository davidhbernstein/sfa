## Tests for the robust-divergence tuning additions.
##
## These exercise the parts that do not need a fitted object: the H-score in
## both evaluations, the weight-matching calibration, and the density-power
## weights.
##
## The second half tests the ADAPTERS, which is where integration actually went
## wrong. The staged versions of these functions assumed sfm() reports NHN as
## (sigma_v, sigma_u) and that start_from takes a parameter vector. Neither is
## true -- sfm() reports (lambda, sigma), and start_from takes an "sfareg"
## object and matches by name -- so every candidate fit failed and
## hscore_select() aborted. Both assumptions are pinned below, because both
## are silent when wrong: the first stops, but the second is swallowed by the
## tryCatch that exists to tolerate a genuinely non-converging candidate.

test_that("the two H-score evaluations agree where both are computable", {
  set.seed(20260903)
  e <- rnorm(500, 0, 0.30) - abs(rnorm(500, 0, 0.60))
  for (cc in c(0, 0.05, 0.10, 0.217, 0.40)) {
    a <- hscore(e, 0.30, 0.60, cc, stable = TRUE)
    b <- hscore(e, 0.30, 0.60, cc, stable = FALSE)
    expect_true(is.finite(a))
    if (is.finite(b)) expect_equal(a, b, tolerance = 1e-8)
  }
})

test_that("the log-space evaluation survives residuals that overflow the natural one", {
  ## An outlier far enough out that its fitted density underflows to zero. The
  ## natural-scale form then contains f^(c-2) = Inf; the log-space form does not.
  ## This is the failure the paper documents: it is silent, and it biases the
  ## selected tuning parameter toward maximum likelihood.
  set.seed(1)
  e <- c(rnorm(200, 0, 0.30) - abs(rnorm(200, 0, 0.60)), -60)
  stable  <- hscore(e, 0.30, 0.60, 0.15, stable = TRUE)
  natural <- hscore(e, 0.30, 0.60, 0.15, stable = FALSE)
  expect_true(is.finite(stable))
  expect_false(is.finite(natural))
})

test_that("hscore rejects invalid arguments", {
  e <- rnorm(50)
  expect_error(hscore(e, -1,  0.6, 0.2), "sigma_v")
  expect_error(hscore(e, 0.3, 0,   0.2), "sigma_u")
  expect_error(hscore(e, 0.3, 0.6, -0.1), "non-negative")
})

test_that("calibrate_c reproduces the paper's fixed calibration", {
  ## Design of the Monte Carlo study: sigma_v = 0.30, sigma_u = 0.60, so
  ## lambda = 2. The paper reports c_MLqE = 0.217 and c_MDPD = 0.540.
  cal <- calibrate_c(sigma_v = 0.30, sigma_u = 0.60, method = "all")
  expect_named(cal, c("mlqe", "psi", "mdpd"))
  expect_equal(unname(cal[["mlqe"]]), 0.217, tolerance = 5e-3)
  expect_equal(unname(cal[["mdpd"]]), 0.540, tolerance = 5e-3)
})

test_that("psi and mdpd calibrate to the same value", {
  ## They are the same estimator: the objectives differ by the factor (1 + c),
  ## which is constant in the parameters and so cancels from the ratio the
  ## calibration matches.
  cal <- calibrate_c(0.30, 0.60, method = "all")
  expect_equal(unname(cal[["psi"]]), unname(cal[["mdpd"]]), tolerance = 1e-6)
})

test_that("the calibrated c does what it says", {
  ## By construction a residual 3 scale units out should retain 10 percent of
  ## its clean-data estimating-equation influence. To solver precision, not to
  ## a grid step: the tolerance here is what caught the grid fallback.
  for (m in c("mlqe", "psi", "mdpd")) {
    cc <- calibrate_c(0.30, 0.60, method = m)
    expect_equal(sfa:::.weight_ratio(m, 0.30, 0.60, unname(cc), k = 3),
                 0.10, tolerance = 1e-8)
  }
})

test_that("the influence ratio is non-monotone, and both roots are reported", {
  ## Not a curiosity: it is why uniroot() over the whole interval is refused,
  ## and why the first implementation silently returned a grid point instead of
  ## a root. Psi/MDPD cross the target twice; MLqE crosses once.
  cal <- calibrate_c(0.30, 0.60, method = "all")
  rt  <- attr(cal, "roots")
  expect_length(rt[["mlqe"]], 1L)
  expect_length(rt[["mdpd"]], 2L)
  ## The larger root is the one returned.
  expect_equal(unname(cal[["mdpd"]]), max(rt[["mdpd"]]))
  expect_lt(rt[["mdpd"]][1], rt[["mdpd"]][2])
  ## Both really are roots, and the ratio really does dip below the target in
  ## between -- which is what makes them two crossings rather than one.
  for (r in rt[["mdpd"]]) {
    expect_equal(sfa:::.weight_ratio("mdpd", 0.30, 0.60, r, k = 3), 0.10,
                 tolerance = 1e-8)
  }
  mid <- mean(rt[["mdpd"]])
  expect_lt(sfa:::.weight_ratio("mdpd", 0.30, 0.60, mid, k = 3), 0.10)
})

test_that("density_weights are in (0, 1] and order with the density", {
  set.seed(2)
  e <- rnorm(300, 0, 0.30) - abs(rnorm(300, 0, 0.60))
  w <- density_weights(e, sigma_v = 0.30, sigma_u = 0.60, c = 0.217)
  expect_length(w, length(e))
  expect_true(all(w > 0 & w <= 1))
  expect_equal(max(w), 1)
  f <- sfa:::.dens_nhn(e, 0.30, 0.60)
  expect_equal(order(w), order(f))
})

test_that("density_weights are all one at the maximum likelihood endpoint", {
  e <- rnorm(50, 0, 0.3) - abs(rnorm(50, 0, 0.6))
  expect_equal(density_weights(e, 0.30, 0.60, c = 0), rep(1, 50))
})

test_that("density_weights requires the scale parameters for a bare vector", {
  expect_error(density_weights(rnorm(10)), "required")
})

## ---------------------------------------------------------------------------
## The adapters, against a real sfm() fit
## ---------------------------------------------------------------------------

nhn_fit <- function(seed = 3, n = 200, ...) {
  set.seed(seed)
  x <- runif(n, 1, 10)
  dat <- data.frame(y = 1 + 0.5 * log(x) + rnorm(n, 0, 0.3) -
                        abs(rnorm(n, 0, 0.6)), x = log(x))
  sfm(y ~ x, data = dat, model_name = "NHN", ...)
}

test_that("the scale accessor inverts sfm()'s (lambda, sigma) reporting", {
  skip_on_cran()
  fit <- nhn_fit()
  ## The layout the adapter has to cope with. If this assertion ever fails the
  ## package changed how it reports NHN, and .robust_scales() must change too.
  expect_true(all(c("lambda", "sigma") %in% names(fit$coefficients)))
  expect_false(any(c("sigma_v", "sigma_u") %in% names(fit$coefficients)))

  sv <- sfa:::.robust_get(fit, "sigma_v")
  su <- sfa:::.robust_get(fit, "sigma_u")
  ## The defining identities, not a restatement of the same two lines.
  expect_equal(su / sv, unname(fit$coefficients[["lambda"]]))
  expect_equal(sqrt(sv^2 + su^2), unname(fit$coefficients[["sigma"]]))
  expect_true(sv > 0 && su > 0)

  ## A direct (sigma_v, sigma_u) layout is still honoured.
  expect_equal(sfa:::.robust_scales(c(sigma_v = 0.3, sigma_u = 0.6)),
               c(sigma_v = 0.3, sigma_u = 0.6))
  expect_null(sfa:::.robust_scales(c(a = 1, b = 2)))
  expect_error(sfa:::.robust_get(structure(list(coefficients = c(a = 1)),
                                           class = "sfareg"), "sigma_v"),
               "neither")
})

test_that("residuals are rebuilt in the v - u orientation", {
  skip_on_cran()
  fit <- nhn_fit()
  e <- sfa:::.robust_residuals(fit)
  expect_length(e, fit$nobs)
  ## Reconstructed independently here, so this is a check and not an echo.
  d <- eval(fit$call$data, envir = environment(fit$formula))
  X <- stats::model.matrix(fit$formula, stats::model.frame(fit$formula, d))
  b <- fit$coefficients[colnames(X)]
  expect_equal(e, as.numeric(d$y - X %*% b))
  ## A production frontier subtracts u, so the residuals must lean negative.
  expect_lt(mean(e), 0)
})

test_that("the refit closure passes a fit, not a parameter vector", {
  skip_on_cran()
  ## sfm(start_from = ) requires an "sfareg" object and matches by parameter
  ## name; handed a numeric vector it stops. The closure's tryCatch would
  ## swallow that and report a failed candidate, so the bug is only visible
  ## from the outside as "no candidate was scorable". Both halves are asserted.
  fit <- nhn_fit()
  expect_error(sfm(y ~ x, data = eval(fit$call$data,
                                      envir = environment(fit$formula)),
                   model_name = "NHN",
                   start_from = as.numeric(fit$coefficients)),
               "sfareg")
  expect_s3_class(sfa:::.robust_ref_start(fit), "sfareg")

  refit <- sfa:::.robust_refit_fn(fit, "mlqe")
  r0 <- refit(0, fit)
  r2 <- refit(0.2, fit)
  expect_true(r0$ok)
  expect_true(r2$ok)
  ## c = 0 is the maximum likelihood endpoint, so the refit must reproduce the
  ## original fit rather than merely converge somewhere.
  expect_equal(r0$sigma_v, sfa:::.robust_get(fit, "sigma_v"), tolerance = 1e-6)
  expect_equal(r0$objective, as.numeric(stats::logLik(fit)), tolerance = 1e-6)
  ## Robustification pulls the scales in on clean data with a few long tails.
  expect_lt(r2$sigma_u, r0$sigma_u)

  expect_error(sfa:::.robust_refit_fn(fit, "mlqe")(0.1, "not a fit")$ok, NA)
  expect_false(refit(0.1, "not a fit")$ok)
})

test_that("density_weights reads the tuning value off a robust fit", {
  skip_on_cran()
  fit <- nhn_fit(robust = "mlqe", c_mlqe = 0.217)
  expect_equal(fit$robust_c, 0.217)
  w <- density_weights(fit)
  expect_length(w, fit$nobs)
  expect_true(all(w > 0 & w <= 1))
  expect_equal(max(w), 1)
  ## The weight orders inversely with distance from the fitted surface.
  e <- sfa:::.robust_residuals(fit)
  expect_equal(order(w), order(sfa:::.dens_nhn(e,
    sfa:::.robust_get(fit, "sigma_v"), sfa:::.robust_get(fit, "sigma_u"))))
  ## An MLE fit carries no tuning value, so every weight is one.
  expect_equal(density_weights(nhn_fit()), rep(1, 200))
})

## ---------------------------------------------------------------------------
## Integration test (skipped unless a fitted NHN model can be produced quickly)
## ---------------------------------------------------------------------------
test_that("hscore_select returns a coherent object", {
  skip_on_cran()
  skip_if_not(exists("sfm"), "sfm() not available")
  set.seed(3)
  n  <- 200
  x  <- runif(n, 1, 10)
  y  <- 1 + 0.5 * log(x) + rnorm(n, 0, 0.3) - abs(rnorm(n, 0, 0.6))
  dat <- data.frame(y = y, x = log(x))
  fit <- try(sfm(y ~ x, data = dat, model_name = "NHN"), silent = TRUE)
  skip_if(inherits(fit, "try-error"), "could not fit the reference model")

  sel <- hscore_select(fit, method = "mlqe", range = c(0, 0.2), coarse = 0.05,
                       fine = 0.01, half_width = 0.05)
  expect_s3_class(sel, "sfa_hscore")
  expect_true(sel$c >= 0 && sel$c <= 0.2)
  expect_true(is.finite(sel$hscore))
  expect_true(all(c("c", "hscore", "stage") %in% names(sel$path)))
  ## the reported minimum really is the minimum over the scorable path
  expect_equal(sel$hscore, min(sel$path$hscore, na.rm = TRUE), tolerance = 1e-10)
})

## ---------------------------------------------------------------------------
## Gap A39. The weights and the robust objectives are formed in logs, so an
## observation whose density falls below the smallest positive double still
## gets its own weight and keeps its place in the ordering.
## ---------------------------------------------------------------------------

## A sharply peaked fit against a spread of residuals, which is what these data
## produce: maximum likelihood returns sigma_v near 0.04 and lambda near 24, and
## then log f in the upper tail runs to several thousand below zero -- far past
## log(.Machine$double.xmin) = -708.4. A deterministic grid keeps the test
## exact rather than dependent on a draw landing in the tail.
tail_grid <- function() list(e = seq(-2, 4, length.out = 400),
                             sv = 0.0408, su = 0.9851, c = 0.2166)

test_that("the tail design really does pass the natural-scale floor", {
  g <- tail_grid()
  lf <- sfa:::.dens_nhn(g$e, g$sv, g$su, log = TRUE)
  expect_gt(sum(lf < log(.Machine$double.xmin)), 100)
  expect_lt(min(lf), -4000)
})

test_that("weights past the floor keep their ordering", {
  g  <- tail_grid()
  lf <- sfa:::.dens_nhn(g$e, g$sv, g$su, log = TRUE)
  w  <- density_weights(g$e, sigma_v = g$sv, sigma_u = g$su, c = g$c)

  ## Forming f first and then raising it to the power c put 165 of these 400
  ## observations on one identical positive weight and inverted the order
  ## among them. The weight must be non-decreasing in the density.
  expect_false(is.unsorted(w[order(lf)]))

  ## What remains tied is tied at zero, which is the correct double for a
  ## weight that is genuinely below the representable range -- not a floor.
  expect_equal(unique(w[duplicated(w)]), 0)
})

test_that("log weights are exact where the natural scale cannot reach", {
  g  <- tail_grid()
  lf <- sfa:::.dens_nhn(g$e, g$sv, g$su, log = TRUE)
  lw <- density_weights(g$e, sigma_v = g$sv, sigma_u = g$su, c = g$c, log = TRUE)

  expect_equal(lw, g$c * (lf - max(lf)), tolerance = 1e-12)
  expect_equal(max(lw), 0)
  expect_equal(order(lw), order(lf))
  ## strictly ordered, with no ties at all, over a span the natural scale
  ## collapses to zero
  expect_equal(anyDuplicated(lw), 0L)
  expect_lt(min(lw), -1000)
})

test_that("log = TRUE and the default agree wherever the default is exact", {
  set.seed(4)
  e  <- rnorm(300, 0, 0.30) - abs(rnorm(300, 0, 0.60))
  w  <- density_weights(e, sigma_v = 0.30, sigma_u = 0.60, c = 0.217)
  lw <- density_weights(e, sigma_v = 0.30, sigma_u = 0.60, c = 0.217, log = TRUE)
  expect_equal(exp(lw), w, tolerance = 1e-12)
})

test_that("log weights are zero at the maximum likelihood endpoint", {
  e <- rnorm(50, 0, 0.3) - abs(rnorm(50, 0, 0.6))
  expect_equal(density_weights(e, 0.30, 0.60, c = 0, log = TRUE), rep(0, 50))
})

test_that("normalize = FALSE returns c * log f unshifted", {
  g  <- tail_grid()
  lf <- sfa:::.dens_nhn(g$e, g$sv, g$su, log = TRUE)
  lw <- density_weights(g$e, sigma_v = g$sv, sigma_u = g$su, c = g$c,
                        normalize = FALSE, log = TRUE)
  expect_equal(lw, g$c * lf, tolerance = 1e-12)
})

test_that("the robust objectives carry the density in the exponent", {
  ## The ingredient is what changes: exp(loglik) is exactly zero once loglik
  ## passes about -745, so raising it to the power c discarded the term
  ## outright, whereas exp(c * loglik) is an ordinary number there.
  cc <- 0.2166
  expect_identical(exp(-3000)^cc, 0)
  expect_gt(exp(cc * -3000), 0)

  ll  <- c(-50, -800, -3000)
  vec <- sfa:::.robust_objective_vec("mlqe", ll, c = cc)
  expect_equal(vec, -(exp(cc * ll) - 1) / cc, tolerance = 1e-15)
  expect_true(all(is.finite(vec)))
  expect_false(is.unsorted(vec))

  ## And the honest limit of that: at these depths the recovered term is far
  ## below the resolution of the 1 it is subtracted from, so the contribution
  ## is still 1/c to the last bit. Nothing anyone has fitted moves because of
  ## this change -- it removes a discontinuity, it does not shift a maximiser.
  expect_identical(vec[3], 1 / cc)
})

## ---------------------------------------------------------------------------
## opt$value is a DIVERGENCE for these fits, not a negative log-likelihood.

test_that("logLik() refuses robust divergence fits instead of returning the objective", {
  skip_on_cran()
  d <- as.data.frame(cs_small(N = 300))
  mle <- sfm(y_pcs ~ x1 + x2, model_name = "NHN", data = d)

  ## The MLE is unaffected: -opt$value IS its log-likelihood.
  expect_equal(as.numeric(logLik(mle)), -mle$opt$value)
  expect_true(is.finite(AIC(mle)))

  for (r in c("mlqe", "psi", "mdpd")) {
    f <- suppressWarnings(sfm(y_pcs ~ x1 + x2, model_name = "NHN", data = d,
      robust = r))
    expect_identical(f$robust, r)
    ## Returning -opt$value here handed the robust fit an AIC of -2471 against
    ## the MLE's +609 -- a 3080-point advantage that is purely a change of
    ## objective, reported with no warning. psi was worse still, at -58807.
    expect_warning(ll <- logLik(f), "not defined for this fit")
    expect_true(is.na(as.numeric(ll)))
    expect_s3_class(ll, "logLik")
    ## The attributes survive, so AIC()/BIC() propagate NA rather than erroring.
    expect_equal(attr(ll, "df"), length(f$opt$par))
    expect_equal(attr(ll, "nobs"), nrow(d))
    expect_true(is.na(suppressWarnings(AIC(f))))
    expect_true(is.na(suppressWarnings(BIC(f))))
    ## estfun() and TIC() already refused these; logLik() now agrees with them
    ## rather than quietly disagreeing. keep_objective = TRUE is needed to
    ## reach the robust-specific refusal rather than the generic one.
    fk <- suppressWarnings(sfm(y_pcs ~ x1 + x2, model_name = "NHN", data = d,
      robust = r, keep_objective = TRUE))
    expect_error(estfun.sfareg(fk), "robust divergence estimators")
  }
})

test_that("estfun() refuses a robust fit for the right reason, not the generic one", {
  skip_on_cran()
  d <- as.data.frame(cs_small(N = 300))
  ## Without keep_objective the objective check used to fire first, so a
  ## robust fit was told to "Refit with keep_objective = TRUE" -- advice that
  ## cannot help, because the refit then hits the robust refusal. The robust
  ## check now comes first.
  f <- suppressWarnings(sfm(y_pcs ~ x1 + x2, model_name = "NHN", data = d,
    robust = "mdpd"))
  expect_null(f$objective)
  expect_error(estfun.sfareg(f), "robust divergence estimators")
  ## And specifically does NOT send the user off to refit.
  msg <- tryCatch(estfun.sfareg(f), error = function(e) conditionMessage(e))
  expect_false(grepl("keep_objective", msg, fixed = TRUE))

  ## A non-robust fit without keep_objective still gets the generic message.
  g <- sfm(y_pcs ~ x1 + x2, model_name = "NHN", data = d)
  expect_error(estfun.sfareg(g), "does not retain its likelihood")
})

test_that("print() names the objective it is showing", {
  skip_on_cran()
  d <- as.data.frame(cs_small(N = 300))
  mle <- sfm(y_pcs ~ x1 + x2, model_name = "NHN", data = d)
  expect_output(print(mle), "log likelihood:")

  rob <- suppressWarnings(sfm(y_pcs ~ x1 + x2, model_name = "NHN", data = d,
    robust = "mdpd"))
  ## Was "log likelihood: 1240.59", which is an invitation to compare it with
  ## a real one.
  expect_output(print(rob), "mdpd objective \\(NOT a log likelihood\\)")
  expect_failure(expect_output(print(rob), "^log likelihood:"))
})

test_that("calibrate_c() reports the ratio actually reached", {
  msg <- NULL
  r <- withCallingHandlers(
    calibrate_c(0.3, 0.6, "mlqe", target = 100, range = c(0.01, 0.05)),
    warning = function(w) {
      msg <<- conditionMessage(w)
      invokeRestart("muffleWarning")
    }
  )
  reached <- sfa:::.weight_ratio("mlqe", 0.3, 0.6, as.numeric(r), 3)
  expect_lt(reached, 100)
  expect_match(msg, format(reached, digits = 4), fixed = TRUE)
})

test_that("hscore_select() and calibrate_c() name what they need (#178)", {
  set.seed(178)
  n <- 150
  d <- data.frame(x1 = runif(n))
  d$y <- 1 + 0.5 * d$x1 + rnorm(n, 0, 0.2) - abs(rnorm(n, 0, 0.4))
  expect_error(hscore_select(list(a = 1)), "needs a fit from sfm()", fixed = TRUE)
  f <- sfm(y ~ x1, model_name = "NE", data = d)
  expect_error(hscore_select(f), "this fit is 'NE'", fixed = TRUE)
  expect_error(calibrate_c(-1, 1), "sigma_v must be positive")
  expect_error(calibrate_c(1, -1), "sigma_u must be positive")
})
