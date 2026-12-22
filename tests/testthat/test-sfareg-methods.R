## The standard modelling generics on class "sfareg".

test_that("coef/vcov/logLik/nobs are mutually consistent", {
  skip_on_cran()
  d <- cs_small(N = 300)
  fit <- sfm(y_pcs ~ x1 + x2, model_name = "NHN", data = d)

  expect_equal(coef(fit), fit$out[, "par"])
  expect_equal(nobs(fit), nrow(d))
  expect_equal(dim(vcov(fit)), rep(length(coef(fit)), 2))
  expect_equal(rownames(vcov(fit)), names(coef(fit)))
  ## Standard errors are the square roots of the diagonal of vcov.
  expect_equal(unname(sqrt(diag(vcov(fit)))), unname(fit$std.errors),
    tolerance = 1e-8
  )
  ## t-values are par/se.
  expect_equal(unname(fit$t.values), unname(fit$coefficients / fit$std.errors),
    tolerance = 1e-8
  )

  ll <- logLik(fit)
  expect_s3_class(ll, "logLik")
  ## df is the number ESTIMATED. For sfm() that equals the number reported,
  ## but the two differ for ivsfm("IVLIML") -- see test-model-selection.R.
  expect_equal(attr(ll, "df"), length(fit$opt$par))
  expect_equal(attr(ll, "df"), length(coef(fit)))
  expect_equal(attr(ll, "nobs"), nrow(d))
  ## AIC/BIC follow from logLik, so check they agree with the definition.
  expect_equal(AIC(fit), -2 * as.numeric(ll) + 2 * length(coef(fit)),
    tolerance = 1e-8
  )
  expect_equal(BIC(fit), -2 * as.numeric(ll) + log(nrow(d)) * length(coef(fit)),
    tolerance = 1e-8
  )
})

test_that("fitted + residuals reconstructs the response exactly", {
  skip_on_cran()
  d <- cs_small(N = 300)
  fit <- sfm(y_pcs ~ x1 + x2, model_name = "NHN", data = d)
  expect_length(fitted(fit), nrow(d))
  expect_length(residuals(fit), nrow(d))
  expect_equal(fitted(fit) + residuals(fit), d$y_pcs,
    tolerance = 1e-10,
    ignore_attr = TRUE
  )
})

test_that("predict() on the training data equals fitted()", {
  skip_on_cran()
  d <- cs_small(N = 300)
  fit <- sfm(y_pcs ~ x1 + x2, model_name = "NHN", data = d)
  expect_equal(unname(predict(fit)), unname(fitted(fit)), tolerance = 1e-10)
})

test_that("predict() honours newdata", {
  skip_on_cran()
  d <- cs_small(N = 300)
  fit <- sfm(y_pcs ~ x1 + x2, model_name = "NHN", data = d)
  nd <- data.frame(x1 = c(0, 1, 2), x2 = c(1, 1, 1))
  p <- predict(fit, newdata = nd)
  expect_length(p, 3)
  expect_true(all(is.finite(p)))
  ## The frontier is linear in x1, so equal steps in x1 give equal steps in p.
  expect_equal(diff(p)[1], diff(p)[2], tolerance = 1e-8)
  ## And the slope is the fitted x1 coefficient.
  expect_equal(unname(diff(p)[1]), unname(coef(fit)["x1"]), tolerance = 1e-8)
})

test_that("the generics work on panel fits too", {
  skip_on_cran()
  d <- panel_small(t = 6, N = 40)
  fit <- fit_tfe_quietly(psfm(y_tfe ~ x1_w + x2_w,
    model_name = "TFE",
    data = d, individual = "name"
  ))
  expect_equal(nobs(fit), nrow(d))
  expect_true(is.finite(as.numeric(logLik(fit))))
  ## as.numeric() strips plm's pseries class off the stored response.
  expect_equal(as.numeric(fitted(fit) + residuals(fit)), as.numeric(d$y_tfe),
    tolerance = 1e-10
  )
})

test_that("nobs() works when the fit happens inside another function", {
  ## sfm() does not store the data on the fitted object, so nobs() has to
  ## re-evaluate the call's `data` argument. Resolving it against
  ## parent.frame() finds a global but not a local, which made BIC() -- which
  ## needs the "nobs" attribute -- return NA from inside any function.
  d <- cs_small(N = 200)
  fit_inside <- function(dat) {
    sfm(y_pcs ~ x1 + x2,
      model_name = "NHN",
      data = dat
    )
  }
  local({
    dat <- d
    fit <- fit_inside(dat)
    expect_equal(nobs(fit), nrow(dat))
    expect_equal(attr(logLik(fit), "nobs"), nrow(dat))
    expect_true(is.finite(BIC(fit)))
  })
})

test_that("logLik() declines to answer for the non-likelihood estimators", {
  d <- panel_small()
  for (mn in c("SSFE", "GTRE_SEQ1", "GTRE_SEQ2")) {
    fit <- try(suppressWarnings(psfm(y_gtre ~ x1 + x2,
      model_name = mn,
      data = d, individual = "name"
    )), silent = TRUE)
    if (inherits(fit, "try-error")) next
    expect_warning(ll <- logLik(fit))
    expect_true(is.na(ll), info = mn)
    expect_true(is.na(suppressWarnings(AIC(fit))), info = mn)
  }
})

test_that("print() and summary() run without error and return invisibly", {
  skip_on_cran()
  fit <- sfm(y_pcs ~ x1 + x2, model_name = "NHN", data = cs_small(N = 200))
  expect_output(print(fit))
  expect_output(summary(fit))
  expect_invisible(print(fit))
})

test_that(paste0(
  "vcov(type = \"bhhh\") is an alternative to the Hessian, ",
  "not a copy of it"
), {
  skip_on_cran()
  set.seed(4)
  n <- 400
  x1 <- rnorm(n)
  x2 <- rnorm(n)
  y <- 0.5 + 0.5 * x1 + 0.5 * x2 + rnorm(n, 0, 0.3) - abs(rnorm(n))
  d <- data.frame(y, x1, x2)

  f <- sfm(y ~ x1 + x2, model_name = "NHN", data = d, keep_objective = TRUE)
  H <- vcov(f)
  B <- vcov(f, type = "bhhh")

  expect_equal(dim(B), dim(H))
  expect_identical(dimnames(B), dimnames(H))
  expect_true(all(diag(B) > 0))

  ## Under correct specification the information-matrix equality holds, so the
  ## two should agree closely without being identical. Both halves matter: far
  ## apart would mean one of them is wrong, identical would mean `type` is
  ## being ignored.
  r <- sqrt(diag(B)) / sqrt(diag(H))
  expect_true(all(r > 0.8 & r < 1.25))
  expect_false(isTRUE(all.equal(B, H)))

  ## BHHH is built from the scores, so it needs the retained objective.
  g <- sfm(y ~ x1 + x2, model_name = "NHN", data = d)
  expect_error(vcov(g, type = "bhhh"), "keep_objective")

  expect_error(vcov(f, type = "nonsense"))
})

test_that("print() returns the fit invisibly and names the model", {
  d <- .rpe_data()
  f <- sfm(yp ~ x, data = d, model_name = "NHN")
  out <- capture.output(r <- withVisible(print(f)))
  expect_false(r$visible)
  expect_identical(r$value, f)
  expect_true(any(grepl("Model: NHN", out, fixed = TRUE)))
})

test_that(paste0(
  "fitted/residuals/predict drop the rows a determinant ",
  "argument dropped"
), {
  d <- .rpe_data()
  d$z[c(5, 17)] <- NA
  d$w[c(3, 40)] <- NA
  check <- function(f, info) {
    n <- nobs(f)
    expect_length(fitted(f), n)
    expect_length(residuals(f), n)
    expect_no_warning(r <- predict(f, type = "response"))
    expect_length(r, n)
  }
  fu <- sfm(yp ~ x, data = d, model_name = "NHN", uhet = ~z)
  expect_equal(nobs(fu), 298L)
  check(fu, "uhet")
  fv <- sfm(yp ~ x, data = d, model_name = "NHN", vhet = ~w)
  check(fv, "vhet")
  dz <- as.data.frame(data_gen_cs(
    N = 200, rand = 1, sig_u = 0.5, sig_v = 0.2, cons = 1,
    beta1 = 0.5, beta2 = 0.3, a = 5, mu = 0.1
  ))
  set.seed(9)
  dz$w <- rnorm(200)
  dz$w[c(5, 6)] <- NA
  fz <- suppressWarnings(zsfm(y_zisf ~ x1 + x2,
    data = dz, model_name = "ZISF",
    vhet = ~w
  ))
  expect_equal(nobs(fz), 198L)
  expect_length(fitted(fz), 198L)
  expect_length(residuals(fz), 198L)
})

test_that(paste0(
  "predict(newdata) on a `y ~ .` fit takes its terms from ",
  "the estimation data"
), {
  skip_on_cran()
  set.seed(1)
  n <- 300
  d <- data.frame(x1 = rnorm(n), f = factor(sample(c("a", "b", "c"), n, TRUE)))
  d$y <- 1 + 0.5 * d$x1 + 0.8 * (d$f == "b") + rnorm(n, 0, 0.3) -
    abs(rnorm(n, 0, 0.5))
  f_dot <- sfm(y ~ ., data = d, model_name = "NHN")
  cf <- coef(f_dot)
  ## An extra column, and a factor carrying only some of the levels: the
  ## prediction used to drop the "fb" effect from the first row.
  nd <- data.frame(x1 = c(0, 0), f = factor(c("b", "c")), id = 1:2)
  want <- cf[["(Intercept)"]] + c(cf[["fb"]], cf[["fc"]])
  expect_equal(predict(f_dot, newdata = nd), want, tolerance = 1e-10)
  expect_equal(predict(f_dot, newdata = nd[, 1:2]), want, tolerance = 1e-10)
})

test_that("residuals() on a `y ~ .` fit drops the rows the fit dropped", {
  skip_on_cran()
  set.seed(2)
  n <- 200
  d <- data.frame(x1 = rnorm(n), x2 = rnorm(n))
  d$y <- 1 + 0.5 * d$x1 + rnorm(n, 0, 0.3) - abs(rnorm(n, 0, 0.5))
  d$x1[c(4, 9)] <- NA
  f_dot <- sfm(y ~ ., data = d, model_name = "NE")
  f_exp <- sfm(y ~ x1 + x2, data = d, model_name = "NE")
  expect_equal(nobs(f_dot), n - 2L)
  r <- expect_no_warning(residuals(f_dot))
  expect_length(r, n - 2L)
  expect_equal(r, residuals(f_exp), tolerance = 1e-6)
  expect_length(predict(f_dot, type = "response"), n - 2L)
})

test_that("predict(type = \"response\") refuses newdata (#178)", {
  d <- cs_small(N = 150)
  fit <- sfm(y_pcs ~ x1 + x2, model_name = "NHN", data = d)
  expect_error(predict(fit, newdata = d[1:5, ], type = "response"),
    "only available for the estimation sample",
    fixed = TRUE
  )
})
