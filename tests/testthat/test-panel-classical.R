## Cornwell-Schmidt-Sickles (1990) and Lee-Schmidt (1993).

.cl_panel <- function(N = 90, Tt = 8, seed = 3) {
  set.seed(seed)
  d <- expand.grid(t = seq_len(Tt), name = seq_len(N))
  d$year <- d$t
  n <- nrow(d)
  d$x1 <- runif(n, 1, 5)
  d$x2 <- runif(n, 1, 5)
  d
}

test_that("CSS recovers the frontier under firm-specific quadratic effects", {
  skip_on_cran()
  d <- .cl_panel()
  N <- max(d$name)
  th <- cbind(rnorm(N, 0, .5), rnorm(N, 0, .08), rnorm(N, 0, .008))
  d$y <- 0.6 * d$x1 + 0.3 * d$x2 +
    th[d$name, 1] + th[d$name, 2] * d$t + th[d$name, 3] * d$t^2 +
    rnorm(nrow(d), 0, .2)

  f <- psfm(y ~ x1 + x2,
    model_name = "CSS", data = d,
    individual = "name", time = "year"
  )

  expect_s3_class(f, "sfareg")
  expect_identical(names(coef(f)), c("x1", "x2"))
  expect_true(all(abs(coef(f) - c(0.6, 0.3)) < 3 * f$std.errors))
  expect_equal(f$sigma_v, 0.2, tolerance = 0.05)
  expect_equal(dim(f$theta), c(N, 3L))
  ## Time-varying, and normalized within each period.
  expect_length(f$u_hat, nrow(d))
  expect_true(all(f$u_hat >= 0))
  expect_true(all(tapply(f$u_hat, d$year, min) < 1e-8))
  ## Not maximum likelihood, so no information criteria.
  expect_true(is.na(suppressWarnings(as.numeric(logLik(f)))))
})

test_that("LS recovers the common temporal pattern and the frontier", {
  skip_on_cran()
  d <- .cl_panel(seed = 9)
  N <- max(d$name)
  delta_true <- c(1, 1.4, 1.9, 2.3, 2.5, 2.4, 2.0, 1.5)
  ai <- -abs(rnorm(N, 0, .6))
  d$y <- 0.6 * d$x1 + 0.3 * d$x2 + delta_true[d$t] * ai[d$name] +
    rnorm(nrow(d), 0, .2)

  g <- psfm(y ~ x1 + x2,
    model_name = "LS", data = d,
    individual = "name", time = "year"
  )

  expect_true(all(abs(coef(g) - c(0.6, 0.3)) < 3 * g$std.errors))
  expect_true(g$ls_converged)
  ## delta_1 is the normalization, so it is 1 exactly.
  expect_equal(unname(g$delta[1]), 1)
  ## The shape is what is identified; correlate rather than compare levels.
  expect_gt(cor(as.numeric(g$delta), delta_true), 0.99)
  expect_gt(abs(cor(g$alpha_i, ai)), 0.95)
  expect_true(all(tapply(g$u_hat, d$year, min) < 1e-8))
})

test_that("CSS refuses what it cannot identify", {
  skip_on_cran()
  d <- .cl_panel(N = 30, Tt = 3)
  d$y <- 0.6 * d$x1 + rnorm(nrow(d), 0, .2)
  ## T = 3 saturates the firm quadratic exactly.
  expect_error(
    psfm(y ~ x1 + x2, "CSS", d, individual = "name", time = "year"),
    "fewer than 4 periods"
  )

  d2 <- .cl_panel(N = 40, Tt = 8)
  d2$trend <- d2$t
  d2$y <- 0.6 * d2$x1 + rnorm(nrow(d2), 0, .2)
  ## A pure time trend is spanned by every firm's own quadratic.
  expect_error(
    psfm(y ~ x1 + trend, "CSS", d2, individual = "name", time = "year"),
    "not separately identified"
  )
})

test_that("both estimators drop the intercept into the firm effect", {
  skip_on_cran()
  d <- .cl_panel(N = 40, Tt = 6)
  d$y <- 2 + 0.6 * d$x1 + 0.3 * d$x2 - abs(rnorm(nrow(d), 0, .4)) +
    rnorm(nrow(d), 0, .2)
  for (m in c("CSS", "LS")) {
    f <- psfm(y ~ x1 + x2, m, d, individual = "name", time = "year")
    expect_false("(Intercept)" %in% names(coef(f)))
    expect_equal(nobs(f), nrow(d))
  }
})

## Schmidt-Sickles random effects (SSRE) and correlated random effects (SSCRE).

.ss_panel <- function(N = 80, Tt = 8, corr = 0, seed = 11) {
  set.seed(seed)
  d <- expand.grid(t = seq_len(Tt), name = seq_len(N))
  d$year <- d$t
  ## The firm effect, and regressors correlated with it by `corr`. corr = 0 is
  ## the world RE assumes; corr > 0 is the world it is wrong in.
  a_i <- -abs(rnorm(N, 0, 0.8))
  d$x1 <- runif(nrow(d), 1, 5) + corr * a_i[d$name]
  d$x2 <- runif(nrow(d), 1, 5)
  d$y <- 0.6 * d$x1 + 0.3 * d$x2 + a_i[d$name] + rnorm(nrow(d), 0, 0.25)
  attr(d, "alpha") <- a_i
  d
}

test_that("SSCRE reproduces the within estimator exactly (Mundlak)", {
  skip_on_cran()
  d <- .ss_panel()
  fe <- psfm(y ~ x1 + x2, "SSFE", d, individual = "name", time = "year")
  cre <- psfm(y ~ x1 + x2, "SSCRE", d, individual = "name", time = "year")
  ## Adding the group means to a random-effects fit recovers the within
  ## slopes. This is Mundlak (1978) and it is exact, not approximate.
  expect_equal(coef(cre)[c("x1", "x2")], coef(fe)[c("x1", "x2")],
    tolerance = 1e-6
  )
  expect_true(all(c(".mean_x1", ".mean_x2") %in% names(coef(cre))))
})

test_that("RE is biased under correlated effects where CRE is not", {
  skip_on_cran()
  ## x1 correlated with the firm effect: exactly what RE assumes away.
  d <- .ss_panel(corr = 1.5, seed = 4)
  re <- psfm(y ~ x1 + x2, "SSRE", d, individual = "name", time = "year")
  cre <- psfm(y ~ x1 + x2, "SSCRE", d, individual = "name", time = "year")
  err_re <- abs(coef(re)[["x1"]] - 0.6)
  err_cre <- abs(coef(cre)[["x1"]] - 0.6)
  expect_gt(err_re, err_cre)
  expect_lt(err_cre, 0.05)
  ## And the Mundlak term is what detects it -- significant here, unlike in
  ## the uncorrelated design above.
  expect_gt(abs(cre$t.values[[".mean_x1"]]), 2)
})

test_that("SSRE and SSCRE return per-observation scores and no logLik", {
  skip_on_cran()
  d <- .ss_panel()
  for (m in c("SSRE", "SSCRE")) {
    f <- psfm(y ~ x1 + x2, m, d, individual = "name", time = "year")
    expect_equal(nobs(f), nrow(d))
    expect_length(f$exp_u_hat, nrow(d))
    expect_true(all(f$u_hat >= 0))
    ## One firm is the benchmark, so its inefficiency is exactly zero.
    expect_equal(min(f$u_hat), 0)
    expect_length(f$alpha_hat, max(d$name))
    expect_true(is.na(suppressWarnings(as.numeric(logLik(f)))))
  }
})

test_that("SSCRE refuses a design with nothing to correct", {
  skip_on_cran()
  d <- .ss_panel(N = 40, Tt = 5)
  ## A regressor constant within firm is what RE exists to identify; with only
  ## such regressors there are no Mundlak means to form.
  d$z <- rep(rnorm(40), each = 5)
  expect_error(
    psfm(y ~ z, "SSCRE", d, individual = "name", time = "year"),
    "nothing for the Mundlak means to correct"
  )
})

## Singular variance components: a named, actionable error instead of LAPACK.

.ss_cohort <- function() {
  ## Firms enter in four cohorts, so factor(year) is only PARTLY collinear
  ## between firms -- the design that used to die inside plm::ercomp().
  d <- .ss_panel(N = 60, Tt = 12, seed = 5)
  start <- ((d$name - 1) %% 4) * 3 + 1
  d[d$t >= start, ]
}

test_that(paste0(
  "SSRE names the between-collinear columns instead of a ",
  "LAPACK error"
), {
  d <- .ss_cohort()
  err <- tryCatch(
    psfm(y ~ x1 + x2 + factor(year), "SSRE", d,
      individual = "name", time = "year"
    ),
    error = function(e) conditionMessage(e)
  )
  expect_type(err, "character")
  expect_false(grepl("Lapack|dgesv", err))
  expect_match(err, "rank deficient")
  expect_match(err, "factor\\(year\\)")
  expect_match(err, "SSFE")
})

## Gap A21. SSCRE's variance components are Swamy-Arora's for the model without
## the Mundlak means. plm computes exactly those on a balanced panel; on an
## unbalanced one its Swamy-Arora step was singular, and SSCRE refused to fit.
test_that(paste0(
  "SSCRE fits an unbalanced panel, with the no-Mundlak ",
  "Swamy-Arora components"
), {
  d <- .ss_panel()
  set.seed(7)
  d <- d[-sample(nrow(d), 60), ]
  cre <- psfm(y ~ x1 + x2, "SSCRE", d, individual = "name", time = "year")
  fe <- psfm(y ~ x1 + x2, "SSFE", d, individual = "name", time = "year")
  expect_equal(coef(cre)[c("x1", "x2")], coef(fe)[c("x1", "x2")],
    tolerance = 1e-6
  )
  e0 <- plm::ercomp(y ~ x1 + x2, d, effect = "individual", index = "name")
  expect_equal(cre$ercomp$sigma2, e0$sigma2, tolerance = 1e-10)
  expect_length(cre$exp_u_hat, nrow(d))
  expect_true(all(is.finite(cre$exp_u_hat)))
  expect_s3_class(psfm(y ~ x1 + x2, "SSRE", d,
    individual = "name",
    time = "year"
  ), "sfareg")
})

test_that(paste0(
  "SSCRE's balanced-panel variance components are the ",
  "no-Mundlak Swamy-Arora ones"
), {
  d <- .ss_panel()
  cre <- psfm(y ~ x1 + x2, "SSCRE", d, individual = "name", time = "year")
  e0 <- plm::ercomp(y ~ x1 + x2, d, effect = "individual", index = "name")
  expect_equal(cre$ercomp$sigma2, e0$sigma2, tolerance = 1e-10)
})

## ---------------------------------------------------------------------------
## LS standard errors. beta is estimated from y - delta_t * alpha_i, so its
## variance is built on X orthogonalized against the factor's own derivatives.
## Until 2026-11-12 .fit_ls93() used the raw crossprod(X), which understates
## it: measured at mean(se)/sd = 0.40 and 56% coverage of a nominal 95%
## interval. These assert the algebra and the inequality it guarantees, not a
## number a fit has to land on.
## ---------------------------------------------------------------------------

## Hand-built factor, no fitting: the two-pass sweep must agree with forming
## the whole Jacobian and letting qr() find its rank.
test_that(".ls93_resid_factor matches a brute-force dummy projection", {
  set.seed(404)
  for (cfg in list(c(12, 5), c(25, 4), c(8, 7), c(30, 3))) {
    N <- cfg[1]
    Tn <- cfg[2]
    n <- N * Tn
    id <- factor(rep(seq_len(N), each = Tn))
    tf <- factor(rep(seq_len(Tn), N))
    alpha <- rnorm(N, 1, 1)
    delta <- c(1, rnorm(Tn - 1L, 1, 0.4))
    ## Second column deliberately shares variation with the firm effect; with
    ## an orthogonal X the bug would be invisible and so would a wrong fix.
    W <- cbind(a = rnorm(n), b = rnorm(n) + 0.5 * alpha[as.integer(id)])
    idx <- split(seq_len(n), id, drop = TRUE)

    fast <- sfa:::.ls93_resid_factor(W, id, tf, alpha, delta, idx)
    Zi <- model.matrix(~ id - 1) * delta[as.integer(tf)]
    Zt <- model.matrix(~ tf - 1) * alpha[as.integer(id)]
    slow <- qr.resid(qr(cbind(Zi, Zt)), W)

    expect_equal(unname(fast), unname(slow), tolerance = 1e-9)
  }
})

## alpha -> c*alpha, delta -> delta/c leaves delta_t*alpha_i alone, so the
## projection must not move -- including when the rescaling changes which
## delta column is the largest, and hence which one is dropped.
test_that(".ls93_resid_factor does not depend on the alpha/delta scale split", {
  set.seed(405)
  N <- 20
  Tn <- 6
  n <- N * Tn
  id <- factor(rep(seq_len(N), each = Tn))
  tf <- factor(rep(seq_len(Tn), N))
  alpha <- rnorm(N, 1, 1)
  delta <- c(1, rnorm(Tn - 1L, 1, 0.5))
  W <- cbind(a = rnorm(n), b = rnorm(n) + 0.5 * alpha[as.integer(id)])
  idx <- split(seq_len(n), id, drop = TRUE)

  base <- sfa:::.ls93_resid_factor(W, id, tf, alpha, delta, idx)
  for (cc in c(0.25, 3, -2)) {
    expect_equal(
      sfa:::.ls93_resid_factor(W, id, tf, alpha * cc, delta / cc, idx),
      base,
      tolerance = 1e-9
    )
  }

  ## It is a projection: the factor's own columns have nothing left.
  Zi <- model.matrix(~ id - 1) * delta[as.integer(tf)]
  gone <- sfa:::.ls93_resid_factor(Zi, id, tf, alpha, delta, idx)
  expect_lt(max(abs(gone)), 1e-9)
})

## The defect guard. X'X >= X'MX in the matrix sense, so the reported standard
## error can never be SMALLER than the raw-X one, and must be strictly larger
## wherever X and the factor share variation. This fails if the raw crossprod
## ever comes back.
test_that("LS standard errors exceed the raw-X formula they replaced", {
  skip_on_cran()
  d <- .cl_panel(N = 40, Tt = 6, seed = 11)
  N <- max(d$name)
  ai <- rnorm(N, 0, 0.5)
  delta_true <- c(1, 1.15, 1.3, 1.1, 0.95, 1.2)
  ## x2 correlated with the firm effect, which is where the fault bites.
  d$x2 <- d$x2 + 0.8 * ai[d$name]
  d$y <- 0.6 * d$x1 + 0.3 * d$x2 +
    ai[d$name] * delta_true[d$t] + rnorm(nrow(d), 0, 0.2)

  g <- psfm(y ~ x1 + x2,
    model_name = "LS", data = d,
    individual = "name", time = "year"
  )

  X <- model.matrix(y ~ x1 + x2, data = d)
  X <- X[, setdiff(colnames(X), "(Intercept)"), drop = FALSE]
  raw_se <- sqrt(diag(g$sigma_v^2 * solve(crossprod(X))))

  expect_true(all(g$std.errors >= raw_se * (1 - 1e-8)))
  ## x2 shares variation with the factor, so its SE must move materially.
  expect_gt(g$std.errors[["x2"]] / raw_se[["x2"]], 1.1)
  expect_true(all(is.finite(g$std.errors)))
  ## The fix touches only the variance.
  expect_true(all(abs(coef(g) - c(0.6, 0.3)) < 4 * g$std.errors))
})

test_that("SSCRE fits time dummies on a balanced panel (B14)", {
  d <- .rpc_b()
  d$yr <- as.numeric(as.character(d$year))
  cre <- psfm(y_ssfe ~ x1 + x2 + factor(yr),
    model_name = "SSCRE", data = d,
    individual = "name"
  )
  fe <- psfm(y_ssfe ~ x1 + x2 + factor(yr),
    model_name = "SSFE", data = d,
    individual = "name"
  )
  ## Mundlak's equivalence still holds; the dummies' means (1/T for every
  ## firm) are left out rather than made collinear with the intercept.
  expect_equal(coef(cre)[c("x1", "x2")], coef(fe)[c("x1", "x2")],
    tolerance = 1e-6
  )
  expect_identical(cre$mundlak_terms, c(".mean_x1", ".mean_x2"))
})

test_that("psfm('CSS') counts a short firm's own parameters in df.residual", {
  d <- .rpe_a_panel(t = 6, N = 30, rand = 2)
  d$t <- as.numeric(as.character(d$year))
  d$id <- factor(d$name)
  d <- d[!(as.integer(d$id) <= 8 & d$t > 2), ] # 8 firms observed twice
  f <- suppressWarnings(psfm(y_tre ~ x1 + x2, "CSS",
    data = d,
    individual = "name", time = "year"
  ))
  ## The same estimator as least squares on firm-specific quadratics.
  l <- stats::lm(y_tre ~ x1 + x2 + id + id:t + id:I(t^2) - 1, data = d)
  expect_identical(as.integer(f$df.residual), as.integer(stats::df.residual(l)))
  expect_equal(unname(f$out[, 1]), unname(stats::coef(l)[c("x1", "x2")]),
    tolerance = 1e-8
  )
  expect_equal(unname(f$out[, 2]),
    unname(summary(l)$coefficients[c("x1", "x2"), 2]),
    tolerance = 1e-8
  )
})
