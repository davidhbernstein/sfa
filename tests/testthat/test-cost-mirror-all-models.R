## Every model on a cost frontier, checked against its production fit.
##
## If y = f + v - u then -y = -f - v + u is a cost frontier with the same u,
## so fitting -y with inefdec = FALSE must return the production log
## likelihood, the production scales and scores, and the frontier with its
## sign reversed. A code path that forgets the orientation fails at least one
## of these. The guards compare each list with the function's own formals, so
## a new model cannot be added without a cost check.

.cm_data <- function(d) {
  y <- grep("^y(_|$)", names(d))
  d[y] <- lapply(d[y], `-`)
  d
}

## `frontier` holds the coefficients that change sign; the rest must not.
.cm_check <- function(fun, args, d, lbl,
                      frontier = c("(Intercept)", "x1", "x2"),
                      tol = 1e-3, orient = "inefdec") {
  one <- function(data, production) {
    a <- c(args, list(data = data))
    a[[orient]] <- if (orient == "cost") !production else production
    suppressWarnings(do.call(fun, a))
  }
  p <- one(d, TRUE)
  k <- one(.cm_data(d), FALSE)
  bp <- p$out[, "par"]
  bk <- k$out[, "par"]
  expect_identical(names(bk), names(bp), info = lbl)
  fr <- names(bp) %in% frontier
  expect_true(any(fr), info = lbl)
  expect_equal(bk[fr], -bp[fr], tolerance = tol, info = lbl)
  if (any(!fr)) expect_equal(bk[!fr], bp[!fr], tolerance = tol, info = lbl)
  ll <- function(f) {
    tryCatch(suppressWarnings(as.numeric(logLik(f))), error = function(e) NA)
  }
  expect_equal(ll(k), ll(p), tolerance = 1e-6, info = lbl)
  te <- function(f) {
    tryCatch(suppressWarnings(efficiency(f)), error = function(e) NULL)
  }
  expect_equal(te(k), te(p), tolerance = tol, info = lbl)
  expect_equal(unname(fitted(k)), -unname(fitted(p)),
    tolerance = tol,
    info = lbl
  )
}

.cm_sfm <- c(
  NHN = "y_pcs", NHN_Z = "y_pcs_z", NE = "y_pcs_e", NE_Z = "y_pcs_ez",
  NR = "y_pcs_r", THT = "y_pcs_t", NTN = "y_pcs_tn", NG = "y_pcs_g",
  NNAK = "y_pcs_nak", NU = "y_pcs_u", NGE = "y_pcs_ge", NLN = "y_pcs_ln",
  NW = "y_pcs_wb", tHN = "y_pcs_thn", TSL = "y_pcs_tsl", NGB2 = "y_pcs",
  NB = "y_nb"
)

.cm_psfm <- c(
  TFE = "y_tfe", TFE_WMLE = "y_tfe", TFE_IL = "y_tfe", SSFE = "y_ssfe",
  FD = "y_fd",
  TRE = "y_tre", GTRE = "y_gtre", GTRE_FML = "y_gtre", PL80 = "y_ssfe",
  PL80_MVTN = "y_pl_mvtn", BC92 = "y_bc92", K1990 = "y_bc92",
  K1990modified = "y_bc92", TRE_Z = "y_tre_z", GTRE_Z = "y_gtre_z",
  GTRE_SEQ1 = "y_gtre", GTRE_SEQ2 = "y_gtre", SSRE = "y_ssfe",
  SSCRE = "y_ssfe", CSS = "y_ssfe", LS = "y_ssfe", KSS = "y_ssfe"
)

test_that("every model_name has a cost check in this file", {
  models <- function(f) eval(formals(f)$model_name)
  expect_setequal(names(.cm_sfm), models(sfm))
  expect_setequal(names(.cm_psfm), models(psfm))
  expect_setequal(c("ZISF", "ZISF_Z"), models(zsfm))
  expect_setequal(c("LCM", "LCM_Z", "LCM_CN"), models(lcsfm))
  expect_setequal(c("TTNE", "TTHN", "TTNLS"), models(ttsfm))
  expect_setequal(c("IVLIML", "IVCF", "C2SLS"), models(ivsfm))
  expect_setequal(c("greene", "kts"), models(selsfm))
})

## Slow to maximise, or maximised on a flat ridge where two optimizer paths
## stop at different points: compare the likelihood itself, which must be the
## same function of the mirrored parameters.
.cm_objective <- function(fun, args, d, lbl,
                          frontier = c("(Intercept)", "x1", "x2")) {
  quick <- list(
    keep_objective = TRUE, optHessian = FALSE, maxit.bobyqa = 60,
    maxit.optim = 5
  )
  one <- function(data, ine) {
    suppressWarnings(do.call(
      fun, c(args, quick, list(data = data, inefdec = ine))
    ))
  }
  p <- one(d, TRUE)
  k <- one(.cm_data(d), FALSE)
  x <- as.numeric(p$opt$par)
  expect_length(x, nrow(p$out))
  s <- ifelse(rownames(p$out) %in% frontier, -1, 1)
  expect_true(any(s < 0), info = lbl)
  for (f in c(1, 1.05)) {
    v <- p$objective(f * x)
    expect_true(is.finite(v), info = lbl)
    expect_equal(k$objective(f * x * s), v, tolerance = 1e-10, info = lbl)
  }
}

.cm_sfm_slow <- c("NGB2", "NLN", "NW", "tHN", "NG")
.cm_psfm_slow <- c(
  "FD", "GTRE", "GTRE_FML", "GTRE_Z", "TFE_WMLE", "TFE_IL"
)

test_that("sfm(): a cost fit mirrors the production fit", {
  skip_on_cran()
  d <- as.data.frame(cs_small(N = 300))
  set.seed(1)
  d$y_nb <- 0.5 + 0.5 * d$x1 + 0.5 * d$x2 + rnorm(300, 0, 0.15) -
    rbinom(300, 1, 0.3)
  for (m in setdiff(names(.cm_sfm), .cm_sfm_slow)) {
    a <- list(
      as.formula(paste(.cm_sfm[[m]], "~ x1 + x2", if (grepl("_Z$", m)) "| z")),
      model_name = m
    )
    if (m == "NB") a$estimator <- "cols"
    .cm_check(sfm, a, d, paste("sfm", m))
  }
})

test_that("sfm(): the slow models' likelihoods mirror exactly", {
  skip_on_cran()
  d <- as.data.frame(cs_small(N = 80))
  for (m in .cm_sfm_slow) {
    a <- list(as.formula(paste(.cm_sfm[[m]], "~ x1 + x2")), model_name = m)
    if (m == "NW") a <- c(a, integration = "simulate", Nsim = 50)
    .cm_objective(sfm, a, d, paste("sfm", m))
  }
})

test_that("psfm(): a cost fit mirrors the production fit", {
  skip_on_cran()
  d <- panel_small(t = 6, N = 50)
  timed <- c("BC92", "K1990", "K1990modified", "CSS", "LS", "KSS")
  for (m in setdiff(names(.cm_psfm), .cm_psfm_slow)) {
    a <- list(
      as.formula(paste(
        .cm_psfm[[m]], if (m == "TFE") "~ x1_w + x2_w" else "~ x1 + x2",
        if (grepl("_Z$", m)) "| z_gtre"
      )),
      model_name = m, individual = "name"
    )
    if (m %in% timed) a$time <- "year"
    .cm_check(psfm, a, d, paste("psfm", m), frontier = c(
      "(Intercept)", "(Intercept x)", "x1", "x2", "x1_w", "x2_w",
      ".mean_x1", ".mean_x2"
    ))
  }
})

test_that("psfm(): the slow models' likelihoods mirror exactly", {
  skip_on_cran()
  d <- panel_small(t = 5, N = 30)
  rhs <- c(
    FD = "~ x_fd | z_fd", GTRE_Z = "~ x1 + x2 | z_gtre",
    TFE_WMLE = "~ x1_w + x2_w", TFE_IL = "~ x1_w + x2_w"
  )
  for (m in setdiff(.cm_psfm_slow, "GTRE")) {
    r <- if (m %in% names(rhs)) rhs[[m]] else "~ x1 + x2"
    .cm_objective(psfm, list(as.formula(paste(.cm_psfm[[m]], r)),
      model_name = m, individual = "name"
    ), d, paste("psfm", m), frontier = c(
      "(Intercept)", "(Intercept x)", "x1", "x2", "x1_w", "x2_w", "x_fd"
    ))
  }
  .cm_objective(psfm, list(y_gtre ~ x1 + x2,
    model_name = "GTRE", individual = "name", estimator = "sml",
    halton_num = 20
  ), d, "psfm GTRE sml")
})

test_that("zsfm(), selsfm() and ivsfm(): a cost fit mirrors production", {
  skip_on_cran()
  d <- as.data.frame(cs_small(N = 300))
  .cm_check(zsfm, list(y_zisf ~ x1 + x2, model_name = "ZISF"), d, "ZISF")
  .cm_check(
    zsfm, list(y_zisf_z ~ x1 + x2 | z, model_name = "ZISF_Z"), d, "ZISF_Z"
  )
  set.seed(1)
  n <- 600
  w <- rnorm(n)
  s <- data.frame(x1 = rnorm(n), z1 = rnorm(n))
  s$d <- as.numeric(0.2 + 0.8 * s$z1 + w > 0)
  s$y <- 0.5 + 0.8 * s$x1 + 0.5 * (0.6 * w + 0.8 * rnorm(n)) - abs(rnorm(n))
  a <- list(selection = d ~ z1, frontier = y ~ x1)
  p <- suppressWarnings(do.call(selsfm, c(
    a, list(data = s, integration = "closed")
  )))
  k <- suppressWarnings(do.call(selsfm, c(
    a, list(data = .cm_data(s), integration = "closed", inefdec = FALSE)
  )))
  ## rho is corr(v, w), and v changes sign with y.
  flip <- ifelse(rownames(p$out) %in% c("(Intercept)", "x1", "rho"), -1, 1)
  expect_equal(k$out[, "par"], flip * p$out[, "par"], tolerance = 1e-3)
  i <- .rp3d_iv(n = 500)
  for (m in c("IVLIML", "IVCF", "C2SLS")) {
    g <- function(data, ine) {
      suppressWarnings(ivsfm(y ~ x1 + x2,
        endogenous = ~x2, instruments = ~w1, data = data, model_name = m,
        inefdec = ine
      ))
    }
    p <- g(i, TRUE)
    k <- g(.cm_data(i), FALSE)
    expect_equal(abs(k$out[, "par"]), abs(p$out[, "par"]),
      tolerance = 1e-3, info = m
    )
    expect_equal(k$jlms, p$jlms, tolerance = 1e-3, info = m)
  }
})

test_that("lcsfm(): a cost fit mirrors production up to the class labels", {
  skip_on_cran()
  set.seed(42)
  n <- 400
  x1 <- rnorm(n)
  x2 <- rnorm(n)
  z <- rnorm(n)
  k <- rbinom(n, 1, plogis(z - 0.4)) + 1L
  b <- rbind(c(1, 0.5, 0.5), c(3, 1, 0.2))
  y <- b[k, 1] + b[k, 2] * x1 + b[k, 3] * x2 + rnorm(n, 0, 0.2) -
    abs(rnorm(n, 0, c(0.5, 1)[k]))
  d <- data.frame(y, x1, x2, z)
  for (m in c("LCM", "LCM_Z", "LCM_CN")) {
    f <- if (m == "LCM_Z") y ~ x1 + x2 | z else y ~ x1 + x2
    p <- suppressWarnings(lcsfm(f, model_name = m, data = d))
    k <- suppressWarnings(lcsfm(f,
      model_name = m, data = .cm_data(d), inefdec = FALSE
    ))
    expect_equal(as.numeric(logLik(k)), as.numeric(logLik(p)),
      tolerance = 1e-6, info = m
    )
    if (m != "LCM_CN") {
      sl <- function(f) sort(abs(f$out[grep("^x|^sig", rownames(f$out)), 1]))
      expect_equal(unname(sl(k)), unname(sl(p)), tolerance = 1e-3, info = m)
    }
  }
})

test_that("ttsfm() has no orientation: inefdec changes nothing", {
  skip_on_cran()
  d <- as.data.frame(cs_small(N = 80))
  for (m in c("TTNE", "TTHN", "TTNLS")) {
    a <- list(y_ttne ~ x1 + x2,
      model_name = m, data = d, optHessian = FALSE, maxit.bobyqa = 60,
      maxit.optim = 5
    )
    p <- suppressWarnings(do.call(ttsfm, a))
    k <- suppressWarnings(do.call(ttsfm, c(a, list(inefdec = FALSE))))
    expect_equal(k$out, p$out, info = m)
  }
})

test_that("level-scale scores are refused where fitted() has no level", {
  skip_on_cran()
  d <- panel_small(t = 6, N = 30)
  d$y <- 30 - d$y_ssfe
  for (ine in c(TRUE, FALSE)) {
    f <- suppressWarnings(psfm(y ~ x1 + x2, "SSFE",
      data = d, individual = "name", inefdec = ine
    ))
    expect_error(efficiency(f, logDepVar = FALSE), "no frontier intercept")
    expect_true(all(efficiency(f) <= 1))
  }
  f <- suppressWarnings(psfm(y ~ x1 + x2, "SSRE",
    data = d, individual = "name", inefdec = FALSE
  ))
  te <- efficiency(f, logDepVar = FALSE, type = "jlms")
  expect_true(all(te > 0 & te <= 1))
})

test_that("copsfm(): a cost copula is the rotated production copula", {
  skip_on_cran()
  ## Negating y negates v, so corr(u, v) changes sign and each Archimedean
  ## family becomes its 90-degree partner.
  set.seed(4)
  n <- 150
  d <- data.frame(x1 = rnorm(n), x2 = rnorm(n))
  d$y <- 0.5 + 0.8 * d$x1 - 0.4 * d$x2 + rnorm(n, 0, 0.4) - abs(rnorm(n))
  fit <- function(data, copula, ine) {
    suppressWarnings(copsfm(y ~ x1 + x2,
      data = data, copula = copula, inefdec = ine, n_nodes = 32,
      keep_objective = TRUE, optHessian = FALSE, maxit.bobyqa = 60,
      maxit.optim = 5
    ))
  }
  pair <- c(
    independent = "independent", gaussian = "gaussian", fgm = "fgm",
    frank = "frank", clayton = "clayton90", clayton90 = "clayton",
    clayton180 = "clayton270", clayton270 = "clayton180",
    gumbel = "gumbel90", gumbel90 = "gumbel",
    gumbel180 = "gumbel270", gumbel270 = "gumbel180",
    joe = "joe90", joe90 = "joe", joe180 = "joe270", joe270 = "joe180"
  )
  expect_setequal(names(pair), eval(formals(copsfm)$copula))
  for (m in names(pair)) {
    p <- fit(d, m, TRUE)
    k <- fit(.cm_data(d), pair[[m]], FALSE)
    x <- as.numeric(p$opt$par)
    nm <- rownames(p$out)
    s <- ifelse(nm %in% c("(Intercept)", "x1", "x2"), -1, 1)
    if (m %in% c("gaussian", "fgm", "frank")) s[nm %in% c("rho", "theta")] <- -1
    expect_equal(k$objective(x * s), p$objective(x),
      tolerance = 1e-8,
      info = m
    )
  }
})

test_that("esfm(): a cost fit mirrors the production fit", {
  d <- as.data.frame(cs_small(N = 200))
  p <- suppressWarnings(esfm(y_pcs ~ x1 + x2, data = d))
  k <- suppressWarnings(esfm(y_pcs ~ x1 + x2,
    data = .cm_data(d), inefdec = FALSE
  ))
  s <- ifelse(rownames(p$out) %in% c("(Intercept)", "x1", "x2"), -1, 1)
  expect_equal(k$out[, "par"], s * p$out[, "par"], tolerance = 1e-3)
  expect_equal(symmetry_test(k)$statistic, symmetry_test(p)$statistic,
    tolerance = 1e-5
  )
})
