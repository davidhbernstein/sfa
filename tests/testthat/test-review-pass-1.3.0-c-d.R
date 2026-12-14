## Third 1.3.0 review pass, group D: esfm(), ivsfm(), ttsfm(vhet), the KTS
## selection model and plot.npsfareg().

## ---- esfm(dist = "exponential"), gamma < 0 -------------------------------

test_that("the exponential esfm density tends to the normal as gamma -> 0-", {
  w <- c(-1.5, -0.3, 0, 0.3, 1)
  for (g in c(-1e-6, -1e-8, -1e-12, -1e-300)) {
    ld <- .esfm_logdens(w, g, 0.4, "exponential")
    ## The density differs from N(0, sv^2) by O(gamma); it used to differ by
    ## O(1) here, from cancellation between two log Phi values near -sv/g.
    expect_lt(max(abs(ld - stats::dnorm(w, 0, 0.4, log = TRUE))), 1e-4,
      label = paste("gamma =", g))
  }
})

test_that("the exponential esfm density at gamma < 0 matches direct integration", {
  a0 <- .HMS$exponential$a0
  ref <- function(w, g, sv) {
    g <- abs(g); B <- a0 * g
    vapply(w, function(wi) log(stats::integrate(function(u) {
      stats::dnorm(wi + u, 0, sv) * exp((u - B) / g) / (g * (1 - exp(-a0)))
    }, 0, B, rel.tol = 1e-12)$value), numeric(1))
  }
  for (g in c(-2, -0.5, -0.01)) for (sv in c(0.1, 0.4, 2)) {
    w <- c(-3, -1, -0.3, 0, 0.3, 1, 3) * sv
    expect_equal(.esfm_logdens(w, g, sv, "exponential"), ref(w, g, sv),
      tolerance = 1e-8, label = paste(g, sv))
  }
  ## Still a density near the boundary.
  expect_equal(stats::integrate(function(w) {
    exp(.esfm_logdens(w, -1e-7, 0.4, "exponential"))
  }, -5, 5)$value, 1, tolerance = 1e-6)
})

test_that("the exponential esfm efficiency at gamma < 0 is stable and correct", {
  a0 <- .HMS$exponential$a0
  X <- matrix(1, 5, 1, dimnames = list(NULL, "(Intercept)"))
  te_at <- function(g, sv, w) {
    fit <- list(gamma = g, sigma_v = sv, dist = "exponential", inefdec = TRUE,
      out = cbind(par = c(gamma = g, sigv = sv, "(Intercept)" = 0)))
    .esfm_te(fit, w, X)
  }
  ref <- function(w, g, sv) {
    g <- abs(g); B <- a0 * g
    vapply(w, function(wi) {
      k <- function(u) stats::dnorm(wi + u, 0, sv) * exp((u - B) / g)
      stats::integrate(function(u) exp(-u) * k(u), 0, B, rel.tol = 1e-12)$value /
        stats::integrate(k, 0, B, rel.tol = 1e-12)$value
    }, numeric(1))
  }
  for (g in c(-1.5, -0.05, -1e-3)) {
    w <- c(-3, -1, 0, 1, 3) * 0.4
    expect_equal(te_at(g, 0.4, w), ref(w, g, 0.4), tolerance = 1e-8, label = g)
  }
  ## As gamma -> 0- there is no inefficiency left.
  expect_equal(te_at(-1e-9, 0.4, c(-1, -0.5, 0, 0.5, 1)), rep(1, 5), tolerance = 1e-8)
})

test_that("a wrongly skewed exponential sample no longer gets a spurious fit", {
  skip_on_cran()
  a0 <- .HMS$exponential$a0
  set.seed(7); n <- 500; x <- rnorm(n); B <- a0 * 0.6
  uu <- B - rexp(n * 3, 1 / 0.6); uu <- uu[uu >= 0][1:n]
  d <- data.frame(y = 1 + 0.5 * x + rnorm(n, 0, 0.3) - uu, x)
  f <- esfm(y ~ x, d, dist = "exponential")
  ## It used to stop at gamma ~ -1e-8 with a log-likelihood ~90 above the
  ## restricted one (LR p ~ 1e-41). The likelihood is continuous at gamma = 0,
  ## so a fit that close to 0 cannot be far above the normal one.
  expect_lt(f$lr_symmetry, 20)
  expect_gt(abs(f$gamma), 0.1)
  expect_equal(f$logLik, sum(.esfm_logdens(
    d$y - f$coefficients[["(Intercept)"]] - f$coefficients[["x"]] * d$x,
    f$gamma, f$sigma_v, "exponential")), tolerance = 1e-10)
  expect_true(all(f$Efficiency > 0 & f$Efficiency <= 1))
})

## ---- ivsfm() --------------------------------------------------------------

.rp3d_iv <- function(n = 400, rho = 0.7, seed = 3) {
  set.seed(seed)
  w1 <- rnorm(n); x1 <- rnorm(n); xi <- rnorm(n)
  v <- 0.3 * (rho * xi + sqrt(1 - rho^2) * rnorm(n))
  x2 <- 0.8 * w1 + xi
  u <- abs(rnorm(n, 0, 0.6))
  data.frame(y = 1 + 0.5 * x1 + 0.5 * x2 + v - u, yc = 1 + 0.5 * x1 + 0.5 * x2 + v + u,
    x1, x2, w1)
}

test_that("ivsfm() reports rho with the right sign for a cost frontier", {
  d <- .rp3d_iv()
  fp <- ivsfm(y ~ x1 + x2, ~x2, ~w1, data = d, model_name = "IVCF")
  fc <- ivsfm(yc ~ x1 + x2, ~x2, ~w1, data = d, model_name = "IVCF", inefdec = FALSE)
  ## corr(v, xi) = +0.7 in both; the cost fit used to report about -0.7.
  expect_gt(fp$rho, 0.4)
  expect_gt(fc$rho, 0.4)
  ## The mirror: -y on the production data is a cost frontier with noise -v,
  ## so rho flips and nothing else changes.
  dm <- d; dm$y <- -d$y
  fm <- ivsfm(y ~ x1 + x2, ~x2, ~w1, data = dm, model_name = "IVCF", inefdec = FALSE)
  expect_equal(fm$rho, -fp$rho, tolerance = 1e-4)
  expect_equal(fm$opt$value, fp$opt$value, tolerance = 1e-8)
  expect_equal(fm$jlms, fp$jlms, tolerance = 1e-4)
})

test_that("ivsfm() stores the rows it used, so fitted() and residuals() align", {
  d <- .rp3d_iv()
  d$w1[c(5, 9)] <- NA
  for (mn in c("IVCF", "C2SLS")) {
    f <- ivsfm(y ~ x1 + x2, ~x2, ~w1, data = d, model_name = mn)
    expect_identical(f$used_rows, setdiff(seq_len(nrow(d)), c(5L, 9L)))
    b <- f$coefficients[c("(Intercept)", "x1", "x2")]
    keep <- f$used_rows
    expect_equal(fitted(f), as.numeric(cbind(1, d$x1, d$x2)[keep, ] %*% b), info = mn)
    expect_length(residuals(f), f$nobs)
    expect_length(predict(f), f$nobs)
  }
})

test_that("ivsfm() accepts a transformed endogenous regressor", {
  d <- .rp3d_iv()
  d$ex2 <- exp(d$x2)
  f0 <- ivsfm(y ~ x1 + x2, ~x2, ~w1, data = d, model_name = "IVCF")
  f1 <- ivsfm(y ~ x1 + log(ex2), ~log(ex2), ~w1, data = d, model_name = "IVCF")
  expect_equal(unname(f1$coefficients), unname(f0$coefficients), tolerance = 1e-4)
  expect_true("rho_log(ex2)" %in% names(f1$coefficients))
  expect_identical(rownames(f1$vcov_rho), "rho_log(ex2)")
  ## Declared untransformed, it does not match the frontier term.
  expect_error(ivsfm(y ~ x1 + log(ex2), ~ex2, ~w1, data = d, model_name = "IVCF"),
    "appear in neither the frontier")
})

test_that("ivsfm() refuses a frontier term that hides an endogenous variable", {
  d <- .rp3d_iv()
  ## I(x2^2) used to be kept as an exogenous regressor and instrument.
  expect_error(ivsfm(y ~ x1 + x2 + I(x2^2), ~x2, ~w1, data = d, model_name = "IVCF"),
    "I\\(x2\\^2\\)")
  expect_error(ivsfm(y ~ x1 * x2, ~x2, ~w1, data = d, model_name = "IVCF"),
    "x1:x2")
  ## Listed as endogenous, with enough instruments, it fits.
  f <- ivsfm(y ~ x1 + x2 + I(x2^2), ~x2 + I(x2^2), ~w1 + I(w1^2), data = d,
    model_name = "IVCF")
  expect_true(all(c("rho_x2", "rho_I(x2^2)") %in% names(f$coefficients)))
})

## ---- ttsfm(vhet) ----------------------------------------------------------

test_that("ttsfm(vhet) is on the log-SD scale whatever z_link is", {
  skip_on_cran()
  set.seed(1); n <- 300
  x <- rnorm(n); zv <- rnorm(n)
  d <- data.frame(y = 1 + 0.5 * x + rnorm(n, 0, 0.3 * exp(0.3 * zv)) -
    rexp(n, 1 / 0.8) + rexp(n, 1 / 0.5), x, zv)
  fs <- suppressWarnings(ttsfm(y ~ x, "TTNE", data = d, z_link = "sd", vhet = ~zv))
  fv <- suppressWarnings(ttsfm(y ~ x, "TTNE", data = d, z_link = "var", vhet = ~zv))
  zv_rows <- c("Zv.(Intercept)", "Zv.zv")
  ## Under the old code the "var" coefficients were twice the "sd" ones.
  expect_equal(fv$coefficients[zv_rows], fs$coefficients[zv_rows], tolerance = 1e-3)
  expect_equal(fv$sigma_v, exp(as.numeric(cbind(1, d$zv) %*% fv$coefficients[zv_rows])),
    tolerance = 1e-8)
  expect_equal(as.numeric(logLik(fv)), as.numeric(logLik(fs)), tolerance = 1e-6)
})

test_that("ttsfm(vhet) stores the rows it used", {
  skip_on_cran()
  set.seed(1); n <- 300
  x <- rnorm(n); zv <- rnorm(n)
  d <- data.frame(y = 1 + 0.5 * x + rnorm(n, 0, 0.3) - rexp(n, 1 / 0.8) +
    rexp(n, 1 / 0.5), x, zv)
  d$zv[c(3, 7)] <- NA
  d$x[11] <- NA
  f <- suppressWarnings(ttsfm(y ~ x, "TTNE", data = d, vhet = ~zv))
  expect_identical(f$used_rows, setdiff(seq_len(n), c(3L, 7L, 11L)))
  expect_length(fitted(f), f$nobs)
  expect_length(residuals(f), f$nobs)
})

## ---- selsfm(model_name = "kts") -------------------------------------------

test_that("a KTS fit keeps its data and the rows it used", {
  skip_on_cran()
  set.seed(2); n <- 300
  z <- rnorm(n); x <- rnorm(n); I <- as.numeric(0.3 + z + rnorm(n) > 0)
  y <- ifelse(I == 1, 1 + 0.5 * x, 0.5 + 0.8 * x) + rnorm(n, 0, 0.2) -
    abs(rnorm(n, 0, 0.4))
  d <- data.frame(y, x, z, I)
  d$z[4] <- NA
  f <- selsfm(I ~ z, y ~ x, data = d, model_name = "kts", n_nodes = 16)
  expect_identical(f$data, d)
  expect_identical(f$used_rows, setdiff(seq_len(n), 4L))
  expect_equal(f$nobs, n - 1L)
  ## Two frontiers, so the single-frontier methods refuse it by name.
  expect_error(fitted(f), "two frontiers")
  expect_error(residuals(f), "two frontiers")
  expect_error(efficiency(f, logDepVar = FALSE), "two frontiers")
  expect_length(efficiency(f), n - 1L)
})

## ---- plot.npsfareg() ------------------------------------------------------

test_that("plot.npsfareg() plots the transformed response on the rows kept", {
  set.seed(12); n <- 120
  x <- runif(n, 1, 4)
  d <- data.frame(q = exp(1 + 0.5 * log(x) + rnorm(n, 0, 0.1) - abs(rnorm(n, 0, 0.3))),
    x = x)
  d$x[3] <- NA
  f <- npsfm(log(q) ~ x, data = d, method = "FLW", bw = 0.5)
  expect_equal(f$frontier + f$residuals, log(d$q[-3]))
  grDevices::pdf(NULL)
  on.exit(grDevices::dev.off(), add = TRUE)
  ## It used to read the raw q column of the full data and fail on the length.
  expect_no_error(plot(f))
})
