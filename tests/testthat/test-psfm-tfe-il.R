## psfm("TFE_IL"): true fixed effects by the integrated likelihood (Bellio and
## Grassetti 2024, issue 188).

.il_data <- function(seed = 3, N = 60, t = 5) {
  as.data.frame(data_gen_p(
    t = t, N = N, rand = seed, sig_u = 1, sig_v = 0.3, sig_r = 0.4,
    sig_h = 0.3, cons = 0.5, beta1 = 0.5, beta2 = 0.5
  ))
}
.il_col <- function(f, v) as.vector(unclass(f$data[[v]]))
.il_fit <- function(fml, d, ...) {
  psfm(fml, "TFE_IL", data = d, individual = "name", ...)
}

test_that("tfe_udist is refused outside TFE_IL, and start_val is checked", {
  d <- .il_data(N = 10)
  expect_error(
    psfm(y_tre ~ x1 + x2, "TRE",
      data = d, individual = "name", tfe_udist = "exponential"
    ),
    "\"TFE_IL\" only"
  )
  expect_error(
    .il_fit(y_tfe ~ x1 + x2, d, start_val = c(1, 1, 0.5)), "4 parameters"
  )
  expect_error(.il_fit(y_tfe ~ x1 + x2 | x1, d))
})

test_that("the half-normal integrated likelihood is the within MLE", {
  skip_on_cran()
  d <- .il_data()
  f <- .il_fit(y_tfe ~ x1 + x2, d)
  w <- suppressWarnings(psfm(y_tfe ~ x1 + x2, "TFE_WMLE",
    data = d, individual = "name"
  ))
  expect_identical(names(coef(f)), c("lambda", "sig", "x1", "x2"))
  expect_equal(unname(coef(f)), unname(coef(w)), tolerance = 1e-5)
  expect_equal(unname(f$std.errors), unname(w$std.errors), tolerance = 1e-3)
})

test_that("the likelihood and the efficiency scores are the model's own", {
  skip_on_cran()
  d <- .il_data(seed = 7)
  for (ud in c("hnormal", "exponential")) {
    f <- .il_fit(y_tfe ~ x1 + x2, d, tfe_udist = ud, keep_objective = TRUE)
    p <- f$out[, "par"]
    e <- .il_col(f, "y_tfe") - p[["x1"]] * .il_col(f, "x1") -
      p[["x2"]] * .il_col(f, "x2")
    id <- as.character(.il_col(f, "name"))
    dens <- sfa:::.tfe_il_dens(ud, p[1:2])
    ll <- f$objective(f$opt$par, per_obs = TRUE)
    for (i in unique(id)[1:3]) {
      r <- id == i
      logf <- function(a) vapply(a, function(aa) sum(dens$lf(e[r] - aa)), 1)
      B <- max(abs(e[r])) + 20
      m <- optimize(logf, c(-B, B), maximum = TRUE)$objective
      w <- function(a) exp(logf(a) - m)
      den <- integrate(w, -B, B, rel.tol = 1e-12, subdivisions = 2000L)$value
      expect_equal(ll[match(i, unique(id))], log(den) + m, tolerance = 1e-7)
      te_k <- function(k) {
        integrate(function(a) {
          q <- dens$post(e[k] - a)
          w(a) * exp(-q$mu + q$s^2 / 2 +
            pnorm(q$mu / q$s - q$s, log.p = TRUE) -
            pnorm(q$mu / q$s, log.p = TRUE))
        }, -B, B, rel.tol = 1e-12, subdivisions = 2000L)$value / den
      }
      want <- vapply(which(r), te_k, 1)
      expect_equal(f$exp_u_hat[r], want, tolerance = 1e-7)
    }
    expect_true(all(is.finite(f$std.errors)))
  }
})

test_that("efficiency(logDepVar = FALSE) is refused, as for TFE_WMLE", {
  skip_on_cran()
  d <- .il_data(N = 30)
  for (ud in c("hnormal", "exponential")) {
    f <- .il_fit(y_tfe ~ x1 + x2, d, tfe_udist = ud)
    expect_error(efficiency(f, logDepVar = FALSE), "TFE_IL")
    expect_true(all(efficiency(f) > 0 & efficiency(f) < 1))
  }
})

test_that("a cost fit of -y mirrors the production fit of y", {
  skip_on_cran()
  d <- .il_data()
  d$neg <- -d$y_tfe
  f <- .il_fit(y_tfe ~ x1 + x2, d, tfe_udist = "exponential")
  g <- .il_fit(neg ~ x1 + x2, d, tfe_udist = "exponential", inefdec = FALSE)
  expect_equal(unname(coef(g)), unname(coef(f) * c(1, 1, -1, -1)),
    tolerance = 1e-5
  )
  expect_equal(g$exp_u_hat, f$exp_u_hat, tolerance = 1e-5)
})

test_that("the firm integral stays accurate when sigma_v is small", {
  skip_on_cran()
  ## Gauss-Hermite at the mode was off by up to 7e-4 per firm at lambda near
  ## 11 (issue 188).
  set.seed(3)
  gl <- sfa:::.gauss_legendre_01(10L)
  for (lam in c(10, 50)) {
    dens <- sfa:::.tfe_il_dens("hnormal", c(lam, 0.85))
    su <- lam * 0.85 / sqrt(1 + lam^2)
    gid <- rep(1:5, each = 3)
    e <- rnorm(15, sd = su / lam) - abs(rnorm(15, sd = su))
    ll <- sfa:::.tfe_il_loglik(e, gid, 5L, dens, gl)
    for (i in 1:5) {
      logf <- function(a) {
        vapply(a, function(aa) sum(dens$lf(e[gid == i] - aa)), 1)
      }
      m <- optimize(logf, c(-5, 5), maximum = TRUE)
      br <- sort(unique(c(
        m$maximum - 10, m$maximum, e[gid == i], m$maximum + 10
      )))
      piece <- function(l, r) {
        integrate(function(a) exp(logf(a) - m$objective), l, r,
          rel.tol = 1e-12, subdivisions = 2000L
        )$value
      }
      den <- sum(mapply(piece, head(br, -1), br[-1]))
      expect_equal(ll[i], log(den) + m$objective, tolerance = 1e-6)
    }
  }
})

test_that("the exponential density reaches the normal as sigma_u goes to 0", {
  ## e / su and sv^2 / (2 su^2) used to cancel into a log-likelihood of +1e19
  ## at the lower bound (issue 188).
  e <- seq(-2, 2, by = 0.01)
  for (su in c(1e-3, 1e-8, 1e-15)) {
    expect_equal(sfa:::.tfe_il_dens("exponential", c(su, 0.3))$lf(e),
      dnorm(e, sd = 0.3, log = TRUE),
      tolerance = 1e-2 * su / 1e-3 + 1e-9
    )
  }
  d <- sfa:::.tfe_il_dens("exponential", c(0.4, 0.3))
  old <- -log(0.4) + e / 0.4 + 0.3^2 / (2 * 0.4^2) +
    pnorm(-e / 0.3 - 0.3 / 0.4, log.p = TRUE)
  expect_equal(d$lf(e), old, tolerance = 1e-12)
})
