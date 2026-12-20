## psfm("TFE_IL"): true fixed effects by the integrated likelihood (Bellio and Grassetti 2024, #188).

.il_data <- function(seed = 3, N = 60, t = 5) {
  as.data.frame(data_gen_p(t = t, N = N, rand = seed, sig_u = 1, sig_v = 0.3, sig_r = 0.4,
    sig_h = 0.3, cons = 0.5, beta1 = 0.5, beta2 = 0.5))
}
.il_col <- function(f, v) as.vector(unclass(f$data[[v]]))

test_that("tfe_udist is refused outside TFE_IL, and start_val is checked", {
  d <- .il_data(N = 10)
  expect_error(psfm(y_tre ~ x1 + x2, "TRE", data = d, individual = "name", tfe_udist = "exponential"),
    "\"TFE_IL\" only")
  expect_error(psfm(y_tfe ~ x1 + x2, "TFE_IL", data = d, individual = "name", start_val = c(1, 1, 0.5)),
    "4 parameters")
  expect_error(psfm(y_tfe ~ x1 + x2 | x1, "TFE_IL", data = d, individual = "name"))
})

test_that("the half-normal integrated likelihood is Chen, Schmidt and Wang's within MLE", {
  skip_on_cran()
  d <- .il_data()
  f <- psfm(y_tfe ~ x1 + x2, "TFE_IL", data = d, individual = "name")
  w <- suppressWarnings(psfm(y_tfe ~ x1 + x2, "TFE_WMLE", data = d, individual = "name"))
  expect_identical(names(coef(f)), c("lambda", "sig", "x1", "x2"))
  expect_equal(unname(coef(f)), unname(coef(w)), tolerance = 1e-5)
  expect_equal(unname(f$std.errors), unname(w$std.errors), tolerance = 1e-3)
})

test_that("the likelihood and the efficiency scores are the model's own", {
  skip_on_cran()
  d <- .il_data(seed = 7)
  for (ud in c("hnormal", "exponential")) {
    f <- psfm(y_tfe ~ x1 + x2, "TFE_IL", data = d, individual = "name", tfe_udist = ud,
      keep_objective = TRUE)
    p <- f$out[, "par"]
    e <- .il_col(f, "y_tfe") - p[["x1"]] * .il_col(f, "x1") - p[["x2"]] * .il_col(f, "x2")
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
      want <- vapply(which(r), function(k) integrate(function(a) {
        q <- dens$post(e[k] - a)
        w(a) * exp(-q$mu + q$s^2 / 2 + pnorm(q$mu / q$s - q$s, log.p = TRUE) - pnorm(q$mu / q$s, log.p = TRUE))
      }, -B, B, rel.tol = 1e-12, subdivisions = 2000L)$value / den, 1)
      expect_equal(f$exp_u_hat[r], want, tolerance = 1e-7)
    }
    expect_true(all(is.finite(f$std.errors)))
  }
})

test_that("a cost fit of -y mirrors the production fit of y", {
  skip_on_cran()
  d <- .il_data()
  d$neg <- -d$y_tfe
  f <- psfm(y_tfe ~ x1 + x2, "TFE_IL", data = d, individual = "name", tfe_udist = "exponential")
  g <- psfm(neg ~ x1 + x2, "TFE_IL", data = d, individual = "name", tfe_udist = "exponential",
    inefdec = FALSE)
  expect_equal(unname(coef(g)), unname(coef(f) * c(1, 1, -1, -1)), tolerance = 1e-5)
  expect_equal(g$exp_u_hat, f$exp_u_hat, tolerance = 1e-5)
})
