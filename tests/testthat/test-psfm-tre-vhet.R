## psfm("TRE"/"TRE_Z", vhet =): sigma_v per observation in the exact likelihood
## (#184).

.tv_data <- function(seed = 5, N = 80, Tt = 5) {
  set.seed(seed)
  id <- rep(seq_len(N), each = Tt)
  x1 <- rnorm(N * Tt)
  zv <- rnorm(N * Tt)
  z <- rnorm(N * Tt)
  y <- 1 + 0.8 * x1 + rnorm(N,
    sd = 0.4
  )[id] + rnorm(N * Tt) * sqrt(exp(log(0.09) + 0.6 * zv)) -
    abs(rnorm(N * Tt)) * sqrt(exp(log(0.25) + 0.5 * z))
  data.frame(
    name = id, year = rep(seq_len(Tt), N), y = y, x1 = x1, zv = zv,
    z = z
  )
}

## The fit's data as plain vectors (psfm() keeps a pdata.frame).
.tv_col <- function(f, v) as.vector(unclass(f$data[[v]]))

## E[exp(-u_it) | e_i] by direct integration over the firm effect.
.tv_direct <- function(e, su, sv, sr) {
  s <- sqrt(su^2 + sv^2)
  lam <- su / sv
  logf <- function(a) {
    vapply(a, function(aa) {
      sum(log(2 / s) + dnorm((e - aa) / s, log = TRUE) +
        pnorm(-lam * (e - aa) / s, log.p = TRUE))
    }, 1) + dnorm(a, 0, sr, log = TRUE)
  }
  B <- max(abs(e)) + 10 * (sr + max(s))
  m <- optimize(logf, c(-B, B), maximum = TRUE)$objective
  w <- function(a) exp(logf(a) - m)
  den <- integrate(w, -B, B, rel.tol = 1e-12, subdivisions = 1000L)$value
  vapply(seq_along(e), function(t) {
    bc <- function(a) {
      ms <- -(e[t] - a) * su[t]^2 / s[t]^2
      ss <- su[t] * sv[t] / s[t]
      exp(-ms + ss^2 / 2 + pnorm(ms / ss - ss, log.p = TRUE) - pnorm(ms / ss,
        log.p = TRUE
      ))
    }
    integrate(function(a) w(a) * bc(a), -B, B,
      rel.tol = 1e-12,
      subdivisions = 1000L
    )$value / den
  }, 1)
}

test_that("vhet is refused outside FD, TRE and TRE_Z, and under simulation", {
  d <- .tv_data(N = 20)
  expect_error(
    psfm(y ~ x1, "GTRE", data = d, individual = "name", vhet = ~zv),
    "\"FD\", \"TRE\" and \"TRE_Z\" only"
  )
  expect_error(psfm(y ~ x1, "TRE",
    data = d, individual = "name", vhet = ~zv,
    integration = "simulate"
  ), "integration = \"quadrature\"")
  expect_error(psfm(y ~ x1, "TRE",
    data = d, individual = "name", vhet = ~zv,
    start_val = c(0.5, -2, 0, 0.4, 1)
  ), "needs 6 values")
})

test_that("TRE with vhet: layout, sigma_v, and the posterior it reports", {
  skip_on_cran()
  d <- .tv_data()
  f <- psfm(y ~ x1, "TRE", data = d, individual = "name", vhet = ~zv)
  f0 <- psfm(y ~ x1, "TRE", data = d, individual = "name")
  p <- f$out[, "par"]
  expect_identical(names(p), c(
    "sigu", "Zv.(Intercept)", "Zv.zv", "sigr",
    "(Intercept)", "x1"
  ))
  expect_equal(f$sigma_v,
    sqrt(exp(p[["Zv.(Intercept)"]] + p[["Zv.zv"]] * .tv_col(f, "zv"))),
    tolerance = 1e-12
  )
  expect_gt(as.numeric(logLik(f)), as.numeric(logLik(f0)))
  expect_true(all(is.finite(f$out[, "st_err"])))
  e <- .tv_col(f, "y") - p[["(Intercept)"]] - p[["x1"]] * .tv_col(f, "x1")
  id <- as.character(.tv_col(f, "name"))
  r <- id %in% unique(id)[1:4]
  want <- unlist(lapply(
    split(which(r), factor(id[r], levels = unique(id[r]))),
    function(k) {
      .tv_direct(
        e[k], rep(p[["sigu"]], length(k)), f$sigma_v[k],
        abs(p[["sigr"]])
      )
    }
  ))
  expect_equal(f$U[r], unname(want), tolerance = 1e-10)
})

test_that("TRE_Z with vhet: the Zv block takes the sigv slot", {
  skip_on_cran()
  d <- .tv_data()
  f <- psfm(y ~ x1 | z, "TRE_Z", data = d, individual = "name", vhet = ~zv)
  p <- f$out[, "par"]
  expect_identical(names(p)[1:3], c("Zv.(Intercept)", "Zv.zv", "sigr"))
  expect_identical(names(p)[6:7], c("(Intercept u)", "z"))
  e <- .tv_col(f, "y") - p[["(Intercept x)"]] - p[["x1"]] * .tv_col(f, "x1")
  su <- sqrt(exp(p[["(Intercept u)"]] + p[["z"]] * .tv_col(f, "z")))
  id <- as.character(.tv_col(f, "name"))
  r <- id %in% unique(id)[1:4]
  want <- unlist(lapply(
    split(which(r), factor(id[r], levels = unique(id[r]))),
    function(k) {
      .tv_direct(e[k], su[k], f$sigma_v[k], abs(p[["sigr"]]))
    }
  ))
  expect_equal(f$U[r], unname(want), tolerance = 1e-10)
  expect_true(all(is.finite(marginal_effects(f, average = TRUE))))
})

test_that("the TRE posterior gives the same numbers for a scalar sigma_v", {
  set.seed(3)
  e <- rnorm(20)
  id <- rep(1:4, each = 5)
  a <- sfa:::.tre_posterior_te(e, id, 0.5, 0.3, 0.4)
  b <- sfa:::.tre_posterior_te(e, id, 0.5, rep(0.3, 20), 0.4)
  expect_identical(a, b)
})

test_that(paste0(
  "psfm_bootstrap() refuses TRE and TRE_Z fits with vhet; ",
  "the sandwich works"
), {
  skip_on_cran()
  d <- .tv_data(N = 30)
  f <- psfm(y ~ x1, "TRE",
    data = d, individual = "name", vhet = ~zv,
    keep_objective = TRUE
  )
  expect_error(
    psfm_bootstrap(f, numCores = 1, BOOT = 2, individual = "name"),
    "with `vhet`"
  )
  v <- vcov(f, type = "sandwich")
  expect_true(all(is.finite(diag(v))))
  g <- psfm(y ~ x1 | z, "TRE_Z", data = d, individual = "name", vhet = ~zv)
  expect_error(
    psfm_bootstrap(g, numCores = 1, BOOT = 2, individual = "name"),
    "with `vhet`"
  )
})
