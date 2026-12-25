## Shapes below 1 give a u-density that is infinite at 0; the mapped
## Gauss-Legendre rule missed up to 15% of its mass there (#265).
ref_cdf <- function(qfun, sv, q) {
  f <- function(p) stats::pnorm((q + qfun(p)) / sv)
  br <- c(0, 1e-12, 1e-9, 1e-6, 1e-4, 0.01, 0.1, 0.5, 0.9, 0.99, 0.9999, 1)
  sum(vapply(seq_len(length(br) - 1L), function(i) {
    stats::integrate(f, br[i], br[i + 1L],
      rel.tol = 1e-10, abs.tol = 0,
      subdivisions = 2000L
    )$value
  }, numeric(1)))
}

test_that("pcomposed_model() is right for NNAK, NG and NW shapes below 1", {
  qs <- c(-1.5, -0.6, -0.2, 0, 0.3)
  cases <- list(
    list(
      m = "NNAK", p = c(sigv = 0.3, sigu = 0.5, mu = 0.1),
      qf = function(p) sqrt(stats::qgamma(p, shape = 0.1, scale = 2.5))
    ),
    list(
      m = "NNAK", p = c(sigv = 0.02, sigu = 0.5, mu = 0.1),
      qf = function(p) sqrt(stats::qgamma(p, shape = 0.1, scale = 2.5))
    ),
    list(
      m = "NG", p = c(sigv = 0.3, sigu = 0.5, mu = 0.2),
      qf = function(p) stats::qgamma(p, shape = 0.2, scale = 0.5)
    ),
    list(
      m = "NW", p = c(sigv = 0.3, sigu = 0.5, k = 0.4),
      qf = function(p) stats::qweibull(p, shape = 0.4, scale = 0.5)
    )
  )
  for (cc in cases) {
    ref <- vapply(qs, function(q) ref_cdf(cc$qf, cc$p[["sigv"]], q), 1)
    expect_equal(pcomposed_model(qs, cc$m, cc$p), ref, tolerance = 1e-7)
  }
})

test_that("shapes of 1 and above take the unchanged rule", {
  qs <- seq(-2, 1, by = 0.5)
  p <- c(sigv = 0.3, sigu = 0.5, mu = 0.8)
  qf <- function(pp) sqrt(stats::qgamma(pp, 0.8, scale = 0.5^2 / 0.8))
  ref <- vapply(qs, function(q) ref_cdf(qf, 0.3, q), 1)
  expect_equal(pcomposed_model(qs, "NNAK", p), ref, tolerance = 1e-6)
})
