## TFE_WMLE's rank-one normal CDF stays accurate when lambda is large next to
## sqrt(T).

test_that(paste0(
  "the panel rank-one CDF matches integrate() where the ",
  "64-node rule did not"
), {
  skip_on_cran()
  set.seed(2)
  gl <- sfa:::.gauss_legendre_01(10L)
  exact <- function(up, sc) {
    f <- function(z) {
      exp(vapply(z, function(zz) {
        sum(pnorm(up - sc * zz,
          log.p = TRUE
        ))
      }, 1) + dnorm(z, log = TRUE))
    }
    br <- sort(unique(c(-40, up / sc, 40)))
    log(sum(mapply(
      function(l, r) {
        integrate(f, l, r,
          rel.tol = 1e-13,
          subdivisions = 5000L
        )$value
      },
      head(br, -1), br[-1]
    )))
  }
  for (sc in c(0.5, 2, 8)) {
    for (Tt in c(3, 10)) {
      lam <- sc * sqrt(Tt)
      su <- lam / sqrt(1 + lam^2)
      e <- rnorm(Tt, sd = su / lam) - abs(rnorm(Tt, sd = su))
      up <- -lam * (e - mean(e))
      expect_equal(sfa:::.log_mvn_cdf_rank1_panels(up, sc^2, gl), exact(up, sc),
        tolerance = 1e-7
      )
    }
  }
  expect_identical(sfa:::.log_mvn_cdf_rank1_panels(numeric(0), 4, gl), 0)
  expect_equal(
    sfa:::.log_mvn_cdf_rank1_panels(c(0.3, -1), 0, gl),
    sum(pnorm(c(0.3, -1), log.p = TRUE))
  )
})
