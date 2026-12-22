## GTRE_FML's rank-one CSN CDF stays accurate when sigma_v is small next to
## sigma_u.

test_that(paste0(
  "the panel CSN CDF matches integrate() where the 64-node ",
  "rule did not"
), {
  skip_on_cran()
  set.seed(4)
  exact <- function(z, w, D) {
    f <- function(eta) {
      exp(vapply(eta, function(e) {
        sum(pnorm((z - w * e) / sqrt(D),
          log.p = TRUE
        ))
      }, 1) +
        dnorm(eta, log = TRUE))
    }
    br <- sort(unique(c(-40, z[w != 0] / w[w != 0], 40)))
    br <- br[br >= -40 & br <= 40]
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
  for (sv in c(0.5, 0.03, 0.01)) {
    P <- sfa:::.csn_gtre_parts(0.4, sv, 0.3, 0.6, 3L)
    E <- matrix(rnorm(15, sd = 0.4), 5) - abs(rnorm(5,
      sd = 0.3
    )) - matrix(abs(rnorm(15, sd = 0.6)), 5)
    Z <- E %*% t(P$R)
    want <- vapply(1:5, function(i) exact(Z[i, ], P$w, P$D), 1)
    expect_equal(sfa:::.log_csn_cdf_rank1_panels(Z, P$w, P$D), want,
      tolerance = 1e-8
    )
  }
})
