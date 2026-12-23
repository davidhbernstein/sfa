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

test_that("the trapezoid CSN CDF matches the panels, or hands over to them", {
  used <- 0L
  for (s in 1:40) {
    set.seed(s)
    BigT <- sample(2:12, 1)
    sg <- exp(runif(4, log(0.03), log(2)))
    P <- sfa:::.csn_gtre_parts(sg[1], sg[2], sg[3], sg[4], BigT)
    E <- matrix(rnorm(20 * BigT, 0, sg[2]), 20) + rnorm(20, 0, sg[1]) -
      abs(rnorm(20, 0, sg[3])) - abs(matrix(rnorm(20 * BigT, 0, sg[4]), 20))
    ## every fourth sample far out in the tails
    if (s %% 4 == 0) E <- 3 * E
    Z <- E %*% t(P$R)
    got <- sfa:::.log_csn_cdf_rank1(Z, P$w, P$D)
    if (is.null(got)) next
    used <- used + 1L
    expect_equal(got, sfa:::.log_csn_cdf_rank1_panels(Z, P$w, P$D),
      tolerance = 1e-8, info = paste("seed", s)
    )
  }
  expect_gt(used, 30)
  P <- sfa:::.csn_gtre_parts(0.4, 1e-6, 0.3, 0.6, 3L)
  expect_null(sfa:::.log_csn_cdf_rank1(matrix(-0.1, 2, 4), P$w, P$D))
})

test_that("the GTRE likelihood is the same on either side of the hand-over", {
  set.seed(9)
  E <- matrix(rnorm(30, 0, 0.3), 10) - abs(rnorm(10, 0, 0.4))
  one <- function(sv, ...) {
    P <- sfa:::.csn_gtre_parts(0.4, sv, 0.3, 0.6, 3L)
    sfa:::.log_csn_cdf_rank1(E %*% t(P$R), P$w, P$D, ...)
  }
  expect_null(one(0.02, max_nodes = 50))
  P <- sfa:::.csn_gtre_parts(0.4, 0.02, 0.3, 0.6, 3L)
  expect_equal(one(0.02, max_nodes = 5000),
    sfa:::.log_csn_cdf_rank1_panels(E %*% t(P$R), P$w, P$D),
    tolerance = 1e-8
  )
})
