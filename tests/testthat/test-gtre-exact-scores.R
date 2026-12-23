## GTRE efficiencies as one-dimensional integrals (#210), and the efficiencies
## of the two-step fits (#220).

.ge_exact <- function(r, su, sv, sr, sh) {
  k <- function(a) {
    vapply(a, function(z) {
      exp(.log_nhn(z, sr, sh) + sum(.log_nhn(r - z, sv, su)))
    }, numeric(1))
  }
  int <- function(f) {
    stats::integrate(function(a) k(a) * f(a), -4, 3,
      rel.tol = 1e-12, subdivisions = 2000
    )$value
  }
  den <- int(function(a) 1)
  c(
    int(function(a) .te_nhn(a, sr, sh)),
    vapply(r, function(x) int(function(a) .te_nhn(x - a, sv, su)), numeric(1))
  ) / den
}

test_that("the GTRE scores equal direct integration", {
  set.seed(3)
  for (s in list(c(0.6, 0.3, 0.2, 0.4), c(0.3, 0.3, 0.4, 0.1))) {
    e <- lapply(c(1L, 3L, 6L), function(m) {
      rnorm(1, 0, s[3]) - abs(rnorm(1, 0, s[4])) + rnorm(m, 0, s[2]) -
        abs(rnorm(m, 0, s[1]))
    })
    te <- .gtre_csn_te(e, lengths(e), s[1], s[2], s[3], s[4])
    ex <- lapply(e, .ge_exact, s[1], s[2], s[3], s[4])
    expect_equal(te$H, vapply(ex, `[`, numeric(1), 1L), tolerance = 1e-9)
    expect_equal(te$U, unlist(lapply(ex, `[`, -1L)), tolerance = 1e-9)
  }
})

test_that("the GTRE scores are finite and right with a scale at zero", {
  e <- list(c(-0.4, 0.1, -0.9), c(0.2, -0.3, -0.1))
  t_i <- c(3L, 3L)
  expect_equal(.gtre_csn_te(e, t_i, 0.8, 0.3, 0.4, 0)$H, c(1, 1))
  expect_equal(.gtre_csn_te(e, t_i, 0, 0.3, 0.4, 0.5)$U, rep(1, 6))
  ## No persistent component: the cross-sectional predictor.
  expect_equal(.gtre_csn_te(e, t_i, 0.8, 0.3, 0, 0)$U,
    .te_nhn(unlist(e), 0.3, 0.8),
    tolerance = 1e-6
  )
  ## The limit is approached, not jumped to.
  expect_equal(.gtre_csn_te(e, t_i, 0.8, 0.3, 0, 0.5)$U,
    .gtre_csn_te(e, t_i, 0.8, 0.3, 1e-5, 0.5)$U,
    tolerance = 1e-4
  )
})

test_that("two-step fits score with step 3 and carry the exact posterior", {
  d <- panel_small(t = 6, N = 40)
  for (est in c("seq1", "seq2")) {
    f <- suppressWarnings(psfm(y_gtre ~ x1 + x2,
      model_name = "GTRE", estimator = est, data = d, individual = "name"
    ))
    b <- coef(f)
    su <- sqrt(b[["gamma_uv"]] * b[["sigmaSq_uv"]])
    sv <- sqrt((1 - b[["gamma_uv"]]) * b[["sigmaSq_uv"]])
    sh <- sqrt(b[["gamma_hr"]] * b[["sigmaSq_hr"]])
    sr <- sqrt((1 - b[["gamma_hr"]]) * b[["sigmaSq_hr"]])
    b0 <- if (est == "seq1") {
      f$other_parms["beta_0", 1]
    } else {
      b[["(Intercept)"]]
    }
    r <- f$data$y_gtre - b0 - b[["x1"]] * f$data$x1 - b[["x2"]] * f$data$x2
    id <- factor(f$data$name, levels = unique(f$data$name))
    te <- .gtre_csn_te(split(r, id), rep(6L, 40L), su, sv, sr, sh)
    expect_equal(as.numeric(f$posterior$U), te$U, tolerance = 1e-8, info = est)
    expect_equal(as.numeric(f$posterior$H), te$H, tolerance = 1e-8, info = est)
    expect_identical(names(f$H), as.character(unique(f$data$name)))
    expect_gt(stats::cor(f$U, f$posterior$U), 0.9)
    expect_equal(suppressMessages(efficiency(f)), f$U)
  }
})
