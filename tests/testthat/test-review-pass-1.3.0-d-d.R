## Review pass 1.3.0-d, group D: methods, documentation and vignettes.

test_that("texreg::extract() dispatches on an esfm() fit (class c('esfm', 'sfareg'))", {
  skip_on_cran()
  skip_if_not_installed("texreg")
  set.seed(3)
  n <- 200
  lx1 <- rnorm(n, 1.5, 0.3)
  lx2 <- rnorm(n, 1.8, 0.3)
  y <- 0.9 + 0.6 * lx1 + 0.5 * lx2 + rnorm(n, 0, 0.25) - abs(rnorm(n, 0, 0.5))
  d <- data.frame(y, lx1, lx2)
  f <- esfm(y ~ lx1 + lx2, data = d)
  tr <- texreg::extract(f)
  expect_s4_class(tr, "texreg")
  expect_equal(tr@coef.names, rownames(f$out))
  expect_equal(tr@coef, unname(f$out[, "par"]))
})

test_that("vcov(type = 'bhhh') on a frequency-weighted sfm() fit matches the replicated rows", {
  skip_on_cran()
  set.seed(11)
  n <- 200
  d <- data.frame(x1 = rnorm(n), x2 = rnorm(n), z = rnorm(n))
  d$y <- 1 + 0.5 * d$x1 + 0.3 * d$x2 + rnorm(n, 0, 0.3) -
    abs(rnorm(n, 0, exp(0.3 * d$z) * 0.6))
  w <- sample(1:3, n, TRUE)
  dr <- d[rep(seq_len(n), w), ]
  for (spec in list(
    list(f = y ~ x1 + x2, m = "NHN"),
    list(f = y ~ x1 + x2 | z, m = "NHN_Z")
  )) {
    a <- sfm(spec$f, model_name = spec$m, data = d, weights = w,
      wscale = FALSE, keep_objective = TRUE)
    b <- sfm(spec$f, model_name = spec$m, data = dr, keep_objective = TRUE)
    ## The two fits maximise the same function, so they agree to optimizer
    ## tolerance; the OPG at either point must then agree too.
    expect_equal(unname(coef(a)), unname(coef(b)), tolerance = 1e-4)
    sa <- sqrt(diag(vcov(a, type = "bhhh")))
    sb <- sqrt(diag(vcov(b, type = "bhhh")))
    expect_equal(unname(sa), unname(sb), tolerance = 1e-3)
    expect_equal(a$weights, as.numeric(w))
  }
})

test_that(".gauss_legendre_01() is exact for polynomials and cheap at the node counts tHN asks for", {
  skip_on_cran()
  gl <- sfa:::.gauss_legendre_01
  ## Golub-Welsch reference for a small rule.
  n <- 40L
  i <- seq_len(n - 1L)
  J <- matrix(0, n, n)
  J[cbind(i, i + 1L)] <- J[cbind(i + 1L, i)] <- i / sqrt(4 * i^2 - 1)
  eg <- eigen(J, symmetric = TRUE)
  ord <- order(eg$values)
  a <- gl(n)
  expect_equal(a$nodes, (eg$values[ord] + 1) / 2, tolerance = 1e-12)
  expect_equal(a$weights, eg$vectors[1L, ord]^2, tolerance = 1e-9)
  ## An n-point rule integrates x^k on (0, 1) exactly for k <= 2n - 1.
  for (m in c(5L, 96L, 1024L)) {
    r <- gl(m)
    expect_true(all(diff(r$nodes) > 0))
    expect_true(all(r$nodes > 0 & r$nodes < 1 & r$weights > 0))
    for (k in intersect(c(0L, 1L, 7L, 30L), 0:(2L * m - 1L))) {
      expect_equal(sum(r$weights * r$nodes^k), 1 / (k + 1), tolerance = 1e-12)
    }
  }
  ## .thn_m_for() asks for up to 4096 nodes. The O(n^3) eigen() build took
  ## about 80 s at that size, and a tHN fit that wandered to large lambda
  ## built dozens of such rules (the influence_sfa() example ran 12 minutes).
  t4096 <- system.time(r <- gl(4096L))[["elapsed"]]
  expect_lt(t4096, 30)
  expect_equal(sum(r$weights), 1, tolerance = 1e-12)
})

test_that("a tHN fit on contaminated data (influence_sfa() example) returns", {
  skip_on_cran()
  set.seed(3)
  n <- 120
  x <- runif(n, 1, 10)
  d <- data.frame(y = 1 + 0.5 * log(x) + rnorm(n, 0, 0.3) - abs(rnorm(n, 0, 0.6)),
                  x = log(x))
  d$y[1] <- d$y[1] - 5
  b <- sfm(y ~ x, data = d, model_name = "tHN", keep_objective = TRUE)
  expect_true(all(is.finite(coef(b))))
  expect_true(is.finite(influence_sfa(b)$sensitivity_std))
})
