## Review pass 1.3.0-e, group D.

test_that("pcomposed() is accurate when sigma_v << sigma_u (large lambda)", {
  ## Production lower tail of the skew-normal: F(q) = Phi(z) + 2 T(z, lambda),
  ## z = q / sqrt(su^2 + sv^2) -- a sum of positives, so no cancellation.
  ## Owen's T by its bounded angular integral.
  lT <- function(h, a) {
    m <- -h^2 / 2
    f <- function(th) exp(-h^2 / (2 * cos(th)^2) - m)
    log(integrate(f, 0, atan(a), rel.tol = 1e-13)$value / (2 * pi)) + m
  }
  ex <- function(q, su, sv) {
    z <- q / sqrt(su^2 + sv^2)
    a <- pnorm(z, log.p = TRUE)
    b <- log(2) + lT(z, su / sv)
    mx <- max(a, b)
    mx + log(exp(a - mx) + exp(b - mx))
  }
  for (lam in c(10, 30, 100)) {
    for (q in c(-8, -3, -1)) {
      ref <- ex(q, 1, 1 / lam)
      expect_equal(pcomposed(q, 1, 1 / lam, log.p = TRUE), ref, tolerance = 1e-9)
      ## Cost is the mirror image.
      expect_equal(pcomposed(-q, 1, 1 / lam, inefdec = FALSE,
        lower.tail = FALSE, log.p = TRUE), ref, tolerance = 1e-9)
    }
  }
  ## Upper tail against integrate() of the density.
  for (lam in c(10, 30)) {
    sv <- 1 / lam
    for (q in c(-2, -0.5, 0.05)) {
      ref <- integrate(function(x) dcomposed(x, 1, sv), q, q + 1,
        rel.tol = 1e-12)$value +
        integrate(function(x) dcomposed(x, 1, sv), q + 1, Inf,
          rel.tol = 1e-12)$value
      expect_equal(pcomposed(q, 1, sv, lower.tail = FALSE), ref, tolerance = 1e-8)
    }
  }
})

test_that("pcomposed_model() is accurate when the noise is much narrower than u", {
  ## Reference: E_u[Phi((q + u) / sv)] by integrate() split at the step u = -q.
  ref <- function(q, ldens, sv) {
    f <- function(u) exp(ldens(u) + pnorm((q + u) / sv, log.p = TRUE))
    br <- sort(unique(pmax(0, c(0, -q + c(-10, -1, 0, 1, 10) * sv, 50))))
    log(sum(vapply(seq_len(length(br) - 1L), function(i) {
      integrate(f, br[i], br[i + 1L], rel.tol = 1e-12)$value
    }, numeric(1))) + integrate(f, 50, Inf)$value)
  }
  sv <- 0.03
  for (q in c(-4, -1.5, -0.3)) {
    expect_equal(pcomposed_model(q, "NE", c(sigu = 1, sigv = sv), log.p = TRUE),
      ref(q, function(u) dexp(u, 1, log = TRUE), sv), tolerance = 1e-8)
    expect_equal(pcomposed_model(q, "NG", c(mu = 2, sigu = 0.5, sigv = sv),
      log.p = TRUE),
      ref(q, function(u) dgamma(u, 2, scale = 0.5, log = TRUE), sv),
      tolerance = 1e-8)
  }
})

test_that("npsfm(FLW, dist = 'gamma') refuses wrong-skew residuals", {
  skip_on_cran()
  skip_if_not_installed("np")
  set.seed(2)
  n <- 300
  x <- runif(n, 1, 3)
  ## Positively skewed composed error: a cost-type sample fitted as production.
  d <- data.frame(x = x, y = log(x) + rnorm(n, 0, 0.2) + abs(rnorm(n, 0, 0.4)))
  expect_warning(
    f <- npsfm(y ~ x, data = d, dist = "gamma", bw = 0.3),
    "do not identify a gamma"
  )
  ## Used to be sigma_u < 0 and a NEGATIVE mean correction.
  expect_true(is.na(f$theta))
  expect_true(is.na(f$sigma.u))
  expect_equal(f$mean.correction, 0)
  expect_equal(f$frontier, f$conditional.mean)
})

test_that("tt_boundary_report() names `vhet` when it refuses a vhet fit", {
  skip_on_cran()
  d <- data_gen_cs(N = 300, rand = 5, sig_u = 0.5, sig_v = 0.2, cons = 1,
    beta1 = 0.5, beta2 = 0.3, a = 5, mu = 0.1, sig_w = 0.3)
  f <- suppressWarnings(ttsfm(y_ttne ~ x1 + x2, data = d, model_name = "TTNE",
    vhet = ~z))
  ## Used to blame a pre-1.3.0 fit and ask for a refit, which cannot help.
  expect_error(tt_boundary_report(f, data = d), "vhet")
})
