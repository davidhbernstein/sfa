## Issue 192 (G8): log D_nu(z) at the large orders a big NNAK shape asks for
## (nu = -2m), against the integrate() reference and the three-term recurrence.
test_that(".log_pcf is accurate at large order", {
  G <- expand.grid(p = c(24, 33, 64, 200, 400), z = c(-9, -2, 0, 0.3, 1, 6, 11))
  a <- sfa:::.log_pcf(-G$p, G$z)
  b <- sfa:::.log_pcf_integral(-G$p, G$z)
  expect_true(all(is.finite(a)))
  expect_lt(max(abs(a - b)), 1e-8)
  ## D_{nu+1}(z) - z D_nu(z) + nu D_{nu-1}(z) = 0, divided through by D_nu(z).
  l0 <- sfa:::.log_pcf(-G$p, G$z)
  rec <- exp(sfa:::.log_pcf(
    -G$p + 1,
    G$z
  ) - l0) - G$z - G$p * exp(sfa:::.log_pcf(-G$p - 1, G$z) - l0)
  expect_lt(max(abs(rec)), 1e-7)
})
