## Issue 316. mnormt::dmnorm() prints the error of its own chol() even inside
## tryCatch(), so a GTRE fit that succeeded could show "Error in chol.default".

test_that("a covariance that is not positive definite is penalised quietly", {
  P <- list(
    Sig = matrix(c(1, 2, 2, 1), 2), R = matrix(0, 3, 2), w = rep(0, 3),
    D = rep(1, 3), log_c = 0
  )
  local_mocked_bindings(.csn_gtre_parts = function(...) P)
  out <- utils::capture.output(
    v <- .csn_gtre_loglik(
      c(0, 1, 0.3, 0.2, 0.3, 0.3), c(0.1, 0.2, -0.1, 0),
      matrix(1:4), c(1, 1, 2, 2), 2, 2
    ),
    type = "message"
  )
  expect_identical(v, 1e12)
  expect_length(out, 0)
})
