## efficiency(type = "mode") for NNAK (#192, G7). The posterior of u given e is
## u^(2m-1) exp(-m u^2 / sig_u^2 - (e + u)^2 / (2 sig_v^2)) on u > 0, checked
## here against a grid search of that density. One fit; the other cases swap
## the fitted parameters, which is all the mode depends on.

.nnak_grid_mode <- function(e, sv, su, m) {
  m <- rep_len(m, length(e))
  vapply(seq_along(e), function(i) {
    lp <- function(u) {
      (2 * m[i] - 1) * log(u) - m[i] * u^2 / su^2 - (e[i] + u)^
        2 / (2 * sv^2)
    }
    g <- seq(1e-10, 6 * su + 6 * sv + max(-e[i], 0), length.out = 20001)
    k <- which.max(lp(g))
    stats::optimize(lp, c(g[max(k - 1, 1)], g[min(k + 1, length(g))]),
      maximum = TRUE, tol = 1e-12
    )$maximum
  }, numeric(1))
}

.nnak_mode_fit <- local({
  fit <- NULL
  function() {
    if (is.null(fit)) {
      d <- cs_small(N = 400)
      fit <<- suppressWarnings(sfm(y_pcs_nak ~ x1 + x2,
        data = d,
        model_name = "NNAK"
      ))
    }
    fit
  }
})

test_that("the NNAK mode is the grid argmax of the posterior", {
  skip_on_cran()
  f <- .nnak_mode_fit()
  p <- unname(coef(f))
  e <- residuals(f)
  for (m in c(p[3], 0.5, 0.75, 3, 40)) {
    g <- f
    g$coefficients[3] <- m
    if (m < 0.5) next
    u <- -log(efficiency(g, type = "mode"))
    expect_equal(u, .nnak_grid_mode(e, p[1], p[2], m),
      tolerance = 1e-6,
      info = m
    )
    expect_true(all(u >= 0))
  }
  ## The mode falls as the residual rises, observation by observation.
  u <- -log(efficiency(f, type = "mode"))
  expect_true(all(diff(u[order(e)]) <= 1e-12))
})

test_that("at shape 1/2 the NNAK mode is the half-normal one", {
  skip_on_cran()
  f <- .nnak_mode_fit()
  f$coefficients[3] <- 0.5
  p <- unname(coef(f))
  e <- residuals(f)
  ## m = 1/2 is a half-normal u with scale sig_u: the posterior is N+(mu*, .).
  mu_star <- -e * p[2]^2 / (p[2]^2 + p[1]^2)
  expect_equal(-log(efficiency(f, type = "mode")), pmax(mu_star, 0),
    tolerance = 1e-12
  )
})

test_that("the NNAK mode follows the cost orientation and shapehet", {
  skip_on_cran()
  f <- .nnak_mode_fit()
  p <- unname(coef(f))
  e <- residuals(f)
  g <- f
  g$inefdec <- FALSE
  expect_equal(-log(efficiency(g, type = "mode")), .nnak_grid_mode(
    -e, p[1],
    p[2], p[3]
  ),
  tolerance = 1e-6
  )

  z <- seq(-1, 1, length.out = length(e))
  h <- f
  h$shape_spec <- list(Z = cbind(z = z), delta = c(z = 0.4))
  m_i <- p[3] * exp(0.4 * z)
  skip_if(any(m_i < 0.5))
  expect_equal(-log(efficiency(h, type = "mode")), .nnak_grid_mode(
    e, p[1],
    p[2], m_i
  ),
  tolerance = 1e-6
  )
})

test_that("below shape 1/2 the NNAK mode is refused, not reported as zero", {
  skip_on_cran()
  f <- .nnak_mode_fit()
  f$coefficients[3] <- 0.3
  expect_error(efficiency(f, type = "mode"), "unbounded at u = 0")
  ## The other predictors are unaffected by the new branch.
  expect_identical(
    efficiency(.nnak_mode_fit()),
    as.numeric(.nnak_mode_fit()$exp_u_hat)
  )
})
