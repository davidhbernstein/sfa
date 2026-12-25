## Per-firm score contributions for psfm()'s simulated-ML panel models (gap A5).
## Before 1.3.0 these closures had no `per_obs` branch, so keep_objective = TRUE
## stored an objective that estfun(), sandwich(), vcov(type = "bhhh") and
## influence_sfa() could not use.

.score_panel <- function(seed = 21) {
  as.data.frame(data_gen_p(
    t = 5, N = 40, rand = seed, sig_u = 1, sig_v = 0.3,
    sig_r = 0.2, sig_h = 0.4, cons = 0.5, beta1 = 0.5, beta2 = 0.5
  ))
}

.check_panel_scores <- function(fit, N) {
  par <- fit$opt$par
  ll <- fit$objective(par, per_obs = TRUE)
  expect_length(ll, N)
  expect_true(all(is.finite(ll)))
  ## The per-firm contributions ARE the objective, un-negated.
  expect_equal(sum(ll), -fit$objective(par), tolerance = 1e-10)
  expect_identical(fit$n_units, N)
  G <- estfun.sfareg(fit)
  expect_equal(dim(G), c(N, length(fit$coefficients)))
  ## bread() must scale by the score unit count, not nobs() = N * T.
  ## The equality with vcov() * N holds because psfm()'s simulated-ML
  ## models report what they estimate; bread() is on the ESTIMATION scale
  ## and the two coincide only then. See test-vcov-types.R.
  ##
  ## It holds only WHERE vcov() ANSWERS. vcov()'s default path withholds a
  ## parameter's row and column wherever the fit reports no standard error
  ## (A77), while bread() answers for every parameter -- it serves the
  ## sandwich estimator, which A77 deliberately left alone. Comparing the full
  ## matrices asserted an identity the package no longer claims.
  .V <- suppressWarnings(stats::vcov(fit)) * N
  .ok <- is.finite(.V)
  expect_true(any(.ok))
  expect_equal(suppressWarnings(bread.sfareg(fit))[.ok], .V[.ok])
  ## BHHH too leaves out a parameter at its bound (#248).
  V <- stats::vcov(fit, type = "bhhh")
  at_bound <- names(fit$coefficients) %in% fit$se_at_bound
  expect_true(all(is.finite(V[!at_bound, !at_bound])))
  expect_true(all(is.na(V[at_bound, ])))
  ## A parameter at its bound has no robust standard error either, and the
  ## others are conditional on it.
  S <- stats::vcov(fit, type = "sandwich")
  free <- !names(fit$coefficients) %in% fit$se_at_bound
  Hi <- solve(fit$opt$hessian[free, free])
  expect_equal(unname(S[free, free]),
    unname(Hi %*% crossprod(G[, free]) %*% Hi),
    tolerance = 1e-6
  )
  expect_true(all(is.na(S[!free, ])))
  if (requireNamespace("sandwich", quietly = TRUE)) {
    expect_true(all(is.finite(sandwich::sandwich(fit))))
  }
  expect_equal(nrow(influence_sfa(fit)$influence), N)
}

test_that("TRE_Z retains per-firm log-likelihood contributions", {
  skip_on_cran()
  d <- .score_panel()
  fit <- suppressWarnings(psfm(y_tre_z ~ x1 + x2 | z_gtre,
    model_name = "TRE_Z",
    data = d, individual = "name", time = "year", halton_num = 50,
    keep_objective = TRUE
  ))
  .check_panel_scores(fit, 40L)
})

test_that("GTRE_Z retains per-firm log-likelihood contributions", {
  skip_on_cran()
  d <- .score_panel()
  fit <- suppressWarnings(psfm(y_gtre_zz ~ x1 + x2 | z_gtre | zp_gtre,
    model_name = "GTRE_Z",
    data = d, individual = "name", time = "year", halton_num = 50,
    keep_objective = TRUE
  ))
  .check_panel_scores(fit, 40L)
})

test_that(paste0(
  "GTRE (sml): per-firm contributions, and the loop and ",
  "vectorised paths agree"
), {
  skip_on_cran()
  d <- .score_panel()
  fit <- suppressWarnings(psfm(y_gtre ~ x1 + x2,
    model_name = "GTRE", estimator = "sml",
    data = d, individual = "name", time = "year", halton_num = 50,
    keep_objective = TRUE
  ))
  .check_panel_scores(fit, 40L)
  par <- fit$opt$par
  old <- options(sfa.gtre_vectorized = FALSE)
  on.exit(options(old), add = TRUE)
  loop <- fit$objective(par, per_obs = TRUE)
  options(sfa.gtre_vectorized = TRUE)
  vec <- fit$objective(par, per_obs = TRUE)
  expect_equal(loop, vec, tolerance = 1e-8)
})

test_that("a psfm() fit without a per-observation likelihood still says so", {
  skip_on_cran()
  d <- .score_panel()
  fit <- suppressWarnings(psfm(y_fd ~ x_fd | z_fd,
    model_name = "FD", data = d,
    individual = "name", time = "year"
  ))
  expect_error(estfun.sfareg(fit), "does not retain its likelihood")
})

test_that(paste0(
  "keep_objective = TRUE warns for a psfm() model that ",
  "cannot retain it"
), {
  skip_on_cran()
  d <- .score_panel()
  ## SSFE is a within/LSDV estimator, not maximum likelihood, so there is no
  ## likelihood to keep. PL80 used to sit here and no longer does -- it gained
  ## per-firm contributions in 1.3.0.
  expect_warning(
    fit <- psfm(y_ssfe ~ x1 + x2,
      model_name = "SSFE", data = d,
      individual = "name", time = "year", keep_objective = TRUE
    ),
    "keep_objective = TRUE has no effect"
  )
  expect_null(fit$objective)
  expect_error(estfun.sfareg(fit), "does not retain its likelihood")
  ## The message names the models that DO work rather than a stale short list.
  expect_error(estfun.sfareg(fit), "PL80")
})

test_that("keep_objective = TRUE does not warn for the models that retain it", {
  skip_on_cran()
  d <- .score_panel()
  w <- character(0)
  fit <- withCallingHandlers(
    psfm(y_tre ~ x1 + x2,
      model_name = "TRE", data = d, individual = "name",
      halton_num = 30, rand.gtre = 3, keep_objective = TRUE
    ),
    warning = function(cnd) {
      w <<- c(w, conditionMessage(cnd))
      invokeRestart("muffleWarning")
    }
  )
  expect_false(any(grepl("keep_objective", w)))
  expect_false(is.null(fit$objective))
})

test_that("SSFE efficiency is reported per observation (B2)", {
  d <- .rpc_b()
  set.seed(2)
  d <- d[-sample(nrow(d), 20), ]
  s <- psfm(y_ssfe ~ x1 + x2,
    model_name = "SSFE", data = d,
    individual = "name"
  )
  expect_length(s$alpha_hat, length(unique(d$name)))
  expect_length(s$exp_u_hat, nrow(s$data))
  expect_length(efficiency(s), nrow(s$data))
  ## Constant within a firm and equal to that firm's distance from the best.
  u_i <- max(s$alpha_hat) - s$alpha_hat
  expect_equal(s$u_hat, unname(u_i[as.character(s$data$name)]))
  expect_equal(efficiency(s), exp(-s$u_hat))
})
