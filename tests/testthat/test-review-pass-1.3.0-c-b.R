## Third 1.3.0 review pass (group B): psfm() panel models and psfm_bootstrap().

.rpc_b <- function(N = 30, rand = 7, t = 5)
  as.data.frame(data_gen_p(t = t, N = N, rand = rand, sig_u = 1, sig_v = 0.3,
    sig_r = 0.2, sig_h = 0.4, cons = 0.5, beta1 = 0.5, beta2 = 0.5))

test_that("GTRE_SEQ2 on a cost frontier mirrors the production fit (B1)", {
  d <- .rpc_b(N = 60, rand = 42)
  d$n_y <- -d$y_gtre
  p <- suppressWarnings(psfm(y_gtre ~ x1 + x2, model_name = "GTRE", estimator = "seq2",
    data = d, individual = "name"))
  cst <- suppressWarnings(psfm(n_y ~ x1 + x2, model_name = "GTRE", estimator = "seq2",
    data = d, individual = "name", inefdec = FALSE))
  fr <- c("(Intercept)", "x1", "x2")
  sc <- c("gamma_uv", "sigmaSq_uv", "gamma_hr", "sigmaSq_hr")
  expect_equal(unname(cst$out[fr, "par"]), unname(-p$out[fr, "par"]), tolerance = 1e-8)
  expect_equal(unname(cst$out[sc, "par"]), unname(p$out[sc, "par"]), tolerance = 1e-8)
  expect_equal(unname(cst$out[, "st_err"]), unname(p$out[, "st_err"]), tolerance = 1e-8)
  ## Before the fix the cost fit read the positive skew as "no inefficiency".
  expect_gt(cst$out["gamma_uv", "par"], 0.5)
})

test_that("the GTRE two-step decomposition is equivariant to the orientation (B1)", {
  set.seed(1)
  e <- rnorm(400, sd = 0.3) - abs(rnorm(400))
  a <- rnorm(80, sd = 0.2) - abs(rnorm(80, sd = 0.4))
  p <- .gtre_two_step(e, a, 1)
  cst <- .gtre_two_step(-e, -a, -1, inefdec_n = -1)
  expect_equal(cst[1:4], p[1:4])
  expect_equal(cst$beta_0, -p$beta_0)
})

test_that("SSFE efficiency is reported per observation (B2)", {
  d <- .rpc_b()
  set.seed(2)
  d <- d[-sample(nrow(d), 20), ]
  s <- psfm(y_ssfe ~ x1 + x2, model_name = "SSFE", data = d, individual = "name")
  expect_length(s$alpha_hat, length(unique(d$name)))
  expect_length(s$exp_u_hat, nrow(s$data))
  expect_length(efficiency(s), nrow(s$data))
  ## Constant within a firm and equal to that firm's distance from the best.
  u_i <- max(s$alpha_hat) - s$alpha_hat
  expect_equal(s$u_hat, unname(u_i[as.character(s$data$name)]))
  expect_equal(efficiency(s), exp(-s$u_hat))
})
