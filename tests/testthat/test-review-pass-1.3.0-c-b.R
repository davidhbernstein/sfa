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

test_that("mundlak = ~ . averages the frontier's transformed columns (B4)", {
  d <- .rpc_b(N = 40)
  d$ex1 <- exp(d$x1)
  a <- suppressWarnings(psfm(y_tre ~ log(ex1) + x2, model_name = "SSRE", data = d,
    individual = "name", mundlak = ~ .))
  d$m_lx1 <- ave(log(d$ex1), d$name)
  d$m_x2 <- ave(d$x2, d$name)
  b <- suppressWarnings(psfm(y_tre ~ log(ex1) + x2 + m_lx1 + m_x2, model_name = "SSRE",
    data = d, individual = "name"))
  expect_equal(unname(a$out[, "par"]), unname(b$out[, "par"]), tolerance = 1e-8)
  expect_true(all(c("mbar_log.ex1.", "mbar_x2") %in% rownames(a$out)))
})

test_that("mundlak gives a factor regressor the means of its dummy columns (B4)", {
  d <- data.frame(id = rep(1:6, each = 4), g = factor(rep(c("a", "b", "c", "a"), 6)),
    x = rnorm(24))
  d$g[c(2, 7)] <- "c"
  ## Review pass e-a: with only rows 2 and 7 changed, mbar_gb + mbar_gc is 0.5
  ## for every firm, collinear with the intercept, and .apply_mundlak() now
  ## leaves such a mean out. Row 6 makes the two means vary independently, so
  ## the test still checks what it was written for.
  d$g[6] <- "a"
  out <- .apply_mundlak(y ~ x + g, d, id = d$id, mundlak = ~ .)
  expect_identical(out$added, c("mbar_x", "mbar_gb", "mbar_gc"))
  expect_equal(out$data$mbar_gc, ave(as.numeric(d$g == "c"), d$id))
})

test_that("a pdata.frame's own index is used when `time` is left NULL (B5)", {
  pd <- data_gen_p(t = 6, N = 40, rand = 7, sig_u = 1, sig_v = 0.3, sig_r = 0.2,
    sig_h = 0.4, cons = 0.5, beta1 = 0.5, beta2 = 0.5)
  d <- as.data.frame(pd)
  d$name <- as.numeric(as.character(d$name)); d$year <- as.numeric(as.character(d$year))
  drop <- which(d$name <= 10 & d$year == 2)   # a gap for a quarter of the firms
  a <- psfm(y_bc92 ~ x1 + x2, model_name = "BC92", data = d[-drop, ],
    individual = "name", time = "year")
  b <- psfm(y_bc92 ~ x1 + x2, model_name = "BC92", data = pd[-drop, ],
    individual = "name")
  expect_equal(b$out, a$out)
  ## The pdata.frame supplies `individual` too, as ?psfm says.
  c <- psfm(y_bc92 ~ x1 + x2, model_name = "BC92", data = pd[-drop, ])
  expect_equal(c$out, a$out)
})

test_that("K1990 gives the same fit for calendar years as for 1..T (B6)", {
  d <- .rpc_b(t = 6, N = 40)
  d$name <- as.numeric(as.character(d$name)); d$year <- as.numeric(as.character(d$year))
  d$cal <- d$year + 2000
  for (m in c("K1990", "BC92", "K1990modified")) {
    a <- psfm(y_bc92 ~ x1 + x2, model_name = m, data = d, individual = "name", time = "year")
    b <- psfm(y_bc92 ~ x1 + x2, model_name = m, data = d, individual = "name", time = "cal")
    expect_equal(b$out, a$out, tolerance = 1e-6, info = m)
    expect_equal(b$exp_u_hat, a$exp_u_hat, tolerance = 1e-6, info = m)
  }
})

test_that("psfm_bootstrap(): loglik is the log-likelihood, and gamma = TRUE filters as FALSE does (B7, B8)", {
  skip_on_cran()
  d <- .rpc_b(t = 4, N = 25)
  d$name <- as.numeric(as.character(d$name)); d$year <- as.numeric(as.character(d$year))
  bp <- list()
  for (g in c(FALSE, TRUE)) {
    f <- suppressWarnings(psfm(y_tfe ~ x1_w + x2_w, model_name = "TFE_WMLE", data = d,
      individual = "name", gamma = g))
    b <- suppressWarnings(psfm_bootstrap(f, numCores = 1, BOOT = 4, individual = "name"))
    bp[[as.character(g)]] <- b$boot_par
  }
  ## The same draws are degenerate (sigma_u collapsed) whichever way $out
  ## reports the split; before, the lambda fit kept them and the gamma fit
  ## dropped them. One allowance: the log-likelihood is flat to third order in
  ## a collapsing sigma_u, so where L-BFGS-B stops on that boundary mode
  ## differs by platform (on R 4.6 the lambda refit of one draw stopped just
  ## above the 1e-3 cut, on R 4.3 below it). A draw may be filtered one way and
  ## not the other only when the refit that was kept sits in that band, with a
  ## sigma_u share of at least the cut (below it, keeping the draw is the old
  ## bug) and well short of an interior value.
  na_f <- is.na(bp[["FALSE"]][, "sig"])
  na_t <- is.na(bp[["TRUE"]][, "sig"])
  share_f <- bp[["FALSE"]][, "lambda"] / sqrt(1 + bp[["FALSE"]][, "lambda"]^2)
  share_t <- sqrt(bp[["TRUE"]][, "gamma"])
  differ <- na_f != na_t
  kept_share <- ifelse(na_f, share_t, share_f)[differ]
  expect_true(all(kept_share >= 1e-3 & kept_share < 0.1))
  ok <- !na_f & !na_t
  expect_true(any(ok))
  ## A log-likelihood, as logLik() reports it, not its negative.
  expect_true(all(bp[["FALSE"]][ok, "loglik"] < 0))
  expect_equal(bp[["FALSE"]][ok, "loglik"], bp[["TRUE"]][ok, "loglik"], tolerance = 1e-4)
})

test_that("GTRE_FML respects a frontier without an intercept (B10)", {
  skip_on_cran()
  d <- .rpc_b()
  d$y0 <- d$y_gtre - 0.5   # the generator's intercept removed
  g <- suppressWarnings(psfm(y0 ~ x1 + x2 - 1, model_name = "GTRE", estimator = "fiml",
    data = d, individual = "name", keep_objective = TRUE))
  expect_identical(rownames(g$out), c("x1", "x2", "sigr", "sigv", "sigh", "sigu"))
  expect_equal(-g$objective(g$opt$par), as.numeric(logLik(g)))
  expect_equal(unname(fitted(g)), unname(as.numeric(as.matrix(d[, c("x1", "x2")]) %*% g$out[1:2, 1])))
  ## The cost mirror still holds without the intercept.
  d$ny <- -d$y0
  gc <- suppressWarnings(psfm(ny ~ x1 + x2 - 1, model_name = "GTRE", estimator = "fiml",
    data = d, individual = "name", inefdec = FALSE))
  expect_equal(as.numeric(logLik(gc)), as.numeric(logLik(g)), tolerance = 1e-6)
  expect_equal(unname(gc$out[1:2, 1]), unname(-g$out[1:2, 1]), tolerance = 1e-4)
})

test_that("gamma = TRUE warns for the models that do not use it (B11)", {
  d <- .rpc_b()
  expect_warning(psfm(y_ssfe ~ x1 + x2, model_name = "SSFE", data = d,
    individual = "name", gamma = TRUE), "only applies to model_name \"TFE\"")
  expect_no_warning(psfm(y_ssfe ~ x1 + x2, model_name = "SSFE", data = d,
    individual = "name"))
})

test_that("an I() response fits as the same column made by hand (B12)", {
  d <- .rpc_b()
  d$ny_tfe <- -d$y_tfe; d$ny_ssfe <- -d$y_ssfe; d$ny_tre <- -d$y_tre
  cases <- list(
    list("SSFE", I(-y_ssfe) ~ x1 + x2, ny_ssfe ~ x1 + x2),
    list("SSRE", I(-y_ssfe) ~ x1 + x2, ny_ssfe ~ x1 + x2),
    list("TFE_WMLE", I(-y_tfe) ~ x1_w + x2_w, ny_tfe ~ x1_w + x2_w),
    list("TRE", I(-y_tre) ~ x1 + x2, ny_tre ~ x1 + x2))
  for (k in cases) {
    a <- suppressWarnings(psfm(k[[2]], model_name = k[[1]], data = d, individual = "name",
      inefdec = FALSE))
    b <- suppressWarnings(psfm(k[[3]], model_name = k[[1]], data = d, individual = "name",
      inefdec = FALSE))
    expect_equal(a$out, b$out, tolerance = 1e-8, info = k[[1]])
    expect_equal(suppressMessages(efficiency(a)), suppressMessages(efficiency(b)),
      tolerance = 1e-8, info = k[[1]])
    expect_equal(unname(residuals(a)), unname(residuals(b)), tolerance = 1e-8, info = k[[1]])
    ## The user's label is kept for display.
    expect_identical(deparse(a$formula[[2]]), deparse(k[[2]][[2]]), info = k[[1]])
  }
})

test_that("PL80_MVTN takes transformed and factor regressors from the design matrix (B13)", {
  d <- .rpc_b()
  d$ex1 <- exp(d$x1)
  a <- psfm(y_pl_mvtn ~ x1 + x2, model_name = "PL80_MVTN", data = d, individual = "name")
  b <- psfm(y_pl_mvtn ~ log(ex1) + x2, model_name = "PL80_MVTN", data = d, individual = "name")
  expect_equal(unname(b$out), unname(a$out), tolerance = 1e-8)
  expect_identical(rownames(b$out)[5], "log(ex1)")
  d$g <- factor(rep(c("a", "b", "c"), length.out = nrow(d)))
  f <- psfm(y_pl_mvtn ~ x1 + x2 + g, model_name = "PL80_MVTN", data = d, individual = "name")
  expect_true(all(c("gb", "gc") %in% rownames(f$out)))
  expect_true(is.finite(as.numeric(logLik(f))))
})

test_that("SSCRE fits time dummies on a balanced panel (B14)", {
  d <- .rpc_b()
  d$yr <- as.numeric(as.character(d$year))
  cre <- psfm(y_ssfe ~ x1 + x2 + factor(yr), model_name = "SSCRE", data = d,
    individual = "name")
  fe <- psfm(y_ssfe ~ x1 + x2 + factor(yr), model_name = "SSFE", data = d,
    individual = "name")
  ## Mundlak's equivalence still holds; the dummies' means (1/T for every
  ## firm) are left out rather than made collinear with the intercept.
  expect_equal(coef(cre)[c("x1", "x2")], coef(fe)[c("x1", "x2")], tolerance = 1e-6)
  expect_identical(cre$mundlak_terms, c(".mean_x1", ".mean_x2"))
})

test_that("TFE_WMLE refuses a unit observed once, by name (B15)", {
  d <- .rpc_b()
  d$name <- as.numeric(as.character(d$name)); d$year <- as.numeric(as.character(d$year))
  d1 <- d[!(d$name == 3 & d$year > 1), ]
  expect_error(psfm(y_tfe ~ x1_w + x2_w, model_name = "TFE_WMLE", data = d1,
    individual = "name"), "unit 3 has only one usable observation")
})

test_that("zero-padded and other character ids index the panel (C4)", {
  d <- .rpc_b()
  ref <- psfm(y_ssfe ~ x1 + x2, model_name = "SSFE", data = d, individual = "name")
  nm <- as.numeric(as.character(d$name))
  d$name <- sprintf("%03d", nm)
  a <- psfm(y_ssfe ~ x1 + x2, model_name = "SSFE", data = d, individual = "name")
  expect_equal(unname(a$out), unname(ref$out))
  expect_identical(levels(a$data$name)[1:3], c("001", "002", "003"))
  d$name <- paste0("firm", nm)
  b <- psfm(y_ssfe ~ x1 + x2, model_name = "SSFE", data = d, individual = "name")
  expect_equal(unname(b$out), unname(ref$out))
})
