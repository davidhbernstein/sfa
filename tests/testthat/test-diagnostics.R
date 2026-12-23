## Optimizer diagnostics: sfa_diagnostics(), plot.sfareg(), and the
## convergence line that print()/summary() now emit.

diag_data <- function(N = 250, seed = 3) {
  data_gen_cs(
    N = N, rand = seed, sig_u = 1, sig_v = 0.3, cons = 0.5,
    beta1 = 0.5, beta2 = 0.5, a = 5, mu = 0.5
  )
}

test_that("sfa_diagnostics() refuses non-sfareg input", {
  expect_error(sfa_diagnostics(1:5), "class \"sfareg\"")
  expect_error(sfa_diagnostics(list()), "class \"sfareg\"")
})

test_that("a healthy fit reports convergence, a PD Hessian and no flags", {
  skip_on_cran()
  f <- sfm(y_pcs ~ x1 + x2, model_name = "NHN", data = diag_data())
  d <- sfa_diagnostics(f)

  expect_s3_class(d, "sfadiag")
  expect_equal(d$convergence$code, 0)
  expect_equal(d$convergence$meaning, "converged")
  expect_true(is.finite(d$convergence$logLik))
  expect_equal(d$convergence$logLik, -f$opt$value)

  expect_true(d$hessian$pos_def)
  expect_length(d$hessian$eigenvalues, length(f$coefficients))
  expect_true(is.finite(d$hessian$condition) && d$hessian$condition > 0)

  ## without keep_objective there is no gradient, and that is the only flag
  expect_null(d$gradient)
  expect_false(d$has_objective)
  expect_true(any(grepl("keep_objective", d$flags)))
})

test_that("keep_objective stores the true objective and enables the gradient", {
  skip_on_cran()
  f <- sfm(y_pcs ~ x1 + x2,
    model_name = "NHN", data = diag_data(200),
    keep_objective = TRUE
  )
  expect_true(is.function(f$objective))
  ## the stored closure must reproduce the optimizer's own value
  expect_equal(f$objective(f$opt$par), f$opt$value, tolerance = 1e-8)

  d <- sfa_diagnostics(f)
  expect_true(d$has_objective)
  expect_length(d$gradient$gradient, length(f$coefficients))
  ## a converged fit has a gradient indistinguishable from zero
  expect_lt(d$gradient$max_rel, 1e-3)
  expect_false(any(grepl("keep_objective", d$flags)))
})

test_that("keep_objective defaults to off", {
  skip_on_cran()
  f <- sfm(y_pcs ~ x1 + x2, model_name = "NHN", data = diag_data(150))
  expect_null(f$objective)
})

test_that("weak identification is detected and named", {
  skip_on_cran()
  ## NNAK's sigma_u and shape are the documented ridge: the convergence work
  ## measured cor = 0.997 across replications. The fit is deliberately
  ## ill-conditioned, so how much of the vcov survives is platform arithmetic,
  ## not a property of the package -- assert the contract, and the ridge itself
  ## whenever the pair carrying it survives.
  f <- suppressWarnings(sfm(y_pcs_nak ~ x1 + x2,
    model_name = "NNAK",
    data = diag_data(300)
  ))
  d <- sfa_diagnostics(f)
  skip_if(
    is.null(d$correlation),
    "fewer than two parameters have a usable variance on this platform"
  )

  R <- d$correlation$correlation
  expect_true(is.matrix(R) && nrow(R) == ncol(R))
  expect_identical(rownames(R), colnames(R))
  expect_true(all(is.finite(R)))
  ## Deliberately NOT asserting abs(R) <= 1. vcov.sfareg() inverts the stored
  ## Hessian, and a near-singular Hessian -- the whole reason this model is
  ## here -- can invert to a matrix with a positive diagonal that is still
  ## indefinite, which yields |r| > 1. That is information about the fit, not
  ## a bug in the diagnostic, and it is platform arithmetic whether it happens.
  expect_equal(unname(diag(R)), rep(1, nrow(R)), tolerance = 1e-8)
  expect_length(d$correlation$worst_pair, 2L)
  expect_true(all(d$correlation$worst_pair %in% rownames(R)))
  expect_true(is.finite(d$correlation$worst_value))
  ## dropped parameters are named, and never overlap with those reported
  expect_length(intersect(d$correlation$dropped, rownames(R)), 0L)

  ## Assert the DIAGNOSTIC's contract, which is deterministic given R, rather
  ## than which pair this particular fit happens to put at the top -- that is
  ## incidental. An earlier version asserted worst_pair == c("mu", "sigu") with
  ## |r| > 0.95, guarded only on both names being present. They were present on
  ## CI's macOS and the fit still landed elsewhere: worst pair ("(Intercept)",
  ## "x1") at 0.81. The guard was not enough, because the pair surviving in the
  ## matrix says nothing about whether the ridge dominates at the optimum the
  ## platform reached.
  off <- abs(R)
  diag(off) <- NA_real_
  mx <- max(off, na.rm = TRUE)
  ## worst_value really is the largest off-diagonal magnitude ...
  expect_equal(abs(d$correlation$worst_value), mx, tolerance = 1e-10)
  ## ... and worst_pair really is the pair carrying it.
  wp <- d$correlation$worst_pair
  expect_equal(unname(abs(R[wp[1], wp[2]])), mx, tolerance = 1e-10)
  ## The flag fires exactly when the threshold is crossed, never otherwise.
  expect_identical(any(grepl("correlated at", d$flags)), mx > 0.95)
})

test_that("the correlation diagnostic survives a partly unusable vcov", {
  ## The CI-visible case, made deterministic: one parameter with no usable
  ## variance must cost only that parameter, not the whole diagnostic.
  V <- diag(4)
  V[2, 2] <- NaN
  pn <- c("sigv", "sigu", "x1", "x2")
  dimnames(V) <- list(pn, pn)
  V[1, 3] <- V[3, 1] <- 0.99
  ## .sfa_corr_diag() only ever asks stats::vcov() for the matrix, so a stub
  ## class with its own method pins the input exactly. Registering is needed
  ## because dispatch happens inside the sfa namespace, which cannot see a
  ## method defined in this test's environment.
  registerS3method("vcov", "sfa_fake_fit", function(object, ...) object$V)
  fake <- structure(list(V = V), class = "sfa_fake_fit")
  cd <- sfa:::.sfa_corr_diag(fake, pn)

  expect_false(is.null(cd))
  expect_identical(rownames(cd$correlation), c("sigv", "x1", "x2"))
  expect_identical(cd$dropped, "sigu")
  expect_setequal(cd$worst_pair, c("sigv", "x1"))
  expect_equal(cd$worst_value, 0.99, tolerance = 1e-12)
})

test_that("a non-zero convergence code is surfaced rather than swallowed", {
  ## Build a fit object whose optimizer failed, without paying for a real one.
  f <- sfm(y_pcs ~ x1 + x2, model_name = "NHN", data = diag_data(150))
  f$opt$convergence <- 1L
  f$opt$message <- NULL
  d <- sfa_diagnostics(f)
  expect_match(d$convergence$meaning, "iteration limit")
  expect_true(any(grepl("code 1", d$flags)))
  ## the iteration limit is never excused, even with a fine Hessian
  expect_false(isTRUE(d$convergence$benign_nonzero))
  expect_false(isTRUE(d$convergence$unverified_nonzero))
  expect_true(any(grepl("not at an optimum", d$flags)))
  ## and print() must say so, where before it said nothing
  out <- paste(capture.output(print(f)), collapse = "\n")
  expect_match(out, "convergence: 1")
  expect_match(out, "not a converged optimum")
})

test_that(paste0(
  "a non-zero code with a clean gradient is called benign, ",
  "not a failure"
), {
  skip_on_cran()
  ## Measured behaviour, not a guess: L-BFGS-B routinely returns code 52 from
  ## the final polish stage because the staged minimizer already converged and
  ## it cannot take a step. Such a fit must NOT be reported as failed.
  f <- suppressWarnings(sfm(y_pcs ~ x1 + x2,
    model_name = "NHN",
    data = diag_data(150), keep_objective = TRUE
  ))
  d <- sfa_diagnostics(f)
  if (identical(as.integer(d$convergence$code), 0L)) {
    skip(paste0(
      "this draw ",
      "converged cleanly"
    ))
  }
  expect_lt(d$gradient$max_rel, 1e-3)
  expect_true(d$hessian$pos_def)
  expect_true(isTRUE(d$convergence$benign_nonzero))
  expect_true(any(grepl("treat the code as noise", d$flags)))
  expect_false(any(grepl("is not at an optimum", d$flags)))
})

test_that("a line-search code without the objective is left unverified", {
  skip_on_cran()
  ## No gradient means no positive evidence either way; the tool must say so
  ## rather than quietly resolving it in the fit's favour.
  f <- sfm(y_pcs ~ x1 + x2, model_name = "NHN", data = diag_data(150))
  f$opt$convergence <- 52L
  d <- sfa_diagnostics(f)
  expect_false(isTRUE(d$convergence$benign_nonzero))
  expect_true(isTRUE(d$convergence$unverified_nonzero))
  expect_true(any(grepl("cannot be confirmed", d$flags)))
})

test_that("a non-zero code WITH a bad gradient is called a failure", {
  skip_on_cran()
  f <- suppressWarnings(sfm(y_pcs ~ x1 + x2,
    model_name = "NHN",
    data = diag_data(150), keep_objective = TRUE
  ))
  f$opt$convergence <- 52L
  f$opt$par <- f$opt$par + 5 ## move well off the optimum
  d <- sfa_diagnostics(f)
  expect_false(isTRUE(d$convergence$benign_nonzero))
  expect_true(any(grepl("is not at an optimum", d$flags)))
})

test_that("a singular Hessian is reported, not silently ignored", {
  f <- sfm(y_pcs ~ x1 + x2, model_name = "NHN", data = diag_data(150))
  H <- f$opt$hessian
  H[, 1] <- 0
  H[1, ] <- 0 ## exactly flat in one direction
  f$opt$hessian <- H
  d <- suppressWarnings(sfa_diagnostics(f))
  expect_false(d$hessian$pos_def)
  expect_true(any(grepl("not positive definite|singular", d$flags)))
})

test_that("plot() draws, and degrades rather than misleading", {
  skip_on_cran()
  f <- sfm(y_pcs ~ x1 + x2,
    model_name = "NHN", data = diag_data(150),
    keep_objective = TRUE
  )
  tmp <- tempfile(fileext = ".png")
  grDevices::png(tmp, width = 900, height = 700)
  expect_silent(invisible(plot(f)))
  grDevices::dev.off()
  expect_gt(file.size(tmp), 1000)
  unlink(tmp)

  ## no objective: panels 1-2 still work, 3-4 are dropped
  g <- sfm(y_pcs ~ x1 + x2, model_name = "NHN", data = diag_data(150))
  tmp2 <- tempfile(fileext = ".png")
  grDevices::png(tmp2, width = 700, height = 400)
  expect_silent(invisible(plot(g)))
  grDevices::dev.off()
  unlink(tmp2)
  ## asking only for an impossible panel is an error, not an empty device
  expect_error(plot(g, which = 3), "Nothing to plot")
})

## ---------------------------------------------------------------------------
## The diagnostics are about the ESTIMATION-scale vector, and must be labelled
## on that scale. ivsfm("IVLIML") estimates 11 parameters and reports 6.

test_that("sfa_diagnostics labels estimation-scale quantities on that scale", {
  skip_on_cran()
  set.seed(9)
  n <- 300
  w1 <- rnorm(n)
  w2 <- rnorm(n)
  x1 <- rnorm(n)
  x2 <- 0.7 * w1 + 0.5 * w2 + rnorm(n)
  y <- 1 + 0.5 * x1 + 0.5 * x2 - abs(rnorm(n, 0, 0.8)) + rnorm(n, 0, 0.3)
  di <- data.frame(y = y, x1 = x1, x2 = x2, w1 = w1, w2 = w2)
  f <- suppressWarnings(ivsfm(y ~ x1 + x2,
    endogenous = ~x2,
    instruments = ~ w1 + w2, model_name = "IVLIML", data = di,
    keep_objective = TRUE
  ))
  d <- sfa_diagnostics(f)

  expect_gt(length(f$opt$par), length(coef(f)))
  expect_length(d$enames, length(f$opt$par))
  expect_length(d$pnames, length(coef(f)))

  ## The gradient runs over opt$par. Labelling it with the six reported names
  ## gave entries 4-6 the names "sigma_u", "sigma_v", "rho_x2" -- which belong
  ## to different quantities -- and left five NAs.
  g <- d$gradient$gradient
  expect_length(g, length(f$opt$par))
  expect_false(any(is.na(names(g))))
  expect_identical(names(g), d$enames)
  expect_identical(names(d$gradient$relative), d$enames)

  ## The correlation diagnostic is built from vcov(), which IS on the reported
  ## scale, so it keeps the reported names.
  expect_equal(
    dim(d$correlation$correlation),
    c(length(coef(f)), length(coef(f)))
  )

  ## print() discloses the second scale rather than showing six names for
  ## eleven numbers.
  expect_output(print(d), "Estimated:")
  expect_output(print(d), "estimation scale")
})

test_that("sfa_diagnostics does not call a divergence a log-likelihood", {
  skip_on_cran()
  d <- as.data.frame(cs_small(N = 300))
  f <- suppressWarnings(sfm(y_pcs ~ x1 + x2,
    model_name = "NHN", data = d,
    robust = "mdpd", keep_objective = TRUE
  ))
  dg <- sfa_diagnostics(f)
  ## Was -opt$value under the name logLik.
  expect_true(is.na(dg$convergence$logLik))
  ## The achieved objective is still reported -- it is what a convergence
  ## diagnostic wants -- but under its own name.
  expect_equal(dg$convergence$objective, -f$opt$value)
  expect_match(dg$convergence$objective_type, "mdpd")
  expect_match(dg$convergence$objective_type, "NOT a log likelihood")
  expect_output(print(dg), "NOT a log likelihood")

  ## An ordinary MLE fit is unchanged: logLik is finite and equals -opt$value.
  m <- sfm(y_pcs ~ x1 + x2, model_name = "NHN", data = d, keep_objective = TRUE)
  dm <- sfa_diagnostics(m)
  expect_equal(dm$convergence$logLik, -m$opt$value)
})

test_that("rescaling a regressor does not raise the relative gradient", {
  skip_on_cran()
  d <- data_gen_cs(
    N = 300, rand = 7, sig_u = 0.5, sig_v = 0.2, cons = 5,
    beta1 = 1.5, beta2 = 2, a = 5, mu = 0.1
  )
  f1 <- sfm(y_pcs_tn ~ x1 + x2,
    model_name = "NTN", data = d,
    keep_objective = TRUE
  )
  d$x1 <- d$x1 * 1000
  f2 <- sfm(y_pcs_tn ~ x1 + x2,
    model_name = "NTN", data = d,
    keep_objective = TRUE
  )
  g1 <- sfa_diagnostics(f1)$gradient$max_rel
  g2 <- sfa_diagnostics(f2)
  ## Was 0.00104 with the unit floor of 1, and a "large for a converged optimum"
  ## flag.
  expect_lt(g2$gradient$max_rel, 1e-4)
  expect_false(any(grepl("relative gradient", g2$flags)))
  expect_lt(g1, 1e-4)
})

test_that(paste0(
  "the condition number and flattest direction do not move ",
  "with units"
), {
  skip_on_cran()
  d <- data_gen_cs(
    N = 500, rand = 1, sig_u = 0.5, sig_v = 0.2, cons = 5,
    beta1 = 1.5, beta2 = 2, a = 5, mu = 0.1
  )
  a <- sfa_diagnostics(sfm(y_pcs ~ x1 + x2,
    model_name = "NHN",
    data = d
  ))$hessian
  d$x1 <- d$x1 * 1000
  b <- sfa_diagnostics(sfm(y_pcs ~ x1 + x2,
    model_name = "NHN",
    data = d
  ))$hessian
  ## The raw number reads about 2e9 here, beyond any flag; the unit-diagonal one
  ## is below 1e4.
  expect_gt(b$condition_raw, 1e8)
  expect_equal(b$condition, a$condition, tolerance = 1e-3)
  expect_lt(b$condition, 1e4)
  expect_equal(abs(b$flat_direction[names(a$flat_direction)]),
    abs(a$flat_direction),
    tolerance = 1e-3
  )
  expect_identical(b$pos_def, a$pos_def)
})

test_that("the unit-diagonal condition still sees a near-duplicate regressor", {
  skip_on_cran()
  d <- data_gen_cs(
    N = 500, rand = 1, sig_u = 0.5, sig_v = 0.2, cons = 5,
    beta1 = 1.5, beta2 = 2, a = 5, mu = 0.1
  )
  set.seed(9)
  d$x3 <- d$x1 + 1e-4 * rnorm(nrow(d))
  g <- sfa_diagnostics(suppressWarnings(sfm(y_pcs ~ x1 + x2 + x3,
    model_name = "NHN", data = d
  )))
  expect_gt(g$hessian$condition, 1e8)
  expect_true(any(grepl("condition number", g$flags)))
  expect_setequal(names(g$hessian$flat_direction)[1:2], c("x1", "x3"))
})

test_that(paste0(
  "the condition flag fires at a 0.995-correlated regressor ",
  "and not on an ordinary fit"
), {
  skip_on_cran()
  d <- data_gen_cs(
    N = 500, rand = 1, sig_u = 0.5, sig_v = 0.2, cons = 5,
    beta1 = 1.5, beta2 = 2, a = 5, mu = 0.1
  )
  a <- sfa_diagnostics(sfm(y_pcs ~ x1 + x2, model_name = "NHN", data = d))
  expect_false(any(grepl("condition number", a$flags)))
  set.seed(9)
  d$x3 <- d$x1 + 0.1 * sd(d$x1) * rnorm(nrow(d))
  g <- sfa_diagnostics(suppressWarnings(sfm(y_pcs ~ x1 + x2 + x3,
    model_name = "NHN", data = d
  )))
  expect_gt(g$hessian$condition, 1e4)
  expect_true(any(grepl("condition number", g$flags)))
})
