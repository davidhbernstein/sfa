## Issue 187: sfm() with orientation = "input", ln y = f(ln x - eta) + v.

.io_data <- function(n = 300, family = "hn",
                     B = matrix(c(0.05, -0.02, -0.02, 0.04), 2),
                     sd_l = 0.5, seed = 2) {
  set.seed(seed)
  l <- cbind(lx1 = rnorm(n, 1, sd_l), lx2 = rnorm(n, 1, sd_l))
  eta <- if (family == "hn") abs(rnorm(n, 0, 0.4)) else rexp(n, 1 / 0.4)
  f <- function(L) {
    as.numeric(1 + L %*% c(0.5, 0.3) + 0.5 * rowSums((L %*% B) * L))
  }
  data.frame(y = f(l - eta) + rnorm(n, 0, 0.15), l, t = rnorm(n))
}

test_that("orientation = 'input' refuses what it does not cover", {
  d <- .io_data(60)
  io <- function(...) {
    sfm(y ~ lx1 + lx2,
      data = d, orientation = "input", inputs = c("lx1", "lx2"), ...
    )
  }
  expect_error(io(model_name = "NTN"), "covers model_name \"NHN\" and \"NE\"")
  expect_error(
    io(model_name = "NHN", inefdec = FALSE), "production frontiers only"
  )
  expect_error(io(model_name = "NHN", vhet = ~t), "does not support `vhet`")
  expect_error(
    sfm(y ~ lx1 + lx2, data = d, orientation = "input", inputs = "lx3"),
    "must be a term of the formula"
  )
  expect_error(
    sfm(y ~ lx1 + lx2, data = d, orientation = "input"), "`inputs` must name"
  )
  expect_error(
    sfm(y ~ lx1 + lx2 | t,
      data = d, model_name = "NHN", orientation = "input", inputs = "lx1"
    ),
    "one-part formula"
  )
  expect_error(
    sfm(y ~ lx1 + lx2, data = d, frontier = "translog"),
    "with orientation = \"input\""
  )
  expect_error(
    sfm(y ~ lx1 + lx2, data = d, inputs = "lx1"),
    "with orientation = \"input\""
  )
})

test_that("orientation = 'output' is the default fit", {
  d <- .io_data(150)
  a <- suppressWarnings(sfm(y ~ lx1 + lx2, data = d, model_name = "NHN"))
  b <- suppressWarnings(sfm(y ~ lx1 + lx2,
    data = d, model_name = "NHN", orientation = "output"
  ))
  for (k in c("out", "opt", "exp_u_hat", "u_posterior")) {
    expect_identical(a[[k]], b[[k]])
  }
  expect_null(a$orientation)
})

test_that("Cobb-Douglas: the same likelihood, and TE_input = TE_output^(1/r)", {
  d <- .io_data(200, B = matrix(0, 2, 2))
  for (mn in c("NHN", "NE")) {
    fo <- suppressWarnings(sfm(y ~ lx1 + lx2 + t, data = d, model_name = mn))
    fi <- suppressWarnings(sfm(y ~ lx1 + lx2 + t,
      data = d, model_name = mn, orientation = "input",
      inputs = c("lx1", "lx2")
    ))
    r <- sum(coef(fo)[c("lx1", "lx2")])
    expect_identical(as.numeric(logLik(fi)), as.numeric(logLik(fo)))
    expect_identical(coef(fi), coef(fo))
    expect_equal(fi$returns_to_scale, r)
    expect_equal(efficiency(fi, type = "jlms"),
      efficiency(fo, type = "jlms")^(1 / r),
      tolerance = 1e-12
    )
    expect_equal(fi$u_equiv, r * fi$eta_hat, tolerance = 1e-12)
    expect_identical(fi$orientation, "input")
    ## E[exp(-eta) | e] lies between exp(-E[eta | e]) and 1 (Jensen).
    te <- efficiency(fi)
    expect_true(all(te >= efficiency(fi, type = "jlms") - 1e-12 & te <= 1))
  }
  expect_error(
    efficiency(fi, logDepVar = FALSE), "no level-scale output ratio"
  )
})

test_that("the translog quadrature matches integrate()", {
  ns <- asNamespace("sfa")
  set.seed(3)
  for (k in 1:60) {
    mn <- if (k %% 2) "NHN" else "NE"
    sv <- exp(runif(1, log(0.02), log(1)))
    su <- exp(runif(1, log(0.05), log(2)))
    e <- rnorm(4, 0, sqrt(sv^2 + su^2)) - su
    g <- runif(4, 0.3, 1.5)
    psi <- runif(1, -0.3, 0.3)
    a <- ns$.io_quad(mn, e, g, psi, sv, su, 20L)$ll
    b <- ns$.io_logf_integrate(mn, e, g, psi, sv, su)
    expect_lt(max(abs(a - b) / pmax(1, abs(b))), 1e-8)
  }
})

test_that("a translog input-oriented fit runs, scores and reports nodes", {
  skip_on_cran()
  d <- .io_data(300)
  f <- sfm(y ~ lx1 + lx2,
    data = d, model_name = "NHN", orientation = "input",
    frontier = "translog", inputs = c("lx1", "lx2"), keep_objective = TRUE
  )
  expect_identical(names(coef(f)), c(
    "lambda", "sigma", "(Intercept)", "lx1", "lx2", "I(lx1^2)", "I(lx2^2)",
    "lx1:lx2"
  ))
  expect_true(all(is.finite(f$out[, "st_err"])))
  te <- efficiency(f)
  expect_true(all(te > 0 & te < 1))
  expect_true(all(te >= efficiency(f, type = "jlms") - 1e-12))
  expect_lt(f$quadrature$max_error, 1e-6)
  expect_true(all(f$monotone))
  expect_identical(f$frontier, "translog")
  expect_error(efficiency(f, type = "mode"), "no closed-form")
  ## It starts from the output translog's estimates and only improves on them.
  fo <- suppressWarnings(sfm(
    y ~ lx1 + lx2 + I(lx1^2) + I(lx2^2) + lx1:lx2,
    data = d, model_name = "NHN"
  ))
  expect_lte(f$opt$value, f$objective(fo$out[, "par"]))
  expect_equal(-f$objective(f$out[, "par"]), as.numeric(logLik(f)))
})

test_that("a translog that is not monotone in the inputs warns", {
  skip_on_cran()
  d <- .io_data(300, B = matrix(c(-0.6, 0, 0, -0.6), 2), sd_l = 1.2, seed = 4)
  expect_warning(
    sfm(y ~ lx1 + lx2,
      data = d, model_name = "NE", orientation = "input",
      frontier = "translog", inputs = c("lx1", "lx2")
    ),
    "not monotone in the inputs"
  )
})
