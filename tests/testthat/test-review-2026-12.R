## Regressions from the December 2026 review. See NEWS for what each one covers.

rv_data <- function(n = 300) {
  set.seed(1)
  d <- data.frame(x = rnorm(n), z = rnorm(n), f = factor(sample(
    letters[1:3], n,
    TRUE
  )))
  d$u <- abs(rnorm(n)) * exp(0.4 * d$z)
  d$y <- 1 + 0.5 * d$x + c(0, 1, 2)[d$f] + rnorm(n, 0, 0.3) - d$u
  d$px <- exp(d$x)
  d
}

test_that(paste0(
  "predict() on newdata uses the estimation sample's levels ",
  "and constants"
), {
  d <- rv_data()
  m <- sfm(y ~ x + f, d, model_name = "NHN")
  nd <- d[d$f != "a", ]
  nd$f <- factor(as.character(nd$f))
  expect_equal(predict(m, newdata = nd), predict(m)[d$f != "a"])
  m2 <- sfm(y ~ poly(x, 2) + scale(z), d, model_name = "NHN")
  expect_equal(predict(m2, newdata = d[1:20, ]), predict(m2)[1:20])
})

test_that("a regressor named like a scale parameter is not mistaken for it", {
  d <- rv_data()
  base <- suppressWarnings(sfm(y ~ x, d, model_name = "NHN"))
  for (nm in c("lambda", "sigma")) {
    d2 <- setNames(d, sub("^x$", nm, names(d)))
    m <- suppressWarnings(sfm(reformulate(nm, "y"), d2, model_name = "NHN"))
    expect_equal(fitted(m), fitted(base), tolerance = 1e-6)
  }
  expect_identical(sfa:::.frontier_index(
    c("(Intercept)", "gamma"),
    c("(Intercept)", "gamma", "sigmaSq", "gamma")
  ), c(`(Intercept)` = 1L, gamma = 2L))
  expect_identical(unname(sfa:::.frontier_index("sigma", c(
    "lambda", "sigma",
    "sigma"
  ))), 3L)
})

test_that("offset() is refused", {
  d <- rv_data()
  expect_error(sfm(y ~ x + offset(z), d, model_name = "NHN"), "offset")
  expect_error(ivsfm(y ~ x + offset(z), ~x, ~px, d), "offset")
})

test_that("missing values in transformed terms drop the same rows everywhere", {
  d <- rv_data()
  d$px[7] <- NA
  d$z[250] <- NA
  a <- sfm(y ~ log(px) | I(z * 1), d, model_name = "NHN_Z")
  b <- sfm(y ~ log(px) | I(z * 1), d[-c(7, 250), ], model_name = "NHN_Z")
  expect_equal(nobs(a), 298L)
  expect_equal(coef(a), coef(b))
})

test_that("selsfm() and ivsfm() do not read row names as positions", {
  skip_on_cran()
  set.seed(2)
  n <- 400
  w <- rnorm(n)
  e <- rnorm(n)
  z <- rnorm(n)
  d <- data.frame(w, z, x = w + 0.5 * e + rnorm(n))
  d$y <- 1 + 0.5 * d$x + 0.3 * e + rnorm(n, 0, 0.3) - abs(rnorm(n))
  d$s <- as.integer(0.5 + z + rnorm(n) > 0)
  D <- d[sample(n), ]
  P <- D
  rownames(P) <- NULL
  expect_equal(
    coef(ivsfm(y ~ x, ~x, ~w, D, model_name = "C2SLS")),
    coef(ivsfm(y ~ x, ~x, ~w, d, model_name = "C2SLS"))
  )
  s1 <- suppressWarnings(selsfm(s ~ z, y ~ x, D))
  expect_equal(coef(s1), coef(suppressWarnings(selsfm(s ~ z, y ~ x, P))))
  expect_length(fitted(s1), nobs(s1))
  ## Instruments enter as written.
  expect_equal(
    coef(ivsfm(y ~ x, ~x, ~ I(w^3), d, model_name = "C2SLS")),
    coef(ivsfm(y ~ x, ~x, ~w3, transform(d, w3 = w^3), model_name = "C2SLS"))
  )
  ## The KTS scales are estimated as logs; vcov() is on the reported scale.
  k <- suppressWarnings(selsfm(s ~ z, y ~ w, d, model_name = "kts"))
  ok <- is.finite(k$std.errors)
  expect_equal(sqrt(diag(suppressWarnings(vcov(k))))[ok], k$std.errors[ok],
    tolerance = 1e-6
  )
})

test_that(paste0(
  "shapehet scores use the observation's shape and the ",
  "frontier slopes alone"
), {
  skip_on_cran()
  set.seed(5)
  n <- 300
  x <- rnorm(n)
  k <- rnorm(n)
  z <- rnorm(n)
  d <- data.frame(x, k, z,
    y = 1 + 0.5 * x + 0.5 * k + rnorm(n, 0, 0.2) - rgamma(n, 2 * exp(0.4 * z),
      scale = 0.3
    )
  )
  expect_no_warning(
    f <- withCallingHandlers(
      sfm(y ~ x + k, d,
        model_name = "NG",
        shapehet = ~z
      ),
      warning = function(w) {
        if (!grepl(
          "recycled|multiple",
          conditionMessage(w)
        )) {
          invokeRestart("muffleWarning")
        }
      }
    )
  )
  p <- coef(f)
  e <- d$y - p[["(Intercept)"]] - p[["x"]] * x - p[["k"]] * k
  mu <- p[["mu"]] * exp(p[["shape.z"]] * z)
  i <- 1:5
  ref <- vapply(i, function(j) {
    g <- function(u, a) {
      exp(a * u + dgamma(u, mu[j], scale = p[["sigu"]], log = TRUE) +
        dnorm(e[j] + u, 0, p[["sigv"]], log = TRUE) - 0)
    }
    hi <- max(-e[j], 0) + 12 * p[["sigv"]] + 5
    q <- function(a) {
      integrate(g, 0, hi,
        a = a, rel.tol = 1e-9,
        subdivisions = 2000L
      )$value
    }
    q(-1) / q(0)
  }, numeric(1))
  expect_equal(efficiency(f)[i], ref, tolerance = 1e-4)
})

test_that("sfm() refuses weights it would ignore", {
  d <- rv_data()
  for (e in c("cols", "cmle")) {
    expect_error(
      sfm(y ~ x, d, model_name = "NHN", estimator = e, weights = rep(1, 300)),
      "not implemented"
    )
  }
})

test_that("determinant fits return per-observation likelihoods", {
  d <- rv_data()
  h <- sfm(y ~ x + f, d, model_name = "NHN", uhet = ~z, keep_objective = TRUE)
  expect_equal(
    sum(h$objective(h$opt$par, per_obs = TRUE)),
    as.numeric(logLik(h))
  )
  expect_true(all(is.finite(vcov(h, type = "bhhh"))))
})

test_that("moment_range() reads a cost fit's residuals with their own sign", {
  set.seed(9)
  d <- data.frame(x = rnorm(800))
  d$y <- 1 + 0.5 * d$x + rnorm(800, 0, 0.2) + rexp(800)
  r <- moment_range(sfm(y ~ x, d, model_name = "NE", inefdec = FALSE))
  expect_gt(attr(r, "skewness"), 0)
  expect_false(any(grepl("type I ", r$verdict)))
})

test_that("meanefficiency() integrates a concentrated density", {
  f <- structure(list(
    model_name = "NLN",
    out = cbind(par = c(sigv = 1, sigu = 0.02, mu = -6))
  ), class = "sfareg")
  expect_equal(meanefficiency(f)$mean_efficiency, exp(-exp(-6)),
    tolerance = 1e-5
  )
})

test_that("gof_test() and uhet_test() use the fit's own rows and data", {
  d <- rv_data()
  d$x[3] <- NA
  m <- sfm(y ~ x + f, d, model_name = "NHN", keep_objective = TRUE)
  expect_true(all(is.finite(gof_test(m, B = 5, seed = 1)$p.value)))
  g <- function() {
    D <- rv_data()
    sfm(y ~ x + f, D, model_name = "NHN", keep_objective = TRUE)
  }
  expect_true(all(is.finite(uhet_test(g(), ~z)$p.value)))
})

test_that("include.scales = FALSE keeps a regressor called k", {
  skip_if_not_installed("texreg")
  d <- transform(rv_data(), k = x)
  m <- sfm(y ~ k + f, d, model_name = "NHN")
  expect_true("k" %in% texreg::extract(m, include.scales = FALSE)@coef.names)
})

test_that(paste0(
  "panel fits: gamma scores, names, intercepts, balance ",
  "check, empty units"
), {
  skip_on_cran()
  set.seed(3)
  N <- 60
  Tt <- 6
  n <- N * Tt
  d <- data.frame(id = rep(1:N, each = Tt), t = rep(1:Tt, N), x = rnorm(n))
  d$y <- 5 + 0.5 * d$x + rep(rnorm(N, 0, 0.4), each = Tt) + rnorm(
    n, 0,
    0.5
  ) - abs(rnorm(n))
  q <- function(e) suppressMessages(suppressWarnings(e))
  b <- q(psfm(y ~ x, d,
    model_name = "TFE_WMLE", individual = "id",
    gamma = TRUE
  ))
  ## Scores at b's OWN parameters, with gamma turned into lambda.
  g <- coef(b)[["gamma"]]
  sg <- coef(b)[["sig"]]
  su <- sqrt(g) * sg
  sv <- sqrt(1 - g) * sg
  ## The firm intercept carries its own E[u], so rebuild it from the firm means.
  r <- b$data$y - coef(b)[["x"]] * b$data$x
  eps <- as.numeric(r) - ave(
    as.numeric(r),
    as.character(b$data$id)
  ) - sqrt(2 / pi) * su
  expect_equal(efficiency(b),
    sfa:::.te_battese_coelli(-eps * su^2 / sg^2, su * sv / sg),
    tolerance = 1e-8
  )
  for (m in c("CSS", "LS", "KSS")) {
    expect_named(coef(q(psfm(y ~ x, d,
      model_name = m, individual = "id",
      time = "t"
    ))), "x")
  }
  d$z <- rnorm(n)
  tz <- q(psfm(y ~ x | z, d, model_name = "TRE_Z", individual = "id"))
  expect_gt(mean(fitted(tz)), 4)
  e <- d
  e$y[1:Tt] <- NA
  expect_equal(
    nobs(q(psfm(y ~ x, e, model_name = "TRE", individual = "id"))),
    n - Tt
  )
  expect_message(suppressWarnings(
    psfm(y ~ x, d[sample(n), ],
      model_name = "CSS", individual = "id",
      time = "t"
    )
  ), "sorted")
})

test_that("TTNLS has no log-likelihood", {
  d <- rv_data()
  m <- suppressWarnings(ttsfm(y ~ x, "TTNLS", d))
  expect_warning(ll <- logLik(m), "least squares")
  expect_true(is.na(ll))
  expect_output(suppressWarnings(print(m)), "sum of squares")
})

test_that("a transformed or factor third segment is built", {
  skip_on_cran()
  d <- rv_data()
  a <- suppressWarnings(ttsfm(y ~ x | 1 | log(px), "TTNE", d,
    optHessian = FALSE
  ))
  expect_true("Zw.log(px)" %in% names(coef(a)))
  b <- suppressWarnings(ttsfm(y ~ x | 1 | f, "TTNE", d, optHessian = FALSE))
  expect_true(all(c("Zw.fb", "Zw.fc") %in% names(coef(b))))
})

test_that("a factor level seen only in dropped rows is not in the design", {
  d <- rv_data()
  d$f <- factor(c("q", as.character(d$f[-1])))
  d$z[1] <- NA
  m <- suppressWarnings(sfm(y ~ x + f | z, d, model_name = "NHN_Z"))
  expect_false("fq" %in% names(coef(m)))
  expect_equal(nobs(m), 299L)
})

test_that("refitting tools use the data on the fit", {
  skip_on_cran()
  g <- function() {
    D <- rv_data()
    sfm(as.formula("y ~ x + f", env = globalenv()), D, model_name = "NHN")
  }
  expect_true(is.finite(hscore_select(g(), coarse = 0.3, fine = 0.3)$c))
  h <- function() {
    D <- rv_data()
    D$s <- as.integer(D$z > -0.5)
    selsfm(s ~ x, y ~ x, D, Nsim = 200)
  }
  expect_equal(attr(
    suppressWarnings(simulation_se(h(), K = 2, quiet = TRUE)),
    "n_refits"
  ), 2L)
})

rv_panel <- function(N = 30, n_t = 4, seed = 1) {
  set.seed(seed)
  d <- data.frame(id = rep(seq_len(N), each = n_t), tt = rep(seq_len(n_t), N))
  d$x <- rnorm(N * n_t)
  d$z <- runif(N * n_t, 0.5, 2)
  d$y <- 1 + 0.5 * d$x + rnorm(N * n_t, 0, 0.2) - abs(rnorm(
    N * n_t, 0,
    0.3 * d$z
  )) +
    rep(rnorm(N, 0, 0.2), each = n_t)
  d
}

test_that(paste0(
  "GTRE_Z uses a lone variance covariate written without an ",
  "intercept"
), {
  skip_on_cran()
  d <- rv_panel()
  fit <- function(zz) {
    d$zz <- zz
    suppressWarnings(psfm(y ~ x | -1 + zz | 1,
      model_name = "GTRE_Z", data = d,
      individual = "id", halton_num = 10, rand.gtre = 1, maxit.bobyqa = 50,
      maxit.psoptim = 1, maxit.optim = 5, optHessian = FALSE
    ))
  }
  a <- fit(d$z)
  b <- fit(d$z^3)
  expect_false(isTRUE(all.equal(as.numeric(logLik(a)), as.numeric(logLik(b)))))
  nm <- rownames(a$out)
  expect_false(anyDuplicated(nm) > 0)
  expect_true(all(c("(Intercept x)", "zz", "(Intercept h)") %in% nm))
  expect_false(is.null(a$z_spec))
})

test_that(paste0(
  "GTRE's default estimator falls back to sml when NA rows ",
  "unbalance the panel"
), {
  skip_on_cran()
  d <- rv_panel()
  d$x[5] <- NA
  w <- character(0)
  m <- withCallingHandlers(
    psfm(y ~ x,
      model_name = "GTRE", data = d, individual = "id",
      halton_num = 10, maxit.bobyqa = 50, maxit.psoptim = 1, maxit.optim = 5,
      optHessian = FALSE
    ),
    warning = function(cw) {
      w <<- c(w, conditionMessage(cw))
      invokeRestart("muffleWarning")
    }
  )
  expect_identical(m$model_name, "GTRE")
  expect_true(any(grepl("Falling back", w)))
})

test_that(paste0(
  "collinear_action = \"warn_drop\" keeps the variance ",
  "segment and the frontier's -1"
), {
  skip_on_cran()
  d <- rv_panel(N = 40)
  e <- rnorm(nrow(d))
  d$x2 <- d$x + e - ave(e, d$id)
  m <- suppressWarnings(psfm(y ~ x + x2 | z,
    model_name = "TRE_Z", data = d,
    individual = "id", collinear_action = "warn_drop", maxit.psoptim = 1,
    maxit.optim = 20
  ))
  expect_true("z" %in% rownames(m$out))
  expect_false("x2" %in% rownames(m$out))
  f <- function() {
    suppressWarnings(psfm(y ~ -1 + x + x2 | z,
      model_name = "TRE_Z",
      data = d, individual = "id", collinear_action = "warn_drop",
      maxit.psoptim = 1, maxit.optim = 20
    ))
  }
  expect_false(any(grepl("Intercept x", rownames(f()$out))))
})
