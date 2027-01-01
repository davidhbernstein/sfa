## copsfm(udist = "tnormal") and copsfm(udist = "gamma") (#186).

.cm_shapes <- list(
  list("tnormal", 0.8, 1), list("tnormal", 0.5, -2),
  list("gamma", 0.5, 2), list("gamma", 1.2, 0.3)
)

.cm_data <- function(n = 120, seed = 1) {
  set.seed(seed)
  x <- rnorm(n)
  u <- rgamma(n, 2, scale = 0.5)
  v <- rnorm(n, 0, 0.3)
  data.frame(x = x, y = 1 + 0.5 * x + v - u, cost = 1 + 0.5 * x + v + u)
}

test_that("each marginal's density, tails, quantiles and moments agree", {
  for (z in .cm_shapes) {
    ud <- z[[1]]
    su <- z[[2]]
    au <- z[[3]]
    f <- function(g) {
      integrate(function(s) {
        u <- exp(s)
        g(u) * u * exp(sfa:::.cop_u_ld(u, su, ud, au))
      }, -120, 5, rel.tol = 1e-10, subdivisions = 1000)$value
    }
    expect_equal(f(function(u) 1), 1, tolerance = 1e-8, info = ud)
    u <- c(1e-9, 1e-3, 0.1, 1, 3)
    pq <- sfa:::.cop_u_pq(u, su, ud, au)
    expect_equal(pq$p + pq$q, rep(1, 5))
    for (i in seq_along(u)) {
      p <- integrate(
        function(s) {
          exp(s + sfa:::.cop_u_ld(exp(s), su, ud, au))
        }, log(u[i]) - 100, log(u[i]),
        rel.tol = 1e-10, abs.tol = 0,
        subdivisions = 1000
      )$value
      expect_equal(pq$p[i] / p, 1, tolerance = 1e-7, info = paste(ud, u[i]))
    }
    a <- c(0.05, 0.5, 0.95)
    expect_equal(sfa:::.cop_u_p(sfa:::.sd_qu(a, su, ud, au), su, ud, au), a)
    lev <- sfa:::.cop_u_at_lev(su, ud, au)
    expect_true(all(diff(lev) > 0) && all(lev > 0))
    m <- sfa:::.sd_u_moments(su, ud, au)
    mu <- f(identity)
    expect_equal(
      c(m$mean, m$var, m$m3),
      c(mu, f(function(u) (u - mu)^2), f(function(u) (u - mu)^3)),
      tolerance = 1e-6
    )
  }
})

test_that("the integral over u matches a fine fixed grid on log u", {
  gl <- sfa:::.gauss_legendre_01(16L)
  fine <- function(e, su, ud, cop, cp, au) {
    br <- seq(log(1e-14 * su) / min(1, if (ud == "gamma") au else 1),
      log(40 * su + abs(e) + 4),
      length.out = 4000
    )
    s <- as.numeric(outer(diff(br), gl$nodes) + br[-4000])
    w <- as.numeric(outer(diff(br), gl$weights))
    log(sum(w * exp(s + sfa:::.cop_node_ld(
      exp(s), rep(e, length(s)), 1, su, 0.3, 1, ud, "normal", cop, cp,
      au = au
    ))))
  }
  e <- c(-3, -1, 0, 0.5)
  for (z in .cm_shapes) {
    for (cop in c("independent", "gaussian", "clayton", "frank")) {
      cp <- switch(cop,
        gaussian = 0.5,
        clayton = 1.5,
        frank = -4,
        NA
      )
      got <- sfa:::.cop_log_dens(
        e, 1, z[[2]], 0.3, 1, z[[1]], "normal", cop, cp,
        au = z[[3]]
      )
      want <- vapply(e, fine, 0,
        su = z[[2]], ud = z[[1]], cop = cop, cp = cp, au = z[[3]]
      )
      expect_equal(unname(got), want,
        tolerance = 1e-7, info = paste(z[[1]], cop)
      )
    }
  }
})

test_that("mu = 0 is the half-normal and a gamma shape of 1 the exponential", {
  e <- seq(-3, 1, 0.5)
  for (cop in c("independent", "frank")) {
    dens <- function(ud, au = NULL) {
      sfa:::.cop_log_dens(e, 1, 0.7, 0.3, 1, ud, "normal", cop, 3, au = au)
    }
    expect_equal(dens("tnormal", 0), dens("hnormal"), tolerance = 1e-9)
    expect_equal(dens("gamma", 1), dens("exponential"), tolerance = 1e-9)
  }
})

test_that("a fit reports the shape and scores from its own posterior", {
  skip_on_cran()
  d <- .cm_data()
  for (ud in c("tnormal", "gamma")) {
    f <- suppressWarnings(copsfm(y ~ x, d,
      copula = "frank", udist = ud, n_nodes = 32, maxit.bobyqa = 60,
      maxit.optim = 3, keep_objective = TRUE
    ))
    shape <- if (ud == "tnormal") "mu" else "shape_u"
    expect_identical(
      rownames(f$out),
      c("(Intercept)", "x", "sigma_u", "sigma_v", shape, "theta")
    )
    p <- f$out[, "par"]
    expect_equal(f$shape_u, p[[shape]])
    ## E[u | eps] and E[exp(-u) | eps] against Bayes' rule on a fine grid.
    e <- (d$y - p[[1]] - p[[2]] * d$x)[1:3]
    s <- seq(-35, log(60), length.out = 40001)
    for (i in 1:3) {
      l <- s + sfa:::.cop_node_ld(
        exp(s), rep(e[i], length(s)), 1, p[["sigma_u"]], p[["sigma_v"]], 1,
        ud, "normal", "frank", p[["theta"]],
        au = p[[shape]]
      )
      w <- exp(l - max(l))
      w <- w / sum(w)
      expect_equal(f$jlms[i], sum(w * exp(s)), tolerance = 1e-5)
      expect_equal(f$exp_u_hat[i], sum(w * exp(-exp(s))), tolerance = 1e-5)
    }
    ## Scores and the reported covariance carry the extra parameter.
    expect_equal(sum(f$objective(f$opt$par, per_obs = TRUE)),
      as.numeric(logLik(f)),
      tolerance = 1e-8
    )
    expect_equal(dim(estfun.sfareg(f)), c(120L, 6L))
    expect_equal(rownames(suppressWarnings(vcov(f))), rownames(f$out))
    ## The decomposition reads the shape too.
    dec <- skewness_decomp(f)
    expect_equal(
      -unname(dec$components[["inefficiency"]]),
      sfa:::.sd_u_moments(p[["sigma_u"]], ud, p[[shape]])$m3
    )
  }
})

test_that("a cost frontier is the mirror of production, and starts are read", {
  skip_on_cran()
  d <- .cm_data()
  d$neg <- -d$y
  for (ud in c("tnormal", "gamma")) {
    fit <- function(form, ...) {
      suppressWarnings(copsfm(form, d,
        copula = "independent", udist = ud, n_nodes = 32,
        optHessian = FALSE, ...
      ))
    }
    st <- c(1, 0.5, 0.6, 0.3, 0.9)
    a <- fit(y ~ x, start_val = st, maxit.bobyqa = 40, keep_objective = TRUE)
    b <- fit(neg ~ x,
      start_val = st * c(-1, -1, 1, 1, 1), maxit.bobyqa = 40,
      inefdec = FALSE, keep_objective = TRUE
    )
    th <- c(st[1:2], log(st[3:4]), if (ud == "gamma") log(st[5]) else st[5])
    expect_equal(a$objective(th), b$objective(th * c(-1, -1, 1, 1, 1)))
    expect_error(fit(y ~ x, start_val = st[-5]), "must be 5 finite")
  }
  expect_error(fit(y ~ x, start_val = c(st[-5], -1)), "must be positive")
})

test_that("a shape the copula cannot separate is refused or flagged", {
  d <- .cm_data(40)
  for (ud in c("tnormal", "gamma")) {
    expect_error(copsfm(y ~ x, d, udist = ud), "is not identified")
    expect_error(
      copsfm(y ~ x, d, copula = "gaussian", udist = ud),
      "is not identified"
    )
    expect_warning(sfa:::.cop_check_shape("frank", ud), "weakly identified")
    for (cop in c("independent", "clayton", "gumbel180", "joe180")) {
      expect_silent(sfa:::.cop_check_shape(cop, ud))
    }
  }
})

test_that("the fit does not stop at the optimum near independence", {
  skip_on_cran()
  ## v and u from a rotated Clayton copula (theta = 1), u gamma(2, 0.5). From a
  ## start at independence this sample ends at theta = 0, 3.3 log-likelihood
  ## units lower.
  set.seed(12)
  n <- 500
  a <- runif(n)
  p <- runif(n)
  u <- 0.5 * qgamma(1 / ((p^(-1 / 2) - 1) / a + 1), 2)
  d <- data.frame(x = rep(0, n), y = 0.4 * qnorm(1 - a) - u)
  d$x <- rnorm(n)
  d$y <- 1 + 0.5 * d$x + d$y
  f <- suppressWarnings(copsfm(y ~ x, d,
    copula = "clayton90", udist = "gamma", n_nodes = 32,
    optHessian = FALSE, maxit.bobyqa = 400
  ))
  expect_gt(f$copula_par, 1)
  expect_gt(as.numeric(logLik(f)), -637)
  st <- sfa:::.cop_shape_starts("tnormal", "frank", "normal", 0.8)
  expect_identical(nrow(st), 8L)
  expect_true(all(st[, c("mean", "su", "sv")] > 0))
  expect_setequal(st[, "cpar"], c(-4, 4))
})
