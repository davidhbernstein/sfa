## cmad() and tfa(), the distribution-free frontiers (#182).

.df_data <- function(n = 200, seed = 1, sigv = 0) {
  set.seed(seed)
  d <- data.frame(
    x1 = rnorm(n), x2 = rnorm(n),
    f = factor(sample(c("a", "b", "c"), n, TRUE))
  )
  d$u <- rexp(n, 2)
  front <- 1 + 0.6 * d$x1 + 0.3 * d$x2 + 0.2 * (d$f == "b") + rnorm(n, 0, sigv)
  d$y <- front - d$u
  d$cost <- front + d$u
  d
}

test_that("the median regression attains its optimality condition", {
  for (seed in 1:20) {
    set.seed(seed)
    n <- c(15, 60, 300)[seed %% 3 + 1]
    X <- cbind("(Intercept)" = 1, a = rnorm(n), b = 1e4 * rexp(n))
    y <- 2 + X[, 2] + rt(n, 2)
    ## rounding makes ties, where an exchange method can cycle
    if (seed %% 2) {
      X[, 2] <- round(X[, 2])
      y <- round(y)
    }
    b <- sfa:::.lad_fit(X, y)
    obj <- function(b) sum(abs(y - X %*% b))
    r <- as.numeric(y - X %*% b)
    expect_gte(sum(abs(r) < 1e-8), 3)
    ## No direction lowers a convex piecewise-linear objective: every
    ## directional derivative is non-negative.
    zero <- abs(r) < 1e-8
    dirs <- cbind(diag(3), -diag(3), matrix(rnorm(300), 3))
    der <- apply(dirs, 2, function(v) {
      z <- as.numeric(X %*% v)
      (-sum(sign(r[!zero]) * z[!zero]) + sum(abs(z[zero]))) / sum(abs(z))
    })
    expect_true(all(der > -1e-10), info = paste("seed", seed))
    if (requireNamespace("quantreg", quietly = TRUE)) {
      q <- suppressWarnings(quantreg::rq.fit.br(X, y, 0.5)$coefficients)
      expect_equal(obj(b), obj(q), tolerance = 1e-10)
    }
  }
})

test_that("cmad() shifts the median regression onto the extreme residual", {
  d <- .df_data()
  f <- cmad(y ~ x1 + x2 + f, d)
  expect_s3_class(f, "dfsfa")
  expect_equal(min(f$u_hat), 0)
  expect_true(all(fitted(f) >= d$y - 1e-12))
  expect_equal(fitted(f) + residuals(f), d$y)
  expect_equal(coef(f)[-1], f$lad_coefficients[-1])
  expect_equal(f$te, exp(-f$u_hat))
  expect_equal(efficiency(f), f$te)
  expect_equal(nobs(f), 200L)
  ## The mirror image is the cost frontier on -y.
  g <- cmad(I(-y) ~ x1 + x2 + f, d, inefdec = FALSE)
  expect_equal(unname(coef(g)), -unname(coef(f)))
  expect_equal(efficiency(g), efficiency(f))
  expect_true(all(fitted(g) <= -d$y + 1e-12))
})

test_that("cmad() recovers a frontier without noise", {
  f <- cmad(y ~ x1 + x2 + f, .df_data(2000))
  expect_equal(unname(coef(f)), c(1, 0.6, 0.3, 0.2, 0), tolerance = 0.1)
})

test_that("efficiency() scores new rows and levels for cmad()", {
  d <- .df_data()
  f <- cmad(y ~ x1 + x2 + f, d)
  i <- which(d$f == "b")[1:4]
  expect_equal(efficiency(f, newdata = d[i, ]), f$te[i])
  d$Y <- d$y + 10
  h <- cmad(Y ~ x1 + x2 + f, d)
  expect_equal(efficiency(h, logDepVar = FALSE), d$Y / fitted(h))
  expect_error(efficiency(f, logDepVar = FALSE), "must be positive")
  expect_error(efficiency(f, type = "jlms"), "no conditional distribution")
  expect_error(efficiency(f, type = "bc"), "no conditional distribution")
  expect_error(efficiency(f, component = "persistent"), "no persistent")
})

test_that("tfa() fits OLS to the two extreme groups and reports the gap", {
  d <- .df_data(400, sigv = 0.1)
  d$perf <- -d$u
  f <- tfa(y ~ x1 + x2, d, sort_by = "perf")
  expect_equal(as.integer(table(f$group)), rep(100L, 4))
  expect_lt(max(d$u[f$group == 1]), min(d$u[f$group == 4]))
  for (g in c("best", "worst")) {
    k <- if (g == "best") 1 else 4
    s <- summary(lm(y ~ x1 + x2, d[f$group == k, ]))
    m <- f[[paste0("coef_", g)]]
    expect_equal(unname(m), unname(s$coefficients[, 1:3]))
    expect_equal(f$sigma[[g]], s$sigma)
  }
  w <- f$group == 4
  X <- cbind(1, d$x1, d$x2)
  gap <- as.numeric(X %*% (f$coef_best[, 1] - f$coef_worst[, 1]))
  expect_equal(f$gap[w], gap[w])
  expect_true(all(is.na(f$gap[!w])))
  ## Linear in logs, so the mean gap is the gap at the group's mean x
  ## (Kumbhakar, Wang and Horncastle 2015, eq. 4.31).
  d_b <- coef(f)[, "best"] - coef(f)[, "worst"]
  expect_equal(f$gap_mean, sum(colMeans(X[w, ]) * d_b))
  expect_equal(f$gap_mean, mean(d$u[w]) - mean(d$u[f$group == 1]),
    tolerance = 0.1
  )
  ## Cost frontiers: a low value is best.
  g <- tfa(cost ~ x1 + x2, d, sort_by = ~u, inefdec = FALSE)
  expect_equal(g$group, f$group)
  expect_gt(g$gap_mean, 0)
})

test_that("tfa() keeps tied firms together, whatever the row order", {
  d <- .df_data(120, sigv = 0.1)
  d$perf <- round(-2 * d$u)
  f <- tfa(y ~ x1, d, sort_by = "perf", groups = 2)
  expect_true(all(tapply(f$group, d$perf, function(g) length(unique(g))) == 1))
  o <- rev(seq_len(120))
  expect_equal(tfa(y ~ x1, d[o, ], "perf", 2)$group, f$group[o])
})

test_that("tfa() scores groups only when asked", {
  d <- .df_data(400, sigv = 0.1)
  f <- tfa(y ~ x1 + x2, d, sort_by = ~ -u)
  expect_error(efficiency(f), "does not score firms")
  expect_error(efficiency(f, type = "bc"), "does not score firms")
  e <- efficiency(f, type = "group")
  expect_equal(e, exp(-f$gap))
  expect_error(efficiency(f, type = "group", newdata = d), "has no group")
})

test_that("missing rows are dropped, and what cannot be fitted is refused", {
  d <- .df_data(60)
  d$x1[3] <- NA
  d$perf <- -d$u
  d$perf[5] <- NA
  expect_warning(f <- cmad(y ~ x1, d), "dropped 1 row")
  expect_equal(f$rows, setdiff(1:60, 3))
  expect_warning(g <- tfa(y ~ x1, d, "perf"), "dropped 2 row")
  expect_equal(nobs(g), 58L)
  d <- .df_data(60)
  d$x3 <- 2 * d$x1
  expect_error(cmad(y ~ x1 + x3, d), "collinear regressor.*x3")
  expect_error(cmad(y ~ x1 | x2, d), "cannot contain")
  expect_error(cmad(y ~ 0 + x1, d), "intercept")
  expect_error(cmad(~x1, d), "two-sided")
  expect_error(cmad(y ~ log(abs(x1) * 0), d), "infinite")
  expect_error(cmad(y ~ x1, d, inefdec = NA), "TRUE")
  expect_error(tfa(y ~ x1, d), "no default")
  expect_error(tfa(y ~ x1, d, "nope"), "not in `data`")
  expect_error(tfa(y ~ x1, d, "f"), "one number per row")
  expect_error(tfa(y ~ x1, d, "u", groups = 1), "at least 2")
  expect_error(tfa(y ~ x1 + x2, d, "u", groups = 25), "Use fewer")
})

test_that("both methods print and summarise", {
  d <- .df_data(200)
  f <- cmad(y ~ x1, d)
  g <- tfa(y ~ x1, d, ~ -u)
  expect_output(print(f), "CMAD.*No standard errors")
  expect_output(print(summary(f)), "Efficiency")
  expect_output(print(g), "Thick frontier.*mean gap")
  expect_output(print(summary(g)), "not of the gap")
})
