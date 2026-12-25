## productivity_change(): KWH (2015, ch. 11) decomposition on panel frontiers.

pc_dgp <- function(N = 60, n_t = 4, seed = 1, tl = FALSE, g = 0.03,
                   eta = 0.1) {
  set.seed(seed)
  id <- rep(seq_len(N), each = n_t)
  t <- rep(seq_len(n_t), N)
  x1 <- rnorm(N, 0, 0.5)[id] + rnorm(N, 0.05, 0.05)[id] * t +
    rnorm(N * n_t, 0, 0.1)
  x2 <- rnorm(N, 0, 0.5)[id] + rnorm(N, 0.02, 0.05)[id] * t +
    rnorm(N * n_t, 0, 0.1)
  u <- exp(-eta * (t - n_t)) * abs(rnorm(N, 0, 0.4))[id]
  f <- 1 + 0.5 * x1 + 0.4 * x2 + g * t
  if (tl) f <- f + 0.05 * x1^2 - 0.03 * x1 * x2 + 0.04 * x2^2 + 0.01 * x1 * t
  data.frame(
    name = id, year = t, tt = t, x1 = x1, x2 = x2, X1 = exp(x1),
    X2 = exp(x2), y = f - u + rnorm(N * n_t, 0, 0.1), u = u
  )
}

## Rows of `p` matched to the DGP's (firm, period) and its previous period.
pc_rows <- function(p, d) {
  cur <- match(paste(p$name, p$year), paste(d$name, d$year))
  prv <- match(paste(p$name, p$year_from), paste(d$name, d$year))
  list(cur = cur, prv = prv)
}

pc_fit <- function(fm, d, mn = "BC92", ...) {
  suppressWarnings(psfm(fm,
    model_name = mn, data = d, individual = "name",
    time = "year", verbose = FALSE, ...
  ))
}

.pc_tl <- y ~ x1 + x2 + I(x1^2) + I(x1 * x2) + I(x2^2) + tt + I(x1 * tt)

test_that("Cobb-Douglas with period dummies: components match coefficients", {
  skip_on_cran()
  d <- pc_dgp()
  f <- pc_fit(y ~ x1 + x2 + year, d)
  p <- productivity_change(f)
  b <- coef(f)
  r <- pc_rows(p, d)
  expect_equal(nrow(p), 60 * 3)
  expect_equal(p$tfp, p$tc + p$tec + p$sec, tolerance = 1e-12)
  expect_lt(max(abs(p$approx)), 1e-8)
  rts <- unname(b["x1"] + b["x2"])
  expect_equal(p$rts, rep(rts, nrow(p)), tolerance = 1e-6)
  yd <- c(0, b[paste0("year", 2:4)])
  expect_equal(p$tc, unname(yd[d$year[r$cur]] - yd[d$year[r$prv]]),
    tolerance = 1e-6
  )
  dx <- cbind(d$x1[r$cur] - d$x1[r$prv], d$x2[r$cur] - d$x2[r$prv])
  w <- b[c("x1", "x2")] / rts
  expect_equal(p$sec, unname((rts - 1) * drop(dx %*% w)), tolerance = 1e-6)
  te <- efficiency(f)
  rows <- match(paste(d$name, d$year), paste(f$data$name, f$data$year))
  expect_equal(p$tec, log(te[rows[r$cur]]) - log(te[rows[r$prv]]),
    tolerance = 1e-10
  )
  obs <- (d$y[r$cur] - d$y[r$prv]) - drop(dx %*% w)
  expect_equal(obs, p$tfp + p$approx + p$noise, tolerance = 1e-8)
})

test_that("translog with a numeric trend: elasticities and change are exact", {
  skip_on_cran()
  d <- pc_dgp(tl = TRUE)
  f <- pc_fit(.pc_tl, d)
  p <- productivity_change(f, trend = "tt")
  b <- coef(f)
  r <- pc_rows(p, d)
  e1 <- function(i) {
    b["x1"] + 2 * b["I(x1^2)"] * d$x1[i] + b["I(x1 * x2)"] * d$x2[i] +
      b["I(x1 * tt)"] * d$tt[i]
  }
  e2 <- function(i) {
    b["x2"] + 2 * b["I(x2^2)"] * d$x2[i] + b["I(x1 * x2)"] * d$x1[i]
  }
  el <- cbind((e1(r$cur) + e1(r$prv)) / 2, (e2(r$cur) + e2(r$prv)) / 2)
  expect_equal(unname(attr(p, "elasticities")), unname(el), tolerance = 1e-6)
  tc0 <- b["tt"] + b["I(x1 * tt)"] * (d$x1[r$cur] + d$x1[r$prv]) / 2
  expect_equal(p$tc, unname(tc0), tolerance = 1e-6)
  expect_lt(max(abs(p$approx)), 1e-8)
  expect_equal(p$tfp, p$tc + p$tec + p$sec, tolerance = 1e-12)
})

test_that("components recover the DGP's technical, scale and TE change", {
  skip_on_cran()
  d <- pc_dgp(N = 200, n_t = 6, tl = TRUE)
  f <- pc_fit(.pc_tl, d)
  p <- productivity_change(f, trend = "tt")
  r <- pc_rows(p, d)
  tc0 <- 0.03 + 0.01 * (d$x1[r$cur] + d$x1[r$prv]) / 2
  e1 <- function(i) 0.5 + 0.1 * d$x1[i] - 0.03 * d$x2[i] + 0.01 * d$tt[i]
  e2 <- function(i) 0.4 - 0.03 * d$x1[i] + 0.08 * d$x2[i]
  el <- cbind((e1(r$cur) + e1(r$prv)) / 2, (e2(r$cur) + e2(r$prv)) / 2)
  rts0 <- rowSums(el)
  dx <- cbind(d$x1[r$cur] - d$x1[r$prv], d$x2[r$cur] - d$x2[r$prv])
  sec0 <- (rts0 - 1) * rowSums(el / rts0 * dx)
  tec0 <- -(d$u[r$cur] - d$u[r$prv])
  expect_lt(abs(mean(p$tc) - mean(tc0)), 0.015)
  expect_lt(sqrt(mean((p$tc - tc0)^2)), 0.02)
  expect_gt(cor(p$sec, sec0), 0.9)
  expect_gt(cor(p$tec, tec0), 0.95)
  expect_lt(abs(mean(p$tec) - mean(tec0)), 0.015)
  expect_lt(abs(mean(p$rts) - mean(rts0)), 0.03)
})

test_that("logged = FALSE on level columns equals logged columns", {
  skip_on_cran()
  d <- pc_dgp()
  f1 <- pc_fit(y ~ x1 + x2 + tt, d)
  f2 <- pc_fit(y ~ log(X1) + log(X2) + tt, d)
  p1 <- productivity_change(f1, trend = "tt")
  p2 <- productivity_change(f2,
    inputs = c("X1", "X2"), trend = "tt", logged = FALSE
  )
  ## Two fits, so agreement is to optimizer precision; the elasticity is in log
  ## units.
  for (v in c("tc", "tec", "sec", "tfp", "rts", "noise")) {
    expect_equal(p2[[v]], p1[[v]], tolerance = 1e-3)
  }
  expect_equal(p2$rts, rep(sum(coef(f2)[c("log(X1)", "log(X2)")]), nrow(p2)),
    tolerance = 1e-6
  )
})

test_that("npsfm(): the stored gradient gives the decomposition", {
  skip_on_cran()
  skip_if_not_installed("np")
  d <- pc_dgp(N = 40, n_t = 4)
  g <- suppressWarnings(npsfm(y ~ x1 + x2 + tt,
    data = d, method = "FLW", regtype = "ll", bw = c(1e8, 1e8, 1e8)
  ))
  expect_error(productivity_change(g, trend = "tt"), "individual")
  p <- productivity_change(g, individual = "name", time = "year", trend = "tt")
  G <- g$frontier.grad
  r <- pc_rows(p, d)
  expect_equal(p$tc,
    (G[r$cur, 3] + G[r$prv, 3]) / 2 * (d$tt[r$cur] - d$tt[r$prv]),
    tolerance = 1e-10
  )
  expect_equal(p$rts,
    (G[r$cur, 1] + G[r$prv, 1] + G[r$cur, 2] + G[r$prv, 2]) / 2,
    tolerance = 1e-10
  )
  expect_equal(p$tfp, p$tc + p$tec + p$sec, tolerance = 1e-12)
  expect_lt(max(abs(p$approx)), 1e-6)
  expect_error(
    productivity_change(g,
      individual = "name", time = "year", trend = "tt", logged = FALSE
    ),
    "logged = TRUE"
  )
})

test_that("data in another row order gives the same decomposition", {
  skip_on_cran()
  d <- pc_dgp()
  set.seed(9)
  ds <- d[sample(nrow(d)), ]
  f1 <- pc_fit(y ~ x1 + x2 + year, d)
  f2 <- pc_fit(y ~ x1 + x2 + year, ds)
  cols <- c("name", "year", "year_from", "tc", "tec", "sec", "noise")
  by_key <- function(p) {
    p <- p[order(as.integer(as.character(p$name)), p$year), cols]
    rownames(p) <- NULL
    p
  }
  p1 <- by_key(productivity_change(f1))
  ## The period column of `ds` is an integer, the fit's is a factor.
  for (p in list(
    productivity_change(f2), productivity_change(f2, data = ds),
    productivity_change(f1, data = ds), productivity_change(f2, data = d)
  )) {
    expect_equal(by_key(p), p1, tolerance = 1e-8, ignore_attr = TRUE)
  }
  expect_true(any(p1$tc != 0))
  expect_error(productivity_change(f1, data = d[-1, ]), "firm-periods")
})

test_that("productivity_change() refuses what it cannot decompose", {
  skip_on_cran()
  d <- pc_dgp()
  cs <- suppressWarnings(sfm(y ~ x1 + x2 + tt, data = d, model_name = "NHN"))
  expect_error(productivity_change(cs), "cross-sectional")
  f <- pc_fit(y ~ x1 + x2 + tt, d)
  expect_error(productivity_change(f), "does not contain the time column")
  expect_error(productivity_change(f, trend = "zz"), "must name columns")
  expect_error(
    productivity_change(f, trend = "tt", inputs = "tt"), "other than the trend"
  )
  expect_error(productivity_change(f, trend = "tt", h = 0), "positive")
  expect_error(productivity_change(f, trend = "tt", logged = FALSE), "positive")
  p0 <- productivity_change(f, trend = character(0))
  expect_true(all(p0$tc == 0))
  fc <- pc_fit(y ~ x1 + x2 + tt, d, inefdec = FALSE)
  expect_error(productivity_change(fc, trend = "tt"), "cost frontier")
  ffd <- pc_fit(y ~ x1 + x2 + tt, d, mn = "FD")
  expect_error(productivity_change(ffd, trend = "tt"), "no efficiency scores")
  fl <- pc_fit(y ~ log(X1) + log(X2) + tt, d)
  expect_error(
    productivity_change(fl, inputs = c("X1", "X2"), trend = "tt"),
    "inside log\\(\\).*logged = FALSE"
  )
})
