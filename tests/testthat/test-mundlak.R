## Mundlak adjustment terms for the true-effects panel models (L10).
##
## The helpers are pure functions of a formula and a data frame, so most of
## this is exact rather than statistical: which columns get built, what they
## contain, where they land in a piped formula, and what is refused. The one
## behavioural claim -- that the adjustment reduces heterogeneity bias -- is a
## Monte Carlo result recorded in the notes, not asserted here on one seed.

mund_panel <- function(seed = 1, N = 30, Tt = 5, rho = 1.5) {
  set.seed(seed)
  mu <- rnorm(N)
  id <- rep(seq_len(N), each = Tt)
  x <- mu[id] + rnorm(N * Tt, 0, 0.7)
  z <- rep(rnorm(N), each = Tt) # time-invariant environmental factor
  a <- rho * mu + rnorm(N, 0, 0.3)
  data.frame(
    y = 1 + 0.5 * x + a[id] + rnorm(N * Tt, 0, 0.3) - abs(rnorm(
      N * Tt, 0,
      0.6
    )),
    x = x, z = z, id = id, t = rep(seq_len(Tt), N)
  )
}

test_that("group means are the within-firm means, and named for their source", {
  d <- mund_panel()
  aug <- sfa:::.mundlak_augment(d, d$id, "x")
  expect_identical(aug$added, "mbar_x")
  expect_true("mbar_x" %in% names(aug$data))
  ## Exactly the firm mean, firm by firm.
  expect_equal(
    aug$data$mbar_x,
    as.numeric(ave(d$x, d$id, FUN = mean))
  )
  ## Constant within firm, by construction.
  expect_equal(
    length(unique(round(tapply(aug$data$mbar_x, d$id, sd), 10))), 1L
  )
  expect_equal(unname(tapply(aug$data$mbar_x, d$id, sd))[1], 0)
})

test_that("a variable already constant within firm gets NO mean column", {
  ## Its own mean IS itself, so including both would be exactly collinear.
  ## Karagiannis and Kellermann's time-invariant environmental factors are
  ## this case: they enter the auxiliary equation directly, not via a mean.
  d <- mund_panel()
  aug <- sfa:::.mundlak_augment(d, d$id, c("x", "z"))
  expect_identical(aug$added, "mbar_x")
  expect_identical(aug$dropped, "z")
  expect_false("mbar_z" %in% names(aug$data))
})

test_that(paste0(
  "terms are inserted into the FRONTIER segment, never a ",
  "variance one"
), {
  ## psfm()'s later pipe segments parameterize variances. A group mean landing
  ## there would silently change the model rather than the design matrix.
  f1 <- sfa:::.add_to_frontier(y ~ x1 + x2, "mbar_x1")
  expect_equal(deparse(f1[[3]]), "x1 + x2 + mbar_x1")

  f2 <- sfa:::.add_to_frontier(y ~ x1 | z1, c("mbar_x1"))
  s2 <- paste(deparse(f2), collapse = " ")
  expect_match(s2, "x1 \\+ mbar_x1")
  ## the variance segment is untouched
  expect_match(s2, "\\|\\s*z1\\s*$")

  f3 <- sfa:::.add_to_frontier(y ~ x1 | z1 | z2, "mbar_x1")
  s3 <- paste(deparse(f3), collapse = " ")
  expect_match(s3, "x1 \\+ mbar_x1")
  expect_match(s3, "\\|\\s*z1\\s*\\|\\s*z2\\s*$")
})

test_that("`~ .` means every frontier regressor, and only those", {
  d <- mund_panel()
  ## z1 is a variance determinant here, so it must not be averaged.
  out <- sfa:::.apply_mundlak(y ~ x + z | z, d, id = d$id, mundlak = ~.)
  expect_true("mbar_x" %in% out$added)
  expect_false("mbar_z" %in% out$added) # z is constant within firm
  expect_identical(sfa:::.frontier_vars(y ~ x + z | z), c("x", "z"))
  expect_identical(sfa:::.frontier_vars(y ~ x1 | z1 | z2), "x1")
})

test_that("the refusals name the reason", {
  d <- mund_panel()
  expect_error(sfa:::.apply_mundlak(y ~ x, d, d$id, mundlak = "x"), paste0(
    "must be a ",
    "formula"
  ))
  expect_error(
    sfa:::.apply_mundlak(y ~ x, d, d$id, mundlak = ~nope),
    "not in `data`"
  )
  ## Nothing varies within firm -> the means would all be collinear.
  expect_error(
    sfa:::.apply_mundlak(y ~ z, d, d$id, mundlak = ~z),
    "collinear"
  )
  ## Naming a non-frontier variable still works but warns, because Mundlak's
  ## device is about the regressors the effect correlates with.
  expect_warning(
    sfa:::.apply_mundlak(y ~ x | z, d, d$id, mundlak = ~ x + t),
    "not frontier regressors"
  )
})

test_that("NULL is a clean no-op", {
  d <- mund_panel()
  out <- sfa:::.apply_mundlak(y ~ x, d, d$id, mundlak = NULL)
  expect_identical(out$formula, y ~ x)
  expect_identical(out$data, d)
  expect_length(out$added, 0L)
})

test_that("the between-groups collinearity warning is expected, and harmless", {
  skip_on_cran()
  ## EVERY Mundlak fit triggers this, and it is not a defect. mbar_x IS the
  ## firm mean of x, so in the BETWEEN-individual regression that supplies
  ## starting values the two are exactly collinear -- by construction, not by
  ## accident. The package drops it from the starting-value step only, falls
  ## back to pooled OLS starts, and estimates the likelihood with the full
  ## requested formula. Asserted here so that a user who reports the warning
  ## can be told it is expected, and so that a future change which makes it
  ## FATAL is caught.
  d <- mund_panel(N = 40, Tt = 5)
  expect_warning(
    f <- psfm(y ~ x,
      model_name = "TRE", data = d, individual = "id",
      halton_num = 50, rand.gtre = 7, mundlak = ~x
    ),
    "starting-value"
  )
  expect_true("mbar_x" %in% rownames(f$out))
  expect_true(is.finite(as.numeric(logLik(f))))
})

test_that("psfm() widens the frontier and reports the extra coefficient", {
  skip_on_cran()
  d <- mund_panel(N = 40, Tt = 5)
  f <- suppressWarnings(psfm(y ~ x,
    model_name = "TRE", data = d,
    individual = "id", halton_num = 50, rand.gtre = 7, mundlak = ~x
  ))
  expect_true("mbar_x" %in% rownames(f$out))
  expect_true("x" %in% rownames(f$out))
  ## The likelihood is unchanged -- this is a design-matrix change -- so the
  ## fit is still an ordinary sfareg with the usual machinery.
  expect_s3_class(f, "sfareg")
  expect_true(is.finite(as.numeric(logLik(f))))
})

test_that("mundlak is refused for the models that difference the effect out", {
  skip_on_cran()
  d <- mund_panel(N = 20, Tt = 4)
  for (m in c("TFE", "FD", "SSFE")) {
    expect_error(
      suppressWarnings(
        psfm(y ~ x, model_name = m, data = d, individual = "id", mundlak = ~x)
      ),
      "random"
    )
  }
})

test_that("mundlak = ~ . averages the frontier's transformed columns (B4)", {
  d <- .rpc_b(N = 40)
  d$ex1 <- exp(d$x1)
  a <- suppressWarnings(psfm(y_tre ~ log(ex1) + x2,
    model_name = "SSRE", data = d,
    individual = "name", mundlak = ~.
  ))
  d$m_lx1 <- ave(log(d$ex1), d$name)
  d$m_x2 <- ave(d$x2, d$name)
  b <- suppressWarnings(psfm(y_tre ~ log(ex1) + x2 + m_lx1 + m_x2,
    model_name = "SSRE",
    data = d, individual = "name"
  ))
  expect_equal(unname(a$out[, "par"]), unname(b$out[, "par"]), tolerance = 1e-8)
  expect_true(all(c("mbar_log.ex1.", "mbar_x2") %in% rownames(a$out)))
})

test_that(paste0(
  "mundlak gives a factor regressor the means of its dummy ",
  "columns (B4)"
), {
  d <- data.frame(
    id = rep(1:6, each = 4), g = factor(rep(c("a", "b", "c", "a"), 6)),
    x = rnorm(24)
  )
  d$g[c(2, 7)] <- "c"
  ## Review pass e-a: with only rows 2 and 7 changed, mbar_gb + mbar_gc is 0.5
  ## for every firm, collinear with the intercept, and .apply_mundlak() now
  ## leaves such a mean out. Row 6 makes the two means vary independently, so
  ## the test still checks what it was written for.
  d$g[6] <- "a"
  out <- .apply_mundlak(y ~ x + g, d, id = d$id, mundlak = ~.)
  expect_identical(out$added, c("mbar_x", "mbar_gb", "mbar_gc"))
  expect_equal(out$data$mbar_gc, ave(as.numeric(d$g == "c"), d$id))
})

test_that("mundlak means are taken over the estimation sample", {
  P <- .dp_panel()
  df <- P$df
  df$y_ssfe[df$year %in% 4:5 & df$name <= 20] <- NA
  m <- sfa:::.apply_mundlak(y_ssfe ~ x1 + x2, df, as.character(df$name), ~x1)
  ok <- !is.na(df$y_ssfe)
  expect_equal(m$data$mbar_x1[ok],
    as.numeric(ave(df$x1[ok], as.character(df$name[ok]))),
    tolerance = 1e-12
  )
  expect_true(all(is.na(m$data$mbar_x1[!ok])))
})

test_that("a mundlak fit carries the estimation-sample means", {
  skip_on_cran()
  P <- .dp_panel()
  df <- P$df
  df$y_tre[df$year %in% 4:5 & df$name <= 20] <- NA
  f <- suppressWarnings(psfm(y_tre ~ x1 + x2,
    model_name = "TRE", data = df,
    individual = "name", time = "year", mundlak = ~x1
  ))
  kept <- as.data.frame(f$data)
  expect_equal(as.numeric(kept$mbar_x1),
    as.numeric(ave(as.numeric(kept$x1), as.character(kept$name))),
    tolerance = 1e-12
  )
})

test_that("mundlak leaves out a mean that is collinear with the frontier", {
  d <- .rpe_a_panel()
  set.seed(3)
  e <- rnorm(nrow(d))
  d$x3 <- e - ave(e, d$name) # firm means 0 up to rounding
  e <- rnorm(nrow(d))
  ## The mean of x4 is that of x1 plus that of x2.
  d$x4 <- d$x1 + d$x2 + e - ave(e, d$name)
  d$yr <- as.numeric(as.character(d$year))

  pd <- sfa:::.as_panel_data(d, "name", NULL)
  m3 <- sfa:::.apply_mundlak(
    y_tre ~ x1 + x2 + x3, pd, as.character(pd$name),
    ~.
  )
  expect_identical(m3$added, c("mbar_x1", "mbar_x2"))
  m4 <- sfa:::.apply_mundlak(
    y_tre ~ x1 + x2 + x4, pd, as.character(pd$name),
    ~.
  )
  expect_identical(m4$added, c("mbar_x1", "mbar_x2"))
  expect_false("mbar_x4" %in% names(m4$data))
  ## Period dummies on a balanced panel: every firm's mean is 1/T.
  my <- sfa:::.apply_mundlak(
    y_tre ~ x1 + factor(yr), pd, as.character(pd$name),
    ~.
  )
  expect_identical(my$added, "mbar_x1")
  expect_message(
    sfa:::.apply_mundlak(y_tre ~ x1 + x3, pd, as.character(pd$name), ~.,
      verbose = TRUE
    ),
    "mbar_x3"
  )
  expect_error(
    sfa:::.apply_mundlak(y_tre ~ x1 + x3, pd, as.character(pd$name), ~x3),
    "collinear with the frontier"
  )

  ## These used to stop with "non-conformable arguments".
  f3 <- psfm(y_tre ~ x1 + x2 + x3, "SSRE",
    data = d, individual = "name",
    mundlak = ~.
  )
  expect_true(all(is.finite(f3$out[, 2])))
  fy <- psfm(y_tre ~ x1 + x2 + factor(yr), "SSRE",
    data = d, individual = "name",
    mundlak = ~.
  )
  cre <- psfm(y_tre ~ x1 + x2 + factor(yr), "SSCRE",
    data = d,
    individual = "name"
  )
  expect_equal(unname(fy$out[, 1:2]), unname(cre$out[, 1:2]), tolerance = 1e-8)
})

test_that(paste0(
  "psfm('TRE', mundlak) with a collinear mean reports usable ",
  "standard errors"
), {
  skip_on_cran()
  d <- .rpe_a_panel()
  set.seed(3)
  e <- rnorm(nrow(d))
  d$x4 <- d$x1 + d$x2 + e - ave(e, d$name)
  f <- suppressWarnings(psfm(y_tre ~ x1 + x2 + x4, "TRE",
    data = d,
    individual = "name", mundlak = ~., trace = 0
  ))
  expect_false("mbar_x4" %in% rownames(f$out))
  ## The mean coefficients' standard errors were in the thousands.
  expect_true(all(is.finite(f$out[, 2])))
  expect_true(all(f$out[c("mbar_x1", "mbar_x2"), 2] < 1))
})

test_that(paste0(
  "psfm('SSRE', mundlak = ~ .) fits an unbalanced panel, as ",
  "SSCRE does"
), {
  d <- .rpe_a_panel()
  set.seed(4)
  du <- d[-sample(nrow(d), 30), ]
  re <- psfm(y_tre ~ x1 + x2, "SSRE",
    data = du, individual = "name",
    mundlak = ~.
  )
  cre <- psfm(y_tre ~ x1 + x2, "SSCRE", data = du, individual = "name")
  expect_equal(unname(re$out), unname(cre$out), tolerance = 1e-8)
  expect_equal(re$u_hat, cre$u_hat, tolerance = 1e-8)

  ## A row dropped for a missing value makes the panel unbalanced too.
  dn <- d
  dn$x2[c(3, 50)] <- NA
  expect_error(
    psfm(y_tre ~ x1 + x2, "SSRE", data = dn, individual = "name", mundlak = ~.),
    NA
  )
  ## A subset of the regressors does not reproduce the components: a clear
  ## refusal rather than plm's singular between regression.
  expect_error(
    psfm(y_tre ~ x1 + x2, "SSRE",
      data = du, individual = "name",
      mundlak = ~x1
    ),
    "SSCRE"
  )
})
