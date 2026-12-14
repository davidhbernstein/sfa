## Review pass 1.3.0-d, group P: panel models and data handling.

.dp_panel <- function(t = 5, N = 40, rand = 11) {
  d <- data_gen_p(t = t, N = N, rand = rand, sig_u = 0.5, sig_v = 0.25,
    sig_r = 0.3, sig_h = 0.4, cons = 1, beta1 = 0.5, beta2 = 0.3, mu = 0.5)
  df <- as.data.frame(d)
  df$name <- as.integer(as.character(df$name))
  df$year <- as.integer(as.character(df$year))
  list(p = d, df = df)
}

test_that("an unsorted pdata.frame is put in panel order", {
  P <- .dp_panel()
  set.seed(5)
  sh <- P$p[sample(nrow(P$p)), ]
  expect_message(x <- sfa:::.as_panel_data(sh, "name", "year"), "sorted")
  ix <- attr(x, "index")
  expect_identical(order(as.integer(ix[[1]]), as.integer(ix[[2]])), seq_len(nrow(x)))
  ## An already sorted one is left alone, without a message.
  expect_silent(y <- sfa:::.as_panel_data(P$p, "name", "year"))
  expect_identical(rownames(y), rownames(P$p))
})

test_that("FD and TFE_WMLE scores follow $data for an unsorted pdata.frame", {
  skip_on_cran()
  P <- .dp_panel(t = 4, N = 40)
  set.seed(5)
  sh <- P$p[sample(nrow(P$p)), ]
  key <- function(f) paste(f$data$name, f$data$year)
  for (spec in list(list("FD", y_fd ~ x_fd | z_fd), list("TFE_WMLE", y_tfe ~ x1_w + x2_w))) {
    f1 <- suppressWarnings(suppressMessages(
      psfm(spec[[2]], model_name = spec[[1]], data = P$p, individual = "name", time = "year")))
    f2 <- suppressWarnings(suppressMessages(
      psfm(spec[[2]], model_name = spec[[1]], data = sh, individual = "name", time = "year")))
    e1 <- f1$exp_u_hat[match(key(f2), key(f1))]
    expect_equal(as.numeric(f2$exp_u_hat), as.numeric(e1), tolerance = 1e-4,
      info = spec[[1]])
  }
})

test_that("rows with a missing individual or time are dropped with a warning", {
  P <- .dp_panel()
  a <- P$df
  a$name[3] <- NA
  expect_warning(f <- psfm(y_ssfe ~ x1 + x2, model_name = "SSFE", data = a,
    individual = "name", time = "year"), "missing `name`")
  expect_equal(nrow(f$data), nrow(a) - 1L)
  expect_false(anyNA(f$exp_u_hat))
  b <- P$df
  b$year[7] <- NA
  expect_warning(f <- psfm(y_ssfe ~ x1 + x2, model_name = "CSS", data = b,
    individual = "name", time = "year"), "missing `name` or `year`")
  expect_equal(nrow(f$data), nrow(b) - 1L)
  b$name <- NA
  expect_error(psfm(y_ssfe ~ x1 + x2, model_name = "SSFE", data = b,
    individual = "name", time = "year"), "every row")
})

test_that("non-numeric period labels are numbered by position", {
  P <- .dp_panel()
  df <- P$df
  df$per <- paste0("p", df$year)
  f_num <- psfm(y_bc92 ~ x1 + x2, model_name = "CSS", data = df,
    individual = "name", time = "year")
  f_lab <- psfm(y_bc92 ~ x1 + x2, model_name = "CSS", data = df,
    individual = "name", time = "per")
  expect_equal(f_lab$out[, "par"], f_num$out[, "par"], tolerance = 1e-10)
  expect_equal(sfa:::.panel_time_numeric(factor(c("2003", "2001"))), c(2003, 2001))
  expect_equal(sfa:::.panel_time_numeric(c("q2", "q1", "q3")), c(2, 1, 3))
})

test_that("period labels are numbered in time order, not alphabetically", {
  tn <- sfa:::.panel_time_numeric
  expect_equal(tn(c("t1", "t2", "t10", "t2")), c(1, 2, 3, 2))
  expect_equal(tn(factor(c("t10", "t9", "t1"))), c(3, 2, 1))
  expect_equal(tn(c("2002Q1", "2001Q4", "2001Q10")), c(3, 1, 2))
  expect_equal(tn(factor(c("Feb", "Jan", "Mar"), levels = c("Jan", "Feb", "Mar"))),
    c(2, 1, 3))
  expect_equal(tn(factor(c("b", "a"), levels = c("b", "a"), ordered = TRUE)), c(1, 2))
  d <- as.Date(c("2001-03-01", "2001-01-01"))
  expect_equal(tn(d), as.numeric(d))
  expect_error(tn(c("Jan", "Feb", "Mar")), "time order cannot be inferred")
})

test_that("CSS with t1..t12 labels matches the numeric fit", {
  P <- .dp_panel(t = 12, N = 25)
  df <- P$df
  df$per <- paste0("t", df$year)
  f_num <- psfm(y_bc92 ~ x1 + x2, model_name = "CSS", data = df,
    individual = "name", time = "year")
  f_lab <- psfm(y_bc92 ~ x1 + x2, model_name = "CSS", data = df,
    individual = "name", time = "per")
  expect_equal(f_lab$out[, "par"], f_num$out[, "par"], tolerance = 1e-10)
})

test_that("BC92 with non-numeric period labels matches the numeric fit", {
  skip_on_cran()
  P <- .dp_panel()
  df <- P$df
  df$per <- paste0("p", df$year)
  f_num <- suppressWarnings(psfm(y_bc92 ~ x1 + x2, model_name = "BC92", data = df,
    individual = "name", time = "year"))
  f_lab <- suppressWarnings(psfm(y_bc92 ~ x1 + x2, model_name = "BC92", data = df,
    individual = "name", time = "per"))
  expect_equal(f_lab$out[, "par"], f_num$out[, "par"], tolerance = 1e-4)
  expect_gt(abs(f_lab$out["time", "par"]), 0.01)
})

test_that("mundlak means are taken over the estimation sample", {
  P <- .dp_panel()
  df <- P$df
  df$y_ssfe[df$year %in% 4:5 & df$name <= 20] <- NA
  m <- sfa:::.apply_mundlak(y_ssfe ~ x1 + x2, df, as.character(df$name), ~x1)
  ok <- !is.na(df$y_ssfe)
  expect_equal(m$data$mbar_x1[ok],
    as.numeric(ave(df$x1[ok], as.character(df$name[ok]))), tolerance = 1e-12)
  expect_true(all(is.na(m$data$mbar_x1[!ok])))
})

test_that("a mundlak fit carries the estimation-sample means", {
  skip_on_cran()
  P <- .dp_panel()
  df <- P$df
  df$y_tre[df$year %in% 4:5 & df$name <= 20] <- NA
  f <- suppressWarnings(psfm(y_tre ~ x1 + x2, model_name = "TRE", data = df,
    individual = "name", time = "year", mundlak = ~x1))
  kept <- as.data.frame(f$data)
  expect_equal(as.numeric(kept$mbar_x1),
    as.numeric(ave(as.numeric(kept$x1), as.character(kept$name))), tolerance = 1e-12)
})

test_that("fixed-effects models name a regressor that never varies within a unit", {
  P <- .dp_panel()
  for (m in c("SSFE", "TFE_WMLE", "TFE")) {
    expect_error(suppressWarnings(psfm(y_ssfe ~ x1 + zp_gtre, model_name = m,
      data = P$df, individual = "name", time = "year")),
    "zp_gtre.*do not vary within", info = m)
  }
  expect_error(psfm(y_fd ~ x_fd + zp_gtre | z_fd, model_name = "FD",
    data = P$df, individual = "name", time = "year"), "zp_gtre.*do not vary within")
})

test_that("data_gen_p matches its documented BC92 path and variance scales", {
  d <- as.data.frame(data_gen_p(t = 10, N = 4000, rand = 3, sig_u = 0.5, sig_v = 0.25,
    sig_r = 0.3, sig_h = 0.4, cons = 1, beta1 = 0.5, beta2 = 0.3, eta = 0.1))
  yr <- as.numeric(as.character(d$year))
  ## u_it = u_i exp(-eta (t - T)): falls over time for eta > 0.
  expect_equal(d$u_bc92, d$u_inv * exp(-0.1 * (yr - 10)), tolerance = 1e-12)
  ## z_gtre and zp_gtre drive VARIANCES.
  expect_equal(mean(d$u_gtre^2 / exp(0.33 + 0.61 * d$z_gtre)), 1, tolerance = 0.03)
  first <- !duplicated(d$name)
  expect_equal(mean(d$h_z[first]^2 / exp(0.25 + 0.21 * d$zp_gtre[first])), 1,
    tolerance = 0.06)
})

test_that("GTRE's balance check counts a row with a missing period as dropped", {
  P <- .dp_panel()
  df <- P$df
  df$year[7] <- NA
  ## Caught by the up-front check, which offers "sml", rather than by the
  ## FIML branch after the row has been dropped.
  expect_error(suppressWarnings(psfm(y_gtre ~ x1 + x2, model_name = "GTRE",
    estimator = "fiml", data = df, individual = "name", time = "year")),
  "estimator = \"fiml\" requires a balanced panel")
})

test_that("FD and BC92 with t1..t12 labels match the numeric fit", {
  skip_on_cran()
  P <- .dp_panel(t = 12, N = 25)
  df <- P$df
  df$per <- paste0("t", df$year)
  fit <- function(f, m, tm, dat = df) suppressMessages(suppressWarnings(
    psfm(f, model_name = m, data = dat, individual = "name", time = tm, PSopt = FALSE)))
  for (m in c("FD", "BC92")) {
    f <- if (m == "FD") y_fd ~ x_fd | z_fd else y_bc92 ~ x1 + x2
    expect_equal(fit(f, m, "per")$out[, "par"], fit(f, m, "year")$out[, "par"],
      tolerance = 1e-10, info = m)
  }
  pd <- plm::pdata.frame(df, index = c("name", "per"))
  f_pd <- suppressMessages(suppressWarnings(
    psfm(y_fd ~ x_fd | z_fd, model_name = "FD", data = pd, PSopt = FALSE)))
  expect_equal(f_pd$out[, "par"], fit(y_fd ~ x_fd | z_fd, "FD", "year")$out[, "par"],
    tolerance = 1e-10)
})
