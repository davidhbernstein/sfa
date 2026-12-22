## psfm() must refuse an `individual` or `time` that names no column of `data`,
## for a plm::pdata.frame as well as for a plain data.frame.

pd_idx <- data_gen_p(
  t = 4, N = 20, rand = 1, sig_u = 0.5, sig_v = 0.3, sig_r = 0.2,
  sig_h = 0.4, cons = 0.5, beta1 = 0.5, beta2 = 0.5
)
df_idx <- data.frame(lapply(as.data.frame(pd_idx), as.vector))

fit_idx <- function(data, ..., model_name = "BC92") {
  psfm(y_pcs ~ x1 + x2, model_name = model_name, data = data, trace = 0, ...)
}

test_that("a `time` column missing from `data` is an error naming it", {
  expect_s3_class(pd_idx, "pdata.frame")
  expect_false(inherits(df_idx, "pdata.frame"))
  msg <- paste0(
    "`time` column 't' was not found in `data`. Available ",
    "columns: name, year"
  )
  for (d in list(pd_idx, df_idx)) {
    for (m in c("PL80", "BC92", "K1990", "K1990modified", "CSS", "TRE")) {
      expect_error(
        fit_idx(d, individual = "name", time = "t", model_name = m),
        msg,
        fixed = TRUE
      )
    }
  }
})

test_that("an `individual` column missing from `data` is an error naming it", {
  msg <- paste0(
    "`individual` column 'nm' was not found in `data`. ",
    "Available columns: name, year"
  )
  for (d in list(pd_idx, df_idx)) {
    for (m in c("BC92", "TRE", "SSFE")) {
      expect_error(fit_idx(d, individual = "nm", model_name = m), msg,
        fixed = TRUE
      )
    }
    expect_error(
      suppressWarnings(fit_idx(d, individual = "nm", model_name = "GTRE")),
      msg,
      fixed = TRUE
    )
  }
})

test_that("`individual` and `time` must each be a single character string", {
  for (d in list(pd_idx, df_idx)) {
    expect_error(fit_idx(d, individual = "name", time = c("year", "cons")),
      "`time` must be a single column name",
      fixed = TRUE
    )
    expect_error(fit_idx(d, individual = "name", time = 2),
      "`time` must be a single column name",
      fixed = TRUE
    )
    expect_error(fit_idx(d, individual = 1),
      "`individual` must be a single column name",
      fixed = TRUE
    )
  }
})

test_that("an indexed panel whose columns exist is passed through untouched", {
  expect_identical(sfa:::.as_panel_data(pd_idx, "name", "year"), pd_idx)
  expect_identical(sfa:::.as_panel_data(pd_idx, "name"), pd_idx)
})

test_that("a pdata.frame's own index is used when `time` is left NULL (B5)", {
  pd <- data_gen_p(
    t = 6, N = 40, rand = 7, sig_u = 1, sig_v = 0.3, sig_r = 0.2,
    sig_h = 0.4, cons = 0.5, beta1 = 0.5, beta2 = 0.5
  )
  d <- as.data.frame(pd)
  d$name <- as.numeric(as.character(d$name))
  d$year <- as.numeric(as.character(d$year))
  drop <- which(d$name <= 10 & d$year == 2) # a gap for a quarter of the firms
  a <- psfm(y_bc92 ~ x1 + x2,
    model_name = "BC92", data = d[-drop, ],
    individual = "name", time = "year"
  )
  b <- psfm(y_bc92 ~ x1 + x2,
    model_name = "BC92", data = pd[-drop, ],
    individual = "name"
  )
  expect_equal(b$out, a$out)
  ## The pdata.frame supplies `individual` too, as ?psfm says.
  c <- psfm(y_bc92 ~ x1 + x2, model_name = "BC92", data = pd[-drop, ])
  expect_equal(c$out, a$out)
})

test_that("zero-padded and other character ids index the panel (C4)", {
  d <- .rpc_b()
  ref <- psfm(y_ssfe ~ x1 + x2,
    model_name = "SSFE", data = d,
    individual = "name"
  )
  nm <- as.numeric(as.character(d$name))
  d$name <- sprintf("%03d", nm)
  a <- psfm(y_ssfe ~ x1 + x2,
    model_name = "SSFE", data = d,
    individual = "name"
  )
  expect_equal(unname(a$out), unname(ref$out))
  expect_identical(levels(a$data$name)[1:3], c("001", "002", "003"))
  d$name <- paste0("firm", nm)
  b <- psfm(y_ssfe ~ x1 + x2,
    model_name = "SSFE", data = d,
    individual = "name"
  )
  expect_equal(unname(b$out), unname(ref$out))
})

test_that("an unsorted pdata.frame is put in panel order", {
  P <- .dp_panel()
  set.seed(5)
  sh <- P$p[sample(nrow(P$p)), ]
  expect_message(x <- sfa:::.as_panel_data(sh, "name", "year"), "sorted")
  ix <- attr(x, "index")
  expect_identical(
    order(as.integer(ix[[1]]), as.integer(ix[[2]])),
    seq_len(nrow(x))
  )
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
  for (spec in list(list("FD", y_fd ~ x_fd | z_fd), list(
    "TFE_WMLE",
    y_tfe ~ x1_w + x2_w
  ))) {
    f1 <- suppressWarnings(suppressMessages(
      psfm(spec[[2]],
        model_name = spec[[1]], data = P$p, individual = "name",
        time = "year"
      )
    ))
    f2 <- suppressWarnings(suppressMessages(
      psfm(spec[[2]],
        model_name = spec[[1]], data = sh, individual = "name",
        time = "year"
      )
    ))
    e1 <- f1$exp_u_hat[match(key(f2), key(f1))]
    expect_equal(as.numeric(f2$exp_u_hat), as.numeric(e1),
      tolerance = 1e-4,
      info = spec[[1]]
    )
  }
})

test_that("rows with a missing individual or time are dropped with a warning", {
  P <- .dp_panel()
  a <- P$df
  a$name[3] <- NA
  expect_warning(f <- psfm(y_ssfe ~ x1 + x2,
    model_name = "SSFE", data = a,
    individual = "name", time = "year"
  ), "missing `name`")
  expect_equal(nrow(f$data), nrow(a) - 1L)
  expect_false(anyNA(f$exp_u_hat))
  b <- P$df
  b$year[7] <- NA
  expect_warning(f <- psfm(y_ssfe ~ x1 + x2,
    model_name = "CSS", data = b,
    individual = "name", time = "year"
  ), "missing `name` or `year`")
  expect_equal(nrow(f$data), nrow(b) - 1L)
  b$name <- NA
  expect_error(psfm(y_ssfe ~ x1 + x2,
    model_name = "SSFE", data = b,
    individual = "name", time = "year"
  ), "every row")
})

test_that("non-numeric period labels are numbered by position", {
  P <- .dp_panel()
  df <- P$df
  df$per <- paste0("p", df$year)
  f_num <- psfm(y_bc92 ~ x1 + x2,
    model_name = "CSS", data = df,
    individual = "name", time = "year"
  )
  f_lab <- psfm(y_bc92 ~ x1 + x2,
    model_name = "CSS", data = df,
    individual = "name", time = "per"
  )
  expect_equal(f_lab$out[, "par"], f_num$out[, "par"], tolerance = 1e-10)
  expect_equal(sfa:::.panel_time_numeric(factor(c("2003", "2001"))), c(
    2003,
    2001
  ))
  expect_equal(sfa:::.panel_time_numeric(c("q2", "q1", "q3")), c(2, 1, 3))
})

test_that("period labels are numbered in time order, not alphabetically", {
  tn <- sfa:::.panel_time_numeric
  expect_equal(tn(c("t1", "t2", "t10", "t2")), c(1, 2, 3, 2))
  expect_equal(tn(factor(c("t10", "t9", "t1"))), c(3, 2, 1))
  expect_equal(tn(c("2002Q1", "2001Q4", "2001Q10")), c(3, 1, 2))
  expect_equal(
    tn(factor(c("Feb", "Jan", "Mar"), levels = c("Jan", "Feb", "Mar"))),
    c(2, 1, 3)
  )
  expect_equal(
    tn(factor(c("b", "a"), levels = c("b", "a"), ordered = TRUE)),
    c(1, 2)
  )
  d <- as.Date(c("2001-03-01", "2001-01-01"))
  expect_equal(tn(d), as.numeric(d))
  expect_error(tn(c("Jan", "Feb", "Mar")), "time order cannot be inferred")
})

test_that("CSS with t1..t12 labels matches the numeric fit", {
  P <- .dp_panel(t = 12, N = 25)
  df <- P$df
  df$per <- paste0("t", df$year)
  f_num <- psfm(y_bc92 ~ x1 + x2,
    model_name = "CSS", data = df,
    individual = "name", time = "year"
  )
  f_lab <- psfm(y_bc92 ~ x1 + x2,
    model_name = "CSS", data = df,
    individual = "name", time = "per"
  )
  expect_equal(f_lab$out[, "par"], f_num$out[, "par"], tolerance = 1e-10)
})

test_that("BC92 with non-numeric period labels matches the numeric fit", {
  skip_on_cran()
  P <- .dp_panel()
  df <- P$df
  df$per <- paste0("p", df$year)
  f_num <- suppressWarnings(psfm(y_bc92 ~ x1 + x2,
    model_name = "BC92", data = df,
    individual = "name", time = "year"
  ))
  f_lab <- suppressWarnings(psfm(y_bc92 ~ x1 + x2,
    model_name = "BC92", data = df,
    individual = "name", time = "per"
  ))
  expect_equal(f_lab$out[, "par"], f_num$out[, "par"], tolerance = 1e-4)
  expect_gt(abs(f_lab$out["time", "par"]), 0.01)
})

test_that("FD and BC92 with t1..t12 labels match the numeric fit", {
  skip_on_cran()
  P <- .dp_panel(t = 12, N = 25)
  df <- P$df
  df$per <- paste0("t", df$year)
  fit <- function(f, m, tm, dat = df) {
    suppressMessages(suppressWarnings(
      psfm(f,
        model_name = m, data = dat, individual = "name", time = tm,
        PSopt = FALSE
      )
    ))
  }
  for (m in c("FD", "BC92")) {
    f <- if (m == "FD") y_fd ~ x_fd | z_fd else y_bc92 ~ x1 + x2
    expect_equal(fit(f, m, "per")$out[, "par"], fit(f, m, "year")$out[, "par"],
      tolerance = 1e-10, info = m
    )
  }
  pd <- plm::pdata.frame(df, index = c("name", "per"))
  f_pd <- suppressMessages(suppressWarnings(
    psfm(y_fd ~ x_fd | z_fd, model_name = "FD", data = pd, PSopt = FALSE)
  ))
  expect_equal(
    f_pd$out[, "par"],
    fit(y_fd ~ x_fd | z_fd, "FD", "year")$out[, "par"],
    tolerance = 1e-10
  )
})

test_that("psfm(y ~ .) does not take the panel index columns as regressors", {
  d <- .rpe_a_panel()[, c("name", "year", "y_tre", "x1", "x2")]
  dot <- psfm(y_tre ~ ., "SSRE", data = d, individual = "name", time = "year")
  ref <- psfm(y_tre ~ x1 + x2, "SSRE",
    data = d, individual = "name",
    time = "year"
  )
  expect_identical(rownames(dot$out), c("(Intercept)", "x1", "x2"))
  expect_equal(dot$out, ref$out)

  ## Without `time`, plm's index adds a column "time" of its own.
  d2 <- d[, c("name", "y_tre", "x1", "x2")]
  dot2 <- psfm(y_tre ~ ., "SSFE", data = d2, individual = "name")
  expect_identical(rownames(dot2$out), c("x1", "x2"))

  ## A pdata.frame's index, and the variance segments, are left alone.
  pd <- plm::pdata.frame(d, c("name", "year"))
  dot3 <- psfm(y_tre ~ ., "SSRE", data = pd)
  expect_equal(dot3$out, ref$out)
  f <- sfa:::.expand_dot_panel(log(y_tre) ~ . | x1 | x2, d, c("name", "year"))
  expect_identical(paste(deparse(f), collapse = ""), paste0(
    "log(y_tre) ~ ",
    "x1 + x2 | x1 | x2"
  ))
})

test_that("the models that need periods warn when `time` is left out", {
  period_models <- c("BC92", "K1990", "K1990modified", "CSS", "LS", "KSS")
  for (m in period_models) {
    expect_warning(.warn_row_order_periods(m), "no `time` was given",
      fixed = TRUE
    )
  }
  for (m in setdiff(eval(formals(psfm)$model_name), period_models)) {
    expect_no_warning(.warn_row_order_periods(m))
  }
})

test_that("psfm() warns on row-order periods only when it uses them", {
  row_order <- "no `time` was given"
  expect_warning(
    fit_idx(df_idx, individual = "name", model_name = "CSS"),
    row_order,
    fixed = TRUE
  )
  ## `time`, or a pdata.frame's own index, supplies the periods.
  expect_no_warning(
    fit_idx(df_idx, individual = "name", time = "year", model_name = "CSS"),
    message = row_order
  )
  expect_no_warning(fit_idx(pd_idx, model_name = "CSS"), message = row_order)
  ## PL80's inefficiency is time-invariant, so the period does not matter.
  expect_no_warning(
    fit_idx(df_idx, individual = "name", model_name = "PL80"),
    message = row_order
  )
})

test_that("row-order periods are wrong when units enter late", {
  d <- df_idx[!(df_idx$name %in% unique(df_idx$name)[1:10] &
    df_idx$year %in% sort(unique(df_idx$year))[1:2]), ]
  t_row <- stats::ave(seq_len(nrow(d)), d$name, FUN = seq_along)
  d$row <- t_row
  fit <- function(time) {
    f <- suppressWarnings(
      fit_idx(d, individual = "name", time = time, model_name = "BC92")
    )
    coef(f)
  }
  by_row <- fit(NULL)
  ## No `time` is the same fit as numbering the rows, and not the right one.
  expect_equal(by_row, fit("row"))
  expect_gt(max(abs(by_row - fit("year"))), 1e-3)
})
