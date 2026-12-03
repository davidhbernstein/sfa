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
  msg <- "`time` column 't' was not found in `data`. Available columns: name, year"
  for (d in list(pd_idx, df_idx)) {
    for (m in c("PL80", "BC92", "K1990", "K1990modified", "CSS", "TRE")) {
      expect_error(
        fit_idx(d, individual = "name", time = "t", model_name = m),
        msg, fixed = TRUE
      )
    }
  }
})

test_that("an `individual` column missing from `data` is an error naming it", {
  msg <- "`individual` column 'nm' was not found in `data`. Available columns: name, year"
  for (d in list(pd_idx, df_idx)) {
    for (m in c("BC92", "TRE", "SSFE")) {
      expect_error(fit_idx(d, individual = "nm", model_name = m), msg, fixed = TRUE)
    }
    expect_error(
      suppressWarnings(fit_idx(d, individual = "nm", model_name = "GTRE")),
      msg, fixed = TRUE
    )
  }
})

test_that("`individual` and `time` must each be a single character string", {
  for (d in list(pd_idx, df_idx)) {
    expect_error(fit_idx(d, individual = "name", time = c("year", "cons")),
      "`time` must be a single column name", fixed = TRUE)
    expect_error(fit_idx(d, individual = "name", time = 2),
      "`time` must be a single column name", fixed = TRUE)
    expect_error(fit_idx(d, individual = 1),
      "`individual` must be a single column name", fixed = TRUE)
  }
})

test_that("an indexed panel whose columns exist is passed through untouched", {
  expect_identical(sfa:::.as_panel_data(pd_idx, "name", "year"), pd_idx)
  expect_identical(sfa:::.as_panel_data(pd_idx, "name"), pd_idx)
})
