## #274: a unit with two rows in one period is refused by name.
dup_panel <- function() {
  set.seed(69)
  d <- data.frame(id = rep(1:20, each = 4), tt = rep(1:4, 20), x = rnorm(80))
  d$y <- 1 + 0.5 * d$x + rnorm(80, 0, 0.2) - abs(rnorm(80, 0, 0.4))
  rbind(d, d[3, ])
}

fit_dup <- function(d, m, ...) {
  f <- function() psfm(y ~ x, data = d, model_name = m, ...)
  suppressWarnings(suppressMessages(f()))
}

test_that("psfm() names a duplicated unit-period cell", {
  dd <- dup_panel()
  msg <- "unit `id` = 1 appears 2 times in period `tt` = 3"
  for (m in c("TRE", "BC92", "SSFE", "SSRE", "CSS")) {
    expect_error(fit_dup(dd, m, individual = "id", time = "tt"), msg,
      fixed = TRUE, info = m
    )
  }
})

test_that("a pdata.frame with a duplicated cell is refused too", {
  skip_if_not_installed("plm")
  dd <- suppressWarnings(plm::pdata.frame(dup_panel(), index = c("id", "tt")))
  expect_error(fit_dup(dd, "TRE"), "appears 2 times in period", fixed = TRUE)
})

test_that("without `time` the check does not apply", {
  skip_on_cran()
  f <- fit_dup(dup_panel()[-81, ], "TRE", individual = "id")
  expect_equal(nobs(f), 80L)
})
