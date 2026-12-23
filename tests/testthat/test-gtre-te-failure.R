## Gap A36. One firm whose efficiency posterior could not be computed turned
## into stop(), so the whole GTRE_Z fit was lost. That firm gets NA
## efficiencies and a warning, and the estimates are returned.

test_that("a firm with a non-finite posterior is NA only when allowed", {
  e <- list(c(-0.2, 0.1), c(NA, -0.3), c(-0.5, -0.4))
  te <- .gtre_csn_te(e, rep(2L, 3L), 0.6, 0.3, 0.2, 0.4, na_on_failure = TRUE)
  expect_identical(te$failed, 2L)
  expect_identical(is.na(te$H), c(FALSE, TRUE, FALSE))
  expect_identical(is.na(te$U), rep(c(FALSE, TRUE, FALSE), each = 2L))
  expect_error(.gtre_csn_te(e, rep(2L, 3L), 0.6, 0.3, 0.2, 0.4), "firm 2")
})

test_that(paste0(
  "GTRE_Z returns its fit with NA efficiencies for a firm ",
  "whose posterior cannot be computed"
), {
  skip_on_cran()
  ns <- asNamespace("sfa")
  orig <- get(".gtre_csn_te", envir = ns)
  on.exit(assignInNamespace(".gtre_csn_te", orig, ns = "sfa"), add = TRUE)
  failing <- function(e_i, ...) {
    e_i[[9]][1] <- NA
    orig(e_i, ...)
  }
  assignInNamespace(".gtre_csn_te", failing, ns = "sfa")

  d <- as.data.frame(data_gen_p(
    t = 5, N = 60, rand = 11, sig_u = 1, sig_v = 0.3,
    sig_r = 0.2, sig_h = 0.4, cons = 0.5, beta1 = 0.5, beta2 = 0.5
  ))
  w <- character(0)
  f <- withCallingHandlers(
    psfm(y_gtre_z ~ x1 + x2 | z_gtre | zp_gtre,
      model_name = "GTRE_Z", data = d,
      individual = "name", halton_num = 30, rand.gtre = 7
    ),
    warning = function(cnd) {
      w <<- c(w, conditionMessage(cnd))
      invokeRestart("muffleWarning")
    }
  )
  rows9 <- which(as.character(d$name) == as.character(unique(d$name)[9]))
  expect_true(all(is.finite(f$coefficients)))
  expect_true(all(is.na(f$U[rows9])))
  expect_true(all(is.finite(f$U[-rows9])))
  expect_length(f$H, 60L)
  expect_true(is.na(f$H[9]))
  expect_true(all(is.finite(f$H[-9])))
  expect_true(any(grepl("firm\\(s\\) 9", w)))
})
