## The pipe-count error names the call that takes the segment.

pipe_err <- function(formula, model) {
  tryCatch(sfa:::.check_model_formula_pipes(formula, model),
    error = function(e) conditionMessage(e)
  )
}

test_that("a pipe on a model with a _Z twin names the twin", {
  for (m in c("NHN", "NE", "ZISF", "LCM", "TRE", "GTRE")) {
    msg <- pipe_err(y ~ x1 | z1 + z2, m)
    expect_match(msg, "Invalid formula structure", fixed = TRUE, info = m)
    expect_match(msg, sprintf('model_name = "%s_Z"', m), fixed = TRUE, info = m)
  }
})

test_that("the sfm() models also name muhet, with the user's own variables", {
  for (m in c("NHN", "NE", "NTN")) {
    expect_match(pipe_err(y ~ x1 | z1 + z2, m), "muhet = ~ z1 + z2",
      fixed = TRUE, info = m
    )
  }
  expect_match(pipe_err(y ~ x1 | log(z1), "NTN"), "uhet = ~ log(z1)",
    fixed = TRUE
  )
  expect_no_match(pipe_err(y ~ x1 | z1, "LCM"), "muhet", fixed = TRUE)
})

test_that("no call is suggested where none takes the formula", {
  for (m in c("NR", "NG", "TFE", "BC92")) {
    expect_no_match(pipe_err(y ~ x1 | z1, m), "model_name = ",
      fixed = TRUE,
      info = m
    )
  }
  ## three parts fit no sigma_u-only model
  expect_no_match(pipe_err(y ~ x1 | z1 | z2, "NHN"), "model_name = ",
    fixed = TRUE
  )
  expect_match(pipe_err(y ~ x1 | z1 | z2, "GTRE"), "GTRE_Z", fixed = TRUE)
  ## the suggested calls are ones the check accepts
  expect_true(sfa:::.check_model_formula_pipes(y ~ x1 | z1, "NHN_Z"))
  expect_true(sfa:::.check_model_formula_pipes(y ~ x1 | z1 | z2, "GTRE_Z"))
})
