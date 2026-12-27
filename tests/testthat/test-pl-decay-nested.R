## BC92 and K1990 could end below PL80, the model they contain, depending on
## the units of y, with no warning (#286).
test_that("BC92 and K1990 reach the PL80 fit they nest in any units of y", {
  skip_on_cran()
  fit <- function(seed, k, model) {
    set.seed(seed)
    N <- 40
    Ti <- sample(3:6, N, TRUE)
    id <- rep(1:N, Ti)
    n <- length(id)
    d <- data.frame(id = id, tt = sequence(Ti), x = rnorm(n))
    d$y <- 1 + 0.5 * d$x + rnorm(n, 0, 0.15) - abs(rnorm(n, 0, 0.3)) +
      rep(rnorm(N, 0, 0.1), Ti)
    d$y <- k * d$y
    f <- suppressWarnings(psfm(y ~ x,
      data = d, model_name = model,
      individual = "id", time = "tt"
    ))
    as.numeric(logLik(f)) + n * log(k)
  }
  pl <- fit(801, 10, "PL80")
  expect_gt(fit(801, 10, "BC92"), pl - 1e-6)
  pl <- fit(805, 10, "PL80")
  expect_gt(fit(805, 10, "K1990"), pl - 1e-6)
})
