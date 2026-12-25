## CSS, LS and KSS without `time` read each row's period from row order, and
## now say so, as BC92 and K1990 already did.

.rp_panel <- function(seed = 241, N = 30, n_t = 8) {
  set.seed(seed)
  d <- expand.grid(year = 2001:(2000 + n_t), firm = seq_len(N))
  d$x <- rnorm(nrow(d))
  ai <- runif(N, 0.5, 1.5)[d$firm]
  d$y <- 1 + 0.6 * d$x + (1 + 0.08 * (d$year - 2001)) * ai +
    rnorm(nrow(d), 0, 0.1)
  d
}

test_that("CSS, LS and KSS warn when the period comes from row order", {
  skip_on_cran()
  d <- .rp_panel()
  for (m in c("CSS", "LS", "KSS")) {
    expect_warning(
      psfm(y ~ x, data = d, model_name = m, individual = "firm"),
      "takes each row's period from its position"
    )
    expect_no_warning(psfm(y ~ x,
      data = d, model_name = m, individual = "firm",
      time = "year"
    ))
    expect_no_warning(psfm(y ~ x,
      data = plm::pdata.frame(d, index = c("firm", "year")),
      model_name = m, individual = "firm"
    ))
  }
})

test_that("the warning counts late entrants, and `time` fixes the fit", {
  skip_on_cran()
  d <- .rp_panel()
  d <- d[!(d$firm %% 3 == 0 & d$year < 2004), ]
  for (m in c("CSS", "LS")) {
    expect_warning(
      a <- psfm(y ~ x, data = d, model_name = m, individual = "firm"),
      "10 of 30 units have fewer rows"
    )
    b <- psfm(y ~ x,
      data = d, model_name = m, individual = "firm",
      time = "year"
    )
    ## Row order puts a 2004 entrant's first year in 2001's frontier.
    expect_gt(max(abs(a$exp_u_hat - b$exp_u_hat)), 0.1)
    ## With `time`, each period's best firm is fully efficient.
    expect_true(all(tapply(b$u_hat, d$year, min) < 1e-8))
  }
})
