# Data generators shared by tests in several files.
.rp2_data <- function(n = 400) {
  set.seed(3)
  x1 <- rnorm(n)
  x2 <- runif(n)
  data.frame(
    y = 1 + 0.5 * x1 + 0.5 * x2 + rnorm(n, sd = 0.3) - abs(rnorm(n)),
    x1, x2
  )
}

.rp2_panel <- function(N = 40, n_t = 5) {
  set.seed(4)
  id <- rep(seq_len(N), each = n_t)
  t <- rep(seq_len(n_t), N)
  x <- rnorm(N * n_t)
  z <- rnorm(N * n_t)
  zi <- rep(rnorm(N), each = n_t)
  data.frame(id, t, x, z, zi,
    y = 1 + 0.5 * x + rnorm(N * n_t, sd = 0.2) - abs(rnorm(N * n_t,
      sd = 0.4
    )) * exp(0.3 * z)
  )
}

rp_a_data <- function(seed) {
  set.seed(seed)
  n <- 300
  x <- runif(n)
  u <- rexp(n, 1 / 0.4)
  y <- 1 + 0.5 * x + rnorm(n, 0, 0.25) - u
  data.frame(y = y, yc = -y, x = x)
}

.rpc_b <- function(N = 30, rand = 7, t = 5) {
  as.data.frame(data_gen_p(
    t = t, N = N, rand = rand, sig_u = 1, sig_v = 0.3,
    sig_r = 0.2, sig_h = 0.4, cons = 0.5, beta1 = 0.5, beta2 = 0.5
  ))
}

## ---- ivsfm() --------------------------------------------------------------

.rp3d_iv <- function(n = 400, rho = 0.7, seed = 3) {
  set.seed(seed)
  w1 <- rnorm(n)
  x1 <- rnorm(n)
  xi <- rnorm(n)
  v <- 0.3 * (rho * xi + sqrt(1 - rho^2) * rnorm(n))
  x2 <- 0.8 * w1 + xi
  u <- abs(rnorm(n, 0, 0.6))
  data.frame(
    y = 1 + 0.5 * x1 + 0.5 * x2 + v - u, yc = 1 + 0.5 * x1 + 0.5 * x2 + v + u,
    x1, x2, w1
  )
}

.rpe_data <- function(n = 300, seed = 11) {
  set.seed(seed)
  x <- rnorm(n)
  w <- rnorm(n)
  z <- rnorm(n)
  u <- abs(rnorm(n, 0, 0.6))
  v <- rnorm(n, 0, 0.3)
  data.frame(
    x = x, w = w, z = z, yp = 1 + 0.5 * x + v - u,
    yc = 1 + 0.5 * x + v + u
  )
}

rp_m_data <- function(seed, n = 200) {
  set.seed(seed)
  x <- rnorm(n)
  y <- 1 + 0.5 * x + rnorm(n, 0, 0.3) - abs(rnorm(n, 0, 0.6))
  data.frame(y = y, x = x)
}

.dp_panel <- function(t = 5, N = 40, rand = 11) {
  d <- data_gen_p(
    t = t, N = N, rand = rand, sig_u = 0.5, sig_v = 0.25,
    sig_r = 0.3, sig_h = 0.4, cons = 1, beta1 = 0.5, beta2 = 0.3, mu = 0.5
  )
  df <- as.data.frame(d)
  df$name <- as.integer(as.character(df$name))
  df$year <- as.integer(as.character(df$year))
  list(p = d, df = df)
}

.rpdt_cs <- function(n = 300, seed = 1) {
  set.seed(seed)
  x1 <- stats::rnorm(n)
  z <- stats::rnorm(n)
  u <- abs(stats::rnorm(n))
  y <- 1 + 0.5 * x1 + stats::rnorm(n, 0, 0.5) - u
  data.frame(y = y, x1 = x1, z = z)
}

.rpe_a_panel <- function(t = 6, N = 40, rand = 1) {
  as.data.frame(data_gen_p(
    t = t, N = N, rand = rand, sig_u = .5, sig_v = .2,
    sig_r = .3, sig_h = .3, cons = 1, beta1 = .5, beta2 = .3
  ))
}

## Units: dividing y (and x) by k leaves the fit the same up to the units, and
## shifts the log-likelihood by n log(k). These fits used to stop at absolute
## floors or starts tuned to y of order one.
.rpe_a_units <- function() {
  as.data.frame(data_gen_p(
    t = 5, N = 60, rand = 3, sig_u = .5, sig_v = .2,
    sig_r = .3, sig_h = .3, cons = 1, beta1 = .5, beta2 = .3, mu = .2,
    rho_mvtn = .5
  ))
}
