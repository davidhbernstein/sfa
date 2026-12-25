## sfm(orientation = "input"): input-oriented technical inefficiency,
## ln y = f(ln x - eta) + v, eta >= 0 (Kumbhakar, Wang and Horncastle 2015,
## sections 3.5 and 4.2).

## Per-observation translog pieces: g_i = sum_j df/dl_j, the local returns to
## scale, and Psi = sum_j sum_k d2f/dl_j dl_k, with the squares entered as
## I(l^2) and the cross products as l_j:l_k.
.io_translog_g <- function(beta, L, inputs) {
  g <- rep(0, nrow(L))
  psi <- 0
  for (j in inputs) {
    g <- g + beta[[j]] + 2 * beta[[paste0("I(", j, "^2)")]] * L[, j]
    psi <- psi + 2 * beta[[paste0("I(", j, "^2)")]]
    for (k in setdiff(inputs, j)) {
      nm <- .io_cross_name(j, k, names(beta))
      g <- g + beta[[nm]] * L[, k]
      psi <- psi + beta[[nm]]
    }
  }
  list(g = g, psi = psi)
}
.io_cross_name <- function(j, k, nms) {
  a <- paste0(j, ":", k)
  if (a %in% nms) a else paste0(k, ":", j)
}

## sigma_v and the inefficiency scale from the output model's parameter layout.
.io_scales <- function(model_name, s) {
  s <- unname(s)
  if (identical(model_name, "NHN")) {
    lam <- s[1]
    sig <- s[2]
    c(sv = sig / sqrt(1 + lam^2), su = lam * sig / sqrt(1 + lam^2))
  } else {
    c(sv = s[1], su = s[2])
  }
}

## log f(e_i) = log of the integral of phi_v(e + eta g - Psi eta^2 / 2) f(eta)
## over the eta >= 0 where the frontier still falls in eta (below g / Psi when
## Psi, g > 0), for eta half-normal (scale su) or exponential (mean su).
## Gauss-Legendre, Q nodes a panel, on panels doubling out from the mode.
.io_quad <- function(model_name, e, g, psi, sv, su, Q = 20L) {
  n <- length(e)
  nhn <- identical(model_name, "NHN")
  lk <- function(eta) {
    stats::dnorm(e + eta * g - 0.5 * psi * eta^2, sd = sv, log = TRUE) +
      if (nhn) {
        log(2) + stats::dnorm(eta, sd = su, log = TRUE)
      } else {
        -log(su) - eta / su
      }
  }
  ## The mode at Psi = 0, refined by Newton steps, and the curvature scale.
  m <- if (nhn) {
    -e * g * su^2 / (g^2 * su^2 + sv^2)
  } else {
    (-e * g - sv^2 / su) / g^2
  }
  top <- ifelse(psi > 0 & g > 0, g / psi, Inf)
  m <- pmin(pmax(m, 0), 0.999 * top)
  for (k in 1:4) {
    h <- 1e-5 * (abs(m) + su)
    d1 <- (lk(m + h) - lk(m - h)) / (2 * h)
    d2 <- (lk(m + h) - 2 * lk(m) + lk(m - h)) / h^2
    step <- ifelse(is.finite(d1 / d2) & d2 < 0, -d1 / d2, 0)
    m <- pmin(pmax(m + step, 0), 0.999 * top)
  }
  s <- 1 / sqrt(pmax(g^2 / sv^2 + 1 / su^2, 1e-300))
  ed <- c(-(2^(14:1) - 1), 0, 2^(1:14) - 1)
  E <- pmin(pmax(outer(m, rep(1, length(ed))) + outer(s, ed), 0), top)
  P <- length(ed) - 1L
  W <- E[, -1L, drop = FALSE] - E[, -(P + 1L), drop = FALSE]
  gl <- .gauss_legendre_01(Q)
  ip <- rep(seq_len(P), each = Q)
  nodes <- matrix(rep(gl$nodes, P), n, P * Q, byrow = TRUE)
  weights <- matrix(rep(gl$weights, P), n, P * Q, byrow = TRUE)
  eta <- E[, ip, drop = FALSE] + W[, ip, drop = FALSE] * nodes
  v <- lk(eta) + log(W[, ip, drop = FALSE] * weights)
  v[!is.finite(v)] <- -Inf
  mx <- apply(v, 1L, max)
  w <- exp(v - mx)
  tot <- rowSums(w)
  list(ll = mx + log(tot), w = w / tot, eta = eta)
}

## The same log density by integrate(), for checking the node count.
.io_logf_integrate <- function(model_name, e, g, psi, sv, su) {
  fe <- if (identical(model_name, "NHN")) {
    function(eta) log(2) + stats::dnorm(eta, sd = su, log = TRUE)
  } else {
    function(eta) stats::dexp(eta, 1 / su, log = TRUE)
  }
  vapply(seq_along(e), function(i) {
    lk <- function(eta) {
      stats::dnorm(e[i] + eta * g[i] - 0.5 * psi * eta^2, sd = sv, log = TRUE) +
        fe(eta)
    }
    hi <- su * 60 + 2 * abs(e[i]) / max(abs(g[i]), 1e-8)
    if (psi > 0 && g[i] > 0) hi <- min(hi, g[i] / psi)
    s <- 1 / sqrt(g[i]^2 / sv^2 + 1 / su^2)
    m <- stats::optimize(lk, c(0, hi), maximum = TRUE)$maximum
    if (lk(0) > lk(m)) m <- 0
    br <- c(
      0, m + s * c(-1000, -100, -10, -1, 0, 1, 10, 100, 1000),
      sv / max(abs(g[i]), 1e-8) * 10^(-4:3), hi
    )
    br <- sort(unique(pmin(pmax(br, 0), hi)))
    lm <- max(lk(br), lk(m))
    f <- function(eta) exp(lk(eta) - lm)
    v <- tryCatch(
      sum(vapply(seq_len(length(br) - 1L), function(k) {
        stats::integrate(f, br[k], br[k + 1L],
          rel.tol = 1e-12, subdivisions = 2000L
        )$value
      }, 1)),
      error = function(err) NA_real_
    )
    lm + log(v)
  }, numeric(1))
}

.sfm_input <- function(call, env, model_name, frontier, inputs) {
  pre <- "sfm(orientation = \"input\"): "
  if (!(model_name %in% c("NHN", "NE"))) {
    stop(pre, "covers model_name \"NHN\" and \"NE\" (half-normal and ",
      "exponential eta), not ", dQuote(model_name, FALSE), ".",
      call. = FALSE
    )
  }
  inefdec <- if (is.null(call$inefdec)) TRUE else eval(call$inefdec, env)
  if (!isTRUE(inefdec)) {
    stop(pre, "covers production frontiers only (inefdec = TRUE). A cost ",
      "frontier is not available yet.",
      call. = FALSE
    )
  }
  bad <- intersect(names(call), c(
    "vhet", "uhet", "muhet", "scaling", "shapehet", "weights", "robust",
    "estimator", "start_from", "start_val", "Nsim", "z_link", "cols_boot",
    "rand.cols", "integration", "corner", "upper", "use.nlminb", "use.bobyqa",
    "PSopt"
  ))
  if (length(bad)) {
    stop(pre, "does not support ", paste0("`", bad, "`", collapse = ", "),
      " in this version.",
      call. = FALSE
    )
  }
  formula <- eval(call$formula, env)
  if (length(formula) != 3L ||
    any(grepl("|", deparse(formula[[3L]]), fixed = TRUE))) {
    stop(pre, "needs a one-part formula, y ~ inputs + other terms, with no ",
      "`|` segment.",
      call. = FALSE
    )
  }
  if (!is.character(inputs) || !length(inputs) || anyNA(inputs) ||
    anyDuplicated(inputs)) {
    stop(pre, "`inputs` must name the log inputs, as a character vector, ",
      "e.g. inputs = c(\"lx1\", \"lx2\").",
      call. = FALSE
    )
  }
  tl <- attr(stats::terms(formula), "term.labels")
  miss <- setdiff(inputs, tl)
  if (length(miss)) {
    stop(pre, "every name in `inputs` must be a term of the formula as ",
      "written; ", paste(dQuote(miss, FALSE), collapse = ", "), " is not.",
      call. = FALSE
    )
  }
  data <- eval(call$data, env)
  for (j in inputs) {
    if (!is.numeric(data[[j]])) {
      stop(pre, "input ", dQuote(j, FALSE),
        " must be a numeric column of `data`.",
        call. = FALSE
      )
    }
  }

  ## The output fit of the same frontier: the Cobb-Douglas answer, and the
  ## translog's start.
  fml <- formula
  if (identical(frontier, "translog")) {
    sq <- paste0("I(", inputs, "^2)")
    cr <- if (length(inputs) > 1L) {
      cm <- utils::combn(inputs, 2L)
      paste0(cm[1L, ], ":", cm[2L, ])
    }
    fml <- stats::reformulate(c(tl, sq, cr),
      response = formula[[2L]],
      intercept = attr(stats::terms(formula), "intercept") == 1L
    )
    environment(fml) <- environment(formula)
  }
  oc <- call
  oc$orientation <- NULL
  oc$frontier <- NULL
  oc$inputs <- NULL
  oc$formula <- fml
  oc[[1L]] <- sfm
  fo <- eval(oc, env)
  beta <- fo$out[, "par"]

  if (identical(frontier, "asis")) {
    r <- sum(beta[inputs])
    if (!is.finite(r) || r <= 0) {
      stop(pre, "the Cobb-Douglas returns to scale, the sum of the input ",
        "slopes, is ", signif(r, 4), ". Input orientation needs it positive.",
        call. = FALSE
      )
    }
    ## eta = u / r, so its posterior is the output posterior scaled by 1 / r.
    post <- fo$u_posterior
    ms <- as.numeric(post$mu_star) / r
    ss <- rep_len(as.numeric(post$sigma_star), length(ms)) / r
    eta_hat <- .jlms_u(ms, ss)
    fo$exp_u_hat <- .te_battese_coelli(ms, ss)
    fo$u_hat <- eta_hat
    if (!is.null(fo$med_u_hat)) fo$med_u_hat <- fo$med_u_hat / r
    fo$u_posterior <- list(mu_star = ms, sigma_star = ss)
    fo$eta_hat <- eta_hat
    fo$u_equiv <- r * eta_hat
    fo$returns_to_scale <- r
    fo$orientation <- "input"
    fo$frontier <- "asis"
    fo$inputs <- inputs
    fo$call <- call
    return(fo)
  }

  ## Translog: maximise the input-oriented likelihood from the output fit.
  mf <- stats::model.frame(fml, data = data, na.action = stats::na.omit)
  X <- stats::model.matrix(fml, mf)
  y <- stats::model.response(mf)
  L <- as.matrix(mf[, inputs, drop = FALSE])
  if (nrow(X) != fo$nobs || !identical(colnames(X), names(beta)[-(1:2)])) {
    stop(pre, "internal error: the translog design does not line up with ",
      "the output fit.",
      call. = FALSE
    )
  }
  pnm <- names(beta)
  pieces <- function(p) {
    b <- stats::setNames(p[-(1:2)], pnm[-(1:2)])
    tg <- .io_translog_g(b, L, inputs)
    list(
      e = as.numeric(y - X %*% b), g = tg$g, psi = tg$psi,
      sc = .io_scales(model_name, p[1:2])
    )
  }
  quad_ll <- function(pc, idx, Q) {
    .io_quad(
      model_name, pc$e[idx], pc$g[idx], pc$psi, pc$sc[["sv"]],
      pc$sc[["su"]], Q
    )$ll
  }
  nll_at <- function(p, Q) {
    if (any(p[1:2] <= 0)) {
      return(Inf)
    }
    pc <- pieces(p)
    v <- -sum(quad_ll(pc, seq_along(pc$e), Q))
    if (is.finite(v)) v else Inf
  }
  ## Nodes a panel: the smallest that matches integrate() to 1e-6 in every
  ## log density checked.
  pick_nodes <- function(p) {
    pc <- pieces(p)
    n_chk <- min(length(pc$e), 200L)
    idx <- unique(round(seq(1, length(pc$e), length.out = n_chk)))
    ref <- .io_logf_integrate(
      model_name, pc$e[idx], pc$g[idx], pc$psi, pc$sc[["sv"]], pc$sc[["su"]]
    )
    for (Q in c(10L, 20L, 40L)) {
      err <- max(abs(quad_ll(pc, idx, Q) - ref), na.rm = TRUE)
      if (is.finite(err) && err < 1e-6) {
        return(list(Q = Q, err = err))
      }
    }
    list(Q = 40L, err = err)
  }
  fit_at <- function(p0, Q) {
    z0 <- c(log(p0[1:2]), p0[-(1:2)])
    fz <- function(z) nll_at(c(exp(z[1:2]), z[-(1:2)]), Q)
    o <- stats::optim(z0, fz,
      method = "BFGS", control = list(maxit = 2000, reltol = 1e-12)
    )
    o2 <- stats::nlminb(o$par, fz,
      control = list(eval.max = 2000, iter.max = 1000)
    )
    better <- is.finite(o2$objective) && o2$objective < o$value
    z <- if (better) o2$par else o$par
    c(exp(z[1:2]), z[-(1:2)])
  }
  p0 <- stats::setNames(as.numeric(beta), pnm)
  qc <- pick_nodes(p0)
  p <- fit_at(p0, qc$Q)
  qc2 <- pick_nodes(p)
  if (qc2$Q > qc$Q) {
    qc <- qc2
    p <- fit_at(p, qc$Q)
    qc2 <- pick_nodes(p)
  }
  Q <- qc$Q
  if (qc2$err >= 1e-6) {
    warning(pre, "40 Gauss-Legendre nodes a panel leave a log-density error ",
      "of ", signif(qc2$err, 3), " against integrate() at the estimate; read ",
      "the estimates with care.",
      call. = FALSE
    )
  }
  names(p) <- pnm
  value <- nll_at(p, Q)
  H <- tryCatch(stats::optimHess(p, function(q) nll_at(q, Q)),
    error = function(err) NULL
  )
  se <- if (is.null(H)) {
    rep(NA_real_, length(p))
  } else {
    tryCatch(suppressWarnings(sqrt(diag(solve(H)))),
      error = function(err) rep(NA_real_, length(p))
    )
  }
  names(se) <- pnm

  pc <- pieces(p)
  qd <- .io_quad(
    model_name, pc$e, pc$g, pc$psi, pc$sc[["sv"]], pc$sc[["su"]], Q
  )
  eta_hat <- rowSums(qd$w * qd$eta)
  exp_eta <- rowSums(qd$w * exp(-qd$eta))
  ## Monotone along the path: g - Psi eta > 0 from eta = 0 to the 99th
  ## percentile of eta.
  eta_hi <- pc$sc[["su"]] *
    if (identical(model_name, "NHN")) stats::qnorm(0.995) else log(100)
  nonmono <- sum(pc$g <= 0 | pc$g - pc$psi * eta_hi <= 0)
  if (nonmono > 0) {
    warning(pre, "the fitted translog is not monotone in the inputs at ",
      nonmono, " of ", length(pc$g), " observations: more of every input ",
      "lowers output somewhere between eta = 0 and the 99th percentile of ",
      "eta. Their efficiency scores are not clipped; inspect $monotone.",
      call. = FALSE
    )
  }

  out <- cbind(par = p, st_err = se, `t-val` = p / se)
  fo$out <- out
  fo$opt <- list(
    par = p, value = value, counts = NA, convergence = 0L, message = NULL,
    hessian = H
  )
  fo$coefficients <- out[, "par"]
  fo$std.errors <- out[, "st_err"]
  fo$t.values <- out[, "t-val"]
  fo$exp_u_hat <- exp_eta
  fo$u_hat <- eta_hat
  fo$eta_hat <- eta_hat
  fo$u_equiv <- eta_hat * pc$g - 0.5 * pc$psi * eta_hat^2
  fo$returns_to_scale <- pc$g
  fo$translog_psi <- pc$psi
  fo$monotone <- pc$g > 0 & pc$g - pc$psi * eta_hi > 0
  fo$quadrature <- list(nodes = Q, max_error = qc2$err)
  drop <- c("u_posterior", "med_u_hat", "stationarity", "sigma_u_at_bound")
  for (k in drop) fo[[k]] <- NULL
  if (!is.null(fo$objective)) fo$objective <- function(q) nll_at(q, Q)
  fo$orientation <- "input"
  fo$frontier <- "translog"
  fo$inputs <- inputs
  fo$formula <- fml
  fo$call <- call
  fo
}
