## Composed-error CDF for every cross-sectional model: a registry of the
## u-density behind each model_name, and one quadrature over u with the noise
## CDF in closed form. See notes/code_history/composed_cdf.md.

## Half-normal scale from the (lambda, sigma) pair NHN and NTN report.
.lam_sig_to_u <- function(lambda, sigma) sigma * lambda / sqrt(1 + lambda^2)
.lam_sig_to_v <- function(lambda, sigma) sigma / sqrt(1 + lambda^2)

## The u-density registry; `par` is the named fit$out[, "par"]. THT, NG, NNAK
## and NLN name their parameters unexpectedly -- see the note before relying on
## a name.
.composed_u_spec <- function(model_name, par) {
  g <- function(nm) {
    if (!nm %in% names(par)) {
      stop(".composed_u_spec(): parameter ", dQuote(nm), " not found on this ",
        "fit for ",
        "model_name = ", dQuote(model_name), ".",
        call. = FALSE
      )
    }
    unname(par[[nm]])
  }
  norm <- function(sv) list(type = "normal", sigma_v = sv, df = NA_real_)
  tnoise <- function(sv, df) list(type = "t", sigma_v = sv, df = df)

  switch(model_name,
    "NHN" = {
      ## The ML fit reports (lambda, sigma); estimator = "cols" reports the
      ## scales themselves.
      if (all(c("sigu", "sigv") %in% names(par))) {
        su <- g("sigu")
        sv <- g("sigv")
      } else {
        lam <- g("lambda")
        sg <- g("sigma")
        su <- .lam_sig_to_u(lam, sg)
        sv <- .lam_sig_to_v(lam, sg)
      }
      list(
        ldens = function(u) log(2) + stats::dnorm(u, 0, su, log = TRUE),
        scale = su, upper = Inf, noise = norm(sv)
      )
    },
    "NTN" = {
      lam <- g("lambda")
      sg <- g("sigma")
      mu <- g("mu")
      su <- .lam_sig_to_u(lam, sg)
      ## u ~ N(mu, su^2) truncated to u >= 0 (Stevenson 1980).
      lden <- stats::pnorm(mu / su, log.p = TRUE)
      list(
        ldens = function(u) stats::dnorm(u, mu, su, log = TRUE) - lden,
        scale = max(su, abs(mu)), upper = Inf, noise = norm(.lam_sig_to_v(
          lam,
          sg
        ))
      )
    },
    "NE" = {
      su <- g("sigu")
      list(
        ldens = function(u) stats::dexp(u, rate = 1 / su, log = TRUE),
        scale = su, upper = Inf, noise = norm(g("sigv"))
      )
    },
    "NR" = {
      ## Rayleigh with scale sigu/sqrt(2), so E[u^2] = sigu^2.
      b <- g("sigu") / sqrt(2)
      list(
        ldens = function(u) log(u) - 2 * log(b) - u^2 / (2 * b^2),
        scale = b, upper = Inf, noise = norm(g("sigv"))
      )
    },
    "NU" = {
      th <- g("theta")
      list(
        ldens = function(u) ifelse(u >= 0 & u <= th, -log(th), -Inf),
        scale = th, upper = th, noise = norm(g("sigv"))
      )
    },
    "NGE" = {
      ## Generalized exponential GE(2, 1/sigu): F(u) = (1 - exp(-u/sigu))^2.
      su <- g("sigu")
      list(
        ldens = function(u) {
          log(2) - log(su) - u / su +
            log(-expm1(-u / su))
        }, scale = su, upper = Inf,
        noise = norm(g("sigv"))
      )
    },
    "NLN" = {
      list(
        ldens = function(u) {
          stats::dlnorm(u,
            meanlog = g("mu"),
            sdlog = g("sigu"), log = TRUE
          )
        },
        scale = exp(g("mu")), upper = Inf, noise = norm(g("sigv"))
      )
    },
    "NW" = {
      list(
        ldens = function(u) {
          stats::dweibull(u,
            shape = g("k"),
            scale = g("sigu"), log = TRUE
          )
        },
        scale = g("sigu"), upper = Inf, noise = norm(g("sigv")),
        power = g("k")
      )
    },
    "NG" = {
      ## `sigu` is the gamma SCALE and `mu` the SHAPE.
      sh <- g("mu")
      sc <- g("sigu")
      list(
        ldens = function(u) {
          stats::dgamma(u,
            shape = sh, scale = sc,
            log = TRUE
          )
        },
        scale = sh * sc, upper = Inf, noise = norm(g("sigv")), power = sh
      )
    },
    "NNAK" = {
      ## u = sqrt(G), G ~ Gamma(shape = m, scale = Omega/m), Omega = sigu^2.
      m <- g("mu")
      Om <- g("sigu")^2
      list(
        ldens = function(u) {
          log(2) + m * log(m) - lgamma(m) - m * log(Om) +
            (2 * m - 1) * log(u) - m * u^2 / Om
        },
        scale = g("sigu"), upper = Inf, noise = norm(g("sigv")),
        power = 2 * m
      )
    },
    "TSL" = {
      ## Truncated skew-Laplace (Wang 2012).
      s <- g("sigu")
      l <- g("lambda")
      list(ldens = function(u) {
        a <- log(2) - u / s
        b <- -(1 + l) * u / s
        log1p(l) - log(2 * l + 1) - log(s) +
          a + log(-expm1(pmin(b - a, -.Machine$double.eps)))
      }, scale = s, upper = Inf, noise = norm(g("sigv")))
    },
    "THT" = {
      ## Tancredi (2002): skew-t, a scale mixture (v and u share one chi-square
      ## divisor), not tHN's t noise plus half-normal; `mix_df` adds a
      ## quadrature over W.
      su <- g("sigu")
      list(
        ldens = function(u) log(2) + stats::dnorm(u, 0, su, log = TRUE),
        scale = su, upper = Inf, noise = norm(g("sigv")), mix_df = g("a")
      )
    },
    "tHN" = {
      su <- g("sigu")
      list(
        ldens = function(u) log(2) + stats::dnorm(u, 0, su, log = TRUE),
        scale = su, upper = Inf, noise = tnoise(g("sigv"), g("nu"))
      )
    },
    stop("pcomposed_model(): no composed-error CDF for model_name = ",
      dQuote(model_name), ". Supported: NHN, NTN, NE, NR, NU, NGE, NLN, NW, ",
      "NG, NNAK, TSL, THT, tHN.",
      call. = FALSE
    )
  )
}

## log F_v(z) for the two noise families, upper or lower tail.
.noise_lcdf <- function(z, noise, lower) {
  if (identical(noise$type, "normal")) {
    stats::pnorm(z, lower.tail = lower, log.p = TRUE)
  } else {
    stats::pt(z, df = noise$df, lower.tail = lower, log.p = TRUE)
  }
}

## Composed-error distribution function for any cross-sectional model.
pcomposed_model <- function(q, model_name, par, inefdec = TRUE,
                            lower.tail = TRUE, log.p = FALSE, n_nodes = 128) {
  if (!is.numeric(q)) stop("`q` must be numeric.", call. = FALSE)
  if (is.null(names(par))) {
    stop("pcomposed_model(): `par` must be NAMED, e.g. fit$out[, \"par\"].",
      call. = FALSE
    )
  }
  if (length(n_nodes) != 1L || !is.finite(n_nodes) || n_nodes < 16) {
    stop("pcomposed_model(): `n_nodes` must be a single number >= 16.",
      call. = FALSE
    )
  }
  sp <- .composed_u_spec(model_name, par)
  sv <- sp$noise$sigma_v
  if (!is.finite(sv) || sv <= 0) {
    stop("pcomposed_model(): the noise scale is not positive on this fit.",
      call. = FALSE
    )
  }
  s <- if (isTRUE(inefdec)) 1 else -1
  sgn <- if (isTRUE(lower.tail)) 1 else -1

  nd <- .composed_u_nodes(sp, n_nodes)

  ## NA stays NA: .logsumexp() drops non-finite terms, which would turn NA
  ## into 0.
  base <- function(qq) {
    r <- .composed_lcdf(as.numeric(qq), sp, s, sgn, n_nodes, nd)
    names(r) <- names(qq)
    r
  }

  out <- if (is.null(sp$mix_df)) {
    base(q)
  } else {
    ## Scale mixture: F(q) = E_W[F_base(q sqrt(W))], W ~ Gamma(a/2, rate a/2),
    ## which has mean 1 -- so the t/(1-t) map at scale 1 sits where the mass is.
    a <- sp$mix_df
    gw <- .gauss_legendre_01(as.integer(n_nodes))
    tw <- gw$nodes
    ww <- tw / (1 - tw)
    lww <- log(gw$weights) - 2 * log1p(-tw) +
      stats::dgamma(ww, shape = a / 2, rate = a / 2, log = TRUE)
    kw <- is.finite(lww)
    lww <- lww[kw]
    ww <- ww[kw]
    lwtot <- .logsumexp(lww)
    sq <- sqrt(ww)
    vapply(q, function(qi) {
      if (is.na(qi)) {
        return(as.numeric(qi))
      }
      .logsumexp(lww + base(qi * sq)) - lwtot
    }, numeric(1))
  }
  if (isTRUE(log.p)) out else exp(out)
}

## Composed-error CDF evaluated from a fitted model.
composed_cdf <- function(object, q = NULL, data = NULL, ...) {
  if (!inherits(object, "sfareg")) {
    stop("`object` must be an \"sfareg\" fit.", call. = FALSE)
  }
  ## One distribution of the composed error per fit: a scale or shape that
  ## varies with covariates gives every observation its own.
  if (!is.null(object$het) || !is.null(object$z_spec) ||
    isTRUE(object$model_name %in% c("NHN_Z", "NE_Z")) ||
    any(startsWith(names(object$out[, "par"]), "shape."))) {
    stop("composed_cdf(): not supported for covariate-dependent scales or ",
      "shapes (the `| z` segment, the _Z models, vhet, uhet, muhet, scaling ",
      "or shapehet), where each observation has its own composed-error ",
      "distribution.",
      call. = FALSE
    )
  }
  if (is.null(q)) {
    q <- .sfa_eps_hat(object, data, parent.frame())
  }
  pcomposed_model(q, object$model_name, object$out[, "par"],
    inefdec = .sfa_inefdec(object), ...
  )
}

## The fitted composed error y - x'beta with the ML (not OLS) coefficients,
## production orientation. Uses the fit's stored `data`, else the call's, if not
## given.
.sfa_eps_hat <- function(object, data = NULL, env = parent.frame()) {
  ## Without this, a latent class fit fell through to the column match below
  ## and stopped with "missing (Intercept), x1, ...", which reads as a bug.
  if (is.character(object$model_name) && startsWith(object$model_name, "LCM")) {
    stop("A latent class fit has one frontier per class, so there is no ",
      "single composed-error residual to test or evaluate. Run the test on ",
      "a single-class sfm() fit of the same data instead.",
      call. = FALSE
    )
  }
  if (is.null(data)) data <- object[["data", exact = TRUE]]
  if (is.null(data)) {
    data <- tryCatch(eval(object$call$data, envir = env),
      error = function(e) NULL
    )
  }
  if (is.null(data)) {
    stop("This needs the data the model was fitted to, and it could not be ",
      "recovered from the fit. Pass `data =` explicitly.",
      call. = FALSE
    )
  }
  data <- as.data.frame(data)
  fx <- stats::formula(Formula::Formula(object$formula), lhs = 1, rhs = 1)
  mf <- stats::model.frame(fx, data = data)
  y <- as.numeric(stats::model.response(mf))
  X <- stats::model.matrix(fx, data = data)
  cf <- object$out[, "par"]
  ix <- .frontier_index(colnames(X), names(cf))
  bn <- names(ix)
  if (length(bn) != ncol(X)) {
    stop(".sfa_eps_hat(): could not match every design column to a fitted ",
      "coefficient; missing ",
      paste(setdiff(colnames(X), names(cf)), collapse = ", "), ".",
      call. = FALSE
    )
  }
  as.numeric(y - X[, bn, drop = FALSE] %*% cf[ix])
}


## Draw n composed errors, production orientation, exactly as the model states
## them -- for gof_test()'s parametric bootstrap.
.composed_rgen <- function(n, model_name, par) {
  g <- function(nm) unname(par[[nm]])
  ## u first, then the noise, because two models make the noise depend on it.
  u <- switch(model_name,
    ## estimator = "cols"/"acols"/"cmle" report the scales themselves.
    "NHN" = abs(stats::rnorm(n, 0, if ("sigu" %in% names(par)) {
      g("sigu")
    } else {
      .lam_sig_to_u(g("lambda"), g("sigma"))
    })),
    "NTN" = {
      su <- .lam_sig_to_u(g("lambda"), g("sigma"))
      mu <- g("mu")
      ## Inverse-CDF draw from N(mu, su^2) truncated below at 0: exact, and
      ## it cannot loop forever the way rejection sampling can when mu << 0.
      lo <- stats::pnorm(0, mu, su)
      stats::qnorm(lo + stats::runif(n) * (1 - lo), mu, su)
    },
    "NE" = stats::rexp(n, rate = 1 / g("sigu")),
    "NR" = (g("sigu") / sqrt(2)) * sqrt(stats::rnorm(n)^2 + stats::rnorm(n)^2),
    "NU" = stats::runif(n, 0, g("theta")),
    "NGE" = -log1p(-sqrt(stats::runif(n))) * g("sigu"),
    "NLN" = stats::rlnorm(n, meanlog = g("mu"), sdlog = g("sigu")),
    "NW" = stats::rweibull(n, shape = g("k"), scale = g("sigu")),
    "NG" = stats::rgamma(n, shape = g("mu"), scale = g("sigu")),
    "NNAK" = sqrt(stats::rgamma(n,
      shape = g("mu"),
      scale = g("sigu")^2 / g("mu")
    )),
    "TSL" = {
      ## F(u) is closed form; invert it on a grid and interpolate, which is
      ## cheaper and steadier than n calls to uniroot().
      s <- g("sigu")
      l <- g("lambda")
      Fu <- function(x) {
        ((1 + l) / (2 * l + 1)) *
          (2 * (1 - exp(-x / s)) - (1 - exp(-(1 + l) * x / s)) / (1 + l))
      }
      grid <- seq(0, s * 60, length.out = 20001)
      Fg <- Fu(grid)
      ## Drop the saturated tail: beyond it F is 1 to machine precision and the
      ## repeated values make approx() collapse ties and warn.
      keep <- !duplicated(Fg) & Fg < 1 - 1e-12
      keep[1] <- TRUE
      stats::approx(Fg[keep], grid[keep], xout = stats::runif(n), rule = 2)$y
    },
    "THT" = abs(stats::rnorm(n, 0, g("sigu"))),
    "tHN" = abs(stats::rnorm(n, 0, g("sigu"))),
    stop(".composed_rgen(): no sampler for model_name = ", dQuote(model_name),
      ".",
      call. = FALSE
    )
  )
  sp <- .composed_u_spec(model_name, par)
  sv <- sp$noise$sigma_v
  eps <- if (identical(sp$noise$type, "t")) {
    sv * stats::rt(n, df = sp$noise$df) - u
  } else {
    stats::rnorm(n, 0, sv) - u
  }
  if (!is.null(sp$mix_df)) {
    ## THT: v and u share ONE chi-square scale factor. Dividing the already
    ## formed difference is what makes it skew-t rather than a convolution.
    eps <- eps / sqrt(stats::rgamma(n,
      shape = sp$mix_df / 2,
      rate = sp$mix_df / 2
    ))
  }
  eps
}


## Production (TRUE) or cost (FALSE) frontier. Everything goes through the one
## resolver, which reports NA rather than guessing (gap A43).
.sfa_inefdec <- function(object) {
  cost <- .is_cost_fit(object)
  if (is.na(cost)) {
    stop(.cost_fit_unknown("this fit"), call. = FALSE)
  }
  !cost
}


## A density that behaves like u^(power - 1) at 0 is singular there when power
## < 1; u = c z^(1 / power) removes it (#265). 1 leaves the rule unchanged.
.composed_power <- function(sp) {
  pw <- sp$power
  if (is.null(pw) || !is.finite(pw) || pw >= 1) 1 else pw
}

## Quadrature nodes and log-weights for the inefficiency term, given a spec
## from .composed_u_spec(). Factored out so the composed CDF and the
## Chen-Wang moment machinery integrate over the SAME nodes.
.composed_u_nodes <- function(sp, n_nodes = 128) {
  gl <- .gauss_legendre_01(as.integer(n_nodes))
  tt <- gl$nodes
  if (is.finite(sp$upper)) {
    ## Bounded support: map straight onto (0, b). The t/(1-t) map would put
    ## half its nodes past the edge and meet a kink at u = b, which is exactly
    ## where Gauss-Legendre stops converging quickly.
    uu <- sp$upper * tt
    lw <- log(gl$weights) + log(sp$upper) + sp$ldens(uu)
  } else {
    ## u = scale * t/(1-t) carries the scale, so the nodes follow the
    ## distribution instead of sitting at fixed absolute values.
    zz <- tt / (1 - tt)
    pw <- .composed_power(sp)
    uu <- sp$scale * zz^(1 / pw)
    lw <- log(gl$weights) + log(sp$scale) - 2 * log1p(-tt) - log(pw) +
      (1 / pw - 1) * log(zz) + sp$ldens(uu)
  }
  keep <- is.finite(lw)
  lw <- lw[keep]
  uu <- uu[keep]
  if (!length(lw)) {
    stop("the inefficiency density underflowed at every quadrature node.",
      call. = FALSE
    )
  }
  ## Renormalise on the quadrature's own total mass rather than assuming 1, so
  ## a slightly under-resolved density cannot bias the result either way.
  list(u = uu, lw = lw, ltot = .logsumexp(lw), w = exp(lw - .logsumexp(lw)))
}


## Composite quadrature, for when the noise CDF is sharper than u's own scale.
## The single mapped rule above places its nodes on u's scale; when sigma_v is
## far smaller (lambda well above 1), Phi((q + s u)/sigma_v) is a near-step at
## u* = -s q, or a fast decay off u = 0, that falls between those nodes, and
## the result was off by tens of percent in the tails (lambda = 30, q = -3:
## 5%; lambda = 10, q = -8: 80%). Here [0, upper) is cut into panels at u*,
## at multiples of sigma_v around it, at the decay scale h0 near 0 (and hU
## below a finite bound) and at multiples of u's scale, each with its own
## Gauss-Legendre rule; the last panel, if unbounded, keeps the t/(1-t) map.
## Vectorised over q: every q gets the same number of breakpoints, clamped to
## the support, so a duplicate becomes a zero-width panel whose nodes carry
## log-weight -Inf and drop out of the log-sum-exp.

## Row-wise log(sum(exp(.))) of a matrix, ignoring non-finite entries.
.rowlse <- function(M) {
  M[!is.finite(M)] <- -Inf
  mx <- apply(M, 1L, max)
  out <- mx + log(rowSums(exp(M - ifelse(is.finite(mx), mx, 0))))
  out[!is.finite(mx)] <- -Inf
  out
}

## log P(sgn (v + s u) <= sgn q) for a vector of q: the base nodes `nd` where
## they resolve the noise, the panels above where they do not. `normalise`
## divides by the rule's own mass (pcomposed_model()) or not (pcomposed()).
.composed_lcdf <- function(q, sp, s, sgn, n_nodes, nd, normalise = TRUE) {
  ## In blocks, so the node matrices stay a few megabytes whatever length(q).
  if (length(q) > 1000L) {
    blk <- split(seq_along(q), ceiling(seq_along(q) / 1000L))
    out <- numeric(length(q))
    for (b in blk) {
      out[b] <- .composed_lcdf(
        q[b], sp, s, sgn, n_nodes, nd,
        normalise
      )
    }
    return(out)
  }
  out <- rep(NA_real_, length(q))
  ok <- !is.na(q)
  out[!ok] <- q[!ok]
  sv <- sp$noise$sigma_v
  h0 <- sv / pmax(1, -sgn * q / sv)
  pan <- ok & is.finite(q) & h0 < sp$scale
  base <- ok & !pan
  if (any(base)) {
    qb <- q[base]
    L <- .noise_lcdf(sgn * outer(qb, s * nd$u, "+") / sv, sp$noise, TRUE)
    L <- matrix(L, nrow = length(qb)) + rep(nd$lw, each = length(qb))
    num <- .rowlse(L)
    out[base] <- if (normalise) num - nd$ltot else num
  }
  if (any(pan)) {
    qp <- q[pan]
    m <- length(qp)
    U <- sp$upper
    sc <- sp$scale
    h_u <- if (is.finite(U)) {
      sv / pmax(1, -sgn * (qp + s * U) / sv)
    } else {
      rep(
        0,
        m
      )
    }
    br <- cbind(
      0, matrix(sc * 4^(-2:2), m, 5L, byrow = TRUE),
      outer(h0[pan], 4^(0:3)),
      outer(-s * qp, rep(1, 9L)) + matrix(sv * c(-(4^(3:0)), 0, 4^(0:3)), m, 9L,
        byrow = TRUE
      ),
      if (is.finite(U)) cbind(U - outer(h_u, 4^(0:3)), U)
    )
    br[!is.finite(br)] <- 0
    br <- pmin(pmax(br, 0), if (is.finite(U)) U else Inf)
    br <- t(apply(br, 1L, sort))
    K <- ncol(br)
    mp <- max(16L, as.integer(n_nodes) %/% 4L)
    gm <- .gauss_legendre_01(mp)
    a <- br[, -K, drop = FALSE]
    w <- br[, -1L, drop = FALSE] - a
    ## m x ((K - 1) * mp): panel j's nodes in columns (j - 1) * mp + 1:mp.
    uu <- a[, rep(seq_len(K - 1L), each = mp), drop = FALSE] +
      w[, rep(seq_len(K - 1L), each = mp), drop = FALSE] *
        rep(rep(gm$nodes, K - 1L), each = m)
    lj <- log(w[, rep(seq_len(K - 1L), each = mp), drop = FALSE]) +
      rep(rep(log(gm$weights), K - 1L), each = m)
    pw <- .composed_power(sp)
    if (pw < 1) {
      ## Panels that start at u = 0 hold the singularity: u = a + w t^(1/pw).
      a0 <- a[, rep(seq_len(K - 1L), each = mp), drop = FALSE] == 0
      tn <- matrix(rep(rep(gm$nodes, K - 1L), each = m), nrow = m)
      wn <- w[, rep(seq_len(K - 1L), each = mp), drop = FALSE]
      uu[a0] <- wn[a0] * tn[a0]^(1 / pw)
      lj[a0] <- lj[a0] - log(pw) + (1 / pw - 1) * log(tn[a0])
    }
    if (!is.finite(U)) {
      gl <- .gauss_legendre_01(as.integer(n_nodes))
      zz <- gl$nodes / (1 - gl$nodes)
      uu <- cbind(uu, br[, K] + outer(rep(sc, m), zz))
      lj <- cbind(lj, matrix(log(gl$weights) + log(sc) - 2 * log1p(-gl$nodes),
        m, length(zz),
        byrow = TRUE
      ))
    }
    lw <- lj + matrix(sp$ldens(as.numeric(uu)), nrow = m)
    lw[!is.finite(lw)] <- -Inf
    L <- lw + matrix(.noise_lcdf(sgn * (qp + s * uu) / sv, sp$noise, TRUE),
      nrow = m
    )
    num <- .rowlse(L)
    out[pan] <- if (normalise) num - .rowlse(lw) else num
  }
  out
}
