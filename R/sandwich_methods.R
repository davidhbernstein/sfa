## bread() and estfun() for "sfareg".

## The "bread" of the sandwich: n times the inverse of the negative Hessian of
## the summed log-likelihood, i.e. n * vcov.
bread.sfareg <- function(x, ...) {
  ## ON THE ESTIMATION SCALE, to match estfun().
  n <- if (!is.null(x$n_units)) x$n_units else stats::nobs(x)
  if (!is.finite(n)) {
    stop("bread(): the number of observations is unavailable for this fit.",
      call. = FALSE
    )
  }
  H <- if (!is.null(x$opt)) x$opt$hessian else NULL
  if (!is.null(H)) {
    Hi <- .sfa_free_inverse(x, H)
    if (!is.null(Hi)) {
      nm_e <- .sfa_est_names(x)
      dimnames(Hi) <- list(nm_e, nm_e)
      return(Hi * n)
    }
  }
  ## No usable Hessian. Falling back to the reported-scale covariance would
  ## reintroduce the mismatch silently, so only do it where the two scales are
  ## known to agree.
  if (!is.null(x$par_index) || !is.null(x$par_scale)) {
    stop("bread(): this fit has no invertible Hessian, and its estimation and ",
      "reported parameter scales differ, so no estimation-scale bread can be ",
      "formed. Use vcov(type = \"bhhh\"), which needs no Hessian.",
      call. = FALSE
    )
  }
  stats::vcov(x) * n
}

## Parameters at a bound, where the Hessian differences across it. Empty when
## the estimated and reported parameters do not line up one to one.
.sfa_fixed <- function(x, p) {
  nm <- names(x$coefficients)
  if (is.null(x$par_index) && length(nm) == p) {
    which(nm %in% x$se_at_bound)
  } else {
    integer(0)
  }
}

## Inverse Hessian conditional on the parameters at a bound, whose rows and
## columns are `fill`: 0 keeps bread %*% meat finite.
.sfa_free_inverse <- function(x, H, fill = 0) {
  fixed <- .sfa_fixed(x, NROW(H))
  if (!length(fixed) || length(fixed) == NROW(H)) {
    return(.sfa_solve_equilibrated(H))
  }
  free <- .sfa_solve_equilibrated(H[-fixed, -fixed, drop = FALSE])
  if (is.null(free)) {
    return(NULL)
  }
  full <- matrix(fill, nrow(H), ncol(H))
  full[-fixed, -fixed] <- free
  full
}

## Invert a Hessian after equilibrating it to unit diagonal.
.sfa_solve_equilibrated <- function(H) {
  if (!is.matrix(H) || nrow(H) != ncol(H) || !all(is.finite(H))) {
    return(NULL)
  }
  dg <- diag(H)
  if (all(is.finite(dg)) && all(dg > 0)) {
    sc <- 1 / sqrt(dg)
    Vs <- tryCatch(solve(H * outer(sc, sc)), error = function(e) NULL)
    if (!is.null(Vs)) {
      V <- Vs * outer(sc, sc)
      if (all(is.finite(V))) {
        return(V)
      }
    }
  }
  tryCatch(solve(H), error = function(e) NULL)
}

## Name the parameters a singular covariance is singular BECAUSE of.
.sfa_dead_parameters <- function(x, G = NULL, H = NULL) {
  nm <- tryCatch(.sfa_est_names(x), error = function(e) NULL)
  dead <- character(0)
  huge <- character(0)
  pinned <- character(0)
  if (!is.null(G) && is.matrix(G) && ncol(G) > 0L) {
    cmax <- apply(abs(G), 2L, function(z) max(z[is.finite(z)], na.rm = TRUE))
    cmax[!is.finite(cmax)] <- 0
    ref <- stats::median(cmax[cmax > 0])
    if (is.finite(ref) && ref > 0) {
      lab <- if (!is.null(nm) && length(nm) == length(cmax)) {
        nm
      } else {
        paste0("[", seq_along(cmax), "]")
      }
      dead <- lab[cmax < 1e-6 * ref]
      huge <- lab[cmax > 1e6 * ref]
    }
  }
  par <- if (!is.null(x$opt)) x$opt$par else NULL
  if (!is.null(par) && length(par)) {
    lab <- if (!is.null(nm) && length(nm) == length(par)) {
      nm
    } else {
      paste0("[", seq_along(par), "]")
    }
    pinned <- lab[is.finite(par) & abs(par) <= 1e-10]
  }
  msg <- character(0)
  if (length(dead)) {
    msg <- c(msg, sprintf(
      "the likelihood is flat in %s (score column%s numerically zero)",
      paste(dQuote(dead, FALSE), collapse = ", "),
      if (length(dead) > 1L) "s" else ""
    ))
  }
  if (length(pinned)) {
    msg <- c(msg, sprintf(
      "%s sits at zero to machine precision",
      paste(dQuote(pinned, FALSE), collapse = ", ")
    ))
  }
  if (length(huge)) {
    msg <- c(msg, sprintf(
      paste0(
        "%s carries a score of order %.0e, which cancels ",
        "catastrophically in the cross-product"
      ),
      paste(dQuote(huge, FALSE), collapse = ", "),
      max(apply(abs(G[, match(
        huge,
        if (!is.null(nm) && length(nm) == ncol(G)) {
          nm
        } else {
          paste0(
            "[",
            seq_len(ncol(G)), "]"
          )
        }
      ), drop = FALSE]), 2L, max))
    ))
  }
  if (!is.null(H) && is.matrix(H) && nrow(H) == ncol(H) && all(is.finite(H))) {
    ## NORMALISE BY THE DIAGONAL FIRST.
    dg <- diag(H)
    lab <- if (!is.null(nm) && length(nm) == nrow(H)) {
      nm
    } else {
      paste0("[", seq_len(nrow(H)), "]")
    }
    if (all(is.finite(dg)) && all(dg > 0)) {
      sc <- 1 / sqrt(dg)
      Hs <- H * outer(sc, sc)
      ev <- tryCatch(eigen(Hs, symmetric = TRUE), error = function(e) NULL)
      if (!is.null(ev)) {
        av <- abs(ev$values)
        flat <- which(av < 1e-8)
        if (length(flat)) {
          who <- unique(unlist(lapply(flat, function(k) {
            w <- abs(ev$vectors[, k])
            lab[w >= 0.5 * max(w)]
          })))
          msg <- c(msg, sprintf(
            paste0(
              "the likelihood is flat in %d direction%s of the scaled ",
              "Hessian, loading on %s"
            ),
            length(flat), if (length(flat) > 1L) "s" else "",
            paste(dQuote(who, FALSE), collapse = ", ")
          ))
        }
      }
    }
    ## A non-positive curvature on the diagonal is its own diagnosis: the fit
    ## is not at a maximum in that parameter.
    bad <- lab[is.finite(dg) & dg <= 0]
    if (length(bad)) {
      msg <- c(msg, sprintf(
        paste0(
          "the Hessian has non-positive curvature in %s, so the fit is ",
          "not at a maximum in %s"
        ),
        paste(dQuote(bad, FALSE), collapse = ", "),
        if (length(bad) > 1L) "those directions" else "that direction"
      ))
    }
  }
  if (!length(msg)) {
    return(NULL)
  }
  paste0(
    " Likely cause: ", paste(msg, collapse = "; "),
    ". A parameter the likelihood is flat in has no standard error under any ",
    "estimator; refit without it, or on a design that identifies it."
  )
}

## Per-observation scores d loglik_i / d theta (n x p), by central differences
## of the likelihood kept by keep_objective = TRUE, step scaled per parameter.
estfun.sfareg <- function(x, ...) {
  if (!is.null(x$robust) && !identical(x$robust, "mle")) {
    stop("estfun(): the robust divergence estimators (robust = ",
      dQuote(x$robust), ") do not maximise a log-likelihood, so a score ",
      "matrix is not defined for them. sandwich-based standard errors do not ",
      "apply; sfm() already reports sandwich-form errors for those fits.",
      call. = FALSE
    )
  }
  ## keep_objective has no effect on the moment estimators, so the advice
  ## below would only send the user round in a circle.
  if (is.character(x$estimator) && length(x$estimator) == 1L &&
    x$estimator %in% c("cols", "acols", "cmle")) {
    stop("estfun(): a fit by sfm(estimator = ", dQuote(x$estimator, FALSE),
      ") keeps ",
      "no likelihood, with or without keep_objective = TRUE, so a score ",
      "matrix is not available for it. Use cols_boot for \"cols\"/\"acols\" ",
      "standard errors, or refit by maximum likelihood.",
      call. = FALSE
    )
  }
  if (is.null(x$objective)) {
    stop("estfun(): this fit does not retain its likelihood, so the score ",
      "matrix cannot be built. Refit with keep_objective = TRUE. That works ",
      "for every maximum-likelihood fit: sfm() (except its robust ",
      "divergence estimators), zsfm(), ",
      "lcsfm(), ttsfm() (\"TTNE\", \"TTHN\"), copsfm(), selsfm(), ivsfm() ",
      "(\"IVLIML\", \"IVCF\"), and psfm() with ",
      paste(dQuote(.PSFM_SCORE_MODELS, FALSE), collapse = ", "),
      ". The remaining psfm() models, ttsfm(\"TTNLS\") and ivsfm(\"C2SLS\") ",
      "are not fit by maximum likelihood and have no score matrix.",
      call. = FALSE
    )
  }
  par <- x$opt$par
  if (is.null(par)) {
    stop("estfun(): this fit has no parameter vector (was it produced by a ",
      "non-likelihood estimator?).",
      call. = FALSE
    )
  }
  ## Column names come from the ESTIMATION-scale vector, which is not always the
  ## reported one.
  p <- length(par)
  nm <- .sfa_est_names(x)

  ll_i <- function(theta) {
    v <- tryCatch(x$objective(theta, per_obs = TRUE), error = function(e) NULL)
    if (is.null(v)) {
      ## psfm()'s closures were never given the `per_obs` branch that sfm()'s
      ## gained in 1.2.0.
      stop("estfun(): the stored likelihood does not return per-observation ",
        "contributions, so the score matrix cannot be built.\n",
        if (!is.null(x$model_name)) {
          paste0("  This fit is model_name = ", dQuote(x$model_name), ". ")
        } else {
          "  "
        },
        "Every maximum-likelihood entry point supplies them as of 1.3.0, and ",
        "psfm() supplies them per firm. A fit retained by an older version ",
        "must be refit under the current one.",
        call. = FALSE
      )
    }
    as.numeric(v)
  }

  base <- ll_i(par)
  n <- length(base)
  eps <- .Machine$double.eps^(1 / 3)
  u <- .units(x$objective, p)
  sc <- matrix(NA_real_, n, p, dimnames = list(NULL, nm))
  ## A bail penalty is a SENTINEL, not a likelihood value.
  pen_floor <- .SFA_CONSTANTS$MAX_VALUE^0.1 / max(n, 1L)
  n_bailed <- 0L
  for (j in seq_len(p)) {
    h <- eps * max(abs(par[j]), if (is.null(u)) 1 else u[j])
    up <- dn <- par
    up[j] <- par[j] + h
    dn[j] <- par[j] - h
    vu <- ll_i(up)
    vd <- ll_i(dn)
    bu <- !is.finite(vu) | abs(vu) >= pen_floor
    bd <- !is.finite(vd) | abs(vd) >= pen_floor
    d <- (vu - vd) / (2 * h)
    ## One side outside the region: difference against the centre instead of
    ## against the penalty, which is the same derivative to first order.
    fwd <- bd & !bu
    bwd <- bu & !bd
    if (any(fwd)) d[fwd] <- (vu[fwd] - base[fwd]) / h
    if (any(bwd)) d[bwd] <- (base[bwd] - vd[bwd]) / h
    ## Both sides outside: the parameter is at an edge and no derivative
    ## exists. Zero is the same choice the non-finite guard below makes.
    d[bu & bd] <- 0
    n_bailed <- n_bailed + sum(bu | bd)
    sc[, j] <- d
  }
  ## A non-finite score would silently poison the whole meat matrix.
  sc[!is.finite(sc)] <- 0
  ## Recorded so a caller can tell "the scores vanish at the optimum" from
  ## "the optimum is on a boundary, where they need not". The first-order
  ## conditions do not hold at a bound, so a test of them has to know.
  attr(sc, "n_bailed") <- n_bailed
  if (n_bailed > 0L) {
    warning("estfun(): ", n_bailed, " finite-difference evaluation",
      if (n_bailed == 1L) "" else "s",
      " left the admissible region, so this fit sits at or near a parameter ",
      "bound. Those scores use a one-sided difference, or are zero where ",
      "both sides are inadmissible; OPG/BHHH standard errors built from them ",
      "understate the uncertainty in the affected directions.",
      call. = FALSE
    )
  }
  ## How the reported parameters sit inside this estimation-scale vector.
  ## vcov(type = "bhhh") needs both to get from here to a covariance on the
  ## scale coef() reports: invert on THIS scale, then subset, then delta.
  if (!is.null(x$par_index)) attr(sc, "par_index") <- x$par_index
  if (!is.null(x$par_scale)) attr(sc, "par_scale") <- x$par_scale
  sc
}

## The fit's Jacobian from the estimation scale onto the reported one (reported
## x estimated), or NULL where the two scales agree.
.sfa_rep_jacobian <- function(x, p) {
  idx <- x$par_index
  jac <- x$par_scale
  if (is.null(idx) && is.null(jac)) {
    return(NULL)
  }
  if (is.matrix(jac)) {
    return(jac)
  }
  if (is.null(idx)) idx <- seq_len(p)
  if (is.null(jac)) jac <- rep(1, length(idx))
  J <- matrix(0, length(idx), p)
  J[cbind(seq_along(idx), idx)] <- jac
  J
}

## What sandwich::estfun() and sandwich::bread() see: the scores and bread on
## the scale coef() reports, so sandwich() and vcovCL() pair with coef().
.sfa_rep_map <- function(x, p, what) {
  J <- .sfa_rep_jacobian(x, p)
  if (is.null(J)) {
    return(NULL)
  }
  Ji <- if (nrow(J) == ncol(J)) {
    tryCatch(solve(J), error = function(e) NULL)
  }
  if (is.null(Ji)) {
    stop(what, ": this fit estimates ", ncol(J), " parameters and reports ",
      nrow(J), ", so its scores have no form on the reported scale. Use ",
      "vcov(fit, type = \"sandwich\") or vcov(fit, type = \"clustered\"), ",
      "which map from the estimation scale.",
      call. = FALSE
    )
  }
  list(J = J, Ji = Ji, nm = names(x$coefficients))
}

estfun_reported_sfareg <- function(x, ...) {
  sc <- estfun.sfareg(x, ...)
  m <- .sfa_rep_map(x, ncol(sc), "estfun()")
  if (is.null(m)) {
    return(sc)
  }
  out <- sc %*% m$Ji
  dimnames(out) <- list(NULL, m$nm)
  attr(out, "n_bailed") <- attr(sc, "n_bailed")
  out
}

bread_reported_sfareg <- function(x, ...) {
  b <- bread.sfareg(x, ...)
  m <- .sfa_rep_map(x, ncol(b), "bread()")
  if (is.null(m)) {
    return(b)
  }
  out <- m$J %*% b %*% t(m$J)
  dimnames(out) <- list(m$nm, m$nm)
  out
}
