## Convergence code for "the final optim() polish stage did not run or did not
## produce a usable result". optim() itself returns 0, 1, 10, 51 or 52, so 99
## cannot collide with one of its own codes.
.SFA_OPTIM_SKIPPED <- 99L

## ---- parameter units ------------------------------------------------------
## The starts, box widths and Hessian steps below were sized for a response
## whose residuals have a standard deviation near 1. `.with_units()` attaches
## one unit per parameter to the objective; every stage then works in
## par / units. A unit is exactly 1 for any spread between 0.1 and 10, so
## nothing changes for ordinary data, and a power of ten outside that range.
.unit_of <- function(s) {
  ok <- is.finite(s) & s > 0 & (s < 0.1 | s > 10)
  u <- rep(1, length(s))
  u[ok] <- 10^round(log10(s[ok]))
  u
}

.with_units <- function(fn, units) {
  if (is.null(units) || !all(is.finite(units)) || all(units == 1)) {
    return(fn)
  }
  attr(fn, "units") <- as.numeric(units)
  fn
}

.units <- function(fn, np) {
  u <- attr(fn, "units", exact = TRUE)
  if (is.null(u) || length(u) != np) NULL else u
}

## Units of the frontier coefficients, given the unit of the response.
.unit_beta <- function(X, uy) {
  X <- as.matrix(X)
  s <- apply(X, 2L, function(z) {
    d <- stats::sd(z)
    if (is.finite(d) && d > 1e-10 * max(abs(z))) d else max(abs(z))
  })
  unname(uy * .unit_of(1 / s))
}

## Units of a log-scale variance block: 1 for its intercept, 1 / unit(z) else.
.unit_z <- function(Z) {
  Z <- as.matrix(Z)
  s <- apply(Z, 2L, stats::sd)
  unname(ifelse(is.finite(s) & s > 0, .unit_of(1 / s), 1))
}

## A .search_box(), widened in units above 1; a small positive floor
## shrinks in units below 1.
.unit_box <- function(bound, start, u) {
  if (is.null(u)) {
    return(bound)
  }
  b <- rep_len(bound, length(start))
  wide <- is.finite(b) & u > 1 & !(b >= 0 & b <= 1e-5)
  b[wide] <- start[wide] + (b[wide] - start[wide]) * u[wide]
  fl <- is.finite(b) & u < 1 & b > 0 & b <= 1e-5
  b[fl] <- b[fl] * u[fl]
  b
}

## The box an optimizer stage searches: `width` either side of `start`, except
## that a parameter with a true bound (`lower`, `upper`) keeps that bound. The
## box only stops a stage from jumping far away, so a fit must not END on it:
## each side carries the true bounds as its "domain" attribute, and .opt_optim()
## goes on within those when a fit does. `open` marks parameters with no upper
## side; `below = FALSE` drops the lower side altogether.
.search_box <- function(start, width, lower = -Inf, upper = Inf,
                        open = FALSE, below = TRUE) {
  start <- as.numeric(start)
  np <- length(start)
  lower <- rep_len(as.numeric(lower), np)
  upper <- rep_len(as.numeric(upper), np)
  lo <- if (below) ifelse(is.finite(lower), lower, start - width) else lower
  up <- pmin(ifelse(rep_len(open, np), Inf, start + width), upper)
  list(
    lower = structure(lo, domain = lower),
    upper = structure(up, domain = upper)
  )
}

## Does `par` lie on a side of the box that is not a true bound?
.on_search_box <- function(par, lower, upper, dom_lower, dom_upper) {
  tol <- 1e-6 * pmax(1, abs(par))
  any((abs(par - lower) < tol & lower > dom_lower + tol) |
    (abs(par - upper) < tol & upper < dom_upper - tol), na.rm = TRUE)
}

## Does this point look like a real optimum, or like a boundary collapse?
.sfa_point_credible <- function(fn, par, val, lower = NA, upper = NA) {
  if (!is.finite(val)) {
    return(FALSE)
  }
  ## Exactly 0 catches -0. A summed log-likelihood of exactly zero means every
  ## density evaluated to exactly 1: a collapse, not a fit (gap A49).
  if (val == 0) {
    return(FALSE)
  }
  lo <- rep_len(lower, length(par))
  up <- rep_len(upper, length(par))
  ## AT a bound, or BEYOND it.
  u <- .units(fn, length(par))
  if (is.null(u)) u <- 1
  tol_lo <- 1e-8 * pmax(pmin(u, 1), abs(lo))
  tol_up <- 1e-8 * pmax(pmin(u, 1), abs(up))
  if (any(is.finite(lo) & par <= lo + tol_lo)) {
    return(FALSE)
  }
  if (any(is.finite(up) & par >= up - tol_up)) {
    return(FALSE)
  }
  pc <- tryCatch(suppressWarnings(fn(par, per_obs = TRUE)),
    error = function(e) NULL
  )
  if (!is.null(pc) && length(pc) > 1L && all(is.finite(pc))) {
    if (all(pc == 0)) {
      return(FALSE)
    }
    if (min(pc) == max(pc)) {
      return(FALSE)
    }
  }
  TRUE
}

## Put a stage-1/2 optimizer result into optim()'s shape before it becomes a
## fit's `$opt` (gap A52).
.as_optim <- function(z) {
  if (is.null(z) || !is.null(z$value)) {
    return(z)
  }
  if (!is.null(z$objective)) {
    ev <- z$evaluations
    return(list(
      par = z$par,
      value = z$objective,
      counts = c(`function` = unname(ev[1]), gradient = unname(ev[2])),
      convergence = as.integer(z$convergence),
      message = z$message
    ))
  }
  if (!is.null(z$fval)) {
    return(list(
      par = z$par,
      value = z$fval,
      counts = c(`function` = as.integer(z$feval), gradient = NA_integer_),
      convergence = as.integer(z$ierr),
      message = z$msg
    ))
  }
  z
}

## .opt_nlminb() -- primary optimization stage.
.opt_nlminb <- function(fn, start_v, lower_nlminb, upper_nlminb = Inf,
                        gr = NULL, maxit.nlminb = 500, nlminb_tf = TRUE,
                        verbose = FALSE) {
  start_feval <- fn(start_v)
  nlm1 <- NULL
  u <- .units(fn, length(start_v))
  if (isTRUE(nlminb_tf)) {
    nlm1 <- tryCatch(
      stats::nlminb(
        start = if (is.null(u)) start_v else start_v / u,
        objective = if (is.null(u)) fn else function(z) fn(z * u),
        gradient = if (is.null(u) || is.null(gr)) {
          gr
        } else {
          function(z) {
            gr(z *
              u) * u
          }
        },
        lower = if (is.null(u)) lower_nlminb else lower_nlminb / u,
        upper = if (is.null(u)) upper_nlminb else upper_nlminb / u,
        control = list(
          iter.max = maxit.nlminb,
          eval.max = 2L * maxit.nlminb,
          trace = if (verbose) 1L else 0L
        )
      ),
      error = function(e) NULL
    )
    if (!is.null(nlm1) && !is.null(u)) nlm1$par <- nlm1$par * u
    ## Only accept the new point if it actually improved the objective.
    if (!is.null(nlm1) && is.finite(nlm1$objective) && isTRUE(start_feval >
      nlm1$objective)) {
      start_v <- nlm1$par
      start_feval <- nlm1$objective
    }
  }
  results <- list(start_v, start_feval, nlm1)
  names(results) <- c("start_v", "start_feval", "nlm1")
  results
}

.opt_bobyqa <- function(
  fn, start_v, lower_bobyqa, upper_bobyqa = Inf,
  maxit.bobyqa, bob_tf, rhobeg = NA, rhoend = NA, verbose = verbose,
  scale = NULL
) {
  u <- .units(fn, length(start_v))
  lower_bobyqa <- .unit_box(lower_bobyqa, start_v, u)
  upper_bobyqa <- .unit_box(upper_bobyqa, start_v, u)
  ## bobyqa moves a start closer than `rhobeg` to a bound out to `rhobeg`, and
  ## its default step is up to 0.95: small scales were replaced by 0.95 before
  ## the search began (#299). Given a natural `scale` for each parameter, it
  ## steps by half of that instead.
  if (!is.null(scale)) {
    u <- scale
    rhobeg <- 0.5
    if (is.na(rhoend)) rhoend <- 1e-6 * rhobeg
  }
  if (isTRUE(bob_tf == TRUE)) {
    ## bobyqa() stops on a start outside its bounds, and a boundary
    ## random-effects start can put a scale below its 1e-7 bound on some
    ## platforms (gap A35). Only coordinates strictly outside are moved.
    lo_v <- rep_len(lower_bobyqa, length(start_v))
    up_v <- rep_len(upper_bobyqa, length(start_v))
    below <- is.finite(lo_v) & start_v < lo_v
    above <- is.finite(up_v) & start_v > up_v
    tiny <- if (is.null(u)) rep(1, length(start_v)) else pmin(u, 1)
    start_v[below] <- lo_v[below] + 1e-6 * pmax(tiny[below], abs(lo_v[below]))
    start_v[above] <- up_v[above] - 1e-6 * pmax(tiny[above], abs(up_v[above]))
  }
  start_feval <- fn(start_v)
  bob1 <- NULL
  if (isTRUE(bob_tf == TRUE)) {
    bob1 <- bobyqa(
      par = if (is.null(u)) start_v else start_v / u,
      fn = if (is.null(u)) fn else function(z) fn(z * u),
      lower = if (is.null(u)) lower_bobyqa else lower_bobyqa / u,
      upper = if (is.null(u)) upper_bobyqa else upper_bobyqa / u,
      control = list(
        iprint = if (verbose) 2 else 0,
        maxfun = maxit.bobyqa,
        rhobeg = rhobeg,
        rhoend = rhoend
      )
    )

    if (!is.null(u)) bob1$par <- bob1$par * u
    if (isTRUE(start_feval > bob1$fval)) {
      start_v <- bob1$par
      start_feval <- fn(start_v)
    }
  }

  results <- list(start_v, start_feval, bob1)
  names(results) <- c("start_v", "start_feval", "bob1")
  results
}

## Two points closer than this (per coordinate, relative to max(1, |x|)) share
## a Hessian: 1e-8 is 1e-5 of optim()'s default ndeps step (A53).
.SFA_HESS_TIE_TOL <- 1e-8

## optimHess() in par / units. Not its `parscale`: that scales the inner
## gradient step but takes the outer one in raw units.
.hess_u <- function(par, fn, gr = NULL, control = list()) {
  u <- .units(fn, length(par))
  if (is.null(u)) {
    return(stats::optimHess(par, fn, gr, control = control))
  }
  h <- stats::optimHess(par / u, function(z) fn(z * u),
    if (!is.null(gr)) function(z) gr(z * u) * u,
    control = control
  )
  structure(h / outer(u, u), units = u)
}

## The Hessian for a point substituted for optim()'s.
.sfa_substitute_hessian <- function(fn, par, ref = NULL, control = list()) {
  u <- .units(fn, length(par))
  rp <- ref$par
  rh <- ref$hessian
  np <- length(par)
  if (!is.null(rp) && length(rp) == np && all(is.finite(rp)) &&
    is.matrix(rh) && all(dim(rh) == np) && all(is.finite(rh)) &&
    all(abs(par - rp) <= .SFA_HESS_TIE_TOL * pmax(if (is.null(u)) {
      1
    } else {
      pmin(
        u,
        1
      )
    }, abs(rp)))) {
    return(rh)
  }
  h <- tryCatch(.hess_u(par, fn, control = control), error = function(e) NULL)
  if (is.null(h) || !all(is.finite(h))) NULL else h
}

## Stage 3 is a refinement pass over a point stages 1-2 already produced.
.opt_optim <- function(
  fn, start_v, lower_optim, upper_optim, maxit.optim,
  opt.TF, method, optHessian, trace, verbose = verbose,
  gr = NULL, hess_fn = NULL
) {
  ## This function always hands optim() bounds, so the method must be one that
  ## honours them (gap A57).
  .check_optim_method(method)
  start_feval <- fn(start_v)
  opt <- NULL
  u <- .units(fn, length(start_v))
  dom_lower <- attr(lower_optim, "domain", exact = TRUE)
  dom_upper <- attr(upper_optim, "domain", exact = TRUE)
  lower_optim <- .unit_box(lower_optim, start_v, u)
  upper_optim <- .unit_box(upper_optim, start_v, u)
  if (isTRUE(opt.TF == TRUE)) {
    np <- length(start_v)

    run_optim <- function(use_hessian) {
      tryCatch(
        optim(
          par = start_v,
          fn = fn,
          gr = gr,
          lower = lower_optim,
          upper = upper_optim,
          hessian = use_hessian && is.null(u),
          method = method,
          control = c(list(
            maxit = maxit.optim,
            REPORT = base::ceiling(maxit.optim / 10),
            trace = if (verbose) {
              1
            } else {
              0
            }
          ), if (!is.null(u)) list(parscale = u))
        ),
        error = function(e) NULL
      )
    }

    opt <- run_optim(isTRUE(optHessian) && is.null(hess_fn))
    if (!is.null(opt) && isTRUE(optHessian) && !is.null(hess_fn) &&
      is.numeric(opt$value) && is.finite(opt$value)) {
      opt$hessian <- tryCatch(hess_fn(opt$par), error = function(e) NULL)
    }

    if (!is.null(u) && !is.null(opt) && isTRUE(optHessian) &&
      is.null(hess_fn) &&
      is.numeric(opt$value) && is.finite(opt$value)) {
      opt$hessian <- tryCatch(.hess_u(opt$par, fn, gr),
        error = function(e) NULL
      )
    }

    ## optim() threw, or stopped at a point the objective cannot evaluate.
    if (!is.null(opt) && (!is.numeric(opt$value) || !is.finite(opt$value))) {
      opt <- NULL
    }

    ## The point is usable but the numerical Hessian is not. Keep the point and
    ## hand downstream an all-NA Hessian, which every SE path already degrades
    ## to NA on.
    if (!is.null(opt) && isTRUE(optHessian) &&
      (is.null(opt$hessian) || !all(is.finite(opt$hessian)))) {
      opt$hessian <- matrix(NA_real_, np, np)
      opt$convergence <- .SFA_OPTIM_SKIPPED
      opt$message <- paste0(
        "final optim() stage returned a non-finite ",
        "Hessian; standard errors are unavailable"
      )
    }

    ## Nothing usable came back: return an optim-shaped result at the stage-2
    ## point so callers that index opt$par / opt$hessian keep working.
    if (is.null(opt)) {
      opt <- list(
        par = start_v,
        value = start_feval,
        counts = c(`function` = NA_integer_, gradient = NA_integer_),
        convergence = .SFA_OPTIM_SKIPPED,
        message = paste0(
          "final optim() stage skipped: non-finite objective ",
          "or optim() error; the stage-2 result is returned"
        ),
        hessian = if (isTRUE(optHessian)) matrix(NA_real_, np, np) else NULL
      )
    }

    ## convergence is visible in print()/summary(), but coef() and friends do
    ## not go through those, so say it once out loud as well.
    if (identical(opt$convergence, .SFA_OPTIM_SKIPPED)) {
      warning(
        "The final optim() stage did not produce a usable result (",
        opt$message,
        paste0(
          "). Estimates come from the preceding stage and standard ",
          "errors are NA. "
        ),
        paste0(
          "Try optHessian = FALSE, vcov(type = \"bhhh\"), or different ",
          "starting values."
        ),
        call. = FALSE
      )
    }

    if (isTRUE(start_feval > opt$value)) {
      start_v <- opt$par
      start_feval <- fn(start_v)
    }

    ## A42: keep the better of optim()'s end point and its start.
    if (!is.null(opt) && is.finite(start_feval) &&
      is.numeric(opt$value) && is.finite(opt$value) &&
      opt$value > start_feval + 1e-10 &&
      .sfa_point_credible(fn, start_v, start_feval, lower_optim, upper_optim)) {
      h <- if (isTRUE(optHessian) && !is.null(hess_fn)) {
        tryCatch(hess_fn(start_v), error = function(e) NULL)
      } else if (isTRUE(optHessian)) {
        .sfa_substitute_hessian(fn, start_v, ref = opt)
      } else {
        NULL
      }
      ## The reported point must carry its own Hessian, or the standard errors
      ## would describe a point that is not the one being reported.
      if (!isTRUE(optHessian) || (!is.null(h) && all(is.finite(h)))) {
        opt$par <- start_v
        opt$value <- start_feval
        if (isTRUE(optHessian)) opt$hessian <- h
      }
    }

    ## Stopped by the search box rather than by a maximum: go on from there
    ## within the parameters' true bounds, and keep that only if it is better.
    ## (panel89's "ZISF_Z" example stopped 169 log-likelihood units short.)
    if (!is.null(dom_lower) && !is.null(dom_upper) && is.finite(opt$value) &&
      .on_search_box(opt$par, lower_optim, upper_optim, dom_lower, dom_upper)) {
      ob <- tryCatch(
        .opt_optim(
          fn = fn,
          start_v = pmax(opt$par, .unit_box(dom_lower, opt$par, u)),
          lower_optim = dom_lower, upper_optim = dom_upper,
          maxit.optim = maxit.optim, opt.TF = TRUE, method = method,
          optHessian = optHessian, verbose = verbose, gr = gr,
          hess_fn = hess_fn
        ),
        error = function(e) NULL
      )
      if (!is.null(ob) && is.finite(ob$opt$value) &&
        ob$opt$value < opt$value - 1e-6) {
        return(ob)
      }
    }
  }

  results <- list(start_v, start_feval, opt)
  names(results) <- c("start_v", "start_feval", "opt")
  results
}

.opt_psoptim <- function(
  fn, start_v, lower_psoptim, upper_psoptim = NA,
  maxit.psoptim = maxit.psoptim,
  psopt_tf, rand.order = TRUE, verbose = verbose,
  rand.psoptim = rand.psoptim
) {
  start_feval <- fn(start_v)
  opt00 <- NULL
  u <- .units(fn, length(start_v))
  lower_psoptim <- .unit_box(lower_psoptim, start_v, u)
  upper_psoptim <- .unit_box(upper_psoptim, start_v, u)
  report <- base::ifelse(verbose, base::ceiling(maxit.psoptim / 10), 0)
  if (isTRUE(psopt_tf == TRUE)) {
    if (!is.null(rand.psoptim)) {
      .rng_state <- .rng_snapshot()
      on.exit(.rng_restore(.rng_state), add = TRUE)
      set.seed(rand.psoptim)
    }

    opt00 <- psoptim(
      par = start_v,
      fn = fn,
      lower = lower_psoptim,
      upper = upper_psoptim,
      control = list(
        trace = if (verbose) {
          1
        } else {
          0
        },
        REPORT = report,
        trace.stats = if (verbose) {
          TRUE
        } else {
          FALSE
        },
        maxit = maxit.psoptim,
        rand.order = rand.order
      )
    )

    if (isTRUE(start_feval > opt00$value)) {
      start_v <- opt00$par
      start_feval <- fn(start_v)
    }
  }

  results <- list(start_v, start_feval, opt00)
  names(results) <- c("start_v", "start_feval", "opt00")
  results
}

## Multistart Newton with exact derivatives, the alternative to the bobyqa ->
## psoptim -> optim pipeline.
.sfa_newton_multistart <- function(
  fn, gr, he, starts, lower, maxit,
  optHessian
) {
  runs <- lapply(starts, function(s0) {
    tryCatch(
      suppressWarnings(stats::nlminb(pmax(s0, lower), function(x) fn(x), gr, he,
        lower = lower, control = list(iter.max = maxit, eval.max = 2L * maxit)
      )),
      error = function(e) NULL
    )
  })
  obj <- vapply(runs, function(r) {
    if (is.null(r) || !is.numeric(r$objective) ||
      !is.finite(r$objective)) {
      NA_real_
    } else {
      r$objective
    }
  }, numeric(1))
  tab <- data.frame(
    start = seq_along(starts), objective = obj,
    convergence = vapply(
      runs,
      function(r) if (is.null(r)) NA_integer_ else as.integer(r$convergence),
      integer(1)
    ),
    iterations = vapply(
      runs,
      function(r) if (is.null(r)) NA_integer_ else as.integer(r$iterations),
      integer(1)
    )
  )
  if (all(is.na(obj))) {
    return(NULL)
  }
  b <- which.min(obj)
  r <- runs[[b]]
  np <- length(r$par)
  h <- NULL
  if (isTRUE(optHessian)) {
    h <- tryCatch(he(r$par), error = function(e) NULL)
    if (is.null(h) || !all(is.finite(h))) h <- matrix(NA_real_, np, np)
  }
  list(
    opt = list(
      par = r$par, value = r$objective,
      counts = c(
        `function` = unname(r$evaluations[1]),
        gradient = unname(r$evaluations[2])
      ),
      convergence = as.integer(r$convergence), message = r$message, hessian = h
    ),
    starts = tab, chosen = b, start_points = do.call(rbind, starts)
  )
}

## Starting points for .sfa_newton_multistart() on GTRE/TRE.
.sfa_newton_starts_panel <- function(start_v, model_name) {
  sv <- start_v
  sig <- if (is.finite(sv[2]) && sv[2] > 0) sv[2] else 1
  if (identical(model_name, "GTRE")) {
    s <- sqrt(sv[3]^2 + sv[4]^2)
    if (!is.finite(s) || s < 0.05 * sig) s <- 0.25 * sig
    grid <- list(c(1, 1), c(1, 2), c(1, 3), c(0.5, 2), c(2, 2))
    alt <- lapply(grid, function(a) {
      x <- sv
      x[3] <- a[1] * s * cos(a[2] * pi / 8)
      x[4] <- a[1] * s * sin(a[2] * pi / 8)
      x
    })
  } else {
    s <- if (is.finite(sv[3]) && sv[3] > 0.05 * sig) sv[3] else 0.25 * sig
    alt <- lapply(c(0.5, 2), function(m) {
      x <- sv
      x[3] <- m * s
      x
    })
  }
  c(list(sv), alt)
}

## stats::optim() with the objective's units, for the multistart polishes.
.optim_u <- function(par, fn, ..., hessian = FALSE, control = list()) {
  u <- .units(fn, length(par))
  if (is.null(u)) {
    return(stats::optim(par, fn, ..., hessian = hessian, control = control))
  }
  o <- stats::optim(par, fn, ..., control = c(control, list(parscale = u)))
  if (isTRUE(hessian)) {
    o$hessian <- tryCatch(.hess_u(o$par, fn), error = function(e) {
      matrix(NA_real_, length(par), length(par))
    })
  }
  o
}

## stats::nlminb() in par / units.
.nlminb_u <- function(start, fn, lower = -Inf, units = NULL, ...) {
  if (is.null(units)) {
    return(stats::nlminb(start, fn, lower = lower, ...))
  }
  o <- stats::nlminb(start / units, function(z) fn(z * units),
    lower = lower / units, ...
  )
  o$par <- o$par * units
  o
}
