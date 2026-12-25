## S3 methods for class "sfareg"

coef.sfareg <- function(object, ...) {
  object$coefficients
}

## Map a covariance matrix from the ESTIMATION scale onto the scale coef()
## reports.
.sfa_map_vcov <- function(V, idx, jac, p, nm, what) {
  if (is.matrix(jac)) {
    ## J is (reported x estimated), so it subsets and transforms at once --
    ## needed when a reported parameter is a non-diagonal function of several
    ## estimated ones, as ivsfm()'s rho is.
    if (ncol(jac) != nrow(V)) {
      stop(what, ": the stored parameter Jacobian is ", nrow(jac), "x",
        ncol(jac), " but the covariance has ", nrow(V),
        " parameters; refit under the current version.",
        call. = FALSE
      )
    }
    V <- jac %*% V %*% t(jac)
  } else {
    if (!is.null(idx)) {
      if (any(idx < 1L) || any(idx > nrow(V))) {
        stop(what, ": the stored parameter index does not match the ",
          "covariance; refit under the current version.",
          call. = FALSE
        )
      }
      V <- V[idx, idx, drop = FALSE]
    }
    if (!is.null(jac)) {
      if (length(jac) != nrow(V)) {
        stop(what, ": the stored parameter Jacobian does not match the ",
          "covariance; refit under the current version.",
          call. = FALSE
        )
      }
      ## Diagonal delta method: V * J J' elementwise is diag(J) V diag(J).
      V <- V * tcrossprod(jac)
    }
  }
  if (nrow(V) != p) {
    stop(what, ": the covariance maps onto ", nrow(V),
      " parameters but the fit reports ", p, ".",
      call. = FALSE
    )
  }
  dimnames(V) <- list(nm, nm)
  V
}

## The fit's own verdict on whether a standard error exists.
.sfa_se_void <- function(object) {
  if (isTRUE(object$sigma_v_at_bound)) {
    return("$sigma_v_at_bound")
  }
  if (isTRUE(object$ntn_sigma_v_at_bound)) {
    return("$ntn_sigma_v_at_bound")
  }
  NULL
}

## Positions at which the fit reports no standard error, whatever the reason.
.sfa_na_se_index <- function(object, p) {
  se <- NULL
  if (is.matrix(object$out) && "st_err" %in% colnames(object$out)) {
    se <- object$out[, "st_err"]
  } else if (!is.null(object$std.errors)) {
    se <- object$std.errors
  }
  if (is.null(se) || length(se) != p) {
    return(integer(0))
  }
  which(!is.finite(as.numeric(se)))
}

## Blank row j and column j for every parameter whose standard error the fit
## withheld.
.sfa_mask_vcov <- function(V, object, p, nm, what) {
  j <- .sfa_na_se_index(object, p)
  if (!length(j)) {
    return(V)
  }
  V[j, ] <- NA_real_
  V[, j] <- NA_real_
  at_bound <- !is.null(nm) && all(nm[j] %in% object$se_at_bound)
  warning(what, ": this fit reports no standard error for ",
    paste(if (is.null(nm)) j else nm[j], collapse = ", "), " (", length(j),
    " of ", p, "), so that row and column are NA here too. ",
    if (at_bound) {
      paste0(
        "It sits at its bound ($se_at_bound), and the other rows and ",
        "columns are conditional on it."
      )
    } else {
      paste0(
        "The stored Hessian inverts at this point but the fit did not ",
        "accept the result; inspect $se_unresolved, $se_at_bound and the ",
        "boundary flags, or try vcov(type = \"bhhh\"), which needs no ",
        "Hessian."
      )
    },
    call. = FALSE
  )
  V
}

## estfun()'s error, as a sentence to follow "the score matrix is unavailable".
.sfa_estfun_reason <- function(err) {
  m <- sub("^estfun\\(\\): ", "", conditionMessage(err))
  paste0(toupper(substr(m, 1L, 1L)), substring(m, 2L))
}

## A fit's own coefficient covariance, ordered and named as its coefficients;
## NULL when it does not line up with them.
.vcov_named <- function(vc, nm) {
  if (!is.matrix(vc)) {
    return(NULL)
  }
  if (!is.null(rownames(vc)) && all(nm %in% rownames(vc))) {
    vc <- vc[nm, nm, drop = FALSE]
  }
  if (!identical(dim(vc), rep(length(nm), 2L))) {
    return(NULL)
  }
  dimnames(vc) <- list(nm, nm)
  vc
}

vcov.sfareg <- function(object, type = c(
                          "hessian", "bhhh", "sandwich",
                          "clustered"
                        ),
                        cluster = NULL, ...) {
  type <- match.arg(type)
  p <- length(object$coefficients)
  nm <- names(object$coefficients)

  ## BHHH: inverse outer product of the scores; needs no Hessian.
  if (identical(type, "bhhh")) {
    ## estfun()'s own reason, not a blanket "refit with keep_objective =
    ## TRUE": a robust or moment fit has no scores whatever it keeps.
    G <- tryCatch(estfun.sfareg(object), error = function(e) e)
    if (inherits(G, "error")) {
      stop("vcov(type = \"bhhh\"): the score matrix is unavailable for this ",
        "fit. ", .sfa_estfun_reason(G),
        call. = FALSE
      )
    }
    ## A weighted fit's scores are w_i s_i, and the outer product that estimates
    ## its information sum(w_i H_i) is sum(w_i s_i s_i'), not sum(w_i^2 s_i
    ## s_i'). With frequency weights the latter understated every standard error
    ## against the same data with the rows replicated.
    w <- object$weights
    .opg <- if (is.numeric(w) && length(w) == nrow(G)) {
      crossprod(G, G * ifelse(w > 0, 1 / w, 0))
    } else {
      crossprod(G)
    }
    ## As for the Hessian: conditional on a parameter at its bound.
    fixed <- .sfa_fixed(object, ncol(G))
    keep <- if (length(fixed) && length(fixed) < ncol(G)) {
      -fixed
    } else {
      seq_len(ncol(G))
    }
    u <- .units(object$objective, ncol(G))
    V <- tryCatch(
      .solve_hessian(.opg[keep, keep, drop = FALSE], u[keep]),
      error = function(e) NULL
    )
    if (!is.null(V) && length(keep) < ncol(G)) {
      full <- matrix(NA_real_, ncol(G), ncol(G))
      full[keep, keep] <- V
      V <- full
    }
    if (is.null(V)) {
      stop("vcov(type = \"bhhh\"): the outer product of gradients is singular.",
        .sfa_dead_parameters(object, G),
        call. = FALSE
      )
    }
    return(.sfa_map_vcov(
      V, attr(G, "par_index"), attr(G, "par_scale"),
      p, nm, "vcov(type = \"bhhh\")"
    ))
  }

  ## Sandwich and clustered covariances, computed HERE rather than left to the
  ## sandwich package.
  if (type %in% c("sandwich", "clustered")) {
    what <- sprintf("vcov(type = \"%s\")", type)
    G <- tryCatch(estfun.sfareg(object), error = function(e) e)
    if (inherits(G, "error")) {
      stop(what, ": the score matrix is unavailable for this fit. ",
        .sfa_estfun_reason(G),
        call. = FALSE
      )
    }
    ## BHHH needs no Hessian but still inverts crossprod(G), which these flat
    ## fits often kill too. notes/code_history/sfareg_methods.md.
    bhhh_ok <- !is.null(tryCatch(.solve_hessian(
      crossprod(G),
      .units(object$objective, ncol(G))
    ), error = function(e) NULL))
    bhhh_hint <- if (bhhh_ok) {
      " type = \"bhhh\" needs no Hessian and is defined here."
    } else {
      paste0(
        " type = \"bhhh\" needs no Hessian, but is also undefined ",
        "here: the outer product of the scores is singular too."
      )
    }
    H <- if (!is.null(object$opt)) object$opt$hessian else NULL
    if (is.null(H)) {
      stop(what, ": this covariance needs the Hessian for its bread and this ",
        "fit carries none (was optHessian = FALSE?).", bhhh_hint,
        if (!bhhh_ok) .sfa_dead_parameters(object, G),
        call. = FALSE
      )
    }
    Hi <- .sfa_free_inverse(object, H)
    if (is.null(Hi)) {
      stop(what, ": the Hessian is singular, so the bread is undefined.",
        bhhh_hint,
        .sfa_dead_parameters(object, G),
        call. = FALSE
      )
    }
    n <- nrow(G)
    if (identical(type, "sandwich")) {
      meat <- crossprod(G)
    } else {
      ## The unit a cluster indexes is the row of estfun()
      if (is.null(cluster)) {
        stop(what, ": `cluster` is required. It indexes the rows of the score ",
          "matrix, which is one row per ", if (!is.null(object$n_units)) {
            "firm"
          } else {
            "observation"
          }, " for this fit (length ", n, ").",
          call. = FALSE
        )
      }
      cl <- if (is.data.frame(cluster)) {
        interaction(cluster,
          drop = TRUE
        )
      } else {
        cluster
      }
      cl <- as.factor(cl)
      if (length(cl) != n) {
        stop(what, ": `cluster` has length ", length(cl), " but the score ",
          "matrix has ", n, " rows. Scores are per ",
          if (!is.null(object$n_units)) "firm" else "observation",
          " for this fit, so the cluster vector must be that long and in the ",
          "same order.",
          call. = FALSE
        )
      }
      Gc <- rowsum(G, cl, reorder = FALSE)
      M <- nrow(Gc)
      if (M < 2L) {
        stop(what, ": `cluster` has a single group, so a clustered covariance ",
          "is not identified.",
          call. = FALSE
        )
      }
      ## Cluster adjustment M/(M-1) ONLY, which is what sandwich::vcovCL()
      ## applies by default.
      meat <- crossprod(Gc) * (M / (M - 1))
    }
    V <- Hi %*% meat %*% Hi
    fixed <- .sfa_fixed(object, nrow(H))
    if (length(fixed) < nrow(H)) V[fixed, ] <- V[, fixed] <- NA_real_
    return(.sfa_map_vcov(
      V, attr(G, "par_index"), attr(G, "par_scale"),
      p, nm, what
    ))
  }

  ## The default path, and so the one every generic reaches.
  .void <- .sfa_se_void(object)
  if (!is.null(.void)) {
    warning("vcov(): this fit sits on the boundary recorded in ", .void,
      ", where no finite standard error exists for any coefficient, which is ",
      "why the fit reports NA for every one. Returning a matrix of NAs rather ",
      "than the inverse of a Hessian that happens to be invertible there. ",
      "For an alternative estimator, ask for one by name; see ?sfm and ",
      "?vcov.sfareg.",
      call. = FALSE
    )
    return(matrix(NA_real_, p, p, dimnames = list(nm, nm)))
  }

  ## A psfm_bootstrap(write_back = TRUE) copy: its standard errors are the
  ## bootstrap's, so its covariance must be too.
  if (!is.null(object$boot_vcov) && identical(dim(object$boot_vcov), c(p, p))) {
    V <- object$boot_vcov
    dimnames(V) <- list(nm, nm)
    return(V)
  }

  ## A robust divergence fit reports sandwich standard errors; the inverse
  ## Hessian of the divergence is not its covariance.
  if (!is.null(object$robust) && !identical(object$robust, "mle")) {
    V <- object$vcov_robust
    if (!is.null(V) && identical(dim(V), c(p, p))) {
      dimnames(V) <- list(nm, nm)
      return(.sfa_mask_vcov(V, object, p, nm, "vcov()"))
    }
    warning("vcov(): this robust fit (robust = ", dQuote(object$robust, FALSE),
      paste0(
        ") stores no sandwich covariance; returning a diagonal matrix ",
        "built from "
      ),
      "the reported standard errors.",
      call. = FALSE
    )
    se <- object$std.errors
    if (is.null(se) || length(se) != p) se <- rep(NA_real_, p)
    V <- diag(as.numeric(se)^2, nrow = p)
    dimnames(V) <- list(nm, nm)
    return(V)
  }

  if (!is.null(object$opt) && !is.null(object$opt$hessian)) {
    H <- object$opt$hessian
    ## The other standard errors are conditional on a parameter at its bound,
    ## so the covariance inverts the same block.
    V <- .sfa_free_inverse(object, H, fill = NA_real_)
    if (!is.null(V)) {
      V <- tryCatch(
        .sfa_map_vcov(V, object$par_index, object$par_scale, p, nm, "vcov()"),
        error = function(e) NULL
      )
      if (!is.null(V)) {
        return(.sfa_mask_vcov(V, object, p, nm, "vcov()"))
      }
    }
    warning("Hessian stored on this fit could not be inverted; falling back ",
      "to a diagonal approximation built from the reported standard errors.",
      call. = FALSE
    )
  }

  ## The coefficient covariance a non-likelihood fit computed itself (#258).
  V <- object$vcov_coef
  if (is.matrix(V) && identical(dim(V), c(p, p))) {
    dimnames(V) <- list(nm, nm)
    return(.sfa_mask_vcov(V, object, p, nm, "vcov()"))
  }

  if (!is.null(object$std.errors) && !all(is.na(object$std.errors))) {
    ## Silent here, a diagonal read as "no covariance" in Wald tests (#258).
    warning("vcov(): this fit stores no covariance matrix, only standard ",
      "errors; returning a diagonal matrix built from them. Its zero ",
      "covariances are not estimates.",
      call. = FALSE
    )
    V <- diag(object$std.errors^2, nrow = p)
    dimnames(V) <- list(nm, nm)
    return(.sfa_mask_vcov(V, object, p, nm, "vcov()"))
  }

  warning("No Hessian or standard errors are available on this fit (was ",
    "optHessian = FALSE?); returning a matrix of NAs.",
    call. = FALSE
  )
  matrix(NA_real_, p, p, dimnames = list(nm, nm))
}

## Degrees of freedom.
.sfa_est_names <- function(object) {
  par <- object$opt$par
  if (is.null(par)) {
    nm <- names(object$coefficients)
    return(if (is.null(nm)) {
      paste0("par", seq_along(object$coefficients))
    } else {
      nm
    })
  }
  p <- length(par)
  nm <- names(object$coefficients)
  if (length(nm) != p) {
    nm <- if (!is.null(names(par))) names(par) else paste0("par", seq_len(p))
  }
  nm
}

.sfa_npar <- function(object) {
  p <- if (!is.null(object$opt$par)) length(object$opt$par) else 0L
  if (p < 1L) length(object$coefficients) else as.integer(p)
}

## Why a fit carries no likelihood, named for the estimator that made it.
.sfa_not_ml_reason <- function(object) {
  est <- object$estimator
  mn <- object$model_name
  if (!is.null(est) && est %in% c("cols", "acols")) {
    return(paste0(
      "sfm(estimator = \"", est, "\") estimates by the method ",
      "of moments, not maximum likelihood"
    ))
  }
  if (!is.null(mn) && mn %in% c("GTRE_SEQ1", "GTRE_SEQ2", "SSFE")) {
    return(paste0(
      "psfm(\"", mn, "\") is a ",
      if (mn == "SSFE") "fixed-effects (LSDV)" else "moment-based",
      " estimator, not maximum likelihood"
    ))
  }
  "this fit stores no optimizer output"
}

logLik.sfareg <- function(object, ...) {
  ## The robust divergence estimators minimise an MLq / psi / density-power
  ## objective.
  if (!is.null(object$robust) && !identical(object$robust, "mle")) {
    warning("logLik(): the robust divergence estimators (robust = ",
      dQuote(object$robust, FALSE), ") minimise a divergence, not a negative ",
      "log-likelihood, so logLik(), and AIC()/BIC() with it, is not ",
      "defined for this fit. Refit with robust = \"mle\" to compare models on ",
      "the likelihood.",
      call. = FALSE
    )
    val <- NA_real_
    attr(val, "df") <- .sfa_npar(object)
    attr(val, "nobs") <- nobs.sfareg(object)
    class(val) <- "logLik"
    return(val)
  }
  if (is.null(object$opt) || is.null(object$opt$value)) {
    warning("logLik(): ", .sfa_not_ml_reason(object), ", so logLik() is not ",
      "defined for it.",
      call. = FALSE
    )
    ## Return a properly classed logLik carrying NA rather than a bare
    ## NA_real_.
    val <- NA_real_
    attr(val, "df") <- .sfa_npar(object)
    attr(val, "nobs") <- nobs.sfareg(object)
    class(val) <- "logLik"
    return(val)
  }
  ## Nonlinear least squares minimises a sum of squares.
  if (identical(object$model_name, "TTNLS")) {
    warning("logLik(): ttsfm(model_name = \"TTNLS\") is nonlinear least ",
      "squares, ",
      "so it has no log-likelihood and logLik(), AIC() and BIC() are NA.",
      call. = FALSE
    )
    return(structure(NA_real_,
      df = .sfa_npar(object), nobs = nobs.sfareg(object),
      class = "logLik"
    ))
  }
  ## opt$value is the OBJECTIVE the optimizer minimised, which is not always the
  ## negative log-likelihood.
  val <- if (is.numeric(object$logLik_unpenalised) &&
    length(object$logLik_unpenalised) == 1L &&
    is.finite(object$logLik_unpenalised)) {
    object$logLik_unpenalised
  } else {
    -object$opt$value
  }
  attr(val, "df") <- .sfa_npar(object)
  attr(val, "nobs") <- nobs.sfareg(object)
  class(val) <- "logLik"
  val
}

nobs.sfareg <- function(object, ...) {
  ## Rows USED, not rows supplied. Re-evaluating the call (below) counts the
  ## latter, so a fit on data with any missing value reported too many
  ## observations and BIC() was computed against the wrong n.
  if (!is.null(object$nobs) && is.finite(object$nobs)) {
    return(as.integer(object$nobs))
  }
  if (!is.null(object$data)) {
    return(nrow(object$data))
  }
  ## Failing an explicit count, any vector the fit stores one element of per
  ## observation is exact where re-evaluating the call is not.
  for (nm in c("exp_u_hat", "u_hat", "residuals", "med_u_hat")) {
    v <- object[[nm]]
    if (is.numeric(v) && length(v) > 0L) {
      return(length(v))
    }
  }
  if (is.numeric(object$u_posterior$mu_star)) {
    return(length(object$u_posterior$mu_star))
  }
  ## A fit without stored data (one saved before gap A45) falls back to
  ## re-evaluating the `data` argument of the recorded call.
  dcall <- object$call$data
  if (is.null(dcall)) {
    return(NA_integer_)
  }
  ## Validate what comes back before counting its rows: the ordering alone
  ## still lets a decoy in globalenv() through (gap A47).
  for (e in .sfa_data_envs(object, rev(sys.frames()))) {
    cand <- tryCatch(eval(dcall, envir = e), error = function(err) NULL)
    if (is.null(cand)) next
    if (!isTRUE(.sfa_data_check(object, cand)$ok)) next
    n <- tryCatch(nrow(as.data.frame(cand)), error = function(err) NULL)
    if (!is.null(n)) {
      return(as.integer(n))
    }
  }
  NA_integer_
}


## predict() / fitted() / residuals() for "sfareg".

## Environments a fit's `data` argument might resolve in, most trustworthy
## first: the formula's environment reaches a function-local fit, which a
## fixed parent.frame() depth cannot (gap A47).
.sfa_data_envs <- function(object, frames = list()) {
  envs <- list()
  fenv <- if (inherits(
    object$formula,
    "formula"
  )) {
    environment(object$formula)
  } else {
    NULL
  }
  if (is.environment(fenv)) envs <- c(envs, list(fenv))
  envs <- c(envs, Filter(is.environment, frames))
  c(envs, list(globalenv()))
}

## Arguments of the entry points that hold a formula whose variables must be
## complete for a row to be used.
.SFA_ROW_ARGS <- c(
  "uhet", "vhet", "muhet", "scaling", "shapehet", "hhet",
  "ghet", "whet", "classhet", "endogenous", "instruments"
)

## The rows a fit actually used: complete cases across every pipe segment at
## once, response included, the rule data_proc2() applies (gap A44), and
## across the determinant formulas given as arguments.
.sfa_complete_rows <- function(object, dat) {
  ## selsfm() estimates its frontier on the selected rows alone.
  if (!is.null(object$used_rows) && nrow(dat) >= max(object$used_rows)) {
    return(dat[object$used_rows, , drop = FALSE])
  }
  vars <- tryCatch(
    all.vars(stats::formula(Formula::Formula(object$formula))),
    error = function(e) character()
  )
  ## The determinant and instrument formulas given as arguments drop rows too.
  env <- if (inherits(
    object$formula,
    "formula"
  )) {
    environment(object$formula)
  } else {
    NULL
  }
  if (!is.environment(env)) env <- globalenv()
  for (a in .SFA_ROW_ARGS) {
    e <- if (is.call(object$call)) object$call[[a]] else NULL
    if (is.null(e)) next
    f <- tryCatch(eval(e, env), error = function(err) NULL)
    if (inherits(f, "formula")) vars <- c(vars, all.vars(f))
  }
  ## A `.` stands for every column of the data, each of which the fit needed
  ## complete (data_proc() expands it before its complete-case rule).
  if ("." %in% vars) vars <- c(vars, names(dat))
  vars <- intersect(unique(vars), names(dat))
  if (!length(vars)) {
    return(dat)
  }
  keep <- stats::complete.cases(dat[, vars, drop = FALSE])
  if (all(keep)) dat else dat[keep, , drop = FALSE]
}

## OLS residuals of the frontier on the rows a fit used.
.sfa_anchor_resid <- function(X, Y) {
  tryCatch(as.numeric(stats::lm.fit(as.matrix(X), as.numeric(Y))$residuals),
    error = function(e) NULL
  )
}

## Does `dat` identify itself as this fit's data?
.sfa_data_check <- function(object, dat) {
  no <- function(what) list(ok = FALSE, checked = what)
  dat <- tryCatch(as.data.frame(dat), error = function(e) NULL)
  if (is.null(dat) || !nrow(dat)) {
    return(no("none"))
  }

  ## Tier 3, always available: every variable the formula names is present.
  vars <- tryCatch(all.vars(stats::formula(Formula::Formula(object$formula))),
    error = function(e) character()
  )
  if (length(vars) && !all(vars %in% names(dat))) {
    return(no("variables"))
  }

  ## Tier 1, decisive where the fit kept its OLS residuals.
  orr <- object$ols_residuals
  if (is.null(orr)) orr <- object$anchor_resid
  orr <- suppressWarnings(tryCatch(as.numeric(orr), error = function(e) NULL))
  if (length(orr)) {
    own <- tryCatch(
      {
        f1 <- stats::formula(Formula::Formula(object$formula), lhs = 1, rhs = 1)
        ## On the rows the fit used: lm() would keep a row dropped only for a
        ## missing variance determinant, and the lengths would disagree.
        as.numeric(stats::resid(stats::lm(f1, data = .sfa_complete_rows(
          object,
          dat
        ))))
      },
      error = function(e) NULL,
      warning = function(w) NULL
    )
    if (!is.null(own)) {
      if (length(own) != length(orr)) {
        return(no("ols_residuals"))
      }
      ok <- isTRUE(all.equal(own, orr, tolerance = 1e-6)) ||
        isTRUE(all.equal(-own, orr, tolerance = 1e-6))
      return(list(ok = ok, checked = "ols_residuals"))
    }
  }

  ## Tier 2: a count of rows USED, taken only from fields the fit stored
  ## outright.
  n_used <- NA_integer_
  if (!is.null(object$nobs) && length(object$nobs) == 1L &&
    is.finite(object$nobs)) {
    n_used <- as.integer(object$nobs)
  }
  if (is.na(n_used)) {
    for (nm in c("exp_u_hat", "u_hat", "residuals", "med_u_hat")) {
      v <- object[[nm]]
      if (is.numeric(v) && length(v) > 0L) {
        n_used <- length(v)
        break
      }
    }
  }
  if (is.na(n_used) && is.numeric(object$u_posterior$mu_star)) {
    n_used <- length(object$u_posterior$mu_star)
  }
  if (!is.na(n_used)) {
    ## Rows SUPPLIED may exceed rows USED, because the fit dropped incomplete
    ## cases. A lower bound is the most this check can honestly assert.
    return(list(ok = nrow(dat) >= n_used, checked = "nobs"))
  }

  ## Structure only: a fit that stores none of the above. Every entry point's
  ## main path now stores at least `nobs`; a same-shaped decoy passes here.
  list(ok = TRUE, checked = "variables")
}

## Recover the data a fit was built from.
.sfa_keep_data <- function(results, data) {
  if (is.null(results[["data", exact = TRUE]]) && !is.null(data)) {
    results$data <- data
  }
  results
}

## An environment in which the fit's call finds the data it was fitted to, under
## the name the call uses. Returns the call too, since its `data` may be an
## expression rather than a name.
.sfa_refit_env <- function(object, env) {
  cl <- object$call
  d <- object[["data", exact = TRUE]]
  if (!is.null(d)) {
    if (!is.name(cl$data)) cl$data <- quote(.sfa_fit_data)
    env <- new.env(parent = env)
    assign(as.character(cl$data), d, envir = env)
  }
  list(call = cl, env = env)
}

.sfa_data <- function(object, newdata = NULL) {
  if (!is.null(newdata)) {
    return(as.data.frame(newdata))
  }
  if (!is.null(object$data)) {
    return(as.data.frame(object$data))
  }
  dcall <- object$call$data
  if (is.null(dcall)) {
    stop("Cannot recover the data used to fit this model. Pass `newdata` ",
      "explicitly.",
      call. = FALSE
    )
  }
  frames <- rev(sys.frames())
  checked <- "none"
  for (e in .sfa_data_envs(object, frames)) {
    cand <- tryCatch(eval(dcall, envir = e), error = function(err) NULL)
    if (is.null(cand)) next
    chk <- .sfa_data_check(object, cand)
    checked <- chk$checked
    if (isTRUE(chk$ok)) {
      return(as.data.frame(cand))
    }
  }
  stop("Cannot recover the data used to fit this model: `", deparse(dcall),
    "` could not be found, or what was found is not the data this model was ",
    "fitted to (strongest available check: ", checked, "). Pass `newdata` ",
    "explicitly.",
    call. = FALSE
  )
}

## Frontier design matrix and the matching beta, for any sfareg model.
.sfa_xb <- function(object, newdata = NULL) {
  ## "LCM_CN" is the exception: its classes differ only in sigma_v and share
  ## one frontier, which coef() reports unsuffixed.
  if (is.character(object$model_name) && startsWith(object$model_name, "LCM") &&
    !identical(object$model_name, "LCM_CN")) {
    stop("A latent class fit has one frontier per class, so there is no ",
      "single ",
      "frontier to predict from. Use efficiency(), which weights the classes ",
      "by their posterior probabilities.",
      call. = FALSE
    )
  }
  if (identical(object$model_name, "KTS")) {
    stop("A KTS fit (selsfm(model_name = \"kts\")) has two frontiers, one per ",
      paste0(
        "technology, so there is no single frontier to predict from. ",
        "coef() holds "
      ),
      "both, as the t0. and t1. rows; efficiency() gives the scores.",
      call. = FALSE
    )
  }
  dat <- .sfa_data(object, newdata)
  f1 <- stats::formula(Formula::Formula(object$formula), lhs = 1, rhs = 1)

  ## Apply the fit's own row rule before building, or the rebuild keeps rows
  ## the fit dropped and the result misaligns against u_hat (gap A44). Not for
  ## `newdata`: there the caller chooses the rows.
  if (is.null(newdata)) {
    dat <- .sfa_complete_rows(object, dat)
  }
  tt <- stats::delete.response(stats::terms(f1, data = dat))
  if (is.null(newdata)) {
    mm <- stats::model.matrix(tt, data = dat)
  } else {
    ## Factor levels and the constants behind poly(), scale() and the like come
    ## from the estimation sample. Rebuilt from `newdata` they would differ, and
    ## each row would be predicted from the wrong columns.
    ## The terms come from the estimation sample too: a `.` expanded against
    ## `newdata` takes in any extra column it has, the reference frame below
    ## then fails, and the fallback dropped the estimation levels.
    ref <- tryCatch(
      {
        d0 <- .sfa_complete_rows(object, .sfa_data(object))
        stats::model.frame(stats::delete.response(stats::terms(f1, data = d0)),
          data = d0
        )
      },
      error = function(e) NULL
    )
    if (is.null(ref)) {
      mm <- stats::model.matrix(tt, data = dat)
    } else {
      tr <- stats::terms(ref)
      mf <- stats::model.frame(tr,
        data = dat, xlev = stats::.getXlevels(tr, ref),
        na.action = stats::na.pass
      )
      mm <- stats::model.matrix(tr, mf)
    }
  }
  cf <- object$coefficients
  ix <- .frontier_index(colnames(mm), names(cf))
  nm <- names(ix)
  if (!length(nm)) {
    stop("None of this fit's coefficients match the frontier design matrix; ",
      "cannot form a prediction.",
      call. = FALSE
    )
  }
  list(
    xb = as.numeric(mm[, nm, drop = FALSE] %*% cf[ix]), data = dat,
    formula = f1
  )
}

predict.sfareg <- function(object, newdata = NULL,
                           type = c("frontier", "response", "efficiency"),
                           ...) {
  type <- match.arg(type)
  if (identical(type, "efficiency")) {
    ## With newdata, the residual comes from newdata's own response and the
    ## fit's predictor is evaluated on it at the fitted parameters.
    if (!is.null(newdata)) {
      return(.predict_eff_newdata(object, newdata))
    }
    ## The same chain efficiency(type = "bc") walks (A78), so the two
    ## generics cannot disagree about whether a fit has an efficiency: esfm()
    ## stores $Efficiency, which this used to miss.
    te <- object$exp_u_hat
    if (is.null(te)) te <- object$efficiency
    if (is.null(te)) te <- object$Efficiency
    if (is.null(te)) te <- object$U
    if (is.null(te)) {
      stop("This model (", object$model_name, ") does not return an ",
        "efficiency ",
        "prediction; see ?sfm for which models do.",
        call. = FALSE
      )
    }
    return(as.numeric(te))
  }
  z <- .sfa_xb(object, newdata)
  if (identical(type, "frontier")) {
    return(z$xb)
  }

  ## "response": the frontier shifted by E[u | e], the same u that
  ## efficiency(type = "jlms") reports. -log(exp_u_hat) is not E[u | e] (A68,
  ## A88), so a fit that stores only the Battese-Coelli score is refused.
  if (!is.null(newdata)) {
    stop("type = \"response\" is only available for the estimation sample.",
      call. = FALSE
    )
  }
  u <- .eff_jlms_u(object)
  if (is.null(u)) {
    stop("predict(type = \"response\") needs E[u | e], which model ",
      if (is.null(object$model_name)) "unknown" else object$model_name,
      " does not store. Use type = \"frontier\", or efficiency() for the ",
      "Battese-Coelli score.",
      call. = FALSE
    )
  }
  cost <- .is_cost_fit(object)
  if (is.na(cost)) {
    stop(.cost_fit_unknown("predict(type = \"response\")"),
      call. = FALSE
    )
  }
  z$xb - (if (cost) -1 else 1) * as.numeric(u)
}

## TRUE for a cost frontier (inefdec = FALSE), FALSE for production.
.is_cost_fit <- function(object) {
  ## Every fit records the orientation it used, so a saved one resolves without
  ## re-evaluating the call's `inefdec` in an environment that may be gone.
  v <- object$inefdec
  if (length(v) == 1L && is.character(v)) {
    return(grepl("cost", v, ignore.case = TRUE))
  }
  if (length(v) == 1L && is.logical(v) && !is.na(v)) {
    return(!v)
  }
  v <- object$call$inefdec
  if (is.null(v)) {
    return(FALSE)
  }
  if (!is.logical(v)) {
    env <- tryCatch(environment(stats::formula(object$formula)),
      error = function(e) NULL
    )
    v <- tryCatch(eval(v, if (is.null(env)) globalenv() else env),
      error = function(e) NA
    )
  }
  if (length(v) != 1L || !is.logical(v) || is.na(v)) {
    return(NA)
  }
  !v
}

.cost_fit_unknown <- function(what) {
  paste0(
    what, ": cannot tell whether this fit is a production or a cost ",
    "frontier, because its call gives `inefdec` as a name that no longer ",
    "evaluates. Refit with inefdec = TRUE or FALSE written out."
  )
}

fitted.sfareg <- function(object, ...) .sfa_xb(object)$xb

residuals.sfareg <- function(object, ...) {
  z <- .sfa_xb(object)
  yv <- .response_name(z$formula)
  y <- tryCatch(.add_response_column(z$formula, z$data, yv)[[yv]],
    error = function(e) NULL
  )
  if (is.null(y)) {
    stop("Response '", yv, "' not found in the fit's data; cannot form ",
      "residuals.",
      call. = FALSE
    )
  }
  as.numeric(y) - z$xb
}
