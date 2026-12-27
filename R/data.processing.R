# Package-level constants
.SFA_CONSTANTS <- list(
  CLIP_Z1_UPPER = 37,
  CLIP_Z1_LOWER = -37,
  CLIP_Z2_UPPER = 8,
  CLIP_Z2_LOWER = -37,
  HALTON_DISCARD = 1000,
  ## z above which the NE branch uses the analytic tilt difference.
  NE_TILT_SWITCH = 30,
  MIN_POSITIVE = .Machine$double.eps,
  ## Total objective penalty for a draw the likelihood cannot evaluate (A56).
  NONFINITE_PENALTY = 1e12,
  LOG_SQRT_2PI = 0.918938533204672741780329736406,
  MAX_VALUE = .Machine$double.xmax,
  ## Safe upper bound for arguments passed to exp() -- exp(700) ~= 1.01e304,
  ## comfortably under .Machine$double.xmax (~1.80e308).
  EXP_CLIP_UPPER = 700,
  ## Per-observation penalty when a parameter leaves its domain: decisively
  ## worse than any optimum, small enough to keep optim()'s gradient usable.
  ## Swept; see the note in notes/code_history/data.processing.md.
  DOMAIN_PENALTY_PER_OBS = 1e4,
  ## Half-widths of the box .search_box() draws around the current point, for
  ## the psoptim stage (WIDE) and the final optim() stage (FINAL).
  BOX_WIDE = 1,
  BOX_FINAL = 0.5,
  BOX_WIDE_PANEL_Z = 10,
  BOX_FINAL_PANEL_Z = 1,
  BOX_BOBYQA_GTRE = 3,
  BOX_PANEL = 2
)

## Second data cleaning for missing values
data_proc2 <- function(data, data_x, fancy_vars, fancy_vars_z, data_z, y_var,
                       x_vars_vec, halton_num, individual, N, model_name,
                       rand.gtre,
                       sim_ctrl = list(), fancy_vars_zp = NULL,
                       data_zp = NULL) {
  data <- data[rownames(data_x), , drop = FALSE]

  if (isTRUE(length(fancy_vars) > 0)) {
    data_inter <- cbind(data, data_x[, fancy_vars])
    colnames(data_inter) <- c(colnames(data), fancy_vars)
    data <- data_inter
  } else {}

  if (isTRUE(length(fancy_vars_z) > 0)) {
    data_inter <- cbind(data, data_z[, fancy_vars_z])
    colnames(data_inter) <- c(colnames(data), fancy_vars_z)
    data <- data_inter
  } else {}

  ## Columns the third segment builds (log(zp), factor levels), less any already
  ## carried for the second.
  new_zp <- setdiff(fancy_vars_zp, names(data))
  if (length(new_zp)) {
    data[new_zp] <- as.data.frame(data_zp[, new_zp, drop = FALSE],
      check.names = FALSE
    )
  }

  Y <- as.matrix(subset(data, select = y_var))
  data_i_vars <- as.matrix(data.frame(subset(data, select = x_vars_vec)))

  if (model_name %in% c("GTRE", "TRE")) {
    FD <- .re_firm_data(data, individual, N, y_var, halton_num, rand.gtre,
      sim_ctrl,
      blocks = list(x = x_vars_vec)
    )
    Y <- FD$y
    data_i_vars <- FD$blocks$x

    result_gtre_tre <- c(
      FD[c("R", "R_H", "indiv", "t", "data_i")],
      list(eps = as.list(rep(0, N))), FD[c("d1", "d2")], list(data_x = data_x)
    )
  }

  result <- list(data, Y, data_i_vars)
  names(result) <- c("data", "Y", "data_i_vars")

  if (model_name %in% c("GTRE", "TRE")) {
    result <- c(result, result_gtre_tre)
  }

  result
}

## `y ~ .` written out against `data`, so the dot cannot pick up columns added
## later (a transformed response). Keeps the formula's environment.
.expand_dot <- function(formula, data) {
  if ("." %in% all.vars(formula)) {
    formula <- stats::formula(stats::terms(formula, data = data))
  }
  formula
}

## psfm()'s `y ~ .`: the panel index columns name the unit and the period, so
## they are not regressors. Expanded against `data` less `exclude`, in the
## frontier segment only; the variance segments are carried over as written.
.expand_dot_panel <- function(formula, data, exclude) {
  FF <- Formula::Formula(formula)
  fx <- stats::formula(FF, lhs = 1, rhs = 1)
  if (!"." %in% all.vars(fx[[3L]])) {
    return(formula)
  }
  dd <- as.data.frame(data)
  dd <- dd[, setdiff(names(dd), exclude), drop = FALSE]
  fx <- .expand_dot(fx, dd)
  .dp <- function(e) paste(deparse(e, width.cutoff = 500L), collapse = " ")
  nrhs <- length(FF)[2L]
  segs <- if (nrhs > 1L) {
    vapply(seq.int(2L, nrhs), function(k) {
      .dp(stats::formula(FF, lhs = 0, rhs = k)[[2L]])
    }, character(1))
  }
  out <- stats::as.formula(paste(c(.dp(fx), segs), collapse = " | "))
  environment(out) <- environment(formula)
  out
}

## Inital Data cleaning and Processing
data_proc <- function(formula, data, model_name, individual = NULL, inefdec) {
  if (model_name == "GTRE_Z") {
    formula <- .format_formula(formula)
  }
  ## TRE_Z and FD read one variance segment; an omitted one means `| 1`.
  if (model_name %in% c(
    "TRE_Z",
    "FD"
  ) && length(Formula::Formula(formula))[2] < 2) {
    formula_env <- environment(formula)
    formula <- as.formula(paste(paste(format(formula), collapse = ""), "| 1"))
    environment(formula) <- formula_env
  }

  data_z <- formula_z <- z_vars <- intercept_z <- z_vars_vec <- z_z_vec <-
    n_z_vars <- formula_zp <- data_zp <- zp_vars <-
    intercept_zp <- zp_vars_vec <- n_zp_vars <- zp_zp_vec <- fancy_vars_zp <-
    NULL
  n_z_vars <- NA ## maybe make condition here making this default to null

  ## Formula parsing via .parse_pipe_formula() (matrix_utils.R), which uses
  ## Formula::Formula().
  parsed_f <- .parse_pipe_formula(formula)
  formula_x <- parsed_f$formula_x
  y_var <- parsed_f$y_var
  form_parts <- list("~", y_var, rep(NA_character_, parsed_f$n_parts))

  if (model_name %in% c("TTNE", "TTHN", "TTNLS")) {
    formula0 <- .format_formula(formula)
    formula <- formula0
    parsed_f <- .parse_pipe_formula(formula)
    formula_x <- parsed_f$formula_x
    y_var <- parsed_f$y_var
    form_parts <- list("~", y_var, rep(NA_character_, parsed_f$n_parts))
  }

  ## Expand a `.` against the data as supplied, before a transformed response
  ## is added as a column: expanded after, `log(y) ~ .` would put log(y) on its
  ## own right-hand side.
  data_in <- data
  formula_x <- .expand_dot(formula_x, data_in)
  data <- .add_response_column(formula_x, data, y_var)

  ## Keep the rows complete in EVERY segment, the response included, before any
  ## design is built.
  .segs <- c(
    list(formula_x), if (parsed_f$n_parts >= 2) list(parsed_f$formula_z),
    if (parsed_f$n_parts >= 3) list(parsed_f$formula_zp)
  )
  is_complete <- Reduce(`&`, lapply(.segs, function(f) {
    stats::complete.cases(stats::model.frame(f,
      data = data,
      na.action = stats::na.pass
    ))
  }))
  if (!any(is_complete)) {
    stop("no row of `data` is complete for every variable in the formula.",
      call. = FALSE
    )
  }
  if (!all(is_complete)) data <- data[is_complete, , drop = FALSE]
  data_orig <- data

  if (parsed_f$n_parts >= 2) {
    formula_z <- parsed_f$formula_z
    data_z <- data_conform(formula = formula_z, data = data)
    if (model_name == "NHN") {
      model_name <- "NHN_Z"
    }
    if (model_name == "NE") {
      model_name <- "NE_Z"
    }
    if (model_name == "GTRE") {
      model_name <- "GTRE_Z"
      formula0 <- .format_formula(formula) ## redefine formula for GTRE_Z
      formula <- formula0
      parsed_f <- .parse_pipe_formula(formula)
      formula_x <- .expand_dot(parsed_f$formula_x, data_in)
      y_var <- parsed_f$y_var
      formula_z <- parsed_f$formula_z
      data_z <- data_conform(formula = formula_z, data = data)
      form_parts <- list("~", y_var, rep(NA_character_, parsed_f$n_parts))
    }
    if (model_name == "TRE") {
      model_name <- "TRE_Z"
    }
    if (model_name %in% c("THT", "NTN", "CHC", "NU", "tHN")) {
      return(c("Currently building this functionality"))
    } # else{z_vars <- NULL}
  }

  if (parsed_f$n_parts >= 3) {
    formula_zp <- parsed_f$formula_zp
    data_zp <- data_conform(formula = formula_zp, data = data)
  }


  data_x <- data_conform(formula = formula_x, data = data)
  .who <- paste0("model_name = \"", model_name, "\"")
  .stop_if_aliased(data_x, "the frontier", .who)
  .stop_if_aliased(data_z, "the second formula segment", .who)
  .stop_if_aliased(data_zp, "the third formula segment", .who)

  intercept <- attr(terms(formula_x, data = data), "intercept")
  inefdec_n <- if (isTRUE(inefdec)) {
    1
  } else {
    -1
  }
  inefdec_TF <- if (isTRUE(inefdec)) {
    TRUE
  } else {
    FALSE
  }
  x_vars_vec <- if (model_name %in% c(
    "TFE", "TFE_WMLE", "FD",
    "SSFE"
  ) && intercept == 1) {
    colnames(data_x)[-c(1)]
  } else {
    colnames(data_x)
  }
  n_x_vars <- length(x_vars_vec)
  x_vars <- x_vars_vec
  x_x_vec <- rep(0, length = n_x_vars)
  fancy_vars <- setdiff(colnames(data_x), colnames(data))
  fancy_vars_z <- NULL

  N <- NULL
  if (is.null(individual)) {} else {
    N <- length(unique(as.character(data[[individual]])))
  }

  if (length(unlist(form_parts)) > 3) {
    intercept_z <- attr(terms(formula_z, data = data), "intercept")
    z_vars_vec <- if (model_name %in% c(
      "TFE", "TFE_WMLE",
      "FD"
    ) && intercept_z == 1) {
      colnames(data_z)[-c(1)]
    } else {
      colnames(data_z)
    }
    n_z_vars <- length(z_vars_vec)
    z_vars <- z_vars_vec
    z_z_vec <- rep(0, length = n_z_vars)
    fancy_vars_z <- setdiff(colnames(data_z), colnames(data))
  }

  if (length(unlist(form_parts)) > 4) {
    intercept_zp <- attr(terms(formula_zp), "intercept")
    zp_vars_vec <- if (model_name %in% c(
      "TFE", "TFE_WMLE",
      "FD"
    ) && intercept_zp == 1) {
      colnames(data_zp)[-c(1)]
    } else {
      colnames(data_zp)
    }
    n_zp_vars <- length(zp_vars_vec)
    zp_vars <- zp_vars_vec
    zp_zp_vec <- rep(0, length = n_zp_vars)
    fancy_vars_zp <- setdiff(colnames(data_zp), colnames(data))
  }


  result <- list(
    data_orig, form_parts, formula_x, y_var, model_name, data_x, intercept,
    inefdec_n, inefdec_TF,
    x_vars_vec, n_x_vars, x_vars, x_x_vec, fancy_vars, fancy_vars_z, n_z_vars,
    N,
    formula_z, z_vars, data_z, intercept_z, z_vars_vec, z_z_vec, n_z_vars,
    formula_zp,
    data_zp, zp_vars, intercept_zp, zp_vars_vec, n_zp_vars, zp_zp_vec,
    fancy_vars_zp, formula
  )

  names(result) <- c(
    "data_orig", "form_parts", "formula_x", "y_var", "model_name", "data_x",
    "intercept", "inefdec_n",
    "inefdec_TF", "x_vars_vec", "n_x_vars", "x_vars", "x_x_vec", "fancy_vars",
    "fancy_vars_z", "n_z_vars", "N",
    "formula_z", "z_vars", "data_z", "intercept_z", "z_vars_vec", "z_z_vec",
    "n_z_vars", "formula_zp",
    "data_zp", "zp_vars", "intercept_zp", "zp_vars_vec", "n_zp_vars",
    "zp_zp_vec", "fancy_vars_zp", "formula"
  )
  result
}

## A design column that is a linear combination of the others has no
## estimate; the fitters failed on it in a dozen different ways (#276).
.stop_if_aliased <- function(X, what, caller) {
  if (!is.matrix(X) || ncol(X) < 2L || nrow(X) < ncol(X)) {
    return(invisible(NULL))
  }
  qx <- qr(X, tol = 1e-7)
  if (qx$rank == ncol(X)) {
    return(invisible(NULL))
  }
  al <- colnames(X)[qx$pivot[(qx$rank + 1L):ncol(X)]]
  one <- length(al) == 1L
  stop(caller, ": in ", what, ", ", if (one) "column " else "columns ",
    paste0("`", al, "`", collapse = ", "), if (one) " is" else " are",
    " a linear combination of the other columns, so ",
    if (one) "it has" else "they have", " no estimate (lm() would report ",
    if (one) "it" else "them", " as NA). Remove ", if (one) "it" else "them",
    " from the formula.",
    call. = FALSE
  )
}

## lm code for data
data_conform <- function(formula, data, na.action, method = "qr",
                         model = TRUE, x = FALSE, y = FALSE, qr = TRUE,
                         singular.ok = TRUE,
                         contrasts = NULL, offset, ...) {
  mf <- match.call(expand.dots = FALSE)
  m <- match(c(
    "formula", "data", "subset", "weights", "na.action",
    "offset"
  ), names(mf), 0L)
  mf <- mf[c(1L, m)]
  mf$drop.unused.levels <- TRUE
  mf[[1L]] <- quote(stats::model.frame)
  mf <- eval(mf, parent.frame())
  if (method == "model.frame") {
    return(mf)
  } else if (method != "qr") {
    warning(gettextf("method = '%s' is not supported. Using 'qr'", method),
      domain = NA, call. = FALSE
    )
  }
  mt <- attr(mf, "terms")
  y <- model.response(mf, "numeric")
  x <- model.matrix(mt, mf, contrasts)
  x
}

## Basic PCS code for regression on intercept
pcs_c <- function(Y, inefdec = TRUE, Method = formals(psfm)$Method) {
  ## Random starting values, drawn under a fixed local seed with the caller's
  ## RNG state restored: see notes/code_history/data.processing.md.
  .rng_state <- .rng_snapshot()
  set.seed(20260913L)
  sigma_u <- runif(n = 1, min = 0.04, max = 1)
  sigma_v <- runif(n = 1, min = 0.04, max = 1)
  beta_0 <- runif(n = 1, min = 0.04, max = 1)
  .rng_restore(.rng_state)

  lambda <- sigma_u / sigma_v
  sigma <- sqrt(sigma_u^2 + sigma_v^2)

  uy <- .unit_of(stats::sd(Y))
  start_v <- unname(c(lambda, sigma * uy, beta_0 * uy))
  inefdec_n <- if (isTRUE(inefdec)) {
    1
  } else {
    -1
  }

  fn <- function(x) {
    eps <- inefdec_n * (Y - x[3])
    like <- sum(log((2 / x[2]) *
      pmax(dnorm(eps / x[2]), eps * 0 + .Machine$double.eps) *
      pmax(pnorm(-eps * x[1] / x[2]), eps * 0 + .Machine$double.eps)))
    -like[is.finite(like)]
  }
  opt <- .optim_u(
    par = start_v,
    fn = .with_units(fn, c(1, uy, uy)),
    lower = c(0.01, 0.01 * uy, -Inf),
    control = list(maxit = 300, REPORT = 1, trace = 0, pgtol = 0),
    hessian = FALSE,
    method = Method
  )
  list(opt, Y)
}


## What -opt$value actually is for this fit.
.sfa_objective_label <- function(x) {
  if (!is.null(x$robust) && !identical(x$robust, "mle")) {
    paste0(x$robust, " objective (NOT a log likelihood):")
  } else if (identical(x$model_name, "TTNLS")) {
    "minus the residual sum of squares:"
  } else if (isTRUE(x$penalty_c > 0)) {
    "penalised log likelihood:"
  } else {
    "log likelihood:"
  }
}

summary.sfareg <- function(object, ...) {
  # Perform specific summary calculations and formatting
  cat("--- SFA Regression Model Summary ---\n")
  cat("Formula:", deparse(object$formula), "\n")
  cat("Total time:", .format_time(object$total_time), "\n")
  cat("Model Output:\n")
  print(object$out)
  if (is.numeric(object$opt$value)) {
    ## Named for what it actually is: the robust estimators minimise a
    ## divergence, and calling that a log-likelihood invites comparisons
    ## across objectives that are not comparable.
    cat(.sfa_objective_label(object), -object$opt$value, "\n")
  }
  .sfa_report_eta(object)
  .sfa_report_convergence(object)
  .sfa_report_boundary(object)
  ## return original object
  invisible(object)
}

print.sfareg <- function(x, ...) {
  # Perform specific summary calculations and formatting
  cat("--- SFA Regression Model Summary ---\n")
  if (length(x$model_name)) cat("Model:", x$model_name[1L], "\n")
  cat("Formula:", deparse(x$formula), "\n")
  cat("Total time:", .format_time(x$total_time), "\n")
  cat("Model Output:\n")

  print(x$out)
  if (is.numeric(x$opt$value)) {
    cat(.sfa_objective_label(x), -x$opt$value, "\n")
  }
  .sfa_report_eta(x)
  .sfa_report_convergence(x)
  .sfa_report_boundary(x)
  invisible(x)
}

## BC92's decay parameter is in a row called "time"; say so under the table.
.sfa_report_eta <- function(x) {
  if (identical(x$model_name, "BC92") && "time" %in% rownames(x$out)) {
    cat("NOTE: row \"time\" is the decay parameter eta (also fit$eta);",
      " eta > 0 means\n  inefficiency falls over time.\n",
      sep = ""
    )
  }
}

## A variance scale sitting on the zero boundary, shown by both print() and
## summary().
.sfa_report_boundary <- function(x) {
  ## Two cases, and they read in OPPOSITE directions (A60). This used to cite
  ## Waldman for both, which exculpates the fit the skew says is suspect.
  if (isTRUE(x$sigma_u_at_bound)) {
    if (isTRUE(x$wrong_skew)) {
      cat("NOTE: sigma_u is on the zero boundary and the OLS residuals have",
        " the wrong\n  skew. Under wrong skewness this is the correct MLE, not",
        " a failure\n  (Waldman 1982); see ?skewness_test for a p-value.\n",
        sep = ""
      )
    } else if (identical(x$model_name, "tHN")) {
      ## tHN's own note below gives the model-specific reading, on its own
      ## threshold; print only the fact when that one has not fired.
      if (!isTRUE(x$thn_sigma_u_at_bound)) {
        cat("NOTE: sigma_u is on the zero boundary. For tHN, heavy-tailed",
          " noise absorbing\n  the one-sided component is a known property of",
          " the model rather than a\n  numerical failure. See ?sfm.\n",
          sep = ""
        )
      }
    } else {
      cat("NOTE: sigma_u is on the zero boundary, but the OLS residuals are",
        " skewed the\n  ", .skew_frame(isTRUE(.is_cost_fit(x)))$right_way,
        ", which is evidence",
        " that inefficiency\n  is present. The boundary is therefore unlikely",
        " to be the MLE and this fit\n  may not be a maximum. Check",
        " convergence and refit from other starting\n  values. The Waldman",
        " (1982) wrong-skew reading does not apply here.\n",
        sep = ""
      )
    }
  }
  ## tHN reports the same condition under its own name, and for its own reason:
  ## heavy-tailed noise can absorb the whole one-sided component, so this is not
  ## the wrong-skew story and must not cite it.
  if (isTRUE(x$thn_sigma_u_at_bound)) {
    cat(
      paste0(
        "NOTE: sigma_u is on the zero boundary, so this fit reports ",
        "essentially"
      ),
      " no\n  inefficiency and the efficiency scores are uninformative. Heavy-",
      paste0(
        "tailed\n  noise absorbing the one-sided component is a known ",
        "property of"
      ),
      " tHN,\n  not necessarily a numerical failure. See ?sfm.\n",
      sep = ""
    )
  }
  if (isTRUE(x$sigh_at_bound) || isTRUE(x$sigr_at_bound)) {
    gone <- if (isTRUE(x$sigh_at_bound)) "sigh" else "sigr"
    kept <- if (isTRUE(x$sigh_at_bound)) "sigr" else "sigh"
    cat("NOTE: ", gone, " is on the zero boundary, so the two persistent",
      " components\n  have merged: ", kept, paste0(
        " has absorbed its ",
        "variance and the"
      ),
      " intercept has\n  absorbed its mean. Frequently the correct MLE rather",
      " than a failure;\n  read the persistent scales together, and treat",
      " both the split and any\n  level from coef() as unidentified in this",
      " sample. See ?psfm.\n",
      sep = ""
    )
  }
  ## A standard error that could not be computed at all, named for the same
  ## reason as the flags above: a warning does not survive saveRDS().
  if (!is.null(x$se_unresolved)) {
    cat("NOTE: no standard error could be computed for ",
      paste(x$se_unresolved$parameters, collapse = ", "), " (",
      x$se_unresolved$n_missing, " of ", x$se_unresolved$n_par,
      " parameters)",
      if (isTRUE(x$se_unresolved$indefinite)) {
        ": the Hessian at the reported\n  point is not positive definite"
      } else {
        ""
      },
      paste0(
        ". Either the point is not a maximum or it is a\n  boundary ",
        "solution, and"
      ),
      " the two readings differ. Inspect $se_unresolved.\n",
      sep = ""
    )
  }
  invisible(NULL)
}

## One line on how the optimizer finished, shown by both print() and
## summary().
.sfa_report_convergence <- function(x) {
  cc <- x$opt$convergence
  if (is.null(cc) || !length(cc) || is.na(cc)) {
    return(invisible(NULL))
  }
  if (identical(as.integer(cc), 0L)) {
    cat("convergence: 0 (converged)\n")
  } else {
    cat("convergence: ", cc, ": ",
      switch(as.character(cc),
        "1" = "ITERATION LIMIT REACHED; this is not a converged optimum",
        "10" = "Nelder-Mead simplex degenerated",
        "51" = "L-BFGS-B warning",
        "52" = "L-BFGS-B error",
        "99" = paste0(
          "final optim() polish stage did not produce a usable ",
          "result; the preceding stage's estimates are reported"
        ),
        "see ?optim for this code"
      ), "\n",
      sep = ""
    )
    if (!is.null(x$opt$message)) {
      cat("  optimizer message: ", x$opt$message,
        "\n",
        sep = ""
      )
    }
    ## A non-zero code frequently means only that the final polish stage could
    ## not improve on an already-converged point.
    cat("  a non-zero code does not by itself mean the fit failed;\n")
    cat(paste0(
      "  run sfa_diagnostics() on this fit to see the gradient and ",
      "Hessian.\n"
    ))
  }
  invisible(NULL)
}
