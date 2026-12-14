## Mundlak / Mundlak-Maddala adjustment terms for the true effects panel models.

## Frontier regressors, i.e. the variables in the first pipe segment. The later
## segments parameterize variances and are not part of f(x), so averaging them
## would be meaningless.
.frontier_vars <- function(formula) {
  s <- paste(deparse(formula), collapse = " ")
  rhs <- sub("^[^~]*~", "", s)
  rhs1 <- strsplit(rhs, "|", fixed = TRUE)[[1L]][1L]
  all.vars(stats::as.formula(paste("~", rhs1)))
}

## Insert new terms into the FIRST pipe segment, leaving any variance segments
## untouched.
.add_to_frontier <- function(formula, new_terms) {
  if (!length(new_terms)) return(formula)
  s <- paste(deparse(formula), collapse = " ")
  lhs <- sub("~.*$", "", s)
  rhs <- sub("^[^~]*~", "", s)
  parts <- strsplit(rhs, "|", fixed = TRUE)[[1L]]
  parts[1L] <- paste(parts[1L], "+", paste(new_terms, collapse = " + "))
  out <- stats::as.formula(
    paste0(lhs, "~", paste(parts, collapse = "|")),
    env = environment(formula)
  )
  out
}

## Group means of `vars` within `id`, appended to `data` under a prefix. With
## `X` (a design matrix, one row per row of `data`) the means are of its
## columns, so log(x1) or a factor's dummies are averaged as the frontier
## uses them, not the raw variables; `vars` is then colnames(X).
## `rows` (logical, one per row of `data`) restricts the means to the rows the
## fit will keep; the other rows get NA and are dropped with the rest of their
## row.
.mundlak_augment <- function(data, id, vars, prefix = "mbar_", X = NULL, rows = NULL) {
  keep <- character(0)
  dropped <- character(0)
  if (is.null(rows)) rows <- rep(TRUE, nrow(data))
  for (v in vars) {
    x <- if (is.null(X)) data[[v]] else X[, v]
    if (is.null(x) || !is.numeric(x)) {
      dropped <- c(dropped, v)
      next
    }
    x <- as.numeric(x)
    m <- rep(NA_real_, length(x))
    m[rows] <- stats::ave(x[rows], id[rows], FUN = function(z) mean(z, na.rm = TRUE))
    if (isTRUE(all.equal(m[rows], x[rows]))) {
      dropped <- c(dropped, v)
      next
    }
    nm <- paste0(prefix, make.names(v))
    data[[nm]] <- m
    keep <- c(keep, nm)
  }
  list(data = data, added = keep, dropped = dropped)
}

## The rows complete in every segment of `formula`, as data_proc() keeps them;
## NULL (all rows) if that cannot be worked out here.
.mundlak_sample <- function(formula, data) {
  tryCatch({
    pf <- .parse_pipe_formula(formula)
    fx <- .expand_dot(pf$formula_x, data)
    dd <- .add_response_column(fx, data, pf$y_var)
    segs <- c(list(fx), if (!is.null(pf$formula_z)) list(pf$formula_z),
      if (!is.null(pf$formula_zp)) list(pf$formula_zp))
    ok <- Reduce(`&`, lapply(segs, function(f) {
      stats::complete.cases(stats::model.frame(f, data = dd, na.action = stats::na.pass))
    }))
    if (length(ok) == nrow(data) && any(ok)) ok else NULL
  }, error = function(e) NULL)
}

## The whole transform: returns the widened formula and data, or the originals
## when `mundlak` is NULL.
.apply_mundlak <- function(formula, data, id, mundlak, verbose = FALSE) {
  if (is.null(mundlak)) {
    return(list(formula = formula, data = data, added = character(0)))
  }
  if (!inherits(mundlak, "formula")) {
    stop("`mundlak` must be a formula naming the variables whose within-firm ",
      "means enter the frontier, such as ~ x1 + x2, or ~ . for all of them.",
      call. = FALSE
    )
  }
  fv <- .frontier_vars(formula)
  rhs <- paste(deparse(mundlak[[length(mundlak)]]), collapse = " ")
  all_frontier <- identical(trimws(rhs), ".")
  vars <- if (all_frontier) fv else all.vars(mundlak)

  unknown <- setdiff(vars, names(data))
  if (length(unknown)) {
    stop("`mundlak` names variable(s) not in `data`: ",
      paste(unknown, collapse = ", "), ".",
      call. = FALSE
    )
  }
  not_frontier <- setdiff(vars, fv)
  if (length(not_frontier)) {
    warning("`mundlak` names variable(s) that are not frontier regressors: ",
      paste(not_frontier, collapse = ", "),
      ". Their within-firm means are still added, but Mundlak's device is ",
      "about the regressors the firm effect is correlated WITH.",
      call. = FALSE
    )
  }

  ## Average the columns of the design matrix the terms build (the frontier's
  ## own for ~ .), so a transformed or factor regressor gets the mean of what
  ## enters the frontier, as SSCRE does. The intercept carries no mean.
  if (all_frontier) {
    s <- paste(deparse(formula), collapse = " ")
    rhs <- strsplit(sub("^[^~]*~", "", s), "|", fixed = TRUE)[[1L]][1L]
  }
  tt <- stats::terms(stats::as.formula(paste("~", rhs), env = environment(formula)))
  attr(tt, "intercept") <- 1L
  mf <- stats::model.frame(tt, as.data.frame(data), na.action = stats::na.pass)
  X <- stats::model.matrix(tt, mf)
  X <- X[, colnames(X) != "(Intercept)", drop = FALSE]
  ## Averaged over the estimation sample: a row that the fit drops for a
  ## missing value elsewhere in the formula used to enter its firm's mean.
  aug <- .mundlak_augment(data, id, colnames(X), X = X,
    rows = .mundlak_sample(formula, data))
  if (!length(aug$added)) {
    stop("`mundlak`: none of the named variables vary within firm, so their ",
      "group means are the variables themselves and would be exactly ",
      "collinear with them. Time-invariant environmental factors belong in ",
      "the formula directly.",
      call. = FALSE
    )
  }
  if (length(aug$dropped) && isTRUE(verbose)) {
    message("mundlak: no mean added for ", paste(aug$dropped, collapse = ", "),
      " (constant within firm, or not numeric)."
    )
  }
  list(
    formula = .add_to_frontier(formula, aug$added),
    data = aug$data,
    added = aug$added,
    dropped = aug$dropped
  )
}
