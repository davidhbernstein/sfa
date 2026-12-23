## influence_sfa(): influence diagnostics (Stead, Wheat and Greene 2023).

influence_sfa <- function(object, scale = TRUE) {
  if (!inherits(object, "sfareg")) {
    stop("`object` must be an \"sfareg\" fit.", call. = FALSE)
  }
  G <- estfun.sfareg(object) # n x p per-observation scores
  ## G is on the ESTIMATION scale, so it has to be paired with a covariance on
  ## the SAME scale.
  jac <- object$par_scale
  idx <- object$par_index
  H <- if (!is.null(object$opt)) object$opt$hessian else NULL
  V <- if (is.null(H)) NULL else .sfa_free_inverse(object, H)
  if (is.null(V) || any(!is.finite(V))) {
    stop("influence_sfa(): this fit's Hessian could not be inverted on the ",
      "estimation scale, so the influence function cannot be formed. Refit ",
      "with optHessian = TRUE, or try vcov(type = \"bhhh\"), which needs no ",
      "Hessian.",
      call. = FALSE
    )
  }
  n <- nrow(G)

  ## The empirical influence function.
  IF <- G %*% V
  if (isTRUE(scale)) IF <- IF * n
  ## Map the influence onto the parameters the fit REPORTS -- the same delta
  ## method and marginalisation vcov() applies.
  if (is.matrix(jac)) {
    IF <- IF %*% t(jac)
  } else {
    if (!is.null(idx)) IF <- IF[, idx, drop = FALSE]
    if (!is.null(jac)) IF <- sweep(IF, 2L, jac, `*`)
  }
  colnames(IF) <- names(object$coefficients)

  ## A single number per observation. s_i' V s_i is the natural quadratic form
  ## here -- the same shape as Cook's distance, and metric-free, so it does not
  ## depend on how the parameters happen to be scaled.
  d <- rowSums((G %*% V) * G) * n

  ## Sensitivity.
  gamma_star <- max(sqrt(rowSums(IF^2)))
  gamma_std <- max(sqrt(d))
  per_par <- apply(abs(IF), 2, max)

  out <- list(
    influence = IF,
    d = d,
    sensitivity = gamma_star,
    sensitivity_std = gamma_std,
    max_abs_by_parameter = per_par,
    nobs = n,
    model_name = object$model_name,
    coefficients = object$coefficients,
    scaled = isTRUE(scale)
  )
  class(out) <- "sfa_influence"
  out
}

print.sfa_influence <- function(x, n_top = 5, ...) {
  cat("\nInfluence diagnostics for a stochastic frontier fit\n")
  cat("Stead, Wheat & Greene (2023), EJOR 309:188-201\n\n")
  cat("  model_name  : ", x$model_name, "\n", sep = "")
  cat("  observations: ", x$nobs, "\n", sep = "")
  cat(sprintf("  self-standardised sensitivity: %.4f\n", x$sensitivity_std))
  cat(sprintf("  raw sup |IF|                 : %.4f\n\n", x$sensitivity))

  ord <- order(-x$d)[seq_len(min(n_top, length(x$d)))]
  cat("Most influential observations:\n")
  d <- data.frame(obs = ord, d = round(x$d[ord], 4))
  print(d, row.names = FALSE)

  cat("\nLargest |influence| by parameter:\n")
  print(round(x$max_abs_by_parameter, 4))

  ## The interpretation that matters, and the one a user cannot get from the
  ## numbers alone.
  cat(paste0(
    "\n  Sensitivity is a property of the specification, not of ",
    "these data.\n"
  ))
  cat("  If it is large, deleting the top observations will not help: under\n")
  cat("  an unbounded influence function the next most extreme point takes\n")
  cat("  their place. Refit under a specification with bounded influence and\n")
  cat("  compare: Stead, Wheat and Greene's remedy is a Student's t noise\n")
  cat("  term, model_name = \"tHN\" here; sfm(robust = ) is the other route.\n")
  cat(paste0(
    "  Compare on the self-standardised number: the raw sup |IF| ",
    "depends on\n"
  ))
  cat("  the parameterisation and is not comparable across models.\n\n")
  invisible(x)
}
