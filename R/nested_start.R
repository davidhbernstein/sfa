## TRE-family fits nest a cross-section model (persistent scales at 0); its
## ML estimates give a second start when the panel fit ends below it (#284).
.cs_nested_coef <- function(formula, data, model_name, inefdec) {
  cs <- if (model_name %in% c("TRE_Z", "GTRE_Z")) "NHN_Z" else "NHN"
  if (model_name == "GTRE_Z" && is.call(formula[[3L]]) &&
    identical(formula[[3L]][[1L]], as.name("|"))) {
    formula[[3L]] <- formula[[3L]][[2L]]
  }
  fit <- tryCatch(
    suppressWarnings(suppressMessages(sfm(formula,
      data = as.data.frame(data), model_name = cs, inefdec = inefdec,
      optHessian = FALSE, z_link = "var"
    ))),
    error = function(e) NULL
  )
  if (is.null(fit)) {
    return(NULL)
  }
  cf <- unname(coef(fit))
  if (length(cf) && all(is.finite(cf))) cf
}

## Rerun from each of `starts` when `probe` (the nested fit, persistent scales
## at the floor) beats the fit; keep the best rerun only if it is better.
.cs_nested_restart <- function(opt, fn, run, probe, starts) {
  if (is.null(probe) || length(probe) != length(opt$par)) {
    return(NULL)
  }
  f0 <- fn(opt$par)
  if (!is.finite(f0)) f0 <- Inf
  fp <- tryCatch(fn(probe), error = function(e) Inf)
  if (!is.finite(fp) || fp >= f0 - 1e-6) {
    return(NULL)
  }
  best <- NULL
  for (s in starts) {
    r <- tryCatch(run(s), error = function(e) NULL)
    f <- if (is.null(r)) Inf else fn(r$opt$par)
    if (is.finite(f) && f < f0 - 1e-6) {
      best <- r
      f0 <- f
    }
  }
  best
}
