## extract() for "sfareg", so texreg renders these fits straight into LaTeX or
## HTML regression tables. See notes/code_history/texreg_methods.md.
##
## This is the last step of nearly every applied workflow: without it a user
## assembling a paper table formats `$out` by hand, which is where transcription
## errors come from.
##
## Registered with methods::setMethod() in .onLoad(), NOT with NAMESPACE's
## S3method(): texreg::extract is an S4 generic and S3 registration is invisible
## to S4 dispatch. The header used to claim the NAMESPACE form was what made
## this work, and it registered nothing for a full release (gap A79) -- the same
## mistake the sandwich methods made, which the paragraph it replaced said was
## "not worth making twice". See notes/code_history/texreg_methods.md.

## Which rows of `out` are frontier coefficients rather than variance or shape
## parameters. A regression table wants the former in the body and the latter
## either omitted or clearly marked, not silently interleaved.
.sfa_scale_names <- c(
  "sigma_u", "sigma_v", "sigma", "lambda", "sigma_c", "gamma", "sigmaSq",
  "mu", "theta", "b", "nu", "alpha", "shape", "k", "p", "rho",
  "sigr", "sigh", "sigu", "sigv", "logit0", "gamma_uv", "gamma_hr",
  "sigmaSq_uv", "sigmaSq_hr"
)

## The prefixed names 1.3.0 introduced for variance and mixing determinants --
## het.R:213's Zv./Zu./Zmu./scale., sfm.R:345's shape., ttsfm()'s Zu./Zw. and
## the Zu./Zgamma. of gap A80 -- are NOT matched by the patterns above, because
## they start with the prefix and not with "sigma". So every one of them was
## classified as a FRONTIER coefficient: a texreg table of an `sfm(vhet = ~z)`
## fit put Zv.(Intercept) and Zv.z in the body beside x1 and x2, and
## include.scales = FALSE did not drop them, although it correctly drops
## `lambda` and `sigma` from a plain NHN fit (gap A84). The prefix test is
## anchored, so a user covariate genuinely called "scaled_input" is unaffected.
.sfa_var_prefixes <- c("Zv", "Zu", "Zw", "Zmu", "Zgamma", "scale", "shape")

.sfa_is_scale <- function(nm) {
  nm %in% .sfa_scale_names |
    grepl("^(sigma|sig|lambda|gamma|delta_|rho_|logit|theta|nu|shape)", nm) |
    grepl(paste0("^(", paste(.sfa_var_prefixes, collapse = "|"), ")\\."), nm)
}

extract.sfareg <- function(model,
                           include.scales = TRUE,
                           include.loglik = TRUE,
                           include.aic = TRUE,
                           include.bic = TRUE,
                           include.nobs = TRUE,
                           ...) {
  if (!requireNamespace("texreg", quietly = TRUE)) {
    stop("extract(): the texreg package is required.", call. = FALSE)
  }
  out <- model$out
  if (is.null(out) || !is.matrix(out)) {
    stop("extract(): this fit has no `out` matrix to render.", call. = FALSE)
  }

  nm <- rownames(out)
  keep <- if (isTRUE(include.scales)) {
    rep(TRUE, length(nm))
  } else {
    ## A frontier regressor may be called "k" or "mu"; keep it whatever its name.
    k <- !.sfa_is_scale(nm)
    fx <- tryCatch(
      {
        f1 <- stats::formula(Formula::Formula(model$formula), lhs = 1, rhs = 1)
        d0 <- .sfa_complete_rows(model, .sfa_data(model))
        .frontier_index(colnames(stats::model.matrix(f1, data = d0)), nm)
      },
      error = function(e) integer(0)
    )
    k[fx] <- TRUE
    k
  }

  co <- as.numeric(out[keep, "par"])
  se <- as.numeric(out[keep, "st_err"])
  nms <- nm[keep]

  ## Two-sided normal p-values. The t-value column is already par/st_err, but
  ## it is recomputed here so a fit that stored NA standard errors yields NA
  ## p-values rather than whatever happens to sit in that column.
  pv <- 2 * stats::pnorm(-abs(co / se))

  gof <- numeric(0)
  gof.names <- character(0)
  gof.decimal <- logical(0)

  ## logLik() warns and returns NA for the moment-based estimators (C2SLS, the
  ## GTRE_SEQ pair, the classical panel models), which is correct behaviour --
  ## they maximise nothing. Suppress the warning here and simply omit the row,
  ## rather than printing an NA that invites a comparison that cannot be made.
  ll <- suppressWarnings(tryCatch(as.numeric(stats::logLik(model)),
    error = function(e) NA_real_
  ))
  if (isTRUE(include.loglik) && is.finite(ll)) {
    gof <- c(gof, ll)
    gof.names <- c(gof.names, "Log Likelihood")
    gof.decimal <- c(gof.decimal, TRUE)
  }
  if (isTRUE(include.aic) && is.finite(ll)) {
    a <- suppressWarnings(tryCatch(stats::AIC(model), error = function(e) NA_real_))
    if (is.finite(a)) {
      gof <- c(gof, a)
      gof.names <- c(gof.names, "AIC")
      gof.decimal <- c(gof.decimal, TRUE)
    }
  }
  if (isTRUE(include.bic) && is.finite(ll)) {
    b <- suppressWarnings(tryCatch(stats::BIC(model), error = function(e) NA_real_))
    if (is.finite(b)) {
      gof <- c(gof, b)
      gof.names <- c(gof.names, "BIC")
      gof.decimal <- c(gof.decimal, TRUE)
    }
  }
  if (isTRUE(include.nobs)) {
    n <- suppressWarnings(tryCatch(stats::nobs(model), error = function(e) NA_integer_))
    if (!is.na(n)) {
      gof <- c(gof, n)
      gof.names <- c(gof.names, "Num. obs.")
      gof.decimal <- c(gof.decimal, FALSE)
    }
  }

  texreg::createTexreg(
    coef.names = nms,
    coef = co,
    se = se,
    pvalues = pv,
    gof.names = gof.names,
    gof = gof,
    gof.decimal = gof.decimal,
    model.name = if (!is.null(model$model_name)) as.character(model$model_name) else ""
  )
}
