## predict(type = "efficiency", newdata =): the fit's own efficiency predictor,
## evaluated at the fitted parameters on residuals built from `newdata`.
##
## Each branch below repeats the arithmetic sfm() uses for $exp_u_hat, calling
## the same helpers. test-predict-efficiency-newdata.R checks every branch
## against the stored scores with newdata = the estimation data, so the two
## cannot drift apart unnoticed. Anything this file does not cover is refused
## rather than approximated.

## The models whose predictor depends on the parameters and the residual only
## (NHN_Z and NE_Z also need their variance design, rebuilt from newdata).
.EFF_NEWDATA_MODELS <- c(
  "NHN", "NHN_Z", "NE", "NE_Z", "NTN", "NU", "NGE", "NGB2", "NLN", "NW",
  "NR", "tHN", "THT", "TSL", "NG", "NNAK"
)

.eff_newdata_refuse <- function(why) {
  stop("predict(type = \"efficiency\", newdata =) ", why, call. = FALSE)
}

## One right-hand-side part of the fit's formula as a design matrix on
## `newdata`, with factor levels and the constants behind poly(), scale() and
## the like taken from the estimation sample, as .sfa_xb() does for the frontier.
.eff_newdata_design <- function(object, newdata, rhs) {
  f <- stats::formula(Formula::Formula(object$formula), lhs = 0, rhs = rhs)
  miss <- setdiff(all.vars(f), names(newdata))
  if (length(miss)) {
    .eff_newdata_refuse(paste0(
      "needs this fit's variance determinants, and `newdata` has no column ",
      paste0("\"", miss, "\"", collapse = ", "), "."
    ))
  }
  tt <- stats::terms(f, data = newdata)
  ref <- tryCatch(
    {
      d0 <- .sfa_complete_rows(object, .sfa_data(object))
      stats::model.frame(tt, data = d0)
    },
    error = function(e) NULL
  )
  if (is.null(ref)) {
    .eff_newdata_refuse(paste0(
      "needs the estimation data to rebuild the variance design, and this ",
      "fit's data could not be found. Refit, or keep the data in the session."
    ))
  }
  tr <- stats::terms(ref)
  mf <- stats::model.frame(tr, data = newdata, xlev = stats::.getXlevels(tr, ref),
    na.action = stats::na.pass
  )
  stats::model.matrix(tr, mf)
}

## The response column of `newdata`, through the formula's own left-hand side,
## so log(y) ~ ... reads y and logs it.
.eff_newdata_response <- function(object, newdata) {
  f <- stats::formula(Formula::Formula(object$formula), lhs = 1, rhs = 0)
  need <- all.vars(f[[2L]])
  miss <- setdiff(need, names(newdata))
  if (length(miss)) {
    .eff_newdata_refuse(paste0(
      "needs the response to form the composed residual, and `newdata` has ",
      "no column ", paste0("\"", miss, "\"", collapse = ", "), ". Use ",
      "type = \"frontier\" to predict the frontier without it."
    ))
  }
  mf <- stats::model.frame(f, data = newdata, na.action = stats::na.pass)
  as.numeric(stats::model.response(mf))
}

## Why this fit has no newdata predictor, or NULL when it has one.
.eff_newdata_unsupported <- function(object) {
  fn <- tryCatch(as.character(object$call[[1L]]), error = function(e) "")
  fn <- fn[length(fn)]
  m <- object$model_name
  if (!identical(fn, "sfm")) {
    return(paste0(
      "is implemented for cross-section sfm() fits only, and this fit came ",
      "from ", if (nzchar(fn)) paste0(fn, "()") else "another function", ". ",
      "Its efficiency depends on more than one observation's residual or on ",
      "quantities that newdata does not carry."
    ))
  }
  if (!is.null(object$het)) {
    return(paste0(
      "is not implemented for sfm() fits with vhet, uhet, muhet or shapehet: ",
      "the variance designs would have to be rebuilt from newdata."
    ))
  }
  est <- object$estimator
  if (!is.null(est) && !identical(est, "mle")) {
    return(paste0(
      "is implemented for estimator = \"mle\" only, and this fit used ",
      "estimator = \"", est, "\"."
    ))
  }
  if (!(m %in% .EFF_NEWDATA_MODELS)) {
    return(paste0("is not implemented for model_name = \"", m, "\"."))
  }
  if (m %in% c("NLN", "NW") && !identical(object$integration, "quadrature")) {
    return(paste0(
      "is not available for model_name = \"", m, "\" fitted with ",
      "integration = \"simulate\": its predictor averages over draws tied to ",
      "the estimation sample's rows. Refit with integration = \"quadrature\"."
    ))
  }
  if (!is.null(object$shape_spec)) {
    return(paste0(
      "is not implemented for fits with shape determinants (shapehet): the ",
      "shape design would have to be rebuilt from newdata."
    ))
  }
  NULL
}

.predict_eff_newdata <- function(object, newdata) {
  why <- .eff_newdata_unsupported(object)
  if (!is.null(why)) .eff_newdata_refuse(why)
  newdata <- as.data.frame(newdata)

  cost <- .is_cost_fit(object)
  if (is.na(cost)) {
    stop(.cost_fit_unknown("predict(type = \"efficiency\", newdata =)"), call. = FALSE)
  }
  inefdec_n <- if (cost) -1 else 1

  y <- .eff_newdata_response(object, newdata)
  xb <- .sfa_xb(object, newdata)$xb
  if (length(y) != length(xb)) {
    .eff_newdata_refuse("could not align the response with the frontier rows of `newdata`.")
  }
  eps_all <- inefdec_n * (y - xb)

  m <- object$model_name
  par <- unname(object$coefficients)

  ## Per-observation sigma_u for the variance-determinant models.
  sig_u_z <- NULL
  if (m %in% c("NHN_Z", "NE_Z")) {
    zs <- object$z_spec
    if (is.null(zs) || is.null(zs$delta) || is.null(zs$link)) {
      .eff_newdata_refuse(paste0(
        "needs the fit's variance design ($z_spec), which this fit does not ",
        "store. Refit with the current version of sfa."
      ))
    }
    Z <- .eff_newdata_design(object, newdata, rhs = 2)
    if (!identical(colnames(Z), names(zs$delta))) {
      .eff_newdata_refuse(paste0(
        "rebuilt a variance design whose columns (", paste(colnames(Z), collapse = ", "),
        ") do not match the fit's (", paste(names(zs$delta), collapse = ", "), ")."
      ))
    }
    eta <- as.numeric(Z %*% zs$delta)
    sig_u_z <- if (identical(zs$link, "var")) sqrt(exp(eta)) else exp(eta)
  }

  ## Rows with a missing response, regressor or determinant predict NA.
  ok <- is.finite(eps_all) & (if (is.null(sig_u_z)) TRUE else is.finite(sig_u_z))
  out <- rep(NA_real_, length(eps_all))
  if (!any(ok)) return(out)
  eps_hat <- eps_all[ok]
  if (!is.null(sig_u_z)) sig_u_z <- sig_u_z[ok]

  te <- switch(m,
    NHN = {
      lamb <- par[1]
      sig <- par[2]
      sig_u <- (lamb * sig) / sqrt(1 + lamb^2)
      sig_v <- sig_u / lamb
      sig_star <- sig_u * sig_v / sig
      pmin(pmax(.te_battese_coelli(-eps_hat * sig_u^2 / sig^2, sig_star), 0), 1)
    },
    NHN_Z = {
      sig_v <- par[1]
      sig_u <- sig_u_z
      sig <- sqrt(sig_u^2 + sig_v^2)
      sig_star <- (sig_u * sig_v) / sig
      pmin(pmax(.te_battese_coelli(-eps_hat * sig_u^2 / sig^2, sig_star), 0), 1)
    },
    NE = {
      sig_v <- par[1]
      sig_u <- par[2]
      .te_battese_coelli(-eps_hat - (sig_v^2) / sig_u, sig_v)
    },
    NE_Z = {
      sig_v <- par[1]
      .te_battese_coelli(as.numeric(-eps_hat - sig_v^2 / sig_u_z), sig_v)
    },
    NTN = {
      lamb <- par[1]
      sig <- par[2]
      mu <- par[3]
      sig_u <- (lamb * sig) / sqrt(1 + lamb^2)
      sig_v <- sig_u / lamb
      .te_battese_coelli((sig_v^2 * mu - sig_u^2 * eps_hat) / sig^2, sig_u * sig_v / sig)
    },
    NU = {
      sig_v <- par[1]
      theta <- par[2]
      mu_star <- -eps_hat
      a_lo <- (0 - mu_star) / sig_v
      a_hi <- (theta - mu_star) / sig_v
      log_den <- .log_pnorm_diff(a_lo, a_hi)
      log_num <- .log_pnorm_diff(a_lo + sig_v, a_hi + sig_v)
      pmin(pmax(exp(-mu_star + 0.5 * sig_v^2 + log_num - log_den), 0), 1)
    },
    NGE = {
      sig_v <- par[1]
      lam <- 1 / par[2]
      d <- pmin(.log_exp_phi(eps_hat, sig_v, 2 * lam) - .log_exp_phi(eps_hat, sig_v, lam),
        -.Machine$double.eps)
      w1 <- -1 / expm1(d)
      w2 <- w1 - 1
      pmin(pmax(w1 * .te_battese_coelli(-eps_hat - lam * sig_v^2, sig_v) -
        w2 * .te_battese_coelli(-eps_hat - 2 * lam * sig_v^2, sig_v), 0), 1)
    },
    NGB2 = .gb2_eff(eps_hat, par[1], par[2], par[3], par[4], par[5])$exp_u_hat,
    NLN = ,
    NW = .nsml_eff(eps_hat, par[1], m, par[2], par[3])$exp_u_hat,
    NR = {
      sig_v <- par[1]
      sig_u <- par[2]
      sigma <- sqrt(2 * sig_v^2 + sig_u^2)
      z <- (eps_hat * sig_u / sig_v) / sigma
      s <- sig_v * sig_u / sigma
      pmax(exp(s * z + s^2 / 2 + .log_nr_g(z + s) - .log_nr_g(z)), 0)
    },
    tHN = .thn_eff(as.numeric(eps_hat), par[1], par[2], par[3])$exp_u_hat,
    THT = {
      sig_u <- par[1]
      sig_v <- par[2]
      a <- par[3]
      eps_hat <- as.numeric(eps_hat)
      om2 <- sig_v^2 + sig_u^2
      mu_star <- -eps_hat * sig_u^2 / om2
      s_star <- sqrt(pmax((a + eps_hat^2 / om2) * sig_v^2 * sig_u^2 / (om2 * (a + 1)),
        .Machine$double.xmin))
      nu_t <- a + 1
      gl <- .gauss_legendre_01(256L)
      F0 <- stats::pt(-mu_star / s_star, df = nu_t)
      P <- outer(F0, gl$nodes, function(f, p) f + p * (1 - f))
      Zq <- pmax(mu_star + s_star * stats::qt(P, df = nu_t), 0)
      W <- matrix(gl$weights, nrow = length(mu_star), ncol = length(gl$weights), byrow = TRUE)
      pmin(pmax(rowSums(W * exp(-Zq)), 0), 1)
    },
    TSL = {
      sig_v <- par[1]
      sig_u <- par[2]
      r1 <- 1 / sig_u
      r2 <- (1 + par[3]) / sig_u
      d <- pmin(.log_exp_phi(eps_hat, sig_v, r2) - (log(2) + .log_exp_phi(eps_hat, sig_v, r1)),
        -.Machine$double.eps)
      w1 <- -1 / expm1(d)
      w2 <- w1 - 1
      pmin(pmax(w1 * .te_battese_coelli(-eps_hat - r1 * sig_v^2, sig_v) -
        w2 * .te_battese_coelli(-eps_hat - r2 * sig_v^2, sig_v), 0), 1)
    },
    NG = {
      sig_v <- par[1]
      sig_u <- par[2]
      mu <- par[3]
      z <- eps_hat / sig_v + sig_v / sig_u
      pmin(pmax(exp(.log_pcf_scaled_ratio(-mu, z, sig_v)), 0), 1)
    },
    NNAK = {
      sig_v <- par[1]
      sig_u <- par[2]
      mu <- par[3]
      sigma <- sqrt(2 * mu * sig_v^2 + sig_u^2)
      z <- (eps_hat * sig_u / sig_v) / sigma
      pmin(pmax(exp(.log_pcf_scaled_ratio(-2 * mu, z, sig_v * sig_u / sigma)), 0), 1)
    }
  )
  out[ok] <- as.numeric(te)
  out
}
