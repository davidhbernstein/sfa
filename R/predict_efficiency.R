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
## the like taken from the estimation sample, as .sfa_xb() does for the
## frontier.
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
  mf <- stats::model.frame(tr,
    data = newdata, xlev = stats::.getXlevels(tr, ref),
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
    if (identical(fn, "psfm")) {
      return(paste0(
        "is implemented for psfm() fits with model_name = \"PL80\", \"BC92\", ",
        paste0(
          "\"K1990\" or \"K1990modified\" only, and this fit used ",
          "model_name = \""
        ),
        m, "\". Its efficiency depends on effects or quantities that newdata ",
        "does not carry."
      ))
    }
    return(paste0(
      "is implemented for cross-section sfm() fits and for psfm() fits with ",
      "model_name = \"PL80\", \"BC92\", \"K1990\" or \"K1990modified\" only, ",
      "and this fit came from ",
      if (nzchar(fn)) paste0(fn, "()") else "another function", ". ",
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
  if (.eff_newdata_is_panel(object)) {
    return(.predict_eff_newdata_panel(object, newdata))
  }
  why <- .eff_newdata_unsupported(object)
  if (!is.null(why)) .eff_newdata_refuse(why)
  newdata <- as.data.frame(newdata)

  cost <- .is_cost_fit(object)
  if (is.na(cost)) {
    stop(.cost_fit_unknown("predict(type = \"efficiency\", newdata =)"),
      call. = FALSE
    )
  }
  inefdec_n <- if (cost) -1 else 1

  y <- .eff_newdata_response(object, newdata)
  xb <- .sfa_xb(object, newdata)$xb
  if (length(y) != length(xb)) {
    .eff_newdata_refuse(paste0(
      "could not align the response with the ",
      "frontier rows of `newdata`."
    ))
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
        "rebuilt a variance design whose columns (", paste(colnames(Z),
          collapse = ", "
        ),
        ") do not match the fit's (", paste(names(zs$delta), collapse = ", "),
        ")."
      ))
    }
    eta <- as.numeric(Z %*% zs$delta)
    sig_u_z <- if (identical(zs$link, "var")) sqrt(exp(eta)) else exp(eta)
  }

  ## Rows with a missing response, regressor or determinant predict NA.
  ok <- is.finite(eps_all) &
    (if (is.null(sig_u_z)) TRUE else is.finite(sig_u_z))
  out <- rep(NA_real_, length(eps_all))
  if (!any(ok)) {
    return(out)
  }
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
      .te_battese_coelli(
        (sig_v^2 * mu - sig_u^2 * eps_hat) / sig^2,
        sig_u * sig_v / sig
      )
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
      d <- pmin(
        .log_exp_phi(eps_hat, sig_v, 2 * lam) - .log_exp_phi(
          eps_hat, sig_v,
          lam
        ),
        -.Machine$double.eps
      )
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
      s_star <- sqrt(pmax(
        (a + eps_hat^2 / om2) * sig_v^2 * sig_u^2 / (om2 * (a + 1)),
        .Machine$double.xmin
      ))
      nu_t <- a + 1
      gl <- .gauss_legendre_01(256L)
      F0 <- stats::pt(-mu_star / s_star, df = nu_t)
      P <- outer(F0, gl$nodes, function(f, p) f + p * (1 - f))
      Zq <- pmax(mu_star + s_star * stats::qt(P, df = nu_t), 0)
      W <- matrix(gl$weights,
        nrow = length(mu_star), ncol = length(gl$weights),
        byrow = TRUE
      )
      pmin(pmax(rowSums(W * exp(-Zq)), 0), 1)
    },
    TSL = {
      sig_v <- par[1]
      sig_u <- par[2]
      r1 <- 1 / sig_u
      r2 <- (1 + par[3]) / sig_u
      d <- pmin(
        .log_exp_phi(eps_hat, sig_v, r2) - (log(2) + .log_exp_phi(
          eps_hat,
          sig_v, r1
        )),
        -.Machine$double.eps
      )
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
      pmin(pmax(
        exp(.log_pcf_scaled_ratio(-2 * mu, z, sig_v * sig_u / sigma)),
        0
      ), 1)
    }
  )
  out[ok] <- as.numeric(te)
  out
}


## ---------------------------------------------------------------------------
## Panels: psfm() with model_name PL80, BC92, K1990 or K1990modified.
##
## The predictor is psfm()'s own: for firm i, the rows of `newdata` that belong
## to it give S1 = sum(B_it * e_it) and S2 = sum(B_it^2), and
## E[exp(-B_it u_i) | e_i] follows at the fitted parameters. The firm's rows in
## `newdata` stand in for its rows in the estimation data, so newdata = the
## estimation data returns $exp_u_hat. Only firms in the estimation sample are
## scored, and each period is placed on the time index the likelihood used.

.EFF_NEWDATA_PANEL_MODELS <- c("PL80", "BC92", "K1990", "K1990modified")

.eff_newdata_is_panel <- function(object) {
  fn <- tryCatch(as.character(object$call[[1L]]), error = function(e) "")
  identical(fn[length(fn)], "psfm") &&
    isTRUE(object$model_name %in% .EFF_NEWDATA_PANEL_MODELS)
}

## "date", "posix" or "number" when a period column is read by value, NA when
## psfm() ordered its labels instead (.panel_time_numeric()).
.eff_newdata_time_kind <- function(z) {
  if (inherits(z, "Date")) {
    return("date")
  }
  if (inherits(z, "POSIXt")) {
    return("posix")
  }
  if (is.numeric(z) && !is.factor(z)) {
    return("number")
  }
  num <- suppressWarnings(as.numeric(as.character(z)))
  if (!anyNA(num[!is.na(z)])) {
    return("number")
  }
  NA_character_
}

## Each row's period on the fit's time index: labels seen in estimation map
## to the index the likelihood used; other periods are placed by value when
## the fit read its periods by value, and refused otherwise.
.eff_newdata_panel_time <- function(object, pi, new_time) {
  lab <- as.character(new_time)
  t_new <- unname(pi$time_map[lab])
  unseen <- !is.na(lab) & is.na(t_new)
  if (!any(unseen)) {
    return(t_new)
  }
  est_time <- object$data[[pi$time]]
  kind_est <- .eff_newdata_time_kind(est_time)
  kind_new <- .eff_newdata_time_kind(new_time)
  u <- unique(lab[unseen])
  if (is.na(kind_est)) {
    .eff_newdata_refuse(paste0(
      paste0(
        "can only place periods seen in estimation, because this fit ",
        "ordered its "
      ),
      "period labels rather than reading them as numbers or dates. `newdata` ",
      "has period", if (length(u) > 1L) "s " else " ",
      paste0("\"", utils::head(u, 5), "\"", collapse = ", "),
      if (length(u) > 5L) ", ..." else "", " that the estimation data does not."
    ))
  }
  if (!identical(kind_est, kind_new)) {
    .eff_newdata_refuse(paste0(
      "needs `newdata`'s \"", pi$time, "\" column to hold the same kind of ",
      "period as the estimation data (", kind_est, "), and it holds ",
      if (is.na(kind_new)) "labels that are not numbers" else kind_new, "."
    ))
  }
  v <- if (kind_new == "number" && !is.numeric(new_time)) {
    suppressWarnings(as.numeric(as.character(new_time)))
  } else {
    as.numeric(new_time)
  }
  t_new[unseen] <- v[unseen] - pi$time_min + 1
  t_new
}

.predict_eff_newdata_panel <- function(object, newdata) {
  m <- object$model_name
  pi <- object$panel_index
  if (is.null(pi) || is.null(pi$Ti_own)) {
    .eff_newdata_refuse(paste0(
      "needs the panel index that psfm() stores with model_name = \"", m,
      paste0(
        "\", and this fit does not have it. Refit with the current ",
        "version of sfa."
      )
    ))
  }
  if (is.null(object$opt$par)) {
    .eff_newdata_refuse(paste0(
      "needs the fitted parameters ($opt$par), ",
      "which this fit does not store."
    ))
  }
  newdata <- as.data.frame(newdata)
  if (!(pi$individual %in% names(newdata))) {
    .eff_newdata_refuse(paste0(
      paste0(
        "needs the firm identifier to group a panel's rows, and ",
        "`newdata` has no "
      ),
      "column \"", pi$individual, "\"."
    ))
  }
  decay <- m != "PL80"
  if (decay && is.null(pi$time)) {
    .eff_newdata_refuse(paste0(
      "needs the period of each row for model_name = \"", m, "\", and this ",
      "fit ",
      "took its periods from row order (time = NULL), which `newdata` cannot ",
      "be matched to. Refit with `time` set to a column of periods."
    ))
  }
  if (decay && !(pi$time %in% names(newdata))) {
    .eff_newdata_refuse(paste0(
      "needs the period of each row for model_name = \"", m, "\", and ",
      "`newdata` has no column \"", pi$time, "\"."
    ))
  }

  id <- as.character(newdata[[pi$individual]])
  firms <- names(pi$Ti_own)
  new_firms <- unique(id[!is.na(id) & !(id %in% firms)])
  if (length(new_firms)) {
    .eff_newdata_refuse(paste0(
      "scores only firms in the estimation sample, because a panel firm's ",
      "efficiency rests on its own rows. Not in the sample: ",
      paste0("\"", utils::head(new_firms, 5), "\"", collapse = ", "),
      if (length(new_firms) > 5L) {
        paste0(
          " and ", length(new_firms) - 5L,
          " more"
        )
      } else {
        ""
      },
      "."
    ))
  }

  cost <- .is_cost_fit(object)
  if (is.na(cost)) {
    stop(.cost_fit_unknown("predict(type = \"efficiency\", newdata =)"),
      call. = FALSE
    )
  }
  inefdec_n <- if (cost) -1 else 1

  y <- .eff_newdata_response(object, newdata)
  xb <- .sfa_xb(object, newdata)$xb
  if (length(y) != length(xb) || length(y) != nrow(newdata)) {
    .eff_newdata_refuse(paste0(
      "could not align the response with the ",
      "frontier rows of `newdata`."
    ))
  }
  eps_all <- inefdec_n * (y - xb)
  t_all <- if (decay) {
    .eff_newdata_panel_time(object, pi, newdata[[pi$time]])
  } else {
    rep(1, nrow(newdata))
  }

  par <- unname(object$opt$par)
  n_decay <- c(PL80 = 0L, BC92 = 1L, K1990 = 2L, K1990modified = 2L)[[m]]
  sig_v <- par[1]
  sig_u <- par[2]
  decay_par <- if (n_decay) {
    par[(length(par) - n_decay +
      1L):length(par)]
  } else {
    numeric(0)
  }

  ## Rows with a missing response, regressor, firm or period predict NA and
  ## take no part in their firm's score.
  ok <- is.finite(eps_all) & !is.na(id) & is.finite(t_all)
  out <- rep(NA_real_, nrow(newdata))
  for (rows in split(which(ok), id[ok], drop = TRUE)) {
    t_i <- t_all[rows]
    e_i <- eps_all[rows]
    B_it <- if (m == "K1990modified") {
      Ti_own <- pi$Ti_own[[id[rows[1L]]]]
      1 + decay_par[1] * (t_i - Ti_own) + decay_par[2] * (t_i - Ti_own)^2
    } else {
      .build_Bit(m, t_i, pi$Tref, decay_par)
    }
    S1 <- sum(B_it * e_i)
    S2 <- sum(B_it * B_it)
    denom <- pmax(S2 * sig_u^2 + sig_v^2, .SFA_CONSTANTS$MIN_POSITIVE)
    sigma_star2 <- (sig_v^2 * sig_u^2) / denom
    mu_star <- -sigma_star2 * S1 / sig_v^2
    out[rows] <- .te_battese_coelli(B_it * mu_star, B_it * sqrt(sigma_star2))
  }
  out
}
