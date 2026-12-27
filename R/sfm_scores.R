## Standard errors and the robust covariance.
.sfm_std_errors <- function(
  model_name, optHessian, robust, c_mlqe, eta, alpha, inefdec_n, n_x_vars,
  lower_bob, out, Y, data_i_vars, like_fn, opt, st_err
) {
  ## A Hessian that cannot be inverted. A coordinate within optim()'s
  ## differencing step of its bound was differenced across the domain
  ## penalty: no SE for it, the rest conditional on it (A56).
  .se_bound <- rep(FALSE, length(opt$par))
  if (optHessian == TRUE) {
    st_err <- if (isTRUE(as.numeric(sum(colMeans(opt$hessian))) == 0)) {
      rep(NA, length(opt$par))
    } else {
      .se_bound <- .hessian_stencil_at_bound(opt$par, lower_bob,
        units = .units(like_fn, length(opt$par))
      )
      ## NGB2's nu and psi at their limits: no SE, the rest conditional on
      ## them, or the flat direction can cost every parameter its SE.
      if (model_name == "NGB2") {
        .se_bound[3:4] <- opt$par[3:4] > c(1e4, 0.99 * .GB2_PSI_MAX)
      }
      .free <- which(!.se_bound)
      se <- rep(NA_real_, length(opt$par))
      vc <- tryCatch(
        suppressWarnings(.solve_hessian(
          opt$hessian[.free, .free, drop = FALSE],
          .units(like_fn, length(opt$par))[.free]
        )),
        error = function(e) NULL
      )
      if (!is.null(vc)) {
        se[.free] <-
          suppressWarnings(.sfa_se_from_var(diag(vc)))
      }
      se
    }
  }

  ## Robust divergence estimation (MLqE/Psi/MDPD): the naive Hessian-inverse
  ## SE above assumes the information-matrix equality. The sandwich
  ## covariance is kept so vcov() agrees with the reported SEs.
  vcov_robust <- NULL
  if (model_name == "NHN" && robust != "mle") {
    c_x <- switch(robust,
      mlqe = c_mlqe,
      psi = eta,
      mdpd = alpha
    )
    x_x_idx <- 3:as.numeric(n_x_vars + 2)
    per_obs_fn <- function(par) {
      lambda_p <- par[1]
      sigma_p <- par[2]
      beta_p <- par[x_x_idx]
      sigma_u_p <- (lambda_p * sigma_p) / sqrt(1 + lambda_p^2)
      sigma_v_p <- sigma_u_p / lambda_p
      eps_p <- as.vector(inefdec_n * (Y - as.matrix(data_i_vars) %*% beta_p))
      loglik_p <- .dens_nhn(eps_p, sigma_v_p, sigma_u_p, log = TRUE)
      .robust_objective_vec(
        method = robust, loglik = loglik_p, c = c_x,
        power_integral_fn = function(p) {
          .nhn_power_integral(
            sigma_v_p,
            sigma_u_p, p
          )
        }
      )
    }
    if (optHessian == TRUE && !is.null(opt$hessian)) {
      vcov_robust <- .sandwich_se_nhn(opt$par, opt$hessian, per_obs_fn)
    }
    st_err <- if (!is.null(vcov_robust)) {
      .sfa_se_from_var(diag(vcov_robust))
    } else {
      rep(NA, length(opt$par))
    }
  }

  ## `T`/`F` are ordinary variables and can be reassigned by user code, so
  ## the literals TRUE/FALSE are used throughout.
  t_val <- tryCatch(opt$par / st_err, error = function(e) {
    rep(
      NA_real_,
      ncol(out)
    )
  })
  list(
    .se_bound = .se_bound, st_err = st_err, vcov_robust = vcov_robust,
    t_val = t_val
  )
}

## The estimates table and the inefficiency predictors of each model.
.sfm_scores <- function(
  model_name, data, integration, .z_sigma, inefdec_n, n_x_vars, n_z_vars,
  z_vars, out, Zsh, i_sh, Y, data_i_vars, FiMat, .Zz, opt, st_err, t_val
) {
  ## Each is set only by the models that have it.
  med_u_hat <- u_hat <- ntn_exp_limit <- NULL
  ntn_sigma_v_at_bound <- thn_nu_unidentified <- thn_sigma_u_at_bound <- NULL
  sd_exp_u_hat <- exp_u_hat <- NULL
  out[1, ] <- opt$par
  out[2, ] <- tryCatch(st_err, error = function(e) rep(NA_real_, ncol(out)))
  out[3, ] <- tryCatch(t_val, error = function(e) rep(NA_real_, ncol(out)))

  ## The posterior of u given the composed residual, for the models where it
  ## is a truncated normal.
  u_post <- NULL

  ## JLMS TE Measurements
  if (model_name %in% c("NHN")) {
    beta <- opt$par[-c(1:2)]
    lamb <- opt$par[1]
    sig <- opt$par[2]
    sig_u <- (lamb * sig) / sqrt(1 + lamb^2)
    sig_v <- sig_u / lamb
    eps_hat <- inefdec_n * (Y - rowSums(t(t(data_i_vars) * beta)))
    sig_star <- sig_u * sig_v / sig
    ## In logs: the 1 - pnorm() ratio underflowed to 0 for firms far above
    ## the frontier (gap A28).
    exp_u_hat <- .te_battese_coelli(-eps_hat * sig_u^2 / sig^2, sig_star)
    exp_u_hat <- pmax(exp_u_hat, 0)
    exp_u_hat <- pmin(exp_u_hat, 1)
    ## Median TE
    mu <- 0
    sigu2 <- sig_u^2
    sigv2 <- sig_v^2
    sig2 <- sigv2 + sigu2
    mu_st <- (sigv2 * mu - sigu2 * (eps_hat)) / sig2
    sig_st <- sig_u * sig_v / sqrt(sig2)

    med_u_hat <- exp(-mu_st + sig_st * qnorm(0.5 * pnorm(mu_st /
      sig_st)))
    med_u_hat <- pmax(med_u_hat, 0)
    med_u_hat <- pmin(med_u_hat, 1)
    u_post <- list(mu_star = mu_st, sigma_star = rep_len(
      sig_st,
      length(mu_st)
    ))
  }

  if (model_name == "NE") {
    ## Normal-exponential.
    beta <- opt$par[-c(1:2)]
    sig_v <- opt$par[1]
    sig_u <- opt$par[2]
    eps_hat <- inefdec_n * (Y - rowSums(t(t(data_i_vars) * beta)))
    mu_star <- -eps_hat - (sig_v^2) / sig_u
    exp_u_hat <- .te_battese_coelli(mu_star, sig_v)
    u_hat <- .jlms_u(mu_star, sig_v)
    u_post <- list(mu_star = mu_star, sigma_star = rep_len(
      sig_v,
      length(mu_star)
    ))
  }

  if (model_name == "NTN") {
    ## Normal-truncated normal, u ~ N+(mu, sigma_u^2).
    lamb <- opt$par[1]
    sig <- opt$par[2]
    mu <- opt$par[3]
    beta <- opt$par[-c(1:3)]
    sig_u <- (lamb * sig) / sqrt(1 + lamb^2)
    sig_v <- sig_u / lamb
    eps_hat <- inefdec_n * (Y - rowSums(t(t(data_i_vars) * beta)))
    mu_star <- (sig_v^2 * mu - sig_u^2 * eps_hat) / sig^2
    sig_star <- sig_u * sig_v / sig
    exp_u_hat <- .te_battese_coelli(mu_star, sig_star)
    u_hat <- .jlms_u(mu_star, sig_star)
    u_post <- list(mu_star = mu_star, sigma_star = rep_len(
      sig_star,
      length(mu_star)
    ))

    ## sigma_v on its boundary: lambda -> Inf is the supremum, so the fit is
    ## right but flat and has no standard errors. notes/code_history/sfm.md.
    ntn_sigma_v_at_bound <- isTRUE(sig_v / sqrt(sig_u^2 + sig_v^2) < 1e-3)
    ## lambda also runs away when mu -> -Inf with sigma_v interior (relative
    ## to the exponential mean): the NE limit, not a collapse (#293).
    ntn_exp_limit <- ntn_sigma_v_at_bound && isTRUE(mu / sig_u < -10) &&
      isTRUE(sig_v / (sig_u^2 / abs(mu)) > 1e-3)
    if (ntn_exp_limit) {
      out[2:3, ] <- NA_real_
      warning("sfm(model_name = \"NTN\"): the fit has reached the ",
        "exponential limit of the truncated normal (mu = ", signif(mu, 3),
        ", ", signif(mu / sig_u, 3), " times sigma_u), so u is in effect ",
        "exponential with mean ", signif(sig_u^2 / abs(mu), 3),
        " and sigma_v = ", signif(sig_v, 3), " is identified. This is the ",
        "NE model: fitting NE gives about the same log-likelihood with ",
        "finite standard errors. ",
        "lambda, sigma and mu run off together along a flat ridge, so the ",
        "standard errors are NA. Inspect $ntn_exponential_limit. See ?sfm.",
        call. = FALSE
      )
    } else if (ntn_sigma_v_at_bound) {
      ## A polished Hessian can invert numerically here; no SE exists (A62).
      out[2:3, ] <- NA_real_
      warning("sfm(model_name = \"NTN\"): sigma_v has collapsed to the ",
        "boundary (lambda = ", signif(lamb, 4), ", sigma_v = ",
        signif(sig_v, 3), "), so the fit attributes essentially all ",
        "variation to inefficiency and none to noise. On such a sample the ",
        "likelihood has no interior maximum in lambda (it rises toward a ",
        "finite limit as lambda grows without bound), so the boundary is ",
        "the maximum likelihood estimate and this is not a numerical ",
        "failure. The likelihood is flat in lambda there, so the Hessian is ",
        "singular and the standard errors are NA for every coefficient; no ",
        "finite standard error for lambda exists at that point. Read it as ",
        "\"no noise component identified in these data\" rather than as an ",
        "estimate of lambda, compare against a model that constrains the ",
        "noise, and inspect $ntn_sigma_v_at_bound. See ?sfm.",
        call. = FALSE
      )
    }
  }

  if (model_name == "NU") {
    ## u | e is normal with mean -e and sd sigma_v, DOUBLY truncated to [0,
    ## theta] (the uniform prior contributes only the support restriction).
    beta <- opt$par[-c(1:2)]
    sig_v <- opt$par[1]
    theta <- opt$par[2]
    eps_hat <- inefdec_n * (Y - rowSums(t(t(data_i_vars) * beta)))
    mu_star <- -eps_hat
    a_lo <- (0 - mu_star) / sig_v
    a_hi <- (theta - mu_star) / sig_v
    ## Both CDF differences are taken in log space: for a very efficient
    ## unit a_lo and a_hi are both far into the same tail.
    log_den <- .log_pnorm_diff(a_lo, a_hi)
    log_num <- .log_pnorm_diff(a_lo + sig_v, a_hi + sig_v)
    exp_u_hat <- pmin(pmax(
      exp(-mu_star + 0.5 * sig_v^2 + log_num - log_den),
      0
    ), 1)
    u_hat <- pmax(mu_star + sig_v * (dnorm(a_lo) - dnorm(a_hi)) /
      exp(log_den), 0)
  }

  if (model_name == "NGE") {
    ## The GE(2, lambda) density is a difference of two exponential terms.
    beta <- opt$par[-c(1:2)]
    sig_v <- opt$par[1]
    sig_u <- opt$par[2]
    lam <- 1 / sig_u
    eps_hat <- inefdec_n * (Y - rowSums(t(t(data_i_vars) * beta)))
    lt1 <- .log_exp_phi(eps_hat, sig_v, lam)
    lt2 <- .log_exp_phi(eps_hat, sig_v, 2 * lam)
    ## SIGNED mixture, not a convex one: the GE density is a DIFFERENCE of
    ## two exponential pieces.
    d <- pmin(lt2 - lt1, -.Machine$double.eps)
    w1 <- -1 / expm1(d) ## = 1/(1 - exp(d)),  d < 0 so w1 > 0
    w2 <- w1 - 1
    mu1 <- -eps_hat - lam * sig_v^2
    mu2 <- -eps_hat - 2 * lam * sig_v^2
    exp_u_hat <- pmin(pmax(w1 * .te_battese_coelli(mu1, sig_v) -
      w2 * .te_battese_coelli(mu2, sig_v), 0), 1)
    u_hat <- pmax(w1 * .jlms_u(mu1, sig_v) - w2 * .jlms_u(mu2, sig_v), 0)
  }

  if (identical(model_name, "NGB2")) {
    ## nu is the tail-thickness parameter, and its generalized-gamma limit is
    ## at infinity.
    .nu_hat <- opt$par[3]
    if (is.finite(.nu_hat) && .nu_hat > 200) {
      warning("sfm(model_name = \"NGB2\"): nu converged to ", signif(
        .nu_hat,
        4
      ),
      ", where the GB2 is numerically indistinguishable from its ",
      "generalized-gamma limit. The likelihood is flat in nu there, so ",
      paste0(
        "report this as \"generalized gamma; no heavy tail ",
        "detected\" rather "
      ),
      "than as an estimate of nu, and read its standard error as ",
      "meaningless. psi and tau, which is where the generalized gamma ",
      "still has shape, are unaffected. See ?sfm.",
      call. = FALSE
      )
    }
  }

  if (identical(model_name, "NGB2") && is.finite(opt$par[4]) &&
    opt$par[4] > 0.99 * .GB2_PSI_MAX) {
    warning("sfm(model_name = \"NGB2\"): psi reached ", signif(opt$par[4], 4),
      ", the largest value searched. The likelihood is nearly flat there, on ",
      "its way to a limit in which inefficiency has a hard upper bound near ",
      "sigma_u, so psi is not an estimate and it is given no ",
      "standard error. See ?sfm.",
      call. = FALSE
    )
  }

  if (model_name == "NGB2") {
    ## Bayes rule over the same quadrature nodes the likelihood used.
    beta <- opt$par[-c(1:5)]
    eps_hat <- inefdec_n * (Y - rowSums(t(t(data_i_vars) * beta)))
    .eff <- .gb2_eff(
      eps_hat, opt$par[1], opt$par[2], opt$par[3],
      opt$par[4], opt$par[5]
    )
    exp_u_hat <- .eff$exp_u_hat
    u_hat <- .eff$u_hat
  }

  if (model_name %in% c("NLN", "NW")) {
    ## Bayes rule over the same nodes or draws the likelihood used, so
    ## predictor and density agree.
    beta <- opt$par[-c(1:3)]
    sig_v <- opt$par[1]
    sig_u <- opt$par[2]
    shp <- opt$par[3]
    eps_hat <- inefdec_n * (Y - rowSums(t(t(data_i_vars) * beta)))
    if (integration == "quadrature") {
      .eff <- .nsml_eff(eps_hat, sig_v, model_name, sig_u, shp)
      exp_u_hat <- .eff$exp_u_hat
      u_hat <- .eff$u_hat
    } else {
      mis <- .sml_mis(eps_hat, sig_v, FiMat,
        ldens = .nsml_ldens(model_name, sig_u, shp),
        qdens = .nsml_qdens(model_name, sig_u, shp)
      )
      exp_u_hat <- pmin(pmax(.sml_mis_mean(mis, exp(-mis$u)), 0), 1)
      u_hat <- pmax(.sml_mis_mean(mis, mis$u), 0)
    }
  }

  if (model_name == "NR") {
    beta <- opt$par[-c(1:2)]
    sig_v <- opt$par[1]
    sig_u <- opt$par[2]
    eps_hat <- inefdec_n * (Y - rowSums(t(t(data_i_vars) * beta)))
    sigma <- sqrt(2 * sig_v^2 + sig_u^2)
    z <- (eps_hat * sig_u / sig_v) / sigma
    s <- sig_v * sig_u / sigma
    w <- z + s
    ## (w^2 - z^2)/2 = s z + s^2/2, without the cancellation (gap A34).
    exp_u_hat <- exp(s * z + s^2 / 2 + .log_nr_g(w) - .log_nr_g(z))
    exp_u_hat <- pmax(exp_u_hat, 0)
    ## E[u | e] for NR, stored for sfma() and efficiency(type = "jlms").
    u_hat <- pmax(s * (-z + exp(stats::pnorm(-z,
      log.p = TRUE
    ) - .log_nr_g(z))), 0)
  }

  if (model_name == "tHN") {
    ## Bayes rule over the same quadrature nodes the likelihood uses, so
    ## numerator and denominator share the node set.
    beta <- opt$par[-c(1:3)]
    sig_v <- opt$par[1]
    sig_u <- opt$par[2]
    nu <- opt$par[3]
    eps_hat <- as.numeric(inefdec_n * (Y - rowSums(t(t(data_i_vars) * beta))))
    .eff <- .thn_eff(eps_hat, sig_v, sig_u, nu)
    exp_u_hat <- .eff$exp_u_hat
    u_hat <- .eff$u_hat

    ## sigma_u collapsing onto zero is a REAL property of this model on real
    ## data, not an optimizer failure.
    thn_nu_unidentified <- isTRUE(nu > 50)
    if (thn_nu_unidentified) {
      warning("sfm(model_name = \"tHN\"): nu converged to ", signif(nu, 4),
        ", where the Student-t noise is numerically indistinguishable from ",
        "normal. The likelihood is flat in nu here, so the value is not an ",
        "estimate. Report it as \"nu large / tails not detectably heavy\", ",
        "and compare against model_name = \"NHN\", which is its limit. The ",
        "other parameters are unaffected. See ?sfm.",
        call. = FALSE
      )
    }

    thn_sigma_u_at_bound <- isTRUE(sig_u / sqrt(sig_u^2 + sig_v^2) < 1e-3)
    if (thn_sigma_u_at_bound) {
      warning("sfm(model_name = \"tHN\"): sigma_u collapsed to the ",
        "boundary (",
        signif(sig_u, 3), "), so the fit reports essentially no ",
        "inefficiency ",
        "(mean predicted efficiency ", signif(
          mean(exp_u_hat, na.rm = TRUE),
          4
        ),
        paste0(
          "). This is a known property of the Student-t--half-normal ",
          "model, not "
        ),
        "necessarily a numerical failure: heavy-tailed noise can absorb the ",
        paste0(
          "entire one-sided component. Inspect $thn_sigma_u_at_bound ",
          "and treat "
        ),
        "the efficiency scores as uninformative. See ?sfm.",
        call. = FALSE
      )
    }
  }

  if (model_name == "THT") {
    ## Tancredi (2002) section 2.2.
    beta <- opt$par[-c(1:3)]
    sig_u <- opt$par[1]
    sig_v <- opt$par[2]
    a <- opt$par[3]
    eps_hat <- as.numeric(inefdec_n * (Y - rowSums(t(t(data_i_vars) * beta))))
    om2 <- sig_v^2 + sig_u^2
    mu_star <- -eps_hat * sig_u^2 / om2
    s_star <- sqrt(pmax((a + eps_hat^2 / om2) * sig_v^2 * sig_u^2 / (om2 *
      (a + 1)), .Machine$double.xmin))
    ## E[u|e] has an exact closed form -- it is the mean of a t_(a+1)
    ## truncated to [c, Inf) with c = -mu*/s*, i.e.
    nu_t <- a + 1
    c_trunc <- -mu_star / s_star
    u_hat <- pmax(
      mu_star + s_star * ((nu_t + c_trunc^2) / (nu_t - 1)) *
        dt(c_trunc, df = nu_t) /
        pmax(
          pt(c_trunc, df = nu_t, lower.tail = FALSE),
          .Machine$double.xmin
        ),
      0
    )

    ## The exp(-u) moments have no closed form, so integrate them on the
    ## probability scale over shared quadrature nodes.
    gl <- .gauss_legendre_01(256L)
    F0 <- pt(c_trunc, df = nu_t)
    P <- outer(F0, gl$nodes, function(f, p) f + p * (1 - f))
    Zq <- pmax(mu_star + s_star * qt(P, df = nu_t), 0)
    W <- matrix(gl$weights,
      nrow = length(mu_star), ncol = length(gl$weights),
      byrow = TRUE
    )
    exp_u_hat <- pmin(pmax(rowSums(W * exp(-Zq)), 0), 1)
    sd_exp_u_hat <- sqrt(pmax(rowSums(W * exp(-2 * Zq)) - exp_u_hat^2, 0))
  }

  if (model_name == "NHN_Z") {
    NX <- n_x_vars + 1
    NZ1 <- n_x_vars + 2
    NZ2 <- n_x_vars + n_z_vars + 1
    beta <- opt$par[c(2:NX)]
    delta <- opt$par[c(NZ1:NZ2)]
    sig_v <- opt$par[1]
    ## Same link the likelihood used, or the predictor describes a different
    ## model from the one that was fitted.
    sig_u <- .z_sigma((as.matrix(as.matrix(data.frame(subset(data,
      select = z_vars
    ))))) %*% delta)
    lamb <- sig_u / sig_v
    sig <- sqrt(sig_u^2 + sig_v^2)
    eps_hat <- inefdec_n * (Y - rowSums(t(t(data_i_vars) * beta)))
    sig_star <- (sig_u * sig_v) / sig
    exp_u_hat <- .te_battese_coelli(-eps_hat * sig_u^2 / sig^2, sig_star)
    exp_u_hat <- pmax(exp_u_hat, 0)
    exp_u_hat <- pmin(exp_u_hat, 1)
    u_post <- list(
      mu_star = as.numeric(-eps_hat * sig_u^2 / sig^2),
      sigma_star = as.numeric(sig_star)
    )
  }

  if (model_name == "NE_Z") {
    ## NE with sigma_u = exp(z'delta) per observation, on the likelihood's
    ## own link: the posterior is N+(-e - sig_v^2 / sig_u_i, sig_v^2).
    beta <- opt$par[2:(n_x_vars + 1)]
    delta <- opt$par[(n_x_vars + 2):(n_x_vars + n_z_vars + 1)]
    sig_v <- opt$par[1]
    sig_u <- as.numeric(.z_sigma(.Zz %*% delta))
    eps_hat <- inefdec_n * (Y - rowSums(t(t(data_i_vars) * beta)))
    mu_star <- as.numeric(-eps_hat - sig_v^2 / sig_u)
    exp_u_hat <- .te_battese_coelli(mu_star, sig_v)
    u_hat <- .jlms_u(mu_star, sig_v)
    u_post <- list(mu_star = mu_star, sigma_star = rep_len(
      sig_v,
      length(mu_star)
    ))
  }

  if (model_name == "TSL") {
    ## Truncated skew-Laplace.
    beta <- opt$par[-c(1:3)]
    sig_v <- opt$par[1]
    sig_u <- opt$par[2]
    lam <- opt$par[3]
    eps_hat <- inefdec_n * (Y - rowSums(t(t(data_i_vars) * beta)))
    r1 <- 1 / sig_u
    r2 <- (1 + lam) / sig_u
    ## Same cancellation as the likelihood above (issue #28)
    lt1 <- log(2) + .log_exp_phi(eps_hat, sig_v, r1)
    lt2 <- .log_exp_phi(eps_hat, sig_v, r2)
    d <- pmin(lt2 - lt1, -.Machine$double.eps)
    w1 <- -1 / expm1(d)
    w2 <- w1 - 1
    mu1 <- -eps_hat - r1 * sig_v^2
    mu2 <- -eps_hat - r2 * sig_v^2
    exp_u_hat <- pmin(pmax(w1 * .te_battese_coelli(mu1, sig_v) -
      w2 * .te_battese_coelli(mu2, sig_v), 0), 1)
    u_hat <- pmax(w1 * .jlms_u(mu1, sig_v) - w2 * .jlms_u(mu2, sig_v), 0)
  }

  if (model_name %in% c("NG", "NNAK")) {
    ## Same stable helper the likelihood uses.
    beta <- opt$par[3L + seq_len(n_x_vars)]
    sig_v <- opt$par[1]
    sig_u <- opt$par[2]
    mu <- opt$par[3]
    if (length(i_sh)) {
      mu <- mu * exp(pmin(
        pmax(
          as.numeric(Zsh %*% opt$par[i_sh]),
          -.SFA_CONSTANTS$EXP_CLIP_UPPER / 4
        ),
        .SFA_CONSTANTS$EXP_CLIP_UPPER / 4
      ))
    }
    eps_hat <- inefdec_n * (Y - rowSums(t(t(data_i_vars) * beta)))
    if (model_name == "NG") {
      z <- eps_hat / sig_v + sig_v / sig_u
      exp_u_hat <- exp(.log_pcf_scaled_ratio(-mu, z, sig_v))
    }
    if (model_name == "NNAK") {
      sigma <- sqrt(2 * mu * sig_v^2 + sig_u^2)
      z <- (eps_hat * sig_u / sig_v) / sigma
      exp_u_hat <- exp(.log_pcf_scaled_ratio(
        -2 * mu, z,
        sig_v * sig_u / sigma
      ))
    }
    exp_u_hat <- pmax(exp_u_hat, 0)
    exp_u_hat <- pmin(exp_u_hat, 1)
  }

  list(
    out = out, u_post = u_post, exp_u_hat = exp_u_hat,
    med_u_hat = med_u_hat, u_hat = u_hat, ntn_exp_limit = ntn_exp_limit,
    ntn_sigma_v_at_bound = ntn_sigma_v_at_bound,
    thn_nu_unidentified = thn_nu_unidentified,
    thn_sigma_u_at_bound = thn_sigma_u_at_bound,
    sd_exp_u_hat = sd_exp_u_hat
  )
}
