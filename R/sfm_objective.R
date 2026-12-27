## The negative log-likelihood of each cross-sectional model, as a function of
## the parameter vector.
.sfm_objective <- function(
  model_name, data, robust, c_mlqe, eta, alpha, integration, .z_sigma, .wts,
  inefdec_n, n_x_vars, x_x_vec, z_vars, z_z_vec, start_v, Zsh, i_sh, Y,
  data_i_vars, FiMat
) {
  ## `per_obs = TRUE` returns per-observation log-likelihoods (estfun, BHHH).
  .Zz <- if (model_name %in% c("NE_Z", "NHN_Z")) {
    as.matrix(data.frame(subset(data, select = z_vars)))
  }
  like_fn <- function(x, per_obs = FALSE) {
    ## The offset is the number of non-beta parameters that precede the
    ## frontier coefficients.
    if (model_name %in% c("NHN", "NE", "NR", "NU", "NGE")) {
      x_x_vec <- x[3:as.numeric(n_x_vars + 2)]
    }
    if (model_name %in% c(
      "THT", "NTN", "NLN", "NW", "tHN", "NG", "NNAK",
      "TSL"
    )) {
      x_x_vec <- x[4:as.numeric(n_x_vars + 3)]
    }
    ## NGB2 carries three shape parameters (nu, psi, tau) on top of the two
    ## scales, so five parameters precede the frontier coefficients.
    if (model_name == "NGB2") {
      x_x_vec <- x[6:as.numeric(n_x_vars + 5)]
    }

    if (model_name %in% c("NE_Z", "NHN_Z")) {
      data_z_vars <- .Zz
      x_x_vec <- x[2:as.numeric(n_x_vars + 1)]
      z_z_vec <- x[as.numeric(n_x_vars + 2):as.numeric(length(start_v))]
    }

    eps <- (inefdec_n * (Y - as.matrix(data_i_vars) %*% x_x_vec))

    if (model_name == "NHN_Z") {
      sigma_u_fun <- .z_sigma(as.matrix(data_z_vars) %*% z_z_vec)
      sigma_v_fun <- x[1]
      sigma_fun <- sqrt(sigma_v_fun^2 + sigma_u_fun^2)
      lamb_fun <- sigma_u_fun / sigma_v_fun
      like <- log(2) - log(sigma_fun) + dnorm(eps / sigma_fun, log = TRUE) +
        pnorm(-eps * lamb_fun / sigma_fun, log.p = TRUE)
    }

    if (model_name == "NE_Z") {
      sigma_u_fun <- .z_sigma(data_z_vars %*% z_z_vec)
      sigv <- x[1]
      if (!is.finite(sigv) || sigv <= 0) {
        return(if (isTRUE(per_obs)) {
          rep(
            -1e12 / length(eps),
            length(eps)
          )
        } else {
          1e12
        })
      }
      l1 <- log(1 / sigma_u_fun)
      l2 <- pnorm(-(eps / sigv) - (sigv / sigma_u_fun), log.p = TRUE)
      l3 <- (eps / sigma_u_fun) + (sigv^2 / (2 * sigma_u_fun^2))
      like <- l1 + l2 + l3
      ## Where the tilt l3 is large, l2 and l3 cancel: use the stable form.
      .big <- which(!is.finite(l3) | abs(l3) > 50)
      if (length(.big)) {
        like[.big] <- l1[.big] + .log_exp_phi(
          as.numeric(eps)[.big], sigv,
          as.numeric(1 / sigma_u_fun)[.big]
        )
      }
    }

    if (model_name == "NHN") {
      ## Term by term in logs rather than floored in levels (A29).
      like <- as.numeric(log(2) - log(x[2]) + dnorm(eps / x[2], log = TRUE) +
        pnorm(-eps * x[1] / x[2], log.p = TRUE))
    }

    if (model_name == "NE") {
      ## Guard the domain; .log_phi_tilt() handles the sigma_u -> 0
      ## cancellation.
      if (!is.finite(x[1]) || !is.finite(x[2]) || x[1] <= 0 || x[2] <= 0) {
        return(1e12)
      }
      z <- -(eps / x[1]) - (x[1] / x[2])
      ## The tilt form has its OWN cancellation, at the other boundary.
      hi <- z > .SFA_CONSTANTS$NE_TILT_SWITCH
      like <- numeric(length(z))
      if (any(!hi)) {
        like[!hi] <- -log(x[2]) - (eps[!hi]^2 / (2 * x[1]^2)) +
          .log_phi_tilt(z[!hi])
      }
      if (any(hi)) {
        like[hi] <- -log(x[2]) + (eps[hi] / x[2]) + (x[1]^2 / (2 * x[2]^2)) +
          stats::pnorm(z[hi], log.p = TRUE)
      }
    }

    if (model_name == "NU") {
      ## Normal-uniform (Li 1996, Nguyen 2010): u ~ U(0, theta).
      sigv <- x[1]
      theta <- x[2]
      ## Finite penalty for the same reason as NE/NGE/NLN/NW above: optim()
      ## differences the objective, and differencing xmax overflows.
      if (!is.finite(sigv) || !is.finite(theta) || sigv <= 0 || theta <= 0) {
        return(1e12)
      }
      ## In logs: the floored CDF difference rounded to 0 above the frontier
      ## (A29).
      like <- .log_pnorm_diff(
        eps / sigv, (eps + theta) / sigv,
        theta / sigv
      ) - log(theta)
    }

    if (model_name == "NGE") {
      ## Normal-generalized exponential: u ~ GE(2, lambda), i.e.
      sigv <- x[1]
      sigu <- x[2]
      ## Finite penalty, not .Machine$double.xmax.
      if (!is.finite(sigv) || !is.finite(sigu) || sigv <= 0 || sigu <= 0) {
        return(1e12)
      }
      lam <- 1 / sigu
      ## Both terms are exponentially tilted Gaussians with the same defect
      ## as NE above, so both go through .log_phi_tilt().  The shared
      ## -eps^2/(2 sigma_v^2) cancels out of d entirely.
      lt1 <- .log_exp_phi(eps, sigv, lam)
      lt2 <- .log_exp_phi(eps, sigv, 2 * lam)
      d <- pmin(lt2 - lt1, -.Machine$double.eps) ## T2 < T1 by construction
      like <- log(2 * lam) + lt1 + log(-expm1(d))
    }

    if (model_name == "NGB2") {
      ## Deterministic quadrature, NOT simulated ML -- see .log_d_gb2() in
      ## matrix_utils.R for why this model cannot use the draws.
      sigv <- x[1]
      sigu <- x[2]
      nu <- x[3]
      psi <- x[4]
      tau <- x[5]
      like <- if (!all(is.finite(c(sigv, sigu, nu, psi, tau))) ||
        sigv <= 0 || sigu <= 0 || nu <= 0 || psi <= 0 || tau <= 0) {
        rep(-1e12 / length(eps), length(eps))
      } else {
        .log_d_gb2(eps, sigv, sigu, nu, psi, tau)
      }
    }

    if (model_name %in% c("NLN", "NW")) {
      sigv <- x[1]
      sigu <- x[2]
      shp <- x[3] ## meanlog (NLN) or shape k (NW)
      ## A large FINITE penalty, not .Machine$double.xmax: optim()'s
      ## finite-difference gradient differences the objective.
      if (!is.finite(sigv) || !is.finite(sigu) || !is.finite(shp) ||
        sigv <= 0 || sigu <= 0 || (model_name == "NW" && (shp <= 0 || shp >
        .NW_K_RIDGE))) {
        return(1e12)
      }
      if (integration == "quadrature") {
        like <- .log_d_nsml(eps, sigv, model_name, sigu, shp)
        like[!is.finite(like)] <- -1e6
      } else {
        ## Multiple importance sampling over both proposals: drawing only the
        ## noise fails where the inefficiency density is the narrow one, and
        ## drawing only the inefficiency fails where the noise is.
        mis <- .sml_mis(eps, sigv, FiMat,
          ldens = .nsml_ldens(model_name, sigu, shp),
          qdens = .nsml_qdens(model_name, sigu, shp)
        )
        if (!mis$ok) {
          return(1e12)
        }
        like <- pmax(mis$ldens, log(.Machine$double.xmin))
      }
    }

    if (model_name == "NR") {
      sigv <- x[1]
      sigu <- x[2]
      sigma <- sqrt(2 * sigv^2 + sigu^2)
      z <- (eps * sigu / sigv) / sigma
      ## -(eps/sigv)^2/2 + z^2/2 is exactly -eps^2/sigma^2; formed as a
      ## difference it cancels catastrophically as sigv -> 0 (gap A34). Last
      ## term: gap A26.
      like <- (log(pmax(sigv, .Machine$double.xmin)) - 2 * log(pmax(
        sigma,
        .Machine$double.xmin
      ))
      - eps^2 / sigma^2 + log(2) + .log_nr_g(z))
    }

    if (model_name == "THT") {
      sig_u <- x[1]
      sig_v <- x[2]
      a <- x[3]
      lamb <- sig_u / sig_v
      sig <- sqrt(sig_v^2 + sig_u^2)
      ## Tancredi (2002) eq (4): the composed error is skew-t with SCALE
      ## omega = sqrt(sig_v^2 + sig_u^2).
      z_s <- eps / sig
      like <- log(2) - log(pmax(sig, .Machine$double.xmin)) +
        dt(z_s, df = a, log = TRUE) +
        pt(-z_s * lamb * sqrt((a + 1) / (z_s^2 + a)),
          df = a + 1,
          log.p = TRUE
        )
    }

    ## tHN -- Student-t noise with a HALF-NORMAL inefficiency term.
    if (model_name == "tHN") {
      sig_v <- x[1]
      sig_u <- x[2]
      nu <- x[3]
      like <- if (!is.finite(sig_v) || !is.finite(sig_u) || !is.finite(nu) ||
        sig_v <= 0 || sig_u <= 0 || nu <= 2) {
        ## NOT double.xmax / n: optim() differences the objective and the
        ## gradient overflows. notes/code_history/sfm.md (A56a).
        rep(-.SFA_CONSTANTS$DOMAIN_PENALTY_PER_OBS, length(eps))
      } else {
        .log_d_thn(eps, sig_v, sig_u, nu)
      }
    }

    if (model_name == "NTN") {
      lam <- x[1]
      sig <- x[2]
      mu <- x[3]

      l1 <- -log(sig^2) / 2
      l2 <- -log(2 * pi) / 2
      l3 <- -(1 / (2 * sig^2)) * (-eps - mu)^2
      aa <- ((mu / lam) - eps * lam) / sig
      bb <- (mu / sig) * sqrt(1 + lam^(-2))
      ## Both arguments share mu / lam.
      .tl <- aa < -1e3 & bb < -1e3
      like <- numeric(length(aa))
      if (any(!.tl)) {
        like[!.tl] <- l1 + l2 + l3[!.tl] +
          pnorm(aa[!.tl], log.p = TRUE) - pnorm(bb, log.p = TRUE)
      }
      if (any(.tl)) {
        like[.tl] <- l1 + l2 - eps[.tl]^2 * (1 + lam^2) / (2 * sig^2) +
          .log_phi_tilt(aa[.tl]) - .log_phi_tilt(bb)
      }
    }

    if (model_name == "TSL") {
      ## Normal / truncated skew-Laplace (Wang 2012). u has density
      sig_v <- x[1]
      sig_u <- x[2]
      lam <- x[3]
      ## Both tilts go through .log_phi_tilt(), as NE/NGE already do.
      l1 <- log(2) + .log_exp_phi(eps, sig_v, 1 / sig_u)
      l2 <- .log_exp_phi(eps, sig_v, (1 + lam) / sig_u)
      like <- log1p(lam) - log(2 * lam + 1) - log(sig_u) +
        l1 + log(-expm1(pmin(l2 - l1, -.Machine$double.eps)))
    }

    if (model_name %in% c("NG", "NNAK")) {
      ## optim()'s Hessian differences past the lower bound; a non-positive
      ## scale is penalised below either way, so take NaN without a warning.
      sig_v <- if (x[1] > 0) x[1] else NaN
      sig_u <- if (x[2] > 0) x[2] else NaN
      ## A vector shape where `shapehet` is given, a scalar otherwise.
      ## .log_pcf() recycles a scalar order, so both cases go the same path.
      mu <- if (length(i_sh)) {
        x[3] * exp(pmin(
          pmax(
            as.numeric(Zsh %*% x[i_sh]),
            -.SFA_CONSTANTS$EXP_CLIP_UPPER / 4
          ),
          .SFA_CONSTANTS$EXP_CLIP_UPPER / 4
        ))
      } else {
        x[3]
      }
      ## `z^2/4 + log D(z)` is taken as ONE quantity, .log_pcf_scaled()
      mu_o <- rep_len(mu, length(eps))
      if (model_name == "NG") {
        z <- eps / sig_v + sig_v / sig_u
        tl <- rep(NA_real_, length(eps))
        ng <- which(z < 0)
        ps <- which(!(z < 0))
        tl[ng] <- eps[ng] / sig_u + sig_v^2 / (2 * sig_u^2) + .log_pcf_w(-
          mu_o[ng], z[ng])
        tl[ps] <- -1 / 2 * (eps[ps] / sig_v)^2 + .log_pcf_scaled(
          -mu_o[ps],
          z[ps]
        )
        like <- ((mu - 1) * log(sig_v) - 1 / 2 * log(2) - 1 / 2 * log(pi) -
          mu * log(sig_u) + tl)
      }
      if (model_name == "NNAK") {
        sigma <- sqrt(2 * mu * sig_v^2 + sig_u^2)
        z <- (eps * sig_u / sig_v) / sigma
        sigma_o <- rep_len(sigma, length(eps))
        tl <- rep(NA_real_, length(eps))
        ng <- which(z < 0)
        ps <- which(!(z < 0))
        tl[ng] <- -mu_o[ng] * eps[ng]^2 / sigma_o[ng]^2 + .log_pcf_w(-2 *
          mu_o[ng], z[ng])
        tl[ps] <- -1 / 2 * (eps[ps] / sig_v)^2 + .log_pcf_scaled(-2 *
          mu_o[ps], z[ps])
        like <- (lgamma(2 * mu) - lgamma(mu) + 1 / 2 * log(2) - 1 / 2 *
          log(pi) + mu * log(mu)
          + (2 * mu - 1) * log(sig_v) - 2 * mu * log(sigma) + tl)
      }
    }

    ## One guard, not three.
    like[!is.finite(like)] <- -.SFA_CONSTANTS$NONFINITE_PENALTY / length(like)

    ## Robust divergence estimation (MLqE/Psi/MDPD): swap the standard MLE
    ## objective for the robust one, at these SAME current parameter values.
    if (model_name == "NHN" && robust != "mle" && !isTRUE(per_obs)) {
      lambda_x <- x[1]
      sigma_x <- x[2]
      sigma_u_x <- (lambda_x * sigma_x) / sqrt(1 + lambda_x^2)
      sigma_v_x <- sigma_u_x / lambda_x
      c_x <- switch(robust,
        mlqe = c_mlqe,
        psi = eta,
        mdpd = alpha
      )
      return(.robust_objective(
        method = robust, loglik = like, c = c_x,
        power_integral_fn = function(p) {
          .nhn_power_integral(
            sigma_v_x,
            sigma_u_x, p
          )
        }
      ))
    }

    ## Weighted contributions, so per-observation consumers (estfun, and so
    ## every sandwich covariance) see the same weighting the objective did.
    if (!is.null(.wts)) like <- .wts * like
    if (isTRUE(per_obs)) {
      return(like)
    }
    -sum(like[is.finite(like)])
  }

  list(
    .Zz = .Zz, like_fn = like_fn
  )
}
