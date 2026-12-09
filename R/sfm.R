sfm <- function(formula,
                model_name = c(
                  "NHN", "NHN_Z", "NE", "NE_Z", "NR", "THT", "NTN", "NG", "NNAK",
                  "NU", "NGE", "NLN", "NW", "tHN", "TSL", "NB", "NGB2"
                ),
                data,
                maxit.bobyqa = 10000,
                maxit.nlminb = 500,
                maxit.psoptim = 1000,
                maxit.optim = 1000,
                REPORT = 1,
                trace = 2,
                pgtol = 0,
                start_val = FALSE,
                PSopt = FALSE,
                use.nlminb = "auto",
                use.bobyqa = "auto",
                optHessian = TRUE,
                inefdec = TRUE,
                upper = NA,
                Method = "L-BFGS-B",
                robust = c("mle", "mlqe", "psi", "mdpd"),
                c_mlqe = 0.20,
                eta = 0.01,
                alpha = 0.2,
                verbose = FALSE,
                start_from = NULL,
                Nsim = "auto",
                z_link = c("sd", "var"),
                vhet = NULL,
                uhet = NULL,
                muhet = NULL,
                scaling = NULL,
                shapehet = NULL,
                weights = NULL,
                wscale = TRUE,
                sim_type = c("halton", "sobol", "torus", "uniform"),
                antithetics = FALSE,
                sim_burn = NULL,
                sim_scrambling = 0L,
                sim_prime = NULL,
                sim_seed = NULL,
                rand.psoptim = NULL,
                keep_objective = FALSE,
                estimator = c("mle", "cols", "mols", "acols", "cmle"),
                cols_boot = 0,
                rand.cols = NULL,
                integration = c("quadrature", "simulate"),
                ...) {
  .sfa_reject_dots(match.call(expand.dots = FALSE)$..., "sfm", parent.frame())
  ## call/model_name resolution moved ahead of .check_model_formula_pipes().
  call <- match.call()
  data_supplied <- if (!missing(data)) data
  model_name <- .match_model_name(model_name, eval(formals()$model_name),
    aliases = .sfa_dist_alias
  )
  robust <- match.arg(robust)
  estimator <- match.arg(estimator)
  ## Defaults reproduce the previous behaviour exactly -- Halton, no
  ## antithetics, 1000 discarded -- so no existing result moves.
  ## Which scale the variance-determinant linear predictor lives on. "sd" is
  ## sfm()'s historical convention and stays the default; "var" matches psfm()
  ## and every competitor, so deltas can be put on one footing across entry
  ## points. See ?sfm Details.
  z_link <- match.arg(z_link)
  .z_sigma <- if (identical(z_link, "sd")) function(eta) exp(eta) else function(eta) sqrt(exp(eta))

  ## Heteroskedastic noise (vhet) and heteroskedastic pre-truncation mean
  ## (muhet), as named formulas rather than further pipe segments -- pipe
  ## POSITION already means different things in different model families, and a
  ## fourth position would be unreadable. See ?sfm Details.
  ## COVARIATE-DEPENDENT SHAPE (G5). The gamma and Nakagami families carry a
  ## SHAPE parameter as well as a scale, and only the scale could vary before.
  ## mu_i = mu * exp(z_i'delta): a multiplicative factor on the baseline shape,
  ## which keeps x[3] meaning what it always meant and so leaves the starting
  ## values and the reported parameter untouched when `shapehet` is absent.
  if (!is.null(shapehet)) {
    if (!inherits(shapehet, "formula")) {
      stop("sfm(): `shapehet` must be a one-sided formula, e.g. ~ z1 + z2.",
        call. = FALSE
      )
    }
    if (!(model_name %in% c("NG", "NNAK"))) {
      stop("sfm(): `shapehet` parameterizes the shape of u, which only ",
        "exists for the gamma and Nakagami families. Use model_name = ",
        "\"NG\" or \"NNAK\"; for the scale of a half-normal or exponential ",
        "u use `uhet` or the `| z` pipe segment.",
        call. = FALSE
      )
    }
  }

  ## OBSERVATION WEIGHTS (H6). Weights multiply the per-observation
  ## log-likelihood contributions, which is exactly right for FREQUENCY weights
  ## and gives a pseudo-likelihood for sampling weights. In the latter case the
  ## Hessian-based standard errors are not consistent -- use the sandwich
  ## methods, which this package now registers. Said in ?sfm rather than left
  ## for the user to discover.
  .wts <- NULL
  if (!is.null(weights)) {
    .wts <- as.numeric(weights)
    if (anyNA(.wts) || any(!is.finite(.wts))) {
      stop("sfm(): `weights` must all be finite.", call. = FALSE)
    }
    if (any(.wts < 0)) {
      stop("sfm(): `weights` must be non-negative.", call. = FALSE)
    }
    if (all(.wts == 0)) {
      stop("sfm(): `weights` cannot all be zero.", call. = FALSE)
    }
    if (!identical(estimator, "mle")) {
      stop("sfm(): `weights` are not implemented for estimator = \"", estimator,
        "\". Use estimator = \"mle\".",
        call. = FALSE
      )
    }
    if (!identical(robust, "mle")) {
      stop("sfm(): `weights` cannot be combined with a robust divergence ",
        "estimator. The robust objectives reweight observations themselves, ",
        "by design, and imposing a second set of weights on top of that makes ",
        "neither the divergence nor the weighting interpretable.",
        call. = FALSE
      )
    }
  }

  ## The scaling property is a CONSTRAINED heteroskedastic model, so it rides
  ## the same fitter rather than duplicating the likelihood.
  het_on <- !is.null(vhet) || !is.null(uhet) || !is.null(muhet) || !is.null(scaling)
  if (!is.null(scaling)) {
    if (!inherits(scaling, "formula")) {
      stop("sfm(): `scaling` must be a one-sided formula, e.g. ~ z1 + z2.",
        call. = FALSE
      )
    }
    if (!identical(model_name, "NTN")) {
      stop("sfm(): the scaling property is implemented for model_name ",
        "\"NTN\" only. For a half-normal u it adds nothing: ",
        "h(z)*|N(0, sigma^2)| IS |N(0, (h*sigma)^2)|, so `uhet` already fits ",
        "that model exactly. The constraint only bites when u has a shape ",
        "parameter for the scaling to hold fixed, which is the truncated ",
        "normal's pre-truncation mean.",
        call. = FALSE
      )
    }
    if (!is.null(uhet) || !is.null(muhet)) {
      stop("sfm(): `scaling` cannot be combined with `uhet` or `muhet`. The ",
        "whole content of the scaling property is that ONE factor moves both ",
        "sigma_u and mu together; letting them also vary separately would ",
        "undo the restriction being imposed.",
        call. = FALSE
      )
    }
  }
  if (het_on) {
    .het_ok <- c("NHN", "NHN_Z", "NE", "NE_Z", "NTN")
    if (!(model_name %in% .het_ok)) {
      stop("sfm(): `vhet`/`muhet` are implemented for model_name ",
        paste(dQuote(.het_ok), collapse = ", "), ", not ", dQuote(model_name), ". ",
        "The other families have no closed-form composed density once the ",
        "scales vary by observation.",
        call. = FALSE
      )
    }
    if (!is.null(muhet) && model_name != "NTN") {
      stop("sfm(): `muhet` parameterizes the pre-truncation mean of u, which ",
        "only exists for the truncated-normal family. Use model_name = ",
        "\"NTN\" (this is Battese and Coelli 1995), or drop `muhet`.",
        call. = FALSE
      )
    }
    if (estimator != "mle") {
      ## "cmle" IS a likelihood estimator, so the reason differs: its two
      ## moment constraints are written for a single sigma_u and a single
      ## sigma_v, and there is no version of them that carries a covariate.
      stop("sfm(): `vhet`/`muhet` cannot be combined with estimator = \"",
        estimator, "\". ",
        if (identical(estimator, "cmle")) {
          paste0("The moment constraints of Zhao and Parmeter (2022) are ",
            "written for homoskedastic scale parameters and have no ",
            "heteroskedastic form.")
        } else {
          "The moment estimators have no heteroskedastic form."
        },
        " Call with estimator = \"mle\".",
        call. = FALSE
      )
    }
    if (robust != "mle") {
      stop("sfm(): `robust` is implemented for the homoskedastic NHN ",
        "likelihood only, and cannot be combined with `vhet`/`muhet`.",
        call. = FALSE
      )
    }
    het_family <- switch(model_name,
      NHN = , NHN_Z = "halfnormal",
      NE = , NE_Z = "exponential",
      NTN = "truncnormal"
    )
    ## `uhet` and the `| z` segment say the same thing; taking both would leave
    ## it ambiguous which one the reported deltas belong to.
    if (!is.null(uhet) && length(Formula::Formula(formula))[2] >= 2) {
      stop("sfm(): sigma_u is specified twice, once by the `| z` segment of ",
        "`formula` and once by `uhet`. Give it once.",
        call. = FALSE
      )
    }
    data <- .het_prefilter(data, list(vhet, uhet, muhet, scaling))
  }
  if (!is.null(shapehet)) data <- .het_prefilter(data, list(shapehet))
  sim_type <- match.arg(sim_type)
  integration <- match.arg(integration)
  if (is.null(sim_burn)) sim_burn <- .SFA_CONSTANTS$HALTON_DISCARD
  if (!is.numeric(sim_burn) || length(sim_burn) != 1L || sim_burn < 0) {
    stop("`sim_burn` must be a single non-negative number.", call. = FALSE)
  }
  if (!is.logical(antithetics) || length(antithetics) != 1L || is.na(antithetics)) {
    stop("`antithetics` must be TRUE or FALSE.", call. = FALSE)
  }

  ## "mols" and "cols" select the same estimator, and the literature's name
  ## for it is MOLS.
  estimator <- if (estimator == "mols") "cols" else estimator
  ## "acols" runs the same corrected-OLS scaffold on a different pair of
  ## moment conditions, so it shares the branch and differs only in `moment`.
  cols_moment <- if (estimator == "acols") "absolute" else "third"

  ## Carree's binomial is a MOMENT model, not a likelihood one. Its inefficiency
  ## is discrete, so there is no density to maximize in the shape that sfm()'s
  ## scaffold expects, and the paper gives the corrected-OLS inversion and
  ## nothing else. Refuse early and say which call works, rather than failing
  ## somewhere inside the optimizer.
  if (identical(model_name, "NB") && estimator != "cols") {
    stop("sfm(model_name = \"NB\"): the binomial inefficiency of Carree (2002) ",
      "is estimated by corrected OLS, not by maximum likelihood. Call it as ",
      "sfm(..., model_name = \"NB\", estimator = \"cols\").",
      call. = FALSE
    )
  }

  if (estimator %in% c("cols", "acols") && robust != "mle") {
    stop("`robust` applies to the maximum-likelihood estimator only. ",
      "estimator = \"", estimator, "\" is a moment estimator and has no ",
      "divergence to robustify; call it with robust = \"mle\".",
      call. = FALSE
    )
  }

  .validate_sfa_call(formula, data, "sfm",
    maxit = list(
      maxit.bobyqa = maxit.bobyqa, maxit.nlminb = maxit.nlminb,
      maxit.psoptim = maxit.psoptim, maxit.optim = maxit.optim
    ),
    flags = list(
      optHessian = optHessian, PSopt = PSopt,
      inefdec = inefdec, verbose = verbose
    )
  )

  .check_model_formula_pipes(formula, model_name, named_z = !is.null(uhet))
  .check_optim_method(Method)

  ## Robust divergence estimation (MLqE/Psi/MDPD, see R/robust_divergence.R)
  ## is currently only wired up for model_name == "NHN".
  if (robust != "mle" && model_name != "NHN") {
    stop("robust = '", robust, "' is currently only implemented for model_name = ",
      "\"NHN\" (see R/robust_divergence.R). Use model_name = \"NHN\", or ",
      "robust = \"mle\" for other models.",
      call. = FALSE
    )
  }

  DR1 <- data_proc(formula, data, model_name, individual = NULL, inefdec)

  data_orig <- DR1$data_orig
  data <- data_orig ## carries a transformed response as its own column
  form_parts <- DR1$form_parts
  formula_x <- DR1$formula_x
  y_var <- DR1$y_var
  model_name <- DR1$model_name
  data_x <- DR1$data_x
  intercept <- DR1$intercept
  inefdec_n <- DR1$inefdec_n
  inefdec_TF <- DR1$inefdec_TF
  x_vars_vec <- DR1$x_vars_vec
  n_x_vars <- DR1$n_x_vars
  x_vars <- DR1$x_vars
  x_x_vec <- DR1$x_x_vec
  fancy_vars <- DR1$fancy_vars
  fancy_vars_z <- DR1$fancy_vars_z
  n_z_vars <- DR1$n_z_vars
  N <- DR1$N
  data_z <- DR1$data_z
  if (length(unlist(form_parts)) > 3) {
    formula_z <- DR1$formula_z
    intercept_z <- DR1$intercept_z
    n_z_vars <- DR1$n_z_vars
    z_vars <- DR1$z_vars
    z_vars_vec <- DR1$z_vars_vec
    z_z_vec <- DR1$z_z_vec
  }

  ## `uhet` without a pipe leaves the formula with no z block; the het path
  ## builds its own starts, so take the generic ones from the base model.
  start_model <- if (is.na(n_z_vars[1]) && model_name %in% c("NHN_Z", "NE_Z")) {
    sub("_Z$", "", model_name)
  } else {
    model_name
  }
  Start_Cs <- start_cs(formula_x, data_orig, x_vars_vec, intercept, start_model, n_x_vars, start_val, n_z_vars, z_vars)

  beta_0 <- Start_Cs$beta_0
  beta_0_st <- Start_Cs$beta_0_st
  beta_hat <- Start_Cs$beta_hat
  epsilon_hat <- Start_Cs$epsilon_hat
  lambda <- Start_Cs$lambda
  lower_bob <- Start_Cs$lower_bob
  mu <- Start_Cs$mu
  out <- Start_Cs$out
  plm_lm <- Start_Cs$plm_lm
  sigma <- Start_Cs$sigma
  sigma_u <- Start_Cs$sigma_u
  sigma_v <- Start_Cs$sigma_v
  start_v <- Start_Cs$start_v
  ## Seed from a simpler fitted model, matched by parameter name.
  if (!is.null(start_from)) {
    start_v <- .start_from(start_v, out, start_from, model_name)
  }
  ## NHN_Z/NE_Z: moment starts for the scales, on the link the likelihood
  ## uses, as .sfm_het_fit() does (see notes/code_history/sfm.md, NHN_Z start).
  if (start_model %in% c("NHN_Z", "NE_Z") && !is.numeric(start_val) &&
    is.null(start_from)) {
    .mom <- .het_start_moments(inefdec_n * as.numeric(epsilon_hat),
      if (model_name == "NHN_Z") "halfnormal" else "exponential"
    )
    .iz <- length(start_v) - n_z_vars + seq_len(n_z_vars)
    .jz <- match("(Intercept)", z_vars, nomatch = 1L)
    start_v[1] <- .mom$sigma_v
    start_v[.iz] <- 0
    start_v[.iz[.jz]] <- if (identical(z_link, "sd")) log(.mom$sigma_u) else log(.mom$sigma_u^2)
    if (!is.na(beta_0_st)) start_v[2] <- start_v[2] + inefdec_n * .mom$E_u
  }

  ## The shape block is APPENDED, after the frontier coefficients, so the
  ## existing index arithmetic (betas at 4:(k+3)) is untouched. lower.start()
  ## already handles any tail beyond the first three parameters.
  Zsh <- NULL
  i_sh <- integer(0)
  if (!is.null(shapehet)) {
    ## On the rows the frontier keeps, or the shape block and the residuals
    ## would be of different lengths.
    Zsh <- .het_design(shapehet, data[rownames(data_x), , drop = FALSE], "shapehet")
    Zsh <- Zsh[, setdiff(colnames(Zsh), "(Intercept)"), drop = FALSE]
    if (!ncol(Zsh)) {
      stop("sfm(): `shapehet` must contain at least one covariate besides an ",
        "intercept; a constant factor on the shape is already the shape.",
        call. = FALSE
      )
    }
    n_sh <- ncol(Zsh)
    i_sh <- length(start_v) + seq_len(n_sh)
    start_v <- c(start_v, rep(0, n_sh))
    lower_bob <- c(lower_bob, rep(-Inf, n_sh))
    out <- cbind(out, matrix(0, nrow = nrow(out), ncol = n_sh))
    colnames(out)[i_sh] <- paste0("shape.", colnames(Zsh))
  }
  start_v_ne <- Start_Cs$start_v_ne
  start_v_ng <- Start_Cs$start_v_ng
  start_v_nhn <- Start_Cs$start_v_nhn
  start_v_nnak <- Start_Cs$start_v_nnak
  start_v_nr <- Start_Cs$start_v_nr
  start_v_ntn <- Start_Cs$start_v_ntn
  start_v_t <- Start_Cs$start_v_t

  DR2 <- data_proc2(data, data_x, fancy_vars, fancy_vars_z, data_z, y_var, x_vars_vec, halton_num = NA, individual = NA, N, model_name, rand.gtre = NULL)

  data <- DR2$data
  Y <- DR2$Y
  data_i_vars <- DR2$data_i_vars

  ## Length is checked against the rows actually USED, after missing-data
  ## handling -- checking against nrow(data) as supplied would accept a weight
  ## vector that silently misaligns with the fitted sample.
  if (!is.null(.wts)) {
    n_used <- length(as.numeric(Y))
    if (length(.wts) != n_used) {
      stop("sfm(): `weights` has length ", length(.wts), " but ", n_used,
        " observations are used after missing-data handling. Supply one ",
        "weight per row of the data actually fitted.",
        call. = FALSE
      )
    }
    ## wscale rescales the weights to sum to n, so the log-likelihood stays on
    ## the same scale as an unweighted fit and AIC/BIC remain comparable. It
    ## does not change the estimates -- only a common factor on the objective.
    if (isTRUE(wscale)) .wts <- .wts * (n_used / sum(.wts))
  }

  ## Heteroskedastic path. Self-contained: its own log-scale parameterization,
  ## its own unbounded optimizer, its own packaging. Nothing above this point
  ## behaves differently when `vhet`/`muhet` are absent.
  if (het_on) {
    ## `| z` keeps its meaning -- sigma_u -- so the existing pipe syntax
    ## composes with the new arguments rather than competing with them.
    f_u <- if (!is.null(uhet)) uhet else .parse_pipe_formula(formula)$formula_z
    ## Under scaling, sigma_u and mu are SCALARS -- the covariate dependence
    ## all lives in h -- so their designs are intercept-only and the scaling
    ## design drops its intercept to keep h identified against them.
    Zs <- NULL
    if (!is.null(scaling)) {
      Zs <- .het_design(scaling, data, "scaling")
      Zs <- Zs[, setdiff(colnames(Zs), "(Intercept)"), drop = FALSE]
      if (!ncol(Zs)) {
        stop("sfm(): `scaling` must contain at least one covariate besides ",
          "an intercept; h(z) with only an intercept is a constant and is ",
          "already absorbed into sigma_u.",
          call. = FALSE
        )
      }
      one <- matrix(1, nrow = length(as.numeric(Y)), 1L,
        dimnames = list(NULL, "(Intercept)")
      )
      Zu <- one
      Zmu <- one
    } else {
      Zu <- .het_design(f_u, data, if (is.null(uhet)) "the `| z` segment" else "uhet")
      Zmu <- .het_design(muhet, data, "muhet")
    }
    Zv <- .het_design(vhet, data, "vhet")

    HF <- .sfm_het_fit(
      family = het_family, Y = Y, X = as.matrix(data_i_vars),
      Zu = Zu, Zv = Zv, Zmu = Zmu, inefdec_n = inefdec_n,
      z_sigma = .z_sigma, z_link = z_link, x_names = x_vars_vec,
      maxit.nlminb = maxit.nlminb, maxit.optim = maxit.optim,
      optHessian = optHessian, verbose = verbose, Zs = Zs, wts = .wts
    )

    results <- list(
      t(HF$out), HF$opt, HF$total_time, HF$start_v, model_name, formula,
      HF$exp_u_hat, HF$u_hat,
      HF$out["par", ], HF$out["st_err", ], HF$out["t-val", ], call
    )
    class(results) <- "sfareg"
    names(results) <- c(
      "out", "opt", "total_time", "start_v", "model_name", "formula",
      "exp_u_hat", "u_hat",
      "coefficients", "std.errors", "t.values", "call"
    )
    results$inefdec <- isTRUE(inefdec)
    results$nobs <- length(as.numeric(Y))
    results$u_posterior <- HF$u_posterior
    results$sigma_u <- HF$sigma_u
    results$sigma_v <- HF$sigma_v
    results$het <- list(
      family = het_family, link = z_link, blocks = HF$n_blocks,
      vhet = vhet, uhet = f_u, muhet = muhet,
      mu = if (identical(het_family, "truncnormal")) HF$mu else NULL
    )
    ## marginal_effects() reads these; the u block is the same object the
    ## homoskedastic `_Z` models attach, so that code needs no het-specific
    ## branch.
    .blk <- function(Z, idx) {
      d <- HF$opt$par[idx]
      names(d) <- colnames(Z)
      list(Z = Z, delta = d, link = z_link, family = het_family)
    }
    nb <- HF$n_blocks
    results$z_spec <- .blk(Zu, nb[["beta"]] + nb[["v"]] + seq_len(nb[["u"]]))
    results$v_spec <- .blk(Zv, nb[["beta"]] + seq_len(nb[["v"]]))
    if (nb[["mu"]] > 0L) {
      results$mu_spec <- .blk(Zmu, nb[["beta"]] + nb[["v"]] + nb[["u"]] + seq_len(nb[["mu"]]))
    }
    ## The scaling block sits last in the parameter vector (het.R's `is_`), and
    ## n_blocks does not name it, which is the only reason marginal_effects()
    ## could not report the scaling property (gap M4). Derived here rather than
    ## by widening n_blocks, so het.R's contract is untouched; the names are
    ## checked against the fit's own "scale.*" rows in test-m4-scaling.R.
    if (!is.null(Zs) && ncol(Zs) > 0L) {
      off <- nb[["beta"]] + nb[["v"]] + nb[["u"]] + nb[["mu"]]
      results$s_spec <- .blk(Zs, off + seq_len(ncol(Zs)))
    }
    if (isTRUE(keep_objective)) results$objective <- HF$objective
    return(.sfa_keep_data(results, data_supplied))
  }

  ## Corrected ordinary least squares, in either of its two moment forms.
  if (estimator %in% c("cols", "acols")) {
    Start.Time <- start.time()
    Xc <- as.matrix(data_i_vars)
    Yc <- inefdec_n * as.numeric(Y)
    ## data_i_vars carries make.names()-mangled labels ("X.Intercept."), while
    ## x_vars_vec keeps the real ones.
    icol <- match("(Intercept)", x_vars_vec)
    if (is.na(icol)) {
      .const <- which(apply(Xc, 2, function(z) length(unique(z)) == 1L))
      icol <- if (length(.const)) .const[[1]] else NA_integer_
    }
    CF <- .cols_fit(Yc, Xc, model_name, intercept_col = icol,
      moment = cols_moment
    )

    if (isTRUE(CF$wrong_skew) && identical(model_name, "NB")) {
      ## For a binomial u a positive residual skew is not "wrong" -- it is
      ## p > 1/2 -- so the failure here is Carree's infeasible region rather
      ## than the Olson-Schmidt-Waldman boundary.
      warning("sfm(model_name = \"NB\", estimator = \"cols\"): the residual ",
        "moments admit no binomial solution. Carree (2002) shows this happens ",
        "when the excess fourth moment exceeds the third in absolute value ",
        "(here m4 - 3 m2^2 = ", signif(CF$moments[["m4"]] - 3 * CF$moments[["m2"]]^2, 3),
        " against m3 = ", signif(CF$moments[["m3"]], 3), "), which drives the ",
        "implied n negative. Read this as evidence AGAINST a binomial ",
        "inefficiency in these data, not as an estimate. Unlike the other ",
        "distributions, a positive m3 is admissible here and means p > 1/2.",
        call. = FALSE
      )
    } else if (isTRUE(CF$wrong_skew) && identical(cols_moment, "absolute")) {
      ## ACOLS never looks at m3, so the failure is not "wrong skew": it is
      ## that the absolute-moment equation has no root on the admissible
      ## interval, and the reported parameters sit at whichever end of it
      ## comes closest.
      warning("sfm(estimator = \"acols\"): the absolute-moment equation of ",
        "Parmeter and Zhao (2023) has no solution in these data, so the ",
        "reported sigma_u is the closest admissible value rather than a root. ",
        "The residual third moment (", signif(CF$moments[["m3"]], 3), ") is ",
        "reported for reference but is not used by this estimator. Read this ",
        "as no evidence of inefficiency rather than as an estimate.",
        call. = FALSE
      )
    } else if (isTRUE(CF$wrong_skew)) {
      sf <- .skew_frame(inefdec_n < 0)
      warning("sfm(estimator = \"cols\"): the OLS residuals are skewed the wrong ",
        "way (", sf$moment, " ", signif(CF$moments[["m3"]], 3), " >= 0). ",
        sf$implies, ", so the moment ",
        "equations have no admissible solution and sigma_u is reported as 0",
        "; read this as no evidence of inefficiency in these data rather ",
        "than as an estimate of zero. This is the Type I failure of Olson, ",
        "Schmidt and Waldman (1980) and is common in small samples.",
        call. = FALSE
      )
    }

    ## The moment path fits on Yc = inefdec_n * Y, which is the PRODUCTION
    ## orientation whatever the user asked for. For a cost frontier
    ## y = x'b + v + u that means fitting -y = x'(-b) + (-v) - u, so the
    ## coefficients that come back are -b and have to be flipped to report b.
    ## The scale parameters are unaffected -- v is symmetric and u is the same
    ## u -- which is why this was invisible: only the frontier coefficients
    ## were wrong, and only under inefdec = FALSE. Released that way in 1.2.0.
    par_v <- c(CF$sigma_v, CF$sigma_u, CF$extra, inefdec_n * CF$beta)
    ## Coelli (1995, Appendix 1): analytic delta-method errors for the variance
    ## parameters, which are NOT the OLS ones -- sigma_u and sigma_v are
    ## non-linear functions of the residual moments, not regression
    ## coefficients. Half-normal only; NE and NG keep NA and the bootstrap.
    .cse <- if (identical(model_name, "NHN") && identical(cols_moment, "third")) {
      .cols_se_nhn(CF$sigma_u, CF$sigma_v, length(Yc))
    } else {
      c(sigma_v = NA_real_, sigma_u = NA_real_, eu = NA_real_)
    }
    se_beta_c <- CF$se_beta
    ## The intercept carries the OLS error PLUS the error in the E[u] shift.
    if (!is.na(icol) && icol >= 1 && icol <= length(se_beta_c) &&
      is.finite(.cse[["eu"]])) {
      .v_ols <- tryCatch(diag(chol2inv(qr.R(stats::lm.fit(Xc, Yc)$qr)))[icol] *
        sum((CF$residuals - mean(CF$residuals))^2) / (length(Yc) - ncol(Xc)),
      error = function(e) NA_real_
      )
      se_beta_c[icol] <- sqrt(.v_ols + .cse[["eu"]]^2)
    }
    ## rep(), not a bare NA: "NB" carries TWO extra parameters and a single NA
    ## would silently shorten se_v against par_v.
    se_v <- c(
      .cse[["sigma_v"]], .cse[["sigma_u"]],
      if (is.null(CF$extra)) NULL else rep(NA_real_, length(CF$extra)), se_beta_c
    )
    nm_v <- c("sigv", "sigu", names(CF$extra), x_vars_vec)

    ## Optional nonparametric bootstrap.
    boot_mat <- NULL
    if (is.numeric(cols_boot) && length(cols_boot) == 1L && cols_boot >= 1) {
      .rng_state <- .rng_snapshot()
      on.exit(.rng_restore(.rng_state), add = TRUE)
      if (!is.null(rand.cols)) set.seed(rand.cols)
      nobs <- length(Yc)
      boot_mat <- matrix(NA_real_, nrow = as.integer(cols_boot), ncol = length(par_v))
      for (bb in seq_len(as.integer(cols_boot))) {
        idx <- sample.int(nobs, nobs, replace = TRUE)
        bfit <- tryCatch(.cols_fit(Yc[idx], Xc[idx, , drop = FALSE], model_name,
          intercept_col = icol, moment = cols_moment
        ), error = function(e) NULL)
        if (!is.null(bfit)) {
          boot_mat[bb, ] <- c(bfit$sigma_v, bfit$sigma_u, bfit$extra,
            inefdec_n * bfit$beta)
        }
      }
      se_v <- apply(boot_mat, 2, function(z) stats::sd(z, na.rm = TRUE))
      colnames(boot_mat) <- nm_v
    }

    out <- matrix(NA_real_, nrow = 3, ncol = length(par_v))
    rownames(out) <- c("par", "st_err", "t-val")
    colnames(out) <- nm_v
    out[1, ] <- par_v
    out[2, ] <- se_v
    out[3, ] <- par_v / se_v

    ## Efficiency at the COLS parameters, using the same predictor the ML path
    ## uses FOR THAT DISTRIBUTION. It has to dispatch: E[exp(-u) | eps] is a
    ## property of the assumed u, and the normal/half-normal posterior applied
    ## to an exponential or a gamma u answers a different question. Undefined
    ## when sigma_u collapses under wrong skew.
    ## Already production-oriented: the engine fits Yc = inefdec_n * Y (A107).
    eps_c <- CF$residuals
    if (CF$sigma_u > 0) {
      s2u <- CF$sigma_u^2
      s2v <- CF$sigma_v^2
      exp_u_hat <- switch(model_name,
        "NHN" = .te_battese_coelli(
          mu_star = -eps_c * s2u / (s2u + s2v),
          sigma_star = CF$sigma_u * CF$sigma_v / sqrt(s2u + s2v)
        ),
        "NE" = .te_battese_coelli(
          mu_star = -eps_c - s2v / CF$sigma_u,
          sigma_star = rep_len(CF$sigma_v, length(eps_c))
        ),
        "NG" = {
          ## The same parabolic-cylinder form the ML branch uses, at the
          ## moment estimates. CF$sigma_u is the gamma SCALE and extra["mu"]
          ## the shape, matching .cols_fit()'s "NG" inversion.
          ##
          ## z^2/4 + log D(z) as one quantity, as there (gap A49).
          zg <- eps_c / CF$sigma_v + CF$sigma_v / CF$sigma_u
          mg <- unname(CF$extra[["mu"]])
          pmin(pmax(exp(.log_pcf_scaled_ratio(-mg, zg, CF$sigma_v)), 0), 1)
        },
        ## Carree's u is DISCRETE, so its posterior is a finite sum rather than
        ## an integral: P(u = j | eps) proportional to C(n,j) p^j (1-p)^(n-j)
        ## phi(eps + j; 0, sigma_v), j = 0..n. The moment estimate of n is a
        ## real number and a binomial needs an integer, so the predictor rounds
        ## it; `n_bin` in $out keeps the unrounded estimate.
        "NB" = {
          nb <- max(1L, as.integer(round(unname(CF$extra[["n_bin"]]))))
          pb <- unname(CF$extra[["p_bin"]])
          j <- 0:nb
          lw <- outer(eps_c, j, function(e, jj) {
            stats::dbinom(jj, nb, pb, log = TRUE) +
              stats::dnorm(e + jj, 0, CF$sigma_v, log = TRUE)
          })
          W <- exp(lw - .log_row_sum_exp(lw))
          pmin(pmax(as.numeric(W %*% exp(-j)), 0), 1)
        },
        rep(NA_real_, length(eps_c))
      )
    } else {
      exp_u_hat <- rep(NA_real_, length(eps_c))
    }

    End.Time <- end.time(Start.Time)
    results <- list(
      t(out), NULL, End.Time, NULL, model_name, formula, exp_u_hat,
      CF$wrong_skew, CF$moments, boot_mat, estimator,
      out["par", ], out["st_err", ], out["t-val", ], call
    )
    class(results) <- "sfareg"
    names(results) <- c(
      "out", "opt", "total_time", "start_v", "model_name", "formula",
      "exp_u_hat", "wrong_skew", "residual_moments", "cols_boot_draws",
      "estimator", "coefficients", "std.errors", "t.values", "call"
    )
    results$inefdec <- isTRUE(inefdec)
    results$nobs <- length(Yc)
    return(.sfa_keep_data(results, data_supplied))
  }

  ## Moment-constrained maximum likelihood (Zhao and Parmeter 2022).
  if (estimator == "cmle") {
    Start.Time <- start.time()
    Xc <- as.matrix(data_i_vars)
    Yc <- inefdec_n * as.numeric(Y)
    icol <- match("(Intercept)", x_vars_vec)
    if (is.na(icol)) {
      .const <- which(apply(Xc, 2, function(z) length(unique(z)) == 1L))
      icol <- if (length(.const)) .const[[1]] else NA_integer_
    }
    MF <- .cmle_fit(Yc, Xc, model_name, intercept_col = icol,
      maxit.bobyqa = maxit.bobyqa, maxit.optim = maxit.optim, verbose = verbose
    )

    if (isTRUE(MF$boundary)) {
      warning("sfm(estimator = \"cmle\"): the fit sits on the edge of the ",
        "admissible set: the two moment constraints of Zhao and Parmeter ",
        "(2022) cannot both hold in the interior for these data, so one of ",
        "sigma_u, sigma_v is at its boundary. The constraints make this ",
        "outcome much rarer than under plain maximum likelihood but, as the ",
        "paper notes, they do not rule it out.",
        call. = FALSE
      )
    }

    ## Same orientation flip as the corrected-OLS branch above, and for the
    ## same reason: .cmle_fit() works on Yc, which is always production form.
    par_v <- c(MF$sigma_v, MF$sigma_u, inefdec_n * MF$beta)
    se_v <- c(MF$se_sigma_v, MF$se_sigma_u, MF$se_beta)
    nm_v <- c("sigv", "sigu", x_vars_vec)

    out <- matrix(NA_real_, nrow = 3, ncol = length(par_v))
    rownames(out) <- c("par", "st_err", "t-val")
    colnames(out) <- nm_v
    out[1, ] <- par_v
    out[2, ] <- se_v
    out[3, ] <- par_v / se_v

    ## Already production-oriented: the engine fits Yc = inefdec_n * Y (A107).
    eps_c <- MF$residuals
    exp_u_hat <- if (MF$sigma_u > 0 && MF$sigma_v > 0) {
      s2u <- MF$sigma_u^2
      s2v <- MF$sigma_v^2
      switch(model_name,
        "NHN" = .te_battese_coelli(
          mu_star = -eps_c * s2u / (s2u + s2v),
          sigma_star = MF$sigma_u * MF$sigma_v / sqrt(s2u + s2v)
        ),
        "NE" = .te_battese_coelli(
          mu_star = -eps_c - s2v / MF$sigma_u,
          sigma_star = rep_len(MF$sigma_v, length(eps_c))
        )
      )
    } else {
      rep(NA_real_, length(eps_c))
    }

    End.Time <- end.time(Start.Time)
    results <- list(
      t(out), list(value = -MF$loglik, convergence = 0L), End.Time, NULL,
      model_name, formula, exp_u_hat, MF$boundary, MF$moments, "cmle",
      out["par", ], out["st_err", ], out["t-val", ], call
    )
    class(results) <- "sfareg"
    names(results) <- c(
      "out", "opt", "total_time", "start_v", "model_name", "formula",
      "exp_u_hat", "boundary", "residual_moments", "estimator",
      "coefficients", "std.errors", "t.values", "call"
    )
    results$inefdec <- isTRUE(inefdec)
    results$nobs <- length(Yc)
    return(.sfa_keep_data(results, data_supplied))
  }

  ## NLN and NW integrate u out by quadrature unless asked to simulate.
  if (model_name %in% c("NLN", "NW") && integration == "quadrature" &&
    !identical(Nsim, "auto")) {
    warning("sfm(model_name = \"", model_name, "\"): `Nsim` is ignored, ",
      "because the likelihood is computed by quadrature. Pass ",
      "integration = \"simulate\" to use simulated ML.",
      call. = FALSE
    )
  }

  ## Fixed low-discrepancy draws for simulated ML (NLN, NW).
  FiMat <- NULL
  if (model_name %in% c("NLN", "NW") && integration == "simulate") {
    n_obs <- length(as.numeric(Y))

    ## How many simulation draws: the count must grow with n, or the
    ## simulation bias does not vanish.
    .auto_nsim <- function(n) {
      ## Both models use the same two-proposal estimator, so both take the same
      ## rule. Half the count goes to each proposal, so 200 buys 100 apiece.
      max(200L, as.integer(ceiling(3 * sqrt(n))))
    }
    Nsim <- if (identical(Nsim, "auto")) {
      .auto_nsim(n_obs)
    } else {
      max(as.integer(Nsim), 10L)
    }

    Nsim_floor <- .auto_nsim(n_obs)
    if (Nsim < Nsim_floor) {
      warning("sfm(model_name = \"", model_name, "\"): Nsim = ", Nsim,
        " is below the ", Nsim_floor, " that this sample size calls for. ",
        "Simulated ML needs the draw count to grow with n; too few draws ",
        "bias every parameter except the frontier slopes. See ?sfm.",
        call. = FALSE
      )
    }
    ## Draw construction moved to .sml_draws() (matrix_utils.R), which is
    ## shared with the other entry points.
    FiMat <- .sml_draws(n_units = n_obs, n_draws = Nsim, dim = 1L,
                        sim_type = sim_type, antithetics = antithetics,
                        burn = sim_burn, scrambling = sim_scrambling,
                        prime = sim_prime, seed = sim_seed,
                        clamp = 1e-6)[[1L]]

    ## NLN integrates in t (see the likelihood), where the integrand is
    ## smooth.
  }

  if (model_name %in% c("NHN", "NE", "NR", "NG", "NNAK", "THT", "NTN", "NHN_Z", "NE_Z", "NU", "NGE", "NLN", "NW", "tHN", "TSL", "NGB2")) {
    ## `per_obs = TRUE` returns the vector of per-observation log-likelihood
    ## contributions instead of the negative sum. That is what estfun.sfareg()
    ## differences to build the score matrix that `sandwich` needs; the
    ## optimizers call this with one argument and are unaffected.
    ## The z design is built once, not on every likelihood evaluation.
    .Zz <- if (model_name %in% c("NE_Z", "NHN_Z")) {
      as.matrix(data.frame(subset(data, select = z_vars)))
    }
    like.fn <- function(x, per_obs = FALSE) {
      ## The offset is the number of non-beta parameters that precede the
      ## frontier coefficients.
      if (model_name %in% c("NHN", "NE", "NR", "NU", "NGE")) {
        x_x_vec <- x[3:as.numeric(n_x_vars + 2)]
      }
      if (model_name %in% c("THT", "NTN", "NLN", "NW", "tHN", "NG", "NNAK", "TSL")) {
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
        l1 <- log(1 / sigma_u_fun)
        l2 <- pnorm(-(eps / sigv) - (sigv / sigma_u_fun), log.p = TRUE)
        l3 <- (eps / sigma_u_fun) + (sigv^2 / (2 * sigma_u_fun^2))
        like <- l1 + l2 + l3
      }

      if (model_name == "NHN") {
        ## Term by term in logs rather than floored in levels (A29).
        like <- as.numeric(log(2) - log(x[2]) + dnorm(eps / x[2], log = TRUE) +
          pnorm(-eps * x[1] / x[2], log.p = TRUE))
      }

      if (model_name == "NE") {
        ## log Phi(z) and the tilt eps/sigma_u + sigma_v^2/(2 sigma_u^2) both
        ## diverge like z^2/2 as sigma_u -> 0 and cancel to catastrophic
        ## precision loss; .log_phi_tilt() does that cancellation in closed
        ## form.  See its comment in matrix_utils.R.
        ##
        ## Guard the DOMAIN, as NGE/NLN/NW already do. Without it the optimizer
        ## probing sigma_u <= 0 evaluates log(x[2]) and emits "NaNs produced" --
        ## 17 times in a single NE fit on a wrongly skewed sample -- burying any
        ## warning that actually matters. This steers the search exactly as
        ## before; it does not bound the ESTIMATE, which for these data can
        ## legitimately sit on the zero boundary (see .wrong_skew_boundary()).
        ## A large FINITE penalty, not .Machine$double.xmax: optim() differences
        ## the objective for its gradient and differencing 1.8e308 overflows to
        ## a non-finite value, aborting the fit with "non-finite
        ## finite-difference value" instead of steering away. NGE, NGB2, NLN,
        ## NW and tHN all use 1e12 for this reason too. (This comment used to
        ## end "NGE still uses xmax and should be changed to match"; NGE was
        ## changed, tHN was the one still using xmax, fixed 2026-09-30.)
        if (!is.finite(x[1]) || !is.finite(x[2]) || x[1] <= 0 || x[2] <= 0) {
          return(1e12)
        }
        z <- -(eps / x[1]) - (x[1] / x[2])
        ## The tilt form has its OWN cancellation, at the other boundary.
        ## .log_phi_tilt(z) returns log Phi(z) + z^2/2. For eps < 0 with
        ## sigma_v -> 0 the argument goes large POSITIVE, so log Phi(z) is ~0
        ## and the returned value is essentially z^2/2 -- and the line that
        ## consumes it then subtracts eps^2/(2 sigma_v^2), which is the same
        ## magnitude. At sigma_v = 1e-8 both are ~5e15, where consecutive
        ## doubles are ~1 apart, so what comes back is rounding noise: measured
        ## on one sample the summed objective read -5188 where the truth is
        ## +4398, i.e. a spuriously EXCELLENT fit, and the optimizer ran
        ## straight at it. This is the sigma_v twin of the sigma_u cancellation
        ## .log_phi_tilt() exists to fix.
        ##
        ## The subtraction is analytic, so there is no need to do it in floating
        ## point: z^2/2 = eps^2/(2 sv^2) + eps/su + sv^2/(2 su^2) identically,
        ## which leaves the 1.1.5 tilt and no large intermediate at all. Used
        ## only where log Phi(z) is flat enough for the identity to be the whole
        ## story; below the switch the tilt form is the accurate one.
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
        ## In logs: the floored CDF difference rounded to 0 above the frontier (A29).
        like <- .log_pnorm_diff(eps / sigv, (eps + theta) / sigv) - log(theta)
      }

      if (model_name == "NGE") {
        ## Normal-generalized exponential: u ~ GE(2, lambda), i.e.
        sigv <- x[1]
        sigu <- x[2]
        ## Finite penalty, not .Machine$double.xmax: optim() differences the
        ## objective for its gradient, and differencing 1.8e308 overflows to a
        ## non-finite value that aborts the fit outright. Measured before the
        ## change: 3 of 45 NGE fits at N = 150 died with "non-finite
        ## finite-difference value", including at sigma_u = 1, sigma_v = 0.3.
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
        sigv <- x[1]; sigu <- x[2]
        nu <- x[3]; psi <- x[4]; tau <- x[5]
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
          sigv <= 0 || sigu <= 0 || (model_name == "NW" && (shp <= 0 || shp > .NW_K_RIDGE))) {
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
        ## -(eps/sigv)^2/2 + z^2/2 is exactly -eps^2/sigma^2; formed as a difference
        ## it cancels catastrophically as sigv -> 0 (gap A34). Last term: gap A26.
        like <- (log(pmax(sigv, .Machine$double.xmin)) - 2 * log(pmax(sigma, .Machine$double.xmin))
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
          pt(-z_s * lamb * sqrt((a + 1) / (z_s^2 + a)), df = a + 1, log.p = TRUE)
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
        ## Both arguments share mu / lam, so as lam -> 0 with mu < 0 each log
        ## Phi reaches O(-1e13) while the difference is O(1) and is lost (issue
        ## #55). Only THERE is the tilt used, which carries aa^2 - bb^2
        ## analytically; the threshold is .log_phi_tilt()'s own switch, and
        ## below it the direct form is accurate to 1e-11. Everywhere else this
        ## stays bit-identical to the pre-#55 expression, which the flat
        ## sigma_v ridge of A59 needs. notes/code_history/sfm.md.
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
        ## Both tilts go through .log_phi_tilt(), as NE/NGE already do: the
        ## sig_v^2/(2 sig_u^2) + eps/sig_u raised by A cancels EXACTLY against
        ## the same terms inside log Phi(aa), leaving -eps^2/(2 sig_v^2). Formed
        ## as two pieces it cancels catastrophically as sig_u -> 0 (issue #28).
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
          x[3] * exp(pmin(pmax(as.numeric(Zsh %*% x[i_sh]),
            -.SFA_CONSTANTS$EXP_CLIP_UPPER / 4),
            .SFA_CONSTANTS$EXP_CLIP_UPPER / 4))
        } else {
          x[3]
        }
        ## `z^2/4 + log D(z)` is taken as ONE quantity, .log_pcf_scaled(): as
        ## two it cancels to exactly 0 near a collapsed scale (gap A49).
        ## Where z < 0, .log_pcf_scaled() is about z^2/2 and the -eps^2 term
        ## about -z^2/2, so near sigma_v's floor their sum is rounding noise
        ## (NG gained 18 spurious units at sigma_v = 1e-7, issue #30). There
        ## the two are combined exactly -- NG: z^2/2 - eps^2/(2 sig_v^2) =
        ## eps/sig_u + sig_v^2/(2 sig_u^2); NNAK: = -mu eps^2/sigma^2 -- and the
        ## remainder log D(z) - z^2/4 comes from .log_pcf_w().
        mu_o <- rep_len(mu, length(eps))
        if (model_name == "NG") {
          z <- eps / sig_v + sig_v / sig_u
          tl <- rep(NA_real_, length(eps))
          ng <- which(z < 0)
          ps <- which(!(z < 0))
          tl[ng] <- eps[ng] / sig_u + sig_v^2 / (2 * sig_u^2) + .log_pcf_w(-mu_o[ng], z[ng])
          tl[ps] <- -1 / 2 * (eps[ps] / sig_v)^2 + .log_pcf_scaled(-mu_o[ps], z[ps])
          like <- ((mu - 1) * log(sig_v) - 1 / 2 * log(2) - 1 / 2 * log(pi) - mu * log(sig_u) + tl)
        }
        if (model_name == "NNAK") {
          sigma <- sqrt(2 * mu * sig_v^2 + sig_u^2)
          z <- (eps * sig_u / sig_v) / sigma
          sigma_o <- rep_len(sigma, length(eps))
          tl <- rep(NA_real_, length(eps))
          ng <- which(z < 0)
          ps <- which(!(z < 0))
          tl[ng] <- -mu_o[ng] * eps[ng]^2 / sigma_o[ng]^2 + .log_pcf_w(-2 * mu_o[ng], z[ng])
          tl[ps] <- -1 / 2 * (eps[ps] / sig_v)^2 + .log_pcf_scaled(-2 * mu_o[ps], z[ps])
          like <- (lgamma(2 * mu) - lgamma(mu) + 1 / 2 * log(2) - 1 / 2 * log(pi) + mu * log(mu)
            + (2 * mu - 1) * log(sig_v) - 2 * mu * log(sigma) + tl)
        }
      }

      ## One guard, not three. The old form tested -Inf, Inf and NaN and missed
      ## NA -- which is exactly what .log_pcf() returns when it cannot evaluate,
      ## so NNAK leaked NA into the sum and optim died with "non-finite value
      ## supplied by optim" on about a fifth of replications at N = 100.
      ## `like[like == -Inf]` is worse than a missed case when NA is present:
      ## the comparison yields NA and the subscript is then NA too.
      ## !is.finite() covers NA, NaN, Inf and -Inf together, and for a `like`
      ## that was already finite everywhere it changes nothing.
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
          power_integral_fn = function(p) .nhn_power_integral(sigma_v_x, sigma_u_x, p)
        ))
      }

      ## Weighted contributions, so per-observation consumers (estfun, and so
      ## every sandwich covariance) see the same weighting the objective did.
      if (!is.null(.wts)) like <- .wts * like
      if (isTRUE(per_obs)) {
        return(like)
      }
      return(-sum(like[is.finite(like)]))
    }

    Start.Time <- start.time()

    ## NHN_Z/NE_Z: an uncentred z leaves a ridge between the delta intercept
    ## and slope that the bounded scaffold does not climb. Seed it from the
    ## unbounded log-scale fit of the same model (notes/code_history/sfm.md).
    if (model_name %in% c("NHN_Z", "NE_Z") && robust == "mle" &&
      !is.numeric(start_val) && is.null(start_from)) {
      .one <- matrix(1, nrow = length(as.numeric(Y)), 1L,
        dimnames = list(NULL, "(Intercept)")
      )
      .hf <- tryCatch(.sfm_het_fit(
        family = if (model_name == "NHN_Z") "halfnormal" else "exponential",
        Y = Y, X = as.matrix(data_i_vars), Zu = .Zz, Zv = .one, Zmu = .one,
        inefdec_n = inefdec_n, z_sigma = .z_sigma, z_link = z_link,
        x_names = x_vars_vec, maxit.nlminb = maxit.nlminb,
        maxit.optim = maxit.optim, optHessian = FALSE, wts = .wts
      ), error = function(e) NULL)
      if (!is.null(.hf)) {
        .p <- unname(.hf$opt$par)
        .nb <- ncol(as.matrix(data_i_vars))
        .cand <- c(.z_sigma(.p[.nb + 1]), .p[seq_len(.nb)], .p[.nb + 1 + seq_len(n_z_vars)])
        .fc <- tryCatch(like.fn(.cand), error = function(e) NA_real_)
        if (length(.cand) == length(start_v) && is.finite(.fc) && .fc < like.fn(start_v)) {
          start_v <- .cand
        }
      }
      if (identical(use.nlminb, "auto")) use.nlminb <- TRUE
      if (identical(use.bobyqa, "auto")) use.bobyqa <- FALSE
    }

    ## Stage 1: nlminb.
    .nlminb_safe <- c("NHN", "NE", "NTN", "NU")
    if (identical(use.nlminb, "auto")) use.nlminb <- model_name %in% .nlminb_safe
    if (identical(use.bobyqa, "auto")) use.bobyqa <- !(model_name %in% .nlminb_safe)

    grad_fn <- if (model_name == "NHN" && robust == "mle") {
      function(p) .grad_nhn(p, Y, data_i_vars, inefdec_n, .wts)
    } else {
      NULL
    }

    ## tHN: multi-start is mandatory, not a refinement.
    thn_starts <- NULL
    if (model_name == "tHN") {
      .thn_try <- function(sv) {
        sv <- pmax(sv, lower_bob + 1e-8)
        o <- tryCatch(suppressWarnings(
          stats::optim(sv, like.fn,
            method = "L-BFGS-B", lower = lower_bob,
            control = list(maxit = 300)
          )
        ), error = function(e) NULL)
        if (is.null(o) || !is.finite(o$value)) NULL else o
      }
      .cand <- list(
        start_v, # OLS/moment start
        replace(start_v, 2:3, c(start_v[2] * 3.0, 4)), # inefficiency-heavy, heavy tail
        replace(start_v, 2:3, c(start_v[2] * 0.25, 25)), # near-normal, light inefficiency
        replace(start_v, 2:3, c(start_v[2] * 8.0, 2.5))
      ) # extreme one-sided
      .fits <- Filter(Negate(is.null), lapply(.cand, .thn_try))
      if (length(.fits)) {
        .obj <- vapply(.fits, function(o) o$value, numeric(1))
        .best <- .fits[[which.min(.obj)]]
        ## distinct optima, to within a tolerance on the objective
        .ndist <- length(unique(round(.obj - min(.obj), 4)))
        thn_starts <- list(
          n_tried = length(.cand), n_converged = length(.fits),
          objectives = -.obj, n_distinct = .ndist,
          best = -min(.obj)
        )
        if (.ndist > 1) {
          warning("sfm(model_name = \"tHN\"): the ", length(.fits), " starting values that ",
            "converged reached ", .ndist, " distinct optima (log-likelihoods ",
            paste(signif(sort(-.obj, decreasing = TRUE), 8), collapse = ", "),
            "). The tHN likelihood is known to be bimodal in nu. The best is ",
            "returned; inspect $thn_starts and consider profiling over a grid ",
            "of fixed nu rather than reporting a single selected value.",
            call. = FALSE
          )
        }
        start_v <- .best$par
      }
    }

    ## Normal-gamma and normal-Nakagami multi-start. NNAK joined in issue #30:
    ## its likelihood has a mode at small shape that its single moment start
    ## (the half-normal point, m = 0.5) does not reach.
    ng_starts <- NULL
    .ne_ref <- NULL
    ## NTN nests NHN at mu = 0, which is INTERIOR here (lower_bob leaves mu
    ## unbounded), so a fit below NHN's maximum is a real failure (issue #55).
    ## Held at mu = 0, NTN's likelihood IS NHN's; polished from NHN's own start
    ## and from splits of the residual variance. notes/code_history/sfm.md.
    .nhn_ref <- NULL
    if (model_name == "NTN" && isFALSE(is.numeric(start_val))) {
      .k2 <- mean((epsilon_hat - mean(epsilon_hat))^2)
      .seeds <- c(list(append(start_v_nhn, 0, after = 2L)), lapply(
        c(0.1, 0.3, 0.5, 0.7, 0.9), function(w) {
          z <- start_v
          z[1:3] <- c(sqrt(w / (1 - w)), sqrt(.k2), 0)
          if (!is.na(beta_0_st)) {
            z[4] <- unname(beta_0_st) + sqrt(w * .k2) * sqrt(2 / pi)
          }
          z
        }
      ))
      .nhn_fits <- lapply(.seeds, function(z) {
        z <- pmax(z, lower_bob + 1e-10)
        tryCatch(
          suppressWarnings(stats::optim(z[-3],
            function(p) like.fn(append(p, 0, after = 2L)),
            method = "L-BFGS-B", lower = lower_bob[-3] + 1e-10,
            control = list(maxit = 500)
          )),
          error = function(e) NULL
        )
      })
      .nhn_fits <- Filter(function(o) !is.null(o) && is.finite(o$value), .nhn_fits)
      if (length(.nhn_fits)) {
        .nh <- .nhn_fits[[which.min(vapply(.nhn_fits, function(o) o$value, numeric(1)))]]
        .nhn_ref <- append(.nh$par, 0, after = 2L)
      }
    }
    if (model_name %in% c("NG", "NNAK", "NW") && isFALSE(is.numeric(start_val))) {
      .cand <- switch(model_name,
        NG = .ng_start_candidates(epsilon_hat, beta_0_st, beta_hat),
        NNAK = .nnak_start_candidates(epsilon_hat, beta_0_st, beta_hat),
        NW = .nw_start_candidates(epsilon_hat, beta_0_st, beta_hat)
      )
      ## NNAK's variance-share candidates are ranked apart from the rest.
      .n_main <- attr(.cand, "n_main")
      .n_main <- if (is.null(.n_main)) length(.cand) else .n_main
      ## The candidates know nothing of the shape block; it starts at zero, not at
      ## whatever pmax() would recycle into it below.
      if (length(i_sh)) .cand <- lapply(.cand, function(z) c(z, rep(0, length(i_sh))))
      .cand <- c(list(start_v), .cand)
      .is_extra <- seq_along(.cand) > 1L + .n_main
      .cand <- lapply(.cand, function(z) pmax(z, lower_bob + 1e-10))
      ## NG nests NE at shape 1 (issue #45). Fit NG's likelihood with the shape
      ## held at 1 -- NE's likelihood -- from a few splits of the residual
      ## variance between u and v; the fit is checked against this point at the
      ## end (below).
      if (model_name == "NG") {
        .k2 <- mean((epsilon_hat - mean(epsilon_hat))^2)
        .ne_fits <- lapply(c(0.1, 0.3, 0.5, 0.7), function(w) {
          z <- start_v
          z[1:3] <- c(sqrt((1 - w) * .k2), sqrt(w * .k2), 1)
          if (!is.na(beta_0_st)) z[4] <- unname(beta_0_st) + z[2]
          z <- pmax(z, lower_bob + 1e-10)
          tryCatch(
            suppressWarnings(stats::optim(z[-3],
              function(p) like.fn(append(p, 1, after = 2L)),
              method = "L-BFGS-B", lower = lower_bob[-3] + 1e-10,
              control = list(maxit = 500)
            )),
            error = function(e) NULL
          )
        })
        .ne_fits <- Filter(function(o) !is.null(o) && is.finite(o$value), .ne_fits)
        if (length(.ne_fits)) {
          .ne <- .ne_fits[[which.min(vapply(.ne_fits, function(o) o$value, numeric(1)))]]
          .ne_ref <- append(.ne$par, 1, after = 2L)
        }
      }
      .obj <- vapply(.cand, function(z) {
        tryCatch(
          {
            v <- like.fn(z)
            if (is.finite(v)) v else Inf
          },
          error = function(e) Inf
        )
      }, numeric(1))
      if (any(is.finite(.obj))) {
        ## Polish the most promising few before choosing: a candidate can start in
        ## the right basin yet score worse than one that starts nearer a corner.
        .top <- function(idx, k) {
          idx <- idx[is.finite(.obj[idx])]
          idx[order(.obj[idx])][seq_len(min(k, length(idx)))]
        }
        .ord <- c(.top(which(!.is_extra), 3L), .top(which(.is_extra), 2L))
        ## NW: polished with k capped at .NW_K_RIDGE (A91).
        .up_ms <- if (model_name == "NW") replace(rep(Inf, length(lower_bob)), 3L, .NW_K_RIDGE) else Inf
        .fits <- Filter(Negate(is.null), lapply(.ord, function(i) {
          tryCatch(
            suppressWarnings(
              stats::optim(pmin(.cand[[i]], .up_ms), like.fn,
                method = "L-BFGS-B",
                lower = lower_bob, upper = .up_ms, control = list(maxit = 200)
              )
            ),
            error = function(e) NULL
          )
        }))
        .fits <- Filter(function(o) is.finite(o$value), .fits)
        if (length(.fits)) {
          .fo <- vapply(.fits, function(o) o$value, numeric(1))
          .best <- .fits[[which.min(.fo)]]
          ng_starts <- list(
            n_tried = length(.cand), n_polished = length(.fits),
            loglik_at_start = -.obj, best = -min(.fo)
          )
          start_v <- .best$par
        }
      }
    }

    ## The start the stages below are handed -- for NG, NNAK and NW, the polished multistart
    ## point -- kept so the fit can be checked against it (gap A25).
    .start_ref <- start_v

    Opt.Nlminb <- opt.nlminb(
      fn = like.fn, start_v = start_v, lower.nlminb = lower_bob,
      gr = grad_fn, maxit.nlminb = maxit.nlminb,
      nlminb.TF = use.nlminb, verbose = verbose
    )
    start_v <- Opt.Nlminb$start_v
    start_feval <- Opt.Nlminb$start_feval

    Opt.Bobyqa <- opt.bobyqa(fn = like.fn, start_v = start_v, lower.bobyqa = lower_bob, maxit.bobyqa = maxit.bobyqa, bob.TF = use.bobyqa, verbose = verbose)
    start_v <- Opt.Bobyqa$start_v
    start_feval <- Opt.Bobyqa$start_feval
    bob1 <- Opt.Bobyqa$bob1

    Lower.Start <- lower.start(start_v, model_name, differ = 1)

    Opt.Psoptim <- opt.psoptim(
      fn = like.fn, start_v, lower.psoptim = Lower.Start$lower1, rand.psoptim = rand.psoptim,
      upper.psoptim = Lower.Start$upper1, maxit.psoptim, psopt.TF = PSopt, rand.order = FALSE, verbose = verbose
    )
    start_v <- Opt.Psoptim$start_v
    start_feval <- Opt.Psoptim$start_feval
    opt00 <- Opt.Psoptim$opt00

    Lower.Start <- lower.start(start_v, model_name, differ = 0.5)
    Opt.Optim <- opt.optim(
      fn = like.fn, start_v = start_v, lower.optim = Lower.Start$lower1,
      upper.optim = Lower.Start$upper1_open, maxit.optim = maxit.optim, opt.TF = optHessian, method = Method, optHessian = TRUE, verbose = verbose
    )
    start_v <- Opt.Optim$start_v
    start_feval <- Opt.Optim$start_feval
    opt <- Opt.Optim$opt

    End.Time <- end.time(Start.Time)

    if (optHessian == FALSE & PSopt == FALSE) {
      ## Exactly one of nlminb and bobyqa runs (use.nlminb and use.bobyqa are
      ## complements), so for the .nlminb_safe models bob1 is NULL and the
      ## stage that ran is nlminb. Its result used to be discarded and `opt`
      ## left NULL, a hard error below (gap A52a).
      opt <- .as_optim(if (!is.null(bob1)) bob1 else Opt.Nlminb$nlm1)
      st_err <- rep(NA, length(opt$par))
    }

    if (optHessian == FALSE & PSopt == TRUE) {
      opt <- opt00
      st_err <- rep(NA, length(opt$par))
    }

    ## NG/NNAK: the stages can end worse than the start they were handed -- on one
    ## sample NG's polished multistart point scored -267.8 and the fit came back
    ## at -443 (gap A25). Never return worse than that start: polish from it too
    ## and keep the better.
    ##
    ## NG nests NE at shape 1 (issue #45), but on some samples every start led
    ## the stages to sigma_u's floor -- the OLS point -- below NE's maximum. So
    ## NG is checked the same way against the shape-1 fit made above. It is a
    ## check at the end rather than another multistart candidate: as a
    ## candidate it changed where the stages went on fits that never fell below
    ## NE, and ended some of them lower than before.
    ## NTN joins on the same terms (issue #55): checked at the end against the
    ## mu = 0 fit, not started from it, for the reason recorded above.
    if (optHessian == TRUE && model_name %in% c("NG", "NNAK", "NTN", "NW")) {
      for (.ref in Filter(Negate(is.null), list(.start_ref, .ne_ref, .nhn_ref))) {
        .ref_val <- tryCatch(like.fn(.ref), error = function(e) NA_real_)
        if (is.finite(.ref_val) && (!is.finite(opt$value) || opt$value > .ref_val + 1e-6)) {
          .lr <- lower.start(.ref, model_name, differ = 0.5)
          .or <- opt.optim(
            fn = like.fn, start_v = .ref, lower.optim = .lr$lower1,
            upper.optim = .lr$upper1_open, maxit.optim = maxit.optim, opt.TF = optHessian,
            method = Method, optHessian = TRUE, verbose = verbose
          )
          if (is.finite(.or$opt$value) && (!is.finite(opt$value) || .or$opt$value < opt$value)) {
            opt <- .or$opt
            start_v <- .or$start_v
            start_feval <- .or$start_feval
          }
        }
      }
    }

    ## NR's supremum is often the sigma_v -> 0 corner while the fit stops
    ## inside; adopt the corner only if it is genuinely higher (A27).
    ## NTN is the same corner reached as lambda -> Inf, by a ladder (A59).
    ## An adopted corner's stored Hessian belongs to the old point.
    .corner_adopted <- FALSE
    if (model_name %in% c("NR", "NTN") && robust == "mle" && is.finite(opt$value)) {
      .nc <- if (model_name == "NR") {
        .nr_corner_probe(like.fn, opt$par, as.matrix(data_i_vars), Y, inefdec_n)
      } else {
        .ntn_lambda_ladder(like.fn, opt$par, X = as.matrix(data_i_vars), Y = Y,
          inefdec_n = inefdec_n)
      }
      ## NR's probe is at the corner by construction; NTN's ladder may not be.
      .at_corner <- !is.null(.nc) && (model_name == "NR" ||
        .sigma_v_corner(.nc$par[2] / sqrt(1 + .nc$par[1]^2), .nc$par[2]))
      if (.at_corner && .nc$value < opt$value - 1e-4) {
        opt$par <- .nc$par
        opt$value <- .nc$value
        opt$hessian <- matrix(0, length(opt$par), length(opt$par))
        .corner_adopted <- TRUE
      }
    }

    ## optim() can stop with code 0 short of a maximum on a flat ridge (A62).
    stationarity <- NULL
    if (optHessian == TRUE && robust == "mle" && !is.null(opt$hessian) &&
      all(is.finite(opt$hessian)) && !.corner_adopted) {
      .sp <- .stationarity_polish(like.fn, opt, lower_bob)
      opt <- .sp$opt
      stationarity <- .sp$info
    }

    ## A Hessian that cannot be inverted. A coordinate within optim()'s
    ## differencing step of its bound was differenced across the domain
    ## penalty: no SE for it, the rest conditional on it (A56).
    .se_bound <- rep(FALSE, length(opt$par))
    if (optHessian == TRUE) {
      st_err <- if (isTRUE(as.numeric(sum(colMeans(opt$hessian))) == 0)) {
        rep(NA, length(opt$par))
      } else {
        .se_bound <- .hessian_stencil_at_bound(opt$par, lower_bob)
        .free <- which(!.se_bound)
        se <- rep(NA_real_, length(opt$par))
        vc <- tryCatch(suppressWarnings(solve(opt$hessian[.free, .free, drop = FALSE])),
          error = function(e) NULL)
        if (!is.null(vc)) se[.free] <- suppressWarnings(.sfa_se_from_var(diag(vc)))
        se
      }
    }

    ## Robust divergence estimation (MLqE/Psi/MDPD): the naive Hessian-inverse
    ## SE above assumes the information-matrix equality.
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
          power_integral_fn = function(p) .nhn_power_integral(sigma_v_p, sigma_u_p, p)
        )
      }
      st_err <- if (optHessian == TRUE && !is.null(opt$hessian)) {
        .sandwich_se_nhn(opt$par, opt$hessian, per_obs_fn)
      } else {
        rep(NA, length(opt$par))
      }
    }

    ## `T`/`F` are ordinary variables and can be reassigned by user code, so
    ## the literals TRUE/FALSE are used throughout.
    t_val <- tryCatch(opt$par / st_err, error = function(e) rep(NA_real_, ncol(out)))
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
      inner <- (lamb * eps_hat) / sig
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
      mu.star <- (sigv2 * mu - sigu2 * (eps_hat)) / sig2
      sig.star <- sig_u * sig_v / sqrt(sig2)

      med_u_hat <- exp(-mu.star + sig.star * qnorm(0.5 * pnorm(mu.star / sig.star)))
      med_u_hat <- pmax(med_u_hat, 0)
      med_u_hat <- pmin(med_u_hat, 1)
      u_post <- list(mu_star = mu.star, sigma_star = rep_len(sig.star, length(mu.star)))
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
      u_post <- list(mu_star = mu_star, sigma_star = rep_len(sig_v, length(mu_star)))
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
      u_post <- list(mu_star = mu_star, sigma_star = rep_len(sig_star, length(mu_star)))

      ## sigma_v on its boundary: lambda -> Inf is the supremum, so the fit is
      ## right but flat and has no standard errors. notes/code_history/sfm.md.
      ntn_sigma_v_at_bound <- isTRUE(sig_v / sqrt(sig_u^2 + sig_v^2) < 1e-3)
      if (ntn_sigma_v_at_bound) {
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
      exp_u_hat <- pmin(pmax(exp(-mu_star + 0.5 * sig_v^2 + log_num - log_den), 0), 1)
      u_hat <- pmax(mu_star + sig_v * (dnorm(a_lo) - dnorm(a_hi)) / exp(log_den), 0)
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
      ## at infinity: past nu of roughly a few hundred the density has stopped
      ## moving (the error against the limit falls like 1/nu, and is 2e-4 at
      ## nu = 1e6). A large fitted nu is therefore a statement about the FAMILY
      ## -- "generalized gamma, no heavy tail detected" -- and not an estimate
      ## of a number. Say so, as model_name = "tHN" already does for its own nu.
      .nu_hat <- opt$par[3]
      if (is.finite(.nu_hat) && .nu_hat > 200) {
        warning("sfm(model_name = \"NGB2\"): nu converged to ", signif(.nu_hat, 4),
          ", where the GB2 is numerically indistinguishable from its ",
          "generalized-gamma limit. The likelihood is flat in nu there, so ",
          "report this as \"generalized gamma; no heavy tail detected\" rather ",
          "than as an estimate of nu, and read its standard error as ",
          "meaningless. psi and tau, which is where the generalized gamma ",
          "still has shape, are unaffected. See ?sfm.",
          call. = FALSE
        )
      }
    }

    if (model_name == "NGB2") {
      ## Bayes rule over the same quadrature nodes the likelihood used.
      beta <- opt$par[-c(1:5)]
      eps_hat <- inefdec_n * (Y - rowSums(t(t(data_i_vars) * beta)))
      .eff <- .gb2_eff(eps_hat, opt$par[1], opt$par[2], opt$par[3],
        opt$par[4], opt$par[5])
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
      ## E[u | e]: the posterior is proportional to u phi((u + s z)/s) on u > 0,
      ## so E[u | e] = s (-z + Phi(-z) / G(z)), G(z) = phi(z) - z Phi(-z) as in
      ## .log_nr_g(). Stored so that sfma() and efficiency(type = "jlms") need
      ## not substitute -log(exp_u_hat), which is not E[u | e] (A104).
      u_hat <- pmax(s * (-z + exp(stats::pnorm(-z, log.p = TRUE) - .log_nr_g(z))), 0)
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
        warning("sfm(model_name = \"tHN\"): sigma_u collapsed to the boundary (",
          signif(sig_u, 3), "), so the fit reports essentially no inefficiency ",
          "(mean predicted efficiency ", signif(mean(exp_u_hat, na.rm = TRUE), 4),
          "). This is a known property of the Student-t--half-normal model, not ",
          "necessarily a numerical failure: heavy-tailed noise can absorb the ",
          "entire one-sided component. Inspect $thn_sigma_u_at_bound and treat ",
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
      s_star <- sqrt(pmax((a + eps_hat^2 / om2) * sig_v^2 * sig_u^2 / (om2 * (a + 1)), .Machine$double.xmin))
      ## E[u|e] has an exact closed form -- it is the mean of a t_(a+1)
      ## truncated to [c, Inf) with c = -mu*/s*, i.e.
      nu_t <- a + 1
      c_trunc <- -mu_star / s_star
      u_hat <- pmax(mu_star + s_star * ((nu_t + c_trunc^2) / (nu_t - 1)) *
        dt(c_trunc, df = nu_t) /
        pmax(pt(c_trunc, df = nu_t, lower.tail = FALSE), .Machine$double.xmin), 0)

      ## The exp(-u) moments have no closed form, so integrate them on the
      ## probability scale over shared quadrature nodes.
      gl <- .gauss_legendre_01(256L)
      F0 <- pt(c_trunc, df = nu_t)
      P <- outer(F0, gl$nodes, function(f, p) f + p * (1 - f))
      Zq <- pmax(mu_star + s_star * qt(P, df = nu_t), 0)
      W <- matrix(gl$weights, nrow = length(mu_star), ncol = length(gl$weights), byrow = TRUE)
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
      sig_u <- .z_sigma((as.matrix(as.matrix(data.frame(subset(data, select = z_vars))))) %*% delta)
      lamb <- sig_u / sig_v
      sig <- sqrt(sig_u^2 + sig_v^2)
      eps_hat <- inefdec_n * (Y - rowSums(t(t(data_i_vars) * beta)))
      sig_star <- (sig_u * sig_v) / sig
      inner <- (lamb * eps_hat) / sig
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
      u_post <- list(mu_star = mu_star, sigma_star = rep_len(sig_v, length(mu_star)))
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
      ## Same cancellation as the likelihood above (issue #28); r1 != r2, so
      ## the blowup does NOT cancel between lt1 and lt2 in d. The shared
      ## -eps_hat^2/(2 sig_v^2) is dropped rather than carried: only d = lt2 -
      ## lt1 is used below, and adding a large common term to both only to
      ## subtract it again costs real digits -- measured, at eps_hat/sig_v =
      ## 1e6 it loses 5 significant figures of d.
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
      ## Same stable helper the likelihood uses; the series form here also
      ## carried a stray trailing comma inside log(). The ratio
      ## exp((z + a)^2 / 4) D(z + a) / (exp(z^2 / 4) D(z)) is formed in logs
      ## through .log_pcf_scaled(): as written before it overflowed to
      ## Inf / Inf = NaN once z passed about 53 (gap A49).
      beta <- opt$par[3L + seq_len(n_x_vars)]
      sig_v <- opt$par[1]
      sig_u <- opt$par[2]
      mu <- opt$par[3]
      if (length(i_sh)) {
        mu <- mu * exp(pmin(pmax(as.numeric(Zsh %*% opt$par[i_sh]),
          -.SFA_CONSTANTS$EXP_CLIP_UPPER / 4),
          .SFA_CONSTANTS$EXP_CLIP_UPPER / 4))
      }
      eps_hat <- inefdec_n * (Y - rowSums(t(t(data_i_vars) * beta)))
      if (model_name == "NG") {
        z <- eps_hat / sig_v + sig_v / sig_u
        exp_u_hat <- exp(.log_pcf_scaled_ratio(-mu, z, sig_v))
      }
      if (model_name == "NNAK") {
        sigma <- sqrt(2 * mu * sig_v^2 + sig_u^2)
        z <- (eps_hat * sig_u / sig_v) / sigma
        exp_u_hat <- exp(.log_pcf_scaled_ratio(-2 * mu, z, sig_v * sig_u / sigma))
      }
      exp_u_hat <- pmax(exp_u_hat, 0)
      exp_u_hat <- pmin(exp_u_hat, 1)
    }

    ## NHN_Z/NE_Z/NR: sigma_v on its bound is the deterministic-frontier corner,
    ## where a polished Hessian still inverts to meaningless SEs (A63, A27).
    sigma_v_at_bound <- NA
    if (model_name %in% c("NHN_Z", "NE_Z", "NR")) {
      .su <- if (model_name == "NR") opt$par[2] else {
        .z_sigma(as.matrix(data.frame(subset(data, select = z_vars))) %*%
          opt$par[(n_x_vars + 2):(n_x_vars + n_z_vars + 1)])
      }
      sigma_v_at_bound <- .sigma_v_corner(opt$par[1], stats::median(.su))
      if (sigma_v_at_bound) {
        out[2:3, ] <- NA_real_
        .warn_sigma_v_corner(model_name, opt$par[1])
      }
    }

    if (model_name %in% c("NHN")) {
      robust_c_report <- if (robust == "mle") {
        NA_real_
      } else {
        switch(robust,
          mlqe = c_mlqe,
          psi = eta,
          mdpd = alpha
        )
      }
      results <- list(
        t(out), c(opt), End.Time, start_v, model_name, formula, exp_u_hat, med_u_hat,
        out["par", ], out["st_err", ], out["t-val", ], call, robust, robust_c_report
      )
      class(results) <- "sfareg"
      names(results) <- c(
        "out", "opt", "total_time", "start_v", "model_name", "formula", "exp_u_hat", "med_u_hat",
        "coefficients", "std.errors", "t.values", "call", "robust", "robust_c"
      )
      results$inefdec <- isTRUE(inefdec)
    }

    if (model_name %in% c("NHN_Z", "NR", "NNAK")) {
      results <- list(
        t(out), c(opt), End.Time, start_v, model_name, formula, exp_u_hat,
        out["par", ], out["st_err", ], out["t-val", ], call
      )
      class(results) <- "sfareg"
      names(results) <- c(
        "out", "opt", "total_time", "start_v", "model_name", "formula", "exp_u_hat",
        "coefficients", "std.errors", "t.values", "call"
      )
      results$inefdec <- isTRUE(inefdec)
      ## Appended, not rebuilt: NR alone of the three has a closed-form E[u | e] (A104).
      if (model_name == "NR") results$u_hat <- u_hat
    }

    ## NG additionally reports its starting-value search, which is what decides
    ## whether the fit lands at the optimum or in the sigma_u = 0 corner.
    if (model_name == "NG") {
      results <- list(
        t(out), c(opt), End.Time, start_v, model_name, formula, exp_u_hat, ng_starts,
        out["par", ], out["st_err", ], out["t-val", ], call
      )
      class(results) <- "sfareg"
      names(results) <- c(
        "out", "opt", "total_time", "start_v", "model_name", "formula", "exp_u_hat", "ng_starts",
        "coefficients", "std.errors", "t.values", "call"
      )
      results$inefdec <- isTRUE(inefdec)
    }

    ## NE/NTN additionally return u_hat (the JLMS E[u|e] point predictor)
    ## alongside exp_u_hat.
    if (model_name %in% c("NE", "NE_Z", "NTN", "NU", "NGE", "NLN", "NW", "TSL", "NGB2")) {
      results <- list(
        t(out), c(opt), End.Time, start_v, model_name, formula, exp_u_hat, u_hat,
        out["par", ], out["st_err", ], out["t-val", ], call
      )
      class(results) <- "sfareg"
      names(results) <- c(
        "out", "opt", "total_time", "start_v", "model_name", "formula", "exp_u_hat", "u_hat",
        "coefficients", "std.errors", "t.values", "call"
      )
      results$inefdec <- isTRUE(inefdec)
    }

    ## NTN additionally reports its sigma_v boundary flag. APPENDED rather than
    ## rebuilt: NTN shares the results block above with seven other models, and
    ## re-listing twelve values against twelve names to add one field is how a
    ## name/value misalignment gets introduced. $ntn_sigma_v_at_bound is always
    ## present for NTN and always logical, so a caller can test it without
    ## checking for its existence.
    if (model_name == "NTN") {
      results$ntn_sigma_v_at_bound <- ntn_sigma_v_at_bound
    }

    ## NLN and NW record how u was integrated out, which simulation_se() reads.
    if (model_name %in% c("NLN", "NW")) {
      results$integration <- integration
    }
    ## NW at its shape cap is on the no-maximum ridge (A91).
    if (model_name == "NW") {
      .k_hat <- unname(opt$par[3L])
      results$nw_on_ridge <- isTRUE(is.finite(.k_hat) && .k_hat > 0.99 * .NW_K_RIDGE)
      if (results$nw_on_ridge) {
        warning("sfm(model_name = \"NW\"): the Weibull shape k = ",
          signif(.k_hat, 4), " is at its upper limit of ", .NW_K_RIDGE, ". The ",
          "likelihood is still rising along a ridge where u is nearly constant ",
          "and the intercept absorbs it, so it has no finite maximum, and ",
          "sigma_u, the intercept and the efficiency scores are not identified. ",
          "Consider sfm(model_name = \"NHN\") or another inefficiency distribution.",
          call. = FALSE
        )
      }
    }

    ## tHN additionally reports the boundary flag and the multi-start diagnostic.
    if (model_name == "tHN") {
      results <- list(
        t(out), c(opt), End.Time, start_v, model_name, formula, exp_u_hat, u_hat,
        thn_sigma_u_at_bound, thn_nu_unidentified, thn_starts,
        out["par", ], out["st_err", ], out["t-val", ], call
      )
      class(results) <- "sfareg"
      names(results) <- c(
        "out", "opt", "total_time", "start_v", "model_name", "formula", "exp_u_hat", "u_hat",
        "thn_sigma_u_at_bound", "thn_nu_unidentified", "thn_starts",
        "coefficients", "std.errors", "t.values", "call"
      )
      results$inefdec <- isTRUE(inefdec)
    }

    ## THT additionally reports sd_exp_u_hat, the standard deviation of
    ## exp(-u) given the residual (Tancredi 2002, section 2.2).
    if (model_name == "THT") {
      results <- list(
        t(out), c(opt), End.Time, start_v, model_name, formula, exp_u_hat, u_hat, sd_exp_u_hat,
        out["par", ], out["st_err", ], out["t-val", ], call
      )
      class(results) <- "sfareg"
      names(results) <- c(
        "out", "opt", "total_time", "start_v", "model_name", "formula", "exp_u_hat", "u_hat", "sd_exp_u_hat",
        "coefficients", "std.errors", "t.values", "call"
      )
      results$inefdec <- isTRUE(inefdec)
    }

    ## Fallback for a model with no efficiency predictor (none at present).
    if (!(model_name %in% c("NHN", "NHN_Z", "NR", "NG", "NNAK", "NE", "NE_Z", "NTN", "NU", "NGE", "NLN", "NW", "THT", "tHN", "TSL", "NGB2"))) {
      results <- list(
        t(out), c(opt), End.Time, start_v, model_name, formula,
        out["par", ], out["st_err", ], out["t-val", ], call
      )
      class(results) <- "sfareg"
      names(results) <- c(
        "out", "opt", "total_time", "start_v", "model_name", "formula",
        "coefficients", "std.errors", "t.values", "call"
      )
      results$inefdec <- isTRUE(inefdec)
    }

    ## Rows actually used, which is not the row count of the supplied `data`
    ## once data_proc2() has dropped incomplete cases; nobs() feeds BIC().
    results$nobs <- length(as.numeric(Y))

    ## Optionally retain the objective, so sfa_diagnostics() can profile the
    ## likelihood and difference it for a gradient after the fact.
    if (isTRUE(keep_objective) && exists("like.fn", inherits = FALSE)) {
      results$objective <- like.fn
    }

    ## Appended here rather than threaded through each per-model list,
    ## which are built positionally and renamed separately.
    if (!is.null(u_post)) {
      results$u_posterior <- u_post
    }

    ## A one-sided scale on the zero boundary under wrong skew is the CORRECT
    ## MLE, not a failure, but the MLE path used to report it silently -- the
    ## user saw only a barrage of "NaNs produced" from the optimizer. The COLS
    ## path has warned about this since 1.1.x; this is the same message for the
    ## likelihood path. See .wrong_skew_boundary() in matrix_utils.R.
    pv <- out["par", ]
    scale_nm <- intersect(c("sigu", "lambda"), names(pv))
    ## The skew diagnostic is about the OLS residuals, exactly as the COLS path
    ## uses -- taking them from lm() avoids depending on how the fitted
    ## coefficient vector happens to be named for each model.
    ols_resid <- tryCatch(
      as.numeric(inefdec_n * stats::lm.fit(as.matrix(data_i_vars), as.numeric(Y))$residuals),
      error = function(e) NULL
    )
    ## Kept so skewness_test() works on the residuals the fit actually saw,
    ## rather than re-deriving them from the recorded call -- which is exactly
    ## the fragility that made nobs() wrong.
    if (!is.null(ols_resid)) results$ols_residuals <- ols_resid
    if (length(scale_nm) && !is.null(ols_resid)) {
      ref <- if (identical(scale_nm[1], "lambda")) 1 else stats::sd(ols_resid)
      ws <- .wrong_skew_boundary(ols_resid, unname(pv[[scale_nm[1]]]), ref, model_name)
      results$wrong_skew <- ws$wrong_skew
      results$sigma_u_at_bound <- ws$at_bound
      results$residual_m3 <- ws$m3
      if (isTRUE(ws$wrong_skew) && isTRUE(ws$at_bound)) {
        .warn_wrong_skew_boundary(ws, model_name, scale_nm[1], cost = inefdec_n < 0)
      } else if (isFALSE(ws$wrong_skew) && isTRUE(ws$at_bound) &&
        !identical(model_name, "tHN")) {
        ## Correct skew means the boundary should NOT be the answer, so this
        ## is the suspect case. tHN excluded; notes/code_history/sfm.md (A60).
        .warn_boundary_correct_skew(ws, model_name, scale_nm[1],
          conv = tryCatch(as.integer(results$opt$convergence),
            error = function(e) NA_integer_
          ),
          cost = inefdec_n < 0
        )
      }
    }

    ## Appended after every results block, so no rebuild can drop it.
    if (model_name %in% c("NHN_Z", "NE_Z", "NR")) {
      results$sigma_v_at_bound <- sigma_v_at_bound
    }

    ## Still not a maximum after the A62 polish, and no boundary flag explains it.
    .st <- stationarity
    if (!is.null(.st)) results$stationarity <- .st
    if (!is.null(.st) && is.finite(.st$decrement) && abs(.st$decrement) > 1e-4 &&
      !(isTRUE(.st$polished) && isTRUE(abs(.st$decrement_after) <= 1e-4)) &&
      !isTRUE(results$sigma_u_at_bound) && !isTRUE(results$ntn_sigma_v_at_bound) &&
      !isTRUE(results$sigma_v_at_bound) && !isTRUE(results$thn_sigma_u_at_bound)) {
      .now <- if (isTRUE(.st$polished)) .st$decrement_after else .st$decrement
      ## A NEGATIVE decrement is not a gain: it says the reduced Hessian is
      ## indefinite, which is a stronger statement and gets its own wording.
      .dtxt <- if (is.finite(.now) && .now < 0) {
        paste0("the Hessian over the coordinates clear of a bound is not ",
          "positive definite there (Newton decrement ", signif(.now, 3),
          "), so the point is a saddle rather than a maximum")
      } else {
        paste0("a Newton step from the returned point still predicts a gain of ",
          signif(abs(.now), 3))
      }
      .btxt <- if (isTRUE(.st$n_at_bound > 0)) {
        paste0(" ", .st$n_at_bound, " parameter(s) sit on a lower bound and ",
          "were judged by the sign of a one-sided slope instead",
          if (isFALSE(.st$bound_ok)) ", which the fit fails" else "", ".")
      } else {
        ""
      }
      warning("sfm(model_name = \"", model_name, "\"): the optimizer stopped at a ",
        "point that is not a maximum. ", if (isTRUE(.st$polished)) paste0(
          "A polish gained ", signif(.st$gain, 3), " in log-likelihood but did ",
          "not reach one") else "A polish from it did not improve it",
        "; ", .dtxt, ". The estimates and standard errors are not ",
        "those of an MLE.", .btxt, " Refit ",
        "from other starting values via `start_val`, and inspect $stationarity.",
        call. = FALSE
      )
    }

    ## A standard error lost with no boundary flag to explain it (A75, as A65).
    if (optHessian == TRUE &&
      !isTRUE(results$sigma_u_at_bound) && !isTRUE(results$ntn_sigma_v_at_bound) &&
      !isTRUE(results$sigma_v_at_bound) && !isTRUE(results$thn_sigma_u_at_bound) &&
      !.corner_adopted) {
      .se_chk <- out["st_err", ]
      .se_chk[.se_bound] <- 0
      .sm <- .se_missing_report(.se_chk, colnames(out), opt$hessian,
        paste0("sfm(model_name = \"", model_name, "\"): ")
      )
      if (!is.null(.sm)) {
        warning(.sm$message, call. = FALSE)
        results$se_unresolved <- .sm
      }
    }
    if (optHessian == TRUE && robust == "mle" && any(.se_bound) && !.corner_adopted &&
      !isTRUE(results$sigma_v_at_bound) && !isTRUE(results$ntn_sigma_v_at_bound)) {
      results$se_at_bound <- colnames(out)[.se_bound]
      warning("sfm(model_name = \"", model_name, "\"): ",
        paste(results$se_at_bound, collapse = ", "), " lies on its lower bound, ",
        "so it has no standard error. The other standard errors are conditional ",
        "on it. Inspect $se_at_bound.", call. = FALSE)
    }

    ## The variance-determinant block, kept so marginal_effects() can report d
    ## E[u]/d z and d Var[u]/d z without re-deriving the design matrix from.
    if (model_name %in% c("NHN_Z", "NE_Z") && isTRUE(n_z_vars > 0)) {
      Zm <- tryCatch(as.matrix(data.frame(subset(data, select = z_vars))),
                     error = function(e) NULL)
      dl <- tryCatch(opt$par[(n_x_vars + 2):length(opt$par)], error = function(e) NULL)
      if (!is.null(Zm) && !is.null(dl) && ncol(Zm) == length(dl)) {
        names(dl) <- colnames(Zm)
        results$z_spec <- list(
          Z = Zm, delta = dl,
          ## Whichever scale this fit actually used, so marginal_effects()
          ## differentiates the right function.
          link = z_link,
          family = if (model_name == "NHN_Z") "halfnormal" else "exponential"
        )
      }
    }
    return(.sfa_keep_data(results, data_supplied))
  } else {
    stop(paste0(
      "model_name '", model_name, "' is a recognized choice for sfm() but has no implementation branch. ",
      "Valid choices are: \"NHN\", \"NHN_Z\", \"NE\", \"NE_Z\", \"NR\", \"THT\", \"NTN\", \"NG\", \"NNAK\", \"NU\", \"NGE\", \"NLN\", \"NW\", \"tHN\", \"TSL\"."
    ), call. = FALSE)
  }
}
