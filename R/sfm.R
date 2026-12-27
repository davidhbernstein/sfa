sfm <- function(formula,
                model_name = c(
                  "NHN", "NHN_Z", "NE", "NE_Z", "NR", "THT", "NTN", "NG",
                  "NNAK",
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
                corner = c("collapsed", "always"),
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
  corner <- match.arg(corner)
  ## Defaults reproduce the previous behaviour exactly.
  z_link <- match.arg(z_link)
  .z_sigma <- if (identical(
    z_link,
    "sd"
  )) {
    function(eta) exp(eta)
  } else {
    function(eta) sqrt(exp(eta))
  }

  ## Heteroskedastic noise (vhet) and heteroskedastic pre-truncation mean.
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

  ## OBSERVATION WEIGHTS (H6).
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
  het_on <- !is.null(vhet) || !is.null(uhet) || !is.null(muhet) ||
    !is.null(scaling)
  ## The heteroskedastic fitter has its own parameter layout, which no fitted
  ## model's names map onto; `start_val` is taken there by position.
  if (het_on && !is.null(start_from)) {
    stop("sfm(): `start_from` cannot be combined with `vhet`, `uhet`, `muhet` ",
      "or `scaling`. Only the frontier coefficients could be matched by ",
      "name; the variance blocks are on a log scale and have no counterpart ",
      "in a homoskedastic fit. Supply `start_val` instead, in the order of ",
      "the fit's coefficients (frontier first, so the frontier of an earlier ",
      "fit can go there).",
      call. = FALSE
    )
  }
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
  if (identical(corner, "always")) {
    ## The models .sv_corner_layout() can walk, then the two that always check
    ## their own corner.
    .corner_models <- c(
      "NHN", "NE", "NU", "NGE", "TSL", "tHN", "THT", "NHN_Z", "NE_Z",
      "NR", "NTN"
    )
    .corner_why <- if (het_on) {
      paste0(
        "heteroskedastic fits (`vhet`, `uhet`, `muhet`, `scaling`), which ",
        "are fitted by a separate routine that has no sigma_v walk"
      )
    } else if (estimator != "mle") {
      paste0("estimator = \"", estimator, "\", which is not maximum likelihood")
    } else if (robust != "mle") {
      paste0("robust = \"", robust, "\", whose objective is not the likelihood")
    } else if (!(model_name %in% .corner_models)) {
      paste0(
        "model_name = \"", model_name, "\". It covers ",
        paste0("\"", .corner_models, "\"", collapse = ", ")
      )
    }
    if (!is.null(.corner_why)) {
      stop("sfm(): corner = \"always\" is not available for ", .corner_why,
        ". Use the default corner = \"collapsed\".",
        call. = FALSE
      )
    }
  }
  if (het_on) {
    .het_ok <- c("NHN", "NHN_Z", "NE", "NE_Z", "NTN")
    if (!(model_name %in% .het_ok)) {
      stop("sfm(): `vhet`/`muhet` are implemented for model_name ",
        paste(dQuote(.het_ok), collapse = ", "), ", not ", dQuote(model_name),
        ". ",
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
          paste0(
            "The moment constraints of Zhao and Parmeter (2022) are ",
            "written for homoskedastic scale parameters and have no ",
            "heteroskedastic form."
          )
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
      NHN = ,
      NHN_Z = "halfnormal",
      NE = ,
      NE_Z = "exponential",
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
  if (!is.logical(antithetics) || length(antithetics) != 1L ||
    is.na(antithetics)) {
    stop("`antithetics` must be TRUE or FALSE.", call. = FALSE)
  }

  ## "mols" and "cols" select the same estimator, and the literature's name
  ## for it is MOLS.
  estimator <- if (estimator == "mols") "cols" else estimator
  ## "acols" runs the same corrected-OLS scaffold on a different pair of
  ## moment conditions, so it shares the branch and differs only in `moment`.
  cols_moment <- if (estimator == "acols") "absolute" else "third"

  ## Carree's binomial is a MOMENT model, not a likelihood one.
  if (identical(model_name, "NB") && estimator != "cols") {
    stop("sfm(model_name = \"NB\"): the binomial inefficiency of Carree ",
      "(2002) ",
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
    stop("robust = '", robust, "' is currently only implemented for ",
      "model_name = ",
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
  x_vars_vec <- DR1$x_vars_vec
  n_x_vars <- DR1$n_x_vars
  # The likelihood closure reads these when no branch reassigns them.
  x_x_vec <- DR1$x_x_vec # nolint: object_usage_linter.
  fancy_vars <- DR1$fancy_vars
  fancy_vars_z <- DR1$fancy_vars_z
  n_z_vars <- DR1$n_z_vars
  N <- DR1$N
  data_z <- DR1$data_z
  if (length(unlist(form_parts)) > 3) {
    n_z_vars <- DR1$n_z_vars
    z_vars <- DR1$z_vars
    z_z_vec <- DR1$z_z_vec # nolint: object_usage_linter.
  }

  ## `uhet` without a pipe leaves the formula with no z block; the het path
  ## builds its own starts, so take the generic ones from the base model.
  start_model <- if (is.na(n_z_vars[1]) && model_name %in% c("NHN_Z", "NE_Z")) {
    sub("_Z$", "", model_name)
  } else {
    model_name
  }
  starts_cs <- start_cs(formula_x, data_orig, x_vars_vec, intercept,
    start_model,
    n_x_vars, start_val, n_z_vars, z_vars,
    inefdec_n = inefdec_n
  )

  beta_0_st <- starts_cs$beta_0_st
  beta_hat <- starts_cs$beta_hat
  epsilon_hat <- starts_cs$epsilon_hat
  lower_bob <- starts_cs$lower_bob
  mu <- starts_cs$mu
  out <- starts_cs$out
  sigma <- starts_cs$sigma
  start_v <- starts_cs$start_v
  ## A supplied start of the wrong length used to fail deep inside the
  ## likelihood with an unrelated message. The het and shapehet paths check
  ## their own lengths below.
  if (!het_on && is.null(shapehet) && identical(estimator, "mle") &&
    isTRUE(is.numeric(start_val)) && length(start_val) != ncol(out)) {
    stop("sfm(): `start_val` has length ", length(start_val), ", but this ",
      "fit has ", ncol(out), " parameters: ",
      paste(colnames(out), collapse = ", "), ".",
      call. = FALSE
    )
  }
  ## Seed from a simpler fitted model, matched by parameter name.
  if (!is.null(start_from)) {
    start_v <- .start_from(start_v, out, start_from, model_name)
  }
  ## NHN_Z/NE_Z: moment starts for the scales, on the link the likelihood
  ## uses, as .sfm_het_fit() does (see notes/code_history/sfm.md, NHN_Z start).
  if (start_model %in% c("NHN_Z", "NE_Z") && !is.numeric(start_val) &&
    is.null(start_from)) {
    .mom <- .het_start_moments(
      inefdec_n * as.numeric(epsilon_hat),
      if (model_name == "NHN_Z") "halfnormal" else "exponential"
    )
    .iz <- length(start_v) - n_z_vars + seq_len(n_z_vars)
    .jz <- match("(Intercept)", z_vars, nomatch = 1L)
    start_v[1] <- .mom$sigma_v
    start_v[.iz] <- 0
    start_v[.iz[.jz]] <- if (identical(
      z_link,
      "sd"
    )) {
      log(.mom$sigma_u)
    } else {
      log(.mom$sigma_u^2)
    }
    if (!is.na(beta_0_st)) start_v[2] <- start_v[2] + inefdec_n * .mom$E_u
  }

  ## The shape block is APPENDED, after the frontier coefficients, so the
  ## existing index arithmetic (betas at 4:(k+3)) is untouched. .lower_start()
  ## already handles any tail beyond the first three parameters.
  Zsh <- NULL
  i_sh <- integer(0)
  if (!is.null(shapehet)) {
    ## On the rows the frontier keeps, or the shape block and the residuals
    ## would be of different lengths.
    Zsh <- .het_design(
      shapehet, data[rownames(data_x), , drop = FALSE],
      "shapehet"
    )
    Zsh <- Zsh[, setdiff(colnames(Zsh), "(Intercept)"), drop = FALSE]
    if (!ncol(Zsh)) {
      stop("sfm(): `shapehet` must contain at least one covariate besides an ",
        "intercept; a constant factor on the shape is already the shape.",
        call. = FALSE
      )
    }
    n_sh <- ncol(Zsh)
    i_sh <- ncol(out) + seq_len(n_sh)
    if (isTRUE(is.numeric(start_val))) {
      ## A supplied start covers the shape block too.
      if (length(start_val) != ncol(out) + n_sh) {
        stop("sfm(): `start_val` has length ", length(start_val), ", but this ",
          "fit has ", ncol(out) + n_sh, " parameters: ",
          paste(c(colnames(out), paste0("shape.", colnames(Zsh))),
            collapse = ", "
          ),
          ".",
          call. = FALSE
        )
      }
    } else {
      start_v <- c(start_v, rep(0, n_sh))
    }
    lower_bob <- c(lower_bob, rep(-Inf, n_sh))
    out <- cbind(out, matrix(0, nrow = nrow(out), ncol = n_sh))
    colnames(out)[i_sh] <- paste0("shape.", colnames(Zsh))
  }
  start_v_nhn <- starts_cs$start_v_nhn

  DR2 <- data_proc2(data, data_x, fancy_vars, fancy_vars_z, data_z, y_var,
    x_vars_vec,
    halton_num = NA, individual = NA, N, model_name, rand.gtre = NULL
  )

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
      ## Subsetting drops "assign" and "contrasts", which marginal_effects()
      ## needs to switch a factor's dummies as a group; carry them over.
      .keep_s <- colnames(Zs) != "(Intercept)"
      .asg_s <- attr(Zs, "assign")
      .ctr_s <- attr(Zs, "contrasts")
      Zs <- Zs[, .keep_s, drop = FALSE]
      if (!is.null(.asg_s)) attr(Zs, "assign") <- .asg_s[.keep_s]
      if (!is.null(.ctr_s)) attr(Zs, "contrasts") <- .ctr_s
      if (!ncol(Zs)) {
        stop("sfm(): `scaling` must contain at least one covariate besides ",
          "an intercept; h(z) with only an intercept is a constant and is ",
          "already absorbed into sigma_u.",
          call. = FALSE
        )
      }
      one <- matrix(1,
        nrow = length(as.numeric(Y)), 1L,
        dimnames = list(NULL, "(Intercept)")
      )
      Zu <- one
      Zmu <- one
    } else {
      Zu <- .het_design(
        f_u, data,
        if (is.null(uhet)) "the `| z` segment" else "uhet"
      )
      Zmu <- .het_design(muhet, data, "muhet")
    }
    Zv <- .het_design(vhet, data, "vhet")

    HF <- .sfm_het_fit(
      family = het_family, Y = Y, X = as.matrix(data_i_vars),
      Zu = Zu, Zv = Zv, Zmu = Zmu, inefdec_n = inefdec_n,
      z_sigma = .z_sigma, z_link = z_link, x_names = x_vars_vec,
      maxit.nlminb = maxit.nlminb, maxit.optim = maxit.optim,
      optHessian = optHessian, verbose = verbose, Zs = Zs, wts = .wts,
      start_val = if (isTRUE(is.numeric(start_val))) start_val else NULL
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
      results$mu_spec <- .blk(
        Zmu,
        nb[["beta"]] + nb[["v"]] + nb[["u"]] + seq_len(nb[["mu"]])
      )
    }
    ## The scaling block sits last in the parameter vector.
    if (!is.null(Zs) && ncol(Zs) > 0L) {
      off <- nb[["beta"]] + nb[["v"]] + nb[["u"]] + nb[["mu"]]
      results$s_spec <- .blk(Zs, off + seq_len(ncol(Zs)))
    }
    if (isTRUE(keep_objective)) results$objective <- HF$objective
    if (!is.null(.wts)) results$weights <- .wts
    results$ols_residuals <- .sfm_ols_residuals(Y, data_i_vars, inefdec_n)
    return(.sfa_keep_data(results, data_supplied))
  }

  ## Corrected ordinary least squares, in either of its two moment forms.
  if (estimator %in% c("cols", "acols")) {
    start_time <- .start_time()
    Xc <- as.matrix(data_i_vars)
    Yc <- inefdec_n * as.numeric(Y)
    ## data_i_vars carries make.names()-mangled labels ("X.Intercept."), while
    ## x_vars_vec keeps the real ones.
    icol <- match("(Intercept)", x_vars_vec)
    if (is.na(icol)) {
      .const <- which(apply(Xc, 2, function(z) length(unique(z)) == 1L))
      icol <- if (length(.const)) .const[[1]] else NA_integer_
    }
    CF <- .cols_fit(Yc, Xc, model_name,
      intercept_col = icol,
      moment = cols_moment
    )

    if (isTRUE(CF$wrong_skew) && identical(model_name, "NB")) {
      ## For a binomial u a positive residual skew is not "wrong" -- it is
      ## p > 1/2 -- so the failure here is Carree's infeasible region rather
      ## than the Olson-Schmidt-Waldman boundary.
      warning("sfm(model_name = \"NB\", estimator = \"cols\"): the residual ",
        "moments admit no binomial solution. Carree (2002) shows this happens ",
        "when the excess fourth moment exceeds the third in absolute value ",
        "(here m4 - 3 m2^2 = ",
        signif(CF$moments[["m4"]] - 3 * CF$moments[["m2"]]^2, 3),
        " against m3 = ", signif(CF$moments[["m3"]], 3), "), which drives the ",
        "implied n negative. Read this as evidence AGAINST a binomial ",
        "inefficiency in these data, not as an estimate. Unlike the other ",
        "distributions, a positive m3 is admissible here and means p > 1/2.",
        call. = FALSE
      )
    } else if (isTRUE(CF$wrong_skew) && identical(cols_moment, "absolute")) {
      ## ACOLS never looks at m3, so the failure is not "wrong skew".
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
      warning("sfm(estimator = \"cols\"): the OLS residuals are skewed the ",
        "wrong ",
        "way (", sf$moment, " ", signif(CF$moments[["m3"]], 3), " >= 0). ",
        sf$implies, ", so the moment ",
        "equations have no admissible solution and sigma_u is reported as 0",
        "; read this as no evidence of inefficiency in these data rather ",
        "than as an estimate of zero. This is the Type I failure of Olson, ",
        "Schmidt and Waldman (1980) and is common in small samples.",
        call. = FALSE
      )
    } else if (isTRUE(CF$ng_k4_bad)) {
      warning("sfm(model_name = \"NG\", estimator = \"cols\"): the excess ",
        "fourth moment of the OLS residuals (m4 - 3 m2^2 = ",
        signif(CF$moments[["m4"]] - 3 * CF$moments[["m2"]]^2, 3), ") is not ",
        "positive, which no gamma inefficiency can produce, so the moment ",
        "equations have no admissible solution. sigma_u is reported as 0 and ",
        "the shape mu as NA; read this as no estimate, not as an estimate of ",
        "zero inefficiency. Inspect $moments_inadmissible.",
        call. = FALSE
      )
    } else if (isTRUE(CF$type_ii)) {
      warning("sfm(estimator = \"cols\"): the variance of u implied by the ",
        "third moment exceeds the variance of the OLS residuals (m2 = ",
        signif(CF$moments[["m2"]], 3), "), so sigma_v^2 would be negative. ",
        "This is the Type II failure of Olson, Schmidt and Waldman (1980): ",
        "the moment equations have no admissible solution, and sigv is ",
        "reported at its lower bound (", signif(CF$sigma_v, 3), ") rather ",
        "than estimated. Inspect $moments_inadmissible.",
        call. = FALSE
      )
    }

    ## The moment path fits on Yc = inefdec_n * Y.
    par_v <- c(CF$sigma_v, CF$sigma_u, CF$extra, inefdec_n * CF$beta)
    ## Coelli (1995, App. 1) delta-method SEs for the variance parameters (NHN
    ## only).
    .cse <- if (identical(model_name, "NHN") && identical(
      cols_moment,
      "third"
    )) {
      .cols_se_nhn(CF$sigma_u, CF$sigma_v, length(Yc))
    } else {
      c(sigma_v = NA_real_, sigma_u = NA_real_, eu = NA_real_)
    }
    se_beta_c <- CF$se_beta
    ## The intercept carries the OLS error PLUS the error in the E[u] shift.
    if (!is.na(icol) && icol >= 1 && icol <= length(se_beta_c) &&
      is.finite(.cse[["eu"]])) {
      .v_ols <- tryCatch(
        diag(chol2inv(qr.R(stats::lm.fit(Xc, Yc)$qr)))[icol] *
          sum((CF$residuals - mean(CF$residuals))^2) / (length(Yc) - ncol(Xc)),
        error = function(e) NA_real_
      )
      se_beta_c[icol] <- sqrt(.v_ols + .cse[["eu"]]^2)
    }
    ## rep(), not a bare NA: "NB" carries TWO extra parameters and a single NA
    ## would silently shorten se_v against par_v.
    se_v <- c(
      .cse[["sigma_v"]], .cse[["sigma_u"]],
      if (is.null(CF$extra)) NULL else rep(NA_real_, length(CF$extra)),
      se_beta_c
    )
    nm_v <- c("sigv", "sigu", names(CF$extra), x_vars_vec)

    ## Optional nonparametric bootstrap.
    boot_mat <- NULL
    if (is.numeric(cols_boot) && length(cols_boot) == 1L && cols_boot >= 1) {
      .rng_state <- .rng_snapshot()
      on.exit(.rng_restore(.rng_state), add = TRUE)
      if (!is.null(rand.cols)) set.seed(rand.cols)
      nobs <- length(Yc)
      boot_mat <- matrix(NA_real_,
        nrow = as.integer(cols_boot),
        ncol = length(par_v)
      )
      for (bb in seq_len(as.integer(cols_boot))) {
        idx <- sample.int(nobs, nobs, replace = TRUE)
        bfit <- tryCatch(.cols_fit(Yc[idx], Xc[idx, , drop = FALSE], model_name,
          intercept_col = icol, moment = cols_moment
        ), error = function(e) NULL)
        if (!is.null(bfit)) {
          boot_mat[bb, ] <- c(
            bfit$sigma_v, bfit$sigma_u, bfit$extra,
            inefdec_n * bfit$beta
          )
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
    ## uses FOR THAT DISTRIBUTION.
    eps_c <- CF$residuals
    u_post <- .cols_u_posterior(model_name, eps_c, CF$sigma_u, CF$sigma_v)
    if (CF$sigma_u > 0) {
      exp_u_hat <- switch(model_name,
        "NHN" = ,
        "NE" = .te_battese_coelli(u_post$mu_star, u_post$sigma_star),
        "NG" = {
          ## The same parabolic-cylinder form the ML branch uses, at the moment
          ## estimates.
          zg <- eps_c / CF$sigma_v + CF$sigma_v / CF$sigma_u
          mg <- unname(CF$extra[["mu"]])
          pmin(pmax(exp(.log_pcf_scaled_ratio(-mg, zg, CF$sigma_v)), 0), 1)
        },
        ## Carree's u is DISCRETE, so its posterior is a finite sum rather than
        ## an integral.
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

    end_time <- .end_time(start_time)
    results <- list(
      t(out), NULL, end_time, NULL, model_name, formula, exp_u_hat,
      CF$wrong_skew, CF$moments, boot_mat, estimator,
      out["par", ], out["st_err", ], out["t-val", ], call
    )
    class(results) <- "sfareg"
    names(results) <- c(
      "out", "opt", "total_time", "start_v", "model_name", "formula",
      "exp_u_hat", "wrong_skew", "residual_moments", "cols_boot_draws",
      "estimator", "coefficients", "std.errors", "t.values", "call"
    )
    results$moments_inadmissible <- isTRUE(CF$wrong_skew) ||
      isTRUE(CF$ng_k4_bad) || isTRUE(CF$type_ii)
    results$inefdec <- isTRUE(inefdec)
    results$nobs <- length(Yc)
    if (CF$sigma_v > 0) results$u_posterior <- u_post
    results$ols_residuals <- .sfm_ols_residuals(Y, data_i_vars, inefdec_n)
    return(.sfa_keep_data(results, data_supplied))
  }

  ## Moment-constrained maximum likelihood (Zhao and Parmeter 2022).
  if (estimator == "cmle") {
    start_time <- .start_time()
    Xc <- as.matrix(data_i_vars)
    Yc <- inefdec_n * as.numeric(Y)
    icol <- match("(Intercept)", x_vars_vec)
    if (is.na(icol)) {
      .const <- which(apply(Xc, 2, function(z) length(unique(z)) == 1L))
      icol <- if (length(.const)) .const[[1]] else NA_integer_
    }
    MF <- .cmle_fit(Yc, Xc, model_name,
      intercept_col = icol,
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
    u_post <- if (MF$sigma_v > 0) {
      .cols_u_posterior(model_name, eps_c, MF$sigma_u, MF$sigma_v)
    }
    exp_u_hat <- if (!is.null(u_post)) {
      .te_battese_coelli(u_post$mu_star, u_post$sigma_star)
    } else {
      rep(NA_real_, length(eps_c))
    }

    end_time <- .end_time(start_time)
    results <- list(
      t(out), list(value = -MF$loglik, convergence = 0L), end_time, NULL,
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
    results$u_posterior <- u_post
    results$ols_residuals <- .sfm_ols_residuals(Y, data_i_vars, inefdec_n)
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
    FiMat <- .sml_draws(
      n_units = n_obs, n_draws = Nsim, dim = 1L,
      sim_type = sim_type, antithetics = antithetics,
      burn = sim_burn, scrambling = sim_scrambling,
      prime = sim_prime, seed = sim_seed,
      clamp = 1e-6
    )[[1L]]

    ## NLN integrates in t (see the likelihood), where the integrand is
    ## smooth.
  }

  if (model_name %in% c(
    "NHN", "NE", "NR", "NG", "NNAK", "THT", "NTN", "NHN_Z",
    "NE_Z", "NU", "NGE", "NLN", "NW", "tHN", "TSL", "NGB2"
  )) {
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

    like_fn <- .with_units(like_fn, c(
      starts_cs$units,
      if (length(i_sh)) .unit_z(Zsh)
    ))
    start_time <- .start_time()

    ## NHN_Z/NE_Z: an uncentred z leaves a ridge between the delta intercept
    ## and slope that the bounded scaffold does not climb. Seed it from the
    ## unbounded log-scale fit of the same model (notes/code_history/sfm.md).
    if (model_name %in% c("NHN_Z", "NE_Z") && robust == "mle" &&
      !is.numeric(start_val) && is.null(start_from)) {
      .one <- matrix(1,
        nrow = length(as.numeric(Y)), 1L,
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
        .cand <- c(
          .z_sigma(.p[.nb + 1]), .p[seq_len(.nb)],
          .p[.nb + 1 + seq_len(n_z_vars)]
        )
        .fc <- tryCatch(like_fn(.cand), error = function(e) NA_real_)
        if (length(.cand) == length(start_v) && is.finite(.fc) && .fc <
          like_fn(start_v)) {
          start_v <- .cand
        }
      }
      if (identical(use.nlminb, "auto")) use.nlminb <- TRUE
      if (identical(use.bobyqa, "auto")) use.bobyqa <- FALSE
    }

    ## Stage 1: nlminb.
    .nlminb_safe <- c("NHN", "NE", "NTN", "NU")
    if (identical(
      use.nlminb,
      "auto"
    )) {
      use.nlminb <- model_name %in% .nlminb_safe
    }
    if (identical(
      use.bobyqa,
      "auto"
    )) {
      use.bobyqa <- !(model_name %in% .nlminb_safe)
    }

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
          .optim_u(sv, like_fn,
            method = "L-BFGS-B", lower = lower_bob,
            control = list(maxit = 300)
          )
        ), error = function(e) NULL)
        if (is.null(o) || !is.finite(o$value)) NULL else o
      }
      .cand <- list(
        start_v, # OLS/moment start
        # inefficiency-heavy, heavy tail
        replace(start_v, 2:3, c(start_v[2] * 3.0, 4)),
        # near-normal, light inefficiency
        replace(start_v, 2:3, c(start_v[2] * 0.25, 25)),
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
          warning("sfm(model_name = \"tHN\"): the ", length(.fits),
            " starting ",
            "values that ",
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
    ## The objective with its third parameter fixed, units carried along.
    .drop3 <- function(v) {
      u3 <- .units(like_fn, length(start_v))
      .with_units(function(p) like_fn(append(p, v, after = 2L)), u3[-3])
    }
    .ne_ref <- NULL
    ## NTN nests NHN at mu = 0, which is INTERIOR here.
    .nhn_ref <- NULL
    if (model_name == "NTN" && isFALSE(is.numeric(start_val))) {
      .k2 <- mean((epsilon_hat - mean(epsilon_hat))^2)
      .seeds <- c(list(append(start_v_nhn, 0, after = 2L)), lapply(
        c(0.1, 0.3, 0.5, 0.7, 0.9), function(w) {
          z <- start_v
          z[1:3] <- c(sqrt(w / (1 - w)), sqrt(.k2), 0)
          if (!is.na(beta_0_st)) {
            z[4] <- unname(beta_0_st) + inefdec_n * sqrt(w * .k2) * sqrt(2 / pi)
          }
          z
        }
      ))
      .nhn_fits <- lapply(.seeds, function(z) {
        z <- pmax(z, lower_bob + 1e-10)
        tryCatch(
          suppressWarnings(.optim_u(z[-3],
            .drop3(0),
            method = "L-BFGS-B", lower = lower_bob[-3] + 1e-10,
            control = list(maxit = 500)
          )),
          error = function(e) NULL
        )
      })
      .nhn_fits <- Filter(
        function(o) !is.null(o) && is.finite(o$value),
        .nhn_fits
      )
      if (length(.nhn_fits)) {
        .nh <- .nhn_fits[[which.min(vapply(
          .nhn_fits, function(o) o$value,
          numeric(1)
        ))]]
        .nhn_ref <- append(.nh$par, 0, after = 2L)
      }
    }
    if (model_name %in% c(
      "NG", "NNAK",
      "NW"
    ) && isFALSE(is.numeric(start_val))) {
      ## The builders assume a production frontier: give them the mirrored
      ## problem for a cost frontier and mirror the frontier part back.
      .cand <- switch(model_name,
        NG = .ng_start_candidates(
          inefdec_n * epsilon_hat,
          inefdec_n * beta_0_st, inefdec_n * beta_hat
        ),
        NNAK = .nnak_start_candidates(
          inefdec_n * epsilon_hat,
          inefdec_n * beta_0_st, inefdec_n * beta_hat
        ),
        NW = .nw_start_candidates(
          inefdec_n * epsilon_hat,
          inefdec_n * beta_0_st, inefdec_n * beta_hat
        )
      )
      .nf <- length(beta_hat) + !is.na(beta_0_st)
      .cand <- structure(lapply(.cand, function(z) {
        i <- length(z) - .nf + seq_len(.nf)
        z[i] <- inefdec_n * z[i]
        z
      }), n_main = attr(.cand, "n_main"))
      ## NNAK's variance-share candidates are ranked apart from the rest.
      .n_main <- attr(.cand, "n_main")
      .n_main <- if (is.null(.n_main)) length(.cand) else .n_main
      ## The candidates know nothing of the shape block; it starts at zero, not
      ## at whatever pmax() would recycle into it below.
      if (length(i_sh)) {
        .cand <- lapply(.cand, function(z) {
          c(z, rep(
            0,
            length(i_sh)
          ))
        })
      }
      .cand <- c(list(start_v), .cand)
      .is_extra <- seq_along(.cand) > 1L + .n_main
      .cand <- lapply(.cand, function(z) pmax(z, lower_bob + 1e-10))
      ## NG nests NE at shape 1 (issue #45).
      if (model_name == "NG") {
        .k2 <- mean((epsilon_hat - mean(epsilon_hat))^2)
        .ne_fits <- lapply(c(0.1, 0.3, 0.5, 0.7), function(w) {
          z <- start_v
          z[1:3] <- c(sqrt((1 - w) * .k2), sqrt(w * .k2), 1)
          if (!is.na(beta_0_st)) z[4] <- unname(beta_0_st) + inefdec_n * z[2]
          z <- pmax(z, lower_bob + 1e-10)
          tryCatch(
            suppressWarnings(.optim_u(z[-3],
              .drop3(1),
              method = "L-BFGS-B", lower = lower_bob[-3] + 1e-10,
              control = list(maxit = 500)
            )),
            error = function(e) NULL
          )
        })
        .ne_fits <- Filter(
          function(o) !is.null(o) && is.finite(o$value),
          .ne_fits
        )
        if (length(.ne_fits)) {
          .ne <- .ne_fits[[which.min(vapply(
            .ne_fits, function(o) o$value,
            numeric(1)
          ))]]
          .ne_ref <- append(.ne$par, 1, after = 2L)
        }
      }
      .obj <- vapply(.cand, function(z) {
        tryCatch(
          {
            v <- like_fn(z)
            if (is.finite(v)) v else Inf
          },
          error = function(e) Inf
        )
      }, numeric(1))
      if (any(is.finite(.obj))) {
        ## Polish the most promising few before choosing: a candidate can start
        ## in the right basin yet score worse than one that starts nearer a
        ## corner.
        .top <- function(idx, k) {
          idx <- idx[is.finite(.obj[idx])]
          idx[order(.obj[idx])][seq_len(min(k, length(idx)))]
        }
        .ord <- c(.top(which(!.is_extra), 3L), .top(which(.is_extra), 2L))
        ## NW: polished with k capped at .NW_K_RIDGE (A91).
        .up_ms <- if (model_name == "NW") {
          replace(
            rep(Inf, length(lower_bob)),
            3L, .NW_K_RIDGE
          )
        } else {
          Inf
        }
        .fits <- Filter(Negate(is.null), lapply(.ord, function(i) {
          tryCatch(
            suppressWarnings(
              .optim_u(pmin(.cand[[i]], .up_ms), like_fn,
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

    ## The start the stages below are handed -- for NG, NNAK and NW, the
    ## polished multistart point -- kept so the fit can be checked against it
    ## (gap A25).
    .start_ref <- start_v

    opt_nlminb <- .opt_nlminb(
      fn = like_fn, start_v = start_v, lower_nlminb = lower_bob,
      gr = grad_fn, maxit.nlminb = maxit.nlminb,
      nlminb_tf = use.nlminb, verbose = verbose
    )
    start_v <- opt_nlminb$start_v

    opt_bobyqa <- .opt_bobyqa(
      fn = like_fn, start_v = start_v,
      lower_bobyqa = lower_bob, maxit.bobyqa = maxit.bobyqa,
      bob_tf = use.bobyqa, verbose = verbose
    )
    start_v <- opt_bobyqa$start_v
    bob1 <- opt_bobyqa$bob1

    lower_start <- .lower_start(start_v, model_name,
      width = .SFA_CONSTANTS$BOX_WIDE
    )

    opt_psoptim <- .opt_psoptim(
      fn = like_fn, start_v, lower_psoptim = lower_start$lower1,
      rand.psoptim = rand.psoptim,
      upper_psoptim = lower_start$upper1, maxit.psoptim, psopt_tf = PSopt,
      rand.order = FALSE, verbose = verbose
    )
    start_v <- opt_psoptim$start_v
    opt00 <- opt_psoptim$opt00

    lower_start <- .lower_start(start_v, model_name,
      width = .SFA_CONSTANTS$BOX_FINAL
    )
    opt_optim <- .opt_optim(
      fn = like_fn, start_v = start_v, lower_optim = lower_start$lower1,
      upper_optim = lower_start$upper1_open, maxit.optim = maxit.optim,
      opt.TF = optHessian, method = Method, optHessian = TRUE, verbose = verbose
    )
    start_v <- opt_optim$start_v
    opt <- opt_optim$opt

    end_time <- .end_time(start_time)

    if (optHessian == FALSE && PSopt == FALSE) {
      ## Exactly one of nlminb and bobyqa runs.
      opt <- .as_optim(if (!is.null(bob1)) bob1 else opt_nlminb$nlm1)
      st_err <- rep(NA, length(opt$par))
    }

    if (optHessian == FALSE && PSopt == TRUE) {
      opt <- opt00
      st_err <- rep(NA, length(opt$par))
    }

    ## NG/NNAK: never return worse than the start; polish from it too.
    if (optHessian == TRUE && model_name %in% c("NG", "NNAK", "NTN", "NW")) {
      for (.ref in Filter(Negate(is.null), list(
        .start_ref, .ne_ref,
        .nhn_ref
      ))) {
        .ref_val <- tryCatch(like_fn(.ref), error = function(e) NA_real_)
        if (is.finite(.ref_val) && (!is.finite(opt$value) || opt$value >
          .ref_val + 1e-6)) {
          .lr <- .lower_start(.ref, model_name,
            width = .SFA_CONSTANTS$BOX_FINAL
          )
          .or <- .opt_optim(
            fn = like_fn, start_v = .ref, lower_optim = .lr$lower1,
            upper_optim = .lr$upper1_open, maxit.optim = maxit.optim,
            opt.TF = optHessian,
            method = Method, optHessian = TRUE, verbose = verbose
          )
          if (is.finite(.or$opt$value) && (!is.finite(opt$value) ||
            .or$opt$value < opt$value)) {
            opt <- .or$opt
            start_v <- .or$start_v
          }
        }
      }
    }

    ## NNAK: bobyqa's first step is set by the largest parameter, so a constant
    ## added to y could change the maximum reached. When the intercept is the
    ## largest, rerun from the same start with the step set without it (#297).
    .i0 <- match("(Intercept)", colnames(out))
    if (model_name == "NNAK" && robust == "mle" && optHessian == TRUE &&
      isTRUE(use.bobyqa) && isFALSE(is.numeric(start_val)) &&
      is.finite(opt$value) && !is.na(.i0)) {
      .u <- .units(like_fn, length(.start_ref))
      .z <- abs(.start_ref / if (is.null(.u)) 1 else .u)
      .step <- function(z) min(0.95, 0.2 * max(z))
      if (.step(.z[-.i0]) < .step(.z)) {
        .rb <- tryCatch(
          .opt_bobyqa(
            fn = like_fn, start_v = .start_ref, lower_bobyqa = lower_bob,
            maxit.bobyqa = maxit.bobyqa, bob_tf = TRUE,
            rhobeg = .step(.z[-.i0]), rhoend = 1e-6 * .step(.z[-.i0]),
            verbose = verbose
          ),
          error = function(e) NULL
        )
        if (!is.null(.rb) && is.finite(.rb$start_feval) &&
          .rb$start_feval < opt$value - 1e-6) {
          .lr <- .lower_start(.rb$start_v, model_name,
            width = .SFA_CONSTANTS$BOX_FINAL
          )
          .or <- tryCatch(
            .opt_optim(
              fn = like_fn, start_v = .rb$start_v, lower_optim = .lr$lower1,
              upper_optim = .lr$upper1_open, maxit.optim = maxit.optim,
              opt.TF = optHessian, method = Method, optHessian = TRUE,
              verbose = verbose
            ),
            error = function(e) NULL
          )
          if (!is.null(.or) && is.finite(.or$opt$value) &&
            .or$opt$value < opt$value - 1e-6) {
            opt <- .or$opt
            start_v <- .or$start_v
          }
        }
      }
    }

    ## NR: the single moment start can land in the basin of the sigma_v -> 0
    ## corner while a higher interior maximum exists, so try a few splits of
    ## the residual variance between v and u, as NTN's seeds do, and keep the
    ## best fit before the corner is weighed against it.
    if (model_name == "NR" && robust == "mle" && optHessian == TRUE &&
      isFALSE(is.numeric(start_val)) && is.finite(opt$value)) {
      .k2 <- mean((epsilon_hat - mean(epsilon_hat))^2)
      .nr_fits <- lapply(c(0.1, 0.3, 0.5, 0.7, 0.9), function(w) {
        su <- sqrt((1 - w) * .k2 / (1 - pi / 4))
        z <- c(
          sqrt(w * .k2), su,
          if (!is.na(beta_0_st)) {
            unname(beta_0_st) + inefdec_n * su * sqrt(pi) /
              2
          },
          unname(beta_hat)
        )
        if (length(z) != length(opt$par) || any(!is.finite(z))) {
          return(NULL)
        }
        z <- pmax(z, lower_bob + 1e-10)
        tryCatch(
          suppressWarnings(stats::optim(z, like_fn,
            method = "L-BFGS-B", lower = lower_bob + 1e-10,
            control = list(maxit = 500)
          )),
          error = function(e) NULL
        )
      })
      .nr_fits <- Filter(
        function(o) !is.null(o) && is.finite(o$value),
        .nr_fits
      )
      if (length(.nr_fits)) {
        .nb <- .nr_fits[[which.min(vapply(
          .nr_fits, function(o) o$value,
          numeric(1)
        ))]]
        if (.nb$value < opt$value - 1e-6) {
          .lr <- .lower_start(.nb$par, model_name,
            width = .SFA_CONSTANTS$BOX_FINAL
          )
          .or <- .opt_optim(
            fn = like_fn, start_v = .nb$par, lower_optim = .lr$lower1,
            upper_optim = .lr$upper1_open, maxit.optim = maxit.optim,
            opt.TF = optHessian,
            method = Method, optHessian = TRUE, verbose = verbose
          )
          if (is.finite(.or$opt$value) && .or$opt$value < opt$value) {
            opt <- .or$opt
            start_v <- .or$start_v
          }
        }
      }
    }

    ## NR's supremum is often the sigma_v -> 0 corner while the fit stops
    ## inside.
    .corner_adopted <- FALSE
    if (model_name %in% c(
      "NR",
      "NTN"
    ) && robust == "mle" && is.finite(opt$value)) {
      .nc <- if (model_name == "NR") {
        .nr_corner_probe(like_fn, opt$par, as.matrix(data_i_vars), Y, inefdec_n)
      } else {
        .ntn_lambda_ladder(like_fn, opt$par,
          X = as.matrix(data_i_vars), Y = Y,
          inefdec_n = inefdec_n
        )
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

    ## NHN's flat start is in fixed units, so a rescaled y could end at OLS;
    ## also start from the residual scale and keep the better fit (#296).
    .i0 <- match("(Intercept)", colnames(out))
    if (model_name == "NHN" && robust == "mle" && optHessian == TRUE &&
      !het_on && isFALSE(is.numeric(start_val)) && is.finite(opt$value) &&
      ncol(out) == length(opt$par)) {
      .sd_e <- stats::sd(epsilon_hat)
      z <- c(1, sqrt(2) * .sd_e / sqrt(1 + (1 - 2 / pi)), opt$par[-(1:2)])
      if (!is.na(.i0)) {
        z[.i0] <- unname(beta_0_st) + inefdec_n * z[2] / sqrt(pi)
        z[-c(1:2, .i0)] <- unname(beta_hat)
      } else {
        z[-(1:2)] <- unname(beta_hat)
      }
      .np <- length(z)
      .or <- if (all(is.finite(z)) && z[2] > 0) {
        tryCatch(
          .opt_optim(
            fn = like_fn, start_v = z,
            lower_optim = c(rep(1e-7, 2), rep(-Inf, .np - 2)),
            upper_optim = rep(Inf, .np), maxit.optim = maxit.optim,
            opt.TF = optHessian, method = Method, optHessian = TRUE,
            verbose = verbose, gr = grad_fn
          ),
          error = function(e) NULL
        )
      }
      if (!is.null(.or) && is.finite(.or$opt$value) &&
        .or$opt$value < opt$value - 1e-6) {
        opt <- .or$opt
        start_v <- .or$start_v
      }
    }

    ## THT: heavy-tailed noise can absorb u, so a collapsed sigma_u may hide
    ## a higher interior point; restart inside with lighter tails (#291).
    .iu <- match(c("sigu", "a"), colnames(out))
    .sd_e <- stats::sd(epsilon_hat)
    if (model_name == "THT" && robust == "mle" && optHessian == TRUE &&
      isFALSE(is.numeric(start_val)) && is.finite(opt$value) &&
      !anyNA(.iu) && is.finite(.sd_e) && opt$par[.iu[1]] / .sd_e < 1e-2) {
      .i0 <- match("(Intercept)", colnames(out))
      for (.st in list(c(0.25, 10), c(1, 10), c(0.25, 30))) {
        z <- opt$par
        z[.iu] <- c(.st[1] * .sd_e, .st[2])
        if (!is.na(.i0)) {
          z[.i0] <- z[.i0] + inefdec_n * .st[1] * .sd_e * sqrt(2 / pi)
        }
        .lr <- .lower_start(z, model_name, width = .SFA_CONSTANTS$BOX_FINAL)
        .or <- tryCatch(
          .opt_optim(
            fn = like_fn, start_v = z, lower_optim = .lr$lower1,
            upper_optim = .lr$upper1_open, maxit.optim = maxit.optim,
            opt.TF = optHessian, method = Method, optHessian = TRUE,
            verbose = verbose
          ),
          error = function(e) NULL
        )
        if (!is.null(.or) && is.finite(.or$opt$value) &&
          .or$opt$value < opt$value - 1e-6) {
          opt <- .or$opt
          start_v <- .or$start_v
        }
      }
    }

    ## optim() can stop with code 0 short of a maximum on a flat ridge (A62).
    stationarity <- NULL
    if (optHessian == TRUE && robust == "mle" && !is.null(opt$hessian) &&
      all(is.finite(opt$hessian)) && !.corner_adopted) {
      .sp <- .stationarity_polish(like_fn, opt, lower_bob)
      opt <- .sp$opt
      stationarity <- .sp$info
    }

    ## THT nests NHN as a -> Inf; rerun from that fit when higher (#302).
    if (model_name == "THT" && robust == "mle" && optHessian == TRUE &&
      !het_on && isFALSE(is.numeric(start_val)) && is.finite(opt$value) &&
      length(start_v_nhn) == length(opt$par) - 1L &&
      all(is.finite(start_v_nhn[1:2])) && all(start_v_nhn[1:2] > 0)) {
      .lh <- start_v_nhn[1:2]
      .sg <- .lh[2] / sqrt(1 + .lh[1]^2)
      .z0 <- c(.lh[1] * .sg, .sg, start_v_nhn[-(1:2)])
      .z0 <- pmax(.z0, lower_bob[-3] + 1e-10)
      .nh0 <- tryCatch(
        suppressWarnings(.optim_u(.z0, .drop3(1e7),
          method = "L-BFGS-B", lower = lower_bob[-3] + 1e-10,
          control = list(maxit = 500)
        )),
        error = function(e) NULL
      )
      if (!is.null(.nh0) && is.finite(.nh0$value) &&
        .nh0$value < opt$value - 1e-6) {
        .lr <- .lower_start(append(.nh0$par, 1e7, after = 2L), model_name,
          width = .SFA_CONSTANTS$BOX_FINAL
        )
        .or <- tryCatch(
          .opt_optim(
            fn = like_fn, start_v = append(.nh0$par, 1e7, after = 2L),
            lower_optim = .lr$lower1, upper_optim = .lr$upper1_open,
            maxit.optim = maxit.optim, opt.TF = optHessian, method = Method,
            optHessian = TRUE, verbose = verbose
          ),
          error = function(e) NULL
        )
        if (!is.null(.or) && is.finite(.or$opt$value) &&
          .or$opt$value < opt$value - 1e-6 &&
          !is.null(.or$opt$hessian) && all(is.finite(.or$opt$hessian))) {
          opt <- .or$opt
          start_v <- .or$start_v
          .sp <- .stationarity_polish(like_fn, opt, lower_bob)
          opt <- .sp$opt
          stationarity <- .sp$info
        }
      }
    }

    ## sigma_v collapsed: walk sigma_v down and keep the better point. With
    ## corner = "always", an interior fit also gets a probe and a walk.
    .corner_info <- NULL
    if (robust == "mle" && (isFALSE(is.numeric(start_val)) || corner ==
      "always") &&
      is.finite(opt$value) && !.corner_adopted) {
      .su_of <- if (model_name %in% c("NHN_Z", "NE_Z")) {
        function(p) {
          stats::median(.z_sigma(.Zz %*% p[n_x_vars + 1 + seq_len(n_z_vars)]))
        }
      }
      .sc <- .sv_corner_search(
        like_fn, opt, model_name,
        as.matrix(data_i_vars), as.numeric(Y), inefdec_n, lower_bob, .su_of
      )
      .cl <- if (corner == "always") {
        .sv_corner_layout(
          opt$par, model_name, as.matrix(data_i_vars), as.numeric(Y),
          inefdec_n, .su_of
        )
      }
      if (!is.null(.cl)) {
        .corner_info <- list(
          option = "always", interior_loglik = -opt$value,
          probe_loglik = NA_real_, corner_loglik = NA_real_, walked = FALSE,
          adopted = FALSE, moved = FALSE, improved = FALSE
        )
        if (is.null(.sc) && is.finite(.cl$ratio) && .cl$ratio > 0.02) {
          .pr <- .sv_corner_probe(
            like_fn, opt, model_name, as.matrix(data_i_vars),
            as.numeric(Y), inefdec_n, lower_bob, .su_of
          )
          if (!is.null(.pr)) .corner_info$probe_loglik <- -.pr$value
          .corner_info$walked <- TRUE
          .sw <- .sv_corner_search(like_fn, opt, model_name,
            as.matrix(data_i_vars), as.numeric(Y), inefdec_n, lower_bob, .su_of,
            interior = TRUE
          )
          if (!is.null(.pr) && (is.null(.sw) || .pr$value < .sw$value)) {
            .sw <-
              .pr
          }
          if (!is.null(.sw) && .sw$value < opt$value - 1e-4) {
            ## The walk ends with sigma_v free, so it can climb back to a
            ## higher interior point. Only a point at the corner is one.
            .clw <- .sv_corner_layout(
              .sw$par, model_name, as.matrix(data_i_vars),
              as.numeric(Y), inefdec_n, .su_of
            )
            if (.sigma_v_corner(.clw$ratio, 1)) {
              .sc <- .sw
              .corner_info$moved <- TRUE
            } else {
              ## A better interior optimum: keep it, with its standard errors.
              opt$par <- .sw$par
              opt$value <- .sw$value
              opt$convergence <- 0L
              opt$message <- paste0(
                "interior optimum reached by the corner ",
                "= \"always\" walk"
              )
              if (isTRUE(optHessian)) {
                opt$hessian <- tryCatch(.hess_u(opt$par, like_fn),
                  error = function(e) NULL
                )
                if (is.null(opt$hessian) || !all(is.finite(opt$hessian))) {
                  opt$hessian <- matrix(
                    NA_real_, length(opt$par),
                    length(opt$par)
                  )
                } else {
                  .sp2 <- .stationarity_polish(like_fn, opt, lower_bob)
                  opt <- .sp2$opt
                  stationarity <- .sp2$info
                }
              }
              .corner_info$improved <- TRUE
            }
          }
        }
        if (!is.null(.sc)) {
          .corner_info$corner_loglik <- -.sc$value
          .corner_info$adopted <- TRUE
        }
      }
      if (!is.null(.sc)) {
        ## Not re-run through optim(): its box floors sigma_v at 1e-7, above
        ## the walk's point. At the corner sigma_v has no standard error anyway.
        opt$par <- .sc$par
        opt$value <- .sc$value
        opt$convergence <- 0L
        opt$message <- "sigma_v -> 0 corner, reached by a walk in sigma_v"
        if (isTRUE(optHessian)) {
          opt$hessian <- tryCatch(.hess_u(opt$par, like_fn),
            error = function(e) NULL
          )
          if (is.null(opt$hessian) || !all(is.finite(opt$hessian))) {
            opt$hessian <- matrix(NA_real_, length(opt$par), length(opt$par))
          } else {
            .sp2 <- .stationarity_polish(like_fn, opt, lower_bob)
            opt <- .sp2$opt
            stationarity <- .sp2$info
          }
        }
      }
    }

    ## TSL nests NE at lambda = 0; rerun from that fit when higher (#300).
    if (model_name == "TSL" && robust == "mle" && optHessian == TRUE &&
      !het_on && isFALSE(is.numeric(start_val)) && is.finite(opt$value) &&
      length(starts_cs$start_v_ne) == length(opt$par) - 1L) {
      .z0 <- pmax(starts_cs$start_v_ne, lower_bob[-3] + 1e-10)
      .ne0 <- tryCatch(
        suppressWarnings(.optim_u(.z0, .drop3(1e-7),
          method = "L-BFGS-B", lower = lower_bob[-3] + 1e-10,
          control = list(maxit = 500)
        )),
        error = function(e) NULL
      )
      if (!is.null(.ne0) && is.finite(.ne0$value) &&
        .ne0$value < opt$value - 1e-6) {
        .np <- length(opt$par)
        .or <- tryCatch(
          .opt_optim(
            fn = like_fn, start_v = append(.ne0$par, 1e-3, after = 2L),
            lower_optim = c(rep(1e-7, 3), rep(-Inf, .np - 3)),
            upper_optim = rep(Inf, .np), maxit.optim = maxit.optim,
            opt.TF = optHessian, method = Method, optHessian = TRUE,
            verbose = verbose
          ),
          error = function(e) NULL
        )
        if (!is.null(.or) && is.finite(.or$opt$value) &&
          .or$opt$value < opt$value - 1e-6 &&
          !is.null(.or$opt$hessian) && all(is.finite(.or$opt$hessian))) {
          opt <- .or$opt
          start_v <- .or$start_v
          .sp <- .stationarity_polish(like_fn, opt, lower_bob)
          opt <- .sp$opt
          stationarity <- .sp$info
        }
      }
    }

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

    ## NHN_Z/NE_Z/NR: sigma_v on its bound is the deterministic-frontier corner,
    ## where a polished Hessian still inverts to meaningless SEs (A63, A27).
    sigma_v_at_bound <- NA
    if (model_name %in% c("NHN_Z", "NE_Z", "NR")) {
      .su <- if (model_name == "NR") {
        opt$par[2]
      } else {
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
        t(out), c(opt), end_time, start_v, model_name, formula, exp_u_hat,
        med_u_hat,
        out["par", ], out["st_err", ], out["t-val", ], call, robust,
        robust_c_report
      )
      class(results) <- "sfareg"
      names(results) <- c(
        "out", "opt", "total_time", "start_v", "model_name", "formula",
        "exp_u_hat", "med_u_hat",
        "coefficients", "std.errors", "t.values", "call", "robust", "robust_c"
      )
      results$inefdec <- isTRUE(inefdec)
    }

    if (model_name %in% c("NHN_Z", "NR", "NNAK")) {
      results <- list(
        t(out), c(opt), end_time, start_v, model_name, formula, exp_u_hat,
        out["par", ], out["st_err", ], out["t-val", ], call
      )
      class(results) <- "sfareg"
      names(results) <- c(
        "out", "opt", "total_time", "start_v", "model_name", "formula",
        "exp_u_hat",
        "coefficients", "std.errors", "t.values", "call"
      )
      results$inefdec <- isTRUE(inefdec)
      ## Appended, not rebuilt: NR alone of the three has a closed-form E[u | e]
      ## (A104).
      if (model_name == "NR") results$u_hat <- u_hat
    }

    ## NG additionally reports its starting-value search, which is what decides
    ## whether the fit lands at the optimum or in the sigma_u = 0 corner.
    if (model_name == "NG") {
      results <- list(
        t(out), c(opt), end_time, start_v, model_name, formula, exp_u_hat,
        ng_starts,
        out["par", ], out["st_err", ], out["t-val", ], call
      )
      class(results) <- "sfareg"
      names(results) <- c(
        "out", "opt", "total_time", "start_v", "model_name", "formula",
        "exp_u_hat", "ng_starts",
        "coefficients", "std.errors", "t.values", "call"
      )
      results$inefdec <- isTRUE(inefdec)
    }

    ## NE/NTN additionally return u_hat (the JLMS E[u|e] point predictor)
    ## alongside exp_u_hat.
    if (model_name %in% c(
      "NE", "NE_Z", "NTN", "NU", "NGE", "NLN", "NW", "TSL",
      "NGB2"
    )) {
      results <- list(
        t(out), c(opt), end_time, start_v, model_name, formula, exp_u_hat,
        u_hat,
        out["par", ], out["st_err", ], out["t-val", ], call
      )
      class(results) <- "sfareg"
      names(results) <- c(
        "out", "opt", "total_time", "start_v", "model_name", "formula",
        "exp_u_hat", "u_hat",
        "coefficients", "std.errors", "t.values", "call"
      )
      results$inefdec <- isTRUE(inefdec)
    }

    ## NTN additionally reports its sigma_v boundary flag.
    if (model_name == "NTN") {
      results$ntn_sigma_v_at_bound <- ntn_sigma_v_at_bound
      results$ntn_exponential_limit <- ntn_exp_limit
    }

    ## NLN and NW record how u was integrated out, which simulation_se() reads.
    if (model_name %in% c("NLN", "NW")) {
      results$integration <- integration
    }
    ## NW at its shape cap is on the no-maximum ridge (A91).
    if (model_name == "NW") {
      .k_hat <- unname(opt$par[3L])
      results$nw_on_ridge <- isTRUE(is.finite(.k_hat) && .k_hat > 0.99 *
        .NW_K_RIDGE)
      if (results$nw_on_ridge) {
        warning("sfm(model_name = \"NW\"): the Weibull shape k = ",
          signif(.k_hat, 4), " is at its upper limit of ", .NW_K_RIDGE,
          ". The ",
          paste0(
            "likelihood is still rising along a ridge where u is ",
            "nearly constant "
          ),
          "and the intercept absorbs it, so it has no finite maximum, and ",
          paste0(
            "sigma_u, the intercept and the efficiency scores are not ",
            "identified. "
          ),
          paste0(
            "Consider sfm(model_name = \"NHN\") or another ",
            "inefficiency distribution."
          ),
          call. = FALSE
        )
      }
    }

    ## tHN additionally reports the boundary flag and the multi-start
    ## diagnostic.
    if (model_name == "tHN") {
      results <- list(
        t(out), c(opt), end_time, start_v, model_name, formula, exp_u_hat,
        u_hat,
        thn_sigma_u_at_bound, thn_nu_unidentified, thn_starts,
        out["par", ], out["st_err", ], out["t-val", ], call
      )
      class(results) <- "sfareg"
      names(results) <- c(
        "out", "opt", "total_time", "start_v", "model_name", "formula",
        "exp_u_hat", "u_hat",
        "thn_sigma_u_at_bound", "thn_nu_unidentified", "thn_starts",
        "coefficients", "std.errors", "t.values", "call"
      )
      results$inefdec <- isTRUE(inefdec)
    }

    ## THT additionally reports sd_exp_u_hat, the standard deviation of
    ## exp(-u) given the residual (Tancredi 2002, section 2.2).
    if (model_name == "THT") {
      results <- list(
        t(out), c(opt), end_time, start_v, model_name, formula, exp_u_hat,
        u_hat, sd_exp_u_hat,
        out["par", ], out["st_err", ], out["t-val", ], call
      )
      class(results) <- "sfareg"
      names(results) <- c(
        "out", "opt", "total_time", "start_v", "model_name", "formula",
        "exp_u_hat", "u_hat", "sd_exp_u_hat",
        "coefficients", "std.errors", "t.values", "call"
      )
      results$inefdec <- isTRUE(inefdec)
    }

    ## Fallback for a model with no efficiency predictor (none at present).
    if (!(model_name %in% c(
      "NHN", "NHN_Z", "NR", "NG", "NNAK", "NE", "NE_Z",
      "NTN", "NU", "NGE", "NLN", "NW", "THT", "tHN", "TSL", "NGB2"
    ))) {
      results <- list(
        t(out), c(opt), end_time, start_v, model_name, formula,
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
    if (!is.null(vcov_robust)) results$vcov_robust <- vcov_robust

    ## The shape block's design, so meanefficiency() can rebuild each
    ## observation's shape.
    if (length(i_sh)) {
      results$shape_spec <- list(Z = Zsh, delta = stats::setNames(
        opt$par[i_sh],
        colnames(Zsh)
      ))
    }

    ## Optionally retain the objective, so sfa_diagnostics() can profile the
    ## likelihood and difference it for a gradient after the fact.
    if (isTRUE(keep_objective) && exists("like_fn", inherits = FALSE)) {
      results$objective <- like_fn
    }
    ## The weights the objective multiplied in, so vcov(type = "bhhh") can
    ## form sum(w s s') from the weighted scores estfun() returns.
    if (!is.null(.wts)) results$weights <- .wts

    ## Appended here rather than threaded through each per-model list,
    ## which are built positionally and renamed separately.
    if (!is.null(u_post)) {
      results$u_posterior <- u_post
    }

    ## A one-sided scale on the zero boundary under wrong skew is a local
    ## maximum, usually but not always the MLE.
    pv <- out["par", ]
    scale_nm <- intersect(c("sigu", "lambda"), names(pv))
    ## The skew diagnostic is about the OLS residuals, exactly as the COLS path
    ## uses -- taking them from lm() avoids depending on how the fitted
    ## coefficient vector happens to be named for each model.
    ols_resid <- tryCatch(
      as.numeric(inefdec_n * stats::lm.fit(
        as.matrix(data_i_vars),
        as.numeric(Y)
      )$residuals),
      error = function(e) NULL
    )
    ## Kept so skewness_test() works on the residuals the fit actually saw,
    ## rather than re-deriving them from the recorded call -- which is exactly
    ## the fragility that made nobs() wrong.
    if (!is.null(ols_resid)) results$ols_residuals <- ols_resid
    if (length(scale_nm) && !is.null(ols_resid)) {
      ref <- if (identical(scale_nm[1], "lambda")) 1 else stats::sd(ols_resid)
      ## NLN's sigu is the sd of log(u); u collapses when E[u] does.
      .sc_hat <- if (identical(model_name, "NLN")) {
        exp(unname(pv[["mu"]]) + unname(pv[["sigu"]])^2 / 2)
      } else {
        unname(pv[[scale_nm[1]]])
      }
      ws <- .wrong_skew_boundary(ols_resid, .sc_hat, ref, model_name)
      results$wrong_skew <- ws$wrong_skew
      results$sigma_u_at_bound <- ws$at_bound
      results$residual_m3 <- ws$m3
      if (isTRUE(ws$wrong_skew) && isTRUE(ws$at_bound)) {
        .warn_wrong_skew_boundary(ws, model_name, scale_nm[1],
          cost = inefdec_n < 0
        )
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
    if (identical(corner, "always")) {
      results$corner <- if (!is.null(.corner_info)) {
        .corner_info
      } else {
        list(
          option = "always", interior_loglik = NA_real_,
          probe_loglik = NA_real_,
          corner_loglik = NA_real_, walked = FALSE, adopted = .corner_adopted,
          moved = FALSE, improved = FALSE
        )
      }
      ## Moved from an interior fit to the corner: reported as NR's corner is.
      if (isTRUE(results$corner$moved)) {
        .cl2 <- .sv_corner_layout(
          opt$par, model_name, as.matrix(data_i_vars),
          as.numeric(Y), inefdec_n, .su_of
        )
        .sv_hat <- if (.cl2$is_lam) {
          opt$par[2] / sqrt(1 + opt$par[1]^
            2)
        } else {
          opt$par[.cl2$i_sv]
        }
        results$sigma_v_at_bound <- TRUE
        results$out[, 2:3] <- NA_real_
        results$std.errors[] <- NA_real_
        results$t.values[] <- NA_real_
        .warn_sigma_v_corner(model_name, .sv_hat)
      }
    }

    ## Still not a maximum after the A62 polish, and no boundary flag explains
    ## it.
    .st <- stationarity
    if (!is.null(.st)) results$stationarity <- .st
    if (!is.null(.st) && is.finite(.st$decrement) && abs(.st$decrement) >
      1e-4 &&
      !(isTRUE(.st$polished) && isTRUE(abs(.st$decrement_after) <= 1e-4)) &&
      !isTRUE(results$sigma_u_at_bound) &&
      !isTRUE(results$ntn_sigma_v_at_bound) &&
      !isTRUE(results$sigma_v_at_bound) &&
      !isTRUE(results$thn_sigma_u_at_bound)) {
      .now <- if (isTRUE(.st$polished)) .st$decrement_after else .st$decrement
      ## A NEGATIVE decrement is not a gain: it says the reduced Hessian is
      ## indefinite, which is a stronger statement and gets its own wording.
      .dtxt <- if (!is.finite(.now)) {
        paste0(
          "the Newton decrement could not be evaluated at the polished ",
          "point (it was ", signif(abs(.st$decrement), 3), " before the polish)"
        )
      } else if (.now < 0) {
        paste0(
          "the Hessian over the coordinates clear of a bound is not ",
          "positive definite there (Newton decrement ", signif(.now, 3),
          "), so the point is a saddle rather than a maximum"
        )
      } else {
        paste0(
          "a Newton step from the returned point still predicts a gain of ",
          signif(abs(.now), 3)
        )
      }
      .btxt <- if (isTRUE(.st$n_at_bound > 0)) {
        paste0(
          " ", .st$n_at_bound, " parameter(s) sit on a lower bound and ",
          "were judged by the sign of a one-sided slope instead",
          if (isFALSE(.st$bound_ok)) ", which the fit fails" else "", "."
        )
      } else {
        ""
      }
      warning("sfm(model_name = \"", model_name, "\"): the optimizer stopped ",
        "at a ",
        "point that is not a maximum. ", if (isTRUE(.st$polished)) {
          paste0(
            "A polish gained ", signif(.st$gain, 3), " in log-likelihood but ",
            "did ",
            "not reach one"
          )
        } else {
          "A polish from it did not improve it"
        },
        "; ", .dtxt, ". The estimates and standard errors are not ",
        "those of an MLE.", .btxt, " Refit ",
        paste0(
          "from other starting values via `start_val`, and inspect ",
          "$stationarity."
        ),
        call. = FALSE
      )
    }

    ## A standard error lost with no boundary flag to explain it (A75, as A65).
    if (optHessian == TRUE &&
      !isTRUE(results$sigma_u_at_bound) &&
      !isTRUE(results$ntn_sigma_v_at_bound) &&
      !isTRUE(results$sigma_v_at_bound) &&
      !isTRUE(results$thn_sigma_u_at_bound) &&
      !.corner_adopted) {
      .se_chk <- out["st_err", ]
      .se_chk[.se_bound] <- 0
      .sm <- .se_missing_report(
        .se_chk, colnames(out), opt$hessian,
        paste0("sfm(model_name = \"", model_name, "\"): ")
      )
      if (!is.null(.sm)) {
        warning(.sm$message, call. = FALSE)
        results$se_unresolved <- .sm
      }
    }
    if (optHessian == TRUE && robust == "mle" && any(.se_bound) &&
      !.corner_adopted &&
      !isTRUE(results$sigma_v_at_bound) &&
      !isTRUE(results$ntn_sigma_v_at_bound)) {
      results$se_at_bound <- colnames(out)[.se_bound]
      warning("sfm(model_name = \"", model_name, "\"): ",
        paste(results$se_at_bound, collapse = ", "), " lies on its lower ",
        "bound, ",
        paste0(
          "so it has no standard error. The other standard errors are ",
          "conditional "
        ),
        "on it. Inspect $se_at_bound.",
        call. = FALSE
      )
    }

    ## The variance-determinant block, kept so marginal_effects() can report d
    ## E[u]/d z and d Var[u]/d z without re-deriving the design matrix from.
    if (model_name %in% c("NHN_Z", "NE_Z") && isTRUE(n_z_vars > 0)) {
      Zm <- tryCatch(as.matrix(data.frame(subset(data, select = z_vars))),
        error = function(e) NULL
      )
      ## data.frame() mangles names such as I(k^2); keep the formula's.
      if (!is.null(Zm) && ncol(Zm) == length(z_vars)) colnames(Zm) <- z_vars
      dl <- tryCatch(opt$par[(n_x_vars + 2):length(opt$par)],
        error = function(e) NULL
      )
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
    .sfa_keep_data(results, data_supplied)
  } else {
    stop(paste0(
      "model_name '", model_name, "' is a recognized choice for sfm() but ",
      "has no implementation branch. ",
      paste0(
        "Valid choices are: \"NHN\", \"NHN_Z\", \"NE\", \"NE_Z\", ",
        paste0(
          "\"NR\", \"THT\", \"NTN\", \"NG\", \"NNAK\", \"NU\", ",
          "\"NGE\", \"NLN\", \"NW\", \"tHN\", \"TSL\"."
        )
      )
    ), call. = FALSE)
  }
}

## OLS residuals of the frontier regression, production-oriented (multiplied
## by inefdec_n), as the maximum likelihood path stores them. The
## heteroskedastic, COLS and CMLE paths return early and used to leave them
## out, so skewness_test() told the user to refit with a version that already
## had them.
.sfm_ols_residuals <- function(Y, X, inefdec_n) {
  tryCatch(
    as.numeric(inefdec_n * stats::lm.fit(
      as.matrix(X),
      as.numeric(Y)
    )$residuals),
    error = function(e) NULL
  )
}
