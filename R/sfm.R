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
                orientation = c("output", "input"),
                frontier = c("asis", "translog"),
                inputs = NULL,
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
  ## Input-oriented inefficiency (#187) runs its own path; the default output
  ## path is untouched.
  .frontier_given <- !missing(frontier)
  orientation <- match.arg(orientation)
  frontier <- match.arg(frontier)
  if (identical(orientation, "input")) {
    return(.sfm_input(call, parent.frame(), model_name, frontier, inputs))
  }
  if (.frontier_given || !is.null(inputs)) {
    stop("sfm(): `frontier` and `inputs` describe input-oriented ",
      "inefficiency; use them with orientation = \"input\".",
      call. = FALSE
    )
  }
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
  x_x_vec <- DR1$x_x_vec
  ## Set only for the models with determinants.
  z_vars <- z_z_vec <- NULL
  fancy_vars <- DR1$fancy_vars
  fancy_vars_z <- DR1$fancy_vars_z
  n_z_vars <- DR1$n_z_vars
  N <- DR1$N
  data_z <- DR1$data_z
  if (length(unlist(form_parts)) > 3) {
    n_z_vars <- DR1$n_z_vars
    z_vars <- DR1$z_vars
    z_z_vec <- DR1$z_z_vec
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
  out <- starts_cs$out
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
    return(.sfm_cols(
      formula = formula, model_name = model_name, inefdec = inefdec,
      estimator = estimator, cols_boot = cols_boot,
      rand.cols = rand.cols, call = call, data_supplied = data_supplied,
      cols_moment = cols_moment, inefdec_n = inefdec_n,
      x_vars_vec = x_vars_vec, Y = Y, data_i_vars = data_i_vars
    ))
  }

  ## Moment-constrained maximum likelihood (Zhao and Parmeter 2022).
  if (estimator == "cmle") {
    return(.sfm_cmle(
      formula = formula, model_name = model_name,
      maxit.bobyqa = maxit.bobyqa, maxit.optim = maxit.optim,
      inefdec = inefdec, verbose = verbose, call = call,
      data_supplied = data_supplied, inefdec_n = inefdec_n,
      x_vars_vec = x_vars_vec, Y = Y, data_i_vars = data_i_vars
    ))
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
    ## Each stage names what it reads and returns what the next ones need.
    state <- list(
      model_name = model_name, data = data, robust = robust,
      c_mlqe = c_mlqe, eta = eta, alpha = alpha,
      integration = integration, .z_sigma = .z_sigma, .wts = .wts,
      inefdec_n = inefdec_n, n_x_vars = n_x_vars, x_x_vec = x_x_vec,
      z_vars = z_vars, z_z_vec = z_z_vec, start_v = start_v, Zsh = Zsh,
      i_sh = i_sh, Y = Y, data_i_vars = data_i_vars, FiMat = FiMat,
      maxit.nlminb = maxit.nlminb, maxit.optim = maxit.optim,
      start_val = start_val, use.nlminb = use.nlminb,
      use.bobyqa = use.bobyqa, start_from = start_from, z_link = z_link,
      x_vars_vec = x_vars_vec, n_z_vars = n_z_vars,
      starts_cs = starts_cs, beta_0_st = beta_0_st, beta_hat = beta_hat,
      epsilon_hat = epsilon_hat, lower_bob = lower_bob,
      start_v_nhn = start_v_nhn, maxit.bobyqa = maxit.bobyqa,
      maxit.psoptim = maxit.psoptim, PSopt = PSopt,
      optHessian = optHessian, Method = Method, verbose = verbose,
      rand.psoptim = rand.psoptim, corner = corner, het_on = het_on,
      out = out, formula = formula, inefdec = inefdec,
      keep_objective = keep_objective, call = call,
      data_supplied = data_supplied
    )
    for (stage in c(
      ".sfm_objective", ".sfm_starts", ".sfm_optimize", ".sfm_std_errors",
      ".sfm_scores"
    )) {
      made <- .call_with(stage, state)
      state[names(made)] <- made
    }
    .call_with(".sfm_results", state)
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
