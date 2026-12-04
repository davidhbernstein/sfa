## Which psfm() models are fit by maximum likelihood and can therefore hand a
## per-firm score matrix to estfun(). Every one of these sums over FIRMS, so a
## score row is a firm, not a firm-year -- see bread.sfareg() and `n_units`.
## The rest are moment-based, FE/LSDV or sequential, and have no score.
.PSFM_SCORE_MODELS <- c(
  "GTRE", "TRE", "GTRE_Z", "TRE_Z", "GTRE_FML", "TFE_WMLE", "FD",
  "PL80", "PL80_MVTN", "BC92", "K1990", "K1990modified"
)

psfm <- function(formula,
                 model_name = c(
                   "TRE_Z", "GTRE_Z", "TRE", "GTRE", "GTRE_FML", "TFE", "TFE_WMLE",
                   "FD", "GTRE_SEQ1", "GTRE_SEQ2", "SSFE", "PL80", "PL80_MVTN",
                   "BC92", "K1990", "K1990modified", "CSS", "LS",
                   "SSRE", "SSCRE", "KSS"
                 ),
                 data,
                 maxit.bobyqa = 5000,
                 maxit.nlminb = 500,
                 maxit.psoptim = 100,
                 maxit.optim = 1000,
                 REPORT = 1,
                 trace = 3,
                 pgtol = 0,
                 individual,
                 halton_num = NULL,
                 start_val = FALSE,
                 gamma = FALSE,
                 PSopt = FALSE,
                 optHessian = TRUE,
                 inefdec = TRUE,
                 Method = "L-BFGS-B",
                 verbose = FALSE,
                 rand.gtre = NULL,
                 rand.psoptim = NULL,
                 OPG_calc = FALSE,
                 estimator = c("fiml", "sml", "seq1", "seq2"),
                 collinear_action = c("start_only", "error", "warn_drop"),
                 time = NULL,
                 tfe_lambda_max = 100,
                 keep_objective = FALSE,
                 kss_L = "auto",
                 kss_smooth = "auto",
                 kss_L_max = 7L,
                 mundlak = NULL,
                 sim_type = c("halton", "sobol", "torus", "uniform"),
                 antithetics = FALSE,
                 sim_burn = NULL,
                 sim_scrambling = 0L,
                 sim_prime = NULL,
                 uhet = NULL,
                 hhet = NULL,
                 scaling = NULL,
                 vhet = NULL,
                 sim_backend = c("R", "torch"),
                 sim_device = NULL,
                 sim_dtype = NULL,
                 integration = c("quadrature", "simulate"),
                 derivatives = c("numeric", "autograd"),
                 optimizer = c("pipeline", "newton"),
                 ...) {
  .sfa_reject_dots(match.call(expand.dots = FALSE)$..., "psfm", parent.frame())
  ## call/model_name resolution moved ahead of .check_model_formula_pipes() --
  ## see sfm.R's identical fix for why.
  call <- match.call()
  model_name <- .match_model_name(model_name, eval(formals()$model_name))

  ## HETEROSKEDASTIC NOISE, for "FD" only.
  ##
  ## Wang and Ho (2010) first-difference the model, so the noise reaches the
  ## likelihood as Var(D v_i) = D diag(sigma_v,it^2) D' -- a tridiagonal
  ## matrix rather than sigma_v^2 times a fixed one. That generalisation is
  ## exact and is what the FD branch below now builds. The simulated-ML
  ## families have no such closed form once the noise varies within firm, and
  ## the moment-based and fixed-effects estimators have no sigma_v to
  ## parameterize at all, so this refuses rather than quietly ignoring the
  ## argument.
  ##
  ## WITH `vhet` NULL NOTHING CHANGES ANYWHERE IN THIS FILE.
  if (!is.null(vhet)) {
    if (!inherits(vhet, "formula")) {
      stop("psfm(): `vhet` must be a one-sided formula, e.g. ~ z1 + z2.",
        call. = FALSE
      )
    }
    if (!identical(model_name, "FD")) {
      stop("psfm(): `vhet` is implemented for model_name \"FD\" only, not ",
        dQuote(model_name), ". The first-difference likelihood carries the ",
        "noise as a covariance matrix that can be built from per-observation ",
        "variances; the simulated-ML families have no closed form once the ",
        "noise varies within a firm, and the moment-based and fixed-effects ",
        "estimators have no sigma_v in an objective at all.",
        call. = FALSE
      )
    }
  }

  .validate_sfa_call(formula, data, "psfm",
    maxit = list(
      maxit.bobyqa = maxit.bobyqa, maxit.nlminb = maxit.nlminb,
      maxit.psoptim = maxit.psoptim, maxit.optim = maxit.optim
    ),
    flags = list(
      optHessian = optHessian, PSopt = PSopt,
      inefdec = inefdec, verbose = verbose
    )
  )

  collinear_action <- match.arg(collinear_action)
  ## Draw controls for the simulated-ML models, validated as sfm() does.
  sim_type <- match.arg(sim_type)
  if (is.null(sim_burn)) sim_burn <- .SFA_CONSTANTS$HALTON_DISCARD
  if (!is.numeric(sim_burn) || length(sim_burn) != 1L || sim_burn < 0) {
    stop("`sim_burn` must be a single non-negative number.", call. = FALSE)
  }
  if (!is.logical(antithetics) || length(antithetics) != 1L || is.na(antithetics)) {
    stop("`antithetics` must be TRUE or FALSE.", call. = FALSE)
  }
  sim_ctrl <- list(sim_type = sim_type, antithetics = antithetics,
                   burn = sim_burn, scrambling = sim_scrambling, prime = sim_prime)

  ## `estimator` selects HOW the four-component GTRE model is estimated.
  estimator_supplied <- !missing(estimator)
  estimator <- .match_model_name(estimator, eval(formals()$estimator), arg = "estimator")

  if (identical(model_name, "GTRE")) {
    if (!estimator_supplied) {
      ## Same situation as the TFE rename above: an existing script asking for
      ## "GTRE" now gets a different estimator than it did.
      warning("model_name = \"GTRE\" now defaults to estimator = \"fiml\" ",
        "(full information ML via the closed-skew-normal representation). ",
        "Through sfa 1.1.3 it fitted the simulated-ML estimator, which is now ",
        "estimator = \"sml\". Pass `estimator` explicitly to silence this warning.",
        call. = FALSE
      )
    }

    ## FIML is built at a single T, so it cannot fit an unbalanced panel.
    if (identical(estimator, "fiml")) {
      ## Counted over the rows the fit will keep: data_proc() drops incomplete
      ## rows, so a panel balanced on paper can reach the FIML branch unbalanced.
      t_i <- tryCatch(
        {
          .fv <- intersect(c(all.vars(formula), individual), names(data))
          .ok <- stats::complete.cases(as.data.frame(data)[, .fv, drop = FALSE])
          as.numeric(table(as.character(data[[individual]][.ok])))
        },
        error = function(e) NULL
      )
      if (!is.null(t_i) && length(t_i) && length(unique(t_i)) != 1L) {
        if (estimator_supplied) {
          stop("estimator = \"fiml\" requires a balanced panel: the ",
            "closed-skew-normal representation is built at a single T. Found T ",
            "ranging from ", min(t_i), " to ", max(t_i), ". Use estimator = ",
            "\"sml\", which handles unbalanced panels.",
            call. = FALSE
          )
        }
        warning("Panel is unbalanced (T ranges from ", min(t_i), " to ", max(t_i),
          "), which the default estimator = \"fiml\" cannot fit. Falling back to ",
          "estimator = \"sml\" (simulated ML). Pass `estimator` explicitly to ",
          "choose deliberately.",
          call. = FALSE
        )
        estimator <- "sml"
      }
    }

    model_name <- switch(estimator,
      fiml = "GTRE_FML",
      sml  = "GTRE",
      seq1 = "GTRE_SEQ1",
      seq2 = "GTRE_SEQ2"
    )
  } else if (estimator_supplied) {
    warning("`estimator` only applies to model_name = \"GTRE\"; ignored for \"",
      model_name, "\".",
      call. = FALSE
    )
  }

  ## How TRE/TRE_Z integrate the firm effect: exactly, by adaptive
  ## Gauss-Hermite (default since 1.3.0, gap N4), or by simulation over the
  ## draws, as before. Resolved after `estimator`, so a GTRE call is refused
  ## under its resolved name. Only an EXPLICIT "quadrature" is refused for
  ## other models: the default applies to TRE/TRE_Z and means nothing elsewhere.
  integration_supplied <- !missing(integration)
  integration <- match.arg(integration)
  if (integration_supplied && identical(integration, "quadrature") &&
    !model_name %in% c("TRE", "TRE_Z")) {
    stop("integration = \"quadrature\" is implemented for model_name \"TRE\" ",
      "and \"TRE_Z\" only, not ", dQuote(model_name), ". ",
      if (model_name %in% c("GTRE", "GTRE_Z")) {
        "GTRE's firm effects are two-dimensional; estimator = \"fiml\" is its exact route."
      } else {
        "Only the simulated-likelihood models integrate a firm effect."
      },
      call. = FALSE
    )
  }
  .gh_quad <- if (identical(integration, "quadrature") && model_name %in% c("TRE", "TRE_Z")) {
    .gauss_hermite_nodes(24L)
  } else {
    NULL
  }

  ## Optional torch evaluator for the stacked simulated likelihood (GTRE by
  ## "sml", and TRE). Resolved here, after `estimator` has fixed model_name, so
  ## an inapplicable model is refused before any work is done.
  sim_backend <- match.arg(sim_backend)
  ## torch evaluates the SIMULATED likelihood. TRE/TRE_Z integrate exactly by
  ## default since 1.3.0, so asking for torch there without also asking for
  ## simulation is a contradiction, and neither request is silently dropped.
  if (identical(sim_backend, "torch") && !is.null(.gh_quad)) {
    stop("sim_backend = \"torch\" evaluates the simulated likelihood, but ",
      dQuote(model_name), " is fitted by its exact likelihood (integration = ",
      "\"quadrature\", the default since 1.3.0), which uses no draws. Pass ",
      "integration = \"simulate\" to use torch.",
      call. = FALSE
    )
  }
  .torch_setup <- .sim_torch_setup(sim_backend, sim_device, sim_dtype, model_name)

  ## Exact derivatives by autograd through the torch evaluator, and the
  ## multistart Newton optimizer they make possible (gap N3). Both opt-in.
  derivatives <- match.arg(derivatives)
  optimizer <- match.arg(optimizer)
  if (identical(derivatives, "autograd")) {
    if (is.null(.torch_setup)) {
      stop("derivatives = \"autograd\" differentiates the torch evaluator, so it ",
        "needs sim_backend = \"torch\" (implemented for \"GTRE\" with estimator = ",
        "\"sml\" and for \"TRE\" with integration = \"simulate\").",
        call. = FALSE
      )
    }
    if (!identical(.torch_setup$dtype_name, "float64")) {
      stop("derivatives = \"autograd\" needs double precision: use sim_dtype = ",
        "\"float64\" (sim_device = \"cpu\" or \"cuda\"; Apple's \"mps\" has no float64).",
        call. = FALSE
      )
    }
  }
  if (identical(optimizer, "newton") && !identical(derivatives, "autograd")) {
    stop("optimizer = \"newton\" uses exact gradients and Hessians: pass ",
      "derivatives = \"autograd\" (with sim_backend = \"torch\") as well.",
      call. = FALSE
    )
  }

  ## The meaning of model_name = "TFE" CHANGED in sfa 1.1.3.
  if (identical(model_name, "TFE")) {
    warning("model_name = \"TFE\" now fits Greene's (2005) true fixed effects MLE. ",
      "Through sfa 1.1.2 this name selected Chen, Schmidt and Wang's (2014) ",
      "within MLE, which is now model_name = \"TFE_WMLE\". Specify the name ",
      "explicitly to silence this warning.",
      call. = FALSE
    )
  }

  ## Not every estimator has a likelihood to retain; say so rather than
  ## silently returning a fit the score-based tools cannot use (gap H14).
  if (isTRUE(keep_objective) && !model_name %in% .PSFM_SCORE_MODELS) {
    warning("keep_objective = TRUE has no effect for model_name = \"", model_name,
      "\": it is not estimated by maximum likelihood, so it has no score ",
      "matrix. The models that do retain a likelihood are ",
      paste(dQuote(.PSFM_SCORE_MODELS, FALSE), collapse = ", "), ". ",
      "Score-based tools (influence_sfa(), vcov(type = \"bhhh\"), sandwich ",
      "and clustered standard errors, TIC(), vuong()) are unavailable for ",
      "this fit.",
      call. = FALSE
    )
  }

  ## A determinant block may be written as a pipe segment or as a named
  ## argument, and the named one is spliced into its pipe position here, so
  ## everything below this line sees one canonical formula and no likelihood,
  ## data_proc() tier or bounds section had to change.
  ##
  ## PIPES ARE UNCHANGED. With no named argument given this returns `formula`
  ## itself -- the identical object -- so an existing pipe call does not enter
  ## the new path at all and cannot be affected by it.
  formula <- .sfa_splice_het_formula(formula, model_name, list(uhet = uhet, hhet = hhet, scaling = scaling),
                                     "psfm")
  .check_model_formula_pipes(formula, model_name)
  .check_optim_method(Method)

  ## Accept an ordinary data.frame (or tibble/data.table) as well as a
  ## plm::pdata.frame.
  data <- .as_panel_data(data, individual, time)

  ## Mundlak adjustment terms (L10). Applied HERE, before data_proc() builds
  ## any design matrix, because the whole point is that it widens the frontier
  ## rather than changing the likelihood -- so every model_name that has a
  ## frontier gets it for free, and none of the branches below need to know.
  if (!is.null(mundlak)) {
    if (model_name %in% c("TFE", "TFE_WMLE", "FD", "SSFE")) {
      stop("psfm(): `mundlak` is for models that treat the firm effect as ",
        "random. model_name \"", model_name, "\" differences or dummies the ",
        "effect out, so the group means are collinear with what it has ",
        "already removed and add nothing.",
        call. = FALSE
      )
    }
    .mund <- .apply_mundlak(formula, data,
      id = as.character(data[[individual]]),
      mundlak = mundlak, verbose = verbose
    )
    formula <- .mund$formula
    data <- .mund$data
    if (isTRUE(verbose)) {
      message("mundlak: added ", paste(.mund$added, collapse = ", "))
    }
  }

  ## Pre-estimation collinearity check for the models whose starting values
  ## come from plm(..., model = "random").
  .hr_uses_re_start <- !(model_name %in% c("TFE", "TFE_WMLE", "FD", "SSFE", "PL80", "BC92", "K1990", "K1990modified")) &&
    isFALSE(is.numeric(start_val))
  collinear_chk <- NULL
  if (.hr_uses_re_start) {
    fx_probe <- tryCatch(stats::formula(Formula::Formula(formula), lhs = 1, rhs = 1),
      error = function(e) NULL
    )
    if (!is.null(fx_probe)) {
      collinear_chk <- tryCatch(.check_collinearity(fx_probe, data, individual),
        error = function(e) NULL
      )
    }

    if (!is.null(collinear_chk) && length(collinear_chk$between_drop)) {
      if (identical(collinear_action, "error")) {
        stop(.collinearity_message(collinear_chk, "error"), call. = FALSE)
      }

      if (identical(collinear_action, "warn_drop")) {
        ## Dropping from the MODEL is only expressible at TERM granularity. A
        ## factor whose dummies are only PARTLY collinear -- factor(year) in an
        ## unbalanced panel is the common case -- cannot be removed wholesale
        ## without discarding identified columns too, so those are left in the
        ## formula and handled as "start_only" instead. Previously this branch
        ## silently did nothing at all for such terms.
        drop_terms <- .terms_for_columns(fx_probe, data, collinear_chk$between_drop)
        if (length(drop_terms)) {
          .tf <- stats::terms(fx_probe)
          keep <- setdiff(attr(.tf, "term.labels"), drop_terms)
          fx_probe <- stats::reformulate(if (length(keep)) keep else "1",
            response = fx_probe[[2L]], intercept = attr(.tf, "intercept") == 1L
          )
          environment(fx_probe) <- environment(formula)
          ## Only the frontier changes: the variance segments after the first
          ## pipe are carried over as they were, not dropped with it.
          .FF <- Formula::Formula(formula)
          .nrhs <- length(.FF)[2L]
          formula <- if (.nrhs > 1L) {
            .segs <- vapply(seq.int(2L, .nrhs), function(k) {
              paste(deparse(stats::formula(.FF, lhs = 0, rhs = k)[[2L]], width.cutoff = 500L),
                collapse = " ")
            }, character(1))
            .f <- stats::as.formula(paste(
              paste(deparse(fx_probe, width.cutoff = 500L), collapse = " "),
              paste("|", .segs, collapse = " ")
            ))
            environment(.f) <- environment(formula)
            .f
          } else {
            fx_probe
          }
          collinear_chk <- tryCatch(.check_collinearity(fx_probe, data, individual),
            error = function(e) NULL
          )
        }
        if (is.null(collinear_chk) || !length(collinear_chk$between_drop)) {
          warning(.collinearity_message(
            list(
              pooled_cols = NA, pooled_rank = NA, between_cols = NA,
              between_rank = NA, between_condition_number = NA_real_,
              between_drop = drop_terms
            ), "warn_drop"
          ), call. = FALSE)
          collinear_chk <- NULL ## handled here; nothing left for start_panel
        } else {
          warning(.collinearity_message(collinear_chk, "warn_drop_partial"), call. = FALSE)
          ## start_panel() would otherwise repeat essentially this warning.
          collinear_chk$already_warned <- TRUE
        }
      }
    }
  }

  DR1 <- data_proc(formula, data, model_name, individual, inefdec)

  if (1 == 1) {
    formula <- DR1$formula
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
    if (length(unlist(form_parts)) > 4) { ## might need to incorporate this above
      formula_zp <- DR1$formula_zp
      intercept_zp <- DR1$intercept_zp
      n_zp_vars <- DR1$n_zp_vars
      zp_vars <- DR1$zp_vars
      zp_vars_vec <- DR1$zp_vars_vec
      zp_zp_vec <- DR1$zp_zp_vec
    }

    ## Pitt and Lee (1981) Model III -- the multivariate truncated normal
    ## likelihood from their Appendix 2.
    if (identical(model_name, "PL80_MVTN")) {
      return(.psfm_pl_mvtn(
        data = data, y_var = y_var, x_vars_vec = x_vars_vec,
        individual = individual, inefdec_n = inefdec_n,
        maxit.optim = maxit.optim, Method = Method, optHessian = optHessian,
        start_val = start_val, verbose = verbose, call = call,
        formula = formula, keep_objective = keep_objective
      ))
    }

    ## Kneip, Sickles and Song (2012). The temporal basis and its dimension are
    ## both estimated, where CSS assumes {1, t, t^2} and LS assumes L = 1.
    if (model_name == "KSS") {
      Start.Time <- start.time()
      data <- data[rownames(data_x), , drop = FALSE]
      su <- .classical_panel_setup(formula_x, data, individual, time, y_var, model_name)
      KS <- .fit_kss(su$y, su$X, su$id, su$t, kss_L, kss_smooth, kss_L_max)
      SC <- .classical_panel_scores(KS$alpha_it, su$t, inefdec)
      End.Time <- end.time(Start.Time)

      out <- matrix(0, nrow = 3, ncol = length(KS$beta))
      rownames(out) <- c("par", "st_err", "t-val")
      colnames(out) <- names(KS$beta)
      out[1, ] <- KS$beta
      out[2, ] <- KS$se
      out[3, ] <- out[1, ] / out[2, ]

      results <- list(
        t(out), End.Time, model_name, formula, data, KS$alpha_it,
        SC$u_hat, SC$exp_u_hat,
        .out_row(out, "par"), .out_row(out, "st_err"), .out_row(out, "t-val"), call
      )
      class(results) <- "sfareg"
      names(results) <- c(
        "out", "total_time", "model_name", "formula", "data", "alpha_hat",
        "u_hat", "exp_u_hat",
        "coefficients", "std.errors", "t.values", "call"
      )
      results$inefdec <- isTRUE(inefdec)
      results$nobs <- length(su$y)
      results$sigma_v <- sqrt(KS$sigma2)
      results$residuals <- KS$residuals
      results$df.residual <- KS$df
      results$frontier_alpha <- SC$frontier
      results$kss <- list(
        L = KS$L, kappa = KS$kappa, basis = KS$basis, loadings = KS$loadings,
        eigenvalues = KS$eigenvalues, iterations = KS$iterations,
        converged = KS$converged
      )
      return(results)
    }

    ## Schmidt and Sickles (1984) random effects and correlated random effects.
    ## Like SSFE and CSS/LS these are not maximum likelihood and carry no $opt.
    if (model_name %in% c("SSRE", "SSCRE")) {
      Start.Time <- start.time()
      data <- data[rownames(data_x), , drop = FALSE]
      RE <- .fit_ss_re(formula_x, data, individual, model_name, inefdec)
      End.Time <- end.time(Start.Time)

      out <- matrix(0, nrow = 3, ncol = length(RE$beta))
      rownames(out) <- c("par", "st_err", "t-val")
      colnames(out) <- names(RE$beta)
      out[1, ] <- RE$beta
      out[2, ] <- RE$se[names(RE$beta)]
      out[3, ] <- out[1, ] / out[2, ]

      results <- list(
        t(out), End.Time, model_name, formula, data, RE$alpha_i,
        RE$u_hat, RE$exp_u_hat,
        .out_row(out, "par"), .out_row(out, "st_err"), .out_row(out, "t-val"), call
      )
      class(results) <- "sfareg"
      names(results) <- c(
        "out", "total_time", "model_name", "formula", "data", "alpha_hat",
        "u_hat", "exp_u_hat",
        "coefficients", "std.errors", "t.values", "call"
      )
      results$inefdec <- isTRUE(inefdec)
      results$nobs <- nrow(data)
      results$theta <- RE$theta
      results$ercomp <- RE$ercomp
      results$plm_fit <- RE$plm_fit
      if (length(RE$mundlak)) results$mundlak_terms <- RE$mundlak
      return(results)
    }

    ## Cornwell, Schmidt and Sickles (1990) and Lee and Schmidt (1993): classical
    ## time-varying fixed-effects frontiers. Neither is maximum likelihood, so
    ## neither carries an $opt component and logLik()/AIC()/BIC() return NA.
    if (model_name %in% c("CSS", "LS")) {
      Start.Time <- start.time()
      ## data_proc2() has not run yet -- these estimators do not use the ML
      ## starting values and running start_panel() first only produces
      ## collinearity warnings about a regression they never touch -- so take
      ## its row filter here.
      data <- data[rownames(data_x), , drop = FALSE]
      setup <- .classical_panel_setup(formula_x, data, individual, time, y_var, model_name)
      FT <- if (identical(model_name, "CSS")) {
        .fit_css90(setup, inefdec)
      } else {
        .fit_ls93(setup, inefdec)
      }
      SC <- .classical_panel_scores(FT$alpha_it, setup$t, inefdec)
      End.Time <- end.time(Start.Time)

      out <- matrix(0, nrow = 3, ncol = length(FT$beta))
      rownames(out) <- c("par", "st_err", "t-val")
      colnames(out) <- names(FT$beta)
      out[1, ] <- FT$beta
      out[2, ] <- FT$se
      out[3, ] <- out[1, ] / out[2, ]

      results <- list(
        t(out), End.Time, model_name, formula, data, FT$alpha_it,
        SC$u_hat, SC$exp_u_hat,
        .out_row(out, "par"), .out_row(out, "st_err"), .out_row(out, "t-val"), call
      )
      class(results) <- "sfareg"
      names(results) <- c(
        "out", "total_time", "model_name", "formula", "data", "alpha_hat",
        "u_hat", "exp_u_hat",
        "coefficients", "std.errors", "t.values", "call"
      )
      results$inefdec <- isTRUE(inefdec)
      results$nobs <- length(setup$y)
      results$sigma_v <- sqrt(FT$sigma2)
      results$residuals <- FT$residuals
      results$df.residual <- FT$df
      results$frontier_alpha <- SC$frontier
      if (identical(model_name, "CSS")) {
        results$theta <- FT$theta
      } else {
        results$delta <- FT$delta
        results$alpha_i <- FT$alpha
        results$ls_iterations <- FT$iterations
        results$ls_converged <- FT$converged
      }
      return(results)
    }

    Start_Panel <- start_panel(formula_x, data, model_name, start_val, intercept, x_vars_vec,
      individual = individual, collinear_chk = collinear_chk, inefdec_n = inefdec_n
    )

    alpha_hat <- Start_Panel$alpha_hat
    beta_0 <- Start_Panel$beta_0
    beta_0_st <- Start_Panel$beta_0_st
    beta_hat <- Start_Panel$beta_hat
    beta_se <- Start_Panel$beta_se
    beta_se_named <- Start_Panel$beta_se_named
    epsilon_hat <- Start_Panel$epsilon_hat
    exp_eta <- Start_Panel$exp_eta
    exp_u <- Start_Panel$exp_u
    lambda <- Start_Panel$lambda
    out <- Start_Panel$out
    plm_gtre <- Start_Panel$plm_gtre
    sfa_alp <- Start_Panel$sfa_alp
    sfa_eps <- Start_Panel$sfa_eps
    sigma <- Start_Panel$sigma
    sigma_h <- Start_Panel$sigma_h
    sigma_r <- Start_Panel$sigma_r
    sigma_u <- Start_Panel$sigma_u
    sigma_v <- Start_Panel$sigma_v
    start_v <- Start_Panel$start_v
    plm_tfe <- Start_Panel$plm_tfe
    plm_fd <- Start_Panel$plm_fd

    DR2 <- data_proc2(
      data, data_x, fancy_vars, fancy_vars_z, data_z, y_var,
      x_vars_vec, halton_num, individual, N, model_name, rand.gtre,
      sim_ctrl = sim_ctrl, fancy_vars_zp = DR1$fancy_vars_zp, data_zp = DR1$data_zp
    )

    data <- DR2$data
    Y <- DR2$Y
    data_i_vars <- DR2$data_i_vars
  }

  if (model_name %in% c("GTRE", "TRE")) {
    R <- DR2$R
    R_H <- DR2$R_H
    indiv <- DR2$indiv
    t <- DR2$t
    data_i <- DR2$data_i
    eps <- DR2$eps
    R_h1 <- DR2$R_h1
    R_h2 <- DR2$R_h2
    data_x <- DR2$data_x

    ## ---- stacked copies for the vectorized likelihood ---------------------
    ## Built once per fit from the same per-firm lists.
    .yv <- unlist(lapply(Y, function(m) m[, 1L]))
    .Xall <- do.call(rbind, data_i_vars)
    .gid <- rep(seq_len(N), times = vapply(Y, nrow, integer(1)))
    ## Per-firm draw matrices, stacked to one row per OBSERVATION. Each
    ## R_h1[[ii]] is t_i x R with its rows identical (a firm reuses its draws
    ## across its own periods), so row 1 is that firm's block.
    ##
    ## These used to be a single length-R vector taken from firm 1, which was
    ## correct only while every firm shared one block. Since firms now get
    ## independent blocks (gap J1) the vectorized path has to index by firm, or
    ## it silently evaluates a different likelihood from the loop path.
    .D1 <- do.call(rbind, lapply(R_h1, function(m) m[1, ]))
    .D2 <- do.call(rbind, lapply(R_h2, function(m) m[1, ]))
    .H1 <- .D1[.gid, , drop = FALSE]
    .H2 <- .D2[.gid, , drop = FALSE]

    fn_1_loop <- function(x, per_obs = FALSE) {
      if (model_name == "GTRE") {
        x_x_vec <- x[5:as.numeric(n_x_vars + 4)]
      }
      if (model_name == "TRE") {
        x_x_vec <- x[4:as.numeric(n_x_vars + 3)]
      }
      fn1 <- function(ii) {
        if (model_name == "GTRE") {
          eps_neg <- eps
          eps_neg[[ii]] <- Y[[ii]] + x[3] * R_h1[[ii]] + x[4] * R_h2[[ii]] * inefdec_n
        }

        if (model_name == "GTRE") {
          eps[[ii]] <- Y[[ii]] - x[3] * R_h1[[ii]] + x[4] * R_h2[[ii]] * inefdec_n
        }
        if (model_name == "TRE") {
          ## The draw term follows the orientation, so that a cost fit of -y is
          ## exactly the mirror of the production fit of y (A108): alpha is
          ## symmetric, but a finite set of draws is not.
          eps[[ii]] <- Y[[ii]] - inefdec_n * x[3] * R_h1[[ii]]
        }

        ## Single matrix multiply instead of n_x_vars separate Ti x R
        ## temporary matrices/subtractions.
        frontier_mean <- as.vector(data_i_vars[[ii]] %*% x_x_vec)
        eps[[ii]] <- eps[[ii]] - frontier_mean

        if (model_name == "GTRE") {
          eps_neg[[ii]] <- eps_neg[[ii]] - frontier_mean

          eps_neg[[ii]] <- inefdec_n * eps_neg[[ii]]
          z1_neg <- eps_neg[[ii]] / x[2]
          z2_neg <- -eps_neg[[ii]] * x[1] / x[2]
        }

        eps[[ii]] <- inefdec_n * eps[[ii]]
        z0 <- 2 / x[2]
        z1 <- eps[[ii]] / x[2]
        z2 <- -eps[[ii]] * x[1] / x[2]
        z1[z1 > .SFA_CONSTANTS$CLIP_Z1_UPPER] <- .SFA_CONSTANTS$CLIP_Z1_UPPER
        z1[z1 < .SFA_CONSTANTS$CLIP_Z1_LOWER] <- .SFA_CONSTANTS$CLIP_Z1_LOWER
        z2[z2 > .SFA_CONSTANTS$CLIP_Z2_UPPER] <- .SFA_CONSTANTS$CLIP_Z2_UPPER
        z2[z2 < .SFA_CONSTANTS$CLIP_Z2_LOWER] <- .SFA_CONSTANTS$CLIP_Z2_LOWER

        prod_vec_n0 <- log(max(mean(.col_prods(
          z0 * dnorm(z1) * pmax(pnorm(z2), eps[[ii]] * 0 + .Machine$double.xmin)
        )), .Machine$double.xmin))
        if (model_name == "TRE") {
          prod_vec_n <- prod_vec_n0
        }
        if (model_name == "GTRE") {
          prod_vec_n1 <- log(max(mean(.col_prods(
            z0 * dnorm(z1_neg) * pmax(pnorm(z2_neg), eps_neg[[ii]] * 0 + .Machine$double.xmin)
          )), .Machine$double.xmin))

          ## Antithetic halves average on the DENSITY scale. This read
          ## 0.5 * (prod_vec_n0 + prod_vec_n1), the geometric mean, which
          ## AM-GM puts strictly below the arithmetic one whenever the two
          ## halves differ -- a finite-R downward bias, not an asymptotic
          ## error. Raised by Chris Parmeter, 2026-09-28.
          prod_vec_n <- .log_mean_exp2(prod_vec_n0, prod_vec_n1)
        }

        return(-prod_vec_n)
      }

      fn1_apply <- unlist(lapply(1:N, fn1))
      if (isTRUE(per_obs)) return(-fn1_apply)
      fn1_apply[is.nan(fn1_apply)] <- sqrt(.SFA_CONSTANTS$MAX_VALUE / length(x))
      fn1_apply[is.infinite(fn1_apply)] <- sqrt(.SFA_CONSTANTS$MAX_VALUE / length(x))

      return(sum(fn1_apply[is.finite(fn1_apply)]))
    }

    ## Vectorized equivalent: one dnorm/pnorm pair over the whole stacked (n x
    ## R) matrix instead of N pairs over Ti x R blocks.
    fn_1_vec <- function(x, per_obs = FALSE) {
      x_x_vec <- if (model_name == "GTRE") {
        x[5:as.numeric(n_x_vars + 4)]
      } else {
        x[4:as.numeric(n_x_vars + 3)]
      }
      lam <- x[1]
      sig <- x[2]
      if (!is.finite(lam) || !is.finite(sig) || sig <= 0) {
        return(if (isTRUE(per_obs)) rep(-sqrt(.SFA_CONSTANTS$MAX_VALUE), N) else sqrt(.SFA_CONSTANTS$MAX_VALUE))
      }

      base <- .yv - as.vector(.Xall %*% x_x_vec)
      ## `base` is length n and the draw matrices are n x R, so adding them
      ## recycles down each column -- which is the observation-wise pairing
      ## wanted, and replaces the outer() that assumed shared draws.
      ## TRE's draw term follows the orientation, as in fn_1_loop() (A108):
      ## after the final `* inefdec_n` the error is inefdec_n * (y - X b) -
      ## sigma_r * draw. This read `-x[3] * .H1`, which A108 fixed in the loop
      ## but not here, so the two paths disagreed on every cost-frontier TRE
      ## fit (by about 0.2 per firm at R = 40).
      c_pos <- if (model_name == "GTRE") -x[3] * .H1 + x[4] * .H2 * inefdec_n else -inefdec_n * x[3] * .H1
      ll <- .gtre_sim_logdens((base + c_pos) * inefdec_n, lam, sig, .gid, N)

      if (model_name == "GTRE") {
        ## Second half of the +/- r mixture: r is symmetric, so the simulated
        ## density averages the draw and its reflection -- on the DENSITY
        ## scale. This line read 0.5 * (ll + ...), which averages the LOGS and
        ## so returns the geometric mean, contradicting the sentence above it.
        c_neg <- x[3] * .H1 + x[4] * .H2 * inefdec_n
        ll <- .log_mean_exp2(ll, .gtre_sim_logdens((base + c_neg) * inefdec_n, lam, sig, .gid, N))
      }
      if (isTRUE(per_obs)) return(unname(ll))
      ll[!is.finite(ll)] <- -sqrt(.SFA_CONSTANTS$MAX_VALUE / length(x))
      -sum(ll[is.finite(ll)])
    }

    ## torch: the same stacked likelihood as fn_1_vec, evaluated on the device
    ## chosen by .sim_torch_setup(). The draws are moved there once, here.
    if (!is.null(.torch_setup)) {
      .tprep <- .sim_torch_prep(.torch_setup, .yv, .Xall, .H1,
        if (model_name == "GTRE") .H2 else NULL, .gid, N)
      fn_1_torch <- function(x, per_obs = FALSE) {
        if (!all(is.finite(x)) || x[2] <= 0) {
          return(if (isTRUE(per_obs)) rep(-sqrt(.SFA_CONSTANTS$MAX_VALUE), N) else sqrt(.SFA_CONSTANTS$MAX_VALUE))
        }
        ll <- .gtre_sim_ll_torch(x, .tprep, model_name, inefdec_n, n_x_vars)
        if (isTRUE(per_obs)) return(ll)
        ll[!is.finite(ll)] <- -sqrt(.SFA_CONSTANTS$MAX_VALUE / length(x))
        -sum(ll)
      }
    }

    ## integration = "quadrature" (TRE only): the exact likelihood, the same
    ## integral as fn_1_vec without the draws.
    fn_1_quad <- function(x, per_obs = FALSE) {
      if (!all(is.finite(x)) || x[2] <= 0) {
        return(if (isTRUE(per_obs)) rep(-sqrt(.SFA_CONSTANTS$MAX_VALUE), N) else sqrt(.SFA_CONSTANTS$MAX_VALUE))
      }
      e <- inefdec_n * (.yv - as.vector(.Xall %*% x[4:as.numeric(n_x_vars + 3)]))
      ll <- .tre_quad_loglik(e, .gid, N, x[1], x[2], x[3], .gh_quad)
      if (isTRUE(per_obs)) return(ll)
      ll[!is.finite(ll)] <- -sqrt(.SFA_CONSTANTS$MAX_VALUE / length(x))
      -sum(ll)
    }

    fn_1 <- function(x, per_obs = FALSE) {
      if (!is.null(.gh_quad)) return(fn_1_quad(x, per_obs))
      if (!is.null(.torch_setup)) return(fn_1_torch(x, per_obs))
      if (isTRUE(getOption("sfa.gtre_vectorized", FALSE))) fn_1_vec(x, per_obs) else fn_1_loop(x, per_obs)
    }

    Start.Time <- start.time()

    ## ---- phased start: efficiency block first.
    if (isTRUE(getOption("sfa.phased_start", FALSE))) {
      ## Efficiency block, then the frontier intercept: for GTRE the layout is
      ## (lambda, sigma, sigma_r, sigma_h, beta_0, x...).
      .eff_idx <- if (model_name == "GTRE") 1:4 else 1:3
      .int_idx <- if (isTRUE(intercept == 1)) max(.eff_idx) + 1L else NULL
      start_v <- .phased_start(
        fn = fn_1, start_v = start_v, idx = .eff_idx,
        int_idx = .int_idx, lower = .SFA_CONSTANTS$MIN_POSITIVE,
        grid = c(0.5, 0.75, 1.5, 2), verbose = verbose
      )
    }

    ## Exact gradient and Hessian of fn_1 by autograd (derivatives = "autograd").
    .ad <- if (identical(derivatives, "autograd")) {
      .sim_torch_autograd(.tprep, model_name, inefdec_n, n_x_vars)
    } else {
      NULL
    }
    .newton <- NULL

    if (identical(optimizer, "newton")) {
      ## Multistart Newton in place of the three-stage pipeline. Only the
      ## scales are bounded (at the same floor as lower.start()).
      .k0 <- if (model_name == "GTRE") 4L else 3L
      .lo <- c(rep(.0000001, .k0), rep(-Inf, length(start_v) - .k0))
      .newton <- .sfa_newton_multistart(fn_1, .ad$gr, .ad$he,
        starts = .sfa_newton_starts_panel(start_v, model_name),
        lower = .lo, maxit = maxit.nlminb, optHessian = optHessian
      )
      if (is.null(.newton)) {
        stop("optimizer = \"newton\": no starting point gave a finite objective. ",
          "Try optimizer = \"pipeline\" (the default).",
          call. = FALSE
        )
      }
      opt <- .newton$opt
      start_feval <- opt$value
      End.Time <- end.time(Start.Time)
    } else {
      Lower.Start <- lower.start(start_v, model_name, differ = 3)
      Opt.Bobyqa <- opt.bobyqa(fn = fn_1, start_v = start_v, lower.bobyqa = Lower.Start$lower1, maxit.bobyqa = maxit.bobyqa, bob.TF = TRUE, verbose = verbose)
      start_v <- Opt.Bobyqa$start_v
      start_feval <- Opt.Bobyqa$start_feval
      bob1 <- Opt.Bobyqa$bob1

      Lower.Start <- lower.start(start_v, model_name, differ = 2)
      Opt.Psoptim <- opt.psoptim(
        fn = fn_1, start_v = start_v, lower.psoptim = Lower.Start$lower1,
        rand.psoptim = rand.psoptim, upper.psoptim = Lower.Start$upper1, maxit.psoptim, psopt.TF = PSopt,
        verbose = verbose
      )
      start_v <- Opt.Psoptim$start_v
      start_feval <- Opt.Psoptim$start_feval
      opt00 <- Opt.Psoptim$opt00

      Lower.Start <- lower.start(start_v, model_name, differ = 0.5)
      Opt.Optim <- opt.optim(
        fn = fn_1, start_v = start_v, lower.optim = Lower.Start$lower1, upper.optim = Lower.Start$upper1_open,
        maxit.optim = maxit.optim, opt.TF = optHessian, method = Method, optHessian = optHessian, verbose = verbose,
        gr = .ad$gr, hess_fn = .ad$he
      )
      start_v <- Opt.Optim$start_v
      start_feval <- Opt.Optim$start_feval
      opt <- Opt.Optim$opt

      End.Time <- end.time(Start.Time)

      if (optHessian == FALSE & PSopt == FALSE) {
        opt <- .as_optim(bob1)
        st_err <- rep(NA, length(opt$par))
      }

      if (optHessian == FALSE & PSopt == TRUE) {
        opt <- opt00
        st_err <- rep(NA, length(opt$par))
      }
    }
    ## A single-precision evaluator finds the optimum, but its rounding error
    ## (~1e-6 per firm) is magnified by the finite-difference Hessian: standard
    ## errors moved by up to 16% in testing. So the reported log-likelihood and
    ## the Hessian are re-evaluated in double precision at the same point, by
    ## the R stacked path over the same draws.
    if (!is.null(.torch_setup) && identical(.torch_setup$dtype_name, "float32")) {
      opt$value <- fn_1_vec(opt$par)
      if (isTRUE(optHessian)) {
        .h64 <- tryCatch(stats::optimHess(opt$par, fn_1_vec), error = function(e) NULL)
        opt$hessian <- if (is.null(.h64) || !all(is.finite(.h64))) {
          matrix(NA_real_, length(opt$par), length(opt$par))
        } else {
          .h64
        }
      }
    }

    out <- matrix(0, nrow = 3, ncol = length(start_v))
    rownames(out) <- c("par", "st_err", "t-val")
    colnames(out) <- if (model_name == "GTRE") {
      c("lambda", "sigma", "sigr", "sigh", colnames(data_x))
    } else {
      c("lambda", "sigma", "sigr", colnames(data_x))
    }

    st_err <- if (.hessian_unusable(opt$hessian) | optHessian == FALSE) {
      rep(NA, length(opt$par))
    } else {
      ## A singular but non-zero Hessian made solve() error and discard a
      ## finished panel fit; the tryCatch keeps the fit (A65).
      tryCatch(suppressWarnings(.sfa_se_from_var(diag(solve(opt$hessian)))),
        error = function(e) rep(NA_real_, length(opt$par))
      )
    }
    t_val <- opt$par / st_err
    out[1, ] <- opt$par
    out[2, ] <- st_err
    out[3, ] <- t_val

    ## suppressWarnings() above discards R's own "NaNs produced", which was the
    ## only signal that a standard error had gone missing (A65).
    .sm <- if (optHessian == TRUE) {
      .se_missing_report(out["st_err", ], colnames(out), opt$hessian,
        paste0("psfm(model_name = \"", model_name, "\"): ")
      )
    } else {
      NULL
    }
    if (!is.null(.sm)) warning(.sm$message, call. = FALSE)

    ## TE Measurements : GTRE
    if (model_name == "GTRE") {
      beta <- opt$par[-c(1:4)]
      lamb <- opt$par[1]
      sig <- opt$par[2]
      sig_u <- (lamb * sig) / sqrt(1 + lamb^2)
      sig_v <- sig_u / lamb
      sig_r <- opt$par[3]
      sig_h <- opt$par[4]

      ## Residuals per firm, production-oriented and NOT clamped: e_it =
      ## alpha_i - h_i + v_it - u_it is positive for a sizeable share of
      ## observations under the model itself (A95).
      e_i <- as.list(rep(0, N))
      for (i in seq_len(N)) {
        e_i[[i]] <- inefdec_n * (Y[[i]][, 1] - rowSums(t(t(data_i_vars[[i]]) * beta)))
      }
      .te <- .gtre_csn_te(e_i, t, sig_u, sig_v, sig_r, sig_h)
      H <- .te$H
      U <- .te$U
    }
    ## TE Measurements : TRE
    if (model_name == "TRE") {
      beta <- opt$par[-c(1:3)]
      lamb <- opt$par[1]
      sig <- opt$par[2]
      sig_u <- (lamb * sig) / sqrt(1 + lamb^2)
      sig_v <- sig_u / lamb

      sig_r <- opt$par[3]
      ## The TRE posterior, integrating over alpha_i (A96): not a plug-in
      ## firm mean with a clamp.
      eps_hat <- inefdec_n * (data[, y_var] - rowSums(t(t(data[, c(x_vars_vec)]) * beta)))
      .te <- .tre_posterior_te(eps_hat, data[, individual], sig_u, sig_v, sig_r)
      U <- .te$U
      u_hat <- .te$u
    }

    # cor(U,exp(-p_data_trial$u))
    # cor(H,exp(-unique(p_data_trial$h) ))

    if (model_name == "GTRE") {
      results <- list(t(out), c(opt), data, End.Time, start_v, model_name, formula, U, H, .out_row(out, "par"), .out_row(out, "st_err"), .out_row(out, "t-val"), call)
      class(results) <- "sfareg"
      names(results) <- c("out", "opt", "data", "total_time", "start_v", "model_name", "formula", "U", "H", "coefficients", "std.errors", "t.values", "call")
      results$inefdec <- isTRUE(inefdec)
      ## Appended, not rebuilt: re-listing a long value vector against a
      ## long name vector to add one field is how a misalignment gets in.
      if (!is.null(.sm)) results$se_unresolved <- .sm
    }
    if (model_name == "TRE") {
      results <- list(t(out), c(opt), data, End.Time, start_v, model_name, formula, U, .out_row(out, "par"), .out_row(out, "st_err"), .out_row(out, "t-val"), call)
      class(results) <- "sfareg"
      names(results) <- c("out", "opt", "data", "total_time", "start_v", "model_name", "formula", "U", "coefficients", "std.errors", "t.values", "call")
      results$inefdec <- isTRUE(inefdec)
      results$u_hat <- u_hat   # E[u_it | e_i], same posterior as U
      ## Appended, not rebuilt: re-listing a long value vector against a
      ## long name vector to add one field is how a misalignment gets in.
      if (!is.null(.sm)) results$se_unresolved <- .sm
    }

    ## A persistent scale on the zero boundary. Reported, not suppressed: it is
    ## frequently the correct MLE rather than a failure -- see
    ## .panel_scale_at_bound() for the measurement behind that claim.
    if (model_name == "GTRE") {
      .pv <- out["par", ]
      .ref <- tryCatch(unname(.pv[["sigma"]]), error = function(e) NA_real_)
      .sh <- tryCatch(unname(.pv[["sigh"]]), error = function(e) NA_real_)
      .sr <- tryCatch(unname(.pv[["sigr"]]), error = function(e) NA_real_)
      results <- .report_panel_boundary(results, model_name, .sh, .sr, .ref)
    }

    ## Retained so sfa_diagnostics() can profile the likelihood after the fact,
    ## and so the simulated log-likelihood can be evaluated at parameter values
    ## other than the optimum -- which is what a profile in sigh needs.
    if (isTRUE(keep_objective)) results$objective <- fn_1
    if (isTRUE(keep_objective)) results$n_units <- N
    ## Which evaluator produced the fit, so a single-precision GPU fit is
    ## never mistaken for a double-precision one.
    results$sim_backend <- if (is.null(.torch_setup)) {
      list(backend = "R", device = "cpu", dtype = "float64")
    } else {
      list(backend = "torch", device = .torch_setup$device, dtype = .torch_setup$dtype_name)
    }
    if (model_name == "TRE") results$integration <- integration
    results$derivatives <- derivatives
    results$optimizer <- optimizer
    if (!is.null(.newton)) {
      results$newton <- list(starts = .newton$starts, chosen = .newton$chosen,
                             start_points = .newton$start_points)
    }

    return(results)
  }
  if (model_name == "GTRE_Z") {
    ## Default starting values for variance equations
    delta <- rep(0.1, length(z_vars))
    delta_p <- rep(0.1, length(zp_vars))

    ## Starting vector
    if (isTRUE(is.numeric(start_val))) {
      start_v <- start_val
    } else {
      start_v <- if (is.na(beta_0_st)) {
        unname(c(sigma_v, sigma_r, beta_hat, delta, delta_p))
      } else {
        unname(c(sigma_v, sigma_r, beta_0, beta_hat, delta, delta_p))
      }
    }

    ## Output label matrix
    out <- matrix(0, nrow = 3, ncol = length(start_v))
    rownames(out) <- c("par", "st_err", "t-val")
    colnames(out) <- c("sigv", "sigr", colnames(data[, x_vars_vec, drop = FALSE]), z_vars, zp_vars)

    ## Number of simulation draws
    R <- if (isTRUE(is.numeric(halton_num))) halton_num else ceiling(sqrt(nrow(data))) + 100

    ## Halton draws
    ## One INDEPENDENT block of draws per firm, randomized by shift rather
    ## than by permutation -- see .gtre_halton_draws() for why both changed
    ## (gaps J1 and J2). R_H is firm 1's block, kept for the returned object.
    draw_list <- do.call(.gtre_halton_draws, c(list(N = N, R = R, rand.gtre = rand.gtre), sim_ctrl))
    R_H <- draw_list[[1L]]

    ## Build firm-level lists
    indiv <- noquote(as.vector(unique(data[, individual])))
    t_vec <- rep(0, N)

    data_i <- vector("list", N)
    Y <- vector("list", N)
    data_i_vars <- vector("list", N)
    data_z_vars <- vector("list", N)
    data_zp_vars <- vector("list", N)
    R_h1 <- vector("list", N)
    R_h2 <- vector("list", N)

    for (ii in seq_len(N)) {
      data_i[[ii]] <- data[which(data[, individual] == indiv[ii]), , drop = FALSE]
      t_vec[ii] <- nrow(data_i[[ii]])
      Di <- draw_list[[ii]]
      R_h1[[ii]] <- t(matrix(rep(Di[, 1], t_vec[[ii]]), R, t_vec[[ii]]))
      R_h2[[ii]] <- abs(t(matrix(rep(Di[, 2], t_vec[[ii]]), R, t_vec[[ii]])))
      Y[[ii]] <- matrix(rep(data_i[[ii]][, y_var], R), t_vec[[ii]], R)
      ## Stored as plain numeric matrices (not data.frames): fn() is called
      ## thousands of times during optimization.
      data_i_vars[[ii]] <- as.matrix(data_i[[ii]][, x_vars_vec, drop = FALSE])
      data_z_vars[[ii]] <- as.matrix(data_i[[ii]][, z_vars, drop = FALSE])
      data_zp_vars[[ii]] <- as.matrix(data_i[[ii]][, zp_vars, drop = FALSE])
    }

    prep <- list(
      data         = data,                  n_z_vars     = length(z_vars),   t            = t_vec,
      individual   = individual,            n_zp_vars    = length(zp_vars),  data_i       = data_i,
      y_var        = y_var,                 N            = N,                Y            = Y,
      x_vars_vec   = x_vars_vec,            R            = R,                data_i_vars  = data_i_vars,
      z_vars       = z_vars,                start_v      = start_v,          data_z_vars  = data_z_vars,
      zp_vars      = zp_vars,               out_template = out,              data_zp_vars = data_zp_vars,
      n_x_vars     = n_x_vars,              indiv        = indiv,            R_h1         = R_h1,
      R_h2         = R_h2,
      formula      = formula
    )

    t <- t_vec
    n_z_vars <- length(z_vars)
    n_zp_vars <- length(zp_vars)
    out_template <- out
    ## A block that is only an intercept is a constant log variance. Anything
    ## else, a lone covariate written with -1 included, goes through its design
    ## column; testing n_z_vars > 1 alone treated that covariate as a constant.
    .z_const <- identical(as.character(z_vars), "(Intercept)")
    .zp_const <- identical(as.character(zp_vars), "(Intercept)")

    ## GTRE simulated negative log-likelihood
    fn <- function(x, per_obs = FALSE) {
      beta_start <- 3
      beta_end <- beta_start + n_x_vars - 1

      delta_start <- beta_end + 1
      delta_end <- delta_start + n_z_vars - 1

      deltap_start <- delta_end + 1
      deltap_end <- deltap_start + n_zp_vars - 1

      beta <- x[beta_start:beta_end]

      delta <- x[delta_start:delta_end]
      delta_p <- x[deltap_start:deltap_end]

      sig_v <- x[1]
      sig_r <- x[2]

      ## Enforce positivity on sigma_v and sigma_r
      sig_v <- max(sig_v, .SFA_CONSTANTS$MIN_POSITIVE)
      sig_r <- max(sig_r, .SFA_CONSTANTS$MIN_POSITIVE)

      ## Bound the variance linear predictors before exponentiating.
      eta_bound <- 40

      ## One firm-level log-likelihood contribution
      ll_i <- function(ii) {
        Ti <- t[ii]

        ## Persistent inefficiency scale for firm i IMPORTANT: This is
        ## computed inside the firm-specific contribution, not outside.
        sigma_h_fun <- if (!.zp_const) {
          eta_h_i <- as.numeric(data_zp_vars[[ii]] %*% delta_p)
          if (any(!is.finite(eta_h_i))) {
            return((.SFA_CONSTANTS$MAX_VALUE)^0.1)
          }
          eta_h_i <- pmin(pmax(eta_h_i, -eta_bound), eta_bound)
          mean(sqrt(exp(eta_h_i)))
        } else {
          eta_h_i <- x[deltap_end]
          if (!is.finite(eta_h_i)) {
            return((.SFA_CONSTANTS$MAX_VALUE)^0.1)
          }
          eta_h_i <- pmin(pmax(eta_h_i, -eta_bound), eta_bound)
          sqrt(exp(eta_h_i))
        }


        ## Construct epsilon_it draw-by-draw. The alpha draw term follows the
        ## orientation, as h's does, so a cost fit of -y mirrors the production
        ## fit of y exactly (A108).
        eps_ii <- Y[[ii]] - inefdec_n * sig_r * R_h1[[ii]] + sigma_h_fun * R_h2[[ii]] * inefdec_n

        ## Remove frontier mean: one matrix multiply (Ti x k times k) instead
        ## of n_x_vars separate Ti x R temporary matrices/subtractions.
        eps_ii <- eps_ii - as.vector(data_i_vars[[ii]] %*% beta)

        eps_ii <- inefdec_n * eps_ii

        ## Transient inefficiency scale
        sigma_u_fun <- if (!.z_const) {
          eta_u_i <- as.numeric(data_z_vars[[ii]] %*% delta)
          if (any(!is.finite(eta_u_i))) {
            return((.SFA_CONSTANTS$MAX_VALUE)^0.1)
          }
          eta_u_i <- pmin(pmax(eta_u_i, -eta_bound), eta_bound)
          sqrt(exp(eta_u_i))
        } else {
          eta_u_i <- x[delta_end]
          if (!is.finite(eta_u_i)) {
            return((.SFA_CONSTANTS$MAX_VALUE)^0.1)
          }
          eta_u_i <- pmin(pmax(eta_u_i, -eta_bound), eta_bound)
          sqrt(exp(eta_u_i))
        }

        sigma_fun <- sqrt(sig_v^2 + sigma_u_fun^2)
        lamb_fun <- sigma_u_fun / sig_v

        ## sigma_fun/lamb_fun are length-Ti (or length-1, which recycles
        ## trivially).
        sim_terms <- (2 / sigma_fun) *
          dnorm(eps_ii / sigma_fun) *
          pmax(
            pnorm(-eps_ii * lamb_fun / sigma_fun),
            .SFA_CONSTANTS$MIN_POSITIVE
          )
        prod_vec_n <- log(mean(.col_prods(sim_terms)))
        -prod_vec_n
      }

      ll_vec <- unlist(lapply(seq_len(N), ll_i))
      if (isTRUE(per_obs)) return(-ll_vec)

      ll_vec[which(ll_vec == Inf)] <- (.SFA_CONSTANTS$MAX_VALUE)^0.1
      ll_vec[which(ll_vec == -Inf)] <- -(.SFA_CONSTANTS$MAX_VALUE)^0.1

      sum(ll_vec[is.finite(ll_vec)])
    }

    ## Staged optimization for GTRE
    Start.Time <- start.time()

    lower.BOB <- .generate_sfa_bounds(formula, prep) # default to -Inf

    ## ---- Stage 1: bobyqa
    Opt.Bobyqa <- opt.bobyqa(
      fn = fn,
      start_v = start_v,
      lower.bobyqa = lower.BOB,
      maxit.bobyqa = maxit.bobyqa,
      bob.TF = TRUE,
      verbose = verbose
    )

    start_v <- Opt.Bobyqa$start_v
    start_feval <- Opt.Bobyqa$start_feval
    bob1 <- Opt.Bobyqa$bob1

    ## ---- Stage 2: psoptim
    differ <- 10
    # lower1 <- c(rep(.SFA_CONSTANTS$MIN_POSITIVE, 2), start_v[-c(1:2)] - differ)
    lower1 <- .generate_sfa_bounds(formula, prep, inf_sub = min(start_v[-c(1:2)]) - differ)
    Opt.Psoptim <- opt.psoptim(
      fn = fn,
      start_v,
      lower.psoptim = lower1,
      upper.psoptim = c(start_v + differ),
      rand.psoptim = rand.psoptim,
      maxit.psoptim = maxit.psoptim,
      psopt.TF = PSopt,
      verbose = verbose
    )

    start_v <- Opt.Psoptim$start_v
    start_feval <- Opt.Psoptim$start_feval
    opt00 <- Opt.Psoptim$opt00

    ## ---- Stage 3: optim
    differ <- 1
    # lower1 <- c(rep(.SFA_CONSTANTS$MIN_POSITIVE, 2), start_v[-c(1:2)] - differ)
    lower1 <- .generate_sfa_bounds(formula, prep, inf_sub = min(start_v[-c(1:2)]) - differ)

    Opt.Optim <- opt.optim(
      fn = fn,
      start_v = start_v,
      lower.optim = lower1,
      upper.optim = c(start_v + differ),
      maxit.optim = maxit.optim,
      opt.TF = optHessian,
      method = Method,
      optHessian = optHessian,
      verbose = verbose
    )

    start_v <- Opt.Optim$start_v
    start_feval <- Opt.Optim$start_feval
    opt <- Opt.Optim$opt

    End.Time <- end.time(Start.Time)

    ## Preserve current fallback logic
    if (optHessian == FALSE && PSopt == FALSE) {
      opt <- .as_optim(bob1)
    }

    if (optHessian == FALSE && PSopt == TRUE) {
      opt <- opt00
    }


    ## Post-estimation GTRE technical efficiency recovery
    .gtre_te <- function(opt, prep, inefdec_n) {
      ## Fixed draws for mvtnorm::pmvnorm(), caller's stream restored (gap A23).
      .rng_state <- .rng_snapshot()
      on.exit(.rng_restore(.rng_state), add = TRUE)
      set.seed(20260914L)
      ## Basic dimensions and indexing
      n <- sum(t)
      id_obs <- rep(seq_len(N), t)

      ## Build variance-design matrices
      Z_mat <- .make_var_design(data, z_vars, rows = NULL, int_name = "int_u")
      ## Every row, not the firm's first: the likelihood sets sigma_h,i to the
      ## firm MEAN of sqrt(exp(zp_it'delta_h)), so the predictor must too (A101).
      Zp_mat <- .make_var_design(data, zp_vars, rows = NULL, int_name = "int_h")

      # n_z_eff  <- ncol(Z_mat)
      # n_zp_eff <- ncol(Zp_mat)

      ## Parameter indexing
      beta_start <- 3
      beta_end <- beta_start + n_x_vars - 1

      delta_start <- beta_end + 1
      delta_end <- delta_start + n_z_vars - 1

      deltap_start <- delta_end + 1
      deltap_end <- deltap_start + n_zp_vars - 1

      beta <- opt$par[beta_start:beta_end]
      delta <- opt$par[delta_start:delta_end]
      delta_p <- opt$par[deltap_start:deltap_end]

      sig_v <- max(opt$par[1], 1e-8)
      sig_r <- max(opt$par[2], 1e-8)

      min_sd <- 1e-8
      eta_bound <- 40

      ## Compute and check the variance linear predictors before exp().
      eta_u <- as.numeric(Z_mat %*% delta)
      eta_h <- as.numeric(Zp_mat %*% delta_p)

      if (any(!is.finite(eta_u)) || any(!is.finite(eta_h))) {
        stop(
          "Non-finite variance linear predictor in .gtre_te(). Check Z*delta and Zp*delta_p.",
          call. = FALSE
        )
      }

      ## Bound before exponentiating to prevent numerical overflow.
      eta_u <- pmin(pmax(eta_u, -eta_bound), eta_bound)
      eta_h <- pmin(pmax(eta_h, -eta_bound), eta_bound)

      sig_u_all <- pmax(sqrt(exp(eta_u)), min_sd)
      sig_h_all <- pmax(as.numeric(tapply(sqrt(exp(eta_h)), id_obs, mean)), min_sd)

      if (any(!is.finite(sig_u_all)) || any(!is.finite(sig_h_all))) {
        stop(
          "Non-finite sigma_u or sigma_h values in .gtre_te(). Check bounded variance predictors.",
          call. = FALSE
        )
      }

      sig_u_split <- split(sig_u_all, id_obs)

      ## Residual vectors epsilon_i
      e_i <- Map(
        f = function(Yi, Xi) {
          inefdec_n * (Yi[, 1] - rowSums(t(t(Xi) * beta)))
        },
        Yi = Y,
        Xi = data_i_vars
      )

      ## Firm-level matrices
      A_i <- lapply(t, function(Ti) -cbind(rep(1, Ti), diag(Ti)))

      SIG <- lapply(
        t,
        function(Ti) sig_v^2 * diag(Ti) + sig_r^2 * tcrossprod(rep(1, Ti))
      )

      VEE <- Map(
        f = function(sig_h_i, sig_u_i) {
          Ti <- length(sig_u_i)
          rbind(
            c(sig_h_i^2, rep(0, Ti)),
            cbind(rep(0, Ti), diag(sig_u_i^2, nrow = Ti, ncol = Ti))
          )
        },
        sig_h_i = sig_h_all,
        sig_u_i = sig_u_split
      )

      ## Build posterior covariance objects one firm at a time so that any
      ## numerical failure reports the offending firm and panel length.
      post_obj <- lapply(seq_len(N), function(ii) {
        if (any(!is.finite(VEE[[ii]])) || any(!is.finite(A_i[[ii]])) || any(!is.finite(SIG[[ii]]))) {
          stop(
            sprintf(
              "Non-finite input matrix in .gtre_te() for firm %s (Ti = %s).",
              ii, t[ii]
            ),
            call. = FALSE
          )
        }

        tryCatch(
          .safe_linear_combo(
            VEE_i      = VEE[[ii]],
            A_i        = A_i[[ii]],
            SIG_i      = SIG[[ii]],
            base_ridge = 1e-10,
            ridge_mult = 10,
            max_tries  = 8
          ),
          error = function(e) NULL
        )
      })

      ## A firm whose posterior system cannot be inverted (gap A36), or whose
      ## covariance is not positive definite (gap A38), gets NA efficiencies
      ## rather than taking the whole fit down with it.
      .te_failed <- which(vapply(post_obj, is.null, logical(1)))
      if (length(.te_failed)) {
        warning(sprintf(paste0("psfm(model_name = \"GTRE_Z\"): the efficiency posterior could not ",
          "be computed (not invertible, or not positive definite) for firm(s) %s, so their U and H are NA. The parameter estimates ",
          "are unaffected."), paste(.te_failed, collapse = ", ")), call. = FALSE)
        for (ii in .te_failed) {
          k <- t[ii] + 1L
          post_obj[[ii]] <- list(LAM = matrix(NA_real_, k, k), ARR = matrix(NA_real_, k, t[ii]),
            invVEE_method = "failed", invSIG_method = "failed", invK_method = "failed",
            ridge_VEE = NA_real_, ridge_SIG = NA_real_, ridge_K = NA_real_)
        }
      }

      LAM <- lapply(post_obj, `[[`, "LAM")
      ARR <- lapply(post_obj, `[[`, "ARR")

      ridge_report <- data.frame(
        firm        = seq_len(N),
        ridge_VEE   = vapply(post_obj, `[[`, numeric(1), "ridge_VEE"),
        ridge_SIG   = vapply(post_obj, `[[`, numeric(1), "ridge_SIG"),
        ridge_K     = vapply(post_obj, `[[`, numeric(1), "ridge_K"),
        method_VEE  = vapply(post_obj, `[[`, character(1), "invVEE_method"),
        method_SIG  = vapply(post_obj, `[[`, character(1), "invSIG_method"),
        method_K    = vapply(post_obj, `[[`, character(1), "invK_method")
      )

      ## Persistent TE
      res_d <- mapply(
        FUN = function(Ti, ARR_i, e_i, LAM_i) {
          if (anyNA(LAM_i)) return(NA_real_)
          mvtnorm::pmvnorm(
            lower = rep(0, Ti + 1),
            upper = rep(Inf, Ti + 1),
            mean   = as.numeric(ARR_i %*% e_i),
            sigma  = LAM_i
          )[1]
        },
        Ti = t,
        ARR_i = ARR,
        e_i = e_i,
        LAM_i = LAM,
        SIMPLIFY = FALSE
      )

      res_n <- mapply(
        FUN = function(Ti, ARR_i, e_i, LAM_i) {
          if (anyNA(LAM_i)) return(NA_real_)
          shift_vec <- c(-1, rep(0, Ti))
          mvtnorm::pmvnorm(
            lower = rep(0, Ti + 1),
            upper = rep(Inf, Ti + 1),
            mean   = as.numeric(ARR_i %*% e_i + LAM_i %*% shift_vec),
            sigma  = LAM_i
          )[1]
        },
        Ti = t,
        ARR_i = ARR,
        e_i = e_i,
        LAM_i = LAM,
        SIMPLIFY = FALSE
      )

      H <- mapply(
        FUN = function(Ti, ARR_i, e_i, LAM_i, rd, rn) {
          shift_vec <- c(-1, rep(0, Ti))
          (max(rn, .SFA_CONSTANTS$MIN_POSITIVE) /
            max(rd, .SFA_CONSTANTS$MIN_POSITIVE)) *
            exp(
              t(shift_vec) %*% ARR_i %*% e_i +
                0.5 * t(shift_vec) %*% LAM_i %*% shift_vec
            )
        },
        Ti = t,
        ARR_i = ARR,
        e_i = e_i,
        LAM_i = LAM,
        rd = res_d,
        rn = res_n
      )

      H <- pmin(H, 1)

      ## Transient TE
      U_list <- mapply(
        FUN = function(Ti, ARR_i, e_i, LAM_i, rd) {
          ## vapply: each element is the 1x1 matrix product below.
          vapply(seq_len(Ti), function(j) {
            if (anyNA(LAM_i)) return(NA_real_)
            shift_vec <- rep(0, Ti + 1)
            shift_vec[j + 1] <- -1

            rn_t <- mvtnorm::pmvnorm(
              lower = rep(0, Ti + 1),
              upper = rep(Inf, Ti + 1),
              mean   = as.numeric(ARR_i %*% e_i + LAM_i %*% shift_vec),
              sigma  = LAM_i
            )[1]

            (max(rn_t, .SFA_CONSTANTS$MIN_POSITIVE) /
              max(rd, .SFA_CONSTANTS$MIN_POSITIVE)) *
              exp(
                t(shift_vec) %*% ARR_i %*% e_i +
                  0.5 * t(shift_vec) %*% LAM_i %*% shift_vec
              )
          }, numeric(1))
        },
        Ti = t,
        ARR_i = ARR,
        e_i = e_i,
        LAM_i = LAM,
        rd = res_d,
        SIMPLIFY = FALSE
      )

      U <- unlist(U_list, use.names = FALSE)
      U <- pmin(U, 1)

      list(
        U = U,
        H = H,
        ridge_report = ridge_report
      )
    }


    ## Finalize GTRE result object
    .gtre_finalize <- function(prep,
                               data,
                               formula,
                               model_name,
                               call,
                               U,
                               H) {
      ## Uses `opt` from the enclosing GTRE_Z block scope.
      out <- out_template

      ## Standard errors (Hessian-based)
      if (is.null(opt$hessian) || any(diag(opt$hessian) <= 0)) {
        st_err <- rep(NA, length(opt$par))
      } else {
        st_err <- tryCatch(
          suppressWarnings(.sfa_se_from_var(diag(solve(opt$hessian)))),
          error = function(e) rep(NA_real_, length(opt$par))
        )
      }

      t_val <- opt$par / st_err
      out[1, ] <- opt$par
      out[2, ] <- st_err
      out[3, ] <- t_val

      ## suppressWarnings() above discards R's own "NaNs produced", which was the
      ## only signal that a standard error had gone missing (A65).
      .sm <- if (optHessian == TRUE) {
        .se_missing_report(out["st_err", ], colnames(out), opt$hessian,
          paste0("psfm(model_name = \"", model_name, "\"): ")
        )
      } else {
        NULL
      }
      if (!is.null(.sm)) warning(.sm$message, call. = FALSE)

      ## Rename intercept labels if needed
      ## By block, so that two intercepts are told apart as well as three.
      .blk <- rep(c("", "", "x", "u", "h"), c(1L, 1L, n_x_vars, n_z_vars, n_zp_vars))
      .int <- colnames(out) == "(Intercept)"
      if (sum(.int) > 1L) {
        colnames(out)[.int] <- paste0("(Intercept ", .blk[.int], ")")
      }

      ## OPG (outer product of gradients) standard errors

      out_opg <- out_sandwich <- NA

      if (OPG_calc == TRUE) {
        out_opg <- out_sandwich <- out
        ## Declared here so the sandwich block below can reuse the same meat
        ## without a second jacobian() call.
        OPG_meat <- NULL

        opg_se <- tryCatch(
          {
            ## fn_vec: returns per-firm negative log-likelihood vector
            fn_vec <- function(x) {
              beta_start <- 3
              beta_end <- beta_start + n_x_vars - 1
              delta_start <- beta_end + 1
              delta_end <- delta_start + n_z_vars - 1
              deltap_start <- delta_end + 1
              deltap_end <- deltap_start + n_zp_vars - 1
              beta <- x[beta_start:beta_end]
              delta <- x[delta_start:delta_end]
              delta_p <- x[deltap_start:deltap_end]
              sig_v <- max(x[1], .SFA_CONSTANTS$MIN_POSITIVE)
              sig_r <- max(x[2], .SFA_CONSTANTS$MIN_POSITIVE)
              eta_bound <- 40

              ll_i_vec <- function(ii) {
                Ti <- t[ii]
                sigma_h_fun <- if (!.zp_const) {
                  eta_h_i <- as.numeric(data_zp_vars[[ii]] %*% delta_p)
                  if (any(!is.finite(eta_h_i))) {
                    return((.SFA_CONSTANTS$MAX_VALUE)^0.1)
                  }
                  eta_h_i <- pmin(pmax(eta_h_i, -eta_bound), eta_bound)
                  mean(sqrt(exp(eta_h_i)))
                } else {
                  eta_h_i <- x[deltap_end]
                  if (!is.finite(eta_h_i)) {
                    return((.SFA_CONSTANTS$MAX_VALUE)^0.1)
                  }
                  eta_h_i <- pmin(pmax(eta_h_i, -eta_bound), eta_bound)
                  sqrt(exp(eta_h_i))
                }
                eps_ii <- Y[[ii]] - inefdec_n * sig_r * R_h1[[ii]] + sigma_h_fun * R_h2[[ii]] * inefdec_n
                eps_ii <- eps_ii - as.vector(data_i_vars[[ii]] %*% beta)
                eps_ii <- inefdec_n * eps_ii
                sigma_u_fun <- if (!.z_const) {
                  eta_u_i <- as.numeric(data_z_vars[[ii]] %*% delta)
                  if (any(!is.finite(eta_u_i))) {
                    return((.SFA_CONSTANTS$MAX_VALUE)^0.1)
                  }
                  eta_u_i <- pmin(pmax(eta_u_i, -eta_bound), eta_bound)
                  sqrt(exp(eta_u_i))
                } else {
                  eta_u_i <- x[delta_end]
                  if (!is.finite(eta_u_i)) {
                    return((.SFA_CONSTANTS$MAX_VALUE)^0.1)
                  }
                  eta_u_i <- pmin(pmax(eta_u_i, -eta_bound), eta_bound)
                  sqrt(exp(eta_u_i))
                }
                sigma_fun <- sqrt(sig_v^2 + sigma_u_fun^2)
                lamb_fun <- sigma_u_fun / sig_v
                sim_terms <- (2 / sigma_fun) *
                  dnorm(eps_ii / sigma_fun) *
                  pmax(
                    pnorm(-eps_ii * lamb_fun / sigma_fun),
                    .SFA_CONSTANTS$MIN_POSITIVE
                  )
                val <- -log(mean(.col_prods(sim_terms)))
                if (!is.finite(val)) val <- (.SFA_CONSTANTS$MAX_VALUE)^0.1
                val
              }

              ll_vec <- vapply(seq_len(N), ll_i_vec, numeric(1))
              ll_vec[!is.finite(ll_vec)] <- (.SFA_CONSTANTS$MAX_VALUE)^0.1
              ll_vec ## return the vector, not the sum
            }

            ## Score matrix: N x p, each row is per-firm gradient of the
            ## *negative* log-likelihood. Negate to get score contributions.
            score_mat <- -numDeriv::jacobian(func = fn_vec, x = opt$par)

            ## OPG meat and variance
            OPG_meat <- crossprod(score_mat) ## t(S) %*% S
            OPG_vcov <- tryCatch(
              solve(OPG_meat),
              error = function(e) {
                ## Fall back to pseudoinverse -- handles rank-deficient OPG meat
                warning("OPG matrix singular, using pseudoinverse (Moore-Penrose). ",
                  "Some SEs may be unreliable.",
                  call. = FALSE
                )
                tryCatch(.ginv(OPG_meat), error = function(e2) NULL)
              }
            )

            if (is.null(OPG_vcov)) {
              warning("OPG matrix is singular; OPG standard errors set to NA.", call. = FALSE)
              rep(NA_real_, length(opt$par))
            } else {
              .sfa_se_from_var(diag(OPG_vcov))
            }
          },
          error = function(e) {
            warning("OPG SE computation failed: ", conditionMessage(e),
              ". OPG standard errors set to NA.",
              call. = FALSE
            )
            rep(NA_real_, length(opt$par))
          }
        )

        out_opg[2, ] <- opg_se
        out_opg[3, ] <- opt$par / opg_se
        colnames(out_opg) <- colnames(out)

        ## Sandwich SE: H^{-1} OPG H^{-1}  (only when Hessian is usable)
        ## Re-uses OPG_meat already computed above -- no second Jacobian call.
        sandwich_se <- tryCatch(
          {
            if (is.null(opt$hessian) || any(diag(opt$hessian) <= 0) || all(is.na(opg_se))) {
              rep(NA_real_, length(opt$par))
            } else {
              H_inv <- tryCatch(solve(opt$hessian), error = function(e) NULL)
              if (is.null(H_inv)) {
                rep(NA_real_, length(opt$par))
              } else {
                sw_vcov <- H_inv %*% OPG_meat %*% H_inv
                .sfa_se_from_var(diag(sw_vcov))
              }
            }
          },
          error = function(e) {
            warning("Sandwich SE computation failed: ", conditionMessage(e),
              ". Sandwich standard errors set to NA.",
              call. = FALSE
            )
            rep(NA_real_, length(opt$par))
          }
        )

        out_sandwich[2, ] <- sandwich_se
        out_sandwich[3, ] <- opt$par / sandwich_se
        colnames(out_sandwich) <- colnames(out)
      }

      total_time <- End.Time

      results <- list(
        t(out),
        c(opt),
        data,
        total_time,
        start_v,
        model_name,
        formula,
        U,
        H,
        out["par", ],
        out["st_err", ],
        out["t-val", ],
        call,
        t(out_opg),
        t(out_sandwich)
      )

      class(results) <- "sfareg"
      names(results) <- c(
        "out",
        "opt",
        "data",
        "total_time",
        "start_v",
        "model_name",
        "formula",
        "U",
        "H",
        "coefficients",
        "std.errors",
        "t.values",
        "call",
        "out_opg",
        "out_sandwich"
      )
      results$inefdec <- isTRUE(inefdec)
      ## Appended, not rebuilt: re-listing a long value vector against a
      ## long name vector to add one field is how a misalignment gets in.
      if (!is.null(.sm)) results$se_unresolved <- .sm

      results
    }


    ## Main internal GTRE wrapper
    .gtre <- function(data,
                      individual,
                      y_var,
                      x_vars_vec,
                      z_vars,
                      zp_vars,
                      n_x_vars,
                      beta_hat,
                      beta_0,
                      beta_0_st,
                      sigma_v,
                      sigma_r,
                      start_val,
                      halton_num,
                      rand.gtre,
                      N,
                      inefdec_n,
                      maxit.bobyqa,
                      rand.psoptim,
                      maxit.psoptim,
                      PSopt,
                      maxit.optim,
                      optHessian,
                      Method,
                      formula,
                      call,
                      verbose = FALSE) {
      ## Optimization already happened earlier in this GTRE_Z block via the
      ## standard bobyqa -> psoptim -> optim scaffold.

      ## 3. Post-estimation technical efficiency
      te_obj <- .gtre_te(
        opt       = opt,
        prep      = prep,
        inefdec_n = inefdec_n
      )

      ## 4. Finalize result object
      .gtre_finalize(
        prep       = prep,
        data       = data,
        formula    = formula,
        model_name = "GTRE_Z",
        call       = call,
        U          = te_obj$U,
        H          = te_obj$H
      )
    }

    results <- .gtre(
      data          = data,
      individual    = individual,
      y_var         = y_var,
      x_vars_vec    = x_vars_vec,
      z_vars        = z_vars,
      zp_vars       = zp_vars,
      n_x_vars      = n_x_vars,
      beta_hat      = beta_hat,
      beta_0        = beta_0,
      beta_0_st     = beta_0_st,
      sigma_v       = sigma_v,
      sigma_r       = sigma_r,
      start_val     = start_val,
      halton_num    = halton_num,
      rand.gtre     = rand.gtre,
      N             = N,
      inefdec_n     = inefdec_n,
      maxit.bobyqa  = maxit.bobyqa,
      rand.psoptim  = rand.psoptim,
      maxit.psoptim = maxit.psoptim,
      PSopt         = PSopt,
      maxit.optim   = maxit.optim,
      optHessian    = optHessian,
      Method        = Method,
      formula       = formula,
      call          = call,
      verbose       = verbose
    )
    ## Both determinant blocks. GTRE_Z's whole point is separating persistent
    ## from transient inefficiency, so reporting effects on only one of them
    ## would be half the model. Located by name: the sigma_h block is the
    ## TRAILING one, so positional slicing would silently swap them.
    results$z_spec <- .psfm_z_spec(data, z_vars, results$out[, "par"], "halfnormal",
                                   anchor = 3L + n_x_vars)
    results$z_spec_h <- .psfm_z_spec(data, zp_vars, results$out[, "par"],
                                     "halfnormal", anchor = 3L + n_x_vars + n_z_vars)

    if (isTRUE(keep_objective)) results$objective <- fn
    if (isTRUE(keep_objective)) results$n_units <- N
    return(results)
  }
  if (model_name == "TRE_Z") {
    delta <- rep(0.1, length(z_vars))

    if (isTRUE(is.numeric(start_val))) {
      start_v <- start_val
    }
    if (isFALSE(is.numeric(start_val))) {
      start_v <- if (is.na(beta_0_st)) {
        unname(c(sigma_v, sigma_r, beta_hat, delta))
      } else {
        unname(c(sigma_v, sigma_r, beta_0, beta_hat, delta))
      }
    }

    out <- matrix(0, nrow = 3, ncol = length(start_v))
    rownames(out) <- c("par", "st_err", "t-val")
    colnames(out) <- c("sigv", "sigr", colnames(data_x), z_vars)

    if (isTRUE(is.numeric(start_val))) {
      start_v <- start_val
    }
    if (isTRUE(is.numeric(halton_num))) {
      R <- halton_num
    } else {
      R <- ceiling(sqrt(nrow(data))) + 100
    } ## Integral reps

    ## One INDEPENDENT block of draws per firm, randomized by shift rather than
    ## by permutation -- see .gtre_halton_draws() (gaps J1 and J2).
    draw_list <- do.call(.gtre_halton_draws, c(list(N = N, R = R, rand.gtre = rand.gtre), sim_ctrl))
    R_H <- draw_list[[1L]]

    # if(verbose){print(paste( "Primes 2 and 3 are in use, with 1,000 discards.  Correlation between R and H draws is:", round(cor(R_H)[1,2],10), sep = "" ),quote = FALSE) }

    indiv <- noquote(as.vector(unique(data[, c(individual)])))
    t <- rep(0, N)
    data_i <- Y <- eps <- data_i_vars <- data_z_vars <- R_h1 <- R_h2 <- as.list(rep(0, N))

    for (ii in seq_len(N)) {
      data_i[[ii]] <- data[which(data[, c(individual)] == indiv[ii]), ]
      t[ii] <- nrow(data_i[[ii]])
      Di <- draw_list[[ii]]
      R_h1[[ii]] <- t(matrix(rep(Di[, 1], t[[ii]]), R, t[[ii]]))
      R_h2[[ii]] <- abs(t(matrix(rep(Di[, 2], t[[ii]]), R, t[[ii]])))
      Y[[ii]] <- matrix(rep(data_i[[ii]][, y_var], R), t[[ii]], R)
      data_i_vars[[ii]] <- as.matrix(data_i[[ii]][, c(x_vars_vec), drop = FALSE])
      data_z_vars[[ii]] <- as.matrix(data_i[[ii]][, c(z_vars), drop = FALSE])
    }

    fn <- function(x, per_obs = FALSE) {
      x_x_vec <- x[3:as.numeric(n_x_vars + 2)]

      for (qq in seq_len(n_z_vars)) {
        v <- qq + 2 + n_x_vars
        z_z_vec[qq] <- x[v]
      }

      fn1 <- function(ii) {
        eps[[ii]] <- Y[[ii]] - inefdec_n * x[2] * R_h1[[ii]]   # orientation-equivariant (A108)

        ## Single matrix multiply instead of n_x_vars separate Ti x R
        ## temporary matrices/subtractions.
        eps[[ii]] <- eps[[ii]] - as.vector(data_i_vars[[ii]] %*% x_x_vec)
        eps[[ii]] <- inefdec_n * eps[[ii]]

        sigma_u_fun <- sqrt(exp(as.vector(data_z_vars[[ii]] %*% z_z_vec)))
        sigma_v_fun <- x[1]
        sigma_fun <- sqrt(sigma_v_fun^2 + sigma_u_fun^2)
        lamb_fun <- sigma_u_fun / sigma_v_fun

        ## sigma_fun/lamb_fun are length-Ti; dividing/multiplying the Ti x R
        ## matrix by them recycles column-wise, so the matrix.
        prod_vec_n <- log(mean(.col_prods((2 / sigma_fun) *
          dnorm(eps[[ii]] / sigma_fun) *
          pmax(pnorm(-eps[[ii]] * lamb_fun / sigma_fun), .SFA_CONSTANTS$MIN_POSITIVE))))

        return(-prod_vec_n)
      }

      fn1_apply <- unlist(lapply(1:N, fn1))
      if (isTRUE(per_obs)) return(-fn1_apply)

      fn1_apply[which(fn1_apply == Inf)] <- (.SFA_CONSTANTS$MAX_VALUE)^.1
      fn1_apply[which(fn1_apply == -Inf)] <- -(.SFA_CONSTANTS$MAX_VALUE)^.1

      return(sum(fn1_apply[is.finite(fn1_apply)]))
    }

    ## integration = "quadrature": the exact likelihood, sigma_u per row.
    if (!is.null(.gh_quad)) {
      .yz <- unlist(lapply(data_i, function(d) d[, y_var]))
      .Xz <- do.call(rbind, data_i_vars)
      .Zz <- do.call(rbind, data_z_vars)
      .gz <- rep(seq_len(N), times = t)
      fn_sim <- fn
      fn <- function(x, per_obs = FALSE) {
        if (!all(is.finite(x)) || x[1] <= 0) {
          return(if (isTRUE(per_obs)) rep(-(.SFA_CONSTANTS$MAX_VALUE)^.1, N) else (.SFA_CONSTANTS$MAX_VALUE)^.1)
        }
        e <- inefdec_n * (.yz - as.vector(.Xz %*% x[3:as.numeric(n_x_vars + 2)]))
        su <- sqrt(exp(as.vector(.Zz %*% x[(n_x_vars + 3):(n_x_vars + 2 + n_z_vars)])))
        ll <- .tre_quad_loglik(e, .gz, N, su / x[1], sqrt(x[1]^2 + su^2), x[2], .gh_quad)
        if (isTRUE(per_obs)) return(ll)
        ll[!is.finite(ll)] <- -(.SFA_CONSTANTS$MAX_VALUE)^.1
        -sum(ll)
      }
    }

    Start.Time <- start.time()

    ## sigma_v and sigma_r are floored here, not left at -Inf. This is the
    ## only psfm() block that handed bobyqa an unbounded lower limit, and
    ## sigma_r's SIGN is not identified: it enters the likelihood only as
    ## x[2] * R_h1, a scale on symmetric draws, so +sigma_r and -sigma_r fit
    ## equally well. bobyqa therefore reached the negative root on about 7%
    ## of samples and every later stage inherited it -- their own lower1
    ## floors are positive, so the value was already outside the box and no
    ## longer correctable. The reported standard deviation came out negative.
    lower_tz <- c(rep(.SFA_CONSTANTS$MIN_POSITIVE, 2), rep(-Inf, length(start_v) - 2L))
    Opt.Bobyqa <- opt.bobyqa(fn = fn, start_v = start_v, lower.bobyqa = lower_tz, maxit.bobyqa = maxit.bobyqa, bob.TF = TRUE, verbose = verbose)
    start_v <- Opt.Bobyqa$start_v
    start_feval <- Opt.Bobyqa$start_feval
    bob1 <- Opt.Bobyqa$bob1

    differ <- 10
    lower1 <- c(rep(.SFA_CONSTANTS$MIN_POSITIVE, 2), start_v[-c(1:2)] - differ)

    Opt.Psoptim <- opt.psoptim(
      fn = fn, start_v, lower.psoptim = lower1, upper.psoptim = c(start_v + differ),
      rand.psoptim = rand.psoptim,
      maxit.psoptim = maxit.psoptim, psopt.TF = PSopt, verbose = verbose
    )
    start_v <- Opt.Psoptim$start_v
    start_feval <- Opt.Psoptim$start_feval
    opt00 <- Opt.Psoptim$opt00

    differ <- 1
    lower1 <- c(rep(.SFA_CONSTANTS$MIN_POSITIVE, 2), start_v[-c(1:2)] - differ)

    Opt.Optim <- opt.optim(
      fn = fn, start_v = start_v, lower.optim = lower1, upper.optim = c(start_v + differ),
      maxit.optim = maxit.optim, opt.TF = optHessian, method = Method, optHessian = optHessian, verbose = verbose
    )
    start_v <- Opt.Optim$start_v
    start_feval <- Opt.Optim$start_feval
    opt <- Opt.Optim$opt

    End.Time <- end.time(Start.Time)

    if (optHessian == FALSE & PSopt == FALSE) {
      opt <- .as_optim(bob1)
      st_err <- rep(NA, length(opt$par))
    }

    if (optHessian == FALSE & PSopt == TRUE) {
      opt <- opt00
      st_err <- rep(NA, length(opt$par))
    }

    st_err <- if (.hessian_unusable(opt$hessian) | optHessian == FALSE) {
      rep(NA, length(opt$par))
    } else {
      ## A singular but non-zero Hessian made solve() error and discard a
      ## finished panel fit; the tryCatch keeps the fit (A65).
      tryCatch(suppressWarnings(.sfa_se_from_var(diag(solve(opt$hessian)))),
        error = function(e) rep(NA_real_, length(opt$par))
      )
    }
    t_val <- opt$par / st_err
    out[1, ] <- opt$par
    out[2, ] <- st_err
    out[3, ] <- t_val

    ## suppressWarnings() above discards R's own "NaNs produced", which was the
    ## only signal that a standard error had gone missing (A65).
    .sm <- if (optHessian == TRUE) {
      .se_missing_report(out["st_err", ], colnames(out), opt$hessian,
        paste0("psfm(model_name = \"", model_name, "\"): ")
      )
    } else {
      NULL
    }
    if (!is.null(.sm)) warning(.sm$message, call. = FALSE)
    if (length(colnames(out)[which(colnames(out) == "(Intercept)")]) == 2) {
      colnames(out)[which(colnames(out) == "(Intercept)")] <- c("(Intercept x)", "(Intercept u)")
    }

    ## TE Measurements
    NX <- n_x_vars + 2
    NZ1 <- n_x_vars + 3
    NZ2 <- n_x_vars + n_z_vars + 2

    beta <- opt$par[c(3:NX)]
    delta <- opt$par[c(NZ1:NZ2)]

    sig_v <- opt$par[1]
    sig_u <- sqrt(exp((as.matrix(data.frame(data[, c(z_vars)]))) %*% delta))
    lamb <- sig_u / sig_v
    sig <- sqrt(sig_u^2 + sig_v^2)

    ## The TRE posterior, integrating over alpha_i (A97): the random effect
    ## is part of the residual, not inefficiency.
    eps_hat <- inefdec_n * (data[, y_var] - rowSums(t(t(data.frame(data[, c(x_vars_vec)])) * beta)))
    .te <- .tre_posterior_te(eps_hat, data[, individual], sig_u, sig_v, opt$par[2])
    U <- .te$U
    u_hat <- .te$u

    ## Results
    results <- list(t(out), c(opt), data, End.Time, start_v, model_name, formula, U, .out_row(out, "par"), .out_row(out, "st_err"), .out_row(out, "t-val"), call)
    class(results) <- "sfareg"
    names(results) <- c("out", "opt", "data", "total_time", "start_v", "model_name", "formula", "U", "coefficients", "std.errors", "t.values", "call")
    results$inefdec <- isTRUE(inefdec)
    results$u_hat <- u_hat   # E[u_it | e_i], same posterior as U
    ## Appended, not rebuilt: re-listing a long value vector against a
    ## long name vector to add one field is how a misalignment gets in.
    if (!is.null(.sm)) results$se_unresolved <- .sm
    ## The variance-determinant block, so marginal_effects() can report
    ## dE[u]/dz without re-deriving the design. psfm() puts z'delta on the
    ## VARIANCE, sigma_u = sqrt(exp(z'delta)) -- the opposite of sfm()'s
    ## default; see C1 and sfm()'s z_link.
    results$z_spec <- .psfm_z_spec(data, z_vars, out["par", ], "halfnormal",
                                   anchor = 3L + n_x_vars)
    results$integration <- integration

    if (isTRUE(keep_objective)) results$objective <- fn
    if (isTRUE(keep_objective)) results$n_units <- N
    return(results)
  }
  if (model_name == "GTRE_FML") {
    ## Four-component GTRE by FULL information maximum likelihood, via the
    ## model's closed-skew-normal representation.
    Start.Time <- start.time()

    ## The CSN derivation fixes T across firms (A, V and Sigma are built once
    ## at a single dimension).
    id_chr <- as.character(data[, individual])
    indiv <- unique(id_chr)
    gid <- match(id_chr, indiv)
    t_i <- as.numeric(table(gid))
    if (length(unique(t_i)) != 1L) {
      stop("psfm(model_name = \"GTRE_FML\") requires a balanced panel: the ",
        "closed-skew-normal representation is built at a single T. Found ",
        "T ranging from ", min(t_i), " to ", max(t_i), " after incomplete rows are ",
        "dropped. Use model_name = \"GTRE\" with estimator = \"sml\" (simulated ML), ",
        "which handles unbalanced panels.",
        call. = FALSE
      )
    }
    BigT <- t_i[1]

    Xmat <- as.matrix(data[, setdiff(x_vars_vec, "(Intercept)"), drop = FALSE])
    Y_vec <- inefdec_n * as.numeric(data[, y_var])
    X_s <- inefdec_n * Xmat
    Kx <- ncol(Xmat)

    ## Starting values. Two candidates are built and the better one is chosen
    ## by the likelihood itself, below, once like.fml exists.
    if (isTRUE(is.numeric(start_val))) {
      start_cands <- list(start_val)
    } else {
      b0_re <- if (is.na(beta_0)) mean(data[, y_var]) else unname(beta_0)
      cand_re <- unname(c(
        b0_re, beta_hat[seq_len(Kx)],
        max(sigma_r, 0.05), max(sigma_v, 0.05),
        max(sigma_h, 0.05), max(sigma_u, 0.05)
      ))

      cand_ts <- tryCatch(
        {
          ts <- .gtre_two_step(epsilon_hat, alpha_hat, beta_0_st)
          b0 <- if (is.na(ts$beta_0)) mean(data[, y_var]) else unname(ts$beta_0)
          unname(c(
            b0, beta_hat[seq_len(Kx)],
            sqrt(max(ts$sigmaSq_hr * (1 - ts$gamma_hr), 2.5e-3)),
            sqrt(max(ts$sigmaSq_uv * (1 - ts$gamma_uv), 2.5e-3)),
            sqrt(max(ts$sigmaSq_hr * ts$gamma_hr, 2.5e-3)),
            sqrt(max(ts$sigmaSq_uv * ts$gamma_uv, 2.5e-3))
          ))
        },
        error = function(e) NULL
      )

      start_cands <- Filter(
        function(z) !is.null(z) && all(is.finite(z)),
        list(cand_re, cand_ts)
      )
      if (!length(start_cands)) start_cands <- list(cand_re)
    }
    start_cands <- lapply(start_cands, function(z) {
      z[!is.finite(z)] <- 0.1
      z
    })
    start_v <- start_cands[[1]]

    out <- matrix(0, nrow = 3, ncol = length(start_v))
    rownames(out) <- c("par", "st_err", "t-val")
    colnames(out) <- c(
      "(Intercept)", setdiff(x_vars_vec, "(Intercept)"),
      "sigr", "sigv", "sigh", "sigu"
    )

    ## Quadrature nodes for the rank-one CDF reduction, built once per fit.
    gh_fml <- .gauss_hermite_nodes(64L)

    ## The intercept is carried in the frontier's own orientation: the
    ## likelihood's residual is inefdec_n * (y - b0 - X b), so a cost fit
    ## reports the cost frontier's intercept, not its negative (A107).
    like.fml <- function(x, per_obs = FALSE) {
      x[1] <- inefdec_n * x[1]
      .csn_gtre_loglik(x,
        Y = Y_vec, X = X_s, gid = gid,
        ngroups = N, BigT = BigT, gh = gh_fml, per_obs = per_obs
      )
    }

    ## Pick between the random-effects and two-step starts on the likelihood
    ## itself.
    if (length(start_cands) > 1L) {
      .cand_obj <- vapply(
        start_cands,
        function(z) tryCatch(like.fml(z), error = function(e) Inf),
        numeric(1)
      )
      if (any(is.finite(.cand_obj))) start_v <- start_cands[[which.min(.cand_obj)]]
      fml_starts <- list(
        n_tried = length(start_cands),
        loglik = -.cand_obj,
        chosen = c("random-effects", "two-step")[which.min(.cand_obj)]
      )
    } else {
      fml_starts <- NULL
    }

    ## Phased start, as in the GTRE/TRE branch: the four variance components
    ## are the last four entries here (sigr, sigv, sigh, sigu).
    if (isTRUE(getOption("sfa.phased_start", FALSE))) {
      ## GTRE_FML layout is (beta_0, x..., sigr, sigv, sigh, sigu): variance
      ## block last, intercept first.
      .eff_idx_fml <- (length(start_v) - 3L):length(start_v)
      start_v <- .phased_start(
        fn = like.fml, start_v = start_v, idx = .eff_idx_fml,
        int_idx = 1L, lower = .SFA_CONSTANTS$MIN_POSITIVE,
        grid = c(0.5, 0.75, 1.5, 2), verbose = verbose
      )
    }

    lower_f <- c(rep(-Inf, 1 + Kx), rep(.SFA_CONSTANTS$MIN_POSITIVE, 4))
    upper_f <- rep(Inf, length(start_v))
    start_v <- pmin(pmax(start_v, lower_f), upper_f)

    ## Deterministic likelihood, so a quasi-Newton method is well behaved
    ## here; bobyqa follows as a derivative-free safety net.
    Opt.Nlminb <- opt.nlminb(
      fn = like.fml, start_v = start_v, lower.nlminb = lower_f,
      upper.nlminb = upper_f, maxit.nlminb = maxit.nlminb, nlminb.TF = TRUE,
      verbose = verbose
    )
    start_v <- Opt.Nlminb$start_v

    Opt.Bobyqa <- opt.bobyqa(
      fn = like.fml, start_v = start_v, lower.bobyqa = lower_f,
      upper.bobyqa = upper_f, maxit.bobyqa = maxit.bobyqa,
      bob.TF = TRUE, verbose = verbose
    )
    start_v <- Opt.Bobyqa$start_v
    bob1 <- Opt.Bobyqa$bob1

    differ <- 2
    Opt.Psoptim <- opt.psoptim(
      fn = like.fml, start_v,
      lower.psoptim = c(
        start_v[seq_len(1 + Kx)] - differ,
        rep(.SFA_CONSTANTS$MIN_POSITIVE, 4)
      ),
      upper.psoptim = start_v + differ, rand.psoptim = rand.psoptim,
      maxit.psoptim = maxit.psoptim, psopt.TF = PSopt, verbose = verbose
    )
    start_v <- Opt.Psoptim$start_v
    opt00 <- Opt.Psoptim$opt00

    Opt.Optim <- opt.optim(
      fn = like.fml, start_v = start_v, lower.optim = lower_f,
      upper.optim = pmin(start_v + differ, upper_f),
      maxit.optim = maxit.optim, opt.TF = optHessian, method = Method,
      optHessian = optHessian, verbose = verbose
    )
    start_v <- Opt.Optim$start_v
    opt <- Opt.Optim$opt

    ## L-BFGS-B can stop short on the sigr/sigh ridge; polish as sfm() does (A62).
    ## Not at a collapsed scale: there the decrement is the domain penalty's, and
    ## a re-differenced Hessian would report SEs that do not exist.
    stationarity <- NULL
    .scales <- opt$par[(length(opt$par) - 3L):length(opt$par)]
    ## Layout (sigr, sigv, sigh, sigu); the 1% rule is the one the reported flags use.
    .ref <- sqrt(.scales[4]^2 + .scales[2]^2)
    .scale_at_bound <- any(.scales - .SFA_CONSTANTS$MIN_POSITIVE <=
      1e-4 * abs(.scales) + 1e-4 * (abs(.scales) < sqrt(.Machine$double.eps / 7e-7))) ||
      isTRUE(.panel_scale_at_bound(.scales[3], .ref)) ||
      isTRUE(.panel_scale_at_bound(.scales[1], .ref))
    if (optHessian == TRUE && !.scale_at_bound && !is.null(opt$hessian) &&
      all(is.finite(opt$hessian))) {
      .sp <- .stationarity_polish(like.fml, opt, lower_f)
      opt <- .sp$opt
      stationarity <- .sp$info
    }

    End.Time <- end.time(Start.Time)

    if (optHessian == FALSE & PSopt == FALSE) {
      opt <- .as_optim(bob1)
    }
    if (optHessian == FALSE & PSopt == TRUE) {
      opt <- opt00
    }

    st_err <- if (.hessian_unusable(opt$hessian) | optHessian == FALSE) {
      rep(NA, length(opt$par))
    } else {
      tryCatch(suppressWarnings(.sfa_se_from_var(diag(solve(opt$hessian)))),
        error = function(e) rep(NA_real_, length(opt$par))
      )
    }
    out[1, ] <- opt$par
    out[2, ] <- st_err
    out[3, ] <- opt$par / st_err

    ## suppressWarnings() above discards R's own "NaNs produced", which was the
    ## only signal that a standard error had gone missing (A65).
    .sm <- if (optHessian == TRUE) {
      .se_missing_report(out["st_err", ], colnames(out), opt$hessian,
        paste0("psfm(model_name = \"", model_name, "\"): ")
      )
    } else {
      NULL
    }
    if (!is.null(.sm)) warning(.sm$message, call. = FALSE)

    ## Transient (time-varying) and persistent (time-invariant) efficiency.
    np <- length(opt$par)
    sig_r <- opt$par[np - 3]
    sig_v <- opt$par[np - 2]
    sig_h <- opt$par[np - 1]
    sig_u <- opt$par[np]
    ## Already production-oriented: Y_vec and X_s carry inefdec_n (A107).
    eps <- as.numeric(Y_vec - inefdec_n * opt$par[1] - X_s %*% opt$par[2:(1 + Kx)])
    ## Both efficiencies come from the SAME closed-skew-normal posterior the
    ## simulated-likelihood route uses (Colombi et al. 2014), so the two
    ## estimators of this model report the same estimand.
    ##
    ## Until 2026-11-12 the transient term here was .te_battese_coelli() -- the
    ## TWO-component normal/half-normal posterior -- applied to `eps`, the raw
    ## residual, which still carries alpha_i and h_i. Neither sigma_r nor
    ## sigma_h entered it, so persistent inefficiency was charged to the
    ## transient term. On the benchmark's GTRE design that showed up as
    ## TE RMSE 0.237 against the simulated route's 0.156, about sixteen Monte
    ## Carlo standard errors apart at near-identical parameter estimates, and
    ## npsf's independent four-component fit sits with the simulated route.
    ##
    ## `fiml` requires a balanced panel, so every firm has BigT periods.
    e_i <- split(eps, gid)
    .te <- .gtre_csn_te(e_i, rep(BigT, N), sig_u, sig_v, sig_r, sig_h)
    U <- .te$U
    H <- .te$H
    names(H) <- indiv

    results <- list(
      t(out), c(opt), End.Time, start_v, U, H, model_name, formula, data,
      .out_row(out, "par"), .out_row(out, "st_err"), .out_row(out, "t-val"), call, fml_starts
    )
    class(results) <- "sfareg"
    names(results) <- c(
      "out", "opt", "total_time", "start_v", "U", "H", "model_name", "formula", "data",
      "coefficients", "std.errors", "t.values", "call", "start_search"
    )
    results$inefdec <- isTRUE(inefdec)
    ## Appended, not rebuilt: re-listing a long value vector against a
    ## long name vector to add one field is how a misalignment gets in.
    if (!is.null(.sm)) results$se_unresolved <- .sm
    if (!is.null(stationarity)) results$stationarity <- stationarity

    ## Same persistent-boundary check as the "sml" branch above. It matters
    ## MORE here, because this is the estimator psfm(model_name = "GTRE")
    ## reaches by default.
    results <- .report_panel_boundary(
      results, model_name, sig_h, sig_r, sqrt(sig_u^2 + sig_v^2)
    )
    if (isTRUE(keep_objective)) {
      results$objective <- like.fml
      results$n_units <- N
    }
    return(results)
  }
  if (model_name == "TFE_WMLE") {
    Start.Tfe <- start.tfe(formula_x, data, model_name, start_val, intercept, x_vars_vec, gamma, individual, N, y_var, n_x_vars)

    data_i <- Start.Tfe$data_i
    data_i_vars <- Start.Tfe$data_i_vars
    data_i_vars_dm <- Start.Tfe$data_i_vars_dm
    eps <- Start.Tfe$eps
    I_t <- Start.Tfe$I_t
    I_t1 <- Start.Tfe$I_t1
    indiv <- Start.Tfe$indiv
    one_t <- Start.Tfe$one_t
    one_t1 <- Start.Tfe$one_t1
    out <- Start.Tfe$out
    start_v <- Start.Tfe$start_v
    t <- Start.Tfe$t
    upper <- Start.Tfe$upper
    Y <- Start.Tfe$Y

    ## GH nodes for the rank-one CDF shortcut below don't depend on x --
    ## computed once per model fit rather than once per likelihood eval.
    gh_tfe <- .gauss_hermite_nodes(64L)

    like.tfe <- function(x, per_obs = FALSE) {
      x_x_vec <- x[3:as.numeric(n_x_vars + 2)]
      ## The domain test comes BEFORE the sqrt rather than after it. optim()'s
      ## numerical Hessian (hessian=TRUE) perturbs par by unconstrained finite
      ## differences that ignore lower/upper entirely, so gamma steps past 1
      ## and the ratio goes negative; sqrt() then emits "NaNs produced" before
      ## the guard below ever sees the value. Same 1e12 in exactly the same
      ## cases, without 13 warnings per fit.
      lambda_eff <- if (gamma == FALSE) x[1] else .gamma_to_lambda(x[1])
      if (!is.finite(lambda_eff)) {
        ## Keep the penalty's length under per_obs, or estfun()'s central
        ## difference recycles a scalar against a length-N vector.
        return(if (isTRUE(per_obs)) rep(-1e12 / N, N) else 1e12)
      }

      fn1 <- function(i) {
        eps_t <- Y[[i]]

        ## Was demean(as.numeric(data_i_vars[[i]][,qq])) recomputed here on
        ## every likelihood evaluation.
        for (qq in seq_len(n_x_vars)) {
          eps_t <- eps_t - x_x_vec[qq] * data_i_vars_dm[[i]][, qq]
        }
        eps_t <- eps_t * inefdec_n
        eps_t1 <- eps_t[1:t[[i]] - 1]

        ## l1 and l2 exploit the rank-one/equicorrelated structure of their
        ## covariances rather than inverting them directly.
        log_l1 <- .log_within_mvn_density(eps_t1, x[2] * x[2])
        log_l2 <- .log_mvn_cdf_rank1(upper = -(lambda_eff / x[2]) * eps_t, c = (lambda_eff * lambda_eff) / t[[i]], gh = gh_tfe)

        prod_vec_n <- log_l1 + log_l2 ## Log likelihood
        return(-prod_vec_n)
      }
      fn1_apply <- unlist(lapply(1:N, fn1))
      if (isTRUE(per_obs)) {
        ## fn1() returns the NEGATIVE contribution; flip it back, one per firm.
        ll_i <- -fn1_apply
        ll_i[!is.finite(ll_i)] <- -sqrt(.SFA_CONSTANTS$MAX_VALUE / length(ll_i))
        return(unname(ll_i))
      }
      return(sum(fn1_apply[is.finite(fn1_apply)]))
    }

    Start.Time <- start.time()

    differ <- 2

    ## x[1] is gamma = sigma_u^2/sigma^2 in (0,1) when gamma==TRUE, vs.
    gamma_cap <- if (gamma) 1 - .SFA_CONSTANTS$MIN_POSITIVE else Inf

    Opt.Bobyqa <- opt.bobyqa(
      fn = like.tfe, start_v = start_v, lower.bobyqa = c(rep(.SFA_CONSTANTS$MIN_POSITIVE, 2), rep(-Inf, n_x_vars)),
      upper.bobyqa = c(gamma_cap, Inf, rep(Inf, n_x_vars)),
      maxit.bobyqa = maxit.bobyqa, bob.TF = TRUE, verbose = verbose
    )
    start_v <- Opt.Bobyqa$start_v
    start_feval <- Opt.Bobyqa$start_feval
    bob1 <- Opt.Bobyqa$bob1

    upper_ps <- pmin(start_v + differ, c(gamma_cap, rep(Inf, 1 + n_x_vars)))
    Opt.Psoptim <- opt.psoptim(
      fn = like.tfe, start_v, lower.psoptim = c(rep(.SFA_CONSTANTS$MIN_POSITIVE, 2), start_v[-c(1:2)] - differ),
      rand.psoptim = rand.psoptim,
      upper.psoptim = upper_ps, maxit.psoptim = maxit.psoptim, psopt.TF = PSopt, verbose = verbose
    )
    start_v <- Opt.Psoptim$start_v
    start_feval <- Opt.Psoptim$start_feval
    opt00 <- Opt.Psoptim$opt00

    upper_opt <- pmin(start_v + differ, c(gamma_cap, rep(Inf, 1 + n_x_vars)))
    Opt.Optim <- opt.optim(
      fn = like.tfe, start_v = start_v, lower.optim = c(rep(.SFA_CONSTANTS$MIN_POSITIVE, 2), rep(-Inf, n_x_vars)),
      upper.optim = upper_opt, maxit.optim = maxit.optim, opt.TF = optHessian, method = Method, optHessian = optHessian, verbose = verbose
    )
    start_v <- Opt.Optim$start_v
    start_feval <- Opt.Optim$start_feval
    opt <- Opt.Optim$opt

    End.Time <- end.time(Start.Time)

    if (optHessian == FALSE & PSopt == FALSE) {
      opt <- .as_optim(bob1)
      st_err <- rep(NA, length(opt$par))
    }

    if (optHessian == FALSE & PSopt == TRUE) {
      opt <- opt00
      st_err <- rep(NA, length(opt$par))
    }

    beta <- opt$par[-c(1:2)] ## estimate the r_i's and then e(exp(u)|eps)'s
    lamb <- if (gamma == FALSE) opt$par[1] else .gamma_to_lambda(opt$par[1])
    sig <- opt$par[2]
    sig_u <- (lamb * sig) / sqrt(1 + lamb^2)
    sig_v <- sig_u / lamb
    Y_mean <- rep(0, N)
    X_mean <- matrix(0, N, ncol = length(x_vars_vec))
    colnames(X_mean) <- x_vars_vec

    ## data_i[[ii]] is already the correct per-individual subset from
    ## start.tfe() (same `indiv` ordering).
    for (ii in seq_len(N)) {
      Y_mean[ii] <- mean(as.numeric(data_i[[ii]][, y_var]))
      X_mean[ii, ] <- colMeans(data.frame(data_i[[ii]][, c(x_vars_vec)]))
    }

    r_hat_m <- Y_mean - rowSums(t(beta * t(X_mean))) + inefdec_n * sqrt(2 / pi) * sig_u
    r_hat_m_exp <- rep(0, sum(t))
    t_cum <- c(cumsum(t))

    for (m in 1:length(t)) {
      B <- t_cum[m]
      A <- B + 1 - t[m]
      r_hat_m_exp[A:B] <- rep(r_hat_m[m], t[m])
    }

    ## Not clamped at zero: Battese-Coelli at the recovered effect is defined
    ## for a positive residual too (A98).
    eps_hat <- inefdec_n * (data[, y_var] - rowSums(t(t(data[, c(x_vars_vec)]) * beta)) - r_hat_m_exp)
    sig_star <- sig_u * sig_v / sig
    inner <- (lamb * eps_hat) / sig
    exp_u_hat <- .te_battese_coelli(-eps_hat * sig_u^2 / sig^2, sig_star)

    st_err <- if (.hessian_unusable(opt$hessian) | optHessian == FALSE) {
      rep(NA, length(opt$par))
    } else {
      ## A singular but non-zero Hessian made solve() error and discard a
      ## finished panel fit; the tryCatch keeps the fit (A65).
      tryCatch(suppressWarnings(.sfa_se_from_var(diag(solve(opt$hessian)))),
        error = function(e) rep(NA_real_, length(opt$par))
      )
    }
    t_val <- opt$par / st_err
    out[1, ] <- opt$par
    out[2, ] <- st_err
    out[3, ] <- t_val

    ## suppressWarnings() above discards R's own "NaNs produced", which was the
    ## only signal that a standard error had gone missing (A65).
    .sm <- if (optHessian == TRUE) {
      .se_missing_report(out["st_err", ], colnames(out), opt$hessian,
        paste0("psfm(model_name = \"", model_name, "\"): ")
      )
    } else {
      NULL
    }
    if (!is.null(.sm)) warning(.sm$message, call. = FALSE)
    results <- list(t(out), c(opt), End.Time, start_v, r_hat_m, exp_u_hat, model_name, formula, data, .out_row(out, "par"), .out_row(out, "st_err"), .out_row(out, "t-val"), call)
    class(results) <- "sfareg"
    names(results) <- c("out", "opt", "total_time", "start_v", "r_hat_m", "exp_u_hat", "model_name", "formula", "data", "coefficients", "std.errors", "t.values", "call")
    results$inefdec <- isTRUE(inefdec)
    ## Appended, not rebuilt: re-listing a long value vector against a
    ## long name vector to add one field is how a misalignment gets in.
    if (!is.null(.sm)) results$se_unresolved <- .sm
    if (isTRUE(keep_objective)) {
      results$objective <- like.tfe
      results$n_units <- N
    }
    return(results)
  }
  if (model_name == "TFE") {
    ## Greene's (2005) true fixed effects stochastic frontier.
    Start.Tfe <- start.tfe(formula_x, data, model_name, start_val, intercept, x_vars_vec, gamma, individual, N, y_var, n_x_vars)

    out <- Start.Tfe$out
    start_v <- Start.Tfe$start_v

    ## Work in the production orientation throughout: e = inefdec_n*(y - x'b)
    ## - alpha is v - u whichever frontier was requested.
    Xmat <- as.matrix(data[, x_vars_vec, drop = FALSE])
    y_s <- inefdec_n * as.numeric(data[, y_var])
    X_s <- inefdec_n * Xmat

    ## Group id built by match() against unique(), NOT by assuming the rows
    ## arrive sorted by individual.
    id_chr <- as.character(data[, individual])
    indiv <- unique(id_chr)
    gid <- match(id_chr, indiv)

    like.tfe.greene <- function(x) {
      lambda_eff <- if (gamma == FALSE) x[1] else .gamma_to_lambda(x[1])
      sig <- x[2]
      ## Same guard as like.tfe(): optim()'s numerical Hessian steps outside
      ## the optimizer's own bounds, so gamma can exceed 1 there.
      if (!is.finite(lambda_eff) || !is.finite(sig) || lambda_eff <= 0 || sig <= 0) {
        return(1e12)
      }

      r <- y_s - as.vector(X_s %*% x[3:as.numeric(n_x_vars + 2)])
      alpha <- .tfe_alpha_profile(r, gid, N, lambda_eff, sig)
      if (is.null(alpha)) {
        return(1e12)
      }

      z <- (r - alpha[gid]) / sig
      ## Evaluated entirely in logs: pnorm(log.p = TRUE) stays accurate for
      ## arguments far into the lower tail.
      ll <- sum(log(2) - log(sig) + dnorm(z, log = TRUE) +
        pnorm(-lambda_eff * z, log.p = TRUE))
      if (!is.finite(ll)) {
        return(1e12)
      }
      return(-ll)
    }

    Start.Time <- start.time()

    differ <- 2

    ## ---- the sigma_v -> 0 degeneracy, and why lambda is capped -----------
    ## Because alpha_i is unrestricted.
    if (!is.numeric(tfe_lambda_max) || length(tfe_lambda_max) != 1 ||
      !is.finite(tfe_lambda_max) || tfe_lambda_max <= 0) {
      stop("tfe_lambda_max must be a single finite positive number.", call. = FALSE)
    }

    ## Same cap expressed in whichever parameterization x[1] carries.
    gamma_cap <- if (gamma) {
      min(
        tfe_lambda_max^2 / (1 + tfe_lambda_max^2),
        1 - .SFA_CONSTANTS$MIN_POSITIVE
      )
    } else {
      tfe_lambda_max
    }
    lower_g <- c(rep(.SFA_CONSTANTS$MIN_POSITIVE, 2), rep(-Inf, n_x_vars))
    upper_g <- c(gamma_cap, Inf, rep(Inf, n_x_vars))

    ## start.tfe() derives its lambda from a within regression that knows
    ## nothing about the cap.
    start_v <- pmin(pmax(start_v, lower_g), upper_g)

    ## nlminb leads the stack here (as in the PL80/BC92 branch): the profile
    ## likelihood is smooth.
    Opt.Nlminb <- opt.nlminb(
      fn = like.tfe.greene, start_v = start_v, lower.nlminb = lower_g,
      upper.nlminb = upper_g, maxit.nlminb = maxit.nlminb, nlminb.TF = TRUE,
      verbose = verbose
    )
    start_v <- Opt.Nlminb$start_v

    Opt.Bobyqa <- opt.bobyqa(
      fn = like.tfe.greene, start_v = start_v, lower.bobyqa = lower_g,
      upper.bobyqa = upper_g, maxit.bobyqa = maxit.bobyqa,
      bob.TF = TRUE, verbose = verbose
    )
    start_v <- Opt.Bobyqa$start_v
    start_feval <- Opt.Bobyqa$start_feval
    bob1 <- Opt.Bobyqa$bob1

    upper_ps <- pmin(start_v + differ, upper_g)
    Opt.Psoptim <- opt.psoptim(
      fn = like.tfe.greene, start_v, lower.psoptim = c(rep(.SFA_CONSTANTS$MIN_POSITIVE, 2), start_v[-c(1:2)] - differ),
      rand.psoptim = rand.psoptim,
      upper.psoptim = upper_ps, maxit.psoptim = maxit.psoptim, psopt.TF = PSopt, verbose = verbose
    )
    start_v <- Opt.Psoptim$start_v
    start_feval <- Opt.Psoptim$start_feval
    opt00 <- Opt.Psoptim$opt00

    upper_opt <- pmin(start_v + differ, upper_g)
    Opt.Optim <- opt.optim(
      fn = like.tfe.greene, start_v = start_v, lower.optim = lower_g,
      upper.optim = upper_opt, maxit.optim = maxit.optim, opt.TF = optHessian,
      method = Method, optHessian = optHessian, verbose = verbose
    )
    start_v <- Opt.Optim$start_v
    start_feval <- Opt.Optim$start_feval
    opt <- Opt.Optim$opt

    End.Time <- end.time(Start.Time)

    if (optHessian == FALSE & PSopt == FALSE) {
      opt <- .as_optim(bob1)
    }
    if (optHessian == FALSE & PSopt == TRUE) {
      opt <- opt00
    }

    beta <- opt$par[-c(1:2)]
    lamb <- if (gamma == FALSE) opt$par[1] else sqrt(opt$par[1] / (1 - opt$par[1]))
    sig <- opt$par[2]
    sig_u <- (lamb * sig) / sqrt(1 + lamb^2)
    sig_v <- sig_u / lamb

    ## Pinned at the cap => the search left the interior basin for the
    ## deterministic-frontier boundary described above.
    if (isTRUE(lamb >= tfe_lambda_max * (1 - 1e-6))) {
      warning("psfm(model_name = \"TFE\"): lambda converged to its upper bound (",
        format(tfe_lambda_max), "), i.e. sigma_v -> 0. Greene's true fixed ",
        "effects likelihood always has a supremum on that boundary (the ",
        "deterministic frontier alpha_i = max_t(y_it - x_it'beta)), and for ",
        "these data no interior maximum was found below the bound. Treat the ",
        "reported lambda as the constraint rather than an estimate; consider ",
        "model_name = \"TFE_WMLE\", which is not subject to this degeneracy.",
        call. = FALSE
      )
    }

    ## Firm effects at the final estimates.
    r <- y_s - as.vector(X_s %*% beta)
    alpha_hat <- .tfe_alpha_profile(r, gid, N, lamb, sig)
    if (is.null(alpha_hat)) alpha_hat <- rep(NA_real_, N)
    r_hat_m <- inefdec_n * alpha_hat
    names(r_hat_m) <- indiv

    eps_hat <- r - alpha_hat[gid]
    exp_u_hat <- .te_battese_coelli(
      mu_star = -eps_hat * sig_u^2 / sig^2,
      sigma_star = sig_u * sig_v / sig
    )
    u_hat <- .jlms_u(
      mu_star = -eps_hat * sig_u^2 / sig^2,
      sigma_star = sig_u * sig_v / sig
    )

    ## solve() on a singular Hessian errors outright.
    st_err <- if (.hessian_unusable(opt$hessian) | optHessian == FALSE) {
      rep(NA, length(opt$par))
    } else {
      tryCatch(suppressWarnings(.sfa_se_from_var(diag(solve(opt$hessian)))),
        error = function(e) rep(NA_real_, length(opt$par))
      )
    }
    t_val <- opt$par / st_err
    out[1, ] <- opt$par
    out[2, ] <- st_err
    out[3, ] <- t_val

    ## suppressWarnings() above discards R's own "NaNs produced", which was the
    ## only signal that a standard error had gone missing (A65).
    .sm <- if (optHessian == TRUE) {
      .se_missing_report(out["st_err", ], colnames(out), opt$hessian,
        paste0("psfm(model_name = \"", model_name, "\"): ")
      )
    } else {
      NULL
    }
    if (!is.null(.sm)) warning(.sm$message, call. = FALSE)

    results <- list(
      t(out), c(opt), End.Time, start_v, r_hat_m, exp_u_hat, u_hat, model_name,
      formula, data, .out_row(out, "par"), .out_row(out, "st_err"), .out_row(out, "t-val"), call
    )
    class(results) <- "sfareg"
    names(results) <- c(
      "out", "opt", "total_time", "start_v", "r_hat_m", "exp_u_hat", "u_hat", "model_name",
      "formula", "data", "coefficients", "std.errors", "t.values", "call"
    )
    results$inefdec <- isTRUE(inefdec)
    ## Appended, not rebuilt: re-listing a long value vector against a
    ## long name vector to add one field is how a misalignment gets in.
    if (!is.null(.sm)) results$se_unresolved <- .sm
    return(results)
  }
  if (model_name == "FD") {
    Start.Time <- start.time()

    ## The sigma_v design, and its per-firm slices. Intercept-only when
    ## `vhet` is NULL, which is the homoskedastic case.
    ##
    ## THE BLOCK PARAMETERIZES THE VARIANCE, sigma_v,it^2 = exp(zv'delta_v),
    ## not the standard deviation. That is the slot's existing meaning here --
    ## the homoskedastic parameter is `sig_v2` -- and it is also psfm()'s
    ## family convention, the one GTRE_Z and TRE_Z already use. ttsfm() and
    ## zsfm() put their `vhet` block on the log-SD scale because THEIR slots
    ## hold standard deviations; the three agree with their own neighbours
    ## rather than with each other, which is the existing inconsistency
    ## CLAUDE.md records, not a new one.
    Zv <- .het_design(vhet, data, "vhet", caller = "psfm")
    n_zv_vars <- ncol(Zv)
    .fd_sv2 <- function(d) {
      exp(pmin(as.numeric(Zv %*% d), .SFA_CONSTANTS$EXP_CLIP_UPPER))
    }

    ## Var(D v_i) for one firm, from that firm's per-period noise variances.
    ## (D v)_t = v_{t+1} - v_t, so the diagonal is sv2[t+1] + sv2[t] and the
    ## first off-diagonal is -sv2[t+1]; everything else is zero. With sv2
    ## constant this is exactly sigma_v^2 * SIGMA[[i]], the matrix the
    ## homoskedastic path builds, which is the check that the generalisation
    ## is the right one.
    .fd_dvar <- function(sv2) {
      m <- length(sv2) - 1L
      S <- matrix(0, m, m)
      diag(S) <- sv2[-1L] + sv2[-length(sv2)]
      if (m > 1L) {
        off <- -sv2[2:m]
        S[cbind(seq_len(m - 1L), 2:m)] <- off
        S[cbind(2:m, seq_len(m - 1L))] <- off
      }
      S
    }

    ## The sigma_v block's starting value: the moment estimate of sigma_v^2 on
    ## the block's intercept, slopes at zero, so the fit begins from the
    ## homoskedastic model.
    .sv2_block <- NULL
    if (isTRUE(is.numeric(start_val))) {
      start_v <- start_val
    } else {
      beta_hat <- plm_fd$coefficients[c(x_vars_vec)]
      epsilon_hat <- plm_fd$residuals
      beta_se <- as.data.frame(summary(plm_fd)[1])$coefficients.Std..Error
      sfa_eps <- pcs_c(Y = as.numeric(epsilon_hat))[[1]]$par

      exp_u <- sfa_eps[3]
      sigma_v <- sqrt(sfa_eps[2]^2 / (1 + sfa_eps[1]^2)) # coef(sfa_eps,extraPar=TRUE)[c("sigmaV")]
      sigma_u <- sigma_v * sfa_eps[1] # coef(sfa_eps,extraPar=TRUE)[c("sigmaU")]

      sigmaSq_u <- sigma_u^2
      sigmaSq_v <- sigma_v^2
      mu <- 0.1
      delta <- rep(0.1, length(z_vars))
      .sv2_block <- if (is.null(vhet)) {
        sigmaSq_v
      } else {
        ## log(sigma_v^2) on the intercept, because this block IS the
        ## variance (see the note where Zv is built).
        .het_block_start(Zv, sqrt(sigmaSq_v), "var")
      }
      start_v <- unname(c(sigmaSq_u, .sv2_block, mu, beta_hat, delta))
    }


    out <- matrix(0, nrow = 3, ncol = length(start_v))
    rownames(out) <- c("par", "st_err", "t-val")
    colnames(out) <- c("sig_u2",
      if (is.null(vhet)) "sig_v2" else paste0("Zv.", colnames(Zv)),
      "mu", x_vars_vec, z_vars)


    indiv <- noquote(as.vector(unique(data[, c(individual)])))
    t <- rep(0, N)
    data_i <- as.list(rep(0, N))
    Y <- as.list(rep(0, N))
    Y_diff <- as.list(rep(0, N))
    eps <- as.list(rep(0, N))
    data_i_vars <- as.list(rep(0, N))
    data_i_vars_diff <- as.list(rep(0, N))
    SIGMA <- as.list(rep(0, N))
    data_z_vars <- as.list(rep(0, N))
    Zv_i <- as.list(rep(0, N))

    for (ii in seq_len(N)) {
      .rows <- which(data[, c(individual)] == indiv[ii])
      Zv_i[[ii]] <- Zv[.rows, , drop = FALSE]
      data_i[[ii]] <- data[.rows, ]
      t[ii] <- nrow(data_i[[ii]])
      Y[[ii]] <- as.numeric(data_i[[ii]][, y_var])
      ## Precomputed once.
      Y_diff[[ii]] <- diff(Y[[ii]], lag = 1)
      data_i_vars[[ii]] <- data.frame(data_i[[ii]][, c(x_vars_vec)])
      data_i_vars_diff[[ii]] <- diff(as.matrix(data_i_vars[[ii]]), lag = 1)
      data_z_vars[[ii]] <- data.frame(data_i[[ii]][, c(z_vars)])

      if (t[ii] < 2L) {
        stop("psfm(model_name = \"FD\"): unit ", indiv[ii], " has only one ",
          "usable observation, so it has no first difference. Drop units ",
          "observed once.",
          call. = FALSE
        )
      }
      if (t[ii] == 2) {
        SIGMA[[ii]] <- 2
      }
      if (t[ii] == 3) {
        SIGMA[[ii]] <- matrix(c(2, -1, -1, 2), 2, 2)
      }
      if (t[ii] > 3) {
        SIGMA[[ii]] <- matrix(0, nrow = t[ii] - 1, ncol = t[ii] - 1)
        diag(SIGMA[[ii]]) <- 2
        diag(SIGMA[[ii]][-1, ]) <- -1
        diag(SIGMA[[ii]][, -1]) <- -1
      }
    }

    like.fd <- function(x, per_obs = FALSE) {
      ## Width of the sigma_v block; 1 unless `vhet` was given. The layout is
      ## (sigma_u^2, <sigma_v block>, mu, beta, delta), so everything after
      ## the block shifts by nzv - 1 and by nothing at all when it is absent.
      nzv <- n_zv_vars
      .mu <- x[2L + nzv]
      for (q in seq_len(n_x_vars)) {
        v <- q + 2L + nzv
        x_x_vec[q] <- x[v]
      }

      for (qq in seq_len(n_z_vars)) {
        m <- v + qq
        z_z_vec[qq] <- x[m]
      }

      ## The firm's noise variances, once per likelihood evaluation.
      .sv2 <- if (is.null(vhet)) NULL else .fd_sv2(x[1L + seq_len(nzv)])

      fn1 <- function(i) {
        ## Y_diff[[i]]/data_i_vars_diff[[i]] precomputed once above.
        eps_t <- Y_diff[[i]]
        eps_h <- rep(0, t[i])

        for (qq in seq_len(n_x_vars)) {
          eps_t <- eps_t - x_x_vec[qq] * data_i_vars_diff[[i]][, qq]
        }
        for (qq in seq_len(n_z_vars)) {
          eps_h <- eps_h + z_z_vec[qq] * as.numeric(data_z_vars[[i]][, qq])
        }

        eps_h <- diff(exp(eps_h), lag = 1)
        eps_t <- eps_t * inefdec_n ## not exactly sure if this is sufficient for cost
        SIG <- if (is.null(vhet)) {
          x[2] * SIGMA[[i]]
        } else {
          .fd_dvar(.sv2[which(data[, c(individual)] == indiv[i])])
        }
        sig_star2 <- (t(eps_h) %*% qr.solve(SIG) %*% eps_h + (1 / x[1]))^-1
        mu_star <- ((.mu / x[1]) - t(eps_t) %*% qr.solve(SIG) %*% eps_h) * sig_star2

        l1 <- -0.5 * (t[i] - 1) * log(2 * pi)
        ## l2 + l3 is -0.5 log det(SIG). In the homoskedastic case that
        ## factorises -- det(sigma_v^2 * SIGMA_i) = (sigma_v^2)^(T-1) * T --
        ## and the two terms below ARE that factorisation, kept verbatim so a
        ## homoskedastic fit is not moved by a single bit. With a `vhet` there
        ## is no factorisation and the determinant is taken directly.
        if (is.null(vhet)) {
          l2 <- -0.5 * log(t[i])
          l3 <- -0.5 * (t[i] - 1) * log(x[2])
        } else {
          l2 <- -0.5 * as.numeric(determinant(SIG, logarithm = TRUE)$modulus)
          l3 <- 0
        }
        l4 <- -0.5 * t(eps_t) %*% qr.solve(SIG) %*% eps_t
        l5 <- 0.5 * ((mu_star^2 / sig_star2) - ((.mu^2) / x[1]))
        l6 <- log(sqrt(sig_star2) * max(pnorm(mu_star / sqrt(sig_star2)), .SFA_CONSTANTS$MIN_POSITIVE))
        l7 <- -log(sqrt(x[1]) * max(pnorm(.mu / sqrt(x[1])), .SFA_CONSTANTS$MIN_POSITIVE))


        prod_vec_n <- sum(l1, l2, l3, l4, l5, l6, l7)
        return(-prod_vec_n)
      }

      fn1_apply <- unlist(lapply(1:N, fn1))

      if (isTRUE(per_obs)) {
        ## fn1() returns the NEGATIVE contribution; flip it back, one per firm.
        ll_i <- -fn1_apply
        ll_i[!is.finite(ll_i)] <- -sqrt(.SFA_CONSTANTS$MAX_VALUE / length(ll_i))
        return(unname(ll_i))
      }
      return(sum(fn1_apply[is.finite(fn1_apply)]))
    }

    ## Lower bounds. The homoskedastic sigma_v^2 slot is bounded positive
    ## because it IS a variance; the block holds a log-scale linear predictor,
    ## which is unbounded by construction, so its bound is dropped rather than
    ## widened. psoptim() needs FINITE bounds, hence the second form.
    .fd_lower <- function(free) {
      c(0.000001,
        if (is.null(vhet)) 0.000001 else rep(free, n_zv_vars),
        rep(-Inf, n_x_vars + 1), rep(-Inf, length(z_vars)))
    }
    .fd_lower_ps <- function(differ) {
      c(.SFA_CONSTANTS$MIN_POSITIVE,
        if (is.null(vhet)) {
          .SFA_CONSTANTS$MIN_POSITIVE
        } else {
          start_v[1L + seq_len(n_zv_vars)] - differ
        },
        start_v[-seq_len(1L + n_zv_vars)] - differ)
    }

    differ <- 2

    Opt.Bobyqa <- opt.bobyqa(
      fn = like.fd, start_v = start_v, lower.bobyqa = .fd_lower(-Inf),
      maxit.bobyqa = maxit.bobyqa, bob.TF = TRUE, verbose = verbose
    )
    start_v <- Opt.Bobyqa$start_v
    start_feval <- Opt.Bobyqa$start_feval
    bob1 <- Opt.Bobyqa$bob1

    Opt.Psoptim <- opt.psoptim(
      fn = like.fd, start_v = start_v, lower.psoptim = .fd_lower_ps(differ),
      rand.psoptim = rand.psoptim,
      upper.psoptim = c(start_v + differ), maxit.psoptim, psopt.TF = PSopt, verbose = verbose
    )
    start_v <- Opt.Psoptim$start_v
    start_feval <- Opt.Psoptim$start_feval
    opt00 <- Opt.Psoptim$opt00

    Opt.Optim <- opt.optim(
      fn = like.fd, start_v = start_v, lower.optim = .fd_lower(-Inf),
      upper.optim = c(start_v + differ), maxit.optim = maxit.optim, opt.TF = optHessian, method = Method, optHessian = optHessian, verbose = verbose
    )
    start_v <- Opt.Optim$start_v
    start_feval <- Opt.Optim$start_feval
    opt <- Opt.Optim$opt

    End.Time <- end.time(Start.Time)

    if (optHessian == FALSE & PSopt == FALSE) {
      opt <- .as_optim(bob1)
      st_err <- rep(NA, length(opt$par))
    }

    if (optHessian == FALSE & PSopt == TRUE) {
      opt <- opt00
      st_err <- rep(NA, length(opt$par))
    }

    ## TE Measurements: ui's
    .nzv <- n_zv_vars
    NX <- n_x_vars + 2L + .nzv
    NZ1 <- NX + 1L
    NZ2 <- NX + n_z_vars
    beta <- opt$par[(2L + .nzv) + seq_len(n_x_vars)]
    delta <- opt$par[NZ1:NZ2]
    sigu2 <- opt$par[1]
    sigv2 <- if (is.null(vhet)) opt$par[2] else NA_real_
    .sv2_hat <- if (is.null(vhet)) NULL else .fd_sv2(opt$par[1L + seq_len(.nzv)])
    mu <- opt$par[2L + .nzv]
    u_hat <- rep(0, sum(t))
    exp_u_hat <- rep(0, sum(t))
    h_hat <- exp(as.matrix(data.frame(subset(data, select = z_vars))) %*% delta)

    ## eps_t/eps_h/SIG/sig_star2/mu_star below do not depend on `tt` at all
    ## (only the final u_hat[num] line does, via h_hat[num]).
    for (i in seq_len(N)) {
      eps_t <- Y_diff[[i]]

      ## `beta` and `delta` are the SAME vectors h_hat is built from, rather
      ## than a second set of positional indices into opt$par. Two
      ## independent index expressions for one quantity is how this loop came
      ## to read the wrong slots -- see below.
      for (qq in seq_len(n_x_vars)) {
        eps_t <- eps_t - beta[qq] * data_i_vars_diff[[i]][, qq]
      }

      ## eps_h is diff(exp(z'delta)), formed EXACTLY as like.fd() forms it.
      ##
      ## Two defects are fixed here, both of which left the fit itself --
      ## coefficients, standard errors, log-likelihood -- untouched and moved
      ## only u_hat/exp_u_hat, because nothing in this loop feeds back into
      ## the optimisation.
      ##
      ##  (1) the delta slice was `opt$par[3 + length(n_x_vars) + qq]`, and
      ##      `n_x_vars` is a COUNT, so `length(n_x_vars)` is 1 whatever the
      ##      model: with two or more regressors the loop read a beta where a
      ##      delta belongs. like.fd() uses `n_x_vars + 3 + qq` and is right;
      ##      the two sites disagreed.
      ##  (2) the scaling function was applied as diff(z'delta) rather than
      ##      diff(exp(z'delta)). h = exp(z'delta) is the Wang and Ho (2010)
      ##      scaling function, which `h_hat` immediately above forms
      ##      correctly, so this site was the only one missing the exp().
      eps_h <- rep(0, t[i])
      for (qq in seq_len(n_z_vars)) {
        eps_h <- eps_h + delta[qq] * as.numeric(data_z_vars[[i]][, qq])
      }
      eps_h <- diff(exp(eps_h), lag = 1)

      eps_t <- eps_t * inefdec_n
      SIG <- if (is.null(vhet)) {
        sigv2 * SIGMA[[i]]
      } else {
        .fd_dvar(.sv2_hat[which(data[, c(individual)] == indiv[i])])
      }
      sig_star2 <- (t(eps_h) %*% qr.solve(SIG) %*% eps_h + (1 / sigu2))^-1
      mu_star <- ((mu / sigu2) - t(eps_t) %*% qr.solve(SIG) %*% eps_h) * sig_star2

      for (tt in seq_len(t[i])) {
        num <- if (i > 1) {
          cumsum(t)[i - 1] + tt
        } else {
          tt
        }
        u_hat[num] <- h_hat[num] * (mu_star + (sqrt(sig_star2) * dnorm(mu_star / sqrt(sig_star2)) / max(pnorm(mu_star / sqrt(sig_star2)), .SFA_CONSTANTS$MIN_POSITIVE)))
        ## E[exp(-h_it u*_i) | e_i], Battese-Coelli under the u* posterior,
        ## not exp(-E[u_it | e_i]) (A99).
        exp_u_hat[num] <- .te_battese_coelli(
          h_hat[num] * as.numeric(mu_star), h_hat[num] * sqrt(as.numeric(sig_star2))
        )
      }
    }

    st_err <- if (.hessian_unusable(opt$hessian) | optHessian == FALSE) {
      rep(NA, length(opt$par))
    } else {
      ## qr.solve, not solve, which is why A64's sweep and A65's first pass
      ## both missed this site. Same two defects as its six siblings (A65).
      tryCatch(suppressWarnings(.sfa_se_from_var(diag(qr.solve(opt$hessian)))),
        error = function(e) rep(NA_real_, length(opt$par))
      )
    }
    t_val <- opt$par / st_err
    out[1, ] <- opt$par
    out[2, ] <- st_err
    out[3, ] <- t_val

    ## suppressWarnings() above discards R's own "NaNs produced", which was the
    ## only signal that a standard error had gone missing (A65).
    .sm <- if (optHessian == TRUE) {
      .se_missing_report(out["st_err", ], colnames(out), opt$hessian,
        paste0("psfm(model_name = \"", model_name, "\"): ")
      )
    } else {
      NULL
    }
    if (!is.null(.sm)) warning(.sm$message, call. = FALSE)
    results <- list(t(out), c(opt), End.Time, start_v, model_name, formula, u_hat, h_hat, exp_u_hat, data, .out_row(out, "par"), .out_row(out, "st_err"), .out_row(out, "t-val"), call)
    class(results) <- "sfareg"
    names(results) <- c("out", "opt", "total_time", "start_v", "model_name", "formula", "u_hat", "h_hat", "exp_u_hat", "data", "coefficients", "std.errors", "t.values", "call")
    results$inefdec <- isTRUE(inefdec)
    ## With `vhet` given there is no single sig_v2 row in out[, "par"], so the
    ## fitted per-observation noise scale is stored rather than left to be
    ## rebuilt from the deltas.
    if (!is.null(vhet)) {
      results$vhet <- vhet
      results$sigma_v <- sqrt(.sv2_hat)
    }
    ## Appended, not rebuilt: re-listing a long value vector against a
    ## long name vector to add one field is how a misalignment gets in.
    if (!is.null(.sm)) results$se_unresolved <- .sm
    if (isTRUE(keep_objective)) {
      results$objective <- like.fd
      results$n_units <- N
    }
    return(results)
  }
  if (model_name == "GTRE_SEQ1") {
    Start.Time <- start.time()
    .gtre_seq_finiteT_warning(N, nrow(data), "GTRE_SEQ1")

    ## Sequential Method -- each stage is an ordinary cross-sectional
    ## intercept-only normal-half-normal fit of one composite residual.
    fit_eps <- .fit_nhn_intercept(as.numeric(epsilon_hat), inefdec_n = inefdec_n)
    fit_alp <- .fit_nhn_intercept(as.numeric(alpha_hat), inefdec_n = inefdec_n)

    reparam_gs <- function(p) {
      sv <- p[1]
      su <- p[2]
      c(gamma = (su * su) / (sv * sv + su * su), sigmaSq = sv * sv + su * su)
    }
    gs_se <- function(fit) {
      p <- fit$par[1:2]
      if (.hessian_unusable(fit$hessian)) {
        return(c(NA_real_, NA_real_))
      }
      jac <- tryCatch(numDeriv::jacobian(reparam_gs, p), error = function(e) NULL)
      vc <- tryCatch(solve(fit$hessian)[1:2, 1:2], error = function(e) NULL)
      if (is.null(jac) || is.null(vc)) {
        c(NA_real_, NA_real_)
      } else {
        suppressWarnings(.sfa_se_from_var(diag(jac %*% vc %*% t(jac))))
      }
    }

    sigma_v <- fit_eps$par[1]
    sigma_u <- fit_eps$par[2]
    ## .fit_nhn_intercept() returns (TWO-sided sd, ONE-sided sd, intercept).
    sigma_r <- fit_alp$par[1]
    sigma_h <- fit_alp$par[2]
    exp_u <- fit_eps$par[3]
    exp_eta <- fit_alp$par[3]
    beta_0 <- beta_0_st + exp_u + exp_eta
    Lambda <- sigma_u / sigma_v
    Sigma <- sqrt(sigma_u^2 + sigma_v^2)
    sigma_se_r <- NA
    sigma_r_se <- NA
    sigma_h_se <- NA
    lambda_se_r <- NA
    beta_0_se <- NA
    gs_eps <- reparam_gs(fit_eps$par[1:2])
    gs_alp <- reparam_gs(fit_alp$par[1:2])
    gamma_uv <- gs_eps[["gamma"]]
    sigmaSq_uv <- gs_eps[["sigmaSq"]]
    gamma_hr <- gs_alp[["gamma"]]
    sigmaSq_hr <- gs_alp[["sigmaSq"]]
    se_eps <- gs_se(fit_eps)
    se_alp <- gs_se(fit_alp)
    gamma_uv_se <- se_eps[1]
    sigmaSq_uv_se <- se_eps[2]
    gamma_hr_se <- se_alp[1]
    sigmaSq_hr_se <- se_alp[2]

    other_parms <- as.matrix(c(Lambda, Sigma, beta_0))
    rownames(other_parms) <- c("lambda", "sigma", "beta_0")
    start_v <- unname(c(gamma_uv, sigmaSq_uv, gamma_hr, sigmaSq_hr, beta_hat))
    out <- matrix(0, nrow = 3, ncol = length(start_v))
    rownames(out) <- c("par", "st_err", "t-val")
    colnames(out) <- if (isTRUE(intercept == 0)) {
      c("gamma_uv", "sigmaSq_uv", "gamma_hr", "sigmaSq_hr", colnames(data_x))
    } else {
      c("gamma_uv", "sigmaSq_uv", "gamma_hr", "sigmaSq_hr", colnames(data_x)[-c(1)])
    }

    End.Time <- end.time(Start.Time)
    ## Align by NAME, not by position: when the starting-value design was
    ## reduced for collinearity, plm has fewer coefficients than the requested
    ## formula has columns, and positional indexing silently misaligned them
    ## (or errored on the length mismatch).
    st_err <- c(
      gamma_uv_se, sigmaSq_uv_se, gamma_hr_se, sigmaSq_hr_se,
      .expand_start_se(beta_se_named, colnames(out)[-c(1:4)])
    )
    t_val <- start_v / st_err
    out[1, ] <- start_v
    out[2, ] <- st_err
    out[3, ] <- t_val
    results <- list(t(out), End.Time, other_parms, model_name, formula, data, .out_row(out, "par"), .out_row(out, "st_err"), .out_row(out, "t-val"), call)
    class(results) <- "sfareg"
    names(results) <- c("out", "total_time", "other_parms", "model_name", "formula", "data", "coefficients", "std.errors", "t.values", "call")
    results$inefdec <- isTRUE(inefdec)
    return(results)
  }
  if (model_name == "SSFE") {
    ## Schmidt & Sickles (1984, JBES) fixed-effects (LSDV) stochastic frontier
    ## estimator -- a genuinely different.
    Start.Time <- start.time()

    ## index = individual is required: by this point `data` has been through
    ## data_proc2() and is a plain data.frame.
    plm_ss <- .quiet_time_index(plm(formula_x, data,
      effect = "individual", model = "within",
      index = individual
    ), formula_x)

    beta_hat_ss <- plm_ss$coefficients[x_vars_vec]
    beta_se_ss <- summary(plm_ss)$coefficients[x_vars_vec, "Std. Error"]

    alpha_hat <- as.numeric(fixef(plm_ss))
    names(alpha_hat) <- names(fixef(plm_ss))

    ## Firm-specific inefficiency from the fixed effects (Schmidt &
    ## Sickles, 1984): distance from the best-performing firm.
    if (isTRUE(inefdec)) {
      u_hat <- max(alpha_hat) - alpha_hat
    } else {
      u_hat <- alpha_hat - min(alpha_hat)
    }
    exp_u_hat <- exp(-u_hat)

    End.Time <- end.time(Start.Time)

    out <- matrix(0, nrow = 3, ncol = length(beta_hat_ss))
    rownames(out) <- c("par", "st_err", "t-val")
    colnames(out) <- x_vars_vec
    out[1, ] <- beta_hat_ss
    out[2, ] <- beta_se_ss
    out[3, ] <- out[1, ] / out[2, ]

    ## No log-likelihood or opt object: SSFE is not maximum likelihood, so
    ## logLik()/AIC()/BIC() return NA with a warning.
    results <- list(
      t(out), End.Time, model_name, formula, data, alpha_hat, u_hat, exp_u_hat,
      .out_row(out, "par"), .out_row(out, "st_err"), .out_row(out, "t-val"), call
    )
    class(results) <- "sfareg"
    names(results) <- c(
      "out", "total_time", "model_name", "formula", "data", "alpha_hat", "u_hat", "exp_u_hat",
      "coefficients", "std.errors", "t.values", "call"
    )
    results$inefdec <- isTRUE(inefdec)
    return(results)
  }
  if (model_name %in% c("PL80", "BC92", "K1990", "K1990modified")) {
    ## Time-invariant panel stochastic frontier (Pitt and Lee, 1980, JoE) and
    ## three time-decay generalizations of it.
    Start.Time <- start.time()

    time_var <- if (is.null(time)) {
      ave(seq_len(nrow(data)), data[[individual]], FUN = seq_along)
    } else {
      ## data[[time]] can come back as a factor/pseries here.
      tv <- data[[time]]
      if (is.factor(tv)) as.numeric(as.character(tv)) else as.numeric(tv)
    }
    Tref_pl <- max(time_var)

    X_pl <- model.matrix(formula_x, data = data)
    y_pl <- as.numeric(data[[y_var]])
    K_pl <- ncol(X_pl)
    idx_by_firm <- split(seq_len(nrow(data)), data[[individual]], drop = TRUE)
    time_by_firm <- lapply(idx_by_firm, function(idx) time_var[idx])

    ## Number and names of this model's extra (decay) parameters beyond
    ## (sigma_v, sigma_u, beta).
    n_decay <- c(PL80 = 0L, BC92 = 1L, K1990 = 2L, K1990modified = 2L)[[model_name]]
    decay_names <- switch(model_name,
      PL80 = character(0),
      BC92 = "time",
      K1990 = c("b", "c"),
      K1990modified = c("d", "e")
    )

    like.pl <- function(x, per_obs = FALSE) {
      sigma_v <- x[1]
      sigma_u <- x[2]
      beta <- x[3:(2 + K_pl)]
      decay_par <- if (n_decay > 0) x[(3 + K_pl):(2 + K_pl + n_decay)] else numeric(0)

      ## The penalty has to keep its length when per-firm contributions are
      ## asked for: estfun() differences this, and a length-1 return next to a
      ## length-N one silently recycles into a nonsense score column.
      .bail <- function() {
        if (isTRUE(per_obs)) rep(-1e12 / length(idx_by_firm), length(idx_by_firm)) else 1e12
      }

      if (!all(is.finite(c(sigma_v, sigma_u, decay_par))) || sigma_v <= 0 || sigma_u <= 0) {
        return(.bail())
      }

      resid_all <- inefdec_n * (y_pl - as.vector(X_pl %*% beta))

      ll_i <- function(idx, t_i) {
        e_i <- resid_all[idx]
        Ti <- length(e_i)
        B_it <- .build_Bit(model_name, t_i, Tref_pl, decay_par)
        SSE <- sum(e_i * e_i)
        S1 <- sum(B_it * e_i)
        S2 <- sum(B_it * B_it)
        denom <- pmax(S2 * sigma_u * sigma_u + sigma_v * sigma_v, .SFA_CONSTANTS$MIN_POSITIVE)
        z <- -sigma_u * S1 / (sigma_v * sqrt(denom))
        log(2) - (Ti / 2) * log(2 * pi) - (Ti - 1) * log(sigma_v) - 0.5 * log(denom) -
          SSE / (2 * sigma_v * sigma_v) + sigma_u * sigma_u * S1 * S1 / (2 * sigma_v * sigma_v * denom) +
          pnorm(z, log.p = TRUE)
      }
      ll_vec <- mapply(ll_i, idx_by_firm, time_by_firm)
      if (isTRUE(per_obs)) {
        ## Positive, full length, non-finite floored rather than dropped --
        ## the score matrix needs one row per firm in firm order.
        ll_vec[!is.finite(ll_vec)] <- -sqrt(.SFA_CONSTANTS$MAX_VALUE / length(ll_vec))
        return(unname(ll_vec))
      }
      -sum(ll_vec[is.finite(ll_vec)])
    }

    ## Starting values: OLS beta, residual variance split evenly between
    ## sigma_u^2/sigma_v^2.
    ols_pl <- lm.fit(X_pl, y_pl)
    resid_var <- max(mean((inefdec_n * ols_pl$residuals)^2), .SFA_CONSTANTS$MIN_POSITIVE)
    ## sigma_u starts ABOVE sigma_v rather than at an equal split of the
    ## residual variance.
    start_v <- c(
      sqrt(resid_var) / 2, sqrt(resid_var), unname(coef(ols_pl)),
      rep(0, n_decay)
    )
    n_par <- length(start_v)

    lower_pl <- c(.SFA_CONSTANTS$MIN_POSITIVE, .SFA_CONSTANTS$MIN_POSITIVE, rep(-Inf, n_par - 2))

    ## nlminb first.
    Opt.Nlminb <- opt.nlminb(
      fn = like.pl, start_v = start_v, lower.nlminb = lower_pl,
      maxit.nlminb = maxit.nlminb, nlminb.TF = TRUE, verbose = verbose
    )
    start_v <- Opt.Nlminb$start_v

    Opt.Bobyqa <- opt.bobyqa(
      fn = like.pl, start_v = start_v, lower.bobyqa = lower_pl,
      maxit.bobyqa = maxit.bobyqa, bob.TF = TRUE, verbose = verbose
    )
    start_v <- Opt.Bobyqa$start_v
    start_feval <- Opt.Bobyqa$start_feval
    bob1 <- Opt.Bobyqa$bob1

    differ <- 2
    Opt.Psoptim <- opt.psoptim(
      fn = like.pl, start_v, lower.psoptim = c(rep(.SFA_CONSTANTS$MIN_POSITIVE, 2), start_v[-c(1:2)] - differ),
      rand.psoptim = rand.psoptim,
      upper.psoptim = c(start_v + differ), maxit.psoptim = maxit.psoptim, psopt.TF = PSopt, verbose = verbose
    )
    start_v <- Opt.Psoptim$start_v
    start_feval <- Opt.Psoptim$start_feval
    opt00 <- Opt.Psoptim$opt00

    Opt.Optim <- opt.optim(
      fn = like.pl, start_v = start_v, lower.optim = lower_pl, upper.optim = rep(Inf, n_par),
      maxit.optim = maxit.optim, opt.TF = TRUE, method = Method, optHessian = optHessian, verbose = verbose
    )
    start_v <- Opt.Optim$start_v
    start_feval <- Opt.Optim$start_feval
    opt <- Opt.Optim$opt

    if (optHessian == FALSE & PSopt == FALSE) {
      opt <- .as_optim(bob1)
    }
    if (optHessian == FALSE & PSopt == TRUE) {
      opt <- opt00
    }

    par_hat <- opt$par
    sigma_v_hat <- par_hat[1]
    sigma_u_hat <- par_hat[2]
    beta_hat_pl <- par_hat[3:(2 + K_pl)]
    decay_hat <- if (n_decay > 0) par_hat[(3 + K_pl):(2 + K_pl + n_decay)] else numeric(0)
    sigmaSq_hat <- sigma_v_hat^2 + sigma_u_hat^2
    gamma_hat <- sigma_u_hat^2 / sigmaSq_hat

    ## Delta-method Jacobian from the optimizer's own.
    par_names <- c(colnames(X_pl), "sigmaSq", "gamma", decay_names)
    reparam <- function(p) {
      sv <- p[1]
      su <- p[2]
      b <- p[3:(2 + K_pl)]
      dcy <- if (n_decay > 0) p[(3 + K_pl):(2 + K_pl + n_decay)] else NULL
      c(b, sv^2 + su^2, su^2 / (sv^2 + su^2), dcy)
    }
    out <- matrix(0, nrow = 3, ncol = length(par_names))
    rownames(out) <- c("par", "st_err", "t-val")
    colnames(out) <- par_names
    out[1, ] <- reparam(par_hat)

    ## Built here rather than inside the st_err branch below, because vcov()
    ## needs it too: this model ESTIMATES (sigma_v, sigma_u, beta, decay) and
    ## REPORTS (beta, sigmaSq, gamma, decay), so the two scales differ by a
    ## permutation as well as a transformation. Without it vcov() returned the
    ## estimation-scale inverse Hessian under the reported names, which put
    ## Var(sigma_v) on the intercept and Var(beta) on sigmaSq.
    jac_rep <- tryCatch(numDeriv::jacobian(reparam, par_hat), error = function(e) NULL)

    st_err <- if (.hessian_unusable(opt$hessian) | optHessian == FALSE) {
      rep(NA, length(par_names))
    } else {
      vc <- tryCatch(solve(opt$hessian), error = function(e) NULL)
      if (is.null(jac_rep) || is.null(vc)) {
        rep(NA, length(par_names))
      } else {
        suppressWarnings(.sfa_se_from_var(diag(jac_rep %*% vc %*% t(jac_rep))))
      }
    }
    out[2, ] <- st_err
    out[3, ] <- out[1, ] / out[2, ]

    ## Per-observation predicted efficiency, E[exp(-B_it*u_i)|eps_i].
    resid_hat_all <- inefdec_n * (y_pl - as.vector(X_pl %*% beta_hat_pl))
    exp_u_hat <- rep(NA_real_, nrow(data))
    for (nm in names(idx_by_firm)) {
      idx <- idx_by_firm[[nm]]
      t_i <- time_by_firm[[nm]]
      e_i <- resid_hat_all[idx]
      B_it <- .build_Bit(model_name, t_i, Tref_pl, decay_hat)
      S1 <- sum(B_it * e_i)
      S2 <- sum(B_it * B_it)
      denom <- pmax(S2 * sigma_u_hat^2 + sigma_v_hat^2, .SFA_CONSTANTS$MIN_POSITIVE)
      sigma_star2 <- (sigma_v_hat^2 * sigma_u_hat^2) / denom
      sigma_star <- sqrt(sigma_star2)
      mu_star <- -sigma_star2 * S1 / sigma_v_hat^2
      ratio <- mu_star / sigma_star
      exp_u_hat[idx] <- exp(-B_it * mu_star + (B_it^2) * sigma_star2 / 2) *
        pmax(pnorm(ratio - B_it * sigma_star), .SFA_CONSTANTS$MIN_POSITIVE) /
        pmax(pnorm(ratio), .SFA_CONSTANTS$MIN_POSITIVE)
    }

    End.Time <- end.time(Start.Time)

    results <- list(
      t(out), opt, End.Time, model_name, formula, data, exp_u_hat,
      .out_row(out, "par"), .out_row(out, "st_err"), .out_row(out, "t-val"), call
    )
    class(results) <- "sfareg"
    names(results) <- c(
      "out", "opt", "total_time", "model_name", "formula", "data", "exp_u_hat",
      "coefficients", "std.errors", "t.values", "call"
    )
    results$inefdec <- isTRUE(inefdec)
    ## The row keeps frontier's name "time"; this is the same row as "eta".
    if (model_name == "BC92") results$eta <- t(out)["time", ]
    if (!is.null(jac_rep)) results$par_scale <- jac_rep
    if (isTRUE(keep_objective)) {
      results$objective <- like.pl
      results$n_units <- length(idx_by_firm)
    }
    return(results)
  }
  if (model_name == "GTRE_SEQ2") {
    Start.Time <- start.time()
    .gtre_seq_finiteT_warning(N, nrow(data), "GTRE_SEQ2")
    ## Sequential Method following 1995 paper: invert the second and third
    ## moments of alpha_hat and epsilon_hat. The moment inversion lives in .gtre_two_step() so GTRE_FML can seed
    ## its FIML search from the same decomposition.
    .ts <- .gtre_two_step(epsilon_hat, alpha_hat, beta_0_st)
    gamma_uv <- .ts$gamma_uv
    gamma_hr <- .ts$gamma_hr
    sigmaSq_uv <- .ts$sigmaSq_uv
    sigmaSq_hr <- .ts$sigmaSq_hr
    beta_0 <- .ts$beta_0

    ## Delta-method SEs for the moment inversion (see .gtre_two_step_se).
    .se5 <- .gtre_two_step_se(
      epsilon_hat, alpha_hat,
      ## lengths of the two series, not nrow(data)/N: the starting-value
      ## design can drop incomplete rows, and n enters the moment variances.
      n_eps = length(as.numeric(epsilon_hat)), n_alp = length(as.numeric(alpha_hat)),
      beta_se1 = if (length(beta_se)) beta_se[1] else NA_real_
    )
    gamma_uv_se <- .se5[["gamma_uv"]]
    sigmaSq_uv_se <- .se5[["sigmaSq_uv"]]
    gamma_hr_se <- .se5[["gamma_hr"]]
    sigmaSq_hr_se <- .se5[["sigmaSq_hr"]]
    beta_0_se <- .se5[["beta_0"]]

    start_v <- if (is.na(beta_0_st)) {
      unname(c(gamma_uv, sigmaSq_uv, gamma_hr, sigmaSq_hr, beta_hat))
    } else {
      unname(c(gamma_uv, sigmaSq_uv, gamma_hr, sigmaSq_hr, beta_0, beta_hat))
    }
    End.Time <- end.time(Start.Time)
    out <- matrix(0, nrow = 3, ncol = length(start_v))
    rownames(out) <- c("par", "st_err", "t-val")
    colnames(out) <- if (isTRUE(intercept == 0)) {
      c("gamma_uv", "sigmaSq_uv", "gamma_hr", "sigmaSq_hr", colnames(data_x))
    } else {
      c("gamma_uv", "sigmaSq_uv", "gamma_hr", "sigmaSq_hr", colnames(data_x))
    }

    ## Name-aligned for the same reason as GTRE_SEQ1 above.
    st_err <- if (is.na(beta_0_st)) {
      c(gamma_uv_se, sigmaSq_uv_se, gamma_hr_se, sigmaSq_hr_se,
        .expand_start_se(beta_se_named, colnames(out)[-c(1:4)]))
    } else {
      c(gamma_uv_se, sigmaSq_uv_se, gamma_hr_se, sigmaSq_hr_se, beta_0_se,
        .expand_start_se(beta_se_named, colnames(out)[-c(1:5)]))
    }
    t_val <- start_v / st_err
    out[1, ] <- start_v
    out[2, ] <- st_err
    out[3, ] <- t_val

    ## look at individual sigmas
    Sigma_u <- sqrt(gamma_uv * sigmaSq_uv)
    Sigma_v <- sqrt((1 - gamma_uv) * sigmaSq_uv)
    Sigma_h <- sqrt(gamma_hr * sigmaSq_hr)
    Sigma_r <- sqrt((1 - gamma_hr) * sigmaSq_hr)
    ## Was sigma_u/sigma_v -- the start_panel() values from a DIFFERENT
    ## (likelihood) decomposition, reported beside SEQ2's own moment sigmas.
    Lambda <- Sigma_u / Sigma_v
    Sigma <- sqrt(sigmaSq_uv)

    other_parms <- as.matrix(c(Sigma_u, Sigma_v, Sigma_h, Sigma_r, Lambda, Sigma))
    rownames(other_parms) <- c("sigma_u", "sigma_v", "sigma_h", "sigma_r", "lambda", "sigma")

    results <- list(t(out), End.Time, other_parms, model_name, formula, data, .out_row(out, "par"), .out_row(out, "st_err"), .out_row(out, "t-val"), call)
    class(results) <- "sfareg"
    names(results) <- c("out", "total_time", "other_parms", "model_name", "formula", "data", "coefficients", "std.errors", "t.values", "call")
    results$inefdec <- isTRUE(inefdec)
    return(results)
  } else {
    stop(paste0(
      "model_name '", model_name, "' is a recognized choice for psfm() but has no implementation branch. ",
      "Valid choices are: \"TRE_Z\", \"GTRE_Z\", \"TRE\", \"GTRE\", \"GTRE_FML\", \"TFE\", \"TFE_WMLE\", \"FD\", \"GTRE_SEQ1\", \"GTRE_SEQ2\", \"SSFE\", \"PL80\", \"BC92\", \"K1990\", \"K1990modified\", \"CSS\", \"LS\", \"SSRE\", \"SSCRE\", \"KSS\"."
    ), call. = FALSE)
  }
}
