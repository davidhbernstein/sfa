## GTRE_Z and TRE_Z: sigma_v and sigma_r are positive, the rest unbounded.
.lo_z <- function(sv) {
  c(rep(.SFA_CONSTANTS$MIN_POSITIVE, 2), rep(-Inf, length(sv) - 2L))
}

## psfm() models fit by ML, whose score matrices estfun() can build (one row per
## firm).
.PSFM_SCORE_MODELS <- c(
  "GTRE", "TRE", "GTRE_Z", "TRE_Z", "GTRE_FML", "TFE_WMLE", "FD",
  "PL80", "PL80_MVTN", "BC92", "K1990", "K1990modified"
)

psfm <- function(formula,
                 model_name = c(
                   "TRE_Z", "GTRE_Z", "TRE", "GTRE", "GTRE_FML", "TFE",
                   "TFE_WMLE",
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
                 multistart = FALSE,
                 ...) {
  .sfa_reject_dots(match.call(expand.dots = FALSE)$..., "psfm", parent.frame())
  ## call/model_name resolution moved ahead of .check_model_formula_pipes() --
  ## see sfm.R's identical fix for why.
  call <- match.call()
  model_name <- .match_model_name(model_name, eval(formals()$model_name))

  ## A pdata.frame supplies the panel index the arguments leave out: without
  ## this a gapped panel's periods were taken as 1, 2, ... within each unit.
  if (!missing(data) && inherits(data, "pdata.frame")) {
    .pidx <- names(attr(data, "index"))
    if (missing(individual) && length(.pidx) >= 1L && .pidx[1L] %in%
      names(data)) {
      individual <- .pidx[1L]
    }
    if (is.null(time) && length(.pidx) >= 2L && .pidx[2L] %in% names(data)) {
      time <- .pidx[2L]
    }
  }

  ## HETEROSKEDASTIC NOISE, for "FD", and for "TRE"/"TRE_Z" by quadrature.
  if (!is.null(vhet)) {
    if (!inherits(vhet, "formula")) {
      stop("psfm(): `vhet` must be a one-sided formula, e.g. ~ z1 + z2.",
        call. = FALSE
      )
    }
    if (!model_name %in% c("FD", "TRE", "TRE_Z")) {
      stop("psfm(): `vhet` is implemented for model_name \"FD\", \"TRE\" and ",
        "\"TRE_Z\" only, not ", dQuote(model_name), ". The first-difference ",
        "likelihood carries the noise as a covariance matrix built from ",
        paste0(
          "per-observation variances, and TRE's exact likelihood is a ",
          "one-dimensional "
        ),
        paste0(
          "integral whose integrand takes them directly; the ",
          "simulated-ML families "
        ),
        "have no closed form once the noise varies within a firm, and the ",
        "moment-based and fixed-effects estimators have no sigma_v in an ",
        "objective at all.",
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
  if (!is.logical(antithetics) || length(antithetics) != 1L ||
    is.na(antithetics)) {
    stop("`antithetics` must be TRUE or FALSE.", call. = FALSE)
  }
  sim_ctrl <- list(
    sim_type = sim_type, antithetics = antithetics,
    burn = sim_burn, scrambling = sim_scrambling, prime = sim_prime
  )

  ## `estimator` selects HOW the four-component GTRE model is estimated.
  estimator_supplied <- !missing(estimator)
  estimator <- .match_model_name(estimator, eval(formals()$estimator),
    arg = "estimator"
  )

  if (identical(model_name, "GTRE")) {
    if (!estimator_supplied) {
      ## Same situation as the TFE rename above: an existing script asking for
      ## "GTRE" now gets a different estimator than it did.
      warning("model_name = \"GTRE\" now defaults to estimator = \"fiml\" ",
        "(full information ML via the closed-skew-normal representation). ",
        "Through sfa 1.1.3 it fitted the simulated-ML estimator, which is now ",
        paste0(
          "estimator = \"sml\". Pass `estimator` explicitly to silence ",
          "this warning."
        ),
        call. = FALSE
      )
    }

    ## FIML is built at a single T, so it cannot fit an unbalanced panel.
    if (identical(estimator, "fiml")) {
      ## Counted over the rows the fit will keep: data_proc() drops incomplete
      ## rows, so a panel balanced on paper can reach the FIML branch
      ## unbalanced.
      t_i <- tryCatch(
        {
          .fv <- intersect(c(all.vars(formula), individual, time), names(data))
          .ok <- stats::complete.cases(as.data.frame(data)[, .fv, drop = FALSE])
          as.numeric(table(as.character(data[[individual]][.ok])))
        },
        error = function(e) NULL
      )
      if (!is.null(t_i) && length(t_i) && length(unique(t_i)) != 1L) {
        if (estimator_supplied) {
          stop("estimator = \"fiml\" requires a balanced panel: the ",
            paste0(
              "closed-skew-normal representation is built at a single ",
              "T. Found T "
            ),
            "ranging from ", min(t_i), " to ", max(t_i), ". Use estimator = ",
            "\"sml\", which handles unbalanced panels.",
            call. = FALSE
          )
        }
        warning("Panel is unbalanced (T ranges from ", min(t_i), " to ",
          max(t_i),
          paste0(
            "), which the default estimator = \"fiml\" cannot fit. ",
            "Falling back to "
          ),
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

  ## `gamma` reparameterizes only the TFE likelihoods; elsewhere it was
  ## silently dropped.
  if (isTRUE(gamma) && !model_name %in% c("TFE", "TFE_WMLE")) {
    warning("`gamma = TRUE` only applies to model_name \"TFE\" and ",
      "\"TFE_WMLE\"; ",
      "ignored for \"", model_name, "\", which reports its own ",
      "parameterization.",
      call. = FALSE
    )
  }

  ## How TRE/TRE_Z integrate the firm effect.
  integration_supplied <- !missing(integration)
  integration <- match.arg(integration)
  if (integration_supplied && identical(integration, "quadrature") &&
    !model_name %in% c("TRE", "TRE_Z")) {
    stop("integration = \"quadrature\" is implemented for model_name \"TRE\" ",
      "and \"TRE_Z\" only, not ", dQuote(model_name), ". ",
      if (model_name %in% c("GTRE", "GTRE_Z")) {
        paste0(
          "GTRE's firm effects are two-dimensional; estimator = ",
          "\"fiml\" is its exact route."
        )
      } else {
        "Only the simulated-likelihood models integrate a firm effect."
      },
      call. = FALSE
    )
  }
  .gh_quad <- if (identical(
    integration,
    "quadrature"
  ) && model_name %in% c("TRE", "TRE_Z")) {
    .gauss_hermite_nodes(24L)
  } else {
    NULL
  }
  if (!is.null(vhet) && model_name %in% c(
    "TRE",
    "TRE_Z"
  ) && is.null(.gh_quad)) {
    stop("psfm(): `vhet` with model_name ", dQuote(model_name), " needs the ",
      "exact ",
      "likelihood, integration = \"quadrature\" (the default). The simulated ",
      "likelihood is not implemented with per-observation noise.",
      call. = FALSE
    )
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
  .torch_setup <- .sim_torch_setup(
    sim_backend, sim_device, sim_dtype,
    model_name
  )

  ## Exact derivatives by autograd through the torch evaluator, and the
  ## multistart Newton optimizer they make possible (gap N3). Both opt-in.
  derivatives <- match.arg(derivatives)
  optimizer <- match.arg(optimizer)
  .ms_k <- .fd_multistart_k(multistart, model_name)
  if (identical(derivatives, "autograd")) {
    if (is.null(.torch_setup)) {
      stop("derivatives = \"autograd\" differentiates the torch evaluator, ",
        "so it ",
        paste0(
          "needs sim_backend = \"torch\" (implemented for \"GTRE\" ",
          "with estimator = "
        ),
        "\"sml\" and for \"TRE\" with integration = \"simulate\").",
        call. = FALSE
      )
    }
    if (!identical(.torch_setup$dtype_name, "float64")) {
      stop("derivatives = \"autograd\" needs double precision: use sim_dtype ",
        "= ",
        paste0(
          "\"float64\" (sim_device = \"cpu\" or \"cuda\"; Apple's ",
          "\"mps\" has no float64)."
        ),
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
    warning("model_name = \"TFE\" now fits Greene's (2005) true fixed ",
      "effects MLE. ",
      "Through sfa 1.1.2 this name selected Chen, Schmidt and Wang's (2014) ",
      "within MLE, which is now model_name = \"TFE_WMLE\". Specify the name ",
      "explicitly to silence this warning.",
      call. = FALSE
    )
  }

  ## Not every estimator has a likelihood to retain; say so rather than
  ## silently returning a fit the score-based tools cannot use (gap H14).
  if (isTRUE(keep_objective) && !model_name %in% .PSFM_SCORE_MODELS) {
    warning("keep_objective = TRUE has no effect for model_name = \"",
      model_name,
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
  ## argument.
  formula <- .sfa_splice_het_formula(
    formula, model_name, list(uhet = uhet, hhet = hhet, scaling = scaling),
    "psfm"
  )
  .check_model_formula_pipes(formula, model_name)
  .check_optim_method(Method)

  ## Accept an ordinary data.frame (or tibble/data.table) as well as a
  ## plm::pdata.frame.
  data <- .as_panel_data(data, individual, time)
  ## Without `time`, the time-path models read the period off row order.
  if (is.null(time) &&
    model_name %in% c("BC92", "K1990", "K1990modified")) {
    warning("psfm(): no `time` given, so model_name = \"", model_name,
      "\" takes each row's period from its position within its `",
      individual, "` group. ",
      "The fit is wrong if rows are not in chronological order within each ",
      "unit or a unit has a gap. Pass `time = \"<period column>\"` or a ",
      "plm::pdata.frame.",
      call. = FALSE
    )
  }

  ## `y ~ .` means the other columns, not the panel index: written out against
  ## the data as given, the unit and period columns entered the frontier as
  ## regressors (a factor id is one dummy per firm), and every model failed.
  ## Without `time`, plm's index adds a period column called "time" of its
  ## own, which the dot picked up too.
  formula <- .expand_dot_panel(formula, data,
    exclude = unique(c(individual, time, names(attr(data, "index"))))
  )

  ## Mundlak adjustment terms (L10).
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
  .hr_uses_re_start <- !(model_name %in% c(
    "TFE", "TFE_WMLE", "FD", "SSFE",
    "PL80", "BC92", "K1990", "K1990modified"
  )) &&
    isFALSE(is.numeric(start_val))
  collinear_chk <- NULL
  if (.hr_uses_re_start) {
    .cc <- .psfm_collinearity(formula, data, individual, collinear_action)
    formula <- .cc$formula
    collinear_chk <- .cc$collinear_chk
  }

  ## The cross-section model a TRE-family fit nests, as a second start (#284).
  .cs_coef <- if (model_name %in% c("TRE", "GTRE", "TRE_Z", "GTRE_Z") &&
    is.null(vhet) &&
    !is.numeric(start_val) && identical(optimizer, "pipeline")) {
    .cs_nested_coef(formula, data, model_name, inefdec)
  }
  DR1 <- data_proc(formula, data, model_name, individual, inefdec)

  formula <- DR1$formula
  data_orig <- DR1$data_orig
  data <- data_orig ## carries a transformed response as its own column
  form_parts <- DR1$form_parts
  formula_x <- DR1$formula_x
  y_var <- DR1$y_var
  model_name <- DR1$model_name
  ## These build their own estimates or starts and never read `start_val`:
  ## it was ignored without a word, and "GTRE_SEQ1"/"GTRE_SEQ2" stopped with
  ## an unrelated error because it also skipped their first-stage regression.
  if (isTRUE(is.numeric(start_val)) && model_name %in% c(
    "GTRE_SEQ1", "GTRE_SEQ2", "SSFE", "SSRE", "SSCRE", "CSS", "LS", "KSS"
  )) {
    warning("`start_val` is ignored for model_name \"", model_name, "\", ",
      "which is not estimated iteratively from a starting point.",
      call. = FALSE
    )
    start_val <- FALSE
  }
  data_x <- DR1$data_x
  intercept <- DR1$intercept
  inefdec_n <- DR1$inefdec_n
  x_vars_vec <- DR1$x_vars_vec
  n_x_vars <- DR1$n_x_vars
  # The likelihood closures update copies of these by element.
  x_x_vec <- DR1$x_x_vec
  fancy_vars <- DR1$fancy_vars
  fancy_vars_z <- DR1$fancy_vars_z
  n_z_vars <- DR1$n_z_vars
  N <- DR1$N
  data_z <- DR1$data_z
  ## Set only when the formula has the pipe segment.
  n_z_vars <- z_vars <- z_z_vec <- zp_vars <- NULL
  if (length(unlist(form_parts)) > 3) {
    n_z_vars <- DR1$n_z_vars
    z_vars <- DR1$z_vars
    z_z_vec <- DR1$z_z_vec
  }
  ## might need to incorporate this above
  if (length(unlist(form_parts)) > 4) {
    zp_vars <- DR1$zp_vars
  }

  ## A transformed response (I(y/100), or I(-y) for a cost frontier) is
  ## carried as a syntactic column for the internal fits: plm() and the
  ## per-firm code cannot take a call on the left. `formula` keeps the
  ## user's label for display and for fitted()/residuals().
  if (!is.name(formula_x[[2L]])) {
    data[[".sfa_y"]] <- as.numeric(data[[y_var]])
    formula_x[[2L]] <- as.name(".sfa_y")
    y_var <- ".sfa_y"
  }

  ## The fixed-effects estimators remove everything constant within a unit,
  ## so a regressor that never varies within one has no coefficient. It
  ## used to surface as "subscript out of bounds" ("SSFE"), a dimnames error
  ## ("TFE", "TFE_WMLE"), or a number with every standard error lost ("FD").
  if (model_name %in% c("SSFE", "TFE", "TFE_WMLE", "FD")) {
    .xv <- setdiff(x_vars_vec, "(Intercept)")
    .idv <- as.character(data[rownames(data_x), individual])
    .multi <- .idv %in% names(which(table(.idv) > 1L))
    if (length(.xv) && any(.multi)) {
      .inv <- .xv[vapply(.xv, function(v) {
        xv <- as.numeric(data_x[.multi, v])
        all(tapply(xv, .idv[.multi], function(z) {
          diff(range(z)) <= 1e-12 * max(1, abs(z))
        }))
      }, logical(1))]
      if (length(.inv)) {
        stop("psfm(model_name = \"", model_name, "\"): regressor(s) ",
          paste(sQuote(.inv, FALSE), collapse = ", "), " do not vary within ",
          paste0(
            "any unit, so the fixed effects absorb them and their ",
            "coefficients "
          ),
          "are not identified. Drop them, or use a model that treats the ",
          "firm effect as random (\"TRE\", \"SSRE\").",
          call. = FALSE
        )
      }
    }
  }

  ## Pitt and Lee (1981) Model III -- the multivariate truncated normal
  ## likelihood from their Appendix 2.
  if (identical(model_name, "PL80_MVTN")) {
    if (isTRUE(is.numeric(start_val)) && length(start_val) !=
      length(x_vars_vec) + 3L) {
      warning("`start_val` has length ", length(start_val),
        " but \"PL80_MVTN\" ",
        "has ", length(x_vars_vec) + 3L, " parameters (sigma_v, sigma_u, ",
        "rho, ",
        "then the frontier); it is ignored and the default start is used.",
        call. = FALSE
      )
    }
    return(.psfm_pl_mvtn(
      data = data, y_var = y_var, x_vars_vec = x_vars_vec,
      individual = individual, inefdec_n = inefdec_n,
      maxit.optim = maxit.optim, Method = Method, optHessian = optHessian,
      start_val = start_val, verbose = verbose, call = call,
      formula = formula, keep_objective = keep_objective, data_x = data_x
    ))
  }

  ## Kneip, Sickles and Song (2012). The temporal basis and its dimension are
  ## both estimated, where CSS assumes {1, t, t^2} and LS assumes L = 1.
  if (model_name == "KSS") {
    return(.psfm_kss(
      formula = formula,
      model_name = model_name,
      data = data,
      individual = individual,
      inefdec = inefdec,
      time = time,
      kss_L = kss_L,
      kss_smooth = kss_smooth,
      kss_L_max = kss_L_max,
      call = call,
      formula_x = formula_x,
      y_var = y_var,
      data_x = data_x
    ))
  }

  ## Schmidt and Sickles (1984) random effects and correlated random effects.
  ## Like SSFE and CSS/LS these are not maximum likelihood and carry no $opt.
  if (model_name %in% c("SSRE", "SSCRE")) {
    return(.psfm_ss_re(
      formula = formula,
      model_name = model_name,
      data = data,
      individual = individual,
      inefdec = inefdec,
      mundlak = mundlak,
      call = call,
      .mund = .mund,
      formula_x = formula_x,
      data_x = data_x
    ))
  }

  ## Cornwell, Schmidt and Sickles (1990) and Lee and Schmidt (1993):
  ## classical time-varying fixed-effects frontiers. Neither is maximum
  ## likelihood, so neither carries an $opt component and logLik()/AIC()/BIC()
  ## return NA.
  if (model_name %in% c("CSS", "LS")) {
    return(.psfm_css_ls(
      formula = formula,
      model_name = model_name,
      data = data,
      individual = individual,
      inefdec = inefdec,
      time = time,
      call = call,
      formula_x = formula_x,
      y_var = y_var,
      data_x = data_x
    ))
  }

  starts_panel <- start_panel(formula_x, data, model_name, start_val,
    intercept, x_vars_vec,
    individual = individual, collinear_chk = collinear_chk,
    inefdec_n = inefdec_n
  )

  ## Units of the response and of each frontier coefficient; see
  ## .with_units().
  .Xu <- stats::model.matrix(formula_x, as.data.frame(data))
  .Xu <- .Xu[, intersect(x_vars_vec, colnames(.Xu)), drop = FALSE]
  .uy <- .unit_of(stats::sd(
    stats::lm.fit(cbind(1, .Xu), as.numeric(data[, y_var]))$residuals
  ))
  .ub <- .unit_beta(.Xu, .uy)
  ## A variance block's flat start: 0.1 per unit of z, plus the response's
  ## unit on the intercept. The "_Z" models put log(sigma^2) there.
  .delta0 <- function(Z, lu = 0) {
    const <- apply(Z, 2L, function(z) all(z == z[1L]))
    unname(0.1 * .unit_z(Z) + ifelse(const, lu, 0))
  }

  alpha_hat <- starts_panel$alpha_hat
  beta_0 <- starts_panel$beta_0
  beta_0_st <- starts_panel$beta_0_st
  beta_hat <- starts_panel$beta_hat
  beta_se <- starts_panel$beta_se
  beta_se_named <- starts_panel$beta_se_named
  epsilon_hat <- starts_panel$epsilon_hat
  exp_eta <- starts_panel$exp_eta
  sigma_h <- starts_panel$sigma_h
  sigma_r <- starts_panel$sigma_r
  sigma_u <- starts_panel$sigma_u
  sigma_v <- starts_panel$sigma_v
  start_v <- starts_panel$start_v
  plm_fd <- starts_panel$plm_fd

  DR2 <- data_proc2(
    data, data_x, fancy_vars, fancy_vars_z, data_z, y_var,
    x_vars_vec, halton_num, individual, N, model_name, rand.gtre,
    sim_ctrl = sim_ctrl, fancy_vars_zp = DR1$fancy_vars_zp,
    data_zp = DR1$data_zp
  )

  data <- DR2$data
  Y <- DR2$Y
  data_i_vars <- DR2$data_i_vars
  .seq_gid <- .seq_resid <- NULL
  if (model_name %in% c("GTRE_SEQ1", "GTRE_SEQ2")) {
    .seq_gid <- match(data[, individual], unique(data[, individual]))
    ## The frontier's own residual, production-oriented.
    .seq_resid <- function(b0) {
      nm <- setdiff(x_vars_vec, "(Intercept)")
      xb <- as.matrix(data[, nm, drop = FALSE]) %*% beta_hat[nm]
      inefdec_n * as.numeric(data[, y_var] - (if (is.na(b0)) 0 else b0) - xb)
    }
  }

  ## Everything the model functions read, each of which names what it uses.
  inputs <- list(
    formula = formula,
    model_name = model_name,
    data = data,
    maxit.bobyqa = maxit.bobyqa,
    maxit.nlminb = maxit.nlminb,
    maxit.psoptim = maxit.psoptim,
    maxit.optim = maxit.optim,
    individual = individual,
    halton_num = halton_num,
    start_val = start_val,
    gamma = gamma,
    PSopt = PSopt,
    optHessian = optHessian,
    inefdec = inefdec,
    Method = Method,
    verbose = verbose,
    rand.gtre = rand.gtre,
    rand.psoptim = rand.psoptim,
    OPG_calc = OPG_calc,
    time = time,
    tfe_lambda_max = tfe_lambda_max,
    keep_objective = keep_objective,
    vhet = vhet,
    integration = integration,
    derivatives = derivatives,
    optimizer = optimizer,
    call = call,
    sim_ctrl = sim_ctrl,
    .gh_quad = .gh_quad,
    .torch_setup = .torch_setup,
    .ms_k = .ms_k,
    .cs_coef = .cs_coef,
    .delta0 = .delta0,
    .ub = .ub,
    .uy = .uy,
    .Xu = .Xu,
    alpha_hat = alpha_hat,
    beta_0 = beta_0,
    beta_0_st = beta_0_st,
    beta_hat = beta_hat,
    beta_se = beta_se,
    beta_se_named = beta_se_named,
    data_i_vars = data_i_vars,
    data_x = data_x,
    DR2 = DR2,
    epsilon_hat = epsilon_hat,
    exp_eta = exp_eta,
    formula_x = formula_x,
    inefdec_n = inefdec_n,
    intercept = intercept,
    N = N,
    n_x_vars = n_x_vars,
    n_z_vars = n_z_vars,
    plm_fd = plm_fd,
    sigma_h = sigma_h,
    sigma_r = sigma_r,
    sigma_u = sigma_u,
    sigma_v = sigma_v,
    start_v = start_v,
    x_vars_vec = x_vars_vec,
    x_x_vec = x_x_vec,
    z_z_vec = z_z_vec,
    Y = Y,
    y_var = y_var,
    z_vars = z_vars,
    zp_vars = zp_vars,
    .seq_gid = .seq_gid,
    .seq_resid = .seq_resid
  )
  fitter <- switch(model_name,
    TRE = if (is.null(vhet)) ".psfm_gtre" else ".psfm_tre_vhet",
    GTRE = ".psfm_gtre",
    GTRE_Z = ".psfm_gtre_z",
    TRE_Z = if (is.null(vhet)) ".psfm_tre_z" else ".psfm_tre_z_vhet",
    GTRE_FML = ".psfm_gtre_fml",
    TFE_WMLE = ".psfm_tfe_wmle",
    TFE = ".psfm_tfe",
    FD = ".psfm_fd",
    GTRE_SEQ1 = ".psfm_gtre_seq1",
    GTRE_SEQ2 = ".psfm_gtre_seq2",
    SSFE = ".psfm_ssfe",
    PL80 = ,
    BC92 = ,
    K1990 = ,
    K1990modified = ".psfm_ecf"
  )
  if (is.null(fitter)) {
    stop(paste0(
      "model_name '", model_name, "' is a recognized choice for psfm() but ",
      "has no implementation branch. ",
      paste0(
        "Valid choices are: \"TRE_Z\", \"GTRE_Z\", \"TRE\", \"GTRE\", ",
        paste0(
          "\"GTRE_FML\", \"TFE\", \"TFE_WMLE\", \"FD\", \"GTRE_SEQ1\", ",
          paste0(
            "\"GTRE_SEQ2\", \"SSFE\", \"PL80\", \"BC92\", \"K1990\", ",
            "\"K1990modified\", \"CSS\", \"LS\", \"SSRE\", \"SSCRE\", \"KSS\"."
          )
        )
      )
    ), call. = FALSE)
  }
  .call_with(fitter, inputs)
}

## Call the function named `fitter`, giving it the elements of `inputs` that
## its arguments name. The call holds names, not values, so a message
## or traceback stays readable.
.call_with <- function(fitter, inputs) {
  nm <- names(formals(fitter))
  eval(
    as.call(c(as.name(fitter), stats::setNames(lapply(nm, as.name), nm))),
    inputs, topenv()
  )
}

## The between-individual collinearity check. Returns `formula`, with terms
## dropped under collinear_action = "warn_drop", and what start_panel() still
## has to handle.
.psfm_collinearity <- function(
  formula, data, individual, collinear_action
) {
  collinear_chk <- NULL

  fx_probe <- tryCatch(
    stats::formula(Formula::Formula(formula),
      lhs = 1,
      rhs = 1
    ),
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
      ## Dropping from the MODEL is only expressible at TERM granularity.
      drop_terms <- .terms_for_columns(
        fx_probe, data,
        collinear_chk$between_drop
      )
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
            paste(
              deparse(stats::formula(.FF, lhs = 0, rhs = k)[[2L]],
                width.cutoff = 500L
              ),
              collapse = " "
            )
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
        collinear_chk <- tryCatch(
          .check_collinearity(
            fx_probe, data,
            individual
          ),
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
        warning(.collinearity_message(collinear_chk, "warn_drop_partial"),
          call. = FALSE
        )
        ## start_panel() would otherwise repeat essentially this warning.
        collinear_chk$already_warned <- TRUE
      }
    }
  }
  list(formula = formula, collinear_chk = collinear_chk)
}

## psfm(model_name = "KSS")'s `kss_L` and `kss_L_max`, checked before the fit.
## A value that is not a whole number, or 0, was coerced or clamped without a
## word (kss_L = 2.5 fitted L = 2, kss_L = 0 fitted L = 1, a kss_L above the
## cap fitted the cap), and kss_L = "x" stopped with a subscript error.
.kss_check_l <- function(kss_L, kss_L_max, n, Tn) {
  whole <- function(v) {
    is.numeric(v) && length(v) == 1L && is.finite(v) && v == round(v) && v >= 1
  }
  if (!whole(kss_L_max)) {
    stop("psfm(model_name = \"KSS\"): kss_L_max must be a single whole number ",
      "of at least 1.",
      call. = FALSE
    )
  }
  if (identical(kss_L, "auto")) {
    return(invisible(NULL))
  }
  if (!whole(kss_L)) {
    stop("psfm(model_name = \"KSS\"): kss_L must be \"auto\" or a single ",
      "whole ",
      "number of at least 1.",
      call. = FALSE
    )
  }
  cap <- min(as.integer(kss_L_max), Tn - 1L, n - 1L)
  if (kss_L > cap) {
    stop("psfm(model_name = \"KSS\"): kss_L = ", kss_L, " exceeds the largest ",
      "dimension allowed here, min(kss_L_max, T - 1, n - 1) = min(",
      kss_L_max, ", ", Tn - 1L, ", ", n - 1L, ") = ", cap, ".",
      if (kss_L <= min(Tn - 1L, n - 1L)) " Raise kss_L_max to allow it.",
      call. = FALSE
    )
  }
  invisible(NULL)
}

## Name the columns of a fit's `out` table. A numeric `start_val` of the wrong
## length reaches here with a table as wide as the vector it was given, and
## used to stop with "length of 'dimnames' [2] not equal to array extent".
`.out_cols<-` <- function(x, value) {
  if (ncol(x) != length(value)) {
    pf <- parent.frame()
    sv <- get0("start_val", envir = pf, inherits = FALSE)
    mn <- get0("model_name", envir = pf, inherits = FALSE)
    if (is.numeric(sv) && length(sv) != length(value)) {
      fml <- identical(mn, "GTRE_FML")
      stop("psfm(model_name = \"", if (fml) "GTRE" else mn, "\"",
        if (fml) ", estimator = \"fiml\"", "): `start_val` has length ",
        length(sv), ", but this model has ", length(value), " parameters: ",
        paste(value, collapse = ", "), ". Give one value per parameter, in ",
        "that order.",
        call. = FALSE
      )
    }
    stop("psfm(model_name = \"", mn, "\"): internal error, ", ncol(x),
      " estimates for ", length(value), " parameter names.",
      call. = FALSE
    )
  }
  colnames(x) <- value
  x
}

## psfm(multistart =): 0 for off, else how many grid points to refit from.
.fd_multistart_k <- function(multistart, model_name) {
  if (isFALSE(multistart)) {
    return(0L)
  }
  k <- if (isTRUE(multistart)) 3L else multistart
  if (!is.numeric(k) || length(k) != 1L || !is.finite(k) || k < 1 || k !=
    round(k)) {
    stop("psfm(): multistart must be FALSE, TRUE (3 refits) or a positive ",
      "whole number of refits.",
      call. = FALSE
    )
  }
  if (!identical(model_name, "FD")) {
    stop("psfm(): multistart is available for model_name = \"FD\" only, ",
      "whose likelihood ",
      paste0(
        "has the flat ridge in (sig_u2, mu, delta) it searches. It is ",
        "not available for "
      ),
      "model_name = \"", model_name, "\".",
      call. = FALSE
    )
  }
  as.integer(k)
}

## FD multistart: score a grid in (sig_u2, mu, delta) around the fit, refit from
## the k best points and keep the best of the default fit and the refits.
.fd_multistart <- function(fit0, pipeline, fn, k, start0, Zu, nzv, nx) {
  par <- fit0$opt$par
  i_mu <- 2L + nzv
  i_d <- i_mu + nx + seq_len(ncol(Zu))
  s0 <- max(par[1L], start0[1L])
  sdz <- apply(Zu, 2L, stats::sd)
  sdz[!is.finite(sdz) | sdz <= 0] <- 1
  steps <- c(-1, -0.3, 0.3, 1)
  d_hat <- par[i_d]
  deltas <- unlist(lapply(seq_along(i_d), function(j) {
    lapply(steps, function(c0) {
      d <- d_hat
      d[j] <- c0 / sdz[j]
      d
    })
  }), recursive = FALSE)
  if (length(i_d) > 1L && any(d_hat != 0)) {
    deltas <- c(deltas, lapply(c(-1, 0.5, 2), function(c0) c0 * d_hat))
  }
  pts <- list()
  for (su2 in c(0.3, 1, 3) * s0) {
    for (mu in c(-1, 0, 0.5) * sqrt(s0)) {
      for (d in deltas) {
        p <- par
        p[1L] <- su2
        p[i_mu] <- mu
        p[i_d] <- d
        pts[[length(pts) + 1L]] <- p
      }
    }
  }
  g <- vapply(pts, function(p) {
    v <- tryCatch(fn(p), error = function(e) NA_real_)
    if (is.finite(v)) v else NA_real_
  }, numeric(1))
  sel <- utils::head(order(g, na.last = NA), k)
  refits <- lapply(pts[sel], function(p) {
    tryCatch(suppressWarnings(pipeline(p)), error = function(e) NULL)
  })
  val <- c(fit0$opt$value, vapply(refits, function(r) {
    if (is.null(r) || !is.finite(r$opt$value)) NA_real_ else r$opt$value
  }, numeric(1)))
  conv <- c(fit0$opt$convergence, vapply(refits, function(r) {
    if (is.null(r) ||
      is.null(r$opt$convergence)) {
      NA_integer_
    } else {
      as.integer(r$opt$convergence)
    }
  }, integer(1)))
  b <- 1L
  if (any(!is.na(val[-1L]))) {
    j <- which.min(val[-1L]) + 1L
    if (val[j] < val[1L] - 1e-6) b <- j
  }
  starts <- data.frame(
    start = c("default", if (length(sel)) paste("grid", seq_along(sel))),
    grid_objective = c(NA_real_, g[sel]), objective = val,
    convergence = as.integer(conv), chosen = seq_along(val) == b
  )
  list(
    fit = if (b == 1L) fit0 else refits[[b - 1L]], starts = starts, chosen = b,
    start_points = do.call(rbind, c(list(start0), pts[sel]))
  )
}
