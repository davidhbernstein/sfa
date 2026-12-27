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
                 fd_udist = c("tnormal", "hnormal", "exponential", "gamma"),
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

  ## The distribution of FD's u*_i. Lognormal is refused, not guessed.
  udist_supplied <- !missing(fd_udist)
  if (udist_supplied && is.character(fd_udist) && length(fd_udist) == 1L &&
    identical(fd_udist, "lognormal")) {
    stop("psfm(): fd_udist = \"lognormal\" is not available: its ",
      "identification from within-firm differences has not been measured. ",
      "Use \"tnormal\", \"hnormal\", \"exponential\" or \"gamma\".",
      call. = FALSE
    )
  }
  fd_udist <- match.arg(fd_udist)
  if (udist_supplied && !identical(model_name, "FD")) {
    stop("psfm(): `fd_udist` chooses the distribution of u*_i for ",
      "model_name = \"FD\" only, not ", dQuote(model_name), ".",
      call. = FALSE
    )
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
  }

  ## The cross-section model a TRE-family fit nests, as a second start (#284).
  .cs_coef <- if (model_name %in% c("TRE", "GTRE", "TRE_Z", "GTRE_Z") &&
    is.null(vhet) &&
    !is.numeric(start_val) && identical(optimizer, "pipeline")) {
    .cs_nested_coef(formula, data, model_name, inefdec)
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
    ## might need to incorporate this above
    if (length(unlist(form_parts)) > 4) {
      n_zp_vars <- DR1$n_zp_vars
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
      start_time <- .start_time()
      data <- data[rownames(data_x), , drop = FALSE]
      su <- .classical_panel_setup(
        formula_x, data, individual, time, y_var,
        model_name
      )
      .kss_check_l(
        kss_L, kss_L_max, nlevels(droplevels(as.factor(su$id))),
        length(unique(su$t))
      )
      KS <- .fit_kss(su$y, su$X, su$id, su$t, kss_L, kss_smooth, kss_L_max)
      SC <- .classical_panel_scores(KS$alpha_it, su$t, inefdec)
      end_time <- .end_time(start_time)

      out <- matrix(0, nrow = 3, ncol = length(KS$beta))
      rownames(out) <- c("par", "st_err", "t-val")
      colnames(out) <- names(KS$beta)
      out[1, ] <- KS$beta
      out[2, ] <- KS$se
      out[3, ] <- out[1, ] / out[2, ]

      results <- list(
        t(out), end_time, model_name, formula, data, KS$alpha_it,
        SC$u_hat, SC$exp_u_hat,
        .out_row(out, "par"), .out_row(out, "st_err"), .out_row(out, "t-val"),
        call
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
      results$vcov_coef <- .vcov_named(KS$vc, names(KS$beta))
      results$residuals <- KS$residuals
      results$df.residual <- KS$df
      results$frontier_alpha <- SC$frontier
      results$kss <- list(
        L = KS$L, kappa = KS$kappa, basis = KS$basis, loadings = KS$loadings,
        eigenvalues = KS$eigenvalues, iterations = KS$iterations,
        converged = KS$converged, smooth_auto_off = KS$smooth_auto_off
      )
      return(results)
    }

    ## Schmidt and Sickles (1984) random effects and correlated random effects.
    ## Like SSFE and CSS/LS these are not maximum likelihood and carry no $opt.
    if (model_name %in% c("SSRE", "SSCRE")) {
      start_time <- .start_time()
      data <- data[rownames(data_x), , drop = FALSE]
      RE <- .fit_ss_re(formula_x, data, individual, model_name, inefdec,
        mundlak_added = if (!is.null(mundlak)) .mund$added else character(0)
      )
      end_time <- .end_time(start_time)

      out <- matrix(0, nrow = 3, ncol = length(RE$beta))
      rownames(out) <- c("par", "st_err", "t-val")
      colnames(out) <- names(RE$beta)
      out[1, ] <- RE$beta
      out[2, ] <- RE$se[names(RE$beta)]
      out[3, ] <- out[1, ] / out[2, ]

      results <- list(
        t(out), end_time, model_name, formula, data, RE$alpha_i,
        RE$u_hat, RE$exp_u_hat,
        .out_row(out, "par"), .out_row(out, "st_err"), .out_row(out, "t-val"),
        call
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
      results$vcov_coef <- .vcov_named(
        tryCatch(stats::vcov(RE$plm_fit), error = function(e) NULL),
        names(RE$beta)
      )
      if (length(RE$mundlak)) results$mundlak_terms <- RE$mundlak
      return(results)
    }

    ## Cornwell, Schmidt and Sickles (1990) and Lee and Schmidt (1993):
    ## classical time-varying fixed-effects frontiers. Neither is maximum
    ## likelihood, so neither carries an $opt component and logLik()/AIC()/BIC()
    ## return NA.
    if (model_name %in% c("CSS", "LS")) {
      start_time <- .start_time()
      ## data_proc2() has not run yet.
      data <- data[rownames(data_x), , drop = FALSE]
      setup <- .classical_panel_setup(
        formula_x, data, individual, time, y_var,
        model_name
      )
      FT <- if (identical(model_name, "CSS")) {
        .fit_css90(setup, inefdec)
      } else {
        .fit_ls93(setup, inefdec)
      }
      SC <- .classical_panel_scores(FT$alpha_it, setup$t, inefdec)
      end_time <- .end_time(start_time)

      out <- matrix(0, nrow = 3, ncol = length(FT$beta))
      rownames(out) <- c("par", "st_err", "t-val")
      colnames(out) <- names(FT$beta)
      out[1, ] <- FT$beta
      out[2, ] <- FT$se
      out[3, ] <- out[1, ] / out[2, ]

      results <- list(
        t(out), end_time, model_name, formula, data, FT$alpha_it,
        SC$u_hat, SC$exp_u_hat,
        .out_row(out, "par"), .out_row(out, "st_err"), .out_row(out, "t-val"),
        call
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
      results$vcov_coef <- .vcov_named(FT$vc, names(FT$beta))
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
    exp_u <- starts_panel$exp_u
    out <- starts_panel$out
    sfa_eps <- starts_panel$sfa_eps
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
  }

  ## TRE with `vhet`: the exact likelihood with sigma_v per observation (#184).
  ## Layout (sigu, Zv block, sigr, beta), the Zv block on log(sigma_v^2) as in
  ## "FD".
  if (model_name == "TRE" && !is.null(vhet)) {
    Zv <- .het_design(vhet, data, "vhet", caller = "psfm")
    nzv <- ncol(Zv)
    .yt <- as.numeric(data[, y_var])
    .Xt <- as.matrix(data[, x_vars_vec, drop = FALSE])
    .idt <- data[, individual]
    .gt <- match(.idt, unique(.idt))
    .sv_of <- function(d) {
      sqrt(exp(pmin(
        as.numeric(Zv %*% d),
        .SFA_CONSTANTS$EXP_CLIP_UPPER
      )))
    }
    .bi <- nzv + 2L + seq_len(n_x_vars)
    if (isTRUE(is.numeric(start_val))) {
      start_v <- start_val
    } else {
      .su0 <- start_v[1] * start_v[2] / sqrt(1 + start_v[1]^2)
      start_v <- unname(c(
        .su0, .het_block_start(Zv, .su0 / start_v[1], "var"), start_v[3],
        start_v[-(1:3)]
      ))
    }
    if (length(start_v) != 2L + nzv + n_x_vars) {
      stop("psfm(): `start_val` for \"TRE\" with `vhet` needs ",
        2L + nzv + n_x_vars,
        " values (sigu, the ", nzv, " Zv coefficients, sigr, then the ",
        "frontier), not ",
        length(start_v), ".",
        call. = FALSE
      )
    }
    out <- matrix(0, nrow = 3, ncol = length(start_v))
    rownames(out) <- c("par", "st_err", "t-val")
    .out_cols(out) <- c(
      "sigu", paste0("Zv.", colnames(Zv)), "sigr",
      colnames(data_x)
    )

    fn <- .tre_quad_objective(
      unpack = function(x) {
        sv <- .sv_of(x[1L + seq_len(nzv)])
        list(
          beta = x[.bi], lam = x[1] / sv, sig = sqrt(x[1]^2 + sv^2),
          sig_r = x[nzv + 2L]
        )
      },
      positive = 1L, y = .yt, X = .Xt, gid = .gt, N = N, inefdec_n = inefdec_n,
      gh = .gh_quad,
      bail = sqrt(.SFA_CONSTANTS$MAX_VALUE),
      cap = function(x) sqrt(.SFA_CONSTANTS$MAX_VALUE / length(x))
    )
    fn <- .with_units(fn, c(.uy, .unit_z(Zv), .uy, .ub))
    .lo_fix <- c(
      .SFA_CONSTANTS$MIN_POSITIVE, rep(-Inf, nzv), .SFA_CONSTANTS$MIN_POSITIVE,
      rep(-Inf, n_x_vars)
    )
    .run_tre_v <- function(sv) {
      .sfa_staged_optimize(fn, sv,
        lower = function(s, differ) {
          if (is.null(differ)) {
            return(.lo_fix)
          }
          pmax(.lo_fix, c(
            -Inf, s[1L + seq_len(nzv)] - differ, -Inf,
            s[.bi] - differ
          ))
        },
        maxit.bobyqa = maxit.bobyqa, rand.psoptim = rand.psoptim,
        maxit.psoptim = maxit.psoptim, PSopt = PSopt, maxit.optim = maxit.optim,
        optHessian = optHessian, Method = Method, verbose = verbose
      )
    }
    start_time <- .start_time()
    start0 <- start_v
    stages <- .run_tre_v(start_v)
    ## sigma_r collapsed to 0: restart off the boundary (A113).
    if (isFALSE(is.numeric(start_val))) {
      .rs <- .tre_sigr_restart(stages$opt, fn, .run_tre_v,
        idx = nzv + 2L, ref = abs(stages$opt$par[1]),
        cands = c(
          abs(start0[nzv + 2L]), 0.5 * abs(stages$opt$par[1]),
          abs(stages$opt$par[1])
        )
      )
      if (!is.null(.rs)) stages <- .rs
    }
    opt <- stages$opt
    start_v <- stages$start_v
    end_time <- .end_time(start_time)

    .ft <- .psfm_fill_out(out, opt, optHessian, model_name,
      unusable = .hessian_unusable(opt$hessian),
      lower = .lo_fix, units = .units(fn, length(opt$par))
    )
    out <- .ft$out
    .sm <- .ft$sm

    ## The TRE posterior with each observation's own sigma_v.
    .sv_hat <- .sv_of(opt$par[1L + seq_len(nzv)])
    eps_hat <- inefdec_n * (.yt - as.vector(.Xt %*% opt$par[.bi]))
    .te <- .tre_posterior_te(
      eps_hat, .idt, opt$par[1], .sv_hat,
      opt$par[nzv + 2L]
    )

    results <- .psfm_re_results(out, opt, data, end_time, start_v, model_name,
      formula,
      U = .te$U, call = call
    )
    results$inefdec <- isTRUE(inefdec)
    results$u_hat <- .te$u
    results$vhet <- vhet
    results$sigma_v <- .sv_hat
    if (!is.null(.sm)) results$se_unresolved <- .sm
    if (!is.null(.ft$se_at_bound)) results$se_at_bound <- .ft$se_at_bound
    results$integration <- integration
    if (isTRUE(keep_objective)) {
      results$objective <- fn
      results$n_units <- N
    }
    return(results)
  }
  if (model_name %in% c("GTRE", "TRE")) {
    indiv <- DR2$indiv
    t <- DR2$t
    data_i <- DR2$data_i
    eps <- DR2$eps
    D1 <- DR2$d1
    D2 <- DR2$d2
    data_x <- DR2$data_x

    ## ---- stacked copies for the vectorized likelihood ---------------------
    ## Built once per fit from the same per-firm lists.
    .yv <- unlist(Y, use.names = FALSE)
    .Xall <- do.call(rbind, data_i_vars)
    .gid <- rep(seq_len(N), times = lengths(Y))
    ## Per-firm draws (row ii of D1/D2 is firm ii's block, gap J1), stacked to
    ## one row per OBSERVATION: a firm reuses its draws across its own periods.
    .H1 <- D1[.gid, , drop = FALSE]
    .H2 <- D2[.gid, , drop = FALSE]

    ## The per-firm simulated likelihood, evaluated for all firms at once with
    ## the per-firm arithmetic (.re_sim_logmean_stacked): the same numbers as
    ## one call per firm, without N trips through the interpreter.
    .first1 <- cumsum(c(1L, as.integer(t[-N])))
    .Ymat1 <- matrix(.yv, length(.yv), ncol(D1))
    fn_1_loop <- function(x, per_obs = FALSE) {
      GTRE <- model_name == "GTRE"
      x_x_vec <- if (GTRE) {
        x[5:as.numeric(n_x_vars +
          4)]
      } else {
        x[4:as.numeric(n_x_vars + 3)]
      }
      xb <- .per_firm_matvec(data_i_vars, x_x_vec)
      half <- function(e, clip) {
        e <- inefdec_n * (e - xb)
        .re_sim_logmean_stacked(e, x[1], x[2], .first1, t,
          floor = e * 0 + .Machine$double.xmin, clip = clip
        )
      }
      if (GTRE) {
        ## The draw and its reflection, averaged on the DENSITY scale: the
        ## mean of the logs is the geometric mean, a finite-R downward bias.
        hterm <- (x[4] * D2 * inefdec_n)[.gid, , drop = FALSE]
        a1 <- (x[3] * D1)[.gid, , drop = FALSE]
        prod_vec_n <- .log_mean_exp2(
          half(.Ymat1 - a1 + hterm, clip = TRUE),
          half(.Ymat1 - (-a1) + hterm, clip = FALSE)
        )
      } else {
        ## The draw term follows the orientation, so that a cost fit of -y is
        ## exactly the mirror of the production fit of y (A108): alpha is
        ## symmetric, but a finite set of draws is not.
        prod_vec_n <- half(.Ymat1 - (inefdec_n * x[3] * D1)[.gid, ,
          drop = FALSE
        ], clip = TRUE)
      }

      fn1_apply <- -prod_vec_n
      if (isTRUE(per_obs)) {
        return(-fn1_apply)
      }
      fn1_apply[is.nan(fn1_apply)] <- sqrt(.SFA_CONSTANTS$MAX_VALUE / length(x))
      fn1_apply[is.infinite(fn1_apply)] <- sqrt(.SFA_CONSTANTS$MAX_VALUE /
        length(x))

      sum(fn1_apply[is.finite(fn1_apply)])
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
        return(if (isTRUE(per_obs)) {
          rep(
            -sqrt(.SFA_CONSTANTS$MAX_VALUE),
            N
          )
        } else {
          sqrt(.SFA_CONSTANTS$MAX_VALUE)
        })
      }

      base <- .yv - as.vector(.Xall %*% x_x_vec)
      ## `base` is length n and the draw matrices are n x R, so adding them
      ## recycles down each column.
      c_pos <- if (model_name == "GTRE") {
        -x[3] * .H1 + x[4] * .H2 *
          inefdec_n
      } else {
        -inefdec_n * x[3] * .H1
      }
      ll <- .gtre_sim_logdens((base + c_pos) * inefdec_n, lam, sig, .gid, N)

      if (model_name == "GTRE") {
        ## Second half of the +/- r mixture.
        c_neg <- x[3] * .H1 + x[4] * .H2 * inefdec_n
        ll <- .log_mean_exp2(ll, .gtre_sim_logdens(
          (base + c_neg) * inefdec_n,
          lam, sig, .gid, N
        ))
      }
      if (isTRUE(per_obs)) {
        return(unname(ll))
      }
      ll[!is.finite(ll)] <- -sqrt(.SFA_CONSTANTS$MAX_VALUE / length(x))
      -sum(ll[is.finite(ll)])
    }

    ## torch: the same stacked likelihood as fn_1_vec, evaluated on the device
    ## chosen by .sim_torch_setup(). The draws are moved there once, here.
    if (!is.null(.torch_setup)) {
      .tprep <- .sim_torch_prep(
        .torch_setup, .yv, .Xall, .H1,
        if (model_name == "GTRE") .H2 else NULL, .gid, N
      )
      fn_1_torch <- function(x, per_obs = FALSE) {
        if (!all(is.finite(x)) || x[2] <= 0) {
          return(if (isTRUE(per_obs)) {
            rep(
              -sqrt(.SFA_CONSTANTS$MAX_VALUE),
              N
            )
          } else {
            sqrt(.SFA_CONSTANTS$MAX_VALUE)
          })
        }
        ll <- .gtre_sim_ll_torch(x, .tprep, model_name, inefdec_n, n_x_vars)
        if (isTRUE(per_obs)) {
          return(ll)
        }
        ll[!is.finite(ll)] <- -sqrt(.SFA_CONSTANTS$MAX_VALUE / length(x))
        -sum(ll)
      }
    }

    ## integration = "quadrature" (TRE only): the exact likelihood, the same
    ## integral as fn_1_vec without the draws.
    fn_1_quad <- if (is.null(.gh_quad)) {
      NULL
    } else {
      .tre_quad_objective(
        unpack = function(x) {
          list(
            beta = x[4:as.numeric(n_x_vars + 3)],
            lam = x[1], sig = x[2], sig_r = x[3]
          )
        },
        positive = 2L, y = .yv, X = .Xall, gid = .gid, N = N,
        inefdec_n = inefdec_n, gh = .gh_quad,
        bail = sqrt(.SFA_CONSTANTS$MAX_VALUE),
        cap = function(x) sqrt(.SFA_CONSTANTS$MAX_VALUE / length(x))
      )
    }

    fn_1 <- function(x, per_obs = FALSE) {
      if (!is.null(.gh_quad)) {
        return(fn_1_quad(x, per_obs))
      }
      if (!is.null(.torch_setup)) {
        return(fn_1_torch(x, per_obs))
      }
      if (isTRUE(getOption("sfa.gtre_vectorized", FALSE))) {
        fn_1_vec(
          x,
          per_obs
        )
      } else {
        fn_1_loop(x, per_obs)
      }
    }

    fn_1 <- .with_units(fn_1, c(
      1, rep(.uy, if (model_name == "GTRE") 3 else 2),
      .ub
    ))
    start_time <- .start_time()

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

    ## Exact gradient and Hessian of fn_1 by autograd (derivatives =
    ## "autograd").
    .ad <- if (identical(derivatives, "autograd")) {
      .sim_torch_autograd(.tprep, model_name, inefdec_n, n_x_vars)
    } else {
      NULL
    }
    .newton <- NULL

    if (identical(optimizer, "newton")) {
      ## Multistart Newton in place of the three-stage pipeline. Only the
      ## scales are bounded (at the same floor as .lower_start()).
      .k0 <- if (model_name == "GTRE") 4L else 3L
      .lo <- c(rep(.0000001, .k0), rep(-Inf, length(start_v) - .k0))
      .newton <- .sfa_newton_multistart(fn_1, .ad$gr, .ad$he,
        starts = .sfa_newton_starts_panel(start_v, model_name),
        lower = .lo, maxit = maxit.nlminb, optHessian = optHessian
      )
      if (is.null(.newton)) {
        stop("optimizer = \"newton\": no starting point gave a finite ",
          "objective. ",
          "Try optimizer = \"pipeline\" (the default).",
          call. = FALSE
        )
      }
      opt <- .newton$opt
      end_time <- .end_time(start_time)
    } else {
      .run_pipe <- function(sv) {
        lower_start <- .lower_start(sv, model_name, differ = 3)
        opt_bobyqa <- .opt_bobyqa(
          fn = fn_1, start_v = sv,
          lower_bobyqa = lower_start$lower1, maxit.bobyqa = maxit.bobyqa,
          bob_tf = TRUE, verbose = verbose
        )
        sv <- opt_bobyqa$start_v

        lower_start <- .lower_start(sv, model_name, differ = 2)
        opt_psoptim <- .opt_psoptim(
          fn = fn_1, start_v = sv, lower_psoptim = lower_start$lower1,
          rand.psoptim = rand.psoptim, upper_psoptim = lower_start$upper1,
          maxit.psoptim, psopt_tf = PSopt,
          verbose = verbose
        )
        sv <- opt_psoptim$start_v

        lower_start <- .lower_start(sv, model_name, differ = 0.5)
        opt_optim <- .opt_optim(
          fn = fn_1, start_v = sv, lower_optim = lower_start$lower1,
          upper_optim = lower_start$upper1_open,
          maxit.optim = maxit.optim, opt.TF = optHessian, method = Method,
          optHessian = optHessian, verbose = verbose,
          gr = .ad$gr, hess_fn = .ad$he
        )
        opt <- opt_optim$opt
        if (optHessian == FALSE && PSopt == FALSE) {
          opt <-
            .as_optim(opt_bobyqa$bob1)
        }
        if (optHessian == FALSE && PSopt == TRUE) opt <- opt_psoptim$opt00
        list(
          opt = opt, start_v = opt_optim$start_v,
          start_feval = opt_optim$start_feval
        )
      }
      start0 <- start_v
      .fit <- .run_pipe(start_v)
      ## Below the nested NHN fit: rerun from it (#284).
      if (!is.null(.cs_coef) && model_name %in% c("TRE", "GTRE")) {
        .k <- if (model_name == "GTRE") 2L else 1L
        .mk <- function(s) c(.cs_coef[1:2], s, .cs_coef[-(1:2)])
        .rn <- .cs_nested_restart(.fit$opt, fn_1, .run_pipe,
          probe = .mk(rep(.SFA_CONSTANTS$MIN_POSITIVE, .k)),
          starts = list(
            .mk(abs(start0[2L + seq_len(.k)])),
            .mk(rep(0.1 * .cs_coef[2] / sqrt(1 + .cs_coef[1]^2), .k))
          )
        )
        if (!is.null(.rn)) .fit <- .rn
      }
      ## TRE's sigma_r (layout lambda, sigma, sigr, ...) collapsed to 0: restart
      ## off the boundary (A113). GTRE's two persistent scales are left alone.
      if (model_name == "TRE" && isFALSE(is.numeric(start_val))) {
        .rs <- .tre_sigr_restart(.fit$opt, fn_1, .run_pipe,
          idx = 3L, ref = abs(.fit$opt$par[2]),
          cands = c(
            abs(start0[3]), 0.5 * abs(.fit$opt$par[2]),
            abs(.fit$opt$par[2])
          )
        )
        if (!is.null(.rs)) .fit <- .rs
      }
      opt <- .fit$opt
      start_v <- .fit$start_v

      end_time <- .end_time(start_time)
    }
    ## A single-precision evaluator finds the optimum, but its rounding error.
    if (!is.null(.torch_setup) && identical(
      .torch_setup$dtype_name,
      "float32"
    )) {
      opt$value <- fn_1_vec(opt$par)
      if (isTRUE(optHessian)) {
        .h64 <- tryCatch(stats::optimHess(opt$par, fn_1_vec),
          error = function(e) NULL
        )
        opt$hessian <- if (is.null(.h64) || !all(is.finite(.h64))) {
          matrix(NA_real_, length(opt$par), length(opt$par))
        } else {
          .h64
        }
      }
    }

    out <- matrix(0, nrow = 3, ncol = length(start_v))
    rownames(out) <- c("par", "st_err", "t-val")
    .out_cols(out) <- if (model_name == "GTRE") {
      c("lambda", "sigma", "sigr", "sigh", colnames(data_x))
    } else {
      c("lambda", "sigma", "sigr", colnames(data_x))
    }

    .ft <- .psfm_fill_out(out, opt, optHessian, model_name,
      unusable = .hessian_unusable(opt$hessian),
      ## layout (lambda, sigma, sigr, sigh, ...)
      ## TRE's sigr too: it got a standard error on its bound (#272).
      collapsed = 2L + which(vapply(
        opt$par[if (model_name == "GTRE") 3:4 else 3L],
        function(s) isTRUE(.panel_scale_at_bound(s, opt$par[2])), logical(1)
      ))
    )
    out <- .ft$out
    .sm <- .ft$sm
    .se_at_bound <- .ft$se_at_bound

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
        e_i[[i]] <- inefdec_n * (Y[[i]] - rowSums(t(t(data_i_vars[[i]]) *
          beta)))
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
      eps_hat <- inefdec_n * (
        data[, y_var] - rowSums(t(t(data[, c(x_vars_vec)]) * beta))
      )
      .te <- .tre_posterior_te(eps_hat, data[, individual], sig_u, sig_v, sig_r)
      U <- .te$U
      u_hat <- .te$u
    }

    results <- .psfm_re_results(out, opt, data, end_time, start_v, model_name,
      formula,
      U = U, H = if (model_name == "GTRE") H else NULL, call = call
    )
    results$inefdec <- isTRUE(inefdec)
    # E[u_it | e_i], same posterior as U
    if (model_name == "TRE") results$u_hat <- u_hat
    if (!is.null(.sm)) results$se_unresolved <- .sm
    if (!is.null(.se_at_bound)) results$se_at_bound <- .se_at_bound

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
      list(
        backend = "torch", device = .torch_setup$device,
        dtype = .torch_setup$dtype_name
      )
    }
    if (model_name == "TRE") results$integration <- integration
    results$derivatives <- derivatives
    results$optimizer <- optimizer
    if (!is.null(.newton)) {
      results$newton <- list(
        starts = .newton$starts, chosen = .newton$chosen,
        start_points = .newton$start_points
      )
    }

    return(results)
  }
  if (model_name == "GTRE_Z") {
    ## Default starting values for variance equations
    .Zu <- .make_var_design(data, z_vars)
    .Zp <- .make_var_design(data, zp_vars)
    delta <- .delta0(.Zu, 2 * log(.uy))
    delta_p <- .delta0(.Zp, 2 * log(.uy))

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
    ## A second start from the decomposition's own sigma_u and sigma_h, and
    ## the persistent term's mean in the intercept: the flat start above puts
    ## both scales near 1 whatever the data (#282).
    .lv <- function(s) {
      if (!isTRUE(is.finite(s) && s > 0)) s <- .uy
      2 * log(max(s, 0.05 * .uy))
    }
    start_d <- if (isTRUE(is.numeric(start_val))) {
      NULL
    } else if (is.na(beta_0_st)) {
      unname(c(
        sigma_v, sigma_r, beta_hat, .delta0(.Zu, .lv(sigma_u)),
        .delta0(.Zp, .lv(sigma_h))
      ))
    } else {
      unname(c(
        sigma_v, sigma_r, beta_0 + exp_eta, beta_hat,
        .delta0(.Zu, .lv(sigma_u)), .delta0(.Zp, .lv(sigma_h))
      ))
    }

    ## Output label matrix
    out <- matrix(0, nrow = 3, ncol = length(start_v))
    rownames(out) <- c("par", "st_err", "t-val")
    .out_cols(out) <- c("sigv", "sigr", colnames(data[, x_vars_vec,
      drop = FALSE
    ]), z_vars, zp_vars)

    ## Draws and firm-level lists
    FD <- .re_firm_data(data, individual, N, y_var, halton_num, rand.gtre,
      sim_ctrl,
      blocks = list(x = x_vars_vec, z = z_vars, zp = zp_vars)
    )
    t <- FD$t
    Y <- FD$y
    D1 <- FD$d1
    D2 <- FD$d2
    data_i_vars <- FD$blocks$x
    data_z_vars <- FD$blocks$z
    data_zp_vars <- FD$blocks$zp

    n_z_vars <- length(z_vars)
    n_zp_vars <- length(zp_vars)
    prep <- list(
      n_x_vars = n_x_vars, n_z_vars = n_z_vars,
      n_zp_vars = n_zp_vars
    )
    ## A block that is only an intercept is a constant log variance. Anything
    ## else, a lone covariate written with -1 included, goes through its design
    ## column; testing n_z_vars > 1 alone treated that covariate as a constant.
    .z_const <- identical(as.character(z_vars), "(Intercept)")
    .zp_const <- identical(as.character(zp_vars), "(Intercept)")

    ## Stacked copies, one row per observation, built once per fit.
    .gz <- rep(seq_len(N), times = t)
    .yz <- unlist(Y, use.names = FALSE)
    .first <- cumsum(c(1L, as.integer(t[-N])))
    .rows_of <- lapply(
      seq_len(N),
      function(ii) .first[ii] + seq_len(t[ii]) - 1L
    )
    .Ymat <- matrix(.yz, length(.yz), ncol(D1))
    ## A firm with any non-finite variance predictor gets this contribution.
    .bail <- (.SFA_CONSTANTS$MAX_VALUE)^0.1
    .firm_any <- function(v) {
      rowsum(as.numeric(v), .gz, reorder = FALSE)[, 1] > 0
    }

    ## GTRE simulated negative log-likelihood, all firms at once. Same
    ## arithmetic, element for element, as the per-firm loop it replaced
    ## (.re_sim_logmean_stacked), so the same numbers.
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

      ## Enforce positivity on sigma_v and sigma_r
      sig_v <- max(x[1], .SFA_CONSTANTS$MIN_POSITIVE)
      sig_r <- max(x[2], .SFA_CONSTANTS$MIN_POSITIVE)

      ## Bound the variance linear predictors before exponentiating.
      eta_bound <- 40
      bad <- logical(N)

      ## Persistent inefficiency scale: one per firm, the mean over its rows.
      if (!.zp_const) {
        eta_h <- .per_firm_matvec(data_zp_vars, delta_p)
        bad <- bad | .firm_any(!is.finite(eta_h))
        eta_h <- pmin(pmax(eta_h, -eta_bound), eta_bound)
        sh_row <- sqrt(exp(eta_h))
        sigma_h <- vapply(.rows_of, function(r) mean(sh_row[r]), numeric(1))
      } else {
        eta_h <- x[deltap_end]
        if (!is.finite(eta_h)) bad[] <- TRUE
        sigma_h <- sqrt(exp(pmin(pmax(eta_h, -eta_bound), eta_bound)))
      }

      ## Transient inefficiency scale: one per row.
      if (!.z_const) {
        eta_u <- .per_firm_matvec(data_z_vars, delta)
        bad <- bad | .firm_any(!is.finite(eta_u))
      } else {
        eta_u <- rep(x[delta_end], length(.gz))
        if (!is.finite(x[delta_end])) bad[] <- TRUE
      }
      sigma_u <- sqrt(exp(pmin(pmax(eta_u, -eta_bound), eta_bound)))

      ## epsilon_it draw by draw; the alpha draw term follows the orientation,
      ## as h's does, so a cost fit of -y mirrors the production fit (A108).
      E <- .Ymat - (inefdec_n * sig_r * D1)[.gz, , drop = FALSE] +
        (sigma_h * D2 * inefdec_n)[.gz, , drop = FALSE]
      E <- inefdec_n * (E - .per_firm_matvec(data_i_vars, beta))

      ll_vec <- -.re_sim_logmean_stacked(E, sigma_u / sig_v,
        sqrt(sig_v^2 + sigma_u^2),
        .first, t,
        floor = .Machine$double.xmin
      )
      ll_vec[bad] <- .bail
      if (isTRUE(per_obs)) {
        return(-ll_vec)
      }

      ll_vec[which(ll_vec == Inf)] <- .bail
      ll_vec[which(ll_vec == -Inf)] <- -.bail

      ll_vec[!is.finite(ll_vec)] <- .SFA_CONSTANTS$NONFINITE_PENALTY /
        length(ll_vec)
      sum(ll_vec)
    }

    ## Staged optimization for GTRE
    start_time <- .start_time()

    fn <- .with_units(fn, c(.uy, .uy, .ub, .unit_z(.Zu), .unit_z(.Zp)))
    .run_gtre_z <- function(sv) {
      .sfa_staged_optimize(fn, sv,
        lower = function(s, differ) {
          .generate_sfa_bounds(formula, prep,
            inf_sub = if (is.null(differ)) -Inf else min(s[-c(1:2)]) - differ
          )
        },
        maxit.bobyqa = maxit.bobyqa, rand.psoptim = rand.psoptim,
        maxit.psoptim = maxit.psoptim, PSopt = PSopt,
        maxit.optim = maxit.optim, optHessian = optHessian, Method = Method,
        verbose = verbose
      )
    }
    start0 <- start_v
    stages <- .run_gtre_z(start_v)
    ## The second start, kept only if clearly better, so a fit the flat start
    ## already gets right is unchanged. Then restarts for sigr on 0, or
    ## sigma_v far below its start (#280, #282), each kept only if better.
    if (isFALSE(is.numeric(start_val))) {
      .alt <- tryCatch(.run_gtre_z(start_d), error = function(e) NULL)
      if (!is.null(.alt) && isTRUE(fn(.alt$opt$par) < fn(stages$opt$par) -
        1e-6)) {
        stages <- .alt
      }
      ## With sigr on 0 the persistent term has absorbed the firm effect, so
      ## raising sigr alone can slide back. Halve sigma_h^2 with it, and keep
      ## the persistent term's mean in the frontier intercept.
      .run_split <- function(z) {
        ih <- length(z) - ncol(as.matrix(.Zp)) + 1L
        sh <- sqrt(mean(exp(as.vector(as.matrix(.Zp) %*% z[ih:length(z)]))))
        z[ih] <- z[ih] - log(2)
        if (!is.na(beta_0_st)) {
          z[3] <- z[3] - inefdec_n * sqrt(2 / pi) * sh * (1 - sqrt(0.5))
        }
        .run_gtre_z(z)
      }
      .rs <- .tre_sigr_restart(stages$opt, fn, .run_split,
        idx = 2L, ref = abs(stages$opt$par[1]),
        cands = c(
          abs(start0[2]), 0.5 * abs(stages$opt$par[1]),
          abs(stages$opt$par[1])
        )
      )
      if (!is.null(.rs)) stages <- .rs
      .rv <- .tre_sigr_restart(stages$opt, fn, .run_gtre_z,
        idx = 1L, ref = abs(start0[1]), cands = abs(start0[1]) * c(1, 0.5),
        rel_tol = 0.25
      )
      if (!is.null(.rv)) stages <- .rv
      ## Below the nested NHN_Z fit (sigr = sigma_h = 0): rerun from it (#284).
      .ip <- match("(Intercept)", zp_vars)
      if (!is.null(.cs_coef) && !is.na(.ip) &&
        length(.cs_coef) + 1L + n_zp_vars == length(start0)) {
        .mkz <- function(sr, zp) c(.cs_coef[1], sr, .cs_coef[-1], zp)
        .zp0 <- replace(numeric(n_zp_vars), .ip, 2 * log(1e-3 * .uy))
        .rn <- .cs_nested_restart(stages$opt, fn, .run_gtre_z,
          probe = .mkz(.SFA_CONSTANTS$MIN_POSITIVE, .zp0),
          starts = list(
            .mkz(0.1 * abs(.cs_coef[1]), .zp0),
            .mkz(0.1 * abs(.cs_coef[1]), .zp0 / 2)
          )
        )
        if (!is.null(.rn)) stages <- .rn
      }
    }
    opt <- stages$opt
    start_v <- stages$start_v
    end_time <- .end_time(start_time)

    ## Post-estimation technical efficiency: the closed-skew-normal posterior
    ## of the GTRE, with sigma_u per row and sigma_h per firm.
    beta <- opt$par[3:(n_x_vars + 2)]
    delta <- opt$par[(n_x_vars + 3):(n_x_vars + 2 + n_z_vars)]
    delta_p <- opt$par[(n_x_vars + n_z_vars + 3):(n_x_vars + n_z_vars + 2 +
      n_zp_vars)]
    id_obs <- rep(seq_len(N), t)

    eta_u <- as.numeric(.make_var_design(data, z_vars,
      rows = NULL,
      int_name = "int_u"
    ) %*% delta)
    ## Every row, not the firm's first: the likelihood sets sigma_h,i to the
    ## firm MEAN of sqrt(exp(zp_it'delta_h)), so the predictor must too (A101).
    eta_h <- as.numeric(.make_var_design(data, zp_vars,
      rows = NULL,
      int_name = "int_h"
    ) %*% delta_p)
    if (any(!is.finite(eta_u)) || any(!is.finite(eta_h))) {
      stop("psfm(model_name = \"GTRE_Z\"): non-finite variance linear ",
        "predictor. ",
        "Check Z*delta and Zp*delta_p.",
        call. = FALSE
      )
    }
    ## Bound before exponentiating to prevent numerical overflow.
    sd_of <- function(eta) sqrt(exp(pmin(pmax(eta, -40), 40)))
    sig_u_all <- pmax(sd_of(eta_u), 1e-8)
    sig_h_all <- pmax(as.numeric(tapply(sd_of(eta_h), id_obs, mean)), 1e-8)

    e_i <- Map(
      function(Yi, Xi) inefdec_n * (Yi - rowSums(t(t(Xi) * beta))), Y,
      data_i_vars
    )
    .te <- .gtre_csn_te(e_i, t,
      sig_u = unlist(split(sig_u_all, id_obs), use.names = FALSE),
      sig_v = max(opt$par[1], 1e-8), sig_r = max(opt$par[2], 1e-8),
      sig_h = sig_h_all, na_on_failure = TRUE
    )
    ## A firm whose posterior cannot be computed (gap A36) gets NA efficiencies
    ## rather than taking the whole fit down with it.
    if (length(.te$failed)) {
      warning(sprintf(paste0(
        "psfm(model_name = \"GTRE_Z\"): the efficiency posterior could not ",
        "be computed for firm(s) %s, so their U and H are NA. The parameter ",
        "estimates are unaffected."
      ), paste(.te$failed, collapse = ", ")), call. = FALSE)
    }
    U <- .te$U
    H <- .te$H

    .ft <- .psfm_fill_out(out, opt, optHessian, model_name,
      unusable = is.null(opt$hessian) || any(diag(opt$hessian) <= 0),
      ## layout (sigv, sigr, ...): sigr on its bound has no SE (#272).
      collapsed = if (isTRUE(.panel_scale_at_bound(opt$par[2], opt$par[1]))) {
        2L
      }
    )
    out <- .ft$out
    .sm <- .ft$sm

    ## Rename intercept labels if needed
    ## By block, so that two intercepts are told apart as well as three.
    .blk <- rep(c("", "", "x", "u", "h"), c(
      1L, 1L, n_x_vars, n_z_vars,
      n_zp_vars
    ))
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
          ## Per-firm negative log-likelihood, non-finite values capped.
          fn_vec <- function(x) {
            ll_vec <- -fn(x, per_obs = TRUE)
            ll_vec[!is.finite(ll_vec)] <- (.SFA_CONSTANTS$MAX_VALUE)^0.1
            ll_vec
          }

          ## Score matrix: N x p, each row is per-firm gradient of the
          ## *negative* log-likelihood. Negate to get score contributions.
          score_mat <- -numDeriv::jacobian(func = fn_vec, x = opt$par)

          ## OPG meat and variance
          OPG_meat <- crossprod(score_mat) ## the score cross-product
          OPG_vcov <- tryCatch(
            solve(OPG_meat),
            error = function(e) {
              ## Fall back to pseudoinverse -- handles rank-deficient OPG meat
              warning("OPG matrix singular, using pseudoinverse ",
                "(Moore-Penrose). ",
                "Some SEs may be unreliable.",
                call. = FALSE
              )
              tryCatch(.ginv(OPG_meat), error = function(e2) NULL)
            }
          )

          if (is.null(OPG_vcov)) {
            warning("OPG matrix is singular; OPG standard errors set to NA.",
              call. = FALSE
            )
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
          if (is.null(opt$hessian) || any(diag(opt$hessian) <= 0) ||
            all(is.na(opg_se))) {
            rep(NA_real_, length(opt$par))
          } else {
            H_inv <- tryCatch(.solve_hessian(opt$hessian),
              error = function(e) NULL
            )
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

    results <- .psfm_re_results(out, opt, data, end_time, start_v, model_name,
      formula,
      U = U, H = H, call = call
    )
    if (!is.null(.ft$se_at_bound) && is.matrix(out_opg)) {
      out_opg[2:3, 2L] <- NA_real_
      out_sandwich[2:3, 2L] <- NA_real_
    }
    results$out_opg <- t(out_opg)
    results$out_sandwich <- t(out_sandwich)
    results$inefdec <- isTRUE(inefdec)
    if (!is.null(.sm)) results$se_unresolved <- .sm
    if (!is.null(.ft$se_at_bound)) results$se_at_bound <- .ft$se_at_bound

    ## Both determinant blocks.
    results$z_spec <- .psfm_z_spec(data, z_vars, results$out[, "par"],
      "halfnormal",
      anchor = 3L + n_x_vars
    )
    results$z_spec_h <- .psfm_z_spec(data, zp_vars, results$out[, "par"],
      "halfnormal",
      anchor = 3L + n_x_vars + n_z_vars
    )

    if (isTRUE(keep_objective)) results$objective <- fn
    if (isTRUE(keep_objective)) results$n_units <- N
    return(results)
  }
  ## TRE_Z with `vhet` (#184): layout (Zv block, sigr, beta, z), the Zv block in
  ## "TRE_Z"'s sigv slot, on log(sigma_v^2) like the z block.
  if (model_name == "TRE_Z" && !is.null(vhet)) {
    .Zu <- .make_var_design(data, z_vars)
    Zv <- .het_design(vhet, data, "vhet", caller = "psfm")
    nzv <- ncol(Zv)
    .yt <- as.numeric(data[, y_var])
    .Xt <- as.matrix(data[, x_vars_vec, drop = FALSE])
    .Zt <- .Zu
    .idt <- data[, individual]
    .gt <- match(.idt, unique(.idt))
    .sv_of <- function(d) {
      sqrt(exp(pmin(
        as.numeric(Zv %*% d),
        .SFA_CONSTANTS$EXP_CLIP_UPPER
      )))
    }
    .ri <- nzv + 1L
    .bi <- nzv + 1L + seq_len(n_x_vars)
    .zi <- nzv + 1L + n_x_vars + seq_len(n_z_vars)
    if (isTRUE(is.numeric(start_val))) {
      start_v <- start_val
    } else {
      start_v <- unname(c(
        .het_block_start(Zv, sigma_v, "var"), sigma_r,
        if (!is.na(beta_0_st)) beta_0, beta_hat, .delta0(.Zu, 2 * log(.uy))
      ))
    }
    if (length(start_v) != 1L + nzv + n_x_vars + n_z_vars) {
      stop("psfm(): `start_val` for \"TRE_Z\" with `vhet` needs ",
        1L + nzv + n_x_vars + n_z_vars, " values (the ", nzv,
        " Zv coefficients, sigr, ",
        "the frontier, then the z block), not ", length(start_v), ".",
        call. = FALSE
      )
    }
    out <- matrix(0, nrow = 3, ncol = length(start_v))
    rownames(out) <- c("par", "st_err", "t-val")
    .out_cols(out) <- c(
      paste0("Zv.", colnames(Zv)), "sigr", colnames(data_x),
      z_vars
    )

    fn <- .tre_quad_objective(
      unpack = function(x) {
        sv <- .sv_of(x[seq_len(nzv)])
        su <- sqrt(exp(as.vector(.Zt %*% x[.zi])))
        list(
          beta = x[.bi], lam = su / sv, sig = sqrt(sv^2 + su^2),
          sig_r = x[.ri]
        )
      },
      positive = .ri, y = .yt, X = .Xt, gid = .gt, N = N, inefdec_n = inefdec_n,
      gh = .gh_quad,
      bail = (.SFA_CONSTANTS$MAX_VALUE)^.1,
      cap = function(x) (.SFA_CONSTANTS$MAX_VALUE)^.1
    )
    fn <- .with_units(fn, c(.unit_z(Zv), .uy, .ub, .unit_z(.Zu)))
    .lo_fix <- c(rep(-Inf, nzv), .SFA_CONSTANTS$MIN_POSITIVE, rep(
      -Inf,
      n_x_vars + n_z_vars
    ))
    .run_tre_zv <- function(sv) {
      .sfa_staged_optimize(fn, sv,
        lower = function(s, differ) {
          if (is.null(differ)) {
            return(.lo_fix)
          }
          pmax(.lo_fix, replace(s - differ, .ri, -Inf))
        },
        maxit.bobyqa = maxit.bobyqa, rand.psoptim = rand.psoptim,
        maxit.psoptim = maxit.psoptim, PSopt = PSopt, maxit.optim = maxit.optim,
        optHessian = optHessian, Method = Method, verbose = verbose
      )
    }
    start_time <- .start_time()
    start0 <- start_v
    stages <- .run_tre_zv(start_v)
    ## sigma_r collapsed to 0: restart off the boundary (A113), against the
    ## median sigma_v.
    if (isFALSE(is.numeric(start_val))) {
      .svm <- stats::median(.sv_of(stages$opt$par[seq_len(nzv)]))
      .rs <- .tre_sigr_restart(stages$opt, fn, .run_tre_zv,
        idx = .ri, ref = .svm,
        cands = c(abs(start0[.ri]), 0.5 * .svm, .svm)
      )
      if (!is.null(.rs)) stages <- .rs
    }
    opt <- stages$opt
    start_v <- stages$start_v
    end_time <- .end_time(start_time)

    .ft <- .psfm_fill_out(out, opt, optHessian, model_name,
      unusable = .hessian_unusable(opt$hessian),
      lower = .lo_fix, units = .units(fn, length(opt$par))
    )
    out <- .ft$out
    .sm <- .ft$sm
    if (length(colnames(out)[which(colnames(out) == "(Intercept)")]) == 2) {
      colnames(out)[which(colnames(out) == "(Intercept)")] <- c(
        "(Intercept x)",
        "(Intercept u)"
      )
    }

    .sv_hat <- .sv_of(opt$par[seq_len(nzv)])
    .su_hat <- sqrt(exp(as.vector(.Zt %*% opt$par[.zi])))
    eps_hat <- inefdec_n * (.yt - as.vector(.Xt %*% opt$par[.bi]))
    .te <- .tre_posterior_te(eps_hat, .idt, .su_hat, .sv_hat, opt$par[.ri])

    results <- .psfm_re_results(out, opt, data, end_time, start_v, model_name,
      formula,
      U = .te$U, call = call
    )
    results$inefdec <- isTRUE(inefdec)
    results$u_hat <- .te$u
    results$vhet <- vhet
    results$sigma_v <- .sv_hat
    if (!is.null(.sm)) results$se_unresolved <- .sm
    if (!is.null(.ft$se_at_bound)) results$se_at_bound <- .ft$se_at_bound
    results$z_spec <- .psfm_z_spec(data, z_vars, out["par", ], "halfnormal",
      anchor = 2L + nzv + n_x_vars
    )
    results$integration <- integration
    if (isTRUE(keep_objective)) {
      results$objective <- fn
      results$n_units <- N
    }
    return(results)
  }
  if (model_name == "TRE_Z") {
    .Zu <- .make_var_design(data, z_vars)
    delta <- .delta0(.Zu, 2 * log(.uy))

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
    .out_cols(out) <- c("sigv", "sigr", colnames(data_x), z_vars)

    FD <- .re_firm_data(data, individual, N, y_var, halton_num, rand.gtre,
      sim_ctrl,
      blocks = list(x = x_vars_vec, z = z_vars)
    )
    t <- FD$t
    Y <- FD$y
    D1 <- FD$d1
    data_i_vars <- FD$blocks$x
    data_z_vars <- FD$blocks$z

    ## Stacked copies, one row per observation; the likelihood is evaluated for
    ## all firms at once with the per-firm loop's arithmetic
    ## (.re_sim_logmean_stacked), so the same numbers.
    .gs <- rep(seq_len(N), times = t)
    .first_s <- cumsum(c(1L, as.integer(t[-N])))
    .Ys <- matrix(unlist(Y, use.names = FALSE), length(.gs), ncol(D1))

    fn <- function(x, per_obs = FALSE) {
      x_x_vec <- x[3:as.numeric(n_x_vars + 2)]
      z_z_vec <- x[(n_x_vars + 3):(n_x_vars + 2 + n_z_vars)]

      # orientation-equivariant (A108)
      e <- .Ys - (inefdec_n * x[2] * D1)[.gs, , drop = FALSE]
      e <- inefdec_n * (e - .per_firm_matvec(data_i_vars, x_x_vec))
      sigma_u_fun <- sqrt(exp(.per_firm_matvec(data_z_vars, z_z_vec)))
      fn1_apply <- -.re_sim_logmean_stacked(e, sigma_u_fun / x[1],
        sqrt(x[1]^2 + sigma_u_fun^2),
        .first_s, t,
        floor = .Machine$double.xmin
      )
      if (isTRUE(per_obs)) {
        return(-fn1_apply)
      }

      fn1_apply[which(fn1_apply == Inf)] <- (.SFA_CONSTANTS$MAX_VALUE)^.1
      fn1_apply[which(fn1_apply == -Inf)] <- -(.SFA_CONSTANTS$MAX_VALUE)^.1
      fn1_apply[!is.finite(fn1_apply)] <- .SFA_CONSTANTS$NONFINITE_PENALTY /
        length(fn1_apply)

      sum(fn1_apply)
    }

    ## integration = "quadrature": the exact likelihood, sigma_u per row.
    if (!is.null(.gh_quad)) {
      .yz <- unlist(lapply(FD$data_i, function(d) d[, y_var]))
      .Xz <- do.call(rbind, data_i_vars)
      .Zz <- do.call(rbind, data_z_vars)
      .gz <- rep(seq_len(N), times = t)
      fn <- .tre_quad_objective(
        unpack = function(x) {
          su <- sqrt(exp(as.vector(.Zz %*% x[(n_x_vars + 3):(n_x_vars + 2 +
            n_z_vars)])))
          list(
            beta = x[3:as.numeric(n_x_vars + 2)], lam = su / x[1],
            sig = sqrt(x[1]^2 + su^2), sig_r = x[2]
          )
        },
        positive = 1L, y = .yz, X = .Xz, gid = .gz, N = N,
        inefdec_n = inefdec_n, gh = .gh_quad,
        bail = (.SFA_CONSTANTS$MAX_VALUE)^.1,
        cap = function(x) (.SFA_CONSTANTS$MAX_VALUE)^.1
      )
    }

    start_time <- .start_time()

    fn <- .with_units(fn, c(.uy, .uy, .ub, .unit_z(.Zu)))
    ## sigma_v and sigma_r are floored here, not left at -Inf.
    .run_tre_z <- function(sv) {
      .sfa_staged_optimize(fn, sv,
        lower = function(s, differ) {
          c(rep(.SFA_CONSTANTS$MIN_POSITIVE, 2), if (is.null(differ)) {
            rep(
              -Inf,
              length(s) - 2L
            )
          } else {
            s[-c(1:2)] - differ
          })
        },
        maxit.bobyqa = maxit.bobyqa, rand.psoptim = rand.psoptim,
        maxit.psoptim = maxit.psoptim, PSopt = PSopt, maxit.optim = maxit.optim,
        optHessian = optHessian, Method = Method, verbose = verbose
      )
    }
    start0 <- start_v
    stages <- .run_tre_z(start_v)
    ## Below the nested NHN_Z fit: rerun from it (#284).
    if (!is.null(.cs_coef)) {
      .mk <- function(s) c(.cs_coef[1], s, .cs_coef[-1])
      .rn <- .cs_nested_restart(stages$opt, fn, .run_tre_z,
        probe = .mk(.SFA_CONSTANTS$MIN_POSITIVE),
        starts = list(.mk(abs(start0[2])), .mk(0.1 * abs(.cs_coef[1])))
      )
      if (!is.null(.rn)) stages <- .rn
    }
    ## sigma_r collapsed to 0: restart off the boundary (A113).
    if (isFALSE(is.numeric(start_val))) {
      .rs <- .tre_sigr_restart(stages$opt, fn, .run_tre_z,
        idx = 2L, ref = abs(stages$opt$par[1]),
        cands = c(
          abs(start0[2]), 0.5 * abs(stages$opt$par[1]),
          abs(stages$opt$par[1])
        )
      )
      if (!is.null(.rs)) stages <- .rs
      ## sigma_v far below its start: a worse local maximum the search can
      ## end in (#280). Kept only if strictly better.
      .rv <- .tre_sigr_restart(stages$opt, fn, .run_tre_z,
        idx = 1L, ref = abs(start0[1]), cands = abs(start0[1]) * c(1, 0.5),
        rel_tol = 0.25
      )
      if (!is.null(.rv)) stages <- .rv
    }
    opt <- stages$opt
    start_v <- stages$start_v
    end_time <- .end_time(start_time)

    .ft <- .psfm_fill_out(out, opt, optHessian, model_name,
      unusable = .hessian_unusable(opt$hessian),
      lower = c(rep(.SFA_CONSTANTS$MIN_POSITIVE, 2), rep(
        -Inf,
        length(opt$par) - 2L
      )),
      units = .units(fn, length(opt$par))
    )
    out <- .ft$out
    .sm <- .ft$sm

    if (length(colnames(out)[which(colnames(out) == "(Intercept)")]) == 2) {
      colnames(out)[which(colnames(out) == "(Intercept)")] <- c(
        "(Intercept x)",
        "(Intercept u)"
      )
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
    eps_hat <- inefdec_n * (
      data[, y_var] -
        rowSums(t(t(data.frame(data[, c(x_vars_vec)])) * beta))
    )
    .te <- .tre_posterior_te(
      eps_hat, data[, individual], sig_u, sig_v,
      opt$par[2]
    )
    U <- .te$U
    u_hat <- .te$u

    ## Results
    results <- .psfm_re_results(out, opt, data, end_time, start_v, model_name,
      formula,
      U = U, call = call
    )
    results$inefdec <- isTRUE(inefdec)
    results$u_hat <- u_hat # E[u_it | e_i], same posterior as U
    ## Appended, not rebuilt: re-listing a long value vector against a
    ## long name vector to add one field is how a misalignment gets in.
    if (!is.null(.sm)) results$se_unresolved <- .sm
    if (!is.null(.ft$se_at_bound)) results$se_at_bound <- .ft$se_at_bound
    ## The variance-determinant block.
    results$z_spec <- .psfm_z_spec(data, z_vars, out["par", ], "halfnormal",
      anchor = 3L + n_x_vars
    )
    results$integration <- integration

    if (isTRUE(keep_objective)) results$objective <- fn
    if (isTRUE(keep_objective)) results$n_units <- N
    return(results)
  }
  if (model_name == "GTRE_FML") {
    ## Four-component GTRE by FULL information maximum likelihood, via the
    ## model's closed-skew-normal representation.
    start_time <- .start_time()

    ## The CSN derivation fixes T across firms (A, V and Sigma are built once
    ## at a single dimension).
    id_chr <- as.character(data[, individual])
    indiv <- unique(id_chr)
    gid <- match(id_chr, indiv)
    t_i <- as.numeric(table(gid))
    if (length(unique(t_i)) != 1L) {
      stop("psfm(model_name = \"GTRE_FML\") requires a balanced panel: the ",
        "closed-skew-normal representation is built at a single T. Found ",
        "T ranging from ", min(t_i), " to ", max(t_i), " after incomplete ",
        "rows are ",
        paste0(
          "dropped. Use model_name = \"GTRE\" with estimator = \"sml\" ",
          "(simulated ML), "
        ),
        "which handles unbalanced panels.",
        call. = FALSE
      )
    }
    BigT <- t_i[1]

    Xmat <- as.matrix(data[, setdiff(x_vars_vec, "(Intercept)"), drop = FALSE])
    Y_vec <- inefdec_n * as.numeric(data[, y_var])
    X_s <- inefdec_n * Xmat
    Kx <- ncol(Xmat)
    ## A frontier without an intercept ("- 1") has no intercept parameter: the
    ## likelihood is evaluated with it fixed at zero.
    has_int <- !isTRUE(intercept == 0)
    nb <- Kx + has_int

    ## Starting values. Two candidates are built and the better one is chosen
    ## by the likelihood itself, below, once like.fml exists.
    if (isTRUE(is.numeric(start_val))) {
      start_cands <- list(start_val)
    } else {
      b0_re <- if (is.na(beta_0)) mean(data[, y_var]) else unname(beta_0)
      cand_re <- unname(c(
        if (has_int) b0_re, beta_hat[seq_len(Kx)],
        max(sigma_r, 0.05 * .uy), max(sigma_v, 0.05 * .uy),
        max(sigma_h, 0.05 * .uy), max(sigma_u, 0.05 * .uy)
      ))

      cand_ts <- tryCatch(
        {
          ts <- .gtre_two_step(epsilon_hat, alpha_hat, beta_0_st, inefdec_n)
          b0 <- if (is.na(ts$beta_0)) mean(data[, y_var]) else unname(ts$beta_0)
          unname(c(
            if (has_int) b0, beta_hat[seq_len(Kx)],
            sqrt(max(ts$sigmaSq_hr * (1 - ts$gamma_hr), 2.5e-3 * .uy^2)),
            sqrt(max(ts$sigmaSq_uv * (1 - ts$gamma_uv), 2.5e-3 * .uy^2)),
            sqrt(max(ts$sigmaSq_hr * ts$gamma_hr, 2.5e-3 * .uy^2)),
            sqrt(max(ts$sigmaSq_uv * ts$gamma_uv, 2.5e-3 * .uy^2))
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
    .out_cols(out) <- c(
      if (has_int) "(Intercept)", setdiff(x_vars_vec, "(Intercept)"),
      "sigr", "sigv", "sigh", "sigu"
    )

    ## The intercept is carried in the frontier's own orientation: the
    ## likelihood's residual is inefdec_n * (y - b0 - X b), so a cost fit
    ## reports the cost frontier's intercept, not its negative (A107).
    like_fml <- function(x, per_obs = FALSE) {
      if (!has_int) x <- c(0, x)
      x[1] <- inefdec_n * x[1]
      .csn_gtre_loglik(x,
        Y = Y_vec, X = X_s, gid = gid,
        ngroups = N, BigT = BigT,
        per_obs = per_obs
      )
    }

    like_fml <- .with_units(like_fml, c(
      if (isTRUE(intercept == 0)) c(.uy, .ub) else .ub, rep(.uy, 4)
    ))

    ## Pick between the random-effects and two-step starts on the likelihood
    ## itself.
    if (length(start_cands) > 1L) {
      .cand_obj <- vapply(
        start_cands,
        function(z) tryCatch(like_fml(z), error = function(e) Inf),
        numeric(1)
      )
      if (any(is.finite(.cand_obj))) {
        start_v <-
          start_cands[[which.min(.cand_obj)]]
      }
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
        fn = like_fml, start_v = start_v, idx = .eff_idx_fml,
        int_idx = if (has_int) 1L, lower = .SFA_CONSTANTS$MIN_POSITIVE,
        grid = c(0.5, 0.75, 1.5, 2), verbose = verbose
      )
    }

    lower_f <- c(rep(-Inf, nb), rep(.SFA_CONSTANTS$MIN_POSITIVE, 4))
    upper_f <- rep(Inf, length(start_v))
    start_v <- pmin(pmax(start_v, lower_f), upper_f)

    ## Deterministic likelihood, so a quasi-Newton method is well behaved
    ## here; bobyqa follows as a derivative-free safety net.
    opt_nlminb <- .opt_nlminb(
      fn = like_fml, start_v = start_v, lower_nlminb = lower_f,
      upper_nlminb = upper_f, maxit.nlminb = maxit.nlminb, nlminb_tf = TRUE,
      verbose = verbose
    )
    start_v <- opt_nlminb$start_v

    opt_bobyqa <- .opt_bobyqa(
      fn = like_fml, start_v = start_v, lower_bobyqa = lower_f,
      upper_bobyqa = upper_f, maxit.bobyqa = maxit.bobyqa,
      bob_tf = TRUE, verbose = verbose
    )
    start_v <- opt_bobyqa$start_v
    bob1 <- opt_bobyqa$bob1

    differ <- 2
    opt_psoptim <- .opt_psoptim(
      fn = like_fml, start_v,
      lower_psoptim = c(
        start_v[seq_len(nb)] - differ,
        rep(.SFA_CONSTANTS$MIN_POSITIVE, 4)
      ),
      upper_psoptim = start_v + differ, rand.psoptim = rand.psoptim,
      maxit.psoptim = maxit.psoptim, psopt_tf = PSopt, verbose = verbose
    )
    start_v <- opt_psoptim$start_v
    opt00 <- opt_psoptim$opt00

    opt_optim <- .opt_optim(
      fn = like_fml, start_v = start_v, lower_optim = lower_f,
      upper_optim = pmin(start_v + differ, upper_f),
      maxit.optim = maxit.optim, opt.TF = optHessian, method = Method,
      optHessian = optHessian, verbose = verbose
    )
    start_v <- opt_optim$start_v
    opt <- opt_optim$opt

    ## Before the boundary check below, which reads opt$par.
    if (optHessian == FALSE && PSopt == FALSE) {
      opt <- .as_optim(bob1)
    }
    if (optHessian == FALSE && PSopt == TRUE) {
      opt <- opt00
    }

    ## L-BFGS-B can stop short on the sigr/sigh ridge; polish as sfm() does
    ## (A62). Not at a collapsed scale: there the decrement is the domain
    ## penalty's, and a re-differenced Hessian would report SEs that do not
    ## exist.
    stationarity <- NULL
    .scales <- opt$par[(length(opt$par) - 3L):length(opt$par)]
    ## Layout (sigr, sigv, sigh, sigu); the 1% rule is the one the reported
    ## flags use.
    .ref <- sqrt(.scales[4]^2 + .scales[2]^2)
    .scale_at_bound <- any(.scales - .SFA_CONSTANTS$MIN_POSITIVE <=
      1e-4 * abs(.scales) + 1e-4 * (abs(.scales) < sqrt(.Machine$double.eps /
        7e-7))) ||
      isTRUE(.panel_scale_at_bound(.scales[3], .ref)) ||
      isTRUE(.panel_scale_at_bound(.scales[1], .ref))
    if (optHessian == TRUE && !.scale_at_bound && !is.null(opt$hessian) &&
      all(is.finite(opt$hessian))) {
      .sp <- .stationarity_polish(like_fml, opt, lower_f)
      opt <- .sp$opt
      stationarity <- .sp$info
    }

    end_time <- .end_time(start_time)

    .ft <- .psfm_fill_out(out, opt, optHessian, model_name,
      unusable = .hessian_unusable(opt$hessian),
      ## the last four are (sigr, sigv, sigh, sigu)
      collapsed = length(opt$par) - 4L + c(1L, 3L)[c(
        isTRUE(.panel_scale_at_bound(.scales[1], .ref)),
        isTRUE(.panel_scale_at_bound(.scales[3], .ref))
      )]
    )
    out <- .ft$out
    .sm <- .ft$sm

    ## Transient (time-varying) and persistent (time-invariant) efficiency.
    np <- length(opt$par)
    sig_r <- opt$par[np - 3]
    sig_v <- opt$par[np - 2]
    sig_h <- opt$par[np - 1]
    sig_u <- opt$par[np]
    ## Already production-oriented: Y_vec and X_s carry inefdec_n (A107).
    b0_hat <- if (has_int) opt$par[1] else 0
    eps <- as.numeric(Y_vec - inefdec_n * b0_hat - X_s %*% opt$par[has_int +
      seq_len(Kx)])
    ## Both efficiencies from the closed-skew-normal posterior (Colombi et al.
    ## 2014).
    e_i <- split(eps, gid)
    .te <- .gtre_csn_te(e_i, rep(BigT, N), sig_u, sig_v, sig_r, sig_h)
    U <- .te$U
    H <- .te$H
    names(H) <- indiv

    results <- list(
      t(out), c(opt), end_time, start_v, U, H, model_name, formula, data,
      .out_row(out, "par"), .out_row(out, "st_err"), .out_row(out, "t-val"),
      call, fml_starts
    )
    class(results) <- "sfareg"
    names(results) <- c(
      "out", "opt", "total_time", "start_v", "U", "H", "model_name", "formula",
      "data",
      "coefficients", "std.errors", "t.values", "call", "start_search"
    )
    results$inefdec <- isTRUE(inefdec)
    ## Appended, not rebuilt: re-listing a long value vector against a
    ## long name vector to add one field is how a misalignment gets in.
    if (!is.null(.sm)) results$se_unresolved <- .sm
    if (!is.null(.ft$se_at_bound)) results$se_at_bound <- .ft$se_at_bound
    if (!is.null(stationarity)) results$stationarity <- stationarity

    ## Same persistent-boundary check as the "sml" branch above. It matters
    ## MORE here, because this is the estimator psfm(model_name = "GTRE")
    ## reaches by default.
    results <- .report_panel_boundary(
      results, model_name, sig_h, sig_r, sqrt(sig_u^2 + sig_v^2)
    )
    if (isTRUE(keep_objective)) {
      results$objective <- like_fml
      results$n_units <- N
    }
    return(results)
  }
  if (model_name == "TFE_WMLE") {
    starts_tfe <- .start_tfe(formula_x, data, model_name, start_val, intercept,
      x_vars_vec, gamma, individual, N, y_var, n_x_vars,
      inefdec_n = inefdec_n
    )

    data_i <- starts_tfe$data_i
    data_i_vars <- starts_tfe$data_i_vars
    data_i_vars_dm <- starts_tfe$data_i_vars_dm
    eps <- starts_tfe$eps
    indiv <- starts_tfe$indiv
    out <- starts_tfe$out
    start_v <- starts_tfe$start_v
    t <- starts_tfe$t
    Y <- starts_tfe$Y

    ## The within transformation leaves nothing of a firm observed once.
    if (any(t < 2L)) {
      stop("psfm(model_name = \"TFE_WMLE\"): unit ", indiv[which(t < 2L)[1L]],
        paste0(
          " has only one usable observation, so the within ",
          "transformation leaves "
        ),
        "nothing of it. Drop units observed once, or use model_name = \"TFE\".",
        call. = FALSE
      )
    }

    ## Gauss-Legendre nodes for the rank-one CDF below, computed once per fit.
    gl_tfe <- .gauss_legendre_01(10L)

    like_tfe <- function(x, per_obs = FALSE) {
      x_x_vec <- x[3:as.numeric(n_x_vars + 2)]
      ## The domain test comes BEFORE the sqrt rather than after it.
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
        log_l2 <- .log_mvn_cdf_rank1_panels(upper = -(lambda_eff / x[2]) *
          eps_t, c = (lambda_eff * lambda_eff) / t[[i]], gl = gl_tfe)

        prod_vec_n <- log_l1 + log_l2 ## Log likelihood
        -prod_vec_n
      }
      fn1_apply <- unlist(lapply(1:N, fn1))
      if (isTRUE(per_obs)) {
        ## fn1() returns the NEGATIVE contribution; flip it back, one per firm.
        ll_i <- -fn1_apply
        ll_i[!is.finite(ll_i)] <- -sqrt(.SFA_CONSTANTS$MAX_VALUE / length(ll_i))
        return(unname(ll_i))
      }
      fn1_apply[!is.finite(fn1_apply)] <- .SFA_CONSTANTS$NONFINITE_PENALTY /
        length(fn1_apply)
      sum(fn1_apply)
    }

    like_tfe <- .with_units(like_tfe, c(1, .uy, .ub))
    start_time <- .start_time()

    differ <- 2

    ## x[1] is gamma = sigma_u^2/sigma^2 in (0,1) when gamma==TRUE, vs.
    gamma_cap <- if (gamma) 1 - .SFA_CONSTANTS$MIN_POSITIVE else Inf

    opt_bobyqa <- .opt_bobyqa(
      fn = like_tfe, start_v = start_v,
      lower_bobyqa = c(rep(.SFA_CONSTANTS$MIN_POSITIVE, 2), rep(
        -Inf,
        n_x_vars
      )),
      upper_bobyqa = c(gamma_cap, Inf, rep(Inf, n_x_vars)),
      maxit.bobyqa = maxit.bobyqa, bob_tf = TRUE, verbose = verbose
    )
    start_v <- opt_bobyqa$start_v
    bob1 <- opt_bobyqa$bob1

    upper_ps <- pmin(start_v + differ, c(gamma_cap, rep(Inf, 1 + n_x_vars)))
    opt_psoptim <- .opt_psoptim(
      fn = like_tfe, start_v, lower_psoptim = c(rep(
        .SFA_CONSTANTS$MIN_POSITIVE,
        2
      ), start_v[-c(1:2)] - differ),
      rand.psoptim = rand.psoptim,
      upper_psoptim = upper_ps, maxit.psoptim = maxit.psoptim, psopt_tf = PSopt,
      verbose = verbose
    )
    start_v <- opt_psoptim$start_v
    opt00 <- opt_psoptim$opt00

    upper_opt <- pmin(start_v + differ, c(gamma_cap, rep(Inf, 1 + n_x_vars)))
    opt_optim <- .opt_optim(
      fn = like_tfe, start_v = start_v,
      lower_optim = c(rep(.SFA_CONSTANTS$MIN_POSITIVE, 2), rep(-Inf, n_x_vars)),
      upper_optim = upper_opt, maxit.optim = maxit.optim, opt.TF = optHessian,
      method = Method, optHessian = optHessian, verbose = verbose
    )
    start_v <- opt_optim$start_v
    opt <- opt_optim$opt

    end_time <- .end_time(start_time)

    if (optHessian == FALSE && PSopt == FALSE) {
      opt <- .as_optim(bob1)
      st_err <- rep(NA, length(opt$par))
    }

    if (optHessian == FALSE && PSopt == TRUE) {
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
    ## .start_tfe() (same `indiv` ordering).
    for (ii in seq_len(N)) {
      Y_mean[ii] <- mean(as.numeric(data_i[[ii]][, y_var]))
      X_mean[ii, ] <- colMeans(data.frame(data_i[[ii]][, c(x_vars_vec)]))
    }

    r_hat_m <- Y_mean - rowSums(t(beta * t(X_mean))) + inefdec_n * sqrt(2 /
      pi) * sig_u
    ## Named by unit, as ?psfm says and as "TFE"'s are.
    names(r_hat_m) <- as.character(indiv)
    r_hat_m_exp <- rep(0, sum(t))
    t_cum <- c(cumsum(t))

    for (m in seq_along(t)) {
      B <- t_cum[m]
      A <- B + 1 - t[m]
      r_hat_m_exp[A:B] <- rep(r_hat_m[m], t[m])
    }

    ## Not clamped at zero: Battese-Coelli at the recovered effect is defined
    ## for a positive residual too (A98).
    eps_hat <- inefdec_n * (
      data[, y_var] - rowSums(t(t(data[, c(x_vars_vec)]) * beta)) -
        r_hat_m_exp
    )
    sig_star <- sig_u * sig_v / sig
    exp_u_hat <- .te_battese_coelli(-eps_hat * sig_u^2 / sig^2, sig_star)

    .ft <- .psfm_fill_out(out, opt, optHessian, model_name,
      unusable = .hessian_unusable(opt$hessian),
      lower = c(rep(.SFA_CONSTANTS$MIN_POSITIVE, 2), rep(
        -Inf,
        length(opt$par) - 2L
      )),
      units = .units(like_tfe, length(opt$par))
    )
    out <- .ft$out
    .sm <- .ft$sm
    results <- list(
      t(out), c(opt), end_time, start_v, r_hat_m, exp_u_hat,
      model_name, formula, data, .out_row(out, "par"), .out_row(out, "st_err"),
      .out_row(out, "t-val"), call
    )
    class(results) <- "sfareg"
    names(results) <- c(
      "out", "opt", "total_time", "start_v", "r_hat_m",
      "exp_u_hat", "model_name", "formula", "data", "coefficients",
      "std.errors", "t.values", "call"
    )
    results$inefdec <- isTRUE(inefdec)
    ## Appended, not rebuilt: re-listing a long value vector against a
    ## long name vector to add one field is how a misalignment gets in.
    if (!is.null(.sm)) results$se_unresolved <- .sm
    if (!is.null(.ft$se_at_bound)) results$se_at_bound <- .ft$se_at_bound
    if (isTRUE(keep_objective)) {
      results$objective <- like_tfe
      results$n_units <- N
    }
    return(results)
  }
  if (model_name == "TFE") {
    ## Greene's (2005) true fixed effects stochastic frontier.
    starts_tfe <- .start_tfe(formula_x, data, model_name, start_val, intercept,
      x_vars_vec, gamma, individual, N, y_var, n_x_vars,
      inefdec_n = inefdec_n
    )

    out <- starts_tfe$out
    start_v <- starts_tfe$start_v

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

    like_tfe_greene <- function(x) {
      lambda_eff <- if (gamma == FALSE) x[1] else .gamma_to_lambda(x[1])
      sig <- x[2]
      ## Same guard as like.tfe(): optim()'s numerical Hessian steps outside
      ## the optimizer's own bounds, so gamma can exceed 1 there.
      if (!is.finite(lambda_eff) || !is.finite(sig) || lambda_eff <= 0 || sig <=
        0) {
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
      -ll
    }

    like_tfe_greene <- .with_units(like_tfe_greene, c(1, .uy, .ub))
    start_time <- .start_time()

    differ <- 2

    ## ---- the sigma_v -> 0 degeneracy, and why lambda is capped -----------
    ## Because alpha_i is unrestricted.
    if (!is.numeric(tfe_lambda_max) || length(tfe_lambda_max) != 1 ||
      !is.finite(tfe_lambda_max) || tfe_lambda_max <= 0) {
      stop("tfe_lambda_max must be a single finite positive number.",
        call. = FALSE
      )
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

    ## .start_tfe() derives its lambda from a within regression that knows
    ## nothing about the cap.
    start_v <- pmin(pmax(start_v, lower_g), upper_g)

    ## nlminb leads the stack here (as in the PL80/BC92 branch): the profile
    ## likelihood is smooth.
    ## The four-stage search, from `sv`.
    .run_tfe <- function(sv) {
      sv <- .opt_nlminb(
        fn = like_tfe_greene, start_v = sv, lower_nlminb = lower_g,
        upper_nlminb = upper_g, maxit.nlminb = maxit.nlminb, nlminb_tf = TRUE,
        verbose = verbose
      )$start_v
      opt_bobyqa <- .opt_bobyqa(
        fn = like_tfe_greene, start_v = sv, lower_bobyqa = lower_g,
        upper_bobyqa = upper_g, maxit.bobyqa = maxit.bobyqa,
        bob_tf = TRUE, verbose = verbose
      )
      sv <- opt_bobyqa$start_v
      opt_psoptim <- .opt_psoptim(
        fn = like_tfe_greene, sv,
        lower_psoptim = c(
          rep(.SFA_CONSTANTS$MIN_POSITIVE, 2),
          sv[-c(1:2)] - differ
        ),
        rand.psoptim = rand.psoptim,
        upper_psoptim = pmin(sv + differ, upper_g),
        maxit.psoptim = maxit.psoptim, psopt_tf = PSopt, verbose = verbose
      )
      sv <- opt_psoptim$start_v
      opt_optim <- .opt_optim(
        fn = like_tfe_greene, start_v = sv, lower_optim = lower_g,
        upper_optim = pmin(sv + differ, upper_g), maxit.optim = maxit.optim,
        opt.TF = optHessian, method = Method, optHessian = optHessian,
        verbose = verbose
      )
      opt <- opt_optim$opt
      if (optHessian == FALSE && PSopt == FALSE) {
        opt <- .as_optim(opt_bobyqa$bob1)
      }
      if (optHessian == FALSE && PSopt == TRUE) {
        opt <- opt_psoptim$opt00
      }
      list(opt = opt, start_v = opt_optim$start_v)
    }
    .fit_tfe <- .run_tfe(start_v)
    ## Stopped below the cap where the likelihood still rises in log lambda,
    ## so not a maximum: rerun from the cap, keep it if better (#288).
    .lam <- function(p1) if (gamma) .gamma_to_lambda(p1) else p1
    .p1 <- function(l) if (gamma) l^2 / (1 + l^2) else l
    .dll <- function(p) {
      f <- function(t) {
        q <- p
        q[1] <- .p1(.lam(p[1]) * exp(t))
        -like_tfe_greene(q)
      }
      (f(1e-3) - f(-1e-3)) / 2e-3
    }
    .p <- .fit_tfe$opt$par
    if (!isTRUE(is.numeric(start_val)) &&
      isTRUE(.lam(.p[1]) < tfe_lambda_max * (1 - 1e-6)) &&
      isTRUE(.dll(.p) > 0.01)) {
      .rc <- tryCatch(.run_tfe(c(gamma_cap, .p[-1])), error = function(e) NULL)
      if (!is.null(.rc) && isTRUE(like_tfe_greene(.rc$opt$par) <
        like_tfe_greene(.p) - 1e-6)) {
        .fit_tfe <- .rc
      }
    }
    opt <- .fit_tfe$opt
    start_v <- .fit_tfe$start_v

    end_time <- .end_time(start_time)

    beta <- opt$par[-c(1:2)]
    lamb <- if (gamma == FALSE) {
      opt$par[1]
    } else {
      sqrt(opt$par[1] / (1 -
        opt$par[1]))
    }
    sig <- opt$par[2]
    sig_u <- (lamb * sig) / sqrt(1 + lamb^2)
    sig_v <- sig_u / lamb

    ## Pinned at the cap => the search left the interior basin for the
    ## deterministic-frontier boundary described above.
    if (isTRUE(lamb >= tfe_lambda_max * (1 - 1e-6))) {
      warning("psfm(model_name = \"TFE\"): lambda converged to its upper ",
        "bound (",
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

    .ft <- .psfm_fill_out(out, opt, optHessian, model_name,
      unusable = .hessian_unusable(opt$hessian),
      capped = if (isTRUE(lamb >= tfe_lambda_max * (1 - 1e-6))) 1L
    )
    out <- .ft$out
    .sm <- .ft$sm

    results <- list(
      t(out), c(opt), end_time, start_v, r_hat_m, exp_u_hat, u_hat, model_name,
      formula, data, .out_row(out, "par"), .out_row(out, "st_err"),
      .out_row(out, "t-val"), call
    )
    class(results) <- "sfareg"
    names(results) <- c(
      "out", "opt", "total_time", "start_v", "r_hat_m", "exp_u_hat", "u_hat",
      "model_name",
      "formula", "data", "coefficients", "std.errors", "t.values", "call"
    )
    results$inefdec <- isTRUE(inefdec)
    ## Appended, not rebuilt: re-listing a long value vector against a
    ## long name vector to add one field is how a misalignment gets in.
    if (!is.null(.sm)) results$se_unresolved <- .sm
    if (!is.null(.ft$se_at_bound)) results$se_at_bound <- .ft$se_at_bound
    return(results)
  }
  if (model_name == "FD") {
    start_time <- .start_time()
    ## Only the truncated normal carries mu; the other u* families drop its
    ## slot.
    .fd_mu <- identical(fd_udist, "tnormal")
    ## Gamma appends its shape after delta.
    .fd_k <- identical(fd_udist, "gamma")

    ## The sigma_v design, and its per-firm slices.
    Zv <- .het_design(vhet, data, "vhet", caller = "psfm")
    n_zv_vars <- ncol(Zv)
    .fd_sv2 <- function(d) {
      exp(pmin(as.numeric(Zv %*% d), .SFA_CONSTANTS$EXP_CLIP_UPPER))
    }

    ## Var(D v_i) for one firm, from that firm's per-period noise variances.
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
    .Zu <- as.matrix(as.data.frame(data)[, z_vars, drop = FALSE])
    if (.ms_k > 0L && !ncol(.Zu)) {
      stop("psfm(model_name = \"FD\"): multistart searches the flat ridge in ",
        "(sig_u2, mu, delta), and this fit has no scaling variable, so there ",
        "is no delta to search over. Add a scaling variable after the pipe ",
        "(or in `scaling`), or leave multistart = FALSE.",
        call. = FALSE
      )
    }
    if (isTRUE(is.numeric(start_val))) {
      start_v <- start_val
    } else {
      beta_hat <- plm_fd$coefficients[c(x_vars_vec)]
      epsilon_hat <- plm_fd$residuals
      beta_se <- as.data.frame(summary(plm_fd)[1])$coefficients.Std..Error
      sfa_eps <- pcs_c(
        Y = as.numeric(epsilon_hat),
        inefdec = inefdec_n > 0
      )[[1]]$par

      exp_u <- sfa_eps[3]
      sigma_v <- sqrt(sfa_eps[2]^2 / (1 + sfa_eps[1]^2))
      sigma_u <- sigma_v * sfa_eps[1]

      sigma_sq_u <- sigma_u^2
      sigma_sq_v <- sigma_v^2
      mu <- 0.1 * .uy
      delta <- .delta0(.Zu)
      .sv2_block <- if (is.null(vhet)) {
        sigma_sq_v
      } else {
        ## log(sigma_v^2) on the intercept, because this block IS the
        ## variance (see the note where Zv is built).
        .het_block_start(Zv, sqrt(sigma_sq_v), "var")
      }
      ## The exponential's sig_u2 is its squared mean; match the half-normal's
      ## mean.
      if (fd_udist %in% c("exponential", "gamma")) {
        sigma_sq_u <- sigma_sq_u * 2 / pi
      }
      start_v <- unname(c(
        sigma_sq_u, .sv2_block, if (.fd_mu) mu, beta_hat, delta,
        if (.fd_k) 1
      ))
    }


    out <- matrix(0, nrow = 3, ncol = length(start_v))
    rownames(out) <- c("par", "st_err", "t-val")
    .out_cols(out) <- c(
      "sig_u2",
      if (is.null(vhet)) "sig_v2" else paste0("Zv.", colnames(Zv)),
      if (.fd_mu) "mu", x_vars_vec, z_vars, if (.fd_k) "shape"
    )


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

    .firm_r <- .firm_rows(data[, c(individual)], indiv)
    for (ii in seq_len(N)) {
      .rows <- .firm_r[[ii]]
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

    ## u_i enters as h_it u_i; with h constant within every firm, differencing
    ## removes it and sig_u2, mu are not identified.
    .fd_h_varies <- n_z_vars > 0L && any(vapply(data_z_vars, function(zz) {
      any(vapply(zz, function(col) length(unique(col)) > 1L, logical(1)))
    }, logical(1)))
    if (!.fd_h_varies) {
      warning("psfm(model_name = \"FD\"): no scaling variable varies within ",
        "a firm, so h_it is constant and first-differencing removes the ",
        "inefficiency term. sig_u2 and mu are not identified (they are ",
        "reported at or near their starting values) and the efficiency ",
        "scores are not meaningful. Give the scaling function a ",
        "time-varying determinant, as y ~ x | z or scaling = ~ z.",
        call. = FALSE
      )
    }
    .fd_t_first <- vapply(split(seq_len(N), t), `[`, 1L, 1L)
    like_fd <- function(x, per_obs = FALSE) {
      ## Width of the sigma_v block; 1 unless `vhet` was given. The layout is
      ## (sigma_u^2, <sigma_v block>, mu, beta, delta), so everything after
      ## the block shifts by nzv - 1 and by nothing at all when it is absent.
      nzv <- n_zv_vars
      .mu <- if (.fd_mu) x[2L + nzv] else 0
      for (q in seq_len(n_x_vars)) {
        v <- q + 1L + .fd_mu + nzv
        x_x_vec[q] <- x[v]
      }

      for (qq in seq_len(n_z_vars)) {
        m <- v + qq
        z_z_vec[qq] <- x[m]
      }

      ## The firm's noise variances, once per likelihood evaluation.
      .sv2 <- if (is.null(vhet)) NULL else .fd_sv2(x[1L + seq_len(nzv)])
      ## Without `vhet`, SIG depends on the firm only through T: solve once per
      ## T.
      .SIGi_T <- if (is.null(vhet)) {
        lapply(.fd_t_first, function(i) qr.solve(x[2] * SIGMA[[i]]))
      }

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
        ## Production-oriented: D(v - h u) for either orientation.
        eps_t <- eps_t * inefdec_n
        SIG <- if (is.null(vhet)) NULL else .fd_dvar(.sv2[.firm_r[[i]]])
        ## One solve, reused by all three quadratic forms.
        SIGi <-
          if (is.null(vhet)) .SIGi_T[[as.character(t[i])]] else qr.solve(SIG)
        sig_star2 <- (t(eps_h) %*% SIGi %*% eps_h + (1 / x[1]))^-1
        mu_star <- ((.mu / x[1]) - t(eps_t) %*% SIGi %*% eps_h) * sig_star2

        l1 <- -0.5 * (t[i] - 1) * log(2 * pi)
        ## l2 + l3 is -0.5 log det(SIG).
        if (is.null(vhet)) {
          l2 <- -0.5 * log(t[i])
          l3 <- -0.5 * (t[i] - 1) * log(x[2])
        } else {
          l2 <- -0.5 * as.numeric(determinant(SIG, logarithm = TRUE)$modulus)
          l3 <- 0
        }
        l4 <- -0.5 * t(eps_t) %*% SIGi %*% eps_t
        if (.fd_mu) {
          l5 <- 0.5 * ((mu_star^2 / sig_star2) - ((.mu^2) / x[1]))
          l6 <- log(sqrt(sig_star2) * max(
            pnorm(mu_star / sqrt(sig_star2)),
            .SFA_CONSTANTS$MIN_POSITIVE
          ))
          l7 <- -log(sqrt(x[1]) * max(
            pnorm(.mu / sqrt(x[1])),
            .SFA_CONSTANTS$MIN_POSITIVE
          ))
        } else {
          l5 <- .fd_u_term(
            fd_udist, as.numeric(t(eps_h) %*% SIGi %*% eps_h),
            as.numeric(t(eps_t) %*% SIGi %*% eps_h), x[1],
            if (.fd_k) x[length(x)]
          )
          l6 <- 0
          l7 <- 0
        }


        prod_vec_n <- sum(l1, l2, l3, l4, l5, l6, l7)
        -prod_vec_n
      }

      ## Off the domain (the Hessian steps there at a bound) sqrt() yields NaN.
      fn1_apply <- suppressWarnings(unlist(lapply(1:N, fn1)))

      if (isTRUE(per_obs)) {
        ## fn1() returns the NEGATIVE contribution; flip it back, one per firm.
        ll_i <- -fn1_apply
        ll_i[!is.finite(ll_i)] <- -sqrt(.SFA_CONSTANTS$MAX_VALUE / length(ll_i))
        return(unname(ll_i))
      }
      fn1_apply[!is.finite(fn1_apply)] <- .SFA_CONSTANTS$NONFINITE_PENALTY /
        length(fn1_apply)
      sum(fn1_apply)
    }

    ## h = exp(z'delta) has no intercept, so u* carries the response's units.
    like_fd <- .with_units(like_fd, c(
      .uy^2, if (is.null(vhet)) .uy^2 else .unit_z(Zv),
      if (.fd_mu) .uy, .ub, .unit_z(.Zu), if (.fd_k) 1
    ))

    ## Lower bounds.
    .fd_lower <- function(free) {
      c(
        0.000001,
        if (is.null(vhet)) 0.000001 else rep(free, n_zv_vars),
        rep(-Inf, n_x_vars + .fd_mu), rep(-Inf, length(z_vars)),
        if (.fd_k) 1e-4
      )
    }
    .fd_lower_ps <- function(differ, start_v) {
      lw <- .fd_lower_ps0(differ, start_v)
      if (.fd_k) lw[length(lw)] <- max(lw[length(lw)], 1e-4)
      lw
    }
    .fd_lower_ps0 <- function(differ, start_v) {
      c(
        .SFA_CONSTANTS$MIN_POSITIVE,
        if (is.null(vhet)) {
          .SFA_CONSTANTS$MIN_POSITIVE
        } else {
          start_v[1L + seq_len(n_zv_vars)] - differ
        },
        start_v[-seq_len(1L + n_zv_vars)] - differ
      )
    }

    differ <- 2

    .fd_pipeline <- function(start_v) {
      opt_bobyqa <- .opt_bobyqa(
        fn = like_fd, start_v = start_v, lower_bobyqa = .fd_lower(-Inf),
        maxit.bobyqa = maxit.bobyqa, bob_tf = TRUE, verbose = verbose
      )
      start_v <- opt_bobyqa$start_v
      bob1 <- opt_bobyqa$bob1

      opt_psoptim <- .opt_psoptim(
        fn = like_fd, start_v = start_v, lower_psoptim = .fd_lower_ps(
          differ,
          start_v
        ),
        rand.psoptim = rand.psoptim,
        upper_psoptim = c(start_v + differ), maxit.psoptim, psopt_tf = PSopt,
        verbose = verbose
      )
      start_v <- opt_psoptim$start_v
      opt00 <- opt_psoptim$opt00

      opt_optim <- .opt_optim(
        fn = like_fd, start_v = start_v, lower_optim = .fd_lower(-Inf),
        upper_optim = c(start_v + differ), maxit.optim = maxit.optim,
        opt.TF = optHessian, method = Method, optHessian = optHessian,
        verbose = verbose
      )
      start_v <- opt_optim$start_v
      opt <- opt_optim$opt

      if (optHessian == FALSE && PSopt == FALSE) opt <- .as_optim(bob1)
      if (optHessian == FALSE && PSopt == TRUE) opt <- opt00
      list(opt = opt, start_v = start_v)
    }
    .fd_start0 <- start_v
    .fd_fit <- .fd_pipeline(start_v)
    .fd_ms <- NULL
    if (.ms_k > 0L) {
      .fd_ms <- .fd_multistart(
        .fd_fit, .fd_pipeline, like_fd, .ms_k, .fd_start0,
        .Zu, n_zv_vars, n_x_vars,
        has_mu = .fd_mu, i_shape = if (.fd_k) length(.fd_start0)
      )
      .fd_fit <- .fd_ms$fit
    }
    opt <- .fd_fit$opt
    start_v <- .fd_fit$start_v

    end_time <- .end_time(start_time)

    ## TE Measurements: ui's
    .nzv <- n_zv_vars
    NX <- n_x_vars + 1L + .fd_mu + .nzv
    NZ1 <- NX + 1L
    NZ2 <- NX + n_z_vars
    beta <- opt$par[(1L + .fd_mu + .nzv) + seq_len(n_x_vars)]
    delta <- opt$par[NZ1:NZ2]
    sigu2 <- opt$par[1]
    sigv2 <- if (is.null(vhet)) opt$par[2] else NA_real_
    .sv2_hat <- if (is.null(vhet)) {
      NULL
    } else {
      .fd_sv2(opt$par[1L +
        seq_len(.nzv)])
    }
    mu <- if (.fd_mu) opt$par[2L + .nzv] else 0
    u_hat <- rep(0, sum(t))
    exp_u_hat <- rep(0, sum(t))
    h_hat <- exp(as.matrix(data.frame(subset(data, select = z_vars))) %*% delta)

    ## eps_t/eps_h/SIG/sig_star2/mu_star below do not depend on `tt` at all
    ## (only the final u_hat[num] line does, via h_hat[num]).
    for (i in seq_len(N)) {
      eps_t <- Y_diff[[i]]

      ## `beta` and `delta` are the SAME vectors h_hat is built from.
      for (qq in seq_len(n_x_vars)) {
        eps_t <- eps_t - beta[qq] * data_i_vars_diff[[i]][, qq]
      }

      ## eps_h is diff(exp(z'delta)), formed EXACTLY as like.fd() forms it.
      eps_h <- rep(0, t[i])
      for (qq in seq_len(n_z_vars)) {
        eps_h <- eps_h + delta[qq] * as.numeric(data_z_vars[[i]][, qq])
      }
      eps_h <- diff(exp(eps_h), lag = 1)

      eps_t <- eps_t * inefdec_n
      SIG <- if (is.null(vhet)) {
        sigv2 * SIGMA[[i]]
      } else {
        .fd_dvar(.sv2_hat[.firm_r[[i]]])
      }
      SIGi <- qr.solve(SIG)
      if (.fd_k) {
        ## u* | e_i is a gamma tilted by exp(-c u - a u^2 / 2); its moments
        ## are integral ratios.
        .pr <- FALSE
        .a <- as.numeric(t(eps_h) %*% SIGi %*% eps_h)
        .b <- as.numeric(t(eps_t) %*% SIGi %*% eps_h) + 1 / sqrt(sigu2)
        .shp <- opt$par[length(opt$par)]
        .l0 <- .fd_log_gamma_int(.a, .b, .shp)
        .eu <- exp(.fd_log_gamma_int(.a, .b, .shp + 1) - .l0)
      } else if (identical(fd_udist, "exponential")) {
        ## u* | e_i is N(-(c + 1/sigma_u)/a, 1/a) truncated at 0; with a = 0
        ## it is the prior.
        .a <- as.numeric(t(eps_h) %*% SIGi %*% eps_h)
        .pr <- .a <= 0
        sig_star2 <- if (.pr) Inf else 1 / .a
        mu_star <- if (.pr) {
          NA_real_
        } else {
          -(as.numeric(t(eps_t) %*% SIGi %*% eps_h) + 1 / sqrt(sigu2)) *
            sig_star2
        }
      } else {
        .pr <- FALSE
        sig_star2 <- (t(eps_h) %*% SIGi %*% eps_h + (1 / sigu2))^-1
        mu_star <- ((mu / sigu2) - t(eps_t) %*% SIGi %*% eps_h) * sig_star2
      }

      for (tt in seq_len(t[i])) {
        num <- if (i > 1) {
          cumsum(t)[i - 1] + tt
        } else {
          tt
        }
        if (.fd_k) {
          u_hat[num] <- h_hat[num] * .eu
          exp_u_hat[num] <- exp(
            .fd_log_gamma_int(.a, .b + h_hat[num], .shp) - .l0
          )
          next
        }
        if (.pr) {
          u_hat[num] <- h_hat[num] * sqrt(sigu2)
          exp_u_hat[num] <- 1 / (1 + h_hat[num] * sqrt(sigu2))
          next
        }
        u_hat[num] <- h_hat[num] * .jlms_u(
          as.numeric(mu_star),
          sqrt(as.numeric(sig_star2))
        )
        ## E[exp(-h_it u*_i) | e_i], Battese-Coelli under the u* posterior,
        ## not exp(-E[u_it | e_i]) (A99).
        exp_u_hat[num] <- .te_battese_coelli(
          h_hat[num] * as.numeric(mu_star),
          h_hat[num] * sqrt(as.numeric(sig_star2))
        )
      }
    }

    .ft <- .psfm_fill_out(out, opt, optHessian, model_name,
      unusable = .hessian_unusable(opt$hessian),
      inverse = function(h,
                         units) {
        if (is.null(units)) qr.solve(h) else .solve_hessian(h, units)
      },
      lower = .unit_box(.fd_lower(-Inf), opt$par, .units(
        like_fd,
        length(opt$par)
      )),
      units = .units(like_fd, length(opt$par))
    )
    out <- .ft$out
    .sm <- .ft$sm
    results <- list(
      t(out), c(opt), end_time, start_v, model_name, formula,
      u_hat, h_hat, exp_u_hat, data, .out_row(out, "par"), .out_row(
        out,
        "st_err"
      ), .out_row(out, "t-val"), call
    )
    class(results) <- "sfareg"
    names(results) <- c(
      "out", "opt", "total_time", "start_v", "model_name",
      "formula", "u_hat", "h_hat", "exp_u_hat", "data", "coefficients",
      "std.errors", "t.values", "call"
    )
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
    if (!is.null(.ft$se_at_bound)) results$se_at_bound <- .ft$se_at_bound
    if (isTRUE(keep_objective)) {
      results$objective <- like_fd
      results$n_units <- N
    }
    if (!is.null(.fd_ms)) {
      results$multistart <- list(
        starts = .fd_ms$starts, chosen = .fd_ms$chosen,
        start_points = .fd_ms$start_points
      )
    }
    if (!identical(fd_udist, "tnormal")) results$fd_udist <- fd_udist
    return(results)
  }
  if (model_name %in% c("GTRE_SEQ1", "GTRE_SEQ2")) {
    .seq_gid <- match(data[, individual], unique(data[, individual]))
    ## The frontier's own residual, production-oriented.
    .seq_resid <- function(b0) {
      nm <- setdiff(x_vars_vec, "(Intercept)")
      xb <- as.matrix(data[, nm, drop = FALSE]) %*% beta_hat[nm]
      inefdec_n * as.numeric(data[, y_var] - (if (is.na(b0)) 0 else b0) - xb)
    }
  }
  if (model_name == "GTRE_SEQ1") {
    start_time <- .start_time()
    .gtre_seq_finite_t_warning(N, nrow(data), "GTRE_SEQ1")

    ## Sequential Method -- each stage is an ordinary cross-sectional
    ## intercept-only normal-half-normal fit of one composite residual.
    fit_eps <- .fit_nhn_intercept(as.numeric(epsilon_hat),
      inefdec_n = inefdec_n
    )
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
      jac <- tryCatch(numDeriv::jacobian(reparam_gs, p),
        error = function(e) NULL
      )
      vc <- tryCatch(.solve_hessian(fit$hessian)[1:2, 1:2],
        error = function(e) NULL
      )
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
    lambda_ratio <- sigma_u / sigma_v
    Sigma <- sqrt(sigma_u^2 + sigma_v^2)
    beta_0_se <- NA
    gs_eps <- reparam_gs(fit_eps$par[1:2])
    gs_alp <- reparam_gs(fit_alp$par[1:2])
    gamma_uv <- gs_eps[["gamma"]]
    sigmaSq_uv <- gs_eps[["sigmaSq"]]
    gamma_hr <- gs_alp[["gamma"]]
    sigmaSq_hr <- gs_alp[["sigmaSq"]]
    se_eps <- gs_se(fit_eps)
    se_alp <- gs_se(fit_alp)
    .no_uv <- .no_composite_variance(sigmaSq_uv, sigmaSq_hr)
    .no_hr <- .no_composite_variance(sigmaSq_hr, sigmaSq_uv)
    if (.no_uv) {
      gamma_uv <- lambda_ratio <- NA_real_
      sigmaSq_uv <- Sigma <- 0
      se_eps[] <- NA_real_
    }
    if (.no_hr) {
      gamma_hr <- NA_real_
      sigmaSq_hr <- 0
      se_alp[] <- NA_real_
    }
    .warn_no_composite_variance("GTRE_SEQ1", .no_uv, .no_hr)
    gamma_uv_se <- se_eps[1]
    sigma_sq_uv_se <- se_eps[2]
    gamma_hr_se <- se_alp[1]
    sigma_sq_hr_se <- se_alp[2]

    other_parms <- as.matrix(c(lambda_ratio, Sigma, beta_0))
    rownames(other_parms) <- c("lambda", "sigma", "beta_0")
    start_v <- unname(c(gamma_uv, sigmaSq_uv, gamma_hr, sigmaSq_hr, beta_hat))
    out <- matrix(0, nrow = 3, ncol = length(start_v))
    rownames(out) <- c("par", "st_err", "t-val")
    .out_cols(out) <- if (isTRUE(intercept == 0)) {
      c("gamma_uv", "sigmaSq_uv", "gamma_hr", "sigmaSq_hr", colnames(data_x))
    } else {
      c(
        "gamma_uv", "sigmaSq_uv", "gamma_hr", "sigmaSq_hr",
        colnames(data_x)[-c(1)]
      )
    }

    end_time <- .end_time(start_time)
    ## Align by NAME, not by position.
    st_err <- c(
      gamma_uv_se, sigma_sq_uv_se, gamma_hr_se, sigma_sq_hr_se,
      .expand_start_se(beta_se_named, colnames(out)[-c(1:4)])
    )
    t_val <- start_v / st_err
    out[1, ] <- start_v
    out[2, ] <- st_err
    out[3, ] <- t_val
    results <- list(
      t(out), end_time, other_parms, model_name, formula, data,
      .out_row(out, "par"), .out_row(out, "st_err"), .out_row(out, "t-val"),
      call
    )
    class(results) <- "sfareg"
    names(results) <- c(
      "out", "total_time", "other_parms", "model_name",
      "formula", "data", "coefficients", "std.errors", "t.values", "call"
    )
    results$inefdec <- isTRUE(inefdec)
    .te <- .gtre_seq_te(
      e = inefdec_n * (as.numeric(epsilon_hat) - exp_u),
      a = inefdec_n * (as.numeric(alpha_hat) - exp_eta),
      resid = .seq_resid(beta_0),
      gid = .seq_gid,
      sig_u = if (.no_uv) 0 else sigma_u, sig_v = if (.no_uv) 0 else sigma_v,
      sig_r = if (.no_hr) 0 else sigma_r, sig_h = if (.no_hr) 0 else sigma_h,
      indiv = unique(as.character(data[, individual]))
    )
    results[c("U", "H", "posterior")] <- .te
    return(results)
  }
  if (model_name == "SSFE") {
    ## Schmidt & Sickles (1984, JBES) fixed-effects (LSDV) stochastic frontier
    ## estimator -- a genuinely different.
    start_time <- .start_time()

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
      u_i <- max(alpha_hat) - alpha_hat
    } else {
      u_i <- alpha_hat - min(alpha_hat)
    }
    ## One value per firm, expanded to one per observation as SSRE does, so
    ## efficiency() and predict() line up with the rows of the data.
    u_hat <- unname(u_i[match(as.character(data[[individual]]), names(u_i))])
    exp_u_hat <- exp(-u_hat)

    end_time <- .end_time(start_time)

    out <- matrix(0, nrow = 3, ncol = length(beta_hat_ss))
    rownames(out) <- c("par", "st_err", "t-val")
    colnames(out) <- x_vars_vec
    out[1, ] <- beta_hat_ss
    out[2, ] <- beta_se_ss
    out[3, ] <- out[1, ] / out[2, ]

    ## No log-likelihood or opt object: SSFE is not maximum likelihood, so
    ## logLik()/AIC()/BIC() return NA with a warning.
    results <- list(
      t(out), end_time, model_name, formula, data, alpha_hat, u_hat, exp_u_hat,
      .out_row(out, "par"), .out_row(out, "st_err"), .out_row(out, "t-val"),
      call
    )
    class(results) <- "sfareg"
    names(results) <- c(
      "out", "total_time", "model_name", "formula", "data", "alpha_hat",
      "u_hat", "exp_u_hat",
      "coefficients", "std.errors", "t.values", "call"
    )
    results$inefdec <- isTRUE(inefdec)
    results$vcov_coef <- .vcov_named(
      tryCatch(stats::vcov(plm_ss), error = function(e) NULL),
      x_vars_vec
    )
    return(results)
  }
  if (model_name %in% c("PL80", "BC92", "K1990", "K1990modified")) {
    ## Time-invariant panel stochastic frontier (Pitt and Lee, 1980, JoE) and
    ## three time-decay generalizations of it.
    start_time <- .start_time()

    time_var <- if (is.null(time)) {
      ave(seq_len(nrow(data)), data[[individual]], FUN = seq_along)
    } else {
      ## data[[time]] can come back as a factor/pseries here.
      .panel_time_numeric(data[[time]])
    }
    ## Periods counted from 1 at the panel's first, so K1990's logistic path
    ## means the same for calendar years as for t = 1..T. BC92 and
    ## K1990modified use only differences of t and are unchanged by this.
    time_min_pl <- min(time_var)
    time_var <- time_var - time_min_pl + 1
    Tref_pl <- max(time_var)

    X_pl <- model.matrix(formula_x, data = data)
    y_pl <- as.numeric(data[[y_var]])
    K_pl <- ncol(X_pl)
    idx_by_firm <- split(seq_len(nrow(data)), data[[individual]], drop = TRUE)
    time_by_firm <- lapply(idx_by_firm, function(idx) time_var[idx])

    ## Number and names of this model's extra (decay) parameters beyond
    ## (sigma_v, sigma_u, beta).
    n_decay <- c(
      PL80 = 0L, BC92 = 1L, K1990 = 2L,
      K1990modified = 2L
    )[[model_name]]
    decay_names <- switch(model_name,
      PL80 = character(0),
      BC92 = "time",
      K1990 = c("b", "c"),
      K1990modified = c("d", "e")
    )

    like_pl <- function(x, per_obs = FALSE) {
      sigma_v <- x[1]
      sigma_u <- x[2]
      beta <- x[3:(2 + K_pl)]
      decay_par <- if (n_decay > 0) {
        x[(3 + K_pl):(2 + K_pl +
          n_decay)]
      } else {
        numeric(0)
      }

      ## The penalty has to keep its length when per-firm contributions are
      ## asked for: estfun() differences this, and a length-1 return next to a
      ## length-N one silently recycles into a nonsense score column.
      .bail <- function() {
        if (isTRUE(per_obs)) {
          rep(
            -1e12 / length(idx_by_firm),
            length(idx_by_firm)
          )
        } else {
          1e12
        }
      }

      if (!all(is.finite(c(
        sigma_v, sigma_u,
        decay_par
      ))) || sigma_v <= 0 || sigma_u <= 0) {
        return(.bail())
      }

      resid_all <- inefdec_n * (y_pl - as.vector(X_pl %*% beta))

      ll_i <- function(idx, t_i) {
        e_i <- resid_all[idx]
        Ti <- length(e_i)
        B_it <- .build_bit(model_name, t_i, Tref_pl, decay_par)
        SSE <- sum(e_i * e_i)
        S1 <- sum(B_it * e_i)
        S2 <- sum(B_it * B_it)
        denom <- pmax(
          S2 * sigma_u * sigma_u + sigma_v * sigma_v,
          .SFA_CONSTANTS$MIN_POSITIVE
        )
        z <- -sigma_u * S1 / (sigma_v * sqrt(denom))
        log(2) - (Ti / 2) * log(2 * pi) - (Ti - 1) * log(sigma_v) - 0.5 *
          log(denom) -
          SSE / (2 * sigma_v * sigma_v) + sigma_u * sigma_u * S1 * S1 / (2 *
            sigma_v * sigma_v * denom) +
          pnorm(z, log.p = TRUE)
      }
      ll_vec <- mapply(ll_i, idx_by_firm, time_by_firm)
      if (isTRUE(per_obs)) {
        ## Positive, full length, non-finite floored rather than dropped --
        ## the score matrix needs one row per firm in firm order.
        ll_vec[!is.finite(ll_vec)] <- -sqrt(.SFA_CONSTANTS$MAX_VALUE /
          length(ll_vec))
        return(unname(ll_vec))
      }
      ll_vec[!is.finite(ll_vec)] <- -.SFA_CONSTANTS$NONFINITE_PENALTY /
        length(ll_vec)
      -sum(ll_vec)
    }

    like_pl <- .with_units(like_pl, c(.uy, .uy, .unit_beta(X_pl, .uy), rep(
      1,
      n_decay
    )))

    ## Starting values: OLS beta, and the residual variance split evenly
    ## between sigma_u^2 and sigma_v^2.
    ols_pl <- lm.fit(X_pl, y_pl)
    resid_var <- max(
      mean((inefdec_n * ols_pl$residuals)^2),
      .SFA_CONSTANTS$MIN_POSITIVE
    )
    ## sigma_u starts ABOVE sigma_v rather than at an equal split of the
    ## residual variance.
    start_v <- c(
      sqrt(resid_var) / 2, sqrt(resid_var), unname(coef(ols_pl)),
      rep(0, n_decay)
    )
    n_par <- length(start_v)
    if (isTRUE(is.numeric(start_val))) {
      ## In the optimizer's layout: sigma_v, sigma_u, beta, then the decay.
      if (length(start_val) != n_par) {
        stop("psfm(model_name = \"", model_name, "\"): `start_val` needs ",
          n_par,
          " values (sigma_v, sigma_u, the ", K_pl, " frontier coefficients",
          if (n_decay) paste0(", ", paste(decay_names, collapse = ", ")),
          "), not ",
          length(start_val), ".",
          call. = FALSE
        )
      }
      start_v <- as.numeric(start_val)
    }

    lower_pl <- c(
      .SFA_CONSTANTS$MIN_POSITIVE, .SFA_CONSTANTS$MIN_POSITIVE,
      rep(-Inf, n_par - 2)
    )

    ## The four-stage search, from `sv` on objective `fn`.
    .run_pl <- function(fn, sv) {
      lo <- lower_pl[seq_along(sv)]
      sv <- .opt_nlminb(
        fn = fn, start_v = sv, lower_nlminb = lo,
        maxit.nlminb = maxit.nlminb, nlminb_tf = TRUE, verbose = verbose
      )$start_v
      opt_bobyqa <- .opt_bobyqa(
        fn = fn, start_v = sv, lower_bobyqa = lo,
        maxit.bobyqa = maxit.bobyqa, bob_tf = TRUE, verbose = verbose
      )
      sv <- opt_bobyqa$start_v
      differ <- 2
      opt_psoptim <- .opt_psoptim(
        fn = fn, sv, lower_psoptim = c(rep(
          .SFA_CONSTANTS$MIN_POSITIVE,
          2
        ), sv[-c(1:2)] - differ),
        rand.psoptim = rand.psoptim,
        upper_psoptim = c(sv + differ), maxit.psoptim = maxit.psoptim,
        psopt_tf = PSopt, verbose = verbose
      )
      sv <- opt_psoptim$start_v
      opt_optim <- .opt_optim(
        fn = fn, start_v = sv, lower_optim = lo,
        upper_optim = rep(Inf, length(sv)),
        maxit.optim = maxit.optim, opt.TF = TRUE, method = Method,
        optHessian = optHessian, verbose = verbose
      )
      opt <- opt_optim$opt
      if (optHessian == FALSE && PSopt == FALSE) {
        opt <- .as_optim(opt_bobyqa$bob1)
      }
      if (optHessian == FALSE && PSopt == TRUE) {
        opt <- opt_psoptim$opt00
      }
      list(opt = opt, start_v = opt_optim$start_v)
    }
    .fit_pl <- .run_pl(like_pl, start_v)
    ## The decay models nest PL80 (B_it constant): fit it and rerun from it,
    ## keeping that fit only if better (#286).
    if (n_decay > 0 && !isTRUE(is.numeric(start_val))) {
      .null <- rep(0, n_decay)
      .b0 <- .build_bit(model_name, 1, Tref_pl, .null)
      .fn0 <- .with_units(
        function(x, ...) like_pl(c(x, .null), ...),
        .units(like_pl, n_par)[seq_len(n_par - n_decay)]
      )
      .p0 <- tryCatch(.run_pl(.fn0, start_v[seq_len(n_par - n_decay)]),
        error = function(e) NULL
      )
      if (!is.null(.p0)) {
        .q <- .p0$opt$par
        .s0 <- c(.q[1], .q[2] / .b0, .q[-(1:2)], .null)
        .f2 <- tryCatch(.run_pl(like_pl, .s0), error = function(e) NULL)
        if (!is.null(.f2) && isTRUE(like_pl(.f2$opt$par) <
          like_pl(.fit_pl$opt$par) - 1e-6)) {
          .fit_pl <- .f2
        }
      }
    }
    opt <- .fit_pl$opt
    start_v <- .fit_pl$start_v

    par_hat <- opt$par
    sigma_v_hat <- par_hat[1]
    sigma_u_hat <- par_hat[2]
    beta_hat_pl <- par_hat[3:(2 + K_pl)]
    decay_hat <- if (n_decay > 0) {
      par_hat[(3 + K_pl):(2 + K_pl +
        n_decay)]
    } else {
      numeric(0)
    }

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
    .out_cols(out) <- par_names
    out[1, ] <- reparam(par_hat)

    ## Built here rather than inside the st_err branch below, because vcov()
    ## needs it too.
    jac_rep <- tryCatch(numDeriv::jacobian(reparam, par_hat),
      error = function(e) NULL
    )

    st_err <- if (.hessian_unusable(opt$hessian) || optHessian == FALSE) {
      rep(NA, length(par_names))
    } else {
      vc <- tryCatch(.solve_hessian(opt$hessian), error = function(e) NULL)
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
    u_hat <- exp_u_hat
    for (nm in names(idx_by_firm)) {
      idx <- idx_by_firm[[nm]]
      t_i <- time_by_firm[[nm]]
      e_i <- resid_hat_all[idx]
      B_it <- .build_bit(model_name, t_i, Tref_pl, decay_hat)
      S1 <- sum(B_it * e_i)
      S2 <- sum(B_it * B_it)
      denom <- pmax(
        S2 * sigma_u_hat^2 + sigma_v_hat^2,
        .SFA_CONSTANTS$MIN_POSITIVE
      )
      sigma_star2 <- (sigma_v_hat^2 * sigma_u_hat^2) / denom
      sigma_star <- sqrt(sigma_star2)
      mu_star <- -sigma_star2 * S1 / sigma_v_hat^2
      exp_u_hat[idx] <- .te_battese_coelli(B_it * mu_star, B_it * sigma_star)
      u_hat[idx] <- .jlms_u(B_it * mu_star, B_it * sigma_star)
    }

    end_time <- .end_time(start_time)

    results <- list(
      t(out), opt, end_time, model_name, formula, data, exp_u_hat,
      .out_row(out, "par"), .out_row(out, "st_err"), .out_row(out, "t-val"),
      call
    )
    class(results) <- "sfareg"
    names(results) <- c(
      "out", "opt", "total_time", "model_name", "formula", "data", "exp_u_hat",
      "coefficients", "std.errors", "t.values", "call"
    )
    results$inefdec <- isTRUE(inefdec)
    results$u_hat <- u_hat ## E[B_it u_i | e_i] (#255)
    ## The row keeps frontier's name "time"; this is the same row as "eta".
    if (model_name == "BC92") results$eta <- t(out)["time", ]
    ## The panel index as the likelihood read it, for
    ## predict(type = "efficiency", newdata =).
    ## time_map ties each period label to the index the likelihood used, and
    ## Ti_own keeps each firm's last period for K1990modified.
    id_chr_pl <- as.character(data[[individual]])
    results$panel_index <- list(
      individual = individual, time = time, time_min = time_min_pl,
      Tref = Tref_pl,
      time_map = if (!is.null(time)) {
        lab <- as.character(data[[time]])
        keep <- !duplicated(lab)
        stats::setNames(time_var[keep], lab[keep])
      },
      Ti_own = tapply(time_var, id_chr_pl, max)
    )
    if (!is.null(jac_rep)) results$par_scale <- jac_rep
    if (isTRUE(keep_objective)) {
      results$objective <- like_pl
      results$n_units <- length(idx_by_firm)
    }
    return(results)
  }
  if (model_name == "GTRE_SEQ2") {
    start_time <- .start_time()
    .gtre_seq_finite_t_warning(N, nrow(data), "GTRE_SEQ2")
    ## Sequential Method following 1995 paper: invert the second and third
    ## moments of alpha_hat and epsilon_hat. The moment inversion lives in
    ## .gtre_two_step() so GTRE_FML can seed its FIML search from the same
    ## decomposition.
    .ts <- .gtre_two_step(epsilon_hat, alpha_hat, beta_0_st, inefdec_n)
    gamma_uv <- .ts$gamma_uv
    gamma_hr <- .ts$gamma_hr
    sigmaSq_uv <- .ts$sigmaSq_uv
    sigmaSq_hr <- .ts$sigmaSq_hr
    beta_0 <- .ts$beta_0

    ## Delta-method SEs for the moment inversion (see .gtre_two_step_se).
    .se5 <- .gtre_two_step_se(
      ## in the production orientation, as .gtre_two_step() takes them
      inefdec_n * as.numeric(epsilon_hat), inefdec_n * as.numeric(alpha_hat),
      ## lengths of the two series, not nrow(data)/N: the starting-value
      ## design can drop incomplete rows, and n enters the moment variances.
      n_eps = length(as.numeric(epsilon_hat)),
      n_alp = length(as.numeric(alpha_hat)),
      beta_se1 = if (length(beta_se)) beta_se[1] else NA_real_
    )
    gamma_uv_se <- .se5[["gamma_uv"]]
    sigma_sq_uv_se <- .se5[["sigmaSq_uv"]]
    gamma_hr_se <- .se5[["gamma_hr"]]
    sigma_sq_hr_se <- .se5[["sigmaSq_hr"]]
    beta_0_se <- .se5[["beta_0"]]

    start_v <- if (is.na(beta_0_st)) {
      unname(c(gamma_uv, sigmaSq_uv, gamma_hr, sigmaSq_hr, beta_hat))
    } else {
      unname(c(gamma_uv, sigmaSq_uv, gamma_hr, sigmaSq_hr, beta_0, beta_hat))
    }
    end_time <- .end_time(start_time)
    out <- matrix(0, nrow = 3, ncol = length(start_v))
    rownames(out) <- c("par", "st_err", "t-val")
    .out_cols(out) <- if (isTRUE(intercept == 0)) {
      c("gamma_uv", "sigmaSq_uv", "gamma_hr", "sigmaSq_hr", colnames(data_x))
    } else {
      c("gamma_uv", "sigmaSq_uv", "gamma_hr", "sigmaSq_hr", colnames(data_x))
    }

    ## Name-aligned for the same reason as GTRE_SEQ1 above.
    st_err <- if (is.na(beta_0_st)) {
      c(
        gamma_uv_se, sigma_sq_uv_se, gamma_hr_se, sigma_sq_hr_se,
        .expand_start_se(beta_se_named, colnames(out)[-c(1:4)])
      )
    } else {
      c(
        gamma_uv_se, sigma_sq_uv_se, gamma_hr_se, sigma_sq_hr_se, beta_0_se,
        .expand_start_se(beta_se_named, colnames(out)[-c(1:5)])
      )
    }
    t_val <- start_v / st_err
    out[1, ] <- start_v
    out[2, ] <- st_err
    out[3, ] <- t_val

    ## look at individual sigmas
    sd_u <- sqrt(gamma_uv * sigmaSq_uv)
    sd_v <- sqrt((1 - gamma_uv) * sigmaSq_uv)
    sd_h <- sqrt(gamma_hr * sigmaSq_hr)
    sd_r <- sqrt((1 - gamma_hr) * sigmaSq_hr)
    .no_uv <- .no_composite_variance(sigmaSq_uv, sigmaSq_hr)
    .no_hr <- .no_composite_variance(sigmaSq_hr, sigmaSq_uv)
    if (.no_uv) sd_u <- sd_v <- 0
    if (.no_hr) sd_h <- sd_r <- 0
    .warn_no_composite_variance("GTRE_SEQ2", .no_uv, .no_hr)
    ## Was sigma_u/sigma_v -- the start_panel() values from a DIFFERENT
    ## (likelihood) decomposition, reported beside SEQ2's own moment sigmas.
    lambda_ratio <- if (.no_uv) NA_real_ else sd_u / sd_v
    Sigma <- sqrt(sigmaSq_uv)

    other_parms <- as.matrix(c(
      sd_u, sd_v, sd_h, sd_r, lambda_ratio,
      Sigma
    ))
    rownames(other_parms) <- c(
      "sigma_u", "sigma_v", "sigma_h", "sigma_r",
      "lambda", "sigma"
    )

    results <- list(
      t(out), end_time, other_parms, model_name, formula, data,
      .out_row(out, "par"), .out_row(out, "st_err"), .out_row(out, "t-val"),
      call
    )
    class(results) <- "sfareg"
    names(results) <- c(
      "out", "total_time", "other_parms", "model_name",
      "formula", "data", "coefficients", "std.errors", "t.values", "call"
    )
    results$inefdec <- isTRUE(inefdec)
    ## .gtre_two_step() leaves mean-zero series, so step 3 subtracts the means.
    .te <- .gtre_seq_te(
      e = inefdec_n * as.numeric(epsilon_hat) - sqrt(2 / pi) * sd_u,
      a = inefdec_n * as.numeric(alpha_hat) - sqrt(2 / pi) * sd_h,
      resid = .seq_resid(beta_0),
      gid = .seq_gid, sig_u = sd_u, sig_v = sd_v, sig_r = sd_r, sig_h = sd_h,
      indiv = unique(as.character(data[, individual]))
    )
    results[c("U", "H", "posterior")] <- .te
    results
  } else {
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
      stop("psfm(model_name = \"", mn, "\"): `start_val` has length ",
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

## log(exp(z^2 / 2) Phi(z)), with the asymptotic series below z = -40 where
## the two terms cancel.
.fd_log_mills <- function(z) {
  if (!is.finite(z) || z > -40) {
    return(z * z / 2 + stats::pnorm(z, log.p = TRUE))
  }
  w <- 1 / (z * z)
  -0.5 * log(2 * pi) - log(-z) + log1p(w * (-1 + w * (3 + w * (-15 + 105 * w))))
}

## log of the integral over u > 0 of u^(k-1) exp(-b u - a u^2 / 2): 20-node
## Gauss-Legendre in log u, on panels doubling out from the mode.
.fd_log_gamma_int <- function(a, b, k) {
  if (!is.finite(a) || !is.finite(b) || !is.finite(k) || k <= 0 || a < 0) {
    return(NaN)
  }
  if (a == 0 && b <= 0) {
    return(Inf)
  }
  sq <- sqrt(b * b + 4 * a * k)
  y <- if (b >= 0) 2 * k / (b + sq) else (sq - b) / (2 * a)
  xs <- log(y)
  s <- 1 / sqrt(y * sq)
  psi <- function(x) {
    e <- exp(x)
    k * x - b * e - a * e * e / 2
  }
  ps <- psi(xs)
  jl <- min(40L, ceiling(log2(1 + 50 / (k * s))) + 1L)
  jr <- min(40L, ceiling(log2(1 + 8 / s)) + 2L)
  ed <- c(-(2^(jl:1) - 1), 0, 2^(1:jr) - 1)
  gl <- .gauss_legendre_01(20L)
  w <- rep(diff(ed), each = 20L)
  v <- psi(xs + s * (rep(ed[-length(ed)], each = 20L) + w * gl$nodes)) - ps
  v[!is.finite(v)] <- -Inf
  log(s * sum(w * gl$weights * exp(v))) + ps
}

## FD: log of the integral over u* of exp(-c u - a u^2 / 2) f(u), for the
## half-normal (scale sqrt(s2)), the exponential (mean sqrt(s2)) and the gamma
## (scale sqrt(s2), shape k).
.fd_u_term <- function(fd_udist, a, c, s2, k = NULL) {
  if (identical(fd_udist, "gamma")) {
    th <- sqrt(s2)
    return(.fd_log_gamma_int(a, c + 1 / th, k) - lgamma(k) - k * log(th))
  }
  if (identical(fd_udist, "hnormal")) {
    ss2 <- 1 / (a + 1 / s2)
    return(0.5 * log(ss2 / s2) + log(2) + .fd_log_mills(-c * sqrt(ss2)))
  }
  sig <- sqrt(s2)
  b <- c + 1 / sig
  if (a <= 0) {
    return(if (b > 0) -log(b * sig) else -Inf)
  }
  0.5 * log(2 * pi / a) + .fd_log_mills(-b / sqrt(a)) - log(sig)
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
.fd_multistart <- function(fit0, pipeline, fn, k, start0, Zu, nzv, nx,
                           has_mu = TRUE, i_shape = NULL) {
  par <- fit0$opt$par
  i_mu <- 2L + nzv
  i_d <- 1L + has_mu + nzv + nx + seq_len(ncol(Zu))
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
  g3 <- if (has_mu) {
    c(-1, 0, 0.5) * sqrt(s0)
  } else if (!is.null(i_shape)) {
    c(0.5, 1, 2)
  } else {
    0
  }
  for (su2 in c(0.3, 1, 3) * s0) {
    for (mu in g3) {
      for (d in deltas) {
        p <- par
        p[1L] <- su2
        if (has_mu) p[i_mu] <- mu
        if (!is.null(i_shape)) p[i_shape] <- mu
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
