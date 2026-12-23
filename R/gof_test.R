## Goodness of fit for the assumed inefficiency distribution.

## Two-sided KS distance between the PIT values and uniform.
.gof_ks <- function(pit) {
  n <- length(pit)
  p <- sort(pit)
  max(max((1:n) / n - p), max(p - (0:(n - 1)) / n))
}

## Pearson statistic on EQUIPROBABLE cells: bin the PIT on (0,1) into k equal
## bins, so every expected count is n/k by construction and no cell can be
## sparse enough to invalidate the approximation.
.gof_chisq <- function(pit, cells) {
  n <- length(pit)
  O <- tabulate(pmin(cells, pmax(1L, ceiling(pit * cells))), nbins = cells)
  E <- n / cells
  sum((O - E)^2 / E)
}

## Goodness-of-fit test for the assumed inefficiency distribution.
gof_test <- function(object, data = NULL, test = c("ks", "chisq"),
                     null = c("bootstrap", "asymptotic"), B = 199,
                     cells = 10, seed = NULL) {
  if (!inherits(object, "sfareg")) {
    stop("`object` must be an \"sfareg\" fit.", call. = FALSE)
  }
  test <- match.arg(test, several.ok = TRUE)
  null <- match.arg(null)
  env <- parent.frame()
  mn <- object$model_name
  ## Variance determinants make the composed error differ by observation, and
  ## the CDF below is the homoskedastic one: refuse rather than fail somewhere
  ## inside it on a missing "lambda".
  if (!is.null(object$het) || !is.null(object$z_spec) ||
    !is.null(object$v_spec) ||
    !is.null(object$mu_spec) || !is.null(object$s_spec)) {
    stop("gof_test(): implemented for homoskedastic fits only. This fit ",
      "models ",
      "its variances or the mean of u with determinants (uhet, vhet, muhet, ",
      "scaling or a _Z model), so its composed error has a different ",
      "distribution for every observation.",
      call. = FALSE
    )
  }
  par <- object$out[, "par"]
  inefdec <- .sfa_inefdec(object)
  if (is.null(data)) data <- object[["data", exact = TRUE]]
  if (is.null(data)) {
    data <- tryCatch(eval(object$call$data, envir = parent.frame()),
      error = function(e) NULL
    )
  }
  if (is.null(data)) {
    stop("gof_test() needs the data the model was fitted to, and it could not ",
      "be recovered from the fit. Pass `data =`.",
      call. = FALSE
    )
  }
  data <- as.data.frame(data)
  data <- .sfa_complete_rows(object, data)
  eps <- .sfa_eps_hat(object, data)
  n <- length(eps)
  if (length(cells) != 1L || !is.finite(cells) || cells < 3 || cells > n / 5) {
    stop("gof_test(): `cells` must be a single number in [3, n/5].",
      call. = FALSE
    )
  }

  pit <- pcomposed_model(eps, mn, par, inefdec = inefdec)
  stat <- c(ks = .gof_ks(pit), chisq = .gof_chisq(pit, cells))[test]

  ## Number of estimated parameters that shape the composed error: everything
  ## except the frontier slopes. The intercept counts, because it locates eps.
  m <- .n_shape_par(mn) + 1L

  if (identical(null, "asymptotic")) {
    p <- rep(NA_real_, length(stat))
    names(p) <- names(stat)
    if ("chisq" %in% test) {
      df <- cells - 1L - m
      if (df < 1L) {
        stop("gof_test(): ", cells, " cells leaves ", df, " degrees of ",
          "freedom ",
          "after ", m, " estimated parameters. Use more cells.",
          call. = FALSE
        )
      }
      p[["chisq"]] <- stats::pchisq(stat[["chisq"]],
        df = df,
        lower.tail = FALSE
      )
    }
    if ("ks" %in% test) {
      ## Deliberately NOT the Kolmogorov distribution.
      warning("gof_test(): there is no valid asymptotic null for the KS ",
        "statistic once the parameters are estimated (Bai 2003 is not ",
        "implemented). Returning NA; use null = \"bootstrap\".",
        call. = FALSE
      )
    }
    out <- data.frame(
      test = names(stat), statistic = unname(stat),
      null = ifelse(names(stat) == "chisq", paste0(
        "chi2(", cells - 1L - m,
        ")"
      ), "none"),
      p.value = unname(p), B = NA_integer_, stringsAsFactors = FALSE
    )
    attr(out, "note") <- paste0(
      "The chi-square p-value uses the MLE with (k-1-m) degrees of freedom, ",
      "but that reference distribution belongs to the minimum-chi-square ",
      "estimator. With the MLE the test rejects too often. ",
      "Prefer null = \"bootstrap\"."
    )
    rownames(out) <- NULL
    return(out)
  }

  ## Parametric bootstrap. The point is to copy the estimation step exactly:
  ## each replication re-estimates and forms ITS OWN residuals, so the effect
  ## of using eps-hat rather than eps is reproduced rather than assumed away.
  if (!is.null(seed)) {
    st <- .rng_snapshot()
    on.exit(.rng_restore(st), add = TRUE)
    set.seed(seed)
  }
  fx <- stats::formula(Formula::Formula(object$formula), lhs = 1, rhs = 1)
  boot_formula <- .plain_response(object$formula)
  yname <- .response_name(boot_formula)
  X <- stats::model.matrix(fx, data = data)
  ix <- .frontier_index(colnames(X), names(par))
  fitted_part <- as.numeric(X[, names(ix), drop = FALSE] %*% par[ix])
  sgn <- if (inefdec) 1 else -1
  ## The rest of the fit's own call -- estimator, robust divergence and its
  ## tuning, weights, ... -- so that each replication is estimated the way the
  ## fit was. Evaluated once, here, where the objects it names are visible.
  extra <- .gof_refit_args(object, env)

  boot <- matrix(NA_real_, B, length(stat), dimnames = list(NULL, names(stat)))
  for (b in seq_len(B)) {
    db <- data
    db[[yname]] <- fitted_part + sgn * .composed_rgen(n, mn, par)
    fb <- tryCatch(suppressWarnings(do.call(sfm, c(list(boot_formula,
      model_name = mn, data = db, inefdec = inefdec
    ), extra))), error = function(e) NULL)
    if (is.null(fb)) next
    eb <- tryCatch(.sfa_eps_hat(fb, db), error = function(e) NULL)
    if (is.null(eb)) next
    pb <- tryCatch(pcomposed_model(eb, mn, fb$out[, "par"], inefdec = inefdec),
      error = function(e) NULL
    )
    if (is.null(pb) || !all(is.finite(pb))) next
    boot[b, ] <- c(ks = .gof_ks(pb), chisq = .gof_chisq(pb, cells))[names(stat)]
  }
  ok <- colSums(!is.na(boot))
  ## The +1s make the p-value the standard bootstrap one, which can never be
  ## exactly zero -- a p-value of 0 from B draws is a statement B cannot
  ## support.
  p <- vapply(seq_along(stat), function(j) {
    bj <- boot[, j][!is.na(boot[, j])]
    if (!length(bj)) NA_real_ else (1 + sum(bj >= stat[j])) / (1 + length(bj))
  }, numeric(1))

  out <- data.frame(
    test = names(stat), statistic = unname(stat),
    null = "parametric bootstrap", p.value = p, B = unname(ok),
    stringsAsFactors = FALSE
  )
  attr(out, "boot") <- boot
  rownames(out) <- NULL
  out
}

## The fit's call arguments other than the ones gof_test() sets itself,
## evaluated in the caller's frame.
.gof_refit_args <- function(object, env) {
  cl <- object$call
  if (!is.call(cl)) {
    return(list())
  }
  a <- as.list(cl)[-1L]
  if (is.null(names(a))) {
    return(list())
  }
  ## cols_boot would run a bootstrap inside every replication, for standard
  ## errors this test never reads.
  a <- a[!names(a) %in% c(
    "", "formula", "data", "model_name", "inefdec",
    "verbose", "keep_objective", "cols_boot", "rand.cols"
  )]
  ## These define the estimator; the rest only steer the optimizer.
  defining <- c(
    "estimator", "robust", "c_mlqe", "eta", "alpha", "weights",
    "wscale", "integration", "Nsim", "sim_type", "antithetics", "sim_burn",
    "sim_scrambling", "sim_prime", "sim_seed", "upper"
  )
  out <- list()
  for (nm in names(a)) {
    v <- tryCatch(eval(a[[nm]], env), error = function(e) e)
    if (inherits(v, "error") && !nm %in% defining) next
    if (inherits(v, "error")) {
      stop("gof_test(): could not evaluate the fit's `", nm, "` argument (",
        conditionMessage(v), "). Each bootstrap replication refits the model ",
        "with the fit's own arguments, so call gof_test() where the objects ",
        "named in the fit's call are visible.",
        call. = FALSE
      )
    }
    out[nm] <- list(v)
  }
  out
}

## How many parameters shape the composed error, apart from the frontier.
.n_shape_par <- function(model_name) {
  switch(model_name,
    "NHN" = ,
    "NE" = ,
    "NR" = ,
    "NU" = ,
    "NGE" = 2L,
    "NTN" = ,
    "NLN" = ,
    "NW" = ,
    "NG" = ,
    "NNAK" = ,
    "TSL" = ,
    "THT" = ,
    "tHN" = 3L,
    2L
  )
}
