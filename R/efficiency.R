## efficiency(): the three point predictors, on either scale of y.

## Mode of the posterior of u given the composed residual.
.u_mode <- function(mu_star) pmax(mu_star, 0)

## NNAK posterior: u^(2m-1) exp(-m u^2/sig_u^2 - (e+u)^2/(2 sig_v^2)) on u > 0.
## For m >= 1/2 its only stationary point is the positive root of A u^2 + B u -
## C.
.u_mode_nnak <- function(object) {
  par <- unname(object$coefficients)
  sig_v <- par[1]
  sig_u <- par[2]
  m <- par[3]
  cost <- .is_cost_fit(object)
  if (is.na(cost)) {
    stop(.cost_fit_unknown("efficiency(type = \"mode\")"),
      call. = FALSE
    )
  }
  e <- (if (cost) -1 else 1) * as.numeric(stats::residuals(object))
  sp <- object$shape_spec
  if (!is.null(sp)) {
    cl <- .SFA_CONSTANTS$EXP_CLIP_UPPER / 4
    m <- m * exp(pmin(pmax(as.numeric(sp$Z %*% sp$delta), -cl), cl))
  }
  m <- rep_len(m, length(e))
  A <- 2 * m / sig_u^2 + 1 / sig_v^2
  B <- e / sig_v^2
  C <- 2 * m - 1
  low <- which(m < 0.5)
  if (length(low)) {
    ## Below 1/2 the density is unbounded at u = 0; count the interior local
    ## maxima.
    inner <- sum(B[low] < 0 & B[low]^2 + 4 * A[low] * C[low] > 0, na.rm = TRUE)
    stop("efficiency(type = \"mode\"): this NNAK fit has shape mu ",
      if (length(unique(m)) == 1L) {
        paste0("= ", signif(m[1], 4))
      } else {
        paste0(
          "below 1/2 for ", length(low), " of ", length(m),
          " observations"
        )
      },
      ". Below 1/2 the posterior density of u is unbounded at u = 0, so the ",
      "mode is u = 0 (efficiency 1) whatever the residual", if (inner > 0L) {
        paste0(
          ", even where a second, interior peak exists (", inner, " of ",
          length(low), " such observations here)"
        )
      },
      ". Use type = \"bc\", E[exp(-u) | e].",
      call. = FALSE
    )
  }
  s <- sqrt(B^2 + 4 * A * C)
  ifelse(B > 0, 2 * C / (B + s), (s - B) / (2 * A))
}

## The persistent efficiency of a four-component panel fit.
.te_persistent_slot <- function(object) object$H

## E[u | e] as the fit stores it, or rebuilt from its truncated-normal
## posterior; NULL when the fit has neither. Shared by efficiency(type = "jlms")
## and predict(type = "response") so the two cannot disagree about u (A88).
.eff_jlms_u <- function(object) {
  v <- object$u_hat
  if (is.null(v)) v <- object$jlms
  if (is.null(v)) {
    post <- object$u_posterior
    if (!is.null(post) && !is.null(post$mu_star)) {
      v <- .jlms_u(post$mu_star, post$sigma_star)
    }
  }
  if (is.null(v)) NULL else as.numeric(v)
}

## What this fit can actually answer, so the error never advises a `type` that
## has nothing to return either. The old message told a GTRE fit to use
## type = "jlms", where it stores no E[u | e] and fails again.
.eff_nothing_stored <- function(object, type, component) {
  mn <- if (is.null(object$model_name)) "unknown" else object$model_name
  if (identical(component, "persistent")) {
    return(paste0(
      "efficiency(component = \"persistent\"): model_name \"", mn, "\" stores ",
      "no ",
      "persistent efficiency. Only the four-component panel models have one ",
      paste0(
        "(psfm() \"GTRE\" by any estimator, and \"GTRE_Z\"); \"TRE\" and ",
        "\"TRE_Z\" have a "
      ),
      "persistent random effect but no persistent INEFFICIENCY, and every ",
      "cross-sectional model has a single component. Use the default ",
      "component = \"transient\"."
    ))
  }
  have <- c(
    if (!is.null(object$exp_u_hat) || !is.null(object$efficiency) ||
      !is.null(object$Efficiency) || !is.null(object$U)) {
      "\"bc\""
    },
    if (!is.null(object$u_hat) || !is.null(object$jlms) ||
      (!is.null(object$u_posterior) && !is.null(object$u_posterior$mu_star))) {
      "\"jlms\""
    },
    if ((!is.null(object$u_posterior) &&
      !is.null(object$u_posterior$mu_star)) ||
      identical(object$model_name, "NNAK")) {
      "\"mode\""
    }
  )
  paste0(
    "efficiency(type = \"", type, "\"): model_name \"", mn, "\" stores ",
    if (identical(type, "bc")) {
      "no E[exp(-u) | e]."
    } else {
      "neither E[u | e] nor the posterior needed to rebuild it."
    },
    if (length(have)) {
      paste0(
        " This fit can answer type = ", paste(have, collapse = " or "),
        "."
      )
    } else {
      " This fit stores no efficiency predictor at all."
    }
  )
}

## Fits whose fitted() leaves the firm effects out: no level-scale ratio.
.NO_FRONTIER_LEVEL <- c(
  "TFE", "TFE_WMLE", "FD", "SSFE", "CSS", "LS", "KSS", "GTRE_SEQ1"
)

efficiency <- function(object,
                       type = c("bc", "jlms", "mode"),
                       logDepVar = TRUE,
                       newdata = NULL,
                       component = c("transient", "persistent")) {
  if (inherits(object, "npsfareg")) {
    if (identical(match.arg(component), "persistent")) {
      stop("efficiency(component = \"persistent\"): an npsfm() fit has a ",
        "single inefficiency component. Use the default component = ",
        "\"transient\".",
        call. = FALSE
      )
    }
    return(.efficiency_npsfm(object, match.arg(type), logDepVar, newdata))
  }
  if (!inherits(object, "sfareg")) {
    stop("`object` must be an \"sfareg\" or \"npsfareg\" fit.", call. = FALSE)
  }
  type <- match.arg(type)
  if (identical(object$orientation, "input")) {
    if (!isTRUE(logDepVar)) {
      stop("efficiency(logDepVar = FALSE): an input-oriented fit scores ",
        "exp(-eta), the share of the inputs a firm needs, which has no ",
        "level-scale output ratio. Use logDepVar = TRUE.",
        call. = FALSE
      )
    }
    if (identical(type, "mode") && is.null(object$u_posterior)) {
      stop("efficiency(type = \"mode\"): a translog input-oriented fit has no ",
        "closed-form posterior of eta. Use type = \"bc\" or \"jlms\".",
        call. = FALSE
      )
    }
  }
  .component_given <- !missing(component)
  component <- match.arg(component)
  if (length(logDepVar) != 1L || !is.logical(logDepVar) || is.na(logDepVar)) {
    stop("`logDepVar` must be TRUE or FALSE.", call. = FALSE)
  }
  ## newdata only rebuilds the frontier of the FITTED sample; scoring other
  ## observations would need their composed residuals, which this does not form.
  .n_fit <- if (is.null(newdata)) {
    NA
  } else {
    tryCatch(suppressWarnings(stats::nobs(object)), error = function(e) NA)
  }
  if (!is.null(newdata) && isTRUE(is.finite(.n_fit)) && NROW(newdata) !=
    .n_fit) {
    stop("efficiency(): `newdata` has ", NROW(newdata), " rows but the fit ",
      "has ",
      .n_fit, " observations. efficiency() scores the estimation sample ",
      "only; `newdata` is for rebuilding that sample's frontier when ",
      "logDepVar = FALSE.",
      call. = FALSE
    )
  }

  ## Only the Battese-Coelli persistent score is stored; "jlms" and "mode"
  ## have nothing persistent to read and must not fall back to the transient
  ## score.
  if (identical(component, "persistent") && !identical(type, "bc")) {
    if (is.null(.te_persistent_slot(object))) {
      stop(.eff_nothing_stored(object, type, component), call. = FALSE)
    }
    stop("efficiency(type = \"", type, "\", component = \"persistent\"): ",
      "model_name \"",
      if (is.null(object$model_name)) "unknown" else object$model_name,
      "\" stores the persistent efficiency only as E[exp(-h) | e], not ",
      "E[h | e] or the posterior of h. Use type = \"bc\" for the persistent ",
      "score.",
      call. = FALSE
    )
  }

  ## The point estimate of u implied by each predictor. `bc` is a certainty
  ## equivalent rather than a moment of u, which is exactly why it differs from
  ## `jlms` by Jensen's inequality and not by noise.
  u <- switch(type,
    jlms = {
      ## E[u | e]: the stored value, else rebuilt from the posterior as
      ## efficiency_ci() does.
      v <- .eff_jlms_u(object)
      if (is.null(v)) {
        ## NOT derived from the stored E[exp(-u) | e].
        stop(.eff_nothing_stored(object, "jlms", component), call. = FALSE)
      }
      as.numeric(v)
    },
    bc = {
      v <- if (identical(component, "persistent")) {
        .te_persistent_slot(object)
      } else {
        ## Exhaustive rather than enumerated (gap A78).
        w <- object$exp_u_hat
        if (is.null(w)) w <- object$efficiency
        if (is.null(w)) w <- object$Efficiency
        if (is.null(w)) w <- object$U
        w
      }
      if (is.null(v)) {
        stop(.eff_nothing_stored(object, "bc", component), call. = FALSE)
      }
      ## A four-component fit has TWO efficiencies, and "the" efficiency of such
      ## a fit is ambiguous.
      if (!.component_given && identical(component, "transient") &&
        !is.null(.te_persistent_slot(object))) {
        message(
          "efficiency(): model_name \"",
          if (is.null(object$model_name)) "unknown" else object$model_name,
          "\" reports two efficiencies. Returning the transient one; ",
          "component = \"persistent\" gives exp(-h), one value per firm."
        )
      }
      -log(pmax(as.numeric(v), .SFA_CONSTANTS$MIN_POSITIVE))
    },
    mode = {
      post <- object$u_posterior
      if (identical(
        object$model_name,
        "NNAK"
      ) && (is.null(post) || is.null(post$mu_star))) {
        .u_mode_nnak(object)
      } else if (is.null(post) || is.null(post$mu_star)) {
        stop("efficiency(type = \"mode\"): the mode needs the posterior of u ",
          "given the composed residual, which is a truncated normal only for ",
          paste0(
            "model_name \"NHN\", \"NHN_Z\", \"NE\" and \"NTN\" ",
            "(\"NNAK\" has its "
          ),
          "own closed form). This fit is ",
          "model_name \"",
          if (is.null(object$model_name)) "unknown" else object$model_name,
          "\", whose posterior has a different shape.",
          call. = FALSE
        )
      } else {
        .u_mode(as.numeric(post$mu_star))
      }
    }
  )

  if (isTRUE(logDepVar)) {
    ## y in logs.
    return(exp(-u))
  }
  ## A persistent score carries one value per FIRM and the fitted frontier one
  ## per OBSERVATION.
  if (identical(component, "persistent")) {
    stop("efficiency(component = \"persistent\", logDepVar = FALSE): the ",
      "persistent score is one value per firm and the fitted frontier is one ",
      "per observation, so there is no level-scale ratio to form. Use ",
      "logDepVar = TRUE, which returns exp(-h) per firm.",
      call. = FALSE
    )
  }

  ## y in levels.
  if (isTRUE(object$model_name %in% .NO_FRONTIER_LEVEL)) {
    stop("efficiency(logDepVar = FALSE): model_name \"", object$model_name,
      "\" reports no frontier intercept, so its fitted frontier is the slope ",
      "part x'b alone and has no level to divide by. Use logDepVar = TRUE, ",
      "or a model that estimates an intercept, such as \"SSRE\" or \"TRE\".",
      call. = FALSE
    )
  }
  if (isTRUE(object$model_name %in% c("LCM", "LCM_Z", "LCM_CN"))) {
    stop("efficiency(logDepVar = FALSE): model_name \"", object$model_name,
      "\" has one frontier per class, so there is no single frontier to ",
      "divide by and no level-scale score.",
      call. = FALSE
    )
  }
  ## On a level scale -log E[exp(-u) | e] is not a level of u: with u in units
  ## of y it falls far below E[u | e]. 1 - E[u | e]/f is the mean of 1 - u/f.
  if (identical(type, "bc")) {
    u <- .eff_jlms_u(object)
    if (is.null(u)) {
      stop("efficiency(logDepVar = FALSE): model_name \"",
        if (is.null(object$model_name)) "unknown" else object$model_name,
        "\" stores E[exp(-u) | e] but not E[u | e], which a level-scale ",
        "score needs, so it has no level-scale score.",
        call. = FALSE
      )
    }
  }

  if (identical(object$model_name, "KTS")) .sfa_xb(object, newdata)
  f <- tryCatch(as.numeric(.sfa_xb(object, newdata)$xb),
    error = function(e) NULL
  )
  if (is.null(f) || length(f) != length(u)) {
    stop("efficiency(logDepVar = FALSE): could not rebuild the fitted ",
      "frontier ",
      paste0(
        "for this fit. This happens when the data used to fit it can ",
        "no longer be "
      ),
      "recovered from the call; pass it explicitly as `newdata`.",
      call. = FALSE
    )
  }
  ## A cost frontier has y = f + u + v, so its efficiency is minimum over actual
  ## cost, f / (f + u) -- the level analogue of exp(-u) on the log scale. The
  ## production form 1 - u/f was applied to both until gap A41.
  cost <- .is_cost_fit(object)
  if (is.na(cost)) {
    stop(.cost_fit_unknown("efficiency(logDepVar = FALSE)"),
      call. = FALSE
    )
  }
  te <- if (cost) f / (f + u) else 1 - u / f
  if (any(!is.finite(te)) || any(te < 0, na.rm = TRUE)) {
    warning("efficiency(logDepVar = FALSE): ",
      sum(!is.finite(te) | te < 0, na.rm = TRUE),
      " of ", length(te), " scores are negative or non-finite, which happens ",
      paste0(
        "where the fitted frontier is at or below zero. Check that the ",
        "dependent "
      ),
      "variable really is on a level scale.",
      call. = FALSE
    )
  }
  te
}


## efficiency() for an npsfm() fit, from the predictors it stores: u_hat is
## E[u | e] (JLMS), exp_u_hat is E[exp(-u) | e] (Battese-Coelli).
.efficiency_npsfm <- function(object, type, logDepVar, newdata) {
  if (!is.null(newdata)) {
    stop("efficiency(): an npsfm() fit scores only its estimation sample.",
      call. = FALSE
    )
  }
  if (length(logDepVar) != 1L || !is.logical(logDepVar) || is.na(logDepVar)) {
    stop("`logDepVar` must be TRUE or FALSE.", call. = FALSE)
  }
  if (identical(type, "mode")) {
    stop("efficiency(type = \"mode\") is not available for npsfm() fits; use ",
      "\"bc\" or \"jlms\".",
      call. = FALSE
    )
  }
  v <- if (identical(type, "bc")) object$exp_u_hat else object$u_hat
  if (is.null(v)) {
    stop("efficiency(): this npsfm() fit stores no efficiency predictions. ",
      "They ",
      "are computed with eff = TRUE and dist = \"hn\" or \"exp\".",
      call. = FALSE
    )
  }
  u <- if (identical(type, "bc")) -log(v) else as.numeric(v)
  if (isTRUE(logDepVar)) {
    return(exp(-u))
  }
  ## As in efficiency(): on a level scale "bc" scores by E[u | e].
  if (identical(type, "bc")) {
    if (is.null(object$u_hat)) {
      stop("efficiency(logDepVar = FALSE): this npsfm() fit stores ",
        "E[exp(-u) | e] but not E[u | e], which a level-scale score needs, so ",
        "it has no level-scale score.",
        call. = FALSE
      )
    }
    u <- as.numeric(object$u_hat)
  }
  f <- as.numeric(object$frontier)
  if (length(f) != length(u)) {
    stop("efficiency(logDepVar = FALSE): this fit's frontier and its scores ",
      "differ in length.",
      call. = FALSE
    )
  }
  te <- if (isTRUE(object$cost)) f / (f + u) else 1 - u / f
  if (any(!is.finite(te)) || any(te < 0, na.rm = TRUE)) {
    warning("efficiency(logDepVar = FALSE): ",
      sum(!is.finite(te) | te < 0, na.rm = TRUE), " of ", length(te),
      " scores are negative or non-finite, which happens where the fitted ",
      "frontier is at or below zero. Check that the dependent variable really ",
      "is on a level scale.",
      call. = FALSE
    )
  }
  te
}
