## Marginal effects of the variance determinants on inefficiency

## phi(a)/Phi(a), the inverse Mills ratio, computed in logs so the far left
## tail does not become 0/0. Used by the truncated-normal marginal effect.
.sfa_lambda_ratio <- function(a) {
  exp(stats::dnorm(a, log = TRUE) - stats::pnorm(a, log.p = TRUE))
}

## The pre-truncation mean, per observation.
.sfa_me_mu <- function(object, n) {
  ms <- object[["mu_spec"]]
  m <- NULL
  if (!is.null(ms) && !is.null(ms[["Z"]]) && !is.null(ms[["delta"]]) &&
    ncol(ms[["Z"]]) == length(ms[["delta"]])) {
    m <- as.numeric(ms[["Z"]] %*% ms[["delta"]])
  }
  if (is.null(m)) {
    o <- object[["out"]]
    if (!is.null(o) && "mu" %in% rownames(o)) m <- o["mu", "par"]
  }
  if (is.null(m) || !length(m) || !all(is.finite(m))) {
    stop("marginal_effects(): this truncated-normal fit carries no usable ",
      "pre-truncation mean, so dE[u]/dz cannot be formed. A fit made with ",
      "muhet = ~ z stores one; see ?marginal_effects.",
      call. = FALSE
    )
  }
  rep_len(m, n)
}

## delta values for `nm`, in that order, 0 where the design has no such column.
.sfa_me_delta_by_name <- function(spec, nm) {
  out <- stats::setNames(rep(0, length(nm)), nm)
  if (is.null(spec) || is.null(spec[["delta"]])) {
    return(out)
  }
  hit <- intersect(nm, names(spec[["delta"]]))
  out[hit] <- as.numeric(spec[["delta"]][hit])
  out
}


## Columns of a design that are 0/1 dummies (exactly the values 0 and 1).
.sfa_me_is_binary <- function(x) {
  u <- unique(x)
  length(u) == 2L && all(sort(u) == c(0, 1))
}

## Groups of dummy columns that model.matrix() made from ONE factor.
.sfa_me_factor_groups <- function(M) {
  asg <- attr(M, "assign")
  ctr <- attr(M, "contrasts")
  if (is.null(M) || is.null(asg) || is.null(ctr) || length(asg) != ncol(M)) {
    return(list())
  }
  cn <- colnames(M)
  out <- list()
  for (fn in names(ctr)) {
    for (a in unique(asg[startsWith(cn, fn)])) {
      cols <- cn[asg == a]
      if (length(cols) < 2L || !all(startsWith(cols, fn))) next
      sub <- M[, cols, drop = FALSE]
      if (!all(apply(sub, 2, .sfa_me_is_binary)) || any(rowSums(sub) > 1)) next
      out[[length(out) + 1L]] <- cols
    }
  }
  out
}

## A pipe segment's stored design keeps no factor record, so rebuild one from
## the formula segment and the data; groups are matched by column name (#270).
.sfa_me_formula_groups <- function(object, part) {
  fo <- object[["formula", exact = TRUE]]
  dat <- object[["data", exact = TRUE]]
  if (is.null(fo) || is.null(dat)) {
    return(list())
  }
  ff <- tryCatch(Formula::Formula(fo), error = function(e) NULL)
  if (is.null(ff) || length(ff)[2L] < part) {
    return(list())
  }
  M <- tryCatch(
    stats::model.matrix(stats::formula(ff, lhs = 0, rhs = part),
      data = as.data.frame(dat)
    ),
    error = function(e) NULL
  )
  .sfa_me_factor_groups(M)
}

## E[u] and Var[u] per observation with some columns of the designs SET to given
## values.
.sfa_me_moments_at <- function(zs, ss, ms, mu_fixed, scaling, set = NULL) {
  put <- function(M) {
    if (is.null(M) || is.null(set)) {
      return(M)
    }
    for (nm in intersect(names(set), colnames(M))) M[, nm] <- set[[nm]]
    M
  }
  eta <- as.numeric(put(zs[["Z"]]) %*% zs[["delta"]])
  sig <- if (identical(zs$link, "sd")) exp(eta) else sqrt(exp(eta))
  h <- 1
  if (scaling) {
    h <- exp(as.numeric(put(ss[["Z"]]) %*% ss[["delta"]]))
    sig <- sig * h
  }
  if (identical(zs$family, "halfnormal")) {
    return(list(e = sig * sqrt(2 / pi), v = sig^2 * (1 - 2 / pi)))
  }
  if (identical(zs$family, "exponential")) {
    return(list(e = sig, v = sig^2))
  }
  mu <- if (!is.null(ms) && !is.null(ms[["Z"]]) && !is.null(ms[["delta"]]) &&
    ncol(ms[["Z"]]) == length(ms[["delta"]])) {
    as.numeric(put(ms[["Z"]]) %*% ms[["delta"]])
  } else {
    mu_fixed
  }
  mu <- rep_len(mu, length(sig)) * h
  a <- mu / sig
  lam <- .sfa_lambda_ratio(a)
  list(e = mu + sig * lam, v = sig^2 * (1 - lam * (lam + a)))
}

## Constant columns of the z design are dropped: the derivative with respect
## to an intercept is not a marginal effect. Discrete determinants get a
## discrete change, not a derivative (`discrete`; see ?marginal_effects).
marginal_effects <- function(object, average = FALSE, component = c("u", "h"),
                             discrete = "auto", se = c("none", "delta"),
                             level = 0.95) {
  if (!inherits(object, "sfareg")) {
    stop("`object` must be an \"sfareg\" fit, as returned by sfm() or psfm().",
      call. = FALSE
    )
  }
  se <- match.arg(se)
  if (identical(se, "delta")) {
    return(.sfa_me_delta(
      object, average, match.arg(component), discrete,
      level
    ))
  }
  ## "h" selects the PERSISTENT block of psfm("GTRE_Z"); every other model has
  ## only the one.
  component <- match.arg(component)
  if (identical(component, "h")) {
    if (is.null(object$z_spec_h)) {
      stop(
        paste0(
          "component = \"h\" is only available for a psfm(model_name = ",
          "\"GTRE_Z\") "
        ),
        "fit with a third formula segment, y ~ x | z | zp, which is what ",
        "parameterizes the persistent sigma_h. This fit is model_name \"",
        if (is.null(object$model_name)) "unknown" else object$model_name,
        "\".",
        call. = FALSE
      )
    }
    zs <- object$z_spec_h
  } else {
    zs <- object$z_spec
  }
  if (is.null(zs)) {
    stop(
      "marginal_effects() needs a model whose inefficiency scale depends on ",
      "covariates. This fit is model_name \"",
      if (is.null(object$model_name)) "unknown" else object$model_name,
      "\", which has a single homoskedastic sigma_u and therefore no ",
      "marginal effect to report. Use one of the _Z models with a formula ",
      "such as y ~ x1 + x2 | z.",
      call. = FALSE
    )
  }

  Z <- zs[["Z"]]
  delta <- zs[["delta"]]
  eta <- as.numeric(Z %*% delta)

  ## sigma_u on the scale each family actually uses.
  sigma_u <- if (identical(zs$link, "sd")) exp(eta) else sqrt(exp(eta))

  ## Under the scaling property.
  ss <- object[["s_spec"]]
  scaling <- identical(component, "u") && !is.null(ss) &&
    !is.null(ss[["Z"]]) && ncol(ss[["Z"]]) > 0L
  h <- 1
  if (scaling) {
    h <- exp(as.numeric(ss[["Z"]] %*% ss[["delta"]]))
    sigma_u <- sigma_u * h
    Z <- ss[["Z"]]
    delta <- ss[["delta"]]
  }

  ## Moments of u given sigma_u.
  if (identical(zs$family, "halfnormal")) {
    e_u <- sigma_u * sqrt(2 / pi)
    var_u <- sigma_u^2 * (1 - 2 / pi)
  } else if (identical(zs$family, "exponential")) {
    e_u <- sigma_u
    var_u <- sigma_u^2
  } else if (identical(zs$family, "truncnormal")) {
    ## mu enters E[u] separately from the scale, so E[u] is NOT proportional to
    ## sigma_u and the outer(e_u, half * d) form below does not apply (gap M4).
    ## The pre-truncation mean comes off the fit rather than being rebuilt.
    mu_i <- .sfa_me_mu(object, length(sigma_u)) * h
    a <- mu_i / sigma_u
    lam <- .sfa_lambda_ratio(a)
    g <- 1 - lam * (lam + a)
    e_u <- mu_i + sigma_u * lam
    var_u <- sigma_u^2 * g
  } else {
    stop("unsupported inefficiency family: ", zs$family, call. = FALSE)
  }

  ## d sigma_u / d z_k = scale_k * sigma_u, with scale_k = delta_k under the
  ## SD link and delta_k/2 under the variance link.
  half <- if (identical(zs$link, "sd")) 1 else 0.5

  varying <- function(M) {
    if (is.null(M) || !ncol(M)) {
      return(character(0))
    }
    colnames(M)[vapply(
      seq_len(ncol(M)), function(j) length(unique(M[, j])) > 1L,
      logical(1)
    )]
  }
  nm <- varying(Z)
  ## The truncated normal has a second design, for mu. A covariate may sit in
  ## it alone (muhet = ~ z2 beside uhet = ~ z1, or muhet with no uhet), and it
  ## still moves E[u]; taking the names from Z alone used to drop it.
  if (!scaling && identical(zs$family, "truncnormal")) {
    nm <- union(nm, varying(object[["mu_spec"]][["Z"]]))
  }
  if (!length(nm)) {
    stop("every column of the variance-determinant design is constant, so ",
      "there is no covariate to differentiate with respect to.",
      call. = FALSE
    )
  }
  ## delta for each reported covariate, 0 where the scale design lacks it.
  d <- .sfa_me_delta_by_name(
    list(delta = stats::setNames(delta, colnames(Z))),
    nm
  )

  if (scaling) {
    ## a = mu/sigma_u is CONSTANT in z here.
    me_e <- outer(e_u, d)
    me_v <- outer(var_u, 2 * d)
  } else if (identical(zs$family, "truncnormal")) {
    ## Chain rule through BOTH designs.
    dmu <- .sfa_me_delta_by_name(object[["mu_spec"]], nm)
    ## lambda'(a) = -lambda (lambda + a), so dE/dmu    = 1 - lambda.
    d_e_dmu <- g
    d_e_dsig <- lam + a * lam * (lam + a)
    gp <- lam * (lam + a) * (2 * lam + a) - lam
    me_e <- matrix(0, length(sigma_u), length(nm), dimnames = list(NULL, nm))
    me_v <- me_e
    for (k in seq_along(nm)) {
      ds <- half * d[[k]] * sigma_u
      dm <- dmu[[k]]
      da <- dm / sigma_u - a * half * d[[k]]
      me_e[, k] <- d_e_dmu * dm + d_e_dsig * ds
      me_v[, k] <- 2 * sigma_u * ds * g + sigma_u^2 * gp * da
    }
  } else {
    me_e <- outer(e_u, half * d)
    me_v <- outer(var_u, 2 * half * d)
  }
  ## Name the columns after the component actually differentiated, so a u table
  ## and an h table cannot be confused once separated from their call.
  colnames(me_e) <- paste0("dE_", component, ".d", nm)
  colnames(me_v) <- paste0("dVar_", component, ".d", nm)
  type <- stats::setNames(rep("derivative", length(nm)), nm)

  ## Discrete changes for dummies and named columns.
  disc <- .sfa_me_resolve_discrete(discrete, nm, object, zs, ss, scaling)
  if (length(disc$cols)) {
    ## A homoskedastic mu has no design to set; it is the fitted constant.
    ms <- if (identical(zs$family, "truncnormal")) object[["mu_spec"]] else NULL
    mu_fixed <- if (identical(
      zs$family,
      "truncnormal"
    ) && (is.null(ms) || is.null(ms[["Z"]]))) {
      .sfa_me_mu(object, length(sigma_u))
    } else {
      NA_real_
    }
    mom <- function(set) .sfa_me_moments_at(zs, ss, ms, mu_fixed, scaling, set)
    for (k in disc$cols) {
      j <- match(k, nm)
      grp <- disc$group[[k]]
      if (!is.null(grp)) {
        on <- stats::setNames(as.numeric(grp == k), grp)
        off <- stats::setNames(rep(0, length(grp)), grp)
        hi <- mom(on)
        lo <- mom(off)
        step <- 1
        type[[k]] <- "factor level"
      } else {
        x <- disc$values[[k]]
        hi <- mom(stats::setNames(max(x), k))
        lo <- mom(stats::setNames(min(x), k))
        step <- max(x) - min(x)
        type[[k]] <- if (.sfa_me_is_binary(x)) "discrete" else "one step"
      }
      me_e[, j] <- (hi$e - lo$e) / step
      me_v[, j] <- (hi$v - lo$v) / step
      colnames(me_e)[j] <- paste0("DeltaE_", component, ".", k)
      colnames(me_v)[j] <- paste0("DeltaVar_", component, ".", k)
    }
  }
  names(type) <- NULL

  out <- data.frame(sigma_u, e_u, var_u, me_e, me_v, check.names = FALSE)
  names(out)[1:3] <- paste0(c("sigma_", "E_", "Var_"), component)

  avg <- colMeans(cbind(me_e, me_v))
  attr(out, "average") <- avg
  attr(out, "link") <- zs$link
  attr(out, "family") <- zs$family
  attr(out, "component") <- component
  attr(out, "effect_type") <- stats::setNames(
    rep(type, 2L),
    colnames(cbind(me_e, me_v))
  )

  if (isTRUE(average)) {
    return(avg)
  }
  out
}


## Which reported covariates get a discrete change, and how.
.sfa_me_resolve_discrete <- function(discrete, nm, object, zs, ss, scaling) {
  none <- list(cols = character(0), values = list(), group = list())
  if (is.null(discrete) || isFALSE(discrete)) {
    return(none)
  }
  if (!is.character(discrete) || !length(discrete) || anyNA(discrete)) {
    stop("`discrete` must be \"auto\", a character vector of determinant ",
      "names, or NULL for derivatives throughout.",
      call. = FALSE
    )
  }
  designs <- if (scaling) {
    list(ss[["Z"]])
  } else {
    list(zs[["Z"]], if (identical(
      zs$family,
      "truncnormal"
    )) {
      object[["mu_spec"]][["Z"]]
    })
  }
  designs <- Filter(Negate(is.null), designs)
  values <- list()
  for (k in nm) {
    for (M in designs) {
      if (k %in% colnames(M)) {
        values[[k]] <- M[, k]
        break
      }
    }
  }
  named <- setdiff(discrete, "auto")
  bad <- setdiff(named, nm)
  if (length(bad)) {
    stop("`discrete` names ", paste(dQuote(bad, FALSE), collapse = ", "),
      ", which ", if (length(bad) == 1L) "is" else "are", " not among this ",
      "fit's non-constant determinants: ", paste(dQuote(nm, FALSE),
        collapse = ", "
      ), ".",
      call. = FALSE
    )
  }
  auto <- if ("auto" %in% discrete) {
    nm[vapply(nm, function(k) .sfa_me_is_binary(values[[k]]), logical(1))]
  } else {
    character(0)
  }
  cols <- nm[nm %in% union(auto, named)]
  group <- list()
  for (M in designs) {
    for (g in .sfa_me_factor_groups(M)) {
      for (k in intersect(g, cols)) group[[k]] <- g
    }
  }
  if (!scaling) {
    part <- if (identical(zs, object$z_spec_h)) 3L else 2L
    for (g in .sfa_me_formula_groups(object, part)) {
      if (!all(g %in% colnames(zs[["Z"]]))) next
      for (k in setdiff(intersect(g, cols), names(group))) group[[k]] <- g
    }
  }
  list(cols = cols, values = values, group = group)
}


## se = "delta": the effects are functions of the variance-block parameters, so
## their standard errors come from the Jacobian and vcov(object).
.sfa_me_delta <- function(object, average, component, discrete, level) {
  if (!is.numeric(level) || length(level) != 1L || !is.finite(level) ||
    level <= 0 || level >= 1) {
    stop("`level` must be a single number between 0 and 1.", call. = FALSE)
  }
  base <- marginal_effects(object, FALSE, component, discrete)
  eff <- names(attr(base, "average"))
  map <- .sfa_me_param_map(object, component)
  if (is.null(map)) {
    stop("marginal_effects(se = \"delta\"): the variance-block parameters of ",
      "this ",
      paste0(
        "fit could not be matched to its coefficients, so no standard ",
        "error can be "
      ),
      "formed. Use se = \"none\".",
      call. = FALSE
    )
  }
  why <- NULL
  V <- withCallingHandlers(tryCatch(stats::vcov(object), error = function(e) {
    why <<- conditionMessage(e)
    NULL
  }), warning = function(w) {
    why <<- conditionMessage(w)
    invokeRestart("muffleWarning")
  })
  cf <- stats::coef(object)
  ## A vcov() warning about other coefficients is no bar; a diagonal fallback
  ## is.
  if (!is.null(why) && !is.null(V) && !grepl("diagonal", why,
    fixed = TRUE
  )) {
    why <- NULL
  }
  if (is.null(why) && (is.null(V) || !identical(dim(V), rep(length(cf), 2L)))) {
    why <- "vcov() does not match the fit's coefficients."
  }
  if (is.null(why)) {
    V <- V[map$idx, map$idx, drop = FALSE]
    if (anyNA(V)) why <- "vcov() is NA for the variance-block parameters."
  }
  if (!is.null(why)) {
    stop("marginal_effects(se = \"delta\"): no standard errors for this fit. ",
      paste0(
        "The delta method needs vcov() for the variance-block ",
        "parameters, and here: "
      ),
      why,
      call. = FALSE
    )
  }
  f <- function(theta) {
    o <- .sfa_me_set_params(object, map, theta)
    as.numeric(as.matrix(marginal_effects(o, FALSE, component, discrete)[, eff,
      drop = FALSE
    ]))
  }
  J <- numDeriv::jacobian(f, unname(cf[map$idx]))
  n <- nrow(base)
  q <- stats::qnorm(1 - (1 - level) / 2)
  if (isTRUE(average)) {
    Ja <- do.call(rbind, lapply(seq_along(eff), function(k) {
      colMeans(J[(k - 1L) * n + seq_len(n), , drop = FALSE])
    }))
    est <- attr(base, "average")[eff]
    s <- sqrt(pmax(rowSums((Ja %*% V) * Ja), 0))
    out <- data.frame(
      effect = eff, estimate = unname(est), se = s,
      lower = unname(est) - q * s, upper = unname(est) + q * s
    )
    attr(out, "level") <- level
    return(out)
  }
  s <- matrix(sqrt(pmax(rowSums((J %*% V) * J), 0)), n, length(eff),
    dimnames = list(NULL, eff)
  )
  est <- as.matrix(base[, eff, drop = FALSE])
  attr(base, "se") <- as.data.frame(s, check.names = FALSE)
  attr(base, "lower") <- as.data.frame(est - q * s, check.names = FALSE)
  attr(base, "upper") <- as.data.frame(est + q * s, check.names = FALSE)
  attr(base, "level") <- level
  base
}

## Positions in coef(object) of every parameter marginal_effects() reads, found
## by exact value (and name suffix on a tie). NULL when any is missing or
## ambiguous.
.sfa_me_param_map <- function(object, component) {
  cf <- stats::coef(object)
  if (is.null(names(cf))) {
    return(NULL)
  }
  zs <- if (identical(component, "h")) object$z_spec_h else object$z_spec
  ss <- if (identical(component, "u")) object[["s_spec"]] else NULL
  ms <- if (identical(zs$family, "truncnormal")) object[["mu_spec"]] else NULL
  slots <- list(z = zs, s = ss, mu = ms)
  idx <- integer(0)
  where <- list()
  for (sl in names(slots)) {
    d <- slots[[sl]][["delta"]]
    if (is.null(d) || !length(d)) next
    lab <- names(d)
    if (is.null(lab)) lab <- colnames(slots[[sl]][["Z"]])
    for (j in seq_along(d)) {
      hit <- setdiff(which(cf == d[[j]]), idx)
      if (length(hit) > 1L && !is.null(lab)) {
        hit <- hit[endsWith(
          names(cf)[hit],
          lab[j]
        )]
      }
      if (length(hit) != 1L) {
        return(NULL)
      }
      idx <- c(idx, hit)
      where[[length(where) + 1L]] <- list(slot = sl, j = j)
    }
  }
  if (identical(
    zs$family,
    "truncnormal"
  ) && (is.null(ms) || is.null(ms[["Z"]]))) {
    o <- object[["out"]]
    if (is.null(o) || !("mu" %in% rownames(o))) {
      return(NULL)
    }
    hit <- setdiff(which(names(cf) == "mu" & cf == o["mu", "par"]), idx)
    if (length(hit) != 1L) {
      return(NULL)
    }
    idx <- c(idx, hit)
    where[[length(where) + 1L]] <- list(slot = "mu_fixed", j = 1L)
  }
  if (!length(idx)) {
    return(NULL)
  }
  list(idx = idx, where = where, component = component)
}

.sfa_me_set_params <- function(object, map, theta) {
  zslot <- if (identical(map$component, "h")) "z_spec_h" else "z_spec"
  for (k in seq_along(map$where)) {
    w <- map$where[[k]]
    if (identical(w$slot, "z")) object[[zslot]]$delta[w$j] <- theta[k]
    if (identical(w$slot, "s")) object[["s_spec"]]$delta[w$j] <- theta[k]
    if (identical(w$slot, "mu")) object[["mu_spec"]]$delta[w$j] <- theta[k]
    if (identical(w$slot, "mu_fixed")) object[["out"]]["mu", "par"] <- theta[k]
  }
  object
}
