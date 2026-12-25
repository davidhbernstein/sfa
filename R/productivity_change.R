## Productivity change decomposition (Kumbhakar, Wang and Horncastle 2015,
## ch. 11).
productivity_change <- function(object, inputs = NULL, trend = NULL,
                                data = NULL, individual = NULL, time = NULL,
                                type = c("bc", "jlms"), logged = TRUE,
                                h = 1e-4) {
  type <- match.arg(type)
  if (!is.logical(logged) || length(logged) != 1L || is.na(logged)) {
    stop("`logged` must be TRUE or FALSE.", call. = FALSE)
  }
  if (!is.numeric(h) || length(h) != 1L || !is.finite(h) || h <= 0) {
    stop("`h` must be a positive number.", call. = FALSE)
  }
  np <- inherits(object, "npsfareg")
  if (!np) {
    fn <- if (inherits(object, "sfareg") && is.call(object$call)) {
      deparse(object$call[[1]])
    } else {
      ""
    }
    if (!fn %in% c("psfm", "sfa::psfm")) {
      stop("productivity_change() takes a panel fit from psfm(), or an ",
        "npsfm() fit with `individual` and `time` given. A cross-sectional ",
        "fit has no time dimension to decompose.",
        call. = FALSE
      )
    }
  }
  cost <- if (np) isTRUE(object$cost) else .is_cost_fit(object)
  if (!identical(cost, FALSE)) {
    stop("productivity_change() decomposes a production frontier; this fit ",
      "is a cost frontier (or its orientation cannot be read).",
      call. = FALSE
    )
  }
  pick <- function(arg, nm) {
    if (!is.null(arg)) {
      return(arg)
    }
    v <- object$call[[nm]]
    if (is.character(v) && length(v) == 1L) v else NULL
  }
  individual <- pick(individual, "individual")
  time <- pick(time, "time")
  if (is.null(individual) || is.null(time)) {
    stop("productivity_change() needs the firm and period columns: pass ",
      "`individual` and `time`, or fit psfm() with both given as column ",
      "names.",
      call. = FALSE
    )
  }

  f1 <- stats::formula(Formula::Formula(object$formula), lhs = 1, rhs = 1)
  rhs <- all.vars(stats::delete.response(stats::terms(f1)))
  if (np) {
    if (is.null(data)) data <- object$data
    if (is.null(data)) {
      stop("Pass the data the npsfm() fit used as `data`.", call. = FALSE)
    }
    data <- as.data.frame(data)
    mf <- stats::model.frame(f1, data = data, na.action = stats::na.omit)
    dat <- data[rownames(mf), , drop = FALSE]
    G <- object$frontier.grad
    if (is.null(G) || NROW(G) != nrow(dat) || NCOL(G) != ncol(mf) - 1L) {
      stop("This npsfm() fit stores no frontier gradient that matches its ",
        "covariates (method \"", object$method, "\"), so its elasticities are ",
        "unavailable.",
        call. = FALSE
      )
    }
    colnames(G) <- colnames(mf)[-1L]
    if (!logged) {
      stop("For an npsfm() fit the gradient is taken in the covariates as ",
        "they enter the formula, so they must be logs already (logged = TRUE).",
        call. = FALSE
      )
    }
  } else {
    ## The fit's own rows, in its order and with its column types, which
    ## residuals() and efficiency() follow; `data` is only checked against
    ## them.
    own <- object$data
    if (!is.null(data) && !is.null(own)) {
      .pc_same_rows(own, as.data.frame(data), individual, time)
    }
    dat <- .sfa_complete_rows(
      object, .sfa_data(object, if (is.null(own)) data)
    )
  }
  for (v in c(individual, time)) {
    if (!v %in% names(dat)) {
      stop("Column '", v, "' is not in the data.", call. = FALSE)
    }
  }

  if (is.null(trend)) {
    if (!time %in% rhs) {
      stop("The frontier does not contain the time column '", time, "'. Name ",
        "the column(s) carrying technical change in `trend`, or pass trend = ",
        "character(0) if the frontier has no technical change.",
        call. = FALSE
      )
    }
    trend <- time
  }
  if (length(trend) && !all(trend %in% rhs)) {
    stop("`trend` must name columns used in the frontier formula.",
      call. = FALSE
    )
  }
  if (is.null(inputs)) inputs <- setdiff(rhs, c(trend, individual, time))
  if (!length(inputs) || !all(inputs %in% rhs) || any(inputs %in% trend)) {
    stop("`inputs` must name frontier columns other than the trend.",
      call. = FALSE
    )
  }
  ## With logged = TRUE a column the formula wraps in log() would be shifted in
  ## levels.
  in_log <- function(e, v) {
    if (!is.call(e)) {
      return(FALSE)
    }
    fnm <- sub("^.*::", "", paste(deparse(e[[1L]]), collapse = ""))
    if (fnm %in% c("log", "log10", "log2", "log1p") && v %in% all.vars(e)) {
      return(TRUE)
    }
    any(vapply(as.list(e)[-1L], in_log, logical(1), v = v))
  }
  lv <- inputs[vapply(inputs, function(v) in_log(f1[[3L]], v), logical(1))]
  if (logged && length(lv)) {
    fix <- if (np) {
      paste0(
        "for an npsfm() fit, log it in the data and use the logged column in ",
        "the formula."
      )
    } else {
      "pass logged = FALSE."
    }
    stop("Input '", lv[1L], "' enters the frontier inside log(), so its ",
      "column holds levels: ", fix,
      call. = FALSE
    )
  }
  for (v in inputs) {
    if (!is.numeric(dat[[v]])) {
      stop("Input '", v, "' is not numeric.", call. = FALSE)
    }
    if (!logged && any(dat[[v]] <= 0, na.rm = TRUE)) {
      stop("With logged = FALSE input '", v, "' must be positive.",
        call. = FALSE
      )
    }
  }

  ## Each observation is paired with the same firm's previous observed
  ## period.
  tk <- dat[[time]]
  tk <- if (is.factor(tk)) {
    n <- suppressWarnings(as.numeric(as.character(tk)))
    if (anyNA(n)) as.integer(tk) else n
  } else {
    as.numeric(tk)
  }
  ord <- order(as.character(dat[[individual]]), tk)
  id <- as.character(dat[[individual]])[ord]
  cur <- ord[-1L][id[-1L] == id[-length(id)]]
  prv <- ord[-length(ord)][id[-1L] == id[-length(id)]]
  if (!length(cur)) {
    stop("No firm is observed in two periods, so there is no change to ",
      "decompose.",
      call. = FALSE
    )
  }
  if (any(tk[cur] == tk[prv])) {
    stop("A firm has two rows for the same period.", call. = FALSE)
  }

  lx <- function(v, r) if (logged) dat[[v]][r] else log(dat[[v]][r])
  dx <- vapply(
    inputs, function(v) lx(v, cur) - lx(v, prv), numeric(length(cur))
  )
  dx <- matrix(dx, ncol = length(inputs))

  if (np) {
    front <- object$frontier
    eps <- object$residuals
    gx <- G[, inputs, drop = FALSE]
    el <- (gx[cur, , drop = FALSE] + gx[prv, , drop = FALSE]) / 2
    if (length(trend)) {
      for (v in trend) {
        if (!is.numeric(dat[[v]])) {
          stop("The trend '", v, "' must be numeric for an npsfm() fit.",
            call. = FALSE
          )
        }
      }
      tc <- rowSums(vapply(trend, function(v) {
        (G[cur, v] + G[prv, v]) / 2 * (dat[[v]][cur] - dat[[v]][prv])
      }, numeric(length(cur))))
    } else {
      tc <- rep(0, length(cur))
    }
    df <- front[cur] - front[prv]
  } else {
    fr <- function(d) predict.sfareg(object, newdata = d, type = "frontier")
    front <- fr(dat)
    eps <- residuals.sfareg(object)
    if (length(front) != nrow(dat) || length(eps) != nrow(dat)) {
      stop("The fit's frontier does not line up with its data.", call. = FALSE)
    }
    if (length(trend)) {
      ## f(x_t, t-1) and f(x_{t-1}, t): swap the trend columns between the
      ## paired rows.
      a <- dat[cur, , drop = FALSE]
      b <- dat[prv, , drop = FALSE]
      for (v in trend) {
        a[[v]] <- dat[[v]][prv]
        b[[v]] <- dat[[v]][cur]
      }
      tc <- ((front[cur] - fr(a)) + (fr(b) - front[prv])) / 2
    } else {
      tc <- rep(0, length(cur))
    }
    df <- front[cur] - front[prv]
    grad <- function(r) {
      vapply(inputs, function(v) {
        up <- dn <- dat[r, , drop = FALSE]
        if (logged) {
          up[[v]] <- up[[v]] + h
          dn[[v]] <- dn[[v]] - h
        } else {
          up[[v]] <- up[[v]] * exp(h)
          dn[[v]] <- dn[[v]] * exp(-h)
        }
        (fr(up) - fr(dn)) / (2 * h)
      }, numeric(length(r)))
    }
    g_cur <- matrix(grad(cur), ncol = length(inputs))
    g_prv <- matrix(grad(prv), ncol = length(inputs))
    el <- (g_cur + g_prv) / 2
  }
  if (anyNA(tc) || anyNA(el)) {
    stop("The frontier could not be evaluated at the shifted inputs or ",
      "periods.",
      call. = FALSE
    )
  }

  rts <- rowSums(el)
  if (any(abs(rts) < sqrt(.Machine$double.eps))) {
    stop("Returns to scale are zero for some firm-period, so the scale ",
      "weights are undefined.",
      call. = FALSE
    )
  }
  w <- el / rts
  ic <- df - tc
  sec <- (rts - 1) * rowSums(w * dx)
  approx <- ic - rowSums(el * dx)

  te <- efficiency(object, type = type, component = "transient")
  if (all(is.na(te))) {
    stop("This fit returns no efficiency scores, so efficiency change is ",
      "undefined.",
      call. = FALSE
    )
  }
  if (length(te) != nrow(dat)) {
    stop("The efficiency scores do not line up with the fit's data.",
      call. = FALSE
    )
  }
  if (any(!is.finite(te) | te <= 0)) {
    stop("Some efficiency scores are not positive, so log efficiency change ",
      "is undefined.",
      call. = FALSE
    )
  }
  tec <- log(te[cur]) - log(te[prv])
  lny <- front + eps
  obs <- (lny[cur] - lny[prv]) - rowSums(w * dx)
  tfp <- tc + tec + sec

  out <- data.frame(
    individual = dat[[individual]][cur], time = dat[[time]][cur],
    from = dat[[time]][prv], tc = tc, tec = tec, sec = sec, tfp = tfp,
    rts = rts, approx = approx, noise = obs - tfp - approx,
    stringsAsFactors = FALSE
  )
  names(out)[1:3] <- c(individual, time, paste0(time, "_from"))
  colnames(el) <- inputs
  attr(out, "elasticities") <- el
  attr(out, "inputs") <- inputs
  attr(out, "trend") <- trend
  rownames(out) <- NULL
  out
}

## A psfm() fit carries its rows; `data` must hold the same firm-periods.
.pc_same_rows <- function(own, data, individual, time) {
  key <- function(d) {
    if (!all(c(individual, time) %in% names(d))) {
      return(NULL)
    }
    sort(paste(as.character(d[[individual]]), as.character(d[[time]]),
      sep = "\r"
    ))
  }
  a <- key(own)
  b <- key(data)
  if (is.null(b) || (!is.null(a) && !identical(a, b))) {
    stop("`data` does not hold the firm-periods this psfm() fit used, ",
      "matched by `individual` and `time`. Leave `data` out: a psfm() fit ",
      "carries its own rows.",
      call. = FALSE
    )
  }
  invisible(TRUE)
}
