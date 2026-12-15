## Temporary probe for #190: TTHN fits on fixed data, printed to full precision.
suppressMessages(library(sfa))
cat("R", R.version.string, "|", Sys.info()[["sysname"]], "|", La_library(), "\n")
tt_data <- function(N, rand) {
  d <- data_gen_cs(N = N, rand = rand, sig_u = 0.6, sig_v = 0.3, cons = 0.5,
                   beta1 = 0.5, beta2 = 0.5, a = 5, mu = 0.1)
  set.seed(99); d$z <- runif(nrow(d), -1, 1); d$zp <- runif(nrow(d), -1, 1); d
}
g <- function(x) paste(sprintf("%.17g", x), collapse = " ")
cases <- list(
  list(N = 300, rand = 2, f = y_ttne ~ x1 + x2 | z | zp),
  list(N = 800, rand = 2, f = y_ttne ~ x1 + x2 | z | zp),
  list(N = 300, rand = 2, f = y_ttne ~ x1 + x2),
  list(N = 800, rand = 2, f = y_ttne ~ x1 + x2),
  list(N = 500, rand = 3, f = y_ttne ~ x1 + x2),
  list(N = 500, rand = 4, f = y_ttne ~ x1 + x2),
  list(N = 500, rand = 5, f = y_ttne ~ x1 + x2 | z | zp),
  list(N = 1500, rand = 6, f = y_ttne ~ x1 + x2)
)
for (i in seq_along(cases)) {
  cs <- cases[[i]]; d <- tt_data(cs$N, cs$rand)
  w <- character()
  t0 <- proc.time()[3]
  f <- withCallingHandlers(tryCatch(ttsfm(cs$f, model_name = "TTHN", data = d, rand.psoptim = 7L),
    error = function(e) conditionMessage(e)),
    warning = function(x) { w <<- c(w, conditionMessage(x)); invokeRestart("muffleWarning") })
  cat(sprintf("\n### case %d N=%d rand=%d %s (%.1fs)\n", i, cs$N, cs$rand, deparse(cs$f), proc.time()[3] - t0))
  if (is.character(f)) { cat("ERROR:", f, "\n"); next }
  cat("start_v:", g(f$start_v), "\n")
  cat("opt$value:", g(f$opt$value), " convergence:", f$opt$convergence, " message:", f$opt$message, "\n")
  cat("coef:", g(coef(f)), "\n")
  cat("warnings:", if (length(w)) paste(substr(w, 1, 160), collapse = " || ") else "none", "\n")
}
