# sfa 1.3.0

This release adds new estimators and fixes defects in released code. Most of
those defects gave a wrong or irreproducible result without any error or
warning, and several fixes change estimates. Fits made under 1.2.0 should be
compared only after reading **Breaking changes** and **Changes that alter
results**.

## Breaking changes

* **`ttsfm()` reports `sigma_v`, `sigma_u` and `sigma_w` on their natural
  scale, under those names.** `$out` and `coef()` used to hold the optimizer's
  log-scale values, and in the homoskedastic case both one-sided scales were
  labelled `(Intercept)`. Code that exponentiated these rows must stop doing so.
  When a scale has determinants, its rows stay link coefficients, now prefixed
  `Zu.` and `Zw.`.

* **`sfm("NHN_Z")`, `sfm("NE_Z")` and `zsfm("ZISF_Z")` prefix their
  variance-determinant rows, so no two reported parameters share a name.** The
  `| z` segment carries its own intercept, so a homoskedastic segment gave two
  rows both called `(Intercept)` (one from the frontier, one from the
  determinant equation), which `print()`, `summary()` and a `texreg` table
  could not tell apart, and which made any name-based lookup on `$out`
  self-match silently. The determinant rows are now `Zu.`-prefixed for
  `NHN_Z`/`NE_Z` and `Zgamma.`-prefixed for `ZISF_Z`, whose `z` block
  parameterises the mixing rather than a variance. This is the same convention
  `ttsfm()` adopted above and that `vhet`/`uhet` already use: it prefixes the
  whole block, not just the colliding intercept, because a covariate may appear
  in both the frontier and the determinant equation.
  **Every determinant row is renamed, not only the intercept.** Code that read
  `coef(fit)[["(Intercept)"]]` for the determinant intercept was in fact
  getting the FRONTIER intercept; code that read a determinant slope as
  `coef(fit)[["z"]]` was correct and now needs `coef(fit)[["Zu.z"]]`. `$out`,
  `coef()`, `vcov()`, `std.errors` and `t.values` all move together, and
  positional indexing is unaffected. The package's own `$z_spec$delta` keeps
  the raw covariate names, so `marginal_effects()` and anything reading that
  vector are untouched.

* **`inefficiency_test()` computes only the one-sided LR test by default**
  (Coelli 1995). The Wald test used to be reported alongside it, and it rejects
  about 20% of the time at a nominal 5%. Pass
  `test = c("lr_1sided", "lr", "wald", "m3t")` for all four.

* **Some invalid arguments are now refused instead of silently
  reinterpreted:**
  - `Method` accepts only `"L-BFGS-B"`, in every entry point. With any other
    method, `optim()` dropped the bounds that keep the scales positive.
  - `psfm()` and `esfm()` accept only `TRUE` or `FALSE` for `inefdec`. Any other
    value used to fit a cost frontier.
  - `ivsfm(model_name = "C2SLS")` refuses `uhet`. It used to ignore it.
  - `psfm()` refuses an `individual` or `time` that is not the name of a column
    of `data` when `data` is a `plm::pdata.frame`, as it already did for a plain
    data frame. A misspelled `time` used to return a fit: for `"BC92"`,
    `"K1990"` and `"K1990modified"` the starting values with a log-likelihood of
    0 and no efficiency scores, with only a base-R warning.
    A column position (`individual = 1`), which happened to work on a
    `pdata.frame`, is refused too: give the name.

* **`logLik()` returns `NA` with a warning for robust fits**
  (`robust = "mlqe"`, `"psi"` or `"mdpd"`). Their objective is a divergence, not
  a log-likelihood, so `AIC()` and `BIC()` now propagate `NA` instead of a
  number that cannot be compared with an ML fit. `print()` and `summary()` now
  name the objective they show.

* **`bread()` is now on the estimation scale, matching `estfun()`.** As a
  result, `sandwich::sandwich()` and `sandwich::vcovCL()` return a consistent
  covariance on the estimation scale. For the scale `coef()` reports, use
  `vcov(type = "sandwich")` or `vcov(type = "clustered")`.

* **`data_gen_p()`'s `y_pl_mvtn` column differs from earlier versions for the
  same seed**, because `tmvtnorm` is no longer used. Every other column is
  unchanged.

* **`zsfm()` returns `post.prob` and `jlms` as numeric vectors.** They were
  `n x 1` matrices whose column was named after the response, so
  `data.frame(p = fit$post.prob)` had a column called `y` and no `p`. The values
  are unchanged; code that indexed `fit$post.prob[, 1]` must drop the `, 1`.
  `lcsfm()`'s `post.prob` is still a matrix, one column per class.

* **Some invalid arguments are now refused instead of silently
  reinterpreted:**
  - `selsfm(model_name = "greene")` and `ivsfm()` refuse a numeric
    `start_val`. Neither accepts starting values, and both used to ignore the
    vector without a word. `TRUE` still names `$start_v`.
  - `ivsfm()` refuses a `uhet` term built from an endogenous variable but not
    listed in `endogenous`, such as `I(q2^2)` beside `endogenous = ~ q2`, as it
    already did for such a frontier term.

## Changes that alter results

* **Fits no longer depend on the units of the data.** The flat starting
  values, the optimizer boxes (`start +/- 0.5`, `+/- 1`, `+/- 2`), the Hessian
  step and the at-bound rule for standard errors were all sized for residuals
  with a standard deviation near 1. With the response in thousands, `sfm("NHN")`
  stopped short of the maximum in 8 of 10 samples (by up to 31 log-likelihood
  units); in thousandths, nearly every model lost its standard errors; a
  regressor in large units did the same to its coefficient. Every fitter now
  measures each parameter in units read off the data (the residual spread, and
  each regressor's spread), as powers of ten. A unit is exactly 1 whenever that
  spread lies between 0.1 and 10, so fits on such data are unchanged, bit for
  bit; outside it, rescaling `y` or a regressor now rescales the estimates and
  standard errors and leaves the log-likelihood unchanged up to its Jacobian.
  `vcov(type = "bhhh")` and `estfun()` use the same units.

* **A fit whose `sigma_v` collapses to zero now reaches the best point at that
  corner.** On a near-deterministic frontier the optimizer stopped where it
  first met `sigma_v = 0`, short of the maximum, in `sfm()`'s `"THT"` (by up to
  7.9 log-likelihood units), `"TSL"` (3.7), `"NU"` (1.1), `"NHN"` (0.9),
  `"NE"` (0.65) and the `_Z` models. Such a fit now walks `sigma_v` down from
  the interior and keeps the better point. Fits away from the corner are
  untouched.

* **Several likelihoods were wrong far from the optimum, where the optimizer
  can wander.** `sfm("NE_Z")` and `ttsfm("TTNE")` formed an exponentially
  tilted normal by adding two large terms that cancel, and could return
  log-likelihoods near 1e208; both now use the cancellation-free form `NE`
  already used. `sfm("NU")` lost the width of a narrow uniform interval and
  rewarded `theta -> 0`. `selsfm(model_name = "kts")`, and `psfm()`'s simulated
  `"GTRE"`, `"GTRE_Z"` and `"TRE_Z"`, floored a density in levels, so a poorly
  fitted observation or firm cost at most a fixed amount; they now work in logs.
  `psfm()`'s
  `"PL80"`, `"BC92"`, `"K1990"`, `"K1990modified"` and `"GTRE_Z"` dropped a firm
  whose contribution was not finite instead of penalising it, the defect fixed
  for other models as A56 and A114.

* **`zsfm()` and `lcsfm()` polish a fit that stopped short of a maximum**, as
  `sfm()` has since A62: when a Newton step from the returned point still
  predicts a gain, the fit is continued. A fit already at a maximum is
  unchanged.

* **`psfm()`'s `"TFE"`, `"TFE_WMLE"` and `"FD"` start a cost frontier from a
  cost-oriented fit.** Their starting values came from a production-oriented
  fit of the residuals whatever `inefdec` said.

* **`psfm_bootstrap()` refits each replication as the model that was fitted,
  to convergence, and rejects TFE's boundary refits.** Three defects, each of
  which gave wrong standard errors without a warning:
  - A `psfm(model_name = "GTRE", estimator = "sml")` fit was refitted with
    `psfm()`'s default `"fiml"`, whose parameters come in a different order,
    and the results were read in the `"sml"` order: every reported standard
    error belonged to another parameter. The refit now uses the fit's
    estimator, and its `halton_num`, simulation settings, `gamma`,
    `tfe_lambda_max` and `Method`.
  - `maxit.bobyqa` and `maxit.optim` defaulted to 1. Without the particle swarm
    (`"TFE"`, `"TFE_WMLE"`) a refit could not leave its starting values, the
    fitted estimates, so every `"TFE_WMLE"` standard error was exactly 0. With
    the swarm on, a refit could not leave the swarm's box around those values,
    which truncated the bootstrap distribution. Both now default to `NULL`,
    meaning `psfm()`'s own budgets.
  - The check that drops refits on a degenerate boundary tested the total
    sigma, which never nears zero when only sigma_u or sigma_v collapses. It now
    tests both components, and for `"TFE"` it treats lambda at
    `tfe_lambda_max` as that boundary. Such refits used to count as draws, which
    gave lambda a standard error of 0.

  Measured against the Monte Carlo spread of the convergence study's estimates
  on the same design (N = 100, T = 10, 30 replications), the bootstrap standard
  errors now track it for every supported model. For `"GTRE_FML"`, `"TRE"`,
  `"TRE_Z"` and `"GTRE_Z"` they are unchanged. A `"TFE"` bootstrap on such a
  short panel now reports that its refits fail, instead of returning a standard
  error of 0. Running to convergence costs time: a simulated-ML `"GTRE"`
  bootstrap took 5.5 times as long in that comparison.

Each fix below changes estimates on at least some data. Before the fix, the
wrong result came without an error or a warning.

* **`lcsfm("LCM")` and `lcsfm("LCM_Z")` could stop at a worse optimum with one
  class's `sigma_u` at zero**, that class's `sigma_v` absorbing the composed
  error. In simulations with two well-separated classes this happened in 4 of
  1,200 fits, each 4.6 to 58.6 log-likelihood units below a maximum the
  same function reaches from a better start, with no warning. When the fit
  ends with a class scale below 2% of that class's composed scale, it now
  reruns from three restarts of that class and keeps the best objective.
  Other fits are unchanged and cost nothing extra. A `start_val` you supply is
  used as given.

* **`psfm("TRE_Z")` and `psfm("TRE")` could stop at `sigr` = 0 below a
  better interior maximum.** `sigr` enters the likelihood only through its
  absolute value, so `sigr` = 0 is a stationary point for any data, and a fit
  could end there with no warning and an `NA` standard error. In simulation
  (TRE_Z, 100 firms, T = 10) this happened in 2 of 250 fits, each 0.015 to 0.22
  log-likelihood units below the interior maximum. When the fit ends with
  `sigr` below 2% of the noise scale (`sigv` for `"TRE_Z"`, `sigma` for
  `"TRE"`), it now reruns from three interior values of `sigr` and keeps the
  best objective. A fit whose maximum really is at `sigr` = 0 keeps it. Other
  fits are unchanged and cost nothing extra. A `start_val` you supply is used
  as given.

* **`spec_test()`'s bootstrap p-value is equal-tailed.** It used to count
  bootstrap draws with |z*| >= |z|, which is valid only if the null
  distribution of z is symmetric about zero. It is not: under a correct
  normal/half-normal pair z is shifted and skewed to the left, so a statistic
  pushed to the right by a wrong pair was judged against the long left tail,
  and power could fall BELOW size. Against half-normal data with a quarter of
  the units given exponential inefficiency, rejection at 5% fell from 0.043 at
  n = 250 to 0.019 at n = 2000; it now rises from 0.097 to 0.584 (1000
  replications, `B = 199`). The p-value is now
  2 min(P(z* >= z), P(z* <= z)), so the smallest attainable value is
  2 / (B + 1).

* **`selsfm()` and `ivsfm()` read row names as row positions.** On data that had
  been subset or reordered they paired the response with the wrong rows of the
  selection index, the endogenous regressors and the instruments. `ivsfm()` also
  ignored transformations in `instruments` and `uhet`: `~ I(w^2)` was read as
  `~ w`. Rows missing an instrument are now dropped.

* **`predict(newdata = )` takes factor levels, and the constants behind `poly()`
  and `scale()`, from the estimation sample.** They were rebuilt from `newdata`,
  which predicted from the wrong columns.

* **`fitted()`, `residuals()` and `predict()` use the right coefficients.** A
  regressor named like a scale parameter (`sigma`, `lambda`, `gamma`) got that
  parameter's value; `psfm("TRE_Z")` and `"GTRE_Z"` lost their intercept; and
  `selsfm()` returned unselected rows.

* **Missing values in a transformed or factor term** (`log(x)`, `I(z^2)`) could
  drop different rows from the frontier and the `| z` segment. With equal counts
  the two were misaligned; otherwise the fit failed.

* **`shapehet` efficiency scores** used the shape coefficients as frontier slopes
  and one shape for every observation. Most starting points also carried recycled
  values in the shape block, and missing regressors misaligned it.

* **`psfm("TFE_WMLE", gamma = TRUE)` scored efficiency with gamma in place of
  lambda.**

* **`moment_range()` used sign-flipped residuals for cost frontiers**, so it
  reported wrong skewness for a correctly skewed fit.

* **`vcov()` on a `selsfm("kts")` fit** returned the four scales' variances on the
  log scale.

* **`meanefficiency()` could return 0** for `"NLN"`, `"NW"`, `"NGB2"` and `"NNAK"`
  when inefficiency is concentrated on a short interval.

* **`logLik()`, `AIC()` and `BIC()` are `NA` for `ttsfm("TTNLS")`.** They treated
  the residual sum of squares as a negative log-likelihood.

* **`offset()` terms, and `weights` with `estimator = "cols"`, `"acols"` or
  `"cmle"`, are refused.** Both used to be ignored.

* **`marginal_effects()` reports a discrete change for a dummy determinant**,
  E[u | z_k = 1] - E[u | z_k = 0] per observation (and the same for Var[u]),
  instead of a derivative. Columns are named `DeltaE_u.<z>`. The new
  `discrete` argument also gives a named ordinal the change per unit across its
  range, and switches a factor's dummies as a group. `discrete = NULL` restores
  the earlier all-derivative output.

* **`marginal_effects()` switches a `scaling` factor's dummies as a group.**
  `sfm(scaling = ~ f)` dropped the factor information from its design when it
  removed the intercept, so for an observation in level `c` the level-`b`
  effect was computed with both dummies switched on, a combination no
  observation can have. Each level is now compared with the reference level,
  as the documentation already said and as `uhet` and `muhet` designs did.

### Panel efficiency scores

* **Panel efficiency scores that disagreed with their own model.** The GTRE
  family (`"sml"`, `"fiml"`, `GTRE_Z`) and `TFE_WMLE`
  no longer clamp the residual at zero before the posterior (`U` was off by up
  to 0.38); `psfm("FD")`'s `exp_u_hat` is now E[exp(-u)|e], not exp(-E[u|e]);
  and `psfm("GTRE", inefdec = FALSE)` by `"fiml"` reports the cost frontier's
  intercept with its own sign and scores the correctly oriented residual.

* **`psfm("PL80_MVTN")`: exact likelihood and exact scores.** Every
  covariance in the likelihood is equicorrelated, so for rho >= 0 each orthant
  probability is a one-dimensional integral over a common factor, now
  computed by adaptive Gauss-Hermite quadrature to about twelve digits. It was
  `mnormt::sadmvn()` at its defaults, which at T = 10 does not reach its
  tolerance and whose status was discarded: `logLik` was off by 0.039 at
  N = 40, and by more in the tail. rho < 0 uses the same integral with an
  imaginary factor, taken through its saddle point; `mvtnorm`'s Miwa rule,
  used there before, took about a minute per firm at T = 10, so a fit that
  tried a negative rho at T >= 9 effectively hung, and it was off by up to
  0.02 in the log near the bound. `u_hat` is now E[u | e] (Tallis 1961) and `exp_u_hat`
  E[exp(-u) | e] (the truncated normal's moment generating function); `u_hat`
  was a documented approximation, off by up to 0.145, and `exp_u_hat` was
  `exp(-u_hat)`. Fits are also much faster: 7 s instead of 503 s on a
  T = 6, N = 100 panel.

* **`psfm("TRE")` and `psfm("TRE_Z")` now score the posterior of the model
  they fit.** `U` is E[exp(-u_it) | e_i], integrating over the
  firm effect alpha_i by adaptive Gauss-Hermite quadrature. `"TRE"` used a
  plug-in (the firm-mean residual plus sqrt(2/pi) sigma_u, then a clamp at
  zero) and was off by up to 0.16; `"TRE_Z"` left alpha_i out of the residual
  altogether, charging the firm effect to inefficiency (off by up to 0.11).
  Both now also store `u_hat`, E[u_it | e_i] under the same posterior, so
  `efficiency(type = "jlms")` answers for them instead of refusing.

* **`psfm("GTRE_Z")`'s scores use the likelihood's own sigma_h,i.**
  The likelihood sets each firm's persistent scale to the firm mean of
  sqrt(exp(zp_it'delta_h)); `U` and `H` read `zp` at the firm's first row
  instead. The two agree when `zp` is constant within firm. When it is not,
  `H` was off by up to 0.14 on a test panel; it now uses the firm mean.

* **`psfm("FD")` reported the wrong efficiency scores.** The fit itself (coefficients, standard errors, log-likelihood) was correct and is
  unchanged; `u_hat` and `exp_u_hat` were not, because the loop that builds
  them re-derived the composed residual with its own indices instead of
  reusing the ones the likelihood had already resolved. Two things were wrong
  in it, and nothing fed back into the optimisation, so neither could show up
  as a convergence problem.

  First, the scaling function's coefficients were read from
  `opt$par[3 + length(n_x_vars) + qq]`. `n_x_vars` is a *count*, so
  `length(n_x_vars)` is `1` whatever the model: with two or more regressors
  the loop read a frontier slope where a scaling coefficient belongs. The
  likelihood uses `n_x_vars + 3 + qq` and was right; the two sites disagreed.
  Second, the scaling function was applied as `diff(z'delta)` rather than
  `diff(exp(z'delta))`, although `h = exp(z'delta)` is the Wang and Ho (2010)
  scaling function that the same function's `h_hat` forms correctly.

  Both are fixed by forming the quantity exactly as the likelihood forms it,
  from the same `beta` and `delta` vectors `h_hat` uses, so the two cannot
  drift apart again. On a 80-firm, 6-period design with two regressors this
  moves mean `exp_u_hat` from 0.413 to 0.303 and the standard deviation of
  `u_hat` from 0.36 to 0.89. The new values agree with an independent
  computation of the Wang and Ho posterior mean to 2.7e-15; the old ones
  differed from it by up to 5.4.

* **`psfm("SSFE")` reports efficiency per observation.** `$u_hat` and
  `$exp_u_hat` held one value per firm, while `efficiency()` and
  `predict(type = "efficiency")` are per observation, so the scores were
  recycled against the rows of the data and most rows got another firm's
  score. They are now repeated on each of the firm's rows, as `"SSRE"` already
  did. `$alpha_hat` stays one value per firm.

* **`psfm("FD")` and `psfm("TFE_WMLE")` scores follow the rows of `$data` when
  the data are a `plm::pdata.frame` whose rows are not in panel order**, such
  as one subset by `d[sample(nrow(d)), ]`. A `pdata.frame` was used as given,
  while these two models place `exp_u_hat` and `u_hat` by each unit's position
  among the stacked units, so the scores were attached to other firms' rows
  (correlation with the true efficiency fell from 0.89 to 0.25 for `"FD"` in one
  example), with no warning. `psfm()` now sorts such a `pdata.frame` by its
  index, as it already sorted a plain data frame, and says so. Estimates were
  not affected; sorted `pdata.frame`s, including every one built by
  `pdata.frame()` itself, are unchanged.

### Cost frontiers

* **`psfm()`'s random-effects cost fits now mirror the production fits
  exactly.** A cost fit of -y should be the production fit of y with
  the frontier negated. Two things broke that for `"TRE"`, `"TRE_Z"` and
  `"GTRE_Z"`. The starting values decomposed the residuals as if every
  frontier were a production one, so on a cost frontier sigma_u collapsed and
  the intercept moved the wrong way: `"GTRE_Z"` stopped 2.0 log-likelihood
  units short. And the simulated firm-effect draws entered with a fixed sign,
  so the cost objective at mirrored parameters was not the production
  objective: the same model, but a different finite set of draws. Both now
  follow the orientation. The three cost fits now match their mirrors to
  1e-7 in log-likelihood (they were off by 2.0, 0.39 and 0.08). Production
  fits are unchanged.

* **`sfm(estimator = "cols")` and `"cmle"` scored a cost frontier on the wrongly
  oriented residual.** The estimates were right; `exp_u_hat` was off by
  up to 0.9.

* **`copsfm(inefdec = FALSE)` maximised the density of `v - u` instead of
  `v + u`.** The scales and intercept were wrong: on clean data with a true
  `sigma_u` of 1, it reported 0.031. Production fits were unaffected. **Re-run
  any `copsfm()` cost fit made with 1.2.0.**

* **`sfm(estimator = "cols", inefdec = FALSE)` returned the frontier
  coefficients with the wrong sign.** **Re-run any COLS cost fit made with
  1.2.0.**

* **`efficiency(logDepVar = FALSE)` applied the production formula `1 - u/f`
  to cost frontiers.** It now reports `f / (f + u)` (issue #2).

* **Methods could read a cost fit as a production fit.** This happened when
  `inefdec` was passed as a variable, or when the fit was made inside a
  function. Orientation is now recorded on the fit as `$inefdec` and read from
  there. `composed_cdf()`, `lcsfm_homogeneity()`, the robust residuals and
  `predict(type = "response")` stop if the orientation cannot be determined.
  They no longer assume one.

* **`sfm()` starts NR, NE, NG, NNAK, NW, NTN and TSL cost frontiers from the
  mirrored production start, so a cost fit reaches the same maximum as the
  production fit of the negated data.** The moment starts (`.nr_start()`,
  `.ne_start()`, the NG/NNAK/NW candidate builders, the NG-as-NE and NTN
  seeds, and the NNAK/TSL COLS starts) read the raw OLS residuals and shifted
  the intercept up by E[u], which is right only for a production frontier. On a
  cost frontier the residual skew has the opposite sign, so most of these
  starts were discarded or pointed the wrong way, and the fit could stop short
  of the maximum: on one 300-observation sample a cost `"NR"` fit returned a
  log-likelihood of -214.12 where the mirrored production fit reaches -204.32.
  The starts are now computed on the production-oriented problem and the
  frontier coefficients mirrored back. Cost fits of these models may move;
  production fits are unchanged.

* **`psfm("GTRE", estimator = "seq2")` handles a cost frontier.** The moment
  inversion behind `"GTRE_SEQ2"` (and the two-step start `"GTRE_FML"` compares
  against its random-effects start) took the third moments of the residuals
  and firm effects as if every frontier were a production frontier. A cost
  frontier's inefficiency skews them to the right, which the inversion read as
  no inefficiency at all, and the intercept was shifted the wrong way. The
  residuals are now taken in the frontier's own orientation, so a cost fit of
  `-y` is the mirror of the production fit of `y`: the same variance
  parameters and standard errors, with the intercept and slopes negated.
  Production fits are unchanged.

* **`ivsfm(inefdec = FALSE)` reported `rho` with the wrong sign.** The
  conditional mean of `v` given the reduced-form errors was subtracted after
  the cost sign flip instead of before it, so for a cost frontier `rho` was the
  correlation of the reduced-form errors with -v. With corr(v, xi) = +0.7 a cost
  fit reported about -0.7. It now reports +0.7, and a cost fit of -y is the
  production fit of y with `rho` negated. The old likelihood was the new one with
  `rho` negated, so the log-likelihood, the frontier, `sigma_u`, `sigma_v`,
  `jlms` and `endogeneity_test()`'s statistics move only within optimizer
  tolerance. Production
  fits are unchanged.

* **`psfm(model_name = "TFE")` cost frontiers start from the right
  orientation.** The start fitted lambda to the raw within residuals, which a
  cost frontier skews the other way, so lambda started near 0 and the fit
  could stay there (in one simulated panel, log-likelihood -272.2 against
  -244.5 for the mirrored production fit). The residuals are now taken in the
  production orientation first, as the moment starts for `sfm()` already are,
  and the cost fit mirrors the production fit.

### Every formula-based entry point

* **`predict(type = "response")` shifts the frontier by E[u | e], the same u
  that `efficiency(type = "jlms")` reports.** A fit without a stored `u_hat`
  (`"NHN"`, `"NHN_Z"` and others) used `-log(exp_u_hat)`, which is smaller than
  E[u | e] by Jensen's inequality; those fits now use the JLMS predictor rebuilt
  from their posterior. A fit that stores only the Battese-Coelli score
  (`sfm()`'s `"NR"`, `"NG"` and `"NNAK"`, or any other fit with only
  `exp_u_hat`) is now refused rather than approximated.

* **A transformed response was fitted untransformed.** With
  `log(q) ~ log(K)`, `sfm()`, `zsfm()`, `lcsfm()`, `ttsfm()` and `psfm()`
  fitted `q` in levels. The left-hand side is now evaluated as written, and the
  bootstraps in `gof_test()`, `lcsfm_homogeneity()` and `psfm_bootstrap()` are
  fixed with it (#78).

* **`log(y) ~ .` no longer puts `log(y)` on its own right-hand side.** The dot
  was expanded after the transformed response had been added to the data as a
  column, so `sfm(log(y) ~ ., data = d)` regressed `log(y)` on itself and
  returned a meaningless fit. The dot is now expanded against the data as
  supplied, so it means every column except the response, as in `lm()`. This
  affects `sfm()`, `zsfm()`, `lcsfm()`, `ttsfm()` and `psfm()` with a
  transformed response and a `.` on the right.

* **`fitted()`, `residuals()` and `predict()` drop the rows the fit dropped for
  a missing determinant or instrument.** A row with `NA` only in a variable of
  `uhet`, `vhet`, `muhet`, `scaling`, `shapehet`, `hhet`, `ghet`, `whet`,
  `classhet` or `ivsfm()`'s `endogenous`/`instruments` was excluded from the
  fit but kept by these methods, so they returned more values than `nobs()`
  and `predict(type = "response")` recycled E[u | e] against the wrong rows,
  with only base R's length warning. `gof_test()` and the `texreg` method use
  the same row rule and are fixed with them.

* **`predict(newdata = )` and `residuals()` handle a `y ~ .` frontier.**
  `predict()` expanded the `.` against `newdata`, so an extra column there
  (an id, say) made the reference frame fail and the fallback dropped the
  estimation factor levels: a row at level `"b"` got no `fb` effect, without
  a warning. `residuals()` and `fitted()` checked completeness only on the
  variables named in the formula, so with a `.` frontier and a missing
  regressor they recycled the response against the shorter fitted vector,
  with only a base-R length warning. Both now take the terms and the complete
  rows from the estimation data, as the fit did.

### `sfm()`

* **`"NW"` often stopped at the least-squares point**, with `sigu` near 0,
  below a finite interior maximum: on one reported sample 31.67 against 38.03.
  It now starts from a grid over the Weibull shape and the noise share and
  keeps the best, as `"NG"` and `"NNAK"` do. The shape is capped at 20: on
  some samples the likelihood rises forever as `k` grows, with `sigu` and the
  intercept growing together and no finite maximum, and a fit that reaches
  the cap now says so in a warning and in `$nw_on_ridge`.

* **`"NGE"` and `"TSL"` overstated their log-likelihood as `sigma_v` -> 0**,
  by up to 0.03, and `"NGE"` stopped up to 0.74 short of the maximum there.
  The term `-eps^2/(2 sigma_v^2) + log Phi(z) + z^2/2` was formed by
  subtracting two numbers of size `eps^2/(2 sigma_v^2)`, ~7e12 at
  `sigma_v = 4e-7`. `"NE"` already avoided this; the same fix now covers
  `"NGE"`, `"TSL"`, `"NE"` with `vhet`/`uhet`, `esfm()`, and the
  `"NGE"`/`"TSL"` efficiency scores. Fits away from that boundary are unchanged.

* **`"NE_Z"` now returns `exp_u_hat`, `u_hat` and `u_posterior`**, so
  `efficiency()`, `efficiency_ci()` and `predict(type = "efficiency")` work on it,
  as they already did for `"NE"` with `uhet`. It used to store no efficiency
  score at all.

* **`"NW"` and `"NLN"` are now fitted by quadrature instead of simulation.**
  At the default number of draws, the simulated log-likelihood was off by 0.3
  to 0.5 at n = 500. That was enough for `sigu` and the shape parameter to
  change with `Nsim`. The new estimates are the exact maximum likelihood
  estimates. They can differ substantially from the old ones where the
  likelihood is flat. `integration = "simulate"` restores the old estimator
  (#65).

* **`"NHN_Z"` and `"NE_Z"` could stop far short of the maximum.** They now
  start from an unconstrained log-scale fit and polish with `nlminb()`. On
  `panel89`, the old start ended at a log-likelihood of 773.2 after more than
  100 s. The new start reaches 879.85 in a few seconds.

* **A fit can no longer be reported as converged at a point that is not a
  maximum.** Before reporting standard errors, `sfm()` computes the Newton
  decrement. If it exceeds 1e-4, `sfm()` polishes with `nlminb()`, and warns
  if the point is still not a maximum. The result is recorded in
  `$stationarity`.

* **`"NR"`, `"NTN"` and `"NHN_Z"` handle the `sigma_v -> 0` corner.** On some
  samples the likelihood is highest where the noise vanishes. `"NR"` and
  `"NTN"` now probe that corner and move there only when the likelihood is
  higher by more than 1e-4. `"NTN"`'s probe also starts from the fit moved
  onto the frontier, so it does not depend on where the interior fit stopped. A fit on the corner is flagged
  (`$sigma_v_at_bound`, or `$ntn_sigma_v_at_bound` for `"NTN"`), reports `NA`
  standard errors and gives a warning. Interior fits are unchanged.

* **`"NTN"` had two more defects.** Near the lower bound of `lambda`, its
  log-likelihood lost all precision and could exceed OLS's, which is
  impossible there. It could also end below the `"NHN"` fit it nests, on 200 of
  2,700 test fits. The likelihood is now computed exactly, and each fit is
  checked against `mu = 0` (#55).

* **The `"NG"` and `"NNAK"` likelihoods were wrong far from the frontier.** The
  parabolic cylinder function they use was clipped below an argument of -37.4,
  wrong there by hundreds of log units. The far-tail terms also cancelled, and
  NG's log-likelihood read exactly 0 near a collapsed scale. All three are now
  exact. NNAK now uses NG's multistart. NG is checked against the NE model it
  nests (issue #45), and neither model can end below its own best start (#30).

* **`"TSL"` and `"NR"` could report log-likelihoods far above the true
  maximum** as a scale collapsed (`"TSL"` reported +2.55e40; issue #28). Both
  are now computed without the cancellation that caused it.

* **The `"NU"`, `"NHN"` and `"NHN_Z"` log-densities were floored at -708.**
  They are now computed in logs.

* **`sfm("NR")` tries several splits of the residual variance before it
  weighs the sigma_v = 0 corner, so it no longer reports a deterministic
  frontier when a higher interior maximum exists.** The single moment start
  could land in the corner's basin, and the corner probe then compared the
  corner only against that fit. On one sample this returned the corner
  (log-likelihood -199.33, with every standard error NA and the
  deterministic-frontier warning) where an interior maximum at -197.04 exists.
  Five noise-share starts are now polished and the best kept before the corner
  probe. Affects NR fits without `start_val`.

* **`vcov()` and `confint()` on a robust fit agree with its reported standard
  errors.** For `robust = "mlqe"`, `"psi"` or `"mdpd"`, `print()` and
  `summary()` showed sandwich standard errors, but `vcov()` returned the
  inverse Hessian of the divergence, which is not its covariance, and
  `confint()` used that. The fit now stores the sandwich covariance as
  `$vcov_robust` and `vcov()` returns it. A robust fit saved by an earlier
  version falls back, with a warning, to a diagonal matrix of the reported
  standard errors.

* **`estimator = "cols"`, `"acols"` and `"cmle"` move a cell-means frontier up
  by E[u].** The moment estimators corrected only a column named
  `(Intercept)` (or a constant column), so with `y ~ 0 + f + x`, whose factor
  dummies span the constant without any of them being constant, the frontier
  stayed at the OLS line: fitted values and efficiency scores differed from
  the equivalent `y ~ f + x` fit (by up to 0.5 in fitted values and 0.2 in
  technical efficiency in a 600-observation example), and CMLE, which starts
  from ACOLS, could settle at a near-zero `sigu`. The correction now goes
  through whatever combination of coefficients represents the constant, so
  both parameterisations give the same frontier. The standard errors of the
  shifted coefficients are reported as `NA`, as the intercept's already were
  without a delta-method correction.

### `psfm()`

* `"GTRE_Z"`: a variance segment holding one covariate and no intercept, as
  in `y ~ x | -1 + z | 1`, was treated as a constant. The likelihood read the
  coefficient as a log variance and never multiplied it by `z`, so `z` and
  `z^3` gave identical fits. It now uses the covariate, in the likelihood and
  in the OPG scores. Fits with two intercepts now name them by block
  (`"(Intercept x)"`, `"(Intercept h)"`) instead of repeating `"(Intercept)"`,
  and `$z_spec` is found by position, so a block without an intercept has one.
* `model_name = "GTRE"` with the default estimator checks for a balanced panel
  on the rows the fit keeps. A panel balanced on paper but with a missing
  value stopped with an error in the FIML branch, where it should have fallen
  back to `estimator = "sml"` with a warning. The error, when `"fiml"` is asked
  for explicitly, now points to `estimator = "sml"` rather than to
  `model_name = "GTRE"`, which means FIML.
* `collinear_action = "warn_drop"` dropped every variance segment along with
  the collinear regressor, so `y ~ x1 + x2 | z` was fitted as `y ~ x1 | 1`
  without a word, and a frontier written with `-1` regained its intercept.
  Only the collinear terms are removed now.
* **`"TRE"` and `"TRE_Z"` are now fitted by their exact likelihood.** The
  firm effect is integrated out by adaptive Gauss-Hermite quadrature centred
  on each firm's mode (new argument `integration`, default `"quadrature"`),
  in place of the simulated average over `halton_num` draws. That is exact to
  machine precision, deterministic, and three to four times faster per fit, on
  balanced and unbalanced panels alike. Every TRE and TRE_Z fit moves by the
  simulation error it used to carry. That error is small on short panels and
  not on long ones: at T = 20 the simulated fit's `sigr` had 38% higher RMSE
  and 95% Wald coverage of 0.81 against 0.93 exact, and its reported
  log-likelihood was off by up to 8. At T = 5 the two agree. `halton_num`,
  `rand.gtre` and the `sim_*` arguments no longer affect these fits;
  `integration = "simulate"` reproduces earlier results. `simulation_se()`
  refits a simulated TRE fit by simulation and refuses a quadrature one, which
  has no simulation variance. `psfm_bootstrap()` refits with the integration
  the fit used.

* **`"GTRE"` with the default `estimator = "fiml"` predicted the wrong
  quantity as transient efficiency.** It applied the two-component
  normal--half normal posterior to the raw residual, which in this model still
  carries the individual effect and the persistent inefficiency, so persistent
  inefficiency was charged to the transient term; `sigma_r` and `sigma_h` did
  not enter the calculation at all. Both routes to the four-component model
  now use the closed-skew-normal posterior of Colombi, Kumbhakar, Martini and
  Vittadini (2014), which `estimator = "sml"` already used, so the two report
  the same quantity. On a benchmark design the default's efficiency RMSE was
  0.237 against the simulated route's 0.156 at near-identical parameter
  estimates. **Re-run any `estimator = "fiml"` efficiency prediction made with
  1.2.0.** Parameter estimates, standard errors and log-likelihoods are
  unaffected; `estimator = "sml"` is unchanged to the last bit.

* **`"GTRE"` (default `estimator = "fiml"`) gave platform-dependent
  estimates.** The final stage could stop just short of the maximum on a flat
  ridge. On `USUtilities`, Windows stopped at a log-likelihood of 575.9013 and
  macOS reached 575.9059. The fit now runs the same stationarity check and
  polish as `sfm()`, records it in `$stationarity`, and both platforms reach
  575.9059.

* **`"GTRE"` by simulated ML averaged its antithetic draws on the log scale.**
  That is a geometric mean, so the log-likelihood was biased down: by 0.23 on a
  60x5 panel at the default number of draws. Raised by Chris Parmeter.

* **`"TRE_Z"` could report a negative `sigma_r`**, on about 7% of samples.
  `sigma_r` is now held positive from the first optimizer stage.

* **`"PL80_MVTN"` could stop short of a maximum, or fail to start.** It now
  runs a derivative-free stage between two L-BFGS-B runs, as the other models
  do.

* **`"FD"`, `"TFE"` and `"TFE_WMLE"` were not reproducible.** Their starting
  values were drawn without a seed, so repeated fits differed by up to 3e-4 in
  relative terms, and each fit advanced the caller's random-number stream.
  Both problems are fixed.

* **`"LS"` reported standard errors that were far too small.** `beta` is
  estimated from `y - delta_t * alpha_i`, so its variance must be built on `X`
  orthogonalized against the factor's own derivatives (`delta_t` for
  `alpha_i`, `alpha_i` for `delta_t`). It was built on the raw `X` instead, as
  though the factor were not in the model, which understates it whenever `X`
  and the factor share any variation. On the convergence design the average
  reported standard error was 0.40 of the actual spread of the estimates, so a
  nominal 95% confidence interval covered 56% of the time. It is now 1.01 and
  95%. Coefficients, `delta`, the firm effects and the inefficiency scores are
  unchanged to the last bit; only the standard errors, the t-values and
  anything derived from them move. **Re-run any inference on a `"LS"` fit.**
  `"CSS"` was never affected; it already residualized on each firm's
  `(1, t, t^2)`.

* **A `plm::pdata.frame`'s own index is used when `time` is not given.**
  `?psfm` says a `pdata.frame` supplies the panel index, but with `time = NULL`
  its time index was ignored and periods were numbered 1, 2, ... in row order
  within each unit. On a panel with gaps, `"BC92"`, `"K1990"`,
  `"K1990modified"`, `"CSS"` and `"LS"` were fitted against the wrong periods.
  `psfm()` now takes `time`, and `individual` if it is omitted, from the
  `pdata.frame`'s index. Gap-free panels whose periods run 1, 2, ... are
  unaffected.

* **`psfm("K1990")` gives the same fit for calendar years as for 1, ..., T.**
  Kumbhakar's logistic path used the raw time value, so with a `time` column
  of years such as 2001, 2002, ... the path saturated: in one example the fit
  ended 60 log-likelihood units below the maximum, with `c` on its bound. Periods are now counted from 1 at the panel's first. Fits
  whose periods start at 1 are unchanged, as are `"BC92"` and
  `"K1990modified"`, which use only differences of `t`.

* **`mundlak` averages the regressors as the frontier uses them.** With
  `y ~ log(x1) + x2` and `mundlak = ~ .`, the added term was the firm mean of
  `x1`, not of `log(x1)`, and a factor regressor got no mean at all. The means
  are now of the design-matrix columns the terms build, as `"SSCRE"` does: the
  example adds `mbar_log.x1.` and `mbar_x2`, and a factor adds one mean per
  dummy column. Formulas of plain variables give the same columns and names as
  before.

* **`psfm("GTRE")`'s default `"fiml"` estimator respects `- 1`.** It always
  estimated an intercept, so a frontier written without one was fitted with
  one. The intercept is now held at zero and has no row in `$out`.

* **`"KSS"` standard errors were too small whenever a regressor moves with the
  firm effects.** They used the period-centred regressors as they stand, but
  the iteration converges to the estimator that projects them off the
  estimated basis and loadings. They now follow Bai (2009, Theorem 3). On a
  design with `x` correlated with the effects, 95% intervals covered 75% of
  the time before and 94% after; with `x` unrelated to the effects they barely
  move.

* **`"KSS"` no longer smooths by default on panels shorter than 40 periods.**
  The cross-validated penalty flattened the basis on short panels, and what it
  missed of the firm effects stayed in the residual, correlated with `x`. With
  `x` correlated with the effects and a sine-shaped factor, the default biased a
  true slope of 0.5 by 0.1 to 0.3 at T = 6 to 16, and 95% intervals covered 0%
  to 36% of the time. Unsmoothed, the slope was unbiased at every T. The
  number of factors is chosen unsmoothed too: it can then run to its cap of
  floor(T/2), which leaves the slope unbiased, while choosing it smoothed
  picked too few factors far more often in a noisy design (32% to 95% of
  draws, against 0% to 51%), which biases the slope.
  `kss_smooth = "gcv"` (new) or a number smooths anyway, `$kss$smooth_auto_off`
  says when the default skipped it, and a `kss_smooth` that is not `"auto"`,
  `"gcv"` or one non-negative number is refused.

* **`mundlak` averages over the rows the fit uses.** A row dropped for a missing
  value elsewhere in the formula still entered its firm's mean, so on such data
  the `mbar_` columns were not the means of the sample being fitted (off by up
  to 0.7 in one example). Data without missing values are unchanged.

* **A period column whose labels are not numbers works in `"BC92"`, `"K1990"`,
  `"K1990modified"`, `"CSS"` and `"LS"`.** `time = "per"` with labels such as
  `"p1"`, `"2001Q1"` or dates was read with `as.numeric()`, which gave `NA`:
  `"BC92"` and `"K1990"` returned their starting values (decay parameter 0, the
  intercept off by 0.67 in one example) without an error, and `"CSS"` and `"LS"`
  stopped with "NA/NaN/Inf in foreign function call". Such periods are now
  numbered 1, 2, ... in time order: digit-aware for labels such as `"t2"` and
  `"t10"`, by level for an ordered factor or one with levels set in time order,
  and as dates for `Date` columns. Labels with no digits (`"Jan"`) are refused,
  since their order cannot be inferred. Numeric periods, and factors or strings
  of numbers such as `"2001"`, are unchanged. The rows of every `psfm()` model
  are put in the same time order, so `"FD"` no longer differences
  `"t1", "t10", "t11", "t12", "t2"` in that order (its slope was off by 1.8 in
  one example).

* **`"CSS"` standard errors were too large when a firm has fewer than three
  periods.** Such a firm's own quadratic in time fits its rows exactly with
  as many parameters as it has periods, but the residual degrees of freedom
  subtracted 3 for every firm. With 8 of 30 firms observed twice, `df.residual`
  was 56 instead of 64 and every standard error 7% too large. Each firm now
  counts the rank of its own `(1, t, t^2)`, which reproduces least squares on
  firm-specific quadratics exactly. Panels where every firm has three or more
  periods are unchanged.


### Other entry points

* **`ivsfm(model_name = "IVLIML")`, the default estimator, could converge to
  a corner of its parameter box** at `rho = -0.995`. This happened on 27 of
  300 draws at `rho = 0.8`. It now starts from the `"IVCF"` solution, and runs
  about twice as fast.

* **`zsfm(model_name = "ZISF_Z")` often stopped in a spurious local
  optimum**, on 7 of 50 test samples. It now starts from several points, as
  `"ZISF"` does.

* **`zsfm()` could stop on the edge of its last search stage and report
  convergence.** That stage only searches within 0.5 of the previous stage's
  result; when that result was far off, a parameter ended on the edge. Such a
  fit is now searched again within the parameters' own bounds.

* **`ttsfm(model_name = "TTNE")` clipped the exponents in its
  log-likelihood.** It is now computed exactly.

* **`ttsfm(model_name = "TTHN")` could replace `optim()`'s result** with
  another stage's on a tie at rounding level.

* **`psfm_bootstrap(seed_offset = k)` reused all but one seed of the run at
  `k - 1`.** The default `seed_offset = 0` seeds as before.

* **`copsfm()`'s integral over `u` missed the spike a tail-dependent copula
  puts in the tails of `eps`**, by up to 30 log units per observation. Nodes
  are now placed per observation, to about 1e-10. Estimates change for the
  tail-dependent families, most on data with observations in the tails; fits
  take three to five times as long.

* **`copsfm()` often stopped at a spurious optimum with `sigma_v` near 0**
  when the data had real dependence between `v` and `u`. Its starting value
  for `sigma_v` assumed independence and, under positive dependence, fell to a
  floor of 0.001. In simulations at n = 400, 11 of 25 fits did this (Clayton
  5 of 5, Frank 4 of 5, Gaussian 1 of 5), each 11 to 129 log-likelihood units
  below the true parameters. The start no longer falls to that floor, and all
  11 now reach the maximum. Fits that started elsewhere are unchanged.

* **`efficiency()` on a `zsfm()` fit reported inefficiency for observations
  that are probably fully efficient.** `type = "jlms"` read the fit's `jlms`,
  which is E[u | e] within the inefficient regime, as E[u | e] over both;
  an observation with a 0.97 posterior probability of full efficiency came
  back at 0.84. `type = "bc"`, the default, refused. Fits now also store
  `u_hat` and `exp_u_hat` over both regimes, which `efficiency()` and
  `predict(type = "efficiency")` use. `jlms` and `post.prob` are unchanged.

* **`npsfm()` with `method = "SVKZ"` or `"SZ"` now always returns efficiency
  scores.** One point with `sigma_v(x)` floored at 0 used to drop them for every
  observation. Floored points now get the `sigma_v -> 0` limit (all residual,
  no noise); `print()` says how many there are.

* **`meanefficiency()` for `"NR"` uses the Rayleigh scale `sigu / sqrt(2)`
  that `sfm()`'s likelihood implies.** It read `sigu` as the Rayleigh scale
  itself, so the density, the quantiles, the closed form and the
  supra-percentile means all described a distribution with twice the variance
  of the fitted one, and the reported mean efficiency was too low.
  `composed_cdf()` already used the right scale.

* **`meanefficiency()` handles `shapehet` fits.** For `"NG"` with `shapehet`
  it now averages the gamma closed form over each observation's own shape, as
  it already did for the covariate-dependent scale models; before, it silently
  used the baseline shape for every observation. `"NNAK"` with `shapehet` is
  an error rather than a wrong answer. `sfm()` stores the shape design as
  `$shape_spec` for this.

* **`sfm(estimator = "cols")` no longer reports placeholders as estimates
  when the moment equations have no admissible solution with correctly
  skewed residuals.** For `"NG"` with a non-positive excess fourth moment it
  reported `sigu = 0` and `mu = 1` with `wrong_skew = FALSE` and no warning;
  `mu` is now `NA` (also under wrong skew) and the fit warns. For `"NHN"` and
  `"NE"`, the Type II failure of Olson, Schmidt and Waldman (an implied
  Var(u) above the residual variance) clamped `sigv` to about 1.5e-8 and
  reported it as an estimate; it now warns. A new `$moments_inadmissible`
  flags any of these cases and wrong skew.

* **`psfm_bootstrap()`'s degenerate-refit check is relative, and covers
  `"GTRE_FML"`'s inefficiency scales.** A refit was discarded when sigma_u or
  sigma_v fell below an absolute 1e-6, which depended on the units of the
  response and on the parameterization: a `"TFE_WMLE"` fit with `gamma = TRUE`
  dropped refits that the same fit with `gamma = FALSE` counted as draws, with
  sigma_u near 0.0002. A scale is now degenerate below 1e-3 of the model's
  total scale, whichever way `$out` reports it. For `"GTRE_FML"` the check
  tested `sigv` only; it now tests `sigv`, `sigu` and `sigh`. Bootstraps whose
  refits stay off the boundary are unchanged.

* **`psfm_bootstrap()` draws `"GTRE_Z"`'s persistent inefficiency with the
  likelihood's scale.** With `h_type = "parametric"` (the default for
  `"GTRE_Z"`) each firm's `sigma_h` came from the determinants on its first
  row, while the likelihood uses the mean over the firm's rows of
  `sqrt(exp(z'delta))`. The bootstrap now uses the same mean. Fits whose `h`
  determinants are constant within each firm are unchanged.

* **`psfm_bootstrap()`'s `"loglik"` column is the log-likelihood.** It held
  the minimised objective, which is the negative log-likelihood, so its sign
  was the opposite of `logLik()`'s.

* **`esfm(dist = "exponential")` could return a spurious fit with gamma just
  below 0.** For gamma < 0 the log density subtracted two log Phi values near
  -sigma_v/|gamma|, which loses every digit as gamma approaches 0 from below.
  The optimizer found that error: on a sample drawn from the model with gamma =
  -0.6 it stopped at gamma = -1e-8 with a log-likelihood 91.8 units above the
  normal fit, an LR p-value of 8e-42 against symmetry, and efficiency scores
  that meant nothing. The density and `Efficiency` now take that difference in
  closed form; they match direct numerical integration to about 1e-10 and tend
  to the normal density as gamma -> 0-. On that sample the fit is now gamma =
  -0.62, with LR p = 0.087. Exponential fits whose gamma came out within about
  1e-3 of 0 from below should be refitted; half-normal fits are unaffected.

* **`ivsfm()` refuses a frontier term that uses an endogenous variable without
  being listed as endogenous.** With `endogenous = ~ x2`, a frontier term such
  as `I(x2^2)` or `x1:x2` was treated as exogenous and used as its own
  instrument, which makes the estimates inconsistent. It is now an error that
  names the term. List it in `endogenous` too, with enough excluded
  instruments (for example `~ x2 + I(x2^2)` with `~ w1 + I(w1^2)`).

* **`skewness_decomp()` decomposes `v + u` for a cost frontier.** For
  `inefdec = FALSE` it reported the decomposition of `v - u`, so the
  inefficiency component, the total third moment, the mean, the median and the
  median-based measure all had the wrong sign. For `sfm("NHN")` and `sfm("NE")`
  they now describe the cost fit's own composed error; a cost `copsfm()` fit is
  refused rather than decomposed wrongly.

* **`gof_test()`'s bootstrap refitted every replication by plain maximum
  likelihood**, whatever the fit was. A fit with `weights`, a `robust`
  divergence or a moment `estimator` was tested against the null
  distribution of a different estimator. Each replication now refits with
  the fit's own `estimator`, `robust` and its tuning, and `weights`,
  evaluated once from the fit's call; a `weights` object that cannot be found
  is an error rather than an unweighted bootstrap.

* **`ivsfm()` with `uhet` left the exogenous environmental variables out of
  the reduced form.** APS (2017) project the endogenous block on every
  exogenous variable of the system; `ivsfm()` used only the frontier's
  exogenous regressors and the excluded instruments. Wherever an exogenous
  `uhet` variable moves the endogenous regressor, the reduced-form error
  absorbed its effect and `delta`, `sigma_u` and `rho` were biased: at
  n = 5000, a true `delta` of 0.5 was estimated at 0.71 and `rho` of 0.6 at
  0.53. Fits whose `uhet` variables were all endogenous, or were also listed
  in `instruments`, are unchanged.

* **`pcomposed()`, `pcomposed_model()` and `composed_cdf()` are accurate when
  the noise is much narrower than the inefficiency.** The quadrature put its
  nodes on the scale of `u`, so when `sigma_v` was small against it (lambda
  well above 1, common in fitted models) the noise CDF stepped from 0 to 1
  between two nodes. At lambda = 30 the probability below `q = -3` was off by
  5%, at lambda = 10 the one below `q = -8` by 80%, and the upper tail was
  just as wrong. The integral is now split into panels at the step and at
  multiples of `sigma_v` around it; relative accuracy is near 1e-12 up to
  lambda = 100 for every supported model. `gof_test()`'s probability
  integral transform uses the same code. Fits with lambda below 1 use the
  same nodes as before.

## New features

### Heteroskedastic noise beyond `sfm()`

* **`vhet` now exists in `ttsfm()`, `zsfm()` and `psfm("FD")`**, so the noise
  variance can depend on covariates in those families as it already could in
  `sfm()`:

  ```r
  ttsfm(y ~ x | z | zp, "TTHN", data = d, vhet = ~ zv)
  zsfm(y ~ x,           "ZISF", data = d, vhet = ~ zv)
  psfm(y ~ x | z, "FD", data = d, individual = "id", vhet = ~ zv)
  ```

  As in `sfm()` this is a named argument and not a further pipe segment: a
  fourth segment would give one character a third meaning in one formula.

  **Nothing moves when `vhet` is absent.** Every model above reproduces its
  parameters, standard errors, log-likelihood and efficiency scores exactly,
  bit for bit, against the previous code.

  Where it is implemented is decided by where `sigma_v` actually appears in an
  objective. `"TTNLS"` is refused, because nonlinear least squares targets
  `E[e] = sigma_u - sigma_w` and `sigma_v` never enters it: the package
  already reports the scales as `NA` there. Every `psfm()` model other than
  `"FD"` is refused: the simulated-ML families have no closed form once the
  noise varies within a firm, and the moment-based and fixed-effects
  estimators have no `sigma_v` in an objective at all.

  `psfm("FD")` needed a genuine generalisation rather than a substitution.
  First-differencing turns the noise into `Var(D v_i) = D diag(sigma_v,it^2) D'`,
  a tridiagonal matrix, where the homoskedastic case is `sigma_v^2` times a
  fixed matrix and its determinant factorises. With `sigma_v` constant the new
  construction returns the old matrix exactly.

  Each block sits on the scale its own neighbours use: log standard deviation
  in `ttsfm()` and `zsfm()`, whose slots hold standard deviations, and log
  variance in `psfm("FD")`, whose slot is `sig_v2`. With `vhet` given there is
  no single `sigma_v` to report, so those rows become coefficients named
  `Zv.`, and the fitted per-observation scale is returned as `$sigma_v`.

### Formula syntax: pipes or named arguments

* **A variance-determinant block may now be written either as a pipe segment
  or as its own named argument, in every entry point that has one.** `psfm()`
  gains `uhet`, `hhet` and `scaling`; `ttsfm()` gains `uhet` and `whet`;
  `zsfm()` gains `ghet`; `lcsfm()` gains `classhet`. `sfm()` has offered this
  for `sigma_u` since `uhet` landed, and `ivsfm()` has only ever taken the
  named form.

  **Pipes are unchanged and nothing has to be rewritten.** The two routes write
  the *same* model: the named form is spliced into its pipe position before
  anything else runs, so both are one code path and give bit-identical fits.
  With no named argument supplied the formula is passed through untouched.

  The named form exists because pipe POSITION means different things in
  different families. The second right-hand-side part is `sigma_u` throughout,
  but the third is `sigma_w` in `ttsfm()` and `sigma_h` in `psfm()`'s
  `"GTRE_Z"`, and in `zsfm()`'s `"ZISF_Z"` the second part is not a variance at
  all; it is the mixing probability's linear predictor, which is why that
  argument is named for `gamma` rather than for a scale. So `y ~ x | z | zp`
  cannot be read without knowing which family it belongs to, while
  `uhet = ~z, whet = ~zp` says it. `psfm("FD")`'s segment is the scaling
  function of Wang and Ho (2010), so it takes the name `sfm()` already uses for
  a scaling specification.

  Giving one block both ways is an error rather than a silently resolved
  conflict, since the formula a reader sees would otherwise differ from the
  model that was fitted. A named argument is accepted exactly where its pipe
  segment is: it is another spelling, not a way to add a determinant block to a
  model that has none.

### Estimators and distributions

* **`sfm(estimator = "acols")`** is the alternative corrected OLS of Parmeter
  and Zhao (2023), for `"NHN"` and `"NE"`. It replicates the paper's Monte
  Carlo results.

* **`sfm(estimator = "cmle")`** is the moment-constrained maximum likelihood
  estimator of Zhao and Parmeter (2022), for `"NHN"` and `"NE"`. A fit clamped
  at the edge of the admissible set is flagged in `$boundary`.

* **`skewness_decomp()`** implements the decomposition of Bonanno, De Giovanni
  and Domma (2017). It splits the composed error's third moment into the parts
  due to `u`, to `v` and to their dependence, and also reports Zenga's measure.
  The new help page `?sfa-wrongskew` covers it, `acols`, `cmle` and `esfm()`,
  and says when to use each.

* **`sfm(model_name = "NGB2")`** fits a generalized beta of the second kind
  inefficiency (Makiela and Mazur 2022). It nests the half-normal, exponential,
  gamma, Weibull and half-t models.

* **`sfm(model_name = "NB", estimator = "cols")`** fits Carree's (2002)
  binomial inefficiency, the one inefficiency distribution here that can be
  skewed either way.

* **`copsfm()` gains a `vdist` argument for the noise distribution**:
  `"logistic"`, `"glogistic"` (skewed) and `"laplace"`, as well as `"normal"`.
  It also gains `udist = "exponential"` and `copula = "independent"`.
  Bonanno and Domma (2022) give the density in closed form, and `copsfm()`'s
  quadrature matches it to about 1e-14. `?copsfm` corrects two of the paper's
  moment formulas.

* **`npsfm()` gains `cores`**, which runs the per-observation local fits of
  `method = "PSZ"` and `"MY"` on that many forked processes. The local fits are
  deterministic, so the estimates are identical for every value; PSZ ran about
  2.5 times faster on 4 cores. `"MY"` no longer stores every observation's kernel
  weights and centred design, which took memory growing as n^2.

### Inference and diagnostics

* **`vcov()` gains `type = "sandwich"` and `type = "clustered"`**, and a
  `cluster` argument, alongside `"hessian"` and `"bhhh"`. All four are on the
  scale `coef()` reports.

* **`keep_objective = TRUE` now works wherever a likelihood is maximised:**
  in `zsfm()`, `lcsfm()`, `ttsfm()`, `copsfm()`, `ivsfm()` and `selsfm()`, and
  in every likelihood-based `psfm()` model. `vcov(type = "bhhh")`,
  `influence_sfa()`, the `sandwich` methods, `TIC()` and `vuong()` follow from
  it. For `psfm()` models the scores are per firm. Estimators without a
  likelihood warn that the argument has no effect.

* **A missing standard error is now explained.** `$se_unresolved` names the
  parameters and gives the Hessian's extreme eigenvalues, and `print()` and
  `summary()` show it. This covers `ttsfm()`, `zsfm()`, `lcsfm()`, `copsfm()`,
  `ivsfm()`, `selsfm()` and `psfm()`.

* **`lr_test(fit0, fit1, boundary =)`** compares two nested fits. You say how
  many restrictions put a parameter on the edge of its space: none gives
  chi2(q), one the 50:50 chi-bar-square mixture, and more the Kodde and Palm
  (1986) bounds, with an "inconclusive" zone between them.

* **`skewness_test(test = "robust")`** is the Bai and Ng (2005) third-moment
  test. It estimates the variance of the third moment from the residuals and
  the fit's regressors, so it keeps its size when the noise has fat tails or
  changing variance, where `"agostino"` and `"coelli"` find skewness that is
  not there.

* **`tt_boundary_report()`** refits a two-tier model from several starting
  values of `sigma_v` and reports which solution has the highest likelihood.
  It compares likelihoods; it is not a test.

* **`marginal_effects()` now covers `"NTN"`** with `uhet` and `muhet`, and
  fits with the `scaling` property.

* **`simulation_se()` reports each refit's log-likelihood**, in
  `attr(, "loglik")`.

* **`density_weights(log = TRUE)`** returns log weights. Rank weights on this
  scale.

* **`efficiency()` now works on every `lcsfm()` fit.** `type = "bc"`, the
  default, refused them all, because no latent class fit stored
  E[exp(-u) | e]. Fits now store `exp_u_hat`, the Battese-Coelli score
  averaged over classes with the posterior class probabilities, as `jlms`
  already was; `predict(type = "efficiency")` uses it too. `"LCM_CN"` stored
  no score at all and now stores both `jlms` and `exp_u_hat`.

### Panel models and data

* **`psfm()` gains the simulated-ML draw controls `sfm()` has**: `sim_type`,
  `antithetics`, `sim_burn`, `sim_scrambling` and `sim_prime`. The defaults
  reproduce 1.2.0's draws exactly.

* **The simulated panel models use less memory.** `psfm()`'s `"GTRE"`, `"TRE"`,
  `"GTRE_Z"` and `"TRE_Z"` no longer store each firm's response and draws
  replicated to T x R matrices, three copies of n x R doubles in all (about
  1 GB at n = 100,000); each firm's matrix is built when the likelihood needs
  it. At n = 20,000 the per-firm data a fit holds fell from 146 MB to 49 MB.
  Rows are grouped by firm in one pass rather than one scan of the data per
  firm, which also takes a per-firm scan out of every likelihood evaluation of
  `"FD"` with `vhet`. Estimates, standard errors and efficiency scores are
  unchanged to the last bit.

* **`psfm()`'s simulated likelihoods are about twice as fast.** `"GTRE"`
  (`estimator = "sml"`), `"TRE"` (`integration = "simulate"`), `"GTRE_Z"` and
  `"TRE_Z"` evaluate every firm at once instead of one firm per interpreter
  call, with the per-firm arithmetic kept operation for operation (each
  firm's X %*% beta included, since an optimized BLAS rounds one tall product
  differently), so estimates, standard errors and efficiency scores are
  unchanged to the last bit.

* **`psfm()` can evaluate its simulated likelihood on a GPU**, through the
  optional `torch` package: `sim_backend = "torch"`, with `sim_device`
  (`"cuda"`, `"mps"` or `"cpu"`) and `sim_dtype` (`"float64"` or `"float32"`).
  It covers `"GTRE"` with `estimator = "sml"`, and `"TRE"` with
  `integration = "simulate"` (TRE's default is now its exact likelihood,
  which uses no draws; see "Changes that alter results"). The draws, optimizer
  and standard errors are unchanged; only the arithmetic inside each likelihood
  evaluation moves. In double precision the per-firm log-likelihoods agree with
  the default backend to rounding error. Apple's GPU (`"mps"`) has only single
  precision, where each firm's log-likelihood is off by about 1e-6; there the
  reported log-likelihood and the Hessian behind the standard errors are
  recomputed in double precision at the optimum, since the finite-difference
  Hessian magnifies that error (standard errors moved by up to 16%). The default
  `sim_backend = "R"` changes nothing, and the fit records which evaluator it
  used in `$sim_backend`. Whether it is faster depends on the problem size and
  the hardware: on an Apple M4 GPU one evaluation was 4 to 6 times faster than
  the default at 1 to 2 million observation-by-draw cells and slower below
  about 100,000, and `torch` on the CPU in double precision was about twice as
  fast from 1 million cells up. The array is evaluated in blocks of about a
  million cells (`options(sfa.torch_chunk_cells)`) to bound device memory.
  Building this found that the opt-in vectorized likelihood
  (`options(sfa.gtre_vectorized = TRUE)`) evaluated a different simulated
  likelihood from the default for cost-frontier `"TRE"` fits. That path had
  missed the fix to the orientation of the TRE draw term (under "Cost
  frontiers"). It now agrees with the default to rounding error.

* **Exact derivatives and a Newton optimizer for the torch-evaluated simulated
  likelihoods.** With `sim_backend = "torch"` (double precision), `psfm()`
  gains `derivatives = "autograd"`, which computes the gradient and Hessian by
  automatic differentiation over the fit's own draws. The final `optim()` stage
  gets the exact gradient, and the Hessian behind the standard errors replaces
  the finite-difference one, which it matches to about 1e-4. It also gains
  `optimizer = "newton"`, a multistart Newton fit (`nlminb()` from six starts
  for `"GTRE"`, three for `"TRE"`) in place of the bobyqa -> psoptim -> optim
  pipeline. The starts are recorded in `$newton`. Both are opt-in, and the
  defaults (`"numeric"`, `"pipeline"`) change nothing.

* **`data_gen_p()` gains `fd_draw` and `delta_fd`**, to generate a
  first-difference design whose null is genuinely false.

* **Fits keep their `data`.** `fitted()`, `residuals()`, `predict()` and
  `efficiency()` therefore work after the data have gone out of scope.

* **`psfm("BC92")` fits carry `eta`**, the decay parameter with its standard
  error and t-value. It is the row of `$out` called `time`, which keeps its
  name; `print()` and `summary()` now say so under the table.

* **`psfm("GTRE")` with the default `estimator = "fiml"` is about 30% faster.**
  The closed-skew-normal likelihood's inner loop no longer reshapes its matrix
  at every quadrature node. Estimates, standard errors and efficiency scores
  are unchanged to the last bit.

* **`psfm("FD")` is about four times faster** (47 s to 12 s on 100 firms over
  10 periods). Each likelihood evaluation used to solve the firm's differenced
  noise covariance three times per firm. It now solves once per firm with
  `vhet`, and once per distinct panel length without it, since that matrix
  then depends on the firm only through its number of periods. Estimates,
  standard errors and efficiency scores are unchanged to the last bit, on
  balanced and unbalanced panels and with `vhet`.

## Bug fixes

* **`psfm()`'s `"PL80"`, `"BC92"`, `"K1990"` and `"K1990modified"` ignored
  `start_val`**, silently. It is now used, in the optimizer's order (`sigma_v`,
  `sigma_u`, the frontier coefficients, then the decay parameters), and a vector
  of the wrong length is an error.

* **The efficiency scores of `psfm()`'s `"PL80"` family were wrong for a firm
  far from the frontier**, where both normal CDFs in the ratio were floored at
  machine epsilon and the score could exceed 1. They now come from the same
  log-scale formula as the other models.

* **`efficiency(type = "jlms")`, `efficiency(type = "mode")` and
  `efficiency_ci()` work on moment-based fits.** `sfm("NHN")` and `sfm("NE")`
  with `estimator = "cols"`, `"mols"`, `"acols"` or `"cmle"` reported a
  Battese-Coelli score but refused the other predictors, and `efficiency_ci()`
  said these models had no truncated-normal posterior. The fit now stores that
  posterior at its moment estimates. The Battese-Coelli scores are unchanged to
  the last bit.

* **`efficiency()` and `plot()` accept an `npsfm()` fit.** `efficiency()`
  returns the stored score (`type = "bc"`) or `exp(-u_hat)` (`"jlms"`), and
  `plot()` draws observed against fitted output beside a histogram of the
  scores. `"mode"` and `newdata` are refused with a message.

* **`efficiency(newdata = )` no longer ignores a different sample.** Given a
  `newdata` with other rows than the fit's, it returned the in-sample scores
  under the default `logDepVar = TRUE`. It now stops and says that efficiency
  is scored for the estimation sample only, as `predict(type = "efficiency")`
  already did.

* **`psfm("FD")` warns when inefficiency is not identified.** In Wang and Ho's
  model u_i enters as h_it u_i, so when no scaling variable varies within a firm
  (no scaling segment, `| 1`, or only firm-constant determinants)
  first-differencing removes it. Such a fit used to return `sig_u2` and `mu` at
  their starting values, without standard errors and with NA efficiency scores,
  and said nothing.

* **`psfm_bootstrap(write_back = TRUE)` returns a consistent object.** Its
  `$model` had the bootstrap standard errors in `$out` but the Hessian ones in
  `$std.errors`, `$t.values` and `vcov()`, so `confint()` ignored the bootstrap.
  All now follow it; the covariance of the draws is `$boot_vcov` on the model
  and `$vcov` on the result. `psfm_bootstrap()` also supports `psfm("FD")` with
  `vhet` (it was refused with a misleading layout error), passes the fit's `time`
  to every refit, and validates `BOOT` and an explicit `inefdec`.

* **`psfm("TRE_Z")`, `"TFE_WMLE"` and `"FD"` no longer drop a failed firm from
  the likelihood.** A firm whose log-likelihood contribution was NaN or infinite
  was left out of the sum rather than penalised, so a parameter region where
  firms fail scored better than it should -- the defect fixed for `sfm()`,
  `lcsfm()` and `zsfm()` in 1.3.0's finite-penalty change. Such a contribution
  now adds the same finite penalty. With it, those three models also adopt the
  rule `sfm()` uses at a bound: a parameter within the Hessian's differencing
  step of its lower bound has no standard error, the others are conditional on
  it, `$se_at_bound` names it and a warning says so. Without that rule the
  penalty would have handed such a parameter a spurious standard error. On the
  convergence designs for all four entries, estimates and standard errors are
  unchanged to the last bit.

* **`psfm("FD")` no longer floods the console with "NaNs produced"** when
  `sig_u2` sits on its lower bound. The numerical Hessian steps across the bound
  there; the fit's own warning that the coordinate has no standard error is the
  one that remains. Estimates are unchanged.

* **Clearer messages from `logLik()` and `TIC()`.** On a COLS, CMLE, robust or
  `esfm()` fit they blamed `psfm()`'s moment estimators. They now name the
  estimator that made the fit, and `TIC()` no longer also emits `logLik()`'s
  warning.

* **`sfm("THT")`'s stationarity warning reads correctly when the Newton
  decrement cannot be evaluated** after the final polish. It used to print `NA`
  as the size of the gain.

* **`meanefficiency()` works for fits whose inefficiency depends on
  covariates.** It listed `NHN_Z` and `NE_Z` as supported but failed on every
  such fit, and on `NHN`/`NE`/`NTN` fits with `uhet`, `vhet`, `muhet` or
  `scaling`, saying the parameters were not finite. Those fits have one
  distribution of u per observation. `meanefficiency()` now reports the mean of
  their mixture over the sample, averaging the closed forms, and finds the
  supra-percentile means by inverting the mixture CDF. The result matches direct
  numerical integration to 1e-8.

* **A `y ~ .` formula works in the fitters that go through `data_proc()`.** It
  failed with "'.' in formula and no 'data' argument". The fit now equals the
  one with the regressors written out.

* `predict()`, `fitted()` and `residuals()` on an `lcsfm()` fit now say that a
  latent class fit has no single frontier, instead of "None of this fit's
  coefficients match the frontier design matrix".

* `sfm("NG")` and `sfm("NNAK")` no longer leak "NaNs produced" warnings when
  `optim()`'s numerical Hessian steps past a scale's lower bound. Estimates are
  unchanged (bit-identical).

* `vuong()` computes the standard deviation of the log-likelihood differences
  as the mean of squared deviations, not as `mean(m^2) - mean(m)^2`, which loses
  precision when the differences share a large common offset.

* Fits with `vhet`, `uhet`, `muhet` or `scaling` work with `vuong()`,
  `vcov(type = "bhhh")` and the sandwich methods.
* `gof_test()` and `lcsfm_homogeneity()` accept data with missing values, and
  `uhet_test()` uses the data stored on the fit. The note on `gof_test()`'s
  asymptotic chi-square p-value called it conservative; it is liberal.
* `vuong(correction = "aic")` counts estimated parameters, not reported ones.
* `psfm()`: one-regressor `"CSS"`, `"LS"`, `"KSS"` and `"SSRE"` fits keep the
  coefficient's name; an unbalanced tibble falls back from `"fiml"` like a data
  frame; a unit with no usable row no longer stops the fit; `"FD"` explains a
  unit seen once; and a message says when rows were sorted.
* `texreg` with `include.scales = FALSE` keeps regressors named `k`, `mu` or `b`.
* `esfm()` refuses a `|` segment.
* `ttsfm()` and `psfm("GTRE_Z")` accept a transformed or factor term in the third
  formula segment.
* A factor level present only in rows dropped for missing values no longer stops
  the fit.
* `simulation_se()` and `hscore_select()` refit on the data stored on the fit, and
  `tt_boundary_report()` keeps the fit's `z_link`.

* **`fitted()`, `residuals()` and `predict()` on `ivsfm()` fits now line up
  when a row is dropped only for a missing instrument or `uhet` variable.** The
  fit dropped the row but the methods looked only at the frontier's variables,
  so they returned one value too many per such row. The fit now stores
  `used_rows`. The same holds for `ttsfm()` with a missing `vhet` variable.

* **`ivsfm()` accepts a transformed endogenous regressor.**
  `ivsfm(y ~ x1 + log(x2), endogenous = ~ log(x2), ...)` stopped with an error
  saying `x2` was in neither the frontier nor `uhet`. The endogenous block is
  now built from the `endogenous` formula's own design, matched to the frontier
  term of the same name, and its `rho_` rows are named after those terms
  (`rho_log(x2)`). Plain variable names fit exactly as before.

* **`selsfm(model_name = "kts")` now returns `$data`**, as its help page
  said, and `used_rows`. Without them `fitted()`, `residuals()`, `predict()`
  and `efficiency(logDepVar = FALSE)` had to find the data again from the call,
  which fails once it is out of scope. A KTS fit has two frontiers, so
  `fitted()`, `residuals()`, `predict()` on the frontier and
  `efficiency(logDepVar = FALSE)` now say so, instead of an error about
  unmatched coefficients or unrecoverable data; `efficiency()` gives the
  scores.

* **`cw_test()` accepts a correctly skewed cost frontier.** It took the
  fit's residual `y - x'b` as `v - u` whatever the orientation, so a cost fit
  with the right skew was refused as wrong skew. A cost fit's residuals are now
  turned round first. A residual vector passed directly is still read in
  production orientation, as documented.

* **`uhet_test()` refuses a fit with variance determinants.** An `sfm("NHN")`
  or `sfm("NE")` fit with `uhet` or `vhet` keeps its model name, and the test
  read the determinant coefficients by position as if they were
  `lambda`/`sigma` or `sigv`/`sigu`, returning a statistic for the wrong
  model. It now refuses such fits, and reads the scales of a homoskedastic fit
  by name.

* **`inefficiency_test()` no longer reports a non-rejection it did not
  compute.** When the LR statistic was `NA`, the one-sided test returned
  p = 1 and `reject = FALSE`. A missing statistic now gives an `NA` p-value,
  and the LR tests are refused up front for robust fits, which have no log
  likelihood. For a fit with `weights`, the LR and third-moment tests are
  refused: they compared the weighted log likelihood with an unweighted OLS
  restricted model. `test = "wald"` still works for both.

* **`simulation_se()` refuses `selsfm(model_name = "kts")`.** That model
  integrates by quadrature, so refits at new seeds were identical and every
  simulation standard error came out as 0. Only Greene's simulated model is
  refitted.

* **An intercept-only fit runs on one-column data.** `sfm(y ~ 1)` on a data
  frame holding only `y` failed, because a row subset dropped the data frame
  to a vector.

* **A formula that names a variable local to the calling function works in
  `ttsfm()` and `psfm("GTRE_Z")`.** Padding the formula to three parts gave it
  an internal environment, so such a variable was not found, or a global of
  the same name was used without a word.

* **A data column named `offset` is accepted as a regressor.** Only a call to
  `offset()` is refused now.

* **`copsfm()` uses a numeric `start_val`.** `?copsfm` said `start_val` works
  as in `sfm()`, but a numeric vector was ignored without a word and the fit
  started from its own moment values. It is now used, in the order of the rows
  of `out` and on their scale (`sigma_u`, `sigma_v` or `delta_v`, and
  `alpha_v` as positive numbers); a vector of the wrong length, or a
  non-positive scale, is an error.

* **`npsfm(method = "SVKZ")` and `"SZ"` use a supplied `bw`.** `?npsfm` says
  that `bw` skips cross-validation, but SVKZ, and the SVKZ prior fit `"SZ"`
  builds when `prior.fit` is `NULL`, ignored it and cross-validated all three
  local-linear regressions anyway, so `bw = 0.05` and `bw = 5` gave the same
  frontier. The bandwidths are now used for all three regressions.

* **`inefficiency_test()` refuses a fit with `vhet`, `uhet`, `muhet` or
  `scaling`.** Under those determinants the model without inefficiency is a
  heteroskedastic normal regression, not the homoskedastic OLS fit the
  likelihood-ratio test compares against. Such fits used to stop with "this fit
  did not store its OLS residuals", which only held because they do not store
  them.

* **`skewness_test()`, `spec_test()` and `inefficiency_test()` say why a fit
  has no OLS residuals.** A fit with variance or mean determinants, or one made
  with `estimator = "cols"` or `"cmle"`, was told to refit under a newer
  version, which cannot help: `sfm()` does not store them on those paths. The
  message now names the reason and says to pass the residuals as a vector.

### Standard errors and covariances

* **A negative variance estimate was reported as a standard error of 0**,
  with a t-value of `Inf`. It is now `NA`.

* **`sfm()`, `zsfm()`, `lcsfm()`, `copsfm()`, `ivsfm()`, `selsfm()`,
  `ttsfm()` and `psfm()` could report `NaN` standard errors without a
  warning**, and a singular Hessian discarded a finished fit. Both cases are
  now caught and reported in `$se_unresolved`, unless a boundary flag already
  explains the missing standard errors.

* **`vcov()` returned matrices on the estimation scale under reported
  names.** This affected `ttsfm()`, `copsfm()`, `ivsfm()` and `psfm()`'s
  `"PL80"`, `"BC92"`, `"K1990"` and `"K1990modified"`. Standard errors were off
  by a factor of `1/sigma`, or permuted, and `ivsfm("IVLIML")` failed
  outright. `vcov()` now applies the fit's Jacobian, and `influence_sfa()` is
  fixed with it.

* **`vcov()` handed back standard errors the fit had refused to report.**
  Where `sfm()` nulls every standard error because `sigma_v` sits on its lower
  bound (`$sigma_v_at_bound`, `$ntn_sigma_v_at_bound`), the Hessian stored at
  that point still inverts, so `vcov()` re-derived the withheld numbers and
  `lmtest::coeftest()` reported a z-value of 1.97e6 on a fit whose own
  `summary()` printed `NA`. `vcov()` now reports `NA` wherever the fit does:
  the whole matrix at those two boundaries, and otherwise the row and column
  of any parameter whose standard error is `NA`, including the
  `$se_unresolved` and `$se_at_bound` cases. `confint()`, `bread()` and
  `sandwich::sandwich()` inherit the correction. `vcov(type = "bhhh")`,
  `"sandwich"` and `"clustered"` are unchanged: they are alternative
  estimators asked for by name.

* **`ttsfm(model_name = "TTNLS")` standard errors omitted the residual
  variance.** Without determinants they now equal `lm()`'s.

* **`psfm()` dropped every standard error when one Hessian entry was exactly
  zero**, as happens when a scale is flat at its bound. Only a Hessian that is
  missing, non-finite or entirely zero now does that.

* **`ttsfm(model_name = "TTHN")` standard errors depended on which optimizer
  stage won a tie.** A substituted stage now takes its Hessian from
  `optim()`'s own estimator, or `optim()`'s Hessian itself when the points
  coincide. The same rule covers the final-stage substitution in every model.

* **`sfm()` lost every standard error when a parameter sat on its lower
  bound**, as `"NG"` and `"NNAK"` fits often do: the Hessian stepped into the
  out-of-range penalty. That parameter now has no standard error, the others
  are conditional on it, and `$se_at_bound` names it. Estimates are unchanged.

* **A badly scaled Hessian no longer stops `vcov()` or the `sandwich`
  methods.** The Hessian is equilibrated before inversion. When no inverse
  exists, the error names the parameter responsible.

* **`sfm(model_name = "tHN")` lost every standard error on about a third of
  fits**, because the gradient was differenced across the domain penalty. On
  84 test fits, the number losing every standard error falls from 25 to 2.

* **`copsfm()` lost every standard error when a parameter sat on its bound.**

* **`estfun()` returned scores of order 1e150 near a bound.** It now uses a
  one-sided difference there and warns.

* **`AIC()`, `BIC()` and `TIC()` counted 6 parameters for
  `ivsfm("IVLIML")`, which estimates 11.** The difference was enough to
  reverse a model choice.

* **`logLik()` for `lcsfm()` with `penalty_c > 0` was off by twice the
  penalty.**

* **`TIC()` refuses a fit whose Hessian is not positive definite.**
  `sfma(weights = "tic")` gives such a fit no weight, and `vuong()` refuses it.

* **`vcov(type = "bhhh")` understated standard errors for a weighted `sfm()`
  fit.** The outer product of scores was taken over the weighted scores, so it
  summed `w^2 s s'` instead of `w s s'`. With frequency weights the BHHH
  standard error of `lambda` was 0.381 against 0.575 for the same data with
  rows replicated. Weighted fits now store `$weights` (after `wscale`), and
  `vcov(type = "bhhh")` uses them; frequency weights now give the same BHHH
  errors as replicated rows.

### Efficiency prediction

* **`predict(type = "efficiency", newdata =)` works for cross-section `sfm()`
  fits.** It builds the residual from the response in `newdata` and calls the
  fit's own predictor at the fitted parameters; it refused outright before.
  Panels, `*het` fits, moment estimators and simulated NLN/NW still refuse.

* **`selsfm(model_name = "kts")`'s `jlms` weighted the two regimes
  equally.** It now uses the mixture weight phi_i the likelihood uses, so it is
  E[u | y, I]; it had been off by up to 0.07.

* **`selsfm(model_name = "greene")`'s scores carried simulation error.**
  `jlms` and `exp_u_hat` weighted the likelihood's draws from the PRIOR of u,
  which put almost none where the posterior lives for a firm in the tail: at
  the default `Nsim` `jlms` was off by up to 0.68, and by 0.03 on an ordinary
  sample. Both are now computed by quadrature on the exact one-dimensional
  posterior at the fitted parameters, to about 1e-10. The likelihood is
  unchanged.

* **`esfm(dist = "exponential")` with gamma < 0.** The score
  integrated exp(-u/|gamma|) for both signs, but for gamma < 0 the documented
  density (and the one the likelihood uses) is the mirror, proportional to
  exp(-(B - u)/|gamma|) on [0, B]; `Efficiency` was off by up to 0.076. It is
  now the closed-form E[exp(-u) | w] of a normal truncated to [0, B], and the
  gamma > 0 branch is closed-form Battese-Coelli instead of numerical
  integration. Separately, the gamma < 0 log density lost all precision for a
  residual more than about seven sigma_v above zero, where it came out far
  too HIGH (-54.0 against an exact -252.5 at w = 20), giving an outlier more
  likelihood than the model allows. It is now exact there.

* **`predict(type = "efficiency")` now reads the same slots as
  `efficiency(type = "bc")`**, so it answers for `esfm()` fits (which store
  `$Efficiency`) instead of refusing them.

* **`efficiency(type = "bc")` returned exp(-E[u|e]) for `ivsfm()` and `selsfm()`
  fits.** They now store E[exp(-u)|e] as `exp_u_hat`; the
  `efficiency` slot is unchanged.

* **`sfma()` averaged -log E[exp(-u)|e] for `"NR"`.** `sfm("NR")` now
  stores E[u|e] as `u_hat`, and `sfma()` drops any candidate that stores no
  E[u|e] instead of substituting.

* `efficiency()` now answers for the `psfm()` GTRE/TRE family and for
  `esfm()`. Its fallback chain ended at `$efficiency`, so the specifications
  that store the score elsewhere (`$U` and `$H` for the four-component panel
  models, `$Efficiency` for `esfm()`) were refused outright, while
  `predict(type = "efficiency")` answered them: two generics disagreeing about
  whether a GTRE fit has an efficiency measure at all. A new `component`
  argument selects the transient (default, matching `predict()`) or the
  persistent score on a fit that reports both. A fit with no persistent
  component now errors rather than returning the transient one under that
  name, `logDepVar = FALSE` is refused for a per-firm score, and a refusal
  names a `type` the fit can actually answer rather than advising one that
  cannot.

* **`efficiency_ci()` could report the wrong estimator, or the wrong
  observations.** When a fit had lost `$exp_u_hat`, its fallback reported
  `exp(-E[u|e])` in place of the Battese-Coelli score. It also accepted stored
  predictors that were in the wrong order or recycled. Both are now rebuilt
  from, or checked against, the posterior (issue #2).

* **Battese-Coelli scores underflowed to 0 for firms well above the
  frontier**, in `sfm()`'s `"NHN"` and `"NHN_Z"` and `psfm()`'s `"TRE"` and
  `"TRE_Z"`. `meanefficiency()` overflowed for a scale near 40. Both are now
  computed in logs.

* **`ttsfm(model_name = "TTNE")`'s `Eemu.cond` used `sigma_v` where the
  formula has `sigma_v^2`.**

* **Some predictions were out of range far from the frontier.** `ivsfm()`
  could report efficiencies above 1. `zsfm()` and `lcsfm()` could return `NaN`
  or `-Inf`, and the `"NG"` and `"NNAK"` scores from `sfm()` could become
  `NaN`.

* **`sfm(estimator = "cols")` used the half-normal posterior for `"NE"` and
  `"NG"`.**

* **`psfm()`'s `"GTRE"` and `"GTRE_Z"` efficiency scores were not
  reproducible**, and computing them changed the caller's random-number
  stream. A single firm whose posterior could not be computed also discarded
  the fit, or failed on some platforms. That firm's scores are now `NA`, with
  a warning.

* **`efficiency(type = "jlms")` and `efficiency(type = "mode")` no longer
  ignore `component = "persistent"`.** Only `type = "bc"` read it; the other
  two silently returned the transient score, or for a fit with no persistent
  component the transient score instead of the documented error. No fit stores
  a persistent E[h | e] or posterior, so both are now errors that point to
  `type = "bc"`. An `npsfm()` fit asked for a persistent score is also an
  error.

### Errors and failures

* **`skewness_test()` now works on every `sfm()` fit.** Fits with `uhet`,
  `vhet`, `muhet` or `scaling`, and `estimator = "cols"` or `"cmle"`, did not
  store their OLS residuals, so the test refused them and said to refit.
  `inefficiency_test()` on a COLS or CMLE fit now says it needs maximum
  likelihood instead of reporting the missing residuals.
* **`gof_test()`, `cw_test()` and `composed_cdf()` on a latent class fit now
  say why they cannot run.** They stopped with "could not match every design
  column ... missing (Intercept)". `uhet_test()` on an `"NHN_Z"` or `"NE_Z"`
  fit now says the fit already models `sigma_u`, not that the half-normal is
  not implemented.
* **A `_Z` model given no determinants now says so.** `sfm("NHN_Z")`,
  `sfm("NE_Z")`, `zsfm("ZISF_Z")` and `lcsfm("LCM_Z")` with no `| z` segment
  stopped with R's bare "invalid 'times' argument". They now name the missing
  block, how to give it, and the model without determinants.
  `sfm("NHN_Z")` and `sfm("NE_Z")` failed the same way when the determinants
  were given as `uhet = ~ z`, the documented alternative to the pipe; that call
  now fits, and gives the same estimates as `"NHN"`/`"NE"` with the same `uhet`.
* **Arguments from `sfaR` and `frontier` now get the `sfa` spelling instead of
  R's bare "unused argument".** `sfm()`, `psfm()`, `zsfm()` and `lcsfm()` answer
  `udist = "hnormal"` with `model_name = "NHN"`, `S = -1` and
  `ineffDecrease = FALSE` with `inefdec = FALSE`, `timeEffect = TRUE` with
  `psfm(..., model_name = "BC92")`, and so on; a distribution name passed as
  `model_name` (`"hnormal"`, `"half-normal"`) names the model. These four
  functions now take `...` for this purpose only. Any other unknown argument
  is still an error.
* **`plot(fit, which = 1)` stopped instead of drawing when the stored Hessian
  was all zeros.** The Hessian-spectrum panel uses `log = "y"`, which has no
  positive range when every eigenvalue is 0, so the diagnostic was unavailable
  on exactly the fits whose diagnostics matter most. Non-positive and
  non-finite eigenvalues are now dropped from the log panel and counted in the
  subtitle; with fewer than two left the panel falls back to a linear scale.
* **A `texreg` table of a heteroskedastic fit put the variance coefficients in
  the frontier body, and `include.scales = FALSE` did not drop them.** The
  prefixed names 1.3.0 introduced for determinants (`Zv.`, `Zu.`, `Zmu.`,
  `scale.`, `shape.`) were matched by none of the patterns that identify a
  scale parameter, since those look for names *starting* with `sigma`, `lambda`
  and so on. So `sfm(vhet = ~z)` produced a table with `Zv.(Intercept)` and
  `Zv.z` sitting beside `x1` and `x2`, unmarked, and asking for a frontier-only
  table returned them anyway, although the same argument correctly drops
  `lambda` and `sigma` from a plain `NHN` fit.

* **`texreg` never actually worked on a fit.** `NAMESPACE` carried
  `S3method(texreg::extract, sfareg)`, but `texreg::extract` is an **S4**
  generic and `S3method()` writes into the S3 methods table, which S4 dispatch
  never consults, so the registration was inert and
  `texreg::screenreg(list(fit))` reported "Neither texreg nor broom supports
  models of class sfareg". The method is now registered with
  `methods::setMethod()` in `.onLoad()`, and `setOldClass("sfareg")` declares
  the S3 class to the S4 system. The test that was supposed to guard this
  grepped `NAMESPACE` for the literal registration line, so it passed
  throughout; it now hands `screenreg()` a fit and looks for the coefficients
  in the output, which is the only form of it that can fail.

* **`psfm()`'s default model `"TRE_Z"`, and `"FD"`, failed on a formula with
  no `|` segment.** An omitted segment now means `| 1`.

* **`optHessian = FALSE` failed, or lost the log-likelihood**, for most entry
  points.

* **`ttsfm(model_name = "TTHN")` could fail** with "`'x' must be an array of
  at least two dimensions`".

* **`psfm()` could fail on valid panels:**
  - `"PL80"`, `"BC92"`, `"K1990"`, `"K1990modified"` and `"SSFE"` stopped with
    "system is exactly singular" on between-rank-deficient designs.
  - `"SSCRE"` could not fit an unbalanced panel.
  - `"TRE"` failed on some platforms because of where its start fell relative
    to a bound.
  - `"GTRE_Z"` and `"TRE_Z"` stopped with a `rhoend` error.

  `"SSRE"` and `"SSCRE"` now name the collinear columns.

* **`ivsfm(instruments = ~1)` gave an unrelated error on R 4.3 and earlier.**

* **`psfm(model_name = "PL80_MVTN")` stored `$out` untransposed.**

* **`fitted()` and the other methods on a `zsfm()` or `ttsfm()` fit could use
  the wrong data**: a data frame of the same shape bound to the same name.

* **The optimizer's internal credibility check accepted points outside the
  feasible region.**

* **`sfm()` honours `start_val` with `vhet`, `uhet`, `muhet`, `scaling` and
  `shapehet`, and refuses `start_from` with the first four.** The
  heteroskedastic fitter built its own start and silently ignored both, and
  with `shapehet` a supplied start was extended by the shape block. A
  `start_val` of the wrong length is now an error that lists the expected
  parameters in order; `start_from`, which matches by name, has no names to
  match on the log-scale variance blocks and is an error there.

* **`composed_cdf()` accepts `sfm("NHN", estimator = "cols")` fits and gives
  a clear error for covariate-dependent fits.** A COLS `"NHN"` fit reports
  `sigv`/`sigu` rather than `lambda`/`sigma`, and `composed_cdf()` stopped
  with an internal "parameter not found" message. The `_Z` models and fits with
  `vhet`, `uhet`, `muhet`, `scaling` or `shapehet` now stop with a message
  saying covariate-dependent scales are not supported, instead of an internal
  "parameter not found" error.

* **`pcomposed()` and `pcomposed_model()` return `NA` for an `NA` or `NaN`
  quantile.** They returned 0, a valid-looking probability.

* **`sfm("NHN_Z")` keeps the formula's names on its stored z design.**
  `data.frame()` turned `I(k^2)` into `I.k.2.`, so `marginal_effects()` could
  not find a determinant named as in the formula.

* **`psfm()` fits a transformed response such as `I(y / 100)` or `I(-y)`.**
  A response that is a call rather than a column name crashed `"TFE"`,
  `"TFE_WMLE"`, `"SSFE"`, `"TRE"`, `"TRE_Z"`, `"GTRE_Z"`, every `"GTRE"`
  estimator, `"SSRE"`, `"SSCRE"` and `"PL80_MVTN"`, which ruled out writing a
  cost frontier as `I(-y) ~ x`. The evaluated response is now carried as a
  column for the internal fits; the fit's formula keeps what you wrote.

* **`psfm("PL80_MVTN")` accepts transformed and factor regressors.** It looked
  each regressor up as a column of the data by name, so `log(x1)`, `I()` terms
  and factors stopped it with "undefined columns selected". It now uses the
  frontier's design matrix.

* **`psfm("SSCRE")` fits time dummies on a balanced panel.** On a balanced
  panel a time dummy's firm mean is 1/T for every firm, exactly collinear with
  the intercept, and the fit stopped. Means that are the same for every firm
  are now left out; they carry no between-firm information.

* **`psfm("TFE_WMLE")` names a unit observed once.** Such a unit stopped the
  fit with "subscript out of bounds". The within transformation leaves nothing
  of it, so `psfm()` now stops, names the unit and suggests dropping it or
  using `"TFE"`, as `"FD"` already did.

* **`psfm()` accepts zero-padded ids such as `"001"`.** A character
  `individual` or `time` column whose values were all numbers had its levels
  rebuilt from the numbers, so `"001"` became `"1"`, matched nothing, and every
  id was `NA`. The strings are now kept, ordered by value.

* **`npsfm(method = "PSZ")`, `"MY"` and `"SZ"` refuse a factor covariate with
  a message.** Their local-linear expansions and the DEA step need numeric
  covariates; a factor reached the arithmetic as a character matrix and failed
  with R's bare "non-numeric argument to binary operator". `"FLW"` and
  `"SVKZ"`, whose kernel regressions take mixed data, are unchanged.

* **`zsfm()` with `vhet` stopped on a supplied `start_val`.** The vector, in
  the order of the rows of `out` as `?zsfm` asks, was spliced again as though
  it were the homoskedastic start, so it grew by the width of the `Zv.` block
  and the fit stopped with "length of 'dimnames' [2] not equal to array
  extent". It is now used as given. A `start_val` of the wrong length is
  refused with a message naming the expected order, with or without `vhet`;
  `ttsfm()` and `lcsfm()` now do the same, where a wrong length used to stop
  with R's "length of 'dimnames' [2] not equal to array extent" or
  "length(lower) == n is not TRUE".

* **`gof_test()` works on `sfm(model_name = "NHN", estimator = "cols")`** (and
  `"acols"`, `"cmle"`). The bootstrap drew from `lambda`/`sigma`, which these
  fits do not report, and stopped with "subscript out of bounds". A fit with
  `uhet`, `vhet`, `muhet` or `scaling` is now refused with a message saying
  why, instead of failing on a missing `"lambda"`.

* **`uhet_test()` refuses a weighted fit.** Its first-step correction takes
  the outer product of the scores as the information matrix, which does not
  hold for a weighted likelihood: constant weights with `wscale = FALSE` left
  every estimate unchanged and still moved the corrected statistic. Robust
  divergence fits and moment estimators, which have no maximum-likelihood
  score, are refused by name; they used to be told to refit with
  `keep_objective = TRUE`, or that they had variance determinants.

* **`cw_test()` refuses a fit with `uhet`, `vhet`, `muhet` or `scaling`.** It
  tested the pooled residuals against the homoskedastic model, so the model
  actually fitted was reported as unable to reproduce its own residuals.

* **`vuong()` refuses a robust divergence fit**, as `TIC()` already did. It
  compared the likelihood at the robust estimates, which are not maximum
  likelihood, and so leaned toward the other model. It also refuses a pair in
  which only one fit has `weights`: that fit's contributions are weighted,
  and constant weights of 2 with `wscale = FALSE` turned z = 0.49 into
  z = -37. Two fits naming different `weights` get a warning.

* **`psfm()` drops a row whose `individual`, or `time` when given, is
  missing, with a warning.** Such a row became a unit of its own in `"PL80"` and
  `"BC92"`, with `NA` efficiency scores, entered `"CSS"` silently, and stopped
  the other models with messages from `plm` or `optim()`. The `"GTRE"` balance
  check behind `estimator = "fiml"` now counts such rows as dropped too.

* **The fixed-effects models name a regressor that never varies within a
  unit.** `"SSFE"` stopped with "subscript out of bounds", `"TFE"` and
  `"TFE_WMLE"` with a `dimnames` error, and `"FD"` returned a coefficient for it
  with every standard error lost. The effects absorb such a regressor, so
  `psfm()` now stops and names it.

* **`texreg::extract()` refused an `esfm()` fit**, with "Neither texreg nor
  broom supports models of class esfm". `esfm()` returns class
  `c("esfm", "sfareg")`, and S4 dispatch does not walk an S3 class vector it
  was never registered for. `screenreg()`, `texreg()` and `htmlreg()` now
  accept it.

* **A `sfm(model_name = "tHN")` fit could run for many minutes.** The
  Gauss-Legendre rule behind its density was built by an `eigen()` call that
  is cubic in the node count, and `tHN` asks for up to 4096 nodes when
  `sigma_u / sigma_v` is large, a different count for each band of that ratio.
  A fit that moved to large ratios, as on data with an outlier, spent its time
  building rules: the `influence_sfa()` example took 12 minutes. The rule is
  now built by Newton iteration, and that example runs in seconds. Every
  quadrature in the package that uses this rule (`selsfm()`, `copsfm()`,
  `composed_cdf()`, `pcomposed()`, `skewness_decomp()`) gets the same nodes to
  rounding, with weights accurate to rounding at large node counts as well. Because
  those weights sum to 1 only to rounding, `pcomposed()` now caps its
  probability at 1, where the far upper tail could return `1 + 4e-16`.

* **`uhet_test(fit, ~ z, data)` works when the fit dropped a row for a missing
  value.** `z` was read on every row of `data`, so the test stopped with
  "`z` has 300 rows but the fit has 299". It is now read on the rows the
  frontier formula kept, and a `z` vector as long as `data` is subset the same
  way.

* **`psfm(y ~ .)` no longer takes the panel index as regressors.** The `.`
  was written out against the data as given, so the `individual` and `time`
  columns entered the frontier (a factor id as one dummy per firm), and with
  no `time` argument the period column that the panel index adds was taken
  too: `"SSRE"`, `"SSFE"`, `"PL80"` and `"TRE"` stopped with errors from plm
  or the optimizer. The `.` now means every other column; `$formula` records
  the expanded frontier.

* **`psfm(mundlak = )` leaves out a firm mean that is collinear with the
  frontier.** A mean that is the same for every firm (period dummies on a
  balanced panel, or a regressor already demeaned within firm), or one that is
  a combination of the frontier's columns and the other means, was added
  anyway: `"SSRE"` and `"TRE"` stopped with "non-conformable arguments", and
  where `"TRE"` did fit, the means' standard errors were in the thousands.
  Such a mean is now dropped, which leaves the model's column space as it was;
  `verbose = TRUE` names it.

* **`psfm("SSRE", mundlak = )` fits an unbalanced panel.** plm's Swamy-Arora
  step is singular once the means are added, and the error blamed the
  "between-firm design". As `"SSCRE"` already does, the components now come
  from the Wallace-Hussain step, checked against Swamy-Arora's for the model
  without the means; with `mundlak = ~ .` the fit equals `"SSCRE"`'s. A subset
  of the regressors, whose components cannot be matched that way, is refused
  with a message that points to `"SSCRE"`.

* **`psfm("KSS")` checks `kss_L` and `kss_L_max`.** `kss_L = 0` fitted one
  factor, `kss_L = 2.5` fitted two, a `kss_L` above
  `min(kss_L_max, T - 1, n - 1)` fitted that cap, all without a word, and
  `kss_L = "x"` stopped with a subscript error. Each is now an error saying
  what is allowed. `?psfm` said an explicit `kss_L` is not capped by
  `kss_L_max`; it is, and now says so.

* **`psfm()` warns when it ignores `start_val`.** `"GTRE_SEQ1"`, `"GTRE_SEQ2"`,
  `"SSFE"`, `"SSRE"`, `"SSCRE"`, `"CSS"`, `"LS"` and `"KSS"` never read it, and the first two stopped with
  an unrelated error ("NAs are not allowed in subscripted assignments")
  because a numeric `start_val` also skipped their first-stage regression.
  `"PL80_MVTN"` warns when `start_val` has the wrong length, which it used to
  ignore silently.

* `sfm()` refuses a `start_val` of the wrong length with a message that names
  the parameters, as `?sfm` already promised. It used to fail inside the
  likelihood with "missing value where TRUE/FALSE needed" or "number of items
  to replace is not a multiple of replacement length".

* **`fitted()`, `residuals()` and `predict()` work on `lcsfm(model_name =
  "LCM_CN")`.** Its classes share one frontier, but the methods refused it as
  "a latent class fit has one frontier per class", and so did
  `efficiency(logDepVar = FALSE)`. `"LCM"` and `"LCM_Z"` are still refused.

* **`selsfm(model_name = "kts")` checks the length of a numeric `start_val`.**
  A wrong length stopped inside `bobyqa()` with "length(lower) == n is not
  TRUE"; it now names the 2k + m + 5 values expected.

* **`npsfm(method = "FLW", dist = "gamma")` no longer returns a negative
  `sigma.u` when the residuals have the wrong skew.** With a non-negative
  third residual moment (or a negative excess fourth moment) the moment
  inversion gave a negative gamma rate, a negative `sigma.u` and a negative
  `mean.correction`, which shifted the "frontier" below the conditional mean,
  all without a warning. It now warns and returns `theta` and `sigma.u` as
  `NA` with no mean correction, as `dist = "exp"` already did.

* **A `psfm()` `start_val` of the wrong length is named as such.** Every
  likelihood model (`"TRE"`, `"TRE_Z"`, `"GTRE_Z"`, `"GTRE_FML"`, `"TFE"`,
  `"TFE_WMLE"`, `"FD"`) ran and then stopped with "length of 'dimnames' [2]
  not equal to array extent". The error now gives the length expected and the
  parameters in order.

### Messages and reporting

* **A formula with a pipe segment the model cannot use now says what to write.**
  `sfm(y ~ x | z)` with the default `"NHN"` only counted pipe separators. It now
  names `"NHN_Z"` and, for determinants of the mean, `"NTN"` with `muhet = ~ z`;
  `"NE"`, `"NTN"`, `"ZISF"`, `"LCM"`, `"TRE"` and `"GTRE"` get the same treatment.
* **`meanefficiency()` and `inefficiency_test()` refusals now name what to use
  instead.** `meanefficiency()` on a model with no implemented distribution of
  u (`TRE`, `LCM`, `selsfm()` and `ivsfm()` fits, among others) points to
  `mean(efficiency(fit))` when the fit has firm-level scores.
  `inefficiency_test()` on a model other than `"NHN"` or `"NTN"` points to
  `skewness_test()` and to refitting with `"NHN"` or `"NTN"`. On an `"NHN"` or
  `"NTN"` fit with `vhet`, `uhet` or `muhet` it said only that the fit had not
  stored its OLS residuals; it now says the test is not stated for those
  models, and why.

* **`psfm("TRE_Z")` could print a bare "NaNs produced".** When the optimizer
  probed `sigv` at its lower bound, a curvature term that is negative by
  construction rounded to positive in the quadrature likelihood, and its square
  root was NaN. The fit already treated that point as a penalty, so no estimate
  was affected; only the unexplained warning reached the user. The term,
  `M (x + M)` with `M` the inverse Mills ratio, is now held to its exact range
  (0, 1) wherever it is used: the TRE/TRE_Z likelihood and efficiency
  posterior, `selsfm()` and `"PL80_MVTN"`. TRE fits can differ from before in
  the last digits (about 1e-4 of a standard error on the test example), because
  the curvature's last bit changed.

* **The wrong-skew messages said "production frontier" on a cost fit.** The
  third moment they report is of the sign-flipped residuals, so the numbers
  were right but the text read as if the orientation had been ignored. The
  `sfm()` boundary warnings, the corrected-OLS warning, `print()`'s boundary
  note and `skewness_test()`'s alternative and data lines now say "cost
  frontier" and that the residuals are sign-flipped. The test itself is
  unchanged.

* **`print.sfma()` could only ever report "k of k fitted".** Both sides of the
  "of" were built from the surviving model list, so a model-averaging run that
  dropped a specification printed as though nothing had been dropped: the one
  thing that line exists to say. The requested set is now kept on the object as
  `$models_requested`, the count reads "2 of 3", and the dropped
  specifications are named. An `sfma` object made before this change reports
  the surviving count alone rather than an invented denominator.

* **`psfm("LS")` reported a converged fit as not converged when it converged
  on the last allowed iteration.** `.fit_ls93()`'s alternating least squares
  breaks out of its loop when the tolerance is met, and the flag was derived
  as `it < maxit`, which is FALSE in exactly that case, so `$ls_converged`
  read `FALSE` and a warning told the user to treat `delta` and the
  inefficiency scores as provisional, on a fit that had met its tolerance. The
  flag is now set where the break happens.

* A user-visible message in `vcov(type = "bhhh")`'s advice read
  "crossproduct"; it now reads "cross-product", matching `DESCRIPTION`'s
  `Language: en-US`.

* **A `sigma_u` collapsed to zero was described as "the correct MLE" even
  under correct skew.** In that case the fit may not be a maximum, and `sfm()`,
  `print()` and `summary()` now say so.

* **`sfm(model_name = "NTN")` with `sigma_v` collapsed now warns** and sets
  `$ntn_sigma_v_at_bound`.

* **`psfm(keep_objective = TRUE)` warns where it has no effect.** It used to
  be ignored silently.

* **`sfa_diagnostics()` labelled estimation-scale quantities with
  reported-scale names**, and reported the divergence for robust fits as
  `logLik`.

* **`estfun()` gave robust fits advice that could not help them.**

* **`density_weights()` and the robust objectives underflowed for very poorly
  fitting observations**, tying their weights.

* **`psfm(gamma = TRUE)` warns when it has no effect.** Only `"TFE"` and
  `"TFE_WMLE"` use `gamma`; every other model ignored it without a word. It
  now warns, and `?psfm` says so.

* **`psfm(seed = )` points to `rand.gtre`.** The message for this sfaR
  argument said `psfm()` had no equivalent; `rand.gtre` is its simulation
  seed.

* **`print()` on a fit returns it invisibly and names the model.** It returned
  `NULL`. Its help page described output it did not give, and so did
  `summary()`'s; both now describe the display as it is.

* **`calibrate_c()` reports the influence ratio it actually reached** when
  no tuning constant meets the target. The warning showed
  `target + |ratio - target|`, which is wrong whenever the ratio stays below
  the target.

* **`print()` on a `lcsfm_homogeneity()` result no longer calls a zero
  statistic an optimizer failure.** Under homogeneity the J-class fit collapses
  onto the one-class fit, and the statistic is zero up to rounding (-5e-10 on
  a typical sample). Any negative value printed a warning that the fit had
  landed below the one-class fit and should be refitted. The warning now needs
  a shortfall beyond optimizer tolerance (1e-6 of the log-likelihood). The
  statistic and the p-value are unchanged.

* **`psfm("TFE_WMLE")`'s `r_hat_m` is named by unit**, as `?psfm` says and as
  `"TFE"`'s already was.

* `vcov(type = "bhhh")`, `"sandwich"` and `"clustered"` give the real reason a
  fit has no score matrix. They swallowed `estfun()`'s error and always advised
  refitting with `keep_objective = TRUE`, which changes nothing for a
  `robust = "mlqe"`, `"psi"` or `"mdpd"` fit or for `estimator = "cols"`,
  `"acols"` or `"cmle"`. `estfun()` itself now says so for the moment
  estimators too.

* `tt_boundary_report()` on a `ttsfm(vhet = )` fit now says that the noise
  scale is parameterized by `vhet`. It used to say the fit predated 1.3.0 and
  should be refitted, which could not help.

* `dcomposed()` with a non-numeric `x` stops with "`x` must be numeric", as
  `pcomposed()` does, rather than R's "invalid argument to unary operator".

* **`sfm()`'s refusal of `start_from` with `vhet`, `uhet`, `muhet` or
  `scaling` says what would have matched.** It said the variance blocks match
  nothing by name, which read as if nothing matched; the frontier would, and
  the message now says to put an earlier fit's frontier at the front of
  `start_val`.

## Dependencies

* `pracma`, `MASS` and `tmvtnorm` are no longer used. `tmvtnorm` is replaced by
  `mvtnorm`, which it was built on. `gsl` and `pbapply` move from `Imports` to
  `Suggests`, so installing from source no longer needs the GNU Scientific
  Library. All fits are bitwise identical except `y_pl_mvtn`, above.

* `npsfm(method = "SZ")` runs its DEA step through the `DEA` package, which
  joins `Suggests`. `lpSolve` is no longer used.

* `torch` joins `Suggests`, for `psfm(sim_backend = "torch")` only. Nothing
  else uses it, and without it every fit is unchanged.

## Documentation

* New vignette, `vignette("getting_started")`: one cross-sectional analysis
  from start to finish, on simulated data so each estimate can be checked
  against the truth. It covers `skewness_test()` and `spec_test_all()` before
  fitting, `uhet_test()`, `sfm()`, `summary()`, `sfa_diagnostics()`,
  `efficiency()`, `efficiency_ci()`, `marginal_effects()`, `TIC()` and
  `vuong()`.
* The README has a new table, "What each model supports": for every model, the
  data it takes, which variance and mean determinants it accepts, the
  `efficiency()` types and intervals it can return, the tests that run on the
  fit, and its estimators. Each cell was checked by running the call. The
  "Which model should I use?" table now suggests `sfma(..., weights = "tic")`:
  the default weights stop with an error when the candidates have equal numbers
  of parameters, as half-normal and exponential do.
* `?gof_test` no longer calls the asymptotic chi-square p-value
  conservative. With the MLE plugged in, the statistic's null distribution lies
  between chi2(k - 1 - m) and chi2(k - 1) (Chernoff and Lehmann 1954), so the
  chi2(k - 1 - m) reference it uses is liberal: measured over 500 replications,
  n = 250 to 2000, it rejected 5.4% to 8.8% of the time at a nominal 5%. The
  bootstrap is the one to use.
* `optHessian = FALSE` is now documented as also skipping the final `optim()`
  stage, so the estimates are the previous stage's, in all seven entry points
  that take it.
* The README has a "Which model should I use?" table and a "Troubleshooting"
  section (issue #3).
* `?sfm` and `?psfm` open with a table of the models they fit, and their
  discussion is split into titled subsections instead of one long run of
  text (issue #3). The numerical narratives move to a new vignette,
  `vignette("sfa_numerical_notes")`.
* `?psfm` explains that `rand.gtre` changes the simulated likelihood, so it is
  not a multistart. To measure the resulting variation, use `simulation_se()`.
* `?efficiency_ci` says that ignoring parameter uncertainty costs `"NTN"` the
  most: at small `n` its intervals cover the true `u` below the stated level,
  almost all of the shortfall in the lower tail.
* `?ttsfm` documents the `"TTHN"` boundary, where `sigma_v` collapses when
  `sigma_u` and `sigma_w` are close.
* `?endogeneity_test` gives a size and power table, from n = 500 to 4000.
* `?gof_test`'s size and power table is re-measured with `B = 999`; it was
  previously measured with `B = 49`, which does not put the nominal 5% level
  on the grid of attainable bootstrap p-values and so made both tests look
  conservative. The `B` argument now explains how to choose it for the level
  being tested.
* `DESCRIPTION` now names the model families, with references. The data sets,
  `sfm()` and `psfm()` have descriptive titles.
* New vignette, `vignette("sfa_from_sfaR_and_frontier")`, for users of
  `frontier` and `sfaR`: the three packages' calls side by side for each model,
  how their variance parameterizations, cost-frontier signs and efficiency
  scores map onto `sfa`'s, and their estimates on one simulated dataset.
  Neither package is needed to build it; their numbers are stored as text.

* **`?sfm` now says that `"NHN"` COLS fits report Coelli's analytic standard
  errors without `cols_boot`.** The `cols_boot` argument and the standard
  errors section said every COLS scale carried `NA` without the bootstrap,
  which was true only of the other models.

* `?data_gen_p` gave the Battese-Coelli path as `u_i exp(-eta (T - t))`, the
  opposite sign of what the generator draws and `psfm("BC92")` estimates; it is
  `u_i exp(-eta (t - T))`, so `eta > 0` means inefficiency falls over time. It
  also gave `exp(0.33 + 0.61 z)` and `exp(0.25 + 0.21 zp)` as the standard
  deviations behind `u_gtre` and `h_z`; they are the variances, the scale on
  which `"TRE_Z"` and `"GTRE_Z"` report their determinants. `y_tfe` and `c_tfe`
  have no constant.

* `vignette("intro_to_psfm")` read numbers off a fit that no longer matched
  its output (the `GTRE` example's `lambda`, `sigma_r` and its t-value, the
  order of the two slope t-values, `sigma_h` and mean `H`). They are now
  computed from the fit. The model table and text said that `TRE` and
  `TRE_Z` are fitted by simulated ML; their default is quadrature. The
  bootstrap note said refits use the default Halton count; they reuse the
  fit's own settings. The tip `vcovCL(fit, cluster = d$firm)` failed on a
  `psfm()` fit, whose scores are per firm; it now says so and points to
  `vcov(fit, type = "clustered")`.

* `?psfm` lists which models use `halton_num`: `"GTRE"` with
  `estimator = "sml"`, `"GTRE_Z"`, and `"TRE"`/`"TRE_Z"` only with
  `integration = "simulate"`.

* `?sfareg-methods` says how BHHH treats weights, and `?sfm` documents the
  new `weights` component. The `?sfa` example passes `estimator = "fiml"` to
  its `GTRE` fit, so it runs without the default-change warning.

* `?psfm`: `"FD"`'s `u_hat` is the predicted inefficiency
  E[u_it | e_i], not "technical efficiency in levels"; `start_v` is also absent
  for `"PL80"`, `"BC92"`, `"K1990"` and `"K1990modified"`.

* `?data_gen_p`: the realized within-firm correlation of `u_mvtn` at
  `rho_mvtn = 0.5`, `t = 4` is about 0.25, not 0.29 (checked against
  rejection sampling from the truncated normal).

* `?data_gen_cs` now documents the `u_tsl` and `y_pcs_tsl` columns.

* `?efficiency` said `type = "mode"` equals 1 where the posterior MEAN of u is
  negative, which never happens. It is 1 where `mu_star`, the location of the
  normal that the posterior truncates at zero, is negative.

* **`$start_v` is described as what it is.** `?sfm`, `?psfm`, `?ttsfm` and
  `?zsfm` called it the starting values; it is the parameter vector at the end
  of the optimization, for most models the first column of `$out`.

* **`?predict.sfareg` no longer says `type = "response"` estimates E[y | x].**
  It is each observation's frontier less its own E[u | e], not
  `x'b - E[u]`.

# sfa 1.2.0

A feature release. In brief:

* **A Wald test for whether the endogeneity correction was needed**,
  `endogeneity_test()`, from Hou, Ramalho and Roseta-Palma (2025). On an
  `ivsfm()` fit it tests `H0: rho = 0` -- that the noise is uncorrelated with
  the reduced-form errors, so a plain `sfm()` fit would have been consistent.
  The null is INTERIOR, since rho lives in the open unit ball, so this is an
  ordinary chi-square and not the chi-bar-square mixture
  `inefficiency_test()` needs. Size 0.046 at a nominal 5% over 1000
  replications; power 1.000 at rho = 0.4 and 0.8.

* **`ivsfm()` now reports standard errors for `rho`.** They were `NA`, on the
  ground that `rho = t/sqrt(1 + t't)` has a non-diagonal Jacobian and a
  delta-method value computed as though it were diagonal would be wrong. The
  first half was right and the conclusion was not: the Jacobian is
  `J = (I - rho rho')/s`, so `Var(rho) = J Var(t) J'` exactly. Checked against
  a numerical Jacobian, and validated end-to-end by the size of the test above
  -- a wrong Jacobian would show up there as a mis-sized test. The full
  covariance travels with the fit as `$vcov_rho`, which the joint test needs.

* **`ttsfm(model_name = "TTHN")` no longer fabricates a log-density it cannot
  compute.** The likelihood needs `D = Phi2(x1, 0; rho1) - Phi2(x2, 0; rho2)`,
  a difference of two bivariate normal CDFs of the same order of magnitude, and
  in parts of the parameter space it cancels completely: at
  `sigma_v = 0.3, sigma_u = 1, sigma_w = 0.2` on a 400-observation draw one
  observation's `D` comes back as exactly 0 while both CDFs are O(0.1).

  `pmax(D, .Machine$double.xmin)` did not repair that -- it invented
  `log(D) = -708.4` for the observation, and that single observation moved the
  summed objective by **715 log-units** in a surface whose real curvature is a
  few units per 0.1 step in log sigma. A cliff that size is what L-BFGS-B
  reports as `ABNORMAL_TERMINATION_IN_LNSRCH`. `D` is now rejected when it
  falls below the rounding error of its own subtraction, which leaves genuine
  small probabilities alone: a `D` of 6e-94 where both CDFs are also ~1e-94 has
  full significance and is kept.

  Three smaller repairs in the same branch: the exponentials for
  `sigma_v`/`sigma_u`/`sigma_w` are clipped at `EXP_CLIP_UPPER` as the `TTNE`
  branch already clipped its own; `rho` is held strictly inside `(-1, 1)`,
  which `sigma_v` small enough does reach; and the substitution of
  `-sqrt(.Machine$double.xmax / n)` -- about `-9.5e152` at n = 200, 140 orders
  of magnitude past the finite penalty it sat beside -- is gone, replaced by
  that penalty. It had also mapped a `+Inf` log-density to a large NEGATIVE
  one, so an unusable draw could be rewarded.

  Measured on eight matched fits: one that previously failed outright now
  converges, and one that previously returned `sigma_w = 0.044` against a truth
  of 1 now returns 1.047 **with a better likelihood**. The other six are
  unchanged. `sigma_v` still collapses toward zero on some draws; that is a
  separate problem and is not fixed.

* **`ttsfm()` no longer throws away a fit because of the optimizer's exit
  code.** It was the only entry point calling `stop()` on ANY non-zero
  convergence code, including L-BFGS-B's code 52,
  `ABNORMAL_TERMINATION_IN_LNSRCH`, which it returns whenever its line search
  meets a discontinuity and usually *having improved* the objective. The guard
  was written when nothing checked `opt$convergence` at all; `opt.optim()` now
  rebuilds at the stage-2 point whenever the value or the Hessian is
  non-finite, so what was left of it only destroyed usable fits. Two of eight
  TTHN test fits returned code 52 with sound estimates where the `stop()` had
  aborted them.

* **What skewness and kurtosis a pair of distributions can actually produce**,
  `moment_range()`, from Papadopoulos and Parmeter (2021). `spec_test()` already
  shipped their formal statistic; this is the range check that comes before it.
  Because the variance share `R` lies in `(0,1)`, the composed error can never
  be more skewed than `u` itself -- Normal-Half-Normal is confined to
  `gamma1 in (-0.995, 0)`, Normal-Exponential to `(-2, 0)` -- so residual
  moments outside that set refute the pair with no test statistic involved.
  That is their Type II failure, alongside the Type I failure of wrong skew.

  Five noise and five inefficiency distributions, including the two whose
  shape is a free parameter: the truncated normal sweeps
  `gamma1(u) in (0, 2)` and `gamma2(u) in (-0.243, 6)` and is the only `u`
  here whose composed error can be platykurtic under normal noise, while the
  gamma is unbounded in both and so can **never** suffer a Type II failure.
  The kurtosis range is not the interval between the two components: with
  leptokurtic noise it dips below both, to `0.674` for Laplace noise with a
  half-normal `u` against the half-normal's own `0.869`.

  **It is a diagnostic, not a test, and the print method says so.** PP2021's
  Tables 1-5 replicate -- their population rows exactly, and Tables 2, 3 and 5
  cell for cell -- and they show the range check over-rejects: with correctly
  specified data at `n = 200` and SNR 3, the sample excess kurtosis leaves its
  theoretical range 26% of the time. Use `spec_test()` for the p-value.

* **A frontier that tolerates the wrong skewness**, `esfm()`, from Hafner,
  Manner and Simar (2018). When the sample skewness of the residuals comes out
  positive -- a small-sample accident, not evidence against the model -- the
  classical MLE collapses: `sigma_u` is exactly zero, every firm is fully
  efficient and the fit says nothing. This model keeps the frontier and widens
  the distribution of `u`, with one parameter `gamma` whose SIZE is the scale
  of inefficiency and whose SIGN chooses the direction of skewness. The
  classical model is nested at `gamma > 0`.

  On a 50-observation wrongly skewed draw, `sfm(model_name = "NHN")` returns
  `sigma_u = 0.0003` and mean efficiency 0.99976; `esfm()` returns
  `gamma = -0.57` with the slopes still near truth.

  Because `gamma = 0` is an **interior** point rather than a boundary, the LR
  test of "no inefficiency" is an ordinary `chi2(1)` -- not the chi-bar-square
  mixture `inefficiency_test()` needs for the classical model. Size over 2000
  replications on the paper's design, at a nominal 5%: 0.178 / 0.082 / 0.054 /
  0.061 / 0.058 for n = 50 / 100 / 200 / 500 / 1000, against the paper's
  0.152 / 0.076 / 0.061 / 0.054 / 0.053. Badly oversized below n = 100, usable
  from n = 200 -- their own conclusion.

  **It is not a free improvement everywhere.** The paper reports smaller bias
  in mean efficiency than the classical model even when the population
  skewness has the correct sign, and that reproduces when inefficiency is not
  small: at `gamma = 0.5` the bias is -0.0001 at n = 100 against the classical
  +0.021. But at `gamma = 0.3`, where 22% of samples are wrongly skewed, this
  model overshoots the other way (-0.040 against +0.036) and is the worse of
  the two at n = 50 (-0.080 against +0.044). A small true `gamma` lets it fit
  sizeable inefficiency of either sign to noise. Use it when the wrong
  skewness is the problem.

* **Kim and Schmidt (2008) two-step test**, `uhet_test()`. The procedure
  applied work actually runs -- fit the frontier, regress the JLMS predictor
  on firm characteristics, test the slopes -- is invalid as usually performed,
  because `u-hat` is a *generated* dependent variable and the first-step
  estimation error enters the second-step variance. The correction is not
  distribution-free, so `"NHN"` and `"NE"` are implemented, the two cases the
  paper works through.

  What it buys: with `z` independent of `x` the corrected and naive tests
  agree, as the theory requires. With `z` strongly correlated with `x`
  (rho = 0.9) the naive standard error is **52% too large** at n = 800 and
  the naive test's size collapses to **0.000** at a nominal 5%, while the
  corrected standard error matches the true sampling spread to within half a
  percent (ratio 0.995) and keeps size 0.032.

  **Caveat, stated plainly:** the corrected test is conservative in these
  simulations. On the paper's own base case it rejects 0.024/0.036/0.028 at
  N = 200/500/1000 against a nominal 0.05, where the paper reports 0.0495 at
  N = 200. The *naive* branch does reproduce the paper's figure for the
  uncorrected test (0.023-0.029 against their 0.0237). The implementation was
  checked against equations (5)-(13), the first-step scores agree with an
  analytic half-normal score to 1e-11, `gamma-hat` is unbiased and Gaussian,
  and an oracle test using the true sampling standard deviation has correct
  size (0.045) -- so the gap is in the variance estimate, not in `gamma-hat`
  or the reference distribution. Two candidate explanations were tested and
  **both refuted**: the homoskedastic second-step variance (the paper's "OLS"
  against its "OLS-H") changes nothing, and neither does using the Hessian
  information rather than the outer product when forming `r_i`. The gap is
  unexplained rather than merely unverified. Read a rejection as meaningful
  and a non-rejection as weak evidence.

  Fits on the wrong-skew boundary are refused rather than answered: every
  `E[u|eps]` is then identical, so there is no estimated inefficiency for `z`
  to explain, and the information matrix is singular there (Waldman 1982).

* **Chen and Wang (2012) centered-residuals moment test**, `cw_test()`. Unlike
  `gof_test()`, it never evaluates the composed-error density or distribution
  function: it compares the empirical characteristic function of the *centred*
  residuals with its theoretical value, which follows from the characteristic
  functions of the two components separately -- in closed form for many pairs
  whose convolution is not, the normal-gamma model being the standard example.

  Centring is what makes it work. A frontier's intercept is not identified
  separately from `E[u]`, so the least-squares intercept estimates
  `alpha - E[u]`; centring cancels it, which is why the test is valid off an
  ordinary regression rather than requiring maximum likelihood. The variance
  corrects for both nuisances -- estimating the scales, and the centring
  itself. Omitting the second understates it and oversizes the test.

  Size at a nominal 5% over 500 replications, half-normal data:

  | test | n | tau=1 | tau=1.5 | tau=2 |
  |---|---|---|---|---|
  | cosine | 500 | 0.070 | 0.054 | 0.050 |
  | cosine | 2000 | 0.046 | 0.044 | 0.050 |
  | sine | 500 | 0.092 | 0.064 | 0.042 |
  | sine | 2000 | 0.068 | 0.062 | 0.064 |

  Power against exponential inefficiency at `tau = 1` is 0.231 (n = 500) and
  0.952 (n = 2000) for the cosine test against 0.108 and 0.706 for the sine
  test. Both of the authors' conclusions reproduce: the cosine test is the
  less sensitive to `tau` and the more powerful, so it is the default.
  **`tau` defaults to a single frequency**: passing several at once gives
  rejection rates of 0.09-0.15 at a nominal 5%, because the cosine moments at
  nearby frequencies are near-collinear and the covariance matrix is then
  near-singular. The authors report the same for their combined `tau`.

  A wrongly signed third moment leaves the moment equations with no admissible
  solution, and that is an error rather than a number; so is a skewness the
  model cannot reach (a normal/half-normal composed error cannot exceed
  0.995 in absolute value). Available for `"NHN"`, `"NE"`, `"NR"` and
  `"NGE"`. `"NU"` is refused: a uniform inefficiency is symmetric, so the
  second and third moments the estimator matches cannot identify it.

* **The Gauss-Legendre rule is now cached.** It depends on nothing but the
  node count and was rebuilt by an eigendecomposition on every call --
  hundreds of times per `cw_test()`, since `numDeriv` differences a
  quadrature-based moment function. Caching also keeps `eigen()` out of forked
  workers: macOS's threaded BLAS is not fork-safe and `mclapply()` segfaulted
  inside it before this was added.

* **Goodness-of-fit tests for the assumed inefficiency distribution**,
  `gof_test()`, from Wang, Amsler and Schmidt (2011). The distribution of `u`
  is the assumption in this model least often defended and least often tested,
  and it is testable: hold the normality of `v` fixed and the assumed `u`
  implies a distribution for the composed error, so rejecting that is
  rejecting the assumed `u`. Kolmogorov-Smirnov and Pearson chi-square, both
  on the composed error rather than on `u-hat` -- which is the same test,
  since `u-hat = E[u|eps]` is monotonic in `eps`, but far easier, and it
  avoids the trap the paper warns about: comparing the spread of `u-hat`
  with the assumed density of `u` is a mistake, not a diagnostic, because
  those are different distributions.

  Parameter estimation is not ignored. The default parametric bootstrap copies
  the estimation step exactly -- each replication draws from the fitted model,
  rebuilds the response, **refits**, forms its own residuals and recomputes the
  statistic. The `"asymptotic"` option gives a chi-square p-value that the
  authors note is conservative at the MLE, and **returns `NA` rather than a
  KS p-value**, because with parameters estimated the Kolmogorov distribution
  does not apply and Bai's (2003) transformation is not implemented.

  Size and power over 200 replications (half-normal data for size, exponential
  data fitted as half-normal for power), at nominal 0.10 / 0.05:

  | | n | KS | chi2 |
  |---|---|---|---|
  | size | 200 | 0.065 / 0.025 | 0.085 / 0.065 |
  | size | 800 | 0.070 / 0.040 | 0.065 / 0.010 |
  | power | 200 | 0.505 / 0.395 | 0.235 / 0.145 |
  | power | 800 | 0.985 / 0.965 | 0.810 / 0.655 |
  | power | 2000 | 1.000 / 1.000 | 0.990 / 0.985 |

  Both hold their size, mildly conservatively, and **KS dominates chi-square
  at every sample size** -- the paper's own conclusion, and the reason it is
  the better default.

* **Coelli (1995)'s hypothesis tests, and his COLS standard errors.** New
  `inefficiency_test()` tests H0: no technical inefficiency, reporting the
  one-sided LR test, the naive LR test, the Wald ratio and the third-moment
  test side by side. The point of the paper is that **the two tests most often
  reported are the two with the wrong size**: H0 puts gamma on the boundary, so
  the LR statistic follows the Gourieroux-Holly-Monfort mixture
  `0.5 chi2(0) + 0.5 chi2(1)` (5% critical value 2.71, not 3.84) and the Wald
  ratio is not asymptotically normal at all. Measured here over 400
  replications per cell at a nominal 5%, with sigma_u = 0:

  | n | LR one-sided | LR naive | Wald | M3T |
  |---|---|---|---|---|
  | 100 | 0.060 | 0.030 | 0.230 | 0.055 |
  | 400 | 0.055 | 0.033 | 0.217 | 0.045 |
  | 800 | 0.060 | 0.035 | 0.182 | 0.062 |

  The one-sided LR and third-moment tests hold their size; the naive LR test
  rejects about half as often as it should; the Wald test rejects three to four
  times too often and does not improve with n. Under the alternative the
  one-sided LR test has the better power of the two valid tests at every sample
  size, which is Coelli's recommendation. `NTN` fits get the mixture
  `0.5 chi2(1) + 0.5 chi2(2)` (5% critical value 5.138, Kodde and Palm 1986):
  only gamma sits on the boundary, as mu may take either sign. Because mu is
  not identified when gamma = 0, no fixed mixture is exact, and in simulation
  the `NTN` test rejects a true null about 11% of the time at the 5% level;
  `?inefficiency_test` suggests testing the `NHN` fit for a test of the right
  size.

* **`sfm(estimator = "cols")` now reports Coelli's analytic standard errors.**
  It previously returned `NA` for `sigv` and `sigu` unless a bootstrap was
  requested, because the OLS errors are not appropriate for them: those
  parameters are non-linear functions of the residual moments `m2` and `m3`,
  not regression coefficients. Coelli's Appendix 1 (A15-A16) gives the correct
  delta-method variance and it is now filled in for `NHN`; the intercept
  additionally carries the error in its `E[u]` shift. `NE` and `NG` keep `NA`
  and the bootstrap, because the moment inversion -- and therefore the
  variance -- is distribution-specific.

  Checked against the nonparametric bootstrap that was already there, on the
  same data: the analytic/bootstrap ratio for `sigu` is 1.047 at n = 200,
  1.011 at n = 800 and 0.984 at n = 3200, which is an asymptotic
  approximation behaving as one should.

  Coelli's A13 inversion turned out to be the moment inversion the package
  already carried as `.gtre_two_step()` (equal to ten decimal places, not
  merely similar), and his A15 variance is the delta method whose GTRE_SEQ2
  implementation is corrected elsewhere in this release -- **including the
  factor of 2 on the covariance term, which A15 independently confirms**, and
  A16's `mu6 - mu3^2 - 6 mu2 mu4 + 9 mu2^3`, which confirms the other two
  repairs. The central moments now live in one shared helper,
  `.nhn_central_moments()`, rather than being derived twice.

* **A composed-error CDF for every cross-sectional model**, `pcomposed_model()`
  and `composed_cdf()`. `pcomposed()` covers the half-normal only, which is
  enough for copulas but not for goodness-of-fit testing, where the CDF is
  needed for whichever inefficiency distribution the model assumes. All
  thirteen are covered: NHN, NTN, NE, NR, NU, NGE, NLN, NW, NG, NNAK, TSL,
  THT and tHN.

  Three parameterizations do not read the way their names suggest and are
  taken from each likelihood rather than from the label: **`THT` lists `sigu`
  before `sigv`**, the only model that does; **`NG`'s `sigu` is the gamma
  scale** and its `mu` the shape; **`NNAK`'s `sigu` is the Nakagami spread**,
  so `Omega = sigu^2`; and `NLN`'s `mu` is a meanlog.

  **`THT` is not an independent convolution.** Tancredi's composed error is
  skew-t, a scale mixture in which `v` and `u` are divided by the *same*
  `sqrt(V/a)`. Treating it as t noise plus an independent half-normal -- which
  is exactly what `tHN` is -- gets the log density wrong by up to 1.74. The
  first draft did precisely that, and the check below is what caught it.

  Verified three ways: against `pcomposed()` for the half-normal, agreeing to
  3.5e-15 relative including a lower tail at `log F = -209`; against a
  four-million-draw simulation for all thirteen models, maximum absolute error
  4e-4 against a Monte Carlo standard error of 7.5e-4; and by numerically
  differentiating the CDF and comparing with each model's own stored
  log-density, which agrees to about 1e-8 for eleven of them. `NLN` and `NW`
  differ by ~3e-3 because their likelihoods are simulated, not because the
  models disagree.


* **`psfm()` died with "system is exactly singular" when a factor was only
  partly collinear between individuals.** Reported from use: `factor(year)` on
  an unbalanced panel, where the between-individual means of the year dummies
  are rank deficient. The guard added in 1.1.5 detected this correctly and
  printed an accurate warning, then did nothing, because it could only express
  the fix by deleting whole formula **terms** -- and 11 of `factor(year)`'s 24
  dummies being collinear names no term that can be deleted without discarding
  the 13 identified ones too. `plm::ercomp()` was then handed the same singular
  design and failed inside `solve()`. The starting-value design is now reduced
  at **column** granularity (`.re_start_design()`), so the identified dummies
  survive, the dropped ones take their starting values from a pooled OLS fit as
  documented, and the likelihood still uses the formula as written. This was a
  no-op for every partly-collinear factor, which is the common case -- a fully
  collinear term was the only shape the old path could handle.

  Two consequences of that path are fixed with it. `collinear_action =
  "warn_drop"` silently dropped nothing in the same situation, and now says so
  instead. And `"GTRE_SEQ1"`/`"GTRE_SEQ2"` took the frontier standard errors
  from the starting-value fit by **position**, which errored on the length
  mismatch once the design was reduced; they are matched by name, with `NA` for
  columns that fit could not identify rather than a neighbour's value.

* **`"GTRE_SEQ1"` and `"GTRE_SEQ2"` are inconsistent for fixed `T`, and now say
  so.** Both hand `plm`'s random-effects output to a second stage that treats it
  as draws from the latent composite errors. It is not: `alpha_hat` is a
  shrunken BLUP and `eps_hat` a quasi-demeaned residual, which attenuates the
  third central moment by about 0.81 at \eqn{T = 10} on the transient side and
  scales the persistent side by \eqn{c^2} and \eqn{c^3}. No factor tends to 1 as
  \eqn{N} grows at fixed \eqn{T}, so both converge to the wrong constants --
  \eqn{\sigma^2_{hr}} settles near 0.68 against a true 0.80. Feeding the same two
  second stages the latent draws instead recovers the truth at the \eqn{\sqrt{N}}
  rate, which puts the fault in the shared first stage rather than in the
  likelihood or the moment inversion. Each call now warns and points at
  `model_name = "GTRE"`. This is a documentation and diagnosis change: the
  estimators are unchanged, and are the large-T procedures they always were.

* **`"GTRE_SEQ2"`'s standard errors were wrong in four ways.** The variance of
  the third central moment used `mu_3^3` for \eqn{\mu_3^2} and `9 * mu_2` for
  \eqn{9\mu_2^3} (also dimensionally inconsistent); the delta-method
  cross-terms were missing their factor of 2; `beta_0`'s error added a standard
  error to a sum of variances instead of its square; and both
  \eqn{\partial\gamma} derivatives were garbled, squaring neither denominator and
  carrying \eqn{m_3} where \eqn{m_2} belongs. Against the Monte Carlo sampling
  standard deviation the reported error for `gamma_uv` was **16 times too
  large** and `sigmaSq_uv` 1.37 times; corrected, both land within 2%. The
  algebra now lives in `.gtre_two_step_se()` so it is unit-tested, and returns
  `NA` at the wrong-skew boundary where it is not differentiable rather than
  `Inf`. `"GTRE_SEQ2"` also reported a `lambda` computed from a *different*
  (likelihood) decomposition than the sigmas printed beside it; it now comes
  from its own.

* **`ttsfm()` returned an infinite penalty on unusable parameter draws, in
  seven places.** `TTNE`, `TTHN` and `TTNLS` each returned
  `.Machine$double.xmax` when a draw produced non-finite contributions. That is
  the construct `sfm()` was converted away from earlier in this release after
  `"NGE"` died on 3 of 45 fits: `optim()` differences the objective to get its
  gradient, and differencing 1.8e308 overflows to a non-finite value, which does
  not steer the search away -- it aborts the fit. `TTHN` was failing at
  \eqn{n = 400} with `ABNORMAL_TERMINATION_IN_LNSRCH`, which is what L-BFGS-B
  does when handed gradient information it cannot use. All seven now return a
  finite penalty.

  The regression test that exists to catch exactly this construct only ever read
  `sfm.R`, which is how `ttsfm.R` kept all seven for as long as the test
  existed. It now reads every file carrying a likelihood closure.

* **`ttsfm()` no longer calls the bivariate normal CDF once per observation.**
  The `TTHN` density was evaluated with `mapply()` over observations, so one
  `mnormt::pmnorm()` call per observation, twice per likelihood evaluation --
  and with a numerically differenced gradient, \eqn{2n(2p+1)} calls per
  optimiser iteration. The correlation argument varies only through
  \eqn{\sigma_u} and \eqn{\sigma_w}, so under homoskedasticity it is one value
  repeated and the whole vector is a single call. Grouped accordingly, with a
  fallback to the per-observation form when the correlation genuinely varies
  per observation -- there, grouping is *slower*, measured at 0.60x. Results are
  bit-identical to the previous form. The gain is about 1.4x, not more:
  `pmnorm()` still loops internally, so the call count falls but the work does
  not. `TTNLS` separately computed each of its two bivariate terms twice; those
  are now computed once.

* **`selsfm()` gains a second model, `model_name = "kts"`**: Kumbhakar, Tsionas
  and Sipilainen (2009), joint estimation of technology choice and technical
  efficiency. Not a variant of Greene (2010), which this entry point already
  fitted, but a different model. Greene has one frontier observed only for the
  selected, with selection correlated with the *noise*. Here both technologies
  are observed, each with its own frontier and its own two scales, and the
  choice depends on **inefficiency itself** -- `u` lowers output through the
  frontier and shifts the adoption decision through the choice equation.
  Neither two-step order works, which is the paper's own argument for
  single-step maximum likelihood: the choice equation cannot be a probit
  because `u` is unobserved, and fitting the frontiers first ignores the
  endogeneity of the choice. Because `u`'s distribution depends on the regime
  while the regime's probability depends on `u`, the marginal density of `u` is
  a mixture of the two half-normals and the observation's density is the same
  mixture of two one-dimensional integrals. `n_nodes` controls the quadrature.

* **`copsfm()` goes from two copula families to fifteen**: Frank, Clayton,
  Gumbel and Joe join Gaussian and FGM, each of the last three with 90/180/270
  rotations, since Clayton, Gumbel and Joe carry only positive dependence and
  nothing rules out a negative association between noise and inefficiency.
  Every density is verified against the second mixed partial of its own CDF, it
  integrates to 1 over the unit square, and it is exactly 1 at the independence
  parameter.

  **`copsfm()` now warns when you choose a family that does not recover its own
  dependence parameter**, and most of them do not. Fitting each family to 25
  samples generated from itself at n = 400, the share of fits returning the
  independence boundary was 0% for Frank and Clayton but 36% for Gumbel, 40%
  for Joe, 56% for Clayton rotated 270 and 60% for Gumbel rotated 90. On data
  from a Gumbel copula with Spearman 0.685 at n = 2000, *every* family
  including the true one returns the boundary and their log-likelihoods differ
  by less than 0.04: the likelihood is close to flat in the dependence
  parameter. That is a property of the model, not of the implementation. The
  warning quotes the measured rate; the rotations that were not measured say
  so. Prefer `"frank"` or `"clayton"`.

* **`zsfm(model_name = "ZISF")` could be trapped at the boundary where the mass
  point vanishes, returning a much worse fit without saying so.** Since
  `P(fully efficient) = exp(-gamma)`, `gamma -> Inf` is the boundary at which
  the model collapses to an ordinary frontier, and it carries its own local
  optimum. On the package's convergence design the default start fell into it
  on roughly **1 replication in 5000**: one fit returned `gamma = 9.93`
  (`p = 5e-5`) with a log-likelihood **188.7 points below** what a start from
  anywhere in the interior reaches. Nothing in the returned object flagged it.

  `zsfm()` now tries several starting values for `gamma` and keeps the best
  attained objective, so it can only improve a fit. The guard applies to
  `"ZISF"` only: `"ZISF_Z"` has no scalar `gamma` -- its layout is
  `(sigv, sigu, beta, z-block)` with the mixing parameterised through the `z`
  coefficients -- so the same perturbation there would move the noise scale.

  Worth knowing if you have compared this model's convergence behaviour before:
  that single fit inflated its sample size's mean squared error 144-fold and
  flattened the log-MSE-on-log-n slope for `gamma` to zero, while four of the
  five sample sizes were textbook (MSE 0.0047, 0.0019, 0.00095, --, 0.00065).

* **The `sigma_u -> 0` repair listed further down opened a second catastrophic
  cancellation, at `sigma_v -> 0`, which is also fixed here.** To be clear about
  the scope, since it affects whether anyone need re-check old results: this
  defect was introduced by that repair and existed only in this release's own
  development. **No published version of the package has it** -- 1.1.5 and
  earlier have the `sigma_u` defect instead, and `.log_phi_tilt()` does not
  exist in them. It is recorded because the mechanism is worth knowing and
  because the fix changes NE's numerics.

  That repair works through `.log_phi_tilt()`, which returns `log Phi(z) + z^2/2`. For an observation
  with `eps < 0` and `sigma_v` small, `z` goes large *positive*, `log Phi(z)`
  is ~0, and so the returned value is essentially `z^2/2` -- which the NE
  branch then subtracted `eps^2/(2 sigma_v^2)` from. At `sigma_v = 1e-8` both
  are about 5e15, where consecutive doubles are ~1 apart, so the result was
  rounding noise: the summed negative log-likelihood read **-5188 where the
  true value is +4398**, an apparently excellent fit in a narrow band that a
  minimiser walks straight into. The domain guard did not catch it, firing only
  at `sigma_v <= 0` while the band sits at 1e-9 to 1e-7.

  The consequence was not a visible failure. `nlminb` found the band, its
  "only accept an improvement" guard passed the point through because the
  objective had improved, and `bobyqa` and `optim` could not escape the corner;
  `optim`'s bounds, rebuilt around the corrupted point, then pinned the
  frontier coefficients. Such fits came back as ordinary `sfareg` objects with
  `convergence = 0` -- correctly, since a bound-constrained stationary point is
  a legitimate success -- while carrying a gradient in the hundreds.

  The subtraction is analytic: `z^2/2 = eps^2/(2 sv^2) + eps/su + sv^2/(2 su^2)`
  identically, so above `NE_TILT_SWITCH` the expression collapses to the 1.1.5
  tilt with no large intermediate formed. The two forms agree to 1e-13 across
  the switch, and below it the tilt form -- and hence the `sigma_u -> 0` fix --
  is untouched. Over 500 replications at `lambda = 3.33`, n = 1000, the rate of
  fits landing more than 0.3 from the truth falls from **3.8% to 1.0%**, the
  log-likelihood **improves on 18 and worsens on none**.

  The root-n convergence sweep was then re-run in full, 1000 replications at
  each of n = 1000 to 5000, and `"NE"` now **passes on the mean basis, which is
  what it used to fail**: slopes -1.023 (`sigma_v`), -1.044 (`sigma_u`), -1.025,
  -1.033 and -1.009 (the frontier coefficients), every R-squared at least 0.989,
  and no failures in 5000 fits. Before the fix those slopes were -0.488, **+0.262**
  -- positive, i.e. error growing with the sample -- -0.745, -0.443 and -0.165.

  This also resolves a dilemma the convergence notes had recorded and left open.
  They found that reverting the likelihood to its 1.1.5 form fixed the tail but
  would reintroduce the `sigma_u -> 0` defect, and concluded "do not revert, fix
  the interaction instead". Above the switch this fix *is* the 1.1.5 algebra, so
  the re-run reproduces that configuration's slopes digit for digit while
  keeping the `sigma_u` protection. Both boundaries are now covered.

  `"NGE"` shares `.log_phi_tilt()` and was checked for the same defect; it does
  not have it.

* **Robust estimation gains its missing half.** `sfm(robust = )` already fitted
  the Normal--Half-Normal frontier by maximum \eqn{L_q}-likelihood, the power-Psi
  criterion and minimum density-power divergence, but the tuning parameter had
  to be supplied by hand with no guidance and no diagnostic. Four new functions
  close that, from Bernstein, Parmeter and Wright (2026):

  * `hscore_select()` chooses the tuning parameter by minimising the Hyvarinen
    score (Sugasawa and Yonekura, 2021) over a coarse-to-fine grid that includes
    the maximum-likelihood endpoint, so the criterion is free to decline
    robustification. It guards two silent failure modes: candidates lost to
    numerical overflow, and warm-start capture in the degenerate
    `sigma_u -> 0` basin.
  * `hscore()` evaluates the criterion, in logarithms. The natural-scale
    expression raises the fitted density to the power `c - 2`, so one
    observation whose density underflows makes the score non-finite; because the
    surviving candidates are those closest to maximum likelihood, the failure
    biases selection toward too little robustness without any warning.
    `stable = FALSE` reproduces the naive evaluation for comparison.
  * `calibrate_c()` gives the fixed alternative: the tuning value at which a
    residual three scale units out retains a stated share of its clean-data
    influence. The influence ratio is **not** monotone for the
    Fisher-consistency-corrected criteria -- Psi and MDPD cross the target twice
    -- so every root is found and reported in a `"roots"` attribute rather than
    resolved silently.
  * `density_weights()` returns the per-observation weight the estimator
    applies, documented with what it can and cannot detect: it responds to
    response contamination and not to a mis-recorded regressor, which can be
    highly influential and still receive a weight near one.

  The power-Psi and MDPD objectives satisfy `obj_MDPD = (1 + c) * obj_Psi`
  identically, so they share a maximiser and are the same estimator at a common
  `c`. Both remain available as peer methods and `calibrate_c()` returns the
  same value for either.

* **`influence_sfa()`**, an influence-function diagnostic for any `"sfareg"`
  fit made with `keep_objective = TRUE`, after Stead, Wheat and Greene (2023).
  The standard outlier rules do not transfer to this model -- they ignore the
  asymmetry of the composed error, so a genuinely inefficient firm reads as an
  outlier and is discarded. It reports the empirical influence function, a
  Cook's-distance-shaped case influence, and **two** sensitivities. Compare
  models on `sensitivity_std`, the self-standardised one: the raw sup-norm
  depends on the parameterisation, and on a clean sample reads 72.6 for `"NHN"`
  against 1322.5 for `"tHN"`, which says nothing about robustness. On the
  standardised scale, contaminating one response takes `"NHN"` from 13.5 to 32.3
  and `"tHN"` from 13.1 to 17.2.

* **A fifth model-fitting entry point, `lcsfm()`** — the latent class
  stochastic frontier, with `n_class` coexisting technologies.

* **New accessors.** `efficiency()` returns technical efficiency with a choice
  of predictor (`"bc"`, `"jlms"`, `"mode"`) and of scale for the dependent
  variable (`logDepVar`); the mode is the only one that reaches exactly 1, which
  it does wherever the posterior mean of inefficiency is negative.
  `meanefficiency()` returns the model-implied `E[exp(-U)]` for ten
  distributions -- seven in closed form -- together with mean efficiency among
  the most efficient p, which is a property of the fitted model rather than of
  the sample. `simulation_se()` reports how much of a simulated-ML standard
  error is simulation noise rather than sampling noise.

* **`sfm()` gains four arguments.** `weights`/`wscale` for observation weights
  (a weight of 2 gives the same estimates as including the row twice);
  `start_from` to seed a hard model from a simpler fitted one, matched by
  parameter name; `scaling` for the Wang-Schmidt scaling-property model on
  `"NTN"`; and `shapehet`, an **experimental** covariate-dependent shape for
  `"NG"`/`"NNAK"` whose limitations are set out in `?sfm`.

* **`vcov(fit, type = "bhhh")`** returns the outer-product-of-gradients
  covariance, which is defined even where the Hessian is not.

* **Regression tables.** `texreg::screenreg()`, `texreg()` and `htmlreg()` now
  render `"sfareg"` fits directly.

* **Two fixes to things that were shipped but did not work.** The `sandwich`
  methods were defined without being registered, so `sandwich::estfun()`,
  `vcovCL()` and `lmtest::coeftest()` all failed on an installed package --
  every test passed because `devtools::load_all()` exports everything. And
  `sim_seed` silently did nothing under the default `sim_type = "halton"`,
  leaving the cross-sectional simulated-ML models with unrandomized draws;
  they are now shifted like the panel models. Fixing the second is what makes
  `simulation_se()` meaningful.

* **`"NNAK"` no longer fails outright at larger shape values.**
  `gsl::hyperg_U` throws above order ~16 and the vectorized call meant one bad
  element nulled the whole vector. There is now a fallback that evaluates the
  parabolic cylinder function by its integral representation, agreeing with the
  route it replaces to 1e-12 where both work.

* **A seventh entry point, `ivsfm()`** — stochastic frontier estimation when a
  regressor is endogenous, in the sense of being correlated with the noise.
  Three estimators from Amsler, Prokhorov and Schmidt (2016): `"IVLIML"` (full
  maximum likelihood over the frontier and the reduced form jointly), `"IVCF"`
  (the two-step control function of Kutlu 2010) and `"C2SLS"` (corrected 2SLS,
  which is moment-based and so reports no log-likelihood). Supplying `uhet`
  gives the model of Amsler, Prokhorov and Schmidt (2017), in which
  environmental variables entering the inefficiency scale may themselves be
  endogenous. Ignoring endogeneity is not a small matter: on simulated data
  with a correlation of 0.6 between the noise and a regressor's reduced-form
  error, an ordinary `sfm()` fit carries a bias of 0.133 in that regressor's
  coefficient where `ivsfm()` carries 0.002. Note that `"IVCF"`'s conventional
  standard errors are understated unless the correlation is zero, and that the
  case where the regressor is correlated with the *inefficiency* rather than
  the noise is not covered.

* **A sixth entry point, `selsfm()`** — Greene's (2010) stochastic frontier
  with a correction for sample selection, for the case where the units in the
  sample are there because of something correlated with the frontier's own
  noise. The selection and frontier equations are supplied as separate
  `selection` and `frontier` arguments. Estimation is Greene's two-step
  scheme: probit on the full sample, then maximum simulated likelihood on the
  selected subsample, with efficiency scores from the simulated Bayes rule
  over the same draws. Note that the standard errors are conditional on the
  first-stage estimate and do not carry the Murphy–Topel correction; bootstrap
  over both stages when inference on `rho` matters.

* **Six new panel estimators**, all classical rather than maximum likelihood
  and none assuming a distribution for inefficiency: `"CSS"`
  (Cornwell-Schmidt-Sickles 1990), `"LS"` (Lee-Schmidt 1993), `"KSS"`
  (Kneip-Sickles-Song 2012), and `"SSRE"`/`"SSCRE"`, which complete the
  Schmidt-Sickles family that `"SSFE"` already began.

* **Heteroskedasticity in more than one error component**, as named formula
  arguments to `sfm()`: `vhet`, `uhet` and `muhet`. The last, with
  `model_name = "NTN"`, is Battese-Coelli (1995).

* **Three corrections that change numeric output**: `"NE"`/`"NGE"` could
  return a positive log-likelihood with `sigma_u` at zero; `nobs()` counted
  rows supplied rather than rows used, so `BIC()` used the wrong `n`; and
  `"NGE"` aborted outright on about 7% of small samples.

* Plus `z_link` for `sfm()` and `ttsfm()`, `marginal_effects()` for panel
  fits, `efficiency_ci()`, and `sfm(model_name = "TSL")`.

Nothing in this release changes the meaning of an existing argument or
`model_name`. Every addition is a new argument defaulting to the previous
behaviour, or a new `model_name` value.


* **Heteroskedasticity in more than one component: new `vhet`, `uhet` and
  `muhet` arguments to `sfm()`.** `sigma_v`, `sigma_u` and (for `"NTN"`) the
  pre-truncation mean of `u` may now each be driven by their own covariates,
  in any combination:

  ```r
  sfm(y ~ x1 + x2 | z_u, vhet = ~ z_v, model_name = "NHN_Z")
  sfm(y ~ x1 + x2, muhet = ~ z_mu, model_name = "NTN")   # Battese-Coelli 1995
  ```

  Named formulas rather than further pipe segments, because pipe POSITION
  already means different things in different families -- the second segment
  is `sigma_w` in `ttsfm()` but `sigma_h` in `psfm()`'s `GTRE_Z` -- and a
  fourth position would not be readable. The existing `| z` keeps its meaning,
  so nothing that worked before changes. `uhet` is the same specification as
  `| z` and refuses if both are given; it exists so that `"NTN"`, which takes
  no pipe segment, can still have a heteroskedastic `sigma_u`.

  Available for `NHN`, `NHN_Z`, `NE`, `NE_Z` and `NTN`. `muhet` requires
  `NTN`, the only family in which a pre-truncation mean exists. Recovery on
  simulated data with all three blocks non-constant, n = 1500: every one of
  the six parameters within one standard error of truth, and the two z-links
  agree to 1e-6 in log-likelihood with deltas differing by exactly the factor
  of two the reparameterization implies.

  Two reasons this matters beyond completeness. Ignored heteroskedasticity in
  `v` biases the estimated FRONTIER, not just its precision (Caudill, Ford and
  Gropper 1995), because the composed error's mean depends on the scales. And
  `vhet` is one of the few specifications that can absorb apparent wrong
  skewness without forcing `sigma_u` onto the zero boundary.

  These fits carry every positive quantity on the log scale, so the parameter
  vector is unconstrained and no variance can be driven onto a boundary by the
  optimizer. `marginal_effects()` reads them with no extra arguments.
  `estimator = "cols"` and the `robust` divergences are moment-based and
  homoskedastic respectively; both refuse rather than silently ignoring the
  new arguments.

* **`print()` and `summary()` now say when a variance scale is on the zero
  boundary**, for `sfm()`'s `sigma_u` under wrong skewness, for `"tHN"`'s
  `sigma_u` absorbed by heavy-tailed noise, and for `psfm()`'s two persistent
  scales. Each says which of those it is, since they mean different things.

  The condition was already warned about at fit time, but a warning is a
  one-off: it does not survive `saveRDS()`, a fresh session, or a loop that
  suppressed warnings to keep the console readable. What people look at
  afterwards is the printed table, and there a collapsed scale appears as an
  ordinary coefficient of `0.0009` with nothing to say that it is a boundary
  solution, that the split it belongs to is unidentified in this sample, or
  that the intercept moved to absorb the difference.

* **`psfm_bootstrap()` warns when asked to bootstrap a boundary fit.** A
  parametric bootstrap resamples from the *fitted* model, so a fit whose
  persistent scale has collapsed resamples from a data-generating process in
  which that component is absent -- and the bootstrap is inconsistent on the
  boundary of the parameter space in any case. The intervals would understate
  the uncertainty in the persistent split rather than represent it, while
  looking perfectly ordinary.

  Since one of GTRE's two persistent scales collapses in roughly a third of
  samples, this is expected to fire in ordinary use. That is the point.

* **`psfm(model_name = "GTRE")` now reports a persistent scale that has
  collapsed to zero**, in `$sigh_at_bound` and `$sigr_at_bound` and in a
  warning naming the surviving scale. Under **both** estimators: `"fiml"`,
  which is the default and packs its results in a separate branch, and
  `"sml"`.

  `GTRE` has two persistent components and the likelihood cannot always
  separate them in a given sample. When it cannot it merges them: one goes to
  zero, the other absorbs its variation and comes back inflated. On simulated
  data with both genuinely present, **one of the two collapsed in 37% of 87
  replications**, and `sigr -> 0` was three to five times commoner than
  `sigh -> 0`.

  **Whether firms or periods help depends on the estimator, and the two
  answers are opposite.** Crossed (N, T) designs on the same DGP, regressing
  the collapse rate on log N and log T:

  | estimator | fits | log N | log T |
  |---|---|---|---|
  | `"fiml"` (the default) | 600 | **-1.66** (0.18) | -0.93 (0.20) |
  | `"sml"` | 251 | -0.68 (0.26) | **-1.07** (0.27) |

  Under the default, firms buy about 1.8 times what periods do; under
  simulated ML it is the other way round. Restricting the `"fiml"` design to
  N <= 200 -- cell for cell the grid the `"sml"` one used -- leaves it at
  -1.64 (0.22), so this is the estimator and not the design; the difference in
  the N coefficient is significant (z = 2.8) and the difference in the T
  coefficient is not.

  So the practical advice under the default is **add firms**: at T = 4 the
  collapse rate falls 68%, 36%, 18%, 6% across N = 50, 100, 200, 400 and
  reaches 0% at N = 400, T = 16. Under `"sml"` that same row is flat (60%,
  39%, 41%), which is why a short panel is a dead end there however many firms
  it has. `?psfm` now gives both.

  **A user-facing consequence: you can tell in advance.** The quantity that
  governs whether a panel supports the split is not `sigma_h/sigma_r` -- that
  only decides which scale dies -- but the persistent variance in the firm
  means against the transient variance still in them,
  `[sigr^2 + sigh^2 (1-2/pi)] / ([sigu^2 (1-2/pi) + sigv^2] / T)`. Across six
  designs varying all four scales it orders the collapse rate perfectly
  (Spearman -1 under both estimators; logistic coefficient on log(S/N) of
  -1.15, SE 0.20): 54% of fits merge at S/N = 0.67, 31% at 1.30, 6% at 11.7.
  Below about 1, expect half your fits to merge; it takes roughly S/N > 5 to
  get under 10%. `?psfm` and the vignette give the formula and a helper.

  One limit, stated because it is easy to over-read: those elasticities were
  measured at `sigma_r = 0.20` against `sigma_h = 0.40`. On a design where the
  random effect dominates instead (0.50 against 0.40, N = 100, T = 6) the
  *level* ordering reverses -- `"fiml"` collapses on 33% of replications and
  `"sml"` on 20%. Which estimator handles the split better depends on how much
  persistent inefficiency there is to find, not on the estimator alone.

  This is usually the CORRECT maximum likelihood estimate, not a failure: on
  one such replication the boundary solution beat the true parameter vector by
  3.66 log units. It is the panel counterpart of the cross-sectional
  wrong-skewness result (Waldman 1982). So it is reported rather than
  prevented -- bounding either scale away from zero would corrupt exactly the
  samples where the boundary is the answer.

  **Your intercept moved with it**, and the warning now says so. One rule
  covers what a collapse does: it *conserves the persistent variance and
  relocates the persistent mean into the intercept*. Those are two different
  destinations -- `h` is half-normal, carrying both a mean
  `E[h] = sigh*sqrt(2/pi)` and a variance `Var(h) = sigh^2 (1 - 2/pi)`, and
  the model has a separate place for each: the intercept takes the mean, since
  `E[y] = beta0 - E[h] - E[u]`, and the surviving persistent scale takes the
  variance. So the survivor does *not* come back at `sqrt(sigh^2 + sigr^2)`;
  that shortcut predicts 0.447 where the answer is 0.313.

  | | surviving scale | intercept |
  |---|---|---|
  | `sigh -> 0` | `sqrt(sigr^2 + sigh^2(1-2/pi))` = 0.3133 | `-E[h]` = -0.3192 |
  | `sigr -> 0` | `sqrt(sigh^2 + sigr^2/(1-2/pi))` = 0.5197 | +0.0955 |

  Measured over 1000 replications at each of five sample sizes: 0.2973,
  -0.3035, 0.5058, +0.0931 -- within 2.5% to 5.1% with nothing fitted, and all
  four slightly below prediction, which is what selection produces rather than
  a wrong constant. The practical consequence is that a collapsed fit does not
  only mislabel the persistent split; it displaces any level read off `coef()`
  by a known and substantial amount.

  **And it is wrong skewness, measured between firms.** Average the OLS
  residuals within each firm -- that average is the persistent part of the
  error -- and look at their skew. Over 1000 replications the samples whose
  between-firm skew came out the wrong way for a production frontier lost
  `sigma_h` to the boundary **69%** of the time against 3.6% for the rest,
  with an ROC area of **0.955** for that one statistic, and not one of them
  collapsed `sigma_r` instead. So a collapsed `sigma_h` is not an accident to
  retry with different starting values: the sample carries no between-firm
  evidence of persistent inefficiency and the estimate says so.

  Read the sign, not a p-value. The firm mean of residuals contains
  `-ubar_i` as well as `-h_i`, and the mean of T half-normals is skewed the
  same way, so the between-firm skew leans negative even at `sigma_h = 0` --
  82% of the time at T = 4, 63% at T = 10, 53% at T = 30. `skewness_test()`
  is therefore not applicable to between-firm residuals as it stands, and
  `?psfm` says so.

  `psfm()` also gains `keep_objective`, which retains the likelihood for the
  simulated-ML panel models so it can be evaluated away from the optimum. That
  is what distinguishes a weakly identified parameter from a badly estimated
  one, and it is how the above was established. `?psfm` has a worked example.

* **Robust and clustered standard errors, via `sandwich`.** `vcov()` returned
  the inverse Hessian and nothing else, which is valid only if the likelihood
  is correctly specified and the observations are independent. Neither is safe
  to assume in applied frontier work, and clustered errors are routine on
  firm-level panels.

  `bread()` and `estfun()` methods are now registered for `"sfareg"` when
  `sandwich` is installed, which is all that package needs:

  ```r
  fit <- sfm(y ~ x1 + x2, model_name = "NHN", data = d, keep_objective = TRUE)
  lmtest::coeftest(fit, vcov. = sandwich::vcovCL(fit, cluster = d$firm))
  ```

  Two requirements, both of which error clearly rather than returning
  something wrong. The fit needs `keep_objective = TRUE`, since the scores are
  differenced from the retained likelihood; and the `robust` divergence
  estimators are excluded, because they do not maximise a log-likelihood and so
  have no score. `sandwich::vcovHC()` does not work and is not expected to --
  its corrections are built from hat values, which are undefined for a
  nonlinear likelihood whose parameters include variance components.

  The scores are central differences with a per-parameter step. Validated two
  ways at the optimum: against `NHN`'s hand-derived analytic gradient (agreeing
  to 3e-07) and against `numDeriv` (2.9e-07), with the column sums vanishing
  relative to their own scale, which is the identity that makes them scores.

  `sandwich` and `lmtest` are in `Suggests`; neither is required to use the
  package.

* **New function `skewness_test()`: a p-value for wrong skewness.** `sfm()`
  already detected the condition -- `$wrong_skew`, `$sigma_u_at_bound`, and a
  warning -- but could not say whether the skew was wrong by more than sampling
  noise. Wrong skew is the single most common reason an applied SFA fit is
  meaningless, so that gap mattered.

  Two tests: D'Agostino's (1970), which is the one Schmidt and Lin (1984)
  appeal to, and Coelli's (1995) `M3T`. Returns an ordinary `"htest"`, so it
  prints like `t.test()` and carries `m3`, `nobs` and `wrong_skew` alongside
  the usual fields. Takes a fitted `sfm()` object -- using the OLS residuals
  the fit recorded, which is what the tests are defined on, rather than the
  composed residuals -- or a bare numeric vector.

  `"agostino"` is the default because it holds its size where the asymptotic
  form does not. One-sided at a nominal 5%, 4,000 replications of symmetric
  residuals:

  | n | 25 | 50 | 100 | 400 |
  |---|---|---|---|---|
  | `coelli` | 0.031 | 0.037 | 0.043 | 0.050 |
  | `agostino` | 0.045 | 0.046 | 0.046 | 0.051 |

  Coelli's is conservative below about n = 100 and the two agree by n = 400.
  The D'Agostino implementation agrees with `moments::agostino.test` to within
  1e-10 at n = 30/60/200/1000.

  `sfm()` fits now also carry `$ols_residuals`, which is what makes the test
  exact rather than re-derived from the recorded call.

* **`lcsfm()` -- the latent class stochastic frontier** (Greene 2005; Orea and
  Kumbhakar 2004; Caudill 2003), a new exported entry point alongside `sfm()`,
  `psfm()`, `zsfm()` and `ttsfm()`. `J` distinct
  technologies coexist in one sample, each with its own frontier `beta_j` and
  its own `sigma_v,j` and `sigma_u,j`, and which one a firm operates is
  unobserved. Class membership follows a multinomial logit with class `J` as
  the reference, constant under `"LCM"` and parameterized by the second formula
  segment under `"LCM_Z"`. The number of classes is `n_class`, default 2.

  Every firm contributes to every class weighted by its class probability, so
  this is not the same as fitting separate frontiers to known subgroups -- the
  groups are not known, and the uncertainty about them is carried into the
  efficiency predictions. `post.prob` is the `n x J` matrix of posterior class
  probabilities, `jlms_class` the class-conditional JLMS scores, and `jlms`
  their posterior-weighted average.

  It is its own function rather than a `model_name` inside `zsfm()`. The two
  are related -- `zsfm()`'s `"ZISF"` is the restricted two-class case in which
  one class has no inefficiency at all -- but a user looking for a latent class
  model would not think to look inside a function named for zero inefficiency,
  and `n_class` means nothing to `ZISF`, whose two components are not free.

  Recovery on simulated two-class data, `n = 800`, true shares 0.60/0.40:
  `beta_1 = (1.00, 0.48, 0.51)` against a true `(1.0, 0.5, 0.5)`,
  `beta_2 = (2.97, 0.98, 0.21)` against `(3.0, 1.0, 0.2)`, scales
  `0.51`/`0.98` against `0.5`/`1.0`, fitted shares `0.598`/`0.402`, and 92% of
  firms assigned to their true class. On three classes at `n = 1200` the
  figure is 95.5% after matching labels.

  **Class labels are identified only up to permutation.** Starting values come
  from splitting the OLS residuals at their `J`-quantiles and refitting within
  each group, which makes a run reproducible on the same data and avoids the
  saddle point that identical starting components would sit at, but it does
  not pin labels to any external ordering. Match classes before comparing two
  fits. The likelihood-ratio test of `J` against `J+1` is not valid here --
  the null puts a class probability on the boundary -- so use `AIC()`/`BIC()`
  and interpretability instead.

* **`psfm()` gave every firm the SAME simulation draws.** A single `R x 2`
  Halton block was built once and recycled across all `N` firms, in three
  separate places. `sfm()` already does the opposite and says why: Train (2002,
  p. 228) attributes Halton's advantage to its coverage *and to the negative
  correlation it induces across observations*, and the second half only exists
  when observations get different blocks. Sharing one block also makes every
  firm's simulation error the same realization, so it cannot average out as `N`
  grows. Firm `i` now gets its own contiguous block.

  Measured, GTRE by simulated ML, 30 replications at each of N = 50/100/200,
  old and new on identical seeds so the comparison is paired: `sigh` improves
  on **62 of 87 pairs** (Wilcoxon p = 0.015) and `sigr` on 48 of 87
  (p = 0.048), while `beta1` -- the control, since the frontier slope is not
  what the draws integrate over -- is unaffected at 46 of 87 (p = 0.41).
  Collapses of `sigh` to exactly zero halved, 11/87 to 6/87.

  The improvement **grows with `N`**, which is the point: 16/28 at N = 50
  (p = 0.58), 21/29 at N = 100 (p = 0.25), 25/30 at N = 200 (p = 0.012). That
  is the shape the mechanism predicts.

  **It does not fix the GTRE convergence failure.** RMSE(N=50)/RMSE(N=200) for
  `sigh` moves from 0.94 to 1.08 where root-n requires 2.00. Shared draws were
  a contributor, not the cause.

* **`rand.gtre` randomized the draws in a way that destroyed what they were
  for.** The old code drew 9999 random permutations of Halton dimension 1 and
  kept whichever correlated least with dimension 2. A two-dimensional Halton
  sequence is worth having because the *pairs* cover the unit square evenly;
  permuting one column preserves each margin, randomizes the pairing, and
  leaves joint coverage no better than random. Measured at `R = 150` with
  primes 2 and 3 and 1000 discarded: joint discrepancy 0.0217 before the
  shuffle and 0.0550 after, against 0.1400 for purely random pairing -- to
  remove a correlation of 0.008 that was never a problem.

  `rand.gtre` now applies a uniform shift modulo 1 (Tuffin 1996; Train 9.3.4),
  which moves the lattice without disturbing its structure: same measurement,
  0.0250. Results change for anyone who passed `rand.gtre`.

* **`psfm(model_name = "KSS")` -- Kneip, Sickles and Song (2012).** The firm
  effect is a smooth function of time lying in an `L`-dimensional space whose
  basis is estimated from the data:
  `alpha_it = sum_r theta_ir * g_r(t)`. Nothing on CRAN implements this, so it
  is a differentiator rather than catch-up.

  It makes explicit what the other time-varying estimators are special cases
  of: `SSFE` is `L = 1` with a constant basis, `LS` is `L = 1` with the basis
  free, `CSS` is `L = 3` with the basis fixed to `{1, t, t^2}`, and `KSS`
  estimates both. Follows the original's three steps -- cross-sectional
  centering by period, then smoothing of each firm's residual trajectory
  followed by an eigendecomposition of their empirical covariance, then
  loadings by least squares -- iterated with `beta`. Balanced panels only,
  which is what the estimator is defined on; it refuses rather than quietly
  fitting something else.

  Recovers the true rank exactly at `L = 1, 2, 3` on simulated data
  (n = 110, T = 10), with the estimated basis spanning the true factor space
  and `sigma_v` recovered to within 3%.

  Both tuning choices are exposed. `kss_smooth` defaults to GCV; `kss_L`
  defaults to the Bai and Ng (2002) `IC_p2` criterion, which is **not** the
  original paper's threshold rule -- said plainly in `?psfm` because a
  different rule can select a different `L`. `$kss$eigenvalues` is returned so
  the choice can be inspected.

  The automatic search is capped at `floor(T/2)`, and warns if it selects that
  cap. `IC_p2` works because the residual variance flattens out once the real
  factors are in; on a short panel, letting `L` reach `T - 1` lets the factors
  span nearly the whole time dimension, so the variance collapses and no
  penalty competes. Measured at n = 100 over five seeds and two true ranks, an
  uncapped criterion returned its maximum on **all ten** designs at `T = 6` and
  again at `T = 8`. With the cap it recovers the true rank exactly from `T = 8`
  upward. An explicit `kss_L` is the user's own call and is not subject to the
  cap.

  One trap worth knowing: `KSS`'s period centering means its `alpha_hat`
  carries no period mean while `CSS`'s and `LS`'s do, so the two differ by a
  per-period constant *by construction*. Correlating them directly understates
  the agreement badly (0.93 against 0.99 on a design where they agree). Compare
  `u_hat`, which is a within-period contrast and invariant to the shift.

* **`psfm(model_name = "SSRE")` and `"SSCRE"`** complete the Schmidt-Sickles
  (1984) family that `SSFE` starts: the GLS estimator, and its
  correlated-random-effects correction. `SSRE` is more efficient than `SSFE`
  and identifies time-invariant regressors, but assumes the effects are
  uncorrelated with the regressors -- in a frontier model, that a firm's
  inefficiency is unrelated to its input choices.

  `SSCRE` adds the within-firm means of the time-varying regressors (Mundlak
  1978), which models that correlation rather than assuming it away. Its
  slopes then equal `SSFE`'s within slopes **exactly**, which the tests pin at
  1e-6; the coefficients on the added means (reported with a `.mean_` prefix)
  are the Mundlak form of the Hausman test.

* **Two classical time-varying panel estimators: `psfm(model_name = "CSS")`
  and `psfm(model_name = "LS")`.** Cornwell, Schmidt and Sickles (1990) and
  Lee and Schmidt (1993). Both sit between `"SSFE"`, which holds inefficiency
  fixed over time, and the ML panel models, which let it move only by assuming
  a distribution for `u` and a decay path for it: these let the firm effect
  itself vary with time and read inefficiency off it, assuming no distribution
  at all.

  They differ in what they spend on flexibility. `CSS` gives every firm its
  own quadratic in time (`3N` parameters; firms may overtake one another;
  `T_i >= 4` required before a firm contributes to beta). `LS` imposes one
  common temporal pattern scaled per firm, `alpha_it = delta_t * alpha_i`
  (`N + T - 1` parameters; the ranking of firms cannot change, only the
  spread). Cross-over versus no cross-over is the substantive choice between
  them.

  `CSS` residualizes on each firm's own `(1, t, t^2)` rather than building
  `3N` dummy columns, and refuses a regressor spanned by those quadratics (a
  pure time trend, say) instead of reporting it as a small coefficient. `LS`
  is a rank-one factor model and is fitted by alternating least squares, so an
  unbalanced panel needs no special-casing. On simulated data at N = 90,
  T = 8, `LS` recovers the temporal pattern with correlation > 0.99 to truth
  and the firm scales at 0.995; both recover the frontier slopes and the noise
  standard deviation.

  Neither is maximum likelihood, so neither carries an `$opt` component and
  `logLik()`/`AIC()`/`BIC()` return `NA` with a warning, as for `SSFE`.

* **The wrong-skew boundary report fired on a knife-edge.** `sfm()` flags
  `sigma_u_at_bound` when the one-sided scale collapses relative to the
  residual SD, and the threshold was `1e-3`. On the design used to test it the
  collapsed sample sits at `8.6e-4` and the interior ones at `0.47-0.71`, so
  the threshold cleared the case that matters by a factor of **1.16** and the
  others by 470. An optimizer's stopping point moves by more than 16% between
  BLAS implementations: the same fit reported `TRUE` locally and `FALSE` on
  another platform. Now `1e-2`, which sits in the middle of a gap spanning
  nearly three orders of magnitude and leaves every sample at least 11x clear.

  This only ever changes the SECOND of two conditions -- the warning also
  requires wrong skew (`m3 >= 0`), which is a deterministic function of the
  data -- so the practical effect is that the report is stable across
  platforms rather than that it fires more often.

* **`nobs()` counted rows SUPPLIED rather than rows USED, so `BIC()` was
  computed against the wrong n whenever any row was dropped for
  missingness.** `nobs.sfareg()` re-evaluated the `data` argument of the
  recorded call, which of course returns the full frame; `data_proc2()` has
  always dropped incomplete cases before fitting. On a 300-row frame with 7
  missing values `nobs()` returned 300 against 293 actually used. The fitted
  object now records the effective count directly, and `nobs()` falls back to
  the length of a stored per-observation vector before it resorts to
  re-evaluating the call.


* **`sfm(model_name = "NE")` could return a positive log-likelihood with
  `sigma_u = 0` and a divergent `sigma_v`.** The log-density was built as
  `-log(sigma_u) + log Phi(z) + eps/sigma_u + sigma_v^2/(2 sigma_u^2)`. Using
  `pnorm(log.p = TRUE)` for the middle term is correct as far as it goes, but
  that term and the tilt both diverge like `z^2/2` with opposite signs as
  `sigma_u -> 0`, and their sum is a catastrophic cancellation. At
  `sigma_v = 587`, `sigma_u = 1e-7` the two are `-/+1.7252e19`, where
  consecutive doubles are 2048 apart, so the sum came back as rounding noise --
  positive noise, which the optimizer then maximized by running `sigma_u` to
  its lower bound.

  This was not rare and it was silent: scanning 150 samples at
  `lambda = 0.75`, `N = 100`, one returned `sigma_v = 587.4`, `sigma_u = 0`,
  `logLik = +468992`, and another `sigma_v = 3.4e15`, `logLik = +7.9e30`, both
  as ordinary `sfareg` objects with no error and no warning. Across a
  12-cell design at 1,500 replications the rate was 0.74%, reaching 4.4% at
  `lambda = 0.5`, `N = 100`.

  New `.log_phi_tilt()` (`matrix_utils.R`) does the cancellation analytically
  instead. Because
  `z^2/2 = eps^2/(2 sigma_v^2) + eps/sigma_u + sigma_v^2/(2 sigma_u^2)`, the
  tail expansion of `log Phi(z)` cancels the tilt exactly and leaves only
  `-eps^2/(2 sigma_v^2) - log(2 pi)/2 - log(-z) + log1p(-1/z^2 + 3/z^4 - ...)`,
  in which no large intermediate is ever formed. It agrees with the previous
  expression to 8.5e-13 over 75,000 evaluations wherever the previous one was
  trustworthy, integrates to 1, and takes **this** failure rate to 0 in 2,200
  fits.

  To be precise about what that last number does and does not cover: it is the
  rate of the catastrophic-cancellation failure -- a positive log-likelihood
  with `sigma_u` at its bound -- and nothing else. It is not a claim that `NE`
  fits are uniformly well behaved. `convergence/CONVERGENCE_STATUS.md` records
  a separate and still-open defect at the other end of the parameter space: at
  `lambda = 3.33` the root-n sweep shows a tail of 2-4% of replications landing
  far from the truth on some parameter, and unlike the rest it does not shrink
  with `n`. There the scales are near the truth and the frontier SLOPES break,
  with `beta1` and `beta2` trading against each other, so it is a different
  failure from this one and is not addressed by this fix. The two live in
  different regions -- cancellation bites at LOW lambda, the tail at high -- and
  the median fit is unaffected in both.

* **`"NGE"` carried the identical defect and is fixed the same way.** Its
  likelihood is a difference of two exponentially tilted Gaussians, both with
  the same structure as `"NE"`; both now go through `.log_phi_tilt()`, in the
  likelihood and in the post-estimation efficiency block. Agreement with the
  previous expression is 7.1e-10. `"TSL"`, `"TTNE"` and `"NE_Z"` share the
  structure and have **not** been checked.

* **`"NE"` starting values now come from a bias-corrected moment estimator**
  (new `R/ne_start.R`) rather than the flat `sigma_u = sigma_v = 0.1` that
  `start_cs()` hands every cross-sectional model. Minus the mean negative OLS
  residual has an exact asymptotic bias factor `h(lambda)`; `.ne_start()`
  divides it out, shrunk by the share of MSE the bias accounts for. Over an
  88-cell design at 2,000 replications, total MSE of the start against the
  truth: 5.49 for the uncorrected version, 2.86 for the third-moment (COLS)
  inversion, 1.88 for their minimum, 1.82 for this one. Effect on the fitted
  MLE is smaller and confined to `lambda >= 1.5`, where it lowers MSE of
  `sigma_u-hat` by 5-51%; below `lambda = 1` it changes nothing. Derived in
  Bernstein, Parmeter and Wright, "Starting Values for the Normal-Exponential
  Stochastic Frontier Model".

  Note this leaves the flat `0.1` start in place for every *other*
  cross-sectional model, which `PROJECT_STATUS.md` still lists as open.

* **`sfm()` now reports when `sigma_u` sits on the zero boundary under wrong
  skewness, instead of saying nothing.** A one-sided scale at zero when the OLS
  residuals are skewed the wrong way is the *correct* maximum likelihood
  estimate -- the Type I failure of Olson, Schmidt and Waldman (1980) -- not a
  numerical problem. The `estimator = "cols"` path has warned about this for
  some time; the likelihood path did not, so a user got a boundary fit with no
  explanation.

  New `$wrong_skew`, `$sigma_u_at_bound` and `$residual_m3` components, plus a
  warning that says what the boundary means and that the efficiency scores are
  uninformative there. Measured at `lambda = 0.75`, `N = 100` over 600 fits:
  13.2% of samples are wrongly skewed, 17.7% of *those* put `sigma_u` on the
  boundary, and **not one** correctly skewed sample does. That is why the fix
  is to report the boundary rather than bound `sigma_u` away from zero -- a
  bound would corrupt precisely the samples where the boundary is the answer.

* **`"NE"` no longer emits a stream of `NaNs produced` warnings.** Its
  likelihood had no guard against a non-positive scale, so the optimizer
  probing `sigma_u <= 0` evaluated `log(sigma_u)` and warned -- 17 times in a
  single fit on a wrongly skewed sample, burying the warning that mattered. It
  now returns a large finite penalty for out-of-domain parameters, as `"NLN"`
  and `"NW"` already do. **No estimate changes**: this bounds the objective's
  domain, not the estimate.

* **`"NGE"` aborted outright on about 7% of small samples, and `"NU"` could
  have.** Both guarded their scale parameters with
  `return(.Machine$double.xmax)`. `optim()` differences the objective to form a
  gradient, and differencing 1.8e308 overflows to a non-finite value, so the
  fit died with `non-finite finite-difference value` instead of the optimizer
  being steered away. Measured before the change: 3 of 45 `"NGE"` fits at
  `N = 150` failed this way, including at `sigma_u = 1, sigma_v = 0.3`. Both now
  use the same finite penalty the other branches use -- 0 of 45 failures after,
  and `"NU"` estimates are bit-identical across 45 fits, since the penalty only
  ever applies where the parameters are already inadmissible.

* **`ttsfm()` gains `z_link` too**, completing the cross-sectional half of the
  variance-determinant inconsistency. Two-tier models placed `z'delta` on the
  standard deviation, like `sfm()` and unlike `psfm()` and the competing
  packages; `z_link = "var"` aligns them. The default is `"sd"`, and fits under
  it are byte-identical to before -- checked against the previous build with
  the particle swarm seeded, for both `"TTNE"` and `"TTHN"`.

  Both tiers move together: `delta` on `zu` and on `zw` each halve exactly
  between the links, while the maximised log-likelihood and the frontier
  coefficients are unchanged.

* **`marginal_effects()` now works on panel fits**, `psfm(model_name = "TRE_Z")`
  and `psfm(model_name = "GTRE_Z")`. These place `z'delta` on the variance,
  and the link is read from the fit rather than assumed, so their effects are
  directly comparable with an `sfm()` fit -- including one fitted with the new
  `z_link = "var"`.

  `"GTRE_Z"` separates persistent inefficiency from transient, and **both**
  are reported: `component = "u"` for the transient block and
  `component = "h"` for the persistent one. Each block is located by name
  rather than by position, because the `sigma_h` coefficients are the
  *trailing* ones -- a positional rule would have silently reported `sigma_h`
  effects under a `sigma_u` label. Output columns carry the component
  (`dE_u.dz` against `dE_h.dzp`), so a table cannot be misread once separated
  from the call that produced it. The default is `"u"`, so nothing existing
  changes.

* **`sfm()` gains `z_link`, which fixes a real trap in comparing `_Z` fits
  across the package.** `sfm()`'s `"NHN_Z"`/`"NE_Z"` put the
  variance-determinant linear predictor on the standard deviation,
  `sigma_u = exp(z'delta)`, while `psfm()`'s `"TRE_Z"`/`"GTRE_Z"` put it on the
  variance, `sigma_u = sqrt(exp(z'delta))` -- as do the competing packages.
  Since `exp(eta) = exp(eta/2)^2` the two fit the same model and return the same
  `sigma_u`, the same log-likelihood and the same marginal effects, but `delta`
  under the SD link is exactly **half** `delta` under the variance link. Reading
  a `delta` from one family as if it came from the other therefore doubles or
  halves every reported effect.

  `z_link = "var"` puts an `sfm()` fit on the same footing as `psfm()` and
  `sfaR`. **The default is `"sd"`, so no existing result changes.** The
  efficiency predictor and the `z_spec` that `marginal_effects()` reads both
  follow whichever link was used.

* **`sfm()`'s simulated-ML models `"NLN"` and `"NW"` now estimate the composed
  density from two proposals at once, which fixes an accuracy defect that no
  single-proposal scheme can.** The integrand is a product of a normal kernel of
  width `sigma_v` centred at `u = -eps` and the inefficiency density. Drawing
  from the inefficiency quantile -- what both models did through 1.1.5 -- misses
  the kernel whenever it is the narrow factor: at `eps = -4.7` with
  `sigma_v = 0.3` the spike needs a draw beyond the 0.9999 quantile, while 400
  draws reach only about 0.9975, and five observations in 800 carried 72% of
  `"NW"`'s total error. Drawing from the noise instead cures that case and
  breaks the mirror one, wherever the inefficiency density is the narrow factor.

  Both draws are now taken -- half the count each -- and combined by the balance
  heuristic of Veach and Guibas (1995), each draw weighted by which proposal was
  likelier to have produced it. There is no selection rule to get wrong. Total
  error against adaptive quadrature, over an 80-cell parameter grid on a
  300-observation sample, restricted to the cells an optimizer can reach:

  | cells within ... of the optimum | 1.1.5 scheme | now |
  |---|---|---|
  | `"NW"`, 200   | 220, worst cell 172    | **16**, worst cell **5.7** |
  | `"NW"`, 500   | 3633, worst cell 1910  | **40**, worst cell **11** |
  | `"NW"`, 1000  | 17900, worst cell 8553 | **128**, worst cell **64** |
  | `"NLN"`, 200  | 233, worst cell 120    | **11**, worst cell **1.0** |
  | `"NLN"`, 500  | 3564, worst cell 1553  | **49**, worst cell **8.8** |
  | `"NLN"`, 1000 | 15962, worst cell 6639 | **205**, worst cell **63** |

  (Each scheme is measured at its own draw rule, so `"NW"`'s 1.1.5 column uses
  the 400 draws that version would have taken and the new column 200.)

  `"NW"`'s draw rule drops from `max(400, 8*sqrt(n))` to the `max(200,
  3*sqrt(n))` `"NLN"` already used, so at n = 1500 an `"NW"` fit costs about
  what it did in 1.1.5 (roughly 50 seconds) while being far more accurate;
  `"NLN"` costs about 1.5x more, since its draw count did not fall. `Nsim`
  still means the total number of draws.

  The two models now also converge at the same rate, so the old advice that
  `"NLN"` needs far more draws than `"NW"` no longer applies -- that was a
  property of the integration scheme, not the model. At n = 3000, measured
  against quadrature at the true parameters, total simulation error is 3.4
  log-likelihood units for `"NLN"` and 3.0 for `"NW"` at the default, falling
  to 0.07 and 0.06 at `Nsim = 6400`. The comparable figure for the old scheme
  was 226.8.

  The accuracy gain shows up in the estimates. Over 12 replications at
  n = 800, bias and RMSE against the true parameters:

  | | sigma_v | sigma_u | shape | x1 |
  |---|---|---|---|---|
  | `"NW"` 1.1.5 | +0.036 / 0.066 | -0.149 / 0.237 | -0.160 / 0.293 | -0.021 / 0.043 |
  | `"NW"` now   | **-0.006 / 0.044** | **-0.024 / 0.112** | **+0.001 / 0.111** | **+0.001 / 0.045** |
  | `"NLN"` 1.1.5| -0.012 / 0.022 | +0.005 / 0.101 | +0.012 / 0.166 | +0.003 / 0.037 |
  | `"NLN"` now  | -0.004 / 0.035 | **+0.003 / 0.080** | **+0.005 / 0.131** | +0.002 / 0.038 |

  `"NW"` is the clear case: its `sigma_u` and shape bias essentially vanish and
  their RMSE roughly halves. `"NLN"` improves more modestly, and its `sigma_v`
  RMSE is slightly worse -- at 12 replications that difference is within noise
  and should not be read either way.

  The efficiency predictor reuses the weights the likelihood computed, so
  `u_hat` cannot drift away from the density that was maximised.

* **`sfm()` gains user control over its simulated-ML draws**, following the
  practice in Train (2002, ch. 9) and matching the options `sfaR` exposes:
  `sim_type` (`"halton"`, `"sobol"`, `"torus"`, `"uniform"`), `antithetics`,
  `sim_burn`, `sim_scrambling`, `sim_prime` and `sim_seed`. These affect the
  models fitted by simulation, `"NLN"` and `"NW"`.

  `"sobol"` with `sim_scrambling` 1-3 is the scrambled sequence of Bhat
  (2003), which removes cross-dimension correlation while keeping the
  coverage. `"uniform"` exists as a baseline to measure against, not as a
  recommendation -- Bhat (2001), quoted by Train, found 100 Halton draws more
  precise than 1000 pseudorandom ones. `antithetics = TRUE` takes half the
  draws from the sequence and creates the rest as mirror images (Hammersley
  and Morton 1956), which costs nothing.

  **Defaults reproduce the previous behaviour exactly** -- Halton, no
  antithetics, 1000 leading elements discarded -- and this is asserted by a
  test that rebuilds the old construction and compares byte for byte, so no
  existing result moves.

* **The draw construction is now one shared internal function**,
  `.sml_draws()`, rather than being written inline at each site. That matters
  beyond tidiness: the sites had drifted apart, with `sfm()` giving each
  observation its own contiguous block of the sequence while `psfm()` hands
  every firm the same one. Train (ch. 9) attributes the value of a
  low-discrepancy sequence to its coverage *and* to the negative correlation
  it induces across observations, and the second only exists when units get
  different blocks. The shared constructor always blocks by unit and takes a
  `dim` argument for the multi-dimensional panel case, so the other entry
  points can adopt it directly.

* **New model `sfm(model_name = "TSL")`: the normal / truncated skew-Laplace
  frontier (Wang 2012).** Inefficiency has the signed-mixture density
  `f(u) = ((1+lambda)/(sigma_u(2*lambda+1))) [2 exp(-u/sigma_u) -
  exp(-(1+lambda) u/sigma_u)]` on `u >= 0` -- the second exponential enters
  *negatively* -- so it nests the exponential model as `lambda -> 0` while
  allowing a non-monotonic inefficiency density. Reports
  `(sigv, sigu, lambda)` plus the frontier, with both `u_hat` and
  `exp_u_hat`.

  The composed density is evaluated as a difference in log space rather than
  by subtracting the raw terms. Both carry `sigma_v^2/(2 sigma_u^2)`, which
  overflows once `sigma_u` is small relative to `sigma_v` -- on a routine grid
  spanning `sigma_u` in {0.05, 0.1, 0.3} and `sigma_v` in {0.3, 1} the direct
  form returns `NaN` or `Inf` at 9 of 30 points, including `sigma_u = 0.05`,
  `sigma_v = 1`, `eps = 0`, which is not an extreme point. The log form is
  finite throughout.

  Verified two ways: against numerical convolution of the implied `u` density
  with the normal noise (agreeing to 8 decimals across `lambda` in
  {0.5, 1.5, 4}), and against an independent implementation, which it matches
  to an identical log-likelihood and identical coefficients on 8 of 8 samples.
  `lambda` is a shape parameter and is the least sharply identified of the
  three -- read its `t`-value before interpreting it.

* `data_gen_cs()` gains `lam_tsl` and the matching `u_tsl` / `y_pcs_tsl`
  columns. The signed mixture cannot be drawn by picking a component, so it
  is drawn by rejection off its first exponential; the acceptance probability
  never falls below 1/2.

* **New function `efficiency_ci()`: Horrace and Schmidt (1996) confidence
  intervals for individual inefficiency.** `sfa` has always reported point
  predictions of `u_i` -- `u_hat` (Jondrow et al. 1982) and `exp_u_hat`
  (Battese and Coelli 1988) -- and nothing about how sharply either is pinned
  down. Both are posterior means of `u` given the composed residual, and the
  posterior is a truncated normal in closed form, so the interval costs no
  estimation beyond the fit itself. Returns a data frame of
  `u_lower`/`u_hat`/`u_upper` and the corresponding technical-efficiency
  bounds, at any `level`.

  Available for `sfm()`'s `"NHN"`, `"NHN_Z"`, `"NE"` and `"NTN"`, whose
  posterior really is a truncated normal. Other models have a posterior of a
  different shape, and the function says so by name rather than returning a
  number the formulas do not support.

  These intervals condition on the fitted parameters: they do not narrow as
  `n` grows, because they measure the irreducible difficulty of splitting one
  residual into noise and inefficiency, not estimation uncertainty. That is
  worth knowing before reading an efficiency ranking closely -- on a routine
  200-observation half-normal fit the median 90% interval for a single unit
  spans about 0.49 in efficiency, against a total spread of 0.85 across all
  the point predictions.

* **`npsfm(method = "SZ")` now solves its DEA step in the package.** The
  output-oriented envelopment program is computed directly, as one linear
  program per unit, by the new internal `.dea_out()`, covering all four
  returns-to-scale settings. `Suggests` gains `lpSolve`, a general-purpose
  linear-programming solver (pure C, no system libraries).

  Results are unchanged, and were verified against an independent reference
  implementation over all four returns-to-scale settings at n = 30, 80 and
  150, with one to three inputs and one to two outputs: agreement to 3e-12 or
  better throughout.

* **New function `marginal_effects()`: what the `_Z` models' `delta`
  coefficients actually mean for inefficiency.** For a fit whose inefficiency
  scale depends on covariates, it returns the per-observation
  `d E[u]/d z_k` and `d Var[u]/d z_k`, with the average marginal effects
  attached. These are what applied papers report; a `delta` on its own is a
  coefficient in a log link for a scale parameter and is not interpretable in
  the units of either `u` or `z`.

  This also defuses a long-standing trap. `sfm()`'s `"NHN_Z"`/`"NE_Z"` put the
  linear predictor on the standard deviation and `psfm()`'s `"TRE_Z"`/
  `"GTRE_Z"` put it on the variance, so the same `delta` means different
  things in the two families -- the marginal effects differ by a factor of
  two. The effect is on the scale of `u` either way, so reporting it rather
  than the coefficient removes the ambiguity. The returned object records
  which convention was used.

  Currently covers `sfm()`'s `"NHN_Z"` and `"NE_Z"`; `psfm()`'s panel `_Z`
  models are not wired up yet. Standard errors are deliberately not reported --
  see `?marginal_effects` for why.

* `"NHN_Z"` and `"NE_Z"` fits now carry a `$z_spec` component (the
  variance-determinant design, its coefficients, and the link convention),
  which is what `marginal_effects()` reads.

* **`sfm(model_name = "NNAK")` now starts from the method of moments.** The
  normal-Nakagami likelihood has `sigma_u -> 0` as a genuine attractor, and
  the previous hard-coded start of `sigma_u = sigma_v = 0.1` sat next to it.
  Over twelve samples at n = 3000 with a true `sigma_u` of 1, the old start
  drove `sigma_u` to 0.0013 and to 0.0000 on two of them -- inefficiency
  vanishing altogether, with the frontier intercept pushed negative -- for a
  log-likelihood 44 and 45 points worse than the new start reaches. The new
  start was never worse on any of the twelve and was strictly better on seven,
  for a mean gain of 7.9 log-likelihood points.

  The construction follows FronPy (Stead 2024, *Journal of Productivity
  Analysis*, the paper these closed forms come from): invert the half-normal
  moment equations for the two scales and shift the frontier intercept up by
  the implied `E[u]`. The half-normal is the right auxiliary because it is the
  `m = 1/2` member of the Nakagami family. The shape still starts at 0.5, as
  before. When the residuals are skewed the wrong way and the moment equations
  have no admissible solution, the old constants are used as before.

* **`sfm(estimator = "mols")` is accepted as a synonym for
  `estimator = "cols"`.** What the package computes under that name is the
  *modified* OLS moment estimator of Olson, Schmidt and Waldman (1980) -- it
  inverts the second and third central moments of the OLS residuals -- and not
  Winsten's *corrected* OLS, which shifts the intercept by the largest
  residual and estimates no variance parameters. The documentation now names
  it MOLS and draws the distinction. `"cols"` is unchanged and not deprecated.

* Fitted `"sfareg"` objects from the four models above carry a new
  `$u_posterior` component (`mu_star`, `sigma_star`), which is what
  `efficiency_ci()` reads.

# sfa 1.1.5

* **The `intro_to_psfm` vignette now builds in a fraction of the time.** At
  CRAN's request, the models it fits are sized as toy illustrations rather
  than as estimation exercises: the simulated panel is 70 firms over 6
  periods instead of 100 over 10, the simulated-ML fits draw 50 Halton
  points via `halton_num` rather than the default
  `ceiling(sqrt(nrow(data))) + 100`, and the `psfm_bootstrap()` example
  uses 5 replications on a 30-firm panel instead of 10 on 60. Vignette
  rebuild time falls by roughly a factor of five. The reported estimates
  therefore differ from previous versions, and the vignette now says
  plainly that they are not to be read as a serious fit.

* Every model fit in that vignette now sets `rand.gtre` and `rand.psoptim`.
  With `PSopt = TRUE` the particle-swarm stage draws from the session's RNG,
  so the vignette's results previously changed from one build to the next;
  they are now reproducible.

* No change to any R code, to `NAMESPACE`, or to the documented interface.

# sfa 1.1.4

## Breaking change

* **`psfm(model_name = "GTRE")` now defaults to full information maximum
  likelihood.** The four ways of fitting the four-component GTRE model were
  four separate `model_name` values, which made them look like four different
  models rather than four routes to the same one. They are now selected with an
  `estimator` argument, in the same spirit as `sfm()`'s `estimator = c("mle",
  "cols")`:

  - `"fiml"` (the default) -- full information ML through the closed-skew-normal
    representation. Deterministic; requires a balanced panel.
  - `"sml"` -- simulated ML over Halton draws. Handles unbalanced panels. **This
    is what `"GTRE"` meant through 1.1.3.**
  - `"seq1"`, `"seq2"` -- the two-step moment estimators.

  Scripts that pass `model_name = "GTRE"` therefore get a different estimator
  than they did, and are warned once per call. Pass `estimator` explicitly to
  silence it. The names `"GTRE_FML"`, `"GTRE_SEQ1"` and `"GTRE_SEQ2"` are
  unchanged and still select the same three routes directly.

  On an **unbalanced** panel `"fiml"` cannot be fitted. Taking the default
  warns and falls back to `"sml"`, because erroring would make `"GTRE"`
  unusable by default on a whole class of data; asking for `"fiml"` explicitly
  errors instead of silently fitting something else.

## New models

* **`psfm(model_name = "PL80_MVTN")` -- Pitt and Lee's (1981) Model III**, the
  multivariate truncated normal panel likelihood from their Appendix 2.
  Inefficiency varies over time *and* is correlated within a firm:
  `u_i = (u_i1,...,u_iT)'` is drawn from a T-variate normal truncated to the
  negative orthant, where the existing `"PL80"` holds inefficiency fixed over
  time.

  Pitt and Lee derived this likelihood and then set it aside, writing that it
  "is difficult to evaluate since the quantities P0 and P(y_i - x_i beta)
  involve T-dimensional numerical integrals", and estimating Model III by
  Zellner SUR instead. Those quantities are multivariate normal orthant
  probabilities; `mnormt::sadmvn()` evaluates one in about 3 ms at T = 6, so a
  likelihood evaluation costs roughly N+1 of them -- about 0.3 s at N = 100,
  and about 12 s for a whole fit at N = 80, T = 4. What was intractable in
  1981 is merely slow now.

  Sigma is parameterized as **equicorrelated**, `sigma_u^2[(1-rho)I + rho 11']`,
  costing two parameters. Unrestricted Sigma costs `T(T+1)/2` -- 21 at T = 6,
  55 at T = 10 -- every one identified only through orthant probabilities. The
  equicorrelated form captures what the general Sigma was for: dependence of a
  firm's inefficiency across periods, with `rho = 0` giving independence over
  time and `rho -> 1` approaching the time-invariant `"PL80"`. Because the form
  is equicorrelated, every matrix quantity is closed form (Sherman-Morrison,
  verified against brute force to 1e-17), so only the orthant probabilities are
  numerical.

  Requires a **balanced** panel with T >= 2; an unbalanced one errors and points
  at `"PL80"`. `data_gen_p()` gains `y_pl_mvtn` and `u_mvtn` columns and a
  `rho_mvtn` argument to test it, generated last so the RNG stream feeding every
  existing column is untouched. Registered in the convergence framework as
  `PL80_MVTN`. See `?PL80_MVTN`.

  Validated before wiring: profiling the likelihood one parameter at a time
  puts the minimum of the negative log-likelihood at the truth for all five
  parameters, and maximizing it recovers `(sigma_v, sigma_u, rho)` =
  (0.32, 0.78, 0.45) against a truth of (0.30, 0.80, 0.50) at N = 300.

* **`npsfm()`, nonparametric stochastic frontier models.** A fifth entry point,
  alongside `sfm()`, `psfm()`, `zsfm()` and `ttsfm()`, for frontiers whose shape
  is estimated by kernel regression rather than assumed linear. Two estimators:

  - `method = "FLW"` -- Fan, Li and Weersink (1996). Fits `E[y|x]`
    nonparametrically, then recovers the scale parameters from the residuals,
    by maximizing their concentrated likelihood in `lambda` for
    `dist = "hn"` and by inverting central moments for `dist = "exp"`,
    `"gamma"` and `"unif"`.
  - `method = "SVKZ"` -- Simar, Van Keilegom and Zelenyuk (2017). Three
    local-linear regressions give `sigma_u(x)` and `sigma_v(x)` pointwise, so
    both variance components vary with the covariates. No optimizer runs.
    Normal-half normal only.
  - `method = "PSZ"` (alias `"KPST"`) -- Park, Simar and Zelenyuk. Local
    maximum likelihood: the frontier and both log variance components get
    local-linear expansions and the kernel-weighted normal-half normal
    likelihood is maximized in those `3(k+1)` parameters, once per observation.
  - `method = "MY"` -- Martins-Filho and Yao. Iterative local likelihood,
    alternating local frontier fits with a global update of `(lambda, sigma)`.
  - `method = "SZ"` -- Simar and Zelenyuk (2011). Passes an existing smooth
    frontier through an output-oriented DEA to impose monotonicity and
    convexity.

  `"PSZ"` and `"MY"` run one numerical optimization per observation (for
  `"MY"`, per observation per iteration), so they are one to two orders of
  magnitude slower than `"FLW"`. Both are seeded from an `"FLW"` fit.

  Ported from Christopher Parmeter's research scripts. Results return as class
  `"npsfareg"` rather than `"sfareg"`: there is no parameter vector with
  standard errors, so `coef()`, `vcov()` and `logLik()` would have nothing to
  return. `fitted()`, `residuals()`, `nobs()`, `print()` and `summary()` are
  provided.

  Kernel regression comes from the **np** package, added to `Suggests` rather
  than `Imports` -- nothing else in `sfa` needs it, and `npsfm()` checks for it
  and stops with an install instruction if it is absent.

  A correction worth recording, because it is easy to repeat: the two
  local-likelihood estimators maximize the *composed-error* likelihood, in
  which the local intercept is the frontier `m(x)` itself. They therefore take
  **no** half-normal mean shift, unlike the least-squares methods, whose first
  stage estimates `E[y|x] = m(x) - E[u]` and does need one. Applying the shift
  to `"PSZ"`/`"MY"` biases the whole frontier up by about `E[u]`; mean absolute
  frontier error at `n = 300` fell from 0.372 to 0.116 (`"PSZ"`) and 0.410 to
  0.070 (`"MY"`) once it was removed.

  Against a simulated nonlinear frontier with `sigma_u = 0.6`, `sigma_v = 0.25`,
  both least-squares estimators converge as `n` grows (6 replications at each size):
  `FLW` recovers `sigma_u` = 0.560, 0.539, 0.595 at `n` = 150, 300, 600, and
  `SVKZ` 0.477, 0.506, 0.559, with mean absolute frontier error falling from
  0.102 to 0.043 and 0.206 to 0.079 respectively. `SVKZ`'s downward bias at
  small `n` is the wrong-skew floor: the share of observations whose local
  third moment has the wrong sign, and whose `sigma_u(x)` is therefore set to
  zero, falls from 21.6% to 0.3% over that range.

## New methods and arguments

* **`sfa_diagnostics()`, `plot()` for `"sfareg"`, and convergence reporting.**
  The numerical hardening was already in place -- staged minimizer, clipping
  constants, analytic gradients where they exist -- but nothing was reported
  back. A fit carried `optim()`'s convergence code, message, evaluation counts
  and Hessian, and `print()`/`summary()` showed none of it, so a fit that
  stopped on the iteration cap printed exactly like a converged one.

  `sfa_diagnostics()` returns the convergence code and what it means, the
  eigenvalue spectrum and condition number of the Hessian, whether it is
  positive definite, which parameters load on its flattest direction, the
  implied parameter correlations, and -- with `keep_objective = TRUE` -- the
  gradient at the reported optimum. `plot()` draws the Hessian spectrum, the
  correlation matrix, a likelihood slice per parameter, and the gradient.
  `print()` and `summary()` now report the convergence code.

  **The code by itself is not diagnostic and is not treated as though it were.**
  Across `NHN`, `NE` and `NTN` at n = 150, 500 and 1500, code 52
  ("ABNORMAL_TERMINATION_IN_LNSRCH") appears routinely alongside a maximum
  relative gradient of ~1e-6 and a positive definite Hessian: the staged
  minimizer had already converged and `L-BFGS-B` could not step away from the
  optimum. The same code on `NTN` at n = 150 came with a relative gradient of
  5e+07 and an indefinite Hessian, a real failure. The verdict therefore
  combines the code with the gradient and the Hessian, and distinguishes
  *benign* from *unverified* (a line-search code with no objective retained, so
  no gradient to settle it) from *failure*. Code 1, the iteration limit, is
  never treated as benign.

  On a single `NNAK` fit the report reproduces what the convergence sweeps
  found only across replications: `mu` and `sigu` correlated at 0.998 -- the
  documented ridge -- with the flattest Hessian direction loading on exactly
  that pair.

  When the Hessian is singular enough that some parameter has no usable
  variance, the correlation report drops those parameters and names them,
  rather than vanishing as a whole -- a diagnostic for ill-conditioning should
  be most informative exactly when conditioning is worst, not least.

* **`sfm(keep_objective = TRUE)`** stores the likelihood on the fitted object so
  the gradient and likelihood slices can be computed after the fact. Off by
  default: a closure carries its enclosing environment, so a fit saved with one
  serializes the estimation data too (about 38 KB to 1.7 MB on a 200-observation
  example). Everything else `sfa_diagnostics()` reports works without it.

## New features

* **Model names are matched without regard to case.** `match.arg()` is case
  sensitive, so `psfm(model_name = "gtre")` used to fail with a list of valid
  names that visibly contained what the user had just typed. All five entry
  points now fold case, for `model_name` and for `npsfm()`'s `method`. No entry
  point has a case collision among its choices -- `sfm()`'s `"THT"` and `"tHN"`
  differ in more than case -- so the canonical spelling is always recoverable.

  Exact matches beat partial ones, which matters because `"GTRE"` is a prefix
  of four other names and must resolve to itself. Genuinely ambiguous partials
  (`"GTRE_S"`, between `GTRE_SEQ1` and `GTRE_SEQ2`) are still rejected rather
  than guessed at, and an unrecognized name now suggests the two closest valid
  choices instead of listing everything.

# sfa 1.1.3

## Breaking change

* **`psfm()`'s optimizer iteration defaults have been raised**, from
  `maxit.bobyqa = 100`, `maxit.psoptim = 10`, `maxit.optim = 10` to
  `5000`, `100` and `1000`. `maxit.nlminb` is now an argument (default `500`);
  it was previously hard-coded at 200 in the `"GTRE_FML"` branch and 500
  elsewhere, and could not be set from the call.

  The old caps were binding rather than merely economical. The
  `"K1990"`/`"K1990modified"` code already carried a note that 100 bobyqa
  evaluations left its seven-parameter fits several log-likelihood units short
  of the optimum purely on the iteration cap, and `"GTRE_FML"` at N = 500,
  T = 10 roughly halves its root-mean-square error against known true values
  once the caps are lifted (0.0080 to 0.0037 and 0.0179 to 0.0073 on two
  draws), for about 1.5 times the run time.

  Existing scripts will get more accurate estimates and slower fits. Pass the
  old values explicitly to restore the previous behaviour.

* **`psfm(model_name = "TFE")` now fits a different estimator.** Through
  version 1.1.2 the name `"TFE"` selected Chen, Schmidt and Wang's (2014)
  *within* maximum-likelihood estimator. It now selects Greene's (2005) *true
  fixed effects* estimator, which is what the name means in the literature.
  The Chen-Schmidt-Wang estimator is unchanged and is now
  `model_name = "TFE_WMLE"`.

  Scripts written against 1.1.2 or earlier that pass `"TFE"` will silently get
  a different estimator, so `psfm()` issues a warning whenever `"TFE"` is used.
  To reproduce earlier results, change the name to `"TFE_WMLE"`.

## New features

* **Corrected ordinary least squares, `sfm(estimator = "cols")`.** The moment
  estimator of Olson, Schmidt and Waldman (1980). OLS is consistent for the
  slopes of a composed-error frontier whatever the one-sided distribution --
  only the intercept is biased, by `E[u]` -- so COLS keeps the OLS slopes,
  inverts the central moments of the OLS residuals for the scale parameters,
  and shifts the intercept up by the implied `E[u]`.

  Implemented for `"NHN"`, `"NE"` and `"NG"`; other models error, because the
  moment inversion is distribution-specific. No optimizer runs and the result
  is deterministic, which makes it a natural robustness check against a
  maximum-likelihood fit that may have settled at a local optimum.

  Wrong-skew samples are reported rather than absorbed: a production frontier
  implies a negative third central moment, and when a sample comes out the
  other way the moment equations have no admissible solution. `sfm()` warns,
  reports `sigu = 0` with the whole residual variance assigned to `sigv`, and
  returns no efficiency predictions -- to be read as *no evidence of
  inefficiency in these data*, not as an estimate of zero.

  Standard errors: the OLS slope standard errors are reported and are valid as
  such. The scale parameters and the corrected intercept carry `NA` by
  default, since neither has a closed-form standard error here and the OLS
  intercept standard error would be wrong (it knows nothing about the sampling
  error of a third-moment estimate). Set `cols_boot` for a nonparametric
  bootstrap covering every parameter, with `rand.cols` to make it
  reproducible.

## New models

* **`sfm(model_name = "tHN")`** -- Student's t--half-normal. Heavy-tailed
  *noise* (`v ~ sigma_v * t_nu`) with a conventional half-normal inefficiency
  term (`u ~ |N(0, sigma_u^2)|`), drawn independently.

  This is **not** `THT`. In `THT` (Tancredi 2002) both components come from one
  shared scale mixture, so both are t with the same degrees of freedom and the
  composed error is a closed-form skew-t. In `tHN` the tails differ, there is no
  closed form, and the density is the convolution
  `f(e) = integral_0^Inf f_v(e+u) f_u(u) du`, evaluated by Gauss-Legendre
  quadrature. `tHN` is therefore the natural parametric comparison for the
  density-power robust estimators (`robust = "mlqe"/"psi"/"mdpd"`), which `THT`
  cannot be, because its inefficiency term is heavy-tailed too. Parameters are
  reported as `(sigv, sigu, nu)` -- the conventional order, not `THT`'s
  inverted one. Returns `exp_u_hat` and `u_hat` by a Bayes rule over the same
  quadrature nodes.

  Two documented properties, both surfaced rather than hidden. **The degrees of
  freedom are weakly identified**: on data simulated from the model at
  `n = 1000` with a true `nu = 5`, the profile log-likelihood moves only about
  0.24 across `nu` from 10 to 100, and peaks near 20. Profile over a grid of
  fixed `nu` rather than reporting one selected value. Because of that flat
  ridge every `tHN` fit runs from several widely separated starts, keeps the
  best, and reports the outcome in `thn_starts`, warning when the starts reach
  different optima. **`sigma_u` can collapse onto zero** on real data, the heavy
  noise tail absorbing the whole one-sided component and leaving mean predicted
  efficiency near one; `sfm()` warns and sets `thn_sigma_u_at_bound` rather than
  bounding `sigma_u` away from zero, because the collapse is a property of the
  model and is the thing a user needs to see.

  The quadrature node count scales with `sigma_u/sigma_v` and is not fixed. A
  fixed 96-node rule is accurate near `lambda = 3` but carries 4% relative
  error at `lambda = 20` and 60% at `lambda = 62` -- and the model does reach
  that region. Note that integrating the density to 1 does not detect this: the
  error redistributes across the support and integrates away, so total mass
  still reads 1.000 while the density is 40% wrong pointwise.

* **`data_gen_cs()` gained `y_pcs_thn`** (with `v_thn` and `u_thn`), the
  matching generator for `tHN`.


* **`psfm(model_name = "TFE")`** -- Greene (2005) true fixed effects. The
  composed-error likelihood with one intercept per individual, estimated as a
  profile likelihood in `(lambda, sigma, beta)` with the firm effects
  concentrated out. Reports the same parameter layout as `"TFE_WMLE"`, plus
  `r_hat_m` (the maximum-likelihood firm effects), `exp_u_hat` and `u_hat`.

  Note that this likelihood always has a supremum on the `sigma_v = 0`
  boundary, because the individual effects are unrestricted. The new argument
  `tfe_lambda_max` (default 100) bounds the search accordingly, and a fit that
  pins at the bound warns. See `?psfm` for the details; this is a property of
  the estimator and is one of the motivations for `"TFE_WMLE"`.

* **`psfm(model_name = "K1990")` and `"K1990modified"`** -- Kumbhakar (1990)
  time-varying inefficiency, `B_it = (1 + exp(bt + ct^2))^-1` and
  `B_it = 1 + d(t - T_i) + e(t - T_i)^2`. These share one likelihood with
  `"PL80"` and `"BC92"`, differing only in `B_it`. `K1990`'s `b` and `c` are
  weakly identified, so the fitted `B_it` path is more interpretable than
  either coefficient on its own.

* **Four new inefficiency distributions in `sfm()`**: `"NU"` (normal-uniform),
  `"NGE"` (normal-generalized exponential), `"NLN"` (normal-lognormal) and
  `"NW"` (normal-Weibull). The last two are estimated by simulated maximum
  likelihood over Halton draws.

## New methods and arguments

* `predict()`, `fitted()` and `residuals()` methods for class `"sfareg"`,
  alongside the existing `coef()`, `vcov()`, `logLik()` and `nobs()`.
  `predict()` accepts `newdata`.

* `psfm()` now accepts an ordinary `data.frame` (or tibble/data.table) as well
  as a `plm::pdata.frame`; the panel index is constructed internally from
  `individual` and the new `time` argument. Previously a plain data frame
  failed with an uninformative `"empty model"` error.

* `psfm(collinear_action =)` controls what happens when the
  *between-individual* design used to build starting values is rank deficient
  -- the situation created by, for example, time dummies, which are estimable
  in a pooled specification but collapse onto the intercept once averaged
  within each unit. `"start_only"` (default) keeps the requested model and
  drops the offending columns from the starting-value regression only;
  `"error"` stops and names them; `"warn_drop"` removes them from the
  estimated model. Previously this surfaced as an opaque
  `solve(crossprod(ZBeta))` LAPACK error inside `plm`.

* `sfm(robust =)` selects a divergence-based robust estimator -- `"mlqe"`,
  `"psi"` or `"mdpd"` -- with sandwich standard errors. Currently implemented
  for `model_name = "NHN"`; other models error rather than silently ignoring
  the argument.

* `sfm()` gained `use.nlminb` and `use.bobyqa` (both `"auto"` by default) and
  `maxit.nlminb`, for control over the optimizer stack described below.

## Estimation and performance

* **`nlminb` now leads the optimizer stack** for the models where it helps,
  ahead of the derivative-free stages, with an analytic gradient supplied for
  `NHN`. Model-by-model defaults are chosen automatically: `NHN`, `NE`, `NTN`
  and `NU` use it, while `NR` and `NGE` (where it degraded the fit) do not.
  Typical cross-sectional fits are several times faster with unchanged
  estimates.

* An `nlminb` stage was added to the `PL80`/`BC92`/`K1990`/`K1990modified`
  branch, worth up to +25 log-likelihood on the seven-parameter models, where
  `psfm()`'s low default `maxit.bobyqa` was stopping short of convergence.
  `BC92` now matches or beats `frontier::sfa()` on parameter, variance and
  efficiency accuracy.

* `PL80` and `BC92` are now estimated by a native maximum-likelihood
  implementation instead of wrapping `frontier::sfa()`. Verified against
  `frontier` (coefficients, log-likelihood and predicted efficiencies) on
  balanced and unbalanced panels and on both production and cost
  specifications before the dependency was removed.

* Efficiency prediction (`exp_u_hat`) is now available for `NE` and `NTN`,
  which previously returned none.

## Bug fixes

* **The vignette still described `"PL80"` and `"BC92"` as wrappers around
  `frontier::sfa()`.** They have been native closed-form maximum-likelihood
  implementations since 1.1.3, the release that dropped **frontier** as a
  dependency -- so for four releases `vignette("intro_to_psfm")` advertised a
  dependency on a competing package that the package had deliberately removed,
  and that appears in neither `Imports` nor `Suggests`. `?psfm` had it right
  throughout ("natively estimated ... verified against `frontier::sfa()`
  before that dependency was removed"); only the vignette was stale.

  Two related corrections in the same file. The `psfm_bootstrap()` section gave
  the wrong reason for excluding `PL80`/`BC92` -- it is that they do not expose
  the `$U`/`$H` efficiency structure the function reads, not that they wrap
  anything -- and its list of supported models omitted `TFE_WMLE` and
  `GTRE_FML`, the latter being what `psfm(model_name = "GTRE")` returns under
  its default estimator. And the model table, which says "eleven" choices,
  now says twenty-one and points at `?psfm` rather than implying the table is
  exhaustive.

* **`psfm_bootstrap()` refused the estimator `psfm()` reaches by default.**
  Since 1.1.4, `psfm(model_name = "GTRE")` defaults to `estimator = "fiml"`
  and returns an object whose `$model_name` is `"GTRE_FML"`.
  `psfm_bootstrap()` checked that name against a list that did not contain it,
  so the natural two-line sequence -- fit a GTRE model, then bootstrap it --
  stopped with `"psfm_bootstrap() does not support model_name = 'GTRE_FML'"`,
  and the error message's own explanation named only the moment-based and
  wrapped models, none of which applied. Reaching the bootstrap at all
  required knowing to pass `estimator = "sml"` to the fit.

  `"GTRE_FML"` is now supported. The data-generating process is the one the
  `"GTRE"` arm already simulated -- same four-component model, different
  estimator -- so only the parameter layout differs: FIML reports the four raw
  scales `(sigr, sigv, sigh, sigu)` after the frontier block rather than
  `"GTRE"`'s `lambda`/`sigma` reparameterization. `$H` and the boundary
  warning come with it.

* **`psfm(OPG_calc = TRUE)` returned `NA` for every OPG and sandwich standard
  error, and wrote a variable into the global environment.** The OPG "meat"
  matrix was stored with a superassignment, `OPG_meat <<- crossprod(score_mat)`,
  on the assumption that the surrounding `tryCatch({...})` introduced a scope to
  escape from. It does not -- `tryCatch()` evaluates its expression in the
  calling frame -- so `<<-` began its search one frame further out, skipped the
  local `OPG_meat <- NULL` binding entirely, and assigned into `globalenv()`.
  The immediately following `solve(OPG_meat)` therefore still saw `NULL` and
  failed, as did the `MASS::ginv()` fallback, so the OPG standard errors were
  always `NA`; the sandwich errors, which reuse the same matrix, were `NA` with
  them. Both failures were reported through the existing handlers as
  `"OPG matrix singular, using pseudoinverse"` and `"OPG matrix is singular"`,
  which pointed at a rank problem in the data rather than at the scoping bug.
  Changed to a plain `<-`. On a fixed-seed `GTRE_Z` fit the parameter estimates
  and Hessian standard errors are bit-identical before and after, the OPG and
  sandwich errors change from `NA` to finite values, the two warnings stop
  firing, and `OPG_meat` no longer appears in the user's workspace.

* **`psfm_bootstrap()` failed on Windows whenever `sfa` was not installed in a
  default library.** The function distributes work over PSOCK cluster workers,
  which start as fresh R sessions holding the *default* library path rather than
  the parent session's. Where the parent had found `sfa` somewhere else -- a
  project library, `renv`/`packrat`, a user-set `R_LIBS_USER`, or the temporary
  `sfa.Rcheck` tree that `R CMD check` installs into -- the workers' `library()`
  call could not see it, and the bootstrap died in
  `parallel:::checkForRemoteErrors()` with `there is no package called 'sfa'`.
  On Unix the workers generally inherit `R_LIBS` from the parent's environment,
  which hid the bug; on Windows they do not. Where the workers instead found a
  *different*, older copy of `sfa` in a default library, they silently ran the
  bootstrap against that version rather than the one the user had loaded. The
  parent's `.libPaths()` is now pushed to the workers before any package is
  loaded, so both sessions resolve every package identically.

* **`stats::dlnorm` was used without being imported.** The rewritten `"NLN"`
  likelihood and its efficiency block call `dlnorm()`, but `NAMESPACE` did not
  import it, so the call resolved only via the search path rather than the
  package namespace. `R CMD check --as-cran` reported it as an undefined global.
  Now imported explicitly.

* **`zsfm()`'s efficiency predictor used a different mixing probability from
  the likelihood it maximised.** `"ZISF"`'s likelihood sets
  `prob = exp(-abs(gamma))`, which makes it exactly symmetric in `gamma`: `+g`
  and `-g` fit identically and the optimizer may return either. The JLMS block
  then used `exp(-gamma)`, so a negative estimate produced a mixing
  "probability" above 1 and silently invalid `post.prob` and `jlms`. This was
  reachable from an ordinary starting value, not a pathology: seeding at the
  negated estimate returns `gamma = -0.3015` with an identical log-likelihood,
  where the old code computed `prob = 1.3519`. Both places now use
  `exp(-abs(gamma))`.

* **`zsfm()`'s two-component mixture is now formed on the log scale.** It built
  `prob*exp(f1) + (1-prob)*exp(f2)` and took `log(f + 1e-10)`. Both terms
  underflow to zero when an observation is unlikely under either regime, and
  the `1e-10` guard then floors that observation's contribution at `-23.03` --
  which does not merely protect the logarithm, it makes the objective *flat*
  across the whole region beyond the floor, exactly where the optimizer needs a
  gradient. A new internal helper, `.log_add2()`, computes
  `log(exp(a) + exp(b))` without leaving the log scale, and `post.prob` is now
  a ratio taken in logs. Fitted coefficients are unchanged to within optimizer
  path noise (worst discrepancy 1.9e-3 over eight seeds, log-likelihoods
  agreeing to 1e-6).

* **`zsfm(logit = TRUE)` now uses `plogis()`** instead of
  `exp(eta)/(1 + exp(eta))`, which overflows to `Inf/Inf = NaN` once the linear
  predictor passes about 710 -- a value the optimizer can reach while
  searching. Identical wherever the old form was finite.

* **`zsfm()`'s efficiency block now branches on `model_name`** rather than on
  `is.na(n_z_vars)`. The likelihood already branched on the model, and the
  parameter layout is a property of the model; keying the predictor off a
  different condition meant the two could disagree, reading `"ZISF"`'s
  parameters under `"ZISF_Z"`'s layout if `n_z_vars` ever arrived as `0`
  rather than `NA`.

  Note left in place, not changed: the `logit = FALSE` branch computes
  `pnorm(eta)/(1 + pnorm(eta))`, which is bounded above by 0.5 and is not the
  probit link. Correcting it would change results for that option, which is a
  modelling decision rather than a cleanup.

* **`sfm(model_name = "NLN")` was integrating a spike.** Its simulated
  likelihood averaged the normal kernel over lognormal draws, but the kernel is
  only `sigma_v` wide in `u` while the lognormal spreads over decades, so
  nearly every draw landed where the kernel is numerically zero and a handful
  carried the whole integral. Measured against a reference verified two ways
  (adaptive quadrature and a 200,000-point Simpson rule, agreeing to 5e-9), the
  simulated log-likelihood at the true parameters was **226.8 units low** at
  n = 3000 under the default draw count -- which is precisely the unexplained
  228-unit gap recorded against this model in the convergence notes. It was
  simulation error, not a defect in the likelihood.

  `sfm()` now substitutes `u = sigma_v*t - e`, turning the integral into a
  standard-normal expectation of the *smooth* lognormal density truncated to
  `u > 0`. The error at the same draw count is then 0.12, and 0.86 at `Nsim =
  50`. Raising `Nsim` was not an alternative: the old error per observation was
  about -0.076 at both n = 1000 and n = 3000 under the `8*sqrt(n)` rule, so the
  total bias grew linearly in n at the same rate as the log-likelihood itself,
  and closing it needed `Nsim` proportional to n -- quadratic work per
  evaluation. `"NW"`, which uses the same machinery but a far lighter-tailed
  inefficiency term, is unchanged.


* **`sfm(model_name = "NR")` was started from a flat guess it could not
  recover from, and was documented as the wrong model.** Two separate
  problems, one in the estimator and one in everything written about it.

  The estimator: `start_cs()` hard-codes `sigma_u = sigma_v = 0.1` for the
  cross-sectional models, and from there `"NR"` converged to a point with a
  *worse* log-likelihood than the true parameter vector in 9 of 14
  replications at n = 4000. It failed in two modes -- a hard collapse to
  `sigma_u = 1e-7` with `sigma_v` inflated to absorb the spread (a ~50
  log-likelihood deficit), and a partial stall at `sigma_u` around 0.85 with
  the intercept ~0.4 too low. `"NR"` is now started by inverting the Rayleigh
  moment equations instead, which reaches the same optimum a truth-seeded run
  finds in all 14. Because the Rayleigh skewness is a constant, the third
  central moment of the residuals identifies `Var(u)` outright. Wrongly skewed
  residuals leave the moment equations with no admissible solution, and the
  old flat start is then used unchanged.

  The documentation: `"NR"` had been described in this package as "an
  alternative closed-form derivation of the same normal/half-normal composed
  error" as `"NHN"`. That is wrong. `"NR"` is normal-**Rayleigh** -- its coded
  density reproduces a numerical normal-Rayleigh convolution to 1e-8 and
  misses the half-normal one by 86%. The two are different families, not
  reparameterizations: the standardized skewness the inefficiency contributes
  is a different constant in each (-0.631 against -0.995), and no
  transformation of a two-scale family moves a standardized moment. The
  likelihood itself was correct throughout and is unchanged.

  `data_gen_cs()` gains `u_r` and `y_pcs_r` to test `"NR"` against its own
  data-generating process; it had previously been tested against `y_pcs`,
  which it cannot fit. The new columns are appended at the end of the
  function, so every existing column is bit-for-bit unchanged. `sigma_u` is on
  the convention `E[u^2] = sigma_u^2`, matching `"NHN"`, so the Rayleigh scale
  is `sigma_u/sqrt(2)`.

* **`sfm(model_name = "NG")` and `"NNAK"` read their frontier coefficients
  from the wrong position in the parameter vector.** The likelihood closure
  slices the coefficients out by a fixed offset -- `x[3:(n_x+2)]` for models
  with two leading scale parameters, `x[4:(n_x+3)]` for three. `NG` and `NNAK`
  carry three (`sigv`, `sigu`, `mu`) but sat in the two-parameter group, so
  the slice took the right *number* of coefficients starting one slot too
  early.

  The consequences were severe and entirely silent. `mu` was used
  simultaneously as the gamma (or Nakagami) shape *and* as the intercept
  coefficient, so it could not move freely -- which is why the shape appeared
  never to leave its starting value. Every remaining slope was shifted one
  place, and the last coefficient never entered the likelihood at all, so it
  simply kept whatever starting value it was given. The efficiency block used
  the correct offset throughout, so the two halves of the model disagreed
  about which number meant what.

  On the package's own test DGP at n = 4000, `NG` returned `sigma_u = 0` and
  stopped **710 log-likelihood units below the true parameter vector**. Across
  15 fits spanning n = 1000 to 5000, none reached the truth's likelihood.
  After the fix, all 15 do, no fit collapses, and mean RMSE against the truth
  falls from 0.60 to 0.27 and declines with n. `NNAK` improves on the same
  fix -- 6 of 7 fits now beat the truth and standard errors are finite, where
  previously the Hessian was singular in every replication -- but it still
  produces occasional failures and is not yet considered repaired.

  The NG density itself was never wrong: it agrees with numerical convolution
  of the normal and gamma densities to 7e-14 across the whole residual range,
  and that check is now a test.

* **`sfm(model_name = "NG")` also started in the wrong place.** `start_cs()`
  hard-codes `sigma_u = sigma_v = 0.1` and the NG start pinned the shape at 1,
  so the search began from `E[u] = 0.1` against a true 1, with the intercept
  at the raw OLS value -- itself `E[u]` below the frontier. `NG` now builds
  candidate starts from the residual moments and sweeps the shape along the
  `E[u] = mu*sigma_u` ridge, which is the direction the data leave weakly
  determined (Ritter and Simar, 1997), polishing the most promising few before
  choosing. The search is reported in `$ng_starts`.

* **`psfm(model_name = "GTRE_FML")` started its search from the wrong
  intercept.** It seeded `beta_0` at the raw panel-regression intercept, while
  `"GTRE"` and `"TRE"` seed theirs at that intercept plus `E[u] + E[h]`. In a
  composed-error model the regression intercept sits below the frontier by
  `(sigma_u + sigma_h) * sqrt(2/pi)` -- 1.12 at the package's own test DGP --
  so the FIML search began a full unit low, in exactly the direction of the
  `sigma_h = 0` boundary optimum where the model collapses to `"TRE"` and the
  intercept absorbs the missing `E[h]`.

  Fits that fell in were not merely imprecise: on one of six test draws the
  reported solution had a *lower* log-likelihood than the true parameter
  vector (-5267.87 against -5267.80), with `sigma_h = 2e-16`, `beta_0 = 0.155`
  against a true 0.5, and `sigma_r` inflated to 0.307 against a true 0.2 --
  a local optimum, not an estimate.

  `"GTRE_FML"` now also builds a second candidate start from the two-step
  moment estimator (the one `"GTRE_SEQ2"` reports), evaluates the likelihood
  at both and begins from the better, as Colombi (2010) and Colombi, Martini
  and Vittadini (2011) recommend for this likelihood. Across the six test
  draws, boundary collapses go from one to none, mean RMSE against the truth
  falls from 0.049 to 0.023, and all six fits now reach a higher likelihood
  than the truth. The chosen start is reported in `start_search`.

* **`sfm(model_name = "THT")` used the wrong likelihood.** The skew-t density
  of Tancredi (2002, eq. 4) has scale `omega = sqrt(sigma_v^2 + sigma_u^2)`,
  but the implementation evaluated the Student-t factor at the *raw* residual
  and omitted the `1/omega` Jacobian, which pins the scale at 1. Because
  `2*f(e)*G(w(e))` is a valid density for any symmetric `f` and odd `w`
  (Azzalini's lemma), the wrong version still integrated to 1 and still
  produced plausible fits rather than an obvious failure -- but `sigma_u` and
  `sigma_v` were then identified only through the skewing term, and the
  degrees of freedom `a` had to absorb the scale mismatch. Fitted `a` and
  `sigma_v` were consequently inconsistent. Fixed; `THT` now reproduces
  `sn::dst()` to machine precision.

* **`sfm(model_name = "THT")` now reports efficiency.** It previously returned
  no efficiency prediction at all. It now returns `exp_u_hat` = E[exp(-u)|e],
  `u_hat` = E[u|e], and `sd_exp_u_hat`, following Tancredi (2002, section 2.2).
  The conditional density in that paper's eq. (7) is a Student-t truncated to
  the non-negative half-line with `df = a + 1`, location `-e*sigma_u^2/omega^2`
  and scale `sqrt((a + e^2/omega^2)*sigma_v^2*sigma_u^2/(omega^2*(a+1)))`,
  which reduces to the Jondrow et al. (1982) normal predictor as `a` grows.
  Note the behaviour this buys: for a large *positive* residual the
  half-normal model drives predicted efficiency to 1 with near-zero
  uncertainty, whereas the skew-t model reads the point as an outlier, so
  efficiency turns back down and `sd_exp_u_hat` widens.

* **`sfm(model_name = "THT")` degrees of freedom are better started and
  bounded.** The starting value was 1 -- the Cauchy case, which has neither a
  mean nor a variance -- and the lower bound was 1e-7. The start is now a
  moment estimate from the excess kurtosis of the OLS residuals
  (`a ~ 4 + 6/kurtosis`, clipped to `[3, 30]`), and the lower bound is 2.05, so
  the search stays where the composed error has both moments.

* **`data_gen_cs()` gained `y_pcs_st`, which is the column `THT` should be
  tested against.** The existing `y_pcs_t` draws its two error components as
  two *independent* `rt()` variates; that shares the degrees of freedom but not
  the mixing variable, so the composed error is not skew-t and `THT` cannot
  recover its own parameters from it. `y_pcs_st` uses the single common
  `Gamma(a/2, a/2)` mixing of Tancredi eq. (5), with `lam_st`, `u_st` and
  `v_st` also returned. `y_pcs_t` is retained unchanged, because renumbering
  the random draws would alter every column generated after it.

* `nobs()` on an `sfm()`, `zsfm()` or `ttsfm()` fit returned `NA` when called
  from inside a function, because the recorded `data` argument was re-evaluated
  in the caller's frame rather than the one the model was fitted in. This
  propagated silently to `BIC()`, which needs the observation count, while
  `AIC()` kept working.

* `logLik()` on the estimators that are not maximum-likelihood
  (`GTRE_SEQ1`, `GTRE_SEQ2`, `SSFE`) returned an unclassed `NA`, which made
  `AIC()` and `BIC()` return `numeric(0)` -- a missing value that disappeared
  instead of propagating. They now return `NA` as documented.

* `psfm()`'s `TFE` and `SSFE` models silently depended on the first two
  columns of `data` being the panel index, because `plm()` was called without
  an explicit `index`. Any data whose first two columns were something else
  produced `"empty model"`.

* Fixed a `checkSymmetricPositiveDefinite()` failure in the `GTRE` models
  caused by asymmetric `dimnames` on an otherwise symmetric covariance matrix.

* The Halton draws used by the simulated-likelihood models were reshaped in
  column-major order, so each observation drew from a narrow, non-equidistributed
  slice of the sequence.

* A singular Hessian now yields `NA` standard errors rather than aborting the
  whole fit.

## Internal changes

* All 76 `stop()` and `warning()` calls in `R/` now pass `call. = FALSE`; 24 of
  them did not, which made the error output inconsistent between older and newer
  code paths.

* The seven `sapply()` calls in `psfm.R` -- six extracting ridge/method
  diagnostics from the GTRE posterior solver, one building the transient
  efficiency vector -- are now `vapply()` with explicit `numeric(1)` and
  `character(1)` templates, so a change in what the solver returns fails loudly
  instead of silently producing a list column.

## Dependencies

* Removed the dependency on **frontier**, along with eight other packages.
  `Imports` went from 25 packages to 15.

* Lowered the R requirement from `R (>= 4.4.0)` to `R (>= 4.0.0)`.

* Added a `testthat` suite covering the model branches, the numerical helpers,
  the S3 methods and the data generators.


# sfa 1.0.4

* Version released on CRAN, 2026-01-21.
