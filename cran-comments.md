## Submission

An update to `sfa`, from CRAN's current 1.2.0 to 1.3.0. There are **no reverse
dependencies on CRAN**, so no other package is affected.

### What the release is

1.3.0 adds estimators and fixes defects in released code. Most of those defects
returned a wrong or irreproducible result without an error or a warning, and
several fixes change estimates. `NEWS.md` groups them so that a user can see
what to re-run:

* **Breaking changes** (eight items). For example, `ttsfm()` now reports its
  scales on their natural scale under their own names, and `Method` accepts
  only `"L-BFGS-B"`, because other methods dropped the bounds that keep the
  scales positive.
* **Changes that alter results.** Among them: `copsfm(inefdec = FALSE)` maximised
  the density of `v - u` instead of `v + u`; `sfm(estimator = "cols")` returned
  cost-frontier slopes with the wrong sign; a transformed response such as
  `log(y) ~ ...` was fitted untransformed; `"NW"` and `"NLN"` are now fitted by
  quadrature instead of simulation; and several fits that stopped short of a
  maximum, or whose result depended on the platform, now reach it.
  Efficiency scores were checked against the exact posterior implied by each
  model's own likelihood, at the fit's own parameters, across every fitter and
  predictor; the ones that disagreed (most in the panel random-effects family)
  now agree to numerical precision.
* **New features**, including `sfm(estimator = "acols")` and `"cmle"`,
  `skewness_decomp()`, the `"NGB2"` and `"NB"` specifications, noise
  distributions for `copsfm()`, sandwich and clustered covariances from
  `vcov()`, heteroskedastic noise (`vhet`) in `ttsfm()`, `zsfm()` and
  `psfm("FD")`, and variance determinants written as named arguments as well
  as pipe segments.
* **Bug fixes** to standard errors, efficiency prediction, failures on valid
  input, and messages.

### Dependency changes since 1.2.0

`pracma`, `MASS` and `tmvtnorm` are no longer used. `tmvtnorm` is replaced by
`mvtnorm`, on which it was built; `tmvtnorm::ptmvnorm()` over an orthant is
exactly `mvtnorm::pmvnorm()`, and the efficiency scores are bitwise identical.
The one output that changes is a simulated column of `data_gen_p()`
(`y_pl_mvtn`) for a given seed, which `NEWS.md` lists as a breaking change.
`erfinv()` and `ginv()` are internal copies of the same computation, verified
bitwise identical.

`gsl` and `pbapply` move from `Imports` to `Suggests`, so installing from
source no longer needs the GNU Scientific Library. `gsl` supplied only the
parabolic cylinder function for `"NG"`/`"NNAK"`, which is now computed in R
and agrees with it to about 1e-10; the tests keep `gsl` as an independent
reference. `pbapply` provided only an optional progress bar, already guarded by
`requireNamespace()`.

`lpSolve` leaves `Suggests` and `DEA` enters it. `npsfm(method = "SZ")` now
runs its DEA step through `DEA::dea()`, which the maintainer of this package
also maintains. The code path is guarded by `requireNamespace()`, and the two
implementations agreed to 6e-12 across every returns-to-scale setting before
the swap.

`torch` joins `Suggests`, used only by `psfm(sim_backend = "torch")` and guarded
by `requireNamespace()`. Without it every fit is unchanged.

`randtoolbox` now needs version 1.31.1 or later, the first whose `halton()` has
the `start` argument this package uses.

## R CMD check results

One command, run once, on the tarball being submitted:

```
R CMD check --as-cran sfa_1.3.0.tar.gz
```

with `NOT_CRAN=true` set, R 4.5.2 on macOS (aarch64), on a tarball built
**with** the vignette. Result: **0 errors | 0 warnings | 1 note**, the note
being a property of the check machine rather than of the package:

1. `checking HTML version of manual ... NOTE`: HTML Tidy on this machine is
   not recent enough and package `V8` is unavailable, so the HTML-validation
   and math-rendering sub-checks are skipped rather than failed.

**A note on the command, because it changes the result.** `--as-cran` already
runs the `\donttest{}` examples, as a separate `checking examples with
--run-donttest` stage. Passing `--run-donttest` explicitly *in addition* folds
them into `checking examples` instead, which then exceeds the 5-second
guideline and raises a second note. That note is an artefact of the redundant
flag, measured on an earlier build of 1.3.0; the command above is the one reported.

## Check time

`checking tests ... [110m/56m] OK` (8,585 expectations, 0 failures) under `NOT_CRAN=true`, which runs the Monte Carlo
and bootstrap validations that CRAN skips. Under CRAN's own conditions the
stage is much shorter, because the tests that need a statistically meaningful
sample size are behind `skip_on_cran()`. The warnings in that run are
deliberate diagnostics exercised by the tests that exist to fire them
(boundary reports, wrong-skew reports, rename notices), together with warnings
raised by `plm` and by `optim()`'s numerical Hessian. None accompanies a failed
expectation.

`checking examples ... [14s/14s] OK` and `checking examples with --run-donttest ... [261s/262s] OK`.

## Test environments

* local: R 4.5.2, macOS (aarch64)
* GitHub Actions: ubuntu-latest (release, devel, oldrel-1), macos-latest,
  windows-latest
* Ubuntu 24.04: R 4.3.3, and R 4.0.0, the oldest version the package supports
* win-builder (R-devel and R-release)

win-builder reports 1 NOTE, `CRAN incoming feasibility`: possibly misspelled
words in DESCRIPTION. They are the surnames of the cited authors (Aigner,
Lovell, Meeusen, Broeck, Colombi, Kumbhakar, Vittadini, Amsler, Prokhorov) and
"heteroskedasticity", all spelled correctly.

## Notes for the reviewer

* Examples are wrapped in `\donttest{}` where they fit models by simulated
  maximum likelihood over Halton draws, by quadrature, or by kernel regression
  with bandwidth cross-validation, and so exceed five seconds. They are checked
  with `--run-donttest` before submission, as above.

* Tests needing a statistically meaningful sample size are behind
  `skip_on_cran()`. A few tests whose fits take minutes to an hour (the
  `"TTHN"` and `"KTS"` models, a large `"ZISF"` fit, and the latent-class
  bootstrap) are skipped unless `SFA_TEST_SLOW` is set.

* Every example using `PSopt = TRUE` passes `rand.psoptim` or follows a seeded
  call to `data_gen_cs()` or `data_gen_p()`. The particle-swarm
  stage draws from the session RNG, so without a seed the printed results
  change between builds.

* `model_name = "KSS"` requires a balanced panel, which is what the estimator
  is defined on. It stops with a message naming `"CSS"` and `"LS"` as the
  unbalanced-panel alternatives rather than silently fitting something else.
