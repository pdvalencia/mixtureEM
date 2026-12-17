# Missing data, and how many cases each step used

Every printout of a fitted model says how many cases it analysed and
what happened to the ones with missing values, in short lines such as

    Cases Removed      : 2 (no observed indicator)
    Observations       : 600 (40 incomplete, FIML)
    Step 3 n           : 510 of 600 (90 no outcome)

This page explains the words in those lines.
[`summary()`](https://rdrr.io/r/base/summary.html) repeats them as
`Step 1 n` and `Step 3 n`, and
[`report_methods()`](https://pdvalencia.github.io/mixtureEM/reference/report_methods.md)
turns them into sentences for a paper's method section. The counts are
stored on the fit (`missing_data` and `step3_counts`), so they never
have to be re-derived.

## Details

**The two samples of a stepwise fit.** Step 1 (the measurement model)
and the structural step (step 3, or step 2 of the two-step method) can
use different cases, because each has its own variables. Step 1 needs at
least one observed indicator; the structural step needs what its own
model reads (the class predictors, an outcome's covariates, the
outcome). A paper should report both numbers, and the printout gives
both.

**Words in the lines.**

- no observed indicator:

  The case answered none of the indicators, so it says nothing about the
  classes. It is removed before estimation (`Cases Removed`). Its rows
  of any predictor or outcome are dropped with it.

- complete:

  No value is missing among the variables that step reads.

- incomplete, FIML:

  The case has at least one missing value and is kept: the likelihood
  uses the values it has and skips the missing ones. This is
  full-information maximum likelihood. It gives unbiased estimates when
  the chance of a value being missing depends only on things that were
  observed (missing at random, MAR). For a growth or transition model a
  missed occasion counts here, and so does a case missing a class
  predictor under `missing_predictors = "fiml"` in
  [`add_covariates()`](https://pdvalencia.github.io/mixtureEM/reference/add_covariates.md)
  (see its "Missing predictors" section),
  [`add_outcome()`](https://pdvalencia.github.io/mixtureEM/reference/add_outcome.md)
  with `predictors`, or
  [`fit_mixture()`](https://pdvalencia.github.io/mixtureEM/reference/fit_mixture.md).

- listwise:

  The case is missing a class predictor or a covariate of an outcome,
  and is left out of the model that reads that variable
  (`missing_predictors = "listwise"`, the default). In a stepwise fit it
  stays in step 1; in a one-step fit it is left out of the whole model.

- mean-filled:

  The missing predictor was completed at its mean under
  `missing_predictors = "mean"`, and the case kept.

- no outcome:

  The distal outcome is missing. Such a case has nothing to tell the
  outcome's estimates, so it does not count towards them. The BCH step
  3, the uncorrected step 3 and the two-step method leave it out of the
  structural step.

- no outcome, kept:

  The maximum-likelihood (ML) step 3 keeps the case all the same: its
  classification still informs the class sizes, which that step
  re-estimates. This is why an ML step 3 can report more cases than have
  the outcome, and why its printout shows the step-3 class sizes beside
  step 1's.

**Two lines for a joint model.** When
[`add_outcome()`](https://pdvalencia.github.io/mixtureEM/reference/add_outcome.md)
is given predictors too, the structural step holds a class-membership
model and one model per outcome. Each gets its own line
(`Step 3 n, class`, `Step 3 n, outcome`), because a case missing only
the outcome still counts for the predictors.

**Long lines.** A line keeps to the printout's width; when the reasons
are long, the "of N" part is left out, as N is on the `Observations`
line just above.

## See also

[`add_covariates()`](https://pdvalencia.github.io/mixtureEM/reference/add_covariates.md),
[`add_outcome()`](https://pdvalencia.github.io/mixtureEM/reference/add_outcome.md),
[`fit_mixture()`](https://pdvalencia.github.io/mixtureEM/reference/fit_mixture.md),
[`fit_lta()`](https://pdvalencia.github.io/mixtureEM/reference/fit_lta.md),
[`report_methods()`](https://pdvalencia.github.io/mixtureEM/reference/report_methods.md)
