# Fit a Latent Mixture Model (LCA / LPA)

The estimation engine behind
[`fit_mixture()`](https://pdvalencia.github.io/mixtureEM/reference/fit_mixture.md):
fits a latent class (LCA) or latent profile (LPA) model by EM,
optionally with a structural model (covariates or a distal outcome) in
one, two or three steps. Most analyses should call
[`fit_mixture()`](https://pdvalencia.github.io/mixtureEM/reference/fit_mixture.md),
which takes the same models in plainer terms and checks its arguments.
Use this function when a script names the structural model by type
(`structural`) and passes its variables as one matrix (`Y`).

## Usage

``` r
fit_mixture_internal(
  X,
  Y = NULL,
  n_components = 2,
  measurement = "binary",
  structural = NULL,
  n_steps = 1,
  correction = "none",
  assignment = c("proportional", "modal"),
  n_init = 20,
  max_iter = 1000,
  random_state = NULL,
  order_by_size = TRUE,
  weights = NULL,
  weight_type = c("sampling", "frequency"),
  strata = NULL,
  cluster = NULL,
  refine = TRUE,
  bayes_constants = NULL,
  warm_start = NULL,
  dif = NULL,
  se = c("corrected", "robust", "hessian"),
  n_cores = .default_n_cores(),
  missing_predictors = c("listwise", "mean", "fiml"),
  constraints = NULL,
  prior_centre = NULL,
  step1_group = NULL,
  ...
)
```

## Arguments

- X:

  Matrix or data frame of the items: one row per case, one column per
  item.

- Y:

  Optional matrix or data frame of the structural model's variables
  (covariates or outcome). Needed when `structural` is given.

- n_components:

  Number of classes (or profiles). Default `2`.

- measurement:

  Type of the items, a string or a named list; default `"binary"`. See
  "Measurement types" below.

- structural:

  Type of structural model: `"covariate"`, `"distal_regression"`,
  `"distal_pooled"`, `"distal_continuous"` or
  `"distal_continuous_regression"`. `NULL` (default) fits the
  measurement model only.

- n_steps:

  `1` (default) estimates everything together; `2` is the two-step
  estimator of Bakk and Kuha (2018), the measurement model held at its
  step-1 estimate; `3` is the bias-corrected three-step.

- correction:

  Bias correction for the three-step: `"none"` (default), `"BCH"` or
  `"ML"`. Ignored unless `n_steps = 3`.

- assignment:

  How step 1's classes enter the three-step correction: `"proportional"`
  (default) by their posterior probabilities, `"modal"` by each case's
  most likely class. Ignored unless `n_steps = 3`.

- n_init:

  Number of random starts; the one with the highest log-likelihood is
  kept. Default `20`.

- max_iter:

  Maximum EM iterations per start. Default `1000`.

- random_state:

  Optional seed, for a reproducible search.

- order_by_size:

  Logical: number the classes from largest to smallest (default `TRUE`).

- weights:

  Optional case weights, one per row of `X`.

- weight_type:

  `"sampling"` (default; rescaled to sum to the number of cases) or
  `"frequency"` (counts of identical cases, which set the sample size).

- strata, cluster:

  Optional stratum and cluster identifiers of a complex survey design.

- refine:

  Logical: after EM, run a quasi-Newton pass to finish the climb
  (default `TRUE`). Where it does not apply it is skipped, and EM runs
  to a tighter stopping rule instead; see "How many starts" in
  [`fit_mixture()`](https://pdvalencia.github.io/mixtureEM/reference/fit_mixture.md).

- bayes_constants:

  Optional list of prior strengths (`latent`, `categorical`, `poisson`,
  `variances`), each `1` by default. See "Priors" in
  [`fit_mixture()`](https://pdvalencia.github.io/mixtureEM/reference/fit_mixture.md).

- warm_start:

  Optional function of `(model_state, X, Y)` returning one extra
  starting point for EM, or `NULL` to skip it. `NULL` (default) uses
  only the random starts.

- dif:

  Optional direct covariate effects on binary items, as
  [`fit_mixture()`](https://pdvalencia.github.io/mixtureEM/reference/fit_mixture.md)
  builds them from `predictors_items`: a list of `Z` (the covariates),
  `free` (items by covariates, which slopes exist) and `by_class` (which
  items' slopes differ by class). One-step fits only.

- se:

  Standard errors of a covariate model fitted in three steps:
  `"corrected"` (default) adds step 1's uncertainty to the step-3
  sandwich (Bakk et al., 2014), `"robust"` keeps the sandwich alone,
  `"hessian"` inverts the step-3 information alone. See
  [covariate_se](https://pdvalencia.github.io/mixtureEM/reference/covariate_se.md).
  Ignored otherwise.

- n_cores:

  Number of processes to spread the random starts over: `1`, or
  `options(mixtureEM.n_cores = )` where set.

- missing_predictors:

  What to do with a case missing a covariate: `"listwise"` (default),
  `"mean"` or `"fiml"`, as in
  [`fit_mixture()`](https://pdvalencia.github.io/mixtureEM/reference/fit_mixture.md).

- constraints:

  Optional data frame of fixed values and equalities on the item
  parameters, as in
  [`fit_mixture()`](https://pdvalencia.github.io/mixtureEM/reference/fit_mixture.md).

- prior_centre:

  Used by multiple-group fits: the data and weights the measurement
  prior is centred on, and the share of its strength this fit carries.
  Leave `NULL`.

- step1_group:

  Used by multiple-group fits in steps: the names of the group's columns
  in `Y`, on which step 1 regresses the classes before step 3 corrects
  with one classification table per group. Leave `NULL`.

- ...:

  Passed on to the measurement or structural model (e.g. `max_val` for
  categorical items).

## Value

An object of class `mixture_model`, a list with:

- `n_components` Number of latent classes.

- `weights` Numeric vector of estimated class proportions.

- `mm` Fitted measurement model state object.

- `sm` Fitted structural model state object, or `NULL`.

- `metrics` Named list: `ll` (log-likelihood), `aic`, `bic`, `sabic`,
  `n_params`, and `entropy` (relative entropy, 0-1 scale).

- `log_resp` Matrix of log posterior class probabilities (n x K). Use
  `exp(fit$log_resp)` to obtain posterior probabilities.

- `converged` Logical. Whether the EM algorithm converged.

- `n_iter` Integer. Number of EM iterations run.

- `step1_metrics` Named list of Step-1 fit indices (only when
  `n_steps = 3`).

## Measurement types

`measurement` accepts `"binary"` (or `"bernoulli"`), `"categorical"` (or
`"multinoulli"`), `"continuous"` (or `"gaussian_diag"`), `"gaussian"`
(or `"gaussian_unit"`), `"count"` (or `"poisson"`), `"zip"`
(zero-inflated Poisson: per class and item, a rate for the cases at risk
and a probability of a structural zero) and `"negbin"` (negative
binomial, NB2: per class and item, a mean; per item, an overdispersion
alpha shared by the classes, variance = mean + alpha mean^2). A named
list gives a mixed model with several types, as in
[`fit_mixture()`](https://pdvalencia.github.io/mixtureEM/reference/fit_mixture.md).

Missing values need nothing switched on. An item with `NA` is estimated
by full-information maximum likelihood, which assumes the values are
missing at random; complete items use the complete-data estimator, and
in a mixed model each block is handled from its own columns. Cases
missing every item carry no information about class membership, so they
are dropped before estimation and reported by
[`print()`](https://rdrr.io/r/base/print.html) and in
`$missing_data$n_empty_rows`. The `"*_nan"` spellings (e.g.
`"binary_nan"`) are still accepted and force the missing-data estimator.

## Examples

``` r
# A binary latent class model with 3 classes and 5 random starts
set.seed(1)
X <- matrix(rbinom(500, 1, 0.5), nrow = 100)
fit <- fit_mixture_internal(X, n_components = 3, measurement = "binary",
                            n_init = 5)
fit
#> =========================================================
#>                   LATENT MIXTURE MODEL                   
#> =========================================================
#> Classes Estimated  : 3
#> Estimation Method  : 1-step
#> Converged          : TRUE (in 208 iterations)
#> Observations       : 100 (complete)
#> ---------------------------------------------------------
#>   Log-Likelihood : -337.02
#>   Parameters     : 17
#>   AIC            : 708.04
#>   BIC            : 752.33
#>   SABIC          : 698.64
#>   Rel. Entropy   : 0.4579
#>   Best solution  : found by 5 of 5 starts
#> ---------------------------------------------------------
#> Class Weights (Sizes):
#>   Class 1: 47.49%
#>   Class 2: 29.86%
#>   Class 3: 22.65%
#> =========================================================
#> Type summary(model) for structural parameters or measurement_summary(model) for item parameters.
measurement_summary(fit)
#> =========================================================
#>              MEASUREMENT MODEL PARAMETERS                
#> =========================================================
#> 
#> CATEGORICAL PROBABILITIES
#> Indicator            | Overall | Class 1 | Class 2 | Class 3
#> ------------------------------------------------------------ 
#> Item_1               |   0.480 |   0.345 |   0.724 |   0.441
#> Item_2               |   0.540 |   0.737 |   0.462 |   0.229
#> Item_3               |   0.380 |   0.266 |   0.829 |   0.027
#> Item_4               |   0.430 |   0.635 |   0.367 |   0.083
#> Item_5               |   0.470 |   0.473 |   0.367 |   0.599
#> =========================================================

# A latent profile model (2 profiles)
X_cont <- matrix(rnorm(300), nrow = 100)
fit_lpa <- fit_mixture_internal(X_cont, n_components = 2,
                                measurement = "continuous")

# Three steps with a covariate and the ML correction
Z <- matrix(rnorm(100), nrow = 100)
fit_cov <- fit_mixture_internal(X, Y = Z, n_components = 2,
                                measurement = "binary",
                                structural = "covariate", n_steps = 3,
                                correction = "ML", n_init = 5)
summary(fit_cov)
#> =========================================================
#>              STRUCTURAL MODEL SUMMARY                    
#> =========================================================
#>   Best solution  : found by 5 of 5 starts
#> Step 1 n           : 100 (complete)
#> Step 3 n           : 100 (complete)
#> (What these counts mean: ?missing_data)
#> 
#> CATEGORICAL LATENT VARIABLE REGRESSION (CLASS PREDICTORS)
#> Reference Class: 1
#> Standard errors: Bakk-Oberski-Vermunt corrected (robust step 3, hessian step 1)
#> ---------------------------------------------------------
#>                               OR         [95% CI]         P-Value
#> 
#> Class 2 ON
#>   Intercept                0.725  [    0.068,     7.782]     0.791
#>   V1                       0.780  [    0.303,     2.010]     0.607
#> =========================================================
```
