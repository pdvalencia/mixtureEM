# Constructor for structured multivariate-normal emissions

Sets up the emission state for a growth mixture model: each class
follows its own polynomial trajectory in the growth-factor means, and
cases vary about their class's trajectory through random effects with a
class-specific or class-common covariance.

## Usage

``` r
structured_normal_model(
  n_components,
  design,
  random_effects = "intercept_slope",
  psi = "equal",
  residual = "occasion",
  residual_equal = TRUE,
  growth_covariates = NULL,
  growth_covariates_equal = TRUE,
  psi_fixed = NULL,
  theta_pairs = NULL,
  theta_cov_equal = NULL,
  theta_prior = FALSE,
  theta_prior_resid = FALSE,
  ties = NULL,
  prior_s2 = NULL,
  prior_scale = 1,
  group_padded = FALSE,
  factor_spec = NULL,
  sog_spec = NULL,
  ...
)
```

## Arguments

- n_components:

  Integer. The number of latent classes to estimate.

- design:

  Numeric matrix with one row per occasion and one column per growth
  coefficient, as built by the polynomial in the time scores.

- random_effects:

  Which growth factors vary within a class: `"none"`, `"intercept"`,
  `"intercept_slope"`, or `"all"`; or the columns of `design` that do,
  as integers.

- psi:

  Whether the growth-factor covariance is held `"equal"` across classes,
  has class-specific `"variances"` with the covariances held equal, or
  is estimated `"free"`ly in each.

- residual:

  Whether residual variances are `"occasion"`-specific or `"constant"`
  across occasions.

- residual_equal:

  Logical. Hold the residual variances equal across classes.

- growth_covariates:

  Optional numeric matrix of case-level covariates, one row per case and
  one column per covariate, regressing the growth factors on external
  variables. Must be row-aligned with the outcome matrix the emission is
  fitted to, and complete.

- growth_covariates_equal:

  Logical. Hold those regressions equal across classes.

- psi_fixed:

  Optional list of one matrix per class, the size of \\\Psi\\, holding
  the values fixed in that class and `NA` where the element is
  estimated. Built by
  [`fit_gmm()`](https://pdvalencia.github.io/mixtureEM/reference/fit_gmm.md)
  from its `fix` argument.

- theta_pairs:

  Optional two-column integer matrix, one row per pair of columns of the
  outcome whose residuals covary, each pair once. The residual
  covariance is then \\\Theta\\ with those cells free, shared by the
  classes or not as `residual_equal` says. Built by
  [`fit_gmm()`](https://pdvalencia.github.io/mixtureEM/reference/fit_gmm.md)
  from its `residual_covariances` argument.

- theta_cov_equal:

  Logical or `NULL`. Hold the free residual covariances equal across
  classes; `NULL` follows `residual_equal`. Set apart from it by
  [`fit_mixture()`](https://pdvalencia.github.io/mixtureEM/reference/fit_mixture.md)'s
  `covariances_equal`.

- theta_prior:

  Logical. Put the variance prior on each class's covariance matrix,
  centred on each column's own variance (see Details of
  [`fit_mixture()`](https://pdvalencia.github.io/mixtureEM/reference/fit_mixture.md)'s
  `residual_covariances`). Set by
  [`fit_mixture()`](https://pdvalencia.github.io/mixtureEM/reference/fit_mixture.md)
  for a latent profile model with residual covariances and by
  [`fit_gmm()`](https://pdvalencia.github.io/mixtureEM/reference/fit_gmm.md)
  for one outcome.

- theta_prior_resid:

  Logical. Put the variance prior on the residual variances alone,
  centred on the pooled variance of every observed score, usually with
  `prior_scale` one over the number of occasions.

- ties, prior_s2, prior_scale:

  Set by
  [`fit_mixture()`](https://pdvalencia.github.io/mixtureEM/reference/fit_mixture.md)
  for a multiple-group latent profile model with residual covariances,
  fitted on the group-padded data: `ties` holds label matrices (the
  shapes of the class means, variances and free covariances) whose equal
  labels are held equal; `prior_s2` the items' variances the covariance
  prior is centred on; `prior_scale` the share of the prior each group
  carries.

- group_padded:

  Logical, or the number of indicators in each group's block of columns.
  Set by
  [`fit_mixture()`](https://pdvalencia.github.io/mixtureEM/reference/fit_mixture.md)
  on that group-padded data: the covariance update takes one Newton step
  per EM iteration instead of solving it, and, given the number of
  indicators, takes each group's moments from that group's own cases
  only.

- factor_spec:

  Set by
  [`fit_mixture()`](https://pdvalencia.github.io/mixtureEM/reference/fit_mixture.md)
  for a factor mixture (its `factors` argument): `lambda_free`, an
  indicators-by-factors logical matrix of the loadings estimated (the
  design's factor columns hold the fixed ones), and `intercepts_equal`.

- sog_spec:

  Set by
  [`fit_gmm()`](https://pdvalencia.github.io/mixtureEM/reference/fit_gmm.md)
  for a second-order growth model (its `second_order` argument): the
  first-order loadings, intercepts and second-order loadings, fixed and
  estimated, and how the shared growth factors' covariance is held
  across classes.

- ...:

  Additional arguments, ignored.

## Value

A list object of class `c("structured_normal", "emission")`.
