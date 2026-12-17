# Fit a Mixture Regression Model on Long Data

Finds latent classes of people who differ in how predictors relate to an
outcome: "for whom does the treatment work?", "which groups age along
different curves?". Each person can contribute any number of rows
(repeated measures, one row per period at risk, measurements at each
person's own ages), and each row can carry its own predictor values.
Several outcomes can be modelled at once on the same rows, each with its
own family.

## Usage

``` r
fit_mixture_regression(
  data,
  outcomes,
  n_classes = 2,
  id = NULL,
  predictors = NULL,
  weights = NULL,
  n_init = 20,
  max_iter = 1000,
  random_state = NULL,
  bayes_constants = NULL,
  n_cores = .default_n_cores(),
  ...
)
```

## Arguments

- data:

  A data frame in long format: one row per person and occasion.

- outcomes:

  A named list, one entry per outcome column; see Details.

- n_classes:

  Number of latent classes. Default `2`.

- id:

  Name of the column identifying people. `NULL` means one row per
  person.

- predictors:

  Optional one-sided formula, or character vector of column names, of
  person-level predictors of class membership.

- weights:

  Optional name of a column of case weights (constant within a person).

- n_init:

  Number of random starts. Default `20`.

- max_iter:

  Maximum EM iterations per start. Default `1000`.

- random_state:

  Seed for the random starts; `NULL` (the default) draws from the
  session's random number state.

- bayes_constants:

  Prior strengths; see Details and
  [`fit_mixture()`](https://pdvalencia.github.io/mixtureEM/reference/fit_mixture.md).

- n_cores:

  Number of processes to spread the random starts over. Default `1`, or
  `options(mixtureEM.n_cores = )` where set.

- ...:

  Further arguments passed to
  [`fit_mixture()`](https://pdvalencia.github.io/mixtureEM/reference/fit_mixture.md)
  (for example `weight_type`, `strata`, `cluster`).

## Value

A fitted model of class `c("mixture_regression", "mixture_model")`.
[`measurement_estimates()`](https://pdvalencia.github.io/mixtureEM/reference/measurement_estimates.md)
gives every coefficient with its standard error;
[`class_sizes()`](https://pdvalencia.github.io/mixtureEM/reference/class_sizes.md),
[`class_assignments()`](https://pdvalencia.github.io/mixtureEM/reference/class_assignments.md),
[`add_outcome()`](https://pdvalencia.github.io/mixtureEM/reference/add_outcome.md)
and
[`add_covariates()`](https://pdvalencia.github.io/mixtureEM/reference/add_covariates.md)
work as on any mixture model fit, with one row per person.
[`predict.mixture_regression()`](https://pdvalencia.github.io/mixtureEM/reference/predict.mixture_regression.md)
classifies new people or gives each class's predicted outcome on new
rows, and
[`plot.mixture_regression()`](https://pdvalencia.github.io/mixtureEM/reference/plot.mixture_regression.md)
draws each class's curve.

## Details

**The model.** Every person belongs to one of `n_classes` unobserved
classes. Within class \\k\\, each outcome follows a generalised linear
model whose linear predictor is \$\$\eta\_{k} = x\_{b}^\top \beta\_{k} +
x\_{s}^\top \gamma,\$\$ where \\x_b\\ are the terms of `by_class` (their
coefficients differ between classes) and \\x_s\\ the terms of `shared`
(one coefficient for everyone). Given the class, a person's rows and
outcomes are independent, so all the dependence between a person's rows
is carried by the class (DeSarbo & Cron, 1988; Wedel & DeSarbo, 1995).
Class membership can depend on person-level `predictors` through a
multinomial logistic regression.

**Specifying an outcome.** `outcomes` is a named list with one entry per
outcome column of `data`. Each entry is a list with

- `family`: `"gaussian"` (continuous), `"binomial"` (0/1), `"poisson"`
  or `"negbin"` (counts; the negative binomial lets the variance exceed
  the mean), `"nominal"` (unordered categories; each category's log-odds
  against the first has its own coefficients), `"ordinal"` (ordered
  categories, cumulative logit: \\P(y \le j) =
  \mathrm{logit}^{-1}(\tau_j - \eta)\\, one slope per term and \\J - 1\\
  thresholds) or `"ordinal_adjacent"` (ordered categories,
  adjacent-category logit: \\\log P(y = j + 1) / P(y = j) = \alpha_j +
  (s\_{j+1} - s_j)\eta\\, with \\s_j\\ the category scores, see
  `scores`). For the two ordinal families the intercept becomes the
  thresholds (or steps), class specific when it is in `by_class`;

- `by_class`: a one-sided formula of the terms whose effects differ
  between classes. It includes a class-specific intercept unless written
  `~ 0 + ...`. Default `~ 1`: the classes differ in level only;

- `shared`: a one-sided formula of the terms whose effect is the same in
  every class (default none);

- `variance` (gaussian only): `"by_class"` (default), one residual
  variance per class, or `"shared"`;

- `dispersion` (negbin only): `"by_class"` (default) or `"shared"`, the
  overdispersion \\\alpha\\ in \\\mathrm{Var}(y) = \mu + \alpha\mu^2\\;

- `scores` (`"ordinal_adjacent"` only): `"codes"` (default) steps each
  effect by the distance between the category codes, so on codes 1, 2,
  3, 5, 8 an effect moves the odds of 8 against 5 three times as much as
  those of 2 against 1; `"position"` steps it by one between
  neighbouring categories whatever their codes. The two agree on codes
  1, 2, ..., J (and on a factor, whose categories are stepped by their
  codes only when every label is a number).

Formula terms are ordinary R model terms, so `I(age^2)`, factors and
`splines::bs(age, df = 4)` work as they do in
[`stats::glm()`](https://rdrr.io/r/stats/glm.html).

## Splines

A B-spline in age, `splines::bs(age, ...)`, lets each class follow a
smooth curve of any shape. `bs(age, df = 4)` places its inner knots
(where the pieces of the curve join) at quantiles of `age`;
`bs(age, knots = equal_knots(age, 1))` places them at equal distances
between the youngest and the oldest age observed, the outer knots. The
printout states every spline's degree and knots, and the knots are kept
with the fit, so [`predict()`](https://rdrr.io/r/stats/predict.html) on
new data and [`plot()`](https://rdrr.io/r/graphics/plot.default.html)
use the same curve.

## Two common recipes

A discrete-time survival model with latent classes (Muthén & Masyn,
2005) is a `"binomial"` outcome on person-period rows: one row per
period a person is at risk, the event indicator 0 until the period it
happens (1), and no rows after it. Growth at individually varying ages
is a `by_class` formula in age on rows that carry each person's own age.

## Missing data

A missing outcome value drops that value only; the person's other rows
and outcomes stay. Rows with a missing predictor are dropped, and people
with no observed outcome value at all are dropped, each with a count in
a message. Class `predictors` and `weights` must be the same on all of a
person's rows.

## Priors

As in
[`fit_mixture()`](https://pdvalencia.github.io/mixtureEM/reference/fit_mixture.md),
the default estimates are penalised by weak priors that keep a class
from collapsing onto a single value (`bayes_constants`): a residual
variance is kept away from zero (`variances`), a class-specific
probability or rate is shrunk slightly towards the pooled one
(`categorical` for binary and categorical outcomes, `poisson` for
counts), and class sizes away from zero (`latent`).
`bayes_constants = list(latent = 0, categorical = 0, poisson = 0, variances = 0)`
gives plain maximum likelihood.

## References

DeSarbo, W. S., & Cron, W. L. (1988). A maximum likelihood methodology
for clusterwise linear regression. *Journal of Classification*, *5*,
249-282. [doi:10.1007/BF01897167](https://doi.org/10.1007/BF01897167)

Muthén, B., & Masyn, K. (2005). Discrete-time survival mixture analysis.
*Journal of Educational and Behavioral Statistics*, *30*(1), 27-58.
[doi:10.3102/10769986030001027](https://doi.org/10.3102/10769986030001027)

Wedel, M., & DeSarbo, W. S. (1995). A mixture likelihood approach for
generalized linear models. *Journal of Classification*, *12*, 21-55.
[doi:10.1007/BF01202266](https://doi.org/10.1007/BF01202266)

## Examples

``` r
set.seed(1)
n <- 300
d <- data.frame(id = rep(1:n, each = 4), age = rep(0:3, n))
cl <- rep(sample(1:2, n, TRUE), each = 4)
d$y <- c(0, 2)[cl] + c(0.2, -0.5)[cl] * d$age + rnorm(nrow(d), 0, 0.7)
fit <- fit_mixture_regression(
  d, id = "id", n_classes = 2, n_init = 5,
  outcomes = list(y = list(family = "gaussian", by_class = ~ age)))
fit
#> Mixture regression: 2 classes, 300 people, 1200 rows
#> Outcomes: y (gaussian)
#> Log-likelihood -1504.254, 7 parameters, BIC 3048.43
#> Class sizes: 0.514 0.486 
#> 
#> y (gaussian):
#>                   class 1 class 2
#> (Intercept)        1.9893 -0.0483
#> age               -0.5080  0.2348
#> residual variance  0.4935  0.5868
#> 
#> Standard errors: measurement_estimates(fit).
measurement_estimates(fit)
#>           parameter           item class    estimate         se           z
#> 1       coefficient y: (Intercept)     1  1.98925863 0.05643691  35.2474730
#> 2       coefficient y: (Intercept)     2 -0.04828882 0.06077407  -0.7945629
#> 3       coefficient         y: age     1 -0.50795145 0.02847246 -17.8400942
#> 4       coefficient         y: age     2  0.23484217 0.03346338   7.0178853
#> 5 residual_variance              y     1  0.49352036 0.02741276  18.0033094
#> 6 residual_variance              y     2  0.58678258 0.03176515  18.4725254
#> 7       class_logit     log(p1/p2)     1  0.05785534 0.12834190   0.4507908
#>         p_value
#> 1 3.750840e-272
#> 2  4.268678e-01
#> 3  3.451135e-71
#> 4  2.252513e-12
#> 5  1.835180e-72
#> 6  3.436266e-76
#> 7  6.521404e-01
```
