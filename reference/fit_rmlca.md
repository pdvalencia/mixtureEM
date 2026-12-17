# Repeated-Measures Latent Class Analysis

Finds groups of people who follow the same path over time, when the same
indicators are measured at several occasions. Each person belongs to one
latent class for the whole study, so a class describes a *trajectory*: a
pattern of answers that spans the occasions rather than a snapshot at
one of them. This is the repeated-measures latent class analysis (RMLCA)
of Collins and Lanza (2010, sec. 7.2); with `measurement = "continuous"`
it is the longitudinal latent profile analysis of Wang and Wang (2020,
sec. 6.3.1).

Use it when people are expected to stay on one path. When they can move
between states from one occasion to the next, use
[`fit_lta()`](https://pdvalencia.github.io/mixtureEM/reference/fit_lta.md)
instead.

## Usage

``` r
fit_rmlca(
  indicators,
  n_classes = 2,
  times = NULL,
  measurement,
  measurement_invariance = c("none", "full", "partial"),
  invariant_items = NULL,
  invariant_classes = NULL,
  invariant_params = NULL,
  constraints = NULL,
  layout = c("time_major", "item_major"),
  id = NULL,
  time = NULL,
  items = NULL,
  item_names = NULL,
  time_labels = NULL,
  predictors = NULL,
  ...
)
```

## Arguments

- indicators:

  The repeated indicators: a wide matrix or data frame with one column
  per item and occasion (see `layout`), a three-dimensional array (cases
  by items by occasions), or a long data frame with `id` and `time`.

- n_classes:

  Number of latent classes.

- times:

  Number of occasions. Required for wide input; read from the data
  otherwise.

- measurement:

  Measurement model for one occasion's items: `"binary"`,
  `"categorical"`, `"continuous"`, or a named list for a mixed block,
  mapping each type to one occasion's items by position or name
  (`list(binary = 1:3, continuous = 4:5)`), in the order the items come
  within each occasion.

- measurement_invariance:

  Whether the item parameters are held equal across occasions: `"none"`
  (the default) estimates them at every occasion, `"full"` holds every
  item equal, and `"partial"` holds the items in `invariant_items`, the
  classes in `invariant_classes`, or the cells in `constraints`. See
  "Holding items equal across occasions".

- invariant_items:

  Items (indices or names) held equal across occasions, with
  `measurement_invariance = "partial"`.

- invariant_classes:

  Classes (by number) whose item parameters are held equal across
  occasions, with `measurement_invariance = "partial"`. With
  `invariant_items` too, only those items are tied for those classes.

- invariant_params:

  For continuous items with `invariant_classes`, which parameters are
  tied: `c("means", "covariances")` (the default) or `"means"` alone.

- constraints:

  A table of ties across occasions that differ by class or by occasion,
  such as class 1 equal at occasions 1 and 2 but free at occasion 3. See
  "Holding items equal across occasions".

- layout:

  For wide input, whether the columns run `"time_major"` (all items at
  occasion 1, then all at occasion 2, ...) or `"item_major"` (all
  occasions of item 1, then of item 2, ...).

- id, time:

  For long input, the case and occasion identifiers, as column names or
  vectors.

- items:

  For long input, the columns to treat as indicators.

- item_names, time_labels:

  Optional display labels.

- predictors:

  Optional predictors of class membership. A grouping variable (Collins
  and Lanza, sec. 7.2.1) goes here: when measurement is the same in
  every group, a multiple-group model and a model with the group as a
  dummy predictor are the same model (their sec. 6.10.2).

- ...:

  Further arguments passed to
  [`fit_mixture()`](https://pdvalencia.github.io/mixtureEM/reference/fit_mixture.md),
  such as `outcome`, `n_init`, `random_state`, `weights`, `strata` or
  `cluster`. Also `residual_associations` and `residual_covariances`;
  see "Residual associations and covariances".

## Value

An object of class `c("rmlca", "mixture_model")`, so every function that
reads a
[`fit_mixture()`](https://pdvalencia.github.io/mixtureEM/reference/fit_mixture.md)
fit reads this one. It also carries `$longitudinal`: the item and
occasion labels, the invariance specification and which occasions each
case is missing.

## How the model works

The model is an ordinary latent class model on all the items at all the
occasions together, \$\$P(y_i) = \sum_k \gamma_k \prod_t \prod_j
\rho\_{jtk}(y\_{ijt}),\$\$ where \\\gamma_k\\ is the size of class \\k\\
and \\\rho\_{jtk}\\ the response probabilities (or means) of item \\j\\
at occasion \\t\\ in that class. Everything the package offers for a
latent class model therefore applies unchanged: model selection, the
bootstrap likelihood-ratio test, predictors of class membership, distal
outcomes, survey designs and full-information estimation with missing
occasions.

## Holding items equal across occasions

Holding the item parameters equal across occasions makes a class mean
the same thing at every occasion and cuts the number of parameters
sharply. Leaving them free (the default) lets an item behave differently
over time, which is usually the point here: the classes are patterns of
change, and forcing every item to behave the same at every occasion can
erase the differences being modelled. The two models are nested, so
[`lr_test()`](https://pdvalencia.github.io/mixtureEM/reference/lr_test.md)
tests the restriction.

Between the two, `"partial"` ties only some items (`invariant_items`),
only some classes (`invariant_classes`), or both. A class that means the
same thing at every occasion can then sit beside one whose answers
drift. Because the tie names classes by number, classes are sorted by
size only within the tied set and within the free set, never across
them. Tying every class is the same model as `"full"`.

`constraints` covers ties that are not the same for every class or every
occasion. It is a data frame with columns `block` (the occasion, by
number or label), `item`, `class` and `label`, and optionally
`parameter` (`"mean"`, `"variance"` or `"both"` for continuous items).
Rows that share a label hold that item's parameters for that class equal
across the occasions they name. Use it with
`measurement_invariance = "partial"` and without `invariant_items`,
`invariant_classes` or `invariant_params`.

## Residual associations and covariances

`residual_associations` links categorical items beyond what the class
explains, as in
[`fit_lta()`](https://pdvalencia.github.io/mixtureEM/reference/fit_lta.md):
`"u4 with u5"` links two items at every occasion, `"u1 with u1"` links
an item with itself at adjacent occasions, and `"across_time"` does that
for every item. The fit returns an `"lta_assoc"` object
([lta_assoc-methods](https://pdvalencia.github.io/mixtureEM/reference/lta_assoc-methods.md)).
Of the extra arguments it takes only `n_init`, `random_state`,
`max_iter`, `bayes_constants`, `order_by_size` and `n_cores`, and one
categorical type (`"binary"`, `"categorical"` or `"ordinal"`). Not
supported with it: `predictors`, `weights`, `constraints` and
class-specific ties.

`residual_covariances` frees within-class covariances between continuous
items at every occasion, as in
[`fit_lta()`](https://pdvalencia.github.io/mixtureEM/reference/fit_lta.md).
`covariances_equal = TRUE` shares each covariance by the classes; the
default gives each class its own. Every item is then held equal across
occasions or none is. Not supported with it: `predictors`, `weights`,
`strata`, `cluster`, `constraints`, class-specific ties and
`variances_equal`.

## References

Collins, L. M., & Lanza, S. T. (2010). *Latent Class and Latent
Transition Analysis: With Applications in the Social, Behavioral, and
Health Sciences*. Wiley (chapters 6-7).

## See also

[`fit_lta()`](https://pdvalencia.github.io/mixtureEM/reference/fit_lta.md)
for a model in which class membership may change between occasions, and
[`lr_test()`](https://pdvalencia.github.io/mixtureEM/reference/lr_test.md)
for testing invariance.

## Examples

``` r
# Five reading skills (mastered or not) at four occasions. A class is a
# path a child follows through all four. 300 children keep it quick.
items <- ecls_reading[1:300, -1]   # column 1 is `poverty`, not an item
fit <- fit_rmlca(items, n_classes = 3, times = 4, measurement = "binary",
                 n_init = 3, random_state = 1)
fit
#> 
#> =========================================================
#>         REPEATED-MEASURES LATENT CLASS MODEL
#> =========================================================
#> Items x Occasions  : 5 x 4
#> Item parameters    : binary, estimated separately at each occasion
#> =========================================================
#>                   LATENT MIXTURE MODEL                   
#> =========================================================
#> Classes Estimated  : 3
#> Estimation Method  : 1-step
#> Converged          : TRUE (in 33 iterations)
#> Observations       : 300 (complete)
#> ---------------------------------------------------------
#>   Log-Likelihood : -1712.80
#>   Parameters     : 62
#>   AIC            : 3549.60
#>   BIC            : 3779.23
#>   SABIC          : 3582.61
#>   Rel. Entropy   : 0.8800
#>   Best solution  : found by 3 of 3 starts
#> ---------------------------------------------------------
#> Class Weights (Sizes):
#>   Class 1: 53.51%
#>   Class 2: 29.09%
#>   Class 3: 17.40%
#> =========================================================
#> Type summary(model) for structural parameters or measurement_summary(model) for item parameters.

# Do the items behave the same at every occasion? Hold them equal and
# test. Children learn between occasions, so the restriction is rejected.
fit_eq <- fit_rmlca(items, n_classes = 3, times = 4,
                    measurement = "binary",
                    measurement_invariance = "full",
                    n_init = 3, random_state = 1)
lr_test(fit_eq, fit)
#> 
#> Likelihood-ratio test for nested models
#> ---------------------------------------------------------
#>   Restricted : LL =   -2882.5569   parameters = 17
#>   Full       : LL =   -1712.7999   parameters = 62
#>   -2 x diff  : 2339.5140   df = 45   p = < 1e-16
#>   The restriction is rejected: the full model fits significantly better.
#> 
```
