# Fit a model with two associated latent class variables

Asks whether two latent class variables are related, and how. Each is
measured by its own items: `x` with `n_x` classes and `y` with `n_y`
classes, for example types of parenting and types of child behaviour.
The link is a multinomial logistic regression of `y` on `x` (Hagenaars,
1993), and covariates can predict either variable.

## Usage

``` r
fit_joint_classes(
  x_items,
  y_items,
  n_x = 2,
  n_y = 2,
  measurement_x = c("binary", "ordinal", "continuous"),
  measurement_y = c("binary", "ordinal", "continuous"),
  predictors_x = NULL,
  predictors_y = NULL,
  y_effects = "common",
  association = c("free", "none"),
  predictors_items = NULL,
  n_steps = 1,
  step1 = NULL,
  smoothing = 1,
  bayes_constants = NULL,
  n_init = 20,
  random_state = NULL,
  n_cores = .default_n_cores(),
  se = TRUE,
  ...,
  standard_errors = NULL
)
```

## Arguments

- x_items, y_items:

  The items measuring each latent variable, one row per case, the same
  cases in the same order. Missing values are allowed.

- n_x, n_y:

  Number of classes of each variable.

- measurement_x, measurement_y:

  `"binary"` (items coded 0/1), `"ordinal"` (ordered categories coded
  from 0 or from 1) or `"continuous"` (a mean and a variance for each
  item in each class). See "Item types".

- predictors_x, predictors_y:

  A data frame of covariates predicting `x` or `y` class membership, or
  `NULL`.

- y_effects:

  How each covariate in `predictors_y` acts: `"common"` (the default;
  one slope per `y` class), `"by_x"` (a slope per `x` class, so `x`
  moderates the covariate's effect), or a named vector such as
  `c(female = "by_x")`, the unnamed covariates acting in common.

- association:

  `"free"` (the default) estimates the association; `"none"` holds the
  two variables independent given the covariates. See "Testing the
  association".

- predictors_items:

  Direct effects of covariates on items (uniform differential item
  functioning): a named list, item name = a data frame of the covariates
  acting on that item, e.g. `list(a3 = data.frame(female))`. See
  "Covariates on the items".

- n_steps:

  `1` (the default) fits everything at once; `2` fits each variable's
  measurement model first and holds it fixed. See "The two-step
  estimator".

- step1:

  With `n_steps = 2`, a step 1 already fitted, so that several
  structural models share one measurement model: a previous two-step fit
  of the same items, or `list(x = , y = )`, two
  [`fit_mixture()`](https://pdvalencia.github.io/mixtureEM/reference/fit_mixture.md)
  fits. `NULL` (the default) fits step 1.

- smoothing, bayes_constants, n_init, random_state, n_cores, se:

  As in
  [`fit_lta()`](https://pdvalencia.github.io/mixtureEM/reference/fit_lta.md).

- ...:

  Further arguments passed to
  [`fit_lta()`](https://pdvalencia.github.io/mixtureEM/reference/fit_lta.md),
  such as `weights`, and `residual_associations` (see "Residual
  associations").

- standard_errors:

  Old name of `se`; still accepted.

## Value

An object of class `joint_classes` (inheriting from `lta_model`, so
[`lr_test()`](https://pdvalencia.github.io/mixtureEM/reference/lr_test.md)
and the information criteria apply), with `n_x`, `n_y`, `association`
(from
[`joint_coefficients()`](https://pdvalencia.github.io/mixtureEM/reference/joint_coefficients.md)),
`joint` (the `n_x` by `n_y` joint class probabilities) and `conditional`
(P(y \| x), rows summing to one).
[`joint_probabilities()`](https://pdvalencia.github.io/mixtureEM/reference/joint_probabilities.md)
adds standard errors.

## Reading the association

The coefficients are log-odds against the last class of each variable.
The intercept of `y` class j is its log-odds against the last `y` class
among members of the last `x` class. The coefficient of `x` class k is
how much belonging to `x` class k changes that log-odds. The printout
also gives the joint class probabilities and the probability of each `y`
class within each `x` class, which are usually the easier reading.

## Testing the association

`association = "none"` fits the same model with the two variables
independent given the covariates. `lr_test(fit_none, fit_free)` then
asks whether the two class variables are related at all, on \\(K\_{x} -
1)(K\_{y} - 1)\\ degrees of freedom. Without covariates the restricted
model is the two separate latent class analyses. The next test in the
same sequence is whether a covariate acts on `y` differently by `x`
class (`y_effects = "by_x"` against `"common"`). `"by_x"` needs the
association, so `association = "none"` refuses it.

## Item types

A binary side and an ordinal side are fitted together as ordinal items,
which for a two-category item is the same model. A continuous side may
sit beside a continuous, binary or ordinal one, and each side keeps its
own item model. Under the default priors a continuous item's variances
carry the prior described under `bayes_constants` in
[`fit_mixture()`](https://pdvalencia.github.io/mixtureEM/reference/fit_mixture.md),
which keeps a class from collapsing onto a single value of an item.

## Covariates on the items

Each slope in `predictors_items` is one proportional-odds shift of the
item's response, the same in every class; a binary item takes it on the
logit of its second category. Items are named by the column names of
`x_items` and `y_items`, which must then be unique across the two.
Binary and ordinal items only, and the covariate patterns are limited as
in
[`fit_lta()`](https://pdvalencia.github.io/mixtureEM/reference/fit_lta.md).
A covariate with a direct effect on an item should normally also predict
the classes (`predictors_x`, `predictors_y`); with `n_steps = 2` step 1
does this itself.

## The two-step estimator

With `n_steps = 2` (Bakk & Kuha, 2018), step 1 fits each variable's
measurement model on its own, as two separate latent class analyses, and
step 2 holds those item parameters fixed while it estimates the
association and the covariate effects. The classes then mean the same
thing in every structural model you compare, and the standard errors
include step 1's uncertainty. With `predictors_items`, step 1 also
regresses each variable on those covariates, and step 2 holds the item
slopes fixed with the rest of the measurement model.

The fit keeps step 1 as `step1`, which is the restricted model of a test
of every structural parameter at once. Two two-step fits are compared by
[`lr_test()`](https://pdvalencia.github.io/mixtureEM/reference/lr_test.md)
only when they share step 1, so fit them with the same `random_state` or
pass the same `step1`. A previous fit passed as `step1` is reused as it
stands; two
[`fit_mixture()`](https://pdvalencia.github.io/mixtureEM/reference/fit_mixture.md)
fits (each variable's classes regressed on the item-covariates, with the
same item slopes) are continued from.

Step 1 is searched as its two latent class analyses, each with its own
`n_init` random starts, and then continued as one model from their
solution. Arguments passed in `...` (such as `weights`) make it search
as one model instead.

## Residual associations

Two items can share more than their classes explain: the same question
asked of the two variables, or two tasks answered in one interview.
`residual_associations` (passed in `...`) names such pairs by item, and
each pair gets one coefficient, its log odds ratio given the classes,
the same in every pair of classes (a product of the codes for ordinal
items). A pair may sit within one variable or across the two, and comes
in two forms (Hagenaars, 1988):

- `"a with b"` (or `c("a", "b")`): symmetric, one loglinear table for
  the pair. Across the variables, the reported probabilities of `a` then
  depend a little on the `y` class too.

- `"a -> b"`: directed, an `x` item and a `y` item (either way round).
  `a` depends on its own class only and `b`'s logit takes `a` as a
  predictor. Within one variable the two forms are the same model.

Give several pairs as a list; an item in a directed pair cannot be in
another pair. Missing items are summed out, under the assumption that
they are missing at random. The fit is a `joint_assoc` object
([lta_assoc-methods](https://pdvalencia.github.io/mixtureEM/reference/lta_assoc-methods.md))
with `joint`, `conditional`, `associations` and `item_probs`;
[`absolute_fit()`](https://pdvalencia.github.io/mixtureEM/reference/absolute_fit.md)
(complete data),
[`lr_test()`](https://pdvalencia.github.io/mixtureEM/reference/lr_test.md)
and the information criteria apply. It needs binary or ordinal items and
`n_x = n_y`. Not supported with it: covariates of any kind,
`n_steps = 2` and `association = "none"`.

## References

Hagenaars, J. A. (1988). Latent structure models with direct effects
between indicators: Local dependence models. *Sociological Methods &
Research*, 16(3), 379-405.
[doi:10.1177/0049124188016003002](https://doi.org/10.1177/0049124188016003002)

Bakk, Z., & Kuha, J. (2018). Two-step estimation of models between
latent classes and external variables. *Psychometrika*, 83(4), 871-892.
[doi:10.1007/s11336-017-9592-7](https://doi.org/10.1007/s11336-017-9592-7)

Hagenaars, J. A. (1993). *Loglinear Models with Latent Variables*. Sage.

## Examples

``` r
# \donttest{
# Simulated data: two class variables, each measured by four yes/no
# items. Members of x class 1 are mostly in y class 1.
set.seed(1)
n  <- 600
cx <- sample(1:2, n, TRUE)
cy <- ifelse(runif(n) < ifelse(cx == 1, 0.8, 0.2), 1L, 2L)
A  <- sapply(1:4, function(j) rbinom(n, 1, ifelse(cx == 1, 0.85, 0.15)))
S  <- sapply(1:4, function(j) rbinom(n, 1, ifelse(cy == 1, 0.85, 0.15)))
fit <- fit_joint_classes(A, S, n_x = 2, n_y = 2, n_init = 5,
                         random_state = 1)
fit   # the association, then P(x, y) and P(y | x)
#> Two latent class variables: x (2 classes, 4 items), y (2 classes, 4 items)
#> Log-likelihood -2679.818, 19 free parameters, BIC 5481.178
#> 
#> Association: log-odds of y against its last class
#>    y      term   x estimate    se     z        p
#>  Y#1 Intercept        -1.29 0.181 -7.14 9.16e-13
#>  Y#1       X#1 X#1     2.60 0.244 10.67 1.38e-26
#> 
#> Joint class probabilities P(x, y)
#>       Y#1   Y#2
#> X#1 0.405 0.109
#> X#2 0.105 0.381
#> 
#> Conditional probabilities P(y | x)
#>       Y#1   Y#2
#> X#1 0.787 0.213
#> X#2 0.216 0.784

# Are the two class variables related at all? Remove the link and test.
fit0 <- fit_joint_classes(A, S, n_x = 2, n_y = 2, association = "none",
                          n_init = 5, random_state = 1)
lr_test(fit0, fit)
#> 
#> Likelihood-ratio test for nested models
#> ---------------------------------------------------------
#>   Restricted : LL =   -2753.0291   parameters = 18
#>   Full       : LL =   -2679.8180   parameters = 19
#>   -2 x diff  : 146.4222   df = 1   p = < 1e-16
#>   The restriction is rejected: the full model fits significantly better.
#> 
# }
```
