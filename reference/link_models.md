# Link separately fitted mixture models by the three-step

Relates the latent classes of two or more mixture models fitted on the
same cases – for example a latent class analysis of early attitudes and
a growth mixture model of later achievement – with the bias-adjusted
three-step estimator. Each fitted model is step 1. Step 2 assigns every
case to its most likely class under each model and tabulates how often
that assignment misses the true class. Step 3 fits a multinomial
logistic regression of each occasion's latent class on the previous
occasion's, holding those error tables fixed, so the classification
error does not attenuate the association (Vermunt, 2010; Bakk, Tekle &
Vermunt, 2013; Asparouhov & Muthén, 2014).

## Usage

``` r
link_models(
  models,
  predictors_initial = NULL,
  predictors_transition = NULL,
  correction = c("ML", "none"),
  weights = NULL,
  n_init = 10,
  random_state = NULL,
  se = c("corrected", "hessian"),
  association = c("free", "none"),
  weight_type = NULL,
  strata = NULL,
  cluster = NULL,
  standard_errors = NULL
)
```

## Arguments

- models:

  A list of two or more fitted models (from
  [`fit_mixture()`](https://pdvalencia.github.io/mixtureEM/reference/fit_mixture.md),
  [`fit_gmm()`](https://pdvalencia.github.io/mixtureEM/reference/fit_gmm.md)
  or similar), in occasion order, each fitted on the same cases in the
  same row order. Names, if given, label the occasions.

- predictors_initial, predictors_transition:

  Optional covariates for the first occasion's class and for the later
  occasions' classes: a numeric vector, matrix or data frame with one
  row per case.

- correction:

  `"ML"` (default) holds the classification error fixed in step 3;
  `"none"` treats the assigned classes as the true ones, the naive
  classify-analyse baseline.

- weights:

  Optional case weights: frequency counts unless
  `weight_type = "sampling"` or a survey design is given.

- n_init:

  Number of starting points for step 3; the first is all coefficients
  zero, the rest random.

- random_state:

  Optional seed for the random starts.

- se:

  `"corrected"` (the default) includes each model's own estimation
  uncertainty in the standard errors; `"hessian"` treats the
  classification-error tables as known; `FALSE` skips the standard
  errors. See "Standard errors".

- association:

  `"free"` (default) regresses each later class on the previous one;
  `"none"` leaves that out, the model of no relation.

- weight_type:

  `"frequency"` or `"sampling"`. Default: the models' own type when the
  weights are taken from them, `"sampling"` when `strata` or `cluster`
  is given, `"frequency"` otherwise. Sampling weights are rescaled to
  sum to the number of cases.

- strata, cluster:

  Optional survey design, one value per case: the stratum and the
  primary sampling unit.

- standard_errors:

  Old way to skip the standard errors (`standard_errors = FALSE` is
  `se = FALSE`); still accepted.

## Value

An object of class `linked_model`. The parts most readers use:

- `initial`, the class proportions at the first occasion, and
  `transitions`, one matrix per pair of occasions (rows the earlier
  model's classes, columns the later one's), averaged over cases;

- the coefficients and their covariance matrix, the step-3
  log-likelihood (`loglik`), the number of parameters and BIC;

- `posterior`, each occasion's class probabilities given the assigned
  classes; the classification-error tables (rows the assigned class,
  columns the true class); the modal assignments; and `predictors`, the
  covariates as step 3 read them.

With a covariate in both `predictors_initial` and
`predictors_transition`,
[`mediation_effects()`](https://pdvalencia.github.io/mixtureEM/reference/mediation_effects.md)`(link, exposure = )`
splits its effect on the second model's classes into the part carried by
the first model's classes and the rest.

## Details

The models may differ in family and in number of classes. Occasion 1's
class is regressed on `predictors_initial`; each later occasion's class
on the previous occasion's class and on `predictors_transition`, with
one slope per destination class shared by every origin class. The last
class is the reference throughout.

**Are the two classifications related at all?** Fit the link twice, with
`association = "free"` and `"none"`, and compare them with
[`lr_test()`](https://pdvalencia.github.io/mixtureEM/reference/lr_test.md):
`lr_test(none, free)`. The `"none"` model keeps every occasion's class
sizes (and covariate effects) but lets no class depend on the previous
one.

**Survey data.** Pass `strata` and `cluster` (and sampling `weights`),
or fit every model with the same design and leave them out: the link
then takes the design from the models. Under a design, or with sampling
weights, the standard errors are a sandwich that sums each case's
contribution within its cluster, and
[`lr_test()`](https://pdvalencia.github.io/mixtureEM/reference/lr_test.md)
applies the scaling correction a weighted likelihood needs.

**New cases.**
[predict()](https://pdvalencia.github.io/mixtureEM/reference/predict.linked_model.md)
classifies new cases under every model and then by the link;
[`report_methods()`](https://pdvalencia.github.io/mixtureEM/reference/report_methods.md)
writes the methods paragraph.

## Standard errors

By default (`se = "corrected"`) the standard errors include the
uncertainty of each model's own estimates, carried through its
classification-error table (Bakk, Oberski & Vermunt, 2014). The models
were fitted separately, so each one's uncertainty enters on its own. Two
kinds of model cannot be corrected this way: a family whose estimates
the correction cannot reach (see
[covariate_se](https://pdvalencia.github.io/mixtureEM/reference/covariate_se.md)
for the families it covers), and a model with a structural part of its
own (its own covariates or outcome). With either in the list, the
standard errors fall back to `se = "hessian"`, with a warning. With
`correction = "none"` there is no error table, and `se` only switches
the standard errors on or off.

## References

Vermunt, J. K. (2010). Latent class modeling with covariates: Two
improved three-step approaches. *Political Analysis*, 18(4), 450-469.

Bakk, Z., Oberski, D. L., & Vermunt, J. K. (2014). Relating latent class
assignments to external variables: Standard errors for correct
inference. *Political Analysis*, 22(4), 520-540.

Bakk, Z., Tekle, F. B., & Vermunt, J. K. (2013). Estimating the
association between latent class membership and external variables using
bias-adjusted three-step approaches. *Sociological Methodology*, 43(1),
272-311.

Asparouhov, T., & Muthén, B. (2014). Auxiliary variables in mixture
modeling: Three-step approaches using Mplus. *Structural Equation
Modeling*, 21(3), 329-341.

Nylund-Gibson, K., Grimm, R., Quirk, M., & Furlong, M. (2014). A latent
transition mixture model using the three-step specification. *Structural
Equation Modeling*, 21(3), 439-454.

## Examples

``` r
# \donttest{
set.seed(1)
n  <- 400
s1 <- sample(1:3, n, replace = TRUE)
s2 <- ifelse(runif(n) < c(0.8, 0.5, 0.2)[s1], 1, 2)
X1 <- sapply(1:5, function(j) rbinom(n, 1, c(0.9, 0.5, 0.1)[s1]))
X2 <- sapply(1:4, function(j) rnorm(n, c(0, 3)[s2]))
a <- fit_mixture(X1, n_classes = 3, measurement = "binary", n_init = 5)
b <- fit_mixture(X2, n_classes = 2, measurement = "continuous", n_init = 5)
link <- link_models(list(early = a, late = b))
link
#> Three-step link of 2 mixture models (early, late); classes 3 -> 2
#> Cases: 400, the same in every model
#> Log-likelihood -677.560, 5 parameters, BIC 1385.077
#> 
#>                              Estimate    SE
#> early Class 1 ~ (Intercept)     0.230 0.475
#> early Class 2 ~ (Intercept)     0.056 0.667
#> late Class 1 ~ (Intercept)     -1.389 0.474
#> late Class 1 ~ early Class 1    2.519 0.500
#> late Class 1 ~ early Class 2    1.371 0.571
#> 
#> Transition probabilities (averaged over cases):
#> early -> late 
#>               late Class 1 late Class 2
#> early Class 1        0.756        0.244
#> early Class 2        0.495        0.505
#> early Class 3        0.200        0.800
#> 
#> Standard errors: Bakk-Oberski-Vermunt corrected: step 3's inverse observed information plus each model's step-1 uncertainty 
# Are the two classifications related?
none <- link_models(list(early = a, late = b), association = "none")
lr_test(none, link)
#> 
#> Likelihood-ratio test for nested models
#> ---------------------------------------------------------
#>   Restricted : LL =    -709.8984   parameters = 3
#>   Full       : LL =    -677.5600   parameters = 5
#>   -2 x diff  : 64.6767   df = 2   p = 9.029e-15
#>   The restriction is rejected: the full model fits significantly better.
#> 
# }
```
