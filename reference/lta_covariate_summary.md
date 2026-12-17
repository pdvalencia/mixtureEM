# Covariate Effects in a Latent Transition Model

Prints how the covariates of a
[`fit_lta()`](https://pdvalencia.github.io/mixtureEM/reference/fit_lta.md)
model shift who starts in which status and, where fitted, who moves
where. Each coefficient is a multinomial logit against a reference
status, named at the top of the printout, and `exp(coefficient)` is the
odds ratio: how much a one-unit change in the covariate multiplies the
odds of that status rather than the reference.

## Usage

``` r
lta_covariate_summary(object, digits = 3)
```

## Arguments

- object:

  A model fitted by
  [`fit_lta()`](https://pdvalencia.github.io/mixtureEM/reference/fit_lta.md)
  with covariates or a group.

- digits:

  Number of digits to print.

## Value

`object`, invisibly.

## Details

Under `transition_effects = "common"`, each transition table lists the
origin-status terms (`from:k`), which give each origin row its own
intercept, then the covariate slopes, which every origin shares. Under
`"by_origin"` a separate table is printed for each origin status. Mixing
the two is laid out as in
[`fit_lta()`](https://pdvalencia.github.io/mixtureEM/reference/fit_lta.md)'s
"Covariates on the transitions".

A transition the fit expects almost no case to make (under 0.01 cases in
total) has no finite logit, and the coefficients that depend on it print
`NA` for their standard error, z and p. Under `"common"` the shared
slopes are still estimated; under `"by_origin"` the whole row of that
origin is marked.

## Examples

``` r
# Does household poverty change which status a child starts in?
d <- ecls_reading[1:500, ]
fit <- fit_lta(d[, -1], n_statuses = 3, times = 4, measurement = "binary",
               predictors_initial = d["poverty"],
               n_init = 5, random_state = 1)
lta_covariate_summary(fit)
#> 
#> =========================================================
#>    LATENT TRANSITION MODEL - COVARIATE EFFECTS (logits)
#> =========================================================
#> Reference status: 3. Coefficients are contrasts against it;
#> exp(coefficient) is an odds ratio.
#> 
#> PREDICTING LATENT STATUS AT THE FIRST OCCASION
#>    Status      Term Estimate    SE     z        p    OR
#>  Status 1 Intercept   -3.632 0.430 -8.45  < 1e-16 0.026
#>  Status 1   poverty   -2.322 2.490 -0.93  0.35099 0.098
#>  Status 2 Intercept   -0.944 0.137 -6.88 6.19e-12 0.389
#>  Status 2   poverty   -2.095 0.670 -3.13  0.00176 0.123
#> 
#> =========================================================
```
