# Can the Data Pin Down Every Parameter?

A latent class model can converge, and print estimates and standard
errors, even when the data cannot tell some of its parameter values
apart: several different sets of values give every possible response
pattern exactly the same probability. The classic example is three
classes on four binary items, which leaves one degree of freedom and is
still not identified (Goodman, 1974). With the default prior
(`bayes_constants` in
[`fit_mixture()`](https://pdvalencia.github.io/mixtureEM/reference/fit_mixture.md))
such a fit looks normal, because the prior picks one of the equally good
answers.

[`fit_mixture()`](https://pdvalencia.github.io/mixtureEM/reference/fit_mixture.md)
checks every categorical latent class model it fits for this and warns
when it finds it, naming the items and classes involved. Nothing is
printed when the model is identified. The result is stored on the fit as
`$identification`.

## Details

A model is locally identified when the response-pattern probabilities
change in every direction of the parameter space: when their Jacobian
has full rank (Goodman, 1974). In a direction where they do not change,
every case's contribution to the log-likelihood is flat, so the
cross-product of the case scores has a zero eigenvalue there, exactly
and at any sample size. The check computes that cross-product at the
solution, scaled to unit diagonal, and reports a direction whose
eigenvalue is below 1e-9 of the largest. A parameter that is only weakly
identified, from a small sample or a small class, gives an eigenvalue
that is small but many orders of magnitude above that, and is not
reported: its standard error already says how imprecise it is.

Probabilities at 0 or 1, and classes with almost no cases, also make the
likelihood flat, for a different reason that has its own message, so a
direction carried by those is not reported here. A model with more
parameters than response-pattern cells, and one with two copies of the
same class, get their own warnings instead.

[`fit_lta()`](https://pdvalencia.github.io/mixtureEM/reference/fit_lta.md)
models are checked the same way, with the initial-status and transition
probabilities included, except those with covariates on the initial
status, the transitions or the items: there a covariate that separates
its groups perfectly makes the likelihood flat in a way the check cannot
tell apart from a model the data do not identify. Models with a random
intercept are not checked either. A mixture over chains (`n_classes = 2`
or more) observed at too few occasions is a common case the check does
catch: with two statuses and three occasions the eight possible status
paths (seven free probabilities) cannot identify the eleven class,
initial and transition parameters of two classes.

What to do: fit fewer classes, add items, or hold parameters equal with
`constraints` in
[`fit_mixture()`](https://pdvalencia.github.io/mixtureEM/reference/fit_mixture.md).
The usual fit indices of a non-identified model are still valid for
comparing class counts; its parameter estimates and standard errors are
not interpretable along the named directions.

`$identification` is a list with `identified` (logical), `smallest` (the
smallest relative eigenvalue), and when not identified `n_directions`
and `parameters`: the rows of
[`measurement_estimates()`](https://pdvalencia.github.io/mixtureEM/reference/measurement_estimates.md)
that load on the unidentified directions (`parameter`, `item`, `class`)
with their `share` of the loading.

## References

Goodman, L. A. (1974). Exploratory latent structure analysis using both
identifiable and unidentifiable models. *Biometrika*, *61*(2), 215-231.
[doi:10.1093/biomet/61.2.215](https://doi.org/10.1093/biomet/61.2.215)

## Examples

``` r
set.seed(1)
X <- matrix(rbinom(2000, 1, 0.5), 500)
fit <- suppressWarnings(fit_mixture(X, n_classes = 3,
                                    measurement = "binary", n_init = 5))
fit$identification$identified
#> [1] FALSE
```
