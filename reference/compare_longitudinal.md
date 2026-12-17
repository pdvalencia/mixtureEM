# Compare Longitudinal Mixture Models Across a Range of Class Counts

How many classes (or statuses) do repeated measures hold?
`compare_longitudinal()` fits the same longitudinal model once for each
count in `k_range` and prints one table of fit indices, one row per
count. It is
[`compare_mixtures()`](https://pdvalencia.github.io/mixtureEM/reference/compare_mixtures.md)
for latent transition analysis (`"lta"`), repeated-measures latent class
analysis (`"rmlca"`) and the growth models (`"gmm"`, `"lcga"`). Lower
AIC, BIC and SABIC are better; entropy summarises how cleanly cases are
classified.

## Usage

``` r
compare_longitudinal(
  indicators,
  k_range = NULL,
  model = c("lta", "rmlca", "gmm", "lcga"),
  times = NULL,
  verbose = TRUE,
  vlmr = c("none", "standard", "robust", "both"),
  alongside = NULL,
  blrt = FALSE,
  blrt_reps = 100,
  blrt_control = list(),
  ...
)
```

## Arguments

- indicators:

  The repeated indicators, in any format accepted by
  [`fit_rmlca()`](https://pdvalencia.github.io/mixtureEM/reference/fit_rmlca.md);
  for `model = "gmm"` or `"lcga"`, the single repeated outcome, in any
  format accepted by
  [`fit_gmm()`](https://pdvalencia.github.io/mixtureEM/reference/fit_gmm.md).

- k_range:

  Integer vector of class or status counts to fit. Defaults to `1:4` for
  the growth models and `2:4` for the others. For `model = "lta"` it can
  also be a list of per-occasion counts; see "Choosing the number of
  statuses in an LTA".

- model:

  `"lta"` (default), `"rmlca"`, `"gmm"` or `"lcga"`.

- times:

  Number of occasions; required for wide input.

- verbose:

  Print progress.

- vlmr:

  Add the Vuong-Lo-Mendell-Rubin test of K - 1 against K to each row:
  `"none"` (the default), `"standard"`, `"robust"` or `"both"`. Not for
  `model = "lta"`. See "Tests of K - 1 against K".

- alongside:

  Optional fitted models to show beside the table without ranking them,
  such as a gaussian LCGA next to a sweep of Poisson ones; one fit or a
  named list. See
  [`compare_mixtures()`](https://pdvalencia.github.io/mixtureEM/reference/compare_mixtures.md):
  they print in a block of their own, take no part in the best-model
  choice, and the block says why when they assume a different
  within-class distribution.

- blrt:

  `TRUE` adds the bootstrap likelihood-ratio test of K - 1 against K on
  each row, for the growth models. Default `FALSE`, because it is slow;
  see "Tests of K - 1 against K".

- blrt_reps:

  Number of bootstrap draws per pair (see
  [`blrt()`](https://pdvalencia.github.io/mixtureEM/reference/blrt.md)'s
  `n_reps`). Default `100`.

- blrt_control:

  A list of further bootstrap settings: `n_init_boot` (default `10`),
  `random_state` (default `1`) and `sequential` (default `TRUE`), as in
  [`blrt()`](https://pdvalencia.github.io/mixtureEM/reference/blrt.md).

- ...:

  Further arguments for the fitting function, the same at every K:
  `measurement`, `time_invariance` or `tau_homogeneous` for the
  categorical models, `degree`, `time_scores`, `random_effects`, `psi`
  or `residual` for the growth models, and `n_init` for any of them.

## Value

An object of class `mixture_comparison`, a list with `fit_table`
(columns `Classes`, `LL`, `Params`, `AIC`, `BIC`, `CAIC`, `AWE`, `AIC3`,
`ICL`, `SABIC`, `Entropy`, `Unreplicated`, `NoGain`, `Collapsed`, `BF`
and `cmP`, defined as in
[`compare_mixtures()`](https://pdvalencia.github.io/mixtureEM/reference/compare_mixtures.md);
for an LTA whose indicators are all continuous, also `Separation`, the
smallest distance between two statuses' means at any occasion, as
[`classification_diagnostics()`](https://pdvalencia.github.io/mixtureEM/reference/classification_diagnostics.md)
reports it by occasion), the fitted `models` (named `"K2"`, `"K3"`, ...)
and `best_k`, the class count with the lowest BIC among the rows that
are neither `Collapsed` nor `NoGain`. It indexes exactly as a plain
list;
[`print.mixture_comparison()`](https://pdvalencia.github.io/mixtureEM/reference/print.mixture_comparison.md)
shows the table (a short view by default, `columns = "all"` for every
column), and
[`plot()`](https://pdvalencia.github.io/mixtureEM/reference/plot.mixture_comparison.md)
draws the criteria against K. Under `verbose` the table is printed when
the fits finish and the object is returned invisibly.

## Details

The table informs the decision; it does not make it. As Ram and Grimm
(2009, p. 571) put it, "there is not a deterministic set of rules to
follow when selecting the best model. Rather, model selection is an art
– informed by theory, past findings, past experience, and a variety of
statistical fit indices."

The columns mean what they mean in
[`compare_mixtures()`](https://pdvalencia.github.io/mixtureEM/reference/compare_mixtures.md),
whose help page explains each. `Unreplicated` marks a K whose reported
maximum was found by exactly one random start: refit those with more
starts (`n_init = 100` is the usual next step) before reporting.
`NoGain` marks a fit no better than the one with a status (class) fewer,
a copied or empty one; see
[`duplicate_classes`](https://pdvalencia.github.io/mixtureEM/reference/duplicate_classes.md).
`Collapsed` (printed `^`) marks a fit with a collapsed class variance,
whose BIC is not comparable. Neither kind of row is named the best K.

## Choosing the number of statuses in an LTA

Selecting the number of latent statuses for an LTA should use the data
from every occasion at once rather than a separate cross-sectional
analysis per occasion: pooling the repeated measures gives the model
more information, so a solution can be supported longitudinally that no
single occasion would support on its own (Collins & Lanza, 2010, sec.
7.3.3).

To compare models whose occasions have different numbers of statuses,
give `k_range` as a list with one number per occasion in each element,
such as `list(c(5, 5, 5), c(5, 4, 5))` (see
[`fit_lta()`](https://pdvalencia.github.io/mixtureEM/reference/fit_lta.md)'s
`n_statuses`). The rows are then labelled `"5-5-5"`, `"5-4-5"`, kept in
the order given, and `best_k` is the label of the lowest BIC. When any
element has different numbers at different occasions, every row is
fitted with `measurement_invariance = "none"` unless you pass it, so the
rows differ in the counts alone. The VLMR and BLRT columns are not
computed for such a list.

## The one-class growth model

For the growth models the comparison should include the one-class
solution, which is the ordinary latent growth curve model: it is the
benchmark the class solutions have to beat, and reporting it is asked
for by name in the GRoLTS reporting checklist (van de Schoot et al.,
2017, item 11). It is therefore in the default `k_range` for `"gmm"` and
`"lcga"` and not for the other two, where a one-status LTA is not a
model anyone reports.

## Tests of K - 1 against K

An ordinary likelihood-ratio test of K against K - 1 classes does not
have its usual chi-squared reference distribution, so the table never
prints one. Two tests built to get round this can be added, each off by
default:

- `vlmr` adds the Vuong-Lo-Mendell-Rubin test, for `"rmlca"`, `"gmm"`
  and `"lcga"`. See
  [`compare_mixtures()`](https://pdvalencia.github.io/mixtureEM/reference/compare_mixtures.md)
  for what its two forms are and why it is off by default. It is not
  available for `model = "lta"`, whose latent variable is a status per
  occasion rather than one class per case; those rows come back `NA`
  with a message.

- `blrt = TRUE` adds the bootstrap likelihood-ratio test (`BLRT_p`), for
  the growth models; the LTA and RMLCA rows come back `NA`. It is
  computed by
  [`blrt()`](https://pdvalencia.github.io/mixtureEM/reference/blrt.md)
  on the sweep's own two fits, so the observed statistic is twice the
  gap in the `LL` column. It is the costliest thing the package does: it
  refits both models on `blrt_reps` simulated data sets for every pair.
  The cost is announced before the first draw and the time left is shown
  as pairs finish; an interrupt keeps the pairs already done. A p-value
  that no draw reached is printed as `< 1/B` (`< 0.010` at 100 draws),
  since a bootstrap cannot measure anything smaller. Pairs the bootstrap
  does not cover come back `NA`, with one warning naming them, before
  any draw. A finished sweep gets the column later with `blrt(x)`. The
  pair ending at K is drawn from seed `blrt_control$random_state + K`,
  so one row can be reproduced alone with `set.seed(random_state + K)`
  and `blrt(fits = )`. `n_cores`, passed in `...`, spreads the draws as
  it spreads the starts.

## Reading the Entropy column

Relative entropy describes how cleanly a solution separates its classes.
The usual anchors are 0.40, 0.60 and 0.80 for low, medium and high
separation (Clark & Muthen, 2009, as reported by Lee et al., 2023, p.
653), and Ram and Grimm (p. 571) suggest preferring the higher-entropy
model when choosing among models with similar BIC. Those anchors are on
the same normalisation this package uses. Entropy is not evidence for
how many classes there are, though, and there is no threshold it has to
clear – "there are no set cut-off criteria for deciding whether the
entropy is reasonably high" (Jung & Wickrama, 2008, p. 312) – so the
package applies none.

## The same model at every K

Whatever is passed through `...` is passed to every K. That is the
point: the criteria in the table are only comparable across models that
differ in nothing else. Ram and Grimm (2009, p. 571) state the same rule
for the tests: they "compare models that differ only in the number of
classes ... but are not appropriate for comparing models that allow for
different types of between-class differences". With `n_steps = 3` every
row reads the step-1 measurement model's criteria, since step 3's
log-likelihood is of the assigned statuses.

## Warnings

The per-model warning about a collapsed variance is not repeated for
each K; the `Collapsed` column carries it. Any other warning a fit
raises is given after the table, starting with the model it came from
("3-class model: ..."), and a message several models raised is given
once, naming them all.

## References

van de Schoot, R., Sijbrandij, M., Winter, S. D., Depaoli, S., &
Vermunt, J. K. (2017). The GRoLTS-checklist: Guidelines for reporting on
latent trajectory studies. *Structural Equation Modeling*, *24*(3),
451-467.

Collins, L. M., & Lanza, S. T. (2010). *Latent class and latent
transition analysis: With applications in the social, behavioral, and
health sciences*. Wiley.
[doi:10.1002/9780470567333](https://doi.org/10.1002/9780470567333)

Jung, T., & Wickrama, K. A. S. (2008). An introduction to latent class
growth analysis and growth mixture modeling. *Social and Personality
Psychology Compass*, *2*(1), 302-317.
[doi:10.1111/j.1751-9004.2007.00054.x](https://doi.org/10.1111/j.1751-9004.2007.00054.x)

Lee, T. K., Wickrama, K. A. S., & O'Neal, C. W. (2023). An introduction
to growth mixture models (GMM). In *International Encyclopedia of
Education* (4th ed., Vol. 14, pp. 646-655). Elsevier.
[doi:10.1016/B978-0-12-818630-5.10076-4](https://doi.org/10.1016/B978-0-12-818630-5.10076-4)

Ram, N., & Grimm, K. J. (2009). Growth mixture modeling: A method for
identifying differences in longitudinal change among unobserved groups.
*International Journal of Behavioral Development*, *33*(6), 565-576.
[doi:10.1177/0165025409343765](https://doi.org/10.1177/0165025409343765)

## Examples

``` r
# Five reading skills (mastered or not) at four occasions: two or three
# statuses? The first 300 children keep the example quick; a real analysis
# would use every case and more starts.
items <- ecls_reading[1:300, -1]   # column 1 is `poverty`, not an item
cmp <- compare_longitudinal(items, k_range = 2:3, times = 4,
                            measurement = "binary", n_init = 3,
                            verbose = FALSE)
cmp            # one row per number of statuses; lower BIC is better
#> 
#> === Model Selection Summary ===
#>  Classes         LL Params      BIC    SABIC     AIC3 Entropy
#>        2 -2194.768      17 4486.500 4432.586 4440.535   0.908
#>        3 -1775.538      35 3750.709 3639.710 3656.077   0.899
#> 
#> -> Best model according to BIC: 3 statuses
#>    print(x, columns = "all") adds AIC, CAIC, AWE, ICL, BF and cmP.
cmp$best_k
#> [1] 3
```
