# Absolute Fit of a Categorical Mixture Model

Does the model reproduce the data as a whole? `absolute_fit()` compares
how often each response pattern was observed with how often the model
expects it, over the contingency table formed by crossing every
categorical indicator. A small p-value says the model misses something.
[`bivariate_residuals()`](https://pdvalencia.github.io/mixtureEM/reference/bivariate_residuals.md)
then says which pairs of items it misses.

Three members of the power-divergence family are reported: the
likelihood-ratio statistic \\G^2\\ (also written \\L^2\\), the Pearson
\\X^2\\, and the Cressie-Read statistic (\\\lambda = 2/3\\), each on
\\df = W - P - 1\\ degrees of freedom, where \\W\\ is the number of
cells in the table and \\P\\ the number of free parameters.

The statistics require fully categorical indicators. Even then they
should be read with care: the table has \\W\\ cells and is usually
extremely sparse, so the chi-square reference distribution is
unreliable. `bootstrap = TRUE` gives p-values that do not rely on it
(see "Bootstrap p-values"), and
[`blrt()`](https://pdvalencia.github.io/mixtureEM/reference/blrt.md)
tests a model against one with fewer classes in the same way.

## Usage

``` r
absolute_fit(
  object,
  bootstrap = FALSE,
  reps = 500,
  bootstrap_control = list(),
  k = NULL
)
```

## Arguments

- object:

  A model fitted by
  [`fit_mixture()`](https://pdvalencia.github.io/mixtureEM/reference/fit_mixture.md),
  [`fit_rmlca()`](https://pdvalencia.github.io/mixtureEM/reference/fit_rmlca.md)
  or
  [`fit_lta()`](https://pdvalencia.github.io/mixtureEM/reference/fit_lta.md),
  or a comparison of several (see `k`).

- bootstrap:

  Logical; add bootstrap p-values. Default `FALSE`. See "Bootstrap
  p-values".

- reps:

  Number of bootstrap draws. Default `500`, which puts the Monte Carlo
  error of a p-value near .05 at about .01.

- bootstrap_control:

  A list of settings for the draws: `n_init`, random starts per draw
  besides the one from the fitted estimates (default `0`); `n_cores`
  (default `getOption("mixtureEM.n_cores", 1)`); `seed`, an integer
  making the draws reproducible; and `verbose` (default `TRUE`).

- k:

  With a comparison from
  [`compare_mixtures()`](https://pdvalencia.github.io/mixtureEM/reference/compare_mixtures.md)
  or
  [`compare_longitudinal()`](https://pdvalencia.github.io/mixtureEM/reference/compare_longitudinal.md)
  as `object`: the number of classes of the model to assess. A
  comparison that ran the BLRT lends its draws; see "Bootstrap
  p-values".

## Value

An object of class `absolute_fit` with elements `g2`, `x2`,
`cressie_read`, `df`, the corresponding `p_value`s, `dissimilarity` (the
index of dissimilarity: the share of cases that would have to change
response pattern for the expected table to match the observed one),
`n_cells` and `n_patterns`; or `NULL` (with a message) when the
statistics do not apply. With missing data, also `g2_mcar`, `x2_mcar`,
`cressie_read_mcar`, `df_mcar` and `p_value_mcar` for the block computed
under MCAR, `ll_sat` for the saturated model's log-likelihood, and
`mar = TRUE`. For a multiple-group measurement fit, also `n_groups` and
`by_group`, a data frame of each group's own `g2`/`x2`/`cressie_read`.
With `bootstrap = TRUE`, also `boot`: the bootstrap `p_value`,
`p_value_x2`, `p_value_cressie_read` and `p_value_dissimilarity`, the
`draws` themselves, and `n_draws`, `n_failed` and `n_requested`.

## Missing data

With one or more missing values (categorical
[`fit_mixture()`](https://pdvalencia.github.io/mixtureEM/reference/fit_mixture.md)
or
[`fit_lta()`](https://pdvalencia.github.io/mixtureEM/reference/fit_lta.md)
models), the statistics are computed under the missing-at-random (MAR)
assumption instead: the model is compared not to the raw response table,
which no longer exists once cases have different items observed, but to
a saturated model fit to the same partition of the data by which items
each case observed. `df` is smaller than in the complete-data case (\\df
= W - 1 - P\\) because the saturated baseline already accounts for the
missingness pattern. A short block giving the model's fit jointly with
the stronger missing-completely-at-random (MCAR) assumption is printed
underneath; use
[`mcar_test()`](https://pdvalencia.github.io/mixtureEM/reference/mcar_test.md)
to test that assumption on its own. This can be slow, or refused
outright, once the number of indicator categories crossed together grows
large – the same \\W\\ that already makes the complete-data table
sparse.

**Two statistics called \\L^2\\.** Two different statistics can be
called "the" \\L^2\\ for a model fitted to incomplete data, and they can
differ by a factor of two on the very same fit. `$g2` is the test of the
model alone under MAR; `$g2_mcar` is the model tested *jointly* with
MCAR, so it also carries every departure from MCAR in the missingness
itself. Read `$g2` as the model's fit and `$g2_mcar` as the joint
hypothesis, each with its own degrees of freedom (`$df`, `$df_mcar`);
`$df_mcar` is reported uncapped. Note also that the \\X^2\\ and
Cressie-Read columns are far less trustworthy than \\L^2\\ on a sparse
table: all three test the same hypothesis and they can return p-values
hundreds of orders of magnitude apart.

## Multiple-group fits

A one-step multiple-group fit (`group_effects = "measurement"`,
`"prevalence"` or `"both"`) is a model for \\P(y \mid \mathrm{group})\\,
so the saturated comparison is one \\W\\-cell table *per group*, not one
\\W\\-cell table for the pooled data: \\df = Q(W - 1) - P\\ for \\Q\\
groups, and the statistics are the sum of each group's own. Each group's
table is built from its own class sizes when those differ by group. This
is the test of Clogg and Goodman's (1985) simultaneous latent class
models; the per-group breakdown is returned in `$by_group`. A fit whose
class sizes also depend on a predictor other than the group is refused,
as any conditional model is. `group_effects = "none"` pools the groups
into one table.

## Bootstrap p-values

The chi-square p-values assume every cell of the table expects a fair
number of cases. With many items, or several occasions, most cells
expect almost none, and the chi-square p-value can then be wrong by many
orders of magnitude in either direction: a true model rejected, or a
poor one passed. `bootstrap = TRUE` replaces the guess with a simulation
(Langeheine, Pannekoek & van de Pol, 1996). It treats the fitted model
as the truth, draws `reps` data sets of the same size from it, fits the
same model to each and computes the same statistics. The bootstrap
p-value is the share of those draws that fit at least as badly as the
real data did. It needs no degrees of freedom, so it also sidesteps the
df problems that empty cells and estimates at 0 or 1 cause. With missing
data each simulated case keeps the real case's missing answers, and the
statistic compared is the MAR one printed above; the dissimilarity
index, which there also measures how far the missing answers are from
being missing completely at random, gets no bootstrap p-value. A p-value
below \\1/B\\ prints as `< 1/B`: with \\B\\ draws, nothing smaller can
be measured.

Each draw is a model fit, so this takes time: `reps = 500` on a small
model is seconds, on a large latent transition model minutes. Spread it
over cores with `bootstrap_control = list(n_cores = )`; the p-values do
not depend on the number of cores. Interrupting keeps the draws already
made and reports p-values from them.

Each draw's fit starts from the fitted estimates, since the draw was
generated from them, so it starts next to its own maximum; in
simulations ten extra random starts never improved a draw, which is why
`bootstrap_control`'s `n_init` defaults to `0`. `seed` makes the draws
reproducible, and the session's random number state is restored
afterwards.

With a comparison from
[`compare_mixtures()`](https://pdvalencia.github.io/mixtureEM/reference/compare_mixtures.md)
or
[`compare_longitudinal()`](https://pdvalencia.github.io/mixtureEM/reference/compare_longitudinal.md)
and `k`, a comparison that ran the BLRT has already drawn data from the
\\k\\-class model and refitted it, in its test of \\k\\ against \\k +
1\\ classes. Those refits are reused as bootstrap draws here (data
without missing values only), and only the rest of `reps` is drawn.

## References

Clogg, C. C., & Goodman, L. A. (1985). Simultaneous latent structure
analysis in several groups. *Sociological Methodology*, *15*, 81-110.

Langeheine, R., Pannekoek, J., & van de Pol, F. (1996). Bootstrapping
goodness-of-fit measures in categorical data analysis. *Sociological
Methods & Research*, *24*(4), 492-516.
[doi:10.1177/0049124196024004004](https://doi.org/10.1177/0049124196024004004)

## See also

[`bivariate_residuals()`](https://pdvalencia.github.io/mixtureEM/reference/bivariate_residuals.md)
for the local counterpart,
[`classification_table()`](https://pdvalencia.github.io/mixtureEM/reference/classification_table.md),
[`blrt()`](https://pdvalencia.github.io/mixtureEM/reference/blrt.md),
[`mcar_test()`](https://pdvalencia.github.io/mixtureEM/reference/mcar_test.md)
for testing the missingness mechanism on its own.

## Examples

``` r
set.seed(1)
X <- matrix(rbinom(600, 1, 0.5), ncol = 6)
fit <- fit_mixture(X, n_classes = 2, measurement = "binary")
absolute_fit(fit)   # G2, X2 and Cressie-Read with their p-values
#> =========================================================
#>                   ABSOLUTE FIT                           
#> =========================================================
#> Table: 64 cells, 48 observed response patterns
#> Free parameters: 13   df: 50
#> 
#> Statistic               Value    p-value
#> ---------------------------------------- 
#> L-squared             62.4163     0.1118
#> X-squared             50.0314     0.4722
#> Cressie-Read          51.3456     0.4208
#> Dissimilarity          0.2819           
#> =========================================================
```
