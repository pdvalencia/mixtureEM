# Bootstrap Likelihood Ratio Test (BLRT) for Class Enumeration

Does a model with one more class fit better than chance alone would
explain? `blrt()` compares a model with `k_small` classes against one
with `k_large` classes and returns a p-value. A small p-value says the
larger model's gain in fit is more than the smaller model would produce
by chance, which is evidence for the extra class.

An ordinary chi-squared test cannot give that p-value, because the
smaller model sits on the edge of the larger one (a class of size zero)
and the usual theory does not hold there. The bootstrap gets round this
by simulating many data sets from the smaller model, fitting both models
to each, and checking how often chance alone produces a gain as large as
the one observed (McLachlan, 1987; Nylund et al., 2007).

## Usage

``` r
blrt(
  indicators,
  k_small,
  k_large,
  measurement,
  n_reps = 100,
  n_init_base = 20,
  n_init_boot = 10,
  n_cores = .default_n_cores(),
  verbose = TRUE,
  ...,
  from_fit = NULL,
  X = NULL,
  fits = NULL,
  k = NULL,
  sequential = TRUE
)

calc_blrt(
  X,
  k_small,
  k_large,
  measurement = "binary",
  n_reps = 100,
  n_init_base = 20,
  n_init_boot = 10,
  verbose = TRUE,
  ...
)
```

## Arguments

- indicators:

  Matrix or data frame of measurement items, or a comparison from
  [`compare_mixtures()`](https://pdvalencia.github.io/mixtureEM/reference/compare_mixtures.md)
  or
  [`compare_longitudinal()`](https://pdvalencia.github.io/mixtureEM/reference/compare_longitudinal.md)
  to test its pairs. Not needed when `from_fit` is given.

- k_small:

  Number of classes in the smaller (null) model.

- k_large:

  Number of classes in the larger (alternative) model, more than
  `k_small`.

- measurement:

  Measurement model, as in
  [`fit_mixture()`](https://pdvalencia.github.io/mixtureEM/reference/fit_mixture.md).
  Required unless `from_fit` or `fits` supplies it.

- n_reps:

  The most bootstrap draws to run. Default `100`; use `999` when the
  decision turns on the third decimal. See "How many draws and starts to
  use".

- n_init_base:

  Random starts for fitting the two models to the observed data. Default
  `20`, as in
  [`fit_mixture()`](https://pdvalencia.github.io/mixtureEM/reference/fit_mixture.md).
  Not used when `fits` is given.

- n_init_boot:

  Random starts for the larger model on each replicate, doubled
  internally. Default `10`; raise it to `50` if a warning reports
  negative draws. See "How many draws and starts to use".

- n_cores:

  Number of processes to spread the draws over. Default `1`, or
  `options(mixtureEM.n_cores = )` where set; an argument given here
  overrides it. The answer does not depend on it.

- verbose:

  Logical; print progress while bootstrapping. Default `TRUE`.

- ...:

  Further arguments for the fitting engine, which
  [`fit_mixture()`](https://pdvalencia.github.io/mixtureEM/reference/fit_mixture.md)
  documents. For continuous items these include `variances_equal`
  (default `TRUE`, or the value the `fits` were estimated with),
  `residual_covariances` / `covariances_equal`, and `factors` /
  `intercepts_equal` / `factor_variances_equal` / `loadings_equal` for a
  factor mixture. With `fits` from a factor mixture the replicates are
  fitted as that factor mixture.

- from_fit:

  Optional fitted model whose data and specification are used for both
  models and every replicate; `k_small` and `k_large` still say which
  class counts to compare. See "Testing a fitted model".

- X:

  Older name for `indicators`.

- fits:

  Optional `list(small, large)` of models already fitted to these data,
  used instead of refitting them. See "Reusing fits you already have".

- k:

  With a comparison as the first argument: the larger K of each pair to
  test (`k = 3:4` tests 2 vs 3 and 3 vs 4). `NULL`, the default, tests
  every pair.

- sequential:

  Logical; stop drawing once the test cannot reach \\p \< .05\\. Default
  `TRUE`. See "How many draws are run".

## Value

An object of class `blrt_test`: a list with `p_value`, `obs_diff` (the
observed \\2\\\Delta\ell\\ statistic), `null_dist` (the bootstrap null
distribution), `n_negative` (how many draws produced a statistic more
than 0.01 below zero), `n_researched` and `n_crossed` (how many draws
were searched again before a significant result was returned, and how
many of them reached the observed statistic only then), `n_reps` (the
draws run), `n_reps_max` (the most that could have been),
`stopped_early`, the compared class counts, `scaled` (whether the draws
were rescaled for a survey design) and `scaling_factor` (the design
effect used, `NA` when not). It has `print` and `plot` methods. Called
on a comparison, it returns the comparison with a `BLRT_p` column added.

## Details

There are three ways to call it.

- **On a finished class sweep**: `blrt(cmp)` with `cmp` from
  [`compare_mixtures()`](https://pdvalencia.github.io/mixtureEM/reference/compare_mixtures.md)
  or
  [`compare_longitudinal()`](https://pdvalencia.github.io/mixtureEM/reference/compare_longitudinal.md)
  tests each pair of neighbouring rows on the sweep's own fits; `k`
  picks the pairs. `compare_mixtures(..., blrt = TRUE)` does the same
  during the sweep.

- **On the data**: `blrt(X, k_small = 2, k_large = 3, measurement = )`
  fits both models and then bootstraps.

- **On a fitted model**: `blrt(from_fit = fit, k_small = , k_large = )`
  reads the data and the whole specification off the fit. This is the
  way to test a growth model, and it is the safest way for any other:
  see "Testing a fitted model".

The test is the slowest thing the package does: at the defaults it is
over two thousand model fits. `n_cores` spreads the draws over
processes, and the sequential stopping rule ("How many draws are run")
skips most of the work on pairs that are clearly not significant.

`calc_blrt()` is an older name for `blrt()`, kept so that existing code
still runs.

## Testing a fitted model

A growth model is specified by a design matrix in time and a covariance
structure rather than by a measurement string, which is more than a
`measurement =` argument can carry. Pass the fitted model itself with
`from_fit =` instead: the data, the time design, the random effects and
the covariance constraints are all read off it, so the null and
alternative models differ from the fit in the number of classes and in
nothing else. That is the condition the test requires: likelihood-ratio
tests "compare models that differ only in the number of classes ... but
are not appropriate for comparing models that allow for different types
of between-class differences" (Ram & Grimm, 2009, p. 571). Passing the
fit guarantees it by construction.

`from_fit` takes a model from
[`fit_mixture()`](https://pdvalencia.github.io/mixtureEM/reference/fit_mixture.md),
[`fit_rmlca()`](https://pdvalencia.github.io/mixtureEM/reference/fit_rmlca.md),
[`fit_gmm()`](https://pdvalencia.github.io/mixtureEM/reference/fit_gmm.md),
[`fit_lcga()`](https://pdvalencia.github.io/mixtureEM/reference/fit_lcga.md)
or
[`fit_mixture_regression()`](https://pdvalencia.github.io/mixtureEM/reference/fit_mixture_regression.md).
Its item types, equal or class-specific variances, prior strengths and
`residual_associations` are used for both models and for every
replicate. It is not available for a multiple-group fit, one with class
predictors fitted in one step or direct effects on the items, one with a
constraint table, a mixed measurement with residual associations, or one
with residual covariances or factors (give their specification through
`measurement` and `...` instead).

For a mixture regression each replicate keeps every person's rows and
predictors and draws new outcome values in the cells the fit observed,
so the missing values and, for person-period data, each person's rows at
risk are those of the data. A fit with class `predictors` is refused:
choose the number of classes without them.

## Reusing fits you already have

`fits = list(small, large)` hands over models with `k_small` and
`k_large` classes already fitted to these data with the specification
the bootstrap uses (the one `from_fit`, or `measurement` and `...`,
give). They are used as they are instead of being refitted with
`n_init_base` starts. Besides saving those two searches, this keeps the
observed statistic at the maxima you have already found: a refit with
fewer starts than the original search can stop the larger model at a
poorer local maximum and understate the statistic. With `fits` and a
growth model, `from_fit` defaults to `fits[[1]]`; so it does for any
other model when neither `indicators` nor `measurement` is given.

## How many draws and starts to use

`n_reps = 100` follows Dziak et al. (2014) and the general advice in
Davison and Hinkley (1997, p. 143) that the number of replicates be at
least 99. It is a floor rather than a target: the attainable p-values
are \\1/(B+1), 2/(B+1), \ldots\\, so a decision that turns on the third
decimal needs `n_reps = 999`, which recovers about 0.95 of the power of
the full test where 99 draws recover about 0.83 (and only about 0.60 at
\\\alpha = .01\\). See
[`vignette("estimation")`](https://pdvalencia.github.io/mixtureEM/articles/estimation.md).

On each replicate the null model is started from the observed null fit's
own parameters and runs no random starts at all: the replicate was
generated from that null, so its parameters are already the best
available start. The alternative model gets `2 * n_init_boot` random
starts, spending on it what the null no longer needs, plus one start
from the observed alternative fit's own parameters; both replicate fits
are taken to the maximum, as the observed fits are. The default
`n_init_boot = 10` (20 starts per replicate) is a compute compromise
rather than a recommended value: this is where the cost of the test
lives. Dziak et al. (2014) used 50 and note that too few starts under
the alternative can make the likelihood ratio come out negative.
`blrt()` counts the draws more than 0.01 below zero (a smaller shortfall
is two fits stopping a hair short of one shared maximum) and warns when
there are any; if it does, raise `n_init_boot` to `50`.

Each replicate draws from its own seed, fixed before any fitting begins,
so the null distribution and the p-value are the same whatever `n_cores`
is set to. Progress messages are printed only when `n_cores = 1`, since
a worker cannot report into this session.

## How many draws are run

`n_reps` is the most the test draws. The draws are taken in order and
stop as soon as \\h = \lceil .05 \times\\ `n_reps`\\\rceil\\ of them (5
of 100) reach the observed statistic: from there no remaining draw could
bring the p-value below .05. The p-value is then \\h/L\\ for the \\L\\
draws run, the sequential Monte Carlo p-value of Besag and Clifford
(1991), which is exact. The conclusion is always the one all `n_reps`
draws would give, and a significant result always uses all of them, so
its p-value is the fixed-count one too. What is saved is the cost of the
pairs that are clearly not significant, typically the comparisons past
the number of classes the data support; a stopped pair's p-value is
coarse (5 out of 12 draws prints as .417), which is all a
non-significant result needs. Set `sequential = FALSE` for the whole
null distribution.

A draw is a difference of two maxima, and a search can stop short of the
larger one, which makes the draw too small and the p-value with it.
Before a significant result is returned, the draws that would have to
cross the observed statistic to undo it (\\c\\ of them, the fewest that
would lift the p-value to .05) are searched again with four times the
starts, nearest the statistic first, since a search that fell short by a
little is the plausible failure. When one of them crosses, the next
nearest are searched too. The p-value counts every draw that crossed; a
warning says so, because it means the replicate search at this
`n_init_boot` misses maxima that decide the test. Re-searching costs at
most \\c\\ extra fits (5 at 100 draws) unless draws cross.

## Sampling weights and survey designs

With sampling weights, `strata` or `cluster` passed through `...`, the
observed statistic is a pseudo-likelihood ratio, which the design
inflates relative to a simple random sample of the same size. The
bootstrap replicates are still drawn and fitted as simple random samples
(resampling the design itself is not available), and each replicate
statistic is multiplied by the null model's generalized design effect
\\c_0 = \mathrm{tr}(A^{-1}B)/p\\, the scaling factor of Satorra and
Bentler (1988) and Asparouhov (2005) computed from the `k_small` fit's
information matrix \\A\\ and its design-based score covariance \\B\\.
`null_dist` is returned on that rescaled scale.

The null model's factor is used rather than the alternative's, or the
two-model difference factor that
[`lr_test()`](https://pdvalencia.github.io/mixtureEM/reference/lr_test.md)
uses, because the replicates are generated from the null and, when the
null is true, the alternative's extra class is noise that makes its
factor unstable. In a simulation of a two-class model under informative
weights, with and without clustering, the rescaled null came within
about 10% of the true null distribution of the weighted statistic at its
95th percentile, where the unscaled one was about 35% short; the
corrected test is therefore still slightly liberal. Frequency weights
(`weight_type = "frequency"`) are not rescaled. A model for which the
design effect cannot be computed (a multiple-group fit with a
constrained group structure, among others) is refused, with a message
that says so.

## References

Asparouhov, T. (2005). Sampling weights in latent variable modeling.
*Structural Equation Modeling*, *12*(3), 411-434.
[doi:10.1207/s15328007sem1203_4](https://doi.org/10.1207/s15328007sem1203_4)

Besag, J., & Clifford, P. (1991). Sequential Monte Carlo p-values.
*Biometrika*, *78*(2), 301-304.
[doi:10.1093/biomet/78.2.301](https://doi.org/10.1093/biomet/78.2.301)

Davison, A. C., & Hinkley, D. V. (1997). *Bootstrap Methods and Their
Application* (ch. 4). Cambridge University Press.

Dziak, J. J., Lanza, S. T., & Tan, X. (2014). Effect size, statistical
power and sample size requirements for the bootstrap likelihood ratio
test in latent class analysis. *Structural Equation Modeling*, *21*(4),
534-552.
[doi:10.1080/10705511.2014.919819](https://doi.org/10.1080/10705511.2014.919819)

McLachlan, G. J. (1987). On bootstrapping the likelihood ratio test
statistic for the number of components in a normal mixture. *Applied
Statistics*, *36*(3), 318-324.
[doi:10.2307/2347790](https://doi.org/10.2307/2347790)

Satorra, A., & Bentler, P. M. (1988). Scaling corrections for chi-square
statistics in covariance structure analysis. *Proceedings of the
Business and Economic Statistics Section of the American Statistical
Association*, 308-313.

Ram, N., & Grimm, K. J. (2009). Growth mixture modeling: A method for
identifying differences in longitudinal change among unobserved groups.
*International Journal of Behavioral Development*, *33*(6), 565-576.
[doi:10.1177/0165025409343765](https://doi.org/10.1177/0165025409343765)

Nylund, K. L., Asparouhov, T., & Muthen, B. O. (2007). Deciding on the
number of classes in latent class analysis and growth mixture modeling:
A Monte Carlo simulation study. *Structural Equation Modeling*, *14*(4),
535-569.
[doi:10.1080/10705510701575396](https://doi.org/10.1080/10705510701575396)

## Examples

``` r
if (FALSE) { # \dontrun{
set.seed(1)
X <- matrix(rbinom(500, 1, 0.5), nrow = 100)

# The usual route: sweep the number of classes, then test the pairs.
cmp <- compare_mixtures(X, k_range = 1:3, measurement = "binary")
cmp <- blrt(cmp)          # adds a BLRT_p column: 1 vs 2, then 2 vs 3
cmp

# One pair on its own, reusing the sweep's fits, with the draws plotted.
res <- blrt(fits = list(cmp$models$K1, cmp$models$K2),
            k_small = 1, k_large = 2)
res
plot(res)                 # the observed statistic against the draws
} # }
```
