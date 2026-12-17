# Compare Mixture Models Across a Range of Class Numbers

How many classes do the data hold? `compare_mixtures()` fits the same
model once for each number of classes in `k_range` and prints one table
of fit indices, one row per number of classes, so the candidates can be
compared side by side. The models are measurement-only unless
`predictors` is given. The row with the lowest BIC is named as the best
model.

## Usage

``` r
compare_mixtures(
  X,
  k_range = 1:5,
  measurement,
  predictors = NULL,
  n_init = 10,
  n_steps = 1,
  vlmr = c("none", "standard", "robust", "both"),
  n_cores = .default_n_cores(),
  alongside = NULL,
  covariance_types = NULL,
  blrt = FALSE,
  blrt_reps = 100,
  blrt_control = list(),
  ...
)
```

## Arguments

- X:

  A numeric matrix or data frame of indicator variables.

- k_range:

  Integer vector of the class numbers to fit, all 1 or more. Default
  `1:5`.

- measurement:

  The measurement model, as in
  [`fit_mixture()`](https://pdvalencia.github.io/mixtureEM/reference/fit_mixture.md)
  (which lists the accepted values and says why there is no default).
  Required.

- predictors:

  Optional covariates of class membership, one row per row of `X`. Each
  model with two or more classes is then fitted together with a
  regression of class on them; see "Enumerating with covariates" for
  when that is advisable. Default `NULL`.

- n_init:

  Number of random starts per model. Default `10`; raise it for rows
  marked `Unreplicated`.

- n_steps:

  `1` (the default), `2` or `3`: the estimation method, as in
  [`fit_mixture()`](https://pdvalencia.github.io/mixtureEM/reference/fit_mixture.md).

- vlmr:

  Add the Vuong-Lo-Mendell-Rubin test to each row: `"none"` (the
  default), `"standard"`, `"robust"` (the sandwich-covariance variant)
  or `"both"`. See "The VLMR test" for why it is off by default.

- n_cores:

  Number of processes to spread each model's random starts over. Default
  `1`, or `options(mixtureEM.n_cores = )` where set; an argument given
  here overrides the option.

- alongside:

  Optional fitted models to show beside the table without ranking them:
  one fit, or a list of fits whose names label the rows. See "Showing
  other fits beside the table".

- covariance_types:

  Optional, for continuous indicators: the within-class covariance
  structures (numbers 1 to 4) to repeat the sweep under. See "Comparing
  covariance structures".

- blrt:

  `TRUE` adds the bootstrap likelihood-ratio test of K - 1 against K
  classes on each row. Default `FALSE`, because it is slow; see "The
  bootstrap test".

- blrt_reps:

  Number of bootstrap draws per pair (see
  [`blrt()`](https://pdvalencia.github.io/mixtureEM/reference/blrt.md)'s
  `n_reps`). Default `100`.

- blrt_control:

  A list of further bootstrap settings: `n_init_boot` (default `10`),
  `random_state` (default `1`) and `sequential` (default `TRUE`), as in
  [`blrt()`](https://pdvalencia.github.io/mixtureEM/reference/blrt.md).

- ...:

  Further arguments for
  [`fit_mixture()`](https://pdvalencia.github.io/mixtureEM/reference/fit_mixture.md),
  applied to every model. With `factors` the sweep is of factor
  mixtures; see "Factor mixtures in the sweep".

## Value

An object of class `mixture_comparison`: a named list, which can be
indexed exactly as a plain list.

- `fit_table` Data frame with one row per K and columns `Classes`, `LL`,
  `Params`, `AIC`, `BIC`, `CAIC`, `AWE`, `AIC3`, `ICL`, `SABIC`,
  `Entropy`, `Unreplicated`, `NoGain`, `Collapsed`, `BF` and `cmP`, plus
  `Separation` when every indicator is continuous, `VLMR_LR` and one
  p-value column per requested form (`VLMR_p`, `VLMR_p_robust`) with
  `vlmr` set, and `BLRT_p` with `blrt = TRUE`. "What the columns mean"
  explains each.

- `models` Named list of fitted `mixture_model` objects, one per K
  (names are `"K1"`, `"K2"`, etc.).

- `best_k` Integer. The value of K with the lowest BIC among the rows
  that are neither `Collapsed` nor `NoGain` (among all rows when every
  row is one or the other).

- `vlmr` Present only when `vlmr` is set: one entry per row of the
  table, named by the row's K (`$vlmr$K3` is the test of 2 against 3
  classes; the first is `NULL`), holding the likelihood-ratio statistic
  and, for each requested form, the mean and standard deviation of the
  reference distribution alongside the p-value. Those two moments are
  what say which distribution produced a given p-value, and are not
  printed.

- `blrt` Present only when `blrt = TRUE`: the
  [`blrt()`](https://pdvalencia.github.io/mixtureEM/reference/blrt.md)
  result of each pair, named and placed as `vlmr` is (an entry with a
  `reason` where a pair was not tested).

- `alongside` Present only when `alongside` is set: a data frame with
  one row per fit, its label (`Model`), its within-class distribution
  (`Family`) and the criteria printed for it.

The table is printed when the fits finish and the object is returned
invisibly; [`print()`](https://rdrr.io/r/base/print.html) shows it again
([`print.mixture_comparison()`](https://pdvalencia.github.io/mixtureEM/reference/print.mixture_comparison.md):
a short view by default, `columns = "all"` for every column), and
[`plot()`](https://pdvalencia.github.io/mixtureEM/reference/plot.mixture_comparison.md)
draws the criteria against K.

## Details

A typical call is `compare_mixtures(X, 1:6, measurement = "binary")`.
Read the table with the sections below: what each column means, which
rows are not usable as they stand, and what the table cannot decide for
you. Before reporting a number of classes, refit any row marked
`Unreplicated` with more starts, look at the chosen solution itself
([`print.mixture_model()`](https://pdvalencia.github.io/mixtureEM/reference/print.mixture_model.md),
[`classification_diagnostics()`](https://pdvalencia.github.io/mixtureEM/reference/classification_diagnostics.md)),
and consider
[`blrt()`](https://pdvalencia.github.io/mixtureEM/reference/blrt.md) for
the comparison of neighbouring rows.

## What the columns mean

Each row is one fitted model. `LL` is its log-likelihood and `Params`
its number of free parameters. `AIC`, `BIC`, `CAIC`, `AWE`, `AIC3`,
`ICL` and `SABIC` are information criteria: lower is better, and they
differ in how heavily they charge for extra parameters. `CAIC` and
`AIC3` charge more than `BIC`; `ICL` is `BIC` charged further for
classification entropy (Baudry); `AWE`, the approximate weight of
evidence, charges the most of the set, \\-2\ell + 2p(\log n + 1.5)\\
(Banfield & Raftery, 1993, in the form Masyn, 2013, gives).

`BF` is the approximate Bayes factor of the row's model against the
*previous* row's, \\\exp(\mathrm{SIC}\_K - \mathrm{SIC}\_{K-1})\\ with
\\\mathrm{SIC} = -\mathrm{BIC}/2\\: above 1 favours the row's own
(larger) model, above 10 strongly, and below 1 the smaller one, below
0.1 strongly (Wagenmakers, 2007). The first row is `NA`. Every pairwise
column (`BF`, the VLMR and the BLRT columns) follows this rule: a row
answers "does this K beat the K before it?".

`cmP` is the approximate probability that the row's model is the correct
one *among the models in the table*, \\\exp(\mathrm{SIC}\_K -
\max\mathrm{SIC}) / \sum_j \exp(\mathrm{SIC}\_j - \max\mathrm{SIC})\\,
so it changes when the range of K does (Masyn, 2013).

When every indicator is continuous the table also carries `Separation`,
the smallest distance between two classes' means in pooled within-class
standard deviations (the class separation of
[`classification_diagnostics()`](https://pdvalencia.github.io/mixtureEM/reference/classification_diagnostics.md),
which explains how to read it; `NA` for one class).

## Reading the Entropy column

Relative entropy describes how cleanly a solution separates the classes,
on a 0-to-1 scale. The usual anchors are 0.40, 0.60 and 0.80 for low,
medium and high separation (Clark & Muthen, 2009, as reported by Lee et
al., 2023, p. 653); Ram and Grimm (2009, p. 571) put the same point as
"high values of entropy (\>.80) indicate that individuals are classified
with confidence", and suggest preferring the higher-entropy model when
choosing among models with similar BIC. Those anchors are on the same
normalisation this package uses.

Entropy is not evidence for how many classes there are, and there is no
threshold it has to clear: "there are no set cut-off criteria for
deciding whether the entropy is reasonably high" (Jung & Wickrama, 2008,
p. 312). The numbers above are for reading a table, and mixtureEM
applies no entropy threshold anywhere.

## Rows that are not a clean solution

Three columns flag rows to refit or to set aside.

`Unreplicated` is `TRUE` when the reported maximum for that K was found
by exactly one random start. Refit those values of K with more starts
(`n_init = 100` is the usual next step) before reporting them; see
[`vignette("estimation")`](https://pdvalencia.github.io/mixtureEM/articles/estimation.md).

`NoGain` is `TRUE` (printed as `!` after the log-likelihood) when the
K-class fit is no better than the one with a class fewer: it holds a
copied or an empty class, or its log-likelihood is less than 0.01 above
the row before. It is not a K-class solution; refit that K with more
starts. See
[`duplicate_classes`](https://pdvalencia.github.io/mixtureEM/reference/duplicate_classes.md).

`Collapsed` is `TRUE` (printed as `^` after the log-likelihood) when a
class of that fit collapsed: more than 90% of it sits on one value of an
item whose variance it owns, or on a flat slice of the data, and its own
warning says which. Such a log-likelihood sits on a spike, not on a
maximum, so its BIC cannot be compared with a clean row's, and the row
is never named the best K. Its warning lists the remedies.

## How the best model is chosen

The `-> Best model` line and `best_k` use `BIC` alone, among the rows
that are neither `Collapsed` nor `NoGain`. In the simulation of Arch and
Nylund-Gibson (2026), `BIC` and `CAIC` were the most reliable indices;
the other indices are printed for comparison, not used to pick a model.
See
[`print.mixture_comparison()`](https://pdvalencia.github.io/mixtureEM/reference/print.mixture_comparison.md).

**A small class is not evidence to refit with one fewer.** Kim et al.
(2026), reviewing 56 applied growth mixture papers, found that 16 of 27
with a class under 10% of the sample excluded it on a rule of thumb, and
their simulation shows this is not safe: dropping one class can redefine
the composition of the classes that remain rather than simply merging
the small one into a larger one, so that "the retained classes could be
all spurious." `compare_mixtures()` applies no minimum class size
anywhere in this table for the same reason it applies no entropy
threshold: the decision needs the substantive context this function does
not have.

## The VLMR test

With `vlmr` set, each row carries the Vuong-Lo-Mendell-Rubin test of the
K before it against its own (`VLMR_LR`, and `VLMR_p` and/or
`VLMR_p_robust`). It is off by default for two reasons. One is cost: the
test needs a numerical Hessian for each model, which is quadratic in the
number of parameters, and a function people call casually should not pay
that unasked. The other is that the test does not deserve to be printed
as a matter of course. Vermunt (2024) concludes that "neither of the two
implementations yield uniformly distributed p-values under the correct
null hypothesis, indicating this test is not the best model selection
tool in mixture modeling". Arch and Nylund-Gibson (2026) likewise found
VLMR unreliable across their simulation conditions and advise against it
as a standalone index.

The two versions differ only in which covariance matrix of the
parameters enters the reference distribution: the ordinary one
(`vlmr = "standard"`) or the robust sandwich (`vlmr = "robust"`;
Vermunt, 2024). The difference is not cosmetic: on the same data the two
can return p = .00 and p = .15. The robust version's reference
distribution is much more sensitive to the particular sample, especially
when the classes are poorly separated. Neither version's p-values are
uniform under the null, so treat a VLMR result as one input among
several and prefer
[`blrt()`](https://pdvalencia.github.io/mixtureEM/reference/blrt.md)
where it is affordable.

The reason is known and is not a numerical artefact. The reference
distribution is derived from a theorem (Vuong, 1989, Theorem 3.3) that
requires the parameters of the larger model to be identified at the
point where it reduces to the smaller one. A mixture never satisfies
this: the larger model reproduces the smaller only by emptying a class
or by duplicating one, and in each case some parameters vanish from the
likelihood and the information matrix is singular (Jeffries, 2003). The
test is therefore best read as a descriptive comparison rather than a
calibrated p-value.

## The bootstrap test

`blrt = TRUE` adds the bootstrap likelihood-ratio test of K - 1 against
K classes on each row (`BLRT_p`), computed by
[`blrt()`](https://pdvalencia.github.io/mixtureEM/reference/blrt.md) on
the sweep's own two fits, so the observed statistic is twice the gap in
the `LL` column. It is off by default because it is the costliest thing
the package does: it refits both models on `blrt_reps` simulated data
sets for every pair. The cost is announced before the first draw and the
time left is shown as pairs finish; an interrupt keeps the pairs already
done.

A p-value that no draw reached is printed as `< 1/B` (`< 0.010` at 100
draws), since a bootstrap cannot measure anything smaller. Pairs the
bootstrap does not cover come back `NA`, with one warning naming them,
before any draw. A finished sweep gets the column later with `blrt(x)`.
The draws also serve `absolute_fit(x, k = , bootstrap = TRUE)`, which
reuses them. The pair ending at K is drawn from seed
`blrt_control$random_state + K`, so one row can be reproduced alone with
`set.seed(random_state + K)` and `blrt(fits = )`.

## Enumerating with covariates

With `predictors`, every model with two or more classes is fitted in one
step with a multinomial-logit regression of class on them. This is a
different sweep from the default: each K's classes are estimated
together with the covariates' effects, so the covariates help define
them. The one-class model has no regression, since there is no second
class to predict. Cases missing a predictor are dropped once, before any
K is fitted, so every row of the table describes the same sample
(`missing_predictors = "mean"`, passed through `...`, completes them
instead). Requires `n_steps = 1`.

The default sweep without covariates is the usual first step (Masyn,
2013): with direct effects of a covariate on the items left out of the
model, enumeration with covariates suggested too many classes when those
effects were strong and the sample large (Arch & Nylund-Gibson, 2026).

## Showing other fits beside the table

`alongside` takes one fitted model, or a named list of them, and prints
them in a block of their own with their log-likelihood, parameter count,
`BIC`, `SABIC`, `AIC3` and `Entropy`. They take no part in `BF`, `cmP`,
VLMR or the best-model choice, which come from the sweep alone.

This is the place for a fit that assumes a different within-class
distribution, such as a normal fit next to a sweep of Poisson fits. Its
criteria are printed, but the two are not ranked, because information
criteria do not choose between distributions reliably: under skewed data
the lowest `BIC` across families belonged to a symmetric model that
found spurious classes almost every time (Guerra-Pena et al., 2020). The
choice of distribution is a modelling decision made on substantive and
distributional grounds – is the scale bounded, are the counts
zero-heavy, are there outliers – not a fit-index decision, and the block
says so when its family differs.

## Comparing covariance structures

For continuous indicators, `covariance_types` enumerates the classes
under several of the four within-class covariance structures of a latent
profile model (Masyn, 2013), given as numbers from 1 to 4. Type 1 holds
each item's variance equal across classes and the items uncorrelated
within a class (the default model); Type 2 lets the variances differ by
class; Type 3 adds every within-class covariance, equal across classes;
Type 4 lets the variances and covariances all differ by class. The
structure is a modelling choice that can change the number of classes
the criteria prefer, which is why applied guides enumerate under several
(Johnson, 2021).

The sweep then runs once per type and returns a
`mixture_type_comparison`: `types`, one ordinary comparison per type
(its own table, `BF`, `cmP`, VLMR and BLRT tests, all of which compare K
with K - 1 under that structure only); `summary`, one row per type
holding the number of classes `BIC` prefers under it; and `best`, the
type and number of classes with the lowest `BIC` in that summary. The
structures themselves are compared by the information criteria only.

`covariance_types` is not combined with `variances_equal`,
`residual_covariances` or `covariances_equal`, which it sets for each
type, nor with `group` or `alongside`. A single structure with named
pairs is swept by passing `residual_covariances` (and
`covariances_equal`) through `...` instead, as
[`fit_mixture()`](https://pdvalencia.github.io/mixtureEM/reference/fit_mixture.md)
takes them.

## Factor mixtures in the sweep

With `factors` (and `intercepts_equal`, `factor_variances_equal`,
`loadings_equal`) passed through `...`, the sweep is of factor mixtures:
each row a factor mixture with that many classes, and the one-class row
the ordinary factor model. Enumerating with a factor inside the classes
answers whether a class count found under local independence is an
artefact of forcing correlated items apart (Halpin et al., 2011). Not
combined with `predictors`.

With `covariance_types` as well, the factor mixture joins the sweep as
one more within-class structure, so the summary answers "groups or a
continuum?" (Lubke & Muthen, 2005; Clark et al., 2013): beside each
profile type's best model it holds two rows from the factor mixture's
own sweep, its one-class model (the factor model, a continuum with no
classes) and its best model with two or more classes (classes that
differ in their factor means, the factors carrying the covariation
inside each class). The profile types are fitted without the factors.

## Warnings

A warning one of the fits raises is given after the table, starting with
the model it came from ("3-class model: ..."); a message several models
raised word for word is given once, naming them all.

## References

Arch, D. A. N., & Nylund-Gibson, K. (2026). Unmodeled DIF in latent
class analysis: Consequences for class enumeration. *Methods in
Psychology*, *14*, 100243.
[doi:10.1016/j.metip.2026.100243](https://doi.org/10.1016/j.metip.2026.100243)

Nylund, K. L., Asparouhov, T., & Muthen, B. O. (2007). Deciding on the
number of classes in latent class analysis and growth mixture modeling:
A Monte Carlo simulation study. *Structural Equation Modeling*, *14*(4),
535-569.
[doi:10.1080/10705510701575396](https://doi.org/10.1080/10705510701575396)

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

Masyn, K. E. (2013). Latent class analysis and finite mixture modeling.
In T. D. Little (Ed.), *The Oxford Handbook of Quantitative Methods*
(Vol. 2, pp. 551-611). Oxford University Press.

Johnson, S. K. (2021). Latent profile transition analyses and growth
mixture models: A very non-technical guide for researchers in child and
adolescent development. *New Directions for Child and Adolescent
Development*, *2021*, 111-139.
[doi:10.1002/cad.20398](https://doi.org/10.1002/cad.20398)

Banfield, J. D., & Raftery, A. E. (1993). Model-based Gaussian and
non-Gaussian clustering. *Biometrics*, *49*(3), 803-821.
[doi:10.2307/2532201](https://doi.org/10.2307/2532201)

Wagenmakers, E.-J. (2007). A practical solution to the pervasive
problems of p values. *Psychonomic Bulletin & Review*, *14*(5), 779-804.
[doi:10.3758/BF03194105](https://doi.org/10.3758/BF03194105)

Vermunt, J. K. (2024). The Vuong-Lo-Mendell-Rubin test for latent class
and latent profile analysis. *Methodology*, *20*(1), e12467.
[doi:10.5964/meth.12467](https://doi.org/10.5964/meth.12467)

Vuong, Q. H. (1989). Likelihood ratio tests for model selection and
non-nested hypotheses. *Econometrica*, *57*(2), 307-333.

Lo, Y., Mendell, N. R., & Rubin, D. B. (2001). Testing the number of
components in a normal mixture. *Biometrika*, *88*(3), 767-778.

Jeffries, N. O. (2003). A note on "Testing the number of components in a
normal mixture". *Biometrika*, *90*(4), 991-994.

Imhof, J. P. (1961). Computing the distribution of quadratic forms in
normal variables. *Biometrika*, *48*(3/4), 419-426.

Guerra-Pena, K., Garcia-Batista, Z. E., Depaoli, S., & Garrido, L. E.
(2020). Class enumeration false positive in skew-t family of continuous
growth mixture models. *PLoS ONE*, *15*(4), e0231525.
[doi:10.1371/journal.pone.0231525](https://doi.org/10.1371/journal.pone.0231525)

Lubke, G. H., & Muthen, B. (2005). Investigating population
heterogeneity with factor mixture models. *Psychological Methods*,
*10*(1), 21-39.
[doi:10.1037/1082-989X.10.1.21](https://doi.org/10.1037/1082-989X.10.1.21)

Clark, S. L., Muthen, B., Kaprio, J., D'Onofrio, B. M., Viken, R., &
Rose, R. J. (2013). Models and strategies for factor mixture analysis:
An example concerning the structure underlying psychological disorders.
*Structural Equation Modeling*, *20*(4), 681-703.
[doi:10.1080/10705511.2013.824786](https://doi.org/10.1080/10705511.2013.824786)

Halpin, P. F., Dolan, C. V., Grasman, R. P. P. P., & De Boeck, P.
(2011). On the relation between the linear factor model and the latent
profile model. *Psychometrika*, *76*(4), 564-583.
[doi:10.1007/s11336-011-9230-8](https://doi.org/10.1007/s11336-011-9230-8)

Kim, S., Kirby, J., Evudottir, S., Wang, Y., Tong, X., Goretzko, D.,
Ferron, J., & Jing, S. (2026). A small latent class in growth mixture
modeling: A simulation study. *Structural Equation Modeling*, *33*(4),
542-554.

## Examples

``` r
set.seed(1)
X <- matrix(rbinom(500, 1, 0.5), nrow = 100)
result <- compare_mixtures(X, k_range = 1:4, measurement = "binary",
                           n_init = 5)
#> Running Model Selection across K = 1 to 4...
#> 
#> Fitting 1-class model...
#> Fitting 2-class model...
#> Fitting 3-class model...
#> Fitting 4-class model...
#> 
#> === Model Selection Summary ===
#>  Classes        LL Params     BIC   SABIC    AIC3 Entropy
#>        1 -342.102       5 707.229 691.438 699.203   1.000
#>        2 -340.085      11 730.826 696.086 713.170   0.303
#>        3 -337.019      17 752.326 698.636 725.038   0.458
#>        4 -334.543      23 775.005 702.365 738.086   0.590
#> 
#> -> Best model according to BIC: 1 class
#>    print(x, columns = "all") adds AIC, CAIC, AWE, ICL, BF and cmP.
result$fit_table
#>   Classes        LL Params      AIC      BIC     CAIC      AWE     AIC3
#> 1       1 -342.1016      5 694.2032 707.2290 712.2290 745.2549 699.2032
#> 2       2 -340.0848     11 702.1695 730.8264 741.8264 814.4833 713.1695
#> 3       3 -337.0192     17 708.0384 752.3263 769.3263 881.6142 725.0384
#> 4       4 -334.5428     23 715.0856 775.0045 798.0045 949.9234 738.0856
#>        ICL    SABIC   Entropy Unreplicated           BF          cmP NoGain
#> 1 707.2290 691.4378 1.0000000        FALSE           NA 9.999925e-01  FALSE
#> 2 827.4228 696.0856 0.3032046        FALSE 7.514393e-06 7.514337e-06  FALSE
#> 3 871.4431 698.6360 0.4578761        FALSE 2.144634e-05 1.611551e-10  FALSE
#> 4 888.7272 702.3648 0.5898323        FALSE 1.189837e-05 1.917482e-15  FALSE
#>   Collapsed
#> 1     FALSE
#> 2     FALSE
#> 3     FALSE
#> 4     FALSE
result$best_k
#> [1] 1
```
