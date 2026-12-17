# Growth Mixture Modeling

Finds groups of cases that follow different average curves over time on
a repeated outcome, while letting each case vary around its own group's
curve. This is the growth mixture model (GMM) of Muthen & Shedden
(1999). The outcome can be continuous or binary (`family`), and several
outcomes measured at the same occasions can be modelled together. With
`random_effects = "none"` every case sits on its class's curve, which is
latent class growth analysis;
[`fit_lcga()`](https://pdvalencia.github.io/mixtureEM/reference/fit_lcga.md)
fits that directly.

## Usage

``` r
fit_gmm(
  indicators,
  n_classes = 2,
  times = NULL,
  degree = 1,
  random_effects = c("intercept_slope", "intercept", "none", "all"),
  psi = c("equal", "variances", "free"),
  residual = c("occasion", "constant"),
  residual_equal = TRUE,
  residual_covariances = NULL,
  covariances_equal = NULL,
  time_scores = NULL,
  layout = c("time_major", "item_major"),
  id = NULL,
  time = NULL,
  item = NULL,
  time_labels = NULL,
  predictors = NULL,
  growth_predictors = NULL,
  growth_predictors_equal = TRUE,
  fix = NULL,
  second_order = NULL,
  family = c("gaussian", "binomial"),
  n_quadrature = 30,
  ...,
  indicator = NULL
)
```

## Arguments

- indicators:

  The repeated outcome: a wide matrix or data frame with one column per
  occasion, an n by 1 by times array, or a long data frame with `id` and
  `time`. For several outcomes, a wide matrix with one column per
  outcome and occasion in the order `layout` gives, named like
  `"dep_1"`, `"anx_1"`, ... so the outcomes are called `"dep"` and
  `"anx"`; an n by outcomes by times array; or a long data frame with
  one column per outcome.

- n_classes:

  Number of trajectory classes.

- times:

  Number of occasions. Required for wide input; read from the data
  otherwise.

- degree:

  Degree of the polynomial in time: `1` for a straight line (intercept
  and slope), `2` for a quadratic, and so on. Each degree needs one more
  occasion: three for a line, four for a quadratic, five for a cubic
  (Berlin et al., 2014, p. 191).

- random_effects:

  Which growth factors vary within a class:

  - `"intercept_slope"` (default): the intercept and the linear slope,
    the standard growth mixture model. Cases in a class differ in where
    they start and in how fast they change.

  - `"intercept"`: the intercept only. Cases start at different levels
    but change in parallel.

  - `"none"`: no within-class variation, which is latent class growth
    analysis, the same fit
    [`fit_lcga()`](https://pdvalencia.github.io/mixtureEM/reference/fit_lcga.md)
    returns.

  - `"all"`: every growth factor, including a quadratic or higher term.

  With several outcomes a keyword applies to each outcome's curve. Or
  name the random growth factors one by one, as
  `c("intercept_DEP", "linear_DEP", "intercept_ANX")`; a factor left out
  has no variance, so every case in a class shares it.

- psi:

  How the growth-factor covariance \\\Psi\\ may differ across classes:
  `"equal"` (the default), `"variances"` (class-specific variances,
  shared covariances) or `"free"`. See "Equal or class-specific
  covariances".

- residual:

  Whether the residual variances are `"occasion"`-specific (the default)
  or `"constant"` across occasions.

- residual_equal:

  Hold the residual variances equal across classes (`TRUE`, the
  conventional default). See also "The variance prior".

- residual_covariances:

  Residual covariances to estimate: `NULL` (the default) for none;
  `"occasion"` for every pair of outcomes measured at the same occasion;
  one pair of data columns, as `c("DEP@T3", "DEP@T4")` or
  `"DEP@T3 with DEP@T4"`; or a list of these. Columns are named
  `"<outcome>@<occasion>"`, as `colnames(fit$data)` shows them. Needs
  `residual = "occasion"`. If the estimated residual covariance is not
  positive definite (the fit only needs each class's total covariance to
  be), a warning says so.

- covariances_equal:

  Hold the residual covariances named by `residual_covariances` equal
  across classes (`TRUE`) or not (`FALSE`). `NULL`, the default, follows
  `residual_equal`.

- time_scores:

  The value of time at each occasion. Defaults to
  `0, 1, ..., times - 1`, which makes the intercept the level at the
  first occasion. Give the actual measurement times when the occasions
  are unequally spaced.

- layout:

  For wide input with a three-dimensional array or several columns per
  occasion, whether columns run `"time_major"` (every outcome at
  occasion 1, then at occasion 2, ...) or `"item_major"`.

- id, time:

  For long input, the case and occasion identifiers, as column names or
  vectors.

- item:

  For long input, the column holding the outcome.

- time_labels:

  Optional display labels for the occasions.

- predictors:

  Optional predictors of class membership, as in
  [`fit_mixture()`](https://pdvalencia.github.io/mixtureEM/reference/fit_mixture.md).

- growth_predictors:

  Optional covariates on the growth factors themselves, a vector, matrix
  or data frame with one row per case. They are estimated together with
  the trajectories whatever `n_steps` says, and must be complete: remove
  or impute cases missing a covariate first. See "Covariates on the
  growth factors".

- growth_predictors_equal:

  Hold the growth-factor regressions equal across classes (`TRUE`, the
  conventional default). `FALSE` asks whether a covariate matters
  differently in different trajectory groups.

- fix:

  Optional data frame of parameters to hold at a value or equal to each
  other, one row per parameter, in the names
  [`growth_estimates()`](https://pdvalencia.github.io/mixtureEM/reference/growth_estimates.md)
  prints. See "Fixing and tying parameters".

- second_order:

  `NULL` (the default), or, with several outcomes measured at the same
  occasions, `"curve_of_factors"` (growth in a factor the outcomes
  measure at each occasion) or `"factor_of_curves"` (growth factors the
  outcomes' own curves share). See "Second-order growth".

- family:

  Required: `"gaussian"` for a continuous outcome, `"binomial"` for a
  0/1 outcome modelled on the logit scale (see "A binary outcome").
  There is no default, because the outcome's distribution is the model's
  most consequential choice.

- n_quadrature:

  `family = "binomial"` only: how many quadrature nodes to use over the
  random effects (default 30). Raise it when the fit warns that the
  check at `n_quadrature + 10` differs. See "A binary outcome".

- ...:

  Further arguments passed to
  [`fit_mixture()`](https://pdvalencia.github.io/mixtureEM/reference/fit_mixture.md),
  such as `outcome` and its companions, `n_init`, `random_state`,
  `weights`, `strata` or `cluster`.

- indicator:

  Old name of `indicators`; still accepted.

## Value

An object of class `c("gmm", "mixture_model")`, so every function that
reads a
[`fit_mixture()`](https://pdvalencia.github.io/mixtureEM/reference/fit_mixture.md)
fit reads this one. Read the curves with
[`growth_estimates()`](https://pdvalencia.github.io/mixtureEM/reference/growth_estimates.md)
(growth-factor means, variances and residual variances, with standard
errors) and [`plot()`](https://rdrr.io/r/graphics/plot.default.html).
The fit also carries `$growth`: the design matrix, time scores, each
class's growth-factor means and covariance, the fitted class
trajectories, the residual variances and, with `growth_predictors`,
`$growth$coefficients`, one growth-factor-by-covariate matrix per class.

## The model

For a continuous outcome, \$\$y_i \mid c_i = k \sim N(\Lambda
(\alpha_k + \Gamma_k x_i),\\ \Lambda_r \Psi_k \Lambda_r' +
\Theta_k),\$\$ where \\\Lambda\\ is the polynomial design in time,
\\\alpha_k\\ the growth-factor means of class \\k\\, \\\Psi_k\\ the
covariance of the growth factors that vary within a class, and
\\\Theta_k\\ the residual covariance: diagonal (the residual variances)
unless `residual_covariances` frees some of its cells. \\\Gamma_k\\ is
there only with `growth_predictors`. For a continuous outcome the random
effects integrate out exactly, so no numerical integration is needed.

## What the classes may differ in

Applied papers usually name a growth mixture model by what the classes
may differ in, and Ram and Grimm (2009, pp. 569-570) give three levels.
*Means*, where classes differ in mean change only, is `psi = "equal"`,
the default. *Means + Covs*, where classes also differ in how much cases
vary within them, is `psi = "free"`, or `psi = "variances"` when only
the growth-factor variances differ. The residual variances are a
separate switch, `residual_equal = FALSE`, and should not be merged with
it. *Means + Covs + Pattern*, where classes differ in the shape of
change as well, would need class-specific time scores; `fit_gmm()`
builds one design for every class, so that level is not available.

## GMM or LCGA

[`fit_lcga()`](https://pdvalencia.github.io/mixtureEM/reference/fit_lcga.md)
fixes the growth-factor variances at zero, so every case in a class sits
on that class's curve up to occasion-level noise. LCGA is the more
parsimonious model and, in criminology especially, often the preferred
one; GMM is the more realistic and is what developmental psychology and
epidemiology usually publish. The two are nested, so the choice can be
made on BIC.

## Covariates on the growth factors

`growth_predictors` shift a case's own growth factors *within* its
class, answering "who, in this trajectory group, starts higher or grows
faster?". That is a different question from `predictors`, which asks who
is *in* the group. The two can be asked together, and are then estimated
in one pass. With covariates present, \\\alpha_k\\ is the growth-factor
*intercept* rather than its mean, and the reported trajectory is
evaluated at the sample means of the covariates.

## Several outcomes

Give several outcomes measured at the same occasions (depression,
anxiety and hostility at each wave, say) and each gets its own growth
curve, fitted jointly: the classes are defined by all the curves at
once, and the growth factors of every outcome share one covariance
\\\Psi\\, so a case's starting level on one outcome can go with its rate
of change on another. This is the multivariate, or parallel-process,
growth mixture model (Wickrama et al., 2022, ch. 9).

The growth factors are named `"<factor>_<outcome>"` (`"intercept_DEP"`,
`"linear_DEP"`, ...), the outcomes taking their names from the columns.
Residuals of two outcomes measured at the same occasion usually share
occasion-specific influences, which `residual_covariances = "occasion"`
lets them carry. Everything else works as for one outcome: `psi`,
`residual_equal` and `covariances_equal` let the covariances differ by
class, `growth_predictors` regress every outcome's growth factors, and
`fix` holds named (co)variances such as `"linear_DEP"` or
`"intercept_DEP with intercept_ANX"` at a value in one class.

## A binary outcome

With `family = "binomial"` the outcome is 0/1 and the trajectory is a
curve in its log-odds, \$\$\mathrm{logit}\\P(y\_{it} = 1 \mid c_i = k,
b_i) = \Lambda_t (\alpha_k + b_i), \qquad b_i \sim N(0, \Psi_k),\$\$ so
cases in a class differ in where their log-odds start and how fast they
change. There is no residual variance (on the logit scale it is fixed).
The random effects no longer integrate out exactly, so each class's
likelihood is computed by Gauss-Hermite quadrature (see `n_quadrature`)
and maximised by EM (Bock & Aitkin, 1981). With
`random_effects = "none"` use
[`fit_lcga()`](https://pdvalencia.github.io/mixtureEM/reference/fit_lcga.md)`(family = "binomial")`.
A binary model takes one outcome and a `random_effects` keyword;
`residual` and `residual_equal` do not apply, and `psi = "variances"`
allows at most two random effects.

The reported trajectory is the probability averaged over the random
effects: the share of the class expected to answer 1 at each occasion,
which is what the observed class means estimate.
`fit$growth$fitted_at_mean` holds the probability at the class's mean
growth factors instead, which is lower than the average where it is
above one half and higher where it is below. `growth_predictors` enter
the log-odds as \\\Lambda_t (\alpha_k + \Gamma_k x_i + b_i)\\, and both
trajectories are then reported at the covariates' sample means.

A class whose cases all answer exactly as its curve predicts (all 1
early and all 0 late, say) has no finite maximum: its curve keeps
steepening towards a step. Its log-odds are then held within 37 in
absolute value at the curve's anchor occasions (the first and last for a
straight line), where the probability is already 1 to machine precision.
Such a class describes a near-deterministic group rather than a precise
curve, and its slope has no finite standard error. Because the hold is
on the curve's ends, a class that jumps from all 0 to all 1 between two
occasions cannot jump sharply: with time scores 0 to 6 and the jump
right after the first occasion, its probability one occasion later stops
near .985 where the data say 1. That is a boundary of the model, not a
failure to converge.

**Quadrature accuracy.** With one random effect `n_quadrature` is the
number of nodes. With two or more, the nodes are laid along each class's
principal axes of the random effects, each axis getting
`2 * n_quadrature / 3` nodes per unit of the log-odds standard deviation
it carries (at least `n_quadrature / 10`), within `n_quadrature^q` nodes
in all for q random effects. The default, 30, puts the log-likelihood
within about 0.003 of its limit at growth-factor variances up to 6 on
the logit scale, and usually within 0.0005. Every fit is rescored at
`n_quadrature + 10` (`fit$growth$quadrature_check`), and a warning says
so when the two differ by more than 0.01; refit with a larger
`n_quadrature` then.

## Equal or class-specific covariances

`psi = "equal"` holds the growth-factor covariance equal across classes,
`"free"` estimates it in each class, and `"variances"` sits between
them, with class-specific variances and shared covariances. With a
single random effect, `"variances"` is the same model as `"free"`.

Equality is the better default in practice as well as by convention: it
is what BIC typically selects, and a class-specific \\\Psi\\ is where
growth mixture models most often produce a negative variance. It has a
cost, though: simulation work reported by Lee et al. (2023, p. 651)
finds that equality restrictions on the growth-factor variances and
covariances "could result in the over-extraction of latent classes and
biased parameter estimates". The within-class variation the constraint
will not let differ between classes has to go somewhere, and an extra
class is where it goes. Where the number of classes is itself the
finding, fit both and report which was used. A collapsed class (see
"Starts set aside") is more likely under `"free"`: the two are sides of
one trade-off between a realistic model and an estimable one.

\\\Psi\\ is estimated without bounds. The likelihood depends on it only
through each class's covariance of the repeated measures, \\\Sigma_k =
\Lambda \Psi_k \Lambda' + \Theta_k\\, so the maximum can lie at a
negative variance or a correlation beyond \\\pm 1\\ while every
\\\Sigma_k\\ stays valid. Such a fit is reported as estimated, with a
warning naming the class and the value; its log-likelihood and BIC are
valid, but the value is not a variance or a correlation. Under `"equal"`
or `"variances"` it usually means the classes' covariances differ (try
`"free"`); under `"free"`, that a variance is truly zero.

## The variance prior

Under the default priors (`bayes_constants`, see
[`fit_mixture()`](https://pdvalencia.github.io/mixtureEM/reference/fit_mixture.md))
a single outcome's covariance over the occasions carries a variance
prior: each class gains `variances / K` pseudo-cases, each occasion
centred on its own observed variance (the penalty of Chen, Tan and
Zhang, 2008, applied to the whole covariance the growth factors and
residuals imply). It keeps a class's covariance from collapsing onto a
few cases. With `bayes_constants = list(variances = 0)` the fit is plain
maximum likelihood.

## Fixing and tying parameters

`fix` is a data frame with columns `parameter`, `item`, `class`, and
`value` or `label`, one row per parameter, named as
[`growth_estimates()`](https://pdvalencia.github.io/mixtureEM/reference/growth_estimates.md)
prints them. A row with `class` missing (or no `class` column) stands
for every class.

`"growth_mean"` rows name a growth factor (`item = "linear"`) in a
class; `"residual_variance"` rows name an occasion as printed (`"T3"`,
or the column with several outcomes). Either takes a `value` (fixed
there) or a `label`: rows sharing a label are one parameter, so two rows
labelled `"s"` for classes 1 and 2 give those classes one slope mean,
and residual variances labelled alike are equal across those occasions.
While the residual variances are shared by the classes
(`residual_equal = TRUE`) their rows name no class. With these rows the
classes keep the numbering the table gives them rather than being
ordered by size. They need `residual = "occasion"` for residual
variances and are not available with `growth_predictors` or
`family = "binomial"`.

`"growth_variance"` and `"growth_covariance"` rows (a growth factor, or
a pair such as `"intercept with linear"`) take a `value` in a class.
Fixing every variance of one class at zero gives a class with no
variation around its own trajectory beside classes that have some (a
partially constrained growth mixture); a variance fixed at zero needs
its covariances fixed at zero too. Elements not fixed follow `psi`.
Classes are numbered by size after fitting and the fixed values move
with their class; `fit$growth$fix` shows where they ended. Fixed values
have no standard error, and
[`blrt()`](https://pdvalencia.github.io/mixtureEM/reference/blrt.md)
refuses such a fit. With a binary outcome these rows need random effects
and `psi = "equal"` or `"free"`.

## Second-order growth

With several outcomes measured at the same occasions, `second_order`
fits a second-order growth mixture (Hancock, Kuo & Lawrence, 2001;
Wickrama, Lee, O'Neal & Lorenz, 2022, ch. 9):

- `"curve_of_factors"`: a factor at each occasion, measured by the
  outcomes, and the classes' growth in those factors. The first outcome
  sets the factor's scale (loading 1, intercept 0); every other
  outcome's loading and intercept are the same at every occasion, so the
  factor means the same thing at each one. Each occasion factor has its
  own residual variance.

- `"factor_of_curves"`: a growth curve for each outcome, and growth
  factors the outcomes share. Each outcome's intercept and slope load on
  the shared intercept and slope with one loading per outcome (1 for the
  first), have their own intercepts (0 for the first outcome) and covary
  with each other within the outcome.

The shared growth factors' means differ by class; `psi` says how their
covariance is held across classes, and `random_effects` (a keyword)
which of them vary within a class (`"none"` gives the latent class
growth version). Everything else is shared by the classes.
`residual_covariances` frees residual covariances between the data's
columns as usual. Class predictors work as for any growth mixture:
`predictors` with `n_steps = 1` in one step, or
[`add_covariates()`](https://pdvalencia.github.io/mixtureEM/reference/add_covariates.md)
and
[`add_outcome()`](https://pdvalencia.github.io/mixtureEM/reference/add_outcome.md)
on the fitted model in three.

With `"curve_of_factors"`, `constraints` (passed through `...`) regroups
single cells: a data frame with one row per cell, columns `parameter`
(`"intercept"`, `"loading"` or `"variance"`, the residual variance),
`item` (a column of the data, such as `"ANX@T1"`), and either `value`
(the cell is fixed there) or `label`. A labelled cell leaves its default
group (its outcome's one intercept or loading, or its column's own
variance) and joins the cells with the same label: one labelled row
frees a single occasion's intercept (partial invariance), three rows
with one label hold three residual variances equal. The rows name no
class, since these parameters are shared by every class.

With `"factor_of_curves"`, `constraints` takes `"variance"` rows as
above, and `"factor_covariance"` rows naming an outcome (such as
`item = "ANX"`) with `value = 0`: that outcome's own intercept and slope
then covary only through the shared growth factors.

Not supported with `second_order`: `growth_predictors`, `fix`,
`covariances_equal`, random effects named one by one,
`residual_equal = FALSE`, `residual = "constant"` and
`family = "binomial"`.

## Starts set aside

A class with its own variances (`psi` or the residual variances free by
class) can collapse onto cases that share one score, such as a scale's
floor, and such a start outscores every meaningful solution while
describing the ties rather than a subgroup (the likelihood of a mixture
of normals is unbounded; Kiefer & Wolfowitz, 1956; Day, 1969). The
search sets aside any start that ends with more than 90% of a class on
one value of an occasion and reports the best of the others (McLachlan &
Peel, 2000, ch. 3); [`print()`](https://rdrr.io/r/base/print.html) says
how many were set aside. The rule is the same in every model the package
fits, and the remedies are in
[`fit_mixture()`](https://pdvalencia.github.io/mixtureEM/reference/fit_mixture.md)'s
"Collapsed variances and the spike check". Only when every start ends
that way is such a point reported, with a warning.

## Cautions

Classes will be found whether or not there are groups to find: a skewed
or otherwise non-normal outcome can be fitted by extra classes that are
not subgroups of anyone (Jung & Wickrama, 2008, p. 305; Lee et al.,
2023, p. 652, both citing Bauer & Curran, 2003). And as Ram and Grimm
put it (p. 574), "groups and differences among groups will be found; but
whether they represent true processes that generated the data is
unknown". The remedies they name are replication on new data and
checking that class membership relates to other measured variables in
the ways theory predicts.

## References

Bock, R. D., & Aitkin, M. (1981). Marginal maximum likelihood estimation
of item parameters: Application of an EM algorithm. *Psychometrika*,
*46*(4), 443-459.
[doi:10.1007/BF02293801](https://doi.org/10.1007/BF02293801)

Muthen, B., & Shedden, K. (1999). Finite mixture modeling with mixture
outcomes using the EM algorithm. *Biometrics*, *55*(2), 463-469.

Berlin, K. S., Parra, G. R., & Williams, N. A. (2014). An introduction
to latent variable mixture modeling (part 2): Longitudinal latent class
growth analysis and growth mixture models. *Journal of Pediatric
Psychology*, *39*(2), 188-203.
[doi:10.1093/jpepsy/jst085](https://doi.org/10.1093/jpepsy/jst085)

Bauer, D. J., & Curran, P. J. (2003). Distributional assumptions of
growth mixture models: Implications for overextraction of latent
trajectory classes. *Psychological Methods*, *8*(3), 338-363.
[doi:10.1037/1082-989X.8.3.338](https://doi.org/10.1037/1082-989X.8.3.338)

Chen, J., Tan, X., & Zhang, R. (2008). Inference for normal mixtures in
mean and variance. *Statistica Sinica*, *18*(2), 443-465.

Day, N. E. (1969). Estimating the components of a mixture of normal
distributions. *Biometrika*, *56*(3), 463-474.

Hancock, G. R., Kuo, W.-L., & Lawrence, F. R. (2001). An illustration of
second-order latent growth models. *Structural Equation Modeling*,
*8*(3), 470-489.
[doi:10.1207/S15328007SEM0803_7](https://doi.org/10.1207/S15328007SEM0803_7)

Kiefer, J., & Wolfowitz, J. (1956). Consistency of the maximum
likelihood estimator in the presence of infinitely many incidental
parameters. *The Annals of Mathematical Statistics*, *27*(4), 887-906.

McLachlan, G. J., & Peel, D. (2000). *Finite Mixture Models*. Wiley.

Jung, T., & Wickrama, K. A. S. (2008). An introduction to latent class
growth analysis and growth mixture modeling. *Social and Personality
Psychology Compass*, *2*(1), 302-317.
[doi:10.1111/j.1751-9004.2007.00054.x](https://doi.org/10.1111/j.1751-9004.2007.00054.x)

Lee, T. K., Wickrama, K. A. S., & O'Neal, C. W. (2023). An introduction
to growth mixture models (GMM). In *International Encyclopedia of
Education* (4th ed., Vol. 14, pp. 646-655). Elsevier.
[doi:10.1016/B978-0-12-818630-5.10076-4](https://doi.org/10.1016/B978-0-12-818630-5.10076-4)

McLachlan, G., & Peel, D. (2000). *Finite Mixture Models*. Wiley.
[doi:10.1002/0471721182](https://doi.org/10.1002/0471721182)

Ram, N., & Grimm, K. J. (2009). Growth mixture modeling: A method for
identifying differences in longitudinal change among unobserved groups.
*International Journal of Behavioral Development*, *33*(6), 565-576.
[doi:10.1177/0165025409343765](https://doi.org/10.1177/0165025409343765)

Wickrama, K. A. S., Lee, T. K., O'Neal, C. W., & Lorenz, F. O. (2022).
*Higher-order growth curves and mixture modeling with Mplus: A practical
guide* (2nd ed.). Routledge.
[doi:10.4324/9781003158769](https://doi.org/10.4324/9781003158769)

## See also

[`fit_lcga()`](https://pdvalencia.github.io/mixtureEM/reference/fit_lcga.md)
for the no-random-effects version and
[`fit_rmlca()`](https://pdvalencia.github.io/mixtureEM/reference/fit_rmlca.md)
for trajectory classes with no growth curve at all.

## Examples

``` r
# \donttest{
# Simulated data: two groups, one starting higher and growing faster,
# measured at four occasions; cases vary around their group's line.
set.seed(1)
n <- 400
cls <- rbinom(n, 1, 0.5)
icept <- ifelse(cls == 1, 3, 1) + rnorm(n, 0, 1)
slope <- ifelse(cls == 1, 1.0, 0.2) + rnorm(n, 0, 0.4)
y <- outer(icept, rep(1, 4)) + outer(slope, 0:3) + matrix(rnorm(n * 4, 0, 0.7), n, 4)
fit <- fit_gmm(y, times = 4, n_classes = 2, family = "gaussian",
               n_init = 10, random_state = 1)
fit                     # class sizes and fit criteria
#> 
#> =========================================================
#>              GROWTH MIXTURE MODEL
#> =========================================================
#> Occasions          : 4 (time scores 0, 1, 2, 3)
#> Trajectory         : linear
#> Random effects     : intercept, linear
#> 
#> GROWTH FACTOR MEANS
#>         intercept linear
#> Class 1     1.017  0.180
#> Class 2     2.951  0.998
#> 
#> GROWTH FACTOR (CO)VARIANCE (held equal across classes)
#>           intercept linear
#> intercept     1.189  0.005
#> linear        0.005  0.191
#> 
#> RESIDUAL VARIANCE (held equal across classes)
#>             T1    T2    T3    T4
#> Variance 0.514 0.545 0.584 0.357
#> 
#> FITTED TRAJECTORY (mean)
#>            T1    T2    T3    T4
#> Class 1 1.017 1.197 1.377 1.557
#> Class 2 2.951 3.949 4.946 5.944
#> =========================================================
#>                   LATENT MIXTURE MODEL                   
#> =========================================================
#> Classes Estimated  : 2
#> Estimation Method  : 1-step
#> Converged          : TRUE (in 48 iterations)
#> Observations       : 400 (complete)
#> ---------------------------------------------------------
#>   Log-Likelihood : -2598.63
#>   Parameters     : 12
#>   AIC            : 5221.25
#>   BIC            : 5269.15
#>   SABIC          : 5231.07
#>   Rel. Entropy   : 0.6338
#>   Best solution  : found by 4 of 4 starts that ran to convergence (of 10 requested)
#> ---------------------------------------------------------
#> Class Weights (Sizes):
#>   Class 1: 54.57%
#>   Class 2: 45.43%
#> =========================================================
#> Type summary(model) for structural parameters or measurement_summary(model) for item parameters.
growth_estimates(fit)   # growth-factor means (rows 1-4) and the rest
#>            parameter                  item class    estimate         se
#> 1        growth_mean             intercept     1 1.017251819 0.11680230
#> 2        growth_mean             intercept     2 2.950874265 0.13854361
#> 3        growth_mean                linear     1 0.179812988 0.05280159
#> 4        growth_mean                linear     2 0.997802210 0.05352489
#> 5    growth_variance             intercept     1 1.189027086 0.20103557
#> 6    growth_variance             intercept     2 1.189027086 0.20103557
#> 7    growth_variance                linear     1 0.190928424 0.03332181
#> 8    growth_variance                linear     2 0.190928424 0.03332181
#> 9  growth_covariance intercept with linear     1 0.005495834 0.04114280
#> 10 growth_covariance intercept with linear     2 0.005495834 0.04114280
#> 11 residual_variance                    T1     1 0.513696598 0.07769265
#> 12 residual_variance                    T1     2 0.513696598 0.07769265
#> 13 residual_variance                    T2     1 0.545259868 0.05071350
#> 14 residual_variance                    T2     2 0.545259868 0.05071350
#> 15 residual_variance                    T3     1 0.584181846 0.05584566
#> 16 residual_variance                    T3     2 0.584181846 0.05584566
#> 17 residual_variance                    T4     1 0.357089102 0.07231526
#> 18 residual_variance                    T4     2 0.357089102 0.07231526
#> 19            fitted                    T1     1 1.017251819 0.11680230
#> 20            fitted                    T1     2 2.950874265 0.13854361
#> 21            fitted                    T2     1 1.197064808 0.12342819
#> 22            fitted                    T2     2 3.948676475 0.14314781
#> 23            fitted                    T3     1 1.376877796 0.14967390
#> 24            fitted                    T3     2 4.946478685 0.16588576
#> 25            fitted                    T4     1 1.556690784 0.18747280
#> 26            fitted                    T4     2 5.944280894 0.20068558
#> 27       class_logit            log(p1/p2)     1 0.183229865 0.15752673
#>             z       p_value
#> 1   8.7091759  3.060919e-18
#> 2  21.2992446 1.153665e-100
#> 3   3.4054464  6.605599e-04
#> 4  18.6418371  1.471010e-77
#> 5   5.9145109  3.328631e-09
#> 6   5.9145109  3.328631e-09
#> 7   5.7298339  1.005290e-08
#> 8   5.7298339  1.005290e-08
#> 9   0.1335795  8.937351e-01
#> 10  0.1335795  8.937351e-01
#> 11  6.6119072  3.793998e-11
#> 12  6.6119072  3.793998e-11
#> 13 10.7517692  5.813567e-27
#> 14 10.7517692  5.813567e-27
#> 15 10.4606483  1.309565e-25
#> 16 10.4606483  1.309565e-25
#> 17  4.9379492  7.894838e-07
#> 18  4.9379492  7.894838e-07
#> 19  8.7091759  3.060919e-18
#> 20 21.2992446 1.153665e-100
#> 21  9.6984713  3.060495e-22
#> 22 27.5846096 1.702345e-167
#> 23  9.1991844  3.606770e-20
#> 24 29.8185850 2.243514e-195
#> 25  8.3035556  1.010411e-16
#> 26 29.6198701 8.291218e-193
#> 27  1.1631668  2.447618e-01
plot(fit)               # the class trajectories

# }
```
