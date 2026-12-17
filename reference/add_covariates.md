# Examine Predictors of Class Membership on a Fitted Model

Asks which variables predict membership in the classes of a model you
have already chosen, by a multinomial logistic regression of the classes
on the predictors. The classes are taken exactly as fitted, so adding
predictors cannot change them; the estimates are corrected for the fact
that class membership is never known for certain (Vermunt, 2010).

## Usage

``` r
add_covariates(
  fit,
  predictors,
  correction = c("ML", "BCH", "none"),
  n_steps = c(3, 2),
  se = c("corrected", "robust", "hessian"),
  assignment = c("proportional", "modal"),
  max_iter = 1000,
  data = NULL,
  missing_predictors = c("listwise", "mean", "fiml"),
  target_class = NULL,
  confounders = NULL,
  ...,
  steps = NULL
)
```

## Arguments

- fit:

  A fitted model without predictors: from
  [`fit_mixture()`](https://pdvalencia.github.io/mixtureEM/reference/fit_mixture.md)
  (or
  [`fit_rmlca()`](https://pdvalencia.github.io/mixtureEM/reference/fit_rmlca.md),
  [`fit_lcga()`](https://pdvalencia.github.io/mixtureEM/reference/fit_lcga.md),
  [`fit_gmm()`](https://pdvalencia.github.io/mixtureEM/reference/fit_gmm.md)),
  or a model with classes above a chain of statuses: the profiles of a
  [`fit_higher_order()`](https://pdvalencia.github.io/mixtureEM/reference/fit_higher_order.md)
  fit, or the types of change of a mixture
  [`fit_lta()`](https://pdvalencia.github.io/mixtureEM/reference/fit_lta.md)
  (`n_classes >= 2` or `mover_stayer = TRUE`). The predictors then
  predict the profile (or the type of change), and the whole fitted
  model is held fixed.

- predictors:

  Covariates that predict class membership: a data frame, matrix, single
  vector or factor, with one row per case of the data the model was
  fitted to, or a formula with `data`. Factors are dummy-coded with the
  first level as reference.

- correction:

  How the third step corrects for classification error: `"ML"` (default;
  Vermunt, 2010), `"BCH"`, or `"none"`. Three-step only.

- n_steps:

  `3` (default) classifies the cases and corrects for the error; `2`
  (Bakk & Kuha, 2018) instead holds the measurement model fixed and
  estimates the class regression on the full likelihood. See "Two steps
  or three" below.

- se:

  How the standard errors are computed: `"corrected"` (default) also
  counts the uncertainty in the measurement model; `"robust"` is the
  sandwich alone; `"hessian"` the inverse observed information. See
  "Standard errors" below.

- assignment:

  How each case is placed in a class before the correction:
  `"proportional"` (default) spreads it over the classes by its
  posterior probabilities; `"modal"` puts it wholly in its most likely
  class. Proportional was at least as accurate in all 54 conditions
  Bakk, Tekle and Vermunt (2013) simulated, and clearly better when the
  classes are poorly separated; use `"modal"` to reproduce an analysis
  that assigned that way. Three-step only.

- max_iter:

  Maximum iterations for the structural estimation.

- data:

  Optional data frame to take the predictors from: `predictors` may then
  be a one-sided formula (`~ age + sex`, or `~ age * sex` for an
  interaction) or a vector of column names. A formula keeps a factor's
  dummies, or an interaction's columns, together as one term for the
  omnibus test in
  [`analytical_wald_test()`](https://pdvalencia.github.io/mixtureEM/reference/analytical_wald_test.md).

- missing_predictors:

  What to do with a case missing a predictor: `"listwise"` (default)
  leaves it out of the class regression, and
  [`print()`](https://rdrr.io/r/base/print.html) says how many (see
  [missing_data](https://pdvalencia.github.io/mixtureEM/reference/missing_data.md));
  `"mean"` completes the value; `"fiml"` keeps the case by
  full-information maximum likelihood (two-step, or three-step with
  `correction = "ML"` or `"none"`). See "Missing predictors" below.

- target_class:

  One class number of `fit`: the predictors then explain membership in
  that class against all the others together, and leave the other
  classes' sizes relative to each other alone. See "One class against
  the rest" below.

- confounders:

  The variables that decide who gets a treatment and also push people
  into a class. Giving them turns `predictors` into one observed
  treatment and the analysis into its average causal effect on the class
  shares. See "A treatment's effect on the classes" below.

- ...:

  Currently unused.

- steps:

  Old name of `n_steps`; still accepted.

## Value

A `mixture_model` with the class-membership regression attached. Use
[`summary()`](https://rdrr.io/r/base/summary.html) for odds ratios and
omnibus tests; [`coef()`](https://rdrr.io/r/stats/coef.html),
[`confint()`](https://rdrr.io/r/stats/confint.html), and
[`wald_omnibus_test()`](https://pdvalencia.github.io/mixtureEM/reference/wald_omnibus_test.md)
also apply. With `confounders`, `$treatment_effect` holds the effect:
`$proportions`, each class's share had everyone had each treatment
level; `$ate`, their differences from the reference level with
delta-method standard errors; and the diagnostics it must be read with:
`$overlap`, the range of each level's propensity within each treatment
group (a group that can hardly receive a level makes the effect an
extrapolation), `$balance`, each confounder's standardized difference
between the treatment groups before and after weighting, and `$weights`
with `$weight_summary`.

## Two steps or three

Both keep the classes the items define. The three-step classifies the
cases and corrects for the classification error. The two-step
(`n_steps = 2`, Bakk & Kuha, 2018) holds `fit`'s measurement model fixed
and estimates the class-membership regression by maximising the full
likelihood, every case's class probabilities recomputed under the joint
model at each iteration: no classification step, no correction, and
`correction` is an error. `fit` is exactly the step-1 estimate the
two-step starts from. See `n_steps` in
[`fit_mixture()`](https://pdvalencia.github.io/mixtureEM/reference/fit_mixture.md)
for what the two-step is and is not. Its standard errors carry the
step-1 uncertainty (Bakk & Kuha, 2018, eq. 5).

## Standard errors

`se = "corrected"` (the default) is the Bakk, Oberski and Vermunt (2014)
estimator, which propagates the uncertainty in the step-1 estimates as
well as the step-3 sampling variability. `se = "robust"` reports only
the latter; use it when the assigned classes are to be treated as given.
What each is under the three-step and under the two-step is in
[covariate_se](https://pdvalencia.github.io/mixtureEM/reference/covariate_se.md).
On a fit with a survey design, `"hessian"` is replaced by `"robust"`
with a message.

## One class against the rest

With `target_class`, the `predictors` move the odds of membership in
that class against all the other classes taken together ("class k vs the
rest", Collins & Lanza, 2010, sec. 6.12): the multinomial regression
with every other class's slopes fixed at zero against a reference class
that is not the target. The class is the one `fit` prints as class
`target_class`, so identify it by its item profile first. Three-step
only (`n_steps = 3`), and not on a multiple-group fit. See "One class
against the rest" in
[`fit_mixture()`](https://pdvalencia.github.io/mixtureEM/reference/fit_mixture.md).

## A treatment's effect on the classes

With `confounders` (a one-sided formula with `data`, a data frame, a
matrix or a vector; one row per case, no missing values), `predictors`
is one observed treatment of 2 to 10 groups (a numeric 0/1/2 is read as
groups), and the question changes from "do the treated tend to be in
other classes?" to "how would the class shares differ had everyone
received this treatment rather than the reference one?", its average
causal effect (Clouth, Pauws, Mols & Vermunt, 2022).

Each case is weighted by one over its propensity, its probability of the
treatment it got given the confounders, from a (multinomial) logit of
the treatment on the confounders. The weights, rescaled to mean 1,
multiply the ML step 3's contributions only, never the classification
table, which stays step 1's. Standard errors treat the weights as known
(the propensity model's own uncertainty is left out, so they run
slightly narrow). Three-step ML only, on a model from
[`fit_mixture()`](https://pdvalencia.github.io/mixtureEM/reference/fit_mixture.md)
without sampling weights or `target_class`.

On a multiple-group fit whose classes differ in size by group
(`group_effects = "both"` or `"prevalence"`), the group stays in step 3
and each group gets its own classification table. When the treatment is
the group itself, nothing more is needed. Any other treatment is
regressed on the confounders and the group, and the classes on the
treatment, the group and their product, so the treatment's effect may
differ by group. The effect printed is then each level's class shares
averaged over the groups' mix in the data (standardisation), and every
treatment level must occur in every group. When the treatment also
changes how people answer some items, see "When a predictor also acts on
the items".

## When a predictor also acts on the items

A covariate can change how people answer an item beyond what their class
implies (differential item functioning; `predictors_items` in
[`fit_mixture()`](https://pdvalencia.github.io/mixtureEM/reference/fit_mixture.md)).
Then how often a member of one class is assigned to another depends on
that covariate too, and the correction needs one classification table
per value of it. Vermunt and Magidson (2021) give the three steps: step
1 includes the covariate's direct effects on the items **and** its
effect on the classes, step 2 assigns from that model's posteriors, and
step 3 regresses the classes on the covariate with one table per value.
In code, step 1 is
`fit_mixture(..., predictors = ~ z, predictors_items = list(item3 = ~ z))`,
whose `predictors` name only covariates with direct effects, and step 3
is `add_covariates(fit, ~ z + ...)`, which detects the case and builds
the tables by itself. Clouth, Pauws and Vermunt (2023) apply it to a
treatment (`confounders`), and the printout then says that each
treatment group had its own table.

Both halves are needed. Where the covariate acts on the items in step 1
but does not predict the classes there, its direct effects take up part
of its effect on the classes and step 3's estimate is biased whatever
table it uses: `add_covariates()` warns, and refuses with `confounders`.
In simulations under Clouth et al.'s design with 200,000 cases, the two
halves together recovered the treatment's effect on the class shares
within .01, while every other combination missed by .03 to .40. Such a
step 1 is available with the ML three-step only (`n_steps = 3`,
`correction = "ML"`), without `missing_predictors = "fiml"` or
`target_class`; under `se = "corrected"` the step-1 uncertainty includes
its class regression.

## Missing predictors

Under `"listwise"` a case missing a predictor is still part of step 1
and of the classification-error table the correction inverts, because
its indicators are observed and tell us as much about that table as
anyone else's do; it is only left out of the regression of class on the
predictors, the one step that needs its predictor values. Its class
probabilities stay those of the measurement model.

Listwise deletion is the default because it does not bias the regression
when whether a predictor is missing depends on the predictor itself, a
common pattern (income left blank more often by high earners), whereas
completing the value with the mean does: it shrinks the slopes toward
zero, and the shrinkage does not go away as the sample grows. When
missingness is unrelated to anything (missing completely at random) both
rules are unbiased and the mean fill, which keeps every case, can be
somewhat more precise. When missingness depends on the class itself
neither rule is unbiased. Little (1992) sets out why deleting incomplete
cases is unbiased in a regression whose missingness depends only on the
predictors.

`"fiml"` keeps every case and gives the predictors a model of their own,
the same in every class. A case missing a predictor contributes the
average of its class term over the values that predictor could take
given the predictors the case does have, and the class regression is
estimated together with the predictors' model (Little, 1992; Ibrahim,
1990). That model has two parts. A factor or 0/1 predictor with missing
values is categorical: each combination of the levels of all such
predictors gets a probability, a multinomial logit on the other
predictors, and a case missing one of them is summed over the levels it
could have. Every other predictor is numeric: one multivariate normal
distribution, and a case missing one is averaged by Gauss-Hermite
quadrature (20 nodes for one missing predictor, 10 per predictor for
two, 7 for three; more than three in one case is refused). A factor
observed in every case stays with the numeric block, where it is only
conditioned on. At most 24 combinations of the categorical predictors
are modelled, and each must occur among the cases that observe them all.
With no predictor missing, the predictors' model drops out and the
estimates are the listwise ones exactly.

Use it when whether a predictor is missing depends on something the
model sees: an indicator, or the class itself. There, listwise deletion
biases the class-size intercepts, and the bias grows with the share
missing (Depaoli, Jia & Visser, 2025, in the same three-step setting).
In our own simulations (two classes, 15-55% of one predictor missing)
FIML's estimates stayed within a few hundredths of the truth with
confidence intervals near their nominal coverage, while listwise's
intercept was off by up to 1.3 at 55% missing. Do not use it when
missingness depends on the missing predictor's own value (income left
blank by high earners): that is the case listwise handles correctly and
FIML does not. The normal model is an assumption too; a strongly skewed
predictor that is itself missing is fitted as though it were normal (one
always observed is only conditioned on). The predictors' estimated means
and covariance are in `fit$sm$parameters$predictor_model`, the
categorical block's logits in its `categorical` element. The step-3
log-likelihood then includes the predictors' own density, so it is not
comparable with a listwise fit's.

## Why add predictors after the classes are chosen

**Why not refit with `predictors` in
[`fit_mixture()`](https://pdvalencia.github.io/mixtureEM/reference/fit_mixture.md)
instead.** Jiang, Elliott, Sammel and Wang (2016) name the failure mode
of that one-step alternative: when a covariate participates in forming
the classes, the joint models "tend to have a high chance of
artificially creating spurious mixture components to enhance predictive
accuracy for the sample that is used to derive the model," and the
apparent gain does not survive an independent validation sample. Their
simulation also found the deviance-based criteria (AIC, BIC) more
reliable for choosing the number of classes than predictive ones, which
over-selected components in pursuit of fit. `add_covariates()`'s
two-stage design – fit the measurement model first, decide on classes,
only then look at what predicts them – keeps that choice from being made
by a covariate that happens to correlate with the outcome.

**Why the classes are counted before any covariate is added.** Arch and
Nylund-Gibson (2026) went looking for conditions under which counting
classes without covariates goes wrong when items behave differently
across covariate values (differential item functioning) that the model
does not include, and largely did not find them. It was enumeration
*with* the covariates in the model, but without their direct effects on
the items, that over-extracted classes, most of all when those effects
were strong and the sample was large. That is the order this function
assumes: the number of classes is settled on the unconditional fit you
pass in. One caveat travels with the result: even the study's
"realistic" separation condition had an entropy of about .84, so how
well the advice holds for poorly separated classes is untested there.

## References

Arch, D. A. N., & Nylund-Gibson, K. (2026). Unmodeled DIF in latent
class analysis: Consequences for class enumeration. *Methods in
Psychology*, *14*, 100243.
[doi:10.1016/j.metip.2026.100243](https://doi.org/10.1016/j.metip.2026.100243)

Clouth, F. J., Pauws, S., Mols, F., & Vermunt, J. K. (2022). A new
three-step method for using inverse propensity weighting with latent
class analysis. *Advances in Data Analysis and Classification*, *16*,
351–371.
[doi:10.1007/s11634-021-00456-5](https://doi.org/10.1007/s11634-021-00456-5)

Clouth, F. J., Pauws, S., & Vermunt, J. K. (2023). Three-step latent
class analysis with inverse propensity weighting in the presence of
differential item functioning. *Structural Equation Modeling*, *30*(5),
737–748.
[doi:10.1080/10705511.2022.2161384](https://doi.org/10.1080/10705511.2022.2161384)

Vermunt, J. K., & Magidson, J. (2021). How to perform three-step latent
class analysis in the presence of measurement non-invariance or
differential item functioning. *Structural Equation Modeling*, *28*(3),
356–364.
[doi:10.1080/10705511.2020.1818084](https://doi.org/10.1080/10705511.2020.1818084)

Vermunt, J. K. (2010). Latent class modeling with covariates: Two
improved three-step approaches. *Political Analysis*, *18*(4), 450–469.
[doi:10.1093/pan/mpq025](https://doi.org/10.1093/pan/mpq025)

Bakk, Z., Oberski, D. L., & Vermunt, J. K. (2014). Relating latent class
assignments to external variables: Standard errors for correct
inference. *Political Analysis*, *22*(4), 520–540.
[doi:10.1093/pan/mpu003](https://doi.org/10.1093/pan/mpu003)

Bolck, A., Croon, M., & Hagenaars, J. (2004). Estimating latent
structure models with categorical variables: One-step versus three-step
estimators. *Political Analysis*, *12*(1), 3–27.
[doi:10.1093/pan/mph001](https://doi.org/10.1093/pan/mph001)

Bakk, Z., Tekle, F. B., & Vermunt, J. K. (2013). Estimating the
association between latent class membership and external variables using
bias-adjusted three-step approaches. *Sociological Methodology*,
*43*(1), 272–311.
[doi:10.1177/0081175012470644](https://doi.org/10.1177/0081175012470644)

Bakk, Z., & Kuha, J. (2018). Two-step estimation of models between
latent classes and external variables. *Psychometrika*, *83*(4),
871–892.
[doi:10.1007/s11336-017-9592-7](https://doi.org/10.1007/s11336-017-9592-7)

Jiang, Y., Elliott, M. R., Sammel, M. D., & Wang, N. (2016). Joint
modeling of cross-sectional health outcomes and longitudinal predictors
via mixtures of latent classes. *Statistics and Its Interface*, *9*,
183–201.

Depaoli, S., Jia, F., & Visser, M. (2025). Addressing missing data in
latent class analysis when using a three-step estimation approach.
*Structural Equation Modeling*, *32*(2), 287–303.

Ibrahim, J. G. (1990). Incomplete data in generalized linear models.
*Journal of the American Statistical Association*, *85*(411), 765–769.
[doi:10.1080/01621459.1990.10474938](https://doi.org/10.1080/01621459.1990.10474938)

Little, R. J. A. (1992). Regression with missing X's: A review. *Journal
of the American Statistical Association*, *87*(420), 1227–1237.
[doi:10.1080/01621459.1992.10476282](https://doi.org/10.1080/01621459.1992.10476282)

Sterba, S. K. (2014). Handling missing covariates in conditional mixture
models under missing at random assumptions. *Multivariate Behavioral
Research*, *49*(6), 614–632.
[doi:10.1080/00273171.2014.950719](https://doi.org/10.1080/00273171.2014.950719)

## See also

[`add_outcome()`](https://pdvalencia.github.io/mixtureEM/reference/add_outcome.md)
for distal outcomes;
[`fit_mixture()`](https://pdvalencia.github.io/mixtureEM/reference/fit_mixture.md)
to fit the unconditional model.

## Examples

``` r
set.seed(1)
items <- matrix(rbinom(300, 1, 0.5), nrow = 100)
age   <- rnorm(100)
fit   <- fit_mixture(items, n_classes = 2, measurement = "binary")
fit_cov <- add_covariates(fit, age)
#> Using 'ML' bias correction (set `correction` to override).
summary(fit_cov)
#> =========================================================
#>              STRUCTURAL MODEL SUMMARY                    
#> =========================================================
#>   Best solution  : found by 20 of 20 starts
#> Step 1 n           : 100 (complete)
#> Step 3 n           : 100 (complete)
#> (What these counts mean: ?missing_data)
#> 
#> CATEGORICAL LATENT VARIABLE REGRESSION (CLASS PREDICTORS)
#> Reference Class: 1
#> Standard errors: Bakk-Oberski-Vermunt corrected (robust step 3, hessian step 1)
#> ---------------------------------------------------------
#>                               OR         [95% CI]         P-Value
#> 
#> Class 2 ON
#>   Intercept                0.761  [    0.041,    13.988]     0.854
#>   age                      0.929  [    0.387,     2.229]     0.869
#> =========================================================

# The same covariate named in a formula against its data frame
df <- data.frame(age = age, sex = rbinom(100, 1, 0.5))
fit_cov2 <- add_covariates(fit, ~ age + sex, data = df)
#> Using 'ML' bias correction (set `correction` to override).
```
