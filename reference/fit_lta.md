# Latent Transition Analysis

How common is each status, and how do people move between statuses over
time? Fits a latent transition model: each person occupies a latent
*status* at each occasion, measured by the same indicators every time,
and may move between statuses from one occasion to the next. Where
[`fit_rmlca()`](https://pdvalencia.github.io/mixtureEM/reference/fit_rmlca.md)
assigns a person one class for the whole study, `fit_lta()` estimates
both the prevalence of each status and the *incidence of change* between
them (Collins & Lanza, 2010, ch. 7).

Three things are estimated:

- status prevalences:

  how common each status is at the first occasion;

- transition probabilities:

  the chance of moving from each status to each other status, as a
  square table read from row (earlier occasion) to column (later
  occasion). There is one table per pair of adjacent occasions unless
  `transition_invariance` restricts them;

- item parameters:

  what people in each status tend to answer, which is what gives the
  statuses their meaning.

Cases with individual items or whole occasions missing are kept in the
analysis rather than dropped.

## Usage

``` r
fit_lta(
  indicators,
  n_statuses = 2,
  times = NULL,
  measurement,
  measurement_invariance = c("full", "none", "partial"),
  invariant_items = NULL,
  invariant_statuses = NULL,
  invariant_params = NULL,
  constraints = NULL,
  transition_invariance = c("none", "full", "slopes"),
  forbidden_transitions = NULL,
  n_classes = 1,
  mover_stayer = FALSE,
  tie_initial_status = FALSE,
  random_intercept = c("none", "continuous", "binary"),
  n_quadrature = 15,
  n_ri = 2,
  layout = c("time_major", "item_major"),
  id = NULL,
  time = NULL,
  items = NULL,
  item_names = NULL,
  time_labels = NULL,
  weights = NULL,
  weight_type = c("sampling", "frequency"),
  strata = NULL,
  cluster = NULL,
  n_init = 20,
  refine = TRUE,
  refine_from = NULL,
  max_iter = 1000,
  n_cores = .default_n_cores(),
  tol = 1e-08,
  smoothing = 1,
  random_state = NULL,
  order_by_size = TRUE,
  se = TRUE,
  predictors_initial = NULL,
  predictors_transition = NULL,
  predictors_items = NULL,
  predictors_items_by_status = NULL,
  predictors_random_intercept = NULL,
  n_steps = 1,
  transition_effects = c("common", "by_origin"),
  target_status = NULL,
  group = NULL,
  group_effects = c("both", "initial", "transitions", "none"),
  bayes_constants = NULL,
  correction = c("ML", "BCH", "none"),
  assignment = c("proportional", "modal"),
  distal = NULL,
  distal_on = c("last", "chain", "both", "path"),
  distal_variances = NULL,
  missing_predictors = c("listwise", "mean"),
  residual_associations = NULL,
  associations_equal = TRUE,
  residual_covariances = NULL,
  covariances_equal = NULL,
  ...,
  standard_errors = NULL
)
```

## Arguments

- indicators:

  The repeated indicators, in any format accepted by
  [`fit_rmlca()`](https://pdvalencia.github.io/mixtureEM/reference/fit_rmlca.md):
  a wide matrix, a three-dimensional array, or a long data frame with
  `id` and `time`.

- n_statuses:

  Number of latent statuses: one number for every occasion, or one per
  occasion when the occasions differ (`c(5, 4, 5)`). See "A different
  number of statuses at each occasion".

- times:

  Integer. Number of occasions. Required for wide input.

- measurement:

  Measurement model for one occasion's items: `"binary"`,
  `"categorical"`, `"ordinal"`, `"continuous"`, or a named list for a
  mixed block, mapping each type to one occasion's items by position or
  by name (`list(binary = 1:3, continuous = 4:5)`). See "Measurement
  types".

- measurement_invariance:

  Whether the item parameters are held equal across occasions: `"full"`
  (the default), `"none"`, or `"partial"` for the items in
  `invariant_items` or the statuses in `invariant_statuses`. See
  "Measurement invariance across occasions".

- invariant_items:

  Items held equal across occasions when
  `measurement_invariance = "partial"`, given by name or position.

- invariant_statuses:

  Statuses held equal across occasions when
  `measurement_invariance = "partial"`, the others estimated at each
  occasion: partial invariance by status rather than by item (Johnson,
  2021). Not available with a mixed measurement block.

- invariant_params:

  For continuous items with `invariant_statuses`: which of a tied
  status's parameters are held equal, `"means"` alone (the variances
  estimated at each occasion) or `c("means", "covariances")` (the
  default, both).

- constraints:

  Equalities and fixed values cell by cell, for a model the shortcuts
  above cannot write: a data frame with one row per (occasion, item,
  status). See "Cell-by-cell constraints".

- transition_invariance:

  Whether the transition probabilities are held equal across occasions.
  `"none"` (the default) estimates a separate table for each pair of
  adjacent occasions; `"full"` shares one table throughout; `"slopes"`,
  only with `predictors_transition`, shares the covariate slopes but not
  the intercepts. See "Is change constant over time?".

- forbidden_transitions:

  Transitions that are impossible by design, as in a stage-sequential
  process where people cannot move backwards: a \\K \times K\\ logical
  or 0/1 matrix with `TRUE`/`1` marking a forbidden move, or a list of
  one matrix per pair of adjacent occasions. Forbidden cells are fixed
  at zero and cost no parameter (Collins & Lanza, sec. 7.10). With
  `predictors_transition`, only whole destinations (every move into a
  status) can be forbidden.

- n_classes:

  Number of latent classes *above* the chain. The default of 1 is the
  ordinary latent transition model; more gives a mixture latent Markov
  model. See "Mixture and mover-stayer models".

- mover_stayer:

  If `TRUE`, the **last** latent class is a "stayer" class that never
  changes status (Vermunt, 2004). Implies `n_classes = 2` unless more
  are asked for.

- tie_initial_status:

  For a mover-stayer fit, hold the occasion-1 status distribution equal
  across the latent classes instead of estimating one per class. Default
  `FALSE`.

- random_intercept:

  Add a random intercept to the measurement model (Muthen & Asparouhov,
  2022), a person-level tendency to endorse items that ordinary LTA
  would mistake for status separation and stability. `"none"` (the
  default), `"continuous"` (a normal factor) or `"binary"` (`n_ri`
  discrete intercept classes). See "Random intercept".

- n_quadrature:

  Number of Gauss-Hermite nodes for `random_intercept = "continuous"`.
  Default 15, a starting point to check rather than a settled answer;
  see "Random intercept".

- n_ri:

  Number of discrete intercept classes for
  `random_intercept = "binary"`. Default 2, Muthen & Asparouhov's own
  case.

- layout, id, time, items, item_names, time_labels:

  Data-shape arguments, passed through as in
  [`fit_rmlca()`](https://pdvalencia.github.io/mixtureEM/reference/fit_rmlca.md).

- weights:

  Optional case weights.

- weight_type:

  What the numbers in `weights` mean. `"sampling"` (the default) treats
  them as survey or probability weights and rescales them to sum to the
  number of cases; `"frequency"` treats them as counts of identical
  cases, as in a response-pattern table, and takes their sum as the
  sample size behind AIC and BIC.

- strata, cluster:

  Optional complex-survey design variables. When either is given, the
  standard errors are design-based (a linearization sandwich over the
  primary sampling units within strata), which protects inference
  against clustering.

- n_init:

  Number of random starts. Default 20, a floor rather than a
  recommendation: latent transition models have many local maxima. See
  "Starts and convergence".

- refine:

  If `TRUE` (default), each start that converges is followed by a
  gradient climb on the same objective, and the starts are ranked on the
  refined log-likelihoods. See "Starts and convergence".

- refine_from:

  A model fitted by `fit_lta()` on the same data and with the same
  shape, whose solution this fit continues from, typically to a tighter
  `tol` or a larger `max_iter`. No random starts are run; passing
  `n_init` alongside is an error.

- max_iter, tol:

  EM iteration limit and relative convergence tolerance. The defaults
  depend on the model (see "Starts and convergence"); supplying either
  overrides them.

- n_cores:

  Number of processes to spread the random starts over. Default `1`
  (sequential), or `options(mixtureEM.n_cores = )` where that is set; a
  value given here overrides the option. The fit is identical at every
  `n_cores`.

- smoothing:

  Pseudo-cases spread evenly over each status-prevalence and transition
  table, so that sparse tables do not collapse onto probabilities of
  exactly zero. Default `1`, negligible at any realistic sample size;
  `0` gives unsmoothed maximum likelihood. It does not govern the
  measurement model, whose prior is `bayes_constants`. See "Smoothing".

- random_state:

  Optional seed for reproducible starts.

- order_by_size:

  Relabel the statuses from most to least prevalent at the first
  occasion. Ignored whenever the labels already carry meaning, which is
  the case when `forbidden_transitions` defines an ordering of stages or
  when covariates index the statuses through their regression
  coefficients.

- se:

  Standard errors: `TRUE` (the default; `"hessian"` is the same) for the
  inverse observed information, `"robust"` for the sandwich, or `FALSE`
  to skip them. See "Standard errors".

- predictors_initial:

  Optional covariates predicting the latent status at the first occasion
  (Collins & Lanza, sec. 8.10.1).

- predictors_transition:

  Optional covariates predicting the transitions between statuses (sec.
  8.10.2).

- predictors_items:

  Optional covariates acting on the indicators directly, inside each
  status: a test of measurement invariance with respect to those
  covariates (item bias, DIF). A data frame for every item, or a named
  list for some items only. See "Item bias (DIF)".

- predictors_items_by_status:

  Names of items in the list form of `predictors_items` whose slopes
  differ by status (non-uniform DIF, one slope per status). The
  data-frame form is already by status.

- predictors_random_intercept:

  Optional covariates predicting the continuous random intercept itself
  (Muthen & Asparouhov, 2022, step 5). Requires
  `random_intercept = "continuous"`. The factor's residual mean is 0 and
  its residual variance 1, so no intercept is estimated and a constant
  column is refused. The factor's sign is pinned by making the largest
  loading positive, so each coefficient's sign is meaningful only
  relative to the loadings.

- n_steps:

  How the measurement model and the structural model are estimated
  relative to each other. `1` (default) fits both at once, so the
  covariates help decide what the statuses are; `2` fits the measurement
  model first and holds it fixed; `3` assigns statuses and corrects for
  the classification error. See the sections on the two-step and
  three-step estimators.

- transition_effects:

  How covariates act on the transitions. `"common"` (default) gives each
  origin status its own intercepts but one slope per covariate shared
  across origins; `"by_origin"` fits a separate regression per origin
  status; a named vector sets it covariate by covariate. See "Covariates
  on the transitions".

- target_status:

  One status number, or `NULL` (default). The predictors then move that
  status against all the others together (Collins & Lanza, 2010, sec.
  8.13). See "One status against the rest".

- group:

  Optional grouping variable for a multiple-group model (Collins &
  Lanza, sec. 8.2-8.3). It is entered as dummy predictors, saturated
  over the transition rows, which gives each group its own status
  prevalences and its own transition tables while the measurement model
  stays invariant across groups.

- group_effects:

  Which parameters the grouping variable is allowed to shift: `"both"`
  (default), `"initial"`, `"transitions"` or `"none"`. Fitting the same
  data under two of these and comparing them with
  [`lr_test()`](https://pdvalencia.github.io/mixtureEM/reference/lr_test.md)
  gives the group-difference tests of sec. 8.6-8.8.

- bayes_constants:

  Optional named list of prior strengths for the *measurement* model
  (`categorical`, `poisson`, `variances`); see
  [`fit_mixture()`](https://pdvalencia.github.io/mixtureEM/reference/fit_mixture.md).
  The status and transition probabilities are governed by `smoothing`
  instead, so `latent` is not read here.

- correction:

  Three-step only. `"ML"` (default; Vermunt, 2010) holds each occasion's
  classification-error table fixed while the transitions are estimated,
  which is what removes the bias. `"BCH"` (Bolck, Croon &
  Hagenaars, 2004) reweights the status paths instead. `"none"` is the
  naive classify-analyse estimate, a baseline biased towards whatever
  the classification gets wrong. See "The three-step estimator".

- assignment:

  Three-step only. How each occasion's posteriors become the assigned
  status step 3 reads: `"proportional"` (default) spreads every case
  over the statuses in proportion to its posterior; `"modal"` assigns
  each case to its most likely status. As in
  [`add_covariates()`](https://pdvalencia.github.io/mixtureEM/reference/add_covariates.md).

- distal:

  A distal outcome measured after the last occasion: a vector or a data
  frame with one row per case, in the rows of `indicators`. `NULL` (the
  default) fits no outcome. See "Distal outcomes".

- distal_on:

  What a `distal` outcome depends on: `"last"` (default), the status at
  the last occasion; `"path"`, the whole sequence of statuses;
  `"chain"`, the type of change (the latent class above the chain); or
  `"both"`, the type of change and the last status together. See "Distal
  outcomes".

- distal_variances:

  How many variances a Gaussian `distal` outcome has: `"free"`, one per
  row of its table (per status, path, class or pair), or `"equal"`, one
  shared by every row. `NULL` (the default) is `"free"`, except for
  `distal_on = "chain"` or `"both"` with `n_steps` 2 or 3, which take
  `"equal"`. See "Distal outcomes".

- missing_predictors:

  What to do with a case missing a covariate value: `"listwise"` (the
  default) leaves it out of the regressions, `"mean"` completes the
  value. See "Missing covariate values".

- residual_associations:

  Links between categorical items that the statuses do not explain
  (Asparouhov & Muthen, 2015): `"u4 with u5"` (or `c("u4", "u5")`) for
  two items, `"u1 with u1"` for an item with itself at adjacent
  occasions, `"across_time"` for every item, or a list of several. See
  "Residual associations and covariances".

- associations_equal:

  Must be `TRUE`: each association is the same in every status.

- residual_covariances:

  Within-status covariances between continuous items that the statuses
  do not explain ("correlated residuals"), named by the item base names
  as in
  [`fit_mixture()`](https://pdvalencia.github.io/mixtureEM/reference/fit_mixture.md):
  `"y1 with y2"`, `c("y1", "y2")`, a list of pairs, or `"all"`. See
  "Residual associations and covariances".

- covariances_equal:

  `TRUE` shares each pair's covariance by the statuses; the default
  (`NULL`, read as `FALSE`) gives each status its own, as each status
  already has its own variances.

- ...:

  Not used. A name `fit_lta()` does not take is refused, so a misspelled
  argument stops the fit rather than being ignored.

- standard_errors:

  Old name of `se`; still accepted.

## Value

An object of class `"lta_model"`. Read it through
[`status_prevalences()`](https://pdvalencia.github.io/mixtureEM/reference/status_prevalences.md)
(how common each status is at each occasion),
[`transition_matrix()`](https://pdvalencia.github.io/mixtureEM/reference/transition_matrix.md)
(who moves where) and
[`measurement_summary()`](https://pdvalencia.github.io/mixtureEM/reference/measurement_summary.md)
(what each status means). The main components are `prevalences` (status
prevalences by occasion), `delta` (the prevalences at the first
occasion), `tau` (the transition probabilities, a list of matrices),
`gamma` (each case's posterior status probabilities by occasion), `mm`
(the measurement model), `metrics` (log-likelihood, information
criteria, entropy) and `n_params`.

Two diagnostics come with it. `boundary` lists the transition cells the
data have pushed to zero. `smoothing_influence` gives, for each origin
row, the number of cases expected in it and how much of its estimate
comes from the `smoothing` prior rather than from the data. It is `NULL`
when `smoothing` is 0 or when covariates predict the transitions (each
transition is then a regression, with no row of counts for the prior to
pull on).

With `n_classes` \> 1 the parameters gain a class index: `delta` becomes
a classes-by-statuses matrix, `tau` a list of per-class lists, and
`class_weights`, `class_posterior` and `gamma_by_class` are added.
`prevalences` stays the whole-sample figure, with the per-class ones in
its `"by_class"` attribute;
[`status_prevalences()`](https://pdvalencia.github.io/mixtureEM/reference/status_prevalences.md)
and
[`transition_matrix()`](https://pdvalencia.github.io/mixtureEM/reference/transition_matrix.md)
take a `class` argument to reach them.

Two entropies say how cleanly the cases are classified, from 1 (every
case certain) to 0 (every status equally likely for every case).
`metrics$entropy`, shown by
[`print()`](https://rdrr.io/r/base/print.html), rates the whole status
path at once: one classification per case over the `K^T` possible paths,
scaled by `n * T * log(K)`. `metrics$entropy_by_occasion`, shown by
[`summary()`](https://rdrr.io/r/base/summary.html), rates each occasion
on its own, scaled by `log(K)`. Some reports scale an occasion's entropy
by the entropy `H(pi_hat)` of that occasion's status proportions
instead; convert with `1 - (1 - r2) * log(K) / H(pi_hat)`, where `r2` is
the value here and `K` is `n_statuses`.

## Measurement types

In a mixed block the types are listed in the order their items come
within each occasion. `"ordinal"` fits one cumulative-logit block per
item, each with its own number of ordered categories (so a
3/3/2-category block needs no mixed specification); without a random
intercept it gives the same fit as `"categorical"`.

A continuous item's variances are free by status, so a status can sit on
one tied value of it (a scale floor or ceiling) and run its variance to
the boundary. A start that ends with more than 90% of a status on one
value of such an item is ranked behind every start that does not, the
rule every model in the package applies (see `bayes_constants` in
[`fit_mixture()`](https://pdvalencia.github.io/mixtureEM/reference/fit_mixture.md)).

## Measurement invariance across occasions

If a status is not defined identically at every occasion, an apparent
"transition" mixes real change in the person with a change in what the
status means, and the two cannot be told apart. Holding the item
parameters equal across occasions removes that ambiguity, and is the
usual practice (Collins & Lanza, sec. 7.11); that is why
`measurement_invariance = "full"` is the default. It is a testable
restriction: fit the model both ways and compare them with
[`lr_test()`](https://pdvalencia.github.io/mixtureEM/reference/lr_test.md).

Partial invariance comes in two forms. `invariant_items` holds some
items equal for every status. `invariant_statuses` holds some statuses
equal on every item (or on the items in `invariant_items`, when both are
given), so a status that means the same thing at every wave can sit
beside one that changes. Statuses are interchangeable before the fit, so
`invariant_statuses = 1:3` asks for three tied statuses and the search
finds which; the fit keeps those numbers for them, and `order_by_size`
sorts the tied and the free statuses each among themselves. Naming every
status is the same as `invariant_items` on the same items. Only for a
tied status does staying in it describe stability of the same profile,
which is why the transition table says which statuses those are.

## Cell-by-cell constraints

`constraints` is a data frame with one row per (occasion, item, status)
and the columns `block` (the occasion, by number or label), `item`,
`class` (the status), and either `label` or `value`; for continuous
items also `parameter` (`"mean"` or `"variance"`; omitted, both).

**Equalities.** Rows sharing a `label` are held equal; a label ties one
item's parameter for one status across two or more occasions, for a tie
the shortcuts cannot write (a status held equal at some occasions only).
Use them with `measurement_invariance = "partial"` and none of
`invariant_items`, `invariant_statuses` or `invariant_params`.

**Fixed values.** Rows with a `value` fix a status's probability of a 1
on a binary item; `block` names the occasion, or is `NA` (or absent) for
every occasion. They work under any `measurement_invariance` and beside
label rows. A cell held equal across occasions is one parameter there,
so it is fixed at all of those occasions with one value or at none. A
fixed cell costs no parameter, has no standard error and no prior term,
and the statuses keep the numbers the table gives them (`order_by_size`
is not applied). Two classic confirmatory models are written this way
(Langeheine & van de Pol, 2002): a random-response status answering
every item at 0.5, and the partially latent mover-stayer model, whose
stayers are statuses fixed at 1 and 0 that `forbidden_transitions` keeps
where they start. Fixed values are not available on polytomous, ordinal
or continuous items, or with `n_classes > 1`, `mover_stayer`,
`random_intercept`, `predictors_items`, `group` or `n_steps > 1`.

## A different number of statuses at each occasion

Give `n_statuses` one number per occasion, as when the enumeration at
each wave picks a different number of profiles. Each transition table
then has a row per status at the earlier occasion and a column per
status at the later one, and status numbers are kept as fitted rather
than sorted by size. The item parameters are estimated separately at
each occasion by default (`measurement_invariance = "none"`); statuses
the occasions share can be held equal with `invariant_statuses` (or
`constraints`) under `measurement_invariance = "partial"`, so long as
every status named exists at every occasion it is tied over. Give
`forbidden_transitions` as a list with one matrix per pair, each a row
per earlier status by a column per later one.

A status that exists at one occasion only has nothing to be equal to, so
`"full"` invariance is refused, as are `transition_invariance` other
than `"none"`, more than one latent class, a random intercept,
`predictors_items`, `group`, `target_status`, `n_steps` other than 1
and, with `predictors_transition`, any `transition_effects` but
`"common"`. The search adds one start from a separate analysis of each
occasion, its classes numbered so that the most alike across occasions
share a number, beside the random starts.

## Is change constant over time?

Whether people change at the same rate between every pair of occasions
is usually a substantive question rather than an assumption. `"none"`
and `"full"` are nested, so
[`lr_test()`](https://pdvalencia.github.io/mixtureEM/reference/lr_test.md)
tests it (Collins & Lanza, sec. 7.14).

`transition_invariance = "slopes"` sits between the two and applies only
when something predicts the transitions. It shares the covariate slopes
across occasions while giving each occasion its own intercepts, so the
effect of a covariate on moving between statuses is constant over time
but the underlying rate of movement is not. It costs
`(n_statuses - 1) * (occasions - 2)` parameters more than `"full"` and
is nested inside `"none"`, so
[`lr_test()`](https://pdvalencia.github.io/mixtureEM/reference/lr_test.md)
tests both restrictions. It needs `predictors_transition` (or a `group`
acting on the transitions) and `transition_effects = "common"`; with two
occasions it is identical to `"full"`.

## Mixture and mover-stayer models

With `n_classes` above 1, each latent class gets its own initial
distribution and its own transition tables while sharing the measurement
model: a mixture latent Markov model, which asks whether the population
contains several distinct processes rather than one.

The unrestricted mixture is demanding of the data. With one indicator
per occasion it is routinely not identified: on a well-known five-wave
life-satisfaction panel, even hundreds of random starts return a
likelihood *worse* than the restricted mover-stayer model nested inside
it. Several indicators per occasion, or a restriction such as
`mover_stayer`, is usually what makes the model findable. Classes that
converge on the same chain are warned about.

`mover_stayer = TRUE` restricts the last class to the identity
transition table: a "stayer" class with zero probability of change, the
other classes being "movers". With more than two classes only the last
is a stayer. The restricted rows cost no parameters, so the model is
nested in the unrestricted mixture and
[`lr_test()`](https://pdvalencia.github.io/mixtureEM/reference/lr_test.md)
tests it. `tie_initial_status = TRUE` then drops the initial-status
parameter count from `(K - 1) * C` to `K - 1`; with a single latent
class there is nothing to tie, so it has no effect and a warning says
so.

## Random intercept

A random intercept is a person-level "how likely to endorse items in
general" trait. Without it, that trait can be mistaken for status
separation and for stability over time. `"continuous"` integrates over a
normally distributed factor by Gauss-Hermite quadrature (`n_quadrature`
nodes); `"binary"` instead estimates a small number of discrete
intercept classes (`n_ri`). Both need `measurement_invariance = "full"`
and binary or ordinal indicators. A random intercept combines with
several latent classes, `mover_stayer`, covariates on the initial status
or the transitions, and `group`. `predictors_random_intercept` regresses
the continuous factor on covariates; the item probabilities the fit
reports are then integrated over the factor at a zero random-intercept
mean, not at each case's own predicted mean, which is in
`random_intercept_scores()$predicted_mean`. Not available: continuous
indicators, a random *slope*, correlated residuals across time, or lag-2
dependence, the last of which Muthen and Asparouhov (2022) report as
significant in both of their worked examples.

**Do not test a random intercept against regular LTA with
[`lr_test()`](https://pdvalencia.github.io/mixtureEM/reference/lr_test.md)**:
the continuous variant puts the null (loading = 0) on the boundary of
the parameter space, and the binary variant adds a latent class
variable, so the usual chi-squared reference distribution does not apply
either way. Compare the two by BIC instead.

Whether a random intercept is worth adding is a sample-size question
more than a modelling one. Tseng (2024), for the continuous-indicator
analogue (RI-LPTA), puts the requirement at upwards of 2,000 cases for
80% power and 90% coverage at a between-profile separation of d = 0.75,
with more items, occasions or separation lowering that bar. Trying it is
worthwhile anyway because the costs are lopsided: omitting a random
intercept when one belongs inflates the apparent separation and
stability, while including one when it does not belong costs a handful
of parameters, and BIC will say so.

**Checking the number of nodes.** For `"continuous"`, raise
`n_quadrature` (15-30 nodes is the usual working range, more when the
loadings are large) and confirm the log-likelihood moves by less than
0.01. Check over a wide range of node counts rather than one step up:
when a fit's thresholds are extreme, the item response is almost a step
function of the factor, and the log-likelihood is then not even monotone
in the number of nodes. One ordinal five-status fit reads -16047.3 at 15
nodes and -16040.5 at 20, but settles at -16041.18 only from roughly 80
nodes upward. The node count matters more with
`predictors_random_intercept`, whose person-specific reweighting is
exact only up to the quadrature error the grid already has.
`n_quadrature = 1` (a single node at 0) reduces the model exactly to
regular LTA; it is a check, not a model worth fitting.

## Starts and convergence

The fit reports how many starts reached the solution it kept, and warns
when that count is 1; the answer then is `n_init = 100`, and a maximum
that still does not replicate at 100 starts points at the specification
rather than at the search. See
[`vignette("estimation")`](https://pdvalencia.github.io/mixtureEM/articles/estimation.md).
These are the slowest fits in the package and `n_init` is high by
necessity, so `n_cores` earns the most here. Starting values are drawn
before any fitting begins, so the fit does not depend on `n_cores`.

With `refine = TRUE`, EM's end point is followed by an L-BFGS climb on
the penalised objective EM maximises. EM converges to a fixed point of
its own surrogate, which on a near-flat likelihood ridge can sit
measurably short of the maximum; the climb steps past it, and never
returns a fit worse than the one it was given. Where the climb does not
apply, the fit is left as EM found it.

The default `tol` is 1e-8. A mixture over chains (`n_classes` \> 1)
converges much more slowly and defaults to a tighter `tol` of 1e-11 and
5000 iterations, since a relative rule would otherwise stop it
mid-climb. Its restarts are staged: a short first pass ranks them and
only the top tenth (at least 3) run on to convergence, so the tighter
rule does not multiply the cost of the search. A random intercept with a
free loading is staged the same way; on binary items its survivors keep
`tol` 1e-8 and a Newton-type finish takes them to the maximum, while on
ordinal items they run to 1e-11. Unlike
[`fit_mixture()`](https://pdvalencia.github.io/mixtureEM/reference/fit_mixture.md),
whose EM tolerance is fixed, `tol` here is a real argument, because a
chain mixture converges slowly enough that a fixed rule would not do.

## Smoothing

`smoothing` governs the status prevalences, the transition tables and,
with `n_classes` \> 1, the class weights. Once covariates predict the
statuses (`predictors_initial`, `predictors_transition`, or a `group`
whose `group_effects` include them), the initial status and the
transitions are multinomial logits rather than tables of counts, and the
same mass is spread over the distinct covariate patterns:
`smoothing / (K U)` pseudo-cases per status and pattern for the initial
status, and `smoothing / (K^2 U)` per origin, destination and pattern
for each transition table, `U` being the number of distinct covariate
patterns. That is the prior
[`fit_mixture()`](https://pdvalencia.github.io/mixtureEM/reference/fit_mixture.md)
puts on its class regression. It keeps a coefficient finite when a
covariate pattern never makes a transition, and it pulls a rare pattern
harder than a common one.

The mass is one pseudo-case per *conditional table*, so with `K`
statuses an origin row of a transition table carries a `K`th of it. It
is spread evenly rather than in proportion to how often each destination
is occupied: shrinking a rare origin row toward the destination marginal
would assert that everyone moves to the prevalent status, a confident
claim about a row the sample says little about, whereas an even spread
is uninformative.

The cost falls on exactly those rows. On a row with few expected cases
the prior carries a visible share of the estimate, at most \\\[a / (m +
a)\](1 - 1/K_a)\\ of it, where \\a\\ is that row's share of the mass,
\\m\\ the cases expected in it and \\K_a\\ the reachable destinations.
The fit says so when that share exceeds five percentage points, naming
the worst row. The remedy worth reaching for first is
`transition_invariance = "full"`, which puts every occasion's cases
behind one pseudo-case; `smoothing = 0.5` halves the pull.
`smoothing = 0` is not a good answer, since it removes the protection
against transition probabilities of exactly zero.

## Standard errors

The default is the inverse observed information of the objective the fit
maximises: the log-likelihood plus the priors set by `smoothing` and
`bayes_constants`, so the standard errors include the prior's curvature,
which matters for rare statuses, transitions near zero and small
samples. `"robust"` is the sandwich around the same curvature, \\H^{-1}
(B - H_p) H^{-1}\\, with \\B\\ the outer product of the case scores and
\\H_p\\ the prior's curvature, so it reduces to the default when the
model is correctly specified. In \\B - H_p\\ the prior's curvature is
taken on each parameter's natural scale: logits as fitted, and for a
continuous item's variance the precision \\1/\sigma^2\\, on which the
variance prior's curvature does not depend on the data.

Under `strata` or `cluster` the default is that sandwich with the
design-based \\B\\; with sampling weights alone it is the robust
sandwich, every case its own sampling unit. The observed information
costs \\2p\\ passes over the data, \\p\\ the number of free parameters:
seconds on most models, longer on a large random-intercept model. A
model the observed information does not cover gets the outer product of
the case scores instead, and `"robust"` is not available for it.
`$se$method` names the estimator used.

## Item bias (DIF)

`predictors_items` lets a covariate change how an item is answered
within a status. **This is not `group`**: `group` gives every group its
own status prevalences and transition tables while the measurement model
stays invariant across groups, which is the assumption this argument
exists to relax. It needs `measurement = "ordinal"` (binary items can be
passed as two-category ordinal data, coded 1 and 2) and
`measurement_invariance = "full"`, and covariates taking few distinct
values (see `options(mixtureEM.dif_max_patterns = )`).

As a data frame, every item gets one proportional-odds slope per status
per covariate, shared across occasions, so the cost is
`n_statuses * n_items * ncol(predictors_items)` parameters. As a named
list, item name = a data frame (or a matrix with column names) of the
covariates acting on that item, e.g. `list(item3 = data.frame(female))`,
slopes are freed on the named items only. Items are named as the fit
names them (occasion 1's column names with the occasion marker dropped),
and a covariate is matched across items by its column name. Each slope
is then shared by every status (uniform DIF, one parameter) unless the
item is named in `predictors_items_by_status`. The item probabilities
the fit reports are those of a case with every one of these covariates
at zero.

## Covariates on the transitions

`transition_effects = "common"` is the specification of Wang and Wang's
eq. 6.28 and by far the better-behaved one. `"by_origin"` is saturated
and often fails to converge usefully when transitions are sparse. A
named character vector sets it covariate by covariate, e.g.
`c(female = "by_origin", .default = "common")`: a covariate named
`"by_origin"` gets its own slopes in every origin status while the
others keep one slope shared across origins (a factor is named by its
variable name and all its dummies follow it). Unnamed covariates take
`.default`, itself `"common"` unless given. By-origin slopes are
reported as the last origin status's slope (the covariate's own term)
and, for every other origin, its difference from that slope
(`from:k x covariate`).

## One status against the rest

With `target_status`, `predictors_initial` acts on the odds of starting
in the target status, and `predictors_transition` on the odds of moving
into it (from each origin under `"by_origin"`, or one shift for every
origin under `"common"`). It is the multinomial logit with the covariate
slopes of the other non-reference statuses held at 0, so the target's
slope is the binomial log odds ratio and the remaining statuses share
out the rest in proportions the predictors do not change. Intercepts
stay free. Fixed slopes print as `(fixed)` and are not counted as
parameters.

Name the status on a measurement-only fit, by its item profile, and pass
that fit as `refine_from` so the label holds; a random search labels the
statuses in its own order. The reference status is the last one, or the
one before it when the last is the target (the model is the same
whichever other status is the reference). One-step fits only; `group`,
mixtures, random intercepts, `predictors_items`,
`forbidden_transitions`, a named `transition_effects` and
`transition_invariance = "slopes"` are refused.

## Distal outcomes

Each column of `distal` is modelled as binary (a 0/1, logical or
two-level factor column, with a probability per status) or Gaussian (any
other numeric column, with a mean and variance per status). A missing
value contributes nothing to that case's likelihood. The estimates are
returned as `distal`, and
[`outcome_contrasts()`](https://pdvalencia.github.io/mixtureEM/reference/outcome_contrasts.md)
gives the pairwise differences.

**The status at the last occasion** (`distal_on = "last"`) is three-step
only, with `assignment = "modal"`. Under `correction = "ML"` the outcome
is estimated jointly with the structural model in step 3, so it informs
the last occasion's posteriors and the transitions (Vermunt, 2010), and
its standard errors carry step 1's uncertainty. Under
`correction = "BCH"` it is fitted on the BCH weights instead, as its
weighted means, variances or proportions in each status, beside the
transitions and without moving them; a case missing the outcome still
counts for the transitions. A status whose weights leave the outcome no
positive variance is refused with the reason, since the method has no
estimate there (it happens with poorly separated statuses and many
paths); `distal_variances = "equal"` is the usual remedy.

**The whole path** (`distal_on = "path"`) gives one mean (or proportion)
per sequence of statuses, so the outcome can depend on where a person
started as well as where they ended (Asparouhov & Muthen, 2021, sec.
8.3). It needs `n_steps = 3` and `correction = "BCH"`, and with `K`
statuses and `T` occasions it estimates `K^T` cells, so each path needs
enough people. The rows of `distal` are labelled by the path, as
`"1-2-2"` (status at each occasion, first occasion first).

**The type of change** (`distal_on = "chain"`) uses the latent class
above the chain of statuses in a mixture model (`n_classes >= 2`, or
`mover_stayer = TRUE`, where the classes are movers and stayers), so the
outcome answers "do people who change in this way do better or worse
later?". `"both"` lets it depend on the type of change and the last
status together, one mean (or probability) per pair. Both are fitted in
one step (`n_steps = 1`): the outcome joins the likelihood, and its
variances and probabilities carry the same priors as the items
(`bayes_constants$variances` and `$categorical`), centred on the
outcome's own mean and variance; set both to 0 for plain maximum
likelihood. The estimates have a `class` column (and `status` for
`"both"`); with `mover_stayer = TRUE` the contrasts are stayers versus
movers. The standard errors are the observed information of the fitted
objective. Not available with covariates, groups, a random intercept,
`strata`/`cluster`, `refine_from`, `se = "robust"`, or
`distal_variances` in one step.

Because a one-step outcome helps define the classes, a strong outcome
can pull them towards itself. To keep the classes where the model
without the outcome puts them, fit it without `distal` and call
[`add_outcome()`](https://pdvalencia.github.io/mixtureEM/reference/add_outcome.md)
on it with the same `distal_on`; `n_steps = 3` (BCH or ML) or `2` here
does exactly that. **Which to use.** In simulation (two statuses, three
occasions) the one-step estimated the difference between types of change
best: the items alone often place the line between movers and non-movers
wrongly, the stepwise estimates were pulled towards zero, and no
correction for misclassification restores a class step 1 did not find.
But when the outcome did not differ at all, the one-step called a
difference significant 22% of the time at the 5% level, against 1-4% for
the stepwise routes, because it can split people by outcome noise. So
estimate with the one-step and confirm with the stepwise route: if the
one-step's class sizes have moved away from those of the model without
the outcome, or the stepwise difference is near zero, treat the
difference as unconfirmed. With `mover_stayer = TRUE` the classes are
fixed by the model and both routes were accurate.

**One variance or several.** A shared variance
(`distal_variances = "equal"`) is estimated from every case at once, so
it stays positive where a status or path with few people (or, under BCH,
mostly negative weights) would leave its own variance at zero or below;
its cost is the assumption that the spread around each mean is the same.
Under `correction = "ML"` the two can be compared by the BIC of step 3.

## Missing covariate values

This applies to `predictors_initial`, `predictors_transition`,
`predictors_items` and `predictors_random_intercept`. With `"listwise"`,
a one-step fit leaves the case out, with a message saying how many cases
that was. Under `n_steps = 2` or `3` the case stays in step 1, where its
responses still inform the measurement model and the classification
error, and weighs zero in the step that fits the initial-status and
transition regressions; it keeps its step-1 posterior. `"mean"` keeps
the case and completes the missing value under the Gaussian marginal of
the covariates, which for a single covariate is its mean. Deleting the
case leaves the regressions unbiased when whether a covariate is missing
depends on the covariate itself or on the status, and completing it with
the mean does not (Little, 1992). A missing `predictors_items` value is
completed in either case. [`print()`](https://rdrr.io/r/base/print.html)
says how many cases each step used
([missing_data](https://pdvalencia.github.io/mixtureEM/reference/missing_data.md)).

## Residual associations and covariances

**Categorical items** (`residual_associations`). `"u4 with u5"` links
two items at every occasion: one coefficient over the occasions when
both items are held equal across them, else one per occasion.
`"u1 with u1"` links an item with itself at adjacent occasions, one
coefficient for every step, and `"across_time"` does this for every
item. Each linked set of items is one loglinear table given the status
path; a binary or ordinal pair carries one coefficient on the product of
the codes (the log odds ratio for a binary pair), a nominal pair the
full table. The model sums over every status path, so it is limited to
1,024 paths (statuses to the power of occasions), and it fits one chain
of statuses with no covariates, classes, groups, random intercept or
survey design. The result has class `"lta_assoc"` (see
[lta_assoc-methods](https://pdvalencia.github.io/mixtureEM/reference/lta_assoc-methods.md)).

**Continuous items** (`residual_covariances`). Each pair is freed at
every occasion, inside that occasion only, so the statuses still form a
chain and the likelihood is exact with missing items (full information).
Under `measurement_invariance = "full"` a status's means, variances and
covariances are held equal across occasions; under `"none"` every
occasion has its own. Covariates on the initial statuses and the
transitions are available with it; ties by item or by status, a random
intercept, several classes, item covariates, groups, weights, survey
designs and the two- and three-step routes are not. The variance prior
(`bayes_constants$variances`) applies to each status's covariance
matrix, centred on each occasion's marginal variances.

## The two-step estimator (`n_steps = 2`)

A latent transition model is two models stacked: a measurement model
that says what the statuses are, and a structural model that says who
starts in which status and who moves. Fitting both at once
(`n_steps = 1`) lets the covariates help define the statuses, so adding
or dropping a covariate can change what the statuses mean. The two-step
estimator prevents that. Step 1 fits the measurement model on the
indicators alone. Step 2 holds it fixed and estimates only the
structural coefficients, on the same full likelihood. No case is ever
assigned to a status.

Use it to compare several structural models on one fixed set of
statuses. The price, shared by every stepwise estimator, is that the
coefficients are biased towards zero when the statuses are poorly
separated or the sample is small (Bakk & Kuha, 2018, Tables 1 and 3).
With well-separated statuses the one- and two-step estimates agree
closely.

Step 1 is this same call without the structural predictors, so it takes
the same `n_init`, `random_state`, invariance constraints and priors. It
is returned as `$step1`, and the returned fit's item parameters are
exactly step 1's. Step 2 runs no random starts of its own: with the
statuses fixed there is nothing left for them to search.

The structural coefficients' standard errors include step 1's
uncertainty. The statuses were estimated, not known, and treating them
as known would make every standard error too small. The variance is Bakk
& Kuha's (2018, eq. 5) \\V = V_2 + V_1\\: \\V_2\\ is step 2's own
variance and \\V_1\\ the share that comes from step 1. \\V_1\\ is
negligible when the statuses are well separated and most of the total
when they are not. Both include the curvature of the `smoothing` prior.
The item parameters report step 1's own standard errors.

These standard errors take extra time on a large model, and `se = FALSE`
skips them. `se = "robust"` gives a sandwich estimate of \\V_2\\ alone,
without step 1's share.

With `predictors_items`, step 1 also regresses the initial status and
the transitions on the item covariates, so the item slopes measure the
covariate's direct effect on the item and do not absorb its link with
the status. Step 2 then replaces that regression with the structural
model you asked for.

## The three-step estimator (`n_steps = 3`)

**Step 1** fits the measurement model with no transitions: each occasion
gets its own status prevalences, and nothing links one occasion to the
next. This is deliberate. With transitions, each occasion's posterior
would borrow information from the neighbouring occasions, and step 3
could no longer treat the status assigned at an occasion as a
measurement of that occasion alone. `measurement_invariance` applies as
usual.

**Step 2** assigns a status at every occasion (see `assignment`) and
records, occasion by occasion, how often the assigned status is wrong.
The error differs by occasion because it depends on how common each
status is, and that changes over time: in
[`ecls_reading`](https://pdvalencia.github.io/mixtureEM/reference/ecls_reading.md)
one status holds 1.8% of the children at the first occasion and 81% at
the last, and it is misclassified two times in five at the first
occasion against one in fifty averaged over all four. A cell of an error
table that the data leave empty is set to 1e-6 rather than zero, so no
transition is ruled out by the classification alone.

**Step 3** fits a latent transition model with one indicator per
occasion, the assigned status, whose error rates are held at step 2's
values. It takes `predictors_initial`, `predictors_transition`,
`transition_effects`, `transition_invariance` and
`forbidden_transitions` exactly as a one-step fit does.
`predictors_items` acts in step 1 only, where the status at every
occasion is also regressed on the same covariates, so the item slopes do
not absorb the covariate's link with the status.

**Reading the result.** The returned object is the step-3 fit. `$step1`
is step 1, and `$threestep` holds the error tables (rows the assigned
status, columns the true one), step 1's prevalences by occasion and the
modal assignments. The step-3 `loglik` and `metrics` describe the
assigned statuses, not the items, so they are on a different scale from
a one- or two-step fit's. [`print()`](https://rdrr.io/r/base/print.html)
and
[`compare_longitudinal()`](https://pdvalencia.github.io/mixtureEM/reference/compare_longitudinal.md)
therefore report step 1's criteria, labelled as such, and
[`lr_test()`](https://pdvalencia.github.io/mixtureEM/reference/lr_test.md)
refuses to compare a three-step fit with a one- or two-step one.

**Matching labels across occasions.** With
`measurement_invariance = "none"`, nothing in step 1 says which status
at occasion 2 is the same as a given status at occasion 1. Status \\k\\
at every occasion is taken to be the one whose item profile is closest
(in summed squared distance) to status \\k\\'s at occasion 1, and
`$threestep$alignment` records the match. Under
`transition_invariance = "none"` the match changes only the labels;
under `"full"` or `"slopes"` it changes the fit, so check the step-1
profiles first.

**Standard errors** include step 1's uncertainty, because the error
tables are computed from step 1's estimates (Bakk, Oberski & Vermunt,
2014). The variance is step 3's own plus step 1's, carried through the
error tables (and, under proportional assignment, through the case
weights). The two parts are kept as `$se$threestep_V2` (step 3's own)
and `$se$step1_vcov` (step 1's). Both include the curvature of the
`smoothing` prior and, in step 1, of the item prior in
`bayes_constants`. Under `correction = "none"` with modal assignment no
error table is used, and the standard errors are step 3's own.

**Survey designs.** With `strata` or `cluster` and
`assignment = "modal"`, the variance is a design-based sandwich over
both steps together: each case's contributions to step 1 and to step 3
are summed within primary sampling units and compared across them within
strata, so clustering widens step 1's share too. Proportional assignment
refuses a design, because its step-3 rows are status combinations, not
cases.

**BCH** (`correction = "BCH"`; Bolck, Croon & Hagenaars, 2004) gives
each case a weight on every possible status path, built from the
inverted error tables, and step 3 fits the initial statuses and
transitions to those weighted paths. Some weights are negative and are
kept. It uses modal assignment, reports the BCH-weighted log-likelihood,
and its standard errors are a sandwich clustered by case. A `distal`
outcome fitted on the same weights leaves the transitions exactly as
they were.

**Not supported** with `n_steps = 3`: `random_intercept`, `n_classes` \>
1, `mover_stayer` and `group`. The three-step estimator covers one chain
of statuses on a measurement model every case shares; use `n_steps = 1`
for these. `correction = "BCH"` also refuses `predictors_items`,
`strata` and `cluster`.

## References

Asparouhov, T., & Muthen, B. (2021). Auxiliary variables in mixture
modeling: Using the BCH method in Mplus to estimate a distal outcome
model and an arbitrary secondary model. *Mplus Web Notes*, No. 21,
version 11.

Langeheine, R., & van de Pol, F. (2002). Latent Markov chains. In J. A.
Hagenaars & A. L. McCutcheon (Eds.), *Applied Latent Class Analysis*
(pp. 304-341). Cambridge University Press - the random-response and
partially latent mover-stayer models written with fixed values.

Johnson, S. K. (2021). Latent profile transition analyses and growth
mixture models: A very non-technical guide for researchers in child and
adolescent development. *New Directions for Child and Adolescent
Development*, *2021*, 111-139.
[doi:10.1002/cad.20398](https://doi.org/10.1002/cad.20398)

Vermunt, J. K. (2004). Mover-stayer models. In M. S. Lewis-Beck, A.
Bryman, & T. F. Liao (Eds.), *The SAGE Encyclopedia of Social Science
Research Methods* (Vol. 3, p. 666). SAGE.
[doi:10.4135/9781412950589.n583](https://doi.org/10.4135/9781412950589.n583)

Asparouhov, T., & Muthen, B. (2015). Residual associations in latent
class and latent transition analysis. *Structural Equation Modeling*,
*22*(2), 169-177.

Bolck, A., Croon, M., & Hagenaars, J. (2004). Estimating latent
structure models with categorical variables: One-step versus three-step
estimators. *Political Analysis*, *12*(1), 3-27.

Collins, L. M., & Lanza, S. T. (2010). *Latent Class and Latent
Transition Analysis: With Applications in the Social, Behavioral, and
Health Sciences*. Wiley (chapters 7-8).

Nylund-Gibson, K., Grimm, R., Quirk, M., & Furlong, M. (2014). A latent
transition mixture model using the three-step specification. *Structural
Equation Modeling*, *21*(3), 439-454.
[doi:10.1080/10705511.2014.915375](https://doi.org/10.1080/10705511.2014.915375)

Chung, H., Lanza, S. T., & Loken, E. (2008). Latent transition analysis:
inference and estimation. *Statistics in Medicine*, *27*(11), 1834-1854.
[doi:10.1002/sim.3130](https://doi.org/10.1002/sim.3130)

Fienberg, S. E., & Holland, P. W. (1973). Simultaneous estimation of
multinomial cell probabilities. *Journal of the American Statistical
Association*, *68*(343), 683-691.
[doi:10.1080/01621459.1973.10481405](https://doi.org/10.1080/01621459.1973.10481405)

Little, R. J. A. (1992). Regression with missing X's: A review. *Journal
of the American Statistical Association*, *87*(420), 1227–1237.
[doi:10.1080/01621459.1992.10476282](https://doi.org/10.1080/01621459.1992.10476282)

Muthen, B., & Asparouhov, T. (2022). Latent transition analysis with
random intercepts (RI-LTA). *Psychological Methods*, *27*(1), 1-16.
[doi:10.1037/met0000370](https://doi.org/10.1037/met0000370)

Bakk, Z., & Kuha, J. (2018). Two-step estimation of models between
latent classes and external variables. *Psychometrika*, *83*(4),
871-892.
[doi:10.1007/s11336-017-9592-7](https://doi.org/10.1007/s11336-017-9592-7) -
the estimator behind `n_steps = 2`.

Bartolucci, F., Montanari, G. E., & Pandolfi, S. (2015). Three-step
estimation of latent Markov models with covariates. *Computational
Statistics & Data Analysis*, *83*, 287-301.
[doi:10.1016/j.csda.2014.10.017](https://doi.org/10.1016/j.csda.2014.10.017) -
the longitudinal case. Their step 1 pools the occasions into one
cross-sectional latent class model; the step 1 here is the latent
transition model's own measurement block, which already carries whatever
invariance constraints the fit asks for. Both hold the measurement
parameters fixed and maximise the full likelihood over the structural
ones.

Vermunt, J. K. (2010). Latent class modeling with covariates: Two
improved three-step approaches. *Political Analysis*, *18*(4), 450-469.
[doi:10.1093/pan/mpq025](https://doi.org/10.1093/pan/mpq025) - the
correction behind `n_steps = 3`.

Bakk, Z., Oberski, D. L., & Vermunt, J. K. (2014). Relating latent class
assignments to external variables: Standard errors for correct
inference. *Political Analysis*, *22*(4), 520–540.
[doi:10.1093/pan/mpu003](https://doi.org/10.1093/pan/mpu003)

- the standard errors of `n_steps = 3`.

Tseng, M.-C. (2024). Latent profile transition analysis with random
intercepts (RI-LPTA). *Structural Equation Modeling*, *31*(4), 626-634.
[doi:10.1080/10705511.2023.2284671](https://doi.org/10.1080/10705511.2023.2284671) -
the sample-size analysis behind the guidance above.

## See also

[`transition_matrix()`](https://pdvalencia.github.io/mixtureEM/reference/transition_matrix.md),
[`status_prevalences()`](https://pdvalencia.github.io/mixtureEM/reference/status_prevalences.md),
[`lr_test()`](https://pdvalencia.github.io/mixtureEM/reference/lr_test.md),
[`lta_g2()`](https://pdvalencia.github.io/mixtureEM/reference/lta_g2.md),
[`fit_rmlca()`](https://pdvalencia.github.io/mixtureEM/reference/fit_rmlca.md).

## Examples

``` r
# Five reading skills (mastered or not) measured at four occasions. The
# first 500 children keep the example quick; a real analysis would use
# every case and the default number of starts or more.
items <- ecls_reading[1:500, -1]   # column 1 is `poverty`, not an item
fit <- fit_lta(items, n_statuses = 3, times = 4, measurement = "binary",
               n_init = 5, random_state = 1)
fit   # how common each status is at each occasion
#> 
#> =========================================================
#>              LATENT TRANSITION ANALYSIS
#> =========================================================
#> Latent statuses    : 3
#> Items x Occasions  : 5 x 4
#> Item parameters    : binary, held equal across occasions
#> Transitions        : 3 tables, one per pair of occasions
#> Converged          : TRUE (in 32 iterations)
#> Observations       : 500 (complete)
#> ---------------------------------------------------------
#>   Log-Likelihood : -2907.72
#>   Parameters     : 35
#>   AIC            : 5885.45
#>   BIC            : 6032.96
#>   SABIC          : 5921.87
#>   Rel. Entropy   : 0.8994
#>   Best solution  : found by 5 of 5 starts
#> ---------------------------------------------------------
#> Latent status prevalences by occasion:
#>    Status 1 Status 2 Status 3
#> T1   0.7485   0.2352   0.0163
#> T2   0.2277   0.6576   0.1148
#> T3   0.1269   0.6940   0.1791
#> T4   0.0151   0.1409   0.8441
#> =========================================================
#> Type summary(model) for transitions, measurement_summary(model) for items.

# One table per pair of occasions. A row is the status at the earlier
# occasion and reads across to where those children are at the next one.
transition_matrix(fit)
#> $`T1 -> T2`
#>           to
#> from          Status 1   Status 2    Status 3
#>   Status 1 0.303553944 0.69027296 0.006173099
#>   Status 2 0.001007919 0.59829623 0.400695853
#>   Status 3 0.013584478 0.01376002 0.972655498
#> 
#> $`T2 -> T3`
#>           to
#> from          Status 1    Status 2   Status 3
#>   Status 1 0.544067339 0.454248531 0.00168413
#>   Status 2 0.004339687 0.897708904 0.09795141
#>   Status 3 0.002019177 0.002034315 0.99594651
#> 
#> $`T3 -> T4`
#>           to
#> from          Status 1    Status 2  Status 3
#>   Status 1 0.067113260 0.683099250 0.2497875
#>   Status 2 0.007263395 0.077718988 0.9150176
#>   Status 3 0.008422548 0.001247657 0.9903298
#> 
```
