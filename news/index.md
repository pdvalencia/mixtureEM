# Changelog

## mixtureEM (development version)

### Class orders within groups in the constraint table

- When a constraint table names a group (`group` set on a row), the
  class numbers inside each group are part of the model: a row binds the
  class it names in that group, and under another order of that group’s
  classes the same table can fit better. The search now tries those
  orders. Next to the start built from each group’s own fit, it scores
  every combination of class orders over the groups (every combination
  that reorders one or two groups, where there are more than 2000) where
  it starts, runs the best eight a short way, and runs to the end at
  most two of those that are ahead of the first start by then. On
  simulated Poisson, negative binomial and binary sets with three or
  four classes in two or three groups, the default search now reports
  maxima 0.4 to 136 log-likelihood units higher than before on six of
  seven sets (the largest on 20,000 cases), each one reached again by
  searches of 200 to 4000 random starts. Fits whose best maximum has the
  classes lined up across groups report the same maximum, a few per cent
  slower.
- [`print()`](https://rdrr.io/r/base/print.html) and
  [`summary()`](https://rdrr.io/r/base/summary.html) of such a fit add a
  note when a group’s classes are numbered differently from the first
  group’s, matched on their item profiles, so that classes are compared
  across groups by what they look like rather than by number.

### Negative binomial items with `group`: the default prior

- With `group`, a negative binomial item’s rates now carry the default
  prior the Poisson item carries there: each group’s copy holds 1 / G of
  the constant, centred on the item’s mean count over every case, so the
  item carries one prior whether its rates are free by group or held
  equal. Before, each group’s copy took the whole constant centred on
  its own group’s mean. Fits under the default priors move slightly (by
  about 0.01 in the log-likelihood on simulated sets); plain
  maximum-likelihood fits (`bayes_constants` at zero) are unchanged.
- [`measurement_estimates()`](https://pdvalencia.github.io/mixtureEM/reference/measurement_estimates.md)
  on a negative binomial fit with `group` and no constraint table
  stopped with “no parameter packing to differentiate”. It now returns
  the estimates with their standard errors. The same fits are now also
  finished by the Newton-type step after EM, which EM alone stopped
  short of: such fits report a slightly higher maximum (by 1e-4 to 3e-3
  in the log-likelihood on simulated sets of 1,000 to 20,000 cases), the
  same one the model reaches with a constraint table.

### Faster constrained count, zero-inflated and threshold fits

- A fit with a constraint table on count, zero-inflated, negative
  binomial, nominal or ordered items now runs a staged search: twenty EM
  steps rank the random starts, the best fifth (at least four) are run
  to convergence, and where fewer than half of those reach the reported
  maximum the next starts in line are run on as well. On simulated
  stress sets the reported maximum is the one the full search finds, at
  a quarter to a half of the time. `n_starts` and `n_replicated` count
  the starts that were run to convergence. Binary and continuous items,
  and fits without a table, search as before.
- Negative binomial items evaluate their density from one table of whole
  counts per item and class, and fit the overdispersion pooled over the
  cases with each count: the same values, several times faster.
- The Newton-type finish now has exact per-case scores for zero-inflated
  and negative binomial items, instead of differencing the likelihood.
- Count and zero-inflated items with missing answers build their
  missing- and zero-cell indicators once per fit instead of at every EM
  step, the threshold update keeps the map of its coordinates for the
  whole fit, a multiple-group fit cuts each group’s columns once, and a
  tied parameter pools its numerators and denominators in one pass. The
  estimates are unchanged (equal to the last digit, or to 1e-15 for
  count items with missing answers); a constrained zero-inflated fit
  runs about a third faster, a constrained count or threshold fit with
  groups about a tenth.
- Corrected step-3 standard errors on a step 1 whose two
  parameterisations are not linearly related (ordered items with missing
  answers under a threshold table, for example) take the step-1
  curvature once, at the maximum, instead of rebuilding a Jacobian at
  every differencing point. The standard errors agree with the previous
  ones to about nine digits.
- The corrected standard errors of a multiple-group fit’s class sizes,
  and the threshold update of a constrained ordered item, skip repeated
  bookkeeping: the step-1 parameters are no longer re-packed at every
  differencing point, and the threshold update takes its derivatives
  only where it uses them. Every estimate and standard error is
  unchanged to the last digit; a constrained threshold fit with groups
  runs about a tenth faster, its standard errors about two fifths
  faster.

### Thresholds, mixed measurement and continuous groups in the constraint table

- `fit_mixture(constraints =)` now takes `parameter = "threshold"` rows
  on categorical items whose codes are ordered: the threshold with
  `category = m` is the cumulative logit of answering m or lower in that
  class. A `value` fixes it; a `label` holds it equal to other
  thresholds, across classes, cuts or items. The update is a Newton step
  on the cumulative logits, which keeps every iteration of the EM
  algorithm climbing. The category probabilities remain what
  [`measurement_estimates()`](https://pdvalencia.github.io/mixtureEM/reference/measurement_estimates.md)
  reports, marked `"threshold"`, with standard errors from the
  constrained model. Probability rows (`category` fixed, whole vector
  tied) work on ordered items as on nominal ones. The measurement
  summary’s “Constrained:” line names only the kinds of constraint a fit
  has, e.g. “2 items through their thresholds”. A tied threshold whose
  cells include a category with probability ~0 no longer stops the fit
  or
  [`measurement_estimates()`](https://pdvalencia.github.io/mixtureEM/reference/measurement_estimates.md)
  with an [`eigen()`](https://rdrr.io/r/base/eigen.html) error: it is
  held as a parameter on the boundary, with no standard error.
- Mixed measurement models (a named list for `measurement`) take the
  table: each row goes to the block holding its item and behaves there
  as it does in a model of that type alone. A label joining items of two
  types is refused, since a probability, a mean and a rate are not on
  one scale.
- With `group`, the table now covers continuous and count items (Poisson
  and negative binomial) as well as binary and nominal ones: means,
  variances and rates can be fixed in one group or held equal across
  groups, and `group_invariant_items` holds a continuous item’s mean and
  variance, or a count item’s rate, equal across groups in every class.
  A negative binomial item keeps one overdispersion per group, as
  without a table. A table that restricts nothing gives the same fit as
  the multiple-group model without one.
- Fits without these rows are unchanged.

### Fixed and equal rates on count items

- `fit_mixture(constraints =)` now takes rows on count items
  (`measurement = "count"` and `"negbin"`): `parameter = "rate"`, a
  class’s mean count, with a `value` to fix it or a `label` to hold it
  equal to other rates. A tied rate is the pooled rate of its classes; a
  negative binomial item keeps one overdispersion shared by the classes.
  Zero-inflated items (`measurement = "zip"`) take `"rate"` rows and
  `"inflation"` rows, the probability of a structural zero, fixed or
  tied in the same way.
- Poisson latent class models now run their search on the table of
  distinct response patterns when at least half the rows repeat one, as
  the categorical models already did, and no longer recompute each
  case’s log-factorial term at every step. On 50,000 cases with five
  count items a three-class fit takes about 2 seconds instead of 24. The
  starting values are the ones the full rows give, so the estimates do
  not change. Negative binomial and zero-inflated Poisson models do the
  same: on 30,000 cases with four count items a three-class negative
  binomial fit took 29 seconds instead of 210, and a two-class
  zero-inflated fit 32 instead of 530, with the same estimates.
- Zero-inflated Poisson fits compute each step for every class at once,
  so they run three to four times faster (a two-class fit on 30,000
  cases in about 4 seconds), and fits with `parameter = "threshold"`
  rows about twice as fast. Estimates are unchanged.

### Fixed and equal growth means and residual variances

- `fit_gmm(fix =)` now takes `growth_mean` and `residual_variance` rows
  besides the growth-factor variances and covariances, in the names
  [`growth_estimates()`](https://pdvalencia.github.io/mixtureEM/reference/growth_estimates.md)
  prints. A row with a `value` holds the parameter there; rows sharing a
  `label` are one parameter, such as one slope mean for two classes or
  one residual variance for several occasions. A row with no class
  stands for every class. `constraints`, the table’s name on
  [`fit_mixture()`](https://pdvalencia.github.io/mixtureEM/reference/fit_mixture.md),
  is accepted as `fix`’s other name. The fits are on the model’s own
  closed-form updates, as fast as the unconstrained ones, and each fixed
  or tied parameter counts once or not at all in BIC and the
  likelihood-ratio tests. The warning on a residual variance estimated
  below zero now writes the `fix` row that holds it at zero. Fits
  without these rows are unchanged.

### Faster standard errors for a latent transition model with predictors

- The standard errors of a one-class-chain latent transition model with
  binary items, with or without predictors of the initial status and the
  transitions, now come from the observed information computed directly
  (Louis, 1982): the expected complete-data information given the data,
  less the variance of the complete-data score, both summed exactly over
  every path of statuses a person can take. The fit used to difference
  its score once per parameter in each direction. The two agree to about
  1e-9 relative on every model checked, so no printed number changes; on
  40,000 people with one predictor the whole fit with standard errors
  takes about 5 seconds instead of 6.5 on four cores and 8.6 on one.
  Models with more than 64 paths, random intercepts, groups of items
  that differ by status, or a distal outcome keep the differenced score.

### Residual checks for a mixture regression on long data

- [`bivariate_residuals()`](https://pdvalencia.github.io/mixtureEM/reference/bivariate_residuals.md)
  now accepts a
  [`fit_mixture_regression()`](https://pdvalencia.github.io/mixtureEM/reference/fit_mixture_regression.md)
  fit with an `id` and returns five checks per outcome, each asking
  whether something the classes were meant to explain is left over:
  `Case` (people still differ beyond their class), `Pairs` (two records
  of one person are more alike than their class predicts), `Time` (the
  occasion still shifts the outcome) and `Lag1`/`Lag2` (records one or
  two positions apart are more alike than their class predicts). Each is
  a chi-square per degree of freedom for a categorical outcome and a
  scaled variance or squared correlation difference for a continuous or
  count outcome. Gaussian, binomial, Poisson, negative binomial, nominal
  and ordinal (cumulative or adjacent-category) outcomes are covered. An
  ordinal outcome’s tables are first smoothed to a one-directional
  association, its categories scored by their codes, so each statistic
  counts one parameter per column instead of one per category. For a
  continuous or count outcome, `Time` is scaled by the variance of the
  observed values, so adding a constant to the outcome leaves it
  unchanged, whatever records are missing. Fits with sampling weights
  are declined with a message. Nothing else changes.

### Corrected step-3 standard errors under a survey design

- A three-step analysis under a survey design (`strata`, `cluster`) or
  with sampling weights now measures step 1’s uncertainty the same way
  it measures step 3’s. The corrected standard errors
  (`se = "corrected"`, the default) add to step 3’s sandwich a term
  carrying step 1’s sampling variance into the step-3 estimates. Step
  3’s part already summed the scores within each primary sampling unit;
  step 1’s part was its inverse information, which treats every case as
  an independent draw and so ignores the clustering and the weights. It
  is now step 1’s own design sandwich, as
  [`link_models()`](https://pdvalencia.github.io/mixtureEM/reference/link_models.md)
  has used since it learned survey designs. A copy of a case inside its
  own sampling unit adds no information, and the corrected standard
  errors now stay where they were when every case is duplicated that
  way; under the old rule step 1’s share halved. Where the classes
  cluster, corrected standard errors of a class regression move by up to
  0.14 on the logit scale. Affected:
  [`add_covariates()`](https://pdvalencia.github.io/mixtureEM/reference/add_covariates.md),
  `fit_mixture(n_steps = 3)` with predictors or an outcome, and
  [`add_outcome()`](https://pdvalencia.github.io/mixtureEM/reference/add_outcome.md)
  with `correction = "ML"` or `"BCH"`, whenever a design or sampling
  weights other than one are present. Fits without them,
  frequency-weighted fits, `se = "robust"` and `se = "hessian"` are
  unchanged.

- `fit_lta(n_steps = 3)` under a survey design now measures its two
  steps the same way. Its corrected standard errors were one sandwich
  over the stacked estimating equations of both steps; they are now step
  3’s design sandwich plus step 1’s own design sandwich carried into
  step 3, the rule a one-model step 3 and
  [`link_models()`](https://pdvalencia.github.io/mixtureEM/reference/link_models.md)
  use. The two differ in the covariance between a sampling unit’s step-1
  and step-3 scores, which the stacked form counted and the corrected
  variance of Bakk, Oberski and Vermunt (2014), a sum of the two steps’
  own variances, does not; standard errors of the initial-status and
  transition coefficients move by up to about 0.05 on the logit scale on
  clustered simulated data. With sampling weights and no strata or
  clusters the corrected standard errors used to be model-based and ran
  about 10% narrow; they are now the same sandwich with every case its
  own unit. Unweighted and frequency-weighted fits are unchanged.

- [`add_outcome()`](https://pdvalencia.github.io/mixtureEM/reference/add_outcome.md)
  on a latent transition model fitted under a survey design or with
  sampling weights now measures the transition model the same way. Step
  1’s share of the corrected standard errors was the model’s inverse
  information; it is now the transition model’s own design sandwich, the
  matrix
  [`fit_lta()`](https://pdvalencia.github.io/mixtureEM/reference/fit_lta.md)
  itself reports under the design, so the duplication property above
  holds here too. On simulated clustered data the corrected standard
  errors of the outcome’s class means rose by 1-3%, and by about 11%
  where the statuses were weakly separated. The estimates,
  `se = "robust"`, `se = "hessian"`, and fits without a design or
  weights are unchanged. A transition model fitted before this version
  carries no copy of its prior’s curvature and keeps the old step-1 term
  until it is refitted.

- The two-step estimator (`n_steps = 2` in
  [`add_covariates()`](https://pdvalencia.github.io/mixtureEM/reference/add_covariates.md),
  [`add_outcome()`](https://pdvalencia.github.io/mixtureEM/reference/add_outcome.md)
  and
  [`fit_mixture()`](https://pdvalencia.github.io/mixtureEM/reference/fit_mixture.md))
  under a survey design or with sampling weights now measures both of
  its steps by their sandwiches. Its corrected standard errors
  (`se = "corrected"`, the default) were step 2’s inverse information
  plus step 1’s carried through, both of which treat every case as an
  independent draw, so they came out narrower than step 2’s own
  design-based errors (`se = "robust"`) alone. They are now step 2’s
  design sandwich plus step 1’s own design sandwich carried into step 2,
  the rule the three-step corrections use. On clustered simulated data
  the corrected standard errors of class regressions and outcome means
  rose by 16-52%. The estimates, `se = "robust"`, `se = "hessian"`, and
  fits without a design or weights are unchanged; the method label now
  names both steps’ estimators.

- `fit_lta(n_steps = 2)` under a survey design or with sampling weights
  follows the same rule. Step 2’s share of the corrected standard errors
  of the initial-status and transition coefficients was its inverse
  information; it is now step 2’s design sandwich, and with sampling
  weights but no strata or clusters step 1’s share is step 1’s weighted
  sandwich rather than its model-based matrix. On clustered simulated
  data the standard errors moved by up to 40%, most of them up, a few
  down. The measurement parameters still report step 1’s own standard
  errors. Estimates and fits without a design or weights are unchanged.

- [`fit_joint_classes()`](https://pdvalencia.github.io/mixtureEM/reference/fit_joint_classes.md)
  under a survey design or with sampling weights now follows the same
  rule on every path. With `n_steps = 2`, step 1 (the two latent
  variables’ separate latent class models) contributed its inverse
  information while the method label named a survey-linearized step 1;
  its share is now its own design sandwich, and the measurement
  parameters report that sandwich too. With `association = "none"` and
  no covariate on `y`, both the one-step fit and the two-step one
  ignored the design altogether and reported model-based standard
  errors; they now report the survey-linearized sandwich (one step) and
  both steps’ sandwiches (two steps). On clustered simulated data the
  standard errors of the class regressions and the association had been
  as small as half their design-based size, and a few up to 10% too
  wide. Estimates and fits without a design or weights are unchanged.

- One-step
  [`fit_lta()`](https://pdvalencia.github.io/mixtureEM/reference/fit_lta.md)
  and
  [`fit_joint_classes()`](https://pdvalencia.github.io/mixtureEM/reference/fit_joint_classes.md)
  with sampling weights but no strata or clusters now report the robust
  sandwich (`$se$method` says so), with every case its own sampling
  unit, instead of the inverse observed information. Weights make the
  estimate a pseudo-likelihood one, and the information alone ignores
  the extra spread they add; every stepwise route and the
  cross-sectional fits already measured a weighted fit this way. On
  simulated weighted data the standard errors of the initial-status and
  transition coefficients grew by up to 73%, and those of some item
  parameters more. Estimates, unweighted fits and frequency-weighted
  fits are unchanged.

- Missing predictors handled by FIML (`missing_predictors = "fiml"`)
  under a survey design or with sampling weights now measure step 1 by
  its own design sandwich, as the complete-case analysis already did: in
  the three-step, the two-step (whose step 2 is now its design sandwich
  as well) and the nested joint step 3. On clustered simulated data with
  1% of a predictor missing the corrected standard errors had been up to
  9% (three-step) and 51% (two-step) too narrow; they now sit within
  about 2% of the complete-data answer. Fits without a design or weights
  are unchanged.

- A continuous outcome related to the classes with `correction = "ML"`
  under a survey design ignored the clusters in its standard errors: the
  sandwich summed each case’s score as if every case were its own
  sampling unit. With classes that cluster, the robust standard errors
  of the class means ran about a third too narrow (0.046 against 0.069
  on one simulated design). The sandwich now sums the scores within each
  primary sampling unit and stratum, as every other step-3 sandwich
  does, and the method is labelled “Survey-linearized”. Fits without a
  design are unchanged.

### Second-order growth mixtures on data with a floor

- `fit_gmm(second_order = , psi = "variances")` on data where many cases
  sit at a scale’s lowest value searched far longer than it needed to,
  and could set aside a start that had reached a proper maximum. A class
  can close onto the cases tied at the floor, which has no maximum,
  while the wanted solution may itself have a class nearly that thin. At
  the point where a start hands over from EM to the Newton-type finish
  the two look alike; the finish could not tell them apart either, spent
  about a minute on each, and a thin start it left unconverged was set
  aside as collapsing even when it sat on a maximum. Such a start now
  runs on with plain EM for up to 200 iterations first: a maximum
  converges there (in 2 to 53 iterations on the data that motivated
  this), and a collapsing class reaches the tied cases and is set aside
  (within 70). The finish of the leading solution also stops once ten of
  its iterations together gain less than a single EM iteration may gain
  when EM declares convergence; at a maximum with a thin class it used
  to run 450-500 iterations to gain 1e-5 to 1e-4 in all. On the chapter
  9 data of Wickrama et al. (2022) the three- and four-class
  factor-of-curves fits with class-specific growth variances now take
  about one to two minutes instead of 26 to 27, reach the same maxima,
  and the three-class fit no longer warns that EM did not converge at
  its maximum. Reported log-likelihoods move by less than 2e-5. Other
  models are unchanged, except that a start the degeneracy check has
  already stopped is no longer handed to the finish, which only ever set
  it aside afterwards.

### Bug fixes

- [`growth_estimates()`](https://pdvalencia.github.io/mixtureEM/reference/growth_estimates.md),
  [`measurement_estimates()`](https://pdvalencia.github.io/mixtureEM/reference/measurement_estimates.md)
  and the mixture regression estimates warned that “the information
  matrix … is singular” whenever either of the two matrices behind their
  standard errors was, not just the one the requested `se` uses. At a
  growth mixture maximum where a growth-factor covariance sits on its
  edge, every case’s score along that direction is zero, so the outer
  product of the scores is singular while the observed information is
  not: `se = "hessian"` then gave every standard error and still said
  they were missing. The warning now speaks only about the estimator
  asked for. No standard error changes.

- `growth_estimates(se = "robust")` on a growth mixture fitted under the
  default priors gave robust standard errors that depended on how the
  fit had stored its residual variances. Once one of them came close to
  zero, so that it was allowed to cross it, the variance prior’s
  curvature entered the sandwich on the variance scale instead of the
  precision scale used everywhere else, and the robust standard errors
  moved by up to a few percent. Only the `"robust"` and `"opg"` standard
  errors of such fits change; estimates, `"hessian"` standard errors and
  fits without priors are unchanged.

- [`measurement_summary()`](https://pdvalencia.github.io/mixtureEM/reference/measurement_summary.md)
  on a multiple-group fit titled each group’s table `G1`, `G2`, … rather
  than by the group’s own levels; the titles now read, for example,
  “Categorical Probabilities: group 1978”. The returned data frame keeps
  its `block` column as before.

- An ML three-step of a continuous outcome with covariates of its own
  and a variance per class stopped with “non-numeric argument to
  mathematical function” whenever a class’s variance collapsed: the
  warning about the collapse looked for class means, which such a model
  does not have. It now names the class’s intercept and the fit is
  returned.

- A BCH three-step whose class-specific outcome variance came out at or
  below zero (BCH weights are negative where classes overlap) held it at
  a tiny floor without saying so; the default standard errors then
  failed with an error from [`svd()`](https://rdrr.io/r/base/svd.html),
  and `se = "robust"` printed the fit as if it were valid. The fit now
  stops with a short message: the weighted likelihood has no maximum on
  such data, and `variances = "equal"` or `correction = "ML"` fits it.
  Every other fit is unchanged.

- A BCH three-step with sampling or frequency weights left the weights
  out of a lone outcome’s estimates (`add_outcome(correction = "BCH")`
  without a class regression): the classification table was weighted,
  but the class means, variances and probabilities averaged every case
  equally. They are now weighted as the table is, and a weighted fit’s
  standard errors are the joint sandwich, which a survey design already
  took, in place of the unweighted one. A frequency weight of w now
  gives exactly what w copies of the row give. Unweighted fits are
  unchanged.

### The variance prior of a continuous item held equal over time

- In
  [`fit_lta()`](https://pdvalencia.github.io/mixtureEM/reference/fit_lta.md),
  [`fit_rmlca()`](https://pdvalencia.github.io/mixtureEM/reference/fit_rmlca.md)
  and `fit_higher_order(equal_measurement = TRUE)`, a continuous item
  whose parameters are held equal across occasions had its variance
  prior centred on the item’s variance with every occasion stacked into
  one column. That adds the spread of the occasion means to the centre,
  although each occasion is its own measurement equation. The centre is
  now the average of each occasion’s own variance, as the model with
  residual covariances already used, so a covariance model with no pair
  and the diagonal model carry the same prior. Penalised fits of such
  models move slightly (on simulated data the log-prior moved by 0.02 to
  0.11, and the penalised maximum with it); fits with the priors off
  (`bayes_constants = list(variances = 0)`) and items free across
  occasions are unchanged.

### The two-step with an outcome on a multiple-group fit reaches its maximum

- `add_outcome(n_steps = 2)` on a multiple-group fit (the group’s effect
  on the class estimated together with the outcome, step 1’s items held)
  was climbed by EM alone, which stopped short where a categorical
  outcome’s logits run to the boundary: on 30,000 cases 0.049 of
  log-likelihood below the maximum, and on smaller sets with category
  logits up to 0.01 away from it. Step 2 now gets the Newton-type finish
  the one-step fits have, after at most 30 EM iterations; the finish
  tries the exact curvature again once a logit reaches the boundary.
  Every log-likelihood on the simulated test sets now sits within 5e-4
  of the maximum and every estimate within 5e-4. The finish also climbs
  the structural model’s prior, which the standard errors already
  included, so at the default Bayes constants the estimates are now the
  maximum of the same penalised objective as the single-group
  two-step’s; with the constants at zero only the climb changes. A logit
  at the boundary is now held fixed in the standard errors, with a
  standard error of 0, as other routes already held it; left in, it
  could pull the other coordinates’ default (corrected) errors below
  step 2’s own. On 30,000 cases the step takes 1.5-2 s longer than
  before (with `se = "hessian"`, 12.4 s against 10.5 s for a categorical
  outcome, 4.6 s against 3.2 s for a continuous one); on 1,000 cases the
  difference is a tenth of a second.

- That step is now two to four times faster on large data. Its
  curvature, which the finish and the standard errors both need, was
  found by perturbing every structural parameter and re-evaluating the
  whole data set for each; it is now computed in closed form from one
  pass (Louis, 1982), and the finish uses it from its third iteration.
  On 30,000 cases a categorical outcome takes 5.6 s with
  `se = "hessian"` (from 12.4 s) and 6.7 s with the default corrected
  errors (from 18.9 s); a continuous one 1.4 s and 2.7 s (from 4.6 s and
  11.0 s). Log-likelihoods and estimates are unchanged to 1e-5 or better
  and step 2’s standard errors to 1e-5 relative.

- With a categorical outcome (and any class predictors discrete) the
  same step now runs on the distinct combinations of group, item
  answers, outcome and predictors, each weighted by how many cases share
  it, and then returns every case’s posterior probabilities: on 30,000
  cases with six binary items that is a few hundred rows. A categorical
  outcome now takes 0.5-0.7 s with `se = "hessian"` (from 5.4 s) and
  0.95 s with the default corrected errors (from 6.7 s). The likelihood
  is the same weighted sum, so log-likelihoods move by 1e-12, estimates
  by 1e-11 and standard errors by 1e-10 relative at most, within the
  variation these fits already showed from run to run. `se = "robust"`
  computes its meat on the cases as before. A continuous outcome or
  predictor leaves nearly every case distinct and keeps the cases; its
  fits are unchanged to the last digit, and slightly faster because the
  held item model’s likelihood is now computed once per fit rather than
  at every iteration.

- The default (corrected) standard errors of any step after a step 1
  whose classes were regressed on something (a multiple-group fit’s
  classes on the group) take step 1’s curvature from its analytic
  gradient, as other fits already did, in place of four-point
  differences of the log-likelihood: 0.25 s against 2.7 s on 30,000
  cases. Where an item probability sits at the boundary the differences
  returned rounding noise of the wrong sign there, step 1’s curvature
  then looked indefinite, and the outer-product estimator stood in for
  it, as the printed method said. The curvature is now resolved and the
  intended estimator is used: on simulated sets with such an item the
  corrected errors move by up to 10%. Fits without a boundary item are
  unchanged to 1e-5.

### Residual associations between categorical items are faster

- A model with `residual_associations` turns each class’s loglinear
  parameters into cell probabilities inside every Newton step of its
  M-step, and found each row’s maximum for that with
  [`apply()`](https://rdrr.io/r/base/apply.html), a third of the time of
  a bootstrap draw. It now takes the maximum row by row. The numbers are
  identical to the last digit; a
  [`blrt()`](https://pdvalencia.github.io/mixtureEM/reference/blrt.md)
  draw on a six-item model with one association takes about a quarter
  less time.

### Second-order growth mixtures are faster

- `fit_gmm(second_order = )` now writes out how each class’s means and
  covariances change with every parameter, instead of evaluating the
  model once per parameter in complex arithmetic. The Newton finish
  needs those rates of change twice per parameter for each curvature it
  builds, so they were four fifths of a fit’s time. The numbers are the
  same to rounding (the two forms agree to 1e-16), and log-likelihoods,
  estimates and standard errors are unchanged. On simulated sets at four
  cores a factor of curves with 15 residual covariances and 100 starts
  fits in 34 s instead of 134 s, smaller sets in a half to a quarter of
  the time, and 30,000 cases in 39 s instead of 41 s.

### Mixture regressions with binary or count outcomes are faster

- A binomial or Poisson outcome in
  [`fit_mixture_regression()`](https://pdvalencia.github.io/mixtureEM/reference/fit_mixture_regression.md)
  whose rows share a few distinct values of its predictors (a
  discrete-time hazard’s periods, a grid of occasions) is now fitted on
  those design points instead of row by row: each class’s weight and
  outcome sum are added up per point once, and the M-step’s Newton
  iterations, the densities and the scores are evaluated per point.
  Without shared terms each class’s M-step is also solved on its own.
  This is the same arithmetic in another order: log-likelihoods,
  estimates and standard errors are unchanged to rounding. A hazard
  model with 5,000 people and 39,782 person-periods fits in 7-9 s
  instead of 53-55 s, and smaller binary sets in a third to a quarter of
  the time.

### A multiple-group latent profile model with residual covariances is faster

- `fit_mixture(residual_covariances = , group = , n_steps = 1)` fits in
  about three quarters of the time it took (on 400 to 1,400 cases, 4-16
  s became 3-13 s; on 30,000 cases, 61 s became 47 s). Two changes. When
  some parameters are held equal across groups (`group_invariant_params`
  or `group_invariant_items`), the warm start no longer fits the pooled
  data as well as each group: the first group’s own fit is the reference
  the others’ classes are matched to, as it already was for the
  configural model. And each EM iteration of the main search takes one
  Newton step on the covariance matrices rather than solving their
  update, as growth models with residual covariances already did; the
  likelihood still rises at every iteration. Each group’s own fit keeps
  the full update, because it decides where the warm start begins. The
  maximum reached, the estimates and the standard errors are unchanged
  (estimates to 1e-6), and the count of starts reaching the maximum
  moves by a start either way.

- It is now about twice as fast again (3-13 s became 2-10 s; a
  1,050-case three-group fit 56 s became 21 s; the 30,000-case fit 47 s
  became 23 s). The model is fitted on data with one block of columns
  per group, each case observing only its own group’s block. The EM
  update treated the other groups’ empty blocks as missing items and
  filled them in at the current values, so each group’s means and
  covariance matrices moved only about its share of the sample toward
  their update at every iteration. Each group’s block now takes its
  update from its own cases alone (items missing inside a case’s own
  block are still filled in). The likelihood and its maxima are the
  same, so every fit reaches the same maximum with the same estimates
  (to 1e-6) in fewer iterations; on one weakly separated set two of 24
  searches settled on a different local maximum, one of them the
  highest, and more starts reach the maximum.

- When every pair of items inside each group’s block is free, the
  covariance update now has a closed form (each block’s pooled
  cross-products over its cases) and is taken directly instead of by
  iterating; the moments and the variance prior’s curvature are computed
  for all classes at once. Fits with such blocks are up to a third
  faster again (a three-group fit 3.6 s became 2.8 s, another 5.0 s
  became 3.2 s). The maxima and estimates are unchanged (to 1e-6).

### A repeated-measures model with some classes held equal over time is faster

- `fit_rmlca(invariant_classes = )` (or a `constraints` table tying some
  classes’ items across occasions) with binary or categorical items now
  accelerates EM by squared extrapolation, as the unconditional growth
  models already did. Most starts converged in 10-20 iterations, but one
  heading for a poor maximum could crawl for hundreds, and the search
  waited for it: on 50,000 cases a fit took 4-16 s depending on the seed
  and now takes 4.5-7 s. Log-likelihoods and estimates are unchanged (to
  1e-7), and the count of starts reaching the reported maximum moves by
  a start or two either way. A fit with class predictors runs plain EM
  as before.

### The ML step 3 of a continuous outcome is faster on large data

- A lone continuous outcome under `correction = "ML"`, with or without
  covariates of its own, now has its scores and curvature in closed
  form, as a categorical outcome’s already were. The standard errors no
  longer difference the likelihood over every pair of parameters, and EM
  hands over to an exact Newton finish once an iteration gains less than
  0.1, where it used to crawl on to 1e-10. The outcome-with-covariates
  M-step also folds each case’s records into one score without
  regrouping the rows (BCH estimates and standard errors are unchanged
  to the last digit). On 20,000 to 50,000 cases the step takes 25-50%
  less time (one outcome and one covariate on 50,000 cases: 17.3 to 9.1
  s). Estimates and log-likelihoods agree with the previous ones to 1e-6
  and standard errors to 3e-6 relative, except on fits already warned of
  a collapsed class variance, whose likelihood has no maximum: those
  stop at a different point along it.

### An outcome added to a latent transition model under a survey design

- [`add_outcome()`](https://pdvalencia.github.io/mixtureEM/reference/add_outcome.md)
  on a latent transition model fitted with `weights`, `strata` and
  `cluster` no longer refuses it. The design is carried as on any fit:
  the step-3 sandwiches read the strata and clusters, and step 1’s term
  in the corrected standard errors is the model’s own observed
  information, now kept beside the design-based covariance as
  `fit$se$vcov_model`. Reusing it instead of differencing step 1 takes
  the default routes on 1,500 cases from about 19 s to under a second.

### An outcome added to a latent transition model with covariates or groups

- [`add_outcome()`](https://pdvalencia.github.io/mixtureEM/reference/add_outcome.md)
  on a latent transition model now takes one fitted with
  `predictors_initial`, `predictors_transition` or `group` (with
  `distal_on = "last"`, the only choice for such a model). Each case’s
  chance of each status at the last wave is its own, given its
  covariates, and the outcome is related to it as follows. The two-step
  and BCH work from each case’s own posteriors and status probabilities,
  unchanged. An ML (or uncorrected) three-step re-estimates the status
  sizes, so it regresses the last status on the same covariates (a
  group’s dummies included) beside the outcome; the printout says so.

- Covariates on the items (`predictors_items`) are now accepted as well.
  Each case’s chance of each last status already allows for them, and
  the corrected standard errors carry the uncertainty of their slopes
  with the rest of the transition model. They act on the items, not on
  the statuses, so an ML three-step does not regress the last status on
  them, and the classification table is pooled over them, which is
  consistent as long as the outcome does not depend on them once the
  status is known. Fits without them are unchanged.

### Faster corrected standard errors for an outcome added to a latent transition model

- [`add_outcome()`](https://pdvalencia.github.io/mixtureEM/reference/add_outcome.md)
  on a latent transition model (`distal_on = "last"`, `"chain"` or
  `"both"`) corrects its standard errors for step 1 by moving the
  transition model’s parameters and reading how each case’s class or
  last-status probabilities move. That movement was differenced: two
  passes of the whole model per parameter, each a forward pass per
  quadrature node under a random intercept. It is now exact: each
  probability the outcome model reads is a joint probability of the
  responses and one class or status, and its derivative is the
  transition model’s own case score with that class or status held
  fixed, one pass per class or status. The step-1 case scores come from
  the same pass. On 20,000 cases with a random intercept the corrected
  two-step went from 60 to 6 seconds, BCH from 60 to 5 and ML from 65 to
  10-12. Estimates are unchanged and standard errors agree with the
  previous ones to finite-difference precision (below 2e-6 relative).

### Faster corrected standard errors for a three-step latent transition model

- `fit_lta(n_steps = 3, correction = "ML")` with modal assignment
  carries step 1’s uncertainty into step 3’s standard errors through the
  cross derivative of step 3’s likelihood in the two steps’ parameters.
  Step 3 reads step 1 only through the classification-error tables, so
  that derivative is now taken through the tables’ cells by the chain
  rule instead of by differencing the whole step-3 likelihood once per
  pair of parameters; step 1’s curvature is taken from its differenced
  scores, and step 3’s own curvature is the one the uncorrected variance
  has already computed. With a distal outcome step 3 cannot be collapsed
  to response patterns, and on large samples this was most of the fit’s
  time: on 30,000 cases with three statuses and three occasions the
  whole fit went from 252 to 110 seconds. The standard errors agree with
  the previous ones to finite-difference precision (relative differences
  below 1e-5 on every model checked).
- `logLik(step = 3)`, [`AIC()`](https://rdrr.io/r/stats/AIC.html) and
  [`BIC()`](https://rdrr.io/r/stats/AIC.html) on a `correction = "BCH"`
  three-step latent transition model now read the BCH objective that
  step 3 maximises (the transitions’ plus any distal outcome’s term) and
  its parameter count. Before, they read the uncorrected fit that starts
  the BCH step; `fit$loglik` and the printout were already right.

### One shared variance for a latent transition model’s distal outcome

- `fit_lta(n_steps = 3, distal = )` takes `distal_variances = "equal"`:
  a Gaussian outcome gets one variance shared by every status (or, with
  `distal_on = "path"`, every status path), and only its means differ.
  Under `correction = "BCH"` the shared variance pools the cells’
  weighted sums of squares, so it stays positive on weakly separated
  statuses and thinly populated paths, where a cell’s own BCH-weighted
  variance can be zero or negative and the fit was refused; that refusal
  now names the option. Under `correction = "ML"` it is one parameter of
  step 3’s likelihood, and step 3’s BIC compares the two choices.
- The default, `NULL`, keeps every existing fit as it was: one variance
  per row of the outcome’s table, except for `distal_on = "chain"` or
  `"both"` in two or three steps, which keep
  [`add_outcome()`](https://pdvalencia.github.io/mixtureEM/reference/add_outcome.md)’s
  default of one shared variance; an explicit `"free"` there now gives
  each class its own. Not yet available with `distal_on = "chain"` or
  `"both"` in one step. No existing number changes.

### Class predictors and a distal outcome in one step

- `fit_mixture(predictors = , outcome = , n_steps = 1)` now fits the
  measurement model, the regression of the classes on the predictors and
  the outcome’s dependence on the classes as one model. The outcome may
  be continuous or categorical, with or without `outcome_covariates`
  (pooled slopes; class-specific `slopes` for a categorical outcome),
  with missing values on it handled in the likelihood. Before, the two
  arguments could not be combined in
  [`fit_mixture()`](https://pdvalencia.github.io/mixtureEM/reference/fit_mixture.md),
  and the legacy `structural = list(...)` route to the same model
  stopped with an error before fitting.
- Its standard errors, for the class regression and the outcome alike,
  are the whole model’s observed information (the sandwich under
  `se = "robust"` or a survey design), and the fit is finished at the
  exact maximum of the objective it reports, priors included.
  [`summary()`](https://rdrr.io/r/base/summary.html),
  [`coef()`](https://rdrr.io/r/stats/coef.html),
  [`vcov()`](https://rdrr.io/r/stats/vcov.html),
  [`confint()`](https://rdrr.io/r/stats/confint.html),
  [`analytical_wald_test()`](https://pdvalencia.github.io/mixtureEM/reference/analytical_wald_test.md)
  and
  [`outcome_contrasts()`](https://pdvalencia.github.io/mixtureEM/reference/outcome_contrasts.md)
  read it as they read a lone class regression or outcome;
  [`coef()`](https://rdrr.io/r/stats/coef.html),
  [`vcov()`](https://rdrr.io/r/stats/vcov.html),
  [`confint()`](https://rdrr.io/r/stats/confint.html) and
  [`analytical_wald_test()`](https://pdvalencia.github.io/mixtureEM/reference/analytical_wald_test.md)
  now also read the class regression of the stepwise joint model from
  `add_outcome(predictors = )`, which they refused before.
- Without `n_steps = 1` the combination still stops, now with a message
  naming both routes: one step here, or the stepwise
  `add_outcome(fit, outcome, predictors = )`. Not yet available in one
  step with `predictors_items`.
- `group` works beside the outcome in one step. With
  `group_effects = "both"` or `"prevalence"` the group’s dummies join
  the class regression after any `predictors`, the same class regression
  [`add_outcome()`](https://pdvalencia.github.io/mixtureEM/reference/add_outcome.md)
  fits on a group fit, now estimated with the group’s item parameters;
  `predictors` may be left out, so
  `fit_mixture(group = , outcome = , n_steps = 1)` is the one-call form
  of fitting a group model and adding its outcome.
  `group_effects = "measurement"` keeps the class sizes pooled. Without
  `n_steps = 1` a group fit with an outcome still points to
  [`add_outcome()`](https://pdvalencia.github.io/mixtureEM/reference/add_outcome.md),
  now naming the one-step route too. `missing_predictors = "fiml"`
  integrates a missing predictor here as without `group`.
  `target_class`, `group_prevalence_equal` and `prevalence` rows in
  `constraints` are not yet available in this model.
- `missing_predictors = "fiml"` works beside the outcome: a case with a
  missing class predictor stays in, its class membership averaged over
  the values that predictor could take, with the outcome’s evidence
  about the case’s class weighed in as well. The predictors’ own model
  is reported and counted in the parameters, and the effect sizes
  average over the same values. A covariate of the outcome itself must
  still be complete.
- `target_class` works beside the outcome as it does alone: the
  predictors move one class’s odds against all the others, every other
  class’s slopes are held at zero against a non-target reference, those
  slopes carry no variance, and `start_from` keeps the named class’s
  number.

### Smaller changes

- A one-step multiple-group fit with a class regression beside a distal
  outcome (the group, `predictors`, or both) searches in two stages:
  every start for 20 iterations, the best fifth (at least four) on to
  convergence beside the warm start, the class regression taking one
  Newton step per EM iteration until the finish. On 30,000 cases in two
  groups a fit with a predictor and a distal outcome went from 92 to 16
  seconds at eight cores. On twenty simulated data sets, with and
  without gaps, the maxima, estimates and standard errors are those of
  the search that runs every start to convergence; the count of starts
  that reached the reported solution is now out of the starts run to
  convergence.

- The same two-stage search now covers a one-step multiple-group fit
  with a class regression and no outcome
  (`fit_mixture(group = , predictors = , n_steps = 1)`), with a first
  pass of 30 iterations rather than 20. Without an outcome only the
  items tell the classes apart, and on a set with missing item responses
  the starts bound for the maximum climb slowly: after 20 iterations
  every shortlisted start was bound for a lower peak. After 30, on seven
  simulated sets (one with missing items, one of 30,000 cases) at three
  seeds each, every fit reached the maximum of the search that runs
  every start to convergence. On 30,000 cases in two groups the fit went
  from about 160 to 40 seconds at four cores. No estimate changes.

- The one-step standard errors of a class regression, alone or beside an
  outcome, difference the scores one parameter at a time; on a large
  sample those columns now run on the fit’s workers. The matrix is the
  same to the last digit.

- The class regression’s prior is no longer recomputed over every case
  at each EM iteration where the M-step has just computed the same class
  probabilities, and the M-step computes them once instead of twice when
  the covariates are continuous. No number changes.

- The prior of a multiple-group fit’s items keeps the groups’ stacked
  data and their marginals between iterations instead of rebuilding
  them, and a staged search runs its warm start beside the shortlisted
  starts instead of after them. Neither moves a number.

- A one-step joint fit whose categorical outcome leaves a category
  impossible in some class, with another logit of that class measured
  from it (a flat direction that stopped inside the wall), reported no
  standard errors for the class regression or the outcome. Such a logit
  is now held as fixed, as a logit at the wall already was. Under
  `missing_predictors = "fiml"` neither rule reached the outcome’s
  logits at all, so a walled one did the same; they now apply there too.

- [`print()`](https://rdrr.io/r/base/print.html) of a one-step fit whose
  outcome has gaps while its items are complete no longer shows
  `Missing Data : 0 / ... cells (0.0%) in 0 items — NA`. The items’ line
  appears only when an item has a gap, and a new `Missing Outcome` line
  counts the cases kept without an outcome value.
  `$missing_data$structural_handled_by` no longer names a covariate rule
  for an outcome that has no covariates. Nothing numerical changes.

- A categorical outcome with covariates of its own
  (`outcome_covariates`, `add_outcome(covariates = )`, pooled or
  class-specific `slopes`) now carries the categorical prior
  (`bayes_constants$categorical`) that the same outcome without
  covariates already carried: `categorical / K` pseudo-observations per
  class at the outcome’s observed distribution, spread evenly over the
  distinct covariate patterns of the cases that observe the outcome. It
  applies wherever the outcome is estimated: in one step, in two steps
  and in step 3 under `"ML"` or `"BCH"`, and its curvature enters the
  standard errors. Before, such an outcome alone was fitted by plain
  maximum likelihood inside an otherwise penalised model. Under the
  default priors its coefficients move by up to a few thousandths on
  moderate classes and by up to 0.1-0.2 when a class is small; with
  `categorical = 0` nothing changes.

- A distal outcome fitted in one step
  (`fit_mixture(outcome = , n_steps = 1)`) now gets standard errors from
  the whole model’s observed information (the sandwich under
  `se = "robust"` or a survey design) when it is categorical or has
  covariates of its own (`outcome_covariates`, pooled or class-specific
  `slopes`), as a lone continuous outcome already did. Before, these
  outcomes reported the M-step’s standard errors, which treat each
  case’s class as known: 0.60-0.97 of the correct values on simulated
  factor mixtures with two and three classes, with and without missing
  outcomes. Estimates do not change.
  [`summary()`](https://rdrr.io/r/base/summary.html) names the estimator
  (“Observed information (one step)”).

- Sorting the classes by size now carries a categorical outcome’s
  covariance with them in every block: each non-reference category of a
  pooled outcome (before, only the first category’s class intercepts
  were reordered), and the per-class covariances of an outcome with
  class-specific slopes (before, not reordered, so a one-step fit could
  print one class’s standard errors beside another class’s
  coefficients).

- A continuous outcome now carries the same weak variance prior as every
  continuous indicator (`bayes_constants$variances`): `variances / K`
  pseudo-cases per class at the outcome’s observed variance, taken over
  the cases that have it, with or without covariates of its own
  (`outcome_covariates`, `add_outcome(covariates = )`). It applies
  wherever the outcome is estimated: in one step
  (`fit_mixture(outcome = , n_steps = 1)`), in two steps and in step 3
  under `"ML"` or `"BCH"`. Before, the outcome alone was fitted by plain
  maximum likelihood inside an otherwise penalised model, so the finish,
  the ranking of restarts and the standard errors each saw a slightly
  different objective. Under the default priors the outcome’s variances
  move by up to a few thousandths and the log-likelihood by about 1e-4;
  the class means barely move. A plain maximum-likelihood fit with a
  continuous outcome now needs `variances = 0` beside `categorical = 0`
  and `latent = 0`.

- The ML step 3 of a lone outcome (continuous or categorical) now gives
  the class sizes it estimates the latent prior
  (`bayes_constants$latent`) that every joint fit gives them, and its
  standard errors are taken from the curvature of the penalised
  objective it maximises. Step-3 estimates move by up to a few
  thousandths under the default priors.

- With every `bayes_constant` at 0 (plain maximum likelihood) nothing
  changes.

- [`fit_mixture_regression()`](https://pdvalencia.github.io/mixtureEM/reference/fit_mixture_regression.md)
  now also catches a class whose binomial or count coefficients run off
  along a direction the data cannot pin down when the fit stopped before
  that direction became numerically singular: moving the class’s
  coefficients along it until the linear predictor changes by 10 logits
  must cost at least 0.5 in log-likelihood. Such coefficients get no
  standard error and the fit warns, as before for the more extreme
  cases. On the stress sets this flags a hazard class with no early
  events (one direction) and a sparse binary class (two directions) that
  were missed; fits without such a class are unchanged.

- `add_covariates(confounders = )`, a treatment’s average effect on
  class membership, now works on a multiple-group fit whose classes
  differ in size by group, with any treatment. The group stays in step 3
  and each group gets its own classification table. When the treatment
  is the group itself nothing more is needed; otherwise the group also
  enters the propensity model, the classes are regressed on the
  treatment, the group and their product (so the effect may differ by
  group), and the printed effect is the class shares averaged over the
  groups’ mix in the data. Every treatment level must occur in every
  group. Before, the call stopped.

- [`print()`](https://rdrr.io/r/base/print.html) on an
  [`add_covariates()`](https://pdvalencia.github.io/mixtureEM/reference/add_covariates.md)
  fit of a multiple-group model no longer fails; the by-group class
  sizes it points to are step 1’s.

- `add_outcome(mediators = )` now works on a multiple-group fit whose
  classes differ in size by group. As with a lone outcome there, the
  classes are regressed on the group (and any `predictors`) in the same
  step-3 model as the mediator and the outcomes, and the correction uses
  one classification table per group, under `"BCH"` (the default) or
  `"ML"`.
  [`mediation_effects()`](https://pdvalencia.github.io/mixtureEM/reference/mediation_effects.md)
  reads the result as on any other fit. Before, the call stopped.

- `add_outcome(n_steps = 2)` now works on a multiple-group fit whose
  classes differ in size by group. Step 1’s items are held, and the
  group’s effect on the classes is estimated together with the outcome
  by maximising the full likelihood, so the two-step on these fits is
  the same model as the three-step, without a classification table. The
  standard errors come from one covariance over the class regression and
  the outcome; under the default `se = "corrected"` they include step
  1’s uncertainty (Bakk and Kuha, 2018). Further `predictors` join the
  group in the same model.

- The multiple-group vignette is now
  [`vignette("multiple_group_lca")`](https://pdvalencia.github.io/mixtureEM/articles/multiple_group_lca.md),
  titled “Multiple-Group Latent Class Analysis”, since it covers more
  than the grade comparison; `vignette("mglca_yrbs")` is gone. Its
  General Social Survey section now names every item’s categories. No
  estimate changes.

- `add_outcome(confounders = , causal = )`, the average effect of class
  membership on an outcome, now works on a multiple-group fit whose
  classes differ in size by group. The group is one more confounder: it
  enters the propensity model beside the named confounders and appears
  in `$balance`. The BCH weights come from one classification table per
  group, built from every case, including those missing the outcome. All
  three estimators are available, and the effect is averaged over the
  whole sample. A multiple-group fit with the same class sizes in every
  group (`group_effects = "measurement"`) is refused. Before, the call
  went ahead and ignored the groups. On seven simulated data sets with a
  known effect, the per-group tables recovered it more closely than one
  pooled table in 32 of 42 set, outcome and estimator combinations, and
  in all six at n = 30,000.

- [`link_models()`](https://pdvalencia.github.io/mixtureEM/reference/link_models.md)
  names a covariate passed as a bare vector after the variable itself
  (`predictors_initial = d$female` gives `female`), as
  [`fit_mixture()`](https://pdvalencia.github.io/mixtureEM/reference/fit_mixture.md)
  does, rather than after the argument. Only labels change.

- [`measurement_estimates()`](https://pdvalencia.github.io/mixtureEM/reference/measurement_estimates.md)
  on a
  [`fit_joint_classes()`](https://pdvalencia.github.io/mixtureEM/reference/fit_joint_classes.md)
  model lists each variable’s items under its own classes, in columns
  `variable` and `class`, with the items’ own names. It used to show the
  empty columns and classes the model pads the smaller variable with,
  labelled by occasion and status, and counted them as boundary
  estimates. The estimates and standard errors themselves are unchanged.

- A multiple-group model with `constraints` now also starts from each
  group fitted alone under its own rows of the table, set side by side,
  beside the random starts. Where the table ties nothing across groups
  the model’s maximum is exactly those groups’ maxima together, so the
  search finds it with far fewer starts: Dayton and Macready’s (2002)
  M_1G (L² 3.13 on 6 df) is now reached with 50 starts, where it took
  several hundred. Fits that already reached their maximum are
  unchanged.

### Constraints on a multiple-group model, mirrored error rates and fixed class sizes per group

- `fit_mixture(constraints = )` now works together with `group` on
  binary and nominal items. A `group` column names the group a row is
  about (a level of the grouping variable or its number); `NA`, or no
  `group` column, means every group, so one label shared by rows of
  several groups holds the parameter equal across them. Partial
  invariance is a few rows, and `group_invariant_items` combine with the
  table. This writes Dayton and Macready’s (2002) multiple-group scaling
  models on the bundled `stouffer_toby` data: all fifteen models of
  their Table 2 are fitted, with intrusion and omission error rates tied
  within or across the three versions and an unscalable class.
- A new `mirror` column: a labelled row of a binary item with
  `mirror = TRUE` is 1 minus the label’s value, which holds an error
  rate equal in both directions. McCutcheon’s (2002) H4 (L² 3.66 on 10
  df, as printed) is now one table.
- A row `parameter = "prevalence"` with a `class`, a `group` and a
  `value` fixes that class’s size in that group (with
  `group_effects = "both"` or `"prevalence"`); the group’s other classes
  share what is left. A size of 0 writes a class that cannot occur in
  one group (Dayton and Macready’s M3, L² 22.11 on 22 df).
- Constrained multiple-group fits estimate every group’s item parameters
  in one table and reach the same fit as the group engine when the table
  restricts nothing; multiple-group fits without `constraints` are
  unchanged. [`predict()`](https://rdrr.io/r/stats/predict.html) and
  [`absolute_fit()`](https://pdvalencia.github.io/mixtureEM/reference/absolute_fit.md)
  handle them per group. Not yet available with continuous, ordinal or
  count items, mixed measurement, `residual_covariances`,
  `residual_associations`, `located`, `predictors_items`,
  `group_invariant_params`, `start_from` or `refine_from`, nor
  `prevalence` rows with `predictors` or `group_prevalence_equal`.
- [`print()`](https://rdrr.io/r/base/print.html) counts a mirrored cell
  in its label’s tie.

### Fixed values on a latent transition model’s items

- `fit_lta(constraints = )` takes rows with a `value` as well as rows
  with a `label`: a status’s probability of a 1 on a binary item is then
  fixed, at one occasion (`block`) or at every occasion (`block = NA`),
  under any `measurement_invariance`. A fixed cell costs no parameter,
  has no standard error or prior term, is not flagged as a boundary
  estimate, and the statuses keep the numbers the table gives them;
  [`print()`](https://rdrr.io/r/base/print.html) names the fixed cells.
  This writes two classic confirmatory latent Markov models (Langeheine
  & van de Pol, 2002) on the bundled `life_satisfaction` panel: a
  random-response status answering at 0.5 (L² 112.8, df 21, as printed)
  and the partially latent mover-stayer model, whose stayers are
  statuses fixed at 1 and 0 that `forbidden_transitions` keeps in place
  (119.2 on 24 df with stationary transitions, 11.0 on 18 df without, as
  printed). Fits without fixed values are unchanged. Not yet available
  on polytomous, ordinal or continuous items, on
  [`fit_rmlca()`](https://pdvalencia.github.io/mixtureEM/reference/fit_rmlca.md),
  or with `n_classes > 1`, `mover_stayer`, `random_intercept`,
  `predictors_items`, `group` or `n_steps > 1`.

### Two-step corrected standard errors with a step-1 parameter at the boundary

- The two-step’s corrected standard errors (Bakk & Kuha, 2018) add step
  1’s uncertainty through the cross derivative of the joint
  log-likelihood in the step-1 and step-2 parameters. That derivative
  was a four-point second difference of the summed log-likelihood, which
  rounds away a cross term as small as the one of an item probability
  estimated at 1.000000; step 1’s variance of that probability is
  enormous, and the product of the two inflated the corrected errors 6
  to 342 times on simulated multiple-group fits without priors, where
  the three-step’s stayed within 1.2 to 4.8 times its own. The cross
  derivative is now taken case by case from the posterior (exact, by
  Fisher’s identity), and a step-1 parameter whose variance implies an
  information below what the second difference can resolve is held fixed
  in the correction, as the three-step already holds it. The two-step’s
  ratios on the same fits are 1.3 to 4.2. Every other two-step fit’s
  corrected errors move by about one part in a million.

### A multiple-group fit is a three-step fit with a classification table per group

- `fit_mixture(group = )` with `group_effects = "both"` (the default) or
  `"prevalence"`, and without `n_steps = 1`, used to fit step 1 with one
  set of class sizes for everyone and then correct step 3 with one
  classification table pooled over the groups. When the groups’
  measurement models differ, those tables differ too, and the pooled
  correction left the per-group class sizes biased: on simulated
  populations of 200,000 cases the share of a class in a group missed
  its true value by up to .29. Step 1 now regresses the classes on the
  group, so each group’s posteriors use its own class sizes, and step 3
  corrects with one table per group (Vermunt & Magidson, 2021). On the
  same populations the shares are then within .02 of the truth. Printed
  per-group class sizes on such fits change, and step 1’s
  log-likelihood, AIC and BIC now include the group regression’s
  parameters; it equals the `n_steps = 1` fit’s.
- [`add_covariates()`](https://pdvalencia.github.io/mixtureEM/reference/add_covariates.md)
  on such a fit now adds its predictors beside the group (the same model
  as `fit_mixture(group = , predictors = )`) instead of refusing, under
  the ML correction, BCH (whose weights are now built group by group,
  from each group’s own table) or the two-step. The two-step needs no
  table: it holds the measurement model fixed and refits the class
  regression, the group included, on the full likelihood; with the group
  alone it returns step 1’s own regression.
- [`add_outcome()`](https://pdvalencia.github.io/mixtureEM/reference/add_outcome.md)
  on such a fit relates a distal outcome to the classes instead of
  refusing. The group stays a class predictor, in one joint step-3 model
  with the outcome (and with any `predictors`), so the class sizes stay
  each group’s own; the correction is ML or BCH with one table per
  group, the default being the one a lone outcome takes (BCH for a
  continuous outcome, ML for a categorical one). Its standard errors
  carry step 1’s uncertainty, the group regression included. A distal
  outcome through `fit_mixture(group = , outcome = )` in one call is
  still refused, now with a message pointing to
  [`add_outcome()`](https://pdvalencia.github.io/mixtureEM/reference/add_outcome.md).
- `missing_predictors = "fiml"` works on such a fit, in
  [`add_covariates()`](https://pdvalencia.github.io/mixtureEM/reference/add_covariates.md),
  in `add_outcome(predictors = )` and in the one call
  `fit_mixture(group = , predictors = )`: a case missing a predictor is
  kept, and the values it could take are integrated through its own
  group’s classification table (ML three-step) or through its item
  likelihood (two-step). The predictors’ normal model conditions on the
  group, so a missing predictor’s distribution may differ by group. BCH
  still refuses it. The same holds for a step 1 whose covariate acts on
  the items directly (`predictors_items` beside `predictors`), whose
  step 3 corrects with a table per value of that covariate:
  `missing_predictors = "fiml"` no longer refuses it.
- When every item is free in every group, which class of one group pairs
  with which class of another is fixed by the solution alone (permuting
  one group’s classes leaves step 1’s fit unchanged), and an outcome’s
  class means pool the classes as paired. Check the item profiles group
  by group before reading them.
- The standard errors of the corrected step 3 are now computed on the
  distinct response patterns for categorical measurement models fitted
  by group as well, which makes them several times faster on large
  samples (30,000 cases: 135 s to 15 s). The numbers do not change
  beyond 1e-6.

### Separation in the class regression is flagged

- When a value of a covariate occurs in one class only, the regression
  of the classes on it has no finite estimate: the fit improves without
  limit, and its standard error used to print as a small number (a large
  one under the ML correction, almost zero under BCH). On every route
  (`correction` ML, BCH and none, the two-step and the one-step) such a
  coefficient now gets an `NA` standard error and one warning names its
  covariate. The check reads whether the data still carry information
  about the coefficient, so a large slope that does have a finite
  estimate is left alone. Estimates do not change; only the flagged
  standard errors do.

### Standard errors: what was computed is said

- Each section of [`summary()`](https://rdrr.io/r/base/summary.html) on
  a stepwise fit now names the standard errors it shows. When `se` is
  set explicitly on a route that cannot provide it
  (`correction = "none"`, whose SEs treat the assigned classes as known;
  BCH with `se = "hessian"`, which reports the sandwich; and the
  one-step outcome, whose SEs are the M-step’s for some outcome
  families), a short message says what was reported instead. No number
  changes.

### `logLik()`, `AIC()` and `BIC()` on a stepwise fit report step 1

- On a fit estimated in two or three steps (any
  [`fit_mixture()`](https://pdvalencia.github.io/mixtureEM/reference/fit_mixture.md)
  call with `predictors`, `outcome` or `group` and no `n_steps = 1`, and
  every
  [`add_covariates()`](https://pdvalencia.github.io/mixtureEM/reference/add_covariates.md)
  or
  [`add_outcome()`](https://pdvalencia.github.io/mixtureEM/reference/add_outcome.md)
  result), [`logLik()`](https://rdrr.io/r/stats/logLik.html) returned
  the structural model’s pseudo-likelihood while
  [`print()`](https://rdrr.io/r/base/print.html) showed the measurement
  model’s. A loop of `BIC(fit)` over numbers of classes therefore
  compared step-3 numbers.
  [`logLik()`](https://rdrr.io/r/stats/logLik.html),
  [`AIC()`](https://rdrr.io/r/stats/AIC.html) and
  [`BIC()`](https://rdrr.io/r/stats/AIC.html) now return the printed
  step-1 values, the ones class enumeration needs;
  `logLik(fit, step = 3)` gives the structural model’s. A three-step
  [`fit_lta()`](https://pdvalencia.github.io/mixtureEM/reference/fit_lta.md)
  does the same. The values
  [`logLik()`](https://rdrr.io/r/stats/logLik.html) returns on stepwise
  fits change; nothing else does.

### Confirmatory and located latent class models: two vignettes, five classic tables

- [`vignette("confirmatory_lca")`](https://pdvalencia.github.io/mixtureEM/articles/confirmatory_lca.md)
  shows how to write a hypothesis about the classes into
  `fit_mixture(constraints = )`: classes that always answer the same way
  next to an intrinsically unscalable class (Goodman, 1975), items that
  work the same way within a class or in every class (parallel
  indicators), two items that mirror each other within a class (by
  reversing one item), and a class that answers at random, its
  probabilities fixed at one half.
- [`vignette("types_or_continuum")`](https://pdvalencia.github.io/mixtureEM/articles/types_or_continuum.md)
  asks whether the classes are kinds of people or points on one
  dimension, with `fit_mixture(located = TRUE)` and
  [`types_or_continuum()`](https://pdvalencia.github.io/mixtureEM/reference/types_or_continuum.md),
  on three tables that give the three answers: a continuum, a model only
  the located form can identify, and types.
- Every statistic either vignette prints for a published model equals
  the printed table.
- Five datasets from Hagenaars and McCutcheon’s *Applied Latent Class
  Analysis* (2002). `stouffer_toby` holds Stouffer and Toby’s (1951)
  four role-conflict dilemmas in their three versions (216 students
  each). `life_satisfaction` holds life satisfaction in five waves of
  the German Socio-Economic Panel (5,147 respondents, with sex).
  `abortion_1982` holds four reasons for a legal abortion from the 1982
  General Social Survey (1,659 respondents), rebuilt from the survey
  file. `back_pain` holds five symptoms of 527 people with back pain.
  `political_action` holds five indices of political orientation from
  the 1974 Political Action Study (1,437 respondents), four with three
  levels and one yes/no. Each help page lists the published fits it
  reproduces with the priors switched off.
- [`types_or_continuum()`](https://pdvalencia.github.io/mixtureEM/reference/types_or_continuum.md)
  could not refit a model fitted inside a function (`n_classes = k` with
  `k` gone), and failed with “object ‘k’ not found”. It now writes the
  number of classes in. When the call still refers to something it
  cannot find, it says so and asks for the located fit through
  `located`.
- [`measurement_summary()`](https://pdvalencia.github.io/mixtureEM/reference/measurement_summary.md)
  of a located fit with `class_scores = "estimated"` labelled the scores
  “fixed”. It now says the ends are fixed and the middle estimated. No
  number changes.

### The uncorrected step 3 honours modal assignment and sampling weights

- [`add_covariates()`](https://pdvalencia.github.io/mixtureEM/reference/add_covariates.md)
  and
  [`add_outcome()`](https://pdvalencia.github.io/mixtureEM/reference/add_outcome.md)
  with `correction = "none"` ignored `assignment = "modal"`: the
  structural model was always fitted to the step-1 posterior
  probabilities, so the classify-analyze approach ran as proportional
  assignment. It is now fitted to each case’s modal class. **Estimates
  and standard errors under `correction = "none", assignment = "modal"`
  change**; under proportional assignment they do not.
- The same uncorrected step 3 dropped the sampling weights whenever no
  case was left out for a missing predictor, and used them when one was,
  so one missing value could move every estimate. Every case is now
  weighted by its sampling weight. **Weighted fits under
  `correction = "none"` change.**
- `add_outcome(outcome = "y", data = d)` failed with “`outcome` has 1
  rows”. It now says to name a column of `data` with a formula,
  `outcome = ~ y`.

### A categorical outcome’s standard errors follow `se` under the ML step 3

- `add_outcome(correction = "ML")` with a categorical outcome ignored
  `se`: whatever was asked for, it reported the step-3 sandwich, the
  estimator `se = "robust"` names. `se = "hessian"` now gives the
  inverse observed information, and `se = "corrected"`, the default,
  gives the sandwich plus the uncertainty carried over from step 1’s
  estimates through the classification table (Bakk, Oberski & Vermunt,
  2014), as a continuous outcome already did. **Default standard errors
  grow**, little where the classes are well separated (under 1% on a
  four-class profile model at a relative entropy of .89), and the
  printed omnibus test and intervals move with them. Estimates and
  `se = "robust"` do not change.
  [`summary()`](https://rdrr.io/r/base/summary.html) now names the
  estimator above a categorical outcome’s table, as it does for class
  predictors.
- A categorical outcome’s omnibus line in
  [`summary()`](https://rdrr.io/r/base/summary.html) now names its
  scale: “probability scale” without covariates, “log-odds scale” with
  them. The two are different statistics for the same hypothesis, and
  the unadjusted and adjusted lines could be read as comparable when
  they are not. The log-odds form of the unadjusted test stays in
  `$outcome$omnibus_logit`. No number changes.
- With covariates of a continuous outcome,
  [`summary()`](https://rdrr.io/r/base/summary.html) labels the class
  intercepts as the means at covariates held at zero, as it already did
  for a categorical outcome’s predicted probabilities.
- [`classification_diagnostics()`](https://pdvalencia.github.io/mixtureEM/reference/classification_diagnostics.md)
  no longer prints the class-separation matrix’s internal `attr(,"min")`
  beneath it.

### The causal effect of class membership on an outcome

- `add_outcome(fit, outcome, confounders = ~ ..., causal = ...)` answers
  “how would the outcome differ had everyone been in class t rather than
  class 1?” instead of “do the classes differ on it?”, when variables
  that push people into a class also move the outcome. Each case’s
  propensity, its probability of each class given the confounders, comes
  from an ML-corrected step 3 of class on the confounders. Three
  estimators: `"bray"`, one generalized-propensity weight per case on
  modal BCH weights (Bray, Dziak, Patrick & Lanza, 2019);
  `"ps_covariate"`, the propensities, their squares and products as
  covariates of the outcome, the effect averaged over the sample; and
  `"class_ipw"`, a weight per case and class, whose intervals are wide
  and which can fail with a small class (both Lê, Clouth & Vermunt,
  2025). The weights enter after the BCH correction, never the
  classification table. The outcome is continuous or binary; for a
  binary outcome `"ps_covariate"` fits a logit kept off 0 and 1 by one
  pseudo-case per class, and where BCH pushes a class’s share of the
  outcome outside 0-1 it says so and points to
  `outcome_type = "continuous"`. The default, when `confounders` is
  given alone, is `"ps_covariate"`: in a simulation over 18 conditions
  it stayed within a few percent of the true effect wherever the effect
  is the same for people with different confounders, where `"bray"`
  shrank it 15-30% toward zero. Its printout names the condition it
  rests on, and `"bray"` is the check.
- The result carries the effects with case-clustered sandwich standard
  errors (the weights treated as known, so slightly narrow), the
  counterfactual class means, and the two diagnostics the estimate must
  be read with: `$overlap`, the range of each class’s propensity, and
  `$balance`, each confounder’s standardized difference between the true
  classes before and after weighting. The printout flags poor overlap,
  extreme weights or confounders left unbalanced.
- Not yet available with outcome covariates, class predictors,
  mediators, the two-step, sampling weights, missing confounders, or
  models other than
  [`fit_mixture()`](https://pdvalencia.github.io/mixtureEM/reference/fit_mixture.md)’s.
  Nothing else
  [`add_outcome()`](https://pdvalencia.github.io/mixtureEM/reference/add_outcome.md)
  returns changes.

### The causal effect of a treatment on class membership

- `add_covariates(fit, ~ treatment, confounders = ~ ...)` answers “how
  would the class shares differ had everyone received this treatment
  rather than the reference one?” instead of “do the treated tend to be
  in other classes?”, when variables that decide who is treated also
  push people into a class (Clouth, Pauws, Mols & Vermunt, 2022). Each
  case is weighted by one over its probability of the treatment it got
  given the confounders, from a logit (multinomial for a treatment of
  three or more groups) of the treatment on the confounders; the weights
  multiply the ML step 3’s contributions only, never the classification
  table.
- `$treatment_effect` holds each class’s share under each treatment
  level, the differences from the reference level with standard errors
  (weights treated as known, so slightly narrow), and the diagnostics:
  `$overlap`, `$balance` (each confounder’s standardized difference
  between the treatment groups, before and after weighting) and the
  weights. The printout gives the effects in one line each and flags
  poor overlap, extreme weights or confounders left unbalanced.
- Three-step ML only, on a
  [`fit_mixture()`](https://pdvalencia.github.io/mixtureEM/reference/fit_mixture.md)
  model without sampling weights, groups or `target_class`; a missing
  treatment or confounder is refused with a message.
- The ML step 3 of a class regression whose predictors take few distinct
  values (a treatment, a grouping variable, a few dummies) now runs on
  one row per predictor pattern, and its corrected standard errors on
  one row per response-pattern-and-predictor cell, where step 1 is a
  categorical model. Estimates and posteriors are unchanged to 1e-12,
  standard errors to 1e-8; at n = 20,000 the step 3 takes about a sixth
  of the time.

### A treatment that also acts on the items

- When a covariate changes how people answer some items beyond what
  their class implies (`predictors_items` in
  [`fit_mixture()`](https://pdvalencia.github.io/mixtureEM/reference/fit_mixture.md)),
  how often a member of one class is assigned to another depends on that
  covariate, and one classification table for everyone biases step 3.
  Following Vermunt and Magidson (2021) and, for a treatment, Clouth,
  Pauws and Vermunt (2023), step 1 is now
  `fit_mixture(..., predictors = ~ z, predictors_items = list(item = ~ z))`,
  the covariate acting on the items and predicting the classes, and
  `add_covariates(fit, ~ z, ...)` corrects with one classification table
  per value of `z`. This works with or without `confounders`, with
  proportional and modal assignment. The printout and
  `$treatment_effect$tables` say when the tables are per group. In
  simulations with 200,000 cases this pairing recovered a treatment’s
  effect on the class shares within .01, while every other pairing of
  step 1 and table missed by .03 to .40.
- Under `se = "corrected"` the step-1 uncertainty includes step 1’s
  class regression. The corrected standard errors of any step 3 on a
  step 1 with direct effects now run on one row per
  response-and-covariate cell. That changes no number beyond 1e-6 and
  cuts the time about tenfold at n = 20,000.
- A step 1 with direct effects but without the covariate predicting the
  classes is still accepted, with a warning that the effect in step 3 is
  biased, and is refused with `confounders`. A step 1 with the class
  regression is accepted by
  [`add_covariates()`](https://pdvalencia.github.io/mixtureEM/reference/add_covariates.md)
  alone. It needs the ML three-step, and works neither with
  `missing_predictors = "fiml"` nor with `target_class`. **Before, such
  a step 1 was refused, and a step 1 with direct effects alone ran
  silently with one pooled table; that warning is the only change for
  existing code.**

### Growth models: a variance prior on the occasions’ covariance

- A Gaussian growth model of one outcome
  ([`fit_gmm()`](https://pdvalencia.github.io/mixtureEM/reference/fit_gmm.md),
  and `fit_lcga(family = "gaussian")`, which fits through it) now
  carries the variance prior its default `bayes_constants` promise: each
  class gains `variances / K` pseudo-cases on its whole covariance over
  the occasions (what the growth factors and the residuals imply
  together), each occasion centred on its own observed variance, the
  prior a latent profile model with residual covariances already
  carries. Until now the growth models had none. It keeps a class’s
  covariance from collapsing onto its few cases. **Default- prior
  estimates of these models move slightly** (on simulated sets of 1,000
  cases the log-likelihood by under 0.03); with
  `bayes_constants = list(variances = 0)` the fit is plain ML and
  unchanged. The same model fitted by
  [`fit_mixture_regression()`](https://pdvalencia.github.io/mixtureEM/reference/fit_mixture_regression.md)
  on long data centres its residual variance on the pooled variance of
  every record, so under the default priors the two now give slightly
  different answers, as they should for differently shaped data; without
  priors they agree. Several outcomes, residual covariances and binary
  outcomes are unchanged.

### Profiles of profiles: higher-order latent class analysis

- [`fit_higher_order()`](https://pdvalencia.github.io/mixtureEM/reference/fit_higher_order.md)
  fits types within each of several dimensions and, above them, overall
  profiles: which combinations of types go together. Each dimension is a
  block of binary, ordinal or continuous items with its own number of
  types; given the profile the dimensions are independent. Blocks of
  different kinds mix freely in one model, and a continuous item has its
  own mean and variance in each type. Everything is estimated in one
  step, so the uncertainty in each person’s types is carried into the
  profiles instead of being ignored, as it is when modal classes are
  saved and analysed again. Cases missing single items or a whole
  dimension stay in the fit (missing at random), and the printout counts
  them. `n_profiles = 1` is the dimensions’ separate latent class
  analyses, the baseline for
  [`lr_test()`](https://pdvalencia.github.io/mixtureEM/reference/lr_test.md).
  The profiles need at least three dimensions, and a number of profiles
  that the table of types cannot identify is refused.
- With one block per wave, the same items in each, and
  `equal_measurement = TRUE`, the same model is the latent class profile
  model: each type means the same at every wave, and the profiles are
  pathways through the waves. The waves may carry scores as well as
  categories. Unlike a latent transition analysis there is no Markov
  chain; the waves are linked only through the pathway.
- [`profile_table()`](https://pdvalencia.github.io/mixtureEM/reference/profile_table.md)
  gives the probability of each type given each profile, in long form,
  with its standard error;
  [`summary()`](https://rdrr.io/r/base/summary.html) adds the profile
  sizes’ standard errors.
  [`measurement_estimates()`](https://pdvalencia.github.io/mixtureEM/reference/measurement_estimates.md)
  reports each dimension’s items by type, with standard errors (the same
  now reach `fit_joint_classes(association = "none")`, which had none).
- [`plot()`](https://rdrr.io/r/graphics/plot.default.html) draws what
  each profile is made of: one panel per dimension, each profile a bar
  as wide as the profile is large, split into its types.
- [`add_outcome()`](https://pdvalencia.github.io/mixtureEM/reference/add_outcome.md)
  relates a distal outcome to the profiles and
  [`add_covariates()`](https://pdvalencia.github.io/mixtureEM/reference/add_covariates.md)
  predicts them, three-step or two-step, with the fitted model held
  fixed.
  [`add_covariates()`](https://pdvalencia.github.io/mixtureEM/reference/add_covariates.md)
  takes the types of change of a mixture
  [`fit_lta()`](https://pdvalencia.github.io/mixtureEM/reference/fit_lta.md)
  the same way. Its printout,
  [`summary()`](https://rdrr.io/r/base/summary.html),
  [`coef()`](https://rdrr.io/r/stats/coef.html),
  [`confint()`](https://rdrr.io/r/stats/confint.html) and
  [`vcov()`](https://rdrr.io/r/stats/vcov.html) speak of profiles.
- `fit_higher_order(n_steps = 3)` is the three-step estimator: each
  dimension’s own latent class analysis, then each case’s most likely
  type in each dimension, then the profiles fitted to those assigned
  types with the chance of a wrong assignment held fixed (the
  maximum-likelihood correction), so the profiles are not blurred by it.
  The error tables are kept in `classification_error`; cases missing a
  whole dimension have no assigned type there and stay in the fit. Its
  log-likelihood is that of the assigned types, so `n_profiles = 1` with
  `n_steps = 3` is the baseline for comparing three-step fits. Its
  standard errors know the error tables were estimated: they add the
  step-1 term of Bakk, Oberski and Vermunt (2014) to the variance with
  the tables held fixed, which is kept in `se$threestep_V2`. The term is
  largest where a dimension’s types are hard to tell apart (on simulated
  data some profile logits’ standard errors were up to seven times the
  fixed-table ones), and close to nothing where assignment is nearly
  certain. Outcomes and predictors are still related to the profiles
  through a one-step fit.
- Profiles of a one-step fit are numbered by size, the largest first,
  and each dimension’s types by prevalence, the most common first (types
  held equal across blocks keep their fitted order). A two-step fit
  keeps the order its search found, which its standard errors rely on.
- Every estimator starts from one latent class analysis per dimension,
  each with its own restarts, and the one-step search takes the two-step
  fit built on them as one more start. A random start of the whole model
  had to land near the best solution in every dimension at once, and
  with several dimensions few did.
- Half of the one-step search’s random starts now begin from those
  per-dimension analyses with each profile given a different, randomly
  drawn mix of types. A start that gives every profile nearly the same
  mix lets each dimension’s types settle where that dimension’s own
  analysis puts them, and when a dimension’s types are only weakly
  determined by its items (three types on four yes/no items), the best
  solution can need the profiles to move them. On the 2005 YRBS with
  three types in every domain, the four-profile fit’s log-likelihood
  rose by 24.5. The other half of the starts are drawn as before.
- [`vignette("higher_order")`](https://pdvalencia.github.io/mixtureEM/articles/higher_order.md)
  works through profiles of adolescent risk in four domains of the 2005
  Youth Risk Behavior Survey: choosing each domain’s types (and why
  three types on four yes/no items cannot be identified), choosing the
  profiles, reading them, the three estimators, and predictors of the
  profiles.
- `yrbs2005` gains fifteen items, so that four of the questionnaire’s
  domains (violence, sadness and suicide, substance use, sexual
  behaviour) have four or five items each. The first seventeen columns
  are unchanged.

### Ordinal items held equal in part are estimated correctly

- In a longitudinal or multiple-group model, an ordinal item held equal
  across occasions or groups while other items stayed free had its
  updated probabilities copied into the wrong columns, so part of it
  kept its previous values. Fits of ordinal items with partial
  measurement invariance, and
  [`fit_joint_classes()`](https://pdvalencia.github.io/mixtureEM/reference/fit_joint_classes.md)
  fits whose two sides’ items differ in their number of categories (a
  binary side beside an ordinal one included), can reach a different
  (higher) maximum. Starting values of ordinal items held equal
  everywhere are now equal across occasions too; their estimates do not
  change.

### Mixture regression on long data

- [`fit_mixture_regression()`](https://pdvalencia.github.io/mixtureEM/reference/fit_mixture_regression.md)
  finds latent classes of people who differ in how predictors relate to
  an outcome (“for whom does the treatment work?”). Data are long: one
  row per person and occasion, any number of rows per person, each row
  with its own predictor values, so person-period data and measurements
  at each person’s own ages fit directly. Each outcome is a named entry
  of `outcomes` with a `family` (`"gaussian"`, `"binomial"` or
  `"poisson"`), a `by_class` formula (effects that differ between
  classes, class-specific intercept included) and an optional `shared`
  formula (effects equal in every class); several outcomes can be
  modelled on the same rows. Class membership can depend on person-level
  `predictors`, estimated in the same model. A missing outcome value
  drops that value only. A discrete-time survival model with latent
  classes is a binomial outcome on the rows at risk.
- Four more outcome families. `"nominal"` fits unordered categories,
  each category’s log-odds against the first with its own coefficients.
  `"ordinal"` fits ordered categories by the cumulative
  (proportional-odds) logit, one slope per term and a threshold between
  each pair of neighbouring categories; `"ordinal_adjacent"` fits them
  by the adjacent-category logit, where each slope moves the log-odds of
  every category against the one below it, in proportion to the distance
  between their codes (`scores = "codes"`, the default: on codes 1, 2,
  3, 5, 8 the step from 5 to 8 counts three times the step from 1 to 2),
  or by one per step whatever the codes (`scores = "position"`); the two
  agree on codes 1, 2, …, J. For both ordinal families the intercept
  becomes the thresholds (or steps), class-specific when it is in
  `by_class`. `"negbin"` fits counts whose variance exceeds their mean,
  with the overdispersion by class or shared (`dispersion =`).
  Categorical outcomes accept whole-number codes or a factor.
- [`measurement_estimates()`](https://pdvalencia.github.io/mixtureEM/reference/measurement_estimates.md)
  reports every coefficient, residual variance and class-regression
  coefficient with its standard error. When a class’s probability or
  rate sits near 0 on most of its rows, the coefficients that have no
  finite value are reported without a standard error, with a warning,
  and the rest keep theirs.
  [`add_covariates()`](https://pdvalencia.github.io/mixtureEM/reference/add_covariates.md),
  [`add_outcome()`](https://pdvalencia.github.io/mixtureEM/reference/add_outcome.md),
  [`class_assignments()`](https://pdvalencia.github.io/mixtureEM/reference/class_assignments.md)
  and
  [`class_sizes()`](https://pdvalencia.github.io/mixtureEM/reference/class_sizes.md)
  work on the fit as on any mixture model, one row per person.
- Asking for a model’s standard errors a second time at the same
  estimates reuses the first computation. No number changes.
- A continuous outcome measured several times per person is fitted from
  each person’s sums of squares and cross-products instead of from every
  row, which gives the same estimates, likelihood and standard errors
  with far less work: about three times faster on 50,000 people with
  five rows each. No number changes.
- Nominal, ordinal and negative binomial outcomes fit three to four
  times faster on large data, and their standard errors come from the
  observed information in closed form rather than from differenced
  scores. On 50,000 people with five ordinal rows each, a fit with
  standard errors takes about a minute instead of four, and about three
  minutes instead of twelve with the default priors. Estimates and
  likelihoods do not change; standard errors move only in the ninth
  digit or beyond.
- [`predict()`](https://rdrr.io/r/stats/predict.html) on a mixture
  regression classifies new people from their own rows
  (`type = "modal"`, `"posterior"`, `"both"`), with every parameter held
  fixed, or gives each class’s predicted outcome on every new row and
  its average over the person’s posterior (`type = "response"`; category
  probabilities for a categorical outcome). The formulas are re-applied
  with the fit’s own spline knots and factor levels, a category the fit
  never saw is an error, and a person with no observed outcome gets the
  class sizes (or the class-predictor regression) as their
  probabilities. On the estimation data the posteriors are the fit’s
  own. [`plot()`](https://rdrr.io/r/graphics/plot.default.html) draws
  each class’s predicted curve against one predictor, the others held at
  their means.
- `equal_knots(x, n)` gives `n` spline knots at equal distances across
  the observed range, for
  `splines::bs(age, knots = equal_knots(age, 1))`, and the printout
  states every spline’s degree and knots.
- [`lr_test()`](https://pdvalencia.github.io/mixtureEM/reference/lr_test.md)
  compares two mixture regressions that differ in whether an effect is
  shared by every class or differs between them, with the robust
  (scaled) form under `scaled = "yes"` or sampling weights. Two fits are
  tested only when they modelled the same outcome values on the same
  rows; a pair that differs in an outcome, a row or a single missing
  value is refused, since their likelihoods do not nest.
- `add_covariates(se = "corrected")` on a mixture regression now carries
  step 1’s uncertainty into the class-regression standard errors, as on
  the other models, instead of warning and falling back to the step-3
  sandwich. When the classes are poorly separated the corrected standard
  errors can be several times the uncorrected ones. The estimates do not
  change.
- [`blrt()`](https://pdvalencia.github.io/mixtureEM/reference/blrt.md)
  tests the number of classes of a mixture regression, from `from_fit =`
  or `fits =`. Each bootstrap sample keeps every person’s rows and
  predictor values and draws new outcome values from the smaller model
  in the cells the data observed, so missing values and, for
  person-period data, each person’s rows at risk are those of the real
  data. A fit with class `predictors` is refused: choose the number of
  classes without them, then add them with
  [`add_covariates()`](https://pdvalencia.github.io/mixtureEM/reference/add_covariates.md).
- A nominal outcome with no `shared` terms no longer counts one
  parameter too many. Its estimates and likelihood were right; its
  parameter count, and so its BIC, AIC and the degrees of freedom of a
  test, were one too large.
- The default prior of a binomial, count or categorical outcome now
  gives each distinct combination of predictor values an equal share of
  its pseudo-cases, instead of each row. When every row has its own
  predictor values (a continuous age, say) nothing changes. When rows
  repeat the same values in unequal numbers, as with missing occasions
  or a discrete-time hazard whose risk set shrinks after each event,
  estimates move slightly (in the fifth or sixth digit on most data,
  more on a class whose coefficients sit on a flat ridge). This is the
  latent class growth model’s own prior, so
  [`fit_lcga()`](https://pdvalencia.github.io/mixtureEM/reference/fit_lcga.md)
  and
  [`fit_mixture_regression()`](https://pdvalencia.github.io/mixtureEM/reference/fit_mixture_regression.md)
  now give the same answer for the same growth model with missing
  occasions, as they already did with complete data or with the priors
  off.
- The printout of a mixture regression now counts the people with a
  missing outcome value on any row as incomplete (“1500 (767 incomplete,
  FIML)”) instead of calling every fit complete. No estimate changes.
- [`vignette("mixture_regression")`](https://pdvalencia.github.io/mixtureEM/articles/mixture_regression.md)
  rebuilds a published analysis of fertility expectations and first
  births on simulated data: a nominal outcome and a discrete-time hazard
  on an age spline, the class curves, and a personality score as a BCH
  distal outcome. A second example asks “for whom does a treatment
  work?” of a simulated randomized trial with dropout: classes whose
  treatment effect differs, a likelihood-ratio test of a shared against
  a class-specific effect, class predictors, and a balance check across
  the arms.

### Types or a continuum? Located latent classes

- `fit_mixture(located = TRUE)` fits a located (ordered) latent class
  model: the classes sit at fixed scores on one latent dimension
  (equally spaced on \[-1, 1\] by default, or `class_scores =`), and
  each indicator has one intercept and one slope on that score instead
  of a free profile per class (McCutcheon 2002; Formann 1992; Heinen
  1996). Binary, ordinal (adjacent categories, one slope per item),
  categorical (one slope per category) and continuous indicators (one
  residual variance per item) are all accepted, mixed in one model, with
  missing values. Classes are numbered by their score, lowest first.
  `class_scores = "estimated"` lets the data place the classes between
  the two ends (-1 and 1), one parameter per class in between (Lindsay,
  Clogg & Grego 1991). The `constraints` table names intercepts and
  slopes: shared slope labels give a one-parameter (Rasch-type) model,
  and in a two-class model with scores -1 and 1 a binary item’s
  intercept fixed at 0 makes its two error rates equal.
- `types_or_continuum(fit)` refits an unrestricted model as a located
  one with the same number of classes and prints the likelihood-ratio
  test, both BICs, where the located classes sit and one sentence of
  verdict: types, a continuum, or mixed evidence. With two classes and
  one slope per item the two models are the same model, and it says so.
- [`measurement_summary()`](https://pdvalencia.github.io/mixtureEM/reference/measurement_summary.md),
  [`measurement_estimates()`](https://pdvalencia.github.io/mixtureEM/reference/measurement_estimates.md)
  (intercepts and slopes with standard errors, then the class
  probabilities or means they imply),
  [`absolute_fit()`](https://pdvalencia.github.io/mixtureEM/reference/absolute_fit.md),
  [`bivariate_residuals()`](https://pdvalencia.github.io/mixtureEM/reference/bivariate_residuals.md),
  [`blrt()`](https://pdvalencia.github.io/mixtureEM/reference/blrt.md),
  [`compare_mixtures()`](https://pdvalencia.github.io/mixtureEM/reference/compare_mixtures.md),
  [`predict()`](https://rdrr.io/r/stats/predict.html),
  [`report_methods()`](https://pdvalencia.github.io/mixtureEM/reference/report_methods.md)
  and the three-step class predictors all take a located fit. Nothing
  changes for any other model.

### A residual covariance written as two column names is accepted

- `fit_gmm(residual_covariances = c("DEP@T3", "DEP@T4"))`, the form
  [`?fit_gmm`](https://pdvalencia.github.io/mixtureEM/reference/fit_gmm.md)
  shows, was refused with a message naming each column on its own: the
  two names were read as two separate entries. They are now one pair,
  the same model as `"DEP@T3 with DEP@T4"`. Every form that was accepted
  before is read as it was.

### Corrected standard errors for a continuous outcome under the ML step 3

- `add_outcome(correction = "ML")` with a continuous outcome, with or
  without covariates of its own, now gives `se = "corrected"` (the
  default) its full meaning: the step-3 sandwich plus the uncertainty
  carried over from step 1’s estimates through the classification table
  (Bakk, Oberski & Vermunt, 2014), as BCH, class predictors and the
  joint models already had. Before, this one route reported the step-3
  sandwich alone, which treats the classes as known exactly and is too
  narrow when they are poorly separated. **These standard errors grow**:
  little where the classes are clearly separated (under 1% at an entropy
  of .9, 2-3% at .8), more where they are not (16-22% on a class mean of
  a two-class model at entropy .5-.55). Estimates and `se = "robust"` /
  `"hessian"` do not change. On a latent transition model’s types of
  change (relative entropy about .36) the standard error of the
  difference between two types had been 0.42 of its sampling spread in
  simulation; it is now 1.05, and the interval’s coverage rose from 43%
  to 80%. The rest of the shortfall is the ML step 3’s own bias when
  classes are this poorly separated, which the one-step model does not
  have (see
  [`?fit_lta`](https://pdvalencia.github.io/mixtureEM/reference/fit_lta.md),
  `distal_on`).

### A continuous outcome with covariates is searched from several starts

- `add_outcome(correction = "ML")` with a continuous outcome and
  `covariates` now searches the step-3 likelihood from several starts,
  as the same outcome without covariates already was. On an outcome far
  from normal within the classes (a floor of zeros, a long tail) the
  single start it used before could stop well below the maximum, with
  two classes nearly alike: on simulated floored outcomes it fell 1 to
  84 log-likelihood units short. **Estimates change wherever the old fit
  had stopped short**; where it had not, nothing moves.

### Equal variances and mixed item blocks in the longitudinal models

- `fit_rmlca(measurement = "continuous", variances_equal = TRUE)` now
  fits the model with each item’s variance shared by the classes; it
  used to stop with a message that the option has no meaning for the
  model. Held across occasions as well
  (`measurement_invariance = "full"`), each item has one variance in all
  classes and at every occasion. The default is unchanged
  (class-specific variances).
- [`fit_lta()`](https://pdvalencia.github.io/mixtureEM/reference/fit_lta.md)
  and
  [`fit_rmlca()`](https://pdvalencia.github.io/mixtureEM/reference/fit_rmlca.md)
  take a mixed block of items the way their help pages describe it, a
  named list from each type to one occasion’s items by position or by
  name, such as `list(binary = 1:3, continuous = 4:5)`; it used to stop
  with an R error (“\$ operator is invalid for atomic vectors”). The
  types are listed in the order their items come within each occasion,
  and a list that is out of order, leaves an item out or names an item
  twice is refused with a message saying which. The fit is identical to
  the one the longer form
  (`list(binary = list(model = "binary", n_columns = 3), ...)`) gives.

### One name for each argument across the fitting functions

- [`fit_lta()`](https://pdvalencia.github.io/mixtureEM/reference/fit_lta.md)
  and
  [`fit_rmlca()`](https://pdvalencia.github.io/mixtureEM/reference/fit_rmlca.md)
  no longer assume binary items: `measurement` is now required, as it
  already is in
  [`fit_mixture()`](https://pdvalencia.github.io/mixtureEM/reference/fit_mixture.md),
  and `compare_longitudinal(model = "lta")` or `"rmlca"` asks for it
  once before the first fit. A script that relied on the old default
  gets an error naming the choices; add `measurement = "binary"` and the
  fit is exactly what it was.
- Three arguments now carry the name the rest of the package uses. The
  old names still work and give the same fit:
  - [`add_covariates()`](https://pdvalencia.github.io/mixtureEM/reference/add_covariates.md)
    and
    [`add_outcome()`](https://pdvalencia.github.io/mixtureEM/reference/add_outcome.md)
    take `n_steps`, as every fitting function does (was `steps`);
  - [`fit_lcga()`](https://pdvalencia.github.io/mixtureEM/reference/fit_lcga.md)
    and
    [`fit_gmm()`](https://pdvalencia.github.io/mixtureEM/reference/fit_gmm.md)
    take `indicators`, as
    [`fit_mixture()`](https://pdvalencia.github.io/mixtureEM/reference/fit_mixture.md),
    [`fit_rmlca()`](https://pdvalencia.github.io/mixtureEM/reference/fit_rmlca.md)
    and
    [`fit_lta()`](https://pdvalencia.github.io/mixtureEM/reference/fit_lta.md)
    do (was `indicator`);
  - [`fit_lta()`](https://pdvalencia.github.io/mixtureEM/reference/fit_lta.md),
    [`fit_joint_classes()`](https://pdvalencia.github.io/mixtureEM/reference/fit_joint_classes.md)
    and
    [`link_models()`](https://pdvalencia.github.io/mixtureEM/reference/link_models.md)
    take `se` (was `standard_errors`). In
    [`fit_lta()`](https://pdvalencia.github.io/mixtureEM/reference/fit_lta.md)
    and
    [`fit_joint_classes()`](https://pdvalencia.github.io/mixtureEM/reference/fit_joint_classes.md)
    it takes `TRUE` (or `"hessian"`, the same thing), `"robust"` or
    `FALSE`; in
    [`link_models()`](https://pdvalencia.github.io/mixtureEM/reference/link_models.md)
    `se = FALSE` joins `"corrected"` and `"hessian"`. Giving both the
    old and the new name with different values is an error. No estimate,
    standard error or test changes.
- [`fit_rmlca()`](https://pdvalencia.github.io/mixtureEM/reference/fit_rmlca.md),
  [`fit_lcga()`](https://pdvalencia.github.io/mixtureEM/reference/fit_lcga.md),
  [`fit_gmm()`](https://pdvalencia.github.io/mixtureEM/reference/fit_gmm.md)
  and
  [`fit_mixture_regression()`](https://pdvalencia.github.io/mixtureEM/reference/fit_mixture_regression.md)
  now warn about an argument nothing in the package reads, instead of
  dropping it silently, and suggest the name that was probably meant:
  `fit_rmlca(time_invariance = "full")` used to fit the default
  `measurement_invariance = "none"` model without a word. It is a
  warning rather than an error, and fits are unchanged.

### An outcome on the last status of any latent transition model

- [`add_outcome()`](https://pdvalencia.github.io/mixtureEM/reference/add_outcome.md)
  on a latent transition model now takes `distal_on = "last"`, the
  status at the last wave, and it is the default for a model with one
  chain of statuses, which
  [`add_outcome()`](https://pdvalencia.github.io/mixtureEM/reference/add_outcome.md)
  used to refuse. It works for a model with a random intercept too,
  whose statuses can only be read off the whole fitted model because the
  intercept runs through every wave: the two-step, BCH and ML all start
  from that model’s posterior of the last status. On a mixture of
  chains, `"last"` sums over the types of change. Covariates, groups and
  a survey design on the transition model are not yet supported here.
- The corrected standard errors of every stepwise outcome on a latent
  transition model reuse the model’s own covariance matrix for step 1’s
  share instead of recomputing it numerically: the same matrix, to about
  six significant digits, at a fraction of the cost (on a
  random-intercept model with 30 quadrature points, about 250 seconds
  became under 10). With `se = "hessian"` or `"robust"`, a two-step
  outcome no longer computes the step-1 cross terms it does not use.
  Those standard errors are unchanged.
- On eight simulated sets (two and three statuses, weak and strong
  separation, a strong random intercept, a binary outcome, missing
  answers, occasions and outcomes, 20,000 cases, and one model without a
  random intercept), the two-step reproduces its own likelihood with
  every transition-model parameter held at its estimate, and the BCH and
  ML estimates equal the one-variable three-step on the last status’s
  posterior.

### Missing predictors by multiple imputation

- New
  [`pool_imputations()`](https://pdvalencia.github.io/mixtureEM/reference/pool_imputations.md)
  combines fits made on several imputed copies of the data by Rubin’s
  rules: the pooled estimate is the average, and its variance adds the
  between-copy spread to the average within-copy variance. It pools
  class regressions
  ([`add_covariates()`](https://pdvalencia.github.io/mixtureEM/reference/add_covariates.md),
  or a fit with `predictors`) and the class means of a continuous
  outcome
  ([`add_outcome()`](https://pdvalencia.github.io/mixtureEM/reference/add_outcome.md)),
  re-expresses the regressions against any reference class, and reports
  t tests on Barnard and Rubin’s degrees of freedom with each
  coefficient’s fraction of missing information. It stops if two fits
  number the classes differently.
- New
  [`bch_weights()`](https://pdvalencia.github.io/mixtureEM/reference/bch_weights.md)
  returns each case’s BCH weights from a fitted class model, to carry in
  the imputation model so the imputed values keep their relation to the
  classes.
  [`?pool_imputations`](https://pdvalencia.github.io/mixtureEM/reference/pool_imputations.md)
  gives both workflows: a predictor used only after the classes are
  formed, and one that is part of the class model.
- On six simulated sets (two and three classes, weak to strong
  separation, missing items, 20,000 cases, 20 imputations each), the
  pooled estimates equal the average of the separate fits and the pooled
  variances follow the rules exactly; the 20 step-3 fits on 20,000 cases
  and their pooling take under five seconds. Nothing else changes.

### A distal outcome on a latent transition model by BCH

- `fit_lta(n_steps = 3, correction = "BCH", distal = )` now fits a
  distal outcome, which BCH used to refuse. The outcome’s means and
  variances (or proportions, for a binary outcome) are its weighted
  moments in each status at the last occasion, from the same weights the
  transitions are fitted on, so adding the outcome leaves the
  transitions exactly as they were. A case missing the outcome still
  counts for the transitions. The standard errors are one case-clustered
  sandwich over the transitions and the outcome together.
- `distal_on = "path"` lets the outcome depend on the whole sequence of
  statuses, one mean per path (`"1-2-2"` and so on), so it can tell
  whether people who end in the same status differ by where they
  started. It is available with the BCH three-step only.
- When a status (or path) is so poorly separated that its weights leave
  the outcome no positive variance, the fit is refused with the reason
  rather than reported: the method has no estimate there. This happened
  on simulated data with weak separation and many paths, and only for
  `distal_on = "path"`.
- On seven simulated sets (two and three statuses, two and three
  occasions, weak to strong separation, a binary outcome, a covariate,
  missing answers and missing outcomes, and 30,000 cases), every
  estimate equals the weighted moment computed directly from the fit’s
  own weights, and the 30,000-case fit takes about 14 seconds, step 1
  included. Nothing else changes.

### Mediation with a different spread in every class

- `add_outcome(mediators = , variances = "class_specific")` lets every
  class have its own residual variance for the mediator (with several
  mediators, their own residual covariance matrix) and its own residual
  covariance matrix for the outcomes, under ML or BCH, with missing
  mediators and outcomes kept (full-information ML). The slopes shared
  by the classes are estimated by weighting each class by its own
  precision. The effects keep their definitions and their table;
  `structure = "serial"` is refused, because the chain’s slopes would
  then differ by class. Every mediator and outcome must be continuous
  for now. The shared-variance model is this one with the classes tied,
  so it never fits better, and the two compare by BIC. On eight
  simulated sets (two and three classes, spreads up to ten times apart,
  an 8% class, weak separation, two mediators, missing data, and 50,000
  cases) every fit sits at a maximum of its likelihood, its exact
  derivatives agree with differences of the likelihood, and the
  50,000-case fit takes under two seconds. Models with shared variances
  are unchanged to the last digit.

### Standard errors no longer depend on a covariate’s units

- Rescaling a covariate (age in days rather than years, income in
  dollars rather than thousands) could change standard errors that have
  nothing to do with it, and on some paths the estimates too. With age
  multiplied by 100, the standard errors of a class regression fitted in
  one, two or three steps, of a distal outcome with covariates
  (continuous or categorical, BCH or ML) and of a joint step-3 model
  moved by 5% to 100%, and a categorical distal outcome’s fit ran its
  intercepts to the edge of the allowed range. Three things were at
  fault, each fixed:
  - Matrices were inverted, and judged singular, with a cutoff relative
    to their largest entry, which a covariate in large units makes
    enormous. Every such inversion is now taken on a unit diagonal. In a
    joint step-3 model on one real data set this had given a 7% class’s
    mediator slope a standard error of 0.41 where the correct value is
    2.79, and a test that the slopes are equal across classes p \< .001
    where the correct p is about 0.5.
  - Numerical derivatives used steps of a fixed size in each parameter’s
    own units, so a slope on a covariate in large units, whose standard
    error is tiny, was differenced across a large fraction of it. A step
    larger than a tenth of a parameter’s standard error is now resized
    to a hundredth of one.
  - The categorical distal outcome’s fit, and the final polishing of a
    fit, took steps whose safeguards were fixed sizes in the slope’s
    units. The first now works on standardised covariates and the second
    on a unit-free scale; at a covariate times 10,000 the polishing had
    stopped at its iteration limit short of the maximum.

  Now every estimate and standard error stays put when a covariate is
  rescaled by 0.1, 100 or 10,000, apart from that covariate’s own slopes
  and their standard errors, which scale as they should: income in
  dollars gives the same z statistics, standard errors and
  log-likelihood as the same income in thousands. Where nothing was
  dropped before (a covariate in ordinary units) the numbers are
  unchanged.

### A categorical outcome’s prior in a joint step 3

- In a joint step-3 model
  ([`add_outcome()`](https://pdvalencia.github.io/mixtureEM/reference/add_outcome.md)
  with `predictors`, `mediators` or several outcomes), a categorical
  outcome without covariates is fitted with its default Dirichlet prior,
  but its standard errors left that prior’s curvature out. They now
  include it, as a lone categorical outcome’s always did; the outcome’s
  standard errors shrink by about 0.1%, and nothing else moves. With
  `bayes_constants = list(categorical = 0)` nothing changes.

### Growth factors with no variance left are a real maximum

- A growth model whose growth factors have no within-class variance
  left, while its residual variances stay healthy, is no longer reported
  as collapsed. Its likelihood is bounded there: the fit is the latent
  class growth model with the same classes, one variance heavier, and
  its BIC compares with the other fits as usual.
  [`compare_longitudinal()`](https://pdvalencia.github.io/mixtureEM/reference/compare_longitudinal.md)
  and the other sweeps keep such a row as a candidate, so **the best
  number of classes they name can change** where it was passed over
  before. The warning now says that the fit is that model and that
  `random_effects = "none"` fits it directly; the finding is kept in
  `fit$growth$psi_zero` and printed as a note. A class whose whole
  covariance is closing (a residual variance shrinking with the growth
  factors’), or a class on one value, is still a collapse and still left
  out of the best-K choice.
- Smaller printout fixes: a long finding in a warning is cut at a word
  with “…” instead of mid-word; the omnibus and slope tests print “p =
  0.141” and “p \< .001” in running text; with covariate slopes pooled
  across classes the class differences are described as adjusted for the
  covariates rather than “at covariate zero” (which stays where slopes
  are class-specific), without nested parentheses; and the note on a
  large search that still does not replicate is shorter.
- The warning for a growth-factor variance below zero names the model
  that fits it: the random effects left once every factor with a
  negative variance is dropped (`random_effects = "none"` when none is
  left), where it always suggested `random_effects = "intercept"`, even
  to a fit that already was one or whose intercept variance was the
  negative one. A correlation beyond +/-1 is no longer told to be read
  as no correlation: it says the two factors vary together, so one
  random effect fewer may fit as well. Warning and help text only; no
  number changes.

### A latent mediator and a latent outcome: effects through `link_models()`

- `mediation_effects(link, exposure = "x")` on a
  [`link_models()`](https://pdvalencia.github.io/mixtureEM/reference/link_models.md)
  fit of two models, with `x` in both `predictors_initial` and
  `predictors_transition`, splits the effect of `x` on the second
  model’s classes into the part carried by the first model’s classes
  (`x` moves people between them, and they differ in where people end
  up) and the direct part. It reports the same five counterfactual
  effects (TE, PNDE, TNIE, TNDE, PNIE) for the probability of each class
  of the second model, as differences or (`scale =`) ratios, at the
  covariate means or averaged over the cases, with delta-method standard
  errors from the link’s own covariance (so `se = "corrected"` carries
  step 1’s uncertainty). Without `x` in `predictors_transition` the
  direct effects are zero. Two linked models only;
  [`link_models()`](https://pdvalencia.github.io/mixtureEM/reference/link_models.md)
  now keeps the covariates it was given (`predictors`).
- [`link_models()`](https://pdvalencia.github.io/mixtureEM/reference/link_models.md)
  finds its step-3 maximum by BHHH steps (the curvature from the cases’
  own scores) instead of a general quasi-Newton search, which could stop
  short of the maximum from some starts. With covariates that keep the
  cases from collapsing it is much faster: 40,000 cases with two
  continuous covariates now take 16 s rather than 145 s. The maximum
  reached, and so every estimate and standard error, is unchanged where
  the old search reached it.
- On eight simulated sets (binary and continuous exposures, a second
  covariate, two to three classes in each model, a continuous second
  model, 15% of the items missing, weak separation, a 9% class with a
  transition that never happens, a survey design with sampling weights,
  and 40,000 cases) the link’s log-likelihood and every effect agree
  with a direct computation from the definitions at the same estimates,
  as do the standard errors with the classification error held known
  (inverse information, and the design sandwich) and with step 1’s
  uncertainty added. In 100 simulated samples per condition (500 to
  2,000 cases, two or three classes, weak separation with 15% of the
  items missing), the 95% intervals covered the true effects 89-98% of
  the time (mean 94.1%); the lowest coverage, and an indirect effect
  about 6% too small, came with weak separation and missing items.
  Nothing else changes numerically.

### Class → mediator → outcome, with direct and indirect effects

- `add_outcome(mediators = )` fits a continuous mediator between the
  classes and one or several continuous distal outcomes in one step-3
  model: each class has its own mean mediator, each outcome its own
  intercept per class and a slope on the mediator
  (`mediator_slopes = "pooled"`, or `"class_specific"` when the class
  also changes how the mediator acts), `covariates` adjust the mediator
  and every outcome, and several outcomes have correlated residuals. A
  case missing the mediator or an outcome, but not all of them, is kept
  by full-information maximum likelihood. BCH (the default) or ML, with
  `predictors` or without;
  [`summary()`](https://rdrr.io/r/base/summary.html) prints the
  equations and, with class-specific slopes, tests whether they are
  equal.
- [`mediation_effects()`](https://pdvalencia.github.io/mixtureEM/reference/mediation_effects.md)
  splits each class-vs-reference difference in an outcome into the part
  carried by the mediator and the rest: the total effect and the pure
  and total natural direct and indirect effects, with delta-method
  standard errors from the covariance of every path at once.
- On eight simulated sets (one and two outcomes, pooled and
  class-specific slopes, three classes, a small class of 8%, weak
  separation, classes from a growth mixture model, 20% of the mediator
  and 8-10% of the outcomes missing, 50,000 cases) the log-likelihood,
  estimates, standard errors (inverse information, sandwich, BCH
  sandwich) and effects agree with a direct maximisation of the same
  likelihood to 1e-5 (the 50,000-case set checked by its
  log-likelihood); the sandwich and BCH standard errors carry a factor
  sqrt(n/(n-1)). In 100 simulated samples per condition, with the
  mediator and outcomes partly missing, the effects’ 95% intervals
  covered the true values 91-98% of the time.
- Not covered yet: categorical mediators and outcomes with more than two
  categories, more than one mediator, class-specific residual variances,
  and the two-step. Nothing that exists changes numerically.

### Binary mediators and outcomes

- `add_outcome(mediators = )` now takes a binary mediator, binary
  outcomes, or both, each fitted by a logistic regression in place of
  the linear one; continuous and binary outcomes can be mixed. A
  variable with exactly two values is treated as binary (a message says
  which); `mediator_type` and `outcome_type` override. A case missing
  the mediator is still kept: a binary mediator is summed over its two
  values, and a continuous one is integrated out (by 40-point
  Gauss-Hermite quadrature when an outcome is binary).
  [`summary()`](https://rdrr.io/r/base/summary.html) marks the rows on
  the log-odds scale.
- [`mediation_effects()`](https://pdvalencia.github.io/mixtureEM/reference/mediation_effects.md)
  defines every effect as a contrast of counterfactual means, the mean
  outcome under one class with the mediator as it is in another, so for
  a binary outcome the effects are differences in probability.
  `scale = "ratio"` or `"odds_ratio"` gives risk or odds ratios instead,
  which multiply (TE = PNDE x TNIE). `covariates_at = "average"`
  averages each case’s effect over the sample rather than evaluating it
  at the covariate means; the two differ once anything is binary.
- On eight simulated sets (binary mediator, binary outcome, both, a
  continuous and a binary outcome together, three classes, an 8% class
  with a rare outcome, weak separation, 15-20% of the mediator missing,
  50,000 cases) the log-likelihood, estimates, standard errors and
  effects on all three scales agree with a direct maximisation of the
  same likelihood to 3e-5 or better; BCH standard errors carry the
  factor sqrt(n/(n-1)). In 100 simulated samples per condition (500 and
  2,000 cases, weak separation, the mediator and outcomes partly
  missing), the effects’ 95% intervals covered the true values 91-100%
  of the time (mean 95.6%).

### Several mediators, parallel or serial

- `add_outcome(mediators = )` now takes several continuous mediators (a
  data frame, a matrix, or a formula naming columns of `data`). Each has
  its own mean per class and its own covariate slopes, their residuals
  are correlated, and every outcome has a slope on every mediator,
  pooled or per class (`mediator_slopes`). Missing mediators and
  outcomes are kept by full-information maximum likelihood, as with one
  mediator. [`summary()`](https://rdrr.io/r/base/summary.html) tests,
  per outcome, whether its slopes on all the mediators are equal across
  classes.
- `mediation_effects(structure = )` splits the indirect effect. Under
  `"parallel"` (the default) there is one indirect effect per mediator;
  under `"serial"` the mediators are a chain in the order given, each
  regressed on the earlier ones, and there is one indirect effect per
  path along the chain (for two mediators: through the first, through
  the second, and through the first and then the second), with the
  chain’s slopes printed. Correlated mediators and a chain of mediators
  are the same model with the same fit, written two ways, so `structure`
  changes only the split; the parts add up to TNIE either way.
- On seven simulated sets (two and three mediators, pooled and
  class-specific slopes, two outcomes, three classes, an 8% class, weak
  separation, strongly correlated mediators, 9-13% of the mediators
  missing) the log-likelihood, estimates, standard errors and every
  effect agree with a direct maximisation of the same likelihood to
  1.3e-6 or better (BCH standard errors carry the factor sqrt(n/(n-1))).
  In 100 simulated samples per condition (500 to 2,000 cases, weak
  separation, missing mediators and outcome, a strong serial path), the
  95% intervals of the effects, the path effects and the chain’s slope
  covered the true values 89-99% of the time (mean 94.8%).
- Several mediators must be continuous; a binary one is refused for now
  (binary outcomes are taken, see below). Mediators that are perfectly
  correlated are refused with a message. Fits with one mediator do not
  change.

### Several mediators with binary outcomes

- `add_outcome(mediators = )` with several continuous mediators now
  takes binary outcomes beside continuous ones: each binary outcome is a
  logistic regression on all the mediators (slopes pooled or per class,
  as `mediator_slopes` says for every outcome), independent of the other
  outcomes given the class, the mediators and the covariates. A case
  missing some mediators is still kept: they are integrated over their
  normal distribution given what the case has, exactly when it has no
  binary outcome and otherwise by Gauss-Hermite quadrature (40, 15 or 8
  points per missing mediator for one, two or three); a case missing
  more than three mediators with a binary outcome is refused with a
  count.
- [`mediation_effects()`](https://pdvalencia.github.io/mixtureEM/reference/mediation_effects.md)
  gives a binary outcome the five counterfactual effects on the
  risk-difference, risk-ratio or odds-ratio scale (`scale`), at the
  covariate means or averaged over the sample (`covariates_at`). Its
  indirect effect is not split by mediator, since through the logistic
  link the parts do not add up on any scale; a continuous outcome in the
  same fit keeps its split (`structure`).
- On seven simulated sets (one or two binary outcomes, a continuous and
  a binary outcome together, three classes, an 8% class with a rare
  outcome, weak separation, up to 16% of the mediators missing) the
  log-likelihood, estimates, standard errors and every effect agree with
  a direct maximisation of the same likelihood to 5e-6 or better (BCH
  standard errors carry the factor sqrt(n/(n-1))). In 100 simulated
  samples per condition (500 to 2,000 cases, weak separation, one or two
  binary outcomes, missing mediators and outcome), the 95% intervals of
  the effects on both scales covered the true values 90-99% of the time
  (mean 95.4%).
- Not covered yet: cases missing more than three continuous mediators
  that have a binary outcome.

### A binary mediator among several

- `add_outcome(mediators = )` now takes binary mediators beside
  continuous ones (up to four, with at least one continuous). Each
  binary mediator is a logistic regression on the class, the covariates
  and the binary mediators listed before it, and each continuous
  mediator is regressed on the binary ones too, with one slope per pair
  shared by the classes. So a binary and a continuous mediator may be
  associated within a class, as two continuous mediators are through
  their correlated residuals; no association is assumed away. The binary
  mediators are taken first whatever their order. A case missing a
  binary mediator is kept and summed over its two values; missing
  continuous mediators are integrated out as before.
- [`mediation_effects()`](https://pdvalencia.github.io/mixtureEM/reference/mediation_effects.md)
  gives the five effects for continuous and binary outcomes as before. A
  continuous outcome’s indirect effect splits by mediator
  (`structure = "parallel"`), the binary mediator’s part being its slope
  times the change in its probability; with one binary mediator listed
  first, `structure = "serial"` splits it by path along the chain from
  the binary mediator through the continuous ones. With two or more
  binary mediators only the parallel split is given, since the paths
  would not add up.
- On four simulated sets (a binary outcome, three classes with an 8%
  class and a rare binary mediator, and two sets with up to 17% of the
  binary mediator, 10% of the continuous one and 5% of the outcome
  missing, one of them with a binary outcome) the log-likelihood and
  every estimate agree with a direct maximisation of the same
  likelihood, written separately, to 1e-12 and 3e-8. In 100 simulated
  samples per condition (500 to 2,000 cases, weak separation, missing
  mediators and outcome, continuous and binary outcomes), the 95%
  intervals of the effects, the paths and the ratios covered the true
  values 92-100% of the time (mean 95.8%). 50,000 cases take about 6 s
  under ML and 4 s under BCH. Fits without a binary mediator do not
  change.

### The class as the mediator: direct and indirect effects of a predictor

- `mediation_effects(exposure = "x")` splits the effect of a predictor
  of class membership on the distal outcomes into the part that runs
  through the classes (x changes which class people are in, and the
  classes differ in their outcomes) and the direct part, for a model
  fitted with `add_outcome(predictors = x, covariates = x)`. It reports
  the same five counterfactual effects as with a mediator (TE, PNDE,
  TNIE, TNDE, PNIE), for continuous outcomes and for each category’s
  probability of a categorical one (`scale = "ratio"` or `"odds_ratio"`
  as well), at the covariate means or averaged over the sample. `values`
  sets the two values of `x` compared; by default a binary exposure’s
  two values, and otherwise its mean and one standard deviation above
  it.
- In 100 simulated samples per condition (continuous and binary
  exposures, continuous and binary outcomes, 15% of the outcome missing,
  weak separation, 500 to 2,000 cases), the 95% intervals covered the
  true effects 92-98% of the time (mean 95.0%) under both ML and BCH.
  Nothing that exists changes numerically.

### The class as a mediator: class-specific effects beside class predictors

- `add_outcome(predictors = , covariates = , slopes = "class_specific")`
  now accepts a categorical outcome, so a variable named in both
  `predictors` and `covariates` fits x → class → outcome with a direct
  effect of x that differs by class, for a continuous or a categorical
  outcome, under ML or BCH. With a randomised treatment and classes
  measured before it, the class-specific slopes are the treatment’s
  effect within each class. A new section of
  [`?add_outcome`](https://pdvalencia.github.io/mixtureEM/reference/add_outcome.md),
  “The class as a mediator”, reads the model both ways.
- [`summary()`](https://rdrr.io/r/base/summary.html) on a categorical
  outcome with class-specific slopes tests, for each covariate, whether
  its slopes are equal in every class (a Wald test over the outcome’s
  categories), from the joint covariance of the classes’ coefficients;
  the covariance is kept as `V_outcome`.
- In the joint model, a continuous outcome’s class-specific slopes now
  carry their covariate’s name (`x:Class1`, …) as they do without
  `predictors`, so [`summary()`](https://rdrr.io/r/base/summary.html)
  prints `x` rather than `Mod1` and `outcome_contrasts(term = "x")`
  finds them.
- On eight simulated sets (a randomised binary treatment, three classes
  with unequal variances and a second, pooled covariate, binary and
  three-category outcomes, a small class, 14% of outcomes and 5% of
  treatments missing, weak separation, 50,000 cases) the log-likelihood,
  estimates and standard errors (inverse information, sandwich, BCH
  sandwich) agree with a direct evaluation of the same likelihood to
  1e-6. No existing estimate changes.
- The standard errors of every joint `add_outcome(predictors = )` model,
  and of a BCH outcome, are computed block by block: each part of the
  model is differentiated on its own and the parts are combined exactly.
  They agree with the previous values to 3e-7 (relative), and a joint
  fit of 50,000 cases with two outcomes now takes about 2 s rather than
  17 s.

### Missing class predictors by full-information maximum likelihood

- `add_covariates(missing_predictors = "fiml")` keeps a case missing a
  predictor and averages its class term over the values the predictor
  could take, under a multivariate normal model for the predictors that
  is the same in every class, estimated with the class regression. The
  three-step with `correction = "ML"` or `"none"`, and the two-step
  (`steps = 2`), where the class term is each case’s item likelihood at
  step 1’s estimates; every `se` choice (the corrected standard errors
  carry step 1’s uncertainty as before, the two-step’s by the pseudo-ML
  formula). A case may miss up to three numeric predictors. The printout
  reads `Step 3 n : 1000 (353 incomplete, FIML)`; the predictors’ means
  and covariance are in `fit$sm$parameters$predictor_model`.
- A factor or 0/1 predictor with missing values is modelled as
  categorical: each combination of the levels of such predictors (up
  to 24) gets a probability, a multinomial logit on the numeric
  predictors, and a case missing one is summed over the levels it could
  have. Its logits are in `predictor_model$categorical`. On eight
  simulated sets (a binary or three-level predictor missing through an
  indicator, the class or another predictor, two binaries missing
  together, a rare level, a skewed numeric predictor, 50,000 cases) the
  log-likelihood, estimates and standard errors agree with a direct
  evaluation of the same likelihood to 1e-6; 50,000 cases take about 7
  s.
- With no predictor missing, the estimates and standard errors are the
  listwise ones exactly. With one predictor 15-55% missing, the
  estimates and standard errors agree with a direct numerical
  integration of the same likelihood to 1e-5. A fit of 50,000 cases
  takes about 20 s.
- In simulations where missingness depends on an indicator or on the
  class, listwise deletion biased the class-size intercepts (by up to
  1.3 at 55% missing) and FIML did not. Where it depends on the missing
  value itself, listwise is the unbiased rule and FIML is not; the help
  page says so. `"listwise"` stays the default.
- The two-step agrees with a direct evaluation of its likelihood to 1e-6
  on the same eight sets, and its standard errors, the step-1 term
  included, are the existing two-step formulas applied to the integrated
  likelihood.
- `fit_mixture(predictors = , missing_predictors = "fiml")` does the
  same in the one-step model, where the item parameters, the class
  regression and the predictors’ model are estimated together on the
  integrated likelihood; `n_steps = 2` and `3` route to the stepwise
  versions above. The standard errors are the whole model’s observed
  information, or its sandwich under `se = "robust"`, and
  [`measurement_estimates()`](https://pdvalencia.github.io/mixtureEM/reference/measurement_estimates.md)
  reads the item parameters’ from the same information. With no
  predictor missing the fit is the listwise one exactly. The predictors’
  model is counted in the number of parameters, as its density is in the
  log-likelihood.
- The one-step search starts from the mean-fill fit and also from the
  maxima of a fit to the complete cases, and takes every distinct start
  to its maximum. On a weakly separated three-class set every mean-fill
  start led to a lower maximum (by 2.5 log-likelihood units) than one of
  the complete-case starts. A fit of 50,000 cases takes about 40 s.
  [`vlmr_test()`](https://pdvalencia.github.io/mixtureEM/reference/vlmr_test.md)
  and the scaled
  [`lr_test()`](https://pdvalencia.github.io/mixtureEM/reference/lr_test.md)
  do not cover these fits yet.
- `add_outcome(predictors = , missing_predictors = "fiml")` does the
  same in the joint step 3, where the class regression and the distal
  outcomes are estimated together: each class is weighted by the case’s
  outcome density inside the average over the missing predictors.
  Continuous outcomes (equal or class-specific variances, pooled
  covariate slopes) and categorical ones, one or several, under
  `correction = "ML"`; every `se` choice. A covariate of the outcome
  must be complete (the call says how many cases miss one). On eight
  simulated sets (a missing binary, three-level or numeric predictor,
  three weakly separated classes, an outcome itself partly missing,
  50,000 cases) the log-likelihood, estimates and standard errors agree
  with a direct evaluation of the same likelihood to 1e-6; 50,000 cases
  take about 10 s. With no predictor missing the fit is the listwise one
  exactly.

### Growth mixtures with class-specific variances fit 20 to 70 times faster

- `fit_gmm(psi = "variances")` (growth-factor variances by class, their
  covariance shared) now hands each start to the closed-form Newton
  finish after 50 EM iterations, as `psi = "free"` already did, and
  updates the variances and the shared covariance inside EM by Newton’s
  method rather than a general optimiser. A three-class fit of 1,500
  cases takes about 2 s instead of about 100 s; one of 30,000 cases 12.5
  s instead of 234 s; one of 436 cases over five unequally spaced
  occasions, at 100 starts, 12.5 s instead of about 15 minutes.
- On eight simulated sets the reported maximum and estimates are
  unchanged. On a weakly separated set of 450 cases the search now finds
  a higher maximum than before, where a 4.5% class’s slope variance is
  below zero; the fit warns about it, as it does for any such variance.
  `n_replicated` is lower than before for these fits: a start is cut off
  after 12 Newton iterations, and one cut off while still climbing to
  the reported maximum does not count as replicating it.

### The latent profile vignette runs on the real data; collapsed fits are not “best”

- [`vignette("liang_park_lpa")`](https://pdvalencia.github.io/mixtureEM/articles/liang_park_lpa.md)
  now analyses Liang and Park’s (2025) Study 2 itself: the code
  downloads the authors’ public file and checks its checksum before
  fitting. It reproduces the paper’s profile log-likelihoods (two to
  five profiles), its profile means and entropy (.905), and its
  covariate odds ratios to two decimals with `assignment = "modal"`. A
  new section compares Masyn’s four within-profile covariance types on
  these data, where the class-varying types collapse onto the scale’s
  floor.
- **`liang_park_sim` is removed.** It was simulated from the paper’s
  published estimates; the real data replace it. Code that loaded it
  needs the vignette’s download chunk instead.
- [`compare_mixtures()`](https://pdvalencia.github.io/mixtureEM/reference/compare_mixtures.md)
  and
  [`compare_longitudinal()`](https://pdvalencia.github.io/mixtureEM/reference/compare_longitudinal.md)
  mark a fit with a collapsed class (the one whose warning says its BIC
  “cannot be compared with a clean fit’s”) in a new `Collapsed` column,
  printed as `^` after the log-likelihood with a one-line note, and **no
  longer name it the best K**: `best_k` and the “Best model” line take
  the lowest BIC among the other rows (among all rows when every one
  collapsed). The type sweep’s summary follows its types.
  [`report_methods()`](https://pdvalencia.github.io/mixtureEM/reference/report_methods.md)
  says which K were set aside. No log-likelihood, BIC or estimate
  changes; `best_k` changes only where a collapsed row had the lowest
  BIC.
- [`plot()`](https://rdrr.io/r/graphics/plot.default.html) of such a
  sweep agrees with its table: a collapsed row, or one with a copied or
  empty class, is drawn as a cross, and the larger minimum marker goes
  to the lowest BIC among the other rows, the row the table names best.

### Three classic tables as datasets

- `leading_crowd` is Coleman’s (1964) two-wave panel of 3,398
  high-school boys, the table Goodman (1974) used for latent class
  models with one and with two latent variables. `house_building` is
  Hagenaars’s (1988) two-wave Dutch panel of 1,185 respondents, the
  standard example of a residual association between two items (an open
  question and a coin task answered in the same interview).
  `abortion_attitudes` is McCutcheon’s (1987) sample of 2,762
  respondents to the 1978 and 1983 General Social Surveys (abortion,
  euthanasia and premarital sex, with survey year as the group), rebuilt
  from the survey files. It equals the printed table in every cell.
- Each help page lists the published fits the data reproduce with the
  priors switched off: L² 249.50 and 1.27 for Coleman’s one and two
  latent variables, 45.37 for house building’s two, and 83.17 and 15.91
  for McCutcheon’s two and three classes per year.
  `vignette("mglca_yrbs")` gains a section on the McCutcheon table:
  items with more than two categories, and an item held equal across the
  years.
- New
  [`vignette("residual_associations")`](https://pdvalencia.github.io/mixtureEM/articles/residual_associations.md):
  on Coleman’s panel, a two-class model that fails (L² 249.50 on 6 df),
  the bivariate residual that points at the principles question asked
  twice, and the refit that frees that pair (1.43 on 5 df with one
  association shared by the classes, 1.27 on 4 df with one per class;
  the likelihood-ratio test keeps the shared one). Then Hagenaars’s
  house building, where the pair links items of two latent variables:
  45.37 on 4 df without it, 1.93 with a symmetric link and 1.67 with a
  directed one.

### Residual associations in `fit_joint_classes()`

- `fit_joint_classes(residual_associations = )` frees links between
  items that share more than their classes explain, within one latent
  variable or across the two. A link is symmetric (`"a with b"`, one
  loglinear association) or, across the variables, directed (`"a -> b"`:
  `a` depends on its own class only and `b`’s logit takes `a` as a
  predictor; Hagenaars, 1988). The cells of the two class variables are
  summed over exactly and missing items are summed out. Binary and
  ordinal items, the same number of classes on both sides, one-step, no
  covariates. The fit prints as two class variables (joint class
  probabilities and the links), and
  [`absolute_fit()`](https://pdvalencia.github.io/mixtureEM/reference/absolute_fit.md)
  (complete data),
  [`lr_test()`](https://pdvalencia.github.io/mixtureEM/reference/lr_test.md)
  and the information criteria apply.
- [`absolute_fit()`](https://pdvalencia.github.io/mixtureEM/reference/absolute_fit.md)
  now also scores
  [`fit_lta()`](https://pdvalencia.github.io/mixtureEM/reference/fit_lta.md)
  and
  [`fit_rmlca()`](https://pdvalencia.github.io/mixtureEM/reference/fit_rmlca.md)
  fits with residual associations, on complete data.

### Mixed models hold continuous variances equal across classes by default

- A
  [`fit_mixture()`](https://pdvalencia.github.io/mixtureEM/reference/fit_mixture.md)
  whose `measurement` mixes continuous items with others now holds each
  continuous item’s variance equal across the classes unless
  `variances_equal = FALSE`, the same default a model with only
  continuous items has had (Day, 1969; Hathaway, 1985: with variances
  free by class the normal likelihood has no maximum). **Mixed fits that
  relied on the old default change**: they now estimate fewer parameters
  and their log-likelihood, criteria and estimates move. Pass
  `variances_equal = FALSE` to reproduce them.
  [`compare_mixtures()`](https://pdvalencia.github.io/mixtureEM/reference/compare_mixtures.md)
  follows the same default.

### `absolute_fit()` on multiple-group fits whose class sizes differ by group

- [`absolute_fit()`](https://pdvalencia.github.io/mixtureEM/reference/absolute_fit.md)
  used to refuse a one-step `group_effects = "both"` or `"prevalence"`
  fit, treating the group like any covariate. When the group is all the
  class sizes depend on, the model still implies one table per group, so
  the statistics are now computed group by group with each group’s own
  class sizes, on Q(W - 1) - P df. This is the fit test of Clogg and
  Goodman’s (1985) simultaneous latent class models. On
  McCutcheon’s (1987) table it gives L² 45.21 on 24 df with the items
  shared across the years, and 15.91 on 6 df with everything free. A fit
  with any other predictor is still refused.
  [`bivariate_residuals()`](https://pdvalencia.github.io/mixtureEM/reference/bivariate_residuals.md)
  is unchanged.

### A warning when the data cannot pin down a parameter

- [`fit_mixture()`](https://pdvalencia.github.io/mixtureEM/reference/fit_mixture.md)
  and
  [`fit_lta()`](https://pdvalencia.github.io/mixtureEM/reference/fit_lta.md)
  now check the categorical models they fit for parameters the data
  cannot identify: directions in which other values give every response
  pattern exactly the same probability. Three classes on four binary
  items is the classic case (Goodman, 1974): it has a spare degree of
  freedom and is still not identified, and under the default prior it
  converges and prints estimates and standard errors as if nothing were
  wrong, because the prior picks one of the equally good answers. One
  warning names the items and classes (or statuses, or the transition
  probabilities) involved; nothing is printed when the model is
  identified. The result is stored as `$identification`, and
  [`summary()`](https://rdrr.io/r/base/summary.html) adds one line when
  the check fired. See
  [`?identification`](https://pdvalencia.github.io/mixtureEM/reference/identification.md).
- A mixture over chains observed at too few occasions is caught too: two
  classes over two statuses at three occasions have eight status paths,
  so seven free path probabilities, to identify eleven class, initial
  and transition parameters. Transition models with covariates on the
  initial status, the transitions or the items, and random-intercept
  models, are not checked.
- The check reads the case scores at the solution, once per distinct
  response pattern, so it costs a fraction of one EM iteration.
  Probabilities at 0 or 1, copied classes and a negative df keep their
  own messages and do not raise this one. No estimate changes.

### A later outcome on the type of change in a mixture transition model

- `fit_lta(n_classes = 2, distal = y, distal_on = "chain")` relates a
  distal outcome to the latent class above the chain of statuses, the
  person’s type of change (“do people who keep moving do worse later
  than people who stay put?”), and `mover_stayer = TRUE` with it
  compares movers and stayers. `distal_on = "both"` lets the outcome
  depend on the type of change and the state at the last wave together.
  Both are fitted in one step, the outcome joining the likelihood: a
  Gaussian outcome gets a mean and variance per class (or per class and
  last status), a binary one a probability, and a missing value
  contributes nothing. `distal` carries the estimates with standard
  errors and
  [`outcome_contrasts()`](https://pdvalencia.github.io/mixtureEM/reference/outcome_contrasts.md)
  the class-versus-class differences. The default, `distal_on = "last"`,
  is the three-step outcome on the last status and is unchanged.
- The outcome’s variances and probabilities carry the items’ priors
  (`bayes_constants$variances`, `$categorical`), centred on its own mean
  and variance. Without them, an outcome with no real class difference
  can make a class of a few percent of the cases whose outcome happens
  to cluster; with them the classes stay those of the chain.
- The reported log-likelihood equals a brute-force sum over every class
  and status path, and the standard errors are the observed information
  of the fitted objective (priors included).
- [`add_outcome()`](https://pdvalencia.github.io/mixtureEM/reference/add_outcome.md)
  now takes a mixture transition model fitted without an outcome, and
  relates the outcome to its type of change with the classes held where
  the model put them: `add_outcome(fit, y)` for the chain class,
  `distal_on = "both"` for the class together with the last status. BCH,
  ML and the two-step (`steps = 2`) all apply, with proportional or
  modal assignment, and `se = "corrected"` carries the uncertainty of
  every parameter of the transition model. The estimates equal those of
  the bias-adjusted three-step computed directly from the model’s
  posteriors. [`print()`](https://rdrr.io/r/base/print.html) names the
  classes movers and stayers on a mover-stayer model.
  `fit_lta(distal_on = "chain"/"both", n_steps = 2 or 3)` now runs this
  route instead of refusing.
- Which to use: in simulation the one-step estimated the difference
  between types of change best, while the stepwise estimates were pulled
  towards zero whenever the items left the types of change poorly
  separated; but with no real difference the one-step called one
  significant 22% of the time at the 5% level, the stepwise routes 1-4%.
  [`?fit_lta`](https://pdvalencia.github.io/mixtureEM/reference/fit_lta.md)
  (“Which to use”, under `distal_on`) gives the numbers and the check:
  estimate in one step, confirm against
  [`add_outcome()`](https://pdvalencia.github.io/mixtureEM/reference/add_outcome.md)
  on the model without the outcome. Nothing changes numerically for
  existing calls.

### `prevalence_change()`: did the status shares change between occasions?

- `prevalence_change(fit, from = 1, to = 3)` after
  [`fit_lta()`](https://pdvalencia.github.io/mixtureEM/reference/fit_lta.md)
  gives the change in each status’s share between two occasions, in
  percentage points, with a standard error, a confidence interval and a
  z test, and a Wald test of whether any share changed (K - 1 df).
  `to = "all"` compares every later occasion with `from` at once, the
  test of marginal homogeneity at the latent level ((K - 1)(T - 1) df).
  The shares are
  [`status_prevalences()`](https://pdvalencia.github.io/mixtureEM/reference/status_prevalences.md)’s,
  averaged over the covariates in a model with predictors and over the
  classes in a mixture. Their covariance comes from the fit’s own
  covariance matrix by the delta method, so two-step and three-step fits
  keep their step-one correction and a robust or survey covariance its
  sandwich. `class =` follows one latent class’s chain.
- A change in a status’s share means something only if the status is the
  same at both occasions, so a fit with
  `measurement_invariance = "none"` is refused, and under partial
  invariance the printout says which items or statuses are free. A fit
  with a different number of statuses at each occasion is refused.
- In simulations with no change (200 samples of 500 cases, default
  priors) the 5% test rejected 5.5% of the time and the 95% intervals
  covered the true change 94-96% of the time; the delta-method standard
  error was within 2% of the estimate’s sampling spread.

### Mixed measurement models can hold their continuous variances equal

- `fit_mixture(measurement = list(binary = ..., continuous = ...), variances_equal = TRUE)`
  now holds each continuous item’s variance equal across the classes,
  beside the categorical items. It used to stop with a message pointing
  to a route that did not exist. The default for a mixed model is
  unchanged (class-varying variances).
  [`blrt()`](https://pdvalencia.github.io/mixtureEM/reference/blrt.md),
  the bootstrap and the absolute-fit refits carry the constraint into
  their replicates.
- With no continuous items at all, `variances_equal = TRUE` is refused
  with a message that says so.

### Binary growth mixtures: growth predictors and fixed variances

- `fit_gmm(family = "binomial")` now takes `growth_predictors`: each
  case’s log-odds trajectory is shifted by its own covariates,
  `Lambda_t (alpha_k + Gamma_k x_i + b_i)`, with the regressions shared
  by the classes or by class (`growth_predictors_equal = FALSE`). Each
  case is integrated over its random effects about its own curve, on
  Gauss-Hermite nodes centred on that case’s posterior
  (`n_quadrature / 3` per random effect), which needs a fifth of the
  work of the shared rule when the random effects are moderate. The
  winner is rescored on the shared rule at `n_quadrature`, and where the
  two differ by more than 0.01 (a wide random effect, whose posterior is
  far from normal) the fit is continued on the shared rule, which then
  gives the reported solution. The standard errors of the regressions
  come with the rest from
  [`growth_estimates()`](https://pdvalencia.github.io/mixtureEM/reference/growth_estimates.md).
  [`predict()`](https://rdrr.io/r/stats/predict.html) needs the
  covariates in `newdata`, and
  [`blrt()`](https://pdvalencia.github.io/mixtureEM/reference/blrt.md)
  draws its replicates at the observed covariates.
- `fix` holds a growth-factor variance at zero in a class (with its
  covariances), the intercept’s variance at any value and its
  covariances, under `psi = "equal"` or `"free"`: for example a class
  whose slope does not vary beside one whose slope does.
- Not available yet: growth predictors with `random_effects = "none"`
  (the binary latent class growth model) and other fixed values with a
  binary outcome; both are refused with a message.
- The per-case nodes are now worked through a block of nodes at a time,
  so a fit of 20,000 cases holds about 0.7 GB in each worker rather than
  1.7 GB. The results are unchanged to rounding.
- The starts are now compared on a coarser per-case rule (seven tenths
  of the nodes, 7 per random effect at the default) and only the winner
  is continued on the full one, then checked against the shared rule as
  before. On 20,000 cases the search of 20 starts takes half the time;
  on the stress sets the reported maxima are unchanged except where the
  shared-rule check now has the last word.
- A binary growth mixture whose class has no spread in one direction (a
  growth-factor variance at zero, or two growth factors correlated at +1
  or -1) is now noted in [`print()`](https://rdrr.io/r/base/print.html)
  and [`summary()`](https://rdrr.io/r/base/summary.html), and the lines
  are kept in `fit$growth$psi_edge`. Such a point is a valid maximum and
  is common with answers of 0 and 1, so it is a note, not a warning;
  [`?variance_warnings`](https://pdvalencia.github.io/mixtureEM/reference/variance_warnings.md)
  says when a smaller model may fit as well.

### Growth mixture models of several outcomes: classes may differ in spread

- [`fit_gmm()`](https://pdvalencia.github.io/mixtureEM/reference/fit_gmm.md)
  with several outcomes (or with `residual_covariances`) no longer holds
  everything equal across classes. `psi = "variances"` or `"free"` lets
  the growth-factor covariance differ by class, `residual_equal = FALSE`
  the residual variances, and the new `covariances_equal` the residual
  covariances (by default they follow `residual_equal`; set it to share
  one and not the other).
- `growth_predictors` regress every outcome’s growth factors on
  covariates, shared by the classes or by class
  (`growth_predictors_equal = FALSE`), and `fix` holds named
  growth-factor variances and covariances (`"linear_DEP"`,
  `"intercept_DEP with intercept_ANX"`) at a value in one class, for
  example a class with no variation around its own trajectories.
- Missing answers are handled by maximum likelihood as before, with
  growth predictors too: each M-step fills in a case’s unobserved
  outcomes from its observed ones and its own covariates, so its cost
  does not grow with the number of missingness patterns.
- The leading starts of these models are finished with Newton steps on
  the exact curvature of the log-likelihood, now available with growth
  covariates as well; standard errors from
  [`growth_estimates()`](https://pdvalencia.github.io/mixtureEM/reference/growth_estimates.md)
  use the same closed form. Their search runs in two stages: every start
  for 20 EM iterations, then the best fifth (at least four) to
  convergence. On simulated three-outcome data (1,000 cases; one set of
  30,000) a three-class model with everything class-specific takes 2-4
  seconds on eight cores at `n_init = 50` (20 seconds at 30,000 cases);
  a model with growth predictors and 10% of answers missing at random,
  24 seconds.

### Correlated residuals in latent profile transition and repeated-measures models

- `fit_lta(residual_covariances = )` and
  `fit_rmlca(residual_covariances = )` free named pairs of continuous
  items, which then stay correlated within a status (or class) instead
  of being forced independent. The pairs are named on the item base
  names, as in
  [`fit_mixture()`](https://pdvalencia.github.io/mixtureEM/reference/fit_mixture.md)
  (`"y1 with y2"`, `c("y1", "y2")`, a list, or `"all"`), and freed at
  every occasion. `covariances_equal = TRUE` shares each covariance by
  the statuses; by default each status has its own, as it has its own
  variances.
- A covariance inside one occasion links no two occasions, so the
  statuses still form a chain and the likelihood is exact, with missing
  items handled by full-information maximum likelihood. Under
  `measurement_invariance = "full"` a status’s means, variances and
  covariances are held equal across occasions; under `"none"` each
  occasion has its own.
- The variance prior applies to each status’s covariance matrix, one
  measurement equation per occasion, each centred on its own occasion’s
  marginal variances.
- [`print()`](https://rdrr.io/r/base/print.html) names the pairs;
  [`measurement_summary()`](https://pdvalencia.github.io/mixtureEM/reference/measurement_summary.md)
  shows each occasion’s means, variances, covariances and implied
  within-status correlations;
  [`measurement_estimates()`](https://pdvalencia.github.io/mixtureEM/reference/measurement_estimates.md)
  reports them with standard errors.
- Covariates on the initial statuses and the transitions
  (`predictors_initial`, `predictors_transition`) can be added.
- The reported log-likelihood is the exact one: it equals a brute-force
  sum over every status path, with and without missing items. Standard
  errors come from the observed information of the whole model,
  measurement included. On simulated data with up to every pair free,
  covariances that reverse sign between statuses, a 6% status, 15%
  missing at random and 30,000 cases, the 30,000-case model takes about
  a minute on four cores.
- Not yet available with it: ties by item or by status, a random
  intercept, several classes of chains, item covariates, groups,
  weights, survey designs, constraint tables and the two- and three-step
  routes. Each is refused by name. Without `residual_covariances`
  nothing changes numerically.

### Residual associations between categorical items

- `fit_mixture(residual_associations = )` frees named pairs of binary,
  ordinal or nominal items, which then stay associated within a class
  instead of being forced independent (local dependence). A binary pair
  adds the within-class log odds ratio; an ordinal pair the log odds
  ratio per category step (the uniform association of Goodman, 1979,
  used for latent class models by Asparouhov & Muthen, 2015); a nominal
  pair the full table of log odds ratios (Hagenaars, 1988).
  `associations_equal = FALSE` lets each association differ by class.
  Items joined through shared pairs form one joint table. The likelihood
  stays closed form, so missing items are handled by full-information
  maximum likelihood, and the categorical prior spreads its pseudo-cases
  over each joint table, centred on the independence model of the cases
  that answered all of its items.
- [`print()`](https://rdrr.io/r/base/print.html) shows the associations
  and their odds ratios;
  [`measurement_estimates()`](https://pdvalencia.github.io/mixtureEM/reference/measurement_estimates.md)
  reports them with standard errors beside each item’s within-class
  probabilities;
  [`plot()`](https://rdrr.io/r/graphics/plot.default.html),
  [`predict()`](https://rdrr.io/r/stats/predict.html),
  [`simulate()`](https://rdrr.io/r/stats/simulate.html),
  [`compare_mixtures()`](https://pdvalencia.github.io/mixtureEM/reference/compare_mixtures.md)
  and
  [`blrt()`](https://pdvalencia.github.io/mixtureEM/reference/blrt.md)
  (given the specification) take them.
- [`bivariate_residuals()`](https://pdvalencia.github.io/mixtureEM/reference/bivariate_residuals.md)
  on a categorical model now names the largest pair and the
  `residual_associations =` line that frees it, and on a fit with
  associations computes each linked pair from its joint table and lists
  the modelled pairs. Pairs are never freed automatically.
- With one class the estimates are the loglinear model’s exactly (log
  odds ratios of the observed table; the Poisson loglinear fit for an
  ordinal pair). On simulated data with chains of linked items,
  class-specific and reversed associations, a small class, sparse cells
  and missing items, the estimates and standard errors are stable at n =
  50,000 in under 30 seconds.
- `fit_lta(residual_associations = )` does the same in a latent
  transition model, within an occasion (`"u4 with u5"`, at every
  occasion) and across occasions (`"u1 with u1"`, an item with itself at
  adjacent occasions; `"across_time"` for every item), the alternative
  to a random intercept for dependence between occasions (Asparouhov &
  Muthen, 2015). A within pair is one coefficient over the occasions
  when both items are held equal across them, else one per occasion; an
  item linked with itself is one coefficient over all its steps. An item
  linked over three or more occasions is one table whose normaliser
  depends on the whole status path, so the model sums over every path
  exactly (up to 1,024 paths). Missing items are summed out, standard
  errors come from the observed information, and the prior is the
  transition model’s own, spread over each joint table. The fit has
  class `"lta_assoc"` with
  [`print()`](https://rdrr.io/r/base/print.html),
  [`summary()`](https://rdrr.io/r/base/summary.html),
  [`logLik()`](https://rdrr.io/r/stats/logLik.html) (so
  [`AIC()`](https://rdrr.io/r/stats/AIC.html) and
  [`BIC()`](https://rdrr.io/r/stats/AIC.html)),
  [`coef()`](https://rdrr.io/r/stats/coef.html),
  [`vcov()`](https://rdrr.io/r/stats/vcov.html) and
  [`predict()`](https://rdrr.io/r/stats/predict.html). It fits one chain
  of statuses: classes, covariates, groups, a random intercept, survey
  designs and `constraints` are refused for now.
- `fit_rmlca(residual_associations = )` takes the same pairs in a
  repeated-measures latent class model, where each case keeps one class
  over the occasions; it returns the same `"lta_assoc"` object.
- `constraints` takes rows on the associations
  (`parameter = "association"`, `item = "u1 with u2"`, one cell of a
  nominal pair as `"u1 with u2 [2:3]"`): fixed at a value, held equal
  across classes or across pairs. A `label` on an item’s `"probability"`
  holds its terms equal across classes; for a linked item that is its
  distribution given its partners. Hagenaars’s (1988) local dependence
  model with two latent variables, written as four classes with each
  item tied across the other variable, reproduces his published
  log-likelihood (-2905.510, 12 parameters).
- `group` with `group_effects = "both"` or `"measurement"` gives each
  group its own copy of the items and their associations, with
  `group_invariant_params = c("probabilities", "associations")` or
  `group_invariant_items` holding them equal across groups. The
  configural model equals the groups fitted one by one, and the fully
  invariant one equals `group_effects = "prevalence"`, to the last
  digit. Survey weights, strata and clusters work as for any other model
  (design-based standard errors).
- A mixed `measurement` list may carry the pairs inside one of its
  categorical blocks, beside continuous items.
- [`measurement_summary()`](https://pdvalencia.github.io/mixtureEM/reference/measurement_summary.md)
  now shows such a fit’s item probabilities and associations (it printed
  an empty table).
- Not yet available: `predictors_items`, `factors`,
  `residual_covariances` alongside, and `group` or `constraints` on a
  mixed measurement model.
- Standard errors on these fits come from each case’s exact score (the
  design averaged over the cells a case is consistent with, less its
  average over every cell), as for every other categorical family,
  instead of differencing the likelihood: on 50,000 cases with three
  pairs they take 18 seconds instead of 113, and agree with the
  differenced ones to 3e-5. The same scores serve the quasi-Newton
  finish and the stepwise corrections. No reported number moves beyond
  the fit’s convergence tolerance.
- `bivariate_residuals(n_reps = )` now calibrates such a fit: each
  bootstrap replicate is refitted with the same pairs and scored from
  its own joint tables, so a modelled pair stays near zero in every
  replicate. `blrt(from_fit = )`, and `blrt(fits = )`, take such a fit
  and refit every replicate with its pairs.
- The bootstrap replicates of `bivariate_residuals(n_reps = )` are now
  fitted with the fitted model’s own prior strengths
  (`bayes_constants`), for every family. A model fitted by plain maximum
  likelihood had its residuals referred to replicates fitted with the
  default priors.
- Stepwise analyses on such a fit carry step one’s uncertainty:
  `se = "corrected"` in `n_steps = 3`,
  [`add_covariates()`](https://pdvalencia.github.io/mixtureEM/reference/add_covariates.md)
  and
  [`add_outcome()`](https://pdvalencia.github.io/mixtureEM/reference/add_outcome.md)
  (BCH, and ML with class predictors) adds the Bakk-Oberski-Vermunt
  term, and `n_steps = 2` gives the pseudo-ML variance, instead of
  warning and reporting the step-3 sandwich. The
  [`vlmr_test()`](https://pdvalencia.github.io/mixtureEM/reference/vlmr_test.md)
  of two such fits runs as well. Fits without associations are
  untouched.

### `fit_joint_classes()`: two latent profile variables

- [`fit_joint_classes()`](https://pdvalencia.github.io/mixtureEM/reference/fit_joint_classes.md)
  takes `measurement_x = "continuous"` and
  `measurement_y = "continuous"`: each variable measured by continuous
  items with a mean and a variance per class, the association,
  covariates on either variable, `association = "none"` and the two-step
  estimator as for categorical items. With equal item counts the fit is
  the two-occasion latent transition model with a different number of
  statuses at each occasion
  (`fit_lta(n_statuses = c(n_x, n_y), measurement = "continuous")`);
  under plain maximum likelihood with no association and no covariates
  it is the two separate latent profile analyses with class-varying
  variances. Both identities hold exactly. Missing item values are
  handled by full-information maximum likelihood. `predictors_items`
  takes binary and ordinal items only.
- A continuous side may also sit beside a binary or an ordinal one
  (`measurement_x = "continuous", measurement_y = "binary"`, or the
  other way round). Each side keeps its own item model: the occasion
  model is a mixed block, a continuous sub-model for one variable’s
  items and a binary or ordinal one for the other’s. Under plain maximum
  likelihood with no association and no covariates the fit is the latent
  profile analysis of one side plus the latent class analysis of the
  other, exactly. Standard errors are the full observed-information
  ones, every item parameter included. A binary side coded 1/2 is read
  as 0/1.
- The default variance prior keeps a class from collapsing onto one
  value of an item, where the likelihood has no upper bound. On
  simulated data with a small class or an item with a floor, every plain
  maximum-likelihood solution found had such a collapsed variance, and
  the default fit did not; plain maximum likelihood
  (`bayes_constants = list(variances = 0)`) is available but should be
  read with that in mind.
- Nothing changes for categorical items: the starting values and the
  prior of every existing model are as before.

### `fit_lta()` with a mixed item block: three fixes

- Sorting the statuses by size (`order_by_size = TRUE`, the default)
  reordered the status sizes and the transition matrices but left a
  mixed block’s item parameters where they were. Whenever the search
  found the statuses in another order than their sizes, each status was
  reported with another status’s item means, variances and
  probabilities. On a simulated two-status example, five starts in six
  showed the larger status (78% of the cases, whose continuous items
  average 0.05) with an item mean of 2.9. The fitted model and its
  log-likelihood were right; the item table was attached to the wrong
  status labels. It is now permuted with the rest.
- A mixed block’s sub-models took their missing-data form from the first
  occasion only, so a continuous item complete there and missing later
  gave every start a log-likelihood that was not a number, and the fit
  stopped with “Every random start failed”. Every occasion is now read.
- A mixed block of binary, ordinal and continuous items is now packed
  and scored item by item: its standard errors are the
  observed-information ones (they were the outer product of the case
  scores, conditional on the measurement model) and the fit gets the
  same finishing climb as a model with one item type. Under the default
  priors, with the items held equal across occasions (the default), the
  prior of a mixed block could not be priced, so EM stopped and the
  starts were ranked on the plain log-likelihood rather than on the
  objective EM climbs; it is priced now. On three simulated two-status
  data sets with 5% missing values the estimates moved by at most 0.001
  and the log-likelihood by less than 0.001.
  [`measurement_summary()`](https://pdvalencia.github.io/mixtureEM/reference/measurement_summary.md)
  shows the overall column for a mixed block.

### Faster standard errors for latent transition models under a prior

- The prior’s curvature in a latent transition model’s standard errors
  is now taken by differencing the prior’s analytic gradient (2p
  evaluations for p parameters) instead of the log-prior itself (2p(p +
  1)). On 50,000-case joint models with default settings the whole fit
  took 58.8 s instead of 94.5 s (two continuous sides) and 82.0 s
  instead of 161.1 s (continuous beside binary). The two routes agree to
  1e-7 on every model compared (binary, ordinal, continuous and mixed
  items, with and without covariates), the size of the old route’s own
  differencing error, so standard errors move only in their seventh
  significant digit or beyond. A random-intercept model keeps the old
  route.

### Latent transition models with nominal items: standard errors, and minutes become seconds

- `fit_lta(measurement = "categorical")` without a random intercept now
  reports standard errors for every parameter, item parameters included
  ([`measurement_estimates()`](https://pdvalencia.github.io/mixtureEM/reference/measurement_estimates.md)),
  and its transition standard errors are the full observed-information
  ones rather than conditional on the item parameters. A nominal item’s
  category probabilities are carried as the cumulative logits of its
  categories with a free set of thresholds per status, which describes
  any set of category probabilities, so the model, its likelihood and
  its estimates are unchanged: the same data fitted as `"categorical"`
  and as `"ordinal"` give the same log-likelihood and the same item
  standard errors.
- The same change gives these models the finishing climb with exact
  derivatives that the other item types already had. A 400-case model
  with items free over occasions took 368 s and now takes 3.7 s,
  reaching the same log-likelihood; before, the climb ran out of
  iterations along a flat ridge and the fit was reported as not
  converged. Estimates can move by the small amount the old climb
  stopped short of the maximum.
- A three-step model’s step 3 is unchanged.

### Faster standard errors and finishing for cross-sectional models

- [`measurement_estimates()`](https://pdvalencia.github.io/mixtureEM/reference/measurement_estimates.md),
  [`growth_estimates()`](https://pdvalencia.github.io/mixtureEM/reference/growth_estimates.md)
  and the one-step class regression and distal outcome standard errors
  take the prior’s curvature by differencing the prior’s analytic
  gradient (2p evaluations) instead of the log-prior itself (2p(p + 1)).
  On 1,000-case models the standard-error step took 0.49 s instead of
  3.65 s (a three-group binary model), 0.53 s instead of 2.16 s
  (four-category items) and 0.24 s instead of 1.29 s (a
  repeated-measures model). Over thirteen models of nine kinds the
  standard errors agree with the old route to 1e-9 relative or closer;
  the largest move, 6e-5 relative, is on a probability of 6e-6 whose
  standard error is 4e-6 either way.
- The step-one variance in the corrected (Bakk-Oberski-Vermunt) standard
  errors of a three-step or two-step model is taken by differencing the
  likelihood’s analytic gradient instead of the likelihood itself. On
  2,000-3,000-case models a corrected covariate step three took 0.7 s
  instead of 5.2 s (binary, continuous and nominal items together), 0.8
  s instead of 4.9 s (nominal items), 0.5 s instead of 2.4 s (a latent
  profile model) and 0.3 s instead of 1.0 s (counts). The corrected
  standard errors agree with the old route to 6e-7 relative or closer.
  The likelihood-ratio tests that use the same matrix are unchanged.
- With ordinal items, item covariates (`predictors_items`) and the
  default prior, the finishing climb after EM now has the prior’s
  gradient and curvature in closed form rather than by differences. Same
  iterations and log-likelihood; a 2,000-case model fitted in 8.5-9.2 s
  instead of 11.4 s.

### A continuous distal outcome under ML: several starts, and a warning when a class collapses

- `add_outcome(correction = "ML")` on a continuous outcome (and
  [`fit_mixture()`](https://pdvalencia.github.io/mixtureEM/reference/fit_mixture.md)’s
  three-step outcome under ML) now searches from several starts instead
  of one: twenty random ones, the best two climbed to the end, and, with
  `variances = "class_specific"`, the shared-variance model’s maximum
  with its variances freed. From its single start the search could stop
  well below the maximum when the outcome is far from normal within the
  classes, a floor of zeros or a long tail. On simulated floored
  outcomes the log-likelihood rose by 1.6 to 100 and class means moved
  by up to 5.8; on one growth mixture with an outcome half of whose
  values are zero it rose by 2.7 (class mean 1.62 to 1.05) and on
  another by 14.6. Wherever the old start already reached the maximum,
  which was every outcome near normality, nothing moves (log-likelihoods
  within 2e-10). The starts use their own seed and leave the session’s
  random numbers untouched, so results are reproducible. The step is
  faster than before, because its final climb now uses the exact
  gradient.
- With `variances = "class_specific"` a class’s variance can shrink onto
  a value many cases share, where the likelihood has no upper bound.
  Such a solution is now never preferred to one without a collapsed
  class, and when every start collapses,
  [`add_outcome()`](https://pdvalencia.github.io/mixtureEM/reference/add_outcome.md)
  warns that the class’s mean is not an estimate and points to
  `correction = "BCH"` or `variances = "equal"`. Before, it reported
  that class silently. Fits with `correction = "BCH"`, with a
  categorical outcome, or with outcome covariates are unchanged.
- [`?add_outcome`](https://pdvalencia.github.io/mixtureEM/reference/add_outcome.md)
  has a new section, “The outcome as a covariate of class membership”,
  on relating classes to a distal outcome by entering the outcome as a
  covariate (Lanza, Tan & Bray, 2013): what that approach assumes, and
  how each such analysis maps to an
  [`add_outcome()`](https://pdvalencia.github.io/mixtureEM/reference/add_outcome.md)
  call.

### `link_models()`: survey designs, a test of association, new cases and a methods paragraph

- [`link_models()`](https://pdvalencia.github.io/mixtureEM/reference/link_models.md)
  takes `strata` and `cluster` (and sampling weights through `weights`
  with `weight_type = "sampling"`). With none of them given it uses the
  design every linked model was fitted with, and refuses models fitted
  with different ones. Under a design or sampling weights the standard
  errors are a survey-linearized sandwich; the corrected ones add each
  model’s step-1 uncertainty measured by that model’s own sandwich. This
  changes the numbers of one existing call: linking models that were
  fitted with sampling weights used to ignore those weights in step 3
  and now applies them. Unweighted links, and links given bare `weights`
  (still frequency counts), are unchanged.
- `association = "none"` fits the link with no relation between the
  occasions’ classes, and `lr_test(none, free)` tests whether the two
  classifications are related; under a design the test carries the
  scaling correction.
  [`lr_test()`](https://pdvalencia.github.io/mixtureEM/reference/lr_test.md)
  accepts two links built from the same models and refuses a link beside
  any other kind of fit.
- [`predict()`](https://rdrr.io/r/stats/predict.html) classifies new
  cases under every linked model and returns each occasion’s class
  probabilities given all of them; the fit now carries the same
  probabilities for its own cases in `posterior`.
  [`report_methods()`](https://pdvalencia.github.io/mixtureEM/reference/report_methods.md)
  writes the methods paragraph of a link.
- [`print()`](https://rdrr.io/r/base/print.html) on a link now names the
  standard errors it shows; it used to say they treated the
  classification error as known even when they were corrected.
- Step 3 now uses its exact gradient, so a link with a covariate fits
  several times faster; the estimates and standard errors are the same.

### Item-response probabilities with standard errors for a latent transition model

- [`measurement_estimates()`](https://pdvalencia.github.io/mixtureEM/reference/measurement_estimates.md)
  now accepts a
  [`fit_lta()`](https://pdvalencia.github.io/mixtureEM/reference/fit_lta.md)
  model and returns its item parameters (response probabilities, or
  means and variances) by status, each with a standard error, z
  statistic and p-value. An item held equal over occasions is reported
  once (`occasion = "all"`); a free one once per occasion. The three
  estimators of the cross-sectional version are available (`"robust"` by
  default, `"hessian"`, `"opg"`), formed from the fitted model’s own
  information; a stepwise fit reports its step-1 measurement model.
  Ordinal items now print with their item name and category in
  [`measurement_estimates()`](https://pdvalencia.github.io/mixtureEM/reference/measurement_estimates.md)
  wherever they appear. Nothing about how any model is fitted changes.
- [`fit_lta()`](https://pdvalencia.github.io/mixtureEM/reference/fit_lta.md)
  and
  [`fit_rmlca()`](https://pdvalencia.github.io/mixtureEM/reference/fit_rmlca.md)
  with `measurement = "categorical"` now stop at once, saying the codes
  must start at 1, when an item is coded from 0. Such data used to fail
  every random start with a message that pointed at the search instead
  of the coding.

### A bootstrap p-value for absolute fit: `absolute_fit(fit, bootstrap = TRUE)`

- [`absolute_fit()`](https://pdvalencia.github.io/mixtureEM/reference/absolute_fit.md)
  can now simulate the reference distribution of L², X², Cressie-Read
  and the dissimilarity index instead of trusting the chi-square one,
  which is badly wrong on the sparse tables latent class models usually
  have. Each of `reps` draws (default 500) is a data set of the same
  size drawn from the fitted model and fitted with the same
  specification; the p-value is the share of draws that fit at least as
  badly as the data. Plain latent class models, repeated-measures and
  multiple-group (`group_effects = "measurement"`) models and latent
  transition models are covered. With missing data each simulated case
  keeps the real case’s missing answers and the MAR statistic is the one
  tested. `bootstrap_control` sets the starts per draw, the cores and a
  seed; the result does not depend on the number of cores, and an
  interrupt keeps the draws already made. Fits with sampling weights or
  a survey design are refused, with the reason. Nothing changes unless
  `bootstrap = TRUE`.
- A sweep run with `blrt = TRUE` already refits each smaller model to
  data drawn from it, which is one bootstrap draw of its fit statistics.
  [`blrt()`](https://pdvalencia.github.io/mixtureEM/reference/blrt.md)
  now keeps those statistics, and
  `absolute_fit(x, k = , bootstrap = TRUE)` on a comparison reuses them
  and draws only the rest of `reps` (data without missing values; the
  printout says how many were reused). Nothing new is printed by the
  sweep.
- `blrt(from_fit = )` on a repeated-measures model with polytomous items
  now passes the fitted number of categories to every draw, so a draw in
  which no case gave an item’s top category is still fitted over all of
  them. Draws that contain every category are fitted as before.
- The saturated model behind the missing-data statistics
  ([`absolute_fit()`](https://pdvalencia.github.io/mixtureEM/reference/absolute_fit.md),
  [`mcar_test()`](https://pdvalencia.github.io/mixtureEM/reference/mcar_test.md))
  is fitted several times faster, by an accelerated EM that also stops
  nearer its maximum than the plain one did; every printed number is
  unchanged.
- With `bootstrap_control`’s default `n_init = 0`, a latent transition
  model’s draws are continued from the fitted model alone, as every
  other model’s are. They used to fit one random start beside it as
  well, which doubled their cost and, over 500 draws, never reached a
  better maximum.

### A different number of statuses at each occasion: `n_statuses = c(5, 4, 5)`

- [`fit_lta()`](https://pdvalencia.github.io/mixtureEM/reference/fit_lta.md)
  now takes one number of statuses per occasion, as when the enumeration
  at each wave picks a different number of profiles. Each transition
  table has a row per status at the earlier occasion and a column per
  status at the later one, and every printout, accessor and plot
  ([`transition_matrix()`](https://pdvalencia.github.io/mixtureEM/reference/transition_matrix.md),
  [`status_prevalences()`](https://pdvalencia.github.io/mixtureEM/reference/status_prevalences.md),
  [`class_sizes()`](https://pdvalencia.github.io/mixtureEM/reference/class_sizes.md),
  [`class_assignments()`](https://pdvalencia.github.io/mixtureEM/reference/class_assignments.md),
  [`transition_patterns()`](https://pdvalencia.github.io/mixtureEM/reference/transition_patterns.md),
  [`measurement_summary()`](https://pdvalencia.github.io/mixtureEM/reference/measurement_summary.md),
  [`classification_diagnostics()`](https://pdvalencia.github.io/mixtureEM/reference/classification_diagnostics.md),
  [`report_methods()`](https://pdvalencia.github.io/mixtureEM/reference/report_methods.md))
  shows each occasion’s own statuses only. Binary, ordinal and
  continuous items, with missing data; covariates on the first
  occasion’s status and on the transitions
  (`transition_effects = "common"`), each pair of occasions with its own
  destinations and origins.
- With different numbers the item parameters are estimated at each
  occasion by default; statuses the occasions share can be held equal
  with `invariant_statuses` or `constraints`. Holding every status equal
  is refused, since a status that exists at one occasion only has
  nothing to be equal to, as is `transition_invariance` other than
  `"none"`.
- The search adds one start built from a separate latent class (or
  profile) analysis of each occasion, its classes numbered so that the
  most alike across occasions share a number, beside the random starts.
- `compare_longitudinal(model = "lta")` compares such models:
  `k_range = list(c(5, 5, 5), c(5, 4, 5))` fits each and labels its row
  `"5-5-5"`, `"5-4-5"`, with the criteria,
  [`print()`](https://rdrr.io/r/base/print.html),
  [`plot()`](https://rdrr.io/r/graphics/plot.default.html) and
  [`report_methods()`](https://pdvalencia.github.io/mixtureEM/reference/report_methods.md)
  as for a sweep over K. When a row has different numbers at different
  occasions, every row frees the item parameters over time unless you
  pass `measurement_invariance`, so the rows differ in the counts alone.
- Two occasions give exactly what
  [`fit_joint_classes()`](https://pdvalencia.github.io/mixtureEM/reference/fit_joint_classes.md)
  gives, and the same number at every occasion exactly the scalar fit;
  no existing fit changes.
- Not yet: more than one latent class (or mover-stayer), a random
  intercept, `predictors_items`, `group`, `target_status`, `n_steps` 2
  and 3, `"by_origin"` transition effects, and `forbidden_transitions`
  beside transition covariates.

### Some statuses held equal over time, the others free: `invariant_statuses`

- New
  `fit_lta(measurement_invariance = "partial", invariant_statuses = )`:
  partial measurement invariance by status rather than by item. The
  statuses named keep the same item parameters at every occasion and the
  others are estimated at each occasion, so a status that means the same
  thing at every wave can sit beside one that changes (Johnson, 2021).
  With `invariant_items` the tie covers those items only; for continuous
  items `invariant_params = "means"` ties the means and leaves the
  variances free at each occasion. Binary, ordinal, nominal and
  continuous items, with missing data. The fit keeps the tied statuses’
  numbers, and `order_by_size` sorts the tied and the free statuses each
  among themselves.
- New `fit_lta(constraints = )` for ties the shortcut cannot write, such
  as a status held equal at the first two occasions only: label rows
  naming the occasion (`block`), the item and the status. Before, a
  `constraints` argument given to
  [`fit_lta()`](https://pdvalencia.github.io/mixtureEM/reference/fit_lta.md)
  was silently ignored.
- The printout says which statuses are tied, and the transition table
  adds that staying in a status means the same thing over time only for
  those: a free status can be renumbered at one occasion without
  changing the fit, so its diagonal cell is not a stability estimate.
- Naming every status gives exactly the model `"full"` (or `"partial"`
  on the same items) gave, and naming none the `"none"` model; every fit
  without `invariant_statuses` or `constraints` returns the numbers it
  returned before. Nominal items with a status tie finish by EM alone,
  without the Newton-type step that follows EM elsewhere.
- Not yet: a mixed measurement block.

### Some classes held equal over time, the others free: `invariant_classes`

- New
  `fit_rmlca(measurement_invariance = "partial", invariant_classes = )`,
  the same idea for the repeated-measures latent class model: the
  classes named keep the same item parameters at every occasion, the
  others are estimated at each occasion. `invariant_items`,
  `invariant_params = "means"` and `constraints =` (a class held equal
  at some occasions only) work as in
  [`fit_lta()`](https://pdvalencia.github.io/mixtureEM/reference/fit_lta.md).
  Binary, ordinal, nominal and continuous items, with missing data.
- These fits get standard errors
  ([`measurement_estimates()`](https://pdvalencia.github.io/mixtureEM/reference/measurement_estimates.md),
  plain and robust) like any other
  [`fit_rmlca()`](https://pdvalencia.github.io/mixtureEM/reference/fit_rmlca.md)
  model: the tied cells are folded onto one parameter each before
  anything is differentiated.
- Naming every class gives exactly the `"full"` model and naming none
  the `"none"` model; every fit without `invariant_classes` or
  `constraints` returns the numbers it returned before. The classes keep
  their numbers: `order_by_size` sorts the tied and the free classes
  each among themselves.
- [`blrt()`](https://pdvalencia.github.io/mixtureEM/reference/blrt.md)
  refuses such a fit: a tie names classes, so the model with one class
  fewer is not defined.

### Latent transition models with covariates are about twice as fast

- A
  [`fit_lta()`](https://pdvalencia.github.io/mixtureEM/reference/fit_lta.md)
  with `predictors_initial` or `predictors_transition` on a large sample
  spends less time on the same arithmetic. Each case’s initial-status
  and transition tables are now built once per pass as probabilities,
  where they used to be turned into logarithms and back; the standard
  errors reuse the tables for every step in an item parameter, which
  cannot move them, and deal their columns evenly over the workers; and
  `softmax_rows()` drops a row-maximum shift that its clamp already
  makes unnecessary. On 40,000 cases with one predictor a fit continued
  from `refine_from` went from about 8.3 s to 4.1 s on four cores, and
  from 13.3 s to 5.3 s on one. The log-likelihood and estimates are
  unchanged; the standard errors move by at most 3e-9.
- A fit continued from `refine_from` no longer runs the L-BFGS polish
  before the Newton-type finish: the finish takes the same start to the
  maximum on its own. Where the finish does not take the fit over, the
  polish runs after it as before. On the graded cases the estimates
  moved by at most 1.4e-8.

### One class against the rest: `target_class`

- New `fit_mixture(target_class = k)` with `predictors`: a binomial
  logistic regression of membership in class `k` against all the other
  classes combined (Collins and Lanza, 2010, sec. 6.12). The predictors
  move class `k`‘s odds and leave the other classes’ sizes relative to
  each other alone; in multinomial terms every other class’s slopes are
  fixed at 0 against a reference class that is not `k`, which saves
  `(K - 2)` slopes per predictor, so
  [`lr_test()`](https://pdvalencia.github.io/mixtureEM/reference/lr_test.md)
  against the ordinary multinomial fit tests the restriction. Name the
  class on a fit without predictors and pass that fit as `start_from`:
  the fit starts there and keeps its class numbering.
  [`summary()`](https://rdrr.io/r/base/summary.html) prints the fixed
  slopes as `(fixed)` and adds a “Class k vs the rest” line with the
  odds ratio and its interval;
  [`vcov()`](https://rdrr.io/r/stats/vcov.html) gives the fixed slopes
  zero variance, and the omnibus Wald test has one degree of freedom per
  predictor. In
  [`fit_mixture()`](https://pdvalencia.github.io/mixtureEM/reference/fit_mixture.md)
  it is a one-step fit (`n_steps = 1`, the default with `target_class`);
  not with `group`, `predictors_items` or `constraints`. Every fit
  without `target_class` returns exactly the numbers it returned before.
- `add_covariates(fit, predictors, target_class = k)` fits the same
  regression as a bias-adjusted three-step, on `fit`’s own class
  numbering, under either correction. ML holds the fixed slopes at 0
  through the final Newton steps and takes every standard error
  estimator (`"hessian"`, `"robust"`, `"corrected"`) over the free
  coefficients only; BCH reports its usual case-clustered sandwich on
  the same free set. `steps = 2` and multiple-group fits are refused for
  now. A three-step fit without `target_class` returns exactly the
  numbers it returned before.
- `fit_lta(target_status = k)` does the same for a latent transition
  model (Collins and Lanza, 2010, sec. 8.13): `predictors_initial` moves
  the odds of starting in status `k` against all the others, and
  `predictors_transition` the odds of moving into it, from each origin
  under `transition_effects = "by_origin"` or with one shift for every
  origin under `"common"`. The other statuses’ slopes are held at 0
  against the reference status, which is the last one, or the one before
  it when the last is the target (the model is the same either way).
  Intercepts and origin terms stay free. Name the status on a
  measurement-only fit and pass that fit as `refine_from` so its
  numbering holds.
  [`lta_covariate_summary()`](https://pdvalencia.github.io/mixtureEM/reference/lta_covariate_summary.md)
  prints the fixed slopes as `(fixed)` with a “Status k vs the rest”
  odds ratio line, [`vcov()`](https://rdrr.io/r/stats/vcov.html) gives
  them zero variance, and
  [`report_methods()`](https://pdvalencia.github.io/mixtureEM/reference/report_methods.md)
  says it. A test writes the two-occasion likelihood out by hand and
  checks that the fit is its constrained maximum, with the last status
  as the target. One-step fits only; `group`, mixtures (`n_classes > 1`,
  `mover_stayer`), random intercepts, `predictors_items`,
  `forbidden_transitions`, a per-covariate `transition_effects` and
  `transition_invariance = "slopes"` are refused. A fit without
  `target_status` returns exactly the numbers it returned before.
- The standard errors of a latent transition model fitted with
  `n_cores > 1` now run their score passes on the workers when the
  sample is large: with 40,000 cases and a covariate they took 8 s on
  one core and 3.3 s on four. The matrices are identical to the
  sequential ones.

### Scoring held-out data, and cross-validation

- New `holdout_fit(fit, newdata)` scores cases the model was not fitted
  to, at the fitted estimates: their summed log-likelihood and, for
  categorical and count items, the L2, X2, Cressie-Read and
  dissimilarity of their response-pattern table. This is Collins and
  Lanza’s (2010, sec. 4.3.4) cross-validation: fit on half A, judge the
  competing models on half B. Missing answers drop out of a case’s
  likelihood as in the fit; the pattern statistics then compare each
  group of cases with the items it answered. It covers what
  [`predict()`](https://rdrr.io/r/stats/predict.html) covers, latent
  transition models included. Scored on its own estimation sample, a fit
  returns its own log-likelihood.
- New `cross_validate(fit, folds = 5)` refits the same model on all but
  one fold, scores the left-out fold, and sums over the folds; a
  two-valued `folds` vector is the double cross-validation (A on B and B
  on A). It refits what `blrt(from_fit = )` can rebuild; multiple-group
  fits, one-step class predictors, direct effects on items, residual
  covariances or factors, weighted or survey fits and latent transition
  models are refused with the reason (split the data and use
  [`holdout_fit()`](https://pdvalencia.github.io/mixtureEM/reference/holdout_fit.md)).
- On complete data the pattern statistics are
  [`absolute_fit()`](https://pdvalencia.github.io/mixtureEM/reference/absolute_fit.md)’s
  formulas applied to the new cases, and a fit scored on its own sample
  returns its own [`logLik()`](https://rdrr.io/r/stats/logLik.html). Not
  covered: pattern statistics when class probabilities depend on a
  predictor or a group (the log-likelihood is still returned), and
  k-fold refits of latent transition models.

### A different seed now runs a different search

- Random start `i` was drawn from seed `random_state + i`, so
  `random_state = 1` and `random_state = 2` shared all but one of their
  starts: refitting with “another seed” to check a maximum repeated
  almost the same search. Each start’s seed now mixes `random_state` and
  `i` so that neighbouring seeds draw unrelated starts, and each start
  stays reproducible on its own. This applies to every model fitted with
  random starts
  ([`fit_mixture()`](https://pdvalencia.github.io/mixtureEM/reference/fit_mixture.md),
  [`fit_rmlca()`](https://pdvalencia.github.io/mixtureEM/reference/fit_rmlca.md),
  [`fit_lcga()`](https://pdvalencia.github.io/mixtureEM/reference/fit_lcga.md),
  [`fit_gmm()`](https://pdvalencia.github.io/mixtureEM/reference/fit_gmm.md),
  [`fit_lta()`](https://pdvalencia.github.io/mixtureEM/reference/fit_lta.md),
  [`fit_joint_classes()`](https://pdvalencia.github.io/mixtureEM/reference/fit_joint_classes.md)).
  **Fits made with a `random_state` now take a different, equally
  thorough path**: where the data have one clear maximum the results are
  the same; where several maxima compete, a fit can land on a different
  one of them, as it would have with another seed before. The bootstrap
  draws of
  [`blrt()`](https://pdvalencia.github.io/mixtureEM/reference/blrt.md)
  are seeded as before.

### `logLik()`, `AIC()` and `BIC()` work on every fit

- [`logLik()`](https://rdrr.io/r/stats/logLik.html) has methods for
  every fitted model, so
  [`stats::AIC()`](https://rdrr.io/r/stats/AIC.html),
  [`stats::BIC()`](https://rdrr.io/r/stats/AIC.html) and anything built
  on them give the numbers the printout reports (with sampling weights,
  [`BIC()`](https://rdrr.io/r/stats/AIC.html) uses the same effective
  sample size as the fit). Before, only
  [`link_models()`](https://pdvalencia.github.io/mixtureEM/reference/link_models.md)
  fits had one.
- [`coef()`](https://rdrr.io/r/stats/coef.html),
  [`vcov()`](https://rdrr.io/r/stats/vcov.html),
  [`confint()`](https://rdrr.io/r/stats/confint.html) and
  [`analytical_wald_test()`](https://pdvalencia.github.io/mixtureEM/reference/analytical_wald_test.md)
  on a fit without class predictors say there are no class-regression
  coefficients and name
  [`measurement_estimates()`](https://pdvalencia.github.io/mixtureEM/reference/measurement_estimates.md)
  (or
  [`growth_estimates()`](https://pdvalencia.github.io/mixtureEM/reference/growth_estimates.md)
  for a growth model), instead of “No covariate model.”

### Wald tests on item parameters, and the post-fit tools on more models

- [`wald_test()`](https://pdvalencia.github.io/mixtureEM/reference/wald_test.md)
  and
  [`derived_estimates()`](https://pdvalencia.github.io/mixtureEM/reference/derived_estimates.md)
  take any
  [`fit_mixture()`](https://pdvalencia.github.io/mixtureEM/reference/fit_mixture.md)
  model without class predictors and test its item parameters, the rows
  of
  [`measurement_estimates()`](https://pdvalencia.github.io/mixtureEM/reference/measurement_estimates.md):
  “is item y1’s mean the same in classes 1 and 2?” is
  `wald_test(fit, list(c("mean[y1, 1]", "mean[y1, 2]")))`, with the same
  `se` choices. A binary item’s probability can also be named on the
  logit scale (`"logit[y4, 1]"`) and a count’s rate on the log scale
  (`"log_rate[y2, 3]"`), the scale such tests are usually stated on; the
  statistic on the probability scale is a different number in a finite
  sample. Before, both functions refused any fit without class
  predictors.
- [`class_sizes()`](https://pdvalencia.github.io/mixtureEM/reference/class_sizes.md)
  works on
  [`fit_lta()`](https://pdvalencia.github.io/mixtureEM/reference/fit_lta.md)
  models (each status’s share, expected and modal count at each
  occasion) and on
  [`fit_joint_classes()`](https://pdvalencia.github.io/mixtureEM/reference/fit_joint_classes.md)
  models (each variable’s classes).
- [`vcov()`](https://rdrr.io/r/stats/vcov.html) and
  [`confint()`](https://rdrr.io/r/stats/confint.html) work on
  [`fit_lta()`](https://pdvalencia.github.io/mixtureEM/reference/fit_lta.md)
  models with covariates (the coefficients
  [`lta_covariate_summary()`](https://pdvalencia.github.io/mixtureEM/reference/lta_covariate_summary.md)
  prints, with its standard errors) and on
  [`fit_joint_classes()`](https://pdvalencia.github.io/mixtureEM/reference/fit_joint_classes.md)
  models (the rows of
  [`joint_coefficients()`](https://pdvalencia.github.io/mixtureEM/reference/joint_coefficients.md));
  [`wald_test()`](https://pdvalencia.github.io/mixtureEM/reference/wald_test.md)
  takes the former under the same labels.
- `blrt(from_fit = )` takes a latent class or profile model from
  [`fit_mixture()`](https://pdvalencia.github.io/mixtureEM/reference/fit_mixture.md)
  or
  [`fit_rmlca()`](https://pdvalencia.github.io/mixtureEM/reference/fit_rmlca.md),
  not only growth models: the item types, the variance setting and the
  prior strengths are read off the fit, so the specification no longer
  has to be typed a second time. `blrt(fits = list(small, large))` reads
  it off the fits the same way when neither `indicators` nor
  `measurement` is given.
- [`vlmr_test()`](https://pdvalencia.github.io/mixtureEM/reference/vlmr_test.md)
  given one fit says it compares two, instead of failing on a missing
  argument.

### Smaller fixes

- [`fit_lta()`](https://pdvalencia.github.io/mixtureEM/reference/fit_lta.md)
  refuses an argument it does not take, naming it and the nearest
  argument it does take (`n_statues` -\> `n_statuses`). It used to drop
  such an argument without a word and fit the model without it.
- A latent transition model with ordinal items estimated at each
  occasion (`measurement_invariance = "none"`, or the free statuses
  under `"partial"`) centres the prior on each item’s thresholds on that
  occasion’s own category shares, as EM always did; the reported
  log-prior, the restart ranking and the Newton-type finish used the
  shares pooled over every occasion. Under the default priors an
  estimate can move in the fourth decimal and the log-likelihood by
  about 1e-4; with `bayes_constants = list(categorical = 0)`, invariant
  items, or the random-intercept model nothing changes.
- [`fit_joint_classes()`](https://pdvalencia.github.io/mixtureEM/reference/fit_joint_classes.md)
  with continuous indicators and different numbers of classes in `x` and
  `y` prices the variance prior over each variable’s real classes in the
  reported log-prior, the restart ranking and the Newton-type finish, as
  EM already did. Under the default priors the log-likelihood can move
  by about 1e-4; plain ML is unchanged.
- A zero-inflated count model (`measurement = "zip"`) reports its items
  under their own names in
  [`measurement_estimates()`](https://pdvalencia.github.io/mixtureEM/reference/measurement_estimates.md)
  and the tables built on it; they were labelled `Count_1`, `Count_2`, …
  No estimate changes.
- [`fit_joint_classes()`](https://pdvalencia.github.io/mixtureEM/reference/fit_joint_classes.md)
  refuses an argument
  [`fit_lta()`](https://pdvalencia.github.io/mixtureEM/reference/fit_lta.md)
  does not take, instead of ignoring it. The names from before the x/y
  renaming (`n_ca`, `predictors_ca`, …) used to run a different model
  without a word; they now say which name to use. `group =` is refused
  with the advice to enter the grouping variable as a predictor (it used
  to fail inside the fit).
- `max_iter = 0` (scoring a donor’s estimates through `refine_from`) no
  longer warns that EM did not converge, a warning that advised
  refitting with `max_iter = 0`.
- [`lr_test()`](https://pdvalencia.github.io/mixtureEM/reference/lr_test.md)’s
  two warnings (a negative statistic; a fit with a collapsed variance)
  are shorter; the explanation moved to
  [`?lr_test`](https://pdvalencia.github.io/mixtureEM/reference/lr_test.md).
- The categorical ML step 3 with a covariate is about 5% faster: the
  outcome model’s curvature reuses the probabilities its last Newton
  step already computed. **Nothing changes numerically** (every
  estimate, standard error and log-likelihood is the same to the last
  digit).

### The ML step 3 of a categorical outcome is many times faster

- `add_outcome(..., correction = "ML")` with a categorical outcome takes
  its standard errors from the exact scores and curvature of the step-3
  likelihood instead of differencing that likelihood over every pair of
  parameters, and the finishing step takes Newton steps on that
  curvature from the point the step-3 EM hands it, instead of waiting
  for EM to creep to its tolerance. Without covariates, under modal
  assignment, the cases sharing an assigned class and an outcome
  category are fitted as one weighted record. On 20,000 cases a
  three-category outcome now takes 0.03 s (was 2.0 s), 0.4-0.5 s with a
  covariate (was 2.6-3.3 s), 0.2 s under proportional assignment (was
  2.8 s); the categorical BCH step 3 is about twice as fast. **Nothing a
  user sees changes**: estimates agree with the previous version to 1e-8
  and standard errors to 1e-6 (the old differences’ own error), except a
  coefficient with no finite estimate (a category no member of a small
  class gives), which still stops wherever the likelihood’s climb ends.

### The bootstrap test spends its draws where they decide something

- [`blrt()`](https://pdvalencia.github.io/mixtureEM/reference/blrt.md)
  stops drawing once the test can no longer reach p \< .05: when 5 of
  its 100 draws (in general, 5% of `n_reps`) reach the observed
  statistic, and reports the p-value of the draws it ran (Besag &
  Clifford, 1991). The conclusion is always the one all `n_reps` draws
  would give, and a significant p-value is unchanged; a non-significant
  pair, typically one past the number of classes the data support, costs
  a fraction of what it did. `sequential = FALSE` (or
  `blrt_control = list(sequential = FALSE)` in a sweep) runs every draw.
- Both fits of every replicate are now taken to their maximum, and the
  larger one also starts from the observed larger model’s estimates.
  Under the null the extra class barely moves the likelihood, and EM
  stopped at its tolerance could land a few hundredths below zero; such
  draws were reported as a failed search when they were not one.
  **Bootstrap p-values change by Monte Carlo error.**
- The negative-draw warning is gone. In its place, before a significant
  result is returned, the few draws that would have to cross the
  observed statistic to undo it (5 at 100 draws), nearest it first, are
  searched again with four times the restarts. The p-value counts any
  that cross, and only then does a warning ask for a larger
  `n_init_boot`, naming the value in use (the old one said 50 whatever
  was set).
- A sweep’s top-level `n_init_boot`
  (`compare_mixtures(..., blrt = TRUE, n_init_boot = 50)`) reaches the
  bootstrap. It used to be dropped, and the draws ran on the default 10.
- The EM step of a binary latent class model is about 2.3 times faster,
  and so is
  [`blrt()`](https://pdvalencia.github.io/mixtureEM/reference/blrt.md)
  on binary items, where nearly all the time is spent refitting the
  larger model to each draw (on simulated sets of 300 to 30,000 cases,
  with and without missing responses, 1.8 to 2.4 times per pair). The
  M-step, the item likelihood and the polishing objective now do their
  arithmetic directly instead of through
  [`sweep()`](https://rdrr.io/r/base/sweep.html),
  [`pmax()`](https://rdrr.io/r/base/Extremes.html) and
  [`pmin()`](https://rdrr.io/r/base/Extremes.html). **Nothing changes
  numerically**: every estimate, log-likelihood, standard error and
  bootstrap draw is the same to the last digit.
- A fit with the priors switched off in the documented form
  (`bayes_constants = list(categorical = 0, latent = 0, variances = 0)`)
  no longer evaluates an exact zero prior on every EM iteration. The
  check asked for all four constants to be zero, including `poisson` on
  a model with no counts. Same results, less work.
- `blrt(..., n_init_boot = b, n_cores = 4)` with `b` a variable of the
  calling script failed on every draw: the worker processes were asked
  to look `b` up and could not. The arguments are now evaluated before
  the draws are sent out.

### Small corrections

- The random starts of
  [`fit_lcga()`](https://pdvalencia.github.io/mixtureEM/reference/fit_lcga.md)
  (binary and count outcomes) and of `fit_gmm(family = "binomial")` now
  perturb every shape of the starting trajectory (level, slope,
  curvature) by one unit on the link scale. The old perturbation was
  drawn per occasion and then smoothed onto the trajectory, which shrank
  the slope’s share of it to about a third of a unit on five occasions,
  so a small class that starts high and falls quickly was out of reach
  of every start. On a simulated 1,500-case count trajectory model with
  a 0.5% class of that shape, none of 50 starts found it before; about
  one in five does now, and the reported maximum is 1.5 log-likelihood
  units higher. The number of starts is unchanged. **Fits whose search
  had missed such a class change**; on 17 other stress sets every
  estimate is the same to six decimals. Because the starts differ, a
  seeded fit can report a different number of replicated starts.
- [`link_models()`](https://pdvalencia.github.io/mixtureEM/reference/link_models.md)
  standard errors now include the uncertainty of each linked model’s own
  estimates (Bakk, Oberski & Vermunt, 2014), through its
  classification-error table, by default (`se = "corrected"`). They used
  to treat those tables as known, which is too narrow when the classes
  are poorly separated: on a 500-case example one standard error goes
  from 0.26 to 0.65. `se = "hessian"` gives the old ones. **Standard
  errors of
  [`link_models()`](https://pdvalencia.github.io/mixtureEM/reference/link_models.md)
  change**; estimates do not.
- `outcome_contrasts(effect_size = TRUE)` now works for a continuous
  outcome fitted in one step 3 with class predictors
  (`add_outcome(predictors = )`), which used to stop. Each case has its
  own class probabilities there, so the class sizes in LTB-omega are
  their average over the cases analysed, and the standard errors come
  from the joint model’s covariance, of the `se` it was fitted with.
  Cohen’s d is the same formula as before. No existing number changes.
- [`fit_joint_classes()`](https://pdvalencia.github.io/mixtureEM/reference/fit_joint_classes.md)
  with paired items of different category counts (a binary item beside a
  three-category one, which the fit lays out with each variable’s items
  at their own occasion) now applies the default prior to each item
  once, spread over its own variable’s classes. It applied it twice, and
  over the padded classes of the variable with fewer classes, so the
  prior was about twice as strong as intended. **Estimates under the
  default priors change slightly** (the log-likelihood by about 0.02 on
  a 2,000-case example). Fits with zero priors, with items of equal
  category counts, or with item covariates (`predictors_items`) are
  unchanged.
- `fit_joint_classes(association = "none", n_steps = 2)` with covariates
  on `x` only (`predictors_x`, no `predictors_y`) now reports standard
  errors. It returned none: the `y` side is a single prevalence vector,
  which the two-step variance could not read. They are the two-step
  pseudo-maximum- likelihood standard errors every other two-step joint
  fit reports, with step 1’s uncertainty included. No estimate changes.
- [`summary()`](https://rdrr.io/r/base/summary.html) of a categorical
  outcome with no covariate now tests whether the classes’ outcome
  probabilities are equal on the probability scale (delta method from
  the same covariance), instead of on the log-odds scale. The hypothesis
  is the same; the Wald statistic is not invariant to the scale, so
  **the printed omnibus statistic and p-value change**. The log-odds
  form is kept in `$outcome$omnibus_logit`.
- **Standard errors of a categorical outcome with three or more
  categories were read from the wrong cells** of their covariance matrix
  under `add_outcome(correction = "ML")` and under the two-step
  (`add_outcome(steps = 2)`): the matrix was stored column by column and
  read row by row. A binary outcome without covariates was unaffected
  (the two orders coincide); a three-category outcome’s printed standard
  errors, odds-ratio intervals, omnibus test and
  [`outcome_contrasts()`](https://pdvalencia.github.io/mixtureEM/reference/outcome_contrasts.md)
  change. The one-step fit, BCH and the joint (`predictors =`) step 3
  were already right.
- The two-step (`steps = 2`) now gives an outcome **with covariates**
  its two-step standard errors, step 1’s uncertainty included, as it
  already did for an outcome without them. Continuous outcomes (common
  or class-specific slopes, equal or class-specific variances) and
  categorical ones (common or class-specific slopes) all keep their
  estimates; their standard errors, which were the M-step’s, grow.
- The ML step 3 of a lone outcome (`add_outcome(correction = "ML")`) is
  now finished to the maximum. Its EM stopped on a relative change of
  1e-10 in the log-likelihood, 1e-5 to 1e-4 short in the estimates, and
  on a very small class it could crawl a flat stretch and stop several
  hundredths short; it now runs on an absolute rule and a Newton-type
  finish completes it. **Estimates and standard errors of ML step-3
  outcomes move**, almost always in the fifth decimal.
- A fit whose final polish held a parameter at its safety bound now
  reports `converged = FALSE` when the likelihood would rise by moving
  that parameter back inside: the bound was not where the maximum is. A
  parameter genuinely at a boundary (a response probability of 0 or 1
  the data push toward) still counts as converged. Only the flag and its
  warning can change; no estimate does.
- `blrt(from_fit = )` now refits the bootstrap’s models with the fitted
  model’s own prior strengths (`bayes_constants`), so a model fitted by
  plain maximum likelihood is bootstrapped as one. Before, the refits
  fell back to the default priors unless the constants were passed
  again, which moved the observed statistic. **The BLRT of a growth
  model fitted with non-default priors changes**; a constant passed to
  [`blrt()`](https://pdvalencia.github.io/mixtureEM/reference/blrt.md)
  explicitly still wins.
- Wide longitudinal data whose columns name the occasion before the item
  (`t1_i1 t1_i2 t1_i3 t2_i1 ...`) are read as items `i1, i2, i3`.
  Before, only the first item lost its marker, so the items were named
  `t1, t1_i2, t1_i3` and `predictors_items` could not name them. The
  marker is stripped only when every item carries it and the second
  occasion’s names agree.
- [`outcome_contrasts()`](https://pdvalencia.github.io/mixtureEM/reference/outcome_contrasts.md)
  on a two-step fit names its covariance as the two-step
  pseudo-maximum-likelihood one rather than a sandwich. The numbers are
  unchanged.

### One LCGA, two doors; `family` is required

LCGA is a growth mixture model with no within-class variation in the
growth factors, and the two functions now say so with one answer.
`fit_lcga(family = "gaussian")` returns the fit of
`fit_gmm(random_effects = "none")`: one curve per class, with one
residual variance per occasion shared by the classes, the latent class
growth model applied work fits. Before, it fitted one residual variance
per class, constant over occasions, so **its numbers change**; that
model is still available as
`fit_gmm(random_effects = "none", residual = "constant", residual_equal = FALSE)`
(also through `fit_lcga(family = "gaussian", ...)`, which passes those
arguments on). The returned object is a GMM fit (class `"gmm"`), so
[`print()`](https://rdrr.io/r/base/print.html),
[`plot()`](https://rdrr.io/r/graphics/plot.default.html),
[`summary()`](https://rdrr.io/r/base/summary.html) and
[`growth_estimates()`](https://pdvalencia.github.io/mixtureEM/reference/growth_estimates.md)
show it as one. Symmetrically,
`fit_gmm(family = "binomial", random_effects = "none")` no longer
refuses and returns `fit_lcga(family = "binomial")`’s fit.
`lcga_model(family = "gaussian")` now stops with a pointer to
[`fit_gmm()`](https://pdvalencia.github.io/mixtureEM/reference/fit_gmm.md).

**`family` has no default** in
[`fit_lcga()`](https://pdvalencia.github.io/mixtureEM/reference/fit_lcga.md)
or
[`fit_gmm()`](https://pdvalencia.github.io/mixtureEM/reference/fit_gmm.md),
which used to assume different outcome types (`"binomial"` and
`"gaussian"`). A call without it stops and lists the choices, and so
does `compare_longitudinal(model = "lcga")` or `model = "gmm"`. Code
that relied on the default needs `family = "binomial"` in
[`fit_lcga()`](https://pdvalencia.github.io/mixtureEM/reference/fit_lcga.md)
and `family = "gaussian"` in
[`fit_gmm()`](https://pdvalencia.github.io/mixtureEM/reference/fit_gmm.md)
to keep its results.

### Outcome covariates are named in `summary()`

The slope tables of a distal outcome’s covariates printed them as `Z1`,
`Z2`, … in three of four cases: a continuous outcome with pooled slopes,
and a categorical outcome with pooled or class-specific slopes, alone or
in a joint model with class predictors. They now carry the covariates’
names (`age`, `sex`), in the printout and in the `term` column
[`summary()`](https://rdrr.io/r/base/summary.html) returns. Labels only;
no estimate changes.

### Printouts say how many cases each step used

[`print()`](https://rdrr.io/r/base/print.html) of every fit now has an
`Observations` line: the number of cases analysed, and how many of them
were kept with a missing value and handled by full-information maximum
likelihood (`600 (40 incomplete, FIML)`), or `complete`. The cases
removed for having no observed indicator get a short line of their own.
A stepwise fit adds one line for the structural step:
`Step 3 n : 540 of 600 (60 listwise)` for a class-membership regression
that left out cases missing a predictor, `510 of 600 (90 no outcome)`
under BCH, `600 (90 no outcome, kept)` under the ML step 3, which keeps
those cases for the class sizes, and one line per block of a joint
model. The same counts come from
[`add_covariates()`](https://pdvalencia.github.io/mixtureEM/reference/add_covariates.md),
[`add_outcome()`](https://pdvalencia.github.io/mixtureEM/reference/add_outcome.md),
[`fit_mixture()`](https://pdvalencia.github.io/mixtureEM/reference/fit_mixture.md),
the two-step method and `fit_lta(n_steps = 2 or 3)`; a one-step fit’s
line counts its own listwise deletions. The ML step 3’s re-estimated
class sizes print beside step 1’s, and the size table of a stepwise fit
says it is step 1’s. [`summary()`](https://rdrr.io/r/base/summary.html)
repeats the lines, and
[`report_methods()`](https://pdvalencia.github.io/mixtureEM/reference/report_methods.md)
writes them as a sentence. What each word means is on the new help page
[`?missing_data`](https://pdvalencia.github.io/mixtureEM/reference/missing_data.md).
The counts are stored on the fit (`missing_data$n_incomplete`,
`step3_counts`). No estimate, standard error or p-value changes.

### The bootstrap likelihood-ratio test as a column of the enumeration table

[`compare_mixtures()`](https://pdvalencia.github.io/mixtureEM/reference/compare_mixtures.md)
and
[`compare_longitudinal()`](https://pdvalencia.github.io/mixtureEM/reference/compare_longitudinal.md)
take `blrt = TRUE` (with `blrt_reps = 100` and
`blrt_control = list(n_init_boot, random_state)`) and add a `BLRT_p`
column: row K holds the bootstrap test of K - 1 against K classes. Each
pair is bootstrapped by `blrt(fits = )` on the sweep’s own two fits,
never refitted, so the observed statistic is always twice the gap in the
`LL` column, and the pair ending at K is drawn from seed
`random_state + K`, so one row can be reproduced on its own. The cost is
announced before the first draw and the time left is shown as pairs
finish; an interrupt keeps the finished pairs. A p-value no draw reached
prints as `< 1/B` (`< 0.010` at 100 draws) rather than as a number the
test did not measure, and a footer gives the number of draws. Pairs the
bootstrap does not cover (latent transition and repeated-measures
models, fits with class predictors, constraint tables, a copied or empty
class) come back `NA` with one warning naming them, before any draw.
`blrt(x)` adds the column to a comparison already in hand (`k =` for
some pairs only), with the same result as the argument. Off by default;
no other number changes.

### The VLMR and BF columns sit on the larger model’s row

In the tables of
[`compare_mixtures()`](https://pdvalencia.github.io/mixtureEM/reference/compare_mixtures.md)
and
[`compare_longitudinal()`](https://pdvalencia.github.io/mixtureEM/reference/compare_longitudinal.md),
the VLMR columns (`VLMR_LR`, `VLMR_p`, `VLMR_p_robust`) and `BF` now
follow the row rule enumeration tables are read by: row K holds the
comparison of K - 1 against K classes, and the first row is `NA`.
Before, row K held K against K + 1 and the last row was `NA`, which read
as misaligned. The VLMR statistics and p-values are unchanged and have
moved down one row; `$vlmr` is named by the row’s K (`$vlmr$K3` is 2
against 3). `BF` is now the Bayes factor of the row’s model against the
one before it, so a value above 1 favours the row’s own model: each new
value is the reciprocal of the old one on the row above. Code that
indexes these columns by row needs to shift by one.

### A fit holding a copied or an empty class is flagged

A K-class fit can stop where two of its classes are copies of each other
(no case is more likely under one than the other) or where one class
holds no cases. Either way it is the (K-1)-class model written out with
one class too many: its log-likelihood equals the (K-1)-class fit’s, and
it was previously reported as an ordinary solution. Every fitting
function now warns when it returns one (“Classes 2 and 3 are copies of
each other …”, or “Class 3 holds less than one case’s worth of the
sample …”), in place of the unreplicated-maximum warning, which says
nothing useful about such a fit.
[`compare_mixtures()`](https://pdvalencia.github.io/mixtureEM/reference/compare_mixtures.md)
and
[`compare_longitudinal()`](https://pdvalencia.github.io/mixtureEM/reference/compare_longitudinal.md)
add a `NoGain` column and print `!` after the log-likelihood of a row
that holds one, or whose log-likelihood is less than 0.01 above the row
with one class fewer, with one warning naming the model.
[`lr_test()`](https://pdvalencia.github.io/mixtureEM/reference/lr_test.md),
[`vlmr_test()`](https://pdvalencia.github.io/mixtureEM/reference/vlmr_test.md)
and `blrt(fits = )` warn when the larger fit holds one, since the
statistic is then zero by construction.
[`?duplicate_classes`](https://pdvalencia.github.io/mixtureEM/reference/duplicate_classes.md)
explains what such a fit is and what to do (more starts). Under the
default priors a copy is not stable, so the warning is mostly met with
the priors turned off.

No estimate, standard error or criterion changes.

### Residual variances may be estimated below zero in growth and factor mixtures

In a Gaussian
[`fit_gmm()`](https://pdvalencia.github.io/mixtureEM/reference/fit_gmm.md)
(with or without `second_order`, with or without `residual_covariances`)
a residual variance is no longer held above zero. The likelihood needs
only each class’s covariance of the outcomes to be positive definite,
and when an outcome is measured with almost no error beyond what the
growth model explains, its maximum can put that residual variance a
little below zero (a Heywood case). Such a fit is now estimated where
its maximum is, with every class’s covariance kept positive definite,
the parameter counted as usual, and a warning naming the column, its
value and two remedies: fix it at zero (a `constraints` row with
`value = 0`, which a second-order model now accepts) or hold it equal to
the same outcome’s residual variance at other occasions (rows sharing a
`label`). This is the rule the package already applied to growth-factor
covariances.

What moves: only fits whose residual variance sat at, or crawled
towards, zero. A residual variance that stays above 1% of its column’s
variance switches nothing, and those fits are unchanged to the last
digit. Fits that stopped at the zero floor now reach the higher maximum
on the other side, usually a fraction of a log-likelihood unit above (up
to about two units in simulations with class-specific growth-factor
variances), with the same classes, class sizes and trajectories; and
they get there faster, since EM no longer crawls along the floor. The
“residual variance at the estimation floor” note is no longer printed
for these fits.

Factor mixture models (`fit_mixture(factors = )`) follow the same rule:
an item whose residual variance’s maximum is below zero is estimated
there, with each class’s covariance of the items kept positive definite,
the same warning (its second remedy holds the item’s residual variance
equal to a similar item’s), and standard errors at the negative value. A
`constraints` row may now fix an item’s residual variance at zero.
Simulated mixture CFAs with an item measured without error stopped up to
about two log-likelihood units short before; a factor mixture whose
residual variances stay away from zero is unchanged to the last digit.
Latent profile models, counts and binary outcomes keep their variances
positive, as before.

### Second-order growth mixtures no longer report a collapsed class when an admissible one exists

With class-specific growth-factor variances (`psi = "variances"` or
`"free"`), a class of a second-order growth mixture can close onto a
pile of tied scores (a scale’s floor) and score better than any
meaningful solution. The search already set such starts aside, but its
first short pass ranks them first, so on data with a large floor pile
every start it went on with, and the replacements it drew once, could
all be spikes: the fit then reported a collapsed class with a warning
while an admissible maximum sat further down the list of starts. The
search now keeps drawing from that list until enough admissible starts
have converged (a fifth of `n_init`, at least four), within the `n_init`
starts already drawn; collapsing starts are stopped within a few dozen
iterations, so the extra starts cost little. Because a class can also
close slowly, a best start that is still climbing when its search ends
(neither EM nor the final Newton-type steps converged, and the largest
gradient component is above 1) is not reported: every start EM left
unconverged is run on with plain EM, in parallel, until it converges or
collapses, and the starts are ranked again. A collapsing start is set
aside; one that settles competes where it settled. A maximum on a flat
ridge, which ends with a gradient of hundredths, is reported as before.
On 90% subsamples of the chapter 9 data the search had reported such a
slowly closing class, about 50 log-likelihood units above any admissible
maximum; it now reports a converged admissible one (-2037.990, reached
by 7 starts, on one of them).

What moves: only second-order fits with class-specific growth variances
in which some start collapsed. On Wickrama et al.’s (2022) chapter 9
curve of factors with class-specific variances and the last occasion’s
anxiety residual fixed at zero, the fit goes from a collapsed class
(-2111.87, every start set aside) to the admissible maximum, -2260.146,
reached by 18 starts; with that residual free, three classes reach
-2277.457 and four -2209.393, where every start had collapsed before.
Fits where no start collapsed are unchanged to the last digit.

### A factor of curves without each outcome’s own growth-factor covariance

On `fit_gmm(second_order = "factor_of_curves")`, `constraints` now takes
rows with `parameter = "factor_covariance"`, an outcome as `item` and
`value = 0`: that outcome’s own intercept and slope then covary only
through the shared growth factors. This is the factor-of-curves model as
it is usually written without a pairwise covariance among each outcome’s
growth factors (Wickrama et al., 2022, ch. 9, exercise 2), three
parameters fewer for three outcomes. `"variance"` rows (a column’s
residual variance) are accepted on a factor of curves too. Fits without
such rows are unchanged.

### Short variance warnings, explained in `?variance_warnings`

The warnings growth and factor mixture fits give about variances (a
class collapsed onto tied scores, a residual variance below zero, a
growth-factor or residual covariance outside its range) now say what
happened and what to paste in a few hundred characters, and point to the
new help page
[`?variance_warnings`](https://pdvalencia.github.io/mixtureEM/reference/variance_warnings.md)
for the explanation. The collapsed-class warning used to run past R’s
1000-character limit on condition messages, so the console cut off its
last remedy. Long lists of findings show their first entries and say how
many more there are and where the full list is kept. No estimate
changes.

### Second-order growth mixtures: `fit_gmm(second_order = )`

When several outcomes are measured at the same occasions,
[`fit_gmm()`](https://pdvalencia.github.io/mixtureEM/reference/fit_gmm.md)
can now describe their growth one level up.
`second_order = "curve_of_factors"` measures a factor at each occasion
by the outcomes (the first outcome sets its scale, with loading 1 and
intercept 0; every other outcome’s loading and intercept are the same at
every occasion, the invariance that makes the occasion factors
comparable over time) and lets the classes differ in the growth of those
factors. `second_order = "factor_of_curves"` gives each outcome its own
growth curve and lets the classes differ in growth factors the outcomes
share: each outcome’s intercept and slope load on the shared intercept
and slope with one loading per outcome (1 for the first), with their own
intercepts and residual covariances. `psi` (`"equal"`, `"variances"`,
`"free"`) says how the shared growth factors’ covariance is held across
classes, `random_effects = "none"` gives the latent class growth
version, and `residual_covariances` frees residual covariances between
the data’s columns, as for several outcomes without `second_order`.

The class’s distribution stays multivariate normal in closed form, so
missing outcomes are handled by full-information maximum likelihood.
[`print()`](https://rdrr.io/r/base/print.html),
[`measurement_summary()`](https://pdvalencia.github.io/mixtureEM/reference/measurement_summary.md)
and
[`growth_estimates()`](https://pdvalencia.github.io/mixtureEM/reference/growth_estimates.md)
report the loadings, intercepts, shared growth factor means and
(co)variances, the first-order factors’ residual (co)variances and the
residual variances and covariances; the standard errors come from the
observed information in closed form, one pass over the data. A
covariance matrix estimated outside the positive semi-definite cone is
reported with a warning that names it.

The search runs every start for 20 iterations, takes the best fifth on,
and finishes the leaders by Newton steps on the exact curvature. These
models have many local maxima, so the printed replication count matters:
when the best solution was found once, refit with more starts.

Half the starts, at random, place the class growth means at the pooled
mean plus a uniform draw within two standard deviations of the cases’
growth factors; the other half seed each class on one case’s growth
factors, as before. A case drawn at random comes mostly from the largest
class, so a small class whose growth lies in a tail was rarely seeded
and its maximum rarely reached: on Wickrama et al.’s chapter 9
factor-of-curves data the three-class model with a shared growth
covariance stopped at -2388.831 even from 500 starts, and now reaches
-2370.079 from 100; the four-class model reaches -2325.952 (previously
-2370.079). Where the exact curvature at the point a start reaches is
not negative definite (a saddle, such as two classes that have become
nearly alike), the finish now takes the modified Newton step instead of
discarding the curvature and rebuilding it at every iteration, which had
cost up to ten minutes per start for no gain; at most 50 curvatures are
built per finish. Fits whose answer did not change are also faster.

With `psi = "variances"` or `"free"` a class’s growth-factor variances
are its own and may fall below zero, so the class can cancel the shared
variances at one outcome and occasion and close onto the cases tied
there, typically a scale’s floor. The likelihood has no maximum in that
direction. Such a start is set aside like any other collapsed class:
when more than 90% of a class sits on one value of one column, and also
when a start runs out of iterations unconverged with a class whose
spread in some direction is below 1% of the data’s (EM approaches the
pile slowly). The two-stage search ranks starts already collapsed after
the first stage last and replaces each finalist set aside with the next
start in line, once. When every start collapses, the fit warns, names
the class and the column, and suggests `psi = "equal"` or fewer classes;
previously it returned the collapsed start with a warning that called it
a valid maximum. On Wickrama et al.’s chapter 9 factor-of-curves data
the four-class model with class-specific variances now reaches the
admissible maximum (-2152.200) instead of a collapsed class scoring 393
units higher, and the three-class model reports that every start
collapsed. This applies to the factor mixture and residual-covariance
profile searches too, which share the two-stage search; their results do
not change unless a finalist collapses.

Class predictors and distal outcomes work on a second-order fit as on
any growth mixture: `predictors` with `n_steps = 1` estimates `c ON x`
with the growth model in one step, and
[`add_covariates()`](https://pdvalencia.github.io/mixtureEM/reference/add_covariates.md)
and
[`add_outcome()`](https://pdvalencia.github.io/mixtureEM/reference/add_outcome.md)
(ML or BCH, continuous or categorical) fit them in three steps from the
fitted model. The corrected standard errors’ step-1 term now uses the
model’s exact curvature and scores rather than differencing the whole
likelihood, which on 900 cases with missing outcomes took 21 of a
covariate step three’s 22 seconds and on 20,000 cases 24 of 28; the two
agree to the differences’ own error (4e-4 relative on the step-1
standard errors), so no reported number moves.

A curve of factors now takes `constraints`: a data frame with one row
per cell (one outcome at one occasion), naming its `intercept`, its
`loading` or its residual `variance`, and either a `value` that fixes it
or a `label`. A labelled cell leaves its default group, its outcome’s
single intercept or loading or its column’s own variance, and joins the
cells sharing the label. One row frees a single occasion’s intercept
(partial invariance, as Wickrama et al. do for the first occasion of one
outcome in chapter 9); three rows with one label hold three residual
variances equal, as in their modified model. The rows name no class,
since these parameters are shared by every class, and a regrouped
intercept or loading is then reported at every occasion with a header
that names the cells. A fit without `constraints` is unchanged.

Two fixes on second-order fits. `refine_from`, and the warm starts
behind the class-proportion bootstrap, copied a fitted second-order
model’s parameters but not the loadings it keeps in its design, so the
continued fit’s first E-step read the fresh start’s loadings beside the
donor’s other values; the copy now rebuilds them. And the Newton finish
stopped with an error where the closed-form curvature had no answer at a
point (a class whose covariance of some observed pattern was not
positive definite); it now differences the scores and the curvature
there instead. A continued second-order fit can therefore end at a
different maximum than before, the donor’s own rather than a neighbour
reached from the mismatched start; fresh fits are unchanged, and the
second fix touches only fits that used to stop with the error.

### Factor mixture models: `fit_mixture(factors = )`

[`fit_mixture()`](https://pdvalencia.github.io/mixtureEM/reference/fit_mixture.md)
can now fit a factor mixture model (mixture confirmatory factor
analysis) on continuous indicators. `factors` names the indicators of
each factor, as in
`factors = list(F1 = c("y1", "y2", "y3"), F2 = c("y4", "y5", "y6"))`;
within each class the indicators then follow a confirmatory factor model
with correlated factors, so the classes no longer have to account for
the items’ covariation on their own. Each indicator loads on one factor,
the first indicator of each factor loads 1, and the loadings are held
equal across classes. `intercepts_equal = TRUE` (the default) holds the
item intercepts equal too, so the classes differ in their factor means,
Class 1 being the reference at zero; `FALSE` gives each class its own
intercepts with every factor mean at zero. `factor_variances_equal` says
whether the factor variances and covariances are shared by the classes,
and `variances_equal` whether the residual variances are. With one class
the model is maximum-likelihood factor analysis, and it reproduces
[`stats::factanal()`](https://rdrr.io/r/stats/factanal.html)’s
likelihood. Missing items are handled by full-information maximum
likelihood.

The covariance prior of the residual-covariance model applies to each
class’s implied covariance matrix;
`bayes_constants = list(variances = 0, latent = 0)` gives plain maximum
likelihood. [`print()`](https://rdrr.io/r/base/print.html) and
[`measurement_summary()`](https://pdvalencia.github.io/mixtureEM/reference/measurement_summary.md)
always state what was held equal or fixed, and
[`report_methods()`](https://pdvalencia.github.io/mixtureEM/reference/report_methods.md)
writes it into the methods paragraph, since that is the detail published
factor mixtures most often leave out.
[`measurement_estimates()`](https://pdvalencia.github.io/mixtureEM/reference/measurement_estimates.md)
reports the loadings, intercepts, factor means, factor variances and
covariances and residual variances with standard errors, from the
observed information, whose scores agree with numerical derivatives of
the likelihood.

The search runs every start for 20 iterations and only the best fifth to
convergence, then takes the leaders to the maximum by Newton-type steps.
The likelihood of a factor mixture has many local maxima, so the printed
replication count matters: when the best solution was found once, refit
with more starts.

**Groups or a continuum? The enumeration with a factor inside the
classes.**
[`compare_mixtures()`](https://pdvalencia.github.io/mixtureEM/reference/compare_mixtures.md)
takes `factors` (and `intercepts_equal`, `factor_variances_equal`)
through `...` and sweeps factor mixtures over the number of classes; its
one-class row is the ordinary factor model, and the VLMR test compares
each number of classes with the next as it does for any other sweep.
With `covariance_types` as well, the factor mixture joins the profile
types as one more within-class structure: the summary sets each profile
type’s best model beside the factor model (a continuum, no classes) and
the factor mixture’s best model with classes, says which has the lowest
`BIC` and what that structure means (Lubke & Muthen, 2005).
[`blrt()`](https://pdvalencia.github.io/mixtureEM/reference/blrt.md)
takes `factors` the same way, and with `fits =` from factor mixtures it
fits each bootstrap replicate as that factor mixture.

A collapsed class is now recognised in a factor mixture whose factor or
residual variances are class-specific: the class’s implied covariance
turning singular in some direction, the rule a profile model with
residual covariances already used, so every search sets such a start
aside.

**Loadings by class.** `loadings_equal = FALSE` gives each class its own
loadings (the first indicator of each factor still loading 1 in every
class), for the question whether the factors mean the same thing in
every class. With equal intercepts, which class holds its factor means
at zero is then part of the model rather than a labelling, so the class
the search found it in stays the reference after the classes are sorted
by size, and [`print()`](https://rdrr.io/r/base/print.html),
[`measurement_summary()`](https://pdvalencia.github.io/mixtureEM/reference/measurement_summary.md)
and
[`report_methods()`](https://pdvalencia.github.io/mixtureEM/reference/report_methods.md)
name it.
[`measurement_estimates()`](https://pdvalencia.github.io/mixtureEM/reference/measurement_estimates.md)
reports each class’s loadings with standard errors.

**Class predictors, distal outcomes and survey designs.** A factor
mixture now takes `predictors` and `outcome` in one, two or three steps,
and `weights`, `strata` and `cluster`, as any other
[`fit_mixture()`](https://pdvalencia.github.io/mixtureEM/reference/fit_mixture.md)
model does;
[`add_covariates()`](https://pdvalencia.github.io/mixtureEM/reference/add_covariates.md)
and
[`add_outcome()`](https://pdvalencia.github.io/mixtureEM/reference/add_outcome.md)
work on it, and
[`compare_mixtures()`](https://pdvalencia.github.io/mixtureEM/reference/compare_mixtures.md)
sweeps it with class predictors or a survey design. On eight simulated
sets (a small class at weak separation, two factors, class-varying
intercepts or loadings, 20% missing items, 30,000 cases) the one-step,
two-step and three-step estimates, the one-step distal means and the
design-based standard errors equal the textbook maximum-likelihood
values to the third decimal.

**Fixed and equal loadings, and known groups.** The constraint table
(`constraints`) now reaches a factor mixture: rows with
`parameter = "loading"`, `"mean"` (an item’s intercept) or `"variance"`
(a residual variance) fix a parameter at a value or hold several equal,
including across items, which is how one item’s loading and intercept
are held equal across the factors of several waves. A row with
`class = NA` stands for every class, as does any row on parameters the
classes already share. `group` fits a multiple-group factor mixture with
`n_steps = 1`: each group has its own factor model and its own class
sizes (configural); `group_invariant_params = "loadings"` holds the
loadings equal across groups (metric), and `c("loadings", "intercepts")`
the intercepts too (scalar), which frees the groups’ factor means so
they can be compared. Partial invariance is a few rows of `constraints`
with a `group` column. The first group’s reference class has its factor
means at zero, and it stays the reference wherever sorting the classes
by size puts it. On nine simulated sets (fixed, tied and parallel
loadings; loadings and intercepts tied across two wave factors with 15%
missing items; loadings by class with one shared; configural, metric,
scalar and partially metric models over two and three groups, one with
10% missing items and one of 30,000 cases) the log-likelihoods,
estimates and standard errors (observed-information and robust) agree
with the maximum-likelihood values to the third decimal, and with the
default prior to the fourth. On the configural sets the maximum equals
the sum of the groups’ maxima fitted one at a time.

Not available yet together with a factor mixture:
`residual_covariances`, `group_invariant_items`, `predictors_items`,
`start_from` and `refine_from`; nor `group` in
[`compare_mixtures()`](https://pdvalencia.github.io/mixtureEM/reference/compare_mixtures.md)
and
[`blrt()`](https://pdvalencia.github.io/mixtureEM/reference/blrt.md).
Each is refused by name.

[`blrt()`](https://pdvalencia.github.io/mixtureEM/reference/blrt.md) no
longer counts a bootstrap draw a few thousandths below zero as a failed
replicate search: a draw is counted, and warned about, when it is more
than 0.01 below zero. Smaller shortfalls are two fits stopping just
short of one shared maximum, which more starts cannot repair. No p-value
changes.

### Correlated residuals in latent profile models: `fit_mixture(residual_covariances = )`

A latent profile model can now let pairs of continuous indicators covary
within a class instead of holding every class’s items independent.
`residual_covariances` takes `"all"`, one pair (`c("y1", "y2")` or
`"y1 with y2"`) or a list of pairs, and `covariances_equal` (default:
the value of `variances_equal`) says whether the covariances are shared
by the classes. Together with `variances_equal` this gives the four
within-class structures over which Masyn (2013) recommends enumerating
the classes (Type 1, the default; Type 2, `variances_equal = FALSE`;
Type 3, `residual_covariances = "all"`; Type 4, both class-varying) and
the mixed ones in between, such as a single association whose sign
differs between classes. Missing items are handled by full-information
maximum likelihood.

The variance prior that bounds the diagonal model is carried to the
covariance matrix: alpha / K pseudo-cases per class at the items’
observed variances and zero covariance. On a matrix with no free
covariance it is the diagonal model’s prior exactly, so a fit asking for
none is unchanged; with free class-varying covariances it is what keeps
a small class from collapsing onto a flat direction of the data, where
the plain likelihood has no maximum.
`bayes_constants = list(variances = 0, latent = 0)` gives plain maximum
likelihood. [`print()`](https://rdrr.io/r/base/print.html) names the
structure,
[`measurement_summary()`](https://pdvalencia.github.io/mixtureEM/reference/measurement_summary.md)
adds tables of within-class variances, covariances and implied
correlations, and
[`measurement_estimates()`](https://pdvalencia.github.io/mixtureEM/reference/measurement_estimates.md)
reports the covariances (`parameter = "covariance"`,
`item = "y1 with y2"`) with standard errors.
[`bivariate_residuals()`](https://pdvalencia.github.io/mixtureEM/reference/bivariate_residuals.md)
on continuous items now says how to free a flagged pair.

The loop closes on such a fit too.
[`bivariate_residuals()`](https://pdvalencia.github.io/mixtureEM/reference/bivariate_residuals.md)
gives the class-specific modification index for every pair the model
still holds at zero, computed on the full-information likelihood, so it
works with missing items, and lists the pairs already estimated rather
than testing them; on the simulated sets its index tracked the
likelihood-ratio statistic of actually freeing the pair. A class
collapsing onto a tilted plane of the data, which no single item shows,
now counts as a collapsed class: one whose spread along some direction
is under a tenth of the sample’s. The search sets such starts aside as
it does a class sitting on one value, and the warning names the
direction in the items’ terms (“class 3 is flat along y1 - 0.63 y2”).
[`plot()`](https://rdrr.io/r/graphics/plot.default.html) (all three
types) draws the class means,
[`report_methods()`](https://pdvalencia.github.io/mixtureEM/reference/report_methods.md)
adds a sentence naming the freed pairs, their class equality and Masyn’s
type, and [`simulate()`](https://rdrr.io/r/stats/simulate.html) and
[`predict()`](https://rdrr.io/r/stats/predict.html) use each class’s
full covariance matrix.

On eight simulated sets (each of the four types, named pairs, a
covariance that reverses sign across classes, 15% missing items, weak
separation, a 6% class at n = 250, and 30,000 cases) the fits reach the
penalised and the plain maximum, and the observed-information standard
errors, of the usual definitions. Class predictors and a distal outcome
work on such a fit as on any profile model:
`fit_mixture(predictors = , n_steps = 1)`, the three-step default,
[`add_covariates()`](https://pdvalencia.github.io/mixtureEM/reference/add_covariates.md)
and
[`add_outcome()`](https://pdvalencia.github.io/mixtureEM/reference/add_outcome.md)
with BCH or ML correction. On three simulated sets (one with missing
items, one of 30,000 cases) the one-step coefficients and standard
errors, the three-step ones under modal assignment, and the BCH and ML
class means of a distal outcome reproduce the usual definitions to three
decimals. Sampling weights, strata and clusters work on such a fit as on
any profile model, with design-based standard errors: on five simulated
survey designs (clusters that share a class, weights that depend on it;
one set with missing items, one of 30,000 cases) the estimates match the
weighted maximum to four decimals and the standard errors agree with the
linearisation estimator to three. `predictors_items`, `start_from`,
`refine_from` and `group_prevalence_equal` are refused by name, as are
`group` together with a mixed `measurement` and `constraints` together
with `group` or a mixed `measurement`. Nothing changes for a fit without
`residual_covariances`.

Multiple groups work on such a fit: with `group` each group has its own
class means and covariance matrices (the configural model), and
`group_invariant_params = "means"`, `"covariances"` (each class’s whole
covariance matrix) or both, or `group_invariant_items`, hold them equal
across groups. Each group’s matrix carries 1 / G of the covariance
prior, centred on every group’s data, so a configural fit is the groups’
own fits side by side.
[`measurement_estimates()`](https://pdvalencia.github.io/mixtureEM/reference/measurement_estimates.md)
names the group in its `block` column and
[`measurement_summary()`](https://pdvalencia.github.io/mixtureEM/reference/measurement_summary.md)
prints each group’s tables. A mixed `measurement` frees the covariances
inside its continuous block, beside binary, nominal or other items;
there `variances_equal` applies to that block. On four simulated
multiple-group sets (configural; class matrices held equal with 12%
missing items; everything held equal; 30,000 cases) and two mixed ones
(binary items beside a block with two pairs; a nominal item beside
class-varying matrices, with 10% missing values), the fits reach the
plain and the penalised maximum, every estimate and both kinds of
standard error to three decimals, and the parameter count.

The constraint table reaches such a fit: `constraints` fixes or ties
class means, variances and freed covariances
(`parameter = "covariance"`, `item = "y1 with y2"`), so a class can be
told that two of its items are uncorrelated, or two classes can be made
to share one association. A tied mean is pooled with each class’s full
covariance matrix as its weight. A fixed cell keeps its class’s
covariance prior, which is a term on the whole matrix. On two simulated
sets (class-varying matrices with fixed and tied cells; a fixed variance
and a tied mean at weak separation with 13% missing items) the fits
reach the plain and the penalised maximum, the estimates and both kinds
of standard error to three decimals, and the parameter count.

#### Enumerating the classes under all four structures: `compare_mixtures(covariance_types = )`

`compare_mixtures(..., covariance_types = 1:4)` runs the sweep over the
number of classes once under each of Masyn’s four structures and prints
the two phases of the enumeration applied guides describe (Johnson,
2021): each structure’s own table, with the number of classes `BIC`
prefers under it, then those winners side by side and the one with the
lowest `BIC`. Each structure keeps its own `BF`, `cmP` and VLMR columns,
which compare a number of classes with the next one under that structure
only; the structures are compared on the information criteria.
[`plot()`](https://rdrr.io/r/graphics/plot.default.html) draws `BIC`
against the number of classes with one line per structure. The result is
a `mixture_type_comparison` holding one ordinary comparison per
structure (`types`), the side-by-side `summary` and the `best` type and
number of classes.

On five simulated sets (each true structure, 15% missing items, weak
separation, and 30,000 cases), swept at one to four classes under all
four structures (80 models), the number of classes chosen under each
structure is the same as the penalised and the plain maximum-likelihood
answers in all twenty set-by-structure sweeps, and wherever two fits
share a maximum their log-likelihoods and VLMR p-values agree to four
decimals. The models that stop short of their best point are ones
several classes past the preferred number, where the maximum is found by
few starts: at 40 starts, two plain fits and nine penalised ones; at
400, all but three, one of them a four-class model on weakly separated
data whose maximum very few starts reach. `n_init` raises the search.
With class-varying variances and many classes the plain likelihood has
no maximum, and the sweep sets the collapsed solutions aside as
[`fit_mixture()`](https://pdvalencia.github.io/mixtureEM/reference/fit_mixture.md)
does, so there its plain-likelihood values are lower by design. The 16
models on 30,000 cases take 82 seconds on eight cores.

[`compare_mixtures()`](https://pdvalencia.github.io/mixtureEM/reference/compare_mixtures.md)
and [`blrt()`](https://pdvalencia.github.io/mixtureEM/reference/blrt.md)
now act on `residual_covariances` and `covariances_equal` passed through
`...`. Before, both called the fitting engine directly and dropped them
without a word, fitting the model with uncorrelated items instead;
[`blrt()`](https://pdvalencia.github.io/mixtureEM/reference/blrt.md)
given fits with residual covariances now also bootstraps the model those
fits describe.

**[`blrt()`](https://pdvalencia.github.io/mixtureEM/reference/blrt.md)
on continuous items now holds the class variances equal by default**, as
[`fit_mixture()`](https://pdvalencia.github.io/mixtureEM/reference/fit_mixture.md)
and
[`compare_mixtures()`](https://pdvalencia.github.io/mixtureEM/reference/compare_mixtures.md)
do, and given `fits =` it follows theirs. Before, it let the variances
differ by class unless `variances_equal` was passed, so its p-value
tested a different model from the one in the sweep’s row, and with
`fits =` its replicates were refitted under a model different from the
fits themselves. Its p-values on continuous items move; categorical and
growth models are unchanged.

**The VLMR p-value is zero, rather than a small spurious number, for a
likelihood-ratio statistic far beyond its reference distribution.** A
statistic of 21,849 against a reference with mean 18 was reported with p
= 0.0014: Imhof’s integral oscillates too fast there for the numerical
quadrature. Where a chi-square bound on the tail is below 1e-12, the
p-value is now 0. No p-value above that bound changes.

The observed information of a profile or growth mixture estimated in one
step with class predictors is now computed in closed form, as it already
was without them, instead of by differencing the case scores once per
parameter. The standard errors are the same to six digits; the fit is
faster, most on large samples (30,000 cases: 16.9 s to 9.2 s in all).

### Confirmatory latent class models: `fit_mixture(constraints = )`

A new argument fixes item parameters at chosen values or holds several
of them equal. It takes a data frame, one row per constrained parameter,
named as
[`measurement_estimates()`](https://pdvalencia.github.io/mixtureEM/reference/measurement_estimates.md)
names it (`parameter`, `item`, `class`) plus a `value` to fix it at or a
`label` shared by the rows held equal. That is enough to write Goodman’s
all-nothing model (one class fixed at 0 on every item, another at 1), a
class with a known profile, parallel items, or an item that does not
separate two classes. For a continuous item the parameters are `"mean"`
and `"variance"`: a mean can be fixed (a reference class at 0) or held
equal across classes, in which case it is the precision-weighted pooled
mean, and a variance can be fixed or tied once
`variances_equal = FALSE`. For a nominal polytomous item a fixed value
names its `category` (a class that never gives an answer), and the
item’s other categories in that class share what is left in proportion
to their counts; a `label` with `category = NA` holds the item’s whole
vector of category probabilities equal across classes.

A fixed parameter is not estimated: it has no standard error, no prior,
and does not count towards the number of parameters, BIC or the degrees
of freedom. A tie is one parameter, its members share one standard
error, and under the default prior it pools every member’s
pseudo-counts.
[`measurement_estimates()`](https://pdvalencia.github.io/mixtureEM/reference/measurement_estimates.md)
and
[`measurement_summary()`](https://pdvalencia.github.io/mixtureEM/reference/measurement_summary.md)
mark the rows in a `constrained` column, and a value fixed at 0 or 1 is
not reported as a boundary estimate. A constrained fit keeps the class
numbers the table gives (`order_by_size` has no effect), and
[`blrt()`](https://pdvalencia.github.io/mixtureEM/reference/blrt.md)
refuses it.

On simulated binary, continuous and nominal sets, including one of
50,000 cases with missing responses, the fits reach the constrained
maximum with the observed-information and sandwich standard errors of
the usual definitions. On small, weakly separated samples (200 cases)
the default search can stop at a lower maximum with probabilities at the
boundary, as unconstrained fits can.

**Covered so far: binary, continuous and nominal items** on single-group
models. Ordinal and count items, `group`, `predictors_items`, mixed
measurement models and the longitudinal and growth wrappers are not yet;
they are refused by name. Fits without `constraints` are unchanged.

### Multiple-group models free by group: a warm start under the model’s own prior

A multiple-group model whose items are free by group
(`group_effects = "both"` or `"measurement"`) starts one of its restarts
from each group’s own fit. Those per-group fits now carry the prior the
group’s block carries in the joint model: the measurement constants
divided by the number of groups, centred on the items’ marginals over
every case. Before, each carried the whole constant centred on its own
group, so its optimum was not the joint model’s, and the joint search
could climb a neighbouring peak instead. Such a model separates by
group, so with the same prior the groups’ optima side by side are the
joint optimum.

**Fits can move, upwards**: a seven-item, four-class, three-group
continuous model at `variances = 5` reaches a log-likelihood 12.8
higher; on simulated two-group continuous sets, two of seven move up (by
0.2 and 4.1) and the rest are unchanged, as are simulated binary sets
with some items invariant. Fits with `group_invariant_params`, with
group-invariant or prevalence-only measurement, and every single-group
fit are unchanged.

### Multiple-group continuous indicators: one variance prior per item

A multiple-group model whose continuous indicators are free by group
(`group_effects = "both"` or `"measurement"`, without
`group_invariant_params`) now gives each item’s class variances the same
prior as categorical and count items already had. The `variances`
constant’s `alpha / K` pseudo-cases per class are spread over the
groups, `alpha / (K * G)` in each, and centred on the item’s observed
variance over every case. Before, every group carried the full
`alpha / K` at its own group’s variance, so the prior grew with the
number of groups, and freeing a variance across groups added prior
information as well as freedom.

**Estimates move** for these models under the default prior. With a few
hundred cases per group the change is in the third decimal of a
variance; with small groups, many classes or many items it is larger,
and the log-likelihood of a free-by-group fit can rise by several units
(about 11 on a three-group, four-class, seven-item model with
`variances = 5`), because each group’s prior is now a third as strong.
Fits with `bayes_constants = list(variances = 0)`, with
`group_invariant_params`, with `group_effects = "prevalence"` or
`"none"`, and every single-group fit are unchanged.

### One-step class predictors: standard errors from the observed information

The standard errors of class predictors fitted in one step
(`fit_mixture(predictors = , n_steps = 1)`, and the same option in the
growth and repeated-measures wrappers) were the M-step’s complete-data
curvature, which holds each case’s class membership fixed and so leaves
out what the uncertainty about it costs. They understated: 0.60 to 0.97
of the correct value on simulated sets.
[`summary()`](https://rdrr.io/r/base/summary.html),
[`confint()`](https://rdrr.io/r/stats/confint.html),
[`vcov()`](https://rdrr.io/r/stats/vcov.html) and the Wald tests now use
the inverse of the whole model’s observed information (item parameters,
class sizes and coefficients together, prior included), labelled
“Observed information (one step)”, or with `se = "robust"` the sandwich
on it. On simulated binary sets these equal the standard errors of the
textbook definition to 3e-4, with and without the prior and under a
survey design. **Every one-step class-predictor standard error moves**;
the coefficients do not.

Under a survey design (sampling weights that are not all equal, strata
or clusters) these standard errors are now the design-based sandwich
whatever `se` says. Before, the default `se` gave the observed
information, which treats a weighted, clustered sample as independent
draws: on simulated designs with clustering in class, 0.67 to 1.00 of
the design-based value.

### One-step distal outcomes: standard errors from the observed information

The same correction for a continuous distal outcome fitted in one step
(`fit_mixture(outcome = , n_steps = 1)`) on a latent class, profile or
factor mixture model: the class means’ standard errors were the
M-step’s, which treat each case’s class as known, and understated: 0.15
to 0.81 of the correct value on simulated sets (the smallest for a small
class at weak separation), 0.67 to 0.81 on a latent class model of
survey items. [`summary()`](https://rdrr.io/r/base/summary.html),
[`outcome_contrasts()`](https://pdvalencia.github.io/mixtureEM/reference/outcome_contrasts.md)
and the omnibus Wald test now use the whole model’s observed
information, or the sandwich under `se = "robust"` or a survey design,
and
[`outcome_contrasts()`](https://pdvalencia.github.io/mixtureEM/reference/outcome_contrasts.md)
gives effect sizes for these fits too. On simulated sets they equal the
textbook definition to the third decimal. **Every such standard error
moves**; the means do not. A distal outcome with covariates, beside
class predictors, or categorical keeps the M-step’s for now, and the
growth models are unchanged.

**Faster one-step class predictors on large samples.** With a continuous
predictor, the prior on the class sizes entered the class regression as
extra pseudo-rows, three or four times the data; they are now folded
into the data rows (the same objective), and the prior’s curvature
behind the standard errors is no longer recomputed over every case for
every pair of parameters. The survey design’s sandwich, formed at every
iteration of a fit with sampling strata and clusters, now sums each
cluster’s scores in one pass. On a 30,000-case factor mixture with one
predictor the fit went from 40 to 17 seconds, and from 136 to 18 seconds
under a survey design. The estimates do not change.

### `growth_estimates()` counts the prior in the information

The estimates of
[`fit_gmm()`](https://pdvalencia.github.io/mixtureEM/reference/fit_gmm.md)
and
[`fit_lcga()`](https://pdvalencia.github.io/mixtureEM/reference/fit_lcga.md)
maximise the log-likelihood plus a prior, and their standard errors now
come from that sum’s information, as
[`measurement_estimates()`](https://pdvalencia.github.io/mixtureEM/reference/measurement_estimates.md)’s
have since 0.6.0. Where the likelihood alone is nearly flat, as in a
binomial trajectory class whose probabilities sit close to 0 or 1, the
old standard errors were up to three times too large, and on large
samples could all come back `NA`; they are now finite and match the
penalised-likelihood definition to 2e-4 on simulated sets. **Standard
errors move for default-prior fits**; with `bayes_constants = 0` nothing
changes.

### Warnings from a sweep say which model they came from

[`compare_mixtures()`](https://pdvalencia.github.io/mixtureEM/reference/compare_mixtures.md)
and
[`compare_longitudinal()`](https://pdvalencia.github.io/mixtureEM/reference/compare_longitudinal.md)
fit one model per number of classes, and a warning one of those fits
raised reached the user after the table with nothing saying which model
it belonged to. Each warning now starts with its model (“3-class model:
…”; “3-status model: …” for a transition model), and a message that
several models raised word for word is given once, naming them all
(“Models with 3, 4 and 5 classes: …”). The warnings keep their condition
classes, so code that catches a particular warning still catches it.
Nothing else changes.

### Class predictors keep their names in a joint `add_outcome()`

In `add_outcome(fit, outcome, predictors = )`, the class regression was
printed and returned with its coefficients labelled `V1, V2, ...` (the
intercept first) instead of `Intercept` and the predictors’ own names.
They now carry the names, whether the predictors are given as a data
frame, a vector or a formula with `data`, and a factor’s dummy columns
are kept together as one term. With that,
[`summary()`](https://rdrr.io/r/base/summary.html) now prints the
omnibus test per predictor for these models too, which tests a factor as
one term across its levels. No estimate, standard error or p-value
changes.

### A runaway binomial trajectory class no longer blanks every standard error

Without a prior, a binomial trajectory class that answers 0 early and 1
late can run its coefficients off without bound. Its coefficients are
now held where they stopped, as many as its few informative occasions
cannot identify (highest order first), so its other coefficients and
every other class keep finite standard errors. Before, all of them were
`NA`.

### `se = "hessian"` under a survey design

The model-based `"hessian"` standard errors assume simple random
sampling. Requested on a fit with sampling weights that are not all
equal, strata or clusters,
[`measurement_estimates()`](https://pdvalencia.github.io/mixtureEM/reference/measurement_estimates.md),
[`growth_estimates()`](https://pdvalencia.github.io/mixtureEM/reference/growth_estimates.md),
[`fit_mixture()`](https://pdvalencia.github.io/mixtureEM/reference/fit_mixture.md),
[`add_covariates()`](https://pdvalencia.github.io/mixtureEM/reference/add_covariates.md)
and
[`add_outcome()`](https://pdvalencia.github.io/mixtureEM/reference/add_outcome.md)
now report the design-based `"robust"` ones instead, with a message.
Frequency weights are not a design and are unaffected.

### Smaller changes

- [`measurement_estimates()`](https://pdvalencia.github.io/mixtureEM/reference/measurement_estimates.md)
  and
  [`growth_estimates()`](https://pdvalencia.github.io/mixtureEM/reference/growth_estimates.md)
  form the observed information from analytic case scores wherever the
  model has them: the same standard errors (to 1e-5) three to ten times
  faster, about 1.4 s instead of 15 s for a binary LCA on 30,000 cases.
- [`fit_lcga()`](https://pdvalencia.github.io/mixtureEM/reference/fit_lcga.md),
  [`fit_gmm()`](https://pdvalencia.github.io/mixtureEM/reference/fit_gmm.md)
  and
  [`fit_rmlca()`](https://pdvalencia.github.io/mixtureEM/reference/fit_rmlca.md)
  refuse `group =` and the other multiple-group arguments, and
  `predictors_items =`, by name with a message saying why, instead of
  failing on an internal argument.

## mixtureEM 0.7.1

A follow-up to 0.7.0: the joint model’s latent variables get names of
their own,
[`report_methods()`](https://pdvalencia.github.io/mixtureEM/reference/report_methods.md)
describes a structural model added afterwards correctly, and the
reporting vignette shows the class profiles with standard errors.

### `fit_joint_classes()` names its latent variables `x` and `y`

**This changes the interface released in 0.7.0, with no aliases.** The
two latent class variables of
[`fit_joint_classes()`](https://pdvalencia.github.io/mixtureEM/reference/fit_joint_classes.md)
were called `ca` and `cs`, names carried over from one analysis rather
than chosen for the function. They are now `x` and `y`, the direction of
the regression the model estimates: `y` on `x`. Every argument follows
(`x_items`, `y_items`, `n_x`, `n_y`, `measurement_x`, `measurement_y`,
`predictors_x`, `predictors_y`, `y_effects`, with `"by_x"` for a
covariate acting by `x` class), and so does everything the fit reports:
classes print as `X#k` and `Y#k`, coefficients as `"Y#j ON X#k"` and
`"Y#j ON w | X#k"` (the names
[`derived_estimates()`](https://pdvalencia.github.io/mixtureEM/reference/derived_estimates.md)
and
[`wald_test()`](https://pdvalencia.github.io/mixtureEM/reference/wald_test.md)
read),
[`joint_probabilities()`](https://pdvalencia.github.io/mixtureEM/reference/joint_probabilities.md)
returns columns `x` and `y`, and the fit’s fields are `n_x`, `n_y`,
`n_items_x` and `n_items_y`. A `step1 =` given as a list names its two
analyses `x` and `y`. Nothing is estimated differently.

### `report_methods()` on a structural model added afterwards

[`report_methods()`](https://pdvalencia.github.io/mixtureEM/reference/report_methods.md)
on the result of
[`add_covariates()`](https://pdvalencia.github.io/mixtureEM/reference/add_covariates.md)
or
[`add_outcome()`](https://pdvalencia.github.io/mixtureEM/reference/add_outcome.md)
described the measurement model with facts that belonged to the third
step. It said “a single start was used” where the measurement model’s
search had run many, because the step-1 summary the structural model
keeps did not carry the search; it now does, and the paragraph reports
the measurement model’s starts and how many reached its best
log-likelihood. The average posterior probabilities are now the
measurement model’s, as the entropy beside them already was, where an ML
correction had left the third step’s joint posteriors in their place.
The closing line gives the call that rebuilds the structural model after
the one that rebuilds the measurement model, and two sentences read
better: the structural model is “relating class membership to the
predictors”, and a third step that moved no case says so. The fitted
model is unchanged.

### `measurement_estimates()` in the reporting vignette

[`vignette("reporting")`](https://pdvalencia.github.io/mixtureEM/articles/reporting.md)
now shows how to turn
[`measurement_estimates()`](https://pdvalencia.github.io/mixtureEM/reference/measurement_estimates.md)
into a table of class profiles with standard errors, which the README
already pointed to, and what its `boundary`, `z` and `p_value` columns
do and do not mean.

## mixtureEM 0.7.0

Count trajectories, two latent class variables in one model, and the
inference that clustered survey data needs: zero-inflated and negative
binomial counts in growth and cross-sectional models, with a
zero-inflation probability that can change over time;
[`fit_joint_classes()`](https://pdvalencia.github.io/mixtureEM/reference/fit_joint_classes.md),
with its tests of association and moderation, in one step or two;
cluster-robust standard errors for growth models, three-step and BCH
estimates, and the VLMR test for growth mixtures. Growth mixtures also
take a binary outcome and several outcomes at once, and the transition
models’ finish now reaches the maximum on ordinal random-intercept
models.

### Two new vignettes

[`vignette("count_trajectories")`](https://pdvalencia.github.io/mixtureEM/articles/count_trajectories.md)
works through trajectory classes of a count outcome: choosing between
the Poisson, zero-inflated Poisson and negative binomial families on
what the outcome is, then the number of classes within the chosen
family, on simulated absence counts where a Poisson fit keeps adding
classes and the negative binomial recovers the three that were
simulated.
[`vignette("joint_classes")`](https://pdvalencia.github.io/mixtureEM/articles/joint_classes.md)
fits two latent class variables and their association with
[`fit_joint_classes()`](https://pdvalencia.github.io/mixtureEM/reference/fit_joint_classes.md),
tests the association and its moderation by a covariate, and reports the
moderated association as conditional probabilities, in two steps and in
one.

### Item profiles of a model with two latent class variables

[`measurement_summary()`](https://pdvalencia.github.io/mixtureEM/reference/measurement_summary.md)
now reports a
[`fit_joint_classes()`](https://pdvalencia.github.io/mixtureEM/reference/fit_joint_classes.md)
model in its own terms: one table per latent variable, its items under
their own names and its classes as `CA#k` or `CS#k`, each probability
beside the observed share of that answer. It used to fall through to the
transition-model report, which spoke of occasions and numbered the
items. The table is also returned, one row per item, category and class.

[`measurement_summary()`](https://pdvalencia.github.io/mixtureEM/reference/measurement_summary.md)
of an ordinal latent class analysis now names each row by item and
category (`s1 (Cat 2)`) and shows the observed share of each category,
where it numbered the rows `Item_1`, `Item_2`, … across all categories.
No estimate changes.

### Transition models whose finish runs out of iterations are taken on by EM

After EM, every latent transition model (and every model fitted through
[`fit_lta()`](https://pdvalencia.github.io/mixtureEM/reference/fit_lta.md),
such as
[`fit_joint_classes()`](https://pdvalencia.github.io/mixtureEM/reference/fit_joint_classes.md))
ends with a Newton-type finish. Where EM stops on a nearly flat ridge,
the finish can spend its whole budget of 500 iterations crawling along
it and stop short of the maximum. Such a fit now goes back to EM, which
runs to a strict rule from where the finish stopped, and is finished
again from there. A two-latent-class-variable model with no association,
fitted to 1,500 simulated cases, moved from a log-likelihood of
-10539.167 to -10539.158, the maximum a long EM run reaches; its
likelihood-ratio test of the association moved from 83.680 to 83.662.
Fits whose finish converged, which is nearly all of them, are unchanged.

### Growth mixture models of several outcomes at once

[`fit_gmm()`](https://pdvalencia.github.io/mixtureEM/reference/fit_gmm.md)
now takes several continuous outcomes measured at the same occasions and
fits one growth curve to each, jointly: the classes are defined by all
the curves at once, and the growth factors of every outcome share one
covariance, so a case’s starting level on one outcome can go with its
rate of change on another. Name the outcomes’ columns `"dep_1"`,
`"anx_1"`, … (time-major, or `layout = "item_major"`) and the growth
factors come out as `"intercept_dep"`, `"linear_anx"`, and so on.

Two arguments come with it, and both work for a single outcome too.
`residual_covariances` frees residual covariances, held equal across
classes: `"occasion"` for every pair of outcomes measured at the same
occasion, or named cells such as `"DEP@T3 with DEP@T4"` for an outcome’s
residuals at two adjacent waves. `random_effects` also takes the names
of the random growth factors, so that a slope with no variance in one
outcome (and therefore no covariances) is written by leaving it out. The
residual covariances are reported by
[`print()`](https://rdrr.io/r/base/print.html),
[`measurement_summary()`](https://pdvalencia.github.io/mixtureEM/reference/measurement_summary.md)
and
[`growth_estimates()`](https://pdvalencia.github.io/mixtureEM/reference/growth_estimates.md)
(with standard errors), and
[`blrt()`](https://pdvalencia.github.io/mixtureEM/reference/blrt.md) and
[`predict()`](https://rdrr.io/r/stats/predict.html) carry them. With
several outcomes the growth-factor covariance and the residuals are held
equal across classes, and `growth_predictors` and `fix` are not
available yet.

Missing answers are handled by maximum likelihood as before. Each M-step
fills in a case’s unobserved outcomes from its observed ones (Little &
Rubin, 2002, ch. 11), so its cost does not grow with the number of
missingness patterns. On the published three-outcome example (436 cases,
two to four classes), plain maximum-likelihood fits (priors off)
reproduce the published log-likelihoods, BIC and class sizes to the
printed digit, and the two- and three-class estimates and standard
errors to the printed three decimals. Nothing changes for models fitted
before.

The fit and its standard errors are fast. Each M-step’s update of the
growth-factor covariance, the residual variances and the residual
covariances is a Newton iteration on the exact curvature, which reaches
the maximum a general-purpose optimiser reached in two or three steps;
the filled-in moments come from one product of the data with the
posteriors for every class at once; and EM is accelerated as it already
was for the single-outcome model with a shared covariance. On simulated
sets of three outcomes the search returns the same estimates as before
to seven decimals, and a 30,000-case fit with its standard errors went
from four minutes to ten seconds.

### Exact information for growth mixture standard errors

[`growth_estimates()`](https://pdvalencia.github.io/mixtureEM/reference/growth_estimates.md)
on a growth mixture of continuous outcomes, fitted without growth
predictors, a class regression or an outcome, now builds the observed
information in closed form, in one pass over the data, instead of
differencing the case scores twice over. Standard errors move only in
the fifth significant digit, the differencing’s own error, and take a
fraction of a second where a model of several outcomes with missing data
took up to four minutes.

### Ordinal random-intercept transition models are taken to the maximum by the finish

A latent transition model with ordinal items and a freely loading random
intercept now ends with the Newton-type finish, as the binary-item model
already did, instead of a long EM run and a quasi-Newton polish. The
finish used to hold any threshold past 15 on the logit scale as heading
for a boundary, which with a random intercept is wrong: an item’s first
threshold is read against the intercept’s shift at every node, so with a
loading of 4.6 a threshold of 13 is an ordinary value. The edge is now
placed past the largest shift the item’s loading gives a node that
carries mass. On seven simulated sets (large loadings, far thresholds, a
rare category, weak separation, 300 cases, missing responses) every
estimate is the same as before to 1e-4 in the log-likelihood, and on
30,000 cases a 25-start fit went from 897 to 407 seconds. On the Dating
data’s five-status model the log-likelihood rose by 5e-4, to
-16040.5661, with one threshold of a nearly flat direction moving, and
the fit took a seventh of the time.

The finish of an ordinal transition model with the default prior no
longer differences the prior at every iteration: the thresholds’ and
loadings’ prior curvature is now in closed form. The finish lands on the
same point (to 1e-11 in the log-likelihood) in a quarter to a sixth of
the time.

### Faster latent class models on large samples

Ordinal items, and items with direct covariate effects
(`predictors_items`), are now estimated on the table of distinct
response patterns (with the covariates in the key), as binary and
categorical items already were. On 61,000 cases with ten items one start
of a five-class ordinal model fell from 31 to 2 seconds, with a class
covariate from 63 to 5 seconds, and with five item covariates from 94 to
9 seconds. The class-membership regression of a one-step model is now
maximised by Newton-Raphson from the previous iteration’s coefficients,
which stops at the maximum of each M-step instead of near it, at a
fraction of the cost. Multi-start fits on several cores (`n_cores`) send
each worker only what a start needs: every start used to carry a copy of
the whole data with it, 40 MB at that sample size. The
response-indicator table is computed once per fit instead of twice per
iteration. On the six large-sample fits checked, with 100 starts on 8
cores, a plain five-class model went from 43 to 15 seconds and a model
with a class covariate and three item covariates from 129 to 79 seconds.
Their log-likelihoods and numbers of replicated starts are unchanged;
where the class regression’s M-step is now exact, the reported start
took a few iterations fewer. A coefficient of an uncorrected step-3
regression can move in the fifth decimal, to the regression’s maximum.

The M-step of an ordinal item with direct covariate effects is now a
Newton-Raphson fit with the exact Hessian of the cumulative logit,
started from the previous iteration’s values, with the bounded
quasi-Newton fit as the fallback where Newton cannot proceed. It ends at
the item’s maximum rather than near it. The class probabilities of a
one-step class regression are computed once per distinct covariate row
and copied to the cases, and the items’ observed marginals once per fit.
With 100 starts on 8 cores the five-class model with a class covariate
went from 48 to 25 seconds, and the models with item covariates from 134
to 43 and from 79 to 29 seconds. Log-likelihoods and numbers of
replicated starts are unchanged; on a simulated set whose slope sits on
a nearly flat ridge the reported slope moved by 1e-4, at a
log-likelihood higher by 8e-6.

The check EM runs every ten iterations for a class sitting on one value
of data its own variance governs no longer groups every distinct value
of a continuous indicator when no value carries enough weight to pass
it: a class’s mass on a value is at most the weight of the cases holding
it. The decision is the same; on 30,000 cases with class-specific
variances it was a fifth of a fit’s time, and a 25-start four-class
profile model went from 14 to 11.5 seconds.

The warm start of a multiple-group model whose measurement differs by
group (`group_effects = "both"` or `"measurement"`) fits a pooled model
and one per group first; those searches now run their starts on
`n_cores` as the main search does, instead of on one core. Results are
identical to the bit; a 50-start three-class configural model on 1,000
cases went from 17.5 to 7.9 seconds on 8 cores, and on 30,000 cases a
25-start one from 8.4 to 3.7.

An EM iteration of a multiple-group model costs less: the pooled answers
the group blocks share, and the class regression’s design, are built
once per fit instead of every iteration, and a prior whose constants are
all zero is no longer re-evaluated at every iteration. When a class
regression has as many distinct covariate rows as coefficients per class
(a grouping variable alone), its M-step now takes the maximum in closed
form, each row’s fitted probabilities being its weighted mean posterior,
where Newton stopped just short of it. Log-likelihoods move by at most
5e-10, class sizes by at most 4e-7, and estimates, standard errors and
the number of replicated starts are unchanged; the same configural model
went from 7.9 to about 5.5 seconds.

A latent profile model (continuous indicators, no covariates on class
membership) no longer polishes every random start with L-BFGS before the
starts are compared; the Newton-type finish takes the leading starts to
the maximum, as it already did. On seven simulated sets (weak
separation, a 5% class, a nearly collapsed variance, missing data, five
classes, 30,000 cases), with and without the default priors, the
log-likelihood moves by at most 4e-7, every estimate by at most 3e-7 and
the number of replicated starts not at all. A 25-start four-profile
model with class-specific variances on 30,000 cases went from 9.7 to 5.0
seconds on 8 cores.

When the package is installed outside the default library (a project
library, for instance), the workers of `n_cores` now load that same
installation. They used to load whichever copy the default library held,
which could be an older release.

### Faster repeated-measures latent class and continuous growth models

[`fit_rmlca()`](https://pdvalencia.github.io/mixtureEM/reference/fit_rmlca.md)
with binary, categorical or ordinal items is now estimated on the table
of distinct response patterns, as a latent class model of the same items
already was. On 30,000 cases with four binary items at three occasions,
a 25-start three-class model went from 11 to 1.7 seconds with the items
held equal over time, and from 7.0 to 1.2 seconds with them free.
Log-likelihoods, estimates, class probabilities and numbers of
replicated starts are unchanged. The “robust” and “hessian” standard
errors can move in the fourth or fifth significant digit: they rest on a
numerically differentiated Hessian, which carries that much rounding
noise between a pattern table and the rows it summarises, as a latent
class model’s always has.

`fit_lcga(family = "gaussian")` now updates each class’s trajectory from
the class’s total weight and weighted mean at each occasion, which is
all its weighted least-squares fit uses, instead of refitting the
regression to every case at every occasion, and evaluates the normal
log-density directly instead of cell by cell.
[`fit_gmm()`](https://pdvalencia.github.io/mixtureEM/reference/fit_gmm.md)
keeps each pattern of observed occasions, and the block of data it
selects, once per fit instead of rebuilding them on every E- and M-step.
On 30,000 cases at five occasions a 25-start three-class LCGA went from
101 to 14 seconds and a three-class growth mixture model from 28.5 to
17.4 seconds. The growth mixture results are identical; the LCGA’s agree
to rounding (log-likelihood to 1e-11, estimates to 1e-12, standard
errors to the seventh significant digit), with the same numbers of
replicated starts.

The Gaussian LCGA, and the growth mixture model with a random intercept
and slope whose covariance and occasion-specific residual variances are
shared by the classes, are now estimated by EM accelerated by squared
extrapolation (SQUAREM; Varadhan & Roland, 2008), as the binary growth
mixture already was, when no class regression or growth covariate is
estimated with them. A start that crept along the growth covariance for
hundreds of EM iterations now gets there in a fraction of them. On
simulated data with weakly separated classes, a 5% class, a slope
variance at its boundary, dropout, four classes and unequal spacing, the
reported maximum and every estimate are those of plain EM (to 1e-8), and
the number of starts that replicate it is the same or higher. On 30,000
cases the LCGA went from 14 to 4.4 seconds and the growth mixture model
from 17.4 to 9.2 seconds. Other growth structures, and these two with
covariates, run plain EM as before.

[`fit_lcga()`](https://pdvalencia.github.io/mixtureEM/reference/fit_lcga.md)
with a binary or Poisson outcome now updates each class’s trajectory the
same way, from the class’s total weight and weighted number of events at
each occasion, by Newton-Raphson from the previous iteration’s
coefficients instead of a call to
[`glm.fit()`](https://rdrr.io/r/stats/glm.html) per class, and evaluates
the binomial and Poisson log-densities directly. Each M-step now ends at
its maximum rather than at
[`glm.fit()`](https://rdrr.io/r/stats/glm.html)’s deviance stop. On
30,000 cases at five occasions a 25-start three-class model went from
4.9 to 1.5 seconds with a binary outcome and from 33.7 to 3.8 seconds
with a count; on 1,500 cases a weakly separated count model fell from
133 to 12 seconds. On simulated sets with weak separation, a 5% class, a
class whose probability or rate is near zero, dropout, four classes and
unequal spacing, log-likelihoods agree with the previous fit to 1e-10
and estimates to 1e-6 or better, with the same numbers of replicated
starts. These two families keep plain EM: squared extrapolation reached
the same maxima but replicated fewer starts where a class sits near
probability 0 or 1.

`fit_lcga(family = "zip")` is updated the same way. The share of each
zero that is structural depends only on the class and the occasion, so
both of a class’s regressions, the event rate and the logit of a
structural zero, are fitted to its weight, weighted count and weight on
zeros at each occasion. On 30,000 cases a 25-start three-class model
went from 287 to 13 seconds, and on 1,500 cases with weakly separated
classes from 366 to 19 seconds. On simulated sets with weak separation,
a 5% class, a class with almost no structural zeros, dropout, four
classes and unequal spacing, log-likelihoods agree with the previous fit
to 1e-10 and estimates to 2e-6, with the same numbers of replicated
starts.

A `fit_lcga(family = "zip")` start still climbing after 50 EM iterations
is now handed to the Newton-type finish, which takes each case’s
derivatives in closed form instead of differencing the likelihood twice
per parameter. EM crawls on this model, about 700 iterations a start
where the classes are weakly separated. On the same simulated sets and
30,000 cases, log-likelihoods are unchanged, estimates move by at most
3e-5 (where EM had stopped short of the maximum), and each fit is 1.1 to
6.3 times faster: a 50-start three-class model on 1,000 cases went from
10.7 to 1.7 seconds, and on 30,000 cases a 25-start one from 11.9 to
4.0. The weakly separated set with a 1% class now reaches its maximum
from all 50 starts instead of 5.

`fit_lcga(family = "negbin")` fits each class’s event rate the same way:
its kernel is linear in the counts, and every case at an occasion shares
that occasion’s overdispersion, so the rate needs only each occasion’s
weight and weighted mean. The overdispersion itself is fitted as before.
On 30,000 cases a 25-start three-class model went from 113 to 37 seconds
and on 1,000 cases from 21 to 10 seconds, with identical
log-likelihoods, class sizes and numbers of replicated starts.

That model’s log-density is now evaluated from one table per class and
occasion over the observed counts, which every case reads its cells off,
instead of cell by cell through
[`dnbinom()`](https://rdrr.io/r/stats/NegBinomial.html); the
overdispersion is fitted to each class’s total weight on each count at
each occasion instead of to every record. The table writes the
gamma-function ratio as the product it is for a whole count, so it stays
exact as the overdispersion approaches the Poisson boundary, where
[`dnbinom()`](https://rdrr.io/r/stats/NegBinomial.html) falls back on an
approximation that was off by up to 1e-8 per cell. A 125-start
four-class quadratic model of the SRQ-20 scores (2,052 cases) went from
133 to 54 seconds, and the three-class models on 30,000 and 1,000 cases
from 38 to 12 and from 10 to 4 seconds. Log-likelihoods agree with the
previous fit to 2e-10, estimates to 3e-9, with the same numbers of
replicated starts; “robust” and “hessian” standard errors can move in
the fifth significant digit, the rounding noise of their numerically
differentiated Hessian.

`fit_gmm(psi = "free")`, whose classes each have their own growth-factor
covariance, hands a start that EM has not converged after 300 iterations
to the Newton-type finish, as the binary growth mixture does after 500;
such starts used to run 2,000 to 4,600 EM iterations. The finish now
computes each case’s score on the growth mixture’s parameters exactly
rather than by differencing the log-likelihood, which makes it several
times cheaper on every continuous growth mixture model and lets it
switch to the exact curvature where it crawls. Without growth
covariates, each EM iteration now reads the data once per class and
missingness pattern, through the pattern’s class-weighted totals,
instead of building residuals case by case, and the log-density of every
class comes from one matrix product per pattern. Each EM iteration also
takes the class posteriors from the E-step’s own exponentials instead of
computing them a second time, which every model estimated by the shared
EM loop gains; for a growth mixture, the squares and cross-products of
each case’s observations, taken about its missingness pattern’s means,
are computed once per data set, so that the log-density and the M-step’s
weighted totals are each a single matrix product for every class. On
30,000 cases a 25-start three-class model went from 575 to 29 seconds
and on 1,000 cases from 50 to 5.8 seconds. On simulated data with weakly
separated classes, a 5% class, a slope variance near zero in one class,
a strongly negative intercept-slope covariance, dropout, unequal
spacing, n = 400 and n = 30,000, the reported maximum and every estimate
are those of the previous fit on seven of the eight sets; on the n = 400
set the search now reports a higher maximum, with a 2% class whose
intercept variance is slightly negative. The number of starts that reach
the reported maximum went up on five of the eight sets and down on one,
and on the 1,000-case set from 36 of 50 to 28. Models with
`psi = "equal"` or `"variances"` keep their search; their iterations are
faster and agree with the previous ones to rounding.

The finish of `fit_gmm(psi = "free")` without growth covariates or a
class regression now has the model’s exact curvature, computed in closed
form from one pass over the data (Louis’s identity, with the normal’s
second derivatives summed per class and missingness pattern) rather than
by differencing the scores, and takes Newton steps on it wherever it is
negative definite. A start is therefore handed to the finish after 50 EM
iterations instead of 300, and a start whose finish has not reached a
maximum after 25 iterations is left where it is; the leading starts are
finished in full as before. On 30,000 cases a 25-start three-class model
went from 29 to 15 seconds, on 1,000 cases from 5.8 to 1.4 seconds, and
on the simulated sets above from 6-26 to 1-8 seconds. The reported
maximum and every estimate are unchanged on seven of the eight sets; on
the set with a 5% class the search now reports a higher maximum (by
0.22), with a 1% class whose intercept variance is negative. Newton
steps take each start to the maximum nearest it, so fewer starts reach
the reported one: 183 over the eight sets against 214, and 26 of 50
against 28 on the 1,000-case set.

`fit_gmm(psi = "variances", fix = )` no longer stops with a type error
when a growth-factor variance is fixed in one class.

### Growth mixture models for a binary outcome

`fit_gmm(family = "binomial")` fits a growth mixture model to a 0/1
outcome measured repeatedly: each class has its own trajectory in the
log-odds, and cases vary about it through normal random growth factors,
with the same `random_effects` and `psi` choices as the continuous model
(`"equal"`, `"variances"`, `"free"`). The random effects are integrated
out by Gauss-Hermite quadrature, and the model is estimated by EM with
the random effects as missing data, accelerated by squared
extrapolation, then taken to the maximum by the Newton-type finish with
exact scores. With one random effect the rule has `n_quadrature` nodes
(30 by default). With two or more, it is laid along each class’s
principal axes of the random effects, and each axis gets nodes in
proportion to the spread of log-odds it carries (20 per unit of standard
deviation at the default, at least 3), within the `n_quadrature^q` nodes
of a square grid, with negligible corner nodes dropped. A growth-factor
covariance with a correlation near one is wide along one axis and almost
flat along the other, and a square grid on the standardised random
effects spends half its nodes on the flat one: on simulated data of that
shape the square grid’s search climbed to a point where the integral was
1.5 units off and found a maximum of the rule’s error 0.64 below the
true one, which the principal-axis rule finds (within 0.012 of the
integral’s limit at such points, and 0.004 at the maxima). Every fit is
rescored at `n_quadrature + 10` (`fit$growth$quadrature_check`), and a
warning says when the two differ by more than 0.01, which is the sign
that a variance is too wide for the rule and the integral has to be
refined before models are compared. A class whose answers follow its
curve without exception has no finite maximum, so each class’s log-odds
at the first and last occasions (at evenly spaced occasions for a curve
of higher degree) are kept within 37, where the probability is 1 in
double precision. The bound is on the log-odds and not on the growth
coefficients, so a class that answers 1 until late in the time range
keeps its switch where the data put it, whatever intercept that takes.
[`growth_estimates()`](https://pdvalencia.github.io/mixtureEM/reference/growth_estimates.md),
[`wald_test()`](https://pdvalencia.github.io/mixtureEM/reference/wald_test.md),
[`predict()`](https://rdrr.io/r/stats/predict.html),
[`class_assignments()`](https://pdvalencia.github.io/mixtureEM/reference/class_assignments.md),
[`blrt()`](https://pdvalencia.github.io/mixtureEM/reference/blrt.md),
[`simulate()`](https://rdrr.io/r/stats/simulate.html),
[`report_methods()`](https://pdvalencia.github.io/mixtureEM/reference/report_methods.md),
[`print()`](https://rdrr.io/r/base/print.html) and
[`plot()`](https://rdrr.io/r/graphics/plot.default.html) all take the
new fits; the reported trajectory is the probability averaged over the
random effects, with the probability at the class’s mean growth factors
in `fit$growth$fitted_at_mean`. Small classes whose curves are close to
steps (cases that switch from 1 to 0, or answer 1 throughout in a sample
that mostly answers 0) lie far from the pooled trajectory, so the random
starts are drawn two ways: half from the latent class growth model
fitted first at the same number of classes (on at most 20 starts), and
half from the pooled trajectory with some classes replaced by a curve
through one observed response pattern. `growth_predictors` and `fix` are
not yet available with a binary outcome. The `variances` Bayes constant
also places its weak prior on each random-effect variance of a binary
growth mixture, centred on a variance that moves the log-odds by one
unit at the occasion where that random effect weighs most, and on the
variances only, so a correlation of one stays allowed. A class whose
cases answer almost constantly says little about how widely its log-odds
vary, and under class-specific variances such a class’s variance grew
without bound while the likelihood crept up: on five of seven simulated
data sets it reached 35 to 319 where the generating values were 0.05 to
4. With the prior at its default the largest error in any class’s
variance fell from a median of 6.9 to 2.1, and a 30,000-case fit fell
from 257 to 91 seconds. A plain maximum-likelihood fit needs
`variances = 0` beside `categorical = 0` and `latent = 0`, and is
unchanged. Nothing else changes.

### Faster growth models of a binary or count outcome

`fit_gmm(family = "binomial")` and
[`fit_lcga()`](https://pdvalencia.github.io/mixtureEM/reference/fit_lcga.md)
with a binary or count outcome are now estimated on the table of
distinct response patterns, each weighted by the cases that gave it, as
categorical latent class models already were. The likelihood and the
starts are the same as on the full rows, so a fit lands where it did;
the cost of an iteration no longer grows with the sample. On 50,000
cases with 32 distinct patterns one start of a four-class binary growth
mixture fell from about three minutes to 40 seconds and one start of a
four-class binary
[`fit_lcga()`](https://pdvalencia.github.io/mixtureEM/reference/fit_lcga.md)
from five minutes to under two seconds. The Newton-type finish now also
takes a binary growth class close to a step the rest of the way to its
edge, where it used to be left to EM’s slow climb.

A binary growth mixture start that EM has not converged after 500
iterations is now handed to the Newton-type finish there, and the starts
compete on where the finish takes them. Along the ridge where a class
trades its size against its level the finish now uses the exact
curvature, rebuilt every 20 iterations, with the modified Newton step
where that curvature is not negative definite; it used to fall back on
the outer product of scores and crawl as EM did. On 50,000 cases a
50-start four-class fit fell from 542 to 74 seconds, all 50 starts
reached the reported maximum, and its log-likelihood rose by 0.007. On
nine smaller simulated sets the reported log-likelihood is the same or
higher (by at most 0.002 where the variances are shared), and the fits
take up to five times less time where starts used to crawl and the same
time where EM converged them. With class-specific variances the reported
maximum can move to a different point of the same ridge. Starts that EM
converges, and every other model, are unchanged. Fitting on several
cores also hands the starts to the workers one at a time instead of in
bundles of three or four, so a worker that draws two slow starts no
longer holds up the rest; no number changes.

### Faster latent transition models with covariates, multiple-group and three-step models

The regressions of a latent transition model’s initial status and
transitions on covariates (`predictors_initial`,
`predictors_transition`) are now maximised by Newton-Raphson from the
previous iteration’s coefficients, with the quasi-Newton fit they used
before as the fallback where Newton cannot proceed, so each M-step ends
at its maximum instead of near it. The case-averaged status and
transition tables these models report are computed once, at the end of
EM, instead of at every iteration, and the Newton-type finish and the
standard errors no longer rebuild them at every point they evaluate; a
fit without priors no longer evaluates its zero prior there. On 30,000
cases with one covariate, a 25-start model with three statuses over two
occasions went from 413 to 68 seconds. On seven simulated sets the
log-likelihood is unchanged to 2e-12, the estimated probabilities to
6e-11 and the numbers of replicated starts are the same or higher. Such
a model’s statuses keep the labels their regressions give them, so the
same solution can still be reported under a different labelling from one
search to another.

Inside EM, each of these regressions now takes one Newton step from the
previous iteration’s coefficients instead of being solved to its maximum
at every iteration: a generalised EM, which still raises the
log-likelihood at every iteration and has the same maxima, and whose
last point the Newton-type finish takes to the maximum as before. The
fitted probabilities at the point a step ends at are kept for the next
step to start from. On 30,000 cases the 25-start model above went from
58 to 42 seconds, and on 1,000 cases a 50-start fit from 5.1 to 4.2
seconds. On eight simulated sets, one with 10% of item responses missing
and 15% of cases missing every response at the second occasion,
log-likelihoods are unchanged to 2e-7, estimated probabilities to 4e-7
and the numbers of replicated starts are the same. On a ninth, a small
sample whose transition regression is separated (its maximum lies at
infinite coefficients), the two forms stop at different points along the
same ridge, 0.0014 apart in log-likelihood.

A multiple-group latent class model whose measurement differs by group
(`group_effects = "both"` or `"measurement"`) with binary, categorical
or ordinal items is now estimated on the table of distinct response
patterns, a case’s group being part of its pattern. On 30,000 cases a
25-start three-class configural model went from 115 to 9 seconds.
Estimates, log-likelihoods and numbers of replicated starts are
unchanged.

The step-one variance behind the corrected standard errors of three-step
and two-step models now sums the step-one log-likelihood over the
distinct response patterns when the items are binary, categorical or
ordinal. Estimates are unchanged and standard errors move by at most a
few parts in a million, the rounding of the numerical derivative. On
30,000 cases the third step with a covariate went from 6.5 to 2.5
seconds.

Two-step joint latent class models (`fit_joint_classes(n_steps = 2)`)
and two-step latent transition models no longer compute the scores of
the measurement parameters, which step 2 holds fixed, at each iteration
of the Newton-type finish. Grouping cases into distinct response
patterns builds an integer key column by column instead of a text key
per case, the same grouping in the same order, eight times faster on
61,000 cases. On the 61,000-case joint model of two latent class
variables with item and class covariates, step 2 with no association
went from 16 to 12 seconds and with association from 18 to 15.5 seconds.
Every estimate is unchanged.

Step 2 of a two-step model now runs five EM iterations from step 1 and
hands the structural parameters to the Newton-type finish, which takes
them to the same maximum EM was approaching; where the finish would hold
a coefficient at its bound, step 2 runs EM to convergence first, as
before. The finish computes the frozen measurement model’s response
densities once instead of at every point it evaluates. The
forward-backward pass of a latent transition model with covariates on
the transitions now runs in the probability scale with per-occasion
rescaling, as models without covariates already did, and falls back to
the log scale for a pass in which a case would underflow; initial-status
and transition probabilities are computed once per distinct covariate
pattern. On the 61,000-case joint model, step 2 now takes 5 seconds with
or without association (12 to 17 before); on 30,000 cases with one
continuous covariate, a 25-start latent transition model went from 67 to
66 seconds and a 50-start one on 1,000 cases from 5.9 to 5.2. Estimates
agree with the previous ones to 1e-9 and standard errors to 2e-5, except
for a coefficient already diverging to infinity (a transition logit
beyond 30), which can stop a few hundredths further along.

The standard errors of two-step joint latent class models and two-step
latent transition models, which are computed by default, took over 80
minutes on the 61,000-case joint model; they now take 8 to 10 seconds,
and 23 to 29 seconds with eleven continuous covariates, on 8 cores. A
further model fitted on the same step 1 reuses step 1’s curvature, which
the session keeps from the previous fit, and takes 4 to 5 seconds, or 19
to 24 with the covariates. The curvatures they need are now differences
of the analytic gradient along one parameter at a time instead of
differences of the log-likelihood along every pair of parameters, and
the prior’s comes from its closed-form gradient. The gradient passes run
on the distinct (responses, covariates) patterns and on `n_cores`, and
where step 1 fits the two latent variables as independent models one
pass moves a parameter of each. Each pass sums the scores as it goes, by
response category for ordinal items and by one cross-product for the
class and transition regressions, instead of building a row per case and
pattern. The observed information of the whole model, which the two-step
variance replaces, is no longer computed first. The joint model with no
association takes its standard errors the same way. The scores of
ordinal items locate each response category once instead of once per
class, which also shortens the fits: step 2 of the 61,000-case joint
model with association went from 5.3 to 4.4 seconds. Estimates are
unchanged; standard errors agree with the previous computation to 1.3e-5
relative, the rounding of the numerical derivative.

The expansion of categorical and ordinal items into indicator columns is
now kept for the last several data blocks rather than the last one, so a
latent transition model no longer rebuilds it for every occasion at
every iteration. A random-intercept latent transition model with
three-category items over three occasions went from 82 to 66 seconds on
1,000 cases and from 1,124 to 897 seconds on 30,000. No number changes.

The items’ observed means and variances, which centre the default
priors, are now computed once per data set instead of at every EM
iteration of a model with missing cells or mixed item types. On 30,000
cases with three binary and three continuous items, a 25-start
three-class fit went from 11 to 9 seconds. No number changes.

The softmax behind every class-membership and transition regression now
clamps its logits only when one is out of range, and the regression
reports the curvature Newton-Raphson computed at its last step instead
of computing it again. On 30,000 cases with one continuous covariate, a
25-start latent transition model went from 66 to 58 seconds. No estimate
or standard error changes.

### `blrt()` can test the fits you already have

`blrt(fits = list(small, large))` takes the two observed-data models,
already fitted with `k_small` and `k_large` classes, and bootstraps from
them instead of refitting both with `n_init_base` restarts. Beyond the
time those two searches cost, this keeps the observed statistic at the
maxima the analysis found: on the SRQ-20 data (2,052 cases), refitting a
four-class growth mixture with the default 20 restarts stopped 8 units
of log-likelihood short of the 125-start fit and understated the
statistic (93.9 instead of 110.0). With a growth model, `from_fit`
defaults to the first of the two fits. Without `fits`, nothing changes.

A growth mixture model now factors the covariance of a case observing
every occasion once per E-step instead of twice, and reads a single
random effect’s variance directly where it took an eigenvalue; on the
SRQ-20 growth mixture a bootstrap draw is 4% faster. No number changes.

### `predict()` scores new cases from multiple-group models

[`predict()`](https://rdrr.io/r/stats/predict.html) now classifies new
cases from a `fit_mixture(group = )` fit: each case is scored with its
own group’s class sizes and, where the measurement differs by group, its
own group’s item parameters, under every `group_effects` setting and
with `group_prevalence_equal`. The new `group` argument takes the cases’
groups as a vector or as the name of a `newdata` column; a group the
model was not fitted with is an error and a missing one gives `NA`. On a
one-step fit’s estimation sample the posteriors equal
[`class_assignments()`](https://pdvalencia.github.io/mixtureEM/reference/class_assignments.md).
No fitted value changes.

[`fit_rmlca()`](https://pdvalencia.github.io/mixtureEM/reference/fit_rmlca.md)
fits are scored too, from one column per item and occasion in the order
of the wide data the model was fitted on, plus any `predictors` by name;
a binary item the fit recoded to 0/1 is recoded the same way in the new
data, for which the fit now keeps the mapping. A
[`fit_gmm()`](https://pdvalencia.github.io/mixtureEM/reference/fit_gmm.md)
fit with `growth_predictors` is scored from the new cases’ own covariate
values, which shift each case’s class means as they did in the fit.

[`fit_lta()`](https://pdvalencia.github.io/mixtureEM/reference/fit_lta.md)
fits without predictors, groups or a random intercept are scored too,
mover-stayer and other mixtures of chains included: one column per item
and occasion, and a status per occasion in
[`class_assignments()`](https://pdvalencia.github.io/mixtureEM/reference/class_assignments.md)’s
formats. Each occasion’s posterior conditions on every occasion the case
was observed at, which is what
[`class_assignments()`](https://pdvalencia.github.io/mixtureEM/reference/class_assignments.md)
reports for the estimation sample.

### Status separation and step-3 moves for latent transition models

[`compare_longitudinal()`](https://pdvalencia.github.io/mixtureEM/reference/compare_longitudinal.md)
now carries `Separation` for an LTA whose indicators are all continuous:
the smallest distance between two statuses’ means, in pooled
within-status standard deviations, at any occasion. The LTA
[`classification_diagnostics()`](https://pdvalencia.github.io/mixtureEM/reference/classification_diagnostics.md)
prints that distance occasion by occasion and, for a three-step fit with
the ML correction and modal assignment, how many cases changed modal
status between step 1 and step 3 at each occasion, with the
cross-tabulation, as the cross-sectional method already did. No estimate
or index changes.

### `compare_mixtures()` shows the class separation

For a comparison whose indicators are all continuous, the table now
carries `Separation`, the smallest distance between two classes’ means
in pooled within-class standard deviations, beside the fit indices, and
prints it. It is the class separation
[`classification_diagnostics()`](https://pdvalencia.github.io/mixtureEM/reference/classification_diagnostics.md)
already reported for a single fit, now visible while choosing the number
of classes, where it matters most. Other comparisons are unchanged.

### `predict()` scores new cases from growth models

[`predict()`](https://rdrr.io/r/stats/predict.html) now classifies new
cases from a
[`fit_gmm()`](https://pdvalencia.github.io/mixtureEM/reference/fit_gmm.md)
or
[`fit_lcga()`](https://pdvalencia.github.io/mixtureEM/reference/fit_lcga.md)
fit, holding every parameter fixed. `newdata` has one column per
occasion, in the order of the wide data the model was fitted on, plus
any `predictors` by name; a missing occasion drops out of the case’s
likelihood as it did in the fit. On the estimation sample it equals
[`class_assignments()`](https://pdvalencia.github.io/mixtureEM/reference/class_assignments.md).
Growth models with `growth_predictors` and
[`fit_rmlca()`](https://pdvalencia.github.io/mixtureEM/reference/fit_rmlca.md)
fits are still refused.

### `growth_estimates()` reports one-step class regressions and categorical outcomes

A
[`fit_gmm()`](https://pdvalencia.github.io/mixtureEM/reference/fit_gmm.md)
or
[`fit_lcga()`](https://pdvalencia.github.io/mixtureEM/reference/fit_lcga.md)
fit with `predictors` estimated in one step (`n_steps = 1`) now gets its
class regression in
[`growth_estimates()`](https://pdvalencia.github.io/mixtureEM/reference/growth_estimates.md):
rows `"class_regression"`, one per class and term, each class’s
multinomial-logit coefficients against the last class, with standard
errors from the same sandwich as the growth parameters. A categorical
`outcome` fitted in one step gets rows `"outcome_logit"`, each class’s
log-odds of every category against the lowest. Both can be named in
[`wald_test()`](https://pdvalencia.github.io/mixtureEM/reference/wald_test.md),
and a coefficient against any other reference class is a difference of
these rows, with its standard error from the attached covariance. A
probability estimated at 0 or 1 is now held fixed in these standard
errors, as
[`measurement_estimates()`](https://pdvalencia.github.io/mixtureEM/reference/measurement_estimates.md)
already did, so that one class whose outcome never takes a value no
longer leaves every standard error of the fit `NA`. No estimate changes,
and the standard errors of a fit with no probability at 0 or 1 are
unchanged.

### Faster latent transition models with covariates and item covariates

[`fit_lta()`](https://pdvalencia.github.io/mixtureEM/reference/fit_lta.md)
already searched a plain categorical model on one row per distinct
response pattern. A model with covariates on the statuses, item
covariates (`predictors_items`) or ordinal items searched every case. It
now searches one row per distinct combination of responses and covariate
values, weighted by how many cases share it, once the random starts have
been drawn on the full sample, so the starts are those of before. The
log-likelihood is a weighted sum over cases either way. When more than
one restart is taken on to the Newton-type finish, the finishes run on
the worker processes side by side. On a one-step joint model of 60,784
cases (`fit_joint_classes(n_steps = 1)`, 20 restarts on four cores) a
fit takes 31 minutes where it took 82, at the same log-likelihood.
Results can differ in the last digits, from the order in which the sums
are added; on a surface that the finish cannot climb to convergence
within its iteration cap, the point reported can move along that flat
stretch.

### Joint latent classes: step 1 of the two-step fitted once, as two LCAs

`fit_joint_classes(n_steps = 2)` searched step 1 as one model over pairs
of starts for both variables, and every structural model compared
searched it again. Step 1 has no association, so its likelihood is the
sum of one latent class analysis per variable: it is now searched as
those two analyses, each with its own `n_init` restarts through
[`fit_mixture()`](https://pdvalencia.github.io/mixtureEM/reference/fit_mixture.md),
and continued as one model from their solution. The new argument `step1`
hands a step 1 over instead: a previous two-step fit of the same items,
whose step 1 is reused as it stands, or `list(ca = , cs = )`, the two
analyses already fitted. A sequence of structural models then fits the
measurement model once. On data of 61,000 cases with item slopes, a
two-step model given its step 1 now takes one to eight minutes, where
the first such model had not finished in seventy-five. Step 1 reaches
the same maximum as before; the log-likelihoods of every graded two-step
fit are unchanged to the fourth decimal, though the classes of a fit may
come out numbered differently, which changes which class is the
reference of the association coefficients. Fits with arguments passed in
`...`, such as `weights`, search step 1 as before.

### Faster finish for ordinal items with item covariates

The Newton-type finish of
[`fit_mixture()`](https://pdvalencia.github.io/mixtureEM/reference/fit_mixture.md)
took each case’s score by central differences when ordinal items had
direct covariate effects (`predictors_items`), at two passes over the
data per parameter and iteration. Those scores are now computed from one
E-step, as for every other family, and a prior that is zero everywhere
is no longer differenced. The finish reaches the same point; a
five-class model of ten ordinal items on 61,000 cases went from 24 to
12.5 minutes. No estimate changes.

### Faster finish for latent transition and joint latent class models

The Newton-type finish of
[`fit_lta()`](https://pdvalencia.github.io/mixtureEM/reference/fit_lta.md)
and
[`fit_joint_classes()`](https://pdvalencia.github.io/mixtureEM/reference/fit_joint_classes.md)
computed the case scores at every point its line search tried, though
only the log-likelihood is needed there. It now runs the likelihood’s
forward pass alone for those trials and computes the scores once per
iteration, at the point accepted. The log-likelihood is the same to the
last bit, so the finish takes the same steps to the same point; a
one-step joint model with ordinal DIF items, whose finish runs some 400
iterations along a nearly flat ridge, finished in 226 seconds instead of
318 on 3,000 cases. No estimate changes.

The same finish now also runs on one row per distinct combination of
responses and covariate values, each carrying its count, where the
search before it cannot (covariates on the statuses, item covariates,
ordinal items); the log-likelihood, its gradient and its curvature are
sums over cases, so they are unchanged. And the line search of every
finish,
[`fit_mixture()`](https://pdvalencia.github.io/mixtureEM/reference/fit_mixture.md)’s
included, starts from twice the last accepted step length and lengthens
it while it is accepted, rather than starting from a full step each
time; it settles on the same length in fewer trials. On the same 3,000
cases the finish took the same 409 steps to the same point in 110
seconds rather than 226, and on 20,000 cases in 8 minutes rather than
38. No estimate changes.

### Two-step latent transition models: step 1 regresses the statuses beside the item slopes

`fit_lta(n_steps = 2, predictors_items = )` fitted step 1 with the
direct covariate effects on the items but without letting the same
covariates predict the statuses. Any association between a covariate and
the statuses then had nowhere to go but the item slopes, which were
inflated, and step 2 inherited that measurement model. Step 1 now also
regresses the initial status and the transitions on the item covariates,
as the three-step’s step 1 and
[`fit_joint_classes()`](https://pdvalencia.github.io/mixtureEM/reference/fit_joint_classes.md)’s
two-step already did. Every two-step latent transition fit with
`predictors_items` changes: its item slopes, thresholds, step-2
estimates and standard errors. Fits without `predictors_items`, one-step
and three-step fits are unchanged.

### Joint latent classes: the default prior covers each variable’s own classes

When the two variables of
[`fit_joint_classes()`](https://pdvalencia.github.io/mixtureEM/reference/fit_joint_classes.md)
have different numbers of classes, or different numbers of items, the
model is fitted with the smaller one padded to the larger one’s shape.
The default prior on the item probabilities, and on the regression of
`cs` on `ca`, was spread over the padding too, so each real class
received a smaller share than in a latent class analysis of that
variable alone, and the reported log-prior included terms for cells no
case could reach. Each variable’s prior is now spread over its own
classes and its own items only. Under the default priors the log-prior
and the restart ranking change, and the estimates move in their fourth
decimal or less. Fits with `smoothing = 0` and
`bayes_constants = list(categorical = 0)`, joint fits whose two
variables have the same shape, and every other model are unchanged.

### Joint latent classes: `ca` may have fewer classes than `cs`

[`fit_joint_classes()`](https://pdvalencia.github.io/mixtureEM/reference/fit_joint_classes.md)
no longer refuses `n_ca < n_cs`. Before, it asked for the two variables
to be swapped, which is the same model only without covariates: with
covariates on `cs` the regression of `cs` on `ca` is not the regression
of `ca` on `cs`. A smaller `ca` is now fitted as it is written, one-step
and two-step, with covariates on either variable and with or without the
association. No fit that was allowed before changes.

### Class enumeration with covariates in the model

[`compare_mixtures()`](https://pdvalencia.github.io/mixtureEM/reference/compare_mixtures.md)
gains `predictors`. With it, every model with two or more classes is
fitted in one step with a regression of class membership on the
covariates, the one-class model is the measurement model, and cases
missing a predictor are dropped once so that every row, and every VLMR
test between rows, describes the same sample. It requires `n_steps = 1`.
Without `predictors` the sweep is unchanged, and remains the recommended
first step.

### The VLMR test on latent transition models

[`vlmr_test()`](https://pdvalencia.github.io/mixtureEM/reference/vlmr_test.md)
now takes two
[`fit_lta()`](https://pdvalencia.github.io/mixtureEM/reference/fit_lta.md)
fits that differ by one status, one status against two included, in both
its versions. Before, it refused every LTA. The scores of a one-status
chain, which has no status posterior, are taken by central differences;
every other LTA uses the analytic scores the standard errors already
use. Fit both models with `smoothing = 0` and
`bayes_constants = list(categorical = 0)` for a plain maximum-likelihood
test. No existing result changes.

### Two-step standard errors for a distal outcome

A two-step distal outcome without covariates (`add_outcome(steps = 2)`,
or `fit_mixture(n_steps = 2, outcome = )`) now reports the pseudo-ML
standard errors of Bakk & Kuha (2018). Under `se = "corrected"` they
carry step 1’s uncertainty, the class sizes included, and `"hessian"`
and `"robust"` give step 2’s observed information and its sandwich.
Before, these fits kept the M-step’s own standard errors, which treat
every case’s class probabilities as known and miss both parts. **Numbers
move**: on one simulated two-class growth set the old SEs sat 2 to 4%
below step 2’s observed information. With weakly separated classes the
step-1 term adds the most: the step-2-only SE was 0.63 to 1.00 of the
corrected one. The class covariance now reaches
[`outcome_contrasts()`](https://pdvalencia.github.io/mixtureEM/reference/outcome_contrasts.md),
effect sizes included. Estimates do not change, and outcomes with
covariates are unchanged.

### Two-step standard errors and weighted likelihood-ratio tests on a growth step 1

A two-step class-predictor model (`add_covariates(steps = 2)`) on a
[`fit_gmm()`](https://pdvalencia.github.io/mixtureEM/reference/fit_gmm.md)
or
[`fit_lcga()`](https://pdvalencia.github.io/mixtureEM/reference/fit_lcga.md)
step 1 now carries step 1’s uncertainty in its corrected standard errors
(Bakk & Kuha, 2018), as it already did on every other measurement model.
Before, these fits reported step 2’s observed information alone and
warned. **Numbers move**: on simulated two-class growth data the
uncorrected intercept SE was 0.37 to 0.96 of the corrected one, the
slope SE 0.71 to 1.00; the lower ends are weakly separated classes.
`se = "hessian"` still gives the step-2-only figure, unchanged.

[`lr_test()`](https://pdvalencia.github.io/mixtureEM/reference/lr_test.md)
now computes the scaling correction for growth mixtures fitted under
sampling weights or a survey design, where it refused before, and
[`blrt()`](https://pdvalencia.github.io/mixtureEM/reference/blrt.md) now
runs on them too, rescaling its bootstrap null by the smaller model’s
design effect as it does for every other model. No existing result
changes.

### Fixed growth-factor variances in a growth mixture

`fit_gmm(fix = )` holds chosen growth-factor variances and covariances
at a given value in a given class, written as rows of the parameter
table (`parameter`, `item`, `class`, `value`). Its main use is a class
with no variation around its own trajectory beside classes that have
some, a partially constrained growth mixture. Elements left free follow
`psi` as before, fixed values carry no standard error, and
`fit$growth$fix` reports them under the classes’ final numbers. No
existing fit changes.

### Two associated latent class variables in one model

**New:
[`fit_joint_classes()`](https://pdvalencia.github.io/mixtureEM/reference/fit_joint_classes.md)**
fits two latent class variables at once, each measured by its own items
and with its own number of classes, linked by a multinomial logistic
regression of one on the other (Hagenaars, 1993). The items may be
binary or ordinal; covariates may predict either variable, and on the
second one each covariate acts in common or separately within each class
of the first (`cs_effects`), which is how a moderated association is
written. The fit reports the association in reference-class form
([`joint_coefficients()`](https://pdvalencia.github.io/mixtureEM/reference/joint_coefficients.md),
with standard errors), the joint class probabilities and the
probabilities of each class of the second variable given the first. The
parameter count, and every information criterion and likelihood-ratio
test built on it, counts only parameters that touch the data. Not yet
available: fewer classes on the first variable than on the second.

[`fit_lta()`](https://pdvalencia.github.io/mixtureEM/reference/fit_lta.md)
now accepts `forbidden_transitions` together with
`predictors_transition` when the forbidden cells are whole destinations,
a status nobody can move into from anywhere: the transition regression
is fitted over the remaining statuses, the last of them the reference.
Any other forbidden pattern is still refused, since a logistic
regression cannot hold a single probability at exactly zero. No existing
fit changes.

`fit_joint_classes(n_steps = 2)` is the two-step estimator (Bakk & Kuha,
2018): step 1 fits each variable’s measurement model on its own, as two
separate latent class analyses, and step 2 holds those item parameters
fixed while it estimates the association and the covariate effects. The
standard errors carry step 1’s uncertainty. Along the way,
`fit_lta(n_steps = 2)` with a per-covariate `transition_effects` no
longer stops in step 1 with “needs `predictors_transition`”; no number
from any fit that ran before changes.

[`fit_joint_classes()`](https://pdvalencia.github.io/mixtureEM/reference/fit_joint_classes.md)
takes `predictors_items`: direct covariate effects on items of either
variable (uniform differential item functioning), one proportional-odds
slope per item, the same in every class, given as a named list such as
`list(a3 = data.frame(female))`. With `n_steps = 2`, step 1 regresses
each variable on the item covariates beside the slopes, and step 2 holds
the slopes fixed with the rest of the measurement model.

Fixed: `fit_lta(n_steps = 2)` with `predictors_items` started step 2
with the item slopes at zero and held them there, so its step-2
estimates, standard errors and log-likelihood were those of a model
without the slopes. Step 2 now keeps step 1’s slopes, which changes
every number such a fit reports; `refine_from` likewise now continues a
donor’s item slopes.

Fixed: with ordinal items and a different number of items on the two
variables,
[`fit_joint_classes()`](https://pdvalencia.github.io/mixtureEM/reference/fit_joint_classes.md)
without priors failed with “Every random start failed”. The padding’s
unanswered item was normalised as 0/0; an item no case answers is now
held flat in the ordinal M-step, which changes no fit that ran before.

Standard errors of
[`fit_lta()`](https://pdvalencia.github.io/mixtureEM/reference/fit_lta.md)
and
[`fit_joint_classes()`](https://pdvalencia.github.io/mixtureEM/reference/fit_joint_classes.md)
with covariates are computed faster: about three times faster without
priors, a third faster with the default priors. Every estimate and
standard error is unchanged.

`fit_joint_classes(association = "none")` fits the model with the
association removed: the two class variables are independent given the
covariates, which still act on both. It is the restricted model of the
test of association, so `lr_test(fit_none, fit_free)` asks whether the
two variables are related at all, on (K1 - 1)(K2 - 1) degrees of
freedom, and `cs_effects = "by_ca"` against `"common"` asks whether a
covariate moderates the association. Both forms work one-step and
two-step; two two-step fits are compared when they share step 1, which
they do when fitted with the same `random_state`. Without covariates the
model is the two separate latent class analyses, and its two-step form
is step 1 itself. The fit’s `step1` now counts its parameters without
the padding too, so it can serve as the restricted model of a test of
every structural parameter at once.

Fixed:
[`fit_joint_classes()`](https://pdvalencia.github.io/mixtureEM/reference/fit_joint_classes.md)
with ordinal items paired, item by item, with items that have fewer
categories gave the smaller items an empty extra category. Its
thresholds were counted as parameters (149 instead of 133 on a 5 x 4
model with three-category items on one side only) and, under the default
priors, priced by the item prior. Each item now keeps its own number of
categories. The log-likelihood without priors is unchanged; the
parameter count, every information criterion, and the estimates under
the default priors change for such fits.

**New:
[`derived_estimates()`](https://pdvalencia.github.io/mixtureEM/reference/derived_estimates.md)**
estimates functions of a fit’s parameters, each with a standard error, a
z test and a confidence interval: a weighted sum given as a named vector
of weights (its variance exact), or any smooth function of the named
estimates (delta method). It takes the parameter labels of
[`wald_test()`](https://pdvalencia.github.io/mixtureEM/reference/wald_test.md),
which now also accepts a
[`fit_joint_classes()`](https://pdvalencia.github.io/mixtureEM/reference/fit_joint_classes.md)
fit, labelling its association rows `"CS#j Intercept"`,
`"CS#j ON CA#k"`, `"CS#j ON x"` and `"CS#j ON x | CA#k"`. **New:
[`joint_probabilities()`](https://pdvalencia.github.io/mixtureEM/reference/joint_probabilities.md)**,
the conditional class probabilities P(cs \| ca) at given covariate
values, with delta-method standard errors: the probabilities among men
and among women when sex moderates the association.
[`joint_coefficients()`](https://pdvalencia.github.io/mixtureEM/reference/joint_coefficients.md)
keeps each row’s gradient over the packed parameters as an attribute.

**New: `vlmr_test(restricted, full)`**, the Vuong-Lo-Mendell-Rubin test
of K against K + 1 classes on two fits already in hand, growth mixtures
from
[`fit_gmm()`](https://pdvalencia.github.io/mixtureEM/reference/fit_gmm.md)
included, with Lo, Mendell & Rubin’s (2001) adjusted statistic LR / (1 +
1 / (df ln n)) and its p-value beside the unadjusted one. The comparison
tables’ per-K detail (`$vlmr`) carries the adjusted statistic too; their
columns are unchanged.

**New: `skew_kurtosis_test(fit)`**, a check of whether a mixture of
normal outcomes reproduces the skewness and kurtosis of the data
(Muthén, 2003): each outcome’s skewness and excess kurtosis, and
Mardia’s (1970) multivariate skewness and kurtosis of every pair of
outcomes and of all of them, set against their distribution in data
simulated from the fit, with two-sided p-values. Each simulated data set
is generated from its own draw of the parameters from their estimated
sampling distribution, so the reference distribution carries the
uncertainty of the estimates as well as that of a new sample; holding
the parameters fixed makes the skewness statistics’ distribution
markedly too narrow.

Changed: the robust VLMR reference distribution keeps its orientation
when its weights sum to a negative number, which happens when the
smaller model is badly misspecified; it was flipped, as the standard
form still is. Such a pair’s robust mean changes sign and its p-value
can change.

Fixed: a one-class growth mixture (`fit_gmm(n_classes = 1)`, and an LCGA
with Gaussian outcomes) skipped the Newton-type finish every larger
model gets, and EM alone cannot carry the growth-factor covariance
outside the positive semi-definite cone. Where the maximum lies there
(an implied correlation above one), the fit stopped short of it: 0.145
below on one simulated set. Such fits now reach the maximum and carry
the usual warning about the covariance; their log-likelihood, every
criterion built on it, and every VLMR, BLRT or likelihood-ratio test
against them can change.

`outcome_contrasts(effect_size = TRUE)` now works under the BCH
correction for a continuous outcome without covariates: Cohen’s d for
every contrast and the LTB-omega, with delta-method standard errors from
the sandwich of the BCH-weighted class sizes, means and variances. As
under ML, step 1’s estimates are treated as known in these standard
errors. Not available under sampling weights.

Fixed: under the BCH correction, the class variances of a continuous
outcome without covariates were taken with the absolute values of the
BCH weights, which inflates them wherever weights are negative and
leaves them off the maximum of the weighted log-likelihood the
correction is defined by (one simulated three-class set: .901 for a
variance of .824). They now take the signed weights, as the outcome
models with covariates already did. Every such fit with negative weights
reports different variances and step-3 log-likelihood; the class means
and their standard errors do not change.

[`fit_lta()`](https://pdvalencia.github.io/mixtureEM/reference/fit_lta.md)
no longer stops when one random start ends with a log-likelihood that is
not a number: that start is set aside like a start that failed, the fit
goes on with the others, and the count is reported as
`metrics$n_nonfinite_starts`. No fit that ran before changes.

### Three-step latent transition SEs with item covariates carry step 1’s uncertainty

**Standard errors grow for
`fit_lta(n_steps = 3, predictors_items = )`.** With direct covariate
effects on the items, step 3’s standard errors treated the
classification error as known: the first-order correction of Bakk,
Oberski and Vermunt (2014), which every other three-step fit already
carried, was skipped. It now covers these fits, the item slopes and the
per-occasion status regressions of step 1 included. The estimates do not
change. The step-3-only variance is still kept as `$se$threestep_V2`. On
a two-occasion, four-status example with one item slope, the standard
errors of the initial-status logits doubled and those of the transition
logits grew by up to a third.

### Multiple-group models with mixed item types reach their maximum

**Estimates move slightly for multiple-group fits whose measurement
differs by group (`group_effects = "both"` or `"measurement"`) and whose
items are of more than one type.** Their log-prior could not be
evaluated, so the Newton-type finish that ends every other fit was
skipped and EM stopped on its tolerance, short of the maximum when item
probabilities sit near 0 or 1: on a published two-group, three-class
example the joint fit was 0.005 below the sum of the two separate group
fits, which is the same model. It now reaches that sum to the last
printed digit. The restarts are also ranked on the full penalised
objective for these models now, as for every other.

### Class order in multiple-group models with mixed item types

**A multiple-group model whose measurement differs by group and whose
items are of more than one type** (`group =` with
`group_effects = "both"` or `"measurement"` and a mixed `measurement`
list) left each group’s item parameters in the estimation order when the
classes were sorted by size at the end of the fit, while the class
sizes, posteriors and structural parameters were sorted. Whenever the
sort moved a class, the printed item profiles,
[`measurement_estimates()`](https://pdvalencia.github.io/mixtureEM/reference/measurement_estimates.md)
and anything recomputed from the fitted parameters belonged to the wrong
classes. The sort now reaches every group’s sub-models. Single-type and
group-invariant models were not affected.

### Frequency weights in the two-step and BCH latent transition variances

**Standard errors change for frequency-weighted fits**
(`weight_type = "frequency"`) in three places that still treated a
frequency weight as a sampling weight, counting each row’s score w^2
times instead of once per counted case: the two-step sandwich
(`n_steps = 2, se = "robust"`), the outer-product step-1 variance inside
corrected step-3 standard errors (used for large measurement models),
and the BCH step 3 of a latent transition model. Each now equals the
unweighted fit on the data expanded to one row per case. Sampling
weights and unweighted fits do not change.

### The bootstrap likelihood-ratio test under frequency weights

**[`blrt()`](https://pdvalencia.github.io/mixtureEM/reference/blrt.md)
p-values change for fits with `weight_type = "frequency"`.** The
bootstrap drew each null sample with one case per data row rather than
one per counted case, and re-attached the frequency weights to the
synthetic rows, so a table of patterns with counts was bootstrapped as
if it were a small sample of weighted people. The null samples now have
`sum(weights)` cases and are fitted unweighted, and a frequency-weighted
table gives the same test, draw for draw, as the same data written out
case by case. Sampling weights and survey designs are unchanged.

### Clustered standard errors of growth and measurement parameters, and of BCH means

**Standard errors change for fits with `cluster =` or `strata =`.** Two
sandwiches ignored part of the survey design:

- `growth_estimates(se = "robust")` and
  `measurement_estimates(se = "robust")` summed the scores within
  clusters but applied no finite-cluster factor and ignored strata. They
  now use the same linearisation as every other clustered variance in
  the package, with the factor C/(C - 1) per stratum (Binder, 1983;
  Williams, 2000), so their clustered standard errors rise by about
  sqrt(G / (G - 1)) for G clusters: 5.4% at 10 clusters, 2.6% at 20, 1%
  at 50. On simulated clustered growth mixtures they now agree with the
  linearisation estimator to within 0.3%.
- The bias-adjusted (BCH) class means of a continuous outcome, under any
  `se` other than `"corrected"`, treated every case as its own cluster.
  With clusters their standard errors were far too small (a quarter to a
  half of the clustered value with 10 to 20 clusters); they now take the
  clustered joint sandwich that `se = "corrected"` already used, without
  its step-1 term.

Fits without `cluster` or `strata` do not change.

### Covariates acting by origin for some transition regressors only

`fit_lta(transition_effects =)` also takes a named vector, so one
covariate can act on the transitions by origin status while the others
keep one slope shared across origins,
e.g. `c(female = "by_origin", .default = "common")`. The fit is the
shared-slope regression with the named covariates multiplied by the
origin indicators: the covariate’s own term is the last origin’s slope
and `from:k x covariate` is origin k’s difference from it, which is how
[`lta_covariate_summary()`](https://pdvalencia.github.io/mixtureEM/reference/lta_covariate_summary.md)
prints them. A factor is named by its variable. Naming every covariate
`"by_origin"` gives the by-origin model and naming none the common one.
Not available with a `group` acting on the transitions; enter the group
as a transition covariate instead. Nothing changes for existing fits.

### Direct covariate effects on ordinal indicators

`fit_mixture(measurement = "ordinal", predictors_items =)` now fits
differential item functioning on ordinal items: a covariate shifts every
cumulative logit of the item by the same amount, for people in the same
class (a proportional-odds slope; positive means higher categories),
either once for all classes or, with `predictors_items_by_class`, per
class. The item thresholds stay free in every class, so with no slopes
the model is the ordinal latent class model, and an item with two
categories is the binary model.
[`dif_effects()`](https://pdvalencia.github.io/mixtureEM/reference/dif_effects.md)
reports the slopes with standard errors from the observed information of
the one-step likelihood; the categorical prior is applied, as for binary
items, to the category probabilities of a case whose item covariates are
zero. Nothing changes for existing fits.

### A zero-inflation probability that changes over time

`fit_lcga(family = "zip", inflation_degree = 1)` lets each class’s
probability of a structural zero rise or fall over the occasions,
linearly on the logit scale and on the same time scores as the
trajectory, so a share of cases that stop (or start) being at risk with
age can be modelled rather than averaged (Nagin & Land, 1993). The
default, `inflation_degree = 0`, is the constant probability fitted
before. With the slope, [`print()`](https://rdrr.io/r/base/print.html)
shows the structural-zero probability by occasion,
[`growth_estimates()`](https://pdvalencia.github.io/mixtureEM/reference/growth_estimates.md)
reports the inflation intercept and slope with standard errors, and
`blrt(from_fit =)` carries the inflation design into its replicates. A
two-class model has nine free parameters: two rate and two inflation
coefficients per class, and one class logit. Nothing changes for any
existing fit.

`blrt(from_fit =)` on a negative binomial growth fit with
`dispersion = "class"` bootstrapped the model with one alpha per
occasion instead; it now keeps the fit’s dispersion structure.

### The count prior weighs events, not cases

The default prior on a count item’s class rates was alpha / K
pseudo-cases at the item’s mean, which is the item mean times alpha / K
pseudo-events: the higher an item’s counts, the harder the prior pulled
each class towards the item mean. It is now alpha / K pseudo-events at
the observed rate, (alpha / K) \[log lambda - lambda / m\], whatever the
item’s scale, the form
[`fit_lcga()`](https://pdvalencia.github.io/mixtureEM/reference/fit_lcga.md)
already used. **Default-prior estimates of every cross-sectional count
fit change** (`measurement = "count"`, `"zip"`, `"negbin"`, and count
items inside mixed or blocked models): rates move away from the item
means, by little for Poisson items (on a three-class, five-item example
the log-likelihood moved 0.11 and no rate more than 1%) and by up to a
standard error for a small negative binomial class, where the old prior
was strongest. Fits with `bayes_constants = list(poisson = 0)` and
growth models do not change.

### Negative binomial counts

`fit_lcga(family = "negbin")` and `fit_mixture(measurement = "negbin")`
fit counts that spread more than a Poisson allows, with the NB2 variance
mean + alpha mean^2 (Cameron & Trivedi, 2013), so alpha = 0 is the
Poisson. In a growth model `dispersion = "occasion"` (the default)
estimates one alpha per occasion shared by the classes, and
`dispersion = "class"` one per class constant over occasions;
cross-sectionally each item has one alpha shared by the classes.
Estimation is ECM: the class means at the current alpha, then alpha at
the new means. The Poisson family can only absorb extra spread by adding
classes, so on one-class overdispersed data its BIC keeps falling while
the negative binomial’s picks one class.

Alpha is reported by [`print()`](https://rdrr.io/r/base/print.html),
[`growth_estimates()`](https://pdvalencia.github.io/mixtureEM/reference/growth_estimates.md)
and
[`measurement_estimates()`](https://pdvalencia.github.io/mixtureEM/reference/measurement_estimates.md)
(as `overdispersion`). The class means carry the Poisson family’s prior;
alpha has none. Nothing changes numerically for any existing family.

### Zero-inflated Poisson counts

`fit_lcga(family = "zip")` and `fit_mixture(measurement = "zip")` fit
counts whose zeros have two sources: a structural zero, from a case not
at risk of the event, and a Poisson zero, from a case at risk that had
none (Lambert, 1992; Nagin & Land, 1993). In a growth model each class
has its own trajectory in the at-risk rate and its own probability of a
structural zero, constant over occasions; cross-sectionally each class
has a rate and an inflation probability per item. Estimation is EM with
an inner step that splits every observed zero between the two sources.
The Poisson family can only absorb excess zeros by adding classes, so on
one-class zero-inflated data its BIC keeps falling while the
zero-inflated model’s picks one class.

The inflation is reported by
[`print()`](https://rdrr.io/r/base/print.html),
[`growth_estimates()`](https://pdvalencia.github.io/mixtureEM/reference/growth_estimates.md)
(as `inflation_logit`) and
[`measurement_estimates()`](https://pdvalencia.github.io/mixtureEM/reference/measurement_estimates.md)
(as `inflation`, flagged in `boundary` when an item has no excess zeros
in a class). The count part carries the Poisson family’s prior; the
inflation has none. Nothing changes numerically for any existing family.

### Numerical second derivatives on a step that does not round

Where a standard error needs the curvature of a log-likelihood and no
closed form is available, mixtureEM differences the log-likelihood
twice. Every one of those second differences now uses a relative step of
2e-4 instead of 1e-5. A second difference of a whole-sample
log-likelihood loses about eps \* \|LL\| / h^2 to rounding, and \|LL\|
grows with the sample: at 1e-5 and \|LL\| near 10,000 that was enough to
move a standard error by up to 1.3% on a latent transition step 1 and by
up to 2.7% in the inverse of the VLMR test’s information matrix, and to
differ between platforms. At 2e-4 the curvature agrees with its
extrapolated limit to about 1e-7 across binary, continuous, item-DIF and
latent transition models from a few hundred to 50,000 cases. The latent
transition variance code already used this step for its own second
differences; the rest of the package now does too.

What moves: the step-1 term of corrected three-step and two-step
standard errors, the VLMR test’s statistic and p-value, the continuous
local-dependence statistics,
[`dif_effects()`](https://pdvalencia.github.io/mixtureEM/reference/dif_effects.md)
standard errors, the scaling factor of
[`lr_test()`](https://pdvalencia.github.io/mixtureEM/reference/lr_test.md)
on latent transition fits, and the latent transition three-step, BCH and
distal-outcome standard errors. On the models measured the change is
below 3e-5 in a binary or continuous LCA standard error and up to 1.3e-3
on a latent transition step 1; a latent transition three-step fit whose
data are duplicated case by case, which should leave every standard
error where it was, now does so to 2e-5 where it used to drift by 7e-3.
No estimate or log-likelihood changes.

### Transition coefficients with no finite maximum print no standard error

When a latent transition model with covariates has a transition that the
fit expects almost no case to make (a status nobody returns from, say),
the logits that depend on that cell have no finite maximum: the EM stops
climbing toward infinity wherever its tolerance says, and the
information has no curvature in that direction.
[`lta_covariate_summary()`](https://pdvalencia.github.io/mixtureEM/reference/lta_covariate_summary.md)
used to print whatever standard error the inversion left there, which on
simulated data ranged from 0.000 (with z in the hundreds of thousands)
to 167. Those rows now print `NA` for the standard error, z and p, with
a note under the table. Which rows are marked follows from the design:
under `transition_effects = "common"` an intercept or origin contrast is
marked only when the transitions that do occur cannot determine it, and
the shared slopes never are; under `"by_origin"` the whole row of that
origin is. On eight simulated two-occasion models the marked rows were
exactly the ones with no finite maximum, a rare transition that does
occur was left alone, and the slopes and the identified intercepts kept
stable standard errors under both the observed information and the
sandwich, so nothing else needed to change. No estimate, log-likelihood
or unmarked standard error moves.

### Fits from another family, shown beside a comparison

- [`compare_mixtures()`](https://pdvalencia.github.io/mixtureEM/reference/compare_mixtures.md)
  and
  [`compare_longitudinal()`](https://pdvalencia.github.io/mixtureEM/reference/compare_longitudinal.md)
  take `alongside`: fitted models shown in a block of their own beside
  the comparison table, with their criteria but no ranking. A fit that
  assumes a different within-class distribution (a normal fit beside
  Poisson ones, say) is labelled and never ranked against the sweep,
  because information criteria do not choose between distributions
  reliably; that choice is made on substantive and distributional
  grounds. Nothing changes without `alongside`, and no fitted number
  moves.

## mixtureEM 0.6.0

Growth mixture models you can report, and the post-fit tools every
applied paper needs: standard errors and Wald tests for growth models,
the class-specific growth-factor variances, growth-factor covariances
fitted without bounds and explained when they leave their usual range;
[`predict()`](https://rdrr.io/r/stats/predict.html),
[`simulate()`](https://rdrr.io/r/stats/simulate.html),
[`merge_classes()`](https://pdvalencia.github.io/mixtureEM/reference/merge_classes.md),
class separation and the methods paragraph.

### One definition of a collapsed class, in every model

A mixture of normals whose classes have variances of their own has an
unbounded likelihood: a class can sit on a set of cases that share one
exact score – a scale’s floor or ceiling, a rounded mean, a column of
zeros – and drive its variance towards zero. A start that walks into
such a point outscores every meaningful solution.
[`fit_gmm()`](https://pdvalencia.github.io/mixtureEM/reference/fit_gmm.md)
already set those starts aside; the latent profile, multiple-group,
repeated-measures and mixed models reported them (with a warning), and
the latent transition and LCGA models neither set them aside nor warned.

Every model now uses one definition: a start is degenerate when a class
has more than 90% of itself on one value of the data that one of its own
variances governs. A variance held equal across classes is never tested,
since the likelihood is bounded there; a variance shared across
occasions or groups is judged on all the data it governs. Such a start
is set aside (in a latent transition model, ranked behind every start
that is not), the best of the others is reported, and
[`print()`](https://rdrr.io/r/base/print.html) says how many were set
aside. The collapsed-variance warnings and `fit$degenerate` use the same
test, so they fire only when every start collapsed. The rule does not
depend on the variance prior, which keeps its default of
`variances = 1`.

Fits with class-varying variances whose best start was such a class now
report the best admissible solution instead. On the three-country data
of Janousch et al. (2022), at the default prior, the four-class model
with country-specific class sizes moves from a collapsed log-likelihood
of -5062.31 to the admissible -5336.5. In a simulation with a strong
ceiling (three true profiles, n = 1000), BIC chose the true number of
profiles in 65% of data sets at the default prior instead of 0%, and in
80% with the priors off instead of 0%. A latent transition model with
continuous items, which used to report such a point (in one simulated
example a log-likelihood of +2.7e9), now reports the admissible
solution.

For growth models the new definition sets aside the same starts as the
old covariance rule on every spike measured on tied scores, so those
fits do not move. What changes is a start that ends in a very small
class whose covariance is nearly singular without any tied scores. The
old rule set it aside; it is now kept, because it is a genuine maximum
of the likelihood with a variance held at the estimation floor, and the
floor is reported. On one free-covariance example this raised the
reported log-likelihood from -3223.38 to -3213.33. A residual variance
below 1% of its occasion’s variance, without a class sitting on one
value, is no longer reported as a collapse; one at the estimation floor
still is. Models with equal variances across classes, and categorical,
count and ordinal models, are unchanged.

### `blrt()` accepts sampling weights and a survey design

[`blrt()`](https://pdvalencia.github.io/mixtureEM/reference/blrt.md)
used to refuse a comparison fitted with sampling weights, `strata` or
`cluster`, because its observed statistic is then a pseudo-likelihood
ratio that the design inflates, while its bootstrap replicates are
simple random samples that carry no such inflation. It now fits the
replicates as the simple random samples they are and multiplies each
replicate statistic by the null model’s generalized design effect,
tr(A⁻¹B)/p (Satorra & Bentler, 1988; Asparouhov, 2005), which puts the
reference distribution on the observed statistic’s scale. The result
carries `scaled` and `scaling_factor`, and
[`print()`](https://rdrr.io/r/base/print.html) reports the factor.

The null model’s factor is used rather than the alternative’s or the
two-model difference factor, because under the null the alternative’s
extra class is noise and both of those inherit its instability. On ten
simulated two-class data sets with informative weights, half of them
clustered, the rescaled null came within about 10% of the true null
distribution of the weighted statistic at its 95th percentile and gave
p-values off by 0.04 on average, against 35% short and 0.24 unscaled;
the difference factor was off by up to 92%. The corrected test is still
slightly liberal. A model whose design effect cannot be computed, such
as a growth model, is still refused, and frequency weights are not
rescaled. Unweighted results do not change.

### Fixed: step-3 standard errors under frequency weights treated each row as one case

With `weight_type = "frequency"`, where a weight of 3 says the row
stands for three identical cases, the sandwich standard errors of a
step-3 class regression or distal outcome (categorical, continuous, or a
joint model) used the sampling-weight meat Σ wᵢ² sᵢ sᵢ′. Three cases
carry three independent scores, so the meat is now Σ wᵢ sᵢ sᵢ′, and the
small-sample factor N / (N - 1) counts the cases rather than the rows. A
frequency-weighted fit now gives the same standard errors as the
unweighted fit of the data expanded to one row per case. On five
simulated data sets with counts of 1 to 5 the old standard errors were
1.5 to 2.1 times too large. Sampling-weighted and unweighted fits, and
every point estimate, are unchanged.

### Fixed: a weighted categorical distal’s robust standard errors ignored the weights

The ML-corrected step 3 of a lone categorical distal outcome, fitted
with unequal sampling weights, built its sandwich with weighted
curvature but unweighted case scores. The meat is now the
sampling-weight form Σ wᵢ² sᵢ sᵢ′, the one the continuous and joint step
3 already used, and a case deleted for a missing outcome covariate still
contributes nothing. On five simulated data sets with lognormal weights
the old standard errors were 5-65% too small, the largest gap where the
weights depended on the class. Unweighted fits and point estimates do
not change.

### Fixed: `lta_covariate_summary()` printed too-small standard errors on a one-step fit

On a one-step latent transition model with predictors, the coefficient
table of
[`lta_covariate_summary()`](https://pdvalencia.github.io/mixtureEM/reference/lta_covariate_summary.md)
took its standard errors from the M-step’s curvature of the regression
alone. That curvature treats each case’s latent statuses as if they were
observed, so it leaves out the information lost by not seeing them, and
the standard errors it gave were 30-46% too small on a four-status,
two-occasion model with one predictor. The table now reads the fit’s own
covariance matrix, `$se$vcov`, the observed information of the whole
model, exactly as two- and three-step fits already did. Estimates do not
change; the printed standard errors, z values and p-values do. A fit
made with `standard_errors = FALSE` still falls back to the M-step’s
curvature.

### Classifying new cases

[`predict()`](https://rdrr.io/r/stats/predict.html) is new for models
from
[`fit_mixture()`](https://pdvalencia.github.io/mixtureEM/reference/fit_mixture.md).
Given cases that were not in the estimation sample, it returns their
modal class or posterior class probabilities at the fitted parameters,
in the format
[`class_assignments()`](https://pdvalencia.github.io/mixtureEM/reference/class_assignments.md)
uses: the E-step of the fitted model applied to new rows, which Vermunt
and Magidson (2025) show is exactly a logistic scoring equation for the
standard emissions. Indicators are matched by name and coded by the
levels the model was fitted with, so a factor whose levels arrive in
another order is coded correctly and a level the model never saw is an
error; the same holds for a factor or character predictor, whose unseen
level would otherwise be scored as the reference level. A missing answer
drops out of that case’s likelihood; a case missing every indicator, or
a predictor the model needs, gets `NA`. A model with predictors uses the
fitted class-membership regression at the new case’s predictors; a
distal outcome is never used. On the estimation sample of a one-step
model the result equals
[`class_assignments()`](https://pdvalencia.github.io/mixtureEM/reference/class_assignments.md)
exactly, and held-out posteriors with missing answers and a predictor
reproduce independently computed values at the same parameters to 1e-8.
Latent transition models, growth models fitted from long data,
multiple-group models and models with direct effects on items are not
covered and are refused. No estimate changes.

### Simulating data from a fitted model

[`simulate()`](https://rdrr.io/r/stats/simulate.html) is new for models
from
[`fit_mixture()`](https://pdvalencia.github.io/mixtureEM/reference/fit_mixture.md),
[`fit_lcga()`](https://pdvalencia.github.io/mixtureEM/reference/fit_lcga.md)
and
[`fit_gmm()`](https://pdvalencia.github.io/mixtureEM/reference/fit_gmm.md).
It draws `nsim` data sets of `n` cases from the fitted measurement model
taken as the truth, each with its drawn classes attached, under the seed
contract of
[`stats::simulate()`](https://rdrr.io/r/stats/simulate.html): binary,
categorical, count, continuous and mixed indicators, LCGA trajectories,
and growth mixtures with their within-class covariance. A model with
predictors draws each case’s class from its fitted membership
probabilities at the observed predictors, so the data sets keep the
estimation sample’s size. Refitting to the draws is the Monte Carlo
route to a sample-size question. In 100 data sets of 1500 cases from a
three-class binary model, the average refitted estimate of every
parameter agrees with an independent Monte Carlo run from the same
population within 2.4 Monte Carlo standard errors. Distal outcomes are
not simulated; latent transition, multiple-group and direct-effect
models are refused. No estimate changes.

### Merging fitted classes into clusters

[`merge_classes()`](https://pdvalencia.github.io/mixtureEM/reference/merge_classes.md)
is new. Given a fitted model, it combines its classes two at a time, at
each step joining the pair whose union removes the most classification
entropy (Baudry, Raftery, Celeux, Lo & Gottardo, 2010), and returns the
whole path from the fitted number of classes down to one: which classes
were joined, the merged posterior probabilities, and the entropy at
every K, with a plot of it. This is the reading for a solution in which
several classes describe one non-normally shaped group. Nothing is
refitted, so the likelihood and every parameter are those of the fit at
every K, and no number of clusters is chosen: which classes belong
together is the analyst’s call (Hennig, 2010). It works on every
measurement model
[`fit_mixture()`](https://pdvalencia.github.io/mixtureEM/reference/fit_mixture.md)
fits; latent statuses from
[`fit_lta()`](https://pdvalencia.github.io/mixtureEM/reference/fit_lta.md)
are not merged. No estimate changes.

### How far apart the classes are, and what modal assignment costs

[`classification_diagnostics()`](https://pdvalencia.github.io/mixtureEM/reference/classification_diagnostics.md)
prints and returns three new measurements, each with no threshold
attached. For an all-continuous model, `separation` is the Mahalanobis
distance between every pair of class means against the pooled
within-class variance, with the smallest distance as its `"min"`
attribute: the quantity class-enumeration power depends on (Tein, Coxe &
Cham, 2013), which entropy does not measure. `profile_shift` gives each
class’s indicator means over its modally assigned cases minus the
posterior-weighted means, for continuous and binary indicators: what
exporting a modal class variable does to the profiles. For a fit with a
structural model attached by the ML three-step, `class_shift` counts and
cross-tabulates the cases whose modal class differs between the
measurement model and step 3.
[`report_methods()`](https://pdvalencia.github.io/mixtureEM/reference/report_methods.md)
quotes the smallest separation and the number of cases moved. No
estimate changes.

### The methods paragraph and the GRoLTS checklist, written from the fit

[`report_methods()`](https://pdvalencia.github.io/mixtureEM/reference/report_methods.md)
is new. Given a fitted model, or a comparison from
[`compare_mixtures()`](https://pdvalencia.github.io/mixtureEM/reference/compare_mixtures.md)
or
[`compare_longitudinal()`](https://pdvalencia.github.io/mixtureEM/reference/compare_longitudinal.md),
it returns the paragraphs a methods section needs: the sample analysed
and any cases removed, the indicators, the estimator and its priors, the
random starts and whether the best log-likelihood was replicated, the
missing data, the fit indices, classification quality, any structural
model by its literature name, and the line of R that refits the model.
For a comparison it adds the enumeration: the range of K, whether the
one-class model was included, and which K had the lowest BIC. Citations
come back as an attribute and print once at the end.

[`grolts_report()`](https://pdvalencia.github.io/mixtureEM/reference/grolts_report.md)
is new. For a
[`fit_gmm()`](https://pdvalencia.github.io/mixtureEM/reference/fit_gmm.md)
or
[`fit_lcga()`](https://pdvalencia.github.io/mixtureEM/reference/fit_lcga.md)
model, or a comparison of them, it walks the 21 items of the GRoLTS
checklist (van de Schoot et al., 2017) and sorts each into answered from
the fit, you must supply, or not applicable. It prints no score.

Neither function computes a new number: every value they quote is the
one [`print()`](https://rdrr.io/r/base/print.html),
[`summary()`](https://rdrr.io/r/base/summary.html) or the comparison
table already shows. Fitted models and comparisons now store the call
that made them (`$call`) and, for the fitting functions,
`$random_state`, which the reports quote; no estimate changes.
[`vignette("reporting")`](https://pdvalencia.github.io/mixtureEM/articles/reporting.md)
walks one example through both.

### Standard errors on the measurement parameters, and error bars on the profile bar chart

[`measurement_estimates()`](https://pdvalencia.github.io/mixtureEM/reference/measurement_estimates.md)
is new. It returns the item probabilities, class means and variances,
count rates and class-size logits of a
[`fit_mixture()`](https://pdvalencia.github.io/mixtureEM/reference/fit_mixture.md)
model, each with a standard error, z statistic and p-value, from the
same three estimators
[`growth_estimates()`](https://pdvalencia.github.io/mixtureEM/reference/growth_estimates.md)
offers (`"robust"`, the default, `"hessian"` and `"opg"`) and in the
column layout
[`measurement_summary()`](https://pdvalencia.github.io/mixtureEM/reference/measurement_summary.md)
returns. A probability that has run to 0 or 1 is flagged in a `boundary`
column, with one message naming the count; one whose logit has passed
±15 is held fixed, so it no longer leaves the whole information matrix
singular and every other standard error `NA`.

`plot(fit, type = "bar", error_bars = TRUE)` draws a confidence interval
(`level`, default 0.95) on each bar of the standardized profile chart:
the class mean’s standard error divided by the bar’s own denominator.
Off by default; the chart is unchanged unless asked.

The estimates maximise the likelihood plus the default prior
(`bayes_constants`), so the standard errors are that penalised
objective’s, the rule the class regression and
[`fit_lta()`](https://pdvalencia.github.io/mixtureEM/reference/fit_lta.md)
already follow: the prior’s curvature enters the information, and the
sandwich’s middle term as well, taken there on each parameter’s natural
scale (logits, log rates, precision for a variance), so that the
sandwich reduces to the observed-information estimator when the model
holds. With `bayes_constants = 0` they are the textbook likelihood
standard errors: with well-separated classes a class mean’s reproduces
`sd / sqrt(n_k)` and a variance’s `var * sqrt(2 / n_k)`. At the default
prior the difference from the likelihood-only standard errors is small,
about 0.3% on simulated binary items at n = 200 and up to 2% on
class-specific variances. No existing estimate, standard error or plot
changes.

### `fit_lta()`’s robust standard errors with continuous items

`fit_lta(standard_errors = "robust")` now takes the same natural scale
in its sandwich’s middle term: with continuous items, the variance
prior’s curvature is taken on the precision rather than on the log
standard deviation the fit is packed on. At the default prior this moves
the robust standard errors of the item variances, and through them the
rest slightly, by up to 0.4% on a three-status, three-occasion model at
N = 800 and up to about 2% on a small status. Binary, ordinal and count
items, the default standard errors, and every fit with
`bayes_constants$variances = 0` are unchanged.

### `print()` says when the best solution rests on a single case

The search reported which maximum it found and how many starts reached
it, but not whether that maximum was held up by one observation. Every
converged start is now also scored with its single best-fitted case
removed (Seo & Lindsay’s 2010 1-deleted log-likelihood, on the penalised
scale the search ranks on), and when another start beats the reported
one on that score [`print()`](https://rdrr.io/r/base/print.html) adds a
`Spike check` line. The three values are in `$metrics` as `kdel_ll`,
`kdel_best` and `kdel_disagrees`, for
[`fit_mixture()`](https://pdvalencia.github.io/mixtureEM/reference/fit_mixture.md),
[`fit_gmm()`](https://pdvalencia.github.io/mixtureEM/reference/fit_gmm.md),
[`fit_lcga()`](https://pdvalencia.github.io/mixtureEM/reference/fit_lcga.md),
[`fit_rmlca()`](https://pdvalencia.github.io/mixtureEM/reference/fit_rmlca.md)
and
[`fit_lta()`](https://pdvalencia.github.io/mixtureEM/reference/fit_lta.md).
No estimate, log-likelihood, standard error or fit index changes on any
fit: the check is reported alongside the results and is never used to
select them.

### Why the default comparison table looks the way it does

[`?print.mixture_comparison`](https://pdvalencia.github.io/mixtureEM/reference/print.mixture_comparison.md),
[`?compare_mixtures`](https://pdvalencia.github.io/mixtureEM/reference/compare_mixtures.md)
and
[`vignette("class_enumeration")`](https://pdvalencia.github.io/mixtureEM/articles/class_enumeration.md)
now give the evidence for the short default view: in Arch and
Nylund-Gibson’s (2026) simulation BIC and CAIC were the reliable
indices, AWE the weakest, VLMR unreliable on its own, and the
correct-model probability a restatement of BIC.
[`?add_covariates`](https://pdvalencia.github.io/mixtureEM/reference/add_covariates.md)
gives the same study’s case for counting classes before adding
covariates, with the caveat that every simulated population had
well-separated classes. Documentation only; no number changes.

### `summary()` says how many starts found the solution

[`print()`](https://rdrr.io/r/base/print.html) has long shown how many
random starts reached the reported maximum, Hipp & Bauer’s (2006) check
that a solution found once may not be the best one.
[`summary()`](https://rdrr.io/r/base/summary.html) on a
[`fit_mixture()`](https://pdvalencia.github.io/mixtureEM/reference/fit_mixture.md)-family
model or on
[`fit_lta()`](https://pdvalencia.github.io/mixtureEM/reference/fit_lta.md)
now prints the same line, with the same advice when the maximum was
found only once, so a reader who goes straight to the structural
parameters sees it too. On a three-step transition model the count is
step 1’s, as in [`print()`](https://rdrr.io/r/base/print.html). Nothing
is estimated differently and no number changes.

### Class contrasts on a one-step growth outcome carry the covariance of the means

[`outcome_contrasts()`](https://pdvalencia.github.io/mixtureEM/reference/outcome_contrasts.md)
on a continuous outcome fitted inside
[`fit_gmm()`](https://pdvalencia.github.io/mixtureEM/reference/fit_gmm.md)
or
[`fit_lcga()`](https://pdvalencia.github.io/mixtureEM/reference/fit_lcga.md)
with `n_steps = 1` treated the class means as independent, because only
the step-3 corrections store their covariance. The one-step model’s
joint sandwich (`growth_estimates(se = "robust")`) covers the means
already, and the effect sizes used it; the raw differences now use it
too, and the printed method says so. On the ex8 data with GHP4F as the
outcome the smallest pair’s standard error moves from .342 to .370.
Estimates do not change, nor do BCH, ML step-3 or effect-size results.

### ML step-3 standard errors of a continuous outcome with covariates

`add_outcome(correction = "ML")` with a continuous outcome and
`covariates` took its standard errors from the step-3 M-step, which
treats every case’s class weights and the class sizes as known. Step 3
estimates the sizes and the outcome regression together, so the standard
errors now come from the sandwich over both, as they already did for an
outcome without covariates (`se = "hessian"` gives the inverse observed
information instead). On the ex8 data with GHP4F regressed on FEP1, the
class-specific intercept and slope standard errors widen by 1% to 9%,
from .2595 / .5932 / .7018 to .2629 / .6334 / .7679 for the intercepts.
Estimates and log-likelihoods do not change, and neither do the BCH and
one-step fits.

### Transition models with covariates report case-weighted transitions

With `predictors_initial` or `predictors_transition`,
[`fit_lta()`](https://pdvalencia.github.io/mixtureEM/reference/fit_lta.md)
reported each row of its transition matrices as the plain average of the
cases’ own rows, and its prevalences after occasion 1 as the occasion-1
prevalences carried through those averages. Neither described the cases
in the data: row k averaged over every case, including those very
unlikely to be in status k, and the prevalences multiplied averages
instead of averaging each case’s own path. Row k is now weighted by each
case’s model-implied probability of being in status k at the start of
the interval, so it is the transition probability among the cases in
status k, and the prevalences are the cases’ own prevalences averaged.
On simulated data with a strong binary covariate the old rule reported a
stay probability of .822 where the case-weighted value is .897, and an
occasion-3 prevalence of .491 where the cases average .434. The new
values agree with the case-averaged sizes and transition probabilities
computed directly from the fitted model.

This changes
[`transition_matrix()`](https://pdvalencia.github.io/mixtureEM/reference/transition_matrix.md),
`$tau`, `$prevalences` and the printed tables of single-class transition
models with covariates. Estimates, standard errors and log-likelihoods
do not change, nor do models without covariates. Mover-stayer and other
several-class models keep the plain average for now.

### Two- and three-step transition models leave out cases missing a covariate

`fit_lta(n_steps = 2)` and `n_steps = 3` completed a missing
`predictors_initial` or `predictors_transition` value with its mean.
Under the default `missing_predictors = "listwise"` they now keep such a
case in step 1, where its responses shape the measurement model and the
classification-error tables, and give it weight zero in the step that
fits the initial-status and transition regressions, with a message
saying how many cases that was. The case keeps its step-1 posterior.
This covers the ML three-step under modal and proportional assignment,
its corrected standard errors (whose step-1 term still counts every
case) and the BCH path weights. A missing `predictors_items` value is
still completed.

Every two- or three-step transition model fitted to data with a missing
covariate moves: the number of cases in the structural step, its
estimates, standard errors and log-likelihood. Step 1 does not change.
On one example with 230 of 3,061 cases missing the covariate, the
structural step now uses 2,831 cases and the step-3 log-likelihood of
the modal three-step moves from -7539.026 on 3,061 cases to -6966.407 on
2,831. `missing_predictors = "mean"` restores the previous numbers, and
fits with complete covariates do not change.

### Cases missing an outcome covariate are left out too

The listwise rule for class predictors (below) now covers the covariates
of a distal outcome and of a latent transition model.
[`add_outcome()`](https://pdvalencia.github.io/mixtureEM/reference/add_outcome.md)
and
[`fit_lta()`](https://pdvalencia.github.io/mixtureEM/reference/fit_lta.md)
gain `missing_predictors = c("listwise", "mean")`, which in
[`fit_lta()`](https://pdvalencia.github.io/mixtureEM/reference/fit_lta.md)
covers all four covariate arguments, and
[`fit_mixture()`](https://pdvalencia.github.io/mixtureEM/reference/fit_mixture.md)’s
argument of that name now covers `outcome_covariates` as well. A
stepwise fit keeps a case missing a covariate in step 1 and in the
classification-error table and leaves it out of step 3; a one-step fit
drops it whole, including one kept only for its observed outcome. A
missing outcome is still not a reason to delete a case. The two- and
three-step
[`fit_lta()`](https://pdvalencia.github.io/mixtureEM/reference/fit_lta.md)
follow the stepwise rule (next section).

The evidence is a simulation of an outcome regressed on the class and a
covariate, and of a transition regressed on a covariate, with the
covariate missing completely at random, more often in one class, or more
often at high values. Listwise deletion was unbiased in every condition;
the mean fill was biased whenever missingness depended on the covariate
or the class, by up to 0.41 in an outcome intercept and by about 45% in
a transition slope. Its one cost is fewer cases, which in a sparse
transition cell occasionally gives a runaway estimate. Every outcome or
transition model fitted to data with a missing covariate moves: its
sample size, estimates, standard errors and log-likelihood.
`missing_predictors = "mean"` restores the previous numbers.

### The joint step-3 model no longer fills in a missing outcome

`add_outcome(predictors = )` completed its data before fitting as though
every column were a covariate, so a case missing the distal outcome was
given a value predicted from the class predictors and fitted as if it
had been observed. It now contributes only its class-regression term, as
the same outcome does without `predictors`. Joint fits with a missing
outcome move. In one example with 20 such cases among 419, the two
smaller classes’ outcome means moved from 2.720 and 3.109 to 2.759 and
3.286, the shared variance from 1.57 to 1.64, and the step-3
log-likelihood by 24, almost all of it the terms the filled-in values
had added.

### `outcome_contrasts()` reports effect sizes

`effect_size = TRUE` adds Cohen’s d for each contrast of a continuous
outcome, dividing by the average of the two class variances, and prints
the standardized LTB-ω of Lanza, Tan and Bray (2013) for the classes as
a whole; the raw ω, in outcome units, is in the `omega` attribute. Each
comes with a delta-method standard error and interval taken from the
joint covariance of the class sizes, means and variances. That
covariance is available for a one-step
[`fit_gmm()`](https://pdvalencia.github.io/mixtureEM/reference/fit_gmm.md)
or
[`fit_lcga()`](https://pdvalencia.github.io/mixtureEM/reference/fit_lcga.md)
outcome and for `add_outcome(correction = "ML")`, which now keeps it;
other outcome models say the effect sizes are not available. The default
is `FALSE`, and no estimate, standard error or p-value already reported
changes.

### `outcome_contrasts()` offers the Benjamini-Hochberg adjustment

`adjust = "BH"` controls the false discovery rate across the reported
contrasts, beside the family-wise `"holm"` and `"bonferroni"`. The
default stays `"none"`. A new help section, “Choosing an adjustment”,
says which guarantee each one gives and when each fits. No estimate or
unadjusted p-value changes.

### Cases missing a class predictor are left out of the class regression

[`add_covariates()`](https://pdvalencia.github.io/mixtureEM/reference/add_covariates.md)
and `fit_mixture(predictors = )` gain
`missing_predictors = c("listwise", "mean")`, and the default is now
listwise deletion, with a message saying how many cases were dropped. A
stepwise fit keeps such a case in step 1 and in the classification-error
table, where its indicators are as informative as anyone’s, and leaves
it out of the regression of class on the predictors only; it keeps its
measurement-model class probabilities. A one-step fit drops the case
whole. `missing_predictors = "mean"` restores the previous rule, which
completed the missing values under the class-invariant Gaussian marginal
of the predictors (for one predictor, its mean).

The reason is bias. In a simulation where a predictor was more often
missing when its value was high, the mean fill shrank the small class’s
slope by 20-28%, and the shrinkage did not fall with the sample size;
listwise deletion was unbiased there and tied with the best rule on bias
across all twelve conditions. When missingness is unrelated to anything
the two agree. Every class-membership regression fitted to data with a
missing predictor moves: its coefficients, its standard errors and its
step-3 log-likelihood, which now sums over the cases the regression
used. Fits with complete predictors do not change. Distal-outcome and
[`fit_lta()`](https://pdvalencia.github.io/mixtureEM/reference/fit_lta.md)
covariates follow the same rule since a later change (above).

### A one-step distal outcome keeps the cases that observe only the outcome

In a one-step fit with an `outcome`
(`fit_mixture(outcome = , n_steps = 1)`, and so
[`fit_gmm()`](https://pdvalencia.github.io/mixtureEM/reference/fit_gmm.md)),
a case with no observed indicator but an observed outcome is now kept.
The outcome is part of the joint likelihood, so such a case contributes
the log of its outcome’s mixture density over the classes, and dropping
it is not neutral: when the indicators go missing for reasons related to
the outcome (a participant who leaves the study because their outcome is
high), dropping those cases biases the class means of the outcome. In a
simulation where about one case in eight lost every indicator, more
often when the outcome was high, the high class’s mean was 0.22 too low
with those cases dropped and unbiased with them kept. Every one-step
distal fit on data with such cases moves: its sample size,
log-likelihood and estimates. A case with neither indicators nor outcome
is still dropped, as are such cases in a stepwise fit, whose first step
has no class to give them.

### A categorical distal outcome’s class sizes are estimated in ML step 3

`add_outcome(correction = "ML")` on a categorical outcome now estimates
the class proportions in step 3 together with the outcome probabilities,
as the continuous outcome already did (Vermunt, 2010). The proportions
used to be held at the shares of the assigned classes. The difference is
negligible when the classes are well separated and matters when they are
not: in a simulation with weak separation the small class’s outcome
probability was 0.074 too high at n = 400 under the old rule and 0.036
under the new one. Every `correction = "ML"` fit of a categorical
outcome moves, slightly, and its standard errors now count the class
proportions as estimated.

### The profile plot’s legend and footnote stay on the device

[`plot()`](https://rdrr.io/r/graphics/plot.default.html) of a fitted
model no longer lets a long-labelled legend take more than about two
fifths of the figure (its text shrinks instead), sizes the bottom margin
from the measured width of the item names, and wraps the pooled-shares
footnote of a multiple-group fit to the figure width rather than cutting
it off.

### BCH class regressions and categorical outcomes report the case-clustered sandwich

Under `correction = "BCH"`, `se = "robust"` and `se = "hessian"` on a
class regression
([`add_covariates()`](https://pdvalencia.github.io/mixtureEM/reference/add_covariates.md))
or on a categorical outcome fitted without `predictors` now report the
sandwich clustered on the case, as a BCH model with `predictors` and a
continuous BCH outcome already did. They used to report the Hessian of
the weighted M-step, which counts every case fully in every class: in
simulation those standard errors ran 18-32% below the spread of the
estimates for covariate coefficients and 8-16% below for an outcome’s
logits. The standard errors grow accordingly; the estimates do not move,
and neither does the default `se = "corrected"`, which already started
from the sandwich. The printed estimator line now says “Case-clustered
sandwich”.

### A covariate model with the latent prior off is fitted by plain ML throughout

With `bayes_constants = list(latent = 0)`, the class regression of a
cross-sectional covariate model no longer adds a small guard observation
per class at the covariate means, which had entered the likelihood being
maximised. Every M-step now climbs the plain likelihood, as the latent
transition model’s covariate M-steps already did. Final estimates move
by at most a few thousandths, and usually not at all, because the
default convergence finish already ended on the plain maximum. The VLMR
test, which refits its own models, moves in the second decimal of its
reference mean. Fits with the default prior are unchanged.

### A continuous distal outcome’s class sizes are estimated in ML step 3

`add_outcome(correction = "ML")` on a continuous outcome now estimates
the class proportions in step 3 together with the outcome’s means and
variances, as the bias-adjusted three-step estimator defines them
(Vermunt, 2010). Until now the ML step 3 for a continuous outcome took
every class to be the same size, which pulls ambiguous cases toward the
small classes: with one large and two small classes, the class means of
a well-separated example were off by about 0.1 in every class. Every
`correction = "ML"` fit of a continuous outcome, with or without
`covariates`, therefore moves, as does the one-call
`fit_mixture(outcome = , n_steps = 3, correction = "ML")`. `"BCH"`, the
one-step and two-step estimators, and a categorical outcome are
unchanged.

The standard errors of a continuous outcome’s class means without
`covariates`, under ML, now come from the step-3 likelihood with the
class sizes, means and variances estimated together: the sandwich by
default, the inverse observed information with `se = "hessian"`. The
previous ones held every case’s class weights fixed, which understates
them, and the omnibus and pairwise tests now use the full covariance of
the means rather than treating them as independent.

### One shared variance for a continuous distal outcome, by default

A continuous distal outcome without `covariates` now has one variance
shared by the classes, as it already had with them.
`add_outcome(variances = )` applies with or without `covariates`, and
[`fit_mixture()`](https://pdvalencia.github.io/mixtureEM/reference/fit_mixture.md)
(so
[`fit_gmm()`](https://pdvalencia.github.io/mixtureEM/reference/fit_gmm.md))
gains `outcome_variances` for the one-step model. Set `"class_specific"`
for one variance per class, the previous behaviour without covariates.
One variance is the more stable estimate when a class is small, because
it pools every case; one per class is the better description when the
classes really do differ in spread, and the two can be compared by their
BIC.

This changes the default fit of every continuous outcome without
covariates (BCH, ML and one-step): the variances, the number of
parameters (K - 1 fewer), the log-likelihood and information criteria of
a one-step fit, the ML class means, and the standard errors and tests
that depend on the variances. BCH class means do not change.
`variances = "class_specific"` (`outcome_variances = "class_specific"`
in one step) restores the previous numbers, apart from the ML step-3
change above.

[`growth_estimates()`](https://pdvalencia.github.io/mixtureEM/reference/growth_estimates.md)
on a one-step
[`fit_gmm()`](https://pdvalencia.github.io/mixtureEM/reference/fit_gmm.md)
with a continuous outcome now reports the outcome’s class means and
variance (`"outcome_mean"`, `"outcome_variance"`), so
[`wald_test()`](https://pdvalencia.github.io/mixtureEM/reference/wald_test.md)
can test whether the classes differ on the outcome,
e.g. `list(c("outcome_mean[y, 1]", "outcome_mean[y, 2]"))`.

### `wald_test()`: Wald tests of linear constraints

The new
[`wald_test()`](https://pdvalencia.github.io/mixtureEM/reference/wald_test.md)
tests user-stated linear equality constraints on a fitted model’s
parameters without refitting under them: that a growth-factor mean is
the same in every class, that two classes share a slope variance, that a
covariate coefficient takes a stated value. Parameters are named by the
labels
[`growth_estimates()`](https://pdvalencia.github.io/mixtureEM/reference/growth_estimates.md)
reports for a
[`fit_gmm()`](https://pdvalencia.github.io/mixtureEM/reference/fit_gmm.md)
or
[`fit_lcga()`](https://pdvalencia.github.io/mixtureEM/reference/fit_lcga.md)
fit (`"growth_mean[intercept, 1]"`) and by the names of
[`vcov()`](https://rdrr.io/r/stats/vcov.html) for a covariate model
(`"Class 2:age"`). Constraints are a list of label pairs, meaning
equality, or of named weight vectors, or a matrix with labels as column
names. On growth models the covariance is
[`growth_estimates()`](https://pdvalencia.github.io/mixtureEM/reference/growth_estimates.md)’s,
robust by default. On a covariate model, setting all of one covariate’s
coefficients to zero gives the statistic
[`analytical_wald_test()`](https://pdvalencia.github.io/mixtureEM/reference/analytical_wald_test.md)
reports. No existing number changes.

### `fit_lcga()`’s priors follow `bayes_constants`

Each
[`fit_lcga()`](https://pdvalencia.github.io/mixtureEM/reference/fit_lcga.md)
family now carries the same kind of prior the package’s cross-sectional
emissions do, and each is switched by its own `bayes_constants` entry. A
binomial outcome gets the Dirichlet prior of Galindo-Garre and Vermunt
(2006), `categorical / K` pseudo-cases per class spread evenly over the
observed occasions and centred on the proportion pooled over all
observed records. A Poisson outcome gets a gamma prior adding
`poisson / K` events per class at the pooled rate. A Gaussian outcome
has no prior on its trajectory coefficients any more; its residual
variances get the inverse-gamma prior the cross-sectional Gaussian
emissions use, `variances / K` pseudo-observations one pooled standard
deviation from the class mean, which keeps a class from collapsing onto
its own mean. Setting the relevant constant (or all four) to zero gives
plain maximum likelihood.

Until now
[`fit_lcga()`](https://pdvalencia.github.io/mixtureEM/reference/fit_lcga.md)
used one fixed prior for all three families that no constant could
reach: it was centred on each occasion’s own mean, carried `1 / K`
pseudo-cases at every occasion, so it grew with the number of occasions,
and on a Gaussian outcome it pulled the trajectory coefficients too.
Default
[`fit_lcga()`](https://pdvalencia.github.io/mixtureEM/reference/fit_lcga.md)
estimates and log-likelihoods therefore move for every family. The moves
are small at moderate sample sizes: on a 436-case binary example the
default fit’s log-likelihood moved by 0.006.

### Corrected step-3 standard errors on a growth step 1

A three-step covariate model on a
[`fit_gmm()`](https://pdvalencia.github.io/mixtureEM/reference/fit_gmm.md)
or
[`fit_lcga()`](https://pdvalencia.github.io/mixtureEM/reference/fit_lcga.md)
step 1 now carries the step-1 term of the corrected standard errors
(`se = "corrected"`, the default): the uncertainty in the trajectory
classes is passed through to the class-prediction coefficients, as it
already was for every other measurement model. Until now these fits
warned and reported the step-3 sandwich, which treats the classes as
known, so their corrected standard errors grow; on simulated two-class
growth data the intercept’s grew by up to a quarter and the slope’s by
about one percent. `se = "robust"` and `se = "hessian"` are unchanged,
and so are the estimates. A two-step fit on a growth step 1 still
reports step 2’s observed information with a warning, and the weighted
likelihood-ratio scaling is still not computed for growth models.

### A shorter model-comparison table, with a print method

[`compare_mixtures()`](https://pdvalencia.github.io/mixtureEM/reference/compare_mixtures.md)
and
[`compare_longitudinal()`](https://pdvalencia.github.io/mixtureEM/reference/compare_longitudinal.md)
now print their table through
[`print.mixture_comparison()`](https://pdvalencia.github.io/mixtureEM/reference/print.mixture_comparison.md),
which shows by default the columns with the strongest record for
choosing the number of classes: the log-likelihood, the parameter count,
BIC, SABIC, AIC3, entropy, and the VLMR p-values when they were
requested. The table fits one screen. `print(x, columns = "all")` adds
AIC, CAIC, AWE, ICL, BF and cmP. A maximum reached by only one start is
marked `*` on its log-likelihood, with the advice in a footnote, instead
of taking a column. BF is printed as `> 100` or `< 0.1` beyond the bands
it is read on, and to two decimals between them, rather than in
scientific notation; cmP below 0.001 is printed as `< 0.001`.

The returned object is unchanged, and `fit_table` keeps every column at
full precision. Both functions now return it invisibly after printing,
so an unassigned call no longer prints the raw list after the table, and
the table can be shown again with
[`print()`](https://rdrr.io/r/base/print.html) without refitting.

### Latent transition standard errors come from the observed information, priors included

[`fit_lta()`](https://pdvalencia.github.io/mixtureEM/reference/fit_lta.md)’s
default standard errors used to be the inverse outer product of the case
scores, and both they and `standard_errors = "robust"` left out the
priors the estimates are fitted with. The default is now the inverse
observed information of the objective the fit maximises, the
log-likelihood plus the priors set by `smoothing` and `bayes_constants`;
`"robust"` is the sandwich around that curvature with the prior’s
curvature taken out of its middle term, and so is the default under
`strata` or `cluster`. The two-step’s step-2 variance carries the
structural prior’s curvature as well, and its step-1 variance is step
1’s new default. The observed information is built from the analytic
scores, so it costs two passes over the data per free parameter.
`$se$method` names the estimator. Models whose parameters cannot all be
put on an unconstrained scale (nominal, count or mixed indicators) keep
the outer-product estimator.

**Numbers move** for every one-step and two-step latent transition fit
that computes standard errors. The outer-product estimator is unreliable
for a parameter near the boundary: on a simulated design with a
transition of 0.002 it gave that transition a standard error of 0.88,
against 0.006 now. On simulated designs the median change was 0.3 to 0.6
percent at n = 2000 and 1.4 to 12 percent at n = 120 to 500, the largest
on parameters near the boundary. Fits with every prior off and
`standard_errors = "robust"` are unchanged.

The curvature of the prior, and the step-2 and step-3 curvature of the
two-step and three-step fits, are taken by central differences on a
relative step of 2e-4 rather than 1e-5. At 1e-5 a second difference is
mostly rounding error, which differs between platforms; the robust
sandwich magnifies it, and on some platforms two routes to the same
standard error disagreed by more than one percent. On the test designs
the change is below 0.06 percent on the platform used to measure it, and
estimates are unchanged.

### `smoothing` now reaches latent transition models with covariates

With `predictors_initial`, `predictors_transition`, or a `group` whose
`group_effects` reach the statuses, the initial status and the
transitions of
[`fit_lta()`](https://pdvalencia.github.io/mixtureEM/reference/fit_lta.md)
are multinomial logits, and `smoothing` used to have no effect on them.
They now carry the same prior as the tables they replace, spread over
the distinct covariate patterns: `smoothing / (K U)` pseudo-cases per
status and pattern for the initial status and `smoothing / (K^2 U)` per
origin, destination and pattern for each transition matrix, with `U`
distinct covariate patterns. That is the prior the class regression of
[`fit_mixture()`](https://pdvalencia.github.io/mixtureEM/reference/fit_mixture.md)
already carries. It keeps a coefficient finite where a covariate pattern
never makes a transition, which plain maximum likelihood sends to
infinity.

**Numbers move** for every latent transition fit with covariates on the
statuses and `smoothing > 0`, which is the default: one-step, two-step,
three-step, random-intercept and grouped models alike. On simulated
designs with 300 to 500 cases the probabilities moved by 2e-3 to 6.5e-3,
and a move probability in a covariate pattern holding 8 percent of the
sample by 6 percent of its value, since the prior’s mass does not grow
with a pattern’s size. At 2000 cases they moved by 3e-4. Standard errors
move by up to a few percent. `smoothing = 0` still gives plain maximum
likelihood.

### The latent transition step 3 now reaches its maximum

Step 3 of `fit_lta(n_steps = 3)` maximises its log-likelihood plus the
prior set by `smoothing`, but its stopping rule, its choice among
restarts and the check that keeps its Newton-type finish all compared
the plain log-likelihood. With the prior on, EM therefore stopped early
and the finish, which does reach the maximum, was discarded. All three
now compare the objective step 3 maximises, and step 3 ends at the
maximum (gradient below 1e-6, from as much as 0.08 before).

**Numbers move** for three-step fits with `smoothing > 0` and no
covariates on the statuses: initial-status and transition probabilities
by up to 1.4e-4, standard errors by up to 1.5e-4 relative. Fits with
covariates on the statuses, and fits with `smoothing = 0`, are
unchanged.

### Sandwich standard errors use uncentred scores

Without `strata` or `cluster`, the robust and corrected standard errors
of the class regression (three-step, two-step and joint), the
outer-product step-1 variance and the pooled distal-outcome sandwiches
now build their middle term from the uncentred case scores, as the
latent transition model’s sandwich already did. With a prior the case
scores do not sum to zero at the estimate, and centring them dropped
that part. Fits without a prior are unchanged; with one, standard errors
move by an amount of order 1/n^2.

### Three-step latent transition standard errors include the priors too

`fit_lta(n_steps = 3)` fits its initial-status and transition
probabilities with the prior set by `smoothing`, and step 1 with its
item prior as well, so both steps maximise a penalised log-likelihood.
The step-3 standard errors were computed from the plain one. They are
now the penalised objective’s: the prior’s curvature enters step 3’s
information (`$se$threestep_V2`), step 1’s information
(`$se$step1_vcov`), and, under `strata` or `cluster`, the middle of the
design-based sandwich. The fitted object records the `smoothing` both
steps used as `$threestep$smoothing`.

**Numbers move** for fits with `smoothing > 0` and no covariates on the
statuses. Standard errors fall by 0.05 percent at n = 1000 and by up to
2.5 percent at n = 400, where an initial status holds 6 percent of the
sample; the largest changes are on rare statuses and transitions near 0.
Estimates do not change. Fits with `smoothing = 0` and
`bayes_constants = list(categorical = 0)` are unchanged.

### Covariate standard errors now include the priors the estimates were fitted with

The class regression of a three-step, two-step or joint step-3 fit is
estimated with the Dirichlet prior `bayes_constants$latent`, and step 1
with its own priors, so the coefficients maximise a penalised
log-likelihood. Their standard errors were nevertheless computed from
the plain likelihood. They are now that penalised objective’s: the
prior’s curvature enters the Hessian, the sensitivity of step 3 to step
1, and the step-1 information behind `se = "corrected"`, and is
subtracted once from the middle of the sandwich. When the model holds,
the robust and Hessian standard errors now agree. The step-3 fit also
ends with a few Newton steps on the same objective, so the reported
coefficients sit at its maximum rather than where EM’s stopping rule
left them, about 1e-4 away.

**Numbers move** by O(1/n). On a three-class, seven-item binary model
with five covariates (n = 734), robust Wald statistics rise by 0.1 to
0.25 percent and corrected ones by up to 0.2 percent; coefficients move
in the fourth decimal. The effect is largest when classes are small or
an item probability is near 0 or 1, where the prior carries real
curvature. In a simulation from that model, coverage was unchanged at n
= 300 and 734, and at n = 150 the new standard errors tracked the spread
of the estimates about twice as closely. Setting
`bayes_constants = list(latent = 0)` at step 3 removes the step-3 part
of the change.

### Growth mixture models: standard errors for the growth parameters

[`growth_estimates()`](https://pdvalencia.github.io/mixtureEM/reference/growth_estimates.md)
returns every parameter of a
[`fit_gmm()`](https://pdvalencia.github.io/mixtureEM/reference/fit_gmm.md)
fit with a standard error, a z statistic and a p-value: the
growth-factor means or intercepts, the growth-factor regressions on
`growth_predictors`, the growth-factor variances and covariances, the
residual variances, the fitted trajectory and the class-size logits
(none for a single-class latent growth curve model, `n_classes = 1`).
Three estimators are offered: the sandwich (`se = "robust"`, the
default), the inverse observed information (`"hessian"`) and the inverse
outer product of the case scores (`"opg"`). They are computed from the
likelihood of the fitted model and carried to the reported scale by the
delta method. A growth-factor covariance outside the positive
semi-definite cone still gets standard errors. The standard errors are
computed on request, so nothing
[`fit_gmm()`](https://pdvalencia.github.io/mixtureEM/reference/fit_gmm.md)
reports changes.

[`growth_estimates()`](https://pdvalencia.github.io/mixtureEM/reference/growth_estimates.md)
also takes a
[`fit_lcga()`](https://pdvalencia.github.io/mixtureEM/reference/fit_lcga.md)
fit, with the same three estimators: each class’s growth coefficients on
the link scale, the residual variance for a Gaussian outcome, the fitted
trajectory on the response scale and the class-size logits.

### Growth mixture models: EM can now carry Psi past the edge of its usual range

The EM update of the growth-factor covariance Psi imputes each case’s
growth factors, so it is a sum of outer products: it could approach a
Psi with a zero eigenvalue but never cross it. When the likelihood’s
maximum lies past that edge, as it does for a small class whose growth
factors vary less than their residuals allow, a start in that basin
crept along the edge and stopped below the maximum, and the search
reported a lower solution. Once Psi reaches the edge, the M-step now
climbs the class-weighted likelihood of the repeated measures directly,
with Psi free and only each class’s covariance of the repeated measures
held positive definite. Both updates are generalised EM steps for the
same likelihood, so EM stays monotone.

**Numbers move** only on fits with a start that reached the edge. On a
simulated three-class linear model with class-specific variances (n =
450, 200 starts), the log-likelihood goes from -567.813 to -566.972, a
solution whose 1.3% class has two negative growth-factor variances. Fits
whose Psi never reached the edge are unchanged to the last digit.

### Growth mixture models: a start that ends on a degenerate spike is set aside

On an outcome with many tied scores, such as a scale with a floor, a
growth mixture model can place a class on the tied cases with no spread
left. That class’s covariance of the repeated measures becomes singular
and the likelihood grows without limit, so a start that ends there
outscored every meaningful solution and was reported, with the
collapsed-variance warning.
[`fit_gmm()`](https://pdvalencia.github.io/mixtureEM/reference/fit_gmm.md)
now counts such a start as one that did not converge and ranks and
finishes the others; the print method reports how many were set aside,
and “found by k of n starts” counts only the converged ones. Only when
every start ends on a spike is one reported, and the warning then says
so. A start is stopped as soon as it reaches a spike, instead of
creeping towards it for thousands of iterations, which makes such fits
two to five times faster without moving any number.

**Numbers move** only on fits whose reported solution was such a spike.
On a three-class linear model with four occasions and 22% of first-wave
scores at the scale floor (n = 442), the log-likelihood goes from
-489.194, a spike, to -773.443, the best admissible solution. Fits that
never met a spike are unchanged to the last digit.

### Growth mixture models: class-specific variances, and a growth-factor covariance without bounds

[`fit_gmm()`](https://pdvalencia.github.io/mixtureEM/reference/fit_gmm.md)
has a third `psi` form, `psi = "variances"`: the growth-factor variances
differ by class and the covariances between growth factors are held
equal. It sits between `"equal"` and `"free"`, and with a single random
effect it is the same model as `"free"`.

The growth-factor covariance matrix Psi is now estimated without bounds.
The likelihood depends on it only through each class’s covariance of the
repeated measures, so its maximum can lie at a Psi with a negative
variance or a correlation beyond +/-1 while every class’s covariance of
the repeated measures stays positive definite. Such a fit is now
reported as estimated, with every parameter counted, and a warning names
the class and the value, says the log-likelihood and BIC are valid, and
suggests the model change that usually removes it. A step that would
make a class’s covariance of the repeated measures singular is still
refused.

**Numbers move** wherever Psi used to stop at the edge of the admissible
region: the log-likelihood rises and the estimates move, with the
parameter count unchanged. On a two-class linear model with five
occasions and attrition (n = 436), a free Psi rises from -845.412 to
-844.148. On data with no within-class growth-factor variation the
variances now land slightly below zero, so such a fit warns that Psi is
outside its usual range instead of reporting a collapsed variance. Fits
whose Psi lies inside the admissible region do not change beyond the
last digits the optimiser controls.

The count of restarts that found the reported solution (“found by k of n
starts”) now also counts a restart that reached the point the winning
restart was finished from. Where the maximum lies outside the admissible
region, EM stops at its edge and every restart used to read as a miss.

### A BCH categorical outcome no longer runs off to minus infinity

Under `correction = "BCH"` a class can carry a negative net weight on
one category of a categorical distal outcome, since the BCH weights
themselves can be negative. The weighted log-likelihood then has no
finite maximum, and the outcome’s Newton loop walked that class’s logit
500 units further on every call until the arithmetic underflowed. On one
resampled data set the reported logit was -25998.57 and the step-3 fit
took 34 seconds, and other draws took several minutes. The coefficients
of a categorical outcome are now kept within +/-15 on the logit scale,
where the probability is within 3e-7 of 0 or 1, and a coefficient held
at that bound is left out of the Newton step so that it no longer slows
the others. The same fit now reports -15 and takes 3 seconds, and its
other coefficients agree with the previous ones to about 1e-5. A fit
with every coefficient inside the bound gives the same numbers as
before.

### Corrected standard errors for joint step-3 models, and for modal assignment

`add_outcome(predictors = , correction = "ML")` fits class predictors
and distal outcomes in one step-3 model. Its default `se = "corrected"`
used to report the step-3 sandwich alone, so it treated step 1’s
classification table as known. It now adds the step-1 term of Bakk,
Oberski and Vermunt (2014), taken over the whole joint parameter vector,
so every block’s standard errors carry step 1’s uncertainty. On the LSAY
four-class example with modal assignment, the class-membership
intercepts’ standard errors grow by a factor of about 1.8 and a class
variance’s from 14.4 to 20.5. Estimates do not change. `se = "robust"`
gives the previous numbers.

The same now holds under `correction = "BCH"`. Step 1 reaches a BCH step
3 through its case weights, so the step-1 term is taken with the weights
rebuilt from the moved posteriors and added to the case-clustered
sandwich. In a simulation of 500 data sets with moderately separated
classes, the sandwich alone put the class-membership intercept’s
standard error 13.7% below the spread of the estimates; the corrected
one is within 0.4%, and every parameter within 9.4%. The default
`se = "corrected"` standard errors of a BCH fit with `predictors`
therefore grow. Estimates do not change, and `se = "robust"` or
`"hessian"` gives the previous numbers.

A BCH model with one block, a distal outcome without `predictors` or
`add_covariates(correction = "BCH")`, is the one-block case of the same
model and now takes the same term under `se = "corrected"`. Its standard
errors used to treat step 1 as known, and a class-predictor model’s came
from the Hessian of the weighted fit, which counts each case as a full
observation in every class. In a simulation of 500 data sets with
moderately separated classes, the class-membership coefficients’
standard errors went from 18% to 32% below the spread of the estimates
to within 3.4%, and a distal outcome’s from up to 15.7% below to within
5.4%. Across a wider grid of separations (entropy R-squared .53 to .92)
and sample sizes (400 to 2,000), the 95% intervals of a lone continuous
outcome’s class means covered 93.8% to 97.6% of the time with the term
and 86.0% to 96.2% without it. The term is first-order, so with poorly
separated classes and a few hundred cases it runs wide, by up to about
20%, and the help page says so. Estimates do not change, and
`se = "robust"` or `"hessian"` gives the previous numbers.

The same term was wrong for a class-predictor model alone
([`add_covariates()`](https://pdvalencia.github.io/mixtureEM/reference/add_covariates.md),
or `fit_mixture(predictors = )`) under `assignment = "modal"` with
`correction = "ML"`. The derivative moved the assignments with step 1’s
estimates and used a proportional classification table, which is not the
likelihood the modal fit maximises. On the example above that made the
intercepts’ corrected standard errors about 20% too small. It now holds
each case’s assigned class fixed and moves only the table. Proportional
assignment, the default, gives the same numbers as before.

### `lr_test()` checks that two-step fits share their step 1

A two-step fit (`n_steps = 2`, or `add_covariates(steps = 2)`) holds the
measurement model at its step-1 estimate, so two fits nest only when
they share it.
[`lr_test()`](https://pdvalencia.github.io/mixtureEM/reference/lr_test.md)
now accepts such pairs, and its help page says so: two structural models
built on the same step-1 fit, or a class-predictor model beside that
step-1 fit. It refuses a pair that does not share the measurement model,
for instance a two-step fit beside a one-step joint fit, which it used
to difference without comment. On `ventura_leon`, the test of sex and
age against the four-class step 1 is 44.73 on 6 degrees of freedom.
Every pair the test accepted before gives the same numbers.

### The VLMR test runs on growth mixture models

`compare_mixtures(vlmr = )` reported the VLMR test as unavailable for
every growth mixture model, the kind
[`fit_gmm()`](https://pdvalencia.github.io/mixtureEM/reference/fit_gmm.md)
fits, because the growth parameters had no unconstrained representation
to differentiate. It now uses the one the Newton-type finish already
uses (the growth-factor covariance through its Cholesky factor, residual
variances as log standard deviations), which leaves the test’s reference
distribution unchanged wherever both representations exist. On a
two-class linear growth model of four math scores, 1,528 students with
missing waves, the likelihood ratio is 120.92 and the robust reference
distribution has mean 2.68 and standard deviation 3.77. Every other
model’s VLMR result is unchanged.

### Two help pages say where the defaults fall short

[`classification_diagnostics()`](https://pdvalencia.github.io/mixtureEM/reference/classification_diagnostics.md)
now says that its bootstrap interval for the class proportions can be
too narrow when item probabilities sit at 0 or 1.
[`fit_mixture()`](https://pdvalencia.github.io/mixtureEM/reference/fit_mixture.md)’s
`n_init` documentation now says that a one-step fit with a structural
model can need 50 or more starts, and that the replication count cannot
reveal a maximum no start reached. No default changes.

### The latent transition finish no longer differences its prior

The Newton-type finish that
[`fit_lta()`](https://pdvalencia.github.io/mixtureEM/reference/fit_lta.md)
runs after EM took the gradient of the prior by central differences, two
evaluations of the prior per parameter at every iteration and again for
every column of the exact curvature it switches to on a long run. It now
takes the prior’s gradient and curvature in closed form, the same terms
the L-BFGS refinement already used, and checks them once against the
differenced gradient at its starting point before relying on them. On a
simulated continuous random-intercept fit with 38 parameters and the
default priors the finish went from 50 to 19 seconds, with the same
number of iterations and the same final value. Ordinal items keep the
differenced route.

Nothing a user sees changes numerically: the finish stops where the
gradient vanishes, and the two gradients agree to about 1e-9.

### `refine_from` continues a fit with predictors

`fit_mixture(refine_from = )` stopped with an error whenever the fit had
`predictors`. In a one-step fit the donor’s covariate model never
matched a fresh one, because the donor also carries the Hessian its last
M-step stored, so the run went on with a covariate model that had no
coefficients. In a stepwise fit the first step tried to start a
covariate model before it had any covariates. Both now continue: the
donor’s coefficients are carried over, the Hessian is recomputed by the
next M-step as it always is, and a one-step fit continued with no
further iteration reports exactly the donor’s log-likelihood. Fits that
ran before are unchanged.

### A three-step ML fit runs at `max_iter = 0`

`fit_mixture(predictors = , n_steps = 3, max_iter = 0)`, with or without
`refine_from`, stopped with “object ‘W’ not found”: the step-three
posteriors were only formed inside the EM loop, which never started. One
E-step is now taken at the step-three starting values, so the fit
returns them with their posteriors and log-likelihood. Nothing changes
numerically for any `max_iter` above zero.

## mixtureEM 0.5.0

### The item prior no longer shrinks a continuous random intercept

`fit_lta(random_intercept = "continuous")` at the default
`bayes_constants` spread the item prior’s pseudo-observations evenly
over the quadrature nodes. A node far in the tail, with almost no
probability mass and so almost no data, carried as much prior as the
centre, and a pseudo-observation at the item’s marginal there says the
response does not depend on the factor. The loadings shrank, and the
transitions turned into stayers to carry the stability the factor had
lost. On data simulated with a loading of 2 and a probability of staying
in status 1 of .62 (three occasions, 500 cases, 30 nodes), the
default-prior fit gave loadings of about 1.2 and a staying probability
of .83, where the priors-off fit gave 2.02 and .57 (averages over 20
data sets). The pseudo-observations are now spread by the nodes’
quadrature masses, with the same total, and the same data sets give 1.98
and .57 at the default priors.

Continuous random-intercept fits at the default priors change, for
binary and ordinal items and with `predictors_items`. Fits with
`bayes_constants = list(categorical = 0)`, and the binary random
intercept, whose nodes are estimated classes, are unchanged.

### `refine_from` continues a random-intercept fit

A fit continued with `refine_from` from a random-intercept model took
the statuses, transitions and integrated item table from it, but drew
the intercepts (or ordinal thresholds) and loadings at random, so the
run restarted half the model. On simulated data a single iteration from
a converged donor landed 150 log-likelihood units below it. They are now
carried over, and the item table is rebuilt on the new fit’s own nodes,
so a check at a finer `n_quadrature` starts from the coarser fit’s
solution. A donor with the other kind of random intercept is refused.
Every refit from a random-intercept donor can change, since it no longer
depends on that draw.

### `refine_from` starts added predictors where the donor is

A fit continued with `refine_from` from a donor without
`predictors_initial` or `predictors_transition`, but given them itself,
fitted those regressions from zero coefficients at its first M-step.
That step does not start from the donor. When the donor’s transition
table had an empty cell, as a maximum-likelihood fit of a sparse table
often does, it could end below the donor, and the run then converged on
a worse solution than the model it nests. In one random-intercept
example the continued fit finished 22 log-likelihood units below its
donor, with every coefficient for the last transition at the box limit.
The regressions now start at the donor’s own probabilities: intercept
and origin terms from its log-ratios, every slope at zero. That example
now reaches the solution 21 units above the donor. Continued fits that
add predictors can change; other fits are unchanged.

### A random intercept’s boundary cell is a note, not a warning

A continuous random-intercept fit warned when an item logit passed ±8
that its estimates were not interpretable and its BIC could not be
compared. On simulated data with a response that never occurs in one
status, every fit the warning caught reached the maximum likelihood,
with unbiased transitions and nominal coverage. The check also flags a
response that is merely rare, when a sample happens not to contain it,
so it cannot say which kind of zero it has found.
[`print()`](https://rdrr.io/r/base/print.html) and
[`measurement_summary()`](https://pdvalencia.github.io/mixtureEM/reference/measurement_summary.md)
now carry a note that names the cells, says to read their probabilities
rather than their logits, and gives the refit that shows whether a cell
matters to the rest of the model. The fit is no longer marked degenerate
for
[`lr_test()`](https://pdvalencia.github.io/mixtureEM/reference/lr_test.md)
or the BIC line. Collapsed class variances still warn as before. The
cells are on `fit$ri_boundary`.

### One-step fits with an outcome reach their maximum, and rank on their own prior

A one-step fit with an outcome, `fit_mixture(..., outcome = )` at the
default `n_steps = 1`, ran the L-BFGS polish after EM on every restart.
The polish packs the measurement model and the class sizes and nothing
else, so it climbed the measurement likelihood alone and wrote the
result back into a model whose likelihood also carries the outcome. It
never checked whether that model had improved. Every restart was moved
off its own optimum before the restarts were ranked. On one simulated
three-class fit with a continuous outcome, a restart EM had left at
−2463.80 came back at −2493.96, with item probabilities moved by up to
0.48. The search then reported a maximum 1.31 below the one 17 of 20
restarts reach without the polish. The polish now declines every
one-step fit with a structural model, as it already did for
class-membership regressions. EM and the finish after it, which packs
the whole model, are the estimator. Binary and continuous indicators
were affected; the other emissions were never polished.

Restarts were also ranked, and EM stopped, on the log-likelihood plus
the measurement and class-size priors only. The structural model’s own
prior was left out: a categorical outcome’s pseudo-observations, a
class-membership regression’s pseudo-rows and the group-by-class prior
on prevalences held equal across groups. The finish climbs the objective
that includes it, so with default priors the search could prefer a peak
with the higher log-likelihood and the lower penalised objective. Both
now use the same objective.

On 48 simulated data sets (binary or continuous items with a continuous
or categorical outcome, and a covariate control), a 20-start fit with
priors off reached the best solution 200 restarts find on 35 of 36
outcome data sets, against 30 before. Fits with priors off and no
outcome, or with a covariate only, are unchanged to the last digit.
Median restart agreement on the outcome fits went from one or two of 20
to 18 of 20, and the fits timed back to back took a fifth to a third
less time. Fits that change are one-step fits with an outcome and binary
or continuous items, and default-prior fits with a categorical outcome,
a covariate or prevalences held equal across groups. A small number of
default-prior fits move between near-tied solutions.

### The finish takes the exact curvature when it crawls

The Newton-type finish after EM steps with the outer product of the
cases’ scores for curvature. That is cheap and serves most fits well:
they finish in ten to fifty iterations. Along a flat ridge it can serve
badly. The `mglca_yrbs` vignette’s five-class, four-group model with
every item free by group (256 parameters, default priors) shrank its
gradient by one part in a thousand per iteration, reached the iteration
cap after five and a half minutes, and stopped 0.0015 below its maximum
without saying so. A finish still running after 100 iterations now
builds the exact Hessian from the analytic gradient, as long as it is
negative definite, and takes Newton steps on it. It goes back to the
outer product if the Newton steps stop paying. That model now converges
in 104 iterations, its finish taking two minutes, and its log-likelihood
is −47528.778 (was −47528.781).

Fits whose finish converges within 100 iterations are unchanged, and so
are fits without analytic scores (growth mixtures and latent class
growth models). On simulated data across thirteen model families, the
finishes that did cross 100 iterations ended no further from their
maximum than before, and most ended closer. None was more than 20% and a
second slower, and at the median they were 2.9 times faster. Every
benchmark log-likelihood is unchanged to its printed digits.

### A group-varying item’s prior no longer grows with the number of groups

With `group =` and items free by group (`group_effects = "both"` or
`"measurement"`), each group’s copy of a categorical or count item
carried a full prior of its own, `bayes_constants$categorical / K`
pseudo-cases per class centred on that group’s own response rates. An
item free across four groups therefore carried four times the prior of
the same item held equal, and freeing it changed the amount of prior
information as well as the model. The item’s prior is now one prior,
spread evenly over the groups and centred on the item’s pooled response
rates. At equal parameters across groups it is exactly the invariant
item’s prior. The L-BFGS polish (`group_effects = "measurement"`) and
the Newton-type finish carry the same prior. Fits with priors off, fits
whose items are held equal across groups, continuous items and
repeated-measures (time-block) models do not change. Default-prior fits
with group-varying items do: on the `mglca_yrbs` vignette’s five-class,
four-group model the log-prior goes from −32.97 to −10.11 and the
log-likelihood from −47528.971 to −47528.781.

A count item’s prior under case weights and missing values is now
centred on the weighted mean of its observed cells, as its M-step
already was; the prior used to rank restarts divided by the weight of
every case, observed or not. Without missing counts nothing changes.

### The finish after EM is fast on large models

The Newton-type finish (below) needs every case’s score in every
parameter at each step.
[`fit_mixture()`](https://pdvalencia.github.io/mixtureEM/reference/fit_mixture.md)
took them by differencing the likelihood, two passes over the data per
parameter per step, and differenced the prior the same way, so the
finish’s cost grew with the square of the number of parameters. On a
five-class, four-group model with every item free by group (256
parameters) it had not finished after half an hour, following an EM
search of four minutes. The scores and the prior’s gradient now come
from one E-step, as they already did for
[`fit_lta()`](https://pdvalencia.github.io/mixtureEM/reference/fit_lta.md),
and that fit takes 8.6 minutes in all. Growth mixtures and latent class
growth models still difference, and are small enough not to notice. The
finished estimates are the same: every benchmark log-likelihood is
unchanged to its printed digits.

### Class-specific slopes on a continuous outcome report the sandwich

`slopes = "class_specific"` on a continuous distal outcome fitted each
class’s regression on its own and reported the standard error
`sqrt(sigma2 * diag((Z'WZ)^-1))`, which prices the fit as ordinary least
squares. Under BCH weights that understates every standard error,
because inverting the classification table costs information that
formula never charges for. The same model with every covariate named in
`slopes` already reported the sandwich clustered on the case, and
`"class_specific"` is now fitted as exactly that model. The estimates do
not change. The standard errors do, and they are larger: by a factor of
1.3 to 2.1 on a three-class simulated example.
[`summary()`](https://rdrr.io/r/base/summary.html) prints the result in
the layout of a named `slopes` fit, one row per covariate and class
(`loc1:Class2`), and
[`outcome_contrasts()`](https://pdvalencia.github.io/mixtureEM/reference/outcome_contrasts.md)
now accepts it, since the classes’ covariance is kept. Two refusals that
existed only because of the separate fit are gone: a continuous
`"class_specific"` outcome can now be fitted with `predictors`, and with
`variances = "class_specific"`. A categorical outcome’s
`"class_specific"` is unchanged.

### A corrected standard error that cannot be computed now says so

`se = "corrected"`, the default for class predictors in a two- or
three-step fit, adds the uncertainty in step 1’s estimates to the
covariate standard errors. That needs the step-1 model in an
unconstrained parameterisation, which a growth mixture model or an LCGA
as step 1 does not have yet. Those fits have always reported the
uncorrected estimator instead: the step-3 sandwich for a three-step fit,
step 2’s observed information for a two-step one. The only sign was the
“Standard errors:” line of
[`summary()`](https://rdrr.io/r/base/summary.html). They now also warn
at fit time, and `se = "robust"` (three-step) or `se = "hessian"`
(two-step) asks for the reported estimator by name and does not warn.
[`?covariate_se`](https://pdvalencia.github.io/mixtureEM/reference/covariate_se.md)
lists the measurement models that carry the correction. No number
changes.

### A model with negative degrees of freedom is warned about

A latent class model with more free parameters than its table of
response patterns has free cells cannot be identified (Goodman, 1974):
four binary items give 15 free cells, and four classes on them cost 19
parameters. The package fitted such a model and returned it without
comment, and because the priors make the answer determinate, nothing in
the output showed that the data could not decide it.
[`fit_mixture()`](https://pdvalencia.github.io/mixtureEM/reference/fit_mixture.md)
now warns when every indicator is categorical and the count is negative,
and
[`compare_mixtures()`](https://pdvalencia.github.io/mixtureEM/reference/compare_mixtures.md)
gives one warning naming every K in the sweep that crosses the boundary.
A stepwise fit is judged on its step-1 model. A one-step fit whose class
weights depend on covariates is not counted, since the count does not
apply to it as stated. No number changes.

### Categorical items with different numbers of categories share one block

`measurement = "categorical"` now counts each item’s categories on its
own. Before, one block had one category count, its widest item’s, and
every item was charged for it: a two-category item next to a
four-category one cost three parameters per class instead of one. The
log-likelihood was right, but `n_params` was too large, and with it AIC,
BIC and the other information criteria, the degrees of freedom of
[`lr_test()`](https://pdvalencia.github.io/mixtureEM/reference/lr_test.md),
and the known-class parameter count of a multiple-group fit.
[`measurement_summary()`](https://pdvalencia.github.io/mixtureEM/reference/measurement_summary.md)
also printed the extra categories as rows of zeros, and step 3’s
corrected standard errors were computed around them. Every fit whose
items all have the same number of categories is unchanged, number for
number. A fit that mixes counts in one block keeps its log-likelihood
and loses the extra parameters, so every number built on the parameter
count moves, and its starting values move with it, since the padding now
starts at 0.

An item’s categories are its highest observed code or, for a factor, its
number of levels, whichever is larger, so an unused level stays part of
the item. In a multiple-group model,
[`fit_rmlca()`](https://pdvalencia.github.io/mixtureEM/reference/fit_rmlca.md)
and
[`fit_lta()`](https://pdvalencia.github.io/mixtureEM/reference/fit_lta.md)
the count is taken over every group and occasion together: the set of
possible answers belongs to the item, and a category that one group or
occasion never uses is estimated at 0 there, not removed. A warning
names every category with no response in the whole sample, and every one
with none in a single group or occasion when that item’s probabilities
are free to differ there. The mixed `measurement` list is no longer
needed to get the count right. It still works and now gives the same fit
as the single block.

### `outcome_contrasts()` compares class-specific slopes

In a latent class moderation model – a distal outcome regressed on a
covariate with a separate slope in each class –
`outcome_contrasts(fit, term = "x")` now reports every pairwise
difference between the classes’ slopes on `x`, with standard errors,
intervals and p-values: which classes the covariate predicts the outcome
differently in, the step after the omnibus test of equal slopes that
[`summary()`](https://rdrr.io/r/base/summary.html) prints (Arch,
Nylund-Gibson & Ing, 2026). The fit must name the covariate in `slopes`
of
[`add_outcome()`](https://pdvalencia.github.io/mixtureEM/reference/add_outcome.md).
That model estimates every class’s line in one regression, so its
sandwich covariance holds the covariance between different classes’
slopes, and the contrast standard errors use it.
`slopes = "class_specific"`, which fits the same lines one class at a
time and keeps no such covariance, is still refused, now with a message
that says to name the covariates instead. No fitted number changes.

### Linking two different mixture models by the three-step

[`link_models()`](https://pdvalencia.github.io/mixtureEM/reference/link_models.md)
relates the latent classes of separately fitted mixture models – a
latent class analysis at one occasion and a growth mixture model at a
later one, say – with the bias-adjusted three-step estimator. The models
may differ in family and in number of classes, which the three-step
[`fit_lta()`](https://pdvalencia.github.io/mixtureEM/reference/fit_lta.md)
cannot express, since a latent transition model has one number of
statuses at every occasion. Each fitted model is step 1; step 2 assigns
every case to its most likely class under each model and forms that
model’s classification-error table; step 3 is a multinomial logistic
regression of each occasion’s class on the previous occasion’s, with
covariates on the first occasion’s class and on the later ones, holding
the error tables fixed. Standard errors come from step 3’s observed
information and treat the error tables as known. `correction = "none"`
gives the naive classify-analyse baseline. Nothing already in the
package changes.

### Every fit is taken to the maximum after EM

The Newton-type finish below now runs on every model the package fits,
not only categorical ones: continuous, count and mixed indicators,
multiple-group models with means or variances held equal across groups,
growth mixtures and latent class growth models, one-step fits with a
distal outcome or a prevalence held equal across groups, and latent
transition models with continuous, nominal or count items, several
chains or a mover-stayer class. The two-step estimator’s second step and
the three-step LTA’s third step are finished over the structural
parameters only. EM’s stopping rule had left these fits short of their
maximum too: by 0.017 on a growth mixture with missing waves, whose
growth means moved in the second decimal, and by up to 0.045 on a
one-step fit with a distal outcome. Reported log-likelihoods rise by
those amounts and the estimates move to the maximum a long EM run
reaches. Latent transition models with a random intercept keep their own
search and are unchanged, as is every `refine = FALSE` fit.

Three changes to the finish itself come with it, and they apply to
categorical fits as well, which still reach the same maximum. A step is
now judged on its gain summed case by case, which near the maximum
resolves gains the total log-likelihood rounds away, and a step whose
gain is within that sum’s own rounding is taken. A polytomous item is
anchored on each class’s most probable category rather than its last, so
an item with an empty category no longer freezes the class’s other
probabilities. And the curvature now includes the prior’s own, which is
what matters for a class variance far below the item’s variance.

Growth mixtures, latent class growth models and latent transition models
with continuous, nominal or count items now also rank their restarts and
stop EM on the penalised objective EM climbs, as every other model
already did.

### Categorical fits are taken to the maximum after EM

A categorical model whose optimum has response probabilities at 0 or 1
sits on a ridge: the likelihood is almost flat along those cells, and EM
crawls along it. The EM stopping rule, which fires once a step gains
less than about 4e-5 at the sample sizes typical here, used to leave
such fits 0.002 to 0.02 below their maximum. That is enough to move a
classification table by 2e-3 and a three-step estimate built on it by up
to 0.3 in log-likelihood.

[`fit_mixture()`](https://pdvalencia.github.io/mixtureEM/reference/fit_mixture.md)
and
[`fit_lta()`](https://pdvalencia.github.io/mixtureEM/reference/fit_lta.md)
now finish every categorical fit with Newton-type steps after EM. The
steps use the outer product of the case-level scores as the curvature
(BHHH), a trust region of one unit per coordinate, and the same
penalised objective EM climbs. The finish covers binary and polytomous
items, direct item effects, a class-membership regression, and the
three-step LTA’s transition-free step 1. A logit that passes 15 is sent
to the edge of the scale (25, a probability of 1e-11) and held there.
Where EM stopped short, the reported log-likelihood rises by up to 0.02,
and every estimate moves to the maximum that a long EM run eventually
reaches. A fit whose EM hit its iteration cap but whose finish ends with
every gradient component below 1e-6 per case is now reported as
converged, and `fit$qn_finish` records the iterations, the held cells
and the final gradient. The replication count still describes EM’s end
points. LTA models with a free random-intercept loading and
`refine = FALSE` fits (bootstrap replicates) are unchanged; the section
above extends the finish to every other model.

### The three-step `fit_lta()` offers the BCH correction

`fit_lta(n_steps = 3, correction = "BCH")` was refused and now fits.
Each occasion’s classification-error table is inverted, and each case is
spread over the status paths by the product, over occasions, of the rows
for the statuses it was assigned (Bolck, Croon and Hagenaars, 2004).
Step 3 then fits the initial-status and transition models, with any
covariates on them, to those weighted paths. The weights are not
clipped, although many of them are negative. The fit reports the
BCH-weighted log-likelihood, standard errors from the case-clustered
sandwich, which leaves out step 1’s uncertainty, and the path weights as
`threestep$bch_weights`. Assignment is modal; `distal`,
`predictors_items`, `strata` and `cluster` are refused with BCH for now.
Nothing changes for `"ML"` or `"none"`.

### `fit_lta()` tests items for DIF one at a time, and inside the three-step

`predictors_items` in
[`fit_lta()`](https://pdvalencia.github.io/mixtureEM/reference/fit_lta.md)
now also takes a named list, item name = the covariates acting on that
item, as
[`fit_mixture()`](https://pdvalencia.github.io/mixtureEM/reference/fit_mixture.md)’s
does. A slope listed this way is shared by every status (uniform DIF,
one parameter) unless the item is named in the new
`predictors_items_by_status`, and items left out of the list get no
slope at all. The matrix form keeps its meaning, a slope on every item
for every status, and its fits are unchanged.

`fit_lta(n_steps = 3)` no longer refuses `predictors_items`. The item
slopes live in step 1, which then also regresses the status at each
occasion on the same covariates, one regression per occasion with the
occasions independent given the covariates; step 3 fits the structural
model the call asks for, as before. Step 3’s standard errors in this
case treat the classification error as known. Nothing changes
numerically for a fit without `predictors_items`.

### The three-step `fit_lta()` models a distal outcome off the last occasion

`fit_lta(n_steps = 3, assignment = "modal")` gains `distal`, one or more
outcomes measured after the last occasion. A binary column gets a
status-specific probability and a continuous one a status-specific mean
and variance, all by the status at the last occasion, and they are
estimated in step 3 jointly with the initial-status and transition
models, including any covariates on them. The outcome therefore informs
who is in which status at the last occasion, and through that the
transitions. The fit carries the estimates as `distal`, with standard
errors that include step 1’s uncertainty, and
[`outcome_contrasts()`](https://pdvalencia.github.io/mixtureEM/reference/outcome_contrasts.md)
now accepts such a fit and gives the pairwise status differences.
Proportional assignment and survey designs are refused for now. Nothing
changes for a fit without `distal`.

### `fit_mixture()` models direct covariate effects on binary items

[`fit_mixture()`](https://pdvalencia.github.io/mixtureEM/reference/fit_mixture.md)
gains `predictors_items` and `predictors_items_by_class`, which let a
covariate act on an item directly, inside each class: the item’s
log-odds of endorsement shift with the covariate for people in the same
class, which is differential item functioning. The analyst names each
covariate-item pair; a slope is shared by every class unless the item is
named in `predictors_items_by_class`, in which case each class gets its
own. The fit is one-step, and the class-membership regression in
`predictors` is estimated jointly with the direct effects. The reported
item probabilities are those of a case with the item covariates at zero.
The new
[`dif_effects()`](https://pdvalencia.github.io/mixtureEM/reference/dif_effects.md)
reports the slopes with standard errors from the observed information of
the full model, and nested fits are compared with
[`lr_test()`](https://pdvalencia.github.io/mixtureEM/reference/lr_test.md).
A class-specific slope on an item whose probability is 0 or 1 in some
class is not identified there, and the fit warns when that happens.
Binary indicators only for now. Nothing changes for a model without
`predictors_items`.

### `add_outcome()` estimates class predictors and distal outcomes together

[`add_outcome()`](https://pdvalencia.github.io/mixtureEM/reference/add_outcome.md)
gains `predictors`. With it, the class-membership regression and the
distal outcome are one ML-corrected step-3 model, in which each outcome
is related to the classes through the covariate-specific class
probabilities, and `outcome` may name several distal outcomes, each with
the same `covariates` and a pooled slope on them. The paths from the
predictors to the classes, from the classes to each outcome and from the
covariates to each outcome are then adjusted for one another, which
fitting them one at a time does not do. The standard errors are those of
the joint step-3 log-likelihood: `se = "hessian"` is its inverse
observed information and the other settings the sandwich around it, and
all of them treat the step-1 estimates as known.
[`outcome_contrasts()`](https://pdvalencia.github.io/mixtureEM/reference/outcome_contrasts.md)
gains `outcome` to pick one of several outcomes, and now also contrasts
a covariate-adjusted continuous outcome’s class intercepts;
[`summary()`](https://rdrr.io/r/base/summary.html) shows each outcome in
turn.

A continuous outcome adjusted for covariates can now have one residual
variance per class, `variances = "class_specific"`; the default
`"equal"` is the existing single-variance model and gives the same
numbers as before.

The log-likelihood a joint fit reports is the step-3 likelihood written
out term by term from its own estimates, and the tests check it that
way.

`correction = "BCH"` is also available with `predictors`. The joint
model is then fitted to the BCH-weighted log-likelihood, the sum over
cases and classes of each case’s BCH weight times the log of its class
probability and outcome densities, with the M-step repeated on the fixed
weights until that sum settles; it is the log-likelihood the fit
reports. Its standard errors are always the sandwich with the scores
summed per case, whatever `se` says, the rule a single BCH outcome
already follows: the BCH weights are not frequencies, many of them are
negative, and the inverse Hessian alone understates the class-specific
variances by up to a third. The default correction with `predictors`
stays `"ML"`. Nothing changes for a fit without `predictors`.

Not yet covered: `correction = "none"` with `predictors`, class-specific
covariate slopes in the joint model, and step-1 uncertainty in its
standard errors.

The legacy `fit_mixture(X, n_components =, predictors =, outcome =)`
call ran this same model but reported a log-likelihood that left out the
outcome densities; it now reports the full step-3 log-likelihood. Its
estimates do not change, and its standard errors are now the joint ones
described above.

### The enumeration table gains AWE, BF and cmP; `classification_diagnostics()` gains Masyn’s class table

[`compare_mixtures()`](https://pdvalencia.github.io/mixtureEM/reference/compare_mixtures.md)
and
[`compare_longitudinal()`](https://pdvalencia.github.io/mixtureEM/reference/compare_longitudinal.md)
carry three more columns, the ones published class-enumeration tables
report beside BIC. `AWE`, the approximate weight of evidence, is -2LL +
2p(log n + 1.5) (Banfield & Raftery, 1993; Masyn, 2013), and is also
stored on every fit as `fit$metrics$awe`. `BF` is the approximate Bayes
factor of each row’s model against the next row’s, exp(SIC_K -
SIC\_{K+1}) with SIC = -BIC/2, so a value above 1 favours the smaller
model and the last row is `NA`. `cmP` is each model’s approximate
probability of being the correct one among the models in the table
(Wagenmakers, 2007; Masyn, 2013). The best-K line is still chosen by
BIC, and no existing column changes.

[`classification_diagnostics()`](https://pdvalencia.github.io/mixtureEM/reference/classification_diagnostics.md)
now also returns and prints, as `classes`, the per-class table of Masyn
(2013): the model’s class proportion, the share of cases modally
assigned to each class (`mcaP`), the diagonal of the AvePP matrix and
the odds of correct classification (`OCC`). With `n_boot > 0` it adds a
percentile bootstrap interval for each class proportion, from case
resampling that continues the fitted solution on every draw, for
unconditional, unweighted, single-group fits. The existing `ave_pp`,
`table` and `error` elements are unchanged.

The
[`lr_test()`](https://pdvalencia.github.io/mixtureEM/reference/lr_test.md)
documentation now spells out how to compare the configural and the
invariant measurement model before any transitions are modelled: the
`$step1` of two `fit_lta(n_steps = 3)` fits.

### `n_steps = 2` is now the two-step estimator, and its numbers change

Every fit made with `n_steps = 2` returns different coefficients from
before. What that setting used to run was not a two-step estimator: it
took the step-1 class posteriors as fixed weights and fitted the
structural model on them once, which is the uncorrected third step, the
same code that `n_steps = 3, correction = "none"` runs and the estimator
the literature describes as severely biased. `n_steps = 2` now runs the
two-step of Bakk and Kuha (2018): the measurement model is fitted alone
and then held fixed at that estimate, and the class predictors or the
distal outcome are estimated by maximising the full likelihood with the
measurement parameters as constants, so each case’s class probabilities
are recomputed under the joint model at every iteration. There is no
classification step and no classification table. The measurement
parameters and class sizes of a two-step fit are bit-identical to its
step-1 fit, and a test holds that for binary, continuous and polytomous
indicators with the priors on and off. The uncorrected third step
remains available where it always was,
`n_steps = 3, correction = "none"`. Defaults do not move: the
bias-adjusted three-step is still what a structural model gets when
`n_steps` is left unset.

[`add_covariates()`](https://pdvalencia.github.io/mixtureEM/reference/add_covariates.md)
and
[`add_outcome()`](https://pdvalencia.github.io/mixtureEM/reference/add_outcome.md)
gain `steps = 2` for the same estimator on an already-fitted model,
which is exactly the shape the two-step wants: the fitted object is the
step-1 estimate. `correction` is a property of the third step and is an
error alongside `steps = 2`.

Three exact properties of the estimator are tested. With no class
predictors the two-step reproduces the step-1 class sizes to machine
precision, which is what Bakk and Kuha’s definition requires. Freeing
the measurement block from the two-step solution and continuing EM lands
on the one-step maximum, so the freeze is the only difference between
the two. And when the classes are almost perfectly separated the
one-step, two-step and ML three-step coefficients agree, as they must
when a covariate can move no class probability.

Standard errors for a two-step fit with class predictors are the
pseudo-maximum-likelihood ones of Bakk and Kuha (2018, eq. 5): the
inverse observed information of the joint likelihood in the structural
coefficients, plus the sampling variance of the step-1 measurement
parameters carried through the cross-information between the two blocks.
Both blocks are differenced numerically from the joint likelihood; the
step-1 variance is the same estimator the three-step correction already
uses. The `se` argument selects the full variance (`"corrected"`, the
default), the sandwich on the case-level scores (`"robust"`), or the
step-2-only information (`"hessian"`), and
[`?covariate_se`](https://pdvalencia.github.io/mixtureEM/reference/covariate_se.md)
says what each is. The step-1 term is what an analysis that treats the
step-1 estimate as known omits, and it is not small when the classes are
poorly separated: on a two-class fixture with entropy R-squared 0.60 the
step-2-only standard error of the intercept is 60 percent of the whole,
and at entropy near 1 the two agree to four decimals. A test holds the
step-2-only block against an independent numerical Hessian of the joint
likelihood, and another holds the ordering and the two limits. A
two-step fit with a distal outcome still reports the Q-function Hessian,
labelled as such. Nothing changes numerically for `n_steps = 1` or `3`.

### `fit_lta()` gains the two-step estimator

`fit_lta(n_steps = 2)` fits the measurement model on the indicators
alone, holds it there, and estimates `predictors_initial`,
`predictors_transition` and `predictors_random_intercept` by maximising
the full likelihood with the item parameters as constants. Every E-step
still runs on the joint model, so this is one-step estimation with one
block pinned rather than any kind of class assignment: there is no
classification table in it. The estimator is Bakk and Kuha’s (2018), in
the form Bartolucci, Montanari and Pandolfi (2015) give it for latent
Markov models. Step 1 is the same call with the structural predictors
dropped, so it inherits the restart budget, the seed, the invariance
constraints and the priors; it is returned as `$step1`, and the item
parameters of the returned fit are identical to its.

What this is for: with the statuses fixed before any covariate is looked
at, adding or dropping a predictor cannot redefine what the statuses
mean, and several structural models can be compared on one measurement
model. The price is the one every stepwise estimator pays, attenuation
towards zero when the statuses are poorly separated or the sample is
small. A test holds the three properties that define the estimator: the
item parameters after step 2 are step 1’s to machine precision, the
two-step log-likelihood sits between its own starting point and the
one-step maximum, and freeing the measurement block from the two-step
solution climbs to the one-step maximum, so the freeze is the only
difference between them.

Standard errors under `n_steps = 2` are the pseudo-maximum-likelihood
ones of Bakk and Kuha (2018, eq. 5), the same variance the
cross-sectional two-step reports: the inverse observed information of
the full likelihood in the structural coefficients, plus the sampling
variance of the measurement parameters step 2 held fixed, carried across
by the cross-curvature between the two blocks. Both blocks are
differenced numerically from the joint likelihood, and the (measurement,
structural) partition is read off the tag each block of the parameter
layout already carries, so it cannot drift from the layout that defines
it. The measurement parameters themselves report the step-1 fit’s own
standard errors, which is the fit that estimated them.
[`lta_covariate_summary()`](https://pdvalencia.github.io/mixtureEM/reference/lta_covariate_summary.md)
prints the corrected standard errors and says which they are.

The step-2-only part is checked against an independent numerical Hessian
of a from-scratch joint likelihood, to 4e-5 on both fixtures. The step-1
part is what an analysis that treats the measurement model as known
omits, and how much it matters depends entirely on separation: on a
deliberately weakly separated two-status fixture the step-2-only
standard error of the initial-status intercept is 0.18 of the whole, and
on a well-separated one every coordinate is within 1.5 percent of it.
The numerical Hessian is the one real cost, a few thousand likelihood
evaluations; `standard_errors = FALSE` skips it and
`standard_errors = "robust"` is the sandwich on the case-level scores,
which is a step-2-only estimator.

Nothing changes numerically for `n_steps = 1`, which is every
[`fit_lta()`](https://pdvalencia.github.io/mixtureEM/reference/fit_lta.md)
fit made before this release. A two-step fit no longer reorders its
statuses by size: its measurement block is step 1’s and the two have to
stay in the same order.

### `fit_lta()` gains the bias-adjusted three-step estimator

`fit_lta(n_steps = 3)` estimates a latent transition model in three
steps (Vermunt, 2010; Nylund-Gibson, Grimm, Quirk and Furlong, 2014).
Step 1 fits the measurement model with no transitions, each occasion
carrying its own status prevalences, so that every occasion’s posterior
depends on that occasion’s items alone. Step 2 assigns a status at every
occasion and forms that occasion’s own classification-error matrix. Step
3 estimates the initial-status distribution and the transitions from the
assigned statuses, with those matrices held fixed. It takes
`predictors_initial`, `predictors_transition`, `transition_effects`,
`transition_invariance` and `forbidden_transitions` as a one-step fit
does. The returned object is the step-3 fit, with `$step1` and
`$threestep` (the error matrices, the step-1 prevalences, the modal
assignments) attached.

The error matrix is formed per occasion rather than pooled because the
classification error depends on the base rates, and in a transition
model the base rates move. On `ecls_reading` one status holds 1.8% of
the children at the first occasion and 81% at the last; a pooled matrix
believes that status is misclassified one time in fifty, when at the
first occasion it is misclassified two times in five, and it recovers
that occasion’s prevalence at 39% of its value where the per-occasion
matrices recover it to 2e-4.

Two new arguments, both three-step only and an error otherwise.
`assignment` is `"proportional"` (default) or `"modal"`, with the
meaning and default it has in
[`add_covariates()`](https://pdvalencia.github.io/mixtureEM/reference/add_covariates.md).
`correction` is `"ML"` (default) or `"none"`, the naive classify-analyse
estimate with every error matrix set to the identity, which is what the
correction is measured against; `"BCH"` is not available for latent
transition models. `measurement_invariance = "none"` and `"partial"`
apply to step 1. Under `"none"` step 1 cannot tell one occasion’s labels
from another’s, so they are matched to occasion 1 by item profile and
the match is returned as `$threestep$alignment`.

Refused, with a message: random intercepts, `n_classes > 1`,
`mover_stayer`, `group` and `predictors_items`. The estimator here
covers one chain of statuses on a measurement model every case shares,
and each of those changes that. Two limits to read the output by. Step
3’s log-likelihood is that of the assigned statuses rather than the
items and must not be compared with a one- or two-step fit’s, so the
package does not: [`print()`](https://rdrr.io/r/base/print.html) and
`compare_longitudinal(n_steps = 3)` report step 1’s criteria, labelled
`(Step 1)` in the print, and
[`lr_test()`](https://pdvalencia.github.io/mixtureEM/reference/lr_test.md)
refuses a three-step fit beside a one- or two-step one, and two
three-step fits whose step 3 saw different assigned statuses or error
matrices. Its standard errors include step 1’s sampling variance: the
first-order pseudo-maximum-likelihood correction of Bakk, Oberski and
Vermunt (2014), carried through each occasion’s error matrix and, under
proportional assignment, through the weights of the reduced data. The
step-3-only part is kept as `$se$threestep_V2`, step 1’s variance as
`$se$step1_vcov`. Tested piece by piece: step 1’s variance against the
Hessian of a transition-free likelihood written independently of the
package, and the propagation term against the slope of step 3’s estimate
when step 3 is refitted at a nudged step 1. On a weakly separated panel
the corrected standard errors are up to 2.3 times the step-3-only ones.

`strata` and `cluster` are carried through both steps under
`assignment = "modal"`. The variance is then the design-based sandwich
over the two steps stacked: each case’s step-1 and step-3 scores are
combined through the same first-order term, summed within primary
sampling units and compared across them within strata, so clustering
widens step 1’s contribution as well as step 3’s own. Proportional
assignment refuses a design, because its step-3 rows are status
combinations rather than cases. Tested on the estimator’s own terms:
with every case its own sampling unit the design variance agrees with
the model-based one to sampling error, and duplicating every case inside
its own cluster leaves every standard error where it was, since a copy
adds no information. Nothing changes numerically for a fit without a
design.

Tested on the estimator’s own terms: with no transitions step 1’s
log-likelihood factorises exactly into the per-occasion ones; with the
identity matrix and modal assignment step 3 returns the raw
cross-tabulation of the assigned statuses, and with proportional
assignment the mean occasion-1 posterior; with the real matrices it
moves towards step 1’s own prevalences; a scrambled occasion is put back
by the label matching; and the public call reproduces the internal
pipeline exactly. Nothing changes numerically for `n_steps = 1` or
`n_steps = 2`.

### Covariate standard errors on the Hessian-based paths were too small

Standard errors, confidence intervals and Wald p-values for
class-predictor coefficients change on every covariate fit whose
standard errors come from the Q-function Hessian: one-step fits
(`n_steps = 1`), BCH-corrected three-step fits, and models that combine
class predictors with a distal outcome. They were understated, by a
factor that depends on the covariates’ scale and was about 2.3 on the
fit that exposed it. The default path – `n_steps = 3` with
`correction = "ML"`, and any fit with `se = "robust"` or
`se = "corrected"` – is unaffected: those store a covariance computed
separately and never read the Hessian for it.

The cause was in the inversion. The stored Hessian keeps the reference
class’s block padded with a very large fixed-parameter marker, and the
pseudo-inverse’s cutoff is relative to the largest singular value, so
the marker set a cutoff below which every genuinely nonzero but small
direction of curvature was dropped as if it were zero. A covariate on a
small scale has exactly that kind of curvature.
[`confint()`](https://rdrr.io/r/stats/confint.html),
[`vcov()`](https://rdrr.io/r/stats/vcov.html),
[`analytical_wald_test()`](https://pdvalencia.github.io/mixtureEM/reference/analytical_wald_test.md)
and the table printed by
[`summary()`](https://rdrr.io/r/base/summary.html) now invert the free
block on its own, and a test checks the result against a plain
[`solve()`](https://rdrr.io/r/base/solve.html) of the same block, which
has no relative cutoff.

Separately, a fitted covariate model’s reference class is now always the
last class. The estimation always anchored on the last class, but the
size ordering applied at the end of the fit carried that anchor to
whichever rank its class landed on, so `fit$sm$parameters$beta`’s zero
row could sit anywhere from one fit to the next. The re-anchoring is a
reparameterisation: no log-likelihood, class probability, assignment or
reported standard error changes because of it.

## mixtureEM 0.4.1

`ecls_reading.Rd` documented four of its five indicator groups with an
abbreviated `beginning_t1, ..., beginning_t4` range, which the
documentation checker does not expand; the two middle occasions are now
spelled out, like the fifth group already was. `withr`, used only by a
test, is now declared in `Suggests`. And a test that compared two
arithmetically equivalent LTA fits for bit-identical floating point now
allows for ordinary machine-precision disagreement between BLAS
implementations, which was failing on one platform. No estimator code
changed and no previously reported number is affected.

## mixtureEM 0.4.0

### A worked example of random-intercept LTA, on real data that ships with the package

`ecls_reading` is a new bundled dataset: five binary reading-proficiency
indicators measured four times, from the fall of kindergarten to the
spring of first grade, on 3,575 children in the Early Childhood
Longitudinal Study (ECLS-K, a U.S. public-domain survey), with a
household poverty indicator. It is the stage-sequential example of
Kaplan (2008), and the shape – several indicators, four occasions, a few
thousand cases – is the one at which a random intercept is both
identifiable and consequential.

The new
[`vignette("rilta")`](https://pdvalencia.github.io/mixtureEM/articles/rilta.md)
walks the pipeline an applied analysis needs on it: the ordinary LTA as
a baseline, the continuous random intercept, the quadrature check, the
binary alternative and the BIC comparison, then poverty as a predictor
of the stable trait and of the transitions, with the factor scores at
the end. It is written for the reader who wants to know what the model
changes and why, not for the one reproducing the article.
[`vignette("lta")`](https://pdvalencia.github.io/mixtureEM/articles/lta.md)
now uses the same data in place of its simulated example, so the
ordinary model, its stage-sequential restriction and its covariate
effects are introduced there and the random-intercept vignette can build
on them. The random-intercept vignette’s fits are plain maximum
likelihood (both priors off) and reproduce the corresponding published
log-likelihoods for these data to within a tenth of a unit; the LTA
vignette keeps the package defaults, which sit about one unit below
them.

[`random_intercept_loadings()`](https://pdvalencia.github.io/mixtureEM/reference/random_intercept_loadings.md)
is new: the loading of each indicator on the factor, with its standard
error, as a data frame. The loadings were previously reachable only as
`fit$ri$L`. A binary random-intercept fit’s item table now carries the
item names, where it used to print `Item_1`, `Item_2`, … in
[`measurement_summary()`](https://pdvalencia.github.io/mixtureEM/reference/measurement_summary.md),
and the warning about a loading above 10 is raised once, for the fit
returned, rather than for every candidate the search discarded on the
way.
[`?fit_lta`](https://pdvalencia.github.io/mixtureEM/reference/fit_lta.md)’s
sample-size guidance now cites Tseng (2024) for what it is – the
continuous-indicator analogue, at a between-profile separation of d =
0.75 – rather than as a loading. Nothing numeric changes.

### Covariate LTA fits with `smoothing = 0` are now plain maximum likelihood

The regressions
[`fit_lta()`](https://pdvalencia.github.io/mixtureEM/reference/fit_lta.md)
fits for `predictors_initial` and `predictors_transition` carried a
small numerical guard against complete separation: a handful of
pseudo-observations of weight 0.01 at the covariate means. The guard
also entered the likelihood being maximised, so a fit asked for with
`smoothing = 0`, meant to be plain maximum likelihood, stopped a
fraction short of the maximum. It is now off at `smoothing = 0`. With
the default `smoothing`, nothing changes.

Numbers move for covariate LTA fits at `smoothing = 0` only, and only
slightly: on the reading panel the log-likelihood rises by 0.008 to
0.04, and the largest movement is in weakly identified coefficients,
such as a rare status’s covariate slope. Standard errors were already
computed without the guard.

### `tie_initial_status` warns when there is nothing to tie

`tie_initial_status = TRUE` holds the occasion-1 status distribution
equal across the latent classes of a mover-stayer or multi-class
[`fit_lta()`](https://pdvalencia.github.io/mixtureEM/reference/fit_lta.md).
With a single latent class there is nothing to tie, and the option was
accepted and silently ignored, so a fit could be reported as carrying a
restriction it never had. It now gives a warning saying the fit is
unrestricted. No estimate changes: the fit is the same one it always
was.

### Printing an unconverged LTA fit no longer crashes

`print.lta_model()` and
[`print.mixture_model()`](https://pdvalencia.github.io/mixtureEM/reference/print.mixture_model.md)
both threw “missing value where TRUE/FALSE needed” when every restart in
the search failed to converge, instead of reporting the fit. The line
now says so directly (“none of N starts ran to convergence”) rather than
erroring. No estimate or statistic changes; a converged fit’s printed
output is unaffected.

### The boundary warning no longer suggests `variances_equal` for a categorical item

The warning raised when a fit reaches a boundary listed
`variances_equal = TRUE` among its remedies whether the flagged
parameter was a class variance or a response probability. It is only a
remedy for the former, and is now offered only then. Message text only;
no estimate or statistic changes.

### The continuous random-intercept LTA search is faster and reaches better optima

`fit_lta(random_intercept = "continuous")`’s restart search is rebuilt:
a much wider restart construction (perturbed item logits and loadings of
either sign), a cheaper one-step generalised-EM update while ranking
candidates instead of solving each one to convergence, and one accurate
rescore of every ranked candidate before the best few are promoted to
the full search. Across several published benchmark data sets the new
search reaches the same optimum as before or a better one, in a fraction
of the time – one benchmark that used to land on a spurious boundary
solution now reaches the interior optimum, three to four times faster
than before.

This changes what
[`fit_lta()`](https://pdvalencia.github.io/mixtureEM/reference/fit_lta.md)
returns for a continuous random intercept: where the old search settled
for a worse local optimum, the new one usually finds a better one, so a
log-likelihood, BIC, or set of estimates from a continuous-RI fit made
under this version can differ from one made under an earlier version of
this package. Nothing here has been released before this version, so
there is no previously published number this affects. The old search is
still available, for reproducing a fit made under it, via
`options(mixtureEM.lta_ri_search = "narrow")`; the new one is
`options(mixtureEM.lta_ri_search = "wide")`, now the default. Binary and
ordinal indicators are both covered. See
[`?fit_lta`](https://pdvalencia.github.io/mixtureEM/reference/fit_lta.md),
under `random_intercept`.

### A degenerate categorical fit under a random intercept is now detected and flagged

A continuous random intercept’s item-response logits (`fit$ri$A` for
binary indicators, `fit$ri$theta` for ordinal ones) have no bound on
them once the categorical prior is switched off, and the search could
reach a solution with a response probability pinned near 0 or 1 – a
spurious optimum that scores higher than the true one by construction,
not a better answer. This is now caught the same way collapsed class
variances already are: the fit’s
[`print()`](https://rdrr.io/r/base/print.html) and
[`summary()`](https://rdrr.io/r/base/summary.html) carry a warning,
`fit$degenerate` records the flagged cells, and every consumer that
already reads `fit$degenerate` (BIC comparisons,
[`lr_test()`](https://pdvalencia.github.io/mixtureEM/reference/lr_test.md),
the replication note) treats it the same as a variance collapse.
[`fit_lta()`](https://pdvalencia.github.io/mixtureEM/reference/fit_lta.md)’s
restart search also no longer lets a flagged candidate win the ranking
over a clean one purely on likelihood; a clean solution is always
preferred, and a flagged one is only ever returned when every restart
reached the boundary.

This does not change any previously reported log-likelihood on a fit
that was not already at the boundary – proved by an exact no-op check
across five model shapes before and after. On the one benchmark this was
found on, every member of the restart pool that reaches full convergence
is itself a boundary solution (two different ones, in fact), so the fit
returned is unchanged and still flagged; restoring the interior optimum
on that benchmark needs a change to which restarts the search promotes,
not to how the winner among them is picked, and is not part of this
change.

The check applies only to the random-intercept item parameters, not to a
plain categorical fit’s response probabilities, which are a bounded
weighted average with no equivalent failure mode; measured directly, a
well-behaved fit on real data routinely reaches a class-by-item
probability of 1e-7 as a stable optimum; the correct instrument is the
logit scale that random-intercept indicators use.

### EM stops two orders of magnitude tighter

The rule that decides when plain EM has converged (every model that is
not fitted by
[`fit_lta()`](https://pdvalencia.github.io/mixtureEM/reference/fit_lta.md),
which has its own convergence logic) was loosened past where it should
have stopped: on five benchmark fits taken to full convergence, the old
rule landed below every one of them, and the tighter rule lands on all
five, inside a few ten-thousandths.

Published fits move by a few thousandths of a log-likelihood unit or
less – the fourth decimal, not the second – and the direction is
*upward*, onto the converged maximum. The cost is real: EM now runs
one-and-a-half times as many iterations on the median model and up to
two and a half times on the slowest, so a fit or a
[`blrt()`](https://pdvalencia.github.io/mixtureEM/reference/blrt.md)
replicate that used to finish quickly now takes longer in proportion.
`refine = FALSE` fits and
[`blrt()`](https://pdvalencia.github.io/mixtureEM/reference/blrt.md)’s
bootstrap replicates, which never get the optional post-EM polish, feel
this the most, because for them EM is the whole estimator.

### `refine` now documents which models it actually applies to

`fit_mixture(refine = )` defaults to `TRUE` and its help page promised
an L-BFGS pass after EM convergence, without saying that most models
never get one. Five separate conditions turn it off: polytomous and
count indicators, mixed-measurement models,
[`fit_lcga()`](https://pdvalencia.github.io/mixtureEM/reference/fit_lcga.md)
and
[`fit_gmm()`](https://pdvalencia.github.io/mixtureEM/reference/fit_gmm.md),
continuous indicators at `variances_equal = TRUE` – which is the default
for continuous indicators, so an ordinary continuous fit was never
refined – any model carrying covariates or `group_effects`, and block
models holding parameters invariant across blocks. In a `group_effects`
model the pass still reaches the pooled and per-group pre-fits that seed
the search, but never the group model itself.

None of those fits was ever left part-way up the likelihood: EM is given
a tighter stopping rule instead and is the whole estimator for them. The
defect was a documented default that silently did nothing, and it is
fixed by saying so. Measured across ten models graded against outside
implementations, the pass turns out to be worth very little even where
it does run, because EM has already converged before it starts: on the
two such models it moved the log-likelihood by zero and by one
ten-thousandth. `refine = FALSE` is a safe way to save time, and is what
[`blrt()`](https://pdvalencia.github.io/mixtureEM/reference/blrt.md)
already does for its bootstrap replicates.

A regression test now pins the guard that declines a fit whose class
probabilities come from a covariate regression. That guard is
load-bearing – the refinement packs a single pooled vector of class
weights and has no slot for a regression, so lifting it without changing
the packing would maximise a different model from the one being fitted.

No fitted value changes. This release note and the help page are the
whole of it.

### `fit_lta()` can test whether the items mean the same thing to everyone

`predictors_items` lets a covariate act on each indicator directly,
inside each latent status, instead of only on which status a person is
in and where they move. A non-zero coefficient means two people in the
same latent status answer that item differently – measurement
non-invariance, or differential item functioning. One proportional-odds
slope per latent status per item per covariate, shared across occasions,
so the cost is `n_statuses * n_items * ncol(predictors_items)`
parameters.

This is not what `group` does. A grouping variable gives every group its
own status prevalences and its own transition matrices while the
measurement model is held invariant across groups; `predictors_items`
exists to relax exactly that assumption, and the two answer different
questions. Fitting the model both ways and comparing them with
[`lr_test()`](https://pdvalencia.github.io/mixtureEM/reference/lr_test.md)
is the invariance test itself.

[`lta_covariate_summary()`](https://pdvalencia.github.io/mixtureEM/reference/lta_covariate_summary.md)
prints the coefficients with standard errors and Wald tests, under a
heading that states what a non-zero value means and that the item
probabilities reported elsewhere are those of a case with every one of
these covariates at zero. The estimator covers a five-status,
three-occasion, three-item ordinal model with a binary covariate: graded
against an outside program’s published fit of exactly that model, the
package reproduces its parameter count exactly and its log-likelihood to
0.03. Combining it with `random_intercept = "continuous"` is estimated
by the same code but is **not yet graded against an outside number**,
and neither is any model with more than one latent class.

The argument requires `measurement = "ordinal"`, because a
proportional-odds slope only exists in the cumulative-logit
parameterisation – binary indicators can be passed as two-category
ordinal data to get the same model – and
`measurement_invariance = "full"`, because the slopes are shared across
occasions. It is restricted to covariates taking few distinct values:
each distinct combination costs one extra emission table per quadrature
node in every E-step, so more than sixteen of them is refused with an
explanation rather than accepted and left to run for days. Raise the
limit deliberately with `options(mixtureEM.dif_max_patterns = )` if that
is really what you want.

No existing fit changes.

### `fit_lta()` can share transition slopes across occasions while leaving the intercepts free

`transition_invariance` gains a third setting, `"slopes"`, between the
`"none"` and `"full"` it already had. `"none"` estimates a separate
transition regression for every pair of adjacent occasions; `"full"`
shares one throughout, intercepts included. `"slopes"` shares the
covariate slopes across occasions but gives each occasion its own
intercepts, so a covariate’s effect on moving between statuses is held
constant over time while the underlying rate of movement is not. It is
nested inside `"none"` and contains `"full"`, so
[`lr_test()`](https://pdvalencia.github.io/mixtureEM/reference/lr_test.md)
tests both restrictions, and with only two occasions it is identical to
`"full"`.

This is the specification a good deal of the published latent-transition
literature actually fits, and the package could not express it before:
asking for it with `"full"` also pools the intercepts and reports four
fewer parameters on a five-status, three-occasion model. Graded against
a published fit of exactly this model – five statuses, three occasions,
ordinal indicators, one covariate on both the initial status and the
transitions – the package now reproduces its parameter count exactly and
its log-likelihood to 0.012.

`"slopes"` requires `predictors_transition` (or a `group` acting on the
transitions), since without a transition regression there are no slopes
to share, and `transition_effects = "common"`; both are refused with an
explanation rather than silently reinterpreted. No existing fit changes:
the occasion contrasts are a zero-width addition under every other
setting, and every log-likelihood the package produced before is
bit-identical.

### `blrt()` seeds its bootstrap replicates from the observed null fit

Each bootstrap replicate used to refit both the smaller and the larger
model from `n_init_boot` random restarts apiece. A replicate is
generated from the observed-data null fit, so that fit’s own parameters
are already the best available start for the smaller (null) model on the
replicate, and a random search there can only rediscover the same basin;
the larger (alternative) model is the one that can land in a wrong basin
and is where the restart budget belongs. Running a full random search on
the null replicate wasted computation and inflated its log-likelihood,
which biases the bootstrap likelihood-ratio statistic down
(conservative); under-searching the alternative relative to the null
biases it up (anti-conservative). The two together push the p-value by
an uncontrolled amount in an unknown direction.

[`blrt()`](https://pdvalencia.github.io/mixtureEM/reference/blrt.md)’s
null replicate is now seeded from the observed-data null fit with no
random restarts, and `n_init_boot` now sizes the alternative replicate’s
search alone, at twice its old value (so the default alternative search
is 20 restarts, not 10) – spending the search budget the null no longer
needs on the side that needs it. `n_init_boot`’s meaning therefore
changes; nothing else about
[`blrt()`](https://pdvalencia.github.io/mixtureEM/reference/blrt.md)’s
interface does. Measured against the pre-change behavior on both
well-separated and weakly-separated simulated fixtures: see the account
in the package’s internal records for what moved and what did not.

### The continuous random-intercept LTA search no longer pre-fits a simpler model

`fit_lta(..., random_intercept = "continuous")`’s restart pool used to
build half its restarts by fitting a random-intercept-free model first
and seeding the intercept’s thresholds from it. It now draws a second,
independent random start instead.

**A fit of this kind can land on a different solution than it did
before**, and the change matters most if you have switched the default
priors off. With the priors in place — the default — a fit of the
benchmark this package validates against lands where it always did, on a
solution whose item probabilities are all well inside 0 and 1. With
`smoothing = 0` and the categorical Bayes constant set to zero, so that
plain maximum likelihood is what is being maximised, the deeper search
now finds a higher peak at which two item probabilities are pinned at 0
and 1 — a boundary solution, which fits better and means less.

That is a property of the likelihood rather than of this change, and it
is not really a peak: continue the fit and the log-likelihood stops
moving in the eleventh decimal while those two parameters keep growing
until the arithmetic runs out of precision. Without a prior there is
nothing there to converge to, so which values get reported is decided by
where the algorithm stops rather than by the data. **It is a reason to
leave the priors on**, which is what they are for, and a reason to read
the item probabilities of any unpenalised fit before trusting its
log-likelihood.

No public interface moves, and no other model family is affected.

### `fit_mixture()` now ranks and stops its restart search on the same objective its M-step maximises

Every M-step in the mixture engine, and the L-BFGS polish that follows
it, maximises a penalised likelihood – the weak priors `bayes_constants`
controls. Until now,
[`fit_mixture()`](https://pdvalencia.github.io/mixtureEM/reference/fit_mixture.md)’s
restart search ranked candidates, and each restart decided when to stop
iterating, on the *plain* log-likelihood instead: a different quantity
from the one every other stage was climbing, so the winner returned by
the search was not guaranteed to be the point EM had actually converged
to. This is fixed for every measurement family the engine supports,
including multiple-group and repeated-measures models and
mixed-indicator models, whose shared class weights are priced once and
whose per-block or per-item measurement terms are priced individually,
matching the multiplier each one’s own M-step already applies to an item
held invariant across occasions or groups.

**Some fitted numbers move.** A restart search that used to stop early
because the plain log-likelihood looked flat can now keep climbing the
posterior for longer, so the number of EM iterations on well-separated
fixtures can rise. `$loglik` and the information criteria built on it
are unaffected in kind – they still report the plain log-likelihood –
but the point they are evaluated at can differ from before, by the order
of magnitude the `bayes_constants` documentation now discloses (about
ten log-likelihood units at `variances = n_classes`, the package’s own
recommendation for a collapsed fit).

### Latent transition models fit three to four times faster, with identical results

The forward-backward recursion at the centre of every
[`fit_lta()`](https://pdvalencia.github.io/mixtureEM/reference/fit_lta.md)
and
[`fit_rmlca()`](https://pdvalencia.github.io/mixtureEM/reference/fit_rmlca.md)
fit now runs in the probability domain with a per-occasion scaling
constant – the standard scaled recursion (Rabiner, 1989, sec. V.A) –
instead of in log space. It was 78% of an LTA fit’s total time, and the
work it does per occasion collapses from one log-sum-exp per destination
status in each direction to a single matrix product. Two representative
fits went from 33.8 to 9.8 seconds and from 70.3 to 17.5 seconds, and
the gain grows with the number of statuses: on an eight-status model the
recursion alone is over eight times faster. Models with a random
intercept, which run one pass per quadrature node, have the most to
gain.

**No fitted number moves.** The two forms are the same arithmetic, and
the log-likelihoods of both fits above agree to every digit printed. A
regression test asserts that the two recursions agree to `1e-10` on the
case log-likelihood, the occasion-wise posteriors and the pairwise
transition counts, across two to five statuses, one to five occasions,
weighted data, and a forty-item model with response probabilities at
0.001 – the case a probability-domain recursion is usually said to fail
on, which it does not here because each occasion’s emission matrix has
its own row maximum factored out before it is exponentiated. Models
whose transition probabilities depend on covariates keep the log-space
recursion, which is the form that expresses them.

### One-step fits with covariates now use the response-pattern economy too

A `fit_mixture(n_steps = 1)` fit with categorical indicators runs its EM
iterations on the table of distinct response patterns, each carrying the
number of cases that share it, rather than on all `n` rows. Until now
that economy switched off entirely as soon as `predictors` were
supplied, because a case whose class probabilities depend on its own
covariate values is no longer interchangeable with another case that
merely gave the same answers. The right answer is to widen the key
rather than abandon it: cases are now pooled when they give the same
responses *and* carry the same covariate values, which is exactly when
two cases are interchangeable under the model. The likelihood is the
same weighted sum either way. Continuous covariates make almost every
row distinct, so nothing collapses there and nothing changes; the saving
is for discrete covariates such as sex, group or treatment arm, where a
1500-case five-item two-covariate fit collapses to 181 rows. A covariate
with any missing value is not collapsed, because the imputation those
cells receive is computed from an unweighted mean that the pattern table
would change.

**One number moves.** Random starting values are drawn per row, so a fit
that newly collapses starts its restarts from different points and may
report a different log-likelihood than it did before – a different
sample of the same likelihood surface, not a different model. This
affects only one-step categorical fits with fully observed discrete
covariates; every other fit, including every fit in the package’s own
validation set, is unchanged.

### Multi-start and bootstrap loops no longer leave cores idle

Every loop that `n_cores` spreads over workers – the multi-start search,
the bootstrap likelihood ratio test, the bootstrap standard errors and
the `K` grids of the `compare_*()` functions – now hands work out one
piece at a time instead of dividing it into fixed per-worker chunks in
advance. Random starts can differ several-fold in how long they take to
converge, and under the old scheme a worker that drew a chunk of cheap
ones sat idle until the unluckiest chunk finished. It helps most where
there are many more pieces than workers – a bootstrap likelihood ratio
test at its defaults is over two thousand fits. No fitted number moves:
which worker runs a restart was never an input to it, and results are
still returned in the order they were requested.

### Covariates may now predict the continuous random intercept itself

[`fit_lta()`](https://pdvalencia.github.io/mixtureEM/reference/fit_lta.md)
gains `predictors_random_intercept`, letting a continuous random
intercept’s factor be regressed on covariates (`f ON x`, with the
factor’s residual variance fixed at 1 and no intercept, since a location
shift of the factor is absorbed exactly by the free per-class thresholds
and is not identified). The estimator reweights the fixed quadrature
grid by an exact importance identity rather than shifting the grid per
case, so the fit costs one closed-form weighted-least-squares step per
EM iteration and no numerical optimiser. The identity itself is checked
against [`stats::integrate()`](https://rdrr.io/r/stats/integrate.html)
and the coefficients are recovered on simulated data with a known
answer; a check against a published worked example’s own covariate step
is still open (the search does not yet reliably reach the published
optimum on that data, tracked internally) and is not yet claimed. No
number a current user sees changes: this is new capability, not a change
to any previously available fit.

### `fit_lta()` gains an `"ordinal"` measurement option

Items with more than two ordered response categories can now be declared
`measurement = "ordinal"`, a cumulative-logit block that lets items with
different numbers of categories (a 3-category, 3-category and binary set
of items, for instance) share one measurement block instead of needing a
mixed specification. Without a random intercept it is numerically
identical to `measurement = "categorical"` (free per-status category
probabilities are the same model as free per-status thresholds).

`random_intercept` now accepts ordinal indicators too, in both its
`"continuous"` and `"binary"` forms, with standard errors, the robust
sandwich, the MLR scaling factor and the post-EM L-BFGS refinement all
available exactly as they already were for binary indicators. This was
checked against a published worked example, with the same estimates and
log-likelihood. No number a current user sees changes: this is new
capability, not a change to any previously available fit.

### A random intercept may now be combined with covariates and with `group`

[`fit_lta()`](https://pdvalencia.github.io/mixtureEM/reference/fit_lta.md)
previously refused to combine `random_intercept` with covariates on the
initial status or the transitions (`predictors_initial` /
`predictors_transition`). Because `group` is implemented internally as
those same covariates, the same refusal also blocked multiple-group
random-intercept fits. Both are now supported: the expectation step, the
parameter packing, the score blocks and the parameter count already
handled this combination correctly, so lifting the one guard that
refused it was what was missing. Standard errors, the robust sandwich,
the MLR scaling factor and the post-EM refinement all switch on for
these fits the same way they already do for a plain random-intercept
fit. No number a user has already seen moves: every fit that could be
estimated before this change either has no random intercept or has no
covariates, so nothing that could change does.

### `fit_lta()`’s post-EM refinement now covers random-intercept fits

The optional post-EM L-BFGS polish (`refine = TRUE`, the default)
previously declined every random-intercept fit: the penalty term the
refinement climbs alongside the likelihood had no case for a random
intercept’s free parameters (the item intercepts, the loadings, and a
discrete mixing distribution’s node masses), so climbing it would have
optimised a different objective from the one EM uses. That branch is now
implemented, mirroring the corresponding random-intercept log-prior term
for term, and a packing rule that was silently clamping the loadings to
a `[-25, 25]` box meant for logit-scale parameters is corrected.

Measured before and after on four published random-intercept examples (a
binary and a continuous random intercept, single-class and
mover-stayer), the refinement moved no log-likelihood, point estimate or
reported timing at all: in every case EM’s own restarts had already
reached the same optimum the refinement finds. No previously-reported
number changes; this only turns on an optimisation step that was
previously a documented no-op for these fits.

### `fit_lta()` reports robust standard errors and a scaling factor for random-intercept fits

A random-intercept
[`fit_lta()`](https://pdvalencia.github.io/mixtureEM/reference/fit_lta.md)
fit could report only the default (empirical-information) standard
errors: `standard_errors = "robust"` fell back silently to that same
default, and the scaling factor
[`lr_test()`](https://pdvalencia.github.io/mixtureEM/reference/lr_test.md)
needs for a proper likelihood-ratio comparison between two
random-intercept models was unavailable. Both were blocked on the same
missing piece – the internal parameter layout, packing and unpacking
functions had no case for a random intercept’s free parameters (the item
intercepts, the loadings, and a discrete mixing distribution’s node
masses), so such a fit could not be reduced to a single vector a
finite-difference Hessian could be taken of.

That packing now exists, alongside a matching case-level likelihood used
only for the Hessian (a full E-step computes more than the Hessian needs
and would make it unaffordably slow at a realistic quadrature grid).
`standard_errors = "robust"` and the scaling factor now work for every
random-intercept shape – continuous or discrete, single-class or
mover-stayer. On a published random-intercept example, the new sandwich
standard errors land within a few percent of the published robust
standard errors on every measurement parameter checked, closing a
scatter an earlier release could not explain. No previously-reported
point estimate or standard error changes: this only makes a
previously-unavailable estimator available. The post-EM refinement step
remains off for random-intercept fits.

### `fit_lta()` reports standard errors for a mover-stayer fit crossed with a random intercept

A
[`fit_lta()`](https://pdvalencia.github.io/mixtureEM/reference/fit_lta.md)
fit combining `mover_stayer = TRUE` with
`random_intercept = "continuous"` or `"binary"` previously fitted and
reported a log-likelihood but no standard errors at all: the multi-class
branch of the internal score matrix ran a plain per-class
forward-backward on the node-marginalised emission, which drops the
within-case correlation a random intercept induces, so standard errors
were declined rather than reported against the wrong likelihood.

It now runs the same random-intercept E-step the model itself is fitted
with, once per class, exactly as the single-class case already did, so
these fits report standard errors like any other supported fit.
Separately, a random intercept with a discrete (“binary”) mixing
distribution was missing a score block for its node masses, so every
binary-random-intercept fit – including single-class ones, which have
reported standard errors since an earlier release – silently treated the
node masses as known instead of estimated. That block is now included,
which is the one number this change moves for an already-supported fit:
a single-class binary-random-intercept fit’s other standard errors widen
slightly, since they are no longer conditional on the node masses. No
point estimate anywhere moves, and non-random-intercept fits are
bit-identical. The robust sandwich, the MLR scaling factor,
[`vlmr_test()`](https://pdvalencia.github.io/mixtureEM/reference/vlmr_test.md)
and the post-EM L-BFGS refinement remain off for every random-intercept
fit, unchanged.

### `fit_lta()` reports standard errors for a tied mover-stayer fit

A mover-stayer
[`fit_lta()`](https://pdvalencia.github.io/mixtureEM/reference/fit_lta.md)
fitted with `tie_initial_status = TRUE` – one shared starting-point
distribution across the mover and stayer classes, instead of a separate
one for each – previously reported a log-likelihood but no standard
errors at all. The internal parameter layout still described one free
initial-status block per class regardless of tying, which would have
silently misreported a tied fit’s uncertainty as though the classes were
independent, so it declined instead.

It now collapses the tied classes into the one shared block the model
actually has, in the parameter layout, the packing/unpacking round trip,
the per-case score matrix and the Bayesian prior alike, and standard
errors are reported like any other supported fit. This also switches on
the post-EM L-BFGS refinement for tied non-RI fits, which had never run
for them before – the refinement never lowers the fitted objective, and
it left every previously-validated tied-fit log-likelihood on the
internal Mood benchmark unchanged to five decimals. Untied fits, and
mover-stayer fits crossed with a random intercept, are unaffected.

### `fit_lta()` polishes and reports standard errors for a mixture over chains

A latent transition model fitted with `n_classes` greater than 1 – a
mixture of several possible transition “storylines,” each with its own
initial status prevalences and transition matrices – previously declined
both the post-EM L-BFGS refinement and standard errors: `refine = TRUE`
was a silent no-op, and
[`summary()`](https://rdrr.io/r/base/summary.html) printed a note that
no standard errors were available. Both were declined because the
internal score matrix, the object both consumers are built on, did not
have a term for the class-mixing weights or for the fact that every
other parameter becomes class-conditional once more than one chain is in
the mixture.

It now does. The class-mixing proportions get their own
multinomial-logit score block, anchored on the last class the same way
the initial status is anchored on the last status; every existing block
– the initial status and the transitions – is scaled by the case’s
posterior probability of belonging to that class, licensed by the same
identity that already lets EM train a mixture at all (Louis, 1982): the
gradient of a mixture’s observed-data log-likelihood is the
posterior-weighted sum of the gradients of its complete-data,
class-conditional log-likelihoods. The shared measurement model’s score
is unaffected in form – it already read the class-mixed status
posterior, because the M-step’s own update does – and is simply computed
alongside the rest instead of being unreachable.

This is the same score matrix the post-EM refinement, the standard
errors, and the scaled log-likelihood-difference test for nested models
all read from one place, so all three become available for a mixture
over chains at once, for the measurement families they were already
available for (binary and continuous indicators). A covariate-driven
initial status or transition model is unaffected and still declines
both, since its free parameters are case-level regression coefficients
the same score blocks cannot describe.

No previously-reported number moves: every model this affects previously
returned `NULL` standard errors and an unrefined fit, so there is
nothing on record to compare against. The analytic gradient this adds is
checked against central finite differences on a synthetic two-class
fixture, the same way the single-chain refinement already was.

### The transition prior is one pseudo-case per matrix, not per row

`fit_lta(smoothing = )` is documented as a number of pseudo-cases, and
it was adding that many to *every origin row* of every transition
matrix. A K-status model therefore carried K times the mass the number
implies. The constant is now spread over the whole conditional table: a
chained latent transition model makes the previous status a predictor of
the next, so the prior divides by the number of predictor patterns, as
it already did for the initial status prevalences. Those were already
right, and so was every model with one occasion; only the transitions
were affected.

The measurement prior ran the other way. Under measurement invariance
the occasions are pooled into one update, and
`bayes_constants$categorical` was applied once to the pooled counts.
There is one measurement equation per occasion and the constant belongs
on each of them, so an item held invariant across T occasions now
carries T times what it carried before.

Numbers move only where a prior is actually switched on. Every fit with
`smoothing = 0` and `bayes_constants` zeroed is unchanged to the last
bit, on all four benchmarks checked.

Where the priors are on, the two corrections pull in opposite directions
and which one dominates depends on the model. A model with many statuses
and few occasions loses more transition prior than it gains measurement
prior and ends up closer to unpenalised maximum likelihood: on a
four-status three-occasion fit the log-likelihood rises by 0.30, and on
a five-occasion two-status model the gap to the unpenalised maximum
halves, from 0.73 to 0.35. A model with many occasions and few statuses
goes the other way, because the measurement prior it gains is the larger
of the two: a five-occasion two-status fit with an invariant single
indicator drops by 0.02, and the two-occasion four-status benchmark by
0.15. Both directions are the documented constants being applied as
documented; neither is a regression.

`$smoothing_influence` is recalibrated to match, so the reported pull is
a row’s real share rather than K times it, and the five-percent warning
now fires on rows that genuinely are that thin.

### `fit_lta()` stops and ranks restarts on the objective it is climbing

The M-step and the L-BFGS refinement maximise the penalised objective –
the log-likelihood plus the priors above – while the EM convergence test
and the choice of the best random start compared the plain
log-likelihood. The plain log-likelihood is not monotone under a
penalised M-step, so the stopping rule could fire early, late or on
noise, and the winning restart could be a point the search had not
converged to: a restart’s penalised value and its plain log-likelihood
are not monotonically related, so the two rankings disagree. Both now
use the penalised objective.

`loglik` still reports the plain log-likelihood. Every information
criterion,
[`lr_test()`](https://pdvalencia.github.io/mixtureEM/reference/lr_test.md),
[`lta_g2()`](https://pdvalencia.github.io/mixtureEM/reference/lta_g2.md)
and every published comparison is defined on it, and none of them
changes meaning. Where the exact penalised objective cannot be written
down – Gaussian, count and polytomous indicators, whose measurement
priors are not the marginal-preserving Beta one – the old rule is kept
rather than an approximate objective used, since an incomplete penalty
would not be monotone either.

The practical gain is in how often the search agrees with itself. On a
five-occasion model the number of random starts reaching the reported
solution went from 2 of 40 to 40 of 40, and on a four-status
two-occasion benchmark from 1 of 20 to 20 of 20; a four-status
three-occasion fit converged in 349 EM iterations against 546. And with
both changes together, one benchmark’s log-posterior moves from
-5065.089 to -5062.425, a gain of 2.66 on the objective the search is
now actually climbing.

### `n_cores` can be set once for a session, and the workers are now kept

Every function that spreads work over processes –
[`fit_mixture()`](https://pdvalencia.github.io/mixtureEM/reference/fit_mixture.md),
[`fit_lta()`](https://pdvalencia.github.io/mixtureEM/reference/fit_lta.md),
[`compare_mixtures()`](https://pdvalencia.github.io/mixtureEM/reference/compare_mixtures.md),
[`blrt()`](https://pdvalencia.github.io/mixtureEM/reference/blrt.md),
[`bivariate_residuals()`](https://pdvalencia.github.io/mixtureEM/reference/bivariate_residuals.md),
[`bootstrap_covariates()`](https://pdvalencia.github.io/mixtureEM/reference/bootstrap_covariates.md)
– takes `n_cores`, and each of them defaulted it to one.
`options(mixtureEM.n_cores = 4)` now supplies that default for a whole
session. An argument passed to a particular call still wins over it, and
with the option unset nothing has changed, so an installation that never
sets it behaves exactly as before. The point is that the slowest things
in the package are the ones a user is least likely to remember to pass
an argument to.

More importantly, the pool of worker processes is now built once and
reused for the rest of the session instead of being started and shut
down inside every parallel call. Starting one is not cheap: on a
fourteen-core machine, spawning the workers and loading the package onto
them took about eleven seconds. Paid once per call, that was longer than
most single fits, so `n_cores` sped up only the very largest jobs and
quietly slowed down everything else – a
[`compare_mixtures()`](https://pdvalencia.github.io/mixtureEM/reference/compare_mixtures.md)
sweep paid it once per K, and a validation run once per fit. Paid once
per session it disappears: on a 3-class, 7-item binary fit with twenty
restarts, the second and subsequent parallel fits ran in 1.3 seconds
against 4.3 sequential.

Nothing about reproducibility changes, and that is the property that
makes this safe. Starting values are drawn in the calling session, in
the order the sequential search would have drawn them, and workers never
draw random numbers; a fit is therefore identical at every `n_cores`,
down to the last bit. That equality is now asserted directly in the test
suite, which it had never been.

Two related corrections. The bootstrap loops in
[`blrt()`](https://pdvalencia.github.io/mixtureEM/reference/blrt.md),
[`bivariate_residuals()`](https://pdvalencia.github.io/mixtureEM/reference/bivariate_residuals.md)
and
[`bootstrap_covariates()`](https://pdvalencia.github.io/mixtureEM/reference/bootstrap_covariates.md)
now fit their replicates with `n_cores = 1` explicitly: a replicate is
what the workers are already running, and without this a session-wide
option would have had each of them try to spread its own restarts again.
And a worker pool that has died between calls is detected and rebuilt
rather than used.

### A latent transition model is fitted on its response-pattern table

[`fit_lta()`](https://pdvalencia.github.io/mixtureEM/reference/fit_lta.md)
now collapses the data to one row per distinct response pattern for the
duration of the search, carrying the number of cases behind each pattern
as a frequency weight, and puts the fit back on the full sample before
anything per-case is read off it. The likelihood is a weighted sum over
cases either way, so this is arithmetic saved rather than a change of
estimator: the fitted parameters, the log-likelihood, the information
criteria, the entropy, the posteriors and the standard errors are all
bit-for-bit what they were.

Categorical panel data repeats itself heavily, which is what makes the
saving worth having. A benchmark of five binary items measured at each
of two occasions on 3,092 respondents holds 718 distinct answer
patterns, so three quarters of every forward-backward pass was the same
arithmetic done again. On that benchmark, a four-status invariant model
with six restarts went from a median of 76.5 seconds to 22.1, a speed-up
of 3.46x, with the log-likelihood, BIC and entropy identical to every
digit they are stored to.

[`fit_mixture()`](https://pdvalencia.github.io/mixtureEM/reference/fit_mixture.md)
has fitted its categorical measurement models this way for some time.
[`fit_lta()`](https://pdvalencia.github.io/mixtureEM/reference/fit_lta.md)
runs a separate driver, because it needs the forward-backward recursion,
and the pattern table never reached it. It is also exactly what
`weights =` with `weight_type = "frequency"` already let a user do by
hand.

The collapse is skipped where it would not be the same fit: with
covariates on the initial status or the transitions, with a grouping
variable, or under a complex survey design, since all of those are
defined per case and two people with the same answers but different
covariates are not one row. It is also skipped for continuous
indicators, which have no duplicate rows to find, and whenever fewer
than half the rows are duplicates.

### `print()` on a refined latent transition model reported zero iterations

The L-BFGS refinement added in this development version re-runs the
E-step to write its posteriors back, and that reset the iteration
counter, so any
[`fit_lta()`](https://pdvalencia.github.io/mixtureEM/reference/fit_lta.md)
fit the refinement improved printed “Converged: TRUE (in 0 iterations)”.
The count reported is now the one the EM search actually ran. No
estimate, standard error or fit index was affected.

### A scaled difference test, and robust standard errors, for latent transition models

[`lr_test()`](https://pdvalencia.github.io/mixtureEM/reference/lr_test.md)
gains a `scaled` argument. Its default, `"auto"`, is exactly the
behaviour of previous versions: the Satorra-Bentler/Asparouhov
correction is applied where it is needed for validity, under sampling
weights or a complex survey design, and nowhere else. No number any
existing call returns has moved. `scaled = "yes"` asks for the
correction on an unweighted pair as well, which is the robust
(MLR-scaled) difference test; `scaled = "no"` suppresses it.

The correction was previously available only for cross-sectional
mixtures, because the scaling factor is computed from the model’s
parameters on an unconstrained scale and the latent transition models
had no such packing when that code was written. They have one now, and
[`lr_test()`](https://pdvalencia.github.io/mixtureEM/reference/lr_test.md)
dispatches to it. A measurement-invariance test across time - the usual
reason to compare two latent transition models - can therefore be
reported in its scaled form directly, without assembling it by hand from
the two fits’ scaling factors.

Two things the correction cannot do, and refuses rather than
approximates. It needs both models packed on an unconstrained scale, so
a latent transition model with covariates, with more than one latent
class, or with a measurement family whose parameters are not all free
returns an error under `scaled = "yes"` naming which of those applied.
And the scaled statistic can come out negative, which is a known
property of the correction rather than a fault in the fit; when it does,
the unscaled statistic in `statistic_raw` is the one to report.

[`fit_lta()`](https://pdvalencia.github.io/mixtureEM/reference/fit_lta.md)
gains `standard_errors = "robust"` in the same machinery. The default
remains the outer product of the case-level scores; `"robust"` returns
the sandwich estimator with the observed information as its bread, the
textbook form of the estimator. It is opt-in because it costs a
finite-difference Hessian - on the order of `2p(p + 1)` likelihood
evaluations, minutes rather than seconds - and it falls back silently to
the default estimator for the models it cannot pack, reporting through
[`summary()`](https://rdrr.io/r/base/summary.html) which of the two was
used. `standard_errors` previously accepted only `TRUE` and `FALSE`, and
silently computed nothing at all when handed anything else; it now
validates its argument.

### `fit_lta()` now refines its solutions the way the other models do

Every start that runs to convergence is followed by an L-BFGS climb on
the same penalised objective the EM steps maximise, and the starts are
then ranked on the refined log-likelihoods rather than on EM’s own.
[`fit_mixture()`](https://pdvalencia.github.io/mixtureEM/reference/fit_mixture.md)
has refined its fits this way since the mixture engine was written; the
latent transition models are fitted by a separate driver, because they
need the forward-backward recursion, and that driver had no equivalent.
[`fit_lta()`](https://pdvalencia.github.io/mixtureEM/reference/fit_lta.md)
was the one estimation path in the package where EM’s last mile was
walked rather than jumped.

It matters most where it is hardest to see. EM converges to a fixed
point of its own surrogate function, which on a near-flat stretch of the
likelihood can sit measurably short of the maximum, and no number of
extra restarts and no change of seed will move it - the fit reports
convergence and is simply not at the top. Tightening `tol` gets there
eventually, at the cost of thousands of further iterations. The climb
steps across in one move instead.

Log-likelihoods from
[`fit_lta()`](https://pdvalencia.github.io/mixtureEM/reference/fit_lta.md)
may therefore differ slightly from previous versions. They will not be
lower: the climb never returns a fit worse than the one it was handed,
and the reported parameter count is unchanged. Turn it off with
`refine = FALSE`. It is a no-op, and the fit is unchanged, for models
whose free parameters it cannot differentiate - covariate models,
mixtures over chains, and measurement families other than binary and
continuous.

The gradient it climbs is the one `.lta_standard_errors()` already
computed for its own purposes, so the two now share a single
implementation of the score matrix and cannot drift apart.

### New: `refine_from`, for continuing a fit you have already run

[`fit_lta()`](https://pdvalencia.github.io/mixtureEM/reference/fit_lta.md)
and
[`fit_mixture()`](https://pdvalencia.github.io/mixtureEM/reference/fit_mixture.md)
gain a `refine_from` argument. Pass a fitted model of the same shape and
the fit seeds one EM run from that model’s own converged parameters and
carries it on under this call’s `tol` and `max_iter`, running no random
restarts. It is the answer to a common and expensive situation: a search
over many starts has already found the right hill, and all that is
wanted now is to climb the last of it under a tighter stopping rule.
Refitting from scratch pays the tight rule on every restart when it is
needed on one.
[`fit_gmm()`](https://pdvalencia.github.io/mixtureEM/reference/fit_gmm.md)
and
[`fit_rmlca()`](https://pdvalencia.github.io/mixtureEM/reference/fit_rmlca.md)
inherit it through the arguments they pass to
[`fit_mixture()`](https://pdvalencia.github.io/mixtureEM/reference/fit_mixture.md).

This is not `fit_mixture(start_from = )` and the two cannot be combined.
`start_from` *replaces* a search that has not happened, which is why it
is available only alongside `group_prevalence_equal`, where every
solution the search could find is the same one relabelled. `refine_from`
sits downstream of a search that has already run and only continues its
winner, so nothing is skipped and no such argument is needed. Passing
`n_init` alongside `refine_from` is an error rather than a silent
override, and a refined fit reports one requested start, so the
replication warning cannot advise raising a restart budget on a fit that
never ran a pool.

### `absolute_fit()` and `lta_g2()` now work on an LTA with missing data

[`absolute_fit()`](https://pdvalencia.github.io/mixtureEM/reference/absolute_fit.md)
refused any
[`fit_lta()`](https://pdvalencia.github.io/mixtureEM/reference/fit_lta.md)
model whose indicators had missing values, and
[`lta_g2()`](https://pdvalencia.github.io/mixtureEM/reference/lta_g2.md),
which is a thin wrapper over it, therefore returned `NULL` for that
whole class of model with only a message to say why. Since an LTA is
very often fitted to data where a case is observed at one occasion and
not another, this was most of the realistic uses of both functions. The
missing-data (MAR) branch now serves an `lta_model` as well as a
[`fit_mixture()`](https://pdvalencia.github.io/mixtureEM/reference/fit_mixture.md)
one.

Nothing new had to be derived to do it. A `T`-occasion, `K`-status
latent transition model *is* a `K^T`-class latent class model whose
components are the status paths, with each indicator loading on its own
occasion’s status, so the existing machinery runs unchanged once the
model is handed to it in that form. Note this is a rewrite rather than a
re-parameterisation: the per-case log-likelihood of the flattened model
reproduces the LTA’s own to machine precision.

The statistics follow the same conventions as before – `df = W - 1 - P`
on the full crossing of indicator categories, with the model-plus-MCAR
block reported underneath – so an LTA’s absolute fit is directly
comparable with a
[`fit_mixture()`](https://pdvalencia.github.io/mixtureEM/reference/fit_mixture.md)
model’s.
[`absolute_fit()`](https://pdvalencia.github.io/mixtureEM/reference/absolute_fit.md)
refuses, with a message naming both quantities, when the `W`-cell table
crossed against the `K^T` paths is too large to score.

### Fixed: `transition_patterns()`’s size guard could not fire

[`transition_patterns()`](https://pdvalencia.github.io/mixtureEM/reference/transition_patterns.md)
refuses a model with more than 10,000 status patterns, but the check sat
inside the `type = "posterior"` branch and ran *after* the `K^T` grid
had been built – so it was consulted only once the enumeration it exists
to prevent had already been allocated, and a model genuinely large
enough to need it exhausted memory before reaching it. The check now
runs before the grid, and applies to every `type`, which is the honest
scope: the table has one row per pattern whatever `type` is asked for,
so no `type` escapes `K^T`. The documentation claimed `"model"` was
“cheap at any number of occasions” and `"modal"` “scales to any number
of occasions”; neither was true, and both now say so, pointing at
[`transition_matrix()`](https://pdvalencia.github.io/mixtureEM/reference/transition_matrix.md),
[`status_prevalences()`](https://pdvalencia.github.io/mixtureEM/reference/status_prevalences.md)
and `class_assignments(object, "viterbi")` as the summaries that are
actually bounded by something other than `K^T`.

### `transition_patterns()`, and CAIC / AIC3 / ICL in the comparison tables

*(These shipped alongside the entropy work below and were left out of
this file at the time.)*

[`transition_patterns()`](https://pdvalencia.github.io/mixtureEM/reference/transition_patterns.md)
is a new exported function giving the joint distribution of latent
status across every occasion at once, which neither
[`transition_matrix()`](https://pdvalencia.github.io/mixtureEM/reference/transition_matrix.md)
nor
[`status_prevalences()`](https://pdvalencia.github.io/mixtureEM/reference/status_prevalences.md)
can produce since each looks at only one or two occasions at a time. It
offers a model-implied table, an exact posterior table, and a modal
table from the Viterbi decoding. The more common classification table
for a latent transition model is the per-occasion cross-tab rather than
this joint decode; the documentation says so, and says how to get it.

[`compare_mixtures()`](https://pdvalencia.github.io/mixtureEM/reference/compare_mixtures.md)
and
[`compare_longitudinal()`](https://pdvalencia.github.io/mixtureEM/reference/compare_longitudinal.md)
gain `CAIC`, `AIC3` and `ICL` columns in `fit_table`, alongside the
AIC/BIC/SABIC already there. CAIC and AIC3 apply a heavier per-parameter
penalty than BIC; ICL is BIC penalised further by classification
entropy. The `-> Best model` line and `best_k` are unchanged and still
choose by BIC alone – the new columns are for comparison, not selection.
[`print()`](https://rdrr.io/r/base/print.html) for a single fit is
deliberately unchanged, so a printed model and a compared range do not
show two different sets of numbers for the ordinary case; the fuller set
stays reachable through `fit_table` and `$metrics`.

[`fit_lta()`](https://pdvalencia.github.io/mixtureEM/reference/fit_lta.md)
also gains `metrics$entropy_by_occasion`, one relative-entropy number
per occasion rather than the single number pooled across all of them,
printed by [`summary()`](https://rdrr.io/r/base/summary.html) and
documented in
[`?fit_lta`](https://pdvalencia.github.io/mixtureEM/reference/fit_lta.md).

### Changed: `fit_lta()`’s headline entropy is now the joint status-path entropy

[`fit_lta()`](https://pdvalencia.github.io/mixtureEM/reference/fit_lta.md)’s
`metrics$entropy` is now the relative entropy of the joint latent-status
path, rather than the sum of the per-occasion classification entropies.
The normalising constant is unchanged. The new figure is the entropy of
one classification – a case’s whole status path – while the previous
figure was always slightly higher and was not the entropy of any single
classification. Values move by roughly 0.005 on a two-occasion model.

### Fixed: `fit_ml()`’s written-back posteriors were still wrong after the orientation fix

The orientation fix below removed a stray transpose, but the block that
wrote `log_resp`/`lower_bound` back after the EM loop was recomputing a
posterior from scratch – a fresh E-step on the raw indicators recombined
with the fitted structural model – rather than reading off the
classification-weight matrix the EM loop was already maximising the
structural model against every iteration. The two are not the same
quantity: the recomputation does not correspond to Vermunt’s (2010)
derivation of the step-3 likelihood, and its “Overall” mean class
probabilities were not the step-3 posteriors that derivation defines,
which a benchmark data set made visible. `fit_ml()` now returns that
internal matrix directly. Coefficients and standard errors are
unaffected, since they come from the EM loop’s own `m_step()`, not from
this write-back; only the posterior class probabilities returned by
[`add_covariates()`](https://pdvalencia.github.io/mixtureEM/reference/add_covariates.md)
and
[`add_outcome()`](https://pdvalencia.github.io/mixtureEM/reference/add_outcome.md)
under `correction = "ML"` change, and so do any diagnostics computed
from them (entropy, the reported log-likelihood/AIC/BIC/SABIC).

### Add global (Viterbi) decoding for `fit_lta()`

[`class_assignments()`](https://pdvalencia.github.io/mixtureEM/reference/class_assignments.md)
on an `lta_model` decoded locally only: it read the occasion-by-occasion
posterior and took the modal status at each occasion separately. That
can return a status sequence the fitted model itself gives zero
probability, if the transition between two locally-favoured statuses is
one `forbidden_transitions` rules out or the fit merely scores as very
unlikely, and a user reading off “each case’s trajectory through the
statuses” is the single most common use of this function.
`type = "viterbi"` adds global decoding: the single most probable status
*sequence*, via the max-product form of the same forward recursion
[`class_assignments()`](https://pdvalencia.github.io/mixtureEM/reference/class_assignments.md)
already runs, with the backward pass a max instead of a traceback
(Bartolucci, Farcomeni & Pennoni, 2013, sec. 7.5.2). On a fixture with a
monotone three-stage design and every backward transition forbidden,
local decoding crosses a structurally zero transition for 1 of 400
cases; global decoding never can, by construction, and the two decodings
disagree on the path for 104 of those 400. With `n_classes` \> 1 the
class and the path are decoded jointly, which is the model’s own MAP and
not the same question as “the best path within the marginally modal
class”: on a mover-stayer fixture, 55 of the 301 cases jointly assigned
to the stayer class had a *locally* decoded path that moved, which
cannot happen once class and path are decoded together, and the jointly
decoded class itself differs from the marginal modal class for 27.6% of
cases. The returned path carries its own posterior probability as
`attr(, "probability")` and, with more than one class, the decoded class
as `attr(, "class_assigned")`. No existing return value or fitted number
changes.

### Fix `lr_test()`’s and `vlmr_test()`’s scaled statistic for a one-step covariate model

`.step1_pack_sm()` packed a covariate structural model’s coefficients on
the assumption that the reference class was always the last one
internally. `sort_model_classes()` does not guarantee that, so on a fit
where the reference class landed elsewhere, packing kept the wrong row
of coefficients and discarded a real one before computing the scaled
test’s information matrix. This only affected
[`lr_test()`](https://pdvalencia.github.io/mixtureEM/reference/lr_test.md)/[`vlmr_test()`](https://pdvalencia.github.io/mixtureEM/reference/vlmr_test.md)
comparisons involving a
`fit_mixture(..., group_effects = "prevalence"/"both", n_steps = 1)` fit
under sampling weights or a survey design; unweighted comparisons and
three-step (default) fits used a different, unaffected code path. Fixed
by recentring the coefficients on the reference row before packing,
which is mathematically a no-op for the fitted model. On a 3-class,
2-group weighted comparison the per-model scaling factors are now in the
right order and within 0.1% of the values the definition gives, where
before the packing error had them collapsed and crossed.

### Documentation: four citations on class enumeration and the three-step design

[`?compare_mixtures`](https://pdvalencia.github.io/mixtureEM/reference/compare_mixtures.md)
and
[`vignette("class_enumeration")`](https://pdvalencia.github.io/mixtureEM/articles/class_enumeration.md)
now cite evidence against dropping a small class on a rule of thumb (Kim
et al., 2026), and
[`vignette("class_enumeration")`](https://pdvalencia.github.io/mixtureEM/articles/class_enumeration.md)
and
[`vignette("growth_mixture")`](https://pdvalencia.github.io/mixtureEM/articles/growth_mixture.md)
now recommend enumerating with the least restrictive within-class or
within-trajectory model available before imposing structure (Liu, 2011;
Stafford, 2019; Peugh & Fan, 2013).
[`?add_covariates`](https://pdvalencia.github.io/mixtureEM/reference/add_covariates.md)
cites the failure mode of the one-step alternative this package’s
three-step design avoids (Jiang, Elliott, Sammel & Wang, 2016). No
fitted number or default changes.

### Documentation: `mglca_yrbs.Rmd`’s invariance argument no longer reads BIC as an effect-size judgement

The vignette rejected measurement invariance by likelihood-ratio test,
then carried the invariant model forward and cited BIC’s preference for
it as evidence the departure was small. Finch (2015) measures
information criteria’s power against measurement noninvariance in
multiple-group latent class models directly and finds it near zero at
designs like this vignette’s; a BIC preference is weak evidence for
invariance, not evidence of a small effect. The vignette now states the
actual reason (the likelihood-ratio test has power against departures
too small to matter at this N), notes that the four grades are unequal
in size, and flags that testing prevalence after rejecting invariance
departs from the usual sequencing rule. The conclusion carried forward,
and every fitted number, are unchanged.

### Fixed: `fit_ml()` wrote step-3 ML-corrected posteriors in the wrong orientation

The classification-error matrix was applied transposed when `fit_ml()`
wrote back `log_resp`/`lower_bound` after its EM loop. The fitted
structural-model coefficients were unaffected – they come out of the EM
loop itself, which used the matrix correctly – but the posterior class
probabilities returned alongside them were not, under both modal and
proportional assignment. Posteriors from `fit_ml()` change; coefficients
do not.

### Changed: `blrt()` now refuses a weighted or design-based comparison

[`blrt()`](https://pdvalencia.github.io/mixtureEM/reference/blrt.md)’s
bootstrap null distribution is drawn i.i.d. – no weights, no clustering
– while a fit made under `weights`, `strata`, or `cluster` carries them
in its observed statistic. The two were never comparable, and nothing
said so.
[`blrt()`](https://pdvalencia.github.io/mixtureEM/reference/blrt.md) now
stops rather than returning a p-value from the wrong null; there is no
correction for this yet. Refit without the design arguments, or treat
the result as a diagnostic rather than a calibrated test.

### Fixed: `lr_test()` had no scaling correction under sampling weights or a survey design

Under sampling weights, or a complex survey design (`strata`/`cluster`),
the log-likelihoods
[`lr_test()`](https://pdvalencia.github.io/mixtureEM/reference/lr_test.md)
differences are pseudo-likelihoods, not likelihoods, so the plain
`-2 x diff` it computed is not asymptotically chi-square on `df`. It is
now corrected automatically: whichever of the two models carries weights
or a design gets the Satorra-Bentler/Asparouhov scaling factor applied,
with the raw and scaled statistics both reported. Frequency weights are
unaffected, since a frequency of 10 is ten identical cases and its
likelihood is a true likelihood rather than a pseudo one.

The correction now also reaches a fit that carries a `group`/covariate
structural model – exactly the shape a weighted multiple-group
invariance test combines from `vignette("mglca_yrbs")` and
[`vignette("survey_lca")`](https://pdvalencia.github.io/mixtureEM/articles/survey_lca.md)
– provided the class-membership regression was fit jointly with the
measurement model (`n_steps = 1`, the way both vignettes already call
[`fit_mixture()`](https://pdvalencia.github.io/mixtureEM/reference/fit_mixture.md)).
A fit whose structural model uses the `group_prevalence_equal`
parameterisation, or whose measurement family has no unconstrained
packing, still refuses with an explanation naming
[`wald_omnibus_test()`](https://pdvalencia.github.io/mixtureEM/reference/wald_omnibus_test.md)
and
[`analytical_wald_test()`](https://pdvalencia.github.io/mixtureEM/reference/analytical_wald_test.md)
as the tests that remain valid under the design, rather than silently
returning an uncorrected number.
[`longitudinal_lrt()`](https://pdvalencia.github.io/mixtureEM/reference/longitudinal_lrt.md)
inherits the same behavior, since it only delegates to
[`lr_test()`](https://pdvalencia.github.io/mixtureEM/reference/lr_test.md).

A second, unrelated defect surfaced while extending the correction to
structural models and is fixed alongside it: comparing two
multiple-group fits at the *default* (3-step) estimation setting
differenced two step-3 pseudo-likelihoods of the class-membership
regression, not the joint models’ own log-likelihoods, and could return
a negative, meaningless statistic.
[`lr_test()`](https://pdvalencia.github.io/mixtureEM/reference/lr_test.md)
now refuses that comparison outright, naming `n_steps = 1` as the fix,
rather than returning a number that happens to look plausible.

No previously-shipped call is affected: every
[`lr_test()`](https://pdvalencia.github.io/mixtureEM/reference/lr_test.md)
call in the package’s own vignettes fits without weights, so their
printed statistics are unchanged. References: Asparouhov, T. (2005).
Sampling weights in latent variable modeling. *Structural Equation
Modeling*, 12(3), 411-434. Satorra, A., & Bentler, P. M. (1988). Scaling
corrections for chi-square statistics in covariance structure analysis.
*1988 Proceedings of the American Statistical Association*, 308-313.

### Faster: the class-membership regression no longer re-fits on every row of every EM iteration

`.fit_mnl()`, the multinomial logistic regression behind a covariate or
group structural model, ran a full `optim(method = "BFGS")` on all `n`
rows in every M-step of every EM iteration, even when those rows carried
only a handful of distinct covariate patterns. On a 13,840-row,
four-group fit that regression was 99% of the cost of a grouped
iteration. It now fits on the table of unique covariate patterns
whenever fewer than half the rows are distinct, which is the ordinary
case for a grouping variable or a set of dummies. This is exact, not an
approximation: the objective, its gradient and its Hessian depend on the
rows only through per-pattern sums, so a pattern’s rows can be replaced
by their weighted mean responsibility carrying the pattern’s total
weight. A regression on continuous covariates has no duplicate rows to
exploit and runs the same code as before.

A converged five-class, four-group fit on that data ran 17x faster with
an identical iteration count and a log-likelihood agreeing to 8
significant figures; `vignettes/mglca_yrbs.Rmd`, which fits several such
models, knits in about 23 minutes where it used to take roughly 2 hours.
No fitted value, standard error or printed number changes.

### Added: `start_from`, an anchored fit for the per-class prevalence restriction

[`fit_mixture()`](https://pdvalencia.github.io/mixtureEM/reference/fit_mixture.md)
gains `start_from`, which anchors a `group_prevalence_equal` fit at an
unrestricted fit’s own solution instead of searching from random starts.
Without it the per-class restriction cannot be tested at all on data
whose classes sit close together: the restricted model’s likelihood is
unchanged by relabelling, so a search returns whichever class is
cheapest to freeze no matter which one was asked for. It is the only
place in the package where a starting value replaces the search rather
than competing with it, and it is refused outside
`group_prevalence_equal`.

### Fixed: `class_sizes()` reported a `group_prevalence_equal` fit’s per-group class sizes against the wrong classes

[`class_sizes()`](https://pdvalencia.github.io/mixtureEM/reference/class_sizes.md)
reported a `group_prevalence_equal` fit’s per-group class sizes against
the wrong classes. The `G x K` matrix of per-group class probabilities
is indexed by class on its columns rather than its rows, and the routine
that sorts a fitted model’s classes by size permuted every other
structural parameter but not that one, so the per-group breakdown, the
stored matrix and the record of which class was restricted were all left
in the pre-sort labelling while the item parameters and posteriors
moved. No log-likelihood, parameter count or likelihood-ratio test is
affected — the sort runs after fitting and only relabels — but which
class each per-group figure belonged to was wrong whenever the classes
did not already happen to be in size order. Fits made through the
ordinary `group_effects = "prevalence"` route were never affected.

### Fixed: `absolute_fit()` and `bivariate_residuals()` on a `group_effects = "measurement"` fit

Both statistics used to be computed over the padded J\*Q item matrix a
multiple-group measurement fit stores internally, treating every group’s
copy of each item as a distinct item. That made the implied contingency
table `prod(levels)^Q` cells instead of the `Q * prod(levels)` a
`P(y | group)` model actually implies – silently, since the wrong table
is still a real table and the wrong `df` still produces a p-value, just
the wrong one (an inflated `df` from the padded table understating the
discrepancy between model and data, not a refusal). Both functions now
condition on the group:
[`absolute_fit()`](https://pdvalencia.github.io/mixtureEM/reference/absolute_fit.md)’s
degrees of freedom are `Q(W - 1) - npar` (which is today’s formula at
`Q = 1`, so an ungrouped fit is unaffected), and
[`bivariate_residuals()`](https://pdvalencia.github.io/mixtureEM/reference/bivariate_residuals.md)
returns one item-by-item matrix combining every group’s own pairwise
chi-square rather than a mostly-`NA` matrix duplicated `Q` times. Both
attach the per-group breakdown (`$by_group` / `attr(x, "by_group")`)
alongside the combined statistic. `group_effects = "both"` fits always
carry a covariate structural model for the prevalence effect and were,
and remain, refused outright by the existing conditional-model check –
refit with `group_effects = "measurement"` to check the measurement side
on its own.

### Documentation: the group-dummy Wald test and a `"categorical"` block’s parameter count

[`?fit_mixture`](https://pdvalencia.github.io/mixtureEM/reference/fit_mixture.md)’s
`group_effects` argument now warns against testing “is this class the
same size in every group” with
[`analytical_wald_test()`](https://pdvalencia.github.io/mixtureEM/reference/analytical_wald_test.md)
on the group dummies: that test asks whether a class’s log-odds departs
from the reference group’s, a comparison relative to the group average
rather than a literal constancy test, and the two can disagree.
`group_prevalence_equal` plus
[`lr_test()`](https://pdvalencia.github.io/mixtureEM/reference/lr_test.md)
is the exact test, and the multiple-group vignette now makes the same
point where it demonstrates that route.

[`?fit_mixture`](https://pdvalencia.github.io/mixtureEM/reference/fit_mixture.md)’s
`measurement` argument now documents a real counting limitation: a
single `"categorical"` block uses one `max_val` for the whole block, so
an item with fewer levels than the block’s maximum is still charged for
that maximum, inflating `n_params`, AIC and BIC. The mixed `list`
spelling, splitting items by their own level count, is the remedy.

### Fixed: `n_cores` was undocumented on four entry points

`n_cores` was added to
[`bivariate_residuals()`](https://pdvalencia.github.io/mixtureEM/reference/bivariate_residuals.md),
[`bootstrap_covariates()`](https://pdvalencia.github.io/mixtureEM/reference/bootstrap_covariates.md),
[`compare_mixtures()`](https://pdvalencia.github.io/mixtureEM/reference/compare_mixtures.md)
and
[`fit_mixture_internal()`](https://pdvalencia.github.io/mixtureEM/reference/fit_mixture_internal.md)
when parallel restarts landed, but the `@param` block was only written
for two of the six functions that gained the argument. `R CMD check`
flagged the other four as an `Rd \usage sections` warning. All four now
document what `n_cores` spreads across for that function (bootstrap
replicates or random starts). No code changed and no fitted number
moves.

### Added: partial measurement invariance across groups now works with mixed-type indicators

`group_invariant_items` (and the corresponding partial invariance in
[`fit_rmlca()`](https://pdvalencia.github.io/mixtureEM/reference/fit_rmlca.md)/[`fit_lta()`](https://pdvalencia.github.io/mixtureEM/reference/fit_lta.md))
used to refuse a mixed (list) `measurement` outright rather than risk
it: the item-to-column bookkeeping and the parameter count both assumed
every item cost the same, which is only true when every item is the same
type. Both now resolve an item to its own sub-model first, so a
partially-invariant model can mix binary and categorical (or continuous)
indicators freely, and a fit’s `n_params` counts each item’s own
parameter cost rather than an average across types. No
previously-reachable fitted number moves.

### Changed: `fit_lta()` now warns when `bayes_constants$latent` is set

[`fit_lta()`](https://pdvalencia.github.io/mixtureEM/reference/fit_lta.md)
has always accepted all four `bayes_constants` names, but the
initial-status and transition priors are governed by the separate
`smoothing` argument, and `latent` was silently ignored. A user
translating another program’s single four-way prior specification could
set it and lose a quarter of it without a word.
[`fit_lta()`](https://pdvalencia.github.io/mixtureEM/reference/fit_lta.md)
now warns when `latent` is present in the list, naming `smoothing` as
the argument that actually does the job. No fitted value moves.

### Added: a formula `predictors`, with `data`

[`fit_mixture()`](https://pdvalencia.github.io/mixtureEM/reference/fit_mixture.md)
gains a `data` argument, and `predictors` can now be a one-sided formula
(`~ age + sex`, or `~ grade * factor(year)` for an interaction)
evaluated against it, the same spelling
[`add_covariates()`](https://pdvalencia.github.io/mixtureEM/reference/add_covariates.md)
and
[`add_outcome()`](https://pdvalencia.github.io/mixtureEM/reference/add_outcome.md)
already accept. A factor’s dummies and an interaction’s several columns
are recognised as one term by
[`analytical_wald_test()`](https://pdvalencia.github.io/mixtureEM/reference/analytical_wald_test.md)’s
omnibus test – exactly the bookkeeping a hand-built
`model.matrix(...)[, -1]` cannot carry, which is what the documentation
used to recommend for a covariate whose effect on class membership is
moderated by another variable.
[`add_covariates()`](https://pdvalencia.github.io/mixtureEM/reference/add_covariates.md)
and
[`add_outcome()`](https://pdvalencia.github.io/mixtureEM/reference/add_outcome.md)’s
existing formula support is upgraded the same way: an interaction named
in the formula is now actually expanded and grouped, rather than only
its main-effect variables being extracted.

### Changed: `print()` now points to `ll_knownclass` for a `group=` fit

A fit with a grouping variable has always carried
`metrics$ll_knownclass` and `metrics$n_params_knownclass` – the
log-likelihood and parameter count on the known-class scale, which
treats the group as a latent class observed without error – but nothing
in the printed output said so, and the printed `Log-Likelihood` is on
the other scale. [`print()`](https://rdrr.io/r/base/print.html) now adds
one line naming both when they are present. No printed or fitted number
moves otherwise.

### Faster: the E-step no longer walks the sample a case at a time

The E-step normalised its log-likelihoods with a row-wise
[`apply()`](https://rdrr.io/r/base/apply.html), which calls a closure
once per case on every EM iteration of every restart. Profiled on a
13,840-case fit, that one line and its internals were over half the
total runtime. It now uses the package’s own vectorised `logsumexp()`,
which was already sitting in the same source file and already carried a
comment saying [`apply()`](https://rdrr.io/r/base/apply.html) dominates
the runtime wherever it is used. The same substitution was made in the
L-BFGS objective, in the BCH and ML corrections, and in the distal
softmax.

Fits run roughly one and a half to two and a half times faster depending
on the model, and every fitted value is unchanged to the last bit. The
single behavioural difference is a case with zero likelihood under every
class: its normalising constant used to come back `NaN` and is now
`-Inf`, which is the correct value.

### Added: `n_cores`, to fit independent models at the same time

[`fit_mixture()`](https://pdvalencia.github.io/mixtureEM/reference/fit_mixture.md),
[`fit_lta()`](https://pdvalencia.github.io/mixtureEM/reference/fit_lta.md),
[`compare_mixtures()`](https://pdvalencia.github.io/mixtureEM/reference/compare_mixtures.md),
[`blrt()`](https://pdvalencia.github.io/mixtureEM/reference/blrt.md),
[`bivariate_residuals()`](https://pdvalencia.github.io/mixtureEM/reference/bivariate_residuals.md)
and
[`bootstrap_covariates()`](https://pdvalencia.github.io/mixtureEM/reference/bootstrap_covariates.md)
gain an `n_cores` argument. It defaults to 1, which is the sequential
behaviour these functions have always had. Above 1, the random starts –
or the bootstrap replicates – are spread over that many processes.
[`fit_gmm()`](https://pdvalencia.github.io/mixtureEM/reference/fit_gmm.md),
[`fit_lcga()`](https://pdvalencia.github.io/mixtureEM/reference/fit_lcga.md),
[`fit_rmlca()`](https://pdvalencia.github.io/mixtureEM/reference/fit_rmlca.md)
and
[`compare_longitudinal()`](https://pdvalencia.github.io/mixtureEM/reference/compare_longitudinal.md)
pass it through to the engine underneath.

A bootstrap likelihood ratio test at the defaults is over two thousand
model fits, and it is what this helps most: measured three times faster
on four cores.

Results do not depend on `n_cores`. Every random quantity a loop needs –
the starting values of a restart, the synthetic data of a bootstrap
replicate – is drawn in the calling session before any fitting begins,
and a worker only fits what it is handed. The same seed therefore gives
the same answer sequentially and on any number of processes.

Each worker is a fresh R session that has to load the package and
receive a copy of the data, which costs a second or two and some memory.
On a fit that already takes a few seconds, leave `n_cores` at 1; it will
otherwise be slower, not faster.

### Changed: the bootstrap draws `blrt()` takes from a given seed

[`blrt()`](https://pdvalencia.github.io/mixtureEM/reference/blrt.md) now
fixes one seed per replicate before any fitting starts. The replicates
previously shared a single running stream, in which each draw depended
on how many random numbers the previous replicate’s two fits happened to
consume; that is what made the test impossible to reproduce across
process counts. The null distribution obtained from a given seed
therefore differs from the one this function produced before. It is the
same estimator with a different set of draws and the difference is Monte
Carlo error, but a p-value reported from an earlier version will not
reproduce to the digit.

### Removed: the `janousch` dataset and its vignette

The multi-group latent profile example built on `janousch` had grown
into poor teaching material, and both the dataset and its vignette are
gone from the package. The two things it taught – a freed-variance
latent profile analysis with class enumeration, covariates and distal
outcomes, and a multiple-group latent class analysis with a
measurement-invariance test – now live in the two new vignettes
described below. This is a breaking change for any code that calls
`data(janousch)`.

### Added: `liang_park_sim`, simulated bystander-intervention data

A new bundled dataset with 300 cases, five continuous latent profile
indicators, eight covariates and three continuous distal outcomes. It is
simulated from the published parameters of an existing three-class
latent profile solution and contains no real participant data;
quantities computed on it describe the simulation, not new empirical
findings.

### Added: two vignettes

[`vignette("liang_park_lpa")`](https://pdvalencia.github.io/mixtureEM/articles/liang_park_lpa.md)
walks through a full latent profile analysis on `liang_park_sim`: class
enumeration, what happens when class-specific variances are freed and
collapse, the three-profile solution, covariates, and distal outcomes.
`vignette("mglca_yrbs")` fits a multiple-group latent class analysis on
the bundled `yrbs2005` data grouped by grade, testing measurement
invariance first and then whether class prevalence differs by group,
class by class.

### Added: hold a class’s prevalence equal across groups

[`fit_mixture()`](https://pdvalencia.github.io/mixtureEM/reference/fit_mixture.md)‘s
new `group_prevalence_equal` argument holds one or more classes’
prevalence to a single shared value across every group while the
remaining classes stay free within each group. This is a restriction the
existing multinomial-logit route (`group_effects = "prevalence"` or
`"both"`) cannot express: a zero coefficient on the group dummies pins a
class to the *reference group’s* prevalence, not to one shared across
every group. The new model is fitted only when a constraint is actually
requested, so an unconstrained fit is unaffected and numerically
equivalent to the existing route. Standard errors for the frozen
prevalences are not produced in this first pass; compare nested models
with
[`lr_test()`](https://pdvalencia.github.io/mixtureEM/reference/lr_test.md).

### Added: `class_sizes()` reports each group’s own class sizes

For a fit whose class prevalence varies by group
(`group_effects = "prevalence"` or `"both"`),
[`class_sizes()`](https://pdvalencia.github.io/mixtureEM/reference/class_sizes.md)
now attaches the per-group breakdown as a `"by_group"` attribute,
reconstructed from whichever structural model produced it rather than by
hand.

### Fixed: the bundled `yrbs2005` dataset shipped the raw file, not the analysis sample

`yrbs2005` shipped all 13,917 raw CDC records. Collins & Lanza (2010)’s
analysis sample – the one the vignettes and the documented row count
were already written around – drops the 75 cases missing `grade` as well
as the cases missing on every one of the twelve items, for 13,840 rows,
and the dataset now ships that sample instead of the raw file.
[`vignette("survey_lca")`](https://pdvalencia.github.io/mixtureEM/articles/survey_lca.md)
described a “cases missing on every item” warning firing at fit time;
that prose is gone along with the warning, because those cases are
dropped upstream now rather than surfacing there.

`nrow(yrbs2005)` changes from 13,917 to 13,840. A fit computed on the
old sample is not comparable to one computed on the corrected one.

## mixtureEM 0.3.0

### Fixed: `variances_equal` was ignored by the legacy `n_components` interface

[`fit_mixture()`](https://pdvalencia.github.io/mixtureEM/reference/fit_mixture.md)
still accepts the older `X`, `n_components`, `Y` and `structural`
argument names, and that spelling is served by its own early return. The
return listed the arguments it forwards explicitly, and
`variances_equal` was not among them; being a named argument rather than
part of `...`, it was not carried through that way either. A
legacy-spelled call that passed `variances_equal` was therefore ignored
without comment, and one that omitted it never picked up the
homoscedastic default a continuous measurement model has carried since
0.2.0. The same analysis written as
`fit_mixture(X, n_components = 2, measurement = "continuous")` and as
`fit_mixture(X, n_classes = 2, measurement = "continuous")` fitted two
different models – free class variances in the first, equal ones in the
second – with nothing in the printed output to say which one you had.

Both spellings now resolve the default and honour an explicit value, and
the check that rejects `variances_equal = TRUE` for indicators it has no
meaning for answers to both. Nothing written with `n_classes` moves, and
neither does any fit of categorical, count or mixed indicators, or any
growth, longitudinal or multiple-group model: those reach the emission
through paths that were never part of this. A continuous-indicator fit
written with `n_components` and no explicit `variances_equal` does move
– it now holds each item’s variance equal across the classes, which is
what the documentation already said it did.

### Standard errors for a continuous distal outcome under BCH were too small

The Wald tests and standard errors reported for a continuous distal
outcome fitted with `correction = "BCH"` were understated, badly enough
to change which effects looked significant and how they ranked against
each other. Reported standard errors get larger; every point estimate is
unchanged.

Two things were wrong. The covariance of the class intercepts and slopes
was built over every row of the data, rather than over the rows with an
observed outcome that the model is actually fitted on – so an outcome
with missing values credited the estimates with information they were
never given. And the standard errors were model-based,
`sigma^2 (U'WU)^-1`, the sandwich estimator having been dropped on the
ground that the bias-corrected fit carries one weighted record per class
per case and a record-level sandwich would count each case several times
over. That is a real problem, but the answer to it is to cluster the
sandwich on the case, not to discard it: the model-based form prices the
fit as if it were ordinary least squares and ignores the information
that inverting the classification table gives up.

The covariance is now built once, alongside the coefficients, from the
same design, weights and mask – so it cannot drift from the estimates it
belongs to – and it is a sandwich clustered on the case. Two checks:
where the class assignment is hard, so that each case contributes a
single record, the estimator reduces exactly to the
heteroskedasticity-consistent (HC0) covariance of the equivalent
one-row-per-case regression; and on a published class-moderation
analysis it now agrees with the published standard errors to within
about 2%, against the 2- to 4-fold understatement before.

### `slopes` can now name a subset of covariates for a continuous distal outcome

Previously `slopes` was all-or-nothing: `"pooled"` gave every covariate
one slope shared across classes, `"class_specific"` gave every covariate
its own slope per class. Latent-class moderation analyses routinely need
a mix – the class moderates one set of covariates while the rest are
only adjusted for – and that combination could not be expressed at all.
`slopes` now also accepts a character vector of covariate names (or a
one-sided formula naming them, e.g. `~ loc1 + loc2`): those covariates
get a slope per class, and every other covariate stays pooled. This
applies to
[`add_outcome()`](https://pdvalencia.github.io/mixtureEM/reference/add_outcome.md)
and
[`fit_mixture()`](https://pdvalencia.github.io/mixtureEM/reference/fit_mixture.md)’s
`outcome_covariates` path; a categorical outcome still only accepts
`"pooled"` or `"class_specific"`, since doubling the categorical
engine’s surface has no demonstrated need yet.
[`summary()`](https://rdrr.io/r/base/summary.html) gains a third printed
block, “Covariates (Class-specific slopes)”, with one row per covariate
per class and a Wald test of slope equality across classes for each.
Verified two ways: algebraically, the joint design matches
[`lm.wfit()`](https://rdrr.io/r/stats/lmfit.html) on the same expanded
weighted dataset to six decimals, and naming every covariate as
class-specific reproduces `slopes = "class_specific"`’s point estimates
to the same tolerance; and against a real class-moderation analysis with
a mix of moderated and pooled covariates, where every coefficient landed
within about 6% of the published value, all fifteen non-reference
coefficients keeping the same sign.

### `measurement_summary()` gains a `scale` argument for binary indicators

`measurement_summary(fit, scale = "probability")` is unchanged – that
remains the default, and its output is byte-identical to before this
argument existed. Two more scales are now available for a binary
indicator’s item-response probabilities: `scale = "logit"` reports the
same table on the log-odds scale, and `scale = "effect"` reports the
effect-coded parameterisation – an item intercept plus one class
deviation per class, the deviations summing to zero – for readers who
think of the measurement model in log-linear terms; verified by hand on
one item, matching the closed-form transform to three decimals. A
polytomous (more-than-two-category) item is refused under
`scale = "effect"` with a clear error rather than guessed at, since
whether such an item should be coded as ordinal or nominal is a
modelling decision the package does not make on your behalf;
`scale = "logit"` carries no such restriction. The `overall` column,
holding the observed sample marginal, is dropped on both alternative
scales, since a raw proportion has no meaningful transform to either
one.

### Documentation: four clarifications, no behaviour change

[`?fit_mixture`](https://pdvalencia.github.io/mixtureEM/reference/fit_mixture.md)
now says outright that the EM convergence rule is fixed and not
user-adjustable, and why: a looser rule was tried and measured to cost
real log-likelihood, and worse, to degrade the multi-start search itself
by ranking candidate starts on numbers too coarse to tell a good
solution from a mediocre one.
[`fit_lta()`](https://pdvalencia.github.io/mixtureEM/reference/fit_lta.md)
and
[`fit_rmlca()`](https://pdvalencia.github.io/mixtureEM/reference/fit_rmlca.md)
are cross-referenced – the former has its own, genuinely adjustable
`tol` because a chain mixture needs one, the latter rides
[`fit_mixture()`](https://pdvalencia.github.io/mixtureEM/reference/fit_mixture.md)’s
fixed rule because it estimates through it.

[`?fit_mixture`](https://pdvalencia.github.io/mixtureEM/reference/fit_mixture.md)’s
`group` argument now spells out how to let a covariate’s effect on class
membership vary by group without using `group` at all – build the
interaction directly into `predictors`, e.g.
`model.matrix(~ grade * factor(year))[, -1]` – since class moderation by
a covariate and a `group`-based multiple-group model answer different
questions and are easy to reach for interchangeably by mistake.

[`?bivariate_residuals`](https://pdvalencia.github.io/mixtureEM/reference/bivariate_residuals.md)
now states the statistic’s divisor for categorical indicators
explicitly, now that the expected-count fix above makes it the statistic
it was documented to be.
[`?fit_mixture`](https://pdvalencia.github.io/mixtureEM/reference/fit_mixture.md)’s
`n_init` documentation gives a measured runtime figure, so a search of
200 or 1000 starts can be budgeted for rather than guessed at.

### `absolute_fit()` now works with missing data, and `mcar_test()` is new

Until now,
[`absolute_fit()`](https://pdvalencia.github.io/mixtureEM/reference/absolute_fit.md)
simply refused to run once any indicator had a missing value, because
the usual goodness-of-fit table – one cell per possible combination of
answers – cannot be built when different respondents answered different
sets of questions. It now handles this the standard way: cases are
grouped by which items they actually answered, the model is compared to
the data within each such group, and the whole comparison is adjusted
for a saturated (maximally flexible) baseline fit to the same grouping,
so that what remains measures the model rather than the missingness.
This is the “missing at random” (MAR) approach, and it is what gets
printed and returned whenever the data have gaps: the same `g2`, `x2`,
`cressie_read` and `df` as before, now under the weaker assumption, plus
a short block showing the same statistics computed jointly with the
stronger “missing completely at random” (MCAR) assumption for
comparison. A new `dissimilarity` element – roughly, the share of cases
that would need to move to a different response pattern for the model to
fit exactly – is now returned in both the complete-data and the
missing-data case, since a chi-square test on a sparse table so rarely
rejects that a plain descriptive number is often more useful than the
test itself.

`mcar_test(fit)` is new and answers a narrower, separate question:
whether the pattern of missingness itself looks unrelated to the data,
as opposed to whether the model fits. A significant result there does
not mean the model is wrong, and a non-significant one does not mean the
weaker MAR assumption
[`absolute_fit()`](https://pdvalencia.github.io/mixtureEM/reference/absolute_fit.md)
already relies on is safe – the two tests are deliberately independent,
and both are documented as such. Both functions require a plain
[`fit_mixture()`](https://pdvalencia.github.io/mixtureEM/reference/fit_mixture.md)
model with categorical indicators; a model with covariates or continuous
indicators is refused exactly as before, and results on data with no
missing values do not change.

### Fixed: bivariate residuals with missing data flagged the wrong pairs

[`bivariate_residuals()`](https://pdvalencia.github.io/mixtureEM/reference/bivariate_residuals.md)
compares, for every pair of indicators, how often respondents actually
gave each combination of answers against how often the fitted model
expects them to. When one of the two indicators had missing data, the
expected counts were computed from the class sizes for the whole sample,
while the observed counts came only from the respondents who answered
both items — two different groups of people being held to the same
yardstick. The practical effect was that an indicator with a lot of
missing data could make an otherwise unremarkable pair look like the
worst-fitting one in the whole model, simply because of who was missing,
not because the two items were actually related in a way the model
misses. Both counts are now built from the same people: whoever answered
both items in the pair, with the expected counts computed from their own
posterior class membership rather than the sample average. Results are
unchanged when there is no missing data anywhere; with missing data,
some residuals move by an order of magnitude, and the pairs worth
worrying about can change. The printed and returned object now also
reports a single “Total BVR” figure summarizing local dependence across
the whole model, and the bootstrap calibration in `n_reps` respects each
replicate’s missing-data pattern, exact when the missingness is
completely random and an approximation otherwise.

### `outcome_contrasts()`: which classes differ on a distal outcome

The new `outcome_contrasts(fit, ref = NULL)` reports class-vs-class
differences on an outcome attached by
[`add_outcome()`](https://pdvalencia.github.io/mixtureEM/reference/add_outcome.md),
each with a standard error, a confidence interval and a p-value. With no
`ref` every pair of classes is reported once; naming a class holds it
fixed as the comparison. `adjust` takes `"holm"` or `"bonferroni"` for
the all-pairs table read as a family, and `level` sets the interval.

The omnibus Wald test the summary already printed answers whether the
classes differ at all, which is the question a reviewer asks first and
almost never the one the paper is about. What gets written up is that
the high-risk class scores half a standard deviation above the normative
one and that the two intermediate classes are indistinguishable, and for
a continuous outcome there was no way to get that out of the fit.

Computing it by hand gets it wrong, which is the reason this belongs in
the package. Two class means from one fit are estimated from the same
posteriors — and under the BCH correction from the same inverted
classification-error matrix — so they are correlated, and the standard
error of their difference is not the root of the sum of their squared
standard errors. The contrasts use the full sandwich covariance the fit
already carries, so the joint Wald statistic over the reference
contrasts reproduces the printed omnibus exactly; that identity is
asserted in the tests, for both outcome types, because an indexing error
in a covariance is otherwise silent.

For a continuous outcome,
[`summary()`](https://rdrr.io/r/base/summary.html) now prints the
pairwise differences under the omnibus for up to five classes, and
returns them as `summary(fit)$outcome$contrasts` in every case.
Categorical outcomes already printed a reference-class odds-ratio table
and are unchanged there;
[`outcome_contrasts()`](https://pdvalencia.github.io/mixtureEM/reference/outcome_contrasts.md)
returns the same contrasts in tidy form and adds the pairs that table
never showed. An outcome fitted with `slopes = "class_specific"` is
refused with a message pointing at
[`bootstrap_covariates()`](https://pdvalencia.github.io/mixtureEM/reference/bootstrap_covariates.md)
and
[`wald_omnibus_test()`](https://pdvalencia.github.io/mixtureEM/reference/wald_omnibus_test.md):
those models store no covariance between the per-class parameter blocks,
so an exact contrast cannot be formed from them.

### `measurement_summary()` now shows the sample marginal

Every table gains an `Overall` column between the indicator name and the
classes, and the returned data frame gains an `overall` column beside
`estimate`. It is the observed marginal for that item: the weighted
sample proportion beside a probability, the weighted sample mean beside
a mean or a rate, and for a polytomous item the share of cases in each
category.

A conditional number is not readable on its own. A class endorsing an
item at .62 is unremarkable where the sample sits at .60 and is most of
what defines the class where the sample sits at .12, and the table could
not tell those apart — the reader had to go back to the data. Putting
the marginal first in the row makes each class parameter read as a
departure from it.

The benchmark is the *observed* marginal rather than the model-implied
one, because a model-implied column would agree with the class
parameters by construction and so could not act as a check on them. It
uses the case weights where the fit has any, and reads the indicators as
the fit stored them, which is after any binary recode — so the
proportion is of the same level the probability beside it is of. For a
latent transition model the marginal is the one for the occasion being
printed, or, where the measurement model is held equal across occasions,
the one pooled over all of them.

The column is dropped, with a note saying why, for a fit that does not
store its raw indicators and for a multiple-group measurement model,
whose per-group item parameters cannot be matched to the stacked
indicator columns by name; the data frame then carries `NA` there.
Growth models always carry `NA`, a growth factor mean having no sample
marginal to be compared against. No fitted number changes.

### The standardized profile can now be drawn as lines

`plot(fit, type = "line")` draws the same z-scored conditional means as
`type = "bar"`, but as one connected line per class with a zero
reference line. Like the bar chart it needs an all-continuous
measurement model, and it takes the same `scale` argument.

The two are different readings of the same numbers. Bars group by
indicator, so the eye compares classes one indicator at a time; a line
follows a single class across all of them, which is what shows whether
two classes differ in level or in pattern. That is the reading “profile”
names in the applied literature, and until now the only line plot on
offer was the default `type = "profile"`, whose min-max axis has no
meaningful origin and whose shape moves with the sample’s most extreme
observation. For an all-continuous model, prefer `"line"`.

One helper computes the heights for both renderers, so the two can never
disagree about a number.

### Bivariate residuals can now be calibrated by bootstrap

[`bivariate_residuals()`](https://pdvalencia.github.io/mixtureEM/reference/bivariate_residuals.md)
takes `n_reps`, which replaces the statistic’s chi-square reference with
a parametric bootstrap and attaches a matrix of p-values that the print
method shows beside each residual.

The reference distribution is the problem being solved. In the
simulation of Oberski, van Kollenburg and Vermunt (2013), a bivariate
residual referred to chi-square rejected at a nominal five percent in
zero of two hundred samples in *every one* of eight null conditions; its
empirical mean was between 0.25 and 0.36 where the reference has 1. A
statistic that never rejects under a true model also says little under a
false one, so a low bivariate residual is not evidence of good fit — and
the ranking it supports is the least powerful of the three methods those
authors compared. The documentation now says all of this plainly, along
with two limits it had not stated: power falls as the classes separate,
and under a missing-at-random mechanism a large residual is ambiguous
between local dependence and selection bias.

The default `n_reps = 0` is the previous behaviour at the previous cost,
and returns bit-identical residuals. `100` is the recommended working
value and `500` the publication-grade one.

### A standardized profile bar chart

`plot(fit, type = "bar")` draws the grouped bar chart applied
latent-profile papers publish: indicators along the x-axis, one bar per
class within each group, and a zero line separating above-average from
below-average conditional means. It requires an all-continuous
measurement model; `type` defaults to `"profile"`, so the existing
figure is unchanged.

Bar heights are z-scores rather than the profile plot’s min-max scaling,
which is hostage to a single extreme observation and has no meaningful
origin. A z-score is scale-free, so the figure comes out the same
whether or not the indicators were standardized before fitting —
standardizing becomes a display choice rather than a step in preparing
the data. `scale = "within"` divides by the model-implied within-class
standard deviation instead, giving a Cohen’s-d-like reading against
residual rather than total dispersion.

### Step-3 standard errors: what each `se` setting is

The `se` documentation now records that `"corrected"`, the default, is
the statistically right answer, while `"robust"` is the step-3 sandwich
alone – the estimator of an analysis that treats the assigned classes as
given. Under the default the intervals are wider, and that difference is
a difference in estimator — the corrected form carries step-1
uncertainty the sandwich omits — not an error. No estimates or standard
errors change.

### `measurement` is now required

[`fit_mixture()`](https://pdvalencia.github.io/mixtureEM/reference/fit_mixture.md),
[`compare_mixtures()`](https://pdvalencia.github.io/mixtureEM/reference/compare_mixtures.md)
and [`blrt()`](https://pdvalencia.github.io/mixtureEM/reference/blrt.md)
no longer default `measurement` to `"binary"`. Omitting it is an error
that lists the valid types, shows the mixed-type syntax, and suggests a
type read off your columns:

    `measurement` must be specified. Valid types: "binary", "categorical",
    "continuous", "count".
    Your 8 indicator columns all take two values, so you probably want
      measurement = "binary"
    For mixed types:
      measurement = list(binary = 1:5, continuous = 6:8)

The suggestion is a hint to confirm, not a choice the package makes. The
storage mode of a column does not determine its measurement model: a 1-5
column is a legitimate `"categorical"`, `"continuous"` or `"count"`
indicator, and the class solution differs across the three. Inferring
the type would settle a modelling question by inspecting storage mode
and would make a script’s meaning depend on the data it is run against;
a constant default is the same guess with the data-dependence removed.

This breaks any call that relied on the default. The fix is to add
`measurement = "binary"`, which reproduces the previous behaviour
exactly. `blrt(from_fit = )` is unaffected, since it reads the
specification off the fitted model.

### Continuous indicators default to equal variances across classes

`fit_mixture(measurement = "continuous")` and
`compare_mixtures(measurement = "continuous")` now fit the homoscedastic
latent profile model, holding each item’s variance equal across the
classes. This changes the estimates, the fit indices and the class
solution of any continuous fit that did not set `variances_equal`.
`variances_equal = FALSE` recovers the previous behaviour exactly.

The reason is that the unrestricted normal-mixture likelihood is
unbounded: send a class mean to any single data point and that class’s
variance to zero and the likelihood diverges, so no maximum likelihood
estimate exists and what the EM reports is a local optimum. Holding the
variances equal bounds the likelihood, and the constrained estimator is
consistent (Day, 1969; Hathaway, 1985). Freeing them also invites
classes that describe non-normality in a single population rather than
distinct subgroups (Bauer & Curran, 2003).

The restriction is substantive and testable, and the expectation is that
you fit both and compare. It is not the safe choice but the well-posed
one: the homoscedastic model fails visibly, by splitting a genuinely
heteroscedastic class in two, while the free model fails silently, as a
boundary solution that gets written up as a finding.

Only the two user-facing entry points resolve this default. The growth,
time-block and group-block paths — LCGA, GMM and RMLCA — are unchanged.

### `add_covariates()` and `add_outcome()` accept a formula and `data`

Both functions gain a `data` argument, so the columns can be named
instead of extracted:

``` r

add_covariates(fit, ~ T1age + T1sex + T1SHexp, data = df)
add_outcome(fit, ~ T3NHR_1, data = df)
```

`predictors` and `covariates` also accept a character vector of column
names.
[`add_outcome()`](https://pdvalencia.github.io/mixtureEM/reference/add_outcome.md)’s
formula must name exactly one column, since one call fits one distal
outcome.

This is a matter of typing, and nothing more. The existing calling style
— `add_covariates(fit, df[, c("T1age", "T1sex")])`,
`add_outcome(fit, df$T3NHR_1)` — is unaffected and unchanged, with no
deprecation and no message: passing a computed vector such as `scale(y)`
is often the right thing to do, because the variable is not a column of
anything. Both forms meet at the same code as soon as the columns are in
hand, and every estimate is identical either way.

### Two defaults change: the class-membership prior now reaches step 3

`bayes_constants$latent` is documented as the Dirichlet prior on the
class probabilities. It applied when those probabilities were estimated
as K-1 free weights, and silently stopped applying the moment covariates
entered and they became a regression instead. That leak is now closed:
the prior applies to the class-membership regression too, written as
fractional pseudo-data — one row per class per unique covariate pattern,
weight `latent / (K * U)`, adding `latent / K` cases to each class.

Two consequences, both deliberate:

- **Covariate coefficients move.** Every one of them shrinks slightly
  towards zero, because the prior makes the class sizes slightly more
  equal.
- **Their standard errors move.** They shrink, because unlike the
  “ghost” observation the prior replaces, these rows are part of the
  objective being maximised and so enter the information matrix.

`bayes_constants = list(latent = 0)` restores the previous behaviour
exactly, in both the coefficients and the standard errors; the ghost
observation that guards against complete separation is kept in that
case, as before.

### The three-step corrections take an `assignment` argument

[`add_covariates()`](https://pdvalencia.github.io/mixtureEM/reference/add_covariates.md),
[`add_outcome()`](https://pdvalencia.github.io/mixtureEM/reference/add_outcome.md)
and
[`fit_mixture()`](https://pdvalencia.github.io/mixtureEM/reference/fit_mixture.md)
gain `assignment = c("proportional", "modal")`: how step 1’s posteriors
are turned into the assigned-class variable whose classification error
the BCH and ML corrections invert. **The default does not change** —
`"proportional"` follows Bakk, Tekle and Vermunt (2013), who found it at
least as accurate as modal assignment across 54 simulation conditions
and clearly better when the classes are poorly separated. Use
`assignment = "modal"` when reproducing an analysis whose classes were
assigned that way. The rule in force is stored on the fit and printed
next to the correction, so a saved model still says which one produced
it.

[`add_covariates()`](https://pdvalencia.github.io/mixtureEM/reference/add_covariates.md)
also now documents two things that matter when comparing coefficients
with a published set: a case missing a predictor is retained and
completed under the class-invariant Gaussian marginal rather than
listwise deleted, so the analysed N can differ; and `se = "corrected"`
carries the step-1 uncertainty where `se = "robust"` reports only the
step-3 sampling variability.

### New: `class_assignments()`

The per-case classification now has an accessor, so reaching it no
longer means writing `max.col(fit$log_resp)` by hand. `type = "modal"`
gives the assigned class, `"posterior"` the full matrix, and `"both"` a
data frame carrying the assignment together with its probability — a
per-case classification certainty. It works on `mixture_model`, the
growth models, and `lta_model`, where the assignment is of latent status
and an `occasion` argument picks one out.

Its documentation carries the warning that is the reason it exists: do
not use the returned class as though it were an observed variable in a
subsequent regression, ANOVA or t-test. Use
[`add_covariates()`](https://pdvalencia.github.io/mixtureEM/reference/add_covariates.md)
and
[`add_outcome()`](https://pdvalencia.github.io/mixtureEM/reference/add_outcome.md),
which correct for the classification error that discards.

### `print()` now shows the full set of fit indices

[`print()`](https://rdrr.io/r/base/print.html) on a fitted model showed
the log-likelihood and relative entropy; reading its BIC meant reaching
into `fit$metrics` or running a one-model
[`compare_mixtures()`](https://pdvalencia.github.io/mixtureEM/reference/compare_mixtures.md).
It now prints `Log-Likelihood`, `Parameters`, `AIC`, `BIC`, `SABIC` and
`Rel. Entropy` — exactly the columns
[`compare_mixtures()`](https://pdvalencia.github.io/mixtureEM/reference/compare_mixtures.md)
tabulates, so printing one model and comparing a range of K can never
show two different sets of numbers for the same fit.
[`print()`](https://rdrr.io/r/base/print.html) on a latent transition
model gains the two indices it was missing.

On a three-step fit the criteria are read off the same set of metrics as
the log-likelihood above them, never a mixture of the two. On a fit
whose variances collapsed, the BIC line says so where it appears, since
that number is inflated by the spike and is not comparable with a clean
fit’s.

### The `n_init` advice now scales with the search that actually ran

The “refit with `n_init = 100`” advice fired whenever the maximum was
found by a single start, whatever `n_init` had been — so a user who ran
`n_init = 200` was told to refit with 100. The advice now reads both of
the counts the fit carries, the restarts requested and the restarts run
out to convergence, and says one of three things.

Below 100 requested it is unchanged. Above 100 requested but with fewer
than 100 run out to convergence — which is the ordinary case on a staged
search, where only the most promising restarts are refined — it says
that the maximum failed to replicate among the restarts that were run
out, that this is a thinner test than the requested count makes it
sound, and that `n_init` should be raised further before anything is
read into it. Only when 100 or more restarts reached convergence does it
raise the specification: how well separated the classes are, how heavily
parameterised the within-class structure is, and whether there are more
classes than the data support.

The strongest reading is now hedged where it was asserted. The number of
random starts a mixture needs grows with the number of classes, the
number of free parameters and how poorly the classes separate, so the
message no longer claims that more starts are unlikely to help, and no
longer ranks over-extraction ahead of the other causes. This applies to
[`print()`](https://rdrr.io/r/base/print.html), the warning,
[`compare_mixtures()`](https://pdvalencia.github.io/mixtureEM/reference/compare_mixtures.md)
and
[`compare_longitudinal()`](https://pdvalencia.github.io/mixtureEM/reference/compare_longitudinal.md),
which share one helper. No number changes.

### Diagnostics now say what to change, and by how much

No default changed anywhere in this group, so every existing fit returns
the same numbers. What changed is what the package tells you about them.

- **An unreplicated maximum is now a warning, not a line in
  [`print()`](https://rdrr.io/r/base/print.html).** The most informative
  local-maximum signal there is — “the best solution was found by 1 of
  20 starts” — was a [`cat()`](https://rdrr.io/r/base/cat.html) line,
  invisible to anyone working from
  [`summary()`](https://rdrr.io/r/base/summary.html) or from the
  coefficients. It is now a warning that names the remedy: refit with
  `n_init = 100`, and if the maximum still does not replicate, read that
  as a problem with the specification rather than with the search. It
  fires only from ten requested starts upward, below which a lone
  replication carries no information, and it stays silent on a fit that
  has already been flagged for a collapsed variance or a growth-factor
  boundary — those warnings say that raising `n_init` can make matters
  worse, and two warnings must not give opposite advice about the same
  argument.

- **The number of restarts is now reported honestly on the staged
  searches.** A growth mixture model at `psi = "equal"`, or a latent
  transition model with more than one class, ranks its restarts on a
  short pass and carries only three of them to convergence. The report
  counted the survivors, so a 50-start search announced itself as a
  10-start one;
  [`fit_lta()`](https://pdvalencia.github.io/mixtureEM/reference/fit_lta.md)
  kept no counts at all. Both numbers are now carried, and printed as
  “found by 1 of 3 starts that ran to convergence (of 50 requested)”.

- **[`compare_mixtures()`](https://pdvalencia.github.io/mixtureEM/reference/compare_mixtures.md)
  and
  [`compare_longitudinal()`](https://pdvalencia.github.io/mixtureEM/reference/compare_longitudinal.md)
  gain an `Unreplicated` column**, with a line after the table naming
  the class counts to refit before reporting. The per-model warning is
  suppressed inside
  [`compare_longitudinal()`](https://pdvalencia.github.io/mixtureEM/reference/compare_longitudinal.md),
  which would otherwise raise it once per K before the table it belongs
  next to had been printed.

- **The non-convergence warning names a new `max_iter`** — double the
  one that failed — instead of saying “a larger `max_iter`”, and
  [`fit_lta()`](https://pdvalencia.github.io/mixtureEM/reference/fit_lta.md)
  now issues it at all. It has its own EM driver, so it reported
  non-convergence only through
  [`print()`](https://rdrr.io/r/base/print.html).

- **[`blrt()`](https://pdvalencia.github.io/mixtureEM/reference/blrt.md)
  warns when 100 draws cannot resolve the decision.** A bootstrap
  p-value can only take the values 1/(B+1), 2/(B+1), …, so at 100 draws
  it cannot separate .04 from .06; when the result lands within one step
  of .05 the test now says so and names `n_reps = 999`. It also counts
  draws where the larger model fitted worse than the model nested inside
  it — a symptom of a replicate search that stopped short — reports the
  count as `n_negative`, and recommends `n_init_boot = 50`.

- **The boundary-probability note now offers a way forward**, rather
  than stating the problem and stopping: read it substantively, since an
  item every member of a class answers identically is often the finding,
  or refit with a stronger `bayes_constants = list(categorical = ...)`
  if that parameter needs an interpretable standard error.

- **Every default the estimator chose is now traceable to a source.**
  [`vignette("estimation")`](https://pdvalencia.github.io/mixtureEM/articles/estimation.md)
  gains three sections and a rewritten one: why `n_init = 20` is a floor
  and what the published replication rates actually say about a count of
  1 (including the correction that a 3–10% band puts 1 of 20 *inside*
  it, which is an argument for more starts rather than a verdict); how
  long EM runs and why the doubling escalation; the bootstrap test, its
  p-value formula, and what 100 draws can and cannot resolve; and a
  table of every warning the package raises with the action for each.
  Where a number cannot be sourced — the `1e-4` EM tolerance,
  `n_init_boot = 10` — the vignette says so rather than dressing it up.

- **The growth-model help files now carry the applied reporting
  conventions, with their sources, and no behaviour changed.**
  [`?fit_gmm`](https://pdvalencia.github.io/mixtureEM/reference/fit_gmm.md)
  names the three specification levels applied papers use, says which of
  them `psi` and `residual_equal` correspond to and which this package
  cannot fit, and states the cost of the `psi = "equal"` default — the
  same constraint that buys stability can buy an extra class that is an
  artefact of it.
  [`?fit_lcga`](https://pdvalencia.github.io/mixtureEM/reference/fit_lcga.md)
  says why an LCGA’s information criteria can improve monotonically with
  K, and why that is a symptom rather than a result. Both now say how
  many occasions each polynomial degree needs.
  [`?class_sizes`](https://pdvalencia.github.io/mixtureEM/reference/class_sizes.md)
  gives the two published small-class conventions and states plainly
  that the package enforces neither, and the two comparison functions
  document how to read the `Entropy` column — anchors, and the fact that
  entropy is not evidence for the number of classes.

- **The `categorical` and `latent` priors now carry their evidence
  too.** The documentation justified the `variances` prior and left the
  other two as bare defaults. Both the strength of one added observation
  and the decision to spread it in agreement with each item’s observed
  marginal — rather than uniformly over the cells — come from Galindo
  Garre and Vermunt (2006), whose simulation finds that form the most
  accurate of those studied and shows why a uniform spread degrades as
  the number of items grows. No value changed; the package already
  implemented the prior their results favour.

- **[`fit_lta()`](https://pdvalencia.github.io/mixtureEM/reference/fit_lta.md)’s
  `bayes_constants` now reaches the measurement model.** The two priors
  this model uses are documented as a division of labour — `smoothing`
  for the status prevalences and the transition matrices,
  `bayes_constants` for the measurement model — and the code did not
  implement it. `smoothing` was passed into the measurement model’s
  M-step as well, where it took precedence, so
  `bayes_constants = list(categorical = ...)` had no effect at all and
  `smoothing = 0` quietly removed the measurement prior too, returning
  the item-response probabilities of exactly 0 and 1 that prior exists
  to prevent. Fits using the defaults are unchanged to every digit, both
  arguments being 1.

- **[`fit_lta()`](https://pdvalencia.github.io/mixtureEM/reference/fit_lta.md)
  now reports how much of each transition row comes from the prior
  rather than from the data**, and says so when it exceeds five
  percentage points on any row, naming the row and the size of the
  effect. An origin status that few cases occupy is a row the one
  pseudo-case of smoothing carries a visible share of, and the share has
  an exact form rather than needing to be estimated. It is a reading
  caution, not a verdict on the fit: those transitions should be
  reported as indicative. The remedy it points at first is
  `transition_invariance = "full"`, which puts every occasion’s cases
  behind the one pseudo-case and so adds information rather than
  removing a prior. The per-row figures are on the fitted object as
  `$smoothing_influence`. Nothing is reported once covariates or a
  grouping variable predict the transitions, since those are then fitted
  by a multinomial logit that the prior never enters — which
  [`?fit_lta`](https://pdvalencia.github.io/mixtureEM/reference/fit_lta.md)
  now says of `smoothing` generally.

- **The transition prior’s size and shape are now documented and
  sourced.** Both were choices and neither was written down: the mass is
  one pseudo-case per origin row rather than per cell, which is the
  prior Chung, Lanza and Loken

  2008. use for this model, and it is spread evenly over the
        destinations rather than toward their marginal, because a rare
        origin row shrunk toward the destination marginal would assert
        that everyone in it moves to the prevalent status (Fienberg &
        Holland, 1973). No default changed.

- **Three small fixes.** A single collapsed pair of latent statuses is
  now reported as “Latent class 1 and 2” rather than “Latent classes”;
  the `@references` blocks of
  [`classification_diagnostics()`](https://pdvalencia.github.io/mixtureEM/reference/classification_diagnostics.md),
  [`absolute_fit()`](https://pdvalencia.github.io/mixtureEM/reference/absolute_fit.md)
  and
  [`bivariate_residuals()`](https://pdvalencia.github.io/mixtureEM/reference/bivariate_residuals.md)
  had been opened inside `@examples`, which swallowed the last example
  call into the reference text; and the sample-size-adjusted BIC now
  cites Sclove (1987) for its effective sample size.

- **[`fit_lta()`](https://pdvalencia.github.io/mixtureEM/reference/fit_lta.md)
  and
  [`fit_rmlca()`](https://pdvalencia.github.io/mixtureEM/reference/fit_rmlca.md)
  now accept two-level indicators that are not coded 0/1.**
  [`fit_mixture()`](https://pdvalencia.github.io/mixtureEM/reference/fit_mixture.md)
  has always recoded them for you; the longitudinal models never reached
  that code and stopped with an error instead, so a perfectly ordinary
  1/2 coding had to be shifted by hand. They now recode it themselves,
  and they decide the mapping once per item across all occasions rather
  than column by column. That distinction matters: the same item appears
  once per occasion, and a per-column decision would map a level
  differently at two occasions whenever one of them happened to observe
  only one of the two levels — which, with thresholds held equal across
  time, would silently compare different response spaces. The recode is
  reported, naming the item and which value became 1, so it is clear
  which response the printed probabilities describe. Items with three or
  more levels are still an error under `measurement = "binary"`.

- **Corrected standard errors now use the estimator they name on models
  fitted with `variances_equal = TRUE`.** `se = "corrected"` needs the
  sampling variance of the measurement parameters, and the vector it
  built for that treated each class’s variance as free even on models
  that hold them equal. The extra directions were ones the fit was never
  able to move along, so the numerical information matrix came back
  indefinite and the package silently substituted the outer-product
  estimator — on a large and very ordinary family of models, while
  printing a diagnostic that read like a failure. The vector now carries
  one variance per item when the classes share it. Standard errors for
  covariate effects on those models change slightly; expect movement in
  the third decimal rather than changed conclusions. `se = "robust"` and
  `se = "hessian"` never used this path and are unaffected.

- **`bayes_constants$categorical` now reaches categorical distal
  outcomes.** The constant was applied to categorical *indicators* but
  never to a categorical *distal outcome*, whose M-step is a separate
  engine. A class in which nobody gave a particular response therefore
  had no finite estimate for it and the intercept ran off towards minus
  infinity, printing as a large negative logit rather than as a bounded
  one. The prior now enters that M-step in the same pseudo-observations
  form the indicator M-step uses, so the constant means the same thing
  on both, and `categorical = 0` still recovers plain maximum
  likelihood. Estimates for categorical distal outcomes will change,
  most visibly on classes with an unobserved response category. Models
  with covariates alongside the outcome are unaffected: there is no
  non-arbitrary place in covariate space to put the pseudo-observations,
  so the prior is confined to the no-covariate case.

### New: reporting a growth model

- **[`measurement_summary()`](https://pdvalencia.github.io/mixtureEM/reference/measurement_summary.md)
  now works on
  [`fit_gmm()`](https://pdvalencia.github.io/mixtureEM/reference/fit_gmm.md)
  and
  [`fit_lcga()`](https://pdvalencia.github.io/mixtureEM/reference/fit_lcga.md)
  fits.** It printed a header and nothing else, and returned `NULL`: the
  growth parameters existed only inside
  [`print()`](https://rdrr.io/r/base/print.html)’s output, which cannot
  be indexed, joined or put in a table. It now prints the growth-factor
  means, the growth-factor variances and covariances, the residual
  variances and the fitted trajectory, and returns them in the same long
  data frame the other models return — `block`, `parameter`, `item`,
  `category`, `class`, `estimate` — with `parameter` taking the values
  `"growth_mean"`, `"growth_variance"`, `"growth_covariance"`,
  `"growth_regression"`, `"residual_variance"` and `"fitted"`. A
  parameter held equal across classes is repeated once per class rather
  than reported once, so the table joins to anything else indexed by
  class.

- **[`compare_longitudinal()`](https://pdvalencia.github.io/mixtureEM/reference/compare_longitudinal.md)
  accepts `model = "gmm"` and `model = "lcga"`.** Choosing the number of
  trajectory classes meant looping
  [`fit_gmm()`](https://pdvalencia.github.io/mixtureEM/reference/fit_gmm.md)
  by hand and assembling the table. For the growth models the default
  `k_range` starts at one class — the ordinary latent growth curve model
  is the benchmark the class solutions have to beat, and reporting it is
  asked for by name in the usual reporting checklists. `k_range` now
  defaults to `NULL`, resolving to `1:4` for the growth models and to
  `2:4`, as before, for `"lta"` and `"rmlca"`.

- **[`blrt()`](https://pdvalencia.github.io/mixtureEM/reference/blrt.md)
  takes a fitted growth model with `from_fit =`.** The bootstrap
  likelihood-ratio test has always handled growth mixtures correctly,
  but reaching it meant naming the emission and building the time design
  with an internal function. Passing the fit reads the data, the design,
  the random effects and the covariance constraints off it, so the null
  and alternative models differ from the fit in the number of classes
  and in nothing else.

- **[`lr_test()`](https://pdvalencia.github.io/mixtureEM/reference/lr_test.md)
  warns on a growth model with a collapsed variance**, as it already did
  for the other continuous models. A degenerate fit’s log-likelihood is
  not on the same scale as an admissible one, so the test is
  uninterpretable in either direction.

### Fixed: growth mixture models flag a collapsed variance before it reaches zero

- **[`fit_gmm()`](https://pdvalencia.github.io/mixtureEM/reference/fit_gmm.md)
  now judges a variance against the data rather than against the
  estimation floor.** The check fired only once the M-step had pinned a
  residual variance at 1e-6 or a growth-factor covariance eigenvalue at
  its 1e-8 clip, which is the last stage of a collapse rather than the
  diagnostic one. A class with no within-class variation left, or a
  residual variance three orders of magnitude below the others, was
  therefore reported as an ordinary solution — and, because a collapsed
  variance inflates the likelihood, it could carry the best BIC of a
  whole model set. Both are now compared with the observed variance of
  the outcome on the same 1% rule the latent profile models use, and the
  growth-factor side is judged on the random effects’ contribution to
  the implied variance of the outcome rather than on the covariance’s
  own entries, which are on the growth factors’ scale. A slope variance
  at zero under a healthy intercept variance is still not flagged: that
  is the `random_effects = "intercept"` model, not a degeneracy.

- **The warning says what to do, and what not to do.** It now prints the
  offending variance next to the occasion variance it is small relative
  to, states that this fit’s BIC cannot be compared with a clean fit’s,
  and says that raising `n_init` will not fix it and can make it worse —
  a collapse is a property of the specification, not of the search, so
  more starts means more chances to find the spike. The flag is stored
  on the fit and repeated by
  [`print()`](https://rdrr.io/r/base/print.html), so it is still visible
  on a fit reloaded months later.

### Fixed: two estimation bugs that cost log-likelihood on every affected fit

- **EM now converges before it stops.** Emissions that L-BFGS refines
  afterwards — the binary and Gaussian families — used a much looser
  stopping rule than the others, on the reasoning that the refinement
  would climb the rest of the way. It does not. On a validated
  four-class binary LCA the loose rule stopped 1.27 log-likelihood units
  short and the refinement recovered 0.14 of that. The rule also stopped
  EM at an absolute change of roughly two units on a log-likelihood in
  the thousands, which is far too coarse to *rank* restarts, so it was
  quietly degrading the multi-start search as well. Every emission now
  uses the tight rule, and the refinement starts from a converged fit
  instead of substituting for one. Fits will change, generally for the
  better, and will take more iterations.

- **`bayes_constants` now reaches the L-BFGS refinement.** The
  refinement read `variances` but had `latent` and `categorical`
  hard-coded at `1`, so setting either to `0` switched the prior off in
  the M-step and left it on in the polish. The two stages then optimised
  different objectives and the polish pulled the fit off the
  maximum-likelihood optimum it had been asked for. The documented
  escape hatch for an unregularized maximum-likelihood fit now works.
  The analytical gradient is verified against a finite-difference one to
  1e-10 for complete data and under FIML, at three prior settings.

- **The L-BFGS refinement no longer runs when class membership is
  modelled by a regression.** Its parameterisation packs a single pooled
  vector of class weights and has no slot for `P(class | covariates)`,
  so with `predictors` or a `group` on the prevalences it was maximising
  a different model from the one being fitted and then writing its
  measurement parameters back. The damage was large and had been
  invisible: a multiple-group configural model is *separable*, so its
  log-likelihood must equal the sum of the per-group fits, and the
  polish left it 1.10 units short. Removing it closes that to 0.0005 and
  takes the number of restarts reaching the best solution from 1 of 6 to
  4 of 6 — it had been perturbing every restart away from the optimum,
  not just the winner.

Together these close a 3.5-unit gap below the converged maximum on a
three-group latent class model — 5.1 units on the configural model —
both now matched to within 0.001.

### New: binary indicators are recoded to 0/1 for you

- **`measurement = "binary"` now accepts any two-valued item.** A
  two-level factor or character, a logical, and any numeric pair — 1/2,
  2/5, whatever the source data used — are converted on the way in, and
  the fit is identical to the one hand-coded 0/1 data would have given.
  Only the mapping is announced, once, and
  [`measurement_summary()`](https://pdvalencia.github.io/mixtureEM/reference/measurement_summary.md)
  then names the level each probability belongs to, so “0.87” is never
  ambiguous. Data already in 0/1 is untouched and silent.

- **Two silent-wrong-answer bugs closed on the way.** The old `{0, 1}`
  check was reachable only through a single-string `measurement`, so a
  1/2-coded item inside a mixed
  [`list()`](https://rdrr.io/r/base/list.html) specification reached the
  Bernoulli likelihood unchecked and returned a wrong log-likelihood
  with no error. And a *categorical* item coded from 0 indexed the
  previous item’s last category rather than its own — no error, wrong
  likelihood. Both are now caught, the second with a message saying to
  add 1.

- An item with three or more values is still refused, but the message
  now points at `"categorical"` or `"continuous"` instead of asking for
  0/1 coding that would not have helped.

### Renamed: `longitudinal_lrt()` is now `lr_test()`

- The test was never specific to longitudinal models. It takes any two
  nested fits and differences their log-likelihoods and parameter
  counts, and most uses of it — including the multiple-group
  measurement-invariance test — are cross-sectional.
  [`longitudinal_lrt()`](https://pdvalencia.github.io/mixtureEM/reference/longitudinal_lrt.md)
  still works and warns.

### Changed: what the collapsed-variance warning tells you to do

- The warning used to lead with `bayes_constants = list(variances = 5)`.
  That number was calibrated on one dataset and does not transfer,
  because the constant is divided among the classes: the same value is a
  different amount of prior at every `n_classes`. The warning now leads
  with `variances_equal = TRUE`, which bounds the likelihood so the
  degeneracy cannot arise, then fewer classes, and only then the prior —
  stated as roughly one artificial observation per class and printed as
  the concrete number for the model in hand.

- It also now says two things it should have said before: raising
  `n_init` is **not** a remedy and can make matters worse, since the
  likelihood really is unbounded in that direction and a longer search
  finds a taller spike; and a flagged fit’s BIC must not be compared
  with a clean fit’s, because it is inflated by the spike. Finally, it
  asks for a substantive check — that the flagged variance is no longer
  far below the others and that its class mean has come off the floor or
  ceiling — rather than just that the warning stopped.

### New: measurement invariance one parameter at a time

- **New `group_invariant_params` argument on
  [`fit_mixture()`](https://pdvalencia.github.io/mixtureEM/reference/fit_mixture.md)**,
  for continuous indicators. `group_invariant_items` holds whole *items*
  equal across groups, which is the natural constraint when an item has
  one kind of parameter, as a categorical indicator does. A continuous
  indicator has two — a class mean and a variance — and the
  latent-profile invariance literature routinely frees one and holds the
  other. That model could not be written down before: an item was either
  wholly free across groups or wholly shared.

  `group_invariant_params = "covariances"` frees the class means across
  groups while holding the indicator variances invariant. This is the
  model Olivera-Aguilar and Rikoon (2018) call *unconstrained* and note
  is the default in applied work, and it is the one their invariance
  test compares against — so it is the comparison an applied analysis
  usually wants, and it is smaller and better identified than the fully
  heterogeneous alternative. `group_invariant_params = "means"` is the
  mirror constraint. The two axes are alternatives: pass either
  `group_invariant_items` or `group_invariant_params`, not both.

- **New `variances_equal` argument on
  [`fit_mixture()`](https://pdvalencia.github.io/mixtureEM/reference/fit_mixture.md)**,
  also for continuous indicators: hold each item’s variance equal across
  the classes, so the classes differ in location only. This is the
  homoscedastic latent profile model, and the conventional LPA
  parameterisation. It applies to an ordinary single-group fit as well,
  and composes with `group_invariant_params` to give a variance shared
  by the classes but free across groups.

  The constrained variance is still stored once per class, so profiles,
  plots, class alignment and the degeneracy check are unchanged; the
  constraint lives in the M-step and in the parameter count.

  A model carrying either constraint is fitted by EM alone. The L-BFGS
  refinement packs one parameter per class-item cell and has no way to
  express an equality across cells, so it would step off the constraint
  surface; these models instead run EM to the tighter stopping rule the
  unpolished emissions already use.

### Improved: the search for a group-varying measurement model

- **`group_effects = "both"` and `"measurement"` no longer rely on
  random starting values alone.** A group-varying measurement model
  holds one set of item parameters per group, tied together only through
  the class labels, which are shared. Random starts give each group its
  own arbitrary labelling, so class 1 in one group and class 1 in
  another begin as unrelated things and EM has no way to bring them into
  correspondence — and more restarts do not help, since every restart
  draws from the same badly aligned prior. The visible symptom was a
  model that could score *below* the more restricted model nested inside
  it, which is impossible at the optimum and left
  [`longitudinal_lrt()`](https://pdvalencia.github.io/mixtureEM/reference/longitudinal_lrt.md)
  reporting a lower bound instead of a test.

  These models now fit each group on its own data first, permute its
  classes to match the pooled solution, and run one extra restart from
  there. On the `janousch` example the configural fit improves by 15
  log-likelihood units and the measurement-invariance statistic rises
  from 251 to 282 on 112 degrees of freedom; the substantive conclusion
  is unchanged, but the number no longer depends on the draw. The extra
  fits make these models roughly a third slower.

  Everything about it degrades gracefully: a group with fewer than
  `2 * n_classes` cases is not fitted on its own, and any sub-fit that
  fails falls back to the pooled parameters, so the worst case is the
  search as it was before.

### Fixed: collapsed class variances in continuous-indicator models

- **A class variance that has collapsed towards zero is now detected and
  reported.** A mixture of normals with freely estimated variances has
  an unbounded likelihood: a class whose variance on one item is driven
  to zero, with its mean on a few cases sharing a value, produces a
  likelihood that grows without limit while describing nothing. Such a
  solution previously won the restart competition, was returned as the
  best fit, and gave no warning. It now raises one naming the item, the
  class and the group, and reporting whether the class mean sits at a
  data boundary. The flagged cells are stored on the fitted object as
  `$degenerate` and repeated by
  [`print()`](https://rdrr.io/r/base/print.html) and
  [`summary()`](https://rdrr.io/r/base/summary.html), so a saved fit
  still shows the problem months later.

  **This changes results.** A model that previously reported a collapsed
  solution as converged will now warn, and its estimates will differ,
  because the regularisation it is fitted under has changed (see below).
  The `janousch` vignette’s measurement-invariance section is the worked
  example and its numbers have changed accordingly.

- **The Gaussian M-step now carries a prior on the variances instead of
  a hard floor.** `gaussian_diag` and `gaussian_diag_nan` previously
  added `1e-6` to each variance after maximising. That is a constant in
  the units of the data — invisible on a five-point scale, enormous on
  one measured in thousands — and, being applied after the fact, did
  nothing to stop the L-BFGS refinement from re-optimising straight
  through it. The regularisation is now part of the objective: a
  truncated inverse-Wishart prior centred on the item’s observed
  marginal variance, expressed as pseudo-observations, applied
  identically in the M-step and in the refinement so the two cannot
  disagree about what is being maximised. On healthy fits the difference
  is negligible.

- **New `bayes_constants` argument** on
  [`fit_mixture()`](https://pdvalencia.github.io/mixtureEM/reference/fit_mixture.md),
  [`fit_lta()`](https://pdvalencia.github.io/mixtureEM/reference/fit_lta.md)
  and the wrappers that delegate to them, exposing the strength of each
  of the estimator’s priors — `latent`, `categorical`, `poisson`,
  `variances` — all defaulting to `1`, the value the first three were
  already hard-coded to. Raising `variances` is one of the remedies the
  collapsed-variance warning offers; setting a constant to `0` removes
  that prior and recovers plain maximum likelihood for that block, which
  is an escape hatch rather than a recommended setting.

- **[`longitudinal_lrt()`](https://pdvalencia.github.io/mixtureEM/reference/longitudinal_lrt.md)
  refuses to interpret a degenerate fit.** It warns when either input
  carries the flag — the statistic is meaningless in either direction,
  since a degenerate log-likelihood reflects a spike in the likelihood
  rather than fit to the data. Its existing warning for a negative
  statistic now names both things that can cause one: a failed search on
  the full model, or a degenerate restricted model outscoring it.

- **The `janousch` measurement-invariance comparison was testing the
  wrong restriction.** Measurement invariance is the hypothesis that the
  item parameters are equal across groups, which is
  `group_effects = "prevalence"` (measurement pooled, prevalences free)
  against `"both"`. The vignette and test compared `"measurement"`
  against `"both"`, which frees the item parameters and pools the
  prevalences — the opposite restriction. Both have been rewritten.

  This supersedes the note in the 0.2.0-era commit that introduced a
  fixed seed for that comparison: the seed was pinning a degenerate
  configural solution rather than curing a search failure, and it has
  been removed.

### New: `plot()` on a model-selection sweep

[`compare_mixtures()`](https://pdvalencia.github.io/mixtureEM/reference/compare_mixtures.md)
and
[`compare_longitudinal()`](https://pdvalencia.github.io/mixtureEM/reference/compare_longitudinal.md)
now return an object of class `mixture_comparison`, and
[`plot()`](https://rdrr.io/r/graphics/plot.default.html) on it draws the
information criteria against the number of classes — the elbow plot the
fit table was already being read as. The returned object indexes exactly
as the plain list it was, so `result$fit_table`, `result$models` and
`result$best_k` are unchanged.

`indices` takes any subset of `"BIC"`, `"AIC"` and `"SABIC"`; the
log-likelihood and the entropy are deliberately not allowed on that
axis, being on a different scale. `entropy = TRUE` puts relative entropy
in a second panel below on a fixed 0-1 axis rather than on a twin axis,
which would invite reading it as a fit criterion. Each line’s minimum is
marked, and a K whose maximum was found by a single random start is
drawn hollow. Following Masyn (2013), the plot is for reading the point
of diminishing returns rather than obeying the minimum — the BIC often
keeps falling slowly as classes are added.

### The coefficients and standard errors are now recoverable on the log scale

No printed output changes anywhere in this group. The odds ratios,
intervals and p-values in
[`print()`](https://rdrr.io/r/base/print.html),
[`summary()`](https://rdrr.io/r/base/summary.html) and
[`confint()`](https://rdrr.io/r/stats/confint.html) are what applied
researchers report and they are shown exactly as before. What changes is
that the log-scale quantities behind them can now be got at.

- **[`confint()`](https://rdrr.io/r/stats/confint.html) no longer rounds
  inside the object it returns.** It rounded the odds ratio and both
  bounds to three decimals *in the data*, not just for display, which
  destroyed precision in a stored result and put a 0.001 floor under any
  comparison of these numbers — larger than the disagreement such a
  comparison is usually trying to measure. Values are now returned at
  full precision and rounded only by the print method.
- **New [`vcov()`](https://rdrr.io/r/stats/vcov.html) method**, so
  `sqrt(diag(vcov(fit)))` gives the standard errors of the
  class-membership coefficients. It returns the `(K - 1) * D` matrix
  over the free coefficients, names its rows and columns
  `"Class k:predictor"`, and carries the estimator’s name in a `method`
  attribute as [`confint()`](https://rdrr.io/r/stats/confint.html)
  already does. The class the coefficients are taken against is reported
  in a `ref_class` attribute rather than assumed, since the classes are
  reordered by size after estimation.
- **[`coef()`](https://rdrr.io/r/stats/coef.html) gains
  `exponentiate`.** The default `TRUE` is exactly the existing
  behaviour. `FALSE` returns the multinomial-logit coefficients
  themselves. This is only convenience over `log(coef(fit))`, which
  already worked, but it makes the log scale discoverable from the
  documentation.

### Minor improvements

- The collapsed-class-variance warning is shorter, so it is no longer
  cut off by R’s default `warning.length` of 1000 bytes — which is what
  most consoles use, and which meant the remedies at the end of the
  message were the part that disappeared. It now names the flagged
  cells, says the fit is not interpretable and its BIC not comparable,
  and lists the three remedies; the reasoning it dropped was already in
  [`?fit_mixture`](https://pdvalencia.github.io/mixtureEM/reference/fit_mixture.md),
  which it points at. No default and no number changes.

## mixtureEM 0.2.0

### New: stepwise analyses on a fitted model

- **[`add_covariates()`](https://pdvalencia.github.io/mixtureEM/reference/add_covariates.md)
  and
  [`add_outcome()`](https://pdvalencia.github.io/mixtureEM/reference/add_outcome.md).**
  Once you have chosen an unconditional model, relating its classes to
  external variables no longer requires re-specifying (and
  re-estimating) the whole measurement model:

  ``` r

  fit <- fit_mixture(items, n_classes = 3)
  summary(add_covariates(fit, data[, c("age", "sex")]))
  summary(add_outcome(fit, data$bmi))
  ```

  Both verbs run only steps 2–3 of the bias-adjusted three-step approach
  (Bakk et al., 2014; Vermunt, 2010) on the stored step-1 solution, so
  the classes you inspected are exactly the classes the structural model
  describes — same solution, same class order, and no risk of a re-run
  landing in a different optimum. `fit_mixture(predictors = )` and
  `fit_mixture(outcome = )` remain available for one-call workflows and
  one-step (simultaneous) estimation.

### New: summary functions return their numbers

- [`measurement_summary()`](https://pdvalencia.github.io/mixtureEM/reference/measurement_summary.md)
  now returns (invisibly) a long-format data frame of the item
  parameters — `item`, `category`, `class`, `estimate` — alongside the
  printed tables, so results can be reused programmatically without
  touching the fitted object’s internals.
- [`summary()`](https://rdrr.io/r/base/summary.html) on a model with a
  structural part returns (invisibly) a list of tidy tables:
  `$coefficients` (class contrasts with SEs, p-values, odds ratios and
  confidence limits), `$omnibus` (per-covariate Wald tests), and
  `$outcome` (predicted probabilities or class means with their tests).
- New
  [`class_sizes()`](https://pdvalencia.github.io/mixtureEM/reference/class_sizes.md):
  one row per class with the model-estimated proportion, the expected
  count, and the modal-assignment count — the three numbers applied
  papers report.

### Output and plotting improvements

- Long variable and category names no longer break table alignment.
  Label columns size themselves to their content, and names past ~28
  characters are abbreviated in the display with a key printed under the
  table (the returned data frames always carry the full names).
- Profile and trajectory plots no longer clip long class labels on the
  right: margins are computed from the actual label widths, the legend
  position scales with the x-range, and overly long labels are
  shortened. The bottom margin now adapts to long rotated indicator
  names as well.
- Factor covariates: levels with no observations (e.g. after subsetting
  a pooled dataset) are dropped automatically instead of producing a
  degenerate `OR = 1.00 [1.00, 1.00]` row, and levels observed fewer
  than 5 times trigger a warning that their coefficients will be
  unstable.

### Breaking changes

- **Standard errors for covariate effects in 2- and 3-step models have
  changed, and every p-value and confidence interval for a class
  predictor moves with them.** They were computed from the Hessian the
  M-step stores, which measures the curvature of the *Q function* rather
  than of the step-3 log-likelihood the estimates actually maximise, and
  which takes no account of the fact that proportional assignment gives
  each case K weighted records. Both errors run the same way, so the
  reported standard errors were too small and the intervals too narrow.

  The new default, `se = "corrected"` on
  [`fit_mixture()`](https://pdvalencia.github.io/mixtureEM/reference/fit_mixture.md),
  is the first-order corrected estimator of Bakk, Oberski and Vermunt
  (2014): the step-3 sandwich plus the variance carried over from step
  1, which is estimated and not known. `se = "robust"` gives the
  sandwich alone; `se = "hessian"` inverts the step-3 observed
  information. See
  [`?covariate_se`](https://pdvalencia.github.io/mixtureEM/reference/covariate_se.md).

  A 250-replication coverage study on the design of Bakk et al.
  (`data-raw/covariate_se_simulation.R`) says how much this mattered.
  With n = 500 and entropy R² = 0.64, the old nominal 95% intervals
  covered between **54% and 88%** of the time, worst for the strongest
  coefficient; the new default covers 92–98%. With entropy R² near 0.90
  the old intervals covered 87–95% and the new ones 94–98%, and there
  the correction term is negligible — the sandwich alone does the work.
  **If you have published covariate p-values from this package with
  small or poorly separated classes, they were anti-conservative and are
  worth re-running.**

  [`summary()`](https://rdrr.io/r/base/summary.html),
  [`confint()`](https://rdrr.io/r/stats/confint.html) and
  [`analytical_wald_test()`](https://pdvalencia.github.io/mixtureEM/reference/analytical_wald_test.md)
  now print the name of the estimator behind the numbers they show.
  `correction = "BCH"`, one-step fits, and a covariate combined with a
  distal outcome in one structural model keep the uncorrected Hessian,
  and say so.

### New features

- **[`summary()`](https://rdrr.io/r/base/summary.html) prints an omnibus
  Wald test for each class predictor.** For a covariate with more than
  two categories, none of the per-dummy rows tests the covariate itself;
  the new block, printed under the coefficients, gives one test per
  covariate on (K−1) × (levels−1) degrees of freedom and inherits
  whichever variance estimator the model was fitted with.
  `prepare_covariates()` now records which dummy columns belong to one
  variable, and
  [`analytical_wald_test()`](https://pdvalencia.github.io/mixtureEM/reference/analytical_wald_test.md)
  matches `term_name` against the *variable* rather than by substring.
  The printed block carries the Hauck–Donner caveat: a covariate strong
  enough to nearly separate a class drives its own Wald statistic back
  towards zero.

- **Mixture latent Markov models, and the mover-stayer restriction.**
  [`fit_lta()`](https://pdvalencia.github.io/mixtureEM/reference/fit_lta.md)
  gains `n_classes`, which puts latent classes above the chain: each
  class gets its own initial distribution and its own transition
  matrices while they share one measurement model. `mover_stayer = TRUE`
  restricts the last class to the identity transition matrix — a group
  with zero probability of change (Vermunt, 2004). It answers a question
  a single chain cannot: is this one process, or a mobile group
  alongside a stable one?

  [`transition_matrix()`](https://pdvalencia.github.io/mixtureEM/reference/transition_matrix.md),
  [`status_prevalences()`](https://pdvalencia.github.io/mixtureEM/reference/status_prevalences.md)
  and [`plot()`](https://rdrr.io/r/graphics/plot.default.html) take a
  `class` argument; [`print()`](https://rdrr.io/r/base/print.html) and
  [`summary()`](https://rdrr.io/r/base/summary.html) report the class
  sizes and each class’s chain. Standard errors are **not** available
  for a mixture over chains, and the *unrestricted* mixture is demanding
  of the data — with a single indicator per occasion it is routinely not
  identified, and classes that collapse onto the same chain raise a
  warning.

- **Absolute and local fit diagnostics for categorical models.**
  [`absolute_fit()`](https://pdvalencia.github.io/mixtureEM/reference/absolute_fit.md)
  compares observed response-pattern frequencies with the model-implied
  ones (likelihood-ratio L², Pearson X², Cressie–Read).
  [`bivariate_residuals()`](https://pdvalencia.github.io/mixtureEM/reference/bivariate_residuals.md)
  is the local counterpart: the Pearson chi-square of each *pair* of
  items against the model-implied two-way table, divided by its degrees
  of freedom — the conditional-independence assumption showing its seams
  (Oberski et al., 2013).
  [`plot()`](https://rdrr.io/r/graphics/plot.default.html) draws them as
  a heat table anchored at 1.
  [`classification_table()`](https://pdvalencia.github.io/mixtureEM/reference/classification_table.md)
  yields the classification error that the bias-adjusted 3-step
  estimators exist to undo, and
  [`classification_diagnostics()`](https://pdvalencia.github.io/mixtureEM/reference/classification_diagnostics.md)
  prints it alongside the AvePP matrix. Neither diagnostic enumerates
  the response-pattern table, so both stay usable as indicators are
  added; the tests re-derive each statistic the slow way on small tables
  and require agreement to machine precision.

- [`classification_diagnostics()`](https://pdvalencia.github.io/mixtureEM/reference/classification_diagnostics.md)
  now uses the case weights, which matters for frequency-weighted
  pattern files where one row stands for many cases.

- **[`fit_gmm()`](https://pdvalencia.github.io/mixtureEM/reference/fit_gmm.md)
  fits growth mixture models**: class-specific growth curves in which
  cases also vary *within* their class through random growth factors
  (Muthén & Shedden, 1999). Because the outcome is continuous the random
  effects integrate out in closed form, so everything the package
  already offers applies unchanged:
  [`compare_mixtures()`](https://pdvalencia.github.io/mixtureEM/reference/compare_mixtures.md)
  and
  [`blrt()`](https://pdvalencia.github.io/mixtureEM/reference/blrt.md),
  predictors and distal outcomes through the three-step machinery,
  survey designs, and FIML for unobserved waves. The covariance
  structure is set by `random_effects`, `psi`, `residual`, and
  `residual_equal`, with conventional defaults. Solutions at the edge of
  the parameter space — a residual variance driven to zero, or a
  singular growth-factor covariance — warn rather than being reported as
  ordinary estimates.

- [`fit_gmm()`](https://pdvalencia.github.io/mixtureEM/reference/fit_gmm.md)
  also takes `growth_predictors`: covariates on the growth factors
  themselves, answering who *within* a trajectory class starts higher or
  grows faster — a different question from `predictors`, which asks who
  is in the class at all. Both can be asked in the same model with
  `n_steps = 1`. Growth-factor covariates must be complete: a case
  missing one has no model-implied mean, and
  [`fit_gmm()`](https://pdvalencia.github.io/mixtureEM/reference/fit_gmm.md)
  says so rather than deleting the case.

- **[`fit_lcga()`](https://pdvalencia.github.io/mixtureEM/reference/fit_lcga.md)
  fits latent class growth analysis**: each class follows its own
  fixed-effect polynomial trajectory (Nagin, 2005), with
  `family = "binomial"`, `"gaussian"`, or `"poisson"` setting the link
  scale. `degree` sets the shape of the curve and `time_scores` the
  spacing of the occasions. `flexmix` is a new `Suggests` dependency,
  used in the tests as independent corroboration on simulated designs.

- [`plot()`](https://rdrr.io/r/graphics/plot.default.html) for
  [`fit_lcga()`](https://pdvalencia.github.io/mixtureEM/reference/fit_lcga.md)
  and
  [`fit_gmm()`](https://pdvalencia.github.io/mixtureEM/reference/fit_gmm.md)
  draws the observed data behind the estimated curves — without it there
  is no way to tell a class that describes a real subgroup from one that
  has split a single cloud in half.

- `measurement = "count"` fits a Poisson measurement model: each
  indicator is Poisson-distributed within class with its own rate.
  Counts work everywhere the other indicator types do, and
  [`measurement_summary()`](https://pdvalencia.github.io/mixtureEM/reference/measurement_summary.md)
  reports a rate (lambda) per item and class.

- An emission can ask the EM driver for a higher iteration ceiling and a
  two-stage multi-start search, in which a short first pass ranks the
  restarts and only the survivors are run to convergence. Only the
  growth mixture emission uses them; every other model runs exactly the
  loop it did before.

### Bug fixes

- [`fit_lta()`](https://pdvalencia.github.io/mixtureEM/reference/fit_lta.md)
  reported a transition as sitting on the zero boundary only when it
  fell below `1e-6`; EM stops when the log-likelihood stops moving, not
  when a cell reaches zero, so practically-zero cells went unflagged.
  The threshold is now `1e-4`.

- **EM now converges for count, polytomous and mixed measurement
  models.** The default stopping rule is loose on purpose for binary and
  continuous indicators, whose fits are polished by an L-BFGS
  refinement; every other measurement model was outside that refinement,
  so where EM stopped was the answer — after five to ten iterations,
  short of the optimum by enough to reverse a BIC comparison between
  class solutions. Affected models now run the iterations they always
  needed (and are accordingly slower), including
  [`blrt()`](https://pdvalencia.github.io/mixtureEM/reference/blrt.md)
  replicates on those models.

- [`fit_mixture()`](https://pdvalencia.github.io/mixtureEM/reference/fit_mixture.md)
  warns when EM stops at `max_iter` without converging, instead of
  reporting it only through
  [`print()`](https://rdrr.io/r/base/print.html).

- Cases missing on *every* indicator are deleted before estimation and
  reported by [`print()`](https://rdrr.io/r/base/print.html) and in
  `$missing_data$n_empty_rows`. Previously they were retained, which
  left the parameter estimates correct but inflated *n* in BIC/SABIC,
  assigned every empty case modally to the largest class, and dragged
  relative entropy down. Two of the bundled datasets (`janousch`,
  `yrbs2005`) contain such rows, so their reported sample sizes and
  entropies change accordingly.

### Datasets and vignettes

- The vignette lineup now covers the package’s main analyses end to end,
  using only the exported accessor functions: LCA with covariates and a
  distal outcome (`ventura_leon`), latent profile analysis with missing
  data and multiple groups (`janousch`), class enumeration,
  repeated-measures LCA, latent transition analysis with a mover-stayer
  class, growth mixture modelling, and complex-survey LCA (`yrbs2005`).
- The `nlsy79_drinking` dataset and its vignette were removed; the
  repeated-measures LCA vignette now uses a bundled simulated dataset
  with a documented generating script.

## mixtureEM 0.1.0

- Initial release: latent class and profile analysis via mixture
  modelling, including binary, categorical, and continuous measurement
  models, structural models (predictors, distal outcomes), multi-step
  estimation with BCH/ML bias corrections, complex survey designs,
  missing data handling, and longitudinal models
  ([`fit_lta()`](https://pdvalencia.github.io/mixtureEM/reference/fit_lta.md),
  [`fit_rmlca()`](https://pdvalencia.github.io/mixtureEM/reference/fit_rmlca.md)).
