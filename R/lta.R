# ==============================================================================
# Latent Transition Analysis - user-facing fitting function
# ==============================================================================

#' Latent Transition Analysis
#'
#' @description
#' Fits a latent transition model: each person occupies a latent *status* at each
#' occasion, measured by the same indicators every time, and may move between
#' statuses from one occasion to the next. Where [`fit_rmlca()`] assigns a person
#' one class for the whole study, `fit_lta()` estimates both the prevalence of
#' each status and the *incidence of change* between them (Collins & Lanza, 2010,
#' ch. 7).
#'
#' Three things are estimated:
#' \describe{
#'   \item{status prevalences}{how common each status is at the first occasion;}
#'   \item{transition probabilities}{the chance of moving from each status to
#'     each other status, as a square table read from row (earlier occasion) to
#'     column (later occasion). There is one table per pair of adjacent
#'     occasions unless `transition_invariance` restricts them;}
#'   \item{item parameters}{what people in each status tend to answer, which is
#'     what gives the statuses their meaning.}
#' }
#'
#' Cases with individual items or whole occasions missing are kept in the
#' analysis rather than dropped.
#'
#' **Why measurement invariance defaults to `"full"`.** If a status is not
#' defined identically at every occasion, an apparent "transition" mixes real
#' change in the person with a change in what the status means, and the two
#' cannot be told apart. Holding the item parameters equal across occasions
#' removes that ambiguity, and is the usual practice (Collins & Lanza,
#' sec. 7.11). It is a testable restriction: fit the model both ways and compare
#' them with [`lr_test()`].
#'
#' @param indicators The repeated indicators, in any format accepted by
#'   [`fit_rmlca()`]: a wide matrix, a three-dimensional array, or a long data
#'   frame with `id` and `time`.
#' @param n_statuses Integer. Number of latent statuses: one number for every
#'   occasion, or one per occasion when the occasions differ, as when the
#'   enumeration at each wave picks a different number of profiles
#'   (`c(5, 4, 5)`). Each transition table then has a row per status at the
#'   earlier occasion and a column per status at the later one, and status
#'   numbers are kept as fitted rather than sorted by size. With different
#'   numbers the item parameters are estimated separately at each occasion
#'   by default (`measurement_invariance = "none"`); statuses the occasions
#'   share can be held equal with `invariant_statuses` (or `constraints`)
#'   under `measurement_invariance = "partial"`, so long as every status named
#'   exists at every occasion it is tied over. A status that exists at one
#'   occasion only has nothing to be equal to, so `"full"` is refused, as are
#'   `transition_invariance` other than `"none"`, more than one latent class,
#'   a random intercept, `predictors_items`, `group`, `target_status`,
#'   `n_steps` other than 1 and, with `predictors_transition`, any
#'   `transition_effects` but `"common"`. The search adds one start from a
#'   separate analysis of each occasion, its classes numbered so that the
#'   most alike across occasions share a number, beside the random starts.
#' @param times Integer. Number of occasions. Required for wide input.
#' @param measurement Measurement model for one occasion's items: `"binary"`,
#'   `"categorical"`, `"ordinal"`, `"continuous"`, or a named list for a mixed
#'   block, mapping each type to one occasion's items by position or by name
#'   (`list(binary = 1:3, continuous = 4:5)`), the types listed in the order
#'   their items come within each occasion. `"ordinal"` fits one cumulative-logit block per item, with its own
#'   number of ordered categories inferred per item (so a 3/3/2-category block
#'   needs no mixed specification); without a random intercept it is
#'   numerically identical to `"categorical"`. A continuous item's variances are
#'   free by status, so a status can sit on one tied value of it (a scale floor
#'   or ceiling) and run its variance to the boundary; a start that ends with
#'   more than 90% of a status on one value of such an item is ranked behind
#'   every start that does not, the rule every model in the package applies
#'   (see `bayes_constants` in [`fit_mixture()`]).
#' @param measurement_invariance Whether the item parameters are held equal
#'   across occasions: `"full"` (the default), `"none"`, or `"partial"` for only
#'   the items named in `invariant_items`. See the note above on why `"full"` is
#'   the sensible starting point.
#' @param invariant_items Items held equal across occasions when
#'   `measurement_invariance = "partial"`, given by name or position.
#' @param invariant_statuses Statuses held equal across occasions when
#'   `measurement_invariance = "partial"`, the others being estimated at each
#'   occasion: partial invariance by status rather than by item. A status that
#'   means the same thing at every wave can then sit beside one that changes
#'   (Johnson, 2021). The statuses named are tied on the items in
#'   `invariant_items`, or on every item when that is `NULL`. Statuses are
#'   interchangeable before the fit, so `invariant_statuses = 1:3` asks for
#'   three tied statuses and the search finds which; the fit keeps those
#'   numbers for them, and `order_by_size` sorts the tied and the free
#'   statuses each among themselves. Naming every status is
#'   `measurement_invariance = "partial"` on the same items. Only for a tied
#'   status does staying in it describe stability of the same profile, which
#'   is why the transition table says which statuses those are. Not yet
#'   available with a mixed measurement block.
#' @param constraints Equalities across occasions cell by cell, for a tie
#'   the shortcut above cannot write (a status held equal at some occasions
#'   only). A data frame with one row per (occasion, item, status) and the
#'   columns `block` (the occasion, by number or label), `item`, `class` (the
#'   status), `label` and, for continuous items, `parameter` (`"mean"` or
#'   `"variance"`; omitted, both). Rows sharing a label are held equal; a
#'   label ties one item's parameter for one status, across two or more
#'   occasions. Use with `measurement_invariance = "partial"` and none of
#'   `invariant_items`, `invariant_statuses` or `invariant_params`.
#'
#'   Rows with a `value` instead of a `label` fix a status's probability of a
#'   1 on a binary item: `block` names the occasion, or is `NA` (or absent)
#'   for every occasion. They work under any `measurement_invariance` and
#'   beside label rows. A cell held equal across occasions is one parameter
#'   there, so it is fixed at all of those occasions with one value or at
#'   none. A fixed cell costs no parameter, has no standard error and no
#'   prior term, and the statuses keep the numbers the table gives them
#'   (`order_by_size` is not applied). Two classic confirmatory models are
#'   written this way (Langeheine & van de Pol, 2002): a random-response
#'   status answering every item at 0.5, and the partially latent
#'   mover-stayer model, whose stayers are statuses fixed at 1 and 0 that
#'   `forbidden_transitions` keeps where they start. Not yet available on
#'   polytomous, ordinal or continuous items, or with `n_classes > 1`,
#'   `mover_stayer`, `random_intercept`, `predictors_items`, `group` or
#'   `n_steps > 1`.
#' @param invariant_params For continuous items with `invariant_statuses`:
#'   which of a tied status's parameters are held equal, `"means"` alone
#'   (the variances estimated at each occasion) or `c("means", "covariances")`
#'   (the default, both).
#' @param transition_invariance Whether the transition probabilities are held
#'   equal across occasions. `"none"` (the default) estimates a separate matrix
#'   for each pair of adjacent occasions; `"full"` shares one matrix throughout.
#'   Whether change happens at a constant rate is usually a substantive question
#'   rather than an assumption, and the two models are nested, so
#'   [`lr_test()`] tests it (Collins & Lanza, sec. 7.14).
#'
#'   `"slopes"` sits between the two and applies only when something predicts
#'   the transitions. It shares the covariate slopes across occasions while
#'   giving each occasion its own intercepts, so the effect of a covariate on
#'   moving between statuses is held constant over time but the underlying rate
#'   of movement is not. It costs `(n_statuses - 1) * (occasions - 2)`
#'   parameters more than `"full"` and is nested inside `"none"`, so
#'   [`lr_test()`] tests both restrictions. It requires
#'   `predictors_transition` (or a `group` acting on the transitions) and
#'   `transition_effects = "common"`, and with only two occasions it is
#'   identical to `"full"`.
#' @param forbidden_transitions Transitions that are impossible by design, as in
#'   a stage-sequential process where people cannot move backwards. Give a
#'   \eqn{K \times K} logical or 0/1 matrix, with `TRUE`/`1` marking a forbidden
#'   move, or a list of one matrix per pair of adjacent occasions. Forbidden
#'   cells are fixed at zero and do not count as estimated parameters
#'   (Collins & Lanza, sec. 7.10). With `predictors_transition`, only whole
#'   destinations can be forbidden (every move into a status, from every
#'   origin): the transition regression then has no category for them. With
#'   a different number of statuses at each occasion, give a list with one
#'   matrix per pair, each with a row per status at the earlier occasion and
#'   a column per status at the later one.
#' @param n_classes Number of latent classes *above* the chain. The default of
#'   1 is the ordinary latent transition model. With more, each class gets its
#'   own initial distribution and its own transition matrices while sharing the
#'   measurement model - a mixture latent Markov model, which asks whether the
#'   population contains several distinct processes rather than one.
#'
#'   Be warned that the unrestricted mixture is demanding of the data. With one
#'   indicator per occasion it is routinely not identified: on a well-known
#'   five-wave life-satisfaction panel, even hundreds of random starts return
#'   a likelihood *worse* than the restricted mover-stayer model nested
#'   inside it. Several indicators per occasion, or a restriction such as
#'   `mover_stayer`, is usually what makes the model findable. Classes that
#'   converge on the same chain are warned about.
#' @param mover_stayer Restrict the **last** latent class to the identity
#'   transition matrix: a "stayer" class with zero probability of change, the
#'   remaining classes being "movers" (Vermunt, 2004). Implies `n_classes = 2`
#'   unless more are asked for,
#'   in which case only the last class is a stayer. The restricted rows cost no
#'   parameters, so the model is nested in the unrestricted mixture and
#'   [`lr_test()`] tests it.
#' @param tie_initial_status For a mover-stayer fit, hold the occasion-1
#'   status distribution equal across the latent classes instead of
#'   estimating one per class. Drops the initial-status parameter count from
#'   `(K - 1) * C` to `K - 1`. Default `FALSE`. With a single latent class
#'   there is nothing to tie, so it has no effect and a warning says so.
#' @param random_intercept Add a random intercept to the measurement model
#'   (Muthen & Asparouhov, 2022): a person-level "how likely to endorse items
#'   in general" trait that regular LTA has no way to represent, and that can
#'   otherwise be mistaken for status separation and for stability over time.
#'   `"none"` (the default) fits ordinary LTA. `"continuous"` integrates over a
#'   normally-distributed factor by Gauss-Hermite quadrature (`n_quadrature`
#'   nodes); `"binary"` instead estimates a small number of discrete intercept
#'   classes (`n_ri` of them, 2 by default, the model's own case). Both require
#'   `measurement_invariance = "full"` and binary indicators. A random
#'   intercept combines with `mover_stayer`, with covariates on the initial
#'   status or the transitions (`predictors_initial`/`predictors_transition`),
#'   and with `group` (implemented as covariates on the same two, so this is
#'   one capability, not two); it still does not support `n_classes` > 1.
#'
#'   `"continuous"`'s restart search (`options(mixtureEM.lta_ri_search =
#'   "wide")`, the default) draws wide random starts -- perturbed item logits
#'   and loadings of either sign -- ranks them with a one-step generalised-EM
#'   M-step, and rescores every ranked candidate on the full quadrature grid
#'   before promoting survivors to the full search. On several published
#'   benchmark data sets it reaches the same or a better optimum, several
#'   times faster, than the search this package used before,
#'   and it escapes the inflated-loading local maximum that search could
#'   settle in. `options(mixtureEM.lta_ri_search =
#'   "narrow")` restores the earlier search exactly, for reproducing a fit
#'   made under it.
#'
#'   **Do not test a random intercept against regular LTA with [`lr_test()`]**:
#'   the continuous variant puts the null (loading = 0) on the boundary of the
#'   parameter space, and the binary variant adds a latent class variable, so
#'   the usual chi-squared reference distribution does not apply either way.
#'   Compare the two by BIC instead.
#'
#'   Whether a random intercept is worth adding is a sample-size question more
#'   than a modelling one. Tseng (2024), for the continuous-indicator analogue
#'   (RI-LPTA), puts the requirement at upwards of 2,000 cases for 80% power
#'   and 90% coverage at a between-profile separation of d = 0.75, with more
#'   items, occasions or separation lowering that bar; the asymmetry that
#'   makes trying it worthwhile anyway is that
#'   omitting a random intercept when one belongs costs a lot (inflated
#'   apparent separation and stability), while including one when it does not
#'   belong costs almost nothing (a handful of parameters, and BIC will say
#'   so, as it does on this package's own benchmark replication of the
#'   article's example).
#'
#'   Not built in this release: continuous indicators, a random *slope*,
#'   correlated residuals across time, or lag-2 dependence - the last of which
#'   the article itself reports
#'   as significant in both of its worked examples, so it is a real
#'   simplification and not a hypothetical one. Standard errors and the
#'   post-EM L-BFGS refinement are available for both binary and ordinal
#'   indicators. A random
#'   intercept crossed with several latent classes or `mover_stayer` is
#'   supported for both measurement families.
#'
#'   `predictors_random_intercept` regresses the factor on covariates. The
#'   item probabilities the fit reports are integrated over the factor at a
#'   zero random-intercept mean - the residual grid - not at each case's own
#'   predicted mean; the per-case means are in
#'   `random_intercept_scores()$predicted_mean`.
#' @param n_quadrature Number of Gauss-Hermite nodes for
#'   `random_intercept = "continuous"`. The default of 15 is a starting point
#'   to check, not a settled answer, the same way `n_init`'s default is a
#'   floor: raise it (15-30 nodes is the usual working range, more when the
#'   loadings are large) and confirm the log-likelihood moves by less than
#'   0.01. Make that check over a wide range
#'   of node counts rather than one step up. When a fit's thresholds are
#'   extreme, the item response is almost a step function of the factor, and
#'   the log-likelihood is then not even monotone in the number of nodes: two
#'   nearby small settings can differ by several log-likelihood units while
#'   both sit far from the converged value. One ordinal five-status fit used
#'   in this package's own validation reads -16047.3 at 15 nodes and -16040.5
#'   at 20, but settles at -16041.18 only from roughly 80 nodes upward.
#'   `n_quadrature = 1` is a valid,
#'   deliberate special case - a single node at 0 with mass 1 - under which
#'   the model reduces exactly to regular LTA; it is not a model worth fitting
#'   on its own, but is how the package's own test suite proves the node
#'   machinery is wired correctly. The node count matters more once
#'   `predictors_random_intercept` is used: the person-specific reweighting is
#'   exact only up to whatever quadrature error the fixed grid already has.
#' @param n_ri Number of discrete intercept classes for
#'   `random_intercept = "binary"`. The default of 2 is Muthen & Asparouhov's
#'   own case.
#' @param layout,id,time,items,item_names,time_labels Data-shape arguments,
#'   passed through as in [`fit_rmlca()`].
#' @param weights Optional case weights.
#' @param weight_type What the numbers in `weights` mean. `"sampling"` (the
#'   default) treats them as survey or probability weights and rescales them to
#'   sum to the number of cases; `"frequency"` treats them as counts of identical
#'   cases, as in a response-pattern table, and takes their sum as the sample
#'   size behind AIC and BIC.
#' @param strata,cluster Optional complex-survey design variables. When either is
#'   supplied, the standard errors become design-based: the case-level scores are
#'   aggregated to the primary sampling unit within stratum and used in a
#'   linearization sandwich, which protects inference against clustering.
#' @param n_init Number of random starts. Latent transition models have many
#'   local maxima; the default of 20 is a floor, not a recommendation. The fit
#'   reports how many starts reached the solution it kept, and warns when that
#'   count is 1; the answer there is `n_init = 100`, and a maximum that still
#'   does not replicate at 100 starts points at the specification rather than at
#'   the search. See `vignette("estimation")`.
#' @param refine Logical. If `TRUE` (default), each start that runs to
#'   convergence is followed by an L-BFGS climb on the same penalised objective
#'   the EM steps maximise, and the starts are then ranked on the refined
#'   log-likelihoods. EM converges to a fixed point of its own surrogate, which
#'   on a near-flat likelihood ridge can sit measurably short of the maximum;
#'   the climb steps past it, and never returns a fit worse than the one it was
#'   given. This is the same refinement [`fit_mixture()`] has always applied.
#'   It is a no-op - silently, and the fit is unchanged - for models whose free
#'   parameters it cannot differentiate: measurement families other than binary
#'   and continuous. Mixtures over chains (`n_classes` > 1) and covariate
#'   models are refined like any other supported model.
#' @param refine_from A model fitted by [`fit_lta()`] on the same data and with
#'   the same shape, whose solution this fit continues from. No random starts
#'   are run and `n_init` is ignored, because the search that produced the donor
#'   already ran and this only carries its winner further - typically to a
#'   tighter `tol` or a larger `max_iter`. Passing `n_init` alongside is an
#'   error rather than a silent override.
#' @param n_cores Positive integer. Number of processes to spread the random
#'   starts over. Default `1` (sequential). These are the slowest fits in the
#'   package and `n_init` is high by necessity, so this is where the argument
#'   earns the most. Starting values are drawn in this session before any
#'   fitting begins, so the fit is identical at every `n_cores`.
#'   `options(mixtureEM.n_cores = )` sets the default for a whole session; an
#'   argument given here overrides it.
#' @param max_iter,tol EM iteration limit and relative convergence tolerance.
#'   A mixture over chains (`n_classes` > 1) converges much more slowly and
#'   defaults to a tighter `tol` of 1e-11 and 5000 iterations, since the shared
#'   rule is a relative one and would otherwise stop the fit mid-climb. The
#'   restarts are then staged - a short first pass ranks them and only the
#'   top tenth (floor of 3) run on to convergence - so the tighter rule does
#'   not multiply the cost of the search. A random intercept with a free
#'   loading is staged the same way; on binary items its survivors keep the
#'   ordinary `tol` of 1e-8 and a Newton-type finish takes them to the
#'   maximum, which reaches the same optimum as the tighter rule several
#'   times faster, while on ordinal items they run to 1e-11 as above.
#'   Supplying either argument overrides all of this. (Unlike [`fit_mixture()`],
#'   whose EM tolerance is fixed and not user-adjustable, `tol` here is a
#'   real, respected argument, because a chain mixture converges slowly
#'   enough that the fixed rule would not do.)
#' @param smoothing How much smoothing to apply to the status prevalences and to
#'   the transition matrices, expressed as a number of pseudo-cases spread
#'   evenly over each conditional table. Sparse transition tables
#'   otherwise collapse onto probabilities of exactly zero, which are awkward to
#'   interpret and to test. The default of `1` is negligible at any realistic
#'   sample size; set it to `0` for unsmoothed maximum likelihood. It governs
#'   the status prevalences, the transition matrices and - with `n_classes` > 1 -
#'   the class weights, and it does **not** govern the measurement model, whose
#'   prior is `bayes_constants`.
#'
#'   It reaches the regressions too, once covariates predict the statuses.
#'   With `predictors_initial`, `predictors_transition`, or a `group` whose
#'   `group_effects` include them, the initial status and the transitions are
#'   multinomial logits rather than tables of counts, and the same mass is
#'   spread over the distinct covariate patterns: `smoothing / (K U)`
#'   pseudo-cases per status and pattern for the initial status, and
#'   `smoothing / (K^2 U)` per origin, destination and pattern for each
#'   transition matrix, `U` being the number of distinct covariate patterns.
#'   That is the prior [`fit_mixture()`] puts on its class regression. It keeps
#'   a coefficient finite when a covariate pattern never makes a transition,
#'   and it pulls a rare pattern harder than a common one, since its mass does
#'   not grow with the pattern's size.
#'
#'   The mass is one pseudo-case per *conditional table*, so with `K` statuses
#'   an origin row of a transition matrix carries a `K`th of it. It is spread
#'   evenly rather than in proportion to how often each destination is
#'   occupied: a rare origin row shrunk toward the destination marginal would
#'   be asserting that everyone moves to the prevalent status, which is a
#'   confident claim to make about a row the sample says little about, whereas
#'   an even spread is uninformative.
#'
#'   The cost falls on exactly those rows. On a row with few expected cases the
#'   prior carries a visible share of the estimate - at most
#'   \eqn{[a / (m + a)](1 - 1/K_a)} of it, where \eqn{a} is that row's share of
#'   the mass, \eqn{m} the cases expected in it and \eqn{K_a} the reachable
#'   destinations - and the fit says so when that share exceeds five percentage
#'   points, naming the worst row. The remedy worth reaching for first is
#'   `transition_invariance = "full"`, which puts every occasion's cases behind
#'   one pseudo-case; `smoothing = 0.5` simply halves the pull. `smoothing = 0`
#'   is not a good answer, since it removes the protection against transition
#'   probabilities of exactly zero that the prior is there to give.
#' @param bayes_constants Optional named list of prior strengths for the
#'   *measurement* model (`categorical`, `poisson`, `variances`); see
#'   [`fit_mixture()`]. The status and transition probabilities are governed by
#'   `smoothing` instead, so `latent` is not read here.
#' @param random_state Optional seed for reproducible starts.
#' @param order_by_size Relabel the statuses from most to least prevalent at the
#'   first occasion. Ignored whenever the labels already carry meaning, which is
#'   the case when `forbidden_transitions` defines an ordering of stages or when
#'   covariates index the statuses through their regression coefficients.
#' @param se Standard errors. `TRUE` (the default; `"hessian"` is the same)
#'   uses the inverse observed information of the objective the fit maximises: the
#'   log-likelihood plus the priors set by `smoothing` and `bayes_constants`,
#'   so the standard errors include the prior's curvature, which matters for
#'   rare statuses, transitions near zero and small samples. `FALSE` skips
#'   them. `"robust"` returns the sandwich estimator around the same
#'   curvature, \eqn{H^{-1} (B - H_p) H^{-1}}, with \eqn{B} the outer product of
#'   the case scores and \eqn{H_p} the prior's curvature, so that it reduces to
#'   the default when the model is correctly specified. In \eqn{B - H_p} the
#'   prior's curvature is taken on each parameter's natural scale: logits as
#'   fitted, and for a continuous item's variance the precision
#'   \eqn{1/\sigma^2}, on which the variance prior's curvature does not
#'   depend on the data. Under `strata` or
#'   `cluster` the default is that sandwich with the design-based \eqn{B};
#'   with sampling weights alone it is the robust sandwich, every case its
#'   own sampling unit. The
#'   observed information costs \eqn{2p} passes over the data, \eqn{p} the
#'   number of free parameters, so it takes seconds on most models and longer
#'   on a large random-intercept model. A model whose parameters cannot all be
#'   packed on an unconstrained scale (nominal, count or mixed indicators)
#'   gets the outer product of the case scores instead, and `"robust"` is not
#'   available for it; `$se$method` names the estimator used.
#' @param predictors_initial Optional covariates predicting the latent status at
#'   the first occasion (Collins & Lanza, sec. 8.10.1).
#' @param predictors_transition Optional covariates predicting the transitions
#'   between statuses (sec. 8.10.2).
#' @param predictors_items Optional covariates entering each indicator
#'   directly, inside each latent status - a test of measurement invariance
#'   with respect to those covariates. One proportional-odds slope per latent
#'   status per item per covariate, shared across occasions, so the cost is
#'   `n_statuses * n_items * ncol(predictors_items)` parameters. **This is not
#'   `group`**: `group` gives every group its own status prevalences and
#'   transition matrices while the measurement model stays invariant across
#'   groups, which is the assumption this argument exists to relax. Requires
#'   `measurement = "ordinal"` and `measurement_invariance = "full"`.
#'   Restricted to covariates taking few distinct values - see
#'   `options(mixtureEM.dif_max_patterns = )`. The item probabilities the fit
#'   reports are those of a case with every one of these covariates at zero.
#'
#'   Alternatively a named list, item name = a data frame (or a matrix with
#'   column names) of the covariates acting on that item, e.g.
#'   `list(item3 = data.frame(female))`, which frees slopes on the named items
#'   only. Items are named as the fit names them (occasion 1's column names
#'   with the occasion marker dropped), and a covariate is matched across
#'   items by its column name. Each slope is then shared by every status
#'   (uniform DIF, one parameter) unless the item is named in
#'   `predictors_items_by_status`.
#' @param predictors_items_by_status Names of items in the list form of
#'   `predictors_items` whose slopes differ by status (non-uniform DIF, one
#'   slope per status). The matrix form is already by status.
#' @param predictors_random_intercept Optional covariates predicting the
#'   continuous random intercept itself (the article's own Step 5). The
#'   factor's residual variance is fixed at 1 and its residual mean at 0, so no
#'   intercept is estimated and a constant column is refused: the coefficients
#'   are the regression of the stable trait on the covariates, and each costs
#'   one parameter. Requires `random_intercept = "continuous"`. The factor's
#'   orientation is arbitrary - the fit pins it by making the largest loading
#'   positive - so the sign of every coefficient is meaningful only relative to
#'   the loadings.
#' @param n_steps How the measurement model and the structural model are
#'   estimated relative to each other. `1` (default) fits both at once: the
#'   covariates and the latent statuses are estimated in one likelihood, so the
#'   covariates help decide what the statuses are. `2` is the two-step
#'   estimator (Bakk & Kuha, 2018; Bartolucci, Montanari & Pandolfi, 2015): the
#'   measurement model is fitted first on the indicators alone, held fixed, and
#'   `predictors_initial` / `predictors_transition` /
#'   `predictors_random_intercept` are then fitted on the full likelihood with
#'   the statuses no longer free to move. `3` is the bias-adjusted three-step
#'   estimator (Vermunt, 2010; Nylund-Gibson et al., 2014): the statuses are
#'   estimated, assigned, and the transitions are then estimated from the
#'   assignments with their classification error corrected for. See the two
#'   sections below.
#' @param transition_effects How covariates act on the transitions.
#'   `"common"` (default) gives each origin status its own intercepts but one
#'   slope per covariate shared across origins, which is the specification in
#'   Wang & Wang eq. 6.28 and by far the better-behaved one. `"by_origin"` fits
#'   a separate regression per origin status, which is saturated and often fails
#'   to converge usefully when transitions are sparse. A named character
#'   vector sets it covariate by covariate, e.g.
#'   `c(female = "by_origin", .default = "common")`: a covariate named
#'   `"by_origin"` gets its own slopes in every origin status while the others
#'   keep one slope shared across origins (a factor is named by its variable
#'   name and all its dummies follow it). Unnamed covariates take `.default`,
#'   itself `"common"` unless given. The by-origin slopes are reported as the
#'   last origin status's slope (the covariate's own term) and, for every
#'   other origin, its difference from that slope (`from:k x covariate`).
#' @param target_status One status number, or `NULL` (default). The predictors
#'   then move that status against all the others together (Collins & Lanza,
#'   2010, sec. 8.13): `predictors_initial` acts on the odds of starting in
#'   it, and `predictors_transition` on the odds of moving into it (from each
#'   origin under `"by_origin"`, or one shift for every origin under
#'   `"common"`). It is the multinomial logit with the covariate slopes of the
#'   other non-reference statuses held at 0, so the target's slope is the
#'   binomial log odds ratio and the remaining statuses share out the rest in
#'   proportions the predictors do not change. Intercepts stay free. Fixed
#'   slopes print as `(fixed)` and are not counted as parameters. Name the
#'   status on a measurement-only fit, by its item profile, and pass that fit
#'   as `refine_from` so the label holds; a random search labels the statuses
#'   in its own order. The reference status is the last one, or the one
#'   before it when the last is the target (the model is the same whichever
#'   other status is the reference). One-step fits only; `group`, mixtures,
#'   random intercepts, `predictors_items`, `forbidden_transitions`, a named
#'   `transition_effects` and `transition_invariance = "slopes"` are refused.
#' @param group Optional grouping variable for a multiple-group model
#'   (Collins & Lanza, sec. 8.2-8.3). It is entered as dummy predictors,
#'   saturated over the transition rows, which gives each group its own status
#'   prevalences and its own transition matrices while the measurement model
#'   stays invariant across groups.
#' @param group_effects Which parameters the grouping variable is allowed to
#'   shift: `"both"` (default), `"initial"`, `"transitions"` or `"none"`.
#'   Fitting the same data under two of these and comparing them with
#'   [`lr_test()`] gives the group-difference tests of sec. 8.6-8.8.
#' @param correction Three-step only. `"ML"` (default; Vermunt, 2010) holds
#'   each occasion's classification-error matrix fixed while the transitions
#'   are estimated, which is what removes the bias. `"none"` sets every matrix
#'   to the identity, which is the naive classify-analyse estimate: useful as
#'   the baseline the correction is measured against, and biased towards
#'   whatever the classification gets wrong. `"BCH"` (Bolck, Croon and
#'   Hagenaars, 2004) reweights instead: each case is spread over the status
#'   paths by the product, over occasions, of the rows of the inverted
#'   error tables for the statuses it was assigned, and step 3 fits the
#'   initial status and the transitions to those weighted paths. Some weights
#'   are negative and are kept. It uses modal assignment, reports the
#'   BCH-weighted log-likelihood, and its standard errors are the
#'   case-clustered sandwich; it does not yet support `predictors_items`,
#'   `strata` or `cluster`. With a `distal` outcome, the outcome's estimates
#'   are its weighted means, variances or proportions in each status (or
#'   status path, `distal_on = "path"`), from the same weights, so adding the
#'   outcome leaves the transitions exactly as they were.
#' @param assignment Three-step only. How each occasion's posteriors become
#'   the assigned status step 3 reads. `"proportional"` (default) spreads every
#'   case over the statuses in proportion to its posterior; `"modal"` assigns
#'   each case to its most likely status. The same argument, with the same
#'   default and for the same reason, as in [`add_covariates()`].
#' @param distal A distal outcome measured after the last occasion: a vector
#'   or a data frame with one row per case, in the rows of `indicators`. What
#'   it depends on is set by `distal_on`. With the default, `distal_on =
#'   "last"`, it is three-step only, with `assignment = "modal"`, and each
#'   column is modelled by the status at the last occasion -- a 0/1, logical or two-level factor
#'   column as binary with a status-specific probability, any other numeric
#'   column as Gaussian with a status-specific mean and variance -- and is
#'   estimated jointly with the structural model in step 3, so the outcome
#'   informs the last occasion's posteriors and the transitions (Vermunt,
#'   2010). A missing value contributes nothing to that case's likelihood.
#'   The estimates, with standard errors that carry step 1's uncertainty, are
#'   returned as `distal`; [outcome_contrasts()] gives the pairwise status
#'   differences. Under `correction = "BCH"` the outcome is fitted on the
#'   BCH weights instead, beside the transitions and without moving them; a
#'   case missing the outcome still counts for the transitions. A status
#'   whose weights leave the outcome no positive variance is refused with
#'   the reason, since the method has no estimate there (it happens with
#'   poorly separated statuses and many paths); `distal_variances = "equal"`
#'   is the usual remedy. `NULL` (the default) fits no outcome.
#' @param distal_on What a `distal` outcome depends on. `"last"` (the
#'   default) is the state at the last wave, fitted by the three-step as
#'   described under `distal`. `"path"` is the whole sequence of statuses,
#'   one mean (or proportion) per path, so the outcome can depend on where a
#'   person started as well as where they ended (Asparouhov & Muthen, 2021,
#'   sec. 8.3); it needs `n_steps = 3` and `correction = "BCH"`, and with
#'   `K` statuses and `T` occasions it estimates `K^T` cells, so each path
#'   needs enough people. The rows of `distal` are labelled by the path, as
#'   `"1-2-2"` (status at each occasion, first occasion first). `"chain"` is
#'   the type of change: the latent
#'   class above the chain of statuses in a mixture model (`n_classes >= 2`,
#'   or `mover_stayer = TRUE`, where the classes are movers and stayers), so
#'   the outcome answers "do people who change in this way do better or worse
#'   later?". `"both"` lets it depend on the type of change and the state at
#'   the last wave together, one mean (or probability) per pair. Both are
#'   fitted in one step (`n_steps = 1`): the outcome joins the likelihood,
#'   each column Gaussian with a mean and variance per class (per pair), or
#'   binary with a probability per class (per pair), a missing value
#'   contributing nothing. Its variances and probabilities carry the same
#'   priors as the items (`bayes_constants$variances` and
#'   `$categorical`), centred on the outcome's own mean and variance; set
#'   both to 0 for plain maximum likelihood. Because the outcome helps define
#'   the classes, a strong outcome can pull them towards itself; compare the
#'   classes with and without it. The estimates are returned as `distal`,
#'   with a `class` column (and `status` for `"both"`), and
#'   [outcome_contrasts()] gives the class-versus-class differences (with
#'   `mover_stayer = TRUE`, stayers versus movers). Not yet available with
#'   covariates, groups, a random intercept, `strata`/`cluster`,
#'   `refine_from` or `se = "robust"`; the standard errors are
#'   the observed information of the fitted objective. To keep the classes
#'   where the model without the outcome puts them, fit it without `distal`
#'   and call [add_outcome()] on it, with the same `distal_on`;
#'   `n_steps = 3` (BCH or ML) or `2` (the two-step) here does exactly that.
#'   **Which to use.** In simulation (two statuses, three occasions) the
#'   one-step estimated the difference between types of change best: the
#'   items alone often place the line between movers and non-movers
#'   wrongly, the stepwise estimates were pulled towards zero, and no
#'   correction for misclassification restores a class step 1 did not find.
#'   But when the outcome did not differ at all, the one-step called a
#'   difference significant 22% of the time at the 5% level, against 1-4%
#'   for the stepwise routes, because it can split people by outcome noise.
#'   So estimate with the one-step and confirm with the stepwise route: if
#'   the one-step's class sizes have moved away from those of the model
#'   without the outcome, or the stepwise difference is near zero, treat
#'   the difference as unconfirmed. With `mover_stayer = TRUE` the classes
#'   are fixed by the model and both routes were accurate.
#' @param distal_variances How many variances a Gaussian `distal` outcome
#'   has. `"free"` gives it one per row of its table (per status, path,
#'   class or pair); `"equal"` gives it one variance shared by every row, so
#'   only the means differ. A shared variance is estimated from every case
#'   at once, so it stays positive where a status or path with few people
#'   (or, under BCH, mostly negative weights) would leave its own variance
#'   at zero or below; its cost is the assumption that the spread around
#'   each mean is the same. Under `correction = "ML"` the two can be
#'   compared by the BIC of step 3. `NULL` (the default) is `"free"`, except
#'   for `distal_on = "chain"` or `"both"` with `n_steps = 2` or `3`, which
#'   take [add_outcome()]'s default, `"equal"`. Not yet available with
#'   `distal_on = "chain"` or `"both"` in one step.
#' @param missing_predictors What to do with a case missing a value of
#'   `predictors_initial`, `predictors_transition`, `predictors_items` or
#'   `predictors_random_intercept`. `"listwise"` (the default) fits the
#'   one-step model (`n_steps = 1`) without that case, with a message saying
#'   how many cases that was; `"mean"` keeps it and completes the missing
#'   value under the Gaussian marginal of the covariates, which for a single
#'   covariate is its mean. Deleting the case leaves the regressions unbiased
#'   when whether a covariate is missing depends on the covariate itself or
#'   on the status, and completing it with the mean does not (Little, 1992).
#'   Under `n_steps = 2` or `3`, `"listwise"` keeps the case in step 1, where
#'   its responses still inform the measurement model and the classification
#'   error, and gives it weight zero in the step that fits the initial-status
#'   and transition regressions; it keeps its step-1 posterior. A missing
#'   `predictors_items` value is completed in either case. `print()` says
#'   how many cases each step used ([missing_data]).
#' @param residual_associations Links between categorical items that the
#'   statuses do not explain (Asparouhov & Muthen, 2015). `"u4 with u5"` (or
#'   `c("u4", "u5")`) links two items at every occasion: one coefficient over
#'   the occasions when both items are held equal across them, else one per
#'   occasion. `"u1 with u1"` links an item with itself at adjacent
#'   occasions, one coefficient for every step, and `"across_time"` does this
#'   for every item. Give several as a list. Each linked set of items is one
#'   loglinear table given the status path; a binary or ordinal pair carries
#'   one coefficient on the product of the codes (the log odds ratio for a
#'   binary pair), a nominal pair the full table. The model sums over every
#'   status path, so it is limited to 1,024 paths (statuses to the power of
#'   occasions), and it fits one chain of statuses with no covariates,
#'   classes, groups, random intercept or survey design. The result has class
#'   `"lta_assoc"` (see [lta_assoc-methods]).
#' @param associations_equal Must be `TRUE`: each association is the same in
#'   every status.
#' @param residual_covariances Within-status covariances between continuous
#'   items that the statuses do not explain ("correlated residuals"). Name
#'   the pairs by the item base names, as in [`fit_mixture()`]: `"y1 with
#'   y2"`, `c("y1", "y2")`, a list of pairs, or `"all"`. Each pair is freed
#'   at every occasion, inside that occasion only, so the statuses still form
#'   a chain and the likelihood is exact with missing items (full
#'   information). Under `measurement_invariance = "full"` a status's means,
#'   variances and covariances are held equal across occasions; under
#'   `"none"` every occasion has its own. Covariates on the initial statuses
#'   and the transitions (`predictors_initial`, `predictors_transition`) are
#'   available with it; ties by item or by status, a random intercept,
#'   several classes, item covariates, groups, weights, survey designs and
#'   the two- and three-step routes are not available with it yet. The
#'   variance prior (`bayes_constants$variances`) applies to each status's
#'   covariance matrix, centred on each occasion's marginal variances.
#' @param covariances_equal `TRUE` shares each pair's covariance by the
#'   statuses; the default (`NULL`, read as `FALSE`) gives each status its
#'   own, as each status already has its own variances.
#' @param ... Not used. A name `fit_lta()` does not take is refused, so a
#'   misspelled argument stops the fit rather than being ignored.
#' @param standard_errors Old name of `se`; still accepted.
#'
#' @return An object of class `"lta_model"` with components including `delta`,
#'   `tau` (a list of transition matrices), `prevalences` (status prevalence by
#'   occasion), `gamma` (posterior status probabilities by occasion), `mm`,
#'   `metrics` and `n_params`.
#'
#'   Two diagnostics come with it. `boundary` lists the transition cells the data
#'   have driven to zero, and `smoothing_influence` gives, for each origin row,
#'   the cases expected in it and the share of the estimate the `smoothing`
#'   prior is carrying. `smoothing_influence` is `NULL` when `smoothing` is 0 or
#'   when covariates predict the transitions, since a transition is then a
#'   regression with no origin row of counts to report a pull on.
#'
#'   With `n_classes` > 1 those parameters gain a class index: `delta` becomes a
#'   classes-by-statuses matrix, `tau` a list of per-class lists, and
#'   `class_weights`, `class_posterior` and `gamma_by_class` are added.
#'   `prevalences` stays the whole-sample marginal, with the per-class ones in
#'   its `"by_class"` attribute; [`status_prevalences()`] and
#'   [`transition_matrix()`] take a `class` argument to reach them, and the
#'   standard errors cover the class weights too.
#'
#'   `metrics$entropy` (the headline number, printed by `print()`) is the
#'   relative entropy of the joint latent-status path across all occasions at
#'   once: one classification per case over the `K^T` possible paths,
#'   normalised by `n * T * log(K)`. The per-occasion alternative -- the
#'   relative entropy of each occasion's status posterior on its own,
#'   normalised by `log(K)` -- is `metrics$entropy_by_occasion` (printed by
#'   `summary()`). A per-occasion entropy can also be normalised by the
#'   entropy of that occasion's estimated status proportions instead of by
#'   `log(K)`; the two are related by `1 - (1 - r2) * log(K) / H(pi_hat)`,
#'   where `r2` is the package's value, `K` is `n_statuses`, and `H(pi_hat)`
#'   is the entropy of that occasion's estimated status proportions (from
#'   [`status_prevalences()`]).
#'
#' @section The two-step estimator (`n_steps = 2`):
#'
#'   A latent transition model is two models stacked: a measurement model
#'   saying what the statuses are, and a structural model saying who starts in
#'   which one and who moves. Fitting both at once (`n_steps = 1`) lets the
#'   covariates take part in defining the statuses, so adding or dropping a
#'   covariate can change what the statuses mean. The two-step estimator
#'   removes that: step 1 fits the measurement model on the indicators alone,
#'   step 2 holds it fixed and maximises the same full likelihood over the
#'   structural coefficients only. Each E-step still runs on the joint model,
#'   so this is one-step estimation with one block pinned -- there is no class
#'   assignment and no classification table anywhere in it.
#'
#'   What that buys: the statuses are fixed before any covariate is looked at,
#'   so several structural models can be compared on one measurement model and
#'   none of them can redefine it. What it costs: like every stepwise
#'   estimator, the coefficients are biased towards zero when the statuses are
#'   poorly separated or the sample is small (Bakk & Kuha, 2018, Tables 1 and
#'   3). With well-separated statuses the two estimators agree closely.
#'
#'   Step 1 is this same call with the structural predictors dropped, so it
#'   takes the same `n_init`, `random_state`, invariance constraints and
#'   priors; it is returned on the fitted object as `$step1`, and the item
#'   parameters of the returned fit are identical to its. Step 2 runs no
#'   restarts of its own -- with the measurement block fixed there is nothing
#'   left for a restart to search.
#'
#'   Standard errors for the structural coefficients carry the step-1
#'   uncertainty. Step 2 holds the measurement parameters fixed, but they were
#'   estimated rather than known, and their sampling error propagates into
#'   everything built on top of them. What is reported is therefore the
#'   pseudo-maximum-likelihood variance of Bakk & Kuha's equation 5,
#'   \eqn{V = V_2 + V_1}: \eqn{V_2} is the inverse observed information, in the
#'   structural coefficients, of the full likelihood plus the structural prior
#'   set by `smoothing`, and \eqn{V_1} carries step 1's variance -- its own
#'   default standard errors -- across through the cross-curvature between
#'   the two blocks. \eqn{V_1} is negligible when the statuses are well separated and
#'   is most of the variance when they are not, which is the same condition
#'   that governs the attenuation above. The measurement parameters of a
#'   two-step fit report the step-1 fit's own standard errors, since that is
#'   the fit that estimated them.
#'
#'   With `predictors_items`, step 1 also regresses the initial status and the
#'   transitions on the item covariates (one slope per covariate shared across
#'   origins), so the item slopes measure the direct effect on the item alone
#'   and do not absorb the covariate's association with the status. Step 2
#'   then replaces that regression with the caller's structural model.
#'
#'   Two costs come with it. The information matrices are differenced
#'   numerically, which is a few thousand likelihood evaluations and can take
#'   minutes on a large model; pass `se = FALSE` to skip it.
#'   And `se = "robust"` is the sandwich on the case-level
#'   scores, which is a step-2-only estimator and does not include
#'   \eqn{V_1}. `n_steps = 1` is unaffected by any of this.
#'
#' @section The three-step estimator (`n_steps = 3`):
#'
#'   Step 1 fits the measurement model with no transitions at all: each
#'   occasion gets its own status prevalences and nothing links one occasion's
#'   status to the next. That is deliberate. A model with transitions smooths
#'   each occasion's posterior along the chain, so the status assigned at
#'   occasion 2 would carry information about occasions 1 and 3, and step 3
#'   could no longer treat it as a lone, imperfect measurement of the status
#'   at occasion 2. `measurement_invariance` applies to step 1 as usual.
#'
#'   Step 2 assigns a status at every occasion (see `assignment`) and records,
#'   for each occasion separately, how often an assigned status differs from
#'   the true one. The matrices differ by occasion because the error depends
#'   on the base rates, and in a transition model the base rates move: on the
#'   [`ecls_reading`] panel one status holds 1.8% of the children at the first
#'   occasion and 81% at the last, and it is misclassified two times in five at
#'   the first occasion against one in fifty averaged over all four. A cell the
#'   data leave empty is held at 1e-6 rather than zero, so no transition is
#'   ruled out by a classification table.
#'
#'   Step 3 is a latent transition model with one indicator per occasion, the
#'   assigned status, whose response probabilities are those matrices held
#'   fixed. It takes `predictors_initial`, `predictors_transition`,
#'   `transition_effects`, `transition_invariance` and `forbidden_transitions`
#'   exactly as a one-step fit does. The returned object is the step-3 fit;
#'   `$step1` is step 1, and `$threestep` holds the error matrices (rows the
#'   assigned status, columns the true one), the step-1 prevalences by
#'   occasion and the modal assignments.
#'
#'   The step-3 fit's `loglik` and `metrics` are the likelihood of the
#'   assigned statuses, not of the items, and are on a different scale from a
#'   one- or two-step fit's. `print()` and [`compare_longitudinal()`]
#'   therefore report step 1's criteria, labelled as such, and [`lr_test()`]
#'   refuses a three-step fit beside a one- or two-step one.
#'
#'   With `measurement_invariance = "none"` and no transitions, nothing in
#'   step 1 says which status at occasion 2 is the same as a given status at
#'   occasion 1. The labels are matched: status \eqn{k} at every occasion is
#'   the one whose item profile is closest, in summed squared distance, to
#'   status \eqn{k}'s at occasion 1. `$threestep$alignment` records the match.
#'   With `transition_invariance = "none"` step 3's likelihood does not depend
#'   on the labels, only its reading does; with `"full"` or `"slopes"` it does,
#'   so inspect the step-1 profiles before relying on those.
#'
#'   Step 3's standard errors carry step 1's uncertainty. The error matrices
#'   are computed from step 1's estimates, which have sampling error of their
#'   own, so treating them as known understates every standard error in step
#'   3. The reported variance is the first-order pseudo-maximum-likelihood
#'   one of Bakk, Oberski and Vermunt (2014): step 3's own inverse information
#'   plus the variance of step 1's estimates, carried through the error
#'   matrices (and, under proportional assignment, through the weights the
#'   posteriors give the reduced data). The step-3-only part is kept as
#'   `$se$threestep_V2` and step 1's variance as `$se$step1_vcov`. Both are
#'   the inverse information of the objective each step maximises, the
#'   log-likelihood plus the prior set by `smoothing` (and, in step 1, the
#'   item prior of `bayes_constants`), so they include the prior's
#'   curvature. Under
#'   `correction = "none"` with modal assignment step 1 never reaches step 3,
#'   and the standard errors are step 3's own.
#'
#'   With `strata` or `cluster` and `assignment = "modal"`, the variance is
#'   the design-based sandwich over both steps at once: each case's scores in
#'   step 1 and in step 3 are combined through the same first-order term,
#'   summed within primary sampling units and compared across them within
#'   strata. Clustering therefore widens the step-1 part as well as step 3's
#'   own, and any correlation between the two steps' scores within a cluster
#'   is counted rather than assumed away. Proportional assignment refuses a
#'   design, because its step-3 rows are status combinations, not cases.
#'
#'   Two more things to know when reading the result. Step 3's log-likelihood
#'   is that of the assigned statuses, not of the items, so it must never be
#'   compared with a one- or two-step fit's. And the estimator covers one
#'   chain of statuses on a measurement model every case shares: random
#'   intercepts, `n_classes > 1`, `mover_stayer` and `group` are refused.
#'
#'   `predictors_items` is accepted and acts in step 1 only, where the status
#'   at every occasion is also regressed on the same covariates (without that
#'   regression the item slope would have to carry the whole association
#'   between the covariate and the status). Step 3 fits whatever
#'   `predictors_initial` and `predictors_transition` ask for. Step 3's
#'   standard errors carry step 1's uncertainty here too, item slopes and
#'   status regressions included.
#'
#' @references
#' Asparouhov, T., & Muthen, B. (2021). Auxiliary variables in mixture
#' modeling: Using the BCH method in Mplus to estimate a distal outcome model
#' and an arbitrary secondary model. \emph{Mplus Web Notes}, No. 21, version
#' 11.
#'
#' Langeheine, R., & van de Pol, F. (2002). Latent Markov chains. In J. A.
#' Hagenaars & A. L. McCutcheon (Eds.), \emph{Applied Latent Class Analysis}
#' (pp. 304-341). Cambridge University Press - the random-response and
#' partially latent mover-stayer models written with fixed values.
#'
#' Collins, L. M., & Lanza, S. T. (2010). \emph{Latent Class and Latent
#' Transition Analysis: With Applications in the Social, Behavioral, and Health
#' Sciences}. Wiley (chapters 7-8).
#'
#' Nylund-Gibson, K., Grimm, R., Quirk, M., & Furlong, M. (2014). A latent
#' transition mixture model using the three-step specification.
#' \emph{Structural Equation Modeling}, \emph{21}(3), 439-454.
#' \doi{10.1080/10705511.2014.915375}
#'
#' Chung, H., Lanza, S. T., & Loken, E. (2008). Latent transition analysis:
#' inference and estimation. \emph{Statistics in Medicine}, \emph{27}(11),
#' 1834-1854. \doi{10.1002/sim.3130}
#'
#' Fienberg, S. E., & Holland, P. W. (1973). Simultaneous estimation of
#' multinomial cell probabilities. \emph{Journal of the American Statistical
#' Association}, \emph{68}(343), 683-691.
#' \doi{10.1080/01621459.1973.10481405}
#'
#' Little, R. J. A. (1992). Regression with missing X's: A review.
#' \emph{Journal of the American Statistical Association}, \emph{87}(420),
#' 1227–1237. \doi{10.1080/01621459.1992.10476282}
#'
#' Muthen, B., & Asparouhov, T. (2022). Latent transition analysis with random
#' intercepts (RI-LTA). \emph{Psychological Methods}, \emph{27}(1), 1-16.
#' \doi{10.1037/met0000370}
#'
#' Bakk, Z., & Kuha, J. (2018). Two-step estimation of models between latent
#' classes and external variables. \emph{Psychometrika}, \emph{83}(4),
#' 871-892. \doi{10.1007/s11336-017-9592-7} - the estimator behind
#' `n_steps = 2`.
#'
#' Bartolucci, F., Montanari, G. E., & Pandolfi, S. (2015). Three-step
#' estimation of latent Markov models with covariates. \emph{Computational
#' Statistics & Data Analysis}, \emph{83}, 287-301.
#' \doi{10.1016/j.csda.2014.10.017} - the longitudinal case. Their step 1
#' pools the occasions into one cross-sectional latent class model; the step 1
#' here is the latent transition model's own measurement block, which already
#' carries whatever invariance constraints the fit asks for. Both hold the
#' measurement parameters fixed and maximise the full likelihood over the
#' structural ones.
#'
#' Vermunt, J. K. (2010). Latent class modeling with covariates: Two improved
#' three-step approaches. \emph{Political Analysis}, \emph{18}(4), 450-469.
#' \doi{10.1093/pan/mpq025} - the correction behind `n_steps = 3`.
#'
#' Bakk, Z., Oberski, D. L., & Vermunt, J. K. (2014). Relating latent class
#' assignments to external variables: Standard errors for correct inference.
#' \emph{Political Analysis}, \emph{22}(4), 520–540. \doi{10.1093/pan/mpu003}
#' - the standard errors of `n_steps = 3`.
#'
#' Tseng, M.-C. (2024). Latent profile transition analysis with random
#' intercepts (RI-LPTA). \emph{Structural Equation Modeling}, \emph{31}(4),
#' 626-634. \doi{10.1080/10705511.2023.2284671} - the sample-size analysis
#' behind the guidance above.
#'
#' @seealso [`transition_matrix()`], [`status_prevalences()`],
#'   [`lr_test()`], [`lta_g2()`], [`fit_rmlca()`].
#' @export
fit_lta <- function(indicators,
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
                    id = NULL, time = NULL, items = NULL,
                    item_names = NULL, time_labels = NULL,
                    weights = NULL,
                    weight_type = c("sampling", "frequency"),
                    strata = NULL,
                    cluster = NULL,
                    n_init = 20,
                    refine = TRUE,
                    refine_from = NULL,
                    max_iter = 1000,
                    n_cores = .default_n_cores(),
                    tol = 1e-8,
                    smoothing = 1.0,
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
                    standard_errors = NULL) {

  # Read before anything can touch `n_init`: `refine_from` refuses to be given
  # a restart budget, and "the user did not ask for one" is only knowable here.
  n_init_default <- missing(n_init)
  # The items' type settles what the statuses are, so it is never assumed.
  if (missing(measurement))
    .require_occasion_measurement("fit_lta", indicators, is.null(id),
                                  c("binary", "categorical", "ordinal",
                                    "continuous", "count"))
  # Read for the same reason: with a different number of statuses at each
  # occasion the default becomes "none" (R/lta_unequal.R).
  mi_default <- missing(measurement_invariance)
  .refuse_unknown_dots("fit_lta", names(list(...)), ...length(),
                       setdiff(names(formals(sys.function())), "..."))

  # The transition-free measurement model: every transition row within an
  # occasion is the same vector, so the statuses are independent across
  # occasions and each occasion carries its own free prevalences. It is the
  # step-1 model of the bias-adjusted three-step estimator, the joint model
  # with no association (fit_joint_classes()) and, with latent classes above
  # the chain, the higher-order model (fit_higher_order()), so it rides `...`
  # rather than the signature -- an argument on the signature is a promise to
  # a user, and the only combinations this model has been reasoned about in
  # are the ones those callers ask for. Everything else is refused below
  # rather than silently accepted.
  tau_independent <- isTRUE(list(...)[[".transition_free"]])
  # Only the first `.initial_statuses` statuses can be occupied at occasion 1;
  # the rest start with probability exactly zero. The joint model's padded
  # `ca` classes when `ca` has fewer classes than `cs` (fit_joint_classes()),
  # on `...` for the same reason `.transition_free` is.
  n_initial <- list(...)[[".initial_statuses"]]
  # How many statuses are real at each occasion: the joint model's two class
  # variables differ in their number of classes, and the measurement prior of
  # each is spread over its own classes, never over the padding.
  n_prior <- list(...)[[".prior_statuses"]]

  # The step-3 model of the bias-adjusted three-step estimator: one assigned-
  # status indicator per occasion whose response probabilities are KNOWN rather
  # than estimated, because step 2 computed them. A list of `Tn` `K x K`
  # matrices, rows the true status and columns the assigned one, which is the
  # emission's own orientation and the TRANSPOSE of what .classification_error()
  # returns -- .lta_threestep_step3() does the transposing, at the one place the
  # two conventions meet. On `...` for the same reason `.transition_free` is:
  # the user surface is R5's W5, and an argument on the signature is a promise
  # about combinations that have not been reasoned about yet.
  fixed_mm <- list(...)[[".fixed_emission"]]
  # Donor-shaped starting points added to the random pool rather than replacing
  # it: each runs exactly as a random restart does and is ranked with them, so
  # the winner can only improve. Internal, for the three-step's pattern start
  # (.lta_threestep_pattern_start()).
  extra_starts <- list(...)[[".extra_starts"]]
  # A function that writes a known solution into a freshly drawn start, which
  # then replaces the whole pool: one run, unstaged, from that point. Internal,
  # for the joint model's step 1 started from its two separate LCAs
  # (.joint_lca_writer(), R/joint_classes.R), whose parameters are not an
  # lta_model a `refine_from` could carry.
  start_writer <- list(...)[[".start_writer"]]
  # The same kind of writer, for the higher-order model's one-step search
  # (fit_higher_order()): it seeds the second half of the random pool with
  # each dimension's own latent class analysis, and .ho_diverse_start() then
  # draws every profile a composition of its own. NULL everywhere else.
  diverse_writer <- list(...)[[".diverse_writer"]]
  # The distal outcome as step 3 receives it, already prepared and aligned
  # with step 3's rows by .lta_threestep_step3(). The user's `distal` is read
  # only on the three-step path below.
  distal_d <- list(...)[[".distal"]]

  measurement_invariance <- match.arg(measurement_invariance)
  transition_invariance  <- match.arg(transition_invariance)
  random_intercept       <- match.arg(random_intercept)
  layout                 <- match.arg(layout)
  # A named vector sets the effect covariate by covariate (.lta_tau_cross()):
  # the fit is then the "common" regression with the named covariates crossed
  # with the origin dummies.
  tau_cross_spec <- NULL
  if (!is.null(names(transition_effects))) {
    tau_cross_spec     <- transition_effects
    transition_effects <- "common"
  } else {
    transition_effects <- match.arg(transition_effects)
  }
  group_effects          <- match.arg(group_effects)
  missing_predictors     <- match.arg(missing_predictors)
  weight_type            <- match.arg(weight_type)
  standard_errors <- .lta_se_arg(.arg_alias(se, standard_errors, !missing(se),
                                            "se", "standard_errors"))

  n_steps <- as.integer(n_steps)[1L]
  if (is.na(n_steps) || !(n_steps %in% 1:3))
    stop("`n_steps` must be 1, 2 or 3.", call. = FALSE)

  # Residual associations (R/lta_associations.R) sum over the status paths and
  # fit one chain of statuses; what that route does not carry is refused here,
  # before anything else is read.
  if (!is.null(residual_associations)) {
    if (!isTRUE(associations_equal))
      stop("In `fit_lta()` each association is the same in every status; ",
           "`associations_equal = FALSE` is not available yet.", call. = FALSE)
    bad <- c(
      "n_steps > 1"           = n_steps != 1L,
      "n_classes > 1"         = n_classes > 1,
      "mover_stayer"          = isTRUE(mover_stayer),
      "random_intercept"      = !identical(random_intercept[1L], "none"),
      "predictors"            = !is.null(predictors_initial) ||
        !is.null(predictors_transition) || !is.null(predictors_items) ||
        !is.null(predictors_random_intercept),
      "group"                 = !is.null(group),
      "weights"               = !is.null(weights),
      "strata or cluster"     = !is.null(strata) || !is.null(cluster),
      "constraints"           = !is.null(constraints),
      "invariant_statuses"    = !is.null(invariant_statuses),
      "invariant_params"      = !is.null(invariant_params),
      "forbidden_transitions" = !is.null(forbidden_transitions),
      "target_status"         = !is.null(target_status),
      "refine_from"           = !is.null(refine_from),
      "different numbers of statuses" = length(n_statuses) > 1L,
      "se = \"robust\"" = identical(standard_errors, "robust"),
      "transition_invariance = \"slopes\"" =
        identical(transition_invariance[1L], "slopes"),
      "this measurement" = !(is.character(measurement) &&
        length(measurement) == 1L &&
        measurement %in% c("binary", "bernoulli", "categorical",
                           "multinoulli", "ordinal")))
    if (any(bad))
      stop("`residual_associations` is not available yet together with ",
           paste(names(bad)[bad], collapse = ", "), ". It fits one chain of ",
           "statuses on binary, categorical or ordinal items.", call. = FALSE)
  }

  # A different number of statuses at each occasion (R/lta_unequal.R): the
  # engine runs at the largest K with the smaller occasions padded. A vector
  # whose entries are all equal is the ordinary model.
  n_by_occ <- NULL; forbidden_user <- NULL
  if (length(n_statuses) > 1L) {
    Ks <- suppressWarnings(as.integer(n_statuses))
    if (anyNA(Ks) || any(Ks != n_statuses) || any(Ks < 2L))
      stop("`n_statuses` must be whole numbers of at least 2: one number, or ",
           "one per occasion.", call. = FALSE)
    if (length(unique(Ks)) == 1L) {
      n_statuses <- Ks[1L]
    } else {
      if (mi_default) measurement_invariance <- "none"
      .lta_unequal_check(Ks, list(
        measurement_invariance = measurement_invariance[1L],
        invariant_items = invariant_items,
        invariant_statuses = invariant_statuses, constraints = constraints,
        transition_invariance = transition_invariance[1L],
        n_classes = n_classes, mover_stayer = mover_stayer,
        random_intercept = random_intercept[1L],
        predictors_items = predictors_items,
        transition_effects = tau_cross_spec %||% transition_effects,
        predictors_transition = predictors_transition, group = group,
        target_status = target_status, n_steps = n_steps))
      n_by_occ <- Ks
      n_statuses <- max(Ks)
      forbidden_user <- forbidden_transitions
      forbidden_transitions <- .lta_unequal_forbidden(Ks, forbidden_transitions)
      n_initial <- if (Ks[1L] < n_statuses) Ks[1L]
      n_prior <- Ks
    }
  }

  # `correction` and `assignment` describe the three-step estimator's step 2 and
  # mean nothing to the other two, so a value given with them is a mistake
  # worth saying rather than ignoring.
  if (n_steps != 3L && (!missing(correction) || !missing(assignment)))
    stop("`correction` and `assignment` apply only with `n_steps = 3`.",
         call. = FALSE)
  # Read before match.arg() below assigns them: an outcome on the chain class
  # under `n_steps = 3` hands them to add_outcome() only when they were given.
  corr_given <- !missing(correction)
  asg_given  <- !missing(assignment)
  correction <- match.arg(correction)
  # BCH picks a row of the inverted error table by each case's assigned
  # status, so it is defined for modal assignment only; that is its default,
  # and asking for the other is refused rather than overridden.
  if (correction == "BCH" && !missing(assignment) &&
      match.arg(assignment) == "proportional" &&
      match.arg(distal_on) %in% c("last", "path"))
    stop("`correction = \"BCH\"` needs `assignment = \"modal\"`: each case's ",
         "weights are the row of the inverted classification-error table for ",
         "the status it was assigned.", call. = FALSE)
  assignment <- if (correction == "BCH") "modal" else match.arg(assignment)
  distal_on <- match.arg(distal_on)
  if (!is.null(distal_variances)) {
    if (!is.character(distal_variances) || length(distal_variances) != 1L ||
        !distal_variances %in% c("free", "equal"))
      stop('`distal_variances` must be "free" or "equal".', call. = FALSE)
    if (is.null(distal))
      stop("`distal_variances` sets the variances of a `distal` outcome; ",
           "give the outcome in `distal`.", call. = FALSE)
    if (distal_on %in% c("chain", "both") && n_steps == 1L &&
        distal_variances == "equal")
      stop(sprintf(paste0("`distal_variances = \"equal\"` is not yet available ",
                          "with `distal_on = \"%s\"` in one step. Use ",
                          "`n_steps = 3` or `2`, or `\"free\"`."), distal_on),
           call. = FALSE)
  }
  # One mean (or probability) per status path, S_1 .. S_T: the BCH step 3
  # estimates it directly from the path weights (R/lta_threestep.R). The ML
  # step 3 hangs an outcome on one occasion's emission and has no term for a
  # whole path, so "path" is BCH's alone.
  if (distal_on == "path") {
    if (is.null(distal))
      stop("`distal_on` says what a `distal` outcome depends on; give the ",
           "outcome in `distal`.", call. = FALSE)
    if (n_steps != 3L || correction != "BCH")
      stop("`distal_on = \"path\"` (one mean per status path) needs ",
           "`n_steps = 3` and `correction = \"BCH\"`.", call. = FALSE)
  }
  if (!distal_on %in% c("last", "path")) {
    if (is.null(distal))
      stop("`distal_on` says what a `distal` outcome depends on; give the ",
           "outcome in `distal`.", call. = FALSE)
    if (n_classes < 2 && !isTRUE(mover_stayer))
      stop(sprintf(paste0("`distal_on = \"%s\"` relates the outcome to the ",
                          "type of change, which needs `n_classes >= 2` or ",
                          "`mover_stayer = TRUE`."), distal_on), call. = FALSE)
    bad <- c("random_intercept"      = random_intercept != "none",
             "predictors_initial"    = !is.null(predictors_initial),
             "predictors_transition" = !is.null(predictors_transition),
             "predictors_items"      = !is.null(predictors_items),
             "group"                 = !is.null(group),
             "strata or cluster"     = !is.null(strata) || !is.null(cluster),
             "refine_from"           = !is.null(refine_from),
             "se = \"robust\"" = identical(standard_errors, "robust"))
    if (any(bad))
      stop(sprintf("`distal_on = \"%s\"` is not yet available with %s.",
                   distal_on, paste(names(bad)[bad], collapse = ", ")),
           call. = FALSE)
    # Two or three steps: the model without the outcome, then add_outcome()
    # on it (R/lta_stepwise.R), so the classes are not moved by the outcome.
    # `indicators` is pinned to the value in hand, as for the three-step's
    # step 1 below.
    if (n_steps != 1L) {
      if (NCOL(distal) > 1L)
        stop(sprintf(paste0("`distal_on = \"%s\"` with `n_steps = %d` takes ",
                            "one outcome at a time."), distal_on, n_steps),
             call. = FALSE)
      cl  <- match.call()
      env <- new.env(parent = parent.frame())
      assign(".lta_step1_indicators", indicators, envir = env)
      cl$indicators <- quote(.lta_step1_indicators)
      cl$n_steps <- 1L
      cl$distal <- NULL; cl$distal_on <- NULL; cl$distal_variances <- NULL
      cl$correction <- NULL; cl$assignment <- NULL
      fit0 <- eval(cl, env)
      y <- if (is.data.frame(distal)) distal[[1L]] else distal
      args <- list(fit0, y, distal_on = distal_on, steps = n_steps)
      if (!is.null(distal_variances))
        args$variances <- if (distal_variances == "equal") "equal" else
          "class_specific"
      if (corr_given) args$correction <- match.arg(correction)
      if (asg_given)  args$assignment <- match.arg(assignment)
      out <- do.call(add_outcome, args)
      out$step3_call <- match.call()
      return(out)
    }
  }
  if (!is.null(distal) && n_steps != 3L && distal_on %in% c("last", "path"))
    stop("`distal` applies only with `n_steps = 3`: the outcome is attached ",
         "to step 3's model of the assigned statuses.", call. = FALSE)
  if (!is.null(distal) && distal_on %in% c("last", "path") &&
      assignment != "modal")
    stop("`distal` needs `assignment = \"modal\"`. Proportional assignment ",
         "spreads each case over every status combination, so step 3's rows ",
         "are not cases and a case's outcome has no row to attach to.",
         call. = FALSE)
  if (!is.null(distal) && distal_on %in% c("last", "path") &&
      (!is.null(strata) || !is.null(cluster)))
    stop("`distal` is not yet available with `strata` or `cluster`.",
         call. = FALSE)

  # --- the three-step estimator -----------------------------------------------
  # Everything is refused up front, before step 1 spends any time: what the
  # three-step is defined for here is one chain of statuses whose measurement
  # model every case shares. A random intercept, classes above the chain and
  # groups each change that, and each is out of scope for now rather than
  # supported half-way. Item-level covariate effects do not: they live in step
  # 1 only, and step 3 reads their consequence through each case's posterior.
  # A survey design is carried through both steps under modal assignment,
  # where step 3's rows are the cases; under proportional assignment they are
  # status combinations with no case, PSU or stratum of their own, so the
  # design is refused there rather than silently half-applied.
  if (n_steps == 3L) {
    # BCH covers the initial status and the transitions, with or without
    # covariates, and a distal outcome on the last status or the whole path.
    # Item-level covariate effects and a survey design are carried by the ML
    # correction only for now.
    if (correction == "BCH") {
      bad <- c("predictors_items" = !is.null(predictors_items),
               "strata or cluster" = !is.null(strata) || !is.null(cluster))
      if (any(bad))
        stop("`correction = \"BCH\"` does not yet support ",
             paste(names(bad)[bad], collapse = ", "), ". Use ",
             "`correction = \"ML\"` for this model.", call. = FALSE)
    }
    bad <- c(
      "random_intercept"            = random_intercept != "none",
      "predictors_random_intercept" = !is.null(predictors_random_intercept),
      "n_classes > 1"               = n_classes > 1,
      "mover_stayer"                = isTRUE(mover_stayer),
      "group"                       = !is.null(group))
    if (any(bad))
      stop("`n_steps = 3` does not support ",
           paste(names(bad)[bad], collapse = ", "), ". The three-step ",
           "estimator here fits one chain of statuses on a measurement model ",
           "every case shares; use `n_steps = 1` for this model.", call. = FALSE)
    if ((!is.null(strata) || !is.null(cluster)) && assignment == "proportional")
      stop("`n_steps = 3` carries `strata` and `cluster` only with ",
           "`assignment = \"modal\"`: proportional assignment spreads each ",
           "case over every status combination, so step 3's rows are not ",
           "cases and have no cluster to belong to.", call. = FALSE)
    return(.lta_threestep(match.call(), parent.frame(), correction, assignment,
                         distal_on = distal_on))
  }

  # `latent` is the one bayes_constants name fit_lta() does not read: the
  # status and transition priors are `smoothing`'s job. Resolving it silently
  # would let a four-way prior specification lose a quarter of itself without
  # a word, so the value that will be ignored is named where it is passed.
  if (is.list(bayes_constants) && "latent" %in% names(bayes_constants))
    warning(sprintf(
      paste0("`bayes_constants$latent` is not read by fit_lta(); the prior on ",
             "the initial-status and transition probabilities is the ",
             "`smoothing` argument. Did you mean smoothing = %s?"),
      format(bayes_constants[["latent"]])), call. = FALSE)

  bayes_constants        <- .resolve_bayes_constants(bayes_constants)

  time_invariance <- measurement_invariance
  # "slopes" pools the occasions exactly as "full" does and then gives each
  # occasion its own intercept back through the design, so it is a homogeneous
  # fit everywhere except in .lta_tau_design().
  tau_homogeneous <- transition_invariance %in% c("full", "slopes")
  tau_occasion_free_intercepts <- transition_invariance == "slopes"
  tau_zeros       <- forbidden_transitions
  alpha           <- smoothing

  prep <- .prepare_longitudinal(indicators, times = times, items = items,
                                layout = layout, id = id, time = time,
                                item_names = item_names,
                                time_labels = time_labels)
  measurement <- .occasion_measurement(measurement, prep$item_names)
  if (prep$n_times < 2L)
    stop("Latent transition analysis needs at least two occasions.",
         call. = FALSE)
  if (!is.null(n_by_occ) && length(n_by_occ) != prep$n_times)
    stop(sprintf(paste0("`n_statuses` gives %d numbers of statuses, but the ",
                        "data have %d occasions: give one number, or one per ",
                        "occasion."), length(n_by_occ), prep$n_times),
         call. = FALSE)

  # The list form of `predictors_items` is read here, against the item names
  # the data just produced and before any case is dropped, into the covariate
  # design every other form already is plus the slopes it frees
  # (.lta_dif_spec(), R/lta_dif.R). From here on both forms are one design.
  dif_mode <- NULL
  if (is.list(predictors_items) && !is.data.frame(predictors_items)) {
    ds <- .lta_dif_spec(predictors_items, predictors_items_by_status,
                        prep$item_names, nrow(prep$X))
    predictors_items <- ds$Z
    dif_mode         <- ds$mode
  } else if (!is.null(predictors_items_by_status)) {
    stop("`predictors_items_by_status` needs `predictors_items` given as a ",
         "named list; the matrix form already gives every item a slope per ",
         "status.", call. = FALSE)
  }

  # --- Cases with no observed indicator at any occasion -----------------------
  # A case observed at no occasion has a flat likelihood at every wave, so its
  # posterior is the status prior and it contributes nothing to the fit, while
  # still inflating n in BIC/SABIC and lowering entropy. Deleted here, before the
  # measurement engine and every row-aligned design matrix are built, so that
  # each of them describes the analysed cases. See .empty_rows().
  empty_rows   <- .empty_rows(prep$X)
  n_input_rows <- nrow(prep$X)

  if (length(empty_rows) > 0L) {
    if (length(empty_rows) == n_input_rows)
      stop("Every case is missing on all indicators at every occasion, so ",
           "there are no data to fit.", call. = FALSE)

    # Length-checked before subsetting so a mis-specified argument still raises
    # its own error rather than being silently truncated.
    if (!is.null(weights) && length(weights) != n_input_rows)
      stop("`weights` must have one entry per case.", call. = FALSE)
    if (!is.null(strata) && length(strata) != n_input_rows)
      stop("`strata` must have one entry per case.", call. = FALSE)
    if (!is.null(cluster) && length(cluster) != n_input_rows)
      stop("`cluster` must have one entry per case.", call. = FALSE)

    keep              <- setdiff(seq_len(n_input_rows), empty_rows)
    prep$X            <- prep$X[keep, , drop = FALSE]
    prep$wave_missing <- prep$wave_missing[keep, , drop = FALSE]
    prep$any_missing  <- anyNA(prep$X)

    weights               <- .subset_cases(weights, keep)
    strata                <- .subset_cases(strata, keep)
    cluster               <- .subset_cases(cluster, keep)
    predictors_initial    <- .subset_cases(predictors_initial, keep)
    predictors_transition <- .subset_cases(predictors_transition, keep)
    predictors_items      <- .subset_cases(predictors_items, keep)
    predictors_random_intercept <- .subset_cases(predictors_random_intercept, keep)
    group                 <- .subset_cases(group, keep)
    if (distal_on != "last") distal <- .subset_cases(distal, keep)

    warning(sprintf(
      paste0("%d case%s had no observed value on any indicator at any ",
             "occasion and %s removed before estimation (n = %d analysed). ",
             "Rows: %s."),
      length(empty_rows), if (length(empty_rows) == 1L) "" else "s",
      if (length(empty_rows) == 1L) "was" else "were", length(keep),
      .abbreviate_indices(empty_rows)), call. = FALSE)
  }

  # --- Cases missing a covariate ----------------------------------------------
  # One-step only, and only under `missing_predictors = "listwise"`: a case
  # missing any covariate the model reads is dropped whole, as it would be from
  # any regression. The two-step keeps the case in step 1 and weighs it zero in
  # step 2 (below, after step 1 is fitted); the three-step does the same in
  # step 3 (.lta_threestep()).
  n_listwise_1 <- 0L
  if (n_steps == 1L) {
    n_now    <- nrow(prep$X)
    miss <- .lta_covariate_missing(list(predictors_initial,
                                        predictors_transition,
                                        predictors_items,
                                        predictors_random_intercept), n_now)
    cov_keep <- if (any(miss))
      .predictor_keep(matrix(ifelse(miss, NA_real_, 0)), missing_predictors,
                      whole_case = TRUE, noun = "covariate")
    n_listwise_1 <- if (is.null(cov_keep)) 0L else sum(!cov_keep)
    if (!is.null(cov_keep)) {
      if (!is.null(weights) && length(weights) != n_now)
        stop("`weights` must have one entry per case.", call. = FALSE)
      if (!is.null(strata) && length(strata) != n_now)
        stop("`strata` must have one entry per case.", call. = FALSE)
      if (!is.null(cluster) && length(cluster) != n_now)
        stop("`cluster` must have one entry per case.", call. = FALSE)
      keep              <- which(cov_keep)
      prep$X            <- prep$X[keep, , drop = FALSE]
      prep$wave_missing <- prep$wave_missing[keep, , drop = FALSE]
      prep$any_missing  <- anyNA(prep$X)
      weights               <- .subset_cases(weights, keep)
      strata                <- .subset_cases(strata, keep)
      cluster               <- .subset_cases(cluster, keep)
      predictors_initial    <- .subset_cases(predictors_initial, keep)
      predictors_transition <- .subset_cases(predictors_transition, keep)
      predictors_items      <- .subset_cases(predictors_items, keep)
      predictors_random_intercept <- .subset_cases(predictors_random_intercept, keep)
      group                 <- .subset_cases(group, keep)
    }
  }

  spec   <- .resolve_status_invariance(time_invariance, invariant_items,
                                      invariant_statuses, invariant_params,
                                      prep$item_names, measurement,
                                      as.integer(n_statuses),
                                      prep$n_times, constraints,
                                      prep$time_labels)
  if (!is.null(spec$fixed_cells)) {
    bad <- c(
      "n_classes > 1"    = n_classes > 1,
      "mover_stayer"     = isTRUE(mover_stayer),
      "random_intercept" = !identical(random_intercept[1L], "none"),
      "predictors_items" = !is.null(predictors_items) ||
        !is.null(predictors_items_by_status),
      "n_steps > 1"      = n_steps != 1L,
      "group"            = !is.null(group),
      "different numbers of statuses" = length(n_statuses) > 1L)
    if (any(bad))
      stop("Fixed values in `constraints` are not available yet together with ",
           paste0("`", names(bad)[bad], "`", collapse = ", "), ". A stayer ",
           "chain can be written as statuses of one chain with ",
           "`forbidden_transitions`.", call. = FALSE)
  }
  engine <- .longitudinal_measurement_spec(measurement, prep$X, prep$n_items,
                                           prep$n_times)
  prep$X <- engine$X
  # A fixed emission (the three-step's classification-error tables) estimates
  # no item probability, so an unused category has nothing to report.
  if (is.null(fixed_mm))
    .warn_empty_categories(engine$empty, prep$item_names, spec$invariant_items,
                           prep$time_labels, "occasion")

  X <- prep$X

  # Residual covariances between continuous items (R/lta_covariances.R): each
  # occasion model becomes the structured-normal emission. What the route
  # has not been graded on is refused by name.
  lta_cov <- .lta_cov_setup(residual_covariances, covariances_equal,
    measurement, prep$item_names, c(
      "random_intercept"      = !identical(random_intercept[1L], "none"),
      "residual_associations" = !is.null(residual_associations),
      "n_classes > 1"         = n_classes > 1,
      "mover_stayer"          = isTRUE(mover_stayer),
      "n_steps > 1"           = n_steps != 1L,
      "predictors_items"      = !is.null(predictors_items) ||
        !is.null(predictors_items_by_status),
      "predictors_random_intercept" = !is.null(predictors_random_intercept),
      "group"                 = !is.null(group),
      "weights"               = !is.null(weights),
      "strata or cluster"     = !is.null(strata) || !is.null(cluster),
      "constraints"           = !is.null(constraints),
      "invariant_statuses"    = !is.null(invariant_statuses),
      "invariant_params"      = !is.null(invariant_params),
      "refine_from"           = !is.null(refine_from),
      "different numbers of statuses" = length(n_statuses) > 1L))
  if (!is.null(lta_cov)) .lta_cov_check_invariance(spec, prep$n_items)

  if (!is.null(residual_associations)) {
    # The warm start: the same model without associations, by this
    # function's own search; its per-occasion posteriors multiply into one
    # over the status paths.
    Kn <- as.integer(n_statuses); Tn0 <- prep$n_times
    inv <- seq_len(prep$n_items) %in% spec$invariant_items
    warm <- function() {
      plain <- suppressWarnings(suppressMessages(fit_lta(
        X, n_statuses = Kn, times = Tn0, measurement = measurement,
        measurement_invariance = if (all(inv)) "full" else if (!any(inv))
          "none" else "partial",
        invariant_items = if (any(inv) && !all(inv)) which(inv),
        item_names = prep$item_names, time_labels = prep$time_labels,
        transition_invariance = if (tau_homogeneous) "full" else "none",
        smoothing = alpha, bayes_constants = bayes_constants,
        n_init = max(5L, ceiling(n_init / 4)), random_state = random_state,
        se = FALSE)))
      # Its exact posterior over the paths: initial x transitions x each
      # occasion's item likelihood, normalised per case.
      paths <- as.matrix(expand.grid(rep(list(seq_len(Kn)), Tn0)))
      lb <- .lta_emission_loglik(plain$mm, X)
      d0 <- plain$delta_c[[1]]; tr <- plain$tau_c[[1]]
      L <- matrix(log(pmax(d0[paths[, 1]], 1e-300)), nrow(X), nrow(paths),
                  byrow = TRUE)
      for (t in seq_len(Tn0)) {
        L <- L + lb[[t]][, paths[, t], drop = FALSE]
        if (t < Tn0)
          L <- L + matrix(log(pmax(tr[[min(t, length(tr))]][
            cbind(paths[, t], paths[, t + 1L])], 1e-300)), nrow(X),
            nrow(paths), byrow = TRUE)
      }
      exp(L - apply(L, 1L, max))
    }
    return(.lta_ca_fit(X, prep, engine, measurement, Kn,
                       spec$invariant_items, residual_associations,
                       tau_homogeneous, alpha, bayes_constants, n_init,
                       max_iter, tol, random_state, order_by_size,
                       standard_errors, empty_rows, n_input_rows,
                       match.call(), warm = warm))
  }
  n <- nrow(X)

  if (weight_type == "sampling" && .looks_like_frequencies(weights, n))
    message("These weights look like frequency counts (whole numbers summing ",
            "to ", format(sum(weights)), " across ", n, " rows). ",
            "They are being treated as sampling weights; use ",
            "weight_type = \"frequency\" if each row stands for that many cases.")

  wt    <- .resolve_weights(weights, n, weight_type)
  w     <- wt$weights
  n_eff <- wt$n_eff

  if (!is.null(strata) && length(strata) != n)
    stop("`strata` must have one entry per case.", call. = FALSE)
  if (!is.null(cluster) && length(cluster) != n)
    stop("`cluster` must have one entry per case.", call. = FALSE)
  has_design <- !is.null(strata) || !is.null(cluster)

  K  <- as.integer(n_statuses)
  Tn <- prep$n_times

  # --- latent classes above the chain -----------------------------------------
  # `mover_stayer` is a restriction of the mixture, not a model of its own, so
  # it implies at least two classes and simply pins the last one's transitions.
  if (isTRUE(mover_stayer) && n_classes < 2) n_classes <- 2
  C <- as.integer(n_classes)
  if (is.na(C) || C < 1L)
    stop("`n_classes` must be a positive whole number.", call. = FALSE)
  # The tie is ACROSS classes, so with one class there is nothing to tie and
  # the fit is the untied one. Said aloud, because a user who set it would
  # otherwise report a restriction that was never imposed.
  if (isTRUE(tie_initial_status) && C == 1L)
    warning("`tie_initial_status` has no effect with a single latent class; ",
            "it ties the initial status across classes, such as those of ",
            "`mover_stayer = TRUE`. The fit is unrestricted.", call. = FALSE)

  # --- what the fixed-emission model accepts ----------------------------------
  # The same treatment `.transition_free` gets below, and for the same reason,
  # but earlier: these refusals are about the flag itself, so they have to be
  # reached before the ordinary combination checks that some of them would trip
  # on anyway. `predictors_initial` and `predictors_transition` are deliberately
  # ABSENT from the list -- a regression on the structural block is what step 3
  # exists to fit. Everything in it either has no meaning once the measurement
  # model is a known constant (a random intercept on a single assigned-status
  # indicator, DIF on it) or lies outside what the three-step is defined for (a second latent variable
  # above the chain, groups), which fit_lta() refuses for `n_steps = 3` before
  # this is reached. The list is the backstop for an internal caller.
  #
  # One combination is open on purpose: latent classes above a chain with no
  # transition structure. That is the higher-order model's step 3
  # (fit_higher_order(n_steps = 3)): each dimension's assigned type is an
  # indicator with its error table fixed, and the profiles are the classes.
  # A Markov chain under classes has no three-step defined here, so classes
  # are refused unless the chain is transition-free. `refine_from` is open
  # too, because the profiles are numbered by size through it; the start it
  # builds gets the fixed emission written back over the donor's below.
  if (!is.null(fixed_mm)) {
    bad <- c(
      "predictors_random_intercept" = !is.null(predictors_random_intercept),
      "predictors_items"            = !is.null(predictors_items),
      "random_intercept"            = random_intercept != "none",
      "group"                       = !is.null(group),
      "n_classes > 1"               = C > 1L && !tau_independent,
      "mover_stayer"                = isTRUE(mover_stayer))
    if (any(bad))
      stop("The fixed-emission model does not accept ",
           paste(names(bad)[bad], collapse = ", "), ".", call. = FALSE)

    # Every check below is on the shape of a constant this fit will never move,
    # so a mistake in it cannot surface as a failure to converge. It surfaces as
    # a plausible fit at the wrong number, which is why these are errors.
    if (!is.list(fixed_mm) || length(fixed_mm) != Tn)
      stop(sprintf(paste0(
        "`.fixed_emission` must be a list of %d matrices, one per occasion; ",
        "got %d."), Tn, length(fixed_mm)), call. = FALSE)
    ok <- vapply(fixed_mm, function(m)
      is.matrix(m) && nrow(m) == K && ncol(m) == K && all(is.finite(m)) &&
        all(m >= 0) && max(abs(rowSums(m) - 1)) < 1e-8, logical(1))
    if (!all(ok))
      stop(sprintf(paste0(
        "Each entry of `.fixed_emission` must be a %d x %d matrix of ",
        "probabilities whose ROWS sum to 1 (rows the true status, columns the ",
        "assigned one). Occasion%s %s do not."), K, K,
        if (sum(!ok) == 1L) "" else "s", paste(which(!ok), collapse = ", ")),
        call. = FALSE)
  }
  if (C > 1L && Tn < 3L)
    stop("A mixture latent Markov model needs at least three occasions to be ",
         "identified (Vermunt, Mover-Stayer Models); with two, the classes ",
         "cannot be told apart from the transitions themselves.", call. = FALSE)

  # --- covariate and grouping design matrices ---------------------------------
  Z_delta <- .lta_design(predictors_initial,    n, "predictors_initial")
  Z_tau   <- .lta_design(predictors_transition, n, "predictors_transition")
  group_info <- NULL
  if (!is.null(group)) {
    group_info <- .lta_group_design(group, n)
    gd <- group_info$design
    if (group_effects %in% c("both", "initial"))
      Z_delta <- if (is.null(Z_delta)) cbind(Intercept = 1, gd) else
        cbind(Z_delta, gd)
    if (group_effects %in% c("both", "transitions")) {
      Z_tau <- if (is.null(Z_tau)) cbind(Intercept = 1, gd) else cbind(Z_tau, gd)
      # A multiple-group model gives every group its own transition matrix, so
      # the group must enter every transition row separately rather than as one
      # shared shift (Collins & Lanza, sec. 8.3 and the equivalence in 8.14).
      if (!is.null(tau_cross_spec))
        stop("A per-covariate `transition_effects` cannot be combined with a ",
             "`group` acting on the transitions, which already gives every ",
             "origin its own regression. Enter the group in ",
             "`predictors_transition` and name it \"by_origin\" instead.",
             call. = FALSE)
      transition_effects <- "by_origin"
    }
  }
  tau_cross <- .lta_tau_cross(tau_cross_spec, Z_tau)
  # Status `target_status` against the rest (.lta_target_fixed(),
  # R/lta_covariates.R). Every refusal is a shape this has not been built or
  # graded for, said at the argument.
  if (!is.null(target_status)) {
    if (!is.numeric(target_status) || length(target_status) != 1L ||
        is.na(target_status) || target_status != round(target_status) ||
        target_status < 1 || target_status > K)
      stop(sprintf("`target_status` must be one status number between 1 and %d.",
                   K), call. = FALSE)
    if (is.null(predictors_initial) && is.null(predictors_transition))
      stop("`target_status` says which status the predictors act on; name ",
           "`predictors_initial` or `predictors_transition` too.", call. = FALSE)
    bad <- c(
      "group"                      = !is.null(group),
      "n_classes > 1"              = C > 1L || isTRUE(mover_stayer),
      "random_intercept"           = random_intercept != "none",
      "a named transition_effects" = !is.null(tau_cross),
      "n_steps = 2 or 3"           = n_steps != 1L,
      "forbidden_transitions"      = !is.null(forbidden_transitions),
      "predictors_items"           = !is.null(predictors_items) ||
                                     !is.null(predictors_items_by_status),
      "transition_invariance = \"slopes\"" = isTRUE(tau_occasion_free_intercepts))
    if (any(bad) || !is.null(n_initial) || tau_independent || !is.null(fixed_mm))
      stop("`target_status` is not available yet with ",
           paste(c(names(bad)[bad], if (!any(bad)) "this model"),
                 collapse = ", "), ".", call. = FALSE)
    if (K == 2L) {
      message("With two statuses, status ", target_status, " vs the rest is ",
              "the ordinary logit, so `target_status` changes nothing.")
      target_status <- NULL
    } else target_status <- as.integer(target_status)
  }
  # A destination forbidden from every origin is a category the transition
  # regression simply does not have (.lta_tau_keep()); any other forbidden
  # cell would need one probability held at exactly zero, which a logistic
  # regression cannot do.
  tau_keep <- NULL
  if (!is.null(Z_tau) && !is.null(n_by_occ)) {
    # A different number of statuses at each occasion: each pair's
    # regression is over the later occasion's statuses (R/lta_unequal.R).
    if (!is.null(forbidden_user))
      stop("`forbidden_transitions` with a different number of statuses at ",
           "each occasion and covariates on the transitions is not available ",
           "yet.", call. = FALSE)
    tau_keep <- lapply(seq_len(Tn - 1L), function(i) seq_len(n_by_occ[i + 1L]))
  } else if (!is.null(Z_tau) && !is.null(forbidden_transitions)) {
    ok <- .lta_tau_allowed_1(forbidden_transitions, K, Tn)
    # Rows out of a status no case starts in (`.initial_statuses`) are never
    # read, so their pattern does not matter.
    rows <- seq_len(if (is.null(n_initial)) K else n_initial)
    ok <- lapply(ok, function(a) a[rows, , drop = FALSE])
    cols <- colSums(ok[[1L]]) > 0L
    whole <- all(vapply(ok, function(a) all(a == rep(cols, each = length(rows))),
                        TRUE))
    if (!whole)
      stop("`forbidden_transitions` can be combined with covariates on the ",
           "transitions only when it rules out whole destinations (every move ",
           "into a status): a logistic regression has no way to hold a single ",
           "probability at exactly zero. Model those transitions with ",
           "covariates, or forbid moves, but not both.", call. = FALSE)
    tau_keep <- which(cols)
  }
  if (C > 1L && (!is.null(Z_delta) || !is.null(Z_tau)))
    stop("Covariates on the initial status or the transitions are not yet ",
         "available for a mixture latent Markov model (`n_classes` > 1 or ",
         "`mover_stayer = TRUE`). Fit the mixture without them, or use one ",
         "class.", call. = FALSE)
  if (tau_occasion_free_intercepts) {
    if (is.null(Z_tau))
      stop("`transition_invariance = \"slopes\"` shares the transition slopes ",
           "across occasions while leaving each occasion its own intercepts, ",
           "which is a restriction on a transition regression. Without ",
           "`predictors_transition` (or a `group` acting on the transitions) ",
           "there are no slopes to share; use \"full\" or \"none\".",
           call. = FALSE)
    if (identical(transition_effects, "by_origin"))
      stop("`transition_invariance = \"slopes\"` needs ",
           "`transition_effects = \"common\"`. Under \"by_origin\" every origin ",
           "status already has its own regression, so sharing slopes across ",
           "occasions restricts a different set of coefficients; specify the ",
           "model you want rather than letting it be guessed.", call. = FALSE)
  }

  if (random_intercept != "none") {
    if (measurement_invariance != "full")
      stop("A random intercept needs `measurement_invariance = \"full\"`: a ",
           "time-varying item intercept under a time-constant loading is not a ",
           "random-intercept model (Muthen & Asparouhov 2022, sec. 3.1).",
           call. = FALSE)
    if (!measurement %in% c("binary", "bernoulli", "ordinal"))
      stop("`random_intercept` currently supports binary or ordinal ",
           "indicators only.", call. = FALSE)
  }

  # --- direct covariate effects on the indicators -----------------------------
  # Every refusal here is a model shape the estimator does not cover, stated at
  # the argument rather than discovered inside an E-step. The ordinal one is
  # not a limitation of the covariate: a proportional-odds slope only means
  # something in the cumulative-logit parameterisation, and that is the ordinal
  # family's own.
  if (!is.null(predictors_items)) {
    if (!measurement %in% c("ordinal"))
      stop("`predictors_items` requires `measurement = \"ordinal\"`: a direct ",
           "covariate effect on an item is a proportional-odds slope, which ",
           "only exists in the cumulative-logit parameterisation. Binary ",
           "indicators can be passed as two-category ordinal data (coded 1 ",
           "and 2) to get the same model.", call. = FALSE)
    if (measurement_invariance != "full")
      stop("`predictors_items` requires `measurement_invariance = \"full\"`. ",
           "The covariate slopes are shared across occasions, which is a ",
           "restriction on a measurement model that is itself held equal ",
           "across them; with the occasions free there is nothing shared to ",
           "restrict.", call. = FALSE)
    if (n_classes > 1 || isTRUE(mover_stayer))
      stop("`predictors_items` is not yet available for a mixture latent ",
           "Markov model (`n_classes` > 1 or `mover_stayer = TRUE`). Fit the ",
           "mixture without it, or use one class.", call. = FALSE)
    if (random_intercept == "binary")
      stop("`predictors_items` is not available for a binary random ",
           "intercept, whose nodes are estimated latent classes rather than ",
           "points on a scale. Use `random_intercept = \"continuous\"` or ",
           "\"none\".", call. = FALSE)
  }

  if (random_intercept == "continuous") {
    n_quadrature <- as.integer(n_quadrature)
    # Q = 1 is not a corner case to reject: it is the node loop's own
    # structural test (a single node at 0 with mass 1 must reduce RI-LTA
    # exactly to regular LTA -- roadmap ### 14.10.3, ### 14.10.8 test 4).
    if (length(n_quadrature) != 1L || is.na(n_quadrature) || n_quadrature < 1L)
      stop("`n_quadrature` must be a single whole number of at least 1.",
           call. = FALSE)
  } else if (random_intercept == "binary") {
    n_ri <- as.integer(n_ri)
    if (length(n_ri) != 1L || is.na(n_ri) || n_ri < 2L)
      stop("`n_ri` must be a single whole number of at least 2.", call. = FALSE)
  }

  # --- covariates on the random intercept itself ------------------------------
  Z_ri <- .lta_ri_design(predictors_random_intercept, n,
                         "predictors_random_intercept")
  if (!is.null(Z_ri)) {
    if (random_intercept != "continuous")
      stop("`predictors_random_intercept` requires ",
           "`random_intercept = \"continuous\"`.", call. = FALSE)
    if (C > 1L || isTRUE(mover_stayer))
      stop("Covariates on the random intercept are not yet available for a ",
           "mixture latent Markov model (`n_classes` > 1 or ",
           "`mover_stayer = TRUE`). Fit the mixture without them, or use one ",
           "class.", call. = FALSE)
  }

  allowed <- .lta_tau_allowed(tau_zeros, K, Tn, C, mover_stayer)
  delta_keep <- NULL
  if (!is.null(n_initial)) {
    n_initial <- as.integer(n_initial)
    bad <- c(
      "random_intercept"            = random_intercept != "none",
      "n_classes > 1"               = C > 1L,
      "mover_stayer"                = isTRUE(mover_stayer),
      "group"                       = !is.null(group),
      "transition_effects = \"by_origin\"" =
        identical(transition_effects, "by_origin") && !is.null(Z_tau))
    if (any(bad) || n_initial < 2L || n_initial >= K)
      stop("A status no case starts in is not available with ",
           paste(c(names(bad)[bad], if (!any(bad)) "this many statuses"),
                 collapse = ", "), ".", call. = FALSE)
    delta_keep <- seq_len(n_initial)
  }
  # The transition-free model exists for one caller and is graded in one
  # configuration. Every combination below either has no meaning once the
  # transition rows are tied together (`forbidden_transitions`,
  # `transition_invariance`) or lies outside what the three-step is defined for
  # (a second latent variable above the chain, a random intercept, groups).
  # Covariates are accepted for one caller, a step 1 with `predictors_items`:
  # the status at each occasion is then regressed on the DIF covariates, which
  # .lta_tau_design() makes origin-free, so the occasions stay independent
  # given the covariates (.lta_threestep_step12()).
  # Refusing is what keeps an unsupported combination from becoming an
  # accepted one.
  # One forbidden pattern is accepted: a destination closed from every origin,
  # which in a model with no origin dependence is a status held at zero
  # prevalence -- the padded `cs` class of a joint model's step 1
  # (fit_joint_classes(n_steps = 2)). The M-step reads the first row's mask.
  if (tau_independent) {
    # Rows out of a status no case starts in are never read.
    rows <- delta_keep %||% seq_len(K)
    whole_cols <- is.null(tau_zeros) || all(vapply(allowed[[1L]], function(m)
      all(apply(m[rows, , drop = FALSE], 2L, function(col)
        all(col) || !any(col))), logical(1)))
    bad <- c(
      "predictors_random_intercept" = !is.null(Z_ri),
      "random_intercept"            = random_intercept != "none",
      "group"                       = !is.null(group),
      "mover_stayer"                = isTRUE(mover_stayer),
      "forbidden_transitions"       = !whole_cols,
      "tie_initial_status"          = isTRUE(tie_initial_status))
    if (any(bad))
      stop("The transition-free measurement model does not accept ",
           paste(names(bad)[bad], collapse = ", "), ".", call. = FALSE)
  }


  state <- list(
    n_statuses      = K,
    n_classes       = C,
    mover_stayer    = isTRUE(mover_stayer),
    n_items         = prep$n_items,
    n_times         = Tn,
    class_weights   = rep(1 / C, C),
    delta_c         = rep(list(rep(1 / K, K)), C),
    tau_c           = rep(list(rep(list(matrix(1 / K, K, K)), Tn - 1L)), C),
    tau_allowed_c   = allowed,
    tau_keep        = tau_keep,
    delta_keep      = delta_keep,
    delta_allowed   = if (!is.null(delta_keep)) seq_len(K) %in% delta_keep,
    tau_homogeneous = isTRUE(tau_homogeneous),
    tau_independent = isTRUE(tau_independent),
    tau_occasion_free_intercepts = isTRUE(tau_occasion_free_intercepts),
    tie_initial_status = isTRUE(tie_initial_status),
    weights_vec     = w,
    weight_type       = weight_type,
    n_eff             = n_eff,
    strata            = if (is.null(strata))  rep(1L, n) else strata,
    cluster           = if (is.null(cluster)) seq_len(n) else cluster,
    has_survey_design = has_design,
    Z_delta         = Z_delta,
    Z_tau           = Z_tau,
    Z_ri            = Z_ri,
    ri_beta         = NULL,
    transition_effects = transition_effects,
    target_status   = target_status,
    tau_cross       = tau_cross,
    group_info      = group_info,
    group_effects   = if (is.null(group)) NULL else group_effects,
    bayes_constants = bayes_constants,
    mm              = .with_status_groups(
                        time_blocks_model(K, prep$n_items, Tn,
                                          sub_model       = if (is.null(lta_cov))
                                            engine$sub_model else "structured_normal",
                                          invariant_items = spec$invariant_items,
                                          max_val         = engine$max_val,
                                          cats            = engine$cats,
                                          sub_extra       = lta_cov$args),
                        spec$status_groups, spec$fixed_cells),
    ri              = .lta_ri_init(random_intercept, n_quadrature, n_ri),
    dif             = if (is.null(predictors_items)) NULL else
      .lta_dif_init(predictors_items, n, K, prep$n_items, "predictors_items",
                    mode = dif_mode)
  )
  # The padding the prior leaves out: statuses past `prior_statuses[t]` at
  # occasion t, and an item column no case answers at that occasion (the
  # shorter item list's padding). The M-step reads the count off `mm`.
  if (!is.null(n_prior)) {
    state$prior_statuses    <- as.integer(n_prior)
    state$mm$prior_statuses <- state$prior_statuses
    state$prior_observed    <- matrix(vapply(seq_len(Tn), function(tt)
      colSums(!is.na(prep$X[, .time_block_cols(tt, prep$n_items),
                            drop = FALSE])) > 0L, logical(prep$n_items)),
      nrow = Tn, byrow = TRUE)
    state$mm$prior_observed <- state$prior_observed
  }
  if (!is.null(n_by_occ)) {
    .lta_unequal_check_ties(n_by_occ, spec$status_groups, spec$invariant_items)
    state$n_statuses_by_occasion <- n_by_occ
    state$tau_origins <- n_by_occ[-Tn]
  }

  # A DIF slope only means something in the cumulative-logit parameterisation,
  # and in this package that parameterisation lives only on the random-
  # intercept path -- the plain ordinal emission is a ragged multinoulli fitted
  # by closed-form counts. Rather than write a second cumulative-logit path,
  # a DIF fit with no random intercept rides the RI machinery with a DEGENERATE
  # factor: one node at z = 0 carrying all the mass, which is already a
  # documented, tested exact reduction to regular LTA (R/quadrature.R). The
  # loading is fixed at zero and flagged as such, so `.lta_ri_loading_free()`
  # keeps it out of the parameter count, the standard errors, the sign
  # normalisation, the random draw and the staged search -- that flag is the
  # difference between a 76-parameter fit and a 79-parameter one.
  if (!is.null(state$dif) && is.null(state$ri))
    state$ri <- list(kind = "continuous", Dnode = matrix(0, 1L, 1L), mass = 1,
                     A = NULL, L = NULL, loading_free = FALSE)

  # The measurement M-steps read their prior strengths off the emission. LTA has
  # its own EM driver, so the constants are pushed down here rather than by
  # fit_mixture_internal(). `smoothing` continues to govern the status and
  # transition probabilities and is passed separately as `alpha`; a continuous
  # indicator's variance prior comes from `bayes_constants$variances`, which is
  # why the two are not the same knob.
  state$mm <- .attach_bayes_constants(state$mm, bayes_constants)
  if (!is.null(lta_cov)) state$mm <- .lta_cov_prior_fill(state$mm, X, w)

  # A mixture over chains converges much more slowly than a single chain, and
  # the shared stopping rule is a *relative* one, so on a log-likelihood of
  # -15000 it fires at a change of 1.5e-4 and leaves the fit mid-climb: on the
  # five-wave satisfaction panel that costs 0.009 of log-likelihood and 400 of
  # the 800 iterations the model actually needs. The default is tightened for
  # the mixture rather than for everything, and only when the user has not asked
  # for a particular tolerance - the same reasoning that gave the growth
  # emissions their own `em_max_iter` instead of raising the package default.
  #
  # Running *every* restart to that tolerance is what it cannot afford: on
  # one LTA benchmark that is 20 restarts x 5000 iterations, and most of them
  # are climbing a hill they will lose anyway. The search is therefore staged, as the growth
  # mixture models' `em_stage1` stages theirs - a short first pass ranks the
  # restarts, and only the survivors are run on to convergence, resuming from
  # where they stopped. Three survivors rather than one because a short first
  # pass is a noisy ranking: the winning basin can be the slow one.
  # `refine_from` continues a fit that has already searched: it seeds one run
  # from that model's own converged parameters and runs on under this call's
  # stopping rule. It is not `fit_mixture(start_from = )`, which *replaces* a
  # search that has not happened; here the pool ran already and this is its
  # winner, so nothing is being skipped. See the argument's documentation.
  # --- the two-step estimator ------------------------------------------------
  # `n_steps = 2` fits the measurement block on its own first, then holds it
  # there while the initial-status and transition regressions are maximised on
  # the full likelihood (Bakk & Kuha, 2018; Bartolucci, Montanari & Pandolfi,
  # 2015, for the longitudinal case). Step 1 is this same call with the
  # structural predictors dropped, so it takes the identical model, data,
  # restart budget and seed -- one recursive call rather than a second copy of
  # the argument handling, which would drift. Step 2 is the run this frame goes
  # on to make: it seeds from step 1 through the ordinary `refine_from` path,
  # runs no restarts of its own (there is nothing left to search: the
  # measurement block is fixed and the regressions are fitted from it), and
  # carries `frozen` into .lta_em(), which skips the measurement M-step and
  # nothing else. Every E-step is still on the joint model, which is what makes
  # this the two-step and not an uncorrected assignment step.
  # The Newton-type finish (R/qn_finish.R) follows the caller's `refine`, read
  # here because the two-step turns `refine` off below for the polish alone:
  # its step 2 is still taken to the maximum over the structural blocks.
  finish_on <- isTRUE(refine)
  twostep_keep <- NULL
  twostep_mm <- NULL
  twostep_counts <- NULL
  # `.twostep_independent` is the joint model's step 1 (fit_joint_classes()):
  # the measurement is fitted with the occasions independent, which is the two
  # separate LCAs, and step 2 then estimates the association itself, so a
  # model with no covariates still has a structural block to fit. Internal,
  # on `...` for the same reason `.transition_free` is.
  twostep_indep <- isTRUE(list(...)[[".twostep_independent"]])
  if (n_steps == 2L) {
    if (!twostep_indep &&
        is.null(predictors_initial) && is.null(predictors_transition) &&
        is.null(predictors_random_intercept))
      stop("`n_steps = 2` holds the measurement model fixed and fits the ",
           "structural model on top of it, so it needs a structural model: ",
           "give `predictors_initial`, `predictors_transition` or ",
           "`predictors_random_intercept`.", call. = FALSE)
    if (!is.null(refine_from))
      stop("`n_steps = 2` fits its own step 1 and starts step 2 from it, so ",
           "`refine_from` has nothing to hand over. Drop one of them.",
           call. = FALSE)

    # `match.call()` names every argument, so dropping one is an assignment.
    # The arguments stay as the *expressions* the caller wrote, which is what
    # makes step 1 see the same weights, strata and groups this frame saw:
    # several of them are rewritten in place further up when empty rows are
    # removed, and step 1 has to do its own removal on the originals rather
    # than inherit half-filtered ones. `indicators` is the exception and is
    # pinned to the value already in hand, because it is the data: an
    # expression that draws or simulates would otherwise hand step 1 a
    # different sample from step 2, silently.
    cl  <- match.call()
    env <- new.env(parent = parent.frame())
    assign(".lta_step1_indicators", indicators, envir = env)
    cl$indicators <- quote(.lta_step1_indicators)
    cl$n_steps <- 1L
    # Step 1 keeps every case: a case missing a structural covariate is still
    # evidence about the items. Only `predictors_items` reaches step 1, and it
    # is completed there as before.
    cl$missing_predictors <- "mean"
    cl$predictors_initial <- NULL
    cl$predictors_transition <- NULL
    cl$predictors_random_intercept <- NULL
    # A per-covariate `transition_effects` names covariates step 1 no longer
    # has.
    cl$transition_effects <- NULL
    if (twostep_indep) {
      cl$.twostep_independent <- NULL
      cl$.transition_free     <- TRUE
      # One chain: step 1 is the occasions' separate LCAs. The higher-order
      # model (fit_higher_order()) puts its profiles above the chain, and
      # they are step 2's to estimate; the joint model has one class anyway.
      cl$n_classes            <- 1L
      # Step 1's own variance is computed where it is used
      # (.lta_twostep_vcov()), on the reduced vector.
      cl$standard_errors      <- NULL
      cl$se                   <- FALSE
    }
    # With item slopes, the status at every occasion is also regressed on the
    # same covariates, as in the three-step's step 1 (R/lta_threestep.R) and
    # for the same reason: otherwise the slope carries the whole association
    # between the covariate and the status. On the joint path the regression
    # is origin-free (.lta_tau_design()); otherwise it sits beside the
    # transitions, with one slope shared across origins.
    # The caller's own value, as step 1 sees it, not this frame's: cases may
    # have been dropped above.
    pi_items <- eval(cl$predictors_items, env)
    if (!is.null(pi_items)) {
      Zi <- if (is.list(pi_items) && !is.data.frame(pi_items))
        .lta_dif_spec(pi_items, NULL, names(pi_items), NROW(pi_items[[1L]]))$Z
      else pi_items
      assign(".lta_step1_status_covariates", Zi, envir = env)
      cl$predictors_initial    <- quote(.lta_step1_status_covariates)
      cl$predictors_transition <- quote(.lta_step1_status_covariates)
    }
    # The joint model can hand step 1 over finished (`.twostep_step1`, a
    # previous fit's), or as the solution of its two separate LCAs
    # (`.twostep_writer`), which step 1 continues from in one run instead of
    # searching. Either way step 1 is still a fit of this frame's step-1
    # model on this frame's data; fit_joint_classes() checks the data.
    step1 <- list(...)[[".twostep_step1"]]
    writer <- list(...)[[".twostep_writer"]]
    cl$.twostep_step1 <- NULL
    cl$.twostep_writer <- NULL
    if (!is.null(writer)) {
      cl$.start_writer <- writer
      cl$n_init <- 1L
    }
    if (is.null(step1)) step1 <- eval(cl, env)

    # A case missing a covariate step 2 reads weighs zero in step 2, so it
    # shapes the measurement model and nothing else, and keeps its step-1
    # posterior (below, once the fit is back on the full sample). Its design
    # row holds .lta_design()'s completed value, which a zero weight never
    # reads.
    miss2 <- .lta_covariate_missing(list(predictors_initial,
                                         predictors_transition,
                                         predictors_random_intercept), n)
    twostep_keep <- if (any(miss2))
      .predictor_keep(matrix(ifelse(miss2, NA_real_, 0)), missing_predictors,
                      what = "transition model", noun = "covariate")
    # For the printed "Step 2 n" line (R/case_counts.R).
    twostep_counts <- .lta_step_counts(n, miss2, twostep_keep,
                                       missing_predictors, step = 2L)
    if (!is.null(twostep_keep)) {
      w <- w * twostep_keep
      state$weights_vec <- w
      state$n_eff <- if (identical(weight_type, "frequency")) sum(w) else
        sum(twostep_keep)
    }

    if (twostep_indep && C > 1L) {
      # The higher-order model's step 2 is the profiles, a latent class
      # search of its own: every random start carries step 1's measurement
      # model, held there by `frozen`, and keeps its draw of the rest.
      twostep_mm <- step1$mm
    } else {
      refine_from    <- step1
      n_init         <- 1L
      n_init_default <- TRUE
    }
    refine         <- FALSE
    state$frozen   <- "mm"
  }

  # --- the fixed-emission model ------------------------------------------------
  # Step 3 of the three-step estimator. The emission is written in here, before
  # the response-pattern collapse and before any start is drawn, and held there
  # by the same `frozen` flag the two-step uses: the M-step leaves an `mm` named
  # in `frozen` exactly as it found it (R/lta_core.R) and nothing else changes.
  # Every restart therefore searches the structural block alone, which is the
  # only block step 3 estimates.
  #
  # `mm_fixed` is a SECOND flag and not a reading of `frozen`, because the two
  # say different things. `frozen` is a working instruction to the M-step and is
  # cleared off the returned fit; `mm_fixed` is a property of the model that has
  # to survive onto it, since it is what tells the parameter count that these
  # numbers were never estimated.
  if (!is.null(fixed_mm)) {
    for (t in seq_len(Tn))
      state$mm$models[[t]]$parameters$pis <- fixed_mm[[t]]
    state$frozen   <- "mm"
    state$mm_fixed <- TRUE
    # The outcome joins the data as trailing columns and the emission as
    # `mm$distal` (R/lta_distal.R). Step 3's indicator is one assigned status
    # per occasion, so the last one is column `Tn`.
    if (!is.null(distal_d)) {
      if (nrow(distal_d$Y) != n)
        stop("The distal outcome does not line up with step 3's rows.",
             call. = FALSE)
      X <- cbind(X, distal_d$Y)
      state$mm$distal <- .lta_distal_init(distal_d, X[, Tn], w, K)
    }
  }

  # An outcome on the chain class (`distal_on`, R/lta_distal.R): trailing
  # columns of the data, as the three-step's outcome, with one row of
  # parameters per class or per (class, last status).
  if (distal_on != "last") {
    dd <- .lta_distal_prepare(distal, nrow(X))
    X  <- cbind(X, dd$Y)
    state$mm$distal <- .lta_distal_init_chain(
      dd, w, if (distal_on == "chain") C else C * K, distal_on)
  }

  if (!is.null(refine_from)) {
    if (!inherits(refine_from, "lta_model"))
      stop("`refine_from` must be a model fitted by fit_lta().", call. = FALSE)
    if (!identical(as.integer(refine_from$n_statuses), as.integer(K)))
      stop(sprintf(paste0(
        "`refine_from` has %d statuses and this fit asks for %d. The donor ",
        "must be the same model."), refine_from$n_statuses, K), call. = FALSE)
    if (!identical(refine_from$n_statuses_by_occasion, n_by_occ))
      stop("`refine_from` has a different number of statuses at some occasion ",
           "than this fit asks for. The donor must be the same model.",
           call. = FALSE)
    if (!identical(as.integer(refine_from$n_times), as.integer(Tn)))
      stop(sprintf(paste0(
        "`refine_from` has %d occasions and this fit asks for %d. The donor ",
        "must be the same model."), refine_from$n_times, Tn), call. = FALSE)
    if (!identical(as.integer(refine_from$n_classes), as.integer(C)))
      stop(sprintf(paste0(
        "`refine_from` has %d latent classes and this fit asks for %d. The ",
        "donor must be the same model."), refine_from$n_classes, C),
        call. = FALSE)
    if (!n_init_default)
      stop("`refine_from` continues that solution alone and runs no random ",
           "restarts, so `n_init` has nothing to size. Drop it.",
           call. = FALSE)
  }

  # Every restart below runs on `X_fit`, which is the response-pattern table
  # where the fit is eligible for one and `X` itself where it is not. The
  # search state carries the matching weights; both are put back on the full
  # sample once a winner has been chosen, before anything per-case is read off
  # it. See .lta_collapse().
  coll   <- .lta_collapse(state, X)
  X_fit  <- if (is.null(coll)) X else coll$X
  if (!is.null(coll)) state$weights_vec <- coll$w

  # A random intercept mixes over `Q` nodes each iteration and converges as
  # slowly as a mixture over chains does, so it takes the same tightened
  # defaults - and, for the same reason, the same staging. It has one chain, so
  # the `C > 1` test alone left it running every one of its (at least fifty)
  # restarts to `tol = 1e-11`: the tightening without the staging that was
  # written to pay for it. Nothing else about a single-chain fit changes here;
  # plain LTA keeps the unstaged search every locked benchmark figure was
  # measured on.
  # The predicate, not `!is.null(state$ri)`: the degenerate one-node factor a
  # `predictors_items` fit borrows integrates over nothing and converges at
  # plain-LTA speed, so it must keep plain LTA's unstaged search and its
  # untightened defaults rather than inheriting an RI fit's.
  staged <- C > 1L || (!is.null(state$ri) && .lta_ri_loading_free(state))
  # A freely loading random intercept on binary items is taken to the maximum
  # by the Newton-type finish instead (R/qn_finish.R), so its survivors stop
  # EM at the ordinary rule and skip the L-BFGS polish: from the same states
  # the finish lands where the 1e-11 run lands, never below it, in a fraction
  # of the time (RECORDS.md, "BHHH finish for RI-LTA"). Only the default
  # moves; an explicit `tol` is still respected.
  ri_finish <- finish_on && !is.null(state$ri) && .lta_ri_loading_free(state) &&
    .qn_lta_ri_finished(state)
  if (staged) {
    if (missing(tol))      tol      <- if (ri_finish) 1e-8 else 1e-11
    if (missing(max_iter)) max_iter <- 5000
  }
  if (!is.null(state$ri) && .lta_ri_loading_free(state) && n_init_default)
    n_init <- max(n_init, 50L)
  # Staging ranks a pool of restarts against each other. There is no pool to
  # rank when the start is handed over, so a refine goes straight to the full
  # stopping rule. The tightened `tol`/`max_iter` defaults just above still
  # apply: they are about how slowly a chain mixture converges, not about how
  # the search is organised.
  if (!is.null(refine_from) || !is.null(start_writer)) staged <- FALSE
  # A tenth of the pool, rounded up, is a common staged-search convention.
  # The floor of 3 means every fit at
  # `n_init <= 30` promotes exactly as many survivors as before (bit-for-bit
  # unchanged); only `n_init >= 40` moves, and only upward, because taking
  # more of the top-ranked candidates can never lower the winner's score.
  # Deliberately NOT a function of `n_cores`: workers never draw random
  # numbers, and a survivor count that did would make a fit's reported number
  # depend on the hardware it ran on. Override with
  # `options(mixtureEM.lta_survivors = <n>)`.
  n_survivors <- if (staged) {
    min(n_init, max(3L, getOption("mixtureEM.lta_survivors",
                                   ceiling(0.10 * n_init))))
  } else 0L

  # The ranking pass integrates on a coarser grid than the fit reports on.
  # .lta_ri_e_step() runs one whole forward-backward pass per node, so an
  # iteration at `n_quadrature = 20` costs twenty times a plain LTA iteration -
  # and the number of nodes is an accuracy setting for one integral, not part
  # of the model. Ranking only has to identify the right basin, which five
  # nodes do; the survivors are promoted back to the full grid below and run to
  # `tol` there, so the reported fit integrates on exactly the grid the user
  # asked for. Continuous only: the binary variant's nodes are estimated
  # classes and `n_ri` IS part of the model.
  #
  # Drawing the starts from the coarse state takes the same random numbers the
  # full grid would: .lta_random_start() sizes `L` by `ncol(Dnode)`, which is 1
  # for a continuous random intercept at every `Q`.
  # ON by default at 5 nodes. When it was first measured, ranking on five
  # nodes halved the search but appeared to cost 0.62 of log-likelihood - but
  # that measurement was taken while the search was landing in the wrong
  # basin entirely, for reasons since fixed in how the restart pool is built.
  # Re-measured against the fixed search on the LTA-FAQ benchmark (continuous,
  # n_init = 50, random_state = 7): ll -14442.0171 against the no-ladder
  # -14442.0171 (gap -0.00001), 3/3 restarts replicating, in 391.8s against
  # 510-590s - no measurable accuracy cost for 25-30% less wall time, so the
  # option now defaults on. Still an option, not a hard-coded 5, so a user
  # who hits a fixture where 5 nodes cannot resolve the right basin can set
  # `options(mixtureEM.ri_rank_nodes = Inf)` to turn it off.
  n_rank_nodes <- getOption("mixtureEM.ri_rank_nodes", 5L)
  ri_ladder <- staged && !is.null(state$ri) &&
    identical(state$ri$kind, "continuous") &&
    length(state$ri$mass) > n_rank_nodes
  state_rank <- state
  if (ri_ladder) {
    coarse <- .lta_ri_init("continuous", n_rank_nodes, NULL)
    state_rank$ri$Dnode <- coarse$Dnode
    state_rank$ri$mass  <- coarse$mass
  }
  # Put a ranked candidate back on the full grid, carrying the parameters it
  # found. `A` is K x R and `L` is R x 1; neither is indexed by node, so both
  # transfer unchanged and the promoted start is the same model evaluated with
  # a more accurate integral.
  #
  # .lta_ri_sign_normalise() may have negated the ranked candidate's `Dnode`
  # alongside its `L`; overwriting `Dnode` with the unflipped full grid is
  # still the same model, because a Gauss-Hermite grid is symmetric in both its
  # nodes and its weights, so negating it only permutes the terms of a sum.
  # `options(mixtureEM.lta_ri_search = "wide")` (the default), on the
  # continuous-RI staged path only: the wide restart construction
  # (.lta_ri_wide_start()), a one-Newton-step M-step during the ranking
  # stage, and one full-grid E-step per ranked candidate before promotion.
  # Measured on the LTA-FAQ benchmark (RECORDS.md, "R12"):
  # the interior-bound candidates rank 1-3 of 100 on the full grid at 250
  # iterations and 7-12 on the five-node ladder, which mis-ranks
  # boundary-bound candidates upward. `"narrow"` leaves every fit bit-for-bit
  # as it was before this search existed; kept selectable to reproduce a
  # specific already-recorded validation run, not as a public compatibility
  # guarantee.
  ri_wide <- !identical(getOption("mixtureEM.lta_ri_search", "wide"), "narrow") &&
    staged && is.null(refine_from) && !is.null(state$ri) &&
    identical(state$ri$kind, "continuous") && .lta_ri_loading_free(state)
  promote <- function(cand) {
    if (inherits(cand, "try-error")) return(cand)
    if (ri_wide) cand$ri$gem <- NULL
    if (!ri_ladder) return(cand)
    cand$ri$Dnode <- state$ri$Dnode
    cand$ri$mass  <- state$ri$mass
    cand
  }

  best <- NULL
  best_degenerate <- TRUE
  # A boundary solution -- a categorical response probability driven towards
  # 0 or 1 by a continuous random intercept -- can score higher than an
  # interior optimum once the prior is off, by construction (RECORDS.md,
  # "R11"). Ranking on score() alone can therefore return a spurious winner.
  # A non-degenerate candidate always outranks a degenerate one regardless of
  # score; among candidates with the same status, score still decides. Never
  # discards a candidate outright -- if every candidate is degenerate the
  # best-scoring one still wins, and the print() note on fit$ri_boundary
  # names its cells.
  # A candidate's status for that ranking: either kind of degenerate point --
  # the random intercept's boundary above, or a status sitting on one value of
  # a continuous item whose variance it owns (.one_score_cells(), the
  # definition every family's search uses; R/one_score.R). The per-occasion
  # status posteriors are what each occasion's block of the emission is
  # estimated on.
  degenerate_of <- function(cand)
    !is.null(.categorical_boundary(cand, X_fit)) ||
      !is.null(tryCatch(.one_score_cells(cand$mm, X_fit, cand$gamma,
                                         cand$weights_vec),
                        error = function(e) NULL))
  beats_current <- function(deg, s) {
    if (is.null(best)) return(TRUE)
    if (deg != best_degenerate) return(best_degenerate)
    s > best_score
  }
  stage1 <- list()
  # Every restart that ran to convergence, kept so the fit can report how many
  # of them found the reported maximum. On the staged path that is the second
  # loop: the first is a ranking pass stopped at 250 iterations, and its
  # log-likelihoods are not the maxima of anything.
  final_lls <- numeric(0)
  # Restarts are ranked on the objective EM climbed, not on the plain
  # log-likelihood it reports. Two candidates' penalised values and their plain
  # log-likelihoods are not monotonically related, so ranking on the latter can
  # return a point the search did not converge to as the winner. `loglik` still
  # reports the plain log-likelihood -- every information criterion, lr_test(),
  # lta_g2() and every validation target is defined on it. See
  # `### 41.1 re-opened` in internal/ROADMAP.md.
  rank_marg <- tryCatch(.lta_prior_marginals(state, X_fit),
                        error = function(e) NULL)
  score_of <- function(cand) {
    lp <- .lta_log_prior(cand, X_fit, alpha, rank_marg)
    if (is.na(lp)) cand$loglik else cand$loglik + lp
  }
  # The spike check, as fit_em() keeps it (R/em_core.R): each converged
  # restart's score with its single best-fitted case removed, on the ranking
  # scale, with its boundary status so the reported fit is compared only with
  # restarts of its own kind. Reported, never used to select.
  final_kdels <- numeric(0)
  final_degs  <- logical(0)
  kdel_of <- function(cand, s = score_of(cand))
    .k_deleted_ll(cand$ll_case, cand$weights_vec, 1, total = s)
  # The random starts are drawn here, in restart order, and fitted afterwards.
  # .lta_random_start() is the only RNG consumer on this path -- .lta_em() draws
  # nothing -- so this takes the same numbers the sequential loop took and makes
  # each restart a deterministic function of the start it is given. The fits can
  # then run on workers without moving a value, at any `n_cores`.
  starts <- if (!is.null(refine_from)) {
    # A refine is not always settled by its donor alone. An RI fit continued
    # from a regular-LTA donor takes its loadings from a random draw the donor
    # has nothing to say about (.lta_refine_start() explains why they cannot
    # start at zero), and on a multimodal surface that draw decides which
    # optimum the run reaches. Seeded here so `random_state` means the same
    # thing on this path as on the random-restart one. Nothing else the draw
    # produces survives - the donor overwrites delta, tau, the measurement
    # model and, from an RI donor, the random intercept - so only that one
    # case depends on it.
    if (!is.null(random_state)) set.seed(random_state)
    s <- .lta_refine_start(state, X_fit, refine_from)
    # The donor's emission is the same fixed table, but the table is a
    # constant of the model, not of the donor: written back from the call.
    if (!is.null(fixed_mm)) s$mm <- state$mm
    list(s)
  } else if (!is.null(start_writer)) {
    if (!is.null(random_state)) set.seed(.start_seed(random_state, 1L))
    list(start_writer(.lta_random_start(state_rank, X_fit), X_fit))
  } else {
    lapply(seq_len(max(1L, n_init)), function(i) {
      if (!is.null(random_state)) set.seed(.start_seed(random_state, i))
      s <- .lta_random_start(state_rank, X_fit)
      # A continuous random intercept's search benefits from mixing two
      # unrelated random constructions in one pool rather than drawing every
      # restart the same way; see .lta_ri_random_start2() for the second
      # construction, and why the binary variant is deliberately left alone.
      # Nothing without a random intercept moves.
      #
      # Only the second half of the pool gets it. Measured one construction
      # against the other, same pool composition, on two real benchmarks
      # that disagree about which half matters. `i` is unchanged from the
      # plain-restart numbering, so this only replaces the second half's
      # draws -- the first half's fits, and every non-continuous-RI fit, are
      # unaffected.
      # The predicate again: the second construction exists to diversify a
      # search over a real loading, and the degenerate factor has none.
      if (ri_wide) {
        # The third construction and the generalised-EM ranking stage
        # (.lta_ri_wide_start(), .wglm_newton_step()); replaces both halves
        # of the pool above. `ri$gem` is cleared again when a survivor is
        # promoted, so the reported fit is converged by the full M-step.
        s <- .lta_ri_wide_start(s, X_fit, i)
        s$ri$gem <- TRUE
      } else if (!is.null(s$ri) && identical(s$ri$kind, "continuous") &&
          .lta_ri_loading_free(s) && i > n_init %/% 2L)
        s <- .lta_ri_random_start2(s, X_fit)
      # The higher-order model's second half, drawn after the first half's
      # numbers so none of those starts moves (.ho_diverse_start()).
      if (!is.null(diverse_writer) && i > n_init %/% 2L)
        s <- .ho_diverse_start(diverse_writer(s, X_fit))
      # .lta_random_start() draws a measurement model along with everything
      # else, and a frozen `mm` is frozen at whatever it is handed: without
      # this the fit would hold a RANDOM emission fixed and report it as the
      # classification error. Delta and tau keep their draw, so the structural
      # search is a real search.
      if (!is.null(fixed_mm)) s$mm <- state$mm
      # The higher-order two-step's step 2: the same, with step 1's
      # measurement model.
      if (!is.null(twostep_mm)) s$mm <- twostep_mm
      s
    })
  }
  # A different number of statuses at each occasion: one more start, from the
  # per-occasion analyses (.lta_unequal_warm_start(), R/lta_unequal.R), beside
  # the random ones. Drawn after them, so none of them moves.
  if (!is.null(n_by_occ) && is.null(refine_from) && is.null(start_writer) &&
      !isFALSE(getOption("mixtureEM.lta_unequal_warm", TRUE))) {
    if (!is.null(random_state)) set.seed(random_state)
    ws <- tryCatch(.lta_unequal_warm_start(
      .lta_random_start(state_rank, X_fit), X_fit, measurement,
      n_init = n_init, random_state = random_state, smoothing = smoothing,
      bayes_constants = bayes_constants), error = function(e) NULL)
    if (!is.null(ws)) {
      ws$.extra_start <- TRUE
      starts <- c(starts, list(ws))
    }
  }
  # Built after every random start has drawn, so none of them moves; seeded so
  # the draw .lta_refine_start() makes before overwriting it is reproducible.
  if (!is.null(extra_starts) && is.null(refine_from) && is.null(start_writer)) {
    if (!is.null(random_state)) set.seed(random_state)
    starts <- c(starts, lapply(extra_starts, function(d) {
      s <- .lta_refine_start(state_rank, X_fit, d)
      if (!is.null(fixed_mm)) s$mm <- state$mm
      s$.extra_start <- TRUE
      s
    }))
  }
  # The fits .lta_collapse() keeps per case -- covariates, DIF, ordinal items --
  # still run their restarts on the pattern table, keyed on the responses and
  # every per-case design column. The starts above were drawn on the full sample,
  # so none of them moves; only the sums EM then forms over them are shortened.
  # See .lta_pattern_search().
  if (is.null(coll) && !isFALSE(getOption("mixtureEM.lta_pattern_search", TRUE))) {
    coll <- .lta_pattern_search(state, X, starts, alpha)
    if (!is.null(coll)) {
      starts <- coll$starts; coll$starts <- NULL
      X_fit  <- coll$X
      state$weights_vec <- coll$w
      rank_marg <- tryCatch(.lta_prior_marginals(starts[[1L]], X_fit),
                            error = function(e) NULL)
    }
  }
  # The polish belongs after a run that was allowed to converge, never after
  # the staged ranking pass: that pass stops at 250 iterations and its
  # log-likelihoods are, as the comment above says, not the maxima of anything.
  #
  # A warm fit (one start, `refine_from`) whose Newton-type finish will run
  # skips it: the finish takes the same start to the maximum, and the polish
  # only climbed part of the way first (a fifth of a 40,000-case covariate
  # LTA's fit, RECORDS "0.8-A30 warm covariate LTA speed"). Where the finish
  # does not take the fit over, the polish runs after it after all, below.
  skip_polish <- !is.null(refine_from) && length(starts) == 1L &&
    finish_on && is.null(start_writer) && is.null(fixed_mm) &&
    !ri_finish && isTRUE(tryCatch(.qn_lta_supported(starts[[1L]]),
                                  error = function(e) FALSE))
  polish <- function(cand, now = FALSE) {
    if (!isTRUE(refine) || ri_finish || inherits(cand, "try-error") ||
        (skip_polish && !now)) return(cand)
    out <- try(.lta_refine_lbfgs(cand, X_fit, alpha = alpha), silent = TRUE)
    if (inherits(out, "try-error")) cand else out
  }
  # A two-step's step 2 hands its one start to the finish after
  # `.lta_twostep_em_iter` EM iterations (R/qn_finish.R); EM runs on to its own
  # rule only where the finish does not take the fit further.
  em_cap <- if (finish_on && is.null(start_writer) && is.null(fixed_mm) &&
                "mm" %in% state$frozen) .lta_twostep_em_iter
  cands <- .par_lapply(starts, function(s) {
    cand <- try(.lta_em(s, X_fit,
                        max_iter = if (staged) min(250L, max_iter) else
                          min(em_cap %||% max_iter, max_iter),
                        tol = if (staged) 1e-7 else tol, alpha = alpha),
                silent = TRUE)
    if (staged) cand else polish(cand)
  }, n_cores = n_cores)

  best_score <- -Inf
  survivors  <- NULL
  # A restart whose score is not a number (NaN or infinite: a 0/0 somewhere in
  # its likelihood) is a failed restart, not a candidate. Ranked, it stops the
  # whole fit, because `s > best_score` has no answer; skipped and counted, the
  # fit goes on with the restarts that worked and says how many did not.
  n_nonfinite <- 0L
  for (cand in cands) {
    if (inherits(cand, "try-error")) next
    if (staged) stage1[[length(stage1) + 1L]] <- cand
    else {
      s <- score_of(cand)
      if (!is.finite(s)) { n_nonfinite <- n_nonfinite + 1L; next }
      final_lls <- c(final_lls, s)
      deg <- degenerate_of(cand)
      final_kdels <- c(final_kdels, kdel_of(cand, s))
      final_degs  <- c(final_degs, deg)
      if (beats_current(deg, s)) {
        best <- cand; best_score <- s; best_degenerate <- deg
      }
    }
  }

  if (staged && length(stage1)) {
    rank_score <- if (ri_wide && ri_ladder) {
      # One E-step on the full grid per candidate: rank on the objective the
      # survivors will be converged on rather than the ladder's.
      function(cand) {
        full <- try(.lta_em(promote(cand), X_fit, max_iter = 0L, tol = tol,
                            alpha = alpha), silent = TRUE)
        if (inherits(full, "try-error")) score_of(cand) else score_of(full)
      }
    } else score_of
    ord <- order(vapply(stage1, rank_score, numeric(1)), decreasing = TRUE)
    survivors <- .par_lapply(utils::head(ord, n_survivors), function(i) {
      cand <- try(.lta_em(promote(stage1[[i]]), X_fit, max_iter = max_iter,
                          tol = tol, alpha = alpha), silent = TRUE)
      if (inherits(cand, "try-error")) promote(stage1[[i]]) else polish(cand)
    }, n_cores = n_cores)
    for (cand in survivors) {
      s <- score_of(cand)
      if (!is.finite(s)) { n_nonfinite <- n_nonfinite + 1L; next }
      final_lls <- c(final_lls, s)
      deg <- degenerate_of(cand)
      final_kdels <- c(final_kdels, kdel_of(cand, s))
      final_degs  <- c(final_degs, deg)
      if (beats_current(deg, s)) {
        best <- cand; best_score <- s; best_degenerate <- deg
      }
    }
  }
  if (is.null(best))
    stop("Every random start failed; check the data and the model settings.",
         call. = FALSE)
  # Read before .lta_expand() rebuilds the object, and not carried on it.
  from_extra <- isTRUE(best$.extra_start)
  converged_pool <- Filter(function(cd) !inherits(cd, "try-error"),
                           if (staged) survivors else cands)
  best$.extra_start <- NULL

  # Step 3 of the three-step: the structural surface has long flat ridges
  # along weakly identified coefficients -- a rare status's covariate slope --
  # and EM stops on them at the ordinary tolerance while the likelihood is
  # still rising. Measured on the reading panel: 0.005 short of the optimum,
  # enough to move that slope by 0.015, and about 400 more iterations recover
  # it to 1e-3. The winner alone is continued, capped, which costs one run
  # rather than a pool of them. It is a polish, not the convergence test: the
  # winner converged by the ordinary rule already, so reaching the cap does not
  # make it unconverged, and the iterations are reported in total.
  if (!is.null(fixed_mm)) {
    cont <- try(.lta_em(best, X_fit, max_iter = max(max_iter, 5000L),
                        tol = min(tol, 1e-11), alpha = alpha), silent = TRUE)
    if (!inherits(cont, "try-error") && is.finite(cont$loglik) &&
        cont$loglik >= best$loglik) {
      cont$converged <- isTRUE(best$converged) || isTRUE(cont$converged)
      cont$n_iter    <- best$n_iter + cont$n_iter
      best <- cont
      # The finish below compares its candidates with this score; left at the
      # pre-continuation value, a finished lesser restart could displace the
      # better continued winner (it did on the Reading covariate three-step,
      # by 0.001; RECORDS.md, Part 53).
      best_score <- score_of(best)
    }
  }

  # The Newton-type finish (R/qn_finish.R): EM's winner, and any distinct
  # solution within reach of it, taken on from where EM stopped to the
  # maximum. Candidates compete only with others of the winner's degeneracy
  # status, so the ranking rule above still decides between the two kinds.
  # The converged restarts are `cands` on the unstaged search and the promoted
  # `survivors` on the staged one (a mixture over chains, a mover-stayer
  # model); a step-3 or two-step fit finishes its structural blocks only.
  # A run continued from a solution already finished elsewhere -- the joint
  # step 1 from its two LCAs, each taken to the maximum by fit_mixture()'s own
  # finish -- is not finished again: EM continues it under this fit's
  # objective, and the finish only crawled along a ridge flat to 1e-3, 400
  # iterations for 0.0015 at n = 3000 (RECORDS.md, Part 71).
  finish <- function(pool) {
    pool <- Filter(function(cd) !inherits(cd, "try-error") &&
                     identical(!is.null(.categorical_boundary(cd, X_fit)),
                               best_degenerate), pool)
    if (!length(pool)) pool <- list(best)
    pick <- .qn_pick(vapply(pool, score_of, numeric(1)),
                     lapply(pool, `[[`, "ll_case"), best$weights_vec)
    # The finishes are independent and draw no random numbers, so they run side
    # by side; the results come back in `pick` order and are compared in it.
    fins <- .par_lapply(pool[pick], function(cd)
      .qn_finish_lta(cd, X_fit, alpha, rank_marg), n_cores = n_cores)
    for (fin in fins) {
      # A finish from a capped EM that walls a structural coefficient is set
      # aside: such a coefficient is on its way to infinity, and where it is
      # held depends on how far EM had carried it, so the hand-over would
      # move the reported point (a transition logit of 25 against EM's 33 on
      # the reading two-step, its other coefficients 7e-4 apart).
      if (!is.null(fin) && score_of(fin) > best_score &&
          (is.null(em_cap) || identical(fin$qn_finish$n_walled, 0L))) {
        best <<- fin; best_score <<- score_of(fin); em_cap <<- NULL
      }
    }
  }
  run_finish <- finish_on && is.null(start_writer) && .qn_lta_supported(best)
  if (run_finish) finish(if (staged) survivors else cands)
  if (skip_polish && is.null(best$qn_finish)) {
    best <- polish(best, now = TRUE); best_score <- score_of(best)
  }
  # Where the finish did not take the capped run on, EM runs to its own rule
  # from where it stopped -- the path it would have taken uncapped -- and the
  # finish then starts from there as it always did.
  if (!is.null(em_cap)) {
    em_cap <- NULL
    cont <- try(.lta_em(best, X_fit, max_iter = max_iter, tol = tol,
                        alpha = alpha), silent = TRUE)
    if (!inherits(cont, "try-error") && is.finite(cont$loglik)) {
      cont$n_iter <- best$n_iter + cont$n_iter
      best <- cont; best_score <- score_of(best)
      if (run_finish) finish(list(best))
    }
  }
  # A finish that spent its whole budget without converging was handed a point
  # too far down a flat ridge: Newton refuses the ridge's null direction, so
  # BHHH crawls it at a 1/256 step and ends short of the maximum long EM
  # reaches. A two-variable model with no association stopped 0.009 short
  # that way, with its gradient at 12.7. EM continues from the finish's point
  # to a strict rule, as for the fixed-measurement continuation above, and
  # the finish runs again from there. A finish that converged never comes here.
  if (run_finish && isFALSE(best$qn_finish$converged) &&
      isTRUE(best$qn_finish$iterations > .qn_maxit)) {
    cont <- try(.lta_em(best, X_fit, max_iter = max(max_iter, 5000L),
                        tol = min(tol, 1e-11), alpha = alpha), silent = TRUE)
    if (!inherits(cont, "try-error") && is.finite(cont$loglik) &&
        score_of(cont) >= best_score) {
      cont$converged <- isTRUE(best$converged) || isTRUE(cont$converged)
      cont$n_iter    <- best$n_iter + cont$n_iter
      best <- cont; best_score <- score_of(best)
      finish(list(best))
    }
  }

  # Back onto the full sample before anything per-case is read off the fit:
  # every posterior, the path entropy, the standard errors and the metrics
  # below all describe cases, and the search saw patterns.
  # Counted here, on the patterns the restarts' signatures are written over,
  # and against the solution actually reported, which the finish may have taken
  # beyond every restart's own end point (.qn_n_replicated()).
  n_replicated <- .qn_n_replicated(lapply(converged_pool, `[[`, "ll_case"),
                                   best$ll_case, best$weights_vec)
  kdel_ll   <- kdel_of(best, best_score)
  others    <- c(final_kdels[final_degs == best_degenerate], kdel_ll)
  kdel_best <- if (any(is.finite(others))) max(others, na.rm = TRUE) else NA_real_
  best <- .lta_expand(best, coll, X, alpha)
  # A two-step case left out of step 2 keeps the posterior step 1 gave it:
  # step 2 never read it, and its completed covariate row describes no one.
  if (!is.null(twostep_keep) && length(best$gamma) == length(step1$gamma)) {
    out <- !twostep_keep
    for (t in seq_along(best$gamma))
      best$gamma[[t]][out, ] <- step1$gamma[[t]][out, ]
  }
  best$.tau_design_cache <- NULL      # working memory, not part of the fit
  best$n_params <- .lta_n_parameters(best)
  best$data     <- X
  # The structural prior the estimate maximises under, so the variance can be
  # formed again later for another estimator (measurement_estimates()). Not
  # named `smoothing`: `$` would partially match `smoothing_influence` on a
  # fit saved before this field existed.
  best$prior_smoothing <- alpha
  # The pairs a covariance fit frees (R/lta_covariances.R), for its printers.
  if (!is.null(lta_cov))
    best$occasion_covariances <- lta_cov[c("items", "pairs", "covariances_equal")]
  best$longitudinal <- list(
    model           = "lta",
    n_items         = prep$n_items,
    n_times         = Tn,
    item_names      = prep$item_names,
    time_labels     = prep$time_labels,
    time_invariance = time_invariance,
    invariant_items = spec$invariant_items,
    invariant_statuses = spec$invariant_statuses,
    invariant_params   = spec$invariant_params,
    status_groups   = spec$status_groups,
    constraints     = spec$constraints,
    wave_missing    = prep$wave_missing,
    measurement     = measurement,
    binary_recode   = engine$recode
  )
  # Cases deleted for having no observed indicator at any occasion, recorded so
  # the analysed sample size can be reconciled with the input data.
  best$missing_data <- list(
    n_empty_rows = length(empty_rows),
    empty_rows   = empty_rows,
    n_input_rows = n_input_rows,
    # For the printed Observations line (R/case_counts.R): cases kept with a
    # missing item or occasion, and a one-step model's listwise deletions.
    n_incomplete = sum(!stats::complete.cases(X)),
    n_listwise   = n_listwise_1
  )
  best$step3_counts <- twostep_counts
  class(best) <- "lta_model"

  # A binary random-intercept fit's item table is rebuilt from the factor
  # (`.lta_ri_integrated_pis()`) every time the factor moves, and that rebuild
  # carries no dimnames, so the table reached print(), measurement_summary()
  # and random_intercept_loadings() as `Item_1`, `Item_2`, ... Name it the way
  # a regular fit's table is named, which is also what lets
  # measurement_summary() match the columns to the data for its Overall column.
  if (!is.null(best$ri) && is.null(best$ri$theta)) {
    nm <- .longitudinal_colnames(prep$item_names, prep$time_labels[1L])
    for (t in seq_len(Tn)) {
      p <- best$mm$models[[t]]$parameters$pis
      if (is.matrix(p) && ncol(p) == length(nm)) {
        colnames(p) <- nm
        best$mm$models[[t]]$parameters$pis <- p
      }
    }
  }

  # Reordering by prevalence is only safe when the status labels are arbitrary.
  # They are not when the user has forbidden particular moves, since that
  # declares an ordering of stages, and not when covariates are present, where
  # the statuses are also indexed by the regression coefficients and by the
  # origin dummies in the transition design.
  #
  # A two-step fit keeps its labels whatever else is true: its measurement
  # block is step one's, and the two-step variance below reads the two fits'
  # measurement parameters as one vector in one order. Sorting step two by
  # prevalence would permute that order away from step one's on the one shape
  # where nothing else pins it -- a random-intercept regression with no
  # initial-status or transition covariate.
  #
  # A fixed-emission fit keeps its labels for a sharper version of the same
  # reason: its status 2 is whatever status 2 was in the model the emission came
  # from, and that correspondence is the only thing making the fixed numbers
  # mean anything. Sorting step three by prevalence would renumber the statuses
  # underneath a table that cannot be renumbered with them.
  keep_labels <- !is.null(forbidden_transitions) ||
    !is.null(Z_delta) || !is.null(Z_tau) || n_steps == 2L ||
    !is.null(fixed_mm) || !is.null(best$mm$fixed_cells)
  if (order_by_size && !keep_labels)
    best <- .sort_lta_statuses(best)

  best$prevalences <- .lta_prevalences(best)
  best$boundary    <- .lta_boundary_cells(best)
  best$smoothing_influence <- .lta_smoothing_influence(best, alpha)
  best$metrics     <- .lta_metrics(best)
  # The multi-start report the mixture models already carry, with the count
  # read the way fit_em() reads it (R/em_core.R): a restart found the reported
  # solution when its per-case log-likelihoods match it, not when its score
  # does, since EM leaves each restart short of the maximum by a different
  # amount (chap11: the five survivors of one peak spread over 0.013).
  if (length(final_lls)) {
    best$metrics$n_starts     <- length(final_lls)
    best$metrics$n_replicated <- n_replicated %||%
      sum(abs(final_lls - max(final_lls)) <= 1e-2)
    best$metrics$kdel_ll        <- kdel_ll
    best$metrics$kdel_best      <- kdel_best
    best$metrics$kdel_disagrees <- is.finite(kdel_ll) && is.finite(kdel_best) &&
      kdel_best - kdel_ll > 1e-2
  }
  if (n_nonfinite > 0L) best$metrics$n_nonfinite_starts <- n_nonfinite
  # One start, and it was not a random one. Recorded rather than left at
  # `n_init` so .check_replication() cannot advise raising a restart budget on
  # a fit that never ran a pool; at n_requested = 1 its own rule (>= 10) already
  # declines to warn, and the flag says on the object where the solution came
  # from for anyone reading the fit later.
  best$metrics$n_requested <- if (is.null(refine_from)) max(1L, n_init) else 1L
  # A win by a constructed start is not a maximum "seen once" by a random one:
  # the construction is deterministic and its own searches replicated, and more
  # random starts would not reach it any more often. .is_unreplicated() reads
  # this so it does not advise a larger `n_init` that cannot help.
  if (from_extra) best$metrics$pattern_start <- TRUE
  best$refined_from <- !is.null(refine_from)
  # The step-one fit is handed over for the two-step estimator's variance: its
  # measurement parameters were estimated rather than known, and the standard
  # errors of the structural block have to carry that (Bakk & Kuha, 2018,
  # eq. 5). `step1` exists only on the n_steps = 2 path, so every other fit
  # passes NULL and is untouched.
  # A transition-free fit is the joint model with no association
  # (fit_joint_classes()); the internal step-1 fits of that shape ask for no
  # standard errors. With a transition regression its origin-free design packs
  # as it is; without one the shared prevalence vector is read through the
  # reduction (.lta_shared_standard_errors(), R/twostep_variance.R), whose
  # two-step form is .lta_shared_twostep_standard_errors(). A robust request
  # keeps the sandwich over the whole vector, as the packable two-step does.
  if (!identical(standard_errors, FALSE)) {
    robust_se <- identical(standard_errors, "robust")
    best$se <- if (isTRUE(best$tau_independent) && is.null(best$tau_beta)) {
      if (n_steps == 2L && !robust_se)
        tryCatch(.lta_shared_twostep_standard_errors(best, X, step1, alpha,
                                                     n_cores),
                 error = function(e) NULL)
      else .lta_shared_standard_errors(best, X, robust = robust_se,
                                       alpha = alpha, n_cores = n_cores)
    } else {
      se_state <- best
      if (isTRUE(best$tau_independent)) se_state$tau_regression_se <- TRUE
      .lta_standard_errors(
        se_state, X, robust = robust_se,
        step1 = if (n_steps == 2L) step1 else NULL, alpha = alpha,
        n_cores = n_cores)
    }
  }

  if (.lta_distal_chain(best)) best$distal <- .lta_distal_table(best)

  # Recorded on the object as well as warned about: a warning is transient, and
  # someone reading a saved fit months later should still be able to see it.
  collapsed <- .lta_collapsed_classes(best)
  best$collapsed_classes <- collapsed
  if (!is.null(collapsed))
    warning(sprintf(paste0(
      "Latent class%s %s have converged on the same chain, so the model ",
      "describes one process with the parameters of several. Refit with ",
      "fewer classes, or with a restriction such as `mover_stayer = TRUE` ",
      "that tells the classes apart."),
      if (nrow(collapsed) == 1L) "" else "es",
      paste(apply(collapsed, 1, paste, collapse = " and "), collapse = "; ")),
      call. = FALSE)

  # Raised once, on the fit returned, rather than inside the sign
  # normalisation every ranked candidate passes through: a search discards
  # most of its candidates, and a warning about one of those is noise.
  if (!is.null(best$ri) && .lta_ri_loading_free(best) &&
      any(abs(best$ri$L) > 10))
    warning("A random-intercept loading exceeds 10 in absolute value; the ",
            "model may be weakly identified on these data.", call. = FALSE)

  # A small origin row, not a bad fit: the prior is doing what it is there to do
  # and the only question is how much of the estimate is left over for the data.
  # Classed so compare_longitudinal() can muffle it, as it does the replication
  # warning - a K-range sweep would raise it once per model and drown the table.
  .warn_smoothing_influence(best$smoothing_influence, smoothing)

  # Continuous indicators are checked here too: LTA runs its own EM driver, so
  # it does not pass through fit_mixture_internal() where this normally happens.
  # See R/gaussian_boundary.R.
  best <- .check_gaussian_degeneracy(best, X)

  # Both warnings come last, and in this order, for the same reason: the
  # degeneracy check above sets the flag that .check_replication() reads before
  # deciding whether raising n_init is good advice. Convergence was previously
  # reported only by print(), which a user working from the transition matrix
  # never sees.
  if (isFALSE(best$converged)) .warn_non_convergence(max_iter)
  .check_replication(best)
  # Whether the data identify every parameter (R/identification.R), silent
  # where collapsed classes have already said why they do not.
  best <- .attach_identification(best, quiet = !is.null(collapsed))

  # `frozen` is a working flag for the M-step, not part of the fit: cleared
  # here so nothing downstream -- a later refine_from, a bootstrap replicate --
  # inherits a freeze the user did not ask for. The step-1 fit is kept instead,
  # so what was held fixed can be read off the object it came from.
  best$frozen  <- NULL
  best$n_steps <- n_steps
  if (n_steps == 2L) best$step1 <- step1
  # Quoted by report_methods() as the line that refits the model.
  best$call         <- match.call()
  best$random_state <- random_state

  best
}

# ------------------------------------------------------------------------------
# The response-pattern table
# ------------------------------------------------------------------------------

# Can this fit run on one row per distinct response pattern instead of one row
# per case?
#
# The forward-backward recursion costs O(n T K^2) an iteration, and a
# categorical panel repeats itself heavily: the benchmark's 3,092 cases hold
# 718 distinct answer patterns, so three quarters of every iteration is the
# same arithmetic done over again. One row per pattern carrying a frequency
# weight leaves the likelihood exactly as it was -- it is a weighted sum over
# cases either way -- for a quarter of the work.
#
# This is the economy fit_mixture() has had since .collapse_patterns()
# (R/em_core.R); the LTA runs its own driver and never got it. It is also
# precisely what `weights = , weight_type = "frequency"` already lets a user do
# by hand, so nothing new is being claimed about the estimator.
#
# NULL where it would not be the same fit:
#   * covariates on the initial status or the transitions, or a grouping
#     variable -- those designs are per case, and two people with the same
#     answers but different covariates are not one row;
#   * a survey design, where strata and cluster are per case for the same
#     reason;
#   * anything but a plain categorical measurement. Continuous data has no
#     duplicate rows to find, and a Gaussian start samples data rows as its
#     class means, so collapsing would move the search rather than shorten it;
#   * fewer than half the rows duplicated, where the bookkeeping is not repaid.
#
# The starts do not move on the paths this does accept. .lta_random_start()
# draws its initial and transition probabilities from Dirichlets that never see
# the data, and finishes at init_params(), which for `bernoulli` reads only
# ncol(X) and for `multinoulli` only ncol(X) and each column's maximum, when it
# is not handed the category counts outright -- and every distinct value
# survives collapsing. Asserted in test-lta-collapse.R rather than left
# to this argument.
.lta_collapse <- function(state, X) {
  if (!is.null(state$Z_delta) || !is.null(state$Z_tau)) return(NULL)
  if (!is.null(state$Z_ri))             return(NULL)
  # Two cases with the same responses but different covariate values have
  # different emission tables, so they are not one pattern. (The family
  # whitelist below already excludes every model `predictors_items` accepts;
  # this states the reason rather than relying on that coincidence.)
  if (!is.null(state$dif))              return(NULL)
  if (!is.null(state$group_info))       return(NULL)
  if (isTRUE(state$has_survey_design))  return(NULL)
  # A continuous distal outcome makes nearly every row its own pattern.
  if (!is.null(state$mm$distal))        return(NULL)

  sub <- state$mm$models[[1L]]
  if (is.null(sub) || !class(sub)[1] %in%
      c("bernoulli", "bernoulli_nan", "multinoulli", "multinoulli_nan"))
    return(NULL)

  n   <- nrow(X)
  pat <- .pattern_index(X)
  Xc  <- X[pat$rep_row, , drop = FALSE]
  if (nrow(Xc) > 0.5 * n) return(NULL)

  # rowsum() sorts its groups by label and the labels are 1..P, so the counts
  # line up with the rows of Xc.
  list(X = Xc, w = as.vector(rowsum(state$weights_vec, pat$idx)),
       w_orig = state$weights_vec, n_patterns = nrow(Xc))
}

# The pattern table for the fits .lta_collapse() refuses, built after the
# starts have been drawn so that none of them moves.
#
# Its reasons for refusing are about where the starts come from and what a row
# is. The second is answered by keying the table on the responses plus every
# per-case design column (.qn_lta_pattern_rows(), the table the finish already
# runs on): two people with the same answers and the same covariates have the
# same likelihood under every parameter value, so one weighted row stands for
# both. The first is answered by drawing on the full sample and shrinking the
# draws. The one-step ENPOL joint models have 15,347 such rows in 60,785
# (RECORDS.md, "The LTA finish on a flat ridge").
#
# NULL -- the search runs on the full sample, as before -- where the table does
# not repay itself, where the state carries a per-case field the table does not
# know how to cut, or where the first start's log-likelihood or prior differs
# between the two. Otherwise a .lta_collapse()-shaped list whose `full` keeps
# the per-case columns for .lta_expand(), and the shrunk `starts`.
.lta_pattern_search <- function(state, X, starts, alpha) {
  if (!length(starts)) return(NULL)
  pr <- .qn_lta_pattern_rows(state, X)
  if (is.null(pr)) return(NULL)
  n <- nrow(X)
  per_case <- function(v) !is.null(v) && !is.list(v) && NROW(v) == n
  cut <- list(.top = c("Z_delta", "Z_tau", "Z_ri", "strata", "cluster",
                       "ll_case", "weights_vec", "gamma"),
              dif = c("Z", "pat", "rows"), ri = "pq")
  for (nm in setdiff(names(state), cut$.top)) {
    v <- state[[nm]]
    if (per_case(v)) return(NULL)
    if (is.list(v) && !is.data.frame(v) &&
        any(vapply(setdiff(names(v), cut[[nm]]),
                   function(m) per_case(v[[m]]), logical(1))))
      return(NULL)
  }
  shrink <- function(s) {
    s <- pr$shrink(s)
    s$.tau_design_cache <- NULL
    s
  }
  s1 <- starts[[1L]]; r1 <- shrink(s1)
  same <- function(a, b) isTRUE(abs(a - b) <= 1e-8 * (1 + abs(a)))
  # Compared after one E-step each (`max_iter = 0`), which builds whatever a
  # raw start leaves to the first iteration, such as a covariate model's
  # per-case transition tables.
  score <- function(s, x) tryCatch({
    e  <- .lta_em(s, x, max_iter = 0L, alpha = alpha)
    lp <- .lta_log_prior(e, x, alpha, .lta_prior_marginals(e, x))
    c(e$loglik, if (is.na(lp)) 0 else lp)
  }, error = function(e) c(NA_real_, NA_real_))
  a <- score(s1, X); b <- score(r1, pr$X)
  if (anyNA(a) || anyNA(b) || !same(a[1L], b[1L]) || !same(a[2L], b[2L]))
    return(NULL)
  list(X = pr$X, w = pr$w, w_orig = state$weights_vec, n_patterns = nrow(pr$X),
       full = state, starts = c(list(r1), lapply(starts[-1L], shrink)))
}

# Put the winning fit back on the full sample after the search ran on the
# pattern table.
#
# Everything per case -- ll_case, gamma, the path entropy, the class posterior
# -- describes the rows the recursion saw, and those were patterns. They are
# rebuilt against the rows the user handed in. `max_iter = 0` is .lta_em()'s
# own way of running nothing but its closing E-step, the idiom
# .lta_refine_lbfgs() uses for the same reason. The weighted totals it also
# recomputes -- loglik, xi -- are unchanged by construction, a sum over
# patterns times their counts being the sum over cases.
.lta_expand <- function(best, coll, X, alpha) {
  if (is.null(coll)) return(best)
  best$weights_vec <- coll$w_orig
  # A table from .lta_pattern_search() also cut the per-case design columns.
  if (!is.null(coll$full)) {
    for (nm in c("Z_delta", "Z_tau", "Z_ri", "strata", "cluster"))
      best[nm] <- list(coll$full[[nm]])
    if (!is.null(best$dif))
      for (nm in c("Z", "pat", "rows")) best$dif[[nm]] <- coll$full$dif[[nm]]
    best$.tau_design_cache <- NULL
  }
  out <- .lta_em(best, X, max_iter = 0L, alpha = alpha)
  # No iteration ran, so .lta_em() hands these back re-initialised rather than
  # as the search left them. See the same restoration in .lta_refine_lbfgs().
  out$converged     <- best$converged
  out$n_iter        <- best$n_iter
  out$refined_lbfgs <- best$refined_lbfgs
  out
}

# ------------------------------------------------------------------------------
# Constraints and parameter counting
# ------------------------------------------------------------------------------

# Expand the user's forbidden-transition specification into one logical
# "allowed" matrix per pair of adjacent occasions, for each latent class. TRUE
# means the move is free.
#
# `mover_stayer` is expressed here rather than anywhere else in the package: a
# stayer is a class whose only admissible move is to stay put, so its mask is
# the identity, and .lta_normalise() over a single admissible cell returns
# exactly 1 without any special case in the M-step. The stayer is the *last*
# class, matching the package's convention that the
# last category is the reference one.
.lta_tau_allowed <- function(forbidden, K, Tn, n_classes = 1L,
                             mover_stayer = FALSE) {
  one <- .lta_tau_allowed_1(forbidden, K, Tn)
  out <- rep(list(one), n_classes)
  if (isTRUE(mover_stayer) && n_classes >= 1L)
    out[[n_classes]] <- rep(list(diag(TRUE, K)), length(one))
  out
}

.lta_tau_allowed_1 <- function(forbidden, K, Tn) {
  n_mat <- max(Tn - 1L, 0L)
  if (is.null(forbidden))
    return(rep(list(matrix(TRUE, K, K)), n_mat))

  as_allowed <- function(m) {
    m <- as.matrix(m)
    if (!identical(dim(m), c(K, K)))
      stop(sprintf(paste("`forbidden_transitions` must be a %d x %d matrix,",
                         "one row and column per latent status."), K, K),
           call. = FALSE)
    allowed <- !(m == 1 | m == TRUE)
    if (any(rowSums(allowed) == 0L))
      stop("`forbidden_transitions` rules out every move from at least one ",
           "status, including staying put. Each row must leave at least one ",
           "destination possible.", call. = FALSE)
    allowed
  }

  if (is.list(forbidden)) {
    if (length(forbidden) != n_mat)
      stop(sprintf(paste("`forbidden_transitions` must be a single matrix or a",
                         "list of %d, one per pair of adjacent occasions."),
                   n_mat), call. = FALSE)
    return(lapply(forbidden, as_allowed))
  }
  rep(list(as_allowed(forbidden)), n_mat)
}

# Free parameters (Collins & Lanza, sec. 7.6):
#   class weights              C - 1
#   latent status prevalences  K - 1, once per class
#   transition probabilities   one (K-1)-vector per row per estimated matrix,
#                              less any cell fixed to zero, once per class - so
#                              a stayer class, whose rows admit one destination
#                              apiece, contributes nothing
#   item-response parameters   counted by the measurement model, which already
#                              accounts for across-time equality constraints
.lta_n_parameters <- function(state) {
  K  <- state$n_statuses
  Tn <- state$n_times
  C  <- state$n_classes %||% 1L

  # A status no case starts in (.lta_delta_keep()) carries no parameter.
  Kr <- length(.lta_delta_keep(state))
  n_delta <- if (!is.null(state$delta_beta))
    length(.lta_block_free(state, "delta_beta") %||%
             seq_len((Kr - 1L) * ncol(state$delta_beta)))
  else if (isTRUE(state$tie_initial_status))
    (K - 1L)
  else (Kr - 1L) * C

  n_tau <- 0L
  if (Tn > 1L) {
    if (!is.null(state$tau_beta)) {
      n_tau <- state$tau_n_params
    } else if (isTRUE(state$tau_independent)) {
      # Every row of an occasion's matrix is the same (K-1)-vector, so the
      # occasion contributes one free prevalence vector and not K rows of
      # them. This is the difference between 35 parameters and 23 on the
      # four-occasion, three-status reading panel. A destination closed from
      # every origin (the padded `cs` class of a joint model) is a status held
      # at zero prevalence, not a free share, so the vector is one shorter.
      n_open <- vapply(seq_len(Tn - 1L), function(i)
        sum(state$tau_allowed_c[[1L]][[i]][1L, ]), numeric(1))
      n_tau <- as.integer(sum(n_open - 1L)) * C
    } else {
      idx <- if (isTRUE(state$tau_homogeneous)) 1L else seq_len(Tn - 1L)
      for (c in seq_len(C)) for (i in idx)
        n_tau <- n_tau +
          sum(pmax(rowSums(state$tau_allowed_c[[c]][[i]]) - 1L, 0L))
    }
  }

  # A random intercept's integrated `pis` occupy the same `K x R` slot
  # `n_parameters(state$mm)` already counts; the loadings (and, for the binary
  # variant, the node masses beyond the anchor) are the only new parameters.
  #
  # The degenerate factor a `predictors_items` fit borrows has a loading fixed
  # at zero, which is not a parameter: counting its R zeros is exactly the
  # difference between the 76-parameter model and the 79-parameter one.
  n_ri <- if (is.null(state$ri)) 0L else
    (if (.lta_ri_loading_free(state)) length(state$ri$L) else 0L) +
      if (state$ri$kind == "binary") length(state$ri$mass) - 1L else 0L
  n_ri_beta <- if (is.null(state$Z_ri)) 0L else ncol(state$Z_ri)
  # One proportional-odds slope per (latent status, item, covariate), shared
  # across occasions -- or one per (item, covariate) where it is uniform, and
  # none where the list form of `predictors_items` left the item out.
  n_dif <- if (is.null(state$dif)) 0L else
    sum(vapply(seq_len(state$n_items), function(j) .lta_dif_len(state$dif, j),
               integer(1)))

  # A fixed emission is a constant this fit was handed, not something it
  # estimated, so it contributes nothing to the count and nothing to any
  # criterion built on it. On the four-occasion, three-status reading panel
  # that is the difference between 44 and 20.
  #
  # The predicate is `mm_fixed` and not `frozen`: the two-step also freezes its
  # measurement block, but there the block WAS estimated -- in step one, on the
  # same data -- and it is counted, which is why its 28 parameters are 28.
  # A distal outcome beside a fixed emission is estimated, and counts.
  n_mm <- if (isTRUE(state$mm_fixed))
    .lta_distal_n_params(state$mm$distal) else n_parameters(state$mm)
  # An outcome on the chain class is estimated beside the items.
  if (.lta_distal_chain(state))
    n_mm <- n_mm + .lta_distal_n_params(state$mm$distal)

  # A different number of statuses at each occasion: the padded statuses' item
  # parameters touch no data (R/lta_unequal.R).
  n_mm <- n_mm - .lta_padding_n_params(state)

  (C - 1L) + n_delta + n_tau + n_mm + n_ri + n_ri_beta + n_dif
}

# ------------------------------------------------------------------------------
# Derived quantities
# ------------------------------------------------------------------------------

# Marginal status prevalence at each occasion, obtained by propagating delta
# through the transition matrices. This is the model-implied version; compare
# with colMeans of the posteriors for the empirical one.
.lta_prevalences <- function(state) {
  Tn <- state$n_times
  one <- function(delta, tau) {
    P <- matrix(0, Tn, state$n_statuses)
    P[1, ] <- delta
    if (Tn > 1L) for (t in 2:Tn)
      P[t, ] <- as.vector(P[t - 1, ] %*% tau[[t - 1]])
    dimnames(P) <- list(state$longitudinal$time_labels,
                        paste0("Status ", seq_len(state$n_statuses)))
    P
  }
  C <- state$n_classes %||% 1L
  if (C == 1L) return(one(state$delta_c[[1]], state$tau_c[[1]]))

  # Per class, plus the mixture's own marginal - the quantity longitudinal
  # profile plots label "Overall", and the one that should be
  # compared with the observed proportions.
  by_class <- lapply(seq_len(C), function(c)
    one(state$delta_c[[c]], state$tau_c[[c]]))
  names(by_class) <- paste("Class", seq_len(C))
  overall <- Reduce(`+`, Map(function(P, w) P * w,
                             by_class, state$class_weights))
  structure(overall, by_class = by_class)
}

# The whole-sample prevalences without the per-class ones riding along, for
# printing and for arithmetic: a stray attribute under a table is noise, and
# comparisons against a plain matrix fail on it.
.lta_bare_prevalences <- function(P) {
  attr(P, "by_class") <- NULL
  P
}

# Transition cells that have collapsed onto the boundary. On the logit scale
# this is a logit at a large negative value; here the cell is simply zero, and
# it is worth flagging because it costs a degree of freedom the count above
# still charges for.
#
# The threshold is 1e-4 rather than something nearer machine zero because EM
# stops when the *likelihood* stops moving, not when a cell reaches zero, and by
# then the cell is merely negligible: a transition that is structurally
# zero came out as 3.2e-06 on one benchmark, which a 1e-6 threshold missed
# entirely. Anything below
# 1e-4 is also well under one expected case in any sample this model is
# identified on, so there is nothing there to distinguish from zero.
.lta_boundary_cells <- function(state, tol = 1e-4) {
  if (state$n_times < 2L) return(NULL)
  C <- state$n_classes %||% 1L
  hits <- list()
  for (c in seq_len(C)) for (t in seq_along(state$tau_c[[c]])) {
    idx <- which(state$tau_c[[c]][[t]] < tol & state$tau_allowed_c[[c]][[t]],
                 arr.ind = TRUE)
    if (nrow(idx))
      hits[[length(hits) + 1L]] <- data.frame(
        class = c, occasion = t, from = idx[, "row"], to = idx[, "col"])
  }
  if (!length(hits)) return(NULL)
  out <- do.call(rbind, hits)
  if (C == 1L) out$class <- NULL
  out
}

# How much of each transition row is prior rather than data. `alpha` is the
# mass on the whole transition table, so a row carries a = alpha / (K * C) of
# it; spread over the Ka admissible destinations of a row whose expected count
# is m, the posterior mean is the shrinkage of Fienberg & Holland (1973,
# eq. 2.6) with weight a/(m + a), so the largest amount the prior can move any
# cell of that row is
#
#     pull = [a / (m + a)] * (1 - 1/Ka),   a = alpha / (K * C)
#
# which is exact, not an approximation. It is reported per row and the worst row
# is what the message names. Rows are the thing to look at rather than the
# matrix as a whole because the number of classes divides the sample among them
# - a row's expected count is n * pi_c * P(status k | c) - while the number of
# occasions does not.
#
# The counterpart of .lta_boundary_cells() above: that one reports cells that
# have collapsed *onto* the boundary, this one reports rows the prior has pulled
# *away* from it.
#
# Covariates on the transitions take the whole thing out of scope. That M-step
# is a multinomial logit fitted by .lta_mstep_tau_cov() (R/lta_covariates.R),
# whose prior is spread over the covariate patterns rather than over origin
# rows of counts, so there is no row-level pull of the kind reported here. A
# grouping variable enters the same way, as dummy predictors saturated over the
# transition rows, so `group_effects` of "both" or "transitions" is covered by
# the same test.
.lta_smoothing_influence <- function(state, alpha) {
  # The transition-free model has no origin rows to report a pull for: its
  # prior is one Dirichlet on each occasion's prevalence vector, which is the
  # initial-status block's shape and not a transition table's.
  if (state$n_times < 2L || !isTRUE(alpha > 0) || !is.null(state$Z_tau) ||
      isTRUE(state$tau_independent))
    return(NULL)
  C <- state$n_classes %||% 1L
  K <- state$n_statuses
  # Under `transition_invariance = "full"` the M-step pools the occasions before
  # it smooths, so one pseudo-case is spread over a row with several occasions'
  # counts in it. Pooling here too; per occasion the reported pull would be
  # several times the real one.
  pooled <- isTRUE(state$tau_homogeneous)
  # `alpha` is the mass on the whole transition table, and a row carries
  # `alpha / (K * C)` of it -- .lta_normalise(patterns = K * C). Reporting the
  # pull as though the row carried all of `alpha` overstates it K-fold, which is
  # what this diagnostic did before 2026-08-31.
  # The origins are the statuses a case can start in (all K but in a joint
  # model).

  rows <- list()
  for (c in seq_len(C)) {
    Xi      <- if (C > 1L) state$xi_by_class[[c]] else state$xi
    allowed <- state$tau_allowed_c[[c]]
    groups  <- if (pooled) list(seq_along(Xi)) else as.list(seq_along(Xi))
    for (g in groups) {
      counts <- Reduce(`+`, Xi[g])
      mask   <- allowed[[g[1]]]
      # The origins a case can be in for this table (.lta_tau_origins()).
      a_row  <- alpha / (.lta_tau_origins(state, if (pooled) 1L else g[1]) * C)
      for (k in seq_len(K)) {
        a  <- mask[k, ]
        Ka <- sum(a)
        # A row with no admissible destination is not smoothed at all - the
        # normaliser returns a uniform vector - and there is nothing to report.
        if (Ka == 0L) next
        m <- sum(counts[k, a])
        rows[[length(rows) + 1L]] <- data.frame(
          class = c, occasion = if (pooled) NA_integer_ else g[1], from = k,
          n_expected = m, pull = (a_row / (m + a_row)) * (1 - 1 / Ka))
      }
    }
  }
  if (!length(rows)) return(NULL)
  out <- do.call(rbind, rows)
  if (C == 1L) out$class <- NULL
  out
}

# The threshold is a reporting-precision choice: above it the prior can move a
# transition probability by more than five percentage points, which is more than
# the precision such probabilities are reported to. It is a calibrated rule of
# thumb rather than a sharp boundary - it was checked against the risk of the
# prior on sparse rows, where it fires while alpha = 1 costs 8-20% against a
# smaller prior and goes quiet as that penalty falls to a few percent - so it is
# never presented as a verdict on the fit.
.lta_smoothing_tol <- 0.05

# The worst row, as a phrase both the warning and the printer can use.
.lta_worst_smoothing_row <- function(influence) {
  if (is.null(influence) || !nrow(influence)) return(NULL)
  w <- influence[which.max(influence$pull), ]
  where <- sprintf("transitions out of status %d", w$from)
  if (!is.na(w$occasion)) where <- sprintf("%s at occasion %d", where, w$occasion)
  if (!is.null(w$class))  where <- sprintf("%s in class %d", where, w$class)
  list(pull = w$pull, n_expected = w$n_expected, where = where)
}

.warn_smoothing_influence <- function(influence, smoothing) {
  w <- .lta_worst_smoothing_row(influence)
  if (is.null(w) || w$pull <= .lta_smoothing_tol) return(invisible(NULL))

  msg <- sprintf(paste0(
    "The transition prior is carrying more than %d%% of some rows: the largest ",
    "effect is on %s, where %.1f cases are expected and `smoothing = %s` can ",
    "move a transition probability by up to %.2f. Those transitions rest partly ",
    "on the prior rather than on the sample, so read them as indicative. ",
    "Reporting them at face value overstates how much the data say about that ",
    "row; `smoothing = %s` reduces the pull, and pooling the occasions with ",
    "`transition_invariance = \"full\"` removes it where the transitions can be ",
    "assumed constant over time."),
    round(100 * .lta_smoothing_tol), w$where, w$n_expected,
    format(smoothing), w$pull, format(smoothing / 2))

  warning(structure(class = c("mixtureEM_smoothing", "warning", "condition"),
                    list(message = msg, call = NULL)))
  invisible(NULL)
}

.lta_metrics <- function(state) {
  ll <- state$loglik
  p  <- state$n_params
  n  <- state$n_eff %||% sum(state$weights_vec)

  # Relative entropy over all occasions: a status assignment is made at every
  # occasion, so the normalising constant counts n * T classifications.
  Tn  <- state$n_times
  abs_ent_by_occasion <- vapply(state$gamma, function(g)
    sum(state$weights_vec * (-g * log(g + 1e-15))), numeric(1))
  abs_ent <- sum(abs_ent_by_occasion)
  # Relative entropy of the joint status path: one assignment per case over
  # the K^T possible paths, so the normalising constant is n * log(K^T) =
  # n * T * log K. The numerator is the path entropy accumulated in
  # .lta_em(), not the sum of the per-occasion marginal entropies -- the
  # latter is always larger and is not the entropy of any single
  # classification.
  ent <- relative_entropy(state$abs_ent_path %||% abs_ent, n * Tn,
                          state$n_statuses)
  # Per-occasion relative entropy, normalised by n rather than n * T, on the
  # log K normaliser; `?fit_lta` gives the conversion to the
  # estimated-proportions normaliser.
  entropy_by_occasion <- vapply(abs_ent_by_occasion, relative_entropy,
                                numeric(1), n_samples = n,
                                n_classes = state$n_statuses)

  # With classes above the chain there are two latent variables and two
  # separations to report: one
  # classification per case for the class, one per case per occasion for the
  # status. They are not comparable and are not combined.
  class_ent <- NULL
  if ((state$n_classes %||% 1L) > 1L && !is.null(state$class_posterior)) {
    P <- state$class_posterior
    class_ent <- relative_entropy(
      sum(state$weights_vec * rowSums(-P * log(P + 1e-15))),
      n, state$n_classes)
  }

  bic <- -2 * ll + log(n) * p
  list(ll = ll, n_params = p,
       aic   = -2 * ll + 2 * p,
       bic   = bic,
       caic  = -2 * ll + (log(n) + 1) * p,
       awe   = -2 * ll + 2 * p * (log(n) + 1.5),
       aic3  = -2 * ll + 3 * p,
       icl   = bic + 2 * abs_ent,
       sabic = -2 * ll + log((n + 2) / 24) * p,
       entropy = ent,
       entropy_by_occasion = entropy_by_occasion,
       class_entropy = class_ent,
       n_eff = n)
}

# Two classes whose chains have converged on each other describe one process
# twice, and the extra parameters are then bought with nothing. This is the
# degenerate optimum a free mixture latent Markov model falls into when the
# data cannot support it - single-indicator designs land there even with
# hundreds of random starts - so it is worth saying out loud rather
# than leaving in the parameter count.
.lta_collapsed_classes <- function(state, tol = 1e-3) {
  C <- state$n_classes %||% 1L
  if (C < 2L) return(NULL)
  flat <- function(c) c(state$delta_c[[c]], unlist(state$tau_c[[c]]))
  pairs <- list()
  for (b in seq_len(C)) for (a in seq_len(b - 1L))
    if (max(abs(flat(a) - flat(b))) < tol)
      pairs[[length(pairs) + 1L]] <- c(a, b)
  if (!length(pairs)) return(NULL)
  do.call(rbind, pairs)
}

# Order statuses by decreasing Time 1 prevalence. A single permutation applies
# to delta, to the rows AND columns of every transition matrix, to the
# measurement parameters, and to the posteriors.
.sort_lta_statuses <- function(state) {
  K <- state$n_statuses
  C <- state$n_classes %||% 1L
  if (K <= 1L) return(state)

  # One permutation for every class: the measurement model is shared, so a
  # status means the same thing in each class and they must be relabelled
  # together. The ordering is by Time 1 prevalence in the mixture as a whole.
  weight <- if (C == 1L) 1 else state$class_weights
  delta1 <- Reduce(`+`, Map(function(d, w) d * w, state$delta_c, weight))
  # Statuses tied over occasions on different cells are not interchangeable:
  # each set of statuses tied the same way is sorted among itself, so a status
  # the user named as tied keeps a tied number (one set when nothing is tied).
  ord <- seq_len(K)
  for (s in .lta_exchangeable_statuses(state))
    ord[s] <- s[order(delta1[s], decreasing = TRUE)]
  if (identical(ord, seq_len(K))) return(state)

  perm_mats <- function(l) lapply(l, function(m) m[ord, ord, drop = FALSE])
  state$delta_c       <- lapply(state$delta_c, function(d) d[ord])
  state$tau_c         <- lapply(state$tau_c, perm_mats)
  state$tau_allowed_c <- lapply(state$tau_allowed_c, perm_mats)
  state$gamma <- lapply(state$gamma, function(g) g[, ord, drop = FALSE])
  state$xi    <- perm_mats(state$xi)
  # An outcome on (class, last status) has a row per pair, status fastest
  # (R/lta_distal.R): its rows follow the statuses within each class. Left
  # unpermuted, the outcome's numbers sat on the other status and the fit no
  # longer reproduced its own log-likelihood.
  if (identical(state$mm$distal$on, "both")) {
    rows <- as.vector(outer(ord, (seq_len(C) - 1L) * K, "+"))
    for (nm in c("mean", "var", "prob"))
      if (!is.null(state$mm$distal[[nm]]))
        state$mm$distal[[nm]] <- state$mm$distal[[nm]][rows, , drop = FALSE]
  }
  # A random intercept's own measurement parameters ARE the measurement model;
  # the `pis` permuted below is only their integral over the nodes. Permuting
  # `pis` and leaving them where they were leaves the fit carrying two
  # different models at once, and every reader that recomputes from them
  # disagrees with every reader that does not. Both families are indexed by
  # status in their rows -- `A` for a binary indicator, `theta` for an ordinal
  # one -- and exactly one of the two is set. `L` is indexed by item and
  # `mass`/`Dnode` by node, so neither moves with a status.
  if (!is.null(state$ri)) {
    if (!is.null(state$ri$theta))
      state$ri$theta <- state$ri$theta[ord, , drop = FALSE]
    if (!is.null(state$ri$A))
      state$ri$A <- state$ri$A[ord, , drop = FALSE]
  }
  # `dif$beta` is the second status-indexed quantity outside `pis`, and leaving
  # it unpermuted is the same defect `ri$theta` above was paid for once
  # already: everything a user reads stays right and everything recomputed --
  # the scores, the sandwich, the MLR scaling factor -- is evaluated at a
  # scrambled model. Its other two margins are item and covariate and do not
  # move with a status.
  if (!is.null(state$dif))
    state$dif$beta <- state$dif$beta[ord, , , drop = FALSE]
  if (C > 1L) {
    state$gamma_by_class <- lapply(state$gamma_by_class, function(gl)
      lapply(gl, function(g) g[, ord, drop = FALSE]))
    state$xi_by_class <- lapply(state$xi_by_class, perm_mats)
  }

  # A mixed (`nested`) occasion model keeps its parameters in its sub-models.
  perm_items <- function(sub) {
    if (inherits(sub, "nested")) {
      sub$models <- lapply(sub$models, perm_items)
      return(sub)
    }
    if (inherits(sub, "structured_normal")) return(.lta_cov_permute(sub, ord))
    for (nm in c("pis", "means", "covariances"))
      if (!is.null(sub$parameters[[nm]]))
        sub$parameters[[nm]] <- sub$parameters[[nm]][ord, , drop = FALSE]
    sub
  }
  for (t in seq_along(state$mm$models))
    state$mm$models[[t]] <- perm_items(state$mm$models[[t]])
  .lta_pack(state)
}

# ------------------------------------------------------------------------------
# Standard errors
# ------------------------------------------------------------------------------
#
# By the Fisher identity the score of the observed-data log-likelihood equals the
# expectation of the complete-data score given the data, so the E-step quantities
# already computed give each case's score directly. Their sum is the gradient,
# and differencing it gives the observed information; their outer product is the
# sandwich's meat. Parameters are taken on their multinomial-logit scale (last
# category anchored), which is where the normal approximation behaves; standard
# errors for the probabilities themselves follow by the delta method.
#
# `alpha` is the fit's `smoothing`, which the curvature of the objective needs.
# `se` on fit_lta() and fit_joint_classes(), read into the value the code
# below works with: TRUE (the observed information), FALSE or "robust".
# "hessian" names the default, as `se` does on the cross-sectional fits.
.lta_se_arg <- function(se) {
  if (identical(se, "hessian")) return(TRUE)
  if (isTRUE(se) || identical(se, FALSE) || identical(se, "robust")) return(se)
  stop("`se` must be TRUE (or \"hessian\"), \"robust\" or FALSE.",
       call. = FALSE)
}

.lta_standard_errors <- function(state, X, robust = FALSE, step1 = NULL,
                                 alpha = 0, n_cores = 1L, opg = FALSE) {
  # An outcome on the chain class: the score blocks are the rest of the
  # model's, the outcome's appended below with the whole vector's curvature.
  sc <- .lta_score_matrix(if (.lta_distal_chain(state)) {
    st <- state; st$mm$distal <- NULL; st } else state, X)
  if (is.null(sc)) return(NULL)
  S <- sc$S; blocks <- sc$blocks; conditional <- sc$conditional
  w <- state$weights_vec

  # A three-step fit with a distal outcome: the score matrix covers the
  # structural block only, so the variance is the inverse observed information
  # over the whole packed vector, the outcome's blocks appended. This is the
  # uncorrected variance; the three-step correction replaces it afterwards
  # (.lta_threestep_attach_vcov(), R/lta_threestep.R).
  if (!is.null(state$mm$distal)) {
    layout <- .lta_par_layout(state)
    par    <- .lta_par_pack(state, layout)
    n_d    <- .lta_distal_n_params(state$mm$distal)
    if (length(par) != ncol(S) + n_d) return(NULL)
    # An outcome on the chain class is part of a one-step fit whose objective
    # carries the priors, so its curvature is that objective's, Hd + Hp, the
    # package's default for every other one-step LTA (below); the prior off,
    # it is the plain observed information. Step 3's outcome has no prior.
    chain_d <- .lta_distal_chain(state)
    marg <- if (chain_d) tryCatch(.lta_prior_marginals(state, X),
                                  error = function(e) NULL)
    prior_at <- function(v) {
      if (!chain_d) return(0)
      lp <- .lta_log_prior(.lta_par_unpack(v, state, layout), X, alpha, marg)
      if (is.na(lp)) 0 else lp
    }
    H <- .step1_fd_hessian(
      function(v) sum(w * .lta_ll_case(state, X, v, layout)) + prior_at(v),
      par)
    V <- .psd_pinv(-H)
    V <- (V + t(V)) / 2
    pos <- ncol(S)
    for (b in layout[vapply(layout, function(b)
      startsWith(b$kind, "distal_"), logical(1))]) {
      blocks[[length(blocks) + 1L]] <- list(
        cols = pos + seq_len(b$len), probs = NULL, ref = NULL,
        name = sprintf("%s[%s]", b$kind, state$mm$distal$names[b$p]))
      pos <- pos + b$len
    }
    # The Hessian is kept: the three-step's corrected variance needs this
    # very curvature as its H22 (.lta_threestep_vcov()), and on a large
    # sample it is a minute of forward-backward passes.
    return(list(vcov = V, blocks = blocks, prob_se = .lta_prob_se(blocks, V),
                loading_se = NULL, conditional = conditional,
                design_based = FALSE, robust = FALSE, twostep = FALSE,
                twostep_V2 = NULL, method = "Observed information",
                observed_hessian = if (!chain_d) H))
  }

  # The uncentred outer product of the case scores, with the small-sample
  # factor N / (N - 1). It is the sandwich's meat below, and the whole
  # estimator for a model the packing cannot describe.
  n_cases <- state$n_eff %||% length(w)
  info <- (n_cases / max(n_cases - 1, 1)) * (t(S) %*% sweep(S, 1, w, "*"))

  # With a complex survey design the meat is the linearization sandwich's,
  # aggregating the same case-level scores to the primary sampling unit within
  # stratum (compute_survey_B in utils.R).
  meat <- info
  design_based <- FALSE
  if (isTRUE(state$has_survey_design)) {
    m <- tryCatch(
      compute_survey_B(sweep(S, 1, w, "*"), state$strata, state$cluster),
      error = function(e) NULL)
    if (!is.null(m)) {
      meat <- m
      design_based <- TRUE
    }
  }
  # Sampling weights alone make the estimate a pseudo-likelihood one too, so
  # it is measured by the same sandwich with every case its own unit: the
  # meat sum w^2 s s' (.score_meat(), .meat_weights()), not the information
  # sum w s s' the outer-product estimator below reads. Every stepwise route
  # measures a weights-only step this way, and so does the cross-sectional
  # fit (.route_design_se()). It is reported as the robust sandwich.
  sampw <- !design_based && !isTRUE(state$has_survey_design) &&
    identical(state$weight_type %||% "sampling", "sampling") && any(w != 1)
  if (sampw && !isTRUE(opg))
    meat <- .score_meat(sweep(S, 1, w, "*"), n = length(w))

  # The fit maximises the log-likelihood plus the priors (`smoothing` on the
  # structural blocks, `bayes_constants` on the items), so the curvature that
  # describes its sampling spread is that objective's: Ht = Hd + Hp. The
  # default is its inverse, the observed information of the objective the
  # estimate maximises; `robust` is the sandwich Ht^-1 (B - Hn) Ht^-1, whose
  # meat takes the prior's curvature out once more so that it reduces to the
  # default when the data's meat B equals the data's information -Hd. Hn is
  # Hp taken on each parameter's natural scale, which differs from Hp only on
  # a Gaussian item's variances (.lta_penalised_hessian() below); and a
  # survey design gets the same sandwich with the linearized meat. With every
  # prior off, Hp = 0 and these are the plain observed information and the
  # textbook sandwich.
  #
  # A model the packing cannot describe (nominal, count or mixed items, and
  # the three-step's fixed emission before its own variance replaces this one)
  # keeps the outer-product estimator, with the survey meat when there is a
  # design. `method` says which estimator was used.
  #
  # A two-step fit's variance (below) replaces every block of the one formed
  # here, so it is taken first and the curvature is formed only if it declines.
  ts <- if (!is.null(step1) && !isTRUE(robust))
    tryCatch(.lta_twostep_vcov(state, X, step1, alpha, n_cores),
             error = function(e) NULL)
  if (!is.null(ts) && ncol(S) != length(ts$idx1) + length(ts$idx2)) ts <- NULL
  robust_used <- FALSE
  V_model <- NULL
  Hn_fit <- NULL
  H <- if (is.null(ts) && .lta_par_packable(state))
    tryCatch(.lta_penalised_hessian(state, X, alpha, n_cores),
             error = function(e) NULL)
  if (!is.null(ts)) {
    V <- NULL; v_method <- NULL
  } else if (!is.null(H) && nrow(H$Ht) == ncol(S)) {
    Ai <- .psd_pinv(-H$Ht)
    Ai <- (Ai + t(Ai)) / 2
    # `opg` (measurement_estimates(se = "opg")): the inverse of the meat
    # alone, the prior's natural-scale curvature added as in the sandwich, so
    # that it too reduces to the observed information when the model holds.
    V  <- if (isTRUE(opg)) .psd_pinv(meat - H$Hn)
      else if (isTRUE(robust) || design_based || sampw)
      Ai %*% (meat - H$Hn) %*% Ai else Ai
    V  <- (V + t(V)) / 2
    if (!all(is.finite(V))) H <- NULL
    # The model-based matrix a sandwich is built around, kept for the
    # step-1 term of an outcome added later (.lta_frozen_vcov()): the bread
    # of step 1's own sandwich, rebuilt there with the step's own meat.
    if (!is.null(H) && !isTRUE(opg) && (isTRUE(robust) || design_based || sampw))
      V_model <- Ai
    # And the prior's natural-scale curvature that meat is taken against, so
    # that step 1's own sandwich can be rebuilt from this fit's case scores
    # under a design or sampling weights (.lta_frozen_prior_hessian()).
    if (!is.null(H)) Hn_fit <- H$Hn
  } else H <- NULL
  if (!is.null(H) && isTRUE(opg)) {
    v_method <- "Outer product of the case scores"
  } else if (!is.null(H)) {
    robust_used <- isTRUE(robust) || sampw
    v_method <- if (design_based)
      "Survey-linearized sandwich around the observed information"
    else if (robust_used) "Robust sandwich around the observed information"
    else "Observed information"
  } else if (is.null(ts)) {
    V <- tryCatch(.pinv_scaled(info), error = function(e) NULL)
    if (is.null(V)) return(NULL)
    if (design_based || sampw) V <- V %*% meat %*% V
    robust_used <- sampw
    v_method <- if (design_based)
      "Survey-linearized sandwich around the outer product of the case scores"
    else if (sampw) "Robust sandwich around the outer product of the case scores"
    else "Outer product of the case scores"
  }

  # The two-step estimator's own variance, when this is a two-step fit and the
  # step-one fit it froze is in hand. The structural block gets the pseudo-
  # maximum-likelihood variance of Bakk and Kuha (2018, eq. 5); the measurement
  # block gets the step-one fit's own sampling variance, which is what the
  # uncertainty in those parameters actually is under this estimator, since
  # step two never moved them. The two blocks were estimated in sequence and
  # the covariance between them is not estimated here, so it is reported as
  # zero rather than left at a number describing a joint fit that was not made.
  # This runs before the delta method below, so the probability-scale standard
  # errors and the loading standard errors are read off the same matrix.
  #
  # `robust` is left alone: there the caller has asked for the sandwich on the
  # case-level scores, which is the step-two-only estimator with a different
  # bread, and the cross-sectional two-step's `se = "robust"` makes the same
  # choice for the same reason.
  twostep_used <- FALSE
  twostep_V2 <- NULL
  # Under a design or sampling weights each step is measured by its own
  # sandwich (.lta_twostep_design(), R/twostep_variance.R).
  if (!is.null(ts) && (design_based ||
                       (identical(state$weight_type %||% "sampling", "sampling") &&
                          any(w != 1))))
    ts <- .lta_twostep_design(ts, state, X, S, w, step1, design_based, alpha,
                              n_cores)
  if (!is.null(ts)) {
    V <- matrix(0, ncol(S), ncol(S))
    V[ts$idx2, ts$idx2] <- ts$V
    V[ts$idx1, ts$idx1] <- ts$S11
    twostep_used <- TRUE
    twostep_V2   <- ts$V2
    v_method     <- ts$method
  }

  # The paper's headline estimate is the RI loading with its standard error
  # (`### 14.5`); surface it as a plain R x M matrix keyed the same way
  # `state$ri$L` already is, rather than making a caller parse block-name
  # strings. Raw numbers only -- formatted reporting is a later slice's job.
  loading_se <- NULL
  if (!is.null(state$ri) && .lta_ri_loading_free(state)) {
    n_items    <- nrow(state$ri$L)
    n_dim      <- ncol(state$ri$Dnode)
    loading_se <- matrix(NA_real_, n_items, n_dim)
    for (b in blocks) {
      m <- regmatches(b$name, regexec("^lambda\\[item (\\d+)\\]$", b$name))[[1]]
      if (length(m) == 2L)
        loading_se[as.integer(m[2]), ] <- sqrt(pmax(diag(V)[b$cols], 0))
    }
  }

  prob_se <- .lta_prob_se(blocks, V)

  list(vcov = V, blocks = blocks, prob_se = prob_se, loading_se = loading_se,
       conditional = conditional, design_based = design_based,
       robust = robust_used, twostep = twostep_used, twostep_V2 = twostep_V2,
       method = v_method, vcov_model = V_model,
       prior_hessian = if (!is.null(H)) Hn_fit)
}

# The curvature of the objective a fit maximises, on the packed vector:
# Hd, the log-likelihood's, by central differences of its analytic gradient
# (the case scores summed under the case weights) -- 2p score passes, where
# differencing the log-likelihood itself would take 2p(p + 1) -- and Hp, the
# prior's, the same way from the penalty's analytic gradient
# (.lta_prior_hessian_grad()), or, where that gradient does not describe the
# prior, by differences of .lta_log_prior(). A prior that cannot be written
# down (NA) contributes nothing, the convention of the three-step's variance.
.lta_penalised_hessian <- function(state, X, alpha, n_cores = 1L) {
  force(X)  # a promise would carry its caller's frame to the workers
  layout <- .lta_par_layout(state)
  par    <- .lta_par_pack(state, layout)
  w      <- state$weights_vec
  # The scores read the coefficients, never a covariate model's case-averaged
  # tables, so those are not rebuilt at each of the 2p points.
  # A step in a measurement parameter leaves the initial-status and transition
  # tables where they are, so those columns read the tables built once here
  # rather than rebuilding them at both of their points: on a 40,000-case
  # covariate LTA the tables were a third of a score pass. The same numbers.
  kinds <- rep(vapply(layout, `[[`, "", "kind"),
               vapply(layout, function(b) as.integer(b$len), integer(1)))
  chain <- kinds %in% c("class", "delta", "delta_beta", "tau", "tau_beta")
  use_tables <- (state$n_classes %||% 1L) == 1L && is.null(state$ri) &&
    !all(chain) && length(kinds) == length(par)
  build_tables <- function() {
    st0 <- .lta_par_unpack(par, state, layout, average = FALSE)
    list(delta = .lta_log_delta(st0, FALSE), tau = .lta_log_tau(st0, FALSE))
  }
  # Louis's identity, where it covers the model (R/lta_louis.R): one
  # forward-backward pass in place of 2p, the same matrix to the differencing
  # error.
  Hd <- .lta_louis_hessian(state, X)
  tables <- NULL
  grad_at <- function(p, tb = NULL)
    .lta_score_matrix(.lta_par_unpack(p, state, layout, average = FALSE), X,
                      weights = w, tables = tb)$S[1L, ]
  column <- function(j) {
    h <- 1e-5 * max(1, abs(par[j]))
    e <- numeric(length(par)); e[j] <- h
    tb <- if (!is.null(tables) && !chain[j]) tables
    (grad_at(par + e, tb) - grad_at(par - e, tb)) / (2 * h)
  }
  # The 2p score passes are independent, and on a large sample they are most
  # of a fit's time (a 40,000-case covariate LTA: 8 of 13 s, one core), so
  # with workers they run on them, one chunk of columns per worker so the
  # data travels once to each. Every column is the same arithmetic wherever
  # it runs, so the matrix is identical to the sequential one. A small
  # sample stays sequential: there the pool costs more than it saves.
  n_cores <- min(suppressWarnings(as.integer(n_cores))[1L], length(par))
  if (is.na(n_cores)) n_cores <- 1L
  #
  # The columns are dealt to the workers in turn rather than cut into
  # consecutive runs: the regression columns come first in the packing and
  # cost more (they rebuild the tables), so consecutive runs gave one worker
  # all of them. And the state travels without its copies of the data and the
  # posteriors, which no score pass reads: on the 40,000-case model they were
  # most of what each worker was sent. Each worker builds the tables for
  # itself, which costs less than sending them. (The fields are dropped from
  # `state` itself, since a copy would travel too; nothing below reads them.)
  if (is.null(Hd)) Hd <- if (n_cores > 1L && length(w) * length(par) >= 1e5) {
    state[c("data", "gamma", "ll_case")] <- list(NULL)
    chunks <- split(seq_along(par), (seq_along(par) - 1L) %% n_cores)
    cols <- .par_lapply(chunks, function(js) {
      if (use_tables) tables <<- build_tables()
      lapply(js, column)
    }, n_cores = n_cores)
    H <- do.call(cbind, unlist(cols, recursive = FALSE))
    H[, order(unlist(chunks, use.names = FALSE)), drop = FALSE]
  } else {
    if (use_tables) tables <- build_tables()
    vapply(seq_along(par), column, numeric(length(par)))
  }
  Hd <- (Hd + t(Hd)) / 2

  marg <- if (is.null(state$ri))
    tryCatch(.lta_prior_marginals(state, X), error = function(e) NULL)
  lp <- function(p) .lta_log_prior(.lta_par_unpack(p, state, layout,
                                                   average = FALSE),
                                   X, alpha, marg)
  # A prior that is zero everywhere has zero curvature; differencing it costs
  # 2p(p + 1) evaluations for nothing.
  no_prior <- .lta_prior_is_zero(state, alpha) || is.na(lp(par))
  Hp <- if (no_prior) matrix(0, length(par), length(par)) else
    .lta_prior_hessian_grad(state, X, layout, par, alpha, lp) %||%
      .step1_fd_hessian(lp, par, .fd_hessian_step)

  # Hn, the prior's curvature as the sandwich's meat takes it: on each
  # parameter's natural scale, as in .reported_vcov() (R/gmm_se.R). Logits
  # are natural already; for a Gaussian item's variance it is the precision
  # 1/v, on which the variance prior's curvature does not depend on the data,
  # carried back linearly. On the log-sd packing that is Hp plus twice the
  # prior's gradient on each log-sd coordinate.
  Hn  <- Hp
  if (!no_prior) {
    end <- cumsum(vapply(layout, function(b) as.numeric(b$len), numeric(1)))
    for (i in which(vapply(layout, `[[`, "", "kind") == "log_sd")) {
      for (j in end[i] - layout[[i]]$len + seq_len(layout[[i]]$len)) {
        h <- 1e-5 * max(1, abs(par[j]))
        a <- par; a[j] <- a[j] + h
        b <- par; b[j] <- b[j] - h
        Hn[j, j] <- Hn[j, j] + 2 * (lp(a) - lp(b)) / (2 * h)
      }
    }
  }
  list(Hd = Hd, Hp = Hp, Ht = Hd + Hp, Hn = Hn)
}

# The prior's curvature by central differences of .lta_penalty()'s analytic
# gradient: 2p evaluations of the penalty, where differencing the log-prior
# itself takes 2p(p + 1), each of which reprices every item over the whole
# sample (a 50,000-case joint model: 47 s of a 95 s fit, RECORDS "0.8-1
# slice 1 graded"). Used only where the penalty is the prior: same value at
# the fit and one gradient entry per packed coordinate; anything else (a
# random intercept, whose penalty prices the value on its alpha blocks only,
# or a block the penalty does not price) returns NULL and the caller
# differences the log-prior as before. The two agree to the differencing
# error of the old route.
.lta_prior_hessian_grad <- function(state, X, layout, par, alpha, lp) {
  if (!is.null(state$ri)) return(NULL)
  pen <- function(p) tryCatch(
    .lta_penalty(.lta_par_unpack(p, state, layout, average = FALSE), X,
                 layout, alpha), error = function(e) NULL)
  p0 <- pen(par)
  if (is.null(p0) || length(p0$gradient) != length(par)) return(NULL)
  v0 <- lp(par)
  if (!is.finite(v0) || abs(p0$value - v0) > 1e-8 * max(1, abs(v0)))
    return(NULL)
  H <- vapply(seq_along(par), function(j) {
    h <- 1e-5 * max(1, abs(par[j]))
    e <- numeric(length(par)); e[j] <- h
    (pen(par + e)$gradient - pen(par - e)$gradient) / (2 * h)
  }, numeric(length(par)))
  (H + t(H)) / 2
}

# Delta method onto the probability scale. For a multinomial logit with the
# reference category anchored, d p_l / d eta_m = p_l (1{l = m} - p_m), so the
# covariance of the whole probability vector - reference category included -
# is G V_block G'. Shared with the three-step, which replaces `V` after the
# fact (R/lta_threestep.R).
.lta_prob_se <- function(blocks, V) {
  prob_se <- list()
  for (b in blocks) {
    if (is.null(b$probs)) next
    p  <- b$probs
    Kp <- length(p)
    G  <- matrix(0, Kp, length(b$ref))
    for (m in seq_along(b$ref))
      G[, m] <- p * ((seq_len(Kp) == b$ref[m]) - p[b$ref[m]])
    Vb <- V[b$cols, b$cols, drop = FALSE]
    prob_se[[b$name]] <- sqrt(pmax(diag(G %*% Vb %*% t(G)), 0))
  }
  prob_se
}

# Where the score blocks below are the right ones. Both `.lta_standard_errors()`
# and the L-BFGS refinement in R/lta_core.R read this, so the parameterisation
# one of them trusts cannot drift away from the parameterisation the other
# trusts.
#
# A mixture over chains adds a class-membership block and makes every other
# score class-conditional; both are below, licensed by the Fisher identity
# (Louis, 1982): the gradient of a mixture's observed-data log-likelihood is
# the posterior-class-weighted sum of the gradients of its complete-data
# (class-conditional) log-likelihoods, so every single-chain score is simply
# scaled by the case's posterior probability of that class. Covariate models
# replace delta and tau with case-level regressions (`delta_beta`/`tau_beta`);
# the score of that multinomial logit is the same (observed - predicted)
# residual, now weighted by the covariate row instead of read off a fixed
# probability vector, which is what the "_beta" blocks below compute. `C > 1`
# and covariates are mutually exclusive in `fit_lta()`, so the two never have
# to compose with each other.
# Which items are held equal across occasions. Read off the measurement model,
# which carries the constraint from the moment fit_lta() builds it, NOT off
# `state$longitudinal`, which fit_lta() attaches only once the search is over.
# The refinement runs *during* the search, and reading the empty slot there
# made it treat every item as free: it then bought log-likelihood by breaking
# the invariance restriction the model is defined by, and the next EM step
# re-imposed the restriction and took it straight back.
.lta_invariant_items <- function(state) {
  state$mm$invariant_items %||% state$longitudinal$invariant_items %||%
    integer(0)
}

# The (occasions, statuses) groups sharing one parameter vector for item j
# (.blocks_item_groups(), R/time_blocks.R): one group for an invariant item,
# one per occasion for a free one, and a mix for an item tied for some
# statuses only. Every reader that walks an item's free parameters walks these.
.lta_item_groups <- function(state, j) .blocks_item_groups(state$mm, j)

# Sets of statuses whose labels can be exchanged: statuses tied over the same
# occasions on the same items. All K together when nothing is tied by status.
.lta_exchangeable_statuses <- function(state)
  .blocks_exchangeable(state$mm, state$n_statuses)

# A constraint table on a latent transition model: label rows that hold one
# item's parameters for one status equal across some occasions (`block` names
# the occasion, by number or label). Each label is one item and one status;
# fixed values and ties across items or statuses are not available on
# occasions. Continuous items: a label on the means alone leaves the variances
# free at each occasion; a variance tie needs the means tied over the same
# occasions. Returns per-item tie requests for .status_groups_build().
# `w` (.tie_words()) words the messages for the model the table is on: the
# same table ties classes across occasions in a repeated-measures model.
.lta_constraint_ties <- function(cn, item_names, K, Tn, time_labels,
                                 measurement, w = .tie_words("status")) {
  if (!is.data.frame(cn) || !nrow(cn))
    stop("`constraints` must be a data frame with columns `block` (the ",
         "occasion), `item`, `class`", w$class_note, " and `label`.", call. = FALSE)
  miss <- setdiff(c("block", "item", "class", "label"), names(cn))
  if (length(miss))
    stop(sprintf("`constraints` on a %s needs the column%s %s.", w$model,
                 if (length(miss) > 1L) "s" else "",
                 paste0("`", miss, "`", collapse = ", ")), call. = FALSE)
  if ("value" %in% names(cn) && any(!is.na(cn$value)))
    stop("Fixed values (`value`) are not available on a ", w$model, "'s ",
         "items yet; `constraints` here holds equalities across ",
         "occasions (`label`).", call. = FALSE)
  if (anyNA(cn$label))
    stop("Every row of `constraints` needs a `label`.", call. = FALSE)
  cont <- identical(measurement, "continuous")
  par <- if ("parameter" %in% names(cn)) as.character(cn$parameter) else
    rep(NA_character_, nrow(cn))
  par[is.na(par)] <- if (cont) "both" else "probability"
  ok_par <- if (cont) c("mean", "variance", "both") else "probability"
  if (any(!par %in% ok_par))
    stop(sprintf("`parameter` here is %s.", paste0("\"", setdiff(ok_par, "both"),
                                                   "\"", collapse = " or ")),
         call. = FALSE)
  occ <- if (is.numeric(cn$block)) as.integer(cn$block) else {
    b <- match(as.character(cn$block), time_labels)
    b[is.na(b)] <- suppressWarnings(as.integer(as.character(cn$block)[is.na(b)]))
    b
  }
  if (anyNA(occ) || any(occ < 1L | occ > Tn))
    stop(sprintf("`block` must name an occasion (1 to %d or its label).", Tn),
         call. = FALSE)
  j <- if (is.numeric(cn$item)) as.integer(cn$item) else
    match(as.character(cn$item), item_names)
  if (anyNA(j) || any(j < 1L | j > length(item_names)))
    stop("`item` must name an item of one occasion (e.g. \"",
         item_names[1], "\"), by name or position.", call. = FALSE)
  k <- suppressWarnings(as.integer(cn$class))
  if (anyNA(k) || any(k < 1L | k > K))
    stop(sprintf("`class` must be a %s number between 1 and %d.", w$unit, K),
         call. = FALSE)
  key <- paste(j, k)
  cells <- list()
  for (L in unique(cn$label)) {
    i <- which(cn$label == L)
    if (length(unique(key[i])) > 1L || length(unique(par[i])) > 1L)
      stop(sprintf(paste0("Label \"%s\" in `constraints` ties different items, ",
                          "%s or parameters; on occasions a label ties one ",
                          "item's parameter for one %s across occasions."), L,
                   w$units, w$unit),
           call. = FALSE)
    if (length(unique(occ[i])) < 2L)
      stop(sprintf("Label \"%s\" names a single occasion; it ties nothing.", L),
           call. = FALSE)
    cells[[length(cells) + 1L]] <- list(j = j[i[1]], k = k[i[1]],
                                        par = par[i[1]], occ = sort(unique(occ[i])))
  }
  ties <- vector("list", length(item_names))
  for (key_jk in unique(vapply(cells, function(x) paste(x$j, x$k), ""))) {
    cs <- Filter(function(x) paste(x$j, x$k) == key_jk, cells)
    pars <- vapply(cs, `[[`, "", "par")
    mean_occ <- Find(function(x) x$par %in% c("mean", "both", "probability"), cs)
    var_occ  <- Find(function(x) x$par %in% c("variance", "both"), cs)
    if (anyDuplicated(pars) || (cont && is.null(mean_occ)) ||
        (!is.null(var_occ) && !identical(var_occ$occ, mean_occ$occ)))
      stop(sprintf(paste0("Item %s, %s %d: a variance held equal across ",
                          "occasions needs its mean held equal over the same ",
                          "occasions, by one label each."),
                   item_names[cs[[1]]$j], w$unit, cs[[1]]$k), call. = FALSE)
    jj <- cs[[1]]$j
    ties[[jj]] <- c(ties[[jj]], list(list(ks = cs[[1]]$k, occ = mean_occ$occ,
                                          means_only = cont && is.null(var_occ))))
  }
  ties
}

.with_status_groups <- function(mm, groups, fixed_cells = NULL) {
  mm$status_groups <- groups
  mm$fixed_cells <- fixed_cells
  mm
}

# `invariant_statuses` (and `invariant_params`) on top of the item-level rule:
# the statuses named are held equal across occasions on the items named in
# `invariant_items` (all items when it is NULL); every other cell is free. An
# item tied for every status ends on the ordinary invariant-item path, so
# naming all statuses is `"partial"` with those items, and naming all items too
# is `"full"`.
.resolve_status_invariance <- function(time_invariance, invariant_items,
                                       invariant_statuses, invariant_params,
                                       item_names, measurement, K, Tn,
                                       constraints = NULL, time_labels = NULL,
                                       w = .tie_words("status")) {
  # Fixed values (R/lta_fixed.R) sit on whatever invariance the rest of the
  # call resolves to; the tie rows, if any, take the path below.
  sp <- .lta_split_constraints(constraints)
  if (!is.null(sp$fixed)) {
    if (identical(w$unit, "class"))
      stop("Fixed values (`value`) are not available on a ", w$model,
           " yet; `constraints` here holds equalities across occasions ",
           "(`label`).", call. = FALSE)
    fixed <- .lta_fixed_cells(sp$fixed, item_names, K, Tn, time_labels,
                              measurement, w)
    out <- .resolve_status_invariance(time_invariance, invariant_items,
                                      invariant_statuses, invariant_params,
                                      item_names, measurement, K, Tn,
                                      sp$ties, time_labels, w)
    .lta_fixed_check_groups(fixed, out, item_names, K, Tn, w)
    out$fixed_cells <- fixed
    out$constraints <- constraints
    return(out)
  }
  if (!is.null(constraints)) {
    if (time_invariance != "partial" || !is.null(invariant_items) ||
        !is.null(invariant_statuses) || !is.null(invariant_params))
      stop("`constraints` on a ", w$model, " says itself which ",
           "cells are equal across occasions: use it with ",
           "`measurement_invariance = \"partial\"` and without ",
           "`invariant_items`, `", w$arg, "` or `invariant_params`.",
           call. = FALSE)
    if (is.list(measurement))
      stop("`constraints` is not available yet for a mixed measurement block.",
           call. = FALSE)
    ties <- .lta_constraint_ties(constraints, item_names, K, Tn, time_labels,
                                 measurement, w)
    b <- .status_groups_build(ties, K, length(item_names), Tn)
    st <- sort(unique(unlist(lapply(ties, function(r)
      unlist(lapply(r, `[[`, "ks"))))))
    means_only <- any(unlist(lapply(ties, function(r)
      vapply(r, function(x) isTRUE(x$means_only), logical(1)))))
    return(list(invariant_items = sort(b$whole), status_groups = b$groups,
                invariant_statuses = st,
                invariant_params = if (means_only) "means",
                constraints = constraints))
  }
  if (is.null(invariant_statuses)) {
    if (!is.null(invariant_params))
      stop("`invariant_params` says which parameters of the ", w$units, " in ",
           "`", w$arg, "` are held equal; give `", w$arg, "` too.",
           call. = FALSE)
    out <- .resolve_invariance(time_invariance, invariant_items, item_names,
                               measurement)
    return(c(out, list(status_groups = NULL, invariant_statuses = NULL,
                       invariant_params = NULL)))
  }
  if (time_invariance != "partial")
    stop("`", w$arg, "` needs `measurement_invariance = \"partial\"`.",
         call. = FALSE)
  if (is.list(measurement))
    stop("`", w$arg, "` is not available yet for a mixed measurement ",
         "block; tie whole items with `invariant_items` instead.", call. = FALSE)
  st <- suppressWarnings(as.integer(invariant_statuses))
  if (anyNA(st) || any(st < 1L | st > K) || any(st != invariant_statuses))
    stop(sprintf("`%s` must be %s numbers between 1 and %d.", w$arg, w$unit,
                 K), call. = FALSE)
  st <- sort(unique(st))
  J  <- length(item_names)
  items <- if (is.null(invariant_items)) seq_len(J) else
    .resolve_invariance("partial", invariant_items, item_names,
                        measurement)$invariant_items
  params <- c("means", "covariances")
  if (!is.null(invariant_params)) {
    if (!identical(measurement, "continuous"))
      stop("`invariant_params` applies to continuous items only; a ",
           "categorical item's probabilities are one parameter vector.",
           call. = FALSE)
    bad <- setdiff(invariant_params, params)
    if (length(bad))
      stop("`invariant_params` takes \"means\" and/or \"covariances\" ",
           "(the variances).", call. = FALSE)
    if (!"means" %in% invariant_params)
      stop("Holding a ", w$unit, "'s variances equal across occasions while its ",
           "means move is not available; use `invariant_params = \"means\"` ",
           "or both.", call. = FALSE)
    params <- intersect(params, invariant_params)
  }
  means_only <- identical(params, "means")
  ties <- vector("list", J)
  for (j in items)
    ties[[j]] <- list(list(ks = st, occ = seq_len(Tn), means_only = means_only))
  b <- .status_groups_build(ties, K, J, Tn)
  list(invariant_items = sort(b$whole), status_groups = b$groups,
       invariant_statuses = st,
       invariant_params = if (identical(measurement, "continuous")) params)
}

# The words a status-level tie's messages use: a latent transition model ties
# statuses, a repeated-measures model classes.
.tie_words <- function(noun = c("status", "class")) {
  if (match.arg(noun) == "status")
    list(model = "latent transition model", unit = "status", units = "statuses",
         arg = "invariant_statuses", class_note = " (the status)")
  else
    list(model = "repeated-measures model", unit = "class", units = "classes",
         arg = "invariant_classes", class_note = "")
}

.lta_scores_supported <- function(state, shared_ok = FALSE) {
  if (state$n_statuses < 2L || state$n_times < 2L) return(FALSE)
  # The transition-free model ties every row of an occasion's matrix to one
  # shared vector, and the packed vector below still describes K free rows, so
  # a Jacobian read off it would describe a model that was not fitted. Refusing
  # here is the single gate on the score matrix, the L-BFGS polish,
  # .lta_par_layout() and everything built on it, so this fit reports no
  # standard errors at all rather than wrong ones. Teaching the packing a
  # shared-row block is R5's W6, which is where step-1 uncertainty is needed.
  #
  # `shared_ok` is for a caller that maps the shared rows onto one free vector
  # per occasion itself (.qn_lta_reduction(), R/qn_finish.R) and reads the
  # per-row scores only to fold them. With a transition regression the
  # origin-free design has one row per occasion to begin with. Both were
  # checked against central differences of .lta_ll_case() to 4e-8.
  # `tau_regression_se` is that second case asked for by the standard errors
  # alone (fit_lta(), the joint model with no association): set on the copy
  # the variance is computed from, so the polish and the search never see it.
  if (isTRUE(state$tau_independent) && !shared_ok &&
      !(isTRUE(state$tau_regression_se) && !is.null(state$tau_beta)))
    return(FALSE)
  # The multi-class branch of `.lta_score_matrix()` now runs
  # `.lta_ri_e_step()` per the RI arm above, populating `ri_G` / `ri_pq` for
  # the measurement blocks, so a multi-class RI fit needs no guard here.
  # A tied initial-status distribution is handled by .lta_par_layout()/
  # .lta_par_pack()/.lta_par_unpack() collapsing the C class-level delta
  # blocks into one shared block, so the Jacobian below describes the model
  # actually fitted rather than treating shared numbers as independent.
  TRUE
}

# The measurement families whose parameters the score blocks actually cover.
# `.lta_standard_errors()` does not need this: where the family is not one of
# these it reports delta and tau with the measurement model treated as known
# and says so through `conditional`. The refinement does need it, because a
# parameter it cannot differentiate is a parameter it must not move.
#
# A random intercept fit is no longer excluded here (`### 14.15` W8): once
# `.lta_penalty()` grew an RI branch and the box rule stopped clamping
# `lambda`, the polish climbs the same penalised objective EM does for every
# RI shape too. This predicate and `.lta_par_packable()` below now differ
# only in the measurement-family whitelist -- `.lta_par_packable()` is
# wider only for families this whitelist has not yet been taught, not for
# any structural reason -- and are kept separate so a future family addition
# has to decide deliberately whether it supports the polish, not just the
# packing.
.lta_scores_full <- function(state) {
  # The score blocks know nothing of an outcome on the chain class, so a fit
  # with one is left where EM put it rather than polished on a gradient that
  # omits a term (R/lta_distal.R).
  .lta_scores_supported(state) && .lta_families_packable(state) &&
    !.lta_distal_chain(state)
}

# Every item family is one the packing knows. A nominal emission held fixed
# (a three-step's step 3, whose "item" is each occasion's assigned status
# with its classification-error table) stays outside: its variance is the
# three-step's own (R/lta_threestep.R), formed from the structural scores,
# and only estimated nominal items are packed (.lta_family_kind()).
.lta_families_packable <- function(state) {
  fam <- .lta_item_families(state)
  if (isTRUE(state$mm_fixed) &&
      any(fam %in% c("multinoulli", "multinoulli_nan"))) return(FALSE)
  all(fam %in% .lta_packable_families)
}

# The item families the packing, the score matrix and the penalty know.
.lta_packable_families <- c("bernoulli", "bernoulli_nan", "gaussian_diag",
                            "gaussian_diag_nan", "gaussian_unit",
                            "gaussian_unit_nan", "ordinal", "ordinal_nan",
                            "multinoulli", "multinoulli_nan",
                            "structured_normal")

# The flat item families of the occasion model: its own class, or, for a
# mixed (`nested`) occasion model, each sub-model's.
.lta_item_families <- function(state) {
  m <- state$mm$models[[1]]
  if (inherits(m, "nested"))
    return(vapply(m$models, function(x) class(x)[1], ""))
  class(m)[1]
}

# Whether the packed vector describes this model's full free parameter set,
# and therefore whether a finite-difference Hessian on it means anything.
# Wider than `.lta_scores_full()` by exactly the RI case, which `### 14.15`'s
# W2/W3 taught the packing and the likelihood to handle.
#
# The two predicates are deliberately separate. `.lta_scores_full()` is ALSO
# the L-BFGS polish gate (`.lta_refine_lbfgs()`), and the polish additionally
# needs an RI branch in `.lta_penalty()` and a revised box rule. Until that
# has been done, the sandwich may run on an RI fit and the polish may not.
.lta_par_packable <- function(state) {
  if (!.lta_scores_supported(state)) return(FALSE)
  if (!is.null(state$ri)) return(TRUE)
  .lta_families_packable(state)
}

# The n x p matrix of case-level scores, one column per free parameter, on the
# multinomial-logit scale with the last category anchored. Column order is the
# packing order: delta, then the transition rows, then the measurement blocks.
# `.lta_refine_lbfgs()` sums these rows under the case weights to get the
# gradient of the log-likelihood; `.lta_standard_errors()` differences that sum
# for the observed information and takes their outer product for the
# sandwich's meat. Same matrix, every use.
#
# The forward-backward pass is run here rather than read off `state`, so the
# scores describe the parameters currently in `state` even when no E-step has
# been taken at them. At a converged fit the two agree by construction.
#
# With case `weights`, `S` is the 1 x p matrix of the scores summed under them,
# the gradient, for a caller that only ever sums: the ordinal item blocks then
# sum within each response category and the regression blocks take one
# cross-product with their design, so neither forms its n rows, which were
# most of a pass on the ENPOL joint models; every other block is summed as it
# is added.
#
# `tables` is list(delta =, tau =) from .lta_log_delta()/.lta_log_tau() at a
# state with the same initial-status and transition parameters, for a caller
# that moves only the measurement model (.lta_penalised_hessian()); one
# class, no random intercept.
#
# `fb` is list(gamma =, pairwise =, ll =) to use in place of the
# forward-backward pass (one class, no random intercept): a path's indicators
# give the score the case would have on that path (.lta_louis_hessian()).
.lta_score_matrix <- function(state, X, shared_ok = FALSE, measurement = TRUE,
                              weights = NULL, tables = NULL, fb = NULL) {
  K  <- state$n_statuses
  Tn <- state$n_times
  C  <- state$n_classes %||% 1L
  w  <- state$weights_vec
  n  <- nrow(X)
  if (!.lta_scores_supported(state, shared_ok)) return(NULL)

  # A random-intercept fit builds its own per-node emissions in
  # .lta_ri_e_step() below; `logB_fixed` is a frozen finish's (.qn_finish_lta()).
  given_fb <- fb
  logB <- if (is.null(state$ri) && is.null(given_fb))
    .lta_clamp_last(state$logB_fixed %||% .lta_emission_loglik(state$mm, X), state)

  scores <- list(); blocks <- list(); pos <- 0L
  # The rows of a block built summed under `weights`, and `summed`: a block
  # already built that way.
  nr <- if (is.null(weights)) n else 1L
  add_block <- function(s, probs, ref, name, summed = FALSE) {
    if (!is.null(weights) && !summed) s <- matrix(colSums(weights * s), 1L)
    scores[[length(scores) + 1L]] <<- s
    blocks[[length(blocks) + 1L]] <<- list(
      cols = pos + seq_len(ncol(s)), probs = probs, ref = ref, name = name)
    pos <<- pos + ncol(s)
  }
  # A regression's score: the (observed - predicted) residual `R` times the
  # design row, cbind(R[, 1] * Z, R[, 2] * Z, ...), or its sum under
  # `weights`, one cross-product in place of the n rows.
  by_design <- function(R, Z) if (is.null(weights))
    do.call(cbind, lapply(seq_len(ncol(R)), function(d) R[, d] * Z)) else
      matrix(crossprod(Z, weights * R), 1L)

  # One class runs the single chain unchanged: `fb$gamma` is the status
  # posterior directly and `state$tau_allowed` is already the collapsed
  # (non-list) view .lta_pack() maintains for this case.
  ri_G <- NULL
  ri_pq <- NULL
  # The tables the pass below builds, reused by the regression blocks; the
  # random-intercept branch builds none, and the blocks build them then.
  ld_s <- NULL; lt_s <- NULL
  if (C == 1L) {
    if (!is.null(state$ri)) {
      # A random intercept is shared across occasions and items within a
      # case, so a single forward-backward pass on the node-marginalised
      # emission (`logB` above) would drop that within-case correlation.
      # .lta_ri_e_step() already runs the right thing -- one forward-backward
      # per node, mixed by the node posterior -- and returns the same shape
      # a single-class .lta_em() e_step() does, plus the joint
      # node-and-status posterior `G` the measurement block below needs.
      e   <- .lta_ri_e_step(state, X, w)
      fb  <- e$es[[1L]]
      gam <- fb$gamma
      ll  <- e$ll
      ri_G <- e$ri$G
      ri_pq <- e$ri$pq
    } else {
      # .lta_log_delta()/.lta_log_tau() (R/lta_covariates.R) already return
      # the case-varying log-probabilities a covariate model implies, and
      # fall back to the plain broadcast delta/tau otherwise -- the same
      # functions the ordinary E-step calls, so the log-likelihood here needs
      # no branch on whether covariates are present.
      ld_s <- tables$delta %||% .lta_log_delta(state, FALSE)
      lt_s <- tables$tau %||% .lta_log_tau(state, FALSE)
      fb <- given_fb %||% .lta_forward_backward(logB, ld_s, lt_s,
                                                w, keep_pairwise = TRUE)
      gam <- fb$gamma
      ll  <- fb$ll
    }

    fd <- .lta_delta_keep(state); fd <- fd[-length(fd)]
    # A target model's categories in the swapped order (.lta_reg_perm()),
    # matching its packing; NULL is the identity.
    perm_r <- .lta_reg_perm(state)
    if (!is.null(state$delta_beta)) {
      if (!is.null(perm_r)) fd <- perm_r[-length(perm_r)]
      # Ordinary multinomial-logit score, covariate-weighted: the same
      # (observed - predicted) residual as the plain "delta" block below,
      # times the covariate row, which is exactly .fit_mnl()'s own gradient
      # (R/covariate.R) kept at the case level instead of summed. Column
      # order is status k (1..K-1) slow, covariate d fast, matching
      # .lta_par_pack()'s `as.vector(t(B[1:(K-1), ]))`.
      # Over the statuses a case can start in (.lta_delta_keep()), the last
      # of them anchored.
      phat <- .lta_prob(ld_s %||% .lta_log_delta(state, FALSE))
      s <- by_design(gam[[1]][, fd, drop = FALSE] - phat[, fd, drop = FALSE],
                     state$Z_delta)
      # A target model's fixed coefficients have no score column, as they
      # have no place in the packed vector (.lta_par_layout()).
      fr_d <- .lta_block_free(state, "delta_beta")
      if (!is.null(fr_d)) s <- s[, fr_d, drop = FALSE]
      add_block(s, NULL, NULL, "delta_beta", summed = TRUE)
    } else {
      # delta: the score of the multinomial logit is gamma_1[i, k] - delta_k,
      # with the last status anchored.
      add_block(sweep(gam[[1]][, fd, drop = FALSE], 2, state$delta[fd], "-"),
                state$delta, fd, "delta")
    }

    idx <- if (isTRUE(state$tau_homogeneous)) 1L else seq_len(Tn - 1L)
    if (!is.null(state$tau_beta)) {
      # tau_beta: same (observed - predicted) ⊗ covariate-row score as delta
      # above, one block per origin status under "by_origin" (mirroring
      # .lta_mstep_tau_cov()'s by-origin loop, R/lta_covariates.R:139-157) or
      # one block per matrix under "common", summing every origin's
      # contribution into the shared coefficient set (mirroring that
      # function's "common" branch, R/lta_covariates.R:159-183, which stacks
      # every (occasion, origin) row into one .fit_mnl() call for the same
      # reason).
      by_origin <- identical(state$transition_effects, "by_origin")
      lt <- .lta_prob(lt_s %||% .lta_log_tau(state, FALSE))
      # The regression's own destinations, its last one the reference.
      fr_t <- .lta_block_free(state, "tau_beta")
      sub_t <- function(s) if (is.null(fr_t)) s else s[, fr_t, drop = FALSE]
      for (i_mat in idx) {
        ts <- if (isTRUE(state$tau_homogeneous)) seq_len(Tn - 1L) else i_mat
        # Per pair: with a different number of statuses at each occasion the
        # destinations and origins differ by pair (R/lta_unequal.R).
        fr <- .lta_tau_keep(state, i_mat)
        if (!is.null(perm_r)) fr <- fr[perm_r]
        fr <- fr[-length(fr)]; Kf <- length(fr)
        if (by_origin) {
          for (k in seq_len(K)) {
            Zk <- state$Z_tau
            s  <- matrix(0, nr, Kf * ncol(Zk))
            for (tt in ts) {
              phat_k <- lt[[tt]][[k]]
              pk     <- fb$pairwise[[tt]][[k]]
              resid  <- pk[, fr, drop = FALSE] -
                gam[[tt]][, k] * phat_k[, fr, drop = FALSE]
              s <- s + by_design(resid, Zk)
            }
            add_block(sub_t(s), NULL, NULL,
                      sprintf("tau_beta%s[from %d]",
                              if (isTRUE(state$tau_homogeneous)) "" else
                                paste0("(", i_mat, ")"), k), summed = TRUE)
          }
        } else {
          D <- ncol(.lta_tau_design(state, 1L, i_mat))
          s <- matrix(0, nr, Kf * D)
          for (tt in ts) for (k in .lta_tau_origin_keep(state, i_mat)) {
            Zk     <- .lta_tau_design(state, k, tt)
            phat_k <- lt[[tt]][[k]]
            pk     <- fb$pairwise[[tt]][[k]]
            resid  <- pk[, fr, drop = FALSE] -
              gam[[tt]][, k] * phat_k[, fr, drop = FALSE]
            s <- s + by_design(resid, Zk)
          }
          add_block(sub_t(s), NULL, NULL,
                    sprintf("tau_beta%s",
                            if (isTRUE(state$tau_homogeneous)) "" else
                              paste0("(", i_mat, ")")), summed = TRUE)
        }
      }
    } else {
      # tau: xi_i[t, k, l] - gamma_t[i, k] * tau_t[k, l], anchored on the last
      # admissible destination in the row.
      for (i_mat in idx) {
        ts <- if (isTRUE(state$tau_homogeneous)) seq_len(Tn - 1L) else i_mat
        for (k in seq_len(K)) {
          allowed <- which(state$tau_allowed[[i_mat]][k, ])
          if (length(allowed) < 2L) next
          free <- allowed[-length(allowed)]
          s <- matrix(0, n, length(free))
          for (tt in ts) {
            pk <- fb$pairwise[[tt]][[k]]        # n x K: P(S_t = k, S_{t+1} = .)
            s <- s + pk[, free, drop = FALSE] -
              outer(gam[[tt]][, k], state$tau[[i_mat]][k, free])
          }
          add_block(s, state$tau[[i_mat]][k, ], free,
                    sprintf("tau%s[from %d]",
                            if (isTRUE(state$tau_homogeneous)) "" else
                              paste0("(", i_mat, ")"), k))
        }
      }
    }
  } else {
    # Several classes: run the single-chain recursion once per class -- the
    # same shape .lta_em()'s e_step() uses -- combine into the mixture
    # log-likelihood and the posterior class membership, then scale every
    # single-chain score by that posterior. `.lta_mixed_gamma()` (R/lta_core.R)
    # is the same class-mixed status posterior the M-step's measurement update
    # already uses, reused here for exactly the reason it exists there: the
    # measurement model is shared across classes, so its score reads the
    # mixed posterior rather than any one class's own.
    if (!is.null(state$ri)) {
      # Same reason the C == 1 branch above calls this: the random intercept
      # is shared across occasions and items within a case, so a
      # forward-backward on the node-marginalised emission would drop that
      # within-case correlation. .lta_ri_e_step() runs the per-class,
      # per-node double loop the E-step itself now runs, and returns `es`,
      # `post` and `ll` in exactly the shape the plain branch below builds by
      # hand -- its `es[[c]]$gamma` and `$pairwise` are already mixed over
      # nodes -- plus `ri$G` / `ri$pq`, which the measurement blocks need.
      e     <- .lta_ri_e_step(state, X, w)
      es    <- e$es
      post  <- e$post
      ll    <- e$ll
      ri_G  <- e$ri$G
      ri_pq <- e$ri$pq
    } else {
      es <- lapply(seq_len(C), function(c) {
        sub <- .lta_class_state(state, c)
        .lta_forward_backward(logB, log(pmax(sub$delta, 1e-300)),
                              lapply(sub$tau, function(m) log(pmax(m, 1e-300))),
                              w, keep_pairwise = TRUE)
      })
      lp   <- vapply(seq_len(C), function(c) es[[c]]$ll, numeric(n))
      lp   <- sweep(lp, 2, log(pmax(state$class_weights, 1e-300)), "+")
      if (!is.null(state$clamp_class)) lp <- lp + state$clamp_class
      ll   <- logsumexp(lp, MARGIN = 1)
      post <- exp(lp - ll)
    }
    gam  <- .lta_mixed_gamma(list(es = es, post = post), Tn, C)

    # class weights: the score of the mixing-proportion logit is
    # P(class = c | y_i) - pi_c, with the last class anchored -- the same
    # multinomial-logit form as delta below, one level up.
    add_block(sweep(post[, seq_len(C - 1L), drop = FALSE], 2,
                    state$class_weights[seq_len(C - 1L)], "-"),
              state$class_weights, seq_len(C - 1L), "class")

    tied <- isTRUE(state$tie_initial_status)
    if (tied) {
      # Summing the per-class delta scores over c collapses to the single-chain
      # score on the class-mixed posterior, because the classes share one delta
      # and the class posteriors sum to 1. See the roadmap's 14.13 derivation.
      add_block(sweep(gam[[1]][, seq_len(K - 1L), drop = FALSE], 2,
                      state$delta_c[[1]][seq_len(K - 1L)], "-"),
                state$delta_c[[1]], seq_len(K - 1L), "delta")
    }

    idx <- if (isTRUE(state$tau_homogeneous)) 1L else seq_len(Tn - 1L)
    for (c in seq_len(C)) {
      gam_c   <- es[[c]]$gamma
      delta_c <- state$delta_c[[c]]

      if (!tied)
        add_block(post[, c] * sweep(gam_c[[1]][, seq_len(K - 1L), drop = FALSE],
                                    2, delta_c[seq_len(K - 1L)], "-"),
                  delta_c, seq_len(K - 1L), sprintf("delta[class %d]", c))

      for (i_mat in idx) {
        ts <- if (isTRUE(state$tau_homogeneous)) seq_len(Tn - 1L) else i_mat
        for (k in seq_len(K)) {
          allowed <- which(state$tau_allowed_c[[c]][[i_mat]][k, ])
          if (length(allowed) < 2L) next
          free <- allowed[-length(allowed)]
          s <- matrix(0, n, length(free))
          for (tt in ts) {
            pk <- es[[c]]$pairwise[[tt]][[k]]
            s <- s + pk[, free, drop = FALSE] -
              outer(gam_c[[tt]][, k], state$tau_c[[c]][[i_mat]][k, free])
          }
          add_block(post[, c] * s, state$tau_c[[c]][[i_mat]][k, ], free,
                    sprintf("tau%s[from %d, class %d]",
                            if (isTRUE(state$tau_homogeneous)) "" else
                              paste0("(", i_mat, ")"), k, c))
        }
      }
    }
  }

  # Measurement parameters. Including them is what makes these standard errors
  # unconditional; when the emission family is not one of the two handled here
  # the measurement model is treated as known, which understates uncertainty,
  # and the flag below says so.
  J <- state$n_items
  conditional <- TRUE
  if (!is.null(state$ri)) {
    # d/d alpha[k,j] = sum_t sum_q G[[q]][[t]][i,k] (y_ijt - pi(k,j,q))
    # d/d lambda[j,]  = the same, times the node value Dnode[q, ], summed over
    # k as well as q since a loading has no status subscript. Mirrors
    # .lta_ri_mstep()'s own succ/tot aggregation (R/lta_ri.R) at the case
    # level instead of aggregated -- same (item, node, occasion) loop, same
    # missing-data mask, the M-step's score rather than a new derivation.
    conditional <- FALSE
    ri <- state$ri
    Q  <- length(ri$mass)
    M  <- ncol(ri$Dnode)
    ordinal_ri <- !is.null(ri$theta)
    cats <- if (ordinal_ri) ri$cats else NULL
    # No block for a loading that is not estimated; the layout omits it too,
    # and the two descriptions of one vector must agree.
    loading_free <- .lta_ri_loading_free(state)
    for (j in seq_len(J)) {
      # `measurement = FALSE`: the item blocks as zero columns of their
      # widths, for a caller that holds the measurement model fixed and never
      # reads them (the two-step finish, R/qn_finish.R).
      if (!measurement) {
        zero <- function(width, name) if (width > 0L)
          add_block(matrix(0, nr, width), NULL, NULL, sprintf("%s[item %d]", name, j),
                    summed = TRUE)
        zero(K * (if (ordinal_ri) cats[j] - 1L else 1L),
             if (ordinal_ri) "theta" else "alpha")
        if (loading_free) zero(M, "lambda")
        if (ordinal_ri && !is.null(state$dif)) zero(.lta_dif_len(state$dif, j), "dif")
        next
      }
      if (ordinal_ri) {
        Sj      <- cats[j]
        cols    <- .ordinal_theta_cols(cats, j)
        theta_j <- ri$theta[, cols, drop = FALSE]
        s_theta  <- matrix(0, nr, K * (Sj - 1L))
        s_lambda <- matrix(0, nr, M)
        # With direct covariate effects the shift depends on the case's
        # covariate pattern as well as the node, so the node loop becomes a
        # node AND pattern loop. Two facts already in the code make the DIF
        # block free: shifting the whole linear predictor by c is the same as
        # shifting the base threshold by c (stated at .lta_ri_sign_normalise()
        # and already used for the loading just below), so `blk`'s first K
        # columns ARE d log p / d shift_k; and rows outside pattern p are
        # already zero in them, so scaling by the pattern's covariate row
        # needs no mask.
        dif <- state$dif
        Dd  <- if (is.null(dif)) 0L else ncol(dif$Zu)
        s_dif <- if (is.null(dif)) NULL else matrix(0, nr, K * Dd)
        pats <- if (is.null(dif)) 1L else seq_len(dif$P)
        for (q in seq_len(Q)) {
          node <- sum(ri$L[j, ] * ri$Dnode[q, ])
          for (p in pats) {
            rows  <- if (is.null(dif)) seq_len(n) else dif$rows[[p]]
            shift <- if (is.null(dif)) node else
              node + .lta_dif_shift(dif, p)[, j]
            blk   <- matrix(0, nr, K * (Sj - 1L))
            for (tt in seq_len(Tn)) {
              xj <- X[, .time_block_cols(tt, J)[j]]
              # An occasion the item is not observed at (the joint model's
              # padding) adds a block of zeros.
              if (all(is.na(xj[rows]))) next
              b <- .ordinal_theta_score_block(theta_j, shift, xj[rows],
                                              ri_G[[q]][[tt]][rows, , drop = FALSE],
                                              Sj, w = weights[rows])
              if (is.null(weights)) blk[rows, ] <- blk[rows, ] + b else
                blk <- blk + b
            }
            s_theta <- s_theta + blk
            base    <- blk[, seq_len(K), drop = FALSE]   # d log p / d shift_k
            s_lambda <- s_lambda + outer(rowSums(base), ri$Dnode[q, ])
            if (!is.null(dif))
              for (dd in seq_len(Dd))
                s_dif[, (dd - 1L) * K + seq_len(K)] <-
                  s_dif[, (dd - 1L) * K + seq_len(K)] + base * dif$Zu[p, dd]
          }
        }
        add_block(s_theta, NULL, NULL, sprintf("theta[item %d]", j), summed = TRUE)
        if (loading_free)
          add_block(s_lambda, NULL, NULL, sprintf("lambda[item %d]", j),
                    summed = TRUE)
        if (!is.null(dif) && .lta_dif_len(dif, j) > 0L)
          add_block(.lta_dif_score(dif, j, s_dif), NULL, NULL,
                    sprintf("dif[item %d]", j), summed = TRUE)
        next
      }
      s_alpha  <- matrix(0, n, K)
      s_lambda <- matrix(0, n, M)
      for (q in seq_len(Q)) {
        eta_q <- ri$A[, j] + as.vector(ri$Dnode[q, , drop = FALSE] %*% ri$L[j, ])
        pi_q  <- plogis(eta_q)
        resid <- matrix(0, n, K)
        for (tt in seq_len(Tn)) {
          xj  <- X[, .time_block_cols(tt, J)[j]]
          obs <- !is.na(xj); xj[!obs] <- 0
          resid <- resid + ri_G[[q]][[tt]] *
            (matrix(xj, n, K) - matrix(pi_q, n, K, byrow = TRUE)) * obs
        }
        s_alpha  <- s_alpha + resid
        s_lambda <- s_lambda + outer(rowSums(resid), ri$Dnode[q, ])
      }
      add_block(s_alpha, NULL, NULL, sprintf("alpha[item %d]", j))
      if (loading_free)
        add_block(s_lambda, NULL, NULL, sprintf("lambda[item %d]", j))
    }
    if (identical(ri$kind, "binary") && Q > 1L) {
      # The node masses are a mixing proportion at the case level, so their
      # multinomial-logit score is the same (posterior - prior) residual as
      # the class-weight block one level up: P(node = q | y_i) - mass_q,
      # anchored on the last node. `pq` IS that posterior -- pooled over
      # class with each case's own class posterior by .lta_ri_e_step() -- and
      # is what .lta_ri_mstep() already sums under the case weights to update
      # `mass`. The continuous variant's Gauss-Hermite weights are FIXED and
      # must never get a block here, the same restriction .lta_ri_mstep()
      # observes.
      add_block(sweep(ri_pq[, seq_len(Q - 1L), drop = FALSE], 2,
                      ri$mass[seq_len(Q - 1L)], "-"),
                ri$mass, seq_len(Q - 1L), "ri_mass")
    }
    if (!is.null(state$Z_ri)) {
      # d/dbeta log L_i = x_i (fbar_i - mu_i). Fisher identity on the node
      # prior: d/dbeta log mass_iq = x_i (z_q - mu_i), weighted by the node
      # posterior.
      fbar <- as.vector(ri_pq %*% ri$Dnode[, 1L])
      mu   <- as.vector(state$Z_ri %*% state$ri_beta)
      add_block(state$Z_ri * (fbar - mu), NULL, NULL, "ri_beta")
    }
    fam <- NULL
  } else {
  # One family per item: the occasion model's own, or, for a mixed (`nested`)
  # occasion model, the family of the sub-model that owns the item, whose
  # parameters sit at the item's own column there (`jl`). The data column is
  # always the item's place in the occasion's block of X.
  m1 <- state$mm$models[[1]]
  if (.lta_families_packable(state)) {
  conditional <- FALSE
  # Residual covariances (R/lta_covariances.R): each layout block is an
  # occasion model's whole structured-normal vector, its case scores those
  # of .qn_sn_scores() under that occasion's status posterior, summed over
  # the occasions sharing the block.
  sn_blocks <- if (inherits(m1, "structured_normal"))
    Filter(function(b) b$kind == "sn", .lta_par_layout(state))
  for (b in sn_blocks) {
    s <- 0
    for (tt in b$grp) {
      if (!measurement) { s <- matrix(0, n, b$len); break }
      s <- s + .qn_sn_scores(state$mm$models[[tt]],
        .strip_block_prefix(X[, .time_block_cols(tt, J), drop = FALSE]),
        gam[[tt]])
    }
    add_block(s, NULL, NULL, sprintf("sn[occasion %s]",
                                     paste(b$grp, collapse = ",")))
  }
  for (j in seq_len(if (length(sn_blocks)) 0L else J)) {
    own <- .item_owner(m1, j)
    at  <- if (inherits(m1, "nested")) list(sub = own$name, jl = own$jl)
    jl  <- own$jl
    fam <- class(own$m)[1]
    sub_at <- function(tt) .lta_block_sub(state, tt, at)
  if (fam %in% c("bernoulli", "bernoulli_nan")) {
      for (g in .lta_item_groups(state, j)) {
        grp <- g$grp; ks <- g$ks
        # Summed under `weights`, sum_i w_i obs_i gam_ik (x_i - rho_k) is two
        # cross-products with the posterior, never its n x K rows.
        s <- if (is.null(weights)) matrix(0, n, K) else numeric(K)
        for (tt in grp) {
          xj  <- X[, .time_block_cols(tt, J)[j]]
          rho <- sub_at(tt)$parameters$pis[, jl]
          obs <- !is.na(xj); xj[!obs] <- 0
          if (is.null(weights))
            s <- s + gam[[tt]] * (xj - matrix(rho, n, K, byrow = TRUE)) *
              obs
          else {
            a <- weights * obs
            s <- s + as.vector(crossprod(a * xj, gam[[tt]])) -
              rho * as.vector(crossprod(a, gam[[tt]]))
          }
        }
        if (is.null(weights))
          add_block(s[, ks, drop = FALSE], NULL, NULL, sprintf("rho[item %d]", j))
        else add_block(matrix(s, 1L)[, ks, drop = FALSE], NULL, NULL,
                       sprintf("rho[item %d]", j), summed = TRUE)
      }
  } else if (fam %in% c("gaussian_diag", "gaussian_diag_nan",
                        "gaussian_unit", "gaussian_unit_nan")) {
    # Both means and (where free) variances are scored below, so this family
    # is fully unconditional -- the same status the Bernoulli branch above
    # already gets.
      for (g in .lta_item_groups(state, j)) {
        grp <- g$grp; ks <- g$ks
        has_var <- !is.null(sub_at(grp[1])$parameters$covariances)
        s_mu <- matrix(0, n, K)
        s_v  <- if (has_var) matrix(0, n, K) else NULL
        # A means-only group keeps one variance per occasion: a log-sd block
        # per occasion after the shared mean block (.lta_par_layout()).
        s_vt <- list()
        for (tt in grp) {
          xj  <- X[, .time_block_cols(tt, J)[j]]
          sub <- sub_at(tt)
          mu  <- sub$parameters$means[, jl]
          v   <- if (has_var) sub$parameters$covariances[, jl] else rep(1, K)
          obs <- !is.na(xj); xj[!obs] <- 0
          resid <- matrix(xj, n, K) - matrix(mu, n, K, byrow = TRUE)
          s_mu <- s_mu + gam[[tt]] * sweep(resid, 2, v, "/") * obs
          if (has_var) {
            s_t <- gam[[tt]] * (sweep(resid^2, 2, v, "/") - 1) * obs
            s_v <- s_v + s_t
            s_vt[[length(s_vt) + 1L]] <- s_t
          }
        }
        add_block(s_mu[, ks, drop = FALSE], NULL, NULL, sprintf("mu[item %d]", j))
        if (has_var && isTRUE(g$means_only)) {
          for (s_t in s_vt)
            add_block(s_t[, ks, drop = FALSE], NULL, NULL,
                      sprintf("log_sd[item %d]", j))
          next
        }
        # Log-sd scale: d(loglik)/d(log sigma) = (x - mu)^2 / sigma^2 - 1,
        # the same reparameterisation R/em_core.R's refine_lbfgs() uses for
        # the plain mixture engine's Gaussian variances.
        if (has_var)
          add_block(s_v[, ks, drop = FALSE], NULL, NULL,
                    sprintf("log_sd[item %d]", j))
      }
  } else if (fam %in% c("ordinal", "ordinal_nan", "multinoulli",
                        "multinoulli_nan")) {
    # Non-RI ordinal: the single-"node" case of the RI arm above (shift = 0,
    # one status-posterior `gam[[tt]]` in place of a node-and-status joint
    # posterior), so it reuses the same .ordinal_theta_score_block() helper.
    # A nominal item is packed the same way (.lta_family_kind(), R/lta_core.R).
      for (g in .lta_item_groups(state, j)) {
        grp <- g$grp; ks <- g$ks
        m       <- sub_at(grp[1])
        Sj      <- .lta_cat_info(m, jl)$S
        theta_j <- .lta_cat_theta(m, jl)
        s <- matrix(0, nr, K * (Sj - 1L))
        for (tt in grp) {
          xj <- X[, .time_block_cols(tt, J)[j]]
          s  <- s + .ordinal_theta_score_block(theta_j, 0, xj, gam[[tt]], Sj,
                                               w = weights)
        }
        sel <- as.vector(outer(ks, (seq_len(Sj - 1L) - 1L) * K, "+"))
        add_block(s[, sel, drop = FALSE], NULL, NULL, sprintf("theta[item %d]", j),
                  summed = TRUE)
      }
  }
  }
  }
  }

  list(S = do.call(cbind, scores), blocks = blocks,
       conditional = conditional, ll = ll, gamma = gam)
}
