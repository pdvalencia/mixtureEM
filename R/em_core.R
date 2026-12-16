# ==============================================================================
# S3 Core EM Algorithm
# ==============================================================================

# Does the structural model supply class probabilities directly, in place of
# the pooled marginal weights? `covariate` does it via a class-membership
# regression; `group_prevalence` (R/group_prevalence.R) does it via one
# probability vector per group. Both meet the same contract --
# `log_likelihood(sm, Y)` already returns an n x K matrix of log P(class | .),
# so the marginal weights must not be added on top (`e_step()`), the model has
# no slot `refine_lbfgs()` can polish (its packing has none for a
# per-case/per-group class-probability table), and its own `n_parameters()`
# already counts the free class probabilities, so the pooled `K-1` must not be
# added again (`stepwise.R`). Named for what it means rather than for the
# first model that needed it, so a third model meeting the same contract only
# has to be added to this list, not re-derived at each call site.
.supplies_class_probs <- function(sm) {
  if (is.null(sm)) return(FALSE)
  if (inherits(sm, c("covariate", "group_prevalence"))) return(TRUE)
  if (inherits(sm, "nested")) {
    return(any(sapply(sm$models, function(m) inherits(m, c("covariate", "group_prevalence")))))
  }
  return(FALSE)
}

# A helper that built random responsibilities used to sit here. Nothing called
# it -- not one caller anywhere in R/ or in either suite -- and it was a trap for
# a reader, because it looks exactly like the initializer and is not one. What
# actually seeds a restart is init_params(), per emission. Removed 2026-09-08.

# E-step: Calculate responsibilities
#
# `resp = TRUE` is the EM loop's form: it returns the posteriors themselves,
# built from the same exponentials the log-sum-exp already takes, and the
# unnormalised `log_prob` in place of `log_resp`, which the loop forms only
# when it needs it. The normaliser is the same sum either way, so
# `log_prob_norm` is identical to the bit; the posteriors agree with
# `exp(log_resp)` to the last bit or so, and an n x K exponential and two
# n x K copies an iteration are saved.
e_step <- function(model_state, X, Y = NULL, resp = FALSE) {
  # 1. Measurement model likelihood. A measurement model held fixed (the
  # two-step, R/stepwise.R) gives the same matrix at every iteration, so the
  # two-step computes it once and carries it as `mm_ll_frozen` while its own
  # loop runs on exactly these rows; the row count guards against any other X.
  ll0 <- model_state$mm_ll_frozen
  log_prob <- if (!is.null(ll0) && "mm" %in% model_state$frozen &&
                  nrow(ll0) == NROW(X)) ll0 else
    log_likelihood(model_state$mm, X)

  # 2. Add Structural model likelihood (if active)
  if (!is.null(Y) && !is.null(model_state$sm)) {
    log_prob <- log_prob + log_likelihood(model_state$sm, Y)
  }

  # 3. Add Marginal Prior ONLY if the structural model is not actively
  # supplying class probabilities of its own. Such an SM is "active" only
  # when Y is non-NULL AND it is one of the types `.supplies_class_probs()`
  # recognises — in that case log_likelihood(sm, Y) already encodes
  # P(class | .) so adding log_weights would double-count.
  # When Y = NULL (e.g. during step-1 of 3-step estimation), the SM
  # contributes nothing and marginal class weights MUST still be applied.
  covariate_active <- !is.null(Y) && .supplies_class_probs(model_state$sm)
  if (!covariate_active) {
    log_weights <- log(model_state$weights + 1e-15)
    # sweep(MARGIN = 2) without its aperm() copy: the same sums.
    log_prob    <- log_prob + rep(log_weights, each = nrow(log_prob))
  }

  # 4. Log-sum-exp trick for stability. logsumexp() is the vectorised form of
  # the row-wise apply() that stood here: it returns the same values, but does
  # the row maxima in one pass instead of calling a closure once per case. This
  # runs on every EM iteration of every restart, and on a large fit the apply()
  # was over half the total runtime. The one behavioural difference is a row of
  # all -Inf -- a case with zero likelihood under every class -- which used to
  # come back NaN and is now -Inf, the correct value.
  if (resp) {
    m  <- .row_max(log_prob)
    m[m == -Inf] <- 0
    ex <- exp(log_prob - m)
    s  <- rowSums(ex)
    return(list(resp = ex / s, log_prob_norm = m + log(s), log_prob = log_prob))
  }
  log_prob_norm <- logsumexp(log_prob, MARGIN = 1)

  # Recycles down the columns exactly as sweep(MARGIN = 1) did, without
  # building the intermediate copy.
  log_resp <- log_prob - log_prob_norm
  return(list(log_resp = log_resp, log_prob_norm = log_prob_norm))
}

# Which rows of a categorical `X` are copies of which, as
# `rep_row` (the first appearance of each distinct pattern) and `idx` (the
# pattern every row belongs to, indexing the rows `rep_row` selects, in
# first-appearance order).
#
# Shared by the two engines so their notion of "the same response pattern"
# cannot drift. The key is one string per row rather than the columns packed
# into a number in radix max_val + 2: the numeric key is faster, but it
# overflows 2^53 at about a dozen columns and a latent transition model lays
# its data out as items x occasions, so eight items over five waves is forty
# columns and no packing survives it. `paste()` renders NA as "NA", which no
# observed code can produce, so a missing cell stays distinct from every
# observed one -- which it must be, since two rows that differ only in where
# they are missing are different patterns.
#
# `Z` widens the key. Two rows are the same pattern only if they agree on every
# column of `X` *and* every column of `Z`, which is what a case-level covariate
# requires: once a case's class probabilities are a function of its own
# covariate values, agreeing on the responses alone is no longer enough to make
# two cases interchangeable. Passing `Z = NULL` is the original key, unchanged.
#
# The key is built a column at a time as an integer, not as a string: a row's
# pattern number so far and its value's number in the next column make a
# pair, and the pairs are renumbered in first-appearance order. `match()`
# numbers NA as one more value, so a missing cell is its own code, as above.
# The same partition and order as one string per row, without building
# n strings: that was 0.9 s on the 61,000 ENPOL rows, three times a fit.
.pattern_index <- function(X, Z = NULL) {
  parts <- as.data.frame(X)
  if (!is.null(Z)) parts <- c(parts, as.data.frame(Z))
  n <- NROW(X)
  g <- rep(1L, n)
  for (v in parts) {
    u   <- unique(v)
    key <- (g - 1) * length(u) + match(v, u)
    g   <- match(key, unique(key))
  }
  rep_row <- !duplicated(g)
  list(rep_row = rep_row, idx = g)
}

# Collapse X to unique response patterns, summing the case weights within each
# pattern, so the EM iterations run on the pattern table instead of the full
# n rows. Where a class-membership regression is active the key widens to
# (response pattern, covariate values) rather than switching the economy off:
# two cases are interchangeable when they give the same responses AND carry
# the same covariate values, and only then. Returns NULL when the fit is not eligible
# for collapsing: some other structural model is active, a covariate value is
# missing, the measurement model is not one of the plain
# categorical families (continuous data has no duplicate rows, and collapsing
# would change which seed rows the Gaussian restarts draw), a survey design is
# attached (strata/cluster are per case), the table is too wide, or collapsing
# would not be worth it (fewer than half the rows are duplicates).
.collapse_patterns <- function(model_state, X, Y) {
  if (!is.null(Y)) {
    # A class-membership regression, and nothing else. Its M-step
    # (`m_step.covariate()`, R/covariate.R) takes the case weights and folds
    # them into the multinomial fit, which is what makes a pooled row with
    # weight w behave exactly like w separate rows. No other structural family
    # has been checked for that, so no other one collapses.
    if (!inherits(model_state$sm, "covariate")) return(NULL)
    # Missing covariates are imputed by `complete_covariates()` (R/utils.R)
    # from an UNWEIGHTED colMeans()/cov(). On a collapsed table every pattern
    # row would count once whatever its weight, so the imputed values -- and
    # therefore the likelihood -- would quietly differ from the full-sample
    # fit. Refusing to collapse when any covariate is missing is what keeps the
    # two identical. Do not remove this gate without making that imputation
    # weight-aware first.
    if (anyNA(Y)) return(NULL)
  }
  # The binary growth mixture (R/gmm_binary.R) collapses too: its likelihood
  # is a function of the response pattern alone, and it already computes every
  # quantity per pattern, so on the full rows each iteration's case-level work
  # (the E-step's normalisation, the responsibilities, the class sizes) is pure
  # overhead, which at n = 50,000 and 32 patterns was half its time.
  # So does the latent class growth model (R/lcga.R; every family it fits is
  # discrete), whose likelihood is likewise a function of the pattern and
  # whose M-step takes case weights. The binary growth mixture's start pool is one such fit, and on the
  # full rows of n = 50,000 one of its starts took five minutes.
  # The ordinal family is the multinoulli one with a ragged category count
  # (R/ordinal.R): the same per-class category probabilities, the same
  # weighted M-step, and a likelihood that is a function of the pattern. On
  # the full rows of n = 61,000 one of its starts took fifteen times as long
  # as the same model written as multinoulli.
  # Direct covariate effects on the items (R/categorical_dif.R,
  # R/ordinal_dif.R) collapse on the key widened by their covariates, for the
  # reason a class regression's covariates widen it: a case's item
  # probabilities are a function of its responses' pattern and its own
  # covariate pattern. Both M-steps fold the case weights into their
  # per-pattern counts.
  # The repeated-measures LCA (R/time_blocks.R) is one of those categorical
  # emissions per occasion: its likelihood is the sum of theirs, a function of
  # the response pattern, and m_step.blocks() hands the case weights to each
  # occasion's M-step (stacked, for the items held equal over time). It
  # collapses when its occasions do; a mixed-indicator occasion does not.
  # The multiple-group measurement model (R/group_blocks.R) is the same
  # emission with groups for occasions: a case's other groups' blocks are
  # structurally missing, so its pattern carries its group, and its
  # likelihood is a function of that pattern alone.
  # Count items (R/poisson.R): the Poisson likelihood is a function of the
  # counts alone and its M-step folds the case weights into each rate. Its
  # starts scale the item means, which on the pattern table are taken with
  # each pattern counted as often as it occurs (`row_counts`), so a start is
  # the start the full rows would draw. Counts with small rates repeat: at
  # n = 50,000 and five items, 7,956 patterns, a sixth of the E-step's rows.
  # The negative binomial and the zero-inflated Poisson likewise: their M-steps
  # weight each case's responsibilities, and their starts take the item
  # moments with `row_counts`.
  if (!.collapsible_mm(model_state)) return(NULL)

  n  <- nrow(X)
  if (!.collapse_width_ok(model_state, X)) return(NULL)

  # With covariates the key is (response pattern, covariate values) jointly, so
  # continuous covariates make nearly every row unique and the payoff gate
  # below declines the collapse on its own. The saving is real for discrete
  # covariates -- sex, group, treatment arm -- which is the common applied case.
  dif <- if (.is_dif(model_state$mm)) model_state$mm$dif
  pat <- .pattern_index(X, if (is.null(dif)) Y else cbind(Y, dif$Z))
  Xc  <- X[pat$rep_row, , drop = FALSE]
  if (nrow(Xc) > 0.5 * n) return(NULL)

  # The DIF emission indexes its cases by covariate pattern; on the pattern
  # table that index is the representative rows' own. Every covariate pattern
  # still occurs, so `Zu` and `P` are unchanged.
  dif_c <- if (!is.null(dif)) {
    d <- dif
    d$Z   <- dif$Z[pat$rep_row, , drop = FALSE]
    d$pat <- dif$pat[pat$rep_row]
    d$rows <- lapply(seq_len(d$P), function(p) which(d$pat == p))
    d
  }

  # rowsum() returns its groups sorted by label, and integer labels 1..P sort to
  # 1..P, so the counts line up with the rows of Xc.
  w <- model_state$sample_weights
  list(X = Xc, Y = if (is.null(Y)) NULL else Y[pat$rep_row, , drop = FALSE],
       w = as.vector(rowsum(w, pat$idx)), w_orig = w,
       count = as.vector(rowsum(rep(1, n), pat$idx)),
       dif = dif_c, dif_orig = dif)
}

# Whether the measurement model's likelihood is a function of the response
# pattern alone, with an M-step that takes case weights: the families listed
# in .collapse_patterns() above, and only while no survey design is attached
# (strata and clusters are per case).
.collapsible_mm <- function(model_state) {
  mm <- model_state$mm
  categorical <- c("bernoulli", "bernoulli_nan", "multinoulli",
                   "multinoulli_nan", "ordinal", "ordinal_nan")
  lcga_discrete <- inherits(mm, "lcga")
  rm_discrete <- class(mm)[1] %in% c("time_blocks", "group_blocks") &&
    length(mm$models) > 0L &&
    all(vapply(mm$models, function(m) class(m)[1] %in% categorical,
               logical(1)))
  # Located classes (R/located.R) with categorical items only: a likelihood
  # that is a function of the pattern and an M-step on weighted class tables.
  loc_discrete <- inherits(mm, "located") && !length(mm$cont_items)
  if (!lcga_discrete && !rm_discrete && !loc_discrete && !class(mm)[1] %in%
      c(categorical, "bernoulli_dif", "ordinal_dif", "binary_growth",
        "poisson", "poisson_nan", "negbin", "negbin_nan", "zip", "zip_nan"))
    return(FALSE)
  # A binary growth mixture with growth covariates holds them row by row and
  # groups its cases itself, by answers and covariates (.bg_units()).
  if (!is.null(mm$xmat)) return(FALSE)
  !isTRUE(model_state$has_survey_design)
}

# The width limit used to be a hard constraint: the key was the columns
# packed into one number in radix max_val + 2, and it overflowed 2^53. The key
# is now .pattern_index()'s integer form and cannot overflow, so this is no
# longer a limit on what CAN be collapsed -- it is a limit on what IS, kept
# deliberately so .collapse_patterns() collapses exactly the fits it collapsed
# before. Lifting it would newly collapse wide categorical fits, and while the
# likelihood is the same weighted sum either way, widening which fits take the
# collapsed path is a change that should carry its own measurement rather than
# ride in on a refactor.
#
# model_state$mm$max_val is not yet populated where step 1 asks --
# init_params.multinoulli() is what infers it from the data, and that runs
# later, inside fit_em() -- so compute the same value it would, from X.
.collapse_width_ok <- function(model_state, X) {
  mv <- model_state$mm$max_val %||% {
    ok <- !is.na(X)
    if (any(ok)) max(X[ok]) else 1
  }
  (mv + 2)^ncol(X) < 2^53
}

# Restore the full-sample weights and rebuild the per-case E-step fields
# (log_resp, lower_bound) against the full X, after fit_em() ran on the
# collapsed pattern table. A no-op when collapsing did not happen.
.expand_patterns <- function(model_state, coll, X, Y) {
  if (is.null(coll)) return(model_state)
  model_state$sample_weights <- coll$w_orig
  model_state$mm$row_counts  <- NULL
  if (!is.null(coll$dif_orig)) model_state$mm$dif <- coll$dif_orig
  e_res <- e_step(model_state, X, Y)
  model_state$log_resp    <- e_res$log_resp
  model_state$lower_bound <- e_res$log_prob_norm
  model_state
}

# M-step: Update model parameters. `resp`, when given, is the posteriors
# themselves (e_step(resp = TRUE)), and `log_resp` is not read.
m_step_core <- function(model_state, X, Y, log_resp, alpha = NULL, resp = NULL) {
  resp <- resp %||% exp(log_resp)

  # --- BAYESIAN PRIOR (Class Weights) ---
  # The strength comes from the model's own `bayes_constants`, which is also
  # where the emission M-steps read theirs. An explicit `alpha` still overrides
  # it, but no caller in the package supplies one: fit_lta() used to pass its
  # `smoothing` argument down this path, which silently replaced the measurement
  # model's own constant, and it no longer does (R/lta_core.R). The argument is
  # kept as an override for a caller that needs one.
  K <- model_state$n_components
  alpha <- alpha %||% .bayes_alpha(model_state, "latent")
  prior_obs <- alpha / K

  # Sampling / frequency weights must enter the M-step, not only the reported
  # log-likelihood: a case carrying weight w contributes w times to every
  # sufficient statistic. refine_lbfgs() already weighted correctly, so on the
  # default binary/Gaussian path this only moves the starting point it is handed
  # and the fitted values barely shift. It matters where that refinement does not
  # run: polytomous and mixed measurement models, which are outside its
  # whitelist, and refine = FALSE, which is the path BLRT replicates take.
  # Passed through only when the weights are non-trivial, so unweighted fits keep
  # their exact previous numerical behaviour.
  w <- model_state$sample_weights
  weighted <- !is.null(w) && length(w) == nrow(resp) && any(w != 1)

  # `frozen` names the blocks this M-step must leave exactly as it found them:
  # "mm" (the measurement model) and/or "weights" (the pooled class sizes).
  # It is what the two-step estimator (R/stepwise.R, `n_steps == 2`) runs on:
  # the measurement block stays at its step-1 estimate while the structural
  # model is maximised on the full likelihood, every E-step still on the joint
  # model. NULL everywhere else, so an ordinary fit is untouched. This is a
  # field of the model state, not of `sm`: `group_prevalence_model$frozen`
  # (R/group_prevalence.R) is an unrelated vector of class indices.
  frozen <- model_state$frozen

  nk <- if (weighted) colSums(resp * w) else colSums(resp)
  nk_prior <- nk + prior_obs
  if (!"weights" %in% frozen)
    model_state$weights <- nk_prior / sum(nk_prior)

  if (!"mm" %in% frozen) {
    if (weighted) {
      model_state$mm <- m_step(model_state$mm, X, resp, weights = w)
    } else {
      model_state$mm <- m_step(model_state$mm, X, resp)
    }
  }

  if (!is.null(Y) && !is.null(model_state$sm)) {
    if (weighted) {
      model_state$sm <- m_step(model_state$sm, Y, resp, weights = w)
    } else {
      model_state$sm <- m_step(model_state$sm, Y, resp)
    }
  }

  return(model_state)
}

# The emissions refine_lbfgs() knows how to polish, kept in one place because
# two separate decisions read it: whether to run the refinement at all, and how
# tightly EM itself must converge. Those two were previously decided
# independently, which is how the second one came to be wrong for every emission
# outside this list.
.refine_supported <- c("bernoulli", "bernoulli_nan",
                       "gaussian_diag", "gaussian_diag_nan",
                       "gaussian_unit", "gaussian_unit_nan")

# The refinable emissions whose starts fit_single_init() does not polish when
# no structural model is estimated with them: the Newton-type finish after the
# search (R/qn_finish.R) takes the leaders to the same maximum.
.em_polish_skip <- c("gaussian_diag", "gaussian_diag_nan")

# Would refine_lbfgs() climb from wherever EM stops to the penalised optimum for
# this emission? A block model is refinable when its sub-model is (the flat view
# maps the blocks onto one wide parameter matrix); a nested model never is,
# because its sub-models are heterogeneous and there is no single packing.
.is_refinable <- function(mm) {
  if (inherits(mm, "nested")) return(FALSE)
  view <- .refine_time_block_view(mm) %||% list(mm = mm)
  # An across-class equality constraint on the variances has no expression in
  # the refinement's parameterisation, which packs one log(sd) per class-item
  # cell; polishing such a model would walk straight off the constraint surface.
  # `col_map` ties columns together but says nothing about rows.
  if (isTRUE(view$mm$variances_equal)) return(FALSE)
  # Nor has a fixed or tied item parameter (R/constraints.R); the Newton-type
  # finish packs those as the constraints they are.
  if (!is.null(view$mm$constraints)) return(FALSE)
  # Nor a prior centred off this fit's data (.group_prior_centre()): the
  # polish computes its own centre.
  if (!is.null(view$mm$prior_marginals)) return(FALSE)
  class(view$mm)[1] %in% .refine_supported
}

# The staged search a constrained fit runs when its emission names none
# (`em_stage1`, .fit_em_search()). A fixed or tied item parameter
# (R/constraints.R) turns off the per-start polish (.is_refinable()), so on
# the families without one -- counts, zero-inflated and negative binomial
# counts, nominal and threshold items -- each of 20 starts climbs by EM alone
# to the tight rule, hundreds of steps apiece, to rank maxima that a short
# pass already tells apart. Twenty steps rank the starts, the best fifth (at
# least four) are run on, and where fewer than half of those reach the
# reported maximum the next ones in line are run on too, until half do or
# the starts are spent (`replicate`): a maximum found by one finalist alone
# is what a fuller search exists to check (Hipp & Bauer, 2006). Graded on
# 21 constrained stress sets at three seeds each: the same maximum as
# running every start, at a quarter to a half of the time (RECORDS.md,
# "0.8-A59 speed: the staged search for constrained fits").
.em_table_stage <- function(mm) {
  view <- .refine_time_block_view(mm) %||% list(mm = mm)
  if (is.null(view$mm$constraints) || inherits(mm, "nested") ||
      class(view$mm)[1] %in% .refine_supported)
    return(NULL)
  list(iter = 20L, frac = 0.2, min_keep = 4L, replicate = TRUE)
}

# The EM stopping rule. Applied to every emission since 0.3.0; the name is kept
# because it is referenced from R/lcga.R and R/structured_normal.R.
#
# It replaced a rule that stopped once the log-likelihood moved less than a
# thousandth of *itself*. That rule was meant to be loose only where L-BFGS
# polishes afterwards, but it was never worth its cost even there — see the
# measurements in fit_single_init(). Applied to an emission with no second stage
# it stopped after a handful of iterations and that was the answer the user got.
# Measured against a rule tight enough to be at the optimum, on simulated data
# with n_init = 5:
#
#   count LCA, K=3, n=800, 6 items        6 iterations,  7.0 of log-likelihood short
#   count LCA, K=4, n=2000, 8 items       6 iterations, 27.5 short
#   polytomous LCA, K=3, n=800            7 iterations,  5.1 short
#   mixed binary/continuous/count        --             8.1 short
#
# and those are not harmless decimals: a Poisson rate came back 2.8 off its
# converged value and a response probability 0.56 off, which is a different
# class profile, not a rounding difference.
#
# The value above was chosen from the accuracy/cost curve on simulated data,
# but that curve only bounds how far a fit sits from its own optimum, and
# "the optimum" is not the same target as the fully converged maximum. On
# five benchmark fits taken to full convergence, abs = 1e-4 sat below every one
# of them; abs = 1e-6 lands on all five, inside 2e-4. Full ladder and settings:
# RECORDS.md, "R3's W1"; the reasoning that ruled out chasing the gap with a
# gradient fix instead: DECISIONS.md, "R3 — the polish was never the gap".
# Median cost across the ten models measured is 1.5x the iterations, worst
# case 2.6x. The relative term was meant as a safety valve so that a very
# large sample cannot iterate indefinitely, but above |LL| = 100 it is the
# clause that fires first: at |LL| ~ 4000 EM stops once a step gains ~4e-5. On
# a categorical fit with cells on the 0/1 boundary that is still far from the
# maximum (EM crawls there; see R/qn_finish.R), and on a growth mixture with
# missing waves it left the growth means off in the second decimal. Every fit
# is taken the rest of the way by the Newton-type finish rather than by a
# tighter rule here, which would cost thousands of iterations for the same
# point.
.em_tol_unpolished <- list(abs = 1e-6, rel = 1e-8)

# The log-prior term every m_step.<family>() and refine_lbfgs() already add to
# the likelihood -- computed here so fit_single_init()'s convergence check and
# fit_em()'s restart ranking can be stopped and ranked on the same quantity
# those two stages climb, rather than on the plain log-likelihood (see
# DECISIONS.md, "Part 47 -- three questions answered", section A). Covers every
# family the engine can fit, including the `blocks` (multiple-group and
# repeated-measures) and `nested` (mixed-indicator) composites: a currency fix
# that covers only some of the emissions creates the very defect it exists to
# remove, once a fit of a covered kind is compared against a fit of an
# uncovered kind.
#
# The two growth emissions are covered as flat models only. The growth mixture
# (R/structured_normal.R) has no measurement prior, so its objective is the
# likelihood plus the class-weight term; latent class growth (R/lcga.R) adds
# its family's prior (.lcga_log_prior()). Neither is ever a block of a
# composite model.
.em_prior_supported <- c("bernoulli", "bernoulli_nan", "bernoulli_dif",
                         "multinoulli", "multinoulli_nan",
                         "ordinal", "ordinal_nan", "ordinal_dif",
                         "poisson", "poisson_nan", "zip", "zip_nan",
                         "negbin", "negbin_nan",
                         "gaussian_diag", "gaussian_diag_nan",
                         "gaussian_unit", "gaussian_unit_nan",
                         "structured_normal", "lcga", "binary_growth",
                         "cat_assoc", "located", "mixreg")
.em_prior_flat_only <- c("structured_normal", "lcga", "binary_growth",
                         "cat_assoc", "located", "mixreg")

# The marginals every measurement prior is centred on. They are functions of the
# data and the case weights and never of the parameters, so they are computed
# once per fit and handed back on each call -- the arrangement .lta_em() already
# has with .lta_prior_marginals().
#
# The weighting mirrors m_step_core(), which passes `weights` down only when
# they are non-trivial. A marginal computed the other way would centre the prior
# somewhere the sufficient statistics never go, and the same data supplied as a
# frequency-weighted table and as expanded rows would agree only by accident.
#
# Returns NULL for `blocks`/`nested`: a composite model has no single flat
# marginal object to hand back, and its own marginals are cheap enough (the
# same colMeans-scale work m_step.blocks() itself repeats every M-step) to
# recompute inside .em_blocks_family_log_prior()/.em_nested_family_log_prior()
# on each call rather than cached here.
.em_prior_marginals <- function(model_state, X) {
  mm  <- model_state$mm
  if (inherits(mm, "blocks") || inherits(mm, "nested")) return(NULL)
  # A centre fixed from outside this fit's data (.group_prior_centre()).
  if (!is.null(mm$prior_marginals)) return(mm$prior_marginals)
  fam <- class(mm)[1]
  w   <- model_state$sample_weights
  wt  <- .em_trivial_wt(w, nrow(X))

  switch(fam,
    bernoulli      = list(m = .em_col_marginal(X, wt)),
    bernoulli_nan  = ,
    bernoulli_dif  = list(m = .em_col_marginal_valid(X, wt)),
    poisson        = ,
    zip            = ,
    zip_nan        = ,
    negbin         = ,
    negbin_nan     = ,
    poisson_nan    = {
      m <- .em_col_marginal_valid(X, wt)
      m[!is.finite(m)] <- 0
      list(m = m)
    },
    multinoulli     = ,
    multinoulli_nan = list(m = .em_onehot_marginal(
      X, one_hot(X, mm$max_val), wt,
      function(j) ((j - 1L) * mm$max_val + 1L):(j * mm$max_val))),
    ordinal      = ,
    ordinal_nan  = ,
    ordinal_dif  = list(m = .em_onehot_marginal(
      X, one_hot_ragged(X, mm$cats), wt,
      function(j) .ordinal_item_cols(mm, j))),
    gaussian_diag     = ,
    gaussian_diag_nan = list(s2 = .marginal_var(X, wt)),
    lcga              = ,
    binary_growth     = .lcga_marginal(X, wt),
    structured_normal = if (isTRUE(mm$theta_prior))
      list(s2 = .sn_prior_centre(mm, X, wt)) else list(),
    cat_assoc = list(centre = .ca_prior_centre(mm, X, wt)),
    located   = .loc_prior_centre(mm, X, wt),
    NULL)
}

# A weight vector worth actually applying, or NULL when it would be a no-op --
# shared by the flat marginals above and the per-block/per-item variant below
# so "no weighting" is decided the same way everywhere.
.em_trivial_wt <- function(w, n)
  if (!is.null(w) && length(w) == n && any(w != 1)) w else NULL

.em_col_marginal <- function(M, wt) {
  if (is.null(wt)) colMeans(M, na.rm = TRUE)
  else colSums(sweep(M, 1, wt, "*"), na.rm = TRUE) / sum(wt)
}
# Per column, over that column's observed cells only -- what the _nan M-steps
# do, and what a column with missing cells needs. Kept for the last data and
# weights asked about, as .marginal_var() is (R/gaussian.R).
.em_col_marginal_valid <- function(M, wt) {
  build <- function()
    vapply(seq_len(ncol(M)), function(j) {
      ok <- !is.na(M[, j])
      if (!any(ok)) return(0)
      if (is.null(wt)) mean(M[ok, j]) else sum(M[ok, j] * wt[ok]) / sum(wt[ok])
    }, numeric(1))
  if (length(M) > 1e7) build() else
    .one_hot_memo("col_marginal_valid", M, wt, NULL, build)
}
# A one-hot expansion's marginal, item by item, over the rows that observed
# that item. Shared by the multinoulli and ordinal arms, which differ only in
# how wide each item's block of columns is.
.em_onehot_marginal <- function(X, X_oh, wt, cols_of) {
  m <- numeric(ncol(X_oh))
  for (j in seq_len(ncol(X))) {
    ok   <- !is.na(X[, j])
    cols <- cols_of(j)
    if (!any(ok)) next
    m[cols] <- if (is.null(wt))
      colMeans(X_oh[ok, cols, drop = FALSE])
    else
      colSums(X_oh[ok, cols, drop = FALSE] * wt[ok]) / sum(wt[ok])
  }
  m
}

# Parameter-matrix columns belonging to `items` on a flat (non-composite)
# sub-model -- one column per item for Bernoulli/Gaussian/Poisson, `max_val`
# columns per item for multinoulli, and the ragged `offsets`-based span for
# ordinal (`.item_param_cols()` in R/time_blocks.R gives the same spans;
# this predates its ordinal branch).
.em_item_cols <- function(sub, items) {
  fam <- class(sub)[1]
  if (fam %in% c("ordinal", "ordinal_nan", "ordinal_dif"))
    return(unlist(lapply(items, function(j) .ordinal_item_cols(sub, j))))
  if (!is.null(sub$max_val)) {
    M <- sub$max_val
    return(as.integer(unlist(lapply(items, function(j) ((j - 1L) * M + 1L):(j * M)))))
  }
  as.integer(items)
}

# The log-prior contribution of one flat sub-model, restricted to `items` (a
# subset of its own 1:n_items) and multiplied by `scale` -- the same
# `prior_scale` multiplier m_step.<family>() applies to a stacked update's
# pseudo-observation count, i.e. `scale * alpha / K` in place of `alpha / K`
# throughout. `items = seq_len(n_items)` and `scale = 1` reproduces the plain
# per-block or whole-model term exactly.
.em_flat_family_log_prior_items <- function(sub, X_view, K, items, wt,
                                            scale = 1, ks = seq_len(K),
                                            memo = FALSE, nested_ok = FALSE,
                                            n_stack = 1L) {
  # A block of mixed item types (a `nested` model): each item is priced by the
  # sub-model that owns it, on that sub-model's own columns of `X_view`. Only
  # for a caller whose finish prices the same prior item by item
  # (`nested_ok`, the occasions of fit_lta(), whose .lta_penalty() does);
  # a multiple-group fit has no such gradient and keeps NA, which keeps its
  # finish off.
  if (inherits(sub, "nested") && nested_ok) {
    map <- .item_submodel_map(sub, items)
    off <- cumsum(c(0, sub$columns_per_model))
    names(off) <- c(names(sub$models), "")
    val <- 0
    for (nm in names(map)) {
      cols <- off[[nm]] + seq_len(sub$columns_per_model[[nm]])
      v <- .em_flat_family_log_prior_items(sub$models[[nm]],
             X_view[, cols, drop = FALSE], K, map[[nm]], wt, scale = scale,
             ks = ks, memo = memo, nested_ok = TRUE, n_stack = n_stack)
      if (is.na(v)) return(NA_real_)
      val <- val + v
    }
    return(val)
  }
  fam <- class(sub)[1]
  if (!fam %in% .em_prior_supported || fam %in% .em_prior_flat_only)
    return(NA_real_)
  # `memo`: the marginals are functions of `X_view`, `items` and `wt` alone,
  # kept per data (.one_hot_memo()) for a caller that passes the same stacked
  # view on every call (the status-tie branch of .em_blocks_family_log_prior()).
  marg <- function(tag, build)
    if (memo) .one_hot_memo(paste0("prior_marg_", tag), X_view, items, wt, build)
    else build()

  cols <- .em_item_cols(sub, items)
  val  <- 0

  if (fam %in% c("bernoulli", "bernoulli_nan", "bernoulli_dif")) {
    a <- .bayes_alpha(sub, "categorical")
    if (a > 0) {
      m  <- marg(fam, function() {
        Xi <- X_view[, items, drop = FALSE]
        if (fam == "bernoulli") .em_col_marginal(Xi, wt)
        else .em_col_marginal_valid(Xi, wt)
      })
      p  <- pmin(pmax(sub$parameters$pis[ks, cols, drop = FALSE], 1e-300), 1 - 1e-300)
      mm_ <- matrix(m, nrow = length(ks), ncol = length(cols), byrow = TRUE)
      val <- val + scale * (a / K) * sum(mm_ * log(p) + (1 - mm_) * log1p(-p))
    }
  } else if (fam %in% c("multinoulli", "multinoulli_nan",
                        "ordinal", "ordinal_nan", "ordinal_dif")) {
    a <- .bayes_alpha(sub, "categorical")
    if (a > 0) {
      m_full <- marg(fam, function() {
        if (fam %in% c("multinoulli", "multinoulli_nan")) {
          X_oh    <- one_hot(X_view, sub$max_val)
          cols_of <- function(j) ((j - 1L) * sub$max_val + 1L):(j * sub$max_val)
        } else {
          X_oh    <- one_hot_ragged(X_view, sub$cats)
          cols_of <- function(j) .ordinal_item_cols(sub, j)
        }
        .em_onehot_marginal(X_view, X_oh, wt, cols_of)
      })
      m   <- m_full[cols]
      p   <- pmax(sub$parameters$pis[ks, cols, drop = FALSE], 1e-300)
      mm_ <- matrix(m, nrow = length(ks), ncol = length(cols), byrow = TRUE)
      val <- val + scale * (a / K) * sum(mm_ * log(p))
    }
  } else if (fam %in% c("poisson", "poisson_nan", "zip", "zip_nan",
                        "negbin", "negbin_nan")) {
    a <- .bayes_alpha(sub, "poisson")
    if (a > 0) {
      m   <- marg(fam, function() .em_col_marginal_valid(X_view[, items, drop = FALSE], wt))
      m[!is.finite(m)] <- 0
      lam <- pmax(sub$parameters$rates[, cols, drop = FALSE], 1e-300)
      mm_ <- matrix(m, nrow = K, ncol = length(cols), byrow = TRUE)
      on  <- mm_ > 0
      val <- val + scale * (a / K) * sum((log(lam) - lam / mm_)[on])
    }
  } else if (fam %in% c("gaussian_diag", "gaussian_diag_nan")) {
    a <- .bayes_alpha(sub, "variances")
    if (a > 0) {
      # `n_stack` occasions stacked: each priced on its own data, as the
      # M-step does (.marginal_var_stacked(), R/gaussian.R).
      s2  <- marg(paste0(fam, n_stack), function()
        .marginal_var_stacked(X_view[, items, drop = FALSE], wt, n_stack))
      v   <- pmax(sub$parameters$covariances[ks, cols, drop = FALSE], 1e-300)
      s2m <- matrix(s2, nrow = length(ks), ncol = length(cols), byrow = TRUE)
      val <- val - scale * 0.5 * (a / K) * sum(log(v) + s2m / v)
    }
  }
  # gaussian_unit / gaussian_unit_nan: no measurement prior at all -- the
  # variance is fixed at 1 and there is nothing to regularise.
  val
}

# The flat-family log-prior on the whole sub-model, in terms of the
# already-restricted-items helper above.
.em_flat_family_log_prior <- function(mm, X, K, marginals) {
  fam <- class(mm)[1]
  val <- 0
  if (fam %in% c("bernoulli", "bernoulli_nan", "bernoulli_dif")) {
    a <- .bayes_alpha(mm, "categorical")
    if (a > 0) {
      p <- pmin(pmax(mm$parameters$pis, 1e-300), 1 - 1e-300)
      m <- matrix(marginals$m, nrow = K, ncol = ncol(p), byrow = TRUE)
      term <- m * log(p) + (1 - m) * log1p(-p)
      # A fixed cell is not estimated, so it is not smoothed: its term is a
      # constant (log 0 at 0 or 1) and is left out (R/constraints.R).
      g <- mm$constraints$grids$pis
      if (!is.null(g)) term[!is.na(g$fixed)] <- 0
      val <- val + (a / K) * sum(term)
    }
  } else if (fam %in% c("multinoulli", "multinoulli_nan",
                        "ordinal", "ordinal_nan", "ordinal_dif")) {
    a <- .bayes_alpha(mm, "categorical")
    if (a > 0) {
      p <- pmax(mm$parameters$pis, 1e-300)
      m <- matrix(marginals$m, nrow = K, ncol = ncol(p), byrow = TRUE)
      term <- m * log(p)
      # A fixed category carries no prior (R/constraints.R).
      g <- mm$constraints$grids$pis
      if (!is.null(g)) term[!is.na(g$fixed)] <- 0
      val <- val + (a / K) * sum(term)
    }
  } else if (fam %in% c("poisson", "poisson_nan", "zip", "zip_nan",
                        "negbin", "negbin_nan")) {
    a <- .bayes_alpha(mm, "poisson")
    if (a > 0) {
      lam <- pmax(mm$parameters$rates, 1e-300)
      m   <- matrix(marginals$m, nrow = K, ncol = ncol(lam), byrow = TRUE)
      on  <- m > 0
      # A fixed rate carries no prior (R/constraints.R).
      g <- mm$constraints$grids$rates
      if (!is.null(g)) on <- on & is.na(g$fixed)
      val <- val + (a / K) * sum((log(lam) - lam / m)[on])
    }
  } else if (fam %in% c("gaussian_diag", "gaussian_diag_nan")) {
    a <- .bayes_alpha(mm, "variances")
    if (a > 0) {
      v  <- pmax(mm$parameters$covariances, 1e-300)
      s2 <- matrix(marginals$s2, nrow = K, ncol = ncol(v), byrow = TRUE)
      term <- log(v) + s2 / v
      # A fixed variance carries no prior (R/constraints.R).
      g <- mm$constraints$grids$covariances
      if (!is.null(g)) term[!is.na(g$fixed)] <- 0
      val <- val - 0.5 * (a / K) * sum(term)
    }
  } else if (fam %in% c("lcga", "binary_growth")) {
    val <- val + .lcga_log_prior(mm, marginals)
    if (fam == "binary_growth") val <- val + .bg_var_log_prior(mm)
  } else if (fam == "structured_normal") {
    # A latent profile model with residual covariances and a growth model of
    # one outcome carry the variance prior on their covariance matrix
    # (.sn_theta_prior()).
    val <- val + .sn_theta_log_prior(mm, marginals$s2)
  } else if (fam == "cat_assoc") {
    # Linked categorical items (R/categorical_associations.R): the Dirichlet
    # prior on each component's cells.
    val <- val + .ca_log_prior(mm, K, marginals$centre)
  } else if (fam == "located") {
    # Located classes (R/located.R): the categorical prior on the derived
    # class probabilities and the variance prior on the shared variances.
    val <- val + .loc_log_prior(mm, marginals)
  }
  val
}

# The latent class growth priors (R/lcga.R), as the M-step maximises them: the
# binomial and Poisson pseudo-rows of .lcga_prior_rows(), whose weighted
# log-likelihood is the log-prior (kernels only -- the response is a fraction,
# and no normalising constant depends on the parameters). `cen` is
# .lcga_marginal()'s output.
.lcga_log_prior <- function(mm, cen) {
  fam <- mm$fam
  pr <- .lcga_prior_rows(mm, cen)
  if (!length(pr$y)) return(0)
  mu <- fam$linkinv(pr$D %*% t(mm$parameters$coefs))      # U x K
  switch(fam$name,
    binomial = {
      mu <- pmin(pmax(mu, 1e-15), 1 - 1e-15)
      sum(pr$w * (pr$y * log(mu) + (1 - pr$y) * log1p(-mu)))
    },
    poisson = , zip = , negbin = {
      mu <- pmax(mu, 1e-15)
      sum(pr$w * (pr$y * log(mu) - mu))
    })
}

# `blocks` (time_blocks/group_blocks): an item held invariant across blocks gets
# ONE term, on the representative block's parameters (identical everywhere by
# construction) against the pooled marginal, multiplied by `scale` -- the exact
# multiplier m_step.blocks() passes as `prior_scale` on its own stacked update
# (R/time_blocks.R: `scale <- if (inherits(model_state, "time_blocks")) Bn else
# 1L`; group blocks are one response variable observed once per case, not Bn
# distinct equations, so they do not get the multiplier).
#
# A free item on time blocks is Bn distinct response variables and gets an
# ordinary per-block term on that block's own data. A free item on group blocks
# is still one response variable, whose response probabilities depend on the
# group: its Dirichlet prior (Galindo-Garre & Vermunt, 2006, sec. 3.3: alpha / K
# pseudo-cases per class, in proportion to the item's observed marginal
# distribution) is spread evenly over the Bn groups, alpha / (K * Bn) per group,
# and every group's term is centred on the pooled marginal
# (.em_group_pooled_prior()). The item then carries the same prior mass whether
# its parameters are free by group or held equal, and at equal parameters the
# two priors coincide, so freeing an item across groups changes the likelihood
# and never the amount of prior information; a per-group alpha / K would grow
# the prior with the number of groups.
#
# A block whose `invariant_params` is non-empty (the ECM path,
# .blocks_gaussian_ecm() in R/blocks_constraints.R) prices its prior the way
# that M-step writes it: every block contributes its own flat term at its own
# observed marginal variance, whether its variances are its own or shared with
# the other blocks (.em_blocks_ecm_log_prior() below). Checked by the finish
# landing on a long EM run of the same fit (internal/RECORDS.md, Part 53).
.em_blocks_family_log_prior <- function(mm, X, K, wt, nested_ok = FALSE) {
  if (length(mm$invariant_params)) return(.em_blocks_ecm_log_prior(mm, X, K, wt))
  # Occasion models with residual covariances (R/lta_covariances.R) carry
  # their prior's centre and mass on themselves.
  if (inherits(mm$models[[1]], "structured_normal"))
    return(.lta_cov_log_prior(mm, X, wt))

  J      <- mm$n_items
  Bn     <- mm$n_blocks
  inv    <- mm$invariant_items
  # Items tied for some statuses only are priced group by group below.
  part   <- which(!vapply(seq_len(J), function(j) is.null(mm$status_groups[[j]]),
                          logical(1)))
  free   <- setdiff(seq_len(J), c(inv, part))
  scale  <- if (inherits(mm, "time_blocks")) Bn else 1L
  pooled <- .em_group_pooled_prior(mm)
  val    <- 0

  # Built only if a prior term reads it: with the constants at zero no term
  # does, and the stacked copy was most of this function's cost every
  # iteration of a multiple-group fit.
  # The stack and its marginals are functions of the data alone, kept per
  # data (.one_hot_memo()) as the status-tie branch below keeps its own:
  # rebuilt on every call they were 12% of a multiple-group fit with a class
  # regression (n = 30,000, every EM iteration prices the prior).
  if (length(inv) || pooled) {
    delayedAssign("X_pool", .one_hot_memo("group_prior_stack", X, J, Bn,
      function() .strip_block_prefix(.stack_blocks(X, J, Bn))))
    wt_pool <- if (is.null(wt)) NULL else rep(wt, Bn)
  }
  if (length(free)) {
    for (b in seq_len(Bn)) {
      fam_val <- if (pooled)
        .em_flat_family_log_prior_items(mm$models[[b]], X_pool, K, free,
                                        wt_pool, scale = 1 / Bn, memo = TRUE)
      # A block of mixed item types is a nested model, which has no
      # item-restricted prior; with every item free its block's prior is its
      # sub-models' own, on the block's columns.
      else if (inherits(mm$models[[b]], "nested") && !length(inv))
        .em_family_log_prior(mm$models[[b]],
          .strip_block_prefix(X[, .time_block_cols(b, J), drop = FALSE]), K,
          NULL, wt)
      # An occasion with fewer real statuses than K (fit_lta(n_statuses =
      # c(...))) spreads its prior over those, as m_step.blocks() does.
      else {
        Kb <- if (is.null(mm$prior_statuses)) K else mm$prior_statuses[b]
        .em_flat_family_log_prior_items(mm$models[[b]],
          .strip_block_prefix(X[, .time_block_cols(b, J), drop = FALSE]), K,
          free, wt, scale = K / Kb, ks = seq_len(Kb))
      }
      if (is.na(fam_val)) return(NA_real_)
      val <- val + fam_val
    }
  }
  po <- mm$prior_observed
  # fit_lta() prices a mixed block item by item (`nested_ok`); see
  # .em_flat_family_log_prior_items().
  lta <- nested_ok
  if (length(inv) && (is.null(po) || is.null(mm$prior_statuses))) {
    fam_val <- .em_flat_family_log_prior_items(mm$models[[1]], X_pool, K, inv,
                                               wt_pool, scale = scale,
                                               nested_ok = lta, n_stack = scale)
    if (is.na(fam_val)) return(NA_real_)
    val <- val + fam_val
  } else if (length(inv)) {
    # A joint model's invariant item (the stacked layout, fit_joint_classes())
    # is one equation per occasion it is observed at, over that occasion's
    # real classes: the grouping and the mass m_step.blocks() updates it with.
    key <- vapply(inv, function(j) paste(which(po[, j]), collapse = ","), "")
    for (k in unique(key)) {
      items <- inv[key == k]
      occ   <- which(po[, items[1]])
      if (!length(occ)) next
      fam_val <- .em_flat_family_log_prior_items(mm$models[[1]], X_pool, K,
        items, wt_pool, scale = length(occ) * K / mm$prior_statuses[occ[1]],
        ks = seq_len(mm$prior_statuses[occ[1]]), nested_ok = lta)
      if (is.na(fam_val)) return(NA_real_)
      val <- val + fam_val
    }
  }
  # A group pooling several occasions carries one term on those occasions
  # stacked, scaled by their number (its M-step's `prior_scale`); a means-only
  # group's prior is its per-occasion variances', so it prices block by block.
  #
  # The stacked data are a function of the data alone, so they are built once
  # per data (.one_hot_memo()) rather than on every call: a finite-difference
  # Hessian of the penalised objective calls this thousands of times. Items
  # tied the same way share one call.
  if (length(part)) {
    cells <- list()
    for (j in part) for (g in mm$status_groups[[j]]) {
      blocks <- if (length(g$grp) == 1L || isTRUE(g$means_only)) as.list(g$grp)
                else list(g$grp)
      for (bb in blocks) {
        key <- paste(paste(bb, collapse = ","), paste(g$ks, collapse = ","))
        cells[[key]] <- list(bb = bb, ks = g$ks, items = c(cells[[key]]$items, j))
      }
    }
    for (cl in cells) {
      bb <- cl$bb
      Xg <- .one_hot_memo("status_prior_stack", X, bb, J, function()
        .strip_block_prefix(do.call(rbind, lapply(bb, function(b)
          X[, .time_block_cols(b, J), drop = FALSE]))))
      wg <- if (is.null(wt)) NULL else rep(wt, length(bb))
      fam_val <- .em_flat_family_log_prior_items(mm$models[[bb[1]]], Xg, K,
                                                 sort(cl$items), wg,
                                                 scale = .status_prior_scale(
                                                   mm$prior_statuses, bb, K),
                                                 ks = if (is.null(mm$prior_statuses)) cl$ks
                                                      else cl$ks[cl$ks <= min(mm$prior_statuses[bb])],
                                                 memo = TRUE, n_stack = length(bb))
      if (is.na(fam_val)) return(NA_real_)
      val <- val + fam_val
    }
  }
  val
}

# Whether a group-blocks model's free items take the pooled, group-spread prior
# described above: the Dirichlet (categorical, ordinal) and gamma (Poisson)
# priors, centred on a marginal distribution, and the variance prior of the
# Gaussian family, centred on the item's observed variance over every case.
# The reason is the same for all of them: the item carries one prior whether
# its parameters are free by group or not, so freeing a variance across groups
# moves the likelihood and never the amount of prior information. A Gaussian
# block with `invariant_params` takes the ECM path below, whose prior stays
# per block.
.em_group_pooled_families <- c("bernoulli", "bernoulli_nan",
                               "multinoulli", "multinoulli_nan",
                               "ordinal", "ordinal_nan",
                               "poisson", "poisson_nan",
                               "negbin", "negbin_nan",
                               "gaussian_diag", "gaussian_diag_nan")
.em_group_pooled_prior <- function(mm)
  inherits(mm, "group_blocks") &&
    all(vapply(mm$models, function(s) class(s)[1] %in% .em_group_pooled_families,
               logical(1)))

# The ECM path's prior: block b's own gaussian term, on block b's own data,
# summed over blocks. Under shared variances every block's term is evaluated at
# the one shared matrix, which is the sum .blocks_gaussian_ecm() maximises
# (`prior_obs * rep(s2_tot, each = K)` over `Bn * prior_obs`).
.em_blocks_ecm_log_prior <- function(mm, X, K, wt) {
  J   <- mm$n_items
  val <- 0
  for (b in seq_len(mm$n_blocks)) {
    X_sub   <- .strip_block_prefix(X[, .time_block_cols(b, J), drop = FALSE])
    fam_val <- .em_flat_family_log_prior_items(mm$models[[b]], X_sub, K,
                                               seq_len(J), wt)
    if (is.na(fam_val)) return(NA_real_)
    val <- val + fam_val
  }
  val
}

# `nested` (mixed-indicator): the complete-data log-likelihood is additive over
# its named sub-models (log_likelihood.nested() in R/nested.R sums them the
# same way), so the log-prior is too -- one term per sub-model, on its own
# column slice, recursed through .em_family_log_prior() so a nested sub-model
# that is itself `blocks` is handled for free. Any one sub-model outside
# .em_prior_supported makes the whole nested model's contribution NA, the same
# "no partial penalty" rule as everywhere else in this file.
.em_nested_family_log_prior <- function(mm, X, K, wt) {
  val <- 0
  start_col <- 1
  for (name in names(mm$models)) {
    n_cols  <- mm$columns_per_model[name]
    end_col <- start_col + n_cols - 1
    X_sub   <- X[, start_col:end_col, drop = FALSE]
    fam_val <- .em_family_log_prior(mm$models[[name]], X_sub, K, NULL, wt)
    if (is.na(fam_val)) return(NA_real_)
    val <- val + fam_val
    start_col <- end_col + 1
  }
  val
}

# One level below .em_log_prior()'s weights term: the measurement-family
# contribution only, dispatching on whether `mm` is a flat emission or one of
# the two composite wrappers. `blocks`/`nested` are the *second* class on these
# objects (`class(mm)[1]` is `"time_blocks"`/`"group_blocks"`/`"nested"`
# itself for nested), so dispatch is by inherits(), never by matching
# `class(mm)[1]` against the literal strings "blocks"/"nested" -- see the same
# trap flagged in R/bootstrap.R.
.em_family_log_prior <- function(mm, X, K, marginals, wt) {
  # A mixture LTA standing in for a measurement model (R/lta_stepwise.R)
  # carries its own log-prior, class weights included.
  if (inherits(mm, "lta_frozen")) return(mm$prior)
  if (inherits(mm, "nested")) return(.em_nested_family_log_prior(mm, X, K, wt))
  if (inherits(mm, "blocks")) return(.em_blocks_family_log_prior(mm, X, K, wt))
  # Mixture regression (R/mixture_regression.R) prices its own priors from
  # the long rows it carries, centred on moments fixed when it was built.
  if (inherits(mm, "mixreg")) return(.mr_log_prior(mm))

  fam <- class(mm)[1]
  if (!fam %in% .em_prior_supported) return(NA_real_)
  if (is.null(marginals))
    marginals <- .em_prior_marginals(list(mm = mm, sample_weights = wt), X)
  .em_flat_family_log_prior(mm, X, K, marginals)
}

# The structural model's own log-prior, as a function of the structural model,
# for a one-step fit: the covariate pseudo-rows, the group-cell Dirichlet, a
# categorical outcome's pseudo-observations and a continuous outcome's
# variance prior (.qn_sm_prior(), R/qn_pack.R).
# .em_log_prior() below leaves these out, so restarts used to be ranked and
# stopped on an objective the finish does not climb. On a three-class fit with
# a three-category outcome at the default priors, the ranking then preferred a
# peak with the higher log-likelihood and the lower penalised objective (0.028
# below the one the finish reports as best), and no number of starts recovered
# it. Built once per fit, because the covariate prior's pattern table does not
# change between iterations; a zero function wherever there is no structural
# model, no one-step data for it, or no prior on it.
.em_sm_prior <- function(model_state, Y) {
  zero <- function(sm) 0
  if (is.null(Y) || is.null(model_state$sm)) return(zero)
  w  <- model_state$sample_weights
  wt <- if (!is.null(w) && any(w != 1)) w else NULL
  tryCatch(.qn_sm_prior(model_state$sm, Y, wt), error = function(e) zero)
}

# The log-prior itself, in the same units as sum(sample_weights * log_prob_norm)
# -- an absolute quantity to be added to a total log-likelihood, never the
# per-observation one refine_lbfgs() works in.
.em_log_prior <- function(model_state, X, Y = NULL, marginals = NULL) {
  mm  <- model_state$mm
  K   <- model_state$n_components
  val <- 0

  # The class weights are free parameters, and carry their Dirichlet prior,
  # unless the structural model is supplying the class probabilities itself.
  # Priced once, at the outer level, regardless of whether the measurement
  # model underneath is flat or composite.
  if (!(!is.null(Y) && .supplies_class_probs(model_state$sm))) {
    a_lat <- .bayes_alpha(mm, "latent")
    if (a_lat > 0)
      val <- val + (a_lat / K) * sum(log(pmax(model_state$weights, 1e-300)))
  }

  if (is.null(marginals)) marginals <- .em_prior_marginals(model_state, X)

  fam_val <- .em_family_log_prior(mm, X, K, marginals, model_state$sample_weights)
  if (is.na(fam_val)) return(NA_real_)
  val + fam_val
}

# Is .em_log_prior() plus the structural prior zero at every parameter value?
# So it is when every Bayes constant is zero on families whose prior terms are
# each scaled by, and skipped at, their constant (the flat and per-item terms
# above, .qn_sm_prior()): a fit with the priors switched off, as plain ML
# asks. fit_single_init() then stops re-evaluating a zero every iteration --
# on a multiple-group fit the stacked data the per-item terms are handed was
# rebuilt each time. The growth families are left out: their priors are
# written elsewhere (.lcga_log_prior()).
.em_prior_zero_families <- c("bernoulli", "bernoulli_nan", "bernoulli_dif",
                             "multinoulli", "multinoulli_nan",
                             "ordinal", "ordinal_nan", "ordinal_dif",
                             "poisson", "poisson_nan", "zip", "zip_nan",
                             "negbin", "negbin_nan",
                             "gaussian_diag", "gaussian_diag_nan",
                             "gaussian_unit", "gaussian_unit_nan",
                             "cat_assoc", "located")
#
# Each family's term reads one constant, and only that one
# (.em_flat_family_log_prior()), so a constant no family of the model reads
# is not consulted: a binary fit with `categorical` and `latent` at zero has
# a zero prior whatever `poisson` is. Asking for all four made plain ML
# written as `list(categorical = 0, latent = 0, variances = 0)` -- the form
# the documentation gives -- miss the shortcut, and evaluate an exact zero
# on every iteration of every start.
.em_prior_family_const <- function(fam) {
  if (fam %in% c("bernoulli", "bernoulli_nan", "bernoulli_dif",
                 "multinoulli", "multinoulli_nan",
                 "ordinal", "ordinal_nan", "ordinal_dif",
                 "cat_assoc")) return("categorical")
  if (fam %in% c("poisson", "poisson_nan", "zip", "zip_nan",
                 "negbin", "negbin_nan")) return("poisson")
  if (fam %in% c("gaussian_diag", "gaussian_diag_nan")) return("variances")
  if (fam == "located") return(c("categorical", "variances"))
  character(0)
}
.em_prior_is_zero <- function(model_state) {
  mm   <- model_state$mm
  subs <- if (inherits(mm, "blocks")) mm$models else list(mm)
  zero <- function(x, nm) all(vapply(nm, function(n) .bayes_alpha(x, n) == 0, TRUE))
  zero(mm, "latent") &&
    all(vapply(subs, function(s) {
      fam <- class(s)[1]
      fam %in% .em_prior_zero_families &&
        zero(s, c("latent", .em_prior_family_const(fam)))
    }, TRUE)) &&
    (is.null(model_state$sm) ||
       zero(model_state$sm, c("latent", "categorical",
                              if (inherits(model_state$sm, c("distal_continuous",
                                                             "distal_continuous_pooled")))
                                "variances")))
}

# L-BFGS refinement after EM convergence — Penalised Maximum Likelihood (PM).
#
# EM converges to a Q-function fixed point, not necessarily the PM optimum.
# L-BFGS steps on the full penalised log-posterior climb past that fixed point.
#
# The objective uses a penalized maximum likelihood (PM) formulation:
#   log P(ϑ) = log L(X; ϑ) + log p(ϑ)
# where the priors (Bayes constants, all defaulting to 1 — see
# R/bayes_constants.R) are:
#   Weights  : (α_latent/K)    · Σ_k  log π_k
#   Bernoulli: (α_categorical/K) · Σ_k Σ_j [ π̂_j·log π_kj + (1-π̂_j)·log(1-π_kj) ]
#   Variances: −(α_variances/2K) · Σ_k Σ_j [ log σ²_kj + s²_j / σ²_kj ]
# with π̂_j the observed marginal probability of item j and s²_j its observed
# marginal variance ("conservative null model" in both cases).
#
# The variance term is not optional bookkeeping: it is what makes this objective
# *bounded*. Without it, L-BFGS re-optimises log(sd) with no constraint, and a
# class that has latched onto a few near-identical cases can drive one variance
# towards zero and the likelihood towards +Inf — walking straight through the
# M-step's regularisation, which is why that regularisation is now a matching
# prior rather than a floor (see m_step.gaussian_diag()). The term here and the
# one in the M-step read the same stored constant so the two stages cannot
# disagree about what is being maximised.
#
# Using the prior instead of box constraints is the correct approach: it lets
# the gradient pull parameters freely while the prior provides soft penalisation
# proportional to the evidence — which heavily stabilizes the estimation.
#
# Supported: bernoulli, bernoulli_nan, gaussian_diag, gaussian_diag_nan,
#            gaussian_unit, gaussian_unit_nan.
# No-op for nested models and other types. The missing-data (_nan) variants
# share the complete-data objective and gradient; observed-data masking is
# applied wherever the indicator matrix contributes, so refinement behaves
# consistently whether or not the data contain missing cells.
#
# Parameterisation (unconstrained):
#   bernoulli     : logit(pis) [K×J]  + log-ratio weights [K-1]
#   gaussian_diag : means [K×J] + log(sd) [K×J] + log-ratio weights [K-1]
#   gaussian_unit : means [K×J] + log-ratio weights [K-1]
#
# `.objective_only` is an internal hook, not part of the fitting path: it returns
# the packed starting values together with the value and gradient closures
# instead of running the optimiser. It exists so the analytical gradient can be
# checked against a finite-difference one directly, on the real objective rather
# than on a re-derivation of it — a wrong sign or a missing prior term still
# produces a fit that converges, so the only way to catch one is to differentiate
# the function the optimiser actually sees.
refine_lbfgs <- function(model_state, X, Y = NULL, max_iter = 500,
                         .objective_only = FALSE) {
  # A time-block (repeated-measures) model is refined on the same footing as a
  # flat one: its per-occasion parameter blocks are viewed as one wide matrix,
  # and `col_map` records which stacked column draws on which free column. Items
  # held equal across occasions therefore share a single free column, so L-BFGS
  # optimises the constrained parameterisation directly. For every other model
  # `col_map` is the identity and this reduces to the original code path.
  tb   <- .refine_time_block_view(model_state$mm)
  view <- tb %||% list(mm = model_state$mm, col_map = NULL)

  mm_type <- class(view$mm)[1]
  if (!mm_type %in% .refine_supported) return(model_state)
  if (isTRUE(view$mm$variances_equal)) return(model_state)   # see .is_refinable()
  if (!is.null(view$mm$constraints)) return(model_state)     # likewise
  if (!is.null(view$mm$prior_marginals)) return(model_state) # likewise
  if (inherits(view$mm, "nested")) return(model_state)
  # The parameterisation below packs the *pooled* class weights (K-1 log-ratios)
  # and has no slot for a class-membership regression. Where one is active the
  # class priors are P(class | covariates), not a single vector, so the polish
  # would maximise a different model from the one being fitted and then write its
  # measurement parameters back into it. It did exactly that: on a two-group
  # configural fit -- a model that is separable, so the joint log-likelihood must
  # equal the sum of the per-group fits -- the polish left a 0.26 deficit that
  # vanished to 0.0003 without it, and cut the number of restarts reaching the
  # best solution from 19 of 21 to 1 of 21, because it perturbed each restart
  # differently. EM alone is the whole estimator for these models.
  #
  # The same holds for every structural model in a one-step fit, not only the
  # ones that supply class probabilities: a distal outcome has no slot here
  # either, and its likelihood depends on the class. The polish then climbed the
  # measurement likelihood alone and wrote the result into a model whose
  # likelihood also carries the outcome, without asking whether that model had
  # improved. On a simulated three-class fit with a continuous distal outcome it
  # took a restart EM had left at -2463.80 down to -2493.96, moving item
  # probabilities by up to 0.48; with every restart damaged before ranking, the
  # search reported a peak 1.31 below the one 17 of 20 restarts reach without
  # it. EM, and the finish after it (which packs the whole model), are the
  # estimator for these fits too.
  if (!is.null(Y) && !is.null(model_state$sm)) return(model_state)
  # A state with a frozen block (the two-step estimator, see m_step_core())
  # has nothing this polish may move: it packs exactly the measurement
  # parameters and class weights that are being held fixed.
  if (length(model_state$frozen)) return(model_state)
  # K=1 has no weight parameters; the M-step already gives the exact analytic
  # solution (item marginals), so L-BFGS is a no-op and the K-2 index arithmetic
  # below produces an out-of-bounds sequence that triggers a sweep() warning.
  if (model_state$n_components == 1L) return(model_state)

  # Collapse the missing-data variants onto their complete-data family so the
  # packing, likelihood, and gradient branches treat them identically. Where the
  # data contain NA, the branches below mask the missing cells (na.rm); with
  # complete data they fall through to the faster matrix-multiply forms.
  fam    <- sub("_nan$", "", mm_type)
  has_na <- anyNA(X)

  K  <- model_state$n_components
  J  <- ncol(X)
  sw <- model_state$sample_weights

  col_map <- view$col_map %||% seq_len(J)
  if (length(col_map) != J) return(model_state)
  P <- max(col_map)                       # number of free parameter columns
  tied <- P < J
  # Index sets used to fold the full-column gradient onto the free columns.
  # factor() with explicit levels keeps the groups in free-column order; a bare
  # split() on integers would order them as strings (1, 10, 2, ...).
  map_groups <- if (tied)
    split(seq_len(J), factor(col_map, levels = seq_len(P))) else NULL

  # Sum the columns of a K x J gradient within each tie group -> K x P.
  fold_cols <- function(g)
    matrix(vapply(map_groups, function(gi) rowSums(g[, gi, drop = FALSE]),
                  numeric(K)), nrow = K, ncol = P)

  # Observed marginal probabilities — the "conservative null model"
  # as the centre of the Dirichlet prior for binary items. Under an equality
  # constraint the tied columns share one prior, centred on their pooled
  # marginal, matching the prior the constrained M-step applies.
  #
  # The marginal is weighted, as in m_step.bernoulli. An unweighted mean would
  # centre the prior on a different point from the one EM used, so the same data
  # supplied as a response-pattern table with frequency weights and as expanded
  # case-level rows would not give the same answer.
  X0     <- replace(X, is.na(X), 0)
  obs_w  <- (!is.na(X)) * sw
  marginal <- colSums(X0 * sw) / pmax(colSums(obs_w), 1e-12)
  if (tied)
    marginal <- vapply(map_groups, function(g) mean(marginal[g]), numeric(1))
  marginal <- pmax(pmin(marginal, 1 - 1e-7), 1e-7)

  # Observed marginal *variance* per free column — the centre of the prior on
  # the Gaussian class variances, and the exact counterpart of `marginal` above.
  #
  # Under a tie group this pools the way the constrained M-step pools: it is the
  # variance of the *stacked* data around the *stacked* mean, not the mean of
  # the per-column variances. The two coincide only when the tied columns share
  # a mean, and where they differ, taking the average would give the polish a
  # different prior from the one EM applied — which is the same class of bug
  # this whole term exists to fix, one level down. (m_step.blocks() estimates an
  # invariant item by stacking the blocks and calling the sub-model's M-step
  # once, so the marginal it computes is the stacked one by construction.)
  # All three priors are read off the emission, which carries the whole
  # `bayes_constants` list. They used to be hard-coded at 1 here while only
  # `variances` was read, so `bayes_constants = list(categorical = 0, latent = 0)`
  # — the documented escape hatch for an unregularized maximum-likelihood fit
  # — switched the priors off in the M-step and left them on in the polish. The
  # two stages then optimised different objectives, and the polish pulled the fit
  # back off the maximum-likelihood optimum it had been asked for: on a 4-class
  # binary LCA (n = 944) EM reached -2353.0021 and the polish returned
  # -2354.1164, converging to the same penalised point no matter where it began.
  alpha_var <- .bayes_alpha(view$mm, "variances")
  alpha_cat <- .bayes_alpha(view$mm, "categorical")
  alpha_lat <- .bayes_alpha(view$mm, "latent")
  s2_free <- if (fam == "gaussian_diag") {
    sum_w   <- colSums(obs_w)
    sum_wx  <- colSums(X0 * sw)
    sum_wx2 <- colSums(X0^2 * sw)
    pool <- function(cols) {
      swt <- sum(sum_w[cols])
      if (!is.finite(swt) || swt <= 0) return(1)
      mu <- sum(sum_wx[cols]) / swt
      v  <- sum(sum_wx2[cols]) / swt - mu^2
      if (!is.finite(v) || v <= 0) 1 else v
    }
    if (tied) vapply(map_groups, pool, numeric(1))
    else      vapply(seq_len(J), pool, numeric(1))
  } else NULL

  # ── Pack initial parameters ────────────────────────────────────────────────
  wts <- pmax(model_state$weights, 1e-15)
  log_ratio_w <- log(wts[-K] / wts[K])   # K-1 free weight params (last anchored = 0)

  # Free-column view of the starting values (identical to the full matrix when
  # nothing is tied; one representative column per group otherwise).
  free_cols <- if (tied) vapply(map_groups, function(g) g[1L], integer(1)) else
    seq_len(J)

  # Group blocks carry the prior m_step.blocks() applies there
  # (.em_blocks_family_log_prior()): every block's term for an item is centred
  # on the item's pooled marginal, a free item's with 1 / Bn of the prior mass
  # in each group and an item held equal across groups with all of it once.
  prior_mult <- rep(1, P)
  if (fam %in% c("bernoulli", "gaussian_diag") &&
      .em_group_pooled_prior(model_state$mm)) {
    Jb      <- model_state$mm$n_items
    item_of <- (seq_len(J) - 1L) %% Jb + 1L
    if (fam == "bernoulli") {
      s1 <- colSums(X0 * sw)
      s0 <- colSums(obs_w)
      m_item   <- vapply(seq_len(Jb), function(j)
        sum(s1[item_of == j]) / max(sum(s0[item_of == j]), 1e-12), numeric(1))
      marginal <- pmax(pmin(m_item[item_of[free_cols]], 1 - 1e-7), 1e-7)
    } else {
      # Each item's variance over all its group columns, i.e. over every case.
      s2_item <- vapply(seq_len(Jb), function(j) pool(which(item_of == j)),
                        numeric(1))
      s2_free <- s2_item[item_of[free_cols]]
    }
    col_tied <- if (tied) lengths(map_groups) > 1L else rep(FALSE, P)
    prior_mult <- ifelse(col_tied, 1, 1 / model_state$mm$n_blocks)
  }

  if (fam == "bernoulli") {
    pis  <- pmax(pmin(view$mm$parameters$pis[, free_cols, drop = FALSE],
                      1 - 1e-7), 1e-7)
    par0 <- c(qlogis(as.vector(pis)), log_ratio_w)   # K*P + K-1

  } else if (fam == "gaussian_diag") {
    means <- as.vector(view$mm$parameters$means[, free_cols, drop = FALSE])
    sds   <- sqrt(as.vector(view$mm$parameters$covariances[, free_cols, drop = FALSE]))
    par0  <- c(means, log(pmax(sds, 1e-7)), log_ratio_w)   # 2*K*P + K-1

  } else {  # gaussian_unit
    par0 <- c(as.vector(view$mm$parameters$means[, free_cols, drop = FALSE]),
              log_ratio_w)                                  # K*P + K-1
  }

  n_obs <- sum(sw)   # effective sample size (supports survey weights)

  # ── Penalised log-posterior + analytical gradient ──────────────────────────
  # Providing an analytical gradient to optim() eliminates the O(p) function
  # evaluations per iteration that numerical finite-difference gradient
  # estimation requires (p = K*J + K-1 ≈ 47 for K=4, J=11).  Without it,
  # L-BFGS spends ~50 * (p+1) ≈ 5700 function calls per fit; with it, the
  # inner loop reduces to ~50 * 4 ≈ 200 calls — a ~25x speedup that makes
  # refine_lbfgs fast at any sample size.
  #
  # The gradient derivations follow from the chain rule on the PM objective
  # PM(θ) = log L(X;θ) + log p(θ) and the reparameterisations:
  #   · Bernoulli pis on logit scale:  ∂PM/∂logit(π_kj) = Σ_i sw_i R_ik (x_ij − π_kj) + (m̂_j − π_kj)/K
  #   · Class weights on log-ratio:   ∂PM/∂lr_k = Σ_i sw_i (R_ik − w_k) + 1/K − w_k  (k < K)
  #   · Gaussian means (unit var):     ∂PM/∂μ_kj = Σ_i sw_i R_ik (x_ij − μ_kj)
  #   · Gaussian means (diag):         ∂PM/∂μ_kj = Σ_i sw_i R_ik (x_ij − μ_kj) / σ_kj²
  #   · Gaussian log-sd (diag):        ∂PM/∂log(σ_kj) = Σ_i sw_i R_ik [(x_ij−μ_kj)²/σ_kj² − 1]

  # Helper: given current params, compute neg-PM value AND gradient in one pass.
  neg_pm_and_grad <- function(par) {

    # ── Decode class weights ─────────────────────────────────────────────────
    n_w  <- K - 1L
    lr   <- c(par[(length(par) - n_w + 1):length(par)], 0)
    lr   <- lr - (max(lr) + log(sum(exp(lr - max(lr)))))
    log_w <- lr
    w_vec <- exp(log_w)

    # ── Decode measurement model ─────────────────────────────────────────────
    # Parameters are carried on the free columns and expanded to all stacked
    # columns through col_map, which is the identity unless items are tied.
    expand <- function(m) if (tied) m[, col_map, drop = FALSE] else m

    if (fam == "bernoulli") {
      pis_free <- .clamp_prob(matrix(plogis(par[seq_len(K * P)]), K, P))
      pis_p    <- expand(pis_free)
      if (has_na) {
        # Per-component sum with missing cells dropped (FIML). Slower than the
        # matrix multiply but the only NA-safe form.
        log_lik <- matrix(0, nrow(X), K)
        for (k in seq_len(K))
          log_lik[, k] <- rowSums(
            X * rep(log(pis_p[k, ]), each = nrow(X)) +
              (1 - X) * rep(log(1 - pis_p[k, ]), each = nrow(X)),
            na.rm = TRUE)
      } else {
        # Vectorised log-likelihood: n×K  (matrix multiply — no R for-loop over k)
        log_lik <- X %*% t(log(pis_p)) + (1 - X) %*% t(log(1 - pis_p))
      }

    } else if (fam == "gaussian_diag") {
      means_free <- matrix(par[seq_len(K * P)],             K, P)
      sds_free   <- pmax(matrix(exp(par[(K*P+1):(2*K*P)]),  K, P), 1e-7)
      means_p <- expand(means_free)
      sds_p   <- expand(sds_free)
      log_lik <- matrix(0, nrow(X), K)
      for (k in seq_len(K))
        log_lik[, k] <- rowSums(
          dnorm(X, mean = matrix(means_p[k,], nrow(X), J, byrow = TRUE),
                sd   = matrix(sds_p[k,],  nrow(X), J, byrow = TRUE), log = TRUE),
          na.rm = TRUE)

    } else {  # gaussian_unit
      means_free <- matrix(par[seq_len(K * P)], K, P)
      means_p    <- expand(means_free)
      log_lik <- matrix(0, nrow(X), K)
      for (k in seq_len(K))
        log_lik[, k] <- rowSums(
          dnorm(X, mean = matrix(means_p[k,], nrow(X), J, byrow = TRUE),
                sd = 1, log = TRUE), na.rm = TRUE)
    }

    # ── Posterior responsibilities (needed for both value and gradient) ───────
    # Every sweep() in this objective on the binary path is written as the
    # arithmetic it is (a value per row recycled down the columns, a value per
    # column repeated across the rows): the same numbers to the last bit,
    # without the aperm() copy sweep() makes on each call.
    log_joint <- log_lik + rep(log_w, each = nrow(log_lik))
    mx        <- .row_max(log_joint)
    log_norm  <- mx + log(rowSums(exp(log_joint - mx)))
    R         <- exp(log_joint - log_norm)   # n × K posteriors

    # ── Observed-data log-likelihood (normalised by n_obs for scale-invariance) ─
    obs_ll <- sum(sw * log_norm) / n_obs

    # ── Priors (also normalised by n_obs) ─────────────────────────────────────
    log_prior_w <- (alpha_lat / K) * sum(log_w) / n_obs
    log_prior_pis <- if (fam == "bernoulli" && alpha_cat > 0)
      alpha_cat * sum((prior_mult * marginal / K) %*% t(log(pis_free)) +
            (prior_mult * (1 - marginal) / K) %*% t(log(1 - pis_free))) / n_obs
    else 0

    # Truncated inverse-Wishart on the class variances (see the header). Written
    # on the free columns, so a tied item contributes its prior once — matching
    # the constrained M-step, which estimates it once from the stacked blocks.
    log_prior_var <- if (fam == "gaussian_diag" && alpha_var > 0) {
      var_free <- sds_free^2
      -0.5 * (alpha_var / K) *
        sum(sweep(log(var_free) + sweep(1 / var_free, 2, s2_free, "*"), 2,
                  prior_mult, "*")) / n_obs
    } else 0

    val <- -(obs_ll + log_prior_w + log_prior_pis + log_prior_var)

    # ── Analytical gradient ───────────────────────────────────────────────────
    swR <- R * sw                        # sw_i * R_ik,  n × K
    nk  <- colSums(swR)                  # Σ_i sw_i R_ik, length K

    grad <- numeric(length(par))

    # The data part of each gradient is computed on all stacked columns and then
    # folded onto the free columns; tied columns therefore accumulate the score
    # from every occasion they cover. The prior is added once per free column.
    if (fam == "bernoulli") {
      if (has_na) {
        # Missing cells inform neither item j's score nor its effective count,
        # so zero the missing contributions and count only observed cells per
        # item. With complete data nk_obs[k, ] == nk[k] and this reduces to the
        # matrix-multiply form below.
        obs    <- !is.na(X)
        X0     <- X; X0[!obs] <- 0
        nk_obs <- t(swR) %*% obs
        g_data <- t(swR) %*% X0 - pis_p * nk_obs
      } else {
        g_data <- t(swR) %*% X - pis_p * nk
      }
      if (tied) g_data <- fold_cols(g_data)
      # d/d logit(p) of (a/K)[m log p + (1-m) log(1-p)] = (a/K)(m - p).
      g_pis <- g_data + alpha_cat *
        ((matrix(marginal, K, P, byrow = TRUE) - pis_free) *
           rep(prior_mult, each = K)) / K
      grad[seq_len(K * P)] <- as.vector(-g_pis) / n_obs

    } else if (fam == "gaussian_diag") {
      g_mu  <- matrix(0, K, J)
      g_lsd <- matrix(0, K, J)
      for (k in seq_len(K)) {
        res_k <- sweep(X, 2, means_p[k,], "-")
        z2    <- sweep(res_k^2, 2, sds_p[k,]^(-2), "*")          # (x − μ)² / σ²
        g_mu[k,]  <- colSums(swR[,k] * sweep(res_k, 2, sds_p[k,]^(-2), "*"),
                             na.rm = has_na)
        g_lsd[k,] <- colSums(swR[,k] * (z2 - 1), na.rm = has_na)
      }
      if (tied) { g_mu <- fold_cols(g_mu); g_lsd <- fold_cols(g_lsd) }
      # Prior score, added once per free column (the data score above is summed
      # over every stacked column the free column covers; the prior is not).
      #   ∂/∂log σ_kj of −(α/2K)[log σ²_kj + s²_j/σ²_kj] = (α/K)(s²_j/σ²_kj − 1)
      if (alpha_var > 0)
        g_lsd <- g_lsd + (alpha_var / K) *
          sweep(sweep(1 / sds_free^2, 2, s2_free, "*") - 1, 2, prior_mult, "*")
      grad[seq_len(K * P)]  <- as.vector(-g_mu)  / n_obs
      grad[(K*P+1):(2*K*P)] <- as.vector(-g_lsd) / n_obs

    } else {  # gaussian_unit
      g_mu <- matrix(0, K, J)
      for (k in seq_len(K))
        g_mu[k,] <- colSums(swR[,k] * sweep(X, 2, means_p[k,], "-"), na.rm = has_na)
      if (tied) g_mu <- fold_cols(g_mu)
      grad[seq_len(K * P)] <- as.vector(-g_mu) / n_obs
    }

    # d/d eta_k of (a/K) sum_j log w_j = (a/K)(1 - K w_k) = a(1/K - w_k).
    g_w <- nk[seq_len(n_w)] - n_obs * w_vec[seq_len(n_w)] +
      alpha_lat * (1/K - w_vec[seq_len(n_w)])
    grad[(length(par) - n_w + 1):length(par)] <- -g_w / n_obs

    list(val = val, grad = grad)
  }

  # Wrapper returning just value (for optim fn=)
  neg_pm_val  <- function(par) neg_pm_and_grad(par)$val
  # Wrapper returning just gradient (for optim gr=)
  neg_pm_grad <- function(par) neg_pm_and_grad(par)$grad

  if (isTRUE(.objective_only))
    return(list(par0 = par0, fn = neg_pm_val, gr = neg_pm_grad, fam = fam,
                K = K, P = P, tied = tied))

  # ── Run L-BFGS with analytical gradient (unconstrained) ────────────────────
  fit <- tryCatch(
    optim(par0, neg_pm_val, gr = neg_pm_grad, method = "L-BFGS-B",
          control = list(maxit = max_iter, factr = 1e7)),
    error = function(e) NULL
  )
  if (is.null(fit) || fit$convergence > 1) return(model_state)

  # ── Unpack ────────────────────────────────────────────────────────────────
  par <- fit$par
  n_w <- K - 1L

  lr   <- c(par[(length(par) - n_w + 1):length(par)], 0)
  lr   <- lr - (max(lr) + log(sum(exp(lr - max(lr)))))
  model_state$weights <- exp(lr)

  expand_out <- function(m) if (tied) m[, col_map, drop = FALSE] else m
  refined <- list()

  if (fam == "bernoulli") {
    refined$pis <- expand_out(
      pmax(pmin(matrix(plogis(par[1:(K*P)]), nrow = K, ncol = P), 1-1e-7), 1e-7))

  } else if (fam == "gaussian_diag") {
    refined$means       <- expand_out(matrix(par[1:(K*P)], nrow = K, ncol = P))
    refined$covariances <- expand_out(
      matrix(exp(par[(K*P+1):(2*K*P)]), nrow = K, ncol = P)^2)

  } else {  # gaussian_unit
    refined$means <- expand_out(matrix(par[1:(K*P)], nrow = K, ncol = P))
  }

  # The refined parameters are decoded out of a flat numeric vector, so they
  # arrive with no dimnames at all. Without this the polish silently renames
  # every item to "Item_1, Item_2, ..." in the summaries -- most visibly on a
  # group-varying fit, where each block's table lost the indicator names.
  mm_before <- model_state$mm

  if (is.null(tb)) {
    for (nm in names(refined)) model_state$mm$parameters[[nm]] <- refined[[nm]]
  } else {
    # Scatter the wide refined matrix back into the per-occasion sub-models.
    model_state$mm <- .refine_time_block_write(model_state$mm, refined)
  }
  model_state$mm <- .restore_param_dimnames(model_state$mm, mm_before)

  # Re-run E-step with the refined parameters so log_resp and lower_bound
  # reflect the true post-refinement posteriors.
  e_res <- e_step(model_state, X, Y)
  model_state$log_resp    <- e_res$log_resp
  model_state$lower_bound <- e_res$log_prob_norm

  return(model_state)
}

# Copy the dimnames of every parameter matrix from `src` onto the matching
# matrix of `mm`, recursing through sub-model lists. Used after the refinement
# rebuilds parameters out of a flat vector; shapes are identical by construction,
# and a mismatch is skipped rather than treated as an error, since a lost label
# should never break a fit.
.restore_param_dimnames <- function(mm, src) {
  if (is.null(mm) || is.null(src)) return(mm)
  for (nm in names(mm$parameters)) {
    p <- mm$parameters[[nm]]
    q <- src$parameters[[nm]]
    if (is.matrix(p) && is.matrix(q) && identical(dim(p), dim(q)))
      dimnames(mm$parameters[[nm]]) <- dimnames(q)
  }
  if (!is.null(mm$models) && !is.null(src$models) &&
      length(mm$models) == length(src$models))
    mm$models <- Map(.restore_param_dimnames, mm$models, src$models)
  mm
}

# Run the EM loop for a single random initialization.
#
# `init_state` resumes from a state some earlier call already produced instead
# of drawing fresh starting values, which is what makes the two-stage search in
# fit_em() possible: a short first pass ranks the starts, and only the survivors
# are run on to convergence from exactly where they stopped.
fit_single_init <- function(model_state, X, Y, max_iter = 1000,
                            abs_tol = 1e-3, rel_tol = 1e-3, refine = TRUE,
                            init_state = NULL) {
  n_samples <- nrow(X)

  # Every emission now gets the tight rule. The loose default that used to apply
  # to refinable emissions rested on the premise that refine_lbfgs() climbs from
  # wherever EM stops to the optimum, so EM could stop early for free. Measured
  # on a validated 4-class binary LCA (n = 944, pure ML), that premise is false:
  #
  #   loose EM (abs 1e-3, rel 1e-3), no polish   -2354.2694
  #   loose EM + L-BFGS polish                   -2354.1320   (recovers 0.14)
  #   tight EM (abs 1e-4, rel 1e-8), no polish   -2353.0021   (recovers 1.27)
  #
  # The polish made up a ninth of what stopping early gave away, and the loss
  # scaled with the model: the same shortfall, three times over, was the whole
  # of a 3.5-unit gap below the converged maximum on a three-group configural fit.
  # A relative tolerance of 1e-3 also stops EM at an absolute change of about 2.4
  # units on a log-likelihood of -2354, which is far too coarse to *rank*
  # restarts, so it was quietly degrading the multi-start search as well.
  #
  # The polish still runs where it applies; it now starts from a converged fit
  # instead of substituting for one. An emission may still name its own rule by
  # carrying `em_tol`, which takes precedence.
  em_tol <- model_state$mm$em_tol %||% .em_tol_unpolished
  if (!is.null(em_tol)) {
    abs_tol <- em_tol$abs
    rel_tol <- em_tol$rel
  }
  # And it may hand a search's starts to the finish after a fixed number of
  # iterations (`em_finish_after`, below the loop), sooner where the finish has
  # the model's curvature in closed form (.qn_closed_curvature(),
  # R/qn_finish.R); a bootstrap replicate, which skips the finish, runs EM to
  # the ceiling as before.
  closed <- if (isTRUE(refine)) .qn_closed_curvature(model_state, Y)
  finish_after <- if (isTRUE(refine))
    closed$em_finish_after %||% model_state$mm$em_finish_after
  if (!is.null(finish_after)) max_iter <- min(max_iter, finish_after)

  if (is.null(init_state)) {
    model_state$weights <- rep(1 / model_state$n_components,
                               model_state$n_components)

    # Initialize parameters directly
    model_state$mm <- init_params(model_state$mm, X, NULL)
    if (!is.null(Y) && !is.null(model_state$sm)) {
      model_state$sm <- init_params(model_state$sm, Y, NULL)
    }
  } else {
    model_state$weights <- init_state$weights
    model_state$mm      <- init_state$mm
    if (!is.null(init_state$sm)) {
      model_state$sm <- init_state$sm
    } else if (!is.null(Y) && !is.null(model_state$sm)) {
      # A resumed state produced by the two-stage search always carries its own
      # structural model, but a warm start built from a measurement-only fit
      # (see `warm_start` in fit_em()) has nothing to say about it, and an
      # emission that never saw init_params() has no parameters for m_step_core
      # to update.
      model_state$sm <- init_params(model_state$sm, Y, NULL)
    }
  }

  # Initialize scalar trackers for convergence
  prev_total_ll <- -Inf
  converged <- FALSE
  n_iter <- 0

  # The log-prior term, evaluated at whatever parameters the state holds when
  # called -- data-dependent (via the cached marginals) but not iteration-
  # dependent, so it is safe to call again after every M-step. `use_pen` is
  # decided once, off the initial state, since coverage is a property of the
  # emission family, not of where EM currently is.
  prior_marg <- tryCatch(.em_prior_marginals(model_state, X), error = function(e) NULL)
  sm_prior   <- .em_sm_prior(model_state, Y)
  log_prior_of <- function(st)
    tryCatch(.em_log_prior(st, X, Y, prior_marg) + sm_prior(st$sm),
             error = function(e) NA_real_)
  use_pen <- !is.na(log_prior_of(model_state))
  if (use_pen && .em_prior_is_zero(model_state)) log_prior_of <- function(st) 0
  spike_at <- .em_spike_check(model_state, X)

  # An emission whose EM crawls may ask for it to be accelerated
  # (.em_squarem() below); every other emission runs the plain loop. Asked
  # as "unconditional", only while no structural model is being estimated
  # alongside it.
  sq_on <- isTRUE(model_state$mm$em_squarem) ||
    (identical(model_state$mm$em_squarem, "unconditional") &&
       (is.null(Y) || is.null(model_state$sm)))
  sq <- if (sq_on)
    .em_squarem(model_state, X, Y, max_iter, abs_tol, rel_tol,
                function(st) {
                  v <- sum(st$sample_weights * e_step(st, X, Y)$log_prob_norm)
                  if (use_pen) v + log_prior_of(st) else v
                })
  if (!is.null(sq)) {
    model_state     <- sq$state
    converged       <- sq$converged
    n_iter          <- sq$n_iter
    e_res           <- sq$e_res
    log_prob_vector <- e_res$log_prob_norm
  }

  for (iter in if (is.null(sq)) 1:max_iter else integer(0)) {
    # 1. E-STEP
    e_res <- e_step(model_state, X, Y, resp = TRUE)

    # A start that has reached a degenerate spike is stopped there: fit_em()
    # sets it aside whatever it does next, and from here it only creeps on
    # towards the floor, for thousands of iterations. Checked on the
    # parameters the E-step just used, so the state returned is consistent.
    if (!is.null(spike_at) && iter %% .em_spike_every == 0L &&
        spike_at(model_state, e_res$log_prob - e_res$log_prob_norm)) {
      log_prob_vector <- e_res$log_prob_norm
      n_iter <- iter
      model_state$spike_stopped <- TRUE
      break
    }

    # Store the FULL VECTOR in the model state (for weights/BIC)
    log_prob_vector <- e_res$log_prob_norm

    # Calculate the SCALAR TOTAL LL for the convergence check
    # This uses the weights we added to support survey data!
    current_total_ll <- sum(model_state$sample_weights * log_prob_vector)
    if (use_pen)
      current_total_ll <- current_total_ll + log_prior_of(model_state)

    # 2. CONVERGENCE CHECK (Using scalars)
    if (iter > 1) {
      change <- current_total_ll - prev_total_ll

      if (!is.na(change) && (abs(change) < abs_tol || abs(change / max(abs(prev_total_ll), 1e-9)) < rel_tol)) {
        converged <- TRUE
        n_iter <- iter
        model_state$lower_bound <- log_prob_vector # Final vector storage
        break
      }
    }

    # 3. M-STEP: Update parameters
    model_state <- m_step_core(model_state, X, Y, NULL, resp = e_res$resp)

    # Prepare for next iteration
    prev_total_ll <- current_total_ll
    n_iter <- iter
  }

  model_state$converged <- converged
  model_state$n_iter <- n_iter
  model_state$lower_bound <- log_prob_vector # Ensure the vector is returned
  model_state$log_resp <- e_res$log_resp %||% (e_res$log_prob - e_res$log_prob_norm)

  # L-BFGS refinement per restart so all restarts compete on PM likelihood.
  # With analytical gradients this is fast (~0.3s at n=5000), so the n_init-fold
  # cost is acceptable and selection bias from EM-only ranking is avoided.
  # Skipped when refine = FALSE (BLRT bootstrap replicates).
  #
  # A start still climbing at its emission's `em_finish_after` is handed to the
  # Newton-type finish (R/qn_finish.R) there, and competes on where the finish
  # takes it; a start that EM converged leaves as it always did. A start the
  # spike check stopped is set aside whatever the finish would do with it, so
  # it is not finished.
  #
  # A start with a class already thinner than `.one_score_ratio` of the data
  # in some direction (.em_slide_check()) is run on with plain EM first, for
  # up to `.em_settle_iter` iterations with the spike check on. Such a start
  # is either sliding onto a pile of tied scores or settling on a maximum
  # with a thin class, and at `em_finish_after` the two look alike. A slide
  # carries on to the spike, which the check stops; a maximum converges
  # there. The finish cannot tell them apart and is the costly way to try:
  # its curvature along a vanishing direction is near singular, so on a
  # slide it climbs to the spike in a minute instead of a second, and on a
  # maximum it stops unconverged with a large gradient. Unconverged, a thin
  # start was then set aside as a slide (.em_state_degenerate()) though it
  # sat on a maximum the search wanted (RECORDS.md, "Book FC GMM-CV K 4: our
  # -2151.747 is a true maximum"). A start still unconverged and
  # still that thin after the run-on is a slide, which the search sets aside
  # (.em_state_degenerate()), and is not finished either; one whose class
  # widened again goes to the finish as before.
  slide_at <- if (!is.null(finish_after) && !converged &&
                    !isTRUE(model_state$spike_stopped))
    .em_slide_check(model_state, X)
  still_thin <- FALSE
  if (!is.null(slide_at) && slide_at(model_state)) {
    on <- fit_single_init(model_state, X, Y, max_iter = .em_settle_iter,
                          abs_tol = abs_tol, rel_tol = rel_tol, refine = FALSE,
                          init_state = model_state)
    on$n_iter <- n_iter + on$n_iter
    model_state <- on
    converged <- isTRUE(on$converged)
    n_iter <- on$n_iter
    still_thin <- !converged && slide_at(model_state)
  }
  if (!is.null(finish_after) && !converged && !still_thin &&
      !isTRUE(model_state$spike_stopped)) {
    fin <- .qn_finish_mixture(model_state, X, Y,
                              maxit = closed$start_maxit %||% 500L)
    if (!is.null(fin)) { fin$n_iter <- n_iter; model_state <- fin }
  }
  #
  # A profile model -- Gaussian items, no structural model estimated alongside
  # -- skips the per-start polish: the finish takes the leading starts to the
  # maximum, and on a profile model every start's polish was a third of the
  # search for no change in where the fit ends, which start leads or how many
  # replicate it (graded on seven stress sets, missing data among them).
  polish <- isTRUE(refine) &&
    !(class(model_state$mm)[1] %in% .em_polish_skip &&
        (is.null(Y) || is.null(model_state$sm)))
  if (polish) model_state <- refine_lbfgs(model_state, X, Y)

  return(model_state)
}

# EM accelerated by squared extrapolation (SQUAREM; Varadhan & Roland, 2008),
# for an emission that asks for it by carrying `em_squarem = TRUE` (or
# "unconditional": only when no structural model is estimated). Two EM
# steps from theta_0 give r = theta_1 - theta_0 and v = (theta_2 - theta_1) - r;
# the step length alpha = -|r| / |v| (at most -1) extrapolates along the path
# the two steps trace, to theta_0 - 2 alpha r + alpha^2 v, and one more EM step
# from there stabilises it. The extrapolated point is kept only when it scores
# at least as well as theta_2, so every cycle climbs at least as far as two
# plain EM steps would. The coordinates are the ones the Newton-type finish
# works on (.qn_mixture_layout(), R/qn_finish.R), so the class sizes move on
# the logit scale and every constraint the packing encodes holds by
# construction. `objective(state)` is the quantity fit_single_init() stops
# on. Returns NULL where the model has no packing, and the caller runs plain
# EM instead.
.em_squarem <- function(model_state, X, Y, max_iter, abs_tol, rel_tol,
                        objective) {
  lay <- .qn_mixture_layout(model_state, Y)
  if (is.null(lay)) return(NULL)
  em   <- function(s) m_step_core(s, X, Y, NULL, resp = e_step(s, X, Y, resp = TRUE)$resp)
  pack <- function(s) .qn_mixture_layout(s, Y)$par
  st <- model_state
  f0 <- objective(st)
  it <- 0L
  converged <- FALSE
  while (it < max_iter) {
    s1 <- em(st); s2 <- em(s1); it <- it + 2L
    f2 <- objective(s2)
    new <- s2; fnew <- f2
    p0 <- pack(st); r <- pack(s1) - p0; v <- pack(s2) - p0 - 2 * r
    nv <- sqrt(sum(v^2))
    # A state that changed how it packs its parameters between the two steps
    # (.sn_to_natural(), R/structured_normal.R) is not extrapolated across.
    same <- identical(st$mm$theta_nat, s2$mm$theta_nat)
    if (same && is.finite(f2) && is.finite(nv) && nv > 1e-12) {
      a  <- min(-sqrt(sum(r^2)) / nv, -1)
      sj <- tryCatch(em(.qn_mixture_unpack(st, lay, p0 - 2 * a * r + a^2 * v)),
                     error = function(e) NULL)
      it <- it + 1L
      fj <- if (is.null(sj)) -Inf else
        tryCatch(objective(sj), error = function(e) -Inf)
      if (is.finite(fj) && fj >= f2) { new <- sj; fnew <- fj }
    }
    change <- fnew - f0
    st <- new
    f_prev <- f0; f0 <- fnew
    if (!is.na(change) && (abs(change) < abs_tol ||
                           abs(change / max(abs(f_prev), 1e-9)) < rel_tol)) {
      converged <- TRUE
      break
    }
  }
  list(state = st, converged = converged, n_iter = it, e_res = e_step(st, X, Y))
}

# Multi-start EM
#
# An emission whose EM is slow may ask for a two-stage search by carrying
# `em_stage1`, and for a higher iteration ceiling by carrying `em_max_iter`.
# Both are opt-in: an emission that declares neither runs exactly the loop it
# always did.
#
# `warm_start` is a function of (model_state, X, Y) returning a state to run as
# one extra restart alongside the random ones, or NULL to add none. Random
# starts search the whole parameter space uniformly, which is the wrong prior
# for a model whose parameters are split into per-group blocks that only mean
# the same thing when their classes are aligned; a start built from a fitted
# restriction of the model is in the aligned basin by construction. It competes
# on log-likelihood like any other restart, so a warm start that turns out to be
# a poor one costs a restart and changes nothing else.
# The `warm_start` function behind `refine_from`: seed one run from a fitted
# model's own converged parameters. Unlike .group_prevalence_warm_start(), which
# anchors a *restricted* fit to an unrestricted donor, this is the same model
# resumed, so every block is copied verbatim and the first E-step begins exactly
# where the donor's last one ended.
.mixture_refine_warm_start <- function(donor) {
  force(donor)
  function(model_state, X, Y) {
    mm <- .copy_emission_parameters(init_params(model_state$mm, X, NULL),
                                    donor$mm)
    if (is.null(mm))
      stop("`refine_from` has a measurement model of a different shape from ",
           "the one this fit asks for, so its solution cannot be continued.",
           call. = FALSE)
    model_state$mm <- mm
    if (!is.null(donor$weights) &&
        length(donor$weights) == model_state$n_components)
      model_state$weights <- donor$weights
    # The structural model is copied only when it is the same shape. When it is
    # not -- a fit that adds covariates the donor did not have, say -- a freshly
    # initialised one stands and the first M-step fits it to the donor's own
    # posteriors, which is the closest thing to "resume" that still exists.
    # Only the parameters a fresh model starts with are carried over: a fitted
    # covariate model also holds its Hessian and robust variance, which the next
    # M-step recomputes, and which a fresh one lacks. With no `Y` (the first
    # step of a stepwise fit) there is no structural model to start yet.
    if (!is.null(model_state$sm) && !is.null(Y)) {
      fresh <- init_params(model_state$sm, Y, NULL)
      sm <- NULL
      if (!is.null(donor$sm)) {
        src <- donor$sm
        src$parameters <- src$parameters[intersect(names(src$parameters),
                                                   names(fresh$parameters))]
        sm <- .copy_emission_parameters(fresh, src)
      }
      model_state$sm <- if (is.null(sm)) fresh else sm
    }
    model_state
  }
}

# The search never reads the copy of the indicators a fit keeps for its
# methods (`model_state$data`, the full rows, where `X` here may be the
# pattern table), but every restart sent to a worker carried it both ways:
# the function each worker runs encloses the search's frame, and every
# fitted restart came back with a copy. At n = 61,000 that was 5 MB of an
# 8 MB restart, and it made a start on a worker three times as slow as the
# same start run alone. So it is set aside here, one frame above the one the
# workers' functions enclose, and put back on the state returned.
fit_em <- function(model_state, X, Y, ...) {
  held <- model_state$data
  model_state$data <- NULL
  best <- .fit_em_search(model_state, X, Y, ...)
  if (!is.null(best)) best$data <- held
  best
}

# The seed of random start `i` under `random_state`. Seeding start i with
# `random_state + i` made neighbouring seeds share all but one start
# (random_state = 1 and 2 drew the same 49 of 50), so trying another seed
# to check a maximum repeated almost the same search. Multiplying by a large
# prime before adding `i` keeps each start reproducible on its own while
# sending neighbouring seeds to unrelated stretches of the generator. The
# arithmetic is in doubles, exact below 2^53, and reduced to set.seed()'s
# integer range.
.start_seed <- function(random_state, i)
  as.integer((random_state * 100003 + i) %% 2147483647)

.fit_em_search <- function(model_state, X, Y, n_init = 1, max_iter = 1000,
                           random_state = NULL, refine = TRUE, warm_start = NULL,
                           n_cores = 1L) {
  # Every argument is evaluated here, before any function is sent to a worker.
  # An argument still unevaluated is a promise that holds the caller's frame,
  # and serialising the workers' functions serialises it: `refine`, read only
  # inside them, carried fit_mixture()'s whole frame (every copy of the data,
  # 40 MB at n = 61,000) to the workers with every restart.
  force(model_state); force(X); force(Y); force(n_init); force(max_iter)
  force(random_state); force(refine); force(warm_start); force(n_cores)

  # An emission may raise the ceiling on itself, but never lower one the caller
  # asked for: `max_iter` is a documented argument of fit_mixture().
  em_max <- model_state$mm$em_max_iter
  if (!is.null(em_max)) max_iter <- max(max_iter, em_max)

  run_from <- function(state)
    fit_single_init(model_state, X, Y, max_iter = max_iter, refine = refine,
                    init_state = state)

  # The warm start used to need the tight rule spelled out here, because the
  # default was relative to the log-likelihood's own magnitude and so fired after
  # six iterations while the warm start still had hundreds of units of climbing
  # to do along a ridge. Every start now gets the tight rule (see
  # fit_single_init()), so the warm start is no longer a special case and runs
  # through the same path as the rest.
  #
  # The general point is worth keeping. Biernacki, Celeux and Govaert (2003,
  # p. 568), setting up the standard comparison of EM initialisation strategies:
  # "We do not use stopping criteria based on the relative change of the
  # estimates or loglikelihood because the slow convergence of the EM makes such
  # criteria hazardous." Their own short runs stop on progress relative to
  # progress *made so far*, (L^q - L^{q-1}) / (L^q - L^0) — scale-free in the way
  # that matters, where a rule relative to |L| is not.
  run_warm <- run_from

  # Restarts are ranked, and stopped, on the same penalised objective the
  # M-step and refine_lbfgs() maximise -- see .em_log_prior() above and
  # DECISIONS.md, "Part 47 -- three questions answered", section A. Every
  # family the engine can fit is covered, including `blocks` and `nested`;
  # falling back to the plain log-likelihood happens only where the exact
  # prior cannot be written down (a sub-model outside .em_prior_supported),
  # and then for the whole fit, never for part of it. The marginals are cached
  # on first use rather than computed up front, because a polytomous
  # emission's `max_val` is inferred by init_params() and is not yet known on
  # the state this closure is built from.
  rank_marg  <- NULL
  rank_smp   <- NULL
  marg_ready <- FALSE
  ll_of <- function(s) {
    ll <- sum(s$sample_weights * s$lower_bound)
    if (!marg_ready) {
      rank_marg  <<- tryCatch(.em_prior_marginals(s, X), error = function(e) NULL)
      rank_smp   <<- .em_sm_prior(s, Y)
      marg_ready <<- TRUE
    }
    lp <- tryCatch(.em_log_prior(s, X, Y, rank_marg) + rank_smp(s$sm),
                   error = function(e) NA_real_)
    if (is.na(lp)) ll else ll + lp
  }

  # The starting values of every restart, drawn here rather than inside the fit.
  #
  # init_params() is the only consumer of the random number stream on this path:
  # neither the EM iterations nor the L-BFGS polish draws. Building the starts in
  # restart order therefore takes exactly the numbers the sequential loop took,
  # in the same order, and leaves each fit a deterministic function of the state
  # it is handed. That is what allows the restarts to run on workers without
  # moving a fitted value, at any `n_cores`.
  #
  # The branch below mirrors the one fit_single_init() takes when `init_state`
  # is NULL, so a start built here is the start it would have built itself.
  make_inits <- function(n) lapply(seq_len(n), function(i) {
    if (!is.null(random_state)) set.seed(.start_seed(random_state, i))
    st <- model_state
    st$weights <- rep(1 / st$n_components, st$n_components)
    st$mm      <- init_params(st$mm, X, NULL)
    if (!is.null(Y) && !is.null(st$sm)) st$sm <- init_params(st$sm, Y, NULL)
    st
  })

  # Every restart's final log-likelihood, reported with the count of restarts
  # that found the best solution (finish() below). A maximum reached once out of twenty is
  # a different object from one reached nineteen times: the first says the search
  # may simply have been lucky and a different seed could beat it, the second
  # that the surface has been mapped. This is the standard multi-start report in
  # the latent class literature, and it costs nothing here because the values
  # are computed anyway.
  # Attached to the winning state at the end.
  final_lls <- numeric(0)
  record <- function(ll, kdel = NA_real_) {
    final_lls   <<- c(final_lls, ll)
    final_kdels <<- c(final_kdels, kdel)
    invisible(NULL)
  }

  # The same score with the single best-fitted case removed (.k_deleted_ll()),
  # kept per restart so the reported maximum can be checked against the others
  # once that case is gone. Taken on the ranking scale, `ll_of()`, so that with
  # the default constants a disagreement means one case decided the ranking and
  # not that the prior did; with the constants at zero it is the plain
  # 1-deleted log-likelihood. Reported only: nothing here is consulted by the
  # search.
  final_kdels <- numeric(0)
  kdel_of <- function(s)
    .k_deleted_ll(s$lower_bound, s$sample_weights, 1, total = ll_of(s))

  # The Newton-type finish (R/qn_finish.R) takes the leading end points on to
  # the maximum and the best of those is reported. It is part of the
  # refinement, so `refine = FALSE` -- the path bootstrap replicates take --
  # skips it.
  qn_finish <- function(states, best) {
    if (!isTRUE(refine) || is.null(best)) return(best)
    fin <- .qn_finish_search(states, ll_of, X, Y)
    if (!is.null(fin) && ll_of(fin) > ll_of(best)) fin else best
  }

  # `start_lls` stay EM's end points; the count is of the restarts that reached
  # the reported solution, read off their per-case log-likelihoods rather than
  # their scores, which EM leaves short of the maximum the finish reports
  # (.qn_n_replicated()).
  finish <- function(best, states, kept = rep(TRUE, length(final_lls))) {
    if (is.null(best)) return(best)
    lls <- final_lls[kept]
    best$start_lls    <- final_lls
    best$n_starts     <- length(lls)
    best$n_replicated <- .qn_n_replicated(
      lapply(Filter(Negate(is.null), states), `[[`, "lower_bound"),
      best$lower_bound, best$sample_weights, origin = best$qn_origin) %||%
      sum(abs(lls - max(lls)) <= 1e-2)
    best$qn_origin    <- NULL
    # Every restart's end point, measurement and structural blocks with its
    # score, for a caller that starts a second search from them (the one-step
    # FIML fit, .fiml_onestep_starts()). Asked for by flag; nothing else
    # carries them.
    if (isTRUE(model_state$keep_end_states))
      best$end_states <- lapply(Filter(Negate(is.null), states), function(s)
        list(mm = s$mm, sm = s$sm, score = ll_of(s)))
    # What was asked for, carried alongside what converged. On the staged path
    # only the survivors reach record(), so `n_starts` there is three however
    # many restarts were requested, and a report built on it alone would say a
    # 50-start search had been a 10-start one.
    best$n_requested  <- n_init
    # The spike check: does another converged restart beat the reported one
    # once each loses its single best-fitted case? Compared only over the
    # restarts that competed (`kept`), and with the replication tolerance
    # above, so restarts that found the same maximum never disagree.
    best$kdel_ll   <- kdel_of(best)
    others         <- c(final_kdels[kept], best$kdel_ll)
    best$kdel_best <- if (any(is.finite(others))) max(others, na.rm = TRUE)
                      else NA_real_
    best$kdel_disagrees <- is.finite(best$kdel_ll) && is.finite(best$kdel_best) &&
      best$kdel_best - best$kdel_ll > 1e-2
    best
  }

  # Ranks the converged restarts and finishes the leaders. A restart that ended
  # on a degenerate point of an unbounded likelihood (.em_state_degenerate():
  # a class sitting on one value of data its own variance governs) is
  # counted as one that did not converge, and the rest compete as usual. Its
  # score is the largest of all by construction, so ranking it would hand the
  # fit, and the finish's band, to the spike: the meaningful maximum sits below
  # it, unfinished. Where every restart ended that way there is nothing else to
  # report, and the best of them is returned with `all_degenerate` set for the
  # model's own warning. With no degenerate restart this is the plain ranking,
  # in the same order, so such a fit does not move.
  #
  # A search that refills until enough admissible starts stand (the staged
  # search below, `stage$refill = "until_kept"`) also runs on a winner that
  # is still climbing (.em_still_climbing()). Such a winner can be a class
  # sliding slowly onto a pile of tied scores that has not yet crossed the
  # degeneracy screen's line, and where one survivor slides others may too:
  # every survivor EM left unconverged is then run on with plain EM, in
  # parallel, until it converges or the spike check stops it (a slide is
  # stopped within a few dozen iterations), and the ranking and the finish
  # are taken once more. A slide crosses the line and is set aside; a
  # maximum settles and competes where it settled. Run on one winner at a
  # time instead, each slide cost a finish run to its iteration cap before
  # the next could be looked at. Every other search ranks once.
  select <- function(fitted) {
    final_lls   <<- numeric(0)
    final_kdels <<- numeric(0)
    guard <- identical(stage$refill, "until_kept") && isTRUE(refine)
    repeat {
      bad  <- vapply(fitted, function(s) .em_state_degenerate(s, X), logical(1))
      kept <- if (all(bad)) rep(TRUE, length(bad)) else !bad
      best_i <- NA_integer_
      best_total_ll <- -Inf
      for (i in which(kept)) {
        current_ll <- ll_of(fitted[[i]])
        if (is.na(best_i) || current_ll > best_total_ll) {
          best_total_ll <- current_ll
          best_i        <- i
        }
      }
      top <- qn_finish(fitted[kept], fitted[[best_i]])
      if (!guard || all(bad) || !.em_still_climbing(top)) break
      run <- which(kept & !vapply(fitted, function(s) isTRUE(s$converged), logical(1)))
      if (!length(run)) break
      fitted[run] <- .par_lapply(fitted[run],
        .em_restart_runner(model_state, X, Y, max_iter, FALSE), n_cores = n_cores)
      guard <- FALSE
    }
    for (i in seq_along(fitted)) record(ll_of(fitted[[i]]), kdel_of(fitted[[i]]))
    best <- finish(top, fitted[kept], kept)
    if (!is.null(best) && any(bad)) {
      best$start_degenerate <- bad
      best$n_set_aside      <- if (all(bad)) 0L else sum(bad)
      best$all_degenerate   <- all(bad)
    }
    best
  }

  # Built once, before either search below, so that a failure to build one is
  # reported (and tolerated) in a single place. The warm start is deterministic,
  # so it is unaffected by the seed handling in the loops.
  warm <- NULL
  if (is.function(warm_start)) warm <- warm_start(model_state, X, Y)

  stage <- model_state$mm$em_stage1 %||% .em_table_stage(model_state$mm)

  # A warm start may offer several states (`em_warm_list`): the first is the
  # one it would have offered alone, the rest are variants of it (a group
  # fit's classes under other orderings within one group,
  # .group_cons_warm()). Every variant gets the short pass, and the first plus
  # the best `keep - 1` of the others by the penalised objective after it go
  # on to the full run, so the first is never dropped and the list can only
  # add maxima. A variant goes on only if it leads the first after the short
  # pass: one that trails it there is climbing the first's hill or a lower
  # one, and on fits where no other order is better that rule spares two
  # full runs. The variants are ranked only against each other, never
  # against the random starts: they share the first one's basin structure,
  # which a short pass compares fairly.
  warms <- if (is.null(warm)) list() else if (!inherits(warm, "em_warm_list"))
    list(warm) else unclass(warm)
  if (length(warms) > 1L) {
    keep  <- min(length(warms), attr(warm, "keep") %||% 3L)
    short <- .par_lapply(warms, .em_restart_runner(model_state, X, Y,
                                                   stage$iter %||% 20L, FALSE),
                         n_cores = n_cores)
    lls   <- vapply(short, ll_of, numeric(1))
    lls[!is.finite(lls)] <- -Inf
    rest  <- 1L + order(-lls[-1L])[seq_len(keep - 1L)]
    rest  <- rest[lls[rest] > lls[1L] + 1e-8 * abs(lls[1L])]
    warms <- short[c(1L, rest)]
  }
  if (!is.null(stage) && n_init > 1L) {
    # Stage 1 — rank the starting values cheaply.
    #
    # Where each iteration is expensive and hundreds are needed, running every
    # restart to convergence spends nearly all of its time climbing hills that
    # are then discarded. A short pass separates the promising basins from the
    # hopeless ones for a fraction of the cost, and only the survivors are run
    # on. This is the standard two-stage multi-start scheme, used for exactly the
    # same reason, and the survivors resume from where stage 1 left them rather
    # than restarting, so nothing is thrown away.
    candidates <- .par_lapply(make_inits(n_init),
      .em_restart_runner(model_state, X, Y, stage$iter, FALSE),
      n_cores = n_cores)
    lls  <- vapply(candidates, ll_of, numeric(1))
    # A start already on a degenerate point after the short pass (a class on
    # one value, .em_state_degenerate()) is ranked behind every other: its
    # score is the highest by construction, and on data with a floor or a
    # ceiling such starts can fill the whole shortlist.
    cbad <- vapply(candidates, function(s)
      .em_state_degenerate(s, X, final = FALSE), logical(1))
    ord    <- order(cbad, -lls)
    n_keep <- min(n_init, max(stage$min_keep, ceiling(stage$frac * n_init)))

    # The seed is restored so that the second stage of a given start draws the
    # same random numbers it would have drawn in a single-stage run; nothing
    # below uses them today, but a stochastic M-step later would.
    # The warm start (`extra`) runs in the survivors' batch rather than alone
    # after it: it draws no random numbers, so its fit is the same wherever
    # it runs, and a lone run after the batch was a serial tail on every
    # staged search (3 of a multiple-group fit's 20 s at n = 30,000).
    run2 <- function(ix, extra = list()) .par_lapply(c(lapply(ix, function(i)
      list(seed = if (!is.null(random_state)) .start_seed(random_state, i),
           st = candidates[[i]])), lapply(extra, function(st) list(st = st))),
      .em_restart_runner(model_state, X, Y, max_iter, refine, seeded = TRUE),
      n_cores = n_cores)
    fitted <- run2(ord[seq_len(n_keep)], warms)
    warm_fit <- list()
    if (length(warms)) {
      at       <- length(fitted) - length(warms) + seq_along(warms)
      warm_fit <- fitted[at]
      fitted   <- fitted[-at]
    }

    # A survivor that ends degenerate is set aside by select(), and the next
    # starts in line take its place, once: as many as were set aside, from
    # those that had not already collapsed in stage 1. Once and not until
    # `n_keep` survivors stand, because on data where nearly every start
    # collapses (a scale's floor) refilling to the end runs nearly every
    # start to the iteration ceiling, which is the cost the staging exists
    # to avoid. Where no survivor collapses this is the plain two-stage
    # search, unchanged.
    #
    # A model can ask instead for the refill to go on down the list until
    # `n_keep` admissible survivors stand (`stage$refill = "until_kept"`).
    # A second-order growth mixture with class-specific growth variances
    # does: on data with a pile of tied scores its spikes outscore its
    # admissible maxima after the short pass, so the whole shortlist and the
    # one refill can all be spikes while the admissible maximum sits further
    # down, among the starts that had not yet narrowed. Its spikes are
    # stopped within a few dozen iterations (the spike check in
    # fit_single_init()), so the refill costs little; the list is never
    # extended past the `n_init` starts drawn.
    bad   <- vapply(fitted, function(s) .em_state_degenerate(s, X), logical(1))
    tried <- ord[seq_len(n_keep)]
    if (identical(stage$refill, "until_kept")) {
      pos <- n_keep
      while (sum(!bad) < n_keep && pos < n_init) {
        nxt <- ord[(pos + 1L):min(n_init, pos + max(n_cores, n_keep - sum(!bad)))]
        pos <- pos + length(nxt)
        tried <- c(tried, nxt)
        nxt <- nxt[!cbad[nxt]]
        if (!length(nxt)) next
        more   <- run2(nxt)
        fitted <- c(fitted, more)
        bad    <- c(bad, vapply(more, function(s) .em_state_degenerate(s, X), logical(1)))
      }
    } else {
      nxt <- ord[n_keep + seq_len(min(sum(bad), n_init - n_keep))]
      tried <- c(tried, nxt)
      nxt <- nxt[!cbad[nxt]]
      if (length(nxt)) fitted <- c(fitted, run2(nxt))
    }

    # The warm start skips stage 1: ranking it against random starts on a short
    # pass would defeat its purpose, since the basin it seeds is the one a short
    # pass is worst at recognising (the GMM measurements in the roadmap).
    fitted <- c(fitted, warm_fit)
    best <- select(fitted)
    if (isTRUE(stage$replicate)) repeat {
      if (is.null(best) || 2 * (best$n_replicated %||% 0) >= best$n_starts) break
      rest <- setdiff(ord, tried)
      rest <- rest[!cbad[rest]]
      if (!length(rest)) break
      nxt   <- rest[seq_len(min(n_keep, length(rest)))]
      tried <- c(tried, nxt)
      fitted <- c(fitted, run2(nxt))
      best   <- select(fitted)
    }
    return(best)
  }

  # Every restart is built here, in restart order, and then fitted. Splitting
  # the draw from the fit is what lets the fits run on workers: see make_inits().
  # Each restart includes L-BFGS refinement so selection is by PM likelihood.
  fitted <- .par_lapply(make_inits(n_init),
    .em_restart_runner(model_state, X, Y, max_iter, refine),
    n_cores = n_cores)

  fitted <- c(fitted, lapply(warms, run_warm))
  select(fitted)
}

# The function a worker runs on one restart, built in a frame that holds only
# what a restart reads. Written inside the search it enclosed the search's
# whole frame -- its closures, the start pool, the stage-1 candidates -- and
# every restart sent all of it to a worker to be unpacked there: 1.6 MB, and
# 30% of a worker's time on ENPOL's 918-pattern table. With `seeded` the
# piece is list(seed, st) and the seed is set first, as the second stage of
# the staged search does.
.em_restart_runner <- function(model_state, X, Y, max_iter, refine,
                               seeded = FALSE) {
  force(model_state); force(X); force(Y); force(max_iter); force(refine)
  if (seeded) function(p) {
    if (!is.null(p$seed)) set.seed(p$seed)
    fit_single_init(model_state, X, Y, max_iter = max_iter, refine = refine,
                    init_state = p$st)
  } else function(st)
    fit_single_init(model_state, X, Y, max_iter = max_iter, refine = refine,
                    init_state = st)
}

# The k-deleted log-likelihood (Seo & Lindsay, 2010, sec. 4): the fit's total
# with the k cases it fits best removed. `d` are the per-case log densities and
# `w` their weights; a case of weight f stands for f identical cases, so the
# last one removed may be removed in part. `total` defaults to the
# log-likelihood itself and may be any score built on it, the penalised one
# included, since only the removed part is computed here. Non-finite densities
# take no part; NA when the cases left weigh no more than k.
.k_deleted_ll <- function(d, w, k = 1, total = sum(w * d)) {
  ok <- is.finite(d) & is.finite(w) & w > 0
  d <- d[ok]; w <- w[ok]
  if (!is.finite(total) || sum(w) <= k) return(NA_real_)
  o  <- order(d, decreasing = TRUE)
  d  <- d[o]; w <- w[o]
  cw <- cumsum(w)
  M  <- which(cw >= k)[1L]
  before <- if (M > 1L) cw[M - 1L] else 0
  drop <- sum(w[seq_len(M - 1L)] * d[seq_len(M - 1L)]) + (k - before) * d[M]
  total - drop
}

# Whether a fitted restart ended on a degenerate point of an unbounded
# likelihood, which fit_em() counts as a failure to converge: a class sitting
# on one value of data its own variance governs (.one_score_cells(),
# R/one_score.R). Families with no class-specific variance answer FALSE and are
# ranked exactly as before.
#
# `final` marks a restart that has had its full iteration budget. A second-
# order growth mixture whose growth variances differ by class that stopped
# there unconverged with a class thinner than `.one_score_ratio` of the data in
# some direction (.one_score_sog_sliding()) is on its way to the same point:
# EM approaches a pile of tied scores slowly, and a start can run out of
# iterations before its class crosses the one-value share. A converged
# solution is never judged this way, and neither is a stage-1 candidate,
# which is unconverged by design.
.em_state_degenerate <- function(state, X, final = TRUE) {
  if (isTRUE(state$spike_stopped)) return(TRUE)
  if (is.null(state$log_resp)) return(FALSE)
  # A start whose class covariance went non-finite has no posteriors left to
  # judge, and has failed to converge whatever they would have said.
  if (anyNA(state$log_resp)) return(TRUE)
  if (isTRUE(final) && !isTRUE(state$converged) &&
      !is.null(tryCatch(.one_score_sog_sliding(state$mm, X,
                                               state$sample_weights),
                        error = function(e) NULL)))
    return(TRUE)
  isTRUE(tryCatch(
    !is.null(.one_score_cells(state$mm, X, exp(state$log_resp),
                              state$sample_weights)),
    error = function(e) FALSE))
}

# Whether a search's winner is still climbing: neither EM nor the Newton-type
# finish converged, and the finish stopped (or never ran) with its largest
# gradient component above `.em_climb_gradient`. A maximum on a flat ridge
# also leaves the finish unconverged, but with a gradient of hundredths: the
# book's sign-free curve-of-factors K 3 point stops at 0.023, while a class
# still sliding onto a scale's floor stopped at 5206 (RECORDS.md, "0.8-A27
# collapse"). The bar sits between them by orders of magnitude, and running
# on a true maximum only returns it to where it was.
.em_climb_gradient <- 1
.em_still_climbing <- function(state) {
  if (is.null(state) || isTRUE(state$converged)) return(FALSE)
  g <- state$qn_finish$max_gradient
  is.null(g) || !isTRUE(g <= .em_climb_gradient)
}

# The same test, built once per restart for fit_single_init()'s loop and taken
# on the posteriors of the E-step just run; NULL for every family it does not
# apply to, so their loops do no extra work. Checked every `.em_spike_every`
# iterations: one weighted sum per class-specific variance, against an E-step
# over all cases.
.em_spike_every <- 10L

# Whether a start has a class thinner than `.one_score_ratio` of the data in
# some direction (.one_score_sog_sliding()), built once per restart for
# fit_single_init()'s hand-off to the finish; NULL for every model the test
# does not apply to (a second-order growth mixture whose growth variances
# differ by class is the one it does), so their starts skip it. A start that
# passes is run on with plain EM for up to `.em_settle_iter` iterations
# before it is judged.
.em_settle_iter <- 200L
.em_slide_check <- function(state, X) {
  sp <- state$mm$sog
  if (is.null(sp) || !length(sp$r2) || identical(sp$psi, "equal")) return(NULL)
  function(st) isTRUE(tryCatch(
    !is.null(.one_score_sog_sliding(st$mm, X, st$sample_weights)),
    error = function(e) FALSE))
}

.em_spike_check <- function(state, X) {
  if (!length(.dispersion_groups(state$mm)) &&
      !.one_score_has_directions(state$mm)) return(NULL)
  function(st, log_resp) isTRUE(tryCatch(
    !is.null(.one_score_cells(st$mm, X, exp(log_resp), st$sample_weights)),
    error = function(e) FALSE))
}
