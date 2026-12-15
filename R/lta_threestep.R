# ------------------------------------------------------------------------------
# The bias-adjusted three-step estimator for latent transition models:
# steps one and two.
# ------------------------------------------------------------------------------
#
# Step 1 estimates the measurement model under the caller's invariance
# constraints and with NO transition structure, each occasion's status
# prevalences free. Step 2 classifies at each occasion and forms that
# occasion's classification-error matrix. Step 3, further down, estimates the
# initial status and the transitions with those errors held fixed.
# .lta_threestep() at the bottom of the file is the entry point fit_lta()
# calls for `n_steps = 3`.
#
# WHY STEP 1 DROPS THE TRANSITIONS, which is the one decision in this file that
# is not obvious. Step 3's likelihood treats the assigned status W_t as a lone
# indicator of the true status S_t whose only defect is described by D_t. The
# posteriors of a model WITH transitions are smoothed along the chain: occasion
# 2's assignment borrows from occasions 1 and 3, so W_2 would carry information
# about S_1 and S_3 other than through S_2, and the conditional independence
# step 3 is built on fails. Dropping the transitions is what makes each
# occasion's posterior a function of that occasion's items and that occasion's
# base rates alone.
#
# WHY EACH OCCASION KEEPS ITS OWN ERROR MATRIX rather than one pooled over the
# occasions. The classification error is a function of the prior status
# distribution -- the base rate is what decides where an ambiguous response
# pattern is assigned -- and in a transition model that distribution moves by
# construction, because the movement is the estimand. On the reading panel one
# status holds 1.8% of the sample at occasion 1 and 81.2% at occasion 4, and
# P(assigned = that status | true = that status) is .598 at occasion 1 against
# .979 pooled: a pooled matrix believes occasion 1 is classified almost
# perfectly when two of every five true members are assigned elsewhere. One
# matrix per occasion recovers occasion 1's prevalence to 2e-4 where a pooled
# one lands at 39% of it. The pooled variant remains reachable as a constraint
# -- it is this model with the occasions' prevalences forced equal -- rather
# than as an argument.

# Steps one and two.
#
# `cl` is the caller's `match.call()` and `env` its frame. Step 1 is that same
# call with the structural predictors dropped and the transition structure
# removed, evaluated recursively, exactly as `n_steps = 2` fits its own step 1
# (R/lta.R): one call rather than a second copy of the argument handling, so
# the two models cannot drift apart, and so step 1 sees the identical data,
# weights, strata, groups, restart budget and seed.
#
# Returns the step-1 fit, the per-occasion prevalences and assignments, and the
# per-occasion classification-error matrices with their fixed logits.
#
# `correction = "none"` is the naive classify-analyse baseline: every error
# matrix is the identity, so step 3 believes the assigned statuses. It is what
# the correction exists to improve on, and having it available is what makes
# the improvement visible on the user's own data.
#
# `correction = "BCH"` forms the same tables as "ML"; step 3 inverts them into
# case weights (.lta_threestep_bch_weights()) instead of holding them fixed as
# an emission.
.lta_threestep_step12 <- function(cl, env,
                                  assignment = c("modal", "proportional"),
                                  zero_floor = 1e-6,
                                  correction = c("ML", "BCH", "none")) {
  assignment <- match.arg(assignment)
  correction <- match.arg(correction)

  # Two ways of handing over a starting point; silently preferring one is how a
  # user gets a fit they did not ask for. The same refusal `n_steps = 2` makes.
  if (!is.null(cl$refine_from))
    stop("`n_steps = 3` fits its own step 1, so `refine_from` has nothing to ",
         "hand over. Drop one of them.", call. = FALSE)

  # `tie_initial_status` ties the occasion-1 distribution across the classes
  # of a mover-stayer fit, and the three-step fits one class, so it would tie
  # nothing. Refused here, in the user's terms, rather than by step 1's
  # transition-free model in terms of a model the user never asked for.
  if (isTRUE(eval(cl$tie_initial_status, env)))
    stop("`tie_initial_status` applies only to a fit with several latent ",
         "classes (such as `mover_stayer = TRUE`), and `n_steps = 3` fits one. ",
         "Drop it.", call. = FALSE)

  # `indicators` is pinned to the value already in hand rather than left as the
  # expression the caller wrote: an expression that draws or simulates would
  # otherwise hand step 1 a different sample from the one step 3 will use,
  # silently. Every other argument stays as its expression, which is what makes
  # step 1 see the same weights, strata and groups the caller passed.
  cl1 <- cl
  ind <- eval(cl$indicators, env)
  e   <- new.env(parent = env)
  assign(".lta_step1_indicators", ind, envir = e)
  cl1$indicators <- quote(.lta_step1_indicators)

  cl1$n_steps                     <- 1L
  # Step 1 keeps every case; one missing a structural covariate weighs zero in
  # step 3 instead (.lta_threestep()). Only `predictors_items` reaches step 1,
  # and it is completed there.
  cl1$missing_predictors          <- "mean"
  cl1$predictors_initial          <- NULL
  cl1$predictors_transition       <- NULL
  cl1$predictors_random_intercept <- NULL
  cl1$refine_from                 <- NULL
  cl1$transition_invariance       <- NULL
  cl1$transition_effects          <- NULL
  cl1$forbidden_transitions       <- NULL
  cl1$assignment                  <- NULL
  cl1$correction                  <- NULL
  cl1$distal                      <- NULL
  cl1$distal_on                   <- NULL
  cl1$distal_variances            <- NULL
  cl1$zero_floor                 <- NULL
  cl1$.transition_free            <- TRUE
  # Its variance is computed where it is used, on the reduced vector.
  cl1$standard_errors             <- NULL
  cl1$se                          <- FALSE

  # With `predictors_items`, step 1 also regresses the status at every occasion
  # on the same covariates, and step 3 fits whatever structural predictors the
  # caller asked for. Without the status regression the item slope has to
  # carry the whole association between the covariate and the status, so a
  # covariate that only moves people between statuses would read as bias in
  # the items. The regressions go in through the transition-free model's
  # origin-free design (.lta_tau_design()), which keeps the occasions
  # independent given the covariate: one prevalence regression per occasion.
  pi_items <- eval(cl$predictors_items, env)
  if (!is.null(pi_items)) {
    Zi <- if (is.list(pi_items) && !is.data.frame(pi_items))
      .lta_dif_spec(pi_items, NULL, names(pi_items), NROW(pi_items[[1L]]))$Z
    else pi_items
    assign(".lta_step1_status_covariates", Zi, envir = e)
    cl1$predictors_initial    <- quote(.lta_step1_status_covariates)
    cl1$predictors_transition <- quote(.lta_step1_status_covariates)
  }

  step1 <- eval(cl1, e)

  # With the item parameters free at every occasion and no transitions, nothing
  # in step 1's likelihood says which status at occasion 2 is "the same" as a
  # status at occasion 1: every per-occasion relabelling fits identically. So
  # the labels are matched here, by the rule a reader would use -- status k at
  # occasion t is the one whose item profile is closest to status k's at
  # occasion 1. `"partial"` needs none of this: the items held equal pin the
  # labels inside the likelihood itself.
  mi <- if (is.null(cl$measurement_invariance)) "full" else
    match.arg(eval(cl$measurement_invariance, env), c("full", "none", "partial"))
  alignment <- NULL
  if (identical(mi, "none")) {
    step1     <- .lta_threestep_align(step1)
    alignment <- step1$alignment
  }

  K  <- step1$n_statuses
  Tn <- step1$n_times
  w  <- step1$weights_vec

  # Under the transition-free model every row of an occasion's matrix is that
  # occasion's prevalence vector, so occasion 1's prevalences are `delta` and
  # the rest are any row of the matrix that ends at that occasion.
  prevalences <- matrix(NA_real_, Tn, K)
  prevalences[1L, ] <- step1$delta
  for (t in seq_len(Tn - 1L)) prevalences[t + 1L, ] <- step1$tau[[t]][1L, ]
  dimnames(prevalences) <- list(step1$longitudinal$time_labels,
                                paste0("Status ", seq_len(K)))

  # `$gamma` is on the full sample -- .lta_expand() puts the fit back on it
  # before anything per-case is read -- so the posteriors and the case weights
  # are row-aligned here without any further expansion.
  errors <- lapply(seq_len(Tn), function(t)
    .classification_error(step1$gamma[[t]], assignment = assignment,
                          weights = w, zero_floor = zero_floor))
  if (correction == "none")
    errors <- lapply(errors, function(x) {
      x$D[] <- diag(K)
      x$logits <- NULL
      x
    })

  # The hard classification, reported whichever rule was asked for: under
  # `modal` it is the response variable step 3 fits, and under `proportional`
  # step 3 fits the posteriors themselves, so it is a description rather than
  # an input. `ties.method` is left to get_modal_resp(), which is the rule the
  # error matrices were formed under -- a second tie-break here could disagree
  # with the table it is meant to describe.
  modal <- vapply(seq_len(Tn), function(t)
    max.col(get_modal_resp(step1$gamma[[t]]), ties.method = "first"),
    integer(nrow(step1$gamma[[1L]])))
  dimnames(modal) <- list(NULL, step1$longitudinal$time_labels)

  # The prior both steps were fitted under (step 1 and step 3 each receive the
  # caller's `smoothing`), which the variance needs: it is the penalised
  # objective's (.lta_threestep_vcov()).
  smoothing <- if (is.null(cl$smoothing)) formals(fit_lta)$smoothing else
    eval(cl$smoothing, env)

  list(step1       = step1,
       smoothing   = smoothing,
       assignment  = assignment,
       correction  = correction,
       alignment   = alignment,
       zero_floor  = zero_floor,
       prevalences = prevalences,
       modal       = modal,
       D           = lapply(errors, `[[`, "D"),
       logits      = lapply(errors, `[[`, "logits"))
}

# Match the status labels of a transition-free step 1 whose item parameters are
# free at every occasion. Each occasion t >= 2 is permuted onto occasion 1 by
# the smallest total squared distance between item profiles, which is
# align_classes() over the same profile matrix the bootstrap aligns on. The
# permutation reaches every per-occasion quantity the three-step reads: the
# occasion's measurement block, its posteriors, and the transition-free rows
# that carry its prevalences. Standard errors and pairwise posteriors are
# dropped if anything moved rather than permuted piecemeal; nothing downstream
# reads them. `$alignment` records the permutations, identity included.
.lta_threestep_align <- function(step1) {
  Tn   <- step1$n_times
  ref  <- get_mm_alignment_matrix(step1$mm$models[[1L]])
  perm <- c(list(seq_len(step1$n_statuses)), lapply(seq_len(Tn)[-1L], function(t)
    align_classes(ref, get_mm_alignment_matrix(step1$mm$models[[t]]))))

  if (any(vapply(perm, is.unsorted, logical(1)))) {
    for (t in seq_len(Tn)) {
      p <- perm[[t]]
      step1$mm$models[[t]] <- .permute_emission_classes(step1$mm$models[[t]], p)
      step1$gamma[[t]]     <- step1$gamma[[t]][, p, drop = FALSE]
    }
    for (t in seq_len(Tn - 1L))
      step1$tau[[t]] <- step1$tau[[t]][perm[[t]], perm[[t + 1L]], drop = FALSE]
    # One class above the chain: `tau_c[[1]]` is the same list `tau` reports.
    step1$tau_c[[1L]] <- step1$tau
    step1$prevalences <- .lta_prevalences(step1)
    step1$se <- NULL
    step1$xi <- NULL
  }
  names(perm) <- step1$longitudinal$time_labels
  step1$alignment <- perm
  step1
}

# ------------------------------------------------------------------------------
# Step three.
# ------------------------------------------------------------------------------
#
# THE REDUCTION, which is the whole reason this step is small. After step 2 the
# items have done their work and are never looked at again. What is left is one
# assigned-status variable W_t per occasion, taking K values, and a K x K table
# D_t saying how often an assigned value misses the true one. A model for that
# is an ordinary latent transition model with ONE categorical indicator per
# occasion whose response probabilities are already known -- so it is fitted by
# holding the measurement block fixed and letting the initial-status and
# transition blocks run free, which is the machinery the two-step estimator
# already put in place.
#
# THE ORIENTATION, which is the one mistake here that is silent and fatal.
# .classification_error() returns D with rows the ASSIGNED status and columns
# the TRUE one, columns summing to 1, because that is the orientation the fixed
# logits are read off. An emission is the other way round: its parameter matrix
# is rows the latent status, columns the response, rows summing to 1. So the
# emission is t(D_t). Written here, at the single place the two conventions
# meet, and checked by a test rather than trusted to this comment -- planted
# backwards it produces a converged, plausible fit at the wrong answer.

# The reduced data. Returns the response matrix and the weight attached to each
# of its rows; the caller passes them straight to fit_lta().
#
# Under `modal` each case contributes one row -- the statuses it was assigned --
# with its own sampling weight. Under `proportional` a case is not assigned to
# one status but spread over all of them in proportion to its posterior, so it
# contributes to every combination (w_1, ..., w_T) with weight
# `prod_t gamma_t[i, w_t]`. That is the longitudinal form of the expanded data
# set fit_ml() builds cross-sectionally, where a case becomes K records weighted
# by its posterior (R/corrections.R).
#
# The expansion does not have to be carried out case by case. The reduced model
# has exactly one indicator per occasion, so the whole expanded data set has at
# most K^T DISTINCT rows however large the sample is -- 81 on a three-status,
# four-occasion panel -- and the weights are what is summed over cases. The cap
# below is on that grid, which is the only thing here that grows with the model.
#
# WHAT A COVARIATE CHANGES, and it is why `Z` is here. Summing the weights over
# all the cases is legitimate only while the cases are exchangeable in step 3's
# likelihood, and a covariate is exactly what stops them being so: two cases
# with different covariate values have different initial-status and transition
# probabilities, so they cannot share a row. They can still share one if their
# covariate values agree. So the grid is built WITHIN each distinct covariate
# pattern rather than over the sample, and that gives the same likelihood the
# case-by-case expansion would -- exactly, not approximately, because the
# covariates enter step 3 only through the pattern. With `Z` NULL there is one
# pattern and the paragraph above is the special case.
#
# The case-by-case expansion was rejected on cost, not on principle: it is
# n * K^T rows, 289,575 on the reading panel, against 162 for one binary
# covariate.
.lta_threestep_reduce <- function(s12, Z = NULL) {
  K  <- s12$step1$n_statuses
  Tn <- s12$step1$n_times
  w  <- .lta_threestep_case_w(s12)

  if (identical(s12$assignment, "modal"))
    return(list(W = s12$modal, weights = w, Z = Z))

  n_cells <- K^Tn
  if (n_cells > 1e4)
    stop(sprintf(paste0(
      "Proportional assignment spreads each case over all %d combinations of ",
      "%d statuses at %d occasions, which is too many to enumerate. Use ",
      "assignment = \"modal\", which assigns each case to one."),
      as.integer(n_cells), K, Tn), call. = FALSE)

  grid <- as.matrix(expand.grid(rep(list(seq_len(K)), Tn)))
  dimnames(grid) <- list(NULL, s12$step1$longitudinal$time_labels)

  # Each case's weight on each cell of the grid, n x K^T: the case's own weight
  # times the product over occasions of its posterior on that cell's status.
  # One multiplication per occasion rather than one pass per cell -- the same
  # arithmetic, and it is what lets the pattern sum below be a rowsum().
  cell_w <- matrix(w, length(w), nrow(grid))
  for (t in seq_len(Tn))
    cell_w <- cell_w * s12$step1$gamma[[t]][, grid[, t], drop = FALSE]

  if (is.null(Z)) {
    idx <- rep(1L, length(w))
    rep_row <- 1L
  } else {
    key     <- do.call(paste, c(as.data.frame(Z), sep = "\r"))
    uniq    <- unique(key)
    idx     <- match(key, uniq)
    rep_row <- match(seq_along(uniq), idx)
  }

  # rowsum() sorts its groups by label and the labels are 1..P, so the rows of
  # `agg` line up with `rep_row`. as.vector() then runs down the patterns within
  # a cell, which is the order `cell_of` and `pat_of` decode.
  agg     <- rowsum(cell_w, idx)
  P       <- nrow(agg)
  wts     <- as.vector(agg)
  cell_of <- rep(seq_len(nrow(grid)), each = P)
  pat_of  <- rep(seq_len(P), times = nrow(grid))

  # A combination no case gives any weight to contributes nothing to the
  # likelihood and is dropped rather than carried as a row of zeros. The
  # weights still sum to the number of cases, since every case's posteriors
  # multiply out to one across the grid.
  keep <- wts > 0
  list(W       = grid[cell_of[keep], , drop = FALSE],
       weights = wts[keep],
       Z       = if (is.null(Z)) NULL else
                   Z[rep_row[pat_of[keep]], , drop = FALSE])
}

# Step three: the structural model, fitted on the reduced data with the
# classification error held fixed.
#
# `cl` and `env` are the caller's `match.call()` and frame, as in
# .lta_threestep_step12(). The reduced fit is a fit_lta() call like any other,
# so the settings that describe a search rather than a model -- the restart
# budget, the seed, the cores, the stopping rule, the prior on the structural
# probabilities -- are carried across from the caller and mean the same thing
# they meant in step 1. What is NOT carried is everything describing the items:
# there are no items left. The structural predictors ARE carried, because
# regressing the initial status and the transitions on covariates is what step 3
# exists to do.
#
# THE PREDICTORS ARE PREPARED HERE rather than passed on as the caller's
# expressions, which is the one thing about this function that is not obvious.
# Two reasons, and the second is the binding one.
#
#   The reduced data under proportional assignment has one row per (covariate
#   pattern, status combination), not one row per case, so the caller's
#   covariate vector is the wrong length for it. The expansion has to know the
#   covariate values to group by them, and the fit has to receive the expanded
#   ones. Both need the design matrix in hand, here.
#
#   Preparing it once, on the case scale, is also the only way the two agree.
#   .lta_design() imputes a missing covariate value at the column mean; run on
#   the deduplicated rows instead it would average over patterns rather than
#   over cases and quietly shift the design. So it is run once, before the
#   expansion, and its output -- a plain numeric matrix, which
#   prepare_covariates() returns untouched -- is what fit_lta() receives, where
#   passing it through .lta_design() a second time is the identity.
#
# The preparation is its own function because the variance below needs the same
# case-scale design to rebuild the reduced data.
.lta_threestep_Z <- function(s12, cl, env) {
  n  <- length(s12$step1$weights_vec)
  md <- s12$step1$missing_data

  # On the caller's rows, cut to step 1's: step 1 drops a case with no
  # observed indicator at any occasion, as the distal outcome is cut below.
  raw <- function(nm) {
    if (is.null(cl[[nm]])) return(NULL)
    x <- .as_named_covariates(eval(cl[[nm]], env), NULL, nm)
    if (!is.null(md) && length(md$empty_rows) && NROW(x) == md$n_input_rows)
      x <- x[-md$empty_rows, , drop = FALSE]
    x
  }
  R_delta <- raw("predictors_initial")
  R_tau   <- raw("predictors_transition")

  # The intercept column .lta_design() prepends is dropped: fit_lta() adds its
  # own back. Position, not name, because a user's covariate may be called
  # anything at all.
  prepared <- function(x, nm)
    if (is.null(x)) NULL else .lta_design(x, n, nm)[, -1L, drop = FALSE]
  Z_delta <- prepared(R_delta, "predictors_initial")
  Z_tau   <- prepared(R_tau, "predictors_transition")

  # One key over both blocks: two cases are the same pattern only if they agree
  # on everything step 3's structural model reads. `missing` marks the cases
  # whose design row holds a completed value rather than an observed one.
  list(delta = Z_delta, tau = Z_tau,
       Z = if (is.null(Z_delta) && is.null(Z_tau)) NULL else cbind(Z_delta, Z_tau),
       missing = .lta_covariate_missing(list(R_delta, R_tau), n))
}

# The step-1 case weights step 3 is fitted with: zero for a case left out of
# the structural model by `missing_predictors = "listwise"` (`s12$keep`).
.lta_threestep_case_w <- function(s12) {
  w <- s12$step1$weights_vec
  if (is.null(s12$keep)) w else w * s12$keep
}

.lta_threestep_step3 <- function(s12, cl, env) {
  Zc      <- .lta_threestep_Z(s12, cl, env)
  Z_delta <- Zc$delta
  Z_tau   <- Zc$tau

  red <- .lta_threestep_reduce(s12, Zc$Z)

  nd <- if (is.null(Z_delta)) 0L else ncol(Z_delta)
  nt <- if (is.null(Z_tau))   0L else ncol(Z_tau)
  extra <- .lta_threestep_pattern_start(s12, red, nd, nt, cl, env)

  e <- new.env(parent = env)
  assign(".lta_step3_W", red$W,                    envir = e)
  assign(".lta_step3_w", red$weights,              envir = e)
  assign(".lta_step3_D", lapply(s12$D, t),         envir = e)
  assign(".lta_step3_labels", s12$step1$longitudinal$time_labels, envir = e)

  # The distal outcome, on the user's rows, is cut to step 1's: step 1 drops a
  # case with no observed indicator at any occasion, and step 3's rows are
  # step 1's (modal assignment, the only one `distal` is allowed with).
  distal <- if (is.null(cl$distal)) NULL else eval(cl$distal, env)
  if (!is.null(distal)) {
    md <- s12$step1$missing_data
    distal <- as.data.frame(distal)
    if (!is.null(md) && length(md$empty_rows) && nrow(distal) == md$n_input_rows)
      distal <- distal[-md$empty_rows, , drop = FALSE]
    dp <- .lta_distal_prepare(distal, nrow(red$W))
    dp$variances <- .lta_distal_variances_arg(cl, env)
    assign(".lta_step3_Y", dp, envir = e)
  }
  if (nd) assign(".lta_step3_Zd", red$Z[, seq_len(nd), drop = FALSE], envir = e)
  if (nt) assign(".lta_step3_Zt", red$Z[, nd + seq_len(nt), drop = FALSE],
                 envir = e)
  if (!is.null(extra)) assign(".lta_step3_extra", list(extra), envir = e)

  # A survey design reaches step 3 only under modal assignment (fit_lta()
  # refuses the other), where the reduced data is one row per case in step 1's
  # order, so step 1's own per-case vectors are the ones step 3 needs.
  design <- isTRUE(s12$step1$has_survey_design)
  if (design) {
    if (length(s12$step1$strata) != nrow(red$W))
      stop("The survey design does not line up with step 3's rows.",
           call. = FALSE)
    assign(".lta_step3_strata",  s12$step1$strata,  envir = e)
    assign(".lta_step3_cluster", s12$step1$cluster, envir = e)
  }

  carried <- c("n_init", "refine", "max_iter", "n_cores", "tol", "smoothing",
               "random_state", "se", "standard_errors", "bayes_constants",
               "transition_invariance", "transition_effects",
               "forbidden_transitions")
  carried <- cl[intersect(carried, names(cl))]

  cl3 <- as.call(c(
    list(quote(fit_lta),
         indicators             = quote(.lta_step3_W),
         n_statuses             = s12$step1$n_statuses,
         times                  = s12$step1$n_times,
         measurement            = "categorical",
         measurement_invariance = "none",
         time_labels            = quote(.lta_step3_labels),
         weights                = quote(.lta_step3_w),
         weight_type            = "frequency",
         .fixed_emission        = quote(.lta_step3_D)),
    if (nd) list(predictors_initial    = quote(.lta_step3_Zd)),
    if (nt) list(predictors_transition = quote(.lta_step3_Zt)),
    if (!is.null(extra)) list(.extra_starts = quote(.lta_step3_extra)),
    if (!is.null(distal)) list(.distal = quote(.lta_step3_Y)),
    if (design) list(strata  = quote(.lta_step3_strata),
                     cluster = quote(.lta_step3_cluster)),
    as.list(carried)))

  eval(cl3, e)
}

# The pattern start: one extra starting point for a covariate step 3, built
# from the unconditional model fitted within each covariate pattern.
#
# Step 3's emission is a known constant, so its likelihood is a sum over cases
# that couple only through the structural parameters, and a covariate reaches
# those only through the case's pattern. Within one pattern the step-3 model
# is therefore the unconditional one -- whose search replicates reliably --
# and a model saturated in the patterns (`transition_effects = "by_origin"` on
# one categorical covariate is) is exactly the patterns fitted separately.
# For any other design the separate fits are a start, not a solution.
#
# Why it is needed: under "by_origin" the structural surface is multimodal and
# the random restarts miss the highest mode, while the separate fits find it
# in every restart (RECORDS.md, "W4.5's own numbers").
#
# The probabilities are carried onto the fitted model's own coefficients in
# its own design -- .lta_tau_design() builds the rows -- weighted by the
# expected pattern-level counts, so every design -- "common", "by_origin", "full",
# "slopes" -- is converted by the machinery that defines it. NULL, and so no
# extra start, when there are no covariates, one pattern, more than
# `max_patterns` (a continuous covariate), or a pattern fit fails.
.lta_threestep_pattern_start <- function(s12, red, nd, nt, cl, env,
                                         max_patterns = 16L) {
  Z <- red$Z
  if (is.null(Z) || nd + nt == 0L) return(NULL)
  key <- do.call(paste, c(lapply(seq_len(ncol(Z)), function(j)
    match(Z[, j], unique(Z[, j]))), sep = "\r"))
  grp <- match(key, unique(key))
  P   <- max(grp)
  if (P < 2L || P > max_patterns) return(NULL)

  K  <- s12$step1$n_statuses
  Tn <- s12$step1$n_times
  arg <- function(nm, default) {
    v <- if (is.null(cl[[nm]])) NULL else eval(cl[[nm]], env)
    if (is.null(v)) default else v
  }
  inv       <- arg("transition_invariance", "none")[1L]
  effects   <- arg("transition_effects", "common")
  # A per-covariate setting reaches step 3 through `carried`; the pattern
  # start only needs a shape, and "common" is the shared part of it.
  effects   <- if (!is.null(names(effects))) "common" else effects[1L]
  shared    <- inv %in% c("full", "slopes")

  search <- c("n_init", "max_iter", "tol", "smoothing", "random_state",
              "bayes_constants", "n_cores")
  search <- lapply(cl[intersect(search, names(cl))], eval, env)
  fits <- lapply(seq_len(P), function(g) {
    i <- which(grp == g)
    # A pattern may hold few cases and fail to converge or warn; this is a
    # start, ranked against the random pool, so neither is the user's concern.
    try(suppressWarnings(do.call(fit_lta, c(list(
      red$W[i, , drop = FALSE], n_statuses = K, times = Tn,
      measurement = "categorical", measurement_invariance = "none",
      weights = red$weights[i], weight_type = "frequency",
      transition_invariance = if (inv == "full") "full" else "none",
      se = FALSE, .fixed_emission = lapply(s12$D, t)),
      search))), silent = TRUE)
  })
  if (any(vapply(fits, inherits, TRUE, "try-error"))) return(NULL)

  # Coefficients by weighted least squares on the log-ratios against the last
  # category, which is the anchor .fit_mnl() pins: exact when the design is
  # saturated in the patterns, a projection otherwise. Not .fit_mnl() itself --
  # its BFGS stops after optim()'s default 100 iterations, which is enough
  # inside EM but leaves cells near a boundary visibly off, and a start that
  # is off by that much was measured to fall into the wrong mode.
  logit_ls <- function(Zm, Pm, w) {
    L  <- log(pmax(Pm, 1e-12))
    L  <- L - L[, ncol(Pm)]
    ok <- w > 0
    sw <- sqrt(w[ok])
    B  <- vapply(seq_len(ncol(Pm) - 1L), function(d)
      qr.coef(qr(Zm[ok, , drop = FALSE] * sw), L[ok, d] * sw), numeric(ncol(Zm)))
    B  <- matrix(B, ncol(Zm))
    B[is.na(B)] <- 0
    rbind(t(B), 0)
  }

  rep_row <- match(seq_len(P), grp)
  n_g     <- vapply(seq_len(P), function(g) sum(red$weights[grp == g]), 0)
  delta_g <- t(vapply(fits, function(f) f$delta_c[[1]], numeric(K)))
  # Expected occupancy of each origin at each occasion, within each pattern.
  occ_g <- lapply(fits, function(f) {
    o <- list(f$delta_c[[1]])
    for (t in seq_len(Tn - 1L)) o[[t + 1L]] <- as.vector(o[[t]] %*% f$tau[[t]])
    o
  })

  delta_beta <- if (nd) logit_ls(
    cbind(1, Z[rep_row, seq_len(nd), drop = FALSE]), delta_g,
    n_g)

  st <- list(Z_tau = cbind(1, Z[rep_row, nd + seq_len(nt), drop = FALSE]),
             n_statuses = K, n_times = Tn, transition_effects = effects,
             tau_occasion_free_intercepts = inv == "slopes")
  rows <- function(t, k) t(vapply(fits, function(f) f$tau[[t]][k, ], numeric(K)))
  wts  <- function(t, k) n_g * vapply(occ_g, function(o) o[[t]][k], 0)
  tau_beta <- if (nt) lapply(seq_len(if (shared) 1L else Tn - 1L), function(m) {
    ts <- if (shared) seq_len(Tn - 1L) else m
    if (identical(effects, "by_origin")) {
      lapply(seq_len(K), function(k) logit_ls(
        do.call(rbind, rep(list(st$Z_tau), length(ts))),
        do.call(rbind, lapply(ts, rows, k = k)),
        unlist(lapply(ts, wts, k = k))))
    } else {
      tk <- expand.grid(k = seq_len(K), t = ts)
      logit_ls(
        do.call(rbind, Map(function(t, k) .lta_tau_design(st, k, t),
                           tk$t, tk$k)),
        do.call(rbind, Map(rows, tk$t, tk$k)),
        unlist(Map(wts, tk$t, tk$k)))
    }
  })

  big <- fits[[which.max(n_g)]]
  list(delta_c = list(colSums(delta_g * n_g) / sum(n_g)),
       tau_c = big$tau_c, delta_beta = delta_beta, tau_beta = tau_beta,
       mm = big$mm, n_classes = 1L, class_weights = 1)
}

# ------------------------------------------------------------------------------
# Standard errors that know step 1 was estimated.
# ------------------------------------------------------------------------------
#
# Step 3 holds the classification error fixed, so the variance its own
# information gives -- V2 -- treats `D_t` as known constants. They are not: they
# were computed from step 1's estimates, which carry sampling error of their
# own. Step 3 is a pseudo-maximum-likelihood estimator in the sense of Gong and
# Samaniego (1981), and the first-order correction Bakk, Oberski and Vermunt
# (2014) derive for the three-step is
#
#   V = V2 + V2 H21' S11 H21 V2,
#
# with S11 the sampling variance of step 1's estimates and H21 the cross
# derivative of step 3's log-likelihood in its structural coefficients and step
# 1's parameters. That is the two-step's equation with step 1's parameters in
# place of the measurement block, so the cross derivative is taken by the same
# function (.lta_twostep_information(), R/twostep_variance.R) on an objective
# that carries step 1's parameters through the three things step 3 reads off
# them: each occasion's posterior, the error matrix built from it, and -- under
# proportional assignment only -- the weights of the reduced data. Modal
# assignment is held where step 2 put it: the derivative of a modal table is
# the slope of its cell shares, and a case crossing a boundary is a jump, not
# a slope.
#
# Step 1's own vector is read through a copy with the shared-row flag off. The
# transition-free model ties every origin row of an occasion to one vector;
# with the rows equal, the ordinary packing describes it exactly, and the
# reduction below maps one free vector per occasion onto the K rows that share
# it. So S11 is the variance of the model step 1 fitted, not of a model with K
# free rows per occasion.
#
# Both informations are the penalised objective's. Neither step maximises the
# plain likelihood: each carries the prior on its structural probabilities
# (`alpha`, the caller's `smoothing`, which both steps receive) and step 1 the
# prior on its item probabilities too, so each estimate is a zero of the
# penalised score, and the curvature that describes its sampling spread is the
# curvature of that objective -- the likelihood's plus the prior's. The plain
# Hessian alone overstates the variance wherever the prior is felt: a sparse
# origin row, a rare status, a small sample. The same reasoning, and the same
# sandwich under a survey design, as the cross-sectional step 3's
# (.step3_covariate_vcov(), R/step3_variance.R). A covariate block carries its
# prior over the covariate patterns, which .lta_log_prior_dt() prices too.
#
# Returns NULL when there is nothing to propagate (modal assignment with
# `correction = "none"`: every table is the identity and every weight a case
# weight) or when either fit falls outside the packing.
.lta_threestep_vcov <- function(fit, s12, Z = NULL, parts = FALSE,
                                h12 = c("chain", "fd")) {
  h12   <- match.arg(h12)
  step1 <- s12$step1
  modal <- identical(s12$assignment, "modal")
  none  <- identical(s12$correction, "none")
  if (modal && none) return(NULL)
  alpha <- s12$smoothing
  if (is.null(alpha))
    stop("`s12` carries no `smoothing`: the variance cannot tell which prior ",
         "the two steps were fitted under.", call. = FALSE)
  # A step 1 with `predictors_items` rides a random-intercept factor with one
  # node and no loading (fit_lta(), R/lta.R), which is an exact reduction to
  # the plain chain; a genuine random intercept is not covered.
  degenerate_ri <- function(ri) is.null(ri) ||
    (!.lta_ri_loading_free(list(ri = ri)) && length(ri$mass) == 1L)
  # A mixture over the chain is covered when the caller says how its tables
  # are built from step 1's posteriors (`s12$tables`, the higher-order
  # three-step's, R/higher_order.R): the objective below reads every class
  # through .lta_ll_case(), and only the chain-rule cross derivative, whose
  # cell gradient runs one chain, is single-class.
  C3 <- fit$n_classes %||% 1L
  if (!isTRUE(fit$mm_fixed) || !is.null(fit$ri) || !degenerate_ri(step1$ri) ||
      (C3 > 1L && !is.function(s12$tables)))
    return(NULL)

  K  <- step1$n_statuses
  Tn <- step1$n_times
  X1 <- as.matrix(step1$data)
  w1 <- step1$weights_vec

  # Step 1, reduced to its free parameters. With a status regression (a DIF
  # step 1) the origin-free design already packs one row per occasion.
  red <- .qn_lta_reduction(step1)
  if (is.null(red)) return(NULL)
  s1    <- red$state
  lay1  <- red$layout
  src   <- red$src
  r0    <- red$r0
  n_red <- length(r0)

  # Every nudge below re-runs a forward-backward pass, so both steps run on
  # their distinct rows with the case weights summed, as the search does
  # (.lta_collapse()). Without covariates step 1's rows are response
  # patterns, and a posterior -- hence a modal assignment -- is a function of
  # the pattern, so the per-case posteriors are the pattern's, expanded back.
  # A DIF step 1's emission and status regression read the case's covariates
  # too, and its rows are kept as they are.
  covariates <- !is.null(s1$Z_delta) || !is.null(s1$Z_tau) ||
    !is.null(s1$dif) || !is.null(s1$Z_ri)
  pat1 <- if (covariates) list(idx = seq_len(nrow(X1)), rep_row = seq_len(nrow(X1)))
          else .pattern_index(X1)
  X1c  <- X1[pat1$rep_row, , drop = FALSE]
  w1c  <- as.vector(rowsum(w1, pat1$idx))
  s1$weights_vec <- w1c

  ll1 <- function(r) sum(w1c * .lta_ll_case(s1, X1c, r[src], lay1))
  # Step 1's prior, priced off the state the way its own EM priced it. The K
  # origin rows of an occasion are equal here, and K copies of a row at
  # alpha / K^2 per cell carry exactly the one vector's alpha / K, so the
  # unflagged copy prices the transition-free model correctly. A family whose
  # prior has no closed form gives NA, and the plain likelihood is used.
  lp1 <- function(r)
    .lta_log_prior(.lta_par_unpack(r[src], s1, lay1, average = FALSE), X1c,
                   alpha)
  # The curvature comes from the differenced scores where they describe step
  # 1 (.lta_shared_curvature(), which the two-step reads the same reduction
  # through, and which step 1's own standard errors have usually just
  # computed): 2 n_red score passes where differencing the log-likelihood
  # takes 2 n_red (n_red + 1) passes.
  # Step 1's own observed-information variance is this very inverse, of the
  # same penalised curvature in the same reduction, so where step 1 carries
  # it nothing is recomputed (12 s of a 20,000-case higher-order fit). The
  # sandwich (a design or sampling weights) needs the prior's curvature on
  # its own, and recomputes.
  first1 <- match(seq_len(n_red), src)
  own1 <- identical(h12, "chain") && !isTRUE(fit$has_survey_design) &&
    !(identical(step1$weight_type %||% "sampling", "sampling") &&
        any(w1 != 1)) &&
    identical(step1$se$method, "Observed information") &&
    !isTRUE(step1$se$robust) && !isTRUE(step1$se$design_based) &&
    is.matrix(step1$se$vcov) &&
    identical(dim(step1$se$vcov), rep(length(src), 2L))
  cv <- if (identical(h12, "chain") && !own1)
    tryCatch(.lta_shared_curvature(step1, X1, alpha, red),
             error = function(e) NULL)
  if (own1) {
    Hp1 <- NULL
    S11 <- step1$se$vcov[first1, first1, drop = FALSE]
    S11 <- (S11 + t(S11)) / 2
  } else if (!is.null(cv) && length(cv$Ht) == n_red^2 && all(is.finite(cv$Ht))) {
    Hp1 <- if (is.matrix(cv$Hp)) cv$Hp else matrix(0, n_red, n_red)
    S11 <- cv$V
  } else {
    Hp1 <- if (.lta_prior_is_zero(s1, alpha) || is.na(lp1(r0)))
      matrix(0, length(r0), length(r0)) else
      .step1_fd_hessian(lp1, r0, .fd_hessian_step)
    S11 <- .psd_pinv(-(.step1_fd_hessian(ll1, r0) + Hp1))
    S11 <- (S11 + t(S11)) / 2
  }

  # What step 3 reads off step 1, at an arbitrary point of step 1's vector.
  # A transition-free chain without covariates (the higher-order step 1)
  # makes the occasions independent: each occasion's posterior is its own
  # shares times its own emission, normalised, with no forward-backward
  # pass, and a nudge to one occasion's parameters leaves every other
  # occasion's posterior where it was, so those are reused from the fitted
  # point. Exact, not an approximation.
  indep <- isTRUE(step1$tau_independent) && !covariates && is.null(s1$ri) &&
    (s1$n_classes %||% 1L) == 1L
  occ_post <- function(st, t, lb) {
    ls <- if (t == 1L) .lta_log_delta(st) else .lta_log_tau(st)[[t - 1L]][1L, ]
    L  <- lb + rep(ls, each = nrow(lb))
    L[is.na(L)] <- -Inf
    m  <- .row_max(L)
    m[!is.finite(m)] <- 0
    P  <- exp(L - m)
    P / rowSums(P)
  }
  base <- NULL
  if (indep) {
    st0 <- .lta_par_unpack(r0[src], s1, lay1)
    lb0 <- .lta_emission_loglik(st0$mm, X1c)
    base <- list(st = st0, lb = lb0,
                 g = lapply(seq_len(Tn), function(t) occ_post(st0, t, lb0[[t]])))
  }
  shares <- function(st, t) if (t == 1L) st$delta_c[[1L]] else st$tau_c[[1L]][[t - 1L]][1L, ]
  posteriors <- function(r) {
    st <- .lta_par_unpack(r[src], s1, lay1)
    if (!is.null(base)) {
      g <- lapply(seq_len(Tn), function(t) {
        same <- identical(st$mm$models[[t]]$parameters,
                          base$st$mm$models[[t]]$parameters)
        if (same && identical(shares(st, t), shares(base$st, t))) return(base$g[[t]])
        lb <- if (same) base$lb[[t]] else
          log_likelihood(st$mm$models[[t]],
                         X1c[, .time_block_cols(t, st$mm$n_items), drop = FALSE])
        occ_post(st, t, lb)
      })
      return(lapply(g, function(m) m[pat1$idx, , drop = FALSE]))
    }
    g  <- if (!is.null(st$ri)) .lta_ri_e_step(st, X1c, w1c)$es[[1L]]$gamma else
      .lta_forward_backward(.lta_emission_loglik(st$mm, X1c),
                            .lta_log_delta(st), .lta_log_tau(st), w1c)$gamma
    lapply(g, function(m) m[pat1$idx, , drop = FALSE])
  }
  emission <- if (is.function(s12$tables)) s12$tables else
    function(gamma) lapply(seq_len(Tn), function(t) {
    if (none) return(diag(K))
    t(.classification_error(gamma[[t]], assignment = s12$assignment,
                            weights = w1, zero_floor = s12$zero_floor,
                            assigned = if (modal) s12$modal[, t])$D)
  })

  # Step 3's free vector. A transition-free chain (the higher-order model)
  # stores one row per origin but estimates one per occasion within each
  # class, and is read through the same reduction as step 1's.
  st3b <- fit
  lay3 <- .lta_par_layout(fit)
  par3 <- .lta_par_pack(fit, lay3)
  src3 <- seq_along(par3)
  if (isTRUE(fit$tau_independent) && is.null(fit$tau_beta)) {
    red3 <- .qn_lta_reduction(fit)
    if (is.null(red3)) return(NULL)
    st3b <- red3$state; lay3 <- red3$layout; src3 <- red3$src; par3 <- red3$r0
  }
  W3   <- as.matrix(fit$data)
  w3   <- fit$weights_vec
  if (length(par3) != fit$n_params) return(NULL)

  # Under proportional assignment the reduced data's weights are step 1's
  # posteriors multiplied out, so they move with step 1 too. The rows are
  # rebuilt by the function that built them and must come back in the same
  # order, which is checked once at the fitted point.
  weights_at <- function(gamma) {
    if (modal) return(w3)
    s <- s12
    s$step1$gamma <- gamma
    .lta_threestep_reduce(s, Z)$weights
  }
  if (!modal) {
    red0 <- .lta_threestep_reduce(s12, Z)
    if (!identical(dim(red0$W), dim(W3)) || any(red0$W != W3) ||
        max(abs(red0$weights - w3)) > 1e-8 * max(w3))
      return(NULL)
  }

  # Step 1's point changes only across the cross terms, so each point's tables
  # and weights are computed once and reused over the whole row of them.
  cache <- new.env(parent = emptyenv())
  step1_side <- function(r) {
    key <- paste(format(r, digits = 17), collapse = ",")
    hit <- cache[[key]]
    if (!is.null(hit)) return(hit)
    g   <- posteriors(r)
    out <- list(emission = emission(g), weights = weights_at(g))
    if (length(ls(cache)) > 8L) rm(list = ls(cache), envir = cache)
    assign(key, out, envir = cache)
    out
  }

  # Step 3 likewise, on its distinct (assigned statuses, covariate) rows: at
  # most K^T per covariate pattern. The weights are summed within a row at
  # every point, since under proportional assignment they move with step 1.
  pat3 <- .pattern_index(W3, cbind(fit$Z_delta, fit$Z_tau))
  W3c  <- W3[pat3$rep_row, , drop = FALSE]
  st3c <- st3b
  if (!is.null(fit$Z_delta))
    st3c$Z_delta <- fit$Z_delta[pat3$rep_row, , drop = FALSE]
  if (!is.null(fit$Z_tau))
    st3c$Z_tau <- fit$Z_tau[pat3$rep_row, , drop = FALSE]

  p3   <- length(par3)
  idx2 <- seq_len(p3)
  idx1 <- p3 + seq_len(n_red)
  ll <- function(v) {
    s   <- step1_side(v[idx1])
    wc  <- as.vector(rowsum(s$weights, pat3$idx))
    st3 <- st3c
    for (t in seq_len(Tn)) st3$mm$models[[t]]$parameters$pis <- s$emission[[t]]
    st3$weights_vec <- wc
    sum(wc * .lta_ll_case(st3, W3c, v[idx2][src3], lay3))
  }

  # The cross derivative. Under modal assignment step 3 reads step 1 through
  # the error tables alone (the weights are the case weights), so by the chain
  # rule H12 = J' C: J the slope of the tables' cells in step 1's vector, taken
  # on step 1's side only, and C the cross derivative of step 3's
  # log-likelihood in its own vector and the cells. C is the slope, in step
  # 3's vector, of the cells' gradient, which the Fisher identity gives from
  # one forward-backward pass (.lta_threestep_cell_grad()). That is 2 n_red
  # step-1 passes and 2 p3 step-3 passes, where differencing the whole
  # objective takes four step-3 passes per (step 1, step 3) pair: with a
  # continuous outcome step 3 runs one row per case, and on 30,000 cases
  # that was most of the fit's time. The difference is exact, not an
  # approximation; `h12 = "fd"` differences the whole objective instead.
  H12c <- if (modal && identical(h12, "chain"))
    .lta_threestep_h12_chain(step1_side, r0, st3c, W3c,
                             as.vector(rowsum(w3, pat3$idx)), par3, lay3,
                             src3)
  # H22 is the curvature of step 3's own objective at its fit, which the
  # uncorrected variance of a step 3 with a distal outcome has already taken
  # on the same rows, weights and tables (.lta_standard_errors(), R/lta.R).
  H22s <- fit$se[["observed_hessian"]]
  if (!is.matrix(H22s) || !identical(dim(H22s), c(p3, p3)) ||
      !all(is.finite(H22s)) || !identical(h12, "chain")) H22s <- NULL
  # Without a stored Hessian, a fit whose own variance is the observed
  # information already holds V2: that inverse is of the same penalised
  # curvature on the same rows, weights and tables (the higher-order step
  # 3's, read through its reduction).
  first3 <- match(seq_along(par3), src3)
  V2own <- if (is.null(H22s) && identical(fit$se$method, "Observed information") &&
               !isTRUE(fit$se$robust) && !isTRUE(fit$se$design_based) &&
               !isTRUE(fit$has_survey_design) && is.matrix(fit$se$vcov) &&
               identical(dim(fit$se$vcov), rep(length(src3), 2L)) &&
               identical(h12, "chain"))
    fit$se$vcov[first3, first3, drop = FALSE]
  info <- if (!is.null(H12c) && (!is.null(H22s) || !is.null(V2own)))
    list(H22 = H22s, H12 = H12c) else {
    i <- .lta_twostep_information(fit, W3, w3, lay3, c(par3, r0),
                                  if (is.null(H12c)) idx1 else integer(0),
                                  idx2, ll = ll)
    if (!is.null(H12c)) i$H12 <- H12c
    i
  }
  # The prior reads step 3's structural vector only, so it adds to H22 and
  # leaves the cross derivative alone. No forward-backward pass: it is cheap.
  Hp3 <- .step1_fd_hessian(function(v)
    .lta_log_prior_dt(.lta_par_unpack(v[src3], st3b, lay3), alpha), par3,
    .fd_hessian_step)
  V2 <- if (is.null(info$H22)) V2own else .psd_pinv(-(info$H22 + Hp3))
  V2 <- (V2 + t(V2)) / 2
  V  <- V2 + V2 %*% t(info$H12) %*% S11 %*% info$H12 %*% V2
  V  <- (V + t(V)) / 2
  if (!all(is.finite(V))) return(NULL)
  method <- "Three-step pseudo-ML, first order (Bakk, Oberski and Vermunt, 2014)"

  # Under a survey design, or sampling weights other than one, each step's
  # estimates come from a pseudo-likelihood, and each is measured by its own
  # design sandwich: step 3's, V2 (B3 - Hp3) V2, plus step 1's,
  # S11 (B1 - Hp1) S11, carried through the same cross derivative as above.
  # B is the meat of the case scores: summed within PSU and compared across
  # PSUs within stratum under a design (compute_survey_B()), the plain outer
  # product with weights alone (every case its own unit, .score_meat()). The
  # scores are the data's, so each step's prior curvature leaves the meat
  # with a minus sign; with each meat equal to its data's information this is
  # exactly the V above. The same rule as a cross-sectional step 3's
  # (.step1_design_vcov(), R/step3_variance.R) and link_models()'s. Scores
  # are taken on the distinct rows and expanded back to the cases.
  B11 <- B33 <- NULL
  survey <- isTRUE(fit$has_survey_design)
  sampw  <- !survey && identical(step1$weight_type %||% "sampling", "sampling") &&
    any(w1 != 1)
  if (survey || sampw) {
    if (!modal || nrow(W3) != length(w1) ||
        (survey && length(fit$strata) != length(w1)))
      return(NULL)
    meat <- function(S) .score_meat(S, fit$strata, fit$cluster, survey,
                                    n = length(w1))
    row_grad <- function(f, v) {
      h <- .step1_fd_step * pmax(1, abs(v))
      vapply(seq_along(v), function(j) {
        vp <- v; vp[j] <- vp[j] + h[j]
        vm <- v; vm[j] <- vm[j] - h[j]
        (f(vp) - f(vm)) / (2 * h[j])
      }, numeric(length(f(v))))
    }
    G1 <- row_grad(function(r) .lta_ll_case(s1, X1c, r[src], lay1), r0)
    s3 <- step1_side(r0)
    st3 <- st3c
    for (t in seq_len(Tn)) st3$mm$models[[t]]$parameters$pis <- s3$emission[[t]]
    st3$weights_vec <- as.vector(rowsum(w3, pat3$idx))
    G3 <- row_grad(function(v) .lta_ll_case(st3, W3c, v[src3], lay3), par3)
    Sc1 <- w1 * G1[pat1$idx, , drop = FALSE]
    Sc3 <- w3 * G3[pat3$idx, , drop = FALSE]

    B11 <- S11 %*% (meat(Sc1) - Hp1) %*% S11
    B33 <- V2 %*% (meat(Sc3) - Hp3) %*% V2
    V <- B33 + V2 %*% t(info$H12) %*% B11 %*% info$H12 %*% V2
    V <- (V + t(V)) / 2
    if (!all(is.finite(V))) return(NULL)
    method <- paste(method, if (survey)
      "with each step's survey-linearized sandwich" else
      "with each step's robust sandwich")
  }

  # Back onto the stored layout, which repeats each shared vector once per
  # origin row, as the fit's own variance does.
  if (!identical(src3, seq_along(src3))) {
    V <- V[src3, src3, drop = FALSE]; V2 <- V2[src3, src3, drop = FALSE]
    if (!is.null(B33)) B33 <- B33[src3, src3, drop = FALSE]
  }
  out <- list(V = V, V2 = V2, S11 = S11, method = method)
  # The pieces a test needs to check the propagation term from outside: the
  # cross derivative, step 1's reduced point and what step 3 reads off it.
  if (parts) out <- c(out, list(H12 = info$H12, r0 = r0, par3 = par3,
                                lay3 = lay3, step1_side = step1_side,
                                design_step1 = B11, design_step3 = B33))
  out
}

# H12 = J' C, the cross derivative of step 3's log-likelihood in step 1's
# reduced vector (rows) and step 3's (columns), through the error tables
# (.lta_threestep_vcov() says why that is exact under modal assignment). J is
# the central difference of the tables' cells in step 1's vector, on the step
# the whole-objective difference uses; C the central difference of the cells'
# gradient in step 3's vector, on .lta_score_hessian_cols()'s step for a
# gradient. Cells are taken raw, every entry of every table, so no choice of
# free coordinates enters. NULL where the cell gradient does not describe
# step 3 (the caller then differences the whole objective).
.lta_threestep_h12_chain <- function(step1_side, r0, st3c, W3c, wc, par3, lay3,
                                     src3 = seq_along(par3)) {
  em0 <- step1_side(r0)$emission
  st3 <- st3c
  for (t in seq_along(em0)) st3$mm$models[[t]]$parameters$pis <- em0[[t]]
  st3$weights_vec <- wc
  cg <- .lta_threestep_cell_grad(st3, W3c, lay3)
  if (is.null(cg)) return(NULL)
  if (!identical(src3, seq_along(par3))) { cg0 <- cg; cg <- function(v) cg0(v[src3]) }
  g0 <- cg(par3)
  if (length(g0) != length(unlist(em0)) || !all(is.finite(g0))) return(NULL)

  h1 <- .fd_hessian_step * pmax(1, abs(r0))
  J <- vapply(seq_along(r0), function(a) {
    rp <- r0; rp[a] <- rp[a] + h1[a]
    rm <- r0; rm[a] <- rm[a] - h1[a]
    (unlist(step1_side(rp)$emission) - unlist(step1_side(rm)$emission)) /
      (2 * h1[a])
  }, numeric(length(g0)))
  h3 <- 1e-5 * pmax(1, abs(par3))
  C <- vapply(seq_along(par3), function(b) {
    vp <- par3; vp[b] <- vp[b] + h3[b]
    vm <- par3; vm[b] <- vm[b] - h3[b]
    (cg(vp) - cg(vm)) / (2 * h3[b])
  }, numeric(length(g0)))
  crossprod(matrix(J, length(g0)), matrix(C, length(g0)))
}

# The gradient of step 3's log-likelihood in the raw cells of its fixed
# emission tables, as a function of step 3's packed vector. Step 3's indicator
# at occasion t is the one assigned status, emitted with probability
# P_t[s, w] from true status s, so by the Fisher identity
#   d ll / d P_t[s, w] = sum_i w_i P(S_t = s | data_i) 1{W_it = w} / P_t[s, w],
# the posterior including the distal outcome where it rides in the emission.
# With classes above the chain (the higher-order step 3) the posterior of a
# status is each class's chain's, averaged over the case's class posterior.
# A cell the multinoulli density clamps does not move it, and gets zero. NULL
# for a step 3 that is not one categorical indicator per occasion, and for a
# mixture that carries a distal outcome.
.lta_threestep_cell_grad <- function(st3, W3c, lay3) {
  Tn   <- st3$n_times
  mods <- st3$mm$models
  if (!identical(as.integer(st3$mm$n_items), 1L) ||
      !all(vapply(mods, function(m)
        inherits(m, c("multinoulli", "multinoulli_nan")), logical(1))))
    return(NULL)
  C <- st3$n_classes %||% 1L
  if (C > 1L && !is.null(st3$mm$distal)) return(NULL)
  # A case with no assigned type at an occasion (a missing dimension) adds
  # nothing to that occasion's cells: its row of indicators is zero.
  O <- lapply(seq_len(Tn), function(t) {
    o <- one_hot(W3c[, .time_block_cols(t, 1L), drop = FALSE],
                 mods[[t]]$max_val, mods[[t]]$cats)
    o[is.na(o)] <- 0
    o
  })
  w <- st3$weights_vec
  function(v) {
    st <- .lta_par_unpack(v, st3, lay3)
    logB <- .lta_emission_loglik(st$mm, W3c)
    gam <- if (C == 1L) .lta_forward_backward(logB, .lta_log_delta(st, FALSE),
                                              .lta_log_tau(st, FALSE), w)$gamma
    else {
      fbs <- lapply(seq_len(C), function(c) {
        sub <- .lta_class_state(st, c)
        .lta_forward_backward(logB, log(pmax(sub$delta, 1e-300)),
                              lapply(sub$tau, function(m) log(pmax(m, 1e-300))), w)
      })
      L <- vapply(fbs, function(f) f$ll, numeric(nrow(W3c))) +
        rep(log(pmax(st$class_weights, 1e-300)), each = nrow(W3c))
      L <- matrix(L, nrow(W3c))
      R <- exp(L - logsumexp(L, MARGIN = 1))
      lapply(seq_len(Tn), function(t)
        Reduce(`+`, lapply(seq_len(C), function(c) R[, c] * fbs[[c]]$gamma[[t]])))
    }
    unlist(lapply(seq_len(Tn), function(t) {
      p  <- st$mm$models[[t]]$parameters$pis
      pc <- .clamp_prob(p)
      g  <- crossprod(gam[[t]] * w, O[[t]]) / pc
      g[pc != p] <- 0
      g
    }))
  }
}

# Put the corrected variance on the fit: the structural block of `se$vcov`,
# the probability-scale standard errors read off it, and V2 kept alongside.
.lta_threestep_attach_vcov <- function(fit, s12, Z = NULL) {
  if (is.null(fit$se) || is.null(fit$se$vcov)) return(fit)
  ts <- tryCatch(.lta_threestep_vcov(fit, s12, Z), error = function(e) {
    warning("The three-step standard errors could not be corrected for step ",
            "1's uncertainty and treat the classification error as known: ",
            conditionMessage(e), call. = FALSE)
    NULL
  })
  if (is.null(ts) || !identical(dim(ts$V), dim(fit$se$vcov))) return(fit)

  fit$se$vcov         <- ts$V
  fit$se$prob_se      <- .lta_prob_se(fit$se$blocks, ts$V)
  fit$se$conditional  <- FALSE
  fit$se$threestep    <- TRUE
  fit$se$threestep_V2 <- ts$V2
  fit$se$step1_vcov   <- ts$S11
  fit$se$method       <- ts$method
  fit
}

# ------------------------------------------------------------------------------
# Step three under the BCH correction.
# ------------------------------------------------------------------------------
#
# Bolck, Croon and Hagenaars (2004) correct the classify-analyse estimator by
# reweighting rather than by modelling the error: a case assigned status w at
# occasion t carries weight D_t^-1[w, s] on true status s, where D_t is the
# occasion's classification-error table read the other way round (rows the true
# status, columns the assigned one). Averaged over the cases, the weights undo
# the misclassification exactly. Some are negative, necessarily, and are kept.
#
# For a chain the weight on a whole status path is the product of the
# occasions' weights (Asparouhov and Muthen, 2014, eq. 2), which
# makes step 3 a weighted fit of the initial-status and transition model to
# the paths themselves, with no latent variable left and so no E-step. The
# occasions' weights come from the transition-free step 1, whose posterior at
# each occasion depends on that occasion's items alone -- the property the ML
# correction relies on too, for the same reason.
#
# Modal assignment only: the weights are rows of D_t^-1 picked by the assigned
# status, and under proportional assignment there is no single row to pick.

# The n x K^T matrix of path weights, case weights included. Columns follow
# expand.grid() over the occasions, occasion 1 fastest. Each row sums to the
# case's weight, because every row of D_t^-1 sums to one.
.lta_threestep_bch_weights <- function(s12) {
  K  <- s12$step1$n_statuses
  Tn <- s12$step1$n_times
  grid <- as.matrix(expand.grid(rep(list(seq_len(K)), Tn)))
  out  <- matrix(.lta_threestep_case_w(s12), nrow(s12$modal), nrow(grid))
  for (t in seq_len(Tn)) {
    # s12$D[[t]] has rows the assigned status; its transpose is the table the
    # weights invert.
    B   <- solve(t(s12$D[[t]]))[s12$modal[, t], , drop = FALSE]
    out <- out * B[, grid[, t], drop = FALSE]
  }
  out
}

# Step three on fixed path weights. `case_w` is the matrix above, taken as an
# argument so that weights formed elsewhere can be passed in.
#
# The fit starts as the uncorrected step 3 -- identity error tables, the
# assigned paths taken at face value -- and is moved to the maximum of the
# BCH-weighted log-likelihood
#
#   sum_i sum_path case_w[i, path] log P(path | z_i).
#
# It is not refitted by EM: the search refuses negative weights, and with the
# paths observed there is nothing for an E-step to do. The objective is summed
# per (covariate pattern, path) cell, so it costs K^T evaluations per pattern
# whatever the sample size, and is maximised over the fit's own packed vector
# from the uncorrected estimate: quasi-Newton, then Newton on the numerical
# Hessian to a gradient of 1e-6. A cell whose summed weight is negative pushes
# its path's probability to zero; in a model saturated in the paths that has no
# interior maximum, and the check below refuses rather than reports it.
#
# The variance is the case-clustered sandwich: the weights make the objective a
# pseudo-likelihood, so its Hessian alone is not the variance, and each case's
# score is summed over all of its paths before the outer product, which counts
# a case once however many paths it is spread over. The uncertainty in the
# weights themselves, from step 1, is not propagated.
.lta_threestep_bch_step3 <- function(s12, cl, env, case_w, distal = NULL) {
  K  <- s12$step1$n_statuses
  Tn <- s12$step1$n_times
  s0 <- s12
  s0$D <- rep(list(diag(K)), Tn)
  fit <- .lta_threestep_step3(s0, cl, env)

  grid <- as.matrix(expand.grid(rep(list(seq_len(K)), Tn)))
  G    <- nrow(grid)
  n    <- nrow(case_w)
  Zall <- cbind(fit$Z_delta, fit$Z_tau)
  if (is.null(Zall)) {
    idx     <- rep(1L, n)
    rep_row <- 1L
  } else {
    pat     <- .pattern_index(Zall)
    idx     <- pat$idx
    rep_row <- which(pat$rep_row)
  }
  P <- length(rep_row)

  # Cell (pattern p, path g) is row (g - 1) * P + p. .pattern_index() numbers
  # the patterns by first appearance, which is rowsum()'s unsorted order.
  st    <- fit
  wc    <- as.vector(rowsum(case_w, idx, reorder = FALSE))
  Wc    <- grid[rep(seq_len(G), each = P), , drop = FALSE]
  cells <- rep(rep_row, times = G)
  if (!is.null(fit$Z_delta)) st$Z_delta <- fit$Z_delta[cells, , drop = FALSE]
  if (!is.null(fit$Z_tau))   st$Z_tau   <- fit$Z_tau[cells, , drop = FALSE]
  st$weights_vec <- wc
  st$.tau_design_cache <- NULL
  lay <- .lta_par_layout(fit)
  par <- .lta_par_pack(fit, lay)

  llc  <- function(v) .lta_ll_case(st, Wc, v, lay)
  ll   <- function(v) {
    val <- sum(wc * llc(v))
    if (is.finite(val)) val else -1e300
  }
  grad <- function(v) {
    h <- .step1_fd_step * pmax(1, abs(v))
    vapply(seq_along(v), function(j) {
      e <- replace(numeric(length(v)), j, h[j])
      (ll(v + e) - ll(v - e)) / (2 * h[j])
    }, numeric(1))
  }

  par <- stats::optim(par, ll, grad, method = "BFGS",
                      control = list(fnscale = -1, maxit = 1000,
                                     reltol = 1e-14))$par
  for (it in seq_len(50L)) {
    g <- grad(par)
    H <- .step1_fd_hessian(ll, par)
    H <- (H + t(H)) / 2
    if (max(abs(g)) < 1e-6) break
    step <- tryCatch(solve(-H, g), error = function(e) NULL)
    if (is.null(step)) break
    f0 <- ll(par)
    a  <- 1
    while (a > 1e-8 && ll(par + a * step) < f0) a <- a / 2
    par <- par + a * step
  }
  ev <- eigen(H, symmetric = TRUE, only.values = TRUE)$values
  if (max(abs(grad(par))) > 1e-4 || max(ev) >= 0)
    stop("The BCH-weighted step-3 likelihood has no interior maximum on these ",
         "data: some status paths carry a negative total weight. Use ",
         "`correction = \"ML\"`.", call. = FALSE)

  # Written back onto the per-case fit, so the average tables it reports are
  # over the cases rather than over the cells.
  fit <- .lta_par_unpack(par, fit, lay)
  fit$prevalences <- .lta_prevalences(fit)
  fit$loglik    <- ll(par)
  fit$converged <- TRUE

  # The outcome's own estimates, closed form on the same weights; its
  # weighted log-likelihood joins the transitions' (the objective is their
  # sum), and its parameters the count. It is stored as the three-step's ML
  # outcome is, so the tables and contrasts read it the same way.
  dp <- NULL
  if (!is.null(distal)) {
    dp <- .lta_bch_distal_fit(distal, case_w, grid, Tn)
    fit$mm$distal  <- dp$dist
    fit$loglik     <- fit$loglik + dp$loglik
    fit$n_params   <- fit$n_params + .lta_distal_n_params(dp$dist)
    fit$loglik_parts <- c(transitions = ll(par), distal = dp$loglik)
  }
  # The criteria logLik(step = 3), AIC() and BIC() read are the BCH
  # objective's, not the identity-error start's. The entropies stay the
  # start's: BCH reweights the paths and forms no posterior of its own.
  fit$metrics <- .lta_metrics(fit)

  if (!is.null(fit$se) && !is.null(fit$se$vcov) &&
      identical(dim(fit$se$vcov), c(length(par), length(par)))) {
    h  <- .step1_fd_step * pmax(1, abs(par))
    Gc <- matrix(vapply(seq_along(par), function(j) {
      e <- replace(numeric(length(par)), j, h[j])
      (llc(par + e) - llc(par - e)) / (2 * h[j])
    }, numeric(nrow(Wc))), nrow(Wc))
    S <- matrix(0, n, length(par))
    for (g in seq_len(G))
      S <- S + case_w[, g] * Gc[(g - 1L) * P + idx, , drop = FALSE]
    # Each case's score carries its weight; a frequency weight's meat takes
    # sqrt(w) instead (.meat_weights()), w identical cases each counted once.
    if (identical(s12$step1$weight_type, "frequency")) {
      w <- .lta_threestep_case_w(s12)
      S <- S * (.meat_weights(w, "frequency") / pmax(w, 1e-300))
    }
    nm <- dimnames(fit$se$vcov)
    # A distal outcome (R/lta_distal.R) is a separate term of the same
    # weighted objective: its Hessian is a block of its own, and its case
    # scores join the structural ones in one meat, which is what carries the
    # covariance between the transitions and the outcome's estimates.
    if (!is.null(dp)) {
      if (identical(s12$step1$weight_type, "frequency"))
        dp$S <- dp$S * (.meat_weights(w, "frequency") / pmax(w, 1e-300))
      H <- .block_diag(H, dp$H)
      S <- cbind(S, dp$S)
      if (!is.null(nm)) nm <- lapply(nm, function(x) c(x, dp$names))
    }
    Hi <- .psd_pinv(-H)
    V  <- Hi %*% crossprod(S) %*% Hi
    V  <- (V + t(V)) / 2
    dimnames(V) <- nm
    fit$se$vcov    <- V
    fit$se$prob_se <- .lta_prob_se(fit$se$blocks, V)
    fit$se$method  <- paste("Case-clustered sandwich of the BCH-weighted",
                            "step-3 log-likelihood; step-1 uncertainty",
                            "not propagated")
  }
  fit
}

# ------------------------------------------------------------------------------
# The entry point.
# ------------------------------------------------------------------------------
#
# fit_lta(n_steps = 3) hands its own call over here once its refusals have run.
# Steps one and two, then step three, each from the caller's call, so every
# argument the user wrote reaches the step that reads it and no other. The
# returned object is the step-3 fit -- the model the user asked about -- with
# what it was built from attached: the step-1 fit, and the error matrices step 3
# held fixed, in the rows-assigned, columns-true orientation they were formed in.
.lta_threestep <- function(cl, env, correction, assignment,
                           distal_on = "last") {
  s12 <- .lta_threestep_step12(cl, env, assignment = assignment,
                               correction = correction)

  # A case missing a covariate step 3 reads stays in step 1 and its
  # classification-error tables, and weighs zero in step 3 under "listwise"
  # (.lta_threestep_case_w()), which every step-3 route and the corrected
  # variance read; the step-1 term of that variance keeps every case.
  mp <- if (is.null(cl$missing_predictors)) "listwise" else
    match.arg(eval(cl$missing_predictors, env), c("listwise", "mean"))
  miss <- .lta_threestep_Z(s12, cl, env)$missing
  s12$keep <- if (any(miss))
    .predictor_keep(matrix(ifelse(miss, NA_real_, 0)), mp,
                    what = "transition model", noun = "covariate")

  bch_w <- NULL
  if (identical(correction, "BCH")) {
    bch_w <- .lta_threestep_bch_weights(s12)
    # A distal outcome is fitted beside the transitions on the same weights
    # (.lta_bch_distal_fit(), R/lta_distal.R), not inside step 3's emission,
    # so the structural fit is run without it.
    dist_in <- NULL
    cl_s    <- cl
    if (!is.null(cl$distal)) {
      d  <- as.data.frame(eval(cl$distal, env))
      md <- s12$step1$missing_data
      if (!is.null(md) && length(md$empty_rows) && nrow(d) == md$n_input_rows)
        d <- d[-md$empty_rows, , drop = FALSE]
      dist_in    <- .lta_distal_prepare(d, nrow(s12$modal))
      dist_in$on <- distal_on
      dist_in$variances <- .lta_distal_variances_arg(cl, env)
      cl_s$distal <- NULL
      cl_s$distal_on <- NULL
      cl_s$distal_variances <- NULL
    }
    fit   <- .lta_threestep_bch_step3(s12, cl_s, env, bch_w, dist_in)
  } else {
    fit <- .lta_threestep_step3(s12, cl, env)
    fit <- .lta_threestep_attach_vcov(fit, s12,
                                      .lta_threestep_Z(s12, cl, env)$Z)
  }

  # Under modal assignment step 3's rows are the cases, and one it left out
  # keeps its step-1 posterior: step 3 never read it.
  if (!is.null(s12$keep) && identical(assignment, "modal")) {
    out <- !s12$keep
    for (t in seq_along(fit$gamma))
      if (identical(dim(fit$gamma[[t]]), dim(s12$step1$gamma[[t]])))
        fit$gamma[[t]][out, ] <- s12$step1$gamma[[t]][out, ]
  }

  fit$n_steps   <- 3L
  fit$step1     <- s12$step1
  fit$threestep <- list(correction           = s12$correction,
                        assignment           = s12$assignment,
                        zero_floor           = s12$zero_floor,
                        smoothing            = s12$smoothing,
                        prevalences_step1    = s12$prevalences,
                        classification_error = s12$D,
                        modal                = s12$modal,
                        alignment            = s12$alignment,
                        bch_weights          = bch_w)
  if (!is.null(fit$mm$distal)) fit$distal <- .lta_distal_table(fit)
  # For the printed "Step 3 n" lines (R/case_counts.R): the distal on step 1's
  # rows, cut the way .lta_threestep_Z()'s caller cuts it.
  distal <- if (is.null(cl$distal)) NULL else as.data.frame(eval(cl$distal, env))
  md1 <- s12$step1$missing_data
  if (!is.null(distal) && length(md1$empty_rows) &&
      nrow(distal) == md1$n_input_rows)
    distal <- distal[-md1$empty_rows, , drop = FALSE]
  fit$step3_counts <- .lta_step_counts(length(miss), miss, s12$keep, mp,
                                       step = 3L, distal = distal,
                                       correction = s12$correction)
  fit
}
