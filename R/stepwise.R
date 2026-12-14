# ==============================================================================
# Shared stepwise-estimation internals
#
# These helpers factor the step-wise portions of fit_mixture_internal() into
# reusable pieces so that add_covariates() / add_outcome() can run steps 2-3 on
# an already-fitted measurement model without repeating step 1. Both entry
# points must produce byte-identical model states for the same inputs, so any
# change here affects the fit_mixture() path too.
# ==============================================================================

# Measurement-only fit metrics, computed after step 1 and before any structural
# model touches the state. The pooled class weights contribute K - 1 free
# parameters here even when a covariate model will later replace them, because
# at step 1 they are still estimated.
.step1_metrics <- function(model_state, n_params = NULL) {
  n_params_s1  <- n_params %||%
    (n_parameters(model_state$mm) + (model_state$n_components - 1))
  ll_s1        <- sum(model_state$sample_weights * model_state$lower_bound)
  resp_s1      <- exp(model_state$log_resp)
  abs_ent_s1   <- sum(model_state$sample_weights *
                        (-resp_s1 * log(resp_s1 + 1e-15)))
  # Use relative_entropy() to handle the K=1 edge case cleanly.
  rel_ent_s1   <- relative_entropy(abs_ent_s1,
                                   sum(model_state$sample_weights),
                                   model_state$n_components)
  n_eff <- model_state$n_eff
  bic_s1 <- -2 * ll_s1 + log(n_eff) * n_params_s1

  # The sample-size-adjusted BIC uses Sclove's (1987) effective sample size,
  # (n + 2)/24, in place of n.
  list(
    ll       = ll_s1,
    n_params = n_params_s1,
    aic      = -2 * ll_s1 + 2 * n_params_s1,
    bic      = bic_s1,
    caic     = -2 * ll_s1 + (log(n_eff) + 1) * n_params_s1,
    # AWE: Banfield & Raftery (1993), in the form Masyn (2013) gives.
    awe      = -2 * ll_s1 + 2 * n_params_s1 * (log(n_eff) + 1.5),
    aic3     = -2 * ll_s1 + 3 * n_params_s1,
    # ICL: BIC penalised by twice the absolute classification entropy
    # (Baudry).
    icl      = bic_s1 + 2 * abs_ent_s1,
    sabic    = -2 * ll_s1 + log((n_eff + 2) / 24) * n_params_s1,
    entropy  = rel_ent_s1,
    # The search that found the measurement model: a methods paragraph built
    # from a later step reports these, not the later step's single start.
    n_starts     = model_state$n_starts %||% model_state$metrics$n_starts,
    n_replicated = model_state$n_replicated %||% model_state$metrics$n_replicated,
    n_requested  = model_state$n_requested %||% model_state$metrics$n_requested
  )
}

# Mirror the design onto the structural sub-model so that variance code
# running inside m_step methods (which only receive the sub-model) can
# reach the strata and cluster vectors. These are kept row-aligned with the
# data the sub-model is fit on by any caller that subsets rows.
.mirror_design_onto_sm <- function(model_state) {
  if (!is.null(model_state$sm)) {
    model_state$sm$strata            <- model_state$strata
    model_state$sm$cluster           <- model_state$cluster
    model_state$sm$has_survey_design <- model_state$has_survey_design
  }
  model_state
}

# The two-step's step 2 on the pattern table. With the measurement model held,
# a case's joint log-likelihood is a function of its measurement pattern (its
# group among it) and its structural row: the class regression's predictors and
# the outcome. Cases that agree on both are interchangeable, so step 2's EM and
# finish run on one row per distinct (pattern, structural row), weighted by its
# count -- the economy step 1 has had since .collapse_patterns(). Every prior
# the step-2 objective carries reads the weights or only which covariate
# patterns occur (.qn_sm_prior(), .distal_cat_prior_setup()), so the objective
# is the same weighted sum. On 30,000 cases in two groups with six binary items
# and a three-category outcome that is a few hundred rows.
#
# Only the joint model of a multiple-group fit (a nested class regression and
# outcome) collapses, on a measurement model .collapsible_mm() accepts other
# than direct effects, with no survey design, nobody listwise deleted, and at
# least half the rows duplicates; a continuous outcome or predictor leaves
# nearly every row unique and fails that last gate by itself.
# `options(mixtureEM.twostep_collapse = FALSE)` keeps the full rows.
.twostep_collapse <- function(model_state, X, Y) {
  if (!isTRUE(getOption("mixtureEM.twostep_collapse", TRUE))) return(NULL)
  if (!inherits(model_state$sm, "nested") || !is.matrix(X) || !is.matrix(Y) ||
      !is.null(model_state$struct_keep) || .is_dif(model_state$mm) ||
      !.collapsible_mm(model_state) || !.collapse_width_ok(model_state, X))
    return(NULL)
  n <- nrow(X)
  w <- model_state$sample_weights %||% rep(1, n)
  if (length(w) != n) return(NULL)
  pat <- .pattern_index(X, Y)
  if (sum(pat$rep_row) > 0.5 * n) return(NULL)
  Yc <- Y[pat$rep_row, , drop = FALSE]
  # Attributes the structural model reads (term labels and the like) travel
  # with the rows; none of them is per case.
  a <- attributes(Y)
  for (nm in setdiff(names(a), c("dim", "dimnames"))) attr(Yc, nm) <- a[[nm]]
  # rowsum() returns its groups sorted by label, and .pattern_index()'s labels
  # are 1..P in first-appearance order, the order of the representative rows.
  list(X = X[pat$rep_row, , drop = FALSE], Y = Yc, rep_row = pat$rep_row,
       w = as.vector(rowsum(w, pat$idx)), w_orig = model_state$sample_weights)
}

# The full rows back after step 2 ran on the pattern table: the case weights,
# each case's posteriors and log-likelihood (.expand_patterns()), and the
# outcome blocks' own M-step at those posteriors, so whatever an outcome model
# derives from its rows (its information, a Wald covariance) is the full
# sample's, as the finish leaves it on the row path (R/qn_finish.R). The
# class regression is left where it is: its M-step would refit it at the
# posteriors and move it off the maximum.
.twostep_expand <- function(model_state, coll, X, Y) {
  model_state <- .expand_patterns(model_state, coll, X, Y)
  w  <- model_state$sample_weights
  wt <- if (!is.null(w) && any(w != 1)) w
  resp <- exp(model_state$log_resp)
  cols <- .nested_sm_cols(model_state$sm)
  for (j in seq_along(model_state$sm$models)) {
    m <- model_state$sm$models[[j]]
    if (inherits(m, c("covariate", "group_prevalence"))) next
    Yj <- Y[, cols[[j]], drop = FALSE]
    model_state$sm$models[[j]] <- if (is.null(wt)) m_step(m, Yj, resp) else
      m_step(m, Yj, resp, weights = wt)
  }
  e <- e_step(model_state, X, Y)
  model_state$log_resp    <- e$log_resp
  model_state$lower_bound <- e$log_prob_norm
  model_state
}

# Fit the structural model on top of a completed step-1 state. The measurement
# model is frozen at this point; only $sm (and, for the two-step and the ML
# correction, the joint posteriors) change. Callers are responsible for having
# run fit_em() with Y = NULL first so $log_resp holds measurement-only
# posteriors.
.apply_structural_steps <- function(model_state, X, Y, n_steps, correction,
                                    max_iter, se,
                                    assignment = "proportional",
                                    refine = TRUE) {
  if (is.null(Y) || is.null(model_state$sm)) return(model_state)

  if (n_steps == 2) {
    # The two-step estimator of Bakk and Kuha (2018): the measurement model is
    # held at its step-1 estimate and the structural parameters maximise the
    # full joint log-likelihood, sum_i log sum_k P(k | z_i) P(y_i | k). That is
    # one-step estimation with the measurement block fixed -- no class
    # assignment and no classification table. The step-1 posteriors are only
    # the starting point for `sm`; from there the ordinary EM loop runs with
    # `Y` supplied, so every E-step re-scores each case under the joint model
    # as the structural parameters move. Reusing the step-1 posteriors for
    # the whole fit instead would be the uncorrected third step, which lives
    # under `n_steps = 3, correction = "none"` below.
    #
    # The pooled class weights are frozen too, whatever the structural model.
    # With class predictors they never enter the joint likelihood (see
    # `covariate_active` in e_step()), so updating them would only replace the
    # step-1 vector that .check_stepwise_fit() later rebuilds the
    # measurement-only posteriors from; with a distal outcome they are part of
    # the fixed step-1 block by definition (Bakk and Kuha, sec. 2.3).
    #
    # The covariance is the pseudo-maximum-likelihood one of Bakk and Kuha
    # (eq. 5), R/twostep_variance.R -- not the step-3 sandwich, which is the
    # three-step's formula. A lone distal outcome takes the same variance with
    # the class sizes in step 1's block; an outcome with covariates keeps the
    # M-step's own.
    #
    # Cases listwise deleted for a missing class predictor or outcome covariate
    # (`struct_keep`) weigh zero while step 2 runs and keep their step-1
    # posteriors after it; step 1's variance still counts them.
    resp   <- exp(model_state$log_resp)
    s_keep <- model_state$struct_keep
    w_all  <- model_state$sample_weights
    # `missing_predictors = "fiml"` with a predictor missing: the same joint
    # likelihood with the missing predictors integrated or summed out
    # (R/fiml_predictors.R), maximised directly; the completed values and the
    # step-1 posteriors only start it.
    if (.fiml_active(model_state, Y)) {
      Yc <- complete_covariates(as.matrix(Y))
      model_state$sm <- m_step(init_params(model_state$sm, Yc, resp), Yc,
                               resp, weights = w_all)
      return(.fiml_step3(model_state, X, Y, resp, NULL, w_all, se,
                         assignment, w_all, resp, two_step = TRUE))
    }
    model_state$sm <- init_params(model_state$sm, Y, resp)
    if (is.null(s_keep)) {
      model_state$sm <- m_step(model_state$sm, Y, resp)
    } else {
      model_state$sample_weights <- w_all * s_keep
      model_state$sm <- m_step(model_state$sm, Y, resp,
                               weights = model_state$sample_weights)
    }
    model_state$frozen <- c("mm", "weights")
    # A multiple-group fit's joint model (class regression and outcome, one
    # nested model) hands over to the finish after a few dozen iterations.
    em_iter <- if (isTRUE(refine) && inherits(model_state$sm, "nested"))
      min(max_iter, .group_twostep_em_iter) else max_iter
    # Where every case is one of a few hundred patterns (group, answers,
    # outcome, discrete predictors), step 2 runs on one row per pattern
    # carrying its count (.twostep_collapse()), and the full rows come back
    # before anything is reported.
    coll <- .twostep_collapse(model_state, X, Y)
    Xs <- X; Ys <- Y
    if (!is.null(coll)) {
      Xs <- coll$X; Ys <- coll$Y
      model_state$sample_weights <- coll$w
      model_state$log_resp <- model_state$log_resp[coll$rep_row, , drop = FALSE]
    }
    # The held measurement model's log-density is one matrix for all of it.
    model_state$mm_ll_frozen <- log_likelihood(model_state$mm, Xs)
    model_state <- fit_single_init(model_state, Xs, Ys, max_iter = em_iter,
                                   refine = FALSE, init_state = model_state)
    # EM gets the structural block into its basin and the Newton-type finish
    # (R/qn_finish.R) takes it to the maximum, over the structural coordinates
    # only: the frozen blocks stay exactly where step 1 left them.
    if (isTRUE(refine)) {
      fin <- .qn_finish_mixture(model_state, Xs, Ys)
      if (!is.null(fin)) model_state <- fin
      # A finish that does not run leaves EM to go on from where it handed over.
      else if (em_iter < max_iter && !isTRUE(model_state$converged))
        model_state <- fit_single_init(model_state, Xs, Ys,
                                       max_iter = max_iter - em_iter,
                                       refine = FALSE, init_state = model_state)
    }
    model_state$mm_ll_frozen <- NULL
    if (!is.null(coll)) model_state <- .twostep_expand(model_state, coll, X, Y)
    model_state$frozen <- NULL
    model_state <- .attach_twostep_covariate_vcov(
      model_state, X, Y, model_state$sample_weights, se = se, w1 = w_all,
      table = coll)
    if (!is.null(s_keep)) {
      model_state$sample_weights <- w_all
      model_state$log_resp[!s_keep, ] <- log(pmax(resp[!s_keep, , drop = FALSE],
                                                   1e-300))
      model_state$lower_bound[!s_keep] <- 0
    }

  } else if (n_steps == 3) {
    if (correction == "ML") {
      model_state <- fit_ml(model_state, X, Y, max_iter = max_iter, se = se,
                            assignment = assignment)
    } else if (correction == "BCH") {
      model_state <- fit_bch(model_state, X, Y, assignment = assignment,
                             max_iter = max_iter, se = se)
    } else {
      # correction = "none": the uncorrected third step. The measurement model
      # is frozen; the structural model is fitted to the assigned classes with
      # no bias correction -- the step-1 posteriors under proportional
      # assignment, the one-hot modal class under modal assignment (the
      # classify-analyze approach) -- each case weighted by its sampling
      # weight, and by zero when a missing predictor drops it.
      resp   <- exp(model_state$log_resp)
      A3     <- if (identical(assignment, "modal")) get_modal_resp(resp) else resp
      w_all  <- model_state$sample_weights %||% rep(1, nrow(resp))
      s_keep <- model_state$struct_keep
      w3     <- if (is.null(s_keep)) w_all else w_all * s_keep
      if (.fiml_active(model_state, Y)) {
        Yc <- complete_covariates(as.matrix(Y))
        model_state$sm <- m_step(init_params(model_state$sm, Yc, A3), Yc,
                                 A3, weights = w_all)
        return(.fiml_step3(model_state, X, Y, A3, NULL, w_all, se,
                           assignment, w_all, resp))
      }
      model_state$sm <- init_params(model_state$sm, Y, A3)
      model_state$sm <- m_step(model_state$sm, Y, A3, weights = w3)
      model_state <- .attach_step3_covariate_vcov(
        model_state, X, Y, A3, NULL, w3, se = se, assignment = assignment,
        w1 = w_all)
    }
  }

  model_state
}

# Which cases a class-membership regression is fitted to, under
# `missing_predictors`. "listwise" drops a case missing any predictor; "mean"
# keeps every case and completes its predictors with complete_covariates().
# Returns NULL when every case is kept, so a fit with complete predictors runs
# exactly the code it always has, and a logical vector otherwise, with a
# message naming how many cases were dropped.
#
# `whole_case = TRUE` is the one-step model, where the case is removed from
# the fit altogether, indicators included, and the message says so.
#
# The same rule serves an outcome's covariates. `cols` names the columns of Y
# that are covariates (.structural_covariate_cols()): a distal outcome's own
# column is not one, because a missing outcome is masked by its likelihood
# rather than deleted. `what` and `noun` word the message.
.predictor_keep <- function(Y, missing_predictors, whole_case = FALSE,
                            cols = NULL,
                            what = "class-membership regression",
                            noun = "predictor") {
  if (is.null(Y) || missing_predictors %in% c("mean", "fiml")) return(NULL)
  if (!is.null(cols)) {
    if (!length(cols)) return(NULL)
    Y <- Y[, cols, drop = FALSE]
  }
  if (!anyNA(Y)) return(NULL)
  keep <- stats::complete.cases(Y)
  if (!any(keep))
    stop(sprintf(paste0(
      "Every case is missing at least one %s, so the %s has no data. Set ",
      "`missing_predictors = \"mean\"` to complete them instead."),
      noun, what), call. = FALSE)
  n_drop <- sum(!keep)
  message(sprintf(paste0(
    "%d case%s missing a %s %s left out of the %s (n = %d used). ",
    "Set `missing_predictors = \"mean\"` to complete them instead."),
    n_drop, if (n_drop == 1L) "" else "s", noun,
    if (n_drop == 1L) "was" else "were",
    if (whole_case) "model" else what, sum(keep)))
  keep
}

# The columns of a structural model's data that are covariates, and so fall
# under `missing_predictors`: all of a class regression's, every column after
# the first of a distal outcome with covariates (the first is the outcome),
# none of an outcome without them. A nested model's blocks are walked in the
# order its data were bound. Returns NULL when there are none.
.structural_covariate_cols <- function(engine, Y) {
  if (is.null(Y) || is.null(engine)) return(NULL)
  Y <- as.matrix(Y)
  class_reg <- c("covariate", "predict_class")
  adjusted  <- c("continuous_outcome_adjusted", "continuous_outcome_moderated",
                 "categorical_outcome_adjusted", "categorical_outcome_moderated",
                 "distal_continuous_pooled", "distal_continuous_regression",
                 "distal_pooled", "distal_regression")
  one <- function(model, idx, n_dep = 1L) {
    if (model %in% class_reg) idx
    else if (identical(model, "mediation_path"))
      idx[-seq_len(n_dep)]
    else if (model %in% adjusted && length(idx) > 1L) idx[-1L]
    else integer(0)
  }
  cols <- if (is.list(engine)) {
    start <- 0L
    unlist(lapply(engine, function(b) {
      idx   <- start + seq_len(b$n_columns)
      start <<- start + b$n_columns
      one(b$model, idx, (b$n_outcomes %||% 0L) + (b$n_mediators %||% 1L))
    }))
  } else one(engine, seq_len(ncol(Y)))
  if (length(cols)) as.integer(cols) else NULL
}

# How .predictor_keep() words its message for a structural engine.
.structural_keep_words <- function(engine) {
  if (is.list(engine))
    list(what = "step-3 model", noun = "predictor or covariate")
  else if (engine %in% c("covariate", "predict_class"))
    list(what = "class-membership regression", noun = "predictor")
  else list(what = "outcome regression", noun = "covariate")
}

# A class regression's coefficient columns named from its data's column names
# (`y_names`, with "Intercept" first when it has one), and the original
# variable each column belongs to (`y_terms`, .covariate_terms()) stored as
# `terms`: kept beside the coefficients rather than re-derived from their
# names, because the k-1 dummies of a k-level factor are one term and no
# naming convention makes that recoverable unambiguously. The intercept is its
# own term and is never a candidate for an omnibus test.
.name_covariate_beta <- function(sm, y_names, y_terms) {
  if (is.null(sm$parameters$beta)) return(sm)
  D <- ncol(sm$parameters$beta)
  icpt <- isTRUE(sm$intercept)
  cov_names <- if (icpt) c("Intercept", y_names) else y_names
  if (length(cov_names) == D) colnames(sm$parameters$beta) <- cov_names
  cov_terms <- if (icpt) c("Intercept", y_terms) else y_terms
  if (length(cov_terms) == D) sm$parameters$terms <- cov_terms
  sm
}

# Display names on a continuous outcome's beta_pooled, from its block's column
# names (the outcome first, then its covariates): class intercepts, pooled
# slopes, then a class-specific ("moderated") covariate's K columns, named
# "term:Class{k}" -- the names summary() prints and outcome_contrasts(term =)
# locates the block by.
.name_pooled_distal <- function(sm, y_names) {
  if (is.null(sm$parameters$beta_pooled)) return(sm)
  K   <- sm$n_components
  cov <- if (length(y_names) > 1L) y_names[-1L] else character(0L)
  mod <- sm$moderated %||% integer(0)
  pooled <- if (length(mod) > 0L) cov[-mod] else cov
  mods <- unlist(lapply(cov[mod], function(term) paste0(term, ":Class", seq_len(K))))
  nms <- c(paste0("Class_", seq_len(K)), pooled, mods)
  if (length(nms) == ncol(sm$parameters$beta_pooled))
    colnames(sm$parameters$beta_pooled) <- nms
  sm
}

# Post-fit finishing shared by every estimation path: optional class sorting,
# display names on the fitted parameter blocks, and the combined-model metrics.
.finalize_model_state <- function(model_state, X, Y, order_by_size) {
  if (order_by_size) model_state <- sort_model_classes(model_state)

  # Attach column names.
  # Guard: only assign colnames to pis when dimensions match (Bernoulli: J cols;
  # Multinoulli: J*M cols - colnames(X) has length J so would misfire there).
  if (!is.null(colnames(X)) && !is.null(model_state$mm$parameters$pis) &&
      ncol(model_state$mm$parameters$pis) == ncol(X))
    colnames(model_state$mm$parameters$pis) <- colnames(X)

  # Attach column names to betas for distal_continuous_regression.
  if (!is.null(Y) && !is.null(model_state$sm) &&
      inherits(model_state$sm, "distal_continuous_regression") &&
      !is.null(model_state$sm$parameters$betas)) {
    K_br    <- model_state$n_components
    y_names <- if (!is.null(colnames(Y))) colnames(Y) else
      paste0("V", seq_len(ncol(Y)))
    cov_names_br <- if (ncol(Y) > 1L) y_names[-1L] else character(0L)
    br_names     <- c("Intercept", cov_names_br)
    if (length(br_names) == ncol(model_state$sm$parameters$betas))
      colnames(model_state$sm$parameters$betas) <- br_names
  }

  # Attach column names to beta_pooled for distal_continuous_pooled so that
  # summary() displays real variable names instead of Z1, Z2, etc. A
  # class-specific ("moderated") covariate gets one column per class, named
  # "term:Class{k}", following its block in the beta_pooled layout.
  if (!is.null(Y) && !is.null(model_state$sm) &&
      inherits(model_state$sm, "distal_continuous_pooled"))
    model_state$sm <- .name_pooled_distal(
      model_state$sm, colnames(Y) %||% paste0("V", seq_len(ncol(Y))))

  # Attach covariate names to beta only when the SM has been initialised.
  # Guards against NULL beta on paths where the SM was not fit. A class
  # regression inside a nested model (the joint add_outcome(predictors = ))
  # reads its own block of Y's columns, in the order the blocks were bound.
  if (!is.null(Y) && !is.null(model_state$sm)) {
    y_col_names <- colnames(Y) %||% paste0("V", seq_len(ncol(Y)))
    y_terms     <- .covariate_terms(Y)
    if (inherits(model_state$sm, "covariate")) {
      model_state$sm <- .name_covariate_beta(model_state$sm, y_col_names, y_terms)
    } else if (inherits(model_state$sm, "nested")) {
      start <- 0L
      for (b in names(model_state$sm$models)) {
        idx <- start + seq_len(model_state$sm$columns_per_model[[b]])
        start <- start + length(idx)
        if (max(idx) > ncol(Y)) next
        if (inherits(model_state$sm$models[[b]], "covariate"))
          model_state$sm$models[[b]] <- .name_covariate_beta(
            model_state$sm$models[[b]], y_col_names[idx], y_terms[idx])
        else if (inherits(model_state$sm$models[[b]], "distal_continuous_pooled"))
          model_state$sm$models[[b]] <- .name_pooled_distal(
            model_state$sm$models[[b]], y_col_names[idx])
      }
    }
  }

  # Final metrics
  # When a structural model supplies class probabilities directly (see
  # `.supplies_class_probs()`) it replaces the pooled class weights in the
  # likelihood entirely (see `covariate_active` in `e_step()`), and its own
  # `n_parameters()` already counts its full set of free class-probability
  # parameters. Adding the pooled-weights `K-1` term on top of that would
  # double-count.
  n_params <- n_parameters(model_state$mm)
  if (!.supplies_class_probs(model_state$sm)) n_params <- n_params + (model_state$n_components - 1)
  if (!is.null(model_state$sm)) n_params <- n_params + n_parameters(model_state$sm)
  # A one-step fit with missing predictors integrated out also estimates
  # their model, and its log-likelihood includes their density.
  if (identical(as.integer(model_state$n_steps), 1L) &&
      identical(model_state$missing_predictors, "fiml"))
    n_params <- n_params +
      (.fiml_cov_block(model_state$sm)$parameters$predictor_model$n_parameters %||% 0L)
  ll       <- sum(model_state$sample_weights * model_state$lower_bound)
  resp     <- exp(model_state$log_resp)
  abs_ent  <- sum(model_state$sample_weights * (-resp * log(resp + 1e-15)))
  # Use relative_entropy() to handle the K=1 edge case cleanly.
  ent      <- relative_entropy(abs_ent,
                               sum(model_state$sample_weights),
                               model_state$n_components)
  n_eff    <- model_state$n_eff
  bic      <- -2 * ll + log(n_eff) * n_params

  model_state$metrics <- list(
    ll       = ll,
    n_params = n_params,
    aic      = -2 * ll + 2 * n_params,
    bic      = bic,
    caic     = -2 * ll + (log(n_eff) + 1) * n_params,
    awe      = -2 * ll + 2 * n_params * (log(n_eff) + 1.5),
    aic3     = -2 * ll + 3 * n_params,
    icl      = bic + 2 * abs_ent,
    sabic    = -2 * ll + log((n_eff + 2) / 24) * n_params,
    entropy  = ent,
    # How many restarts found this solution, out of how many were run. Carried
    # up from fit_em(); absent on a state that did not come through it.
    n_starts     = model_state$n_starts,
    n_replicated = model_state$n_replicated,
    # How many were asked for, which on a staged search is not how many ran to
    # convergence. Both numbers are needed: the first is what the user set and
    # what a reporting checklist asks for, the second is what the count of
    # replications is out of.
    n_requested  = model_state$n_requested,
    # The spike check (fit_em()): the reported fit's score with its single
    # best-fitted case removed, the best such score among the restarts, and
    # whether the two name different solutions. Reported, never used to select.
    kdel_ll        = model_state$kdel_ll,
    kdel_best      = model_state$kdel_best,
    kdel_disagrees = model_state$kdel_disagrees
  )
  # Restarts that ended on a degenerate spike and were counted as failures to
  # converge (fit_em()); `all_degenerate` when every one did and the reported
  # fit is the best of them. Present only on a search that met one.
  model_state$metrics$n_set_aside    <- model_state$n_set_aside
  model_state$metrics$all_degenerate <- model_state$all_degenerate

  # A class regression without a finite maximum (R/separation.R).
  model_state <- .flag_class_reg_separation(model_state, Y)

  model_state
}

# The block of fit indices under the header, shared by print.mixture_model()
# and print.lta_model() so the two cannot show different sets.
#
# These six were once exactly the columns of compare_mixtures()'s fit_table;
# that table has since grown CAIC, AIC3 and ICL (roadmap 4.1) without this
# block following it. That is deliberate, not a gap: the "best model" line and
# this terse per-fit summary are meant to stay a single confident answer
# rather than a side-by-side of every index's choice. The extra indices are
# reachable in fit_table and in $metrics for anyone who wants them.
#
# `suffix` labels which set of metrics `m` is (a three-step fit has two).
# `flag_bic` marks the BIC of a fit whose variances collapsed, where the number
# is inflated by the spike and is not comparable with a clean fit's.
.print_fit_indices <- function(m, suffix = "", flag_bic = FALSE,
                               entropy_note = "") {
  if (is.null(m)) return(invisible(NULL))
  labs <- paste0(c("Log-Likelihood", "Parameters", "AIC", "BIC", "SABIC",
                   "Rel. Entropy"), suffix)
  w    <- max(nchar(labs))
  line <- function(i, v) cat(sprintf("  %-*s : %s\n", w, labs[i], v))

  line(1, sprintf("%.2f", m$ll))
  line(2, sprintf("%d", as.integer(m$n_params)))
  line(3, sprintf("%.2f", m$aic))
  line(4, paste0(sprintf("%.2f", m$bic),
                 if (isTRUE(flag_bic))
                   " (inflated by the variance collapse; see note below)"
                 else ""))
  line(5, sprintf("%.2f", m$sabic))
  if (!is.null(m$entropy) && is.finite(m$entropy))
    line(6, paste0(sprintf("%.4f", m$entropy), entropy_note))
  invisible(NULL)
}

# How many restarts reached the reported solution, printed under the
# log-likelihood. A maximum found once is weaker evidence than the same maximum
# found repeatedly, and the difference is the main thing a user can act on: if
# it was found once, raise n_init and see whether anything better turns up.
# Silent for a single-start fit, where there is nothing to replicate.
.print_replication_note <- function(x) {
  n  <- x$metrics$n_starts
  nr <- x$metrics$n_replicated
  if (is.null(n) || is.null(nr) || !is.finite(n) || n < 2L) return(invisible(NULL))
  # `nr` goes non-finite when every restart scores NaN (R/lta.R's
  # `max(final_lls)` is NaN if even one candidate is), which is exactly the
  # case where nothing ran to convergence. `n` stays a finite count, so this
  # needs its own check rather than folding into the guard above -- without
  # it, `if (nr == 1L)` below throws "missing value where TRUE/FALSE needed".
  if (!is.finite(nr)) {
    cat(sprintf("  Best solution  : none of %d starts ran to convergence\n", n))
    return(invisible(NULL))
  }
  # Both counts where they differ. Reporting only the converged one understates
  # what was asked for - a checklist item in its own right - and reporting only
  # the requested one overstates what the replication count is out of.
  req    <- x$metrics$n_requested
  detail <- if (!is.null(req) && is.finite(req) && req != n)
    sprintf("%d of %d starts that ran to convergence (of %d requested)", nr, n, req)
  else
    sprintf("%d of %d starts", nr, n)
  if (isTRUE(x$metrics$pattern_start)) {
    cat(sprintf(paste0("  Best solution  : found by the start built from each ",
                       "covariate pattern's own fit; %d of %d random starts ",
                       "reached it\n"), nr - 1L, n - 1L))
  } else {
    cat(sprintf("  Best solution  : found by %s%s\n", detail,
                if (nr == 1L)
                  paste0(" - ", .replication_advice(req %||% n, n)) else ""))
  }
  # Silent unless another start beats the reported one once each loses its
  # single best-fitted case: a maximum held up by a few observations rather
  # than by a subgroup (Seo & Lindsay, 2010, sec. 4).
  if (isTRUE(x$metrics$kdel_disagrees))
    cat(paste0(
      "  Spike check    : another start fits the data better once its single\n",
      "                   best-fitted case is removed. The reported maximum may rest\n",
      "                   on a few observations rather than on a subgroup; see\n",
      "                   ?fit_mixture.\n"))
  invisible(NULL)
}

# Restarts fit_em() counted as failures because they ended on a degenerate
# spike. Printed on its own rather than inside the note above, which says
# nothing when fewer than two restarts converged -- and setting the others
# aside is exactly how a search gets there.
.print_set_aside_note <- function(x) {
  na <- x$metrics$n_set_aside
  if (is.null(na) || !is.finite(na) || na < 1L) return(invisible(NULL))
  cat(sprintf(paste0("  Set aside      : %d %s ended on a class with no ",
                     "spread left on tied scores, a degenerate spike, and ",
                     "%s not counted as converged\n"),
              na, if (na == 1L) "start" else "starts",
              if (na == 1L) "was" else "were"))
  invisible(NULL)
}

# Was the reported maximum found by exactly one start, out of enough starts for
# that to mean anything? Shared by the warning below and by the `Unreplicated`
# column of both comparison tables, so the three cannot drift apart.
#
# The threshold is on the *requested* count, not on the number that ran to
# convergence. On the staged searches only three restarts are carried to
# convergence, so a threshold on `n_starts` alone would go quiet on exactly the
# fits that need it: "1 of 3 survivors, out of 50 requested" is the case this
# exists for. On an unstaged search the two counts are equal.
#
# Below ten requested starts a lone replication carries no information, so the
# answer is FALSE rather than TRUE; NA when the fit carries no counts at all.
.is_unreplicated <- function(metrics) {
  nr <- metrics$n_replicated
  n  <- metrics$n_requested %||% metrics$n_starts
  if (is.null(nr) || is.null(n) || !is.finite(nr) || !is.finite(n)) return(NA)
  # Won by the three-step's pattern start (R/lta_threestep.R), which is not a
  # random draw that happened to land once; more random starts cannot help.
  if (isTRUE(metrics$pattern_start)) return(FALSE)
  nr == 1L && n >= 10L
}

# The advice depends on how many starts were actually asked for, and on how many
# of them were run out to convergence. Telling a user who ran n_init = 200 to
# "refit with n_init = 100" is worse than saying nothing.
#
# The two counts must both be consulted, because the strongest reading - that
# the search is large enough that the fault lies in the specification rather
# than in the search - is a claim about restarts that were actually run out, and
# on a staged search those are a fraction of the ones requested (see
# fit_em(): the survivors are the better of `frac` of them, subject to a floor).
# A rule on the requested count alone would tell a user whose 100 requested
# starts were refined 20 at a time that the maximum "does not replicate at this
# many starts", when it was never tested against a hundred of them. So the
# requested count decides whether the search was large enough to be worth
# discussing (matching .is_unreplicated()'s threshold), and the converged count
# decides which of the two readings is available.
#
# `n_conv` may be NULL from a caller that carries only the requested count, in
# which case the two are equal, which is what they are on an unstaged search.
.replication_advice <- function(n_req, n_conv = NULL) {
  if (is.null(n_req) || !is.finite(n_req) || n_req < 100L)
    return("refit with n_init = 100 before reporting")

  if (is.null(n_conv) || !is.finite(n_conv)) n_conv <- n_req

  if (n_conv < 100L)
    return(sprintf(paste0(
      "the maximum failed to replicate among the %d restart%s run out to ",
      "convergence, which is a thinner test than the %d requested makes it ",
      "sound - a staged search refines only the most promising of them - so ",
      "raise n_init further before reading anything into it"),
      n_conv, if (n_conv == 1L) "" else "s", n_req))

  paste0("a search this large that still does not replicate is more likely ",
         "about the specification than the search: check whether there are ",
         "more classes than the data support (more starts can still help)")
}

# The same fact as a warning, because the printed note above is invisible to
# anyone working from summary() or from the coefficients. Raised as a classed
# condition so the comparison functions can muffle it by class rather than by
# matching its text.
.check_replication <- function(fit) {
  # A collapsed variance and a growth-factor boundary both say that raising
  # n_init can make matters worse - more starts means more chances to find the
  # spike - and this warning says to raise it. They must never both fire on one
  # fit, and where they compete the collapse is the more urgent diagnosis.
  if (!is.null(fit$degenerate) || length(fit$growth$boundary))
    return(invisible(NULL))
  # A copied or empty class (R/duplicate_class.R) is the next most urgent: the
  # fit is not a K-class solution at all, replicated or not. It is checked
  # whatever the replication count, and when it fires it is the one diagnosis.
  if (.warn_duplicate(.duplicate_classes(fit))) return(invisible(NULL))
  m <- fit$metrics
  if (is.null(m) || !isTRUE(.is_unreplicated(m))) return(invisible(NULL))

  n_conv <- m$n_starts
  n_req  <- m$n_requested %||% n_conv
  count  <- if (!is.null(n_conv) && is.finite(n_conv) && n_conv != n_req)
    sprintf("1 of %d starts that ran to convergence, out of %d requested",
            n_conv, n_req)
  else
    sprintf("1 of %d starts", n_req)

  msg <- sprintf(paste0(
    "The reported solution was found by %s. EM climbs the peak it starts ",
    "nearest, so a maximum seen once may be the best of a small sample of the ",
    "likelihood surface rather than the best there is: %s."),
    count, .replication_advice(n_req, n_conv))

  warning(structure(class = c("mixtureEM_replication", "warning", "condition"),
                    list(message = msg, call = NULL)))
  invisible(NULL)
}

# Non-convergence, worded once and shared, so the models with their own EM
# driver say the same thing as the ones that go through fit_mixture(). The
# escalation is a doubling rather than a round number: the iteration budget is
# the thing being explored, and it is explored on a multiplicative scale.
#
# `max_iter = 0` asks for no iterations at all (scoring a donor's estimates,
# `refine_from`), so not converging is the request, not a problem; and the
# doubling advice would have read "refit with `max_iter = 0`".
.warn_non_convergence <- function(max_iter) {
  if (max_iter < 1) return(invisible(NULL))
  warning(sprintf(
    paste0("EM did not converge within max_iter = %d iterations. The ",
           "estimates are wherever the algorithm had reached, which need ",
           "not be a maximum. Refit with `max_iter = %d`, doubling again if ",
           "that is still not enough; if doubling does not help, the model is ",
           "probably weakly identified at this number of classes."),
    max_iter, 2L * max_iter), call. = FALSE)
  invisible(NULL)
}

# Normalise `slopes`: "pooled" and "class_specific" keep their existing
# all-or-nothing meaning, while a character vector of covariate *term* names
# (or a one-sided formula naming them, e.g. ~ loc1 + loc2) selects a subset to
# get a slope per class, the rest staying pooled. Shared by fit_mixture() and
# add_outcome() in place of match.arg(), which cannot express the third form.
.validate_slopes <- function(slopes) {
  if (inherits(slopes, "formula")) {
    if (length(slopes) != 2L)
      stop("`slopes` must be a one-sided formula (e.g. ~ age + sex) when ",
           "naming covariates that way.", call. = FALSE)
    return(list(mode = "moderated", terms = all.vars(slopes)))
  }
  if (is.character(slopes) && length(slopes) == 1L &&
      slopes %in% c("pooled", "class_specific"))
    return(list(mode = slopes, terms = NULL))
  if (is.character(slopes) && length(slopes) >= 1L)
    return(list(mode = "moderated", terms = slopes))
  stop('`slopes` must be "pooled", "class_specific", a character vector of ',
       "covariate names, or a one-sided formula naming them.", call. = FALSE)
}

# Translate a distal-outcome specification into the structural engine string
# and the Y matrix the fitting engine consumes. Column 1 of Y is always the
# outcome; covariates follow. Shared by fit_mixture() and add_outcome() so the
# two paths cannot drift apart.
.build_outcome_spec <- function(outcome, outcome_covariates, outcome_type,
                                slopes, cov_expr) {
  # One distal outcome per call. A multi-column `outcome` otherwise reaches the
  # coercions below as a list and dies there with a message about doubles or
  # xtfrm, which says nothing about what the caller did wrong. A single column
  # arriving as a one-column data frame or matrix is unambiguous, so it is
  # unwrapped rather than rejected.
  if (!is.null(dim(outcome))) {
    if (ncol(outcome) > 1L)
      stop(sprintf(paste("`outcome` must be a single distal outcome, but %d",
                         "columns were supplied (%s). Fit them one at a time:",
                         "the three-step estimates are identical either way,",
                         "because each outcome is regressed on the same frozen",
                         "measurement model and the outcomes do not enter each",
                         "other's structural equation."),
                   ncol(outcome),
                   paste(utils::head(colnames(outcome) %||%
                                       seq_len(ncol(outcome)), 4L),
                         collapse = ", ")),
           call. = FALSE)
    out_label <- .outcome_label(outcome)
    outcome   <- if (is.data.frame(outcome)) outcome[[1L]] else outcome[, 1L]
  } else {
    out_label <- .outcome_label(outcome)
  }

  otype <- .resolve_outcome_type(outcome, outcome_type)
  if (outcome_type == "auto")
    message(sprintf("Outcome treated as %s (set `outcome_type` to override).",
                    otype))

  has_cov <- !is.null(outcome_covariates)
  sv      <- .validate_slopes(slopes)

  if (sv$mode == "moderated" && otype != "continuous")
    stop('A character `slopes` naming covariates (or a formula) is only ',
         "supported for a continuous outcome; use \"pooled\" or ",
         '"class_specific" for a categorical outcome.', call. = FALSE)

  # "moderated" reuses the pooled engine, generalised to accept a subset of
  # covariates as class-specific -- see distal_continuous_pooled_model()'s
  # `moderated` argument. A continuous "class_specific" is the same model with
  # every covariate named, and goes there too: fitted as K separate
  # regressions it gives the same estimates, but standard errors that price
  # the fit as ordinary least squares and so understate the BCH ones, and no
  # covariance between classes to contrast them with.
  engine  <- if (otype == "continuous") {
    if (!has_cov) "continuous_outcome" else "continuous_outcome_adjusted"
  } else {
    if (!has_cov)                  "categorical_outcome"
    else if (sv$mode == "pooled")  "categorical_outcome_adjusted"
    else                           "categorical_outcome_moderated"
  }

  # The outcome is coerced to a plain numeric column (categorical outcomes to
  # 1-indexed integer codes) so it is never dummy-coded as though it were a
  # covariate.
  if (otype == "categorical") {
    out_col <- as.integer(as.factor(outcome))
  } else {
    out_col <- suppressWarnings(as.numeric(outcome))
    if (anyNA(out_col) && !anyNA(outcome))
      stop("A continuous `outcome` must be numeric.", call. = FALSE)
  }
  out_mat <- matrix(out_col, ncol = 1L, dimnames = list(NULL, out_label))

  Y <- if (has_cov) .cbind_covariates(out_mat, prepare_covariates(
    .as_named_covariates(outcome_covariates, cov_expr, "covariate")))
  else out_mat

  # Resolve the named terms to covariate-column indices. A factor expands into
  # several dummy columns under the same term, which substring matching would
  # miss; .covariate_terms() already knows the grouping prepare_covariates()
  # set.
  moderated <- integer(0)
  if (sv$mode == "moderated") {
    cov_terms  <- if (has_cov) .covariate_terms(Y)[-1L] else character(0L)
    unresolved <- setdiff(sv$terms, cov_terms)
    if (length(unresolved)) {
      avail <- if (length(cov_terms)) paste(unique(cov_terms), collapse = ", ")
               else "(none)"
      stop(sprintf(
        "`slopes` names %s not found among the outcome covariates: %s. Available terms: %s.",
        if (length(unresolved) > 1L) "terms" else "a term",
        paste(unresolved, collapse = ", "), avail), call. = FALSE)
    }
    moderated <- which(cov_terms %in% sv$terms)
  } else if (sv$mode == "class_specific" && otype == "continuous" && has_cov) {
    moderated <- seq_len(ncol(Y) - 1L)
  }

  list(engine = engine, Y = Y, otype = otype, moderated = moderated)
}
