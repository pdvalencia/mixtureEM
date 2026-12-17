# ==============================================================================
# add_covariates() / add_outcome(): stepwise analyses on a fitted model
#
# Both verbs take a fitted mixture_model and run only steps 2-3 of the
# three-step approach on its stored step-1 solution. The measurement model is
# never re-estimated, so the classes the user inspected are exactly the classes
# the structural model describes.
# ==============================================================================

# Common validation for both verbs. Returns the fit with any previous
# structural model cleared and measurement-only posteriors restored.
.check_stepwise_fit <- function(fit, verb) {
  if (inherits(fit, "lta_model"))
    stop("`", verb, "()` does not support LTA models. Supply covariates ",
         "through `fit_lta()`'s `predictors_initial` / `predictors_transition` ",
         "arguments instead.", call. = FALSE)
  if (!inherits(fit, "mixture_model"))
    stop("`fit` must be a fitted model returned by fit_mixture() (or ",
         "fit_rmlca(), fit_lcga(), fit_gmm()).", call. = FALSE)
  # A previous step 3's groups for its tables; each verb sets its own.
  fit$step3_cn_groups <- NULL
  # A step 1 in Vermunt & Magidson's (2021) form for direct effects on the
  # items: the classes regressed on the covariates with those effects
  # (R/dif_step3.R). Its class regression stays part of step 1.
  if (identical(verb, "add_covariates") && .step1_classreg(fit))
    return(.as_classreg_step1(fit))
  if (!is.null(fit$sm) && fit$n_steps == 1L)
    stop("This model was fit in one step, so its classes already condition ",
         "on the structural model and cannot be reused as a step-1 solution. ",
         "Fit the unconditional model first (fit_mixture() without ",
         "`predictors` or `outcome`), then call `", verb, "()` on it.",
         call. = FALSE)
  if (!is.null(fit$group_effects) &&
      fit$group_effects %in% c("both", "prevalence")) {
    # A group fit whose step 1 regresses the classes on the group
    # (R/group_step3.R): step 3 adds the new predictors, or the outcome,
    # beside the group.
    if (!is.null(fit$step1_sm) && .group_predicts_class(fit)) {
      fit$sm <- NULL
      e_res <- .step1_e(fit, fit$data)
      fit$log_resp    <- e_res$log_resp
      fit$lower_bound <- e_res$log_prob_norm
      return(fit)
    }
    stop("This model already uses `group` as a class-membership predictor ",
         "(group_effects = \"", fit$group_effects, "\")",
         ", in a form ", verb, "() cannot extend. Refit it with this version ",
         "of fit_mixture().", call. = FALSE)
  }

  if (!is.null(fit$sm)) {
    message("Replacing the existing structural model; the step-1 measurement ",
            "model is reused unchanged.")
    # The ML correction overwrites $log_resp / $lower_bound with joint
    # posteriors (see the end of fit_ml), so a conditional fit must have its
    # measurement-only posteriors restored before the new structural model is
    # estimated. One E-step on the frozen parameters recovers them exactly.
    fit$sm <- NULL
    e_res <- e_step(fit, fit$data, NULL)
    fit$log_resp    <- e_res$log_resp
    fit$lower_bound <- e_res$log_prob_norm
  }

  # For an unconditional fit these equal $metrics; for a formerly conditional
  # fit they are recomputed from the just-restored measurement-only posteriors.
  if (is.null(fit$step1_metrics))
    fit$step1_metrics <- .step1_metrics(fit)

  fit
}

# Align user-supplied structural data with the rows the model was actually
# fit on. Cases with no observed indicator are removed before estimation
# (see .empty_rows), so external variables supplied for the original data
# must be subset the same way.
.align_structural_rows <- function(Y, fit, arg_name) {
  md     <- fit$missing_data
  n_kept <- nrow(fit$data)
  n_in   <- md$n_input_rows %||% n_kept
  empty  <- md$empty_rows

  if (nrow(Y) == n_in && length(empty) > 0L) {
    terms_attr  <- attr(Y, "covariate_terms")
    levels_attr <- attr(Y, "covariate_levels")
    Y <- Y[-empty, , drop = FALSE]
    attr(Y, "covariate_terms")  <- terms_attr
    attr(Y, "covariate_levels") <- levels_attr
    message(sprintf(
      paste0("%d case(s) had been removed at fitting time for having no ",
             "observed indicator; the matching rows of `%s` were dropped."),
      length(empty), arg_name))
  } else if (nrow(Y) != n_kept) {
    stop(sprintf(
      paste0("`%s` has %d rows, but the model was fit to %d cases",
             "%s. Supply one row per case of the original data."),
      arg_name, nrow(Y), n_kept,
      if (length(empty) > 0L)
        sprintf(" (%d supplied originally, %d removed for having no observed indicator)",
                n_in, length(empty))
      else ""), call. = FALSE)
  }

  Y
}

# Resolve a one-sided formula or a character vector of column names against a
# `data` argument, returning the named columns as a data frame. This is the only
# thing the `data =` form adds: both verbs rejoin their existing path the moment
# it returns, so nothing downstream knows which form the user typed.
.columns_from_data <- function(spec, data, arg_name) {
  if (!is.data.frame(data)) {
    coerced <- try(as.data.frame(data, stringsAsFactors = FALSE),
                   silent = TRUE)
    if (inherits(coerced, "try-error"))
      stop("`data` must be a data frame, or something coercible to one.",
           call. = FALSE)
    data <- coerced
  }

  if (is.character(spec)) {
    absent <- setdiff(spec, names(data))
    if (length(absent))
      stop(sprintf("`%s` names %s not found in `data`: %s.", arg_name,
                   if (length(absent) > 1L) "columns" else "a column",
                   paste(absent, collapse = ", ")), call. = FALSE)
    return(data[, spec, drop = FALSE])
  }

  if (!inherits(spec, "formula") || length(spec) != 2L)
    stop(sprintf(paste0("When `data` is supplied, `%s` must be a one-sided ",
                        "formula (~ x + y) or a character vector of column ",
                        "names."), arg_name), call. = FALSE)

  absent <- setdiff(all.vars(spec), names(data))
  if (length(absent))
    stop(sprintf("`%s` names %s not found in `data`: %s.", arg_name,
                 if (length(absent) > 1L) "columns" else "a column",
                 paste(absent, collapse = ", ")), call. = FALSE)

  # na.action = na.pass: a case missing a structural variable is kept (it is
  # completed at step 3, see the details of add_covariates()), and dropping
  # rows here would break the one-row-per-case alignment that
  # .align_structural_rows() goes on to check.
  mf <- stats::model.frame(spec, data = data, na.action = stats::na.pass)
  attr(mf, "terms") <- NULL
  mf
}

# Whether a one-sided formula names an interaction (order > 1), the one shape
# `.columns_from_data()`'s model.frame() cannot expand: it returns the
# variables referenced, not the columns a model actually needs, so `a:b` or
# `a*b` silently fits as `a + b` under that path. A plain main-effects formula
# is routed to `.columns_from_data()` unchanged rather than through
# `.covariate_matrix_from_formula()` below, because the two disagree on a
# dummy's column name (`sexo.M` from `prepare_covariates()`'s own convention
# vs. `sexoM` from `model.matrix()`'s), and there is no reason to disturb that
# naming, or the tests and saved output that depend on it, for a formula shape
# that already worked.
.formula_has_interaction <- function(spec) any(attr(stats::terms(spec), "order") > 1L)

# Resolve a one-sided formula against `data` into a numeric design matrix, for
# a *covariate* spec specifically -- never for `outcome` itself, which needs
# the raw variable (see .columns_from_data() above) rather than one already
# dummy-coded, since a categorical outcome's own level structure is what
# .build_outcome_spec() inspects next.
#
# model.matrix() is what .columns_from_data()'s model.frame() cannot give: a
# factor's k-1 dummies and an interaction's several columns collapse to one
# term via `assign`, which is exactly the bookkeeping a hand-built
# model.matrix(~ a * b)[, -1] has no way to carry (see fit_mixture()'s
# `@param group` documentation, which is what tells a user to hand-build one
# in the first place). `na.action = na.pass` at the model.frame stage, kept
# through to model.matrix() via the terms object built from that frame, is
# what lets a case missing a structural covariate stay in the data instead of
# being dropped -- .align_structural_rows() expects one row per case.
.covariate_matrix_from_formula <- function(spec, data, arg_name) {
  absent <- setdiff(all.vars(spec), names(data))
  if (length(absent))
    stop(sprintf("`%s` names %s not found in `data`: %s.", arg_name,
                 if (length(absent) > 1L) "columns" else "a column",
                 paste(absent, collapse = ", ")), call. = FALSE)

  mf   <- stats::model.frame(spec, data = data, na.action = stats::na.pass)
  tt   <- stats::terms(mf)
  mm   <- stats::model.matrix(tt, data = mf)
  asg  <- attr(mm, "assign")
  keep <- asg != 0L                       # drop the intercept column
  out  <- mm[, keep, drop = FALSE]
  attr(out, "covariate_terms") <- attr(tt, "term.labels")[asg[keep]]
  out
}

# Guard the case of a formula with no `data` to resolve it against, which is the
# likeliest way to mistype the new form.
.check_data_form <- function(spec, data, arg_name) {
  if (is.null(data) && inherits(spec, "formula"))
    stop(sprintf("`%s` is a formula, so `data` must be supplied as well.",
                 arg_name), call. = FALSE)
  invisible(NULL)
}

# `n_steps` on add_covariates()/add_outcome(): 3 is the bias-adjusted three-step,
# 2 the two-step of Bakk and Kuha (2018). `correction` is a property of the
# third step only, so naming one under `n_steps = 2` is refused rather than
# ignored.
.check_steps <- function(steps, corr_set) {
  if (length(steps) > 1L) steps <- steps[1L]
  if (!steps %in% c(2, 3))
    stop("`n_steps` must be 3 (bias-adjusted three-step) or 2 (two-step).",
         call. = FALSE)
  if (steps == 2 && corr_set)
    stop("`correction` applies to the three-step only; a two-step fit has no ",
         "classification step to correct. Drop `correction` or set ",
         "`n_steps = 3`.", call. = FALSE)
  as.integer(steps)
}

# Shared execution: attach the structural model and run steps 2-3 only.
.add_structural <- function(fit, Y_use, engine, correction, se, max_iter,
                            assignment = "proportional",
                            moderated = integer(0), steps = 3L,
                            variances = "equal",
                            missing_predictors = "mean",
                            covariate_target = NULL,
                            step3_weights = NULL) {
  fit$sm         <- build_emission(engine, n_components = fit$n_components,
                                   moderated = moderated, variances = variances,
                                   covariate_target = covariate_target)
  # The structural model is built here rather than in fit_mixture_internal(), so
  # it has to be handed the fit's prior strengths on the way past; without this
  # `bayes_constants` would apply on the one-call three-step path and silently
  # lapse on this one.
  fit$sm         <- .attach_bayes_constants(
    fit$sm, .resolve_bayes_constants(fit$bayes_constants))
  fit            <- .mirror_design_onto_sm(fit)
  fit$n_steps    <- steps
  fit$correction <- if (steps == 2L) "none" else correction
  # Kept on the fit so a saved object still says which assignment rule produced
  # the correction it reports.
  fit$assignment <- assignment
  # The missing-predictor rule, read by the step 3 (R/fiml_predictors.R).
  fit$missing_predictors <- missing_predictors
  # The structural data, as fit_mixture() keeps it on a one-call fit.
  fit$Y          <- Y_use
  # Cases the structural model leaves out for a missing predictor or outcome
  # covariate; NULL keeps all.
  fit$struct_keep <- do.call(.predictor_keep, c(
    list(Y_use, missing_predictors,
         cols = .structural_covariate_cols(engine, Y_use) %||% integer(0)),
    .structural_keep_words(engine)))
  # Weights of step 3 alone (inverse propensity weights, R/causal_class.R):
  # fit_ml() multiplies them into the step-3 contributions, never into the
  # classification table.
  fit$step3_weights <- step3_weights

  fit <- .apply_structural_steps(fit, X = fit$data, Y = Y_use, n_steps = steps,
                                 correction = correction, max_iter = max_iter,
                                 se = se, assignment = assignment)
  # order_by_size = FALSE: re-sorting here could relabel classes relative to
  # the unconditional fit the user has already inspected and reported.
  fit <- .finalize_model_state(fit, X = fit$data, Y = Y_use, order_by_size = FALSE)
  .attach_step3_counts(fit, engine, Y_use, missing_predictors)
}

#' Examine Predictors of Class Membership on a Fitted Model
#'
#' @description
#' Asks which variables predict membership in the classes of a model you have
#' already chosen, by a multinomial logistic regression of the classes on the
#' predictors. The classes are taken exactly as fitted, so adding predictors
#' cannot change them; the estimates are corrected for the fact that class
#' membership is never known for certain (Vermunt, 2010).
#'
#' @param fit A fitted model without predictors: from [fit_mixture()] (or
#'   [fit_rmlca()], [fit_lcga()], [fit_gmm()]), or a model with classes above
#'   a chain of statuses: the profiles of a [fit_higher_order()] fit, or the
#'   types of change of a mixture [fit_lta()] (`n_classes >= 2` or
#'   `mover_stayer = TRUE`). The predictors then predict the profile (or the
#'   type of change), and the whole fitted model is held fixed.
#' @param predictors Covariates that predict class membership: a data frame,
#'   matrix, single vector or factor, with one row per case of the data the
#'   model was fitted to, or a formula with `data`. Factors are dummy-coded
#'   with the first level as reference.
#' @param correction How the third step corrects for classification error:
#'   `"ML"` (default; Vermunt, 2010), `"BCH"`, or `"none"`. Three-step only.
#' @param n_steps `3` (default) classifies the cases and corrects for the
#'   error; `2` (Bakk & Kuha, 2018) instead holds the measurement model fixed
#'   and estimates the class regression on the full likelihood. See "Two
#'   steps or three" below.
#' @param se How the standard errors are computed: `"corrected"` (default)
#'   also counts the uncertainty in the measurement model; `"robust"` is the
#'   sandwich alone; `"hessian"` the inverse observed information. See
#'   "Standard errors" below.
#' @param assignment How each case is placed in a class before the
#'   correction: `"proportional"` (default) spreads it over the classes by its
#'   posterior probabilities; `"modal"` puts it wholly in its most likely
#'   class. Proportional was at least as accurate in all 54 conditions Bakk,
#'   Tekle and Vermunt (2013) simulated, and clearly better when the classes
#'   are poorly separated; use `"modal"` to reproduce an analysis that
#'   assigned that way. Three-step only.
#' @param max_iter Maximum iterations for the structural estimation.
#' @param data Optional data frame to take the predictors from: `predictors`
#'   may then be a one-sided formula (`~ age + sex`, or `~ age * sex` for an
#'   interaction) or a vector of column names. A formula keeps a factor's
#'   dummies, or an interaction's columns, together as one term for the
#'   omnibus test in [analytical_wald_test()].
#' @param missing_predictors What to do with a case missing a predictor:
#'   `"listwise"` (default) leaves it out of the class regression, and
#'   `print()` says how many (see [missing_data]); `"mean"` completes the
#'   value; `"fiml"` keeps the case by full-information maximum likelihood
#'   (two-step, or three-step with `correction = "ML"` or `"none"`). See
#'   "Missing predictors" below.
#' @param target_class One class number of `fit`: the predictors then explain
#'   membership in that class against all the others together, and leave the
#'   other classes' sizes relative to each other alone. See "One class against
#'   the rest" below.
#' @param confounders The variables that decide who gets a treatment and also
#'   push people into a class. Giving them turns `predictors` into one
#'   observed treatment and the analysis into its average causal effect on
#'   the class shares. See "A treatment's effect on the classes" below.
#' @param ... Currently unused.
#' @param steps Old name of `n_steps`; still accepted.
#'
#' @section Two steps or three:
#' Both keep the classes the items define. The three-step classifies the
#' cases and corrects for the classification error. The two-step (`n_steps =
#' 2`, Bakk & Kuha, 2018) holds `fit`'s measurement model fixed and estimates
#' the class-membership regression by maximising the full likelihood, every
#' case's class probabilities recomputed under the joint model at each
#' iteration: no classification step, no correction, and `correction` is an
#' error. `fit` is exactly the step-1 estimate the two-step starts from. See
#' `n_steps` in [fit_mixture()] for what the two-step is and is not. Its
#' standard errors carry the step-1 uncertainty (Bakk & Kuha, 2018, eq. 5).
#'
#' @section Standard errors:
#' `se = "corrected"` (the default) is the Bakk, Oberski and Vermunt (2014)
#' estimator, which propagates the uncertainty in the step-1 estimates as
#' well as the step-3 sampling variability. `se = "robust"` reports only the
#' latter; use it when the assigned classes are to be treated as given. What
#' each is under the three-step and under the two-step is in [covariate_se].
#' On a fit with a survey design, `"hessian"` is replaced by `"robust"` with
#' a message.
#'
#' @section One class against the rest:
#' With `target_class`, the `predictors` move the odds of membership in that
#' class against all the other classes taken together ("class k vs the rest",
#' Collins & Lanza, 2010, sec. 6.12): the multinomial regression with every
#' other class's slopes fixed at zero against a reference class that is not
#' the target. The class is the one `fit` prints as class `target_class`, so
#' identify it by its item profile first. Three-step only (`n_steps = 3`), and
#' not on a multiple-group fit. See "One class against the rest" in
#' [fit_mixture()].
#'
#' @section A treatment's effect on the classes:
#' With `confounders` (a one-sided formula with `data`, a data frame, a
#' matrix or a vector; one row per case, no missing values), `predictors` is
#' one observed treatment of 2 to 10 groups (a numeric 0/1/2 is read as
#' groups), and the question changes from "do the treated tend to be in other
#' classes?" to "how would the class shares differ had everyone received this
#' treatment rather than the reference one?", its average causal effect
#' (Clouth, Pauws, Mols & Vermunt, 2022).
#'
#' Each case is weighted by one over its propensity, its probability of the
#' treatment it got given the confounders, from a (multinomial) logit of the
#' treatment on the confounders. The weights, rescaled to mean 1, multiply
#' the ML step 3's contributions only, never the classification table, which
#' stays step 1's. Standard errors treat the weights as known (the propensity
#' model's own uncertainty is left out, so they run slightly narrow).
#' Three-step ML only, on a model from [fit_mixture()] without sampling
#' weights or `target_class`.
#'
#' On a multiple-group fit whose classes differ in size by group
#' (`group_effects = "both"` or `"prevalence"`), the group stays in step 3 and
#' each group gets its own classification table. When the treatment is the
#' group itself, nothing more is needed. Any other treatment is regressed on
#' the confounders and the group, and the classes on the treatment, the group
#' and their product, so the treatment's effect may differ by group. The
#' effect printed is then each level's class shares averaged over the groups'
#' mix in the data (standardisation), and every treatment level must occur in
#' every group. When the treatment also changes how people answer some items,
#' see "When a predictor also acts on the items".
#'
#' @section When a predictor also acts on the items:
#' A covariate can change how people answer an item beyond what their class
#' implies (differential item functioning; `predictors_items` in
#' [fit_mixture()]). Then how often a member of one class is assigned to
#' another depends on that covariate too, and the correction needs one
#' classification table per value of it. Vermunt and Magidson (2021) give the
#' three steps: step 1 includes the covariate's direct effects on the items
#' **and** its effect on the classes, step 2 assigns from that model's
#' posteriors, and step 3 regresses the classes on the covariate with one table
#' per value. In code, step 1 is
#' `fit_mixture(..., predictors = ~ z, predictors_items = list(item3 = ~ z))`,
#' whose `predictors` name only covariates with direct effects, and step 3 is
#' `add_covariates(fit, ~ z + ...)`, which detects the case and builds the
#' tables by itself. Clouth, Pauws and Vermunt (2023) apply it to a treatment
#' (`confounders`), and the printout then says that each treatment group had
#' its own table.
#'
#' Both halves are needed. Where the covariate acts on the items in step 1 but
#' does not predict the classes there, its direct effects take up part of its
#' effect on the classes and step 3's estimate is biased whatever table it
#' uses: `add_covariates()` warns, and refuses with `confounders`. In
#' simulations under Clouth et al.'s design with 200,000 cases, the two halves
#' together recovered the treatment's effect on the class shares within .01,
#' while every other combination missed by .03 to .40. Such a step 1 is
#' available with the ML three-step only (`n_steps = 3`, `correction = "ML"`),
#' without `missing_predictors = "fiml"` or `target_class`; under `se =
#' "corrected"` the step-1 uncertainty includes its class regression.
#'
#' @section Missing predictors:
#' Under `"listwise"` a case missing a predictor is still part of step 1 and
#' of the classification-error table the correction inverts, because its
#' indicators are observed and tell us as much about that table as anyone
#' else's do; it is only left out of the regression of class on the
#' predictors, the one step that needs its predictor values. Its class
#' probabilities stay those of the measurement model.
#'
#' Listwise deletion is the default because it does not bias the regression
#' when whether a predictor is missing depends on the predictor itself, a
#' common pattern (income left blank more often by high earners), whereas
#' completing the value with the mean does: it shrinks the slopes toward
#' zero, and the shrinkage does not go away as the sample grows. When
#' missingness is unrelated to anything (missing completely at random) both
#' rules are unbiased and the mean fill, which keeps every case, can be
#' somewhat more precise. When missingness depends on the class itself
#' neither rule is unbiased. Little (1992) sets out why deleting incomplete
#' cases is unbiased in a regression whose missingness depends only on the
#' predictors.
#'
#' `"fiml"` keeps every case and gives the predictors a model of their own,
#' the same in every class. A case missing a predictor contributes the
#' average of its class term over the values that predictor could take given
#' the predictors the case does have, and the class regression is estimated
#' together with the predictors' model (Little, 1992; Ibrahim, 1990). That
#' model has two parts. A factor or 0/1 predictor with missing values is
#' categorical: each combination of the levels of all such predictors gets a
#' probability, a multinomial logit on the other predictors, and a case
#' missing one of them is summed over the levels it could have. Every other
#' predictor is numeric: one multivariate normal distribution, and a case
#' missing one is averaged by Gauss-Hermite quadrature (20 nodes for one
#' missing predictor, 10 per predictor for two, 7 for three; more than three
#' in one case is refused). A factor observed in every case stays with the
#' numeric block, where it is only conditioned on. At most 24 combinations
#' of the categorical predictors are modelled, and each must occur among the
#' cases that observe them all. With no predictor missing, the predictors'
#' model drops out and the estimates are the listwise ones exactly.
#'
#' Use it when whether a predictor is missing depends on something the model
#' sees: an indicator, or the class itself. There, listwise deletion biases
#' the class-size intercepts, and the bias grows with the share missing
#' (Depaoli, Jia & Visser, 2025, in the same three-step setting). In our own
#' simulations (two classes, 15-55% of one predictor missing) FIML's
#' estimates stayed within a few hundredths of the truth with confidence
#' intervals near their nominal coverage, while listwise's intercept was off
#' by up to 1.3 at 55% missing. Do not use it when missingness depends on the
#' missing predictor's own value (income left blank by high earners): that is
#' the case listwise handles correctly and FIML does not. The normal model is
#' an assumption too; a strongly skewed predictor that is itself missing is
#' fitted as though it were normal (one always observed is only conditioned
#' on). The predictors' estimated means and covariance are in
#' `fit$sm$parameters$predictor_model`, the categorical block's logits in its
#' `categorical` element. The step-3 log-likelihood then
#' includes the predictors' own density, so it is not comparable with a
#' listwise fit's.
#'
#' @section Why add predictors after the classes are chosen:
#' **Why not refit with `predictors` in [fit_mixture()] instead.** Jiang,
#' Elliott, Sammel and Wang (2016) name the failure mode of that one-step
#' alternative: when a covariate participates in forming the classes, the
#' joint models "tend to have a high chance of artificially creating
#' spurious mixture components to enhance predictive accuracy for the sample
#' that is used to derive the model," and the apparent gain does not survive
#' an independent validation sample. Their simulation also found the
#' deviance-based criteria (AIC, BIC) more reliable for choosing the number of
#' classes than predictive ones, which over-selected components in pursuit of
#' fit. `add_covariates()`'s two-stage design -- fit the measurement model
#' first, decide on classes, only then look at what predicts them -- keeps
#' that choice from being made by a covariate that happens to correlate with
#' the outcome.
#'
#' **Why the classes are counted before any covariate is added.** Arch and
#' Nylund-Gibson (2026) went looking for conditions under which counting
#' classes without covariates goes wrong when items behave differently across
#' covariate values (differential item functioning) that the model does not
#' include, and largely did not find them. It was enumeration *with* the
#' covariates in the model, but without their direct effects on the items,
#' that over-extracted classes, most of all when those effects were strong and
#' the sample was large. That is the order this function assumes: the number
#' of classes is settled on the unconditional fit you pass in. One caveat
#' travels with the result: even the study's "realistic" separation condition
#' had an entropy of about .84, so how well the advice holds for poorly
#' separated classes is untested there.
#'

#' @return A `mixture_model` with the class-membership regression attached.
#'   Use [summary()] for odds ratios and omnibus tests; [coef()],
#'   [confint()], and [wald_omnibus_test()] also apply. With `confounders`,
#'   `$treatment_effect` holds the effect: `$proportions`, each class's share
#'   had everyone had each treatment level; `$ate`, their differences from
#'   the reference level with delta-method standard errors; and the
#'   diagnostics it must be read with: `$overlap`, the range of each level's
#'   propensity within each treatment group (a group that can hardly receive
#'   a level makes the effect an extrapolation), `$balance`, each
#'   confounder's standardized difference between the treatment groups
#'   before and after weighting, and `$weights` with `$weight_summary`.
#'
#' @references
#' Arch, D. A. N., & Nylund-Gibson, K. (2026). Unmodeled DIF in latent class
#' analysis: Consequences for class enumeration. \emph{Methods in Psychology},
#' \emph{14}, 100243. \doi{10.1016/j.metip.2026.100243}
#'
#' Clouth, F. J., Pauws, S., Mols, F., & Vermunt, J. K. (2022). A new
#' three-step method for using inverse propensity weighting with latent class
#' analysis. \emph{Advances in Data Analysis and Classification}, \emph{16},
#' 351–371. \doi{10.1007/s11634-021-00456-5}
#'
#' Clouth, F. J., Pauws, S., & Vermunt, J. K. (2023). Three-step latent class
#' analysis with inverse propensity weighting in the presence of differential
#' item functioning. \emph{Structural Equation Modeling}, \emph{30}(5),
#' 737–748. \doi{10.1080/10705511.2022.2161384}
#'
#' Vermunt, J. K., & Magidson, J. (2021). How to perform three-step latent
#' class analysis in the presence of measurement non-invariance or differential
#' item functioning. \emph{Structural Equation Modeling}, \emph{28}(3),
#' 356–364. \doi{10.1080/10705511.2020.1818084}
#'
#' Vermunt, J. K. (2010). Latent class modeling with covariates: Two improved
#' three-step approaches. \emph{Political Analysis}, \emph{18}(4), 450–469.
#' \doi{10.1093/pan/mpq025}
#'
#' Bakk, Z., Oberski, D. L., & Vermunt, J. K. (2014). Relating latent class
#' assignments to external variables: Standard errors for correct inference.
#' \emph{Political Analysis}, \emph{22}(4), 520–540. \doi{10.1093/pan/mpu003}
#'
#' Bolck, A., Croon, M., & Hagenaars, J. (2004). Estimating latent structure
#' models with categorical variables: One-step versus three-step estimators.
#' \emph{Political Analysis}, \emph{12}(1), 3–27. \doi{10.1093/pan/mph001}
#'
#' Bakk, Z., Tekle, F. B., & Vermunt, J. K. (2013). Estimating the association
#' between latent class membership and external variables using bias-adjusted
#' three-step approaches. \emph{Sociological Methodology}, \emph{43}(1),
#' 272–311. \doi{10.1177/0081175012470644}
#'
#' Bakk, Z., & Kuha, J. (2018). Two-step estimation of models between latent
#' classes and external variables. \emph{Psychometrika}, \emph{83}(4),
#' 871–892. \doi{10.1007/s11336-017-9592-7}
#'
#' Jiang, Y., Elliott, M. R., Sammel, M. D., & Wang, N. (2016). Joint modeling
#' of cross-sectional health outcomes and longitudinal predictors via mixtures
#' of latent classes. \emph{Statistics and Its Interface}, \emph{9}, 183–201.
#'
#' Depaoli, S., Jia, F., & Visser, M. (2025). Addressing missing data in
#' latent class analysis when using a three-step estimation approach.
#' \emph{Structural Equation Modeling}, \emph{32}(2), 287–303.
#'
#' Ibrahim, J. G. (1990). Incomplete data in generalized linear models.
#' \emph{Journal of the American Statistical Association}, \emph{85}(411),
#' 765–769. \doi{10.1080/01621459.1990.10474938}
#'
#' Little, R. J. A. (1992). Regression with missing X's: A review.
#' \emph{Journal of the American Statistical Association}, \emph{87}(420),
#' 1227–1237. \doi{10.1080/01621459.1992.10476282}
#'
#' Sterba, S. K. (2014). Handling missing covariates in conditional mixture
#' models under missing at random assumptions. \emph{Multivariate Behavioral
#' Research}, \emph{49}(6), 614–632. \doi{10.1080/00273171.2014.950719}
#'
#' @seealso [add_outcome()] for distal outcomes; [fit_mixture()] to fit the
#'   unconditional model.
#'
#' @examples
#' set.seed(1)
#' items <- matrix(rbinom(300, 1, 0.5), nrow = 100)
#' age   <- rnorm(100)
#' fit   <- fit_mixture(items, n_classes = 2, measurement = "binary")
#' fit_cov <- add_covariates(fit, age)
#' summary(fit_cov)
#'
#' # The same covariate named in a formula against its data frame
#' df <- data.frame(age = age, sex = rbinom(100, 1, 0.5))
#' fit_cov2 <- add_covariates(fit, ~ age + sex, data = df)
#'
#' @export
add_covariates <- function(fit, predictors,
                           correction = c("ML", "BCH", "none"),
                           n_steps = c(3, 2),
                           se = c("corrected", "robust", "hessian"),
                           assignment = c("proportional", "modal"),
                           max_iter = 1000, data = NULL,
                           missing_predictors = c("listwise", "mean", "fiml"),
                           target_class = NULL, confounders = NULL, ...,
                           steps = NULL) {
  corr_set        <- !missing(correction)
  correction      <- match.arg(correction)
  steps           <- .check_steps(.arg_alias(n_steps, steps, !missing(n_steps),
                                             "n_steps", "steps"), corr_set)
  se              <- match.arg(se)
  se              <- .route_design_se(se, .fit_has_design(fit))
  assignment      <- match.arg(assignment)
  mp_set          <- !missing(missing_predictors)
  missing_predictors <- match.arg(missing_predictors)
  predictors_expr <- substitute(predictors)

  if (missing(predictors) || is.null(predictors))
    stop("`predictors` is required: the covariates that predict class ",
         "membership.", call. = FALSE)

  .check_data_form(predictors, data, "predictors")

  # A mixture latent transition model (or a higher-order model): the classes
  # above the chain stand in for a cross-sectional model's classes, as in
  # add_outcome() (R/lta_stepwise.R).
  if (inherits(fit, "lta_model")) {
    if ((fit$n_classes %||% 1L) < 2L)
      stop("`add_covariates()` on a latent transition model predicts the type ",
           "of change, which needs a mixture: `n_classes >= 2` or ",
           "`mover_stayer = TRUE`. For predictors of the statuses use ",
           "`fit_lta()`'s `predictors_initial` / `predictors_transition`.",
           call. = FALSE)
    fit <- .lta_stepwise_proxy(fit, "chain", "add_covariates")
    fit$unit_label <- if (inherits(fit$lta, "higher_order")) "Profile" else "Class"
  }
  fit <- .check_stepwise_fit(fit, "add_covariates")

  # A treatment's effect on class membership, adjusted for confounders by
  # inverse propensity weights (R/causal_class.R).
  causal_tr <- NULL
  causal_gd <- NULL
  if (!is.null(confounders)) {
    .check_class_causal_args(fit, steps, correction, corr_set, target_class,
                             mp_set)
    causal_tr <- .class_causal_treatment(predictors, data, fit,
                                         predictors_expr)
    causal_C  <- .causal_confounders(confounders, data, fit)
    # A multiple-group fit keeps its group in step 3 (R/group_step3.R); unless
    # the treatment is the group, the group joins the propensity model too.
    causal_gd <- if (!is.null(fit$step1_sm) && .group_predicts_class(fit))
      .class_causal_group_design(causal_tr$z, causal_tr$name, fit$step1_Y)
    causal_ps <- .class_causal_propensities(
      causal_tr$z, if (isFALSE(causal_gd$same))
        cbind(causal_C, as.matrix(fit$step1_Y)) else causal_C)
    predictors <- stats::setNames(data.frame(causal_tr$z),
                                  causal_tr$name)
    predictors_expr <- NULL
    data <- NULL
  }

  # A binomial (target vs the rest) class regression (R/covariate.R). The
  # class number is `fit`'s own, so there is nothing to anchor.
  tc <- NULL
  if (!is.null(target_class)) {
    if (steps == 2L)
      stop("`target_class` is available with the three-step (`n_steps = 3`) ",
           "only so far.", call. = FALSE)
    tc <- .target_class_setup(target_class, fit$n_components, predictors,
                              fit$group_effects, NULL, NULL, FALSE, 3L,
                              NULL, FALSE)
  }

  if (!corr_set && steps == 3L)
    message(sprintf("Using '%s' bias correction (set `correction` to override).",
                    correction))

  if (!is.null(data) && inherits(predictors, "formula") &&
      .formula_has_interaction(predictors)) {
    predictors      <- .covariate_matrix_from_formula(predictors, data, "predictors")
    predictors_expr <- NULL
  } else if (!is.null(data) &&
            (inherits(predictors, "formula") || is.character(predictors))) {
    predictors      <- .columns_from_data(predictors, data, "predictors")
    predictors_expr <- NULL
  }

  Y_use <- prepare_covariates(
    .as_named_covariates(predictors, predictors_expr, "predictor"))
  Y_use <- .align_structural_rows(Y_use, fit, "predictors")
  if (identical(missing_predictors, "fiml"))
    .fiml_check_predictors(Y_use, correction, steps, target_class)
  # A step 1 with direct effects on the items: one classification table per
  # value of those covariates (R/dif_step3.R).
  # A multiple-group step 1 with the group on the class (R/group_step3.R):
  # the group's dummies join the predictors and each group gets its table.
  group_s1 <- !is.null(fit$step1_sm) && .group_predicts_class(fit)
  if (group_s1) {
    .group_step3_route_check(steps, correction, missing_predictors,
                             where = "add_covariates() on a multiple-group fit")
    # With `confounders` the treatment's dummies stand for the group when
    # the two are one partition; otherwise the group and the products join
    # them (R/causal_class.R).
    if (is.null(causal_tr))
      Y_use <- .cbind_covariates(Y_use, fit$step1_Y)
    else if (!causal_gd$same)
      Y_use <- .class_causal_group_design(causal_tr$z, causal_tr$name,
                                          fit$step1_Y, Td = Y_use)$cols
    fit$step3_cn_groups <- .group_index_from_dummies(fit$step1_Y)
  } else {
    fit$step3_cn_groups <- .dif_step3_groups(fit, Y_use, !is.null(causal_tr),
                                             correction, steps,
                                             missing_predictors, target_class)
  }

  out <- .add_structural(fit, Y_use, "predict_class", correction, se, max_iter,
                         assignment = assignment, steps = steps,
                         missing_predictors = missing_predictors,
                         covariate_target = tc,
                         step3_weights = if (!is.null(causal_tr)) causal_ps$w)
  if (!is.null(causal_tr))
    out <- .attach_class_causal(out, causal_tr, causal_ps, causal_C,
                                causal_gd)
  # The call that rebuilds this step from the measurement model, which
  # report_methods() prints after the measurement model's own call.
  out$step3_call <- match.call()
  out
}

#' Examine a Distal Outcome on a Fitted Model
#'
#' @description
#' Asks whether the classes of a model you have already chosen differ on an
#' outcome: a mean, a proportion, or a regression of the outcome on covariates
#' within each class. The classes are taken exactly as fitted, so adding the
#' outcome cannot change them; the estimates are corrected for the fact that
#' class membership is never known for certain.
#'
#' @section What the three steps are:
#' Step 1 is the model you fitted, on the items alone. Step 2 assigns each
#' case to the classes, by default spreading it over them by its posterior
#' probabilities. Step 3 relates the assigned classes to the outcome and
#' corrects for the cases the assignment puts in the wrong class, so the class
#' means or probabilities are those of the true classes (Vermunt, 2010; Bakk,
#' Tekle & Vermunt, 2013).
#'
#' @section Two steps or three:
#' Both keep the classes the items define. The three-step classifies the
#' cases and corrects for the classification error. The two-step (`n_steps =
#' 2`, Bakk & Kuha, 2018) instead holds `fit`'s measurement model and class
#' sizes fixed and estimates the outcome model by maximising the full
#' likelihood, every case's class probabilities recomputed under the joint
#' model at each iteration: no classification step, no correction. See
#' `n_steps` in [fit_mixture()]. Its standard errors carry step 1's
#' uncertainty under `se = "corrected"` (Bakk & Kuha, 2018), the class sizes
#' included, with or without `covariates`; `"hessian"` gives step 2's observed
#' information alone and `"robust"` its sandwich. `correction` is an error
#' with `n_steps = 2`.
#'
#' @section Class-specific slopes:
#' `slopes` may name some covariates (a character vector, or a one-sided
#' formula such as `~ loc1 + loc2`), which then get a slope per class while
#' the rest stay pooled: the class moderates those and only adjusts for the
#' others. That form is for continuous outcomes only. For a continuous
#' outcome, `"class_specific"` is the same model as naming every covariate,
#' and is fitted as one: its standard errors are the sandwich clustered on the
#' case, and [outcome_contrasts()] can compare its slopes. For a categorical
#' outcome, [summary()] tests, for each covariate, whether its slopes are
#' equal in every class (a Wald test over all of the outcome's categories at
#' once).
#'
#' With a continuous outcome, `variances = "equal"` pools every case into one
#' variance (the residual variance, with `covariates`), the more stable choice
#' when a class is small; `"class_specific"` is the better description when
#' the classes really do differ in spread. The two can be compared by their
#' BIC on the same fit.
#'
#' @section Predictors and outcome together:
#' With `predictors`, the class-membership regression and the outcome are
#' estimated together in one step-3 model: each case's contribution is
#' \eqn{\sum_k P(k \mid z) f(y \mid k, x)}{sum_k P(k | z) f(y | k, x)} times the classification-error
#' term, so the class probabilities the outcome is related to are the
#' covariate-specific ones rather than the overall class sizes (Vermunt,
#' 2010). Estimated separately, the outcomes and the predictors would each
#' answer a different question from different class probabilities; estimated
#' jointly, the paths from the predictors to the classes, from the classes to
#' each outcome, and from the covariates to each outcome are adjusted for one
#' another.
#'
#' `outcome` may then name several distal outcomes (a data frame, or a
#' formula naming several columns of `data`); each is specified as it would be
#' on its own, and all share `covariates`. This works with `correction =
#' "ML"` (the default here) or `"BCH"`, and any `slopes`. The same variable
#' may be named both in `predictors` and in `covariates`; see "The class as a
#' mediator" below. `missing_predictors = "fiml"` applies to `predictors`
#' with `correction = "ML"`: the case is kept and its contribution averaged
#' over the values the missing predictor could take, each class weighted by
#' the case's outcome density, as in "Missing predictors" in
#' [add_covariates()]; a covariate of the outcome must then be complete.
#'
#' @section Standard errors:
#' `se` governs the covariate part of the third step. `"hessian"` is replaced
#' by `"robust"`, with a message, on a fit with a survey design.
#'
#' Under `correction = "BCH"`, every outcome, and a BCH model with
#' `predictors`, reports a sandwich clustered on the case whatever `se` says,
#' with `"corrected"` adding step 1's uncertainty. The expanded data set
#' carries one weighted record per class per case, so a case-clustered
#' sandwich is the only estimator that prices the information the correction
#' gives up. A BCH distal outcome fitted without `predictors` takes the same
#' step-1 term, as the one-block case of the same model.
#'
#' Under ML with `predictors`, the standard errors are those of the joint
#' step-3 log-likelihood (`se = "hessian"` for the inverse observed
#' information, otherwise the sandwich); under BCH the model is fitted to the
#' BCH-weighted log-likelihood and its standard errors are the case-clustered
#' sandwich. With `predictors`, under either correction, `"corrected"` adds
#' the step-1 term of [covariate_se] over the whole joint model, so the
#' outcome blocks carry step 1's uncertainty too; under BCH it enters through
#' the BCH weights, which are rebuilt from the moved posteriors, and is added
#' to the case-clustered sandwich. Under ML, a distal outcome fitted without
#' `predictors`, continuous or categorical, gets the inverse observed
#' information of step 3 under `"hessian"`, its sandwich under `"robust"`, and
#' the sandwich plus the same step-1 term under `"corrected"`. [summary()]
#' names the estimator used.
#'
#' The step-1 term is first-order: with poorly separated classes (entropy
#' R-squared below about .70) and a few hundred cases, the corrected BCH
#' standard errors tend to run wide, by up to about 20% in simulation, where
#' the sandwich alone runs narrow by about as much; the excess shrinks as the
#' sample grows.
#'
#' @section Outcomes on a latent transition model:
#' `distal_on` says what the outcome is related to. `"last"` is the status at
#' the last wave, and the default for a model with one chain of statuses. It
#' works for a model with a random intercept too, whose statuses can only be
#' read off the whole fitted model (the factor runs through every wave), so
#' `n_steps = 2`, BCH and ML all start from that model's own posteriors
#' (Asparouhov & Muthen, 2021, sec. 10). `"chain"` (the default with
#' `n_classes >= 2` or `mover_stayer = TRUE`) is the type of change, the
#' latent class above the chain of statuses (with `mover_stayer = TRUE`,
#' movers and stayers), so the outcome answers "do people who change in this
#' way do better or worse later?". `"both"` is the type of change together
#' with the state at the last wave, one mean (or probability) per pair; a pair
#' that few cases are likely to occupy has a very uncertain mean.
#'
#' The classes are those of `fit`, never moved by the outcome; each case's
#' chance of belonging to each class (or pair) is what the correction works
#' from, so everything on this page applies unchanged, `n_steps = 2`
#' included, and `se = "corrected"` carries the uncertainty of every parameter
#' of the transition model. `fit_lta(n_steps = 3, distal = )` is the other
#' route to the state at the last wave, from occasion-by-occasion
#' classifications.
#'
#' With covariates or a group on the initial status or the transitions
#' (`"last"` only: a mixture takes neither), each case's chance of each last
#' status is its own, given its covariates; BCH and `n_steps = 2` work from
#' those, and an ML (or uncorrected) step 3, which re-estimates the status
#' sizes, regresses the last status on the same covariates beside the
#' outcome. A survey design (`weights`, `strata`, `cluster` on the transition
#' model) is carried as on any fit: the step-3 sandwiches read it, and step
#' 1's term is the model-based one. Covariates on the items
#' (`predictors_items`) are carried too: each case's chance of each last
#' status already allows for them, and step 1's term includes their slopes.
#'
#' When the items separate the types of change poorly, the classes held here
#' can differ from the true ones and the difference is then pulled towards
#' zero; fitting the outcome in one step (`fit_lta(distal_on = )`) estimates
#' it better but can find a difference that is not there. "Which to use" under
#' `distal_on` in [fit_lta()] has the simulation and the recommended check.
#' Under ML a lone continuous outcome's standard errors treat these classes as
#' known (see "Standard errors"), which on a transition model makes them much
#' too narrow; prefer BCH or `n_steps = 2`.
#'
#' @section The class as a cause of the outcome:
#' `confounders` are the variables that push people into a class and also
#' move the outcome (a one-sided formula with `data`, a data frame, a matrix
#' or a vector; one row per case, no missing values). They turn the question
#' from "do the classes differ on the outcome?" into "how would the outcome
#' differ had everyone been in class t rather than class 1?", the average
#' causal effect of class membership. Each case's propensity, its probability
#' of each class given the confounders, comes from an ML-corrected step 3 of
#' class on the confounders with proportional assignment, as
#' [add_covariates()] fits it.
#'
#' `causal` picks the estimator. `"ps_covariate"` (the default) is
#' proportional BCH with the propensities, their squares and pairwise
#' products as covariates of the outcome, the effect averaged over the sample
#' (Lê, Clouth & Vermunt, 2025). `"bray"` is the generalized propensity score
#' weight of Bray, Dziak, Patrick and Lanza (2019), one weight per case,
#' `1 / sum_t P(class t | confounders) P(class t | items)`, on modal BCH
#' weights. `"class_ipw"` puts a weight `1 / P(class t | confounders)` on each
#' case's BCH weight for class t (Lê et al., 2025); its intervals are much
#' wider and it can fail when a class is small. The weights multiply the BCH
#' weights after the classification error is corrected, never the
#' classification table itself.
#'
#' The outcome is continuous or binary (the effect on the probability of its
#' second value). For a binary outcome `"ps_covariate"` fits a logit with one
#' pseudo-case per class (half of each value) so that sparse cells cannot push
#' a probability to 0 or 1; where a class's BCH-corrected share of the second
#' value leaves 0-1 it stops and points to `outcome_type = "continuous"`, the
#' linear probability model.
#'
#' The default was chosen by simulation (18 conditions, 500 data sets each):
#' `"ps_covariate"` stayed within a few percent of the true effect wherever
#' the effect is the same for people with different confounders, while
#' `"bray"` shrank it 15-30% toward zero at ordinary class separation; where
#' the effect does differ with the confounders, `"ps_covariate"` misses, and
#' `"bray"` is the check. Standard errors are the case-clustered sandwich with
#' the BCH and propensity weights treated as known, so they leave out step 1's
#' and the propensity model's own uncertainty and run slightly narrow. On a
#' multiple-group fit, see "On a multiple-group fit".
#'
#' @param fit A fitted model without an outcome: from [fit_mixture()] (or
#'   [fit_rmlca()], [fit_lcga()], [fit_gmm()]), or a mixture latent
#'   transition model from [fit_lta()] (`n_classes >= 2` or `mover_stayer =
#'   TRUE`, fitted without `distal`); see `distal_on`.
#' @param outcome The distal outcome: a numeric vector (continuous) or a
#'   factor/character/integer vector (categorical), one value per case of the
#'   data the model was fitted to. A missing value is fine; see "Missing
#'   outcomes" below.
#' @param covariates Optional covariates that adjust the outcome.
#' @param outcome_type `"auto"` (default) infers the outcome's type from its
#'   values; set `"continuous"` or `"categorical"` to override.
#' @param slopes When `covariates` are given: `"pooled"` (default) estimates
#'   one slope per covariate, shared by every class; `"class_specific"` gives
#'   every covariate its own slope in each class. To let the classes differ on
#'   some covariates only, name them (`c("age", "sex")` or `~ age + sex`;
#'   continuous outcomes only). See "Class-specific slopes" below.
#' @param predictors Optional covariates that predict class membership, in
#'   any form [add_covariates()] accepts. The class regression and the
#'   outcome are then estimated together, so the classes the outcome is
#'   compared across are each case's predicted ones rather than the overall
#'   class sizes. `outcome` may then name several outcomes. See "Predictors
#'   and outcome together" below.
#' @param variances For a continuous outcome: `"equal"` (default) estimates
#'   one variance shared by the classes; `"class_specific"` one per class.
#'   Keep the default when a class is small; compare the two by BIC when the
#'   classes may really differ in spread.
#' @param correction How the third step corrects for classification error:
#'   `"auto"` (default) uses `"BCH"` for a continuous outcome and `"ML"` for a
#'   categorical one (Bakk & Vermunt, 2016). `"none"` skips the correction.
#'   Three-step only.
#' @param n_steps `3` (default) classifies the cases and corrects for the
#'   error; `2` (Bakk & Kuha, 2018) instead holds the measurement model fixed
#'   and estimates the outcome model on the full likelihood, with no
#'   classification step. Both are valid; see "Two steps or three" below.
#' @param se How the standard errors are computed. `"corrected"` (default)
#'   also counts the uncertainty in the measurement model; `"robust"` is the
#'   sandwich estimator; `"hessian"` the inverse observed information. Keep
#'   the default unless you are reproducing a published analysis that used
#'   another. See "Standard errors" below.
#' @param assignment How each case is placed in a class before the
#'   correction: `"proportional"` (default) spreads it over the classes by its
#'   posterior probabilities; `"modal"` puts it wholly in its most likely
#'   class. Proportional was at least as accurate in every condition Bakk,
#'   Tekle and Vermunt (2013) simulated, and clearly better when the classes
#'   are poorly separated; use `"modal"` to reproduce an analysis that
#'   assigned that way.
#' @param max_iter Maximum iterations for the step-3 estimation.
#' @param data Optional data frame to take the variables from: `outcome` may
#'   then be a one-sided formula naming one column (`~ bmi`), and `covariates`
#'   a one-sided formula (interactions included, e.g. `~ age * sex`) or a
#'   vector of column names.
#' @param missing_predictors What to do with a case missing one of
#'   `covariates` or `predictors`: `"listwise"` (default) leaves it out of the
#'   step-3 model, and [print()] says how many (see [missing_data]); `"mean"`
#'   completes the missing value under the
#'   class-invariant Gaussian marginal of the covariates (for a single
#'   covariate, its mean); `"fiml"` keeps it, for `predictors` with
#'   `correction = "ML"`. See "Missing covariates" below.
#' @param distal_on For a latent transition model only, what the outcome is
#'   related to: `"last"` (the status at the last wave), `"chain"` (the type
#'   of change) or `"both"`. The default is `"chain"` for a mixture of chains
#'   and `"last"` otherwise. See "Outcomes on a latent transition model"
#'   below.
#' @param mediators The mediator, or mediators, through which the classes may
#'   act on `outcome`: a vector, a data frame or matrix of several, or a
#'   formula naming columns of `data`. The model is then class → mediator(s)
#'   → outcome, in one step-3 model. See "Mediation" below.
#' @param mediator_type With `mediators`: `"auto"` (default), `"continuous"`
#'   or `"binary"`. Under `"auto"` a variable with exactly two distinct values
#'   is binary and anything else numeric is continuous. See "Mediation" below.
#' @param mediator_slopes With `mediators`: whether each outcome's slopes on
#'   the mediators are `"pooled"` (default; one slope shared by the classes)
#'   or `"class_specific"` (one per class: the class changes how the mediator
#'   acts as well as its level). [summary()] tests whether class-specific
#'   slopes are equal.
#' @param confounders Variables that push people into a class and also move
#'   the outcome. Giving them turns the analysis into the average causal
#'   effect of class membership on the outcome. See "The class as a cause of
#'   the outcome" below.
#' @param causal With `confounders`, the estimator: `"ps_covariate"`
#'   (default), `"bray"` or `"class_ipw"`. See "The class as a cause of the
#'   outcome" below.
#' @param ... Currently unused.
#' @param steps Old name of `n_steps`; still accepted.
#'
#' @section Mediation:
#' Each mediator may be continuous or binary; with several, at least one must
#' be continuous (the outcomes may be binary too), and `outcome` may name
#' several outcomes. With several mediators, their order is the order of a
#' serial chain in [mediation_effects()]`(structure = "serial")`; a binary
#' mediator heads such a chain, so list it first. Under `mediator_type =
#' "auto"`, a mediator with exactly two distinct values (a 0/1 or two-valued
#' number, a logical, or a two-level factor) is binary; the outcomes follow
#' the same rule unless `outcome_type` says otherwise (`"categorical"` makes
#' every outcome binary, `"continuous"` every one continuous). A binary
#' variable is coded 1 for its larger value, `TRUE` or its second factor
#' level.
#'
#' With `variances = "class_specific"`, every class gets its own mediator
#' residual variance (with several mediators, their residual covariance
#' matrix) and its own outcomes' residual covariance matrix; the slopes stay
#' as `mediator_slopes` and `covariates` set them, estimated by weighting each
#' class by its own precision. Every mediator and outcome must then be
#' continuous, and [mediation_effects()] splits the indirect effect by
#' mediator (`structure = "parallel"`) only.
#'
#' With `mediators`, each class has its own mean mediator, and each outcome
#' its own intercept per class and a slope on the mediator:
#' \deqn{M = a_k + g'z + e_M, \quad Y_j = c_{jk} + b_j M + d_j'z + e_j,}{M = a_k + g'z + e_M,   Y_j = c_jk + b_j M + d_j'z + e_j,}
#' with the covariates `z` (`covariates`, which adjust the mediator and every
#' outcome, with slopes pooled across classes). The residual variances, and
#' the outcomes' residual covariances, are shared by the classes. Several
#' outcomes are modelled together with correlated residuals. Within a class
#' the mediator and the outcomes are jointly normal, so a case missing the
#' mediator but not the outcome, or the other way round, is kept and
#' contributes what it has (full-information maximum likelihood). The class
#' sizes, or the class regression on `predictors`, are estimated in the same
#' step 3, under `correction = "BCH"` (the default) or `"ML"`, so the
#' standard errors of every path, and of [mediation_effects()]'s direct and
#' indirect effects, come from one covariance of the whole model.
#'
#' A binary mediator or outcome takes a logistic regression in place of the
#' linear one: \eqn{\mathrm{logit}\,P(M = 1) = a_k + g'z}{logit P(M = 1) = a_k + g'z} and
#' \eqn{\mathrm{logit}\,P(Y_j = 1) = c_{jk} + b_j M + d_j'z}{logit P(Y_j = 1) = c_jk + b_j M + d_j'z}. The binary
#' outcomes are independent of each other and of the continuous ones given
#' the class, the mediator and the covariates; the continuous outcomes keep
#' their correlated residuals. A case missing the mediator is still kept: a
#' binary mediator is summed over its two values, and a continuous one is
#' integrated out, exactly for the continuous outcomes and by 40-point
#' Gauss-Hermite quadrature for the binary ones. The logits carry no prior.
#'
#' **Several mediators.** Each continuous mediator has its own mean per class
#' and its own covariate slopes, the mediators' residuals are correlated
#' (one covariance matrix shared by the classes), and each outcome has a
#' slope on every mediator:
#' \deqn{M_p = a_{pk} + g_p'z + e_p, \quad
#'   Y_j = c_{jk} + \sum_p b_{jp} M_p + d_j'z + e_j.}{M_p = a_pk + g_p'z + e_p,   Y_j = c_jk + sum_p b_jp M_p + d_j'z + e_j.}
#' Letting the mediators' residuals correlate ("parallel" mediators) and
#' letting each mediator depend on the earlier ones ("serial" mediators,
#' \eqn{M_2 = a^*_{2k} + h_{21} M_1 + \ldots}) are two ways of writing the
#' same model: both say that within a class the mediators are jointly normal
#' with class-specific means and a shared covariance matrix, and they have
#' the same fit. The choice only changes how [mediation_effects()] splits the
#' indirect effect into paths (its `structure` argument). Missing mediators
#' and outcomes are handled by full-information maximum likelihood as above.
#' A binary outcome takes the logistic regression above on all the
#' mediators. A case missing some mediators is still kept: they are
#' integrated out over their normal distribution given what the case has,
#' exactly when it has no binary outcome and otherwise by Gauss-Hermite
#' quadrature (40, 15 or 8 points per missing mediator for one, two or
#' three of them; a case missing more than three with a binary outcome is
#' refused).
#'
#' **A binary mediator among several.** Up to four binary mediators may sit
#' beside the continuous ones. Each takes a logistic regression on the
#' class, the covariates and the binary mediators listed before it, and
#' each continuous mediator is regressed on the binary ones as well:
#' \deqn{\mathrm{logit}\,P(B = 1) = a_{Bk} + g_B'z, \quad
#'   M_p = a_{pk} + g_p'z + h_p B + e_p,}{logit P(B = 1) = a_Bk + g_B'z,   M_p = a_pk + g_p'z + h_p B + e_p,}
#' with the slopes \eqn{h} shared by the classes. A binary and a continuous
#' mediator are therefore free to be associated within a class (no slope is
#' fixed at zero), which plays the part the correlated residuals play
#' between continuous mediators; the continuous mediators keep those. The
#' binary mediators are taken first whatever their order in `mediators`. A
#' case missing a binary mediator is summed over its two values, and a
#' missing continuous one is integrated out as above.
#'
#' @section Missing covariates:
#' Under `"listwise"` a case missing a covariate of the outcome, or a class
#' predictor, is still part of step 1 and of the classification-error table
#' the correction inverts, and is left out of step 3 only; its class
#' probabilities stay those of the measurement model. For a covariate of the
#' outcome, deletion leaves the regression unbiased when whether the covariate
#' is missing depends on the covariate itself or on the class, and completing
#' it with the mean does not; when missingness is unrelated to anything the two
#' agree (Little, 1992). For class predictors see "Missing predictors" in
#' [add_covariates()].
#'
#' @section Missing outcomes:
#' A case missing the outcome stays in step 1 and in the classification-error
#' table, and adds nothing to the outcome's estimates (under `correction =
#' "ML"` it still informs the class sizes). When whether the outcome is missing
#' is unrelated to anything, or depends only on the class, every route is
#' unbiased. When it depends on the indicators themselves (people who gave
#' certain answers tend to skip the outcome), the stepwise routes drift once
#' the classes are poorly separated, BCH and ML in opposite directions: in
#' simulations with two weakly separated classes and 40% of the outcome
#' missing that way, BCH moved both class means down by about 0.12 standard
#' deviations and ML moved them up by 0.04-0.08. The one-step model (`n_steps
#' = 1`) uses the indicators and the outcome together, stays unbiased there,
#' and is the route to use, or to compare with, when that kind of missingness
#' is plausible.
#'
#' @section The class as a mediator:
#' Naming one variable, say a treatment `x`, both in `predictors` and in
#' `covariates`, with `slopes = "class_specific"` (or `slopes = "x"`), fits
#' x → class → outcome together with a direct effect of x on the outcome
#' that differs by class: `x` moves people between classes (the class
#' regression), and within each class it has its own effect on the outcome
#' (the class-specific slopes). Every path is estimated in one step-3 model,
#' so each is adjusted for the others, under ML or BCH (Bolck, Croon &
#' Hagenaars, 2004; Vermunt, 2010), for a continuous or categorical outcome.
#' [summary()] reports, for the outcome, whether the effect of `x` differs by
#' class; [outcome_contrasts()] with `term = "x"` compares the classes'
#' slopes pair by pair for a continuous outcome.
#'
#' A common use is a randomised treatment and classes measured *before*
#' treatment: the class-specific slope is then the treatment's effect within
#' each class, answering "who benefits?", and the class regression on the
#' treatment should be near zero, which is a check on the randomisation. If
#' the classes are measured after treatment, the treatment can change who is
#' in which class, and the class becomes a mediator; the class-specific slopes
#' are then direct effects, and the class regression is the treatment's
#' effect on the mediator. [mediation_effects()]`(exposure = "x")` then
#' splits the treatment's effect on the outcome into the part that runs
#' through the classes and the direct part.
#'
#' @section The outcome as a covariate of class membership:
#' Lanza, Tan and Bray (2013) relate classes to a distal outcome differently:
#' the outcome enters the latent class model as a covariate predicting class
#' membership, and each class's outcome distribution is then recovered from
#' that model by Bayes' theorem. Its logistic link between outcome and class is
#' exactly right only when a continuous outcome is normal with the same
#' variance in every class. When the classes differ in spread, its class means
#' are biased, increasingly so as the variances drift apart, and its interval
#' coverage is low even when they do not (Bakk & Vermunt, 2016). It also takes
#' one outcome at a time, and because the outcome helps define the classes, the
#' classes can shift from one outcome's analysis to the next.
#'
#' `add_outcome()` answers the same question with the classes held at the
#' measurement model: `correction = "BCH"`, the default for a continuous
#' outcome, assumes nothing about the outcome's distribution within a class and
#' stayed unbiased in every condition Bakk and Vermunt (2016) studied, unequal
#' variances included; `correction = "ML"`, the default for a categorical
#' outcome, estimates the class-specific probabilities. An analysis written for
#' the covariate approach maps one to one: each outcome is one `add_outcome()`
#' call on the same fit, [summary()] gives the overall test that the class means
#' or probabilities are equal, and [outcome_contrasts()] gives the class-by-class
#' comparisons.
#'
#' @section On a multiple-group fit:
#' When `fit` came from [fit_mixture()] with `group` and `group_effects =
#' "both"` or `"prevalence"`, its classes have different sizes in each group,
#' and its step 1 already knows them. Step 3 keeps them: the classes are
#' regressed on the group (and on any `predictors`) in the same model as the
#' outcome, and the correction uses one classification table per group, as
#' the classification error differs by group whenever the measurement model
#' does (Vermunt & Magidson, 2021). `correction` is `"BCH"` (weights built
#' group by group) or `"ML"`; the default is the one a lone outcome takes.
#' A predictor missing for some cases can be integrated out
#' (`missing_predictors = "fiml"`), each case through its own group's table.
#' The two-step (`n_steps = 2`) holds step 1's items and estimates the
#' group's effect on the classes together with the outcome, by maximising
#' the full likelihood (Bakk & Kuha, 2018); its standard errors cover both
#' blocks in one covariance, with step 1's uncertainty under `se =
#' "corrected"`. Further `predictors` join the group in the same model.
#' `mediators` work the same way: the class regression on the group sits in
#' one model with the mediator and the outcomes, corrected with a table per
#' group (three-step only), and [mediation_effects()] reads the paths as on
#' any fit. `confounders` with `causal` (the class as a cause of the
#' outcome) take the group as one more confounder: it enters the propensity
#' model beside the named confounders, the BCH weights come from one
#' classification table per group, and the effect is averaged over the whole
#' sample. The group also appears in `$balance`. A multiple-group fit whose
#' classes have the same size in every group (`group_effects =
#' "measurement"`) is refused there. [add_covariates()]'s `confounders` (a
#' treatment's effect on the classes) work on these fits too.
#'
#' @section Not supported:
#' `confounders` cannot be combined with `covariates`, `predictors`,
#' `mediators`, `n_steps = 2` or sampling weights, and works only on a model
#' from [fit_mixture()]. Mediators and outcomes with more than two
#' categories are not available with `mediators`.
#'
#' @return A `mixture_model` with the distal-outcome model attached. Use
#'   [summary()] for class-specific means or probabilities and their tests, and
#'   [outcome_contrasts()] for which classes differ from which, rather than
#'   whether any of them do. With `confounders`, a `causal_outcome` object
#'   instead: `$ate` holds each class's average effect against class 1 with
#'   its standard error, `$means` the outcome's mean (or probability) had
#'   everyone been in each class, and the diagnostics the estimate must be
#'   read with: `$overlap`, the range of each class's propensity (a class
#'   some people can hardly be in makes the effect an extrapolation), and
#'   `$balance`, each confounder's standardized difference between the true
#'   classes before and after weighting. `$propensity_fit` is the propensity
#'   model and `$weights` the weights.
#'
#' @references
#' Bray, B. C., Dziak, J. J., Patrick, M. E., & Lanza, S. T. (2019). Inverse
#' propensity score weighting with a latent class exposure: Estimating the
#' causal effect of reported reasons for alcohol use on problem alcohol use 16
#' years later. \emph{Prevention Science}, \emph{20}(3), 394–406.
#' \doi{10.1007/s11121-018-0883-8}
#'
#' Lê, T. T., Clouth, F. J., & Vermunt, J. K. (2025). Causal latent class
#' analysis with distal outcomes: A modified three-step method using inverse
#' propensity weighting. \emph{Multivariate Behavioral Research}, \emph{60}(1),
#' 30–60. \doi{10.1080/00273171.2024.2367485}
#'
#' Asparouhov, T., & Muthen, B. (2021). Auxiliary variables in mixture
#' modeling: Using the BCH method in Mplus to estimate a distal outcome model
#' and an arbitrary secondary model. \emph{Mplus Web Notes}, No. 21, version
#' 11.
#'
#' Vermunt, J. K. (2010). Latent class modeling with covariates: Two improved
#' three-step approaches. \emph{Political Analysis}, \emph{18}(4), 450–469.
#' \doi{10.1093/pan/mpq025}
#'
#' Bakk, Z., & Vermunt, J. K. (2016). Robustness of stepwise latent class
#' modeling with continuous distal outcomes. \emph{Structural Equation
#' Modeling}, \emph{23}(1), 20–31. \doi{10.1080/10705511.2014.955104}
#'
#' Bolck, A., Croon, M., & Hagenaars, J. (2004). Estimating latent structure
#' models with categorical variables: One-step versus three-step estimators.
#' \emph{Political Analysis}, \emph{12}(1), 3–27. \doi{10.1093/pan/mph001}
#'
#' Bakk, Z., Tekle, F. B., & Vermunt, J. K. (2013). Estimating the association
#' between latent class membership and external variables using bias-adjusted
#' three-step approaches. \emph{Sociological Methodology}, \emph{43}(1),
#' 272–311. \doi{10.1177/0081175012470644}
#'
#' Little, R. J. A. (1992). Regression with missing X's: A review.
#' \emph{Journal of the American Statistical Association}, \emph{87}(420),
#' 1227–1237. \doi{10.1080/01621459.1992.10476282}
#'
#' Lanza, S. T., Tan, X., & Bray, B. C. (2013). Latent class analysis with
#' distal outcomes: A flexible model-based approach. \emph{Structural Equation
#' Modeling}, \emph{20}(1), 1–26. \doi{10.1080/10705511.2013.742377}
#'
#' @seealso [outcome_contrasts()] for class-vs-class differences on the
#'   outcome; [mediation_effects()] for direct and indirect effects through
#'   `mediators`; [add_covariates()] for predictors of class membership;
#'   [fit_mixture()] to fit the unconditional model.
#'
#' @examples
#' set.seed(1)
#' items <- matrix(rbinom(300, 1, 0.5), nrow = 100)
#' bmi   <- rnorm(100, mean = 25)
#' fit   <- fit_mixture(items, n_classes = 2, measurement = "binary")
#' fit_out <- add_outcome(fit, bmi)
#' summary(fit_out)
#'
#' # The same outcome named in a formula against its data frame
#' df <- data.frame(bmi = bmi)
#' fit_out2 <- add_outcome(fit, ~ bmi, data = df)
#'
#' \dontrun{
#' # Class moderates level-of-care while age and gender are only adjusted for:
#' # a mix of "class_specific" and "pooled" in one model.
#' fit_mod <- add_outcome(fit, cannabis_days,
#'                        covariates = data.frame(loc1, loc2, loc3, age, gender),
#'                        slopes = c("loc1", "loc2", "loc3"))
#' }
#'
#' @export
add_outcome <- function(fit, outcome, covariates = NULL,
                        outcome_type = c("auto", "continuous", "categorical"),
                        slopes = "pooled", predictors = NULL,
                        variances = c("equal", "class_specific"),
                        correction = c("auto", "BCH", "ML", "none"),
                        n_steps = c(3, 2),
                        se = c("corrected", "robust", "hessian"),
                        assignment = c("proportional", "modal"),
                        max_iter = 1000, data = NULL,
                        missing_predictors = c("listwise", "mean", "fiml"),
                        distal_on = NULL, mediators = NULL,
                        mediator_slopes = c("pooled", "class_specific"),
                        mediator_type = c("auto", "continuous", "binary"),
                        confounders = NULL, causal = NULL, ...,
                        steps = NULL) {
  # Read before match.arg() assigns them, after which missing() is FALSE.
  se_set       <- !missing(se)
  assign_set   <- !missing(assignment)
  outcome_type <- match.arg(outcome_type)
  mediator_slopes <- match.arg(mediator_slopes)
  mediator_type <- match.arg(mediator_type)
  outcome_expr <- substitute(outcome)
  mediators_expr <- substitute(mediators)
  missing_predictors <- match.arg(missing_predictors)
  corr_set     <- !missing(correction)
  correction   <- match.arg(correction)
  steps        <- .check_steps(.arg_alias(n_steps, steps, !missing(n_steps),
                                          "n_steps", "steps"), corr_set)
  se           <- match.arg(se)
  se           <- .route_design_se(se, .fit_has_design(fit))
  assignment   <- match.arg(assignment)
  variances    <- match.arg(variances)
  cov_expr     <- substitute(covariates)
  predictors_expr <- substitute(predictors)

  if (missing(outcome) || is.null(outcome))
    stop("`outcome` is required: the distal outcome to relate to the classes.",
         call. = FALSE)
  if (!is.null(confounders) || !is.null(causal)) {
    if (!is.null(confounders) && is.null(causal)) causal <- "ps_covariate"
    .check_causal_args(fit, causal, confounders, list(
      covariates = !is.null(covariates), predictors = !is.null(predictors),
      mediators = !is.null(mediators), distal_on = !is.null(distal_on),
      `n_steps = 2` = steps == 2L,
      correction = corr_set && !correction %in% c("auto", "BCH"),
      se = se_set && !identical(se, "robust")))
    return(.add_causal_outcome(fit, outcome, confounders, causal, data,
                               outcome_type, assignment, assign_set,
                               match.call()))
  }
  if (identical(missing_predictors, "fiml") && is.null(predictors))
    stop(paste0("`missing_predictors = \"fiml\"` integrates over missing class ",
                "predictors, so it needs `predictors`. For an outcome's own ",
                "covariates use \"listwise\" or \"mean\"."), call. = FALSE)

  .check_data_form(outcome, data, "outcome")
  .check_data_form(covariates, data, "covariates")

  if (inherits(fit, "lta_model")) {
    if (!is.null(predictors))
      stop("`predictors` with an outcome is not yet available on a latent ",
           "transition model.", call. = FALSE)
    # The chain classes stand in for a cross-sectional model's classes
    # (R/lta_stepwise.R); from here the call runs as on any fit.
    fit <- .lta_stepwise_proxy(fit, distal_on)
    # With covariates or a group on the statuses each case's last-status
    # probabilities are its own. BCH and the two-step read them through the
    # posteriors and the held weights; an ML (or uncorrected) step 3
    # re-estimates the class sizes, so it regresses the last status on the
    # same covariates beside the outcome, in the joint step 3.
    if (!is.null(fit$lta_Z) && steps == 3L && is.null(mediators)) {
      corr3 <- correction
      if (corr3 == "auto") {
        o1 <- if (is.data.frame(outcome)) outcome[[1L]]
              else if (is.matrix(outcome)) outcome[, 1L] else outcome
        if (inherits(outcome, "formula") && !is.null(data))
          o1 <- .columns_from_data(outcome, data, "outcome")[[1L]]
        eng <- suppressMessages(.build_outcome_spec(o1, NULL, outcome_type,
                                                    slopes, NULL))$engine
        corr3 <- if (startsWith(eng, "categorical")) "ML" else "BCH"
        message(sprintf("Using '%s' bias correction (set `correction` to override).",
                        corr3))
        correction <- corr3
        corr_set <- TRUE
      }
      if (corr3 %in% c("ML", "none")) {
        predictors <- as.data.frame(fit$lta_Z, check.names = FALSE)
        predictors_expr <- NULL
      }
    }
  } else if (!is.null(distal_on)) {
    stop("`distal_on` applies to a latent transition model only.", call. = FALSE)
  }
  fit <- .check_stepwise_fit(fit, "add_outcome")

  # A character `outcome` is a categorical outcome, not a column name — hence
  # the formula-only test here, where `predictors` and `covariates` take either.
  # One string that names a column of `data` is a column name meant, though,
  # and without this it fails later as an outcome one case long.
  if (!is.null(data) && is.character(outcome) && length(outcome) == 1L &&
      outcome %in% names(data))
    stop(sprintf(paste0("`outcome` is the string \"%s\". To take the column ",
                        "from `data`, write it as a formula: `outcome = ~ %s`."),
                 outcome, outcome), call. = FALSE)
  if (!is.null(data) && inherits(outcome, "formula")) {
    outcome <- .columns_from_data(outcome, data, "outcome")
    if (ncol(outcome) != 1L && is.null(predictors) && is.null(mediators))
      stop(sprintf(paste0("`outcome` must name exactly one distal outcome, ",
                          "but %d were named (%s). Fit them one at a time."),
                   ncol(outcome), paste(names(outcome), collapse = ", ")),
           call. = FALSE)
  }
  if (!is.null(data) && inherits(covariates, "formula") &&
      .formula_has_interaction(covariates)) {
    covariates <- .covariate_matrix_from_formula(covariates, data, "covariates")
    cov_expr   <- NULL
  } else if (!is.null(data) &&
            (inherits(covariates, "formula") || is.character(covariates))) {
    covariates <- .columns_from_data(covariates, data, "covariates")
    cov_expr   <- NULL
  }

  # A multiple-group fit whose step 1 regressed the classes on the group
  # (R/group_step3.R): the class sizes differ by group, so step 3 keeps the
  # group as a class predictor beside the outcome, in one joint model, and
  # corrects with a classification table per group.
  group_s1 <- !is.null(fit$step1_sm) && .group_predicts_class(fit)
  if (group_s1) {
    if (!is.null(mediators)) {
      .group_step3_route_check(steps, if (correction == "auto") "BCH" else correction,
                               missing_predictors,
                               where = "add_outcome() on a multiple-group fit")
      out <- .add_mediation_outcome(fit, outcome, mediators, mediators_expr,
                                    covariates, cov_expr, predictors,
                                    predictors_expr, data, outcome_type, slopes,
                                    variances, correction, steps, se, assignment,
                                    max_iter, missing_predictors, mediator_slopes,
                                    outcome_expr, mediator_type,
                                    group_Z = fit$step1_Y)
      out$step3_call <- match.call()
      return(out)
    }
    # The default correction is the one a lone outcome takes: BCH for a
    # continuous outcome, ML for a categorical one. With `predictors` (or
    # several outcomes) it is the joint model's, ML.
    if (correction == "auto" && steps == 3L && is.null(predictors) &&
        NCOL(outcome) == 1L) {
      o1  <- if (is.data.frame(outcome)) outcome[[1L]]
             else if (is.matrix(outcome)) outcome[, 1L] else outcome
      eng <- suppressMessages(.build_outcome_spec(o1, covariates, outcome_type,
                                                  slopes, cov_expr))$engine
      correction <- if (startsWith(eng, "categorical")) "ML" else "BCH"
      message(sprintf("Using '%s' bias correction (set `correction` to override).",
                      correction))
    }
    .group_step3_route_check(steps, if (correction == "auto") "ML" else correction,
                             missing_predictors,
                             where = "add_outcome() on a multiple-group fit")
    out <- .add_joint_outcome(fit, outcome, covariates, cov_expr, predictors,
                              predictors_expr, data, outcome_type, slopes,
                              variances, correction, corr_set, steps, se,
                              assignment, max_iter, missing_predictors,
                              group_Z = fit$step1_Y)
    out$step3_call <- match.call()
    .note_outcome_se(out, se, se_set)
    return(out)
  }

  if (!is.null(mediators)) {
    out <- .add_mediation_outcome(fit, outcome, mediators, mediators_expr,
                                  covariates, cov_expr, predictors,
                                  predictors_expr, data, outcome_type, slopes,
                                  variances, correction, steps, se, assignment,
                                  max_iter, missing_predictors, mediator_slopes,
                                  outcome_expr, mediator_type)
    out$step3_call <- match.call()
    return(out)
  }

  if (!is.null(predictors)) {
    out <- .add_joint_outcome(fit, outcome, covariates, cov_expr, predictors,
                              predictors_expr, data, outcome_type, slopes,
                              variances, correction, corr_set, steps, se,
                              assignment, max_iter, missing_predictors)
    out$step3_call <- match.call()
    .note_outcome_se(out, se, se_set)
    return(out)
  }

  spec <- .build_outcome_spec(outcome, covariates, outcome_type, slopes,
                              cov_expr)
  spec <- .apply_outcome_variances(spec, variances)

  if (steps == 2L) {
    correction <- "none"
  } else if (correction == "auto") {
    correction <- if (startsWith(spec$engine, "categorical")) "ML" else "BCH"
    message(sprintf("Using '%s' bias correction (set `correction` to override).",
                    correction))
  }

  Y_use <- .align_structural_rows(spec$Y, fit, "outcome")

  out <- .add_structural(fit, Y_use, spec$engine, correction, se, max_iter,
                         assignment = assignment, moderated = spec$moderated,
                         steps = steps, variances = spec$variances,
                         missing_predictors = missing_predictors)
  out$step3_call <- match.call()
  .note_outcome_se(out, se, se_set)
  out
}

# Say so when an outcome's route cannot honour an explicit `se`
# (.note_se_not_honoured(), R/wrapper.R).
.note_outcome_se <- function(fit, se, se_set) {
  if (isTRUE(fit$n_steps == 3L) && identical(fit$correction, "none"))
    .note_se_not_honoured(se, se_set, "none")
  else if (identical(fit$correction, "BCH") && identical(se, "hessian"))
    .note_se_not_honoured(se, se_set, "bch_hessian")
}

# `variances` is a choice for a continuous outcome, with or without covariates.
# A categorical outcome has no residual variance.
.apply_outcome_variances <- function(spec, variances) {
  if (identical(variances, "class_specific") &&
      !spec$engine %in% c("continuous_outcome", "continuous_outcome_adjusted"))
    stop('`variances = "class_specific"` applies to a continuous outcome; ',
         'a categorical one has no variance.', call. = FALSE)
  spec$variances <- variances
  spec
}

# The outcome shapes that can sit beside a class regression in one nested
# structural model: a categorical outcome with class-specific slopes (every
# covariate's) is the class-as-mediator model when the treatment is also a
# predictor, X -> class -> outcome, with X's direct effect differing by class.
.check_joint_outcome_engine <- function(engine) {
  if (!engine %in% c("continuous_outcome", "continuous_outcome_adjusted",
                     "categorical_outcome", "categorical_outcome_adjusted",
                     "categorical_outcome_moderated"))
    stop("This outcome specification is not available alongside ",
         "`predictors`.", call. = FALSE)
  invisible(engine)
}

# The nested structural model of a class regression on `n_pred` columns and
# one block per outcome spec (.build_outcome_spec()), named `predictor`,
# `distal`, `distal2`, ...: the names every reader of a joint fit looks for.
# Its data are the predictors, then each outcome's columns, in that order.
# Shared by the joint step 3 (.add_joint_outcome()) and the one-step
# fit_mixture(predictors =, outcome =).
.joint_outcome_blocks <- function(n_pred, specs) {
  blocks <- list(predictor = list(model = "predict_class", n_columns = n_pred))
  nm     <- c("distal", if (length(specs) > 1L)
    paste0("distal", seq_len(length(specs) - 1L) + 1L))
  for (j in seq_along(specs))
    blocks[[nm[j]]] <- list(model = specs[[j]]$engine,
                            n_columns = ncol(specs[[j]]$Y),
                            moderated = specs[[j]]$moderated,
                            variances = specs[[j]]$variances)
  blocks
}

# add_outcome() with `predictors`: the class-membership regression and every
# distal outcome in one step-3 model. The outcomes are not independent pieces
# here the way they are without predictors -- each one's likelihood carries
# the class probabilities P(k | z) that the predictors now model -- so they are
# estimated together, in one nested structural model: a covariate block
# followed by one block per outcome, all fitted by the same ML-corrected EM.
.add_joint_outcome <- function(fit, outcome, covariates, cov_expr, predictors,
                               predictors_expr, data, outcome_type, slopes,
                               variances, correction, corr_set, steps, se,
                               assignment, max_iter,
                               missing_predictors = "listwise",
                               group_Z = NULL) {
  # The two-step of a multiple-group fit: step 1's item parameters held, the
  # group's effect on the class and the outcome estimated together (route
  # (b), the three-step's model on these fits; DECISIONS "The group two-step
  # with an outcome").
  # The class predictors may include the user's own beside the group.
  if (steps == 2L && is.null(group_Z))
    stop("`predictors` with a distal outcome is available for the three-step (`n_steps = 3`) only.",
         call. = FALSE)
  if (steps == 2L) correction <- "none"
  if (correction == "none" && steps == 3L)
    stop(paste0(
      "`correction = \"none\"` is not yet available when `predictors` and an ",
      "outcome are estimated together; use `correction = \"ML\"` or \"BCH\"."),
      call. = FALSE)
  if (correction == "auto") {
    correction <- "ML"
    message("Using 'ML' bias correction (set `correction` to override).")
  }

  Z <- NULL
  if (!is.null(predictors)) {
    .check_data_form(predictors, data, "predictors")
    if (!is.null(data) && inherits(predictors, "formula") &&
        .formula_has_interaction(predictors)) {
      predictors      <- .covariate_matrix_from_formula(predictors, data, "predictors")
      predictors_expr <- NULL
    } else if (!is.null(data) &&
               (inherits(predictors, "formula") || is.character(predictors))) {
      predictors      <- .columns_from_data(predictors, data, "predictors")
      predictors_expr <- NULL
    }
    Z <- prepare_covariates(
      .as_named_covariates(predictors, predictors_expr, "predictor"))
  }
  n_z <- if (is.null(Z)) 0L else ncol(Z)

  # Several outcomes may be named here. Each is specified exactly as a single
  # add_outcome() call would specify it, and all share `covariates`.
  outs <- if (is.data.frame(outcome)) as.list(outcome)
          else if (is.matrix(outcome))
            stats::setNames(lapply(seq_len(ncol(outcome)), function(j) outcome[, j]),
                            colnames(outcome) %||% paste0("outcome", seq_len(ncol(outcome))))
          else list(outcome)
  specs <- lapply(seq_along(outs), function(j) {
    o <- outs[[j]]
    if (length(outs) > 1L) {
      o <- data.frame(o)
      names(o) <- names(outs)[j]
    }
    s <- .build_outcome_spec(o, covariates, outcome_type, slopes, cov_expr)
    .check_joint_outcome_engine(s$engine)
    # A categorical outcome has no residual variance, so `variances` speaks
    # only to the continuous outcomes among several.
    if (startsWith(s$engine, "categorical") && length(outs) > 1L) {
      s$variances <- "equal"
      s
    } else .apply_outcome_variances(s, variances)
  })

  n_g    <- if (is.null(group_Z)) 0L else ncol(group_Z)
  blocks <- .joint_outcome_blocks(n_z + n_g, specs)
  if (n_g) {
    # A multiple-group fit's group dummies (R/group_step3.R), already one row
    # per case kept, join the class predictors after the user's own; each
    # group gets its own classification table.
    Zp  <- if (n_z) .align_structural_rows(Z, fit, "predictors")
    Out <- .align_structural_rows(
      do.call(.cbind_covariates, lapply(specs, `[[`, "Y")), fit, "outcome")
    Y_use <- .cbind_covariates(Zp, group_Z, Out)
    fit$step3_cn_groups <- .group_index_from_dummies(group_Z)
  } else {
    Y_use <- do.call(.cbind_covariates, c(list(Z), lapply(specs, `[[`, "Y")))
    Y_use <- .align_structural_rows(Y_use, fit, "outcome")
  }
  if (identical(missing_predictors, "fiml")) {
    iz <- seq_len(n_z + n_g)
    Zc <- Y_use[, iz, drop = FALSE]
    attr(Zc, "covariate_terms")  <- .covariate_terms(Y_use)[iz]
    attr(Zc, "covariate_levels") <- attr(Y_use, "covariate_levels")
    .fiml_check_predictors(Zc, correction, steps, NULL)
    # FIML here integrates over the class predictors only; an outcome's own
    # covariate missing would need a model of its own.
    oc <- setdiff(.structural_covariate_cols(blocks, Y_use) %||% integer(0),
                  iz)
    n_oc <- if (length(oc)) sum(!stats::complete.cases(Y_use[, oc, drop = FALSE]))
            else 0L
    if (n_oc > 0L)
      stop(sprintf(paste0(
        "`missing_predictors = \"fiml\"` integrates over the class predictors ",
        "only, and %d case%s miss%s a covariate of the outcome. Drop %s first, ",
        "or use \"listwise\"."), n_oc, if (n_oc == 1L) "" else "s",
        if (n_oc == 1L) "es" else "", if (n_oc == 1L) "it" else "them"),
        call. = FALSE)
  }

  .add_structural(fit, Y_use, blocks, correction, se, max_iter,
                  assignment = assignment, steps = steps,
                  missing_predictors = missing_predictors)
}

# add_outcome() with `mediators`: class -> mediator -> distal outcome(s), one
# step-3 model. A class regression (on `predictors`, or intercept-only, which
# is the class sizes) and one mediation block (R/mediation_path.R) holding the
# mediator, every outcome and their shared covariates, fitted by the ML- or
# BCH-corrected step 3 like any joint model, so the variance of every path and
# of every effect built from them comes from one covariance (`vcov_joint`).
.add_mediation_outcome <- function(fit, outcome, mediators, mediators_expr,
                                   covariates, cov_expr, predictors,
                                   predictors_expr, data, outcome_type, slopes,
                                   variances, correction, steps, se,
                                   assignment, max_iter, missing_predictors,
                                   mediator_slopes, outcome_expr = NULL,
                                   mediator_type = "auto", group_Z = NULL) {
  if (steps == 2L)
    stop("`mediators` is available for the three-step (`n_steps = 3`) only.",
         call. = FALSE)
  if (correction == "none")
    stop("`mediators` needs a corrected step 3: `correction = \"BCH\"` or \"ML\".",
         call. = FALSE)
  if (identical(missing_predictors, "fiml"))
    stop(paste0("`missing_predictors = \"fiml\"` is not yet available with ",
                "`mediators`; a missing mediator or outcome is already kept ",
                "(full-information ML). Use \"listwise\" or \"mean\" for ",
                "the predictors."), call. = FALSE)
  if (!identical(slopes, "pooled"))
    stop(paste0("With `mediators`, the covariates' slopes are pooled across ",
                "classes; use `mediator_slopes` for the mediator's."), call. = FALSE)
  if (correction == "auto") {
    correction <- "BCH"
    message("Using 'BCH' bias correction (set `correction` to override).")
  }

  num_cols <- function(x, expr, what, fallback) {
    if (!is.null(data) && inherits(x, "formula"))
      x <- .columns_from_data(x, data, what)
    if (is.null(dim(x))) {
      nm <- if (!is.null(expr)) .derive_name(expr)
      x  <- stats::setNames(data.frame(x),
                            if (is.null(nm) || !nzchar(nm)) fallback else nm)
    }
    x <- as.data.frame(x, stringsAsFactors = FALSE)
    if (is.null(names(x)) || any(!nzchar(names(x))))
      names(x) <- paste0(fallback, seq_len(ncol(x)))
    x
  }
  M <- num_cols(mediators, mediators_expr, "mediators", "mediator")
  if (anyDuplicated(names(M)))
    stop("Each mediator needs its own name.", call. = FALSE)
  Yo <- num_cols(outcome, outcome_expr, "outcome", "outcome")
  n_rows <- nrow(as.matrix(fit$data))
  if (nrow(M) != n_rows || nrow(Yo) != n_rows)
    stop(sprintf(paste0("`mediators` and `outcome` need one value per case of ",
                        "the fitted model (%d)."), n_rows), call. = FALSE)
  if (any(names(Yo) %in% names(M)))
    stop("A mediator cannot also be an outcome.", call. = FALSE)

  Zc <- if (!is.null(covariates))
    prepare_covariates(.as_named_covariates(covariates, cov_expr, "covariate"))
  if (!is.null(Zc) && nrow(as.matrix(Zc)) != n_rows)
    stop(sprintf("`covariates` need one row per case of the fitted model (%d).",
                 n_rows), call. = FALSE)

  if (!is.null(predictors)) {
    .check_data_form(predictors, data, "predictors")
    if (!is.null(data) && inherits(predictors, "formula") &&
        .formula_has_interaction(predictors)) {
      predictors <- .covariate_matrix_from_formula(predictors, data, "predictors")
      predictors_expr <- NULL
    } else if (!is.null(data) &&
               (inherits(predictors, "formula") || is.character(predictors))) {
      predictors <- .columns_from_data(predictors, data, "predictors")
      predictors_expr <- NULL
    }
    Z <- prepare_covariates(
      .as_named_covariates(predictors, predictors_expr, "predictor"))
  } else if (is.null(group_Z)) {
    # No predictors: the class regression is its intercept alone, which is the
    # class sizes, estimated in step 3 as the correction requires.
    Z <- matrix(1, n_rows, 1L, dimnames = list(NULL, "Intercept"))
  } else Z <- NULL
  if (!is.null(group_Z)) {
    # A multiple-group fit (R/group_step3.R): the group's dummies, one row per
    # case kept, join the class predictors after the user's own, and each
    # group gets its own classification table, as in .add_joint_outcome().
    if (!is.null(Z)) Z <- .align_structural_rows(Z, fit, "predictors")
    Z <- .cbind_covariates(Z, group_Z)
    fit$step3_cn_groups <- .group_index_from_dummies(group_Z)
  }

  # Each variable continuous or binary (recoded 0/1).
  ytype <- switch(outcome_type, categorical = "binary", continuous = "continuous",
                  "auto")
  mts <- lapply(seq_along(M), function(p)
    .mediation_var(M[[p]], names(M)[p], mediator_type, "mediators"))
  yt <- lapply(seq_along(Yo), function(j)
    .mediation_var(Yo[[j]], names(Yo)[j], ytype, "outcome"))
  mbin <- vapply(mts, `[[`, "", "type") == "binary"
  reordered <- FALSE
  if (ncol(M) > 1L && any(mbin)) {
    if (all(mbin))
      stop(paste0("With several mediators, at least one must be continuous for ",
                  "now (all of ", paste(names(M), collapse = ", "), " are binary)."),
           call. = FALSE)
    if (sum(mbin) > 4L)
      stop(sprintf("At most four binary mediators can be fitted together (%d given).",
                   sum(mbin)), call. = FALSE)
    # The block takes the binary mediators first (R/mediation_mglm.R): each
    # continuous mediator is regressed on them, so the association between a
    # binary and a continuous mediator is estimated, not assumed away.
    ord <- c(which(mbin), which(!mbin))
    reordered <- !identical(ord, seq_along(ord))
    M <- M[ord]; mts <- mts[ord]; mbin <- mbin[ord]
  }
  types <- c(vapply(mts, `[[`, "", "type"), vapply(yt, `[[`, "", "type"))
  if (identical(variances, "class_specific") && any(types == "binary"))
    stop(paste0("`variances = \"class_specific\"` with `mediators` needs every ",
                "mediator and outcome continuous for now (binary: ",
                paste(c(names(M), names(Yo))[types == "binary"], collapse = ", "),
                ")."), call. = FALSE)
  if (ncol(M) > 1L && any(types[-seq_len(ncol(M))] == "binary")) {
    # A missing continuous mediator is integrated over by a grid of points per
    # missing mediator (R/mediation_mglm.R); with a binary outcome observed,
    # four or more missing at once would need too many points. A missing
    # binary mediator is summed over its two values and costs no grid.
    yb <- types[-seq_len(ncol(M))] == "binary"
    nmis <- rowSums(is.na(as.matrix(M)[, !mbin, drop = FALSE]))
    hasb <- rowSums(!is.na(as.matrix(Yo)[, yb, drop = FALSE])) > 0
    if (any(nmis > 3L & hasb))
      stop(sprintf(paste0("%d case(s) miss more than three continuous mediators but ",
                          "have a binary outcome; that integral is not supported. ",
                          "Drop those cases or fit fewer mediators."),
                   sum(nmis > 3L & hasb)), call. = FALSE)
  }
  if (ncol(M) > 1L) {
    # Two copies of one mediator (or one a rescaling of the other) leave the
    # mediators' covariance singular: no split between them exists.
    R <- suppressWarnings(stats::cor(as.matrix(M), use = "pairwise.complete.obs"))
    R[is.na(R)] <- 0; diag(R) <- 0
    if (any(abs(R) > 1 - 1e-8)) {
      ij <- which(abs(R) > 1 - 1e-8, arr.ind = TRUE)[1L, ]
      stop(sprintf(paste0("Mediators %s and %s are perfectly correlated, so their ",
                          "effects cannot be told apart. Keep one."),
                   names(M)[ij[2L]], names(M)[ij[1L]]), call. = FALSE)
    }
  }
  auto_bin <- c(mediator_type == "auto" & vapply(mts, `[[`, "", "type") == "binary",
                ytype == "auto" & vapply(yt, `[[`, "", "type") == "binary")
  if (any(auto_bin))
    message(sprintf(paste0("Treated as binary: %s (set `mediator_type` or ",
                           "`outcome_type` to override)."),
                    paste(c(names(M), names(Yo))[auto_bin], collapse = ", ")))
  dep <- cbind(do.call(cbind, lapply(mts, `[[`, "x")),
               do.call(cbind, lapply(yt, `[[`, "x")))
  colnames(dep) <- c(names(M), names(Yo))
  n_z <- if (is.null(Zc)) 0L else ncol(as.matrix(Zc))
  blocks <- list(
    predictor = list(model = "predict_class", n_columns = ncol(Z),
                     intercept = !is.null(predictors) || !is.null(group_Z)),
    mediation = list(model = "mediation_path", n_columns = ncol(dep) + n_z,
                     n_outcomes = ncol(Yo), n_mediators = ncol(M),
                     mediator_slopes = mediator_slopes, variances = variances,
                     types = ifelse(types == "binary", "binary", "gaussian")))
  Y_use <- .cbind_covariates(Z, dep, Zc)
  Y_use <- .align_structural_rows(Y_use, fit, "outcome")

  out <- .add_structural(fit, Y_use, blocks, correction, se, max_iter,
                         assignment = assignment, steps = steps,
                         missing_predictors = missing_predictors)
  mp <- out$sm$models$mediation
  mp$mediators_reordered <- reordered
  mp$names <- list(mediator = names(M), outcomes = names(Yo),
                   covariates = if (n_z) colnames(as.matrix(Zc)) else character(0))
  # The covariate means of the step-3 sample, at which the effects are
  # evaluated (mediation_effects()).
  keep <- out$struct_keep %||% rep(TRUE, n_rows)
  w <- (out$sample_weights %||% rep(1, n_rows)) * keep
  Zf <- if (n_z) complete_covariates(as.matrix(Zc))
  mp$zbar <- if (n_z) colSums(Zf * w) / sum(w) else numeric(0)
  # The step-3 sample's covariates and weights, over which
  # mediation_effects(covariates_at = "average") averages.
  mp$zsample <- list(Z = if (n_z) Zf[w > 0, , drop = FALSE]
                         else matrix(0, sum(w > 0), 0L),
                     w = w[w > 0])
  mp$coding <- c(lapply(mts, `[[`, "coding"), lapply(yt, `[[`, "coding"))
  names(mp$coding) <- c(names(M), names(Yo))
  out$sm$models$mediation <- mp
  out
}

# One mediator or outcome of a mediation model: its type ("continuous" or
# "binary") and its values, a binary one recoded 0/1 (1 = the larger value,
# TRUE, or the second factor level), with the coding kept for the printout.
.mediation_var <- function(x, name, type, what) {
  if (is.character(x)) x <- factor(x)
  vals <- if (is.factor(x)) levels(droplevels(x)) else sort(unique(x[!is.na(x)]))
  if (type == "auto")
    type <- if (is.factor(x) || is.logical(x) || length(vals) == 2L) "binary"
            else "continuous"
  if (type == "continuous") {
    if (!is.numeric(x) || is.factor(x))
      stop(sprintf("`%s` %s must be numeric to be continuous.", what, name),
           call. = FALSE)
    return(list(type = "continuous", x = as.numeric(x), coding = NULL))
  }
  if (length(vals) > 2L)
    stop(sprintf(paste0("`%s` %s has %d categories; a mediator or outcome ",
                        "here is continuous or binary (two categories)."),
                 what, name, length(vals)), call. = FALSE)
  if (length(vals) < 2L)
    stop(sprintf("`%s` %s takes one value only.", what, name), call. = FALSE)
  v <- if (is.factor(x)) as.integer(droplevels(x)) - 1L
       else as.numeric(x == vals[2L])
  list(type = "binary", x = as.numeric(v),
       coding = stats::setNames(as.character(vals), c("0", "1")))
}

