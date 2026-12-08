# ==============================================================================
# A three-step class regression on a step 1 with direct effects on the items
# ==============================================================================
#
# When a covariate acts on some items directly in step 1 (`predictors_items`,
# differential item functioning), the classification error of step 2 depends
# on that covariate: a case of class t is assigned to class s with a
# probability that differs between the covariate's values. Vermunt & Magidson
# (2021) give the three steps that keep the correction right:
#
#   1. the measurement model includes the covariate's direct effects AND its
#      effect on the class (covariates without direct effects stay out);
#   2. the posteriors of that step 1, P(X | y, z), are the assignments;
#   3. the class regression includes the covariate, and the classification
#      error correction uses one table per value of it, P(W | X, Z = z).
#
# Clouth, Pauws & Vermunt (2023) apply this to the average effect of a
# treatment on class membership (R/causal_class.R), where the treatment is the
# covariate with direct effects. Both halves are needed: a step 1 without the
# covariate on the class (its direct effects then absorb part of the class
# difference) is biased whichever table step 3 uses, and so is the pooled
# table after a correct step 1. On 200,000-case simulations under their
# design, the pair recovered the effect within .01 and every other pairing
# missed by .03 to .40.
#
# Here, a one-step fit_mixture() fit whose `predictors` are all among its
# `predictors_items` covariates is accepted as step 1 by add_covariates(): its
# class regression is kept as `step1_sm` (on `step1_Y`), the E-step of step 2
# reads it (.step1_e(), R/step3_variance.R), and the corrected standard
# errors move it with the measurement model (.step1_pack()). The table per
# group is `model_state$step3_cn_groups`, the group of every case, which
# fit_ml() turns into one table per group (.cn_grouped()).
#
# References
#   Vermunt, J. K., & Magidson, J. (2021). How to perform three-step latent
#     class analysis in the presence of measurement non-invariance or
#     differential item functioning. Structural Equation Modeling, 28(3),
#     356-364.
#   Clouth, F. J., Pauws, S., & Vermunt, J. K. (2023). Three-step latent
#     class analysis with inverse propensity weighting in the presence of
#     differential item functioning. Structural Equation Modeling, 30(5),
#     737-748.

# Is `fit` a step 1 in Vermunt & Magidson's form: one step, direct effects on
# the items, and a lone class regression on covariates that all have direct
# effects?
.step1_classreg <- function(fit) {
  if (is.null(fit$sm) || !isTRUE(fit$n_steps == 1)) return(FALSE)
  sm <- fit$sm
  if (!inherits(sm, "covariate") || inherits(sm, "nested") ||
      !is.null(sm$covariate_target) || is.null(fit$Y)) return(FALSE)
  cols <- colnames(fit$Y)
  if (!length(cols)) return(FALSE)
  if (.is_dif(fit$mm)) return(all(cols %in% fit$mm$dif$covariates))
  # A one-step multiple-group fit whose only class predictor is the group
  # (R/group_step3.R).
  .group_predicts_class(fit) && all(startsWith(cols, "group:"))
}

# Does a multiple-group fit enter its group as a class predictor?
.group_predicts_class <- function(fit) {
  !is.null(fit$group_effects) && fit$group_effects %in% c("both", "prevalence") &&
    !inherits(fit$sm, "group_prevalence")
}

# Turn such a fit into the step 1 of a three-step: its class regression moves
# to `step1_sm` / `step1_Y`, its posteriors (which already condition on the
# covariates) stay as they are.
.as_classreg_step1 <- function(fit) {
  fit$step1_metrics <- .step1_metrics(
    fit, n_params = n_parameters(fit$mm) + n_parameters(fit$sm))
  fit$step1_sm <- fit$sm
  fit$step1_Y  <- fit$Y
  fit$sm <- NULL
  fit
}

# The group of every case for a table per group, or NULL for the one table.
# `Y` is step 3's predictor matrix, row-aligned with `fit`.
.dif_step3_groups <- function(fit, Y, causal, correction, steps,
                              missing_predictors, target_class) {
  classreg <- !is.null(fit$step1_sm)
  if (classreg && (steps != 3L || !identical(correction, "ML")))
    stop("A step 1 that regresses the classes on its direct-effect covariates ",
         "is available with the ML three-step only (`n_steps = 3`, ",
         "`correction = \"ML\"`).", call. = FALSE)
  if (!.is_dif(fit$mm)) return(NULL)
  covs <- fit$mm$dif$covariates
  Zd   <- fit$mm$dif$Z
  # A step-1 covariate is in step 3 when the step-3 columns carrying its name
  # (itself, or its dummies `name.level` once read as groups) determine it:
  # one value of it within every pattern of those columns.
  same <- function(v) {
    cols <- colnames(Y)[colnames(Y) == v | startsWith(colnames(Y), paste0(v, "."))]
    if (!length(cols)) return(FALSE)
    key <- .pattern_index(Y[, cols, drop = FALSE])$idx
    all(tapply(Zd[, v], key, function(x) all(x == x[1L])))
  }
  hit <- covs[vapply(covs, same, TRUE)]
  if (!length(hit)) {
    message(sprintf(paste0(
      "Step 1 lets %s act on the items directly but step 3 does not include ",
      "it, so its classification table is pooled over it. Vermunt and ",
      "Magidson (2021) include such covariates in step 3."),
      paste0("`", covs, "`", collapse = ", ")))
    return(NULL)
  }
  if (!classreg) {
    msg <- sprintf(paste0(
      "%s acts on the items in step 1 but does not predict the classes there, ",
      "so its effect in step 3 is biased. Refit step 1 with `predictors = ~ %s` ",
      "beside `predictors_items`; step 3 then corrects with a table per group."),
      paste0("`", hit, "`", collapse = ", "), paste(hit, collapse = " + "))
    if (causal) stop(msg, call. = FALSE)
    warning(msg, call. = FALSE)
    return(NULL)
  }
  # FIML integrates a missing predictor through its case's own table
  # (.fiml_eval()); the step-1 covariate itself is complete (step 1 used it).
  if (!is.null(target_class))
    stop("A classification table per group is not available yet with ",
         "`target_class`.", call. = FALSE)
  .pattern_index(Zd[, hit, drop = FALSE])$idx
}
