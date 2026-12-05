# ==============================================================================
# The three-step class regression on a multiple-group fit
# ==============================================================================
#
# A multiple-group fit whose group predicts the classes (`group_effects`
# "both" or "prevalence") is a three-step fit by default: step 1 the
# measurement model, step 3 the classes regressed on the group's dummies (and
# on any `predictors`). Step 2's classification error then differs by group
# whenever the measurement model does, and the correction has to follow it.
# The same three steps as for direct effects on the items (R/dif_step3.R;
# Vermunt & Magidson, 2021) keep it right:
#
#   1. step 1 regresses the classes on the group, so each group's posteriors
#      use that group's class sizes (with a measurement model that differs by
#      group, step 1 with pooled class sizes misplaces the classes
#      themselves);
#   2. the posteriors of that step 1 are the assignments;
#   3. the class regression includes the group, and the correction uses one
#      classification table per group.
#
# On four 200,000-case simulations the pair recovered every group's class
# shares within .006-.022; step 1 with pooled class sizes and one pooled
# table missed by .25-.29 when the items differed by group, and was right
# only when they did not.
#
# Step 1 is therefore the one-step group model, run inside the three-step
# fit (.group_classreg_step1()), and its class regression is kept as
# `step1_sm` on `step1_Y`, the group's dummies, exactly as add_covariates()
# keeps a direct-effects step 1 (.as_classreg_step1()). Step 3 is fit_ml()
# with `step3_cn_groups`, the group of every case.
#
# References
#   Vermunt, J. K., & Magidson, J. (2021). How to perform three-step latent
#     class analysis in the presence of measurement non-invariance or
#     differential item functioning. Structural Equation Modeling, 28(3),
#     356-364.

# The group of every row from its treatment dummies (`group:<level>` columns,
# first level the reference).
.group_index_from_dummies <- function(Yg) {
  Yg <- as.matrix(Yg)
  1L + as.integer(Yg %*% seq_len(ncol(Yg)))
}

# The columns of a structural Y that carry the group.
.group_cols <- function(Y) {
  cn <- colnames(Y)
  if (is.null(cn)) return(character(0))
  cn[startsWith(cn, "group:")]
}

# Step 1 of a group fit: the measurement model with the classes regressed on
# the group (`cols`, columns of Y), fitted in one step on the pattern table.
# Returns the state ready for .apply_structural_steps(): measurement model,
# posteriors conditional on the group, `step1_sm`/`step1_Y`, `step1_metrics`
# and the case groups; `sm` is the unfitted step-3 regression.
.group_classreg_step1 <- function(model_state, X, Y, cols, n_init, max_iter,
                                  random_state, refine, warm_start, n_cores) {
  Yg <- Y[, cols, drop = FALSE]
  attr(Yg, "covariate_terms") <- NULL
  s1 <- model_state
  s1$n_steps <- 1L
  coll <- .collapse_patterns(s1, X, Yg)
  X_em <- if (is.null(coll)) X else coll$X
  Y_em <- if (is.null(coll) || is.null(coll$Y)) Yg else coll$Y
  if (!is.null(coll)) s1$sample_weights <- coll$w
  s1 <- fit_em(s1, X_em, Y_em, n_init, max_iter, random_state, refine = refine,
               warm_start = warm_start, n_cores = n_cores)
  s1 <- .expand_patterns(s1, coll, X, Yg)

  out <- s1
  out$n_steps  <- model_state$n_steps
  out$sm       <- model_state$sm
  out$step1_metrics <- .step1_metrics(
    s1, n_params = n_parameters(s1$mm) + n_parameters(s1$sm))
  out$step1_sm <- s1$sm
  out$step1_Y  <- Yg
  out$step3_cn_groups <- .group_index_from_dummies(Yg)
  out
}

# Which step-3 routes a group fit's step 1 supports. The table per group is
# built for the ML and BCH three-steps (.bch_weights() inverts one per
# group). The two-step needs no table: it holds the measurement model fixed
# and fits the class regression, the group's dummies included, on the full
# likelihood, so with the group alone it returns step 1's own regression.
# FIML predictors wait.
.group_step3_route_check <- function(steps, correction, missing_predictors,
                                     where = "fit_mixture(group = )") {
  if (identical(missing_predictors, "fiml"))
    stop(sprintf(paste0(
      "%s with the group predicting the classes: `missing_predictors = ",
      "\"fiml\"` is not available with it yet (the three-step corrects with ",
      "a classification table per group, which FIML does not use yet). Use ",
      "\"listwise\" or \"mean\"."), where), call. = FALSE)
  if (steps == 2L || correction %in% c("ML", "BCH")) return(invisible(TRUE))
  stop(sprintf(paste0(
    "%s with the group predicting the classes is estimated with the ",
    "three-step (`correction = \"ML\"` or \"BCH\"), which corrects with a ",
    "classification table per group, or the two-step (`n_steps = 2`). ",
    "`correction = \"%s\"` is not available with it yet."),
    where, correction), call. = FALSE)
}
