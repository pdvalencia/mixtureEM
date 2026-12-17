# ==============================================================================
# Two latent class variables in one model
# ==============================================================================
#
# A loglinear model with two latent class variables (Hagenaars 1993): `x`,
# measured by its own items, and `y`, measured by its own, with the
# association written as a multinomial logit of `y` on `x`. That regression
# is exactly a two-occasion LTA's by-origin transition regression, so the fit
# rides fit_lta(): occasion 1 carries x's items, occasion 2 y's, each padded
# with all-NA columns to the longer list, measurement free by occasion, a
# smaller `y` written as a padded status whose destination column is
# forbidden, and a smaller `x` as a padded status no case starts in. The
# padding is bookkeeping only and must not reach the user: its
# parameters touch no data, so they are taken out of the count (and every
# criterion built on it), and the report speaks of `x` and `y`, never of
# occasions or transitions.

#' Fit a model with two associated latent class variables
#'
#' @description
#' Asks whether two latent class variables are related, and how. Each is
#' measured by its own items: `x` with `n_x` classes and `y` with `n_y`
#' classes, for example types of parenting and types of child behaviour.
#' The link is a multinomial logistic regression of `y` on `x` (Hagenaars,
#' 1993), and covariates can predict either variable.
#'
#' @param x_items,y_items The items measuring each latent variable, one row
#'   per case, the same cases in the same order. Missing values are allowed.
#' @param n_x,n_y Number of classes of each variable.
#' @param measurement_x,measurement_y `"binary"` (items coded 0/1),
#'   `"ordinal"` (ordered categories coded from 0 or from 1) or
#'   `"continuous"` (a mean and a variance for each item in each class). See
#'   "Item types".
#' @param predictors_x,predictors_y A data frame of covariates predicting
#'   `x` or `y` class membership, or `NULL`.
#' @param y_effects How each covariate in `predictors_y` acts: `"common"`
#'   (the default; one slope per `y` class), `"by_x"` (a slope per `x` class,
#'   so `x` moderates the covariate's effect), or a named vector such as
#'   `c(female = "by_x")`, the unnamed covariates acting in common.
#' @param association `"free"` (the default) estimates the association;
#'   `"none"` holds the two variables independent given the covariates. See
#'   "Testing the association".
#' @param predictors_items Direct effects of covariates on items (uniform
#'   differential item functioning): a named list, item name = a data frame
#'   of the covariates acting on that item, e.g.
#'   `list(a3 = data.frame(female))`. See "Covariates on the items".
#' @param n_steps `1` (the default) fits everything at once; `2` fits each
#'   variable's measurement model first and holds it fixed. See "The
#'   two-step estimator".
#' @param step1 With `n_steps = 2`, a step 1 already fitted, so that several
#'   structural models share one measurement model: a previous two-step fit
#'   of the same items, or `list(x = , y = )`, two [`fit_mixture()`] fits.
#'   `NULL` (the default) fits step 1.
#' @param smoothing,bayes_constants,n_init,random_state,n_cores,se
#'   As in [`fit_lta()`].
#' @param ... Further arguments passed to [`fit_lta()`], such as `weights`,
#'   and `residual_associations` (see "Residual associations").
#' @param standard_errors Old name of `se`; still accepted.
#'
#' @return An object of class `joint_classes` (inheriting from `lta_model`, so
#'   [`lr_test()`] and the information criteria apply), with `n_x`, `n_y`,
#'   `association` (from [`joint_coefficients()`]), `joint` (the `n_x` by
#'   `n_y` joint class probabilities) and `conditional` (P(y | x), rows
#'   summing to one). [`joint_probabilities()`] adds standard errors.
#'
#' @section Reading the association:
#' The coefficients are log-odds against the last class of each variable.
#' The intercept of `y` class j is its log-odds against the last `y` class
#' among members of the last `x` class. The coefficient of `x` class k is how
#' much belonging to `x` class k changes that log-odds. The printout also
#' gives the joint class probabilities and the probability of each `y` class
#' within each `x` class, which are usually the easier reading.
#'
#' @section Testing the association:
#' `association = "none"` fits the same model with the two variables
#' independent given the covariates. `lr_test(fit_none, fit_free)` then asks
#' whether the two class variables are related at all, on
#' \eqn{(K_{x} - 1)(K_{y} - 1)}{(n_x - 1)(n_y - 1)} degrees of freedom.
#' Without covariates the restricted model is the two separate latent class
#' analyses. The next test in the same sequence is whether a covariate acts
#' on `y` differently by `x` class (`y_effects = "by_x"` against
#' `"common"`). `"by_x"` needs the association, so `association = "none"`
#' refuses it.
#'
#' @section Item types:
#' A binary side and an ordinal side are fitted together as ordinal items,
#' which for a two-category item is the same model. A continuous side may
#' sit beside a continuous, binary or ordinal one, and each side keeps its
#' own item model. Under the default priors a continuous item's variances
#' carry the prior described under `bayes_constants` in [`fit_mixture()`],
#' which keeps a class from collapsing onto a single value of an item.
#'
#' @section Covariates on the items:
#' Each slope in `predictors_items` is one proportional-odds shift of the
#' item's response, the same in every class; a binary item takes it on the
#' logit of its second category. Items are named by the column names of
#' `x_items` and `y_items`, which must then be unique across the two.
#' Binary and ordinal items only, and the covariate patterns are limited as
#' in [`fit_lta()`]. A covariate with a direct effect on an item should
#' normally also predict the classes (`predictors_x`, `predictors_y`); with
#' `n_steps = 2` step 1 does this itself.
#'
#' @section The two-step estimator:
#' With `n_steps = 2` (Bakk & Kuha, 2018), step 1 fits each variable's
#' measurement model on its own, as two separate latent class analyses, and
#' step 2 holds those item parameters fixed while it estimates the
#' association and the covariate effects. The classes then mean the same
#' thing in every structural model you compare, and the standard errors
#' include step 1's uncertainty. With `predictors_items`, step 1 also
#' regresses each variable on those covariates, and step 2 holds the item
#' slopes fixed with the rest of the measurement model.
#'
#' The fit keeps step 1 as `step1`, which is the restricted model of a test
#' of every structural parameter at once. Two two-step fits are compared by
#' [`lr_test()`] only when they share step 1, so fit them with the same
#' `random_state` or pass the same `step1`. A previous fit passed as `step1`
#' is reused as it stands; two [`fit_mixture()`] fits (each variable's
#' classes regressed on the item-covariates, with the same item slopes) are
#' continued from.
#'
#' Step 1 is searched as its two latent class analyses, each with its own
#' `n_init` random starts, and then continued as one model from their
#' solution. Arguments passed in `...` (such as `weights`) make it search
#' as one model instead.
#'
#' @section Residual associations:
#' Two items can share more than their classes explain: the same question
#' asked of the two variables, or two tasks answered in one interview.
#' `residual_associations` (passed in `...`) names such pairs by item, and
#' each pair gets one coefficient, its log odds ratio given the classes, the
#' same in every pair of classes (a product of the codes for ordinal items).
#' A pair may sit within one variable or across the two, and comes in two
#' forms (Hagenaars, 1988):
#' * `"a with b"` (or `c("a", "b")`): symmetric, one loglinear table for the
#'   pair. Across the variables, the reported probabilities of `a` then
#'   depend a little on the `y` class too.
#' * `"a -> b"`: directed, an `x` item and a `y` item (either way round).
#'   `a` depends on its own class only and `b`'s logit takes `a` as a
#'   predictor. Within one variable the two forms are the same model.
#'
#' Give several pairs as a list; an item in a directed pair cannot be in
#' another pair. Missing items are summed out, under the assumption that
#' they are missing at random. The fit is a `joint_assoc` object
#' ([lta_assoc-methods]) with `joint`, `conditional`, `associations` and
#' `item_probs`; [`absolute_fit()`] (complete data), [`lr_test()`] and the
#' information criteria apply. It needs binary or ordinal items and
#' `n_x = n_y`. Not supported with it: covariates of any kind,
#' `n_steps = 2` and `association = "none"`.
#'
#' @references
#' Hagenaars, J. A. (1988). Latent structure models with direct effects
#' between indicators: Local dependence models. *Sociological Methods &
#' Research*, 16(3), 379-405. \doi{10.1177/0049124188016003002}
#'
#' Bakk, Z., & Kuha, J. (2018). Two-step estimation of models between latent
#' classes and external variables. *Psychometrika*, 83(4), 871-892.
#' \doi{10.1007/s11336-017-9592-7}
#'
#' Hagenaars, J. A. (1993). *Loglinear Models with Latent Variables*. Sage.
#'
#' @examples
#' \donttest{
#' # Simulated data: two class variables, each measured by four yes/no
#' # items. Members of x class 1 are mostly in y class 1.
#' set.seed(1)
#' n  <- 600
#' cx <- sample(1:2, n, TRUE)
#' cy <- ifelse(runif(n) < ifelse(cx == 1, 0.8, 0.2), 1L, 2L)
#' A  <- sapply(1:4, function(j) rbinom(n, 1, ifelse(cx == 1, 0.85, 0.15)))
#' S  <- sapply(1:4, function(j) rbinom(n, 1, ifelse(cy == 1, 0.85, 0.15)))
#' fit <- fit_joint_classes(A, S, n_x = 2, n_y = 2, n_init = 5,
#'                          random_state = 1)
#' fit   # the association, then P(x, y) and P(y | x)
#'
#' # Are the two class variables related at all? Remove the link and test.
#' fit0 <- fit_joint_classes(A, S, n_x = 2, n_y = 2, association = "none",
#'                           n_init = 5, random_state = 1)
#' lr_test(fit0, fit)
#' }
#' @export
fit_joint_classes <- function(x_items, y_items,
                              n_x = 2, n_y = 2,
                              measurement_x = c("binary", "ordinal", "continuous"),
                              measurement_y = c("binary", "ordinal", "continuous"),
                              predictors_x = NULL,
                              predictors_y = NULL,
                              y_effects = "common",
                              association = c("free", "none"),
                              predictors_items = NULL,
                              n_steps = 1,
                              step1 = NULL,
                              smoothing = 1.0,
                              bayes_constants = NULL,
                              n_init = 20,
                              random_state = NULL,
                              n_cores = .default_n_cores(),
                              se = TRUE,
                              ...,
                              standard_errors = NULL) {
  standard_errors <- .lta_se_arg(.arg_alias(se, standard_errors, !missing(se),
                                            "se", "standard_errors"))
  measurement_x <- match.arg(measurement_x)
  measurement_y <- match.arg(measurement_y)
  association <- match.arg(association)
  .joint_check_dots(...names(), ...length())
  n_steps <- as.integer(n_steps)[1L]
  if (is.na(n_steps) || !(n_steps %in% 1:2))
    stop("`n_steps` must be 1 or 2.", call. = FALSE)
  A <- as.matrix(x_items); S <- as.matrix(y_items)
  if (nrow(A) != nrow(S))
    stop("`x_items` and `y_items` must have the same number of rows.",
         call. = FALSE)
  n_x <- as.integer(n_x); n_y <- as.integer(n_y)
  if (n_x < 2L || n_y < 2L)
    stop("`n_x` and `n_y` must each be at least 2.", call. = FALSE)

  dif <- !is.null(predictors_items)
  if (dif) {
    if (!is.list(predictors_items) || is.data.frame(predictors_items))
      stop("`predictors_items` must be a named list, item name = the ",
           "covariates acting on that item, e.g. list(a3 = data.frame(female)).",
           call. = FALSE)
    nm <- c(colnames(A), colnames(S))
    if (length(nm) != ncol(A) + ncol(S) || anyDuplicated(nm) || any(!nzchar(nm)))
      stop("`predictors_items` names items, so `x_items` and `y_items` need ",
           "column names, unique across the two.", call. = FALSE)
  }
  # Continuous items: a mean and a variance per class. Both sides continuous
  # is one Gaussian block. A continuous side beside a binary or ordinal one
  # keeps each side's own family: the occasion model is a mixed block, the
  # `x` items in one sub-model and the `y` items in the other.
  cont <- c(measurement_x, measurement_y) == "continuous"
  mixed <- any(cont) && !all(cont)
  continuous <- all(cont)
  if (any(cont) && dif)
    stop("`predictors_items` (direct effects on items) is available for ",
         "binary and ordinal items only.", call. = FALSE)
  # A direct item effect is a proportional-odds shift, so DIF fits every item
  # as ordinal; a binary item is the two-category case of the same model.
  ordinal <- dif || "ordinal" %in% c(measurement_x, measurement_y)
  meas <- if (continuous) "continuous" else if (ordinal) "ordinal" else "binary"
  # Each side's family, as the two LCAs of step 1 are fitted.
  meas_xy <- if (mixed) c(measurement_x, measurement_y) else c(meas, meas)
  # The ordinal emission reads categories from 1; a 0/1 item becomes 1/2,
  # the same two-category model. A binary side of a mixed pair is read as
  # 0/1, so a 1/2 item comes down by one.
  up <- function(M) apply(M, 2, function(x)
    if (isTRUE(min(x, na.rm = TRUE) == 0)) x + 1 else x)
  down <- function(M) apply(M, 2, function(x)
    if (all(x[!is.na(x)] %in% 1:2)) x - 1 else x)
  side <- function(M, ms) if (ms == "ordinal") up(M)
                          else if (ms == "binary" && mixed) down(M) else M
  A <- side(A, meas_xy[1]); S <- side(S, meas_xy[2])

  # Residual associations (R/lta_associations.R): the K_x x K_y cells summed
  # over exactly, each linked set one table given the cell.
  dots <- list(...)
  if (!is.null(dots$residual_associations)) {
    bad <- c("different n_x and n_y" = n_x != n_y,
             "predictors_x or predictors_y" = !is.null(predictors_x) ||
               !is.null(predictors_y),
             "predictors_items" = dif,
             "n_steps = 2" = n_steps == 2L,
             "association = \"none\"" = association == "none",
             "continuous items" = any(cont))
    if (any(bad))
      stop("`residual_associations` is not available yet together with ",
           paste(names(bad)[bad], collapse = ", "), ". It fits two latent ",
           "variables with the same number of classes on binary or ordinal ",
           "items.", call. = FALSE)
    dots$residual_associations <- NULL
    return(.joint_ca_fit(A, S, n_x, meas, list(...)$residual_associations,
                         smoothing, bayes_constants, n_init, random_state,
                         n_cores, standard_errors, dots))
  }
  # A mixed pair's measurement, as fit_lta() takes a mixed block: the `x`
  # items' sub-model first, then the `y` items'.
  # An ordinal side carries its category counts.
  if (mixed) {
    block <- function(M, ms) {
      b <- list(model = ms, n_columns = ncol(M))
      if (ms == "ordinal") b$cats <- as.integer(apply(M, 2, max, na.rm = TRUE))
      b
    }
    meas <- stats::setNames(list(block(A, meas_xy[1]), block(S, meas_xy[2])),
                            meas_xy)
  }
  Ja <- ncol(A); Js <- ncol(S); J <- max(Ja, Js); K <- max(n_x, n_y)
  # Paired: occasion t carries one variable's items, padded to the longer
  # list, measurement free by occasion. Stacked: each occasion carries every
  # item, the other variable's all missing, and the measurement is held equal
  # across occasions: each item is observed at one occasion only, so the
  # equality restricts nothing, and an item is one column of one item list --
  # which is what an item slope is defined on. Same likelihood either way.
  # Stacked is needed with DIF, and wherever two paired items differ in their
  # number of categories: the ordinal emission gives each column position one
  # category count, so a binary item paired with a three-category one would
  # carry an empty third category, its thresholds counted as parameters and
  # priced by the prior.
  n_cat <- function(M) apply(M, 2, function(x)
    if (all(is.na(x))) NA_real_ else max(x, na.rm = TRUE))
  m <- min(Ja, Js)
  # Continuous items are stacked whenever the two lists differ in length: a
  # padded continuous column has no observed spread, and the variance prior
  # is scaled by each item's spread.
  # A mixed pair is always stacked: each occasion holds both sub-models.
  stacked <- dif || mixed || (ordinal &&
    any(n_cat(A)[seq_len(m)] != n_cat(S)[seq_len(m)], na.rm = TRUE)) ||
    (continuous && Ja != Js)
  if (stacked) {
    na <- function(M) matrix(NA_real_, nrow(M), ncol(M))
    X <- cbind(A, na(S), na(A), S)
  } else {
    pad <- function(M) cbind(M, matrix(NA_real_, nrow(M), J - ncol(M)))
    X <- cbind(pad(A), pad(S))
  }

  # A smaller `y`: its padded classes are destinations no origin may move
  # into. A smaller `x`: its padded classes are statuses no case starts in
  # (`.initial_statuses`), so the moves out of them are never read; without
  # a transition regression each such row is closed to every destination but
  # one, which leaves it no free parameter. With a regression, or with no
  # association (one row for every origin), the engine leaves them out itself.
  forb <- NULL
  if (n_y < K) { forb <- matrix(FALSE, K, K); forb[, (n_y + 1L):K] <- TRUE }
  if (n_x < K && is.null(predictors_y) && association == "free") {
    forb <- matrix(FALSE, K, K); forb[(n_x + 1L):K, -K] <- TRUE
  }

  effects <- "common"
  if (!is.null(predictors_y)) {
    predictors_y <- as.data.frame(predictors_y)
    effects <- .joint_y_effects(y_effects, names(predictors_y))
  }
  # With no association there is no `x` class for a covariate's effect on
  # `y` to differ by: the model is the transition-free fit, whose design for
  # `y` has no origin in it (.lta_tau_design()).
  none <- association == "none"
  if (none && !identical(effects, "common"))
    stop("`y_effects = \"by_x\"` lets a covariate's effect on `y` differ ",
         "by `x` class, which needs the association; with `association = ",
         "\"none\"` every covariate acts in common.", call. = FALSE)
  # Without any covariate the no-association model is exactly the two-step's
  # step 1, the two separate latent class analyses, and step 2 has nothing to
  # estimate that step 1 did not: the one-step fit is the two-step estimate.
  # It is fitted once, with the search a two-step's step 1 runs, so its
  # measurement block is the one a two-step fit with the same `random_state`
  # holds fixed.
  structural <- !is.null(predictors_x) || !is.null(predictors_y) || dif
  redirect <- none && n_steps == 2L && !structural

  # Step 1, as two LCAs or handed over (.joint_fit_lcas(), .joint_step1_arg()).
  # Arguments for fit_lta() that the LCAs would not see (`weights` and the
  # rest of `...`) keep the joint search.
  if (!is.null(step1) && n_steps != 2L)
    stop("`step1` is the measurement model a two-step fit holds fixed; it ",
         "needs `n_steps = 2`.", call. = FALSE)
  s1_fit <- NULL; writer <- NULL
  Zi <- if (dif) .lta_dif_spec(predictors_items, NULL, names(predictors_items),
                               nrow(A))$Z
  # What step 1 is a fit of: the items, and the item slopes it carries.
  key <- list(items = c(.joint_item_key(A), .joint_item_key(S)),
              dif = if (dif) list(sort(names(predictors_items)),
                                  colSums(Zi, na.rm = TRUE)))
  if (n_steps == 2L) {
    lcas <- NULL
    if (!is.null(step1)) {
      got <- .joint_step1_arg(step1, A, S, n_x, n_y, meas_xy, key)
      s1_fit <- got$fit; lcas <- got$lcas
    } else if (!length(list(...))) {
      lcas <- .joint_fit_lcas(A, S, n_x, n_y, meas_xy, Zi, predictors_items,
                              smoothing, bayes_constants, n_init, random_state,
                              n_cores)
    }
    if (!is.null(lcas)) writer <- .joint_lca_writer(lcas, Ja, Js, stacked)
    # The redirected fit is step 1 itself.
    if (redirect && !is.null(s1_fit)) {
      donor <- s1_fit
      writer <- function(state, X) .lta_refine_start(state, X, donor)
    }
  }
  # A redirected fit started from the LCAs runs once from them; a two-step
  # carries them to its step 1 (fit_lta(), "the two-step estimator").
  start_w <- if (redirect) writer
  if (!redirect) s1_writer <- writer else s1_writer <- NULL
  n_init_lta <- if (!is.null(start_w)) 1L else n_init

  # The two-step's step 1 is the two separate LCAs: with no association and
  # no covariates the joint likelihood factorises into them, which is the
  # transition-free fit (`.twostep_independent`, R/lta.R).
  fit <- fit_lta(X, n_statuses = K, times = 2,
                 n_steps = if (redirect) 1L else n_steps,
                 .twostep_independent = n_steps == 2L && !redirect,
                 .transition_free = none,
                 measurement = meas,
                 measurement_invariance = if (stacked) "full" else "none",
                 item_names = if (dif) nm,
                 predictors_items = predictors_items,
                 forbidden_transitions = forb,
                 .initial_statuses = if (n_x < K) n_x,
                 .prior_statuses = if (!dif && (stacked || n_x != n_y || Ja != Js))
                   c(n_x, n_y),
                 predictors_initial = predictors_x,
                 predictors_transition = predictors_y,
                 transition_effects = effects,
                 smoothing = smoothing, bayes_constants = bayes_constants,
                 n_init = n_init_lta, random_state = random_state,
                 n_cores = n_cores, se = standard_errors,
                 .start_writer = start_w, .twostep_step1 = s1_fit,
                 .twostep_writer = s1_writer, ...)

  # The padding's parameters come out of the count, and every criterion built
  # on it, on the fit and on its step 1 alike: step 1 is a model a two-step fit
  # can be tested against.
  # A step 1 handed over has been through this already.
  uncount <- function(f) {
    if (!is.null(f$joint_key)) return(f)
    f$n_x <- n_x; f$n_y <- n_y
    f$n_items_x <- Ja; f$n_items_y <- Js; f$joint_stacked <- stacked
    f$joint_key <- key
    f$n_params <- f$n_params - .joint_padding_n_params(f)
    f$metrics$n_params <- f$n_params
    fresh <- .lta_metrics(f)
    for (nm in intersect(c("aic", "bic", "caic", "awe", "aic3", "icl", "sabic"),
                         names(fresh)))
      f$metrics[[nm]] <- fresh[[nm]]
    f
  }
  fit <- uncount(fit)
  if (inherits(fit$step1, "lta_model")) fit$step1 <- uncount(fit$step1)
  if (redirect) fit$n_steps <- 2L
  fit$association_free <- !none
  # The items' own names, for measurement_summary(): the occasion layout
  # above names each column position once, after the first variable's items.
  fit$item_names_x <- colnames(A) %||% sprintf("ca_item%d", seq_len(Ja))
  fit$item_names_y <- colnames(S) %||% sprintf("cs_item%d", seq_len(Js))
  fit$joint_measurement <- meas_xy

  # P(x, y), averaged over the cases. With covariates on both variables and
  # no association the reported `tau` is the plain average of y's
  # distribution, not weighted by who is in each x class, so the product of
  # the two averages is not the joint table; it is summed case by case.
  P <- if (none && !is.null(fit$delta_beta) && !is.null(fit$tau_beta)) {
    w  <- fit$weights_vec
    Pa <- exp(.lta_log_delta(fit))
    Pb <- exp(.lta_log_tau(fit)[[1]][[1]])
    crossprod(Pa * w, Pb)[seq_len(n_x), seq_len(n_y), drop = FALSE] / sum(w)
  } else (fit$delta * fit$tau[[1]])[seq_len(n_x), seq_len(n_y), drop = FALSE]
  dimnames(P) <- list(paste0("X#", seq_len(n_x)), paste0("Y#", seq_len(n_y)))
  fit$joint <- P
  fit$conditional <- P / rowSums(P)
  class(fit) <- c("joint_classes", class(fit))
  fit$association <- joint_coefficients(fit)
  fit
}

# ------------------------------------------------------------------------------
# The two-step's step 1 from the two separate LCAs
# ------------------------------------------------------------------------------
#
# Step 1 is the model with no association, whose likelihood factorises into
# one latent class analysis per variable. So it is searched as two LCAs, each
# with its own restarts, rather than as one stacked model over pairs of
# starts: two small searches instead of one large one, and the best solution
# of each found independently of the other's. The joint step 1 then runs once
# from their solution (.joint_lca_writer()) under its own objective, so what
# it holds fixed in step 2 is still a maximum of the step-1 model as fitted
# here, prior included; the LCAs only decide where it starts.

# The data a step 1 was fitted on, in a form that survives a recoding: item
# by item, the count and the sum of the observed values.
.joint_item_key <- function(M) {
  M <- as.matrix(M)
  c(ncol(M), colSums(!is.na(M)), colSums(M, na.rm = TRUE))
}

# Fit the two LCAs of step 1. `meas` is each side's family (`x`, `y`), `Z`
# the design step 1 regresses each variable on (the item-slope covariates, or
# none), `dif` the joint call's `predictors_items`.
.joint_fit_lcas <- function(A, S, n_x, n_y, meas, Z, dif,
                            smoothing, bayes_constants, n_init, random_state,
                            n_cores) {
  bc <- bayes_constants %||% list()
  if (is.null(bc$latent)) bc$latent <- smoothing
  meas_xy <- rep_len(meas, 2L)
  one <- function(Y, K, meas) {
    args <- list(Y, n_classes = K, measurement = meas,
                 smoothing = smoothing, bayes_constants = bc,
                 n_init = n_init, random_state = random_state,
                 n_cores = n_cores, standard_errors = FALSE)
    # The joint model's continuous items have class-varying variances.
    if (meas == "continuous") args$variances_equal <- FALSE
    if (meas == "ordinal")
      args$cats <- as.integer(apply(Y, 2, max, na.rm = TRUE))
    if (!is.null(Z)) {
      Zd <- as.data.frame(Z)
      args$data <- Zd
      args$predictors <- stats::reformulate(colnames(Zd))
      mine <- intersect(names(dif), colnames(Y))
      if (length(mine))
        args$predictors_items <- stats::setNames(lapply(mine, function(it)
          stats::reformulate(colnames(as.data.frame(dif[[it]])))), mine)
    }
    do.call(fit_mixture, args)
  }
  list(x = one(A, n_x, meas_xy[1]), y = one(S, n_y, meas_xy[2]))
}

# A start writer for fit_lta(`.start_writer`): the two LCAs' solution written
# into the joint step 1's freshly drawn state. `x` fills the statuses at
# occasion 1 and the `x` items, `y` the destinations and the `y` items;
# a padded status keeps its draw, which no case reads. A block the LCAs do
# not carry in the same terms (a regression on other covariates, a missing
# item slope) keeps its draw too, and step 1's own EM fits it.
.joint_lca_writer <- function(lcas, Ja, Js, stacked) {
  force(lcas)
  function(state, X) {
    K <- state$n_statuses
    put_items <- function(state, f, v) {
      Jv <- if (v == 1L) Ja else Js
      Kv <- f$n_components
      cols <- if (stacked && v == 2L) Ja + seq_len(Jv) else seq_len(Jv)
      mods <- if (stacked) seq_along(state$mm$models) else v
      p <- f$mm$parameters$pis
      fc <- f$mm$cats
      if (!is.null(state$ri)) {
        th <- .ordinal_theta_from_pis(p, fc)
        for (j in seq_len(Jv))
          state$ri$theta[seq_len(Kv), .ordinal_theta_cols(state$ri$cats, cols[j])] <-
            th[, .ordinal_theta_cols(fc, j), drop = FALSE]
      } else {
        for (t in mods) {
          mt <- state$mm$models[[t]]
          for (j in seq_len(Jv)) {
            # The sub-model holding the item, in a mixed block.
            own <- .item_owner(mt, cols[j])
            m <- own$m; cj <- own$jl
            if (!is.null(m$parameters$means)) {
              m$parameters$means[seq_len(Kv), cj] <- f$mm$parameters$means[, j]
              m$parameters$covariances[seq_len(Kv), cj] <-
                f$mm$parameters$covariances[, j]
            } else if (is.null(m$cats)) {
              m$parameters$pis[seq_len(Kv), cj] <- p[, j]
            } else {
              m$parameters$pis[seq_len(Kv), .ordinal_pis_cols(m$cats, cj)] <-
                p[, .ordinal_pis_cols(fc, j), drop = FALSE]
            }
            mt <- .item_owner_set(mt, own, m)
          }
          state$mm$models[[t]] <- mt
        }
      }
      sl <- f$mm$parameters$dif_slopes
      if (!is.null(state$dif) && !is.null(sl)) {
        for (d in seq_along(f$mm$dif$covariates)) {
          dl <- match(f$mm$dif$covariates[d], state$dif$names)
          if (is.na(dl)) next
          for (j in seq_len(Jv))
            state$dif$beta[seq_len(Kv), cols[j], dl] <- sl[, .dif_col(Jv, j, d)]
        }
      }
      state
    }
    fa <- lcas$x; fs <- lcas$y
    state <- put_items(state, fa, 1L)
    state <- put_items(state, fs, 2L)
    if (!is.null(state$ri))
      for (t in seq_along(state$mm$models))
        state$mm$models[[t]]$parameters$pis <-
          .lta_ri_integrated_pis(state$ri, K, state$n_items)

    pad <- function(w) c(w, numeric(K - length(w)))
    state$delta_c[[1L]] <- pad(fa$weights)
    for (m in seq_along(state$tau_c[[1L]])) {
      P <- matrix(pad(fs$weights), K, K, byrow = TRUE) *
        state$tau_allowed_c[[1L]][[m]]
      ok <- rowSums(P) > 0
      state$tau_c[[1L]][[m]][ok, ] <- P[ok, , drop = FALSE] / rowSums(P)[ok]
    }
    beta_of <- function(f, cn, rows) {
      B <- f$sm$parameters$beta
      if (is.null(B) || is.null(cn) || !all(cn %in% colnames(B)) ||
          nrow(B) != rows) return(NULL)
      B[, cn, drop = FALSE]
    }
    if (!is.null(state$Z_delta))
      state$delta_beta <- beta_of(fa, colnames(state$Z_delta),
                                  length(.lta_delta_keep(state)))
    if (!is.null(state$Z_tau) && isTRUE(state$tau_independent)) {
      B <- beta_of(fs, colnames(.lta_tau_design(state, 1L)),
                   length(.lta_tau_keep(state)))
      if (!is.null(B)) state$tau_beta <- rep(list(B), length(state$tau_c[[1L]]))
    }
    .lta_seed_regressions(state)
  }
}

# `step1` as fit_joint_classes() takes it: a previous two-step fit (its step
# 1 is reused as it stands), or the two LCAs. Checked against this call's
# items and class counts; returns list(fit = <lta step 1> or NULL, lcas =
# <the pair> or NULL).
.joint_step1_arg <- function(step1, A, S, n_x, n_y, meas, key) {
  if (inherits(step1, "joint_classes")) {
    s1 <- if (inherits(step1$step1, "lta_model")) step1$step1 else
      if (identical(step1$n_steps, 2L) && !isTRUE(step1$association_free)) step1
    if (is.null(s1))
      stop("`step1` is a one-step fit, which has no step 1 to hand over; give ",
           "a two-step fit (`n_steps = 2`) or the two LCAs.", call. = FALSE)
    if (!identical(c(step1$n_x, step1$n_y), c(n_x, n_y)) ||
        !isTRUE(all.equal(step1$joint_key, key)))
      stop("`step1` was fitted to other items, other item slopes or other ",
           "numbers of classes than this call's.", call. = FALSE)
    return(list(fit = s1, lcas = NULL))
  }
  if (is.list(step1) && !is.null(step1$x) && !is.null(step1$y) &&
      inherits(step1$x, "mixture_model") && inherits(step1$y, "mixture_model")) {
    # The joint fit reads a 0/1 item from 1 when it is fitted as ordinal, so
    # an LCA of the same items may be one off in either direction.
    same <- function(Y, M) any(vapply(-1:1, function(s)
      isTRUE(all.equal(.joint_item_key(Y), .joint_item_key(M + s))), TRUE))
    meas <- rep_len(meas, 2L)
    ok <- function(f, M, K, ms) identical(as.integer(f$n_components), K) &&
      same(f$data, M) && .joint_lca_meas(f) == ms
    if (!ok(step1$x, A, n_x, meas[1]) || !ok(step1$y, S, n_y, meas[2]))
      stop("`step1$x` and `step1$y` must be fit_mixture() fits of `x_items` ",
           "with `n_x` classes (", meas[1], ") and of `y_items` with `n_y` ",
           "classes (", meas[2], "), as this fit is.",
           call. = FALSE)
    return(list(fit = NULL, lcas = step1[c("x", "y")]))
  }
  stop("`step1` must be a two-step fit_joint_classes() fit or ",
       "list(x = , y = ) of two fit_mixture() fits.", call. = FALSE)
}

# The measurement an LCA handed over as `step1` was fitted with, in
# fit_joint_classes()'s terms.
.joint_lca_meas <- function(f) {
  if (!is.null(f$mm$parameters$means)) "continuous"
  else if (!is.null(f$mm$cats)) "ordinal" else "binary"
}

# `y_effects` in fit_lta()'s terms: "by_x" for every covariate is the named
# vector naming them all, which is the same model as a separate regression per
# origin (the origin dummies already give each origin its own intercept).
.joint_y_effects <- function(y_effects, covs) {
  if (is.null(names(y_effects))) {
    eff <- match.arg(y_effects, c("common", "by_x"))
    if (eff == "common") return("common")
    return(stats::setNames(rep("by_origin", length(covs)), covs))
  }
  bad <- setdiff(unname(y_effects), c("common", "by_x"))
  if (length(bad))
    stop("`y_effects` values must be \"common\" or \"by_x\".", call. = FALSE)
  unknown <- setdiff(names(y_effects), covs)
  if (length(unknown))
    stop("`y_effects` names covariates not in `predictors_y`: ",
         paste(unknown, collapse = ", "), call. = FALSE)
  stats::setNames(ifelse(y_effects == "by_x", "by_origin", "common"),
                  names(y_effects))
}

# Free item parameters the padding added: the padded item positions on each
# side, and every item of the padded classes (`y` items of a padded `y`
# class, `x` items of a padded `x` class). Each cell costs what its
# column costs per class (one for a binary item, categories - 1 for an ordinal
# one, two for a continuous one: its mean and variance). The padded
# destination column's transition cells are forbidden, so
# fit_lta() never counted them; with covariates on `y` the regression has no
# category for it (.lta_tau_keep()), so the same holds. The stacked layout has
# no padded item positions, only the padded classes' `y` items.
.joint_padding_n_params <- function(fit) {
  K  <- fit$n_statuses
  Ja <- fit$n_items_x; Js <- fit$n_items_y; J <- max(Ja, Js)
  m1 <- fit$mm$models[[1]]
  n_col <- if (isTRUE(fit$joint_stacked)) Ja + Js else J
  per_of <- function(m, n) if (!is.null(m$parameters$means)) rep(2L, n)
    else if (is.null(m$cats)) rep(1L, n) else as.integer(m$cats) - 1L
  # A mixed block (always stacked): each sub-model prices its own items.
  per_item <- if (inherits(m1, "nested"))
    unlist(lapply(names(m1$models), function(nm)
      per_of(m1$models[[nm]], m1$columns_per_model[[nm]])), use.names = FALSE)
  else per_of(m1, n_col)
  if (isTRUE(fit$joint_stacked))
    return((K - fit$n_y) * sum(per_item[Ja + seq_len(Js)]) +
             (K - fit$n_x) * sum(per_item[seq_len(Ja)]))
  pad_a <- if (Ja < J) K * sum(per_item[(Ja + 1L):J]) else 0L
  pad_s <- if (Js < J) K * sum(per_item[(Js + 1L):J]) else 0L
  pad_k <- (K - fit$n_y) * sum(per_item[seq_len(Js)]) +
    (K - fit$n_x) * sum(per_item[seq_len(Ja)])
  pad_a + pad_s + pad_k
}

#' Association coefficients of a two-latent-variable model
#'
#' The association between the two class variables of a
#' [`fit_joint_classes()`] fit, as a table of coefficients with standard
#' errors, z and p. Each coefficient is a log-odds of a `y` class against
#' the last `y` class:
#' - the intercept (`term = "Intercept"`) is that log-odds among the last
#'   `x` class;
#' - an `x` effect (`term = "X#k"`) is how much belonging to `x` class k
#'   changes it;
#' - each covariate on `y` adds one row for a common slope or, for a
#'   covariate acting by `x` class, its slope in the last `x` class
#'   (`x = NA`) and the difference from that slope in each other class.
#'
#' @param fit A `joint_classes` fit.
#' @return A data frame with columns `y`, `term`, `x`, `estimate`, `se`,
#'   `z`, `p`. Each row is also a parameter of [`wald_test()`] and
#'   [`derived_estimates()`], under the label `"Y#j Intercept"`,
#'   `"Y#j ON X#k"`, `"Y#j ON x"` or, for the difference of a covariate's
#'   slope in `x` class k from the last class's, `"Y#j ON x | X#k"`.
#' @examples
#' \donttest{
#' set.seed(1)
#' n  <- 600
#' cx <- sample(1:2, n, TRUE)
#' cy <- ifelse(runif(n) < ifelse(cx == 1, 0.8, 0.2), 1L, 2L)
#' A  <- sapply(1:4, function(j) rbinom(n, 1, ifelse(cx == 1, 0.85, 0.15)))
#' S  <- sapply(1:4, function(j) rbinom(n, 1, ifelse(cy == 1, 0.85, 0.15)))
#' fit <- fit_joint_classes(A, S, n_x = 2, n_y = 2, n_init = 5,
#'                          random_state = 1)
#' # The X#1 row: how much belonging to x class 1 raises the log-odds of
#' # being in y class 1 rather than y class 2
#' joint_coefficients(fit)
#' }
#' @export
joint_coefficients <- function(fit) {
  stopifnot(inherits(fit, "joint_classes"))
  K1 <- fit$n_x; K2 <- fit$n_y
  V  <- fit$se$vcov
  np <- if (is.null(V)) 0L else ncol(V)
  eta <- .joint_eta(fit)
  cov <- !is.null(fit$tau_beta)
  cn  <- if (cov) colnames(.lta_tau_design(fit, 1L)) else character()

  # log-odds of y class j against the last, for origin a
  lo <- function(a, j, term) {
    e1 <- eta(a, j, term); e2 <- eta(a, K2, term)
    list(v = e1$v - e2$v, r = e1$r - e2$r)
  }
  minus <- function(x, y) list(v = x$v - y$v, r = x$r - y$r)

  rows <- list(); grad <- list()
  add <- function(j, term, origin, e) {
    grad[[length(grad) + 1L]] <<- e$r
    rows[[length(rows) + 1L]] <<- data.frame(
      y = sprintf("Y#%d", j), term = term, x = origin, estimate = e$v,
      se = if (np) sqrt(max(drop(crossprod(e$r, V %*% e$r)), 0)) else NA_real_)
  }
  covs <- if (cov) cn[!grepl("^(Intercept$|from:)", cn)] else character()
  # With no association the `x` rows are zero by construction, not
  # estimates, so they are left out rather than printed with a zero SE.
  free <- !isFALSE(fit$association_free)
  for (j in seq_len(K2 - 1L)) {
    add(j, "Intercept", NA_character_, lo(K1, j, "Intercept"))
    if (free) for (k in seq_len(K1 - 1L))
      add(j, sprintf("X#%d", k), sprintf("X#%d", k),
          minus(lo(k, j, "Intercept"), lo(K1, j, "Intercept")))
    for (v in covs) {
      add(j, v, NA_character_, lo(K1, j, v))
      if (cov && any(sprintf("from:1 x %s", v) == cn))
        for (k in seq_len(K1 - 1L))
          add(j, v, sprintf("X#%d", k), minus(lo(k, j, v), lo(K1, j, v)))
    }
  }
  out <- do.call(rbind, rows)
  out$z <- out$estimate / out$se
  out$p <- 2 * stats::pnorm(-abs(out$z))
  # Each row is a linear function of the packed parameters; the gradient rows
  # give the rows' joint covariance (.wald_parameters(), derived_estimates()).
  attr(out, "gradient") <- do.call(rbind, grad)
  out
}

# The labels .wald_parameters() gives joint_coefficients()'s rows.
.joint_labels <- function(a) {
  is_x <- grepl("^X#", a$term)
  ifelse(a$term == "Intercept", paste(a$y, "Intercept"),
         ifelse(is_x, paste(a$y, "ON", a$term),
                paste0(a$y, " ON ", a$term,
                       ifelse(is.na(a$x), "", paste0(" | ", a$x)))))
}

# eta(a, b, term): the linear predictor of destination b for origin a, as a
# value and a row over the packed parameter vector, so every reported
# coefficient is a difference of etas and its SE one quadratic form. Without
# covariates each origin's row is a softmax anchored at its last allowed
# destination; the block's `ref` lists the free destinations in packing order.
# With covariates the regression's rows are its own destinations
# (.lta_tau_keep(): the `y` classes, the padded ones dropped), the last the
# reference.
.joint_eta <- function(fit) {
  K  <- fit$n_statuses
  V  <- fit$se$vcov
  np <- if (is.null(V)) 0L else ncol(V)
  if (!is.null(fit$tau_beta)) {
    B  <- fit$tau_beta[[1]]; cn <- colnames(.lta_tau_design(fit, 1L))
    blk <- Find(function(b) grepl("^tau_beta", b$name), fit$se$blocks)
    keep <- .lta_tau_keep(fit)
    return(function(a, b, term) {
      nm <- if (term == "Intercept") c("Intercept", if (a < fit$n_x) sprintf("from:%d", a))
            else c(term, intersect(sprintf("from:%d x %s", a, term), cn))
      r <- numeric(np)
      d <- match(b, keep)
      if (d == length(keep)) return(list(v = 0, r = r))
      # No association: the design has no origin columns, so every origin
      # reads the same coefficients.
      idx <- match(intersect(nm, cn), cn)
      if (!is.null(blk)) r[blk$cols[(d - 1L) * length(cn) + idx]] <- 1
      list(v = sum(B[d, idx]), r = r)
    })
  }
  lt <- log(pmax(fit$tau[[1]], 1e-300))
  function(a, b, term) {
    r <- numeric(np)
    blk <- Find(function(x) x$name == sprintf("tau(1)[from %d]", a),
                fit$se$blocks)
    if (!is.null(blk) && b %in% blk$ref) r[blk$cols[match(b, blk$ref)]] <- 1
    list(v = lt[a, b], r = r)
  }
}

# `...` goes to fit_lta(), which ignores a name it does not know, so a typo
# or a name from before the x/y renaming used to run a different model
# without a word (`n_ca = 3` fitted 2 x 2). A name fit_lta() does not take
# is refused here, with the current name where there is one. `group` is a
# fit_lta() argument but not a joint one: its dummies would act on both
# variables at once.
.joint_check_dots <- function(nms, n) {
  if (n == 0L) return(invisible(NULL))
  if (is.null(nms) || any(!nzchar(nms)))
    stop("Every argument passed on to fit_lta() through `...` must be named.",
         call. = FALSE)
  renamed <- c(n_ca = "n_x", n_cs = "n_y", predictors_ca = "predictors_x",
               predictors_cs = "predictors_y", ca_items = "x_items",
               cs_items = "y_items")
  old <- intersect(nms, names(renamed))
  if (length(old))
    stop(sprintf("fit_joint_classes() has no argument %s; use %s.",
                 paste0("`", old, "`", collapse = ", "),
                 paste0("`", renamed[old], "`", collapse = ", ")), call. = FALSE)
  if ("group" %in% nms)
    stop("fit_joint_classes() does not fit multiple-group models. Enter the ",
         "grouping variable in `predictors_x` and `predictors_y` instead.",
         call. = FALSE)
  # Dot-prefixed names are the package's own internal hand-offs to
  # fit_lta(), which reads them from its `...`.
  # The ties across occasions (`constraints`, `invariant_statuses`,
  # `invariant_params`) are fit_lta()'s, not the joint model's.
  takes <- setdiff(names(formals(fit_lta)),
                   c("constraints", "invariant_statuses", "invariant_params"))
  bad <- setdiff(nms[!startsWith(nms, ".")], takes)
  if (length(bad))
    stop(sprintf(paste0("fit_joint_classes() does not know %s. Arguments in ",
                        "`...` go to fit_lta() (e.g. `weights`, `max_iter`); ",
                        "see ?fit_joint_classes."),
                 paste0("`", bad, "`", collapse = ", ")), call. = FALSE)
  invisible(NULL)
}

#' @export
print.joint_classes <- function(x, digits = 3, ...) {
  cat(sprintf("Two latent class variables: x (%d classes, %d items), y (%d classes, %d items)\n",
              x$n_x, x$n_items_x, x$n_y, x$n_items_y))
  cat(sprintf("Log-likelihood %.3f, %d free parameters, BIC %.3f\n\n",
              x$metrics$ll, as.integer(x$n_params), x$metrics$bic))
  if (identical(x$n_steps, 2L))
    cat("Two-step: item parameters fixed at the separate latent class analyses\n\n")
  if (isFALSE(x$association_free))
    cat("No association: x and y independent given the covariates\n")
  cat("Association: log-odds of y against its last class\n")
  a <- x$association
  a$x[is.na(a$x)] <- ""
  print(format(a, digits = digits), row.names = FALSE)
  cat("\nJoint class probabilities P(x, y)\n")
  print(round(x$joint, digits))
  cat("\nConditional probabilities P(y | x)\n")
  print(round(x$conditional, digits))
  invisible(x)
}

# class_sizes() for a joint model: the margins of P(x, y), and the modal counts
# off each variable's posterior (the occasion layout puts x first, y second,
# each padded to the larger class count; the padding classes are dropped).
#' @rdname class_sizes
#' @export
class_sizes.joint_classes <- function(object, ...) {
  w <- object$weights_vec
  one <- function(v, t, p) {
    K <- length(p)
    g <- object$gamma[[t]][, seq_len(K), drop = FALSE]
    modal <- max.col(g, ties.method = "first")
    data.frame(variable = v, class = seq_len(K), proportion = as.vector(p),
               n_expected = as.vector(p) * sum(w),
               n_modal = vapply(seq_len(K), function(k) sum(w[modal == k]),
                                numeric(1)), stringsAsFactors = FALSE)
  }
  out <- rbind(one("x", 1L, rowSums(object$joint)),
               one("y", 2L, colSums(object$joint)))
  rownames(out) <- NULL
  out
}

# vcov() and confint() of a joint model: joint_coefficients()'s rows, labelled
# as wald_test() labels them, with the covariance .wald_parameters() builds.
#' @rdname vcov.mixture_model
#' @export
vcov.joint_classes <- function(object, ...) {
  pe <- .wald_parameters(object, "hessian")
  structure(pe$vcov, method = pe$method)
}

#' @rdname confint.mixture_model
#' @export
confint.joint_classes <- function(object, parm = NULL, level = 0.95, ...) {
  .confint_from_parameters(.wald_parameters(object, "hessian"), parm, level)
}

# The inherited LTA summary speaks of occasions and transitions; this model has
# neither, so its summary is its own print.
#' @export
summary.joint_classes <- function(object, digits = 3, ...) {
  print.joint_classes(object, digits = digits, ...)
}

# The item response probabilities of each variable's classes, long: one row
# per item, category and class, with the observed share of the category beside
# it. Read off the occasion layout fit_joint_classes() builds: stacked, one
# block holds every item, `x`'s first; paired, block 1 holds `x`'s items and
# block 2 `y`'s, each padded to the longer list. In both, row k of an item's
# probabilities is class k of the variable the item measures, and the rows
# past that variable's own classes are padding. A two-category item keeps its
# second category only, the probability of a 1 for a 0/1 item.
.joint_item_probabilities <- function(fit) {
  mods <- fit$mm$models
  Ja <- fit$n_items_x; Js <- fit$n_items_y
  stacked <- isTRUE(fit$joint_stacked)
  J <- if (stacked) Ja + Js else max(Ja, Js)
  X <- as.matrix(fit$data)
  w <- fit$weights_vec
  if (length(w) != nrow(X)) w <- rep(1, nrow(X))
  names_of <- function(v) {
    nm <- fit[[paste0("item_names_", v)]]
    n  <- if (v == "x") Ja else Js
    if (length(nm) == n) nm else sprintf("%s_item%d", v, seq_len(n))
  }
  one <- function(v, i, name) {
    K   <- if (v == "x") fit$n_x else fit$n_y
    m   <- if (v == "x" || stacked) mods[[1]] else mods[[2]]
    pos <- if (v == "y" && stacked) Ja + i else i
    # The sub-model holding the item, in a mixed block.
    own <- .item_owner(m, pos); m <- own$m; pos <- own$jl
    col <- if (v == "x") i else if (stacked) J + Ja + i else J + i
    x  <- X[, col]; ok <- !is.na(x)
    if (!is.null(m$parameters$means)) {
      # A continuous item: each class's mean and variance, beside the item's
      # overall mean and variance.
      mu <- sum(w[ok] * x[ok]) / sum(w[ok])
      ov <- c(mu, sum(w[ok] * (x[ok] - mu)^2) / sum(w[ok]))
      est <- c(m$parameters$means[seq_len(K), pos],
               m$parameters$covariances[seq_len(K), pos])
      return(data.frame(block = v, parameter = rep(c("mean", "variance"), each = K),
                        item = name, category = NA_integer_,
                        class = rep(seq_len(K), 2), estimate = unname(est),
                        overall = rep(ov, each = K),
                        label = rep(c(sprintf("%s (mean)", name),
                                      sprintf("%s (variance)", name)), each = K),
                        stringsAsFactors = FALSE))
    }
    P   <- m$parameters$pis
    if (is.null(m$cats)) {
      pr <- cbind(1 - P[seq_len(K), pos], P[seq_len(K), pos]); val <- 0:1
    } else {
      M  <- as.integer(m$cats[pos])
      pr <- P[seq_len(K), m$offsets[pos] + seq_len(M), drop = FALSE]
      val <- seq_len(M)
    }
    overall <- vapply(val, function(u) sum(w[ok] * (x[ok] == u)) / sum(w[ok]),
                      numeric(1))
    show <- if (length(val) == 2L) 2L else seq_along(val)
    data.frame(block = v, parameter = "probability", item = name,
               category = rep(show, each = K), class = rep(seq_len(K), length(show)),
               estimate = as.vector(pr[, show, drop = FALSE]),
               overall = rep(overall[show], each = K),
               label = rep(if (length(val) == 2L) name
                           else sprintf("%s (Cat %d)", name, show), each = K),
               stringsAsFactors = FALSE)
  }
  rows <- lapply(c("x", "y"), function(v) {
    nm <- names_of(v)
    do.call(rbind, lapply(seq_along(nm), function(i) one(v, i, nm[i])))
  })
  do.call(rbind, rows)
}

#' @rdname measurement_summary
#' @export
measurement_summary.joint_classes <- function(object, ...) {
  tab <- .joint_item_probabilities(object)
  cat("=========================================================\n")
  cat("             MEASUREMENT MODEL PARAMETERS                \n")
  cat("=========================================================\n")
  for (v in c("x", "y")) {
    d <- tab[tab$block == v, , drop = FALSE]
    K <- if (v == "x") object$n_x else object$n_y
    cat(sprintf(if (all(d$parameter %in% c("mean", "variance")))
                  "\n%s: item means and variances by %s class\n"
                else "\n%s: item response probabilities by %s class\n", v, v))
    lab <- unique(d$label)
    w <- max(20L, nchar(lab))
    cat(sprintf("%-*s | Overall", w, "Indicator"))
    for (k in seq_len(K)) cat(sprintf(" | %7s", sprintf("%s#%d", toupper(v), k)))
    cat("\n", paste(rep("-", w + (K + 1L) * 10L), collapse = ""), "\n", sep = "")
    for (l in lab) {
      r <- d[d$label == l, , drop = FALSE]
      cat(sprintf("%-*s | %7.3f", w, l, r$overall[1]))
      for (k in seq_len(K)) cat(sprintf(" | %7.3f", r$estimate[r$class == k]))
      cat("\n")
    }
  }
  if (any(tab$parameter == "probability"))
    cat("\nA two-category item shows its second category: for an item coded 0/1,",
        "the probability of a 1.\n")
  .print_boundary_note(tab)
  cat("=========================================================\n")
  tab$label <- NULL
  invisible(tab)
}

# measurement_estimates() on a joint model: the transition model's table in
# this model's words. Occasion 1 is `x` and occasion 2 `y` (paired), or every
# item sits in one block, `x`'s first (stacked); the padding -- a shorter
# list's empty columns, a smaller variable's extra classes -- is dropped, and
# the rows say `variable` and `class`, not occasion and status. Each column
# gets a placeholder name for the table so a row can be traced to its column
# position; a mixed pair's sub-models name their items by position within the
# sub-model (`Item_j`), or not at all (continuous: K rows per item, in order).
.joint_measurement_estimates <- function(fit, se) {
  if (!identical(as.integer(fit$n_steps %||% 1L), 1L) &&
      inherits(fit$step1, "lta_model")) {
    s1 <- fit$step1
    for (f in c("item_names_x", "item_names_y", "joint_measurement"))
      s1[[f]] <- fit[[f]]
    s1$n_steps <- 1L
    class(s1) <- unique(c("joint_classes", class(s1)))
    return(.joint_measurement_estimates(s1, se))
  }
  Ja <- fit$n_items_x; Js <- fit$n_items_y
  Kx <- fit$n_x; Ky <- fit$n_y
  stacked <- isTRUE(fit$joint_stacked)
  nm0 <- fit$longitudinal$item_names
  fit$longitudinal$item_names <- sprintf(".jc%d", seq_along(nm0))
  tab <- .lta_measurement_estimates(fit, se, quiet = TRUE)
  V <- attr(tab, "vcov"); method <- attr(tab, "method")
  # Column position within one occasion's layout, for every row.
  lab <- sub("@T[0-9]+$", "", tab$item)
  pos <- rep(NA_integer_, nrow(tab))
  ph  <- grepl("^[.]jc[0-9]+$", lab)
  pos[ph] <- as.integer(sub("^[.]jc", "", lab[ph]))
  if (!all(ph) && !is.null(tab$block)) {
    # A mixed pair: from (sub-model, position within it) back to the column.
    m1 <- fit$mm$models[[1L]]
    own <- lapply(seq_len(Ja + Js), function(c) .item_owner(m1, c))
    key <- vapply(own, function(o) paste(o$name, o$jl), "")
    jl  <- rep(NA_integer_, nrow(tab))
    gen <- grepl("^Item_[0-9]+$", lab)
    jl[gen] <- as.integer(sub("^Item_", "", lab[gen]))
    rest <- !ph & !gen
    if (any(rest)) {
      grp <- interaction(tab$block, tab$occasion, tab$parameter, drop = TRUE)
      rk  <- stats::ave(seq_len(nrow(tab)), grp, FUN = seq_along)
      nk  <- stats::ave(tab$status, grp, FUN = function(s) length(unique(s)))
      jl[rest] <- (rk[rest] - 1L) %/% nk[rest] + 1L
    }
    pos[!ph] <- match(paste(tab$block, jl)[!ph], key)
  }
  side <- if (stacked) ifelse(pos <= Ja, "x", "y")
          else ifelse(tab$occasion == "T1", "x", "y")
  item <- if (stacked) ifelse(side == "x", pos, pos - Ja) else pos
  occ_own <- ifelse(side == "x", "T1", "T2")
  keep <- !is.na(pos) & item >= 1L &
    item <= ifelse(side == "x", Ja, Js) &
    tab$status <= ifelse(side == "x", Kx, Ky) &
    (tab$occasion == "all" | tab$occasion == occ_own)
  keep[is.na(keep)] <- FALSE
  out <- tab[keep, , drop = FALSE]
  sk <- side[keep]; ik <- item[keep]
  nmx <- fit$item_names_x %||% sprintf("x_item%d", seq_len(Ja))
  nmy <- fit$item_names_y %||% sprintf("y_item%d", seq_len(Js))
  out$item <- ifelse(sk == "x", nmx[ik], nmy[ik])
  out$occasion <- sk
  names(out)[names(out) == "occasion"] <- "variable"
  names(out)[names(out) == "status"] <- "class"
  out$block <- NULL
  by <- order(match(sk, c("x", "y")))
  out <- out[by, , drop = FALSE]
  rownames(out) <- NULL
  .boundary_note(sum(out$boundary))
  attr(out, "vcov") <- if (!is.null(V)) V[keep, keep, drop = FALSE][by, by, drop = FALSE]
  attr(out, "method") <- method
  out
}
