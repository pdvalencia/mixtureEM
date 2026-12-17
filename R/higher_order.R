# ==============================================================================
# Higher-order latent class analysis: profiles of profiles
# ==============================================================================
#
# D first-order class variables X_1..X_D ("types" within each dimension),
# each measured by its own block of items, and a second-order class variable
# C ("profiles") above them, the X_d independent given C. Written as a
# mixture over chains (fit_lta(n_classes = C)) whose chain has no transition
# structure: the type at dimension d does not depend on the type at d - 1
# given the profile, which is the transition-free model (`.transition_free`)
# inside each latent class. Occasion d carries dimension d's items. A
# smaller dimension is padded the way fit_joint_classes() pads its smaller
# variable: types past K_d are statuses no case can be in (closed as a
# destination, or not started in at occasion 1), their item parameters are
# taken out of the count, and the measurement prior is spread over the real
# types only. The report speaks of dimensions, types and profiles, never of
# occasions or transitions.

#' Fit a higher-order latent class model (profiles of profiles)
#'
#' A construct has several dimensions, and each dimension has its own types
#' (the classes of a latent class analysis of that dimension's items). This
#' model asks which combinations of types go together: a second layer of
#' latent classes, the overall **profiles**, sits above the types of every
#' dimension. Given the profile, the types of the different dimensions are
#' independent; given its type, each dimension's items are independent. The
#' model is fitted in one step, so classification error in the types is
#' carried into the profiles rather than ignored, as it is when each
#' dimension's modal classes are saved and analysed again.
#'
#' The same model describes sequences of types across waves (the latent class
#' profile model, Chung, Anthony & Schafer, 2011): give one block per wave,
#' the same items in each, and set `equal_measurement = TRUE` so a type means
#' the same thing at every wave. The profiles are then pathways. Unlike a
#' latent transition analysis there is no Markov chain: the waves are linked
#' only through the pathway, not through the type held at the wave before.
#'
#' @section Two- and three-step estimators:
#' With `n_steps = 2` (Bakk & Kuha, 2018), step 1 fits each dimension's
#' types on its own, as separate latent class analyses, and step 2 holds
#' those item parameters fixed and estimates the profiles, so the types mean
#' the same thing whatever number of profiles is fitted. The fit keeps
#' step 1 as `step1`.
#'
#' With `n_steps = 3` (the maximum-likelihood correction of Vermunt, 2010),
#' step 1 is the same separate analyses. Step 2 gives each case its most
#' likely type in each dimension it answered and measures how often that
#' assignment is wrong (`classification_error`, one table per dimension,
#' rows the true type). Step 3 fits the profiles to the assigned types with
#' those tables held fixed, so the misclassification does not blur the
#' profiles. The types keep step 1's numbering. The standard errors include
#' the uncertainty of the tables, which were computed from step 1's
#' estimates (Bakk, Oberski & Vermunt, 2014); the variance with the tables
#' treated as known is kept in `se$threestep_V2`. The log-likelihood is
#' that of the assigned types, so compare it only with other three-step
#' fits (with `n_profiles = 1` as the baseline). A three-step fit does not
#' take `strata` or `cluster`.
#'
#' To relate an outcome or predictors to the profiles, fit in one step and
#' use the `n_steps` of [add_outcome()] or [add_covariates()].
#'
#' @section Identification:
#' The profiles are a latent class model of the table of types, so they need
#' at least three dimensions, as a latent class analysis needs at least three
#' items, and the profiles may not have more free parameters than that table
#' has cells. A request past that bound is refused.
#'
#' @section Missing data:
#' A case may miss single items or whole dimensions; those are summed out
#' under the assumption that they are missing at random. The printout counts
#' the cases missing each dimension.
#'
#' @param blocks A list of at least three matrices or data frames, one per
#'   dimension (or wave), the same cases in the same rows. Names, if given,
#'   label the dimensions.
#' @param n_types Integer vector, the number of types in each dimension (one
#'   number is recycled).
#' @param n_profiles Integer, the number of profiles. `1` fits the
#'   dimensions as separate latent class analyses, the baseline that
#'   [lr_test()] compares a profile model against.
#' @param measurement `"binary"` (items coded 0/1), `"ordinal"` (ordered
#'   categories coded from 0 or from 1) or `"continuous"` (scores, each type
#'   with its own mean and variance on every item), one value or one per
#'   block. Blocks of different kinds may be mixed in one model. As with any
#'   continuous mixture, a type can sit on one tied value of an item and run
#'   its variance to zero; the default priors (`bayes_constants`) keep the
#'   variances away from that boundary.
#' @param equal_measurement `FALSE` (the default) estimates each dimension's
#'   items on their own. `TRUE` holds the item parameters of each type
#'   (probabilities, or means and variances) equal across blocks, which
#'   needs the same items, item types and number of types in every block:
#'   the waves form in Details.
#' @param n_steps `1` (the default) fits everything at once; `2` fits each
#'   dimension's types first and holds them fixed; `3` assigns types and
#'   corrects for the classification error. See "Two- and three-step
#'   estimators".
#' @param smoothing,bayes_constants,n_init,random_state,n_cores,se As in
#'   [fit_lta()].
#' @param ... Further arguments for [fit_lta()]: `weights`, `weight_type`,
#'   `strata`, `cluster`, `max_iter`, `tol`, `refine` (`strata` and
#'   `cluster` not with `n_steps = 3`).
#'
#' @return An object of class `higher_order` (inheriting from `lta_model`, so
#'   [lr_test()] and the information criteria apply), with `n_types`,
#'   `n_profiles`, `profile_sizes`, `profiles` (one matrix per dimension, the
#'   probability of each type given each profile; see [profile_table()]) and
#'   `missing_dimensions`. [add_outcome()] relates a distal outcome to the
#'   profiles and [add_covariates()] predicts them, both holding this fit
#'   fixed.
#'
#' @references
#' Bakk, Z., & Kuha, J. (2018). Two-step estimation of models between latent
#' classes and external variables. *Psychometrika*, 83(4), 871-892.
#' \doi{10.1007/s11336-017-9592-7}
#'
#' Bakk, Z., Oberski, D. L., & Vermunt, J. K. (2014). Relating latent class
#' assignments to external variables: Standard errors for correct inference.
#' \emph{Political Analysis}, \emph{22}(4), 520–540. \doi{10.1093/pan/mpu003}
#'
#' Chung, H., Anthony, J. C., & Schafer, J. L. (2011). Latent class profile
#' analysis: An application to stage sequential processes in early onset
#' drinking behaviours. *Journal of the Royal Statistical Society: Series A*,
#' 174(3), 689-712. \doi{10.1111/j.1467-985X.2010.00674.x}
#'
#' Vermunt, J. K. (2010). Latent class modeling with covariates: Two improved
#' three-step approaches. *Political Analysis*, 18(4), 450-469.
#' \doi{10.1093/pan/mpq025}
#'
#' @examples
#' \donttest{
#' set.seed(1)
#' n <- 900
#' prof <- sample(1:2, n, TRUE)
#' blk <- lapply(1:3, function(d) {
#'   type <- ifelse(runif(n) < ifelse(prof == 1, 0.85, 0.15), 1, 2)
#'   sapply(1:4, function(j) rbinom(n, 1, ifelse(type == 1, 0.8, 0.2)))
#' })
#' names(blk) <- c("work", "family", "health")
#' fit <- fit_higher_order(blk, n_types = 2, n_profiles = 2, n_init = 5,
#'                         random_state = 1)
#' fit
#' }
#' @export
fit_higher_order <- function(blocks, n_types = 2, n_profiles = 2,
                             measurement = c("binary", "ordinal"),
                             equal_measurement = FALSE,
                             n_steps = 1,
                             smoothing = 1.0,
                             bayes_constants = NULL,
                             n_init = 20,
                             random_state = NULL,
                             n_cores = .default_n_cores(),
                             se = TRUE,
                             ...) {
  .ho_check_dots(...names(), ...length())
  n_steps <- as.integer(n_steps)[1L]
  if (is.na(n_steps) || !(n_steps %in% 1:3))
    stop("`n_steps` must be 1, 2 or 3.", call. = FALSE)
  if (n_steps == 3L && any(c("strata", "cluster") %in% ...names()))
    stop("`n_steps = 3` does not take `strata` or `cluster` yet. Use ",
         "`n_steps = 1` or `2` with a survey design.", call. = FALSE)
  if (!is.list(blocks) || is.data.frame(blocks) || length(blocks) < 3L)
    stop("`blocks` must be a list of at least three item blocks, one per ",
         "dimension: the profiles are a latent class model of the dimensions' ",
         "types, and like any latent class model they need three indicators.",
         call. = FALSE)
  D <- length(blocks)
  B <- lapply(blocks, as.matrix)
  n <- nrow(B[[1L]])
  if (any(vapply(B, nrow, 1L) != n))
    stop("Every block in `blocks` must have the same number of rows (cases).",
         call. = FALSE)
  dim_names <- names(blocks)
  if (is.null(dim_names) || any(!nzchar(dim_names)))
    dim_names <- sprintf("dimension %d", seq_len(D))
  Ks <- as.integer(rep_len(n_types, D))
  if (anyNA(Ks) || any(Ks < 2L))
    stop("`n_types` must be whole numbers of at least 2, one per block.",
         call. = FALSE)
  C <- as.integer(n_profiles)[1L]
  if (is.na(C) || C < 1L)
    stop("`n_profiles` must be a whole number of at least 1.", call. = FALSE)
  # The profiles are an LCA of the D-way table of types: no more free
  # parameters than that table has cells.
  top_free <- (C - 1L) + C * sum(Ks - 1L)
  if (top_free > prod(Ks) - 1L)
    stop(sprintf(paste0(
      "%d profiles over these dimensions are not identified: they have %d ",
      "free probabilities, and the table of types they describe has only %d ",
      "cells to fit. Use fewer profiles, or more types or dimensions."),
      C, top_free, prod(Ks) - 1L), call. = FALSE)

  ms <- if (missing(measurement)) rep("binary", D) else rep_len(measurement, D)
  bad_m <- setdiff(ms, c("binary", "ordinal", "continuous"))
  if (length(bad_m))
    stop("`measurement` must be \"binary\", \"ordinal\" or \"continuous\" ",
         "for every block.", call. = FALSE)
  J <- vapply(B, ncol, 1L)
  if (isTRUE(equal_measurement)) {
    if (length(unique(Ks)) > 1L || length(unique(J)) > 1L ||
        length(unique(ms)) > 1L)
      stop("`equal_measurement = TRUE` holds each type's item parameters ",
           "equal across blocks, so every block needs the same number of ",
           "items, the same item type and the same number of types.",
           call. = FALSE)
  }
  # The dimensions are exchangeable given the profile, so they are fitted
  # with the one with the most types first: occasion 1 then needs no padded
  # statuses, only the later occasions' closed destinations. Everything
  # reported is put back in the user's order; `occasion[d]` is where user
  # dimension d sits in the fit.
  perm <- order(-Ks)
  occasion <- match(seq_len(D), perm)
  B <- B[perm]; Ks <- Ks[perm]; ms <- ms[perm]; J <- J[perm]

  # The categorical blocks share one emission family: binary and ordinal
  # blocks together are fitted as ordinal items, a binary item being the
  # two-category case. The ordinal emission reads categories from 1.
  # Continuous blocks (a mean and a variance per type and item) are one
  # Gaussian family; beside categorical blocks the occasion model is a
  # mixed block, the categorical items in one sub-model and the continuous
  # ones in the other, as in fit_joint_classes().
  cont <- ms == "continuous"
  continuous <- all(cont)
  mixed <- any(cont) && !continuous
  ordinal <- "ordinal" %in% ms
  cat_fam <- if (ordinal) "ordinal" else "binary"
  meas <- if (continuous) "continuous" else cat_fam
  up <- function(M) apply(M, 2, function(x)
    if (isTRUE(min(x, na.rm = TRUE) == 0)) x + 1 else x)
  # A binary block of a mixed fit is read as 0/1, so a 1/2 item comes down.
  down <- function(M) apply(M, 2, function(x)
    if (all(x[!is.na(x)] %in% 1:2)) x - 1 else x)
  if (ordinal) B[!cont] <- lapply(B[!cont], up)
  else if (mixed) B[!cont] <- lapply(B[!cont], down)
  n_cat <- function(M) apply(M, 2, function(x)
    if (all(is.na(x))) NA_real_ else max(x, na.rm = TRUE))

  # Paired: occasion d carries block d, padded with empty columns to the
  # longest block. Stacked: every item its own column, every occasion
  # carrying every column with the other blocks' all missing, measurement
  # held equal across occasions (each item is observed at one occasion only,
  # so the equality restricts nothing). Stacked whenever paired would put
  # items with different numbers of categories in one column position.
  # A mixed fit is always stacked: each occasion holds both sub-models. An
  # all-continuous fit is stacked when the blocks differ in length: a padded
  # continuous column has no observed spread, and the variance prior is
  # scaled by each item's spread.
  Jm <- max(J)
  stacked <- mixed || (continuous && !isTRUE(equal_measurement) &&
                         length(unique(J)) > 1L)
  if (!stacked && ordinal && !isTRUE(equal_measurement)) {
    cats <- lapply(B, function(M) c(n_cat(M), rep(NA, Jm - ncol(M))))
    cm <- do.call(rbind, cats)
    stacked <- any(apply(cm, 2, function(v) length(unique(v[!is.na(v)])) > 1L))
  }
  # The stacked columns, block by block: the categorical blocks first, then
  # the continuous ones (a mixed block lists its families in that order),
  # each in the fit's order. `col_dim` is the fit occasion each column
  # belongs to, `col_item` its position in that block.
  grp <- c(which(!cont), which(cont))
  col_dim <- rep(grp, J[grp])
  col_item <- unlist(lapply(grp, function(e) seq_len(J[e])))
  if (stacked) {
    X <- do.call(cbind, lapply(seq_len(D), function(d)
      do.call(cbind, lapply(grp, function(e)
        if (e == d) B[[e]] else matrix(NA_real_, n, J[e])))))
    if (mixed) {
      cat_cols <- sum(J[!cont])
      sub <- list(model = cat_fam, n_columns = cat_cols)
      if (ordinal)
        sub$cats <- as.integer(unlist(lapply(grp[seq_len(sum(!cont))],
                                             function(e) n_cat(B[[e]]))))
      meas <- stats::setNames(
        list(sub, list(model = "continuous", n_columns = sum(J[cont]))),
        c(cat_fam, "continuous"))
    }
  } else {
    X <- do.call(cbind, lapply(B, function(M)
      cbind(M, matrix(NA_real_, n, Jm - ncol(M)))))
  }
  K <- max(Ks)

  # Padding: types past K_d at dimension d, destinations closed from every
  # origin (occasion 1 has the most types, so it has none).
  forb <- NULL
  if (any(Ks[-1L] < K)) {
    forb <- lapply(Ks[-1L], function(k) {
      m <- matrix(FALSE, K, K)
      if (k < K) m[, (k + 1L):K] <- TRUE
      m
    })
  }
  padded <- any(Ks < K) || stacked || any(J < Jm)

  # With one profile there is no structural model: the two-step is the
  # one-step fit, the separate latent class analyses. The three-step is not:
  # its one-profile fit is step 3's model of the assigned types with every
  # dimension independent, the baseline other three-step fits are compared
  # with, on the same scale.
  two <- n_steps == 2L && C > 1L
  three <- n_steps == 3L
  # One name per column of an occasion, unique, so every reported row can be
  # traced to its column: a stacked occasion's columns are the items
  # themselves; a paired column position carries a different item in each
  # dimension (the same item at each wave under equal measurement).
  own <- function(e) colnames(B[[e]]) %||%
    sprintf("%s item %d", dim_names[perm[e]], seq_len(J[e]))
  inm <- if (stacked) make.unique(unlist(lapply(grp, own)))
         else if (isTRUE(equal_measurement)) make.unique(own(1L))
         else sprintf("item %d", seq_len(Jm))
  run <- function(..., .C = C, .se = se)
    fit_lta(X, n_statuses = K, times = D, n_classes = .C, item_names = inm,
            measurement = meas,
            measurement_invariance = if (stacked || isTRUE(equal_measurement))
              "full" else "none",
            forbidden_transitions = forb,
            .transition_free = TRUE,
            .prior_statuses = if (padded) Ks,
            smoothing = smoothing, bayes_constants = bayes_constants,
            n_cores = n_cores, se = .se, ...)
  # Step 1 searched dimension by dimension (.ho_fit_lcas()); NULL under equal
  # measurement, or where an analysis cannot be fitted, and the estimators
  # then search step 1 as before.
  writer <- NULL
  if (!isTRUE(equal_measurement) &&
      !isFALSE(getOption("mixtureEM.ho_step1_lcas", TRUE))) {
    lcas <- tryCatch(.ho_fit_lcas(B, Ks, cont, cat_fam, smoothing,
                                  bayes_constants, n_init, random_state,
                                  n_cores, weights = list(...)[["weights"]]),
                     error = function(e) NULL)
    if (!is.null(lcas)) writer <- .ho_lca_writer(lcas, J, stacked, col_dim)
  }
  if (three) {
    fit <- .ho_threestep(run, B, Ks, C, forb, smoothing = smoothing,
                         n_init = n_init, random_state = random_state,
                         n_cores = n_cores, se = se, writer = writer, ...)
  } else if (two || is.null(writer)) {
    fit <- run(n_steps = if (two) 2L else 1L, .twostep_independent = two,
               .twostep_writer = if (two) writer,
               n_init = n_init, random_state = random_state, ...)
  } else {
    # One step. The donor is the step-1 fit (one profile) or the two-step
    # fit built on it; it joins the random starts as one more.
    donor <- tryCatch(suppressMessages(
      if (C == 1L)
        run(.se = FALSE, .start_writer = writer, n_init = 1L,
            random_state = random_state, ...)
      else
        run(.se = FALSE, n_steps = 2L, .twostep_independent = TRUE,
            .twostep_writer = writer, n_init = n_init,
            random_state = random_state, ...)),
      error = function(e) NULL)
    fit <- run(n_steps = 1L, n_init = n_init, random_state = random_state,
               .extra_starts = if (!is.null(donor)) list(.ho_slim_donor(donor)),
               .diverse_writer = if (C > 1L &&
                 !isFALSE(getOption("mixtureEM.ho_diverse_starts", TRUE))) writer,
               ...)
  }
  if (!three) {
    if (!two)
      fit <- .ho_order_labels(fit, run, Ks,
                              types = !isTRUE(equal_measurement),
                              col_dim = if (stacked) col_dim, ...)
  }

  # The padding's parameters touch no data: out of the count and every
  # criterion built on it, on the fit and on a two-step's step 1 alike.
  uncount <- function(f) {
    pad <- .ho_padding_n_params(f, Ks, J, Jm, K, D, stacked,
                                isTRUE(equal_measurement), ncol(X), col_dim)
    if (pad > 0L) {
      f$n_params <- f$n_params - as.integer(pad)
      f$metrics$n_params <- f$n_params
      fresh <- .lta_metrics(f)
      for (nm in intersect(c("aic", "bic", "caic", "awe", "aic3", "icl", "sabic"),
                           names(fresh)))
        f$metrics[[nm]] <- fresh[[nm]]
    }
    f
  }
  # A three-step's step 3 estimates no item parameter, padded or not.
  if (!three) fit <- uncount(fit)
  if (inherits(fit$step1, "lta_model")) fit$step1 <- uncount(fit$step1)

  # P(type | profile), one matrix per dimension, profiles in rows.
  prof <- lapply(seq_len(D), function(d) {
    P <- t(vapply(seq_len(C), function(c)
      if (d == 1L) fit$delta_c[[c]][seq_len(Ks[1L])]
      else fit$tau_c[[c]][[d - 1L]][1L, seq_len(Ks[d])], numeric(Ks[d])))
    if (Ks[d] == 1L) P <- t(P)
    dimnames(P) <- list(sprintf("Profile %d", seq_len(C)),
                        sprintf("Type %d", seq_len(Ks[d])))
    P
  })
  prof <- prof[occasion]
  names(prof) <- dim_names
  sizes <- if (C > 1L) as.vector(fit$class_weights) else 1
  names(sizes) <- sprintf("Profile %d", seq_len(C))
  # Their standard errors, read off the fit's own: occasion 1 is the initial
  # status, occasion d the transition into it (every origin row the same).
  pse <- fit$se$prob_se
  prof_se <- NULL; sizes_se <- NULL
  if (!is.null(pse)) {
    blk <- function(d, c) {
      cl <- if (C > 1L) sprintf("class %d", c)
      nm <- if (d == 1L) { if (is.null(cl)) "delta" else sprintf("delta[%s]", cl) }
            else sprintf("tau(%d)[from 1%s]", d - 1L,
                         if (is.null(cl)) "" else paste0(", ", cl))
      v <- pse[[nm]]
      if (length(v) >= Ks[d]) v[seq_len(Ks[d])] else rep(NA_real_, Ks[d])
    }
    prof_se <- lapply(seq_len(D), function(d) {
      S <- matrix(t(vapply(seq_len(C), function(c) blk(d, c), numeric(Ks[d]))),
                  C, Ks[d])
      dimnames(S) <- dimnames(prof[[match(d, occasion)]])
      S
    })[occasion]
    names(prof_se) <- dim_names
    sizes_se <- if (C > 1L && length(pse$class) == C) pse$class else
      if (C == 1L) 0
    if (!is.null(sizes_se)) names(sizes_se) <- names(sizes)
  }

  fit$higher_order <- list(dimensions = dim_names, n_items = J[occasion],
                           measurement = ms[occasion], stacked = stacked,
                           col_dim = col_dim, col_item = col_item,
                           equal_measurement = isTRUE(equal_measurement),
                           occasion = occasion,
                           item_names = lapply(blocks, function(b)
                             colnames(as.matrix(b))))
  fit$n_types <- Ks[occasion]
  fit$n_profiles <- C
  if (three) {
    fit$classification_error <- fit$classification_error[occasion]
    names(fit$classification_error) <- dim_names
  }
  fit$profile_sizes <- sizes
  fit$profiles <- prof
  fit$profile_sizes_se <- sizes_se
  fit$profiles_se <- prof_se
  fit$missing_dimensions <- stats::setNames(
    vapply(B, function(M) sum(rowSums(!is.na(M)) == 0L), 1L)[occasion],
    dim_names)
  class(fit) <- c("higher_order", class(fit))
  fit
}

# The three-step estimator (Vermunt, 2010, ML correction). Step 1 is the
# one-profile fit, which is each dimension's own latent class analysis,
# since without profiles the dimensions are independent. Step 2 gives each
# case its most likely type in every dimension it was observed on and
# measures how often that assignment is wrong (.ho_threestep_tables()).
# Step 3 fits the profiles to the assigned types, each dimension's assigned
# type an indicator whose response probabilities are that table, held fixed:
# the fixed-emission model of fit_lta(), here with profiles above a chain
# that has no transition structure. The profiles are numbered by size; the
# types keep step 1's numbers, which are what the tables are written in.
# `B` and `Ks` are in the fit's occasion order; `run` is fit_higher_order()'s
# closure for the one-step model, called with one profile.
.ho_threestep <- function(run, B, Ks, C, forb, smoothing, n_init,
                          random_state, n_cores, se, writer = NULL, ...) {
  K <- max(Ks); D <- length(Ks)
  # Step 1 is the two-step's: from the separate analyses where they ran.
  step1 <- if (!is.null(writer))
    run(.C = 1L, .start_writer = writer, n_init = 1L,
        random_state = random_state, ...)
  else run(.C = 1L, n_init = n_init, random_state = random_state, ...)
  tabs <- .ho_threestep_tables(step1, B, Ks, list(...)[["weights"]])
  run3 <- function(...)
    fit_lta(tabs$W, n_statuses = K, times = D, n_classes = C,
            item_names = "assigned type", measurement = "categorical",
            measurement_invariance = "none", forbidden_transitions = forb,
            .transition_free = TRUE, .fixed_emission = tabs$E,
            smoothing = smoothing, n_cores = n_cores, se = se, ...)
  fit <- run3(n_init = n_init, random_state = random_state, ...)
  fit <- .ho_order_labels(fit, run3, Ks, types = FALSE, ...)
  # The standard errors know step 1 was estimated: the tables were computed
  # from its posteriors, so they carry its sampling error into step 3 (Bakk,
  # Oberski and Vermunt, 2014; .lta_threestep_vcov(), R/lta_threestep.R, says
  # how). The assignments stay where step 2 put them; only the tables move
  # with step 1's parameters.
  if (!is.null(fit$se$vcov)) {
    s12 <- list(step1 = step1, assignment = "modal", correction = "ml",
                smoothing = smoothing,
                tables = function(gamma)
                  .ho_threestep_tables(list(gamma = gamma,
                                            missing_data = step1$missing_data),
                                       B, Ks, list(...)[["weights"]],
                                       assigned = tabs$W)$E)
    fit <- .lta_threestep_attach_vcov(fit, s12)
  }
  if (!is.null(fit$se$method) && !isTRUE(fit$se$threestep))
    fit$se$method <- paste0(fit$se$method, "; the classification error ",
                            "of the assigned types is held fixed as known")
  fit$step1 <- step1
  fit$classification_error <- tabs$D
  fit$n_steps <- 3L
  fit
}

# Step 2 of the three-step: per dimension, each case's modal type over the
# dimension's real types (none for a case that answered none of its items),
# and the classification-error table D[k, m], the share of true type k
# assigned type m: the posterior of type k summed over the cases assigned m,
# over its sum across every case observed on the dimension, case weights
# included. Rows are true types, columns assigned ones, the orientation of
# the fixed emission. A padded true type (K > K_d) holds no case; its row is
# spread evenly over the real assigned types so it is a proper distribution
# and moves nothing.
.ho_threestep_tables <- function(step1, B, Ks, w = NULL, assigned = NULL) {
  n <- nrow(B[[1L]]); D <- length(Ks); K <- max(Ks)
  keep <- seq_len(n)
  er <- step1$missing_data$empty_rows
  if (length(er)) keep <- keep[-er]
  if (nrow(step1$gamma[[1L]]) != length(keep))
    stop("Internal: step 1's posteriors do not line up with the cases.",
         call. = FALSE)
  w <- if (is.null(w)) rep(1, n) else as.numeric(w)
  W <- matrix(NA_integer_, n, D)
  E <- Dt <- vector("list", D)
  for (d in seq_len(D)) {
    Kd <- Ks[d]
    P <- matrix(0, n, Kd)
    P[keep, ] <- step1$gamma[[d]][, seq_len(Kd), drop = FALSE]
    P <- P / pmax(rowSums(P), 1e-300)
    seen <- rowSums(!is.na(B[[d]])) > 0L
    seen[-keep] <- FALSE
    m <- if (is.null(assigned)) max.col(P, ties.method = "first") else assigned[, d]
    m[!seen] <- NA_integer_
    W[, d] <- m
    Pw <- P * (w * seen)
    num <- vapply(seq_len(Kd), function(a)
      colSums(Pw[which(m == a), , drop = FALSE]), numeric(Kd))
    tab <- matrix(num, Kd, Kd) / colSums(Pw)
    dimnames(tab) <- list(true = sprintf("Type %d", seq_len(Kd)),
                          assigned = sprintf("Type %d", seq_len(Kd)))
    Dt[[d]] <- tab
    M <- matrix(0, K, K)
    M[seq_len(Kd), seq_len(Kd)] <- tab
    if (Kd < K) M[(Kd + 1L):K, seq_len(Kd)] <- 1 / Kd
    E[[d]] <- M
  }
  list(W = W, E = E, D = Dt)
}

# Profiles numbered by size, largest first, as the classes of every other
# model are, and each dimension's types by prevalence, the most common
# first. The pieces of the fitted state are permuted and handed back to the
# engine as the start of one more run (`refine_from`), so the posteriors,
# standard errors and criteria are rebuilt by the code that built them
# rather than permuted piece by piece; the run starts at the maximum, and a
# log-likelihood that moves means the permutation missed a piece, in which
# case the fit is returned as it was. The search report is the original
# search's. A two-step fit keeps its labels: its variance reads step 2
# against step 1 in one order (fit_lta(), "keep_labels"). Types are sorted
# only where each dimension has item parameters of its own (`types`): under
# equal measurement a type's items are shared across dimensions, and one
# dimension's order would move the others'. In the stacked layout every
# column belongs to one dimension (`col_dim`, in the fit's order), so each
# column's rows follow its own dimension's order. `Ks` is the number of
# types at each occasion, in the fit's order.
.ho_order_labels <- function(fit, run, Ks, types, col_dim = NULL, ...) {
  w <- fit$class_weights
  C <- length(w)
  if (C < 2L) return(fit)
  o <- order(-w)
  D <- length(Ks); K <- fit$n_statuses
  share <- function(t, c) if (t == 1L) fit$delta_c[[c]] else fit$tau_c[[c]][[t - 1L]][1L, ]
  pt <- lapply(seq_len(D), function(t) {
    if (!types) return(seq_len(K))
    prev <- Reduce(`+`, lapply(seq_len(C), function(c) w[c] * share(t, c)))
    c(order(-prev[seq_len(Ks[t])]), seq_len(K)[-seq_len(Ks[t])])
  })
  same <- function(v) identical(v, seq_along(v))
  if (same(o) && all(vapply(pt, same, TRUE))) return(fit)
  don <- fit
  don$class_weights <- w[o]
  for (nm in c("delta_c", "tau_c", "tau_allowed_c")) don[[nm]] <- fit[[nm]][o]
  for (c in seq_len(C)) {
    don$delta_c[[c]] <- don$delta_c[[c]][pt[[1L]]]
    for (i in seq_len(D - 1L)) {
      don$tau_c[[c]][[i]] <- don$tau_c[[c]][[i]][pt[[i]], pt[[i + 1L]], drop = FALSE]
      don$tau_allowed_c[[c]][[i]] <-
        don$tau_allowed_c[[c]][[i]][pt[[i]], pt[[i + 1L]], drop = FALSE]
    }
  }
  # A type's item parameters are rows: probabilities, or a continuous
  # item's means and variances.
  if (types && is.null(col_dim)) for (t in seq_len(D))
    for (nm in c("pis", "means", "covariances")) {
      P <- don$mm$models[[t]]$parameters[[nm]]
      if (!is.null(P)) don$mm$models[[t]]$parameters[[nm]] <- P[pt[[t]], , drop = FALSE]
    }
  if (types && !is.null(col_dim)) for (t in seq_len(D))
    for (j in seq_along(col_dim))
      don$mm$models[[t]] <- .ho_permute_item_rows(don$mm$models[[t]], j,
                                                  pt[[col_dim[j]]])
  ref <- tryCatch(suppressMessages(run(refine_from = don, ...)),
                  error = function(e) NULL)
  if (is.null(ref) || abs(ref$loglik - fit$loglik) > 1e-6 * max(1, abs(fit$loglik)))
    return(fit)
  for (nm in c("n_starts", "n_replicated", "n_requested"))
    ref$metrics[[nm]] <- fit$metrics[[nm]]
  for (nm in c("refined_from", "call", "random_state")) ref[[nm]] <- fit[[nm]]
  ref
}

# Reorder the type rows of one column's item parameters (a stacked
# occasion model; in a mixed block, inside the sub-model that owns it).
.ho_permute_item_rows <- function(m, j, p) {
  own <- .item_owner(m, j)
  sm <- own$m; jl <- own$jl
  par <- sm$parameters
  if (!is.null(par$means)) {
    par$means[, jl] <- par$means[p, jl]
    par$covariances[, jl] <- par$covariances[p, jl]
  } else if (is.null(sm$cats)) {
    par$pis[, jl] <- par$pis[p, jl]
  } else {
    cc <- .ordinal_pis_cols(sm$cats, jl)
    par$pis[, cc] <- par$pis[p, cc, drop = FALSE]
  }
  sm$parameters <- par
  .item_owner_set(m, own, sm)
}

#' Plot what each profile of a higher-order model is made of
#'
#' One panel per dimension. Each profile is a bar, as wide as the profile is
#' large, split into the shares of that dimension's types: the picture of
#' which types go together in which profile.
#'
#' @param x A [fit_higher_order()] fit.
#' @param main Overall title.
#' @param type_labels Optional labels for the types, a character vector
#'   (used for every dimension) or a list with one vector per dimension.
#' @param colors Optional colours, recycled across types.
#' @param ... Ignored.
#' @return `x`, invisibly.
#' @importFrom graphics barplot par legend mtext
#' @export
plot.higher_order <- function(x, main = NULL, type_labels = NULL,
                              colors = NULL, ...) {
  P  <- x$profiles
  D  <- length(P)
  w  <- x$profile_sizes
  Km <- max(vapply(P, ncol, 1L))
  cols <- if (is.null(colors)) rep(.okabe_ito, length.out = Km)
          else rep(colors, length.out = Km)
  labs <- function(d) {
    l <- if (is.list(type_labels)) type_labels[[d]] else type_labels
    l %||% colnames(P[[d]])
  }
  old_par <- par(no.readonly = TRUE)
  on.exit(par(old_par))
  nr <- if (D <= 3L) 1L else 2L
  par(mfrow = c(nr, ceiling(D / nr)), mar = c(4, 4, 3, 1),
      oma = c(0, 0, if (is.null(main)) 0 else 2, 0))
  for (d in seq_len(D)) {
    Kd <- ncol(P[[d]])
    barplot(t(P[[d]]), width = w, space = 0.1, col = cols[seq_len(Kd)],
            names.arg = sprintf("%s\n%.0f%%", rownames(P[[d]]), 100 * w),
            ylim = c(0, 1.25), las = 1, ylab = "P(type | profile)",
            main = names(P)[d], cex.names = 0.8, border = NA)
    legend("top", legend = labs(d), fill = cols[seq_len(Kd)], horiz = TRUE,
           bty = "n", cex = 0.8, border = NA)
  }
  if (!is.null(main)) mtext(main, outer = TRUE, cex = 1.1, font = 2)
  invisible(x)
}

# measurement_estimates() on a higher-order fit: the transition model's table
# in this model's words. Occasions are dimensions (in the fit's order, put
# back in the user's), statuses are types, the item columns are each
# dimension's own items, and the padding -- a shorter block's empty columns,
# a smaller dimension's extra types -- is dropped. Stacked and waves fits
# hold the items equal across occasions, so their rows read "all"; a
# stacked item belongs to the dimension whose columns it sits in.
.ho_measurement_estimates <- function(fit, se) {
  # A three-step fit estimated its items in step 1, the dimensions' own
  # analyses; step 3 has only the classification-error tables.
  if (identical(fit$n_steps, 3L)) {
    s1 <- fit$step1
    s1$higher_order <- fit$higher_order
    s1$n_types <- fit$n_types
    fit <- s1
  }
  tab <- .lta_measurement_estimates(fit, se)
  V   <- attr(tab, "vcov"); method <- attr(tab, "method")
  ho  <- fit$higher_order
  D   <- length(ho$dimensions)
  ord <- order(ho$occasion)               # fit occasion o is user dimension ord[o]
  Ks  <- fit$n_types[ord]; J <- ho$n_items[ord]
  inames <- lapply(seq_len(D), function(u)
    ho$item_names[[u]] %||% sprintf("item %d", seq_len(ho$n_items[u])))[ord]
  # A mixed block names its continuous rows item@occasion and its binary
  # rows Item_j, j the column within the categorical sub-model, which comes
  # first in the layout.
  nm0 <- sub("@T[0-9]+$", "", tab$item)
  col <- match(nm0, fit$longitudinal$item_names)
  gen <- is.na(col) & grepl("^Item_[0-9]+$", nm0) & isTRUE(ho$stacked)
  col[gen] <- as.integer(sub("^Item_", "", nm0[gen]))
  if (all(is.na(col))) col <- suppressWarnings(as.integer(tab$item))
  o <- suppressWarnings(as.integer(sub("^T", "", tab$occasion)))
  if (isTRUE(ho$stacked)) {
    # Every occasion carries every column; the column map says whose it is
    # (categorical blocks first, then continuous ones). Where the table
    # repeats each item at every occasion (a mixed block; equal by
    # construction), the item's own occasion's row is kept.
    cd <- ho$col_dim %||% rep(seq_len(D), J)
    ci <- ho$col_item %||% unlist(lapply(J, seq_len))
    own <- cd[col]
    if (!all(is.na(o))) own[!is.na(o) & o != own] <- NA_integer_
    o <- own
    j <- ci[col]
  } else j <- col
  waves <- isTRUE(ho$equal_measurement)
  if (waves) o <- rep(1L, nrow(tab))
  keep <- !is.na(o) & !is.na(j) & j <= J[pmax(o, 1L)] &
    tab$status <= Ks[pmax(o, 1L)]
  out <- tab[keep, , drop = FALSE]
  ok  <- o[keep]; jk <- j[keep]
  out$occasion <- if (waves) "all" else ho$dimensions[ord][ok]
  out$item <- vapply(seq_along(ok), function(i) inames[[ok[i]]][jk[i]], "")
  names(out)[names(out) == "occasion"] <- "dimension"
  names(out)[names(out) == "status"] <- "type"
  # A mixed block's family column: the dimension already says it.
  out$block <- NULL
  # The user's order of dimensions (order() is stable within one).
  by <- order(match(out$dimension, ho$dimensions))
  out <- out[by, , drop = FALSE]
  rownames(out) <- NULL
  attr(out, "vcov") <- if (!is.null(V)) V[keep, keep, drop = FALSE][by, by, drop = FALSE]
  attr(out, "method") <- method
  out
}

# The parameters of the padding: a shorter block's empty columns, and the
# types past K_d at dimension d (in the fit's occasion order). Under equal
# measurement every occasion reads one parameter set and nothing is padded.
.ho_padding_n_params <- function(f, Ks, J, Jm, K, D, stacked, equal, n_col,
                                col_dim) {
  if (equal) return(0L)
  # What one cell of a column costs per type: one for a binary item,
  # categories - 1 for an ordinal one, two (mean and variance) for a
  # continuous one; a mixed block prices each sub-model's own columns.
  per_of <- function(m, n) if (!is.null(m$parameters$means)) rep(2L, n)
    else if (is.null(m$cats)) rep(1L, n) else as.integer(m$cats) - 1L
  per_col <- function(t) {
    m <- f$mm$models[[t]]
    if (inherits(m, "nested"))
      unlist(lapply(names(m$models), function(nm)
        per_of(m$models[[nm]], m$columns_per_model[[nm]])), use.names = FALSE)
    else per_of(m, n_col / D)
  }
  pad <- 0L
  for (d in seq_len(D)) {
    pc <- per_col(d)
    if (stacked) {
      pad <- pad + (K - Ks[d]) * sum(pc[col_dim == d])
    } else {
      if (J[d] < Jm) pad <- pad + K * sum(pc[(J[d] + 1L):Jm])
      pad <- pad + (K - Ks[d]) * sum(pc[seq_len(J[d])])
    }
  }
  as.integer(pad)
}

# `...` goes to fit_lta(); only the arguments that mean something for this
# model are let through.
.ho_check_dots <- function(nms, n) {
  if (n == 0L) return(invisible(NULL))
  if (is.null(nms) || any(!nzchar(nms)))
    stop("Every argument passed on through `...` must be named.", call. = FALSE)
  takes <- c("weights", "weight_type", "strata", "cluster", "max_iter", "tol",
             "refine")
  bad <- setdiff(nms[!startsWith(nms, ".")], takes)
  if (length(bad))
    stop(sprintf(paste0("fit_higher_order() does not take %s. It passes on ",
                        "only %s; see ?fit_higher_order."),
                 paste0("`", bad, "`", collapse = ", "),
                 paste0("`", takes, "`", collapse = ", ")), call. = FALSE)
  invisible(NULL)
}

#' Profile-of-profiles table of a higher-order latent class model
#'
#' The probability of each type of each dimension given each profile, the
#' table that says what a profile is made of, in long form.
#'
#' @param fit A [fit_higher_order()] fit.
#' @return A data frame with columns `dimension`, `type`, `profile` and
#'   `probability`, plus `profile_size`. When the fit has standard errors
#'   (`se = TRUE`, the default), `se` and `profile_size_se` give them.
#' @export
profile_table <- function(fit) {
  stopifnot(inherits(fit, "higher_order"))
  out <- do.call(rbind, lapply(seq_along(fit$profiles), function(d) {
    P <- fit$profiles[[d]]
    data.frame(dimension = names(fit$profiles)[d],
               type = rep(seq_len(ncol(P)), each = nrow(P)),
               profile = rep(seq_len(nrow(P)), ncol(P)),
               probability = as.vector(P),
               se = if (is.null(fit$profiles_se)) NA_real_
                    else as.vector(fit$profiles_se[[d]]),
               stringsAsFactors = FALSE)
  }))
  out$profile_size <- unname(fit$profile_sizes[out$profile])
  out$profile_size_se <- if (is.null(fit$profile_sizes_se)) NA_real_
                         else unname(fit$profile_sizes_se[out$profile])
  if (is.null(fit$profiles_se)) out$se <- out$profile_size_se <- NULL
  rownames(out) <- NULL
  out
}

#' @export
print.higher_order <- function(x, digits = 3, ...) {
  ho <- x$higher_order
  D <- length(ho$dimensions)
  cat(sprintf("Higher-order latent class model: %d profiles over %d dimensions\n",
              x$n_profiles, D))
  cat(sprintf("  %s: %d types, %d %s items\n", ho$dimensions, x$n_types,
              ho$n_items, ho$measurement), sep = "")
  if (ho$equal_measurement)
    cat("  Items held equal across blocks: a type means the same in each\n")
  if (identical(x$n_steps, 2L))
    cat("  Two-step: item probabilities fixed at each dimension's own analysis\n")
  if (identical(x$n_steps, 3L))
    cat("  Three-step: profiles fitted to each case's assigned types, their\n",
        "  classification error held fixed (see $classification_error)\n", sep = "")
  cat(sprintf("Log-likelihood %.3f, %d free parameters, BIC %.3f\n",
              x$metrics$ll, as.integer(x$n_params), x$metrics$bic))
  miss <- x$missing_dimensions[x$missing_dimensions > 0L]
  if (length(miss))
    cat(sprintf("Cases missing a whole dimension: %s\n",
                paste(sprintf("%s %d", names(miss), miss), collapse = ", ")))
  cat("\nProfile sizes\n")
  print(round(x$profile_sizes, digits))
  cat("\nWhat each profile is made of: P(type | profile)\n")
  for (d in seq_len(D)) {
    cat(sprintf("%s\n", ho$dimensions[d]))
    print(round(x$profiles[[d]], digits))
  }
  invisible(x)
}

# The inherited LTA summary speaks of occasions and transitions; this model
# has neither.
#' @export
summary.higher_order <- function(object, digits = 3, ...) {
  print.higher_order(object, digits = digits, ...)
  if (!is.null(object$profile_sizes_se) && object$n_profiles > 1L) {
    cat("\nProfile sizes with standard errors\n")
    print(data.frame(size = round(object$profile_sizes, digits),
                     se = round(object$profile_sizes_se, digits)))
    cat("profile_table() has every P(type | profile) with its standard error.\n")
  }
  invisible(object)
}

# ------------------------------------------------------------------------------
# Step 1 searched dimension by dimension
# ------------------------------------------------------------------------------
#
# With one profile the model's likelihood factorises into one latent class
# analysis per dimension, so step 1 (the model every estimator starts from)
# is searched as D separate analyses, each with its own restarts, as the
# joint model searches its two (.joint_fit_lcas(), R/joint_classes.R). A
# random restart of the stacked model has to land near the best solution in
# every dimension at once, and with several dimensions that each have more
# than one local maximum few do: on four YRBS domains with three types each,
# 1 of 20 restarts of the one-profile model reached its maximum, and the
# four-profile one-step search returned a point below the three-profile
# maximum. The separate analyses only decide where step 1 starts; step 1
# then runs once from their solution under its own objective, prior
# included. The one-step search gets the two-step fit built on that step 1
# as one more start, ranked with the random ones, so its answer can only
# improve. Not under equal measurement, where a type's items are shared
# across dimensions and the separate analyses would disagree on them.

# Fit each block's latent class analysis. `B` the blocks in the fit's order,
# already recoded as the fit reads them; `cont` which are continuous;
# `cat_fam` the categorical family ("binary" or "ordinal").
.ho_fit_lcas <- function(B, Ks, cont, cat_fam, smoothing, bayes_constants,
                         n_init, random_state, n_cores, weights = NULL) {
  bc <- bayes_constants %||% list()
  if (is.null(bc$latent)) bc$latent <- smoothing
  lapply(seq_along(B), function(d) {
    Y <- B[[d]]
    keep <- rowSums(!is.na(Y)) > 0L
    meas <- if (cont[d]) "continuous" else cat_fam
    args <- list(Y[keep, , drop = FALSE], n_classes = Ks[d], measurement = meas,
                 smoothing = smoothing, bayes_constants = bc, n_init = n_init,
                 random_state = random_state, n_cores = n_cores,
                 standard_errors = FALSE)
    if (!is.null(weights)) args$weights <- weights[keep]
    if (meas == "continuous") args$variances_equal <- FALSE
    if (meas == "ordinal")
      args$cats <- as.integer(apply(Y, 2, max, na.rm = TRUE))
    suppressWarnings(suppressMessages(do.call(fit_mixture, args)))
  })
}

# A start writer for fit_lta(`.start_writer`): the D analyses' solution
# written into a freshly drawn one-profile state. Dimension d's items take its
# analysis's parameters for its real types (paired: occasion d's model,
# columns 1..J_d; stacked: every occasion's model, the columns `col_dim`
# gives d); occasion 1's statuses and each later occasion's destinations
# take the analyses' type sizes. Padded types keep their draw; no case reads
# them.
.ho_lca_writer <- function(lcas, J, stacked, col_dim) {
  # Only the parameters travel with the writer: it reaches every restart's
  # worker inside fit_lta()'s arguments, and a whole fit carries its data.
  lcas <- lapply(lcas, function(f)
    list(n_components = f$n_components, weights = f$weights,
         mm = list(parameters = f$mm$parameters, cats = f$mm$cats)))
  function(state, X) {
    K <- state$n_statuses
    for (d in seq_along(lcas)) {
      f <- lcas[[d]]; Kv <- f$n_components
      cols <- if (stacked) which(col_dim == d) else seq_len(J[d])
      mods <- if (stacked) seq_along(state$mm$models) else d
      p <- f$mm$parameters$pis; fc <- f$mm$cats
      for (t in mods) {
        mt <- state$mm$models[[t]]
        for (j in seq_along(cols)) {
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
    pad <- function(w) c(w, numeric(K - length(w)))
    state$delta_c[[1L]] <- .lta_normalise(pad(lcas[[1L]]$weights), 0,
                                          allowed = state$delta_allowed)
    for (m in seq_along(state$tau_c[[1L]])) {
      P <- matrix(pad(lcas[[m + 1L]]$weights), K, K, byrow = TRUE) *
        state$tau_allowed_c[[1L]][[m]]
      ok <- rowSums(P) > 0
      state$tau_c[[1L]][[m]][ok, ] <- P[ok, , drop = FALSE] / rowSums(P)[ok]
    }
    state
  }
}

# The one-step search's extra start, without what a start never reads. The
# donor reaches every restart's worker inside fit_lta()'s arguments, once per
# restart, and a two-step fit carries its whole step-1 fit, its data and its
# posteriors: 9.6 MB on a 1,000-case model, which made the copying cost more
# than the search. .lta_refine_start() reads only parameters and design
# tables, all of which are kept.
.ho_diverse_start <- function(state) {
  # A random start of the profile model gives every profile nearly the same
  # mix of types: the transition-free start collapses each drawn matrix onto
  # its column means (.lta_random_start()). With the profiles alike, the first
  # E-step is driven by the items alone, so the types settle where each
  # dimension's own analysis puts them and the profiles are formed around
  # those. Where a dimension's types are only weakly pinned down by its own
  # items (three types on four binary items, Goodman 1974), the model's
  # maximum can need the profiles to move them, and no such start reaches it.
  # This start keeps the measurement model the writer gave it and draws each
  # profile its own composition, flat on the simplex (Dirichlet(1)), so the
  # profiles differ from the first step.
  K <- state$n_statuses
  flat <- function(allowed) .lta_normalise(stats::rgamma(K, 1), 0, allowed)
  for (c in seq_len(state$n_classes)) {
    state$delta_c[[c]] <- flat(state$delta_allowed)
    for (m in seq_along(state$tau_c[[c]])) {
      ok <- as.logical(state$tau_allowed_c[[c]][[m]][1L, ])
      state$tau_c[[c]][[m]] <- matrix(flat(ok), K, K, byrow = TRUE)
    }
  }
  state
}

.ho_slim_donor <- function(donor) {
  drop <- c("step1", "data", "gamma", "gamma_by_class", "xi", "xi_by_class",
            "class_posterior", "ll_case", "longitudinal", "call")
  donor[setdiff(names(donor), drop)]
}
