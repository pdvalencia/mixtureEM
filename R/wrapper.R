# ==============================================================================
# S3 User Wrappers and Pipeline Tools (LCA/LPA Mixture Engine)
# ==============================================================================

sort_model_classes <- function(model_state) {
  K <- model_state$n_components
  if (K <= 1) return(model_state)
  # A constraint table names its classes, so a constrained fit keeps the
  # numbering the table gives them (R/constraints.R).
  if (!is.null(model_state$mm$constraints)) return(model_state)
  # So does a class whose size is fixed in a group (R/group_prevalence.R).
  if (!is.null(model_state$sm$fixed)) return(model_state)
  # Located classes are numbered by their score, lowest first (R/located.R):
  # estimated scores can cross, and user scores can come in any order.
  loc_order <- NULL
  if (inherits(model_state$mm, "located")) {
    loc_order <- order(model_state$mm$parameters$class_scores[, 1L])
    if (identical(loc_order, seq_len(K))) return(model_state)
    model_state$mm$parameters$class_scores <-
      model_state$mm$parameters$class_scores[loc_order, , drop = FALSE]
  }

  # Classes tied across occasions for some cells only keep their numbers as a
  # set: sizes are sorted within the tied and the free classes, never across.
  new_order <- if (!is.null(loc_order)) loc_order
  else if (inherits(model_state$mm, "blocks") &&
                   length(model_state$mm$status_groups))
    .order_within_sets(model_state$weights, .blocks_exchangeable(model_state$mm, K))
  else order(model_state$weights, decreasing = TRUE)
  model_state$weights <- model_state$weights[new_order]

  # --- Sort flat measurement model parameters ---
  # Mixture regression keeps one coefficient set per outcome
  # (R/mixture_regression.R).
  if (inherits(model_state$mm, "mixreg"))
    model_state$mm <- .mr_permute(model_state$mm, new_order)
  # Linked categorical items (R/categorical_associations.R).
  if (inherits(model_state$mm, "cat_assoc"))
    model_state$mm <- .ca_reorder(model_state$mm, new_order)
  if (!is.null(model_state$mm$parameters[["pis"]])) {
    model_state$mm$parameters$pis <-
      model_state$mm$parameters$pis[new_order, , drop = FALSE]
  }
  # Direct covariate effects on the items (R/categorical_dif.R), one row per class.
  if (!is.null(model_state$mm$parameters[["dif_slopes"]])) {
    model_state$mm$parameters$dif_slopes <-
      model_state$mm$parameters$dif_slopes[new_order, , drop = FALSE]
  }
  # Gaussian LPA: also sort means and covariances
  if (!is.null(model_state$mm$parameters[["means"]])) {
    model_state$mm$parameters$means <-
      model_state$mm$parameters$means[new_order, , drop = FALSE]
  }
  if (!is.null(model_state$mm$parameters[["covariances"]])) {
    model_state$mm$parameters$covariances <-
      model_state$mm$parameters$covariances[new_order, , drop = FALSE]
  }
  # Poisson LCA: class-specific rates are indexed by class like pis and means
  if (!is.null(model_state$mm$parameters[["rates"]])) {
    model_state$mm$parameters$rates <-
      model_state$mm$parameters$rates[new_order, , drop = FALSE]
  }
  # Zero inflation, cross-sectional (K x items) or growth (K x design columns).
  if (!is.null(model_state$mm$parameters[["inflation"]])) {
    model_state$mm$parameters$inflation <-
      model_state$mm$parameters$inflation[new_order, , drop = FALSE]
  }
  # Negative binomial alpha: K x items, or K x occasions in a growth model.
  if (!is.null(model_state$mm$parameters[["overdispersion"]])) {
    model_state$mm$parameters$overdispersion <-
      model_state$mm$parameters$overdispersion[new_order, , drop = FALSE]
  }
  # LCGA: growth coefficients are one row per class, and the gaussian family's
  # residual variance is one entry per class.
  if (!is.null(model_state$mm$parameters[["coefs"]])) {
    model_state$mm$parameters$coefs <-
      model_state$mm$parameters$coefs[new_order, , drop = FALSE]
    model_state$mm$parameters$dispersion <-
      model_state$mm$parameters$dispersion[new_order]
  }
  # Binary growth mixture: one covariance factor per class, and the free
  # vector re-read from them in the new order; each class's quadrature
  # centres go with it.
  if (inherits(model_state$mm, "binary_growth")) {
    L <- model_state$mm$parameters$chol[new_order]
    # Fixed values and the growth-factor regressions belong to their class.
    if (!is.null(model_state$mm$psi_fixed)) {
      model_state$mm$psi_fixed <- model_state$mm$psi_fixed[new_order]
      model_state$mm <- .bg_attach_fixed(model_state$mm)
    }
    if (!is.null(model_state$mm$parameters[["gamma"]]))
      model_state$mm$parameters$gamma <-
        model_state$mm$parameters$gamma[new_order]
    model_state$mm <- .bg_set_psi(model_state$mm,
                                  .bg_psi_unmap(model_state$mm, L))
    ad <- model_state$mm$node_centres
    if (!is.null(ad)) {
      ad$m <- ad$m[new_order]; ad$S <- ad$S[new_order]
      model_state$mm$node_centres <- ad
    }
    if (!is.null(model_state$mm$node_rule))
      model_state$mm$node_rule <- model_state$mm$node_rule[new_order]
  }
  # GMM: growth-factor means are one row per class, residual variances one row
  # per class, and the growth-factor covariance one matrix per class. All are
  # stored per class even where a constraint makes the classes share a value, so
  # all are permuted unconditionally. The growth-factor regressions on
  # covariates are stored the same way and join them when there are any.
  if (!is.null(model_state$mm$parameters[["alpha"]])) {
    model_state$mm$parameters$alpha <-
      model_state$mm$parameters$alpha[new_order, , drop = FALSE]
    model_state$mm$parameters$theta <-
      model_state$mm$parameters$theta[new_order, , drop = FALSE]
    if (!is.null(model_state$mm$parameters[["theta_cov"]]))
      model_state$mm$parameters$theta_cov <-
        model_state$mm$parameters$theta_cov[new_order, , drop = FALSE]
    model_state$mm$parameters$psi <-
      model_state$mm$parameters$psi[new_order]
    # Fixed values belong to their class, not to its number.
    if (!is.null(model_state$mm$psi_fixed))
      model_state$mm$psi_fixed <- model_state$mm$psi_fixed[new_order]
    if (!is.null(model_state$mm$parameters[["gamma"]]))
      model_state$mm$parameters$gamma <-
        model_state$mm$parameters$gamma[new_order]
    if (!is.null(model_state$mm$parameters[["lambda"]]))
      model_state$mm$parameters$lambda <-
        model_state$mm$parameters$lambda[new_order]
    # A second-order growth model's class growth means and covariances
    # (R/second_order.R).
    if (!is.null(model_state$mm$parameters[["sog_alpha"]])) {
      model_state$mm$parameters$sog_alpha <-
        model_state$mm$parameters$sog_alpha[new_order, , drop = FALSE]
      model_state$mm$parameters$sog_psi <-
        model_state$mm$parameters$sog_psi[new_order]
    }
    # A factor mixture's reference class is the first (R/factor_mixture.R).
    model_state$mm <- .fmm_reanchor(model_state$mm, new_order)
  }

  # --- Sort nested measurement model sub-model parameters ---
  # The flat-parameter block above only touches model_state$mm$parameters, which
  # is empty for nested models.  Sub-model parameters live one level deeper at
  # model_state$mm$models[[name]]$parameters and must be sorted independently.
  # A block can itself be nested -- a multiple-group model whose items are of
  # mixed types holds one nested model per group -- so the sort recurses.
  sort_sub <- function(sub) {
    # Linked categorical items (R/categorical_associations.R): their `theta`
    # is a list over components, not a matrix.
    if (inherits(sub, "cat_assoc")) return(.ca_reorder(sub, new_order))
    # `alpha`, `theta`, `theta_cov`: a continuous block with residual
    # covariances (R/lpa_covariances.R), a structured-normal sub-model.
    for (nm in c("pis", "means", "covariances", "rates", "inflation",
                 "overdispersion", "alpha", "theta", "theta_cov"))
      if (!is.null(sub$parameters[[nm]]))
        sub$parameters[[nm]] <- sub$parameters[[nm]][new_order, , drop = FALSE]
    for (nm in c("psi", "gamma"))
      if (!is.null(sub$parameters[[nm]]))
        sub$parameters[[nm]] <- sub$parameters[[nm]][new_order]
    if (inherits(sub, c("nested", "blocks")))
      for (name in names(sub$models)) sub$models[[name]] <- sort_sub(sub$models[[name]])
    sub
  }
  if (inherits(model_state$mm, c("nested", "blocks"))) {
    for (name in names(model_state$mm$models))
      model_state$mm$models[[name]] <- sort_sub(model_state$mm$models[[name]])
  }

  # --- Sort structural model parameters ---
  if (!is.null(model_state$sm)) {

    sort_sm_params <- function(sm) {
      if (!is.null(sm$parameters[["beta"]])) {
        sm$parameters$beta <- sm$parameters$beta[new_order, , drop = FALSE]
        if (!is.null(sm$parameters[["hessian"]])) {
          H       <- sm$parameters$hessian
          D       <- ncol(sm$parameters$beta)
          idx_map <- as.vector(sapply(new_order, function(k) ((k-1)*D + 1):(k*D)))
          sm$parameters$hessian <- H[idx_map, idx_map, drop = FALSE]
        }
        # The survey-robust covariance is blocked by class in the same layout
        # as the Hessian, so it is permuted with the identical index map.
        if (!is.null(sm$parameters[["V_robust"]])) {
          Vr      <- sm$parameters$V_robust
          D       <- ncol(sm$parameters$beta)
          idx_map <- as.vector(sapply(new_order, function(k) ((k-1)*D + 1):(k*D)))
          sm$parameters$V_robust <- Vr[idx_map, idx_map, drop = FALSE]
        }
        # The permutation above moves the anchor class (wherever its all-zero
        # row landed) but does not choose it -- .fit_mnl()/m_step.covariate()
        # only ever guarantee it is the LAST row before this sort. Re-anchor
        # on the last row again so a fitted object's reference class is a
        # documented invariant, not whatever this particular fit's initial
        # class labels and this permutation happened to produce. A binomial
        # (target vs the rest) model's target is a class index and moves with
        # the sort; its reference is the last class unless that is the
        # target (.recenter_covariate_beta() redirects it).
        if (!is.null(sm$target)) sm$target <- match(sm$target, new_order)
        sm <- .recenter_covariate_beta(sm, K)
      }
      # The group-prevalence emission stores a G x K matrix of per-group class
      # probabilities: its *columns* are the classes, not its rows, so it is the
      # one structural parameter permuted on the second margin. `frozen` names
      # class indices and has to travel with it, or a fitted object reports a
      # restriction sitting on a different class from the one that carries it.
      if (inherits(sm, "group_prevalence") && !is.null(sm$parameters[["gamma"]])) {
        sm$parameters$gamma <- sm$parameters$gamma[, new_order, drop = FALSE]
        if (length(sm$frozen))
          sm$frozen <- sort(match(sm$frozen, new_order))
      }
      if (!is.null(sm$parameters[["pis"]])) {
        sm$parameters$pis <- sm$parameters$pis[new_order, , drop = FALSE]
      }
      if (!is.null(sm$parameters[["means"]])) {
        sm$parameters$means <- sm$parameters$means[new_order, , drop = FALSE]
      }
      if (!is.null(sm$parameters[["covariances"]])) {
        sm$parameters$covariances <-
          sm$parameters$covariances[new_order, , drop = FALSE]
      }
      if (!is.null(sm$parameters[["ses"]])) {
        if (inherits(sm, "distal_continuous_pooled")) {
          idx_p <- .distal_pooled_reorder_idx(sm, new_order,
                                              ncol(sm$parameters$ses))
          sm$parameters$ses[1, ] <- sm$parameters$ses[1, idx_p]
        } else {
          sm$parameters$ses <- sm$parameters$ses[new_order, , drop = FALSE]
        }
      }
      if (!is.null(sm$parameters[["Sigma_mu"]])) {
        sm$parameters$Sigma_mu <-
          sm$parameters$Sigma_mu[new_order, new_order, drop = FALSE]
      }
      if (!is.null(sm$parameters[["V_pmv"]])) {
        i3 <- c(new_order, length(new_order) + new_order,
                2L * length(new_order) + new_order)
        sm$parameters$V_pmv <- sm$parameters$V_pmv[i3, i3, drop = FALSE]
        sm$parameters$pk_step3 <- sm$parameters$pk_step3[new_order]
      }
      if (!is.null(sm$parameters[["cov_theta"]])) {
        # cov_theta is L x L, laid out like beta_pooled: intercepts, pooled
        # slopes, then one K-column block per class-specific ("moderated")
        # covariate. Intercepts and each moderated block are permuted by
        # class; pooled-slope rows/cols stay in place.
        idx <- .distal_pooled_reorder_idx(sm, new_order,
                                          nrow(sm$parameters$cov_theta))
        sm$parameters$cov_theta <-
          sm$parameters$cov_theta[idx, idx, drop = FALSE]
      }
      # Reorder the robust-sandwich hessian for distal_pooled / distal_regression.
      # This hessian is K x K (or larger) and is indexed by class in the
      # pre-sort order.  After sort_model_classes reorders beta_pooled, the
      # hessian must be permuted to match so that Sigma = pinv(-H) is aligned.
      # Its layout is beta_pooled's read row by row (.distal_reader_order()):
      # one block of L = K + D per non-reference category, the class
      # intercepts leading each block, so every block is permuted.
      if (!is.null(sm$parameters[["hessian"]]) &&
          inherits(sm, c("distal_pooled", "distal_regression"))) {
        H_sm  <- sm$parameters$hessian
        K_sm  <- sm$n_components
        L_sm  <- ncol(sm$parameters$beta_pooled %||% matrix(0, 0, nrow(H_sm)))
        if (L_sm < K_sm || nrow(H_sm) %% L_sm != 0L) L_sm <- nrow(H_sm)
        blk   <- c(new_order,
                   if (L_sm > K_sm) (K_sm + seq_len(L_sm - K_sm)) else integer(0))
        idx_h <- unlist(lapply(seq_len(nrow(H_sm) %/% L_sm), function(m)
          (m - 1L) * L_sm + blk))
        sm$parameters$hessian <- H_sm[idx_h, idx_h, drop = FALSE]
      }
      # A class-specific categorical outcome keeps one Hessian per class and
      # the covariance over all classes in class blocks (.store_categorical_vcov()).
      if (inherits(sm, "distal_regression")) {
        if (length(sm$parameters[["hessians"]]) == length(new_order))
          sm$parameters$hessians <- sm$parameters$hessians[new_order]
        Vo <- sm$parameters[["V_outcome"]]
        if (!is.null(Vo) && nrow(Vo) %% length(new_order) == 0L) {
          nk <- nrow(Vo) %/% length(new_order)
          io <- unlist(lapply(new_order, function(k) (k - 1L) * nk + seq_len(nk)))
          sm$parameters$V_outcome <- Vo[io, io, drop = FALSE]
        }
      }
      if (!is.null(sm$parameters[["betas"]])) {
        if (length(dim(sm$parameters$betas)) == 3) {
          sm$parameters$betas <- sm$parameters$betas[new_order, , , drop = FALSE]
        } else {
          sm$parameters$betas <- sm$parameters$betas[new_order, , drop = FALSE]
        }
      }
      if (!is.null(sm$parameters[["beta_pooled"]])) {
        if (inherits(sm, "distal_continuous_pooled")) {
          idx_p <- .distal_pooled_reorder_idx(sm, new_order,
                                              ncol(sm$parameters$beta_pooled))
          sm$parameters$beta_pooled[1, ] <- sm$parameters$beta_pooled[1, idx_p]
        } else {
          # Guard: when beta_pooled is a degenerate 0x0 placeholder (produced by
          # a constant-outcome distal_pooled model), there is nothing to reorder.
          if (nrow(sm$parameters$beta_pooled) > 0 &&
              ncol(sm$parameters$beta_pooled) >= K) {
            sm$parameters$beta_pooled[, 1:K] <-
              sm$parameters$beta_pooled[, new_order, drop = FALSE]
          }
        }
      }
      return(sm)
    }

    if (inherits(model_state$sm, "nested")) {
      for (name in names(model_state$sm$models))
        model_state$sm$models[[name]] <- sort_sm_params(model_state$sm$models[[name]])
    } else {
      model_state$sm <- sort_sm_params(model_state$sm)
    }
    # Step 1's own class regression (R/group_step3.R, R/dif_step3.R).
    if (!is.null(model_state$step1_sm))
      model_state$step1_sm <- sort_sm_params(model_state$step1_sm)
  }

  if (!is.null(model_state$log_resp))
    model_state$log_resp <- model_state$log_resp[, new_order, drop = FALSE]

  return(model_state)
}

#' Print Measurement Model Parameters
#'
#' @description
#' Prints a formatted table of the fitted measurement model parameters:
#' item-response probabilities for categorical models, or means for Gaussian
#' models. Results are broken down by latent class. Handles both flat and
#' nested (mixed) measurement models.
#'
#' For a growth model — \code{\link{fit_gmm}} or \code{\link{fit_lcga}} — the
#' measurement parameters are the growth-factor means, their variances and
#' covariances, the residual variances and the fitted trajectory, and those are
#' what the table holds. A parameter held equal across classes is repeated once
#' per class rather than reported once, so the table can be joined to anything
#' else indexed by class; the constraint is stated in the printed heading.
#'
#' @param object A fitted \code{mixture_model} object returned by
#'   \code{\link{fit_mixture}}.
#' @param scale For categorical indicators, what scale the item parameters are
#'   reported on. \code{"probability"} (the default) is unchanged from before
#'   this argument existed. \code{"logit"} reports \code{qlogis()} of the same
#'   table. \code{"effect"} reports the effect-coded parameterisation of the
#'   same table -- an item intercept plus one deviation per class, the
#'   deviations summing to zero -- for readers who think in log-linear terms;
#'   binary indicators only, since a polytomous item's effect coding is a
#'   modelling choice (ordinal with fixed scores, giving one class effect per
#'   class, versus nominal, giving one per category) that the package does
#'   not make for you, and a polytomous item under \code{"effect"} is refused
#'   with an error rather than guessed at. The \code{overall} column is
#'   dropped on the \code{"logit"} and \code{"effect"} scales, since the
#'   observed marginal has no meaningful transform there. Ignored for
#'   continuous means and count rates, which have no probability to rescale.
#' @param ... Passed to methods.
#'
#' @return Invisibly, a data frame in long format with one row per item,
#'   response category (polytomous items only, \code{NA} otherwise), and
#'   class: columns \code{block} (sub-model name for mixed measurement
#'   models, \code{NA} otherwise), \code{parameter} (\code{"probability"},
#'   \code{"mean"}, or \code{"rate"}; for a growth model
#'   \code{"growth_mean"}, \code{"growth_variance"},
#'   \code{"growth_covariance"}, \code{"growth_regression"},
#'   \code{"residual_variance"} or \code{"fitted"}), \code{item},
#'   \code{category}, \code{class}, \code{estimate}, and \code{overall}. The
#'   same numbers are printed as formatted tables.
#'
#'   \code{overall} is the observed marginal for the item — the weighted sample
#'   proportion beside a probability, the weighted sample mean beside a mean or
#'   a rate — repeated down the class rows so the frame stays joinable on
#'   \code{class}. It is what makes a conditional number readable: a class
#'   endorsing an item at .62 is unremarkable when the sample sits at .60 and is
#'   most of what defines the class when the sample sits at .12. It is
#'   \code{NA}, and the printed column is dropped, for a fit that does not store
#'   its raw indicators or whose item parameters cannot be matched to them by
#'   name.
#'
#' @examples
#' set.seed(1)
#' X <- matrix(rbinom(500, 1, 0.5), nrow = 100)
#' fit <- fit_mixture(X, n_components = 2, measurement = "binary")
#' measurement_summary(fit)
#' params <- measurement_summary(fit)   # reuse the table programmatically
#'
#' @export
measurement_summary <- function(object, ...) UseMethod("measurement_summary")

#' @rdname measurement_summary
#' @export
measurement_summary.default <- function(object,
                                        scale = c("probability", "logit",
                                                  "effect"),
                                        ...) {
  scale <- match.arg(scale)
  # Located classes report intercepts and slopes (R/located.R).
  if (inherits(object$mm, "located")) return(.loc_measurement_summary(object))
  if (identical(scale, "effect")) {
    poly <- .polytomous_block_names(object$mm)
    if (length(poly))
      stop("`scale = \"effect\"` is not supported yet for a polytomous ",
           "item: ", paste(poly, collapse = ", "), ". A polytomous item's ",
           "effect coding depends on whether it is ordinal (one class ",
           "effect per class) or nominal (one per category), which is a ",
           "modelling choice this function does not make for you. Use ",
           "`scale = \"logit\"` instead, or report probabilities.",
           call. = FALSE)
  }
  K <- object$n_components
  cat("=========================================================\n")
  cat("             MEASUREMENT MODEL PARAMETERS                \n")
  cat("=========================================================\n")

  collected      <- list()
  # Set by any block whose sample marginal could not be worked out, so the note
  # under the table is printed once however many blocks the model has.
  any_no_overall <- FALSE

  print_item_matrix <- function(mat, title, sub_model = NULL,
                                parameter = "estimate",
                                block = NA_character_,
                                intercept = NULL, show_overall = TRUE) {
    cat(sprintf("\n%s\n", title))
    item_names <- colnames(mat)
    base_items <- NULL
    categories <- NULL
    # Columns to show. A polytomous block pads every item out to its widest
    # item's category count; the padding is no category of that item, so it is
    # dropped here rather than printed as a row of zeros.
    keep       <- seq_len(ncol(mat))

    if (is.null(item_names)) {
      if (!is.null(sub_model) && !is.null(sub_model$max_val)) {
        M       <- sub_model$max_val
        n_items <- ncol(mat) / M
        base    <- sub_model$item_names
        if (is.null(base) || length(base) != n_items)
          base <- paste0("Poly_Item_", seq_len(n_items))
        item_names <- paste0(rep(base, each = M),
                             " (Cat ", rep(seq_len(M), times = n_items), ")")
        base_items <- rep(base, each = M)
        categories <- rep(seq_len(M), times = n_items)
        keep       <- .multinoulli_real_cols(sub_model)
        item_names <- item_names[keep]
        base_items <- base_items[keep]
        categories <- categories[keep]
      } else if (!is.null(sub_model) && !is.null(sub_model$cats) &&
                 ncol(mat) == sum(sub_model$cats)) {
        # An ordinal block holds each item's own number of categories, item
        # after item, with no padding to drop.
        cats <- as.integer(sub_model$cats)
        base <- sub_model$item_names
        if (is.null(base) || length(base) != length(cats))
          base <- paste0("Item_", seq_along(cats))
        base_items <- rep(base, cats)
        categories <- sequence(cats)
        item_names <- paste0(base_items, " (Cat ", categories, ")")
      } else {
        item_names <- paste0("Item_", 1:ncol(mat))
      }
    }
    if (is.null(base_items)) base_items <- item_names
    if (is.null(categories)) categories <- rep(NA_integer_, length(item_names))

    # Long indicator names widen the table only up to the shortening cap;
    # anything longer is abbreviated with a key printed under the table. The
    # returned data frame keeps the full names.
    disp    <- .shorten_labels(item_names, width = 30L)
    label_w <- max(20L, max(nchar(disp)))

    # The sample marginal goes between the label and the classes, so each row
    # reads as "here is the item overall, and here is how each class departs
    # from it" - which is the comparison the class parameters are for. Dropped
    # entirely, rather than filled with NAs, when it cannot be computed -- or
    # when the caller has already said it is meaningless on this scale.
    overall <- if (show_overall) .observed_marginals(object, mat, sub_model,
                                                      parameter) else NULL
    if (!is.null(overall) && length(overall) != ncol(mat)) overall <- NULL
    if (!is.null(overall)) overall <- overall[keep]
    mat <- mat[, keep, drop = FALSE]
    if (!is.null(intercept)) intercept <- intercept[keep]
    if (show_overall && is.null(overall)) any_no_overall <<- TRUE

    cat(sprintf("%-*s", label_w, "Indicator"))
    if (!is.null(intercept)) cat(" | Intercept")
    if (!is.null(overall)) cat(" | Overall")
    for (k in 1:K) cat(sprintf(" | Class %d", k))
    cat("\n")
    cat(paste0(rep("-", label_w + (K + !is.null(overall) +
                                    !is.null(intercept)) * 10),
               collapse = ""), "\n")

    for (j in 1:ncol(mat)) {
      cat(sprintf("%-*s", label_w, disp[j]))
      if (!is.null(intercept)) cat(sprintf(" | %7.3f", intercept[j]))
      if (!is.null(overall)) cat(sprintf(" | %7.3f", overall[j]))
      for (k in 1:K) cat(sprintf(" | %7.3f", mat[k, j]))
      cat("\n")
    }
    .cat_label_legend(disp, indent = "")

    # Long-format rows for the returned data frame. as.vector(mat) walks the
    # K x J matrix column by column, so class varies fastest within each item.
    J <- ncol(mat)
    collected[[length(collected) + 1L]] <<- data.frame(
      block     = rep(block, K * J),
      parameter = rep(parameter, K * J),
      item      = rep(base_items, each = K),
      category  = rep(categories, each = K),
      class     = rep(seq_len(K), times = J),
      estimate  = as.vector(mat),
      # Constant within item and category, repeated down the K class rows, so
      # the frame stays joinable on `class` and a per-class departure from the
      # marginal is a subtraction rather than a reshape. NA for a block whose
      # marginal could not be worked out; the column itself is always present,
      # since a data frame that gains and loses columns by fit is worse to
      # program against than one that carries an NA.
      overall   = rep(overall %||% rep(NA_real_, J), each = K),
      stringsAsFactors = FALSE)
  }

  # Title suffix and column suppression are the only places `scale` touches
  # anything outside the categorical-probability blocks themselves.
  scale_suffix <- switch(scale, probability = "",
                         logit = " (logit scale)", effect = " (effect-coded)")
  show_overall <- identical(scale, "probability")

  mm <- object$mm
  # Linked categorical items (R/categorical_associations.R) read as the flat
  # categorical family they report like: each item's within-class marginal
  # probabilities. Their associations are printed under the tables.
  ca_mm <- if (inherits(mm, "cat_assoc")) mm else
    if (inherits(mm, "nested")) Filter(.is_cat_assoc, mm$models)[1][[1]]
  mm <- .ca_view(mm) %||% mm
  # A multiple-group fit keeps one block per group, keyed G1, G2, ... in the
  # order of the group's levels; the titles name the level the user knows
  # (the returned frame keeps the key in `block`).
  glev <- object$group_info$levels
  title_of <- function(name) {
    q <- if (inherits(object$mm, "group_blocks") && grepl("^G[0-9]+$", name))
      as.integer(substring(name, 2L))
    if (length(q) && !is.na(q) && q <= length(glev))
      paste("group", glev[q]) else toupper(name)
  }
  if (inherits(mm, c("nested", "blocks"))) {
    for (name in names(mm$models)) {
      sub_mm <- .ca_view(mm$models[[name]]) %||% mm$models[[name]]
      if (!is.null(sub_mm$parameters$pis)) {
        tr <- .scale_categorical_block(sub_mm$parameters$pis, scale)
        print_item_matrix(tr$mat,
                          paste0("Categorical Probabilities: ", title_of(name),
                                 scale_suffix),
                          sub_mm, "probability", name,
                          intercept = tr$intercept, show_overall = show_overall)
      }
      if (!is.null(sub_mm$parameters$means))
        print_item_matrix(sub_mm$parameters$means,
                          paste("Continuous Means:", title_of(name)),
                          sub_mm, "mean", name)
      # A continuous block with residual covariances (R/lpa_covariances.R).
      # Or one per occasion of fit_rmlca(residual_covariances =).
      rc <- if (!is.null(object$occasion_covariances) && .is_lpa_cov(sub_mm))
        .lta_cov_report(sub_mm, object$occasion_covariances, "Class") else
          object$residual_covariances
      if (.is_lpa_cov(sub_mm) && !is.null(rc)) {
        hd <- paste0(": ", title_of(name))
        print_item_matrix(rc$means, paste0("Continuous Means", hd), NULL,
                          "mean", name, show_overall = FALSE)
        print_item_matrix(rc$variances, sprintf("Within-class Variances (%s)%s",
          if (rc$variances_equal) "equal across classes" else "class-varying",
          hd), NULL, "variance", name, show_overall = FALSE)
        print_item_matrix(rc$covariances,
          sprintf("Within-class Residual Covariances (%s)%s",
                  if (rc$covariances_equal) "equal across classes" else
                    "class-varying", hd), NULL, "covariance", name,
          show_overall = FALSE)
        print_item_matrix(rc$correlations,
                          paste0("Within-class Residual Correlations (implied)", hd),
                          NULL, "correlation", name, show_overall = FALSE)
      }
      if (!is.null(sub_mm$parameters$rates))
        print_item_matrix(sub_mm$parameters$rates,
                          paste("Count Rates:", title_of(name)),
                          sub_mm, "rate", name)
    }
  } else if (!is.null(object$residual_covariances$groups)) {
    # A multiple-group fit (R/lpa_covariances.R): each group's tables.
    rc <- object$residual_covariances
    for (g in names(rc$groups)) {
      gr <- rc$groups[[g]]; hd <- paste0(" (GROUP ", g, ")")
      print_item_matrix(gr$means, paste0("CONTINUOUS MEANS", hd), NULL, "mean",
                        g, show_overall = FALSE)
      print_item_matrix(gr$variances, sprintf("WITHIN-CLASS VARIANCES (%s)%s",
        if (rc$variances_equal) "equal across classes" else "class-varying", hd),
        NULL, "variance", g, show_overall = FALSE)
      print_item_matrix(gr$covariances,
        sprintf("WITHIN-CLASS RESIDUAL COVARIANCES (%s)%s",
                if (rc$covariances_equal) "equal across classes" else
                  "class-varying", hd), NULL, "covariance", g,
        show_overall = FALSE)
      print_item_matrix(gr$correlations,
                        paste0("WITHIN-CLASS RESIDUAL CORRELATIONS (implied)", hd),
                        NULL, "correlation", g, show_overall = FALSE)
    }
    if (length(rc$group_invariant))
      cat(sprintf("\nHeld equal across groups: %s.\n",
                  paste(rc$group_invariant, collapse = "; ")))
  } else if (!is.null(object$factor_mixture)) {
    # A factor mixture (R/factor_mixture.R).
    .fmm_print_summary(object$factor_mixture)
  } else if (!is.null(object$residual_covariances)) {
    rc <- object$residual_covariances
    print_item_matrix(rc$means, "CONTINUOUS MEANS", mm, "mean")
    print_item_matrix(rc$variances, sprintf("WITHIN-CLASS VARIANCES (%s)",
      if (rc$variances_equal) "equal across classes" else "class-varying"),
      mm, "variance", show_overall = FALSE)
    print_item_matrix(rc$covariances,
      sprintf("WITHIN-CLASS RESIDUAL COVARIANCES (%s)",
              if (rc$covariances_equal) "equal across classes" else
                "class-varying"),
      mm, "covariance", show_overall = FALSE)
    print_item_matrix(rc$correlations,
                      "WITHIN-CLASS RESIDUAL CORRELATIONS (implied)",
                      mm, "correlation", show_overall = FALSE)
  } else {
    if (!is.null(mm$parameters$pis)) {
      tr <- .scale_categorical_block(mm$parameters$pis, scale)
      print_item_matrix(tr$mat, paste0("CATEGORICAL PROBABILITIES", scale_suffix),
                        mm, "probability",
                        intercept = tr$intercept, show_overall = show_overall)
    }
    if (!is.null(mm$parameters$means))
      print_item_matrix(mm$parameters$means, "CONTINUOUS MEANS", mm, "mean")
    if (!is.null(mm$parameters$rates))
      print_item_matrix(mm$parameters$rates, "COUNT RATES (lambda)", mm,
                        "rate")
    if (!is.null(mm$parameters$inflation))
      print_item_matrix(mm$parameters$inflation,
                        "ZERO INFLATION (probability of a structural zero)", mm,
                        "inflation", show_overall = FALSE)
    if (!is.null(mm$parameters$overdispersion))
      print_item_matrix(mm$parameters$overdispersion,
                        "OVERDISPERSION (alpha, shared by the classes)", mm,
                        "overdispersion", show_overall = FALSE)
  }
  if (!is.null(ca_mm)) .print_ca_report(.ca_report(ca_mm))
  if (any_no_overall)
    cat("\nThe Overall column, holding the observed marginal for each item, is ",
        "omitted above: this fit either does not store its raw indicators - in ",
        "which case refitting with the current version enables it - or holds ",
        "item parameters that cannot be matched to them by name, as a ",
        "multiple-group measurement model does.\n", sep = "")
  if (!is.null(object$missing_data) && isTRUE(object$missing_data$any_missing)) {
    md <- object$missing_data
    cat(sprintf("\nMissing data: %d of %d cells (%.1f%%) across %d item%s, handled via %s.\n",
                md$n_missing, md$n_cells, 100 * md$prop_missing,
                md$n_items_affected, if (md$n_items_affected == 1L) "" else "s",
                md$handled_by))
  }
  .print_recode_note(object$binary_recode)
  tab <- do.call(rbind, collected)
  # A constrained fit marks its fixed and tied rows (R/constraints.R), and a
  # value fixed at 0 or 1 is not a boundary estimate.
  if (!is.null(mm$constraints) && !is.null(tab)) {
    tab$constrained <- .constraints_row_labels(mm, nrow(tab), tab$block)
    lab <- tab$constrained[!is.na(tab$constrained)]
    # Items constrained through their thresholds (R/ordinal_constraints.R)
    # are counted as items: their rows are probabilities, not the thresholds.
    n_thr <- length(unique(tab$item[tab$constrained %in% "threshold"]))
    lab <- lab[lab != "threshold"]
    # A mirrored cell ("1 - e") belongs to the tie of its label.
    n_tie <- length(unique(sub("^1 - ", "", lab[lab != "fixed"])))
    n_fix <- sum(lab == "fixed"); n_eq <- sum(lab != "fixed")
    s <- function(n, one, many) sprintf("%d %s", n, if (n == 1L) one else many)
    # Only the kinds of constraint the fit has.
    parts <- c(if (n_fix) paste(s(n_fix, "parameter", "parameters"), "fixed"),
               if (n_eq) sprintf("%d held equal in %s", n_eq, s(n_tie, "tie", "ties")),
               if (n_thr) paste(s(n_thr, "item", "items"), "through",
                                if (n_thr == 1L) "its thresholds" else "their thresholds"))
    if (length(parts))
      cat(sprintf("\nConstrained: %s (column `constrained`).\n",
                  paste(parts, collapse = "; ")))
  }
  if (!isTRUE(object$.ri_fit))
    .print_boundary_note(if (is.null(tab$constrained)) tab else
      tab[!(tab$constrained %in% "fixed"), , drop = FALSE])
  cat("=========================================================\n")
  invisible(tab)
}

# Names of any polytomous categorical blocks in a measurement model, or
# character(0) if every categorical block is binary. A block counts as
# polytomous when it stores a `max_val` -- the Bernoulli branch of
# `.categorical_item_probs()` (R/fit_diagnostics.R) has none, since a binary
# item's stored parameter is a single P(y = 1) rather than one probability
# per category.
.polytomous_block_names <- function(mm) {
  if (inherits(mm, c("nested", "blocks"))) {
    keep <- vapply(mm$models, function(sub)
      !is.null(sub$parameters$pis) && !is.null(sub$max_val), logical(1))
    return(names(mm$models)[keep])
  }
  if (!is.null(mm$parameters$pis) && !is.null(mm$max_val))
    return("the categorical block")
  character(0)
}

# Rescale a K x J block of binary item-response probabilities for
# measurement_summary()'s `scale` argument. "probability" is a no-op.
# "logit" is qlogis() elementwise and needs no restriction on the item type.
# "effect" is the effect coding of a binary item: an item intercept -- half
# the negative mean logit across classes, i.e. the reported category's
# intercept in the equivalent two-category coding, whose other category's
# intercept is this value's negative -- plus one class deviation per class,
# the deviations summing to zero by construction. The caller has already
# refused a polytomous block under "effect" before this is reached.
.scale_categorical_block <- function(mat, scale) {
  if (identical(scale, "probability")) return(list(mat = mat, intercept = NULL))
  logit <- stats::qlogis(mat)
  if (identical(scale, "logit")) return(list(mat = logit, intercept = NULL))
  mu <- colMeans(logit)
  list(mat = sweep(logit, 2, mu, "-"), intercept = -mu / 2)
}

# The observed marginal for each column of a block of item parameters, on the
# same scale as the parameters themselves: the weighted sample proportion for a
# probability, the weighted sample mean for a mean or a rate.
#
# This is what puts a conditional number in context. A class endorsing an item
# at .62 is unremarkable when everybody endorses it at .60 and is most of what
# defines the class when the sample sits at .12, and the table alone cannot tell
# those apart. The comparison is the reason the column is the *observed*
# marginal rather than the model-implied one, sum_k pi_k theta_jk: a
# model-implied column would be another number the model produced, and would
# agree with the class parameters by construction, which is exactly the property
# that makes it useless as a benchmark.
#
# The indicators are read as stored on the fit, which is after any binary
# recode, so a proportion here is of the same level the probability beside it
# is of. Returns NULL when the raw data is unavailable or the columns cannot be
# lined up; the caller then drops the column rather than printing NAs.
.observed_marginals <- function(object, mat, sub_model = NULL,
                                parameter = "estimate") {
  data <- object$data
  if (is.null(data) || !is.matrix(data) && !is.data.frame(data)) return(NULL)
  data <- as.matrix(data)
  if (nrow(data) == 0L) return(NULL)

  w <- object$sample_weights %||% rep(1, nrow(data))
  if (length(w) != nrow(data)) w <- rep(1, nrow(data))

  # Weighted mean over the observed cases of one column.
  wmean <- function(v) {
    ok <- !is.na(v)
    if (!any(ok) || sum(w[ok]) <= 0) return(NA_real_)
    sum(w[ok] * v[ok]) / sum(w[ok])
  }

  # Polytomous blocks hold M columns per item, laid out item-major, and the
  # marginal for column (j-1)*M + m is the share of cases answering m to item j.
  # data.matrix() codes the categories 1..M, which is what max_val counts.
  if (identical(parameter, "probability") && !is.null(sub_model$max_val)) {
    M       <- sub_model$max_val
    n_items <- ncol(mat) / M
    if (n_items != round(n_items)) return(NULL)
    base    <- sub_model$item_names
    if (is.null(base) || length(base) != n_items) return(NULL)
    matched <- .match_indicator_columns(base, data)
    if (is.null(matched)) return(NULL)

    out <- numeric(ncol(mat))
    for (j in seq_len(n_items)) {
      v <- data[, matched[j]]
      for (m in seq_len(M))
        out[(j - 1L) * M + m] <- wmean(as.numeric(v == m))
    }
    return(out)
  }
  # An ordinal block: each item's categories in turn, coded from 1.
  if (identical(parameter, "probability") && !is.null(sub_model$cats)) {
    cats <- as.integer(sub_model$cats)
    if (ncol(mat) != sum(cats)) return(NULL)
    matched <- .match_indicator_columns(sub_model$item_names, data)
    if (is.null(matched) || length(matched) != length(cats)) return(NULL)
    return(unlist(lapply(seq_along(cats), function(j)
      vapply(seq_len(cats[j]), function(m)
        wmean(as.numeric(data[, matched[j]] == m)), numeric(1)))))
  }

  matched <- .match_indicator_columns(colnames(mat), data)
  if (is.null(matched)) return(NULL)
  vapply(matched, function(cj) wmean(as.numeric(data[, cj])), numeric(1))
}

# Say which level each reported probability belongs to, for items that were not
# supplied as 0/1. Without this the table is ambiguous in the one way that
# matters: "0.87" means nothing until you know 0.87 of what.
.print_recode_note <- function(map) {
  if (is.null(map) || !length(map)) return(invisible(NULL))
  pairs <- vapply(map, function(m) sprintf("%s = %s", m$item, m$one),
                  character(1))
  cat("\nProbabilities are of: ", paste(pairs, collapse = ", "),
      " (recoded to 0/1 on input).\n", sep = "")
  invisible(NULL)
}

# Name the probabilities that have run to 0 or 1.
#
# Two things follow for the reader, and neither is obvious from the table. The
# class is defined partly by an item that nobody in it endorses (or that
# everybody does), which is a substantive fact about the data worth checking.
# And the standard error there is not interpretable: at the boundary the
# information matrix loses rank, so confidence intervals and significance tests
# for that parameter mean nothing (Galindo Garre & Vermunt, 2006). The weak
# Dirichlet prior keeps estimates strictly inside the interval, so a value this
# close to the edge means the likelihood was pushing hard against it.
.print_boundary_note <- function(df, tol = 1e-3) {
  if (is.null(df) || !nrow(df) || !"parameter" %in% names(df)) return(invisible(NULL))
  keep <- df$parameter == "probability" & is.finite(df$estimate) &
    (df$estimate <= tol | df$estimate >= 1 - tol)
  keep[is.na(keep)] <- FALSE
  if (!any(keep)) return(invisible(NULL))

  hit <- df[keep, , drop = FALSE]
  lab <- sprintf("%s in class %s", hit$item, hit$class)
  if (!all(is.na(hit$block))) lab <- sprintf("%s (%s)", lab, hit$block)
  show <- utils::head(lab, 5L)
  cat(sprintf(
    paste0("\nAt the boundary: %s%s. These probabilities have run to 0 or 1, ",
           "so the class is defined partly by an item every case in it gives ",
           "the same answer to, and their standard errors are not ",
           "interpretable. There are two ways on: read it substantively, since ",
           "an item every member of a class answers identically is often the ",
           "finding rather than a fault; or, if that parameter needs a ",
           "standard error, refit with a stronger prior than the default of 1 ",
           "- `bayes_constants = list(categorical = 2)` - which holds the ",
           "estimate off the edge at the cost of shrinking it slightly toward ",
           "the item's marginal.\n"),
    paste(show, collapse = "; "),
    if (length(lab) > 5L) sprintf(" and %d more", length(lab) - 5L) else ""))
  invisible(NULL)
}

#' Print Classification Diagnostics
#'
#' @description
#' Prints the two tables that describe how cleanly the model assigns cases.
#'
#' The **Average Posterior Probability (AvePP)** matrix has one row per set of
#' observations modally assigned to a class and one column per class, holding
#' the mean posterior probability. High values on the diagonal, low values off
#' it, indicate well-separated classes.
#'
#' The **classification table** cross-classifies the probabilistic memberships
#' against the modal assignment, and yields the classification error: the
#' proportion of cases the modal rule is expected to place in the wrong class.
#' See [`classification_table()`] for the details, and [`absolute_fit()`] and
#' [`bivariate_residuals()`] for the fit of the model itself rather than the
#' quality of its assignments.
#'
#' The diagonal of the AvePP matrix reads as a percentage of the cases assigned
#' to that class: a value of 0.91 "suggests that 91% of subjects in the assigned
#' class fit that category, while 9% of the subjects in that class do not
#' accurately fit that category" (Fanti & Henrich, 2010, as reported by Lee et
#' al., 2023, p. 653).
#'
#' This function does not compute entropy, which is the other number solutions
#' are judged by. That is `fit$metrics$entropy`, printed as `Rel. Entropy` and
#' carried as the `Entropy` column of [`compare_mixtures()`] and
#' [`compare_longitudinal()`], where it is documented.
#'
#' Both tables use the case weights when the model was fitted with any.
#'
#' Three further blocks print when they apply. None carries a threshold, a
#' warning or a verdict; each is a measurement to report and judge.
#'
#' **Class separation** (all-continuous models only): the Mahalanobis distance
#' between each pair of class means, against the pooled within-class variance
#' of each indicator. It is a property of the parameters on the indicators' own
#' scale, not of how cleanly cases were assigned, which is what entropy
#' measures; with one indicator it is Cohen's d. The smallest distance is the
#' one that limits class enumeration: Tein, Coxe and Cham (2013) found
#' "little power to detect the correct number of classes for small (d = .2) or
#' even medium (d = .5) inter-class distances, under any conditions or with any
#' selection methods", and that sample size mattered far less than separation.
#' Read it in one direction only. When the true classes are poorly separated
#' the fitted classes are not the true ones, and their distance overstates the
#' truth: in a simulation of three classes at true neighbouring distance 1
#' (n = 600) the reported smallest distance averaged 1.6, while at true
#' distance 3 it averaged 2.9. A small value says the classes are close; a
#' moderate one does not by itself show they are not. For categorical
#' indicators no distance is reported, since Cohen's d does not exist there.
#'
#' **Modal minus probability-weighted class means** (continuous and binary
#' indicators; a binary mean is the proportion endorsing): each class's
#' indicator means computed over the cases modally assigned to it, minus the
#' same means weighted by the posterior probabilities of the measurement model.
#' It shows how much exporting a modal class variable and analysing it as if it
#' were known changes what the classes look like (Chen et al., 2026). The
#' package's own answer to classification error is to correct for it, with
#' [`add_covariates()`] and [`add_outcome()`]; this block is for the analysis
#' that will use the exported variable anyway.
#'
#' **Cases moved by the third step** (a structural model attached with
#' `correction = "ML"`): the modal class under the measurement model's
#' posterior against the modal class under the step-3 posterior, as a count,
#' a proportion and a cross-tabulation. The three-step method assumes the
#' structural model leaves the classes as step 1 defined them (Vermunt, 2010;
#' Asparouhov & Muthén, 2014); many moved cases mean the structural model is redefining the
#' classes, and the one-step and two-step fits are the comparison to run.
#'
#' **Latent transition models** ([`fit_lta()`]) get the same tables occasion
#' by occasion, since a status is assigned at every occasion. The status
#' separation is computed from each occasion's status means and variances,
#' pooled with that occasion's prevalences (for a three-step fit, those of its
#' step 1); it is not reported with random intercepts or item covariates. The
#' cases moved by step 3 are counted at each occasion for
#' `fit_lta(n_steps = 3, correction = "ML", assignment = "modal")`, where step
#' 3 has one row per case. Each occasion's element of the returned list then
#' carries `separation` and `class_shift` too.
#'
#' @param object A fitted \code{mixture_model} object returned by
#'   \code{\link{fit_mixture}}.
#' @param n_boot Non-negative integer. Number of case-resampling bootstrap
#'   draws behind a percentile interval for each class proportion; `0` (the
#'   default) skips it. Each draw continues the fitted solution on the
#'   resampled cases (one EM run from the fitted parameters, no restarts), so
#'   its classes keep the fitted labels. Available for an unconditional,
#'   unweighted, single-group, one-step fit. The interval can be too narrow
#'   when some item probabilities sit at 0 or 1: in a simulation from such a
#'   four-class solution it covered the true proportion only 69\% to 89\% of
#'   the time for the classes involved.
#' @param level Confidence level of that interval. Default `0.95`.
#' @param random_state Integer seed for the resampling. Default `123`.
#' @param n_cores Positive integer. Processes to spread the draws over.
#'   Default \code{1}, or \code{options(mixtureEM.n_cores = )} where set.
#' @param ... Passed to methods.
#'
#' @return Invisibly, a list with `ave_pp` (the K x K matrix), `table` (the
#'   classification table), `error` (the classification error) and `classes`,
#'   Masyn's (2013) per-class table: `Proportion` (the model's class
#'   proportion), `Lower` and `Upper` (its bootstrap interval, when `n_boot >
#'   0`), `mcaP` (the share of cases modally assigned to the class), `AvePP`
#'   (the diagonal of the AvePP matrix) and `OCC`, the odds of correct
#'   classification, \eqn{[\mathrm{AvePP}_k/(1-\mathrm{AvePP}_k)] /
#'   [\pi_k/(1-\pi_k)]}: how much better modal assignment does than guessing
#'   from the class proportion alone. Masyn suggests values above 5 indicate
#'   good separation. Also `separation`, the K x K distance matrix with its
#'   smallest off-diagonal value as attribute `"min"`; `profile_shift`, the
#'   K x indicators matrix of modal minus probability-weighted means; and
#'   `class_shift`, a list of `table`, `n_moved` and `prop_moved`. Each is
#'   `NULL` where it does not apply. All are also printed to the console.
#'
#' @examples
#' set.seed(1)
#' X <- matrix(rbinom(500, 1, 0.5), nrow = 100)
#' fit <- fit_mixture(X, n_components = 2, measurement = "binary")
#' classification_diagnostics(fit)
#'
#' @references
#' Asparouhov, T., & Muthén, B. (2014). Auxiliary variables in mixture
#' modeling: Three-step approaches using Mplus. \emph{Structural Equation
#' Modeling}, \emph{21}(3), 329-341. \doi{10.1080/10705511.2014.915181}
#'
#' Celeux, G., & Soromenho, G. (1996). An entropy criterion for assessing the
#' number of clusters in a mixture model. \emph{Journal of Classification},
#' \emph{13}(2), 195-212. \doi{10.1007/BF01246098}
#'
#' Chen, X., Chen, S., Wang, C., Sweeney, C., Bailey, R., & Samsudin, N.
#' (2026). When is hard class assignment defensible? An uncertainty-aware
#' framework for psychometric profile interpretation. \emph{Educational and
#' Psychological Measurement}. Advance online publication.
#' \doi{10.1177/00131644261469071}
#'
#' Lee, T. K., Wickrama, K. A. S., & O'Neal, C. W. (2023). An introduction to
#' growth mixture models (GMM). In \emph{International Encyclopedia of
#' Education} (4th ed., Vol. 14, pp. 646-655). Elsevier.
#' \doi{10.1016/B978-0-12-818630-5.10076-4}
#'
#' Nagin, D. S. (2005). \emph{Group-Based Modeling of Development}. Harvard
#' University Press.
#'
#' Tein, J.-Y., Coxe, S., & Cham, H. (2013). Statistical power to detect the
#' correct number of classes in latent profile analysis. \emph{Structural
#' Equation Modeling}, \emph{20}(4), 640-657.
#' \doi{10.1080/10705511.2013.824781}
#'
#' Vermunt, J. K. (2010). Latent class modeling with covariates: Two improved
#' three-step approaches. \emph{Political Analysis}, \emph{18}(4), 450-469.
#' \doi{10.1093/pan/mpq025}
#'
#' Masyn, K. E. (2013). Latent class analysis and finite mixture modeling. In
#' T. D. Little (Ed.), \emph{The Oxford Handbook of Quantitative Methods}
#' (Vol. 2, pp. 551-611). Oxford University Press.
#'
#' @seealso [`class_assignments()`] for the per-case assignment these
#'   diagnostics summarise.
#'
#' @export
classification_diagnostics <- function(object, ...)
  UseMethod("classification_diagnostics")

#' @rdname classification_diagnostics
#' @export
classification_diagnostics.default <- function(object, n_boot = 0,
                                               level = 0.95,
                                               random_state = 123,
                                               n_cores = .default_n_cores(),
                                               ...) {
  resp <- exp(object$log_resp)
  K    <- object$n_components
  w    <- object$sample_weights %||% rep(1, nrow(resp))

  ave_pp <- .ave_pp(resp, w, K)
  rownames(ave_pp) <- paste("Assigned Class", 1:K)
  colnames(ave_pp) <- paste("Prob C", 1:K)

  masyn <- .masyn_table(object, resp, w, K, diag(ave_pp))
  if (n_boot > 0) {
    ci <- .class_proportion_ci(object, n_boot, level, random_state, n_cores)
    masyn <- cbind(masyn[, 1:2], Lower = ci[, 1], Upper = ci[, 2],
                   masyn[, -(1:2)])
  }

  cat("=========================================================\n")
  cat("          AVERAGE POSTERIOR PROBABILITIES (AvePP)        \n")
  cat("=========================================================\n")
  cat("Rows: Modal Assignment | Columns: Mean Probability\n\n")
  print(round(ave_pp, 3))
  cat("=========================================================\n")

  cat("\n")
  tab <- .classification_table(resp, w, K)
  print(tab)

  cat("\nClass sizes and classification quality (Masyn, 2013)\n")
  printed <- masyn
  printed[-1] <- lapply(printed[-1], round, 3)
  print(printed, row.names = FALSE)

  sep <- .class_separation(object)
  if (!is.null(sep)) {
    cat("\nClass separation: Mahalanobis distance between class means,",
        "\nagainst the pooled within-class variance\n")
    shown <- round(sep, 3)
    attr(shown, "min") <- NULL
    print(shown)
    cat(sprintf("Smallest distance between two classes: %.3f\n",
                attr(sep, "min")))
  }

  resp1 <- .step1_resp(object)
  prof  <- .hard_soft_profile(object, resp1, w, K)
  if (!is.null(prof)) {
    cat("\nModal minus probability-weighted class means of the indicators",
        "\n(how far exporting a modal class variable moves each profile)\n")
    print(round(prof, 3))
  }

  shift <- .step3_class_shift(object, resp1, resp, w, K)
  if (!is.null(shift)) {
    cat(sprintf(paste0("\nCases whose modal class changed between the ",
                       "measurement model and step 3: %s (%.1f%%)\n"),
                format(round(shift$n_moved, 2)), 100 * shift$prop_moved))
    print(shift$table)
  }

  invisible(list(ave_pp = ave_pp, table = tab, error = attr(tab, "error"),
                 classes = masyn, separation = sep, profile_shift = prof,
                 class_shift = shift))
}

# The posteriors of the measurement model alone. A fit whose structural model
# was attached in a later step (`n_steps` 2 or 3) carries the joint posteriors
# in $log_resp; one E-step on the frozen measurement model with the structural
# model removed recovers the step-1 ones exactly, as .check_stepwise_fit() does
# (R/add_structural.R). A one-step fit has no other posterior to recover.
.step1_resp <- function(object) {
  if (is.null(object$sm) || (object$n_steps %||% 1L) < 2L || is.null(object$data))
    return(exp(object$log_resp))
  s1 <- object
  s1$sm <- NULL
  exp(e_step(s1, s1$data, NULL)$log_resp)
}

# Pairwise Mahalanobis distance between class means, against the pooled
# within-class variance sum_k pi_k sigma^2_kj of each indicator (1 under a
# unit-variance model): the per-indicator Cohen's d of
# .profile_bar_heights(scale = "within"), combined over indicators. Local
# independence makes the within-class covariance diagonal, so the distance is
# sqrt(sum_j d_j^2). Defined only for all-continuous diagonal models; a
# categorical indicator has no Cohen's d, and no cited analogue is substituted.
# Computed from the parameters, never from the posteriors.
.class_separation <- function(object) .separation_matrix(object$mm, object$weights)

# The same distance for one measurement model and the class proportions that
# pool its variances; .lta_separation() applies it occasion by occasion.
.separation_matrix <- function(mm, w, label = "Class") {
  if (!(class(mm)[1] %in% c("gaussian_diag", "gaussian_diag_nan",
                            "gaussian_unit", "gaussian_unit_nan")))
    return(NULL)
  mu <- mm$parameters$means
  K  <- nrow(mu)
  if (K < 2L) return(NULL)
  s2 <- if (is.null(mm$parameters$covariances)) rep(1, ncol(mu))
        else colSums(as.vector(w) * mm$parameters$covariances)
  lab <- paste(label, 1:K)
  D <- matrix(0, K, K, dimnames = list(lab, lab))
  for (k in 1:K) for (l in 1:K)
    D[k, l] <- sqrt(sum((mu[k, ] - mu[l, ])^2 / s2))
  attr(D, "min") <- min(D[upper.tri(D)])
  D
}

# Continuous and binary indicator columns, by name, walking nested and block
# measurement models. A binary column's mean is its endorsement rate; the
# mean of a polytomous, ordinal or count code is not a profile, so those are
# left out.
.meanable_columns <- function(mm) {
  if (inherits(mm, c("nested", "blocks")))
    return(unlist(lapply(mm$models, .meanable_columns)))
  # Unnamed columns fall back to position, as .match_indicator_columns() allows.
  pos <- function(m) colnames(m) %||% paste0("V", seq_len(ncol(m)))
  if (!is.null(mm$parameters$means)) return(pos(mm$parameters$means))
  if (!is.null(mm$parameters$pis) && is.null(mm$max_val))
    return(pos(mm$parameters$pis))
  NULL
}

# Class means of the indicators computed twice from the measurement model's
# posteriors: over the cases modally assigned to the class, and weighted by
# the posterior. The difference is what exporting a modal class variable does
# to each profile. NULL when no continuous or binary indicator can be matched
# to the stored data.
.hard_soft_profile <- function(object, resp, w, K) {
  if (K < 2L || is.null(object$data)) return(NULL)
  cols <- .meanable_columns(object$mm)
  idx  <- .match_indicator_columns(cols, object$data)
  if (is.null(idx)) return(NULL)
  hard <- get_modal_resp(resp)
  out  <- matrix(NA_real_, K, length(idx),
                 dimnames = list(paste("Class", 1:K), cols))
  for (j in seq_along(idx)) {
    x  <- object$data[, idx[j]]
    ok <- !is.na(x)
    mh <- colSums(hard[ok, , drop = FALSE] * w[ok] * x[ok]) /
          colSums(hard[ok, , drop = FALSE] * w[ok])
    ms <- colSums(resp[ok, , drop = FALSE] * w[ok] * x[ok]) /
          colSums(resp[ok, , drop = FALSE] * w[ok])
    out[, j] <- mh - ms
  }
  out
}

# How many cases the ML third step moved: the modal class under the
# measurement model's posterior against the modal class under step 3's.
# Only the ML correction writes a step-3 posterior back onto the fit.
.step3_class_shift <- function(object, resp1, resp3, w, K) {
  if (is.null(object$sm) || !identical(as.integer(object$n_steps %||% 1L), 3L) ||
      !identical(object$correction, "ML"))
    return(NULL)
  .step3_shift_table(resp1, resp3, w, K)
}

# The cross-tabulation behind it, shared with the occasion-by-occasion count
# of a three-step LTA (.lta_step3_shift()).
.step3_shift_table <- function(resp1, resp3, w, K, label = "Class") {
  m1 <- factor(max.col(resp1, ties.method = "first"), levels = 1:K)
  m3 <- factor(max.col(resp3, ties.method = "first"), levels = 1:K)
  tab <- stats::xtabs(w ~ m1 + m3)
  dimnames(tab) <- list("Step 1" = paste(label, 1:K),
                        "Step 3" = paste(label, 1:K))
  n_moved <- sum(w[m1 != m3])
  list(table = tab, n_moved = n_moved, prop_moved = n_moved / sum(w))
}

# Masyn's (2013) per-class classification table. `Proportion` is the model's
# class proportion (averaged over cases when a covariate model supplies one per
# case), `mcaP` the share of cases modally assigned to the class, `AvePP` the
# diagonal of the AvePP matrix, and `OCC` the odds of correct classification:
# the odds of a correct modal assignment against the odds of a correct guess
# from the class proportion alone, [AvePP / (1 - AvePP)] / [pi / (1 - pi)].
.masyn_table <- function(object, resp, w, K, avepp) {
  pi_k  <- .marginal_class_weights(object) %||% (colSums(resp * w) / sum(w))
  modal <- max.col(resp, ties.method = "first")
  mcap  <- vapply(seq_len(K), function(k) sum(w[modal == k]), numeric(1)) /
    sum(w)
  data.frame(Class = seq_len(K), Proportion = pi_k, mcaP = mcap,
             AvePP = unname(avepp),
             OCC = (avepp / (1 - avepp)) / (pi_k / (1 - pi_k)),
             row.names = NULL)
}

# Percentile bootstrap interval for each class proportion. Each draw resamples
# cases with replacement and continues the fitted solution on them, the way
# `refine_from` continues a donor: one EM run seeded from the fitted parameters,
# no random restarts and no size reordering, so a draw's class k is the fitted
# class k. The measurement alignment is kept as a check on that, since a draw
# far enough from the fitted data could still carry a class across.
.class_proportion_ci <- function(object, n_boot, level, random_state,
                                 n_cores) {
  if (!is.null(object$sm) || any(object$sample_weights %||% 1 != 1) ||
      .is_group_blocks(object) || !identical(as.integer(object$n_steps %||% 1L),
                                             1L))
    stop("The bootstrap interval of the class proportions needs an ",
         "unconditional, unweighted, single-group fit: with covariates the ",
         "proportion is not one parameter, and resampling weighted or ",
         "grouped cases needs a design this function does not model.",
         call. = FALSE)
  K    <- object$n_components
  X    <- object$data
  N    <- nrow(X)
  orig <- get_mm_alignment_matrix(object$mm)
  warm <- .mixture_refine_warm_start(object)
  set.seed(random_state)
  seeds <- sample.int(.Machine$integer.max, n_boot)

  one_rep <- function(i) {
    set.seed(seeds[i])
    idx <- sample.int(N, N, replace = TRUE)
    b <- try(do.call(fit_mixture_internal, c(list(
      X = X[idx, , drop = FALSE], n_components = K,
      measurement = object$measurement_descriptor, n_init = 0L,
      warm_start = warm, order_by_size = FALSE, refine = FALSE,
      bayes_constants = object$bayes_constants, se = "hessian",
      variances_equal = .mm_variances_equal(object$mm),
      n_cores = 1L), .refit_cat_args(object$mm))), silent = TRUE)
    if (inherits(b, "try-error")) return(rep(NA_real_, K))
    perm <- align_classes(orig, get_mm_alignment_matrix(b$mm))
    b$weights[perm]
  }
  draws <- if (n_cores > 1L) {
    .par_lapply(seq_len(n_boot), one_rep, n_cores = n_cores)
  } else lapply(seq_len(n_boot), one_rep)
  draws <- do.call(rbind, draws)
  a <- (1 - level) / 2
  t(apply(draws, 2, stats::quantile, probs = c(a, 1 - a), na.rm = TRUE,
          names = FALSE))
}

#' Class Sizes of a Fitted Mixture Model
#'
#' @description
#' Returns the estimated size of each latent class in the three forms applied
#' papers report: the model's class proportion, the expected number of cases,
#' and the number of cases modally assigned to the class. Case weights are
#' used when the model was fitted with any.
#'
#' @details
#' The smallest class is one of the things readers judge a solution by, and
#' there are two published conventions for it. Lee et al. (2023, p. 654): "If
#' the smallest class contains less than 5\% of the sample and/or the sample
#' size for the smallest class is less than 25, it is recommended that the model
#' only be retained as the optimal model if the researcher can accurately defend
#' what is gained from this small class given the possibility of low power and a
#' lack of statistical precision." Jung and Wickrama (2008, p. 312) give a
#' weaker floor among their checks: no less than 1\% of the total in any class.
#'
#' Both are reporting conventions, and mixtureEM enforces neither. This function
#' applies no threshold, raises no warning and filters nothing; a small class is
#' estimated and returned like any other. What the conventions ask of you is a
#' defence, not a deletion: keep the class if it can be justified substantively,
#' drop it if it cannot, and report the number either way.
#'
#' A latent transition model has one set of sizes per occasion, since people
#' move between statuses; [`status_prevalences()`] gives the same proportions
#' as an occasions-by-statuses matrix. A [`fit_joint_classes()`] model has one
#' set per latent variable, the margins of its joint table \eqn{P(x, y)}.
#'
#' @param object A fitted \code{mixture_model} object returned by
#'   \code{\link{fit_mixture}}, a latent transition model from
#'   [`fit_lta()`], or a [`fit_joint_classes()`] model.
#' @param ... Passed to methods.
#'
#' @seealso [`class_assignments()`] for the per-case assignment the
#'   \code{n_modal} column counts.
#'
#' @return A data frame with one row per class: \code{class},
#'   \code{proportion} (model-estimated class weight), \code{n_expected}
#'   (proportion times the analysed sample size), and \code{n_modal} (cases
#'   assigned by highest posterior probability). For a latent transition model
#'   the rows are statuses within occasions, with an \code{occasion} column
#'   first and \code{status} in place of \code{class}; for a joint model, the
#'   rows are classes within variables, with a \code{variable} column
#'   (\code{"x"} or \code{"y"}) first.
#'
#' @examples
#' set.seed(1)
#' X <- matrix(rbinom(500, 1, 0.5), nrow = 100)
#' fit <- fit_mixture(X, n_classes = 2, measurement = "binary")
#' class_sizes(fit)
#'
#' @references
#' Jung, T., & Wickrama, K. A. S. (2008). An introduction to latent class growth
#' analysis and growth mixture modeling. \emph{Social and Personality Psychology
#' Compass}, \emph{2}(1), 302-317. \doi{10.1111/j.1751-9004.2007.00054.x}
#'
#' Lee, T. K., Wickrama, K. A. S., & O'Neal, C. W. (2023). An introduction to
#' growth mixture models (GMM). In \emph{International Encyclopedia of
#' Education} (4th ed., Vol. 14, pp. 646-655). Elsevier.
#' \doi{10.1016/B978-0-12-818630-5.10076-4}
#'
#' @export
class_sizes <- function(object, ...) UseMethod("class_sizes")

#' @rdname class_sizes
#' @export
class_sizes.mixture_model <- function(object, ...) {
  K     <- object$n_components
  resp  <- exp(object$log_resp)
  w     <- object$sample_weights %||% rep(1, nrow(resp))
  modal <- max.col(resp, ties.method = "first")
  n_tot <- sum(w)

  out <- data.frame(
    class      = seq_len(K),
    proportion = as.vector(object$weights),
    n_expected = as.vector(object$weights) * n_tot,
    n_modal    = vapply(seq_len(K), function(k) sum(w[modal == k]), numeric(1))
  )

  by_group <- .group_class_sizes(object, w = w, modal = modal)
  if (!is.null(by_group)) attr(out, "by_group") <- by_group
  out
}

# Per-group breakdown for a multiple-group fit whose prevalence varies by
# group (`group_effects = "prevalence"` or `"both"`) -- both the benchmark's
# recovery check and Collins & Lanza's Tables 5.13/5.17/5.21 want the `G x K`
# matrix, and until now it was reconstructed by hand (the vignette did it,
# and so did test-group-lca.R). Returns NULL for a fit with no group
# prevalence effect (nothing to break down: `object$weights` already is the
# whole story) rather than the pooled figures repeated once per group, which
# would misreport a configural-measurement-only fit as having per-group
# prevalences it does not.
.group_class_sizes <- function(object, w, modal) {
  gi <- object$group_info
  if (is.null(gi) || is.null(object$sm)) return(NULL)

  K    <- object$n_components
  levs <- gi$levels
  G    <- length(levs)

  probs <- .group_gamma_matrix(object)
  if (is.null(probs)) return(NULL)

  g_idx <- as.integer(gi$factor)
  n_q   <- vapply(seq_len(G), function(q) sum(w[g_idx == q]), numeric(1))

  data.frame(
    group      = rep(levs, times = K),
    class      = rep(seq_len(K), each = G),
    proportion = as.vector(probs),
    n_expected = as.vector(probs) * rep(n_q, times = K),
    n_modal    = as.vector(vapply(seq_len(K), function(k)
      vapply(seq_len(G), function(q) sum(w[g_idx == q & modal == k]), numeric(1)),
      numeric(G)))
  )
}

#' Class Assignments for Each Case
#'
#' @description
#' The class each case is assigned to, and the posterior probabilities behind
#' that assignment. This is the accessor for the per-case classification, so
#' that reaching it does not mean indexing into the fitted object's internals.
#'
#' @details
#' Modal class assignment discards classification error. Do not use the returned
#' class as though it were an observed variable in a subsequent regression,
#' ANOVA or t-test: doing so attenuates the association, severely when the
#' classes are not well separated (Bolck, Croon & Hagenaars, 2004; Vermunt,
#' 2010; Bakk, Tekle & Vermunt, 2013). Use [`add_covariates()`] and
#' [`add_outcome()`], which correct for it. This function is for plotting,
#' exporting and describing a solution.
#'
#' @param object A fitted model: a \code{mixture_model} (including the growth
#'   models) or an \code{lta_model}.
#' @param type What to return. \code{"modal"} (default) gives the assigned
#'   class; \code{"posterior"} the full matrix of posterior probabilities;
#'   \code{"both"} a data frame carrying the assignment, its probability, and
#'   the posterior columns; \code{"viterbi"}, for an \code{lta_model} only,
#'   globally decodes the single most probable status sequence (see Details).
#' @param ... Passed to methods.
#'
#' @return For \code{"modal"}, an integer vector of length n. For
#'   \code{"posterior"}, an n-by-K matrix with the class labels as column names.
#'   For \code{"both"}, a data frame with \code{class}, \code{probability} (the
#'   assigned class's posterior probability, i.e. a per-case classification
#'   certainty), and then the K posterior columns.
#'
#' @references
#' Bolck, A., Croon, M., & Hagenaars, J. (2004). Estimating latent structure
#' models with categorical variables: One-step versus three-step estimators.
#' \emph{Political Analysis}, \emph{12}(1), 3–27. \doi{10.1093/pan/mph001}
#'
#' Vermunt, J. K. (2010). Latent class modeling with covariates: Two improved
#' three-step approaches. \emph{Political Analysis}, \emph{18}(4), 450–469.
#' \doi{10.1093/pan/mpq025}
#'
#' Bakk, Z., Tekle, F. B., & Vermunt, J. K. (2013). Estimating the association
#' between latent class membership and external variables using bias-adjusted
#' three-step approaches. \emph{Sociological Methodology}, \emph{43}(1),
#' 272–311. \doi{10.1177/0081175012470644}
#'
#' @seealso [`class_sizes()`], [`classification_table()`],
#'   [`classification_diagnostics()`].
#'
#' @examples
#' set.seed(1)
#' X   <- matrix(rbinom(500, 1, 0.5), nrow = 100)
#' fit <- fit_mixture(X, n_classes = 2, measurement = "binary")
#' table(class_assignments(fit))
#' head(class_assignments(fit, "both"))
#' # To relate the classes to an external variable, do not regress on the
#' # assigned class - use the bias-adjusted third step instead:
#' # add_outcome(fit, y)
#'
#' @export
class_assignments <- function(object, type = c("modal", "posterior", "both"),
                              ...)
  UseMethod("class_assignments")

#' @rdname class_assignments
#' @export
class_assignments.default <- function(object,
                                      type = c("modal", "posterior", "both"),
                                      ...) {
  type <- match.arg(type)
  if (is.null(object$log_resp))
    stop("`object` carries no posterior class probabilities, so there is ",
         "nothing to assign from.", call. = FALSE)

  resp <- exp(object$log_resp)
  # ties.method = "first" matches get_modal_resp() in R/corrections.R. The two
  # must not disagree: one is what the user sees, the other is what the modal
  # three-step correction is a table of.
  modal <- max.col(resp, ties.method = "first")
  if (type == "modal") return(modal)

  # The same labels the plotting methods use, so a posterior column and a plot
  # legend name the same class the same way.
  colnames(resp) <- paste("Class", seq_len(ncol(resp)))
  if (type == "posterior") return(resp)

  data.frame(class       = modal,
             probability = resp[cbind(seq_len(nrow(resp)), modal)],
             resp,
             check.names = FALSE)
}

# Weighted average posterior probability by modal class. The weights matter
# whenever a case stands for more than one observation, which is the norm for
# the frequency-weighted pattern files these models are often fitted to.
.ave_pp <- function(resp, w, K) {
  modal  <- max.col(resp, ties.method = "first")
  ave_pp <- matrix(NA_real_, nrow = K, ncol = K)
  for (k in seq_len(K)) {
    idx <- modal == k
    if (any(idx))
      ave_pp[k, ] <- colSums(resp[idx, , drop = FALSE] * w[idx]) / sum(w[idx])
  }
  ave_pp
}

# ==============================================================================
# Internal helpers for summary.mixture_model
# ==============================================================================

# Bind collected table rows into one clean data frame (NULL when empty).
.rbind_tidy <- function(rows) {
  rows <- rows[!vapply(rows, is.null, logical(1))]
  if (!length(rows)) return(NULL)
  df <- do.call(rbind, rows)
  rownames(df) <- NULL
  df
}

# Format p-values to publication conventions.
# Values below .001 are shown as "< .001"; NaN/NA appear as a dash.
.fmt_pval <- function(p) {
  if (is.na(p) || is.nan(p)) return("       -")
  if (p < 0.001)              return("  < .001")
  sprintf("   %5.3f", p)
}

# The same p-value in running text: "p = 0.141", "p < .001".
.fmt_p_text <- function(p) {
  if (is.na(p) || is.nan(p)) return("p = -")
  if (p < 0.001)              return("p < .001")
  sprintf("p = %.3f", p)
}

# Per-covariate omnibus Wald tests, printed under the class-predictor table.
#
# The coefficient table above answers "does this covariate distinguish class c
# from the reference class?" once per contrast. Two things are missing from it,
# and this table supplies both:
#
#   * Multiplicity. A 3-class model with five covariates prints twelve
#     coefficient tests, and some of them will be significant.
#   * For a covariate with more than two categories the table contains no test
#     of the covariate at all — a three-level marital status becomes two dummies
#     times two class contrasts, and none of those four rows answers "does
#     marital status predict class membership?", which is the question that was
#     asked. The omnibus test is the one that does.
#
# Nothing is printed when every covariate is a single column and there are only
# two classes, since each omnibus test is then the square of a z already shown.
.print_covariate_omnibus <- function(object, sm_sub, ref_class) {
  params <- sm_sub$parameters
  if (is.null(params$beta) || ncol(params$beta) == 0L) return(invisible(NULL))
  K <- object$n_components
  if (K < 2L) return(invisible(NULL))

  terms <- params$terms
  if (is.null(terms) || length(terms) != ncol(params$beta))
    terms <- colnames(params$beta) %||% paste0("V", seq_len(ncol(params$beta)))

  cov_terms <- unique(setdiff(terms, "Intercept"))
  if (!length(cov_terms)) return(invisible(NULL))
  if (K == 2L && length(cov_terms) == length(terms) - sum(terms == "Intercept"))
    return(invisible(NULL))

  rows <- lapply(cov_terms, function(tm) {
    cols <- which(terms == tm)
    st   <- tryCatch(.wald_omnibus_core(params, K, ref_class, cols,
                                        target = sm_sub$target,
                                        intercept = !isFALSE(sm_sub$intercept)),
                     error = function(e) NULL)
    if (is.null(st)) return(NULL)
    data.frame(term = tm, chi2 = st$W, df = st$df, p = st$p_value,
               stringsAsFactors = FALSE)
  })
  rows <- do.call(rbind, rows[!vapply(rows, is.null, logical(1))])
  if (is.null(rows) || !nrow(rows)) return(invisible(NULL))

  cat("\nOMNIBUS TEST PER COVARIATE (effect across all classes)\n")
  cat("---------------------------------------------------------\n")
  # Same shortening policy as the coefficient table above, so a long variable
  # name reads identically in both places.
  disp    <- .shorten_labels(rows$term)
  label_w <- .label_width(disp, min = 20L)
  cat(sprintf("  %-*s %11s %4s  %s\n", label_w, "", "Wald Chi2", "df", "P-Value"))
  for (i in seq_len(nrow(rows)))
    cat(sprintf("  %-*s %11.3f %4d  %s\n",
                label_w, disp[i], rows$chi2[i], rows$df[i], .fmt_pval(rows$p[i])))
  .cat_label_legend(disp)
  # The Wald statistic is non-monotone in the effect size: a covariate strong
  # enough to nearly separate a class drives it back towards zero
  # (Hauck & Donner, 1977). The test gates in one direction only.
  cat("  Note: a non-significant test beside large coefficients can be the\n")
  cat("        Hauck-Donner effect; confirm with wald_omnibus_test().\n")
  invisible(rows)
}

# Omnibus Wald test for equality of K means (continuous distal outcomes).
#
# When Sigma_mu (the full K x K sandwich variance-covariance matrix of the
# means) is available, uses the full-covariance formulation:
#   W = c^T V^{-1} c,  where c = R * mu,  V = R * Sigma_mu * R^T
#   R = contrast matrix [class k vs class 1, k = 2..K]  (df = K-1)
#
# This is the robust Wald formulation of Bakk, Oberski and Vermunt
# (2014), accounting for the cross-class covariance induced by BCH weights.
#
# Falls back to the diagonal (precision-weighted) approximation when
# Sigma_mu is not stored (e.g. for non-BCH structural models).
#
# Returns a list with stat, df, and p.
.wald_omnibus_means <- function(means, ses, K, Sigma_mu = NULL) {
  if (K <= 1L) return(list(stat = NA_real_, df = 0L, p = NA_real_))
  df <- K - 1L

  if (!is.null(Sigma_mu) && all(is.finite(Sigma_mu))) {
    # Full sandwich Wald: contrast matrix R (K-1 x K), class 2..K vs class 1
    R     <- cbind(-1, diag(K - 1L))
    V     <- R %*% Sigma_mu %*% t(R)
    theta <- R %*% means
    W     <- tryCatch(
      as.numeric(t(theta) %*% solve(V) %*% theta),
      error = function(e) NA_real_
    )
  } else {
    # Fallback: diagonal precision-weighted approximation
    prec   <- 1 / pmax(ses^2, 1e-15)
    mu_bar <- sum(prec * means) / sum(prec)
    W      <- sum(prec * (means - mu_bar)^2)
  }

  p <- if (is.na(W)) NA_real_ else pchisq(W, df = df, lower.tail = FALSE)
  list(stat = W, df = df, p = p)
}

# Omnibus Wald test for equality of class effects in distal_pooled.
# Tests H0: beta[m, k] = beta[m, ref] for all k != ref and all m.
# df = (M - 1) * (K - 1).
.wald_omnibus_pooled <- function(beta_mat, Hessian, K, D_cov, ref_class) {
  M_minus_1 <- nrow(beta_mat)
  L         <- K + D_cov
  if (M_minus_1 == 0L || K <= 1L)
    return(list(stat = NA_real_, df = 0L, p = NA_real_))

  Sigma   <- .pinv_scaled(-Hessian)
  non_ref <- setdiff(seq_len(K), ref_class)
  n_ctr   <- M_minus_1 * (K - 1L)
  R       <- matrix(0, nrow = n_ctr, ncol = M_minus_1 * L)

  row_i <- 1L
  for (m in seq_len(M_minus_1)) {
    for (k in non_ref) {
      R[row_i, (m - 1L) * L + k]         <-  1
      R[row_i, (m - 1L) * L + ref_class] <- -1
      row_i <- row_i + 1L
    }
  }

  # beta_mat is (M-1) x L; vectorise row-major to match Hessian block ordering
  beta_vec <- as.vector(t(beta_mat))
  r_vec    <- R %*% beta_vec
  V        <- R %*% Sigma %*% t(R)
  W        <- tryCatch(as.numeric(t(r_vec) %*% .pinv_scaled(V) %*% r_vec),
                       error = function(e) NA_real_)
  p        <- if (is.na(W)) NA_real_ else pchisq(W, df = n_ctr, lower.tail = FALSE)
  list(stat = W, df = n_ctr, p = p)
}

# The same hypothesis as .wald_omnibus_pooled() for a categorical outcome with
# no covariate (beta_mat (M-1) x K), tested on the class probabilities
# themselves: H0 P(category m | class k) = P(category m | class ref) for every
# m >= 2 and k != ref. Equal logits and equal probabilities are the same
# null, but a Wald statistic is not invariant to the scale it is formed on;
# the probability form is the question the printed table of predicted
# probabilities answers, and is finite where a logit runs off to a boundary
# (a class with no case in a category). Probabilities
# are a softmax of (0, beta[, k]), and their covariance follows by the delta
# method from the same Hessian. Any M - 1 of the M categories give the same
# statistic, since the dropped one is a linear function of the rest.
.wald_omnibus_probs <- function(beta_mat, Hessian, K, ref_class) {
  Mm1 <- nrow(beta_mat)
  if (Mm1 == 0L || K <= 1L) return(list(stat = NA_real_, df = 0L, p = NA_real_))
  Sigma <- .pinv_scaled(-Hessian)
  P <- matrix(0, Mm1, K)
  J <- matrix(0, Mm1 * K, Mm1 * K)
  for (k in seq_len(K)) {
    e <- exp(c(0, beta_mat[, k]) - max(0, beta_mat[, k]))
    p <- (e / sum(e))[-1L]
    P[, k] <- p
    idx <- (seq_len(Mm1) - 1L) * K + k
    J[idx, idx] <- diag(p, Mm1) - tcrossprod(p)
  }
  Vp <- J %*% Sigma %*% t(J)
  non_ref <- setdiff(seq_len(K), ref_class)
  n_ctr <- Mm1 * (K - 1L)
  R <- matrix(0, n_ctr, Mm1 * K)
  i <- 0L
  for (m in seq_len(Mm1)) for (k in non_ref) {
    i <- i + 1L
    R[i, (m - 1L) * K + k] <- 1
    R[i, (m - 1L) * K + ref_class] <- -1
  }
  r <- R %*% as.vector(t(P))
  W <- tryCatch(as.numeric(t(r) %*% .pinv_scaled(R %*% Vp %*% t(R)) %*% r),
                error = function(e) NA_real_)
  list(stat = W, df = n_ctr,
       p = if (is.na(W)) NA_real_ else pchisq(W, n_ctr, lower.tail = FALSE))
}

# The estimator behind a categorical outcome's standard errors, when step 3
# recorded one (the ML-corrected step 3 does, following `se`).
.cat_se_method <- function(sub) {
  # Without a stored estimator they are the M-step's own: each case's class
  # weights (posteriors, BCH weights or assigned classes) held as known.
  m <- sub$parameters[["V_method"]] %||%
    "the M-step's, class weights treated as known"
  cat(sprintf("Standard errors: %s\n", m))
  invisible(NULL)
}

# One short message when an explicit `se` cannot be honoured on an outcome's
# route (`route`: "none", "onestep", "onestep_corrected", "bch_hessian");
# silent on the default.
.note_se_not_honoured <- function(se, se_set, route) {
  if (!isTRUE(se_set)) return(invisible(NULL))
  msg <- switch(route,
    none = sprintf(paste0(
      "`correction = \"none\"` treats the assigned classes as known, so the ",
      "outcome's standard errors are the M-step's whatever `se` says ",
      "(`se = \"%s\"` was not applied to it)."), se),
    onestep = sprintf(paste0(
      "This outcome's one-step standard errors are the M-step's: `se = \"%s\"` ",
      "was not applied to it."), se),
    onestep_corrected = paste0(
      "A one-step fit has no step 1 to correct for: `se = \"corrected\"` ",
      "reports the whole model's observed information."),
    bch_hessian = paste0(
      "BCH has no likelihood to take an observed information from, so ",
      "`se = \"hessian\"` reports the sandwich."),
    NULL)
  if (!is.null(msg)) message(msg)
  invisible(NULL)
}

# Predicted outcome probabilities for one class in a distal_pooled model,
# evaluated at covariates = 0 (i.e., the class intercept only).
.pred_probs_pooled <- function(beta_mat, K, D_cov, k) {
  L        <- K + D_cov
  U_k      <- matrix(0, nrow = 1, ncol = L)
  U_k[1, k] <- 1                                   # one-hot class indicator
  as.vector(distal_forward(U_k, beta_mat))
}

# Predicted outcome probabilities for one class in a distal_regression model,
# evaluated at covariates = 0 (i.e., using the intercept column only).
.pred_probs_reg <- function(betas_k, D) {
  U       <- matrix(0, nrow = 1, ncol = D)
  U[1, 1] <- 1                                     # intercept; covariates at 0
  as.vector(distal_forward(U, betas_k))
}

#' Summarise a Fitted Mixture Model
#'
#' @description
#' Prints a detailed summary of the structural model parameters. Depending on
#' which structural model was fitted, this includes covariate regression
#' coefficients (as odds ratios with 95\% confidence intervals and p-values),
#' distal outcome means, or class-specific regression effects. If no structural
#' model is present, a notice is printed directing the user to
#' \code{\link{measurement_summary}}.
#'
#' @param object A fitted \code{mixture_model} object returned by
#'   \code{\link{fit_mixture}}.
#' @param ref_class Integer. The reference latent class for pairwise contrasts.
#'   Defaults to the first class (\code{1}).
#' @param ... Currently unused. Present for S3 method compatibility.
#'
#' @return Invisibly, a list holding the printed numbers in tidy form, ready
#'   for further use: \code{$coefficients} (one row per class contrast and
#'   covariate: estimate, SE, p, odds ratio and its confidence limits),
#'   \code{$omnibus} (the per-covariate omnibus Wald tests), and, when a
#'   distal outcome is present, \code{$outcome} (predicted probabilities or
#'   class means/estimates with their tests). Returns \code{NULL} when the
#'   model has no structural part.
#'
#'   For a categorical outcome with no covariate, the printed omnibus test
#'   asks whether the classes' outcome probabilities are equal, and is formed
#'   on those probabilities (delta method). It is kept in
#'   \code{$outcome$omnibus}; the same hypothesis tested on the log-odds
#'   scale, which gives a different value in finite samples, is in
#'   \code{$outcome$omnibus_logit}. With covariates of the outcome a class's
#'   probabilities depend on the covariate values, so the omnibus is on the
#'   log-odds scale; the printed line names the scale either way, and the
#'   two lines are not comparable with each other.
#'
#' @examples
#' set.seed(1)
#' X <- matrix(rbinom(500, 1, 0.5), nrow = 100)
#' fit <- fit_mixture(X, n_components = 2, measurement = "binary")
#' summary(fit)
#'
#' @export
summary.mixture_model <- function(object, ref_class = NULL, ...) {
  K <- object$n_components
  if (is.null(ref_class)) ref_class <- 1

  # Input validation: ref_class must be a valid class index.
  # Without this guard the function starts printing output, then crashes
  # mid-way with a cryptic "subscript out of bounds" error.
  if (!is.numeric(ref_class) || length(ref_class) != 1 ||
      ref_class < 1 || ref_class > K)
    stop(sprintf(
      "ref_class must be an integer between 1 and %d. Got: %s",
      K, ref_class
    ))

  # Repeated ahead of everything else: a structural result read off a fit whose
  # measurement model has a collapsed class is not worth interpreting, so the
  # note has to come before the coefficients rather than after them.
  .print_degenerate_note(object)
  .print_identification_note(object)
  .print_group_order_note(object)

  if (is.null(object$sm)) {
    # How many restarts found this solution: print() shows it under the
    # log-likelihood, and it is repeated here for anyone who goes straight to
    # summary(), since it bears on whether anything else is worth reading.
    .print_replication_note(object)
    cat("Notice: No structural model found. Use measurement_summary() for item parameters.\n")
    return(invisible())
  }

  # A joint model of predictors and several distal outcomes: every section
  # below reads one block named "distal", so each outcome is shown in turn
  # through a view holding that block alone (the class predictors with the
  # first). The sections themselves are unchanged.
  blocks <- .distal_blocks(object$sm, object$Y)
  if (length(blocks) > 1L) {
    others <- setdiff(names(object$sm$models), blocks)
    res <- lapply(seq_along(blocks), function(j) {
      v <- object
      keep <- c(if (j == 1L) others, blocks[[j]])
      v$sm$models            <- v$sm$models[keep]
      v$sm$columns_per_model <- v$sm$columns_per_model[keep]
      v$step3_counts         <- .subset_step3_counts(v$step3_counts, keep)
      # The outcome's own columns, so its slopes are named after its own
      # covariates once the block is renamed "distal" (.outcome_cov_names()).
      cpm <- object$sm$columns_per_model
      pos <- match(blocks[[j]], names(cpm))
      if (!is.na(pos) && !is.null(colnames(object$Y)))
        v$.outcome_block_names <- colnames(object$Y)[
          sum(cpm[seq_len(pos - 1L)]) + seq_len(cpm[[pos]])]
      names(v$sm$models)[length(keep)]            <- "distal"
      names(v$sm$columns_per_model)[length(keep)] <- "distal"
      cat(sprintf("\nDistal outcome %d of %d: %s\n", j, length(blocks),
                  names(blocks)[j]))
      summary.mixture_model(v, ref_class = ref_class, ...)
    })
    out <- res[[1L]]
    out$outcome  <- NULL
    out$outcomes <- stats::setNames(lapply(res, `[[`, "outcome"), names(blocks))
    return(invisible(out))
  }

  # Everything printed below is also collected here and returned invisibly,
  # so vignettes and downstream code can use the numbers without re-deriving
  # them from the model internals.
  out <- list(ref_class  = ref_class,
              n_classes  = K,
              n_steps    = object$n_steps,
              correction = object$correction,
              assignment = object$assignment)

  cat("=========================================================\n")
  cat("             STRUCTURAL MODEL SUMMARY                    \n")
  cat("=========================================================\n")
  .print_replication_note(object)
  # The sample of each step, in print()'s form (R/case_counts.R).
  out$n <- .summary_case_counts(object)

  # A. Covariate model
  sm_sub <- NULL
  if (inherits(object$sm, "covariate")) sm_sub <- object$sm
  if (inherits(object$sm, "nested") && "predictor" %in% names(object$sm$models))
    sm_sub <- object$sm$models$predictor

  if (!is.null(sm_sub) && !is.null(sm_sub$parameters$hessian)) {
    cat("\nCATEGORICAL LATENT VARIABLE REGRESSION (CLASS PREDICTORS)\n")
    unit <- object$unit_label %||% "Class"
    cat(sprintf("Reference %s: %d\n", unit, ref_class))
    # A covariate standard error can come from any of several estimators that
    # differ by up to a factor of two, so the printed table names the one used
    # rather than leaving the reader to guess (Bakk, Oberski & Vermunt, 2014).
    cat(sprintf("Standard errors: %s\n",
                sm_sub$parameters$V_method %||%
                  if (!is.null(sm_sub$parameters$V_robust))
                    "Survey-robust (linearization)" else "Q-function Hessian"))
    if (K >= 3L && !is.null(sm_sub$target))
      cat(sprintf(paste0("Binomial model: the predictors move class %d's odds ",
                         "against the rest;\nthe other classes' slopes are ",
                         "fixed at 0.\n"), sm_sub$target))
    cat("---------------------------------------------------------\n")

    betas     <- sm_sub$parameters$beta
    D         <- ncol(betas)
    var_names <- if (!is.null(colnames(betas))) colnames(betas) else paste0("V", 1:D)
    # The label column sizes itself to the longest (shortened) predictor name:
    # a dummy-coded predictor name runs past fifteen characters routinely, and
    # names past the shortening cap are abbreviated with a key printed under
    # the table. The data frame returned by summary() keeps the full names.
    disp      <- .shorten_labels(var_names)
    label_w   <- .label_width(disp, min = 20L)
    # The same covariance confint() uses: the stored one when there is one,
    # else the free block of the Hessian inverted on its own -- never the
    # padded K*D matrix (see .covariate_sigma_full()).
    Sigma     <- if (!is.null(sm_sub$parameters$V_robust))
      sm_sub$parameters$V_robust else
      .covariate_sigma_full(betas, sm_sub$parameters$hessian)

    cat(sprintf("  %-*s %9s  %s  %s\n", label_w,
                "", "OR", "       [95% CI]       ", "P-Value"))

    # A binomial (target vs the rest) model: a slope contrast between two
    # non-target classes is held at zero, and is printed as such.
    tgt     <- if (K >= 3L) sm_sub$target
    slope_v <- if (isFALSE(sm_sub$intercept)) seq_len(D) else seq_len(D)[-1L]

    cov_rows <- vector("list", (K - 1L) * D)
    row_i    <- 0L
    for (c in setdiff(1:K, ref_class)) {
      cat(sprintf("\n%s %d ON\n", unit, c))
      for (v in 1:D) {
        est     <- betas[c, v] - betas[ref_class, v]
        idx_c   <- (c - 1) * D + v
        idx_ref <- (ref_class - 1) * D + v
        var_diff <- Sigma[idx_c, idx_c] + Sigma[idx_ref, idx_ref] -
          2 * Sigma[idx_c, idx_ref]
        se    <- sqrt(max(0, var_diff))
        z_val <- est / se
        p_val <- 2 * (1 - pnorm(abs(z_val)))
        fixed_cell <- !is.null(tgt) && v %in% slope_v && c != tgt &&
          ref_class != tgt
        if (fixed_cell) {
          se <- z_val <- p_val <- NA_real_
          cat(sprintf("  %-*s %9.3f  %-22s  %s\n", label_w, disp[v], exp(est),
                      "(fixed)", ""))
        } else
        cat(sprintf("  %-*s %9.3f  [%9.3f, %9.3f]  %s\n",
                    label_w, disp[v], exp(est),
                    exp(est - 1.96 * se), exp(est + 1.96 * se),
                    .fmt_pval(p_val)))
        row_i <- row_i + 1L
        cov_rows[[row_i]] <- data.frame(
          class = c, term = var_names[v], estimate = est, se = se,
          z = z_val, p = p_val, OR = exp(est),
          OR_lower = exp(est - 1.96 * se), OR_upper = exp(est + 1.96 * se),
          stringsAsFactors = FALSE)
      }
    }
    out$coefficients <- .rbind_tidy(cov_rows[seq_len(row_i)])
    .cat_label_legend(disp)

    # The binomial reading: the target's slope against any other class is
    # its slope against the rest taken together.
    if (!is.null(tgt) && length(slope_v)) {
      r0 <- .covariate_target_ref(K, tgt)
      cat(sprintf("\nClass %d vs the rest (binomial logit)\n", tgt))
      for (v in slope_v) {
        i1 <- (tgt - 1) * D + v; i0 <- (r0 - 1) * D + v
        est <- betas[tgt, v] - betas[r0, v]
        se  <- sqrt(max(0, Sigma[i1, i1] + Sigma[i0, i0] - 2 * Sigma[i1, i0]))
        cat(sprintf("  %-*s OR = %.3f  [%.3f, %.3f]  %s\n", label_w, disp[v],
                    exp(est), exp(est - 1.96 * se), exp(est + 1.96 * se),
                    .fmt_pval(2 * (1 - pnorm(abs(est / se))))))
      }
    }

    out$omnibus <- .print_covariate_omnibus(object, sm_sub, ref_class)
  }

  # B0. Categorical distal outcome with no covariate (distal_categorical).
  #     This section is checked before B because distal_categorical inherits
  #     from distal_pooled; without the explicit class check below, section B
  #     would match first and display the wrong header.
  cat_sub <- NULL
  if (inherits(object$sm, "distal_categorical"))
    cat_sub <- object$sm
  if (inherits(object$sm, "nested") && "distal" %in% names(object$sm$models) &&
      inherits(object$sm$models$distal, "distal_categorical"))
    cat_sub <- object$sm$models$distal

  if (!is.null(cat_sub) && !is.null(cat_sub$parameters$beta_pooled)) {
    cat("\nCATEGORICAL DISTAL OUTCOME (CLASS PROBABILITIES)\n")
    .cat_se_method(cat_sub)
    cat("---------------------------------------------------------\n")

    beta_mat  <- cat_sub$parameters$beta_pooled
    M_minus_1 <- nrow(beta_mat)
    K_distal  <- K
    # distal_categorical has no covariate columns; D_cov is always 0.
    D_cov <- ncol(beta_mat) - K_distal
    M     <- M_minus_1 + 1L

    if (M_minus_1 == 0L) {
      cat("  (Constant outcome - no parameters to display)\n")
    } else {
      Sigma <- .pinv_scaled(-cat_sub$parameters$hessian)

      # --- Omnibus test, on the class probabilities (.wald_omnibus_probs());
      #     the logit form is kept on the returned object ---
      omni_logit <- .wald_omnibus_pooled(beta_mat, cat_sub$parameters$hessian,
                                         K_distal, D_cov, ref_class)
      omni <- .wald_omnibus_probs(beta_mat, cat_sub$parameters$hessian,
                                  K_distal, ref_class)
      # The scale is named: with covariates the test below is on the
      # log-odds, and the two forms are different numbers.
      if (!is.na(omni$stat)) {
        cat(sprintf(
          "\nOmnibus test (class differences, probability scale): Wald chi^2(%d) = %.2f, %s\n",
          omni$df, omni$stat, .fmt_p_text(omni$p)))
      }

      # --- Predicted probabilities ---
      pp <- matrix(NA_real_, K_distal, M,
                   dimnames = list(paste("Class", seq_len(K_distal)),
                                   paste("Cat", seq_len(M))))
      cat("\nPredicted Probabilities:\n")
      cat(sprintf("  %-12s", ""))
      for (m in seq_len(M)) cat(sprintf(" Cat %-4d", m))
      cat("\n")
      for (k in seq_len(K_distal)) {
        probs <- .pred_probs_pooled(beta_mat, K_distal, D_cov = 0L, k)
        pp[k, ] <- probs
        cat(sprintf("  Class %-6d", k))
        for (m in seq_len(M)) cat(sprintf("  %6.3f ", probs[m]))
        cat("\n")
      }

      # --- Pairwise OR table ---
      or_rows <- list()
      cat(sprintf("\nPairwise Odds Ratios (Reference: Class %d)\n", ref_class))
      cat("                     OR       [95% CI]        P-Value\n")
      for (m in seq_len(M_minus_1)) {
        cat(sprintf("\nOutcome Category %d (vs Category 1) ON\n", m + 1L))
        cat("  Latent Class:\n")
        for (c in setdiff(seq_len(K_distal), ref_class)) {
          est      <- beta_mat[m, c] - beta_mat[m, ref_class]
          idx_c    <- (m - 1L) * K_distal + c
          idx_ref  <- (m - 1L) * K_distal + ref_class
          var_diff <- Sigma[idx_c, idx_c] + Sigma[idx_ref, idx_ref] -
            2 * Sigma[idx_c, idx_ref]
          se    <- sqrt(max(0, var_diff))
          z_val <- if (se > 0) est / se else NA_real_
          p_val <- if (!is.na(z_val)) 2 * (1 - pnorm(abs(z_val))) else NA_real_
          cat(sprintf("    Class %d        %7.3f  [%6.3f, %6.3f]  %s\n",
                      c, exp(est), exp(est - 1.96 * se), exp(est + 1.96 * se),
                      .fmt_pval(p_val)))
          or_rows[[length(or_rows) + 1L]] <- data.frame(
            category = m + 1L, class = c, estimate = est, se = se, p = p_val,
            OR = exp(est), OR_lower = exp(est - 1.96 * se),
            OR_upper = exp(est + 1.96 * se), stringsAsFactors = FALSE)
        }
      }
      out$outcome <- list(
        type    = "categorical",
        omnibus = data.frame(chi2 = omni$stat, df = omni$df, p = omni$p),
        omnibus_logit = data.frame(chi2 = omni_logit$stat, df = omni_logit$df,
                                   p = omni_logit$p),
        predicted_probabilities = pp,
        odds_ratios = .rbind_tidy(or_rows))
    }
  }

  # B. Categorical distal outcome with a pooled covariate slope (distal_pooled).
  #    Excludes distal_categorical, which is handled in section B0 above.
  pooled_sub <- NULL
  if (inherits(object$sm, "distal_pooled") &&
      !inherits(object$sm, "distal_categorical")) pooled_sub <- object$sm
  if (inherits(object$sm, "nested") && "distal" %in% names(object$sm$models) &&
      inherits(object$sm$models$distal, "distal_pooled") &&
      !inherits(object$sm$models$distal, "distal_categorical"))
    pooled_sub <- object$sm$models$distal

  if (!is.null(pooled_sub) && !is.null(pooled_sub$parameters$beta_pooled)) {
    cat("\nCATEGORICAL DISTAL OUTCOME (POOLED SLOPES)\n")
    .cat_se_method(pooled_sub)
    cat("---------------------------------------------------------\n")

    beta_mat  <- pooled_sub$parameters$beta_pooled
    M_minus_1 <- nrow(beta_mat)
    K_distal  <- K
    D_cov     <- ncol(beta_mat) - K_distal
    M         <- M_minus_1 + 1L
    Sigma     <- .pinv_scaled(-pooled_sub$parameters$hessian)
    var_names <- .outcome_cov_names(object, D_cov)

    if (M_minus_1 > 0L) {

      # --- Omnibus test ---
      omni <- .wald_omnibus_pooled(beta_mat, pooled_sub$parameters$hessian,
                                   K_distal, D_cov, ref_class)
      # On the log-odds: with covariates a class's probability depends on
      # where they are held, so only the logit differences are one quantity.
      if (!is.na(omni$stat)) {
        cat(sprintf(
          "\nOmnibus test (class differences, log-odds scale%s): Wald chi^2(%d) = %.2f, %s\n",
          if (D_cov > 0) ", adjusted for the covariates" else "",
          omni$df, omni$stat, .fmt_p_text(omni$p)))
      }

      # --- Predicted probabilities (primary display) ---
      pp <- matrix(NA_real_, K_distal, M,
                   dimnames = list(paste("Class", seq_len(K_distal)),
                                   paste("Cat", seq_len(M))))
      cov_note <- if (D_cov > 0) " (covariates held at zero)" else ""
      cat(sprintf("\nPredicted Probabilities%s:\n", cov_note))
      cat(sprintf("  %-12s", ""))
      for (m in seq_len(M)) cat(sprintf(" Cat %-4d", m))
      cat("\n")
      for (k in seq_len(K_distal)) {
        probs <- .pred_probs_pooled(beta_mat, K_distal, D_cov, k)
        pp[k, ] <- probs
        cat(sprintf("  Class %-6d", k))
        for (m in seq_len(M)) cat(sprintf("  %6.3f ", probs[m]))
        cat("\n")
      }

      # --- Pairwise OR table (secondary) ---
      or_rows  <- list()
      cov_rows <- list()
      cat(sprintf("\nPairwise Odds Ratios (Reference: Class %d)\n", ref_class))
      cat("                     OR       [95% CI]        P-Value\n")
      for (m in seq_len(M_minus_1)) {
        cat(sprintf("\nOutcome Category %d (vs Category 1) ON\n", m + 1L))
        cat("  Latent Class:\n")
        for (c in setdiff(seq_len(K_distal), ref_class)) {
          est      <- beta_mat[m, c] - beta_mat[m, ref_class]
          idx_c    <- (m - 1L) * (K_distal + D_cov) + c
          idx_ref  <- (m - 1L) * (K_distal + D_cov) + ref_class
          var_diff <- Sigma[idx_c, idx_c] + Sigma[idx_ref, idx_ref] -
            2 * Sigma[idx_c, idx_ref]
          se    <- sqrt(max(0, var_diff))
          z_val <- if (se > 0) est / se else NA_real_
          p_val <- if (!is.na(z_val)) 2 * (1 - pnorm(abs(z_val))) else NA_real_
          cat(sprintf("    Class %d        %7.3f  [%6.3f, %6.3f]  %s\n",
                      c, exp(est), exp(est - 1.96 * se), exp(est + 1.96 * se),
                      .fmt_pval(p_val)))
          or_rows[[length(or_rows) + 1L]] <- data.frame(
            category = m + 1L, class = c, estimate = est, se = se, p = p_val,
            OR = exp(est), OR_lower = exp(est - 1.96 * se),
            OR_upper = exp(est + 1.96 * se), stringsAsFactors = FALSE)
        }
        if (D_cov > 0) {
          cat("  Covariates (Pooled Slope):\n")
          for (v in seq_len(D_cov)) {
            est   <- beta_mat[m, K_distal + v]
            idx   <- (m - 1L) * (K_distal + D_cov) + K_distal + v
            se    <- sqrt(max(0, Sigma[idx, idx]))
            z_val <- if (se > 0) est / se else NA_real_
            p_val <- if (!is.na(z_val)) 2 * (1 - pnorm(abs(z_val))) else NA_real_
            cat(sprintf("    %-13s %7.3f  [%6.3f, %6.3f]  %s\n",
                        var_names[v], exp(est),
                        exp(est - 1.96 * se), exp(est + 1.96 * se),
                        .fmt_pval(p_val)))
            cov_rows[[length(cov_rows) + 1L]] <- data.frame(
              category = m + 1L, term = var_names[v], estimate = est, se = se,
              p = p_val, OR = exp(est), OR_lower = exp(est - 1.96 * se),
              OR_upper = exp(est + 1.96 * se), stringsAsFactors = FALSE)
          }
        }
      }
      out$outcome <- list(
        type    = "categorical",
        omnibus = data.frame(chi2 = omni$stat, df = omni$df, p = omni$p),
        predicted_probabilities = pp,
        odds_ratios = .rbind_tidy(or_rows),
        covariate_effects = .rbind_tidy(cov_rows))
    }
  }

  # C. Distal regression (moderated)
  distal_sub <- NULL
  if (inherits(object$sm, "distal_regression")) distal_sub <- object$sm
  if (inherits(object$sm, "nested") && "distal" %in% names(object$sm$models) &&
      inherits(object$sm$models$distal, "distal_regression"))
    distal_sub <- object$sm$models$distal

  if (!is.null(distal_sub) && !is.null(distal_sub$parameters$betas)) {
    cat("\nCATEGORICAL DISTAL OUTCOME (CLASS-SPECIFIC SLOPES)\n")
    .cat_se_method(distal_sub)
    cat("---------------------------------------------------------\n")

    distal_betas <- distal_sub$parameters$betas
    K_distal     <- dim(distal_betas)[1]
    M_minus_1    <- dim(distal_betas)[2]
    D_distal     <- dim(distal_betas)[3]
    M            <- M_minus_1 + 1L

    if (M_minus_1 == 0L) {
      cat("  (Constant outcome - no parameters to display)\n")
    } else {
      var_names <- c("Intercept", .outcome_cov_names(object, D_distal - 1L))
      cov_note  <- if (D_distal > 1L) " (covariates held at zero)" else ""

      # --- Predicted probabilities (primary display) ---
      pp <- matrix(NA_real_, K_distal, M,
                   dimnames = list(paste("Class", seq_len(K_distal)),
                                   paste("Cat", seq_len(M))))
      cat(sprintf("\nPredicted Probabilities%s:\n", cov_note))
      cat(sprintf("  %-12s", ""))
      for (m in seq_len(M)) cat(sprintf(" Cat %-4d", m))
      cat("\n")
      for (k in seq_len(K_distal)) {
        betas_k <- matrix(distal_betas[k, , ], nrow = M_minus_1, ncol = D_distal)
        probs   <- .pred_probs_reg(betas_k, D_distal)
        pp[k, ] <- probs
        cat(sprintf("  Class %-6d", k))
        for (m in seq_len(M)) cat(sprintf("  %6.3f ", probs[m]))
        cat("\n")
      }

      # --- Class-specific OR tables (secondary) ---
      est_rows <- list()
      cat("\nClass-Specific Estimates\n")
      cat("                     OR       [95% CI]        P-Value\n")
      for (k in seq_len(K_distal)) {
        cat(sprintf("\nClass %d:\n", k))
        Sigma <- if (!is.null(distal_sub$parameters$hessians) &&
                     length(distal_sub$parameters$hessians) >= k)
          .pinv_scaled(-distal_sub$parameters$hessians[[k]])
        else
          matrix(0, M_minus_1 * D_distal, M_minus_1 * D_distal)

        for (m in seq_len(M_minus_1)) {
          cat(sprintf("  Outcome Category %d (vs Category 1) ON\n", m + 1L))
          for (v in seq_len(D_distal)) {
            est   <- distal_betas[k, m, v]
            idx   <- (m - 1L) * D_distal + v
            se    <- sqrt(max(0, Sigma[idx, idx]))
            z_val <- if (se > 0) est / se else NA_real_
            p_val <- if (!is.na(z_val)) 2 * (1 - pnorm(abs(z_val))) else NA_real_
            if (se > 0) {
              cat(sprintf("    %-13s %7.3f  [%6.3f, %6.3f]  %s\n",
                          var_names[v], exp(est),
                          exp(est - 1.96 * se), exp(est + 1.96 * se),
                          .fmt_pval(p_val)))
            } else {
              cat(sprintf("    %-13s %7.3f  [   N/A,    N/A]       N/A\n",
                          var_names[v], exp(est)))
            }
            est_rows[[length(est_rows) + 1L]] <- data.frame(
              class = k, category = m + 1L, term = var_names[v],
              estimate = est, se = if (se > 0) se else NA_real_, p = p_val,
              OR = exp(est), stringsAsFactors = FALSE)
          }
        }
      }
      # Does a covariate's effect differ by class? A Wald test that its slopes
      # are equal in every class, jointly over the outcome's categories, from
      # the covariance over all classes (`V_outcome`, reader order: class,
      # then category, then term).
      slope_tests <- NULL
      Vo <- distal_sub$parameters$V_outcome
      if (!is.null(Vo) && K_distal > 1L && D_distal > 1L) {
        b_vec <- unlist(lapply(seq_len(K_distal), function(k)
          as.vector(t(matrix(distal_betas[k, , ], M_minus_1, D_distal)))))
        pos <- function(k, m, v) (k - 1L) * M_minus_1 * D_distal +
          (m - 1L) * D_distal + v
        cat("\nDoes the effect differ by class? (Wald test, slopes equal in every class)\n")
        for (v in 2:D_distal) {
          R <- matrix(0, (K_distal - 1L) * M_minus_1, length(b_vec))
          r <- 0L
          for (k in 2:K_distal) for (m in seq_len(M_minus_1)) {
            r <- r + 1L
            R[r, pos(k, m, v)] <- 1
            R[r, pos(1L, m, v)] <- -1
          }
          d  <- R %*% b_vec
          W  <- as.numeric(t(d) %*% .pinv_scaled(R %*% Vo %*% t(R)) %*% d)
          df <- nrow(R)
          p  <- stats::pchisq(W, df, lower.tail = FALSE)
          cat(sprintf("  %-13s chi^2(%d) = %.2f, %s\n", var_names[v], df, W,
                      .fmt_p_text(p)))
          slope_tests <- rbind(slope_tests, data.frame(
            term = var_names[v], chi2 = W, df = df, p = p,
            stringsAsFactors = FALSE))
        }
      }
      out$outcome <- list(
        type = "categorical",
        predicted_probabilities = pp,
        estimates = .rbind_tidy(est_rows),
        slope_tests = slope_tests)
    }
  }

  # D. Continuous distal (means)
  cont_sub <- NULL
  if (inherits(object$sm, "distal_continuous")) cont_sub <- object$sm
  if (inherits(object$sm, "nested") && "distal" %in% names(object$sm$models) &&
      inherits(object$sm$models$distal, "distal_continuous"))
    cont_sub <- object$sm$models$distal

  if (!is.null(cont_sub) && !is.null(cont_sub$parameters$means)) {
    cat("\nCONTINUOUS DISTAL OUTCOME (MEANS)\n")
    .cat_se_method(cont_sub)
    cat("---------------------------------------------------------\n")

    means    <- as.vector(cont_sub$parameters$means)
    ses      <- as.vector(cont_sub$parameters$ses)
    Sigma_mu <- cont_sub$parameters$Sigma_mu   # NULL for non-BCH models

    # Omnibus Wald test for equality of class means
    omni <- .wald_omnibus_means(means, ses, K, Sigma_mu = Sigma_mu)
    if (!is.na(omni$stat)) {
      cat(sprintf(
        "\nOmnibus test (class differences): Wald chi^2(%d) = %.2f, %s\n",
        omni$df, omni$stat, .fmt_p_text(omni$p)))
    }

    cat("\n                 Mean       [95% CI]        SE\n")
    for (k in seq_len(K)) {
      mu <- means[k]
      se <- ses[k]
      cat(sprintf("  Class %d      %7.3f  [%6.3f, %6.3f]   %7.3f\n",
                  k, mu, mu - 1.96 * se, mu + 1.96 * se, se))
    }
    # Which classes differ, not just whether any do. The omnibus above is one
    # joint statistic; what gets written up is the contrast, and computing it
    # by hand from the two standard errors gets it wrong, because the class
    # means are correlated. The categorical outcome sections print their own
    # contrasts already (the odds-ratio tables), so this is the branch that had
    # nothing.
    #
    # Printed only for a handful of classes: at K = 8 the all-pairs table is
    # twenty-eight rows and would bury the summary it is part of. Above the cap
    # the table is a call away, and either way it is returned.
    contrasts <- tryCatch(outcome_contrasts(object), error = function(e) NULL)
    if (!is.null(contrasts)) {
      if (K <= 5L) {
        cat("\nPairwise class differences:\n")
        cat("                    Difference       [95% CI]        P-Value\n")
        for (i in seq_len(nrow(contrasts))) {
          cat(sprintf(
            "  Class %d vs %d       %7.3f  [%6.3f, %6.3f]  %s\n",
            contrasts$class[i], contrasts$reference[i], contrasts$estimate[i],
            contrasts$lower[i], contrasts$upper[i], .fmt_pval(contrasts$p[i])))
        }
      } else {
        cat(sprintf(paste0("\n%d pairwise class differences are not printed at ",
                           "%d classes; see outcome_contrasts(fit).\n"),
                    nrow(contrasts), K))
      }
    }

    out$outcome <- list(
      type    = "continuous",
      omnibus = data.frame(chi2 = omni$stat, df = omni$df, p = omni$p),
      means   = data.frame(class = seq_len(K), mean = means, se = ses,
                           lower = means - 1.96 * ses,
                           upper = means + 1.96 * ses),
      contrasts = contrasts)
  }

  # E. Continuous distal regression
  cont_reg_sub <- NULL
  if (inherits(object$sm, "distal_continuous_regression")) cont_reg_sub <- object$sm
  if (inherits(object$sm, "nested") && "distal" %in% names(object$sm$models) &&
      inherits(object$sm$models$distal, "distal_continuous_regression"))
    cont_reg_sub <- object$sm$models$distal

  if (!is.null(cont_reg_sub) && !is.null(cont_reg_sub$parameters$betas)) {
    cat("\nCONTINUOUS DISTAL REGRESSION (Y ~ Z * Class)\n")
    .cat_se_method(cont_reg_sub)
    cat("---------------------------------------------------------\n")

    betas     <- cont_reg_sub$parameters$betas
    ses       <- cont_reg_sub$parameters$ses
    D         <- ncol(betas)
    var_names <- if (!is.null(colnames(betas))) colnames(betas) else
      c("Intercept", .outcome_cov_names(object, D - 1L))
    disp      <- .shorten_labels(var_names)
    label_w   <- .label_width(disp, min = 13L)
    hdr_pad   <- strrep(" ", 17L + label_w - 13L)

    # Omnibus Wald test on class intercepts (class-specific means at Z = 0).
    # Uses the model-based SE for each intercept (sigma^2 * B_inv_k[1,1]),
    # assuming classes are independent (a Wald test of equality).
    intercepts <- betas[, 1L]
    int_ses    <- ses[, 1L]   # already model-based if fitted with BCH v2
    prec_int   <- 1 / pmax(int_ses^2, 1e-15)
    mu_bar_int <- sum(prec_int * intercepts) / sum(prec_int)
    W_stat_int <- sum(prec_int * (intercepts - mu_bar_int)^2)
    omni <- list(stat = W_stat_int, df = K - 1L,
                 p = pchisq(W_stat_int, df = K - 1L, lower.tail = FALSE))
    if (!is.na(omni$stat)) {
      cov_note <- if (D > 1L) " at covariate zero" else ""
      cat(sprintf(
        "\nOmnibus test (class differences%s): Wald chi^2(%d) = %.2f, %s\n",
        cov_note, omni$df, omni$stat, .fmt_p_text(omni$p)))
    }

    est_rows <- list()
    cat("\n")
    for (k in seq_len(K)) {
      cat(sprintf("Class %d:\n", k))
      cat(hdr_pad, "Estimate   [95% CI]        P-Value\n", sep = "")
      for (v in seq_len(D)) {
        est   <- betas[k, v]
        se    <- ses[k, v]
        z_val <- if (se > 0) est / se else NA_real_
        p_val <- if (!is.na(z_val)) 2 * (1 - pnorm(abs(z_val))) else NA_real_
        cat(sprintf("  %-*s %7.3f  [%6.3f, %6.3f]  %s\n",
                    label_w, disp[v], est, est - 1.96 * se, est + 1.96 * se,
                    .fmt_pval(p_val)))
        est_rows[[length(est_rows) + 1L]] <- data.frame(
          class = k, term = var_names[v], estimate = est, se = se, p = p_val,
          lower = est - 1.96 * se, upper = est + 1.96 * se,
          stringsAsFactors = FALSE)
      }
      cat("\n")
    }

    #  Per-covariate Wald(=) tests: H0: slope_k equal across all classes
    # Uses the diagonal independence approximation (separate per-class
    # regressions).
    # Contrast matrix R = [-1 | I_{K-1}], df = K-1.
    eq_rows <- list()
    if (K > 1L && D > 1L) {
      cat("---------------------------------------------------------\n")
      cat("Wald tests (equality of slopes across classes):\n")
      cat(sprintf("  %-*s   Wald(%s)%s  P-Value\n",
                  label_w, "", paste0("chi^2(", K - 1L, ")"), ""))
      R_eq <- cbind(-1, diag(K - 1L))
      for (v in 2L:D) {
        theta_v <- betas[, v]
        var_v   <- ses[, v]^2
        V_c     <- R_eq %*% diag(var_v) %*% t(R_eq)
        th_c    <- R_eq %*% theta_v
        W_v     <- tryCatch(
          as.numeric(t(th_c) %*% solve(V_c) %*% th_c),
          error = function(e) NA_real_)
        p_v     <- if (!is.na(W_v))
          pchisq(W_v, df = K - 1L, lower.tail = FALSE) else NA_real_
        cat(sprintf("  %-*s   %8.2f          %s\n",
                    label_w, disp[v], W_v, .fmt_pval(p_v)))
        eq_rows[[length(eq_rows) + 1L]] <- data.frame(
          term = var_names[v], chi2 = W_v, df = K - 1L, p = p_v,
          stringsAsFactors = FALSE)
      }
    }
    .cat_label_legend(disp)
    out$outcome <- list(
      type      = "continuous",
      omnibus   = data.frame(chi2 = omni$stat, df = omni$df, p = omni$p),
      estimates = .rbind_tidy(est_rows),
      slope_equality = .rbind_tidy(eq_rows))
  }

  # F. Continuous distal pooled
  cont_pool_sub <- NULL
  if (inherits(object$sm, "distal_continuous_pooled")) cont_pool_sub <- object$sm
  if (inherits(object$sm, "nested") && "distal" %in% names(object$sm$models) &&
      inherits(object$sm$models$distal, "distal_continuous_pooled"))
    cont_pool_sub <- object$sm$models$distal

  if (!is.null(cont_pool_sub) && !is.null(cont_pool_sub$parameters$beta_pooled)) {
    cat("\nCONTINUOUS DISTAL POOLED REGRESSION (Main Effects)\n")
    .cat_se_method(cont_pool_sub)
    cat("---------------------------------------------------------\n")

    theta     <- as.vector(cont_pool_sub$parameters$beta_pooled)
    ses       <- as.vector(cont_pool_sub$parameters$ses)
    K_distal  <- K
    mod_idx   <- cont_pool_sub$moderated %||% integer(0)
    D_mod     <- length(mod_idx)
    D_cov     <- length(theta) - K_distal - K_distal * D_mod  # pooled-slope count

    # Use stored column names when available; fall back to Z1, Z2, ...
    stored_names <- colnames(cont_pool_sub$parameters$beta_pooled)
    # `>=`: with pooled slopes only, the names are exactly K + D_cov long.
    var_names <- if (!is.null(stored_names) && D_cov > 0 &&
                     length(stored_names) >= K_distal + D_cov)
      stored_names[(K_distal + 1L):(K_distal + D_cov)]
    else .outcome_cov_names(object, D_cov)
    mod_block_names <- if (!is.null(stored_names) && D_mod > 0)
      stored_names[(K_distal + D_cov + 1L):length(stored_names)]
    else character(0)

    # Omnibus Wald test on class intercepts
    # When cov_theta is available (BCH step stored it), use the full
    # model-based contrast Wald: H0: int_k = int_1 for all k != 1.
    # This omnibus formulation accounts for the
    # covariance between intercept estimates.
    cov_theta  <- cont_pool_sub$parameters$cov_theta
    intercepts <- theta[seq_len(K_distal)]
    int_ses    <- ses[seq_len(K_distal)]

    if (!is.null(cov_theta) && all(is.finite(cov_theta))) {
      cov_int   <- cov_theta[seq_len(K_distal), seq_len(K_distal)]
      R_int     <- cbind(-1, diag(K_distal - 1L))
      V_contr   <- R_int %*% cov_int %*% t(R_int)
      theta_c   <- R_int %*% intercepts
      W_stat    <- tryCatch(
        as.numeric(t(theta_c) %*% solve(V_contr) %*% theta_c),
        error = function(e) NA_real_
      )
      omni <- list(stat = W_stat, df = K_distal - 1L,
                   p = if (is.na(W_stat)) NA_real_
                   else pchisq(W_stat, df = K_distal - 1L, lower.tail = FALSE))
    } else {
      omni <- .wald_omnibus_means(intercepts, int_ses, K_distal)
    }

    if (!is.na(omni$stat)) {
      # With pooled slopes the class differences are the same at every
      # covariate value; only class-specific slopes tie them to zero.
      cov_note <- if (D_mod > 0) " at covariate zero"
                  else if (D_cov > 0) ", adjusted for the covariates" else ""
      cat(sprintf(
        "\nOmnibus test (class differences%s): Wald chi^2(%d) = %.2f, %s\n",
        cov_note, omni$df, omni$stat, .fmt_p_text(omni$p)))
    }

    int_rows <- list()
    # With covariates an intercept is the class's mean where every covariate
    # is zero, which can sit far from the data (an age of zero).
    cat(sprintf("\n  Latent Class (Intercepts%s):\n",
                if (D_cov > 0) ", covariates held at zero" else ""))
    cat("                 Estimate   [95% CI]        P-Value\n")
    for (k in seq_len(K_distal)) {
      est   <- theta[k]
      se    <- ses[k]
      z_val <- if (se > 0) est / se else NA_real_
      p_val <- if (!is.na(z_val)) 2 * (1 - pnorm(abs(z_val))) else NA_real_
      cat(sprintf("    Class %d      %7.3f  [%6.3f, %6.3f]  %s\n",
                  k, est, est - 1.96 * se, est + 1.96 * se,
                  .fmt_pval(p_val)))
      int_rows[[length(int_rows) + 1L]] <- data.frame(
        class = k, estimate = est, se = se, p = p_val,
        lower = est - 1.96 * se, upper = est + 1.96 * se,
        stringsAsFactors = FALSE)
    }

    slope_rows <- list()
    if (D_cov > 0) {
      disp    <- .shorten_labels(var_names)
      label_w <- .label_width(disp, min = 11L)
      cat("\n  Covariates (Pooled Slopes):\n")
      cat(strrep(" ", 17L + label_w - 11L),
          "Estimate   [95% CI]        P-Value\n", sep = "")
      for (v in seq_len(D_cov)) {
        est   <- theta[K_distal + v]
        se    <- ses[K_distal + v]
        z_val <- if (se > 0) est / se else NA_real_
        p_val <- if (!is.na(z_val)) 2 * (1 - pnorm(abs(z_val))) else NA_real_
        cat(sprintf("    %-*s %7.3f  [%6.3f, %6.3f]  %s\n",
                    label_w, disp[v], est, est - 1.96 * se, est + 1.96 * se,
                    .fmt_pval(p_val)))
        slope_rows[[length(slope_rows) + 1L]] <- data.frame(
          term = var_names[v], estimate = est, se = se, p = p_val,
          lower = est - 1.96 * se, upper = est + 1.96 * se,
          stringsAsFactors = FALSE)
      }
      .cat_label_legend(disp)
    }

    # Class-specific ("moderated") slopes: one row per covariate per class,
    # plus a per-covariate Wald test of slope equality across classes, built
    # from cov_theta with the same contrast pattern as the intercept omnibus
    # above.
    mod_rows <- list()
    if (D_mod > 0) {
      mod_terms <- unique(sub(":Class[0-9]+$", "", mod_block_names))
      if (length(mod_terms) != D_mod) mod_terms <- paste0("Mod", seq_len(D_mod))
      disp_mod  <- .shorten_labels(mod_terms)
      label_w_m <- .label_width(disp_mod, min = 13L)

      cat("\n  Covariates (Class-specific slopes):\n")
      cat(strrep(" ", 17L + label_w_m - 13L),
          "Estimate   [95% CI]        P-Value\n", sep = "")

      offset0 <- K_distal + D_cov
      for (j in seq_len(D_mod)) {
        block_start <- offset0 + (j - 1L) * K_distal
        cat(sprintf("  %s:\n", disp_mod[j]))
        for (k in seq_len(K_distal)) {
          pos   <- block_start + k
          est   <- theta[pos]
          se    <- ses[pos]
          z_val <- if (se > 0) est / se else NA_real_
          p_val <- if (!is.na(z_val)) 2 * (1 - pnorm(abs(z_val))) else NA_real_
          cat(sprintf("    Class %d      %7.3f  [%6.3f, %6.3f]  %s\n",
                      k, est, est - 1.96 * se, est + 1.96 * se,
                      .fmt_pval(p_val)))
          mod_rows[[length(mod_rows) + 1L]] <- data.frame(
            term = mod_terms[j], class = k, estimate = est, se = se, p = p_val,
            lower = est - 1.96 * se, upper = est + 1.96 * se,
            stringsAsFactors = FALSE)
        }

        if (K_distal > 1L && !is.null(cov_theta) && all(is.finite(cov_theta))) {
          idx_j <- block_start + seq_len(K_distal)
          cov_j <- cov_theta[idx_j, idx_j, drop = FALSE]
          R_j   <- cbind(-1, diag(K_distal - 1L))
          th_j  <- theta[idx_j]
          V_j   <- R_j %*% cov_j %*% t(R_j)
          th_c  <- R_j %*% th_j
          W_j   <- tryCatch(as.numeric(t(th_c) %*% solve(V_j) %*% th_c),
                            error = function(e) NA_real_)
          p_j   <- if (!is.na(W_j))
            pchisq(W_j, df = K_distal - 1L, lower.tail = FALSE) else NA_real_
          cat(sprintf(
            "    Wald test (equality across classes): chi^2(%d) = %.2f, %s\n",
            K_distal - 1L, W_j, .fmt_p_text(p_j)))
        }
      }
      .cat_label_legend(disp_mod)
    }

    out$outcome <- list(
      type       = "continuous",
      omnibus    = data.frame(chi2 = omni$stat, df = omni$df, p = omni$p),
      intercepts = .rbind_tidy(int_rows),
      covariate_effects = .rbind_tidy(slope_rows),
      class_specific_slopes = .rbind_tidy(mod_rows))
  }

  # G. Mediation block (add_outcome(mediators = )): the mediator's and the
  #    outcomes' equations, and per outcome the test that the mediator's
  #    slope is the same in every class.
  if (inherits(object$sm, "nested")) {
    jm <- which(vapply(object$sm$models, inherits, logical(1), "mediation_path"))
    if (length(jm)) out$mediation <- .summary_mediation(object$sm, jm)
  }

  cat("=========================================================\n")
  invisible(out)
}

.summary_mediation <- function(sm, jm) {
  mp  <- sm$models[[jm]]
  th  <- .mp_pack(mp)
  lab <- .mp_labels(mp)
  V   <- sm$parameters$vcov_joint
  idx <- grep(paste0("^", names(sm$models)[jm], "\\["), rownames(V))
  Vb  <- V[idx, idx, drop = FALSE]
  se  <- sqrt(pmax(diag(Vb), 0))
  p   <- 2 * stats::pnorm(-abs(th / se))
  tab <- data.frame(parameter = lab, estimate = th, se = se, p = p,
                    lower = th - 1.96 * se, upper = th + 1.96 * se,
                    stringsAsFactors = FALSE)
  cat("\nMEDIATION MODEL (class -> mediator -> outcome)\n")
  cat(sprintf("Standard errors: %s\n", sm$parameters$V_method %||% "joint step 3"))
  if (inherits(mp, "mediation_glm"))
    cat("Binary variables: logistic regressions (\"logit\" rows and their slopes are log-odds).\n")
  cat("---------------------------------------------------------\n")
  w <- max(nchar(lab), 20L)
  cat(sprintf("  %-*s %8s  %18s  %s\n", w, "", "Estimate", "[95% CI]", "P-Value"))
  for (i in seq_along(lab))
    cat(sprintf("  %-*s %8.3f  [%7.3f, %7.3f]  %s\n", w, lab[i], th[i],
                tab$lower[i], tab$upper[i], .fmt_pval(p[i])))
  tests <- NULL
  if (identical(mp$mediator_slopes, "class_specific")) {
    K <- mp$n_components
    mn <- mp$names$mediator
    for (y in mp$names$outcomes %||% character(0)) {
      # Every mediator's slope equal across classes, jointly: (K - 1) per mediator.
      pos <- lapply(mn, function(m)
        which(startsWith(lab, paste0(y, " ON ", m, ": Class"))))
      if (any(lengths(pos) != K)) next
      R1 <- cbind(-1, diag(K - 1L))
      R  <- kronecker(diag(length(mn)), R1)
      pos <- unlist(pos)
      d  <- R %*% th[pos]
      df <- nrow(R)
      Wv <- tryCatch(as.numeric(t(d) %*% solve(R %*% Vb[pos, pos] %*% t(R)) %*% d),
                     error = function(e) NA_real_)
      pv <- stats::pchisq(Wv, df, lower.tail = FALSE)
      cat(sprintf("  Wald test, %s's slope%s on %s equal across classes: chi^2(%d) = %.2f, %s\n",
                  y, if (length(mn) > 1L) "s" else "", paste(mn, collapse = ", "),
                  df, Wv, .fmt_p_text(pv)))
      tests <- rbind(tests, data.frame(outcome = y, chi2 = Wv, df = df, p = pv))
    }
  }
  cat("  Direct and indirect effects: mediation_effects().\n")
  list(parameters = tab, slope_tests = tests)
}

#' Fit a Latent Mixture Model (LCA / LPA)
#'
#' @description
#' The core estimation function. Fits a latent class analysis (LCA) or latent
#' profile analysis (LPA) model using the EM algorithm. Optionally fits a
#' structural model (covariates or distal outcomes) using 1-, 2-, or 3-step
#' estimation with optional bias correction.
#'
#' @param X A numeric matrix or data frame of indicator variables for the
#'   measurement model. Rows are observations; columns are items or variables.
#' @param Y Optional numeric matrix or data frame of outcome or covariate
#'   variables for the structural model. Must be provided when
#'   \code{structural} is not \code{NULL}.
#' @param n_components Positive integer. Number of latent classes (or profiles)
#'   to estimate. Default is \code{2}.
#' @param measurement Character string or named list specifying the measurement
#'   model type. Accepted strings: \code{"binary"} / \code{"bernoulli"},
#'   \code{"categorical"} / \code{"multinoulli"},
#'   \code{"continuous"} / \code{"gaussian_diag"},
#'   \code{"gaussian"} / \code{"gaussian_unit"},
#'   \code{"count"} / \code{"poisson"},
#'   \code{"zip"} (zero-inflated Poisson: per class and item, a rate for
#'   the cases at risk and a probability of a structural zero),
#'   \code{"negbin"} (negative binomial, NB2: per class and item, a mean;
#'   per item, an overdispersion alpha shared by the classes, variance =
#'   mean + alpha mean^2).
#'   Missing values are handled automatically: any indicator column containing
#'   \code{NA} is estimated with a full-information (FIML) variant that masks the
#'   missing cells under a missing-at-random assumption, while complete columns
#'   use the faster complete-data estimator. A single specification (e.g.
#'   \code{"binary"}) therefore covers both complete and incomplete data, and the
#'   fitted object reports any missingness it found. Cases missing on
#'   \emph{every} indicator are the exception: they carry no information about
#'   class membership, so they are deleted before estimation and
#'   reported by \code{print()} and in \code{$missing_data$n_empty_rows}. The explicit \code{"*_nan"}
#'   forms (e.g. \code{"binary_nan"}, \code{"continuous_nan"}) remain accepted as
#'   aliases that force the missing-data variant.
#'   Pass a named list to specify a mixed (nested) measurement model with
#'   different variable types; each block's missing-data handling is resolved
#'   from the columns it governs. Default is \code{"binary"}.
#' @param structural Character string specifying the structural model type.
#'   One of \code{"covariate"}, \code{"distal_regression"},
#'   \code{"distal_pooled"}, \code{"distal_continuous"},
#'   \code{"distal_continuous_regression"}. Requires \code{Y}. Default is
#'   \code{NULL} (measurement model only).
#' @param n_steps Integer. Estimation approach: \code{1} for simultaneous
#'   1-step, \code{2} for the two-step estimator of Bakk and Kuha (2018;
#'   measurement model fixed at its step-1 estimate, structural model
#'   maximised on the full likelihood), or \code{3} for bias-corrected 3-step.
#'   Default is \code{1}.
#' @param correction Character. Bias correction for 3-step estimation.
#'   One of \code{"none"}, \code{"BCH"}, or \code{"ML"}. Ignored when
#'   \code{n_steps} is not \code{3}. Default is \code{"none"}.
#' @param assignment Character. How step-one class membership is carried into
#'   the step-three correction. \code{"proportional"} (default) uses the full
#'   posterior class probabilities; \code{"modal"} hardens each case to its
#'   most likely class first. Ignored when \code{n_steps} is not \code{3}.
#' @param n_init Positive integer. Number of random restarts. The solution
#'   with the highest log-likelihood is retained. Default is \code{20}.
#' @param max_iter Positive integer. Maximum EM iterations per restart.
#'   Default is \code{1000}.
#' @param random_state Optional integer seed for reproducibility. Default is
#'   \code{NULL}.
#' @param order_by_size Logical. If \code{TRUE} (default), classes are sorted
#'   from largest to smallest after fitting.
#' @param weights Optional numeric vector of length \code{nrow(X)} for survey
#'   or case weights. Default is \code{NULL} (equal weights of 1).
#' @param weight_type Either \code{"sampling"} (default; weights are rescaled to
#'   sum to the number of cases) or \code{"frequency"} (weights are counts of
#'   identical cases and set the effective sample size).
#' @param strata Optional vector of stratum identifiers for complex survey designs.
#' @param cluster Optional vector of cluster identifiers for complex survey designs.
#' @param bayes_constants Optional named list of prior strengths
#'   (\code{latent}, \code{categorical}, \code{poisson}, \code{variances}), each
#'   defaulting to \code{1}. See \code{\link{fit_mixture}}.
#' @param refine Logical. If \code{TRUE} (default), runs an L-BFGS pass after EM
#'   convergence to finish climbing the penalized maximum likelihood.
#'
#'   \strong{The pass does not cover every model, and where it does not it is
#'   skipped rather than refused.} It is written for binary and continuous
#'   indicators with class-varying variances, in flat and repeated-measures
#'   models. It is skipped for polytomous and count indicators, for
#'   mixed-measurement models, for \code{fit_lcga()} and \code{fit_gmm()}, for
#'   continuous indicators at \code{variances_equal = TRUE}, for any model
#'   carrying covariates or \code{group_effects}, and for block models holding
#'   parameters invariant across blocks. Such a fit is not left part-way up:
#'   EM is given a tighter stopping rule instead and is the whole estimator for
#'   it. See \code{\link{fit_mixture}} for what that costs, which is measured
#'   and small.
#' @param warm_start Optional function of \code{(model_state, X, Y)} returning a
#'   starting model state for EM, or \code{NULL} to skip that start. Used by the
#'   group-varying measurement search to seed each fit from the pooled solution.
#'   \code{NULL} (default) uses only the usual random initializations.
#' @param dif Optional direct covariate effects on binary items, as built by
#'   \code{fit_mixture()} from \code{predictors_items}: a list of \code{Z}
#'   (the covariates), \code{free} (items by covariates, which slopes exist) and
#'   \code{by_class} (which items' slopes differ by class). One-step fits only.
#' @param se Character. How standard errors for a covariate (class-prediction)
#'   structural model are computed when \code{n_steps} is \code{3}.
#'   \code{"corrected"} (default) is the first-order corrected estimator of
#'   Bakk et al. (2014): the step-3 sandwich plus the variance
#'   propagated from step 1; on a measurement model that term cannot be
#'   computed for, the sandwich alone is reported with a warning.
#'   \code{"robust"} keeps only the sandwich.
#'   \code{"hessian"} inverts the
#'   step-3 observed information alone. See \code{\link{covariate_se}} for the
#'   differences and when they matter. Ignored for other structural models and
#'   for \code{n_steps = 1} and \code{2}.
#' @param n_cores Positive integer. Number of processes to spread the random
#'   starts over. Default \code{1} (sequential), or the value of
#'   \code{options(mixtureEM.n_cores = )} where that has been set; an argument
#'   given here overrides the option.
#' @param missing_predictors What to do with a case missing a covariate:
#'   \code{"listwise"} (the default), \code{"mean"} or \code{"fiml"}, as in
#'   \code{\link{fit_mixture}}.
#' @param constraints Optional data frame of fixed values and equalities on the
#'   item parameters, as in \code{\link{fit_mixture}}.
#' @param prior_centre Internal: the data and weights the measurement prior is
#'   centred on, and the share of its strength this fit carries, when it is one
#'   group's warm-start fit for a multiple-group model.
#' @param ... Additional arguments passed to the measurement or structural
#'   model constructors (e.g., \code{max_val} for multinoulli models).
#'
#' @return An object of class `mixture_model`, a list with:
#'   * `n_components` Number of latent classes.
#'   * `weights` Numeric vector of estimated class proportions.
#'   * `mm` Fitted measurement model state object.
#'   * `sm` Fitted structural model state object, or `NULL`.
#'   * `metrics` Named list: `ll` (log-likelihood), `aic`, `bic`, `sabic`,
#'     `n_params`, and `entropy` (relative entropy, 0-1 scale).
#'   * `log_resp` Matrix of log posterior class probabilities (n x K).
#'     Use `exp(fit$log_resp)` to obtain posterior probabilities.
#'   * `converged` Logical. Whether the EM algorithm converged.
#'   * `n_iter` Integer. Number of EM iterations run.
#'   * `step1_metrics` Named list of Step-1 fit indices (only when
#'     `n_steps = 3`).
#'
#' @examples
#' # Binary LCA with 3 classes and 5 random restarts
#' set.seed(1)
#' X <- matrix(rbinom(500, 1, 0.5), nrow = 100)
#' fit <- fit_mixture(X, n_components = 3, measurement = "binary", n_init = 5)
#' print(fit)
#' summary(fit)
#' measurement_summary(fit)
#'
#' # Continuous LPA (2 classes)
#' X_cont <- matrix(rnorm(300), nrow = 100)
#' fit_lpa <- fit_mixture(X_cont, n_components = 2, measurement = "continuous")
#'
#' # 3-step LCA with a covariate and ML correction
#' Z <- matrix(rnorm(100), nrow = 100)
#' fit_cov <- fit_mixture(X, Y = Z, n_components = 2, measurement = "binary",
#'                        structural = "covariate",
#'                        n_steps = 3, correction = "ML", n_init = 5)
#' summary(fit_cov)
#'
#' @export
#' @importFrom stats coef complete.cases cov dnorm dpois optim pchisq plogis pnorm predict qlogis qnorm rbinom rnorm rpois runif sd var
#' @importFrom utils setTxtProgressBar txtProgressBar
fit_mixture_internal <- function(X, Y = NULL, n_components = 2,
                                 measurement = "binary", structural = NULL,
                                 n_steps = 1, correction = "none",
                                 assignment = c("proportional", "modal"),
                                 n_init = 20,
                                 max_iter = 1000, random_state = NULL,
                                 order_by_size = TRUE, weights = NULL,
                                 weight_type = c("sampling", "frequency"),
                                 strata = NULL, cluster = NULL,
                                 refine = TRUE,
                                 bayes_constants = NULL,
                                 warm_start = NULL,
                                 dif = NULL,
                                 se = c("corrected", "robust", "hessian"),
                                 n_cores = .default_n_cores(),
                                 missing_predictors = c("listwise", "mean", "fiml"),
                                 constraints = NULL,
                                 prior_centre = NULL,
                                 step1_group = NULL,
                                 ...) {

  missing_predictors <- match.arg(missing_predictors)
  weight_type <- match.arg(weight_type)
  se          <- match.arg(se)
  assignment  <- match.arg(assignment)
  bayes_constants <- .resolve_bayes_constants(bayes_constants)

  if (is.data.frame(X)) X <- as.matrix(X)
  # Convert Y through prepare_covariates() so that:
  #   - numeric columns are passed through unchanged
  #   - factor / character columns are dummy-coded (first level = reference)
  #   - column names are always preserved for display in summary()
  if (!is.null(Y)) Y <- prepare_covariates(Y)

  # --- Cases with no observed indicator data ----------------------------------
  # Dropped before anything else is computed, so that the sample size, the
  # missingness summary, the entropy, and the modal class counts all describe
  # the cases actually analysed. See .empty_rows() for why these cases distort
  # those quantities while contributing nothing to the likelihood.
  # Both spellings of a distal engine: the user-facing descriptor
  # ("categorical_outcome_adjusted", ...) and the legacy class name
  # ("distal_pooled", ...); build_emission.R maps the one onto the other.
  distal_engine <- is.character(structural) && length(structural) == 1L &&
    grepl("^distal|_outcome", structural)
  empty_rows <- .empty_rows(
    X, if (distal_engine) .distal_retained(Y, n_steps, nrow(X)))
  n_input_rows <- nrow(X)

  if (length(empty_rows) > 0L) {
    if (length(empty_rows) == n_input_rows)
      stop("Every case is missing on all indicators, so there are no data to ",
           "fit. This usually means the indicator columns were not read ",
           "correctly.", call. = FALSE)

    # Row-aligned arguments are length-checked against the input before any
    # subsetting: a mis-specified vector must still produce its own clear error
    # rather than being silently truncated to the retained rows.
    if (!is.null(weights) && length(weights) != n_input_rows)
      stop(sprintf("`weights` must have one entry per case (expected %d, got %d).",
                   n_input_rows, length(weights)), call. = FALSE)
    if (!is.null(strata) && length(strata) != n_input_rows)
      stop("Length of strata must match rows of X.", call. = FALSE)
    if (!is.null(cluster) && length(cluster) != n_input_rows)
      stop("Length of cluster must match rows of X.", call. = FALSE)

    keep <- setdiff(seq_len(n_input_rows), empty_rows)
    X    <- X[keep, , drop = FALSE]
    # The predictors' term attributes (prepare_covariates()) survive the
    # subset: FIML reads which dummies form one factor from them.
    if (!is.null(Y))       Y       <- .keep_covariate_attrs(Y[keep, , drop = FALSE], Y)
    if (!is.null(dif))     dif$Z   <- dif$Z[keep, , drop = FALSE]
    if (!is.null(weights)) weights <- weights[keep]
    if (!is.null(strata))  strata  <- strata[keep]
    if (!is.null(cluster)) cluster <- cluster[keep]

    warning(sprintf(
      paste0("%d case%s had no observed value on any indicator and %s removed ",
             "before estimation (n = %d analysed). Rows: %s."),
      length(empty_rows), if (length(empty_rows) == 1L) "" else "s",
      if (length(empty_rows) == 1L) "was" else "were", length(keep),
      .abbreviate_indices(empty_rows)), call. = FALSE)
  }

  # --- Cases missing a class predictor or an outcome covariate ----------------
  # Under listwise deletion a one-step model drops the whole case, even one
  # kept above for its observed distal outcome; a stepwise one keeps it in
  # step 1 and leaves it out of the structural model only (`struct_keep`,
  # read by the step-2 and step-3 estimators). A missing distal outcome is
  # not a missing covariate: its likelihood masks it.
  # A nested structural model (a class regression beside an outcome) is
  # a class regression too, and its covariate columns are walked block by
  # block (.structural_covariate_cols()).
  nested_sm   <- is.list(structural)
  class_reg   <- !is.null(structural) && if (nested_sm)
    any(vapply(structural, function(b)
      isTRUE(b$model %in% c("covariate", "predict_class")), logical(1)))
  else structural %in% c("covariate", "predict_class")
  cov_cols    <- if (is.character(structural) || nested_sm)
    .structural_covariate_cols(structural, Y)
  struct_keep <- if (!is.null(cov_cols))
    do.call(.predictor_keep, c(
      list(Y, missing_predictors, whole_case = n_steps == 1, cols = cov_cols),
      .structural_keep_words(structural)))
  listwise_cov <- !is.null(struct_keep)
  # `missing_predictors = "fiml"` (R/fiml_predictors.R) keeps every case. It
  # covers a lone class regression; with a predictor actually missing, the
  # one-step model starts from the mean-fill fit and is then maximised on the
  # integrated likelihood (.fiml_onestep()), and a stepwise one integrates in
  # its structural step (.fiml_active()).
  fiml_y <- identical(missing_predictors, "fiml") && length(cov_cols) > 0L &&
    anyNA(Y[, cov_cols, drop = FALSE])
  if (fiml_y) {
    # Beside an outcome only the class regression's columns are integrated
    # over: an outcome covariate must be complete (its likelihood conditions
    # on it), and the outcome's own gaps are masked by its likelihood.
    Yf <- Y
    if (nested_sm) {
      nco <- vapply(structural, function(b) as.integer(b$n_columns), 1L)
      jcd <- which(vapply(structural, function(b)
        isTRUE(b$model %in% c("covariate", "predict_class")), logical(1)))
      pc  <- (cumsum(nco)[jcd] - nco[jcd] + 1L):cumsum(nco)[jcd]
      Yf  <- Y[, pc, drop = FALSE]
      attr(Yf, "covariate_terms")  <- .covariate_terms(Y)[pc]
      attr(Yf, "covariate_levels") <- attr(Y, "covariate_levels")
      oc <- setdiff(cov_cols, pc)
      if (length(oc) && anyNA(Y[, oc, drop = FALSE]))
        stop("`missing_predictors = \"fiml\"` integrates over the class ",
             "predictors only; an outcome covariate with missing values needs ",
             "\"listwise\" or \"mean\".", call. = FALSE)
    }
    if (!class_reg)
      stop("`missing_predictors = \"fiml\"` covers the class-membership ",
           "regression (`predictors`) only so far. Use \"listwise\" or ",
           "\"mean\" for an outcome's covariates.", call. = FALSE)
    if (!is.null(dif))
      stop("`missing_predictors = \"fiml\"` is not available with ",
           "`predictors_items` yet. Use \"listwise\".", call. = FALSE)
    .fiml_check_predictors(Yf, correction, as.integer(n_steps),
                           list(...)$covariate_target %||%
                             (if (nested_sm) structural$predictor$covariate_target))
  }
  n_fiml_1 <- if (fiml_y && n_steps == 1)
    sum(!stats::complete.cases(Y[, cov_cols, drop = FALSE])) else 0L
  # For the printed Observations line (R/case_counts.R): a one-step model's
  # sample is the cases left after its listwise deletion, and a predictor
  # completed under the mean rule is counted, never silent.
  n_listwise_1 <- if (!is.null(struct_keep) && n_steps == 1) sum(!struct_keep) else 0L
  n_filled_1   <- if (n_steps == 1 && identical(missing_predictors, "mean") &&
                      length(cov_cols))
    sum(!stats::complete.cases(Y[, cov_cols, drop = FALSE])) else 0L
  if (!is.null(struct_keep) && n_steps == 1) {
    if (!is.null(weights) && length(weights) != nrow(X))
      stop(sprintf("`weights` must have one entry per case (expected %d, got %d).",
                   nrow(X), length(weights)), call. = FALSE)
    X <- X[struct_keep, , drop = FALSE]
    Y <- Y[struct_keep, , drop = FALSE]
    if (!is.null(dif))     dif$Z   <- dif$Z[struct_keep, , drop = FALSE]
    if (!is.null(weights)) weights <- weights[struct_keep]
    if (!is.null(strata))  strata  <- strata[struct_keep]
    if (!is.null(cluster)) cluster <- cluster[struct_keep]
    struct_keep <- NULL
  }

  n_samples <- nrow(X)

  # --- Input Validation ---

  # n_components must be a positive integer. Values of 0 or below would either
  # produce degenerate output silently or crash with uninformative messages.
  if (!is.numeric(n_components) || length(n_components) != 1 ||
      !is.finite(n_components) || n_components < 1L)
    stop(sprintf(
      "n_components must be a positive integer (>= 1). Got: %s",
      n_components
    ))

  # n_steps must be 1, 2, or 3
  if (!n_steps %in% c(1L, 2L, 3L))
    stop(sprintf("n_steps must be 1, 2, or 3. Got: %d", n_steps))

  # correction must be one of the three supported values.
  valid_corrections <- c("none", "ML", "BCH")
  if (!correction %in% valid_corrections)
    stop(sprintf(
      "correction '%s' not recognized. Choose from: %s",
      correction, paste(valid_corrections, collapse = ", ")
    ))

  # Missing values in the indicator matrix are handled automatically. The
  # measurement descriptor is resolved against the data so complete columns keep
  # the fast complete-data estimator while columns containing NA switch to the
  # FIML variant that masks missing cells (MAR assumption). The user-facing
  # specification (e.g. "binary") therefore covers both complete and incomplete
  # data; explicit "*_nan" strings remain accepted as aliases.
  measurement_engine <- .resolve_emission_descriptor(measurement, X)

  # Summarise missingness so it can be reported in the fitted object's print and
  # measurement summaries, and so the estimator used is explicit downstream.
  item_missing <- colSums(is.na(X))

  # Structural-side missingness (covariates / distal outcomes in Y). Covariates
  # are listwise deleted (above) or, under `missing_predictors = "mean"`,
  # completed under the class-invariant Gaussian marginal
  # (endogenous-constrained-x; Sterba, 2014); a missing distal outcome is
  # handled by FIML inside the structural likelihood.
  y_any_missing <- !is.null(Y) && anyNA(Y)
  y_n_missing   <- if (!is.null(Y)) sum(is.na(Y)) else 0L
  # Cases a one-step model keeps with no outcome value: the outcome's term
  # is masked for them (FIML), and print() reports how many there are.
  n_out_missing <- if (n_steps == 1 && !is.null(Y) && !is.null(structural))
    sum(.rows_missing_outcome(structural, Y)) else 0L
  y_out_missing <- nested_sm && n_out_missing > 0L
  cov_na <- length(cov_cols) > 0L && anyNA(Y[, cov_cols, drop = FALSE])
  struct_handled <- if (nested_sm) {
    h <- c(if (listwise_cov) "listwise deletion on predictors" else if (
             length(cov_cols) && anyNA(Y[, cov_cols, drop = FALSE]))
             "endogenous-constrained-x predictors (Sterba, 2014)",
           if (y_out_missing) "FIML outcome")
    if (length(h)) paste(h, collapse = "; ") else NA_character_
  } else if (listwise_cov && !class_reg) {
    if (y_any_missing) "listwise deletion on covariates; FIML outcome"
    else "listwise deletion on covariates"
  } else if (listwise_cov) {
    "listwise deletion from the class regression"
  } else if (y_any_missing) {
    if (class_reg && identical(missing_predictors, "fiml"))
      "FIML over the missing predictors"
    else if (class_reg)
      "endogenous-constrained-x (Sterba, 2014)"
    else {
      # Only the parts that actually have gaps: an outcome alone, without
      # covariates or with complete ones, is not a covariate rule's business.
      out_na <- anyNA(Y[, setdiff(seq_len(ncol(Y)), cov_cols), drop = FALSE])
      h <- c(if (cov_na) "endogenous-constrained-x covariates",
             if (out_na) "FIML outcome")
      if (length(h)) paste(h, collapse = "; ") else NA_character_
    }
  } else NA_character_

  missing_data <- list(
    any_missing      = anyNA(X) || y_any_missing,
    n_missing        = sum(is.na(X)),
    n_cells          = length(X),
    prop_missing     = if (length(X) > 0) mean(is.na(X)) else 0,
    per_item         = item_missing,
    n_items_affected = sum(item_missing > 0),
    handled_by       = if (anyNA(X)) "FIML (MAR assumption)" else NA_character_,
    y_any_missing    = y_any_missing,
    y_n_missing      = y_n_missing,
    n_outcome_missing = n_out_missing,
    structural_handled_by = struct_handled,
    # Cases removed for having no observed indicator at all. Kept separate from
    # the FIML summary above, which describes only the analysed cases.
    n_empty_rows     = length(empty_rows),
    empty_rows       = empty_rows,
    n_input_rows     = n_input_rows,
    # Cases (not cells) kept with a missing value and handled in the
    # likelihood: an indicator, or a one-step model's outcome. Counted for the
    # printed Observations line (R/case_counts.R).
    n_incomplete     = sum(!stats::complete.cases(X) |
      (if (n_steps == 1 && !is.null(Y))
         .rows_missing_outcome(structural, Y) else FALSE) |
      (if (n_fiml_1 > 0L)
         !stats::complete.cases(Y[, cov_cols, drop = FALSE]) else FALSE)),
    n_listwise       = n_listwise_1,
    n_mean_filled    = n_filled_1
  )

  # Validate binary data when a Bernoulli family is requested.
  if (is.character(measurement) &&
      measurement %in% c("binary", "bernoulli", "binary_nan", "bernoulli_nan")) {
    # Two-valued indicators of any coding are converted on the way in (see
    # .recode_binary()), so anything reaching here has three or more distinct
    # values and is not dichotomous at all. The right move is a different
    # measurement model, which the message now says.
    valid_vals <- X[!is.na(X)]
    if (length(valid_vals) > 0 && !all(valid_vals %in% c(0, 1)))
      stop(sprintf(
        paste0("measurement = '%s' needs indicators with two values, and at ",
               "least one has more. Two-valued items are converted to 0/1 ",
               "automatically whatever their coding, so this is not a coding ",
               "problem: use measurement = \"categorical\" for ordered or ",
               "nominal items with three or more categories, or \"continuous\" ",
               "for a scale. Values found beyond {0, 1}: %s"),
        measurement,
        # head() rather than [1:5]: the old form indexed by the *count* of
        # offending cells, not the number of distinct offending values, so a
        # column with two bad values repeated many times printed "2, 3, NA, NA".
        paste(utils::head(sort(unique(valid_vals[!valid_vals %in% c(0, 1)])), 5L),
              collapse = ", ")
      ))
  }

  # Validate count data when a Poisson family is requested. Negative or
  # fractional values give dpois() a probability of zero for every class, so the
  # fit would fail with a log-likelihood of -Inf rather than a usable message.
  if (is.character(measurement) &&
      measurement %in% c("count", "poisson", "count_nan", "poisson_nan",
                         "zip", "zip_nan", "negbin", "negbin_nan")) {
    valid_vals <- X[!is.na(X)]
    bad <- valid_vals[valid_vals < 0 | abs(valid_vals - round(valid_vals)) > 1e-8]
    if (length(bad) > 0)
      stop(sprintf(
        paste0("measurement = '%s' requires non-negative integer counts. ",
               "Found values outside this set: %s"),
        measurement,
        paste(utils::head(sort(unique(bad)), 5), collapse = ", ")
      ), call. = FALSE)
  }

  # Weights that are whole numbers adding up to far more than the number of rows
  # are almost always frequency counts, and treating them as sampling weights
  # would report a sample size of 31 patterns where the study had 631 people.
  # Say so rather than silently producing a BIC on the wrong scale.
  if (weight_type == "sampling" && .looks_like_frequencies(weights, n_samples))
    message("These weights look like frequency counts (whole numbers summing ",
            "to ", format(sum(weights)), " across ", n_samples, " rows). ",
            "They are being treated as sampling weights; use ",
            "weight_type = \"frequency\" if each row stands for that many cases.")

  wt <- .resolve_weights(weights, n_samples, weight_type)
  weights <- wt$weights
  n_eff   <- wt$n_eff

  # Survey design variables, when supplied, must align with the rows of X.
  # A design is considered present if either strata or cluster is given; the
  # other defaults so that every observation forms its own PSU or single
  # stratum, which leaves the linearization variance well defined.
  if (!is.null(strata) && length(strata) != n_samples)
    stop("Length of strata must match rows of X.")
  if (!is.null(cluster) && length(cluster) != n_samples)
    stop("Length of cluster must match rows of X.")
  has_survey_design <- !is.null(strata) || !is.null(cluster)

  # Structural model requires Y. Without this guard the SM is built but never
  # fitted (m_step_core gates on !is.null(Y)), so parameters$beta stays NULL
  # and every downstream function (coef, confint, wald tests) crashes with a
  # cryptic error rather than pointing here.
  if (!is.null(structural) && is.null(Y))
    stop(paste(
      "A structural model was specified but Y is NULL.",
      "Provide a Y matrix containing the outcome/covariate data,",
      "or set structural = NULL for a measurement-only model."
    ))

  model_state <- list(
    n_components          = n_components,
    weights               = rep(1 / n_components, n_components),
    mm                    = build_emission(measurement_engine, n_components = n_components, ...),
    sm                    = if (!is.null(structural))
      build_emission(structural, n_components = n_components, ...)
    else NULL,
    n_steps               = n_steps,
    correction            = correction,
    # Which rule turned the step-1 posteriors into the assigned-class variable
    # the correction inverts. Kept on the fit so a saved object still says which
    # rule produced it.
    assignment            = assignment,
    sample_weights        = weights,
    weight_type           = weight_type,
    n_eff                 = n_eff,
    strata                = if (is.null(strata)) rep(1L, n_samples) else strata,
    cluster               = if (is.null(cluster)) seq_len(n_samples) else cluster,
    has_survey_design     = has_survey_design,
    # Retain the indicator matrix so plot() can scale continuous indicators
    # against their observed range (copy-on-write keeps this cheap).
    data                  = X,
    # Retain the structural model's own data (NULL wherever there is no
    # structural model) row-aligned with `data`, the same way and for the same
    # reason: `log_likelihood(sm, Y)` needs it to be re-evaluated after
    # fitting, which is what the joint step-one packing in R/step3_variance.R
    # (`.joint_pack()`/`.joint_ll_case()`) and R/vlmr.R do.
    Y                     = Y,
    # Store the original descriptor so bootstrap.R can re-fit replicates
    # using the same measurement specification. Missing-data resolution is
    # re-applied per replicate, so the stored value is the user's spec, not the
    # resolved "*_nan" form.
    measurement_descriptor = measurement,
    # Record where and how missing data were handled (NA-free fits store a
    # summary with any_missing = FALSE).
    missing_data           = missing_data,
    # Prior strengths (see R/bayes_constants.R). Stored on the fit so that
    # print()/summary() can report a non-default choice and bootstrap replicates
    # inherit it.
    bayes_constants        = bayes_constants
  )
  class(model_state) <- "mixture_model"
  # Read by the stepwise structural steps (.fiml_active()).
  if (fiml_y) model_state$missing_predictors <- "fiml"

  # Push the constants down onto the emissions, recursively, so that every
  # M-step and refine_lbfgs() read one object rather than each holding its own
  # copy of a default.
  # Direct covariate effects on the items swap the plain binary emission for
  # its DIF form (R/categorical_dif.R) before the priors are attached to it.
  if (!is.null(dif)) {
    if (n_steps != 1L)
      stop("`predictors_items` needs `n_steps = 1`: the direct effects belong ",
           "to the measurement model, which a stepwise fit estimates without ",
           "the covariates.", call. = FALSE)
    model_state$mm <- .dif_emission(model_state$mm, dif)
  }
  model_state$mm <- .attach_bayes_constants(model_state$mm, bayes_constants)
  model_state$sm <- .attach_bayes_constants(model_state$sm, bayes_constants)
  # Fixed values and equalities on the item parameters (R/constraints.R).
  model_state$mm <- .constraints_attach(model_state$mm, constraints, X,
                                        n_components)
  # A per-group warm-start fit takes the configural model's prior
  # (R/group_blocks.R).
  if (!is.null(prior_centre))
    model_state$mm <- .group_prior_centre(model_state$mm, prior_centre)

  # Mirror the survey design onto the structural sub-model (see
  # .mirror_design_onto_sm in R/stepwise.R).
  model_state <- .mirror_design_onto_sm(model_state)

  # A one-step FIML fit searches on the predictors completed once
  # (complete_covariates(), which reads no parameter): the mean-fill fit that
  # only starts it, without completing them again at every iteration.
  Y_one <- if (n_fiml_1 > 0L)
    .keep_covariate_attrs(complete_covariates(Y), Y) else Y
  ms_pre <- model_state
  coll <- .collapse_patterns(model_state, X, if (n_steps == 1) Y_one else NULL)
  X_em <- if (is.null(coll)) X else coll$X
  # A one-step fit with a class-membership regression now collapses too, and
  # its covariates have to travel to the same pattern table the responses did.
  # `coll$Y` is NULL on every other path, so this is `Y` unchanged there.
  Y_em <- if (is.null(coll) || is.null(coll$Y)) Y_one else coll$Y
  if (!is.null(coll)) model_state$sample_weights <- coll$w
  if (!is.null(coll$dif)) model_state$mm$dif <- coll$dif
  # The growth models' starts fit the pooled trajectory to the cases
  # (init_params.binary_growth(), init_params.lcga()), and a count model's
  # scale its item means (init_params.poisson()), which on the pattern table
  # means each pattern counted as often as it occurs.
  if (!is.null(coll) && inherits(model_state$mm, c("binary_growth", "lcga",
                                                    "poisson", "poisson_nan")))
    model_state$mm$row_counts <- coll$count

  # A multiple-group measurement model with a class regression in one step
  # (on the group, `predictors`, or both; alone or beside an outcome): each
  # EM iteration refits the regression by Newton's method on every case, and
  # a start needs a hundred or more of them: with every start run to
  # convergence a 20-start fit took 80-90 s at n = 30,000, against 7 s for
  # the same groups without the class regression. It takes the two-stage
  # search the slow emissions use (20 first-pass iterations beside an outcome):
  # every start for a short first pass, the best fifth (at least four) on to
  # convergence, the warm start always among them. A group-only fit's class
  # sizes are not a regression (`group_prevalence`) and keep the plain search.
  # Without an outcome the first pass is 30 iterations: there only the items
  # tell the classes apart, and on a set with missing items the starts bound
  # for the maximum climb slowly. After 20 iterations the five leading starts
  # were all bound for lower peaks while eight of the other fifteen reached the
  # maximum; after 30 a start that reached it ranked third or better on every
  # set and seed tried.
  if (n_steps == 1 && inherits(model_state$mm, "group_blocks") &&
      isTRUE(class_reg) && is.null(model_state$mm$em_stage1))
  {
    model_state$mm$em_stage1 <- list(iter = if (nested_sm) 20L else 30L,
                                     frac = 0.2, min_keep = 4L)
    # Inside the search the class regression takes one Newton step per EM
    # iteration (a generalised EM, as the latent transition regressions do);
    # the finish takes the end point to the exact maximum, and the flag is
    # cleared on the fit returned.
    model_state$sm <- .set_class_reg_gem(model_state$sm, TRUE)
  }

  if (n_steps == 1) {
    if (n_fiml_1 > 0L) model_state$keep_end_states <- TRUE
    model_state <- fit_em(model_state, X_em, Y_em, n_init, max_iter, random_state,
                          refine = refine, warm_start = warm_start,
                          n_cores = n_cores)
    model_state$sm <- .set_class_reg_gem(model_state$sm, FALSE)
    # The restarts' end points kept for the FIML starts too: any of them may
    # become the fit returned.
    if (length(model_state$end_states))
      model_state$end_states <- lapply(model_state$end_states, function(e) {
        e$sm <- .set_class_reg_gem(e$sm, FALSE); e })
    model_state <- .expand_patterns(model_state, coll, X, Y_one)
    # The one-step variances below difference the scores column by column,
    # and on a large sample hand the columns to the search's workers
    # (.reported_vcov_core(), R/gmm_se.R). Cleared once they are attached.
    model_state[["rv_n_cores"]] <- n_cores
    if (n_fiml_1 > 0L) {
      starts <- .fiml_onestep_starts(model_state, ms_pre, X, Y, cov_cols,
                                     n_init, max_iter, random_state, refine,
                                     n_cores)
      model_state$end_states <- model_state$keep_end_states <- NULL
      model_state <- .fiml_onestep(model_state, X, Y, se, starts)
    } else {
      model_state <- .attach_onestep_covariate_vcov(model_state, X, Y, se)
    }
    model_state <- .attach_onestep_distal_vcov(model_state, X, Y, se)

  } else if (!is.null(step1_group)) {
    # A multiple-group fit whose group predicts the classes: step 1 regresses
    # the classes on the group, step 3 corrects with a table per group
    # (R/group_step3.R).
    model_state <- .group_classreg_step1(ms_pre, X, Y, step1_group, n_init,
                                         max_iter, random_state, refine,
                                         warm_start, n_cores)
    model_state$struct_keep <- struct_keep
    model_state <- .apply_structural_steps(model_state, X, Y, n_steps,
                                           correction, max_iter, se,
                                           assignment = assignment,
                                           refine = refine)
  } else {
    model_state <- fit_em(model_state, X_em, NULL, n_init, max_iter, random_state,
                          refine = refine, warm_start = warm_start,
                          n_cores = n_cores)
    model_state <- .expand_patterns(model_state, coll, X, NULL)

    # Step 1 metrics (measurement model only)
    if (n_steps %in% c(2L, 3L))
      model_state$step1_metrics <- .step1_metrics(model_state)
    model_state$struct_keep <- struct_keep

    model_state <- .apply_structural_steps(model_state, X, Y, n_steps,
                                           correction, max_iter, se,
                                           assignment = assignment,
                                           refine = refine)
  }

  # Class sorting, display names, and combined-model metrics (see
  # .finalize_model_state in R/stepwise.R).
  model_state <- .finalize_model_state(model_state, X, Y, order_by_size)
  # A class regression beside an outcome, in one step: the whole model's
  # variance, taken in the sorted class order it is reported in.
  if (n_steps == 1 && inherits(model_state$sm, "nested"))
    model_state <- .attach_onestep_nested_vcov(model_state, X, Y, se)
  model_state[["rv_n_cores"]] <- NULL
  if (n_steps %in% c(2L, 3L) && !is.null(Y))
    model_state <- .attach_step3_counts(model_state, structural, Y,
                                        missing_predictors)

  # The pattern table the search ran on, kept for fit_mixture()'s
  # identification check (R/identification.R), which drops it again.
  if (!is.null(coll))
    model_state[["pattern_table"]] <- list(X = coll$X, count = coll$count)

  # Collapsed-variance check, after sorting so the class numbers it reports are
  # the ones the user will see. See R/gaussian_boundary.R.
  model_state <- .check_gaussian_degeneracy(model_state, X)
  model_state <- .check_dif_boundary(model_state)

  return(model_state)
}

# ==============================================================================
# User-facing front-end for fit_mixture()
# ==============================================================================

# Measurement families whose complete-data descriptor has a missing-data (FIML)
# counterpart, mapping each base descriptor to the variant that masks NA during
# estimation. Descriptors absent from this table (e.g. structural families) have
# no missing-data variant and pass through resolution unchanged.
.nan_variant <- c(
  bernoulli     = "bernoulli_nan",
  binary        = "binary_nan",
  multinoulli   = "multinoulli_nan",
  categorical   = "categorical_nan",
  ordinal       = "ordinal_nan",
  gaussian_diag = "gaussian_diag_nan",
  continuous    = "continuous_nan",
  gaussian_unit = "gaussian_unit_nan",
  gaussian      = "gaussian_nan",
  poisson       = "poisson_nan",
  count         = "count_nan",
  zip           = "zip_nan",
  negbin        = "negbin_nan"
)

# Resolve a measurement descriptor against its data so the estimator matches the
# data: complete columns keep the fast complete-data form, columns containing NA
# switch to the FIML variant that masks missing cells. Descriptors that already
# name a missing-data variant, or that have no variant, are returned unchanged.
#
# For a nested (mixed) measurement model each block is resolved against the
# columns it governs. Blocks are stored in order with consecutive column counts
# (.normalize_measurement() groups them this way), so a running offset maps each
# block to its columns.
.resolve_emission_descriptor <- function(descriptor, X) {
  nan_strings <- unname(.nan_variant)

  upgrade_one <- function(model, cols_have_na) {
    if (!cols_have_na) return(model)
    if (model %in% nan_strings) return(model)          # already a _nan variant
    variant <- .nan_variant[model]
    if (is.na(variant)) return(model)                  # no missing-data variant
    unname(variant)
  }

  if (is.character(descriptor) && length(descriptor) == 1L)
    return(upgrade_one(descriptor, anyNA(X)))

  if (is.list(descriptor)) {
    offset <- 0L
    for (name in names(descriptor)) {
      n_cols <- descriptor[[name]]$n_columns
      cols   <- seq.int(offset + 1L, offset + n_cols)
      descriptor[[name]]$model <-
        upgrade_one(descriptor[[name]]$model,
                    anyNA(X[, cols, drop = FALSE]))
      offset <- offset + n_cols
    }
    return(descriptor)
  }

  descriptor
}

# Translate a user measurement specification into the descriptor the fitting
# engine consumes, returning the (possibly re-grouped) indicator matrix.
#
# Accepts either a single type string (every indicator shares that type) or a
# named list/vector mapping a measurement type to the indicators it governs,
# for mixed-type models. Indicators may be referenced by column name or index:
#
#   measurement = "binary"
#   measurement = list(binary = c("q1", "q2"), continuous = c("score1"))
#   measurement = list(binary = 1:3, continuous = 4:5)
#
# The suggestion in the missing-argument error, and nowhere else. This is a hint
# for the message text; it must never be used to choose a model. That is the
# whole point of requiring the argument: the storage mode of a column does not
# determine its measurement model.
.measurement_hint <- function(X) {
  if (is.null(X)) return(NULL)
  M <- try(as.matrix(X), silent = TRUE)
  if (inherits(M, "try-error")) return(NULL)
  v <- suppressWarnings(as.numeric(M))
  v <- v[is.finite(v)]
  if (!length(v)) return(NULL)
  ncat <- apply(M, 2, function(z) length(unique(z[!is.na(z)])))
  if (all(ncat == 2L))                                            "binary"
  else if (all(v == round(v)) && all(v >= 0) && all(ncat <= 10L))  "categorical"
  else if (all(v == round(v)) && all(v >= 0))                      "count"
  else                                                             "continuous"
}

# Raised when `measurement` is not supplied. There is deliberately no default:
# a 1-5 column is a legitimate categorical, continuous or count indicator and
# the class solution differs across the three, so a default would settle a
# modelling question by inspecting storage mode, and would make a script's
# meaning depend on the data it happens to be run against.
.require_measurement <- function(X) {
  hint <- .measurement_hint(X)
  msg  <- paste0(
    "`measurement` must be specified. Valid types: \"binary\", ",
    "\"categorical\", \"continuous\", \"count\".")
  if (!is.null(hint)) {
    M    <- as.matrix(X)
    ncat <- apply(M, 2, function(z) length(unique(z[!is.na(z)])))
    why  <- switch(
      hint,
      binary      = "all take two values",
      categorical = sprintf("all take at most %d distinct whole-number values",
                            max(ncat)),
      count       = "all are non-negative whole numbers",
      continuous  = "are not all whole numbers")
    msg <- paste0(msg, sprintf(
      "\nYour %d indicator columns %s, so you probably want\n  measurement = \"%s\"",
      ncol(M), why, hint))
  }
  stop(paste0(msg,
              "\nFor mixed types:\n",
              "  measurement = list(binary = 1:5, continuous = 6:8)"),
       call. = FALSE)
}

# The same rule for the longitudinal fits, whose `measurement` describes one
# occasion's items. The hint reads wide input only: a long data frame holds
# the id and time columns beside the items.
.require_occasion_measurement <- function(fn, X, wide, choices) {
  hint <- if (wide) .measurement_hint(X)
  msg <- sprintf(paste0("`measurement` is required in %s(): the type of one ",
                        "occasion's items, %s, or a named list for a mixed ",
                        "block."), fn,
                 paste(paste0("\"", choices, "\""), collapse = ", "))
  if (!is.null(hint) && hint %in% choices)
    msg <- paste0(msg, sprintf("\nYour items look %s, so you probably want\n  measurement = \"%s\"",
                               hint, hint))
  stop(msg, call. = FALSE)
}

# Columns are grouped in the order given so the engine's block structure lines
# up; column names are preserved for display.
.normalize_measurement <- function(measurement, indicators) {
  # Level labels are read before data.matrix() destroys them: it maps a factor
  # or character column to 1-based integer codes, so by the next line there is no
  # way to tell the user which of their categories became the "1" whose
  # probability gets reported.
  labels <- .indicator_level_labels(indicators)
  # A factor declares its response space, unused levels included, and
  # data.matrix() keeps the level codes but not how many levels there were.
  declared <- if (is.data.frame(indicators))
    vapply(indicators, function(v) if (is.factor(v)) nlevels(v) else NA_integer_,
           integer(1), USE.NAMES = FALSE)
  else rep(NA_integer_, NCOL(indicators))

  indicators <- if (is.data.frame(indicators)) data.matrix(indicators)
  else as.matrix(indicators)

  if (is.character(measurement) && length(measurement) == 1L) {
    rec <- .recode_binary(measurement, indicators, seq_len(ncol(indicators)),
                          labels)
    cc <- if (measurement %in% .categorical_families)
      .pooled_block_cats(rec$indicators, seq_len(ncol(indicators)),
                         ncol(indicators), 1L, declared)
    return(list(descriptor = measurement, indicators = rec$indicators,
                recode = rec$map, cats = cc$cats, declared = declared,
                empty = cc, labels = labels))
  }

  if (!is.list(measurement))
    stop("`measurement` must be a single type string or a named list mapping ",
         "measurement types to indicator columns.", call. = FALSE)

  parts <- as.list(measurement)
  if (is.null(names(parts)) || any(names(parts) == ""))
    stop("For a mixed measurement model, `measurement` must be a named list ",
         "whose names are measurement types (e.g. \"binary\", \"continuous\").",
         call. = FALSE)

  col_names <- colnames(indicators)
  resolve_cols <- function(sel) {
    if (is.character(sel)) {
      if (is.null(col_names))
        stop("Indicator columns were referenced by name, but `indicators` has ",
             "no column names.", call. = FALSE)
      idx <- match(sel, col_names)
      if (anyNA(idx))
        stop("Unknown indicator column name(s): ",
             paste(sel[is.na(idx)], collapse = ", "), call. = FALSE)
      idx
    } else {
      idx <- as.integer(sel)
      if (anyNA(idx) || any(idx < 1L) || any(idx > ncol(indicators)))
        stop("Indicator column indices in `measurement` are out of range.",
             call. = FALSE)
      idx
    }
  }

  keys        <- make.unique(names(parts), sep = "_")
  ordered_idx <- integer(0)
  descriptor  <- list()
  recode      <- list()
  for (i in seq_along(parts)) {
    cols <- resolve_cols(parts[[i]])
    if (any(cols %in% ordered_idx))
      stop("An indicator column was assigned to more than one measurement type.",
           call. = FALSE)
    # Recoding is applied per block, so a mixed model's binary items are covered
    # too. The single-string branch above used to be the only path with any 0/1
    # handling at all, which left a 1/2-coded item in a list spec reaching the
    # Bernoulli likelihood and producing a silently wrong answer.
    rec <- .recode_binary(names(parts)[i], indicators, cols, labels)
    indicators <- rec$indicators
    recode     <- c(recode, rec$map)
    ordered_idx        <- c(ordered_idx, cols)
    descriptor[[keys[i]]] <- list(model = names(parts)[i], n_columns = length(cols))
  }

  unassigned <- setdiff(seq_len(ncol(indicators)), ordered_idx)
  if (length(unassigned) > 0)
    stop("Every indicator column must be assigned a measurement type. ",
         "Unassigned column(s): ", paste(unassigned, collapse = ", "),
         call. = FALSE)

  indicators <- indicators[, ordered_idx, drop = FALSE]
  declared   <- declared[ordered_idx]

  # Each categorical block carries its items' own category counts, which
  # build_emission() hands to the block's constructor. Item positions in
  # `empty` are positions in the regrouped matrix returned here.
  empty  <- NULL
  offset <- 0L
  for (key in names(descriptor)) {
    n_j <- descriptor[[key]]$n_columns
    if (descriptor[[key]]$model %in% .categorical_families) {
      items <- offset + seq_len(n_j)
      pc <- .pooled_block_cats(indicators, items, ncol(indicators), 1L,
                               declared[items])
      descriptor[[key]]$cats <- pc$cats
      empty <- list(pooled = rbind(empty$pooled, pc$pooled))
    }
    offset <- offset + n_j
  }

  list(descriptor = descriptor,
       indicators = indicators,
       recode     = recode,
       declared   = declared,
       empty      = empty,
       labels     = labels)
}

.categorical_families <- c("categorical", "multinoulli",
                           "categorical_nan", "multinoulli_nan")

# The per-item category counts a single-type categorical fit hands its
# emission, as extra engine arguments. Empty for every other measurement, for a
# mixed model (whose blocks carry their own), and when the caller has fixed
# `max_val` or `cats` explicitly, which then stands.
.categorical_engine_args <- function(mm, dots) {
  if (is.null(mm$cats) || any(c("max_val", "cats") %in% names(dots)))
    return(list())
  list(cats = mm$cats)
}

# The same, for a refit of a fitted single-type categorical model on resampled
# or simulated data: a replicate that happens to draw no case in an item's top
# category still has that category, so it is fitted over the original's
# response space and its parameters line up with the original's.
.refit_cat_args <- function(fitted_mm)
  c(if (inherits(fitted_mm, c("multinoulli", "multinoulli_nan")) &&
        !is.null(fitted_mm$cats)) list(cats = fitted_mm$cats),
    # A constrained model is refitted under the same table (R/constraints.R).
    if (!is.null(fitted_mm$constraints))
      list(constraints = fitted_mm$constraints$table),
    # A profile model with residual covariances is refitted with them, a
    # factor mixture with its factors, linked categorical items with their
    # pairs.
    .lpa_cov_refit_args(fitted_mm), .fmm_refit_args(fitted_mm),
    .ca_refit_args(fitted_mm))

# Level labels for every column of the user's indicators, so a recoded item can
# say which of the original categories is the one whose probability is reported.
# NULL for a numeric column, whose values speak for themselves.
.indicator_level_labels <- function(indicators) {
  if (!is.data.frame(indicators)) {
    if (is.character(indicators) || is.factor(indicators))
      indicators <- as.data.frame(indicators, stringsAsFactors = FALSE)
    else return(NULL)
  }
  lab <- lapply(indicators, function(v) {
    if (is.factor(v))    return(levels(v))
    if (is.character(v)) return(sort(unique(v[!is.na(v)])))
    if (is.logical(v))   return(c("FALSE", "TRUE"))
    NULL
  })
  names(lab) <- names(indicators)
  lab
}

.binary_families <- c("binary", "bernoulli", "binary_nan", "bernoulli_nan")

# Put binary indicators on the 0/1 scale the Bernoulli emission requires.
#
# The emission is arithmetic, not a lookup -- it computes x*log(p) +
# (1-x)*log(1-p) -- so it needs literal zeros and ones. Everything else an
# applied researcher plausibly has is accepted and converted here: a two-level
# factor or character (first level 0, second 1), a logical, and any numeric pair
# whatever its values, the lower becoming 0. Data already in {0, 1} is untouched
# and silent. Three or more distinct values are left alone for the validator
# downstream to reject, since the right advice there is to use "categorical",
# not to guess at a dichotomy.
#
# The mapping is returned as well as applied. Which level became the 1 decides
# what every reported probability means, and after data.matrix() there is no way
# for the user to recover it from the fit.
.recode_binary <- function(family, indicators, cols, labels = NULL) {
  if (!is.character(family) || length(family) != 1L ||
      !family %in% .binary_families)
    return(list(indicators = indicators, map = list()))

  nms <- colnames(indicators)
  map <- list()
  for (j in cols) {
    v   <- indicators[, j]
    obs <- v[!is.na(v)]
    if (!length(obs)) next
    vals <- sort(unique(obs))
    if (length(vals) != 2L || all(vals == c(0, 1))) next

    nm  <- nms[j] %||% paste0("column ", j)
    lev <- if (!is.null(labels)) labels[[nm]] else NULL
    # data.matrix() codes a factor's levels 1..M in order, so the two observed
    # codes index straight into the recorded labels.
    shown <- if (!is.null(lev) && all(vals %in% seq_along(lev))) lev[vals]
             else format(vals)

    indicators[, j] <- as.numeric(v == vals[2L])
    # `codes` are the two values as data.matrix() left them, which is what
    # predict() has to map a new case's answers onto.
    map[[nm]] <- list(item = nm, zero = shown[1L], one = shown[2L],
                      codes = vals)
  }

  if (length(map)) {
    pairs <- vapply(map, function(m) sprintf("%s (%s -> 0, %s -> 1)",
                                             m$item, m$zero, m$one), character(1))
    message("Recoded binary indicators to 0/1: ",
            paste(pairs, collapse = "; "),
            ". Reported probabilities are of the value shown as 1.")
  }
  list(indicators = indicators, map = map)
}

# Decide whether a distal outcome is continuous or categorical when the user
# leaves outcome_type = "auto". Factors, characters, and integer-valued numerics
# with few distinct values are treated as categorical.
.resolve_outcome_type <- function(outcome, outcome_type) {
  if (outcome_type != "auto") return(outcome_type)
  if (is.factor(outcome) || is.character(outcome)) return("categorical")
  v <- as.numeric(outcome)
  v <- v[!is.na(v)]
  if (length(v) == 0L) return("continuous")
  if (length(unique(v)) <= 10L && all(abs(v - round(v)) < 1e-8))
    return("categorical")
  "continuous"
}

# Pick a display label for the outcome column.
.outcome_label <- function(outcome) {
  if (!is.null(dim(outcome)) && !is.null(colnames(outcome)))
    return(colnames(outcome)[1])
  "outcome"
}

# Best-guess a variable name from the expression a user wrote, covering the
# common ways a single column is referenced: a bare symbol (age), extraction
# with `$` (data$age) or `[[` (data[["age"]]), and single-bracket indexing with
# a character column (data[, "age"]). Returns NULL when no name can be read off
# the expression (e.g. a positional index or a computed vector).
.derive_name <- function(expr) {
  if (is.symbol(expr)) return(as.character(expr))
  if (is.call(expr)) {
    op <- as.character(expr[[1]])
    if (op == "$")  return(as.character(expr[[3]]))
    if (op == "[[" && is.character(expr[[3]])) return(expr[[3]])
    if (op == "[") {
      args <- as.list(expr)
      for (i in seq_along(args)) {
        if (i <= 2L) next                 # skip `[` and the indexed object
        if (is.character(args[[i]])) return(args[[i]])
      }
    }
  }
  NULL
}

# Normalise a predictors / outcome_covariates argument so that prepare_covariates
# always receives something with proper column names. Matrices and data frames
# pass through unchanged (their names are kept); a single bare vector or factor
# is wrapped into a one-column data frame named from the user's expression, with
# `fallback` used only when no name can be inferred.
.as_named_covariates <- function(value, expr, fallback) {
  if (is.null(value) || !is.null(dim(value))) return(value)
  nm  <- .derive_name(expr)
  if (is.null(nm) || !nzchar(nm)) nm <- fallback
  out <- data.frame(value, check.names = FALSE, stringsAsFactors = FALSE)
  names(out) <- nm
  out
}

#' Fit a Latent Class or Latent Profile Mixture Model
#'
#' @description
#' Fits a finite mixture (latent class / latent profile) model. The latent
#' classes are defined by a set of measurement \code{indicators}; optionally, a
#' structural model relates the classes to external variables — either as
#' \code{predictors} of class membership, or as a distal \code{outcome} caused
#' by the classes.
#'
#' @details
#' \strong{The EM convergence rule is fixed and not user-adjustable.} Each
#' random start stops once the log-likelihood improves by less than
#' \code{1e-6} in absolute terms or a relative \code{1e-8}, whichever is
#' looser, and there is no argument that changes this. A looser rule was
#' tried and measured to cost real log-likelihood — on a validated 4-class
#' binary example, stopping early and then polishing with a numerical
#' optimizer recovered only a ninth of what a tighter EM rule found outright
#' — and, more importantly, it degrades the multi-start search itself: a
#' loose rule ranks candidate starts on log-likelihood values too coarse to
#' tell a good basin from a mediocre one, so \code{n_init} stops doing its
#' job. If a fit seems slow, raise \code{n_init} or trim \code{max_iter}
#' rather than looking for a tolerance argument; there is not one to find.
#'
#' @param indicators Matrix or data frame of measurement items that define the
#'   latent classes (rows are observations, columns are items).
#' @param n_classes Number of latent classes/profiles to estimate.
#' @param measurement What kind of variables the indicators are. Either one type
#'   string for all of them — \code{"binary"}, \code{"categorical"},
#'   \code{"continuous"}, \code{"gaussian"}, \code{"count"} — or, for a
#'   mixed-type model, a named list mapping each type to the columns it governs
#'   by name or index, e.g.
#'   \code{list(binary = c("q1","q2"), continuous = "score")}.
#'
#'   \strong{Required; there is no default.} The storage mode of a column does
#'   not determine its measurement model: a 1-5 column is a legitimate
#'   \code{"categorical"}, \code{"continuous"} or \code{"count"} indicator, and
#'   the class solution differs across the three. Inferring the type from the
#'   data would settle a modelling question by inspecting storage mode, and
#'   would make a script's meaning depend on the data it happens to be run
#'   against; a constant default is the same guess with the data-dependence
#'   removed. Omitting the argument is an error that lists the valid types and
#'   suggests one based on your columns — as a hint for you to confirm, not a
#'   choice the package makes.
#'
#'   \strong{Missing values need no special handling.} Any indicator containing
#'   \code{NA} is estimated by full-information maximum likelihood under the
#'   usual missing-at-random assumption, chosen automatically; cases missing on
#'   every indicator are dropped, with a warning saying how many, except in a
#'   one-step fit with an \code{outcome}, where a case that observes the
#'   outcome is part of the joint likelihood and is kept. There is
#'   nothing to switch on. (The \code{"*_nan"} spellings are still accepted, and
#'   force the same estimator, but they are a leftover and you do not need them.)
#'
#'   \strong{Binary items need not be coded 0/1.} A two-level factor or
#'   character, a logical, or any pair of numbers — 1/2 is the commonest — is
#'   converted for you, with a message saying which level became the 1, since
#'   that is what the reported probabilities refer to.
#'
#'   \code{"categorical"} expects integer codes running 1, 2, 3, ...; add 1 to a
#'   0-based item. \code{"count"} fits a Poisson model, one rate per item and
#'   class, and needs non-negative integers.
#'
#'   \strong{Items in one \code{"categorical"} block may have different numbers
#'   of categories.} Two-, three- and four-category items can share a block,
#'   and each item is charged for its own categories only: \eqn{K(C_j - 1)}
#'   parameters for an item with \eqn{C_j} categories. An item's categories
#'   are its highest observed code or, for a factor, its number of levels,
#'   whichever is larger, so an unused factor level stays part of the item.
#'   In a multiple-group or longitudinal model the count is taken over every
#'   group and occasion together. The set of possible answers belongs to the
#'   item, and every group and occasion shares it, so a category missing from
#'   one group is estimated at 0 there rather than removed. A category with no
#'   response at all, or none in one group or occasion where the item's
#'   probabilities are free to differ, gives a warning naming it.
#' @param predictors Optional covariates that predict latent class membership.
#'   Supplying this fits a class-membership regression (the "predict class"
#'   structural model). Together with an \code{outcome}, it needs
#'   \code{n_steps = 1}: the class regression and the outcome are then
#'   estimated with the classes in one model, and their standard errors are
#'   that whole model's (see \code{outcome}). Besides a
#'   matrix, data frame, or bare vector, \code{predictors} can be a one-sided
#'   formula (e.g. \code{~ grade * factor(year)}) evaluated against
#'   \code{data}; a factor's dummies and an interaction's several columns are
#'   then recognised as one term by \code{\link{analytical_wald_test}}'s
#'   omnibus test, which a hand-built \code{model.matrix()} cannot offer (see
#'   \code{group}, below, for why a hand-built matrix is sometimes needed
#'   anyway).
#' @param data Data frame that a formula \code{predictors} is evaluated
#'   against. Ignored unless \code{predictors} is a formula.
#' @param outcome Optional distal outcome caused by the latent classes.
#'   With \code{predictors} as well, only \code{n_steps = 1} fits both here:
#'   one model in which the predictors explain class membership and the
#'   classes explain the outcome, its standard errors the whole model's
#'   observed information (\code{se = "robust"} or a survey design: the
#'   sandwich). \code{target_class} works there too, and so does
#'   \code{missing_predictors = "fiml"} for the class predictors (an
#'   outcome covariate must be complete). Not yet available that way with
#'   \code{group} or \code{predictors_items}. For a stepwise estimate, which keeps the
#'   classes the measurement model alone defines, fit the measurement model
#'   and call \code{add_outcome(fit, outcome, predictors = )}.
#' @param outcome_covariates Optional covariates that adjust the distal
#'   \code{outcome}.
#' @param outcome_type One of \code{"auto"}, \code{"continuous"}, or
#'   \code{"categorical"}. With \code{"auto"} (default) the type is inferred
#'   from \code{outcome}.
#' @param slopes When \code{outcome_covariates} are supplied, whether their
#'   effect is \code{"pooled"} (default; one slope shared across classes),
#'   \code{"class_specific"} (a separate slope per class for every covariate),
#'   or a character vector of covariate names (or a one-sided formula naming
#'   them, e.g. \code{~ loc1 + loc2}) giving a separate slope per class to just
#'   those covariates while the rest stay pooled -- letting the class moderate
#'   some covariates while adjusting for others. The last form is
#'   continuous-outcome only. For a continuous outcome,
#'   \code{"class_specific"} is the same model as naming every covariate, and
#'   is fitted as one.
#' @param outcome_variances For a continuous \code{outcome}: \code{"equal"}
#'   (default; one variance, or residual variance when there are
#'   \code{outcome_covariates}, shared by the classes) or
#'   \code{"class_specific"} (one per class). As in [add_outcome()]'s
#'   \code{variances}.
#' @param group Optional observed grouping variable for a multiple-group
#'   model (Collins & Lanza, 2010, sec. 5.7-5.12), e.g. grade or gender.
#'   Unlike \code{predictors}, which only ever shifts class membership, a
#'   group can also be allowed to shift the item-response probabilities
#'   themselves; see \code{group_effects}.
#'
#'   \strong{A covariate whose effect on class membership differs by group}
#'   -- moderation, not just adjustment -- does not need \code{group} at all:
#'   build the interaction into \code{predictors} directly, e.g.
#'   \code{predictors = ~ grade * factor(year), data = df}. Leave
#'   \code{group} unset for this (or use
#'   \code{group_effects = "measurement"} if the item parameters should also
#'   be free by group): a \code{"prevalence"} or \code{"both"} group effect
#'   appends the group's own design to \code{predictors} internally, so the
#'   group columns would then appear twice. A covariate matrix built by hand
#'   instead (\code{model.matrix(~ grade * factor(year))[, -1]}) works the
#'   same way but carries none of the column-to-variable bookkeeping the
#'   formula spelling does, so functions like
#'   \code{\link{analytical_wald_test}} would need the individual interaction
#'   column names rather than a single variable name.
#' @param group_effects What you are allowing the groups to differ in. Pick by
#'   the question you are asking:
#'
#'   \describe{
#'     \item{\code{"prevalence"}}{Do the groups differ in \emph{how many} people
#'       fall in each class? The classes themselves mean the same thing in every
#'       group; only their sizes move. This is the model most applied analyses
#'       want.}
#'     \item{\code{"both"} (default)}{Does each group need its \emph{own} class
#'       solution? Both the class sizes and what the classes look like are free
#'       to differ — the configural model.}
#'     \item{\code{"none"}}{Ignore the grouping variable when estimating.}
#'   }
#'
#'   \strong{The usual workflow} is to fit \code{"prevalence"} and \code{"both"}
#'   and compare them with [`lr_test()`]. That is the test of measurement
#'   invariance (Collins & Lanza, 2010, sec. 5.8): it asks whether letting the
#'   classes mean different things in different groups buys a significantly
#'   better fit. If it does not — the common outcome, and the one you want — keep
#'   \code{"prevalence"} and report the group differences in class sizes, which
#'   are then comparable across groups because the classes are. Comparing
#'   \code{"none"} against \code{"prevalence"} tests whether the sizes differ at
#'   all (sec. 5.11). Pass \code{n_steps = 1} for both fits.
#'
#'   \strong{In steps.} Without \code{n_steps = 1}, a \code{"prevalence"} or
#'   \code{"both"} fit is a three-step one: step 1 is the measurement model
#'   with the classes regressed on the group, so each group's posteriors use
#'   that group's class sizes; step 3 regresses the classes on the group (and
#'   on any \code{predictors}) and corrects with one classification table per
#'   group, since the classification error differs by group whenever the
#'   measurement model does (Vermunt & Magidson, 2021). The ML and BCH
#'   corrections both use the tables per group. The two-step
#'   (\code{n_steps = 2}) needs no table: it holds the measurement model
#'   fixed and fits the class regression, the group included, on the full
#'   likelihood. \code{missing_predictors = "fiml"} is not available with
#'   such a fit yet.
#'   \code{\link{add_covariates}} on such a fit adds predictors beside the
#'   group, the same model as \code{fit_mixture(group = , predictors = )}.
#'   \code{\link{add_outcome}} on it relates a distal outcome to the classes
#'   with the group kept as a class predictor, in one joint step-3 model, so
#'   the class sizes stay those of each group. The same model can be fitted
#'   in one call with \code{outcome} and \code{n_steps = 1}: the group's
#'   dummies join the class regression after any \code{predictors}, and the
#'   items, the class regression and the outcome are estimated together.
#'   Without \code{n_steps = 1} a group fit with an \code{outcome} is refused
#'   and pointed to \code{add_outcome()}. Note that when every
#'   item is free in every group, which class of one group pairs with which
#'   class of another is set by the solution alone, and a distal outcome's
#'   class means pool the classes as paired; check the item profiles group by
#'   group before reading them.
#'
#'   There is a fourth setting, \code{"measurement"}, which frees the item
#'   parameters while holding the class sizes pooled. It answers an unusual
#'   question and is rarely what is wanted; \code{"both"} is the configural model
#'   the invariance literature actually compares against.
#'
#'   \strong{Do not test "is this class the same size in every group" with
#'   \code{\link{analytical_wald_test}} on the group dummies.} That test
#'   asks whether a class's log-odds relative to the reference class departs
#'   from the reference group's — a comparison relative to the group average,
#'   not a test that the class's probability is literally constant across
#'   groups — and it can reach the wrong conclusion where the two disagree.
#'   \code{group_prevalence_equal} fits the actual restriction, and
#'   [`lr_test()`] against the unrestricted fit is the exact test of it.
#' @section Multiple-group models:
#' Under \code{group_effects = "both"} or \code{"measurement"} each group's item
#' parameters are estimated from that group's own cases, so the \emph{class
#' labels} need not line up across groups: "Class 1" in one group's profile is
#' not guaranteed to be the same kind of class as "Class 1" in another's. Read
#' the per-group profiles by their item patterns rather than by position. The
#' likelihood-ratio comparison is unaffected, since it only differences total
#' log-likelihoods.
#'
#' The log-likelihood is that of the indicators \emph{given} the group; the
#' grouping variable's own distribution is not modelled and its proportions are
#' not counted as parameters. The other convention -- the \emph{known-class}
#' formulation, which treats the grouping variable as a latent class variable
#' observed without error -- adds both. A \code{group} fit also carries the
#' log-likelihood and parameter count on that scale, as
#' \code{metrics$ll_knownclass} and \code{metrics$n_params_knownclass}; the
#' difference is a fixed constant and cancels in [`lr_test()`].
#' @param group_invariant_items Item indices or names held equal across
#'   groups even when \code{group_effects} frees the measurement model
#'   (Collins & Lanza's partial-invariance models, sec. 5.9). \code{NULL}
#'   (the default) leaves every item free, i.e. a fully configural model.
#'   Works with a mixed (\code{list}) \code{measurement} too; naming an item
#'   by its column name is unaffected, but naming it by integer position must
#'   use the position after \code{measurement} regroups columns by type (the
#'   order [`fit_mixture()`]'s own \code{measurement} \code{list} names them
#'   in), not the original column order.
#' @param group_invariant_params For continuous indicators, which \emph{kind}
#'   of parameter is held equal across groups when \code{group_effects} frees
#'   the measurement model: \code{"means"}, \code{"covariances"}, or both.
#'   \code{NULL} (the default) frees everything. Where
#'   \code{group_invariant_items} shares whole items, this shares one parameter
#'   matrix for every item — which is the model the latent-profile invariance
#'   literature actually fits: Olivera-Aguilar and Rikoon's (2018)
#'   "unconstrained" model frees the class means across groups while holding the
#'   indicator variances invariant, i.e.
#'   \code{group_invariant_params = "covariances"}, and it is that model, not
#'   the fully heterogeneous one, that their invariance test compares against.
#'   The two are alternatives, not combinable. Categorical indicators have a
#'   single kind of parameter, so for them this constraint and
#'   \code{group_invariant_items} coincide and only the latter is offered,
#'   except with \code{residual_associations}, where the kinds are
#'   \code{"probabilities"} (every item's terms) and \code{"associations"}.
#'   For a factor mixture (\code{factors}) the kinds are \code{"loadings"}
#'   (metric invariance), \code{"intercepts"} (with \code{"loadings"},
#'   scalar invariance) and \code{"variances"} (the residual variances).
#' @param group_prevalence_equal Class indices (or \code{TRUE} for all
#'   classes) whose prevalence is held to one shared value across every group,
#'   while the remaining classes' prevalences stay free within each group
#'   (Collins & Lanza's restricted multiple-group models, sec. 5.11-5.12).
#'   Requires \code{group_effects} to be \code{"prevalence"} or \code{"both"}.
#'   \code{NULL} (the default) leaves every class's prevalence free by group,
#'   fit through the ordinary class-membership regression on \code{group} —
#'   the two are numerically equivalent when unconstrained, but only the
#'   regression route has \code{predict_class}'s usual Wald-testable
#'   coefficients. This is why: an ordinary regression coefficient of zero on
#'   the group dummies pins a class to the \emph{reference group}'s
#'   prevalence, not to one shared across every group, so there is no
#'   coefficient value that expresses this constraint. Standard errors for the
#'   frozen prevalences are not produced in this first pass; compare nested
#'   models with \code{lr_test()} instead. An out-of-range class index is an
#'   error, never silently ignored.
#'   Naming a strict subset of the classes also needs \code{start_from}; see
#'   there for why a search cannot answer the per-class question on its own.
#' @param predictors_items Optional direct effects of covariates on the
#'   indicators, for testing measurement invariance (differential item
#'   functioning): a named list mapping an item to a one-sided formula or
#'   column names in \code{data}, e.g. \code{list(item3 = ~ female)}. Each named
#'   covariate shifts the log-odds of endorsing that item for people in the same
#'   class; for an ordinal item it shifts every cumulative log-odds by the same
#'   amount (a proportional-odds slope), so a positive slope moves responses
#'   towards the higher categories. Unlike \code{predictors}, which only changes
#'   who is in which class, this changes what an item means. Binary and ordinal
#'   indicators and one-step fits only; \code{n_steps} defaults to 1 when this
#'   is given. The covariates must be
#'   complete and take few distinct values (see
#'   \code{options(mixtureEM.dif_max_patterns = )}). The item probabilities the
#'   fit reports are those of a case with these covariates at zero. The slopes
#'   are reported by \code{\link{dif_effects}}; compare nested fits with
#'   \code{\link{lr_test}}. A fit whose \code{predictors} name only these
#'   covariates also serves as step 1 of a three-step analysis:
#'   \code{\link{add_covariates}} then corrects with one classification table
#'   per covariate value (its section "When a predictor also acts on the
#'   items").
#' @param predictors_items_by_class Names of items in \code{predictors_items}
#'   whose slopes differ by class. Every other named item gets one slope shared
#'   by all classes (uniform DIF), the default because a class-specific slope
#'   needs much more data to estimate.
#' @param start_from A fitted model to start from, in place of the random
#'   restarts. Available only alongside \code{group_prevalence_equal} or
#'   \code{target_class}. With \code{group_prevalence_equal}, pass the
#'   unrestricted multiple-group fit that the restricted one is going to be
#'   tested against, and the restricted fit starts from its item parameters and
#'   its per-group class probabilities and runs no other start. \code{n_init} is
#'   not accepted at the same time, because there are no random restarts left
#'   for it to size.
#'
#'   The reason it is needed: "class \emph{k} has the same prevalence in every
#'   group" is a restriction on a \emph{named} class, and a mixture's classes are
#'   named only by their own parameters, so permuting the labels moves the
#'   restriction to a different class at exactly the same likelihood. The
#'   restricted model's global maximum is therefore the same number whichever
#'   class is named — the cheapest one to freeze — and a search finds it every
#'   time. What the question asks for is the maximum near the unrestricted
#'   solution, and that is what an anchored fit returns. Everywhere else in this
#'   package an informed starting value competes with the random restarts rather
#'   than replacing them; this is the exception, and it has to be asked for by
#'   name. Standard errors are not produced for the restricted prevalences
#'   either way; compare the two fits with \code{lr_test()}.
#'
#'   Alongside \code{target_class}, pass the measurement-only fit in which the
#'   target class was identified: the fit starts from its item parameters and
#'   class sizes, and keeps its class numbering, so class \code{k} is still
#'   the class you named.
#' @param target_class One class number. The \code{predictors} then move the
#'   odds of membership in that class against all the other classes taken
#'   together (a binomial logistic regression of "class \emph{k} vs the
#'   rest"), and leave the other classes' sizes relative to each other
#'   untouched (Collins & Lanza, 2010, sec. 6.12). It is the multinomial
#'   regression with every other class's slopes fixed at zero against a
#'   reference class that is not the target, so the target's slope is the
#'   binomial log odds ratio, the intercepts stay free, and the model has
#'   \eqn{(K - 2) \times P}{(K - 2) x P} fewer parameters than the multinomial
#'   one (\eqn{P} predictors); \code{lr_test()} compares the two. The class is
#'   named on a fit without predictors, identified by its item profile, and
#'   that fit is passed as \code{start_from}. Without \code{start_from} the
#'   random restarts decide which class takes the free slope, and
#'   \code{summary()} says which one did. Here it is a one-step fit
#'   (\code{n_steps = 1}, the default here; for the three-step, pass
#'   \code{target_class} to \code{\link{add_covariates}()}), and not with \code{group},
#'   \code{predictors_items} or \code{constraints}. Beside an
#'   \code{outcome} (one step) the class regression is the same. With two classes it
#'   changes nothing, since "class \emph{k} vs the rest" is then the ordinary
#'   logit.
#' @param refine_from A fitted model of the same shape whose solution this fit
#'   continues from. One EM run is seeded from that model's own converged
#'   parameters and carried on under this call's \code{max_iter}; no random
#'   restarts are run, because the search that produced the donor already ran
#'   and this only continues its winner. \code{n_init} is not accepted at the
#'   same time.
#'
#'   It is not \code{start_from}, and the two cannot be combined. \code{start_from}
#'   \emph{replaces} a search that has not happened, which is safe only under the
#'   relabelling argument set out there; \code{refine_from} sits downstream of a
#'   search that has, so it skips nothing.
#' @param variances_equal Logical, for continuous indicators only: hold each
#'   item's variance equal across the classes, so the classes differ in location
#'   only. This is the homoscedastic latent profile model, the conventional
#'   LPA parameterisation, and it combines with
#'   \code{group_invariant_params} to give a variance that is free across groups
#'   but shared by the classes within each. Passed through to the measurement
#'   model, so it is also available on an ordinary single-group fit.
#'
#'   \strong{This is the default when \code{measurement} is continuous}, and
#'   \code{variances_equal = FALSE} recovers the class-varying parameterisation
#'   the package used previously. The reason is that the unrestricted
#'   normal-mixture likelihood is \emph{unbounded}: send a class mean to any
#'   single data point and that class's variance to zero and the likelihood
#'   diverges, so no maximum likelihood estimate exists and what the EM reports
#'   is a local optimum whose properties are not guaranteed. Holding the
#'   variances equal across classes bounds the likelihood, and the constrained
#'   estimator is consistent (Day, 1969; Hathaway, 1985). Freeing them also
#'   invites classes that describe non-normality in a single population rather
#'   than distinct subgroups (Bauer & Curran, 2003).
#'
#'   The restriction is substantive and testable, and you are expected to fit
#'   both and compare rather than accept either blindly. It is not offered as
#'   the \emph{safe} choice but as the well-posed one: when the homoscedastic
#'   model is wrong, it fails visibly — a genuinely heteroscedastic class splits
#'   into two, and the comparison against the free model says so. When the free
#'   model is wrong it fails silently, as a boundary solution that gets written
#'   up as a finding.
#'
#'   In a mixed \code{measurement} (a named list) it applies to the continuous
#'   block and is the default there too: one variance per continuous item,
#'   shared by the classes, beside the categorical items.
#'   \code{variances_equal = FALSE} frees them by class.
#' @param residual_covariances Within-class residual covariances to estimate
#'   between continuous indicators, the latent profile model's "correlated
#'   residuals": \code{"all"} for every pair, one pair as two indicator names
#'   (\code{c("y1", "y2")}) or one string (\code{"y1 with y2"}), or a list of
#'   pairs. \code{NULL} (the default) keeps every class's items independent.
#'   Each class's covariance matrix is then the diagonal of variances plus the
#'   named cells, positive definite, with missing values handled by
#'   full-information maximum likelihood.
#'
#'   With \code{variances_equal} and \code{covariances_equal} this gives the
#'   four within-class structures over which Masyn (2013) recommends
#'   enumerating the classes: Type 1, variances equal and no covariances (the
#'   default); Type 2, \code{variances_equal = FALSE}; Type 3,
#'   \code{residual_covariances = "all"}; Type 4, the same with
#'   \code{variances_equal = FALSE}. Freeing a pair is the remedy for the
#'   within-class dependence \code{\link{bivariate_residuals}} flags for
#'   continuous items;
#'   the other remedy, another class, tends to overstate the number of classes.
#'
#'   The variance prior that bounds the diagonal model's likelihood
#'   (\code{bayes_constants$variances}) is carried to the matrix: alpha / K
#'   pseudo-cases per class at the items' observed variances and zero
#'   covariance. It is what keeps a class with free variances and covariances
#'   from collapsing onto a flat direction of the data; \code{bayes_constants =
#'   list(variances = 0, latent = 0)} gives plain maximum likelihood. With
#'   the prior off, a start whose class closes in on a tilted plane of the
#'   data (spread along some direction under a tenth of the sample's) is
#'   treated as collapsed and set aside, as a class sitting on one value is.
#'   \code{\link{bivariate_residuals}} then tests the pairs still held at
#'   zero. \code{\link{measurement_estimates}} reports the covariances (parameter
#'   \code{"covariance"}, item \code{"y1 with y2"}) with standard errors, and
#'   \code{\link{measurement_summary}} adds the implied within-class
#'   correlations. Class predictors and a distal outcome work as for any
#'   profile model, in one step or three (and through
#'   \code{\link{add_covariates}} and \code{\link{add_outcome}}). Fixed values
#'   and equalities on the means, variances and covariances go in
#'   \code{constraints}.
#'
#'   With \code{group} (and \code{group_effects = "both"} or
#'   \code{"measurement"}) each group has its own class means and covariance
#'   matrices, the switches above applying inside every group (the configural
#'   model). \code{group_invariant_params = "means"} holds the class means
#'   equal across groups, \code{"covariances"} each class's whole covariance
#'   matrix, both together leave only the class sizes free by group, and
#'   \code{group_invariant_items} holds named items equal (an item's mean and
#'   variance, and every freed pair both of whose items are named). Each
#'   group's matrix carries 1 / G of the covariance prior, centred on every
#'   group's data, so the configural model is the groups' own fits side by
#'   side and a model held equal across groups carries the single-group
#'   prior. \code{measurement_estimates} names the group in its \code{block}
#'   column and \code{measurement_summary} prints each group's tables.
#'
#'   In a mixed \code{measurement} (a named list), the covariances are freed
#'   inside its one continuous block; \code{variances_equal} then applies to
#'   that block (by default its variances are shared by the classes, as in
#'   any model with continuous items). Not available yet with \code{group} together with a mixed
#'   \code{measurement}, \code{group_prevalence_equal}, \code{constraints}
#'   together with \code{group} or a mixed \code{measurement},
#'   \code{predictors_items}, \code{start_from} or \code{refine_from}, nor
#'   in \code{compare_mixtures} or \code{blrt} with a mixed
#'   \code{measurement}.
#' @param covariances_equal Logical: hold the residual covariances equal across
#'   classes. Defaults to \code{variances_equal}, so the variances and
#'   covariances are shared or class-varying together (Types 3 and 4); set it
#'   apart for the mixed structures, such as class-varying variances with one
#'   covariance shared by the classes, or one association that differs in
#'   sign between classes.
#' @param residual_associations Pairs of categorical items that stay
#'   associated within a class, for a latent class model whose items are not
#'   independent once the class is known (local dependence). The same forms
#'   as \code{residual_covariances}: one pair \code{c("u1", "u2")}, a string
#'   \code{"u1 with u2"}, a list of either, or \code{"all"}. Needs
#'   \code{measurement = "binary"}, \code{"categorical"} or \code{"ordinal"},
#'   or a mixed \code{measurement} list whose pairs all lie inside one of its
#'   categorical blocks.
#'   A binary pair adds one parameter, the within-class log odds ratio; an
#'   ordinal pair adds one too, the log odds ratio per step up both items'
#'   category codes (the uniform association, Goodman 1979; Asparouhov &
#'   Muthen 2015); a nominal (\code{"categorical"}) pair adds the full
#'   \eqn{(l_1 - 1)(l_2 - 1)} table of log odds ratios against the first
#'   categories (Hagenaars 1988). Items joined through shared pairs form one
#'   joint table, which may hold at most 4,096 cells. Missing items are
#'   handled by full-information maximum likelihood, and the categorical
#'   prior spreads its pseudo-cases over the joint table. Choose the pairs
#'   with \code{\link{bivariate_residuals}()}, which names the largest pair
#'   and the line that frees it; the package never frees one for you.
#'
#'   With \code{group} and \code{group_effects = "both"} or
#'   \code{"measurement"}, each group has its own copy of the items and their
#'   associations; \code{group_invariant_params} holds \code{"probabilities"}
#'   (every item's terms) and/or \code{"associations"} equal across groups,
#'   and \code{group_invariant_items} holds whole items (with every pair both
#'   of whose items are held). \code{constraints} takes rows on the
#'   associations (see that argument). Survey weights, strata and clusters
#'   work as for any other model. Not yet available together with
#'   \code{predictors_items}, \code{factors} or \code{residual_covariances},
#'   nor with \code{group} or \code{constraints} on a mixed
#'   \code{measurement}.
#'   \code{print()} shows the associations; \code{measurement_estimates()}
#'   gives them with standard errors.
#' @param associations_equal Logical: hold each association equal across
#'   classes (the default, and the more stable model) or let it differ by
#'   class, for an association that is strong in one class and absent or
#'   reversed in another.
#' @param factors A factor mixture model (mixture confirmatory factor
#'   analysis): a named list with one element per factor, each naming the
#'   continuous indicators that load on it, e.g. \code{list(F1 = c("y1",
#'   "y2", "y3"), F2 = c("y4", "y5", "y6"))}. Within each class the
#'   indicators then follow a confirmatory factor model, so the classes need
#'   not account for the items' covariation on their own: an item's response
#'   is its intercept plus its loading times the case's factor score plus a
#'   residual, and the factors of a model with several are correlated. Each
#'   indicator loads on one factor at most (an indicator left out of every
#'   factor keeps only its intercept and residual variance), and the first
#'   indicator of each factor loads 1, which sets the factor's scale. Loadings
#'   are held equal across classes unless \code{loadings_equal = FALSE}.
#'   \code{NULL} (the default) fits the latent
#'   profile model. Needs \code{measurement = "continuous"}; missing values
#'   are handled by full-information maximum likelihood.
#'
#'   The model is the latent profile model's natural rival when the question
#'   is whether the classes are real groups or slices of a continuum (Lubke &
#'   Muthen, 2005), and fitting it beside the profile model shows whether a
#'   class count was inflated by forcing the items to be independent within a
#'   class. Its likelihood has many local maxima: compare the reported
#'   solution's replication, and raise \code{n_init} when it is low.
#'
#'   The covariance prior of \code{residual_covariances} applies to each
#'   class's implied covariance matrix; \code{bayes_constants = list(variances
#'   = 0, latent = 0)} gives plain maximum likelihood.
#'   \code{\link{measurement_estimates}} reports the loadings, intercepts,
#'   factor means, factor variances and covariances and residual variances
#'   with standard errors, and \code{\link{measurement_summary}} prints them,
#'   always stating what was held equal and fixed. \code{\link{compare_mixtures}}
#'   enumerates factor mixtures and sets them beside the profile models, and
#'   \code{\link{blrt}} bootstraps them. Class predictors
#'   (\code{predictors}), a distal \code{outcome} (in one, two or three
#'   steps, or added later with \code{\link{add_covariates}} and
#'   \code{\link{add_outcome}}) and survey designs (\code{weights},
#'   \code{strata}, \code{cluster}) work as for any other model.
#'
#'   Loadings, intercepts and residual variances can be fixed or held equal
#'   with rows of \code{constraints} (\code{parameter = "loading"}), for
#'   instance the same item's loading and intercept tied across the factors
#'   of several waves.
#'
#'   With \code{group} (and \code{n_steps = 1}) each group gets its own copy
#'   of the factor model and class sizes depend on the group: nothing shared
#'   across groups is the configural model; \code{group_invariant_params =
#'   "loadings"} the metric one; \code{c("loadings", "intercepts")} the
#'   scalar one, in which the groups' factor means are compared in every
#'   class (the first group's reference class at zero). Partial invariance is
#'   written as rows of \code{constraints} with a \code{group} column. Each
#'   group's own fit serves as a starting point, as for the other
#'   multiple-group models.
#'
#'   Not yet available together with \code{residual_covariances},
#'   \code{group_invariant_items}, \code{predictors_items},
#'   \code{start_from} or \code{refine_from}, nor with \code{group} in
#'   \code{\link{compare_mixtures}} and \code{\link{blrt}}.
#' @param intercepts_equal Logical, for a factor mixture: hold the item
#'   intercepts equal across classes (the default), so that the classes differ
#'   in where they sit on the factors, their factor means, with Class 1 the
#'   reference at zero. \code{FALSE} gives every class its own intercepts and
#'   fixes every factor mean at zero, so that the classes differ in their item
#'   profiles and the factors carry the covariation within a class.
#' @param factor_variances_equal Logical, for a factor mixture: hold the
#'   factor variances (and, with several factors, their covariances) equal
#'   across classes (the default), or let each class have its own.
#' @param loadings_equal Logical, for a factor mixture: hold the loadings
#'   equal across classes (the default), so the factors mean the same thing
#'   in every class (measurement invariance across the classes), or let each
#'   class have its own loadings, the first indicator of each factor still
#'   loading 1 in every class. With class-varying loadings and equal
#'   intercepts, which class holds its factor means at zero is part of the
#'   model rather than a labelling (each class's means differ from the
#'   reference's along its own loadings), so the reference stays the class
#'   the search found it in and \code{print()} names it.
#' @param located Logical. `TRUE` fits a located (ordered) latent class
#'   model: the classes sit at fixed scores on one latent dimension, and each
#'   indicator has one intercept and one slope on that score instead of a
#'   free profile per class (McCutcheon 2002; Formann 1992; Heinen 1996). A
#'   binary item's log-odds of a 1 is `a + b * score`; an ordinal item's
#'   log-odds of each category against the one below is `a_c + b * score`
#'   (one slope per item); a categorical item's log-odds of each category
#'   against the first is `a_c + b_c * score`; a continuous item's class mean
#'   is `a + b * score`, with one residual variance per item. Classes are
#'   numbered by their score, lowest first. With the same number of classes
#'   the unrestricted model contains the located one, so the two are compared
#'   by a likelihood-ratio test: \code{\link{types_or_continuum}} does it.
#'   With two classes and one slope per item the two are the same model.
#'   The model's `constraints` table names `parameter = "intercept"` or
#'   `"slope"` and `item` (and `category` for a polytomous item's
#'   intercepts), with a `value` to fix or a `label` to hold equal: rows
#'   sharing a slope label give a one-parameter (Rasch-type) model, and in a
#'   two-class model with scores -1 and 1 a binary item's intercept fixed at
#'   0 makes its two error rates equal.
#' @param class_scores With `located = TRUE`, the class scores: `NULL` (the
#'   default) spaces them equally on \[-1, 1\] (-1, 0, 1 for three classes),
#'   or give one number per class. Fit statistics do not depend on the
#'   choice of equally spaced scores; intercepts and slopes do.
#'   `"estimated"` (three or more classes) estimates where the classes sit:
#'   the lowest and highest stay at -1 and 1, which only fixes where the
#'   dimension starts and how long it is, and the others are free between
#'   them (a semi-parametric latent trait model; Lindsay, Clogg & Grego
#'   1991; Heinen 1996). Each estimated score adds one parameter. A class
#'   that answers every item the same way can drift towards an end, its
#'   slopes growing; such a fit approaches its maximum without reaching it.
#' @param constraints Optional data frame of fixed values and equalities on the
#'   item parameters, one row per constrained parameter, named the way
#'   \code{\link{measurement_estimates}} reports it: \code{parameter}
#'   (\code{"probability"} for a binary item, the probability of a 1),
#'   \code{item} (an indicator name) and \code{class} (a class number), plus
#'   either \code{value}, the number the parameter is fixed at, or
#'   \code{label}, shared by every row held equal to it. This is how a
#'   confirmatory latent class model is written: Goodman's (1975) all-nothing
#'   model fixes one class at 0 on every item and another at 1; a class with a
#'   known profile is fixed at it; parallel items share one probability within
#'   a class; an item that does not separate two classes is held equal across
#'   them.
#'
#'   A fixed parameter is not estimated, so it has no standard error, carries
#'   no prior, and is not counted in the number of parameters (and hence in
#'   BIC or the degrees of freedom); a tie is one parameter and its members
#'   share one standard error. \code{\link{measurement_estimates}} marks the
#'   rows in its \code{constrained} column. Because the table names classes,
#'   a constrained fit keeps the class numbering the table gives them and
#'   \code{order_by_size} has no effect. \code{\link{blrt}} refuses a
#'   constrained fit, since nothing says which class keeps the constraints
#'   with one class fewer.
#'
#'   For a continuous item the parameters are \code{"mean"} and
#'   \code{"variance"}; a tied mean is the precision-weighted pooled mean, and
#'   a constraint on a variance needs \code{variances_equal = FALSE}, since
#'   the default already holds every variance equal across the classes.
#'
#'   With \code{residual_covariances} a freed pair is a parameter too:
#'   \code{parameter = "covariance"} with the pair in \code{item} as
#'   \code{"y1 with y2"} (either order). As for the variances, a covariance
#'   is constrained class by class only with \code{covariances_equal =
#'   FALSE}. Tied means are then pooled with each class's full covariance
#'   matrix as its weight. A fixed variance or covariance leaves its class's
#'   covariance prior in place, since the prior is a term on the class's
#'   whole matrix, not on one cell.
#'
#'   For a polytomous (nominal) item a fixed value names its
#'   \code{category}, and the item's other categories in that class share
#'   what is left; a \code{label} with \code{category = NA} holds the item's
#'   whole vector of category probabilities equal across classes.
#'
#'   When a categorical item's codes are ordered, its categories can instead
#'   be constrained through their cumulative logits, \code{parameter =
#'   "threshold"}: the threshold with \code{category = m} is
#'   \eqn{\log[P(y \le m) / P(y > m)]} in that class, from 1 to the number
#'   of categories less one. With every threshold free this is the same
#'   model; a row fixes one threshold at a \code{value}, and a \code{label}
#'   holds thresholds equal across classes, cuts or items, which no row on
#'   the probabilities can say. Fixed thresholds of one item and class must
#'   increase with the cut, and an item is constrained by probability rows
#'   or by threshold rows, not both. Its probabilities are still what
#'   \code{\link{measurement_estimates}} reports, marked \code{"threshold"}.
#'
#'   For a count item (\code{"count"} or \code{"negbin"}) the parameter is
#'   \code{"rate"}, a class's mean count. A tied rate pools its classes'
#'   counts; a negative binomial item keeps its one overdispersion, shared
#'   by the classes. A zero-inflated item (\code{"zip"}) takes \code{"rate"},
#'   the mean count of its at-risk part, and \code{"inflation"}, the
#'   probability that a case in the class is a structural zero, at least 0
#'   and below 1.
#'
#'   A binary item's row may also carry \code{mirror = TRUE} with a
#'   \code{label}: that cell is then 1 minus the label's value, which is how
#'   an error rate is held equal in both directions (a false 1 where the
#'   class's pattern says 0 as likely as a false 0 where it says 1). A
#'   mirrored label needs at least one plain row.
#'
#'   In a mixed measurement model (a named list for \code{measurement})
#'   each row is applied to the block that holds its item, exactly as it
#'   would be in a model of that type alone; a \code{label} can join items of
#'   one type only, since the parameters of different types are on different
#'   scales.
#'
#'   With \code{group} on a binary, nominal, continuous or count model, a
#'   \code{group} column
#'   names the group a row is about (a level of the grouping variable or its
#'   number); \code{NA}, or no \code{group} column, means every group. A
#'   \code{label} on such a row, or shared by rows of different groups, holds
#'   the parameter equal across those groups, so partial invariance and the
#'   multiple-group scaling models of Dayton and Macready (2002) are a few
#'   rows. Items in \code{group_invariant_items} are held equal across groups
#'   in every class; a row naming one group on such an item is refused. A row
#'   \code{parameter = "prevalence"} with a \code{class}, a \code{group}
#'   and a \code{value} fixes that class's size in that group (needs
#'   \code{group_effects = "both"} or \code{"prevalence"}); its other classes
#'   share what is left. A size fixed at 0 is how a class that cannot occur
#'   in one group is written. A row naming one group binds the class with
#'   that number in that group, so which of a group's classes carries which
#'   number is part of the model: the search tries the classes of each group
#'   in other orders, and when the best solution numbers a group's classes
#'   differently from the first group's, \code{print()} says so and pairs
#'   them by their item profiles.
#'
#'   On a factor mixture (\code{factors}) the parameters are
#'   \code{"loading"} (an indicator's loading on its factor; the first
#'   indicator of each factor loads 1 and cannot be named), \code{"mean"}
#'   (the item's intercept) and \code{"variance"} (its residual variance). A
#'   row whose \code{class} is \code{NA} stands for every class, and so does
#'   any row on a kind of parameter the classes already share (the loadings
#'   unless \code{loadings_equal = FALSE}, the intercepts unless
#'   \code{intercepts_equal = FALSE}, the residual variances under
#'   \code{variances_equal}); a \code{label} may tie different items, which
#'   is how a loading or intercept is held equal across waves. With
#'   \code{group}, a \code{group} column names the group (a level of the
#'   grouping variable or its number; \code{NA} for every group), so a label
#'   shared across groups is a cross-group equality and partial invariance is
#'   a few rows.
#'
#'   With \code{residual_associations} a freed pair is a parameter too:
#'   \code{parameter = "association"} with the pair in \code{item} as
#'   \code{"u1 with u2"} (either order; one cell of a nominal pair as
#'   \code{"u1 with u2 [2:3]"}, the whole pair without the brackets). Its
#'   \code{class} matters only with \code{associations_equal = FALSE};
#'   otherwise the row fixes or ties the one association the classes share,
#'   and a label shared by two pairs holds them equal. A \code{label} on an
#'   item's \code{"probability"} holds the item's terms equal across the
#'   classes (or items) sharing it: for an item in no pair that is its whole
#'   distribution, for a linked item its distribution given its partners,
#'   since a linked item's marginal probabilities mix in its partners and the
#'   association. A \code{value} fixes only a binary item in no pair. This
#'   is how Hagenaars's (1988) local dependence models with two latent
#'   variables are written, as one variable whose classes are their
#'   combinations, with each item's terms tied across the other variable.
#'
#'   Available for binary, continuous and nominal items, factor mixtures and
#'   models with residual associations (also ordinal there), on single-group
#'   models, and on multiple-group models with binary or nominal items or a
#'   factor mixture, without \code{predictors_items}; ordinal and count items
#'   follow.
#' @param n_steps Estimation strategy: 1 (simultaneous), 2 (two-step), or 3
#'   (bias-adjusted three-step; recommended when a structural model is
#'   present). Defaults to 3 when \code{predictors} or \code{outcome} is
#'   supplied and left unset, otherwise 1.
#'
#'   \code{n_steps = 2} is the two-step estimator of Bakk and Kuha (2018). The
#'   measurement model is fitted alone and then held fixed at that estimate;
#'   the structural model is estimated by maximising the full likelihood with
#'   the measurement parameters as constants, so each case's class
#'   probabilities are recomputed under the joint model at every iteration.
#'   There is no classification step and no classification table: the
#'   covariates or outcome cannot redefine the classes, and several structural
#'   models can be compared on one fixed measurement model. Like every
#'   stepwise estimator it is biased toward zero when the classes are poorly
#'   separated and the sample is small (Bakk and Kuha, 2018, Tables 1 and 3).
#'   With class predictors its standard errors are the pseudo-maximum-
#'   likelihood ones of Bakk and Kuha (2018, eq. 5), which add the sampling
#'   variance of the step-1 estimate to the step-2 information; \code{se}
#'   selects among them, see \code{\link{covariate_se}}. With a distal outcome
#'   the standard errors come from the Q-function Hessian and do not yet carry
#'   the step-1 uncertainty, which the printed output states. The uncorrected
#'   third step that \code{n_steps = 2} used to run is \code{n_steps = 3,
#'   correction = "none"}.
#' @param correction Bias correction for 3-step estimation: \code{"none"},
#'   \code{"ML"}, or \code{"BCH"}. When left unset for a 3-step structural
#'   model, a recommended default is chosen (ML for predictors and categorical
#'   outcomes, BCH for continuous outcomes).
#' @param assignment How step 1's posteriors are turned into the assigned-class
#'   variable whose classification error the correction inverts:
#'   \code{"proportional"} (default; each case carries its posterior probability
#'   in every class) or \code{"modal"} (each case is assigned to its most likely
#'   class outright). See \code{\link{add_covariates}}.
#' @param weights,strata,cluster Optional survey design: sampling
#'   \code{weights}, and \code{strata}/\code{cluster} identifiers enabling
#'   design-based (linearization) standard errors.
#' @param weight_type What the numbers in \code{weights} mean.
#'   \code{"sampling"} (the default) treats them as survey or probability
#'   weights, saying how much of the population each case represents; only their
#'   relative sizes matter, so they are rescaled to sum to the number of cases.
#'   \code{"frequency"} treats them as counts of identical cases, as in a
#'   response-pattern table where one row stands for many respondents; the
#'   sample size behind AIC and BIC is then the sum of the counts. Getting this
#'   wrong changes BIC but not the parameter estimates.
#' @param n_init,max_iter,random_state,order_by_size,refine Estimation
#'   controls: number of random starts (default 20), maximum EM iterations, RNG
#'   seed, whether to order classes by size, and whether to run L-BFGS
#'   refinement.
#'
#'   \code{refine} does not apply to every model, and where it does not apply it
#'   is skipped rather than refused. The pass is written for binary and
#'   continuous indicators with class-varying variances, in flat and
#'   repeated-measures models. It is skipped for polytomous and count
#'   indicators, for mixed-measurement models, for \code{fit_lcga()} and
#'   \code{fit_gmm()}, for continuous indicators at
#'   \code{variances_equal = TRUE} (which is the default for continuous
#'   indicators), for any model carrying covariates or \code{group_effects},
#'   and for block models holding parameters invariant across blocks. In a
#'   \code{group_effects} model it still reaches the pooled and per-group
#'   pre-fits that seed the search, but not the group model itself.
#'
#'   None of those fits is left part-way up the likelihood. EM is given a
#'   tighter stopping rule instead and is the whole estimator for them. Where
#'   the pass does run it is worth very little, because EM has already
#'   converged before it starts: on two models graded against outside
#'   implementations it moved the log-likelihood by 0 and by 0.0001. Setting
#'   \code{refine = FALSE} is therefore a safe way to save time when the
#'   estimates are what you need. It is not a safe way to compute a
#'   likelihood-ratio statistic near zero, where EM stopped at its tolerance
#'   can land on either side of it, so \code{blrt()} keeps the refinement on
#'   for its bootstrap replicates.
#'
#'   A mixture likelihood usually has several local maxima, so a single start is
#'   a coin toss rather than an estimate; the fit reports how many of the starts
#'   reached the solution it kept. If that count is 1, refit with
#'   \code{n_init = 100} — a maximum found once may simply be the best of a
#'   small sample of the surface, and if it does not replicate at 100 starts the
#'   problem is more likely the specification than the search (Hipp & Bauer,
#'   2006). Set \code{random_state} to make the search reproducible.
#'
#'   The default of 20 is a floor for small, well-separated models rather than a
#'   guarantee: under a correct specification the maximum is typically found by
#'   39\% to 77\% of the starts, so 20 is enough to see a stable maximum when
#'   there is one, but local optima multiply with more classes and poorer
#'   separation. A one-step fit with a structural model (\code{predictors} or
#'   \code{outcome} with \code{n_steps = 1}) is harder still: on simulated data
#'   the best maximum was reached by about one start in ten, so 20 starts miss
#'   it about one time in eight. The replication count cannot warn about this,
#'   since it only describes the best maximum the starts found. Use
#'   \code{n_init = 50} or more for these fits. \code{max_iter} defaults to
#'   1000, following the iteration
#'   budget in Biernacki et al. (2003); when a fit stops at the cap, double it.
#'   \code{vignette("estimation")} gives the figures behind both numbers.
#'
#'   The cost is roughly linear in \code{n_init}, so it is easy to budget for a
#'   larger search: \code{n_init = 20} took about 8 seconds on a 4-class,
#'   7-item binary model with 2,587 cases, so \code{n_init = 200} on the same
#'   model is about a minute and a half and \code{n_init = 1000} about seven
#'   minutes. Raising \code{n_cores} divides all of these by roughly the number
#'   of cores given.
#'
#'   More starts are not \emph{monotonically} better on a large model. Where each
#'   EM iteration is expensive the search runs in two stages: a short pass ranks
#'   the starts and only the best fraction is run to convergence. That ranking is
#'   taken before the starts have converged, so it can discard a slow-climbing
#'   basin that would have won, and raising \code{n_init} changes which starts
#'   survive rather than simply adding to them. A larger \code{n_init} can
#'   therefore land on a slightly worse solution than a smaller one. On a big
#'   model, compare two or three values rather than assuming the largest is best.
#' @param bayes_constants Optional list adjusting the strength of the weak
#'   priors the estimator places on each block of parameters. Named
#'   \code{latent} (class weights and, in the transition models, the initial
#'   and transition probabilities), \code{categorical} (item-response
#'   probabilities), \code{poisson} (count rates), and \code{variances}
#'   (class-specific variances of continuous indicators and of a continuous
#'   \code{outcome}, and the random-effect variances of a binary growth
#'   mixture, \code{fit_gmm(family = "binomial")}); all default to \code{1}.
#'   Each is a number of pseudo-observations spread over the classes, so its
#'   influence shrinks as the sample grows. A plain maximum-likelihood fit with
#'   a continuous outcome, and a plain maximum-likelihood binary growth
#'   mixture, therefore need \code{variances = 0} beside \code{categorical = 0}
#'   and \code{latent = 0}. The same constants apply when an outcome is added
#'   later (\code{add_outcome()}, \code{add_covariates()}): its variance, and
#'   under \code{correction = "ML"} the class sizes step 3 estimates, carry
#'   them too.
#'
#'   The default of one observation, and the fact that it is spread in agreement
#'   with each item's own observed marginal rather than uniformly over the
#'   cells, are both taken from Galindo Garre and Vermunt (2006). Their
#'   simulation compares Jeffreys, normal and two Dirichlet priors against
#'   maximum likelihood and the parametric bootstrap, at a prior strength of a
#'   single added case, and the marginal-preserving Dirichlet has the lowest
#'   root median squared error and the best coverage in every condition they
#'   study — most clearly where a true parameter is near the boundary and small
#'   samples send the maximum likelihood estimate to infinity. The constant
#'   Dirichlet, which spreads the same one observation uniformly, degrades as
#'   the table grows: with nine binary items that observation is spread over 512
#'   cells rather than 32, and its estimates shrink too far toward zero. This is
#'   why \code{categorical} is not simply an add-one adjustment.
#'
#'   The \code{variances} prior is centred on each item's own observed marginal
#'   variance rather than on a fixed number, which is what makes it mean the same
#'   thing on a five-point scale and on an income variable: rescaling an
#'   indicator rescales the prior with it. That invariance is the reason the
#'   penalised-likelihood literature recommends a data-scaled penalty over a
#'   constant one (Chen, Tan, & Zhang, 2008, sec. 4). On a binary growth
#'   mixture's random effects, which live on the logit scale, it is centred
#'   instead on a variance that moves the log-odds by one unit at the occasion
#'   where the random effect weighs most, and it is placed on each variance and
#'   not on the covariance, so a correlation of one stays allowed. A class that
#'   answers almost constantly says little about how widely its log-odds vary,
#'   and without the prior such a class's variance can grow without bound
#'   while the likelihood creeps up; on simulated data with class-specific
#'   variances it ran to 35-319 on five of seven sets where the generating
#'   values were 0.05-4, and with the prior the largest error in any class's
#'   variance fell from a median of 6.9 to 2.1 over the seven.
#'
#'   Two uses. \strong{An unregularized fit:} setting a constant to
#'   \code{0} removes that prior and gives plain maximum likelihood for that
#'   block. This is an escape hatch, not a recommended setting — the
#'   unpenalised mixture likelihood for a mixture of normals is unbounded, so
#'   a \emph{global} maximum likelihood estimate does not exist (Day, 1969;
#'   Kiefer & Wolfowitz, 1956) and what an unregularized fit reports is a
#'   local maximum.
#'
#'   \strong{Rescuing a collapsed fit:} this situation is now rare, because a
#'   continuous measurement model holds the variances equal across classes by
#'   default and that bounds the likelihood; it arises when you have explicitly
#'   passed \code{variances_equal = FALSE}. Even then the search sets aside any
#'   start that ends with a class sitting on one value of an item -- more than
#'   90\% of the class on a single score of an item whose variance is the
#'   class's own -- and reports the best of the others; \code{print()} says how
#'   many were set aside. This is the same rule in every model the package
#'   fits, growth and transition models included. A fit warns that a class
#'   variance has collapsed only when every start ended that way. Then the
#'   prior is one of three remedies, and not the first to reach for. Constraining the variances to be equal across classes
#'   (\code{variances_equal = TRUE}) bounds the likelihood so the problem cannot
#'   arise at all; fitting fewer classes often removes the class that was
#'   describing a spike. Where neither is acceptable substantively, raise
#'   \code{variances}. A useful starting point is \strong{one artificial
#'   observation per class}, i.e. \code{variances = n_classes}, increasing it a
#'   little at a time if the warning persists. State it that way rather than as a
#'   bare number: the constant is divided among the classes, so
#'   \code{variances = n_classes} is what holds the prior at one
#'   pseudo-observation per class at \emph{every} number of classes — the way the
#'   penalised-mixture literature applies it, the same amount to every component
#'   — while a fixed value drifts as classes are added. Then check the result
#'   rather than just that the warning stopped — the flagged variance should no
#'   longer be far below the others in the model, and its class mean should have
#'   come off the floor or ceiling of the response scale. It is worth looking at
#'   the distribution of the named item as well, for the floor, ceiling or spike
#'   the class latched onto.
#'
#'   Raising \code{n_init} can help only in that last situation, where no start
#'   escaped the spike, and is not the remedy to reach for. A collapsed variance
#'   is not a convergence failure but a property of the likelihood, which really
#'   is unbounded in that direction, and a model whose every start collapses is
#'   usually asking for one of the remedies above. A flagged fit's BIC is not
#'   comparable with a clean fit's.
#'
#'   \strong{Spike check:} a related line in \code{print()} looks at the
#'   restarts rather than at the variances. Each converged start is scored
#'   again with its single best-fitted case removed (the 1-deleted
#'   log-likelihood of Seo & Lindsay, 2010, sec. 4, on the same penalised
#'   scale the search ranks on). When another start comes out ahead of the
#'   reported one on that score, the reported maximum owes its lead to one
#'   observation, and \code{print()} says so. Nothing is re-selected: the
#'   values are in \code{$metrics} (\code{kdel_ll}, \code{kdel_best},
#'   \code{kdel_disagrees}) for information only. A class sitting on one isolated
#'   outlier usually does \emph{not} trigger it, because the rest of that
#'   solution still fits the other cases best; a class on a single case is a
#'   class on one value, which the search sets aside as above.
#'
#'   The theory behind the prior settles its form and not its size: within the
#'   conditions Chen, Tan, & Zhang (2008) impose — which any fixed positive
#'   constant meets — a penalty that diverges as a variance approaches zero and
#'   grows more slowly than the sample yields a consistent estimator whatever its
#'   constant. That result is proved for \emph{univariate} normal mixtures; the
#'   multivariate case, which is what this package fits, they leave open (sec. 5).
#'   The choice of constant is therefore all the more a finite-sample judgement,
#'   which is why the default is deliberately weak and the guidance above is a
#'   rule with a check rather than a magic value.
#'
#'   Because every M-step, the L-BFGS polish that follows it, and the restart
#'   search itself all maximise this penalised objective, the model
#'   \code{fit_mixture()} returns sits at the posterior mode, not the
#'   likelihood maximum, and \code{$loglik} together with every information
#'   criterion built on it is the plain log-likelihood evaluated \emph{at that
#'   point} — not at the point that maximises the plain log-likelihood. The
#'   gap between the two grows with the strength of these constants: at
#'   \code{variances = n_classes} for a collapsed fit, it is on the order of
#'   ten log-likelihood units. This is not a defect to correct by lowering the
#'   constants — it is a property of penalised estimation worth keeping in
#'   mind when comparing \code{$loglik} across two fits with different
#'   \code{bayes_constants}.
#'
#'   This is not a tuning menu. The defaults are the intended settings.
#' @param se How standard errors for \code{predictors} are computed in a 2- or
#'   3-step model. \code{"corrected"} (the default) adds the variance carried
#'   over from step 1 to the step-3 sandwich, following Bakk et al.
#'   (2014); \code{"robust"} reports the sandwich alone;
#'   \code{"hessian"} inverts the step-3 observed
#'   information only. On a measurement model the step-1 term cannot be
#'   computed for, \code{"corrected"} reports the uncorrected estimator with
#'   a warning. Under a survey design (sampling \code{weights},
#'   \code{strata} or \code{cluster}) \code{"hessian"}, which assumes simple
#'   random sampling, is replaced by \code{"robust"} with a message. See
#'   \code{\link{covariate_se}}.
#' @param n_cores Positive integer. Number of processes to spread the random
#'   starts over. The default, \code{1}, runs them one after another in the
#'   current session. Restarts are independent, so raising this divides the
#'   waiting time by roughly the number of cores given, and it is worth doing
#'   whenever \code{n_init} is large or a single fit is slow.
#'
#'   The starting values are drawn in this session, in the order the sequential
#'   search would have drawn them, and the workers only fit what they are
#'   handed. Results are therefore identical for every \code{n_cores}: a value
#'   here changes how long a fit takes and nothing it reports.
#'
#'   Each worker is a fresh R session that must load the package and receive a
#'   copy of the data, which costs a second or two and some memory. For a fit
#'   that already takes under a few seconds, leave this at \code{1}.
#'
#'   \code{options(mixtureEM.n_cores = 4)} sets it for a whole session, which
#'   is usually what a long analysis wants: a value passed to one call is
#'   forgotten by the next, and the slowest operations in the package --
#'   \code{blrt()}, \code{compare_mixtures()}, \code{bivariate_residuals()}
#'   -- are the ones it is easiest to forget. An argument given here overrides
#'   the option.
#' @param missing_predictors What to do with a case missing one of
#'   \code{predictors} or \code{outcome_covariates}. \code{"listwise"} (the
#'   default) leaves it out: a one-step model (\code{n_steps = 1}) is fitted
#'   without that case at all, and a stepwise one keeps it in step 1 and
#'   leaves it out of the class-membership or outcome regression only, with a
#'   message either way saying how many cases that was (\code{print()} repeats
#'   it; see \code{\link{missing_data}}). \code{"mean"} keeps
#'   every case and completes the missing values under the class-invariant
#'   Gaussian marginal of the covariates (Sterba, 2014). \code{"fiml"}
#'   keeps every case and averages its likelihood over the values a missing
#'   predictor could take, under a model for the predictors estimated with
#'   the rest (full-information maximum likelihood; class predictors only,
#'   with any \code{n_steps}). It is unbiased when missingness depends on the
#'   indicators, the class or the other predictors, and not when it depends
#'   on the missing value itself, where listwise is. A missing
#'   \code{outcome} is not a reason to delete a case. Why listwise is the
#'   default, and how FIML models the predictors, is in
#'   \code{\link{add_covariates}}, "Missing predictors", and
#'   \code{\link{add_outcome}}, "Missing covariates".
#' @param X,Y,n_components,structural Deprecated legacy arguments retained for
#'   backward compatibility; prefer \code{indicators}, \code{n_classes},
#'   \code{predictors}, and \code{outcome}.
#' @param ... Passed through to the measurement-model constructors.
#'
#' @return A fitted \code{mixture_model} object.
#'
#' @references
#' Biernacki, C., Celeux, G., & Govaert, G. (2003). Choosing starting values for
#' the EM algorithm for getting the highest likelihood in multivariate Gaussian
#' mixture models. \emph{Computational Statistics & Data Analysis},
#' \emph{41}(3-4), 561-575. \doi{10.1016/S0167-9473(02)00163-9}
#' (the iteration budget behind \code{max_iter}).
#'
#' Bakk, Z., & Kuha, J. (2018). Two-step estimation of models between latent
#' classes and external variables. \emph{Psychometrika}, \emph{83}(4),
#' 871-892. \doi{10.1007/s11336-017-9592-7} (the estimator behind
#' \code{n_steps = 2}).
#'
#' Hipp, J. R., & Bauer, D. J. (2006). Local solutions in the estimation of
#' growth mixture models. \emph{Psychological Methods}, \emph{11}(1), 36-53.
#' \doi{10.1037/1082-989X.11.1.36} (the replication rates behind
#' \code{n_init}).
#'
#' Shireman, E., Steinley, D., & Brusco, M. J. (2017). Examining the effect of
#' initialization strategies on the performance of Gaussian mixture modeling.
#' \emph{Behavior Research Methods}, \emph{49}(1), 282-293.
#' \doi{10.3758/s13428-015-0697-6}
#'
#' Collins, L. M., & Lanza, S. T. (2010). \emph{Latent Class and Latent
#' Transition Analysis: With Applications in the Social, Behavioral, and Health
#' Sciences}. Wiley.
#'
#' Masyn, K. E. (2013). Latent class analysis and finite mixture modeling. In
#' T. D. Little (Ed.), \emph{The Oxford Handbook of Quantitative Methods}
#' (Vol. 2, pp. 551-611). Oxford University Press.
#'
#' Lubke, G. H., & Muthen, B. (2005). Investigating population heterogeneity
#' with factor mixture models. \emph{Psychological Methods}, \emph{10}(1),
#' 21-39. \doi{10.1037/1082-989X.10.1.21} (the model behind \code{factors}).
#'
#' Dayton, C. M., & Macready, G. B. (2002). Use of categorical and
#' continuous covariates in latent class analysis. In J. A. Hagenaars &
#' A. L. McCutcheon (Eds.), \emph{Applied Latent Class Analysis} (pp.
#' 213-233). Cambridge University Press (multiple-group scaling models
#' through \code{constraints} with \code{group}).
#'
#' Vermunt, J. K., & Magidson, J. (2002). Latent class cluster analysis. In
#' J. A. Hagenaars & A. L. McCutcheon (Eds.), \emph{Applied Latent Class
#' Analysis} (pp. 89-106). Cambridge University Press.
#'
#' Vermunt, J. K., & Magidson, J. (2021). How to perform three-step latent
#' class analysis in the presence of measurement non-invariance or differential
#' item functioning. \emph{Structural Equation Modeling}, \emph{28}(3),
#' 356–364. \doi{10.1080/10705511.2020.1818084} (the three-step on a
#' multiple-group fit).
#'
#' Galindo Garre, F., & Vermunt, J. K. (2006). Avoiding boundary estimates in
#' latent class analysis by Bayesian posterior mode estimation.
#' \emph{Behaviormetrika}, \emph{33}(1), 43-59. \doi{10.2333/bhmk.33.43}
#' (the priors behind \code{bayes_constants}).
#'
#' Chen, J., Tan, X., & Zhang, R. (2008). Inference for normal mixtures in mean
#' and variance. \emph{Statistica Sinica}, \emph{18}(2), 443-465
#' (the penalty behind \code{bayes_constants$variances}).
#'
#' Day, N. E. (1969). Estimating the components of a mixture of normal
#' distributions. \emph{Biometrika}, \emph{56}(3), 463-474
#' (the unbounded likelihood behind the \code{variances_equal} default).
#'
#' Hathaway, R. J. (1985). A constrained formulation of maximum-likelihood
#' estimation for normal mixture distributions. \emph{The Annals of
#' Statistics}, \emph{13}(2), 795-800 (consistency of the constrained
#' estimator).
#'
#' Bauer, D. J., & Curran, P. J. (2003). Distributional assumptions of growth
#' mixture models: Implications for overextraction of latent trajectory
#' classes. \emph{Psychological Methods}, \emph{8}(3), 338-363.
#' \doi{10.1037/1082-989X.8.3.338}
#'
#' Kiefer, J., & Wolfowitz, J. (1956). Consistency of the maximum likelihood
#' estimator in the presence of infinitely many incidental parameters.
#' \emph{The Annals of Mathematical Statistics}, \emph{27}(4), 887-906.
#'
#' McLachlan, G. J., & Peel, D. (2000). \emph{Finite Mixture Models}. Wiley
#' (on the unbounded likelihood and spurious solutions).
#'
#' Olivera-Aguilar, M., & Rikoon, S. H. (2018). Assessing measurement invariance
#' in multiple-group latent profile analysis. \emph{Structural Equation
#' Modeling}, \emph{25}(3), 439-452. \doi{10.1080/10705511.2017.1408015}
#'
#' @examples
#' set.seed(1)
#' X <- matrix(rbinom(500, 1, 0.5), nrow = 100)
#' fit <- fit_mixture(X, n_classes = 2, measurement = "binary")
#'
#' \dontrun{
#' # Class membership predicted by a covariate (3-step, ML by default)
#' fit_mixture(X, n_classes = 2, measurement = "binary", predictors = age)
#'
#' # Distal outcome with a class-specific covariate slope
#' fit_mixture(X, n_classes = 2, measurement = "binary", outcome = bmi,
#'             outcome_covariates = age, slopes = "class_specific")
#'
#' # Class moderates level-of-care while age and gender are only adjusted
#' # for: a mix of "class_specific" and "pooled" in one model.
#' fit_mixture(X, n_classes = 4, measurement = "binary", outcome = cannabis_days,
#'             outcome_covariates = data.frame(loc1, loc2, loc3, age, gender),
#'             slopes = c("loc1", "loc2", "loc3"))
#'
#' # Mixed-type indicators
#' fit_mixture(items, n_classes = 3,
#'             measurement = list(binary = 1:5, continuous = 6:8))
#' }
#'
#' @export
fit_mixture <- function(indicators = NULL,
                        n_classes = 2,
                        measurement,
                        predictors = NULL,
                        data = NULL,
                        outcome = NULL,
                        outcome_covariates = NULL,
                        outcome_type = c("auto", "continuous", "categorical"),
                        slopes = "pooled",
                        outcome_variances = c("equal", "class_specific"),
                        group = NULL,
                        group_effects = c("both", "measurement", "prevalence", "none"),
                        group_invariant_items = NULL,
                        group_invariant_params = NULL,
                        group_prevalence_equal = NULL,
                        predictors_items = NULL,
                        predictors_items_by_class = NULL,
                        start_from = NULL,
                        target_class = NULL,
                        refine_from = NULL,
                        variances_equal = NULL,
                        constraints = NULL,
                        n_steps = 1,
                        correction = "none",
                        assignment = c("proportional", "modal"),
                        n_init = 20,
                        max_iter = 1000,
                        random_state = NULL,
                        order_by_size = TRUE,
                        weights = NULL,
                        weight_type = c("sampling", "frequency"),
                        strata = NULL,
                        cluster = NULL,
                        refine = TRUE,
                        bayes_constants = NULL,
                        se = c("corrected", "robust", "hessian"),
                        n_cores = .default_n_cores(),
                        missing_predictors = c("listwise", "mean", "fiml"),
                        X = NULL, Y = NULL, n_components = NULL, structural = NULL,
                        ...,
                        # After `...`, so they match by full name only: the
                        # growth wrappers pass `residual =` through here,
                        # which would otherwise partially match.
                        residual_covariances = NULL,
                        covariances_equal = NULL,
                        residual_associations = NULL,
                        associations_equal = TRUE,
                        factors = NULL,
                        intercepts_equal = TRUE,
                        factor_variances_equal = TRUE,
                        loadings_equal = TRUE,
                        located = FALSE,
                        class_scores = NULL) {

  se_set        <- !missing(se)
  se            <- match.arg(se)
  missing_predictors <- match.arg(missing_predictors)
  assignment    <- match.arg(assignment)
  se            <- .route_design_se(se, .has_design(strata, cluster, weights,
                                                    match.arg(weight_type)))
  outcome_type  <- match.arg(outcome_type)
  outcome_variances <- match.arg(outcome_variances)
  group_effects <- match.arg(group_effects)
  weight_type   <- match.arg(weight_type)
  steps_set     <- !missing(n_steps)
  corr_set      <- !missing(correction)
  n_init_set    <- !missing(n_init)
  measurement_missing <- missing(measurement)

  # Capture the unevaluated expressions the user supplied so that a single
  # covariate passed as a bare vector (e.g. data$age or data[, "age"]) can be
  # given an informative name; see .as_named_covariates() below.
  predictors_expr <- substitute(predictors)
  outcome_cov_expr <- substitute(outcome_covariates)

  # --- Legacy interface bridge ------------------------------------------------
  legacy <- !is.null(X) || !is.null(Y) || !is.null(n_components) ||
    !is.null(structural)
  if (!is.null(X) && is.null(indicators)) indicators <- X
  if (!is.null(n_components))              n_classes  <- n_components

  # Checked here rather than in the signature: there is no default, because the
  # storage mode of a column does not determine its measurement model. Comes
  # before the legacy bridge below, which would otherwise pass the missing
  # argument straight through to the engine's own "binary" default.
  if (measurement_missing) .require_measurement(indicators)

  # A continuous measurement model defaults to the homoscedastic
  # parameterisation (Day 1969; Hathaway 1985: the unrestricted likelihood is
  # unbounded, so only the constrained problem has an MLE). Resolved here rather
  # than in the signature because the gate below rejects
  # `variances_equal = TRUE` for any other measurement type, and a bare TRUE
  # default would fire it on every categorical fit. An explicit TRUE still
  # reaches the gate and is still rejected; only the unset case is resolved from
  # the descriptor. `gaussian_model()`'s own default deliberately stays FALSE:
  # it is reached by the growth, time-block and group-block paths as well, and
  # flipping it there would silently change LCGA, GMM and RMLCA. Only the
  # user-facing entry points resolve the default.
  #
  # This must stay above the legacy bridge below. `variances_equal` is a named
  # formal, so it is not carried in `...`, and a legacy call that omitted it
  # used to reach the engine with no value at all: the same model spelled with
  # `n_components` and with `n_classes` then disagreed on whether the class
  # variances were held equal.
  #
  # A mixed model reads it for its continuous block: through the residual
  # covariances where it has them (R/lpa_covariances.R), and otherwise as
  # that block's own constraint (below, after .normalize_measurement()). Its
  # default is the same homoscedastic one, for the same reason: the
  # categorical items beside the block do not bound the normal likelihood.
  cont_types <- c("continuous", "continuous_nan", "gaussian_diag",
                  "gaussian_diag_nan")
  mixed_cont <- is.list(measurement) && any(names(measurement) %in% cont_types)
  # A repeated-measures model (fit_rmlca()) arrives as "time_blocks" with its
  # occasions' own type in `sub_model`; continuous occasions take the flag.
  # Its unset default stays FALSE, as gaussian_model()'s note above says.
  sub_cont <- identical(measurement, "time_blocks") &&
    is.character(sub_md <- list(...)$sub_model) && length(sub_md) == 1L &&
    sub_md %in% cont_types
  if (is.null(variances_equal))
    variances_equal <- mixed_cont ||
      (is.character(measurement) && length(measurement) == 1L &&
         measurement %in% cont_types)
  if (isTRUE(variances_equal) && !mixed_cont && !sub_cont &&
      !(is.character(measurement) && length(measurement) == 1L &&
        measurement %in% cont_types))
    stop("`variances_equal` holds the variances of continuous indicators ",
         "equal across classes; it has no meaning for `measurement = ",
         paste(deparse(measurement), collapse = " "),
         "`, which has none.", call. = FALSE)

  # A latent profile model with residual covariances is the structured-normal
  # emission with an identity design and no random effect (R/lpa_covariances.R).
  lpa_cov <- NULL
  if (!is.null(covariances_equal) && is.null(residual_covariances))
    stop("`covariances_equal` says how the residual covariances are shared ",
         "by the classes; name them with `residual_covariances` first.",
         call. = FALSE)
  if (!is.null(residual_covariances)) {
    lpa_cov <- .lpa_cov_setup(
      residual_covariances, covariances_equal, variances_equal, measurement,
      indicators,
      list(`the legacy X/n_components interface` = legacy,
           group_prevalence_equal = !is.null(group_prevalence_equal),
           predictors_items = !is.null(predictors_items),
           start_from = !is.null(start_from),
           refine_from = !is.null(refine_from),
           `\`group\` with a mixed measurement` = is.list(measurement) &&
             !is.null(group)))
    if (is.null(lpa_cov$block)) measurement <- "structured_normal"
    variances_equal <- FALSE
  }

  # A factor mixture is the structured-normal emission with estimated
  # loadings (R/factor_mixture.R).
  fmm <- NULL
  if (is.null(factors) && (!missing(intercepts_equal) ||
                           !missing(factor_variances_equal) ||
                           !missing(loadings_equal)))
    stop("`intercepts_equal`, `factor_variances_equal` and `loadings_equal` ",
         "describe a factor mixture; name its factors with `factors` first.",
         call. = FALSE)
  if (!is.null(factors)) {
    if (!is.null(residual_covariances))
      stop("`factors` is not available yet together with ",
           "`residual_covariances`.", call. = FALSE)
    fmm <- .fmm_setup(
      factors, intercepts_equal, factor_variances_equal, variances_equal,
      measurement, indicators,
      list(`the legacy X/n_components interface` = legacy,
           predictors_items = !is.null(predictors_items),
           start_from = !is.null(start_from),
           refine_from = !is.null(refine_from)),
      loadings_equal = loadings_equal)
    measurement <- "structured_normal"
    variances_equal <- FALSE
  }

  # A multiple-group fit takes the table on binary, nominal and continuous
  # items, its
  # rows naming a `group`, plus rows that fix a class's size in a group
  # (R/group_constraints.R, R/group_prevalence.R).
  cons_prev <- NULL
  if (!is.null(constraints) && !is.null(group) && is.null(factors)) {
    why <- c("a mixed `measurement`" = is.list(measurement),
             "`residual_covariances`" = !is.null(lpa_cov),
             "`residual_associations`" = !is.null(residual_associations),
             "`located = TRUE`" = isTRUE(located),
             "this `measurement`" = !(is.character(measurement) &&
               length(measurement) == 1L &&
               measurement %in% .group_cons_measurements))
    if (any(why))
      stop("`constraints` together with `group` covers binary, nominal ",
           "(categorical), continuous and count items so far; it is ",
           "not available yet with ",
           paste(names(why)[why], collapse = ", "), ".", call. = FALSE)
    sp <- .group_cons_split(constraints)
    constraints <- sp$items
    cons_prev   <- sp$prev
  }
  if (!is.null(constraints) && (!is.null(predictors_items) ||
                                 !is.null(start_from) || !is.null(refine_from)))
    stop("`constraints` is not available yet together with ",
         "`predictors_items`, `start_from` or `refine_from`.", call. = FALSE)
  if (!is.null(cons_prev) && (!is.null(predictors_items) ||
                               !is.null(start_from) || !is.null(refine_from)))
    stop("`constraints` is not available yet together with ",
         "`predictors_items`, `start_from` or `refine_from`.", call. = FALSE)

  if (legacy) {
    message("Note: `X`, `Y`, `n_components`, and `structural` are the legacy ",
            "interface. The current arguments are `indicators`, `n_classes`, ",
            "`predictors`, and `outcome` / `outcome_covariates`.")
    legacy_fit <- fit_mixture_internal(
      X = indicators, Y = Y, n_components = n_classes,
      measurement = measurement, structural = structural,
      n_steps = n_steps, correction = correction, assignment = assignment,
      n_init = n_init,
      max_iter = max_iter, random_state = random_state,
      order_by_size = order_by_size, weights = weights,
      weight_type = weight_type,
      strata = strata, cluster = cluster, refine = refine,
      bayes_constants = bayes_constants, se = se, n_cores = n_cores,
      missing_predictors = missing_predictors,
      variances_equal = isTRUE(variances_equal),
      constraints = constraints, ...)
    legacy_fit[["pattern_table"]] <- NULL
    return(legacy_fit)
  }

  if (is.null(indicators))
    stop("`indicators` is required: the matrix of measurement items that ",
         "define the latent classes.", call. = FALSE)

  # Class predictors and a distal outcome together: one model in one step
  # (a nested class regression + outcome, R/nested.R), or stepwise through
  # add_outcome(fit, outcome, predictors = ).
  joint_onestep <- !is.null(predictors) && !is.null(outcome)
  if (joint_onestep && !(steps_set && identical(as.integer(n_steps), 1L)))
    stop("`predictors` and `outcome` together are estimated in one step: pass ",
         "`n_steps = 1`. To estimate them stepwise instead, fit the ",
         "unconditional model and call add_outcome(fit, outcome, predictors = ) ",
         "on it.", call. = FALSE)
  # A group that predicts the classes is a class predictor too: beside an
  # outcome, in one step, its dummies join the nested model's class
  # regression after the user's own predictors, as add_outcome() puts them
  # on a group fit (.add_joint_outcome(group_Z =)).
  group_in_class <- !is.null(group) &&
    group_effects %in% c("both", "prevalence")
  if (!joint_onestep && group_in_class && !is.null(outcome) && steps_set &&
      identical(as.integer(n_steps), 1L))
    joint_onestep <- TRUE
  if (joint_onestep) {
    why <- c("`predictors_items`" = !is.null(predictors_items),
             "`group_prevalence_equal`" = group_in_class &&
               !is.null(group_prevalence_equal),
             "`prevalence` rows in `constraints`" = group_in_class &&
               !is.null(cons_prev),
             "`target_class` and `group`" = !is.null(target_class) &&
               !is.null(group))
    if (any(why))
      stop("A one-step model with a class regression and an `outcome` is not ",
           "available yet with ", paste(names(why)[why], collapse = ", "),
           ". Fit the measurement model and use add_outcome(fit, outcome, ",
           "predictors = ) on it.", call. = FALSE)
  }
  if (!is.null(outcome_covariates) && is.null(outcome))
    stop("`outcome_covariates` requires an `outcome`.", call. = FALSE)
  if (group_in_class && !is.null(outcome) && !joint_onestep)
    stop("A distal outcome on a multiple-group fit whose group predicts the ",
         "classes is added in step 3: fit the model with `group` first, then ",
         "call add_outcome(fit, outcome) on it. Pass `n_steps = 1` to ",
         "estimate everything in one step instead.", call. = FALSE)

  if (!is.null(group_invariant_params) &&
      !group_effects %in% c("both", "measurement"))
    stop("`group_invariant_params` constrains the measurement model across ",
         "groups, which only `group_effects = \"both\"` or \"measurement\" ",
         "frees in the first place.", call. = FALSE)

  if (!is.null(start_from) && is.null(group_prevalence_equal) &&
      is.null(target_class))
    stop("`start_from` is available only alongside `group_prevalence_equal` ",
         "or `target_class`. Those restrictions name a class, so they need an ",
         "anchored fit; an ordinary fit should search from random starts.",
         call. = FALSE)

  if (!is.null(group_prevalence_equal)) {
    if (!group_effects %in% c("both", "prevalence"))
      stop("`group_prevalence_equal` constrains the prevalence effect, ",
           "which only `group_effects = \"both\"` or \"prevalence\" frees ",
           "in the first place.", call. = FALSE)
    if (!is.null(predictors))
      stop("`group_prevalence_equal` fits per-group class probabilities ",
           "directly and has no slot for additional `predictors`. Fit the ",
           "unconstrained model with `predictors` and use add_covariates() ",
           "afterwards instead.", call. = FALSE)
  }
  # A class's size fixed in a group (`parameter = "prevalence"` rows): the
  # per-group class probabilities of R/group_prevalence.R, with those cells
  # held.
  if (!is.null(cons_prev)) {
    if (!group_effects %in% c("both", "prevalence"))
      stop("A `prevalence` row fixes a class's size in one group, which needs ",
           "class sizes that differ by group: `group_effects = \"both\"` or ",
           "\"prevalence\".", call. = FALSE)
    if (!is.null(predictors) || !is.null(group_prevalence_equal))
      stop("`prevalence` rows in `constraints` are not available yet together ",
           "with `predictors` or `group_prevalence_equal`.", call. = FALSE)
  }

  # --- Measurement model (single-type or mixed) -------------------------------
  mm                 <- .normalize_measurement(measurement, indicators)
  # `variances_equal` in a mixed model holds its continuous block's variances
  # equal across classes, the block's own constraint (gaussian_model()); the
  # packing, scores and SEs of a mixed model already read it block by block.
  if (mixed_cont && isTRUE(variances_equal) && is.null(lpa_cov))
    for (key in names(mm$descriptor))
      if (mm$descriptor[[key]]$model %in% cont_types)
        mm$descriptor[[key]]$variances_equal <- TRUE
  # Residual covariances in a mixed model: the continuous block becomes the
  # structured-normal sub-model, over its own columns (R/lpa_covariances.R).
  if (!is.null(lpa_cov$block))
    mm$descriptor[[lpa_cov$block]] <- c(
      list(model = "structured_normal",
           n_columns = mm$descriptor[[lpa_cov$block]]$n_columns),
      lpa_cov$args)
  X_use              <- mm$indicators
  measurement_engine <- mm$descriptor
  cat_args           <- .categorical_engine_args(mm, list(...))
  # Categorical items with residual associations: one emission carries every
  # item, a lone item as a table of one (R/categorical_associations.R).
  ca <- NULL
  if (!missing(associations_equal) && is.null(residual_associations))
    stop("`associations_equal` says how the residual associations are ",
         "shared by the classes; name them with `residual_associations` ",
         "first.", call. = FALSE)
  if (!is.null(residual_associations)) {
    ca <- .ca_setup(
      residual_associations, associations_equal, measurement, X_use, mm$cats,
      list(`the legacy X/n_components interface` = legacy,
           `\`residual_covariances\`` = !is.null(residual_covariances),
           `\`factors\`` = !is.null(factors),
           `\`predictors_items\`` = !is.null(predictors_items),
           `\`start_from\`` = !is.null(start_from),
           `\`refine_from\`` = !is.null(refine_from),
           `\`target_class\`` = !is.null(target_class),
           `\`group\` with a mixed \`measurement\`` = is.list(measurement) &&
             !is.null(group) && group_effects %in% c("both", "measurement"),
           `\`constraints\` with a mixed \`measurement\`` = is.list(measurement) &&
             !is.null(constraints)))
    if (is.null(ca$block)) {
      measurement_engine <- "cat_assoc"
      cat_args <- ca$args
    } else {
      # A mixed model: the categorical block becomes this emission.
      mm$descriptor[[ca$block]] <- c(
        list(model = "cat_assoc",
             n_columns = mm$descriptor[[ca$block]]$n_columns), ca$args)
      measurement_engine <- mm$descriptor
    }
  }
  # Located (ordered) latent classes: one emission carries every item, the
  # classes at fixed scores on one dimension (R/located.R). Its constraint
  # table names intercepts and slopes, so it is read there, not by
  # R/constraints.R.
  if (!is.null(class_scores) && !isTRUE(located))
    stop("`class_scores` places the classes of a located model; add ",
         "`located = TRUE`.", call. = FALSE)
  if (isTRUE(located)) {
    loc <- .loc_setup(
      measurement, X_use, mm, n_classes, class_scores, constraints,
      list(`the legacy X/n_components interface` = legacy,
           `\`group\`` = !is.null(group),
           `\`residual_associations\`` = !is.null(residual_associations),
           `\`residual_covariances\`` = !is.null(residual_covariances),
           `\`factors\`` = !is.null(factors),
           `\`predictors_items\`` = !is.null(predictors_items),
           `\`start_from\`` = !is.null(start_from),
           `\`refine_from\`` = !is.null(refine_from),
           `\`target_class\`` = !is.null(target_class)))
    measurement_engine <- "located"
    cat_args    <- loc$args
    constraints <- NULL
  }
  group_measurement  <- !is.null(group) &&
    group_effects %in% c("both", "measurement")
  # A multiple-group measurement model reports its empty categories below,
  # group by group, alongside the ones nobody used anywhere.
  if (!group_measurement)
    .warn_empty_categories(mm$empty, colnames(X_use))

  # --- Grouping variable: measurement effect (multiple-group model) ----------
  # Reuses the time-blocks trick across a group axis instead of a time axis
  # (R/group_blocks.R): each group gets its own copy of the item block, and a
  # case's other-group blocks are structurally missing, which FIML already
  # handles correctly. The prevalence effect is handled below, alongside
  # `predictors`, since both use the same class-membership regression.
  group_info       <- NULL
  group_extra_args <- list()
  group_warm_start <- NULL
  # The indicator matrix as the user supplied it, kept because
  # .pad_group_blocks() below replaces X_use with a matrix that is two-thirds
  # structurally empty by construction. Everything reported about *missing data*
  # has to describe this one. See .fix_group_block_reporting().
  X_unpadded <- X_use
  group_cons_pc <- NULL
  if (!is.null(group)) {
    group_info <- .lta_group_design(group, nrow(X_use))
    # With the measurement model shared by the groups a row names no group.
    if (!group_effects %in% c("both", "measurement") && !is.null(constraints) &&
        "group" %in% names(constraints) && any(!is.na(constraints$group)))
      stop(sprintf(paste0("Under `group_effects = \"%s\"` the item parameters ",
                          "are the same in every group, so a row of ",
                          "`constraints` names no `group`: drop that column ",
                          "or set it to NA."), group_effects), call. = FALSE)
    if (!group_effects %in% c("both", "measurement") && !is.null(constraints) &&
        "group" %in% names(constraints))
      constraints$group <- NULL

    if (group_effects %in% c("both", "measurement") && !is.null(lpa_cov)) {
      # Residual covariances: one structured-normal emission on the padded
      # data, the cells held equal across groups tied (R/lpa_covariances.R).
      gs <- .lpa_cov_group_setup(lpa_cov, X_use, group_info$factor,
                                 group_invariant_items, group_invariant_params,
                                 weights, n_classes)
      G  <- nlevels(group_info$factor)
      .cov_sub_fit <- function(rows, args) {
        out <- try(suppressWarnings(suppressMessages(do.call(
          fit_mixture_internal, c(list(
            X = if (is.null(rows)) X_use else X_use[rows, , drop = FALSE],
            Y = NULL, n_components = n_classes,
            measurement = "structured_normal", structural = NULL,
            n_steps = 1, correction = "none", n_init = n_init,
            max_iter = max_iter, random_state = random_state,
            order_by_size = order_by_size,
            weights = if (is.null(rows)) weights else weights[rows],
            weight_type = weight_type,
            strata  = if (is.null(rows)) strata  else strata[rows],
            cluster = if (is.null(rows)) cluster else cluster[rows],
            refine = refine, bayes_constants = bayes_constants, se = se,
            n_cores = n_cores, variances_equal = FALSE), args)))),
          silent = TRUE)
        if (inherits(out, "try-error")) NULL else out
      }
      # The pooled fit would only be the reference the groups' classes are
      # matched to: the warm start puts each group's own fit in its columns
      # and levels the cells held equal across groups (.lpa_cov_group_warm(),
      # R/lpa_covariances.R). The first group's own fit serves, at a fraction
      # of the cost (7 of a 30,000-case configural fit's 63 seconds, RECORDS
      # "0.8-A23 slice 2, item 5"); the pooled fit only stands in when that
      # group is too small to fit on its own.
      g_idx <- as.integer(group_info$factor)
      group_fit <- function(g) {
        rows <- which(g_idx == g)
        if (length(rows) < 2L * n_classes) return(NULL)
        .cov_sub_fit(rows, gs$spec$group_args)
      }
      first <- if (is.null(start_from)) group_fit(1L)
      pooled_fit <- if (is.null(start_from))
        first %||% .cov_sub_fit(NULL, lpa_cov$args)
      if (!is.null(pooled_fit)) {
        group_mms <- lapply(seq_len(G), function(g) {
          one <- if (g == 1L) first else group_fit(g)
          if (is.null(one)) NULL else one$mm
        })
        group_warm_start <- .lpa_cov_group_warm(pooled_fit, group_mms, G,
                                                gs$spec$groups$J,
                                                gs$spec$groups$P)
      }
      X_use   <- gs$X
      lpa_cov <- gs$spec
    } else if (group_effects %in% c("both", "measurement") && !is.null(fmm)) {
      # A factor mixture: one structured-normal emission on the padded data,
      # each group with its own copy of the factors (R/factor_mixture.R).
      fmm$args0 <- fmm$args
      gs    <- .fmm_group_setup(fmm, X_use, group_info$factor,
                                group_invariant_params, group_invariant_items,
                                weights, n_classes)
      # Warm start: each group's own factor mixture (the A11 lesson, as the
      # multiple-group profile models): the configural model is these side by
      # side, and the invariant ones start from them levelled.
      if (is.null(start_from)) {
        g_idx <- as.integer(group_info$factor); G <- nlevels(group_info$factor)
        group_fits <- lapply(seq_len(G), function(g) {
          rows <- which(g_idx == g)
          if (length(rows) < 2L * n_classes) return(NULL)
          out <- try(suppressWarnings(suppressMessages(do.call(
            fit_mixture_internal, c(list(
              X = X_use[rows, , drop = FALSE], Y = NULL,
              n_components = n_classes, measurement = "structured_normal",
              structural = NULL, n_steps = 1, correction = "none",
              n_init = n_init, max_iter = max_iter,
              random_state = random_state, order_by_size = order_by_size,
              weights = weights[rows], weight_type = weight_type,
              strata = strata[rows], cluster = cluster[rows], refine = refine,
              bayes_constants = bayes_constants, se = se, n_cores = n_cores,
              variances_equal = FALSE), gs$fmm$group_args)))), silent = TRUE)
          if (inherits(out, "try-error")) NULL else out
        })
        group_warm_start <- .fmm_group_warm(group_fits, G,
                                            gs$fmm$spec$groups$J,
                                            gs$fmm$spec$groups$Fn)
      }
      X_use <- gs$X
      fmm   <- gs$fmm
    } else if (group_effects %in% c("both", "measurement") && !is.null(ca)) {
      # Residual associations: one emission on the padded data, the cells held
      # equal across groups tied (R/categorical_associations.R).
      gs <- .ca_group_setup(ca, X_use, group_info$factor, group_invariant_items,
                            group_invariant_params, n_classes)
      G  <- nlevels(group_info$factor)
      .ca_sub_fit <- function(rows, args) {
        out <- try(suppressWarnings(suppressMessages(do.call(
          fit_mixture_internal, c(list(
            X = if (is.null(rows)) X_use else X_use[rows, , drop = FALSE],
            Y = NULL, n_components = n_classes, measurement = "cat_assoc",
            structural = NULL, n_steps = 1, correction = "none",
            n_init = n_init, max_iter = max_iter, random_state = random_state,
            order_by_size = order_by_size,
            weights = if (is.null(rows)) weights else weights[rows],
            weight_type = weight_type,
            strata  = if (is.null(rows)) strata  else strata[rows],
            cluster = if (is.null(rows)) cluster else cluster[rows],
            refine = refine, bayes_constants = bayes_constants, se = se,
            n_cores = n_cores), args)))), silent = TRUE)
        if (inherits(out, "try-error")) NULL else out
      }
      if (is.null(start_from)) {
        pooled_fit <- .ca_sub_fit(NULL, ca$args)
        # Held equal in everything, the pooled fit is already the start; each
        # group's own fit is wanted only where something varies by group.
        full <- setequal(gs$spec$groups$invariant_params,
                         c("probabilities", "associations"))
        if (!is.null(pooled_fit)) {
          g_idx <- as.integer(group_info$factor)
          group_mms <- lapply(seq_len(G), function(g) {
            rows <- which(g_idx == g)
            if (full || length(rows) < 2L * n_classes) return(NULL)
            one <- .ca_sub_fit(rows, gs$spec$group_args)
            if (is.null(one)) NULL else one$mm
          })
          group_warm_start <- .ca_group_warm(pooled_fit, group_mms, G,
                                             gs$spec$groups$n_comp)
        }
      }
      X_use    <- gs$X
      ca       <- gs$spec
      cat_args <- ca$args
    } else if (group_effects %in% c("both", "measurement") &&
               !is.null(constraints)) {
      # A constraint table: one emission on the padded data, its rows on each
      # group's copies of the items (R/group_constraints.R). The search runs
      # on the constraint surface from random starts.
      if (!is.null(group_invariant_params))
        stop("`group_invariant_params` is not available with `constraints`: ",
             "hold items equal across groups with `group_invariant_items`, ",
             "or tie single parameters with rows of the table.",
             call. = FALSE)
      item_names <- colnames(X_use) %||% paste0("Item", seq_len(ncol(X_use)))
      inv <- if (is.null(group_invariant_items)) character(0) else
        item_names[.resolve_invariance("partial", group_invariant_items,
                                       item_names, measurement)$invariant_items]
      G  <- nlevels(group_info$factor)
      gc <- .group_cons_setup(constraints, X_use, group_info$factor, inv,
                              n_classes, cats = cat_args$cats,
                              params = .group_cons_item_params(measurement))
      # Warm start: each group fitted alone under its own rows of the table
      # (R/group_constraints.R), side by side as one extra start beside the
      # random ones. A table that ties nothing across groups is separable, and
      # its optimum is then exactly the groups' optima side by side.
      g_idx <- as.integer(group_info$factor)
      group_mms <- lapply(seq_len(G), function(g) {
        rows <- which(g_idx == g)
        if (length(rows) < 2L * n_classes) return(NULL)
        args <- c(list(X = X_use[rows, , drop = FALSE], Y = NULL,
                       n_components = n_classes,
                       measurement = measurement_engine, structural = NULL,
                       n_steps = 1, correction = "none", n_init = n_init,
                       max_iter = max_iter, random_state = random_state,
                       order_by_size = FALSE, weights = weights[rows],
                       weight_type = weight_type, strata = strata[rows],
                       cluster = cluster[rows], refine = refine,
                       bayes_constants = bayes_constants, se = se,
                       n_cores = n_cores,
                       constraints = .group_cons_sub_table(
                         constraints, g, levels(group_info$factor)),
                       prior_centre = list(X = X_use, weights = weights,
                                           scale = 1 / G)),
                  cat_args, list(...))
        out <- try(suppressWarnings(suppressMessages(
          do.call(fit_mixture_internal, args))), silent = TRUE)
        if (inherits(out, "try-error")) NULL
        else list(mm = out$mm, weights = out$weights, n = length(rows))
      })
      # A row naming one group makes the class ordering within groups part of
      # the model, so the warm start brings its reordered variants along.
      by_group <- is.data.frame(constraints) && "group" %in% names(constraints) &&
        any(!is.na(constraints$group))
      group_warm_start <- .group_cons_warm(group_mms, G, ncol(X_use),
                                           .group_cons_pinned(constraints,
                                             n_classes, levels(group_info$factor)),
                                           reorder = by_group)
      X_use       <- gc$X
      constraints <- gc$constraints
      if (!is.null(cat_args$cats)) cat_args$cats <- rep(cat_args$cats, G)
      group_cons_pc <- list(X = X_unpadded, weights = weights, scale = 1 / G,
                            rep = G)
    } else if (group_effects %in% c("both", "measurement")) {
      # Warm start (see R/group_blocks.R). The pooled measurement model is fitted
      # first, on the unpadded data, and replicated into every group block as one
      # extra restart of the group-varying search. It is the same model the
      # invariance test compares against, so this is what makes the comparison a
      # test rather than a lower bound. Fitted before X_use is padded and
      # `measurement_engine` is overwritten below, since both are needed as they
      # stand here. Each sub-search runs its starts on the caller's `n_cores`:
      # on one core the three of them were 12 of a 50-start configural fit's 18
      # seconds at n = 1,000, and a start's result does not depend on the
      # worker that runs it.
      .sub_fit <- function(rows) {
        # One group's fit takes the configural model's own prior: 1 / G of
        # its strength, centred on every group's data. The configural model
        # is separable by group, so its optimum is then the groups' optima
        # side by side (0.8-A11; .group_prior_centre(), R/group_blocks.R).
        # Under `group_invariant_params` the blocks keep a per-group prior
        # (the ECM path), which is what the old start already matched.
        pc <- if (!is.null(rows) && is.null(group_invariant_params))
          list(X = X_use, weights = weights,
               scale = 1 / nlevels(group_info$factor))
        args <- c(list(X = if (is.null(rows)) X_use else X_use[rows, , drop = FALSE],
                       Y = NULL, n_components = n_classes,
                       measurement = measurement_engine, structural = NULL,
                       n_steps = 1, correction = "none", n_init = n_init,
                       max_iter = max_iter, random_state = random_state,
                       order_by_size = order_by_size,
                       weights = if (is.null(rows)) weights else weights[rows],
                       weight_type = weight_type,
                       strata  = if (is.null(rows)) strata  else strata[rows],
                       cluster = if (is.null(rows)) cluster else cluster[rows],
                       refine = refine, bayes_constants = bayes_constants,
                       se = se, n_cores = n_cores,
                       variances_equal = isTRUE(variances_equal),
                       prior_centre = pc),
                  cat_args, list(...))
        out <- try(suppressWarnings(suppressMessages(
          do.call(fit_mixture_internal, args))), silent = TRUE)
        if (inherits(out, "try-error")) NULL else out
      }

      # A `start_from` anchor overrides this warm start entirely, so do not pay
      # for one that is going to be thrown away.
      pooled_fit <- if (is.null(start_from)) .sub_fit(NULL) else NULL
      # A failure here costs the warm start and nothing else: the group model is
      # still fitted from random starts exactly as before.
      if (!is.null(pooled_fit)) {
        g_idx     <- as.integer(group_info$factor)
        group_mms <- lapply(seq_len(nlevels(group_info$factor)), function(g) {
          rows <- which(g_idx == g)
          # A group too small to identify K classes on its own is left to the
          # pooled parameters rather than fitted badly.
          if (length(rows) < 2L * n_classes) return(NULL)
          one <- .sub_fit(rows)
          if (is.null(one)) NULL else .align_to_pooled(one$mm, pooled_fit$mm)
        })
        group_warm_start <- .group_blocks_warm_start(pooled_fit, group_mms)
      }

      item_names <- colnames(X_use) %||% paste0("Item", seq_len(ncol(X_use)))
      grp_spec <- .resolve_invariance(
        if (is.null(group_invariant_items)) "none" else "partial",
        group_invariant_items, item_names, measurement)
      n_groups <- nlevels(group_info$factor)
      X_grp  <- .pad_group_blocks(X_use, group_info$factor)
      # `measurement_engine`, not `measurement`: for a mixed (list) measurement
      # model this has already been normalised into the model/n_columns
      # descriptor .resolve_emission_descriptor()'s list branch expects, and its
      # column order matches X_use/X_grp. The raw user-facing `measurement` (a
      # named list of column selectors) is not that shape, and reaches this
      # error from .resolve_emission_descriptor() if passed directly:
      # `$ operator is invalid for atomic vectors`. Single-type measurement is
      # unaffected, since there `measurement_engine` and `measurement` are the
      # same string.
      engine <- .longitudinal_measurement_spec(measurement_engine, X_grp,
                                               n_items = ncol(X_use),
                                               n_times = n_groups,
                                               declared = mm$declared)
      .warn_empty_categories(engine$empty, item_names,
                             grp_spec$invariant_items,
                             levels(group_info$factor), "group")
      X_use              <- engine$X
      measurement_engine <- "group_blocks"
      group_extra_args <- list(
        n_items          = length(item_names),
        n_groups         = n_groups,
        sub_model        = engine$sub_model,
        invariant_items  = grp_spec$invariant_items,
        invariant_params = group_invariant_params %||% character(0),
        max_val          = engine$max_val,
        cats             = engine$cats
      )
    }
  }

  # --- Structural model -------------------------------------------------------
  structural_engine    <- NULL
  Y_use                <- NULL
  structural_moderated <- integer(0)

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
    structural_engine <- "predict_class"
    Y_use             <- prepare_covariates(
      .as_named_covariates(predictors, predictors_expr, "predictor"))
  }
  if (joint_onestep) {
    # The class regression and the outcome side by side, as the joint step
    # 3 builds them (.joint_outcome_blocks(), R/add_structural.R). The
    # group's dummies sit between the predictors and the outcome: the
    # nested layout reads the class regression's columns first.
    spec <- .build_outcome_spec(outcome, outcome_covariates, outcome_type,
                                slopes, outcome_cov_expr)
    .check_joint_outcome_engine(spec$engine)
    spec <- .apply_outcome_variances(
      spec, if (startsWith(spec$engine, "categorical")) "equal"
            else outcome_variances)
    Gz <- if (group_in_class) group_info$design
    n_pred <- (if (is.null(Y_use)) 0L else ncol(Y_use)) +
      (if (is.null(Gz)) 0L else ncol(Gz))
    structural_engine <- .joint_outcome_blocks(n_pred, list(spec))
    Y_use <- .cbind_covariates(Y_use, Gz, spec$Y)
  } else if (is.null(predictors) && !is.null(outcome)) {
    outcome_spec         <- .build_outcome_spec(outcome, outcome_covariates,
                                                 outcome_type, slopes,
                                                 outcome_cov_expr)
    structural_engine    <- outcome_spec$engine
    Y_use                <- outcome_spec$Y
    structural_moderated <- outcome_spec$moderated
  }

  # --- Grouping variable: prevalence effect -----------------------------------
  # Enters `group` as a class-membership covariate, exactly like `predictors`
  # (and combined with it, if both are given): each group gets its own free
  # prevalences while the measurement model above is whatever the
  # `group_effects` "measurement" branch left it (pooled, unless that branch
  # also ran).
  #
  # `group_prevalence_equal` switches to a different structural engine
  # entirely (R/group_prevalence.R): the ordinary multinomial-logit route
  # above has no way to hold one class's prevalence equal across groups while
  # leaving the others free (a zero coefficient pins a class to the reference
  # group's prevalence, not to a shared one), so this is used **only** when a
  # constraint is actually requested. An unconstrained fit keeps the logit
  # route above unchanged, so no existing fitted value moves and the 3-step
  # path, `ll_knownclass`, `analytical_wald_test()` and `add_covariates()` all
  # keep working exactly as before.
  if (!is.null(group) && (!is.null(group_prevalence_equal) ||
                          !is.null(cons_prev))) {
    n_groups <- nlevels(group_info$factor)
    frozen <- if (is.null(group_prevalence_equal)) integer(0)
              else if (isTRUE(group_prevalence_equal)) seq_len(n_classes)
              else as.integer(group_prevalence_equal)
    if (anyNA(frozen) || any(frozen < 1L | frozen > n_classes))
      stop(sprintf(
        "`group_prevalence_equal` must name class indices between 1 and %d (the number of classes); got: %s.",
        n_classes, paste(group_prevalence_equal, collapse = ", ")), call. = FALSE)

    structural_engine <- "group_prevalence"
    Y_use <- as.integer(group_info$factor)
    group_extra_args <- utils::modifyList(
      group_extra_args, list(n_groups = n_groups, frozen = frozen))
    if (!is.null(cons_prev))
      group_extra_args$fixed <- .group_cons_prev_matrix(
        cons_prev, levels(group_info$factor), n_classes)

    if (!is.null(start_from)) {
      if (!inherits(start_from, "mixture_model"))
        stop("`start_from` must be a model fitted by fit_mixture().",
             call. = FALSE)
      if (!identical(as.integer(start_from$n_components), as.integer(n_classes)))
        stop(sprintf(paste0(
          "`start_from` has %d classes and this fit asks for %d. The anchor ",
          "must be the same model with the constraint lifted."),
          start_from$n_components, n_classes), call. = FALSE)
      if (is.null(start_from$group_info) ||
          !identical(start_from$group_info$levels, group_info$levels))
        stop("`start_from` must be a multiple-group fit on the same `group` ",
             "variable as this one.", call. = FALSE)
      if (n_init_set)
        stop("`start_from` fits from that solution alone and runs no random ",
             "restarts, so `n_init` has nothing to size. Drop it.",
             call. = FALSE)
      group_warm_start <- .group_prevalence_warm_start(start_from)
      n_init <- 0L
    }
  } else if (group_in_class && !joint_onestep) {
    structural_engine <- "predict_class"
    Y_use <- if (is.null(Y_use)) group_info$design
             else .cbind_covariates(Y_use, group_info$design)
  }

  # --- Direct covariate effects on the items (R/categorical_dif.R) ------------
  # They belong to the measurement model, so the fit is one-step: the stepwise
  # default below would estimate the classes without them.
  dif_spec <- NULL
  if (!is.null(predictors_items)) {
    if (!is.null(group))
      stop("`predictors_items` cannot be combined with `group` yet; enter the ",
           "grouping variable in `predictors` and `predictors_items` instead.",
           call. = FALSE)
    if (!is.null(outcome))
      stop("`predictors_items` cannot be combined with `outcome`; fit the ",
           "measurement model first and use add_outcome() on it.",
           call. = FALSE)
    dif_spec <- .dif_spec(predictors_items, predictors_items_by_class, data,
                          X_use, measurement_engine)
    if (!steps_set) { n_steps <- 1L; steps_set <- TRUE }
  } else if (!is.null(predictors_items_by_class)) {
    stop("`predictors_items_by_class` needs `predictors_items`.", call. = FALSE)
  }

  # --- Binomial (target vs the rest) class regression (R/covariate.R) ---------
  if (!is.null(target_class)) {
    tc <- .target_class_setup(target_class, n_classes, predictors, group,
                              predictors_items, constraints, steps_set, n_steps,
                              start_from, n_init_set)
    n_steps <- 1L; steps_set <- TRUE
    if (!is.null(tc)) {
      # Beside an outcome the class regression is the nested model's
      # `predictor` block, which builds itself from its own entry.
      if (is.list(structural_engine))
        structural_engine$predictor$covariate_target <- tc
      else
        group_extra_args <- utils::modifyList(group_extra_args,
                                              list(covariate_target = tc))
      if (!is.null(start_from)) {
        group_warm_start <- .mixture_refine_warm_start(start_from)
        n_init <- 0L
        order_by_size <- FALSE
      }
    }
  }

  # --- Friendly defaults when a structural model is present -------------------
  if (!is.null(structural_engine) && !steps_set) {
    n_steps <- 3L
    # `group` reaches this branch through the prevalence effect above, so a user
    # who asked only for a multiple-group measurement model gets a three-step
    # fit without having asked for one. That changes what metrics$ll is, which
    # is easy to miss inside a loop over models, so say so here rather than
    # leaving it to the documentation.
    group_only <- !is.null(group) && is.null(predictors) && is.null(outcome)
    if (group_only) {
      message(paste("Using 3-step estimation (set `n_steps` to override):",
                    "`group` is being modelled as a predictor of class",
                    "membership, so `metrics$ll` is the structural model's",
                    "log-likelihood and is not comparable with a 1-step fit's.",
                    "For a multiple-group measurement model, pass",
                    "`n_steps = 1` explicitly."))
    } else {
      message("Using 3-step estimation (set `n_steps` to override).")
    }
  }
  if (!is.null(structural_engine) && n_steps == 3L && !corr_set) {
    correction <- if (identical(structural_engine, "predict_class")) "ML"
    else if (startsWith(structural_engine, "categorical")) "ML"
    else "BCH"
    message(sprintf("Using '%s' bias correction (set `correction` to override).",
                    correction))
  }

  # `refine_from` continues a fit that has already searched, so it runs one
  # start and no pool. It is deliberately not routed through the
  # `group_prevalence_equal` gate above: that gate belongs to `start_from`,
  # which replaces a search, and the two arguments answer different questions.
  if (!is.null(refine_from)) {
    if (!is.null(start_from))
      stop("`start_from` replaces a search that has not happened and ",
           "`refine_from` continues one that has, so they cannot be combined.",
           call. = FALSE)
    if (!inherits(refine_from, "mixture_model"))
      stop("`refine_from` must be a model fitted by fit_mixture().",
           call. = FALSE)
    if (!identical(as.integer(refine_from$n_components), as.integer(n_classes)))
      stop(sprintf(paste0(
        "`refine_from` has %d classes and this fit asks for %d. The donor ",
        "must be the same model."), refine_from$n_components, n_classes),
        call. = FALSE)
    if (n_init_set)
      stop("`refine_from` continues that solution alone and runs no random ",
           "restarts, so `n_init` has nothing to size. Drop it.",
           call. = FALSE)
    group_warm_start <- .mixture_refine_warm_start(refine_from)
    n_init <- 0L
  }

  # A multiple-group fit whose group predicts the classes, in steps: step 1
  # regresses the classes on the group, step 3 corrects with a table per group
  # (R/group_step3.R).
  step1_group <- NULL
  if (!is.null(group) && is.null(group_prevalence_equal) &&
      group_effects %in% c("both", "prevalence") && n_steps != 1L) {
    .group_step3_route_check(n_steps, correction, missing_predictors)
    step1_group <- colnames(group_info$design)
  }

  dots <- c(list(...), cat_args,
            list(variances_equal = isTRUE(variances_equal),
                 moderated = structural_moderated,
                 outcome_variances = outcome_variances))
  if (length(group_extra_args)) dots <- utils::modifyList(dots, group_extra_args)
  if (!is.null(lpa_cov) && is.null(lpa_cov$block))
    dots <- utils::modifyList(dots, lpa_cov$args)
  if (!is.null(fmm)) dots[names(fmm$args)] <- fmm$args

  fit <- do.call(fit_mixture_internal, c(list(
    X = X_use, Y = Y_use, n_components = n_classes,
    measurement = measurement_engine, structural = structural_engine,
    n_steps = n_steps, correction = correction, assignment = assignment,
    n_init = n_init,
    max_iter = max_iter, random_state = random_state,
    order_by_size = order_by_size, weights = weights,
    weight_type = weight_type,
    strata = strata, cluster = cluster, refine = refine,
    bayes_constants = bayes_constants, warm_start = group_warm_start,
    dif = dif_spec, n_cores = n_cores,
    se = se, missing_predictors = missing_predictors,
    constraints = constraints, step1_group = step1_group,
    prior_centre = group_cons_pc), dots))

  # One start, and it was not a random one: `n_init` was set to zero above, and
  # a fit reporting "0 requested" would read as a fit that was never asked for
  # anything. The flag records on the object where the solution came from.
  if (!is.null(refine_from)) {
    fit$metrics$n_requested <- 1L
    fit$refined_from <- TRUE
  }

  if (length(mm$recode)) fit$binary_recode <- mm$recode
  # The labels data.matrix() turned into codes, so that predict() codes a new
  # case's factors the same way rather than by whatever levels its data has.
  fit$indicator_levels <- mm$labels

  if (!is.null(group)) {
    fit$group_info    <- group_info
    fit$group_effects <- group_effects
    fit <- .fix_group_block_reporting(fit, X_unpadded, group_info,
                                      padded = !is.null(lpa_cov$groups) ||
                                        !is.null(ca$groups) ||
                                        !is.null(group_cons_pc))
    fit <- .add_knownclass_scale(fit, group_info)
  }

  # Non-convergence used to be near-impossible to hit and was reported only by
  # print(), which a user working from summary() or the coefficients never sees.
  # It became reachable when the emissions L-BFGS does not polish were given a
  # stopping rule tight enough to be trusted: those models genuinely need
  # hundreds of iterations, and the default cap is 1000. Silently returning the
  # iterate EM happened to be on at the cap is the one outcome worth
  # interrupting for, so say it here rather than leaving it to be noticed.
  if (isFALSE(fit$converged)) .warn_non_convergence(max_iter)

  # A model with more parameters than response-pattern cells still returns a
  # determinate answer, because the priors decide what the data cannot, so
  # nothing downstream would reveal that it is not identified.
  negative_df <- .warn_negative_df(fit)
  # The same question for a model whose count looks fine (R/identification.R),
  # silent where the count or a copied class has already said it.
  fit <- .attach_identification(fit, quiet = isTRUE(negative_df) ||
    !is.null(tryCatch(.duplicate_classes(fit), error = function(e) NULL)))
  fit[["pattern_table"]] <- NULL

  # A maximum found by one start out of many is the other outcome worth
  # interrupting for, and it too was reported only by print(). The growth models
  # are the exception: `structured_normal` is fit_gmm()'s call into this
  # wrapper, and at the moment this function returns, fit_gmm() has not yet run
  # its boundary check, so the guard inside .check_replication() would be
  # looking at a flag that is not set yet. fit_gmm() issues the warning itself
  # once it is. A hand-written fit_mixture(measurement = "structured_normal")
  # therefore does not get it; that is the accepted cost of not having two
  # warnings contradict each other.
  if (!is.null(lpa_cov)) {
    fit$residual_covariances <- .lpa_cov_report(
      if (is.null(lpa_cov$block)) fit$mm else fit$mm$models[[lpa_cov$block]],
      lpa_cov)
    if (!is.null(lpa_cov$groups))
      fit$residual_covariances <- .lpa_cov_group_report(fit$residual_covariances,
                                                        lpa_cov$groups)
  }
  if (!is.null(ca)) fit$residual_associations <- .ca_report(
    if (is.null(ca$block)) fit$mm else fit$mm$models[[ca$block]])
  if (!is.null(fmm)) {
    fit$factor_mixture <- .fmm_report(fit$mm, fmm$spec)
    neg <- .fmm_theta_negative(fit$mm, fit$factor_mixture$items)
    if (!is.null(neg))
      warning(.sn_theta_negative_message(neg$cols, neg$values, items = TRUE),
              call. = FALSE)
  }
  if (!((identical(measurement, "structured_normal") && is.null(lpa_cov) &&
         is.null(fmm)) ||
        identical(measurement, "binary_growth")))
    .check_replication(fit)

  # What report_methods() quotes as the line that refits the model. The wrappers
  # that call this function (fit_gmm(), fit_lcga(), fit_rmlca()) overwrite the
  # call with their own, which is the one the user typed.
  fit$call         <- match.call()
  fit$random_state <- random_state
  if (!is.null(outcome)) {
    if (isTRUE(fit$n_steps == 1L)) {
      # A nested model (class regression beside the outcome) keeps the
      # whole model's label at its top (.nested_write_vcov()).
      d <- fit$sm
      if (is.null(d$parameters[["V_method"]]))
        .note_se_not_honoured(se, se_set, "onestep")
      else if (identical(se, "corrected"))
        .note_se_not_honoured(se, se_set, "onestep_corrected")
    } else {
      .note_outcome_se(fit, se, se_set)
    }
  }
  fit
}

#' Print a Brief Summary of a Fitted Mixture Model
#'
#' @description
#' Prints a compact overview of the fitted model including: number of classes,
#' estimation method, convergence status, the fit indices, and estimated class
#' proportions. The indices shown are the same ones
#' \code{\link{compare_mixtures}} tabulates, so one printed model and a table
#' over a range of K can be read together; lower AIC, BIC and SABIC are better.
#' For full parameter tables, use
#' \code{\link{summary.mixture_model}} (structural parameters) or
#' \code{\link{measurement_summary}} (item parameters).
#'
#' @param x A fitted \code{mixture_model} object returned by
#'   \code{\link{fit_mixture}}.
#' @param ... Currently unused. Present for S3 method compatibility.
#'
#' @return Invisibly returns \code{x}. Called for its printed side-effect.
#'
#' @examples
#' set.seed(1)
#' X <- matrix(rbinom(300, 1, 0.5), nrow = 100)
#' fit <- fit_mixture(X, n_components = 2, measurement = "binary")
#' print(fit)
#' # or equivalently:
#' fit
#'
#' @export
print.mixture_model <- function(x, ...) {
  cat("=========================================================\n")
  cat("                  LATENT MIXTURE MODEL                   \n")
  cat("=========================================================\n")
  cat(sprintf("Classes Estimated  : %d\n", x$n_components))
  cat(sprintf("Estimation Method  : %d-step\n", x$n_steps))
  if (x$n_steps == 3)
    cat(sprintf("Correction Method  : %s%s\n", x$correction,
                if (!is.null(x$assignment) && x$correction != "none")
                  sprintf(" (%s assignment)", x$assignment) else ""))
  cat(sprintf("Converged          : %s (in %d iterations)\n", x$converged, x$n_iter))
  if (!is.null(x$residual_covariances))
    cat(sprintf("Within-class       : %s\n", .lpa_cov_label(x$residual_covariances)))
  # What a factor mixture constrained, always (R/factor_mixture.R).
  if (!is.null(x$factor_mixture)) {
    fl <- .fmm_label(x$factor_mixture)
    cat(sprintf("Within-class       : %s\n", fl[1L]))
    cat(sprintf("                     %s\n", fl[2L]))
  }
  # Deleted cases are reported on their own line, ahead of the FIML summary, so
  # the printed sample size can always be reconciled with the input data.
  if (.is_dif(x$mm))
    cat(sprintf("Item Covariates    : %s (item probabilities are for %s = 0; see dif_effects())\n",
                paste(x$mm$dif$covariates, collapse = ", "),
                paste(x$mm$dif$covariates, collapse = " = ")))
  # How many cases each step used, and why any were left out
  # (R/case_counts.R; the words are explained in ?missing_data).
  .print_case_counts(x)
  # A group-varying measurement model is estimated as one block per group. That
  # is a fact about the model, and is stated as one; it is not missingness, even
  # though the estimator reaches it through the same FIML machinery.
  if (!is.null(x$missing_data$group_blocks)) {
    gb <- x$missing_data$group_blocks
    cat(sprintf("Measurement Model  : group-varying, %d groups x %d items\n",
                gb$n_groups, gb$n_items))
  }
  # The items' line only when an item has a gap; a one-step model's outcome
  # gaps get their own line, since those cases stay in the model too.
  md <- x$missing_data
  if (!is.null(md) && isTRUE(md$any_missing) && md$n_missing > 0L)
    cat(sprintf("Missing Data       : %d / %d cells (%.1f%%) in %d item%s \u2014 %s\n",
                md$n_missing, md$n_cells, 100 * md$prop_missing,
                md$n_items_affected, if (md$n_items_affected == 1L) "" else "s",
                md$handled_by))
  if (!is.null(md) && (md$n_outcome_missing %||% 0L) > 0L)
    cat(sprintf("Missing Outcome    : %d case%s, kept \u2014 FIML (MAR assumption)\n",
                md$n_outcome_missing,
                if (md$n_outcome_missing == 1L) "" else "s"))
  if (identical(x$weight_type, "frequency"))
    cat(sprintf("Case Weights       : frequency counts (%s cases in %d rows)\n",
                format(x$n_eff), length(x$sample_weights)))
  cat("---------------------------------------------------------\n")
  # A three-step fit carries two sets of metrics. Every line below is read off
  # one of them, never a mixture of the two: pairing a step-1 log-likelihood
  # with a step-3 BIC is worse than printing no criteria at all.
  .print_fit_indices(x$step1_metrics %||% x$metrics,
                     suffix    = if (!is.null(x$step1_metrics)) " (Step 1)" else "",
                     flag_bic  = !is.null(x$degenerate) ||
                       length(x$growth$boundary) > 0L)
  .print_replication_note(x)
  .print_set_aside_note(x)
  # The printed log-likelihood conditions on the grouping variable and does not
  # count its own proportions. The known-class formulation, which treats the
  # group as a latent class observed without error, is on a different scale
  # by a fixed constant, and a user reading the block has no way to know that.
  if (!is.null(x$metrics$ll_knownclass))
    cat(sprintf(paste0("  (Known-class scale, counting the grouping ",
                       "variable's own proportions: metrics$ll_knownclass ",
                       "= %.2f, metrics$n_params_knownclass = %d.)\n"),
                x$metrics$ll_knownclass,
                as.integer(x$metrics$n_params_knownclass)))
  cat("---------------------------------------------------------\n")
  by_group_gamma <- .group_gamma_matrix(x)
  # On a stepwise fit the sizes are step 1's; the ML step 3 re-estimates them
  # (R/case_counts.R, .step3_sizes()) and prints its own beside them.
  sizes3 <- attr(x$step3_counts, "sizes")
  stepwise <- !is.null(x$step1_metrics)
  if (!is.null(sizes3) && length(sizes3) == length(x$weights)) {
    cat("Class Sizes          Step 1    Step 3\n")
    for (i in seq_along(x$weights))
      cat(sprintf("  Class %-2d          %6.2f%%   %6.2f%%\n", i,
                  x$weights[i] * 100, sizes3[i] * 100))
  } else {
    cat(if (!is.null(by_group_gamma)) "Class Weights (Sizes, pooled across groups):\n"
        else if (stepwise) "Class Sizes (Step 1):\n"
        else "Class Weights (Sizes):\n")
    for (i in seq_along(x$weights))
      cat(sprintf("  Class %d: %.2f%%\n", i, x$weights[i] * 100))
  }
  if (!is.null(by_group_gamma))
    cat("  (Prevalence varies by group; see class_sizes(model) for the by-group breakdown.)\n")
  # Freed pairs of categorical items (R/categorical_associations.R).
  if (!is.null(x$residual_associations)) .print_ca_report(x$residual_associations)
  # A treatment's effect on class membership (R/causal_class.R).
  if (!is.null(x$treatment_effect)) .print_treatment_effect(x$treatment_effect)
  cat("=========================================================\n")
  # A warning is transient; someone opening a saved fit months later should
  # still see that its variances collapsed. See R/gaussian_boundary.R.
  .print_degenerate_note(x)
  .print_group_order_note(x)
  cat("Type summary(model) for structural parameters or measurement_summary(model) for item parameters.\n")
}

#' Compare Mixture Models Across a Range of Class Numbers
#'
#' @description
#' Fits a sequence of mixture models, one for each value of \code{k} in
#' \code{k_range}, and returns a table of fit indices to guide class
#' enumeration. The models are measurement-only unless \code{predictors} is
#' given. The best model according to BIC is identified
#' automatically.
#'
#' @details
#' **Reading the `Entropy` column.** Relative entropy describes how cleanly a
#' solution separates the classes, on a 0-to-1 scale. The usual anchors are 0.40,
#' 0.60 and 0.80 for low, medium and high separation (Clark & Muthen, 2009, as
#' reported by Lee et al., 2023, p. 653); Ram and Grimm (2009, p. 571) put the
#' same point as "high values of entropy (>.80) indicate that individuals are
#' classified with confidence", and suggest preferring the higher-entropy model
#' when choosing among models with similar BIC. Those anchors are on the same
#' normalisation this package uses.
#'
#' Entropy is not evidence for how many classes there are, and there is no
#' threshold it has to clear: "there are no set cut-off criteria for deciding
#' whether the entropy is reasonably high" (Jung & Wickrama, 2008, p. 312). The
#' numbers above are for reading a table, and mixtureEM applies no entropy
#' threshold anywhere.
#'
#' **Reading the `Unreplicated` column.** `TRUE` means the reported maximum for
#' that K was found by exactly one random start. Refit those values of K with
#' more starts (`n_init = 100` is the usual next step) before reporting them;
#' see `vignette("estimation")`.
#'
#' **Reading the `NoGain` column.** `TRUE` (printed as `!` after the
#' log-likelihood) means the K-class fit is no better than the one with a
#' class fewer: it holds a copied or an empty class, or its log-likelihood is
#' less than 0.01 above the row before. It is not a K-class solution; refit
#' that K with more starts. See [`duplicate_classes`].
#'
#' **Reading the `Collapsed` column.** `TRUE` (printed as `^` after the
#' log-likelihood) means a class of that fit collapsed: more than 90% of it
#' sits on one value of an item whose variance it owns, or on a flat slice of
#' the data, and its own warning says which. Such a log-likelihood sits on a
#' spike, not on a maximum, so its BIC cannot be compared with a clean row's,
#' and the row is never named the best K. Its warning lists the remedies.
#'
#' **Reading the `VLMR` columns.** They appear only when `vlmr` is set, and are
#' off by default for two reasons. One is cost: the test needs a numerical
#' Hessian for each model, which is quadratic in the number of parameters, and a
#' function people call casually should not pay that unasked. The other is that
#' the test does not deserve to be printed as a matter of course. Vermunt (2024)
#' concludes that "neither of the two implementations yield uniformly
#' distributed p-values under the correct null hypothesis, indicating this test
#' is not the best model selection tool in mixture modeling". Arch and
#' Nylund-Gibson (2026) likewise found VLMR unreliable across their simulation
#' conditions and advise against it as a standalone index. The same study is
#' why the `-> Best model` line and `best_k` use `BIC` alone: it and `CAIC`
#' were the most reliable indices there; see [print.mixture_comparison()].
#'
#' The two versions of the test differ only in which covariance matrix of the
#' parameters enters the reference distribution: the ordinary one
#' (`vlmr = "standard"`) or the robust sandwich (`vlmr = "robust"`;
#' Vermunt, 2024). The difference is not
#' cosmetic: on the same data the two can return p = .00 and p = .15. The robust
#' version's reference distribution is much more sensitive to the particular
#' sample, especially when the classes are poorly separated. Neither version's
#' p-values are uniform under the null, so treat a VLMR result as one input
#' among several and prefer [`blrt()`] where it is affordable.
#'
#' The reason is known and is not a numerical artefact. The reference
#' distribution is derived from a theorem (Vuong, 1989, Theorem 3.3) that
#' requires the parameters of the larger model to be identified at the point
#' where it reduces to the smaller one. A mixture never satisfies this: the
#' larger model reproduces the smaller only by emptying a class or by
#' duplicating one, and in each case some parameters vanish from the likelihood
#' and the information matrix is singular (Jeffries, 2003). The test is
#' therefore best read as a descriptive comparison rather than a calibrated
#' p-value.
#'
#' **A small class in `fit_table` is not evidence to refit with one fewer.**
#' Kim et al. (2026), reviewing 56 applied growth mixture papers, found that
#' 16 of 27 with a class under 10% of the sample excluded it on a rule of
#' thumb, and their simulation shows this is not safe: dropping one class can
#' redefine the composition of the classes that remain rather than simply
#' merging the small one into a larger one, so that "the retained classes
#' could be all spurious." `compare_mixtures()` applies no minimum class size
#' anywhere in this table for the same reason it applies no entropy
#' threshold: the decision needs the substantive context this function does
#' not have.
#'
#' @param X A numeric matrix or data frame of indicator variables.
#' @param k_range Integer vector of class numbers to fit. All values must be >= 1. Default is \code{1:5}.
#' @param measurement Character string or named list specifying the measurement
#'   model type. Required; see \code{\link{fit_mixture}} for the accepted values
#'   and for why there is no default.
#' @param predictors Optional covariates of class membership: a matrix, data
#'   frame or vector with one row per row of `X`. Every model with two or more
#'   classes is then fitted in one step with a multinomial-logit regression of
#'   class on them, which is a different sweep from the default: each K's
#'   classes are estimated together with the covariates' effects, so the
#'   covariates help define them. The one-class model has no regression, since
#'   there is no second class to predict. Cases missing a predictor are dropped
#'   once, before any K is fitted, so every row of the table describes the same
#'   sample (`missing_predictors = "mean"`, passed through `...`, completes them
#'   instead). Requires `n_steps = 1`. The default sweep without covariates is
#'   the usual first step (Masyn, 2013): with direct effects of a covariate on
#'   the items left out of the model, enumeration with covariates suggested
#'   too many classes when those effects were strong and the sample large
#'   (Arch & Nylund-Gibson, 2026). Default `NULL`.
#' @param n_init Positive integer. Number of random restarts per model.
#'   Default is \code{10}.
#' @param n_steps Integer. Estimation method: \code{1}, \code{2}, or \code{3}.
#'   Default is \code{1}.
#' @param vlmr Character string. Whether to add the Vuong-Lo-Mendell-Rubin test
#'   of K - 1 against K classes on each row, and in which form: \code{"none"} (the default),
#'   \code{"standard"} for Vuong's own formulae on the ordinary covariance
#'   matrix, \code{"robust"} for the variant that substitutes the sandwich
#'   covariance, or \code{"both"}. See Details for why it is off by default.
#' @param n_cores Positive integer. Number of processes to spread the random
#'   starts over, within each K. Default \code{1} (sequential), or the
#'   value of \code{options(mixtureEM.n_cores = )} where that has been set; an
#'   argument given here overrides the option.
#' @param alongside Optional fitted models to show beside the table without
#'   ranking them: one fit, or a list of fits whose names label the rows. They
#'   print in a block of their own with their log-likelihood, parameter count,
#'   `BIC`, `SABIC`, `AIC3` and `Entropy`, and they take no part in `BF`,
#'   `cmP`, VLMR or the best-model choice, which come from the sweep alone.
#'   This is the place for a fit that assumes a different within-class
#'   distribution, such as a normal fit next to a sweep of Poisson fits. Its
#'   criteria are printed, but the two are not ranked, because information
#'   criteria do not choose between distributions reliably: under skewed data
#'   the lowest `BIC` across families belonged to a symmetric model that
#'   found spurious classes almost every time (Guerra-Pena et al., 2020). The
#'   choice of distribution is a modelling decision made on substantive and
#'   distributional grounds -- is the scale bounded, are the counts zero-heavy,
#'   are there outliers -- not a fit-index decision, and the block says so
#'   when its family differs. Returned as `alongside` in the result.
#' @param covariance_types Optional, for continuous indicators: which of the
#'   four within-class covariance structures of a latent profile model to
#'   enumerate the classes under (Masyn, 2013), as numbers from 1 to 4. Type 1
#'   holds each item's variance equal across classes and the items
#'   uncorrelated within a class (the default model); Type 2 lets the
#'   variances differ by class; Type 3 adds every within-class covariance,
#'   equal across classes; Type 4 lets the variances and covariances all
#'   differ by class. The structure is a modelling choice that can change the
#'   number of classes the criteria prefer, which is why applied guides
#'   enumerate under several (Johnson, 2021). With `covariance_types` the sweep
#'   runs once per type and returns a `mixture_type_comparison`: `types`, one
#'   ordinary comparison per type (its own table, `BF`, `cmP`, VLMR and BLRT
#'   tests, all of which compare K with K - 1 under that structure only);
#'   `summary`,
#'   one row per type holding the number of classes `BIC` prefers under it;
#'   and `best`, the type and number of classes with the lowest `BIC` in that
#'   summary. The structures themselves are compared by the information
#'   criteria only. Not combined with `variances_equal`,
#'   `residual_covariances` or `covariances_equal`, which it sets for each
#'   type, nor with `group` or `alongside`. A single structure with named pairs
#'   is swept by passing `residual_covariances` (and `covariances_equal`)
#'   through `...` instead, as [fit_mixture()] takes them.
#'
#'   With `factors` in `...` as well, a factor mixture joins the sweep as one
#'   more within-class structure, so the summary answers "groups or a
#'   continuum?" (Lubke & Muthen, 2005; Clark et al., 2013): beside each
#'   profile type's best model it holds two rows from the factor mixture's own
#'   sweep, its one-class model (the factor model, a continuum with no
#'   classes) and its best model with two or more classes (classes that differ
#'   in their factor means, the factors carrying the covariation inside each
#'   class). The profile types are fitted without the factors.
#' @param blrt Logical. Add the bootstrap likelihood-ratio test of K - 1
#'   against K classes on each row (`BLRT_p`), computed by [`blrt()`] on the
#'   sweep's own two fits, so the observed statistic is twice the gap in the
#'   `LL` column. Off by default because it is the costliest thing the package
#'   does: it refits both models on `blrt_reps` simulated data sets for every
#'   pair. The cost is announced before the first draw and the time left is
#'   shown as pairs finish; an interrupt keeps the pairs already done. A p-value
#'   that no draw reached is printed as `< 1/B` (`< 0.010` at 100 draws), since
#'   a bootstrap cannot measure anything smaller. Pairs the bootstrap does not
#'   cover come back `NA`, with one warning naming them, before any draw. A
#'   finished sweep gets the column later with `blrt(x)`. The draws also
#'   serve `absolute_fit(x, k = , bootstrap = TRUE)`, which reuses them.
#' @param blrt_reps Number of bootstrap draws per pair (see [`blrt()`]'s
#'   `n_reps`). Default `100`.
#' @param blrt_control A list of further settings: `n_init_boot` ([`blrt()`]'s,
#'   default `10`), `random_state` (default `1`) and `sequential` ([`blrt()`]'s,
#'   default `TRUE`). The pair ending at K is
#'   drawn from seed `random_state + K`, so one row can be reproduced alone
#'   with `set.seed(random_state + K)` and `blrt(fits = )`.
#' @param ... Additional arguments passed to \code{\link{fit_mixture}}. With
#'   `factors` (and `intercepts_equal`, `factor_variances_equal`,
#'   `loadings_equal`) the sweep is
#'   of factor mixtures: each row a factor mixture with that many classes, and
#'   the one-class row the ordinary factor model. Enumerating with a factor
#'   inside the classes answers whether a class count found under local
#'   independence is an artefact of forcing correlated items apart (Halpin et
#'   al., 2011). Not combined with `predictors` yet.
#'
#' @section Warnings:
#' A warning one of the fits raises is given after the table, starting with
#' the model it came from ("3-class model: ..."); a message several models
#' raised word for word is given once, naming them all.
#'
#' @return An object of class `mixture_comparison`: a named list with three
#'   elements, which can be indexed exactly as a plain list.
#'   * `fit_table` Data frame with one row per K and columns `Classes`, `LL`,
#'     `Params`, `AIC`, `BIC`, `CAIC`, `AWE`, `AIC3`, `ICL`, `SABIC`,
#'     `Entropy`, `Unreplicated`, `NoGain`, `Collapsed`, `BF` and `cmP`. `CAIC` and `AIC3` apply a
#'     heavier parameter penalty than `BIC`; `ICL` is `BIC` penalised further by
#'     classification entropy (Baudry). `AWE`, the approximate weight of
#'     evidence, is \eqn{-2\ell + 2p(\log n + 1.5)} (Banfield & Raftery, 1993,
#'     in the form Masyn, 2013, gives), the heaviest penalty of the set. `BF`
#'     is the approximate Bayes factor of the row's model against the
#'     *previous* row's, \eqn{\exp(\mathrm{SIC}_K - \mathrm{SIC}_{K-1})} with
#'     \eqn{\mathrm{SIC} = -\mathrm{BIC}/2}: above 1 favours the row's own
#'     (larger) model, above 10 strongly, and below 1 the smaller one, below
#'     0.1 strongly (Wagenmakers, 2007). The first row is `NA`. Every
#'     pairwise column (`BF`, the VLMR and the BLRT columns) follows this rule:
#'     a row answers "does this K beat the K before it?".
#'     `cmP` is the approximate probability that the row's model is the correct
#'     one *among the models in the table*, \eqn{\exp(\mathrm{SIC}_K -
#'     \max\mathrm{SIC}) / \sum_j \exp(\mathrm{SIC}_j - \max\mathrm{SIC})}, so
#'     it changes when the range of K does (Masyn, 2013). The
#'     `-> Best model` line and `best_k` below are always chosen by `BIC`
#'     alone; the other indices are printed for comparison, not used to pick a
#'     model. When every indicator is continuous it also carries `Separation`,
#'     the smallest distance between two classes' means in pooled within-class
#'     standard deviations (the class separation of
#'     [`classification_diagnostics()`], which explains how to read it; `NA`
#'     for one class), and prints it. With
#'     `vlmr` set it also carries `VLMR_LR` and one p-value column per
#'     requested form (`VLMR_p`, `VLMR_p_robust`); each row tests the K
#'     before it in the table against its own, so the first row is `NA`. With
#'     `blrt = TRUE` it carries `BLRT_p` on the same rule.
#'   * `models` Named list of fitted `mixture_model` objects, one per K
#'     (names are `"K1"`, `"K2"`, etc.).
#'   * `best_k` Integer. The value of K with the lowest BIC among the rows
#'     that are neither `Collapsed` nor `NoGain` (among all rows when every
#'     row is one or the other).
#'   * `vlmr` Present only when `vlmr` is set: one entry per row of the table,
#'     named by the row's K (`$vlmr$K3` is the test of 2 against 3 classes;
#'     the first is `NULL`),
#'     holding the likelihood-ratio statistic and, for each requested form, the
#'     mean and standard deviation of the reference distribution alongside the
#'     p-value. Those two moments are what say which distribution produced a
#'     given p-value, and are not printed.
#'   * `blrt` Present only when `blrt = TRUE`: the [`blrt()`] result of each
#'     pair, named and placed as `vlmr` is (an entry with a `reason` where a
#'     pair was not tested).
#'   * `alongside` Present only when `alongside` is set: a data frame with one
#'     row per fit, its label (`Model`), its within-class distribution
#'     (`Family`) and the criteria printed for it.
#'
#'   The table is printed when the fits finish and the object is returned
#'   invisibly; `print()` shows it again ([print.mixture_comparison()]: a short
#'   view by default, `columns = "all"` for every column), and
#'   [`plot()`][plot.mixture_comparison] draws the criteria against K.
#'
#' @examples
#' set.seed(1)
#' X <- matrix(rbinom(500, 1, 0.5), nrow = 100)
#' result <- compare_mixtures(X, k_range = 1:4, measurement = "binary",
#'                            n_init = 5)
#' result$fit_table
#' result$best_k
#'
#' @references
#' Arch, D. A. N., & Nylund-Gibson, K. (2026). Unmodeled DIF in latent class
#' analysis: Consequences for class enumeration. \emph{Methods in Psychology},
#' \emph{14}, 100243. \doi{10.1016/j.metip.2026.100243}
#'
#' Nylund, K. L., Asparouhov, T., & Muthen, B. O. (2007). Deciding on the number
#' of classes in latent class analysis and growth mixture modeling: A Monte
#' Carlo simulation study. \emph{Structural Equation Modeling}, \emph{14}(4),
#' 535-569. \doi{10.1080/10705510701575396}
#'
#' Jung, T., & Wickrama, K. A. S. (2008). An introduction to latent class growth
#' analysis and growth mixture modeling. \emph{Social and Personality Psychology
#' Compass}, \emph{2}(1), 302-317. \doi{10.1111/j.1751-9004.2007.00054.x}
#'
#' Lee, T. K., Wickrama, K. A. S., & O'Neal, C. W. (2023). An introduction to
#' growth mixture models (GMM). In \emph{International Encyclopedia of
#' Education} (4th ed., Vol. 14, pp. 646-655). Elsevier.
#' \doi{10.1016/B978-0-12-818630-5.10076-4}
#'
#' Ram, N., & Grimm, K. J. (2009). Growth mixture modeling: A method for
#' identifying differences in longitudinal change among unobserved groups.
#' \emph{International Journal of Behavioral Development}, \emph{33}(6),
#' 565-576. \doi{10.1177/0165025409343765}
#'
#' Masyn, K. E. (2013). Latent class analysis and finite mixture modeling. In
#' T. D. Little (Ed.), \emph{The Oxford Handbook of Quantitative Methods}
#' (Vol. 2, pp. 551-611). Oxford University Press.
#'
#' Johnson, S. K. (2021). Latent profile transition analyses and growth
#' mixture models: A very non-technical guide for researchers in child and
#' adolescent development. \emph{New Directions for Child and Adolescent
#' Development}, \emph{2021}, 111-139. \doi{10.1002/cad.20398}
#'
#' Banfield, J. D., & Raftery, A. E. (1993). Model-based Gaussian and
#' non-Gaussian clustering. \emph{Biometrics}, \emph{49}(3), 803-821.
#' \doi{10.2307/2532201}
#'
#' Wagenmakers, E.-J. (2007). A practical solution to the pervasive problems
#' of p values. \emph{Psychonomic Bulletin & Review}, \emph{14}(5), 779-804.
#' \doi{10.3758/BF03194105}
#'
#' Vermunt, J. K. (2024). The Vuong-Lo-Mendell-Rubin test for latent class and
#' latent profile analysis. \emph{Methodology}, \emph{20}(1), e12467.
#' \doi{10.5964/meth.12467}
#'
#' Vuong, Q. H. (1989). Likelihood ratio tests for model selection and
#' non-nested hypotheses. \emph{Econometrica}, \emph{57}(2), 307-333.
#'
#' Lo, Y., Mendell, N. R., & Rubin, D. B. (2001). Testing the number of
#' components in a normal mixture. \emph{Biometrika}, \emph{88}(3), 767-778.
#'
#' Jeffries, N. O. (2003). A note on "Testing the number of components in a
#' normal mixture". \emph{Biometrika}, \emph{90}(4), 991-994.
#'
#' Imhof, J. P. (1961). Computing the distribution of quadratic forms in normal
#' variables. \emph{Biometrika}, \emph{48}(3/4), 419-426.
#'
#' Guerra-Pena, K., Garcia-Batista, Z. E., Depaoli, S., & Garrido, L. E.
#' (2020). Class enumeration false positive in skew-t family of continuous
#' growth mixture models. \emph{PLoS ONE}, \emph{15}(4), e0231525.
#' \doi{10.1371/journal.pone.0231525}
#'
#' Lubke, G. H., & Muthen, B. (2005). Investigating population heterogeneity
#' with factor mixture models. \emph{Psychological Methods}, \emph{10}(1),
#' 21-39. \doi{10.1037/1082-989X.10.1.21}
#'
#' Clark, S. L., Muthen, B., Kaprio, J., D'Onofrio, B. M., Viken, R., & Rose,
#' R. J. (2013). Models and strategies for factor mixture analysis: An example
#' concerning the structure underlying psychological disorders.
#' \emph{Structural Equation Modeling}, \emph{20}(4), 681-703.
#' \doi{10.1080/10705511.2013.824786}
#'
#' Halpin, P. F., Dolan, C. V., Grasman, R. P. P. P., & De Boeck, P. (2011). On
#' the relation between the linear factor model and the latent profile model.
#' \emph{Psychometrika}, \emph{76}(4), 564-583. \doi{10.1007/s11336-011-9230-8}
#'
#' Kim, S., Kirby, J., Evudottir, S., Wang, Y., Tong, X., Goretzko, D., Ferron,
#' J., & Jing, S. (2026). A small latent class in growth mixture modeling: A
#' simulation study. \emph{Structural Equation Modeling}, \emph{33}(4),
#' 542-554.
#'
#' @export
compare_mixtures <- function(X, k_range = 1:5, measurement,
                             predictors = NULL,
                             n_init = 10, n_steps = 1,
                             vlmr = c("none", "standard", "robust", "both"),
                             n_cores = .default_n_cores(),
                             alongside = NULL, covariance_types = NULL,
                             blrt = FALSE, blrt_reps = 100,
                             blrt_control = list(), ...) {
  if (missing(measurement)) .require_measurement(X)
  vlmr <- match.arg(vlmr)
  blrt_control <- .sweep_n_init_boot(list(...)$n_init_boot, blrt, blrt_control)
  # Checked before any K is fitted, as `alongside` is below.
  blrt_opt <- if (isTRUE(blrt)) {
    .blrt_sweep_control(blrt_reps, blrt_control)
    list(reps = blrt_reps, control = blrt_control)
  }
  # Checked before any K is fitted, so a mistyped argument fails at once.
  alongside <- .alongside_rows(alongside)
  # k=0 would silently fit a degenerate model with LL=-Inf; negative
  # k values crash deep in initialisation with a cryptic error.
  if (any(k_range < 1L))
    stop(sprintf(
      "All values in k_range must be >= 1. Got invalid values: %s",
      paste(sort(unique(k_range[k_range < 1L])), collapse = ", ")
    ))
  if (!is.null(predictors) && n_steps != 1)
    stop("`predictors` enters the classes only in a one-step fit: a ",
         "stepwise step 1 is fitted without them, so the table would be ",
         "the one without `predictors`. Use `n_steps = 1`.", call. = FALSE)
  dots <- list(...)
  dots$n_init_boot <- NULL       # the bootstrap's, routed above
  # With `covariance_types`, a factor mixture named in `...` is one more
  # within-class structure beside the profile types (Lubke & Muthen, 2005):
  # its own sweep, whose one-class row is the factor model. The profile types
  # are fitted without it.
  fdots <- NULL
  if (!is.null(covariance_types) && !is.null(dots$factors)) {
    fdots <- dots
    dots[intersect(.fmm_arg_names, names(dots))] <- NULL
  }
  if (!is.null(covariance_types))
    covariance_types <- .check_covariance_types(covariance_types, measurement,
                                                dots, alongside)

  if (is.null(covariance_types)) {
    cat(sprintf("Running Model Selection across K = %d to %d...\n\n",
                min(k_range), max(k_range)))
    out <- .compare_sweep(X, k_range, measurement, predictors, n_init,
                          n_steps, vlmr, n_cores, dots, blrt_opt)
    fr <- out$models[[1L]]$factor_mixture
    if (!is.null(fr))
      attr(out, "title") <- sprintf("Factor mixture: %s", .fmm_label(fr)[1L])
    if (!is.null(alongside)) {
      out$alongside <- alongside
      attr(out, "family") <- .emission_family(out$models[[1L]])
    }
    out$call <- match.call()
    print(out)
    .warn_sweep_negative_df(out)
    # Already printed above; returned invisibly so an unassigned call does not
    # print it a second time.
    return(invisible(out))
  }

  # One ordinary sweep per covariance type (Masyn, 2013; Johnson, 2021), each
  # its own table with its own BF, cmP and VLMR: those compare K with K - 1
  # under one structure. The types meet only in the summary, on the
  # information criteria.
  types <- list()
  for (t in covariance_types) {
    cat(sprintf("Type %d (%s): K = %d to %d...\n", t, .covariance_type_words(t),
                min(k_range), max(k_range)))
    sub <- .compare_sweep(X, k_range, measurement, predictors, n_init,
                          n_steps, vlmr, n_cores,
                          utils::modifyList(dots, .covariance_type_args(t)),
                          blrt_opt)
    attr(sub, "type") <- t
    types[[paste("Type", t)]] <- sub
  }
  if (!is.null(fdots)) {
    cat(sprintf("Factor mixture: K = %d to %d...\n", min(k_range), max(k_range)))
    sub <- .compare_sweep(X, k_range, measurement, predictors, n_init,
                          n_steps, vlmr, n_cores, fdots, blrt_opt)
    attr(sub, "type") <- NA_integer_
    types[["Factor mixture"]] <- sub
  }
  one_row <- function(s, row, structure)
    data.frame(Type = attr(s, "type"), Structure = structure,
               Classes = row$Classes, LL = row$LL, Params = row$Params,
               BIC = row$BIC, SABIC = row$SABIC, AIC3 = row$AIC3,
               Entropy = row$Entropy, Unreplicated = row$Unreplicated,
               Collapsed = row$Collapsed %in% TRUE,
               check.names = FALSE, stringsAsFactors = FALSE)
  summ <- do.call(rbind, lapply(names(types), function(nm) {
    s  <- types[[nm]]
    ft <- s$fit_table
    if (!is.na(attr(s, "type")))
      return(one_row(s, ft[ft$Classes == s$best_k, , drop = FALSE],
                     .covariance_type_words(attr(s, "type"))))
    # The factor mixture's sweep gives two rows, completing the three-way
    # comparison of Lubke & Muthen (2005) with the profile types: its
    # one-class model (the factor model, a continuum with no classes) and its
    # best model with classes.
    rbind(if (any(ft$Classes == 1L))
            one_row(s, ft[ft$Classes == 1L, , drop = FALSE],
                    "factor model, no classes"),
          if (any(ft$Classes > 1L)) {
            f2 <- ft[ft$Classes > 1L, , drop = FALSE]
            one_row(s, f2[.sweep_best_row(f2), , drop = FALSE],
                    "factor mixture, classes on the factors")
          })
  }))
  rownames(summ) <- NULL
  # A structure whose every K collapsed keeps its row, marked, but is not
  # named best unless all of them did (.sweep_best_row()).
  b <- .sweep_best_row(summ)
  out <- list(types = types, summary = summ,
              best = list(type = summ$Type[b], k = summ$Classes[b],
                          structure = summ$Structure[b]),
              call = match.call())
  class(out) <- "mixture_type_comparison"
  print(out)
  invisible(out)
}

# The four within-class covariance structures of a latent profile model
# (Masyn, 2013, Table 2 of Johnson, 2021), as the arguments that fit them.
.covariance_type_args <- function(t)
  switch(t,
    list(variances_equal = TRUE),
    list(variances_equal = FALSE),
    list(variances_equal = TRUE,  residual_covariances = "all"),
    list(variances_equal = FALSE, residual_covariances = "all",
         covariances_equal = FALSE))

.covariance_type_words <- function(t)
  c("variances equal across classes, no covariances",
    "variances class-varying, no covariances",
    "variances and covariances equal across classes",
    "variances and covariances class-varying")[t]

# `covariance_types` names the structures, so it cannot be combined with the
# arguments that set one by hand.
.check_covariance_types <- function(types, measurement, dots, alongside) {
  if (!is.numeric(types) || !length(types) || anyNA(types) ||
      any(types != round(types)) || any(!types %in% 1:4))
    stop("`covariance_types` takes Masyn's types as numbers from 1 to 4, ",
         "such as 1:4 or c(1, 3).", call. = FALSE)
  if (!(is.character(measurement) && length(measurement) == 1L &&
        measurement %in% c("continuous", "continuous_nan", "gaussian_diag",
                           "gaussian_diag_nan")))
    stop("`covariance_types` sweeps the within-class covariance structure of ",
         "continuous indicators, so it needs `measurement = \"continuous\"`.",
         call. = FALSE)
  set <- intersect(c("variances_equal", "residual_covariances",
                     "covariances_equal"), names(dots))
  if (length(set))
    stop(sprintf(paste0("`covariance_types` sets %s for each type itself; ",
                        "drop %s."),
                 paste(sprintf("`%s`", set), collapse = " and "),
                 if (length(set) > 1L) "them" else "it"), call. = FALSE)
  if (!is.null(dots$group))
    stop("`covariance_types` is not available yet together with `group`.",
         call. = FALSE)
  if (!is.null(alongside))
    stop("`alongside` is not available together with `covariance_types`: ",
         "the four types are already compared side by side.", call. = FALSE)
  sort(unique(as.integer(types)))
}

# One sweep over K under one specification: the fits, the table and its best
# K. compare_mixtures() prints it and adds what belongs to the call.
.compare_sweep <- function(X, k_range, measurement, predictors, n_init,
                           n_steps, vlmr, n_cores, dots, blrt_opt = NULL) {
  # What blrt() needs to draw replicates of these fits, as the caller gave it:
  # kept on the result, so blrt(x) can add the column to a finished sweep.
  blrt_spec <- list(indicators = X, measurement = measurement, dots = dots)
  # Resolve a single-type string or a mixed-type named list once, up front, so
  # every K is fit on the same (possibly re-grouped) indicators and descriptor.
  mm          <- .normalize_measurement(measurement, X)
  X           <- mm$indicators
  measurement <- mm$descriptor

  # The same homoscedastic default fit_mixture() resolves, for the same reason
  # (Day 1969; Hathaway 1985). Without it the sweep would compare a different
  # model family than the one a subsequent fit_mixture() call would estimate.
  dots <- c(.categorical_engine_args(mm, dots), dots)
  .warn_empty_categories(mm$empty, colnames(X))
  if (!"variances_equal" %in% names(dots)) {
    cont_types <- c("continuous", "continuous_nan", "gaussian_diag",
                    "gaussian_diag_nan")
    dots$variances_equal <-
      (is.list(measurement) && any(names(measurement) %in% cont_types)) ||
      (is.character(measurement) && length(measurement) == 1L &&
         measurement %in% cont_types)
  }
  # Residual covariances are resolved here as fit_mixture() resolves them;
  # the engine itself would ignore them.
  # A factor mixture likewise (R/factor_mixture.R).
  fm          <- .fmm_dots(dots, measurement, X)
  dots        <- fm$dots
  measurement <- fm$measurement
  rc          <- .lpa_cov_dots(dots, measurement, X)
  dots        <- rc$dots
  measurement <- rc$measurement
  # Linked categorical items likewise (R/categorical_associations.R).
  ca          <- .ca_dots(dots, measurement, X)
  dots        <- ca$dots
  measurement <- ca$measurement

  # A class-membership regression at every K above one. The cases missing a
  # predictor are dropped here, once, rather than by each fit: the one-class
  # model has no regression, so left to itself it would keep them, and its
  # LL, BIC and VLMR row would describe a different sample from the rest.
  if (!is.null(predictors)) {
    predictors <- prepare_covariates(predictors)
    if (nrow(predictors) != nrow(X))
      stop(sprintf("`predictors` must have one row per case (expected %d, got %d).",
                   nrow(X), nrow(predictors)), call. = FALSE)
    keep <- .predictor_keep(predictors, dots$missing_predictors %||% "listwise",
                            whole_case = TRUE)
    if (!is.null(keep)) {
      X          <- X[keep, , drop = FALSE]
      predictors <- predictors[keep, , drop = FALSE]
      for (a in intersect(c("weights", "strata", "cluster"), names(dots)))
        if (length(dots[[a]]) == length(keep)) dots[[a]] <- dots[[a]][keep]
    }
  }

  results <- list()
  models  <- list()
  # A warning a fit raises is held back and raised after the loop with the
  # model it came from (.sweep_reraise()).
  held <- new.env(parent = emptyenv()); held$w <- list()
  on.exit(.sweep_reraise(held, "class"), add = TRUE)
  for (k in k_range) {
    cat(sprintf("Fitting %d-class model...\n", k))
    regress <- !is.null(predictors) && k > 1L
    fit <- .sweep_collect(do.call(fit_mixture_internal,
                   c(list(X = X, Y = if (regress) predictors,
                          structural = if (regress) "covariate",
                          n_components = k,
                          measurement = measurement,
                          n_steps = n_steps, n_init = n_init,
                          n_cores = n_cores), dots)), k, held)
    if (!is.null(rc$spec))
      fit$residual_covariances <- .lpa_cov_report(fit$mm, rc$spec)
    if (!is.null(fm$spec))
      fit$factor_mixture <- .fmm_report(fit$mm, fm$spec)
    if (!is.null(ca$spec))
      fit$residual_associations <- .ca_report(fit$mm)
    models[[paste0("K", k)]] <- fit
    results[[k]] <- data.frame(
      Classes = k, LL = fit$metrics$ll, Params = fit$metrics$n_params,
      AIC = fit$metrics$aic, BIC = fit$metrics$bic,
      CAIC = fit$metrics$caic, AWE = fit$metrics$awe,
      AIC3 = fit$metrics$aic3, ICL = fit$metrics$icl,
      SABIC = fit$metrics$sabic, Entropy = fit$metrics$entropy,
      # No replication warning is raised in this loop: it calls the engine
      # directly, and that warning lives in fit_mixture(). The column is how
      # a user learns which K found its maximum only once.
      Unreplicated = .is_unreplicated(fit$metrics),
      Separation = attr(.class_separation(fit), "min") %||% NA_real_
    )
  }
  fit_table   <- do.call(rbind, results)
  # Separation exists for all-continuous models only; elsewhere the column
  # would be NA in every row, so it is left out.
  if (all(is.na(fit_table$Separation))) fit_table$Separation <- NULL
  # The rows must be in ascending K for row i to test K - 1 against K, which is
  # what k_range gives unless the caller shuffled it.
  fit_table   <- fit_table[order(fit_table$Classes), , drop = FALSE]
  rownames(fit_table) <- NULL
  fit_table   <- .bf_cmp(fit_table)
  # A row no better than the one above it: a copied or empty class
  # (R/duplicate_class.R). Its warning is held with the others.
  fit_table   <- .sweep_flag_duplicates(fit_table, models, held)
  fit_table   <- .sweep_flag_collapsed(fit_table, models)
  if (vlmr != "none") {
    cat("Computing the VLMR test...\n")
    fit_table <- .vlmr_augment(fit_table, models, vlmr)
  }
  best_bic_k  <- fit_table$Classes[.sweep_best_row(fit_table)]
  # Classed so that print() and plot() have something to dispatch on. The list
  # is otherwise plain, and `result$fit_table` keeps every column at full
  # precision whatever the printed view shows.
  out <- list(fit_table = fit_table, models = models, best_k = best_bic_k)
  # The means and standard deviations of the two reference distributions are
  # what tell a suspicious user which distribution produced a p-value, so they
  # are returned; they are not printed, because the table is already wide.
  if (vlmr != "none") {
    out$vlmr <- attr(fit_table, "vlmr_detail")
    attr(out$fit_table, "vlmr_detail") <- NULL
  }
  class(out) <- "mixture_comparison"
  attr(out, "blrt_spec") <- blrt_spec
  if (!is.null(blrt_opt))
    out <- .sweep_blrt(out, blrt_spec, blrt_opt$reps, blrt_opt$control,
                       n_cores)
  out
}

# A sweep over K crosses the identification boundary without anyone looking,
# and the models past it still report a log-likelihood and a BIC.
.warn_sweep_negative_df <- function(out) {
  neg_df <- Filter(function(k) {
    pd <- tryCatch(.pattern_df(out$models[[paste0("K", k)]]),
                   error = function(e) NULL)
    !is.null(pd) && pd$df < 0
  }, out$fit_table$Classes)
  if (length(neg_df))
    warning(sprintf(paste(
      "The %s-class %s more free parameters than the table of response",
      "patterns has free cells (negative df), so %s cannot be identified",
      "(Goodman, 1974). Read %s fit statistics as those of models the data",
      "cannot decide."),
      paste(neg_df, collapse = ", "),
      if (length(neg_df) > 1L) "models have" else "model has",
      if (length(neg_df) > 1L) "they" else "it",
      if (length(neg_df) > 1L) "their" else "its"), call. = FALSE)
  invisible(NULL)
}

#' Print an Enumeration Across Covariance Structures
#'
#' Prints the result of [compare_mixtures()] with `covariance_types`, in the
#' two phases of the enumeration it carries out (Masyn, 2013; Johnson, 2021).
#' First each structure's own table over the number of classes, with the
#' number of classes `BIC` prefers under that structure; then those winners
#' side by side, one row per structure, and the one with the lowest `BIC`.
#' Likelihood-ratio tests (VLMR) compare a number of classes with the next
#' one under the same structure only; the structures are compared by the
#' information criteria.
#'
#' @param x A `mixture_type_comparison` object.
#' @param columns `"default"` or `"all"`, passed to each structure's table
#'   ([print.mixture_comparison()]).
#' @param ... Ignored.
#' @return `x`, invisibly.
#' @references
#' Johnson, S. K. (2021). Latent profile transition analyses and growth
#' mixture models: A very non-technical guide for researchers in child and
#' adolescent development. \emph{New Directions for Child and Adolescent
#' Development}, \emph{2021}, 111-139. \doi{10.1002/cad.20398}
#'
#' Masyn, K. E. (2013). Latent class analysis and finite mixture modeling. In
#' T. D. Little (Ed.), \emph{The Oxford Handbook of Quantitative Methods}
#' (Vol. 2, pp. 551-611). Oxford University Press.
#' @export
print.mixture_type_comparison <- function(x, columns = c("default", "all"), ...) {
  columns <- match.arg(columns)
  num <- function(v, d = 3) ifelse(is.na(v), "", formatC(v, format = "f", digits = d))
  cat("\n=== Phase 1: the number of classes under each covariance structure ===\n")
  for (nm in names(x$types)) {
    s <- x$types[[nm]]
    attr(s, "title") <- sprintf("%s: %s", nm,
      if (is.na(attr(s, "type"))) .fmm_label(s$models[[1L]]$factor_mixture)[1L]
      else .covariance_type_words(attr(s, "type")))
    attr(s, "within") <- nm
    print(s, columns = columns)
  }
  sm  <- x$summary
  out <- data.frame(Type = ifelse(is.na(sm$Type), "-", sm$Type),
                    Structure = sm$Structure,
                    Classes = sm$Classes,
                    LL = paste0(num(sm$LL), ifelse(sm$Collapsed %in% TRUE, "^",
                                ifelse(sm$Unreplicated %in% TRUE, "*", " "))),
                    Params = sm$Params, BIC = num(sm$BIC), SABIC = num(sm$SABIC),
                    AIC3 = num(sm$AIC3), Entropy = num(sm$Entropy),
                    check.names = FALSE, stringsAsFactors = FALSE)
  cat("\n=== Phase 2: each structure's best model, side by side ===\n")
  print(out, row.names = FALSE, right = TRUE)
  cls <- function(k) sprintf("%d %s", k, if (k == 1L) "class" else "classes")
  if (is.na(x$best$type) && x$best$k == 1L) {
    cat("\n-> Best model according to BIC: the factor model, no classes\n")
  } else if (is.na(x$best$type)) {
    cat(sprintf("\n-> Best model according to BIC: the factor mixture, %s\n",
                cls(x$best$k)))
  } else {
    cat(sprintf("\n-> Best model according to BIC: Type %d, %s\n",
                x$best$type, cls(x$best$k)))
  }
  if ("Factor mixture" %in% names(x$types)) {
    reading <- if (is.na(x$best$type) && x$best$k == 1L)
      paste("The lowest BIC belongs to the factor model with no classes: on",
            "these criteria the items vary along a continuum, and the",
            "classes of the profile models describe it rather than groups.")
    else if (is.na(x$best$type))
      paste("The lowest BIC belongs to the factor mixture: classes that",
            "differ in where they sit on the factors, with the factors",
            "carrying the covariation inside each class.")
    else
      paste("The lowest BIC belongs to a profile model: classes describe",
            "the data without a factor inside them.")
    cat(strwrap(paste(reading, "Information criteria point to a structure;",
                      "they do not prove it (Lubke & Muthen, 2005)."),
                prefix = "   ", initial = "   "), sep = "\n")
  }
  cat(strwrap(paste(
    "Each structure's number of classes is chosen within its own table;",
    "the VLMR test, where requested, compares K with K - 1 under one",
    "structure only. The structures are compared by the information",
    "criteria."), prefix = "   ", initial = "   "), sep = "\n")
  if (columns == "default")
    cat("   print(x, columns = \"all\") adds AIC, CAIC, AWE, ICL, BF and cmP.\n")
  invisible(x)
}

# Appends the two enumeration columns that are properties of the table rather
# than of any one fit (Wagenmakers, 2007; Masyn, 2013). Both work on the
# Schwarz information criterion, SIC = -BIC / 2. `BF` in row i is the
# approximate Bayes factor of that row's model against the previous row's,
# exp(SIC_i - SIC_{i-1}), so a value above 1 favours the row's own model and
# the first row is NA -- the same row rule as the VLMR and BLRT columns, each
# row answering "does this K beat the one before it?". `cmP` is each
# model's approximate probability of being the correct one among the models in
# the table, exp(SIC_i - max SIC) / sum(exp(SIC_j - max SIC)), which only
# reaches the table's rows: adding a K changes every row's value.
.bf_cmp <- function(tab) {
  sic <- -tab$BIC / 2
  nr  <- length(sic)
  tab$BF  <- c(NA_real_, if (nr > 1L) exp(sic[-1L] - sic[-nr]))
  rel     <- exp(sic - max(sic))
  tab$cmP <- rel / sum(rel)
  tab
}

# The within-class distribution a fit assumes, which is what BIC cannot choose
# between (Guerra-Pena, Garcia-Batista, Depaoli & Garrido, 2020). Binary,
# polytomous and ordinal items are one family, and so are the normal fits
# whatever their covariance structure: within either, criteria compare
# like with like. A mixed fit is its blocks' families together.
.emission_family <- function(x) {
  if (inherits(x, "gmm")) return("normal")
  fam <- vapply(.indicator_types(x), function(t) switch(t,
    binary = , binomial = , polytomous = , ordinal = "categorical",
    continuous = "normal",
    count = "Poisson",
    "zero-inflated count" = "zero-inflated Poisson",
    "overdispersed count" = "negative binomial",
    t), character(1))
  paste(sort(unique(fam)), collapse = " + ")
}

# One comparison-table row for a model fitted outside the sweep, read the way
# compare_longitudinal() reads its own: a three-step fit by its step-1 model,
# and no entropy for one class.
.comparison_row <- function(fit, label) {
  m <- (if (inherits(fit, "lta_model") && .is_threestep_lta(fit))
          fit$step1 else fit)$metrics
  k <- fit$n_statuses %||% fit$n_components
  data.frame(Model = label, Family = .emission_family(fit), Classes = k,
             LL = m$ll, Params = m$n_params, BIC = m$bic, SABIC = m$sabic,
             AIC3 = m$aic3,
             Entropy = if (k == 1L) NA_real_ else m$entropy %||% NA_real_,
             check.names = FALSE, stringsAsFactors = FALSE)
}

# The `alongside` fits of compare_mixtures() and compare_longitudinal(), as
# rows. They are shown, never ranked: no BF, cmP or best K reaches them.
.alongside_rows <- function(alongside) {
  if (is.null(alongside)) return(NULL)
  fitted <- c("mixture_model", "lta_model")
  if (inherits(alongside, fitted)) alongside <- list(alongside)
  ok <- is.list(alongside) && length(alongside) > 0L &&
    all(vapply(alongside, inherits, logical(1), fitted))
  if (!ok)
    stop("`alongside` must be a fitted model, or a list of them, from one of ",
         "the package's fitting functions.", call. = FALSE)
  labels <- names(alongside) %||% rep("", length(alongside))
  labels[labels == ""] <- paste("alongside", which(labels == ""))
  rows <- do.call(rbind, Map(.comparison_row, alongside, labels))
  rownames(rows) <- NULL
  rows
}

#' Print a Model-Comparison Table
#'
#' Prints the table [compare_mixtures()] and [compare_longitudinal()] return.
#' The default view keeps the columns with the strongest record for choosing
#' the number of classes, so the table fits one screen: the log-likelihood and
#' parameter count, `BIC` (the best-supported information criterion in the
#' simulations of Nylund, Asparouhov & Muthen, 2007), `SABIC` (better than BIC
#' for categorical indicators at smaller samples, same source), `AIC3` (strong
#' for latent class models with categorical indicators; Dias, 2006), `Entropy`
#' (classification quality, not a criterion for K; Masyn, 2013) and the VLMR
#' p-values when they were requested. `columns = "all"` adds `AIC`, `CAIC`,
#' `AWE`, `ICL`, `BF` and `cmP`, the full table of Masyn (2013). Nothing is
#' dropped from `x$fit_table`, which keeps every column at full precision.
#'
#' `AWE` and `cmP` are left out of the default view on purpose. In a large
#' simulation that included misspecified models, Arch and Nylund-Gibson (2026)
#' found `BIC` and `CAIC` the most reliable indices, with no significant
#' difference between the two; `AWE` performed worst overall, most of all at
#' small samples; and `cmP`, being a rescaling of the `BIC` differences in the
#' table, tracked `BIC` so closely that printing it adds no independent
#' evidence and can make one index's choice look like two. The classes in
#' every simulated population were well separated (entropy about .84 to .88),
#' so the ranking is firmest there.
#'
#' A log-likelihood marked `*` is a maximum that only one start reached.
#' `BF` spans many orders of magnitude, and its reading bands stop at 100 and
#' start at 0.1 (Wagenmakers, 2007), so it is printed as `> 100` and `< 0.1`
#' beyond them; `cmP` below 0.001 is printed as `< 0.001`.
#'
#' @param x A `mixture_comparison` object.
#' @param columns `"default"` for the short table, `"all"` for every column.
#' @param ... Ignored.
#' @return `x`, invisibly.
#' @references
#' Arch, D. A. N., & Nylund-Gibson, K. (2026). Unmodeled DIF in latent class
#' analysis: Consequences for class enumeration. \emph{Methods in Psychology},
#' \emph{14}, 100243. \doi{10.1016/j.metip.2026.100243}
#'
#' Dias, J. G. (2006). Latent class analysis and model selection. In M. Spiliopoulou
#' et al. (Eds.), \emph{From Data and Information Analysis to Knowledge
#' Engineering} (pp. 95-102). Springer.
#'
#' Masyn, K. E. (2013). Latent class analysis and finite mixture modeling. In
#' T. D. Little (Ed.), \emph{The Oxford Handbook of Quantitative Methods}
#' (Vol. 2, pp. 551-611). Oxford University Press.
#'
#' Nylund, K. L., Asparouhov, T., & Muthen, B. O. (2007). Deciding on the number
#' of classes in latent class analysis and growth mixture modeling: A Monte
#' Carlo simulation study. \emph{Structural Equation Modeling}, \emph{14}(4),
#' 535-569. \doi{10.1080/10705510701575396}
#'
#' Wagenmakers, E.-J. (2007). A practical solution to the pervasive problems
#' of p values. \emph{Psychonomic Bulletin & Review}, \emph{14}(5), 779-804.
#' \doi{10.3758/BF03194105}
#' @export
print.mixture_comparison <- function(x, columns = c("default", "all"), ...) {
  columns <- match.arg(columns)
  tab     <- x$fit_table
  num <- function(v, d = 3) ifelse(is.na(v), "", formatC(v, format = "f", digits = d))
  # A row no better than the one above it (R/duplicate_class.R) carries that
  # diagnosis alone: whether its maximum replicated says nothing about a fit
  # that is not a K-class solution in the first place.
  # A collapsed fit (R/gaussian_boundary.R) is the most urgent diagnosis of
  # the three, as in .check_replication(): more starts can make it worse.
  # A table saved before a column existed lacks it.
  has <- function(v) if (is.null(v)) rep(FALSE, nrow(tab)) else v %in% TRUE
  collapsed <- has(tab$Collapsed)
  nogain <- has(tab$NoGain) & !collapsed
  unrep <- if (is.null(tab$Unreplicated)) rep(FALSE, nrow(tab))
           else tab$Unreplicated %in% TRUE & !nogain & !collapsed

  out <- data.frame(Classes = tab$Classes,
                    LL = paste0(num(tab$LL),
                                ifelse(collapsed, "^", ifelse(nogain, "!",
                                       ifelse(unrep, "*", " ")))),
                    Params = tab$Params, check.names = FALSE)
  shown <- if (columns == "all")
    c("AIC", "BIC", "CAIC", "AWE", "AIC3", "ICL", "SABIC", "Entropy", "Separation")
  else c("BIC", "SABIC", "AIC3", "Entropy", "Separation")
  for (nm in intersect(shown, names(tab)))
    out[[nm]] <- num(tab[[nm]])
  if (columns == "all") {
    if (!is.null(tab$BF))
      out$BF <- ifelse(is.na(tab$BF), "",
                ifelse(tab$BF > 100, "> 100",
                ifelse(tab$BF < 0.1, "< 0.1", formatC(tab$BF, format = "f", digits = 2))))
    if (!is.null(tab$cmP))
      out$cmP <- ifelse(tab$cmP < 0.001, "< 0.001", num(tab$cmP))
  }
  for (nm in grep("^VLMR", names(tab), value = TRUE))
    out[[nm]] <- num(tab[[nm]])
  reps <- .blrt_reps_used(x)
  if (!is.null(tab$BLRT_p))
    out$BLRT_p <- if (is.null(reps)) num(tab$BLRT_p)
                  else .blrt_p_format(tab$BLRT_p, reps)

  # One structure's table inside a sweep across covariance types carries its
  # own title, and its best-model line says it is the best under that type.
  within <- attr(x, "within")
  cat(sprintf("\n=== %s ===\n", attr(x, "title") %||% "Model Selection Summary"))
  print(out, row.names = FALSE, right = TRUE)

  if (any(unrep)) {
    flagged <- tab$Classes[unrep]
    # Every K in one call is fitted at the same `n_init`, so the advice is read
    # off the first flagged model rather than repeated per row.
    m1 <- x$models[[paste0("K", flagged[1])]]
    m1 <- (if (!is.null(m1$step1)) m1$step1 else m1)$metrics
    cat(sprintf("\n* Unreplicated maximum at K = %s - %s.\n",
                paste(flagged, collapse = ", "),
                .replication_advice(m1$n_requested %||% m1$n_starts)))
  }
  unit <- attr(x, "unit") %||% "classes"
  if (!is.null(reps)) {
    stopped <- any(vapply(x$blrt, function(e) isTRUE(e$stopped_early), NA))
    cat(sprintf("\nBLRT p from %s%d bootstrap draws per comparison%s.\n",
                if (stopped) "up to " else "", reps,
                if (stopped) ", fewer once p >= .05 is settled" else ""))
  }
  if (any(nogain))
    cat(sprintf(paste0(
      "\n! No better than K - 1 at K = %s: a copied or empty %s, so not a ",
      "solution to choose. Refit with a larger n_init; see ",
      "?duplicate_classes.\n"),
      paste(tab$Classes[nogain], collapse = ", "),
      if (unit == "statuses") "status" else "class"))
  if (any(collapsed))
    cat(sprintf(paste0(
      "\n^ Collapsed at K = %s: a %s sits on one value or a flat slice of the ",
      "data, so its BIC is not comparable and the row is not a candidate. ",
      "See its warning.\n"),
      paste(tab$Classes[collapsed], collapse = ", "),
      if (unit == "statuses") "status" else "class"))
  if (identical(as.character(x$best_k), "1")) unit <- sub("es$", "", unit)
  cat(sprintf("\n-> Best model according to BIC%s: %s %s\n",
              if (is.null(within)) "" else paste(" under", within), x$best_k,
              unit))
  if (length(x$models) && !is.null(x$models[[1L]]$factor_mixture) &&
      1L %in% tab$Classes)
    cat(strwrap(paste(
      "The one-class row is the factor model itself, with no classes; the",
      "lowest BIC there says the items vary along a continuum rather than",
      "fall into groups."), prefix = "   ", initial = "   "), sep = "\n")
  if (columns == "default" && is.null(within))
    cat("   print(x, columns = \"all\") adds AIC, CAIC, AWE, ICL, BF and cmP.\n")

  # Fits passed in through `alongside` print in a block of their own, with no
  # ranking: the best-model line above was chosen from the sweep alone.
  al <- x$alongside
  if (!is.null(al)) {
    shown <- data.frame(Model = al$Model, Family = al$Family,
                        Classes = al$Classes, LL = num(al$LL),
                        Params = al$Params, check.names = FALSE)
    for (nm in c("BIC", "SABIC", "AIC3", "Entropy")) shown[[nm]] <- num(al[[nm]])
    cat("\n=== Shown alongside, not ranked ===\n")
    print(shown, row.names = FALSE, right = TRUE)
    foreign <- setdiff(unique(al$Family), attr(x, "family"))
    plural  <- sum(al$Family %in% foreign) > 1L
    if (length(foreign))
      cat(strwrap(sprintf(paste(
        "Not ranked against the table above: %s %s a different within-class",
        "distribution (%s, against %s), and choosing among distributions is a",
        "modelling decision made on substantive and distributional grounds --",
        "is the scale bounded, are the counts zero-heavy, are there outliers --",
        "not a fit-index one."),
        if (plural) "those fits" else "that fit",
        if (plural) "assume" else "assumes",
        paste(foreign, collapse = ", "), attr(x, "family")),
        prefix = "\n", initial = ""), sep = "")
    cat("\n")
  }
  invisible(x)
}

#' Extract Covariate Odds Ratios from a Fitted Mixture Model
#'
#' @description
#' Extracts the logistic regression coefficients from a covariate structural
#' model and returns them as a matrix of odds ratios, centered on a reference
#' class. Only available when the model was fitted with
#' \code{structural = "covariate"}.
#'
#' @param object A fitted \code{mixture_model} object with a covariate
#'   structural model.
#' @param ref_class Integer. The reference class for centering. All other
#'   class odds ratios are expressed relative to this class. Default is
#'   \code{1}.
#' @param covariate_names Optional character vector of predictor names to
#'   override the column names stored in the model. Default is \code{NULL}.
#' @param exponentiate Logical. When \code{TRUE} (the default) the coefficients
#'   are returned as odds ratios; when \code{FALSE}, as the multinomial-logit
#'   coefficients themselves, relative to \code{ref_class}.
#' @param ... Currently unused. Present for S3 method compatibility.
#'
#' @details
#' The printed summary reports odds ratios because that is the scale these
#' effects are interpreted and published on, and the default here matches it.
#' \code{coef(fit, exponentiate = FALSE)} and
#' \code{\link[=vcov.mixture_model]{vcov}} give the log-scale estimates and
#' their standard errors, for anyone who needs to report them on that scale
#' or pool them across analyses. Both scales are exact —
#' \code{log(coef(fit))} has always recovered the coefficients, since the odds
#' ratios are returned at full double precision; the argument makes that
#' discoverable rather than a trick.
#'
#' @return A K x D numeric matrix, where rows are latent classes and columns
#'   are predictors (including the intercept). With \code{exponentiate = TRUE}
#'   these are odds ratios and the reference class row is all \code{1}; with
#'   \code{exponentiate = FALSE} they are log-odds coefficients and that row is
#'   all \code{0}.
#'
#' @seealso \code{\link[=confint.mixture_model]{confint}} for intervals on the
#'   odds-ratio scale, and \code{\link[=vcov.mixture_model]{vcov}} for the
#'   log-scale standard errors.
#'
#' @examples
#' set.seed(1)
#' X <- matrix(rbinom(500, 1, 0.5), nrow = 100)
#' Z <- matrix(rnorm(100), nrow = 100)
#' colnames(Z) <- "age"
#' fit <- fit_mixture(X, Y = Z, n_components = 2, measurement = "binary",
#'                    structural = "covariate",
#'                    n_steps = 3, correction = "ML", n_init = 5)
#' coef(fit)
#' coef(fit, exponentiate = FALSE)
#'
#' @export
coef.mixture_model <- function(object, ref_class = 1, covariate_names = NULL,
                               exponentiate = TRUE, ...) {
  object <- .class_regression_view(object)
  if (is.null(object$sm) || !inherits(object$sm, "covariate"))
    .stop_no_covariates("coef", object)
  K     <- object$n_components
  betas <- object$sm$parameters$beta
  if (!is.null(covariate_names))
    colnames(betas) <- c("Intercept", covariate_names)
  betas_ref <- sweep(betas, 2, betas[ref_class, ], "-")
  out       <- if (isTRUE(exponentiate)) exp(betas_ref) else betas_ref
  unit <- object$unit_label %||% "Class"
  rownames(out) <- paste(unit, 1:K)
  rownames(out)[ref_class] <- paste(unit, ref_class, "(Ref)")
  return(out)
}
