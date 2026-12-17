# ------------------------------------------------------------------------------
# Standard errors for the measurement parameters of a fit_mixture() model
# ------------------------------------------------------------------------------

#' Measurement Parameter Estimates with Standard Errors
#'
#' @description
#' Returns the measurement parameters of a [`fit_mixture()`] fit -- the item
#' probabilities, the class means and variances, the count rates -- and the
#' class-size logits, each with a standard error, a z statistic and a two-sided
#' p-value. It is the standard-error companion to [`measurement_summary()`],
#' which prints the same estimates without them.
#'
#' On a [`fit_lta()`] model it reports the item parameters by status and
#' occasion; see the section on latent transition models.
#'
#' @details
#' The standard errors come from the log-likelihood of the fitted model,
#' differentiated with respect to the parameters on the scale the fit
#' estimates them on (logits for probabilities, logs for rates and standard
#' deviations, means as they are) and carried to the reported scale by the
#' delta method. The three estimators are those of [`growth_estimates()`]:
#'
#' * `"robust"` (the default) is the sandwich \eqn{H^{-1} B H^{-1}} (White,
#'   1982), which stays valid when the within-class model is only
#'   approximately right -- for instance, normal indicators whose real
#'   within-class distribution is skewed, or variances held equal across
#'   classes when they are not.
#' * `"hessian"` is the inverse observed information, the textbook
#'   maximum-likelihood variance when the model is correct.
#' * `"opg"` is the inverse outer product of the case scores.
#'
#' A gap between `"robust"` and `"hessian"` is a sign of misspecification.
#' Sample `weights` and a `cluster` variable are honoured as in
#' [`growth_estimates()`]: under a survey design `"hessian"` is replaced by
#' `"robust"`, with a message.
#'
#' A parameter held equal across classes -- a variance under
#' `variances_equal = TRUE` -- is repeated once per class, with the same
#' standard error, as in [`measurement_summary()`].
#'
#' The estimates maximise the log-likelihood plus the prior that keeps them
#' off the edge of the parameter space (`bayes_constants` in
#' [`fit_mixture()`]), so the information is that sum's: the prior's
#' curvature is added to \eqn{H}, and to \eqn{B} as well, so that `"robust"`
#' reduces to `"hessian"` when the model holds. In \eqn{B} the prior's
#' curvature is taken on each parameter's natural scale (logits, log rates,
#' and for a variance the precision \eqn{1/\sigma^2}, on which the variance
#' prior's curvature does not depend on the data). With
#' `bayes_constants = 0` these are the textbook likelihood estimators. With
#' covariates on class membership fitted in one
#' step, the class probabilities belong to the covariate model and no
#' class-size logits are reported (see [`coef()`]); under `n_steps = 3` the
#' standard errors are those of the step-1 model, which is where the
#' measurement parameters are estimated.
#'
#' @section Probabilities at the boundary:
#' An item probability that has run to 0 or 1 (within 0.001) is flagged in
#' the `boundary` column, and a message says how many there are. Its standard
#' error is not interpretable: the likelihood is flat in that direction, so
#' any number would measure how far the optimiser stopped from the edge
#' rather than how precisely the data pin the probability down. A probability
#' whose logit has run past \eqn{\pm 15}{+/- 15} is therefore held where it stopped,
#' as a fixed value, and its standard error is `NA`; the other parameters'
#' standard errors are those of the model with it fixed.
#'
#' @section Latent transition models:
#' For a [`fit_lta()`] model the table has an `occasion` column in place of
#' `block` and `status` in place of `class`, and no prevalence rows: the
#' initial-status and transition probabilities, with their standard errors,
#' are in `summary()`. A parameter held equal over occasions is one
#' parameter and gets one row, whose `occasion` is `"all"` or lists the
#' occasions it is shared by; free parameters get one row per occasion. The
#' standard errors are those of the whole model (the prior's curvature
#' included, as above), carried from the logit scale to the probabilities by
#' the delta method. A fit made with `n_steps = 2` or `3` estimated its items
#' in step 1, and reports step 1's. Items with covariate effects
#' (`predictors_items`) are refused; their coefficients are in [`coef()`].
#' Standard errors are available for binary, ordinal and continuous items;
#' for `measurement = "categorical"` refit with `"ordinal"`, which with a
#' threshold per status is the same model.
#'
#' For a [`fit_joint_classes()`] model the table has a `variable` column
#' (`"x"` or `"y"`) and a `class` column: each variable's items under its
#' own classes, with the items' own names.
#'
#' @param fit A model returned by [`fit_mixture()`] or [`fit_lta()`].
#' @param se Which standard-error estimator: `"robust"` (default), `"hessian"`
#'   or `"opg"`. See Details.
#'
#' @return A data frame with one row per parameter and class: `block` (the
#'   sub-model for a mixed or blocked measurement model, `NA` otherwise),
#'   `parameter` (`"probability"`, `"mean"`, `"variance"`, `"rate"`,
#'   `"inflation"` (a zero-inflated count's structural-zero probability),
#'   `"overdispersion"` (a negative binomial item's alpha, shared by the
#'   classes) or
#'   `"class_logit"`), `item`, `category` (polytomous items only), `class`,
#'   `estimate`, `se`, `z`, `p_value` and `boundary`. The covariance matrix
#'   of the reported parameters is attached as the attribute `"vcov"`.
#'
#' @references
#' White, H. (1982). Maximum likelihood estimation of misspecified models.
#' *Econometrica*, *50*(1), 1-25. \doi{10.2307/1912526}
#'
#' Louis, T. A. (1982). Finding the observed information matrix when using the
#' EM algorithm. *Journal of the Royal Statistical Society: Series B*, *44*(2),
#' 226-233. \doi{10.1111/j.2517-6161.1982.tb01203.x}
#'
#' @seealso [`measurement_summary()`], [`growth_estimates()`] for growth
#'   models, and [`plot.mixture_model()`], whose `error_bars` draw these
#'   standard errors on the profile bar chart.
#'
#' @examples
#' set.seed(1)
#' X <- rbind(matrix(rnorm(300, 0), 100), matrix(rnorm(300, 2), 100))
#' fit <- fit_mixture(X, n_classes = 2, measurement = "continuous",
#'                    n_init = 5)
#' measurement_estimates(fit)
#' @export
measurement_estimates <- function(fit, se = c("robust", "hessian", "opg")) {
  se <- match.arg(se)
  if (inherits(fit, "higher_order"))
    return(.ho_measurement_estimates(fit, se))
  if (inherits(fit, "joint_classes"))
    return(.joint_measurement_estimates(fit, se))
  if (inherits(fit, "lta_model"))
    return(.lta_measurement_estimates(fit, se))
  if (inherits(fit, "mixture_regression"))
    return(.mr_estimates(fit, se))
  if (inherits(fit, c("gmm", "lcga")))
    stop("This is a growth model; its parameters and standard errors are ",
         "reported by growth_estimates().", call. = FALSE)
  if (!inherits(fit, "mixture_model") || is.null(fit$mm))
    stop("`fit` must be a model returned by fit_mixture().", call. = FALSE)
  if (is.null(fit$data))
    stop("Raw indicators are not stored on this fit, so the likelihood ",
         "cannot be differentiated. Refit with the current version.",
         call. = FALSE)

  se  <- .route_design_se(se, .fit_has_design(fit))
  v   <- .reported_vcov(fit, .measurement_reported, "measurement model",
                        drop_walls = TRUE, prior = TRUE, se = se)
  V   <- v[[se]]
  out <- v$table
  est <- out$estimate
  s   <- if (is.null(V)) rep(NA_real_, length(est)) else sqrt(pmax(diag(V), 0))
  s[!is.na(s) & s < 1e-12 * pmax(1, abs(est))] <- NA_real_
  out$se       <- s
  out$z        <- est / s
  out$p_value  <- 2 * stats::pnorm(-abs(out$z))
  # Same edge as the note measurement_summary() prints (.print_boundary_note()).
  out$boundary <- out$parameter %in% c("probability", "inflation") &
    (est <= 1e-3 | est >= 1 - 1e-3)
  # A constrained fit says which rows were fixed or tied (R/constraints.R); a
  # value fixed at 0 or 1 was put there, not run into.
  if (!is.null(fit$mm$constraints)) {
    out$constrained <- .constraints_row_labels(fit$mm, nrow(out), out$block)
    out$boundary    <- out$boundary & !(out$constrained %in% "fixed")
  }
  rownames(out) <- NULL
  if (any(out$boundary))
    message(sprintf(paste0(
      "%d probabilit%s sit%s at the boundary (column `boundary`); %s ",
      "standard error%s not interpretable. See ?measurement_estimates."),
      sum(out$boundary), if (sum(out$boundary) == 1L) "y" else "ies",
      if (sum(out$boundary) == 1L) "s" else "",
      if (sum(out$boundary) == 1L) "its" else "their",
      if (sum(out$boundary) == 1L) " is" else "s are"))
  attr(out, "vcov") <- V
  out
}

# The measurement parameters as reported, from a model state: every block's
# item parameters on their natural scale, then the class-size logits.
.measurement_reported <- function(fit, st, logits) {
  mm <- st$mm
  K  <- fit$n_components
  tab <- if (inherits(mm, c("nested", "blocks")))
    do.call(rbind, lapply(names(mm$models), function(nm)
      .measurement_rows(mm$models[[nm]], K, nm)))
  else .measurement_rows(mm, K, NA_character_)
  if (logits && K > 1L) {
    w <- pmax(st$weights, 1e-300)
    tab <- rbind(tab, data.frame(
      block = NA_character_, parameter = "class_logit",
      item = sprintf("log(p%d/p%d)", seq_len(K - 1L), K),
      category = NA_integer_, class = seq_len(K - 1L),
      estimate = log(w[-K] / w[K]), stringsAsFactors = FALSE))
  }
  tab
}

# One flat emission's rows, class varying fastest within each item, in the
# column layout measurement_summary() returns.
.measurement_rows <- function(emis, K, block) {
  p <- emis$parameters
  rows <- function(mat, parameter, item, category = NA_integer_) {
    J <- ncol(mat)
    data.frame(block = block, parameter = parameter,
               item = rep(item, each = K),
               category = rep(rep_len(category, J), each = K),
               class = rep(seq_len(K), times = J),
               estimate = as.vector(mat), stringsAsFactors = FALSE)
  }
  names_or <- function(mat, prefix)
    colnames(mat) %||% paste0(prefix, seq_len(ncol(mat)))
  out <- list()
  # A factor mixture (R/factor_mixture.R): loadings (shared, so repeated on
  # each class's row), intercepts, factor means and (co)variances by class,
  # residual variances.
  if (.is_fmm(emis)) return(.fmm_measurement_rows(emis, K, block, rows))
  # Linked categorical items (R/categorical_associations.R).
  if (.is_cat_assoc(emis)) return(.ca_measurement_rows(emis, K, block))
  # Located classes (R/located.R): intercepts and slopes, then what they
  # imply in each class.
  if (.is_located(emis)) return(.loc_measurement_rows(emis, K, block))
  # A latent profile model with residual covariances (R/lpa_covariances.R):
  # the class means, variances and free covariances of the structured-normal
  # emission with an identity design.
  if (.is_lpa_cov(emis)) {
    nm <- rownames(emis$design) %||%
      paste0("Cont_", seq_len(nrow(emis$design)))
    out$means <- rows(p$alpha, "mean", nm)
    out$var   <- rows(p$theta, "variance", nm)
    pr <- emis$theta_pairs
    if (!is.null(pr))
      out$cov <- rows(p$theta_cov, "covariance",
                      paste(nm[pr[, 1L]], nm[pr[, 2L]], sep = " with "))
    out <- do.call(rbind, out)
    # A multiple-group fit on the padded data (R/lpa_covariances.R): the group
    # goes in `block`, as a multiple-group model reports it, and leaves the
    # item names.
    if (!is.null(emis$theta_prior_s2)) {
      gp <- grepl("^G[0-9]+\\.", out$item)
      out$block[gp] <- sub("^(G[0-9]+)\\..*$", "\\1", out$item[gp])
      out$item <- gsub("(^| )G[0-9]+\\.", "\\1", out$item)
    }
    return(out)
  }
  if (!is.null(p$pis)) {
    if (is.null(emis$max_val) && !is.null(emis$cats) && !is.null(emis$offsets)) {
      # An ordinal block (R/ordinal.R): each item's own number of categories,
      # its columns side by side.
      cats <- emis$cats
      base <- emis$item_names
      if (is.null(base) || length(base) != length(cats))
        base <- paste0("Ord_Item_", seq_along(cats))
      out$pis <- rows(p$pis, "probability", rep(base, cats),
                      unlist(lapply(cats, seq_len)))
    } else if (!is.null(emis$max_val)) {
      cats <- .multinoulli_cats(emis)
      base <- emis$item_names
      if (.is_group_flat(emis))
        base <- paste0("G", rep(seq_len(emis$group_flat$G), each = emis$group_flat$J),
                       ".", emis$group_flat$base)
      if (is.null(base) || length(base) != length(cats))
        base <- paste0("Poly_Item_", seq_along(cats))
      out$pis <- rows(p$pis[, .multinoulli_real_cols(emis), drop = FALSE],
                      "probability", rep(base, cats),
                      unlist(lapply(cats, seq_len)))
    } else {
      out$pis <- rows(p$pis, "probability", names_or(p$pis, "Item_"))
    }
  }
  if (!is.null(p$means)) {
    nm <- names_or(p$means, "Cont_")
    out$means <- rows(p$means, "mean", nm)
    if (!is.null(p$covariances))
      out$var <- rows(p$covariances, "variance", nm)
  }
  if (!is.null(p$rates))
    out$rates <- rows(p$rates, "rate", names_or(p$rates, "Count_"))
  if (!is.null(p$inflation) && !is.null(p$rates))
    out$inflation <- rows(p$inflation, "inflation", names_or(p$rates, "Count_"))
  # Shared by the classes, so repeated on each class's row.
  if (!is.null(p$overdispersion) && !is.null(p$rates))
    out$overdispersion <- rows(p$overdispersion, "overdispersion",
                               names_or(p$rates, "Count_"))
  out <- do.call(rbind, unname(out))
  # A constrained multiple-group fit on the padded data (R/group_constraints.R):
  # the group goes in `block`, as the multiple-group engine reports it.
  if (.is_group_flat(emis)) {
    out$block <- sub("^(G[0-9]+)[.].*$", "\\1", out$item)
    out$item  <- sub("^G[0-9]+[.]", "", out$item)
  }
  out
}
