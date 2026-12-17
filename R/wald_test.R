# ==============================================================================
# Wald test of linear constraints on named parameters
# ==============================================================================

#' Wald Test of Linear Constraints on Model Parameters
#'
#' @description
#' Tests a set of linear equality constraints on the estimated parameters of a
#' fitted model -- for example, that a growth-factor mean is the same in three
#' classes -- without refitting the model under the constraints. The
#' constraints name parameters by label; the labels are those of
#' [`growth_estimates()`] for a growth model and those of
#' [`vcov()`][vcov.mixture_model] for a model with class predictors (see Details).
#'
#' @details
#' Writing the constraints as \eqn{R\theta = r}, the statistic is
#' \deqn{W = (R\hat\theta - r)^\top (R \hat V R^\top)^{-1} (R\hat\theta - r),}{W = (R theta_hat - r)' (R V_hat R')^-1 (R theta_hat - r),}
#' referred to a chi-squared distribution with as many degrees of freedom as
#' there are constraints (Wald, 1943). \eqn{\hat V}{V_hat} is the estimated covariance
#' matrix of the parameters.
#'
#' **Labels.** For a [`fit_gmm()`] or [`fit_lcga()`] fit, every row of
#' `growth_estimates(fit)` is one parameter, labelled
#' `"<parameter>[<item>, <class>]"`: `"growth_mean[intercept, 1]"`,
#' `"growth_variance[linear, 2]"`, `"residual_variance[t1, 1]"`, and so on.
#' A parameter constrained equal across classes appears once per class with
#' the same value, and equating two of its copies is not a constraint at all.
#' For a mixture model with class predictors the labels are the
#' names of `vcov(fit)`, `"Class k:predictor"`, which are the multinomial-logit
#' coefficients relative to the class reported in its `ref_class` attribute.
#' For a latent transition model with covariates they are the names of
#' [`vcov()`][vcov.mixture_model] too (`"Initial Status k:term"`,
#' `"Transition to Status k:term"`, ...).
#'
#' For any other [`fit_mixture()`] model -- a latent class or latent profile
#' model, mixed items, no class predictors -- the parameters are the item
#' parameters of [`measurement_estimates()`], on the scale it reports them
#' (a probability, a mean, a variance, a rate), labelled
#' `"<parameter>[<item>, <class>]"`: `"mean[y1, 2]"`,
#' `"probability[y4, 1]"`, `"rate[y2, 3]"`, with the category before the
#' class for a polytomous item (`"probability[y3, 2, 1]"`). So "is item y1's
#' mean the same in classes 1 and 2?" is
#' `wald_test(fit, list(c("mean[y1, 1]", "mean[y1, 2]")))`. A binary item's
#' probability and a count's rate are offered on a second scale as well, the
#' one the model is linear in: `"logit[y4, 1]"` and `"log_rate[y2, 3]"`.
#' Equality of two probabilities is the same hypothesis as equality of their
#' logits, but the Wald statistic is not invariant to the scale, so in a
#' finite sample the two differ; the logit and log-rate scales are where such
#' tests are usually stated (and where the estimates are closer to normal),
#' the probability scale is where a difference in probabilities is read. For
#' a mean or a variance there is one scale. A parameter at the edge of its
#' range -- a probability at 0 or 1 -- has no standard error (see
#' [`measurement_estimates()`]), and a constraint involving one is refused.
#'
#' **Constraints.** Either a list, each element one constraint:
#' * a pair of labels, `c("a", "b")`, meaning `a - b = 0`;
#' * a named numeric vector of weights, `c(a = 1, b = -2)`, meaning
#'   `a - 2 b = rhs`;
#'
#' or a numeric matrix with one row per constraint whose column names are
#' labels. Three classes are equal on a parameter when two pairwise equalities
#' hold, so `list(c("a1", "a2"), c("a2", "a3"))` has 2 degrees of freedom; a
#' third equality, `c("a1", "a3")`, would add nothing and is refused as
#' redundant.
#'
#' **Which test to use.** `wald_test()` answers "are these parameters
#' equal (or equal to these values)?" for any parameters of the model.
#' [`analytical_wald_test()`] answers the narrower and common question "does
#' this covariate affect class membership at all?", and needs only the
#' covariate's name; on a model with class predictors it is the same statistic as
#' `wald_test()` with every one of that covariate's coefficients set to zero.
#' [`wald_omnibus_test()`] answers the same question from bootstrapped
#' standard errors, for samples too small to trust the analytical ones.
#'
#' Like any Wald test, this one assumes the estimates are near-normal, which
#' fails near the edge of the parameter space: a variance close to zero, or a
#' class with very few cases. A likelihood-ratio test of the constrained model
#' against the free one settles those cases.
#'
#' @param fit A model from [`fit_gmm()`], [`fit_lcga()`] or
#'   [`fit_joint_classes()`] (labels as in [`joint_coefficients()`]), a
#'   [`fit_lta()`] model with covariates, or a [`fit_mixture()`] model (its
#'   class-regression coefficients when it has class predictors, its item
#'   parameters otherwise).
#' @param constraints A list or matrix of constraints. See Details.
#' @param rhs Numeric, the right-hand side \eqn{r}: one value per constraint,
#'   or a single value recycled. Default `0`.
#' @param se For growth models and item parameters, which covariance
#'   estimator to use: `"robust"` (default), `"hessian"` or `"opg"`, as in
#'   [`growth_estimates()`] and [`measurement_estimates()`]. Ignored for
#'   models with class predictors, whose covariance is the one the model was fitted with
#'   (see [`vcov()`][vcov.mixture_model]).
#'
#' @return A one-row data frame of class `mixture_wald` with columns
#'   `Wald_Chi2`, `df`, `p_value` and `Method`, the name of the covariance
#'   estimator behind the statistic.
#'
#' @references
#' Wald, A. (1943). Tests of statistical hypotheses concerning several
#' parameters when the number of observations is large. *Transactions of the
#' American Mathematical Society*, *54*(3), 426-482.
#' \doi{10.1090/S0002-9947-1943-0012401-3}
#'
#' @seealso [`growth_estimates()`] for the labels and estimates of a growth
#'   model, [`analytical_wald_test()`], [`wald_omnibus_test()`].
#'
#' @examples
#' \donttest{
#' set.seed(1)
#' n <- 400
#' cls <- rbinom(n, 1, 0.5)
#' icept <- ifelse(cls == 1, 3, 1) + rnorm(n, 0, 1)
#' slope <- ifelse(cls == 1, 1.0, 0.2) + rnorm(n, 0, 0.4)
#' y <- outer(icept, rep(1, 4)) + outer(slope, 0:3) + matrix(rnorm(n * 4, 0, 0.7), n, 4)
#' fit <- fit_gmm(y, times = 4, n_classes = 2, family = "gaussian",
#'                n_init = 10, random_state = 1)
#' # Do the two classes share their mean slope?
#' wald_test(fit, list(c("growth_mean[linear, 1]", "growth_mean[linear, 2]")))
#' }
#' @export
wald_test <- function(fit, constraints, rhs = 0,
                      se = c("robust", "hessian", "opg")) {
  se <- match.arg(se)
  pe <- .wald_parameters(fit, se)
  R  <- .wald_constraint_matrix(constraints, names(pe$estimate))
  q  <- nrow(R)
  if (!length(rhs) %in% c(1L, q))
    stop(sprintf("`rhs` must have length 1 or %d (one per constraint).", q),
         call. = FALSE)
  r <- rep_len(as.numeric(rhs), q)

  if (qr(R)$rank < q)
    stop(paste0("The constraints are redundant: at least one follows from the ",
                "others. Drop it; k classes are made equal on a parameter by ",
                "k - 1 equalities."), call. = FALSE)
  V <- pe$vcov
  used <- colSums(R != 0) > 0
  if (anyNA(V[used, used]))
    stop(paste0("A constrained parameter has no standard error: it sits on ",
                "the edge of the parameter space, where a Wald test does not ",
                "apply. Compare the models with and without the constraint ",
                "by lr_test() instead."), call. = FALSE)
  d  <- as.vector(R %*% pe$estimate) - r
  # Over the constrained columns only: 0 * NA is NA, so a boundary parameter
  # elsewhere in the model must not reach the product.
  Ru <- R[, used, drop = FALSE]
  RV <- Ru %*% V[used, used, drop = FALSE] %*% t(Ru)
  W  <- tryCatch(as.numeric(crossprod(d, solve(RV, d))),
                 error = function(e) stop(paste0(
                   "The constrained combinations have a singular covariance, ",
                   "so the statistic is not defined. A constraint on a fixed ",
                   "parameter, or on two copies of one parameter shared by ",
                   "classes, does this."), call. = FALSE))

  out <- data.frame(Wald_Chi2 = W, df = q,
                    p_value = stats::pchisq(W, q, lower.tail = FALSE),
                    Method = pe$method, stringsAsFactors = FALSE)
  class(out) <- c("mixture_wald", "data.frame")
  out
}

# Named estimates and their covariance for whichever kind of fit this is.
.wald_parameters <- function(fit, se) {
  if (inherits(fit, c("gmm", "lcga"))) {
    ge <- growth_estimates(fit, se = se)
    V  <- attr(ge, "vcov")
    if (is.null(V))
      stop("This growth model has no covariance matrix (see growth_estimates()).",
           call. = FALSE)
    lab <- sprintf("%s[%s, %d]", ge$parameter, ge$item, as.integer(ge$class))
    est <- stats::setNames(ge$estimate, lab)
    dimnames(V) <- list(lab, lab)
    method <- c(robust = "Sandwich (robust)", hessian = "Observed information",
                opg = "Outer product of scores")[[se]]
    return(list(estimate = est, vcov = V, method = method))
  }
  # The association rows of a two-latent-variable model: each is a linear
  # function of the packed parameters, so their covariance is G V G'.
  if (inherits(fit, "joint_classes")) {
    a <- joint_coefficients(fit)
    V <- fit$se$vcov
    if (is.null(V))
      stop("This model was fitted without standard errors.", call. = FALSE)
    G   <- attr(a, "gradient")
    lab <- .joint_labels(a)
    Vr  <- G %*% V %*% t(G)
    Vr  <- (Vr + t(Vr)) / 2
    dimnames(Vr) <- list(lab, lab)
    return(list(estimate = stats::setNames(a$estimate, lab), vcov = Vr,
                method = fit$se$method %||% "Observed information"))
  }
  # A latent transition model's covariate coefficients, labelled as vcov()
  # labels them (R/lta_covariates.R).
  if (inherits(fit, "lta_model"))
    return(.lta_structural_parameters(fit, "wald_test"))
  if (!is.null(fit$sm) && inherits(fit$sm, "covariate")) {
    V   <- stats::vcov(fit)
    ref <- attr(V, "ref_class")
    b   <- stats::coef(fit, exponentiate = FALSE, ref_class = ref)
    D   <- ncol(b)
    free <- setdiff(seq_len(nrow(b)), ref)
    est <- as.vector(t(b[free, , drop = FALSE]))
    names(est) <- rownames(V)
    return(list(estimate = est, vcov = V,
                method = attr(V, "method") %||% "Covariate model"))
  }
  # Any other fit_mixture() model: its measurement parameters, the rows and
  # covariance of measurement_estimates().
  if (inherits(fit, "mixture_model") && !is.null(fit$mm)) {
    me <- measurement_estimates(fit, se = se)
    V  <- attr(me, "vcov")
    if (is.null(V))
      stop("This model has no covariance matrix for its measurement ",
           "parameters (see measurement_estimates()).", call. = FALSE)
    lab <- .measurement_labels(me)
    est <- me$estimate
    # A binary item's probability and a count's rate are also offered on the
    # scale the model is linear in -- "logit[...]" and "log_rate[...]" -- the
    # scale a test of equality across classes is usually stated on. Both
    # copies sit in one vector with the covariance G V G', G stacking the
    # identity and the Jacobian, so a label chooses the scale.
    lk <- which((me$parameter == "probability" & is.na(me$category)) |
                  me$parameter == "rate")
    lk <- lk[est[lk] > 0 & (me$parameter[lk] == "rate" | est[lk] < 1)]
    if (length(lk)) {
      is_p <- me$parameter[lk] == "probability"
      p    <- est[lk]
      G <- rbind(diag(length(est)), matrix(0, length(lk), length(est)))
      G[cbind(length(est) + seq_along(lk), lk)] <-
        ifelse(is_p, 1 / (p * (1 - p)), 1 / p)
      # A walled parameter's NA variance stays NA in its copy and nowhere
      # else (0 * NA is NA, so the product runs on zeros and is re-marked).
      na <- is.na(diag(V))
      V0 <- V; V0[is.na(V0)] <- 0
      V  <- G %*% V0 %*% t(G)
      hit <- drop(abs(G) %*% as.numeric(na)) > 0
      V[hit, ] <- NA_real_; V[, hit] <- NA_real_
      est <- c(est, ifelse(is_p, stats::qlogis(p), log(p)))
      lab <- c(lab, ifelse(is_p,
                           sub("probability[", "logit[", lab[lk], fixed = TRUE),
                           sub("rate[", "log_rate[", lab[lk], fixed = TRUE)))
    }
    dimnames(V) <- list(lab, lab)
    method <- c(robust = "Sandwich (robust)", hessian = "Observed information",
                opg = "Outer product of scores")[[.route_design_se(se,
                  .fit_has_design(fit))]]
    return(list(estimate = stats::setNames(est, lab), vcov = V,
                method = method))
  }
  stop(paste0("This needs a growth model from fit_gmm() or fit_lcga(), a ",
              "fit_joint_classes() or fit_lta() model, or a model from ",
              "fit_mixture()."),
       call. = FALSE)
}

# wald_test()'s labels for measurement_estimates()' rows:
# "<parameter>[<item>, <class>]", with the category before the class for a
# polytomous item ("probability[y3, 2, 1]") and no class for a parameter the
# classes share ("overdispersion[y4]").
.measurement_labels <- function(me) {
  inner <- ifelse(is.na(me$category), me$item, paste0(me$item, ", ", me$category))
  inner <- ifelse(is.na(me$class), inner, paste0(inner, ", ", me$class))
  lab <- paste0(me$parameter, "[", inner, "]")
  # A mixed model's blocks can reuse an item name; the block then prefixes it.
  if (anyDuplicated(lab) && !all(is.na(me$block)))
    lab <- ifelse(is.na(me$block), lab, paste0(me$block, ":", lab))
  lab
}

# The constraint matrix R, one row per constraint, one column per parameter.
.wald_constraint_matrix <- function(constraints, labels) {
  check <- function(nm) {
    bad <- setdiff(nm, labels)
    if (length(bad))
      stop(sprintf("Unknown parameter label%s: %s.\nAvailable labels:\n  %s",
                   if (length(bad) > 1) "s" else "",
                   paste0('"', bad, '"', collapse = ", "),
                   paste(labels, collapse = "\n  ")), call. = FALSE)
  }
  p <- length(labels)
  if (is.matrix(constraints)) {
    if (!is.numeric(constraints) || is.null(colnames(constraints)))
      stop("A constraint matrix must be numeric with parameter labels as column names.",
           call. = FALSE)
    check(colnames(constraints))
    R <- matrix(0, nrow(constraints), p)
    for (j in seq_len(ncol(constraints))) {
      k <- match(colnames(constraints)[j], labels)
      R[, k] <- R[, k] + constraints[, j]
    }
    return(R)
  }
  if (!is.list(constraints) || !length(constraints))
    stop("`constraints` must be a non-empty list or a matrix.", call. = FALSE)
  R <- matrix(0, length(constraints), p)
  for (i in seq_along(constraints)) {
    ci <- constraints[[i]]
    if (is.character(ci)) {
      if (length(ci) != 2L)
        stop("A constraint given as labels must be a pair: c(\"a\", \"b\") for a = b.",
             call. = FALSE)
      ci <- stats::setNames(c(1, -1), ci)
    }
    if (!is.numeric(ci) || is.null(names(ci)) || any(names(ci) == ""))
      stop(paste0("Each constraint must be a pair of labels or a named numeric ",
                  "vector of weights."), call. = FALSE)
    check(names(ci))
    for (j in seq_along(ci)) {
      k <- match(names(ci)[j], labels)
      R[i, k] <- R[i, k] + ci[[j]]
    }
  }
  R
}
