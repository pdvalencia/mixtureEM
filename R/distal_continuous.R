# ==============================================================================
# S3 Distal Continuous Outcome (Weighted ANOVA) - ROBUST SEs
# ==============================================================================

# `variances`: "class_specific" (one residual variance per class) or "equal"
# (one shared by every class). The means are weighted averages either way; only
# the variance step differs.
distal_continuous_model <- function(n_components, variances = "class_specific",
                                    outcome_variances = NULL, ...) {
  # fit_mixture() passes its choice under this name, because the same
  # arguments also reach the measurement model.
  if (!is.null(outcome_variances)) variances <- outcome_variances
  state <- list(n_components = n_components, variances = variances,
                parameters = list())
  class(state) <- c("distal_continuous", "emission")
  return(state)
}

#' @exportS3Method
init_params.distal_continuous <- function(model_state, X, resp, ...) {
  Y <- as.numeric(X[, 1])
  K <- model_state$n_components
  model_state$parameters$means <- matrix(mean(Y, na.rm=TRUE), nrow = K, ncol = 1)
  model_state$parameters$covariances <- matrix(var(Y, na.rm=TRUE), nrow = K, ncol = 1)
  return(model_state)
}

#' @exportS3Method
m_step.distal_continuous <- function(model_state, X, resp, weights = NULL, ...) {
  Y <- as.numeric(X[, 1])
  valid <- !is.na(Y)
  Y_v <- Y[valid]
  resp_v <- resp[valid, , drop=FALSE]

  if (!is.null(weights)) resp_v <- sweep(resp_v, 1, weights[valid], "*")

  K <- model_state$n_components
  means <- numeric(K)
  ss <- numeric(K)
  nk <- numeric(K)
  ses <- numeric(K)

  # The outcome carries the variance prior every continuous indicator does
  # (m_step.gaussian_diag(), R/gaussian.R): alpha / K pseudo-cases per class
  # at the outcome's observed variance (divisor n, sampling-weighted, over the
  # cases that have it),
  #   sigma^2_k = (SS_k + (alpha/K) s^2) / (N_k + alpha/K),
  # and alpha = 0 is the plain weighted maximum below. .qn_sm_prior() prices
  # the same term for the finish and the restart ranking.
  prior_obs <- .bayes_alpha(model_state, "variances") / K
  s2 <- if (prior_obs > 0) .distal_prior_s2(Y, weights) else 1

  for (k in 1:K) {
    W_k <- resp_v[, k]
    Nk <- sum(W_k)

    if (Nk > 1e-5) {
      # Point Estimate
      mu_k <- sum(W_k * Y_v) / Nk
      resids <- Y_v - mu_k

      # The weighted log-likelihood's maximum, signed weights: the same
      # estimator as the mean above and as the regression forms'
      # (R/distal_continuous_pooled.R). Absolute weights inflate it under BCH,
      # whose weights can be negative, and leave it off the maximum the
      # step-3 likelihood and its sandwich are taken at. The floor below holds
      # a signed estimate that comes out at or below zero.
      ss[k] <- sum(W_k * resids^2)
      nk[k] <- Nk

      # Robust Sandwich SE (Meat / Bread^2)
      meat <- sum((W_k * resids)^2)
      se_k <- sqrt(meat) / abs(Nk)

    } else {
      mu_k <- 0
      se_k <- 1e-5
    }

    means[k] <- mu_k
    ses[k] <- se_k
  }

  # One shared variance: the class sums of squares pooled over the classes,
  #   sigma^2 = (sum_k SS_k + alpha s^2) / (sum_k N_k + alpha),
  # with the same signed weights as the class-specific form. A class with no
  # weight keeps the floor (or, under the prior, the prior's centre).
  vars <- if (identical(model_state$variances, "equal")) {
    den <- sum(nk) + K * prior_obs
    rep(if (den > 1e-5) (sum(ss) + K * prior_obs * s2) / den else 1e-5, K)
  } else {
    den <- nk + prior_obs
    ifelse(den > 1e-5, (ss + prior_obs * s2) / pmax(den, 1e-5), 1e-5)
  }
  # A class with weight whose signed estimate is not above the floor: under
  # BCH, whose weights can be negative, the weighted likelihood then has no
  # interior maximum, and .bch_check_variances() (R/corrections.R) says so.
  floored <- vars <= 1e-5 & nk > 1e-5
  vars <- pmax(vars, 1e-5)

  model_state$parameters$means <- matrix(means, nrow = K, ncol = 1)
  model_state$parameters$covariances <- matrix(vars, nrow = K, ncol = 1)
  model_state$parameters$ses <- matrix(ses, nrow = K, ncol = 1)
  model_state$var_floored <- floored

  return(model_state)
}

# The variance prior's centre for a continuous outcome: its observed variance,
# divisor n, sampling-weighted, over the cases that have it (.marginal_var(),
# R/gaussian.R, the items' centre). `weights` is one per case or NULL.
.distal_prior_s2 <- function(Y, weights = NULL) {
  .marginal_var(matrix(as.numeric(as.matrix(Y)[, 1L]), ncol = 1L), weights)
}

#' @exportS3Method
log_likelihood.distal_continuous <- function(model_state, X, ...) {
  Y <- as.numeric(X[, 1])
  K <- model_state$n_components
  N <- length(Y)
  ll <- matrix(0, nrow = N, ncol = K)
  valid <- !is.na(Y)

  for (k in 1:K) {
    if (any(valid)) {
      ll[valid, k] <- dnorm(Y[valid],
                            mean = model_state$parameters$means[k, 1],
                            sd = sqrt(model_state$parameters$covariances[k, 1]),
                            log = TRUE)
    }
  }
  return(ll)
}

#' @exportS3Method
n_parameters.distal_continuous <- function(model_state, ...) {
  K <- model_state$n_components
  K + if (identical(model_state$variances, "equal")) 1L else K
}
