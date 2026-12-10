# ==============================================================================
# S3 Distal Pooled Regression Model (Pooled Slopes, Class-Varying Intercepts)
# ==============================================================================
# distal_one_hot() and distal_forward() are defined in utils.R

distal_pooled_model <- function(n_components, tol = 1e-4, max_iter = 500,
                                method = "newton-raphson") {
  state <- list(n_components = n_components, tol = tol, max_iter = max_iter,
                method = method, parameters = list())
  class(state) <- c("distal_pooled", "emission")
  return(state)
}

# ------------------------------------------------------------------------------
# Internal helper: validate and normalise the categorical outcome column.
# Shared logic with distal_regression, defined here locally so distal_pooled.R
# is self-contained without a cross-file dependency on a private function.
# ------------------------------------------------------------------------------
.validate_pooled_Y <- function(Y_col, context = "distal_pooled") {
  Y <- as.numeric(Y_col)

  # Shift 0-indexed to 1-indexed
  if (!all(is.na(Y)) && min(Y, na.rm = TRUE) == 0) Y <- Y + 1

  # Guard against degenerate constant outcome
  M <- max(Y, na.rm = TRUE)
  if (M <= 1) {
    warning(sprintf(
      paste0("%s: outcome Y has only one unique category (M = %d). ",
             "A regression model cannot be estimated. ",
             "Returning the model state unchanged."),
      context, M
    ))
    return(NULL)
  }

  return(Y)
}

#' @exportS3Method
init_params.distal_pooled <- function(model_state, X, resp,
                                      random_state = NULL, ...) {
  if (!is.null(random_state)) set.seed(random_state)

  Y <- .validate_pooled_Y(X[, 1], "distal_pooled init_params")
  if (is.null(Y)) {
    model_state$max_val <- 1L
    model_state$parameters$beta_pooled <- matrix(0, nrow = 0, ncol = 0)
    return(model_state)
  }

  Z     <- X[, -1, drop = FALSE]
  K     <- model_state$n_components
  D_cov <- ncol(Z)
  M     <- max(Y, na.rm = TRUE)
  L     <- K + D_cov

  model_state$max_val <- M
  # A slope's start is drawn per standard deviation of its covariate, so the
  # start means the same thing whatever the covariate's units.
  model_state$parameters$beta_pooled <-
    sweep(matrix(rnorm((M - 1) * L, 0, 1.0), nrow = M - 1, ncol = L), 2,
          c(rep(1, K), .covariate_sds(Z)), "/")
  return(model_state)
}

#' @exportS3Method
m_step.distal_pooled <- function(model_state, X, resp, weights = NULL,
                                 alpha = NULL, ...) {
  Y <- .validate_pooled_Y(X[, 1], "distal_pooled m_step")
  if (is.null(Y)) return(model_state)  # constant outcome - skip

  Z <- complete_covariates(X[, -1, drop = FALSE])

  M     <- model_state$max_val
  K     <- model_state$n_components
  D_cov <- ncol(Z)
  L     <- K + D_cov
  N     <- nrow(X)

  if (!is.null(weights)) resp <- sweep(resp, 1, weights, "*")

  if (D_cov == 0L) {
    # Without covariates a record's design row is its class indicator alone,
    # so the records reduce to one row per (class, category) cell carrying the
    # cell's summed weight: the gradient and Hessian sums below are the same
    # sums, over K M rows instead of N K.
    obs  <- !is.na(Y)
    cnt  <- crossprod(resp[obs, , drop = FALSE], distal_one_hot(Y[obs], M))
    U_valid    <- diag(K)[rep(seq_len(K), M), , drop = FALSE]
    W_valid    <- as.vector(cnt)
    Y_oh_valid <- diag(M)[rep(seq_len(M), each = K), , drop = FALSE]
  } else {
    U <- matrix(0, nrow = N * K, ncol = L)
    for (k in 1:K) {
      idx <- ((k - 1) * N + 1):(k * N)
      U[idx, k] <- 1
      U[idx, (K + 1):L] <- Z
    }
    W_flat       <- as.vector(resp)
    Y_oh_flat    <- distal_one_hot(rep(Y, K), M)
    valid_Y_flat <- rep(!is.na(Y), K)
    U_valid    <- U[valid_Y_flat, , drop = FALSE]
    W_valid    <- W_flat[valid_Y_flat]
    Y_oh_valid <- Y_oh_flat[valid_Y_flat, , drop = FALSE]
  }
  n_data     <- nrow(U_valid)
  W_data     <- W_valid
  # The loop works on the weighted responses W * Y and the weights W, which
  # the prior adds to below.
  WY_valid   <- W_valid * Y_oh_valid

  # Dirichlet prior on the class-specific response probabilities, in the same
  # alpha/K pseudo-observations form the categorical measurement M-step uses, so
  # that bayes_constants$categorical means the same thing on both engines.
  # Without it a class in which no member gives a particular response drives its
  # intercept to minus infinity instead of to a large finite logit.
  #
  # The prior enters as observations carrying the outcome's observed marginal
  # distribution in place of a one-hot response, so the existing gradient and
  # Hessian sums pick it up unchanged: one per class at the class indicator,
  # alpha/K each, without covariates; with covariates, one per class at each
  # distinct covariate pattern, alpha/(K U0) each (R/distal_cat_prior.R).
  # With covariates a pattern's row is the design row of every case at that
  # pattern, so its weight is shared out over those cases' rows instead of
  # being appended: the sums are the same and the rows do not double.
  pr_s <- .distal_cat_prior_setup(model_state, X, weights)
  if (!is.null(pr_s) && !is.null(alpha)) pr_s$wt <- alpha / (K * nrow(pr_s$Zp))
  if (!is.null(pr_s) && pr_s$wt > 0) {
    if (D_cov == 0L) {
      pr <- .distal_cat_prior_rows(pr_s)
      U_valid  <- rbind(U_valid, pr$U)
      W_valid  <- c(W_valid, pr$w)
      WY_valid <- rbind(WY_valid, pr$w * pr$Y)
    } else {
      a_row    <- rep(pr_s$wt * pr_s$share, K)[valid_Y_flat]
      W_valid  <- W_valid + a_row
      WY_valid <- WY_valid + outer(a_row, pr_s$q)
    }
  }

  # The Newton loop works on covariates divided by their standard deviations
  # and the coefficients scaled to match, then scales back. Newton's step is
  # unit-free, but its safeguards are not: the cap on a step's largest
  # element, the ridge and the +/-15 bound are fixed sizes, and on a covariate
  # in large units (age in days) a fixed size in its slope is an enormous
  # change in the logits, which sent the fit to the bound and stopped it there.
  sc <- c(rep(1, K), .covariate_sds(Z))
  U_valid  <- sweep(U_valid, 2, sc, "/")
  beta_mat <- sweep(model_state$parameters$beta_pooled, 2, sc, "*")
  # The loop computes P at the coefficients it is about to test; when it stops
  # on the gradient those are the final coefficients, and the curvature below
  # reuses that P (rows are independent, so dropping the prior's rows from it
  # is the same as recomputing on the data rows alone).
  P_at_final <- NULL

  for (iter in seq_len(model_state$max_iter)) {
    P <- distal_forward(U_valid, beta_mat)

    G <- matrix(0, nrow = M - 1, ncol = L)
    for (m in 2:M) {
      diff       <- WY_valid[, m] - W_valid * P[, m]
      G[m - 1, ] <- crossprod(U_valid, diff)
    }
    G_flat <- as.vector(t(G))

    # Coefficients are kept within +/-15 on the logit scale, as in
    # .dif_item_newton() (R/categorical_dif.R). Under BCH weights a class can
    # carry a negative net weight on a category, and the weighted
    # log-likelihood then has no finite maximum: unbounded, each call walked
    # the logit 500 units further until exp() underflowed, near -26000 after
    # minutes. A coefficient on the bound whose gradient points outward is held
    # there and left out of the Newton step; kept in, its step would set the
    # scale of every other coefficient's step through the cap below.
    b_flat <- as.vector(t(beta_mat))
    free   <- !(abs(b_flat) >= 15 & G_flat * b_flat > 0)
    if (max(abs(G_flat[free]), 0) < model_state$tol) { P_at_final <- P; break }

    H_nr <- matrix(0, nrow = (M - 1) * L, ncol = (M - 1) * L)
    for (m in 2:M) {
      for (m_prime in 2:M) {
        kronecker <- if (m == m_prime) 1 else 0
        r     <- W_valid * P[, m] * (kronecker - P[, m_prime])
        sub_H <- -crossprod(U_valid, U_valid * r)
        idx_m       <- ((m - 2) * L + 1):((m - 1) * L)
        idx_m_prime <- ((m_prime - 2) * L + 1):((m_prime - 1) * L)
        H_nr[idx_m, idx_m_prime] <- sub_H
      }
    }
    diag(H_nr) <- diag(H_nr) - 1e-4

    update_step       <- numeric(length(G_flat))
    update_step[free] <- .pinv_scaled(-H_nr[free, free, drop = FALSE]) %*% G_flat[free]
    max_step    <- 1.0
    if (max(abs(update_step)) > max_step)
      update_step <- update_step * (max_step / max(abs(update_step)))

    beta_flat <- pmax(pmin(b_flat + update_step, 15), -15)
    beta_mat  <- t(matrix(beta_flat, nrow = L, ncol = M - 1))
  }

  # ----------------------------------------------------------------
  # Always recompute H at the FINAL converged beta_mat (ensures H is
  # computed correctly even if the loop breaks early): if the gradient
  # was already small at iteration 1, the loop breaks before H_nr
  # is ever assigned, and the previous call's H would be silently returned.
  # The ridge penalty is omitted here — we want the true Fisher
  # information matrix at the MLE, not the NR stabilisation term.
  # The prior's pseudo-observations are dropped for the same reason: they are
  # part of the objective that was maximised, not part of the data whose
  # curvature the standard errors describe.
  # ----------------------------------------------------------------
  beta_mat <- sweep(beta_mat, 2, sc, "/")
  U_final <- sweep(U_valid[seq_len(n_data), , drop = FALSE], 2, sc, "*")
  W_final <- W_data
  P_final <- if (is.null(P_at_final)) distal_forward(U_final, beta_mat) else
    P_at_final[seq_len(n_data), , drop = FALSE]
  H_final <- matrix(0, nrow = (M - 1) * L, ncol = (M - 1) * L)
  for (m in 2:M) {
    for (m_prime in 2:M) {
      kronecker <- if (m == m_prime) 1 else 0
      r     <- W_final * P_final[, m] * (kronecker - P_final[, m_prime])
      sub_H <- -crossprod(U_final, U_final * r)
      idx_m       <- ((m - 2) * L + 1):((m - 1) * L)
      idx_m_prime <- ((m_prime - 2) * L + 1):((m_prime - 1) * L)
      H_final[idx_m, idx_m_prime] <- sub_H
    }
  }

  model_state$parameters$beta_pooled <- beta_mat
  model_state$parameters$hessian     <- H_final
  return(model_state)
}

#' @exportS3Method
log_likelihood.distal_pooled <- function(model_state, X, ...) {
  Y <- .validate_pooled_Y(X[, 1], "distal_pooled log_likelihood")
  if (is.null(Y)) {
    # Constant outcome: contribute zero log-likelihood (uninformative)
    return(matrix(0, nrow = nrow(X), ncol = model_state$n_components))
  }

  Z <- complete_covariates(X[, -1, drop = FALSE])

  M     <- model_state$max_val
  K     <- model_state$n_components
  D_cov <- ncol(Z)
  L     <- K + D_cov
  N     <- nrow(X)

  # Class k's logits are its intercepts plus the shared slopes, so each class
  # is one multinomial logit on (1, z); without covariates it is one row of
  # probabilities shared by every case. A missing outcome contributes log 1.
  B   <- model_state$parameters$beta_pooled
  iv  <- which(!is.na(Y))
  out <- matrix(0, nrow = N, ncol = K)
  U   <- if (D_cov > 0) cbind(rep(1, N), Z) else matrix(1, 1L, 1L)
  for (k in 1:K) {
    P  <- distal_forward(U, B[, c(k, K + seq_len(D_cov)), drop = FALSE])
    po <- if (D_cov > 0) P[cbind(iv, Y[iv])] else P[1L, Y[iv]]
    out[iv, k] <- log(pmax(pmin(po, 1 - 1e-15), 1e-15))
  }
  out
}

#' @exportS3Method
n_parameters.distal_pooled <- function(model_state, ...) {
  return(length(model_state$parameters$beta_pooled))
}
