# ==============================================================================
# The Dirichlet prior on a categorical outcome's coefficients
# ==============================================================================
#
# bayes_constants$categorical gives a categorical outcome the prior every
# categorical item carries: alpha / K pseudo-observations per class at the
# outcome's observed marginal q, which keeps a class in which nobody gives a
# response from sending its logit to minus infinity. Without covariates a
# pseudo-observation's design row is its class indicator. With covariates
# each class's alpha / K is spread evenly over the distinct covariate
# patterns among the cases that observe the outcome, alpha / (K U0) at each
# of the U0 patterns, as the class regression's prior is spread over its
# covariate patterns (.fit_mnl(), R/covariate.R): no pattern is singled out,
# and a model whose covariates take one value reduces to the outcome without
# covariates. The log-prior is
#
#   (alpha / (K U0)) sum_k sum_u sum_m q_m log P(m | k, z_u).
#
# Pooled slopes (distal_pooled) put class k's row at (e_k, z_u) against the
# (M - 1) x (K + D) `beta_pooled`; class-specific ones (distal_regression)
# put it at (1, z_u) against class k's (M - 1) x (1 + D) slice of `betas`.
# Everything below is on as.vector() of that matrix or array, the order
# .qn_pack_sm() packs; callers that store another order permute it
# (.distal_reader_order()). Patterns and q are both taken over the cases
# that observe the outcome (with a positive weight), the cases its regression
# is fitted on; q under the case weights.

# The prior's fixed pieces for `sm` given its data `Y` (outcome, then
# covariates) and case weights `w`, or NULL when it carries none.
.distal_cat_prior_setup <- function(sm, Y, w = NULL) {
  if (!inherits(sm, c("distal_pooled", "distal_regression"))) return(NULL)
  a <- .bayes_alpha(sm, "categorical")
  if (!(a > 0)) return(NULL)
  # The M-step calls this with the same data at every EM iteration: the last
  # answer is kept and reused when everything it depends on is identical.
  pooled <- inherits(sm, "distal_pooled")
  c0 <- .dcp_cache$last
  if (!is.null(c0) && identical(c0$a, a) && identical(c0$pooled, pooled) &&
      identical(c0$K, sm$n_components) && identical(c0$M, sm$max_val) &&
      identical(c0$w, w) && identical(c0$Y, Y))
    return(c0$s)
  s <- .distal_cat_prior_setup_raw(sm, Y, w, a)
  .dcp_cache$last <- list(a = a, pooled = pooled, K = sm$n_components,
                          M = sm$max_val, w = w, Y = Y, s = s)
  s
}
.dcp_cache <- new.env(parent = emptyenv())

.distal_cat_prior_setup_raw <- function(sm, Y, w, a) {
  Y <- as.matrix(Y)
  y <- if (inherits(sm, "distal_regression"))
    .validate_distal_Y(Y[, 1], "categorical outcome prior") else
    .validate_pooled_Y(Y[, 1], "categorical outcome prior")
  if (is.null(y)) return(NULL)
  wc <- if (is.null(w)) rep(1, length(y)) else w
  ok <- !is.na(y) & wc > 0
  if (!any(ok)) return(NULL)
  M  <- sm$max_val
  q  <- colSums(distal_one_hot(y[ok], M) * wc[ok]) / sum(wc[ok])
  # `share`: each case's part of its pattern's pseudo-observation, 1 / (the
  # number of cases that observe the outcome at that pattern), 0 for the
  # others. The M-steps fold the prior into the data rows with it, since a
  # pattern's rows and its cases' rows share one design row.
  share <- numeric(length(y))
  Zp <- if (ncol(Y) > 1L) {
    Z   <- complete_covariates(Y[, -1L, drop = FALSE])
    # Pattern ids by matching values column by column, renumbering after
    # each so the ids stay below the number of cases: exact, and far cheaper
    # than pasting the rows into strings on every M-step.
    pid <- rep(1L, sum(ok))
    for (j in seq_len(ncol(Z))) {
      zj  <- Z[ok, j]
      cid <- match(zj, unique(zj))
      key <- (pid - 1) * (length(zj) + 1) + cid
      pid <- match(key, unique(key))
    }
    share[ok] <- 1 / tabulate(pid)[pid]
    Z[ok, , drop = FALSE][!duplicated(pid), , drop = FALSE]
  } else {
    share[ok] <- 1 / sum(ok)
    matrix(0, 1L, 0L)
  }
  K <- sm$n_components
  list(wt = a / (K * nrow(Zp)), q = q, Zp = Zp, K = K, M = M, share = share,
       pooled = inherits(sm, "distal_pooled"))
}

# Class k's design rows (U0 x L_k), coefficients ((M - 1) x L_k) and the
# as.vector() position of each coefficient ((M - 1) x L_k).
.distal_cat_prior_block <- function(sm, s, k) {
  K <- s$K; M1 <- s$M - 1L; U0 <- nrow(s$Zp)
  if (s$pooled) {
    B <- sm$parameters$beta_pooled
    E <- matrix(0, U0, K); E[, k] <- 1
    list(U = cbind(E, s$Zp), B = B,
         idx = matrix(seq_along(B), nrow(B), ncol(B)))
  } else {
    b <- dim(sm$parameters$betas)
    A <- array(seq_len(prod(b)), b)
    list(U = cbind(1, s$Zp), B = matrix(sm$parameters$betas[k, , ], M1, b[3L]),
         idx = matrix(A[k, , ], M1, b[3L]))
  }
}

# The log-prior at `sm`.
.distal_cat_prior_value <- function(sm, s) {
  # log P = eta - lse(0, eta) by category, and the q_m sum to one, so the
  # sum over categories is eta q[-1] - lse: no design matrix is built.
  K <- s$K; D <- ncol(s$Zp)
  if (s$pooled) {
    B    <- sm$parameters$beta_pooled
    eta0 <- if (D) s$Zp %*% t(B[, K + seq_len(D), drop = FALSE]) else
      matrix(0, 1L, nrow(B))
  }
  tot <- 0
  for (k in seq_len(K)) {
    if (s$pooled) {
      eta <- eta0 + rep(B[, k], each = nrow(eta0))
    } else {
      Bk  <- matrix(sm$parameters$betas[k, , ], s$M - 1L)
      e0  <- if (D) s$Zp %*% t(Bk[, -1L, drop = FALSE]) else
        matrix(0, 1L, nrow(Bk))
      eta <- e0 + rep(Bk[, 1L], each = nrow(e0))
    }
    # The plain form, and the shifted one only where exp() overflows.
    lse <- log1p(rowSums(exp(eta)))
    if (!all(is.finite(lse))) {
      mx  <- pmax(0, .row_max(eta))
      lse <- mx + log(exp(-mx) + rowSums(exp(eta - mx)))
    }
    tot <- tot + sum(eta %*% s$q[-1L]) - sum(lse)
  }
  tot * s$wt
}

# Its gradient and Hessian on as.vector() of the coefficients. The q_m sum to
# one, so a category's logit has gradient wt sum (q_m - P_m) u and the
# Hessian is -wt sum P_m (delta_ml - P_l) u u', which does not involve q.
.distal_cat_prior_derivs <- function(sm, s, hessian = TRUE) {
  n <- length(if (s$pooled) sm$parameters$beta_pooled else sm$parameters$betas)
  g <- numeric(n)
  H <- if (hessian) matrix(0, n, n)
  hd <- numeric(n)
  M1 <- s$M - 1L
  for (k in seq_len(s$K)) {
    bk <- .distal_cat_prior_block(sm, s, k)
    P  <- distal_forward(bk$U, bk$B)[, -1L, drop = FALSE]
    E  <- sweep(-P, 2, s$q[-1L], "+")
    G  <- crossprod(E, bk$U)                         # (M - 1) x L_k
    g[bk$idx] <- g[bk$idx] + s$wt * as.vector(G)
    for (m in seq_len(M1)) {
      hd[bk$idx[m, ]] <- hd[bk$idx[m, ]] -
        s$wt * colSums(P[, m] * (1 - P[, m]) * bk$U^2)
      if (hessian) for (l in seq_len(M1)) {
        cf  <- P[, m] * ((m == l) - P[, l])
        blk <- -s$wt * crossprod(bk$U, cf * bk$U)
        H[bk$idx[m, ], bk$idx[l, ]] <- H[bk$idx[m, ], bk$idx[l, ]] + blk
      }
    }
  }
  list(g = g, h = hd, H = H)
}

# The prior's pseudo-observations for a pooled outcome without covariates,
# whose M-step works on one row per (class, category) cell rather than one
# per case: one row per class at its indicator, weight alpha / K, target the
# marginal q. (With covariates the M-steps fold the prior into the case rows
# through `share`.)
.distal_cat_prior_rows <- function(s) {
  list(U = diag(s$K), w = rep(s$wt, s$K),
       Y = matrix(s$q, s$K, s$M, byrow = TRUE))
}
