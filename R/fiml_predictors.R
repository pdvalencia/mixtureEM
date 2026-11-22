# ==============================================================================
# Full-information maximum likelihood for missing class predictors
#
# `missing_predictors = "fiml"` on add_covariates(). The step-3 model becomes
#
#   f(x; mu, Sigma) * sum_w A1[i, w] log sum_k P(k | x; beta) Cn[k, w],
#
# a class-invariant multivariate normal for the predictors x beside the
# multinomial class regression the step always fits (Little, 1992, sec. 4;
# Ibrahim, 1990). With every predictor observed, the first factor does not
# involve beta, so beta's maximum is the listwise one exactly and (mu, Sigma)
# are the sample moments; a case with a predictor missing contributes the
# integral of its class term over the conditional normal of what it is
# missing given what it has. The integral is a Gauss-Hermite product rule on
# that conditional normal's Cholesky factor (.fiml_nodes_per_dim nodes per
# missing predictor), cases grouped by which predictors they miss.
#
# Gradient. By Fisher's identity the score of the integrated likelihood is
# the posterior mean of the complete-data score, the posterior being over the
# nodes and the classes. So every parameter's score is a weighted sum over
# the expanded rows (one per case and node): the class regression's is the
# multinomial score with the rows' posterior class weights, the normal's is
# the complete-data normal score at each node. The Hessian is a central
# difference of that gradient; the parameters are few.
#
# Parameter vector: beta's free rows class-major, covariate fastest (the
# layout .step3_newton_polish() uses), then mu, then the lower triangle of
# Sigma's Cholesky factor column by column with its diagonal on the log scale.
# ==============================================================================

# Nodes per missing predictor, by how many a case misses (1, 2, 3); more than
# three in one case is refused (.fiml_check_predictors()).
.fiml_nodes_per_dim <- c(20L, 10L, 7L)

# Gauss-Hermite nodes and weights for N(0, 1) (Golub and Welsch, 1969), the
# weights summing to one.
.fiml_gh <- function(nq) {
  if (nq == 1L) return(list(x = 0, w = 1))
  b <- sqrt(seq_len(nq - 1L) / 2)
  J <- matrix(0, nq, nq)
  J[cbind(seq_len(nq - 1L), 2:nq)] <- b
  J[cbind(2:nq, seq_len(nq - 1L))] <- b
  e <- eigen(J, symmetric = TRUE)
  list(x = e$values * sqrt(2), w = e$vectors[1L, ]^2)
}

# What FIML can and cannot take, checked before step 3 runs. `Z` is the
# predictor matrix (one column per coefficient, factors already dummy-coded).
.fiml_check_predictors <- function(Z, correction, steps, target_class) {
  if (steps != 3L)
    stop("`missing_predictors = \"fiml\"` is available with the three-step ",
         "(`steps = 3`) only so far.", call. = FALSE)
  if (identical(correction, "BCH"))
    stop("`missing_predictors = \"fiml\"` needs `correction = \"ML\"` or ",
         "\"none\": the BCH weights are negative for some cases, so there is ",
         "no likelihood to integrate over a missing predictor.", call. = FALSE)
  if (!is.null(target_class))
    stop("`missing_predictors = \"fiml\"` is not available with ",
         "`target_class` yet.", call. = FALSE)
  Z <- as.matrix(Z)
  miss_cols <- which(colSums(is.na(Z)) > 0L)
  binary <- miss_cols[vapply(miss_cols, function(j) {
    v <- Z[!is.na(Z[, j]), j]
    length(v) > 0L && all(v %in% c(0, 1))
  }, logical(1))]
  if (length(binary))
    stop(sprintf(paste0(
      "`missing_predictors = \"fiml\"` models the predictors as normal, and ",
      "%s %s binary (a factor's dummy or a 0/1 variable) with missing values. ",
      "Use \"listwise\" for now."),
      paste(sQuote(colnames(Z)[binary] %||% paste0("column ", binary), FALSE),
            collapse = ", "),
      if (length(binary) == 1L) "is" else "are"), call. = FALSE)
  most <- max(rowSums(is.na(Z)))
  if (most > length(.fiml_nodes_per_dim))
    stop(sprintf(paste0(
      "A case misses %d predictors; `missing_predictors = \"fiml\"` ",
      "integrates over at most %d per case. Use \"listwise\", or drop the ",
      "cases missing most of them."), most, length(.fiml_nodes_per_dim)),
      call. = FALSE)
  if (all(rowSums(is.na(Z)) == ncol(Z)))
    stop("Every case is missing every predictor.", call. = FALSE)
  invisible(TRUE)
}

.fiml_unpack <- function(th, K, p) {
  D  <- p + 1L
  nb <- (K - 1L) * D
  beta <- rbind(matrix(th[seq_len(nb)], K - 1L, D, byrow = TRUE), 0)
  mu <- th[nb + seq_len(p)]
  L  <- matrix(0, p, p)
  L[lower.tri(L, diag = TRUE)] <- th[-seq_len(nb + p)]
  diag(L) <- exp(diag(L))
  list(beta = beta, mu = mu, L = L, S = L %*% t(L))
}

.fiml_pack <- function(beta, mu, S) {
  K <- nrow(beta)
  L <- t(chol(S))
  diag(L) <- log(diag(L))
  c(as.vector(t(beta[seq_len(K - 1L), , drop = FALSE])), mu,
    L[lower.tri(L, diag = TRUE)])
}

# The expanded rows at (mu, S): each complete case once (weight 1), each
# incomplete case once per node with its missing block at the node.
.fiml_expand <- function(Z, mu, S, groups) {
  n <- nrow(Z); p <- ncol(Z)
  Xs <- list(); cs <- list(); ws <- list()
  for (g in groups) {
    i <- g$rows
    if (!length(g$m)) {
      Xs[[length(Xs) + 1L]] <- Z[i, , drop = FALSE]
      cs[[length(cs) + 1L]] <- i
      ws[[length(ws) + 1L]] <- rep(1, length(i))
      next
    }
    m <- g$m; o <- g$o
    Zi <- Z[i, , drop = FALSE]
    if (length(o)) {
      A  <- S[m, o, drop = FALSE] %*% solve(S[o, o, drop = FALSE])
      cm <- sweep(sweep(Zi[, o, drop = FALSE], 2, mu[o]) %*% t(A), 2, mu[m], "+")
      cS <- S[m, m, drop = FALSE] - A %*% S[o, m, drop = FALSE]
    } else {
      cm <- matrix(mu[m], length(i), length(m), byrow = TRUE)
      cS <- S[m, m, drop = FALSE]
    }
    Lc  <- t(chol((cS + t(cS)) / 2))
    off <- g$nodes %*% t(Lc)                    # Q x |m|
    Q   <- nrow(off)
    Xr  <- Zi[rep(seq_along(i), each = Q), , drop = FALSE]
    Xr[, m] <- cm[rep(seq_along(i), each = Q), , drop = FALSE] +
      off[rep(seq_len(Q), times = length(i)), , drop = FALSE]
    Xs[[length(Xs) + 1L]] <- Xr
    cs[[length(cs) + 1L]] <- rep(i, each = Q)
    ws[[length(ws) + 1L]] <- rep(g$weights, times = length(i))
  }
  list(X = do.call(rbind, Xs), case = unlist(cs), omega = unlist(ws))
}

# Cases grouped by which predictors they miss, each group with its node grid.
.fiml_groups <- function(Z) {
  M   <- is.na(Z)
  key <- apply(M, 1L, function(r) paste(which(r), collapse = ","))
  lapply(unique(key), function(k) {
    rows <- which(key == k)
    m <- which(M[rows[1L], ])
    o <- setdiff(seq_len(ncol(Z)), m)
    out <- list(rows = rows, m = m, o = o)
    if (length(m)) {
      gh <- .fiml_gh(.fiml_nodes_per_dim[length(m)])
      out$nodes   <- as.matrix(expand.grid(rep(list(gh$x), length(m))))
      out$weights <- apply(as.matrix(expand.grid(rep(list(gh$w), length(m)))),
                           1L, prod)
    }
    out
  })
}

# Objective (penalised by the latent prior on beta, as every step 3 is), its
# gradient and the per-case scores at `th`. `ctx` carries the data.
.fiml_eval <- function(th, ctx, what = c("value", "gradient", "scores",
                                         "posterior")) {
  what <- match.arg(what)
  K <- ctx$K; p <- ctx$p; D <- p + 1L; n <- nrow(ctx$Z)
  q  <- .fiml_unpack(th, K, p)
  ex <- .fiml_expand(ctx$Z, q$mu, q$S, ctx$groups)
  Dm <- cbind(1, ex$X)
  P  <- softmax_rows(Dm %*% t(q$beta))                 # N x K
  M  <- P %*% ctx$Cn                                    # N x K (assigned)
  G  <- rowsum(ex$omega * M, ex$case, reorder = TRUE)   # n x K
  G  <- pmax(G, 1e-300)
  # The normal's own log-density at each case's observed part: Fisher's
  # identity covers it in the gradient, but the value needs it explicitly.
  lf <- numeric(n)
  for (g in ctx$groups) {
    o <- g$o
    if (!length(o)) next
    R  <- chol(q$S[o, o, drop = FALSE])
    E  <- sweep(ctx$Z[g$rows, o, drop = FALSE], 2, q$mu[o])
    Zs <- t(backsolve(R, t(E), transpose = TRUE))
    lf[g$rows] <- -0.5 * rowSums(Zs^2) - sum(log(diag(R))) -
      length(o) / 2 * log(2 * pi)
  }
  ll_case <- lf + rowSums(ctx$A1 * log(G))
  prior <- if (ctx$alpha > 0 && nrow(ctx$U))
    (ctx$alpha / (K * nrow(ctx$U))) *
      sum(log(softmax_rows(ctx$U %*% t(q$beta)))) else 0
  if (what == "value") return(sum(ctx$w * ll_case) + prior)

  # Posterior weight of each expanded row and class.
  Rw   <- (ctx$A1 / G) %*% t(ctx$Cn)                    # n x K (true class)
  qjk  <- ex$omega * P * Rw[ex$case, , drop = FALSE]     # N x K
  if (what == "posterior")
    return(list(post = rowsum(qjk, ex$case, reorder = TRUE), ll_case = ll_case,
                S = q$S, mu = q$mu, beta = q$beta))
  qdot <- rowSums(qjk)
  # Class regression: row score for class k < K is Dm (q_jk - qdot_j P_jk).
  Sb <- do.call(cbind, lapply(seq_len(K - 1L), function(k)
    Dm * (qjk[, k] - qdot * P[, k])))
  # Normal: qdot_j times the complete-data score at the row.
  Si <- chol2inv(chol(q$S))
  Ea <- sweep(ex$X, 2, q$mu) %*% Si                      # N x p, Sinv (x - mu)
  Smu <- Ea * qdot
  # d/dSigma of log N (independent entries) = (a a' - Sinv) / 2; to the
  # log-Cholesky coordinates: dl/dL = 2 G L, diagonal times L_ii.
  li <- which(lower.tri(q$L, diag = TRUE), arr.ind = TRUE)
  SL <- matrix(0, nrow(ex$X), nrow(li))
  for (t in seq_len(nrow(li))) {
    r <- li[t, 1L]; cc <- li[t, 2L]
    v <- 0
    for (mm in seq_len(p)) {
      Gm <- 0.5 * (Ea[, r] * Ea[, mm] - Si[r, mm])
      v  <- v + 2 * Gm * q$L[mm, cc]
    }
    if (r == cc) v <- v * q$L[r, cc]
    SL[, t] <- v * qdot
  }
  S_case <- rowsum(cbind(Sb, Smu, SL), ex$case, reorder = TRUE)  # n x npar
  if (what == "scores") return(S_case)
  g <- colSums(S_case * ctx$w)
  if (ctx$alpha > 0 && nrow(ctx$U)) {
    pr <- .covariate_prior_derivs(q$beta, ctx$U, ctx$alpha, NULL)
    g[seq_len((K - 1L) * D)] <- g[seq_len((K - 1L) * D)] + pr$gradient
  }
  g
}

# Central-difference Hessian of the penalised objective, from its gradient.
.fiml_hessian <- function(th, ctx) {
  h <- 1e-5 * pmax(1, abs(th))
  H <- vapply(seq_along(th), function(j) {
    a <- th; a[j] <- a[j] + h[j]
    b <- th; b[j] <- b[j] - h[j]
    (.fiml_eval(a, ctx, "gradient") - .fiml_eval(b, ctx, "gradient")) / (2 * h[j])
  }, numeric(length(th)))
  (H + t(H)) / 2
}

.fiml_context <- function(Z, A1, Cn, w, alpha) {
  Z <- as.matrix(Z)
  K <- ncol(A1)
  cc <- stats::complete.cases(Z) & w > 0
  list(Z = Z, A1 = A1, Cn = Cn %||% diag(K), w = w, alpha = alpha, K = K,
       p = ncol(Z), groups = .fiml_groups(Z),
       U = unique(cbind(1, Z[cc, , drop = FALSE])))
}

# Maximise from `beta0` (K x D, last row zero) and the complete cases'
# moments: BFGS on the analytic gradient, then Newton steps on the numerical
# Hessian until the step is negligible.
.fiml_maximise <- function(ctx, beta0) {
  Z  <- ctx$Z
  cc <- stats::complete.cases(Z)
  mu0 <- colMeans(Z, na.rm = TRUE)
  S0  <- if (sum(cc) > ncol(Z) + 1L) stats::cov(Z[cc, , drop = FALSE]) else
    diag(apply(Z, 2, stats::var, na.rm = TRUE), ncol(Z))
  if (inherits(try(chol(S0), silent = TRUE), "try-error"))
    S0 <- diag(diag(S0), ncol(Z))
  th <- .fiml_pack(beta0, mu0, S0)
  # BFGS on the per-case mean, so its first step is of order one whatever n
  # is; a trial point where the predictors' covariance degenerates is
  # returned as infinitely bad and the line search backs off from it.
  nw <- sum(ctx$w)
  fn <- function(t) {
    v <- tryCatch(.fiml_eval(t, ctx, "value"), error = function(e) -Inf)
    if (is.finite(v)) -v / nw else Inf
  }
  gr <- function(t) -.fiml_eval(t, ctx, "gradient") / nw
  o <- stats::optim(th, fn, gr, method = "BFGS",
                    control = list(maxit = 1000L, reltol = 1e-14))
  th  <- o$par
  cur <- .fiml_eval(th, ctx, "value")
  H   <- NULL
  for (it in seq_len(10L)) {
    g <- .fiml_eval(th, ctx, "gradient")
    H <- .fiml_hessian(th, ctx)
    step <- tryCatch(solve(-H, g), error = function(e) NULL)
    if (is.null(step) || !all(is.finite(step))) break
    t <- 1
    repeat {
      new <- tryCatch(.fiml_eval(th + t * step, ctx, "value"),
                      error = function(e) -Inf)
      if (is.finite(new) && new >= cur - 1e-10) break
      t <- t / 2
      if (t < 1e-4) { t <- 0; break }
    }
    if (t == 0) break
    th  <- th + t * step
    cur <- new
    if (max(abs(t * step)) < 1e-9) { H <- .fiml_hessian(th, ctx); break }
  }
  list(theta = th, value = cur, H = H %||% .fiml_hessian(th, ctx),
       converged = isTRUE(o$convergence == 0))
}

# The FIML step 3 on a covariate sub-model: estimates, written-back
# posteriors, the step-3 log-likelihood per case and the variance. `Z` is the
# raw predictor matrix (NA where missing), `A1`/`Cn` the assigned-class
# matrix and classification table fit_ml() built (Cn = NULL for the
# uncorrected step 3), `w` the step-3 weights, `w1` step 1's.
.fiml_step3 <- function(model_state, X, Z, A1, Cn, w, se, assignment, w1,
                        resp1) {
  sm <- model_state$sm
  K  <- model_state$n_components
  alpha <- .bayes_alpha(sm, "latent")
  ctx <- .fiml_context(Z, A1, Cn, w, alpha)
  beta0 <- sm$parameters$beta
  beta0 <- sweep(beta0, 2, beta0[K, ], "-")
  fit <- .fiml_maximise(ctx, beta0)
  th  <- fit$theta
  pst <- .fiml_eval(th, ctx, "posterior")
  q   <- .fiml_unpack(th, K, ctx$p)

  sm$parameters$beta <- q$beta
  D  <- ctx$p + 1L
  nb <- (K - 1L) * D
  model_state$log_resp    <- log(pmax(pst$post / rowSums(pst$post), 1e-300))
  model_state$lower_bound <- pst$ll_case

  # Variance. "hessian": the inverse observed information of the penalised
  # objective; otherwise the sandwich over the case scores (the step-3 meat's
  # conventions, .score_meat()), less the prior's curvature as in
  # .step3_covariate_vcov(); "corrected" adds step 1's term through the
  # sensitivity of the total score to step 1's parameters.
  Hinv <- pinv(-fit$H)
  Hp <- matrix(0, length(th), length(th))
  if (alpha > 0 && nrow(ctx$U))
    Hp[seq_len(nb), seq_len(nb)] <- .covariate_prior_derivs(
      q$beta, ctx$U, alpha, NULL)$hessian
  wtype <- model_state$weight_type %||% "sampling"
  V <- NULL; method <- NULL
  if (!identical(se, "none")) {
    if (identical(se, "hessian")) {
      V <- Hinv
      method <- "Observed information (step 3 only; FIML over missing predictors)"
    } else {
      S  <- .fiml_eval(th, ctx, "scores") * .meat_weights(w, wtype)
      survey <- isTRUE(sm$has_survey_design) && length(sm$strata) == nrow(S) &&
        length(sm$cluster) == nrow(S)
      V <- Hinv %*% (.score_meat(S, sm$strata, sm$cluster, survey,
                                 n = .meat_n(w, wtype)) - Hp) %*% Hinv
      lab <- if (isTRUE(sm$has_survey_design)) "survey-linearized" else "robust"
      method <- sprintf("Step-3 sandwich (%s; FIML over missing predictors)", lab)
      if (identical(se, "corrected")) {
        th1 <- .step1_pack(model_state)
        if (is.null(th1) || !length(th1)) {
          .warn_step1_unavailable(model_state$mm)
        } else {
          modal <- identical(assignment, "modal") && !is.null(Cn)
          h1 <- .step1_fd_step * pmax(1, abs(th1))
          s3_of <- function(v) {
            ms <- .step1_unpack(model_state, v)
            ms$sm <- NULL
            r  <- exp(e_step(ms, X, NULL)$log_resp)
            A  <- if (modal) A1 else r
            Cv <- if (is.null(Cn)) NULL
                  else sweep(t(r * w1) %*% A, 1, colSums(r * w1), "/")
            cx <- ctx; cx$A1 <- A; cx$Cn <- Cv %||% diag(K)
            .fiml_eval(th, cx, "gradient")
          }
          Cmat <- vapply(seq_along(th1), function(m) {
            a <- th1; a[m] <- a[m] + h1[m]
            b <- th1; b[m] <- b[m] - h1[m]
            (s3_of(a) - s3_of(b)) / (2 * h1[m])
          }, numeric(length(th)))
          dim(Cmat) <- c(length(th), length(th1))
          S1 <- .step1_case_scores(model_state, X, th1, w1)
          d1 <- .step1_variance(model_state, X, th1, S1, w1,
                                if (length(th1) <= .step1_hessian_max)
                                  "hessian" else "outer")
          J <- Hinv %*% Cmat
          V <- V + J %*% d1$V %*% t(J)
          method <- sprintf(paste("Bakk-Oberski-Vermunt corrected (%s step 3,",
                                  "%s step 1; FIML over missing predictors)"),
                            lab, d1$method)
        }
      }
    }
    # Beta's block in the K*D layout, zero on the reference class.
    Vb <- matrix(0, K * D, K * D)
    Vb[seq_len(nb), seq_len(nb)] <- V[seq_len(nb), seq_len(nb), drop = FALSE]
    sm$parameters$V_robust <- Vb
    sm$parameters$V_method <- method
  }

  # The predictor model, on its natural scale, with the delta-method
  # covariance of (means, variances/covariances) from the log-Cholesky one.
  p  <- ctx$p
  li <- which(lower.tri(q$L, diag = TRUE), arr.ind = TRUE)
  nat <- function(t) {
    u <- .fiml_unpack(t, K, p)
    c(u$mu, u$S[li])
  }
  Vx <- NULL
  if (!is.null(V)) {
    Jx <- vapply(seq_along(th), function(j) {
      h <- 1e-6 * max(1, abs(th[j]))
      a <- th; a[j] <- a[j] + h
      b <- th; b[j] <- b[j] - h
      (nat(a) - nat(b)) / (2 * h)
    }, numeric(p + nrow(li)))
    Vx <- Jx %*% V %*% t(Jx)
  }
  nm <- colnames(Z) %||% paste0("x", seq_len(p))
  sm$parameters$predictor_model <- list(
    mean = stats::setNames(q$mu, nm),
    covariance = matrix(q$S, p, p, dimnames = list(nm, nm)),
    vcov = Vx,
    labels = c(paste0("mean(", nm, ")"),
               ifelse(li[, 1L] == li[, 2L], sprintf("var(%s)", nm[li[, 1L]]),
                      sprintf("cov(%s, %s)", nm[li[, 2L]], nm[li[, 1L]]))),
    n_incomplete = sum(!stats::complete.cases(Z)),
    nodes = .fiml_nodes_per_dim,
    converged = fit$converged)
  model_state$sm <- sm
  model_state
}

# Whether a step 3 runs the FIML branch: the fit asked for it, the structural
# model is a lone class regression, and a predictor is actually missing (with
# none missing the ordinary step 3 is the same estimate, and runs unchanged).
.fiml_active <- function(model_state, Y) {
  identical(model_state$missing_predictors, "fiml") &&
    inherits(model_state$sm, "covariate") && !is.null(Y) && anyNA(Y)
}
