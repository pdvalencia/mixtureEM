# ==============================================================================
# Full-information maximum likelihood for missing class predictors
#
# `missing_predictors = "fiml"` on add_covariates(). The step-3 model becomes
#
#   f(x_n; mu, Sigma) P(g | x_n; gamma) * sum_w A1[i, w] log sum_k P(k | x; beta) Cn[k, w],
#
# beside the multinomial class regression the step always fits (Little, 1992,
# sec. 4; Ibrahim, 1990). The predictors split in two:
#
#   * the categorical block: every factor, and every 0/1 variable, that has a
#     missing value somewhere. `g` is the cell of their cross-classification,
#     modelled by a saturated multinomial logit on the normal block (`gamma`,
#     the first cell the reference). A case missing one of them is summed over
#     the cells that agree with what it does observe (Ibrahim's method of
#     weights).
#   * the normal block: everything else, a class-invariant multivariate normal.
#     A complete factor's dummies sit here; being observed in every case, they
#     are conditioned on, not modelled, and the same holds for any complete
#     continuous predictor once the normal block's moments are free.
#
# With every predictor observed, neither factor involves beta, so beta's
# maximum is the listwise one exactly; (mu, Sigma) are the sample moments and
# gamma the multinomial fit of the cells. A case with a normal-block predictor
# missing contributes the integral of its class term (and its cell term) over
# the conditional normal of what it is missing given what it has: a
# Gauss-Hermite product rule on that conditional normal's Cholesky factor
# (.fiml_nodes_per_dim nodes per missing predictor), cases grouped by which
# predictors they miss.
#
# Gradient. By Fisher's identity the score of the integrated likelihood is the
# posterior mean of the complete-data score, the posterior being over the
# nodes, the cells and the classes. So every parameter's score is a weighted
# sum over the expanded rows (one per case, node and compatible cell): the
# class regression's is the multinomial score with the rows' posterior class
# weights, the cell model's the multinomial score of the row's cell, the
# normal's the complete-data normal score at each node. The Hessian is a
# central difference of that gradient; the parameters are few.
#
# Parameter vector: beta's free rows class-major, covariate fastest (the
# layout .step3_newton_polish() uses), then mu, then the lower triangle of
# Sigma's Cholesky factor column by column with its diagonal on the log scale,
# then gamma's free rows cell-major, (intercept, normal block) fastest.
# ==============================================================================

# Nodes per missing predictor, by how many a case misses (1, 2, 3); more than
# three in one case is refused (.fiml_check_predictors()).
.fiml_nodes_per_dim <- c(20L, 10L, 7L)

# Largest cross-classification of incomplete categorical predictors modelled.
.fiml_max_cells <- 24L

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

# Which columns form the categorical block, and its cells. `Z` is the
# predictor matrix (factors already dummy-coded); its `covariate_terms`
# attribute names the variable each column came from, and without it every
# column is its own variable. A variable is categorical when it has a missing
# value and is either a factor (several dummies, or a `covariate_levels`
# entry) or a single 0/1 column. Returns the normal block's columns `nb`, the
# categorical variables (`terms`: their columns and level labels), the cell
# table `cells` (one row per cell, a level index per variable, the first
# variable fastest), each cell's values of the categorical columns `cell_x`,
# and each case's observed level per variable `lev` (NA where missing).
.fiml_layout <- function(Z) {
  p     <- ncol(Z)
  nm    <- colnames(Z) %||% paste0("x", seq_len(p))
  terms <- attr(Z, "covariate_terms")
  if (length(terms) != p) terms <- nm
  lvl_attr <- attr(Z, "covariate_levels")
  by_term  <- split(seq_len(p), factor(terms, levels = unique(terms)))
  is_cat <- vapply(names(by_term), function(t) {
    j <- by_term[[t]]
    if (!anyNA(Z[, j])) return(FALSE)
    if (length(j) > 1L || !is.null(lvl_attr[[t]])) return(TRUE)
    v <- Z[!is.na(Z[, j]), j]
    length(v) > 0L && all(v %in% c(0, 1))
  }, logical(1))
  cat_terms <- by_term[is_cat]
  cat_cols  <- unlist(cat_terms, use.names = FALSE)
  out <- list(nb = setdiff(seq_len(p), cat_cols), cat_cols = cat_cols,
              terms = list(), cells = NULL, cell_x = NULL, lev = NULL)
  if (!length(cat_terms)) return(out)
  n   <- nrow(Z)
  lev <- matrix(NA_integer_, n, length(cat_terms))
  for (t in seq_along(cat_terms)) {
    j  <- cat_terms[[t]]
    Zt <- Z[, j, drop = FALSE]
    seen <- stats::complete.cases(Zt)
    if (any(Zt[seen, ] != 0 & Zt[seen, ] != 1) || any(rowSums(Zt[seen, , drop = FALSE]) > 1))
      stop(sprintf(paste0("`missing_predictors = \"fiml\"`: the columns of ",
                          "'%s' are not a dummy coding (one 1 at most per case)."),
                   names(cat_terms)[t]), call. = FALSE)
    lev[seen, t] <- 1L + as.integer(Zt[seen, , drop = FALSE] %*% seq_along(j))
    labs <- lvl_attr[[names(cat_terms)[t]]]
    if (length(labs) != length(j) + 1L)
      labs <- if (length(j) == 1L) c("0", "1") else c("ref", nm[j])
    out$terms[[t]] <- list(name = names(cat_terms)[t], cols = j, levels = labs)
  }
  L     <- vapply(out$terms, function(t) length(t$levels), integer(1))
  cells <- as.matrix(expand.grid(lapply(L, seq_len)))
  dimnames(cells) <- list(NULL, names(cat_terms))
  cell_x <- matrix(0, nrow(cells), length(cat_cols))
  pos <- 0L
  for (t in seq_along(out$terms)) {
    k <- length(out$terms[[t]]$cols)
    for (a in seq_len(k)) cell_x[, pos + a] <- as.numeric(cells[, t] == a + 1L)
    pos <- pos + k
  }
  out$cells <- cells; out$cell_x <- cell_x; out$lev <- lev
  out
}

# What FIML can and cannot take, checked before step 3 runs. `Z` is the
# predictor matrix (one column per coefficient, factors already dummy-coded).
.fiml_check_predictors <- function(Z, correction, steps, target_class) {
  if (steps == 3L && identical(correction, "BCH"))
    stop("`missing_predictors = \"fiml\"` needs `correction = \"ML\"` or ",
         "\"none\": the BCH weights are negative for some cases, so there is ",
         "no likelihood to integrate over a missing predictor.", call. = FALSE)
  if (!is.null(target_class))
    stop("`missing_predictors = \"fiml\"` is not available with ",
         "`target_class` yet.", call. = FALSE)
  terms <- attr(Z, "covariate_terms"); lv <- attr(Z, "covariate_levels")
  Z <- as.matrix(Z)
  attr(Z, "covariate_terms") <- terms; attr(Z, "covariate_levels") <- lv
  if (all(rowSums(is.na(Z)) == ncol(Z)))
    stop("Every case is missing every predictor.", call. = FALSE)
  lay <- .fiml_layout(Z)
  if (length(lay$terms)) {
    nc <- nrow(lay$cells)
    nms <- paste(vapply(lay$terms, `[[`, "", "name"), collapse = ", ")
    if (nc > .fiml_max_cells)
      stop(sprintf(paste0(
        "`missing_predictors = \"fiml\"`: the categorical predictors with ",
        "missing values (%s) cross into %d combinations; at most %d are ",
        "modelled. Use \"listwise\", or merge levels."), nms, nc,
        .fiml_max_cells), call. = FALSE)
    key  <- function(m) apply(m, 1L, paste, collapse = "\r")
    full <- stats::complete.cases(lay$lev)
    seen <- unique(key(lay$lev[full, , drop = FALSE]))
    if (length(seen) < nc)
      stop(sprintf(paste0(
        "`missing_predictors = \"fiml\"`: %d of the %d combinations of %s ",
        "never occur among the cases that observe them all, so their share ",
        "cannot be estimated. Use \"listwise\", or merge levels."),
        nc - length(seen), nc, nms), call. = FALSE)
  }
  most <- if (length(lay$nb))
    max(rowSums(is.na(Z[, lay$nb, drop = FALSE]))) else 0L
  if (most > length(.fiml_nodes_per_dim))
    stop(sprintf(paste0(
      "A case misses %d numeric predictors; `missing_predictors = \"fiml\"` ",
      "integrates over at most %d per case. Use \"listwise\", or drop the ",
      "cases missing most of them."), most, length(.fiml_nodes_per_dim)),
      call. = FALSE)
  invisible(TRUE)
}

.fiml_unpack <- function(th, ctx) {
  K  <- ctx$K; p <- ctx$p; pn <- ctx$pn; nc <- ctx$nc
  D  <- p + 1L
  nb <- (K - 1L) * D
  nl <- pn * (pn + 1L) / 2
  beta <- rbind(matrix(th[seq_len(nb)], K - 1L, D, byrow = TRUE), 0)
  mu <- th[nb + seq_len(pn)]
  L  <- matrix(0, pn, pn)
  L[lower.tri(L, diag = TRUE)] <- th[nb + pn + seq_len(nl)]
  diag(L) <- exp(diag(L))
  gamma <- if (nc > 1L)
    rbind(0, matrix(th[nb + pn + nl + seq_len((nc - 1L) * (pn + 1L))],
                    nc - 1L, pn + 1L, byrow = TRUE)) else NULL
  list(beta = beta, mu = mu, L = L, S = L %*% t(L), gamma = gamma)
}

.fiml_pack <- function(beta, mu, S, gamma = NULL) {
  K <- nrow(beta)
  Lv <- if (length(mu)) {
    L <- t(chol(S))
    diag(L) <- log(diag(L))
    L[lower.tri(L, diag = TRUE)]
  } else numeric(0)
  c(as.vector(t(beta[seq_len(K - 1L), , drop = FALSE])), mu, Lv,
    if (!is.null(gamma)) as.vector(t(gamma[-1L, , drop = FALSE])))
}

# The expanded rows at (mu, S): each case once per node of its missing
# normal-block predictors (once if it misses none) and once per cell its
# observed categorical predictors allow, with the categorical columns filled
# from the cell. `cell` is each row's cell (1 with no categorical block).
.fiml_expand <- function(ctx, mu, S) {
  Z <- ctx$Z; nbc <- ctx$lay$nb
  Xs <- list(); cs <- list(); ws <- list(); gs <- list()
  for (g in ctx$groups) {
    i  <- g$rows
    Zi <- Z[i, , drop = FALSE]
    rep_i <- seq_along(i); om <- rep(1, length(i))
    if (length(g$m)) {
      m <- g$m; o <- g$o                       # normal-block positions
      if (length(o)) {
        A  <- S[m, o, drop = FALSE] %*% solve(S[o, o, drop = FALSE])
        cm <- sweep(sweep(Zi[, nbc[o], drop = FALSE], 2, mu[o]) %*% t(A), 2,
                    mu[m], "+")
        cS <- S[m, m, drop = FALSE] - A %*% S[o, m, drop = FALSE]
      } else {
        cm <- matrix(mu[m], length(i), length(m), byrow = TRUE)
        cS <- S[m, m, drop = FALSE]
      }
      Lc  <- t(chol((cS + t(cS)) / 2))
      off <- g$nodes %*% t(Lc)                  # Q x |m|
      Q   <- nrow(off)
      rep_i <- rep(seq_along(i), each = Q)
      Zi  <- Zi[rep_i, , drop = FALSE]
      Zi[, nbc[m]] <- cm[rep_i, , drop = FALSE] +
        off[rep(seq_len(Q), times = length(i)), , drop = FALSE]
      om <- rep(g$weights, times = length(i))
    }
    cell <- rep(1L, length(rep_i))
    if (!is.null(g$cells)) {                    # case x compatible cells
      nk  <- ncol(g$cells)
      rr  <- rep(seq_along(rep_i), each = nk)
      cell <- as.vector(t(g$cells[rep_i, , drop = FALSE]))
      Zi  <- Zi[rr, , drop = FALSE]
      Zi[, ctx$lay$cat_cols] <- ctx$lay$cell_x[cell, , drop = FALSE]
      rep_i <- rep_i[rr]; om <- om[rr]
    }
    Xs[[length(Xs) + 1L]] <- Zi
    cs[[length(cs) + 1L]] <- i[rep_i]
    ws[[length(ws) + 1L]] <- om
    gs[[length(gs) + 1L]] <- cell
  }
  list(X = do.call(rbind, Xs), case = unlist(cs), omega = unlist(ws),
       cell = unlist(gs))
}

# Cases grouped by which normal-block predictors and which categorical
# variables they miss, each group with its node grid and, where there is a
# categorical block, each case's compatible cells (one row per case).
.fiml_groups <- function(Z, lay) {
  Mn  <- is.na(Z[, lay$nb, drop = FALSE])
  Mc  <- if (is.null(lay$lev)) matrix(FALSE, nrow(Z), 0L) else is.na(lay$lev)
  key <- paste(apply(Mn, 1L, function(r) paste(which(r), collapse = ",")),
               apply(Mc, 1L, function(r) paste(which(r), collapse = ",")))
  lapply(unique(key), function(k) {
    rows <- which(key == k)
    m <- which(Mn[rows[1L], ])
    o <- setdiff(seq_along(lay$nb), m)
    out <- list(rows = rows, m = m, o = o)
    if (length(m)) {
      gh <- .fiml_gh(.fiml_nodes_per_dim[length(m)])
      out$nodes   <- as.matrix(expand.grid(rep(list(gh$x), length(m))))
      out$weights <- apply(as.matrix(expand.grid(rep(list(gh$w), length(m)))),
                           1L, prod)
    }
    if (!is.null(lay$cells)) {
      ob <- which(!Mc[rows[1L], ])
      ck <- if (length(ob))
        apply(lay$cells[, ob, drop = FALSE], 1L, paste, collapse = "\r") else
        rep("all", nrow(lay$cells))
      rk <- if (length(ob))
        apply(lay$lev[rows, ob, drop = FALSE], 1L, paste, collapse = "\r") else
        rep("all", length(rows))
      idx <- split(seq_len(nrow(lay$cells)), factor(ck, levels = unique(ck)))
      out$cells <- do.call(rbind, idx[rk])
      dim(out$cells) <- c(length(rows), length(idx[[1L]]))
    }
    out
  })
}

# Objective (penalised by the latent prior on beta, as every step 3 is), its
# gradient and the per-case scores at `th`. `ctx` carries the data.
.fiml_eval <- function(th, ctx, what = c("value", "gradient", "scores",
                                         "posterior", "class_scores")) {
  what <- match.arg(what)
  K <- ctx$K; p <- ctx$p; D <- p + 1L; n <- nrow(ctx$Z)
  pn <- ctx$pn; nbc <- ctx$lay$nb
  q  <- .fiml_unpack(th, ctx)
  ex <- .fiml_expand(ctx, q$mu, q$S)
  Dm <- cbind(1, ex$X)
  P  <- softmax_rows(Dm %*% t(q$beta))                 # N x K
  om <- ex$omega
  if (!is.null(q$gamma)) {
    Dn <- cbind(1, ex$X[, nbc, drop = FALSE])
    Pc <- softmax_rows(Dn %*% t(q$gamma))              # N x cells
    om <- om * Pc[cbind(seq_len(nrow(Pc)), ex$cell)]
  }
  # Step 3: the assigned class's probability through the classification
  # table, one column per assigned class. Two-step: the case's own item
  # likelihood under each class (`Lik`, rows rescaled; `shift` restores them).
  G <- if (is.null(ctx$Lik))
    rowsum(om * (P %*% ctx$Cn), ex$case, reorder = TRUE)  # n x K
  else
    rowsum(om * rowSums(P * ctx$Lik[ex$case, , drop = FALSE]), ex$case,
           reorder = TRUE)                                # n x 1
  G  <- pmax(G, 1e-300)
  # The normal's own log-density at each case's observed part: Fisher's
  # identity covers it in the gradient, but the value needs it explicitly.
  lf <- numeric(n)
  for (g in ctx$groups) {
    o <- g$o
    if (!length(o)) next
    R  <- chol(q$S[o, o, drop = FALSE])
    E  <- sweep(ctx$Z[g$rows, nbc[o], drop = FALSE], 2, q$mu[o])
    Zs <- t(backsolve(R, t(E), transpose = TRUE))
    lf[g$rows] <- -0.5 * rowSums(Zs^2) - sum(log(diag(R))) -
      length(o) / 2 * log(2 * pi)
  }
  ll_case <- lf + rowSums(ctx$A1 * log(G)) + ctx$shift
  prior <- if (ctx$alpha > 0 && nrow(ctx$U))
    (ctx$alpha / (K * nrow(ctx$U))) *
      sum(log(softmax_rows(ctx$U %*% t(q$beta)))) else 0
  if (what == "value") return(sum(ctx$w * ll_case) + prior)

  # Posterior weight of each expanded row and class.
  Rw   <- if (is.null(ctx$Lik)) (ctx$A1 / G) %*% t(ctx$Cn)  # n x K (true class)
          else ctx$Lik / as.vector(G)
  qjk  <- om * P * Rw[ex$case, , drop = FALSE]           # N x K
  if (what == "posterior")
    return(list(post = rowsum(qjk, ex$case, reorder = TRUE), ll_case = ll_case,
                S = q$S, mu = q$mu, beta = q$beta))
  # Each row's complete-data score of the predictor model (normal block,
  # cells), before weighting by the row's posterior.
  Nr <- NULL
  if (pn) {
    Si <- chol2inv(chol(q$S))
    Ea <- sweep(ex$X[, nbc, drop = FALSE], 2, q$mu) %*% Si  # N x pn, Sinv (x - mu)
    # d/dSigma of log N (independent entries) = (a a' - Sinv) / 2; to the
    # log-Cholesky coordinates: dl/dL = 2 G L, diagonal times L_ii.
    li <- which(lower.tri(q$L, diag = TRUE), arr.ind = TRUE)
    SL <- matrix(0, nrow(ex$X), nrow(li))
    for (t in seq_len(nrow(li))) {
      r <- li[t, 1L]; cc <- li[t, 2L]
      v <- 0
      for (mm in seq_len(pn)) {
        Gm <- 0.5 * (Ea[, r] * Ea[, mm] - Si[r, mm])
        v  <- v + 2 * Gm * q$L[mm, cc]
      }
      if (r == cc) v <- v * q$L[r, cc]
      SL[, t] <- v
    }
    Nr <- cbind(Ea, SL)
  }
  # Cell model: the multinomial score of the row's own cell.
  if (!is.null(q$gamma))
    Nr <- cbind(Nr, do.call(cbind, lapply(2:ctx$nc, function(cc)
      Dn * (as.numeric(ex$cell == cc) - Pc[, cc]))))
  # Case scores under posterior row weights `qq` (N x K). The class
  # regression's row score for class k < K is Dm (q_jk - qdot_j P_jk); the
  # predictor model's is qdot_j times its complete-data score.
  case_scores <- function(qq) {
    qd <- rowSums(qq)
    Sb <- do.call(cbind, lapply(seq_len(K - 1L), function(k)
      Dm * (qq[, k] - qd * P[, k])))
    rowsum(cbind(Sb, if (!is.null(Nr)) Nr * qd), ex$case, reorder = TRUE)
  }
  # The same, one true class at a time (they sum to the case scores).
  if (what == "class_scores")
    return(lapply(seq_len(K), function(k) {
      qq <- qjk * 0; qq[, k] <- qjk[, k]; case_scores(qq)
    }))
  S_case <- case_scores(qjk)                                # n x npar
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

# `loglik` (n x K, the measurement model's log-density of each case under
# each class) switches to the two-step objective: A1 becomes one column of
# ones and the class term is sum_k P(k | x) f(y_i | k).
.fiml_context <- function(Z, A1, Cn, w, alpha, loglik = NULL) {
  terms <- attr(Z, "covariate_terms"); lv <- attr(Z, "covariate_levels")
  Z <- as.matrix(Z)
  attr(Z, "covariate_terms") <- terms; attr(Z, "covariate_levels") <- lv
  lay <- .fiml_layout(Z)
  K <- if (is.null(loglik)) ncol(A1) else ncol(loglik)
  cc <- stats::complete.cases(Z) & w > 0
  Lik <- shift <- NULL
  if (!is.null(loglik)) {
    K <- ncol(loglik)
    shift <- apply(loglik, 1L, max)
    Lik <- exp(loglik - shift)
    A1  <- matrix(1, nrow(loglik), 1L)
  }
  list(Z = Z, A1 = A1, Cn = Cn %||% diag(K), Lik = Lik, shift = shift %||% 0,
       w = w, alpha = alpha, K = K,
       p = ncol(Z), pn = length(lay$nb),
       nc = if (is.null(lay$cells)) 1L else nrow(lay$cells), lay = lay,
       groups = .fiml_groups(Z, lay),
       U = unique(cbind(1, Z[cc, , drop = FALSE])))
}

# Maximise from `beta0` (K x D, last row zero), the complete cases' moments
# and the observed cell shares: BFGS on the analytic gradient, then Newton
# steps on the numerical Hessian until the step is negligible.
.fiml_maximise <- function(ctx, beta0) {
  Zn <- ctx$Z[, ctx$lay$nb, drop = FALSE]
  mu0 <- S0 <- NULL
  if (ctx$pn) {
    cc  <- stats::complete.cases(Zn)
    mu0 <- colMeans(Zn, na.rm = TRUE)
    S0  <- if (sum(cc) > ncol(Zn) + 1L) stats::cov(Zn[cc, , drop = FALSE]) else
      diag(apply(Zn, 2, stats::var, na.rm = TRUE), ncol(Zn))
    if (inherits(try(chol(S0), silent = TRUE), "try-error"))
      S0 <- diag(diag(S0), ncol(Zn))
  }
  g0 <- NULL
  if (ctx$nc > 1L) {
    lev  <- ctx$lay$lev
    full <- stats::complete.cases(lev)
    key  <- function(m) apply(m, 1L, paste, collapse = "\r")
    cnt  <- tabulate(match(key(lev[full, , drop = FALSE]), key(ctx$lay$cells)),
                     ctx$nc) + 0.5
    g0 <- cbind(log(cnt / cnt[1L]), matrix(0, ctx$nc, ctx$pn))
  }
  th <- .fiml_pack(beta0, mu0, S0, g0)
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
# uncorrected step 3), `w` the step-3 weights, `w1` step 1's. `two_step`:
# the two-step estimator instead (Bakk & Kuha, 2018), the measurement model
# held at step 1 and the class term each case's item likelihood; its
# "corrected" variance is their pseudo-ML one (observed information plus
# step 1's term), as .twostep_covariate_vcov() computes it.
.fiml_step3 <- function(model_state, X, Z, A1, Cn, w, se, assignment, w1,
                        resp1, two_step = FALSE) {
  sm <- model_state$sm
  K  <- model_state$n_components
  alpha <- .bayes_alpha(sm, "latent")
  ctx <- .fiml_context(Z, A1, Cn, w, alpha,
                       loglik = if (two_step) log_likelihood(model_state$mm, X))
  beta0 <- sm$parameters$beta
  beta0 <- sweep(beta0, 2, beta0[K, ], "-")
  fit <- .fiml_maximise(ctx, beta0)
  th  <- fit$theta
  pst <- .fiml_eval(th, ctx, "posterior")
  q   <- .fiml_unpack(th, ctx)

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
    if (identical(se, "hessian") || (two_step && identical(se, "corrected"))) {
      V <- Hinv
      method <- if (two_step)
        "Two-step observed information (step 2 only; FIML over missing predictors)"
      else "Observed information (step 3 only; FIML over missing predictors)"
    }
    if (!identical(se, "hessian")) {
      lab <- if (isTRUE(sm$has_survey_design)) "survey-linearized" else "robust"
      if (!(two_step && identical(se, "corrected"))) {
        S  <- .fiml_eval(th, ctx, "scores") * .meat_weights(w, wtype)
        survey <- isTRUE(sm$has_survey_design) && length(sm$strata) == nrow(S) &&
          length(sm$cluster) == nrow(S)
        V <- Hinv %*% (.score_meat(S, sm$strata, sm$cluster, survey,
                                   n = .meat_n(w, wtype)) - Hp) %*% Hinv
        method <- sprintf("%s sandwich (%s; FIML over missing predictors)",
                          if (two_step) "Two-step" else "Step-3", lab)
      }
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
          Cmat <- if (two_step) {
            # Exact form of the same derivative. Step 1 moves the score only
            # through each case's item log-likelihood l_ik, which reweights
            # the posterior: d g / d th1 = sum_i sum_k A_ik (dl_ik - dl_i.)',
            # A_ik the case's score carried by true class k and dl_i. the
            # posterior mean of dl_ik. Only the measurement density is
            # differenced, not the integrated likelihood.
            CS   <- .fiml_eval(th, ctx, "class_scores")
            post <- pst$post / rowSums(pst$post)
            vapply(seq_along(th1), function(m) {
              a <- th1; a[m] <- a[m] + h1[m]
              b <- th1; b[m] <- b[m] - h1[m]
              dl <- (log_likelihood(.step1_unpack(model_state, a)$mm, X) -
                     log_likelihood(.step1_unpack(model_state, b)$mm, X)) /
                (2 * h1[m])
              dc <- (dl - rowSums(post * dl)) * w
              Reduce(`+`, lapply(seq_len(K), function(k)
                colSums(CS[[k]] * dc[, k])))
            }, numeric(length(th)))
          } else vapply(seq_along(th1), function(m) {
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
          method <- if (two_step)
            sprintf(paste("Two-step pseudo-ML (Bakk and Kuha, 2018; %s step 1;",
                          "FIML over missing predictors)"), d1$method)
          else sprintf(paste("Bakk-Oberski-Vermunt corrected (%s step 3,",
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
  pn <- ctx$pn
  nmz <- colnames(Z) %||% paste0("x", seq_len(ctx$p))
  nm  <- nmz[ctx$lay$nb]
  li  <- which(lower.tri(q$L, diag = TRUE), arr.ind = TRUE)
  nl  <- nrow(li)
  nat <- function(t) {
    u <- .fiml_unpack(t, ctx)
    c(u$mu, u$S[li])
  }
  Vx <- NULL
  if (!is.null(V) && pn) {
    Jx <- vapply(seq_along(th), function(j) {
      h <- 1e-6 * max(1, abs(th[j]))
      a <- th; a[j] <- a[j] + h
      b <- th; b[j] <- b[j] - h
      (nat(a) - nat(b)) / (2 * h)
    }, numeric(pn + nl))
    dim(Jx) <- c(pn + nl, length(th))
    Vx <- Jx %*% V %*% t(Jx)
  }
  pm <- list(
    mean = stats::setNames(q$mu, nm),
    covariance = matrix(q$S, pn, pn, dimnames = list(nm, nm)),
    vcov = Vx,
    labels = c(if (pn) paste0("mean(", nm, ")"),
               if (pn) ifelse(li[, 1L] == li[, 2L], sprintf("var(%s)", nm[li[, 1L]]),
                              sprintf("cov(%s, %s)", nm[li[, 2L]], nm[li[, 1L]]))),
    n_incomplete = sum(!stats::complete.cases(Z)),
    nodes = .fiml_nodes_per_dim,
    converged = fit$converged)
  if (ctx$nc > 1L) {
    # The cell model: a multinomial logit of each combination of the
    # categorical predictors against the first, on the normal block.
    lay <- ctx$lay
    lab <- apply(lay$cells, 1L, function(cr) paste(vapply(seq_along(cr),
      function(t) sprintf("%s=%s", lay$terms[[t]]$name,
                          lay$terms[[t]]$levels[cr[t]]), ""), collapse = ", "))
    gi <- nb + pn + nl + seq_len((ctx$nc - 1L) * (pn + 1L))
    pm$categorical <- list(
      coefficients = matrix(q$gamma[-1L, , drop = FALSE], ctx$nc - 1L, pn + 1L,
                            dimnames = list(lab[-1L], c("(Intercept)", nm))),
      reference = lab[1L],
      vcov = if (!is.null(V)) V[gi, gi, drop = FALSE],
      variables = vapply(lay$terms, `[[`, "", "name"))
  }
  sm$parameters$predictor_model <- pm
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
