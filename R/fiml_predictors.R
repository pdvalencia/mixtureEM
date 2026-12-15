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

# How many of a one-step FIML fit's starts, ranked after the structural block
# is maximised at each, are taken on to the joint maximum (.fiml_onestep()):
# all of them. That first pass ranks badly: on C5 (RECORDS "0.8-A20 slice
# 2(2) graded") the start that reaches the best maximum was ranked second.
.fiml_n_finish <- Inf

# Distinct maxima taken from each of the two searches that start it
# (.fiml_onestep_starts()).
.fiml_starts_per_source <- 3L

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
                                         "posterior", "class_scores",
                                         "all")) {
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
  # A joint step 3 with distal outcomes (.fiml_nested_step3()) weighs each
  # class by the case's outcome density too (`Fo`, rows rescaled by `fshift`).
  # With a table per group (a multiple-group fit, .cn_grouped()) each expanded
  # row reads its case's group's table.
  Pf <- if (is.null(ctx$Fo)) P else P * ctx$Fo[ex$case, , drop = FALSE]
  G <- if (is.null(ctx$Lik))
    rowsum(om * .cn_mult(Pf, .cn_rows(ctx$Cn, ex$case)), ex$case,
           reorder = TRUE)                                # n x K
  else
    rowsum(om * rowSums(Pf * ctx$Lik[ex$case, , drop = FALSE]), ex$case,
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
  ll_case <- lf + rowSums(ctx$A1 * log(G)) + ctx$shift + (ctx$fshift %||% 0)
  prior <- if (ctx$alpha > 0 && nrow(ctx$U))
    (ctx$alpha / (K * nrow(ctx$U))) *
      sum(log(softmax_rows(ctx$U %*% t(q$beta)))) else 0
  if (what == "value") return(sum(ctx$w * ll_case) + prior)

  # Posterior weight of each expanded row and class.
  Rw   <- if (is.null(ctx$Lik)) .cn_tmult(ctx$A1 / G, ctx$Cn)  # n x K (true class)
          else ctx$Lik / as.vector(G)
  qjk  <- om * Pf * Rw[ex$case, , drop = FALSE]          # N x K
  if (what == "posterior")
    return(list(post = rowsum(qjk, ex$case, reorder = TRUE), ll_case = ll_case,
                S = q$S, mu = q$mu, beta = q$beta,
                # The expanded rows, for averages over the missing values
                # given everything the case shows (.fiml_nested_step3()).
                rows = list(Dm = Dm, P = P, case = ex$case,
                            weight = rowSums(qjk))))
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
  # "all": one pass for the one-step (.fiml_onestep()), which needs the
  # gradient, the case scores, the class posteriors and the value together.
  if (what == "all")
    return(list(gradient = g, scores = S_case, ll_case = ll_case,
                value = sum(ctx$w * ll_case) + prior,
                post = rowsum(qjk, ex$case, reorder = TRUE)))
  g
}

# Central-difference Hessian of the penalised objective, from its gradient.
.fiml_hessian <- function(th, ctx) {
  .fd_hessian_grad(function(x) .fiml_eval(x, ctx, "gradient"), th,
                   1e-5 * pmax(1, abs(th)))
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
.fiml_maximise <- function(ctx, beta0, polish = TRUE) {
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
  # `polish = FALSE`: BFGS alone, for a start that a joint climb finishes.
  if (!polish)
    return(list(theta = o$par, value = -o$value * nw, H = NULL,
                converged = isTRUE(o$convergence == 0)))
  fin <- .fiml_newton(o$par,
                      function(t) .fiml_eval(t, ctx, "value"),
                      function(t) .fiml_eval(t, ctx, "gradient"),
                      function(t) .fiml_hessian(t, ctx))
  fin$converged <- isTRUE(o$convergence == 0)
  fin
}

# Newton steps on the numerical Hessian `hess` of the objective `value`, with
# step halving, until the step is negligible; at most `maxit`. Returns the
# point, its value and the Hessian there.
.fiml_newton <- function(th, value, grad, hess, maxit = 10L) {
  cur <- value(th)
  H   <- NULL
  for (it in seq_len(maxit)) {
    g <- grad(th)
    H <- hess(th)
    step <- tryCatch(solve(-H, g), error = function(e) NULL)
    if (is.null(step) || !all(is.finite(step))) break
    t <- 1
    repeat {
      new <- tryCatch(value(th + t * step), error = function(e) -Inf)
      if (is.finite(new) && new >= cur - 1e-10) break
      t <- t / 2
      if (t < 1e-4) { t <- 0; break }
    }
    if (t == 0) break
    th  <- th + t * step
    cur <- new
    if (max(abs(t * step)) < 1e-9) { H <- hess(th); break }
  }
  list(theta = th, value = cur, H = H %||% hess(th))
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
  Hinv <- .pinv_scaled(-fit$H)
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
      survey <- isTRUE(sm$has_survey_design) && length(sm$strata) == length(w) &&
        length(sm$cluster) == length(w)
      if (!(two_step && identical(se, "corrected"))) {
        S  <- .fiml_eval(th, ctx, "scores") * .meat_weights(w, wtype)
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
          modal <- identical(assignment, "modal") && !two_step
          h1 <- .step1_fd_step * pmax(1, abs(th1))
          # Step 1's posteriors with its own class regression where it had
          # one (a multiple-group fit's, .step1_e()); the table rebuilt per
          # group where step 3 used one per group.
          s3_of <- function(v) {
            ms <- .step1_unpack(model_state, v)
            r  <- exp(.step1_e(ms, X)$log_resp)
            A  <- if (modal) A1 else r
            Cv <- if (is.null(Cn)) NULL
                  else if (.cn_is_grouped(Cn)) .cn_grouped(r, A, w1, Cn$g)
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
          # Under a survey design or sampling weights other than one each
          # step is measured by its own sandwich, as on the complete-case
          # routes (.twostep_design_terms(), .step1_design_vcov()).
          des <- D1s <- NULL
          if (two_step) {
            des <- if (.twostep_design_on(model_state, w1, survey))
              .twostep_design_terms(model_state, X, th1, w, w1, S1,
                                    .fiml_eval(th, ctx, "scores") * w, Hinv, Hp,
                                    d1, sm$strata, sm$cluster, survey)
            V1 <- if (is.null(des))
              .step1_drop_unresolved(model_state, X, th1, w1, d1) else des$S11
            if (!is.null(des)) V <- des$D2
          } else {
            D1s <- .step1_design_vcov(model_state, X, th1, S1, w1, d1$V,
                                      sm$strata, sm$cluster, survey)
            V1 <- D1s %||% d1$V
          }
          V <- V + J %*% V1 %*% t(J)
          method <- if (two_step && !is.null(des))
            .twostep_method(d1, des, "; FIML over missing predictors")
          else if (two_step)
            sprintf(paste("Two-step pseudo-ML (Bakk and Kuha, 2018; %s step 1;",
                          "FIML over missing predictors)"), d1$method)
          else sprintf(paste("Bakk-Oberski-Vermunt corrected (%s step 3,",
                             "%s step 1; FIML over missing predictors)"),
                       lab, if (is.null(D1s)) d1$method else lab)
        }
      }
    }
    # Beta's block in the K*D layout, zero on the reference class.
    Vb <- matrix(0, K * D, K * D)
    Vb[seq_len(nb), seq_len(nb)] <- V[seq_len(nb), seq_len(nb), drop = FALSE]
    sm$parameters$V_robust <- Vb
    sm$parameters$V_method <- method
  }

  sm$parameters$predictor_model <- .fiml_predictor_block(th, ctx, V, Z, nb,
                                                         fit$converged)
  model_state$sm <- sm
  model_state
}

# The predictor model, on its natural scale, with the delta-method
# covariance of (means, variances/covariances) from the log-Cholesky one. `th`
# is the FIML vector, `V` its covariance (NULL without standard errors), `nb`
# the length of beta's block at its head.
.fiml_predictor_block <- function(th, ctx, V, Z, nb, converged) {
  q  <- .fiml_unpack(th, ctx)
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
    converged = converged,
    # Free parameters of the predictor model, which a one-step fit's
    # information criteria count: its log-likelihood includes f(x).
    n_parameters = pn + nl + (ctx$nc - 1L) * (pn + 1L))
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
  pm
}

# Whether a step 3 runs the FIML branch: the fit asked for it, the structural
# model is a lone class regression, and a predictor is actually missing (with
# none missing the ordinary step 3 is the same estimate, and runs unchanged).
#
# `nested_ok`: a joint step 3 (class regression and distal outcomes, one
# nested structural model) qualifies too when a column of its class
# regression is missing somewhere (.fiml_nested_step3()); only the ML step 3
# (fit_ml()) runs that branch.
.fiml_active <- function(model_state, Y, nested_ok = FALSE) {
  if (!identical(model_state$missing_predictors, "fiml") || is.null(Y) ||
      !anyNA(Y)) return(FALSE)
  sm <- model_state$sm
  if (inherits(sm, "covariate")) return(TRUE)
  if (!nested_ok || !inherits(sm, "nested")) return(FALSE)
  cols <- .fiml_nested_cols(sm)
  length(cols$predictor) > 0L && anyNA(as.matrix(Y)[, cols$predictor])
}

# A nested structural model's data columns by block: `blocks` (one index
# vector per block, in model order), `predictor` the class regression's.
.fiml_nested_cols <- function(sm) {
  nms  <- names(sm$models)
  nco  <- vapply(nms, function(nm) as.integer(sm$columns_per_model[[nm]]), 1L)
  last <- cumsum(nco)
  blocks <- lapply(seq_along(nms), function(j) (last[j] - nco[j] + 1L):last[j])
  names(blocks) <- nms
  jc <- which(vapply(sm$models, inherits, logical(1), "covariate"))
  list(blocks = blocks, jc = jc,
       predictor = if (length(jc) == 1L) blocks[[jc]] else integer(0))
}

# Which entries of a distal block's packed vector (.nested_block_pack()) are
# variances: climbed on the log scale.
.fiml_outcome_scale <- function(m) {
  n <- length(.nested_block_pack(m))
  p <- m$parameters
  lead <- if (inherits(m, "distal_continuous_pooled")) length(p$beta_pooled)
          else if (inherits(m, "distal_continuous")) length(p$means)
          else n
  seq_len(n) > lead
}

# ------------------------------------------------------------------------------
# The joint step 3 with distal outcomes
# ------------------------------------------------------------------------------
#
# `add_outcome(predictors =, missing_predictors = "fiml")`: the class
# regression and every distal outcome in one ML-corrected step 3, the
# missing predictors integrated out. Each case's term is
#
#   f(x_io) Int sum_k P(k | x; beta) prod_d f_d(y_id | k) C[k, w] dF(x_im | x_io),
#
# the class regression's FIML term (.fiml_eval()) with every class weighted
# by the case's outcome densities, which do not involve x (an outcome's own
# covariates are complete: .add_joint_outcome() refuses them missing). By
# Fisher's identity an outcome parameter's score is the posterior-weighted
# derivative of the case's outcome log-density, sum_k post_ik d log f_ik,
# taken here by central differences of that density alone. Started from the
# mean-fill estimate the EM in fit_ml() has just reached: the structural block
# is maximised with the outcomes held there, then everything climbs together
# (BFGS, outcome variances on the log scale) and Newton steps finish on the
# natural scale, where the variance is taken. `Y` is the raw structural data
# (NA where missing), `A1`/`Cn` the assigned-class matrix and classification
# table, `w` the step-3 weights, `w1` step 1's.
.fiml_nested_step3 <- function(model_state, X, Y, A1, Cn, w, se, assignment,
                               w1) {
  sm  <- model_state$sm
  K   <- model_state$n_components
  n   <- nrow(Y)
  cl  <- .fiml_nested_cols(sm)
  jc  <- cl$jc
  jo  <- setdiff(seq_along(sm$models), jc)
  tm  <- .covariate_terms(Y)
  Z   <- Y[, cl$predictor, drop = FALSE]
  attr(Z, "covariate_terms")  <- tm[cl$predictor]
  attr(Z, "covariate_levels") <- attr(Y, "covariate_levels")
  Yo  <- lapply(jo, function(j) Y[, cl$blocks[[j]], drop = FALSE])
  mods <- sm$models[jo]

  # The outcome parameters on the natural scale; `isv` marks the variances.
  po  <- lapply(mods, .nested_block_pack)
  lo  <- lengths(po)
  no  <- sum(lo)
  isv <- unlist(lapply(mods, .fiml_outcome_scale), use.names = FALSE)
  v0  <- unlist(po, use.names = FALSE)
  eo  <- cumsum(lo)
  set_o <- function(v) {
    for (j in seq_along(mods))
      mods[[j]] <- .nested_block_unpack(mods[[j]], v[(eo[j] - lo[j] + 1L):eo[j]])
    mods
  }
  logf <- function(v) {
    ms <- set_o(v)
    Reduce(`+`, lapply(seq_along(ms), function(j) log_likelihood(ms[[j]], Yo[[j]])))
  }
  # A categorical outcome's prior (bayes_constants$categorical, the
  # pseudo-observations its M-step adds; .qn_sm_prior()), so the climb
  # maximises the objective the joint EM does.
  pri  <- lapply(seq_along(mods), function(j) .qn_sm_prior(mods[[j]], Yo[[j]], w))
  prior_o <- function(v) {
    ms <- set_o(v)
    sum(vapply(seq_along(ms), function(j) pri[[j]](ms[[j]]), numeric(1)))
  }
  prior_on <- prior_o(v0) != 0
  with_fo <- function(cx, lf) {
    sh <- lf[, 1L]
    for (k in seq_len(ncol(lf))[-1L]) sh <- pmax(sh, lf[, k])
    cx$Fo <- exp(lf - sh); cx$fshift <- sh
    cx
  }

  alpha <- .bayes_alpha(sm$models[[jc]], "latent")
  ctx   <- .fiml_context(Z, A1, Cn, w, alpha)
  D     <- ctx$p + 1L
  nb    <- (K - 1L) * D

  # Value alone, or with the gradient and case scores (outcome block first),
  # at the natural-scale point `th`; `A`/`Cv` replace the assignment and the
  # table (the step-1 term of the corrected variance).
  evaluate <- function(th, full = TRUE, A = NULL, Cv = NULL) {
    v  <- th[seq_len(no)]
    if (any(v[isv] <= 0)) return(-Inf)
    cx <- with_fo(ctx, logf(v))
    if (!is.null(A)) { cx$A1 <- A; cx$Cn <- Cv }
    s  <- th[-seq_len(no)]
    po <- if (prior_on) prior_o(v) else 0
    if (!full) return(.fiml_eval(s, cx, "value") + po)
    r  <- .fiml_eval(s, cx, "all")
    h  <- 1e-5 * pmax(1, abs(v))
    gp <- if (!prior_on) numeric(no) else vapply(seq_len(no), function(j) {
      a <- v; a[j] <- a[j] + h[j]
      b <- v; b[j] <- b[j] - h[j]
      (prior_o(a) - prior_o(b)) / (2 * h[j])
    }, numeric(1))
    So <- vapply(seq_len(no), function(j) {
      a <- v; a[j] <- a[j] + h[j]
      b <- v; b[j] <- b[j] - h[j]
      rowSums(r$post * (logf(a) - logf(b))) / (2 * h[j])
    }, numeric(n))
    dim(So) <- c(n, no)
    list(value = r$value + po, gradient = c(colSums(w * So) + gp, r$gradient),
         scores = cbind(So, r$scores), post = r$post, ll_case = r$ll_case)
  }
  value <- function(th) {
    v <- tryCatch(evaluate(th, FALSE), error = function(e) -Inf)
    if (is.finite(v)) v else -Inf
  }
  grad <- function(th) evaluate(th)$gradient
  hess <- function(th) .fd_hessian_grad(grad, th, 1e-5 * pmax(1, abs(th)))

  # Start: the mean-fill estimate, the structural block maximised at it.
  B0 <- sm$models[[jc]]$parameters$beta
  B0 <- sweep(B0, 2, B0[K, ], "-")
  f0 <- .fiml_maximise(with_fo(ctx, logf(v0)), B0, polish = FALSE)
  # BFGS on the per-case mean, the variances on the log scale; then Newton.
  nw  <- sum(w)
  io  <- seq_len(no)
  to_nat <- function(u) { u[io][isv] <- exp(u[io][isv]); u }
  u0 <- c(v0, f0$theta); u0[io][isv] <- log(v0[isv])
  fn <- function(u) { v <- value(to_nat(u)); if (is.finite(v)) -v / nw else Inf }
  gr <- function(u) {
    t <- to_nat(u)
    g <- grad(t)
    g[io][isv] <- g[io][isv] * t[io][isv]
    -g / nw
  }
  o <- stats::optim(u0, fn, gr, method = "BFGS",
                    control = list(maxit = 1000L, reltol = 1e-14))
  # Newton steps on one Hessian (near the maximum it barely moves), taken
  # again at the end, for the variance, only if the point moved.
  th  <- to_nat(o$par)
  cur <- value(th)
  H   <- hess(th)
  moved <- FALSE
  for (it in seq_len(20L)) {
    step <- tryCatch(solve(-H, grad(th)), error = function(e) NULL)
    if (is.null(step) || !all(is.finite(step))) break
    t <- 1
    repeat {
      new <- value(th + t * step)
      if (is.finite(new) && new >= cur - 1e-10) break
      t <- t / 2
      if (t < 1e-4) { t <- 0; break }
    }
    if (t == 0) break
    th <- th + t * step; cur <- new; moved <- TRUE
    if (max(abs(t * step)) < 1e-9) break
  }
  if (moved) H <- hess(th)
  fin <- list(theta = th, value = cur, H = H)
  r   <- evaluate(th)
  v   <- th[io]
  s   <- th[-io]
  q   <- .fiml_unpack(s, ctx)
  ib  <- no + seq_len(nb)
  converged <- isTRUE(o$convergence == 0) &&
    max(abs(r$gradient)) < 1e-4 * max(1, nw / 1000)

  # Variance: inverse observed information of the penalised objective
  # ("hessian"); its sandwich over the case scores, the prior's curvature
  # taken out of the meat ("robust"); and step 1's term added ("corrected"),
  # through the sensitivity of the total score to step 1's parameters by way
  # of the assignment and the classification table.
  Hinv <- .pinv_scaled(-fin$H)
  Hp <- matrix(0, length(th), length(th))
  if (alpha > 0 && nrow(ctx$U))
    Hp[ib, ib] <- .covariate_prior_derivs(q$beta, ctx$U, alpha, NULL)$hessian
  if (prior_on) {
    Ho <- .step1_fd_hessian(prior_o, v, step = 1e-4)
    Hp[io, io] <- (Ho + t(Ho)) / 2
  }
  wtype  <- model_state$weight_type %||% "sampling"
  survey <- isTRUE(model_state$has_survey_design) &&
    length(model_state$strata) == n && length(model_state$cluster) == n
  V <- NULL; method <- NULL
  if (!identical(se, "none")) {
    if (identical(se, "hessian")) {
      V <- Hinv
      method <- paste("Inverse observed information of the step-3",
                      "log-likelihood (joint model; FIML over missing predictors)")
    } else {
      S <- r$scores * .meat_weights(w, wtype)
      V <- Hinv %*% (.score_meat(S, model_state$strata, model_state$cluster,
                                 survey, n = .meat_n(w, wtype)) - Hp) %*% Hinv
      method <- paste("Step-3 sandwich of the joint model (FIML over missing",
                      "predictors); step-1 uncertainty not propagated")
      if (identical(se, "corrected")) {
        th1 <- .step1_pack(model_state)
        if (is.null(th1) || !length(th1)) {
          .warn_step1_unavailable(model_state$mm)
        } else {
          modal <- identical(assignment, "modal")
          h1 <- .step1_fd_step * pmax(1, abs(th1))
          g_of <- function(t1) {
            ms <- .step1_unpack(model_state, t1)
            rr <- exp(.step1_e(ms, X)$log_resp)
            A  <- if (modal) A1 else rr
            Cv <- if (.cn_is_grouped(Cn)) .cn_grouped(rr, A, w1, Cn$g)
                  else sweep(t(rr * w1) %*% A, 1, colSums(rr * w1), "/")
            evaluate(th, TRUE, A, Cv)$gradient
          }
          Cmat <- vapply(seq_along(th1), function(m) {
            a <- th1; a[m] <- a[m] + h1[m]
            b <- th1; b[m] <- b[m] - h1[m]
            (g_of(a) - g_of(b)) / (2 * h1[m])
          }, numeric(length(th)))
          dim(Cmat) <- c(length(th), length(th1))
          S1 <- .step1_case_scores(model_state, X, th1, w1)
          d1 <- .step1_variance(model_state, X, th1, S1, w1,
                                if (length(th1) <= .step1_hessian_max)
                                  "hessian" else "outer")
          J <- Hinv %*% Cmat
          # Step 1 by its own sandwich under a design or sampling weights, as
          # step 3 already is (.step1_design_vcov()).
          D1s <- .step1_design_vcov(model_state, X, th1, S1, w1, d1$V,
                                    model_state$strata, model_state$cluster,
                                    survey)
          V <- V + J %*% (D1s %||% d1$V) %*% t(J)
          lab <- if (survey) "survey-linearized" else "robust"
          method <- sprintf(paste("Bakk-Oberski-Vermunt corrected (joint model;",
                                  "%s step 3, %s step 1; FIML over missing",
                                  "predictors)"), lab,
                            if (is.null(D1s)) d1$method else lab)
        }
      }
    }
    V <- (V + t(V)) / 2
  }

  # Back into the nested model: the class regression (its anchor last), the
  # outcome blocks, and the predictor model on the class regression's block.
  sm$models[[jc]]$parameters$beta <- q$beta
  sm$models[jo] <- set_o(v)
  post <- r$post / rowSums(r$post)
  if (!is.null(V)) {
    pos <- vector("list", length(sm$models))
    pos[[jc]] <- ib
    for (j in seq_along(jo)) pos[[jo[j]]] <- (eo[j] - lo[j]) + seq_len(lo[j])
    ord  <- unlist(pos)
    # P(k | z_i) for the effect sizes: averaged over each case's expanded
    # rows, weighted by their posterior share of the case.
    rw   <- .fiml_eval(s, with_fo(ctx, logf(v)), "posterior")$rows
    tot  <- as.vector(rowsum(rw$weight, rw$case, reorder = TRUE))
    rw$w <- w[rw$case] * rw$weight / tot[rw$case]
    model_state <- .nested_write_vcov(model_state, sm, V[ord, ord, drop = FALSE],
                                      lengths(pos), Y, w, method, rows = rw)
    sm <- model_state$sm
  }
  sm$models[[jc]]$parameters$predictor_model <- .fiml_predictor_block(
    s, ctx, if (!is.null(V)) V[-io, -io, drop = FALSE], Z, nb, converged)
  model_state$sm <- sm
  model_state$log_resp    <- log(pmax(post, 1e-300))
  model_state$lower_bound <- r$ll_case
  model_state
}

# ------------------------------------------------------------------------------
# The one-step estimator
# ------------------------------------------------------------------------------
#
# `fit_mixture(predictors =, missing_predictors = "fiml")` with n_steps = 1:
# the measurement model, the class regression and the predictor model
# maximised together on
#
#   sum_i log [ f(x_io) Int sum_k P(k | x; beta) f(y_i | k; theta) dF(x_im | x_io) ]
#
# plus the priors, which is the two-step objective above with the measurement
# model free. `model_state` is the finished one-step fit under the mean fill,
# which supplies the start (its search, its labels): the structural block is
# first maximised with the measurement model held there (the two-step's FIML
# step, .fiml_maximise()), then everything moves together, BFGS on the
# per-case mean and then Newton on the numerical Hessian of the joint
# gradient. By Fisher's identity the measurement block's gradient is each
# case's posterior-weighted derivative of its class log-densities; the
# derivative is a central difference of the measurement density alone, on
# the distinct response patterns. The measurement block is packed as the
# finish packs it (.qn_mixture_problem(), R/qn_finish.R), so its prior and
# the sandwich's prior correction are the ones every one-step variance uses
# (.reported_vcov(), R/gmm_se.R).
# The one-step FIML objective at `model_state`'s measurement packing, with
# its gradient, case scores and Hessian (.fiml_onestep(); the measurement
# standard errors of a fitted model, .fiml_onestep_problem()). Returns the
# closures and the pieces they share.
.fiml_joint <- function(model_state, X, Y) {
  sm <- model_state$sm
  K  <- model_state$n_components
  n  <- nrow(X)
  w  <- model_state$sample_weights
  if (length(w) != n) w <- rep(1, n)
  st <- model_state
  st$frozen <- NULL
  pr <- .qn_mixture_problem(st, X, complete_covariates(as.matrix(Y)))
  im <- if (!is.null(pr)) pr$lay$idx$mm
  if (is.null(pr) || !length(im) || length(pr$lay$idx$weights))
    stop("`missing_predictors = \"fiml\"` in a one-step model is not ",
         "available for this measurement model yet. Use \"listwise\", or ",
         "`n_steps = 2`.", call. = FALSE)
  na   <- length(im)
  par0 <- pr$par
  kind <- pr$kind[im]

  # The measurement density on the distinct response patterns.
  key   <- do.call(paste, c(as.data.frame(X), sep = "\r"))
  first <- !duplicated(key)
  Xu    <- X[first, , drop = FALSE]
  iu    <- match(key, key[first])
  mm_at <- function(a) { p <- par0; p[im] <- a; pr$unpack(p)$mm }
  llu   <- function(a) log_likelihood(mm_at(a), Xu)
  prior_on <- is.finite(pr$prior_em(par0))
  pri_at <- if (prior_on) function(a) { p <- par0; p[im] <- a; pr$prior_em(p) }
            else function(a) 0
  with_lik <- function(cx, ll) {
    sh <- ll[, 1L]
    for (k in seq_len(K)[-1L]) sh <- pmax(sh, ll[, k])
    cx$Lik <- exp(ll - sh); cx$shift <- sh
    cx
  }

  # A class regression beside distal outcomes (a nested structural model,
  # fit_mixture(predictors =, outcome =, n_steps = 1)): the predictors are
  # the class regression's columns, and every class is weighted by the
  # case's outcome densities as well (`Fo`, as .fiml_nested_step3() does;
  # an outcome's own covariates are complete). The outcome parameters join
  # the vector between the measurement block and the structural one, on
  # their natural scale (`isv` marks the variances), with each block's prior
  # (.qn_sm_prior()). Without them `no` is 0 and nothing below changes.
  nested <- inherits(sm, "nested")
  Z <- Y; jc <- NULL; jo <- integer(0); mods <- list(); Yo <- list()
  lo <- integer(0); eo <- integer(0); isv <- logical(0)
  set_o <- function(v) mods
  logf  <- function(v) NULL
  prior_o <- function(v) 0
  if (nested) {
    cl <- .fiml_nested_cols(sm)
    jc <- cl$jc
    jo <- setdiff(seq_along(sm$models), jc)
    tm <- .covariate_terms(Y)
    Z  <- Y[, cl$predictor, drop = FALSE]
    attr(Z, "covariate_terms")  <- tm[cl$predictor]
    attr(Z, "covariate_levels") <- attr(Y, "covariate_levels")
    Yo   <- lapply(jo, function(j) Y[, cl$blocks[[j]], drop = FALSE])
    mods <- sm$models[jo]
    lo  <- lengths(lapply(mods, .nested_block_pack))
    eo  <- cumsum(lo)
    isv <- unlist(lapply(mods, .fiml_outcome_scale), use.names = FALSE)
    set_o <- function(v) {
      ms <- mods
      for (j in seq_along(ms))
        ms[[j]] <- .nested_block_unpack(ms[[j]], v[(eo[j] - lo[j] + 1L):eo[j]])
      ms
    }
    logf <- function(v) {
      ms <- set_o(v)
      Reduce(`+`, lapply(seq_along(ms), function(j)
        log_likelihood(ms[[j]], Yo[[j]])))
    }
    pri <- lapply(seq_along(mods), function(j)
      .qn_sm_prior(mods[[j]], Yo[[j]], w))
    prior_o <- function(v) {
      ms <- set_o(v)
      sum(vapply(seq_along(ms), function(j) pri[[j]](ms[[j]]), numeric(1)))
    }
  }
  no  <- sum(lo)
  io  <- na + seq_len(no)
  v0  <- unlist(lapply(mods, .nested_block_pack), use.names = FALSE)
  prior_o_on <- no > 0L && prior_o(v0) != 0
  with_fo <- function(cx, v) {
    if (!no) return(cx)
    lf <- logf(v)
    sh <- lf[, 1L]
    for (k in seq_len(K)[-1L]) sh <- pmax(sh, lf[, k])
    cx$Fo <- exp(lf - sh); cx$fshift <- sh
    cx
  }

  alpha <- .bayes_alpha(if (nested) sm$models[[jc]] else sm, "latent")
  a0  <- par0[im]
  ctx <- .fiml_context(Z, NULL, NULL, w, alpha,
                       loglik = llu(a0)[iu, , drop = FALSE])
  hs  <- function(a) 1e-5 * pmax(1, abs(a))

  # The measurement block's case scores under the FIML posteriors, and its
  # prior's gradient, in closed form where the finish has them
  # (.qn_mm_scores(), .qn_mm_prior_builder(), R/qn_scores.R); otherwise
  # central differences, of the measurement density alone and of the prior.
  an_scores <- tryCatch(ncol(.qn_mm_scores(model_state$mm, X,
                                           exp(model_state$log_resp))) == na,
                        error = function(e) FALSE)
  an_scores <- isTRUE(an_scores)
  mmf <- if (prior_on) tryCatch(.qn_mm_prior_builder(
    st$mm, X, w, tryCatch(.em_prior_marginals(st, X), error = function(e) NULL)),
    error = function(e) NULL)
  if (!is.null(mmf) && !isTRUE(tryCatch(length(mmf(model_state$mm)$g) == na,
                                        error = function(e) FALSE)))
    mmf <- NULL

  # Value alone, or with the gradient, the case scores (measurement block
  # first) and what the fit writes back.
  evaluate <- function(th, full = TRUE) {
    a  <- th[seq_len(na)]
    v  <- th[io]
    s  <- th[-c(seq_len(na), io)]
    if (no && any(v[isv] <= 0)) {
      if (!full) return(-Inf)
      stop("a variance is not positive", call. = FALSE)
    }
    mm <- mm_at(a)
    cx <- with_fo(with_lik(ctx, log_likelihood(mm, Xu)[iu, , drop = FALSE]), v)
    po <- if (prior_o_on) prior_o(v) else 0
    if (!full) return(.fiml_eval(s, cx, "value") + pri_at(a) + po)
    r  <- .fiml_eval(s, cx, "all")
    h  <- hs(a)
    Sm <- if (an_scores) .qn_mm_scores(mm, X, r$post) else {
      S <- vapply(seq_len(na), function(j) {
        ap <- a; ap[j] <- ap[j] + h[j]
        am <- a; am[j] <- am[j] - h[j]
        d  <- (llu(ap) - llu(am)) / (2 * h[j])
        rowSums(r$post * d[iu, , drop = FALSE])
      }, numeric(n))
      dim(S) <- c(n, na)
      S
    }
    gp <- if (!prior_on) numeric(na) else if (!is.null(mmf)) mmf(mm)$g else
      vapply(seq_len(na), function(j) {
        ap <- a; ap[j] <- ap[j] + h[j]
        am <- a; am[j] <- am[j] - h[j]
        (pri_at(ap) - pri_at(am)) / (2 * h[j])
      }, numeric(1))
    # The outcome block: by Fisher's identity each case's posterior-weighted
    # derivative of its outcome log-densities, by central differences of
    # those densities alone (they do not involve the predictors).
    So <- NULL; gpo <- numeric(0)
    if (no) {
      hv <- 1e-5 * pmax(1, abs(v))
      So <- vapply(seq_len(no), function(j) {
        ap <- v; ap[j] <- ap[j] + hv[j]
        am <- v; am[j] <- am[j] - hv[j]
        rowSums(r$post * (logf(ap) - logf(am))) / (2 * hv[j])
      }, numeric(n))
      dim(So) <- c(n, no)
      gpo <- if (!prior_o_on) numeric(no) else vapply(seq_len(no), function(j) {
        ap <- v; ap[j] <- ap[j] + hv[j]
        am <- v; am[j] <- am[j] - hv[j]
        (prior_o(ap) - prior_o(am)) / (2 * hv[j])
      }, numeric(1))
    }
    list(value = r$value + pri_at(a) + po,
         gradient = c(colSums(w * Sm) + gp,
                      if (no) colSums(w * So) + gpo, r$gradient),
         scores = cbind(Sm, So, r$scores), gp = gp, post = r$post,
         ll_case = r$ll_case)
  }

  nw <- sum(w)
  fn <- function(t) {
    v <- tryCatch(evaluate(t, FALSE), error = function(e) -Inf)
    if (is.finite(v)) -v / nw else Inf
  }
  gr <- function(t) -evaluate(t)$gradient / nw
  grad <- function(t) evaluate(t)$gradient
  hess <- function(t) .fd_hessian_grad(grad, t)

  list(sm = sm, K = K, n = n, w = w, st = st, pr = pr, im = im, na = na,
       par0 = par0, kind = kind, Xu = Xu, iu = iu, mm_at = mm_at, llu = llu,
       prior_on = prior_on, pri_at = pri_at, with_lik = with_lik,
       alpha = alpha, ctx = ctx, evaluate = evaluate, nw = nw, fn = fn,
       gr = gr, grad = grad, hess = hess,
       nested = nested, jc = jc, jo = jo, no = no, io = io, isv = isv,
       set_o = set_o, logf = logf, prior_o = prior_o,
       prior_o_on = prior_o_on, with_fo = with_fo, v0 = v0, Z = Z)
}

.fiml_onestep <- function(model_state, X, Y, se, starts = NULL,
                          n_finish = .fiml_n_finish) {
  # The objective and its derivatives (.fiml_joint()), bound one by one in
  # this frame (the search below reads a dozen of them), so that the checker
  # can see each name.
  jt <- .fiml_joint(model_state, X, Y)
  sm <- jt$sm; K <- jt$K; n <- jt$n; w <- jt$w; st <- jt$st; pr <- jt$pr
  im <- jt$im; na <- jt$na; par0 <- jt$par0; kind <- jt$kind; Xu <- jt$Xu
  iu <- jt$iu; mm_at <- jt$mm_at; llu <- jt$llu; prior_on <- jt$prior_on
  pri_at <- jt$pri_at; with_lik <- jt$with_lik; alpha <- jt$alpha
  ctx <- jt$ctx; evaluate <- jt$evaluate; nw <- jt$nw; fn <- jt$fn
  gr <- jt$gr; grad <- jt$grad; hess <- jt$hess
  # Beside distal outcomes (a nested structural model): their parameters sit
  # at `io`, between the measurement block and the structural one. `no` is 0
  # for a lone class regression.
  nested <- jt$nested; jc <- jt$jc; jo <- jt$jo; no <- jt$no; io <- jt$io
  isv <- jt$isv; set_o <- jt$set_o; prior_o <- jt$prior_o
  prior_o_on <- jt$prior_o_on; with_fo <- jt$with_fo; Z <- jt$Z
  rm(jt)
  ia <- seq_len(na)

  # Each start: its measurement model packed, and the structural block
  # maximised with it (and its outcome blocks) held there (the two-step FIML
  # estimate at that measurement model). The starts are ranked on that value
  # and the leading `n_finish` are taken to the joint maximum; the best of
  # those is the fit.
  if (is.null(starts)) starts <- list(list(mm = model_state$mm, sm = sm))
  Yc <- complete_covariates(as.matrix(Y))
  first_pass <- lapply(starts, function(cd) tryCatch({
    sc <- st; sc$mm <- cd$mm; sc$sm <- cd$sm
    lay <- .qn_mixture_layout(sc, Yc)
    a   <- lay$par[lay$idx$mm]
    if (length(a) != na) stop("packing")
    v   <- if (nested) unlist(lapply(cd$sm$models[jo], .nested_block_pack),
                              use.names = FALSE) else numeric(0)
    if (length(v) != no) stop("packing")
    b0  <- if (nested) cd$sm$models[[jc]]$parameters$beta
           else cd$sm$parameters$beta
    b0  <- sweep(b0, 2, b0[K, ], "-")
    f0  <- .fiml_maximise(with_fo(with_lik(ctx, llu(a)[iu, , drop = FALSE]), v),
                          b0)
    list(th = c(a, v, f0$theta),
         value = f0$value + pri_at(a) + if (prior_o_on) prior_o(v) else 0)
  }, error = function(e) NULL))
  first_pass <- Filter(Negate(is.null), first_pass)
  if (!length(first_pass))
    stop("`missing_predictors = \"fiml\"`: no start could be evaluated. ",
         "Use \"listwise\".", call. = FALSE)
  v1  <- vapply(first_pass, `[[`, numeric(1), "value")
  top <- order(-v1)[seq_len(min(n_finish, length(v1)))]
  # BFGS takes every start to its maximum; only the best is then polished
  # by Newton steps, which need the Hessian (2p gradients). Near the maximum
  # the Hessian barely moves, so one is reused for the steps and it is taken
  # again only at the end, for the variance, if the point moved.
  # An outcome's variances climb on the log scale, where every step is
  # admissible (the identity when there are none).
  iv <- io[isv]
  to_u   <- function(t) { t[iv] <- log(t[iv]); t }
  from_u <- function(u) { u[iv] <- exp(u[iv]); u }
  fn_u <- function(u) fn(from_u(u))
  gr_u <- function(u) {
    t <- from_u(u)
    g <- gr(t)
    g[iv] <- g[iv] * t[iv]
    g
  }
  climbed <- lapply(first_pass[top], function(fp) {
    o <- stats::optim(to_u(fp$th), fn_u, gr_u, method = "BFGS",
                      control = list(maxit = 1000L, reltol = 1e-12))
    list(theta = from_u(o$par), value = -o$value * nw,
         bfgs_ok = isTRUE(o$convergence == 0))
  })
  vf  <- vapply(climbed, `[[`, numeric(1), "value")
  fin <- climbed[[which.max(vf)]]
  o   <- list(convergence = if (fin$bfgs_ok) 0L else 1L)
  th  <- fin$theta
  cur <- evaluate(th, FALSE)
  H   <- hess(th)
  moved <- FALSE
  for (it in seq_len(20L)) {
    step <- tryCatch(solve(-H, grad(th)), error = function(e) NULL)
    if (is.null(step) || !all(is.finite(step))) break
    t <- 1
    repeat {
      new <- tryCatch(evaluate(th + t * step, FALSE), error = function(e) -Inf)
      if (is.finite(new) && new >= cur - 1e-10) break
      t <- t / 2
      if (t < 1e-4) { t <- 0; break }
    }
    if (t == 0) break
    th <- th + t * step; cur <- new; moved <- TRUE
    if (max(abs(t * step)) < 1e-9) break
  }
  if (moved) H <- hess(th)
  fin <- list(theta = th, value = cur, H = H)
  vf[which.max(vf)] <- cur
  th  <- fin$theta
  r   <- evaluate(th)
  a   <- th[ia]
  v   <- th[io]
  s   <- th[-c(ia, io)]
  q   <- .fiml_unpack(s, ctx)
  D   <- ctx$p + 1L
  nb  <- (K - 1L) * D
  ib  <- na + no + seq_len(nb)
  converged <- isTRUE(o$convergence == 0) &&
    max(abs(r$gradient)) < 1e-4 * max(1, nw / 1000)

  # Variance: the inverse observed information of the whole penalised
  # objective; the sandwich under `se = "robust"` or a survey design, its
  # meat carrying the priors' curvature on the natural scale as
  # .reported_vcov() does.
  V <- NULL; method <- NULL
  if (!identical(se, "none")) {
    Hinv   <- .pinv_scaled(-fin$H)
    robust <- identical(se, "robust") || .fit_has_design(model_state)
    if (!robust) {
      V <- Hinv
      method <- "Observed information (one step; FIML over missing predictors)"
    } else {
      S <- r$scores
      meat <- if (isTRUE(model_state$has_survey_design) &&
                  length(model_state$cluster) == n &&
                  length(model_state$strata) == n)
        compute_survey_B(w * S, model_state$strata, model_state$cluster)
      else crossprod(w * S)
      Ip <- matrix(0, length(th), length(th))
      if (prior_on) {
        Hm <- .step1_fd_hessian(pri_at, a, step = 1e-4)
        Im <- -(Hm + t(Hm)) / 2
        for (j in which(kind == "scale")) Im[j, j] <- Im[j, j] - 2 * r$gp[j]
        for (j in which(kind == "variance")) Im[j, j] <- Im[j, j] - 2 * r$gp[j] / a[j]
        Ip[seq_len(na), seq_len(na)] <- Im
      }
      if (prior_o_on) {
        Ho <- .step1_fd_hessian(prior_o, v, step = 1e-4)
        Ip[io, io] <- -(Ho + t(Ho)) / 2
      }
      if (alpha > 0 && nrow(ctx$U))
        Ip[ib, ib] <- -.covariate_prior_derivs(q$beta, ctx$U, alpha,
                                               NULL)$hessian
      V <- Hinv %*% (meat + Ip) %*% Hinv
      method <- if (isTRUE(model_state$has_survey_design))
        "Sandwich (one step, survey-linearized; FIML over missing predictors)"
      else "Sandwich (one step; FIML over missing predictors)"
    }
    V <- (V + t(V)) / 2
    # Beside an outcome the blocks' covariance is taken after the class
    # sort, in the reported order (.attach_onestep_nested_vcov(), which reads
    # this objective through .fiml_onestep_problem()); the predictor model's
    # own block below does not depend on the class order.
    if (!nested) {
      Vb <- matrix(0, K * D, K * D)
      Vb[seq_len(nb), seq_len(nb)] <- V[ib, ib, drop = FALSE]
      sm$parameters$V_robust <- Vb
      sm$parameters$V_method <- method
    }
  }

  pm <- .fiml_predictor_block(
    s, ctx, if (!is.null(V)) V[-c(ia, io), -c(ia, io), drop = FALSE],
    Z, nb, converged)
  if (nested) {
    sm$models[[jc]]$parameters$beta <- q$beta
    sm$models[[jc]]$parameters$predictor_model <- pm
    sm$models[jo] <- set_o(v)
  } else {
    sm$parameters$beta <- q$beta
    sm$parameters$predictor_model <- pm
  }
  model_state$mm  <- mm_at(a)
  model_state$sm  <- sm
  post <- r$post / rowSums(r$post)
  model_state$log_resp    <- log(pmax(post, 1e-300))
  model_state$lower_bound <- r$ll_case
  model_state$weights     <- colSums(w * post) / sum(w)
  model_state$converged   <- isTRUE(model_state$converged) && converged
  model_state$missing_predictors <- "fiml"
  # How the search went: the starts' values after the first pass and the
  # finished ones' (the fit is the best of the latter).
  model_state$fiml_search <- list(first_pass = v1, finished = vf,
                                  n_best = sum(vf > max(vf) - 1e-3))
  model_state
}

# The starts of a one-step FIML fit: the mean-fill search's winner `fit` and
# the other distinct maxima its restarts reached, and the same from a search
# on the cases that observe every predictor (from `ms0`, the unfitted state).
# The two disagree where it matters: the mean fill pulls every restart into
# one basin, and on a weakly separated set (RECORDS "0.8-A20 slice 2(2)
# graded", C5) that basin is not the integrated likelihood's best, while one
# of the complete cases' maxima is. At most `m` from each source.
.fiml_onestep_starts <- function(fit, ms0, X, Y, cols, n_init, max_iter,
                                 random_state, refine, n_cores,
                                 m = .fiml_starts_per_source) {
  distinct <- function(best, ends) {
    out <- list(list(mm = best$mm, sm = best$sm))
    if (!length(ends)) return(out)
    sc <- vapply(ends, `[[`, numeric(1), "score")
    seen <- max(sc)                       # the winner's own basin
    for (i in order(-sc)) {
      if (length(out) >= m) break
      if (any(abs(sc[i] - seen) < 1e-2)) next
      out  <- c(out, list(ends[[i]][c("mm", "sm")]))
      seen <- c(seen, sc[i])
    }
    out
  }
  starts <- distinct(fit, fit$end_states)
  cc <- stats::complete.cases(Y[, cols, drop = FALSE])
  if (sum(cc) > 10L * fit$n_components) {
    ms <- ms0
    ms$data <- X[cc, , drop = FALSE]
    ms$Y    <- Y[cc, , drop = FALSE]
    ms$sample_weights <- ms0$sample_weights[cc]
    ms$strata  <- ms0$strata[cc]
    ms$cluster <- ms0$cluster[cc]
    ms$keep_end_states <- TRUE
    ms <- .mirror_design_onto_sm(ms)
    lw <- tryCatch(suppressWarnings(suppressMessages(
      fit_em(ms, ms$data, ms$Y, n_init, max_iter, random_state,
             refine = refine, n_cores = n_cores))),
      error = function(e) NULL)
    if (!is.null(lw)) starts <- c(starts, distinct(lw, lw$end_states))
  }
  starts
}

# Whether `fit` is a one-step fit whose missing predictors were integrated
# out: its likelihood is then .fiml_joint()'s, not the one its stored data
# would give the ordinary one-step code (which completes them).
.fiml_onestep_fit <- function(fit) {
  identical(fit$missing_predictors, "fiml") &&
    identical(as.integer(fit$n_steps), 1L) && !is.null(fit$Y) &&
    anyNA(fit$Y) && !is.null(.fiml_cov_block(fit$sm)$parameters$predictor_model)
}

# The class regression of `sm`: itself, or a nested model's covariate block
# (a class regression beside distal outcomes). NULL for anything else.
.fiml_cov_block <- function(sm) {
  if (inherits(sm, "covariate")) return(sm)
  if (!inherits(sm, "nested")) return(NULL)
  jc <- which(vapply(sm$models, inherits, logical(1), "covariate"))
  if (length(jc) == 1L) sm$models[[jc]] else NULL
}

# A fitted one-step FIML model's objective in the shape .reported_vcov()
# (R/gmm_se.R) differentiates: the packed vector (measurement block, then
# beta, the predictor model), its unpacking into a state, the case scores
# and the prior. The measurement standard errors then come from the
# information of the model actually fitted.
.fiml_onestep_problem <- function(fit) {
  X  <- fit$data
  jp <- .fiml_joint(fit, X, fit$Y)
  K  <- jp$K
  na <- jp$na
  ia <- seq_len(na)
  io <- jp$io
  cb <- .fiml_cov_block(fit$sm)
  beta <- cb$parameters$beta
  beta <- sweep(beta, 2, beta[K, ], "-")
  D  <- ncol(beta)
  pm <- cb$parameters$predictor_model
  gam <- if (!is.null(pm$categorical))
    rbind(0, unname(pm$categorical$coefficients))
  s  <- .fiml_pack(unname(beta), unname(pm$mean), unname(pm$covariance), gam)
  U  <- jp$ctx$U
  beta_prior <- function(b) if (jp$alpha > 0 && nrow(U))
    (jp$alpha / (K * nrow(U))) * sum(log(softmax_rows(U %*% t(b)))) else 0
  # Beside distal outcomes the vector is (measurement, outcomes, structural)
  # and the state's nested model takes the outcome blocks and the class
  # regression back (.fiml_joint()).
  unpack <- function(x) {
    st <- fit
    st$mm <- jp$mm_at(x[ia])
    b  <- .fiml_unpack(x[-c(ia, io)], jp$ctx)$beta
    if (jp$nested) {
      st$sm$models[[jp$jc]]$parameters$beta <- b
      st$sm$models[jp$jo] <- jp$set_o(x[io])
    } else st$sm$parameters$beta <- b
    st
  }
  list(fiml = TRUE, par = c(jp$par0[jp$im], jp$v0, s),
       kind = c(jp$kind,
                unlist(lapply(fit$sm$models[jp$jo], .nested_block_kind),
                       use.names = FALSE),
                rep("free", length(s))), w = jp$w,
       lay = list(idx = list(mm = ia, sm = na + jp$no + seq_len((K - 1L) * D)),
                  has_sm = TRUE),
       unpack = unpack,
       scores = function(x) jp$evaluate(x)$scores,
       prior = function(x) jp$pri_at(x[ia]) +
         (if (jp$prior_o_on) jp$prior_o(x[io]) else 0) +
         beta_prior(.fiml_unpack(x[-c(ia, io)], jp$ctx)$beta),
       prior_sm = NULL,
       # The expanded rows' class probabilities at `x`, each weighted by its
       # share of its case's posterior (the effect sizes' P(k | z_i) averaged
       # over a case's missing values: .nested_effect_size_inputs()).
       rows = function(x) {
         cx <- jp$with_fo(jp$with_lik(jp$ctx,
                 log_likelihood(jp$mm_at(x[ia]), jp$Xu)[jp$iu, , drop = FALSE]),
                 x[io])
         rw  <- .fiml_eval(x[-c(ia, io)], cx, "posterior")$rows
         tot <- as.vector(rowsum(rw$weight, rw$case, reorder = TRUE))
         rw$w <- jp$w[rw$case] * rw$weight / tot[rw$case]
         rw
       })
}
