# ==============================================================================
# Latent transition models with residual associations (0.8-A24, slice 3)
# ==============================================================================
#
# `fit_lta(residual_associations = )` frees named links between categorical
# items beyond what the statuses explain: two items at the same occasion
# ("u4 with u5", at every occasion), or an item with itself at adjacent
# occasions ("u1 with u1"; "across_time" for every item), the alternative to a
# random intercept for between-occasion dependence (Asparouhov & Muthen 2015,
# their latent transition section).
#
# The model. Given a case's status path s = (s_1, ..., s_T), the items split
# into linked sets (the union of the pairs); each set is one joint table over
# its cells, with loglinear cell probabilities,
#
#   log P(cells | s) = sum_items tau_jt[s_t](a) + sum_pairs assoc(a, b) - log Z(s),
#
# the association terms exactly as `fit_mixture()`'s categorical association
# emission writes them (R/categorical_associations.R: one coefficient on the
# product of the codes for a binary or ordinal pair, the full table for a
# nominal one). An item linked to itself over three occasions is one table
# whose normaliser depends on the whole path, not on adjacent pairs of
# statuses, so the forward-backward recursion does not carry it. The path is
# therefore treated as a joint class: K^T paths, path probabilities initial x
# transitions, and every case's likelihood the sum over paths. The same route
# serves a model with within-occasion links only; it is exact there too.
#
# Estimation: EM over the paths (closed-form initial and transition updates,
# a Newton step on the loglinear measurement parameters with the paths
# stacked through the parameters they share), then a quasi-Newton and a
# Newton finish on the observed-data objective with its analytic gradient.
# Standard errors: the inverse of the observed information, the gradient
# differenced. Missing items are summed over (full-information ML under MAR).
#
# The prior, when on, is the transition model's own: alpha/K pseudo-cases on
# the initial statuses, alpha/K^2 per transition cell, and the categorical
# prior per linked set, (bayes_constants$categorical)/K^T pseudo-cases per
# path spread over the set's cells by the independence model of its observed
# marginals. On an unlinked item that is the transition model's item prior
# exactly (a/K per status and occasion, pooled over occasions for an item held
# equal across them).

.lta_ca_max_paths <- 1024L

# ------------------------------------------------------------------------------
# Set-up
# ------------------------------------------------------------------------------

# The pairs the user names, by item: within-occasion pairs (a two-column
# matrix) and items linked with themselves across occasions.
.lta_ca_parse <- function(spec, items) {
  J <- length(items)
  bad <- function(what)
    stop(sprintf(paste0(
      "`residual_associations` names %s. Give \"%s with %s\" (linked at every ",
      "occasion), \"%s with %s\" (an item with itself at adjacent occasions), ",
      "\"across_time\" (every item with itself), or a list of these."),
      what, items[1L], items[min(2L, J)], items[1L], items[1L]), call. = FALSE)
  if (is.character(spec) && length(spec) == 2L &&
      !any(grepl("\\swith\\s", spec)) &&
      !any(tolower(spec) %in% c("across_time", "all")))
    spec <- list(spec)
  if (is.character(spec)) spec <- as.list(spec)
  if (!is.list(spec) || !length(spec)) bad("nothing usable")
  within <- matrix(integer(0), 0L, 2L)
  across <- integer(0)
  for (s in spec) {
    s <- as.character(s)
    if (length(s) == 1L && tolower(s) == "across_time") {
      across <- c(across, seq_len(J)); next
    }
    if (length(s) == 1L && tolower(s) == "all") {
      if (J >= 2L) within <- rbind(within, t(utils::combn(J, 2L)))
      next
    }
    if (length(s) == 1L)
      s <- trimws(strsplit(s, "\\s+with\\s+", perl = TRUE)[[1L]])
    if (length(s) != 2L) bad(paste(sQuote(s, FALSE), collapse = ", "))
    ij <- match(s, items)
    if (anyNA(ij)) bad(paste(sQuote(s[is.na(ij)], FALSE), collapse = " and "))
    if (ij[1L] == ij[2L]) across <- c(across, ij[1L])
    else within <- rbind(within, sort(ij))
  }
  within <- within[!duplicated(within), , drop = FALSE]
  within <- within[order(within[, 1L], within[, 2L]), , drop = FALSE]
  list(within = within, across = sort(unique(across)))
}

# The pairs over the wide columns (time-major: column (t - 1) J + j), each
# with the label of the coefficient it carries. A within pair is one
# coefficient over the occasions when both items are held equal across them,
# else one per occasion; an item linked with itself is one coefficient over
# every adjacent pair of occasions.
.lta_ca_pairs <- function(parsed, J, Tn, inv, items, time_labels) {
  col <- function(j, t) (t - 1L) * J + j
  a <- b <- integer(0); lab <- disp <- character(0)
  w <- parsed$within
  for (r in seq_len(nrow(w))) {
    j1 <- w[r, 1L]; j2 <- w[r, 2L]
    tied <- inv[j1] && inv[j2]
    for (t in seq_len(Tn)) {
      a <- c(a, col(j1, t)); b <- c(b, col(j2, t))
      lab <- c(lab, if (tied) sprintf("w%d.%d", j1, j2)
                    else sprintf("w%d.%d.%d", j1, j2, t))
      disp <- c(disp, if (tied) sprintf("%s with %s", items[j1], items[j2])
                      else sprintf("%s with %s (%s)", items[j1], items[j2],
                                   time_labels[t]))
    }
  }
  for (j in parsed$across) for (t in seq_len(Tn - 1L)) {
    a <- c(a, col(j, t)); b <- c(b, col(j, t + 1L))
    lab <- c(lab, sprintf("a%d", j))
    disp <- c(disp, sprintf("%s across occasions", items[j]))
  }
  data.frame(a = a, b = b, label = lab, display = disp,
             stringsAsFactors = FALSE)
}

# Everything the likelihood needs that does not move during the fit.
.lta_ca_context <- function(X, J, Tn, K, scale, levels, inv, pairs,
                            homog, alpha, a_cat, items, time_labels,
                            rmlca = FALSE) {
  I  <- J * Tn
  jt <- data.frame(j = rep(seq_len(J), Tn), t = rep(seq_len(Tn), each = J))
  # A repeated-measures model is the transition model whose every path
  # stays put: K paths, one class for the whole sequence.
  M  <- if (rmlca) K else K^Tn
  paths <- if (rmlca) matrix(rep(seq_len(K), Tn), K) else
    as.matrix(expand.grid(rep(list(seq_len(K)), Tn)))
  dimnames(paths) <- NULL

  # Compress to distinct response patterns.
  key <- do.call(paste, c(as.data.frame(X), sep = "\r"))
  uk  <- !duplicated(key)
  case_pat <- match(key, key[uk])
  Xu <- X[uk, , drop = FALSE]
  w  <- tabulate(case_pat, nbins = nrow(Xu))

  # Parameter layout: initial logits, transition logits, main effects per
  # (item, occasion group) block, then the associations by label.
  at <- 0L
  nx <- function(n) { v <- at + seq_len(n); at <<- at + n; v }
  i_delta <- nx(K - 1L)
  n_tr <- if (rmlca) 0L else if (homog) 1L else Tn - 1L
  i_tau <- lapply(seq_len(n_tr), function(r) matrix(nx(K * (K - 1L)), K))
  blk <- matrix(0L, J, Tn)
  i_main <- list()
  for (t in seq_len(Tn)) for (j in seq_len(J)) {
    if (inv[j] && t > 1L) { blk[j, t] <- blk[j, 1L]; next }
    i_main[[length(i_main) + 1L]] <- matrix(nx(K * (levels[j] - 1L)), K)
    blk[j, t] <- length(i_main)
  }
  i_meas_start <- if (length(i_main)) min(unlist(i_main)) else at + 1L
  labs <- unique(pairs$label)
  lev_w <- rep(levels, Tn)
  i_assoc <- lapply(labs, function(l) {
    r <- match(l, pairs$label)
    nx(if (scale == "nominal")
         (lev_w[pairs$a[r]] - 1L) * (lev_w[pairs$b[r]] - 1L) else 1L)
  })
  names(i_assoc) <- labs
  p <- at

  # Linked sets: union of the pairs, each built as fit_mixture()'s emission
  # builds a component (cell grid, design, association columns).
  comp <- seq_len(I)
  for (r in seq_len(nrow(pairs))) {
    ca <- comp[pairs$a[r]]; cb <- comp[pairs$b[r]]
    comp[comp == cb] <- ca
  }
  pm <- cbind(pairs$a, pairs$b)
  # A directed link (fit_joint_classes()): `b` given `a`, its set the pair
  # alone (checked by the caller).
  dirv <- if (is.null(pairs$dir)) rep(FALSE, nrow(pairs)) else
    as.logical(pairs$dir)
  wide_names <- colnames(X) %||% paste0("V", seq_len(I))
  off <- if (scale == "binary") 1L else 0L
  comps <- lapply(unique(comp), function(g) {
    its <- which(comp == g)
    cm  <- .ca_component(its, lev_w, scale, pm, TRUE, wide_names)
    # The global parameter behind each design column, path by path.
    idx <- matrix(0L, M, ncol(cm$D))
    cl <- 0L
    for (m in seq_along(its)) {
      i  <- its[m]
      mi <- i_main[[blk[jt$j[i], jt$t[i]]]]
      for (a in seq_len(cm$levels[m] - 1L)) {
        cl <- cl + 1L
        idx[, cl] <- mi[cbind(paths[, jt$t[i]], a)]
      }
    }
    seen <- integer(0)
    for (q in seq_len(cm$n_assoc)) {
      r   <- cm$assoc_pair[q]
      pos <- sum(seen == r) + 1L
      seen <- c(seen, r)
      idx[, cm$n_main + q] <- i_assoc[[pairs$label[r]]][pos]
    }
    cm$idx <- idx
    # The stacked design: one row per (path, cell), path fastest, one column
    # per global parameter the set touches, so a set's linear predictors for
    # every path are one product and its gradient and curvature two.
    cols <- sort(unique(as.vector(idx)))
    rr <- seq_len(M * cm$ncell)
    cell_of <- (rr - 1L) %/% M + 1L
    cm$m_of <- (rr - 1L) %% M + 1L
    loc <- matrix(match(idx, cols), M)
    B <- matrix(0, length(rr), length(cols))
    for (k in seq_len(ncol(cm$D))) {
      ii <- cbind(rr, loc[cm$m_of, k])
      B[ii] <- B[ii] + cm$D[cell_of, k]
    }
    cm$B <- B; cm$cols <- cols
    dr <- which(dirv & pairs$a %in% its)
    if (length(dr)) {
      mp <- match(pairs$a[dr], its); mc <- match(pairs$b[dr], its)
      ip <- its[mp]
      l1 <- which(cols %in% as.vector(i_main[[blk[jt$j[ip], jt$t[ip]]]]))
      cm$factors <- list(
        list(loc = l1, grp = rep(1L, cm$ncell), const = log(cm$levels[mc])),
        list(loc = setdiff(seq_along(cols), l1), grp = cm$grid[, mp],
             const = 0))
    }
    # Response patterns on the set and the cells each is consistent with.
    A  <- Xu[, its, drop = FALSE] + off
    if (any(A < 1 | A > rep(cm$levels, each = nrow(A)), na.rm = TRUE))
      stop(sprintf("Item %s holds a code outside its categories.",
                   wide_names[its[1L]]), call. = FALSE)
    A0 <- A; A0[is.na(A0)] <- 0
    k2 <- drop(A0 %*% cumprod(c(1, cm$levels + 1))[seq_along(its)])
    u2 <- unique(k2)
    cm$pat  <- match(k2, u2)
    U  <- A0[match(u2, k2), , drop = FALSE]
    mask <- matrix(1, nrow(U), cm$ncell)
    for (m in seq_along(its)) {
      s <- U[, m] > 0
      if (any(s)) mask[s, ] <- mask[s, ] * outer(U[s, m], cm$grid[, m], "==")
    }
    cm$mask <- mask
    # The prior's centre: the independence model of the set's observed
    # marginals among the cases that answered all of it; for an unlinked
    # item held equal across occasions, its marginal pooled over them (the
    # transition model's item prior).
    cen <- rep(1, cm$ncell)
    pool <- length(its) == 1L && inv[jt$j[its]]
    for (m in seq_along(its)) {
      if (pool) {
        cols <- (seq_len(Tn) - 1L) * J + jt$j[its]
        v <- as.vector(Xu[, cols] + off); ww <- rep(w, Tn)
        ok <- !is.na(v)
        v <- v[ok]; ww <- ww[ok]
      } else {
        ok <- stats::complete.cases(A)
        v <- A[ok, m]; ww <- w[ok]
      }
      mg <- vapply(seq_len(cm$levels[m]), function(a) sum(ww[v == a]), 0)
      mg <- if (sum(mg) > 0) mg / sum(mg) else rep(1 / length(mg), length(mg))
      cen <- cen * mg[cm$grid[, m]]
    }
    cm$centre <- cen
    cm$blank <- all(is.na(Xu[, its]))
    cm
  })
  # A set no case answered is dropped: it adds nothing to the likelihood or
  # its gradient, and its parameters are shared with the column the item is
  # observed in (the blank half of fit_joint_classes()'s stacked layout),
  # where the prior already prices them; kept, it would price them twice.
  comps <- Filter(function(cm) !cm$blank, comps)

  list(X = Xu, w = w, case_pat = case_pat, first_case = which(uk), J = J, Tn = Tn, K = K, M = M,
       paths = paths, scale = scale, levels = levels, inv = inv,
       homog = homog, n_tr = n_tr, rmlca = rmlca, alpha = alpha, a_cat = a_cat,
       i_delta = i_delta, i_tau = i_tau, i_main = i_main, blk = blk,
       i_assoc = i_assoc, i_meas = if (p >= i_meas_start)
         seq(i_meas_start, p) else integer(0),
       p = p, pairs = pairs, comps = comps, items = items,
       time_labels = time_labels, jt = jt)
}

# ------------------------------------------------------------------------------
# The objective
# ------------------------------------------------------------------------------

.lta_ca_lse <- function(v) { m <- max(v); m + log(sum(exp(v - m))) }

# A linked set's cell log-probabilities, paths by cells.
.lta_ca_logp <- function(cm, th, M) {
  if (!is.null(cm$factors)) return(.lta_ca_logp_factored(cm, th, M))
  E  <- matrix(cm$B %*% th[cm$cols], M)
  mx <- E[cbind(seq_len(M), max.col(E, "first"))]
  E - (mx + log(rowSums(exp(E - mx))))
}

# A directed link (fit_joint_classes(): b's logit takes a as a predictor)
# makes its set a product of conditional tables, P(a | path) P(b | a, path),
# rather than one loglinear table. Each factor is a block of the set's
# design columns normalised within groups of cells: the parent's main
# effects over every cell (its terms do not vary with b, so the total is
# L_b times the sum over a, which `const` = log L_b takes back out), the
# child's main effects and the association within each value of a.
.lta_ca_factor_E <- function(cm, f, th, M)
  matrix(cm$B[, f$loc, drop = FALSE] %*% th[cm$cols[f$loc]], M)

# Row-wise log-sum-exp within the cell groups `grp`, spread back to the cells.
.lta_ca_glse <- function(E, grp) {
  out <- E
  for (g in unique(grp)) {
    s  <- grp == g
    Eg <- E[, s, drop = FALSE]
    mx <- Eg[cbind(seq_len(nrow(Eg)), max.col(Eg, "first"))]
    out[, s] <- mx + log(rowSums(exp(Eg - mx)))
  }
  out
}

# Row-wise sums within the cell groups, spread back to the cells.
.lta_ca_gsum <- function(N, grp) {
  out <- N
  for (g in unique(grp)) {
    s <- grp == g
    out[, s] <- rowSums(N[, s, drop = FALSE])
  }
  out
}

.lta_ca_logp_factored <- function(cm, th, M) {
  lp <- 0
  for (f in cm$factors) {
    E  <- .lta_ca_factor_E(cm, f, th, M)
    lp <- lp + E - .lta_ca_glse(E, f$grp) +
      matrix(f$const, M, cm$ncell, byrow = TRUE)
  }
  lp
}

# The gradient of sum(N * logp) over the set's columns (cm$cols), N a paths
# by cells table of counts: each factor's design against the counts less
# their group totals spread by the factor's within-group probabilities. A
# single-factor set (every set without a directed link) is N - n P.
.lta_ca_comp_grad <- function(cm, th, M, N, P = NULL) {
  if (is.null(cm$factors)) {
    P <- P %||% exp(.lta_ca_logp(cm, th, M))
    return(drop(crossprod(cm$B, as.vector(N - rowSums(N) * P))))
  }
  g <- numeric(length(cm$cols))
  for (f in cm$factors) {
    E <- .lta_ca_factor_E(cm, f, th, M)
    S <- exp(E - .lta_ca_glse(E, f$grp))
    G <- N - .lta_ca_gsum(N, f$grp) * S
    g[f$loc] <- g[f$loc] + drop(crossprod(cm$B[, f$loc, drop = FALSE],
                                          as.vector(G)))
  }
  g
}

# Minus the curvature of sum(N * logp) over the set's columns, at fixed N
# (the expected complete-data information): for each factor and cell group,
# the multinomial's B' diag(n S) B - n (B'S)(B'S)', path by path.
.lta_ca_comp_info <- function(cm, th, M, N) {
  q <- length(cm$cols)
  H <- matrix(0, q, q)
  fs <- cm$factors %||% list(list(loc = seq_len(q), grp = rep(1L, cm$ncell),
                                  const = 0))
  for (f in fs) {
    B  <- cm$B[, f$loc, drop = FALSE]
    E  <- .lta_ca_factor_E(cm, f, th, M)
    S  <- exp(E - .lta_ca_glse(E, f$grp))
    Ng <- .lta_ca_gsum(N, f$grp)
    Hf <- crossprod(B, as.vector(Ng * S) * B)
    for (g in unique(f$grp)) {
      s   <- f$grp == g
      rws <- as.vector(matrix(seq_len(M * cm$ncell), M)[, s])
      Bb  <- rowsum(B[rws, , drop = FALSE] * as.vector(S[, s, drop = FALSE]),
                    cm$m_of[rws], reorder = TRUE)
      ng  <- Ng[, which(s)[1L]]
      Hf  <- Hf - crossprod(sqrt(ng) * Bb)
    }
    H[f$loc, f$loc] <- H[f$loc, f$loc] + Hf
  }
  H
}

# Initial and transition log-probabilities and each path's log-probability.
.lta_ca_struct <- function(th, ctx) {
  K <- ctx$K
  ld <- c(0, th[ctx$i_delta]); ld <- ld - .lta_ca_lse(ld)
  lt <- lapply(ctx$i_tau, function(ix) {
    m <- cbind(0, matrix(th[ix], K))
    m - apply(m, 1L, .lta_ca_lse)
  })
  P  <- ctx$paths
  lp <- ld[P[, 1L]]
  if (!ctx$rmlca) for (t in seq_len(ctx$Tn - 1L))
    lp <- lp + lt[[if (ctx$homog) 1L else t]][cbind(P[, t], P[, t + 1L])]
  list(ld = ld, lt = lt, lpi = lp)
}

# Log-likelihood, and on request the posterior over paths, the expected cell
# tables and the analytic gradient.
.lta_ca_core <- function(th, ctx, stats = FALSE, grad = FALSE, R = NULL) {
  M  <- ctx$M
  st <- .lta_ca_struct(th, ctx)
  U  <- nrow(ctx$X)
  LL <- matrix(st$lpi, U, M, byrow = TRUE)
  Pl <- vector("list", length(ctx$comps)); Po <- Pl
  for (g in seq_along(ctx$comps)) {
    cm <- ctx$comps[[g]]
    Pl[[g]] <- exp(.lta_ca_logp(cm, th, M))
    Po[[g]] <- pmax(cm$mask %*% t(Pl[[g]]), 1e-300)
    LL <- LL + log(Po[[g]])[cm$pat, , drop = FALSE]
  }
  mx  <- LL[cbind(seq_len(U), max.col(LL, "first"))]
  lse <- mx + log(rowSums(exp(LL - mx)))
  out <- list(ll = sum(ctx$w * lse), lse = lse, struct = st)
  if (!stats && !grad) return(out)
  # A given posterior (a warm start's) replaces the model's own.
  R  <- R %||% exp(LL - lse)
  WR <- ctx$w * R
  out$R <- R
  out$Rm <- colSums(WR)
  out$N <- out$nk <- vector("list", length(ctx$comps))
  for (g in seq_along(ctx$comps)) {
    cm <- ctx$comps[[g]]
    W  <- rowsum(WR, cm$pat, reorder = TRUE)
    out$N[[g]]  <- Pl[[g]] * t(crossprod(cm$mask, W / Po[[g]]))
    out$nk[[g]] <- colSums(W)
  }
  out$P <- Pl
  if (grad) out$grad <- .lta_ca_grad_from(th, ctx, out)
  out
}

# The log-likelihood's gradient from the E-step pieces (Fisher's identity).
.lta_ca_grad_from <- function(th, ctx, e) {
  K <- ctx$K
  g <- numeric(ctx$p)
  st <- e$struct
  P  <- ctx$paths
  n1 <- vapply(seq_len(K), function(k) sum(e$Rm[P[, 1L] == k]), 0)
  g[ctx$i_delta] <- (n1 - sum(n1) * exp(st$ld))[-1L]
  for (r in seq_len(ctx$n_tr)) {
    xi <- .lta_ca_xi(ctx, e$Rm, r)
    tr <- exp(st$lt[[r]])
    g[ctx$i_tau[[r]]] <- (xi - rowSums(xi) * tr)[, -1L]
  }
  for (gg in seq_along(ctx$comps)) {
    cm <- ctx$comps[[gg]]
    g[cm$cols] <- g[cm$cols] +
      .lta_ca_comp_grad(cm, th, ctx$M, e$N[[gg]], e$P[[gg]])
  }
  g
}

# Expected transition counts for transition table r.
.lta_ca_xi <- function(ctx, Rm, r) {
  K <- ctx$K; P <- ctx$paths
  steps <- if (ctx$homog) seq_len(ctx$Tn - 1L) else r
  xi <- matrix(0, K, K)
  for (t in steps)
    xi <- xi + tapply(Rm, list(factor(P[, t], seq_len(K)),
                               factor(P[, t + 1L], seq_len(K))), sum,
                      default = 0)
  unname(xi)
}

# The log-prior and its gradient.
.lta_ca_prior <- function(th, ctx, grad = FALSE) {
  K <- ctx$K; M <- ctx$M
  al <- ctx$alpha; ac <- ctx$a_cat
  val <- 0; g <- if (grad) numeric(ctx$p)
  st <- .lta_ca_struct(th, ctx)
  if (al > 0) {
    val <- val + (al / K) * sum(st$ld)
    if (grad) g[ctx$i_delta] <- (al / K) * (1 - K * exp(st$ld))[-1L]
    for (r in seq_len(ctx$n_tr)) {
      val <- val + (al / K^2) * sum(st$lt[[r]])
      if (grad) g[ctx$i_tau[[r]]] <- ((al / K^2) * (1 - K * exp(st$lt[[r]])))[, -1L]
    }
  }
  if (ac > 0) {
    c0 <- ac / M
    for (cm in ctx$comps) {
      lp <- .lta_ca_logp(cm, th, M)
      val <- val + c0 * sum(lp %*% cm$centre)
      if (grad)
        g[cm$cols] <- g[cm$cols] + .lta_ca_comp_grad(
          cm, th, M, c0 * matrix(cm$centre, M, cm$ncell, byrow = TRUE),
          exp(lp))
    }
  }
  list(val = val, grad = g)
}

.lta_ca_objective <- function(th, ctx) {
  .lta_ca_core(th, ctx)$ll + .lta_ca_prior(th, ctx)$val
}

.lta_ca_gradient <- function(th, ctx) {
  .lta_ca_core(th, ctx, grad = TRUE)$grad + .lta_ca_prior(th, ctx, TRUE)$grad
}

# ------------------------------------------------------------------------------
# EM
# ------------------------------------------------------------------------------

.lta_ca_logit_rows <- function(p) {
  p <- pmax(p, 1e-12)
  lg <- log(p)
  pmin(pmax(lg[, -1L, drop = FALSE] - lg[, 1L], -30), 30)
}

.lta_ca_mstep <- function(th, ctx, e) {
  K <- ctx$K; M <- ctx$M; P <- ctx$paths
  al <- ctx$alpha
  n1 <- vapply(seq_len(K), function(k) sum(e$Rm[P[, 1L] == k]), 0)
  d  <- (n1 + al / K) / (sum(n1) + al)
  th[ctx$i_delta] <- .lta_ca_logit_rows(matrix(d, 1L))
  for (r in seq_len(ctx$n_tr)) {
    xi <- .lta_ca_xi(ctx, e$Rm, r) + al / K^2
    th[ctx$i_tau[[r]]] <- .lta_ca_logit_rows(xi / rowSums(xi))
  }
  if (!length(ctx$i_meas)) return(th)
  # One Newton step on the expected complete-data measurement objective
  # (concave), halved until it does not fall.
  c0 <- ctx$a_cat / M
  Ntot <- lapply(seq_along(ctx$comps), function(g)
    e$N[[g]] + c0 * matrix(ctx$comps[[g]]$centre, M, ctx$comps[[g]]$ncell,
                           byrow = TRUE))
  Q <- function(v) {
    s <- 0
    for (g in seq_along(ctx$comps))
      s <- s + sum(Ntot[[g]] * .lta_ca_logp(ctx$comps[[g]], v, M))
    s
  }
  im <- ctx$i_meas
  G  <- numeric(ctx$p)
  H  <- matrix(0, ctx$p, ctx$p)
  for (g in seq_along(ctx$comps)) {
    cm <- ctx$comps[[g]]
    cl <- cm$cols
    G[cl] <- G[cl] + .lta_ca_comp_grad(cm, th, M, Ntot[[g]])
    H[cl, cl] <- H[cl, cl] + .lta_ca_comp_info(cm, th, M, Ntot[[g]])
  }
  Hm <- H[im, im, drop = FALSE]
  step <- tryCatch(solve(Hm + diag(1e-8, length(im)), G[im]),
                   error = function(err) G[im] / pmax(diag(Hm), 1e-8))
  q0 <- Q(th); s <- 1
  repeat {
    cand <- th
    cand[im] <- pmin(pmax(th[im] + s * step, -30), 30)
    q1 <- Q(cand)
    if (is.finite(q1) && q1 >= q0 - 1e-10 * abs(q0)) break
    s <- s / 2
    if (s < 1e-6) { cand <- th; break }
  }
  cand
}

.lta_ca_em <- function(th, ctx, max_iter, tol) {
  f_old <- -Inf; conv <- FALSE; it <- 0L
  for (it in seq_len(max_iter)) {
    e <- .lta_ca_core(th, ctx, stats = TRUE)
    f <- e$ll + .lta_ca_prior(th, ctx)$val
    if (is.finite(f_old) && abs(f - f_old) <= tol * (1 + abs(f))) {
      conv <- TRUE; break
    }
    f_old <- f
    th <- .lta_ca_mstep(th, ctx, e)
  }
  list(th = th, f = f, iter = it, converged = conv)
}

.lta_ca_random_start <- function(ctx) {
  K <- ctx$K
  th <- numeric(ctx$p)
  d <- stats::runif(K, 0.5, 1.5)
  th[ctx$i_delta] <- .lta_ca_logit_rows(matrix(d / sum(d), 1L))
  for (r in seq_len(ctx$n_tr)) {
    tr <- matrix(stats::runif(K * K, 0.2, 1), K) + diag(2, K)
    th[ctx$i_tau[[r]]] <- .lta_ca_logit_rows(tr / rowSums(tr))
  }
  for (b in seq_along(ctx$i_main)) {
    ix <- ctx$i_main[[b]]
    l  <- ncol(ix) + 1L
    pr <- matrix(stats::runif(K * l, 0.25, 0.75), K)
    th[ix] <- .lta_ca_logit_rows(pr)
  }
  th
}

# ------------------------------------------------------------------------------
# The finish and the standard errors
# ------------------------------------------------------------------------------

# The objective's curvature over the `free` coordinates, the analytic
# gradient differenced.
.lta_ca_hessian <- function(th, ctx, free = seq_along(th)) {
  q <- length(free)
  H <- matrix(0, q, q)
  for (a in seq_len(q)) {
    i <- free[a]
    h <- 1e-5 * max(1, abs(th[i]))
    up <- th; up[i] <- up[i] + h
    dn <- th; dn[i] <- dn[i] - h
    H[, a] <- (.lta_ca_gradient(up, ctx)[free] -
                 .lta_ca_gradient(dn, ctx)[free]) / (2 * h)
  }
  (H + t(H)) / 2
}

# The directions in which the objective runs off to a boundary: within one
# row of logits against a first category (an initial or transition row, an
# item's terms for one status), a category whose probability is ~0 pushes
# its own coordinate out, and a first category at ~0 pushes the whole row
# out together. Each such direction is held fixed in the finish and has no
# standard error; every other combination of the row (the ratio of two
# ordinary categories measured against an empty first one, say) stays free.
# Returns a p x d matrix of unit directions (d may be 0).
.lta_ca_boundary <- function(th, ctx, eps = 1e-7) {
  rows <- c(list(ctx$i_delta),
            unlist(lapply(ctx$i_tau, function(m) lapply(seq_len(nrow(m)),
                                                       function(k) m[k, ])),
                   recursive = FALSE),
            unlist(lapply(ctx$i_main, function(m) lapply(seq_len(nrow(m)),
                                                        function(k) m[k, ])),
                   recursive = FALSE))
  dirs <- list()
  for (ix in rows) {
    v <- c(0, th[ix])
    pr <- exp(v - max(v)); pr <- pr / sum(pr)
    if (pr[1L] < eps) {
      d <- numeric(ctx$p); d[ix] <- 1 / sqrt(length(ix))
      dirs[[length(dirs) + 1L]] <- d
    }
    for (j in which(pr[-1L] < eps)) {
      d <- numeric(ctx$p); d[ix[j]] <- 1
      dirs[[length(dirs) + 1L]] <- d
    }
  }
  if (!length(dirs)) return(matrix(0, ctx$p, 0))
  D <- do.call(cbind, dirs)
  # Keep an independent set.
  q <- qr(D)
  D[, q$pivot[seq_len(q$rank)], drop = FALSE]
}

# An orthonormal basis of the free directions: the complement of `D`.
.lta_ca_free_basis <- function(D, p) {
  if (!ncol(D)) return(diag(p))
  Q <- qr.Q(qr(D), complete = TRUE)
  Q[, -seq_len(ncol(D)), drop = FALSE]
}

.lta_ca_bfgs <- function(th, ctx) {
  f0 <- .lta_ca_objective(th, ctx)
  o <- stats::optim(th, function(v) -.lta_ca_objective(v, ctx),
                    function(v) -.lta_ca_gradient(v, ctx), method = "BFGS",
                    control = list(maxit = 2000L, reltol = 1e-15))
  if (!(is.finite(o$value) && -o$value >= f0)) return(list(th = th, f = f0))
  # A probability logit that climbed past the package's edge (.qn_edge) is
  # a cell the data drive to zero: brought back to the edge, which moves the
  # objective by less than exp(-.qn_edge) per case; the associations are
  # free.
  th <- o$par
  lg <- setdiff(seq_along(th), unlist(ctx$i_assoc))
  th[lg] <- pmin(pmax(th[lg], -.qn_edge), .qn_edge)
  list(th = th, f = .lta_ca_objective(th, ctx))
}

# Newton on the coordinates off the wall, from a point near the maximum.
.lta_ca_newton <- function(th, ctx) {
  D <- .lta_ca_boundary(th, ctx)
  N <- .lta_ca_free_basis(D, ctx$p)
  f <- .lta_ca_objective(th, ctx)
  Hs <- NULL
  for (it in seq_len(8L)) {
    g  <- drop(crossprod(N, .lta_ca_gradient(th, ctx)))
    Hs <- crossprod(N, .lta_ca_hessian(th, ctx) %*% N)
    if (max(abs(g)) < 1e-7) break
    step <- tryCatch(drop(N %*% solve(-Hs, g)), error = function(err) NULL)
    if (is.null(step) || any(!is.finite(step))) break
    s <- 1
    repeat {
      cand <- th + s * step
      f1 <- .lta_ca_objective(cand, ctx)
      if (is.finite(f1) && f1 >= f - 1e-10) break
      s <- s / 2
      if (s < 1e-6) { cand <- th; f1 <- f; break }
    }
    if (identical(cand, th)) break
    th <- cand; f <- f1
  }
  if (is.null(Hs)) Hs <- crossprod(N, .lta_ca_hessian(th, ctx) %*% N)
  list(th = th, f = f, N = N, D = D, hessian = Hs,
       grad = drop(crossprod(N, .lta_ca_gradient(th, ctx))))
}

# A start built from a case-by-path posterior: the M-step run against it
# until the measurement parameters settle. The posterior comes from the fit
# of the same model without associations (for a transition model, the
# product of its per-occasion posteriors).
.lta_ca_warm <- function(ctx, R) {
  R <- R[ctx$first_case, , drop = FALSE]
  R <- R / rowSums(R)
  th <- numeric(ctx$p)
  for (it in seq_len(20L))
    th <- .lta_ca_mstep(th, ctx, .lta_ca_core(th, ctx, stats = TRUE, R = R))
  th
}

# Relabel statuses (largest first at the first occasion), as fit_lta() does.
.lta_ca_relabel <- function(th, ctx) {
  K <- ctx$K
  st <- .lta_ca_struct(th, ctx)
  ord <- order(exp(st$ld), decreasing = TRUE)
  if (identical(ord, seq_len(K))) return(th)
  th[ctx$i_delta] <- .lta_ca_logit_rows(matrix(exp(st$ld)[ord], 1L))
  for (r in seq_len(ctx$n_tr))
    th[ctx$i_tau[[r]]] <- .lta_ca_logit_rows(exp(st$lt[[r]])[ord, ord, drop = FALSE])
  for (b in seq_along(ctx$i_main)) {
    ix <- ctx$i_main[[b]]
    th[ix] <- th[ix[ord, , drop = FALSE]]
  }
  th
}

# ------------------------------------------------------------------------------
# The fit
# ------------------------------------------------------------------------------

.lta_ca_fit <- function(X, prep, engine, measurement, K, inv_items,
                        residual_associations, homog, alpha, bayes_constants,
                        n_init, max_iter, tol, random_state, order_by_size,
                        standard_errors, empty_rows, n_input_rows, call,
                        rmlca = FALSE, warm = NULL) {
  J <- prep$n_items; Tn <- prep$n_times
  scale <- c(binary = "binary", bernoulli = "binary",
             categorical = "nominal", multinoulli = "nominal",
             ordinal = "ordinal")[[measurement]]
  levels <- if (scale == "binary") rep(2L, J) else as.integer(engine$cats)
  inv <- seq_len(J) %in% inv_items
  M <- if (rmlca) K else K^Tn
  if (M > .lta_ca_max_paths)
    stop(sprintf(paste0(
      "With residual associations the model sums over every status path: ",
      "%d statuses over %d occasions is %s paths, above the %d it holds. ",
      "Use fewer statuses or occasions."), K, Tn,
      format(M, big.mark = ","), .lta_ca_max_paths), call. = FALSE)
  # fit_joint_classes() hands over its pairs already laid out on the wide
  # columns (.joint_ca_pairs()).
  pairs <- if (inherits(residual_associations, "lta_ca_pairs"))
    as.data.frame(unclass(residual_associations), stringsAsFactors = FALSE)
  else .lta_ca_pairs(.lta_ca_parse(residual_associations, prep$item_names),
                     J, Tn, inv, prep$item_names, prep$time_labels)
  if (!nrow(pairs))
    stop("`residual_associations` names no pair.", call. = FALSE)
  a_cat <- bayes_constants[["categorical"]] %||% 1
  ctx <- .lta_ca_context(X, J, Tn, K, scale, levels, inv, pairs, homog,
                         alpha, a_cat, prep$item_names, prep$time_labels,
                         rmlca = rmlca)

  if (!is.null(random_state)) set.seed(random_state)
  n_init <- max(1L, as.integer(n_init))
  # The warm start: the case-by-path posterior of the same model without
  # associations, fitted by its own search, starts one run that always goes
  # on to the second stage. Then the random starts: stage 1 a short EM run
  # each, stage 2 the best quarter to convergence and through the finish.
  Rw <- if (is.function(warm)) tryCatch(warm(), error = function(err) NULL)
  if (!is.null(random_state)) set.seed(random_state)
  ok_w <- is.matrix(Rw) && nrow(Rw) == nrow(X) && ncol(Rw) == M && all(is.finite(Rw))
  starts <- lapply(seq_len(n_init), function(s)
    .lta_ca_em(.lta_ca_random_start(ctx), ctx, 25L, tol))
  if (ok_w)
    starts <- c(list(.lta_ca_em(.lta_ca_warm(ctx, Rw), ctx, 25L, tol)), starts)
  fs <- vapply(starts, `[[`, 0, "f")
  fs[!is.finite(fs)] <- -Inf
  n2 <- min(length(starts), max(2L, ceiling(n_init / 4)))
  keep <- order(fs, decreasing = TRUE)[seq_len(n2)]
  if (ok_w && !(1L %in% keep)) keep <- c(1L, keep)
  runs <- lapply(starts[keep], function(s) {
    r <- .lta_ca_em(s$th, ctx, min(max_iter, 50L), 1e-8)
    c(.lta_ca_bfgs(r$th, ctx), list(iter = r$iter + s$iter))
  })
  ff <- vapply(runs, `[[`, 0, "f")
  n_rep <- sum(abs(ff - max(ff)) <= 1e-2)
  attr(n_rep, "of") <- length(ff)
  b0 <- runs[[which.max(ff)]]
  th <- b0$th
  if (order_by_size) th <- .lta_ca_relabel(th, ctx)
  best <- .lta_ca_newton(th, ctx)
  th <- best$th
  e  <- .lta_ca_core(th, ctx, stats = TRUE)
  lp <- .lta_ca_prior(th, ctx)$val
  converged <- max(abs(best$grad)) < 1e-3
  best$iter <- b0$iter

  V <- NULL
  if (!identical(standard_errors, FALSE)) {
    # The inverse curvature on the free directions, mapped back; a
    # coordinate that moves along a boundary direction has no standard
    # error.
    Vs <- tryCatch(solve(-best$hessian), error = function(err) NULL)
    if (!is.null(Vs) && all(is.finite(diag(Vs)) & diag(Vs) >= 0)) {
      V <- best$N %*% Vs %*% t(best$N)
      if (ncol(best$D)) {
        hit <- rowSums(abs(best$D)) > 0
        V[hit, ] <- NA_real_; V[, hit] <- NA_real_
      }
    }
  }
  # The package's replication warning, in the same class, when only one of
  # the runs carried to the end reached the reported maximum.
  if (n_rep == 1L && length(ff) > 1L)
    warning(structure(class = c("mixtureEM_replication", "warning", "condition"),
                      list(message = sprintf(paste0(
                        "The reported solution was found by 1 of the %d starts ",
                        "carried to the end (%d drawn): %s."), length(ff), n_init,
                        .replication_advice(n_init, length(ff))), call = NULL)))
  .lta_ca_object(th, ctx, e, lp, V, converged, best$iter, n_init, n_rep,
                 measurement, empty_rows, n_input_rows, call)
}

# ------------------------------------------------------------------------------
# The object
# ------------------------------------------------------------------------------

.lta_ca_object <- function(th, ctx, e, log_prior, V, converged, n_iter,
                           n_init, n_rep, measurement, empty_rows,
                           n_input_rows, call) {
  K <- ctx$K; Tn <- ctx$Tn; J <- ctx$J; M <- ctx$M; P <- ctx$paths
  st <- e$struct
  pi_m <- exp(st$lpi)
  slab <- paste0(if (ctx$rmlca) "C" else "S", seq_len(K))
  init <- stats::setNames(exp(st$ld), slab)
  n_steps <- if (ctx$rmlca) 0L else Tn - 1L
  trans <- lapply(seq_len(n_steps), function(t) {
    m <- exp(st$lt[[if (ctx$homog) 1L else t]])
    dimnames(m) <- list(from = slab, to = slab)
    m
  })
  names(trans) <- paste(ctx$time_labels[-Tn], ctx$time_labels[-1L],
                        sep = "->")[seq_len(n_steps)]
  prev <- t(vapply(seq_len(Tn), function(t)
    vapply(seq_len(K), function(k) sum(pi_m[P[, t] == k]), 0), numeric(K)))
  dimnames(prev) <- list(ctx$time_labels, slab)

  # Each item's response probabilities given the status at its occasion: the
  # model's own marginal, averaged over the paths through that status.
  item_probs <- lapply(seq_len(Tn), function(t) {
    out <- lapply(seq_len(J), function(j) NULL); names(out) <- ctx$items
    out
  })
  names(item_probs) <- ctx$time_labels
  for (g in seq_along(ctx$comps)) {
    cm <- ctx$comps[[g]]
    Pg <- e$P[[g]]
    for (m in seq_along(cm$items)) {
      i <- cm$items[m]; j <- ctx$jt$j[i]; t <- ctx$jt$t[i]
      pm <- t(rowsum(t(Pg), cm$grid[, m], reorder = TRUE))   # M x l
      tab <- t(vapply(seq_len(K), function(k) {
        sel <- P[, t] == k
        colSums(pm[sel, , drop = FALSE] * pi_m[sel]) / sum(pi_m[sel])
      }, numeric(ncol(pm))))
      dimnames(tab) <- list(slab, if (ctx$scale == "binary") c("0", "1")
                                  else as.character(seq_len(ncol(pm))))
      item_probs[[t]][[j]] <- tab
    }
  }

  # Associations, by label, with standard errors.
  se_all <- if (is.null(V)) rep(NA_real_, ctx$p) else sqrt(diag(V))
  arows <- lapply(names(ctx$i_assoc), function(l) {
    ix <- ctx$i_assoc[[l]]
    r  <- match(l, ctx$pairs$label)
    occ <- sum(ctx$pairs$label == l)
    cell <- if (length(ix) == 1L) NA_character_ else {
      la <- ctx$levels[ctx$jt$j[ctx$pairs$a[r]]]
      lb <- ctx$levels[ctx$jt$j[ctx$pairs$b[r]]]
      g  <- expand.grid(b = seq_len(lb)[-1L], a = seq_len(la)[-1L])
      sprintf("%d:%d", g$a, g$b)
    }
    wn <- colnames(ctx$X)
    data.frame(pair = ctx$pairs$display[r], cell = cell, estimate = th[ix],
               se = se_all[ix], odds_ratio = exp(th[ix]), n_links = occ,
               first_link = paste(wn[ctx$pairs$a[r]], wn[ctx$pairs$b[r]],
                                  sep = "-"),
               stringsAsFactors = FALSE)
  })
  assoc <- do.call(rbind, arows)
  rownames(assoc) <- NULL

  # Delta-method standard errors of the initial and transition probabilities.
  sm_se <- function(lp, ix) {
    if (is.null(V)) return(rep(NA_real_, length(lp)))
    p <- exp(lp)
    Jm <- (diag(p) - tcrossprod(p))[, -1L, drop = FALSE]
    sqrt(pmax(diag(Jm %*% V[ix, ix, drop = FALSE] %*% t(Jm)), 0))
  }
  init_se <- stats::setNames(sm_se(st$ld, ctx$i_delta), slab)
  trans_se <- lapply(seq_len(n_steps), function(t) {
    r <- if (ctx$homog) 1L else t
    ix <- ctx$i_tau[[r]]
    m <- t(vapply(seq_len(K), function(k)
      sm_se(st$lt[[r]][k, ], ix[k, ]), numeric(K)))
    dimnames(m) <- list(from = slab, to = slab)
    m
  })
  names(trans_se) <- names(trans)

  # Per-case status posteriors by occasion.
  Rc <- e$R[ctx$case_pat, , drop = FALSE]
  post <- lapply(seq_len(Tn), function(t) {
    m <- vapply(seq_len(K), function(k) rowSums(Rc[, P[, t] == k, drop = FALSE]),
                numeric(nrow(Rc)))
    m <- matrix(m, ncol = K); colnames(m) <- slab
    m
  })
  names(post) <- ctx$time_labels

  n <- sum(ctx$w); p <- ctx$p; ll <- e$ll
  Rp <- pmax(e$R, 1e-300)
  ent <- if (M > 1L)
    1 - sum(ctx$w * rowSums(-e$R * log(Rp))) / (n * log(M)) else 1
  metrics <- list(ll = ll, log_prior = log_prior, n_params = p, n = n,
                  aic = -2 * ll + 2 * p, bic = -2 * ll + p * log(n),
                  sabic = -2 * ll + p * log((n + 2) / 24),
                  entropy = ent, n_starts = n_init,
                  n_replicated = as.integer(n_rep),
                  n_finished = attr(n_rep, "of") %||% NA_integer_)
  if (!is.null(V)) {
    nm <- .lta_ca_par_names(ctx)
    dimnames(V) <- list(nm, nm)
  }
  structure(list(
    model = if (ctx$rmlca) "rmlca" else "lta", n_statuses = K, n_times = Tn, n_items = J, item_names = ctx$items,
    time_labels = ctx$time_labels, measurement = measurement,
    scale = ctx$scale, invariant_items = which(ctx$inv),
    tau_homogeneous = ctx$homog, initial = init, initial_se = init_se,
    transitions = trans, transitions_se = trans_se, prevalences = prev,
    item_probs = item_probs, associations = assoc, posterior = post,
    coefficients = stats::setNames(th, .lta_ca_par_names(ctx)), vcov = V,
    log_likelihood = ll, n_params = p, metrics = metrics,
    # What absolute_fit() scores: the cases, each one's log-likelihood and
    # every column's number of categories.
    data = ctx$X[ctx$case_pat, , drop = FALSE],
    ll_case = e$lse[ctx$case_pat],
    col_levels = rep(as.integer(ctx$levels), Tn),
    converged = converged, n_iter = n_iter, smoothing = ctx$alpha,
    bayes_categorical = ctx$a_cat,
    missing_data = list(n_empty_rows = length(empty_rows),
                        empty_rows = empty_rows, n_input_rows = n_input_rows,
                        n_incomplete = sum(ctx$w[!stats::complete.cases(ctx$X)])),
    call = call), class = "lta_assoc")
}

.lta_ca_par_names <- function(ctx) {
  K <- ctx$K
  nm <- character(ctx$p)
  nm[ctx$i_delta] <- if (ctx$rmlca) sprintf("class[C%d]", seq_len(K)[-1L])
                     else sprintf("initial[S%d]", seq_len(K)[-1L])
  for (r in seq_len(ctx$n_tr)) {
    tl <- if (ctx$homog) "all" else
      paste(ctx$time_labels[r], ctx$time_labels[r + 1L], sep = "->")
    nm[ctx$i_tau[[r]]] <- sprintf("transition[%s][S%d->S%d]", tl,
                                 rep(seq_len(K), K - 1L),
                                 rep(seq_len(K)[-1L], each = K))
  }
  for (j in seq_len(ctx$J)) for (t in seq_len(ctx$Tn)) {
    b <- ctx$blk[j, t]
    if (ctx$inv[j] && t > 1L) next
    ix <- ctx$i_main[[b]]
    occ <- if (ctx$inv[j]) "" else paste0(",", ctx$time_labels[t])
    nm[ix] <- sprintf("item[%s%s][%s%d][cat %d]", ctx$items[j], occ,
                      if (ctx$rmlca) "C" else "S",
                      rep(seq_len(K), ncol(ix)), rep(seq_len(ncol(ix)) + 1L, each = K))
  }
  for (l in names(ctx$i_assoc)) {
    ix <- ctx$i_assoc[[l]]
    d  <- ctx$pairs$display[match(l, ctx$pairs$label)]
    nm[ix] <- if (length(ix) == 1L) sprintf("association[%s]", d)
              else sprintf("association[%s][%d]", d, seq_along(ix))
  }
  nm
}

# ------------------------------------------------------------------------------
# Methods
# ------------------------------------------------------------------------------

#' Methods for latent transition models with residual associations
#'
#' A model fitted by [`fit_lta()`] with `residual_associations` has class
#' `"lta_assoc"`. Its status paths are summed over exactly, so it carries its
#' own methods: `print()` and `summary()`, `logLik()` (and through it `AIC()`
#' and `BIC()`), `vcov()`, `coef()` and `predict()`, which returns each
#' case's status posterior probabilities by occasion (`type = "posterior"`)
#' or the most probable status at each occasion (`type = "status"`).
#'
#' [`fit_joint_classes()`] with `residual_associations` returns a
#' `"joint_assoc"` object, which inherits these and reads as two class
#' variables: `print()` shows the joint class probabilities and the links,
#' `summary()` adds P(y | x) and each variable's item probabilities, and
#' `predict()` returns the `x` and `y` posteriors.
#'
#' @param object,x A model fitted by [`fit_lta()`] with
#'   `residual_associations`.
#' @param type For `predict()`: `"posterior"` or `"status"`.
#' @param newdata Not available yet for these models; must be `NULL`.
#' @param digits Number of digits to print.
#' @param ... Ignored.
#' @name lta_assoc-methods
#' @return `print()` and `summary()` return `x` invisibly; `logLik()` a
#'   `"logLik"` object; `vcov()` the covariance matrix of the free parameters
#'   (logits for the probabilities, the association coefficients as they are);
#'   `coef()` those parameters; `predict()` a list of case-by-status matrices,
#'   one per occasion, or a case-by-occasion matrix of statuses.
NULL

#' @rdname lta_assoc-methods
#' @export
print.lta_assoc <- function(x, digits = 3, ...) {
  m <- x$metrics
  rm <- identical(x$model, "rmlca")
  cat("\n=========================================================\n")
  cat(if (rm) "  REPEATED-MEASURES LCA WITH RESIDUAL ASSOCIATIONS\n"
      else "   LATENT TRANSITION ANALYSIS WITH RESIDUAL ASSOCIATIONS\n")
  cat("=========================================================\n")
  cat(sprintf("%-19s: %d\n", if (rm) "Latent classes" else "Latent statuses",
              x$n_statuses))
  cat(sprintf("Items x Occasions  : %d x %d (%s)\n", x$n_items, x$n_times,
              x$measurement))
  cat(sprintf("Item parameters    : %s\n",
              if (length(x$invariant_items) == x$n_items)
                "held equal across occasions"
              else if (!length(x$invariant_items))
                "estimated separately at each occasion"
              else sprintf("%d of %d held equal across occasions",
                           length(x$invariant_items), x$n_items)))
  if (!rm)
    cat(sprintf("Transitions        : %s\n",
                if (x$tau_homogeneous) "one table, shared by every pair of occasions"
                else sprintf("%d tables, one per pair of occasions", x$n_times - 1L)))
  cat(sprintf("Observations       : %s", format(m$n)))
  if (x$missing_data$n_incomplete > 0)
    cat(sprintf(" (%s with missing items, carried by FIML)",
                format(x$missing_data$n_incomplete)))
  cat("\n")
  cat(sprintf("Converged          : %s\n", x$converged))
  cat("---------------------------------------------------------\n")
  cat(sprintf("  Log-likelihood : %.4f\n", m$ll))
  cat(sprintf("  Parameters     : %d\n", m$n_params))
  cat(sprintf("  AIC / BIC      : %.2f / %.2f\n", m$aic, m$bic))
  cat(sprintf("  Entropy        : %.4f%s\n", m$entropy,
              if (rm) "" else " (status paths)"))
  cat(sprintf("  Best LL found  : %d of %d finished starts\n",
              m$n_replicated, m$n_finished))
  cat("---------------------------------------------------------\n")
  if (rm) {
    cat("Latent class sizes:\n")
    print(round(x$initial, 4))
  } else {
    cat("Latent status prevalences by occasion:\n")
    print(round(x$prevalences, 4))
  }
  .lta_ca_print_assoc(x$associations, digits)
  cat("=========================================================\n")
  cat(if (rm) "Type summary(model) for item probabilities.\n"
      else "Type summary(model) for transitions and item probabilities.\n")
  invisible(x)
}

.lta_ca_print_assoc <- function(a, digits = 3,
                               across = "equal across latent groups") {
  lab <- ifelse(is.na(a$cell), a$pair, paste0(a$pair, " [", a$cell, "]"))
  cat(sprintf("\nResidual associations (log odds ratio, %s):\n", across))
  w <- max(nchar(lab))
  for (i in seq_len(nrow(a)))
    cat(sprintf("  %-*s %8.*f  (s.e. %s, OR %.2f)\n", w, lab[i], digits,
                a$estimate[i],
                if (is.na(a$se[i])) "NA" else formatC(a$se[i], digits, format = "f"),
                a$odds_ratio[i]))
  invisible()
}

#' @rdname lta_assoc-methods
#' @export
summary.lta_assoc <- function(object, digits = 3, ...) {
  print(object, digits = digits)
  if (!identical(object$model, "rmlca")) {
    cat("\nInitial status probabilities:\n")
    print(round(object$initial, digits))
  }
  for (nm in names(object$transitions)) {
    cat(sprintf("\nTransitions %s (rows: from, columns: to):\n", nm))
    print(round(object$transitions[[nm]], digits))
  }
  if (identical(object$model, "rmlca"))
    cat("\nItem response probabilities given the class:\n")
  else
    cat("\nItem response probabilities given the status at that occasion\n",
        "(averaged over the status paths through it):\n", sep = "")
  for (t in names(object$item_probs)) {
    cat(sprintf("\n  %s\n", t))
    ip <- object$item_probs[[t]]
    if (object$scale == "binary") {
      tab <- vapply(ip, function(p) p[, 2L], numeric(object$n_statuses))
      tab <- matrix(tab, object$n_statuses,
                    dimnames = list(rownames(ip[[1L]]), names(ip)))
      cat("  P(item = 1):\n")
      print(round(tab, digits))
    } else for (j in names(ip)) {
      cat(sprintf("  %s:\n", j)); print(round(ip[[j]], digits))
    }
  }
  invisible(object)
}

#' @rdname lta_assoc-methods
#' @export
logLik.lta_assoc <- function(object, ...) {
  structure(object$log_likelihood, df = object$n_params,
            nobs = object$metrics$n, class = "logLik")
}

#' @rdname lta_assoc-methods
#' @export
vcov.lta_assoc <- function(object, ...) {
  if (is.null(object$vcov))
    stop("This fit has no standard errors (`standard_errors = FALSE`, or the ",
         "information matrix was not invertible).", call. = FALSE)
  object$vcov
}

#' @rdname lta_assoc-methods
#' @export
coef.lta_assoc <- function(object, ...) object$coefficients

#' @rdname lta_assoc-methods
#' @export
predict.lta_assoc <- function(object, newdata = NULL,
                              type = c("posterior", "status"), ...) {
  type <- match.arg(type)
  if (!is.null(newdata))
    stop("predict() on new data is not available yet for a model with ",
         "residual associations; it returns the fitted cases' statuses.",
         call. = FALSE)
  if (type == "posterior") return(object$posterior)
  out <- vapply(object$posterior, max.col, integer(nrow(object$posterior[[1L]])),
                ties.method = "first")
  matrix(out, ncol = length(object$posterior),
         dimnames = list(NULL, names(object$posterior)))
}
