# Mixture regression on long data: the categorical outcomes (nominal,
# cumulative and adjacent-category ordinal) and the negative binomial count.
# The emission itself is R/mixture_regression.R.
#
# A categorical outcome with J categories has L = J - 1 linear predictors per
# row, each linear in the class's coefficients theta_k and the shared ones
# gamma: eta_l = Ab_l theta_k + As_l gamma, with the design maps Ab_l, As_l
# built once from the row's predictors. The three families differ only in
# the maps and in how a row's log-probability depends on the L predictors:
#
#   nominal           eta_l = log P(category l+1) / P(category 1), every term
#                     with its own coefficient for each category.
#   ordinal           eta_l = tau_l - x'b, P(y <= l) = plogis(eta_l): the
#                     cumulative (proportional-odds) logit, one slope per
#                     term, L thresholds.
#   ordinal_adjacent  eta_l = log P(l+1) / P(1) = a_1 + ... + a_l +
#                     (s_{l+1} - s_1) x'b: the adjacent-category logit,
#                     log P(j+1) / P(j) = a_j + (s_{j+1} - s_j) x'b, one slope
#                     per term, L steps, s the category scores (the codes by
#                     default, 1..J by position; `cat_scores`).
#
# The ordinal families' intercept becomes the L thresholds (or steps): class
# specific when the intercept is in `by_class`, shared when it is in `shared`.
# One Newton routine (.mr_fit_cat()) fits all three; the log-likelihood is
# concave in the linear predictors for each, so its Hessian is the step.

.mr_cat_families <- c("nominal", "ordinal", "ordinal_adjacent")

# Category coding and the design, on the observed rows. Called once from
# mixreg_model(); adds J, L, the category index `yi`, the parameter names and
# the structure the linear predictors are built from to the outcome's spec.
#
# Each class's parameters are phi = (theta_k, gamma). Z holds the row terms
# with a coefficient: for a nominal outcome every by_class then shared
# column, once per category (`zix[[l]]`: where category l + 1's coefficients
# sit in phi); for an ordinal one the non-intercept columns, whose slopes are
# common to the L predictors and enter predictor l times `slope[l]` (-1 for
# the cumulative logit's tau_l - x'b, s_{l+1} - s_1 for the adjacent-category
# form),
# while the L cuts (`cix` in phi) enter through Cmat (identity for
# thresholds, lower-triangular ones for steps). Nothing N x L x p is stored.
.mr_cat_layout <- function(s) {
  ob <- s$obs
  lev <- s$levels
  J <- length(lev); L <- J - 1L
  Xb <- s$Xb[ob, , drop = FALSE]; Xs <- s$Xs[ob, , drop = FALSE]
  s$J <- J; s$L <- L
  s$yi <- match(s$y[ob], lev)
  lab <- s$labels %||% as.character(lev)
  if (s$family == "nominal") {
    pb <- ncol(Xb); ps <- ncol(Xs)
    # paste0() of a zero-length vector still returns one string, so an outcome
    # without shared terms would gain a phantom name (and a parameter count).
    nm <- function(cn, p) if (!p) character(0) else
      paste0(rep(cn, L), " [", rep(lab[-1L], each = p), "]")
    s$bnames <- nm(colnames(Xb), pb)
    s$gnames <- nm(colnames(Xs), ps)
    s$Z <- cbind(Xb, Xs)
    nb <- pb * L
    s$zix <- lapply(seq_len(L), function(l)
      c((l - 1L) * pb + seq_len(pb), nb + (l - 1L) * ps + seq_len(ps)))
    return(s)
  }
  adj <- s$family == "ordinal_adjacent"
  ib <- colnames(Xb) == "(Intercept)"; is <- colnames(Xs) == "(Intercept)"
  Xb1 <- Xb[, !ib, drop = FALSE]; Xs1 <- Xs[, !is, drop = FALSE]
  cut_names <- if (adj) sprintf("step %d", seq_len(L)) else sprintf("threshold %d", seq_len(L))
  s$bnames <- c(if (any(ib)) cut_names, colnames(Xb1))
  s$gnames <- c(if (any(is)) cut_names, colnames(Xs1))
  s$cut_in <- if (any(ib)) "b" else "g"
  nb <- length(s$bnames)
  cb <- if (any(ib)) L else 0L; cg <- if (any(is)) L else 0L
  s$cix <- if (any(ib)) seq_len(L) else nb + seq_len(L)
  s$zix <- c(cb + seq_len(ncol(Xb1)), nb + cg + seq_len(ncol(Xs1)))
  s$Z <- cbind(Xb1, Xs1)
  s$Cmat <- if (adj) 1 * lower.tri(diag(L), diag = TRUE) else diag(L)
  s$slope <- if (adj) {
    sc <- s$cat_scores %||% seq_len(J)
    as.numeric(sc[-1L] - sc[1L])
  } else rep(-1, L)
  if (!adj) s$ix <- .mr_ord_index(s$yi, L)
  s
}

# The L linear predictors of class k on the observed rows, N x L.
.mr_cat_E <- function(s, par, k) {
  phi <- c(par$beta[k, ], par$gamma)
  N <- nrow(s$Z)
  if (s$family == "nominal")
    return(s$Z %*% vapply(s$zix, function(ix) phi[ix], numeric(length(s$zix[[1L]]))))
  eta <- if (length(s$zix)) as.vector(s$Z %*% phi[s$zix]) else numeric(N)
  cut <- as.vector(s$Cmat %*% phi[s$cix])
  matrix(cut, N, s$L, byrow = TRUE) + outer(eta, s$slope)
}

# The gradient and Hessian in phi = (theta_k, gamma) from the per-row
# derivatives in the linear predictors, Gw (N x L) and Hw (N x L x L), both
# already weighted.
.mr_cat_gh <- function(s, Gw, Hw, np) {
  L <- s$L; Z <- s$Z; N <- nrow(Z)
  g <- numeric(np); H <- matrix(0, np, np)
  if (s$family == "nominal") {
    for (l in seq_len(L)) {
      g[s$zix[[l]]] <- crossprod(Z, Gw[, l])
      for (m in seq_len(l)) {
        B <- crossprod(Z, Hw[, l, m] * Z)
        H[s$zix[[l]], s$zix[[m]]] <- B
        if (m != l) H[s$zix[[m]], s$zix[[l]]] <- t(B)
      }
    }
    return(list(g = g, H = H))
  }
  C <- s$Cmat; sl <- s$slope
  ci <- s$cix; zi <- s$zix
  g[ci] <- crossprod(C, colSums(Gw))
  S <- matrix(colSums(matrix(Hw, N)), L, L)
  H[ci, ci] <- crossprod(C, S %*% C)
  if (length(zi)) {
    g[zi] <- crossprod(Z, as.vector(Gw %*% sl))
    Tm <- vapply(seq_len(L), function(l) as.vector(crossprod(Z, as.vector(matrix(Hw[, l, ], N) %*% sl))),
                 numeric(ncol(Z)))
    Tm <- matrix(Tm, ncol = L)
    Hcz <- crossprod(C, t(Tm))
    H[ci, zi] <- Hcz; H[zi, ci] <- t(Hcz)
    w2 <- as.vector(matrix(Hw, N) %*% as.vector(outer(sl, sl)))
    H[zi, zi] <- crossprod(Z, w2 * Z)
  }
  list(g = g, H = H)
}

# A row's log-probability of category y (index 1..J; a scalar is recycled),
# with its gradient G (N x L) and Hessian in the linear predictors: H
# (N x L x L) for the multinomial forms, the tridiagonal Hd and Ho for the
# cumulative logit (.mr_cat_gh_tri()). `need` = 0 for the log-probability
# only, 1 adds G, 2 adds the Hessian. The M-step and the scores take the
# cumulative logit's rows through .mr_cat_eval_k() instead.
.mr_cat_eval <- function(fam, E, y, need = 2L) {
  E <- matrix(E, ncol = if (is.matrix(E)) ncol(E) else 1L)
  N <- nrow(E); L <- ncol(E)
  y <- rep_len(as.integer(y), N)
  ii <- seq_len(N)
  if (fam != "ordinal") {
    mx <- E[, 1L]
    for (l in seq_len(L)[-1L]) mx <- pmax(mx, E[, l])
    mx <- pmax(mx, 0)
    Pe <- exp(E - mx)
    den <- exp(-mx) + rowSums(Pe)
    P <- Pe / den
    lse <- -(mx + log(den))
    ll <- lse
    hi <- y > 1L
    ll[hi] <- ll[hi] + E[cbind(ii[hi], y[hi] - 1L)]
    if (need < 1L) return(list(ll = ll, lse = lse, P = P))
    G <- -P
    G[cbind(ii[hi], y[hi] - 1L)] <- G[cbind(ii[hi], y[hi] - 1L)] + 1
    if (need < 2L) return(list(ll = ll, G = G, lse = lse, P = P))
    return(list(ll = ll, G = G, H = .mr_mn_hess(P), lse = lse, P = P))
  }
  # cumulative logit: the ordinal rows' own path (.mr_ord_eval()), from E
  ix <- .mr_ord_index(y, L)
  e <- .mr_ord_eval(E, ix, need)
  if (need >= 2L) .mr_ord_dense(e, ix) else e
}

# Where each row of a cumulative-logit outcome sits in the L thresholds,
# computed once in .mr_cat_layout(): the rows with an upper threshold (y <= L,
# `a`) and a lower one (y >= 2, `b`), the thresholds' numbers, their linear
# positions in an N x L matrix (`lu`, `ll`; `ll` is also the position of the
# (y - 1, y) entry in the N x (L - 1) band) and which of each set's rows have
# both (`ab_a`, `ab_b`, in the same row order).
.mr_ord_index <- function(y, L) {
  N <- length(y)
  a <- which(y <= L); b <- which(y >= 2L)
  ab_b <- which(y[b] <= L)
  list(N = N, L = L, a = a, b = b, ya = y[a], yb = y[b] - 1L,
       lu = a + (y[a] - 1L) * N, ll = b + (y[b] - 2L) * N,
       ab_a = which(y[a] >= 2L), ab_b = ab_b,
       # each threshold's rows among `a`, among `b`, and among those with both
       au = lapply(seq_len(L), function(l) which(y[a] == l)),
       bl = lapply(seq_len(L), function(l) which(y[b] - 1L == l)),
       abl = lapply(seq_len(L - 1L), function(l) which(y[b][ab_b] - 1L == l)))
}

# A cumulative-logit row's log-probability p = F(eta_y) - F(eta_{y-1}),
# F(eta_0) = 0, F(eta_J) = 1, with its gradient G (N x L, need 1), or at
# need 2 its gradient and Hessian in the linear predictors in the compact
# form below (.mr_ord_dense() gives G and the tridiagonal Hd, Ho).
# A row touches only its own one or two thresholds, so only those logistics
# are computed. `E` is the N x L matrix of linear predictors, or the pair
# list(eta, cut) with E[, l] = cut[l] - eta, which spares building it. `lg`,
# where given, is .mr_logistic2(E) already computed (the prior's
# pseudo-rows need every threshold's), and is read instead.
.mr_ord_eval <- function(E, ix, need = 2L, lg = NULL) {
  N <- ix$N; L <- ix$L
  a <- ix$a; b <- ix$b
  if (!is.null(lg)) {
    up <- list(F = lg$F[ix$lu], S = lg$S[ix$lu])
    lo <- list(F = lg$F[ix$ll], S = lg$S[ix$ll])
  } else {
    if (is.matrix(E)) {
      eu <- E[ix$lu]; el <- E[ix$ll]
    } else {
      eu <- E$cut[ix$ya] - E$eta[a]; el <- E$cut[ix$yb] - E$eta[b]
    }
    up <- .mr_logistic2(eu); lo <- .mr_logistic2(el)
  }
  # p = F_u on the rows with no lower threshold; on the others F_u - F_l
  # (F_u = 1 where there is no upper one), or the difference of the upper
  # tails where both are near 1, for precision
  nb <- length(b)
  Fu <- rep(1, nb); Su <- numeric(nb)
  Fu[ix$ab_b] <- up$F[ix$ab_a]; Su[ix$ab_b] <- up$S[ix$ab_a]
  pb <- Fu - lo$F
  w <- lo$F > 0.5
  pb[w] <- lo$S[w] - Su[w]
  p <- numeric(N)
  p[a] <- up$F
  p[b] <- pb
  p <- pmax(p, 1e-300)
  ll <- log(p)
  if (need < 1L) return(list(ll = ll))
  fu <- up$F * up$S; fl <- lo$F * lo$S
  pa <- p[a]; pb <- p[b]
  if (need < 2L) return(list(ll = ll, G = .mr_ord_scatter(fu / pa, -fl / pb, ix)))
  du <- fu * (up$S - up$F); dl <- fl * (lo$S - lo$F)
  list(ll = ll, gu = fu / pa, gl = -fl / pb,
       huu = (du * pa - fu^2) / pa^2, hll = (-dl * pb - fl^2) / pb^2,
       hul = fu[ix$ab_a] * fl[ix$ab_b] / pb[ix$ab_b]^2)
}

# A row's nonzero derivatives sit at its own thresholds: the gradient's at
# the upper one (`gu`, on the rows `a`) and the lower one (`gl`, on `b`), the
# Hessian's on the diagonal there (`huu`, `hll`) and between them (`hul`, on
# the rows with both). .mr_ord_eval() returns them in that compact form at
# need 2, so no N x L matrix is built in an M-step; these give the dense
# forms where a caller wants them.
.mr_ord_scatter <- function(xu, xl, ix) {
  M <- matrix(0, ix$N, ix$L)
  M[ix$lu] <- xu
  M[ix$ll] <- xl
  M
}
.mr_ord_dense <- function(e, ix) {
  Ho <- matrix(0, ix$N, ix$L - 1L)
  if (ix$L > 1L) Ho[ix$ll[ix$ab_b]] <- e$hul
  list(ll = e$ll, G = .mr_ord_scatter(e$gu, e$gl, ix),
       Hd = .mr_ord_scatter(e$huu, e$hll, ix), Ho = Ho)
}

# The gradient and Hessian in phi of the cumulative logit's data rows from
# the compact derivatives, weighted by `w` (N_obs: class k's posteriors):
# .mr_cat_gh_tri()'s sums taken over each threshold's own rows (C = I and
# every slope -1 for this family).
.mr_ord_gh <- function(s, e, w, np) {
  ix <- s$ix; L <- ix$L; Z <- s$Z
  a <- ix$a; b <- ix$b
  wa <- w[a]; wb <- w[b]
  gu <- wa * e$gu; gl <- wb * e$gl
  huu <- wa * e$huu; hll <- wb * e$hll
  hul <- wb[ix$ab_b] * e$hul
  g <- numeric(np); H <- matrix(0, np, np)
  ci <- s$cix; zi <- s$zix
  sum_by <- function(x, sets) vapply(sets, function(i) sum(x[i]), numeric(1))
  g[ci] <- sum_by(gu, ix$au) + sum_by(gl, ix$bl)
  S <- diag(sum_by(huu, ix$au) + sum_by(hll, ix$bl), L)
  if (L > 1L) {
    o <- sum_by(hul, ix$abl)
    S[cbind(seq_len(L - 1L), 2:L)] <- o
    S[cbind(2:L, seq_len(L - 1L))] <- o
  }
  H[ci, ci] <- S
  if (length(zi)) {
    r <- numeric(ix$N); r[a] <- gu; r[b] <- r[b] + gl
    g[zi] <- -crossprod(Z, r)
    # each row's Hessian row sums at its thresholds, signed by the slopes
    ru <- huu; rl <- hll
    ru[ix$ab_a] <- ru[ix$ab_a] + hul
    rl[ix$ab_b] <- rl[ix$ab_b] + hul
    Rs <- .mr_ord_scatter(-ru, -rl, ix)
    w2 <- numeric(ix$N); w2[a] <- huu; w2[b] <- w2[b] + hll
    ab <- b[ix$ab_b]
    w2[ab] <- w2[ab] + 2 * hul
    Hcz <- crossprod(Rs, Z)
    H[ci, zi] <- Hcz; H[zi, ci] <- t(Hcz)
    H[zi, zi] <- crossprod(Z, w2 * Z)
  }
  list(g = g, H = H)
}

# Class k's evaluation of a categorical outcome on its observed rows: the
# ordinal path (.mr_ord_eval()) where it applies, with `E` (the linear
# predictors, if already built) else from the pair (eta, cut).
.mr_cat_eval_k <- function(s, par, k, need, E = NULL, lg = NULL) {
  if (s$family != "ordinal")
    return(.mr_cat_eval(s$family, E %||% .mr_cat_E(s, par, k), s$yi, need))
  .mr_ord_eval(E %||% .mr_ord_parts(s, par, k), s$ix, need, lg)
}

# The cumulative logit's linear predictors as the pair list(eta, cut),
# E[, l] = cut[l] - eta (.mr_cat_E()'s matrix without building it).
.mr_ord_parts <- function(s, par, k) {
  phi <- c(par$beta[k, ], par$gamma)
  list(eta = if (length(s$zix)) as.vector(s$Z %*% phi[s$zix]) else numeric(nrow(s$Z)),
       cut = phi[s$cix])
}

# The cumulative logit's Hessian in the L linear predictors is tridiagonal:
# a row's log-probability depends on two adjacent thresholds, and the prior's
# pseudo-rows on each adjacent pair. It is kept as the diagonal Hd (N x L)
# and the band beside it Ho (N x (L - 1), Ho[, l] at (l, l + 1)), never as
# the N x L x L array the multinomial forms need.
#
# Gradient and Hessian in phi from that form (the tridiagonal branch of
# .mr_cat_gh(); the cumulative logit's slopes are all -1).
.mr_cat_gh_tri <- function(s, Gw, Hd, Ho, np) {
  L <- s$L; Z <- s$Z
  g <- numeric(np); H <- matrix(0, np, np)
  C <- s$Cmat
  ci <- s$cix; zi <- s$zix
  S <- diag(colSums(Hd), L)
  if (L > 1L) {
    o <- colSums(Ho)
    S[cbind(seq_len(L - 1L), 2:L)] <- o
    S[cbind(2:L, seq_len(L - 1L))] <- o
  }
  g[ci] <- crossprod(C, colSums(Gw))
  H[ci, ci] <- crossprod(C, S %*% C)
  if (length(zi)) {
    # row l of each row's Hessian times the slope signs, all -1 for the
    # cumulative logit, so the products are sums
    g[zi] <- -crossprod(Z, rowSums(Gw))
    Rs <- -Hd
    w2 <- rowSums(Hd)
    if (L > 1L) {
      Rs[, -L] <- Rs[, -L] - Ho
      Rs[, -1L] <- Rs[, -1L] - Ho
      w2 <- w2 + 2 * rowSums(Ho)
    }
    Hcz <- crossprod(C, crossprod(Rs, Z))
    H[ci, zi] <- Hcz; H[zi, ci] <- t(Hcz)
    H[zi, zi] <- crossprod(Z, w2 * Z)
  }
  list(g = g, H = H)
}

# A multinomial logit's Hessian in its L linear predictors, P P' - diag(P)
# on every row, N x L x L, each off-diagonal pair computed once.
.mr_mn_hess <- function(P) {
  N <- nrow(P); L <- ncol(P)
  H <- array(0, c(N, L, L))
  for (l in seq_len(L)) {
    H[, l, l] <- P[, l] * P[, l] - P[, l]
    for (k in seq_len(l - 1L)) {
      v <- P[, l] * P[, k]
      H[, l, k] <- v; H[, k, l] <- v
    }
  }
  H
}

# The logistic F(E) and its upper tail 1 - F(E), both to full precision, from
# one exponential (stats::plogis() twice was half of a cumulative fit's time).
.mr_logistic2 <- function(E) {
  ex <- exp(-pmin(pmax(E, -700), 700))
  Fm <- 1 / (1 + ex)
  list(F = Fm, S = ex * Fm)
}

# The prior's pseudo-rows: sum_j m_j log P(j) on every observed row, with its
# gradient and Hessian (the categorical analogue of the binomial outcome's
# alpha / K pseudo-cases at the pooled rate, .mr_prior_weight()).
#
# For the multinomial forms (nominal, adjacent) this is closed form: the
# log-probability's gradient is m - P and its Hessian does not depend on the
# category. For the cumulative logit every category's probability is taken
# from one logistic pass over the L thresholds, and the Hessian is
# tridiagonal.
.mr_cat_prior_eval <- function(fam, E, m, need = 2L, lg = NULL) {
  E <- matrix(E, ncol = if (is.matrix(E)) ncol(E) else 1L)
  N <- nrow(E); L <- ncol(E)
  if (fam != "ordinal") {
    mx <- E[, 1L]
    for (l in seq_len(L)[-1L]) mx <- pmax(mx, E[, l])
    mx <- pmax(mx, 0)
    Pe <- exp(E - mx)
    den <- exp(-mx) + rowSums(Pe)
    ll <- as.vector(E %*% m[-1L]) - (mx + log(den))
    if (need < 1L) return(list(ll = ll))
    P <- Pe / den
    G <- rep(m[-1L], each = N) - P
    if (need < 2L) return(list(ll = ll, G = G))
    return(list(ll = ll, G = G, H = .mr_mn_hess(P)))
  }
  # Every category's probability at once: P_1 = F_1, P_J = 1 - F_L, and
  # between them F_j - F_{j-1}, or the difference of the upper tails where
  # both are near 1, for precision. The Hessian is tridiagonal
  # (.mr_cat_gh_tri()).
  lg <- lg %||% .mr_logistic2(E); Fm <- lg$F; Sm <- lg$S
  J <- L + 1L
  P <- matrix(0, N, J)
  P[, 1L] <- Fm[, 1L]; P[, J] <- Sm[, L]
  if (L > 1L) {
    lo <- Fm[, -L, drop = FALSE]
    Pm <- Fm[, -1L, drop = FALSE] - lo
    w <- lo > 0.5
    Pm[w] <- (Sm[, -L, drop = FALSE] - Sm[, -1L, drop = FALSE])[w]
    P[, 2:L] <- pmax(Pm, 1e-300)
  }
  pos <- which(m > 0)
  ll <- as.vector(log(P[, pos, drop = FALSE]) %*% m[pos])
  if (need < 1L) return(list(ll = ll))
  mz <- ifelse(m > 0, m, 0)
  q <- P; q[] <- 0
  q[, pos] <- rep(mz[pos], each = N) / P[, pos, drop = FALSE]
  f <- Fm * Sm
  G <- f * (q[, -J, drop = FALSE] - q[, -1L, drop = FALSE])
  if (need < 2L) return(list(ll = ll, G = G))
  r <- q / P
  d <- f * (Sm - Fm)
  Hd <- d * (q[, -J, drop = FALSE] - q[, -1L, drop = FALSE]) -
    f^2 * (r[, -J, drop = FALSE] + r[, -1L, drop = FALSE])
  Ho <- if (L > 1L)
    f[, -1L, drop = FALSE] * f[, -L, drop = FALSE] * r[, 2:L, drop = FALSE]
  else matrix(0, N, 0L)
  list(ll = ll, G = G, Hd = Hd, Ho = Ho)
}

# Row log-densities of a categorical outcome, N_obs x K.
.mr_cat_logdens <- function(s, par, K)
  vapply(seq_len(K), function(k)
    .mr_cat_eval_k(s, par, k, 0L)$ll,
    numeric(length(s$yi)))

# Starting values from the pooled category shares: each class at the pooled
# distribution, slopes 0.
.mr_cat_start <- function(s, K) {
  m <- pmax(s$m, 1e-4); m <- m / sum(m)
  L <- s$L
  cut <- switch(s$family,
    ordinal = stats::qlogis(pmin(cumsum(m)[seq_len(L)], 1 - 1e-4)),
    ordinal_adjacent = log(m[-1L] / m[-length(m)]),
    nominal = log(m[-1L] / m[1L]))
  beta <- matrix(0, K, length(s$bnames), dimnames = list(NULL, s$bnames))
  gamma <- stats::setNames(numeric(length(s$gnames)), s$gnames)
  if (s$family == "nominal") {
    j <- which(startsWith(s$bnames, "(Intercept) ["))
    if (length(j)) beta[, j] <- rep(cut, each = K) else {
      j <- which(startsWith(s$gnames, "(Intercept) ["))
      gamma[j] <- cut
    }
  } else if (identical(s$cut_in, "b")) {
    beta[, seq_len(L)] <- rep(cut, each = K)
  } else gamma[seq_len(L)] <- cut
  list(beta = beta, gamma = gamma)
}

# One categorical outcome's M-step: one Newton step on the class-weighted
# likelihood, class-specific and shared coefficients jointly, with step
# halving -- a generalised EM step: the halving guarantees the objective
# rises, and the M-step only has to climb, not to reach the top. On A41 sets
# S9 and S10 the same maximum at half the time of iterating to convergence.
.mr_fit_cat <- function(mm, s, par, Rr, o) {
  K  <- mm$n_components
  R  <- Rr[s$obs, , drop = FALSE]
  nb <- length(s$bnames); ng <- length(s$gnames)
  np <- nb + ng
  cp <- .mr_prior_weight(mm, s)      # one weight per observed row, or 0
  on <- any(cp > 0)
  fam <- s$family
  theta <- c(as.vector(t(par$beta)), par$gamma)
  ib <- function(k) (k - 1L) * nb + seq_len(nb)
  is <- K * nb + seq_len(ng)
  put <- function(th) {
    par$beta[] <- matrix(th[seq_len(K * nb)], K, nb, byrow = TRUE)
    if (ng) par$gamma[] <- th[is]
    par
  }
  # Every class's evaluation at a point, at need 2 (log-densities, gradients
  # and Hessians in the linear predictors, none of which depend on the
  # posteriors), data and prior pseudo-rows apart.
  eval_at <- function(th) {
    pp <- put(th)
    lapply(seq_len(K), function(k) {
      E <- if (on || fam != "ordinal") .mr_cat_E(s, pp, k)
      lg <- if (on && fam == "ordinal") .mr_logistic2(E)
      d <- .mr_cat_eval_k(s, pp, k, 2L, E, lg)
      list(d = d, p = if (on) {
        if (fam == "ordinal") .mr_cat_prior_eval(fam, E, s$m, 2L, lg)
        # the multinomial forms' prior rows share the data rows' P and
        # Hessian (.mr_cat_prior_eval(): its Hessian does not depend on the
        # category), so only their log-probability and gradient are new
        else list(ll = as.vector(E %*% s$m[-1L]) + d$lse,
                  G = rep(s$m[-1L], each = nrow(E)) - d$P, H_shared = TRUE)
      })
    })
  }
  value <- function(ev) {
    v <- 0
    for (k in seq_len(K)) {
      v <- v + sum(R[, k] * ev[[k]]$d$ll)
      if (on) v <- v + sum(cp * ev[[k]]$p$ll)
    }
    v
  }
  tri <- fam == "ordinal"
  p <- length(theta)
  # The line search's accepted candidate is the next M-step's starting point,
  # and its evaluation is the next E-step's and the stopping rule's: kept for
  # them (.mr_cache_put()), so an EM iteration costs one evaluation.
  ev <- .mr_cache_get(mm, o, put(theta), s, cp)$ev %||% eval_at(theta)
  for (it in seq_len(getOption("mixtureEM.mr_newton", 1L))) {
    g <- numeric(p); H <- matrix(0, p, p)
    f0 <- value(ev)
    for (k in seq_len(K)) {
      e <- ev[[k]]$d
      if (tri) {
        gh <- .mr_ord_gh(s, e, R[, k], np)
        if (on) {
          e0 <- ev[[k]]$p
          g0 <-.mr_cat_gh_tri(s, cp * e0$G, cp * e0$Hd, cp * e0$Ho, np)
          gh$g <- gh$g + g0$g; gh$H <- gh$H + g0$H
        }
      } else {
        Gw <- R[, k] * e$G
        if (on) {
          e0 <- ev[[k]]$p
          Gw <-Gw + cp * e0$G
          Hw <- if (isTRUE(e0$H_shared)) (R[, k] + cp) * e$H else R[, k] * e$H + cp * e0$H
        } else Hw <- R[, k] * e$H
        gh <- .mr_cat_gh(s, Gw, Hw, np)
      }
      jk <- c(ib(k), is)
      g[jk] <- g[jk] + gh$g
      H[jk, jk] <- H[jk, jk] + gh$H
    }
    I <- -H
    d <- tryCatch(solve(I + diag(1e-10 * max(1, max(abs(diag(I)))), p), g),
                  error = function(e) NULL)
    if (is.null(d) || any(!is.finite(d))) break
    step <- 1
    repeat {
      cand <- theta + step * d
      ev1 <- eval_at(cand)
      f1 <- value(ev1)
      if (is.finite(f1) && f1 >= f0 - 1e-12) break
      step <- step / 2
      if (step < 1e-8) { cand <- theta; ev1 <- ev; break }
    }
    theta <- cand; ev <- ev1
    if (max(abs(step * d)) < 1e-9) break
  }
  out <- put(theta)
  .mr_cache_put(o, out, s, cp, ev)
  out
}

# The last categorical evaluation of each outcome, kept in this R process
# (not in the model state, so that no start carries it back from a worker):
# the parameters, data and prior weight it was taken at, the evaluation, its
# row log-densities (N_obs x K) and its log-prior. .mr_cache_get() returns it
# only when all of those are the ones asked about -- a permuted, unpacked or
# extrapolated state, or one holding other data, is evaluated afresh.
.mr_cache <- new.env(parent = emptyenv())

.mr_cache_put <- function(o, par, s, cp, ev) {
  K <- length(ev)
  ll <- vapply(ev, function(e) e$d$ll, numeric(length(s$yi)))
  lp <- 0
  if (any(cp > 0)) for (k in seq_len(K)) lp <- lp + sum(cp * ev[[k]]$p$ll)
  assign(o, list(beta = par$beta, gamma = par$gamma, cp = cp, yi = s$yi, Z = s$Z,
                 ev = ev, ll = matrix(ll, ncol = K), lp = lp), envir = .mr_cache)
}

.mr_cache_get <- function(mm, o, par = mm$parameters$out[[o]], s = mm$spec$out[[o]],
                          cp = .mr_prior_weight(mm, s)) {
  ch <- get0(o, envir = .mr_cache, inherits = FALSE)
  if (is.null(ch) || !identical(ch$beta, par$beta) || !identical(ch$gamma, par$gamma) ||
      !identical(ch$cp, cp) || !identical(ch$yi, s$yi) || !identical(ch$Z, s$Z))
    return(NULL)
  ch
}

# Row scores of a categorical outcome for class k's phi = (theta_k, gamma),
# N_obs x (nb + ng), as .qn_mixreg_scores() aggregates them.
.mr_cat_row_scores <- function(s, par, k)
  .mr_cat_scores_G(s, .mr_cat_eval_k(s, par, k, 1L)$G,
                   length(par$beta[k, ]) + length(par$gamma))

# The same from the gradient in the linear predictors G (N_obs x L).
.mr_cat_scores_G <- function(s, G, np) {
  out <- matrix(0, nrow(G), np)
  if (s$family == "nominal") {
    for (l in seq_len(s$L)) out[, s$zix[[l]]] <- G[, l] * s$Z
    return(out)
  }
  out[, s$cix] <- G %*% s$Cmat
  if (length(s$zix)) out[, s$zix] <- as.vector(G %*% s$slope) * s$Z
  out
}

# ------------------------------------------------------------------------------
# Negative binomial (NB2): Var(y) = mu + alpha mu^2, log link, the dispersion
# alpha by class (default) or shared. alpha = 0 is the Poisson.
# ------------------------------------------------------------------------------

# The dispersion's M-step at fixed rates: the same one-dimensional search as
# .nb_alpha_fit() (R/glm_mstep.R) on the same interval, over the part of the
# weighted log-density that moves with alpha, written so that it is cheap
# and stable. With r = 1 / alpha and integer counts,
#
#   log f(y) = sum_{j < y} log1p(j / r) - (r + y) log1p(mu / r) + y log mu
#              - lgamma(y + 1),
#
# so the first term depends on the count alone (one cumulative sum per
# evaluation, pooled over the rows with that count) and the second costs one
# log1p per row. stats::dnbinom() on every row, thirty times an M-step, was
# most of a negative binomial mixture regression's time (A41 set S11).
# Continuous mixture-regression rows have as many means as rows, so the
# pooling .nb_alpha_fit() relies on does not apply. Counts that are not
# integers, or too large for the cumulative sum, take .nb_alpha_fit().
.mr_nb_alpha_fit <- function(y, mu, w) {
  ok <- is.finite(y) & w > 0
  if (!any(ok)) return(1e-8)
  y <- y[ok]; mu <- mu[ok]; w <- w[ok]
  my <- max(y)
  if (any(y != round(y)) || my > 1e5) return(.nb_alpha_fit(y, mu, w))
  Wy <- as.vector(rowsum(w, y, reorder = TRUE))
  yu <- sort(unique(y))
  wy <- w * y
  j <- seq_len(my) - 1
  f <- function(la) {
    r <- exp(-la)
    cy <- c(0, cumsum(log1p(j / r)))[yu + 1]
    sum(Wy * cy) - sum((w * r + wy) * log1p(mu / r))
  }
  exp(stats::optimize(f, c(log(1e-8), log(1e4)), maximum = TRUE,
                      tol = 1e-10)$maximum)
}

# d log f / d log alpha for each row.
.mr_nb_dlogalpha <- function(y, mu, alpha) {
  a <- pmax(alpha, 1e-12)
  r <- 1 / a
  da <- r^2 * (digamma(r) - digamma(y + r) + log1p(a * mu)) +
    (y - mu) / (a * (1 + a * mu))
  a * da
}
