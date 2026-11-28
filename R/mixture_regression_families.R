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
#   ordinal_adjacent  eta_l = log P(l+1) / P(1) = a_1 + ... + a_l + l x'b:
#                     the adjacent-category logit, log P(j+1) / P(j) =
#                     a_j + x'b, one slope per term, L steps.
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
# the cumulative logit's tau_l - x'b, l for the adjacent-category form),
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
    s$bnames <- paste0(rep(colnames(Xb), L), " [", rep(lab[-1L], each = pb), "]")
    s$gnames <- paste0(rep(colnames(Xs), L), " [", rep(lab[-1L], each = ps), "]")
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
  s$slope <- if (adj) as.numeric(seq_len(L)) else rep(-1, L)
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
# with its gradient G (N x L) and Hessian H (N x L x L) in the linear
# predictors. `need` = 0 for the log-probability only, 1 adds G, 2 adds H.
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
    ll <- -(mx + log(den))
    hi <- y > 1L
    ll[hi] <- ll[hi] + E[cbind(ii[hi], y[hi] - 1L)]
    if (need < 1L) return(list(ll = ll))
    G <- -P
    G[cbind(ii[hi], y[hi] - 1L)] <- G[cbind(ii[hi], y[hi] - 1L)] + 1
    if (need < 2L) return(list(ll = ll, G = G))
    H <- array(0, c(N, L, L))
    for (l in seq_len(L)) for (m in seq_len(L))
      H[, l, m] <- P[, l] * P[, m] - (if (l == m) P[, l] else 0)
    return(list(ll = ll, G = G, H = H))
  }
  # cumulative logit: p = F(eta_y) - F(eta_{y-1}), F(eta_0) = 0, F(eta_J) = 1
  lg <- .mr_logistic2(E); Fm <- lg$F; Sm <- lg$S
  Fx <- cbind(0, Fm, 1); Sx <- cbind(1, Sm, 0)
  up <- Fx[cbind(ii, y + 1L)]; lo <- Fx[cbind(ii, y)]
  # the difference of the upper tails where both are near 1, for precision
  p <- ifelse(lo > 0.5, Sx[cbind(ii, y)] - Sx[cbind(ii, y + 1L)], up - lo)
  p <- pmax(p, 1e-300)
  ll <- log(p)
  if (need < 1L) return(list(ll = ll))
  fx <- cbind(0, Fm * Sm, 0)
  fu <- fx[cbind(ii, y + 1L)]; fl <- fx[cbind(ii, y)]
  G <- matrix(0, N, L)
  a <- y <= L; b <- y >= 2L
  G[cbind(ii[a], y[a])] <- fu[a] / p[a]
  G[cbind(ii[b], y[b] - 1L)] <- -fl[b] / p[b]
  if (need < 2L) return(list(ll = ll, G = G))
  dx <- cbind(0, Fm * Sm * (Sm - Fm), 0)
  du <- dx[cbind(ii, y + 1L)]; dl <- dx[cbind(ii, y)]
  H <- array(0, c(N, L, L))
  H[cbind(ii[a], y[a], y[a])] <- (du[a] * p[a] - fu[a]^2) / p[a]^2
  H[cbind(ii[b], y[b] - 1L, y[b] - 1L)] <- (-dl[b] * p[b] - fl[b]^2) / p[b]^2
  ab <- a & b
  cr <- fu[ab] * fl[ab] / p[ab]^2
  H[cbind(ii[ab], y[ab], y[ab] - 1L)] <- cr
  H[cbind(ii[ab], y[ab] - 1L, y[ab])] <- cr
  list(ll = ll, G = G, H = H)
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
# category. For the cumulative logit each category's two thresholds are
# visited once, the logistic pieces computed once for all of them.
.mr_cat_prior_eval <- function(fam, E, m, need = 2L) {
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
    H <- array(0, c(N, L, L))
    for (l in seq_len(L)) for (k in seq_len(L))
      H[, l, k] <- P[, l] * P[, k] - (if (l == k) P[, l] else 0)
    return(list(ll = ll, G = G, H = H))
  }
  lg <- .mr_logistic2(E); Fm <- lg$F; Sm <- lg$S
  f <- Fm * Sm
  d <- f * (Sm - Fm)
  ll <- numeric(N)
  G <- if (need >= 1L) matrix(0, N, L)
  H <- if (need >= 2L) array(0, c(N, L, L))
  for (j in seq_len(L + 1L)) {
    if (m[j] <= 0) next
    p <- if (j == 1L) Fm[, 1L] else if (j == L + 1L) Sm[, L] else
      pmax(ifelse(Fm[, j - 1L] > 0.5, Sm[, j - 1L] - Sm[, j],
                  Fm[, j] - Fm[, j - 1L]), 1e-300)
    ll <- ll + m[j] * log(p)
    if (need < 1L) next
    if (j <= L) G[, j] <- G[, j] + m[j] * f[, j] / p
    if (j >= 2L) G[, j - 1L] <- G[, j - 1L] - m[j] * f[, j - 1L] / p
    if (need < 2L) next
    if (j <= L) H[, j, j] <- H[, j, j] + m[j] * (d[, j] * p - f[, j]^2) / p^2
    if (j >= 2L)
      H[, j - 1L, j - 1L] <- H[, j - 1L, j - 1L] +
        m[j] * (-d[, j - 1L] * p - f[, j - 1L]^2) / p^2
    if (j >= 2L && j <= L) {
      cr <- m[j] * f[, j] * f[, j - 1L] / p^2
      H[, j, j - 1L] <- H[, j, j - 1L] + cr
      H[, j - 1L, j] <- H[, j - 1L, j] + cr
    }
  }
  list(ll = ll, G = G, H = H)
}

# Row log-densities of a categorical outcome, N_obs x K.
.mr_cat_logdens <- function(s, par, K)
  vapply(seq_len(K), function(k)
    .mr_cat_eval(s$family, .mr_cat_E(s, par, k), s$yi, 0L)$ll,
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
.mr_fit_cat <- function(mm, s, par, Rr) {
  K  <- mm$n_components
  R  <- Rr[s$obs, , drop = FALSE]
  nb <- length(s$bnames); ng <- length(s$gnames)
  np <- nb + ng
  cp <- .mr_prior_weight(mm, s)
  fam <- s$family
  theta <- c(as.vector(t(par$beta)), par$gamma)
  ib <- function(k) (k - 1L) * nb + seq_len(nb)
  is <- K * nb + seq_len(ng)
  put <- function(th) {
    par$beta[] <- matrix(th[seq_len(K * nb)], K, nb, byrow = TRUE)
    if (ng) par$gamma[] <- th[is]
    par
  }
  obj <- function(th) {
    pp <- put(th); v <- 0
    for (k in seq_len(K)) {
      E <- .mr_cat_E(s, pp, k)
      v <- v + sum(R[, k] * .mr_cat_eval(fam, E, s$yi, 0L)$ll)
      if (cp > 0) v <- v + cp * sum(.mr_cat_prior_eval(fam, E, s$m, 0L)$ll)
    }
    v
  }
  p <- length(theta)
  for (it in seq_len(getOption("mixtureEM.mr_newton", 1L))) {
    pp <- put(theta)
    g <- numeric(p); H <- matrix(0, p, p); f0 <- 0
    for (k in seq_len(K)) {
      E <- .mr_cat_E(s, pp, k)
      e <- .mr_cat_eval(fam, E, s$yi, 2L)
      f0 <- f0 + sum(R[, k] * e$ll)
      Gw <- R[, k] * e$G; Hw <- R[, k] * e$H
      if (cp > 0) {
        e0 <- .mr_cat_prior_eval(fam, E, s$m, 2L)
        f0 <- f0 + cp * sum(e0$ll)
        Gw <- Gw + cp * e0$G; Hw <- Hw + cp * e0$H
      }
      gh <- .mr_cat_gh(s, Gw, Hw, np)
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
      f1 <- obj(cand)
      if (is.finite(f1) && f1 >= f0 - 1e-12) break
      step <- step / 2
      if (step < 1e-8) { cand <- theta; break }
    }
    theta <- cand
    if (max(abs(step * d)) < 1e-9) break
  }
  put(theta)
}

# Row scores of a categorical outcome for class k's phi = (theta_k, gamma),
# N_obs x (nb + ng), as .qn_mixreg_scores() aggregates them.
.mr_cat_row_scores <- function(s, par, k) {
  G <- .mr_cat_eval(s$family, .mr_cat_E(s, par, k), s$yi, 1L)$G
  out <- matrix(0, nrow(G), length(par$beta[k, ]) + length(par$gamma))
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

# d log f / d log alpha for each row.
.mr_nb_dlogalpha <- function(y, mu, alpha) {
  a <- pmax(alpha, 1e-12)
  r <- 1 / a
  da <- r^2 * (digamma(r) - digamma(y + r) + log1p(a * mu)) +
    (y - mu) / (a * (1 + a * mu))
  a * da
}
