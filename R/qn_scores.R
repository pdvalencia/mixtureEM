# ==============================================================================
# Per-case scores for the fit_mixture() finish
# ==============================================================================
#
# The finish (R/qn_finish.R) needs, at every iteration, each case's score: the
# derivative of its log-likelihood in every coordinate of the packed vector
# (R/qn_pack.R). Central differences give it at 2p passes over the data per
# iteration, which is what made the finish cost more than the EM it follows on
# a large model: five classes, twelve items and four groups is p = 256, and
# `group_effects = "both"` on it went from nine minutes to over half an hour
# (RECORDS.md, Part 56).
#
# One E-step gives it instead. A case's log-likelihood is
# l_i = log sum_k pi_ik f_k(x_i), and by Fisher's identity its derivative in
# any parameter is sum_k r_ik d/dtheta [log pi_ik + log f_k(x_i)], r_ik the
# posterior. Every family here is an exponential family in the coordinates it
# is packed on, so d/dtheta log f_k is "observed minus expected" times the
# design: x - p for a binary item's logit, 1[x = c] - p_c for a category's
# log-ratio, x - lambda for a log rate, (x - mu) / sigma^2 for a mean and
# (x - mu)^2 / sigma^2 - 1 for a log standard deviation, r_ik - pi_k for a
# class-size logit, and the same forms through a design matrix for the
# class-membership and outcome regressions. A missing cell contributes nothing.
#
# The functions below walk each model in exactly the order its packing does,
# so column m of the score matrix is coordinate m of the packed vector. A
# parameter the packing holds once for several places (an item or a parameter
# equal across groups, a variance equal across classes) sums its places'
# terms. Linked categorical items (R/categorical_associations.R) have theirs
# beside their packing (.ca_scores()). Anything without scores here -- latent
# class growth (R/lcga.R) other than the zero-inflated Poisson, which carries
# few parameters and a cheap likelihood -- returns NULL, and the finish differences that fit as before; no fit is ever part analytic, part
# differenced. Every family is checked
# against central differences to 1e-5 (tests/testthat/test-qn-mixture-scores.R).

# Observed-cell mask and the data with missing cells at zero.
.qn_obs <- function(X) {
  X <- as.matrix(X)
  M <- (!is.na(X)) * 1
  X[is.na(X)] <- 0
  list(X = X, M = M)
}

# One flat measurement model's scores for all of its items, in the order
# .qn_pack_flat(emis) packs them, with each column's item and the part of the
# packing it belongs to (`mean` or `var` for a Gaussian, `p` otherwise), so a
# composite model can pick out or sum an item's columns.
.qn_flat_scores <- function(emis, X, R) {
  fam <- .step1_family(emis)
  # The binary growth mixture (R/gmm_binary.R): integrated over its nodes,
  # in its own packed order; it is never a block of a composite model.
  if (fam == "binary_growth")
    return(list(S = .qn_bg_scores(emis, X, R), item = NA_integer_, part = "p"))
  if (fam == "structured_normal")
    return(list(S = .qn_sn_scores(emis, X, R), item = NA_integer_, part = "p"))
  # Linked categorical items (R/categorical_associations.R), in the parameter
  # map's order; never a block of a multiple-group composite.
  if (fam == "cat_assoc")
    return(list(S = .ca_scores(emis, X, R), item = NA_integer_, part = "p"))
  # Located classes (R/located.R), in .qn_pack_located()'s order.
  if (fam == "located")
    return(list(S = .loc_scores(emis, X, R), item = NA_integer_, part = "p"))
  # Mixture regression (R/mixture_regression.R), in .qn_pack_mixreg()'s order.
  if (fam == "mixreg")
    return(list(S = .qn_mixreg_scores(emis, X, R), item = NA_integer_, part = "p"))
  if (fam == "lcga")
    return(if (identical(emis$fam$name, "zip"))
      list(S = .qn_lcga_zip_scores(emis, X, R), item = NA_integer_, part = "p"))
  K   <- emis$n_components
  n   <- nrow(X)
  p   <- emis$parameters
  if (fam %in% c("bernoulli", "poisson", "gaussian_unit", "gaussian_diag")) {
    o  <- .qn_obs(X)
    E  <- switch(fam, bernoulli = p$pis, poisson = p$rates, p$means)
    J  <- ncol(E)
    ix <- list(kk = rep(seq_len(K), J), jj = rep(seq_len(J), each = K))
    Rk <- R[, ix$kk, drop = FALSE]
    D  <- o$X[, ix$jj, drop = FALSE] -
      sweep(o$M[, ix$jj, drop = FALSE], 2, E[cbind(ix$kk, ix$jj)], "*")
    g <- switch(fam, bernoulli = emis$constraints$grids$pis,
                poisson = emis$constraints$grids$rates)
    if (!is.null(g)) {
      # A fixed cell is no coordinate and a tie is one (R/constraints.R).
      it <- .constraints_slot_items(g)
      return(list(S = .constraints_collapse(Rk * D, g), item = it,
                  part = rep("p", length(it))))
    }
    gs <- if (fam == "gaussian_diag") emis$constraints$grids
    if (!is.null(gs)) {
      v   <- p$covariances[cbind(ix$kk, ix$jj)]
      Smu <- Rk * sweep(D, 2, v, "/")
      Ssd <- Rk * (sweep(D * D, 2, v, "/") - o$M[, ix$jj, drop = FALSE])
      im  <- .constraints_slot_items(gs$means)
      iv  <- .constraints_slot_items(gs$covariances)
      return(list(S = cbind(.constraints_collapse(Smu, gs$means),
                            .constraints_collapse(Ssd, gs$covariances)),
                  item = c(im, iv),
                  part = c(rep("mean", length(im)), rep("var", length(iv)))))
    }
    if (fam != "gaussian_diag")
      return(list(S = Rk * D, item = ix$jj, part = rep("p", K * J)))
    v    <- p$covariances[cbind(ix$kk, ix$jj)]
    Smu  <- Rk * sweep(D, 2, v, "/")
    Ssd  <- Rk * (sweep(D * D, 2, v, "/") - o$M[, ix$jj, drop = FALSE])
    if (isTRUE(emis$variances_equal)) {
      Ssd <- t(rowsum(t(Ssd), ix$jj, reorder = TRUE))
      vj  <- seq_len(J)
    } else vj <- ix$jj
    return(list(S = cbind(Smu, Ssd), item = c(ix$jj, vj),
                part = c(rep("mean", K * J), rep("var", length(vj)))))
  }
  if (fam %in% c("zip", "negbin")) return(.qn_count_scores(emis, X, R, fam))
  if (fam %in% c("multinoulli", "ordinal")) {
    ordinal <- fam == "ordinal"
    Xo <- if (ordinal) one_hot_ragged(as.matrix(X), emis$cats) else
      one_hot(as.matrix(X), emis$max_val, emis$cats)
    if (!is.null(emis$constraints)) {
      # Probability groups, then the threshold coordinates
      # (R/ordinal_constraints.R), in the packing's order.
      cs <- .constraints_cat_scores(emis, Xo, R)
      if (!length(.oc_items(emis))) return(cs)
      ts <- .oc_scores(emis, Xo, R)
      return(list(S = cbind(cs$S, ts$S), item = c(cs$item, ts$item),
                  part = c(cs$part, ts$part)))
    }
    J  <- if (ordinal) length(emis$cats) else .step1_n_items(emis)
    P  <- p$pis
    cols <- list(); item <- integer(0)
    for (j in seq_len(J)) {
      cj  <- .qn_cat_cols(emis, j)
      obs <- rowSums(Xo[, cj, drop = FALSE])
      Pj  <- P[, cj, drop = FALSE]
      ref <- .qn_ref(pmax(Pj, 1e-12))
      # .qn_lr_pack()'s K x (M - 1) matrix, column-major: category slot m of
      # class k is that class's m-th category other than its own anchor.
      for (m in seq_len(length(cj) - 1L)) for (k in seq_len(K)) {
        cat_m <- seq_along(cj)[-ref[k]][m]
        cols[[length(cols) + 1L]] <-
          R[, k] * (Xo[, cj[cat_m]] - obs * Pj[k, cat_m])
      }
      item <- c(item, rep(j, K * (length(cj) - 1L)))
    }
    S <- if (length(cols)) do.call(cbind, cols) else matrix(0, n, 0)
    return(list(S = S, item = item, part = rep("p", length(item))))
  }
  NULL
}

# Zero-inflated Poisson and negative binomial items (R/poisson.R), in
# .qn_pack_zip()'s and .qn_pack_negbin()'s order. Neither is an exponential
# family in its packed coordinates, so the score is written out cell by cell.
#
# Zero-inflated Poisson, rate lambda = exp(r) and inflation pi = plogis(z): an
# observed zero has density f0 = pi + (1 - pi) exp(-lambda), so it moves by
# -(1 - pi) exp(-lambda) lambda / f0 in r and by pi (1 - pi) (1 - exp(-lambda))
# / f0 in z; an observed count x > 0 has log(1 - pi) - lambda + x log lambda -
# log x!, so it moves by x - lambda in r and by -pi in z.
#
# Negative binomial (NB2), mean mu = exp(r) and dispersion a = exp(s) shared
# by the classes: the log density moves by (x - mu) / (1 + a mu) in r and by
#   (x - mu) / (1 + a mu) - [psi(x + 1/a) - psi(1/a) - log(1 + a mu)] / a
# in s. For a whole count psi(x + 1/a) - psi(1/a) is the sum of 1 / (1/a + i)
# over i < x, one cumulative table per item, which stays accurate as a falls
# towards the Poisson boundary; below 1e-12 the item is Poisson and s does not
# move it. A dispersion coordinate is one per item, so its column sums the
# classes' terms.
.qn_count_scores <- function(emis, X, R, fam) {
  K  <- emis$n_components
  p  <- emis$parameters
  o  <- .qn_obs(X)
  n  <- nrow(o$X); J <- ncol(o$X)
  kk <- rep(seq_len(K), J); jj <- rep(seq_len(J), each = K)
  Rk <- R[, kk, drop = FALSE]
  Y  <- o$X[, jj, drop = FALSE]
  Mo <- o$M[, jj, drop = FALSE]
  lam <- p$rates[cbind(kk, jj)]
  gr  <- emis$constraints$grids
  rate_cols <- function(S) {
    if (is.null(gr$rates)) return(list(S = S, item = jj))
    list(S = .constraints_collapse(S, gr$rates), item = .constraints_slot_items(gr$rates))
  }
  if (fam == "zip") {
    pz <- p$inflation[cbind(kk, jj)]
    e  <- exp(-lam)
    f0 <- pmax(pz + (1 - pz) * e, 1e-300)
    Z0 <- Mo * (Y == 0)
    Pp <- Mo - Z0
    Dr <- sweep(Z0, 2, -(1 - pz) * e * lam / f0, "*") +
      Pp * (Y - rep(lam, each = n))
    Dz <- sweep(Z0, 2, pz * (1 - pz) * (1 - e) / f0, "*") -
      sweep(Pp, 2, pz, "*")
    sr <- rate_cols(Rk * Dr)
    sz <- if (is.null(gr$inflation)) list(S = Rk * Dz, item = jj) else
      list(S = .constraints_collapse(Rk * Dz, gr$inflation),
           item = .constraints_slot_items(gr$inflation))
    return(list(S = cbind(sr$S, sz$S), item = c(sr$item, sz$item),
                part = rep("p", length(sr$item) + length(sz$item))))
  }
  a   <- p$overdispersion[1L, ]
  den <- 1 + a[jj] * lam
  Dr  <- sweep(Y - sweep(Mo, 2, lam, "*"), 2, den, "/")
  sr  <- rate_cols(Rk * Dr)
  Sa  <- matrix(0, n, J)
  Rs  <- rowSums(R)
  for (j in seq_len(J)) {
    if (a[j] < 1e-12) next
    t  <- 1 / a[j]
    x  <- o$X[, j]
    ym <- max(x)
    dg <- if (all(x == round(x)) && ym <= max(1e4, n))
      c(0, cumsum(1 / (t + seq_len(ym) - 1)))[x + 1] else digamma(x + t) - digamma(t)
    cj <- jj == j
    cls <- sweep(Mo[, cj, drop = FALSE], 2, log1p(a[j] * lam[cj]) / a[j], "*") +
      Dr[, cj, drop = FALSE]
    Sa[, j] <- rowSums(R * cls) - o$M[, j] * Rs * dg / a[j]
  }
  list(S = cbind(sr$S, Sa), item = c(sr$item, seq_len(J)),
       part = rep("p", length(sr$item) + J))
}

# The growth mixture (R/structured_normal.R), in .qn_pack_sn()'s order. Within
# a class and a pattern of observed occasions O a case is normal with mean
# mu_O and covariance Sigma_O, so with a = Sigma_O^-1 (y_O - mu_O) its
# log-density moves by a in the mean and by (a a' - Sigma_O^-1) / 2 in
# Sigma_O. The mean is Lambda (alpha_k + Gamma_k x_i), so a growth mean takes
# Lambda_O' a and a regression coefficient that times x_i. Sigma is
# Lambda_r Psi Lambda_r' + Theta: a Psi element (a, b) takes
# [Lambda_r' (a a' - Sigma^-1) Lambda_r]_ab / 2, twice over off the diagonal
# for the two places a symmetric element sits, times the unit the packing
# divides it by (.qn_sn_psi_unit()); a residual variance, packed as its log
# standard deviation, takes theta_t (a_t^2 - [Sigma^-1]_tt). The covariance is
# factored as log_likelihood.structured_normal() factors it (.sn_chol()), so
# the scores are those of the log-likelihood the finish evaluates.
.qn_sn_scores_full <- function(ms, X, R) {
  X  <- as.matrix(X)
  n  <- nrow(X); K <- ms$n_components
  L  <- ms$design; p <- ncol(L)
  q  <- length(ms$r_cols); Lr <- L[, ms$r_cols, drop = FALSE]
  m  <- .sn_m(ms); Z <- .sn_z(ms, n)
  lo <- .qn_sn_layout(ms)
  th <- lo$th; nr <- lo$nr; np <- lo$np; off_th <- lo$off_th
  off_psi <- lo$off_psi; li <- lo$li; fl <- lo$fl
  S  <- matrix(0, n, np)

  for (k in seq_len(K)) {
    Sig <- .sn_sigma(ms, k); mu <- .sn_mu(ms, k)
    if (!is.null(ms$parameters[["lambda"]])) {
      L <- .sn_design(ms, k); Lr <- L[, ms$r_cols, drop = FALSE]
    }
    pc  <- if (q) lo$psi_col(k)
    tr  <- if (nr == 1L) 1L else k
    gb  <- K * p + if (isTRUE(ms$gamma_equal)) 0L else (k - 1L) * p * m
    for (pat in .sn_patterns(X)) {
      cols <- pat$cols; rows <- pat$rows
      if (!length(cols)) next
      ch <- .sn_chol(Sig[cols, cols, drop = FALSE])
      if (is.null(ch)) next
      Si <- chol2inv(ch)
      A  <- .sn_resid(X, mu, rows, cols, pat$Y) %*% Si
      w  <- R[rows, k]
      G  <- (w * A) %*% L[cols, , drop = FALSE]
      S[rows, (seq_len(p) - 1L) * K + k] <- G
      for (c in seq_len(m)) {
        ci <- gb + (c - 1L) * p + seq_len(p)
        S[rows, ci] <- S[rows, ci] + G * Z[rows, c + 1L]
      }
      if (q) {
        Lo <- Lr[cols, , drop = FALSE]
        C  <- A %*% Lo
        M  <- crossprod(Lo, Si %*% Lo)
        for (j in which(!is.na(pc))) {
          ci <- off_psi + pc[j]
          S[rows, ci] <- S[rows, ci] +
            w * fl[j] * (C[, li[j, 1L]] * C[, li[j, 2L]] - M[li[j, 1L], li[j, 2L]])
        }
      }
      # A residual variance carried as itself (`theta_nat`) takes half that.
      Tt <- w * sweep(A * A, 2, diag(Si), "-") *
        (if (isTRUE(ms$theta_nat)) 0.5 else
          rep(ms$parameters$theta[k, cols], each = length(rows)))
      if (length(th$cols) == 1L) {
        S[rows, off_th + tr] <- S[rows, off_th + tr] + rowSums(Tt)
      } else {
        ci <- off_th + (cols - 1L) * nr + tr
        S[rows, ci] <- S[rows, ci] + Tt
      }
      # A residual covariance (s, t) moves Sigma in both of its cells, so it
      # takes a_s a_t - [Sigma^-1]_st, where both occasions are observed.
      # A loading (j, f) of a factor mixture moves the mean by alpha_kf e_j
      # and Sigma by e_j b' + b e_j', b = (Lambda Psi_k)[, f]: it takes
      # a_j alpha_kf + a_j (a' b) - (Sigma^-1 b)_j, where item j is observed.
      if (!is.null(ms$fmm)) {
        lc <- .fmm_lambda_cells(ms); Jn <- ms$fmm$n_items
        ld <- lo$off_ld + if (.fmm_by_class(ms)) (k - 1L) * nrow(lc) else 0L
        LP <- Lr %*% ms$parameters$psi[[k]]
        ak <- ms$parameters$alpha[k, Jn + seq_len(q)]
        for (i in seq_len(nrow(lc))) {
          jj <- match(lc[i, 1L], cols)
          if (is.na(jj)) next
          f  <- lc[i, 2L]; b <- LP[cols, f]
          S[rows, ld + i] <- S[rows, ld + i] +
            w * (A[, jj] * ak[f] + A[, jj] * as.vector(A %*% b) -
                   sum(Si[jj, ] * b))
        }
      }
      pr <- ms$theta_pairs
      if (!is.null(pr)) {
        ps <- match(pr[, 1L], cols); pt <- match(pr[, 2L], cols)
        for (j in which(!is.na(ps) & !is.na(pt))) {
          ci <- lo$off_pc + (j - 1L) * lo$ncr + (if (lo$ncr == 1L) 1L else k)
          S[rows, ci] <- S[rows, ci] +
            w * (A[, ps[j]] * A[, pt[j]] - Si[ps[j], pt[j]])
        }
      }
    }
  }
  S
}

# Zero-inflated Poisson growth (R/lcga.R), in .qn_pack_lcga()'s order: the
# K x P trajectory coefficients, then the K x Q inflation logits, each column
# by column. With z the share of an observed zero that is structural,
# pi / (pi + (1 - pi) e^-mu), and 0 for a positive count, a cell's
# log-density moves by y - (1 - z) mu in its log rate and by z - pi in its
# inflation logit, each times its row of the design. A rate on its 1e-15
# floor or an inflation on its clamp does not move, as in
# log_likelihood.lcga().
.qn_lcga_zip_scores <- function(ms, X, R) {
  X   <- as.matrix(X)
  o   <- .qn_obs(X)
  K   <- ms$n_components
  D   <- ms$design; Dz <- ms$inflation_design
  P   <- ncol(D); Q <- ncol(Dz)
  eta <- D %*% t(ms$parameters$coefs)                         # T x K
  pz0 <- .lcga_inflation(ms)                                  # K x T
  zero <- o$M * (o$X == 0)
  S   <- matrix(0, nrow(X), K * (P + Q))
  for (k in seq_len(K)) {
    mu  <- pmax(exp(eta[, k]), 1e-15)
    pz  <- pmin(pmax(pz0[k, ], 1e-15), 1 - 1e-15)
    rpz <- rep(pz, each = nrow(X))
    z   <- zero * rep(pz / (pz + (1 - pz) * exp(-mu)), each = nrow(X))
    G   <- (o$X - o$M * (1 - z) * rep(mu, each = nrow(X))) *
      rep(exp(eta[, k]) > 1e-15, each = nrow(X))
    H   <- (z - o$M * rpz) *
      rep(pz0[k, ] > 1e-15 & pz0[k, ] < 1 - 1e-15, each = nrow(X))
    S[, (seq_len(P) - 1L) * K + k]     <- R[, k] * (G %*% D)
    S[, K * P + (seq_len(Q) - 1L) * K + k] <- R[, k] * (H %*% Dz)
  }
  S
}

# Where .qn_pack_sn() puts each piece: the offsets of the Psi and Theta
# blocks, and, for the Psi block, each lower-triangle slot's coordinate class
# by class (NA where the element is fixed) with its multiplier `fl`. A slot
# (a, b) moves Sigma by fl (l_a l_b' + l_b l_a'), l_a column a of Lambda_r,
# which is half its unit on the diagonal and the whole unit off it.
.qn_sn_layout <- function(ms) {
  K  <- ms$n_components
  p  <- ncol(ms$design); q <- length(ms$r_cols); m <- .sn_m(ms)
  th <- .qn_sn_theta_dims(ms); nr <- length(th$rows)
  np <- length(.qn_pack_sn_full(ms)$par)
  # Free residual covariances, when there are any, are packed after Theta.
  ncr <- length(th$crows)
  npc <- if (is.null(ms$theta_pairs)) 0L else ncr * nrow(ms$theta_pairs)
  # A factor mixture's loadings, last (R/factor_mixture.R).
  nld <- .fmm_n_loadings(ms)
  out <- list(th = th, nr = nr, ncr = ncr, np = np, off_ld = np - nld,
              off_th = np - nld - npc - nr * length(th$cols),
              off_pc = np - nld - npc,
              off_psi = K * p + if (m > 0L)
                (if (isTRUE(ms$gamma_equal)) 1L else K) * p * m else 0L)
  if (!q) return(out)
  li <- which(lower.tri(diag(q), diag = TRUE), arr.ind = TRUE)
  nl <- nrow(li); dg <- li[, 1L] == li[, 2L]
  type <- .sn_psi_type(ms)
  sl <- if (!is.null(ms$psi_fixed)) .sn_psi_slots(ms)
  c(out, list(
    li = li,
    fl = ifelse(dg, 0.5, 1) * (ms$qn_psi_unit %||% .qn_sn_psi_unit(ms))[li],
    psi_col = function(k) {
      if (!is.null(sl)) return(sl$id[k, ])
      if (identical(type, "variances") && q > 1L) {
        out <- integer(nl)
        out[dg]  <- (li[dg, 1L] - 1L) * K + k
        out[!dg] <- K * q + seq_len(sum(!dg))
        return(out)
      }
      if (identical(type, "equal")) seq_len(nl) else (k - 1L) * nl + seq_len(nl)
    }))
}

# The growth mixture's Hessian in closed form, for the finish's Newton steps
# (R/qn_finish.R), over .qn_pack_sn()'s coordinates and then the class-size
# logits: what differencing the scores 2p times would give, from one pass
# over the data instead. Case i's log-likelihood is
# l_i = log sum_k pi_k f_k(y_i), and with l_ik = log pi_k + log f_k(y_i), g_ik
# its gradient, r_ik the posterior and s_i = sum_k r_ik g_ik the score row,
#
#   d2 l_i = sum_k r_ik (d2 l_ik + g_ik g_ik') - s_i s_i'
#
# (Louis, 1982). The second part takes each class's own score rows. The first
# is the normal's Hessian. Within a class and a pattern of observed
# occasions, with a = Sigma^-1 (y - mu), a mean coordinate moving mu by m_a
# and a covariance coordinate moving Sigma by D_b (and, for a log standard
# deviation, by D_bb in its own second derivative):
#
#   mean, mean  -m_a' Sigma^-1 m_b
#   mean, cov   -m_a' Sigma^-1 D_b a
#   cov, cov     tr(Sigma^-1 D_b Sigma^-1 D_c) / 2 - a' D_b Sigma^-1 D_c a
#                + [b = c] (a' D_bb a - tr(Sigma^-1 D_bb)) / 2
#
# Summed over the pattern's cases with weights r_ik w_i these need only
# N = sum r w, abar = sum r w a and Q = sum r w a a': T x T arithmetic per
# class and pattern. A class's score rows touch only its own coordinates and the shared ones, so they are built
# here on those alone, and the score matrix, sum_k r_ik g_ik, is the same
# rows summed, so it is returned too (`S`, in .qn_mixture_score_matrix()'s
# order) and the finish needs no second pass for it. NULL for a factor
# mixture. `w` is the case weights.
#
# With a class regression in place of the pooled class sizes (a one-step
# model with class predictors), `sm_rows` holds each class's score rows on
# the regression's coordinates, case by case (n x m, one matrix per class:
# (1[k] - pi_i) times the case's predictors), and `sm_curv` the regression's
# own curvature, sum_i w_i d2 log pi_ik, the same for every class. They take
# the place of the class-size logits' constant rows and curvature above.
.qn_sn_hessian_full <- function(ms, X, R, w, weights, sm_rows = NULL,
                           sm_curv = NULL) {
  # Not with a factor mixture's loadings: those fits difference the scores.
  if (!is.null(ms$fmm)) return(NULL)
  X  <- as.matrix(X)
  K  <- ms$n_components
  pr <- ms$theta_pairs
  L  <- ms$design; p <- ncol(L)
  # Growth covariates: case i's mean moves with coefficient (c, f) by
  # z_ic Lambda_f, so a mean coordinate's terms above take z_ic inside the
  # sums -- sum r w z z' in place of N, sum r w a z' in place of abar, and
  # the score row a' Lambda_O times z_ic -- block by block in .qn_pack_sn()'s
  # order: the K x p means, then per covariate the p coefficients, shared by
  # the classes or one block per class.
  m  <- .sn_m(ms); d <- m + 1L; Z <- .sn_z(ms, nrow(X))
  q  <- length(ms$r_cols); Lr <- L[, ms$r_cols, drop = FALSE]
  lo <- .qn_sn_layout(ms)
  reg <- !is.null(sm_rows)
  np <- lo$np; nt <- np + if (reg) ncol(sm_rows[[1L]]) else K - 1L
  one_col <- length(lo$th$cols) == 1L
  iw <- np + seq_len(nt - np)
  pats <- .sn_patterns(X)
  H  <- matrix(0, nt, nt)
  S  <- matrix(0, nrow(X), nt)
  # The cells' factors and inverses at this point, the E-step's
  # (.sn_factors(), R/structured_normal.R).
  fac <- .sn_factors(lapply(seq_len(K), function(k) .sn_sigma(ms, k)), pats, X)
  # What a pattern's cells need that no class changes, built once per pattern
  # rather than once per (class, pattern) cell: on 29 patterns of missingness
  # rebuilding these small matrices was much of the pass. Per pattern: the
  # design's rows, each Psi coordinate's D_b (every coordinate; a class takes
  # those it estimates), the unit matrices a residual variance and a residual
  # covariance scale, and the upper triangle the quadratic forms read with its
  # off-diagonal cells counted twice.
  pre <- lapply(pats, function(pat) {
    cols <- pat$cols; To <- length(cols)
    if (!To) return(NULL)
    Dp <- if (q) {
      Ll <- Lr[cols, , drop = FALSE]
      lapply(seq_len(nrow(lo$li)), function(j) {
        a <- lo$li[j, 1L]; b <- lo$li[j, 2L]
        lo$fl[j] * (tcrossprod(Ll[, a], Ll[, b]) + tcrossprod(Ll[, b], Ll[, a]))
      })
    }
    Et <- if (!one_col) lapply(seq_len(To), function(t) {
      E <- matrix(0, To, To); E[t, t] <- 1; E
    })
    cj <- integer(0); cE <- list()
    if (!is.null(pr)) {
      ps <- match(pr[, 1L], cols); pt <- match(pr[, 2L], cols)
      cj <- which(!is.na(ps) & !is.na(pt))
      cE <- lapply(cj, function(j) {
        E <- matrix(0, To, To); E[ps[j], pt[j]] <- E[pt[j], ps[j]] <- 1; E
      })
    }
    ut  <- which(upper.tri(diag(To), diag = TRUE), arr.ind = TRUE)
    utw <- 2 - (ut[, 1L] == ut[, 2L])
    list(To = To, Lo = L[cols, , drop = FALSE], Dp = Dp, Et = Et, cj = cj,
         cE = cE, ut = ut, utw = utw, Z0 = matrix(0, To, To),
         Dpm = lapply(Dp, function(Db) Db[ut] * utw),
         cEm = lapply(cE, function(Db) Db[ut] * utw))
  })
  for (k in seq_len(K)) {
    mu <- .sn_mu(ms, k)
    pc  <- if (q) lo$psi_col(k)
    tr  <- if (lo$nr == 1L) 1L else k
    th  <- ms$parameters$theta[k, ]
    # A variance carried as itself moves Sigma by e_t e_t', with no second
    # derivative of its own.
    d1 <- if (isTRUE(ms$theta_nat)) rep(1, length(th)) else 2 * th
    d2 <- if (isTRUE(ms$theta_nat)) rep(0, length(th)) else 4 * th
    rk  <- R[, k] * w
    im  <- (seq_len(p) - 1L) * K + k
    if (m > 0L) {
      gb <- K * p + if (isTRUE(ms$gamma_equal)) 0L else (k - 1L) * p * m
      im <- c(im, gb + seq_len(p * m))
    }
    if (!reg) { ek <- -weights[-K]; if (k < K) ek[k] <- ek[k] + 1 }
    sel <- if (q) which(!is.na(pc)) else integer(0)
    for (ip in seq_along(pats)) {
      pat <- pats[[ip]]
      cols <- pat$cols; rows <- pat$rows
      if (!length(cols)) next
      fc <- fac[[k]][[ip]]
      if (is.null(fc)) next
      Si <- fc$P
      pp <- pre[[ip]]
      To <- pp$To
      rw <- rk[rows]
      N  <- sum(rw)
      A  <- .sn_resid(X, mu, rows, cols, pat$Y) %*% Si
      ab <- colSums(rw * A); Q <- crossprod(A, rw * A)
      Lo <- pp$Lo
      # The covariance coordinates this class and pattern move: their place
      # in the packing, D_b, and D_bb (zero for a Psi element). A residual
      # covariance (s, t), packed on its own scale, moves Sigma by
      # e_s e_t' + e_t e_s' where both occasions are observed, and is linear.
      if (one_col) {
        it <- lo$off_th + tr
        Dt <- list(diag(d1[cols], To)); D2t <- list(diag(d2[cols], To))
      } else {
        it  <- lo$off_th + (cols - 1L) * lo$nr + tr
        Dt  <- lapply(seq_len(To), function(t) d1[cols[t]] * pp$Et[[t]])
        D2t <- lapply(seq_len(To), function(t) d2[cols[t]] * pp$Et[[t]])
      }
      id <- c(lo$off_psi + pc[sel], it,
              lo$off_pc + (pp$cj - 1L) * lo$ncr + (if (lo$ncr == 1L) 1L else k))
      D  <- c(pp$Dp[sel], Dt, pp$cE)
      D2 <- c(rep(list(pp$Z0), length(sel)), D2t, rep(list(pp$Z0), length(pp$cj)))
      nc  <- length(D)
      SD  <- lapply(D, function(Db) Si %*% Db)
      # Every pair at once: tr(SD_b SD_c) = vec(SD_b)' vec(SD_c'), and
      # sum((D_b SD_c) * Q) = tr(D_c Si D_b Q) = vec(D_b)' vec(SD_c Q).
      VS  <- matrix(unlist(SD), To * To, nc)
      VSt <- matrix(unlist(lapply(SD, t)), To * To, nc)
      VD  <- matrix(unlist(D), To * To, nc)
      VQ  <- matrix(unlist(lapply(SD, function(M) M %*% Q)), To * To, nc)
      Hcc <- N / 2 * crossprod(VS, VSt) - crossprod(VD, VQ)
      Hcc <- (Hcc + t(Hcc)) / 2
      d2v <- vapply(seq_len(nc), function(b)
        (sum(D2[[b]] * Q) - N * sum(Si * D2[[b]])) / 2, numeric(1))
      diag(Hcc) <- diag(Hcc) + d2v
      if (m > 0L) {
        Zp  <- Z[rows, , drop = FALSE]
        Ab  <- crossprod(A, rw * Zp)                     # To x d
        Hmc <- do.call(rbind, lapply(seq_len(d), function(c)
          -crossprod(Lo, vapply(SD, function(M) as.vector(M %*% Ab[, c]),
                                numeric(To)))))
        Hmm <- -kronecker(crossprod(Zp, rw * Zp), crossprod(Lo, Si %*% Lo))
      } else {
        Hmc <- -crossprod(Lo, matrix(unlist(lapply(SD, function(M) M %*% ab)),
                                     To, nc))
        Hmm <- -N * crossprod(Lo, Si %*% Lo)
      }
      H[im, im] <- H[im, im] + Hmm
      H[im, id] <- H[im, id] + Hmc
      H[id, im] <- H[id, im] + t(Hmc)
      H[id, id] <- H[id, id] + Hcc
      # The class's own score rows on its coordinates -- a' m_a for a mean,
      # (a' D_b a - tr(Sigma^-1 D_b)) / 2 for a covariance, every quadratic
      # form one product of the cases' a a' with the stacked D_b, and
      # 1[k] - pi, the same for every case, for the class-size logits -- and
      # their outer products weighted by r_ik w_i.
      # Each D_b is symmetric, so the quadratic forms need the upper triangle
      # of a a' only, an off-diagonal cell counted twice.
      ut <- pp$ut
      Dm <- matrix(unlist(c(pp$Dpm[sel], lapply(Dt, function(Db) Db[ut] * pp$utw),
                            pp$cEm)), nrow(ut))
      qf <- (A[, ut[, 1L], drop = FALSE] * A[, ut[, 2L], drop = FALSE]) %*% Dm
      AL <- A %*% Lo
      if (m > 0L) AL <- do.call(cbind, lapply(seq_len(d), function(c) AL * Zp[, c]))
      G  <- cbind(AL, (qf - rep(vapply(D, function(Db) sum(Si * Db),
                                              numeric(1)), each = nrow(qf))) / 2)
      ix <- c(im, id)
      H[ix, ix] <- H[ix, ix] + crossprod(G, rw * G)
      if (reg) {
        Ek <- sm_rows[[k]][rows, , drop = FALSE]
        GE <- crossprod(G, rw * Ek)
        H[ix, iw] <- H[ix, iw] + GE
        H[iw, ix] <- H[iw, ix] + t(GE)
        H[iw, iw] <- H[iw, iw] + crossprod(Ek, rw * Ek)
        S[rows, iw] <- S[rows, iw] + R[rows, k] * Ek
      } else {
        cw <- colSums(rw * G)
        H[ix, iw] <- H[ix, iw] + outer(cw, ek)
        H[iw, ix] <- H[iw, ix] + outer(ek, cw)
        H[iw, iw] <- H[iw, iw] + N * tcrossprod(ek)
      }
      S[rows, ix] <- S[rows, ix] + R[rows, k] * G
    }
  }
  if (reg) {
    H[iw, iw] <- H[iw, iw] + sm_curv
  } else {
    S[, iw] <- sweep(R[, -K, drop = FALSE], 2, weights[-K], "-")
    # log pi_k in the logits: -(diag(pi) - pi pi'), the same for every class.
    pw <- weights[-K]
    H[iw, iw] <- H[iw, iw] - sum(w) * (diag(pw, K - 1L) - tcrossprod(pw))
  }
  list(H = H - crossprod(S, w * S), S = S)
}

# A sub-model of a composite model, flat or mixed (`nested`), with its items
# numbered as the composite numbers them.
.qn_items_scores <- function(sub, X, R) {
  if (!inherits(sub, "nested")) return(.qn_flat_scores(sub, X, R))
  out <- list(S = matrix(0, nrow(X), 0), item = integer(0), part = character(0))
  at  <- 0L
  for (nm in names(sub$models)) {
    nj <- sub$columns_per_model[[nm]]
    s  <- .qn_flat_scores(sub$models[[nm]], X[, at + seq_len(nj), drop = FALSE], R)
    if (is.null(s)) return(NULL)
    out <- list(S = cbind(out$S, s$S), item = c(out$item, s$item + at),
                part = c(out$part, s$part))
    at <- at + nj
  }
  out
}

# `blocks` (multiple-group or repeated-measures): each block's items on its
# own columns. An item held equal across blocks is packed by block one alone,
# so its coordinates collect every block's terms; the same for a Gaussian
# parameter held equal (`invariant_params`), which packs means and variances
# as separate parts.
.qn_blocks_scores <- function(mm, X, R) {
  J  <- mm$n_items
  # Residual covariances (R/lta_covariances.R): each occasion model's whole
  # vector, summed over the occasions when they share it (.qn_sn_blocks()).
  if (inherits(mm$models[[1L]], "structured_normal")) {
    Sb <- lapply(seq_len(mm$n_blocks), function(b)
      .qn_sn_scores(mm$models[[b]],
                    .strip_block_prefix(X[, .time_block_cols(b, J), drop = FALSE]), R))
    if (length(.qn_sn_blocks(mm)) == 1L) return(Reduce(`+`, Sb))
    return(do.call(cbind, Sb))
  }
  Sb <- lapply(seq_len(mm$n_blocks), function(b)
    .qn_items_scores(mm$models[[b]], X[, .time_block_cols(b, J), drop = FALSE], R))
  if (any(vapply(Sb, is.null, logical(1)))) return(NULL)
  # Classes tied for some cells only: every block's full score columns, the
  # tied cells' summed onto their one coordinate (.blocks_cell_map()).
  if (length(mm$status_groups)) {
    map <- .blocks_cell_map(mm)
    S   <- do.call(cbind, lapply(Sb, `[[`, "S"))
    if (is.null(map) || ncol(S) != length(map$rep)) return(NULL)
    return(t(rowsum(t(S), map$rep, reorder = TRUE)))
  }
  ip <- mm$invariant_params
  if (length(ip)) {
    shared <- c(mean = "means" %in% ip, var = "covariances" %in% ip)
    one <- Sb[[1L]]
    for (b in seq_along(Sb)[-1L]) for (pt in names(shared)[shared]) {
      sel <- one$part == pt
      one$S[, sel] <- one$S[, sel] + Sb[[b]]$S[, Sb[[b]]$part == pt]
    }
    parts <- lapply(seq_along(Sb), function(b) {
      s <- if (b == 1L) one else Sb[[b]]
      keep <- c(mean = b == 1L || !shared[["mean"]],
                var  = b == 1L || !shared[["var"]])
      do.call(cbind, lapply(c("mean", "var"), function(pt)
        if (keep[[pt]]) s$S[, s$part == pt, drop = FALSE]))
    })
    return(do.call(cbind, parts))
  }
  inv <- mm$invariant_items
  one <- Sb[[1L]]
  if (length(inv)) {
    sel <- one$item %in% inv
    for (b in seq_along(Sb)[-1L])
      one$S[, sel] <- one$S[, sel] + Sb[[b]]$S[, Sb[[b]]$item %in% inv]
  }
  do.call(cbind, c(list(one$S), lapply(Sb[-1L], function(s)
    s$S[, !s$item %in% inv, drop = FALSE])))
}

# Binary items with covariate effects (R/categorical_dif.R): each case's logit
# is theta_kj plus its covariate pattern's shift, so x - p uses the case's own
# p; a slope's score is that times the covariate, per class or summed over
# classes for a uniform slope, in .dif_pack()'s order.
.qn_dif_scores <- function(mm, X, R) {
  K   <- mm$n_components
  J   <- ncol(mm$parameters$pis)
  dif <- mm$dif
  o   <- .qn_obs(X)
  kk  <- rep(seq_len(K), J); jj <- rep(seq_len(J), each = K)
  th  <- qlogis(pmax(pmin(mm$parameters$pis, 1 - 1e-15), 1e-15))
  G   <- matrix(0, nrow(X), K * J)
  for (q in seq_len(dif$P)) {
    r  <- dif$rows[[q]]
    pq <- plogis(th + .dif_shift(mm, q))
    G[r, ] <- o$X[r, jj, drop = FALSE] -
      sweep(o$M[r, jj, drop = FALSE], 2, pq[cbind(kk, jj)], "*")
  }
  G  <- R[, kk, drop = FALSE] * G
  sl <- list()
  for (j in seq_len(J)) for (d in which(dif$free[j, ])) {
    Gj <- G[, jj == j, drop = FALSE] * dif$Z[, d]
    sl[[length(sl) + 1L]] <- if (dif$by_class[j]) Gj else rowSums(Gj)
  }
  do.call(cbind, c(list(G), sl))
}

# Ordinal items with covariate effects (R/ordinal_dif.R), in
# .ordinal_dif_pack()'s order: every threshold in increment form (class
# fastest, item by item), then the slopes. With F_s = P(x > s) = plogis(eta_s)
# and P_c = F_{c-1} - F_c, a case in category c has d log P_c / d eta_s =
# F_s (1 - F_s) (1[c = s + 1] - 1[c = s]) / P_c. The first threshold moves
# every eta_s, the log gap of threshold s moves eta_s and those above it by
# -exp(gap), and a slope moves every eta_s by the case's covariate value.
.qn_ordinal_dif_scores <- function(mm, X, R) {
  K    <- mm$n_components
  cats <- mm$cats
  J    <- length(cats)
  dif  <- mm$dif
  X    <- as.matrix(X)
  n    <- nrow(X)
  th   <- .ordinal_theta_from_pis(mm$parameters$pis, cats)
  St   <- matrix(0, n, K * ncol(th))
  sl   <- list()
  for (j in seq_len(J)) {
    m  <- cats[j] - 1L
    tc <- .ordinal_theta_cols(cats, j)
    u  <- th[, tc, drop = FALSE]
    x  <- X[, j]
    G  <- array(0, c(n, K, m))
    for (q in seq_len(dif$P)) {
      r <- dif$rows[[q]]
      r <- r[!is.na(x[r])]
      if (!length(r)) next
      eta <- u
      if (m > 1L) for (s in 2:m) eta[, s] <- eta[, s - 1L] - exp(u[, s])
      eta <- eta + .dif_shift(mm, q)[, j]
      Fm  <- plogis(eta)
      P   <- pmax(cbind(1, Fm) - cbind(Fm, 0), 1e-300)
      xc  <- x[r]
      iP  <- 1 / t(P[, xc, drop = FALSE])
      for (s in seq_len(m))
        G[r, , s] <- sweep(iP, 2, Fm[, s] * (1 - Fm[, s]), "*") *
          ((xc == s + 1L) - (xc == s))
    }
    # cum[[s]]: the case's derivative summed over eta_s and every eta above.
    cum <- lapply(seq_len(m), function(s) matrix(G[, , s], n, K))
    if (m > 1L) for (s in (m - 1L):1L) cum[[s]] <- cum[[s]] + cum[[s + 1L]]
    tot <- cum[[1L]]
    for (s in seq_len(m)) {
      Ts <- if (s == 1L) tot else -sweep(cum[[s]], 2, exp(u[, s]), "*")
      St[, (tc[s] - 1L) * K + seq_len(K)] <- R * Ts
    }
    for (d in which(dif$free[j, ])) {
      Gj <- R * tot * dif$Z[, d]
      sl[[length(sl) + 1L]] <- if (dif$by_class[j]) Gj else rowSums(Gj)
    }
  }
  do.call(cbind, c(list(St), sl))
}

# Any measurement model, in .qn_pack_mm()'s order.
.qn_mm_scores <- function(mm, X, R) {
  if (inherits(mm, "bernoulli_dif")) return(.qn_dif_scores(mm, X, R))
  if (inherits(mm, "ordinal_dif")) return(.qn_ordinal_dif_scores(mm, X, R))
  if (inherits(mm, "blocks")) return(.qn_blocks_scores(mm, X, R))
  if (inherits(mm, "nested")) {
    out <- .qn_items_scores(mm, X, R)
    return(if (is.null(out)) NULL else out$S)
  }
  .qn_flat_scores(mm, X, R)$S
}

# ------------------------------------------------------------------------------
# Structural models, in .qn_pack_sm()'s order
# ------------------------------------------------------------------------------

# Multinomial outcome scores for one class: 1[y = m + 1] - P_m, times the
# design, for the M - 1 non-reference categories (distal_forward()'s
# reference is the first).
.qn_mnl_resid <- function(P, y, valid) {
  M <- ncol(P)
  Yo <- matrix(0, length(y), M)
  if (any(valid)) Yo[cbind(which(valid), y[valid])] <- 1
  (Yo - P * valid)[, -1L, drop = FALSE]
}

.qn_sm_scores <- function(sm, Y, R) {
  p <- sm$parameters
  K <- sm$n_components
  n <- nrow(R)
  # A nested model's log-density is the sum of its blocks', each on its own
  # columns, so its scores are theirs side by side.
  if (inherits(sm, "nested")) {
    S <- Map(function(m, j) .qn_sm_scores(m, Y[, j, drop = FALSE], R),
             sm$models, .nested_sm_cols(sm))
    if (any(vapply(S, is.null, logical(1)))) return(NULL)
    return(do.call(cbind, S))
  }
  if (inherits(sm, "covariate")) {
    Z  <- complete_covariates(as.matrix(Y))
    Zm <- if (isTRUE(sm$intercept)) cbind(1, Z) else Z
    D  <- ncol(Zm)
    E  <- R - softmax_rows(Zm %*% t(p$beta))
    # A binomial (target vs the rest) model scores its free coefficients only,
    # in .step1_pack_sm()'s order (.covariate_layout(), R/covariate.R).
    lay <- .covariate_layout(sm, K, D)
    if (lay$ref != K || length(lay$fixed))
      return((E[, rep(seq_len(K), each = D), drop = FALSE] *
                Zm[, rep(seq_len(D), K), drop = FALSE])[, lay$keep, drop = FALSE])
    return(E[, rep(seq_len(K - 1L), each = D), drop = FALSE] *
             Zm[, rep(seq_len(D), K - 1L), drop = FALSE])
  }
  if (inherits(sm, "group_prevalence")) {
    g  <- as.integer(as.matrix(Y)[, 1L])
    gm <- p$gamma
    G  <- nrow(gm)
    S  <- sm$frozen
    # Sizes fixed in some groups (.qn_pack_gp()): a case of group q moves its
    # group's free log-ratios by R_c - R_F q_c, q the free classes' shares.
    if (!is.null(sm$fixed)) {
      out <- list()
      for (h in seq_len(G)) {
        F <- .gp_free(sm, h)
        if (length(F) < 2L) next
        r  <- g == h
        q  <- gm[h, F] / sum(gm[h, F])
        RF <- rowSums(R[, F, drop = FALSE])
        M  <- matrix(0, n, length(F) - 1L)
        M[r, ] <- R[r, F[-length(F)], drop = FALSE] -
          outer(RF[r], q[-length(F)])
        out[[length(out) + 1L]] <- M
      }
      return(if (length(out)) do.call(cbind, out) else matrix(0, n, 0))
    }
    if (length(S) == K)
      return(sweep(R[, -K, drop = FALSE], 2, gm[1L, -K], "-"))
    per_group <- function(E, m) {
      out <- matrix(0, n, G * m)
      for (h in seq_len(G)) {
        r <- g == h
        out[r, (h - 1L) * m + seq_len(m)] <- E[[h]](r)
      }
      out
    }
    if (!length(S))
      return(per_group(lapply(seq_len(G), function(h) function(r)
        sweep(R[r, -K, drop = FALSE], 2, gm[h, -K], "-")), K - 1L))
    F    <- setdiff(seq_len(K), S)
    rest <- 1 - sum(gm[1L, S])
    Ssh  <- sweep(R[, S, drop = FALSE], 2, gm[1L, S], "-")
    if (length(F) < 2L) return(Ssh)
    RF   <- rowSums(R[, F, drop = FALSE])
    Ff   <- F[-length(F)]
    Ssp  <- per_group(lapply(seq_len(G), function(h) function(r)
      R[r, Ff, drop = FALSE] - outer(RF[r], gm[h, Ff] / rest)), length(Ff))
    return(cbind(Ssh, Ssp))
  }
  if (inherits(sm, "distal_continuous")) {
    y <- as.numeric(as.matrix(Y)[, 1L]); ok <- !is.na(y); y[!ok] <- 0
    mu <- p$means[, 1L]; v <- p$covariances[, 1L]
    e  <- outer(y, mu, "-") * ok
    Sv <- R * (sweep(e * e, 2, v, "/") - ok)
    if (identical(sm$variances, "equal")) Sv <- rowSums(Sv)
    return(cbind(R * sweep(e, 2, v, "/"), Sv))
  }
  if (inherits(sm, "distal_continuous_regression")) {
    Yf <- as.matrix(Y)
    y  <- as.numeric(Yf[, 1L]); ok <- !is.na(y); y[!ok] <- 0
    Z  <- cbind(1, complete_covariates(Yf[, -1L, drop = FALSE]))
    B  <- p$betas
    v  <- p$covariances[1L]
    e  <- (y - Z %*% t(B)) * ok
    Sb <- (R * e / v)[, rep(seq_len(K), ncol(Z)), drop = FALSE] *
      Z[, rep(seq_len(ncol(Z)), each = K), drop = FALSE]
    return(cbind(Sb, rowSums(R * (e * e / v - ok))))
  }
  if (inherits(sm, "distal_continuous_pooled")) {
    Yf  <- as.matrix(Y)
    y   <- as.numeric(Yf[, 1L]); ok <- !is.na(y); y[!ok] <- 0
    Z   <- complete_covariates(Yf[, -1L, drop = FALSE])
    mod <- sm$moderated %||% integer(0)
    pooled <- setdiff(seq_len(ncol(Z)), mod)
    th  <- as.vector(p$beta_pooled)
    Lc  <- length(th)
    v   <- as.vector(p$covariances)
    Sb  <- matrix(0, n, Lc)
    Ssd <- matrix(0, n, K)
    for (k in seq_len(K)) {
      U <- matrix(0, n, Lc)
      U[, k] <- 1
      if (length(pooled)) U[, K + seq_along(pooled)] <- Z[, pooled, drop = FALSE]
      for (j in seq_along(mod)) U[, K + length(pooled) + (j - 1L) * K + k] <- Z[, mod[j]]
      e  <- (y - as.vector(U %*% th)) * ok
      Sb <- Sb + (R[, k] * e / v[k]) * U
      Ssd[, k] <- R[, k] * (e * e / v[k] - ok)
    }
    return(cbind(Sb, if (identical(sm$variances, "class_specific")) Ssd else
      rowSums(Ssd)))
  }
  if (inherits(sm, "distal_regression")) {
    B  <- p$betas
    Yf <- as.matrix(Y)
    y  <- .validate_distal_Y(Yf[, 1L], "distal_regression scores")
    if (is.null(y)) return(matrix(0, n, length(B)))
    ok <- !is.na(y)
    Z  <- cbind(1, complete_covariates(Yf[, -1L, drop = FALSE]))
    M1 <- dim(B)[2]; D <- dim(B)[3]
    S  <- matrix(0, n, length(B))
    for (k in seq_len(K)) {
      Pk <- pmax(pmin(distal_forward(Z, matrix(B[k, , ], M1, D)), 1 - 1e-15), 1e-15)
      Ek <- R[, k] * .qn_mnl_resid(Pk, y, ok)
      for (d in seq_len(D)) for (m in seq_len(M1))
        S[, ((d - 1L) * M1 + (m - 1L)) * K + k] <- Ek[, m] * Z[, d]
    }
    return(S)
  }
  if (inherits(sm, "distal_pooled")) {
    B  <- p$beta_pooled
    Yf <- as.matrix(Y)
    y  <- .validate_pooled_Y(Yf[, 1L], "distal_pooled scores")
    if (is.null(y)) return(matrix(0, n, length(B)))
    ok <- !is.na(y)
    Z  <- complete_covariates(Yf[, -1L, drop = FALSE])
    M1 <- nrow(B); Lc <- ncol(B)
    S  <- matrix(0, n, length(B))
    for (k in seq_len(K)) {
      U <- matrix(0, n, Lc)
      U[, k] <- 1
      if (Lc > K) U[, (K + 1L):Lc] <- Z
      Pk <- pmax(pmin(distal_forward(U, B), 1 - 1e-15), 1e-15)
      Ek <- R[, k] * .qn_mnl_resid(Pk, y, ok)
      S  <- S + Ek[, rep(seq_len(M1), Lc), drop = FALSE] *
        U[, rep(seq_len(Lc), each = M1), drop = FALSE]
    }
    return(S)
  }
  NULL
}

# The structural model's complete-data curvature at posteriors R held fixed,
# sum_i w_i sum_k R_ik d2 log f_k(y_i), in .qn_pack_sm()'s order: the
# derivative of the weighted score sum with R held. A nested model's blocks
# are additive, so it is block-diagonal. A class regression without a target
# takes the multinomial logit's own curvature, which does not depend on R
# (its rows sum to one): -sum_i w_i pi_ij (delta_jl - pi_il) z_i z_i'. A
# categorical outcome with pooled coefficients takes each class's logit
# curvature at weights w R_k (below). Every other block differences its own
# scores, at steps sized to its
# coordinates' errors where 1e-4 is too coarse (.fd_refine_steps()); a pass is
# that block's scores alone, with no E-step. NULL where a block has no scores.
.qn_sm_complete_hessian <- function(sm, Y, R, w) {
  if (inherits(sm, "nested")) {
    Hs <- Map(function(m, j) .qn_sm_complete_hessian(m, Y[, j, drop = FALSE], R, w),
              sm$models, .nested_sm_cols(sm))
    if (any(vapply(Hs, is.null, logical(1)))) return(NULL)
    lens <- vapply(Hs, nrow, integer(1))
    H <- matrix(0, sum(lens), sum(lens))
    at <- 0L
    for (b in seq_along(Hs)) {
      i <- at + seq_len(lens[b]); H[i, i] <- Hs[[b]]; at <- at + lens[b]
    }
    return(H)
  }
  K <- ncol(R)
  if (inherits(sm, "covariate")) {
    Zm <- complete_covariates(as.matrix(Y))
    if (isTRUE(sm$intercept)) Zm <- cbind(1, Zm)
    D  <- ncol(Zm)
    lay <- .covariate_layout(sm, K, D)
    if (lay$ref == K && !length(lay$fixed)) {
      P <- softmax_rows(Zm %*% t(sm$parameters$beta))
      H <- matrix(0, (K - 1L) * D, (K - 1L) * D)
      for (j in seq_len(K - 1L)) for (l in j:(K - 1L)) {
        c_jl <- w * P[, j] * (as.numeric(j == l) - P[, l])
        blk <- -crossprod(Zm * c_jl, Zm)
        ij <- (j - 1L) * D + seq_len(D); il <- (l - 1L) * D + seq_len(D)
        H[ij, il] <- blk; H[il, ij] <- t(blk)
      }
      return(H)
    }
  }
  # A categorical outcome with pooled coefficients: class k's own
  # multinomial logit on its design row U_k (the class's intercept column,
  # then the covariates), weighted by w R_k on the cases that have it,
  # -sum_i w_i R_ik P_ikm (delta_mm' - P_ikm') U_ikl U_ikl', at (m, l) =
  # (l - 1) M1 + m, as.vector()'s order of the M1 x Lc coefficients.
  if (inherits(sm, "distal_pooled") && !inherits(sm, "distal_continuous_pooled")) {
    B <- sm$parameters$beta_pooled
    M1 <- nrow(B); Lc <- ncol(B)
    H <- matrix(0, length(B), length(B))
    if (!length(B)) return(H)
    Yf <- as.matrix(Y)
    y  <- suppressWarnings(.validate_pooled_Y(Yf[, 1L]))
    if (is.null(y)) return(H)
    ok <- !is.na(y)
    Z  <- complete_covariates(Yf[, -1L, drop = FALSE])
    for (k in seq_len(K)) {
      U <- matrix(0, nrow(R), Lc)
      U[, k] <- 1
      if (Lc > K) U[, (K + 1L):Lc] <- Z
      Pk <- pmax(pmin(distal_forward(U, B), 1 - 1e-15), 1e-15)
      wk <- w * R[, k] * ok
      for (m in seq_len(M1)) for (mp in m:M1) {
        blk <- -crossprod(U * (wk * Pk[, m + 1L] *
                                 (as.numeric(m == mp) - Pk[, mp + 1L])), U)
        im  <- (seq_len(Lc) - 1L) * M1 + m
        imp <- (seq_len(Lc) - 1L) * M1 + mp
        H[im, imp] <- H[im, imp] + blk
        if (m != mp) H[imp, im] <- H[imp, im] + t(blk)
      }
    }
    return(H)
  }
  pk <- .qn_pack_sm(sm)
  if (is.null(pk)) return(NULL)
  v <- pk$par; p <- length(v)
  if (!p) return(matrix(0, 0, 0))
  S0 <- .qn_sm_scores(sm, Y, R)
  if (is.null(S0) || ncol(S0) != p) return(NULL)
  h  <- as.vector(.fd_refine_steps(1e-4 * pmax(1, abs(v)), colSums(w * S0^2)))
  gs <- function(x) colSums(w * .qn_sm_scores(.qn_unpack_sm(sm, x), Y, R))
  H  <- vapply(seq_len(p), function(j) {
    a <- v; a[j] <- a[j] + h[j]
    b <- v; b[j] <- b[j] - h[j]
    (gs(a) - gs(b)) / (2 * h[j])
  }, numeric(p))
  H <- matrix(H, p)
  (H + t(H)) / 2
}

# The observed information of a mixture whose class-specific log-density is a
# fixed matrix (the measurement model held at step 1) plus the structural
# model's, over the structural coordinates in .qn_pack_sm()'s order, in
# closed form at posteriors R (Louis, 1982):
#
#   H = sum_i w_i [ sum_k R_ik (d2 log f_ik + u_ik u_ik') - ubar_i ubar_i' ],
#
# u_ik the structural score of class k (the scores at a posterior putting the
# case in class k, K passes) and ubar_i = sum_k R_ik u_ik the case score.
# Returns the Hessian `H` (second derivatives of the log-likelihood), the
# per-class scores `U` and the case scores `S` (unweighted), or NULL where a
# block has no scores and the caller differences.
#
# Reference
#   Louis, T. A. (1982). Finding the observed information matrix when using
#     the EM algorithm. Journal of the Royal Statistical Society B, 44(2),
#     226-233.
.qn_frozen_sm_information <- function(sm, Y, R, w) {
  K <- ncol(R); n <- nrow(R)
  w <- rep_len(w, n)
  U <- lapply(seq_len(K), function(k) {
    Rk <- matrix(0, n, K); Rk[, k] <- 1
    .qn_sm_scores(sm, Y, Rk)
  })
  if (any(vapply(U, is.null, logical(1)))) return(NULL)
  Hc <- .qn_sm_complete_hessian(sm, Y, R, w)
  if (is.null(Hc) || nrow(Hc) != ncol(U[[1L]])) return(NULL)
  S <- 0; V <- 0
  for (k in seq_len(K)) {
    S <- S + R[, k] * U[[k]]
    V <- V + crossprod(sqrt(w * R[, k]) * U[[k]])
  }
  H <- Hc + V - crossprod(sqrt(w) * S)
  dimnames(S) <- NULL
  list(H = (H + t(H)) / 2, U = U, S = S)
}

# ------------------------------------------------------------------------------
# The whole fit
# ------------------------------------------------------------------------------

# Each case's joint log-density with each class, as .qn_mixture_problem()'s
# case_ll() sums it: the measurement model, the structural model, and the
# pooled class sizes unless the structural model supplies them.
.qn_mixture_logdens <- function(st, lay, X, Yp) {
  # A measurement model the finish holds (`frozen`) has the same log-density
  # at every point, built once (.qn_mixture_problem()).
  L <- lay$mm_ll %||% log_likelihood(st$mm, X)
  if (lay$has_sm) L <- L + log_likelihood(st$sm, Yp)
  if (!lay$sm_probs) L <- sweep(L, 2, log(pmax(st$weights, 1e-300)), "+")
  L
}

# The per-case log-likelihood and posteriors at `st`, from one pass.
.qn_mixture_estep <- function(st, lay, X, Yp) {
  L  <- .qn_mixture_logdens(st, lay, X, Yp)
  ll <- logsumexp(L, MARGIN = 1)
  list(ll = ll, R = exp(L - ll))
}

# The n x p score matrix in `lay`'s packed order, or NULL where a block has no
# scores. A block the finish holds fixed (`frozen`, the two-step estimator's
# measurement model) is never read, so it is filled with zeros rather than
# computed -- which also lets a two-step fit on a growth model finish
# analytically.
.qn_mixture_score_matrix <- function(st, lay, X, Yp, R) {
  frozen <- st$frozen
  zero <- function(nm) matrix(0, nrow(R), length(lay$idx[[nm]]))
  Smm <- if ("mm" %in% frozen) zero("mm") else .qn_mm_scores(st$mm, X, R)
  if (is.null(Smm)) return(NULL)
  parts <- list(Smm)
  if (!is.null(lay$idx$weights)) {
    K <- st$n_components
    parts <- c(parts, list(if ("weights" %in% frozen) zero("weights") else
      sweep(R[, -K, drop = FALSE], 2, st$weights[-K], "-")))
  }
  if (lay$has_sm) {
    Ssm <- .qn_sm_scores(st$sm, Yp, R)
    if (is.null(Ssm)) return(NULL)
    parts <- c(parts, list(Ssm))
  }
  S <- do.call(cbind, parts)
  if (ncol(S) != length(lay$par)) return(NULL)
  dimnames(S) <- NULL
  S
}

# Both at once, for callers that want the scores at one point.
.qn_mixture_scores <- function(st, lay, X, Yp) {
  e <- .qn_mixture_estep(st, lay, X, Yp)
  S <- .qn_mixture_score_matrix(st, lay, X, Yp, e$R)
  if (is.null(S)) NULL else list(ll = e$ll, S = S)
}

# ------------------------------------------------------------------------------
# The prior's gradient and curvature
# ------------------------------------------------------------------------------
#
# The finish climbs the penalised objective, so each iteration also needs the
# log-prior's gradient and, for the curvature, its diagonal (R/qn_finish.R).
# Differencing it costs 2p + 1 evaluations of the prior per iteration, and
# each evaluation recomputes the data marginals the prior is centred on: on a
# four-group model with p = 256 that was 93% of the finish once the scores
# were analytic (RECORDS.md, Part 56). Every prior here is a set of
# pseudo-observations at those marginals (.em_log_prior(), .qn_sm_prior()),
# so its gradient has the same "observed minus expected" form as the scores,
# with the marginal as the observation and alpha / K as the weight, and the
# marginals are computed once, when the finish starts. Same walk, same order,
# same NULL for anything not covered as the scores above; checked against
# central differences in tests/testthat/test-qn-mixture-scores.R.

# A flat sub-model's prior gradient and diagonal curvature over all its
# items, in .qn_pack_flat()'s order, from its marginals `mg` (`m` or `s2`, one
# entry per parameter column) and the stacked-update multiplier `scale`.
.qn_flat_prior_gh <- function(sub, mg, scale = 1) {
  fam <- .step1_family(sub)
  K   <- sub$n_components
  p   <- sub$parameters
  # The growth mixture has no measurement prior (.em_family_log_prior()); a
  # latent profile model with residual covariances carries the variance prior
  # on its covariance matrix (.sn_theta_prior_gh(), R/structured_normal.R).
  if (fam == "structured_normal") {
    np <- length(.qn_pack_sn(sub)$par)
    tp <- if (isTRUE(sub$theta_prior)) .sn_theta_prior_gh(sub, mg$s2)
    if (isTRUE(sub$theta_prior) && is.null(tp)) return(NULL)
    return(list(g = if (is.null(tp)) numeric(np) else scale * tp$g,
                h = if (is.null(tp)) numeric(np) else scale * diag(tp$H),
                item = rep(NA_integer_, np), part = rep("p", np)))
  }
  if (fam %in% c("bernoulli", "bernoulli_dif", "poisson", "gaussian_unit",
                 "gaussian_diag")) {
    E  <- switch(fam, poisson = p$rates, gaussian_unit = , gaussian_diag = p$means,
                 p$pis)
    J  <- ncol(E)
    kk <- rep(seq_len(K), J); jj <- rep(seq_len(J), each = K)
    ev <- E[cbind(kk, jj)]
    out <- switch(fam,
      bernoulli = , bernoulli_dif = {
        A <- scale * .bayes_alpha(sub, "categorical") / K
        list(g = A * (mg$m[jj] - ev), h = -A * ev * (1 - ev))
      },
      poisson = {
        # (A)[log lambda - lambda / m] on the log-rate scale.
        A <- scale * .bayes_alpha(sub, "poisson") / K
        w <- ifelse(mg$m[jj] > 0, A / pmax(mg$m[jj], 1e-300), 0)
        list(g = w * (mg$m[jj] - ev), h = -w * ev)
      },
      list(g = numeric(K * J), h = numeric(K * J)))
    out$item <- jj
    out$part <- rep(if (fam == "gaussian_diag") "mean" else "p", K * J)
    cg <- switch(fam, bernoulli = sub$constraints$grids$pis,
                 poisson = sub$constraints$grids$rates)
    if (!is.null(cg)) {
      # Onto the constrained coordinates, as the scores (R/constraints.R).
      it <- .constraints_slot_items(cg)
      return(list(g = .constraints_collapse(out$g, cg),
                  h = .constraints_collapse(out$h, cg, signed = FALSE),
                  item = it, part = rep("p", length(it))))
    }
    if (fam == "bernoulli_dif") {
      n_sl <- length(.dif_pack(sub)) - K * J
      out <- list(g = c(out$g, numeric(n_sl)), h = c(out$h, numeric(n_sl)),
                  item = c(jj, rep(NA_integer_, n_sl)),
                  part = c(out$part, rep("slope", n_sl)))
    }
    if (fam != "gaussian_diag") return(out)
    A  <- scale * .bayes_alpha(sub, "variances") / K
    r  <- mg$s2[jj] / p$covariances[cbind(kk, jj)]
    gs <- A * (r - 1); hs <- -2 * A * r
    cgs <- sub$constraints$grids
    if (!is.null(cgs)) {
      # Onto the constrained coordinates; a fixed variance carries no prior.
      im <- .constraints_slot_items(cgs$means)
      iv <- .constraints_slot_items(cgs$covariances)
      return(list(g = c(numeric(length(im)), .constraints_collapse(gs, cgs$covariances)),
                  h = c(numeric(length(im)),
                        .constraints_collapse(hs, cgs$covariances, signed = FALSE)),
                  item = c(im, iv),
                  part = c(rep("mean", length(im)), rep("var", length(iv)))))
    }
    vj <- jj
    if (isTRUE(sub$variances_equal)) {
      gs <- as.vector(rowsum(gs, jj)); hs <- as.vector(rowsum(hs, jj))
      vj <- seq_len(J)
    }
    return(list(g = c(out$g, gs), h = c(out$h, hs), item = c(jj, vj),
                part = c(out$part, rep("var", length(vj)))))
  }
  # Zero-inflated Poisson and negative binomial items carry the Poisson
  # model's prior on their rates (.em_flat_family_log_prior()) and none on
  # the inflation or the dispersion, which follow the rates in the packing.
  if (fam %in% c("zip", "negbin")) {
    pois <- sub
    class(pois) <- c("poisson", "model")
    out <- .qn_flat_prior_gh(pois, mg, scale)
    g2  <- if (fam == "zip") sub$constraints$grids$inflation
    n2  <- if (fam == "negbin") ncol(p$rates) else g2$n_slot %||% length(p$inflation)
    it2 <- if (fam == "negbin") seq_len(n2) else if (is.null(g2))
      rep(seq_len(ncol(p$rates)), each = K) else .constraints_slot_items(g2)
    return(list(g = c(out$g, numeric(n2)), h = c(out$h, numeric(n2)),
                item = c(out$item, it2), part = c(out$part, rep("p", n2))))
  }
  if (fam == "ordinal_dif") return(.qn_ordinal_dif_prior_gh(sub, mg$m, scale))
  if (fam == "located") return(.loc_prior_gh(sub, mg, scale))
  if (fam == "cat_assoc") {
    if (is.null(mg$centre)) return(NULL)
    out <- .ca_prior_gh(sub, mg$centre, scale)
    return(c(out, list(item = rep(NA_integer_, length(out$g)),
                       part = rep("p", length(out$g)))))
  }
  if (fam %in% c("multinoulli", "ordinal")) {
    A <- scale * .bayes_alpha(sub, "categorical") / K
    if (!is.null(sub$constraints)) {
      cs <- .constraints_cat_prior_gh(sub, mg$m, A)
      if (!length(.oc_items(sub))) return(cs)
      ts <- .oc_prior_gh(sub, mg$m, A)
      return(list(g = c(cs$g, ts$g), h = c(cs$h, ts$h), item = c(cs$item, ts$item),
                  part = c(cs$part, ts$part)))
    }
    J <- if (fam == "ordinal") length(sub$cats) else .step1_n_items(sub)
    g <- h <- numeric(0); item <- integer(0)
    for (j in seq_len(J)) {
      cj  <- .qn_cat_cols(sub, j)
      mj  <- mg$m[cj]
      Mj  <- sum(mj)
      Pj  <- p$pis[, cj, drop = FALSE]
      ref <- .qn_ref(pmax(Pj, 1e-12))
      for (m in seq_len(length(cj) - 1L)) for (k in seq_len(K)) {
        cat_m <- seq_along(cj)[-ref[k]][m]
        pk <- Pj[k, cat_m]
        g  <- c(g, A * (mj[cat_m] - pk * Mj))
        h  <- c(h, -A * Mj * pk * (1 - pk))
      }
      item <- c(item, rep(j, K * (length(cj) - 1L)))
    }
    return(list(g = g, h = h, item = item, part = rep("p", length(item))))
  }
  NULL
}

# Ordinal items with covariate effects, in .ordinal_dif_pack()'s order. The
# prior is the ordinal one priced at z = 0 (R/ordinal_dif.R), A sum_c m_c
# log P_kc per class with A = alpha / K, so the slopes carry none of it. With
# F_s = plogis(eta_s), f_s = F_s (1 - F_s) and I_cs = 1[c = s + 1] - 1[c = s],
# its derivatives in eta are g_s = A sum_c m_c f_s I_cs / P_c and
# H_st = A sum_c m_c (1[s = t] f_s (1 - 2 F_s) I_cs / P_c - f_s f_t I_cs I_ct / P_c^2).
# The first threshold moves every eta_s by 1; the log gap u_s (s >= 2) moves
# eta_t, t >= s, by -exp(u_s), whose second derivative is the same -exp(u_s);
# the chain rule gives the gradient and the diagonal curvature.
.qn_ordinal_dif_prior_gh <- function(sub, m, scale = 1) {
  K    <- sub$n_components
  cats <- sub$cats
  A    <- scale * .bayes_alpha(sub, "categorical") / K
  th   <- .ordinal_theta_from_pis(sub$parameters$pis, cats)
  g <- h <- numeric(length(th))
  item <- integer(length(th))
  for (j in seq_along(cats)) {
    S  <- cats[j]
    ms <- S - 1L
    tc <- .ordinal_theta_cols(cats, j)
    mj <- m[.ordinal_item_cols(sub, j)]
    Ic <- outer(seq_len(S), seq_len(ms), function(c, s) (c == s + 1L) - (c == s))
    for (k in seq_len(K)) {
      u   <- th[k, tc]
      eta <- cumsum(c(u[1L], -exp(u[-1L])))
      Fs  <- stats::plogis(eta)
      fs  <- Fs * (1 - Fs)
      P   <- pmax(c(1, Fs) - c(Fs, 0), 1e-300)
      ge  <- A * fs * colSums(mj * Ic / P)
      He  <- -A * crossprod(sqrt(mj) * Ic / P) * outer(fs, fs)
      diag(He) <- diag(He) + A * fs * (1 - 2 * Fs) * colSums(mj * Ic / P)
      at  <- (tc - 1L) * K + k
      g[at[1L]] <- sum(ge); h[at[1L]] <- sum(He)
      for (s in seq_len(ms)[-1L]) {
        up <- s:ms
        e  <- exp(u[s])
        g[at[s]] <- -e * sum(ge[up])
        h[at[s]] <- e^2 * sum(He[up, up]) - e * sum(ge[up])
      }
      item[at] <- j
    }
  }
  n_sl <- length(.ordinal_dif_pack(sub)) - length(th)
  list(g = c(g, numeric(n_sl)), h = c(h, numeric(n_sl)),
       item = c(item, rep(NA_integer_, n_sl)),
       part = c(rep("p", length(th)), rep("slope", n_sl)))
}

# The marginals a block's prior term is centred on, computed as
# .em_flat_family_log_prior_items() computes them (every item at once: each
# marginal is a function of its own column only).
# `n_stack` occasions stacked in `Xv` price their variances on each occasion's
# own data (.marginal_var_stacked(), R/gaussian.R), as the M-step does.
.qn_prior_marg_items <- function(sub, Xv, wt, n_stack = 1L) {
  switch(class(sub)[1],
    bernoulli = list(m = .em_col_marginal(Xv, wt)),
    bernoulli_nan = , bernoulli_dif = list(m = .em_col_marginal_valid(Xv, wt)),
    multinoulli = , multinoulli_nan = list(m = .em_onehot_marginal(
      Xv, one_hot(Xv, sub$max_val), wt,
      function(j) ((j - 1L) * sub$max_val + 1L):(j * sub$max_val))),
    ordinal = , ordinal_nan = , ordinal_dif = list(m = .em_onehot_marginal(
      Xv, one_hot_ragged(Xv, sub$cats), wt,
      function(j) .ordinal_item_cols(sub, j))),
    # A negative binomial item's rates carry the Poisson prior.
    poisson = , poisson_nan = , negbin = , negbin_nan = {
      m <- .em_col_marginal_valid(Xv, wt)
      m[!is.finite(m)] <- 0
      list(m = m)
    },
    gaussian_diag = , gaussian_diag_nan = list(s2 = .marginal_var_stacked(Xv, wt, n_stack)),
    gaussian_unit = , gaussian_unit_nan = list(),
    NULL)
}

.qn_gh_cols <- function(x, sel)
  list(g = x$g[sel], h = x$h[sel], item = x$item[sel], part = x$part[sel])
.qn_gh_join <- function(xs)
  list(g = unlist(lapply(xs, `[[`, "g")), h = unlist(lapply(xs, `[[`, "h")))

# The prior on a model with classes tied for some cells only, in
# .qn_pack_blocks_cells()'s coordinates. Each block's full term, a cell whose
# group ties it whole centred on the marginal of the group's occasions
# stacked; folding the group's |grp| copies then gives the |grp|-scaled pooled
# term .em_blocks_family_log_prior() prices (an item held equal at every
# occasion is the group of all of them, so the same).
.qn_blocks_cells_prior_builder <- function(mm, X, wt) {
  J   <- mm$n_items
  Bn  <- mm$n_blocks
  map <- .blocks_cell_map(mm)
  if (is.null(map)) return(NULL)
  Xb  <- lapply(seq_len(Bn), function(b)
    .strip_block_prefix(X[, .time_block_cols(b, J), drop = FALSE]))
  mg  <- lapply(seq_len(Bn), function(b) .qn_prior_marg_items(mm$models[[b]], Xb[[b]], wt))
  if (any(vapply(mg, is.null, logical(1)))) return(NULL)
  cen  <- .blocks_cell_prior_sets(mm)
  sets <- unique(stats::na.omit(unlist(cen)))
  mp   <- lapply(stats::setNames(sets, sets), function(key) {
    bb <- as.integer(strsplit(key, ",", fixed = TRUE)[[1L]])
    .qn_prior_marg_items(mm$models[[bb[1L]]], do.call(rbind, Xb[bb]),
                         if (is.null(wt)) NULL else rep(wt, length(bb)),
                         n_stack = length(bb))
  })
  function(mm) {
    g <- h <- vector("list", Bn)
    for (b in seq_len(Bn)) {
      own <- .qn_flat_prior_gh(mm$models[[b]], mg[[b]])
      if (is.null(own) || length(own$g) != length(cen[[b]])) return(NULL)
      for (key in unique(stats::na.omit(cen[[b]]))) {
        sel <- which(cen[[b]] == key)
        pl  <- .qn_flat_prior_gh(mm$models[[b]], mp[[key]])
        own$g[sel] <- pl$g[sel]
        own$h[sel] <- pl$h[sel]
      }
      g[[b]] <- own$g
      h[[b]] <- own$h
    }
    g <- unlist(g); h <- unlist(h)
    if (length(g) != length(map$rep)) return(NULL)
    list(g = as.vector(rowsum(g, map$rep, reorder = TRUE)),
         h = as.vector(rowsum(h, map$rep, reorder = TRUE)))
  }
}

# The measurement prior's builder: marginals now, a function of the model
# later. Mirrors .em_family_log_prior(): per sub-model for `nested`; for
# `blocks`, a free item's term per block on that block's data and an item held
# equal across blocks one pooled term on block one's parameters, or, under
# `invariant_params`, every block's full term with the shared parts summed.
.qn_mm_prior_builder <- function(mm, X, wt, marginals) {
  # Mixture regression prices its prior from the long rows it carries
  # (.mr_prior_gh(), R/mixture_regression.R).
  if (inherits(mm, "mixreg")) return(.mr_prior_gh)
  if (inherits(mm, "blocks")) {
    J  <- mm$n_items
    Bn <- mm$n_blocks
    # Residual covariances (R/lta_covariances.R): the matrix prior of each
    # packed occasion model, centred where its M-step centres it.
    if (inherits(mm$models[[1L]], "structured_normal")) {
      bs <- .qn_sn_blocks(mm)
      s2 <- lapply(bs, function(b) mm$models[[b]]$theta_prior_s2 %||%
        .marginal_var(.strip_block_prefix(X[, .time_block_cols(b, J),
                                            drop = FALSE]), wt))
      return(function(mm) {
        parts <- lapply(seq_along(bs), function(i) {
          m  <- mm$models[[bs[i]]]
          tp <- .sn_theta_prior_gh(m, s2[[i]])
          np <- length(.qn_pack_sn(m)$par)
          if (is.null(tp)) list(g = numeric(np), h = numeric(np)) else
            list(g = tp$g, h = diag(tp$H))
        })
        list(g = unlist(lapply(parts, `[[`, "g")),
             h = unlist(lapply(parts, `[[`, "h")))
      })
    }
    if (any(vapply(mm$models, inherits, logical(1), "nested"))) return(NULL)
    if (length(mm$status_groups)) return(.qn_blocks_cells_prior_builder(mm, X, wt))
    ip     <- mm$invariant_params
    inv    <- mm$invariant_items
    pooled <- !length(ip) && .em_group_pooled_prior(mm)
    if (pooled || (!length(ip) && length(inv)))
      mg_pool <- .qn_prior_marg_items(mm$models[[1L]],
                                      .strip_block_prefix(.stack_blocks(X, J, Bn)),
                                      if (is.null(wt)) NULL else rep(wt, Bn),
                                      n_stack = if (!pooled &&
                                        inherits(mm, "time_blocks")) Bn else 1L)
    mg <- if (pooled) rep(list(mg_pool), Bn) else
      lapply(seq_len(Bn), function(b) .qn_prior_marg_items(mm$models[[b]],
        .strip_block_prefix(X[, .time_block_cols(b, J), drop = FALSE]), wt))
    if (any(vapply(mg, is.null, logical(1)))) return(NULL)
    if (!length(ip) && length(inv))
      scale <- if (inherits(mm, "time_blocks")) Bn else 1L
    # A free item on group blocks: 1 / Bn of its prior in each group, centred
    # on the pooled marginal (.em_blocks_family_log_prior(), R/em_core.R).
    free_scale <- if (pooled) 1 / Bn else 1
    return(function(mm) {
      gb <- lapply(seq_len(Bn), function(b)
        .qn_flat_prior_gh(mm$models[[b]], mg[[b]], free_scale))
      if (any(vapply(gb, is.null, logical(1)))) return(NULL)
      if (length(ip)) {
        shared <- c(mean = "means" %in% ip, var = "covariances" %in% ip, p = FALSE)
        one <- gb[[1L]]
        for (b in seq_len(Bn)[-1L]) for (pt in c("mean", "var")[shared[1:2]]) {
          sel <- one$part == pt
          one$g[sel] <- one$g[sel] + gb[[b]]$g[gb[[b]]$part == pt]
          one$h[sel] <- one$h[sel] + gb[[b]]$h[gb[[b]]$part == pt]
        }
        gb[[1L]] <- one
        return(.qn_gh_join(lapply(seq_len(Bn), function(b)
          .qn_gh_cols(gb[[b]], b == 1L | !shared[gb[[b]]$part]))))
      }
      if (length(inv)) {
        pool <- .qn_flat_prior_gh(mm$models[[1L]], mg_pool, scale)
        sel  <- gb[[1L]]$item %in% inv
        gb[[1L]]$g[sel] <- pool$g[sel]
        gb[[1L]]$h[sel] <- pool$h[sel]
      }
      .qn_gh_join(c(list(gb[[1L]]), lapply(gb[-1L], function(s)
        .qn_gh_cols(s, !s$item %in% inv))))
    })
  }
  if (inherits(mm, "nested")) {
    at <- 0L
    mg <- list()
    for (nm in names(mm$models)) {
      nj <- mm$columns_per_model[[nm]]
      mg[[nm]] <- .em_prior_marginals(list(mm = mm$models[[nm]], sample_weights = wt),
                                      X[, at + seq_len(nj), drop = FALSE])
      at <- at + nj
    }
    return(function(mm) {
      parts <- lapply(names(mm$models), function(nm)
        .qn_flat_prior_gh(mm$models[[nm]], mg[[nm]]))
      if (any(vapply(parts, is.null, logical(1)))) return(NULL)
      .qn_gh_join(parts)
    })
  }
  marginals <- marginals %||% .qn_prior_marg_items(mm, X, wt)
  if (is.null(marginals)) return(NULL)
  function(mm) {
    out <- .qn_flat_prior_gh(mm, marginals)
    if (is.null(out)) NULL else out[c("g", "h")]
  }
}

# The structural prior's gradient and curvature: .qn_sm_prior()'s four
# terms. Every other structural model has no prior.
.qn_sm_prior_builder <- function(sm, Y, w = NULL) {
  K <- sm$n_components
  zeros <- function(sm) {
    n <- length(.qn_pack_sm(sm)$par)
    list(g = numeric(n), h = numeric(n))
  }
  if (inherits(sm, "nested")) {
    fs <- Map(function(m, j) .qn_sm_prior_builder(m, Y[, j, drop = FALSE], w),
              sm$models, .nested_sm_cols(sm))
    return(function(sm) .qn_gh_join(lapply(seq_along(fs), function(i)
      fs[[i]](sm$models[[i]]))))
  }
  if (inherits(sm, "covariate")) {
    a <- .bayes_alpha(sm, "latent")
    if (!(a > 0)) return(zeros)
    Z  <- complete_covariates(as.matrix(Y))
    # Cases listwise deleted for a missing predictor (weight zero) place no
    # prior row, as in .fit_mnl().
    if (!is.null(w) && any(w <= 0)) Z <- Z[w > 0, , drop = FALSE]
    Zm <- unique(if (isTRUE(sm$intercept)) cbind(1, Z) else Z)
    wt <- a / (K * nrow(Zm))
    return(function(sm) {
      P <- softmax_rows(Zm %*% t(sm$parameters$beta))
      lay <- .covariate_layout(sm, K, ncol(Zm))
      if (lay$ref != K || length(lay$fixed))
        return(list(g = wt * as.vector(crossprod(Zm, 1 - K * P))[lay$keep],
                    h = -wt * K * as.vector(crossprod(Zm^2, P * (1 - P)))[lay$keep]))
      list(g = wt * as.vector(crossprod(Zm, 1 - K * P)[, -K, drop = FALSE]),
           h = -wt * K * as.vector(crossprod(Zm^2, P * (1 - P))[, -K, drop = FALSE]))
    })
  }
  if (inherits(sm, "group_prevalence")) {
    a <- .bayes_alpha(sm, "latent")
    if (!(a > 0)) return(zeros)
    G  <- sm$n_groups
    wt <- a / (K * G)
    return(function(sm) {
      gm <- sm$parameters$gamma
      S  <- sm$frozen
      if (!is.null(sm$fixed)) {
        g <- h <- numeric(0)
        for (q in seq_len(G)) {
          F <- .gp_free(sm, q)
          if (length(F) < 2L) next
          qq <- gm[q, F[-length(F)]] / sum(gm[q, F])
          g <- c(g, wt * (1 - length(F) * qq))
          h <- c(h, -wt * length(F) * qq * (1 - qq))
        }
        return(list(g = g, h = h))
      }
      if (length(S) == K) {
        q <- gm[1L, -K]
        return(list(g = wt * G * (1 - K * q), h = -wt * G * K * q * (1 - q)))
      }
      if (!length(S)) {
        q <- as.vector(t(gm[, -K, drop = FALSE]))
        return(list(g = wt * (1 - K * q), h = -wt * K * q * (1 - q)))
      }
      F <- setdiff(seq_len(K), S)
      s <- gm[1L, S]
      g <- wt * G * (1 - K * s); h <- -wt * G * K * s * (1 - s)
      if (length(F) > 1L) {
        q <- as.vector(t(gm[, F[-length(F)], drop = FALSE] / (1 - sum(s))))
        g <- c(g, wt * (1 - length(F) * q))
        h <- c(h, -wt * length(F) * q * (1 - q))
      }
      list(g = g, h = h)
    })
  }
  if (inherits(sm, c("distal_pooled", "distal_regression"))) {
    s <- .distal_cat_prior_setup(sm, Y, w)
    if (is.null(s)) return(zeros)
    return(function(sm) {
      d <- .distal_cat_prior_derivs(sm, s, hessian = FALSE)
      list(g = d$g, h = d$h)
    })
  }
  # A continuous outcome's variance prior over .qn_pack_sm()'s (means, log
  # SDs s = log(v) / 2): -(a/2K)(log v + s^2/v) has gradient -(a/K)(1 - s^2/v)
  # and curvature -(2a/K) s^2/v in s, summed over the classes when the
  # variance is shared. The means carry none; nor, with covariates
  # (distal_continuous_pooled), do the coefficients ahead of the log SDs.
  pooled <- inherits(sm, "distal_continuous_pooled")
  if ((inherits(sm, "distal_continuous") && NCOL(Y) == 1L) || pooled) {
    a <- .bayes_alpha(sm, "variances")
    if (!(a > 0)) return(zeros)
    s2 <- .distal_prior_s2(Y, w)
    return(function(sm) {
      v  <- sm$parameters$covariances[, 1L]
      eq <- if (pooled) !identical(sm$variances, "class_specific") else
        identical(sm$variances, "equal")
      if (eq) v <- v[1L]
      ak <- if (eq) a else a / K
      lead <- if (pooled) length(sm$parameters$beta_pooled) else K
      list(g = c(numeric(lead), -ak * (1 - s2 / v)),
           h = c(numeric(lead), -2 * ak * s2 / v))
    })
  }
  zeros
}

# The whole objective's prior as a function of the model: its gradient and
# diagonal curvature in `lay`'s packed order, or NULL where some block is not
# covered, and the finish then differences the prior as before.
.qn_mixture_prior_grad <- function(model_state, lay, X, Y, wt, mm_fd = NULL) {
  w    <- model_state$sample_weights
  marg <- tryCatch(.em_prior_marginals(model_state, X), error = function(e) NULL)
  mmf  <- .qn_mm_prior_builder(model_state$mm, X, w, marg)
  # `mm_fd(par)`, where given, is the emission's own term differenced over its
  # coordinates, for an emission with no analytic prior gradient.
  if (is.null(mmf) && is.null(mm_fd)) return(NULL)
  smf  <- if (lay$has_sm) .qn_sm_prior_builder(model_state$sm, Y, wt)
  function(st, par = NULL) {
    g_mm <- if (!is.null(mmf)) mmf(st$mm)
    if (is.null(g_mm) && !is.null(mm_fd) && !is.null(par)) g_mm <- mm_fd(par)
    parts <- list(g_mm)
    if (is.null(parts[[1L]])) return(NULL)
    if (!is.null(lay$idx$weights)) {
      K <- st$n_components
      a <- .bayes_alpha(st$mm, "latent")
      q <- st$weights[-K]
      parts <- c(parts, list(if (a > 0) list(g = a / K - a * q, h = -a * q * (1 - q))
                             else list(g = numeric(K - 1L), h = numeric(K - 1L))))
    }
    if (lay$has_sm) {
      s <- smf(st$sm)
      if (is.null(s)) return(NULL)
      parts <- c(parts, list(s))
    }
    out <- .qn_gh_join(parts)
    if (length(out$g) != length(lay$par)) return(NULL)
    out
  }
}
