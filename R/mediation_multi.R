# ==============================================================================
# S3 Mediation block with several mediators: class -> M_1..M_P -> distal Y's
# ==============================================================================
#
# The several-mediator form of R/mediation_path.R. Within class k, for a case
# with covariates z,
#
#   M   = a_k + G'z + e_M,                        e_M ~ N(0, Sm)   (P x P)
#   Y_j = c_jk + b_j(k)'M + d_j'z + e_j,          (e_1..e_D) ~ N(0, Psi),
#
# Sm and Psi shared by the classes, b_j(k) either one vector of slopes
# (`mediator_slopes = "pooled"`) or one per class. The mediators' residuals
# are freely correlated, so this one model is both the "parallel" model
# (M1 WITH M2) and the "serial" one (M2 regressed on M1, M3 on M1 and M2, ...):
# a regression of each mediator on the earlier ones is a reparameterisation of
# the same multivariate normal, with the same maximum and the same fit. Which
# reading is wanted only changes how mediation_effects() splits the indirect
# effect into paths.
#
# The block's density is the joint normal of (M, Y) the equations imply,
#
#   mean (mu_M, c_k + B_k mu_M + D'z),  mu_M = a_k + G'z,
#   cov  [Sm, Sm B_k'; B_k Sm, B_k Sm B_k' + Psi],
#
# and a case contributes the density of whichever entries it has (full-
# information ML). The M-step is two weighted multivariate regressions on the
# expected sufficient statistics given what was observed (Dempster, Laird &
# Rubin, 1977; Little & Rubin, 2002), exact when everything is observed.
#
# Data columns, in order: M_1..M_P, Y_1..Y_D, then the covariates z.
# ==============================================================================

.mm_dims <- function(m, X) {
  D <- m$n_outcomes; P <- m$n_mediators
  list(D = D, P = P, K = m$n_components, dep = seq_len(P + D),
       q = ncol(X) - P - D)
}

.mm_split <- function(m, X) {
  d <- .mm_dims(m, X)
  X <- as.matrix(X)
  Z <- if (d$q > 0L) complete_covariates(X[, -d$dep, drop = FALSE])
       else matrix(0, nrow(X), 0L)
  list(V = X[, d$dep, drop = FALSE], Z = Z, d = d)
}

# Class k's outcome-on-mediator slopes as a D x P matrix.
.mm_Bk <- function(p, k) matrix(p$b[k, , ], dim(p$b)[2L], dim(p$b)[3L])

# Class-k implied mean (n x (P+D)) and covariance ((P+D) x (P+D)). `Z1` is
# cbind(1, Z); the mean is one product of it with the class's coefficients:
# mu_M = [1, z] [a_k; G], mu_Y = mu_M B' + [1, z] [c_k; D].
.mm_moments <- function(p, Z, k, Z1 = cbind(1, Z)) {
  B  <- .mm_Bk(p, k)
  CM <- rbind(p$A[k, ], p$G)
  SB <- p$Sm %*% t(B)
  S  <- rbind(cbind(p$Sm, SB), cbind(t(SB), B %*% SB + p$Psi))
  list(mean = Z1 %*% cbind(CM, CM %*% t(B) + rbind(p$cint[k, ], p$dz)), cov = S)
}

#' @exportS3Method
init_params.mediation_multi <- function(model_state, X, resp, ...) {
  s <- .mm_split(model_state, X); d <- s$d
  K <- d$K; D <- d$D; P <- d$P; q <- d$q
  mv <- colMeans(s$V, na.rm = TRUE)
  vv <- apply(s$V, 2, stats::var, na.rm = TRUE)
  model_state$parameters <- list(
    A = matrix(mv[seq_len(P)], K, P, byrow = TRUE), G = matrix(0, q, P),
    Sm = diag(vv[seq_len(P)], P),
    cint = matrix(mv[P + seq_len(D)], K, D, byrow = TRUE),
    b = array(0, c(K, D, P)), dz = matrix(0, q, D),
    Psi = diag(vv[P + seq_len(D)], D))
  model_state
}

#' @exportS3Method
log_likelihood.mediation_multi <- function(model_state, X, ...) {
  s <- .mm_split(model_state, X); d <- s$d
  p <- model_state$parameters
  out <- matrix(0, nrow(s$V), d$K)
  pats <- .mp_patterns(s$V)
  Z1 <- cbind(1, s$Z)
  for (k in seq_len(d$K)) {
    mo <- .mm_moments(p, s$Z, k, Z1)
    for (pt in pats) {
      o <- pt$o
      if (!length(o)) next
      r <- pt$rows
      R <- tryCatch(chol(mo$cov[o, o, drop = FALSE]), error = function(e) NULL)
      if (is.null(R)) { out[r, k] <- -1e300; next }
      E <- s$V[r, o, drop = FALSE] - mo$mean[r, o, drop = FALSE]
      Q <- backsolve(R, t(E), transpose = TRUE)
      out[r, k] <- -0.5 * colSums(Q^2) - sum(log(diag(R))) -
        0.5 * length(o) * log(2 * pi)
    }
  }
  out
}

#' @exportS3Method
m_step.mediation_multi <- function(model_state, X, resp, weights = NULL, ...) {
  s <- .mm_split(model_state, X); d <- s$d
  K <- d$K; D <- d$D; P <- d$P; q <- d$q; n <- nrow(s$V)
  p <- model_state$parameters
  W <- if (is.null(weights)) resp else resp * weights
  pats <- .mp_patterns(s$V)
  any_miss <- anyNA(s$V)
  cs <- identical(model_state$mediator_slopes, "class_specific")
  iM <- seq_len(P); iY <- P + seq_len(D)
  # Outcome design: class dummies, the mediators (pooled: P columns; class-
  # specific: column K + (p - 1) K + k for mediator p in class k), then z.
  nbm <- if (cs) K * P else P
  jcol <- function(k, pp) K + if (cs) (pp - 1L) * K + k else pp
  pm <- K + q; pu <- K + nbm + q
  AM <- matrix(0, pm, pm); BM <- matrix(0, pm, P)
  AU <- matrix(0, pu, pu); BU <- matrix(0, pu, D)
  SyyW <- matrix(0, D, D); SmmW <- matrix(0, P, P); sw <- 0
  ex <- vector("list", K)
  Z1 <- cbind(1, s$Z)
  for (k in seq_len(K)) {
    wk <- W[, k]
    ex[[k]] <- if (any_miss)
      .mp_expect(p, s$V, s$Z, k, pats, mo = .mm_moments(p, s$Z, k, Z1))
      else list(EV = s$V, CV = NULL)
    EV <- ex[[k]]$EV
    em <- EV[, iM, drop = FALSE]; ey <- EV[, iY, drop = FALSE]
    dk <- matrix(rep(diag(K)[k, ], each = n), n, K)
    xm <- cbind(dk, s$Z)
    AM <- AM + crossprod(xm, xm * wk)
    BM <- BM + crossprod(xm, em * wk)
    SmmW <- SmmW + crossprod(em, em * wk)
    mcol <- matrix(0, n, nbm)
    for (pp in seq_len(P)) mcol[, jcol(k, pp) - K] <- em[, pp]
    U <- cbind(dk, mcol, s$Z)
    AU <- AU + crossprod(U, U * wk)
    BU <- BU + crossprod(U, ey * wk)
    SyyW <- SyyW + crossprod(ey, ey * wk)
    if (any_miss) {
      CV <- ex[[k]]$CV
      cw <- function(a, b) sum(wk * CV[, a, b])
      for (u in seq_len(P)) for (v in seq_len(P)) {
        c_uv <- cw(u, v)
        SmmW[u, v] <- SmmW[u, v] + c_uv
        AU[jcol(k, u), jcol(k, v)] <- AU[jcol(k, u), jcol(k, v)] + c_uv
      }
      for (u in seq_len(P)) for (j in seq_len(D))
        BU[jcol(k, u), j] <- BU[jcol(k, u), j] + cw(u, P + j)
      for (a in seq_len(D)) for (b in seq_len(D))
        SyyW[a, b] <- SyyW[a, b] + cw(P + a, P + b)
    }
    sw <- sw + sum(wk)
  }
  solve_safe <- function(A, B) tryCatch(solve(A, B), error = function(e) pinv(A) %*% B)
  bm <- unname(solve_safe(AM, BM))                 # (K + q) x P
  bu <- unname(solve_safe(AU, BU))                 # (K + nbm + q) x D
  psd <- function(S, d) {
    S <- (S + t(S)) / 2
    ev <- eigen(S, symmetric = TRUE)
    if (min(ev$values) < 1e-8)
      S <- ev$vectors %*% diag(pmax(ev$values, 1e-8), d) %*% t(ev$vectors)
    S
  }
  # Residual (co)variances at the new coefficients, from the same expected
  # sufficient statistics: E[(v - X beta)(v - X beta)'] summed with weights.
  Sm  <- psd((SmmW - crossprod(bm, BM) - crossprod(BM, bm) +
                crossprod(bm, AM %*% bm)) / sw, P)
  Psi <- psd((SyyW - crossprod(bu, BU) - crossprod(BU, bu) +
                crossprod(bu, AU %*% bu)) / sw, D)

  p$A  <- bm[seq_len(K), , drop = FALSE]
  p$G  <- bm[K + seq_len(q), , drop = FALSE]
  p$Sm <- Sm
  p$cint <- bu[seq_len(K), , drop = FALSE]
  b <- array(0, c(K, D, P))
  for (k in seq_len(K)) for (pp in seq_len(P)) b[k, , pp] <- bu[jcol(k, pp), ]
  p$b  <- b
  p$dz <- bu[K + nbm + seq_len(q), , drop = FALSE]
  p$Psi <- Psi
  model_state$parameters <- p
  model_state
}

# Exact first derivatives of the block's per-case, per-class log-density with
# respect to .mm_pack()'s parameters (n x K x p, or their W-weighted sum).
# For the observed entries o of a case, with residual r = x_o - mu_o and
# P = S_oo^{-1}: dl/dmu_o = P r = alpha, dl/dS_oo = (alpha alpha' - P) / 2 =
# Gamma (zero where not observed). Through mu_M = a_k + G'z, mu_Y = c_k +
# B mu_M + D'z and S = [Sm, Sm B'; B Sm, B Sm B' + Psi]:
#   dl/dmu_M = alpha_M + B' alpha_Y
#   dl/dB    = alpha_Y mu_M' + 2 (Gamma_YM Sm + Gamma_YY B Sm)
#   dl/dSm   = Gamma_MM + Gamma_MY B + B' Gamma_YM + B' Gamma_YY B
#   dl/dPsi  = Gamma_YY      (off-diagonal entries counted twice)
.mm_grad <- function(m, X, prep = NULL, W = NULL) {
  if (is.null(prep)) prep <- .mm_prep(m, X)
  s <- prep$s; d <- s$d; pats <- prep$pats
  p <- m$parameters
  K <- d$K; D <- d$D; P <- d$P; q <- d$q; n <- nrow(s$V); Pt <- P + D
  cs <- identical(m$mediator_slopes, "class_specific")
  nb <- if (cs) K else 1L
  # positions in the packed vector
  ia <- ig <- vector("list", P); off <- 0L
  for (pp in seq_len(P)) {
    ia[[pp]] <- off + seq_len(K); ig[[pp]] <- off + K + seq_len(q); off <- off + K + q
  }
  ic <- id <- vector("list", D); ib <- vector("list", D)
  for (j in seq_len(D)) {
    ic[[j]] <- off + seq_len(K); off <- off + K
    ib[[j]] <- lapply(seq_len(P), function(pp) off + (pp - 1L) * nb + seq_len(nb))
    off <- off + P * nb
    id[[j]] <- off + seq_len(q); off <- off + q
  }
  ism <- matrix(0L, P, P)
  for (cc in seq_len(P)) for (rr in cc:P) { off <- off + 1L; ism[rr, cc] <- ism[cc, rr] <- off }
  ipsi <- matrix(0L, D, D)
  for (cc in seq_len(D)) for (rr in cc:D) { off <- off + 1L; ipsi[rr, cc] <- ipsi[cc, rr] <- off }
  npar <- off
  if (!is.null(W)) {
    # Only sum_ik W_ik dl_ik/dtheta is wanted. Gamma enters linearly through
    # fixed matrices, so its weighted sum is formed once per class,
    # sum_i w_i Gamma_i = (sum_i w_i alpha_i alpha_i' - sum_i w_i P_i) / 2,
    # and every covariance derivative is a small matrix product of it.
    G <- numeric(npar)
    for (k in seq_len(K)) {
      wk <- W[, k]
      mo <- .mm_moments(p, s$Z, k, prep$Z1)
      al <- matrix(0, n, Pt); GW <- matrix(0, Pt, Pt)
      for (pt in pats) {
        o <- pt$o; if (!length(o)) next
        r <- pt$rows
        Pm <- chol2inv(chol(mo$cov[o, o, drop = FALSE]))
        al[r, o] <- (s$V[r, o, drop = FALSE] - mo$mean[r, o, drop = FALSE]) %*% Pm
        GW[o, o] <- GW[o, o] - sum(wk[r]) * Pm
      }
      B <- .mm_Bk(p, k)
      iM <- seq_len(P); iY <- P + seq_len(D)
      # The weighted sums [1, z]' (w alpha), mu_M' (w alpha_Y), alpha' (w alpha).
      # The mediators' mean gradient is alpha_M + B' alpha_Y, so its sums are
      # those of alpha mapped through B.
      aw <- al * wk
      GW <- 0.5 * (GW + crossprod(al, aw))
      Sa  <- crossprod(prep$Z1, aw)                           # (1 + q) x Pt
      SmY <- crossprod(mo$mean[, iM, drop = FALSE], aw[, iY, drop = FALSE])   # P x D
      Sgm <- Sa[, iM, drop = FALSE] + Sa[, iY, drop = FALSE] %*% B
      SaY <- Sa[, iY, drop = FALSE]
      for (pp in seq_len(P)) {
        G[ia[[pp]][k]] <- G[ia[[pp]][k]] + Sgm[1L, pp]
        if (q) G[ig[[pp]]] <- G[ig[[pp]]] + Sgm[-1L, pp]
      }
      GYM <- GW[iY, iM, drop = FALSE]; GYY <- GW[iY, iY, drop = FALSE]
      dB <- t(SmY) + 2 * (GYM %*% p$Sm + GYY %*% B %*% p$Sm)   # D x P
      for (j in seq_len(D)) {
        G[ic[[j]][k]] <- G[ic[[j]][k]] + SaY[1L, j]
        if (q) G[id[[j]]] <- G[id[[j]]] + SaY[-1L, j]
        for (pp in seq_len(P)) {
          ii <- ib[[j]][[pp]][if (cs) k else 1L]
          G[ii] <- G[ii] + dB[j, pp]
        }
      }
      Tt <- GW[iM, iM, drop = FALSE] + t(GYM) %*% B + t(B) %*% GYM + t(B) %*% GYY %*% B
      for (cc in seq_len(P)) for (rr in cc:P)
        G[ism[rr, cc]] <- G[ism[rr, cc]] + if (rr == cc) Tt[rr, rr] else 2 * Tt[rr, cc]
      for (cc in seq_len(D)) for (rr in cc:D)
        G[ipsi[rr, cc]] <- G[ipsi[rr, cc]] + if (rr == cc) GYY[rr, rr] else 2 * GYY[rr, cc]
    }
    return(G)
  }
  G <- array(0, c(n, K, npar))
  ga <- function(u, v) (u - 1L) * Pt + v        # column of Gamma[u, v]
  for (k in seq_len(K)) {
    mo <- .mm_moments(p, s$Z, k, prep$Z1)
    al <- matrix(0, n, Pt)
    Ga <- matrix(0, n, Pt * Pt)
    for (pt in pats) {
      o <- pt$o; if (!length(o)) next
      r <- pt$rows
      Pm <- chol2inv(chol(mo$cov[o, o, drop = FALSE]))
      A <- (s$V[r, o, drop = FALSE] - mo$mean[r, o, drop = FALSE]) %*% Pm
      al[r, o] <- A
      for (u in seq_along(o)) for (v in u:length(o)) {
        g <- 0.5 * (A[, u] * A[, v] - Pm[u, v])
        Ga[r, ga(o[u], o[v])] <- g
        if (v != u) Ga[r, ga(o[v], o[u])] <- g
      }
    }
    B <- .mm_Bk(p, k)
    Gk <- if (is.null(W)) matrix(0, n, npar)
    wk <- if (!is.null(W)) W[, k]
    put <- function(idx, v) {
      if (is.null(W)) Gk[, idx] <<- Gk[, idx] + v
      else G[idx] <<- G[idx] + (if (is.matrix(v)) drop(crossprod(v, wk)) else sum(wk * v))
    }
    aM <- al[, seq_len(P), drop = FALSE]; aY <- al[, P + seq_len(D), drop = FALSE]
    gm <- aM + aY %*% B                                  # n x P
    mM <- mo$mean[, seq_len(P), drop = FALSE]
    gam <- function(u, v) Ga[, ga(u, v)]
    for (pp in seq_len(P)) {
      put(ia[[pp]][k], gm[, pp])
      if (q) put(ig[[pp]], gm[, pp] * s$Z)
    }
    for (j in seq_len(D)) {
      put(ic[[j]][k], aY[, j])
      if (q) put(id[[j]], aY[, j] * s$Z)
      for (pp in seq_len(P)) {
        # covariance part: 2 [Gamma_YM Sm + Gamma_YY B Sm][j, pp]
        cp <- 0
        for (u in seq_len(P)) {
          gyu <- gam(P + j, u)
          for (v in seq_len(D)) gyu <- gyu + gam(P + j, P + v) * B[v, u]
          cp <- cp + gyu * p$Sm[u, pp]
        }
        put(ib[[j]][[pp]][if (cs) k else 1L], aY[, j] * mM[, pp] + 2 * cp)
      }
    }
    # Ttot[u, w] = Gamma_MM + Gamma_MY B + B' Gamma_YM + B' Gamma_YY B
    Tt <- function(u, w) {
      t <- gam(u, w)
      for (v in seq_len(D)) t <- t + gam(u, P + v) * B[v, w] + B[v, u] * gam(P + v, w)
      for (v in seq_len(D)) for (v2 in seq_len(D))
        t <- t + B[v, u] * gam(P + v, P + v2) * B[v2, w]
      t
    }
    for (cc in seq_len(P)) for (rr in cc:P)
      put(ism[rr, cc], if (rr == cc) Tt(rr, rr) else 2 * Tt(rr, cc))
    for (cc in seq_len(D)) for (rr in cc:D)
      put(ipsi[rr, cc], if (rr == cc) gam(P + rr, P + rr) else 2 * gam(P + rr, P + cc))
    if (is.null(W)) G[, k, ] <- Gk
  }
  G
}

.mm_prep <- function(m, X) {
  s <- .mm_split(m, X)
  list(s = s, pats = .mp_patterns(s$V), Z1 = cbind(1, s$Z))
}

#' @exportS3Method
n_parameters.mediation_multi <- function(model_state, ...) {
  p <- model_state$parameters
  K <- model_state$n_components; D <- model_state$n_outcomes
  P <- model_state$n_mediators; q <- nrow(p$G)
  nb <- if (identical(model_state$mediator_slopes, "class_specific")) K else 1L
  P * (K + q) + D * (K + P * nb + q) + P * (P + 1L) / 2 + D * (D + 1L) / 2
}

# The block's free parameters, natural scale: per mediator p: a_p (K), g_p
# (q); per outcome j: c_j (K), per mediator p: b_jp (1 or K), d_j (q); Sm's
# lower triangle by column; Psi's lower triangle by column.
.mm_pack <- function(m) {
  p <- m$parameters
  cs <- identical(m$mediator_slopes, "class_specific")
  P <- ncol(p$A); D <- ncol(p$cint)
  out <- numeric(0)
  for (pp in seq_len(P)) out <- c(out, p$A[, pp], p$G[, pp])
  for (j in seq_len(D)) {
    out <- c(out, p$cint[, j])
    for (pp in seq_len(P)) out <- c(out, if (cs) p$b[, j, pp] else p$b[1L, j, pp])
    out <- c(out, p$dz[, j])
  }
  c(out, p$Sm[lower.tri(p$Sm, diag = TRUE)], p$Psi[lower.tri(p$Psi, diag = TRUE)])
}

.mm_unpack <- function(m, par) {
  p <- m$parameters
  cs <- identical(m$mediator_slopes, "class_specific")
  K <- nrow(p$A); P <- ncol(p$A); D <- ncol(p$cint); q <- nrow(p$G)
  i <- 0L
  take <- function(n) { v <- par[i + seq_len(n)]; i <<- i + n; v }
  for (pp in seq_len(P)) { p$A[, pp] <- take(K); p$G[, pp] <- take(q) }
  for (j in seq_len(D)) {
    p$cint[, j] <- take(K)
    for (pp in seq_len(P)) p$b[, j, pp] <- rep_len(take(if (cs) K else 1L), K)
    p$dz[, j] <- take(q)
  }
  sym <- function(d) {
    S <- matrix(0, d, d)
    S[lower.tri(S, diag = TRUE)] <- take(d * (d + 1L) / 2)
    S <- S + t(S); diag(S) <- diag(S) / 2
    S
  }
  p$Sm <- sym(P); p$Psi <- sym(D)
  m$parameters <- p
  m
}

.mm_labels <- function(m) {
  p  <- m$parameters
  K  <- nrow(p$A); P <- ncol(p$A); D <- ncol(p$cint)
  nm <- m$names %||% list(mediator = paste0("M", seq_len(P)),
                          outcomes = paste0("Y", seq_len(D)),
                          covariates = paste0("Z", seq_len(nrow(p$G))))
  cs <- identical(m$mediator_slopes, "class_specific")
  Mn <- nm$mediator; Zn <- nm$covariates
  lab <- character(0)
  for (pp in seq_len(P))
    lab <- c(lab, sprintf("%s: Class %d", Mn[pp], seq_len(K)),
             if (length(Zn)) sprintf("%s ON %s", Mn[pp], Zn))
  for (j in seq_len(D)) {
    Y <- nm$outcomes[j]
    lab <- c(lab, sprintf("%s: Class %d", Y, seq_len(K)))
    for (pp in seq_len(P))
      lab <- c(lab, if (cs) sprintf("%s ON %s: Class %d", Y, Mn[pp], seq_len(K))
                    else sprintf("%s ON %s", Y, Mn[pp]))
    lab <- c(lab, if (length(Zn)) sprintf("%s ON %s", Y, Zn))
  }
  tri <- function(v) {
    out <- character(0)
    for (cc in seq_along(v)) for (rr in cc:length(v))
      out <- c(out, if (rr == cc) sprintf("Residual variance %s", v[rr])
                    else sprintf("%s WITH %s", v[rr], v[cc]))
    out
  }
  c(lab, tri(Mn), tri(nm$outcomes))
}

# The effects of class k against the reference r through several continuous
# mediators, at the covariate rows Zr (weights wr): the counterfactual
# contrasts and the indirect effect split by path. Linear throughout, so
# Q(k, r) = E[Y(k, M(r))] = c_k + b_k' mu_r + d'z. Returns a named vector,
# per outcome and comparison: TE, PNDE, TNIE, TNDE, PNIE, then one IND per
# mediator ("parallel") or per increasing path ("serial"); followed by the
# serial slopes h (each mediator on the earlier ones) when serial.
.mm_effects <- function(p, reference, structure, Zr, wr, mnames) {
  K <- nrow(p$A); P <- ncol(p$A); D <- ncol(p$cint)
  zbar <- if (ncol(Zr)) colSums(Zr * wr) else numeric(0)
  mu <- p$A + matrix(if (length(zbar)) drop(zbar %*% p$G) else 0, K, P, byrow = TRUE)
  dzb <- if (length(zbar)) drop(zbar %*% p$dz) else rep(0, D)
  serial <- identical(structure, "serial")
  if (serial) {
    H <- matrix(0, P, P)
    for (pp in 2:P) H[pp, seq_len(pp - 1L)] <-
      solve(p$Sm[seq_len(pp - 1L), seq_len(pp - 1L), drop = FALSE],
            p$Sm[seq_len(pp - 1L), pp])
    Astar <- p$A %*% t(diag(P) - H)          # conditional intercepts, K x P
    paths <- unlist(lapply(seq_len(P), function(L)
      utils::combn(P, L, simplify = FALSE)), recursive = FALSE)
  }
  r <- reference
  out <- numeric(0)
  for (j in seq_len(D)) for (k in setdiff(seq_len(K), r)) {
    Bk <- .mm_Bk(p, k)[j, ]; Br <- .mm_Bk(p, r)[j, ]
    Q <- function(a, b, Ba) p$cint[a, j] + sum(Ba * mu[b, ]) + dzb[j]
    qkk <- Q(k, k, Bk); qrr <- Q(r, r, Br); qkr <- Q(k, r, Bk); qrk <- Q(r, k, Br)
    v <- c(qkk - qrr, qkr - qrr, qkk - qkr, qkk - qrk, qrk - qrr)
    if (!serial) {
      v <- c(v, Bk * (mu[k, ] - mu[r, ]))
    } else {
      v <- c(v, vapply(paths, function(ph) {
        e <- (Astar[k, ph[1L]] - Astar[r, ph[1L]]) * Bk[ph[length(ph)]]
        if (length(ph) > 1L) for (i in 2:length(ph)) e <- e * H[ph[i], ph[i - 1L]]
        e
      }, numeric(1)))
    }
    out <- c(out, v)
  }
  if (serial) {
    hv <- numeric(0)
    for (pp in 2:P) hv <- c(hv, H[pp, seq_len(pp - 1L)])
    out <- c(out, hv)
  }
  out
}

# Row labels of .mm_effects()'s indirect-effect split and serial slopes.
.mm_effect_names <- function(mnames, structure) {
  P <- length(mnames)
  if (identical(structure, "serial")) {
    paths <- unlist(lapply(seq_len(P), function(L)
      utils::combn(P, L, simplify = FALSE)), recursive = FALSE)
    ind <- vapply(paths, function(ph)
      sprintf("IND(%s)", paste(mnames[ph], collapse = " -> ")), "")
    h <- character(0)
    for (pp in 2:P) h <- c(h, sprintf("%s ON %s", mnames[pp], mnames[seq_len(pp - 1L)]))
    list(ind = ind, h = h)
  } else list(ind = sprintf("IND(%s)", mnames), h = character(0))
}
