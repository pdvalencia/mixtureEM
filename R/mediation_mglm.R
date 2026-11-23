# ==============================================================================
# S3 Mediation block: several continuous mediators, some outcomes binary
# ==============================================================================
#
# The block R/mediation_multi.R fits when every outcome is continuous, with
# binary outcomes allowed. Within class k, for a case with covariates z,
#
#   M   = a_k + G'z + e_M,                       e_M ~ N(0, Sm)   (P x P)
#   Y_j continuous: c_jk + b_j(k)'M + d_j'z + e_j,  (e_j) ~ N(0, Psi)
#   Y_j binary:     logit P(Y_j = 1) = c_jk + b_j(k)'M + d_j'z,
#
# the binary outcomes independent of each other and of the continuous ones
# given (k, M, z); Sm and Psi shared by the classes, b_j one vector of slopes
# or one per class. As in R/mediation_multi.R the mediators' residuals are
# freely correlated, so the "parallel" and "serial" readings are one model.
#
# A case's density in class k is the complete-data density p(M, Y | k, z)
# integrated over whatever the case did not observe. A missing continuous
# outcome integrates out in closed form (the marginal of a normal). Missing
# mediators are integrated by a product Gauss-Hermite rule over their normal
# distribution given the case's observed mediators and continuous outcomes,
# which is available in closed form; the binary outcomes are evaluated on
# those nodes. Written as sum_q w_q p(m_q, Y) / h(m_q), with h the density
# the nodes are drawn from, one formula covers every pattern:
#
#   every mediator observed:          one node, exact
#   mediators missing, no binary
#     outcome observed:               2 nodes per missing mediator (exact: the
#                                     integrand is then normal in them)
#   mediators missing, a binary
#     outcome observed:               40, 15 or 8 nodes per missing mediator
#                                     for one, two or three of them
#
# The posterior weights of the nodes give the E-step (Dempster, Laird & Rubin,
# 1977) and, by Louis's (1982) identity, the exact score of the integrated
# likelihood. The M-step maximises the expected complete-data log-likelihood
# on the nodes: a weighted multivariate regression for the mediators, weighted
# least squares for the continuous outcomes (with the expected sufficient
# statistics of a missing one) and weighted logistic regressions, by Newton's
# method, for the binary ones. No prior on the logits: plain maximum
# likelihood, as in the other mediation blocks.
#
# Data columns, in order: M_1..M_P, Y_1..Y_D, then the covariates z.
# ==============================================================================

# Nodes per missing mediator when a binary outcome is observed, by how many
# mediators the case misses. More than three is refused by add_outcome().
.mx_nq <- c(40L, 15L, 8L)

.mx_types <- function(m) {
  P <- m$n_mediators; D <- m$n_outcomes
  t <- m$types %||% rep("gaussian", P + D)
  list(ybin = t[P + seq_len(D)] == "binary")
}

# Product Gauss-Hermite rule for E f(U), U ~ N(0, I_d): nodes U (Q^d x d),
# log weights.
.mx_grid <- local({
  cache <- list()
  function(d, nq) {
    key <- paste(d, nq)
    if (!is.null(cache[[key]])) return(cache[[key]])
    gh <- .mg_gh(nq)
    idx <- as.matrix(expand.grid(rep(list(seq_len(nq)), d)))
    U <- matrix(gh$x[idx], nrow(idx), d)
    lw <- rowSums(matrix(log(gh$w[idx]), nrow(idx), d))
    out <- list(U = U, lw = lw)
    cache[[key]] <<- out
    out
  }
})

# The data side, fixed while the parameters move: who misses which mediators,
# the patterns of observed continuous outcomes, which binary outcomes each
# case has.
.mx_prep <- function(m, X) {
  s <- .mm_split(m, X); d <- s$d
  P <- d$P; D <- d$D; n <- nrow(s$V)
  tp <- .mx_types(m)
  V <- s$V
  gy <- which(!tp$ybin); yb <- which(tp$ybin)
  OM <- !is.na(V[, seq_len(P), drop = FALSE])
  OG <- !is.na(V[, P + gy, drop = FALSE])
  OB <- !is.na(V[, P + yb, drop = FALSE])
  gkey <- if (length(gy)) as.vector(OG %*% 2^(seq_along(gy) - 1L)) else rep(0, n)
  ug <- sort(unique(gkey))
  gpats <- lapply(ug, function(v) gy[OG[which(gkey == v)[1L], ]])
  mkey <- as.vector((!OM) %*% 2^(seq_len(P) - 1L))
  bany <- if (length(yb)) rowSums(OB) > 0 else rep(FALSE, n)
  blocks <- list()
  full <- which(mkey == 0)
  if (length(full)) blocks[[1L]] <- list(ci = full, mi = integer(0))
  mis <- which(mkey > 0)
  if (length(mis)) {
    key <- paste(mkey[mis], gkey[mis], bany[mis])
    for (u in unique(key)) {
      ci <- mis[key == u]; r <- ci[1L]
      blocks[[length(blocks) + 1L]] <- list(
        ci = ci, mi = which(!OM[r, ]), om = which(OM[r, ]),
        og = gy[OG[r, ]], bin = bany[r])
    }
  }
  list(s = s, tp = tp, gy = gy, yb = yb, gpats = gpats,
       gpat_of = match(gkey, ug), blocks = blocks,
       ybo = lapply(seq_len(D), function(j) !is.na(V[, P + j])))
}

# Class-k mean (n x (P + Dg)) and covariance of the mediators and the
# continuous outcomes, as R/mediation_multi.R's .mm_moments().
.mx_moments <- function(p, Z, k, gy) {
  P <- ncol(p$A)
  B  <- matrix(p$b[k, gy, ], length(gy), P)
  Z1 <- cbind(1, Z)
  CM <- rbind(p$A[k, ], p$G)
  SB <- p$Sm %*% t(B)
  S  <- rbind(cbind(p$Sm, SB), cbind(t(SB), B %*% SB + p$Psi))
  mean <- Z1 %*% cbind(CM, CM %*% t(B) + rbind(p$cint[k, gy], p$dz[, gy, drop = FALSE]))
  list(mean = mean, cov = S)
}

# The node blocks of class k: per block the cases (ci), the mediator vectors
# at each node (MV, a list of |ci| x P matrices) and the log weights (LW,
# |ci| x nodes) turning the complete-data density into the case's density.
.mx_nodes <- function(p, prep, k) {
  s <- prep$s; V <- s$V; P <- ncol(p$A)
  gy <- prep$gy
  mo <- NULL
  lapply(prep$blocks, function(b) {
    ci <- b$ci
    Mobs <- V[ci, seq_len(P), drop = FALSE]
    if (!length(b$mi))
      return(list(ci = ci, MV = list(Mobs), LW = matrix(0, length(ci), 1L)))
    if (is.null(mo)) mo <<- .mx_moments(p, s$Z, k, gy)
    mi <- b$mi
    o <- c(b$om, P + match(b$og, gy))
    mu <- mo$mean[ci, , drop = FALSE]
    S <- mo$cov
    if (length(o)) {
      Kg <- t(solve(S[o, o, drop = FALSE], S[o, mi, drop = FALSE]))
      X <- cbind(Mobs, V[ci, P + gy, drop = FALSE])[, o, drop = FALSE]
      cm <- mu[, mi, drop = FALSE] + (X - mu[, o, drop = FALSE]) %*% t(Kg)
      cv <- S[mi, mi, drop = FALSE] - Kg %*% S[o, mi, drop = FALSE]
    } else {
      cm <- mu[, mi, drop = FALSE]
      cv <- S[mi, mi, drop = FALSE]
    }
    Lc <- t(chol((cv + t(cv)) / 2))
    dd <- length(mi)
    g <- .mx_grid(dd, if (isTRUE(b$bin)) .mx_nq[dd] else 2L)
    # m = cm + Lc u has density phi(u) / |Lc|, so 1 / h(m) = |Lc| / phi(u).
    lw <- g$lw + 0.5 * rowSums(g$U^2) + sum(log(diag(Lc))) + 0.5 * dd * log(2 * pi)
    MV <- lapply(seq_len(nrow(g$U)), function(qq) {
      Mf <- Mobs
      Mf[, mi] <- cm + matrix(drop(Lc %*% g$U[qq, ]), length(ci), dd, byrow = TRUE)
      Mf
    })
    list(ci = ci, MV = MV, LW = matrix(lw, length(ci), length(lw), byrow = TRUE))
  })
}

# Complete-data log density of cases ci in class k at mediator values Mf.
.mx_lcomplete <- function(p, prep, k, ci, Mf, RS) {
  s <- prep$s; V <- s$V; Z <- s$Z; P <- ncol(p$A); q <- ncol(Z)
  Zi <- Z[ci, , drop = FALSE]
  muM <- matrix(p$A[k, ], length(ci), P, byrow = TRUE)
  if (q) muM <- muM + Zi %*% p$G
  Q <- backsolve(RS$Sm, t(Mf - muM), transpose = TRUE)
  l <- -0.5 * colSums(Q^2) - RS$ldSm - 0.5 * P * log(2 * pi)
  for (j in prep$yb) {
    ok <- prep$ybo[[j]][ci]
    if (!any(ok)) next
    eta <- p$cint[k, j] + drop(Mf[ok, , drop = FALSE] %*% p$b[k, j, ]) +
      (if (q) drop(Zi[ok, , drop = FALSE] %*% p$dz[, j]) else 0)
    l[ok] <- l[ok] + .mg_lbern(V[ci[ok], P + j], eta)
  }
  gy <- prep$gy
  if (length(gy)) {
    pc <- prep$gpat_of[ci]
    for (pt in unique(pc)) {
      o <- prep$gpats[[pt]]
      if (!length(o)) next
      r <- which(pc == pt)
      io <- match(o, gy)
      R <- RS$Psi[[pt]]
      eta <- Mf[r, , drop = FALSE] %*% t(matrix(p$b[k, o, ], length(o), P)) +
        matrix(p$cint[k, o], length(r), length(o), byrow = TRUE)
      if (q) eta <- eta + Zi[r, , drop = FALSE] %*% p$dz[, o, drop = FALSE]
      E <- V[ci[r], P + o, drop = FALSE] - eta
      Qy <- backsolve(R, t(E), transpose = TRUE)
      l[r] <- l[r] - 0.5 * colSums(Qy^2) - sum(log(diag(R))) -
        0.5 * length(o) * log(2 * pi)
    }
  }
  l
}

# Cholesky factors that do not move within one evaluation.
.mx_chols <- function(p, prep) {
  R <- chol(p$Sm)
  gy <- prep$gy
  list(Sm = R, ldSm = sum(log(diag(R))),
       Psi = lapply(prep$gpats, function(o)
         if (length(o)) chol(p$Psi[match(o, gy), match(o, gy), drop = FALSE])))
}

# Per class: the case log densities and, per node block, the nodes'
# posterior weights.
.mx_eval <- function(p, prep, k, RS = .mx_chols(p, prep)) {
  n <- nrow(prep$s$V)
  ll <- numeric(n)
  nodes <- .mx_nodes(p, prep, k)
  for (b in seq_along(nodes)) {
    nb <- nodes[[b]]
    L <- nb$LW
    for (qq in seq_along(nb$MV))
      L[, qq] <- L[, qq] + .mx_lcomplete(p, prep, k, nb$ci, nb$MV[[qq]], RS)
    if (ncol(L) == 1L) {
      ll[nb$ci] <- L[, 1L]
      nodes[[b]]$tau <- matrix(1, nrow(L), 1L)
      next
    }
    mx <- apply(L, 1L, max)
    mx[!is.finite(mx)] <- 0
    E <- exp(L - mx)
    se <- rowSums(E)
    ll[nb$ci] <- mx + log(se)
    nodes[[b]]$tau <- E / se
  }
  list(ll = ll, nodes = nodes)
}

#' @exportS3Method
init_params.mediation_mglm <- function(model_state, X, resp, ...) {
  s <- .mm_split(model_state, X); d <- s$d
  K <- d$K; D <- d$D; P <- d$P; q <- d$q
  tp <- .mx_types(model_state)
  mv <- colMeans(s$V, na.rm = TRUE)
  vv <- apply(s$V, 2, stats::var, na.rm = TRUE)
  lg <- function(x) stats::qlogis(min(max(x, 0.01), 0.99))
  cint <- matrix(0, K, D)
  for (j in seq_len(D)) cint[, j] <- if (tp$ybin[j]) lg(mv[P + j]) else mv[P + j]
  gy <- which(!tp$ybin)
  model_state$parameters <- list(
    A = matrix(mv[seq_len(P)], K, P, byrow = TRUE), G = matrix(0, q, P),
    Sm = diag(vv[seq_len(P)], P), cint = cint,
    b = array(0, c(K, D, P)), dz = matrix(0, q, D),
    Psi = if (length(gy)) diag(vv[P + gy], length(gy)) else matrix(0, 0, 0))
  model_state
}

#' @exportS3Method
log_likelihood.mediation_mglm <- function(model_state, X, ...) {
  prep <- .mx_prep(model_state, X)
  p <- model_state$parameters
  K <- model_state$n_components
  RS <- tryCatch(.mx_chols(p, prep), error = function(e) NULL)
  out <- matrix(-1e300, nrow(prep$s$V), K)
  if (is.null(RS)) return(out)
  for (k in seq_len(K)) out[, k] <- .mx_eval(p, prep, k, RS)$ll
  out
}

#' @exportS3Method
m_step.mediation_mglm <- function(model_state, X, resp, weights = NULL, ...) {
  prep <- .mx_prep(model_state, X)
  s <- prep$s; d <- s$d
  K <- d$K; D <- d$D; P <- d$P; q <- d$q
  p <- model_state$parameters
  W <- if (is.null(weights)) resp else resp * weights
  cs <- identical(model_state$mediator_slopes, "class_specific")
  nbm <- if (cs) K * P else P
  RS <- .mx_chols(p, prep)
  # Long form over (class, case, node): class kk, case ci, mediators MV, weight om.
  kk <- list(); ci <- list(); MV <- list(); om <- list()
  for (k in seq_len(K)) {
    ev <- .mx_eval(p, prep, k, RS)
    for (nb in ev$nodes) {
      w <- W[nb$ci, k] * nb$tau
      for (qq in seq_along(nb$MV)) {
        keep <- w[, qq] != 0
        if (!any(keep)) next
        i <- length(kk) + 1L
        kk[[i]] <- rep.int(k, sum(keep)); ci[[i]] <- nb$ci[keep]
        MV[[i]] <- nb$MV[[qq]][keep, , drop = FALSE]; om[[i]] <- w[keep, qq]
      }
    }
  }
  kk <- unlist(kk); ci <- unlist(ci); MV <- do.call(rbind, MV); om <- unlist(om)
  Zl <- s$Z[ci, , drop = FALSE]
  Dk <- matrix(0, length(kk), K); Dk[cbind(seq_along(kk), kk)] <- 1
  sw <- sum(om)
  solve_safe <- function(A, B) tryCatch(solve(A, B), error = function(e) pinv(A) %*% B)
  psd <- function(S, dd) {
    S <- (S + t(S)) / 2
    ev <- eigen(S, symmetric = TRUE)
    if (min(ev$values) < 1e-8)
      S <- ev$vectors %*% diag(pmax(ev$values, 1e-8), dd) %*% t(ev$vectors)
    S
  }
  # Mediators: one weighted multivariate regression on the nodes.
  XM <- cbind(Dk, Zl)
  bm <- unname(solve_safe(crossprod(XM, XM * om), crossprod(XM, MV * om)))
  RM <- MV - XM %*% bm
  p$A <- bm[seq_len(K), , drop = FALSE]
  p$G <- bm[K + seq_len(q), , drop = FALSE]
  p$Sm <- psd(crossprod(RM, RM * om) / sw, P)
  # Outcomes: class dummies, the mediators (pooled: P columns; class-specific:
  # column K + (p - 1) K + k for mediator p in class k), then z.
  mcol <- if (cs) do.call(cbind, lapply(seq_len(P), function(pp) Dk * MV[, pp])) else MV
  U <- cbind(Dk, mcol, Zl)
  put <- function(j, beta) {
    p$cint[, j] <<- beta[seq_len(K)]
    for (pp in seq_len(P))
      p$b[, j, pp] <<- if (cs) beta[K + (pp - 1L) * K + seq_len(K)] else rep(beta[K + pp], K)
    p$dz[, j] <<- beta[K + nbm + seq_len(q)]
  }
  cur <- function(j) c(p$cint[, j],
                       if (cs) as.vector(p$b[, j, ]) else p$b[1L, j, ], p$dz[, j])
  for (j in prep$yb) {
    ok <- prep$ybo[[j]][ci]
    put(j, .mg_logit_newton(U[ok, , drop = FALSE], s$V[ci[ok], P + j], om[ok], cur(j)))
  }
  gy <- prep$gy
  if (length(gy)) {
    old <- p
    Dg <- length(gy)
    EY <- matrix(s$V[ci, P + gy], ncol = Dg)
    Cs <- matrix(0, Dg, Dg)
    pc <- prep$gpat_of[ci]
    for (pt in unique(pc)) {
      o <- prep$gpats[[pt]]
      u <- setdiff(gy, o)
      if (!length(u)) next
      r <- which(pc == pt)
      io <- match(o, gy); iu <- match(u, gy)
      eta <- function(cols) vapply(cols, function(jj)
        old$cint[kk[r], jj] + rowSums(MV[r, , drop = FALSE] *
                                        matrix(old$b[kk[r], jj, ], length(r), P)) +
          (if (q) drop(Zl[r, , drop = FALSE] %*% old$dz[, jj]) else 0),
        numeric(length(r)))
      eu <- matrix(eta(u), length(r))
      Pu <- old$Psi[iu, iu, drop = FALSE]
      if (length(o)) {
        Bt <- solve(old$Psi[io, io, drop = FALSE], old$Psi[io, iu, drop = FALSE])
        EY[r, iu] <- eu + (s$V[ci[r], P + o, drop = FALSE] - matrix(eta(o), length(r))) %*% Bt
        Cu <- Pu - old$Psi[iu, io, drop = FALSE] %*% Bt
      } else {
        EY[r, iu] <- eu
        Cu <- Pu
      }
      Cs[iu, iu] <- Cs[iu, iu] + sum(om[r]) * Cu
    }
    A  <- crossprod(U, U * om)
    B  <- crossprod(U, EY * om)
    bu <- solve_safe(A, B)
    for (a in seq_along(gy)) put(gy[a], bu[, a])
    p$Psi <- psd((crossprod(EY, EY * om) + Cs - crossprod(bu, B) - crossprod(B, bu) +
                    crossprod(bu, A %*% bu)) / sw, Dg)
  }
  model_state$parameters <- p
  model_state
}

# Positions of the parameters in .mx_pack()'s order.
.mx_index <- function(K, P, D, q, nb, Dg) {
  ia <- ig <- vector("list", P); off <- 0L
  for (pp in seq_len(P)) {
    ia[[pp]] <- off + seq_len(K); ig[[pp]] <- off + K + seq_len(q); off <- off + K + q
  }
  ic <- id <- ib <- vector("list", D)
  for (j in seq_len(D)) {
    ic[[j]] <- off + seq_len(K); off <- off + K
    ib[[j]] <- lapply(seq_len(P), function(pp) off + (pp - 1L) * nb + seq_len(nb))
    off <- off + P * nb
    id[[j]] <- off + seq_len(q); off <- off + q
  }
  ism <- matrix(0L, P, P)
  for (cc in seq_len(P)) for (rr in cc:P) { off <- off + 1L; ism[rr, cc] <- ism[cc, rr] <- off }
  ipsi <- matrix(0L, Dg, Dg)
  for (cc in seq_len(Dg)) for (rr in cc:Dg) { off <- off + 1L; ipsi[rr, cc] <- ipsi[cc, rr] <- off }
  list(ia = ia, ig = ig, ic = ic, ib = ib, id = id, ism = ism, ipsi = ipsi, n = off)
}

# Exact first derivatives of the block's per-case, per-class log density with
# respect to .mx_pack()'s parameters, by Louis's identity: the node-posterior
# average of the complete-data scores. An n x K x p array, or with `W` (n x K)
# only sum_ik W_ik dl_ik/dtheta.
.mx_grad <- function(m, X, prep = NULL, W = NULL) {
  if (is.null(prep)) prep <- .mx_prep(m, X)
  s <- prep$s; d <- s$d
  p <- m$parameters
  K <- d$K; D <- d$D; P <- d$P; q <- d$q; n <- nrow(s$V); Z <- s$Z; V <- s$V
  cs <- identical(m$mediator_slopes, "class_specific")
  nb <- if (cs) K else 1L
  gy <- prep$gy; Dg <- length(gy)
  ix <- .mx_index(K, P, D, q, nb, Dg)
  npar <- ix$n
  G <- if (is.null(W)) array(0, c(n, K, npar)) else numeric(npar)
  RS <- .mx_chols(p, prep)
  Si <- chol2inv(RS$Sm)
  Pinv <- lapply(RS$Psi, function(R) if (!is.null(R)) chol2inv(R))
  for (k in seq_len(K)) {
    ev <- .mx_eval(p, prep, k, RS)
    Gk <- if (is.null(W)) matrix(0, n, npar)
    for (nbk in ev$nodes) {
      ci <- nbk$ci; Zi <- Z[ci, , drop = FALSE]; nci <- length(ci)
      wk <- if (!is.null(W)) W[ci, k]
      muM <- matrix(p$A[k, ], nci, P, byrow = TRUE)
      if (q) muM <- muM + Zi %*% p$G
      pc <- prep$gpat_of[ci]
      for (qq in seq_along(nbk$MV)) {
        Mf <- nbk$MV[[qq]]
        tw <- nbk$tau[, qq]
        put <- function(idx, v) {
          if (is.null(W)) {
            Gk[ci, idx] <<- Gk[ci, idx] + v * tw
          } else {
            G[idx] <<- G[idx] + (if (is.matrix(v)) drop(crossprod(v, wk * tw))
                                 else sum(wk * tw * v))
          }
        }
        # mediators: alpha = Sm^-1 (m - mu), Gamma = (alpha alpha' - Sm^-1) / 2
        al <- (Mf - muM) %*% Si
        for (pp in seq_len(P)) {
          put(ix$ia[[pp]][k], al[, pp])
          if (q) put(ix$ig[[pp]], al[, pp] * Zi)
        }
        for (cc in seq_len(P)) for (rr in cc:P) {
          g <- 0.5 * (al[, rr] * al[, cc] - Si[rr, cc])
          put(ix$ism[rr, cc], if (rr == cc) g else 2 * g)
        }
        for (j in prep$yb) {
          ok <- prep$ybo[[j]][ci]
          eta <- p$cint[k, j] + drop(Mf %*% p$b[k, j, ]) +
            (if (q) drop(Zi %*% p$dz[, j]) else 0)
          e <- ifelse(ok, V[ci, P + j] - stats::plogis(eta), 0)
          e[!ok] <- 0
          put(ix$ic[[j]][k], e)
          for (pp in seq_len(P)) put(ix$ib[[j]][[pp]][if (cs) k else 1L], e * Mf[, pp])
          if (q) put(ix$id[[j]], e * Zi)
        }
        if (Dg) {
          ay <- matrix(0, nci, D)
          Ga <- array(0, c(nci, Dg, Dg))
          for (pt in unique(pc)) {
            o <- prep$gpats[[pt]]
            if (!length(o)) next
            r <- which(pc == pt)
            io <- match(o, gy)
            Pm <- Pinv[[pt]]
            eta <- Mf[r, , drop = FALSE] %*% t(matrix(p$b[k, o, ], length(o), P)) +
              matrix(p$cint[k, o], length(r), length(o), byrow = TRUE)
            if (q) eta <- eta + Zi[r, , drop = FALSE] %*% p$dz[, o, drop = FALSE]
            A <- (V[ci[r], P + o, drop = FALSE] - eta) %*% Pm
            ay[r, o] <- A
            for (u in seq_along(o)) for (v in u:length(o)) {
              g <- 0.5 * (A[, u] * A[, v] - Pm[u, v])
              Ga[r, io[u], io[v]] <- g
              Ga[r, io[v], io[u]] <- g
            }
          }
          for (j in gy) {
            put(ix$ic[[j]][k], ay[, j])
            for (pp in seq_len(P)) put(ix$ib[[j]][[pp]][if (cs) k else 1L], ay[, j] * Mf[, pp])
            if (q) put(ix$id[[j]], ay[, j] * Zi)
          }
          for (cc in seq_len(Dg)) for (rr in cc:Dg)
            put(ix$ipsi[rr, cc], if (rr == cc) Ga[, rr, rr] else 2 * Ga[, rr, cc])
        }
      }
    }
    if (is.null(W)) G[, k, ] <- Gk
  }
  G
}

#' @exportS3Method
n_parameters.mediation_mglm <- function(model_state, ...) {
  length(.mx_pack(model_state))
}

# The block's free parameters, natural scale: per mediator p: a_p (K), g_p
# (q); per outcome j: c_j (K), per mediator p: b_jp (1 or K), d_j (q); Sm's
# lower triangle by column; the continuous outcomes' Psi, lower triangle by
# column. With every outcome continuous this is .mm_pack()'s order.
.mx_pack <- function(m) {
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
  c(out, p$Sm[lower.tri(p$Sm, diag = TRUE)],
    if (length(p$Psi)) p$Psi[lower.tri(p$Psi, diag = TRUE)])
}

.mx_unpack <- function(m, par) {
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
    if (!d) return(S)
    S[lower.tri(S, diag = TRUE)] <- take(d * (d + 1L) / 2)
    S <- S + t(S); diag(S) <- diag(S) / 2
    S
  }
  p$Sm <- sym(P); p$Psi <- sym(nrow(p$Psi))
  m$parameters <- p
  m
}

.mx_labels <- function(m) {
  p  <- m$parameters
  K  <- nrow(p$A); P <- ncol(p$A); D <- ncol(p$cint)
  tp <- .mx_types(m)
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
    lab <- c(lab, sprintf("%s%s: Class %d", if (tp$ybin[j]) "logit " else "", Y,
                          seq_len(K)))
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
  c(lab, tri(Mn), tri(nm$outcomes[!tp$ybin]))
}

# Q(k, r) = E[Y_j(k, M(r))] for a binary outcome j at each row of Zr: the
# outcome model of class k with the mediators distributed as in class r.
# b_jk'M is then univariate normal, so one Gauss-Hermite integral.
.mx_Qbin <- function(p, j, k, r, Zr) {
  q <- ncol(Zr)
  bk <- p$b[k, j, ]
  mu <- p$cint[k, j] + sum(bk * p$A[r, ]) +
    (if (q) drop(Zr %*% (p$G %*% bk + p$dz[, j])) else 0)
  sd <- sqrt(max(drop(crossprod(bk, p$Sm %*% bk)), 0))
  gh <- .mg_gh(40L)
  out <- 0
  for (i in seq_along(gh$x)) out <- out + gh$w[i] * stats::plogis(mu + sd * gh$x[i])
  out
}

# The effects of class k against the reference r, every outcome in order: a
# continuous outcome as R/mediation_multi.R (the five contrasts and the split
# of TNIE by mediator or path), a binary one the five contrasts of Q(k, r) on
# its scale; then the serial slopes h when serial.
.mx_effects <- function(p, reference, structure, Zr, wr, sc, ybin) {
  K <- nrow(p$A); P <- ncol(p$A); D <- ncol(p$cint)
  r <- reference
  out <- numeric(0); hv <- NULL
  for (j in seq_len(D)) {
    if (!ybin[j]) {
      pj <- p
      pj$cint <- p$cint[, j, drop = FALSE]
      pj$b <- p$b[, j, , drop = FALSE]
      pj$dz <- p$dz[, j, drop = FALSE]
      e <- .mm_effects(pj, r, structure, Zr, wr, NULL)
      nh <- if (identical(structure, "serial")) P * (P - 1L) / 2 else 0L
      if (nh) { hv <- utils::tail(e, nh); e <- utils::head(e, -nh) }
      out <- c(out, e)
      next
    }
    Q <- function(a, b) sum(wr * .mx_Qbin(p, j, a, b, Zr))
    for (k in setdiff(seq_len(K), r)) {
      qkk <- Q(k, k); qrr <- Q(r, r); qkr <- Q(k, r); qrk <- Q(r, k)
      num <- c(qkk, qkr, qkk, qkk, qrk)
      den <- c(qrr, qrr, qkr, qrk, qrr)
      out <- c(out, switch(sc[j], difference = num - den, ratio = num / den,
                           odds_ratio = (num / (1 - num)) / (den / (1 - den))))
    }
  }
  if (identical(structure, "serial")) {
    if (is.null(hv)) {
      hv <- numeric(0)
      for (pp in 2:P) hv <- c(hv, solve(p$Sm[seq_len(pp - 1L), seq_len(pp - 1L), drop = FALSE],
                                        p$Sm[seq_len(pp - 1L), pp]))
    }
    out <- c(out, hv)
  }
  out
}

# mediation_effects() for several continuous mediators with binary outcomes.
.mx_effects_table <- function(mp, th, Vb, reference, level, structure, scale, Zr, wr,
                              out_names, covariates_at) {
  K <- mp$n_components; D <- mp$n_outcomes
  ybin <- .mx_types(mp)$ybin
  sc <- ifelse(ybin, scale, "difference")
  mn <- mp$names$mediator %||% paste0("M", seq_len(mp$n_mediators))
  lab <- .mm_effect_names(mn, structure)
  wr <- rep_len(wr, max(nrow(Zr), 1L)); wr <- wr / sum(wr)
  eff <- function(t) .mx_effects(.mp_unpack(mp, t)$parameters, reference,
                                 structure, Zr, wr, sc, ybin)
  est <- eff(th)
  h   <- 1e-6 * pmax(1, abs(th))
  J   <- vapply(seq_along(th), function(i) {
    e <- replace(numeric(length(th)), i, h[i])
    (eff(th + e) - eff(th - e)) / (2 * h[i])
  }, numeric(length(est)))
  J   <- matrix(J, length(est))
  se  <- sqrt(pmax(diag(J %*% Vb %*% t(J)), 0))
  zc  <- stats::qnorm(1 - (1 - level) / 2)
  others <- setdiff(seq_len(K), reference)
  n_o <- length(others)
  rows <- lapply(seq_len(D), function(j) {
    en <- c("TE", "PNDE", "TNIE", "TNDE", "PNIE", if (!ybin[j]) lab$ind)
    data.frame(outcome = out_names[j],
               comparison = rep(sprintf("Class %d vs %d", others, reference),
                                each = length(en)),
               effect = rep(en, n_o), ratio = sc[j] != "difference",
               stringsAsFactors = FALSE)
  })
  res <- do.call(rbind, rows)
  i <- seq_len(nrow(res))
  e <- est[i]; s <- se[i]; rt <- res$ratio
  zs <- ifelse(rt, log(e) / (s / e), e / s)
  res$ratio <- NULL
  res <- cbind(res, data.frame(
    estimate = e, se = s, z = zs, p = 2 * stats::pnorm(-abs(zs)),
    lower = ifelse(rt, exp(log(e) - zc * s / e), e - zc * s),
    upper = ifelse(rt, exp(log(e) + zc * s / e), e + zc * s)))
  if (length(lab$h)) {
    ih <- nrow(res) + seq_along(lab$h)
    attr(res, "serial_slopes") <- data.frame(
      path = lab$h, estimate = est[ih], se = se[ih], z = est[ih] / se[ih],
      p = 2 * stats::pnorm(-abs(est[ih] / se[ih])),
      lower = est[ih] - zc * se[ih], upper = est[ih] + zc * se[ih],
      stringsAsFactors = FALSE)
  }
  attr(res, "level") <- level
  attr(res, "mediator") <- paste(mn, collapse = ", ")
  attr(res, "structure") <- structure
  attr(res, "zbar") <- mp$zbar %||% numeric(0)
  attr(res, "scale") <- stats::setNames(sc, out_names)
  attr(res, "covariates_at") <- covariates_at
  attr(res, "binary") <- c(mediator = FALSE, stats::setNames(ybin, out_names))
  class(res) <- c("mediation_effects", "data.frame")
  res
}
