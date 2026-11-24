# ==============================================================================
# S3 Mediation block: several mediators with a binary mediator or outcome
# ==============================================================================
#
# The block R/mediation_multi.R fits when every outcome is continuous, with
# binary outcomes allowed, and with binary mediators beside the continuous
# ones (see "Binary mediators" below). Within class k, for a case with
# covariates z,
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
# Binary mediators. add_outcome() puts them first, M_1..M_Pb, and then
#
#   logit P(M_b = 1) = a_kb + g_b'z + sum_{b' < b} H_bb' M_b'
#   M_c = a_k + G'z + H_cB M_B + e_M,             e_M ~ N(0, Sm)   (Pc x Pc)
#
# with the slopes H shared by the classes. Each continuous mediator is
# regressed on the binary ones, so a binary and a continuous mediator are
# associated within a class as freely as two continuous ones are through Sm
# (no slope is fixed at zero); the outcomes take every mediator as before. A
# missing binary mediator is summed over its two values (nodes with log
# weight 0), and given those values the missing continuous mediators are
# integrated by the Gauss-Hermite rule above. The M-step adds a weighted
# logistic regression per binary mediator, and the continuous mediators'
# regression gains the binary ones as regressors. With no binary mediator
# nothing here is used, and the block is exactly the one described above.
#
# Data columns, in order: M_1..M_P, Y_1..Y_D, then the covariates z.
# ==============================================================================

# Nodes per missing mediator when a binary outcome is observed, by how many
# mediators the case misses. More than three is refused by add_outcome().
.mx_nq <- c(40L, 15L, 8L)

.mx_types <- function(m) {
  P <- m$n_mediators; D <- m$n_outcomes
  t <- m$types %||% rep("gaussian", P + D)
  mbin <- t[seq_len(P)] == "binary"
  list(ybin = t[P + seq_len(D)] == "binary", mbin = mbin,
       ib = which(mbin), ic = which(!mbin))
}

# Which entries of the P x P mediator-on-mediator slopes H are free: a
# mediator on each earlier binary mediator (add_outcome() lists the binary
# ones first). Continuous mediators are linked to each other through Sm, not
# through H, so with no binary mediator nothing in H is free.
.mx_hfree <- function(mbin) {
  P <- length(mbin)
  outer(seq_len(P), seq_len(P), function(i, j) mbin[j] & j < i)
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
      mi <- which(!OM[r, ])
      blocks[[length(blocks) + 1L]] <- list(
        ci = ci, mi = mi, om = which(OM[r, ]),
        mib = intersect(mi, tp$ib), mic = intersect(mi, tp$ic),
        og = gy[OG[r, ]], bin = bany[r])
    }
  }
  list(s = s, tp = tp, gy = gy, yb = yb, gpats = gpats,
       gpat_of = match(gkey, ug), blocks = blocks,
       ybo = lapply(seq_len(D), function(j) !is.na(V[, P + j])))
}

# Class-k mean (rows of Z x (Pc + Dg)) and covariance of the continuous
# mediators and the continuous outcomes, as R/mediation_multi.R's
# .mm_moments(). With binary mediators the mean also depends on their values
# MBv (rows of Z x Pb): the continuous mediators through H, the outcomes
# through their slopes on the binary mediators.
.mx_moments <- function(p, Z, k, gy, ic = seq_len(ncol(p$A)), ib = integer(0),
                        MBv = NULL) {
  P <- ncol(p$A)
  B  <- matrix(p$b[k, gy, ], length(gy), P)
  Bc <- B[, ic, drop = FALSE]
  Z1 <- cbind(1, Z)
  CM <- rbind(p$A[k, ic], p$G[, ic, drop = FALSE])
  SB <- p$Sm %*% t(Bc)
  S  <- rbind(cbind(p$Sm, SB), cbind(t(SB), Bc %*% SB + p$Psi))
  if (!length(ib)) {
    mean <- Z1 %*% cbind(CM, CM %*% t(Bc) +
                           rbind(p$cint[k, gy], p$dz[, gy, drop = FALSE]))
    return(list(mean = mean, cov = S))
  }
  mc <- Z1 %*% CM + MBv %*% t(p$H[ic, ib, drop = FALSE])
  my <- mc %*% t(Bc) + Z1 %*% rbind(p$cint[k, gy], p$dz[, gy, drop = FALSE]) +
    MBv %*% t(B[, ib, drop = FALSE])
  list(mean = cbind(mc, my), cov = S)
}

# The node blocks of class k: per block the cases (ci), the mediator vectors
# at each node (MV, a list of |ci| x P matrices) and the log weights (LW,
# |ci| x nodes) turning the complete-data density into the case's density.
# A missing binary mediator is summed over its two values (log weight 0); a
# missing continuous one is integrated by Gauss-Hermite nodes drawn from its
# normal distribution given the case's observed continuous mediators and
# outcomes and the binary mediators' values at that node.
.mx_nodes <- function(p, prep, k) {
  s <- prep$s; V <- s$V; P <- ncol(p$A)
  gy <- prep$gy; ib <- prep$tp$ib; ic <- prep$tp$ic
  mo <- NULL
  lapply(prep$blocks, function(b) {
    ci <- b$ci
    Mobs <- V[ci, seq_len(P), drop = FALSE]
    if (!length(b$mi))
      return(list(ci = ci, MV = list(Mobs), LW = matrix(0, length(ci), 1L)))
    mib <- b$mib %||% integer(0); mic <- b$mic %||% b$mi
    pats <- if (length(mib)) as.matrix(expand.grid(rep(list(0:1), length(mib))))
            else matrix(0, 1L, 0L)
    MV <- list(); LW <- list()
    for (t in seq_len(nrow(pats))) {
      Mt <- Mobs
      if (length(mib)) Mt[, mib] <- matrix(pats[t, ], length(ci), length(mib), byrow = TRUE)
      if (!length(mic)) {
        MV[[length(MV) + 1L]] <- Mt
        LW[[length(LW) + 1L]] <- 0
        next
      }
      if (length(ib)) {
        mt <- .mx_moments(p, s$Z[ci, , drop = FALSE], k, gy, ic, ib,
                          Mt[, ib, drop = FALSE])
        mu <- mt$mean; S <- mt$cov
      } else {
        if (is.null(mo)) mo <<- .mx_moments(p, s$Z, k, gy)
        mu <- mo$mean[ci, , drop = FALSE]; S <- mo$cov
      }
      # positions within (continuous mediators, continuous outcomes)
      mi <- match(mic, ic)
      o <- c(match(intersect(b$om, ic), ic), length(ic) + match(b$og, gy))
      if (length(o)) {
        Kg <- t(solve(S[o, o, drop = FALSE], S[o, mi, drop = FALSE]))
        X <- cbind(Mobs[, ic, drop = FALSE], V[ci, P + gy, drop = FALSE])[, o, drop = FALSE]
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
      for (qq in seq_len(nrow(g$U))) {
        Mf <- Mt
        Mf[, mic] <- cm + matrix(drop(Lc %*% g$U[qq, ]), length(ci), dd, byrow = TRUE)
        MV[[length(MV) + 1L]] <- Mf
      }
      LW[[length(LW) + 1L]] <- lw
    }
    lw <- unlist(LW)
    list(ci = ci, MV = MV, LW = matrix(lw, length(ci), length(lw), byrow = TRUE))
  })
}

# Complete-data log density of cases ci in class k at mediator values Mf.
.mx_lcomplete <- function(p, prep, k, ci, Mf, RS) {
  s <- prep$s; V <- s$V; Z <- s$Z; P <- ncol(p$A); q <- ncol(Z)
  ib <- prep$tp$ib; ic <- prep$tp$ic; Pc <- length(ic)
  Zi <- Z[ci, , drop = FALSE]
  if (!length(ib)) {
    muM <- matrix(p$A[k, ], length(ci), P, byrow = TRUE)
    if (q) muM <- muM + Zi %*% p$G
    Q <- backsolve(RS$Sm, t(Mf - muM), transpose = TRUE)
    l <- -0.5 * colSums(Q^2) - RS$ldSm - 0.5 * P * log(2 * pi)
  } else {
    l <- numeric(length(ci))
    for (b in ib) {
      eb <- .mx_beta_eta(p, k, b, Zi, Mf)
      l <- l + .mg_lbern(Mf[, b], eb)
    }
    muM <- matrix(p$A[k, ic], length(ci), Pc, byrow = TRUE) +
      Mf[, ib, drop = FALSE] %*% t(p$H[ic, ib, drop = FALSE])
    if (q) muM <- muM + Zi %*% p$G[, ic, drop = FALSE]
    Q <- backsolve(RS$Sm, t(Mf[, ic, drop = FALSE] - muM), transpose = TRUE)
    l <- l - 0.5 * colSums(Q^2) - RS$ldSm - 0.5 * Pc * log(2 * pi)
  }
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

# Linear predictor of binary mediator b in class k at mediator values Mf: its
# class intercept, the covariates and the earlier binary mediators.
.mx_beta_eta <- function(p, k, b, Zi, Mf) {
  e <- rep(p$A[k, b], nrow(Mf))
  if (ncol(Zi)) e <- e + drop(Zi %*% p$G[, b])
  er <- seq_len(b - 1L)
  if (length(er)) e <- e + drop(Mf[, er, drop = FALSE] %*% p$H[b, er])
  e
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
  a0 <- mv[seq_len(P)]
  for (b in tp$ib) a0[b] <- lg(a0[b])
  model_state$parameters <- list(
    A = matrix(a0, K, P, byrow = TRUE), G = matrix(0, q, P),
    Sm = diag(vv[tp$ic], length(tp$ic)), cint = cint,
    b = array(0, c(K, D, P)), dz = matrix(0, q, D),
    Psi = if (length(gy)) diag(vv[P + gy], length(gy)) else matrix(0, 0, 0))
  if (length(tp$ib)) model_state$parameters$H <- matrix(0, P, P)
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
  # Mediators: one weighted multivariate regression of the continuous ones on
  # the nodes (on the class, z and the binary mediators), and a weighted
  # logistic regression of each binary one on the class, z and the earlier
  # binary mediators.
  ib <- prep$tp$ib; ic <- prep$tp$ic
  if (!length(ib)) {
    XM <- cbind(Dk, Zl)
    bm <- unname(solve_safe(crossprod(XM, XM * om), crossprod(XM, MV * om)))
    RM <- MV - XM %*% bm
    p$A <- bm[seq_len(K), , drop = FALSE]
    p$G <- bm[K + seq_len(q), , drop = FALSE]
    p$Sm <- psd(crossprod(RM, RM * om) / sw, P)
  } else {
    Mc <- MV[, ic, drop = FALSE]
    XM <- cbind(Dk, Zl, MV[, ib, drop = FALSE])
    bm <- unname(solve_safe(crossprod(XM, XM * om), crossprod(XM, Mc * om)))
    RM <- Mc - XM %*% bm
    p$A[, ic] <- bm[seq_len(K), , drop = FALSE]
    p$G[, ic] <- bm[K + seq_len(q), , drop = FALSE]
    p$H[ic, ib] <- t(bm[K + q + seq_along(ib), , drop = FALSE])
    p$Sm <- psd(crossprod(RM, RM * om) / sw, length(ic))
    for (b in ib) {
      er <- seq_len(b - 1L)
      Ud <- cbind(Dk, Zl, MV[, er, drop = FALSE])
      beta <- .mg_logit_newton(Ud, MV[, b], om, c(p$A[, b], p$G[, b], p$H[b, er]))
      p$A[, b] <- beta[seq_len(K)]
      p$G[, b] <- beta[K + seq_len(q)]
      p$H[b, er] <- beta[K + q + er]
    }
  }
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
.mx_index <- function(K, P, D, q, nb, Dg, hfree = matrix(FALSE, P, P), Pc = P) {
  ia <- ig <- ih <- vector("list", P); off <- 0L
  for (pp in seq_len(P)) {
    nh <- sum(hfree[pp, ])
    ia[[pp]] <- off + seq_len(K); ig[[pp]] <- off + K + seq_len(q)
    ih[[pp]] <- off + K + q + seq_len(nh); off <- off + K + q + nh
  }
  ic <- id <- ib <- vector("list", D)
  for (j in seq_len(D)) {
    ic[[j]] <- off + seq_len(K); off <- off + K
    ib[[j]] <- lapply(seq_len(P), function(pp) off + (pp - 1L) * nb + seq_len(nb))
    off <- off + P * nb
    id[[j]] <- off + seq_len(q); off <- off + q
  }
  ism <- matrix(0L, Pc, Pc)
  for (cc in seq_len(Pc)) for (rr in cc:Pc) { off <- off + 1L; ism[rr, cc] <- ism[cc, rr] <- off }
  ipsi <- matrix(0L, Dg, Dg)
  for (cc in seq_len(Dg)) for (rr in cc:Dg) { off <- off + 1L; ipsi[rr, cc] <- ipsi[cc, rr] <- off }
  list(ia = ia, ig = ig, ih = ih, ic = ic, ib = ib, id = id, ism = ism, ipsi = ipsi,
       n = off)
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
  ib <- prep$tp$ib; ic <- prep$tp$ic; Pc <- length(ic)
  hfree <- .mx_hfree(prep$tp$mbin)
  ix <- .mx_index(K, P, D, q, nb, Dg, hfree, Pc)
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
      muM <- matrix(p$A[k, ic], nci, Pc, byrow = TRUE)
      if (q) muM <- muM + Zi %*% p$G[, ic, drop = FALSE]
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
        # mediators: alpha = Sm^-1 (m - mu), Gamma = (alpha alpha' - Sm^-1) / 2;
        # a binary one, its logit's residual m - P(m = 1)
        for (b in ib) {
          eb <- Mf[, b] - stats::plogis(.mx_beta_eta(p, k, b, Zi, Mf))
          put(ix$ia[[b]][k], eb)
          if (q) put(ix$ig[[b]], eb * Zi)
          if (length(ix$ih[[b]])) put(ix$ih[[b]], eb * Mf[, seq_len(b - 1L), drop = FALSE])
        }
        al <- if (length(ib))
          (Mf[, ic, drop = FALSE] - muM -
             Mf[, ib, drop = FALSE] %*% t(p$H[ic, ib, drop = FALSE])) %*% Si
        else (Mf - muM) %*% Si
        for (cc in seq_len(Pc)) {
          pp <- ic[cc]
          put(ix$ia[[pp]][k], al[, cc])
          if (q) put(ix$ig[[pp]], al[, cc] * Zi)
          if (length(ix$ih[[pp]])) put(ix$ih[[pp]], al[, cc] * Mf[, ib, drop = FALSE])
        }
        for (cc in seq_len(Pc)) for (rr in cc:Pc) {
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
# (q), its slopes on the earlier binary mediators (H's free entries in row p;
# none without a binary mediator); per outcome j: c_j (K), per mediator p:
# b_jp (1 or K), d_j (q); the continuous mediators' Sm, lower triangle by
# column; the continuous outcomes' Psi, likewise. A binary mediator's a_p,
# g_p and slopes are on the logit scale. With every mediator and outcome
# continuous this is .mm_pack()'s order.
.mx_pack <- function(m) {
  p <- m$parameters
  cs <- identical(m$mediator_slopes, "class_specific")
  P <- ncol(p$A); D <- ncol(p$cint)
  hf <- .mx_hfree(.mx_types(m)$mbin)
  out <- numeric(0)
  for (pp in seq_len(P)) out <- c(out, p$A[, pp], p$G[, pp], p$H[pp, hf[pp, ]])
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
  hf <- .mx_hfree(.mx_types(m)$mbin)
  i <- 0L
  take <- function(n) { v <- par[i + seq_len(n)]; i <<- i + n; v }
  for (pp in seq_len(P)) {
    p$A[, pp] <- take(K); p$G[, pp] <- take(q)
    if (any(hf[pp, ])) p$H[pp, hf[pp, ]] <- take(sum(hf[pp, ]))
  }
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
  p$Sm <- sym(nrow(p$Sm)); p$Psi <- sym(nrow(p$Psi))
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
  hf <- .mx_hfree(tp$mbin)
  lab <- character(0)
  for (pp in seq_len(P))
    lab <- c(lab, sprintf("%s%s: Class %d", if (tp$mbin[pp]) "logit " else "", Mn[pp],
                          seq_len(K)),
             if (length(Zn)) sprintf("%s ON %s", Mn[pp], Zn),
             if (any(hf[pp, ])) sprintf("%s ON %s", Mn[pp], Mn[hf[pp, ]]))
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
  c(lab, tri(Mn[tp$ic]), tri(nm$outcomes[!tp$ybin]))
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
.mx_effects <- function(p, reference, structure, Zr, wr, sc, ybin,
                        mbin = rep(FALSE, ncol(p$A))) {
  if (any(mbin))
    return(.mx_effects_mixed(p, reference, structure, Zr, wr, sc, ybin, mbin))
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

# The effects with binary mediators among the mediators (listed first).
# Under class r at covariates z the binary mediators' patterns t have
# probabilities P_r(t | z) (a product of their logits, each on the earlier
# ones), and given t the continuous mediators are normal with mean
# a_r + G'z + H t and covariance Sm. So for a continuous outcome
# Q(k, r) = c_k + d'z + b_k'E_r[M | z], linear in the mediators' means, and
# for a binary one Q(k, r) = sum_t P_r(t | z) E[plogis(c_k + d'z + b_kb't +
# b_kc'M_c) | t], one Gauss-Hermite integral per pattern; both averaged over
# the rows of Zr with weights wr. A continuous outcome's TNIE splits by
# mediator (b_kp times the change in M_p's mean) or, with one binary
# mediator, by path along the chain binary -> continuous mediators in order:
# each path is the change in its first mediator's conditional intercept
# times the slopes along it, and the paths add to TNIE because the outcome
# and every conditional mean are linear in the mediators.
.mx_effects_mixed <- function(p, reference, structure, Zr, wr, sc, ybin, mbin) {
  K <- nrow(p$A); P <- ncol(p$A); D <- ncol(p$cint)
  ib <- which(mbin); ic <- which(!mbin); Pb <- length(ib)
  nz <- max(nrow(Zr), 1L); q <- ncol(Zr)
  wr <- rep_len(wr, nz)
  pats <- as.matrix(expand.grid(rep(list(0:1), Pb)))
  zG <- function(cols) if (q) Zr %*% p$G[, cols, drop = FALSE]
                       else matrix(0, nz, length(cols))
  # pattern probabilities under class r, nz x 2^Pb
  pprob <- function(r) {
    out <- matrix(1, nz, nrow(pats))
    zb <- zG(ib)
    for (t in seq_len(nrow(pats))) for (b in ib) {
      er <- seq_len(b - 1L)
      eta <- p$A[r, b] + zb[, b] + (if (length(er)) sum(pats[t, er] * p$H[b, er]) else 0)
      out[, t] <- out[, t] * stats::plogis(if (pats[t, b] == 1) eta else -eta)
    }
    out
  }
  PR <- lapply(seq_len(K), pprob)
  # mediators' means under class r, nz x P
  EM <- lapply(seq_len(K), function(r) {
    Eb <- PR[[r]] %*% pats
    Ec <- matrix(p$A[r, ic], nz, length(ic), byrow = TRUE) + zG(ic) +
      Eb %*% t(p$H[ic, ib, drop = FALSE])
    out <- matrix(0, nz, P); out[, ib] <- Eb; out[, ic] <- Ec
    out
  })
  dzb <- if (q) Zr %*% p$dz else matrix(0, nz, D)
  gh <- .mg_gh(40L)
  serial <- identical(structure, "serial")
  if (serial) {
    # conditional slopes along the chain: a continuous mediator on the binary
    # one and the earlier continuous ones; Astar = mu (I - Hf)'
    Hf <- matrix(0, P, P)
    for (cc in seq_along(ic)) {
      pp <- ic[cc]; prev <- ic[seq_len(cc - 1L)]
      hs <- if (length(prev))
        solve(p$Sm[seq_len(cc - 1L), seq_len(cc - 1L), drop = FALSE],
              p$Sm[seq_len(cc - 1L), cc]) else numeric(0)
      Hf[pp, prev] <- hs
      Hf[pp, ib] <- p$H[pp, ib] - (if (length(prev))
        drop(crossprod(hs, p$H[prev, ib, drop = FALSE])) else 0)
    }
    mu <- t(vapply(seq_len(K), function(r) colSums(EM[[r]] * wr), numeric(P)))
    Astar <- mu %*% t(diag(P) - Hf)
    paths <- unlist(lapply(seq_len(P), function(L)
      utils::combn(P, L, simplify = FALSE)), recursive = FALSE)
  }
  r <- reference
  out <- numeric(0)
  for (j in seq_len(D)) {
    Bk <- function(a) p$b[a, j, ]
    if (!ybin[j]) {
      Q <- function(a, rr) sum(wr * (p$cint[a, j] + dzb[, j] + drop(EM[[rr]] %*% Bk(a))))
    } else {
      Q <- function(a, rr) {
        ba <- Bk(a); bc <- ba[ic]
        sd <- sqrt(max(drop(crossprod(bc, p$Sm %*% bc)), 0))
        mc0 <- matrix(p$A[rr, ic], nz, length(ic), byrow = TRUE) + zG(ic)
        tot <- numeric(nz)
        for (t in seq_len(nrow(pats))) {
          tv <- pats[t, ]
          mu_t <- p$cint[a, j] + dzb[, j] + sum(tv * ba[ib]) +
            drop((mc0 + matrix(drop(p$H[ic, ib, drop = FALSE] %*% tv), nz,
                               length(ic), byrow = TRUE)) %*% bc)
          e <- numeric(nz)
          for (i in seq_along(gh$x)) e <- e + gh$w[i] * stats::plogis(mu_t + sd * gh$x[i])
          tot <- tot + PR[[rr]][, t] * e
        }
        sum(wr * tot)
      }
    }
    for (k in setdiff(seq_len(K), r)) {
      qkk <- Q(k, k); qrr <- Q(r, r); qkr <- Q(k, r); qrk <- Q(r, k)
      num <- c(qkk, qkr, qkk, qkk, qrk)
      den <- c(qrr, qrr, qkr, qrk, qrr)
      out <- c(out, switch(sc[j], difference = num - den, ratio = num / den,
                           odds_ratio = (num / (1 - num)) / (den / (1 - den))))
      if (ybin[j]) next
      bk <- Bk(k)
      if (!serial) {
        out <- c(out, bk * colSums((EM[[k]] - EM[[r]]) * wr))
      } else {
        out <- c(out, vapply(paths, function(ph) {
          e <- (Astar[k, ph[1L]] - Astar[r, ph[1L]]) * bk[ph[length(ph)]]
          if (length(ph) > 1L) for (i in 2:length(ph)) e <- e * Hf[ph[i], ph[i - 1L]]
          e
        }, numeric(1)))
      }
    }
  }
  if (serial) {
    hv <- numeric(0)
    for (pp in 2:P) hv <- c(hv, Hf[pp, seq_len(pp - 1L)])
    out <- c(out, hv)
  }
  out
}

# mediation_effects() for several continuous mediators with binary outcomes.
.mx_effects_table <- function(mp, th, Vb, reference, level, structure, scale, Zr, wr,
                              out_names, covariates_at) {
  K <- mp$n_components; D <- mp$n_outcomes
  tp <- .mx_types(mp); ybin <- tp$ybin; mbin <- tp$mbin
  sc <- ifelse(ybin, scale, "difference")
  mn <- mp$names$mediator %||% paste0("M", seq_len(mp$n_mediators))
  if (identical(structure, "serial") && any(mbin)) {
    # The chain's paths add up to TNIE only when one binary mediator heads it:
    # a second binary mediator's mean moves with the first by a slope that
    # differs between the classes.
    if (sum(mbin) > 1L)
      stop(paste0("`structure = \"serial\"` takes at most one binary mediator ",
                  "(it heads the chain); use \"parallel\" to split TNIE by mediator."),
           call. = FALSE)
    if (isTRUE(mp$mediators_reordered))
      stop(sprintf(paste0("`structure = \"serial\"` reads the chain in the order of ",
                          "`mediators`, and the binary mediator (%s) must come first. ",
                          "Refit with it listed first."), mn[mbin]), call. = FALSE)
  }
  lab <- .mm_effect_names(mn, structure)
  wr <- rep_len(wr, max(nrow(Zr), 1L)); wr <- wr / sum(wr)
  eff <- function(t) .mx_effects(.mp_unpack(mp, t)$parameters, reference,
                                 structure, Zr, wr, sc, ybin, mbin)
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
  attr(res, "binary") <- c(mediator = any(mbin), stats::setNames(ybin, out_names))
  class(res) <- c("mediation_effects", "data.frame")
  res
}
