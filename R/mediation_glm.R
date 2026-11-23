# ==============================================================================
# S3 Mediation path block with a binary mediator and/or binary outcomes
# ==============================================================================
#
# The generalised-linear sibling of R/mediation_path.R, used when the mediator
# M or any distal outcome Y_j is binary. Within class k, for a case with
# covariates z,
#
#   M binary:     logit P(M = 1) = a_k + g'z
#   M continuous: M = a_k + g'z + e_M,  e_M ~ N(0, v_M)
#   Y_j binary:     logit P(Y_j = 1) = c_jk + b_j(k) M + d_j'z
#   Y_j continuous: Y_j = c_jk + b_j(k) M + d_j'z + e_j,
#
# the continuous outcomes' residuals (e_j) normal with covariance Psi, the
# binary outcomes independent of each other and of them given (k, M, z), and
# b_j one slope or one per class. Every parameter is shared by the classes
# except a_k, c_jk and (with class-specific slopes) b_jk.
#
# A case's density in class k is the integral over the mediator of the
# complete-data density p(M, Y | k, z), over whatever the case did not observe:
#
#   M observed:              p(M, Y_obs)                       (one node)
#   M binary, missing:       sum over M = 0, 1                 (two nodes, exact)
#   M continuous, missing:   Gauss-Hermite over M given the observed continuous
#                            outcomes, which is normal in closed form; the
#                            binary outcomes are integrated on those nodes.
#
# Written as sum_q w_q p(m_q, Y) / h(m_q) with h the node density, one formula
# covers all three. The posterior weights of the nodes, tau_q, give the E-step
# (Dempster, Laird & Rubin, 1977) and, by Louis's (1982) identity, the exact
# score: d log f / d theta = sum_q tau_q d log p(m_q, Y) / d theta, so the
# block supplies first derivatives the way the Gaussian block does.
#
# The M-step maximises the expected complete-data log-likelihood: weighted
# least squares for the continuous parts (with the expected sufficient
# statistics of any missing continuous outcome) and weighted logistic
# regressions, by Newton's method from the current values, for the binary
# ones. No prior is placed on the logits; the model is plain maximum
# likelihood, as for the continuous block.
#
# Data columns, in order: M, Y_1..Y_D, then the covariates z.
# ==============================================================================

# Gauss-Hermite rule for E f(X), X ~ N(0, 1): nodes x, weights w (sum 1).
.mg_gh <- local({
  cache <- list()
  function(Q = 40L) {
    key <- as.character(Q)
    if (!is.null(cache[[key]])) return(cache[[key]])
    i <- seq_len(Q - 1L)
    J <- matrix(0, Q, Q)
    J[cbind(i, i + 1L)] <- J[cbind(i + 1L, i)] <- sqrt(i / 2)
    e <- eigen(J, symmetric = TRUE)
    o <- order(e$values)
    out <- list(x = e$values[o] * sqrt(2), w = e$vectors[1L, o]^2)
    out$w <- out$w / sum(out$w)
    cache[[key]] <<- out
    out
  }
})

.mg_log1pexp <- function(x) {
  out <- x
  s <- x < 35
  out[s] <- log1p(exp(x[s]))
  out
}
.mg_lbern <- function(y, eta) y * eta - .mg_log1pexp(eta)

.mg_types <- function(m) {
  t <- m$types
  list(mbin = identical(t[1L], "binary"), ybin = t[-1L] == "binary")
}

# The data side, which does not move with the parameters: the split into
# mediator/outcomes and covariates, who misses the mediator, and the groups of
# cases sharing a pattern of observed continuous outcomes.
.mg_prep <- function(m, X) {
  s  <- .mp_split(m, X)
  tp <- .mg_types(m)
  V  <- s$V
  gy <- which(!tp$ybin)
  Og <- !is.na(V[, 1L + gy, drop = FALSE])
  key <- if (length(gy)) as.vector(Og %*% (2^(seq_along(gy) - 1L))) else rep(0, nrow(V))
  pats <- lapply(sort(unique(key)), function(v) {
    rows <- which(key == v)
    list(rows = rows, o = gy[Og[rows[1L], ]])
  })
  list(s = s, tp = tp, gy = gy, pat_of = match(key, sort(unique(key))), pats = pats,
       obs = which(!is.na(V[, 1L])), mis = which(is.na(V[, 1L])),
       ybo = lapply(seq_len(s$d$D), function(j) !is.na(V[, 1L + j])))
}

# The nodes of class k: a list of blocks, each with the cases it covers (`ci`),
# the mediator values (`MV`, cases x nodes) and the log weights (`LW`) that turn
# the complete-data density into the case's density.
.mg_nodes <- function(p, prep, k) {
  s <- prep$s; tp <- prep$tp; V <- s$V; Z <- s$Z
  out <- list()
  if (length(prep$obs))
    out$obs <- list(ci = prep$obs, MV = matrix(V[prep$obs, 1L], ncol = 1L),
                    LW = matrix(0, length(prep$obs), 1L))
  mis <- prep$mis
  if (!length(mis)) return(out)
  if (tp$mbin) {
    out$mis <- list(ci = mis, MV = matrix(rep(c(0, 1), each = length(mis)), ncol = 2L),
                    LW = matrix(0, length(mis), 2L))
    return(out)
  }
  # Continuous mediator: nodes from M given the observed continuous outcomes.
  zg <- if (ncol(Z)) drop(Z[mis, , drop = FALSE] %*% p$g) else numeric(length(mis))
  mu <- p$a[k] + zg
  cm <- mu; cv <- rep(p$vm, length(mis))
  gpos <- match(seq_len(s$d$D), prep$gy)          # outcome -> row of Psi
  pm <- prep$pat_of[mis]
  for (pt in unique(pm)) {
    o <- prep$pats[[pt]]$o
    if (!length(o)) next
    r <- which(pm == pt); rows <- mis[r]
    bo <- p$b[k, o]
    So <- p$vm * tcrossprod(bo) + p$Psi[gpos[o], gpos[o], drop = FALSE]
    Si <- chol2inv(chol(So))
    my <- sweep(outer(mu[r], bo), 2, p$cint[k, o], "+")
    if (ncol(Z)) my <- my + Z[rows, , drop = FALSE] %*% p$dz[, o, drop = FALSE]
    dev <- V[rows, 1L + o, drop = FALSE] - my
    kv <- p$vm * drop(Si %*% bo)
    cm[r] <- mu[r] + drop(dev %*% kv)
    cv[r] <- p$vm - p$vm * sum(bo * kv)
  }
  gh <- .mg_gh(40L)
  sd <- sqrt(pmax(cv, 1e-300))
  MV <- cm + outer(sd, gh$x)
  LW <- matrix(log(gh$w), length(mis), length(gh$x), byrow = TRUE) -
    stats::dnorm(MV, cm, sd, log = TRUE)
  out$mis <- list(ci = mis, MV = MV, LW = LW)
  out
}

# Complete-data log density of one node column (mediator values mv for cases
# ci) in class k.
.mg_lcomplete <- function(p, prep, k, ci, mv) {
  s <- prep$s; tp <- prep$tp; V <- s$V; Z <- s$Z; D <- s$d$D
  Zi <- Z[ci, , drop = FALSE]
  zg <- if (ncol(Z)) drop(Zi %*% p$g) else 0
  mu <- p$a[k] + zg
  l <- if (tp$mbin) .mg_lbern(mv, mu)
       else stats::dnorm(mv, mu, sqrt(p$vm), log = TRUE)
  for (j in which(tp$ybin)) {
    ok <- prep$ybo[[j]][ci]
    if (!any(ok)) next
    eta <- p$cint[k, j] + p$b[k, j] * mv[ok] +
      (if (ncol(Z)) drop(Zi[ok, , drop = FALSE] %*% p$dz[, j]) else 0)
    l[ok] <- l[ok] + .mg_lbern(V[ci[ok], 1L + j], eta)
  }
  if (length(prep$gy)) {
    gpos <- match(seq_len(D), prep$gy)
    pc <- prep$pat_of[ci]
    for (pt in unique(pc)) {
      o <- prep$pats[[pt]]$o
      if (!length(o)) next
      r <- which(pc == pt)
      R <- chol(p$Psi[gpos[o], gpos[o], drop = FALSE])
      eta <- sweep(outer(mv[r], p$b[k, o]), 2, p$cint[k, o], "+")
      if (ncol(Z)) eta <- eta + Zi[r, , drop = FALSE] %*% p$dz[, o, drop = FALSE]
      E <- V[ci[r], 1L + o, drop = FALSE] - eta
      Q <- backsolve(R, t(E), transpose = TRUE)
      l[r] <- l[r] - 0.5 * colSums(Q^2) - sum(log(diag(R))) -
        0.5 * length(o) * log(2 * pi)
    }
  }
  l
}

# Per class: the case log densities (n) and, per node block, the posterior
# weights of the nodes.
.mg_eval <- function(p, prep, k) {
  n <- nrow(prep$s$V)
  ll <- numeric(n)
  nodes <- .mg_nodes(p, prep, k)
  for (b in names(nodes)) {
    nb <- nodes[[b]]
    L <- nb$LW
    for (qq in seq_len(ncol(L)))
      L[, qq] <- L[, qq] + .mg_lcomplete(p, prep, k, nb$ci, nb$MV[, qq])
    mx <- apply(L, 1L, max)
    mx[!is.finite(mx)] <- 0
    E <- exp(L - mx)
    se <- rowSums(E)
    ll[nb$ci] <- mx + log(se)
    nodes[[b]]$tau <- E / se
  }
  list(ll = ll, nodes = nodes)
}

mediation_glm_init <- function(model_state, X) {
  s <- .mp_split(model_state, X); d <- s$d
  tp <- .mg_types(model_state)
  K <- d$K; D <- d$D; q <- d$q
  mv <- colMeans(s$V, na.rm = TRUE)
  vv <- apply(s$V, 2, stats::var, na.rm = TRUE)
  lg <- function(x) stats::qlogis(min(max(x, 0.01), 0.99))
  cint <- matrix(0, K, D)
  for (j in seq_len(D)) cint[, j] <- if (tp$ybin[j]) lg(mv[1L + j]) else mv[1L + j]
  gy <- which(!tp$ybin)
  list(a = rep(if (tp$mbin) lg(mv[1L]) else mv[1L], K), g = numeric(q),
       cint = cint, b = matrix(0, K, D), dz = matrix(0, q, D),
       vm = if (tp$mbin) NA_real_ else vv[1L],
       Psi = if (length(gy)) diag(vv[1L + gy], length(gy)) else matrix(0, 0, 0))
}

#' @exportS3Method
init_params.mediation_glm <- function(model_state, X, resp, ...) {
  model_state$parameters <- mediation_glm_init(model_state, X)
  model_state
}

#' @exportS3Method
log_likelihood.mediation_glm <- function(model_state, X, ...) {
  prep <- .mg_prep(model_state, X)
  p <- model_state$parameters
  K <- model_state$n_components
  out <- matrix(0, nrow(prep$s$V), K)
  for (k in seq_len(K)) out[, k] <- .mg_eval(p, prep, k)$ll
  out
}

# Weighted logistic regression by Newton's method from `beta`, the step halved
# until the weighted log-likelihood does not fall. The weights may be negative
# (BCH), so the information is only used while it is positive definite.
.mg_logit_newton <- function(Xd, y, w, beta, max_iter = 25L, tol = 1e-10) {
  obj <- function(b) sum(w * .mg_lbern(y, drop(Xd %*% b)))
  cur <- obj(beta)
  for (it in seq_len(max_iter)) {
    mu <- stats::plogis(drop(Xd %*% beta))
    sc <- drop(crossprod(Xd, w * (y - mu)))
    info <- crossprod(Xd, Xd * (w * mu * (1 - mu)))
    step <- tryCatch(solve(info, sc), error = function(e) NULL)
    if (is.null(step) || !all(is.finite(step))) break
    ok <- FALSE
    for (h in 0:20) {
      cand <- beta + step
      new <- obj(cand)
      if (is.finite(new) && new >= cur - 1e-12) { ok <- TRUE; break }
      step <- step / 2
    }
    if (!ok) break
    done <- max(abs(cand - beta)) < tol
    beta <- cand; cur <- new
    if (done) break
  }
  beta
}

#' @exportS3Method
m_step.mediation_glm <- function(model_state, X, resp, weights = NULL, ...) {
  prep <- .mg_prep(model_state, X)
  s <- prep$s; d <- s$d; tp <- prep$tp
  K <- d$K; D <- d$D; q <- d$q
  p <- model_state$parameters
  W <- if (is.null(weights)) resp else resp * weights
  cs <- identical(model_state$mediator_slopes, "class_specific")
  nbm <- if (cs) K else 1L
  # Long form over (class, case, node): class kk, case ci, mediator mv, weight om.
  kk <- integer(0); ci <- integer(0); mv <- numeric(0); om <- numeric(0)
  for (k in seq_len(K)) {
    ev <- .mg_eval(p, prep, k)
    for (nb in ev$nodes) {
      w <- W[nb$ci, k] * nb$tau
      keep <- w != 0
      kk <- c(kk, rep.int(k, sum(keep))); ci <- c(ci, nb$ci[row(w)[keep]])
      mv <- c(mv, nb$MV[keep]); om <- c(om, w[keep])
    }
  }
  Zl <- s$Z[ci, , drop = FALSE]
  Dk <- matrix(0, length(kk), K); Dk[cbind(seq_along(kk), kk)] <- 1
  sw <- sum(om)
  # Mediator equation
  XM <- cbind(Dk, Zl)
  if (tp$mbin) {
    bm <- .mg_logit_newton(XM, mv, om, c(p$a, p$g))
  } else {
    A <- crossprod(XM, XM * om)
    bm <- drop(tryCatch(solve(A, crossprod(XM, om * mv)),
                        error = function(e) pinv(A) %*% crossprod(XM, om * mv)))
    res <- mv - drop(XM %*% bm)
    p$vm <- max(sum(om * res^2) / sw, 1e-8)
  }
  p$a <- bm[seq_len(K)]; p$g <- bm[K + seq_len(q)]
  # Outcome equations: class dummies, the mediator (pooled or per class), z.
  mcol <- if (cs) Dk * mv else matrix(mv, ncol = 1L)
  U <- cbind(Dk, mcol, Zl)
  put <- function(j, beta) {
    p$cint[, j] <<- beta[seq_len(K)]
    bb <- beta[K + seq_len(nbm)]
    p$b[, j] <<- if (cs) bb else rep(bb, K)
    p$dz[, j] <<- beta[K + nbm + seq_len(q)]
  }
  cur <- function(j) c(p$cint[, j], if (cs) p$b[, j] else p$b[1L, j], p$dz[, j])
  for (j in which(tp$ybin)) {
    ok <- prep$ybo[[j]][ci]
    put(j, .mg_logit_newton(U[ok, , drop = FALSE], s$V[ci[ok], 1L + j], om[ok], cur(j)))
  }
  gy <- prep$gy
  if (length(gy)) {
    # Expected continuous outcomes given what was observed (and the node's
    # mediator); their conditional covariance enters the sums of squares.
    old <- p
    Dg <- length(gy)
    EY <- matrix(s$V[ci, 1L + gy], ncol = Dg)
    Cs <- matrix(0, Dg, Dg)
    pc <- prep$pat_of[ci]
    for (pt in unique(pc)) {
      o <- prep$pats[[pt]]$o
      u <- setdiff(gy, o)
      if (!length(u)) next
      r <- which(pc == pt)
      io <- match(o, gy); iu <- match(u, gy)
      eta <- function(cols) {
        e <- matrix(0, length(r), length(cols))
        for (a in seq_along(cols)) {
          jj <- cols[a]
          e[, a] <- old$cint[kk[r], jj] + old$b[kk[r], jj] * mv[r] +
            (if (q) drop(Zl[r, , drop = FALSE] %*% old$dz[, jj]) else 0)
        }
        e
      }
      Pu <- old$Psi[iu, iu, drop = FALSE]
      if (length(o)) {
        Bt <- solve(old$Psi[io, io, drop = FALSE], old$Psi[io, iu, drop = FALSE])
        EY[r, iu] <- eta(u) + (s$V[ci[r], 1L + o, drop = FALSE] - eta(o)) %*% Bt
        Cu <- Pu - old$Psi[iu, io, drop = FALSE] %*% Bt
      } else {
        EY[r, iu] <- eta(u)
        Cu <- Pu
      }
      Cs[iu, iu] <- Cs[iu, iu] + sum(om[r]) * Cu
    }
    A  <- crossprod(U, U * om)
    B  <- crossprod(U, EY * om)
    bu <- tryCatch(solve(A, B), error = function(e) pinv(A) %*% B)
    for (a in seq_along(gy)) put(gy[a], bu[, a])
    Psi <- (crossprod(EY, EY * om) + Cs - crossprod(bu, B) - crossprod(B, bu) +
              crossprod(bu, A %*% bu)) / sw
    Psi <- (Psi + t(Psi)) / 2
    ev <- eigen(Psi, symmetric = TRUE)
    if (min(ev$values) < 1e-8)
      Psi <- ev$vectors %*% diag(pmax(ev$values, 1e-8), Dg) %*% t(ev$vectors)
    p$Psi <- Psi
  }
  model_state$parameters <- p
  model_state
}

# Exact first derivatives of the block's per-case, per-class log density with
# respect to .mg_pack()'s parameters, by Louis's identity: the node-posterior
# average of the complete-data scores. An n x K x p array, or with `W` (n x K)
# only sum_ik W_ik dl_ik/dtheta.
.mg_grad <- function(m, X, prep = NULL, W = NULL) {
  if (is.null(prep)) prep <- .mg_prep(m, X)
  s <- prep$s; d <- s$d; tp <- prep$tp
  p <- m$parameters
  K <- d$K; D <- d$D; q <- d$q; n <- nrow(s$V); Z <- s$Z
  cs <- identical(m$mediator_slopes, "class_specific")
  nb <- if (cs) K else 1L
  ig <- K + seq_len(q)
  off <- K + q
  ic <- ib <- id <- vector("list", D)
  for (j in seq_len(D)) {
    ic[[j]] <- off + seq_len(K); ib[[j]] <- off + K + seq_len(nb)
    id[[j]] <- off + K + nb + seq_len(q); off <- off + K + nb + q
  }
  ivm <- if (!tp$mbin) { off <- off + 1L; off }
  gy <- prep$gy; Dg <- length(gy)
  ipsi <- matrix(0L, Dg, Dg)
  for (cc in seq_len(Dg)) for (rr in cc:Dg) { off <- off + 1L; ipsi[rr, cc] <- ipsi[cc, rr] <- off }
  npar <- off
  G <- if (is.null(W)) array(0, c(n, K, npar)) else numeric(npar)
  gpos <- match(seq_len(D), gy)
  for (k in seq_len(K)) {
    ev <- .mg_eval(p, prep, k)
    Gk <- if (is.null(W)) matrix(0, n, npar)
    for (nbk in ev$nodes) {
      ci <- nbk$ci; Zi <- Z[ci, , drop = FALSE]
      wk <- if (!is.null(W)) W[ci, k]
      zg <- if (q) drop(Zi %*% p$g) else 0
      mu <- p$a[k] + zg
      for (qq in seq_len(ncol(nbk$MV))) {
        mv <- nbk$MV[, qq]
        tw <- nbk$tau[, qq]
        put <- function(idx, v) {
          if (is.null(W)) {
            Gk[ci, idx] <<- Gk[ci, idx] + v * tw
          } else {
            G[idx] <<- G[idx] + (if (is.matrix(v)) drop(crossprod(v, wk * tw))
                                 else sum(wk * tw * v))
          }
        }
        em <- if (tp$mbin) mv - stats::plogis(mu) else (mv - mu) / p$vm
        put(k, em)
        if (q) put(ig, em * Zi)
        if (!tp$mbin)
          put(ivm, -0.5 / p$vm + 0.5 * (mv - mu)^2 / p$vm^2)
        for (j in which(tp$ybin)) {
          ok <- prep$ybo[[j]][ci]
          eta <- p$cint[k, j] + p$b[k, j] * mv +
            (if (q) drop(Zi %*% p$dz[, j]) else 0)
          e <- ifelse(ok, s$V[ci, 1L + j] - stats::plogis(eta), 0)
          e[!ok] <- 0
          put(ic[[j]][k], e)
          put(ib[[j]][if (cs) k else 1L], e * mv)
          if (q) put(id[[j]], e * Zi)
        }
        if (Dg) {
          pc <- prep$pat_of[ci]
          al <- matrix(0, length(ci), D)
          Ga <- array(0, c(length(ci), Dg, Dg))
          for (pt in unique(pc)) {
            o <- prep$pats[[pt]]$o
            if (!length(o)) next
            r <- which(pc == pt)
            Pm <- chol2inv(chol(p$Psi[gpos[o], gpos[o], drop = FALSE]))
            eta <- sweep(outer(mv[r], p$b[k, o]), 2, p$cint[k, o], "+")
            if (q) eta <- eta + Zi[r, , drop = FALSE] %*% p$dz[, o, drop = FALSE]
            A <- (s$V[ci[r], 1L + o, drop = FALSE] - eta) %*% Pm
            al[r, o] <- A
            for (u in seq_along(o)) for (v in u:length(o)) {
              g <- 0.5 * (A[, u] * A[, v] - Pm[u, v])
              Ga[r, gpos[o[u]], gpos[o[v]]] <- g
              Ga[r, gpos[o[v]], gpos[o[u]]] <- g
            }
          }
          for (j in gy) {
            put(ic[[j]][k], al[, j])
            put(ib[[j]][if (cs) k else 1L], al[, j] * mv)
            if (q) put(id[[j]], al[, j] * Zi)
          }
          for (cc in seq_len(Dg)) for (rr in cc:Dg)
            put(ipsi[rr, cc], if (rr == cc) Ga[, rr, rr] else 2 * Ga[, rr, cc])
        }
      }
    }
    if (is.null(W)) G[, k, ] <- Gk
  }
  G
}

#' @exportS3Method
n_parameters.mediation_glm <- function(model_state, ...) {
  length(.mg_pack(model_state))
}

# Free parameters in the order their standard errors and the joint covariance
# are reported: a (K), g (q); for each outcome j: c_j (K), b_j (1 or K), d_j
# (q); v_M (continuous mediator); the continuous outcomes' Psi, lower
# triangle by column. With nothing binary this is .mp_pack()'s order.
.mg_pack <- function(m) {
  p <- m$parameters
  cs <- identical(m$mediator_slopes, "class_specific")
  D <- ncol(p$cint)
  out <- c(p$a, p$g)
  for (j in seq_len(D))
    out <- c(out, p$cint[, j], if (cs) p$b[, j] else p$b[1L, j], p$dz[, j])
  c(out, if (!.mg_types(m)$mbin) p$vm,
    if (length(p$Psi)) p$Psi[lower.tri(p$Psi, diag = TRUE)])
}

.mg_unpack <- function(m, par) {
  p <- m$parameters
  cs <- identical(m$mediator_slopes, "class_specific")
  K <- length(p$a); D <- ncol(p$cint); q <- length(p$g)
  i <- 0L
  take <- function(n) { v <- par[i + seq_len(n)]; i <<- i + n; v }
  p$a <- take(K); p$g <- take(q)
  for (j in seq_len(D)) {
    p$cint[, j] <- take(K)
    p$b[, j] <- rep_len(take(if (cs) K else 1L), K)
    p$dz[, j] <- take(q)
  }
  if (!.mg_types(m)$mbin) p$vm <- take(1L)
  Dg <- nrow(p$Psi)
  if (Dg) {
    P <- matrix(0, Dg, Dg)
    P[lower.tri(P, diag = TRUE)] <- take(Dg * (Dg + 1L) / 2)
    P <- P + t(P); diag(P) <- diag(P) / 2
    p$Psi <- P
  }
  m$parameters <- p
  m
}

.mg_labels <- function(m) {
  p  <- m$parameters
  tp <- .mg_types(m)
  nm <- m$names %||% list(mediator = "M", outcomes = paste0("Y", seq_len(ncol(p$cint))),
                          covariates = paste0("Z", seq_along(p$g)))
  K  <- length(p$a); D <- ncol(p$cint)
  cs <- identical(m$mediator_slopes, "class_specific")
  M  <- nm$mediator; Zn <- nm$covariates
  lt <- function(v, bin) if (bin) sprintf("logit %s", v) else v
  lab <- c(sprintf("%s: Class %d", lt(M, tp$mbin), seq_len(K)),
           if (length(Zn)) sprintf("%s ON %s", M, Zn))
  for (j in seq_len(D)) {
    Y <- nm$outcomes[j]
    lab <- c(lab, sprintf("%s: Class %d", lt(Y, tp$ybin[j]), seq_len(K)),
             if (cs) sprintf("%s ON %s: Class %d", Y, M, seq_len(K))
             else sprintf("%s ON %s", Y, M),
             if (length(Zn)) sprintf("%s ON %s", Y, Zn))
  }
  if (!tp$mbin) lab <- c(lab, sprintf("Residual variance %s", M))
  gn <- nm$outcomes[!tp$ybin]
  for (cc in seq_along(gn)) for (rr in cc:length(gn))
    lab <- c(lab, if (rr == cc) sprintf("Residual variance %s", gn[rr])
                  else sprintf("%s WITH %s", gn[rr], gn[cc]))
  lab
}
