# ==============================================================================
# S3 Mediation path block: class -> mediator -> distal outcome(s)
# ==============================================================================
#
# One block of a step-3 nested model holding a continuous mediator M and D >= 1
# continuous distal outcomes Y_1..Y_D. Within class k, for a case with
# covariates z,
#
#   M   = a_k + g'z + e_M
#   Y_j = c_jk + b_j(k) M + d_j'z + e_j,
#
# with e_M ~ N(0, v_M) and (e_1..e_D) ~ N(0, Psi), both shared by the classes,
# and b_j either one slope (`mediator_slopes = "pooled"`) or one per class.
# The block's density is the joint normal of (M, Y) these equations imply:
#
#   mean (mu_M, c_jk + b_j mu_M + d_j'z),  mu_M = a_k + g'z,
#   cov  [v_M, v_M b'; v_M b, v_M b b' + Psi].
#
# A case contributes the density of whichever of M, Y_1..Y_D it has, so a
# missing mediator with the outcome observed, or a missing outcome, is handled
# by full-information maximum likelihood: the marginal of a normal is a normal
# (Little & Rubin, 2002). With everything observed the density factors as
# f(M) f(Y | M), and maximising it is two weighted regressions and a residual
# covariance; with something missing the M-step is the same regressions on
# the expected sufficient statistics given what was observed, which raises
# the weighted log-likelihood every time it is applied (Dempster, Laird &
# Rubin, 1977; Meng & Rubin, 1993), so the outer EM of the step 3 converges to
# the full-information maximum.
#
# Data columns, in order: M, Y_1..Y_D, then the covariates z (shared by M and
# every Y, slopes pooled across classes).
# ==============================================================================

mediation_path_model <- function(n_components, n_outcomes = 1L,
                                 mediator_slopes = "pooled", types = NULL,
                                 n_mediators = 1L, variances = "equal", ...) {
  types <- types %||% rep("gaussian", n_outcomes + n_mediators)
  state <- list(n_components = n_components, n_outcomes = as.integer(n_outcomes),
                n_mediators = as.integer(n_mediators),
                mediator_slopes = mediator_slopes, types = types,
                variances = variances, parameters = list())
  # A binary mediator or outcome is fitted by the generalised-linear sibling
  # (R/mediation_glm.R), several continuous mediators by R/mediation_multi.R,
  # several continuous mediators with a binary outcome by R/mediation_mglm.R;
  # every "mediation_path" caller accepts all three. Residual (co)variances
  # that differ by class are carried by R/mediation_multi.R, one mediator
  # being its P = 1 case.
  multi <- n_mediators > 1L || identical(variances, "class_specific")
  class(state) <- c(if (n_mediators > 1L && any(types == "binary")) "mediation_mglm",
                    if (any(types == "binary")) "mediation_glm",
                    if (multi) "mediation_multi",
                    "mediation_path", "emission")
  state
}

# Columns of M and the Y's (the block's outcomes) and of the covariates.
.mp_dims <- function(m, X) {
  D <- m$n_outcomes
  list(D = D, K = m$n_components, dep = seq_len(D + 1L),
       q = ncol(X) - D - 1L)
}

.mp_split <- function(m, X) {
  d <- .mp_dims(m, X)
  X <- as.matrix(X)
  Z <- if (d$q > 0L) complete_covariates(X[, -d$dep, drop = FALSE])
       else matrix(0, nrow(X), 0L)
  list(V = X[, d$dep, drop = FALSE], Z = Z, d = d)
}

# Class-k implied mean (n x (D+1)) and covariance ((D+1) x (D+1)).
.mp_moments <- function(p, Z, k) {
  D  <- ncol(p$cint)
  zg <- if (ncol(Z)) drop(Z %*% p$g) else numeric(nrow(Z))
  mm <- p$a[k] + zg
  my <- sweep(outer(mm, p$b[k, ]), 2, p$cint[k, ], "+")
  if (ncol(Z)) my <- my + Z %*% p$dz
  b <- p$b[k, ]
  S <- matrix(0, D + 1L, D + 1L)
  S[1, 1] <- p$vm
  S[1, -1] <- S[-1, 1] <- p$vm * b
  S[-1, -1] <- p$vm * tcrossprod(b) + p$Psi
  list(mean = cbind(mm, my, deparse.level = 0), cov = S)
}

# Rows grouped by which of M, Y_1..Y_D they observe.
.mp_patterns <- function(V) {
  O   <- !is.na(V)
  key <- as.vector(O %*% (2^(seq_len(ncol(V)) - 1L)))
  # At most 2^(D+1) patterns, so one comparison per pattern beats split(),
  # whose factor() conversion dominated the standard errors' cost.
  lapply(sort(unique(key)), function(v) {
    rows <- which(key == v)
    list(rows = rows, o = which(O[rows[1L], ]))
  })
}

#' @exportS3Method
init_params.mediation_path <- function(model_state, X, resp, ...) {
  s <- .mp_split(model_state, X); d <- s$d
  K <- d$K; D <- d$D; q <- d$q
  mv <- colMeans(s$V, na.rm = TRUE)
  vv <- apply(s$V, 2, stats::var, na.rm = TRUE)
  model_state$parameters <- list(
    a = rep(mv[1L], K), g = numeric(q),
    cint = matrix(mv[-1L], K, D, byrow = TRUE),
    b = matrix(0, K, D), dz = matrix(0, q, D),
    vm = vv[1L], Psi = diag(vv[-1L], D))
  model_state
}

#' @exportS3Method
log_likelihood.mediation_path <- function(model_state, X, ...) {
  s <- .mp_split(model_state, X); d <- s$d
  p <- model_state$parameters
  n <- nrow(s$V)
  out <- matrix(0, n, d$K)
  pats <- .mp_patterns(s$V)
  for (k in seq_len(d$K)) {
    mo <- .mp_moments(p, s$Z, k)
    for (pt in pats) {
      o <- pt$o
      if (!length(o)) next
      r  <- pt$rows
      R  <- tryCatch(chol(mo$cov[o, o, drop = FALSE]), error = function(e) NULL)
      if (is.null(R)) { out[r, k] <- -1e300; next }
      E  <- s$V[r, o, drop = FALSE] - mo$mean[r, o, drop = FALSE]
      Q  <- backsolve(R, t(E), transpose = TRUE)
      out[r, k] <- -0.5 * colSums(Q^2) - sum(log(diag(R))) -
        0.5 * length(o) * log(2 * pi)
    }
  }
  out
}

# Per class: the expected (M, Y) given what is observed and the conditional
# covariance of what is not, as n-vectors/matrices (zero spread where observed).
.mp_expect <- function(p, V, Z, k, pats, mo = .mp_moments(p, Z, k)) {
  n <- nrow(V); P <- ncol(V)
  EV <- V
  CV <- array(0, c(n, P, P))
  for (pt in pats) {
    o <- pt$o; u <- setdiff(seq_len(P), o)
    if (!length(u)) next
    r <- pt$rows
    S <- mo$cov
    if (length(o)) {
      Soo <- S[o, o, drop = FALSE]
      Bt  <- solve(Soo, S[o, u, drop = FALSE])          # |o| x |u|
      dev <- V[r, o, drop = FALSE] - mo$mean[r, o, drop = FALSE]
      EV[r, u] <- mo$mean[r, u, drop = FALSE] + dev %*% Bt
      Cu <- S[u, u, drop = FALSE] - S[u, o, drop = FALSE] %*% Bt
    } else {
      EV[r, u] <- mo$mean[r, u, drop = FALSE]
      Cu <- S[u, u, drop = FALSE]
    }
    for (a in seq_along(u)) for (b in seq_along(u))
      CV[r, u[a], u[b]] <- Cu[a, b]
  }
  list(EV = EV, CV = CV)
}

#' @exportS3Method
m_step.mediation_path <- function(model_state, X, resp, weights = NULL, ...) {
  s <- .mp_split(model_state, X); d <- s$d
  K <- d$K; D <- d$D; q <- d$q; n <- nrow(s$V)
  p <- model_state$parameters
  W <- if (is.null(weights)) resp else resp * weights
  pats <- .mp_patterns(s$V)
  any_miss <- anyNA(s$V)
  cs <- identical(model_state$mediator_slopes, "class_specific")
  nbm <- if (cs) K else 1L
  # Design of the mediator equation: class dummies, then z.
  pm <- K + q
  # Design of the outcome equations: class dummies, M (pooled, or one column
  # per class), then z.
  pu <- K + nbm + q
  AM <- matrix(0, pm, pm); bM <- numeric(pm)
  AU <- matrix(0, pu, pu); BU <- matrix(0, pu, D)
  SyyW <- matrix(0, D, D); sw <- 0
  ex <- vector("list", K)
  for (k in seq_len(K)) {
    wk <- W[, k]
    ex[[k]] <- if (any_miss) .mp_expect(p, s$V, s$Z, k, pats)
               else list(EV = s$V, CV = NULL)
    EV <- ex[[k]]$EV
    em <- EV[, 1L]; ey <- EV[, -1L, drop = FALSE]
    vmk <- if (any_miss) ex[[k]]$CV[, 1L, 1L] else 0
    xm <- cbind(matrix(rep(diag(K)[k, ], each = n), n, K), s$Z)
    AM <- AM + crossprod(xm, xm * wk)
    bM <- bM + drop(crossprod(xm, wk * em))
    mcol <- if (cs) { mc <- matrix(0, n, K); mc[, k] <- em; mc } else
      matrix(em, n, 1L)
    U <- cbind(matrix(rep(diag(K)[k, ], each = n), n, K), mcol, s$Z)
    AU <- AU + crossprod(U, U * wk)
    BU <- BU + crossprod(U, ey * wk)
    SyyW <- SyyW + crossprod(ey, ey * wk)
    if (any_miss) {
      jm <- K + if (cs) k else 1L
      AU[jm, jm] <- AU[jm, jm] + sum(wk * vmk)
      cmy <- matrix(ex[[k]]$CV[, 1L, -1L], n, D)
      BU[jm, ] <- BU[jm, ] + colSums(wk * cmy)
      for (a in seq_len(D)) for (b in seq_len(D))
        SyyW[a, b] <- SyyW[a, b] + sum(wk * ex[[k]]$CV[, a + 1L, b + 1L])
    }
    sw <- sw + sum(wk)
  }
  solve_safe <- function(A, B) tryCatch(solve(A, B), error = function(e) pinv(A) %*% B)
  bm <- unname(drop(solve_safe(AM, bM)))
  bu <- unname(solve_safe(AU, BU))
  # Residual variance of M and residual covariance of the Y's at the new
  # coefficients, from the same expected sufficient statistics.
  ssm <- 0
  for (k in seq_len(K)) {
    wk <- W[, k]
    xm <- cbind(matrix(rep(diag(K)[k, ], each = n), n, K), s$Z)
    res <- ex[[k]]$EV[, 1L] - drop(xm %*% bm)
    ssm <- ssm + sum(wk * (res^2 + if (any_miss) ex[[k]]$CV[, 1L, 1L] else 0))
  }
  Psi <- (SyyW - crossprod(bu, BU) - crossprod(BU, bu) +
            crossprod(bu, AU %*% bu)) / sw
  Psi <- (Psi + t(Psi)) / 2
  ev <- eigen(Psi, symmetric = TRUE)
  if (min(ev$values) < 1e-8)
    Psi <- ev$vectors %*% diag(pmax(ev$values, 1e-8), D) %*% t(ev$vectors)

  p$a  <- bm[seq_len(K)]
  p$g  <- bm[K + seq_len(q)]
  p$vm <- max(ssm / sw, 1e-8)
  p$cint <- bu[seq_len(K), , drop = FALSE]
  bb <- bu[K + seq_len(nbm), , drop = FALSE]
  p$b  <- if (cs) bb else matrix(bb, K, D, byrow = TRUE)
  p$dz <- bu[K + nbm + seq_len(q), , drop = FALSE]
  p$Psi <- Psi
  model_state$parameters <- p
  model_state
}

# Exact first derivatives of the block's per-case, per-class log-density with
# respect to .mp_pack()'s parameters: an n x K x p array. For the observed
# entries o of a case, with residual r = x_o - mu_o and P = S_oo^{-1},
#
#   dl/dmu_o = P r = alpha,    dl/dS_oo = (alpha alpha' - P) / 2 = Gamma,
#
# (zero for what is not observed), carried to the parameters through
# mu_M = a_k + g'z, mu_Yj = c_jk + b_j mu_M + d_j'z and
# S = [v_M, v_M b'; v_M b, v_M b b' + Psi]. The standard errors take second
# derivatives as differences of these (.nested_derivs()), which costs 2p
# evaluations where differencing the density itself costs about 2p^2.
.mp_grad <- function(m, X, prep = NULL, W = NULL) {
  if (inherits(m, "mediation_mglm")) return(.mx_grad(m, X, prep, W))
  if (inherits(m, "mediation_multi")) return(.mm_grad(m, X, prep, W))
  if (inherits(m, "mediation_glm")) return(.mg_grad(m, X, prep, W))
  if (is.null(prep)) prep <- .mp_prep(m, X)
  if (!is.null(W)) {
    # Only the weighted sum is wanted (the standard errors' 2p differences).
    # The block is the several-mediator block at P = 1, same density, order
    # and derivatives, and that block forms the weighted sum without the
    # per-case arrays.
    pm <- prep
    pm$s$d$P <- 1L
    pm$Z1 <- cbind(1, prep$s$Z)
    return(.mm_grad(.mp_as_multi(m), X, pm, W))
  }
  s <- prep$s; d <- s$d; pats <- prep$pats
  p <- m$parameters
  K <- d$K; D <- d$D; q <- d$q; n <- nrow(s$V); P <- D + 1L
  cs <- identical(m$mediator_slopes, "class_specific")
  nb <- if (cs) K else 1L
  # positions in the packed vector
  ig <- K + seq_len(q)
  off <- K + q
  ic <- ib <- id <- vector("list", D)
  for (j in seq_len(D)) {
    ic[[j]] <- off + seq_len(K); ib[[j]] <- off + K + seq_len(nb)
    id[[j]] <- off + K + nb + seq_len(q); off <- off + K + nb + q
  }
  ivm <- off + 1L
  ipsi <- matrix(0L, D, D); k0 <- ivm
  for (cc in seq_len(D)) for (rr in cc:D) { k0 <- k0 + 1L; ipsi[rr, cc] <- ipsi[cc, rr] <- k0 }
  npar <- k0
  # With `W` (n x K) only sum_ik W_ik dl_ik/dtheta is wanted, which is all the
  # second derivatives need; the full array is not built.
  G <- if (is.null(W)) array(0, c(n, K, npar)) else numeric(npar)
  ga <- function(u, v) (u - 1L) * P + v        # column of Gamma[u, v]
  for (k in seq_len(K)) {
    mo <- .mp_moments(p, s$Z, k)
    al <- matrix(0, n, P)                      # alpha, full width
    Ga <- matrix(0, n, P * P)                  # Gamma, full width, column-wise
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
    b <- p$b[k, ]
    Gk <- if (is.null(W)) matrix(0, n, npar)
    wk <- if (!is.null(W)) W[, k]
    put <- function(idx, v) {
      if (is.null(W)) Gk[, idx] <<- v
      else G[idx] <<- G[idx] + (if (is.matrix(v)) drop(crossprod(v, wk)) else sum(wk * v))
    }
    gm <- al[, 1L] + drop(al[, -1L, drop = FALSE] %*% b)   # dl/d mu_M, total
    put(k, gm)
    if (q) put(ig, gm * s$Z)
    mM <- mo$mean[, 1L]
    for (j in seq_len(D)) {
      gy <- al[, j + 1L]
      put(ic[[j]][k], gy)
      if (q) put(id[[j]], gy * s$Z)
      # b_j: through the mean (mu_M) and the covariance (v_M terms)
      cov_part <- Ga[, ga(1L, j + 1L)] +
        drop(Ga[, ga(j + 1L, seq_len(D) + 1L), drop = FALSE] %*% b)
      put(ib[[j]][if (cs) k else 1L], gy * mM + 2 * p$vm * cov_part)
    }
    w <- c(1, b)
    put(ivm, drop(Ga %*% as.vector(outer(w, w))))
    for (cc in seq_len(D)) for (rr in cc:D)
      put(ipsi[rr, cc], if (rr == cc) Ga[, ga(rr + 1L, rr + 1L)]
                        else 2 * Ga[, ga(rr + 1L, cc + 1L)])
    if (is.null(W)) G[, k, ] <- Gk
  }
  G
}

# The data side of .mp_grad(), which does not move with the parameters: the
# split into mediator/outcomes and covariates, and the missing-data patterns.
.mp_prep <- function(m, X) {
  if (inherits(m, "mediation_mglm")) return(.mx_prep(m, X))
  if (inherits(m, "mediation_multi")) return(.mm_prep(m, X))
  if (inherits(m, "mediation_glm")) return(.mg_prep(m, X))
  s <- .mp_split(m, X)
  list(s = s, pats = .mp_patterns(s$V))
}

# The one-mediator block restated as R/mediation_multi.R's block with P = 1:
# the same density, parameter order and derivatives.
.mp_as_multi <- function(m) {
  p <- m$parameters
  K <- length(p$a); D <- ncol(p$cint)
  mm <- m
  mm$n_mediators <- 1L
  class(mm) <- c("mediation_multi", class(m))
  mm$parameters <- list(A = matrix(p$a, K, 1L), G = matrix(p$g, ncol = 1L),
                        Sm = matrix(p$vm), cint = p$cint,
                        b = array(p$b, c(K, D, 1L)), dz = p$dz, Psi = p$Psi)
  mm
}

#' @exportS3Method
n_parameters.mediation_path <- function(model_state, ...) {
  p <- model_state$parameters
  K <- model_state$n_components; D <- model_state$n_outcomes
  q <- length(p$g)
  nb <- if (identical(model_state$mediator_slopes, "class_specific")) K else 1L
  K + q + D * (K + nb + q) + 1L + D * (D + 1L) / 2
}

# The block's free parameters on their natural scale, in the order its
# standard errors and the joint covariance are reported in: a (K), g (q);
# for each outcome j: c_j (K), b_j (1 or K), d_j (q); v_M; Psi's lower
# triangle by column.
.mp_pack <- function(m) {
  if (inherits(m, "mediation_mglm")) return(.mx_pack(m))
  if (inherits(m, "mediation_multi")) return(.mm_pack(m))
  if (inherits(m, "mediation_glm")) return(.mg_pack(m))
  p <- m$parameters
  cs <- identical(m$mediator_slopes, "class_specific")
  D <- ncol(p$cint)
  out <- c(p$a, p$g)
  for (j in seq_len(D))
    out <- c(out, p$cint[, j], if (cs) p$b[, j] else p$b[1L, j], p$dz[, j])
  c(out, p$vm, p$Psi[lower.tri(p$Psi, diag = TRUE)])
}

.mp_unpack <- function(m, par) {
  if (inherits(m, "mediation_mglm")) return(.mx_unpack(m, par))
  if (inherits(m, "mediation_multi")) return(.mm_unpack(m, par))
  if (inherits(m, "mediation_glm")) return(.mg_unpack(m, par))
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
  p$vm <- take(1L)
  P <- matrix(0, D, D)
  P[lower.tri(P, diag = TRUE)] <- take(D * (D + 1L) / 2)
  P <- P + t(P); diag(P) <- diag(P) / 2
  p$Psi <- P
  m$parameters <- p
  m
}

# Labels for .mp_pack()'s order, from the block's variable names.
.mp_labels <- function(m) {
  if (inherits(m, "mediation_mglm")) return(.mx_labels(m))
  if (inherits(m, "mediation_multi")) return(.mm_labels(m))
  if (inherits(m, "mediation_glm")) return(.mg_labels(m))
  p  <- m$parameters
  nm <- m$names %||% list(mediator = "M", outcomes = paste0("Y", seq_len(ncol(p$cint))),
                          covariates = paste0("Z", seq_along(p$g)))
  K  <- length(p$a); D <- ncol(p$cint)
  cs <- identical(m$mediator_slopes, "class_specific")
  M  <- nm$mediator; Zn <- nm$covariates
  lab <- c(sprintf("%s: Class %d", M, seq_len(K)),
           if (length(Zn)) sprintf("%s ON %s", M, Zn))
  for (j in seq_len(D)) {
    Y <- nm$outcomes[j]
    lab <- c(lab, sprintf("%s: Class %d", Y, seq_len(K)),
             if (cs) sprintf("%s ON %s: Class %d", Y, M, seq_len(K))
             else sprintf("%s ON %s", Y, M),
             if (length(Zn)) sprintf("%s ON %s", Y, Zn))
  }
  lab <- c(lab, sprintf("Residual variance %s", M))
  for (cc in seq_len(D)) for (rr in cc:D)
    lab <- c(lab, if (rr == cc) sprintf("Residual variance %s", nm$outcomes[rr])
                  else sprintf("%s WITH %s", nm$outcomes[rr], nm$outcomes[cc]))
  lab
}
