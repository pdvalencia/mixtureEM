# ==============================================================================
# Fixed values and equalities on a latent profile model with residual
# covariances
# ==============================================================================
#
# The structured-normal emission (R/structured_normal.R) on fit_mixture()'s
# latent profile route holds three parameter matrices: the class means
# `alpha` (K x J), the variances `theta` (K x J) and the free residual
# covariances `theta_cov` (K x P, one column per freed pair). A constraint on
# any cell of them -- a row of `fit_mixture(constraints = )`, or the equality
# of one cell across the groups of a multiple-group model -- is kept as the
# same grids the other families use (R/constraints.R): `fixed` (value or NA),
# `tie` (group id or NA), `label`, and `slot`, the coordinate the cell reads.
# The classes-equal switches (`variances_equal`, `covariances_equal`) are
# ties of whole columns there, with no label.
#
# Two consumers read the grids.
#
#   * The M-step. The means take generalised least squares on the class's
#     filled-in moments with the constrained cells pooled across the classes
#     (or items) they tie, each class weighted by its own precision; the
#     variances and covariances are climbed by the emission's own Newton step,
#     in which a fixed cell is no coordinate and a tie is one
#     (.sn_cov_step()). Each half is the exact constrained maximiser given the
#     other (ECM), so EM stays monotone.
#   * The packing behind the Newton finish, the information matrix and the
#     step-3 corrections. The emission's own packing (.qn_pack_sn_full(),
#     R/qn_pack.R) is kept as it is; the map below takes its vector to the
#     constrained coordinates and back, sums the scores and curvature onto
#     them, and gives a fixed cell its value. Nothing downstream needs to know.

.sn_cons_kinds <- c(mean = "alpha", variance = "theta", covariance = "theta_cov",
                    loading = "lambda")

# The constraint grids of a structured-normal state, or NULL. A user's table
# lives in `constraints`; the across-group ties of a multiple-group model in
# `sn_ties`. On a factor mixture the table's grids already hold the
# identification ties as well (.fmm_grids()); elsewhere the two are never
# combined.
.sn_cons <- function(ms) {
  g <- ms$constraints$grids %||% ms$sn_ties$grids
  if (is.null(g) || is.null(g$alpha)) NULL else g
}

# Build the grids from per-matrix `fixed` values and `lab` labels (each the
# matrix's shape, NA where unconstrained). Cells sharing a label are tied, and
# so is every column a classes-equal switch shares. Ties are found by union-
# find over every cell of the three matrices, so a label and a switch that
# overlap merge into one tie.
.sn_cons_grids <- function(ms, fixed, lab) {
  K <- ms$n_components
  # A factor mixture's free loadings (R/factor_mixture.R), one column per
  # free cell of Lambda in .fmm_lambda_cells()'s order, one row per class even
  # when the classes share them (`loadings_equal` is then a tie of each
  # column, as `variances_equal` is of Theta's).
  nl0 <- if (is.null(ms$fmm)) 0L else sum(ms$fmm$lambda_free)
  dims <- list(alpha = c(K, ncol(ms$design)), theta = c(K, nrow(ms$design)),
               theta_cov = c(K, NROW(ms$theta_pairs)), lambda = c(K, nl0))
  sizes <- vapply(dims, prod, numeric(1))
  off <- c(0, cumsum(sizes))[seq_along(sizes)]
  names(off) <- names(dims)
  N <- sum(sizes)
  parent <- seq_len(N)
  find <- function(i) { while (parent[i] != i) i <- parent[i]; i }
  join <- function(ids) {
    if (length(ids) < 2L) return(invisible())
    r <- vapply(ids, find, 1)
    parent[r] <<- r[1L]
  }
  cell <- function(nm, k, j) off[[nm]] + (j - 1L) * K + k
  if (isTRUE(ms$theta_equal))
    for (j in seq_len(dims$theta[2])) join(cell("theta", seq_len(K), j))
  if (dims$theta_cov[2] && .sn_cov_equal(ms))
    for (j in seq_len(dims$theta_cov[2])) join(cell("theta_cov", seq_len(K), j))
  if (nl0 && !.fmm_by_class(ms))
    for (j in seq_len(nl0)) join(cell("lambda", seq_len(K), j))
  for (nm in names(dims)) {
    L <- lab[[nm]]
    if (is.null(L)) next
    for (l in unique(L[!is.na(L)]))
      join(off[[nm]] + which(L == l))
  }
  root <- vapply(seq_len(N), find, 1)
  size <- tabulate(match(root, unique(root)))[match(root, unique(root))]
  out <- list()
  for (nm in names(dims)) {
    ids <- off[[nm]] + seq_len(sizes[[nm]])
    fx  <- fixed[[nm]] %||% matrix(NA_real_, dims[[nm]][1], dims[[nm]][2])
    lb  <- lab[[nm]] %||% matrix(NA_character_, dims[[nm]][1], dims[[nm]][2])
    r   <- root[ids]
    tied <- size[ids] > 1L
    tie <- matrix(NA_integer_, dims[[nm]][1], dims[[nm]][2])
    tie[tied] <- match(r[tied], unique(r[tied]))
    g <- list(fixed = matrix(fx, dims[[nm]][1]), tie = tie,
              label = matrix(lb, dims[[nm]][1]))
    g$slot   <- .constraints_slots(g)
    g$n_slot <- max(c(0L, g$slot), na.rm = TRUE)
    out[[nm]] <- g
  }
  out
}

# Put a state on its constraint surface: fixed cells at their values, a tie's
# cells at their average.
.sn_cons_enforce <- function(ms) {
  gs <- .sn_cons(ms)
  if (is.null(gs)) return(ms)
  for (nm in names(gs)) {
    P <- if (nm == "lambda") .fmm_lam_mat(ms) else ms$parameters[[nm]]
    if (is.null(P) || !length(P)) next
    g <- gs[[nm]]
    ok <- !is.na(g$tie)
    if (any(ok)) P[ok] <- stats::ave(P[ok], g$tie[ok])
    f <- !is.na(g$fixed)
    P[f] <- g$fixed[f]
    if (nm == "lambda") ms <- .fmm_lam_mat_set(ms, P) else ms$parameters[[nm]] <- P
  }
  ms
}

# The map from .qn_pack_sn_full()'s vector to the constrained coordinates:
# for each entry of the full vector its coordinate (NA when fixed) and, for a
# fixed one, its value on the packing's scale (a variance as its log standard
# deviation). The full vector is the class means, then the variances it
# packs (one row when they are shared by the classes), then the covariances
# (likewise), each column by column. Only on the latent profile route, where
# there is no random effect and no growth regression.
.sn_cons_map <- function(ms) {
  gs <- .sn_cons(ms)
  if (is.null(gs)) return(NULL)
  th <- .qn_sn_theta_dims(ms)
  a <- gs$alpha; t <- gs$theta; cv <- gs$theta_cov
  pick <- function(g, rows, base, tf) list(
    slot = as.vector(g$slot[rows, , drop = FALSE]) + base,
    fixed = tf(as.vector(g$fixed[rows, , drop = FALSE])))
  pa <- pick(a, seq_len(nrow(a$slot)), 0L, identity)
  # A factor mixture (R/factor_mixture.R) packs its Psi between the means and
  # the variances, which passes through as coordinates of its own, and its
  # loadings last: one row of the loading grid when the classes share them
  # (.fmm_lam_vec()'s order), every class's row in turn when they do not.
  np <- .sn_cons_n_psi(ms)
  pp <- list(slot = a$n_slot + seq_len(np), fixed = rep(NA_real_, np))
  pt <- pick(t, th$rows, a$n_slot + np,
             if (isTRUE(ms$theta_nat)) identity else function(v) 0.5 * log(v))
  pc <- if (length(cv$slot)) pick(cv, th$crows, a$n_slot + np + t$n_slot, identity) else
    list(slot = integer(0), fixed = numeric(0))
  n0 <- a$n_slot + np + t$n_slot + cv$n_slot
  gl <- gs$lambda
  pl <- if (is.null(gl) || !length(gl$slot)) list(slot = integer(0), fixed = numeric(0))
  else if (.fmm_by_class(ms))
    list(slot = as.vector(t(gl$slot)) + n0, fixed = as.vector(t(gl$fixed)))
  else list(slot = gl$slot[1L, ] + n0, fixed = gl$fixed[1L, ])
  list(slot = c(pa$slot, pp$slot, pt$slot, pc$slot, pl$slot),
       fixed = c(pa$fixed, pp$fixed, pt$fixed, pc$fixed, pl$fixed),
       n = n0 + (gl$n_slot %||% 0L))
}

# How many entries .qn_pack_sn_full() gives Psi (none without random effects).
.sn_cons_n_psi <- function(ms) {
  q <- length(ms$r_cols)
  if (!q) return(0L)
  if (!is.null(ms$psi_fixed)) return(.sn_psi_slots(ms)$n)
  K <- ms$n_components
  switch(.sn_psi_type(ms),
         equal = q * (q + 1L) / 2L,
         variances = if (q > 1L) K * q + q * (q - 1L) / 2L else K,
         K * q * (q + 1L) / 2L)
}

# The full-to-constrained matrix: column s sums every full entry reading
# coordinate s. `extra` trailing coordinates (the class-size logits a
# curvature carries) pass through unchanged.
.sn_cons_E <- function(mp, extra = 0L) {
  nb <- length(mp$slot)
  E <- matrix(0, nb + extra, mp$n + extra)
  ok <- which(!is.na(mp$slot))
  E[cbind(ok, mp$slot[ok])] <- 1
  if (extra) E[cbind(nb + seq_len(extra), mp$n + seq_len(extra))] <- 1
  E
}

.qn_pack_sn <- function(ms) {
  # A second-order growth model packs its own parameters (R/second_order.R).
  if (!is.null(ms$sog)) return(.sog_pack(ms))
  f  <- .qn_pack_sn_full(ms)
  mp <- .sn_cons_map(ms)
  if (is.null(mp)) return(f)
  ok <- !is.na(mp$slot)
  par <- numeric(mp$n); kind <- character(mp$n)
  par[mp$slot[ok]]  <- f$par[ok]
  kind[mp$slot[ok]] <- f$kind[ok]
  list(par = par, kind = kind)
}

.qn_unpack_sn <- function(ms, par) {
  if (!is.null(ms$sog)) return(.sog_unpack(ms, par))
  mp <- .sn_cons_map(ms)
  if (is.null(mp)) return(.qn_unpack_sn_full(ms, par))
  base <- mp$fixed
  ok <- !is.na(mp$slot)
  base[ok] <- par[mp$slot[ok]]
  .qn_unpack_sn_full(ms, base)
}

.qn_sn_scores <- function(ms, X, R) {
  if (!is.null(ms$sog)) return(.sog_scores(ms, X, R))
  S  <- .qn_sn_scores_full(ms, X, R)
  mp <- .sn_cons_map(ms)
  if (is.null(mp)) S else S %*% .sn_cons_E(mp)
}

.qn_sn_hessian <- function(ms, X, R, w, weights, sm_rows = NULL,
                           sm_curv = NULL) {
  if (!is.null(ms$sog)) return(.sog_hessian(ms, X, R, w, weights, sm_rows, sm_curv))
  out <- .qn_sn_hessian_full(ms, X, R, w, weights, sm_rows, sm_curv)
  mp  <- .sn_cons_map(ms)
  if (is.null(mp) || is.null(out)) return(out)
  E <- .sn_cons_E(mp, ncol(out$H) - length(mp$slot))
  list(H = crossprod(E, out$H %*% E), S = out$S %*% E)
}

.sn_theta_prior_gh <- function(ms, s2) {
  out <- .sn_theta_prior_gh_full(ms, s2)
  mp  <- .sn_cons_map(ms)
  if (is.null(mp) || is.null(out)) return(out)
  E <- .sn_cons_E(mp)
  list(g = as.vector(crossprod(E, out$g)), H = crossprod(E, out$H %*% E))
}

# Add `val` into `g` at `idx`, skipping NA and summing repeated indices.
.sn_add_at <- function(g, idx, val) {
  ok <- !is.na(idx)
  if (!any(ok)) return(g)
  s <- rowsum(val[ok], idx[ok])
  i <- as.integer(rownames(s))
  g[i] <- g[i] + s[, 1L]
  g
}

# The constrained class means given the current Sigma: with yb_k the class's
# filled-in mean profile, n_k its size and P_k = Sigma_k^-1, maximise
# -sum_k n_k (yb_k - L a_k)' P_k (yb_k - L a_k) / 2 over a_k = f_k + E_k u. A
# coordinate no class with data reads keeps its value. Returns `cm` with the
# means and the cross-products about them replaced.
.sn_cons_alpha_step <- function(ms, cm, ga) {
  K <- ms$n_components; L <- ms$design; p <- ncol(L)
  ns <- ga$n_slot
  alpha <- ms$parameters$alpha
  old <- numeric(ns)
  for (k in seq_len(K)) {
    sl <- ga$slot[k, ]; ok <- !is.na(sl)
    old[sl[ok]] <- alpha[k, ok]
  }
  A <- matrix(0, ns, ns); b <- numeric(ns)
  live <- which(cm$n > 1e-8)
  for (k in live) {
    ch <- .sn_chol(.sn_sigma(ms, k))
    if (is.null(ch)) return(NULL)
    P  <- chol2inv(ch)
    # On group-padded data (.sn_complete_moments_blocks()) each group's
    # block carries its own size; P_k is block diagonal, so n_k P_k becomes
    # D^1/2 P_k D^1/2 with D the columns' sizes.
    P  <- if (is.null(cm$colw)) cm$n[k] * P else
      P * sqrt(outer(cm$colw[, k], cm$colw[, k]))
    LPL <- crossprod(L, P %*% L)
    f0 <- ga$fixed[k, ]; f0[is.na(f0)] <- 0
    sl <- ga$slot[k, ]; ok <- which(!is.na(sl))
    E  <- matrix(0, p, ns); E[cbind(ok, sl[ok])] <- 1
    A  <- A + crossprod(E, LPL %*% E)
    b  <- b + as.vector(crossprod(E, crossprod(L, P %*% (cm$yb[, k] -
                                                         L %*% f0))))
  }
  empty <- diag(A) <= 1e-12
  if (any(empty)) {
    A[empty, ] <- 0; A[, empty] <- 0
    diag(A)[empty] <- 1; b[empty] <- old[empty]
  }
  u <- tryCatch(solve(A, b), error = function(e) NULL)
  if (is.null(u) || !all(is.finite(u))) return(NULL)
  for (k in seq_len(K)) {
    sl <- ga$slot[k, ]; ok <- !is.na(sl)
    a <- ga$fixed[k, ]; a[ok] <- u[sl[ok]]
    alpha[k, ] <- a
  }
  if (!is.null(cm$colw)) return(.sn_blocks_S(cm, alpha))
  cm$alpha <- alpha
  for (k in live) {
    m  <- as.vector(L %*% alpha[k, ])
    yb <- cm$yb[, k]
    cm$S[[k]] <- cm$M2[[k]] - cm$n[k] * (outer(yb, m) + outer(m, yb) - outer(m, m))
  }
  cm
}

# The same constrained means from a growth model's normal equations: class k
# maximises -a_k' A_k a_k / 2 + rhs_k' a_k (R/structured_normal.R's
# .sn_solve_coef(), without growth covariates), and with a_k = f_k + E_k u
# the classes' systems add on u. A coordinate no class with cases reads
# keeps its value.
.sn_cons_solve_coef <- function(ms, A_k, rhs_k, den, ga) {
  K <- ms$n_components; p <- ncol(ms$design)
  alpha <- ms$parameters$alpha
  ns <- ga$n_slot
  old <- numeric(ns)
  for (k in seq_len(K)) {
    sl <- ga$slot[k, ]; ok <- !is.na(sl)
    old[sl[ok]] <- alpha[k, ok]
  }
  A <- matrix(0, ns, ns); b <- numeric(ns)
  for (k in which(den > 1e-8)) {
    f0 <- ga$fixed[k, ]; f0[is.na(f0)] <- 0
    sl <- ga$slot[k, ]; ok <- which(!is.na(sl))
    E  <- matrix(0, p, ns); E[cbind(ok, sl[ok])] <- 1
    A  <- A + crossprod(E, A_k[[k]] %*% E)
    b  <- b + as.vector(crossprod(E, rhs_k[[k]] - A_k[[k]] %*% f0))
  }
  empty <- diag(A) <= 1e-12
  if (any(empty)) {
    A[empty, ] <- 0; A[, empty] <- 0
    diag(A)[empty] <- 1; b[empty] <- old[empty]
  }
  u <- tryCatch(solve(A, b), error = function(e) NULL)
  if (!is.null(u) && all(is.finite(u)))
    for (k in seq_len(K)) {
      sl <- ga$slot[k, ]; ok <- !is.na(sl)
      a <- ga$fixed[k, ]; a[ok] <- u[sl[ok]]
      alpha[k, ] <- a
    }
  list(alpha = alpha, gamma = ms$parameters$gamma)
}

# n_parameters(): the coordinates.
.sn_cons_n <- function(gs) gs$alpha$n_slot + gs$theta$n_slot + gs$theta_cov$n_slot +
  (gs$lambda$n_slot %||% 0L)

# ------------------------------------------------------------------------------
# The user's table
# ------------------------------------------------------------------------------

# A covariance row names its pair in `item` as "y1 with y2" (either order).
# Returns the pair's column in `theta_pairs`, or NA.
.sn_cons_pair <- function(item, items, pairs) {
  s <- trimws(strsplit(item, "\\s+with\\s+", perl = TRUE)[[1L]])
  if (length(s) != 2L) return(NA_integer_)
  ij <- sort(match(s, items))
  if (length(ij) != 2L || anyNA(ij)) return(NA_integer_)
  w <- which(pairs[, 1L] == ij[1L] & pairs[, 2L] == ij[2L])
  if (length(w)) w else NA_integer_
}

# The rules a covariance fit adds to .constraints_validate()'s: a covariance
# row names a freed pair; a variance or covariance the classes already share
# cannot be constrained class by class.
.sn_cons_validate <- function(cn, items, mm) {
  pr <- mm$theta_pairs
  cov <- cn$parameter == "covariance"
  if (any(cov)) {
    if (is.null(pr))
      stop("`constraints` names a covariance, but the model frees none.",
           call. = FALSE)
    p <- vapply(cn$item[cov], .sn_cons_pair, 1L, items = items, pairs = pr)
    if (anyNA(p))
      stop(sprintf(paste0("`constraints` names the covariance%s %s, which the ",
                          "model does not free. Write a freed pair as \"%s with %s\" ",
                          "and free it with `residual_covariances`."),
                   if (sum(is.na(p)) > 1L) "s" else "",
                   paste0("\"", cn$item[cov][is.na(p)], "\"", collapse = ", "),
                   items[pr[1L, 1L]], items[pr[1L, 2L]]), call. = FALSE)
    if (.sn_cov_equal(mm))
      stop("`constraints` fixes or ties class covariances, but ",
           "`covariances_equal` already holds every free covariance equal ",
           "across the classes. Set `covariances_equal = FALSE` and say in ",
           "the table which covariances are equal.", call. = FALSE)
  }
  if (.is_fmm(mm)) return(.fmm_cons_validate(cn, items, mm))
  if (any(cn$parameter == "loading"))
    stop("`constraints` names a loading, but this model has no factors. ",
         "Loadings belong to a factor mixture (`factors =`).", call. = FALSE)
  # A growth mixture's `fix` names a shared residual variance for every class
  # at once (.gmm_split_fix()), which the column's tie keeps one coordinate.
  if (any(cn$parameter == "variance") && isTRUE(mm$theta_equal) &&
      is.null(mm$growth_factor_names))
    stop("`constraints` fixes or ties class variances, but `variances_equal` ",
         "already holds every item's variance equal across the classes. Set ",
         "`variances_equal = FALSE` and say in the table which variances are ",
         "equal.", call. = FALSE)
  invisible(NULL)
}

# The grids from a validated table.
.sn_cons_build <- function(cn, items, K, mm) {
  if (.is_fmm(mm))
    return(list(table = cn, grids = .fmm_grids(mm, mm$fmm$reference %||% 1L, cn)))
  pr <- mm$theta_pairs
  P  <- NROW(pr)
  # A growth mixture's means are its growth factors', named in `fix`.
  gn <- mm$growth_factor_names
  shape <- list(alpha = length(gn %||% items), theta = length(items), theta_cov = P)
  fixed <- lab <- list()
  for (nm in names(shape)) {
    fixed[[nm]] <- matrix(NA_real_, K, shape[[nm]])
    lab[[nm]]   <- matrix(NA_character_, K, shape[[nm]])
  }
  for (i in seq_len(nrow(cn))) {
    nm <- .sn_cons_kinds[[cn$parameter[i]]]
    j  <- if (nm == "theta_cov") .sn_cons_pair(cn$item[i], items, pr) else
      if (nm == "alpha" && !is.null(gn)) match(cn$item[i], gn) else
      match(cn$item[i], items)
    k  <- cn$class[i]
    if (!is.na(cn$value[i])) {
      fixed[[nm]][k, j] <- cn$value[i]; lab[[nm]][k, j] <- "fixed"
    } else lab[[nm]][k, j] <- cn$label[i]
  }
  tie_lab <- lapply(lab, function(L) { L[L %in% "fixed"] <- NA; L })
  gs <- .sn_cons_grids(mm, fixed, tie_lab)
  for (nm in names(gs)) gs[[nm]]$label <- lab[[nm]]
  list(table = cn, grids = gs)
}
