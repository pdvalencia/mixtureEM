# ==============================================================================
# Fixed and tied thresholds on ordinal items (the constraint table)
# ==============================================================================
#
# A polytomous item (`categorical`, R/categorical.R, and the ordinal emission
# of R/ordinal.R) carries one free probability per category in each class.
# Its codes 1, 2, ..., M_j are the order of its categories. The same model is often written
# through its cumulative thresholds: tau_kjm = logit P(y_j <= m | class k),
# m = 1 .. M_j - 1, so the category probabilities are the gaps
# p_kjm = F(tau_kjm) - F(tau_kj,m-1) with F the logistic CDF, F(tau_kj0) = 0
# and F(tau_kjM) = 1. With every threshold free the two forms are one model;
# a row of `constraints` with `parameter = "threshold"` and `category = m`
# fixes tau_kjm at a value or ties it to other thresholds sharing its label
# (across classes, cuts or items), which no row on the probabilities can say.
#
# An item named by any threshold row is a threshold item: its thresholds in
# every class are the parameters, the free ones each a coordinate, a tie one
# coordinate. Probability rows and threshold rows cannot share an item.
#
# The M-step. Given the expected category counts n_kjc (data plus the
# categorical prior's pseudo-counts, exactly what the unconstrained update
# normalises), the threshold items maximise
#   Q(tau) = sum_k sum_j sum_c n_kjc log p_kjc(tau)
# over the free coordinates. For a log-concave link such as the logistic
# this is concave in the thresholds (Pratt, 1981), and fixing or tying them
# is a linear restriction, so Newton's method with step halving reaches the
# constrained maximiser from the previous iterate, and EM stays monotone. An
# item-class's Hessian is tridiagonal in its cuts:
#   d Q / d tau_m          = f_m (n_m / p_m - n_m+1 / p_m+1)
#   d2 Q / d tau_m^2       = f'_m (n_m / p_m - n_m+1 / p_m+1)
#                              - f_m^2 (n_m / p_m^2 + n_m+1 / p_m+1^2)
#   d2 Q / d tau_m d tau_m+1 = f_m f_m+1 n_m+1 / p_m+1^2
# with f = F (1 - F) and f' = f (1 - 2 F); a tie sums its cells' rows and
# columns.
#
# The prior. The categorical prior is a term on the category probabilities,
# (a / K) sum_c m_c log p_c per class and item, whatever parameterises them,
# so a threshold item keeps it whole: it is in the counts n above. A fixed
# threshold does not fix any one probability, so nothing is dropped.

# Threshold columns: item j's cuts 1 .. M_j - 1, item-major.
# Each item's category count: an ordinal emission's own, or a polytomous
# (nominal-layout) one's, whose codes 1, 2, ... are read as the order.
.oc_cats <- function(mm) mm$cats %||% .multinoulli_cats(mm)
.oc_tau_offsets <- function(mm) cumsum(c(0L, .oc_cats(mm) - 1L))
.oc_tau_cols <- function(mm, j) {
  off <- .oc_tau_offsets(mm)
  if (.oc_cats(mm)[j] < 2L) integer(0) else (off[j] + 1L):(off[j + 1L])
}

# Validate the threshold rows `cn` (already normalised by
# .constraints_validate()) against the emission `mm`.
.oc_validate <- function(cn, item_names, mm) {
  th <- cn$parameter == "threshold"
  if (!any(th)) return(invisible(NULL))
  j <- match(cn$item, item_names)
  M <- .oc_cats(mm)[j]
  if (any(th & (is.na(cn$category) | cn$category < 1L | cn$category > M - 1L)))
    stop("A `threshold` row names its cut in `category`: m for the threshold ",
         "between categories m and m + 1, from 1 to the item's number of ",
         "categories less one.", call. = FALSE)
  if (any(th & !is.na(cn$value) & !is.finite(cn$value)))
    stop("A fixed threshold must be a finite number (a logit).", call. = FALSE)
  both <- intersect(cn$item[th], cn$item[!th])
  if (length(both))
    stop(sprintf(paste0("%s %s both `probability` and `threshold` rows; an ",
                        "ordinal item is constrained in one form or the ",
                        "other."),
                 paste0("\"", both, "\"", collapse = ", "),
                 if (length(both) > 1L) "have" else "has"), call. = FALSE)
  fx <- th & !is.na(cn$value)
  for (key in unique(paste(cn$item[fx], cn$class[fx]))) {
    r <- fx & paste(cn$item, cn$class) == key
    v <- cn$value[r][order(cn$category[r])]
    if (is.unsorted(v, strictly = TRUE))
      stop(sprintf(paste0("The fixed thresholds of %s in class %d must ",
                          "increase with the cut."), cn$item[r][1L],
                   cn$class[r][1L]), call. = FALSE)
  }
  invisible(NULL)
}

# The threshold grid: K x (sum of M_j - 1) cells, with `fixed`, `tie`,
# `label`, the items it covers (`items`) and the coordinate map `slot` over
# those items' cells alone (every other column is no coordinate here).
.oc_build_tau <- function(cn, item_names, K, mm) {
  rows <- cn[cn$parameter == "threshold", , drop = FALSE]
  T <- sum(.oc_cats(mm) - 1L)
  fixed <- matrix(NA_real_, K, T)
  lab   <- matrix(NA_character_, K, T)
  items <- sort(unique(match(rows$item, item_names)))
  for (i in seq_len(nrow(rows))) {
    t <- .oc_tau_cols(mm, match(rows$item[i], item_names))[rows$category[i]]
    if (!is.na(rows$value[i])) {
      fixed[rows$class[i], t] <- rows$value[i]
      lab[rows$class[i], t]   <- "fixed"
    } else lab[rows$class[i], t] <- rows$label[i]
  }
  tie <- matrix(NA_integer_, K, T)
  tl  <- !is.na(lab) & lab != "fixed"
  tie[tl] <- match(lab[tl], unique(lab[tl]))
  active <- matrix(FALSE, K, T)
  for (j in items) active[, .oc_tau_cols(mm, j)] <- TRUE
  key <- ifelse(is.na(tie), paste0("c", seq_along(tie)), paste0("t", tie))
  key[!is.na(fixed) | !active] <- NA_character_
  ok <- !is.na(key)
  slot <- rep(NA_integer_, length(key))
  slot[ok] <- match(key[ok], unique(key[ok]))
  list(fixed = fixed, tie = tie, label = lab, items = items,
       slot = matrix(slot, K, T), n_slot = max(c(0L, slot), na.rm = TRUE))
}

# The threshold items of a constrained emission (none when it has no grid).
.oc_items <- function(mm) mm$constraints$grids$tau$items %||% integer(0)

# Thresholds from probabilities, K x T (only the threshold items' columns are
# filled; the rest are NA).
.oc_tau_from_pis <- function(mm, P, lay = NULL) {
  g <- mm$constraints$grids$tau
  tau <- matrix(NA_real_, nrow(P), ncol(g$slot))
  if (!is.null(lay)) {
    # The clamps as pmax()/pmin(), without their copies of the attributes.
    Pc <- P[, lay$ccol, drop = FALSE]
    Pc[Pc < 0] <- 0
    Fc <- Pc %*% lay$Ucum
    Fc[Fc < 1e-12] <- 1e-12
    Fc[Fc > 1 - 1e-12] <- 1 - 1e-12
    tau[, lay$tcol] <- stats::qlogis(Fc)
    return(tau)
  }
  for (j in g$items) {
    cs <- .qn_cat_cols(mm, j)
    # Running sums along each row: the cumulative probabilities.
    U  <- outer(seq_along(cs), seq_len(length(cs) - 1L), "<=") + 0
    Fc <- pmax(P[, cs, drop = FALSE], 0) %*% U
    tau[, .oc_tau_cols(mm, j)] <- stats::qlogis(pmin(pmax(Fc, 1e-12), 1 - 1e-12))
  }
  tau
}

# The coordinate vector from a threshold matrix: a tie's coordinate is the
# mean of its cells.
.oc_theta <- function(g, tau) {
  ok <- !is.na(g$slot)
  s  <- g$slot[ok]
  # No tie among the thresholds: each coordinate is its one cell.
  if (length(s) == g$n_slot) {
    th <- numeric(g$n_slot)
    th[s] <- tau[ok]
    return(th)
  }
  as.vector(rowsum(tau[ok], s, reorder = TRUE)) / tabulate(s, g$n_slot)
}

# The threshold matrix from coordinates.
.oc_tau <- function(g, theta) {
  tau <- g$fixed
  ok  <- !is.na(g$slot)
  tau[ok] <- theta[g$slot[ok]]
  tau
}

# Category probabilities of the threshold items from a threshold matrix,
# written into `P`. An out-of-order iterate gives a non-positive gap, which
# the caller reads as infeasible (`ok` FALSE); `clamp` instead floors it, for
# unpacking a trial point of the finish.
.oc_pis <- function(mm, tau, P, clamp = FALSE, lay = NULL) {
  if (!is.null(lay) && !clamp) {
    Fp <- cbind(stats::plogis(tau[, lay$tcol, drop = FALSE]), 0, 1)
    p  <- Fp[, lay$up, drop = FALSE] - Fp[, lay$lo, drop = FALSE]
    P[, lay$ccol] <- p
    attr(P, "feasible") <- !any(p <= 0)
    return(P)
  }
  ok <- TRUE
  for (j in mm$constraints$grids$tau$items) {
    Fm <- stats::plogis(tau[, .oc_tau_cols(mm, j), drop = FALSE])
    if (ncol(Fm) == 0L) next
    p  <- cbind(Fm, 1) - cbind(0, Fm)
    if (any(p <= 0)) {
      ok <- FALSE
      if (clamp) { p <- pmax(p, 1e-300); p <- p / rowSums(p) }
    }
    P[, .qn_cat_cols(mm, j)] <- p
  }
  attr(P, "feasible") <- ok
  P
}

# Where each threshold item's cuts and categories sit: `tcol` the cuts'
# columns of the threshold matrix, `ccol` the categories' columns of the
# emission, `up`/`lo` each category's upper and lower cut as a position in
# `tcol` (nT + 1 stands for F = 0 below the first, nT + 2 for F = 1 above the
# last), `ilo`/`ihi` the categories either side of each cut as positions in
# `ccol`, and `nxt` the cuts whose next cut belongs to the same item.
#
# The layout reads only the grid and the emission's column map, neither of
# which changes during a fit, so .constraints_build() stores it on the grid
# (`lay`, with the column map it was built for, `lay_key`) and every M-step
# reads it from there; building it on each step was 6% of a threshold fit.
.oc_layout <- function(mm) {
  g <- mm$constraints$grids$tau
  if (!is.null(g$lay) && identical(g$lay_key, .oc_lay_key(mm))) return(g$lay)
  .oc_layout_build(mm)
}

# The fields the column map is read from (.qn_cat_cols()), as stored: a
# polytomous emission's columns follow from `max_val` (and `cats`, where it
# has them), an ordinal one's from `offsets`.
.oc_lay_key <- function(mm) list(mm$max_val, mm$cats, mm$offsets)

.oc_layout_build <- function(mm) {
  g <- mm$constraints$grids$tau
  tcol <- ccol <- up <- lo <- ilo <- integer(0); nxt <- logical(0)
  for (j in g$items) {
    tc <- .oc_tau_cols(mm, j); M1 <- length(tc)
    if (!M1) next
    pos <- length(tcol) + seq_len(M1); at <- length(ccol)
    tcol <- c(tcol, tc); ccol <- c(ccol, .qn_cat_cols(mm, j))
    up <- c(up, pos, -1L); lo <- c(lo, -2L, pos)
    ilo <- c(ilo, at + seq_len(M1)); nxt <- c(nxt, seq_len(M1) < M1)
  }
  nT <- length(tcol)
  up[up == -1L] <- nT + 2L; lo[lo == -2L] <- nT + 1L
  # One-hot maps from cells to coordinates: `Mg` for every free cell (the
  # gradient and the Hessian's diagonal), `Ma`/`Mb` for the pairs of
  # neighbouring free cuts (its off-diagonal band).
  ns <- g$n_slot
  S  <- g$slot[, tcol, drop = FALSE]
  ok <- !is.na(S)
  hot <- function(s) { m <- matrix(0, length(s), ns); m[cbind(seq_along(s), s)] <- 1; m }
  i  <- which(nxt)
  a  <- S[, i, drop = FALSE]; b <- S[, i + 1L, drop = FALSE]
  both <- !is.na(a) & !is.na(b)
  # `Ucum`: category c counts towards cut t's cumulative probability when it
  # is one of the categories at or below that cut in the same item.
  Ucum <- matrix(0, length(ccol), nT)
  Ucum[cbind(ilo, seq_len(nT))] <- 1
  for (t in seq_len(nT)[-1L]) if (nxt[t - 1L]) Ucum[, t] <- Ucum[, t] + Ucum[, t - 1L]
  # Without a tie every free cell is its own coordinate and every pair of
  # neighbours its own off-diagonal cell, so the sums the one-hot maps form
  # are single terms: `sg`, `sa`, `sb` place them by index instead (.oc_q()).
  sg <- S[ok]
  list(tcol = tcol, ccol = ccol, up = up, lo = lo, ilo = ilo, ihi = ilo + 1L,
       nxt = i, ok = ok, Mg = hot(sg), both = both, Ma = hot(a[both]),
       Mb = hot(b[both]), Ucum = Ucum, untied = !anyDuplicated(sg),
       sg = sg, sa = a[both], sb = b[both])
}

# Q(theta) and its gradient and Hessian on the coordinates, from the counts
# `num` (K x columns of the emission). Every class, item and cut at once:
# the category probabilities are differences of the cumulative ones, and
# each cut's terms, summed over the cells a coordinate covers, give its row
# of the gradient and its tridiagonal band of the Hessian.
.oc_q <- function(mm, theta, num, derivs = TRUE, lay = .oc_layout(mm)) {
  v <- .oc_q_value(mm, theta, num, lay)
  if (is.null(v$p)) return(v)
  ns <- mm$constraints$grids$tau$n_slot
  if (!derivs || !ns) return(list(q = v$q, g = numeric(ns), H = matrix(0, ns, ns)))
  .oc_q_derivs(v, lay, ns)
}

# Q alone, with the pieces its derivatives are built from (.oc_q_derivs()):
# the M-step asks for the derivatives only at a point it moves to and does
# not stop at, never at a trial step it rejects or at its last point.
.oc_q_value <- function(mm, theta, num, lay) {
  tau <- .oc_tau(mm$constraints$grids$tau, theta)
  Fm  <- stats::plogis(tau[, lay$tcol, drop = FALSE])
  Fp  <- cbind(Fm, 0, 1)
  p   <- Fp[, lay$up, drop = FALSE] - Fp[, lay$lo, drop = FALSE]
  n   <- num[, lay$ccol, drop = FALSE]
  if (any(p <= 0)) return(list(q = -Inf))
  list(q = sum(n * log(p)), Fm = Fm, p = p, n = n)
}

.oc_q_derivs <- function(v, lay, ns) {
  Fm <- v$Fm; p <- v$p; n <- v$n
  f  <- Fm * (1 - Fm); f1 <- f * (1 - 2 * Fm)
  nl <- n[, lay$ilo, drop = FALSE]; pl <- p[, lay$ilo, drop = FALSE]
  nh <- n[, lay$ihi, drop = FALSE]; ph <- p[, lay$ihi, drop = FALSE]
  d  <- nl / pl - nh / ph
  ok <- lay$ok
  gc <- (f * d)[ok]
  hc <- (f1 * d - f^2 * (nl / pl^2 + nh / ph^2))[ok]
  i  <- lay$nxt
  band <- length(i) && nrow(lay$Ma)
  # Neighbouring cuts of one item, both free: the band either side.
  if (band)
    od <- (f[, i, drop = FALSE] * f[, i + 1L, drop = FALSE] * nh[, i, drop = FALSE] /
             ph[, i, drop = FALSE]^2)[lay$both]
  if (isTRUE(lay$untied)) {
    G <- numeric(ns); G[lay$sg] <- gc
    H <- matrix(0, ns, ns)
    H[cbind(lay$sg, lay$sg)] <- hc
    if (band) { H[cbind(lay$sa, lay$sb)] <- od; H[cbind(lay$sb, lay$sa)] <- od }
    return(list(q = v$q, g = G, H = H))
  }
  G  <- drop(crossprod(lay$Mg, gc))
  H  <- diag(drop(crossprod(lay$Mg, hc)), ns, ns)
  if (band) {
    B  <- crossprod(lay$Ma * od, lay$Mb)
    H  <- H + B + t(B)
  }
  list(q = v$q, g = G, H = H)
}

# Make an iterate feasible where its own free, untied cells can: within each
# item and class, push those cells apart from their neighbours.
.oc_repair <- function(mm, tau, lay = NULL) {
  # Cuts already strictly increasing within every item and class: nothing
  # to push apart.
  if (!is.null(lay)) {
    i <- lay$nxt
    if (!length(i) || all(tau[, lay$tcol[i + 1L]] > tau[, lay$tcol[i]])) return(tau)
  }
  g <- mm$constraints$grids$tau
  for (j in g$items) {
    tc <- .oc_tau_cols(mm, j)
    for (k in seq_len(nrow(tau))) {
      own <- is.na(g$fixed[k, tc]) & is.na(g$tie[k, tc])
      v <- tau[k, tc]
      for (m in seq_along(v)[-1L]) if (own[m] && v[m] <= v[m - 1L]) v[m] <- v[m - 1L] + 0.05
      for (m in rev(seq_along(v))[-1L]) if (own[m] && v[m] >= v[m + 1L]) v[m] <- v[m + 1L] - 0.05
      tau[k, tc] <- v
    }
  }
  tau
}

# The constrained update of the threshold items: `num` the counts, `P` the
# matrix the other items' update already wrote, `P0` the previous iterate
# (the Newton start). Returns `P` with the threshold items filled.
.oc_mstep <- function(mm, num, P, P0 = mm$parameters$pis %||% P) {
  g <- mm$constraints$grids$tau
  if (is.null(g) || !length(g$items)) return(P)
  lay  <- .oc_layout(mm)
  tau0 <- .oc_tau_from_pis(mm, P0, lay)
  fx <- !is.na(g$fixed); tau0[fx] <- g$fixed[fx]
  # Ties start at their cells' mean; then the free cells make room.
  tau0 <- .oc_repair(mm, .oc_tau(g, .oc_theta(g, tau0)), lay)
  theta <- .oc_theta(g, tau0)
  cur <- .oc_q(mm, theta, num, lay = lay)
  if (!is.finite(cur$q))
    stop("The threshold rows of `constraints` cannot hold together: no set ",
         "of thresholds keeps every item's cuts in increasing order under ",
         "them.", call. = FALSE)
  for (it in seq_len(100L)) {
    if (!length(theta) || max(abs(cur$g)) < 1e-9) break
    step <- tryCatch(solve(-cur$H, cur$g), error = function(e) cur$g * 1e-2)
    s <- 1
    repeat {
      new <- .oc_q_value(mm, theta + s * step, num, lay)
      if (is.finite(new$q) && new$q >= cur$q - 1e-12) break
      s <- s / 2
      if (s < 1e-10) { new <- NULL; break }
    }
    if (is.null(new)) break
    theta <- theta + s * step
    if (abs(new$q - cur$q) < 1e-13 * (1 + abs(cur$q))) break
    cur <- .oc_q_derivs(new, lay, g$n_slot)
  }
  P <- .oc_pis(mm, .oc_tau(g, theta), P, lay = lay)
  attr(P, "feasible") <- NULL
  P
}

# Packing for the finish and the standard errors: the probability items'
# groups (.constraints_pack_cat()), then the threshold coordinates.
.oc_pack_tau <- function(emis) {
  g <- emis$constraints$grids$tau
  if (is.null(g) || !g$n_slot) return(numeric(0))
  .oc_theta(g, .oc_tau_from_pis(emis, emis$parameters$pis))
}
.oc_pack <- function(emis) c(.constraints_pack_cat(emis), .oc_pack_tau(emis))

.oc_unpack <- function(emis, par) {
  g  <- emis$constraints$grids$tau
  nt <- if (is.null(g)) 0L else g$n_slot
  nc <- length(par) - nt
  emis <- .constraints_unpack_cat(emis, par[seq_len(nc)])
  if (nt) {
    P <- .oc_pis(emis, .oc_tau(g, par[nc + seq_len(nt)]), emis$parameters$pis,
                 clamp = TRUE)
    attr(P, "feasible") <- NULL
    emis$parameters$pis <- P
  }
  emis
}

.oc_n <- function(emis)
  .constraints_cat_n(emis) + (emis$constraints$grids$tau$n_slot %||% 0L)

# The analytic scores of the threshold coordinates (n x coordinates), from
# the one-hot answers `Xo` and posteriors `R`. A case answering category c
# moves log p_c by f_m / p_c in its upper cut (m = c) and by -f_m / p_c in its
# lower cut (m = c - 1); a tie sums its cells, each weighted by its class's
# posterior.
.oc_scores <- function(emis, Xo, R) {
  g <- emis$constraints$grids$tau
  P <- emis$parameters$pis
  tau <- .oc_tau_from_pis(emis, P)
  S <- matrix(0, nrow(R), g$n_slot); item <- integer(g$n_slot)
  for (j in g$items) {
    tc <- .oc_tau_cols(emis, j); cc <- .qn_cat_cols(emis, j)
    for (k in seq_len(nrow(P))) {
      s <- g$slot[k, tc]
      if (all(is.na(s))) next
      p <- pmax(P[k, cc], 1e-300); Fm <- stats::plogis(tau[k, tc]); f <- Fm * (1 - Fm)
      for (m in seq_along(tc)) {
        a <- s[m]
        if (is.na(a)) next
        S[, a] <- S[, a] + R[, k] * f[m] * (Xo[, cc[m]] / p[m] - Xo[, cc[m + 1L]] / p[m + 1L])
        item[a] <- j
      }
    }
  }
  list(S = S, item = item, part = rep("p", g$n_slot))
}

# The categorical prior's gradient and diagonal curvature on the threshold
# coordinates: A sum_c m_c log p_c per class and item, differentiated as Q
# is in .oc_q().
.oc_prior_gh <- function(emis, m, A) {
  g <- emis$constraints$grids$tau
  P <- emis$parameters$pis
  tau <- .oc_tau_from_pis(emis, P)
  G <- h <- numeric(g$n_slot); item <- integer(g$n_slot)
  for (j in g$items) {
    tc <- .oc_tau_cols(emis, j); cc <- .qn_cat_cols(emis, j)
    for (k in seq_len(nrow(P))) {
      s <- g$slot[k, tc]
      if (all(is.na(s))) next
      p <- pmax(P[k, cc], 1e-300); Fm <- stats::plogis(tau[k, tc])
      f <- Fm * (1 - Fm); f1 <- f * (1 - 2 * Fm); mj <- m[cc]
      for (q in seq_along(tc)) {
        a <- s[q]
        if (is.na(a)) next
        d <- mj[q] / p[q] - mj[q + 1L] / p[q + 1L]
        G[a] <- G[a] + A * f[q] * d
        h[a] <- h[a] + A * (f1[q] * d - f[q]^2 * (mj[q] / p[q]^2 + mj[q + 1L] / p[q + 1L]^2))
        item[a] <- j
      }
    }
  }
  list(g = G, h = h, item = item, part = rep("p", g$n_slot))
}
