# ==============================================================================
# Residual associations between categorical items (0.8-A24)
# ==============================================================================
#
# A latent class model assumes that, within a class, the items are independent.
# `fit_mixture(residual_associations = )` frees named pairs. Items joined by
# pairs form a connected component, and a component is one joint item over its
# cells, with loglinear cell probabilities in each class:
#
#   log P(a_1, ..., a_r | c) = sum_i tau_ic(a_i) + sum_pairs assoc(a_i, a_j)
#                              - log Z_c
#
# A binary or ordinal pair carries one coefficient on the product of the two
# items' codes (the uniform association, Goodman 1979; Asparouhov & Muthen
# 2015, eq. 4). A nominal pair carries the full (l_i - 1)(l_j - 1) table
# against the first categories (Hagenaars 1988). For a binary pair the two
# coincide: the coefficient is the within-class log odds ratio. The
# association is shared by the classes (`associations_equal = TRUE`) or
# class-specific.
#
# Every categorical item of the model is carried by this one emission; an item
# in no pair is a component of one, and its update is the closed form every
# other categorical family uses, so its estimate is the same.
#
# Observed-data likelihood: a case's probability of its observed items in a
# component is the sum over the cells consistent with them (full-information
# ML under MAR). The M-step fits each component's loglinear model to the
# posterior-weighted expected cell table (the E-step's completion of the
# cells a case left missing) plus the prior's pseudo-cells, by Newton's
# method, with the classes stacked when an association is shared.
#
# The prior: the categorical Dirichlet prior on a component's cells, alpha/K
# pseudo-cases per class spread over the cells by the product of the items'
# observed marginals (the independence model). On a component of one item it
# is the prior of every other categorical family.

# A component above this many cells is refused: its table is held per class
# and per response pattern, and Newton's step is on all of its parameters.
.ca_max_cells <- 4096L

#' Constructor for the categorical residual-association emission
#'
#' @param n_components Number of classes.
#' @param ca_scale One of `"binary"`, `"nominal"`, `"ordinal"`.
#' @param ca_levels Integer vector, the number of categories of each item.
#' @param ca_pairs Two-column integer matrix of item indices, one row a pair.
#' @param ca_equal Logical: is every association shared by the classes?
#' @param item_names Character vector of item names, or NULL.
#' @param ... Unused.
#' @return A list of class `c("cat_assoc", "emission")`.
#' @keywords internal
#' @noRd
cat_assoc_model <- function(n_components, ca_scale, ca_levels, ca_pairs,
                            ca_equal = TRUE, item_names = NULL,
                            ca_labels = NULL, ca_fixed = NULL,
                            ca_group = NULL, ...) {
  J  <- length(ca_levels)
  pr <- matrix(as.integer(ca_pairs), ncol = 2L)
  # Components: union of the pairs.
  comp <- seq_len(J)
  for (r in seq_len(nrow(pr))) {
    a <- comp[pr[r, 1L]]; b <- comp[pr[r, 2L]]
    comp[comp == b] <- a
  }
  ids   <- unique(comp)
  comps <- lapply(ids, function(g) .ca_component(which(comp == g), ca_levels,
                                                 ca_scale, pr, ca_equal,
                                                 item_names))
  state <- list(n_components = n_components, parameters = list(),
                ca_scale = ca_scale, ca_levels = as.integer(ca_levels),
                ca_pairs = pr, ca_equal = isTRUE(ca_equal),
                item_names = item_names, comps = comps,
                item_comp = match(comp, ids), ca_group = ca_group)
  class(state) <- c("cat_assoc", "emission")
  .ca_apply_map(state, ca_labels, ca_fixed)
}

# ------------------------------------------------------------------------------
# The parameter map: fixed cells and equalities
# ------------------------------------------------------------------------------
#
# Every cell of every component's K x p parameter matrix maps to one coordinate
# of a single free vector, or to 0 when the cell is fixed. Cells with the same
# label share a coordinate, within a component or across components (a tie
# across groups, two pairs held equal, an item's terms held equal across
# classes). With no label and no fixed cell the map is the components' own
# numbering laid end to end (.ca_free_index()), so an unconstrained fit packs,
# counts and updates exactly as it did before the map existed.
#
# `lab` and `fix` are lists over components of K x p matrices (NA = no label,
# NA = free), or NULL. They are kept on the emission, so the map can be rebuilt
# after the classes are reordered.
.ca_apply_map <- function(ms, lab = NULL, fix = NULL) {
  K <- ms$n_components
  comps <- ms$comps
  keys <- vector("list", length(comps))
  for (g in seq_along(comps)) {
    idx <- .ca_free_index(comps[[g]], K)
    key <- matrix(sprintf("d%d.%d", g, idx), K)
    if (!is.null(lab[[g]])) {
      l <- !is.na(lab[[g]]); key[l] <- paste0("l:", lab[[g]][l])
    }
    if (!is.null(fix[[g]])) key[!is.na(fix[[g]])] <- NA_character_
    keys[[g]] <- key
  }
  # Coordinates numbered by first appearance in the components' own packing
  # order: component, then its own index, then class.
  allk <- unlist(lapply(seq_along(comps), function(g)
    keys[[g]][order(.ca_free_index(comps[[g]], K))]))
  u <- unique(allk[!is.na(allk)])
  map <- lapply(keys, function(k) {
    m <- matrix(match(k, u), nrow(k)); m[is.na(m)] <- 0L; m
  })
  fx <- lapply(seq_along(comps), function(g)
    fix[[g]] %||% matrix(NA_real_, K, ncol(comps[[g]]$D)))
  # A component keeps its own update when nothing in it is fixed, none of its
  # coordinates is shared with another component, and its cells group exactly
  # as its own numbering groups them.
  owner <- integer(length(u))
  shared <- logical(length(u))
  for (g in seq_along(map)) {
    ids <- unique(map[[g]][map[[g]] > 0L])
    shared[ids[owner[ids] > 0L & owner[ids] != g]] <- TRUE
    owner[ids][owner[ids] == 0L] <- g
  }
  plain <- vapply(seq_along(map), function(g) {
    m <- map[[g]]; idx <- .ca_free_index(comps[[g]], K)
    all(m > 0L) && !any(shared[unique(m)]) &&
      identical(match(m, unique(as.vector(m))), match(idx, unique(as.vector(idx))))
  }, logical(1))
  # The other components, joined wherever they share a coordinate, are solved
  # together.
  blocks <- list()
  rest <- which(!plain)
  while (length(rest)) {
    b <- rest[1L]
    repeat {
      ids <- unique(unlist(lapply(b, function(g) map[[g]][map[[g]] > 0L])))
      add <- setdiff(rest[vapply(rest, function(g) any(map[[g]] %in% ids), TRUE)], b)
      if (!length(add)) break
      b <- c(b, add)
    }
    blocks[[length(blocks) + 1L]] <- sort(b)
    rest <- setdiff(rest, b)
  }
  # Each coordinate's kind for the packing walls: an item term or an
  # association (a label never mixes the two; .ca_cons_validate()).
  kind <- character(length(u))
  for (g in seq_along(map)) {
    m <- map[[g]]
    is_main <- matrix(seq_len(ncol(m)) <= comps[[g]]$n_main, nrow(m), ncol(m),
                      byrow = TRUE)
    kind[m[m > 0L]] <- ifelse(is_main[m > 0L], "logit", "free")
  }
  ms$ca_lab <- lab; ms$ca_fixin <- fix
  ms$ca_map <- map; ms$ca_fix <- fx; ms$ca_q <- length(u)
  ms$ca_plain <- plain; ms$ca_blocks <- blocks; ms$ca_kind <- kind
  ms
}

# The free vector of a state, and a state from a free vector. A coordinate
# shared by several cells reads their average (only a start can disagree).
.ca_get_free <- function(ms) {
  v <- numeric(ms$ca_q); n <- numeric(ms$ca_q)
  for (g in seq_along(ms$comps)) {
    m <- ms$ca_map[[g]]; f <- m > 0L
    th <- ms$parameters$theta[[g]]
    v <- v + .ca_tab_sum(m[f], th[f], ms$ca_q)
    n <- n + tabulate(m[f], ms$ca_q)
  }
  v / pmax(n, 1)
}
.ca_tab_sum <- function(i, x, n) {
  out <- numeric(n)
  if (length(i)) { s <- rowsum(x, i); out[as.integer(rownames(s))] <- s[, 1L] }
  out
}
.ca_set_free <- function(ms, v, gs = seq_along(ms$comps)) {
  for (g in gs) {
    m <- ms$ca_map[[g]]; th <- ms$ca_fix[[g]]
    th[m > 0L] <- v[m[m > 0L]]
    ms$parameters$theta[[g]] <- th
  }
  ms
}
# Put a state on the constraint surface (a random start draws every cell).
.ca_enforce <- function(ms) {
  if (all(ms$ca_plain)) return(ms)
  .ca_set_logp(.ca_set_free(ms, .ca_get_free(ms)))
}

# One component: its items, cell grid, design and the parameter map.
.ca_component <- function(items, levels, scale, pairs, equal, item_names) {
  l    <- levels[items]
  ncell <- prod(l)
  if (ncell > .ca_max_cells)
    stop(sprintf(paste0(
      "The items %s are linked into one table of %s cells, above the %d this ",
      "model holds. Free fewer pairs among them."),
      paste(item_names[items] %||% items, collapse = ", "),
      format(ncell, big.mark = ","), .ca_max_cells), call. = FALSE)
  grid <- as.matrix(expand.grid(lapply(l, seq_len)))
  dimnames(grid) <- NULL
  code <- function(m, a) if (scale == "binary") a - 1 else a
  main <- list(); main_lab <- character(0)
  for (m in seq_along(items)) for (a in seq_len(l[m])[-1L]) {
    main[[length(main) + 1L]] <- as.numeric(grid[, m] == a)
    main_lab <- c(main_lab, sprintf("%d:%d", items[m], a))
  }
  assoc <- list(); assoc_pair <- integer(0); assoc_cell <- character(0)
  in_comp <- which(pairs[, 1L] %in% items)
  for (r in in_comp) {
    mi <- match(pairs[r, 1L], items); mj <- match(pairs[r, 2L], items)
    if (scale == "nominal") {
      for (b in seq_len(l[mi])[-1L]) for (cc in seq_len(l[mj])[-1L]) {
        assoc[[length(assoc) + 1L]] <- as.numeric(grid[, mi] == b & grid[, mj] == cc)
        assoc_pair <- c(assoc_pair, r)
        assoc_cell <- c(assoc_cell, sprintf("%d:%d", b, cc))
      }
    } else {
      assoc[[length(assoc) + 1L]] <- code(mi, grid[, mi]) * code(mj, grid[, mj])
      assoc_pair <- c(assoc_pair, r)
      assoc_cell <- c(assoc_cell, NA_character_)
    }
  }
  D <- do.call(cbind, c(main, assoc))
  if (is.null(D)) D <- matrix(0, ncell, 0)
  n_main <- length(main); n_assoc <- length(assoc)
  list(items = items, levels = l, ncell = ncell, grid = grid,
       strides = cumprod(c(1L, l))[seq_along(l)], D = D,
       n_main = n_main, n_assoc = n_assoc,
       shared = c(rep(FALSE, n_main), rep(isTRUE(equal), n_assoc)),
       assoc_pair = assoc_pair, assoc_cell = assoc_cell)
}

# The component's free parameters: class-specific columns once per class
# (class fastest within a column), then the shared columns once.
.ca_free_index <- function(cm, K) {
  p   <- ncol(cm$D)
  cs  <- which(!cm$shared); sh <- which(cm$shared)
  idx <- matrix(0L, K, p)
  if (length(cs)) idx[, cs] <- matrix(seq_len(K * length(cs)), K)
  if (length(sh)) idx[, sh] <- rep(K * length(cs) + seq_along(sh), each = K)
  idx
}

# Each case's response pattern on a component, with the cells each pattern is
# consistent with. Kept per data, like the one-hot tables.
.ca_data_map <- function(ms, X) {
  X <- as.matrix(X)
  .one_hot_memo("cat_assoc_map", X, ms$ca_levels, ms$ca_pairs, function() {
    off <- if (ms$ca_scale == "binary") 1L else 0L
    lapply(ms$comps, function(cm) {
      A <- X[, cm$items, drop = FALSE] + off
      if (any(A < 1 | A > rep(cm$levels, each = nrow(A)), na.rm = TRUE) ||
          any(A != round(A), na.rm = TRUE))
        stop(sprintf(paste0(
          "Item %s holds a code outside 1..%d (0/1 for a binary item)."),
          (ms$item_names %||% seq_along(ms$ca_levels))[cm$items[1L]],
          cm$levels[1L]), call. = FALSE)
      A0  <- A; A0[is.na(A0)] <- 0
      key <- drop(A0 %*% cumprod(c(1, cm$levels + 1))[seq_along(cm$levels)])
      ukey <- unique(key)
      pat  <- match(key, ukey)
      U    <- A0[match(ukey, key), , drop = FALSE]
      mask <- matrix(1, nrow(U), cm$ncell)
      for (m in seq_along(cm$items)) {
        seen <- U[, m] > 0
        if (any(seen))
          mask[seen, ] <- mask[seen, ] *
            outer(U[seen, m], cm$grid[, m], "==")
      }
      list(pat = pat, mask = mask, empty = rowSums(U) == 0)
    })
  })
}

# Each class's log cell probabilities, the log-sum-exp taken about the row's
# maximum. The fits call this inside every Newton step and line search, so
# the maximum is taken row by row over the few classes (exact, as max() is):
# apply() cost a third of a bootstrap draw on a residual-association model.
.ca_logp <- function(D, theta) {
  eta <- tcrossprod(theta, D)
  m   <- vapply(seq_len(nrow(eta)), function(k) max(eta[k, ]), 0)
  eta - (m + log(rowSums(exp(eta - m))))
}

.ca_set_logp <- function(ms) {
  ms$parameters$logp <- lapply(seq_along(ms$comps), function(g)
    .ca_logp(ms$comps[[g]]$D, ms$parameters$theta[[g]]))
  ms
}

#' @exportS3Method
init_params.cat_assoc <- function(model_state, X, resp, random_state = NULL, ...) {
  if (!is.null(random_state)) set.seed(random_state)
  K <- model_state$n_components
  model_state$parameters$theta <- lapply(model_state$comps, function(cm) {
    th <- matrix(0, K, ncol(cm$D))
    col <- 0L
    for (m in seq_along(cm$items)) {
      lm <- cm$levels[m]
      p  <- matrix(stats::runif(K * lm, 0.25, 0.75), K)
      th[, col + seq_len(lm - 1L)] <- log(p[, -1L, drop = FALSE] / p[, 1L])
      col <- col + lm - 1L
    }
    th
  })
  # Fixed cells at their values, tied cells levelled.
  .ca_enforce(.ca_set_logp(model_state))
}

#' @exportS3Method
log_likelihood.cat_assoc <- function(model_state, X, ...) {
  K   <- model_state$n_components
  map <- .ca_data_map(model_state, X)
  out <- matrix(0, nrow(X), K)
  for (g in seq_along(model_state$comps)) {
    mp <- map[[g]]
    P  <- exp(model_state$parameters$logp[[g]])
    L  <- log(pmax(mp$mask %*% t(P), 1e-300))
    L[mp$empty, ] <- 0
    out <- out + L[mp$pat, , drop = FALSE]
  }
  out
}

#' @exportS3Method
n_parameters.cat_assoc <- function(model_state, ...) model_state$ca_q

# The prior's centre on each component's cells: the product of its items'
# marginal distributions among the cases that answered every item of the
# component, the independence model fitted to the component's own observed
# table. On a lone item it is that item's observed marginal, the centre of
# every other categorical family.
.ca_prior_centre <- function(ms, X, w = NULL) {
  X   <- as.matrix(X)
  off <- if (ms$ca_scale == "binary") 1L else 0L
  w   <- w %||% rep(1, nrow(X))
  # Several groups (.ca_group_setup()): every group's copy of a component is
  # centred on the pooled data, each case read from its own group's columns.
  gi <- ms$ca_group
  if (!is.null(gi) && !isTRUE(gi$one)) X <- .ca_unpad(X, gi$J, gi$G)
  lapply(ms$comps, function(cm) {
    items <- if (is.null(gi) || isTRUE(gi$one)) cm$items else (cm$items - 1L) %% gi$J + 1L
    A  <- X[, items, drop = FALSE] + off
    ok <- stats::complete.cases(A)
    v  <- rep(1, cm$ncell)
    for (m in seq_along(cm$items)) {
      mg <- vapply(seq_len(cm$levels[m]), function(a) sum(w[ok] * (A[ok, m] == a)), 0)
      mg <- if (sum(mg) > 0) mg / sum(mg) else rep(1 / length(mg), length(mg))
      v  <- v * mg[cm$grid[, m]]
    }
    v
  })
}

#' @exportS3Method
m_step.cat_assoc <- function(model_state, X, resp, weights = NULL, alpha = NULL,
                             prior_scale = 1, ...) {
  alpha <- alpha %||% .bayes_alpha(model_state, "categorical")
  K     <- model_state$n_components
  R     <- if (is.null(weights)) resp else resp * weights
  map   <- .ca_data_map(model_state, X)
  a     <- prior_scale * alpha / (K * (model_state$ca_group$G %||% 1L))
  cen   <- if (a > 0) .ca_prior_centre(model_state, X, weights)
  Ns <- vector("list", length(model_state$comps))
  for (g in seq_along(model_state$comps)) {
    mp <- map[[g]]
    W  <- rowsum(R, mp$pat, reorder = TRUE)
    W[mp$empty, ] <- 0
    P    <- exp(model_state$parameters$logp[[g]])
    Pobs <- pmax(mp$mask %*% t(P), 1e-300)
    N    <- P * t(crossprod(mp$mask, W / Pobs))
    if (a > 0) N <- N + rep(a * cen[[g]], each = K)
    Ns[[g]] <- N
  }
  for (g in which(model_state$ca_plain)) {
    cm <- model_state$comps[[g]]; N <- Ns[[g]]
    th <- if (length(cm$items) == 1L) {
      # A lone item: its class probabilities in closed form.
      pk <- N / pmax(rowSums(N), 1e-300)
      lg <- log(pmax(pk, 1e-300))
      lg[, -1L, drop = FALSE] - lg[, 1L]
    } else .ca_newton(cm, N, model_state$parameters$theta[[g]])
    model_state$parameters$theta[[g]] <- th
  }
  # Components with fixed or tied cells: one Newton fit per set of components
  # that share a coordinate.
  for (b in model_state$ca_blocks)
    model_state <- .ca_newton_joint(model_state, b, Ns)
  .ca_set_logp(model_state)
}

# The loglinear fit of the components `gs` to their tables `Ns`, on the
# coordinates of the parameter map: the fixed cells stay, a coordinate shared
# by several cells (classes, components) takes all their gradient. Concave,
# so Newton with step halving from the current value.
.ca_newton_joint <- function(ms, gs, Ns, max_iter = 100L, tol = 1e-10) {
  ids <- sort(unique(unlist(lapply(gs, function(g) {
    m <- ms$ca_map[[g]]; m[m > 0L] }))))
  q <- length(ids)
  if (!q) return(ms)
  loc <- lapply(gs, function(g) {
    m <- ms$ca_map[[g]]; l <- matrix(match(m, ids), nrow(m)); l[is.na(l)] <- 0L; l
  })
  fr <- .ca_get_free(ms)
  v  <- fr[ids]
  thetas <- function(v) lapply(seq_along(gs), function(i) {
    th <- ms$ca_fix[[gs[i]]]; f <- loc[[i]] > 0L; th[f] <- v[loc[[i]][f]]; th
  })
  obj <- function(v) {
    th <- thetas(v)
    sum(vapply(seq_along(gs), function(i)
      sum(Ns[[gs[i]]] * .ca_logp(ms$comps[[gs[i]]]$D, th[[i]])), 0))
  }
  f0 <- obj(v)
  for (it in seq_len(max_iter)) {
    G <- numeric(q); H <- matrix(0, q, q)
    th <- thetas(v)
    for (i in seq_along(gs)) {
      D <- ms$comps[[gs[i]]]$D; N <- Ns[[gs[i]]]; nk <- rowSums(N)
      lp <- .ca_logp(D, th[[i]])
      for (k in seq_len(nrow(N))) {
        f <- which(loc[[i]][k, ] > 0L)
        if (!length(f)) next
        p  <- exp(lp[k, ])
        dp <- crossprod(D, p)
        gk <- crossprod(D, N[k, ]) - nk[k] * dp
        Hk <- nk[k] * (crossprod(D, p * D) - tcrossprod(dp))
        A  <- matrix(0, length(f), q)
        A[cbind(seq_along(f), loc[[i]][k, f])] <- 1
        G <- G + drop(crossprod(A, gk[f]))
        H <- H + crossprod(A, Hk[f, f, drop = FALSE] %*% A)
      }
    }
    step <- tryCatch(solve(H + diag(1e-10, q), G),
                     error = function(e) G / pmax(diag(H), 1e-8))
    s <- 1
    repeat {
      cand <- v + step * s
      f1 <- obj(cand)
      if (is.finite(f1) && f1 >= f0 - 1e-12 * abs(f0)) break
      s <- s / 2
      if (s < 1e-8) { cand <- v; f1 <- f0; break }
    }
    gain <- f1 - f0
    v <- cand; f0 <- f1
    if (max(abs(step * s)) < tol || gain < 1e-13 * max(1, abs(f0))) break
  }
  fr[ids] <- v
  .ca_set_free(ms, fr, gs)
}

# The component's loglinear fit to the K x ncell table N: maximise
# sum_k sum_c N[k, c] log P_k(c), the classes stacked through their shared
# columns. Concave, so Newton with step halving from the current value.
.ca_newton <- function(cm, N, theta, max_iter = 100L, tol = 1e-10) {
  K   <- nrow(N)
  D   <- cm$D
  idx <- .ca_free_index(cm, K)
  q   <- max(idx)
  nk  <- rowSums(N)
  obj <- function(th) sum(N * .ca_logp(D, th))
  f0  <- obj(theta)
  for (it in seq_len(max_iter)) {
    G <- numeric(q); H <- matrix(0, q, q)
    lp <- .ca_logp(D, theta)
    for (k in seq_len(K)) {
      p  <- exp(lp[k, ])
      dp <- crossprod(D, p)
      gk <- crossprod(D, N[k, ]) - nk[k] * dp
      Hk <- nk[k] * (crossprod(D, p * D) - tcrossprod(dp))
      ik <- idx[k, ]
      G[ik] <- G[ik] + gk
      H[ik, ik] <- H[ik, ik] + Hk
    }
    step <- tryCatch(solve(H + diag(1e-10, q), G),
                     error = function(e) G / pmax(diag(H), 1e-8))
    s <- 1
    repeat {
      cand <- theta + matrix(step[idx] * s, K)
      f1 <- obj(cand)
      if (is.finite(f1) && f1 >= f0 - 1e-12 * abs(f0)) break
      s <- s / 2
      if (s < 1e-8) { cand <- theta; f1 <- f0; break }
    }
    gain <- f1 - f0
    theta <- cand; f0 <- f1
    if (max(abs(step * s)) < tol || gain < 1e-13 * max(1, abs(f0))) break
  }
  theta
}

# Each item's within-class category probabilities (K x levels), the component
# table summed over the item's other members.
.ca_item_probs <- function(ms) {
  out <- vector("list", length(ms$ca_levels))
  for (g in seq_along(ms$comps)) {
    cm <- ms$comps[[g]]
    P  <- exp(ms$parameters$logp[[g]])
    for (m in seq_along(cm$items))
      out[[cm$items[m]]] <- t(rowsum(t(P), cm$grid[, m], reorder = TRUE))
  }
  lapply(out, function(p) { dimnames(p) <- NULL; p })
}

# The joint within-class table of two items (K x l_i x l_j as a list of K
# matrices): from their component when they share one, else the product.
.ca_pair_probs <- function(ms, i, j) {
  ip <- .ca_item_probs(ms)
  K  <- ms$n_components
  gi <- ms$item_comp[i]; gj <- ms$item_comp[j]
  if (gi != gj)
    return(lapply(seq_len(K), function(k) outer(ip[[i]][k, ], ip[[j]][k, ])))
  cm <- ms$comps[[gi]]
  P  <- exp(ms$parameters$logp[[gi]])
  mi <- match(i, cm$items); mj <- match(j, cm$items)
  lapply(seq_len(K), function(k) {
    t2 <- tapply(P[k, ], list(cm$grid[, mi], cm$grid[, mj]), sum)
    t2[is.na(t2)] <- 0
    unname(t2)
  })
}

# The log-prior (the M-step's objective term), in total log-likelihood units.
.ca_log_prior <- function(ms, K, centre, ks = seq_len(K)) {
  a <- .bayes_alpha(ms, "categorical") / (ms$ca_group$G %||% 1L)
  if (a <= 0) return(0)
  val <- 0
  for (g in seq_along(ms$comps))
    val <- val + (a / K) *
      sum(ms$parameters$logp[[g]][ks, , drop = FALSE] *
            rep(centre[[g]], each = length(ks)))
  val
}

# The association parameters, one row per pair (per cell for a nominal
# pair) and class.
# `where = TRUE` adds each row's component and column.
.ca_assoc_table <- function(ms, where = FALSE) {
  K  <- ms$n_components
  nm <- ms$item_names %||% paste0("Item", seq_along(ms$ca_levels))
  rows <- list()
  for (g in seq_along(ms$comps)) {
    cm <- ms$comps[[g]]
    if (!cm$n_assoc) next
    th <- ms$parameters$theta[[g]]
    for (c in seq_len(cm$n_assoc)) {
      r  <- cm$assoc_pair[c]
      cl <- cm$n_main + c
      lab <- paste(nm[ms$ca_pairs[r, 1L]], "with", nm[ms$ca_pairs[r, 2L]])
      rows[[length(rows) + 1L]] <- data.frame(
        pair = lab, cell = cm$assoc_cell[c], class = seq_len(K),
        estimate = th[, cl], comp = g, col = cl, stringsAsFactors = FALSE)
    }
  }
  if (!length(rows)) return(NULL)
  out <- do.call(rbind, rows)
  out$order <- match(out$pair, unique(out$pair))
  out <- out[order(out$order, out$cell, out$class), ]
  out$order <- NULL
  if (!where) out$comp <- out$col <- NULL
  rownames(out) <- NULL
  out
}

# Packing for the finish and the standard errors (.reported_vcov()): the free
# vector of the parameter map (.ca_apply_map()), which without constraints is
# every component's free parameters in .ca_free_index() order. The item terms
# are log odds against the first category, walled like every other packed
# logit (.qn_wall_hit()); the associations are free.
.qn_pack_cat_assoc <- function(ms)
  list(par = .ca_get_free(ms), kind = ms$ca_kind)

.qn_unpack_cat_assoc <- function(ms, par) .ca_set_logp(.ca_set_free(ms, par))

# The p x q matrix carrying a class's row of a component's parameter cells
# onto the free coordinates (zero rows for fixed cells; a coordinate shared by
# several cells collects them all).
.ca_cell_to_free <- function(ms, g, k) {
  m <- ms$ca_map[[g]][k, ]
  A <- matrix(0, length(m), ms$ca_q)
  f <- which(m > 0L)
  if (length(f)) A[cbind(f, m[f])] <- 1
  A
}

# Each case's score in the packed coordinates (R/qn_scores.R), n x q. In
# class k a case's log-probability on a component is the log of the cells
# consistent with its observed items, so its derivative in the loglinear
# term d is the design averaged over those cells (the class's table
# restricted to them) less the design averaged over every cell: "observed
# minus expected", with the unobserved items completed by the class's own
# table. A case that answered none of the component's items contributes
# nothing. Weighted by the posterior, summed over classes.
.ca_scores <- function(ms, X, R) {
  K   <- ms$n_components
  map <- .ca_data_map(ms, X)
  S   <- matrix(0, nrow(R), ms$ca_q)
  for (g in seq_along(ms$comps)) {
    mp <- map[[g]]
    D  <- ms$comps[[g]]$D
    if (!ncol(D)) next
    P  <- exp(ms$parameters$logp[[g]])
    for (k in seq_len(K)) {
      A <- .ca_cell_to_free(ms, g, k)
      if (!any(A != 0)) next
      Wk <- sweep(mp$mask, 2L, P[k, ], "*")
      Ec <- (Wk %*% D) / pmax(rowSums(Wk), 1e-300)
      dU <- sweep(Ec, 2L, drop(crossprod(D, P[k, ])), "-")
      dU[mp$empty, ] <- 0
      S  <- S + (R[, k] * dU[mp$pat, , drop = FALSE]) %*% A
    }
  }
  S
}

# The prior's gradient and diagonal curvature in the packed coordinates.
# The log-prior (.ca_log_prior()) is (a/K) sum_c centre_c log P_k(c) per
# class, a pseudo-table, so its gradient in a term is (a/K) times centre's
# design total less the centre's mass times the class's expected design, and
# its curvature is minus (a/K) times that mass times the design's covariance
# under the class's table. A coordinate shared by several cells of one class
# carries their cross terms.
.ca_prior_gh <- function(ms, centre, scale = 1) {
  K <- ms$n_components
  A <- scale * .bayes_alpha(ms, "categorical") / (ms$ca_group$G %||% 1L) / K
  g <- h <- numeric(ms$ca_q)
  if (!(A > 0)) return(list(g = g, h = h))
  for (gi in seq_along(ms$comps)) {
    D <- ms$comps[[gi]]$D
    if (!ncol(D)) next
    cen <- centre[[gi]]
    P   <- exp(ms$parameters$logp[[gi]])
    tot <- sum(cen)
    cd  <- drop(crossprod(D, cen))
    for (k in seq_len(K)) {
      Am <- .ca_cell_to_free(ms, gi, k)
      if (!any(Am != 0)) next
      ed <- drop(crossprod(D, P[k, ]))
      Hk <- -A * tot * (crossprod(D, P[k, ] * D) - tcrossprod(ed))
      g  <- g + drop(crossprod(Am, A * (cd - tot * ed)))
      h  <- h + colSums(Am * (Hk %*% Am))
    }
  }
  list(g = g, h = h)
}

# The rows measurement_estimates() reports: each item's within-class
# probabilities (a binary item's P(1), as for any binary item), then the
# associations.
.ca_measurement_rows <- function(ms, K, block) {
  nm <- ms$item_names %||% paste0("Item", seq_along(ms$ca_levels))
  ip <- .ca_item_probs(ms)
  out <- list()
  for (j in seq_along(ip)) {
    if (ms$ca_scale == "binary") {
      out[[j]] <- data.frame(block = block, parameter = "probability",
                             item = nm[j], category = NA_integer_,
                             class = seq_len(K), estimate = ip[[j]][, 2L],
                             stringsAsFactors = FALSE)
    } else {
      l <- ncol(ip[[j]])
      out[[j]] <- data.frame(block = block, parameter = "probability",
                             item = nm[j], category = rep(seq_len(l), each = K),
                             class = rep(seq_len(K), l),
                             estimate = as.vector(ip[[j]]),
                             stringsAsFactors = FALSE)
    }
  }
  at <- .ca_assoc_table(ms)
  if (!is.null(at))
    out[[length(out) + 1L]] <- data.frame(
      block = block, parameter = "association",
      item = ifelse(is.na(at$cell), at$pair, paste0(at$pair, " [", at$cell, "]")),
      category = NA_integer_, class = at$class, estimate = at$estimate,
      stringsAsFactors = FALSE)
  do.call(rbind, out)
}

# Reorder the classes (sort_model_classes()).
.ca_reorder <- function(ms, ord) {
  ms$parameters$theta <- lapply(ms$parameters$theta, function(t) t[ord, , drop = FALSE])
  ms$parameters$logp  <- lapply(ms$parameters$logp, function(t) t[ord, , drop = FALSE])
  # The map follows its classes.
  perm <- function(L) if (!is.null(L))
    lapply(L, function(t) if (!is.null(t)) t[ord, , drop = FALSE])
  .ca_apply_map(ms, perm(ms$ca_lab), perm(ms$ca_fixin))
}

# Draw items for cases of known class (simulate()).
.ca_draw <- function(ms, cl) {
  n   <- length(cl)
  off <- if (ms$ca_scale == "binary") 1L else 0L
  X   <- matrix(NA_real_, n, length(ms$ca_levels))
  for (g in seq_along(ms$comps)) {
    cm <- ms$comps[[g]]
    P  <- exp(ms$parameters$logp[[g]])
    for (k in unique(cl)) {
      i <- which(cl == k)
      cell <- sample.int(cm$ncell, length(i), TRUE, P[k, ])
      X[i, cm$items] <- cm$grid[cell, , drop = FALSE] - off
    }
  }
  colnames(X) <- ms$item_names
  X
}

# ------------------------------------------------------------------------------
# The constraint table (R/constraints.R) on linked items
# ------------------------------------------------------------------------------
#
# Rows name parameters as measurement_estimates() reports them:
#
#   * `parameter = "association"`, `item = "u1 with u2"` (either order; one cell
#     of a nominal pair as "u1 with u2 [2:3]", the whole pair without it). The
#     class matters only with `associations_equal = FALSE`; otherwise the
#     association is one number shared by the classes, and the row fixes or
#     ties that number.
#   * `parameter = "probability"` on an item. A `label` holds the item's terms
#     equal across the classes (or the items) sharing it. For an item in no
#     pair that is its whole distribution, as in every other categorical
#     family. For a linked item it is its distribution given its partners, the
#     loglinear item terms: a linked item's marginal distribution mixes in its
#     partners' terms and the association, so it is not a parameter the model
#     can hold equal. A `value` fixes a binary item in no pair at that
#     probability of a 1.
#
# The rows become labels and fixed values on the cells of the parameter map
# (.ca_apply_map()); the table is kept as `mm$constraints$table`, and its
# presence keeps the class numbering the table gives (sort_model_classes()).

# Which cells a row names: a list of (component, class, column) triples.
.ca_cons_cells <- function(mm, cn_row, K) {
  items <- mm$item_names
  if (cn_row$parameter == "probability") {
    j  <- match(cn_row$item, items)
    g  <- mm$item_comp[j]; cm <- mm$comps[[g]]; m <- match(j, cm$items)
    off <- sum(cm$levels[seq_len(m - 1L)] - 1L)
    cols <- off + seq_len(cm$levels[m] - 1L)
    return(list(g = g, k = rep(cn_row$class, length(cols)), col = cols))
  }
  s <- regmatches(cn_row$item, regexec(
    "^\\s*(.+?)\\s+with\\s+(.+?)\\s*(\\[\\s*([0-9]+)\\s*:\\s*([0-9]+)\\s*\\])?\\s*$",
    cn_row$item, perl = TRUE))[[1L]]
  if (!length(s))
    stop(sprintf(paste0("`constraints` names the association \"%s\"; write a ",
                        "pair as \"%s with %s\"."), cn_row$item, items[1L],
                 items[2L]), call. = FALSE)
  ij <- match(s[2:3], items)
  r  <- if (anyNA(ij)) NA_integer_ else
    which(mm$ca_pairs[, 1L] == min(ij) & mm$ca_pairs[, 2L] == max(ij))
  if (!length(r) || is.na(r[1L]))
    stop(sprintf(paste0("`constraints` names the association \"%s\", which is ",
                        "not among the freed pairs (`residual_associations`)."),
                 cn_row$item), call. = FALSE)
  g  <- mm$item_comp[min(ij)]; cm <- mm$comps[[g]]
  at <- which(cm$assoc_pair == r)
  if (nzchar(s[4L])) {
    if (mm$ca_scale != "nominal")
      stop(sprintf(paste0("\"%s\" names a cell, but a %s pair has one ",
                          "association: drop the [ ]."), cn_row$item,
                   mm$ca_scale), call. = FALSE)
    # The cell is written in the pair's own order.
    cell <- if (ij[1L] < ij[2L]) paste0(s[5L], ":", s[6L]) else paste0(s[6L], ":", s[5L])
    at <- at[cm$assoc_cell[at] %in% cell]
    if (!length(at))
      stop(sprintf(paste0("\"%s\" names a cell the pair does not have; its ",
                          "cells run from 2:2 against the first categories."),
                   cn_row$item), call. = FALSE)
  }
  cols <- cm$n_main + at
  ks <- if (isTRUE(mm$ca_equal)) seq_len(K) else cn_row$class
  list(g = g, k = rep(ks, each = length(cols)), col = rep(cols, length(ks)),
       pos = rep(seq_along(cols), length(ks)))
}

# Validate a normalised table (.constraints_validate() hands it over) and
# return it with the labels and fixed values it puts on the map.
.ca_cons_build <- function(cn, item_names, K, mm) {
  if (any(!is.na(cn$block)) || any(!is.na(cn$group)))
    stop("`constraints` names a `block` or a `group`, but this model has ",
         "neither.", call. = FALSE)
  bad <- setdiff(unique(cn$parameter), c("probability", "association"))
  if (length(bad))
    stop(sprintf(paste0("`constraints` names %s; with residual associations ",
                        "the parameters are \"probability\" (an item) and ",
                        "\"association\" (a freed pair)."),
                 paste0("\"", bad, "\"", collapse = ", ")), call. = FALSE)
  has_v <- !is.na(cn$value); has_l <- !is.na(cn$label) & nzchar(cn$label)
  if (any(has_v & has_l))
    stop("A row of `constraints` holds a `value` or a `label`, not both: a ",
         "fixed parameter is equal to anything tied to it already.",
         call. = FALSE)
  if (any(!has_v & !has_l))
    stop("Every row of `constraints` needs a `value` (to fix the parameter) or ",
         "a `label` (to hold it equal to the other rows with that label).",
         call. = FALSE)
  cn$label[!has_l] <- NA_character_
  pr <- cn$parameter == "probability"
  badi <- setdiff(unique(cn$item[pr]), item_names)
  if (length(badi))
    stop(sprintf("`constraints` names %s, which %s not among the indicators (%s).",
                 paste0("\"", badi, "\"", collapse = ", "),
                 if (length(badi) > 1L) "are" else "is",
                 paste(item_names, collapse = ", ")), call. = FALSE)
  need_class <- pr | !isTRUE(mm$ca_equal)
  if (any(need_class & (is.na(cn$class) | cn$class < 1L | cn$class > K)))
    stop(sprintf("Every `class` in `constraints` must be a class number from 1 to %d.",
                 K), call. = FALSE)
  if (any(pr & !is.na(cn$category)))
    stop("A row on an item's probabilities holds the item as a whole: leave ",
         "`category` NA.", call. = FALSE)
  j <- match(cn$item, item_names)
  lone <- !is.na(j) & vapply(j, function(x)
    if (is.na(x)) FALSE else length(mm$comps[[mm$item_comp[x]]]$items) == 1L, TRUE)
  if (any(pr & has_v & (mm$ca_scale != "binary" | !lone)))
    stop(paste0("A fixed probability needs a binary item in no pair: a linked ",
                "item's probabilities mix in its partners and the association, ",
                "and a polytomous item's categories move together. Tie them ",
                "with a `label` instead."), call. = FALSE)
  if (any(pr & has_v & (cn$value <= 0 | cn$value >= 1)))
    stop(paste0("With residual associations a fixed probability lies strictly ",
                "between 0 and 1."), call. = FALSE)
  mixed <- tapply(cn$parameter[has_l], cn$label[has_l],
                  function(p) length(unique(p)) > 1L)
  if (any(mixed))
    stop("A `label` ties parameters of one kind only; ",
         paste0("\"", names(mixed)[mixed], "\"", collapse = ", "),
         " mixes kinds.", call. = FALSE)
  lab <- lapply(mm$comps, function(cm) matrix(NA_character_, K, ncol(cm$D)))
  fix <- lapply(mm$comps, function(cm) matrix(NA_real_, K, ncol(cm$D)))
  hit <- lapply(mm$comps, function(cm) matrix(FALSE, K, ncol(cm$D)))
  width <- list()
  for (i in seq_len(nrow(cn))) {
    ce <- .ca_cons_cells(mm, cn[i, ], K)
    g  <- ce$g; at <- cbind(ce$k, ce$col)
    if (any(hit[[g]][at]))
      stop(sprintf("`constraints` names the %s of %s%s more than once.",
                   cn$parameter[i], cn$item[i],
                   if (need_class[i]) paste(" in class", cn$class[i]) else ""),
           call. = FALSE)
    hit[[g]][at] <- TRUE
    if (has_v[i]) {
      fix[[g]][at] <- if (pr[i]) stats::qlogis(cn$value[i]) else cn$value[i]
    } else {
      pos <- if (pr[i]) ce$col - min(ce$col) + 1L else ce$pos
      # Positional keys: category c ties category c, cell c cell c.
      key <- paste0(cn$label[i], "#", pos)
      w <- length(unique(pos))
      if (!is.null(width[[cn$label[i]]]) && width[[cn$label[i]]] != w)
        stop(sprintf(paste0("The label \"%s\" ties parameters of different ",
                            "shapes (items with different numbers of ",
                            "categories, or a whole nominal pair with one ",
                            "cell)."), cn$label[i]), call. = FALSE)
      width[[cn$label[i]]] <- w
      lab[[g]][at] <- key
    }
  }
  list(table = cn, grids = list(), lab = lab, fix = fix)
}

# measurement_estimates()'s `constrained` column, in .ca_measurement_rows()
# order: "fixed", the tie's label, or NA.
.ca_cons_row_labels <- function(mm, n_rows) {
  K <- mm$n_components
  one <- function(g, k, cols) {
    if (any(!is.na(mm$ca_fixin[[g]][k, cols]))) return("fixed")
    l <- mm$ca_lab[[g]][k, cols]
    if (all(is.na(l))) NA_character_ else sub("#[0-9]+$", "", l[!is.na(l)][1L])
  }
  out <- character(0)
  for (j in seq_along(mm$ca_levels)) {
    g <- mm$item_comp[j]; cm <- mm$comps[[g]]; m <- match(j, cm$items)
    cols <- sum(cm$levels[seq_len(m - 1L)] - 1L) + seq_len(cm$levels[m] - 1L)
    lk <- vapply(seq_len(K), function(k) one(g, k, cols), "")
    out <- c(out, if (mm$ca_scale == "binary") lk else rep(lk, mm$ca_levels[j]))
  }
  at <- .ca_assoc_table(mm, where = TRUE)
  if (!is.null(at))
    out <- c(out, vapply(seq_len(nrow(at)), function(i)
      one(at$comp[i], at$class[i], at$col[i]), ""))
  out <- out[seq_len(min(n_rows, length(out)))]
  c(out, rep(NA_character_, n_rows - length(out)))
}

# ------------------------------------------------------------------------------
# Several groups (fit_mixture(group =, group_effects = "both"/"measurement"))
# ------------------------------------------------------------------------------
#
# The multiple-group profile model's route (R/lpa_covariances.R): the data are
# padded into one copy of the items per group (.pad_group_blocks()), a case
# observing only its own group's copy, and one emission carries every copy,
# each group's pairs inside its own copy. What is held equal across groups is
# a tie on the parameter map (.ca_apply_map()), class by class:
#
#   * `group_invariant_params = "probabilities"`: every item's terms;
#   * `group_invariant_params = "associations"`: every association;
#   * `group_invariant_items`: whole items -- their terms, and every pair both
#     of whose items are held.
#
# The prior is the multiple-group latent class model's (Part 57): each group's
# copy of a component carries 1 / G of the categorical constant, centred on
# the pooled data, so a component held equal across groups carries the
# single-group prior exactly and the configural model is separable by group.

# The unpadded n x J matrix: each case's values from its own group's columns.
.ca_unpad <- function(X, J, G) {
  out <- X[, seq_len(J), drop = FALSE]
  if (G > 1L) for (g in 2:G) {
    B <- X[, (g - 1L) * J + seq_len(J), drop = FALSE]
    take <- rowSums(!is.na(B)) > 0
    out[take, ] <- B[take, ]
  }
  out
}

.ca_group_setup <- function(ca, X, gfac, inv_items, inv_params, K) {
  G <- nlevels(gfac); J <- ncol(X)
  items <- ca$items
  inv_params <- inv_params %||% character(0)
  bad <- setdiff(inv_params, c("probabilities", "associations"))
  if (length(bad))
    stop(sprintf(paste0("With residual associations `group_invariant_params` ",
                        "takes \"probabilities\" (every item's terms) and/or ",
                        "\"associations\"; not %s."),
                 paste0("\"", bad, "\"", collapse = ", ")), call. = FALSE)
  inv_j <- integer(0)
  if (length(inv_items)) {
    if (length(inv_params))
      stop("Use either `group_invariant_items` (whole items held equal across ",
           "groups) or `group_invariant_params` (one kind of parameter held ",
           "equal, for every item), not both.", call. = FALSE)
    inv_j <- if (is.character(inv_items)) match(inv_items, items) else
      as.integer(inv_items)
    if (anyNA(inv_j) || any(inv_j < 1L | inv_j > J))
      stop("`group_invariant_items` names an item that is not an indicator.",
           call. = FALSE)
  }
  Xp <- .pad_group_blocks(as.matrix(X), gfac)
  a  <- ca$args
  pr <- a$ca_pairs
  pairs <- do.call(rbind, lapply(seq_len(G), function(g) pr + (g - 1L) * J))
  args <- utils::modifyList(a, list(ca_levels = rep(a$ca_levels, G), ca_pairs = pairs,
                                    item_names = colnames(Xp),
                                    ca_group = list(G = G, J = J)))
  # The labels, on the components of the padded emission.
  tmp <- do.call(cat_assoc_model, c(list(n_components = K), args))
  p_inv <- "probabilities" %in% inv_params
  a_inv <- "associations" %in% inv_params
  lab <- lapply(tmp$comps, function(cm) {
    L <- matrix(NA_character_, K, ncol(cm$D))
    base <- (cm$items - 1L) %% J + 1L
    col <- 0L
    for (m in seq_along(cm$items)) {
      w <- cm$levels[m] - 1L
      if (p_inv || base[m] %in% inv_j)
        for (k in seq_len(K))
          L[k, col + seq_len(w)] <- sprintf("i%d.%d#%d", base[m], k, seq_len(w))
      col <- col + w
    }
    for (c in seq_len(cm$n_assoc)) {
      r  <- cm$assoc_pair[c]
      rb <- (r - 1L) %% nrow(pr) + 1L
      if (!(a_inv || all(pr[rb, ] %in% inv_j))) next
      pos <- sum(cm$assoc_pair[seq_len(c)] == r)
      L[, cm$n_main + c] <- if (isTRUE(a$ca_equal))
        sprintf("a%d#%d", rb, pos) else sprintf("a%d.%d#%d", rb, seq_len(K), pos)
    }
    L
  })
  args$ca_labels <- lab
  out <- ca
  out$args <- args
  out$items <- colnames(Xp)
  out$groups <- list(levels = levels(gfac), G = G, J = J, items = items,
                     invariant_items = items[inv_j], invariant_params = inv_params,
                     n_comp = length(tmp$comps) %/% G)
  # One group's own fit (the warm start) under the configural model's share
  # of the constant.
  out$group_args <- utils::modifyList(a, list(ca_group = list(G = G, J = J, one = TRUE)))
  list(X = Xp, spec = out)
}

# The warm start (.lpa_cov_group_warm()'s reasoning): the pooled fit in every
# group's copy, each group's own fit put in its copy where there is one, its
# classes matched to the pooled fit's, then the ties levelled.
.ca_group_warm <- function(pooled, group_mms, G, C) {
  force(pooled); force(group_mms)
  sig <- function(mm) do.call(cbind, .ca_item_probs(mm))
  function(model_state, X, Y) {
    if (is.null(pooled$mm)) return(NULL)
    mm <- init_params(model_state$mm, X, NULL)
    ref <- pooled$mm
    for (g in seq_len(G)) {
      src <- ref$parameters$theta
      one <- group_mms[[g]]
      if (!is.null(one)) {
        perm <- try(align_classes(sig(ref), sig(one)), silent = TRUE)
        if (!inherits(perm, "try-error"))
          src <- lapply(one$parameters$theta, function(M) M[perm, , drop = FALSE])
      }
      for (c in seq_len(C)) mm$parameters$theta[[(g - 1L) * C + c]] <- src[[c]]
    }
    list(weights = pooled$weights, mm = .ca_enforce(.ca_set_logp(mm)))
  }
}

# ------------------------------------------------------------------------------
# fit_mixture() set-up
# ------------------------------------------------------------------------------

# Validate `residual_associations` against the measurement and the data, and
# return the emission's arguments. Slice 1: a single categorical measurement
# type, one group, no structural extras listed in `unsupported`.
.ca_setup <- function(spec, equal, measurement, indicators, cats, unsupported) {
  bad <- names(unsupported)[vapply(unsupported, isTRUE, logical(1))]
  if (length(bad))
    stop("`residual_associations` is not available yet together with ",
         paste(bad, collapse = ", "), ".", call. = FALSE)
  fams <- c(binary = "binary", bernoulli = "binary", categorical = "nominal",
            multinoulli = "nominal", ordinal = "ordinal")
  X <- as.matrix(indicators)
  # A mixed measurement model (a named list): the pairs link items inside one
  # categorical block, which becomes this emission as a sub-model of the
  # mixed model, beside the other blocks.
  block <- NULL
  if (is.list(measurement)) {
    nm <- names(measurement)
    blocks <- make.unique(nm, sep = "_")
    cat_b <- which(nm %in% names(fams))
    sel_items <- lapply(measurement, function(s)
      if (is.character(s)) s else colnames(X)[as.integer(s)])
    named <- unlist(lapply(if (is.list(spec)) spec else list(spec), as.character))
    named <- unique(trimws(unlist(strsplit(named, "\\s+with\\s+", perl = TRUE))))
    hit <- cat_b[vapply(cat_b, function(b) any(named %in% sel_items[[b]]), TRUE)]
    if (identical(tolower(named), "all")) hit <- cat_b
    if (length(hit) == 1L &&
        any(setdiff(named, sel_items[[hit]]) %in% unlist(sel_items)))
      hit <- integer(0)
    if (length(hit) != 1L)
      stop(paste0("`residual_associations` links items inside one categorical ",
                  "block of a mixed `measurement`; name pairs from a single ",
                  "binary, categorical or ordinal block."), call. = FALSE)
    block <- blocks[hit]
    items <- sel_items[[hit]]
    if (is.null(items) || anyNA(items))
      stop("Name the categorical block's indicators so their pairs can be named.",
           call. = FALSE)
    scale <- fams[[nm[hit]]]
    X <- X[, items, drop = FALSE]
    cats <- NULL
  } else {
    if (!(is.character(measurement) && length(measurement) == 1L &&
          measurement %in% names(fams)))
      stop("`residual_associations` links categorical items: it needs ",
           "`measurement = \"binary\"`, \"categorical\" or \"ordinal\" (or a ",
           "mixed `measurement` with such a block). For continuous items use ",
           "`residual_covariances`.", call. = FALSE)
    scale <- fams[[measurement]]
    items <- colnames(X) %||% paste0("Item", seq_len(ncol(X)))
  }
  pairs <- tryCatch(.lpa_residual_pairs(spec, items), error = function(e)
    stop(gsub("residual_covariances", "residual_associations", conditionMessage(e),
              fixed = TRUE), call. = FALSE))
  if (!nrow(pairs))
    stop("`residual_associations` names no pair.", call. = FALSE)
  levels <- if (scale == "binary") rep(2L, ncol(X)) else
    as.integer(cats %||% apply(X, 2L, max, na.rm = TRUE))
  list(scale = scale, pairs = pairs, items = items, block = block,
       args = list(ca_scale = scale, ca_levels = levels, ca_pairs = pairs,
                   ca_equal = isTRUE(equal %||% TRUE), item_names = items))
}

.is_cat_assoc <- function(mm) inherits(mm, "cat_assoc")

# The engine arguments that rebuild a fitted emission at the same number of
# classes (a bootstrap replicate, .refit_cat_args()): the pairs, how they are
# shared, the constraint map and the group layout. A mixed model carries them
# in its stored descriptor already, so NULL for anything but this emission.
.ca_refit_args <- function(mm) {
  if (!.is_cat_assoc(mm)) return(NULL)
  Filter(Negate(is.null), list(
    ca_scale = mm$ca_scale, ca_levels = mm$ca_levels, ca_pairs = mm$ca_pairs,
    ca_equal = mm$ca_equal, item_names = mm$item_names,
    ca_labels = mm$ca_lab, ca_fixed = mm$ca_fixin, ca_group = mm$ca_group))
}

# The block print() and summary() show.
.ca_report <- function(ms) {
  list(table = .ca_assoc_table(ms), equal = ms$ca_equal, scale = ms$ca_scale,
       pairs = ms$ca_pairs, items = ms$item_names)
}

.print_ca_report <- function(x) {
  t <- x$table
  if (is.null(t)) return(invisible())
  K <- max(t$class)
  lab <- ifelse(is.na(t$cell), t$pair, paste0(t$pair, " [", t$cell, "]"))
  cat(sprintf("\nResidual associations (log odds ratio%s, %s):\n",
              if (x$scale == "ordinal") " per category step" else "",
              if (x$equal) "equal across classes" else "by class"))
  if (x$equal) {
    keep <- t$class == 1L
    v <- t$estimate[keep]
    cat(paste0(sprintf("  %-*s %8.3f  (OR %.2f)", max(nchar(lab[keep])),
                       lab[keep], v, exp(v)), collapse = "\n"), "\n", sep = "")
  } else {
    u <- unique(lab)
    m <- matrix(t$estimate, ncol = K, byrow = TRUE)
    cat(sprintf("  %-*s %s\n", max(nchar(u)), "",
                paste(sprintf("%8s", paste0("Class ", seq_len(K))), collapse = "")))
    for (i in seq_along(u))
      cat(sprintf("  %-*s %s\n", max(nchar(u)), u[i],
                  paste(sprintf("%8.3f", m[i, ]), collapse = "")))
  }
  invisible()
}

# The emission as the flat categorical family it reports like: each item's
# within-class marginal probabilities, for the profile plots. NULL for any
# other emission.
.ca_view <- function(mm) {
  if (!inherits(mm, "cat_assoc")) return(NULL)
  K  <- mm$n_components
  ip <- .ca_item_probs(mm)
  nm <- mm$item_names
  if (mm$ca_scale == "binary") {
    pis <- vapply(ip, function(p) p[, 2L], numeric(K))
    pis <- matrix(pis, K)
    colnames(pis) <- nm
    st <- categorical_model(K, type = "bernoulli")
  } else {
    L   <- max(mm$ca_levels)
    pis <- do.call(cbind, lapply(ip, function(p) cbind(p, matrix(0, K, L - ncol(p)))))
    st  <- categorical_model(K, type = "multinoulli", max_val = L, cats = mm$ca_levels)
  }
  st$parameters$pis <- pis
  st$item_names <- nm
  st
}

# compare_mixtures() and blrt() call the engine directly: resolve
# `residual_associations` in their `...` as fit_mixture() does, so the pairs
# are not dropped without a word.
.ca_dots <- function(dots, measurement, X) {
  if (is.null(dots$residual_associations)) {
    if (!is.null(dots$associations_equal))
      stop("`associations_equal` says how the residual associations are ",
           "shared by the classes; name them with `residual_associations` ",
           "first.", call. = FALSE)
    return(list(dots = dots, measurement = measurement, spec = NULL))
  }
  X <- as.matrix(X)
  cats <- if (identical(measurement, "binary")) NULL else .observed_cats(X)
  spec <- .ca_setup(
    dots$residual_associations, dots$associations_equal, measurement, X, cats,
    list(group = !is.null(dots$group), constraints = !is.null(dots$constraints),
         predictors_items = !is.null(dots$predictors_items),
         residual_covariances = !is.null(dots$residual_covariances),
         `a mixed measurement` = is.list(measurement)))
  dots[c("residual_associations", "associations_equal")] <- NULL
  dots <- utils::modifyList(dots, spec$args)
  list(dots = dots, measurement = "cat_assoc", spec = spec)
}
