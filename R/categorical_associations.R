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
                            ca_equal = TRUE, item_names = NULL, ...) {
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
                item_comp = match(comp, ids))
  class(state) <- c("cat_assoc", "emission")
  state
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

.ca_logp <- function(D, theta) {
  eta <- tcrossprod(theta, D)
  eta - (apply(eta, 1L, max) + log(rowSums(exp(eta - apply(eta, 1L, max)))))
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
  .ca_set_logp(model_state)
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
n_parameters.cat_assoc <- function(model_state, ...) {
  K <- model_state$n_components
  sum(vapply(model_state$comps, function(cm) max(.ca_free_index(cm, K)), 0))
}

# The prior's centre on each component's cells: the product of its items'
# marginal distributions among the cases that answered every item of the
# component, the independence model fitted to the component's own observed
# table. On a lone item it is that item's observed marginal, the centre of
# every other categorical family.
.ca_prior_centre <- function(ms, X, w = NULL) {
  X   <- as.matrix(X)
  off <- if (ms$ca_scale == "binary") 1L else 0L
  w   <- w %||% rep(1, nrow(X))
  lapply(ms$comps, function(cm) {
    A  <- X[, cm$items, drop = FALSE] + off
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
  a     <- prior_scale * alpha / K
  cen   <- if (a > 0) .ca_prior_centre(model_state, X, weights)
  for (g in seq_along(model_state$comps)) {
    cm <- model_state$comps[[g]]
    mp <- map[[g]]
    W  <- rowsum(R, mp$pat, reorder = TRUE)
    W[mp$empty, ] <- 0
    P    <- exp(model_state$parameters$logp[[g]])
    Pobs <- pmax(mp$mask %*% t(P), 1e-300)
    N    <- P * t(crossprod(mp$mask, W / Pobs))
    if (a > 0) N <- N + rep(a * cen[[g]], each = K)
    th <- if (length(cm$items) == 1L) {
      # A lone item: its class probabilities in closed form.
      pk <- N / pmax(rowSums(N), 1e-300)
      lg <- log(pmax(pk, 1e-300))
      lg[, -1L, drop = FALSE] - lg[, 1L]
    } else .ca_newton(cm, N, model_state$parameters$theta[[g]])
    model_state$parameters$theta[[g]] <- th
  }
  .ca_set_logp(model_state)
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
  a <- .bayes_alpha(ms, "categorical")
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
.ca_assoc_table <- function(ms) {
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
        estimate = th[, cl], stringsAsFactors = FALSE)
    }
  }
  if (!length(rows)) return(NULL)
  out <- do.call(rbind, rows)
  out$order <- match(out$pair, unique(out$pair))
  out <- out[order(out$order, out$cell, out$class), ]
  out$order <- NULL
  rownames(out) <- NULL
  out
}

# Packing for the differenced standard errors (.reported_vcov()): every
# component's free parameters, in .ca_free_index() order.
.qn_pack_cat_assoc <- function(ms) {
  K <- ms$n_components
  parts <- lapply(seq_along(ms$comps), function(g) {
    cm  <- ms$comps[[g]]
    idx <- .ca_free_index(cm, K)
    th  <- ms$parameters$theta[[g]]
    v <- numeric(max(idx)); v[idx] <- th
    # The item terms are log odds against the first category, walled like
    # every other packed logit (.qn_wall_hit()); the associations are free.
    kd <- character(max(idx))
    kd[idx] <- rep(ifelse(seq_len(ncol(cm$D)) <= cm$n_main, "logit", "free"),
                   each = K)
    list(par = v, kind = kd)
  })
  list(par = unlist(lapply(parts, `[[`, "par")),
       kind = unlist(lapply(parts, `[[`, "kind")))
}

.qn_unpack_cat_assoc <- function(ms, par) {
  K <- ms$n_components
  at <- 0L
  for (g in seq_along(ms$comps)) {
    cm  <- ms$comps[[g]]
    idx <- .ca_free_index(cm, K)
    q   <- max(idx)
    v   <- par[at + seq_len(q)]
    ms$parameters$theta[[g]] <- matrix(v[idx], K)
    at <- at + q
  }
  .ca_set_logp(ms)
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
  ms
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
  if (!(is.character(measurement) && length(measurement) == 1L &&
        measurement %in% names(fams)))
    stop("`residual_associations` links categorical items: it needs ",
         "`measurement = \"binary\"`, \"categorical\" or \"ordinal\". ",
         "For continuous items use `residual_covariances`.", call. = FALSE)
  scale <- fams[[measurement]]
  X <- as.matrix(indicators)
  items <- colnames(X) %||% paste0("Item", seq_len(ncol(X)))
  pairs <- .lpa_residual_pairs(spec, items)
  if (!nrow(pairs))
    stop("`residual_associations` names no pair.", call. = FALSE)
  levels <- if (scale == "binary") rep(2L, ncol(X)) else
    as.integer(cats %||% apply(X, 2L, max, na.rm = TRUE))
  list(scale = scale, pairs = pairs, items = items,
       args = list(ca_scale = scale, ca_levels = levels, ca_pairs = pairs,
                   ca_equal = isTRUE(equal %||% TRUE), item_names = items))
}

.is_cat_assoc <- function(mm) inherits(mm, "cat_assoc")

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
         residual_covariances = !is.null(dots$residual_covariances)))
  dots[c("residual_associations", "associations_equal")] <- NULL
  dots <- utils::modifyList(dots, spec$args)
  list(dots = dots, measurement = "cat_assoc", spec = spec)
}
