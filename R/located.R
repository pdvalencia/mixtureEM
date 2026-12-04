# ==============================================================================
# Located (ordered) latent classes (0.8-A33)
# ==============================================================================
#
# "Are my classes different kinds of people, or points along one dimension?"
# A located latent class model answers the second half of the question. Each
# class k sits at a score g_k on one latent dimension, and every item has one
# intercept and one slope on that score instead of a free profile per class
# (McCutcheon 2002, eq. 17; Formann 1992; Lindsay, Clogg & Grego 1991; Heinen
# 1996):
#
#   binary       logit P(y = 1 | k)          = a_j + b_j g_k
#   ordinal      log P(y = c | k) / P(c - 1 | k) = a_jc + b_j g_k
#                (adjacent categories, one slope per item: partial credit)
#   nominal      log P(y = c | k) / P(y = 1 | k) = a_jc + b_jc g_k
#   continuous   E(y | k) = a_j + b_j g_k, one residual variance per item
#
# The scores are fixed (equally spaced on [-1, 1] unless the user gives them),
# so with the same number of classes the located model is the unrestricted
# model under linear restrictions: nested, and compared by a likelihood-ratio
# test. With two classes and one slope per item the two are the same model.
#
# Every indicator of the model is carried by this one emission, so mixed item
# types share one set of scores. Item coefficients live in one vector `beta`
# (item by item); a constraint table can fix coordinates or tie them across
# items (equal slopes), through the map beta = M theta + f.
#
# The M-step is one Newton fit of theta to the posterior-weighted class tables
# (categorical items) and class moments (continuous items), with the prior's
# pseudo-counts added to the tables; then each residual variance in closed
# form. Concave in theta for fixed variances, so the step only climbs (ECM).
#
# Classes are numbered by their score, never by their size: class 1 is the
# lowest point of the dimension.

.loc_types <- c("binary", "ordinal", "nominal", "continuous")

# A cap on a categorical coefficient: past +-30 a probability is within 1e-13
# of 0 or 1, so the bound moves nothing while keeping Newton from chasing an
# estimate that is infinite (an item never, or always, endorsed at one end).
.loc_bound <- 30

#' Constructor for the located latent class emission
#'
#' @param n_components Number of classes.
#' @param loc_type Character vector, one of `.loc_types` per item.
#' @param loc_levels Integer vector, categories per item (2 for binary, NA
#'   for continuous).
#' @param loc_scores Numeric vector of length `n_components`, the class scores.
#' @param item_names Item names.
#' @param loc_constraints A constraint table (data frame) or NULL.
#' @param ... Unused.
#' @keywords internal
#' @noRd
located_model <- function(n_components, loc_type, loc_levels, loc_scores = NULL,
                          item_names = NULL, loc_constraints = NULL,
                          loc_estimate = FALSE, ...) {
  K <- n_components
  J <- length(loc_type)
  if (is.null(loc_scores)) loc_scores <- .loc_default_scores(K)
  items <- lapply(seq_len(J), function(j) .loc_item_design(loc_type[j], loc_levels[j]))
  p     <- vapply(items, function(it) ncol(it$A), 1L)
  idx   <- split(seq_len(sum(p)), rep(seq_len(J), p))
  names(idx) <- NULL
  st <- list(n_components = K, parameters = list(),
             loc_type = loc_type, loc_levels = as.integer(loc_levels),
             item_names = item_names %||% paste0("Item", seq_len(J)),
             items = items, idx = idx, n_beta = sum(p),
             cat_items = which(loc_type != "continuous"),
             cont_items = which(loc_type == "continuous"))
  st$parameters$class_scores <- matrix(as.numeric(loc_scores), ncol = 1L)
  # Estimated scores: the two end classes stay at -1 and 1, which fixes where
  # the dimension starts and how long it is; the others are free within
  # them. Any configuration of distinct scores maps onto this one by moving
  # and stretching the dimension (the intercepts and slopes follow) and
  # renaming the classes, so the bounds are a normalisation, not a
  # restriction (Hagenaars 2002, ch. 9, note 2).
  st$loc_estimate <- isTRUE(loc_estimate) && K >= 3L
  st$free_scores  <- if (st$loc_estimate) 2:(K - 1L) else integer(0)
  st$map <- .loc_constraint_map(st, loc_constraints)
  # EM accelerated by squared extrapolation on the finish's coordinates
  # (.em_squarem(), R/em_core.R).
  st$em_squarem <- TRUE
  # A two-stage search: every start runs a short pass, the best fifth (at
  # least four) run on to convergence.
  st$em_stage1 <- list(iter = 20L, frac = 0.2, min_keep = 4L)
  class(st) <- c("located", "emission")
  st
}

.is_located <- function(mm) inherits(mm, "located")

.loc_default_scores <- function(K) if (K == 1L) 0 else seq(-1, 1, length.out = K)

# Design of one item: eta_kc = (A[c, ] + g_k * B[c, ]) %*% beta_j, categories
# c = 1..C (the first is the reference); for a continuous item the mean is
# (A + g_k B) %*% beta_j with A = (1, 0), B = (0, 1).
.loc_item_design <- function(type, C) {
  if (type == "continuous") {
    return(list(A = matrix(c(1, 0), 1), B = matrix(c(0, 1), 1),
                labels = c("intercept", "slope"), cat = c(NA, NA)))
  }
  if (type == "binary") C <- 2L
  if (type %in% c("binary", "ordinal")) {
    q <- C - 1L
    A <- matrix(0, C, q + 1L); B <- matrix(0, C, q + 1L)
    for (c in seq_len(C)) {
      if (c > 1L) A[c, seq_len(c - 1L)] <- 1
      B[c, q + 1L] <- c - 1L
    }
    cat <- if (type == "binary") c(NA, NA) else c(seq_len(q) + 1L, NA)
    return(list(A = A, B = B, labels = c(rep("intercept", q), "slope"), cat = cat))
  }
  # nominal
  q <- C - 1L
  A <- matrix(0, C, 2L * q); B <- matrix(0, C, 2L * q)
  for (c in seq_len(q)) { A[c + 1L, c] <- 1; B[c + 1L, q + c] <- 1 }
  list(A = A, B = B, labels = rep(c("intercept", "slope"), each = q),
       cat = rep(seq_len(q) + 1L, 2L))
}

# ------------------------------------------------------------------------------
# The constraint map: beta = M theta + f
# ------------------------------------------------------------------------------

# Rows of the table: `parameter` ("intercept" or "slope"), `item`, optional
# `category` (an ordinal intercept, a nominal intercept or slope: the category
# whose contrast it is, 2..C), and either `value` (fixed) or `label` (rows
# sharing a label are held equal). A row naming no category on an item with
# several coordinates of that kind applies to all of them.
.loc_constraint_map <- function(st, cn) {
  P <- st$n_beta
  coord_item <- rep(seq_along(st$idx), lengths(st$idx))
  coord_par  <- unlist(lapply(st$items, `[[`, "labels"), use.names = FALSE)
  coord_cat  <- unlist(lapply(st$items, `[[`, "cat"), use.names = FALSE)
  fixed <- rep(NA_real_, P)
  label <- rep(NA_character_, P)
  if (!is.null(cn) && NROW(cn)) {
    cn <- as.data.frame(cn, stringsAsFactors = FALSE)
    if (!"parameter" %in% names(cn) || !"item" %in% names(cn))
      stop("A located model's `constraints` table needs the columns `parameter` ",
           "(\"intercept\" or \"slope\") and `item`, plus `value` or `label`.",
           call. = FALSE)
    bad <- setdiff(unique(cn$parameter), c("intercept", "slope"))
    if (length(bad))
      stop(sprintf(paste0("In a located model the item parameters are ",
                          "\"intercept\" and \"slope\"; the table names %s."),
                   paste0("\"", bad, "\"", collapse = ", ")), call. = FALSE)
    for (r in seq_len(nrow(cn))) {
      it <- cn$item[r]
      j  <- if (is.numeric(it)) as.integer(it) else match(it, st$item_names)
      if (is.na(j) || j < 1L || j > length(st$idx))
        stop(sprintf("The constraint table names an unknown item: %s.", it),
             call. = FALSE)
      hit <- which(coord_item == j & coord_par == cn$parameter[r])
      cc  <- if ("category" %in% names(cn)) cn$category[r] else NA
      if (!is.na(cc)) hit <- hit[!is.na(coord_cat[hit]) & coord_cat[hit] == cc]
      if (!length(hit))
        stop(sprintf("Item %s has no %s%s.", st$item_names[j], cn$parameter[r],
                     if (!is.na(cc)) paste(" for category", cc) else ""),
             call. = FALSE)
      v  <- if ("value" %in% names(cn)) suppressWarnings(as.numeric(cn$value[r])) else NA
      lb <- if ("label" %in% names(cn)) as.character(cn$label[r]) else NA
      if (!is.na(v) && !is.na(lb) && nzchar(lb))
        stop("A constraint row gives both a `value` and a `label`; give one.",
             call. = FALSE)
      if (!is.na(v)) fixed[hit] <- v
      else if (!is.na(lb) && nzchar(lb)) {
        # Several coordinates of one row share the label only with the same
        # category position on the other items, so add the category.
        label[hit] <- if (length(hit) > 1L) paste(lb, coord_cat[hit], sep = "\r") else lb
      } else stop("Each constraint row needs a `value` or a `label`.", call. = FALSE)
    }
    if (any(st$loc_type[unique(coord_item[!is.na(label)])] == "continuous") &&
        any(st$loc_type[unique(coord_item[!is.na(label)])] != "continuous")) {
      labs <- unique(label[!is.na(label)])
      for (lb in labs) {
        ty <- unique(st$loc_type[coord_item[which(label == lb)]] == "continuous")
        if (length(ty) > 1L)
          stop("A label ties a continuous item's coefficient to a categorical ",
               "item's; they are on different scales.", call. = FALSE)
      }
    }
  }
  free <- is.na(fixed)
  key  <- ifelse(is.na(label), paste0("\u0001", seq_len(P)), label)
  key[!free] <- NA
  ukey <- unique(key[free])
  M <- matrix(0, P, length(ukey))
  M[cbind(which(free), match(key[free], ukey))] <- 1
  f <- ifelse(is.na(fixed), 0, fixed)
  list(M = M, f = f, fixed = fixed, label = label,
       identity = all(free) && ncol(M) == P,
       coord_item = coord_item, coord_par = coord_par, coord_cat = coord_cat,
       table = cn)
}

.loc_theta <- function(mm, beta) {
  M <- mm$map$M
  if (mm$map$identity) return(beta)
  # Least squares back onto the map (exact when beta lies on it).
  drop(solve(crossprod(M), crossprod(M, beta - mm$map$f)))
}
.loc_beta <- function(mm, theta) {
  if (mm$map$identity) return(theta)
  drop(mm$map$M %*% theta) + mm$map$f
}

# ------------------------------------------------------------------------------
# Data helpers
# ------------------------------------------------------------------------------

# The categorical columns as codes 1..C (binary 0/1 shifted), and their counts.
.loc_cat_X <- function(mm, X) {
  ci <- mm$cat_items
  if (!length(ci)) return(NULL)
  Xc <- X[, ci, drop = FALSE]
  bin <- mm$loc_type[ci] == "binary"
  if (any(bin)) Xc[, bin] <- Xc[, bin] + 1
  Xc
}
.loc_cats <- function(mm) {
  ci <- mm$cat_items
  ifelse(mm$loc_type[ci] == "binary", 2L, mm$loc_levels[ci])
}
# The expansion is a function of the data alone and EM asks for it in every
# E-step and M-step, so the last one is kept (as one_hot() keeps its own).
.loc_memo <- new.env(parent = emptyenv())
.loc_onehot <- function(mm, X) {
  if (!length(mm$cat_items)) return(NULL)
  key <- list(mm$cat_items, mm$loc_type)
  if (identical(.loc_memo$key, key) && identical(.loc_memo$X, X))
    return(.loc_memo$OH)
  OH <- one_hot_ragged(.loc_cat_X(mm, X), .loc_cats(mm))
  .loc_memo$key <- key; .loc_memo$X <- X; .loc_memo$OH <- OH
  OH
}

# Class-by-category log probabilities of categorical item j (K x C), or the
# class means of a continuous item (length K).
.loc_eta <- function(mm, j, g = drop(mm$parameters$class_scores)) {
  it <- mm$items[[j]]
  bj <- mm$parameters$beta[mm$idx[[j]]]
  a  <- drop(it$A %*% bj); b <- drop(it$B %*% bj)
  if (mm$loc_type[j] == "continuous") return(a + b * g)
  outer(g, b) + rep(a, each = length(g))
}
.loc_logp <- function(eta) {
  m <- eta[, 1L]
  for (c in seq_len(ncol(eta))[-1L]) m <- pmax(m, eta[, c])
  eta - (m + log(rowSums(exp(eta - m))))
}

# All categorical items' class log probabilities side by side (K x sum C), in
# the one-hot column order.
.loc_logp_all <- function(mm) {
  ci <- mm$cat_items
  if (!length(ci)) return(NULL)
  do.call(cbind, lapply(ci, function(j) .loc_logp(.loc_eta(mm, j))))
}

# The class probabilities of the categorical items in the layout every other
# categorical family keeps: K x J P(y = 1) for an all-binary model, so readers
# of `pis` keep working; NULL otherwise.
.loc_set_pis <- function(mm) {
  if (length(mm$cat_items) && all(mm$loc_type == "binary")) {
    mm$parameters$pis <- vapply(mm$cat_items, function(j)
      exp(.loc_logp(.loc_eta(mm, j))[, 2L]), numeric(mm$n_components))
    if (!is.matrix(mm$parameters$pis))
      mm$parameters$pis <- matrix(mm$parameters$pis, nrow = mm$n_components)
  }
  mm
}

# ------------------------------------------------------------------------------
# S3 methods
# ------------------------------------------------------------------------------

#' @exportS3Method
init_params.located <- function(model_state, X, resp, random_state = NULL, ...) {
  if (!is.null(random_state)) set.seed(random_state)
  mm   <- model_state
  beta <- numeric(mm$n_beta)
  # Each start also draws where the bulk of the cases sits on the dimension
  # (`shift`) and how spread the classes are (`spread`): a maximum where
  # the cases crowd towards one end, leaving an end class nearly empty, is
  # out of reach of starts that all centre the cases between the classes.
  shift  <- stats::runif(1, -0.6, 0.6)
  spread <- stats::runif(1, 0.5, 3)
  for (j in seq_along(mm$items)) {
    x  <- X[, j]; x <- x[!is.na(x)]
    ty <- mm$loc_type[j]; ix <- mm$idx[[j]]
    if (ty == "continuous") {
      s <- if (length(x) > 1L) stats::sd(x) else 1
      if (!is.finite(s) || s <= 0) s <- 1
      b <- s * spread * stats::runif(1, 0.5, 1) / 2
      beta[ix] <- c(mean(x) - b * shift + stats::rnorm(1, 0, 0.2 * s), b)
      next
    }
    C  <- if (ty == "binary") 2L else mm$loc_levels[j]
    xc <- if (ty == "binary") x + 1 else x
    pr <- (tabulate(xc, C) + 0.5) / (length(xc) + 0.5 * C)
    q  <- C - 1L
    if (ty == "nominal") {
      beta[ix] <- c(log(pr[-1L] / pr[1L]) + stats::rnorm(q, 0, 0.3),
                    spread * stats::rnorm(q, 0, 0.75))
    } else {
      b <- spread * stats::runif(1, 0.6, 1.4)
      beta[ix] <- c(log(pr[-1L] / pr[-C]) - b * shift + stats::rnorm(q, 0, 0.3), b)
    }
  }
  mm$parameters$beta <- beta
  if (!mm$map$identity) mm$parameters$beta <- .loc_beta(mm, .loc_theta(mm, beta))
  if (length(mm$free_scores))
    mm$parameters$class_scores[mm$free_scores, 1L] <-
      sort(stats::runif(length(mm$free_scores), -0.9, 0.9))
  v <- rep(NA_real_, length(mm$items))
  for (j in mm$cont_items) v[j] <- max(stats::var(X[, j], na.rm = TRUE) / 2, 1e-4)
  mm$parameters$variances <- v
  .loc_set_pis(mm)
}

#' @exportS3Method
log_likelihood.located <- function(model_state, X, ...) {
  mm  <- model_state
  K   <- mm$n_components
  out <- matrix(0, nrow(X), K)
  if (length(mm$cat_items))
    out <- out + .loc_onehot(mm, X) %*% t(.loc_logp_all(mm))
  for (j in mm$cont_items) {
    y  <- X[, j]; ok <- !is.na(y)
    mu <- .loc_eta(mm, j)
    v  <- mm$parameters$variances[j]
    out[ok, ] <- out[ok, ] - 0.5 * log(2 * pi * v) -
      outer(y[ok], mu, "-")^2 / (2 * v)
  }
  out
}

#' @exportS3Method
n_parameters.located <- function(model_state, ...)
  ncol(model_state$map$M) + length(model_state$cont_items) +
    length(model_state$free_scores)

# The prior's centres: each categorical item's observed category shares and
# each continuous item's observed variance (weighted when weights are given).
.loc_prior_centre <- function(mm, X, w = NULL) {
  w  <- w %||% rep(1, nrow(X))
  cats <- .loc_cats(mm)
  m <- lapply(seq_along(mm$cat_items), function(i) {
    j <- mm$cat_items[i]
    x <- X[, j]; ok <- !is.na(x)
    xc <- if (mm$loc_type[j] == "binary") x[ok] + 1 else x[ok]
    t  <- vapply(seq_len(cats[i]), function(c) sum(w[ok] * (xc == c)), 0)
    if (sum(t) > 0) t / sum(t) else rep(1 / cats[i], cats[i])
  })
  s2 <- rep(NA_real_, length(mm$items))
  for (j in mm$cont_items) s2[j] <- .marginal_var(X[, j, drop = FALSE], w)
  list(m = m, s2 = s2)
}

#' @exportS3Method
m_step.located <- function(model_state, X, resp, weights = NULL, alpha = NULL,
                           prior_scale = 1, ...) {
  mm <- model_state
  K  <- mm$n_components
  R  <- if (is.null(weights)) resp else resp * weights
  a_cat <- prior_scale * (alpha %||% .bayes_alpha(mm, "categorical"))
  a_var <- prior_scale * .bayes_alpha(mm, "variances")
  cen   <- if (a_cat > 0 || (a_var > 0 && length(mm$cont_items)))
    .loc_prior_centre_memo(mm, X, weights)
  # Binary items with free coefficients: every item's two-coordinate Newton
  # step at once, on K x J tables.
  if (.loc_all_binary_free(mm)) {
    mm <- .loc_newton_binary(mm, X, R, a_cat / K, cen)
    if (length(mm$free_scores))
      mm <- .loc_score_step(mm, .loc_suff(mm, X, R, a_cat / K, cen))
    return(.loc_set_pis(mm))
  }
  stats <- .loc_suff(mm, X, R, a_cat / K, cen)
  mm <- .loc_newton(mm, stats)
  if (length(mm$free_scores)) mm <- .loc_score_step(mm, stats)
  # Residual variances in closed form, with the variance prior's pseudo-data.
  for (j in mm$cont_items) {
    s  <- stats$cont[[as.character(j)]]
    mu <- .loc_eta(mm, j)
    ssr <- sum(s$S2 - 2 * mu * s$S1 + s$W * mu^2)
    num <- ssr + (if (a_var > 0) a_var * cen$s2[j] else 0)
    den <- sum(s$W) + (if (a_var > 0) a_var else 0)
    mm$parameters$variances[j] <- max(num / den, 1e-8)
  }
  .loc_set_pis(mm)
}

# Sufficient statistics: per categorical item a K x C table (expected counts
# plus the prior's pseudo-counts at the item's observed shares); per
# continuous item the class sums W, S1, S2 over its observed cases.
.loc_suff <- function(mm, X, R, a_k, cen) {
  out <- list(cat = list(), cont = list())
  if (length(mm$cat_items)) {
    N <- crossprod(R, .loc_onehot(mm, X))           # K x sum C
    cats <- .loc_cats(mm)
    off  <- cumsum(c(0L, cats))
    for (i in seq_along(mm$cat_items)) {
      Ni <- N[, off[i] + seq_len(cats[i]), drop = FALSE]
      if (a_k > 0) Ni <- Ni + rep(a_k * cen$m[[i]], each = nrow(Ni))
      out$cat[[as.character(mm$cat_items[i])]] <- Ni
    }
  }
  for (j in mm$cont_items) {
    y <- X[, j]; ok <- !is.na(y)
    Rj <- R[ok, , drop = FALSE]
    out$cont[[as.character(j)]] <- list(W = colSums(Rj), S1 = colSums(Rj * y[ok]),
                                        S2 = colSums(Rj * y[ok]^2))
  }
  out
}

# The expected complete-data objective in beta (variances held), its gradient
# and Hessian, item by item.
.loc_objective <- function(mm, stats, beta, deriv = TRUE) {
  mm$parameters$beta <- beta
  g   <- drop(mm$parameters$class_scores)
  K   <- length(g)
  val <- 0
  grad <- numeric(length(beta))
  H    <- matrix(0, length(beta), length(beta))
  for (j in mm$cat_items) {
    N  <- stats$cat[[as.character(j)]]
    lp <- .loc_logp(.loc_eta(mm, j, g))
    val <- val + sum(N * lp)
    if (!deriv) next
    it <- mm$items[[j]]; ix <- mm$idx[[j]]
    P  <- exp(lp); Nk <- rowSums(N)
    # Class k's design is A + g_k B, so the sums over classes reduce to three
    # weighted C x C information matrices (weights N_k, N_k g_k, N_k g_k^2).
    Rr <- N - Nk * P
    grad[ix] <- grad[ix] + drop(crossprod(it$A, colSums(Rr)) +
                                  crossprod(it$B, colSums(g * Rr)))
    Wm <- function(w) diag(colSums(w * P), ncol(P)) - crossprod(P, w * P)
    S0 <- Wm(Nk); S1 <- Wm(Nk * g); S2 <- Wm(Nk * g^2)
    AS1B <- crossprod(it$A, S1 %*% it$B)
    H[ix, ix] <- H[ix, ix] - (crossprod(it$A, S0 %*% it$A) + AS1B + t(AS1B) +
                                crossprod(it$B, S2 %*% it$B))
  }
  for (j in mm$cont_items) {
    s  <- stats$cont[[as.character(j)]]
    v  <- mm$parameters$variances[j]
    mu <- .loc_eta(mm, j, g)
    val <- val - 0.5 * sum(s$S2 - 2 * mu * s$S1 + s$W * mu^2) / v
    if (!deriv) next
    ix <- mm$idx[[j]]
    Xg <- cbind(1, g)
    grad[ix] <- grad[ix] + drop(crossprod(Xg, s$S1 - s$W * mu)) / v
    H[ix, ix] <- H[ix, ix] - crossprod(Xg, Xg * s$W) / v
  }
  list(value = val, grad = grad, H = H)
}

# A few Newton steps per M-step: each one climbs the expected complete-data
# objective, which is all EM's ascent needs (a generalised EM step), and the
# finish takes the search's leaders the rest of the way.
.loc_newton <- function(mm, stats, max_iter = 2L, tol = 1e-10) {
  M  <- mm$map$M
  cat_coord <- mm$map$coord_item %in% mm$cat_items
  th <- .loc_theta(mm, mm$parameters$beta)
  bound <- function(t) {
    b <- .loc_beta(mm, t)
    if (!any(cat_coord)) return(t)
    lim <- abs(drop(crossprod(M, cat_coord * 1))) > 0
    t[lim] <- pmax(pmin(t[lim], .loc_bound), -.loc_bound)
    t
  }
  th <- bound(th)
  cur <- .loc_objective(mm, stats, .loc_beta(mm, th))
  for (it in seq_len(max_iter)) {
    g <- drop(crossprod(M, cur$grad))
    H <- crossprod(M, cur$H %*% M)
    step <- tryCatch(solve(-H, g), error = function(e)
      solve(-H + diag(1e-8 * max(1, max(abs(diag(H)))), ncol(H)), g))
    t <- 1
    repeat {
      th_new <- bound(th + t * step)
      nxt <- .loc_objective(mm, stats, .loc_beta(mm, th_new), deriv = FALSE)
      if (nxt$value >= cur$value - 1e-12 || t < 1e-6) break
      t <- t / 2
    }
    if (nxt$value < cur$value - 1e-12) break
    moved <- max(abs(th_new - th))
    th <- th_new
    cur <- .loc_objective(mm, stats, .loc_beta(mm, th))
    if (moved < tol) break
  }
  mm$parameters$beta <- .loc_beta(mm, th)
  mm
}

# ------------------------------------------------------------------------------
# The prior, as the M-step maximises it
# ------------------------------------------------------------------------------

# Categorical: (alpha / K) pseudo-cases per class at the item's observed shares
# (sum_k sum_c (alpha/K) m_c log p_kc), the prior of every other categorical
# family. Continuous: the variance prior of gaussian_diag summed over the
# classes of a shared variance, -(alpha/2)(log v + s2 / v).
.loc_log_prior <- function(mm, cen) {
  K   <- mm$n_components
  a   <- .bayes_alpha(mm, "categorical")
  val <- 0
  if (a > 0 && length(mm$cat_items)) {
    for (i in seq_along(mm$cat_items)) {
      lp <- .loc_logp(.loc_eta(mm, mm$cat_items[i]))
      val <- val + (a / K) * sum(rep(cen$m[[i]], each = K) * lp)
    }
  }
  av <- .bayes_alpha(mm, "variances")
  if (av > 0) for (j in mm$cont_items) {
    v <- mm$parameters$variances[j]
    val <- val - 0.5 * av * (log(v) + cen$s2[j] / v)
  }
  val
}

# ------------------------------------------------------------------------------
# Simulation (parametric bootstrap, simulate())
# ------------------------------------------------------------------------------

.loc_draw <- function(mm, cl) {
  n <- length(cl)
  X <- matrix(NA_real_, n, length(mm$items), dimnames = list(NULL, mm$item_names))
  for (j in seq_along(mm$items)) {
    if (mm$loc_type[j] == "continuous") {
      X[, j] <- stats::rnorm(n, .loc_eta(mm, j)[cl], sqrt(mm$parameters$variances[j]))
    } else {
      P <- exp(.loc_logp(.loc_eta(mm, j)))
      u <- stats::runif(n)
      cp <- t(apply(P, 1L, cumsum))
      X[, j] <- 1L + rowSums(u > cp[cl, , drop = FALSE])
      if (mm$loc_type[j] == "binary") X[, j] <- X[, j] - 1L
    }
  }
  X
}

# ------------------------------------------------------------------------------
# Setup from fit_mixture()'s arguments
# ------------------------------------------------------------------------------

.loc_type_of <- c(binary = "binary", bernoulli = "binary",
                  categorical = "nominal", multinoulli = "nominal",
                  nominal = "nominal", ordinal = "ordinal",
                  continuous = "continuous", gaussian = "continuous")

.loc_setup <- function(measurement, X, mm, K, class_scores, constraints,
                       unsupported) {
  bad <- names(unsupported)[vapply(unsupported, isTRUE, logical(1))]
  if (length(bad))
    stop("`located = TRUE` is not available yet together with ",
         paste(bad, collapse = ", "), ".", call. = FALSE)
  X <- as.matrix(X)
  types <- if (is.list(measurement)) {
    nm <- names(measurement)
    unlist(lapply(seq_along(measurement), function(b) {
      n_b <- mm$descriptor[[b]]$n_columns
      rep(unname(.loc_type_of[nm[b]]), n_b)
    }))
  } else rep(unname(.loc_type_of[measurement]), ncol(X))
  if (anyNA(types))
    stop("A located model takes binary, ordinal, categorical (nominal) and ",
         "continuous indicators.", call. = FALSE)
  levels <- vapply(seq_len(ncol(X)), function(j) {
    if (types[j] == "continuous") return(NA_integer_)
    if (types[j] == "binary") return(2L)
    x <- X[, j]; x <- x[!is.na(x)]
    as.integer(max(2, x))
  }, 1L)
  estimate <- identical(class_scores, "estimated")
  if (estimate && K < 3L)
    stop("With two classes the scores are the two ends of the dimension and ",
         "there is nothing to estimate; leave `class_scores` at its default.",
         call. = FALSE)
  if (estimate) class_scores <- NULL
  scores <- if (is.null(class_scores)) .loc_default_scores(K) else {
    if (!is.numeric(class_scores) || length(class_scores) != K || anyNA(class_scores))
      stop(sprintf("`class_scores` must be %d numbers, one per class.", K),
           call. = FALSE)
    if (K > 1L && anyDuplicated(class_scores))
      stop("`class_scores` must differ between classes: two classes at one ",
           "point are the same class.", call. = FALSE)
    as.numeric(class_scores)
  }
  list(types = types,
       args = list(loc_type = types, loc_levels = levels, loc_scores = scores,
                   item_names = colnames(X) %||% paste0("Item", seq_len(ncol(X))),
                   loc_constraints = constraints, loc_estimate = estimate))
}

.loc_refit_args <- function(mm) {
  if (!.is_located(mm)) return(list())
  list(located = TRUE,
       class_scores = if (isTRUE(mm$loc_estimate)) "estimated"
                      else drop(mm$parameters$class_scores),
       constraints = mm$map$table)
}

# ------------------------------------------------------------------------------
# Reporting
# ------------------------------------------------------------------------------

# The item coefficients as a data frame: item, type, parameter, category,
# estimate (and whether fixed or tied).
.loc_coef_table <- function(mm) {
  rows <- lapply(seq_along(mm$items), function(j) {
    it <- mm$items[[j]]
    data.frame(item = mm$item_names[j], type = mm$loc_type[j],
               parameter = it$labels, category = it$cat,
               estimate = mm$parameters$beta[mm$idx[[j]]],
               stringsAsFactors = FALSE)
  })
  out <- do.call(rbind, rows)
  out$fixed <- !is.na(mm$map$fixed)
  out$label <- ifelse(is.na(mm$map$label), "", sub("\r.*$", "", mm$map$label))
  rownames(out) <- NULL
  out
}

# ------------------------------------------------------------------------------
# Packing, for the Newton-type finish and the standard errors (R/qn_pack.R)
# ------------------------------------------------------------------------------

# The free coordinates theta, then each continuous item's log standard
# deviation. The class scores are fixed, so they are no coordinate.
.qn_pack_located <- function(mm) {
  th <- .loc_theta(mm, mm$parameters$beta)
  v  <- mm$parameters$variances[mm$cont_items]
  .qn_join(list(.qn_part(th, "free"),
                .qn_part(0.5 * log(pmax(v, 1e-300)), "scale"),
                .qn_part(mm$parameters$class_scores[mm$free_scores, 1L], "free")))
}

.qn_unpack_located <- function(mm, par) {
  q <- ncol(mm$map$M)
  mm$parameters$beta <- .loc_beta(mm, par[seq_len(q)])
  if (length(mm$cont_items))
    mm$parameters$variances[mm$cont_items] <- exp(2 * par[q + seq_along(mm$cont_items)])
  if (length(mm$free_scores))
    mm$parameters$class_scores[mm$free_scores, 1L] <-
      par[q + length(mm$cont_items) + seq_along(mm$free_scores)]
  .loc_set_pis(mm)
}

# ------------------------------------------------------------------------------
# Case scores and the prior's gradient (the finish's curvature, the SEs)
# ------------------------------------------------------------------------------

# Each case's score of the observed-data log-likelihood, given its posterior
# class probabilities R (n x K), in .qn_pack_located()'s order: the free
# coordinates theta, then each continuous item's log standard deviation.
.loc_scores <- function(mm, X, R) {
  g  <- drop(mm$parameters$class_scores)
  n  <- nrow(X)
  Sb <- matrix(0, n, mm$n_beta)
  Rg <- drop(R %*% g)
  if (length(mm$cat_items)) {
    OH   <- .loc_onehot(mm, X)
    cats <- .loc_cats(mm)
    off  <- cumsum(c(0L, cats))
    for (i in seq_along(mm$cat_items)) {
      j  <- mm$cat_items[i]; it <- mm$items[[j]]; ix <- mm$idx[[j]]
      O  <- OH[, off[i] + seq_len(cats[i]), drop = FALSE]
      obs <- rowSums(O)
      P  <- exp(.loc_logp(.loc_eta(mm, j)))
      E  <- P %*% it$A + (P %*% it$B) * g          # K x p
      Sb[, ix] <- O %*% it$A + Rg * (O %*% it$B) - obs * (R %*% E)
    }
  }
  sv <- matrix(0, n, length(mm$cont_items))
  for (m in seq_along(mm$cont_items)) {
    j  <- mm$cont_items[m]; ix <- mm$idx[[j]]
    y  <- X[, j]; ok <- !is.na(y)
    mu <- .loc_eta(mm, j); v <- mm$parameters$variances[j]
    D  <- outer(y[ok], mu, "-")
    Rk <- R[ok, , drop = FALSE]
    Sb[ok, ix[1L]] <- rowSums(Rk * D) / v
    Sb[ok, ix[2L]] <- drop((Rk * D) %*% g) / v
    sv[ok, m] <- rowSums(Rk * D^2) / v - 1
  }
  S <- if (mm$map$identity) Sb else Sb %*% mm$map$M
  sg <- .loc_score_scores(mm, X, R)
  cbind(S, sv, sg)
}

# The prior's gradient and diagonal curvature in the same order, from the
# centres .loc_prior_centre() returns.
.loc_prior_gh <- function(mm, mg, scale = 1) {
  K  <- mm$n_components
  g  <- drop(mm$parameters$class_scores)
  gb <- numeric(mm$n_beta); hb <- numeric(mm$n_beta)
  a  <- scale * .bayes_alpha(mm, "categorical") / K
  if (a > 0) for (i in seq_along(mm$cat_items)) {
    j  <- mm$cat_items[i]; it <- mm$items[[j]]; ix <- mm$idx[[j]]
    P  <- exp(.loc_logp(.loc_eta(mm, j)))
    m  <- mg$m[[i]]
    for (k in seq_len(K)) {
      Xk <- it$A + g[k] * it$B
      gb[ix] <- gb[ix] + a * drop(crossprod(Xk, m - P[k, ]))
      xb <- drop(crossprod(Xk, P[k, ]))
      hb[ix] <- hb[ix] - a * (colSums(Xk^2 * P[k, ]) - xb^2)
    }
  }
  M  <- mm$map$M
  gt <- drop(crossprod(M, gb))
  ht <- drop(crossprod(M^2, hb))
  av <- scale * .bayes_alpha(mm, "variances")
  gv <- hv <- numeric(length(mm$cont_items))
  if (av > 0) for (m in seq_along(mm$cont_items)) {
    j <- mm$cont_items[m]; v <- mm$parameters$variances[j]
    gv[m] <- -av * (1 - mg$s2[j] / v)
    hv[m] <- -2 * av * mg$s2[j] / v
  }
  pg <- .loc_score_prior_gh(mm, mg, scale)
  gt <- c(gt, gv, pg$g); ht <- c(ht, hv, pg$h)
  gv <- hv <- numeric(0)
  np <- length(gt)
  list(g = c(gt, gv), h = c(ht, hv), item = rep(NA_integer_, np),
       part = rep("p", np))
}

# The rows measurement_estimates() reports: each item's intercepts and slopes
# (one value for every class, so `class` is NA), a continuous item's residual
# variance, then what they imply class by class: a binary item's P(1), a
# polytomous item's category probabilities, a continuous item's mean.
.loc_measurement_rows <- function(mm, K, block) {
  ct <- .loc_coef_table(mm)
  out <- list(data.frame(block = block, parameter = ct$parameter, item = ct$item,
                         category = as.integer(ct$category), class = NA_integer_,
                         estimate = ct$estimate, stringsAsFactors = FALSE))
  for (j in mm$cont_items)
    out[[length(out) + 1L]] <- data.frame(
      block = block, parameter = "variance", item = mm$item_names[j],
      category = NA_integer_, class = NA_integer_,
      estimate = mm$parameters$variances[j], stringsAsFactors = FALSE)
  for (j in seq_along(mm$items)) {
    nm <- mm$item_names[j]
    out[[length(out) + 1L]] <- if (mm$loc_type[j] == "continuous") {
      data.frame(block = block, parameter = "mean", item = nm, category = NA_integer_,
                 class = seq_len(K), estimate = .loc_eta(mm, j),
                 stringsAsFactors = FALSE)
    } else {
      P <- exp(.loc_logp(.loc_eta(mm, j)))
      if (mm$loc_type[j] == "binary")
        data.frame(block = block, parameter = "probability", item = nm,
                   category = NA_integer_, class = seq_len(K), estimate = P[, 2L],
                   stringsAsFactors = FALSE)
      else
        data.frame(block = block, parameter = "probability", item = nm,
                   category = rep(seq_len(ncol(P)), each = K),
                   class = rep(seq_len(K), ncol(P)), estimate = as.vector(P),
                   stringsAsFactors = FALSE)
    }
  }
  do.call(rbind, out)
}

# measurement_summary() for a located fit: the class scores, each item's
# intercepts and slopes, then the class profiles they imply.
.loc_measurement_summary <- function(object) {
  mm <- object$mm
  K  <- object$n_components
  g  <- drop(mm$parameters$class_scores)
  rule <- strrep("=", 57)
  cat(rule, "\n", "        MEASUREMENT MODEL: LOCATED CLASSES\n", rule, "\n", sep = "")
  cat(sprintf("Class scores (%s): %s\n",
              if (isTRUE(mm$loc_estimate)) "ends fixed, middle estimated" else "fixed",
              paste(sprintf("%d = %s", seq_len(K), format(round(g, 3))), collapse = ", ")))
  ct <- .loc_coef_table(mm)
  lab <- ifelse(is.na(ct$category), ct$item, sprintf("%s [%d]", ct$item, ct$category))
  note <- ifelse(ct$fixed, " (fixed)", ifelse(nzchar(ct$label),
                 sprintf(" (= %s)", ct$label), ""))
  cat("\nIntercepts and slopes on the class score\n")
  w <- max(nchar(lab), 9L)
  for (i in seq_len(nrow(ct)))
    cat(sprintf("  %-*s  %-9s %9.3f%s\n", w, lab[i], ct$parameter[i], ct$estimate[i], note[i]))
  if (length(mm$cont_items)) {
    cat("\nResidual variances\n")
    for (j in mm$cont_items)
      cat(sprintf("  %-*s  %9.3f\n", w, mm$item_names[j], mm$parameters$variances[j]))
  }
  rows <- .loc_measurement_rows(mm, K, NA_character_)
  prof <- rows[!is.na(rows$class) & rows$parameter %in% c("probability", "mean"), ]
  plab <- ifelse(prof$parameter == "mean", paste0(prof$item, " (mean)"),
                 ifelse(is.na(prof$category), prof$item,
                        sprintf("%s (Cat %d)", prof$item, prof$category)))
  cat("\nWhat they imply in each class\n")
  ul <- unique(plab)
  w2 <- max(nchar(ul), 9L)
  cat(sprintf("  %-*s", w2, "Indicator"), sprintf(" | Class %d", seq_len(K)), "\n", sep = "")
  for (u in ul) {
    v <- prof$estimate[plab == u][order(prof$class[plab == u])]
    cat(sprintf("  %-*s", w2, u), sprintf(" | %7.3f", v), "\n", sep = "")
  }
  cat(rule, "\n", sep = "")
  rows$overall <- NA_real_
  invisible(rows)
}

# ------------------------------------------------------------------------------
# Types or a continuum? The comparison
# ------------------------------------------------------------------------------

#' Types or a continuum? Unrestricted against located classes
#'
#' Are the classes of a latent class model different kinds of people, or
#' points along one dimension? `types_or_continuum()` refits the model with the
#' same number of classes as a located model (`fit_mixture(located = TRUE)`):
#' the classes at fixed scores on one dimension, each indicator with one
#' intercept and one slope on that score. The located model is the
#' unrestricted one under linear restrictions, so the two are compared by a
#' likelihood-ratio test and by BIC (McCutcheon 2002; Lindsay, Clogg & Grego
#' 1991).
#'
#' A significant test (and a lower BIC for the unrestricted model) says the
#' class profiles differ in ways one dimension cannot carry: the classes are
#' types. A test that does not reject (and a lower BIC for the located model)
#' says one dimension is enough: the classes are points on a continuum, from
#' low to high, and a single score summarises them. With two classes and one
#' slope per item the two models are the same model, and there is nothing to
#' test.
#'
#' @param fit An unrestricted model from [fit_mixture()], measurement only.
#' @param located Optional: the located fit to compare with. By default it is
#'   fitted here from `fit`'s own call with `located = TRUE`.
#' @param class_scores Passed to the located refit (see [fit_mixture()]).
#' @param ... Further arguments for the located refit (e.g. `constraints`,
#'   `n_init`).
#' @return An object of class `types_or_continuum`: a list with the two fits,
#'   the comparison table (`table`), the test (`lr`, `df`, `p_value`) and a
#'   one-line `verdict`.
#' @seealso `vignette("types_or_continuum")` for three worked examples and
#'   how to read the printout.
#' @references
#' McCutcheon, A. L. (2002). Basic concepts and procedures in single- and
#' multiple-group latent class analysis. In J. A. Hagenaars & A. L. McCutcheon
#' (Eds.), *Applied Latent Class Analysis* (pp. 56-88). Cambridge University
#' Press.
#'
#' Lindsay, B., Clogg, C. C., & Grego, J. (1991). Semiparametric estimation in
#' the Rasch model and related exponential response models, including a simple
#' latent class model for item analysis. *Journal of the American Statistical
#' Association*, 86, 96-107.
#' @examples
#' \donttest{
#' set.seed(1)
#' g <- sample(c(-1, 0, 1), 400, TRUE)
#' X <- sapply(c(-1, -0.5, 0, 0.5, 1), function(a) rbinom(400, 1, plogis(a + 2 * g)))
#' fit <- fit_mixture(X, n_classes = 3, measurement = "binary", n_init = 5)
#' types_or_continuum(fit)
#' }
#' @export
types_or_continuum <- function(fit, located = NULL, class_scores = NULL, ...) {
  if (!inherits(fit, "mixture_model"))
    stop("`fit` must be a model fitted by fit_mixture().", call. = FALSE)
  if (.is_located(fit$mm))
    stop("`fit` is already located; pass the unrestricted model.", call. = FALSE)
  if (!is.null(fit$sm) || !is.null(fit$step1_metrics))
    stop("Compare the measurement models alone: refit `fit` without ",
         "predictors or an outcome.", call. = FALSE)
  if (is.null(located)) {
    cl <- fit$call
    if (is.null(cl))
      stop("`fit` carries no call to refit; fit the located model with ",
           "`fit_mixture(located = TRUE)` and pass it as `located`.", call. = FALSE)
    cl$located <- TRUE
    cl$class_scores <- class_scores
    # The number of classes is known; writing it in lets a fit made inside a
    # function (n_classes = k, k long gone) be refitted.
    for (nm in c("n_classes", "n_components"))
      if (!is.null(cl[[nm]])) cl[[nm]] <- fit$n_components
    extra <- list(...)
    for (nm in names(extra)) cl[[nm]] <- extra[[nm]]
    located <- tryCatch(eval(cl, parent.frame()), error = function(e)
      stop("Could not refit `fit` from its call (", conditionMessage(e),
           "), usually because it was fitted inside a function. Fit the ",
           "located model with `fit_mixture(located = TRUE)` and pass it as ",
           "`located`.", call. = FALSE))
  }
  if (!.is_located(located$mm))
    stop("`located` must be fitted with `located = TRUE`.", call. = FALSE)
  if (located$n_components != fit$n_components)
    stop("The two models must have the same number of classes.", call. = FALSE)
  if (NROW(located$data) != NROW(fit$data))
    stop("The two models were fitted to different numbers of cases.", call. = FALSE)
  K  <- fit$n_components
  mu <- fit$metrics; ml <- located$metrics
  df <- mu$n_params - ml$n_params
  lr <- 2 * (mu$ll - ml$ll)
  p  <- if (df > 0) stats::pchisq(max(lr, 0), df, lower.tail = FALSE) else NA_real_
  tab <- data.frame(model = c("unrestricted (types)", "located (continuum)"),
                    LL = c(mu$ll, ml$ll), npar = c(mu$n_params, ml$n_params),
                    BIC = c(mu$bic, ml$bic), stringsAsFactors = FALSE)
  bic_u <- mu$bic < ml$bic
  verdict <- if (df <= 0) {
    "With these classes and one slope per item the two models are the same model: there is nothing to test."
  } else if (p < 0.05 && bic_u) {
    "Types: the class profiles differ in ways one dimension cannot carry."
  } else if (p >= 0.05 && !bic_u) {
    "A continuum: one dimension carries the classes, from low to high."
  } else if (p < 0.05) {
    "Mixed evidence: the test prefers types, BIC prefers the continuum (BIC weighs parsimony more heavily)."
  } else {
    "Mixed evidence: the test finds no difference, BIC prefers types."
  }
  out <- list(unrestricted = fit, located = located, table = tab, lr = lr, df = df,
              p_value = p, verdict = verdict,
              scores = drop(located$mm$parameters$class_scores),
              sizes = located$weights)
  class(out) <- "types_or_continuum"
  out
}

#' @export
print.types_or_continuum <- function(x, ...) {
  rule <- strrep("=", 57)
  cat(rule, "\n", "  TYPES OR A CONTINUUM?  (", length(x$scores), " classes)\n", rule, "\n", sep = "")
  t <- x$table
  cat(sprintf("  %-21s %12s %5s %10s\n", "Model", "LL", "Npar", "BIC"))
  for (i in 1:2)
    cat(sprintf("  %-21s %12.3f %5d %10.2f\n", t$model[i], t$LL[i], t$npar[i], t$BIC[i]))
  if (x$df > 0)
    cat(sprintf("\n  Likelihood-ratio test: %.2f on %d df, p %s\n", x$lr, x$df,
                if (x$p_value < 0.001) "< .001" else sprintf("= %.3f", x$p_value)))
  cat(sprintf("  Located classes: %s\n", paste(sprintf("score %s holds %.0f%%",
              format(round(x$scores, 2)), 100 * x$sizes), collapse = "; ")))
  cat("\n  ", x$verdict, "\n", rule, "\n", sep = "")
  invisible(x)
}


# ------------------------------------------------------------------------------
# Estimated class scores (class_scores = "estimated")
# ------------------------------------------------------------------------------

# Item j's category "score contributions" e_c = (B beta_j)_c, so that
# d eta_kc / d g_k = e_c (a continuous item: d mean / d g_k = slope).
.loc_e <- function(mm, j) drop(mm$items[[j]]$B %*% mm$parameters$beta[mm$idx[[j]]])

# One class's part of the expected complete-data objective as a function of
# its score, with its first two derivatives.
.loc_score_obj <- function(mm, stats, k, gk) {
  g <- drop(mm$parameters$class_scores); g[k] <- gk
  f <- d1 <- d2 <- 0
  for (j in mm$cat_items) {
    N  <- stats$cat[[as.character(j)]][k, ]
    lp <- .loc_logp(.loc_eta(mm, j, g)[k, , drop = FALSE])[1L, ]
    p  <- exp(lp); e <- .loc_e(mm, j); Nk <- sum(N)
    f  <- f + sum(N * lp)
    d1 <- d1 + sum((N - Nk * p) * e)
    d2 <- d2 - Nk * (sum(p * e^2) - sum(p * e)^2)
  }
  for (j in mm$cont_items) {
    s  <- stats$cont[[as.character(j)]]
    v  <- mm$parameters$variances[j]
    mu <- .loc_eta(mm, j, g)[k]; b <- .loc_e(mm, j)
    f  <- f - 0.5 * (s$S2[k] - 2 * mu * s$S1[k] + s$W[k] * mu^2) / v
    d1 <- d1 + b * (s$S1[k] - s$W[k] * mu) / v
    d2 <- d2 - s$W[k] * b^2 / v
  }
  list(f = f, d1 = d1, d2 = d2)
}

# The scores are separable across classes: each free one takes Newton steps
# with step halving on its own term, held inside the two pinned ends.
.loc_score_step <- function(mm, stats, max_iter = 2L) {
  for (k in mm$free_scores) {
    gk <- mm$parameters$class_scores[k, 1L]
    cur <- .loc_score_obj(mm, stats, k, gk)
    for (it in seq_len(max_iter)) {
      step <- if (cur$d2 < -1e-12) -cur$d1 / cur$d2 else sign(cur$d1) * 0.1
      t <- 1
      repeat {
        gn  <- min(max(gk + t * step, -1), 1)
        nxt <- .loc_score_obj(mm, stats, k, gn)
        if (nxt$f >= cur$f - 1e-12 || t < 1e-6) break
        t <- t / 2
      }
      if (nxt$f < cur$f - 1e-12) break
      gk <- gn; cur <- nxt
    }
    mm$parameters$class_scores[k, 1L] <- gk
  }
  mm
}

# Case scores for the free class scores: r_ik times the derivative of class
# k's log density in g_k.
.loc_score_scores <- function(mm, X, R) {
  fs <- mm$free_scores
  if (!length(fs)) return(NULL)
  n  <- nrow(X)
  D  <- matrix(0, n, length(fs))
  if (length(mm$cat_items)) {
    OH   <- .loc_onehot(mm, X)
    cats <- .loc_cats(mm)
    off  <- cumsum(c(0L, cats))
    for (i in seq_along(mm$cat_items)) {
      j <- mm$cat_items[i]
      O <- OH[, off[i] + seq_len(cats[i]), drop = FALSE]
      e <- .loc_e(mm, j)
      P <- exp(.loc_logp(.loc_eta(mm, j)))
      ye <- drop(O %*% e); obs <- rowSums(O)
      Ee <- drop(P %*% e)
      for (m in seq_along(fs)) D[, m] <- D[, m] + ye - obs * Ee[fs[m]]
    }
  }
  for (j in mm$cont_items) {
    y <- X[, j]; ok <- !is.na(y)
    mu <- .loc_eta(mm, j); b <- .loc_e(mm, j); v <- mm$parameters$variances[j]
    for (m in seq_along(fs)) D[ok, m] <- D[ok, m] + b * (y[ok] - mu[fs[m]]) / v
  }
  D * R[, fs, drop = FALSE]
}

# The categorical prior's gradient and diagonal curvature in the free scores.
.loc_score_prior_gh <- function(mm, mg, scale = 1) {
  fs <- mm$free_scores
  if (!length(fs)) return(list(g = numeric(0), h = numeric(0)))
  K <- mm$n_components
  a <- scale * .bayes_alpha(mm, "categorical") / K
  g <- h <- numeric(length(fs))
  if (a > 0) for (i in seq_along(mm$cat_items)) {
    j <- mm$cat_items[i]
    e <- .loc_e(mm, j); P <- exp(.loc_logp(.loc_eta(mm, j))); m <- mg$m[[i]]
    for (q in seq_along(fs)) {
      p <- P[fs[q], ]
      g[q] <- g[q] + a * sum((m - p) * e)
      h[q] <- h[q] - a * (sum(p * e^2) - sum(p * e)^2)
    }
  }
  list(g = g, h = h)
}


# ------------------------------------------------------------------------------
# The all-binary fast path
# ------------------------------------------------------------------------------

.loc_all_binary_free <- function(mm)
  length(mm$cat_items) == length(mm$items) && all(mm$loc_type == "binary") &&
    mm$map$identity

# The prior's centre depends on the data and the weights only, and EM asks for
# it every M-step; the last one is kept.
.loc_prior_centre_memo <- function(mm, X, w) {
  key <- list(mm$loc_type, mm$loc_levels)
  if (identical(.loc_memo$ckey, key) && identical(.loc_memo$cX, X) &&
      identical(.loc_memo$cw, w)) return(.loc_memo$cen)
  cen <- .loc_prior_centre(mm, X, w)
  .loc_memo$ckey <- key; .loc_memo$cX <- X; .loc_memo$cw <- w; .loc_memo$cen <- cen
  cen
}

# logit P(y_j = 1 | k) = a_j + b_j g_k. Per item the objective
# sum_k N1_kj log p_kj + (N_kj - N1_kj) log(1 - p_kj) is concave in (a_j, b_j);
# its gradient and Hessian are sums over the classes, so all items take their
# Newton step together, with step halving item by item.
.loc_newton_binary <- function(mm, X, R, a_k, cen, max_iter = 2L) {
  J  <- length(mm$items)
  g  <- drop(mm$parameters$class_scores)
  O  <- !is.na(X)
  X0 <- X; X0[!O] <- 0
  N  <- crossprod(R, O * 1)                       # K x J observed
  N1 <- crossprod(R, X0)                          # K x J ones
  if (a_k > 0) {
    m1 <- vapply(cen$m, `[`, 0, 2L)
    N  <- N + a_k
    N1 <- N1 + rep(a_k * m1, each = nrow(N1))
  }
  B   <- matrix(mm$parameters$beta, 2L)           # row 1 a, row 2 b
  obj <- function(B) {
    eta <- outer(g, B[2L, ]) + rep(B[1L, ], each = length(g))
    colSums(N1 * plogis(eta, log.p = TRUE) + (N - N1) * plogis(-eta, log.p = TRUE))
  }
  f0 <- obj(B)
  for (it in seq_len(max_iter)) {
    eta <- outer(g, B[2L, ]) + rep(B[1L, ], each = length(g))
    p   <- plogis(eta)
    r   <- N1 - N * p
    w   <- N * p * (1 - p)
    ga  <- colSums(r); gb <- colSums(g * r)
    haa <- colSums(w); hab <- colSums(g * w); hbb <- colSums(g^2 * w)
    det <- haa * hbb - hab^2
    ok  <- det > 1e-12 * pmax(haa * hbb, 1e-300)
    da  <- ifelse(ok, (hbb * ga - hab * gb) / det, 0)
    db  <- ifelse(ok, (haa * gb - hab * ga) / det, 0)
    t   <- rep(1, J); Bn <- B
    repeat {
      Bn[1L, ] <- pmax(pmin(B[1L, ] + t * da, .loc_bound), -.loc_bound)
      Bn[2L, ] <- pmax(pmin(B[2L, ] + t * db, .loc_bound), -.loc_bound)
      fn  <- obj(Bn)
      bad <- fn < f0 - 1e-12 & t > 1e-6
      if (!any(bad)) break
      t[bad] <- t[bad] / 2
    }
    keep <- fn >= f0 - 1e-12
    B[, keep] <- Bn[, keep]; f0[keep] <- fn[keep]
    if (max(abs(c(da, db)[c(keep, keep)] * c(t, t)[c(keep, keep)]), 0) < 1e-10) break
  }
  mm$parameters$beta <- as.vector(B)
  mm
}
