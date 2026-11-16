# ==============================================================================
# The one-score class: the package's single definition of a degenerate fit
# ==============================================================================
#
# A mixture of normals whose classes carry variances of their own has an
# unbounded likelihood: let one class own a set of cases that share one exact
# value and drive that class's variance towards zero, and the density at those
# cases grows without limit (Kiefer & Wolfowitz, 1956; Day, 1969). Real data
# hand the likelihood such sets all the time -- a scale's floor or ceiling, a
# rounded mean score, a column of zeros -- and an EM start that walks into one
# outscores every meaningful solution.
#
# This file states that condition once, in data terms, for every family that
# can meet it: a class whose own variance governs a set of observations of which
# more than `.one_score_share` of the class's posterior mass sits on one exact
# value. "Its own" is literal. A variance held equal across the classes is
# never tested (the likelihood is bounded in that direction, and a class sitting
# on a pile of tied scores is a legitimate solution there); a variance shared
# across occasions, groups or blocks is tested on everything it governs, pooled,
# because one occasion on a single value cannot send a variance that the other
# occasions also inform to zero.
#
# The definition does not depend on the prior. Under the default variance prior
# the collapsing variance stops at a finite floor instead of at zero, but the
# class still sits on one value; with the prior off it runs to the floor. So
# one rule serves both, which a threshold on the variance itself cannot: the
# collapsed variance under the prior (about 1e-3 of the marginal) overlaps the
# genuine small classes of a priors-off fit.
#
# It is what every family's search sets aside (.em_state_degenerate(),
# fit_lta()'s ranking) and what the collapse warnings report
# (.check_gaussian_degeneracy(), .gmm_boundary()). The 90% cut sits in a wide
# empty gap: on simulated profile and growth data with floor and ceiling
# effects, and on two published latent profile data sets, every admissible
# start measured put at most 68% of a class on one value and every collapsed
# one at least 99.8%.

.one_score_share <- 0.9

# The same condition when a class owns a full covariance matrix (a latent
# profile model with free residual covariances, R/lpa_covariances.R). There a
# class can collapse without sitting on one value of any one item: J cases
# always lie on a tilted plane, and a class that closes in on them drives its
# covariance towards a singular one along the plane's normal (the unbounded
# likelihood of Day, 1969, in matrix form). Exact ties no longer mark it, since
# no rounding makes a tilted projection of the data take one value, so the
# rule reads the class's own spread in its thinnest direction instead: a class
# is collapsed when, along some direction, its variance is below
# `.one_score_ratio` of the data's (the smallest eigenvalue of its covariance,
# with each item scaled by its marginal variance) -- a spread under a tenth of
# the sample's. The cut sits in a wide empty gap: on simulated profile data
# (Types 2 to 4, named pairs, missing items, a 6% class at n = 250), every
# admissible start measured kept at least 0.03 of the sample's variance in
# every direction and every collapsing one at most 0.004. A covariance matrix
# the classes share is never tested, for the reason a shared variance is not.
.one_score_ratio <- 0.01

# The class-specific variance parameters of an emission, each as the class and
# the (column, block) pairs of the data it governs. `offset` and `block` place
# a sub-model inside a blocks or nested model. Families with no class-specific
# variance return an empty list.
.dispersion_groups <- function(mm, offset = 0L, block = 1L) {
  if (is.null(mm)) return(list())
  K <- mm$n_components
  group <- function(k, cols, blocks = rep(block, length(cols)))
    list(class = k, cols = as.integer(cols), blocks = as.integer(blocks))

  if (inherits(mm, "blocks")) {
    J  <- mm$n_items
    gs <- unlist(lapply(seq_len(mm$n_blocks), function(b)
      .dispersion_groups(mm$models[[b]], offset + (b - 1L) * J, b)),
      recursive = FALSE)
    # A padded status of an occasion with fewer statuses (fit_lta() with a
    # different number at each occasion) holds no case; its variance is not
    # an estimate and is never a collapse.
    ps <- mm$prior_statuses
    if (!is.null(ps))
      gs <- Filter(function(g) g$class <= ps[g$blocks[1L]], gs)
    if (!length(gs)) return(list())
    # An item whose variance the blocks share is one parameter per class: pool
    # its cells across the blocks.
    shared <- if ("covariances" %in% mm$invariant_params) seq_len(J)
              else mm$invariant_items
    sg <- mm$status_groups
    if (!length(shared) && !length(sg)) return(gs)
    item <- vapply(gs, function(g) (g$cols[1] - offset - 1L) %% J + 1L, 1L)
    cls  <- vapply(gs, `[[`, 1L, "class")
    key  <- ifelse(item %in% shared, paste(cls, item), paste0("u", seq_along(gs)))
    # A status tied over some occasions (variances included) pools its cells
    # over those occasions only.
    for (i in seq_along(gs)) for (g in sg[[item[i]]]) {
      if (isTRUE(g$means_only) || length(g$grp) < 2L) next
      if (cls[i] %in% g$ks && gs[[i]]$blocks[1] %in% g$grp)
        key[i] <- paste("s", cls[i], item[i], paste(g$grp, collapse = ","))
    }
    return(lapply(split(gs, factor(key, unique(key))), function(s)
      group(s[[1]]$class, unlist(lapply(s, `[[`, "cols")),
            unlist(lapply(s, `[[`, "blocks")))))
  }

  if (inherits(mm, "nested")) {
    off <- offset
    out <- list()
    for (nm in names(mm$models)) {
      out <- c(out, .dispersion_groups(mm$models[[nm]], off, block))
      off <- off + as.integer(mm$columns_per_model[[nm]])
    }
    return(out)
  }

  if (class(mm)[1] %in% c("gaussian_diag", "gaussian_diag_nan")) {
    if (isTRUE(mm$variances_equal)) return(list())
    J <- ncol(mm$parameters$means %||% matrix(0, 0, 0))
    return(unlist(lapply(seq_len(K), function(k) lapply(seq_len(J), function(j)
      group(k, offset + j))), recursive = FALSE))
  }

  if (inherits(mm, "structured_normal")) {
    psi_k   <- !isTRUE(mm$psi_equal) && length(mm$r_cols) > 0L
    theta_k <- !isTRUE(mm$theta_equal)
    if (!psi_k && !theta_k) return(list())
    Tn <- nrow(mm$design)
    # Only a class-specific residual variance constant over occasions makes the
    # class's dispersion one parameter for all of them.
    pooled <- !psi_k && isTRUE(mm$theta_shared_occasions)
    return(unlist(lapply(seq_len(K), function(k)
      if (pooled) list(group(k, offset + seq_len(Tn)))
      else lapply(seq_len(Tn), function(t) group(k, offset + t))),
      recursive = FALSE))
  }

  list()
}

# The largest total case weight on any one value of columns `cols` of X,
# pooled over the columns as .one_score_cells() pools them. A function of the
# data and the weights alone, kept between checks: one table per (X, w)
# (.one_hot_memo(), R/categorical.R), holding one entry per column set, since
# every class and column of a model is its own group.
.one_score_wmax <- function(X, cols, w) {
  tab <- .one_hot_memo("one_score_wmax", X, NULL, w,
                       function() new.env(parent = emptyenv()))
  key <- paste(cols, collapse = ",")
  if (is.null(tab[[key]])) {
    cs <- cols[cols <= ncol(X)]
    vals <- numeric(0); wt <- numeric(0)
    for (j in cs) {
      ok <- !is.na(X[, j])
      vals <- c(vals, X[ok, j]); wt <- c(wt, w[ok])
    }
    tab[[key]] <- if (length(vals)) max(rowsum(wt, match(vals, unique(vals)))) else 0
  }
  tab[[key]]
}

# The groups of `mm` whose class sits on one value of the data, as a data frame
# with the class, the column holding that value, the value and the share; NULL
# when there are none. `post` is the n x K posterior matrix, or a list of them
# indexed by block (a transition model's status posteriors, one per occasion).
.one_score_cells <- function(mm, X, post, weights = NULL,
                             share = .one_score_share) {
  gs <- .dispersion_groups(mm)
  dirs <- if (!is.null(X)) .one_score_directions(mm, X, weights)
  if ((!length(gs) && is.null(dirs)) || is.null(post) || is.null(X))
    return(dirs)
  n <- nrow(X)
  w <- if (is.null(weights) || length(weights) != n) rep(1, n) else weights
  post_of <- function(b) if (is.list(post)) post[[b]] else post

  rows <- lapply(gs, function(g) {
    # A class's mass on one value is at most the weight of the cases holding
    # it, since a posterior is at most 1. Where the heaviest value's weight
    # (a property of the data, kept for the fit) is below `share` of the
    # class's total, no cell can pass, and the grouping below -- every
    # distinct value of a continuous column, at every check of every
    # restart -- is not needed. The margin keeps a rounding step from ever
    # deciding a case the full computation would decide the other way.
    tot <- 0
    for (i in seq_along(g$cols)) {
      j <- g$cols[i]
      if (j > ncol(X)) next
      P <- post_of(g$blocks[i])
      if (is.null(P) || g$class > ncol(P)) next
      ok  <- !is.na(X[, j])
      tot <- tot + sum(w[ok] * P[ok, g$class])
    }
    if (is.finite(tot) && tot > 0 &&
        .one_score_wmax(X, g$cols, w) < share * tot * (1 - 1e-12)) return(NULL)

    vals <- numeric(0); mass <- numeric(0); where <- integer(0)
    for (i in seq_along(g$cols)) {
      j <- g$cols[i]
      if (j > ncol(X)) next
      P <- post_of(g$blocks[i])
      if (is.null(P) || g$class > ncol(P)) next
      ok <- !is.na(X[, j])
      vals  <- c(vals, X[ok, j])
      mass  <- c(mass, w[ok] * P[ok, g$class])
      where <- c(where, rep(j, sum(ok)))
    }
    total <- sum(mass)
    if (!length(vals) || !is.finite(total) || total <= 0) return(NULL)
    u   <- unique(vals)
    idx <- match(vals, u)
    by_value <- rowsum(mass, idx)
    top <- which.max(by_value)
    s <- by_value[top] / total
    if (!is.finite(s) || s <= share) return(NULL)
    t_val <- as.integer(rownames(by_value)[top])
    data.frame(class = g$class, col = where[match(t_val, idx)], value = u[t_val],
               share = s)
  })
  rows <- Filter(Negate(is.null), rows)
  if (!length(rows)) return(dirs)
  out <- do.call(rbind, rows)
  out <- out[order(-out$share), , drop = FALSE]
  if (is.null(dirs)) return(out)
  out$ratio <- NA_real_
  out$direction <- NA_character_
  rbind(out, dirs)
}

# Whether `mm` is a model .one_score_directions() can flag: a latent profile
# model with residual covariances, or a factor mixture (R/factor_mixture.R),
# some part of whose class covariance is the class's own. A factor mixture's
# implied matrix Lambda Psi_k Lambda' + Theta_k turns singular only when a
# class's own part does: a residual variance of the class's own running to zero
# alone is a Heywood case with a bounded likelihood (the item's spread stays
# lambda^2 psi), but together with the class's factor variance it closes the
# class onto a plane, which is the same collapse in matrix form.
.one_score_has_directions <- function(mm)
  (.is_lpa_cov(mm) && !(isTRUE(mm$theta_equal) && .sn_cov_equal(mm))) ||
  (.is_fmm(mm) && !(isTRUE(mm$theta_equal) && isTRUE(mm$psi_equal)))

# The classes of a latent profile model with residual covariances, or of a
# factor mixture, that are collapsed along a direction (see `.one_score_ratio`), in .one_score_cells()'s
# layout with no column or value: `ratio` is the class's variance along the
# direction as a share of the data's, `direction` the direction in words. NULL
# for every other model and when no class is collapsed.
.one_score_directions <- function(mm, X, weights = NULL,
                                  ratio = .one_score_ratio) {
  if (!.one_score_has_directions(mm) || is.null(mm$parameters$theta))
    return(NULL)
  J  <- nrow(mm$design)
  if (ncol(X) < J) return(NULL)
  sd <- sqrt(.marginal_var(X[, seq_len(J), drop = FALSE], weights))
  nm <- rownames(mm$design) %||% colnames(X)[seq_len(J)] %||%
    paste0("column ", seq_len(J))
  rows <- lapply(seq_len(mm$n_components), function(k) {
    A  <- .sn_sigma(mm, k) / tcrossprod(sd)
    if (!all(is.finite(A))) return(NULL)
    ev <- eigen((A + t(A)) / 2, symmetric = TRUE)
    lam <- ev$values[J]
    if (!is.finite(lam) || lam >= ratio) return(NULL)
    data.frame(class = k, col = NA_integer_, value = NA_real_,
               share = NA_real_, ratio = max(lam, 0),
               direction = .one_score_direction_label(ev$vectors[, J] / sd, nm),
               stringsAsFactors = FALSE)
  })
  rows <- Filter(Negate(is.null), rows)
  if (!length(rows)) return(NULL)
  do.call(rbind, rows)
}

# A second-order growth mixture whose shared growth-factor variances differ by
# class (R/second_order.R, `psi` other than "equal"). Its class covariance is
# Lambda1 (Gamma Psi2_k Gamma' + Psi1) Lambda1' + Theta with Psi1 and Theta
# shared and Psi2_k free of sign, so a class can cancel the shared parts along
# one item and occasion and close onto the cases tied at one value there (a
# scale's floor): the one-score condition, which .one_score_cells() reads one
# item at a time (.dispersion_groups()). EM approaches that point slowly, and
# a restart can stop at its iteration ceiling with most of the class already
# on the value but not yet past `.one_score_share` of it. Such a restart is
# told by its thinnest direction instead: TRUE when some class's variance in
# some direction is below `.one_score_ratio` of the data's, the yardstick of
# .one_score_directions(). On the book data that motivated this (Wickrama et
# al. 2022, Table 9.4), restarts still sliding stopped at 0.6% and 0.9% with
# 88% of the class on the floor; on simulated second-order data without ties
# every fit kept at least 9%. It is applied to restarts that did not converge
# only (.em_state_degenerate()): a converged maximum with a thin class is a
# maximum.
#
# Returns the thin classes as rows (class, ratio, direction in words), or NULL.
.one_score_sog_sliding <- function(mm, X, weights = NULL,
                                   ratio = .one_score_ratio) {
  sp <- mm$sog
  if (is.null(sp) || !length(sp$r2) || identical(sp$psi, "equal") ||
      is.null(mm$parameters$theta)) return(NULL)
  J <- nrow(mm$design)
  if (ncol(X) < J) return(NULL)
  sd <- sqrt(.marginal_var(X[, seq_len(J), drop = FALSE], weights))
  nm <- rownames(mm$design) %||% colnames(X)[seq_len(J)] %||%
    paste0("column ", seq_len(J))
  rows <- lapply(seq_len(mm$n_components), function(k) {
    A <- .sn_sigma(mm, k) / tcrossprod(sd)
    if (!all(is.finite(A)))
      return(data.frame(class = k, ratio = NA_real_, direction = NA_character_))
    ev <- eigen((A + t(A)) / 2, symmetric = TRUE)
    lam <- ev$values[J]
    if (!is.finite(lam) || lam >= ratio) return(NULL)
    data.frame(class = k, ratio = max(lam, 0),
               direction = .one_score_direction_label(ev$vectors[, J] / sd, nm),
               stringsAsFactors = FALSE)
  })
  rows <- Filter(Negate(is.null), rows)
  if (!length(rows)) NULL else do.call(rbind, rows)
}

# A direction in the data as a readable combination of the items, scaled so
# its largest coefficient is 1, dropping terms under a tenth of that: "y1 -
# 0.82 y3".
.one_score_direction_label <- function(v, nm) {
  v <- v / v[which.max(abs(v))]
  keep <- which(abs(v) >= 0.1)
  co <- round(v[keep], 2)
  terms <- ifelse(abs(co) == 1, nm[keep], paste(as.character(abs(co)), nm[keep]))
  txt <- if (co[1L] < 0) paste0("-", terms[1L]) else terms[1L]
  for (i in seq_along(terms)[-1L])
    txt <- paste(txt, if (co[i] < 0) "-" else "+", terms[i])
  txt
}
