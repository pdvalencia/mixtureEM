# ==============================================================================
# Packings for the Newton-type finish
# ==============================================================================
#
# The finish (R/qn_finish.R) works on one unconstrained vector per fit and needs
# only three things from a model: that vector, the model rebuilt from it, and
# what each coordinate is (the `kind` tags documented at .qn_wall_hit()). Every
# measurement and structural model the EM engine fits describes itself here, so
# the finish reaches a new family by adding its two functions to this file and
# nothing else. A family with no packing is refused by .qn_pack_mm() /
# .qn_pack_sm() returning NULL, and the coverage test
# (tests/testthat/test-qn-finish-coverage.R) fails on any class the package can
# build that has neither a packing nor an entry in .qn_refused.
#
# The families R/step3_variance.R already packs for the standard errors are
# packed by those same functions, so the finish moves exactly the parameters
# the standard errors describe; the rest are packed here and used by the finish
# alone. Two rules hold throughout:
#
#   * One coordinate per free parameter. A parameter held equal across classes,
#     occasions or groups is packed once and written back to every place that
#     shares it, so the finish can never step off a constraint the M-step
#     imposes.
#   * Probabilities are log-ratios against the last category, variances are
#     log standard deviations (a covariance matrix, the log-diagonal Cholesky
#     factor; a growth model's residual variances once they may cross zero,
#     the variances themselves), rates are logs, and everything else is as
#     stored.

.qn_part <- function(par, kind)
  list(par = as.numeric(par), kind = rep_len(kind, length(par)))

.qn_join <- function(parts) {
  if (any(vapply(parts, is.null, logical(1)))) return(NULL)
  list(par  = unlist(lapply(parts, `[[`, "par"),  use.names = FALSE),
       kind = unlist(lapply(parts, `[[`, "kind"), use.names = FALSE))
}

.qn_len <- function(pk) length(pk$par)

# Rows of probabilities <-> log-ratios against the last column.
.qn_log_ratio <- function(P) {
  P <- pmax(P, 1e-12)
  log(P[, -ncol(P), drop = FALSE] / P[, ncol(P)])
}
.qn_softmax_last <- function(L) softmax_rows(cbind(L, 0))

# Rows of response probabilities <-> log-ratios against each row's own most
# probable category. The anchor has to be a category the class actually uses:
# anchored on a category at 0 -- the last one, say, of an item with fewer
# categories than the code range, or one a class never gives -- every other
# log-ratio heads to +infinity, all of them hit the wall together, and the
# finish is left unable to move that row at all (a ragged polytomous fit,
# RECORDS.md, Part 53). The anchor is read off the probabilities the finish
# starts from and is fixed for the whole finish, since unpacking always starts
# from that same state.
.qn_ref <- function(P) max.col(P, ties.method = "last")

.qn_lr_pack <- function(P) {
  P   <- pmax(P, 1e-12)
  ref <- .qn_ref(P)
  matrix(vapply(seq_len(nrow(P)), function(k)
    log(P[k, -ref[k]] / P[k, ref[k]]), numeric(ncol(P) - 1L)),
    nrow = nrow(P), byrow = TRUE)
}

.qn_lr_unpack <- function(L, P0) {
  ref <- .qn_ref(pmax(P0, 1e-12))
  M   <- ncol(P0)
  out <- matrix(0, nrow(P0), M)
  for (k in seq_len(nrow(P0))) out[k, -ref[k]] <- L[k, ]
  softmax_rows(out)
}

# A growth-factor covariance matrix <-> its lower triangle, as stored. Not a
# Cholesky factor and not log variances: Psi is allowed outside the positive
# semi-definite cone, so long as every class's Sigma stays positive definite,
# and log_likelihood.structured_normal() is what refuses a step that breaks the
# latter (DECISIONS.md, inadmissible GMM solutions).
#
# Each element is divided by a unit fixed for the whole finish, s_i s_j, with
# s_j^2 the variance at which growth factor j would contribute as much to some
# occasion as the average residual variance does. Raw, a slope variance near
# 1e-4 is 1e-5 of the central-difference step away from a curvature of 3e8, the
# differenced gradient never falls below the stopping rule, and the finish runs
# to its iteration cap at the maximum (RECORDS.md, Part 54 A2). The unit is
# read off the state the finish starts from, which is the state every unpack
# starts from, as .qn_ref() does for the anchors.
.qn_sn_psi_unit <- function(ms) {
  Lr <- ms$design[, ms$r_cols, drop = FALSE]
  th <- mean(ms$parameters$theta)
  s  <- sqrt(th / pmax(apply(Lr^2, 2, max), 1e-12))
  tcrossprod(s)
}
.qn_pack_tri <- function(P, U)
  .qn_part((((P + t(P)) / 2) / U)[lower.tri(P, diag = TRUE)], "free")
.qn_unpack_tri <- function(v, U) {
  q <- nrow(U)
  P <- matrix(0, q, q)
  P[lower.tri(P, diag = TRUE)] <- v
  (P + t(P) - diag(diag(P), q)) * U
}

# ------------------------------------------------------------------------------
# Flat measurement models
# ------------------------------------------------------------------------------

.qn_step1_kind <- c(bernoulli = "logit", multinoulli = "logit",
                    poisson = "log_pos", gaussian_unit = "free")

# `items` restricts the packing to some of the model's items, which is how a
# `blocks` model packs an item held equal across blocks exactly once. The
# structured emissions have no items in that sense and are never split.
.qn_pack_flat <- function(emis, items = NULL) {
  fam <- .step1_family(emis)
  if (fam == "multinoulli") return(.qn_pack_multinoulli(emis, items))
  if (fam %in% .step1_families) {
    par <- .step1_pack_sub(emis, items)
    if (is.null(par)) return(NULL)
    if (fam == "gaussian_diag") {
      nc <- length(.item_param_cols(emis, items %||% seq_len(.step1_n_items(emis))))
      nm <- emis$constraints$grids$means$n_slot %||% (emis$n_components * nc)
      return(list(par = par,
                  kind = c(rep("free", nm), rep("scale", length(par) - nm))))
    }
    return(.qn_part(par, .qn_step1_kind[[fam]]))
  }
  if (fam == "ordinal") return(.qn_pack_ordinal(emis, items))
  if (fam == "negbin") return(.qn_pack_negbin(emis, items))
  if (!is.null(items)) return(NULL)
  switch(fam,
    cat_assoc         = .qn_pack_cat_assoc(emis),
    located           = .qn_pack_located(emis),
    structured_normal = .qn_pack_sn(emis),
    lcga              = .qn_pack_lcga(emis),
    mixreg            = .qn_pack_mixreg(emis),
    binary_growth     = .qn_pack_binary_growth(emis),
    zip               = .qn_pack_zip(emis),
    NULL)
}

.qn_unpack_flat <- function(emis, par, items = NULL) {
  fam <- .step1_family(emis)
  if (fam == "multinoulli") return(.qn_unpack_multinoulli(emis, par, items))
  if (fam %in% .step1_families) return(.step1_unpack_sub(emis, par, items))
  switch(fam,
    cat_assoc         = .qn_unpack_cat_assoc(emis, par),
    located           = .qn_unpack_located(emis, par),
    ordinal           = .qn_unpack_ordinal(emis, par, items),
    structured_normal = .qn_unpack_sn(emis, par),
    lcga              = .qn_unpack_lcga(emis, par),
    mixreg            = .qn_unpack_mixreg(emis, par),
    binary_growth     = .qn_unpack_binary_growth(emis, par),
    zip               = .qn_unpack_zip(emis, par),
    negbin            = .qn_unpack_negbin(emis, par, items),
    emis)
}

# Polytomous items: each item's category probabilities, per class, as
# log-ratios against that class's most probable category (.qn_lr_pack()).
# Ordinal items without a random intercept are the same thing with a ragged
# number of categories per item.
#
# A nominal item packs only its own categories. The padding a shorter item
# carries up to the block's widest item is fixed at 0, so it is no coordinate
# of the finish, and unpacking leaves it untouched.
.qn_cat_cols <- function(emis, j)
  if (is.null(emis$max_val)) .ordinal_item_cols(emis, j) else
    .multinoulli_item_cols(emis, j)

.qn_pack_cat <- function(emis, items) {
  P <- emis$parameters$pis
  .qn_part(unlist(lapply(items, function(j)
    as.vector(.qn_lr_pack(P[, .qn_cat_cols(emis, j), drop = FALSE]))),
    use.names = FALSE), "logit")
}

.qn_unpack_cat <- function(emis, par, items) {
  K  <- emis$n_components
  at <- 0L
  for (j in items) {
    cols <- .qn_cat_cols(emis, j)
    n    <- K * (length(cols) - 1L)
    emis$parameters$pis[, cols] <- .qn_lr_unpack(
      matrix(par[at + seq_len(n)], K), emis$parameters$pis[, cols, drop = FALSE])
    at <- at + n
  }
  emis
}

# A constrained item block packs its groups' free categories
# (R/constraints.R), the same layout the step-3 packing uses.
.qn_pack_multinoulli <- function(emis, items = NULL) {
  items <- items %||% seq_len(.step1_n_items(emis))
  if (!is.null(.constraints_pack_grids(emis, items)))
    return(.qn_join(list(.qn_part(.constraints_pack_cat(emis), "logit"),
                         .qn_part(.oc_pack_tau(emis), "free"))))
  .qn_pack_cat(emis, items)
}
.qn_unpack_multinoulli <- function(emis, par, items = NULL) {
  items <- items %||% seq_len(.step1_n_items(emis))
  if (!is.null(.constraints_pack_grids(emis, items)))
    return(.oc_unpack(emis, par))
  .qn_unpack_cat(emis, par, items)
}
# A constrained ordinal item block packs its probability groups and its
# threshold coordinates (R/ordinal_constraints.R).
.qn_pack_ordinal <- function(emis, items = NULL) {
  items <- items %||% seq_along(emis$cats)
  if (!is.null(.constraints_pack_grids(emis, items)))
    return(.qn_join(list(.qn_part(.constraints_pack_cat(emis), "logit"),
                         .qn_part(.oc_pack_tau(emis), "free"))))
  .qn_pack_cat(emis, items)
}
.qn_unpack_ordinal <- function(emis, par, items = NULL) {
  items <- items %||% seq_along(emis$cats)
  if (!is.null(.constraints_pack_grids(emis, items)))
    return(.oc_unpack(emis, par))
  .qn_unpack_cat(emis, par, items)
}

# Growth mixture (R/structured_normal.R): the growth-factor means, then the
# covariate regressions, then Psi, then Theta. Psi is packed as its elements
# (under psi = "variances", every class's variances and then the one shared set
# of covariances), so the finish can reach a maximum outside the positive
# semi-definite cone; Theta is one log
# standard deviation per distinct residual variance, so `residual_equal` and
# `residual = "constant"` are packed as the constraints they are.
.qn_sn_theta_dims <- function(ms)
  list(rows = if (isTRUE(ms$theta_equal)) 1L else seq_len(ms$n_components),
       cols = if (isTRUE(ms$theta_shared_occasions)) 1L else
         seq_len(nrow(ms$design)),
       # The free residual covariances' rows, shared or by class on their own.
       crows = if (.sn_cov_equal(ms)) 1L else seq_len(ms$n_components))

.qn_pack_sn_full <- function(ms) {
  p <- ms$parameters
  q <- length(ms$r_cols)
  parts <- list(.qn_part(p$alpha, "free"))
  if (.sn_m(ms) > 0L) {
    G <- if (isTRUE(ms$gamma_equal)) p$gamma[1L] else p$gamma
    parts <- c(parts, list(.qn_part(unlist(G), "free")))
  }
  if (q > 0L) {
    type <- .sn_psi_type(ms)
    U    <- .qn_sn_psi_unit(ms)
    if (!is.null(ms$psi_fixed)) {
      # Fixed elements are not parameters: one entry per free slot.
      sl <- .sn_psi_slots(ms)
      v  <- numeric(sl$n)
      for (k in rev(seq_len(ms$n_components))) {
        ok <- !is.na(sl$id[k, ])
        v[sl$id[k, ok]] <- (p$psi[[k]][sl$li] / U[sl$li])[ok]
      }
      parts <- c(parts, list(.qn_part(v, "free")))
    } else if (identical(type, "variances") && q > 1L) {
      lt <- lower.tri(diag(q))
      parts <- c(parts, list(
        .qn_part(t(vapply(p$psi, function(P) diag(P) / diag(U), numeric(q))),
                 "free"),
        .qn_part(p$psi[[1L]][lt] / U[lt], "free")))
    } else {
      Ps <- if (identical(type, "equal")) p$psi[1L] else p$psi
      parts <- c(parts, lapply(Ps, .qn_pack_tri, U = U))
    }
  }
  th <- .qn_sn_theta_dims(ms)
  # Log standard deviations, or the variances themselves once they may cross
  # zero (.sn_to_natural(), R/structured_normal.R).
  tv <- p$theta[th$rows, th$cols, drop = FALSE]
  parts <- c(parts, list(if (isTRUE(ms$theta_nat)) .qn_part(tv, "variance") else
    .qn_part(0.5 * log(pmax(tv, 1e-300)), "scale")))
  # Free residual covariances last, on their own scale.
  if (!is.null(ms$theta_pairs))
    parts <- c(parts, list(.qn_part(
      p$theta_cov[th$crows, , drop = FALSE], "free")))
  # A factor mixture's free loadings after everything (R/factor_mixture.R).
  if (.fmm_n_loadings(ms))
    parts <- c(parts, list(.qn_part(.fmm_lam_vec(ms), "free")))
  .qn_join(parts)
}

.qn_unpack_sn_full <- function(ms, par) {
  K  <- ms$n_components
  pp <- ncol(ms$design)
  Tn <- nrow(ms$design)
  q  <- length(ms$r_cols)
  m  <- .sn_m(ms)
  at <- 0L
  take <- function(n) { v <- par[at + seq_len(n)]; at <<- at + n; v }

  ms$parameters$alpha <- matrix(take(K * pp), K, pp)
  if (m > 0L) {
    if (isTRUE(ms$gamma_equal)) {
      G <- matrix(take(pp * m), pp, m)
      ms$parameters$gamma <- rep(list(G), K)
    } else {
      for (k in seq_len(K)) ms$parameters$gamma[[k]] <- matrix(take(pp * m), pp, m)
    }
  }
  if (q > 0L) {
    nq <- q * (q + 1L) / 2L
    type <- .sn_psi_type(ms)
    U    <- .qn_sn_psi_unit(ms)
    # The unpacked state's own residual variances move with `par`, so the unit
    # the vector was read in travels with it for the scores (.qn_sn_scores()).
    ms$qn_psi_unit <- U
    if (!is.null(ms$psi_fixed)) {
      sl <- .sn_psi_slots(ms)
      ms$parameters$psi <- .sn_psi_build(sl, take(sl$n), U[sl$li])
    } else if (identical(type, "variances") && q > 1L) {
      lt <- which(lower.tri(diag(q)), arr.ind = TRUE)
      D  <- sweep(matrix(take(K * q), K, q), 2, diag(U), "*")
      C  <- take(q * (q - 1L) / 2L) * U[lt]
      for (k in seq_len(K)) {
        P <- diag(D[k, ], q)
        P[lt] <- C; P[lt[, 2:1, drop = FALSE]] <- C
        ms$parameters$psi[[k]] <- P
      }
    } else if (identical(type, "equal")) {
      ms$parameters$psi <- rep(list(.qn_unpack_tri(take(nq), U)), K)
    } else {
      for (k in seq_len(K)) ms$parameters$psi[[k]] <- .qn_unpack_tri(take(nq), U)
    }
  }
  th <- .qn_sn_theta_dims(ms)
  v  <- take(length(th$rows) * length(th$cols))
  v  <- matrix(if (isTRUE(ms$theta_nat)) v else exp(2 * v),
               length(th$rows), length(th$cols))
  ms$parameters$theta <- v[if (length(th$rows) == 1L) rep(1L, K) else seq_len(K),
                           if (length(th$cols) == 1L) rep(1L, Tn) else seq_len(Tn),
                           drop = FALSE]
  if (!is.null(ms$theta_pairs)) {
    np <- nrow(ms$theta_pairs)
    v  <- matrix(take(length(th$crows) * np), length(th$crows), np)
    ms$parameters$theta_cov <-
      v[if (length(th$crows) == 1L) rep(1L, K) else seq_len(K), , drop = FALSE]
  }
  if (.fmm_n_loadings(ms))
    ms <- .fmm_lam_set(ms, take(.fmm_n_loadings(ms)))
  ms
}

# Latent class growth (R/lcga.R): one GLM per class.
.qn_pack_lcga <- function(ms) {
  p <- ms$parameters
  parts <- list(.qn_part(p$coefs, "free"))
  # A class with no excess zeros runs its inflation logit off to -Inf.
  if (isTRUE(ms$fam$has_inflation))
    parts <- c(parts, list(.qn_part(p$inflation, "logit")))
  # NB2 alpha as a log, free values only; at the Poisson boundary it walls.
  if (isTRUE(ms$fam$has_overdispersion))
    parts <- c(parts, list(.qn_part(log(pmax(.lcga_free_overdispersion(ms),
                                             1e-300)), "log_pos")))
  .qn_join(parts)
}

.lcga_free_overdispersion <- function(ms) {
  od <- ms$parameters$overdispersion
  if (identical(ms$dispersion_structure, "class")) od[, 1L] else od[1L, ]
}

.qn_unpack_lcga <- function(ms, par) {
  C <- ms$parameters$coefs
  n <- length(C)
  ms$parameters$coefs[] <- par[seq_len(n)]
  if (isTRUE(ms$fam$has_inflation)) {
    ni <- length(ms$parameters$inflation)
    ms$parameters$inflation[] <- par[n + seq_len(ni)]
    n <- n + ni
  }
  if (isTRUE(ms$fam$has_overdispersion)) {
    od <- ms$parameters$overdispersion
    v  <- exp(par[n + seq_len(.lcga_n_overdispersion(ms))])
    ms$parameters$overdispersion[] <-
      if (identical(ms$dispersion_structure, "class"))
        matrix(v, nrow(od), ncol(od)) else matrix(v, nrow(od), ncol(od), byrow = TRUE)
  }
  ms
}

# Zero-inflated Poisson items (R/poisson.R): rates as logs, the inflation as
# logits, each kind with its wall, as for the Poisson rates and Bernoulli
# probabilities: an item with no excess zeros in a class has its inflation at 0.
.qn_pack_zip <- function(ms) {
  p  <- ms$parameters
  g  <- ms$constraints$grids
  lr <- log(pmax(p$rates, 1e-300))
  lz <- stats::qlogis(pmin(pmax(p$inflation, 1e-12), 1 - 1e-12))
  # A constrained fit packs each kind on the table's coordinates
  # (R/constraints.R).
  .qn_join(list(
    .qn_part(if (is.null(g$rates)) lr else .constraints_pack(lr, g$rates), "log_pos"),
    .qn_part(if (is.null(g$inflation)) lz else .constraints_pack(lz, g$inflation),
             "logit")))
}

# Negative binomial items (R/poisson.R): rates as logs, then one log alpha per
# item (the classes share it), walled at the Poisson boundary. `items` packs
# those items alone, which is how a multiple-group model packs each group's
# block (.qn_pack_blocks()); a constraint table's coordinates span items, so
# a constrained model is never split.
.qn_pack_negbin <- function(ms, items = NULL) {
  p <- ms$parameters
  g <- ms$constraints$grids$rates
  if (!is.null(items) && !is.null(g)) return(NULL)
  sel <- items %||% seq_len(ncol(p$rates))
  lr <- log(pmax(p$rates[, sel, drop = FALSE], 1e-300))
  # A constrained fit packs its rates on the table's coordinates (R/constraints.R).
  .qn_join(list(.qn_part(if (is.null(g)) lr else .constraints_pack(lr, g), "log_pos"),
                .qn_part(log(pmax(p$overdispersion[1L, sel], 1e-300)), "log_pos")))
}

.qn_unpack_negbin <- function(ms, par, items = NULL) {
  g  <- ms$constraints$grids$rates
  od <- ms$parameters$overdispersion
  if (!is.null(items)) {
    n <- ms$n_components * length(items)
    ms$parameters$rates[, items] <- exp(par[seq_len(n)])
    ms$parameters$overdispersion[, items] <-
      matrix(exp(par[n + seq_along(items)]), nrow(od), length(items), byrow = TRUE)
    return(ms)
  }
  n  <- g$n_slot %||% length(ms$parameters$rates)
  ms$parameters$rates <- if (is.null(g))
    array(exp(par[seq_len(n)]), dim(ms$parameters$rates),
          dimnames(ms$parameters$rates)) else
    .constraints_unpack(par[seq_len(n)], g, ms$parameters$rates, exp)
  ms$parameters$overdispersion[] <-
    matrix(exp(par[n + seq_len(ncol(od))]), nrow(od), ncol(od), byrow = TRUE)
  ms
}

.qn_unpack_zip <- function(ms, par) {
  g  <- ms$constraints$grids
  nr <- g$rates$n_slot %||% length(ms$parameters$rates)
  nz <- g$inflation$n_slot %||% length(ms$parameters$inflation)
  pr <- par[seq_len(nr)]; pzv <- par[nr + seq_len(nz)]
  if (is.null(g$rates)) ms$parameters$rates[] <- exp(pr) else
    ms$parameters$rates <- .constraints_unpack(pr, g$rates, ms$parameters$rates, exp)
  if (is.null(g$inflation)) ms$parameters$inflation[] <- stats::plogis(pzv) else
    ms$parameters$inflation <- .constraints_unpack(pzv, g$inflation,
                                                   ms$parameters$inflation,
                                                   stats::plogis)
  ms
}

# ------------------------------------------------------------------------------
# Composite measurement models
# ------------------------------------------------------------------------------

# One block's share of a `blocks` model: its own free items, reaching into a
# mixed-measurement block through the item-to-sub-model map.
.qn_pack_items <- function(sub, items) {
  if (!inherits(sub, "nested")) return(.qn_pack_flat(sub, items))
  map <- .item_submodel_map(sub, items)
  .qn_join(lapply(names(sub$models), function(nm)
    .qn_pack_flat(sub$models[[nm]], map[[nm]] %||% integer(0))))
}

# How many coordinates .qn_pack_items(sub, items) packs. For unconstrained
# nominal and ordinal items that is K (categories - 1) per item, counted
# rather than packed: every unpack walks the blocks by these lengths, and
# packing a block's log-ratios only to count them was a third of a nominal
# latent transition model's finish. Anything else packs and counts.
.qn_items_len <- function(sub, items) {
  if (!is.null(items) && !inherits(sub, "nested") &&
      .step1_family(sub) %in% c("multinoulli", "ordinal") &&
      is.null(sub$constraints))
    return(sub$n_components * sum(vapply(items, function(j)
      length(.qn_cat_cols(sub, j)) - 1L, integer(1))))
  .qn_len(.qn_pack_items(sub, items))
}

.qn_unpack_items <- function(sub, par, items) {
  if (!inherits(sub, "nested")) return(.qn_unpack_flat(sub, par, items))
  map <- .item_submodel_map(sub, items)
  at <- 0L
  for (nm in names(sub$models)) {
    it <- map[[nm]] %||% integer(0)
    n  <- .qn_items_len(sub$models[[nm]], it)
    sub$models[[nm]] <- .qn_unpack_flat(sub$models[[nm]], par[at + seq_len(n)], it)
    at <- at + n
  }
  sub
}

# .copy_item_params() (R/time_blocks.R) with the two parameter tables it does
# not know about: Poisson rates and an ordinal item's ragged columns.
.qn_copy_items <- function(dst, src, items) {
  if (!length(items)) return(dst)
  if (inherits(src, "nested")) {
    map <- .item_submodel_map(src, items)
    for (nm in names(map))
      dst$models[[nm]] <- .qn_copy_items(dst$models[[nm]], src$models[[nm]],
                                         map[[nm]])
    return(dst)
  }
  cols <- .em_item_cols(src, items)
  for (nm in c("pis", "means", "covariances", "rates", "inflation",
              "overdispersion"))
    if (!is.null(src$parameters[[nm]]))
      dst$parameters[[nm]][, cols] <- src$parameters[[nm]][, cols, drop = FALSE]
  dst
}

# `invariant_params` (R/blocks_constraints.R): Gaussian blocks whose means
# and/or variances are shared by every block. Block one carries a shared
# matrix; later blocks carry only what they do not share.
.qn_blocks_param_parts <- function(mm, b) {
  ip  <- mm$invariant_params
  sub <- mm$models[[b]]
  p   <- sub$parameters
  out <- list()
  if (b == 1L || !"means" %in% ip) out$means <- .qn_part(p$means, "free")
  if (.step1_family(sub) == "gaussian_diag" &&
      (b == 1L || !"covariances" %in% ip)) {
    v <- if (isTRUE(sub$variances_equal)) p$covariances[1L, ] else p$covariances
    out$covariances <- .qn_part(0.5 * log(pmax(v, 1e-300)), "scale")
  }
  out
}

# A model with classes tied for some cells only: every block packed whole,
# then the tied cells folded onto one coordinate each.
.qn_pack_blocks_cells <- function(mm) {
  map <- .blocks_cell_map(mm)
  if (is.null(map)) return(NULL)
  full <- .qn_join(lapply(mm$models, .qn_pack_items, items = seq_len(mm$n_items)))
  if (is.null(full) || length(full$par) != length(map$rep)) return(NULL)
  list(par = full$par[map$first], kind = full$kind[map$first])
}

.qn_unpack_blocks_cells <- function(mm, par) {
  map  <- .blocks_cell_map(mm)
  full <- par[map$rep]
  at   <- 0L
  for (b in seq_along(mm$models)) {
    n <- map$n_block[b]
    mm$models[[b]] <- .qn_unpack_items(mm$models[[b]], full[at + seq_len(n)],
                                       seq_len(mm$n_items))
    at <- at + n
  }
  mm
}

.qn_pack_blocks <- function(mm) {
  # A tie on some statuses of an item is a constraint inside a block's
  # columns, which the per-item packing below cannot express: it would pack
  # every cell of such an item as free and undo the tie. Such a model packs
  # cell by cell (.blocks_cell_map(), R/time_blocks.R). The latent transition
  # finish packs these through .lta_par_layout() instead and does not come
  # here for them (.qn_lta_supported(), R/qn_finish.R).
  if (length(mm$status_groups)) return(.qn_pack_blocks_cells(mm))
  # Residual covariances (R/lta_covariances.R): an occasion model's whole
  # structured-normal vector, once when every item is held equal, else once
  # per occasion.
  if (inherits(mm$models[[1L]], "structured_normal"))
    return(.qn_join(lapply(.qn_sn_blocks(mm), function(b)
      .qn_pack_sn(mm$models[[b]]))))
  if (length(mm$invariant_params)) {
    if (!all(vapply(mm$models, .step1_family, character(1)) %in%
             c("gaussian_diag", "gaussian_unit"))) return(NULL)
    return(.qn_join(unlist(lapply(seq_along(mm$models), function(b)
      .qn_blocks_param_parts(mm, b)), recursive = FALSE)))
  }
  free <- .blocks_free_items(mm)
  .qn_join(lapply(seq_along(mm$models), function(b)
    .qn_pack_items(mm$models[[b]], free[[b]])))
}

.qn_unpack_blocks <- function(mm, par) {
  if (length(mm$status_groups)) return(.qn_unpack_blocks_cells(mm, par))
  at <- 0L
  if (inherits(mm$models[[1L]], "structured_normal")) {
    bs <- .qn_sn_blocks(mm)
    for (b in bs) {
      n <- length(.qn_pack_sn(mm$models[[b]])$par)
      mm$models[[b]] <- .qn_unpack_sn(mm$models[[b]], par[at + seq_len(n)])
      at <- at + n
    }
    if (length(bs) == 1L && mm$n_blocks > 1L)
      for (b in 2:mm$n_blocks) mm$models[[b]]$parameters <- mm$models[[1L]]$parameters
    return(mm)
  }
  if (length(mm$invariant_params)) {
    ip <- mm$invariant_params
    for (b in seq_along(mm$models)) {
      parts <- .qn_blocks_param_parts(mm, b)
      sub   <- mm$models[[b]]
      K     <- sub$n_components
      if (!is.null(parts$means)) {
        n <- .qn_len(parts$means)
        sub$parameters$means[] <- par[at + seq_len(n)]
        at <- at + n
      } else sub$parameters$means <- mm$models[[1L]]$parameters$means
      if (!is.null(parts$covariances)) {
        n <- .qn_len(parts$covariances)
        v <- exp(2 * par[at + seq_len(n)])
        sub$parameters$covariances[] <- if (isTRUE(sub$variances_equal))
          matrix(v, K, length(v), byrow = TRUE) else v
        at <- at + n
      } else if (.step1_family(sub) == "gaussian_diag")
        sub$parameters$covariances <- mm$models[[1L]]$parameters$covariances
      mm$models[[b]] <- sub
    }
    return(mm)
  }
  free <- .blocks_free_items(mm)
  for (b in seq_along(mm$models)) {
    n <- .qn_items_len(mm$models[[b]], free[[b]])
    mm$models[[b]] <- .qn_unpack_items(mm$models[[b]], par[at + seq_len(n)],
                                       free[[b]])
    at <- at + n
  }
  # Items held equal across blocks are carried by block one alone.
  if (length(mm$invariant_items) && mm$n_blocks > 1L)
    for (b in 2:mm$n_blocks)
      mm$models[[b]] <- .qn_copy_items(mm$models[[b]], mm$models[[1L]],
                                       mm$invariant_items)
  mm
}

# The blocks that carry a structured-normal occasion model's coordinates: the
# first alone when every item is held equal across the blocks, else each.
.qn_sn_blocks <- function(mm)
  if (length(mm$invariant_items) == mm$n_items) 1L else seq_len(mm$n_blocks)

# ------------------------------------------------------------------------------
# Any measurement model
# ------------------------------------------------------------------------------

.qn_pack_mm <- function(mm) {
  # A mixture LTA standing in for a measurement model (R/lta_stepwise.R) has
  # no coordinates of its own here: the finish only ever holds it fixed.
  if (inherits(mm, "lta_frozen")) return(.qn_part(numeric(0), "free"))
  if (inherits(mm, "bernoulli_dif")) {
    v <- .dif_pack(mm)
    return(if (is.null(v)) NULL else .qn_part(v, "logit"))
  }
  if (inherits(mm, "ordinal_dif")) return(.qn_part(.ordinal_dif_pack(mm), "logit"))
  if (inherits(mm, "blocks")) return(.qn_pack_blocks(mm))
  if (inherits(mm, "nested")) return(.qn_join(lapply(mm$models, .qn_pack_mm)))
  .qn_pack_flat(mm)
}

.qn_unpack_mm <- function(mm, par) {
  if (inherits(mm, "lta_frozen")) return(mm)
  if (inherits(mm, "bernoulli_dif")) return(.dif_unpack(mm, par))
  if (inherits(mm, "ordinal_dif")) return(.ordinal_dif_unpack(mm, par))
  if (inherits(mm, "blocks")) return(.qn_unpack_blocks(mm, par))
  if (inherits(mm, "nested")) {
    at <- 0L
    for (nm in names(mm$models)) {
      n <- .qn_len(.qn_pack_mm(mm$models[[nm]]))
      mm$models[[nm]] <- .qn_unpack_mm(mm$models[[nm]], par[at + seq_len(n)])
      at <- at + n
    }
    return(mm)
  }
  .qn_unpack_flat(mm, par)
}

# ------------------------------------------------------------------------------
# Structural models
# ------------------------------------------------------------------------------

# Class probabilities per group with the classes in `frozen` held to one share
# across groups (R/group_prevalence.R). With nothing frozen, one simplex per
# group; with everything frozen, one simplex; otherwise the frozen shares and
# the remainder as one simplex, then each group's split of the remainder over
# the free classes.
.qn_pack_gp <- function(sm) {
  g  <- sm$parameters$gamma
  S  <- sm$frozen
  K  <- ncol(g)
  # Sizes fixed in some groups: per group, its free classes' log-ratios
  # against the last of them.
  if (!is.null(sm$fixed))
    return(.qn_part(unlist(lapply(seq_len(nrow(g)), function(q) {
      F <- .gp_free(sm, q)
      if (length(F) < 2L) return(numeric(0))
      log(pmax(g[q, F[-length(F)]], 1e-300) / pmax(g[q, F[length(F)]], 1e-300))
    }), use.names = FALSE), "logit"))
  if (!length(S)) return(.qn_part(t(.qn_log_ratio(g)), "logit"))
  if (length(S) == K) return(.qn_part(.qn_log_ratio(g[1L, , drop = FALSE]), "logit"))
  F  <- setdiff(seq_len(K), S)
  s  <- g[1L, S]
  rest <- 1 - sum(s)
  shared <- log(pmax(s, 1e-12) / max(rest, 1e-12))
  split  <- if (length(F) > 1L)
    t(.qn_log_ratio(g[, F, drop = FALSE] / rest)) else numeric(0)
  .qn_part(c(shared, split), "logit")
}

.qn_unpack_gp <- function(sm, par) {
  g <- sm$parameters$gamma
  S <- sm$frozen
  G <- nrow(g); K <- ncol(g)
  if (!is.null(sm$fixed)) {
    at <- 0L
    for (q in seq_len(G)) {
      F <- .gp_free(sm, q)
      f <- !is.na(sm$fixed[q, ])
      g[q, f] <- sm$fixed[q, f]
      if (length(F) >= 2L) {
        eta <- c(par[at + seq_len(length(F) - 1L)], 0)
        at  <- at + length(F) - 1L
        e   <- exp(eta - max(eta))
        g[q, F] <- (1 - sum(sm$fixed[q, f])) * e / sum(e)
      } else if (length(F) == 1L) g[q, F] <- 1 - sum(sm$fixed[q, f])
    }
    sm$parameters$gamma <- g
    return(sm)
  }
  if (!length(S)) {
    sm$parameters$gamma <- .qn_softmax_last(matrix(par, G, K - 1L, byrow = TRUE))
    return(sm)
  }
  if (length(S) == K) {
    sm$parameters$gamma <- matrix(.qn_softmax_last(matrix(par, 1L)), G, K,
                                  byrow = TRUE)
    return(sm)
  }
  F  <- setdiff(seq_len(K), S)
  sh <- .qn_softmax_last(matrix(par[seq_along(S)], 1L))
  s  <- sh[seq_along(S)]
  rest <- sh[length(S) + 1L]
  split <- if (length(F) > 1L)
    .qn_softmax_last(matrix(par[-seq_along(S)], G, length(F) - 1L, byrow = TRUE))
  else matrix(1, G, 1L)
  gm <- matrix(0, G, K)
  gm[, S] <- matrix(s, G, length(S), byrow = TRUE)
  gm[, F] <- rest * split
  sm$parameters$gamma <- gm
  sm
}

# A nested structural model's blocks read consecutive column slices of its
# data (R/nested.R): the slice of each block, in model order.
.nested_sm_cols <- function(sm) {
  n   <- as.integer(sm$columns_per_model[names(sm$models)])
  end <- cumsum(n)
  Map(function(e, k) seq_len(k) + e - k, end, n)
}

.qn_pack_sm <- function(sm) {
  p <- sm$parameters
  # A class regression beside an outcome (fit_mixture(predictors =, outcome =,
  # n_steps = 1)): the blocks' packings one after another.
  if (inherits(sm, "nested")) return(.qn_join(lapply(sm$models, .qn_pack_sm)))
  if (inherits(sm, "covariate")) {
    v <- .step1_pack_sm(sm)
    return(if (is.null(v)) NULL else .qn_part(v, "logit"))
  }
  if (inherits(sm, "group_prevalence")) return(.qn_pack_gp(sm))
  if (inherits(sm, "distal_continuous")) {
    v <- if (identical(sm$variances, "equal")) p$covariances[1L] else
      p$covariances
    return(.qn_join(list(.qn_part(p$means, "free"),
                         .qn_part(0.5 * log(v), "scale"))))
  }
  if (inherits(sm, "distal_continuous_regression"))
    return(.qn_join(list(.qn_part(p$betas, "free"),
                         .qn_part(0.5 * log(p$covariances[1L]), "scale"))))
  if (inherits(sm, "distal_continuous_pooled")) {
    v <- if (identical(sm$variances, "class_specific")) p$covariances else
      p$covariances[1L]
    return(.qn_join(list(.qn_part(p$beta_pooled, "free"),
                         .qn_part(0.5 * log(v), "scale"))))
  }
  # Categorical outcomes: the class intercepts are logits and are walled like
  # any response probability; covariate slopes are left free.
  if (inherits(sm, "distal_regression")) {
    B <- p$betas
    if (!length(B)) return(.qn_part(numeric(0), "free"))
    return(list(par = as.vector(B),
                kind = ifelse(as.vector(slice.index(B, 3L)) == 1L, "logit", "free")))
  }
  if (inherits(sm, "distal_pooled")) {
    B <- p$beta_pooled
    if (!length(B)) return(.qn_part(numeric(0), "free"))
    return(list(par = as.vector(B),
                kind = ifelse(as.vector(col(B)) <= sm$n_components, "logit", "free")))
  }
  NULL
}

.qn_unpack_sm <- function(sm, par) {
  p <- sm$parameters
  if (inherits(sm, "nested")) {
    at <- 0L
    for (nm in names(sm$models)) {
      n <- .qn_len(.qn_pack_sm(sm$models[[nm]]))
      sm$models[[nm]] <- .qn_unpack_sm(sm$models[[nm]], par[at + seq_len(n)])
      at <- at + n
    }
    return(sm)
  }
  if (inherits(sm, "covariate")) return(.step1_unpack_sm(sm, par))
  if (inherits(sm, "group_prevalence")) return(.qn_unpack_gp(sm, par))
  K <- sm$n_components
  if (inherits(sm, "distal_continuous")) {
    sm$parameters$means[] <- par[seq_len(K)]
    sm$parameters$covariances[] <- exp(2 * par[-seq_len(K)])
    return(sm)
  }
  if (inherits(sm, "distal_continuous_regression")) {
    n <- length(p$betas)
    sm$parameters$betas[] <- par[seq_len(n)]
    sm$parameters$covariances[] <- exp(2 * par[n + 1L])
    return(sm)
  }
  if (inherits(sm, "distal_continuous_pooled")) {
    n <- length(p$beta_pooled)
    sm$parameters$beta_pooled[] <- par[seq_len(n)]
    sm$parameters$covariances[] <- exp(2 * par[-seq_len(n)])
    return(sm)
  }
  if (inherits(sm, "distal_regression")) {
    sm$parameters$betas[] <- par
    return(sm)
  }
  if (inherits(sm, "distal_pooled")) {
    sm$parameters$beta_pooled[] <- par
    return(sm)
  }
  sm
}

# The log-prior a structural M-step adds, as a function of the structural
# model, for the finisher's objective. .em_log_prior() covers the class weights
# and the measurement model and leaves the structural side out, so each
# structural prior is priced here, in the form its own M-step writes it:
#
#   covariate          Dirichlet pseudo-rows at every distinct covariate
#                      pattern (.fit_mnl(), R/covariate.R);
#   group_prevalence   alpha / (K G) pseudo-cases in every group-by-class cell
#                      (.group_prevalence_counts());
#   categorical        alpha / K pseudo-observations per class at the
#     outcome          outcome's observed marginal, spread over the distinct
#                      covariate patterns when it has covariates
#                      (R/distal_cat_prior.R);
#   distal_continuous  the variance prior of a continuous item, alpha / K
#                      pseudo-cases per class at the outcome's observed
#                      variance (m_step.distal_continuous()),
#                      -(alpha / 2K) sum_k (log v_k + s^2 / v_k); a shared
#                      variance is stored once per class, so it carries alpha.
#                      The same with covariates (distal_continuous_pooled:
#                      s^2 is the outcome's marginal variance, column 1).
#
# The other outcome models carry no prior.
.qn_sm_prior <- function(sm, Y, w = NULL) {
  K <- sm$n_components
  # A nested model: each block's own term on its own columns, summed. The
  # class regression's carries the class-size prior, as it does alone.
  if (inherits(sm, "nested")) {
    cols <- .nested_sm_cols(sm)
    fs <- Map(function(m, j) .qn_sm_prior(m, Y[, j, drop = FALSE], w),
              sm$models, cols)
    return(function(sm) sum(vapply(seq_along(fs), function(i)
      fs[[i]](sm$models[[i]]), numeric(1))))
  }
  if (inherits(sm, "covariate")) return(.qn_covariate_prior(sm, Y, w))
  if ((inherits(sm, "distal_continuous") && NCOL(Y) == 1L) ||
      inherits(sm, "distal_continuous_pooled")) {
    a <- .bayes_alpha(sm, "variances")
    if (!(a > 0)) return(function(sm) 0)
    s2 <- .distal_prior_s2(Y, w)
    return(function(sm) {
      v <- pmax(sm$parameters$covariances[, 1L], 1e-300)
      -0.5 * (a / K) * sum(log(v) + s2 / v)
    })
  }
  if (inherits(sm, "group_prevalence")) {
    a <- .bayes_alpha(sm, "latent")
    if (!(a > 0)) return(function(sm) 0)
    wt <- a / (K * sm$n_groups)
    # A fixed size is not estimated, so it carries no prior term.
    return(function(sm) wt * sum(log(pmax(sm$parameters$gamma, 1e-300))[
      if (is.null(sm$fixed)) TRUE else is.na(sm$fixed)]))
  }
  if (inherits(sm, c("distal_pooled", "distal_regression"))) {
    s <- .distal_cat_prior_setup(sm, Y, w)
    if (is.null(s)) return(function(sm) 0)
    return(function(sm) .distal_cat_prior_value(sm, s))
  }
  function(sm) 0
}
