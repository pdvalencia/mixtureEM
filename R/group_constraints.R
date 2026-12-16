# ==============================================================================
# Constraints on a multiple-group latent class model
# ==============================================================================
#
# Dayton & Macready (2002) fit Guttman-type scaling models to the three
# versions of Stouffer and Toby's role-conflict items: each class is a
# permissible response pattern, an "intrusion" error (a 1 where the pattern
# has a 0) is one number shared by every such cell, an "omission" error
# another, and the errors are held equal across groups or not, as the class
# sizes are. Such a model ties cells across items, classes and groups at
# once, which the multiple-group engine (`group_blocks`, R/group_blocks.R),
# built for whole items held equal across groups, cannot write.
#
# A constrained multiple-group fit is therefore fitted the way the factor
# mixture and the profile model with residual covariances fit their groups:
# as one ordinary emission on the padded data (.pad_group_blocks()), where
# item j of group g is its own column `G<g>.<item>` and a case's other groups'
# columns are empty. Every piece of the constraint table (R/constraints.R) then
# works unchanged: a tie across groups is a tie across columns. Held-equal
# items (`group_invariant_items`) become ties on every class of their copies.
#
# The prior is the configural model's (.em_group_pooled_prior(),
# R/em_core.R): each group's copy of an item carries 1 / G of the item's
# constant, centred on the item's marginal over every case
# (.group_prior_centre() with `rep`). G copies tied together carry the whole
# constant once, as an invariant item of the `group_blocks` engine does, so
# the two routes are the same model and the same objective; only fits with a
# constraint table take this one, and every other fit's numbers stay where
# they were.

# The measurements this route takes: binary, nominal, continuous and count
# items. A negative binomial item's copy in each group has its own
# overdispersion, shared by that group's classes, as in the multiple-group
# engine; its rates carry the Poisson rule's prior, 1 / G of the constant per
# copy centred on the item's marginal over every case, as there.
.group_cons_measurements <- c("binary", "bernoulli", "categorical",
                              "multinoulli", "nominal", "continuous",
                              "gaussian", "count", "poisson", "negbin")

# The parameters a held-equal item ties across groups, by measurement.
.group_cons_item_params <- function(measurement)
  if (measurement %in% c("continuous", "gaussian")) c("mean", "variance") else
    if (measurement %in% c("count", "poisson", "negbin")) "rate" else
      "probability"

# The parameter matrices of the padded emission that hold one column per
# item copy (K x G J), and the polytomous one (K x G J M).
.group_cons_mats <- function(mm)
  if (!is.null(mm$parameters$means)) c("means", "covariances") else
    if (!is.null(mm$parameters$overdispersion)) c("rates", "overdispersion") else
      if (!is.null(mm$parameters$rates)) "rates" else "pis"

# Split the user's table into the rows on item parameters and the rows that
# fix a class's size in a group (`parameter = "prevalence"`).
.group_cons_split <- function(constraints) {
  if (!is.data.frame(constraints) || !"parameter" %in% names(constraints))
    return(list(items = constraints, prev = NULL))
  pv <- as.character(constraints$parameter) == "prevalence"
  pv[is.na(pv)] <- FALSE
  list(items = if (all(pv)) NULL else constraints[!pv, , drop = FALSE],
       prev  = if (any(pv)) constraints[pv, , drop = FALSE] else NULL)
}

# The group a row names, as group indices: a level of `group`, its position,
# or NA for every group.
.group_cons_which <- function(x, lv) {
  G <- length(lv)
  lapply(as.character(x), function(v) {
    if (is.na(v)) return(seq_len(G))
    g <- match(v, lv)
    if (is.na(g) && grepl("^[0-9]+$", v)) g <- as.integer(v)
    if (is.na(g) || g < 1L || g > G)
      stop(sprintf(paste0("`constraints` names the group \"%s\"; the groups ",
                          "are %s (or their numbers 1 to %d, or NA for every ",
                          "group)."), v, paste0("\"", lv, "\"", collapse = ", "),
                   G), call. = FALSE)
    g
  })
}

# Set up a constrained multiple-group fit: the padded data, the table written
# on its columns, and what the emission needs to know about the layout.
# `inv` are the held-equal items' names.
.group_cons_setup <- function(constraints, X, group_factor, inv, K, cats = NULL,
                              params = "probability") {
  lv    <- levels(group_factor)
  G     <- length(lv)
  items <- colnames(X) %||% paste0("Item", seq_len(ncol(X)))
  J     <- length(items)
  Xp    <- .pad_group_blocks(X, group_factor)
  base  <- rep(items, G)
  padded <- function(g, it) paste0("G", g, ".", it)

  tab <- NULL
  if (!is.null(constraints)) {
    if (!is.data.frame(constraints))
      stop("`constraints` must be a data frame with one row per constrained ",
           "parameter.", call. = FALSE)
    if (!all(c("parameter", "item", "class") %in% names(constraints)))
      stop("`constraints` needs the columns `parameter`, `item` and `class`.",
           call. = FALSE)
    it  <- as.character(constraints$item)
    bad <- setdiff(unique(it), items)
    if (length(bad))
      stop(sprintf("`constraints` names %s, which %s not among the indicators (%s).",
                   paste0("\"", bad, "\"", collapse = ", "),
                   if (length(bad) > 1L) "are" else "is",
                   paste(items, collapse = ", ")), call. = FALSE)
    if (!"group" %in% names(constraints)) constraints$group <- NA_character_
    gs <- .group_cons_which(constraints$group, lv)
    on_inv <- it %in% inv & !is.na(constraints$group)
    if (any(on_inv))
      stop(sprintf(paste0("%s %s held equal across groups ",
                          "(`group_invariant_items`), so a row on it applies ",
                          "to every group: give it `group = NA`."),
                   paste0("\"", unique(it[on_inv]), "\"", collapse = ", "),
                   if (length(unique(it[on_inv])) > 1L) "are" else "is"),
           call. = FALSE)
    rep_i <- rep(seq_len(nrow(constraints)), lengths(gs))
    tab <- constraints[rep_i, , drop = FALSE]
    tab$item  <- padded(unlist(gs), it[rep_i])
    tab$group <- NULL
    rownames(tab) <- NULL
  }

  # Held-equal items: every class's copies share one label, unless a row of
  # the table already speaks for that item and class in every group.
  if (length(inv)) {
    covered <- if (is.null(tab)) character(0) else
      paste(sub("^G[0-9]+[.]", "", tab$item), as.integer(tab$class))
    add <- list()
    for (j in inv) for (k in seq_len(K)) for (pa in params) {
      if (paste(j, k) %in% covered) next
      add[[length(add) + 1L]] <- data.frame(
        parameter = pa, item = padded(seq_len(G), j), class = k,
        label = sprintf(".same_%s_%s_%d", pa, j, k), stringsAsFactors = FALSE)
    }
    if (length(add)) {
      add <- do.call(rbind, add)
      if (is.null(tab)) tab <- add else {
        for (nm in setdiff(names(tab), names(add))) add[[nm]] <- NA
        for (nm in setdiff(names(add), names(tab))) tab[[nm]] <- NA
        tab <- rbind(tab, add[names(tab)])
      }
    }
  }
  if (!is.null(tab))
    attr(tab, "group_flat") <- list(base = base, items = items, J = J, G = G,
                                    levels = lv,
                                    cats = if (!is.null(cats)) rep(cats, G))
  list(X = Xp, constraints = tab,
       layout = list(base = base, items = items, J = J, G = G, levels = lv))
}

# ------------------------------------------------------------------------------
# The warm start
# ------------------------------------------------------------------------------
#
# A constrained group model whose table ties nothing across groups is
# separable: each group's items, labels and class sizes are its own, so the
# joint optimum is the groups' own optima side by side, and a search over the
# joint surface from random starts has to find G optima at once (Dayton and
# Macready's M_1G, 8 classes in 3 groups, took hundreds of starts). Each group
# is therefore fitted alone under its own rows of the table, and the fits are
# copied into their padded columns as one extra start. Where the table does
# tie across groups the same start is put on the tie surface (each tie at the
# average of its cells), which is a start, not an answer; it competes with
# the random ones on the objective like any other, so it can only add.

# The rows of the user's item table that apply to group `g` (an `NA` group
# applies to every group), without the `group` column: a single-group table.
.group_cons_sub_table <- function(constraints, g, lv) {
  if (is.null(constraints) || !nrow(constraints)) return(NULL)
  if (!"group" %in% names(constraints)) return(constraints)
  on_g <- vapply(.group_cons_which(constraints$group, lv),
                 function(x) g %in% x, logical(1))
  sub <- constraints[on_g, , drop = FALSE]
  sub$group <- NULL
  rownames(sub) <- NULL
  if (nrow(sub)) sub else NULL
}

# The classes the table names in each group: their numbering there is fixed
# by it. The others are matched to group 1's by their profiles; a group the
# table says nothing about has all its classes matched.
.group_cons_pinned <- function(constraints, K, lv) {
  G <- length(lv)
  if (is.null(constraints) || !nrow(constraints))
    return(rep(list(integer(0)), G))
  lapply(seq_len(G), function(g) {
    sub <- .group_cons_sub_table(constraints, g, lv)
    if (is.null(sub)) return(integer(0))
    k <- suppressWarnings(as.integer(sub$class))
    sort(unique(k[!is.na(k) & k >= 1L & k <= K]))
  })
}

# The `warm_start` function fit_em() expects. `group_fits` holds, per group,
# the fitted single-group emission `mm`, its class sizes `weights` and its
# case count `n` (NULL where a group could not be fitted: then there is no
# warm start); `J` is the items per group, `pinned` the classes the table
# names in each group (.group_cons_pinned()). The class sizes go in as well: a
# start with every class at 1 / K hands a class that is empty in one group a
# share of its cases at the first E-step and climbs away from the groups'
# optima. A class regression on the group (`group_effects = "both"`) gets the
# coefficients that reproduce each group's sizes; a common class size
# (`"measurement"`) the case-weighted average.
.group_cons_warm <- function(group_fits, G, J, pinned) {
  # Forced now: the caller's data and table are padded right after this call.
  force(group_fits); force(G); force(J); force(pinned)
  if (!length(group_fits) || any(vapply(group_fits, is.null, logical(1))))
    return(NULL)
  function(model_state, X, Y) {
    mm <- init_params(model_state$mm, X, NULL)
    # Each parameter matrix the family carries (.group_cons_mats()), the
    # first of them (probabilities or means) the one classes are matched on.
    mats <- .group_cons_mats(mm)
    P  <- mm$parameters[mats]
    K  <- nrow(P[[1L]])
    M  <- if (!is.null(mm$cats)) as.integer(mm$max_val) else 1L
    if (any(vapply(P, ncol, 1L) != G * J * M)) return(NULL)
    ref  <- group_fits[[1L]]$mm$parameters[[mats[1L]]]
    W <- matrix(NA_real_, G, K)
    for (g in seq_len(G)) {
      Pg <- group_fits[[g]]$mm$parameters[mats]
      wg <- group_fits[[g]]$weights
      if (any(vapply(Pg, function(x) !identical(dim(x), c(K, J * M)), TRUE)) ||
          length(wg) != K) return(NULL)
      free <- setdiff(seq_len(K), pinned[[g]])
      if (g > 1L && length(free) > 1L) {
        perm <- try(align_classes(ref[free, , drop = FALSE],
                                  Pg[[1L]][free, , drop = FALSE]), silent = TRUE)
        if (!inherits(perm, "try-error")) {
          o <- seq_len(K); o[free] <- free[perm]
          Pg <- lapply(Pg, function(x) x[o, , drop = FALSE]); wg <- wg[o]
        }
      }
      for (a in mats) P[[a]][, (g - 1L) * J * M + seq_len(J * M)] <- Pg[[a]]
      W[g, ] <- wg
    }
    mm$parameters[mats] <- P
    n <- vapply(group_fits, function(f) as.numeric(f$n), numeric(1))
    out <- list(weights = colSums(W * n) / sum(n),
                mm = .constraints_enforce(mm))
    sm <- model_state$sm
    if (inherits(sm, "covariate") && !is.null(Y) && G > 1L) {
      # Dummy coding with the first group as reference (.group_gamma_matrix()),
      # the last class the anchor: row K of beta stays zero.
      sm <- init_params(sm, Y, NULL)
      if (identical(dim(sm$parameters$beta), c(K, G))) {
        L <- log(pmax(W, 1e-10))
        L <- L - L[, K]
        D <- cbind(1, rbind(0, diag(G - 1L)))
        sm$parameters$beta <- t(solve(D, L))
        out$sm <- sm
      }
    }
    out
  }
}

# The G x K matrix of fixed class sizes (NA = free) that `prevalence` rows
# describe: `class`, `group` (NA for every group) and `value`.
.group_cons_prev_matrix <- function(rows, lv, K) {
  G <- length(lv)
  val <- suppressWarnings(as.numeric(rows$value))
  cls <- suppressWarnings(as.integer(rows$class))
  if (anyNA(val) || any(val < 0 | val > 1))
    stop("A `prevalence` row fixes a class's size: give it a `value` between ",
         "0 and 1 (a label is not available for class sizes).", call. = FALSE)
  if (anyNA(cls) || any(cls < 1L | cls > K))
    stop(sprintf("Every `class` in `constraints` must be a class number from 1 to %d.",
                 K), call. = FALSE)
  gs <- .group_cons_which(if ("group" %in% names(rows)) rows$group else
                            rep(NA_character_, nrow(rows)), lv)
  fixed <- matrix(NA_real_, G, K)
  for (i in seq_len(nrow(rows))) {
    if (any(!is.na(fixed[gs[[i]], cls[i]])))
      stop(sprintf("`constraints` fixes the size of class %d in one group twice.",
                   cls[i]), call. = FALSE)
    fixed[gs[[i]], cls[i]] <- val[i]
  }
  for (q in seq_len(G)) {
    f <- !is.na(fixed[q, ])
    s <- sum(fixed[q, f])
    bad <- if (all(f)) abs(s - 1) > 1e-12 else s >= 1 - 1e-12
    if (bad)
      stop(sprintf("The fixed class sizes in group \"%s\" %s.", lv[q],
                   if (all(f)) "must sum to 1" else
                     "leave nothing for its other classes"), call. = FALSE)
  }
  fixed
}

.is_group_flat <- function(x) {
  mm <- if (inherits(x, "mixture_model") || !is.null(x$mm)) x$mm else x
  !is.null(mm$group_flat)
}

# One group's own measurement model, cut out of the padded emission: its J
# columns, as a flat emission of the same family with no table attached. What
# absolute_fit() and bivariate_residuals() read group by group.
.group_flat_slice_mm <- function(mm, q) {
  J  <- mm$group_flat$J
  s  <- mm
  s$constraints <- NULL; s$group_flat <- NULL; s$prior_marginals <- NULL
  if (!is.null(mm$max_val)) {
    M <- mm$max_val
    cols <- ((q - 1L) * J * M + 1L):(q * J * M)
    s$parameters$pis <- mm$parameters$pis[, cols, drop = FALSE]
    if (!is.null(mm$cats)) s$cats <- mm$cats[(q - 1L) * J + seq_len(J)]
  } else {
    cols <- (q - 1L) * J + seq_len(J)
    for (a in .group_cons_mats(mm)) {
      s$parameters[[a]] <- mm$parameters[[a]][, cols, drop = FALSE]
      colnames(s$parameters[[a]]) <- mm$group_flat$items
    }
  }
  s$item_names <- mm$group_flat$items
  s
}
