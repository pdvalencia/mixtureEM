# ==============================================================================
# S3 Time-Block Measurement Model (repeated-measures LCA / LPA)
# ==============================================================================
#
# A repeated-measures latent class model is an ordinary latent class model whose
# indicators are the J items crossed with the T occasions: a person holds one
# class throughout, and the classes are patterns of change (Collins & Lanza,
# 2010, sec. 7.2). The likelihood is therefore the ordinary one,
#
#   P(y_i) = Σ_k γ_k Π_t Π_j ρ_{j t k}(y_ijt),
#
# and this class exists solely to impose equality of ρ across occasions,
#
#   ρ_{j 1 k} = ρ_{j 2 k} = ... = ρ_{j T k},
#
# which is what makes a class label mean the same thing at every occasion.
#
# The structure mirrors `nested` (R/nested.R): T sub-models, one per occasion,
# each covering all J items, with column blocks laid out time-major. Invariance
# is imposed in the M-step by estimating the constrained items from the T
# occasions stacked together and writing that estimate into every occasion's
# parameter block. The complete-data log-likelihood is additive over items and
# occasions, so the stacked estimate is the constrained MLE and no new optimiser
# is required. Keeping one full sub-model per occasion, rather than splitting
# items into shared and free groups, preserves the column order, which is why
# the BLRT sampler, the class-alignment code and the profile plot can treat this
# model exactly as they treat `nested`.

# Shared constructor behind both `time_blocks_model()` (blocks = occasions) and
# `group_blocks_model()` (blocks = observed groups, see R/group_blocks.R). Both
# are "J items x n_blocks copies" models whose only job is to optionally hold
# some items' response parameters equal across the blocks; nothing here cares
# whether a block is a time occasion or a group, so the S3 methods below are
# shared and dispatch on the common `"blocks"` class.
.blocks_model <- function(n_components, n_items, n_blocks,
                          sub_model = "bernoulli",
                          invariant_items = integer(0),
                          invariant_params = character(0),
                          variances_equal = FALSE,
                          max_val = NULL, cats = NULL,
                          prefix = "B", extra_class = "blocks",
                          sub_extra = NULL) {
  n_items  <- as.integer(n_items)
  n_blocks <- as.integer(n_blocks)
  invariant_items <- sort(unique(as.integer(invariant_items)))
  if (length(invariant_items) &&
      (min(invariant_items) < 1L || max(invariant_items) > n_items))
    stop("`invariant_items` must index items in 1:n_items.", call. = FALSE)

  # See R/blocks_constraints.R for why the item-wise and parameter-wise axes are
  # offered separately and not crossed.
  invariant_params <- .check_invariant_params(invariant_params, sub_model)
  if (length(invariant_items) && length(invariant_params))
    stop("Use either `invariant_items` (whole items held equal across groups) ",
         "or `invariant_params` (one kind of parameter held equal, for every ",
         "item), not both.", call. = FALSE)

  state <- list(
    n_components     = n_components,
    n_items          = n_items,
    n_blocks         = n_blocks,
    sub_model        = sub_model,
    invariant_items  = invariant_items,
    invariant_params = invariant_params,
    max_val          = NULL,         # kept NULL: this model is not itself polytomous
    models           = list()
  )
  # max_val is meaningful only for the polytomous family; the Gaussian
  # constructors take no such argument and would reject it. `variances_equal`
  # travels the other way, and .construct_emission() drops it where it does not
  # apply. `cats` is the ordinal family's ragged analogue of max_val -- a
  # per-item category-count vector rather than one value shared by all items.
  sub_args <- list(descriptor = sub_model, n_components = n_components,
                   variances_equal = isTRUE(variances_equal))
  if (!is.null(max_val)) sub_args$max_val <- max_val
  if (!is.null(cats)) sub_args$cats <- cats
  # Further constructor arguments for every block's sub-model: a continuous
  # occasion model with residual covariances (R/lta_covariances.R) is the
  # structured-normal emission, built from its design and pairs.
  if (length(sub_extra)) sub_args[names(sub_extra)] <- sub_extra

  for (b in seq_len(n_blocks))
    state$models[[paste0(prefix, b)]] <- do.call(build_emission, sub_args)

  class(state) <- unique(c(extra_class, "blocks", "emission"))
  state
}

# Constructor. `sub_model` is any measurement descriptor understood by
# build_emission(); `invariant_items` are the item indices (1..n_items) whose
# response parameters are held equal across time.
# `status_groups` (.status_groups_build()) ties some classes' cells of an item
# across occasions and leaves the others free (fit_rmlca(invariant_classes =)).
time_blocks_model <- function(n_components, n_items, n_times,
                              sub_model = "bernoulli",
                              invariant_items = integer(0),
                              invariant_params = character(0),
                              variances_equal = FALSE,
                              max_val = NULL, cats = NULL,
                              status_groups = NULL, sub_extra = NULL, ...) {
  state <- .blocks_model(n_components, n_items, n_blocks = n_times,
                         sub_model = sub_model,
                         invariant_items = invariant_items,
                         invariant_params = invariant_params,
                         variances_equal = variances_equal,
                         max_val = max_val, cats = cats, prefix = "T",
                         extra_class = "time_blocks", sub_extra = sub_extra)
  state$n_times <- state$n_blocks
  if (length(status_groups)) state$status_groups <- status_groups
  # A repeated-measures model with some classes' items tied across occasions
  # (fit_rmlca(invariant_classes =)) is accelerated (.em_squarem(),
  # R/em_core.R) while no structural model is estimated beside it. Its
  # starts mostly converge in 10-20 iterations, but a start heading for a
  # poor maximum can crawl for hundreds, and with the restarts run in
  # parallel the whole search waits for it. On simulated stress sets (weak
  # separation, a small class, missing occasions, categorical items, a
  # 50,000-case set) it reaches the same maxima and parameters as plain EM.
  if (length(status_groups) && is.character(sub_model) && length(sub_model) == 1L &&
      sub_model %in% c("binary", "binary_nan", "bernoulli", "bernoulli_nan",
                       "categorical", "categorical_nan", "multinoulli",
                       "multinoulli_nan"))
    state$em_squarem <- "unconditional"
  state
}

# Columns of a sub-model's parameter matrix that belong to the given items.
# One column per item for Bernoulli/Gaussian; max_val columns per item for the
# one-hot layout used by multinoulli; `cats[j]` columns for item j of an
# ordinal model, which lays its items out at `offsets` (R/ordinal.R). Not
# meaningful for a `nested` sub-model, which has no single flat parameter
# matrix -- see .item_submodel_map() below.
.item_param_cols <- function(sub, items) {
  off <- sub$offsets
  if (!is.null(off))
    return(as.integer(unlist(lapply(items, function(j)
      seq.int(off[j] + 1L, length.out = off[j + 1L] - off[j])))))
  M <- sub$max_val
  if (is.null(M)) return(as.integer(items))
  as.integer(unlist(lapply(items, function(j) ((j - 1L) * M + 1L):(j * M))))
}

# Item j of a `nested` (mixed-measurement) sub-model lives in exactly one of
# its own sub-models, at exactly one run of that sub-model's OWN item range.
# `columns_per_model` (set in build_emission()'s list branch, from
# .normalize_measurement()'s `n_columns`) already counts raw items, not
# one-hot-expanded parameter columns -- .item_param_cols() is what expands an
# item index into `max_val` parameter columns for a multinoulli sub-model, one
# level down from here. Items are grouped consecutively by sub-model
# (.normalize_measurement() lays out columns that way), so a running item
# offset over `columns_per_model` partitions the global item range. Returns a
# named list, keyed by sub-model name, of that sub-model's own (local) item
# indices; a sub-model that owns none of `items` is absent from the result.
.item_submodel_map <- function(sub, items) {
  items  <- as.integer(items)
  offset <- 0L
  map    <- list()
  for (name in names(sub$models)) {
    n_j <- sub$columns_per_model[[name]]
    lo  <- offset + 1L; hi <- offset + n_j
    local <- items[items >= lo & items <= hi] - offset
    if (length(local)) map[[name]] <- local
    offset <- hi
  }
  map
}

# The flat sub-model that owns item j of `m`, and j's index inside it. For a
# flat `m` that is `m` itself at j; for a `nested` one (mixed measurement), the
# sub-model .item_submodel_map() names, at its local index. `name` is NULL for
# a flat `m`, so .item_owner_set() writes back to the right level either way.
.item_owner <- function(m, j) {
  if (!inherits(m, "nested")) return(list(m = m, jl = as.integer(j), name = NULL))
  map <- .item_submodel_map(m, j)
  nm  <- names(map)[1L]
  list(m = m$models[[nm]], jl = map[[nm]], name = nm)
}

# Write a modified owner (from .item_owner()) back into `m`.
.item_owner_set <- function(m, own, sub) {
  if (is.null(own$name)) return(sub)
  m$models[[own$name]] <- sub
  m
}

# Copy the parameter columns of the given items from `src` into `dst`. For a
# `nested` src (a mixed-measurement sub-model), this recurses through
# .item_submodel_map() so a constrained item is copied inside its own
# sub-model and nowhere else; `dst` must have the same sub-model structure.
.copy_item_params <- function(dst, src, items) {
  if (!length(items)) return(dst)
  # A structured-normal occasion model (residual covariances) ties its items
  # all together or not at all (.lta_cov_setup()), so it is copied whole.
  if (inherits(src, "structured_normal")) {
    dst$parameters <- src$parameters
    return(dst)
  }
  if (inherits(src, "nested")) {
    map <- .item_submodel_map(src, items)
    for (name in names(map))
      dst$models[[name]] <- .copy_item_params(dst$models[[name]], src$models[[name]], map[[name]])
    return(dst)
  }
  cols <- .item_param_cols(src, items)
  for (nm in c("pis", "means", "covariances")) {
    if (!is.null(src$parameters[[nm]]))
      dst$parameters[[nm]][, cols] <- src$parameters[[nm]][, cols, drop = FALSE]
  }
  dst
}

# Stack the n_blocks blocks of X on top of each other, giving an (n*n_blocks) x
# J matrix whose rows repeat the responsibilities and case weights n_blocks
# times. This is the design that yields the across-block constrained estimate
# in one call, whether a block is a time occasion or an observed group.
.stack_blocks <- function(X, n_items, n_blocks) {
  do.call(rbind, lapply(seq_len(n_blocks),
                        function(b) X[, .time_block_cols(b, n_items), drop = FALSE]))
}

# Drop the block tag a padded matrix carries on its column names, so a block's
# own parameters come back labelled with the item rather than with the item and
# the block. .pad_group_blocks() and its time-axis counterpart name columns
# "G1.anxiety" / "T2.anxiety"; the block table already has the block in its
# heading, so repeating it in every row is noise. A matrix with no column names,
# or names in any other shape, is returned untouched.
.strip_block_prefix <- function(X) {
  nm <- colnames(X)
  if (is.null(nm)) return(X)
  colnames(X) <- sub("^[GT][0-9]+\\.", "", nm)
  X
}

#' @exportS3Method
init_params.blocks <- function(model_state, X, resp, random_state = NULL, ...) {
  J <- model_state$n_items
  for (b in seq_len(model_state$n_blocks)) {
    X_sub <- .strip_block_prefix(X[, .time_block_cols(b, J), drop = FALSE])
    model_state$models[[b]] <-
      init_params(model_state$models[[b]], X_sub, resp, random_state)
  }
  # Start on the constraint surface so the first E-step already reflects it.
  # A shared item whose block-1 start is not a number (a Gaussian item with
  # no data at block 1: the joint model's stacked layout, where each occasion
  # carries the other variable's items all missing) starts from the first
  # block that observes it. Every other item starts from block 1.
  inv <- model_state$invariant_items
  # Residual covariances: every item is held equal or none is
  # (.lta_cov_setup()), so block 1's start is every block's.
  if (length(inv) && inherits(model_state$models[[1]], "structured_normal")) {
    for (b in seq_len(model_state$n_blocks)[-1L])
      model_state$models[[b]]$parameters <- model_state$models[[1]]$parameters
    return(model_state)
  }
  if (length(inv) && model_state$n_blocks > 1L) {
    Bn  <- model_state$n_blocks
    m1  <- model_state$models[[1]]
    src <- vapply(inv, function(j) {
      o <- .item_owner(m1, j)
      p <- unlist(lapply(c("pis", "means", "covariances"), function(nm)
        o$m$parameters[[nm]][, .item_param_cols(o$m, o$jl)]))
      if (all(is.finite(p))) return(1L)
      seen <- vapply(seq_len(Bn), function(b)
        any(!is.na(X[, .time_block_cols(b, J)[j]])), logical(1))
      if (any(seen)) which(seen)[1L] else 1L
    }, integer(1))
    for (s in unique(src)) for (b in setdiff(seq_len(Bn), s))
      model_state$models[[b]] <-
        .copy_item_params(model_state$models[[b]], model_state$models[[s]],
                          inv[src == s])
  }
  model_state <- .project_status_groups(model_state)
  .blocks_fixed_enforce(.project_invariant_params(model_state))
}

#' @exportS3Method
m_step.blocks <- function(model_state, X, resp, weights = NULL, ...) {
  # A parameter-wise constraint needs its own conditional-maximisation step; the
  # stacked update below is exact only when a shared item shares every one of
  # its parameters. See R/blocks_constraints.R.
  if (length(model_state$invariant_params))
    return(.blocks_gaussian_ecm(model_state, X, resp, weights = weights, ...))

  J   <- model_state$n_items
  Bn  <- model_state$n_blocks
  inv <- model_state$invariant_items
  all_invariant <- length(inv) == J
  # Statuses tied over occasions on part of an item (.status_groups_build()):
  # every such item is updated block by block below with the free items, then
  # its tied cells are overwritten by .blocks_status_mstep(). The means-only
  # update conditions on the variances the step started from.
  old_models <- if (length(model_state$status_groups)) model_state$models

  # `resp` is either one n x K matrix, used at every block (repeated-measures
  # LCA and multiple-group LCA, where class membership is fixed across the
  # blocks a case can even belong to), or a list of matrices (latent
  # transition analysis, where the posterior over statuses differs by
  # occasion). Both give the same constrained estimator; only the
  # responsibilities attached to each block differ.
  resp_at <- function(b) if (is.list(resp)) resp[[b]] else resp

  # Free items: an ordinary per-block update. On group blocks whose prior is
  # spread over the groups (.em_group_pooled_prior(), R/em_core.R) each block's
  # update sees every case's answers with the other groups' responsibilities
  # set to zero: its sufficient statistics are its own group's, unchanged, and
  # the marginal its pseudo-cases are centred on is the pooled one, carrying
  # 1 / Bn of the item's prior mass.
  if (!all_invariant) {
    pooled <- .em_group_pooled_prior(model_state)
    # The pooled answers and each block's empty rows are functions of the data
    # alone, so they are built once per data (.one_hot_memo(),
    # R/categorical.R) rather than every iteration.
    if (pooled) {
      pz <- .one_hot_memo("group_pooled_X", X, J, Bn, function() {
        X_all <- .strip_block_prefix(X[, .time_block_cols(1L, J), drop = FALSE])
        for (b in seq_len(Bn)[-1L]) {
          blk  <- X[, .time_block_cols(b, J), drop = FALSE]
          fill <- is.na(X_all) & !is.na(blk)
          X_all[fill] <- blk[fill]
        }
        list(X_all = X_all, empty = lapply(seq_len(Bn), function(b)
          rowSums(!is.na(X[, .time_block_cols(b, J), drop = FALSE])) == 0L))
      })
      X_all <- pz$X_all
    }
    sl <- if (!pooled) .block_slices(X, J, Bn)
    for (b in seq_len(Bn)) {
      if (!pooled) X_sub <- sl$stripped[[b]]
      model_state$models[[b]] <- if (pooled) {
        r_b <- resp_at(b)
        r_b[pz$empty[[b]], ] <- 0
        m_step(model_state$models[[b]], X_all, r_b, weights = weights,
               prior_scale = 1 / Bn, ...)
      } else if (!is.null(model_state$prior_statuses)) {
        # A joint model's occasion with fewer real classes than the block has
        # rows: its prior is spread over the real ones (fit_lta()).
        m_step(model_state$models[[b]], X_sub, resp_at(b), weights = weights,
               prior_scale = model_state$models[[b]]$n_components /
                 model_state$prior_statuses[b], ...)
      } else
        m_step(model_state$models[[b]], X_sub, resp_at(b), weights = weights, ...)
    }
  }

  # Invariant items: one update on the stacked blocks, copied everywhere.
  #
  # The prior travels with the number of equations, not with the pooling. Time
  # blocks are Bn genuinely distinct response variables (t1_i1, t2_i1, ...),
  # one measurement equation per occasion with alpha/K on each; constraining
  # them equal ties the parameters but leaves Bn prior terms, so the stacked
  # update -- which sees Bn times the data -- must carry Bn times the mass.
  # Group blocks are the same response variable observed once per case, one
  # equation whose prior is spread over the G group patterns, so the mass
  # stays as it is. Getting this wrong
  # weakens the measurement prior by a factor of Bn on every invariant LTA;
  # see `### 41.1 re-opened` in internal/ROADMAP.md.
  if (length(inv)) {
    X_pool    <- .strip_block_prefix(.stack_blocks(X, J, Bn))
    resp_pool <- do.call(rbind, lapply(seq_len(Bn), resp_at))
    w_pool    <- if (is.null(weights)) NULL else rep(weights, Bn)
    scale     <- if (inherits(model_state, "time_blocks")) Bn else 1L
    po        <- model_state$prior_observed
    if (is.null(po) || is.null(model_state$prior_statuses)) {
      # Each occasion's prior term is centred on that occasion's own data
      # (`n_stack`, .marginal_var_stacked(), R/gaussian.R).
      pooled  <- m_step(model_state$models[[1]], X_pool, resp_pool,
                        weights = w_pool, prior_scale = scale, n_stack = scale,
                        ...)
      for (b in seq_len(Bn))
        model_state$models[[b]] <-
          if (all_invariant) pooled
          else .copy_item_params(model_state$models[[b]], pooled, inv)
    } else {
      # A joint model's invariant item (the stacked layout, fit_joint_classes())
      # is one equation per occasion it is observed at, priced over that
      # occasion's real classes (.lta_prior_occasions(), R/lta_core.R). Items
      # sharing the same observed occasions share one pooled update.
      key <- vapply(inv, function(j) paste(which(po[, j]), collapse = ","), "")
      for (k in unique(key)) {
        items <- inv[key == k]
        occ   <- which(po[, items[1]])
        sc    <- if (length(occ))
          length(occ) * model_state$models[[1]]$n_components /
            model_state$prior_statuses[occ[1]] else scale
        pooled <- m_step(model_state$models[[1]], X_pool, resp_pool,
                         weights = w_pool, prior_scale = sc, ...)
        for (b in seq_len(Bn))
          model_state$models[[b]] <-
            .copy_item_params(model_state$models[[b]], pooled, items)
      }
    }
  }

  if (length(model_state$status_groups))
    model_state <- .blocks_status_mstep(model_state, X, resp, weights,
                                        old_models, ...)
  .blocks_fixed_enforce(model_state)
}

# ------------------------------------------------------------------------------
# Partial invariance by status
# ------------------------------------------------------------------------------
#
# An item can be held equal across occasions for some statuses and left free
# for the others (a status that means the same thing at every wave, beside one
# that changes). The unit of equality is then a cell, (status, item), not the
# item. Each item with such a tie carries a list of groups; a group is a set of
# statuses `ks` and a set of occasions `grp` whose cells share one parameter
# vector. A fully invariant item is the single group (all statuses, all
# occasions) and a free item one group per occasion, so the two existing cases
# are the extremes of this one; they stay on their own paths
# (`invariant_items`, the per-block update) and only an item tied in part
# carries groups, which is why no fit without such a tie changes.
#
# `means_only` (continuous items): the group shares its means and keeps one
# variance per occasion.

# Turn per-item tie requests into groups. `ties[[j]]` is NULL or a list of
# requests list(ks = statuses, occ = occasions, means_only = FALSE). Returns the
# groups (NULL entries for items without a partial tie) and the items that end
# up tied whole, which belong on the `invariant_items` path.
.status_groups_build <- function(ties, K, J, Bn) {
  groups <- vector("list", J)
  whole  <- integer(0)
  for (j in seq_len(J)) {
    req <- Filter(function(r) length(r$ks) && length(r$occ) > 1L, ties[[j]])
    if (!length(req)) next
    if (length(req) == 1L && !isTRUE(req[[1]]$means_only) &&
        setequal(req[[1]]$ks, seq_len(K)) && setequal(req[[1]]$occ, seq_len(Bn))) {
      whole <- c(whole, j)
      next
    }
    tied_at <- matrix(FALSE, K, Bn)
    out <- list()
    for (r in req) {
      ks <- sort(unique(as.integer(r$ks))); occ <- sort(unique(as.integer(r$occ)))
      if (any(tied_at[ks, occ]))
        stop(sprintf("Item %d: a status is tied over two different sets of occasions.", j),
             call. = FALSE)
      tied_at[ks, occ] <- TRUE
      out[[length(out) + 1L]] <- list(grp = occ, ks = ks,
                                      means_only = isTRUE(r$means_only))
    }
    for (b in seq_len(Bn)) {
      ks <- which(!tied_at[, b])
      if (length(ks)) out[[length(out) + 1L]] <- list(grp = b, ks = ks,
                                                      means_only = FALSE)
    }
    groups[[j]] <- out
  }
  list(groups = if (any(!vapply(groups, is.null, logical(1)))) groups,
       whole = whole)
}

# The groups of item j, whichever path it is on. A status whose cell is fixed
# (R/lta_fixed.R) holds no free parameter, so it leaves its group, and a group
# left with no status is dropped.
.blocks_item_groups <- function(mm, j) {
  sg <- mm$status_groups[[j]]
  K <- mm$n_components; Bn <- mm$n_blocks
  if (is.null(sg))
    sg <- if (j %in% mm$invariant_items)
      list(list(grp = seq_len(Bn), ks = seq_len(K), means_only = FALSE))
    else lapply(seq_len(Bn), function(b) list(grp = b, ks = seq_len(K),
                                              means_only = FALSE))
  fx <- mm$fixed_cells
  if (is.null(fx)) return(sg)
  sg <- lapply(sg, function(g) {
    g$ks <- g$ks[is.na(fx[[g$grp[1L]]][g$ks, j])]
    g
  })
  Filter(function(g) length(g$ks) > 0L, sg)
}

# Sets of statuses (classes) whose labels can be exchanged without changing
# the model: those tied over the same occasions on the same items. All K
# together when nothing is tied by status. Sorting classes by size happens
# within each set, never across, so a tie keeps naming the classes it was
# given (sort_model_classes(), R/wrapper.R; .sort_lta_statuses(), R/lta.R).
.blocks_exchangeable <- function(mm, K = mm$n_components) {
  sg <- mm$status_groups
  if (!length(sg)) return(list(seq_len(K)))
  sig <- vapply(seq_len(K), function(k) paste(unlist(lapply(seq_along(sg),
    function(j) vapply(sg[[j]], function(g)
      if (k %in% g$ks && length(g$grp) > 1L)
        paste0(j, ":", paste(g$grp, collapse = ","), if (isTRUE(g$means_only)) "m")
      else "", character(1)))), collapse = "|"), character(1))
  unname(split(seq_len(K), factor(sig, unique(sig))))
}

# The coordinates of a packed parameter vector when some classes are tied
# across occasions (fit_rmlca(invariant_classes =)). Every block is packed with
# all its items, as if nothing were tied (.qn_pack_items(), .step1_pack_sub());
# each coordinate is labelled with its item, class, part and position within
# its cell, and the coordinates of one tied cell at the occasions of its group
# are folded onto one: the occasion grp[1]'s. Tied cells hold identical values,
# so anything a packing reads off the values (a log-ratio's anchor
# category) is the same at each of those occasions and the fold is exact.
# `rep` maps the full vector onto the reduced one, `first` the reduced onto the
# full (pack = full[first], unpack = reduced[rep], scores and prior terms =
# sums over `rep`); `n_block` is each block's share of the full vector.
#
# Every packing the folding reads lays a cell's coordinates out class-fastest
# within each item (and within each category or threshold of a categorical
# item), which is what .blocks_cell_labels() writes down. A variance shared by
# every class has no class and is never folded. NULL where a block's family has
# no labels (a mixed block), and the caller then declines.
.blocks_cell_labels <- function(sub) {
  fam <- .step1_family(sub)
  K   <- sub$n_components
  run <- function(j, m, part) list(item = rep(j, K * m), class = rep(seq_len(K), m),
                                   pos = rep(seq_len(m), each = K),
                                   part = rep(part, K * m))
  bind <- function(xs) lapply(c(item = "item", class = "class", pos = "pos",
                                part = "part"), function(f)
    unlist(lapply(xs, `[[`, f), use.names = FALSE))
  switch(fam,
    bernoulli = , poisson = , gaussian_unit =
      bind(lapply(seq_len(.step1_n_items(sub)), run, m = 1L, part = "p")),
    gaussian_diag = {
      J <- .step1_n_items(sub)
      v <- if (isTRUE(sub$variances_equal))
        list(list(item = seq_len(J), class = rep(NA_integer_, J), pos = rep(1L, J),
                  part = rep("var", J)))
      else lapply(seq_len(J), run, m = 1L, part = "var")
      bind(c(lapply(seq_len(J), run, m = 1L, part = "mean"), v))
    },
    multinoulli = bind(lapply(seq_len(.step1_n_items(sub)), function(j)
      run(j, length(.multinoulli_item_cols(sub, j)) - 1L, "p"))),
    ordinal = bind(lapply(seq_along(sub$cats), function(j)
      run(j, length(.ordinal_item_cols(sub, j)) - 1L, "p"))),
    NULL)
}

.blocks_cell_map <- function(mm) {
  sg <- mm$status_groups
  if (!length(sg)) return(NULL)
  Bn   <- mm$n_blocks
  keys <- vector("list", Bn)
  for (b in seq_len(Bn)) {
    lab <- .blocks_cell_labels(mm$models[[b]])
    if (is.null(lab)) return(NULL)
    key <- paste0("b", b, ":", seq_along(lab$item))
    for (j in seq_len(mm$n_items)) for (g in .blocks_item_groups(mm, j)) {
      if (length(g$grp) < 2L || !b %in% g$grp) next
      hit <- lab$item == j & !is.na(lab$class) & lab$class %in% g$ks &
        (lab$part != "var" | !isTRUE(g$means_only))
      key[hit] <- paste("t", j, lab$class[hit], lab$part[hit], lab$pos[hit],
                        g$grp[1L])
    }
    keys[[b]] <- key
  }
  key <- unlist(keys)
  u   <- unique(key)
  list(rep = match(key, u), first = match(u, key), n_block = lengths(keys))
}

# The occasions a cell's prior term is centred on, per block's full
# coordinates: the occasion set of a group that ties the whole cell, an item
# held equal at every occasion included (its
# prior is one term on those occasions stacked, .em_blocks_family_log_prior()),
# NA for a free cell or a means-only tie (priced on its own occasion).
.blocks_cell_prior_sets <- function(mm) {
  lapply(seq_len(mm$n_blocks), function(b) {
    lab <- .blocks_cell_labels(mm$models[[b]])
    out <- rep(NA_character_, length(lab$item))
    for (j in seq_len(mm$n_items)) for (g in .blocks_item_groups(mm, j)) {
      if (length(g$grp) < 2L || isTRUE(g$means_only) || !b %in% g$grp) next
      out[lab$item == j & !is.na(lab$class) & lab$class %in% g$ks] <-
        paste(g$grp, collapse = ",")
    }
    out
  })
}

# Largest first within each exchangeable set; the sets keep their positions.
.order_within_sets <- function(size, sets) {
  ord <- seq_along(size)
  for (s in sets) ord[s] <- s[order(size[s], decreasing = TRUE)]
  ord
}

# Copy item j's parameters for statuses `ks` from `src` into `dst`.
.copy_cell_params <- function(dst, src, j, ks, which = c("pis", "means",
                                                         "covariances")) {
  cols <- .em_item_cols(src, j)
  for (nm in which)
    if (!is.null(src$parameters[[nm]]))
      dst$parameters[[nm]][ks, cols] <- src$parameters[[nm]][ks, cols, drop = FALSE]
  dst
}

# Put every tied cell on the constraint surface: occasion grp[1]'s values.
.project_status_groups <- function(mm) {
  sg <- mm$status_groups
  if (!length(sg)) return(mm)
  for (j in seq_along(sg)) for (g in sg[[j]]) {
    if (length(g$grp) < 2L) next
    which <- if (isTRUE(g$means_only)) "means" else c("pis", "means", "covariances")
    for (b in g$grp[-1L])
      mm$models[[b]] <- .copy_cell_params(mm$models[[b]], mm$models[[g$grp[1L]]],
                                          j, g$ks, which)
  }
  mm
}

# The tied cells' update, after the per-block update has set every free cell.
# A group sharing all its parameters is one update on its occasions stacked,
# with the prior carried once per occasion (the `prior_scale` rule of the whole-
# item path above), copied to its cells: exact, because every family's update
# separates by status. A means-only group is one conditional-maximisation step:
# the precision-weighted mean over its occasions given the variances the step
# started from, then each occasion's variance about that mean, under the same
# prior the per-block update uses (.blocks_gaussian_ecm(), the group version).
# The prior mass, as a multiple of alpha / K, of a cell pooled over occasions
# `grp`: one measurement equation per occasion, each spread over that
# occasion's real statuses (fit_lta(n_statuses = c(...)) pads to K), so
# sum(K / K_t); length(grp) when every occasion has all K statuses.
.status_prior_scale <- function(ps, grp, K)
  if (is.null(ps)) length(grp) else sum(K / ps[grp])

.blocks_status_mstep <- function(mm, X, resp, weights, old_models, ...) {
  J  <- mm$n_items
  K  <- mm$n_components
  resp_at <- function(b) if (is.list(resp)) resp[[b]] else resp
  cache <- list()
  stats <- list()
  for (j in seq_along(mm$status_groups)) for (g in mm$status_groups[[j]]) {
    if (length(g$grp) < 2L) next
    if (isTRUE(g$means_only)) {
      for (b in g$grp) if (is.null(stats[[as.character(b)]])) {
        Xb <- X[, .time_block_cols(b, J), drop = FALSE]
        R  <- resp_at(b)
        if (!is.null(weights)) R <- sweep(R, 1, weights, "*")
        stats[[as.character(b)]] <- c(.block_gaussian_stats(Xb, R),
                        list(s2 = .marginal_var(Xb, weights)))
      }
      ks <- g$ks
      num <- den <- numeric(length(ks))
      for (b in g$grp) {
        v <- old_models[[b]]$parameters$covariances[ks, j]
        st  <- stats[[as.character(b)]]
        num <- num + st$S1[ks, j] / v
        den <- den + st$n[ks, j] / v
      }
      mu <- num / den
      keep <- !is.finite(mu)
      mu[keep] <- mm$models[[g$grp[1L]]]$parameters$means[ks[keep], j]
      a_var <- .bayes_alpha(mm$models[[1L]], "variances") / K
      for (b in g$grp) {
        prior_obs <- a_var * .status_prior_scale(mm$prior_statuses, b, K)
        st <- stats[[as.character(b)]]
        ss <- st$S2[ks, j] - 2 * mu * st$S1[ks, j] + mu^2 * st$n[ks, j]
        mm$models[[b]]$parameters$means[ks, j] <- mu
        mm$models[[b]]$parameters$covariances[ks, j] <-
          pmax((ss + prior_obs * st$s2[j]) / (st$n[ks, j] + prior_obs), 1e-12)
      }
      next
    }
    key <- paste(g$grp, collapse = ",")
    if (is.null(cache[[key]])) {
      # The stacked occasions are the data's alone: built once per data, and
      # shared with the prior (.em_blocks_family_log_prior(), R/em_core.R).
      grp <- g$grp
      Xp <- .one_hot_memo("status_prior_stack", X, grp, J, function()
        .strip_block_prefix(do.call(rbind, lapply(grp, function(b)
          X[, .time_block_cols(b, J), drop = FALSE]))))
      Rp <- do.call(rbind, lapply(g$grp, resp_at))
      wp <- if (is.null(weights)) NULL else rep(weights, length(g$grp))
      cache[[key]] <- m_step(mm$models[[g$grp[1L]]], Xp, Rp, weights = wp,
                             prior_scale = .status_prior_scale(mm$prior_statuses,
                                                               g$grp, K),
                             n_stack = length(g$grp), ...)
    }
    for (b in g$grp)
      mm$models[[b]] <- .copy_cell_params(mm$models[[b]], cache[[key]], j, g$ks)
  }
  mm
}

#' @exportS3Method
log_likelihood.blocks <- function(model_state, X, ...) {
  J <- model_state$n_items
  log_eps <- matrix(0, nrow = nrow(X), ncol = model_state$n_components)
  sl <- .block_slices(X, J, model_state$n_blocks)
  for (b in seq_len(model_state$n_blocks))
    log_eps <- log_eps + log_likelihood(model_state$models[[b]], sl$raw[[b]])
  log_eps
}

# Each block's columns of the data, as cut (`raw`, what the likelihood reads)
# and with the block prefix taken off the names (`stripped`, what the update
# reads). Functions of the data alone, so cut once per data (.one_hot_memo(),
# R/categorical.R): cut afresh at every step each slice was a new matrix, and
# every table a block's family keeps per data (its one-hot coding, its
# count indicators) then had to compare it cell by cell to know it again.
.block_slices <- function(X, J, Bn)
  .one_hot_memo("block_slices", X, J, Bn, function() {
    raw <- lapply(seq_len(Bn), function(b)
      X[, .time_block_cols(b, J), drop = FALSE])
    list(raw = raw, stripped = lapply(raw, .strip_block_prefix))
  })

# ------------------------------------------------------------------------------
# Flat view for the L-BFGS refinement in em_core.R
# ------------------------------------------------------------------------------
#
# refine_lbfgs() works on one wide K x (J*n_blocks) parameter matrix. These two
# helpers translate between that view and the per-block sub-models, and build
# the `col_map` that ties columns held equal across blocks to a single free
# parameter. Returns NULL for any sub-model the refinement does not support, in
# which case refine_lbfgs() leaves the fit as EM produced it.
.refine_time_block_view <- function(mm) {
  if (!inherits(mm, "blocks")) return(NULL)
  # `col_map` can tie two stacked columns to one free column, which is exactly
  # an item held equal across blocks. A parameter held equal is a constraint on
  # part of a column and has no expression here, so such a model is left as EM
  # produced it (and EM therefore runs to the tight stopping rule).
  if (length(mm$invariant_params)) return(NULL)
  # A tie on part of a column (some statuses of an item) has none either.
  if (length(mm$status_groups)) return(NULL)

  sub1 <- mm$models[[1]]
  if (!class(sub1)[1] %in% .refine_supported) return(NULL)
  # Polytomous items would need a per-category column map; they are outside the
  # refinement whitelist anyway, so this only guards against future additions.
  if (!is.null(sub1$max_val)) return(NULL)

  J   <- mm$n_items
  Bn  <- mm$n_blocks
  inv <- mm$invariant_items

  col_map   <- integer(J * Bn)
  next_id   <- 0L
  shared_id <- integer(J)
  for (j in inv) { next_id <- next_id + 1L; shared_id[j] <- next_id }
  for (b in seq_len(Bn)) for (j in seq_len(J)) {
    pos <- (b - 1L) * J + j
    if (j %in% inv) col_map[pos] <- shared_id[j]
    else { next_id <- next_id + 1L; col_map[pos] <- next_id }
  }

  flat <- sub1
  flat$parameters <- list()
  for (nm in c("pis", "means", "covariances")) {
    if (!is.null(sub1$parameters[[nm]]))
      flat$parameters[[nm]] <- do.call(
        cbind, lapply(mm$models, function(s) s$parameters[[nm]]))
  }

  list(mm = flat, col_map = col_map)
}

# Write a wide K x (J*n_blocks) refined parameter set back into the sub-models.
.refine_time_block_write <- function(mm, refined) {
  J <- mm$n_items
  for (b in seq_len(mm$n_blocks)) {
    cols <- .time_block_cols(b, J)
    for (nm in names(refined))
      mm$models[[b]]$parameters[[nm]] <- refined[[nm]][, cols, drop = FALSE]
  }
  mm
}

#' @exportS3Method
n_parameters.blocks <- function(model_state, ...) {
  J  <- model_state$n_items
  Bn <- model_state$n_blocks

  # Parameter-wise invariance: count each parameter matrix once if it is shared
  # across the blocks and B times if it is not. The per-matrix sizes come from
  # the sub-model, so an across-class variance constraint inside a block is
  # already reflected in the `covariances` count.
  inv_p <- model_state$invariant_params
  if (length(inv_p)) {
    sub <- model_state$models[[1]]
    K   <- model_state$n_components
    sizes <- c(means = length(sub$parameters$means),
               covariances = if (isTRUE(sub$variances_equal))
                 length(sub$parameters$covariances) / K
               else length(sub$parameters$covariances))
    sizes <- sizes[!is.na(sizes) & sizes > 0]
    return(sum(vapply(names(sizes), function(nm)
      sizes[[nm]] * (if (nm %in% inv_p) 1L else Bn), numeric(1))))
  }

  # Per-item invariance: each item costs its own parameter count once if held
  # equal across blocks, Bn times otherwise. A flat sub-model costs the same
  # per item everywhere, so this reduces to the old average-based formula
  # (`per_item * (n_inv + (J - n_inv) * Bn)`) -- asserted as a regression guard
  # in test-group-lca.R. A `nested` (mixed-measurement) sub-model does not: a
  # multinoulli item costs more than a Bernoulli one, so the per-item vector
  # below is required to get a partially-invariant mixed model right.
  inv     <- model_state$invariant_items
  is_inv  <- seq_len(J) %in% inv
  per_item <- .per_item_nparams(model_state$models[[1]], J)
  cost <- per_item * ifelse(is_inv, 1L, model_state$n_blocks)
  # An item tied for some statuses only: each group costs one status's share
  # per status it holds; a means-only group keeps a variance per occasion.
  # Fixed cells (R/lta_fixed.R, binary items): one parameter per status in
  # each group of free cells.
  if (!is.null(model_state$fixed_cells))
    return(sum(vapply(seq_len(J), function(j) sum(vapply(
      .blocks_item_groups(model_state, j), function(g) length(g$ks),
      numeric(1))) * per_item[j] / model_state$n_components, numeric(1))))
  sg <- model_state$status_groups
  for (j in seq_along(sg)) if (!is.null(sg[[j]])) {
    per_status <- per_item[j] / model_state$n_components
    cost[j] <- sum(vapply(sg[[j]], function(g)
      if (isTRUE(g$means_only)) length(g$ks) * (1 + length(g$grp))
      else length(g$ks) * per_status, numeric(1)))
  }
  sum(cost)
}

# Parameter count per item of a sub-model covering J items: one number
# repeated J times for a flat sub-model, or -- for a `nested` (mixed-
# measurement) sub-model -- each item's own sub-model's per-item count,
# placed at that item's position in the global 1:J item range (see
# .item_submodel_map() for why the ranges are consecutive and how they are
# found).
.per_item_nparams <- function(sub, J) {
  # Ragged: an ordinal item's cost is K*(cats[j]-1), not a shared average --
  # items with different category counts (a 3/3/2 block) cost differently.
  if (inherits(sub, c("ordinal", "ordinal_nan")))
    return(sub$n_components * (sub$cats - 1L))
  # A nominal item is ragged the same way: a two-category item in a block whose
  # widest item has four costs K, not 3K.
  if (inherits(sub, c("multinoulli", "multinoulli_nan")))
    return(sub$n_components * (.multinoulli_cats(sub) - 1L))
  if (!inherits(sub, "nested")) return(rep(n_parameters(sub) / J, J))

  out    <- numeric(J)
  offset <- 0L
  for (name in names(sub$models)) {
    n_j <- sub$columns_per_model[[name]]
    out[(offset + 1L):(offset + n_j)] <- .per_item_nparams(sub$models[[name]], n_j)
    offset <- offset + n_j
  }
  out
}
