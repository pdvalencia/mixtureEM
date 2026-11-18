# ==============================================================================
# The constraint table: fixed values and equalities on item parameters
# ==============================================================================
#
# `fit_mixture(constraints = )` takes a data frame whose rows name item
# parameters the way measurement_estimates() reports them (`parameter`, `item`,
# `category`, `class`, optionally `block`) plus `value`, a fixed number, or
# `label`, shared by the rows held equal. It is how a confirmatory latent class
# model is written: Goodman's (1975) all-nothing model fixes one class at 0 on
# every item and another at 1, a known profile fixes a class at its values, and
# parallel items hold one class's probabilities equal to each other.
#
# The table is turned once into a mask per parameter matrix (`fixed`, the value
# or NA, and `tie`, an integer group or NA, both the shape of the matrix) and
# kept on the emission as `mm$constraints`. Every place that touches the item
# parameters reads that one object:
#
#   * the M-step pools a tie's sufficient statistics and overwrites the fixed
#     cells (.constraints_pool(), .constraints_mstep_gaussian());
#   * init_params() sets the fixed cells and levels the ties, so they hold
#     from the first E-step of every start (.constraints_enforce());
#   * the packing behind the Newton finish, the information matrix and the
#     step-3 corrections gives a fixed cell no coordinate and a tie one
#     (.constraints_slots(), .constraints_pack(), .constraints_unpack()), and
#     the analytic scores and prior gradient are summed onto the same
#     coordinates (.constraints_collapse());
#   * n_parameters() counts the coordinates;
#   * the log-prior leaves a fixed cell out.
#
# The prior rule was decided by measurement (DECISIONS, "0.8-10: the constraint
# table's shape and its prior rule"). A fixed cell is not estimated, so it is
# not smoothed: its prior term is a constant, and at 0 or 1 it is log 0, so it
# is dropped. A tied cell keeps one prior term per class, so the pooled update
# adds every member's pseudo-counts to the pooled data.
#
# Covered so far: binary items (`bernoulli`, `bernoulli_nan`), continuous
# items (`gaussian_diag`, `gaussian_diag_nan`) and polytomous items
# (`multinoulli`, `multinoulli_nan`; see the section at the end). Every other
# family, and the composite models (blocks, nested, groups), are refused by
# name until their slice of the work lands.

# The parameters a row may name, per family, each with the slot in
# `parameters` that holds it, in the order measurement_estimates() reports
# them.
.constraints_params <- list(
  bernoulli     = c(probability = "pis"),
  gaussian_diag = c(mean = "means", variance = "covariances"),
  multinoulli   = c(probability = "pis"),
  # A latent profile model with residual covariances (R/sn_constraints.R).
  structured_normal = c(mean = "alpha", variance = "theta",
                        covariance = "theta_cov", loading = "lambda"))

.constraints_family <- function(mm) {
  if (inherits(mm, "cat_assoc")) return("cat_assoc")
  fam <- sub("_nan$", "", class(mm)[1])
  # The structured-normal emission only on the latent profile route; the
  # growth models take their own `fix`.
  # A factor mixture (R/factor_mixture.R) is the same emission with loadings.
  if (fam == "structured_normal" && !.is_lpa_cov(mm) && !.is_fmm(mm))
    return(NA_character_)
  if (fam %in% names(.constraints_params)) fam else NA_character_
}

# Check the user's table and return it normalised: every column present, the
# types fixed, one row per cell. `item_names` are the indicator columns in
# fitting order, `K` the number of classes.
.constraints_validate <- function(constraints, item_names, K, mm) {
  if (!is.data.frame(constraints))
    stop("`constraints` must be a data frame with one row per constrained ",
         "parameter: columns `parameter`, `item`, `class`, and `value` (a fixed ",
         "number) or `label` (rows sharing a label are held equal).",
         call. = FALSE)
  fam <- .constraints_family(mm)
  if (is.na(fam))
    stop("`constraints` covers binary, continuous and nominal polytomous ",
         "items so far; this measurement model is none of them. Fixed values ",
         "and equalities on ordinal and count items are on the way.",
         call. = FALSE)
  need <- c("parameter", "item", "class")
  miss <- setdiff(need, names(constraints))
  if (length(miss))
    stop(sprintf("`constraints` is missing the column%s %s.",
                 if (length(miss) > 1L) "s" else "",
                 paste0("`", miss, "`", collapse = ", ")), call. = FALSE)
  if (!nrow(constraints))
    stop("`constraints` has no rows.", call. = FALSE)
  n <- nrow(constraints)
  col <- function(nm, default) if (nm %in% names(constraints))
    constraints[[nm]] else rep(default, n)
  cn <- data.frame(
    block     = as.character(col("block", NA_character_)),
    parameter = as.character(constraints$parameter),
    item      = as.character(constraints$item),
    category  = suppressWarnings(as.integer(col("category", NA_integer_))),
    class     = suppressWarnings(as.integer(constraints$class)),
    value     = suppressWarnings(as.numeric(col("value", NA_real_))),
    label     = as.character(col("label", NA_character_)),
    group     = as.character(col("group", NA_character_)),
    stringsAsFactors = FALSE)
  # Linked categorical items (R/categorical_associations.R) read their own rows.
  if (inherits(mm, "cat_assoc")) return(cn)
  if (any(!is.na(cn$group)) && is.null(mm$fmm$groups))
    stop("`constraints` names a `group`, but this model has no groups; a ",
         "`group` column belongs to a factor mixture fitted with `group =`.",
         call. = FALSE)
  # On a factor mixture a row with no class, or on a kind of parameter the
  # classes share, stands for every class (.fmm_cons_expand()).
  if (.is_fmm(mm)) cn <- .fmm_cons_expand(cn, mm, K)

  if (any(!is.na(cn$block)))
    stop("`constraints` names a `block`, but this model has no blocks.",
         call. = FALSE)
  allowed <- names(.constraints_params[[fam]])
  bad <- setdiff(unique(cn$parameter), allowed)
  if (length(bad))
    stop(sprintf(paste0("`constraints` names the parameter%s %s; %s items ",
                        "have %s."),
                 if (length(bad) > 1L) "s" else "",
                 paste0("\"", bad, "\"", collapse = ", "),
                 switch(fam, bernoulli = "binary", multinoulli = "polytomous",
                        "continuous"),
                 switch(fam,
                   bernoulli = "only \"probability\" (the probability of a 1)",
                   multinoulli = "only \"probability\" (one per category)",
                   structured_normal = if (.is_fmm(mm))
                     paste0("\"loading\", \"mean\" (an intercept) and ",
                            "\"variance\" (a residual variance)") else
                     paste0("\"mean\", \"variance\" and ",
                            "\"covariance\" (a freed pair)"),
                   "\"mean\" and \"variance\"")), call. = FALSE)
  bad <- setdiff(unique(cn$item[cn$parameter != "covariance"]), item_names)
  if (length(bad))
    stop(sprintf("`constraints` names %s, which %s not among the indicators (%s).",
                 paste0("\"", bad, "\"", collapse = ", "),
                 if (length(bad) > 1L) "are" else "is",
                 paste(item_names, collapse = ", ")), call. = FALSE)
  if (anyNA(cn$class) || any(cn$class < 1L | cn$class > K))
    stop(sprintf("Every `class` in `constraints` must be a class number from 1 to %d.",
                 K), call. = FALSE)
  if (fam != "multinoulli" && any(!is.na(cn$category)))
    stop(if (fam == "bernoulli")
      "A binary item has one probability per class, the probability of a 1, " else
      "A continuous item has one mean and one variance per class, ",
      "so `category` must be NA for it.", call. = FALSE)
  has_v <- !is.na(cn$value); has_l <- !is.na(cn$label) & nzchar(cn$label)
  if (fam == "multinoulli") .constraints_validate_cat(cn, has_v, has_l, mm,
                                                     item_names)
  if (any(has_v & has_l))
    stop("A row of `constraints` holds a `value` or a `label`, not both: a ",
         "fixed parameter is equal to anything tied to it already.",
         call. = FALSE)
  if (any(!has_v & !has_l))
    stop("Every row of `constraints` needs a `value` (to fix the parameter) or ",
         "a `label` (to hold it equal to the other rows with that label).",
         call. = FALSE)
  cn$label[!has_l] <- NA_character_
  if (any(cn$parameter == "probability" & has_v & (cn$value < 0 | cn$value > 1)))
    stop("A fixed probability must lie between 0 and 1.", call. = FALSE)
  # A residual variance beside random effects or factors may be fixed at
  # zero, the remedy for one estimated below it (.sn_theta_negative_message()):
  # Lambda Psi Lambda' keeps Sigma positive definite. Without them Sigma is
  # diagonal and a zero would make it singular.
  zero_ok <- fam == "structured_normal" && length(mm$r_cols) > 0L
  if (any(cn$parameter == "variance" & has_v &
          !(cn$value > 0 | (zero_ok & cn$value == 0))))
    stop(if (zero_ok) "A fixed variance must be zero or positive." else
      "A fixed variance must be positive.", call. = FALSE)
  if (fam == "structured_normal") .sn_cons_validate(cn, item_names, mm)
  if (any(cn$parameter == "variance") && isTRUE(mm$variances_equal))
    stop("`constraints` fixes or ties class variances, but `variances_equal` ",
         "already holds every item's variance equal across the classes. Set ",
         "`variances_equal = FALSE` and say in the table which variances are ",
         "equal.", call. = FALSE)
  # A pair is one parameter whichever way round it is written.
  it_key <- cn$item
  if (fam == "structured_normal" && any(cn$parameter == "covariance")) {
    cv <- cn$parameter == "covariance"
    it_key[cv] <- vapply(cn$item[cv], .sn_cons_pair, 1L, items = item_names,
                         pairs = mm$theta_pairs)
  }
  key <- paste(cn$parameter, it_key, cn$category, cn$class)
  if (anyDuplicated(key))
    stop("`constraints` names the same parameter more than once: ",
         paste(unique(key[duplicated(key)]), collapse = "; "), call. = FALSE)
  mixed <- tapply(cn$parameter[has_l], cn$label[has_l],
                  function(p) length(unique(p)) > 1L)
  if (any(mixed))
    stop("A `label` ties parameters of one kind only; ",
         paste0("\"", names(mixed)[mixed], "\"", collapse = ", "),
         " mixes kinds.", call. = FALSE)
  cn
}

# The masks the engine reads, from a validated table: one grid per parameter
# matrix of the family, constrained or not, each with `fixed` (value or NA),
# `tie` (group id or NA) and `label` (the user's label, "fixed", or NA), all
# K x J, plus the coordinate map `slot` (.constraints_slots()). Under
# `variances_equal` each item's variance column is one tie with no label, so
# the constrained packing and count reproduce the unconstrained ones there.
.constraints_build <- function(cn, item_names, K, mm) {
  if (inherits(mm, "cat_assoc")) return(.ca_cons_build(cn, item_names, K, mm))
  if (.constraints_family(mm) == "multinoulli")
    return(.constraints_build_cat(cn, item_names, K, mm))
  if (.constraints_family(mm) == "structured_normal")
    return(.sn_cons_build(cn, item_names, K, mm))
  J    <- length(item_names)
  pars <- .constraints_params[[.constraints_family(mm)]]
  out  <- list()
  for (par in names(pars)) {
    rows  <- cn[cn$parameter == par, , drop = FALSE]
    fixed <- matrix(NA_real_, K, J, dimnames = list(NULL, item_names))
    lab   <- matrix(NA_character_, K, J, dimnames = list(NULL, item_names))
    idx   <- cbind(rows$class, match(rows$item, item_names))
    fixed[idx] <- rows$value
    lab[idx]   <- ifelse(is.na(rows$value), rows$label, "fixed")
    tie <- matrix(NA_integer_, K, J)
    tl  <- !is.na(lab) & lab != "fixed"
    tie[tl] <- match(lab[tl], unique(lab[tl]))
    if (par == "variance" && isTRUE(mm$variances_equal))
      tie[] <- col(tie)
    g <- list(fixed = fixed, tie = tie, label = lab)
    g$slot   <- .constraints_slots(g)
    g$n_slot <- max(c(0L, g$slot), na.rm = TRUE)
    out[[pars[[par]]]] <- g
  }
  list(table = cn, grids = out)
}

# The coordinate each cell occupies in a packed vector, walking the matrix
# column by column (class fastest, the order every packer uses): NA for a fixed
# cell, one shared number for every cell of a tie, numbered by first
# appearance. The same pattern as .sn_psi_slots() (R/structured_normal.R).
.constraints_slots <- function(g) {
  key <- ifelse(is.na(g$tie), paste0("c", seq_along(g$tie)),
                paste0("t", g$tie))
  key[!is.na(g$fixed)] <- NA_character_
  ok <- !is.na(key)
  slot <- rep(NA_integer_, length(key))
  slot[ok] <- match(key[ok], unique(key[ok]))
  matrix(slot, nrow(g$tie), ncol(g$tie))
}

# Attach the table to a freshly built emission. Called once per fit, before
# the search.
.constraints_attach <- function(mm, constraints, X, K) {
  if (is.null(constraints)) return(mm)
  if (inherits(mm, c("blocks", "nested")))
    stop("`constraints` is not available yet on a model with several blocks ",
         "of items (mixed measurement, groups, occasions).", call. = FALSE)
  item_names <- colnames(X) %||% paste0("Item_", seq_len(ncol(X)))
  # A polytomous table names categories, so the item's category count is
  # settled here, as init_params.multinoulli() would settle it.
  if (identical(.constraints_family(mm), "multinoulli")) {
    if (is.null(mm$cats))
      mm$cats <- if (!is.null(mm$max_val)) rep(as.integer(mm$max_val), ncol(X))
                 else .observed_cats(X)
    mm$max_val <- max(c(mm$max_val, mm$cats))
  }
  cn <- .constraints_validate(constraints, item_names, K, mm)
  mm$constraints <- .constraints_build(cn, item_names, K, mm)
  if (inherits(mm, "cat_assoc"))
    mm <- .ca_apply_map(mm, mm$constraints$lab, mm$constraints$fix)
  mm
}

# Put a state on the constraint surface: fixed cells at their values, every
# tie's cells at their average. A random start draws every cell; this is what
# makes it a start of the constrained model.
.constraints_enforce <- function(mm) {
  cs <- mm$constraints
  if (is.null(cs)) return(mm)
  for (nm in names(cs$grids)) {
    g <- cs$grids[[nm]]
    P <- mm$parameters[[nm]]
    if (is.null(P)) next
    ok <- !is.na(g$tie)
    if (any(ok)) P[ok] <- stats::ave(P[ok], g$tie[ok])
    f <- !is.na(g$fixed)
    P[f] <- g$fixed[f]
    mm$parameters[[nm]] <- P
  }
  mm
}

# A constrained closed-form update: `num` and `den` are the K x J numerator and
# denominator of the unconstrained update (data plus pseudo-counts), and a
# tie's estimate is the ratio of their sums over its cells. A fixed cell takes
# its value. Free cells are num / den as before.
.constraints_pool <- function(num, den, g) {
  P <- num / den
  if (!all(is.na(g$tie))) {
    ok <- !is.na(g$tie)
    P[ok] <- (rowsum(num[ok], g$tie[ok]) / rowsum(den[ok], g$tie[ok]))[
      as.character(g$tie[ok]), 1]
  }
  f <- !is.na(g$fixed)
  P[f] <- g$fixed[f]
  P
}

# The constrained M-step of a diagonal Gaussian, from the K x J sufficient
# statistics n (weight), S1 (sum of x) and S2 (sum of x^2) of each class and
# item's observed cells. Conditional maximisation (Meng & Rubin's ECM, as
# R/blocks_constraints.R): the means given the current variances `v`, then the
# variances given those means. A tied mean is the precision-weighted pooled
# mean, sum(S1 / v) / sum(n / v), because a class that measures the item more
# sharply says more about the shared value; a tied variance pools the sums of
# squares about each class's own mean with every member's pseudo-counts, which
# under `variances_equal` is .pool_variances_over_classes()'s update. Each half
# is the exact constrained maximiser given the other, so EM stays monotone.
.constraints_mstep_gaussian <- function(n, S1, S2, v, prior_obs, s2, cs) {
  K  <- nrow(n)
  gm <- cs$grids$means; gv <- cs$grids$covariances
  mu <- S1 / n
  mu[n <= 0] <- 0
  w  <- 1 / pmax(v, 1e-300)
  tm <- !is.na(gm$tie)
  if (any(tm))
    mu[tm] <- (rowsum((S1 * w)[tm], gm$tie[tm]) / rowsum((n * w)[tm], gm$tie[tm]))[
      as.character(gm$tie[tm]), 1]
  fm <- !is.na(gm$fixed)
  mu[fm] <- gm$fixed[fm]
  ss  <- pmax(S2 - 2 * mu * S1 + mu^2 * n, 0)
  num <- ss + prior_obs * rep(s2, each = K)
  den <- n + prior_obs
  # An item and class with no observed cell and no prior: the data say nothing,
  # and the unconstrained update's fallback is the item's marginal variance.
  out <- .constraints_pool(num, den, gv)
  empty <- !is.finite(out)
  if (any(empty)) out[empty] <- rep(s2, each = K)[empty]
  list(means = mu, covariances = pmax(out, 1e-12))
}

# The sufficient statistics that update takes, over each column's observed
# cells, from responsibilities already multiplied by any case weights.
.constraints_gaussian_stats <- function(X, resp) {
  M  <- (!is.na(X)) * 1
  X0 <- X; X0[is.na(X0)] <- 0
  list(n = crossprod(resp, M), S1 = crossprod(resp, X0),
       S2 = crossprod(resp, X0 * X0))
}

# Pack a constrained K x J matrix `P` (already on the packing's scale, e.g.
# logits) into one number per coordinate, and back. Tied cells hold one value,
# so any member's will do; unpack writes the fixed values as they are and
# passes the free coordinates through `back`, the packing's inverse transform.
.constraints_pack <- function(P, g) {
  ok <- !is.na(g$slot)
  v  <- numeric(g$n_slot)
  v[g$slot[ok]] <- P[ok]
  v
}
.constraints_unpack <- function(v, g, P, back) {
  ok <- !is.na(g$slot)
  P[ok] <- back(v[g$slot[ok]])
  f <- !is.na(g$fixed)
  P[f] <- g$fixed[f]
  P
}

# Sum the per-cell columns of a score matrix (n x K*J, class fastest) onto the
# packed coordinates, dropping the fixed cells. A vector is treated as one row.
.constraints_collapse <- function(S, g) {
  vec <- is.null(dim(S))
  if (vec) S <- matrix(S, nrow = 1L)
  ok <- !is.na(g$slot)
  out <- t(rowsum(t(S[, ok, drop = FALSE]), g$slot[ok], reorder = TRUE))
  dimnames(out) <- NULL
  if (vec) as.vector(out) else out
}

# The item each packed coordinate belongs to (the first cell of a tie's).
.constraints_slot_items <- function(g) {
  jj <- col(g$slot)
  ok <- !is.na(g$slot)
  as.vector(jj[ok][match(seq_len(g$n_slot), g$slot[ok])])
}

# The constrained emission's grids for the packers (R/step3_variance.R,
# R/qn_pack.R), or NULL. A tie may span items, so the constrained packing is
# defined over all of them at once; a subset is what a `blocks` model asks
# for, and those are refused a constraint table when it is attached.
.constraints_pack_grids <- function(emis, items) {
  gs <- emis$constraints$grids
  if (is.null(gs)) return(NULL)
  nj <- ncol(gs[[1L]]$slot) %/% (emis$max_val %||% 1L)
  if (!identical(as.integer(items), seq_len(nj)))
    stop("A constrained measurement model is packed over all its items at ",
         "once.", call. = FALSE)
  gs
}

# measurement_estimates()'s `constrained` column for one flat emission's rows
# (class fastest within each item, the parameter matrices in reporting order):
# "fixed", the tie's label, or NA. `n_rows` caps it, since
# measurement_summary() shows a continuous item's means alone.
.constraints_row_labels <- function(mm, n_rows) {
  if (inherits(mm, "cat_assoc")) return(.ca_cons_row_labels(mm, n_rows))
  if (.is_fmm(mm)) return(.fmm_row_labels(mm, n_rows))
  out <- rep(NA_character_, n_rows)
  lab <- unlist(lapply(mm$constraints$grids, function(g)
    as.vector(if (is.null(mm$max_val)) g$label else
      g$label[, .multinoulli_real_cols(mm), drop = FALSE])), use.names = FALSE)
  k <- seq_len(min(n_rows, length(lab)))
  out[k] <- lab[k]
  out
}

# ------------------------------------------------------------------------------
# Polytomous items (`multinoulli`, `multinoulli_nan`)
# ------------------------------------------------------------------------------
#
# A polytomous item's probabilities in a class sum to 1, so its parameters are
# not free cell by cell, and the table works on the item's vector instead:
#
#   * a row with `category` set and a `value` fixes that category's
#     probability; the item's other categories in that class share 1 minus
#     the fixed ones, in proportion to their data and pseudo-counts. The fixed
#     category's pseudo-counts go with it (DECISIONS, the prior rule).
#   * a row with `category` NA and a `label` holds the item's whole vector
#     equal across the classes (or items) with that label. One category alone
#     cannot be tied: the others would then have to share an unknown
#     remainder, which has no closed-form update.
#
# Each item and class (or tie of them) is one group: its free categories carry
# log-ratios against the most probable of them, as .qn_lr_pack() does, so one
# group with r free categories has r - 1 coordinates. The same layout serves
# the finish and the step-3 packing, so the two cannot drift.

# The groups of a constrained polytomous emission, from its grid: one entry
# per item and class not covered by a tie, plus one per tie, each with its
# classes, item, own-category columns, free and fixed positions and the mass
# the fixed categories take. Items in their fitting order, groups in class
# order within an item.
.constraints_cat_groups <- function(emis) {
  g <- emis$constraints$grids$pis
  K <- emis$n_components
  out <- list()
  for (j in seq_along(.multinoulli_cats(emis))) {
    cols <- .multinoulli_item_cols(emis, j)
    seen <- integer(0)
    for (k in seq_len(K)) {
      if (k %in% seen) next
      t  <- g$tie[k, cols[1L]]
      ks <- if (is.na(t)) k else which(g$tie[, cols[1L]] == t)
      seen <- c(seen, ks)
      fx <- !is.na(g$fixed[k, cols])
      out[[length(out) + 1L]] <- list(
        classes = ks, item = j, cols = cols, free = which(!fx),
        fixed = which(fx), fvals = g$fixed[k, cols[fx]],
        mass = 1 - sum(g$fixed[k, cols[fx]]))
    }
  }
  out
}

# Number of free coordinates of the constrained polytomous emission.
.constraints_cat_n <- function(emis)
  sum(vapply(.constraints_cat_groups(emis), function(gr)
    max(length(gr$free) - 1L, 0L), 1L))

# The constrained M-step of a polytomous item block: `num` is the K x cols
# matrix of data counts plus pseudo-counts the unconstrained update divides.
.constraints_mstep_cat <- function(emis, num) {
  P <- emis$parameters$pis
  for (gr in .constraints_cat_groups(emis)) {
    cnt <- colSums(num[gr$classes, gr$cols, drop = FALSE])
    p <- numeric(length(gr$cols))
    p[gr$fixed] <- gr$fvals
    if (length(gr$free)) {
      f <- cnt[gr$free]
      p[gr$free] <- if (sum(f) > 0) gr$mass * f / sum(f) else
        gr$mass / length(gr$free)
    }
    P[gr$classes, gr$cols] <- rep(p, each = length(gr$classes))
  }
  P
}

# Pack: per group, its free categories as log-ratios against the most
# probable of them in the state `emis` (its first class). Unpack reads the
# reference off `base`, the state the packed vector was read from, as
# .qn_lr_unpack() reads its anchors.
.constraints_cat_ref <- function(P, gr)
  gr$free[which.max(P[gr$classes[1L], gr$cols[gr$free]])]

.constraints_pack_cat <- function(emis) {
  P <- pmax(emis$parameters$pis, 1e-12)
  unlist(lapply(.constraints_cat_groups(emis), function(gr) {
    if (length(gr$free) < 2L) return(numeric(0))
    r <- .constraints_cat_ref(P, gr)
    o <- setdiff(gr$free, r)
    log(P[gr$classes[1L], gr$cols[o]] / P[gr$classes[1L], gr$cols[r]])
  }), use.names = FALSE)
}

.constraints_unpack_cat <- function(emis, par) {
  P  <- emis$parameters$pis
  P0 <- pmax(P, 1e-12)
  at <- 0L
  for (gr in .constraints_cat_groups(emis)) {
    p <- numeric(length(gr$cols))
    p[gr$fixed] <- gr$fvals
    if (length(gr$free) == 1L) p[gr$free] <- gr$mass
    if (length(gr$free) >= 2L) {
      r <- .constraints_cat_ref(P0, gr)
      o <- setdiff(gr$free, r)
      eta <- numeric(length(gr$cols))
      eta[o] <- par[at + seq_along(o)]
      at <- at + length(o)
      e <- exp(eta[gr$free] - max(eta[gr$free]))
      p[gr$free] <- gr$mass * e / sum(e)
    }
    P[gr$classes, gr$cols] <- rep(p, each = length(gr$classes))
  }
  emis$parameters$pis <- P
  emis
}

# The analytic scores (n x coordinates) and the prior's gradient and diagonal
# curvature in that layout. With q the free categories' share of the free
# mass, the log-likelihood of a case answering free category x moves by
# 1[x = c] - q_c in coordinate c, and a case answering a fixed category does
# not move; the prior's (a/K) sum_free m_c log p_c moves by A (m_c - q_c M)
# with M the free categories' marginal mass. A tie sums its classes.
.constraints_cat_scores <- function(emis, Xo, R) {
  P <- emis$parameters$pis
  cols <- list(); item <- integer(0)
  for (gr in .constraints_cat_groups(emis)) {
    if (length(gr$free) < 2L) next
    r <- .constraints_cat_ref(pmax(P, 1e-12), gr)
    o <- setdiff(gr$free, r)
    obs <- rowSums(Xo[, gr$cols[gr$free], drop = FALSE])
    for (c in o) {
      s <- 0
      for (k in gr$classes)
        s <- s + R[, k] * (Xo[, gr$cols[c]] - obs * P[k, gr$cols[c]] / gr$mass)
      cols[[length(cols) + 1L]] <- s
    }
    item <- c(item, rep(gr$item, length(o)))
  }
  S <- if (length(cols)) do.call(cbind, cols) else matrix(0, nrow(R), 0)
  list(S = S, item = item, part = rep("p", length(item)))
}

.constraints_cat_prior_gh <- function(emis, m, A) {
  P <- emis$parameters$pis
  g <- h <- numeric(0); item <- integer(0)
  for (gr in .constraints_cat_groups(emis)) {
    if (length(gr$free) < 2L) next
    r <- .constraints_cat_ref(pmax(P, 1e-12), gr)
    o <- setdiff(gr$free, r)
    Mf <- sum(m[gr$cols[gr$free]])
    for (c in o) {
      q <- P[gr$classes, gr$cols[c]] / gr$mass
      g <- c(g, sum(A * (m[gr$cols[c]] - q * Mf)))
      h <- c(h, sum(-A * Mf * q * (1 - q)))
    }
    item <- c(item, rep(gr$item, length(o)))
  }
  list(g = g, h = h, item = item, part = rep("p", length(item)))
}

# The table's polytomous rules (see the section head): a value names a
# category, a label names a whole vector, an item and class is not both fixed
# and tied, a tie stays within one item, and the fixed categories leave the
# others something to share.
.constraints_validate_cat <- function(cn, has_v, has_l, mm, item_names) {
  cats <- mm$cats
  j <- match(cn$item, item_names)
  if (any(has_v & is.na(cn$category)))
    stop("A fixed value on a polytomous item names its `category`.",
         call. = FALSE)
  if (any(has_l & !is.na(cn$category)))
    stop("A tie on a polytomous item holds its whole vector of category ",
         "probabilities equal: give the label with `category = NA`. One ",
         "category alone cannot be tied, since the others would then share ",
         "an unknown remainder.", call. = FALSE)
  if (any(!is.na(cn$category) & (cn$category < 1L | cn$category > cats[j])))
    stop("A `category` in `constraints` is outside its item's categories.",
         call. = FALSE)
  if (any(has_l)) {
    span <- tapply(cn$item[has_l], cn$label[has_l], function(i) length(unique(i)))
    if (any(span > 1L))
      stop("A tie on polytomous items holds one item's vector equal across ",
           "classes; it cannot span items.", call. = FALSE)
  }
  key <- paste(cn$item, cn$class)
  if (any(key[has_v] %in% key[has_l]))
    stop("An item and class is either tied or has fixed categories, not both.",
         call. = FALSE)
  for (k in unique(key[has_v])) {
    r <- has_v & key == k
    s <- sum(cn$value[r])
    nfree <- cats[j[r][1L]] - sum(r)
    if (s > 1 + 1e-12 || (nfree > 0 && s >= 1 - 1e-12) ||
        (nfree == 0 && abs(s - 1) > 1e-12))
      stop(sprintf(paste0("The fixed categories of %s in class %d %s."),
                   cn$item[r][1L], cn$class[r][1L],
                   if (nfree > 0) "leave nothing for its other categories" else
                     "must sum to 1"), call. = FALSE)
  }
  invisible(NULL)
}

# The polytomous grid: K x (items x max_val) cells, a vector tie's label on
# each of its categories with one tie id per category.
.constraints_build_cat <- function(cn, item_names, K, mm) {
  M <- mm$max_val
  ncols <- length(item_names) * M
  fixed <- matrix(NA_real_, K, ncols)
  lab   <- matrix(NA_character_, K, ncols)
  key   <- matrix(NA_character_, K, ncols)
  for (i in seq_len(nrow(cn))) {
    j <- match(cn$item[i], item_names)
    if (!is.na(cn$value[i])) {
      c0 <- (j - 1L) * M + cn$category[i]
      fixed[cn$class[i], c0] <- cn$value[i]
      lab[cn$class[i], c0]   <- "fixed"
    } else {
      cs <- .multinoulli_item_cols(mm, j)
      lab[cn$class[i], cs] <- cn$label[i]
      key[cn$class[i], cs] <- paste(cn$label[i], seq_along(cs))
    }
  }
  tie <- matrix(NA_integer_, K, ncols)
  tl  <- !is.na(key)
  tie[tl] <- match(key[tl], unique(key[tl]))
  g <- list(fixed = fixed, tie = tie, label = lab)
  g$slot <- .constraints_slots(g)
  g$n_slot <- max(c(0L, g$slot), na.rm = TRUE)
  list(table = cn, grids = list(pis = g))
}
