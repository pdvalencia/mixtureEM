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
# Covered so far: binary items (`bernoulli`, `bernoulli_nan`) and continuous
# items with class-specific variances (`gaussian_diag`, `gaussian_diag_nan`).
# Every other family, and the composite models (blocks, nested, groups), are
# refused by name until their slice of the work lands.

# The parameters a row may name, per family, each with the slot in
# `parameters` that holds it, in the order measurement_estimates() reports
# them.
.constraints_params <- list(
  bernoulli     = c(probability = "pis"),
  gaussian_diag = c(mean = "means", variance = "covariances"))

.constraints_family <- function(mm) {
  fam <- sub("_nan$", "", class(mm)[1])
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
    stop("`constraints` covers binary and continuous items so far; this ",
         "measurement model is neither. Fixed values and equalities on ",
         "polytomous, ordinal and count items are on the way.", call. = FALSE)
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
    stringsAsFactors = FALSE)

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
                 if (fam == "bernoulli") "binary" else "continuous",
                 if (fam == "bernoulli")
                   "only \"probability\" (the probability of a 1)" else
                   "\"mean\" and \"variance\""), call. = FALSE)
  bad <- setdiff(unique(cn$item), item_names)
  if (length(bad))
    stop(sprintf("`constraints` names %s, which %s not among the indicators (%s).",
                 paste0("\"", bad, "\"", collapse = ", "),
                 if (length(bad) > 1L) "are" else "is",
                 paste(item_names, collapse = ", ")), call. = FALSE)
  if (anyNA(cn$class) || any(cn$class < 1L | cn$class > K))
    stop(sprintf("Every `class` in `constraints` must be a class number from 1 to %d.",
                 K), call. = FALSE)
  if (any(!is.na(cn$category)))
    stop(if (fam == "bernoulli")
      "A binary item has one probability per class, the probability of a 1, " else
      "A continuous item has one mean and one variance per class, ",
      "so `category` must be NA for it.", call. = FALSE)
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
  if (any(cn$parameter == "probability" & has_v & (cn$value < 0 | cn$value > 1)))
    stop("A fixed probability must lie between 0 and 1.", call. = FALSE)
  if (any(cn$parameter == "variance" & has_v & !(cn$value > 0)))
    stop("A fixed variance must be positive.", call. = FALSE)
  if (any(cn$parameter == "variance") && isTRUE(mm$variances_equal))
    stop("`constraints` fixes or ties class variances, but `variances_equal` ",
         "already holds every item's variance equal across the classes. Set ",
         "`variances_equal = FALSE` and say in the table which variances are ",
         "equal.", call. = FALSE)
  key <- paste(cn$parameter, cn$item, cn$category, cn$class)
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
.constraints_attach <- function(mm, constraints, item_names, K) {
  if (is.null(constraints)) return(mm)
  if (inherits(mm, c("blocks", "nested")))
    stop("`constraints` is not available yet on a model with several blocks ",
         "of items (mixed measurement, groups, occasions).", call. = FALSE)
  cn <- .constraints_validate(constraints, item_names, K, mm)
  mm$constraints <- .constraints_build(cn, item_names, K, mm)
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
  if (!identical(as.integer(items), seq_len(ncol(gs[[1L]]$slot))))
    stop("A constrained measurement model is packed over all its items at ",
         "once.", call. = FALSE)
  gs
}

# measurement_estimates()'s `constrained` column for one flat emission's rows
# (class fastest within each item, the parameter matrices in reporting order):
# "fixed", the tie's label, or NA. `n_rows` caps it, since
# measurement_summary() shows a continuous item's means alone.
.constraints_row_labels <- function(mm, n_rows) {
  out <- rep(NA_character_, n_rows)
  lab <- unlist(lapply(mm$constraints$grids, function(g) as.vector(g$label)),
                use.names = FALSE)
  k <- seq_len(min(n_rows, length(lab)))
  out[k] <- lab[k]
  out
}
