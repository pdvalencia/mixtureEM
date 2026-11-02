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
#     cells (.constraints_pool());
#   * init_params() sets the fixed cells, so they hold from the first E-step of
#     every start (.constraints_enforce());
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
# Covered so far: binary items (`bernoulli`, `bernoulli_nan`). Every other
# family, and the composite models (blocks, nested, groups), are refused by
# name until their slice of the work lands.

.constraints_families <- c("bernoulli", "bernoulli_nan")

# The parameter a row may name, per family, with the slot in `parameters`
# that holds it.
.constraints_params <- list(probability = "pis")

# Check the user's table and return it normalised: every column present, the
# types fixed, one row per cell. `item_names` are the indicator columns in
# fitting order, `K` the number of classes.
.constraints_validate <- function(constraints, item_names, K, family) {
  if (!is.data.frame(constraints))
    stop("`constraints` must be a data frame with one row per constrained ",
         "parameter: columns `parameter`, `item`, `class`, and `value` (a fixed ",
         "number) or `label` (rows sharing a label are held equal).",
         call. = FALSE)
  if (!family %in% .constraints_families)
    stop("`constraints` covers binary items so far; this measurement model ",
         "is not binary. Fixed values and equalities on continuous and ",
         "polytomous items are on the way.", call. = FALSE)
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
  bad <- setdiff(unique(cn$parameter), names(.constraints_params))
  if (length(bad))
    stop(sprintf(paste0("`constraints` names the parameter%s %s; binary items ",
                        "have only \"probability\" (the probability of a 1)."),
                 if (length(bad) > 1L) "s" else "",
                 paste0("\"", bad, "\"", collapse = ", ")), call. = FALSE)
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
    stop("A binary item has one probability per class, the probability of a ",
         "1, so `category` must be NA for it.", call. = FALSE)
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

# The masks the engine reads, from a validated table: one entry per
# constrained parameter matrix, each with `fixed` (value or NA), `tie` (group
# id or NA) and `label` (the user's label, "fixed", or NA), all K x J, plus the
# coordinate map `slot` (.constraints_slots()).
.constraints_build <- function(cn, item_names, K) {
  J   <- length(item_names)
  out <- list()
  for (par in unique(cn$parameter)) {
    rows  <- cn[cn$parameter == par, , drop = FALSE]
    fixed <- matrix(NA_real_, K, J, dimnames = list(NULL, item_names))
    lab   <- matrix(NA_character_, K, J, dimnames = list(NULL, item_names))
    idx   <- cbind(rows$class, match(rows$item, item_names))
    fixed[idx] <- rows$value
    lab[idx]   <- ifelse(is.na(rows$value), rows$label, "fixed")
    tie <- matrix(NA_integer_, K, J)
    tl  <- !is.na(lab) & lab != "fixed"
    tie[tl] <- match(lab[tl], unique(lab[tl]))
    g <- list(fixed = fixed, tie = tie, label = lab)
    g$slot   <- .constraints_slots(g)
    g$n_slot <- max(c(0L, g$slot), na.rm = TRUE)
    out[[.constraints_params[[par]]]] <- g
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
  cn <- .constraints_validate(constraints, item_names, K, class(mm)[1])
  mm$constraints <- .constraints_build(cn, item_names, K)
  mm
}

# Overwrite the fixed cells of every constrained matrix with their values.
.constraints_enforce <- function(mm) {
  cs <- mm$constraints
  if (is.null(cs)) return(mm)
  for (nm in names(cs$grids)) {
    g <- cs$grids[[nm]]
    f <- !is.na(g$fixed)
    if (any(f) && !is.null(mm$parameters[[nm]]))
      mm$parameters[[nm]][f] <- g$fixed[f]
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

# Pack a constrained K x J matrix `P` (already on the packing's scale, e.g.
# logits) into one number per coordinate, and back. Tied cells hold one value,
# so any member's will do; unpack writes `fixed` through `back`, the inverse
# transform's image of the fixed values.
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

# measurement_estimates()'s `constrained` column for one flat emission's rows
# (class fastest within each item): "fixed", the tie's label, or NA.
.constraints_row_labels <- function(mm, n_rows) {
  out <- rep(NA_character_, n_rows)
  g <- mm$constraints$grids$pis
  if (!is.null(g)) out[seq_along(g$label)] <- as.vector(g$label)
  out
}

# Is this fit constrained?
.is_constrained <- function(fit) !is.null(fit$mm$constraints)
