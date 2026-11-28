# ==============================================================================
# Longitudinal data preparation
# ==============================================================================
#
# Both longitudinal models in this package see the same internal layout: an
# n x (J * T) matrix in TIME-MAJOR order, i.e. all J items of time 1, then all J
# items of time 2, and so on. Repeated-measures LCA consumes it as one long row
# of indicators partitioned into per-time blocks; latent transition analysis
# slices one time block at a time and hands each to an ordinary measurement
# model. Everything downstream assumes this order, so all reshaping happens here.

# Build the canonical "item@time" column labels used throughout the longitudinal
# summaries and plots.
.longitudinal_colnames <- function(item_names, time_labels) {
  as.vector(vapply(time_labels,
                   function(tt) paste0(item_names, "@", tt),
                   character(length(item_names))))
}

# Validate and reshape user input into the canonical time-major matrix.
#
# `indicators` may be
#   * a wide matrix / data frame with J * T columns (see `layout`),
#   * a 3-dimensional array with dimensions n x J x T, or
#   * a long data frame, in which case `id` and `time` must be supplied and
#     every remaining selected column is treated as an item.
#
# `layout` describes how the columns of a wide matrix are ordered:
#   "time_major" - t1i1, t1i2, ..., t2i1, t2i2, ...  (blocks of items per time)
#   "item_major" - i1t1, i1t2, ..., i2t1, i2t2, ...  (blocks of times per item)
#
# Returns the canonical matrix plus the metadata every caller needs: item and
# time labels, and a logical n x T matrix flagging waves where a case has no
# observed item at all (complete wave attrition), which is what makes the FIML
# path explicit rather than incidental.
.prepare_longitudinal <- function(indicators, times = NULL, items = NULL,
                                  layout = c("time_major", "item_major"),
                                  id = NULL, time = NULL,
                                  item_names = NULL, time_labels = NULL) {
  layout <- match.arg(layout)

  # ---- 3-d array input -------------------------------------------------------
  if (!is.null(dim(indicators)) && length(dim(indicators)) == 3L) {
    d <- dim(indicators)
    n <- d[1]; J <- d[2]; Tn <- d[3]
    X <- matrix(indicators, nrow = n, ncol = J * Tn)  # column-major: j fastest
    if (is.null(item_names))
      item_names <- dimnames(indicators)[[2]] %||% paste0("Item", seq_len(J))
    if (is.null(time_labels))
      time_labels <- dimnames(indicators)[[3]] %||% paste0("T", seq_len(Tn))

  # ---- long data frame input -------------------------------------------------
  } else if (!is.null(id) || !is.null(time)) {
    if (is.null(id) || is.null(time))
      stop("Long-format input requires both `id` and `time`.", call. = FALSE)
    df <- as.data.frame(indicators)
    reserved <- character(0)
    if (length(id) == 1L && is.character(id)) {
      reserved <- c(reserved, id);   id   <- df[[id]]
    }
    if (length(time) == 1L && is.character(time)) {
      reserved <- c(reserved, time); time <- df[[time]]
    }
    if (length(id) != nrow(df) || length(time) != nrow(df))
      stop("`id` and `time` must have one entry per row of `indicators`.",
           call. = FALSE)

    item_cols <- if (!is.null(items)) items else setdiff(names(df), reserved)
    if (is.character(item_cols)) {
      miss <- setdiff(item_cols, names(df))
      if (length(miss))
        stop("Unknown item column(s): ", paste(miss, collapse = ", "),
             call. = FALSE)
    }
    item_mat <- data.matrix(df[, item_cols, drop = FALSE])

    ids   <- unique(id)
    tvals <- sort(unique(time))
    n <- length(ids); J <- ncol(item_mat); Tn <- length(tvals)

    X <- matrix(NA_real_, nrow = n, ncol = J * Tn)
    row_of  <- match(id, ids)
    time_of <- match(time, tvals)
    for (t in seq_len(Tn)) {
      sel <- which(time_of == t)
      if (length(sel))
        X[row_of[sel], ((t - 1) * J + 1):(t * J)] <- item_mat[sel, , drop = FALSE]
    }
    if (is.null(item_names))  item_names  <- colnames(item_mat)
    if (is.null(time_labels)) time_labels <- as.character(tvals)

  # ---- wide matrix input -----------------------------------------------------
  } else {
    X <- if (is.data.frame(indicators)) data.matrix(indicators) else
      as.matrix(indicators)
    if (is.null(times))
      stop("`times` must be given for wide-format input.", call. = FALSE)
    Tn <- as.integer(times)
    if (is.na(Tn) || Tn < 2L)
      stop("`times` must be an integer >= 2.", call. = FALSE)
    if (ncol(X) %% Tn != 0L)
      stop(sprintf(
        "The number of indicator columns (%d) is not a multiple of times (%d).",
        ncol(X), Tn), call. = FALSE)
    J <- ncol(X) %/% Tn

    orig_names <- colnames(X)
    if (layout == "item_major") {
      # i1t1, i1t2, ..., i2t1, ... -> reorder into time-major blocks
      idx <- as.vector(sapply(seq_len(Tn),
                              function(t) seq(t, by = Tn, length.out = J)))
      X <- X[, idx, drop = FALSE]
      if (!is.null(orig_names)) orig_names <- orig_names[idx]
    }
    if (is.null(item_names)) {
      raw <- if (!is.null(orig_names)) orig_names[seq_len(J)] else
        paste0("Item", seq_len(J))
      raw2 <- if (!is.null(orig_names)) orig_names[J + seq_len(J)]
      item_names <- .strip_occasion_marker(raw, raw2)
    }
    if (is.null(time_labels)) time_labels <- paste0("T", seq_len(Tn))
  }

  if (length(item_names) != J)
    stop("`item_names` must have one entry per item.", call. = FALSE)
  if (length(time_labels) != Tn)
    stop("`time_labels` must have one entry per time point.", call. = FALSE)

  storage.mode(X) <- "double"
  colnames(X) <- .longitudinal_colnames(item_names, time_labels)

  # Waves with no observed item at all. These contribute a flat likelihood at
  # that occasion and are carried through by FIML rather than deleted.
  wave_missing <- matrix(FALSE, nrow = nrow(X), ncol = Tn)
  for (t in seq_len(Tn)) {
    block <- X[, ((t - 1) * J + 1):(t * J), drop = FALSE]
    wave_missing[, t] <- rowSums(!is.na(block)) == 0L
  }

  list(
    X            = X,
    n_items      = J,
    n_times      = Tn,
    item_names   = item_names,
    time_labels  = time_labels,
    wave_missing = wave_missing,
    any_missing  = anyNA(X)
  )
}

# Column positions of the t-th time block in the canonical layout.
.time_block_cols <- function(t, n_items) {
  ((t - 1L) * n_items + 1L):(t * n_items)
}

# Put two-level binary indicators on the 0/1 scale the Bernoulli emission
# requires, deciding the level set ONCE PER ITEM over every block.
#
# `.recode_binary()` (R/wrapper.R) does the same job column by column, which is
# right for a cross-sectional matrix and wrong here: the same item appears once
# per occasion, and a per-column decision would map a level differently at t1
# and t2 whenever one occasion happens to observe only one of the two levels.
# With thresholds held equal across time that silently compares different
# response spaces, so the level set is pooled over the blocks first and the
# mapping becomes a property of the item.
#
# Blocks are occasions in the longitudinal models and groups in the
# multiple-group one; both use the same layout, so `n_blocks` covers both.
.recode_binary_blocks <- function(X, n_items, n_blocks) {
  nms <- colnames(X)
  map <- list()
  for (j in seq_len(n_items)) {
    cols <- j + (seq_len(n_blocks) - 1L) * n_items
    v    <- as.vector(X[, cols, drop = FALSE])
    obs  <- v[!is.na(v)]
    if (!length(obs)) next
    vals <- sort(unique(obs))
    if (length(vals) != 2L || all(vals == c(0, 1))) next

    X[, cols] <- matrix(as.numeric(X[, cols, drop = FALSE] == vals[2L]),
                        nrow(X), length(cols))
    # Column labels carry a block marker -- "item@T1" here, "G1.item" on the
    # group path -- and the message should name the item, not one of its
    # occasions.
    nm <- if (is.null(nms)) paste0("column ", j)
          else sub("^G[0-9]+\\.", "", sub("@.*$", "", nms[cols[1L]]))
    map[[nm]] <- vals
  }

  if (length(map)) {
    pairs <- vapply(names(map), function(nm)
      sprintf("%s (%s -> 0, %s -> 1)", nm, format(map[[nm]][1L]),
              format(map[[nm]][2L])), character(1))
    message("Recoded binary indicators to 0/1: ", paste(pairs, collapse = "; "),
            ". Reported probabilities are of the value shown as 1. ",
            "The mapping is decided once per item across all occasions, so an ",
            "occasion that observed only one level is coded consistently with ",
            "the others.")
  }
  list(X = X, map = map)
}

# Drop the occasion marker the first occasion's column names carry, so that
# "drug_t1" and "drug_t2" both display as "drug". A separator is required,
# otherwise "item1" would be stripped down to nothing; the marker may be any
# short label ("_t1", "_v1", ".wave1") or bare ("_1"), after the item name or
# before it ("t1_drug"). A rule counts only when every item carries the
# marker and the second occasion's names, stripped of the matching "2"
# marker, give the same item names: "t1_i1 t1_i2 t1_i3" is read as items
# "i1 i2 i3", never as "t1, t1_i2, t1_i3" (the trailing "_i1" of the first
# item looks like a marker on its own). Otherwise the names are kept whole.
.strip_occasion_marker <- function(raw, raw2 = NULL) {
  ok <- function(x) !anyNA(x) && all(nzchar(x)) && !any(duplicated(x))
  try_rule <- function(p1, p2) {
    if (!all(grepl(p1, raw))) return(NULL)
    out <- sub(p1, "", raw)
    if (!is.null(raw2)) {
      if (!all(grepl(p2, raw2)) || !identical(out, sub(p2, "", raw2)))
        return(NULL)
    }
    if (ok(out)) out else NULL
  }
  try_rule("[._ -][A-Za-z]{0,4}0*1$", "[._ -][A-Za-z]{0,4}0*2$") %||%
    try_rule("^[A-Za-z]{0,4}0*1[._ -]", "^[A-Za-z]{0,4}0*2[._ -]") %||%
    raw
}

# A mixed occasion block given the way fit_mixture() takes one, a named list
# mapping each measurement type to the items it covers (by name or by
# position within one occasion), turned into the descriptor the longitudinal
# engine reads: one sub-block per type over consecutive columns. The items of
# each occasion must already come in that order, type by type, so no column
# moves and a fit's items stay in the order of the user's data (which
# predict() and holdout_fit() read new data in). A list already in descriptor
# form (each entry a list with `model` and `n_columns`) is returned as it is.
.occasion_measurement <- function(measurement, item_names) {
  if (!is.list(measurement) ||
      all(vapply(measurement, function(m) is.list(m) && !is.null(m$model),
                 logical(1))))
    return(measurement)
  if (is.null(names(measurement)) || any(names(measurement) == ""))
    stop("A mixed `measurement` must be a named list whose names are ",
         "measurement types (e.g. \"binary\", \"continuous\").", call. = FALSE)
  J <- length(item_names)
  pos <- function(sel) {
    idx <- if (is.character(sel)) match(sel, item_names) else
      suppressWarnings(as.integer(sel))
    if (anyNA(idx) || any(idx < 1L | idx > J))
      stop("A mixed `measurement` names the items of one occasion, by name (",
           paste(utils::head(item_names, 4L), collapse = ", "),
           if (J > 4L) ", ..." else "", ") or by position, 1 to ", J, ".",
           call. = FALSE)
    idx
  }
  sel <- lapply(measurement, pos)
  ord <- unlist(sel, use.names = FALSE)
  if (anyDuplicated(ord))
    stop("An item was assigned to more than one measurement type.",
         call. = FALSE)
  if (length(ord) != J)
    stop("Every item must be assigned a measurement type; unassigned: ",
         paste(item_names[setdiff(seq_len(J), ord)], collapse = ", "), ".",
         call. = FALSE)
  if (!identical(ord, seq_len(J)))
    stop("In a mixed `measurement`, list the types in the order their items ",
         "come within each occasion, each type's items next to each other ",
         "(e.g. list(binary = 1:3, continuous = 4:5)); reorder the columns ",
         "of every occasion so that they do.", call. = FALSE)
  stats::setNames(lapply(seq_along(sel), function(i)
    list(model = names(measurement)[i], n_columns = length(sel[[i]]))),
    make.unique(names(measurement), sep = "_"))
}
