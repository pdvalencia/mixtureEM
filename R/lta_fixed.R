# ==============================================================================
# Fixed values on a latent transition model's items
# ==============================================================================
#
# `fit_lta(constraints = )` rows with a `value` fix one status's probability of
# a 1 on one binary item, at one occasion (`block`) or at every occasion
# (`block` NA). It is how two of the classic confirmatory latent Markov models
# are written (Langeheine & van de Pol, 2002): a random-response status whose
# every answer is a coin toss (0.5), and the partially latent mover-stayer
# model, whose stayers are statuses that answer without error (1 and 0) and
# that `forbidden_transitions` keeps from moving.
#
# The values are kept on the occasion emission as `mm$fixed_cells`, one K x J
# matrix per occasion (the value or NA), and every reader goes through two
# helpers:
#
#   * .blocks_fixed_enforce() writes the values after every start and every
#     M-step. Binary cells are separable -- each (status, item) cell's update
#     reads its own expected counts and pseudo-counts only -- so overwriting
#     after the ordinary update is the constrained update, exactly;
#   * .blocks_item_groups() (R/time_blocks.R) leaves a fixed status out of
#     the groups of free cells. The packed vector behind the Newton finish,
#     the scores, the standard errors, the prior and the parameter count all
#     walk those groups, so a fixed cell has no coordinate, no score, no
#     prior term (R/constraints.R: a fixed cell is not estimated, so it is not
#     smoothed) and costs no parameter.
#
# A status held equal across occasions (`measurement_invariance = "full"`, an
# invariant item, a status tie) is one parameter at all those occasions, so it
# is fixed at every one of them with one value or at none.

# Split a constraint table into its tie rows (`label`) and its fixed rows
# (`value`). Either part is NULL when absent.
.lta_split_constraints <- function(cn) {
  if (!is.data.frame(cn) || !nrow(cn) || !"value" %in% names(cn))
    return(list(ties = cn, fixed = NULL))
  v <- suppressWarnings(as.numeric(cn$value))
  has_v <- !is.na(v)
  if (!any(has_v)) return(list(ties = cn, fixed = NULL))
  lab <- if ("label" %in% names(cn)) as.character(cn$label) else
    rep(NA_character_, nrow(cn))
  if (any(has_v & !is.na(lab) & nzchar(lab)))
    stop("A row of `constraints` holds a `value` or a `label`, not both: a ",
         "fixed probability is already equal to anything tied to it.",
         call. = FALSE)
  list(ties = if (any(!has_v)) cn[!has_v, , drop = FALSE],
       fixed = cn[has_v, , drop = FALSE])
}

# The fixed rows as one K x J matrix per occasion (value or NA).
.lta_fixed_cells <- function(cn, item_names, K, Tn, time_labels, measurement,
                             w = .tie_words("status")) {
  if (!(is.character(measurement) && length(measurement) == 1L &&
        measurement %in% c("binary", "bernoulli")))
    stop("Fixed values (`value`) in `constraints` cover binary items so far; ",
         "fixed probabilities on polytomous, ordinal or continuous items of a ",
         w$model, " are not available yet.", call. = FALSE)
  miss <- setdiff(c("item", "class"), names(cn))
  if (length(miss))
    stop(sprintf("A fixed value in `constraints` needs the column%s %s.",
                 if (length(miss) > 1L) "s" else "",
                 paste0("`", miss, "`", collapse = ", ")), call. = FALSE)
  if ("parameter" %in% names(cn)) {
    par <- as.character(cn$parameter)
    if (any(!is.na(par) & par != "probability"))
      stop("A binary item's fixed value is its `parameter = \"probability\"` ",
           "(the probability of a 1).", call. = FALSE)
  }
  J <- length(item_names)
  value <- as.numeric(cn$value)
  if (any(value < 0 | value > 1))
    stop("A fixed probability must lie between 0 and 1.", call. = FALSE)
  j <- if (is.numeric(cn$item)) as.integer(cn$item) else
    match(as.character(cn$item), item_names)
  if (anyNA(j) || any(j < 1L | j > J))
    stop("`item` must name an item of one occasion (e.g. \"", item_names[1],
         "\"), by name or position.", call. = FALSE)
  k <- suppressWarnings(as.integer(cn$class))
  if (anyNA(k) || any(k < 1L | k > K))
    stop(sprintf("`class` must be a %s number between 1 and %d.", w$unit, K),
         call. = FALSE)
  blk <- if ("block" %in% names(cn)) cn$block else rep(NA, nrow(cn))
  out <- replicate(Tn, matrix(NA_real_, K, J), simplify = FALSE)
  for (i in seq_len(nrow(cn))) {
    occ <- if (is.na(blk[i])) seq_len(Tn) else {
      b <- if (is.numeric(blk[i])) as.integer(blk[i]) else
        match(as.character(blk[i]), time_labels)
      if (is.na(b)) b <- suppressWarnings(as.integer(as.character(blk[i])))
      if (is.na(b) || b < 1L || b > Tn)
        stop(sprintf("`block` must name an occasion (1 to %d or its label), or be NA for every occasion.",
                     Tn), call. = FALSE)
      b
    }
    for (t in occ) {
      if (!is.na(out[[t]][k[i], j[i]]))
        stop(sprintf("`constraints` fixes item %s, %s %d at occasion %d twice.",
                     item_names[j[i]], w$unit, k[i], t), call. = FALSE)
      out[[t]][k[i], j[i]] <- value[i]
    }
  }
  out
}

# A cell held equal over several occasions is one parameter there, so it is
# fixed at all of them with one value or at none. `spec` carries the
# resolved `invariant_items` and `status_groups`.
.lta_fixed_check_groups <- function(fixed, spec, item_names, K, Tn,
                                    w = .tie_words("status")) {
  mm0 <- list(status_groups = spec$status_groups,
              invariant_items = spec$invariant_items,
              n_components = K, n_blocks = Tn)
  for (j in seq_along(item_names)) for (g in .blocks_item_groups(mm0, j)) {
    if (length(g$grp) < 2L) next
    for (k in g$ks) {
      v <- vapply(g$grp, function(t) fixed[[t]][k, j], numeric(1))
      if (length(unique(v)) > 1L)
        stop(sprintf(paste0(
          "Item %s, %s %d is held equal across occasions %s, so it is fixed ",
          "at all of them with one value or at none. Give `block = NA` to ",
          "fix it everywhere, or free it with `measurement_invariance`."),
          item_names[j], w$unit, k, paste(g$grp, collapse = ", ")),
          call. = FALSE)
    }
  }
  invisible(TRUE)
}

# Write the fixed values into every occasion's item table.
.blocks_fixed_enforce <- function(mm) {
  fx <- mm$fixed_cells
  if (is.null(fx)) return(mm)
  for (b in seq_along(fx)) {
    f <- !is.na(fx[[b]])
    if (!any(f)) next
    P <- mm$models[[b]]$parameters$pis
    if (is.null(P)) next
    P[f] <- fx[[b]][f]
    mm$models[[b]]$parameters$pis <- P
  }
  mm
}

# The print line: how many status-item cells are fixed, and in which statuses.
.lta_fixed_line <- function(fixed) {
  any_f <- Reduce(`|`, lapply(fixed, function(m) !is.na(m)))
  n  <- sum(any_f)
  ks <- which(rowSums(any_f) > 0L)
  sprintf("%d status-item cell%s set by `constraints` (status%s %s)", n,
          if (n == 1L) "" else "s", if (length(ks) > 1L) "es" else "",
          paste(ks, collapse = ", "))
}

# The distinct tie labels of a constraint table (rows with a `value` have none).
.lta_tie_labels <- function(cn) {
  if (!is.data.frame(cn) || !"label" %in% names(cn)) return(character(0))
  l <- as.character(cn$label)
  unique(l[!is.na(l) & nzchar(l)])
}
