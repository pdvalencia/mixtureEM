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
# items (`gaussian_diag`, `gaussian_diag_nan`), polytomous items
# (`multinoulli`, `multinoulli_nan`; see the section at the end) and count
# items (`poisson`, `poisson_nan`, `negbin`, `negbin_nan`: a tied rate pools
# its classes' counts, R/poisson.R; `zip`, `zip_nan` with their structural-zero
# probability as well, each pooled the same way within the M-step's inner
# E-step). Every other family, and the composite
# models (blocks, nested, groups), are refused by name until their slice of
# the work lands.

# The parameters a row may name, per family, each with the slot in
# `parameters` that holds it, in the order measurement_estimates() reports
# them.
.constraints_params <- list(
  bernoulli     = c(probability = "pis"),
  gaussian_diag = c(mean = "means", variance = "covariances"),
  multinoulli   = c(probability = "pis", threshold = "tau"),
  # Count items: a class's rate, the mean count. A negative binomial item's
  # overdispersion is shared by the classes already and takes no rows.
  # Ordinal items: category probabilities as for a nominal item, or the
  # cumulative thresholds (R/ordinal_constraints.R).
  ordinal       = c(probability = "pis", threshold = "tau"),
  poisson       = c(rate = "rates"),
  negbin        = c(rate = "rates"),
  # A zero-inflated count: the rate of its at-risk part and the probability
  # that a case is a structural zero.
  zip           = c(rate = "rates", inflation = "inflation"),
  # A latent profile model with residual covariances (R/sn_constraints.R).
  structured_normal = c(mean = "alpha", variance = "theta",
                        covariance = "theta_cov", loading = "lambda"))

.constraints_family <- function(mm) {
  if (inherits(mm, "cat_assoc")) return("cat_assoc")
  fam <- sub("_nan$", "", class(mm)[1])
  # The structured-normal emission on the latent profile route, a factor
  # mixture (R/factor_mixture.R, the same emission with loadings), and a
  # growth mixture whose `fix` names growth means or residual variances
  # (.gmm_split_fix(), R/gmm.R), which marks the emission with its growth
  # factors' names.
  if (fam == "structured_normal" && !.is_lpa_cov(mm) && !.is_fmm(mm) &&
      is.null(mm$growth_factor_names))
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
    stop("`constraints` covers binary, continuous, categorical and count ",
         "items (Poisson, negative binomial and zero-inflated Poisson); this ",
         "measurement model is none of them.", call. = FALSE)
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
    mirror    = .constraints_mirror_col(col("mirror", FALSE)),
    stringsAsFactors = FALSE)
  # Linked categorical items (R/categorical_associations.R) read their own rows.
  if (inherits(mm, "cat_assoc")) return(cn)
  if (any(!is.na(cn$group)) && is.null(mm$fmm$groups))
    stop("`constraints` names a `group`, but this model has no groups; a ",
         "`group` column belongs to a model fitted with `group =`.",
         call. = FALSE)
  if (any(cn$parameter == "prevalence"))
    stop("A `prevalence` row fixes a class's size in one group, so it needs ",
         "a multiple-group fit (`group =`).", call. = FALSE)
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
                        ordinal = "polytomous", poisson = , negbin = , zip = "count",
                        "continuous"),
                 switch(fam,
                   bernoulli = "only \"probability\" (the probability of a 1)",
                   multinoulli = , ordinal = paste0("\"probability\" (one per category) and ",
                                    "\"threshold\" (one per cut)"),
                   poisson = , negbin = "only \"rate\" (a class's mean count)",
                   zip = paste0("\"rate\" (the mean count of its at-risk part) ",
                                "and \"inflation\" (the probability of a ",
                                "structural zero)"),
                   structured_normal = if (.is_fmm(mm))
                     paste0("\"loading\", \"mean\" (an intercept) and ",
                            "\"variance\" (a residual variance)") else
                     paste0("\"mean\", \"variance\" and ",
                            "\"covariance\" (a freed pair)"),
                   "\"mean\" and \"variance\"")), call. = FALSE)
  # A growth mixture's means are its growth factors' (.gmm_split_fix()).
  gn <- mm$growth_factor_names
  if (!is.null(gn)) {
    bad <- setdiff(unique(cn$item[cn$parameter == "mean"]), gn)
    if (length(bad))
      stop(sprintf("`fix` names the growth factor%s %s; this model has %s.",
                   if (length(bad) > 1L) "s" else "",
                   paste0("\"", bad, "\"", collapse = ", "),
                   paste(gn, collapse = ", ")), call. = FALSE)
  }
  bad <- setdiff(unique(cn$item[cn$parameter != "covariance" &
                                  !(cn$parameter == "mean" & !is.null(gn))]),
                 item_names)
  if (length(bad))
    stop(sprintf("`constraints` names %s, which %s not among the indicators (%s).",
                 paste0("\"", bad, "\"", collapse = ", "),
                 if (length(bad) > 1L) "are" else "is",
                 paste(item_names, collapse = ", ")), call. = FALSE)
  if (anyNA(cn$class) || any(cn$class < 1L | cn$class > K))
    stop(sprintf("Every `class` in `constraints` must be a class number from 1 to %d.",
                 K), call. = FALSE)
  if (!fam %in% c("multinoulli", "ordinal") && any(!is.na(cn$category)))
    stop(switch(fam,
      bernoulli = "A binary item has one probability per class, the probability of a 1, ",
      poisson = , negbin = "A count item has one rate per class, ",
      zip = "A zero-inflated item has one rate and one inflation per class, ",
      "A continuous item has one mean and one variance per class, "),
      "so `category` must be NA for it.", call. = FALSE)
  has_v <- !is.na(cn$value); has_l <- !is.na(cn$label) & nzchar(cn$label)
  if (fam %in% c("multinoulli", "ordinal")) {
    pr <- cn$parameter == "probability"
    .constraints_validate_cat(cn[pr, , drop = FALSE], has_v[pr], has_l[pr],
                              mm, item_names)
  }
  if (fam %in% c("multinoulli", "ordinal")) .oc_validate(cn, item_names, mm)
  if (any(has_v & has_l))
    stop("A row of `constraints` holds a `value` or a `label`, not both: a ",
         "fixed parameter is equal to anything tied to it already.",
         call. = FALSE)
  if (any(!has_v & !has_l))
    stop("Every row of `constraints` needs a `value` (to fix the parameter) or ",
         "a `label` (to hold it equal to the other rows with that label).",
         call. = FALSE)
  cn$label[!has_l] <- NA_character_
  if (any(cn$mirror)) .constraints_validate_mirror(cn, has_l, fam)
  if (any(cn$parameter == "probability" & has_v & (cn$value < 0 | cn$value > 1)))
    stop("A fixed probability must lie between 0 and 1.", call. = FALSE)
  if (any(cn$parameter == "inflation" & has_v & (cn$value < 0 | cn$value >= 1)))
    stop("A fixed inflation is a probability of a structural zero: at least ",
         "0 and below 1.", call. = FALSE)
  if (any(cn$parameter == "rate" & has_v & !(cn$value > 0)))
    stop("A fixed rate must be positive: it is a class's mean count.",
         call. = FALSE)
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

# The `mirror` column: TRUE on a labelled row whose parameter is 1 minus the
# label's value. Missing means FALSE.
.constraints_mirror_col <- function(x) {
  if (is.null(x)) return(FALSE)
  if (!is.logical(x))
    stop("The `mirror` column of `constraints` must be TRUE or FALSE.",
         call. = FALSE)
  x[is.na(x)] <- FALSE
  x
}

# A mirror ties a binary item's probability to 1 minus another's: an error
# of intrusion equal to one of omission (Dayton & Macready, 1976, 2002), or
# a class answering one way exactly as often as another answers the other.
# Binary items only (a polytomous item has no single complement), on a
# labelled row, and its label must also hold at least one plain row for the
# mirror to be measured against.
.constraints_validate_mirror <- function(cn, has_l, fam) {
  if (fam != "bernoulli")
    stop("`mirror` holds a binary item's probability at 1 minus another's, ",
         "so it is available for binary items only.", call. = FALSE)
  if (any(cn$mirror & !has_l))
    stop("A row with `mirror = TRUE` needs a `label`: it is 1 minus the ",
         "value of the rows sharing that label. To fix a value, give ",
         "`value` without `mirror`.", call. = FALSE)
  plain <- unique(cn$label[has_l & !cn$mirror])
  bad <- setdiff(unique(cn$label[cn$mirror]), plain)
  if (length(bad))
    stop(sprintf(paste0("The label%s %s %s only mirrored rows; give at least ",
                        "one row with that label and `mirror = FALSE`."),
                 if (length(bad) > 1L) "s" else "",
                 paste0("\"", bad, "\"", collapse = ", "),
                 if (length(bad) > 1L) "have" else "has"), call. = FALSE)
  invisible(NULL)
}

# The masks the engine reads, from a validated table: one grid per parameter
# matrix of the family, constrained or not, each with `fixed` (value or NA),
# `tie` (group id or NA) and `label` (the user's label, "fixed", or NA), all
# K x J, plus the coordinate map `slot` (.constraints_slots()). Under
# `variances_equal` each item's variance column is one tie with no label, so
# the constrained packing and count reproduce the unconstrained ones there.
.constraints_build <- function(cn, item_names, K, mm) {
  if (inherits(mm, "cat_assoc")) return(.ca_cons_build(cn, item_names, K, mm))
  if (.constraints_family(mm) %in% c("multinoulli", "ordinal")) {
    out <- .constraints_build_cat(cn[cn$parameter == "probability", , drop = FALSE],
                                  item_names, K, mm)
    out$table <- cn
    out$grids$tau <- .oc_build_tau(cn, item_names, K, mm)
    if (length(out$grids$tau$items)) {
      mm$constraints <- out
      out$grids$tau$lay_key <- .oc_lay_key(mm)
      out$grids$tau$lay     <- .oc_layout_build(mm)
    }
    return(out)
  }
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
    # A mirrored cell is 1 minus its tie's value (.constraints_validate_mirror()).
    if (any(rows$mirror)) {
      g$sign <- matrix(1, K, J)
      g$sign[idx[rows$mirror, , drop = FALSE]] <- -1
    }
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

# A mixed measurement model (a `nested` emission, R/nested.R) is one emission
# per item type, each on its own columns. Its table is split by item and each
# part attached to the sub-model that owns those items, which then fixes and
# ties them exactly as it would alone. A label is a tie within one sub-model:
# items of two types have parameters on different scales (a probability, a
# mean, a rate), so a label spanning blocks is refused. The nested model keeps
# the whole table, for a refit and for the report.
.constraints_attach_nested <- function(mm, constraints, X, K) {
  item_names <- colnames(X) %||% paste0("Item_", seq_len(ncol(X)))
  if (!is.data.frame(constraints) || is.null(constraints$item))
    return(.constraints_validate(constraints, item_names, K, mm))
  items <- as.character(constraints$item)
  bad <- setdiff(unique(items), item_names)
  if (length(bad))
    stop(sprintf("`constraints` names %s, which %s not among the indicators.",
                 paste0("\"", bad, "\"", collapse = ", "),
                 if (length(bad) > 1L) "are" else "is"), call. = FALSE)
  off <- cumsum(c(0L, mm$columns_per_model))
  owner <- character(length(item_names))
  for (i in seq_along(mm$models))
    owner[off[i] + seq_len(mm$columns_per_model[[i]])] <- names(mm$models)[i]
  block <- owner[match(items, item_names)]
  if (!is.null(constraints$label)) {
    lab <- as.character(constraints$label)
    span <- tapply(block[!is.na(lab)], lab[!is.na(lab)],
                   function(b) length(unique(b)) > 1L)
    if (any(span))
      stop(sprintf(paste0("The label%s %s join%s items of different types. ",
                          "A label holds parameters equal on one scale, so ",
                          "it can only join items of the same measurement ",
                          "type."), if (sum(span) > 1L) "s" else "",
                   paste0("\"", names(span)[span], "\"", collapse = ", "),
                   if (sum(span) > 1L) "" else "s"), call. = FALSE)
  }
  for (i in seq_along(mm$models)) {
    nm <- names(mm$models)[i]
    r <- block == nm
    if (!any(r)) next
    cols <- off[i] + seq_len(mm$columns_per_model[[i]])
    mm$models[[nm]] <- .constraints_attach(mm$models[[nm]],
                                           constraints[r, , drop = FALSE],
                                           X[, cols, drop = FALSE], K)
  }
  mm$constraints <- list(table = constraints)
  mm
}

# Attach the table to a freshly built emission. Called once per fit, before
# the search.
.constraints_attach <- function(mm, constraints, X, K) {
  if (is.null(constraints)) return(mm)
  if (inherits(mm, "nested")) return(.constraints_attach_nested(mm, constraints, X, K))
  if (inherits(mm, "blocks"))
    stop("`constraints` is not available yet on a model with several blocks ",
         "of items (mixed measurement, groups, occasions).", call. = FALSE)
  item_names <- colnames(X) %||% paste0("Item_", seq_len(ncol(X)))
  gn <- attr(constraints, "growth_factors")
  if (!is.null(gn)) mm$growth_factor_names <- gn
  # A multiple-group fit on the padded data (R/group_constraints.R): each
  # column's item, and every copy of an item over the item's own categories.
  gf <- attr(constraints, "group_flat")
  if (!is.null(gf)) {
    mm$group_flat <- gf[c("base", "items", "J", "G", "levels")]
    if (!is.null(gf$cats)) mm$cats <- gf$cats
  }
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
  if (.constraints_family(mm) %in% c("multinoulli", "ordinal"))
    mm$constraints$cat_groups <- .constraints_cat_groups(mm)
  # Kept on the table, so a refit under it (.refit_cat_args()) keeps the layout.
  if (!is.null(gf)) attr(mm$constraints$table, "group_flat") <- gf
  if (!is.null(gn)) attr(mm$constraints$table, "growth_factors") <- gn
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
    # A mirrored cell is averaged on its mirror's scale and put back.
    mi <- if (is.null(g$sign)) logical(length(P)) else g$sign < 0
    if (any(ok)) {
      P[mi] <- 1 - P[mi]
      P[ok] <- stats::ave(P[ok], g$tie[ok])
      P[mi] <- 1 - P[mi]
    }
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
    # A mirrored binary cell (`sign` -1) is a success of its tie when it is a
    # 0, so it adds its zeros, den - num, to the pooled numerator, and takes
    # 1 minus the pooled value: the exact maximiser of the tie's binomial
    # terms, pseudo-counts included.
    mi <- if (is.null(g$sign)) logical(length(num)) else g$sign < 0
    nm <- num
    nm[mi] <- den[mi] - num[mi]
    # rowsum() sorts the ties: where they are 1 .. T, as every table builds
    # them, row t is tie t and no lookup by name is needed.
    # Numerators and denominators in one pass (each column is summed on its
    # own, in the same order as two calls would).
    tt <- g$tie[ok]
    S  <- rowsum(cbind(nm[ok], den[ok]), tt)
    P[ok] <- (S[, 1] / S[, 2])[if (nrow(S) == max(tt)) tt else as.character(tt)]
    P[mi] <- 1 - P[mi]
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
#
# A mirrored binary cell (`g$sign` -1) sits at minus its tie's coordinate on
# the logit scale, logit(1 - p) = -logit(p), so it packs and unpacks through
# its sign; a grid without `sign` has none.
.constraints_pack <- function(P, g) {
  ok <- !is.na(g$slot)
  v  <- numeric(g$n_slot)
  if (!is.null(g$sign)) P <- P * g$sign
  v[g$slot[ok]] <- P[ok]
  v
}
.constraints_unpack <- function(v, g, P, back) {
  ok <- !is.na(g$slot)
  s  <- if (is.null(g$sign)) 1 else g$sign[ok]
  P[ok] <- back(s * v[g$slot[ok]])
  f <- !is.na(g$fixed)
  P[f] <- g$fixed[f]
  P
}

# Sum the per-cell columns of a score matrix (n x K*J, class fastest) onto the
# packed coordinates, dropping the fixed cells. A vector is treated as one row.
# A mirrored cell's first derivative enters with its sign; a diagonal of second
# derivatives (`signed = FALSE`) does not, since the sign squares away.
.constraints_collapse <- function(S, g, signed = TRUE) {
  vec <- is.null(dim(S))
  if (vec) S <- matrix(S, nrow = 1L)
  ok <- !is.na(g$slot)
  if (signed && !is.null(g$sign))
    S <- sweep(S, 2L, as.vector(g$sign), "*")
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
  nj <- if (is.null(emis$max_val) && !is.null(emis$cats)) length(emis$cats) else
    ncol(gs[[1L]]$slot) %/% (emis$max_val %||% 1L)
  if (!identical(as.integer(items), seq_len(nj)))
    stop("A constrained measurement model is packed over all its items at ",
         "once.", call. = FALSE)
  gs
}

# measurement_estimates()'s `constrained` column for one flat emission's rows
# (class fastest within each item, the parameter matrices in reporting order):
# "fixed", the tie's label, or NA. `n_rows` caps it, since
# measurement_summary() shows a continuous item's means alone.
.constraints_row_labels <- function(mm, n_rows, block = NULL) {
  # A mixed measurement model labels each sub-model's rows (`block`) from
  # that sub-model's own table.
  if (inherits(mm, "nested")) {
    out <- rep(NA_character_, n_rows)
    for (nm in names(mm$models)) {
      r <- which(block %in% nm)
      if (length(r) && !is.null(mm$models[[nm]]$constraints))
        out[r] <- .constraints_row_labels(mm$models[[nm]], length(r))
    }
    return(out)
  }
  if (inherits(mm, "cat_assoc")) return(.ca_cons_row_labels(mm, n_rows))
  if (.is_fmm(mm)) return(.fmm_row_labels(mm, n_rows))
  out <- rep(NA_character_, n_rows)
  grids <- mm$constraints$grids
  # A polytomous item constrained by its thresholds (R/ordinal_constraints.R)
  # marks its probability rows "threshold"; the thresholds are not rows here.
  if (!is.null(grids$tau)) {
    grids$pis$label[, unlist(lapply(grids$tau$items, function(j)
      .qn_cat_cols(mm, j)))] <- "threshold"
    grids$tau <- NULL
  }
  lab <- unlist(lapply(grids, function(g) {
    L <- g$label
    if (!is.null(g$sign)) L[g$sign < 0] <- paste("1 -", L[g$sign < 0])
    as.vector(if (is.null(mm$max_val)) L else
      L[, .multinoulli_real_cols(mm), drop = FALSE])
  }), use.names = FALSE)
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
#
# A tie's members are (class, item) pairs: the classes of one item, or, on a
# multiple-group fit's padded data (R/group_constraints.R), the copies of one
# item in several groups. `ks` and `colsets` list them, one entry per member;
# `cols` is the first member's columns, against which `free` and `fixed` are
# positions (every member has the same categories).
.constraints_cat_groups <- function(emis) {
  # Fixed by the table and the layout, so built once when the table is
  # attached (.constraints_attach()) and read from there.
  if (!is.null(emis$constraints$cat_groups)) return(emis$constraints$cat_groups)
  g <- emis$constraints$grids$pis
  K <- emis$n_components
  J <- .cons_cat_J(emis)
  first <- vapply(seq_len(J), function(j) .qn_cat_cols(emis, j)[1L], 1L)
  out  <- list()
  seen <- matrix(FALSE, K, J)
  # An ordinal item constrained by its thresholds is no group of this kind
  # (R/ordinal_constraints.R).
  seen[, .oc_items(emis)] <- TRUE
  for (j in seq_len(J)) {
    cols <- .qn_cat_cols(emis, j)
    for (k in seq_len(K)) {
      if (seen[k, j]) next
      t <- g$tie[k, cols[1L]]
      if (is.na(t)) {
        ks <- k; js <- j
      } else {
        hit <- which(g$tie[, first, drop = FALSE] == t, arr.ind = TRUE)
        hit <- hit[order(hit[, 2L], hit[, 1L]), , drop = FALSE]
        ks <- unname(hit[, 1L]); js <- unname(hit[, 2L])
      }
      seen[cbind(ks, js)] <- TRUE
      fx <- !is.na(g$fixed[k, cols])
      out[[length(out) + 1L]] <- list(
        classes = ks, ks = ks, item = j,
        colsets = lapply(js, function(jj) .qn_cat_cols(emis, jj)),
        cols = cols, free = which(!fx),
        fixed = which(fx), fvals = g$fixed[k, cols[fx]],
        mass = 1 - sum(g$fixed[k, cols[fx]]))
    }
  }
  out
}

# The number of items of a polytomous emission, nominal or ordinal.
.cons_cat_J <- function(emis)
  if (is.null(emis$max_val)) length(emis$cats) else length(.multinoulli_cats(emis))

# Number of free coordinates of the constrained polytomous emission.
.constraints_cat_n <- function(emis)
  sum(vapply(.constraints_cat_groups(emis), function(gr)
    max(length(gr$free) - 1L, 0L), 1L))

# The constrained M-step of a polytomous item block: `num` is the K x cols
# matrix of data counts plus pseudo-counts the unconstrained update divides.
.constraints_mstep_cat <- function(emis, num) {
  P <- emis$parameters$pis
  for (gr in .constraints_cat_groups(emis)) {
    cnt <- 0
    for (m in seq_along(gr$ks)) cnt <- cnt + num[gr$ks[m], gr$colsets[[m]]]
    p <- numeric(length(gr$cols))
    p[gr$fixed] <- gr$fvals
    if (length(gr$free)) {
      f <- cnt[gr$free]
      p[gr$free] <- if (sum(f) > 0) gr$mass * f / sum(f) else
        gr$mass / length(gr$free)
    }
    for (m in seq_along(gr$ks)) P[gr$ks[m], gr$colsets[[m]]] <- p
  }
  P
}

# Pack: per group, its free categories as log-ratios against the most
# probable of them in the state `emis` (its first class). Unpack reads the
# reference off `base`, the state the packed vector was read from, as
# .qn_lr_unpack() reads its anchors.
.constraints_cat_ref <- function(P, gr)
  gr$free[which.max(P[gr$classes[1L], gr$cols[gr$free]])]

# The group's free categories other than its reference `r`: setdiff()'s
# answer, without its argument coercions, which on a threshold model with
# groups were a seventh of the step-one curvature (one call per group per
# unpack).
.constraints_cat_others <- function(gr, r) unique(gr$free[gr$free != r])

.constraints_pack_cat <- function(emis) {
  P <- pmax(emis$parameters$pis, 1e-12)
  unlist(lapply(.constraints_cat_groups(emis), function(gr) {
    if (length(gr$free) < 2L) return(numeric(0))
    r <- .constraints_cat_ref(P, gr)
    o <- .constraints_cat_others(gr, r)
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
      o <- .constraints_cat_others(gr, r)
      eta <- numeric(length(gr$cols))
      eta[o] <- par[at + seq_along(o)]
      at <- at + length(o)
      e <- exp(eta[gr$free] - max(eta[gr$free]))
      p[gr$free] <- gr$mass * e / sum(e)
    }
    for (m in seq_along(gr$ks)) P[gr$ks[m], gr$colsets[[m]]] <- p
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
    o <- .constraints_cat_others(gr, r)
    obs <- lapply(gr$colsets, function(cs) rowSums(Xo[, cs[gr$free], drop = FALSE]))
    for (c in o) {
      s <- 0
      for (m in seq_along(gr$ks)) {
        k <- gr$ks[m]; cs <- gr$colsets[[m]]
        s <- s + R[, k] * (Xo[, cs[c]] - obs[[m]] * P[k, cs[c]] / gr$mass)
      }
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
    o <- .constraints_cat_others(gr, r)
    for (c in o) {
      gc <- hc <- 0
      for (mm_ in seq_along(gr$ks)) {
        cs <- gr$colsets[[mm_]]
        Mf <- sum(m[cs[gr$free]])
        q  <- P[gr$ks[mm_], cs[c]] / gr$mass
        gc <- gc + A * (m[cs[c]] - q * Mf)
        hc <- hc - A * Mf * q * (1 - q)
      }
      g <- c(g, gc); h <- c(h, hc)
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
    # On a multiple-group fit's padded data an item's copies in the groups
    # are one item (R/group_constraints.R).
    base <- mm$group_flat$base
    it <- if (is.null(base)) cn$item else base[match(cn$item, item_names)]
    span <- tapply(it[has_l], cn$label[has_l], function(i) length(unique(i)))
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
  # Nominal items are padded to the widest (max_val columns each); ordinal
  # items sit at their own ragged offsets (R/ordinal.R).
  ncols <- if (is.null(mm$max_val)) sum(mm$cats) else length(item_names) * mm$max_val
  fixed <- matrix(NA_real_, K, ncols)
  lab   <- matrix(NA_character_, K, ncols)
  key   <- matrix(NA_character_, K, ncols)
  for (i in seq_len(nrow(cn))) {
    j <- match(cn$item[i], item_names)
    if (!is.na(cn$value[i])) {
      c0 <- .qn_cat_cols(mm, j)[cn$category[i]]
      fixed[cn$class[i], c0] <- cn$value[i]
      lab[cn$class[i], c0]   <- "fixed"
    } else {
      cs <- .qn_cat_cols(mm, j)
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
