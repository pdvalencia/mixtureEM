# ==============================================================================
# A different number of statuses at each occasion
# ==============================================================================
#
# `fit_lta(n_statuses = c(5, 4, 5))`. The engine keeps one K, the largest, at
# every occasion, and the occasions with fewer statuses are padded: at
# occasion t the statuses past K_t exist in the arrays but no case can be in
# them. Three pieces of bookkeeping make that exact:
#
#   - occasion 1: the statuses past K_1 start with probability zero
#     (`.initial_statuses`, the same hand-off the two-variable model uses);
#   - each pair of adjacent occasions: every move into a status past K_t is
#     forbidden, and the row out of a status past K_{t-1}, which no case
#     occupies, is closed to every destination but the first, so it carries
#     no free parameter;
#   - the measurement prior of occasion t is spread over its K_t statuses only
#     (`.prior_statuses`), and the transition prior of a pair over its K_{t-1}
#     real origins (`tau_origins`, .lta_tau_origins()).
#
# The padded statuses' item parameters touch no data, so they are taken out of
# the parameter count (.lta_padding_n_params()) and with it out of every
# criterion and test. Status labels are never re-sorted on such a fit: a
# status's number is what places it inside or outside the padding.

# The forbidden-move matrices of the padded model, one per pair of adjacent
# occasions, K x K with K = max(Ks). `user` is the user's own
# `forbidden_transitions`: NULL, or a list of Tn - 1 matrices each K_{t-1} x
# K_t (a single matrix when every pair has the same shape), TRUE/1 marking a
# forbidden move.
.lta_unequal_forbidden <- function(Ks, user = NULL) {
  K  <- max(Ks); Tn <- length(Ks)
  if (!is.null(user)) {
    if (!is.list(user)) {
      shapes <- vapply(seq_len(Tn - 1L), function(i)
        paste(Ks[i], Ks[i + 1L]), "")
      if (length(unique(shapes)) > 1L)
        stop("With a different number of statuses at each occasion, ",
             "`forbidden_transitions` must be a list of one matrix per pair of ",
             "adjacent occasions, each with a row per status at the earlier ",
             "occasion and a column per status at the later one.", call. = FALSE)
      user <- rep(list(user), Tn - 1L)
    }
    if (length(user) != Tn - 1L)
      stop(sprintf(paste("`forbidden_transitions` must be a list of %d matrices,",
                         "one per pair of adjacent occasions."), Tn - 1L),
           call. = FALSE)
  }
  lapply(seq_len(Tn - 1L), function(i) {
    a <- Ks[i]; b <- Ks[i + 1L]
    f <- matrix(FALSE, K, K)
    if (b < K) f[, (b + 1L):K] <- TRUE
    if (a < K) f[(a + 1L):K, -1L] <- TRUE
    if (!is.null(user)) {
      u <- as.matrix(user[[i]])
      if (!identical(dim(u), c(a, b)))
        stop(sprintf(paste0("`forbidden_transitions` for occasions %d to %d ",
                            "must be a %d x %d matrix: a row per status at ",
                            "occasion %d, a column per status at occasion %d."),
                     i, i + 1L, a, b, i, i + 1L), call. = FALSE)
      u <- u == 1 | u == TRUE
      if (any(rowSums(!u) == 0L))
        stop("`forbidden_transitions` rules out every move from at least one ",
             "status, including staying put. Each row must leave at least one ",
             "destination possible.", call. = FALSE)
      f[seq_len(a), seq_len(b)] <- u
    }
    f
  })
}

# The refusals: every combination that a different number of statuses rules
# out by definition, or that has not been built for it yet, said at the
# argument. `a` is a named list of the fit_lta() arguments the checks read.
.lta_unequal_check <- function(Ks, a) {
  if (identical(a$measurement_invariance, "full") ||
      (identical(a$measurement_invariance, "partial") &&
       !is.null(a$invariant_items) && is.null(a$invariant_statuses) &&
       is.null(a$constraints)))
    stop("With a different number of statuses at each occasion the statuses ",
         "cannot all be held equal across occasions: a status that exists at ",
         "one occasion only has nothing to be equal to. Use ",
         "`measurement_invariance = \"none\"`, or hold some statuses equal with ",
         "`invariant_statuses` (or `constraints`) and ",
         "`measurement_invariance = \"partial\"`.", call. = FALSE)
  if (!identical(a$transition_invariance, "none"))
    stop("`transition_invariance` needs every pair of occasions to have a ",
         "transition table of the same shape; with a different number of ",
         "statuses at each occasion each pair has its own. Use ",
         "`transition_invariance = \"none\"`.", call. = FALSE)
  bad <- c(
    "n_classes > 1 or mover_stayer" = a$n_classes > 1 || isTRUE(a$mover_stayer),
    "random_intercept"              = !identical(a$random_intercept, "none"),
    "predictors_items"              = !is.null(a$predictors_items),
    "transition_effects other than \"common\"" =
      !is.null(a$predictors_transition) &&
      (!is.null(names(a$transition_effects)) ||
       !identical(a$transition_effects[1L], "common")),
    "group"                         = !is.null(a$group),
    "target_status"                 = !is.null(a$target_status),
    "n_steps = 2 or 3"              = a$n_steps != 1L)
  if (any(bad))
    stop("A different number of statuses at each occasion is not available ",
         "yet with ", paste(names(bad)[bad], collapse = ", "), ".",
         call. = FALSE)
  invisible(NULL)
}

# A status tie (`invariant_statuses`, `constraints`) may only name statuses
# that exist at every occasion it ties.
.lta_unequal_check_ties <- function(Ks, status_groups, invariant_items = NULL) {
  # A tie naming every status at every occasion becomes a whole invariant
  # item (.status_groups_build()), which ties the padding too.
  if (length(invariant_items))
    stop(sprintf(paste0(
      "This ties every status of %s across all occasions, but occasion %d has ",
      "only %d statuses. A tie can only name statuses that exist at every ",
      "occasion it ties."), if (length(invariant_items) == 1L) "an item"
      else "some items", which.min(Ks), min(Ks)), call. = FALSE)
  for (gl in status_groups) for (g in gl) {
    if (is.null(g$ks) || length(g$grp) < 2L) next
    if (any(g$ks > min(Ks[g$grp])))
      stop(sprintf(paste0(
        "Status %d is held equal across occasions %s, but occasion %d has only ",
        "%d statuses. A tie can only name statuses that exist at every ",
        "occasion it ties."), max(g$ks), paste(g$grp, collapse = ", "),
        g$grp[which.min(Ks[g$grp])], min(Ks[g$grp])), call. = FALSE)
  }
  invisible(NULL)
}

# Free item parameters the padding added: at each occasion, the statuses past
# K_t, each costing what one status costs on that occasion's items. A padded
# status is never tied (.lta_unequal_check_ties()), so its cells are the free
# block's own.
.lta_padding_n_params <- function(state) {
  Ks <- state$n_statuses_by_occasion
  if (is.null(Ks)) return(0L)
  K <- state$n_statuses
  per <- vapply(seq_along(Ks), function(t)
    n_parameters(state$mm$models[[t]]) / K, numeric(1))
  as.integer(round(sum((K - Ks) * per)))
}

# The number of origins a case can be in for transition table `i` (the pair
# of occasions i, i + 1): the statuses of occasion i. Without padding, the
# statuses a case can start in (all K but in a joint model).
.lta_tau_origins <- function(state, i) {
  to <- state$tau_origins
  if (!is.null(to) && !is.null(i) && !is.na(i)) return(to[i])
  length(.lta_delta_keep(state))
}

# ------------------------------------------------------------------------------
# What the user sees: the real statuses of each occasion only
# ------------------------------------------------------------------------------

# The number of statuses at each occasion of a fit: the vector it was fitted
# with, or K at every occasion.
.lta_k_at <- function(object) {
  object$n_statuses_by_occasion %||%
    rep(object$n_statuses, object$n_times %||% object$longitudinal$n_times)
}

# An occasions x statuses table with the padded cells set to NA, printed blank.
.lta_mask_padding <- function(object, P) {
  Ks <- object$n_statuses_by_occasion
  if (is.null(Ks)) return(P)
  for (t in seq_len(nrow(P)))
    if (Ks[t] < ncol(P)) P[t, (Ks[t] + 1L):ncol(P)] <- NA
  P
}

# "3, 3 and 4" for a sentence.
.lta_k_words <- function(Ks) {
  if (length(Ks) == 1L) return(as.character(Ks))
  paste(paste(Ks[-length(Ks)], collapse = ", "), "and", Ks[length(Ks)])
}

# One occasion's emission with only its real statuses: every parameter matrix
# with a row per status keeps its first `k` rows. For the printed measurement
# tables; never fed back to the engine.
.lta_trim_emission <- function(mm, k, K) {
  if (k >= K) return(mm)
  for (nm in names(mm$parameters)) {
    p <- mm$parameters[[nm]]
    if (is.matrix(p) && nrow(p) == K)
      mm$parameters[[nm]] <- p[seq_len(k), , drop = FALSE]
    else if (is.numeric(p) && !is.matrix(p) && length(p) == K)
      mm$parameters[[nm]] <- p[seq_len(k)]
  }
  if (!is.null(mm$models))
    mm$models <- lapply(mm$models, .lta_trim_emission, k = k, K = K)
  if (!is.null(mm$n_components)) mm$n_components <- k
  mm
}

# ------------------------------------------------------------------------------
# A start from the per-occasion analyses
# ------------------------------------------------------------------------------
#
# The applied workflow fits each occasion on its own first and picks K_t
# there. That fit is also a good start for the transition model: each
# occasion's latent class (or profile) analysis is searched on its own, which
# is a small search, and the transition model then begins at its solution.
# The occasions' classes are numbered so that the ones most alike across
# occasions share a number; a status tie (`invariant_statuses`) lands on the
# best-matched of them. Added to the pool beside the random starts, never in
# place of them, and ranked with them (the A11 lesson: a warm start under
# the model's own prior competes, it does not decide).

# `state` is a freshly drawn start whose emission, delta and tau are
# overwritten; `X` the data the search runs on, `w` its weights. Returns the
# state, or NULL where an occasion's analysis cannot be fitted or read.
.lta_unequal_warm_start <- function(state, X, measurement, n_init, random_state,
                                    smoothing, bayes_constants) {
  Ks <- state$n_statuses_by_occasion
  K  <- state$n_statuses; Tn <- length(Ks); J <- state$n_items
  w  <- state$weights_vec
  if (is.list(measurement)) return(NULL)
  bc <- bayes_constants %||% list()
  bc$latent <- smoothing
  fits <- lapply(seq_len(Tn), function(t) {
    Xt <- X[, .time_block_cols(t, J), drop = FALSE]
    keep <- rowSums(!is.na(Xt)) > 0L
    f <- suppressWarnings(suppressMessages(fit_mixture(
      Xt[keep, , drop = FALSE], n_classes = Ks[t], measurement = measurement,
      weights = w[keep], n_init = n_init, random_state = random_state,
      n_cores = 1L, smoothing = smoothing, bayes_constants = bc,
      standard_errors = FALSE)))
    G <- matrix(rep(f$weights, each = nrow(X)), nrow(X))
    G[keep, ] <- exp(f$log_resp)
    list(fit = f, G = G, A = get_mm_alignment_matrix(f$mm))
  })

  # Number the classes: the occasion with fewest statuses is the reference;
  # each other occasion's classes are matched to its classes one to one at
  # least total distance, and the reference classes best matched over every
  # occasion take the tied status numbers.
  r <- which.min(Ks); Kr <- Ks[r]
  match_t <- vector("list", Tn); cost_t <- matrix(0, Kr, Tn)
  for (t in seq_len(Tn)) {
    if (t == r) { match_t[[t]] <- seq_len(Kr); next }
    Cm <- outer(seq_len(Kr), seq_len(Ks[t]), Vectorize(function(i, a)
      sum((fits[[r]]$A[i, ] - fits[[t]]$A[a, ])^2)))
    best <- NULL; bc_ <- Inf
    for (p in .permutations(Ks[t])) {
      p <- unlist(p)[seq_len(Kr)]
      v <- sum(Cm[cbind(seq_len(Kr), p)])
      if (v < bc_) { bc_ <- v; best <- p }
    }
    match_t[[t]] <- best
    cost_t[, t] <- Cm[cbind(seq_len(Kr), best)]
  }
  tied <- sort(unique(unlist(lapply(state$mm$status_groups, function(gl)
    unlist(lapply(gl, function(g) if (length(g$grp) > 1L) g$ks))))))
  tied <- tied[tied <= Kr]
  ord <- order(rowSums(cost_t))                  # reference classes, best first
  lab_of_ref <- integer(Kr)
  nt <- length(tied)
  if (nt) lab_of_ref[ord[seq_len(nt)]] <- tied
  lab_of_ref[ord[setdiff(seq_len(Kr), seq_len(nt))]] <- setdiff(seq_len(Kr), tied)
  # perm[[t]][label] = the occasion's class that takes that status number
  perm <- lapply(seq_len(Tn), function(t) {
    p <- integer(Ks[t])
    p[lab_of_ref] <- match_t[[t]]
    if (Ks[t] > Kr) p[(Kr + 1L):Ks[t]] <- setdiff(seq_len(Ks[t]), match_t[[t]])
    p
  })

  # The emission: each occasion's block takes its analysis's parameters for
  # the real statuses; the padding keeps its draw. A status tie is restored by
  # the first M-step, which pools the tied cells.
  for (t in seq_len(Tn)) {
    sub <- state$mm$models[[t]]; src <- fits[[t]]$fit$mm$parameters
    for (nm in names(sub$parameters)) {
      P <- sub$parameters[[nm]]; S <- src[[nm]]
      if (is.matrix(P) && is.matrix(S) && nrow(P) == K && nrow(S) == Ks[t] &&
          ncol(P) == ncol(S))
        P[seq_len(Ks[t]), ] <- S[perm[[t]], , drop = FALSE]
      sub$parameters[[nm]] <- P
    }
    state$mm$models[[t]] <- sub
  }
  pad <- function(v) c(v, numeric(K - length(v)))
  state$delta_c[[1L]] <- .lta_normalise(pad(fits[[1L]]$fit$weights[perm[[1L]]]),
                                        0, allowed = state$delta_allowed)
  for (t in seq_len(Tn - 1L)) {
    A <- fits[[t]]$G[, perm[[t]], drop = FALSE]
    B <- fits[[t + 1L]]$G[, perm[[t + 1L]], drop = FALSE]
    Xi <- matrix(0, K, K)
    Xi[seq_len(Ks[t]), seq_len(Ks[t + 1L])] <- crossprod(A * w, B)
    ok <- state$tau_allowed_c[[1L]][[t]]
    state$tau_c[[1L]][[t]] <- t(vapply(seq_len(K), function(k)
      .lta_normalise(Xi[k, ] + 0.01 * ok[k, ], 0, ok[k, ]), numeric(K)))
  }
  state
}
