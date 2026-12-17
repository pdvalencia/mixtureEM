# ==============================================================================
# Latent transition analysis - multiple groups and covariates
# ==============================================================================
#
# Collins & Lanza (2010, ch. 8) extend the latent transition model in two ways:
# a covariate may predict the latent status at Time 1 (sec. 8.10.1) or the
# transitions between statuses (sec. 8.10.2), and a grouping variable may shift
# the status prevalences and the transition probabilities (sec. 8.2-8.3). Their
# sec. 8.14 shows the two are equivalent when the measurement model is invariant
# across groups, so multiple-group LTA is implemented here as a set of dummy
# predictors, saturated over the transition rows to give each group its own free
# transition matrix. Group differences (sec. 8.6-8.8) are then tested by fitting
# with and without the group in the relevant regression.
#
# Every one of these regressions is a multinomial logit over the destination
# status, fitted by the .fit_mnl() that already serves the cross-sectional
# covariate model. The responsibilities weighting them come from the E-step:
# gamma at Time 1 for the initial-status regression, and the pairwise posteriors
# xi for the transition regressions.
#
# A saturated covariate model on transitions carries K(K-1) coefficients per
# covariate per occasion. Real transition tables have many near-empty cells, so
# it often fails to converge to anything interpretable. The default,
# transition_effects = "common", instead fits one slope per covariate shared
# across origin statuses (Wang & Wang, 2020, eq. 6.28).

# ------------------------------------------------------------------------------
# Design matrices
# ------------------------------------------------------------------------------

# Convert a user-supplied predictor argument into a numeric design matrix with
# an intercept, reusing prepare_covariates() so that factors are dummy-coded and
# column names survive for display.
.lta_design <- function(predictors, n, label, expr = NULL) {
  if (is.null(predictors)) return(NULL)
  Z <- prepare_covariates(.as_named_covariates(predictors, expr, label))
  Z <- complete_covariates(as.matrix(Z))
  if (nrow(Z) != n)
    stop(sprintf("`%s` must have one row per case.", label), call. = FALSE)
  cbind(Intercept = 1, Z)
}

# Which of `n` cases miss a value of any covariate in the list `cov_args`
# (NULL entries skipped). A covariate of a different length is left to
# .lta_design()'s own row check, so it marks nothing here.
.lta_covariate_missing <- function(cov_args, n) {
  miss <- logical(n)
  for (p in cov_args) {
    if (is.null(p)) next
    inc <- !stats::complete.cases(as.data.frame(p))
    if (length(inc) == n) miss <- miss | inc
  }
  miss
}

# Dummy code a grouping variable, dropping the first level as the reference.
.lta_group_design <- function(group, n) {
  g <- factor(group)
  if (length(g) != n)
    stop("`group` must have one entry per case.", call. = FALSE)
  if (nlevels(g) < 2L)
    stop("`group` must have at least two levels.", call. = FALSE)
  Z <- stats::model.matrix(~ g)[, -1L, drop = FALSE]
  colnames(Z) <- paste0("group:", levels(g)[-1L])
  list(design = Z, levels = levels(g), factor = g)
}

# ------------------------------------------------------------------------------
# Target status vs the rest (Collins & Lanza 2010, sec. 8.13)
# ------------------------------------------------------------------------------

# `target_status = t` turns every status regression into a binomial one: the
# predictors move status t against all the others, and the others' shares
# relative to each other do not depend on them. That is the multinomial logit
# with the covariate slopes of every status other than t and the reference
# held at 0; the target's slope is then the binomial slope exactly.
# Intercepts, origin dummies (`from:k`) and occasion contrasts (`occ:t`) stay
# free, so each origin keeps its own transition intercepts.
#
# The reference is the last status, unless the last status is the target:
# then it is the one before it, since against the target the zeros would be
# "every other slope equals minus the target's", which is not a fixed value.
# The model is the same whichever non-target status is the reference.
# Stored coefficients are anchored on the reference (its row is 0), and every
# reader that differentiates or packs them works in the swapped order
# `.lta_reg_perm()` gives, where the reference is last: the order .fit_mnl()
# and the packing have always used. NULL is the identity, which is every fit
# whose reference is the last status, so none of them moves.
.lta_reg_perm <- function(state) {
  t <- state$target_status
  K <- state$n_statuses
  if (is.null(t) || t != K) return(NULL)
  p <- seq_len(K); p[c(K - 1L, K)] <- c(K, K - 1L); p
}

.lta_reg_ref <- function(state) {
  p <- .lta_reg_perm(state)
  if (is.null(p)) state$n_statuses else p[length(p)]
}

# Rows of a coefficient matrix in the swapped order (an involution: the same
# call maps back).
.lta_perm_rows <- function(B, perm)
  if (is.null(perm) || is.null(B)) B else B[perm, , drop = FALSE]

# `.lta_target_fixed()` gives the K x D `fixed` matrix .fit_mnl() takes (NA =
# free), in the swapped order, for a design with columns `cn` whose covariate
# columns are `covs`, or NULL without a target. `.lta_target_free()` gives
# the free positions in the packed vector `as.vector(t(Bp[-K, ]))` (Bp the
# swapped rows; status slow, column fast), NULL meaning all of them.
.lta_target_fixed <- function(state, cn, covs) {
  t <- state$target_status
  if (is.null(t)) return(NULL)
  K  <- state$n_statuses
  rs <- .lta_reg_perm(state) %||% seq_len(K)
  fx <- matrix(NA_real_, K, length(cn))
  fx[which(rs[-K] != t), cn %in% covs] <- 0
  fx
}

.lta_target_free <- function(fixed) {
  if (is.null(fixed)) return(NULL)
  which(is.na(as.vector(t(fixed[-nrow(fixed), , drop = FALSE]))))
}

# The `fixed` matrix of one regression block: "delta_beta", or "tau_beta" on
# the transition design (the bare covariates under "by_origin", the origin
# dummies added under "common").
.lta_block_fixed <- function(state, kind) {
  if (is.null(state$target_status)) return(NULL)
  if (kind == "delta_beta")
    return(.lta_target_fixed(state, colnames(state$Z_delta),
                             colnames(state$Z_delta)[-1L]))
  cn <- if (identical(state$transition_effects, "by_origin"))
    colnames(state$Z_tau) else colnames(.lta_tau_design(state, 1L))
  .lta_target_fixed(state, cn, colnames(state$Z_tau)[-1L])
}

.lta_block_free <- function(state, kind)
  .lta_target_free(.lta_block_fixed(state, kind))

# Anchor a target model's coefficients on its reference and put the fixed
# ones at their values: seeded coefficients are anchored on the last status,
# and a donor fitted without the target (`refine_from`) would otherwise start
# off the constrained surface.
.lta_target_zero <- function(state) {
  if (is.null(state$target_status)) return(state)
  perm <- .lta_reg_perm(state)
  z <- function(B, fx) {
    if (is.null(B)) return(B)
    Bp <- .lta_perm_rows(B, perm)
    Bp <- sweep(Bp, 2L, Bp[nrow(Bp), ], "-")
    if (!is.null(fx)) Bp[!is.na(fx)] <- 0
    .lta_perm_rows(Bp, perm)
  }
  if (!is.null(state$delta_beta))
    state$delta_beta <- z(state$delta_beta, .lta_block_fixed(state, "delta_beta"))
  if (!is.null(state$tau_beta)) {
    fx <- .lta_block_fixed(state, "tau_beta")
    by_origin <- identical(state$transition_effects, "by_origin")
    state$tau_beta <- lapply(state$tau_beta, function(B)
      if (by_origin) lapply(B, z, fx = fx) else z(B, fx))
  }
  state
}

# ------------------------------------------------------------------------------
# Parameters -> probabilities
# ------------------------------------------------------------------------------

# Log initial-status probabilities: a length-K vector, or an n x K matrix when a
# covariate predicts the initial status. The regression is fitted over the
# statuses a case can start in (.lta_delta_keep()); the others are held at
# zero. `logs = FALSE` is for a caller that reads only the probabilities
# (.lta_prob()): the table then defers its logarithms (.lta_logs()).
.lta_log_delta <- function(state, logs = TRUE) {
  if (is.null(state$delta_beta)) return(log(pmax(state$delta, 1e-300)))
  u <- if (!isTRUE(state$z_distinct)) .lta_design_rows(state$Z_delta, "lta_z_delta")
  if (!is.null(u)) {
    st <- state; st$Z_delta <- state$Z_delta[u$rows, , drop = FALSE]
    st$z_distinct <- TRUE
    return(.lta_with_prob(.lta_prob(.lta_log_delta(st, FALSE))[u$idx, , drop = FALSE],
                          logs))
  }
  # softmax_rows() clamps its logits to +-50, so no probability it returns
  # is below 1e-44: the 1e-300 floor binds only on a padded zero column.
  P <- softmax_rows(state$Z_delta %*% t(state$delta_beta))
  keep <- .lta_delta_keep(state)
  if (length(keep) < state$n_statuses) {
    full <- matrix(0, nrow(P), state$n_statuses); full[, keep] <- P
    P <- pmax(full, 1e-300)
  }
  .lta_with_prob(P, logs)
}

# A case-varying table carries the probabilities it was built from
# (attribute "prob"), so the scaled forward-backward pass and the score blocks
# read them instead of exponentiating its logarithm straight back: on a
# 40,000-case covariate LTA that round trip, and the logarithms nobody read,
# were a fifth of every pass. Built with `logs = FALSE` the table holds no
# logarithms at all (attribute "log_pending") until .lta_logs() takes them,
# which only the log-space recursion's fallback does. .lta_prob() reads the
# probabilities of any table, exponentiating one built without them (a plain
# matrix, a caller's own logarithms). `p` is a matrix or a nested list of them.
.lta_with_prob <- function(p, logs = TRUE) {
  ln <- function(x) if (is.list(x)) lapply(x, ln) else log(x)
  x <- if (logs) ln(p) else list()
  attr(x, "prob") <- p
  if (!logs) attr(x, "log_pending") <- TRUE
  x
}
.lta_prob <- function(x) {
  p <- attr(x, "prob", exact = TRUE)
  if (!is.null(p)) return(p)
  if (is.list(x)) lapply(x, .lta_prob) else exp(x)
}
.lta_logs <- function(x) {
  if (isTRUE(attr(x, "log_pending", exact = TRUE)))
    return(.lta_with_prob(attr(x, "prob", exact = TRUE), TRUE))
  x
}

# The distinct rows of a covariate design (`rows`) and which of them each case
# has (`idx`), kept per matrix (.one_hot_memo()). The initial-status and
# transition tables are functions of a case's design row alone, so they are
# built once per distinct row and copied out: a binary covariate makes two rows
# of a 15,809-row pattern table. NULL when more than a quarter of the rows are
# distinct, where the copy would cost about what it saves. One slot per row
# count, so the pattern table and the full sample do not evict each other.
.lta_design_rows <- function(Z, tag) {
  if (NROW(Z) < 2L) return(NULL)
  .one_hot_memo(paste0(tag, NROW(Z)), Z, NULL, NULL, function() {
    p <- .pattern_index(Z)
    rows <- which(p$rep_row)
    if (length(rows) > 0.25 * NROW(Z)) NULL else list(rows = rows, idx = p$idx)
  })
}

# The statuses a case can start in. A status no case starts in is the padded
# `ca` class of a joint model whose `ca` has fewer classes than `cs`
# (fit_joint_classes()): its initial probability is exactly zero, it is no
# category of the initial-status regression, and no origin of the transition
# regression's design. All of them otherwise.
.lta_delta_keep <- function(state) state$delta_keep %||% seq_len(state$n_statuses)

# Coefficient matrix governing transitions out of origin status k for the m-th
# estimated transition matrix. Under "by_origin" each origin has its own fit;
# under "common" a single fit covers them all and the origin enters the design.
.lta_tau_beta <- function(state, m, k) {
  B <- state$tau_beta[[m]]
  if (identical(state$transition_effects, "by_origin")) B[[k]] else B
}

# Log transition probabilities for every pair of adjacent occasions, in the
# shape .lta_forward_backward() expects: a K x K matrix per occasion, or a list
# of K matrices of size n x K when a covariate predicts transitions.
.lta_log_tau <- function(state, logs = TRUE) {
  if (is.null(state$tau_beta))
    return(lapply(state$tau, function(m) log(pmax(m, 1e-300))))
  u <- if (!isTRUE(state$z_distinct)) .lta_design_rows(state$Z_tau, "lta_z_tau")
  if (!is.null(u)) {
    st <- state; st$Z_tau <- state$Z_tau[u$rows, , drop = FALSE]
    st$z_distinct <- TRUE
    return(.lta_with_prob(lapply(.lta_prob(.lta_log_tau(st, FALSE)), function(o)
      lapply(o, function(m) m[u$idx, , drop = FALSE])), logs))
  }

  Tn <- state$n_times
  K  <- state$n_statuses
  # Each (occasion, origin) table once as probabilities, which ride along
  # with (or stand in for) the logarithms (.lta_with_prob()).
  P <- lapply(seq_len(Tn - 1L), function(t) {
    m <- if (isTRUE(state$tau_homogeneous)) 1L else t
    keep <- .lta_tau_keep(state, m)
    lapply(seq_len(K), function(k) {
      P <- softmax_rows(.lta_tau_design(state, k, t) %*%
                          t(.lta_tau_beta(state, m, k)))
      # The floor binds only on a padded zero column (.lta_log_delta()).
      if (length(keep) < K) {
        full <- matrix(0, nrow(P), K); full[, keep] <- P; P <- pmax(full, 1e-300)
      }
      P
    })
  })
  .lta_with_prob(P, logs)
}

# The destinations a transition regression is fitted over. A destination that
# `forbidden_transitions` rules out from every origin is a category the
# multinomial logit does not have: its probability is exactly zero, and the
# reference is the last destination that remains. All of them otherwise.
.lta_tau_keep <- function(state, m = 1L) {
  tk <- state$tau_keep
  # A different number of statuses at each occasion: one set per pair of
  # occasions (R/lta_unequal.R).
  if (is.list(tk)) return(tk[[m]])
  tk %||% seq_len(state$n_statuses)
}

# The origins the transition regression of pair `m` is fitted over: the
# statuses of the earlier occasion (R/lta_unequal.R), else the statuses a
# case can start in (all K but in a joint model).
.lta_tau_origin_keep <- function(state, m = 1L) {
  to <- state$tau_origins
  if (!is.null(to)) return(seq_len(to[m]))
  .lta_delta_keep(state)
}

# Design matrix used by the transition regression for origin status k, for the
# transition out of occasion `occasion`.
#   "common"    : [intercept, origin dummies, covariates] - one slope per
#                 covariate shared across origin statuses (Wang & Wang eq. 6.28)
#   "by_origin" : [intercept, covariates] fitted separately per origin status
#
# `transition_invariance = "slopes"` appends Tn - 2 occasion contrasts, so that
# one set of slopes is shared across occasions while each occasion keeps its own
# intercept. Occasion 1 is the reference, which is why there are Tn - 2 of them
# and not Tn - 1. The block is zero-width, and therefore a pure no-op, under
# every other setting.
.lta_tau_design <- function(state, k, occasion = 1L) {
  Z <- state$Z_tau
  K <- state$n_statuses
  # "by_origin" is refused with "slopes" in fit_lta(), so no contrasts can be
  # due here; returning Z unchanged keeps this identical to the design
  # .lta_mstep_tau_cov()'s by-origin branch builds from state$Z_tau directly.
  if (identical(state$transition_effects, "by_origin")) return(Z)
  # The transition-free model (a three-step step 1 with `predictors_items`):
  # no origin dummies, so every origin row is the same regression and this is
  # the occasion's own prevalence regression. Stacking the K origins with that
  # one design in .lta_mstep_tau_cov() is then exactly the regression of the
  # occasion's posteriors on the covariates, since the origins' pairwise
  # posteriors sum to them.
  if (isTRUE(state$tau_independent)) return(Z)
  occ <- .lta_tau_occasion_contrasts(state, nrow(Z), occasion)
  # Origins no case starts in (.lta_delta_keep()) have no data and no dummy:
  # the last real origin is the reference.
  # With a different number of statuses at each occasion, the statuses of
  # the pair's earlier occasion (.lta_tau_origin_keep()).
  Ko <- length(.lta_tau_origin_keep(state, occasion))
  dummies <- matrix(0, nrow(Z), Ko - 1L)
  if (k < Ko) dummies[, k] <- 1
  colnames(dummies) <- paste0("from:", seq_len(Ko - 1L))
  cbind(Z[, 1L, drop = FALSE], dummies, Z[, -1L, drop = FALSE],
        .lta_tau_cross_block(state, Z, dummies), occ)
}

# A per-covariate `transition_effects`: the covariates named "by_origin" times
# each origin dummy, so origin k < K has slope (covariate + from:k x
# covariate) and origin K the covariate's own term. Zero-width otherwise.
.lta_tau_cross_block <- function(state, Z, dummies) {
  cross <- state$tau_cross
  if (is.null(cross)) return(NULL)
  Zc <- Z[, -1L, drop = FALSE][, cross, drop = FALSE]
  do.call(cbind, lapply(seq_len(ncol(dummies)), function(j) {
    M <- Zc * dummies[, j]
    colnames(M) <- paste0("from:", j, " x ", colnames(Zc))
    M
  }))
}

# Resolve a named `transition_effects` against the transition design's
# covariate columns: TRUE where a column acts by origin. A name matches its
# own column or, failing that, the dummies of a factor of that name. NULL when
# nothing is by origin, which is the plain "common" model.
.lta_tau_cross <- function(spec, Z) {
  if (is.null(spec)) return(NULL)
  if (is.null(Z))
    stop("A per-covariate `transition_effects` needs `predictors_transition`.",
         call. = FALSE)
  spec <- vapply(spec, as.character, character(1))
  bad  <- setdiff(unname(spec), c("common", "by_origin"))
  if (length(bad) || any(names(spec) == ""))
    stop("A per-covariate `transition_effects` is a named vector of ",
         "\"common\" and \"by_origin\", e.g. c(female = \"by_origin\").",
         call. = FALSE)
  cols <- colnames(Z)[-1L]
  def  <- if (".default" %in% names(spec)) spec[[".default"]] else "common"
  out  <- stats::setNames(rep(def == "by_origin", length(cols)), cols)
  for (nm in setdiff(names(spec), ".default")) {
    hit <- cols == nm
    if (!any(hit)) hit <- startsWith(cols, nm)
    if (!any(hit))
      stop(sprintf(paste0("`transition_effects` names `%s`, which is not among ",
                          "the transition covariates (%s)."),
                   nm, paste(cols, collapse = ", ")), call. = FALSE)
    out[hit] <- spec[[nm]] == "by_origin"
  }
  if (!any(out)) NULL else out
}

# The Tn - 2 occasion contrasts, or NULL where there are none to add. Separated
# out so the two design branches cannot drift apart.
.lta_tau_occasion_contrasts <- function(state, n, occasion) {
  if (!isTRUE(state$tau_occasion_free_intercepts)) return(NULL)
  Tn <- state$n_times
  if (Tn < 3L) return(NULL)
  occ <- matrix(0, n, Tn - 2L)
  colnames(occ) <- paste0("occ:", seq.int(2L, Tn - 1L))
  if (occasion > 1L) occ[, occasion - 1L] <- 1
  occ
}

# ------------------------------------------------------------------------------
# M-step for the regressions
# ------------------------------------------------------------------------------

# The prior `smoothing` sets (`alpha`) reaches a regression the way it reaches
# the cross-sectional class regression: .fit_mnl() appends alpha / (K U0)
# pseudo-cases to every cell of every distinct row of the design it is given,
# U0 rows in all. For the initial status that is alpha / (K U) per covariate
# pattern and status, U the number of distinct covariate patterns -- the
# no-covariate rule (alpha / K per status) spread over the patterns. For a
# transition matrix it is alpha / (K^2 U) per pattern, origin and destination,
# the no-covariate rule (alpha / K^2 per cell, one pseudo-case per matrix)
# spread the same way. Which `alpha` each regression is handed for that is
# .lta_tau_cov_alpha()'s business. With `smoothing = 0` there is no prior, and
# `augment = FALSE` also drops .fit_mnl()'s ghost rows, so the fit is plain
# maximum likelihood and a separated cell drifts towards the boundary, as in
# any ML fit.
#
# Each regression is solved by Newton from the previous iteration's
# coefficients (`newton = "warm"`), which takes two or three steps where the
# BFGS fit took dozens of objective evaluations over every case: 80% of a
# covariate LTA's time on 30,000 cases. Newton stops at the M-step's maximum
# rather than where BFGS's relative tolerance let it stop, so the iterates
# move towards that maximum; where Newton fails (a separated cell) the old
# BFGS update runs unchanged.
#
# Inside EM (.lta_em(), `newton = "one"`) each regression takes one halved
# Newton step from the previous coefficients rather than being solved: a
# generalised EM, which still raises the objective every iteration and has
# the same fixed points, but skips the steps that only confirm a maximum the
# next E-step moves anyway. Most of a covariate LTA's EM iteration is the
# transition regression over every case and origin, so that is most of what
# is saved.

# The `alpha` one transition regression is handed, so that .fit_mnl()'s
# alpha / (K U0) comes out at alpha / (K^2 U) per pattern, origin and
# destination for every estimated matrix:
#   "by_origin": one regression per origin on the bare covariates, U0 = U, so
#                each carries alpha / K;
#   "common":    one regression whose design holds the origin dummies, U0 = K U;
#   "slopes":    one regression over all occasions with occasion contrasts,
#                U0 = K U (Tn - 1), so it carries alpha once per occasion's
#                matrix, as the free matrices do;
#   transition-free (`tau_independent`): no origin, U0 = U, alpha per
#                occasion's vector, as the no-covariate M-step gives it.
.lta_tau_cov_alpha <- function(state, alpha) {
  if (identical(state$transition_effects, "by_origin"))
    return(alpha / state$n_statuses)
  if (!is.null(.lta_tau_occasion_contrasts(state, 1L, 1L)))
    return(alpha * (state$n_times - 1L))
  alpha
}

# The covariate blocks' prior, one piece per regression: its coefficients, the
# distinct rows of the design .fit_mnl() is handed for it, and the `alpha` it
# is handed. A transition design is a function of the covariate row, the
# origin and (under "slopes") the occasion, so its distinct rows are built
# from the distinct covariate rows instead of from the stacked n-row design.
#
# A random start holds plain probability tables and no coefficients until its
# first M-step (.lta_random_start()), so a piece without coefficients carries
# the probabilities that state implies at each design row instead (`P`), and
# EM's first objective prices the model the start actually is.
.lta_cov_prior_pieces <- function(state, alpha) {
  K   <- state$n_statuses
  Tn  <- state$n_times
  rep_row <- function(p, n) matrix(p, n, K, byrow = TRUE)
  out <- list()
  if (!is.null(state$Z_delta)) {
    Zu <- unique(state$Z_delta)
    dk <- .lta_delta_keep(state)
    out[[1L]] <- list(kind = "delta_beta", beta = state$delta_beta, Zu = Zu,
                      a = alpha,
                      P = if (is.null(state$delta_beta))
                        rep_row(state$delta_c[[1L]] %||% state$delta,
                                nrow(Zu))[, dk, drop = FALSE])
  }
  if (is.null(state$Z_tau) || Tn < 2L) return(out)
  su  <- state
  su$Z_tau <- unique(state$Z_tau)
  U   <- nrow(su$Z_tau)
  a   <- .lta_tau_cov_alpha(state, alpha)
  occ <- !is.null(.lta_tau_occasion_contrasts(state, 1L, 1L))
  mats <- if (isTRUE(state$tau_homogeneous)) 1L else Tn - 1L
  no_beta <- is.null(state$tau_beta)
  tau0    <- state$tau_c[[1L]] %||% state$tau
  for (m in seq_len(mats)) {
    keep    <- .lta_tau_keep(state, m)
    rep_row <- function(p, n) matrix(p[keep], n, length(keep), byrow = TRUE)
    ts <- if (isTRUE(state$tau_homogeneous)) seq_len(Tn - 1L) else m
    if (identical(state$transition_effects, "by_origin")) {
      for (k in seq_len(K))
        out[[length(out) + 1L]] <- list(
          kind = "tau_beta", i_mat = m, k = k,
          beta = if (!no_beta) state$tau_beta[[m]][[k]], Zu = su$Z_tau, a = a,
          P = if (no_beta) rep_row(tau0[[ts[1L]]][k, ], U))
    } else {
      ks  <- if (isTRUE(state$tau_independent)) 1L else .lta_tau_origin_keep(state, m)
      tts <- if (occ) ts else ts[1L]
      Zu  <- do.call(rbind, lapply(tts, function(t) do.call(rbind,
        lapply(ks, function(k) .lta_tau_design(su, k, t)))))
      P   <- if (no_beta) do.call(rbind, lapply(tts, function(t) do.call(rbind,
        lapply(ks, function(k) rep_row(tau0[[t]][k, ], U)))))
      out[[length(out) + 1L]] <- list(kind = "tau_beta", i_mat = m, k = NULL,
                                      beta = if (!no_beta) state$tau_beta[[m]],
                                      Zu = Zu, a = a, P = P)
    }
  }
  out
}

# The value of one piece: alpha / (K U0) times the log-probabilities of every
# status at every distinct design row, which is what .fit_mnl()'s pseudo-cases
# add to the objective it maximises.
.lta_cov_prior_value <- function(piece) {
  if (!(piece$a > 0)) return(0)
  P <- piece$P %||% softmax_rows(piece$Zu %*% t(piece$beta))
  piece$a / (ncol(P) * nrow(piece$Zu)) * sum(log(pmax(P, 1e-300)))
}

# Initial status: an ordinary weighted multinomial logit on the Time 1
# posteriors, which already sum to one across statuses.
.lta_mstep_delta_cov <- function(state, gamma1, augment = TRUE, alpha = 0,
                                 newton = "warm") {
  keep <- .lta_delta_keep(state)
  # A target model whose reference is not last is fitted in the swapped order
  # (.lta_reg_perm()) and swapped back; NULL leaves every column in place.
  perm <- .lta_reg_perm(state)
  if (!is.null(perm)) keep <- keep[perm]
  fit <- .fit_mnl(state$Z_delta, gamma1[, keep, drop = FALSE],
                  weights = state$weights_vec,
                  start = .lta_perm_rows(state$delta_beta, perm),
                  augment = augment, alpha = alpha, newton = newton,
                  fixed = .lta_block_fixed(state, "delta_beta"))
  state$delta_beta    <- .lta_perm_rows(fit$beta, perm)
  state$delta_hessian <- fit$hessian
  state$delta         <- numeric(state$n_statuses)
  state$delta[keep]   <- colSums(fit$prob * state$weights_vec) /
    sum(state$weights_vec)
  state
}

# Transitions. For every (case, occasion, origin) triple the pairwise posterior
# xi gives the expected destination distribution; its total mass is gamma, the
# probability of being in that origin status at all. .fit_mnl() expects rows
# summing to one, so the mass is normalised out of the responsibilities and
# folded into the case weight instead - algebraically identical, and it keeps
# the shared fitter free of special cases. `average = FALSE` leaves the
# reported average tables (below) to the caller, as .lta_em() does.
.lta_mstep_tau_cov <- function(state, fb, augment = TRUE, alpha = 0,
                               average = TRUE, newton = "warm") {
  K  <- state$n_statuses
  Tn <- state$n_times
  w  <- state$weights_vec
  n  <- length(w)

  mats <- if (isTRUE(state$tau_homogeneous)) 1L else Tn - 1L
  betas <- vector("list", mats)
  hess  <- vector("list", mats)
  a_reg <- .lta_tau_cov_alpha(state, alpha)
  fixed   <- .lta_block_fixed(state, "tau_beta")
  # The destinations in the swapped order of a target model whose reference
  # is not last (.lta_reg_perm()); the origins keep their order.
  perm    <- .lta_reg_perm(state)

  for (m in seq_len(mats)) {
    ts <- if (isTRUE(state$tau_homogeneous)) seq_len(Tn - 1L) else m
    keep  <- .lta_tau_keep(state, m)
    if (!is.null(perm)) keep <- keep[perm]
    # An origin no case starts in has no pairwise mass, and no row of its own
    # in the design (.lta_tau_design()); it is left out of the stack.
    origins <- .lta_tau_origin_keep(state, m)

    if (identical(state$transition_effects, "by_origin")) {
      bk <- vector("list", K); hk <- vector("list", K)
      for (k in seq_len(K)) {
        resp <- matrix(0, n * length(ts), K)
        wt   <- numeric(n * length(ts))
        Zs   <- matrix(0, n * length(ts), ncol(state$Z_tau))
        for (i_t in seq_along(ts)) {
          rows <- (i_t - 1L) * n + seq_len(n)
          pk   <- fb$pairwise[[ts[i_t]]][[k]]
          mass <- pmax(rowSums(pk), 1e-12)
          resp[rows, ] <- pk / mass
          wt[rows]     <- w * mass
          Zs[rows, ]   <- state$Z_tau
        }
        f <- .fit_mnl(Zs, resp[, keep, drop = FALSE], weights = wt,
                      start = .lta_perm_rows(state$tau_beta[[m]][[k]], perm),
                      augment = augment, alpha = a_reg, newton = newton,
                      fixed = fixed)
        bk[[k]] <- .lta_perm_rows(f$beta, perm); hk[[k]] <- f$hessian
      }
      betas[[m]] <- bk; hess[[m]] <- hk

    } else {
      # The stacked design is the same at every EM iteration - only the
      # responsibilities and weights change - so it is built once and cached.
      # Its row order must match the fill loop below exactly: occasion outer,
      # origin inner. Under "slopes" the design depends on WHICH occasions are
      # stacked and not merely on how many, so the cache key names them.
      key <- paste(ts, collapse = "-")
      if (is.null(state$.tau_design_cache[[key]])) {
        blocks <- list()
        for (i_t in seq_along(ts)) for (k in origins)
          blocks[[length(blocks) + 1L]] <- .lta_tau_design(state, k, ts[i_t])
        state$.tau_design_cache[[key]] <- do.call(rbind, blocks)
      }
      Zs <- state$.tau_design_cache[[key]]

      n_rows <- n * length(origins) * length(ts)
      resp <- matrix(0, n_rows, K)
      wt   <- numeric(n_rows)
      r0 <- 0L
      for (i_t in seq_along(ts)) for (k in origins) {
        rows <- r0 + seq_len(n); r0 <- r0 + n
        pk   <- fb$pairwise[[ts[i_t]]][[k]]
        mass <- pmax(rowSums(pk), 1e-12)
        resp[rows, ] <- pk / mass
        wt[rows]     <- w * mass
      }
      f <- .fit_mnl(Zs, resp[, keep, drop = FALSE], weights = wt,
                    start = .lta_perm_rows(state$tau_beta[[m]], perm),
                    augment = augment, alpha = a_reg, newton = newton,
                    fixed = fixed)
      betas[[m]] <- .lta_perm_rows(f$beta, perm); hess[[m]] <- f$hessian
    }
  }

  state$tau_beta    <- betas
  state$tau_hessian <- hess
  state$tau_n_params <- .lta_tau_cov_n_params(state)

  # Report the average transition matrix implied by the fitted regression, so
  # that transition_matrix() keeps returning something interpretable.
  if (average) state$tau <- .lta_cov_average_tau(state)
  state
}

# The transition matrices a covariate model reports, one per interval. Row k
# averages the cases' own rows weighted by each case's model-implied
# probability of being in status k at the interval's start, so it describes
# the cases in status k, and chaining the occasion-1 prevalences through the
# matrices gives the case-averaged prevalence at every occasion. A plain
# average of the rows does neither once a covariate moves who starts where:
# on simulated data with a strong binary covariate it reported a stay
# probability of .822 for cases whose case-weighted value is .897, and
# occasion-3 prevalences six points high (RECORDS, "Covariate-LTA reported
# prevalences and transitions"). With several latent classes the cases'
# chains are class-specific, and the plain average is kept. So it is for the
# transition-free model, whose rows are one case-level row repeated: there
# the plain average is already the next occasion's prevalence in every row,
# which is how the three-step reads it (.lta_threestep_step12()).
.lta_cov_average_tau <- function(state, lt = .lta_log_tau(state, FALSE)) {
  K <- state$n_statuses
  w <- state$weights_vec
  # Probabilities only: `lt` may hold no logarithms (.lta_log_tau(logs =
  # FALSE)), and none are read here.
  Pt <- .lta_prob(lt)
  plain <- function(per_k)
    t(vapply(per_k, function(M) colSums(M * w) / sum(w), numeric(K)))
  if ((state$n_classes %||% 1L) > 1L || isTRUE(state$tau_independent))
    return(lapply(Pt, plain))

  # Without an initial-status regression the occasion-1 distribution is the
  # one shared vector, read where the prior above reads it.
  P <- if (!is.null(state$delta_beta)) .lta_prob(.lta_log_delta(state, FALSE)) else
    matrix(as.numeric(state$delta_c[[1L]] %||% state$delta), length(w), K,
           byrow = TRUE)
  out <- vector("list", length(Pt))
  for (t in seq_along(Pt)) {
    Tr <- Pt[[t]]
    out[[t]] <- t(vapply(seq_len(K), function(k) {
      a <- w * P[, k]
      if (sum(a) > 0) colSums(Tr[[k]] * a) / sum(a) else
        colSums(Tr[[k]] * w) / sum(w)
    }, numeric(K)))
    P <- Reduce(`+`, lapply(seq_len(K), function(k) P[, k] * Tr[[k]]))
  }
  out
}

# Which transition coefficients of block `m` (origin `k` under "by_origin")
# have no finite maximum-likelihood value, as a (K - 1) x D logical matrix in
# the layout of the block's beta. A cell into which the model expects fewer
# than 0.01 cases to move, summing every case's probability of the move as if
# all of them started in that origin, is one the data put at zero (or, for the
# reference destination, makes every other destination's logit run off
# together): the climb toward its unbounded logit stops wherever the EM
# tolerance does, around logit 14 on simulated two-occasion data, so a cut
# on the probability alone misses it. Under "by_origin" that unbounds the
# whole row of that origin. Under "common" the slopes stay identified from the other origins; an intercept-type
# coefficient (intercept, `from:k`, `occ:t`: constant within each origin and
# occasion) is finite exactly when the intercept parts of the cells that are
# not at the boundary determine it, i.e. when its unit vector lies in their row
# space. Its standard error is then meaningful; otherwise the information has
# no curvature in that direction and the printed value is an artefact of where
# the climb stopped.
.lta_tau_unbounded <- function(object, m, k = NULL) {
  keep <- .lta_tau_keep(object, m)
  # A target model's destinations in the swapped order (.lta_reg_perm()),
  # the reference last, as its coefficient rows are reported.
  pr <- .lta_reg_perm(object)
  if (!is.null(pr)) keep <- keep[pr]
  K  <- length(keep)
  lt <- .lta_log_tau(object)
  occs <- if (isTRUE(object$tau_homogeneous)) seq_along(lt) else m
  w    <- object$weights_vec
  # In the regression's own categories, so a dropped destination is not an edge.
  edge <- function(t, o) colSums(exp(lt[[t]][[o]][, keep, drop = FALSE]) * w) < 0.01
  if (!is.null(k)) {
    D   <- ncol(object$Z_tau)
    out <- matrix(FALSE, K - 1L, D)
    for (t in occs) {
      e <- edge(t, k)
      out[e[-K] | e[K], ] <- TRUE
    }
    return(out)
  }
  cells <- expand.grid(o = if (is.null(object$tau_origins))
                         seq_len(object$n_statuses) else
                         .lta_tau_origin_keep(object, m), t = occs)
  Zs    <- Map(function(o, t) .lta_tau_design(object, o, t), cells$o, cells$t)
  A     <- do.call(rbind, lapply(Zs, function(Z) Z[1L, ]))
  B     <- do.call(rbind, Map(edge, cells$t, cells$o))
  const <- Reduce(`&`, lapply(Zs, function(Z)
    apply(Z, 2L, function(z) all(z == z[1L]))))
  out <- matrix(FALSE, K - 1L, ncol(A))
  rk  <- function(M) if (nrow(M)) qr(M)$rank else 0L
  for (j in seq_len(K - 1L)) {
    fin <- A[!(B[, j] | B[, K]), const, drop = FALSE]
    r0  <- rk(fin)
    for (ci in which(const)) {
      u <- as.numeric(which(const) == ci)
      out[j, ci] <- rk(rbind(fin, u)) > r0
    }
  }
  out
}

.lta_tau_cov_n_params <- function(state) {
  K  <- state$n_statuses
  mats <- if (isTRUE(state$tau_homogeneous)) 1L else state$n_times - 1L
  fr <- .lta_block_free(state, "tau_beta")
  # Per pair of occasions: with a different number of statuses at each
  # occasion the destinations and the origin dummies differ by pair.
  per <- vapply(seq_len(mats), function(m) {
    Kd <- length(.lta_tau_keep(state, m))
    D  <- ncol(.lta_tau_design(state, 1L, m))
    # A target model's fixed slopes are not parameters (.lta_target_fixed()).
    length(fr %||% seq_len((Kd - 1L) * D))
  }, integer(1))
  if (identical(state$transition_effects, "by_origin"))
    K * sum(per)
  else
    sum(per)
}

# ------------------------------------------------------------------------------
# Reporting
# ------------------------------------------------------------------------------

#' Covariate Effects in a Latent Transition Model
#'
#' @description
#' Prints how the covariates of a [`fit_lta()`] model shift who starts in
#' which status and, where fitted, who moves where. Each coefficient is a
#' multinomial logit against a reference status, named at the top of the
#' printout, and `exp(coefficient)` is the odds ratio: how much a one-unit
#' change in the covariate multiplies the odds of that status rather than
#' the reference.
#'
#' @details
#' Under `transition_effects = "common"`, each transition table lists the
#' origin-status terms (`from:k`), which give each origin row its own
#' intercept, then the covariate slopes, which every origin shares. Under
#' `"by_origin"` a separate table is printed for each origin status. Mixing
#' the two is laid out as in [`fit_lta()`]'s "Covariates on the transitions".
#'
#' A transition the fit expects almost no case to make (under 0.01 cases in
#' total) has no finite logit, and the coefficients that depend on it print
#' `NA` for their standard error, z and p. Under `"common"` the shared slopes
#' are still estimated; under `"by_origin"` the whole row of that origin is
#' marked.
#'
#' @param object A model fitted by [`fit_lta()`] with covariates or a group.
#' @param digits Number of digits to print.
#' @return `object`, invisibly.
#' @examples
#' # Does household poverty change which status a child starts in?
#' d <- ecls_reading[1:500, ]
#' fit <- fit_lta(d[, -1], n_statuses = 3, times = 4, measurement = "binary",
#'                predictors_initial = d["poverty"],
#'                n_init = 5, random_state = 1)
#' lta_covariate_summary(fit)
#' @export
lta_covariate_summary <- function(object, digits = 3) {
  .lta_covariate_print(object, digits)
}

# The binomial reading of a target model's block: one line per covariate,
# the target status's slope as the odds ratio of being in (or moving into) it
# rather than anywhere else, with its Wald interval.
.lta_target_reading <- function(est, se, cov_names, pos, target, digits) {
  D <- length(cov_names)
  i <- (pos - 1L) * D + seq_len(D)
  i <- i[!(cov_names == "Intercept" | startsWith(cov_names, "from:") |
             startsWith(cov_names, "occ:"))]
  z <- stats::qnorm(0.975)
  for (j in i)
    cat(sprintf("  Status %d vs the rest, %s: OR = %s [%s, %s]\n", target,
                cov_names[(j - 1L) %% D + 1L],
                format(round(exp(est[j]), digits)),
                format(round(exp(est[j] - z * se[j]), digits)),
                format(round(exp(est[j] + z * se[j]), digits))))
  invisible()
}

# The statuses a regression's coefficient rows belong to, in order: every
# destination but the reference (the last one, or the swapped order of
# .lta_reg_perm()).
.lta_reg_rows <- function(object, delta = FALSE, m = 1L) {
  pr <- .lta_reg_perm(object)
  if (delta && is.null(pr))
    return(seq_len(length(.lta_delta_keep(object)) - 1L))
  keep <- .lta_tau_keep(object, m)
  if (!is.null(pr)) keep <- keep[pr]
  utils::head(keep, -1L)
}

# The covariate coefficients lta_covariate_summary() prints, as one labelled
# vector with the slice of `se$vcov` it reads, for vcov(), confint() and
# wald_test(). A coefficient whose logit has no finite maximum
# (.lta_tau_unbounded()) gets NA variances, as its printed SE is NA.
.lta_structural_parameters <- function(object, fn) {
  if (is.null(object$delta_beta) && is.null(object$tau_beta) &&
      is.null(object$ri_beta))
    .stop_no_covariates(fn, object)
  if (is.null(object$se$vcov))
    stop("This model was fitted with `se = FALSE`, so there is ",
         "no covariance matrix. Refit with `se = TRUE`.",
         call. = FALSE)
  K <- object$n_statuses
  est <- numeric(0); lab <- character(0); cols <- integer(0); na <- logical(0)
  # A target model's fixed coefficients (`fr`, .lta_block_free()) have no
  # column in the vector: they are listed with a zero variance, as a value
  # held fixed has (`cols` 0 marks them).
  add <- function(name, beta, terms, rows, unbounded = NULL, fr = NULL) {
    blk <- Find(function(b) identical(b$name, name), object$se$blocks)
    if (is.null(blk)) return(invisible())
    free <- nrow(beta) - 1L
    beta <- .lta_perm_rows(beta, .lta_reg_perm(object))
    est  <<- c(est, as.vector(t(beta[seq_len(free), , drop = FALSE])))
    lab  <<- c(lab, paste0(rep(rows, each = length(terms)), ":", terms))
    cb   <- blk$cols
    if (!is.null(fr)) { cb <- integer(free * ncol(beta)); cb[fr] <- blk$cols }
    cols <<- c(cols, cb)
    na   <<- c(na, if (is.null(unbounded)) rep(FALSE, length(cb)) else
      as.vector(t(unbounded)))
  }
  if (!is.null(object$delta_beta))
    add("delta_beta", object$delta_beta, colnames(object$Z_delta),
        paste0("Initial Status ", .lta_reg_rows(object, delta = TRUE)),
        fr = .lta_block_free(object, "delta_beta"))
  fr_t <- .lta_block_free(object, "tau_beta")
  if (!is.null(object$tau_beta)) {
    by_origin <- identical(object$transition_effects, "by_origin")
    for (m in seq_along(object$tau_beta)) {
      to <- paste0("to Status ", .lta_reg_rows(object, m = m))
      occ <- if (isTRUE(object$tau_homogeneous)) "" else sprintf("(%d)", m)
      tag <- if (length(object$tau_beta) == 1L) "Transition" else
        sprintf("Transition %d", m)
      if (by_origin) {
        for (k in seq_len(K))
          add(sprintf("tau_beta%s[from %d]", occ, k), object$tau_beta[[m]][[k]],
              colnames(object$Z_tau), paste(tag, "from Status", k, to),
              .lta_tau_unbounded(object, m, k), fr = fr_t)
      } else {
        add(sprintf("tau_beta%s", occ), object$tau_beta[[m]],
            colnames(.lta_tau_design(object, 1L, m)), paste(tag, to),
            .lta_tau_unbounded(object, m), fr = fr_t)
      }
    }
  }
  if (!is.null(object$ri_beta)) {
    blk <- Find(function(b) identical(b$name, "ri_beta"), object$se$blocks)
    if (!is.null(blk)) {
      est  <- c(est, as.vector(object$ri_beta))
      lab  <- c(lab, paste0("Random intercept:", colnames(object$Z_ri)))
      cols <- c(cols, blk$cols)
      na   <- c(na, rep(FALSE, length(blk$cols)))
    }
  }
  V <- matrix(0, length(cols), length(cols))
  on <- cols > 0L
  V[on, on] <- object$se$vcov[cols[on], cols[on], drop = FALSE]
  V[na, ] <- NA_real_; V[, na] <- NA_real_
  dimnames(V) <- list(lab, lab)
  list(estimate = stats::setNames(est, lab), vcov = V,
       method = object$se$method %||% "Observed information")
}

#' @rdname vcov.mixture_model
#' @export
vcov.lta_model <- function(object, ...) {
  pe <- .lta_structural_parameters(object, "vcov")
  structure(pe$vcov, method = pe$method)
}

#' @rdname confint.mixture_model
#' @export
confint.lta_model <- function(object, parm = NULL, level = 0.95, ...) {
  .confint_from_parameters(.lta_structural_parameters(object, "confint"),
                           parm, level)
}

.lta_covariate_print <- function(object, digits) {
  if (!inherits(object, "lta_model"))
    stop("`object` must be a fitted latent transition model.", call. = FALSE)
  K <- object$n_statuses

  if (is.null(object$delta_beta) && is.null(object$tau_beta) &&
      is.null(object$ri_beta) && is.null(object$dif)) {
    message("This model has no covariates or grouping variable.")
    return(invisible(object))
  }

  cat("\n=========================================================\n")
  cat("   LATENT TRANSITION MODEL - COVARIATE EFFECTS (logits)\n")
  cat("=========================================================\n")
  if (!is.null(object$delta_beta) || !is.null(object$tau_beta)) {
    if (is.null(object$n_statuses_by_occasion))
      cat(sprintf("Reference status: %d. Coefficients are contrasts against it;\n",
                  .lta_reg_ref(object)))
    else
      cat(paste0("Reference status: the last status of each occasion. ",
                 "Coefficients are\ncontrasts against it; "))
    cat("exp(coefficient) is an odds ratio.\n")
    if (!is.null(object$target_status))
      cat(sprintf(paste0("Status %d against the rest: the other statuses' ",
                         "slopes are held at 0\n(`target_status`, ?fit_lta).\n"),
                  object$target_status))
  }

  # Coefficient table with Wald tests. The standard errors come from `se$vcov`
  # whenever the fit has one, never from the Hessian stored by the M-step:
  # that is the complete-data curvature of the structural block alone, which
  # treats the statuses as observed, and on a one-step fit it gave standard
  # errors 30-46% too small. `se$vcov` is the observed information over the
  # whole vector (one-step), the two-step variance of R/twostep_variance.R,
  # which also carries the measurement parameters the second step held fixed,
  # or the corrected three-step variance; each is stored in the packing order,
  # one contiguous slice per block. The M-step Hessian, which covers the free
  # classes only, packed row-major by class, is the fallback for a fit fitted
  # with `se = FALSE`. Looked up by the block's own
  # name so that the two descriptions of the vector -- the one the scores use
  # and the one printed here -- cannot be matched up by position and drift.
  ts_block <- function(name) {
    if (is.null(object$se$vcov)) return(NULL)
    blk <- Find(function(b) identical(b$name, name), object$se$blocks)
    if (is.null(blk)) return(NULL)
    object$se$vcov[blk$cols, blk$cols, drop = FALSE]
  }

  # `unbounded` (.lta_tau_unbounded()) marks the coefficients whose logit has
  # no finite maximum; their standard error is not printed.
  # `fr` (.lta_block_free()) marks a target model's free coefficients; the
  # others are held at 0, print as "(fixed)" and have no standard error.
  n_unbounded <- 0L
  show_block <- function(beta, hessian, cov_names, row_lab, V = NULL,
                         unbounded = NULL, fr = NULL) {
    free <- nrow(beta) - 1L
    D    <- ncol(beta)
    if (is.null(V))
      V  <- if (is.null(hessian)) NULL else tryCatch(.pinv_scaled(-hessian),
                                                    error = function(e) NULL)
    se   <- if (is.null(V)) rep(NA_real_, free * D) else
      sqrt(pmax(diag(V), 0))
    fixed <- rep(FALSE, free * D)
    if (!is.null(fr)) {
      fixed[-fr] <- TRUE
      # se$vcov's block covers the free coefficients only; the Hessian
      # fallback is on the full layout already.
      if (length(se) == length(fr)) {
        s0 <- rep(NA_real_, free * D); s0[fr] <- se; se <- s0
      }
      se[fixed] <- NA_real_
    }
    if (!is.null(unbounded)) {
      drop <- as.vector(t(unbounded))
      se[drop] <- NA_real_
      n_unbounded <<- n_unbounded + sum(drop)
    }
    beta <- .lta_perm_rows(beta, .lta_reg_perm(object))
    est  <- as.vector(t(beta[seq_len(free), , drop = FALSE]))
    z    <- est / se
    out  <- data.frame(
      Status      = rep(row_lab, each = D),
      Term        = paste0(rep(cov_names, times = free),
                           ifelse(fixed, " (fixed)", "")),
      Estimate    = round(est, digits),
      SE          = round(se, digits),
      z           = round(z, 2),
      p           = format.pval(2 * stats::pnorm(-abs(z)), digits = 3, eps = 1e-16),
      OR          = round(exp(est), digits)
    )
    print(out, row.names = FALSE)
    if (!is.null(fr)) .lta_target_reading(est, se, cov_names,
                                          match(object$target_status,
                                                .lta_reg_rows(object)),
                                          object$target_status, digits)
  }

  if (!is.null(object$delta_beta)) {
    cat("\nPREDICTING LATENT STATUS AT THE FIRST OCCASION\n")
    show_block(object$delta_beta, object$delta_hessian,
               colnames(object$Z_delta),
               paste0("Status ", .lta_reg_rows(object, delta = TRUE)),
               V = ts_block("delta_beta"),
               fr = .lta_block_free(object, "delta_beta"))
  }

  if (!is.null(object$tau_beta)) {
    cat("\nPREDICTING TRANSITIONS\n")
    if (isTRUE(object$tau_occasion_free_intercepts) && object$n_times > 2L)
      cat("The `occ:t` terms are occasion contrasts against the first ",
          "occasion, which\nis the reference: occasion t's intercept is ",
          "Intercept + occ:t. The slopes\nare shared across occasions.\n",
          sep = "")
    by_origin <- identical(object$transition_effects, "by_origin")
    for (m in seq_along(object$tau_beta)) {
      to_lab <- paste0("to Status ", .lta_reg_rows(object, m = m))
      tag <- if (length(object$tau_beta) == 1L) "all occasions" else
        sprintf("occasion %d -> %d", m, m + 1L)
      cat(sprintf("\n  [%s]\n", tag))
      # The block names are .lta_score_matrix()'s own (R/lta.R): the occasion
      # index is dropped when one transition matrix covers every interval.
      occ <- if (isTRUE(object$tau_homogeneous)) "" else sprintf("(%d)", m)
      if (by_origin) {
        for (k in seq_len(K)) {
          cat(sprintf("\n    from Status %d:\n", k))
          show_block(object$tau_beta[[m]][[k]], object$tau_hessian[[m]][[k]],
                     colnames(object$Z_tau),
                     to_lab,
                     V = ts_block(sprintf("tau_beta%s[from %d]", occ, k)),
                     unbounded = .lta_tau_unbounded(object, m, k),
                     fr = .lta_block_free(object, "tau_beta"))
        }
      } else {
        show_block(object$tau_beta[[m]], object$tau_hessian[[m]],
                   colnames(.lta_tau_design(object, 1L, m)),
                   to_lab,
                   V = ts_block(sprintf("tau_beta%s", occ)),
                   unbounded = .lta_tau_unbounded(object, m),
                   fr = .lta_block_free(object, "tau_beta"))
      }
    }
    if (n_unbounded > 0L)
      cat("\nSE NA: the fit expects almost no case to make a transition this",
          "coefficient\ndepends on, so its logit has no finite maximum and",
          "no standard error. The\nother coefficients' standard errors are",
          "unaffected.\n")
  }

  if (!is.null(object$ri_beta)) {
    cat("\nPREDICTING THE RANDOM INTERCEPT (linear regression, residual variance fixed at 1)\n")
    cat("The factor's sign is fixed by making the largest loading positive;\n")
    cat("reversing that convention reverses every coefficient here.\n")
    est <- as.vector(object$ri_beta)
    se  <- rep(NA_real_, length(est))
    if (!is.null(object$se) && !is.null(object$se$vcov)) {
      blk <- Find(function(b) identical(b$name, "ri_beta"), object$se$blocks)
      if (!is.null(blk))
        se <- sqrt(pmax(diag(object$se$vcov)[blk$cols], 0))
    }
    z   <- est / se
    out <- data.frame(
      Term     = colnames(object$Z_ri),
      Estimate = round(est, digits),
      SE       = round(se, digits),
      z        = round(z, 2),
      p        = format.pval(2 * stats::pnorm(-abs(z)), digits = 3, eps = 1e-16)
    )
    print(out, row.names = FALSE)
  }
  if (!is.null(object$dif)) {
    cat("\nDIRECT COVARIATE EFFECTS ON THE INDICATORS (measurement non-invariance)\n")
    cat("A non-zero coefficient means the item behaves differently at that\n")
    cat("covariate value for people in the same latent status -- measurement\n")
    cat("non-invariance. The item probabilities elsewhere in this output are\n")
    cat("those of a case with every `predictors_items` covariate at zero.\n")
    dif  <- object$dif
    D    <- ncol(dif$Zu)
    J    <- dim(dif$beta)[2]
    nms  <- dif$names %||% paste0("V", seq_len(D))
    itn  <- object$longitudinal$item_names %||% paste("Item", seq_len(J))
    # The block columns are packed status-fastest, covariate-slowest, which is
    # the order .lta_par_pack()'s `dif` arm writes them in.
    est <- se <- numeric(0); lab_i <- lab_k <- lab_t <- character(0)
    # A uniform slope is one row labelled "all"; an item the list form left
    # out has no row.
    mode <- .lta_dif_mode(dif)
    for (j in seq_len(J)) {
      len <- .lta_dif_len(dif, j)
      if (len == 0L) next
      blk <- if (is.null(object$se)) NULL else
        Find(function(b) identical(b$name, sprintf("dif[item %d]", j)),
             object$se$blocks)
      se_j <- if (is.null(blk)) rep(NA_real_, len) else
        sqrt(pmax(diag(object$se$vcov)[blk$cols], 0))
      est <- c(est, .lta_dif_pack(dif, j))
      se  <- c(se, se_j)
      lab_i <- c(lab_i, rep(itn[j], len))
      for (d in seq_len(D)) {
        if (mode[j, d] == 1L) {
          lab_k <- c(lab_k, "all"); lab_t <- c(lab_t, nms[d])
        } else if (mode[j, d] == 2L) {
          lab_k <- c(lab_k, paste("Status", seq_len(K)))
          lab_t <- c(lab_t, rep(nms[d], K))
        }
      }
    }
    z <- est / se
    print(data.frame(
      Item     = lab_i,
      Status   = lab_k,
      Term     = lab_t,
      Estimate = round(est, digits),
      SE       = round(se, digits),
      z        = round(z, 2),
      p        = format.pval(2 * stats::pnorm(-abs(z)), digits = 3, eps = 1e-16),
      OR       = round(exp(est), digits)
    ), row.names = FALSE)
  }

  if (isTRUE(object$se$twostep))
    cat("\nStandard errors are the two-step (pseudo-maximum-likelihood) ones:\n",
        "the curvature of the full likelihood in these coefficients, plus the\n",
        "sampling uncertainty of the measurement parameters held fixed in\n",
        "step 2. See `?fit_lta`.\n", sep = "")
  if (isTRUE(object$se$threestep))
    cat("\nStandard errors are the three-step (pseudo-maximum-likelihood) ones:\n",
        "the curvature of step 3's likelihood in these coefficients, plus the\n",
        "sampling uncertainty of the step-1 estimates the classification\n",
        "error was computed from. See `?fit_lta`.\n", sep = "")
  cat("\n=========================================================\n")
  invisible(object)
}
