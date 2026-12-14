# ==============================================================================
# Latent Transition Analysis - EM engine (forward-backward / Baum-Welch)
# ==============================================================================
#
# In a latent transition model a person occupies a latent *status* at each
# occasion and may move between statuses. Writing S_1..S_T for the statuses,
#
#   P(y_i) = Σ_{s_1..s_T} δ_{s_1} Π_{t=2..T} τ_{t, s_t | s_{t-1}}
#                                 Π_{t=1..T} Π_j ρ_{j t | s_t}(y_ijt)
#
# with δ the latent status prevalences at Time 1, τ_t the transition matrix from
# occasion t-1 to t, and ρ the item-response parameters (Collins & Lanza, 2010,
# sec. 7.5).
#
# The sum runs over K^T status sequences and is never evaluated directly: the
# E-step is the forward-backward recursion, and EM built on it is the Baum-Welch
# algorithm. This model cannot use the engine in em_core.R, whose e_step()
# assumes a single K-valued latent variable with an n x K posterior. Here the
# E-step yields a posterior per occasion (γ) and a posterior over consecutive
# status pairs (ξ); it is ξ that identifies the transitions.
#
# The measurement models are reused rather than rebuilt. The emission term at
# occasion t is log_likelihood(<measurement model>, X_t), so binary, polytomous,
# continuous and mixed indicators all work unchanged, and the "_nan" variants
# supply FIML: an occasion at which a case has no observed item contributes a
# flat term, which is the correct treatment of wave attrition. Across-time
# equality constraints on ρ use the same time_blocks code as fit_rmlca().

# ------------------------------------------------------------------------------
# E-step
# ------------------------------------------------------------------------------

# Emission log-densities, one n x K matrix per occasion.
.lta_emission_loglik <- function(mm, X) {
  J <- mm$n_items
  out <- lapply(seq_len(mm$n_times), function(t)
    log_likelihood(mm$models[[t]], X[, .time_block_cols(t, J), drop = FALSE]))
  # A distal outcome on the three-step's last occasion (R/lta_distal.R) rides
  # in the trailing columns and adds its factor to that occasion's emission.
  # An outcome on the chain class enters per class instead
  # (.lta_distal_terms()), so it is left out here.
  # The BCH step 3's outcome (`bch`) is fitted on the path weights and is
  # no part of any emission.
  if (!is.null(mm$distal) && (mm$distal$on %||% "last") == "last" &&
      !isTRUE(mm$distal$bch)) {
    Tn <- mm$n_times
    out[[Tn]] <- out[[Tn]] + .lta_distal_loglik(
      mm$distal, X[, .lta_distal_cols(mm), drop = FALSE])
  }
  out
}

# Forward-backward.
#
# Returns the per-case log-likelihood, the occasion-wise posteriors γ, and the
# weighted pairwise transition counts Ξ_t[k, l] = Σ_i w_i P(S_t = k, S_{t+1} = l | y_i).
#
# `log_delta` is either a length-K vector or, when covariates predict the initial
# status, an n x K matrix. Each element of `log_tau` is either a K x K matrix or,
# when covariates predict transitions, a list of K matrices of size n x K (one
# per origin status). The three helpers in .lta_fb_log() hide that distinction
# so its recursions are written once.
#
# Which recursion to run. The scaled one below is the same arithmetic done in
# the probability domain, and it is a great deal faster because the whole inner
# loop becomes one matrix product per occasion; it needs one shared K x K
# transition matrix per occasion to be a matrix product at all, so a model whose
# transitions depend on covariates -- where `log_tau[[t]]` is a list of K
# matrices of size n x K -- stays on the log-domain recursion. The two are
# checked against each other in tests/testthat/test-lta-forward-backward.R.
.lta_forward_backward <- function(logB, log_delta, log_tau, weights,
                                  keep_pairwise = FALSE) {
  # A table may arrive as probabilities only (.lta_log_tau(logs = FALSE)), so
  # its shape is read off them.
  Tp <- .lta_prob(log_tau)
  shared <- !length(Tp) || !any(vapply(Tp, is.list, logical(1)))
  fb <- .lta_fb_scaled(logB, log_delta, log_tau, weights, keep_pairwise)
  # Case-varying transitions can be extreme enough (a covariate slope far out)
  # that a case's scaled alpha underflows to zero where its log-space one does
  # not; the log-space recursion then answers for the whole pass.
  # (Deferred logarithms are taken here, and the probabilities a covariate
  # table carries dropped: in log space they would only ride along into every
  # posterior built from it.)
  if (!shared && !all(is.finite(fb$ll))) {
    log_delta <- .lta_logs(log_delta); attr(log_delta, "prob") <- NULL
    .lta_fb_log(logB, log_delta, .lta_logs(log_tau), weights, keep_pairwise)
  } else fb
}

# The scaled forward-backward recursion (Rabiner 1989, sec. V.A; the device is
# Levinson, Rabiner & Sondhi's). alpha and beta are carried as probabilities,
# normalised at every occasion by a scaling constant c_t, and the case
# log-likelihood is the sum of log c_t. Nothing here is an approximation: the
# scaling constants cancel exactly out of every posterior and reappear exactly
# in the log-likelihood.
#
# Why it is worth having a second recursion. Part 42's profile put
# .lta_forward_backward() at 78% of an LTA fit's total time with exp() alone at
# 28% of self time, and the log-domain form is why: it makes 2 * K * (Tn - 1)
# logsumexp() calls per pass, one per destination status per occasion in each
# direction, plus one exp() of an n x K block per (occasion, origin) in the
# pairwise accumulation. Here each of those becomes a single matrix product.
#
# Underflow, which is the thing a probability-domain recursion is usually
# accused of, is handled where it arises rather than by staying in logs: each
# occasion's emission matrix has its own row maximum factored out before it is
# exponentiated, and those factors are additive in the log-likelihood, so a
# model with fifty items is as safe as one with five. The per-occasion
# normalisation then keeps alpha away from zero for the rest of the recursion,
# which is exactly what the scaling device is for.
#
# A covariate-transition model gives each case its own transition matrix
# (`log_tau[[t]]` a list over origins of n x K matrices). The recursion is the
# same, with each matrix product written as a sum over origins of a column
# times that origin's n x K block: K multiplications where the log-space form
# makes K logsumexp() calls of an n x K exponential each. On the ENPOL joint
# models that was a third of the two-step finish.
.lta_fb_scaled <- function(logB, log_delta, log_tau, weights,
                           keep_pairwise = FALSE) {
  Tn <- length(logB)
  n  <- nrow(logB[[1]])
  K  <- ncol(logB[[1]])

  B  <- vector("list", Tn)
  mB <- matrix(0, n, Tn)
  for (t in seq_len(Tn)) {
    m <- .row_max(logB[[t]])
    # A case with no admissible status at this occasion has a row of -Inf. Its
    # log-likelihood is -Inf either way; zeroing the offset only keeps the
    # subtraction from producing NaN before that conclusion is reached.
    m[!is.finite(m)] <- 0
    mB[, t]  <- m
    B[[t]]   <- exp(logB[[t]] - m)
  }
  # A covariate model's tables arrive with their probabilities attached
  # (.lta_prob(), R/lta_covariates.R), so they are not exponentiated back.
  Tau <- .lta_prob(log_tau)
  # a %*% Tau[[t]] and g %*% t(Tau[[t]]), row by row where Tau varies by case.
  fwd <- function(a, t) {
    Tt <- Tau[[t]]
    if (!is.list(Tt)) return(a %*% Tt)
    x <- a[, 1L] * Tt[[1L]]
    for (k in seq_len(K)[-1L]) x <- x + a[, k] * Tt[[k]]
    x
  }
  bwd <- function(g, t) {
    Tt <- Tau[[t]]
    if (!is.list(Tt)) return(g %*% t(Tt))
    x <- matrix(0, n, K)
    for (k in seq_len(K)) x[, k] <- rowSums(Tt[[k]] * g)
    x
  }

  d1 <- .lta_prob(log_delta)
  if (!is.matrix(d1)) d1 <- matrix(d1, n, K, byrow = TRUE)

  la <- vector("list", Tn)
  cs <- matrix(0, n, Tn)
  x  <- d1 * B[[1]]
  cs[, 1] <- rowSums(x)
  csafe   <- function(v) ifelse(v > 0, v, 1)
  la[[1]] <- x / csafe(cs[, 1])
  if (Tn > 1L) for (t in 2:Tn) {
    x <- fwd(la[[t - 1]], t - 1L) * B[[t]]
    cs[, t] <- rowSums(x)
    la[[t]] <- x / csafe(cs[, t])
  }

  ll <- rowSums(log(cs)) + rowSums(mB)

  lb <- vector("list", Tn)
  lb[[Tn]] <- matrix(1, n, K)
  if (Tn > 1L) for (t in (Tn - 1):1)
    lb[[t]] <- bwd(B[[t + 1]] * lb[[t + 1]], t) / csafe(cs[, t + 1])

  gamma <- lapply(seq_len(Tn), function(t) la[[t]] * lb[[t]])

  xi   <- vector("list", max(Tn - 1L, 0L))
  pair <- if (keep_pairwise) vector("list", max(Tn - 1L, 0L)) else NULL
  if (Tn > 1L) for (t in seq_len(Tn - 1L)) {
    # G[i, l] is everything downstream of the transition into l, already
    # divided by its scaling constant, so the pairwise probability is
    # alpha_t[i, k] * Tau[k, l] * G[i, l] and the totals are one matrix product.
    G <- (B[[t + 1]] * lb[[t + 1]]) / csafe(cs[, t + 1])
    if (is.list(Tau[[t]])) {
      blocks <- lapply(seq_len(K), function(k) Tau[[t]][[k]] * G * la[[t]][, k])
      # A caller keeping the blocks forms its own totals from them
      # (.lta_pair_counts()), so they are not formed here as well.
      if (keep_pairwise) pair[[t]] <- blocks else
        xi[[t]] <- do.call(rbind, lapply(blocks, function(b) colSums(b * weights)))
      next
    }
    xi[[t]] <- Tau[[t]] * (t(la[[t]] * weights) %*% G)
    if (keep_pairwise)
      pair[[t]] <- lapply(seq_len(K), function(k)
        sweep(G, 2, Tau[[t]][k, ], "*") * la[[t]][, k])
  }

  list(ll = ll, gamma = gamma, xi = xi, pairwise = pair)
}

# The same recursion in log space, kept for the covariate-transition case the
# scaled form cannot express as a matrix product, and as the reference the
# scaled form is checked against.
#
# The pairwise term is accumulated one (k, l) pair at a time: each element is a
# probability, so its logarithm is non-positive and exponentiating is safe,
# while never materialising an n x K x K array.
.lta_fb_log <- function(logB, log_delta, log_tau, weights,
                        keep_pairwise = FALSE) {
  Tn <- length(logB)
  n  <- nrow(logB[[1]])
  K  <- ncol(logB[[1]])

  # Log-transition into destination l, as an n x K matrix over origin statuses.
  tau_to <- function(t, l) {
    LT <- log_tau[[t]]
    if (is.list(LT))
      do.call(cbind, lapply(seq_len(K), function(k) LT[[k]][, l]))
    else matrix(LT[, l], n, K, byrow = TRUE)
  }
  # Log-transitions out of origin k, as an n x K matrix over destinations.
  tau_from <- function(t, k) {
    LT <- log_tau[[t]]
    if (is.list(LT)) LT[[k]] else matrix(LT[k, ], n, K, byrow = TRUE)
  }

  la <- vector("list", Tn)
  lb <- vector("list", Tn)

  la[[1]] <- if (is.matrix(log_delta)) logB[[1]] + log_delta else
    sweep(logB[[1]], 2, log_delta, "+")
  if (Tn > 1L) for (t in 2:Tn) {
    prev <- la[[t - 1]]
    m <- matrix(0, n, K)
    for (l in seq_len(K))
      m[, l] <- logsumexp(prev + tau_to(t - 1L, l), MARGIN = 1)
    la[[t]] <- m + logB[[t]]
  }

  lb[[Tn]] <- matrix(0, n, K)
  if (Tn > 1L) for (t in (Tn - 1):1) {
    nxt <- logB[[t + 1]] + lb[[t + 1]]
    m <- matrix(0, n, K)
    for (k in seq_len(K))
      m[, k] <- logsumexp(nxt + tau_from(t, k), MARGIN = 1)
    lb[[t]] <- m
  }

  ll <- logsumexp(la[[Tn]], MARGIN = 1)          # length n

  gamma <- lapply(seq_len(Tn), function(t)
    exp(la[[t]] + lb[[t]] - ll))

  xi   <- vector("list", max(Tn - 1L, 0L))
  pair <- if (keep_pairwise) vector("list", max(Tn - 1L, 0L)) else NULL
  if (Tn > 1L) for (t in seq_len(Tn - 1L)) {
    emit_next <- logB[[t + 1]] + lb[[t + 1]]     # n x K
    Xi_t <- matrix(0, K, K)
    pair_t <- if (keep_pairwise) vector("list", K) else NULL
    for (k in seq_len(K)) {
      base_k <- la[[t]][, k] - ll
      block  <- exp(sweep(emit_next, 1, base_k, "+") + tau_from(t, k))
      Xi_t[k, ] <- colSums(block * weights)
      if (keep_pairwise) pair_t[[k]] <- block
    }
    xi[[t]] <- Xi_t
    if (keep_pairwise) pair[[t]] <- pair_t
  }

  list(ll = ll, gamma = gamma, xi = xi, pairwise = pair)
}

# ------------------------------------------------------------------------------
# M-step pieces
# ------------------------------------------------------------------------------

# Normalise a vector of expected counts into probabilities with a Dirichlet
# prior of total mass `alpha` spread evenly over the admissible cells, then
# re-impose any structural zeros. LTA on sparse tables reaches boundary
# solutions routinely; this is the standard smoothing remedy (Collins & Lanza,
# sec. 6.11).
#
# Two choices here are deliberate and both are sourced.
#
# The mass is one pseudo-case per conditional table, not per cell and not per
# row. Chung, Lanza & Loken (2008) put a Dirichlet with constant
# hyper-parameter 1/L on the joint class-membership probabilities - "adding just
# one observation to each class at time 1" - and under a prior of that shape the
# boundary solutions ML produces at n = 100 disappear with lower RMSE. The
# add-one-per-cell family (Jeffreys, Laplace, Goodman's add-2) is markedly worse
# on sparse transition structures, which is Fienberg & Holland's (1973) own
# finding about adding 2 to every cell of a large sparse table. Until 2026-08-31
# the mass here was one pseudo-case per *row*, which is K times the mass a
# transition matrix should receive when `alpha` is the mass for the whole
# conditional table; `patterns` below is what fixes that, and `### 41.1
# re-opened` in internal/ROADMAP.md records the measurement.
#
# The spread is even, not proportional to the destinations' marginal. That is
# the opposite of the measurement model's prior (m_step.bernoulli(), which
# centres on the item's observed marginal) and the difference is not an
# inconsistency. Fienberg & Holland (1973, sec. 6) shrink a cross-classified
# table toward its independence fit, and their risk contours show that target
# winning near an odds ratio of 1 and losing ground as the table departs from
# independence. A transition matrix departs from independence about as far as a
# table can: the destination marginal is dominated by the prevalent status, so
# shrinking a rare origin row toward it asserts that everyone moves there. Even
# is uninformative; marginal would be confidently wrong. The dilution argument
# that makes the marginal form right for the item-response probabilities does
# not apply either - a transition row has K cells however many items, occasions
# or cases the model has.
#
# `patterns` is the number of distinct predictor patterns the conditional
# distribution being normalised is estimated for -- 1 for a marginal
# distribution, K for a transition matrix's rows, K * C when a latent class sits
# above the chain as well. `alpha` is the mass for the WHOLE conditional table,
# so a row of it receives `alpha / patterns` and a cell of that row
# `alpha / (patterns * sum(allowed))`, so `alpha` is spread over every cell of
# every row the conditional table has, and in a chained LTA the previous
# status is one of the predictors. Until 2026-08-31 `patterns` was effectively
# 1 here, so a transition matrix received K times the mass it should have --
# see `### 41.1 re-opened` in internal/ROADMAP.md.
.lta_normalise <- function(counts, alpha, allowed = NULL, patterns = 1L) {
  if (is.null(allowed)) allowed <- rep(TRUE, length(counts))
  if (!any(allowed)) return(rep(1 / length(counts), length(counts)))
  out <- numeric(length(counts))
  prior <- alpha / (patterns * sum(allowed))
  num <- counts[allowed] + prior
  out[allowed] <- num / sum(num)
  out
}

# ------------------------------------------------------------------------------
# Latent classes above the chain
# ------------------------------------------------------------------------------
#
# A mixture latent Markov model puts a second latent variable above the chain: C
# classes, each with its own initial distribution and its own transition
# matrices, sharing one measurement model (Vermunt, "Mover-Stayer Models"; van
# de Pol & Langeheine, 1990),
#
#   P(y_i) = Σ_c π_c · P(y_i | class c)
#
# where each P(y_i | class c) is the ordinary latent Markov likelihood already
# implemented above. The mover-stayer model is the case where one class's
# transition matrix is the identity, which needs no new machinery at all: the
# `tau_allowed` mask that carries `forbidden_transitions` already forces it,
# since .lta_normalise() over a single admissible cell returns exactly 1.
#
# The E-step is therefore *unchanged* - .lta_forward_backward() is simply run
# once per class. `.lta_class_state()` below is what makes that literal: it
# swaps in one class's parameters and hands back something with the shape the
# single-chain code already expects, so .lta_log_delta() and .lta_log_tau() do
# not know that classes exist.
#
# The per-class parameters live in `delta_c`, `tau_c` and `tau_allowed_c`, which
# are lists indexed by class. `.lta_pack()` writes them back out to `delta`,
# `tau` and `tau_allowed` at the end of a fit: for a single class those are the
# vector and list of matrices they have always been, so nothing downstream
# changes, and for several they gain a leading class index.

.lta_class_state <- function(state, c) {
  state$delta       <- state$delta_c[[c]]
  state$tau         <- state$tau_c[[c]]
  state$tau_allowed <- state$tau_allowed_c[[c]]
  state
}

.lta_pack <- function(state) {
  if (state$n_classes == 1L) {
    state$delta       <- state$delta_c[[1]]
    state$tau         <- state$tau_c[[1]]
    state$tau_allowed <- state$tau_allowed_c[[1]]
    state$class_weights <- NULL
  } else {
    state$delta <- do.call(rbind, state$delta_c)
    dimnames(state$delta) <- list(
      paste("Class", seq_len(state$n_classes)),
      paste("Status", seq_len(state$n_statuses)))
    state$tau         <- state$tau_c
    state$tau_allowed <- state$tau_allowed_c
    names(state$class_weights) <- paste("Class", seq_len(state$n_classes))
  }
  state
}

# ------------------------------------------------------------------------------
# Global (Viterbi) decoding
# ------------------------------------------------------------------------------
#
# .lta_forward_backward() answers "what is the marginal status at occasion t?",
# one occasion at a time; the most probable status at every occasion need not
# be a sequence the model gives any probability at all, if the transition
# between two locally-favoured statuses happens to be forbidden or merely
# unlikely. Viterbi decoding instead finds the single most probable *sequence*
# S_1..S_T, replacing the forward recursion's sum over origin statuses with a
# max: same tau_from() shape as .lta_forward_backward(), max instead of
# logsumexp forward, then a backward trace of which origin fed each maximum.
.lta_viterbi_one <- function(logB, log_delta, log_tau) {
  Tn <- length(logB)
  n  <- nrow(logB[[1]])
  K  <- ncol(logB[[1]])

  tau_from <- function(t, k) {
    LT <- log_tau[[t]]
    if (is.list(LT)) LT[[k]] else matrix(LT[k, ], n, K, byrow = TRUE)
  }
  row_max <- function(m) do.call(pmax, as.data.frame(m))

  lp <- vector("list", Tn)
  lp[[1]] <- if (is.matrix(log_delta)) logB[[1]] + log_delta else
    sweep(logB[[1]], 2, log_delta, "+")
  if (Tn > 1L) for (t in 2:Tn) {
    prev <- lp[[t - 1]]
    m <- matrix(0, n, K)
    for (l in seq_len(K)) {
      cand <- matrix(0, n, K)
      for (k in seq_len(K)) cand[, k] <- prev[, k] + tau_from(t - 1L, k)[, l]
      m[, l] <- row_max(cand)
    }
    lp[[t]] <- m + logB[[t]]
  }

  path <- matrix(0L, n, Tn)
  path[, Tn] <- max.col(lp[[Tn]], ties.method = "first")
  if (Tn > 1L) for (t in (Tn - 1L):1L) {
    nxt  <- path[, t + 1L]
    cand <- matrix(0, n, K)
    for (k in seq_len(K))
      cand[, k] <- lp[[t]][, k] + tau_from(t, k)[cbind(seq_len(n), nxt)]
    path[, t] <- max.col(cand, ties.method = "first")
  }
  list(path = path, logp = row_max(lp[[Tn]]))
}

# With more than one latent class, decoding has to consider class and path
# jointly rather than plugging the marginal modal class into its own chain's
# best path: the two questions are not separable, since which chain a case
# most plausibly followed depends on which class it is in. Running the single-
# chain recursion once per class and taking the per-case maximum over
# (class, path) together is exact and needs no further convention.
.lta_viterbi <- function(state) {
  C    <- state$n_classes %||% 1L
  logB <- .lta_emission_loglik(state$mm, state$data)

  if (C == 1L) {
    v <- .lta_viterbi_one(logB, .lta_log_delta(state), .lta_log_tau(state))
    return(list(path = v$path, logp = v$logp, class = NULL))
  }

  dt  <- .lta_distal_terms(state, state$data)
  per <- lapply(seq_len(C), function(c) {
    st <- .lta_class_state(state, c)
    v  <- .lta_viterbi_one(.lta_distal_logB(logB, dt, c, state$n_statuses),
                           .lta_log_delta(st), .lta_log_tau(st))
    v$logp <- v$logp + log(pmax(state$class_weights[c], 1e-300))
    if (!is.null(dt) && dt$on == "chain") v$logp <- v$logp + dt$L[, c]
    v
  })
  L   <- do.call(cbind, lapply(per, `[[`, "logp"))
  cls <- max.col(L, ties.method = "first")
  path <- matrix(0L, nrow(L), state$n_times)
  for (c in seq_len(C)) {
    i <- cls == c
    if (any(i)) path[i, ] <- per[[c]]$path[i, , drop = FALSE]
  }
  list(path = path, logp = L[cbind(seq_len(nrow(L)), cls)], class = cls)
}

# ------------------------------------------------------------------------------
# One EM run from the current parameter values
# ------------------------------------------------------------------------------
.lta_em <- function(state, X, max_iter = 1000, tol = 1e-8, alpha = 1.0) {
  w  <- state$weights_vec
  Tn <- state$n_times
  K  <- state$n_statuses
  C  <- state$n_classes
  n  <- nrow(X)

  prev_obj <- -Inf
  converged <- FALSE
  n_iter <- 0L
  tau_stale <- FALSE

  has_delta_cov <- !is.null(state$Z_delta)
  has_tau_cov   <- !is.null(state$Z_tau)
  # With several classes the transition counts have to be re-aggregated with the
  # class posterior folded into the weights, so the recursion is asked to keep
  # its unweighted pairwise blocks rather than the totals it would form itself.
  keep_pair <- has_tau_cov || C > 1L

  # One E-step across all classes: the per-class posteriors, the class
  # posterior, and the case log-likelihood of the mixture.
  e_step <- function(state, keep = keep_pair) {
    if (!is.null(state$ri)) return(.lta_ri_e_step(state, X, w))
    logB <- .lta_emission_loglik(state$mm, X)
    dt   <- .lta_distal_terms(state, X)
    es <- lapply(seq_len(C), function(c) {
      sub <- .lta_class_state(state, c)
      .lta_forward_backward(.lta_distal_logB(logB, dt, c, K),
                            .lta_log_delta(sub, FALSE),
                            .lta_log_tau(sub, FALSE), w, keep_pairwise = keep)
    })
    if (C == 1L)
      return(list(es = es, post = matrix(1, n, 1L), ll = es[[1]]$ll))

    lp <- vapply(seq_len(C), function(c) es[[c]]$ll, numeric(n))
    lp <- .lta_distal_lp(lp, dt)
    lp <- sweep(lp, 2, log(pmax(state$class_weights, 1e-300)), "+")
    ll <- logsumexp(lp, MARGIN = 1)
    list(es = es, post = exp(lp - ll), ll = ll)
  }

  # EM is stopped on the objective it climbs -- the plain log-likelihood plus
  # the M-step's own prior -- not on the log-likelihood alone. Where that
  # objective cannot be written down exactly (.lta_log_prior() says so by
  # returning NA) the rule falls back to the plain log-likelihood. The item
  # marginals behind the measurement term are formed once here; support cannot
  # change during the loop, so it is settled once too.
  prior_marg <- if (alpha > 0 || .bayes_alpha(state$mm$models[[1]],
                                              "categorical") > 0)
    tryCatch(.lta_prior_marginals(state, X), error = function(e) NULL) else NULL
  obj_of <- function(st, ll) {
    lp <- .lta_log_prior(st, X, alpha, prior_marg)
    if (is.na(lp)) ll else ll + lp
  }
  use_pen <- !is.na(.lta_log_prior(state, X, alpha, prior_marg))

  for (iter in seq_len(max_iter)) {
    E <- e_step(state)
    cur_ll <- sum(w * E$ll)
    # `state` here is still the point that produced `E`, so the prior and the
    # log-likelihood are read at the same parameters.
    cur_obj <- if (use_pen) obj_of(state, cur_ll) else cur_ll

    if (iter > 1L) {
      change <- cur_obj - prev_obj
      if (!is.na(change) &&
          (abs(change) < tol ||
           abs(change / max(abs(prev_obj), 1e-9)) < tol)) {
        converged <- TRUE
        n_iter <- iter
        break
      }
    }
    prev_obj <- cur_obj
    n_iter  <- iter

    # --- class weights --------------------------------------------------------
    if (C > 1L)
      state$class_weights <- .lta_normalise(colSums(E$post * w), alpha)

    # A tied initial-status distribution pools the raw (pre-normalisation)
    # occasion-1 responsibilities across every class into one shared table,
    # the same "sum sufficient statistics, normalise once, broadcast back"
    # trick `tau_homogeneous` below already does across occasions instead of
    # across classes. Computed once here, ahead of the per-class loop, since
    # it needs every class's `gamma[[1]]` before any of them can be assigned.
    if (isTRUE(state$tie_initial_status) && C > 1L && !has_delta_cov) {
      raw <- Reduce(`+`, lapply(seq_len(C), function(c) {
        wc <- w * E$post[, c]
        colSums(E$es[[c]]$gamma[[1]] * wc)
      }))
      delta_tied <- .lta_normalise(raw, alpha, patterns = 1L)
    }

    for (c in seq_len(C)) {
      es <- E$es[[c]]
      # Everything this class learns is weighted by the posterior probability
      # that a case belongs to it; with one class that factor is 1 throughout
      # and the arithmetic below is the single-chain M-step unchanged.
      wc <- if (C == 1L) w else w * E$post[, c]

      # --- initial status prevalences ----------------------------------------
      # The covariate M-steps set `delta` and `tau` themselves - they are the
      # average of a case-level regression rather than a normalised count - so
      # their answers are mirrored into the per-class slots that everything
      # downstream now reads. Covariates and several classes are mutually
      # exclusive (fit_lta() refuses the combination), so `c` is always 1 here.
      if (has_delta_cov) {
        state <- .lta_mstep_delta_cov(state, es$gamma[[1]], augment = alpha > 0,
                                       alpha = alpha, newton = "one")
        state$delta_c[[c]] <- state$delta
      } else if (isTRUE(state$tie_initial_status) && C > 1L) {
        state$delta_c[[c]] <- delta_tied
      } else {
        # With a latent class above the chain the initial-status distribution is
        # itself conditional on that class, so the prior mass is shared over the
        # C patterns. With one class this is the marginal case and `patterns` is
        # 1, which is what it has always been.
        state$delta_c[[c]] <- .lta_normalise(colSums(es$gamma[[1]] * wc), alpha,
                                             allowed = state$delta_allowed,
                                             patterns = C)
      }

      # --- transition matrices ------------------------------------------------
      # The case-averaged tables a transition regression reports are built
      # once, after the loop: nothing in it reads them once the coefficients
      # exist, and at 30,000 cases they cost a quarter of each iteration.
      if (Tn > 1L && has_tau_cov) {
        state <- .lta_mstep_tau_cov(state, es, augment = alpha > 0,
                                     alpha = alpha, average = FALSE,
                                     newton = "one")
        tau_stale <- TRUE
      } else if (Tn > 1L) {
        Xi <- .lta_pair_counts(es, wc, K, Tn, C)
        allowed <- state$tau_allowed_c[[c]]
        # A transition matrix is one conditional table over K origin patterns
        # (times C, when a latent class conditions it too), so `alpha` is its
        # mass in total rather than each row's. See .lta_normalise(). The
        # origins are the statuses a case can start in (all K but in a joint
        # model, whose padded `ca` rows are closed and carry no prior).
        n_pat <- .lta_tau_origins(state, 1L) * C
        if (isTRUE(state$tau_independent)) {
          # No transition structure: the status at t+1 does not depend on the
          # status at t, so every origin row of an occasion is the same
          # destination distribution. Pooling the pair counts OVER ORIGINS is
          # that constraint's M-step, and the pooled vector is this occasion's
          # status prevalence. One conditional distribution per occasion, so
          # the prior carries one vector's mass -- `patterns = C`, as the
          # initial-status block above uses, and not `K * C`.
          for (t in seq_len(Tn - 1L)) {
            row <- .lta_normalise(colSums(Xi[[t]]), alpha, allowed[[t]][1L, ],
                                  patterns = C)
            state$tau_c[[c]][[t]] <- matrix(row, K, K, byrow = TRUE)
          }
        } else if (isTRUE(state$tau_homogeneous)) {
          pooled <- Reduce(`+`, Xi)
          tau1 <- matrix(0, K, K)
          for (k in seq_len(K))
            tau1[k, ] <- .lta_normalise(pooled[k, ], alpha, allowed[[1]][k, ],
                                        patterns = n_pat)
          state$tau_c[[c]] <- rep(list(tau1), Tn - 1L)
        } else {
          for (t in seq_len(Tn - 1L)) {
            m <- matrix(0, K, K)
            n_pat <- .lta_tau_origins(state, t) * C
            for (k in seq_len(K))
              m[k, ] <- .lta_normalise(Xi[[t]][k, ], alpha, allowed[[t]][k, ],
                                       patterns = n_pat)
            state$tau_c[[c]][[t]] <- m
          }
        }
      }
    }

    # --- measurement model ---------------------------------------------------
    # A list of responsibilities, one per occasion: the invariance constraints
    # in m_step.time_blocks pool them across occasions where ρ is held equal.
    # The measurement model is shared by the classes, so the responsibility it
    # sees is the class-mixed status posterior P(S_t = k | y_i), which is what
    # the additivity of the complete-data log-likelihood calls for.
    #
    # The measurement model's prior is NOT `smoothing`. `smoothing` is the
    # Dirichlet mass on the status and transition probabilities, which are counts
    # over K destinations; the measurement model's is a marginal-preserving prior
    # on the item-response probabilities, which is a different prior of a
    # different shape on a different table (Chung, Lanza & Loken 2008 make
    # exactly this split, sec. 3). Passing `alpha` here won the `%||%` in
    # m_step.bernoulli() and silently replaced `bayes_constants$categorical`, so
    # `?fit_lta`'s documented division of labour between the two arguments was
    # not the one in force, and `smoothing = 0` also stripped the measurement
    # prior - reintroducing the boundary estimates on ρ that the prior is there
    # to prevent.
    #
    # `frozen` names the blocks this M-step must leave exactly as it found
    # them. Only "mm" reaches here, and it is what the two-step estimator runs
    # on (fit_lta(n_steps = 2), R/lta.R): the measurement block stays at its
    # step-1 estimate while the initial-status and transition regressions above
    # are maximised on the full likelihood, every E-step still on the joint
    # model. The same field and the same name as m_step_core()'s in
    # R/em_core.R, deliberately, so the two halves of the package read alike.
    # NULL everywhere else, so an ordinary fit is untouched. A regression of
    # the random intercept's node prior on covariates is a structural block,
    # not a measurement one, so .lta_ri_mstep_beta() keeps running.
    if (!is.null(state$ri)) {
      if (!("mm" %in% state$frozen)) state <- .lta_ri_mstep(state, X, E, alpha)
      state <- .lta_ri_mstep_beta(state, E)
    } else if (!("mm" %in% state$frozen)) {
      state$mm <- m_step(state$mm, X, .lta_mixed_gamma(E, Tn, C),
                         weights = if (all(w == 1)) NULL else w)
    }
    # The distal outcome is never frozen: it is what step 3 estimates beside
    # the structural block, on the last occasion's posteriors -- or, hung on
    # the chain class, on the class (or class x last status) posteriors.
    if (!is.null(state$mm$distal))
      state$mm$distal <- .lta_distal_mstep(
        state$mm$distal, X[, .lta_distal_cols(state$mm), drop = FALSE],
        .lta_distal_weights(state, E), w, .lta_distal_prior(state))
  }

  # A random intercept is identified only up to a reflection/relabelling; fix
  # it here, before the final E-step, so that step's `pq` is already computed
  # under the normalised parameterisation and never needs its own permutation.
  if (!is.null(state$ri)) state <- .lta_ri_sign_normalise(state)

  if (tau_stale) {
    state$tau <- .lta_cov_average_tau(state)
    state$tau_c[[1L]] <- state$tau
  }

  # Final E-step so the stored posteriors match the returned parameters.
  E <- e_step(state, keep = TRUE)
  if (!is.null(state$ri)) state$ri$pq <- E$ri$pq

  # Absolute entropy of the joint status-path posterior, the numerator of
  # metrics$entropy. The smoothed path posterior of a hidden Markov chain is
  # itself Markov, so this is a sum of one marginal and T-1 conditional
  # entropies over quantities the E-step has already formed -- O(n T K^2), not
  # K^T. With several classes it is the class-posterior-weighted average of
  # the per-class path entropies; the separate class entropy stays in
  # metrics$class_entropy and is deliberately not folded in.
  state$abs_ent_path <- local({
    total <- 0
    for (c in seq_len(C)) {
      wc  <- if (C == 1L) w else w * E$post[, c]
      g   <- E$es[[c]]$gamma
      h_i <- rowSums(-g[[1]] * log(g[[1]] + 1e-15))
      if (Tn > 1L) for (t in seq_len(Tn - 1L)) for (k in seq_len(K)) {
        Pk <- E$es[[c]]$pairwise[[t]][[k]]
        h_i <- h_i + rowSums(-Pk * log((Pk + 1e-15) / (g[[t]][, k] + 1e-15)))
      }
      total <- total + sum(wc * h_i)
    }
    total
  })

  state$ll_case   <- E$ll
  state$loglik    <- sum(w * E$ll)
  state$gamma     <- .lta_mixed_gamma(E, Tn, C)
  state$xi        <- Reduce(function(a, b) Map(`+`, a, b),
                            lapply(seq_len(C), function(c)
                              .lta_pair_counts(E$es[[c]],
                                               if (C == 1L) w else w * E$post[, c],
                                               K, Tn, C)))
  state$converged <- converged
  state$n_iter    <- n_iter

  if (C > 1L) {
    state$class_posterior <- E$post
    state$gamma_by_class  <- lapply(E$es, `[[`, "gamma")
    state$xi_by_class <- lapply(seq_len(C), function(c)
      .lta_pair_counts(E$es[[c]], w * E$post[, c], K, Tn, C))
  }
  .lta_pack(state)
}

# Weighted transition counts Ξ_t[k, l]. When the recursion was asked to keep its
# pairwise blocks they are unweighted, so the weights are applied here; when it
# was not, it has already formed the totals under the same weights.
.lta_pair_counts <- function(es, weights, K, Tn, C) {
  if (Tn < 2L) return(list())
  if (is.null(es$pairwise)) return(es$xi)
  lapply(seq_len(Tn - 1L), function(t) {
    m <- matrix(0, K, K)
    for (k in seq_len(K))
      m[k, ] <- colSums(es$pairwise[[t]][[k]] * weights)
    m
  })
}

# P(S_t = k | y_i), summing the per-class status posteriors over the class
# posterior. With one class this is that class's posterior unchanged.
.lta_mixed_gamma <- function(E, Tn, C) {
  if (C == 1L) return(E$es[[1]]$gamma)
  lapply(seq_len(Tn), function(t)
    Reduce(`+`, lapply(seq_len(C), function(c)
      E$es[[c]]$gamma[[t]] * E$post[, c])))
}

# Each occasion's status posterior P(S_t = k | y_i) at fixed parameters, for
# rows the fit never saw: the E-step of .lta_em() without its M-step, mixed
# over the latent classes as .lta_mixed_gamma() does. The posterior is the
# smoothed one, conditioning on every observed occasion, as the fit's own
# $gamma does. For a state with no row-aligned covariates or random intercept;
# predict.lta_model() refuses the others.
.lta_posterior_at <- function(state, X) {
  C    <- state$n_classes %||% 1L
  w    <- rep(1, nrow(X))
  logB <- .lta_emission_loglik(state$mm, X)
  dt   <- .lta_distal_terms(state, X)
  es   <- lapply(seq_len(C), function(c) {
    sub <- .lta_class_state(state, c)
    .lta_forward_backward(.lta_distal_logB(logB, dt, c, state$n_statuses),
                          .lta_log_delta(sub), .lta_log_tau(sub), w)
  })
  E <- list(es = es)
  if (C > 1L) {
    lp <- matrix(vapply(es, function(e) e$ll, numeric(nrow(X))), nrow(X))
    lp <- .lta_distal_lp(lp, dt)
    lp <- sweep(lp, 2, log(pmax(state$class_weights, 1e-300)), "+")
    E$post <- exp(lp - logsumexp(lp, MARGIN = 1))
  }
  .lta_mixed_gamma(E, state$n_times, C)
}

# ------------------------------------------------------------------------------
# Random starts
# ------------------------------------------------------------------------------

# Draw a probability vector from a symmetric Dirichlet, using only the gamma
# trick on rexp/rgamma-free base R: exponential variates normalised.
.rdirichlet1 <- function(K, concentration = 1) {
  g <- stats::rgamma(K, shape = concentration, rate = 1)
  if (sum(g) <= 0) return(rep(1 / K, K))
  g / sum(g)
}

# ------------------------------------------------------------------------------
# Post-EM refinement: L-BFGS on the penalised log-posterior
# ------------------------------------------------------------------------------
#
# EM converges to a Q-function fixed point, which need not be the optimum of the
# objective itself. R/em_core.R has said so, and taken an L-BFGS step past it,
# since the mixture engine was written; the LTA driver is separate -- it needs
# the forward-backward recursion the mixture engine has no place for -- and had
# no equivalent, so it was the one estimation path in the package where EM's
# last mile was walked rather than jumped. On a near-flat ridge that mile is
# long: on the LTA-FAQ benchmark plain EM stops ~0.005 log-likelihood units
# short at the default tolerance and needs ~1,480 iterations at tol = 1e-13 to
# close the gap.
#
# The objective is the SAME penalised log-posterior the M-step maximises, not
# the plain log-likelihood. If the two stages disagreed about what is being
# maximised the polish would pull every fit off the estimator the package
# documents -- the failure R/em_core.R guards against by having its M-step and
# its refinement read one stored constant. Here the three penalties are:
#
#   delta      (alpha / K)          * sum_k log delta_k
#   tau row k  (alpha / |allowed_k|)* sum_{l allowed} log tau[k, l]
#   rho        (alpha_cat / K)      * sum_kj [ m_j log rho_kj
#                                              + (1 - m_j) log(1 - rho_kj) ]
#   log_sd     -(alpha_var / 2K)    * sum_k [ log sigma^2_kj + s^2_j / sigma^2_kj ]
#
# matching .lta_normalise() and m_step.bernoulli() term for term, with m_j the
# weighted observed marginal of item j over exactly the occasions that item's
# M-step pools (all of them for an invariant item, one for a free one -- see
# m_step.blocks()); the log_sd term matches m_step.gaussian_diag()'s own
# truncated inverse-Wishart prior the same way, with s^2_j the item's observed
# marginal variance over those occasions. Gaussian means carry no prior. With
# `smoothing = 0` and `bayes_constants$categorical = 0` (and `variances = 0`)
# every term vanishes and the objective is the plain log-likelihood.
#
# Two properties are asserted in the tests rather than argued here: the
# analytic gradient agrees with central finite differences, and at an EM fixed
# point the gradient of this objective is ~0 -- which is the proof that the
# objective is EM's own and not a near neighbour of it.

# Column layout of the unconstrained vector, in .lta_score_matrix()'s block
# order. Each entry says how to read a slice of the vector back into `state`.
#
# With several classes above the chain, a class-mixing block comes first and
# every delta/tau block gains a `c` field naming which class's own slot it
# reads (`state$delta_c[[c]]`, `state$tau_c[[c]][[i_mat]]`) -- these per-class
# lists are what `.lta_pack()` always maintains, collapsed to `state$delta`/
# `state$tau` only as a C == 1 convenience, so reading them directly here
# needs no branch on C at all: at C == 1 there is one class and `b$c` is
# always 1.
.lta_par_layout <- function(state) {
  # An outcome on the chain class is estimated beside a free measurement
  # model: its blocks go after everything else.
  if (.lta_distal_chain(state)) {
    d <- state$mm$distal
    state$mm$distal <- NULL
    return(c(.lta_par_layout(state), .lta_distal_layout(d)))
  }
  K  <- state$n_statuses
  Tn <- state$n_times
  C  <- state$n_classes %||% 1L
  out <- list()
  if (C > 1L) out[[1L]] <- list(kind = "class", len = C - 1L)

  # Covariate models (`delta_beta`/`tau_beta`) replace the plain probability
  # tables with case-level regressions; they are mutually exclusive with
  # `C > 1` in fit_lta(), so `c` is always 1 wherever these fire.
  idx <- if (isTRUE(state$tau_homogeneous)) 1L else seq_len(Tn - 1L)
  # A tied initial-status distribution is one shared (K-1)-vector, not C of
  # them, so it gets one block for the whole model rather than one per class.
  # Covariate models replace delta with a regression and are mutually exclusive
  # with C > 1 in fit_lta(), so they never reach this.
  tied <- isTRUE(state$tie_initial_status) && C > 1L &&
    is.null(state$delta_beta)
  # Statuses no case starts in carry no initial-status parameter.
  Kr <- length(.lta_delta_keep(state))
  for (c in seq_len(C)) {
    if (!is.null(state$delta_beta)) {
      D <- ncol(state$Z_delta)
      # A target model packs only the free coefficients (.lta_block_free()).
      fr <- .lta_block_free(state, "delta_beta")
      out[[length(out) + 1L]] <- list(kind = "delta_beta", c = c,
                                      len = length(fr %||% seq_len((Kr - 1L) * D)),
                                      free = fr)
    } else if (!tied || c == 1L) {
      out[[length(out) + 1L]] <- list(kind = "delta", c = c, len = Kr - 1L,
                                      tied = tied)
    }

    if (!is.null(state$tau_beta)) {
      by_origin <- identical(state$transition_effects, "by_origin")
      fr <- .lta_block_free(state, "tau_beta")
      for (i_mat in idx) {
        Kd <- length(.lta_tau_keep(state, i_mat))
        if (by_origin) {
          D <- ncol(state$Z_tau)
          for (k in seq_len(K))
            out[[length(out) + 1L]] <- list(kind = "tau_beta", c = c,
                                            i_mat = i_mat, k = k,
                                            len = length(fr %||% seq_len((Kd - 1L) * D)),
                                            free = fr)
        } else {
          D <- ncol(.lta_tau_design(state, 1L, i_mat))
          out[[length(out) + 1L]] <- list(kind = "tau_beta", c = c,
                                          i_mat = i_mat,
                                          len = length(fr %||% seq_len((Kd - 1L) * D)),
                                          free = fr)
        }
      }
    } else {
      for (i_mat in idx) for (k in seq_len(K)) {
        allowed <- which(state$tau_allowed_c[[c]][[i_mat]][k, ])
        if (length(allowed) < 2L) next
        out[[length(out) + 1L]] <- list(kind = "tau", c = c, i_mat = i_mat, k = k,
                                        allowed = allowed, len = length(allowed) - 1L)
      }
    }
  }

  # A fixed emission (the three-step's step 3) has no free measurement
  # parameters, so the vector is the structural block alone. Its family is not
  # one the branch below knows, and it does not need to be: nothing here would
  # read it. .lta_par_packable() still refuses such a fit on its family, so the
  # polish and the sandwich stay off it; only the three-step variance
  # (R/lta_threestep.R) reads this layout.
  if (isTRUE(state$mm_fixed)) {
    if (!is.null(state$mm$distal))
      out <- c(out, .lta_distal_layout(state$mm$distal, K))
    return(out)
  }

  J   <- state$n_items
  if (!is.null(state$ri)) {
    # The measurement free parameters of an RI fit are `ri$A` and `ri$L`, not
    # the `pis` table the plain branch below packs -- that table is the
    # node-integrated quantity .lta_ri_integrated_pis() derives from them.
    # Order is .lta_score_matrix()'s own (R/lta.R): alpha and lambda
    # interleaved per item, then the node masses last. The two are
    # descriptions of one vector and the RI packing test asserts they agree.
    M <- ncol(state$ri$Dnode)
    Q <- length(state$ri$mass)
    ordinal_ri <- !is.null(state$ri$theta)
    # A degenerate one-node factor's loading is fixed at zero and gets no
    # block; a direct covariate effect on the indicators gets one per item,
    # K * D long, after the loading. The order here is .lta_score_matrix()'s
    # own and the two must not drift apart.
    loading_free <- .lta_ri_loading_free(state)
    D_dif <- if (is.null(state$dif)) 0L else ncol(state$dif$Zu)
    for (j in seq_len(J)) {
      if (ordinal_ri) {
        cats <- state$ri$cats
        out[[length(out) + 1L]] <- list(kind = "theta", j = j,
                                        len = K * (cats[j] - 1L))
      } else {
        out[[length(out) + 1L]] <- list(kind = "alpha", j = j, len = K)
      }
      if (loading_free)
        out[[length(out) + 1L]] <- list(kind = "lambda", j = j, len = M)
      if (D_dif > 0L && .lta_dif_len(state$dif, j) > 0L)
        out[[length(out) + 1L]] <- list(kind = "dif", j = j,
                                        len = .lta_dif_len(state$dif, j))
    }
    # The continuous variant's Gauss-Hermite weights are FIXED and must never
    # get a block, the same restriction .lta_ri_mstep() and
    # .lta_score_matrix() both observe.
    if (identical(state$ri$kind, "binary") && Q > 1L)
      out[[length(out) + 1L]] <- list(kind = "ri_mass", len = Q - 1L)
    # A regression coefficient on the factor's node prior carries no prior of
    # its own -- .lta_penalty()'s default zero gradient for an unmatched
    # `kind` is deliberate here.
    if (!is.null(state$Z_ri))
      out[[length(out) + 1L]] <- list(kind = "ri_beta", len = ncol(state$Z_ri))
  } else {
    # The kind is the family of the sub-model that owns item j: one family for
    # a flat occasion model, one per item for a mixed (`nested`) one, whose
    # blocks also carry the owning sub-model (`sub`) and the item's index
    # inside it (`jl`); .lta_block_sub() reads them.
    m1 <- state$mm$models[[1]]
    mixed <- inherits(m1, "nested")
    # Residual covariances (R/lta_covariances.R): one block for an occasion
    # model's whole structured-normal parameter vector (.qn_pack_sn()), shared
    # by every occasion when the items are held equal, else one per occasion.
    if (inherits(m1, "structured_normal")) {
      Tn <- state$n_times
      grps <- if (length(state$mm$invariant_items) == J) list(seq_len(Tn)) else
        as.list(seq_len(Tn))
      for (g in grps)
        out[[length(out) + 1L]] <- list(kind = "sn", grp = g,
                                        len = length(.qn_pack_sn(m1)$par))
      return(out)
    }
    # One block per group of cells sharing a parameter vector
    # (.lta_item_groups()): `ks` names the statuses it holds, all K unless the
    # item is tied for some statuses only. A means-only group carries one
    # variance block per occasion after its shared means.
    for (j in seq_len(J)) {
      own  <- .item_owner(m1, j)
      kind <- .lta_family_kind(class(own$m)[1])
      at   <- if (mixed) list(sub = own$name, jl = own$jl)
      for (g in .lta_item_groups(state, j)) {
        grp <- g$grp; ks <- g$ks; nk <- length(ks)
        if (kind == "theta") {
          Sj <- .lta_cat_info(.lta_block_sub(state, grp[1], at), at$jl %||% j)$S
          out[[length(out) + 1L]] <- c(list(kind = "theta", j = j, grp = grp,
                                            ks = ks, len = nk * (Sj - 1L)),
                                       at)
          next
        }
        out[[length(out) + 1L]] <- c(list(kind = kind, j = j, grp = grp, ks = ks,
                                          len = nk), at)
        if (kind == "mu" &&
            !is.null(.lta_block_sub(state, grp[1], at)$parameters$covariances)) {
          vg <- if (isTRUE(g$means_only)) as.list(grp) else list(grp)
          for (gv in vg)
            out[[length(out) + 1L]] <- c(list(kind = "log_sd", j = j, grp = gv,
                                              ks = ks, len = nk), at)
        }
      }
    }
  }
  out
}

# Layout kind of a flat item family. A nominal item without a random
# intercept is packed as an ordinal one is, in the increment form of its
# cumulative logits: any category probabilities with positive entries have
# strictly falling cumulative sums, so the map is one-to-one and the item's
# likelihood, prior and scores are the ordinal ones on the same table. Only
# the table's columns differ (.lta_cat_info()).
.lta_family_kind <- function(fam) {
  if (fam %in% c("bernoulli", "bernoulli_nan")) "rho"
  else if (fam %in% c("ordinal", "ordinal_nan", "multinoulli",
                      "multinoulli_nan")) "theta"
  else if (fam %in% c("gaussian_diag", "gaussian_diag_nan",
                      "gaussian_unit", "gaussian_unit_nan")) "mu"
  else stop("`.lta_par_layout()` does not recognise measurement ",
            "family '", fam, "'.", call. = FALSE)
}

# Item jl's number of categories and its columns of the `pis` table, for an
# ordinal sub-model (ragged columns) or a nominal one (`max_val` columns per
# item, its own categories first), and its threshold block, K x (S - 1).
.lta_cat_info <- function(m, jl) {
  if (inherits(m, c("multinoulli", "multinoulli_nan")))
    return(list(S = .multinoulli_cats(m)[jl], cols = .multinoulli_item_cols(m, jl)))
  list(S = m$cats[jl], cols = .ordinal_pis_cols(m$cats, jl))
}
.lta_cat_theta <- function(m, jl) {
  ci <- .lta_cat_info(m, jl)
  .ordinal_theta_from_pis(m$parameters$pis[, ci$cols, drop = FALSE], ci$S)
}

# The flat sub-model at occasion `tt` that holds a layout block's item, and the
# item's column in it: the occasion model itself at `b$j`, or, for a mixed
# occasion model, its sub-model `b$sub` at `b$jl`.
.lta_block_sub <- function(state, tt, b) {
  m <- state$mm$models[[tt]]
  if (is.null(b$sub)) m else m$models[[b$sub]]
}
.lta_block_col <- function(b) b$jl %||% b$j
.lta_block_sub_set <- function(state, tt, b, sub) {
  if (is.null(b$sub)) state$mm$models[[tt]] <- sub
  else state$mm$models[[tt]]$models[[b$sub]] <- sub
  state
}

# Which of the layout's blocks are structural, and which are measurement.
#
# Every block .lta_par_layout() writes carries a `kind`, so the two-step
# estimator's (theta1, theta2) partition is a filter on that tag rather than a
# second description of the same vector: the measurement block is what
# fit_lta(n_steps = 2) freezes at its step-one estimate, the structural block
# is what step two maximises over. Written here, next to the layout, so the
# partition cannot drift away from the thing it partitions -- a new `kind` that
# nobody classifies lands in the measurement set, which is the safe side, since
# the measurement half is only ever held fixed or read off the step-one fit.
.lta_structural_kinds <- c("class", "delta", "delta_beta", "tau", "tau_beta",
                           "ri_beta")

# layout -> the coordinates of each half in the packed vector.
.lta_par_split <- function(layout) {
  len  <- vapply(layout, function(b) as.integer(b$len), integer(1))
  kind <- vapply(layout, function(b) b$kind, character(1))
  end  <- cumsum(len)
  beg  <- end - len + 1L
  pick <- function(keep) {
    keep <- keep & len > 0L
    if (!any(keep)) return(integer(0))
    unlist(Map(seq.int, beg[keep], end[keep]), use.names = FALSE)
  }
  str <- kind %in% .lta_structural_kinds
  list(measurement = pick(!str), structural = pick(str))
}

# state -> vector. Multinomial logits anchored on the last (admissible)
# category, logit for rho, identity for Gaussian means. The class-mixing
# block, where present, is anchored on the last class the same way delta is
# anchored on the last status.
.lta_par_pack <- function(state, layout) {
  K <- state$n_statuses
  C <- state$n_classes %||% 1L
  unlist(lapply(layout, function(b) {
    switch(b$kind,
      class = {
        p <- pmax(state$class_weights, 1e-12)
        log(p[seq_len(C - 1L)]) - log(p[C])
      },
      delta = {
        p  <- pmax(state$delta_c[[b$c]][.lta_delta_keep(state)], 1e-12)
        Kr <- length(p)
        log(p[seq_len(Kr - 1L)]) - log(p[Kr])
      },
      delta_beta = {
        # A target model's reference in last place (.lta_reg_perm()).
        B <- .lta_perm_rows(state$delta_beta, .lta_reg_perm(state))
        v <- as.vector(t(B[seq_len(nrow(B) - 1L), , drop = FALSE]))
        if (is.null(b$free)) v else v[b$free]
      },
      tau = {
        p <- pmax(state$tau_c[[b$c]][[b$i_mat]][b$k, b$allowed], 1e-12)
        log(p[-length(p)]) - log(p[length(p)])
      },
      tau_beta = {
        B <- .lta_perm_rows(.lta_tau_beta(state, b$i_mat, b$k %||% 1L),
                            .lta_reg_perm(state))
        v <- as.vector(t(B[seq_len(nrow(B) - 1L), , drop = FALSE]))
        if (is.null(b$free)) v else v[b$free]
      },
      rho = {
        p <- .lta_block_sub(state, b$grp[1], b)$parameters$pis[
          b$ks %||% seq_len(K), .lta_block_col(b)]
        stats::qlogis(pmin(pmax(p, 1e-12), 1 - 1e-12))
      },
      sn = .qn_pack_sn(state$mm$models[[b$grp[1]]])$par,
      mu = .lta_block_sub(state, b$grp[1], b)$parameters$means[
        b$ks %||% seq_len(K), .lta_block_col(b)],
      log_sd = 0.5 * log(.lta_block_sub(state, b$grp[1], b)$parameters$covariances[
        b$ks %||% seq_len(K), .lta_block_col(b)]),
      theta = if (!is.null(state$ri)) {
        cols <- .ordinal_theta_cols(state$ri$cats, b$j)
        as.vector(state$ri$theta[, cols, drop = FALSE])
      } else {
        m <- .lta_block_sub(state, b$grp[1], b)
        as.vector(.lta_cat_theta(m, .lta_block_col(b))[b$ks %||% seq_len(K), ,
                                                       drop = FALSE])
      },
      alpha  = state$ri$A[, b$j],
      lambda = state$ri$L[b$j, ],
      # Status fastest, covariate slowest (.lta_dif_pack(), R/lta_dif.R).
      dif = .lta_dif_pack(state$dif, b$j),
      ri_mass = {
        p <- pmax(state$ri$mass, 1e-12)
        Q <- length(p)
        log(p[seq_len(Q - 1L)]) - log(p[Q])
      },
      ri_beta = as.vector(state$ri_beta),
      distal_mu     = state$mm$distal$mean[, b$p],
      # One entry when the variance is shared (.lta_distal_layout()).
      distal_log_sd = 0.5 * log(state$mm$distal$var[seq_len(b$len), b$p]),
      distal_logit  = stats::qlogis(state$mm$distal$prob[, b$p]))
  }), use.names = FALSE)
}

# vector -> state. The inverse of .lta_par_pack(), writing an invariant item's
# one parameter block to every occasion that shares it. `average = FALSE` skips
# re-averaging a covariate model's delta/tau tables over the cases: they are a
# report, and neither the likelihood nor .lta_log_prior() reads them once the
# coefficients exist, so a caller differencing the prior thousands of times
# (the SE Hessians) gets the same numbers without paying for them.
.lta_par_unpack <- function(par, state, layout, average = TRUE) {
  K  <- state$n_statuses
  Tn <- state$n_times
  C  <- state$n_classes %||% 1L
  pos <- 0L
  for (b in layout) {
    v <- par[pos + seq_len(b$len)]
    pos <- pos + b$len
    if (b$kind == "class") {
      p <- exp(c(v, 0) - max(c(v, 0)))
      state$class_weights <- p / sum(p)
    } else if (b$kind == "delta") {
      p <- exp(c(v, 0) - max(c(v, 0)))
      p <- p / sum(p)
      # A status no case starts in stays at zero.
      if (b$len < K - 1L) {
        full <- numeric(K); full[.lta_delta_keep(state)] <- p; p <- full
      }
      # Tied: one free vector, written to every class -- the vector->state
      # inverse of the M-step's own "normalise once, broadcast back" (the
      # `delta_tied` block in .lta_em(), R/lta_core.R).
      if (isTRUE(b$tied)) for (cc in seq_len(C)) state$delta_c[[cc]] <- p
      else state$delta_c[[b$c]] <- p
    } else if (b$kind == "tau") {
      p <- exp(c(v, 0) - max(c(v, 0)))
      p <- p / sum(p)
      row <- numeric(K)
      row[b$allowed] <- p
      state$tau_c[[b$c]][[b$i_mat]][b$k, ] <- row
    } else if (b$kind == "delta_beta") {
      D  <- ncol(state$Z_delta)
      Kr <- length(.lta_delta_keep(state))
      # A target model's fixed coefficients are zeros (.lta_target_fixed()).
      if (!is.null(b$free)) {
        full <- numeric((Kr - 1L) * D); full[b$free] <- v; v <- full
      }
      state$delta_beta <- .lta_perm_rows(
        rbind(matrix(v, Kr - 1L, D, byrow = TRUE), 0), .lta_reg_perm(state))
    } else if (b$kind == "tau_beta") {
      by_origin <- identical(state$transition_effects, "by_origin")
      D <- if (by_origin) ncol(state$Z_tau) else
        ncol(.lta_tau_design(state, 1L, b$i_mat))
      Kd <- length(.lta_tau_keep(state, b$i_mat))
      if (!is.null(b$free)) {
        full <- numeric((Kd - 1L) * D); full[b$free] <- v; v <- full
      }
      B <- .lta_perm_rows(rbind(matrix(v, Kd - 1L, D, byrow = TRUE), 0),
                          .lta_reg_perm(state))
      if (by_origin) state$tau_beta[[b$i_mat]][[b$k]] <- B
      else state$tau_beta[[b$i_mat]] <- B
    } else if (b$kind == "rho") {
      ks <- b$ks %||% seq_len(K)
      for (tt in b$grp) {
        m <- .lta_block_sub(state, tt, b)
        m$parameters$pis[ks, .lta_block_col(b)] <- stats::plogis(v)
        state <- .lta_block_sub_set(state, tt, b, m)
      }
    } else if (b$kind == "sn") {
      for (tt in b$grp)
        state$mm$models[[tt]] <- .qn_unpack_sn(state$mm$models[[tt]], v)
    } else if (b$kind == "log_sd") {
      ks <- b$ks %||% seq_len(K)
      for (tt in b$grp) {
        m <- .lta_block_sub(state, tt, b)
        m$parameters$covariances[ks, .lta_block_col(b)] <- exp(2 * v)
        state <- .lta_block_sub_set(state, tt, b, m)
      }
    } else if (b$kind == "theta" && !is.null(state$ri)) {
      cats <- state$ri$cats
      cols <- .ordinal_theta_cols(cats, b$j)
      state$ri$theta[, cols] <- matrix(v, K, cats[b$j] - 1L)
    } else if (b$kind == "theta") {
      ci   <- .lta_cat_info(.lta_block_sub(state, b$grp[1], b), .lta_block_col(b))
      Sj   <- ci$S
      ks   <- b$ks %||% seq_len(K)
      theta_j <- matrix(v, length(ks), Sj - 1L)
      probs   <- .ordinal_cat_probs(theta_j, shift = 0, cats_j = Sj)
      cols    <- ci$cols
      for (tt in b$grp) {
        m <- .lta_block_sub(state, tt, b)
        m$parameters$pis[ks, cols] <- probs
        state <- .lta_block_sub_set(state, tt, b, m)
      }
    } else if (b$kind == "alpha") {
      state$ri$A[, b$j] <- v
    } else if (b$kind == "lambda") {
      state$ri$L[b$j, ] <- v
    } else if (b$kind == "dif") {
      state$dif <- .lta_dif_unpack(state$dif, b$j, v)
    } else if (b$kind == "ri_mass") {
      p <- exp(c(v, 0) - max(c(v, 0)))
      state$ri$mass <- p / sum(p)
    } else if (b$kind == "ri_beta") {
      state$ri_beta <- matrix(v, ncol = 1L)
    } else if (b$kind == "distal_mu") {
      state$mm$distal$mean[, b$p] <- v
    } else if (b$kind == "distal_log_sd") {
      state$mm$distal$var[, b$p] <- exp(2 * v)
    } else if (b$kind == "distal_logit") {
      state$mm$distal$prob[, b$p] <- stats::plogis(v)
    } else {
      ks <- b$ks %||% seq_len(K)
      for (tt in b$grp) {
        m <- .lta_block_sub(state, tt, b)
        m$parameters$means[ks, .lta_block_col(b)] <- v
        state <- .lta_block_sub_set(state, tt, b, m)
      }
    }
  }
  # Covariate models don't write state$delta_c/tau_c above -- they replace
  # those tables with regressions -- so the plain probability views everything
  # downstream reads (transition_matrix(), prevalence output, and delta_c/
  # tau_c themselves) are recomputed here as the case-weighted average
  # implied by the just-unpacked coefficients, the same tail
  # .lta_mstep_delta_cov()/.lta_mstep_tau_cov() run after every M-step
  # (R/lta_covariates.R:110-118, :186-195).
  if (average && !is.null(state$delta_beta)) {
    w <- state$weights_vec
    state$delta <- colSums(.lta_prob(.lta_log_delta(state, FALSE)) * w) / sum(w)
    state$delta_c[[1L]] <- state$delta
  }
  if (average && !is.null(state$tau_beta)) {
    state$tau <- .lta_cov_average_tau(state)
    state$tau_c[[1L]] <- state$tau
  }
  # An RI fit's `pis` is derived from `ri$A`/`ri$L`/`ri$mass`, so writing those
  # above leaves it stale. Restore it exactly the way .lta_ri_mstep() and
  # .lta_ri_sign_normalise() do (R/lta_ri.R) -- every downstream reader,
  # print(), item_probabilities() and .lta_n_parameters() included, reads the
  # table rather than the factor.
  if (!is.null(state$ri)) {
    state$mm$models[[1]]$parameters$pis <-
      .lta_ri_integrated_pis(state$ri, K, state$n_items)
    for (tt in seq_len(Tn))
      state$mm$models[[tt]]$parameters$pis <-
        state$mm$models[[1]]$parameters$pis
  }
  # A homogeneous transition matrix is stored once per interval, so each
  # class's single free matrix has to be broadcast back over them. Not under a
  # transition regression: there the occasions' matrices were just recomputed
  # above from the coefficients, and under
  # `transition_invariance = "slopes"` they legitimately differ, so
  # broadcasting would silently overwrite occasions 2..Tn-1 with occasion 1's.
  if (isTRUE(state$tau_homogeneous) && Tn > 2L && is.null(state$tau_beta))
    for (c in seq_len(C))
      state$tau_c[[c]] <- rep(state$tau_c[[c]][1], Tn - 1L)
  .lta_pack(state)
}

# Case-level log-likelihood at an arbitrary point of the packed vector. The
# plain likelihood, never the penalised objective: `smoothing` and
# `bayes_constants` enter only through the M-step's priors, and nothing on this
# path calls them. That is what the MLR scaling factor and the
# observed-information sandwich are both defined on.
#
# Deliberately not routed through .lta_score_matrix(): that function runs the
# forward-backward pass with `keep_pairwise = TRUE` and builds the whole score
# matrix, and the finite-difference Hessian that calls this does so thousands of
# times and wants neither.
.lta_ll_case <- function(state, X, par, layout)
  .lta_ll_case_state(.lta_par_unpack(par, state, layout), X)

# The same, at an unpacked state.
.lta_ll_case_state <- function(st, X) {
  if (!is.null(st$ri)) return(.lta_ri_ll_case(st, X))
  C  <- st$n_classes %||% 1L
  logB <- st$logB_fixed %||% .lta_emission_loglik(st$mm, X)
  if (C == 1L)
    return(.lta_forward_backward(logB, .lta_log_delta(st, FALSE),
                                 .lta_log_tau(st, FALSE),
                                 st$weights_vec)$ll)

  # A mixture's per-case log-likelihood is log Σ_c π_c P(y_i | class c); each
  # class runs its own chain over the shared emissions.
  dt <- .lta_distal_terms(st, X)
  lls <- vapply(seq_len(C), function(c) {
    sub <- .lta_class_state(st, c)
    .lta_forward_backward(.lta_distal_logB(logB, dt, c, st$n_statuses),
                          log(pmax(sub$delta, 1e-300)),
                          lapply(sub$tau, function(m) log(pmax(m, 1e-300))),
                          st$weights_vec)$ll
  }, numeric(nrow(X)))
  lls <- .lta_distal_lp(matrix(lls, nrow(X)), dt)
  logsumexp(sweep(lls, 2, log(pmax(st$class_weights, 1e-300)), "+"),
            MARGIN = 1)
}

# The weighted observed marginal of item j over the occasions its M-step pools,
# which is the centre of m_step.bernoulli()'s prior for that block.
.lta_rho_prior_marginal <- function(state, X, b) {
  J <- state$n_items
  w <- state$weights_vec
  num <- 0; den <- 0
  for (tt in b$grp) {
    xj  <- X[, .time_block_cols(tt, J)[b$j]]
    obs <- !is.na(xj)
    num <- num + sum(w[obs] * xj[obs])
    den <- den + sum(w[obs])
  }
  if (den == 0) 0.5 else num / den
}

# The ordinal analogue of .lta_rho_prior_marginal(): item j's weighted
# category shares over the occasions `occ` its M-step pools -- one occasion for
# an item free across occasions, all of them for an invariant one. Pooling over
# every occasion regardless (.lta_ri_item_marginal_ordinal(), right for the
# random-intercept model, whose items are always invariant) priced a free item
# against a centre its M-step never used.
.lta_ordinal_prior_marginal <- function(state, X, j, Sj, occ) {
  J <- state$n_items
  w <- state$weights_vec
  num <- numeric(Sj); den <- 0
  for (tt in occ) {
    xj  <- X[, .time_block_cols(tt, J)[j]]
    obs <- !is.na(xj)
    for (s in seq_len(Sj)) num[s] <- num[s] + sum(w[obs & xj == s])
    den <- den + sum(w[obs])
  }
  if (den == 0) rep(1 / Sj, Sj) else num / den
}

# The centre of item j's variance prior over the occasions its M-step pools:
# the average of each occasion's own weighted marginal variance, one
# measurement equation per occasion, through .marginal_var_stacked()
# (R/gaussian.R) -- the exact quantity m_step.gaussian_diag() centres its own
# variance prior on, so the polish's prior and the M-step's prior are the same
# number by construction, not by coincidence.
.lta_var_prior_marginal <- function(state, X, b) {
  J <- state$n_items
  w <- state$weights_vec
  xs <- numeric(0); ws <- numeric(0)
  for (tt in b$grp) {
    xj <- X[, .time_block_cols(tt, J)[b$j]]
    xs <- c(xs, xj)
    ws <- c(ws, w)
  }
  .marginal_var_stacked(matrix(xs, ncol = 1), ws, length(b$grp))
}

# The observed item marginals every measurement prior is centred on, one per
# (occasion, item), with an invariant item's pooled value repeated down its
# column. Identical to what .lta_rho_prior_marginal() returns block by block,
# but formed once: it depends only on `X` and the case weights, neither of which
# moves during EM.
.lta_prior_marginals <- function(state, X) {
  J <- state$n_items; Tn <- state$n_times; w <- state$weights_vec
  inv <- .lta_invariant_items(state)
  M <- matrix(NA_real_, Tn, J)
  for (j in seq_len(J)) {
    grps <- if (j %in% inv) list(seq_len(Tn)) else lapply(seq_len(Tn), identity)
    for (g in grps) {
      num <- 0; den <- 0
      for (tt in g) {
        xj  <- X[, .time_block_cols(tt, J)[j]]
        obs <- !is.na(xj)
        num <- num + sum(w[obs] * xj[obs])
        den <- den + sum(w[obs])
      }
      M[g, j] <- if (den == 0) 0.5 else num / den
    }
  }
  # An item tied for some statuses only: each multi-occasion group's pooled
  # marginal, keyed "j:occasions", so the prior never rescans the data.
  sg <- state$mm$status_groups
  if (length(sg)) {
    pooled <- list()
    for (j in seq_along(sg)) for (g in sg[[j]]) if (length(g$grp) > 1L) {
      key <- paste0(j, ":", paste(g$grp, collapse = ","))
      if (is.null(pooled[[key]]))
        pooled[[key]] <- .lta_rho_prior_marginal(state, X, list(j = j, grp = g$grp))
    }
    attr(M, "pooled") <- pooled
  }
  M
}

# The log-prior the M-step actually adds: the quantity whose sum with the plain
# log-likelihood EM is guaranteed not to decrease. The EM stopping rule and the
# best-restart ranking both compare that sum, because a rule that stops or ranks
# on a quantity the iteration is not climbing can fire early, late or on noise
# -- the plain log-likelihood is not monotone under a penalised M-step. See
# `### 41.1 re-opened` in internal/ROADMAP.md for the measurement, including why
# the reverse (ranking on the plain log-likelihood) looked better under a
# scoring rule that was itself the plain log-likelihood.
#
# Returns NA_real_ where the exact quantity cannot be written down, and the
# caller then falls back to the plain log-likelihood -- the rule the package
# used everywhere before 2026-08-31. An INCOMPLETE penalty would be worse than
# no penalty, because the sum would not be monotone either. The gap is the
# measurement families whose prior is not the marginal-preserving Beta one:
# Gaussian variances, Poisson rates and the polytomous Dirichlet. A block a
# covariate M-step fits as a regression is priced from the same pieces that
# M-step hands .fit_mnl() (.lta_cov_prior_pieces(), R/lta_covariates.R).
# The delta/tau (and, with several classes, class-mixing) terms of the prior,
# unaffected by whether the measurement side is a plain table or a random
# intercept: factored out so `.lta_log_prior()` and `.lta_ri_log_prior()`
# (R/lta_ri.R) cannot drift into two different formulae for the same terms.
.lta_log_prior_dt <- function(state, alpha) {
  K  <- state$n_statuses
  C  <- state$n_classes %||% 1L
  Tn <- state$n_times
  val <- 0
  if (alpha <= 0) return(val)

  if (C > 1L)
    val <- val + (alpha / C) * sum(log(pmax(state$class_weights, 1e-300)))
  if (is.null(state$Z_delta)) {
    # Over the statuses a case can start in, as .lta_normalise() spreads it.
    dk <- .lta_delta_keep(state)
    for (c in seq_len(C))
      val <- val + (alpha / (C * length(dk))) *
        sum(log(pmax(state$delta_c[[c]][dk], 1e-300)))
  }
  if (Tn > 1L && is.null(state$Z_tau)) {
    for (c in seq_len(C)) {
      mats <- state$tau_c[[c]]
      # Under `transition_invariance = "full"` one matrix is estimated and
      # then broadcast, so its prior is carried once, not Tn - 1 times.
      idx  <- if (isTRUE(state$tau_homogeneous)) 1L else seq_along(mats)
      allowed <- state$tau_allowed_c[[c]]
      for (i in idx) for (k in seq_len(K)) {
        n_pat <- .lta_tau_origins(state, i) * C
        ok <- allowed[[i]][k, ]
        if (!any(ok)) next
        val <- val + (alpha / (n_pat * sum(ok))) *
          sum(log(pmax(mats[[i]][k, ok], 1e-300)))
      }
    }
  }
  # A block a covariate regression replaces carries the same prior spread over
  # the distinct covariate patterns, priced from the pieces the covariate
  # M-steps hand .fit_mnl() (R/lta_covariates.R), so the two cannot differ.
  if (!is.null(state$Z_delta) || (Tn > 1L && !is.null(state$Z_tau)))
    for (pc in .lta_cov_prior_pieces(state, alpha))
      val <- val + .lta_cov_prior_value(pc)
  val
}

# TRUE when .lta_log_prior() is zero at every parameter value, so a caller can
# skip differencing it. Mirrors that function's arms; anything it prices
# through another route (RI, the `blocks` families) answers FALSE.
.lta_prior_is_zero <- function(state, alpha) {
  if (!is.null(state$ri) || alpha > 0) return(FALSE)
  if (isTRUE(state$mm_fixed)) return(TRUE)
  fam <- class(state$mm$models[[1]])[1]
  if (fam %in% c("gaussian_unit", "gaussian_unit_nan")) return(TRUE)
  fam %in% c("bernoulli", "bernoulli_nan", "ordinal", "ordinal_nan") &&
    .bayes_alpha(state$mm$models[[1]], "categorical") <= 0
}

# The statuses whose item-j parameters at occasion t carry the measurement
# prior: every status, except in a joint model (fit_joint_classes()), whose
# smaller class variable is padded to the larger one's K. There only that
# occasion's real classes count, and none at all for an item column no case
# answers at that occasion (the shorter item list's padding).
.lta_prior_rows <- function(state, t, j) {
  ps <- state$prior_statuses
  if (is.null(ps)) return(seq_len(state$n_statuses))
  if (!state$prior_observed[t, j]) return(integer(0))
  seq_len(ps[t])
}

# The occasions of group `g` whose prior an item carries: every one, except in
# a joint model, where an item is priced only at the occasions some case
# answers it. The stacked joint layout (fit_joint_classes()) holds every item
# equal across both occasions while each item is observed at one of them, so
# the item is one measurement equation and carries one prior term, not two.
.lta_prior_occasions <- function(state, g, j) {
  po <- state$prior_observed
  if (is.null(po)) g else g[po[g, j]]
}

# The prior mass of an item cell priced over occasions `g` with `rows` real
# statuses. A status tie under different numbers of statuses per occasion
# (fit_lta(n_statuses = c(...))) carries one equation per occasion, each over
# that occasion's statuses, as .blocks_status_mstep() pools it
# (.status_prior_scale()); every other cell keeps the per-occasion form.
.lta_prior_tied <- function(state, g, tied)
  tied && length(g) > 1L && !is.null(state$prior_statuses)
.lta_prior_mass <- function(state, g, a) a * sum(1 / state$prior_statuses[g])

.lta_log_prior <- function(state, X, alpha, marginals = NULL) {
  # An outcome on the chain class carries its own prior (R/lta_distal.R),
  # added to whatever the rest of the model prices.
  if (.lta_distal_chain(state)) {
    rest <- state
    rest$mm$distal <- NULL
    v <- .lta_log_prior(rest, X, alpha, marginals)
    return(if (is.na(v)) v else v + .lta_distal_log_prior(state, X))
  }
  if (!is.null(state$ri))
    return(.lta_ri_log_prior(state, X, alpha, marginals))
  # A fixed emission (the three-step's step 3) has no free measurement
  # parameter, and a distal outcome attached to it is fitted without a prior,
  # so the structural term is the whole prior its M-step adds. Pricing it here
  # puts EM's stopping rule, the restart ranking and the acceptance of the
  # finish on the objective step 3 climbs; returning NA used to leave them on
  # the plain log-likelihood, which rejected the finish whenever the prior was
  # on and stopped EM early.
  if (isTRUE(state$mm_fixed)) return(.lta_log_prior_dt(state, alpha))

  fam <- class(state$mm$models[[1]])[1]
  known <- c("bernoulli", "bernoulli_nan",     # marginal-preserving Beta prior
             "gaussian_unit", "gaussian_unit_nan",  # no measurement prior at all
             "ordinal", "ordinal_nan")          # marginal-preserving Dirichlet prior
  # Every other item family: the measurement M-step is m_step.blocks() on the
  # occasion-stacked emission, so its prior is the one .em_log_prior() already
  # prices for a `blocks` model -- one term per occasion for a free item, one
  # pooled term scaled by the number of occasions for an invariant one -- with
  # the case weights passed exactly when .lta_em() passes them. Gaussian
  # variances, nominal and count items and a mixed item block all read it from
  # there (Part 53; checked by the finish landing on a long EM run).
  if (!fam %in% known) {
    if (inherits(state$mm, "blocks")) {
      w  <- state$weights_vec
      mp <- .em_blocks_family_log_prior(state$mm, X, state$n_statuses,
                                        if (all(w == 1)) NULL else w,
                                        nested_ok = TRUE)
      if (!is.na(mp)) return(.lta_log_prior_dt(state, alpha) + mp)
    }
    return(NA_real_)
  }

  val <- .lta_log_prior_dt(state, alpha)

  K   <- state$n_statuses
  Tn  <- state$n_times
  a_cat <- .bayes_alpha(state$mm$models[[1]], "categorical")
  if (a_cat > 0 && fam %in% c("bernoulli", "bernoulli_nan")) {
    if (is.null(marginals)) marginals <- .lta_prior_marginals(state, X)
    for (j in seq_len(state$n_items)) {
      # An item tied for some statuses only centres each group on its own
      # occasions' pooled marginal, which the per-occasion table does not hold.
      partial <- !is.null(state$mm$status_groups[[j]])
      for (gg in .lta_item_groups(state, j)) {
        g <- .lta_prior_occasions(state, gg$grp, j)
        if (!length(g)) next
        rows <- .lta_prior_rows(state, g[1], j)
        use  <- if (partial || !is.null(state$mm$fixed_cells))
          rows[rows %in% gg$ks] else rows
        if (!length(use)) next
        p  <- pmin(pmax(state$mm$models[[g[1]]]$parameters$pis[use, j],
                        1e-300), 1 - 1e-300)
        mj <- if (partial && length(g) > 1L)
          attr(marginals, "pooled")[[paste0(j, ":", paste(g, collapse = ","))]] %||%
            .lta_rho_prior_marginal(state, X, list(j = j, grp = g))
        else marginals[g[1], j]
        val <- val + (if (.lta_prior_tied(state, g, partial))
                        .lta_prior_mass(state, g, a_cat)
                      else length(g) * (a_cat / length(rows))) *
          sum(mj * log(p) + (1 - mj) * log1p(-p))
      }
    }
  } else if (a_cat > 0 && fam %in% c("ordinal", "ordinal_nan")) {
    # Mirrors .lta_ri_log_prior()'s ordinal arm exactly (fact (j)): the same
    # (a_cat / K) mass per occasion, spread over this item's S_r categories by
    # its weighted observed marginal rather than a single Bernoulli marginal.
    cats <- state$mm$models[[1]]$cats
    for (j in seq_len(state$n_items)) {
      Sj   <- cats[j]
      cols <- .ordinal_pis_cols(cats, j)
      for (gg in .lta_item_groups(state, j)) {
        g <- .lta_prior_occasions(state, gg$grp, j)
        if (!length(g)) next
        mj <- .lta_ordinal_prior_marginal(state, X, j, Sj, g)
        rows <- .lta_prior_rows(state, g[1], j)
        use  <- if (length(gg$ks) == state$n_statuses) rows else rows[rows %in% gg$ks]
        if (!length(use)) next
        p <- pmin(pmax(state$mm$models[[g[1]]]$parameters$pis[use, cols,
                                                              drop = FALSE],
                       1e-300), 1 - 1e-300)
        val <- val + (if (.lta_prior_tied(state, g, !is.null(state$mm$status_groups[[j]])))
                        .lta_prior_mass(state, g, a_cat)
                      else length(g) * (a_cat / length(rows))) *
          sum(sweep(log(p), 2, mj, "*"))
      }
    }
  }
  val
}

# The penalty and its gradient, as a function of the current `state`, returned
# together so the two can never be written from different formulae. The
# diagonal of its second derivatives comes with them for the Newton-type
# finish (.qn_lta_prior_grad(), R/qn_finish.R); every term is separable within
# its block.
.lta_penalty <- function(state, X, layout, alpha) {
  K <- state$n_statuses
  C <- state$n_classes %||% 1L
  # Read the way m_step.bernoulli() reads it -- off the sub-model, through
  # .bayes_alpha()'s own defaulting -- so the penalty here and the prior in the
  # M-step cannot be two different numbers.
  a_cat <- .bayes_alpha(state$mm$models[[1]], "categorical")
  a_var <- .bayes_alpha(state$mm$models[[1]], "variances")
  val <- 0
  grad <- numeric(0)
  curv <- numeric(0)
  cov_pieces <- NULL
  for (b in layout) {
    g <- numeric(b$len)
    h <- numeric(b$len)
    if (b$kind == "class" && alpha > 0) {
      # The class weights are themselves a conditional table -- C patterns,
      # one observation apiece -- so they carry the same (alpha / C) form as
      # delta and tau below; see .lta_log_prior(), which this mirrors exactly.
      p <- pmax(state$class_weights, 1e-300)
      val <- val + (alpha / C) * sum(log(p))
      g <- (alpha / C) * (1 - C * p[seq_len(C - 1L)])
      h <- -alpha * p[seq_len(C - 1L)] * (1 - p[seq_len(C - 1L)])
    } else if (b$kind == "delta" && alpha > 0) {
      p <- pmax(state$delta_c[[b$c]][.lta_delta_keep(state)], 1e-300)
      # Tied: one shared table, so it carries the whole alpha/K rather than a
      # C-th of it -- matching .lta_normalise(patterns = 1L) in the tied M-step,
      # and .lta_log_prior_dt(), which adds the C-th C times over identical
      # vectors and lands on the same number. Untied: the initial-status
      # distribution is estimated once per class, so its (alpha / K) mass is
      # shared C ways, matching .lta_normalise(patterns = C) in the M-step and
      # .lta_log_prior()'s (alpha / (C * K)) term. At C == 1 this is (alpha / K)
      # either way.
      # Over the statuses a case can start in (all K but in a joint model).
      Kr  <- length(p)
      a_d <- if (isTRUE(b$tied)) alpha / Kr else alpha / (C * Kr)
      val <- val + a_d * sum(log(p))
      g <- a_d * (1 - Kr * p[seq_len(Kr - 1L)])
      h <- -a_d * Kr * p[seq_len(Kr - 1L)] * (1 - p[seq_len(Kr - 1L)])
    } else if (b$kind == "tau" && alpha > 0) {
      p  <- pmax(state$tau_c[[b$c]][[b$i_mat]][b$k, b$allowed], 1e-300)
      m  <- length(p)
      # `alpha` is the whole transition table's mass, spread over its K origin
      # patterns -- times C, when a latent class conditions the table too --
      # matching .lta_normalise(patterns = K * C) in the M-step, over the
      # origins a case can start in.
      a_tau <- alpha / (.lta_tau_origins(state, b$i_mat) * C * m)
      val <- val + a_tau * sum(log(p))
      g <- a_tau * (1 - m * p[-m])
      h <- -a_tau * m * p[-m] * (1 - p[-m])
    } else if (b$kind %in% c("delta_beta", "tau_beta") && alpha > 0) {
      # A covariate regression: the piece .lta_log_prior_dt() prices for the
      # same block, with .covariate_prior_derivs()'s closed-form derivatives,
      # whose coefficient order is the packing's.
      if (is.null(cov_pieces)) cov_pieces <- .lta_cov_prior_pieces(state, alpha)
      # `[[` rather than `$`: a block without `k` would partially match `kind`.
      pc <- Find(function(p) identical(p$kind, b$kind) &&
                   identical(p[["i_mat"]], b[["i_mat"]]) &&
                   identical(p[["k"]], b[["k"]]),
                 cov_pieces)
      d <- .covariate_prior_derivs(.lta_perm_rows(pc$beta, .lta_reg_perm(state)),
                                   pc$Zu, pc$a)
      val <- val + .lta_cov_prior_value(pc)
      g <- d$gradient
      h <- diag(d$hessian)
      # A target model's fixed coefficients are not in the vector.
      if (!is.null(b$free)) { g <- g[b$free]; h <- h[b$free] }
    } else if (b$kind == "rho" && a_cat > 0) {
      p  <- pmin(pmax(.lta_block_sub(state, b$grp[1], b)$parameters$pis[
                        , .lta_block_col(b)], 1e-300), 1 - 1e-300)
      mj <- .lta_rho_prior_marginal(state, X, b)
      # The prior is one term per measurement equation, and there is one
      # equation per occasion with a_cat/K on each, so an item held invariant
      # over the occasions in `grp` carries that mass once per occasion, not
      # once in total. m_step.blocks() applies the same multiplier when it
      # pools the occasions.
      # Over the statuses .lta_prior_rows() names (all K but in a joint
      # model); the padding's cells carry no prior and get a zero gradient.
      occ   <- .lta_prior_occasions(state, b$grp, b$j)
      rows  <- if (length(occ)) .lta_prior_rows(state, occ[1], b$j) else integer(0)
      a_rho <- if (.lta_prior_tied(state, occ, !is.null(b$ks)))
        .lta_prior_mass(state, occ, a_cat)
      else length(occ) * a_cat / max(length(rows), 1L)
      # A block holding some statuses only (a tie by status) prices those.
      sel  <- b$ks %||% seq_len(K)
      use  <- if (is.null(b$ks)) rows else rows[rows %in% sel]
      val <- val + a_rho * sum((mj * log(p) + (1 - mj) * log1p(-p))[use])
      # On the logit scale the derivative collapses to a_rho * (m_j - rho).
      gk <- hk <- numeric(K)
      gk[use] <- (a_rho * (mj - p))[use]
      hk[use] <- (-a_rho * p * (1 - p))[use]
      g <- gk[sel]; h <- hk[sel]
    } else if (b$kind == "sn") {
      # An occasion model with residual covariances (R/lta_covariances.R):
      # the matrix prior, its centre and mass carried on the sub-model, once
      # per block (.lta_cov_log_prior()).
      m  <- state$mm$models[[b$grp[1]]]
      val <- val + .sn_theta_log_prior(m, m$theta_prior_s2)
      tp <- .sn_theta_prior_gh(m, m$theta_prior_s2)
      if (!is.null(tp)) { g <- tp$g; h <- diag(tp$H) }
    } else if (b$kind == "log_sd" && a_var > 0) {
      v  <- .lta_block_sub(state, b$grp[1], b)$parameters$covariances[
        , .lta_block_col(b)]
      s2 <- .lta_var_prior_marginal(state, X, b)
      # Truncated inverse-Wishart prior centred on the item's observed
      # marginal variance, spread over `length(grp)` occasions the same way
      # a_rho is above -- matching m_step.gaussian_diag()'s posterior mode
      # sigma^2 = (SS + (alpha/K) s^2) / (n + alpha/K).
      if (is.null(state$prior_statuses)) {
        a_v <- length(b$grp) * a_var / K
        v   <- v[b$ks %||% seq_len(K)]
        val <- val - 0.5 * a_v * sum(log(v) + s2 / v)
        g <- a_v * (s2 / v - 1)
        h <- -2 * a_v * s2 / v
      } else {
        # Padded statuses (fit_lta(n_statuses = c(...)), the joint model)
        # carry no prior, and each occasion's mass is spread over its real
        # statuses, as m_step.blocks() spreads it.
        occ  <- .lta_prior_occasions(state, b$grp, b$j)
        rows <- if (length(occ)) .lta_prior_rows(state, occ[1], b$j) else integer(0)
        a_v  <- if (.lta_prior_tied(state, occ, !is.null(b$ks)))
          .lta_prior_mass(state, occ, a_var)
        else length(occ) * a_var / max(length(rows), 1L)
        sel  <- b$ks %||% seq_len(K)
        use  <- if (is.null(b$ks)) rows else rows[rows %in% sel]
        val  <- val - 0.5 * a_v * sum((log(v) + s2 / v)[use])
        gk <- hk <- numeric(K)
        gk[use] <- (a_v * (s2 / v - 1))[use]
        hk[use] <- (-2 * a_v * s2 / v)[use]
        g <- gk[sel]; h <- hk[sel]
      }
    } else if (b$kind == "alpha" && a_cat > 0) {
      # Mirrors .lta_ri_log_prior() (R/lta_ri.R:294-316) term for item b$j.
      # `alpha` (the block) is one un-anchored logit per status -- no last-
      # category anchoring, unlike delta/tau/class -- so the gradient below
      # has one entry per status with no dropped last element. The value is
      # accumulated here only; the paired "lambda" block below shares the
      # same measurement term and would double-count it if it added val too.
      ri  <- state$ri
      prior_obs <- .lta_ri_prior_obs(ri, state$n_times, a_cat, K)  # per node
      mj  <- .lta_ri_item_marginal(X, state$weights_vec, state$n_items,
                                   state$n_times, b$j)
      lp  <- drop(ri$Dnode %*% ri$L[b$j, ])
      eta <- outer(ri$A[, b$j], lp, "+")     # K x Q, one column per node
      p   <- pmin(pmax(plogis(eta), 1e-300), 1 - 1e-300)
      val <- val + sum(sweep(mj * log(p) + (1 - mj) * log1p(-p), 2,
                             prior_obs, "*"))
      g   <- rowSums(sweep(mj - p, 2, prior_obs, "*"))
      h   <- -rowSums(sweep(p * (1 - p), 2, prior_obs, "*"))
    } else if (b$kind == "theta" && !is.null(state$ri) && a_cat > 0) {
      # Ordinal analogue of the "alpha" branch above -- .ordinal_theta_prior_
      # term() is the per-node value/gradient closed form, matching
      # .lta_ri_log_prior()'s ordinal arm exactly (fact (j)); the value is
      # accumulated here only, same reason as the binary case.
      ri   <- state$ri
      Q    <- length(ri$mass)
      Sj   <- ri$cats[b$j]
      cols <- .ordinal_theta_cols(ri$cats, b$j)
      theta_j <- ri$theta[, cols, drop = FALSE]
      prior_obs <- .lta_ri_prior_obs(ri, state$n_times, a_cat, K)  # per node
      mj  <- .lta_ri_item_marginal_ordinal(X, state$weights_vec,
                                           state$n_items, state$n_times, b$j, Sj)
      g <- numeric(b$len)
      h <- numeric(b$len)
      for (q in seq_len(Q)) {
        shift <- sum(ri$L[b$j, ] * ri$Dnode[q, ])
        term  <- .ordinal_theta_prior_term(theta_j, shift, mj, Sj)
        val   <- val + prior_obs[q] * term$value
        g     <- g + prior_obs[q] * term$grad
        h     <- h + prior_obs[q] * term$hess
      }
    } else if (b$kind == "lambda" && a_cat > 0 && !is.null(state$ri$theta)) {
      # Ordinal analogue of the binary "lambda" branch: the shift-derivative
      # sum is exactly the theta block's own status-summed first column (the
      # "eta_1" entry, which is shared with the shift by construction -- see
      # .ordinal_theta_prior_term()) times the node value, summed over nodes.
      ri   <- state$ri
      Q    <- length(ri$mass)
      Sj   <- ri$cats[b$j]
      cols <- .ordinal_theta_cols(ri$cats, b$j)
      theta_j <- ri$theta[, cols, drop = FALSE]
      prior_obs <- .lta_ri_prior_obs(ri, state$n_times, a_cat, K)  # per node
      mj  <- .lta_ri_item_marginal_ordinal(X, state$weights_vec,
                                           state$n_items, state$n_times, b$j, Sj)
      g <- numeric(b$len)
      h <- numeric(b$len)
      for (q in seq_len(Q)) {
        shift <- sum(ri$L[b$j, ] * ri$Dnode[q, ])
        term  <- .ordinal_theta_prior_term(theta_j, shift, mj, Sj)
        shift_grad <- sum(term$grad[seq_len(K)])
        # The shift moves every threshold as eta_1 does, so its curvature is
        # eta_1's.
        shift_curv <- sum(term$hess[seq_len(K)])
        g <- g + prior_obs[q] * shift_grad * ri$Dnode[q, ]
        h <- h + prior_obs[q] * shift_curv * ri$Dnode[q, ]^2
      }
    } else if (b$kind == "lambda" && a_cat > 0) {
      # Gradient only -- see the "alpha" branch just above for why.
      ri  <- state$ri
      prior_obs <- .lta_ri_prior_obs(ri, state$n_times, a_cat, K)  # per node
      mj  <- .lta_ri_item_marginal(X, state$weights_vec, state$n_items,
                                   state$n_times, b$j)
      lp  <- drop(ri$Dnode %*% ri$L[b$j, ])
      eta <- outer(ri$A[, b$j], lp, "+")
      p   <- pmin(pmax(plogis(eta), 1e-300), 1 - 1e-300)
      g   <- as.vector(crossprod(ri$Dnode, prior_obs * colSums(mj - p)))
      h   <- -as.vector(crossprod(ri$Dnode^2, prior_obs * colSums(p * (1 - p))))
    } else if (b$kind == "theta" && a_cat > 0) {
      # Non-RI ordinal: the single-node case of the RI arm above (shift = 0),
      # mirroring .lta_log_prior()'s own ordinal arm exactly (fact (j)).
      m    <- .lta_block_sub(state, b$grp[1], b)
      Sj   <- .lta_cat_info(m, .lta_block_col(b))$S
      theta_j <- .lta_cat_theta(m, .lta_block_col(b))
      occ   <- .lta_prior_occasions(state, b$grp, b$j)
      mj    <- .lta_ordinal_prior_marginal(state, X, b$j, Sj, occ)
      rows  <- if (length(occ)) .lta_prior_rows(state, occ[1], b$j) else integer(0)
      sel <- b$ks %||% seq_len(K)
      use <- if (is.null(b$ks)) rows else rows[rows %in% sel]
      if (length(use)) {
        a_rho <- if (.lta_prior_tied(state, occ, !is.null(b$ks)))
          .lta_prior_mass(state, occ, a_cat)
        else length(occ) * a_cat / length(rows)
        term  <- .ordinal_theta_prior_term(theta_j[use, , drop = FALSE], 0,
                                           mj, Sj)
        val   <- val + a_rho * term$value
        gm    <- matrix(0, K, Sj - 1L)
        hm    <- matrix(0, K, Sj - 1L)
        gm[use, ] <- a_rho * term$grad
        hm[use, ] <- a_rho * term$hess
        g     <- as.vector(gm[sel, , drop = FALSE])
        h     <- as.vector(hm[sel, , drop = FALSE])
      }
    } else if (b$kind == "ri_mass" && alpha > 0) {
      # Mirrors the "class" branch above with Q in place of C, matching the
      # implicit Dirichlet(alpha/Q, ...) prior .lta_normalise() applies at
      # R/lta_ri.R:277 (patterns = 1L there, so the whole alpha is spread
      # over the Q nodes rather than shared with C or K).
      Q <- length(state$ri$mass)
      p <- pmax(state$ri$mass, 1e-300)
      val <- val + (alpha / Q) * sum(log(p))
      g <- (alpha / Q) * (1 - Q * p[seq_len(Q - 1L)])
      h <- -alpha * p[seq_len(Q - 1L)] * (1 - p[seq_len(Q - 1L)])
    }
    grad <- c(grad, g)
    curv <- c(curv, h)
  }
  list(value = val, gradient = grad, curvature = curv)
}

# One L-BFGS climb from wherever EM stopped. Returns `state` unchanged -- never
# a worse fit, and never a fit whose stored posteriors describe other
# parameters -- if the climb does not improve the objective or the model is
# outside the score blocks' scope.
.lta_refine_lbfgs <- function(state, X, alpha = 1.0, max_iter = 200L) {
  if (!.lta_scores_full(state)) return(state)
  # A state with a frozen block (the two-step estimator, fit_lta(n_steps = 2))
  # must not be polished: the packing below carries the measurement parameters
  # with everything else, so the climb would quietly free exactly what the
  # freeze holds fixed. refine_lbfgs() (R/em_core.R) declines for the same
  # reason.
  if (length(state$frozen)) return(state)
  w <- state$weights_vec

  layout <- .lta_par_layout(state)
  par0   <- .lta_par_pack(state, layout)

  objective <- function(par) {
    st <- .lta_par_unpack(par, state, layout)
    sc <- .lta_score_matrix(st, X)
    if (is.null(sc)) return(NULL)
    pen <- .lta_penalty(st, X, layout, alpha)
    list(state = st,
         value = sum(w * sc$ll) + pen$value,
         gradient = colSums(sweep(sc$S, 1, w, "*")) + pen$gradient)
  }

  # `optim()` asks for value and gradient separately and asks for both at the
  # same point far more often than not; the forward-backward pass behind them
  # is the expensive part, so it is computed once and reused.
  cache <- NULL
  at <- function(par) {
    if (is.null(cache) || !identical(cache$par, par))
      cache <<- c(list(par = par), objective(par))
    cache
  }

  # Box the logit-scale blocks. Under pure maximum likelihood -- no measurement
  # prior -- the optimum of a sparse LTA can sit ON the boundary, and L-BFGS
  # goes there directly where EM only creeps towards it. That is a real
  # optimum and not a failure, but a rho of exactly 0 or 1 is a degenerate
  # starting point for any later E-step: `refine_from` handed such a donor
  # collapsed by three log-likelihood units, because the responsibilities it
  # implies are themselves degenerate. +/-25 on the logit scale is a
  # probability of 1.4e-11, near enough to the boundary to lose nothing that
  # can be measured and far enough from it to stay a usable fit. Gaussian
  # means are unbounded; they have no boundary to reach.
  # `lambda` is a random-intercept loading -- unbounded, like `mu` -- but
  # does not carry the `"mu"` kind name, so it is excluded from the box the
  # same way. `ri_beta`, a regression coefficient on the factor, is unbounded
  # for the same reason.
  # `dif`, a proportional-odds slope on the threshold scale, is unbounded for
  # the same reason `lambda` is.
  bounded <- unlist(lapply(layout, function(b)
    rep(!(b$kind %in% c("mu", "lambda", "ri_beta", "dif", "sn")), b$len)),
    use.names = FALSE)
  lo <- ifelse(bounded, -25, -Inf)
  hi <- ifelse(bounded,  25,  Inf)
  # EM can itself arrive at a boundary, which would put the starting vector
  # outside that box; pull it in before optim() is asked to respect it.
  par0 <- pmin(pmax(par0, lo), hi)

  base <- at(par0)
  if (is.null(base$value) || !is.finite(base$value)) return(state)

  opt <- tryCatch(
    stats::optim(par0,
                 fn = function(p) { v <- at(p)$value
                                    if (is.finite(v)) -v else .Machine$double.xmax },
                 gr = function(p) -at(p)$gradient,
                 method = "L-BFGS-B", lower = lo, upper = hi,
                 control = list(maxit = max_iter)),
    error = function(e) NULL)
  if (is.null(opt)) return(state)

  final <- at(opt$par)
  if (!is.finite(final$value) || final$value <= base$value) return(state)

  # The polished parameters need their own E-step before they are returned:
  # gamma, xi and the path entropy all describe the parameters they were
  # computed at, and handing back new parameters with the old posteriors
  # attached is the write-back error d5e1a06 fixed elsewhere in this package.
  # `max_iter = 0` runs no EM iteration at all: .lta_em() falls straight
  # through to its own closing E-step, which is exactly the write-back wanted
  # here -- the polished parameters kept, every posterior recomputed at them.
  out <- .lta_em(final$state, X, max_iter = 0L, alpha = alpha)
  out$refined_lbfgs <- TRUE
  if (out$loglik < state$loglik) return(state)
  # `max_iter = 0` above means .lta_em() ran no iteration, so both of these
  # come back describing the E-step rather than the search: `converged`
  # re-initialised to FALSE and `n_iter` to 0. They belong to the EM run this
  # polish was handed, so they are carried over. Without the second line a
  # polished fit printed "Converged: TRUE (in 0 iterations)".
  out$converged <- state$converged
  out$n_iter    <- state$n_iter
  out
}

# Seed one EM run from a fitted model's own converged parameters. The state is
# built exactly as a random start would build it -- that is what fixes the
# scaffolding the driver expects, the allowed-transition masks and the emission
# skeleton included -- and then every free quantity is overwritten from the
# donor. A regression the donor does not have starts at the coefficients that
# reproduce the donor's own probabilities (.lta_seed_regressions()).
.lta_refine_start <- function(state, X, donor) {
  state <- .lta_random_start(state, X)

  state$delta_c <- donor$delta_c
  state$tau_c   <- donor$tau_c
  # A covariate donor has no delta_c/tau_c at all -- .lta_random_start()
  # nulled delta_beta/tau_beta above on the assumption every restart begins
  # from probabilities, which does not hold when refine_from hands over a
  # donor that was itself a covariate fit; carry its regression coefficients
  # over directly instead, exactly as the loadings/measurement model below
  # are carried over rather than re-derived.
  # Only a regression of the same shape is carried; one this fit writes
  # differently (the joint two-step's step 1 regresses each variable on the
  # item covariates alone, step 2 adds the origin) is seeded from the donor's
  # probabilities below instead.
  if (!is.null(donor$delta_beta) &&
      identical(colnames(donor$Z_delta), colnames(state$Z_delta)))
    state$delta_beta <- donor$delta_beta
  if (!is.null(donor$tau_beta) && .lta_same_tau_design(state, donor))
    state$tau_beta <- donor$tau_beta
  if (!is.null(donor$ri_beta))    state$ri_beta    <- donor$ri_beta
  if (state$n_classes > 1L) state$class_weights <- donor$class_weights
  state <- .lta_target_zero(.lta_seed_regressions(state))

  # An RI fit may take a regular-LTA donor: seed delta, tau and the RI
  # intercepts A from its converged solution and leave the loadings L at their
  # small random draw (roadmap ### 14.10.7). The donor's own `pis` is exactly
  # the K x R intercept table an RI model with L == 0 would report.
  if (!is.null(state$ri) && is.null(donor$ri)) {
    state$ri$A <- qlogis(pmin(pmax(donor$mm$models[[1]]$parameters$pis,
                                   0.05), 0.95))
    return(state)
  }

  mm <- .copy_emission_parameters(state$mm, donor$mm)
  if (is.null(mm))
    stop("`refine_from` has a measurement model of a different shape from the ",
         "one this fit asks for, so its solution cannot be continued.",
         call. = FALSE)
  state$mm <- .blocks_fixed_enforce(mm)

  # An RI donor hands over its own random intercept too. The integrated `pis`
  # just copied are only its summary; the intercepts (or ordinal thresholds)
  # and loadings are the parameters EM iterates, and leaving them at the random
  # draw restarted half the model. The table is then rebuilt on this fit's own
  # nodes, so a donor fitted on a coarser grid starts consistent with the
  # finer one.
  if (!is.null(state$ri) && !is.null(donor$ri)) {
    if (!identical(state$ri$kind, donor$ri$kind))
      stop(sprintf(paste0(
        "`refine_from` has a %s random intercept and this fit asks for a %s ",
        "one, so its solution cannot be continued."),
        donor$ri$kind, state$ri$kind), call. = FALSE)
    if (!identical(dim(state$ri$L), dim(donor$ri$L)))
      stop("`refine_from` has a random intercept of a different shape from ",
           "the one this fit asks for, so its solution cannot be continued.",
           call. = FALSE)
    state$ri$L <- donor$ri$L
    if (!is.null(donor$ri$theta)) {
      state$ri$theta <- donor$ri$theta
      state$ri$cats  <- donor$ri$cats
    } else {
      state$ri$A <- donor$ri$A
    }
    if (identical(state$ri$kind, "binary") &&
        length(donor$ri$mass) == length(state$ri$mass))
      state$ri$mass <- donor$ri$mass
    # The item slopes are measurement parameters too; left at the start's
    # zero, a two-step's step 2 held them there.
    if (!is.null(state$dif) && !is.null(donor$dif) &&
        identical(dim(state$dif$beta), dim(donor$dif$beta)))
      state$dif$beta <- donor$dif$beta
    pis <- .lta_ri_integrated_pis(state$ri, state$n_statuses, state$n_items)
    for (t in seq_along(state$mm$models))
      state$mm$models[[t]]$parameters$pis <- pis
  }
  state
}

# Whether the donor's transition regression is written on the same design as
# this fit's: the same columns from the same origin and the same destinations.
.lta_same_tau_design <- function(state, donor) {
  isTRUE(state$tau_independent) == isTRUE(donor$tau_independent) &&
    identical(state$transition_effects, donor$transition_effects) &&
    identical(.lta_tau_keep(state), .lta_tau_keep(donor)) &&
    identical(state$tau_keep, donor$tau_keep) &&
    identical(state$tau_origins, donor$tau_origins) &&
    identical(colnames(.lta_tau_design(state, 1L, 1L)),
              colnames(.lta_tau_design(donor, 1L, 1L)))
}

# A regression the donor has no coefficients for -- predictors added in the
# continued fit -- starts where the donor is: intercept and origin terms set
# from the log-ratios of its own initial-status and transition probabilities,
# every slope at zero, so the first E-step is the donor's. Started from zero
# coefficients instead, the first M-step was not an EM step from the donor at
# all. On a donor whose transition table holds exact zeros, the ordinary
# maximum-likelihood outcome for a sparse table, that separated fit stopped
# below its starting point, the log-likelihood fell, and the run settled on a
# worse solution than the model it nests. Probabilities are floored at 1e-6
# so every log-ratio is finite without distorting a row whose reference
# status is the empty one. The floor moves the starting log-likelihood by at
# most n * 1e-6, and it matters for what is printed: a term for an empty cell
# is not identified, the likelihood is flat along it and EM leaves it about
# where it started. Started at the edge of the +/-25 box the finish uses, it
# stays there, where the curvature its standard error is computed from is
# numerically zero.
.lta_seed_regressions <- function(state) {
  K <- state$n_statuses
  logratio <- function(p) {
    l <- log(pmax(p, 1e-6))
    l - l[K]
  }
  dk <- .lta_delta_keep(state); Kr <- length(dk)
  if (!is.null(state$Z_delta) && is.null(state$delta_beta)) {
    B <- matrix(0, Kr, ncol(state$Z_delta))
    l <- log(pmax(state$delta_c[[1L]][dk], 1e-6))
    B[, 1L] <- l - l[Kr]
    state$delta_beta <- B
  }
  Tn <- state$n_times
  if (!is.null(state$Z_tau) && is.null(state$tau_beta) && Tn > 1L) {
    mats <- if (isTRUE(state$tau_homogeneous)) 1L else Tn - 1L
    # Over the regression's own destinations (.lta_tau_keep()), the last of
    # them the reference.
    state$tau_beta <- lapply(seq_len(mats), function(m) {
      keep <- .lta_tau_keep(state, m); Kd <- length(keep)
      lr_d <- function(p) { l <- log(pmax(p, 1e-6)); l - l[Kd] }
      # The pair's own origins (.lta_tau_origin_keep()).
      Kr <- length(.lta_tau_origin_keep(state, m))
      P <- state$tau_c[[1L]][[m]][, keep, drop = FALSE]
      Lr <- t(apply(P, 1L, lr_d))
      if (identical(state$transition_effects, "by_origin"))
        return(lapply(seq_len(K), function(k) {
          B <- matrix(0, Kd, ncol(state$Z_tau))
          B[, 1L] <- Lr[k, ]
          B
        }))
      B <- matrix(0, Kd, ncol(.lta_tau_design(state, 1L, m)))
      if (isTRUE(state$tau_independent)) {
        B[, 1L] <- lr_d(colMeans(P))
      } else {
        # The last origin a case can start in is the design's reference.
        B[, 1L] <- Lr[Kr, ]
        for (k in seq_len(Kr - 1L)) B[, 1L + k] <- Lr[k, ] - Lr[Kr, ]
      }
      B
    })
  }
  state
}

.lta_random_start <- function(state, X) {
  K  <- state$n_statuses
  Tn <- state$n_times
  C  <- state$n_classes

  # Each restart begins from probabilities rather than from regression
  # coefficients; the first M-step fits the regressions to them.
  state$delta_beta <- NULL
  state$tau_beta   <- NULL

  if (C > 1L) state$class_weights <- .lta_normalise(.rdirichlet1(C, 5) * 10, 0)

  for (c in seq_len(C)) {
    state$delta_c[[c]] <- .lta_normalise(.rdirichlet1(K, 5) * 10, 0,
                                         allowed = state$delta_allowed)

    for (t in seq_len(max(Tn - 1L, 0L))) {
      m <- matrix(0, K, K)
      for (k in seq_len(K)) {
        # Start with mass concentrated on staying put: transition matrices in
        # practice are diagonally dominant, and a diffuse start makes the label
        # of a status drift between occasions before the measurement model
        # settles. Across classes the concentration is varied rather than
        # shared, because classes that start alike stay alike - a mixture whose
        # chains are drawn from one distribution collapses onto a single chain.
        stay <- if (C == 1L) 2 else 2 * c / C
        draw <- .rdirichlet1(K, 1) + (seq_len(K) == k) * stay
        m[k, ] <- .lta_normalise(draw, 0, state$tau_allowed_c[[c]][[t]][k, ])
      }
      state$tau_c[[c]][[t]] <- m
    }
    # The transition-free model has to START at the model being fitted, not
    # at a diagonally dominant neighbour of it: collapse each drawn matrix
    # onto its own column means, which is one destination distribution shared
    # by every origin. The M-step would impose it at the first iteration
    # anyway; doing it here means the first E-step is not taken under a
    # different model from the one the restart is ranked as.
    if (isTRUE(state$tau_independent) && Tn > 1L)
      state$tau_c[[c]] <- lapply(state$tau_c[[c]], function(m)
        matrix(colMeans(m), K, K, byrow = TRUE))
    if (isTRUE(state$tau_homogeneous) && Tn > 1L)
      state$tau_c[[c]] <- rep(state$tau_c[[c]][1], Tn - 1L)
  }

  state$mm <- init_params(state$mm, X, NULL)
  # Drawn only for an outcome on the chain class, so no other fit's random
  # stream moves.
  if (.lta_distal_chain(state))
    state$mm$distal <- .lta_distal_jitter(state$mm$distal, X, state$mm)

  if (!is.null(state$ri)) {
    J <- state$n_items
    R <- J
    M <- ncol(state$ri$Dnode)
    pis0 <- state$mm$models[[1]]$parameters$pis
    if (.lta_is_ordinal_model(state$mm$models[[1]])) {
      cats <- state$mm$models[[1]]$cats
      state$ri$theta <- .ordinal_theta_from_pis(pis0, cats)
      state$ri$cats  <- cats
    } else {
      state$ri$A <- qlogis(pmin(pmax(pis0, 0.05), 0.95))
    }
    # Never start a loading at exactly 0: 14.3 says zero is a stationary ridge
    # a restart placed there cannot leave, and the failure it causes -- the fit
    # equals regular LTA -- is indistinguishable from a real "no random
    # intercept needed" result (roadmap ### 14.10.10, failure mode 4). The
    # degenerate factor is the one exception, because equalling regular LTA is
    # exactly what it is for. It draws NO random numbers: any change to what
    # this function consumes moves every seeded fit and every locked target.
    state$ri$L <- if (.lta_ri_loading_free(state)) {
      matrix(stats::runif(R * M, 0.2, 0.8), R, M)
    } else matrix(0, R, M)
    if (!is.null(state$Z_ri)) state$ri_beta <- matrix(0, ncol(state$Z_ri), 1L)
    if (state$ri$kind == "binary")
      state$ri$mass <- rep(1 / length(state$ri$mass), length(state$ri$mass))
    state$mm$models[[1]]$parameters$pis <-
      .lta_ri_integrated_pis(state$ri, K, R)
    for (t in seq_len(Tn))
      state$mm$models[[t]]$parameters$pis <- state$mm$models[[1]]$parameters$pis
  }
  state
}
