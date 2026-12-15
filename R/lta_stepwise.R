# ==============================================================================
# add_outcome() on a mixture LTA: a distal outcome on the type of change
#
# A mixture latent Markov model (fit_lta(n_classes >= 2), or mover_stayer =
# TRUE) has a latent class above the chain of statuses: each person's pattern
# of change. The stepwise analyses relate an outcome to that class without
# letting the outcome redefine it, exactly as add_outcome() does for the
# classes of a cross-sectional model. Rather than a second step-3 engine, the
# fitted LTA is presented to the existing one as a measurement model whose
# only job is to say how likely each case's responses are under each class:
#
#   distal_on = "chain":  L[i, c]          = log P(y_i | class c)
#                         weights[c]       = P(class c)
#   distal_on = "both":   L[i, (c, k)]     = log P(y_i | class c, S_T = k)
#                         weights[(c, k)]  = P(class c) P(S_T = k | class c)
#   distal_on = "last":   L[i, k]          = log P(y_i | S_T = k)
#                         weights[k]       = P(S_T = k)
#
# (columns ordered (c - 1) K + k, as fit_lta(distal_on = "both")'s table).
# Under these the ordinary E-step returns the LTA's own class (pair)
# posteriors, so BCH, ML and the two-step run unchanged. The "measurement
# model" (class `lta_frozen`) keeps the LTA and its packed parameter vector,
# and recomputes L and the weights from any point of that vector: that is all
# the step-1 corrections of the step-3 and two-step variances need
# (.step1_pack(), .step1_unpack(), .step1_ll_case(), R/step3_variance.R), and
# the LTA's own prior prices step 1's curvature, as its own standard errors do.
#
# "last" needs no classes above the chain, so it serves every LTA, and a
# random-intercept LTA too: its occasions cannot be separated (the factor
# runs through all of them), so the whole fitted model is what classifies,
# and P(y_i | S_T = k) integrates the factor out (.lta_ri_e_step()). For an
# outcome on the last status the per-occasion BCH weights of a product
# construction collapse to the last occasion's (each row of an inverted
# error table sums to one), so BCH here is the one-variable BCH on S_T.
# ==============================================================================

# Refuse what the adapter does not describe, then build the stand-in fit.
.lta_stepwise_proxy <- function(fit, distal_on = NULL, verb = "add_outcome") {
  C <- fit$n_classes %||% 1L
  on <- distal_on %||% if (C < 2L) "last" else "chain"
  if (!is.character(on) || length(on) != 1L || !on %in% c("chain", "both", "last"))
    stop('`distal_on` must be "last", "chain" or "both".', call. = FALSE)
  if (C < 2L && on != "last")
    stop(sprintf(paste0("`distal_on = \"%s\"` relates the outcome to the type ",
                        "of change, which needs a mixture: `n_classes >= 2` or ",
                        "`mover_stayer = TRUE`. For the state at the last ",
                        "wave use `distal_on = \"last\"`."), on), call. = FALSE)
  if (!is.null(fit$mm$distal))
    stop("This model already carries a distal outcome, so its classes were ",
         "shaped by it. Fit it without `distal`, then call `", verb, "()`.",
         call. = FALSE)
  # A higher-order fit is said in its own words: the outcome or the
  # predictors are related to the profiles of a one-step fit, with this
  # function's own `n_steps` choosing how.
  if (inherits(fit, "higher_order") && isTRUE(fit$n_steps %in% c(2, 3)))
    stop(sprintf(paste0("`%s()` needs a higher-order fit made with `n_steps = ",
                        "1`; this one was fitted in %d steps. Refit with ",
                        "`n_steps = 1`; `%s()`'s own `n_steps` then sets how ",
                        "the profiles are held fixed."),
                 verb, as.integer(fit$n_steps), verb), call. = FALSE)
  # Covariates and a group on the initial status or the transitions are read
  # through each case's own tables (.lta_frozen_pieces()); a mixture LTA does
  # not take them, so they meet only the last status here. Covariates on the
  # items (`predictors_items`) ride the random-intercept path's per-pattern
  # emission tables (.lta_ri_logB()), so L is each case's own; the step-1
  # vector packs their slopes. The classification table stays pooled: the
  # covariate is not in step 3, and an outcome that does not depend on it
  # given the status averages its tables back to the pooled one.
  bad <- c("covariates beside classes of change" = C > 1L &&
             .lta_case_varying(fit),
           "a step-3 fit" = isTRUE(fit$n_steps %in% c(2, 3)))
  if (any(bad))
    stop(sprintf("`%s()` on a latent transition model is not yet available with %s.",
                 verb, paste(names(bad)[bad], collapse = ", ")), call. = FALSE)
  # A transition-free fit (the higher-order model, fit_higher_order()) ties
  # every origin row of an occasion to one vector: it is packed on the
  # reduced vector, one free vector per occasion and class, which the shared
  # standard errors use too (.qn_lta_reduction(), R/qn_finish.R). `lta`
  # then holds the state the ordinary layout packs, the flag off.
  red <- NULL
  if (isTRUE(fit$tau_independent) && is.null(fit$tau_beta)) {
    red <- .qn_lta_reduction(fit)
    if (is.null(red))
      stop("`", verb, "()` cannot use this latent transition model: its ",
           "parameters cannot be packed.", call. = FALSE)
  }
  base <- if (is.null(red)) fit else red$state
  if (!.lta_par_packable(base))
    stop("`", verb, "()` cannot use this latent transition model: its ",
         "parameters cannot be packed.", call. = FALSE)

  X      <- fit$data
  layout <- if (is.null(red)) .lta_par_layout(fit) else red$layout
  par    <- if (is.null(red)) .lta_par_pack(fit, layout) else red$r0
  mm <- structure(list(
    lta = base, red = red, se = fit$se, X = X, layout = layout, on = on,
    alpha = fit$prior_smoothing %||% 0,
    marg  = tryCatch(.lta_prior_marginals(fit, X), error = function(e) NULL),
    n_lta_params = fit$n_params,
    # The class (pair) weights' prior is the LTA's, inside `prior` below.
    bayes_constants = list(latent = 0, categorical = 0, poisson = 0,
                           variances = 0)),
    class = "lta_frozen")
  pc <- .lta_frozen_pieces(mm, fit)
  mm$L <- pc$L; mm$prior <- pc$prior; mm$par <- par

  n <- nrow(X)
  st <- list(
    mm = mm, sm = NULL, weights = pc$weights, n_components = ncol(pc$L),
    data = matrix(seq_len(n), ncol = 1L, dimnames = list(NULL, "case")),
    sample_weights = fit$weights_vec %||% rep(1, n),
    n_eff = fit$n_eff %||% n, weight_type = fit$weight_type,
    # A survey design is carried as a cross-sectional fit carries it: the
    # step-3 sandwiches read the strata and clusters; step 1's term is still
    # the model-based one (.step1_variance()), where a cross-sectional step 1
    # now takes its own design sandwich (.step1_design_vcov()).
    strata = if (isTRUE(fit$has_survey_design)) fit$strata,
    cluster = if (isTRUE(fit$has_survey_design)) fit$cluster,
    has_survey_design = isTRUE(fit$has_survey_design),
    missing_data = fit$missing_data,
    bayes_constants = fit$bayes_constants,
    n_starts = fit$metrics$n_starts, n_replicated = fit$metrics$n_replicated,
    n_requested = fit$metrics$n_requested,
    lta = fit, distal_on = on, n_steps = 3L,
    lta_Z = .lta_status_predictors(fit))
  e <- e_step(st, st$data, NULL)
  st$log_resp    <- e$log_resp
  st$lower_bound <- e$log_prob_norm
  class(st) <- c("lta_outcome", "mixture_model")
  st
}

# The covariates (and a group's dummies) an LTA regressed its initial status
# or transitions on, one column each, without the intercept: what an ML step
# 3 regresses the last status on beside the outcome, since its class sizes
# are re-estimated there and the LTA's differ by case. NULL without any.
.lta_status_predictors <- function(fit) {
  Z <- cbind(fit$Z_delta, fit$Z_tau)
  if (is.null(Z)) return(NULL)
  Z <- Z[, colnames(Z) != "Intercept", drop = FALSE]
  Z <- Z[, !duplicated(colnames(Z)), drop = FALSE]
  if (!ncol(Z)) NULL else Z
}

# L, the weights and the LTA's log-prior at an LTA state `st`.
#
# With covariates or a group (.lta_case_varying()) each case has its own
# initial-status and transition tables, so P(S_T = k | z_i) differs by case.
# It is folded into L: column k is log P(x_i, S_T = k | z_i) less the log of
# the sample's average P(S_T = k | z_i), and the weights are that average.
# weights x exp(L) is then each case's own joint probability, so the E-step
# returns the LTA's posterior exactly, and a two-step holding the weights
# holds each case's own status probabilities. Without covariates the average
# is the one table and nothing changes.
.lta_frozen_pieces <- function(mm, st) {
  X  <- mm$X
  C  <- st$n_classes; K <- st$n_statuses; Tn <- st$n_times
  n  <- nrow(X)
  w  <- st$weights_vec %||% rep(1, n)
  C  <- C %||% 1L
  cv <- .lta_case_varying(st)
  if (!is.null(st$ri)) {
    # The factor is integrated out per class (.lta_ri_e_step()); each class's
    # `ll` and last-occasion `gamma` are what the forward-backward pass gives
    # a model without one.
    fb <- .lta_ri_class_pieces(st, X, w)
  } else {
    logB <- .lta_emission_loglik(st$mm, X)
    fb <- lapply(seq_len(C), function(c) {
      sub <- .lta_class_state(st, c)
      if (cv) .lta_last_pass(logB, sub, w)
      else .lta_forward_last(logB, log(pmax(sub$delta, 1e-300)),
                             lapply(sub$tau, function(m) log(pmax(m, 1e-300))))
    })
  }
  ll <- matrix(vapply(fb, `[[`, numeric(n), "ll"), n)
  pi <- pmax(st$class_weights %||% 1, 1e-300)
  ms <- .lta_status_marginals(st, n, w)
  if (mm$on == "chain") {
    L <- ll; wts <- pi
  } else if (mm$on == "last") {
    # log P(x_i, S_T = k) summed over the classes, less log P(S_T = k).
    lp <- lapply(seq_len(C), function(c)
      log(pi[c]) + ll[, c] + log(pmax(fb[[c]]$gamma[[Tn]], 1e-300)))
    wts <- Reduce(`+`, lapply(seq_len(C), function(c) pi[c] * ms$m[[c]]))
    L <- matrix(0, n, K)
    for (k in seq_len(K))
      L[, k] <- logsumexp(vapply(lp, function(a) a[, k], numeric(n)),
                          MARGIN = 1) - log(wts[k])
  } else {
    L <- matrix(0, n, C * K); wts <- numeric(C * K)
    for (c in seq_len(C)) {
      m <- ms$m[[c]]
      g <- pmax(fb[[c]]$gamma[[Tn]], 1e-300)
      for (k in seq_len(K)) {
        j <- (c - 1L) * K + k
        L[, j] <- ll[, c] + log(g[, k]) - log(m[k])
        wts[j] <- pi[c] * m[k]
      }
    }
  }
  prior <- tryCatch(.lta_log_prior(st, X, mm$alpha, mm$marg),
                    error = function(e) NA_real_)
  list(L = L, weights = wts / sum(wts), prior = prior)
}

# Whether a state's initial-status or transition tables differ by case: a
# covariate or a group on either.
.lta_case_varying <- function(st)
  !is.null(st$delta_beta) || !is.null(st$tau_beta)

# A class's case log-likelihood and last-occasion posterior when its tables
# differ by case: the full pass, which takes them in that form.
.lta_last_pass <- function(logB, sub, w) {
  fb <- .lta_forward_backward(logB, .lta_log_delta(sub), .lta_log_tau(sub), w)
  list(ll = fb$ll, gamma = fb$gamma)
}

# P(S_T = k | c), per class: the class's initial distribution carried
# through its transition tables (a table shared by every interval is stored
# once). With case-varying tables, each case's own (`M`, n x K per class:
# the same pass with no emission) and their weighted average (`m`).
.lta_status_marginals <- function(st, n, w) {
  C <- st$n_classes %||% 1L; K <- st$n_statuses; Tn <- st$n_times
  if (!.lta_case_varying(st))
    return(list(m = lapply(seq_len(C), function(c) {
      sub <- .lta_class_state(st, c)
      m <- matrix(sub$delta, 1L)
      if (Tn > 1L) for (t in seq_len(Tn - 1L))
        m <- m %*% sub$tau[[min(t, length(sub$tau))]]
      pmax(as.vector(m), 1e-300)
    }), M = NULL))
  zero <- rep(list(matrix(0, n, K)), Tn)
  M <- lapply(seq_len(C), function(c)
    .lta_last_pass(zero, .lta_class_state(st, c), w)$gamma[[Tn]])
  list(m = lapply(M, function(P) pmax(colSums(w * P) / sum(w), 1e-300)), M = M)
}

# The class (pair) weights alone, as .lta_frozen_pieces() forms them, without
# a pass over the data's responses.
.lta_frozen_weights <- function(mm, st) {
  C  <- st$n_classes %||% 1L
  pi <- pmax(st$class_weights %||% 1, 1e-300)
  if (mm$on == "chain") return(pi / sum(pi))
  n  <- nrow(mm$X)
  ms <- .lta_status_marginals(st, n, st$weights_vec %||% rep(1, n))
  wts <- if (mm$on == "last")
    Reduce(`+`, lapply(seq_len(C), function(c) pi[c] * ms$m[[c]]))
  else unlist(lapply(seq_len(C), function(c) pi[c] * ms$m[[c]]))
  wts / sum(wts)
}


# The frozen measurement model's interface. `X` is the column of case indices
# the stand-in fit carries as its data, so a row subset reads the matching
# rows of L.
log_likelihood.lta_frozen <- function(model_state, X, ...)
  model_state$L[X[, 1L], , drop = FALSE]

n_parameters.lta_frozen <- function(model_state, ...)
  max(0L, as.integer(model_state$n_lta_params) - (ncol(model_state$L) - 1L))

m_step.lta_frozen <- function(model_state, X, resp, ...) model_state
init_params.lta_frozen <- function(model_state, X, resp, ...) model_state

# Step 1's packed vector is the LTA's; moving it moves the class (pair)
# weights as well as L, so both are rebuilt (called from .step1_pack() and
# .step1_unpack(), R/step3_variance.R).
.lta_frozen_unpack <- function(model_state, par) {
  mm <- model_state$mm
  full <- if (is.null(mm$red)) par else par[mm$red$src]
  st <- .lta_par_unpack(full, mm$lta, mm$layout)
  # The reduced vector's rows are equal by construction; the flag puts back
  # the model's own prior on them.
  if (!is.null(mm$red)) st$tau_independent <- TRUE
  pc <- .lta_frozen_pieces(mm, st)
  mm$L <- pc$L; mm$prior <- pc$prior; mm$par <- par
  model_state$mm      <- mm
  model_state$weights <- pc$weights
  model_state
}

# The last occasion's emission with a component held fixed: `state$clamp_last`
# is n x K, 0 in the status a case is held in and -Inf elsewhere. NULL (every
# fit but the copies .lta_frozen_dA() scores) leaves `logB` as it is.
.lta_clamp_last <- function(logB, state) {
  cl <- state$clamp_last
  if (is.null(cl)) return(logB)
  Tn <- length(logB)
  logB[[Tn]] <- logB[[Tn]] + cl
  logB
}

# The derivatives of the stand-in fit's A[i, j] = L[i, j] + log w_j in the
# LTA's packed vector, without moving it. Every column of A is a joint
# log-probability of the case's responses and one component: log P(y_i,
# S_T = k) on "last", log P(y_i, class c) on "chain", log P(y_i, c, S_T = k)
# on "both". By the Fisher identity its gradient is the expected
# complete-data score given the responses AND that component, which is the
# LTA's own case score (.lta_score_matrix(), R/lta.R) with the component
# held fixed: the last occasion's emission (`clamp_last`) or the class
# weights (`clamp_class`) set to -Inf outside it. One score pass per
# component, where differencing takes two passes of the whole model per
# parameter (for a random-intercept LTA, each a forward pass per quadrature
# node). Returns an n x J x p1 array on the stand-in's packing (the reduced
# vector's columns summed over its source rows), or NULL where the score
# blocks do not describe the vector; the caller then differences.
.lta_frozen_dA <- function(model_state) {
  mm <- model_state$mm
  if (!inherits(mm, "lta_frozen")) return(NULL)
  X  <- mm$X
  shared <- !is.null(mm$red)
  full <- if (shared) mm$par[mm$red$src] else mm$par
  st <- tryCatch(.lta_par_unpack(full, mm$lta, mm$layout),
                 error = function(e) NULL)
  if (is.null(st)) return(NULL)
  if (shared) st$tau_independent <- TRUE
  C  <- st$n_classes %||% 1L
  K  <- st$n_statuses
  n  <- nrow(X)
  p1 <- length(mm$par)
  cs <- switch(mm$on, last = rep(NA_integer_, K), chain = seq_len(C),
               both = rep(seq_len(C), each = K))
  ks <- switch(mm$on, last = seq_len(K), chain = rep(NA_integer_, C),
               both = rep(seq_len(K), C))
  held <- function(m, j) { z <- matrix(-Inf, n, m); z[, j] <- 0; z }
  out <- array(0, c(n, length(cs), p1))
  for (j in seq_along(cs)) {
    s <- st
    if (!is.na(ks[j])) s$clamp_last  <- held(K, ks[j])
    if (!is.na(cs[j])) s$clamp_class <- held(C, cs[j])
    sc <- tryCatch(.lta_score_matrix(s, X, shared_ok = shared),
                   error = function(e) NULL)
    if (is.null(sc) || ncol(sc$S) != length(full)) return(NULL)
    S <- sc$S
    if (shared) S <- t(rowsum(t(S), mm$red$src))
    if (ncol(S) != p1) return(NULL)
    # A case that cannot be in the component (a structural zero) has no
    # derivative there; the differenced route zeroes it the same way.
    S[!is.finite(S)] <- 0
    out[, j, ] <- S
  }
  out
}

# The derivative of the stand-in's log class (pair) weights, p1 x J, by
# central differences of the weights alone: no data pass. Needed where a
# caller reads L without the weights (a class regression that supplies the
# class probabilities itself).
.lta_frozen_dlogw <- function(model_state, h) {
  mm <- model_state$mm
  lw <- function(v) {
    full <- if (is.null(mm$red)) v else v[mm$red$src]
    st <- .lta_par_unpack(full, mm$lta, mm$layout)
    log(pmax(.lta_frozen_weights(mm, st), 1e-300))
  }
  t(vapply(seq_along(mm$par), function(a) {
    u <- mm$par; u[a] <- u[a] + h[a]
    d <- mm$par; d[a] <- d[a] - h[a]
    (lw(u) - lw(d)) / (2 * h[a])
  }, numeric(length(model_state$weights))))
}

# The stand-in's posteriors at theta1 + `dv` for a move `dv` along one
# coordinate, to first order in the log-posteriors, from .lta_frozen_dA():
# d log r_ij = dA_ij - sum_l r_il dA_il. A central difference of anything
# that reads theta1 only through the posteriors then agrees with the
# differenced route to second order in the step. NULL (=> the caller
# differences the model) when `th1` is not the stand-in's own point or the
# score blocks do not describe it. `X` is the column of case indices.
.lta_frozen_resp_path <- function(model_state, X, th1) {
  mm <- model_state$mm
  if (!inherits(mm, "lta_frozen") || length(mm$par) != length(th1) ||
      max(abs(mm$par - th1)) > 1e-12 || !is.null(model_state$step1_sm))
    return(NULL)
  dA <- .lta_frozen_dA(model_state)
  if (is.null(dA)) return(NULL)
  rows <- X[, 1L]
  lr0 <- .step1_e(model_state, X)$log_resp
  r0  <- exp(lr0)
  n   <- nrow(X)
  function(dv) {
    a <- which(dv != 0)
    if (length(a) != 1L) stop("one coordinate at a time", call. = FALSE)
    d  <- matrix(dA[rows, , a], n) * dv[a]
    lr <- lr0 + d - rowSums(r0 * d)
    exp(lr - logsumexp(lr, MARGIN = 1))
  }
}

# Step 1's case scores on the stand-in's packing, analytic: the LTA's own
# score matrix (no component held), folded onto the reduced vector. NULL
# where the score blocks do not describe it.
.lta_frozen_case_scores <- function(model_state) {
  mm <- model_state$mm
  if (!inherits(mm, "lta_frozen")) return(NULL)
  shared <- !is.null(mm$red)
  full <- if (shared) mm$par[mm$red$src] else mm$par
  st <- tryCatch(.lta_par_unpack(full, mm$lta, mm$layout),
                 error = function(e) NULL)
  if (is.null(st)) return(NULL)
  if (shared) st$tau_independent <- TRUE
  sc <- tryCatch(.lta_score_matrix(st, mm$X, shared_ok = shared),
                 error = function(e) NULL)
  if (is.null(sc) || ncol(sc$S) != length(full)) return(NULL)
  S <- sc$S
  if (shared) S <- t(rowsum(t(S), mm$red$src))
  if (ncol(S) != length(mm$par) || !all(is.finite(S))) return(NULL)
  S
}

# Row labels of the outcome table: the chain classes, movers and stayers for a
# mover-stayer model, or (class, last status) pairs.
.lta_outcome_labels <- function(fit) {
  lta <- fit$lta; C <- lta$n_classes; K <- lta$n_statuses
  if (identical(fit$distal_on, "last")) return(paste("Last status", seq_len(K)))
  cl <- if (isTRUE(lta$mover_stayer)) c("Movers", "Stayers")[seq_len(C)]
        else if (inherits(lta, "higher_order")) paste("Profile", seq_len(C))
        else paste("Class", seq_len(C))
  if (identical(fit$distal_on, "both"))
    paste0(rep(cl, each = K), ", last status ", rep(seq_len(K), C))
  else cl
}

#' @export
print.lta_outcome <- function(x, ...) {
  lta <- x$lta
  C <- lta$n_classes %||% 1L
  # add_covariates(): predictors of the profile (or the type of change).
  if (inherits(x$sm, "covariate")) {
    ho <- inherits(lta, "higher_order")
    cat(sprintf("Predictors of %s\n  %d %s; %s\n",
                if (ho) "profile membership in a higher-order latent class model"
                else "the type of change in a latent transition model",
                C, if (ho) sprintf("profiles over %d dimensions", lta$n_times)
                   else "classes of change",
                if (x$n_steps == 2L) "two-step, profiles held at the fitted model"
                else sprintf("three-step, %s correction, %s assignment",
                             x$correction, x$assignment)))
    cat("Odds ratios against", x$unit_label %||% "Class", "1:\n")
    print(round(coef(x)[-1L, , drop = FALSE], 3))
    cat("summary() for confidence intervals and p-values.\n")
    return(invisible(x))
  }
  if (inherits(lta, "higher_order")) {
    cat(sprintf("Distal outcome by profile of a higher-order latent class model
  %d profiles over %d dimensions; %s
",
                C, lta$n_times,
                if (x$n_steps == 2L) "two-step, profiles held at the fitted model"
                else sprintf("three-step, %s correction, %s assignment",
                             x$correction, x$assignment)))
    tab <- tryCatch(.lta_outcome_table(x), error = function(e) NULL)
    if (!is.null(tab)) print(tab, row.names = FALSE, digits = 4)
    cat("summary() for the tests, outcome_contrasts() for profile differences.
")
    return(invisible(x))
  }
  cat(sprintf("Distal outcome by %s of a latent transition model\n",
              switch(x$distal_on %||% "chain",
                     both = "type of change and state at the last wave",
                     last = "state at the last wave",
                     "type of change")))
  cat(sprintf("  %d statuses, %d occasions, %s%s; %s\n",
              lta$n_statuses, lta$n_times,
              if (C < 2L) "one chain" else paste(C,
                if (isTRUE(lta$mover_stayer)) "classes (movers, stayers)"
                else "classes of change"),
              if (!is.null(lta$ri)) ", random intercept" else "",
              if (x$n_steps == 2L) "two-step, classes held at the fitted model"
              else sprintf("three-step, %s correction, %s assignment",
                           x$correction, x$assignment)))
  tab <- tryCatch(.lta_outcome_table(x), error = function(e) NULL)
  if (!is.null(tab)) {
    print(tab, row.names = FALSE, digits = 4)
    if (isTRUE(lta$mover_stayer) && !identical(x$distal_on, "both") &&
        nrow(tab) == 2L && tab$parameter[1] %in% c("mean", "P(Y = 1)"))
      cat(sprintf("Stayers vs movers: difference in %s %.3f; see outcome_contrasts().\n",
                  if (tab$parameter[1] == "mean") "mean" else "probability",
                  tab$estimate[2] - tab$estimate[1]))
  }
  # An ML step 3 on an LTA with covariates regressed the last status on them
  # beside the outcome (add_outcome(), R/add_structural.R).
  if (inherits(x$sm, "nested") && !is.null(lta_Z <- x$lta_Z))
    cat(sprintf("Last status regressed on %s in step 3, as in the transition model.\n",
                paste(colnames(lta_Z), collapse = ", ")))
  cat("summary() for the tests, outcome_contrasts() for class differences.\n")
  invisible(x)
}

# The outcome's estimate and SE per class (pair), from the same summary the
# cross-sectional add_outcome() prints.
.lta_outcome_table <- function(x) {
  labs <- .lta_outcome_labels(x)
  sm <- x$sm
  if (inherits(sm, "nested")) sm <- sm$models[["distal"]]
  p <- sm$parameters
  if (!is.null(p$means)) {
    se <- p$ses %||% matrix(NA_real_, nrow(p$means), 1L)
    return(data.frame(class = labs, parameter = "mean",
                      estimate = p$means[, 1], se = se[, 1]))
  }
  # A categorical outcome without covariates: logits against the first
  # category, one row per further category and one column per class.
  B <- p$beta_pooled
  if (!is.null(B) && NCOL(B) == length(labs)) {
    B <- cbind(0, t(as.matrix(B)))
    P <- exp(B - apply(B, 1, max))
    P <- P / rowSums(P)
    m <- seq_len(ncol(P))[-1L]
    return(data.frame(class = rep(labs, each = length(m)),
                      parameter = if (length(m) == 1L) "P(Y = 1)"
                                  else rep(sprintf("P(category %d)", m), length(labs)),
                      estimate = as.vector(t(P[, m, drop = FALSE]))))
  }
  NULL
}

# The LTA's own covariance for .step1_variance() (R/step3_variance.R), when
# it is the model-based one (the inverse observed information of the
# penalised objective) on the packing the stand-in fit moves, at the fitted
# point; NULL otherwise, and the caller differences the objective itself.
.lta_frozen_vcov <- function(model_state, par) {
  mm <- model_state$mm
  if (!inherits(mm, "lta_frozen")) return(NULL)
  se <- mm$se %||% mm$lta$se
  # Under a design or `se = "robust"` the fit's matrix is a sandwich; the
  # model-based one it was built around is kept beside it.
  model_based <- identical(se$method, "Observed information") &&
    !isTRUE(se$robust) && !isTRUE(se$design_based)
  V  <- if (model_based) se$vcov else se$vcov_model
  # The shared standard errors are the reduced vector's expanded onto the
  # ordinary packing (V[src, src]); read back the reduced block.
  if (!is.null(mm$red) && !is.null(V) && nrow(V) == length(mm$red$src))
    V <- V[match(seq_along(mm$red$r0), mm$red$src),
           match(seq_along(mm$red$r0), mm$red$src), drop = FALSE]
  if (is.null(V) || !identical(dim(V), rep(length(par), 2L)) ||
      isTRUE(se$twostep) ||
      length(mm$par) != length(par) || max(abs(mm$par - par)) > 1e-10 ||
      !all(is.finite(V)))
    return(NULL)
  V <- unname(V)
  (V + t(V)) / 2
}

# The curvature of the LTA's prior that its sandwich takes out of the meat
# (Hn, R/lta.R), on the packing the stand-in fit moves: the shared vector sums
# the rows and columns of the coordinates it ties together, as its case scores
# do (.lta_frozen_case_scores()). Zero with every prior off. NULL when the fit
# carries no such matrix (one fitted before it was kept, or a model whose
# variance is the outer product alone).
.lta_frozen_prior_hessian <- function(model_state, par) {
  mm <- model_state$mm
  if (!inherits(mm, "lta_frozen")) return(NULL)
  se <- mm$se %||% mm$lta$se
  H  <- se$prior_hessian
  if (is.null(H) || isTRUE(se$twostep)) return(NULL)
  if (!is.null(mm$red) && nrow(H) == length(mm$red$src)) {
    H <- rowsum(H, mm$red$src)
    H <- t(rowsum(t(H), mm$red$src))
  }
  if (!identical(dim(H), rep(length(par), 2L)) || !all(is.finite(H))) return(NULL)
  H <- unname(H)
  (H + t(H)) / 2
}

# Per class of a random-intercept LTA, the case log-likelihood with the factor
# integrated out and the posterior of the last occasion's status, mixed
# over the quadrature nodes by each case's node posterior: the two pieces of
# .lta_ri_e_step()'s `es` that .lta_frozen_pieces() reads, without the
# pairwise blocks and joint (status, node) tables it builds for the M-step.
.lta_ri_class_pieces <- function(state, X, w) {
  n  <- nrow(X)
  Tn <- state$n_times
  C  <- state$n_classes %||% 1L
  Q  <- length(state$ri$mass)
  logB  <- .lta_ri_logB(state, X)
  lmass <- .lta_ri_log_mass(state, n)
  lapply(seq_len(C), function(c) {
    sub <- .lta_class_state(state, c)
    ld  <- .lta_log_delta(sub)
    lt  <- .lta_log_tau(sub)
    fq  <- lapply(seq_len(Q), function(q)
      if (.lta_case_varying(sub)) .lta_last_pass(logB[[q]], sub, w)
      else .lta_forward_last(logB[[q]], ld, lt))
    lq  <- vapply(seq_len(Q), function(q) lmass[, q] + fq[[q]]$ll, numeric(n))
    ll  <- logsumexp(lq, MARGIN = 1)
    pq  <- exp(lq - ll)
    gamma <- vector("list", Tn)
    gamma[[Tn]] <- Reduce(`+`, lapply(seq_len(Q), function(q)
      fq[[q]]$gamma[[Tn]] * pq[, q]))
    list(ll = ll, gamma = gamma)
  })
}

# The forward pass alone: each case's log-likelihood and the posterior of the
# status at the last occasion, which is the normalised forward probability
# there (nothing comes after it for a backward pass to add). All
# .lta_frozen_pieces() reads, at half a forward-backward pass's cost.
# `log_tau` holds one table per interval, or one shared by all.
.lta_forward_last <- function(logB, log_delta, log_tau) {
  Tn <- length(logB)
  la <- sweep(logB[[1L]], 2L, log_delta, "+")
  if (Tn > 1L) for (t in 2:Tn) {
    m  <- .row_max(la)
    P  <- exp(log_tau[[min(t - 1L, length(log_tau))]])
    la <- log(exp(la - m) %*% P) + m + logB[[t]]
  }
  m  <- .row_max(la)
  ll <- m + log(rowSums(exp(la - m)))
  gamma <- vector("list", Tn)
  gamma[[Tn]] <- exp(la - ll)
  list(ll = ll, gamma = gamma)
}
