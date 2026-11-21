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
#
# (columns ordered (c - 1) K + k, as fit_lta(distal_on = "both")'s table).
# Under these the ordinary E-step returns the LTA's own class (pair)
# posteriors, so BCH, ML and the two-step run unchanged. The "measurement
# model" (class `lta_frozen`) keeps the LTA and its packed parameter vector,
# and recomputes L and the weights from any point of that vector: that is all
# the step-1 corrections of the step-3 and two-step variances need
# (.step1_pack(), .step1_unpack(), .step1_ll_case(), R/step3_variance.R), and
# the LTA's own prior prices step 1's curvature, as its own standard errors do.
# ==============================================================================

# Refuse what the adapter does not describe, then build the stand-in fit.
.lta_stepwise_proxy <- function(fit, distal_on = NULL) {
  C <- fit$n_classes %||% 1L
  if (C < 2L)
    stop("`add_outcome()` on a latent transition model relates the outcome to ",
         "the type of change, which needs a mixture: `n_classes >= 2` or ",
         "`mover_stayer = TRUE`. For the state at the last wave use ",
         "`fit_lta(distal = )`.", call. = FALSE)
  on <- distal_on %||% "chain"
  if (!is.character(on) || length(on) != 1L || !on %in% c("chain", "both", "last"))
    stop('`distal_on` must be "chain" or "both".', call. = FALSE)
  if (on == "last")
    stop('`distal_on = "last"` (the state at the last wave) is fitted by ',
         '`fit_lta(distal = )`; `add_outcome()` takes "chain" or "both".',
         call. = FALSE)
  if (!is.null(fit$mm$distal))
    stop("This model already carries a distal outcome, so its classes were ",
         "shaped by it. Fit it without `distal`, then call `add_outcome()`.",
         call. = FALSE)
  bad <- c("a random intercept" = !is.null(fit$ri),
           "covariates" = !is.null(fit$Z_delta) || !is.null(fit$Z_tau) ||
             !is.null(fit$dif),
           "groups" = !is.null(fit$group_info),
           "a survey design" = isTRUE(fit$has_survey_design),
           "a step-3 fit" = isTRUE(fit$n_steps %in% c(2, 3)))
  if (any(bad))
    stop(sprintf("`add_outcome()` on a latent transition model is not yet available with %s.",
                 paste(names(bad)[bad], collapse = ", ")), call. = FALSE)
  if (!.lta_par_packable(fit))
    stop("`add_outcome()` cannot use this latent transition model: its ",
         "parameters cannot be packed.", call. = FALSE)

  X      <- fit$data
  layout <- .lta_par_layout(fit)
  par    <- .lta_par_pack(fit, layout)
  mm <- structure(list(
    lta = fit, X = X, layout = layout, on = on,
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
    strata = NULL, cluster = NULL, has_survey_design = FALSE,
    missing_data = fit$missing_data,
    bayes_constants = fit$bayes_constants,
    n_starts = fit$metrics$n_starts, n_replicated = fit$metrics$n_replicated,
    n_requested = fit$metrics$n_requested,
    lta = fit, distal_on = on, n_steps = 3L)
  e <- e_step(st, st$data, NULL)
  st$log_resp    <- e$log_resp
  st$lower_bound <- e$log_prob_norm
  class(st) <- c("lta_outcome", "mixture_model")
  st
}

# L, the weights and the LTA's log-prior at an LTA state `st`.
.lta_frozen_pieces <- function(mm, st) {
  X  <- mm$X
  C  <- st$n_classes; K <- st$n_statuses; Tn <- st$n_times
  w  <- st$weights_vec %||% rep(1, nrow(X))
  logB <- .lta_emission_loglik(st$mm, X)
  fb <- lapply(seq_len(C), function(c) {
    sub <- .lta_class_state(st, c)
    .lta_forward_backward(logB, log(pmax(sub$delta, 1e-300)),
                          lapply(sub$tau, function(m) log(pmax(m, 1e-300))), w)
  })
  ll <- matrix(vapply(fb, `[[`, numeric(nrow(X)), "ll"), nrow(X))
  pi <- pmax(st$class_weights, 1e-300)
  if (mm$on == "chain") {
    L <- ll; wts <- pi
  } else {
    # P(S_T = k | c): the class's initial distribution carried through its
    # transition tables. A table shared by every interval is stored once.
    L <- matrix(0, nrow(X), C * K); wts <- numeric(C * K)
    for (c in seq_len(C)) {
      sub <- .lta_class_state(st, c)
      m <- matrix(sub$delta, 1L)
      if (Tn > 1L) for (t in seq_len(Tn - 1L))
        m <- m %*% sub$tau[[min(t, length(sub$tau))]]
      m <- pmax(as.vector(m), 1e-300)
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
  st <- .lta_par_unpack(par, mm$lta, mm$layout)
  pc <- .lta_frozen_pieces(mm, st)
  mm$L <- pc$L; mm$prior <- pc$prior; mm$par <- par
  model_state$mm      <- mm
  model_state$weights <- pc$weights
  model_state
}

# Row labels of the outcome table: the chain classes, movers and stayers for a
# mover-stayer model, or (class, last status) pairs.
.lta_outcome_labels <- function(fit) {
  lta <- fit$lta; C <- lta$n_classes; K <- lta$n_statuses
  cl <- if (isTRUE(lta$mover_stayer)) c("Movers", "Stayers")[seq_len(C)]
        else paste("Class", seq_len(C))
  if (identical(fit$distal_on, "both"))
    paste0(rep(cl, each = K), ", last status ", rep(seq_len(K), C))
  else cl
}

#' @export
print.lta_outcome <- function(x, ...) {
  lta <- x$lta
  cat(sprintf("Distal outcome by %s of a latent transition model\n",
              if (identical(x$distal_on, "both"))
                "type of change and state at the last wave"
              else "type of change"))
  cat(sprintf("  %d statuses, %d occasions, %d %s; %s\n",
              lta$n_statuses, lta$n_times, lta$n_classes,
              if (isTRUE(lta$mover_stayer)) "classes (movers, stayers)"
              else "classes of change",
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
  cat("summary() for the tests, outcome_contrasts() for class differences.\n")
  invisible(x)
}

# The outcome's estimate and SE per class (pair), from the same summary the
# cross-sectional add_outcome() prints.
.lta_outcome_table <- function(x) {
  labs <- .lta_outcome_labels(x)
  p <- x$sm$parameters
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
