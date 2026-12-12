# ==============================================================================
# S3 Covariate Model - FINAL (Firth Estimation + Unpenalized Inference)
# ==============================================================================

covariate_model <- function(n_components, tol = 1e-6, max_iter = 500, intercept = TRUE,
                            covariate_target = NULL) {
  state <- list(n_components = n_components, tol = tol, max_iter = max_iter,
                intercept = intercept, parameters = list())
  # `covariate_target`: a binomial (target vs the rest) class regression. The
  # predictors move the odds of this one class against all the others, and
  # leave the other classes' shares relative to each other alone (Collins &
  # Lanza, 2010, sec. 6.12). It is the multinomial logit with every
  # non-target class's slopes held at zero against a non-target reference;
  # see .covariate_layout().
  if (!is.null(covariate_target)) state$target <- as.integer(covariate_target)
  class(state) <- c("covariate", "emission")
  return(state)
}

# ==============================================================================
# The binomial (target vs the rest) layout
# ==============================================================================
#
# Which coefficients of a class regression are free. `ref` is the class the
# free coefficients are measured against: the last class, unless the last
# class is the target, and then the class before it, since a target model's
# zeros are zeros against a non-target class (against the target they would
# all be minus the target's slope, which is not a fixed value). `keep`
# indexes the free coefficients in the class-major K*D vector (covariate
# fastest) centred on `ref`: every class but `ref`, and of the non-target
# classes only the intercept. `fixed` is the complement within the non-ref
# rows. With no target this is ref = K and keep = 1..(K-1)D, the layout every
# fit without one has always used.
.covariate_layout <- function(sm, K = sm$n_components,
                              D = ncol(sm$parameters$beta)) {
  t <- sm$target
  if (is.null(t) || K < 3L)
    return(list(ref = K, keep = seq_len((K - 1L) * D), fixed = integer(0),
                target = NULL, slopes = integer(0)))
  ref    <- .covariate_target_ref(K, t)
  slopes <- if (isTRUE(sm$intercept)) seq_len(D)[-1L] else seq_len(D)
  fixed  <- unlist(lapply(setdiff(seq_len(K), c(t, ref)),
                          function(k) (k - 1L) * D + slopes))
  rows   <- unlist(lapply(setdiff(seq_len(K), ref),
                          function(k) (k - 1L) * D + seq_len(D)))
  list(ref = ref, keep = setdiff(rows, fixed), fixed = sort(fixed),
       target = t, slopes = slopes)
}

# fit_mixture()'s `target_class`: checked here, returned as the class index the
# structural model carries, or NULL when there is nothing to restrict (two
# classes, where "class k vs the rest" is the ordinary logit). This slice is
# the one-step class regression only.
.target_class_setup <- function(target_class, K, predictors, group,
                                predictors_items, constraints, steps_set,
                                n_steps, start_from, n_init_set) {
  if (!is.numeric(target_class) || length(target_class) != 1L ||
      is.na(target_class) || target_class != round(target_class) ||
      target_class < 1 || target_class > K)
    stop(sprintf("`target_class` must be one class number between 1 and %d.",
                 K), call. = FALSE)
  if (is.null(predictors))
    stop("`target_class` says which class `predictors` act on; name the ",
         "predictors too.", call. = FALSE)
  if (!is.null(group) || !is.null(predictors_items) || !is.null(constraints))
    stop("`target_class` is not available yet together with `group`, ",
         "`predictors_items` or `constraints`.", call. = FALSE)
  if (steps_set && !isTRUE(n_steps == 1))
    stop("`target_class` is available for the one-step fit (`n_steps = 1`) ",
         "only so far.", call. = FALSE)
  if (!is.null(start_from)) {
    if (!inherits(start_from, "mixture_model"))
      stop("`start_from` must be a model fitted by fit_mixture().", call. = FALSE)
    if (!identical(as.integer(start_from$n_components), as.integer(K)))
      stop(sprintf(paste0("`start_from` has %d classes and this fit asks for ",
                          "%d."), start_from$n_components, K), call. = FALSE)
    if (n_init_set)
      stop("`start_from` fits from that solution alone and runs no random ",
           "restarts, so `n_init` has nothing to size. Drop it.", call. = FALSE)
  }
  if (K == 2L) {
    message("With two classes, class ", target_class, " vs the rest is the ",
            "ordinary logit, so `target_class` changes nothing.")
    return(NULL)
  }
  as.integer(target_class)
}

# The reference class of a target model: the last class, or the one before
# it when the last is the target.
.covariate_target_ref <- function(K, target)
  if (identical(as.integer(target), as.integer(K))) K - 1L else as.integer(K)

# The step-3 code (R/step3_variance.R, R/step3_joint.R) differentiates the
# class regression on the (K-1)*D layout anchored on the last class. A target
# model's reference may be class K-1, so those callers swap it into last place
# (`perm`, its own inverse), work on `kp`, the free coefficients' positions in
# that swapped (K-1)*D vector, and map a K*D result back with `pidx` (block k
# of the swapped layout is block perm[k] of the original). Without a target:
# perm = 1..K, kp = everything, `active` FALSE.
.covariate_perm <- function(lay, K, D) {
  perm <- seq_len(K)
  if (lay$ref != K) perm[c(lay$ref, K)] <- c(K, lay$ref)
  kp <- seq_len((K - 1L) * D)
  if (length(lay$fixed)) {
    tp <- match(lay$target, perm)
    kp <- setdiff(kp, unlist(lapply(setdiff(seq_len(K - 1L), tp),
                                    function(k) (k - 1L) * D + lay$slopes)))
  }
  pidx <- as.vector(vapply(perm, function(k) ((k - 1L) * D + 1L):(k * D),
                           integer(D)))
  list(perm = perm, kp = kp, pidx = pidx,
       active = lay$ref != K || length(lay$fixed) > 0L)
}

# ==============================================================================
# Weighted multinomial logistic regression (shared fitter)
# ==============================================================================
#
# Fits P(class = k | z) by maximising  Σ_i w_i Σ_k resp_ik log p_k(z_i)  with the
# last class anchored at zero. Used for the covariate structural model and, in
# latent transition models, for the regressions on the initial latent status and
# on each row of the transition matrix.
#
# `Z` must already contain any intercept column. `resp` is n x K and is treated
# as rows summing to one; callers whose responsibilities carry their own mass
# (e.g. the pairwise posteriors ξ of a latent Markov model, whose rows sum to
# γ rather than to 1) should normalise the rows and fold that mass into
# `weights`. The two are algebraically equivalent, and folding the mass into the
# weights keeps this fitter free of special cases.
#
# Estimation uses data augmentation, in one of two forms.
#
# With `alpha = 0` the augmentation is one "ghost" observation per class placed
# at the column means with weight 0.01, which makes complete separation
# impossible during optimisation. The Hessian is then recomputed on the original
# data only so that standard errors are not artificially shrunk by the
# pseudo-data. The ghost still moves the estimate, so the mixture M-steps
# (m_step.covariate() and the LTA covariate M-steps) pass `augment = alpha > 0`
# and fit plain ML when the prior is off; `augment = TRUE` with `alpha = 0` is
# left for callers that want the guard.
#
# With `alpha > 0` the ghost is replaced by the Dirichlet prior on the class
# probabilities, written as fractional pseudo-data so this fitter needs no
# special case: one row per class per unique covariate pattern, each with weight
# alpha / (K * U0). That adds alpha / K cases to each class, spread evenly over
# the covariate patterns, which makes the class sizes slightly more equal and the
# covariate effects slightly smaller. Unlike the ghost, these rows *do* enter the
# Hessian: they are part of the objective being maximised, so they belong in its
# curvature, and the standard errors shrink accordingly.
#
# Returns the K x D coefficient matrix (last row zero), the ((K-1)D)^2 Hessian on
# the free parameters, and the fitted n x K probabilities.
#
# `start` warm-starts the optimiser from a previous coefficient matrix. Inside an
# EM loop successive M-steps move the coefficients very little, so starting from
# the last iteration's values cuts the work sharply without changing the optimum.
#
# `newton = TRUE` maximises by Newton-Raphson with the exact Hessian from
# `start` and falls back to the BFGS fit from zero when that fails (see
# .mnl_newton()); the mixture M-step asks for it. `newton = "warm"` is the
# same Newton fit with the fallback BFGS started from `start`, which is the
# fit the latent transition M-steps ran before they used Newton, so a
# regression Newton cannot solve (a separated transition) still gets exactly
# the update it always got. `newton = "one"` takes a single halved Newton
# step from `start` and stops there: the M-step of a generalised EM, which
# needs the objective raised, not maximised. Without a usable `start`, or
# when that step fails, it is the "warm" fit.
#
# Estimation runs on the table of unique covariate patterns whenever fewer than
# half the rows are distinct, which is the ordinary case for a grouping
# variable or a set of dummies. This is exact rather than an approximation: the
# objective and its gradient depend on the rows only through the per-pattern
# sums of `w_i * resp_ik` and `w_i`, and the Hessian only through the latter,
# so a pattern's rows can be replaced by their weighted mean responsibility
# carrying the pattern's total weight. A regression on continuous covariates
# has no duplicate rows to exploit and runs the full-data path unchanged.
.fit_mnl <- function(Z, resp, weights = NULL, augment = TRUE, start = NULL,
                     alpha = 0, newton = FALSE, fixed = NULL) {
  K <- ncol(resp)
  D <- ncol(Z)
  w_vec <- if (!is.null(weights)) weights else rep(1, nrow(Z))

  probs_for <- function(B, M) softmax_rows(M %*% t(B))

  if (K < 2L || D < 1L) {
    return(list(beta = matrix(0, K, D), hessian = matrix(0, 0, 0),
                prob = matrix(1 / max(K, 1L), nrow(Z), K)))
  }

  # Does the prior enter the curvature? Only when it is the thing doing the
  # augmenting; the ghost never does.
  prior_rows <- isTRUE(augment) && alpha > 0

  # The objective, its gradient and its Hessian depend on the rows only through
  # per-pattern sums, so a regression whose covariates take few distinct values
  # -- a grouping variable, a handful of dummies -- can be fitted on the pattern
  # table instead of the full n rows with no approximation. `resp_d` is the
  # weighted mean responsibility within a pattern and `w_d` the pattern's total
  # weight, which is the pairing that leaves nll, gradient and Hessian all
  # unchanged. The key is built from per-column `match()` codes rather than from
  # the values themselves so that two doubles can never be merged by a shared
  # printed representation. Skipped when fewer than half the rows are duplicates
  # (a continuous covariate), which leaves that path running exactly the code it
  # ran before.
  pz    <- .mnl_patterns(Z)
  u     <- pz$u
  agg   <- sum(u) <= nrow(Z) / 2
  if (agg) {
    idx <- pz$idx
    w_d <- as.vector(rowsum(w_vec, idx))
    if (any(w_d <= 0)) {
      agg <- FALSE
    } else {
      Z_d    <- Z[u, , drop = FALSE]
      resp_d <- rowsum(resp * w_vec, idx) / w_d
    }
  }
  if (!agg) { Z_d <- Z; resp_d <- resp; w_d <- w_vec }

  # A row of weight zero (a case listwise deleted for a missing predictor) is
  # not part of the data, so its placeholder covariate values place no prior
  # row and do not move the ghost.
  Z_pos <- if (all(w_vec > 0)) Z else Z[w_vec > 0, , drop = FALSE]

  if (prior_rows && !agg) {
    # On the full-data path each pattern's prior rows sit on a data row with
    # the same covariates, so they are folded into it: a row of weight w and
    # responsibilities r plus a weight a in every class is one row of weight
    # w + K a and responsibilities (w r + a) / (w + K a). The objective, its
    # gradient and its Hessian are the same sums, over n rows instead of
    # n + K U0 (four times n for a continuous covariate and three classes).
    pos   <- w_vec > 0
    key   <- pz$idx; key[!pos] <- NA
    first <- pos & !duplicated(key)
    U0       <- sum(first)
    w_prior  <- alpha / (K * U0)
    Z_aug    <- Z_d
    w_aug    <- w_d + first * (K * w_prior)
    resp_aug <- resp_d
    resp_aug[first, ] <- (resp_d[first, , drop = FALSE] * w_d[first] + w_prior) /
      w_aug[first]
  } else if (prior_rows) {
    Zu      <- if (agg) Z_d else unique(Z_pos)
    U0      <- nrow(Zu)
    w_prior <- alpha / (K * U0)
    Z_pri    <- Zu[rep(seq_len(U0), times = K), , drop = FALSE]
    resp_pri <- diag(K)[rep(seq_len(K), each = U0), , drop = FALSE]
    Z_aug    <- rbind(Z_d, Z_pri)
    resp_aug <- rbind(resp_d, resp_pri)
    w_aug    <- c(w_d, rep(w_prior, K * U0))
  } else if (isTRUE(augment)) {
    Z_aug    <- rbind(Z_d, matrix(colMeans(Z_pos), nrow = K, ncol = D, byrow = TRUE))
    resp_aug <- rbind(resp_d, diag(K))
    w_aug    <- c(w_d, rep(0.01, K))
  } else {
    Z_aug <- Z_d; resp_aug <- resp_d; w_aug <- w_d
  }

  # The fitted probabilities at the last point asked for. Newton asks for the
  # objective, gradient and Hessian at one point, and BFGS for the objective
  # and gradient, so each point's probabilities are computed once instead of
  # two to four times: the same numbers, and on a transition regression over
  # every case most of the M-step.
  #
  # Under a generalised EM (`newton = "one"`) the next M-step starts where
  # this one stopped, over the same design, so the point a step ends at is
  # kept across calls (.one_hot_memo(), R/categorical.R) and the next
  # M-step's first evaluation reads it instead of recomputing it.
  last_par  <- NULL
  last_prob <- NULL
  memo_prob <- identical(newton, "one")
  prob_at <- function(pars) {
    if (!identical(pars, last_par)) {
      build <- function()
        probs_for(rbind(matrix(pars, K - 1, D, byrow = TRUE), 0), Z_aug)
      last_prob <<- if (memo_prob)
        .one_hot_memo(paste0("mnl_prob_", ncol(Z_aug)), Z_aug, pars, NULL,
                      build) else build()
      last_par  <<- pars
    }
    last_prob
  }

  nll_func <- function(pars) {
    prob <- prob_at(pars)
    -sum(w_aug * rowSums(resp_aug * log(prob + 1e-15)))
  }

  # Analytical gradient of nll_func wrt pars.
  # For multinomial logistic regression:
  #   ∂nll/∂B[k,d] = Σ_i w_i (prob[i,k] - resp[i,k]) * Z[i,d]  for k < K
  # Vectorised: grad[k, :] = t(Z_aug) %*% (w_aug * (prob[,k] - resp_aug[,k]))
  nll_grad <- function(pars) {
    prob  <- prob_at(pars)
    # sweep(MARGIN = 1) written as the product it is (a weight per row).
    resid <- (prob[, seq_len(K - 1), drop = FALSE] -
                resp_aug[, seq_len(K - 1), drop = FALSE]) * w_aug
    as.vector(t(Z_aug) %*% resid)   # D × (K-1), flattened row-major
  }

  par0 <- if (!is.null(start) && identical(dim(start), c(K, D)))
    as.vector(t(start[seq_len(K - 1), , drop = FALSE])) else rep(0, (K - 1) * D)

  # The Hessian of nll_func, in the same parameter order (class-major,
  # covariate fastest): block (k, j) is Z' diag(w p_k (1{k = j} - p_j)) Z.
  # The last Hessian is kept: Newton stops at the point where it was just
  # taken, which is where the reported curvature below is wanted.
  last_hpar <- NULL
  last_hess <- NULL
  nll_hess <- function(pars) {
    if (!is.null(last_hpar) && identical(pars, last_hpar)) return(last_hess)
    prob <- prob_at(pars)
    H    <- matrix(0, (K - 1) * D, (K - 1) * D)
    for (k in seq_len(K - 1)) for (j in k:(K - 1)) {
      W  <- w_aug * prob[, k] * ((if (k == j) 1 else 0) - prob[, j])
      Hb <- crossprod(Z_aug, Z_aug * W)
      ik <- (k - 1) * D + seq_len(D); ij <- (j - 1) * D + seq_len(D)
      H[ik, ij] <- Hb
      if (j != k) H[ij, ik] <- t(Hb)
    }
    last_hpar <<- pars
    last_hess <<- H
    H
  }

  # A saturated design -- as many distinct covariate rows as coefficients per
  # class, which is what a grouping variable alone gives -- has its maximum in
  # closed form, so the mixture M-step (`newton = TRUE`, which asks for the
  # maximum itself) takes it directly instead of iterating to it. Not under
  # the ghost, whose rows sit at the column means rather than on a pattern.
  # `fixed` holds some coefficients at given values (NA = free), in the K x D
  # layout of `beta`; only rows 1..K-1 are read, row K being the anchor. The
  # optimiser then works on the free entries alone: the full vector is filled
  # from `fixed`, and the objective, the free part of the gradient and the
  # free block of the Hessian are what it sees. With nothing fixed this is
  # the fit it always was.
  fvec <- if (!is.null(fixed) && identical(dim(fixed), c(K, D)))
    as.vector(t(fixed[seq_len(K - 1), , drop = FALSE]))
  if (!is.null(fvec) && all(is.na(fvec))) fvec <- NULL
  free <- if (is.null(fvec)) seq_len((K - 1) * D) else which(is.na(fvec))
  if (is.null(fvec)) {
    fill <- identity
    fn <- nll_func; gr <- nll_grad; hs <- nll_hess
  } else {
    base <- fvec; base[free] <- 0
    fill <- function(x) { p <- base; p[free] <- x; p }
    fn <- function(x) nll_func(fill(x))
    gr <- function(x) nll_grad(fill(x))[free]
    hs <- function(x) nll_hess(fill(x))[free, free, drop = FALSE]
  }
  p0 <- par0[free]

  sat <- if (is.null(fvec) && isTRUE(newton) && agg && nrow(Z_d) == D &&
             (prior_rows || !isTRUE(augment)))
    .mnl_saturated(Z_d, resp_d, w_d, if (prior_rows) w_prior else 0)

  one  <- identical(newton, "one") && !is.null(start) &&
    identical(dim(start), c(K, D))
  fit <- if (!is.null(sat)) list(par = sat) else
    if (one) .mnl_newton(p0, fn, gr, hs, one_step = TRUE)
  one <- one && !is.null(fit)
  if (is.null(fit) && !isFALSE(newton))
    fit <- .mnl_newton(p0, fn, gr, hs)
  if (is.null(fit))
    fit <- optim(par = if (isTRUE(newton)) rep(0, length(free)) else p0,
                 fn = fn, gr = gr, method = "BFGS")
  if (is.null(sat)) fit$par <- fill(fit$par)
  beta <- rbind(matrix(fit$par, K - 1, D, byrow = TRUE), 0)

  # A row's probabilities depend on its own covariates only, so on the
  # pattern table they are computed once per pattern and copied out: the
  # same numbers, for a few rows' work instead of n.
  # Without augmentation the rows fitted are these rows themselves, whose
  # probabilities at the estimate prob_at() already holds; so are they when
  # the prior's rows were folded into the data rows (the full-data path
  # above), and the curvature below asks for those probabilities anyway.
  same_rows <- !isTRUE(augment)
  prob <- if (agg) probs_for(beta, Z_d)[idx, , drop = FALSE] else
    if (same_rows || prior_rows) prob_at(fit$par) else probs_for(beta, Z)

  # Rows the Hessian is taken over: data alone under the ghost, data plus the
  # prior rows when the prior is what augmented the fit.
  #
  # The step-3 variance (R/step3_variance.R) carries the same prior curvature,
  # through .covariate_prior_derivs(), so both routes describe one penalised
  # objective. That variance normally wins, because R/corrections.R attaches
  # it; it is only on the fallback paths -- BCH, n_steps = 1,
  # covariate-plus-distal -- that confint()/the analytical Wald read the
  # complete-data matrix built here.
  Z_h    <- if (prior_rows) Z_aug else Z_d
  w_h    <- if (prior_rows) w_aug else w_d
  prob_h <- if (prior_rows || same_rows) prob_at(fit$par) else probs_for(beta, Z_h)

  # Where Newton's last step was taken over these same rows its Hessian is
  # this one, negated, to rounding: on a transition regression over every
  # case that was a tenth of the M-step. After a single step it is the
  # curvature one step back, which inside EM is a step of the size of EM's
  # own last change; only print()'s fallback reads it there.
  if ((prior_rows || same_rows) && !is.null(last_hpar) &&
      (one || identical(fit$par, last_hpar))) {
    H <- -last_hess
  } else {
    H <- matrix(0, (K - 1) * D, (K - 1) * D)
    for (k in seq_len(K - 1)) {
      for (j in seq_len(K - 1)) {
        W    <- prob_h[, k] * ((if (k == j) 1 else 0) - prob_h[, j]) * w_h
        H_kj <- -t(Z_h) %*% (Z_h * W)
        H[((k - 1) * D + 1):(k * D), ((j - 1) * D + 1):(j * D)] <- H_kj
      }
    }
  }
  # A fixed coefficient has no curvature to report: its rows and columns are
  # zero, and the caller marks them (m_step.covariate()).
  if (!is.null(fvec)) {
    fx <- setdiff(seq_len((K - 1) * D), free)
    H[fx, ] <- 0; H[, fx] <- 0
  }

  list(beta = beta, hessian = H, prob = prob)
}

# The maximum of the multinomial logit on a saturated design, in closed form.
# With one free coefficient per class per distinct covariate row, each row's
# probabilities are free on the simplex, so the maximum sets them to the row's
# weighted mean responsibility -- plus `a`, the prior's pseudo-case per class
# and row (alpha / (K U0), see .fit_mnl()) -- and the coefficients are the
# log-odds against the last class solved through the square design `Z_d`.
# Returned in .fit_mnl()'s parameter order (class-major, covariate fastest).
# NULL where that maximum is not finite -- a class with no weight on some row,
# whose coefficients go to infinity -- or `Z_d` is singular, and the caller
# then iterates as it always did.
.mnl_saturated <- function(Z_d, resp_d, w_d, a) {
  K <- ncol(resp_d)
  p <- (resp_d * w_d + a) / (w_d + K * a)
  if (!all(is.finite(p)) || any(p <= 0)) return(NULL)
  B <- tryCatch(solve(Z_d, log(p[, -K, drop = FALSE]) - log(p[, K])),
                error = function(e) NULL)
  if (is.null(B) || !all(is.finite(B))) return(NULL)
  as.vector(B)
}

# Which rows of a covariate design are copies of which: `u` marks each
# distinct row's first appearance and `idx` maps every row to it. The key is
# built from per-column match() codes so that two doubles are never merged by
# a shared printed form. A function of Z alone, and an EM fit hands the same
# design to every E- and M-step, so the last one is kept (.one_hot_memo(),
# R/categorical.R) instead of being rebuilt from paste() each time. One slot
# per design width: a latent transition model with covariates alternates its
# initial-status design (n rows) and its stacked transition design (one row
# per case and origin, wider by the origin dummies) every iteration, and one
# slot rebuilt both each time, 15% of an iteration on 30,000 cases.
.mnl_patterns <- function(Z)
  .one_hot_memo(paste0("mnl_patterns_", ncol(Z)), Z, NULL, NULL, function() {
    codes <- lapply(seq_len(ncol(Z)), function(j) match(Z[, j], unique(Z[, j])))
    key   <- do.call(paste, c(codes, sep = "\r"))
    u     <- !duplicated(key)
    list(u = u, idx = match(key, key[u]))
  })

# Newton-Raphson on the multinomial logit's negative log-likelihood, which is
# convex: from `par0`, a full step along -H^-1 g, halved until the objective
# does not rise, until the Newton decrement g' H^-1 g is below 1e-12 of the
# objective's scale. NULL when that has not happened within 50 steps, when the
# Hessian cannot be solved, or when no halving helps -- the separated case,
# whose maximum is at infinity -- and the caller then runs BFGS from zero, the
# fit it always ran.
#
# Inside EM the mixture M-step fitted the regression by BFGS from zero at every
# iteration: dozens of objective and gradient evaluations per M-step on a table
# of a few rows, 70% of a one-step covariate fit's time on 61,000 cases. From
# the previous iteration's coefficients Newton needs two or three steps, and it
# stops at the maximum itself rather than where BFGS's relative tolerance
# (1e-8 of the objective) lets it stop.
#
# `one_step = TRUE` returns the point after the first accepted step instead:
# an improvement on `par0` rather than the maximum, which is all a
# generalised EM asks of its M-step (see .fit_mnl()'s `newton = "one"`).
.mnl_newton <- function(par0, fn, gr, hess, max_iter = 50L, one_step = FALSE) {
  par <- par0
  f   <- fn(par)
  if (!is.finite(f)) return(NULL)
  for (it in seq_len(max_iter)) {
    g    <- gr(par)
    # Solved on a unit diagonal: the same step, but a covariate in large
    # units cannot make the Hessian look singular to solve() and send the
    # fit to the unit-dependent BFGS fallback.
    Hs   <- hess(par)
    d    <- sqrt(abs(diag(Hs))); d[!is.finite(d) | d == 0] <- 1
    step <- tryCatch(solve(Hs / outer(d, d), g / d) / d, error = function(e) NULL)
    if (is.null(step) || !all(is.finite(step))) return(NULL)
    dec <- sum(g * step)
    if (!is.finite(dec) || dec < 0) return(NULL)
    if (dec < 1e-12 * (1 + abs(f))) return(list(par = par, value = f))
    t <- 1
    repeat {
      np <- par - t * step
      fn_new <- fn(np)
      if (is.finite(fn_new) && fn_new <= f) break
      t <- t / 2
      if (t < 1e-10) return(NULL)
    }
    par <- np; f <- fn_new
    if (one_step) return(list(par = par, value = f))
  }
  NULL
}

# The class regression's design: the covariates, completed where missing, with
# the intercept column. Both the E- and the M-step build it from the same data
# every iteration, so with complete covariates -- where completion is a no-op
# -- the last one is kept (.one_hot_memo(), R/categorical.R). Incomplete
# covariates are completed on every call, as before, which keeps the
# completion's own warnings where they were.
.covariate_design <- function(model_state, X) {
  X <- as.matrix(X)
  if (anyNA(X)) {
    X <- complete_covariates(X)
    return(if (model_state$intercept) cbind(1, X) else X)
  }
  if (!model_state$intercept) return(X)
  .one_hot_memo("covariate_design", X, NULL, NULL, function() cbind(1, X))
}

# Switches the generalised-EM M-step (`gem`, read by m_step.covariate()) on or
# off on a structural model's class regression, alone or as a nested block.
.set_class_reg_gem <- function(sm, on) {
  if (is.null(sm)) return(sm)
  set <- function(b) { b$gem <- if (isTRUE(on)) TRUE; b }
  if (inherits(sm, "nested")) {
    for (nm in names(sm$models))
      if (inherits(sm$models[[nm]], "covariate")) sm$models[[nm]] <- set(sm$models[[nm]])
  } else if (inherits(sm, "covariate")) sm <- set(sm)
  sm
}

#' @exportS3Method
m_step.covariate <- function(model_state, X, resp, weights = NULL, ...) {
  # Missing covariates are completed under the class-invariant Gaussian marginal
  # (endogenous-constrained-x; Sterba, 2014) so every case is retained rather
  # than dropped or filled with an unconditional column mean. With complete
  # covariates this is a no-op.
  X_mat <- .covariate_design(model_state, X)
  K <- model_state$n_components
  D <- ncol(X_mat)
  w_vec <- if(!is.null(weights)) weights else rep(1, nrow(X_mat))

  # `bayes_constants$latent` is the Dirichlet prior on the class probabilities.
  # It applies wherever those probabilities are estimated, and a covariate model
  # is where they are estimated as a regression rather than as K-1 free weights;
  # reading it here is what stops the prior from silently lapsing the moment
  # covariates enter. With the prior zeroed there is no augmentation at all:
  # the ghost rows would otherwise enter the likelihood being maximised, so a
  # `latent = 0` fit would sit a hair off the plain-ML maximum (the LTA
  # covariate M-steps do the same, R/lta_core.R).
  alpha      <- .bayes_alpha(model_state, "latent")
  # A target model's reference is not always the last class (it is the one
  # before when the last is the target), and .fit_mnl() anchors the last: the
  # classes are swapped into place for the fit and back afterwards.
  lay   <- .covariate_layout(model_state, K, D)
  perm  <- seq_len(K)
  if (lay$ref != K) { perm[c(lay$ref, K)] <- c(K, lay$ref) }
  fixed <- NULL
  if (length(lay$fixed)) {
    fixed <- matrix(NA_real_, K, D)
    for (k in setdiff(seq_len(K), c(lay$target, lay$ref)))
      fixed[match(k, perm), lay$slopes] <- 0
  }
  start <- model_state$parameters$beta
  if (!identical(perm, seq_len(K)) && !is.null(start) &&
      identical(dim(start), c(K, D))) {
    start <- start[perm, , drop = FALSE]
    start <- sweep(start, 2, start[K, ], "-")
  }
  # `gem`: a generalised-EM M-step, one halved Newton step from the last
  # estimate (set by fit_mixture_internal() on a multiple-group one-step
  # search; the finish takes the end point to the exact maximum).
  mnl        <- .fit_mnl(X_mat, resp[, perm, drop = FALSE], weights = w_vec,
                         augment = alpha > 0, alpha = alpha,
                         newton = if (isTRUE(model_state$gem)) "one" else TRUE,
                         start = start, fixed = fixed)
  beta_final <- mnl$beta[perm, , drop = FALSE]
  prob       <- mnl$prob[, perm, drop = FALSE]
  H          <- mnl$hessian

  # Pad with zeros for the anchor class (identifiability constraint)
  H_full <- matrix(0, K*D, K*D)
  if ((K-1)*D > 0)
    H_full[1:((K-1)*D), 1:((K-1)*D)] <- H
  diag(H_full)[((K-1)*D+1):(K*D)] <- -1e8
  if (!identical(perm, seq_len(K))) {
    pidx   <- as.vector(sapply(perm, function(k) ((k - 1) * D + 1):(k * D)))
    H_full <- H_full[pidx, pidx, drop = FALSE]
  }
  # Fixed coefficients carry the anchor's marker: no curvature, -1e8 on the
  # diagonal, so .covariate_sigma_full() gives them exactly zero variance.
  if (length(lay$fixed)) {
    H_full[lay$fixed, ] <- 0; H_full[, lay$fixed] <- 0
    diag(H_full)[lay$fixed] <- -1e8
  }

  model_state$parameters$beta <- beta_final
  model_state$parameters$hessian <- H_full

  # ============================================================================
  # 3. SURVEY-ROBUST COVARIANCE (optional)
  # ============================================================================
  # When a complex survey design is attached to the sub-model, the naive
  # information-based variance is replaced by the linearization sandwich
  #   V = (-H)^{-1} B (-H)^{-1}
  # where B aggregates the multinomial-logistic scores to the PSU level within
  # strata. Computed only when the design vectors are present and row-aligned
  # with the data used in this M-step; otherwise downstream code falls back to
  # the Hessian-based variance.
  has_design   <- isTRUE(model_state$has_survey_design) &&
    !is.null(model_state$strata) && !is.null(model_state$cluster) &&
    length(model_state$strata)  == nrow(X_mat) &&
    length(model_state$cluster) == nrow(X_mat)

  if (has_design && (K-1)*D > 0) {
    # Individual score vectors for the free classes k = 1..K-1. The score for
    # the multinomial logit is X_i * (resp_ik - prob_ik), weighted by w_i, the
    # same weighting used to form the Hessian above.
    # Under a target model only the free coefficients (.covariate_layout())
    # are scored, against its reference class.
    score_list <- vector("list", K)
    for (k in seq_len(K)) {
      resid_k         <- (resp[, k] - prob[, k]) * w_vec
      score_list[[k]] <- sweep(X_mat, 1, resid_k, "*")
    }
    keep      <- lay$keep
    score_mat <- do.call(cbind, score_list)[, keep, drop = FALSE]

    meat     <- compute_survey_B(score_mat, model_state$strata, model_state$cluster)
    B_inv    <- .pinv_scaled(-H_full[keep, keep, drop = FALSE])
    V_robust <- B_inv %*% meat %*% B_inv

    # Pad with zeros for the anchor class to match the K*D layout of H_full.
    V_full <- matrix(0, K*D, K*D)
    V_full[keep, keep] <- V_robust
    model_state$parameters$V_robust <- V_full
    model_state$parameters$V_method <- "Survey-robust (linearization)"
  }

  return(model_state)
}

# ==============================================================================
# The coefficient covariance from the padded Hessian
# ==============================================================================
#
# m_step.covariate() stores the K*D Hessian with the anchor class's block
# padded by a -1e8 diagonal, its marker for "fixed, zero variance". That
# padding must never reach pinv(): pinv()'s cutoff is relative to the largest
# singular value, and the -1e8 inflates that value by orders of magnitude, so
# genuinely nonzero but much smaller real curvature directions fall below the
# relative threshold and get silently zeroed, understating every variance.
# Measured on a real fit: standard errors ~2.3x too small this way, confirmed
# against an independent finite-difference Hessian on the same Q-function.
#
# So the free (K-1)*D block is extracted first and inverted on its own -- it
# has no padding anywhere in it -- and placed inside an otherwise-exact-zero
# K*D matrix. Exact zeros, not approximate: the anchor class's coefficients
# are fixed constants with no variance and no covariance with anything. Every
# reader of the covariate Hessian (confint(), vcov(), analytical_wald_test(),
# summary()'s printed table, and the re-anchoring below) goes through here.
.covariate_sigma_full <- function(beta, H, anchor = NULL) {
  K <- nrow(beta); D <- ncol(beta)
  if (is.null(anchor)) {
    anchor <- which(apply(beta, 1, function(r) all(r == 0)))
    if (length(anchor) != 1L) anchor <- K
  }
  ref_idx  <- ((anchor - 1L) * D + 1L):(anchor * D)
  # A binomial (target vs the rest) model's fixed slopes carry the anchor's
  # -1e8 marker too (m_step.covariate()), and are dropped with it.
  free_idx <- setdiff(seq_len(K * D), c(ref_idx, which(diag(H) == -1e8)))
  Sigma <- matrix(0, K * D, K * D)
  Sigma[free_idx, free_idx] <- .pinv_scaled(-H[free_idx, free_idx, drop = FALSE])
  Sigma
}

# ==============================================================================
# Re-anchoring on a chosen reference class
# ==============================================================================
#
# `beta`'s zero row is always the LAST class during estimation (init_params.
# covariate() starts every row at 0 and .fit_mnl() only ever moves rows
# 1:(K-1)), but sort_model_classes() then permutes every class-indexed array,
# including this one, by descending class weight -- so the anchor can land on
# any row after sorting, not just the last one. This is invisible to the log-
# likelihood, the fit, and every class assignment (softmax is invariant to
# adding the same vector to every row), but it makes the STORED beta/hessian/
# V_robust arbitrary from one fit to the next, which is confusing to read and
# fragile to test against (tests/testthat/test-covariate-se.R's `.cse_pieces()`
# carried a re-anchor workaround for beta alone; this generalises it to beta +
# hessian + V_robust together).
#
# Re-anchors `sm`'s covariate parameters on `new_ref`, returning `sm`
# unchanged if it already is. `beta`, `hessian` and `V_robust` are moved
# TOGETHER or not at all -- moving beta without the covariance blocks would
# leave them describing different reference classes, silently wrong for
# anything read from them afterwards (vcov(), confint(), Wald tests).
#
# The transform is a linear reparameterisation, not a re-fit: for every class
# k, new_beta[k, ] = beta[k, ] - beta[new_ref, ], the same shift applied to
# every row, which leaves every fitted probability exactly as it was (adding
# a constant vector to every class's logits cancels in the softmax). The
# covariance blocks transform by the corresponding Jacobian L (an identity
# matrix, D-block by D-block, with the new_ref column-block of I_D subtracted
# from every row-block): Sigma_new = L %*% Sigma %*% t(L), computed from the
# K*D-square Sigma that .covariate_sigma_full() builds (the same object
# confint() uses for its own ref_class-based contrasts), in which the OLD
# anchor's block is exactly zero. `hessian` is then rebuilt from the free (K-1)*D
# block of the transformed Sigma so downstream code (confint(), vcov(),
# analytical_wald_test()) keeps reading a hessian in the same padded-K*D
# convention m_step.covariate() always produces, just centred on `new_ref`.
.recenter_covariate_beta <- function(sm, new_ref) {
  beta <- sm$parameters[["beta"]]
  if (is.null(beta)) return(sm)

  K <- nrow(beta); D <- ncol(beta)
  if (new_ref < 1L || new_ref > K) return(sm)
  # A target model is re-anchored on a non-target class only: against the
  # target, the non-target slopes would all be minus the target's slope,
  # which is no longer a fixed value. Re-anchoring between non-target classes
  # leaves their zero slopes zero.
  lay_t <- !is.null(sm$target) && K >= 3L
  if (lay_t && new_ref == sm$target) new_ref <- .covariate_target_ref(K, sm$target)

  anchor <- which(apply(beta, 1, function(r) all(r == 0)))
  if (length(anchor) != 1L || anchor == new_ref) return(sm)

  sm$parameters$beta <- sweep(beta, 2, beta[new_ref, ], "-")

  H <- sm$parameters[["hessian"]]
  if (is.null(H)) return(sm)

  ref_idx  <- ((new_ref - 1L) * D + 1L):(new_ref * D)
  free_idx <- setdiff(seq_len(K * D), ref_idx)

  L <- diag(K * D)
  for (k in seq_len(K)) {
    blk <- ((k - 1L) * D + 1L):(k * D)
    L[blk, ref_idx] <- L[blk, ref_idx] - diag(D)
  }

  recenter_full <- function(M_full) {
    M_new <- L %*% M_full %*% t(L)
    (M_new + t(M_new)) / 2   # symmetric up to floating-point noise only
  }

  # The covariance centred on the OLD anchor, free block inverted on its own
  # (see .covariate_sigma_full() for why the padded matrix never meets pinv()).
  Sigma_new_full <- recenter_full(.covariate_sigma_full(beta, H, anchor))

  fx <- if (lay_t) {
    sl <- if (isTRUE(sm$intercept)) seq_len(D)[-1L] else seq_len(D)
    unlist(lapply(setdiff(seq_len(K), c(sm$target, new_ref)),
                  function(k) (k - 1L) * D + sl))
  } else integer(0)
  free_idx <- setdiff(free_idx, fx)
  H_new <- matrix(0, K * D, K * D)
  H_new[free_idx, free_idx] <-
    -.pinv_scaled(Sigma_new_full[free_idx, free_idx, drop = FALSE])
  diag(H_new)[c(ref_idx, fx)] <- -1e8
  sm$parameters$hessian <- H_new

  V_robust <- sm$parameters[["V_robust"]]
  if (!is.null(V_robust)) {
    V_new <- recenter_full(V_robust)
    V_new[ref_idx, ] <- 0
    V_new[, ref_idx] <- 0
    sm$parameters$V_robust <- V_new
  }

  sm
}

#' @exportS3Method
init_params.covariate <- function(model_state, X, resp, ...) {
  D <- ncol(X) + as.integer(model_state$intercept)
  model_state$parameters$beta <- matrix(0, model_state$n_components, D)
  return(model_state)
}

#' @exportS3Method
log_likelihood.covariate <- function(model_state, X, ...) {
  # 1. Prepare Matrix (completing any missing covariates under the shared,
  #    class-invariant Gaussian marginal; a no-op when covariates are complete).
  X_mat <- .covariate_design(model_state, X)

  # A case's class log-probabilities depend on its own covariate row only, so
  # where the covariates take few distinct values (a grouping variable, a
  # few dummies) they are computed once per distinct row and copied out --
  # the same numbers, row by row. This runs in every E-step, on every row of
  # the pattern table.
  pz <- if (ncol(X_mat) > 0L && nrow(X_mat) > 0L) .mnl_patterns(X_mat)
  if (!is.null(pz) && sum(pz$u) <= nrow(X_mat) / 2) {
    lu <- X_mat[pz$u, , drop = FALSE] %*% t(model_state$parameters$beta)
    lu <- lu - logsumexp(lu, MARGIN = 1)
    return(matrix(lu[pz$idx, , drop = FALSE], nrow = nrow(X_mat), ncol = ncol(lu)))
  }

  # 2. Compute Raw Logits
  logits <- X_mat %*% t(model_state$parameters$beta)

  # 3. Use the Log-Sum-Exp trick for the denominator
  # This uses your existing helper in utils.R
  log_denominator <- logsumexp(logits, MARGIN = 1)

  # 4. Compute Log-Probabilities: Log(Prob) = Logits - Log(Sum_Exp_Logits)
  # sweep subtracts the log_denominator from each row of logits
  # sweep() can silently drop the dim attribute in ALTREP system,
  # causing non-conformable-arrays when log_prob is added to the mm log-likelihood
  # in e_step. matrix() re-attaches explicit dimensions unconditionally.
  log_prob <- matrix(
    sweep(logits, 1, log_denominator, "-"),
    nrow = nrow(logits), ncol = ncol(logits)
  )

  return(log_prob)
}

#' @exportS3Method
n_parameters.covariate <- function(model_state, ...) {
  # A target model's fixed slopes are not parameters (.covariate_layout()).
  as.numeric(length(.covariate_layout(model_state, nrow(model_state$parameters$beta),
                           ncol(model_state$parameters$beta))$keep))
}
