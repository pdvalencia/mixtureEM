# ==============================================================================
# Factor mixture (mixture confirmatory factor analysis), continuous indicators
# ==============================================================================
#
# Within class k the J indicators follow a confirmatory factor model,
#
#     y_i | c_i = k  ~  N( nu_k + Lambda alpha_k ,  Lambda Psi_k Lambda' + Theta_k ),
#
# with Lambda the J x F loadings (each item on at most one factor, the first
# item of each factor at 1), alpha_k the class's factor means, Psi_k the
# factor covariance and Theta_k the diagonal residual variances. It is the
# structured-normal emission (R/structured_normal.R) with the design
# [I_J | Lambda]: the class "growth" coefficients are (nu_k, alpha_k), the
# random effects are the factors, and Lambda is estimated rather than fixed.
# So the likelihood, the posterior, predict() and simulate() are the
# emission's own; what is new is the M-step, the starting values and the
# loadings' place in the packing behind the standard errors.
#
# Identification is carried by the emission's constraint grids
# (R/sn_constraints.R): with `intercepts_equal` the item intercepts are one
# tie per item across the classes and the first class's factor means are
# fixed at zero (the classes differ in where they sit on the factors);
# without it the intercepts are free by class and every factor mean is zero
# (the classes differ in their item profiles, the factors carry the
# within-class covariation). After the classes are sorted by size the first
# class is again the reference (.fmm_reanchor()).
#
# The M-step is a generalised EM step on the class's filled-in moments
# (.sn_complete_moments()): given the posteriors, the expected complete-data
# log-likelihood is a multiple-group normal fitting function in the class
# moments, which is climbed by Fisher scoring over every free coordinate at
# once and kept only if it rises. On these models that is the structural
# equation estimator's step (Joreskog's multiple-group ML on moments), here
# weighted by the posteriors and with the missing items filled in.

# ------------------------------------------------------------------------------
# fit_mixture()'s arguments
# ------------------------------------------------------------------------------

# Check what fit_mixture() was asked for and return the emission's arguments.
.fmm_setup <- function(factors, intercepts_equal, factor_variances_equal,
                       variances_equal, measurement, indicators, unsupported,
                       loadings_equal = TRUE) {
  if (!(is.character(measurement) && length(measurement) == 1L &&
        measurement %in% .lpa_cov_cont))
    stop(paste0("`factors` fits a factor model inside each class of ",
                "continuous indicators, so it needs `measurement = ",
                "\"continuous\"`."), call. = FALSE)
  used <- names(unsupported)[vapply(unsupported, isTRUE, logical(1))]
  if (length(used))
    stop(sprintf("`factors` is not available yet together with %s.",
                 paste(sprintf("`%s`", used), collapse = ", ")), call. = FALSE)
  items <- colnames(indicators)
  if (is.null(items)) items <- paste0("Item", seq_len(NCOL(indicators)))
  J <- length(items)
  if (is.character(factors)) factors <- list(factors)
  if (!is.list(factors) || !length(factors))
    stop(paste0("`factors` must be a list with one element per factor, each ",
                "naming its indicators, e.g. list(F1 = c(\"y1\", \"y2\", ",
                "\"y3\"))."), call. = FALSE)
  nm <- names(factors)
  if (is.null(nm)) nm <- rep("", length(factors))
  nm[!nzchar(nm)] <- paste0("F", seq_along(factors))[!nzchar(nm)]
  if (anyDuplicated(nm))
    stop("Every factor in `factors` needs its own name.", call. = FALSE)
  if (any(nm %in% items))
    stop("A factor cannot share its name with an indicator.", call. = FALSE)
  idx <- lapply(factors, function(f) {
    j <- if (is.numeric(f)) as.integer(f) else match(f, items)
    if (anyNA(j) || any(j < 1L | j > J))
      stop(sprintf("`factors` names %s, which %s not among the indicators.",
                   paste0("\"", setdiff(f, items), "\"", collapse = ", "),
                   if (length(setdiff(f, items)) > 1L) "are" else "is"),
           call. = FALSE)
    if (anyDuplicated(j))
      stop("A factor lists the same indicator twice.", call. = FALSE)
    j
  })
  names(idx) <- nm
  if (any(lengths(idx) < 2L))
    stop(paste0("Each factor needs at least two indicators; a factor with one ",
                "is not identified."), call. = FALSE)
  if (length(idx) == 1L && length(idx[[1L]]) < 3L)
    stop(paste0("A single factor needs at least three indicators to be ",
                "identified."), call. = FALSE)
  all_j <- unlist(idx)
  if (anyDuplicated(all_j))
    stop(paste0("Each indicator loads on one factor only: ",
                paste(items[unique(all_j[duplicated(all_j)])], collapse = ", "),
                " appear in more than one."), call. = FALSE)
  for (a in c("intercepts_equal", "factor_variances_equal", "loadings_equal")) {
    v <- get(a)
    if (!is.logical(v) || length(v) != 1L || is.na(v))
      stop(sprintf("`%s` must be TRUE or FALSE.", a), call. = FALSE)
  }
  Fn <- length(idx)
  lf <- matrix(FALSE, J, Fn, dimnames = list(items, nm))
  L0 <- matrix(0, J, Fn, dimnames = list(items, nm))
  for (f in seq_len(Fn)) {
    lf[idx[[f]][-1L], f] <- TRUE
    L0[idx[[f]], f] <- 1
  }
  D <- cbind(diag(J), L0)
  dimnames(D) <- list(items, c(items, nm))
  spec <- list(items = items, factors = idx, factor_names = nm,
               intercepts_equal = intercepts_equal,
               factor_variances_equal = factor_variances_equal,
               loadings_equal = loadings_equal,
               variances_equal = isTRUE(variances_equal))
  list(items = items, spec = spec,
       args = list(design = D, random_effects = J + seq_len(Fn),
                   psi = if (factor_variances_equal) "equal" else "free",
                   residual = "occasion",
                   residual_equal = isTRUE(variances_equal),
                   theta_prior = TRUE,
                   factor_spec = list(lambda_free = lf,
                                      intercepts_equal = intercepts_equal,
                                      loadings_equal = loadings_equal)))
}

# compare_mixtures() and blrt() call the engine directly, not fit_mixture(),
# so a factor mixture named in their `...` is resolved here as fit_mixture()
# resolves it: left there, the engine has no use for `factors` and would fit
# the profile model without a word. Returns the engine's arguments, the
# measurement to give it and the specification the fits report (`spec`, NULL
# when no factor was asked for). `dots$variances_equal` must already hold its
# resolved default.
.fmm_dots <- function(dots, measurement, X) {
  fa <- .fmm_arg_names
  if (is.null(dots$factors)) {
    if (any(!vapply(dots[fa[-1L]], is.null, NA)))
      stop("`intercepts_equal`, `factor_variances_equal` and `loadings_equal` ",
           "describe a factor mixture; name its factors with `factors` first.",
           call. = FALSE)
    return(list(dots = dots, measurement = measurement, spec = NULL))
  }
  if (!is.null(dots$residual_covariances) || !is.null(dots$covariances_equal))
    stop("`factors` is not available yet together with ",
         "`residual_covariances`.", call. = FALSE)
  fmm <- .fmm_setup(
    dots$factors, dots$intercepts_equal %||% TRUE,
    dots$factor_variances_equal %||% TRUE, dots$variances_equal,
    if (is.list(measurement)) "mixed" else measurement, X,
    list(group = !is.null(dots$group), constraints = !is.null(dots$constraints),
         predictors_items = !is.null(dots$predictors_items),
         start_from = !is.null(dots$start_from),
         refine_from = !is.null(dots$refine_from),
         weights = !is.null(dots$weights), strata = !is.null(dots$strata),
         cluster = !is.null(dots$cluster)),
    loadings_equal = dots$loadings_equal %||% TRUE)
  dots[fa] <- NULL
  dots[names(fmm$args)] <- fmm$args
  dots$variances_equal <- FALSE
  list(dots = dots, measurement = "structured_normal", spec = fmm$spec)
}

# The arguments that describe a factor mixture, `factors` first.
.fmm_arg_names <- c("factors", "intercepts_equal", "factor_variances_equal",
                    "loadings_equal")

# Is `mm` a factor mixture (the structured-normal emission with estimated
# loadings)?
.is_fmm <- function(mm) inherits(mm, "structured_normal") && !is.null(mm$fmm)

# The emission's state for a factor mixture: the loadings' free cells, and the
# identification as constraint grids (fixed cells and ties of `alpha`).
.fmm_state <- function(state, factor_spec) {
  K  <- state$n_components
  L  <- state$design
  lf <- factor_spec$lambda_free
  J  <- nrow(lf); Fn <- ncol(lf); p <- ncol(L)
  if (p != J + Fn || length(state$r_cols) != Fn ||
      any(state$r_cols != J + seq_len(Fn)))
    stop("A factor model's design is [I | Lambda] with the factors random.",
         call. = FALSE)
  state$fmm <- list(lambda_free = lf, n_items = J,
                    intercepts_equal = isTRUE(factor_spec$intercepts_equal),
                    loadings_equal = !isFALSE(factor_spec$loadings_equal),
                    reference = 1L)
  state$sn_ties <- list(grids = .fmm_grids(state, 1L))
  # The search: every start for 20 EM iterations, the best fifth (at least
  # four) to convergence, and the leaders finished by Newton-type steps on
  # the analytic scores (R/qn_finish.R). On the seven stress sets it reaches
  # the same maximum as running every start to convergence, at a third to a
  # fifth of the time (RECORDS.md, "0.8-11 slice 1"). Handing starts to the
  # finish after 50 EM iterations instead was slower on every set. The
  # growth models' SQUAREM and closed-form curvature do not apply.
  state$em_stage1 <- list(iter = 20L, frac = 0.2, min_keep = 4L)
  state$em_squarem <- NULL
  state$em_finish_after <- NULL
  state$qn_curvature <- NULL
  state
}

# The identification as constraint grids, with class `ref` the reference:
# under equal intercepts, one tie per item across the classes and the
# reference class's factor means fixed at zero; otherwise every factor mean
# fixed at zero.
.fmm_grids <- function(state, ref) {
  K  <- state$n_components; p <- ncol(state$design)
  J  <- state$fmm$n_items; Fn <- p - J
  fixed <- list(alpha = matrix(NA_real_, K, p))
  lab   <- list(alpha = matrix(NA_character_, K, p))
  if (isTRUE(state$fmm$intercepts_equal)) {
    for (j in seq_len(J)) lab$alpha[, j] <- paste0("nu", j)
    fixed$alpha[ref, J + seq_len(Fn)] <- 0
  } else {
    fixed$alpha[, J + seq_len(Fn)] <- 0
  }
  .sn_cons_grids(state, fixed, lab)
}

# Free loadings, in .qn_pack_sn_full()'s order (column by column), the same
# cells in every class.
.fmm_lambda_cells <- function(ms) which(ms$fmm$lambda_free, arr.ind = TRUE)

# Loadings by class (`loadings_equal = FALSE`): each class's J x F loadings
# live in `parameters$lambda` (so sorting the classes carries them), and
# .sn_design() puts them into the class's own design.
.fmm_by_class <- function(ms) !is.null(ms$fmm) && isFALSE(ms$fmm$loadings_equal)

.fmm_n_loadings <- function(ms) if (is.null(ms$fmm)) 0L else
  sum(ms$fmm$lambda_free) * (if (.fmm_by_class(ms)) ms$n_components else 1L)

# The free loadings as one vector (class by class when they differ), and back.
.fmm_lam_vec <- function(ms) {
  lc <- .fmm_lambda_cells(ms); J <- ms$fmm$n_items
  if (!.fmm_by_class(ms)) return(ms$design[cbind(lc[, 1L], J + lc[, 2L])])
  unlist(lapply(ms$parameters$lambda, function(L) L[lc]))
}
.fmm_lam_set <- function(ms, v) {
  lc <- .fmm_lambda_cells(ms); J <- ms$fmm$n_items
  if (!.fmm_by_class(ms)) {
    ms$design[cbind(lc[, 1L], J + lc[, 2L])] <- v
    return(ms)
  }
  nl <- nrow(lc)
  for (k in seq_len(ms$n_components))
    ms$parameters$lambda[[k]][lc] <- v[(k - 1L) * nl + seq_len(nl)]
  ms
}

# ------------------------------------------------------------------------------
# Starting values
# ------------------------------------------------------------------------------

# Loadings, factor covariance and residual variances from the pooled
# covariance (each factor's first principal component of its own items, on
# the marker's scale); class positions from K random cases' factor scores.
# Psi starts at half its pooled value, as the growth models' does, because a
# class that starts too wide flattens the first posteriors.
.fmm_init <- function(ms, X, random_state = NULL) {
  if (!is.null(random_state)) set.seed(random_state)
  K  <- ms$n_components
  lf <- ms$fmm$lambda_free
  J  <- nrow(lf); Fn <- ncol(lf)
  m  <- colMeans(X, na.rm = TRUE)
  S  <- suppressWarnings(stats::cov(X, use = "pairwise.complete.obs"))
  v  <- apply(X, 2, stats::var, na.rm = TRUE)
  if (anyNA(S)) { S[is.na(S)] <- 0; diag(S) <- v }
  diag(S)[!is.finite(diag(S)) | diag(S) <= 0] <- 1
  Lam <- ms$design[, J + seq_len(Fn), drop = FALSE]
  psi <- matrix(0, Fn, Fn)
  mk  <- integer(Fn)
  for (f in seq_len(Fn)) {
    it <- which(Lam[, f] != 0 | lf[, f])
    mk[f] <- it[!lf[it, f]][1L]
    e  <- eigen(S[it, it, drop = FALSE], symmetric = TRUE)
    l  <- e$vectors[, 1L] * sqrt(max(e$values[1L], 1e-8))
    lm <- l[it == mk[f]]
    if (abs(lm) < 1e-8) lm <- 1e-8
    Lam[it, f] <- l / lm
    Lam[mk[f], f] <- 1
    psi[f, f] <- lm^2
  }
  if (Fn > 1L) for (f in 1:(Fn - 1L)) for (g in (f + 1L):Fn)
    psi[f, g] <- psi[g, f] <- S[mk[f], mk[g]]
  psi <- .sn_psi_pd(psi)
  th <- pmax(diag(S) - rowSums((Lam %*% psi) * Lam), 0.2 * diag(S))
  # Bartlett factor scores of K random cases, their missing items at the mean.
  W  <- Lam / th
  B  <- tryCatch(solve(crossprod(Lam, W), t(W)), error = function(e) NULL)
  seeds <- sample(nrow(X), K)
  Xs <- X[seeds, , drop = FALSE]
  Xs[is.na(Xs)] <- rep(m, each = K)[is.na(Xs)]
  sc <- if (is.null(B)) matrix(0, K, Fn) else
    t(B %*% (t(Xs) - m))                                  # K x Fn
  alpha <- matrix(0, K, J + Fn)
  if (isTRUE(ms$fmm$intercepts_equal)) {
    nu <- m + as.vector(Lam %*% sc[1L, ])
    for (k in seq_len(K)) alpha[k, ] <- c(nu, sc[k, ] - sc[1L, ])
  } else {
    for (k in seq_len(K))
      alpha[k, ] <- c(m + as.vector(Lam %*% sc[k, ]), rep(0, Fn))
  }
  ms$design[, J + seq_len(Fn)] <- Lam
  if (.fmm_by_class(ms)) {
    lam_k <- matrix(Lam, J, Fn)
    ms$parameters$lambda <- rep(list(lam_k), K)
  }
  ms$parameters$alpha <- alpha
  ms$parameters$gamma <- rep(list(matrix(0, J + Fn, 0)), K)
  ms$parameters$psi   <- rep(list(psi / 2), K)
  ms$parameters$theta <- matrix(th, K, J, byrow = TRUE)
  .sn_cons_enforce(ms)
}

# ------------------------------------------------------------------------------
# M-step
# ------------------------------------------------------------------------------

# Where each free coordinate of the M-step lives: the constrained class
# coordinates (alpha's grid slots), the free loadings, Psi's slots and the
# residual variances' grid slots (on the log scale).
.fmm_layout <- function(ms) {
  gs <- .sn_cons(ms)
  sl <- .sn_psi_slots(ms)
  lc <- .fmm_lambda_cells(ms)
  na <- gs$alpha$n_slot; nl <- .fmm_n_loadings(ms); np <- sl$n
  nt <- gs$theta$n_slot
  list(ga = gs$alpha, gt = gs$theta, sl = sl, lc = lc, nl = nl,
       by_class = .fmm_by_class(ms),
       off_l = na, off_p = na + nl, off_t = na + nl + np,
       n = na + nl + np + nt)
}

# The state at coordinates `u`, and the coordinates of a state.
.fmm_set <- function(ms, u, lay) {
  K <- ms$n_components; J <- ms$fmm$n_items
  ga <- lay$ga; gt <- lay$gt
  A <- ga$fixed; ok <- !is.na(ga$slot); A[ok] <- u[ga$slot[ok]]
  ms$parameters$alpha <- A
  if (nrow(lay$lc))
    ms <- .fmm_lam_set(ms, u[lay$off_l + seq_len(lay$nl)])
  ms$parameters$psi <- .sn_psi_build(lay$sl, u[lay$off_p + seq_len(lay$sl$n)])
  Th <- gt$fixed; ok <- !is.na(gt$slot)
  Th[ok] <- exp(u[lay$off_t + gt$slot[ok]])
  ms$parameters$theta <- Th
  ms
}

.fmm_get <- function(ms, lay) {
  J <- ms$fmm$n_items
  u <- numeric(lay$n)
  ga <- lay$ga; ok <- !is.na(ga$slot)
  u[ga$slot[ok]] <- ms$parameters$alpha[ok]
  if (nrow(lay$lc))
    u[lay$off_l + seq_len(lay$nl)] <- .fmm_lam_vec(ms)
  sl <- lay$sl
  for (k in rev(seq_len(ms$n_components))) {
    P <- ms$parameters$psi[[k]]
    okp <- !is.na(sl$id[k, ])
    u[lay$off_p + sl$id[k, okp]] <- ((P + t(P)) / 2)[sl$li][okp]
  }
  gt <- lay$gt; ok <- !is.na(gt$slot)
  u[lay$off_t + gt$slot[ok]] <- log(pmax(ms$parameters$theta[ok], .sn_theta_floor))
  u
}

# Q (the expected complete-data log-likelihood of the class moments, plus the
# covariance prior's pseudo-cases), and with `deriv` its gradient and Fisher
# information in `u`. Per class, with r = ybar - mu, S the filled-in cross-
# product about mu (plus c D for the prior) and N = n + c,
#
#   Q_k    = -(N log|Sigma| + tr(Sigma^-1 S)) / 2
#   dQ_k   = J_mu' n Sigma^-1 r + J_S' vec(Sigma^-1 S Sigma^-1 - N Sigma^-1) / 2
#   I_k    = n J_mu' Sigma^-1 J_mu + N J_S' (Sigma^-1 x Sigma^-1) J_S / 2
#
# where J_mu and J_S are the Jacobians of the class mean and covariance in u:
# a class coordinate moves mu by its design column; a loading (j, f) of the
# class (or shared by all of them) moves mu
# by alpha_kf e_j and Sigma by e_j b' + b e_j', b = (Lambda Psi_k)[, f]; a Psi
# slot (a, b) moves Sigma by l_a l_b' + l_b l_a' (l_a l_a' on the diagonal);
# a log residual variance moves Sigma by theta_j e_j e_j'. NULL where some
# Sigma_k is not positive definite.
.fmm_q <- function(ms, u, lay, cm, live, prior, deriv = FALSE) {
  ms <- .fmm_set(ms, u, lay)
  J  <- ms$fmm$n_items; p <- ncol(ms$design)
  Fn <- p - J
  val <- 0
  if (deriv) { g <- numeric(lay$n); I <- matrix(0, lay$n, lay$n) }
  cpr <- if (is.null(prior)) 0 else prior$c
  li <- lay$sl$li; dg <- lay$sl$dg
  for (k in live) {
    L   <- .sn_design(ms, k); Lam <- L[, J + seq_len(Fn), drop = FALSE]
    mu  <- as.vector(L %*% ms$parameters$alpha[k, ])
    Sig <- Lam %*% ms$parameters$psi[[k]] %*% t(Lam) +
      diag(ms$parameters$theta[k, ], J)
    ch  <- tryCatch(chol(Sig), error = function(e) NULL)
    if (is.null(ch)) return(NULL)
    Si  <- chol2inv(ch)
    n   <- cm$n[k]; yb <- cm$yb[, k]
    S   <- cm$M2[[k]] - n * (outer(yb, mu) + outer(mu, yb) - outer(mu, mu))
    if (cpr > 0) S <- S + diag(cpr * prior$s2, J)
    N   <- n + cpr
    val <- val - 0.5 * (N * 2 * sum(log(diag(ch))) + sum(Si * S))
    if (!deriv) next
    Jm <- matrix(0, J, lay$n)
    JS <- matrix(0, J * J, lay$n)
    sa <- lay$ga$slot[k, ]
    for (c in which(!is.na(sa))) Jm[, sa[c]] <- Jm[, sa[c]] + L[, c]
    LP <- Lam %*% ms$parameters$psi[[k]]
    ak <- ms$parameters$alpha[k, J + seq_len(Fn)]
    lo_k <- lay$off_l + if (lay$by_class) (k - 1L) * nrow(lay$lc) else 0L
    for (i in seq_len(nrow(lay$lc))) {
      j <- lay$lc[i, 1L]; f <- lay$lc[i, 2L]; col <- lo_k + i
      Jm[j, col] <- Jm[j, col] + ak[f]
      D <- matrix(0, J, J); D[j, ] <- LP[, f]; D <- D + t(D)
      JS[, col] <- JS[, col] + as.vector(D)
    }
    ip <- lay$sl$id[k, ]
    for (r in which(!is.na(ip))) {
      a <- li[r, 1L]; b <- li[r, 2L]
      D <- tcrossprod(Lam[, a], Lam[, b])
      if (!dg[r]) D <- D + t(D)
      col <- lay$off_p + ip[r]
      JS[, col] <- JS[, col] + as.vector(D)
    }
    st <- lay$gt$slot[k, ]
    th <- ms$parameters$theta[k, ]
    for (j in which(!is.na(st))) {
      col <- lay$off_t + st[j]
      JS[(j - 1L) * J + j, col] <- JS[(j - 1L) * J + j, col] + th[j]
    }
    act <- which(colSums(Jm != 0) > 0 | colSums(JS != 0) > 0)
    if (!length(act)) next
    Jm <- Jm[, act, drop = FALSE]; JS <- JS[, act, drop = FALSE]
    SiS <- Si %*% S %*% Si
    g[act] <- g[act] + n * as.vector(crossprod(Jm, Si %*% (yb - mu))) +
      0.5 * as.vector(crossprod(JS, as.vector(SiS - N * Si)))
    # (Si x Si) J_S: vec(Si D Si) for every column at once.
    KS <- kronecker(Si, Si) %*% JS
    I[act, act] <- I[act, act] + n * crossprod(Jm, Si %*% Jm) +
      0.5 * N * crossprod(JS, KS)
  }
  if (!deriv) return(val)
  list(value = val, g = g, I = I)
}

# The generalised M-step. `resp` already carries the case weights; `weights`
# is passed on for the prior's centre. Up to `inner` Fisher-scoring steps on
# Q, each halved until Q rises; the state moves only if Q does, so EM stays
# monotone. One step per M-step: two or five took a third as many EM
# iterations but more time on every stress set, and reached the same maxima.
.fmm_m_step <- function(ms, X, resp, weights = NULL, inner = 1L) {
  pats  <- .sn_patterns(X)
  prior <- .sn_theta_prior(ms, X, weights)
  cm <- .sn_complete_moments(ms, X, resp, pats, shared = FALSE, means = FALSE)
  if (is.null(cm)) return(ms)
  live <- which(cm$n > 1e-8)
  if (!length(live)) return(ms)
  lay <- .fmm_layout(ms)
  u <- .fmm_get(ms, lay)
  e <- .fmm_q(ms, u, lay, cm, live, prior, deriv = TRUE)
  if (is.null(e)) return(ms)
  f <- e$value
  for (it in seq_len(inner)) {
    if (it > 1L) {
      e <- .fmm_q(ms, u, lay, cm, live, prior, deriv = TRUE)
      if (is.null(e)) break
    }
    # A coordinate no class with data reads (an emptied class's own) does not
    # move.
    dead <- diag(e$I) <= 1e-12
    I <- e$I; gr <- e$g
    if (any(dead)) { I[dead, ] <- 0; I[, dead] <- 0; diag(I)[dead] <- 1; gr[dead] <- 0 }
    step <- tryCatch(solve(I, gr), error = function(err) NULL)
    if (is.null(step) || !all(is.finite(step))) break
    dec <- sum(gr * step)
    if (dec < 1e-10) break
    t <- 1; fn <- NULL
    repeat {
      fn <- .fmm_q(ms, u + t * step, lay, cm, live, prior)
      if (!is.null(fn) && fn > f) break
      t <- t / 2
      if (t < 1e-4) { fn <- NULL; break }
    }
    if (is.null(fn)) break
    u <- u + t * step; f <- fn
    if (dec < 1e-8) break
  }
  .fmm_set(ms, u, lay)
}

# ------------------------------------------------------------------------------
# After sorting
# ------------------------------------------------------------------------------

# Make the first class the reference again after the classes were reordered:
# shift every class's factor means by the first's and absorb the shift into
# the shared intercepts. The class means nu + Lambda alpha_k, and with them
# the likelihood, do not move.
#
# With loadings by class the shift cannot be absorbed (it would move each
# class's means by its own Lambda_k a1), and which class is the reference is
# part of the model rather than a labelling: the class whose factor means are
# held at zero keeps them, wherever the sort put it, and the identification
# grids follow it there.
.fmm_reanchor <- function(mm) {
  if (!.is_fmm(mm) || !isTRUE(mm$fmm$intercepts_equal)) return(mm)
  J <- mm$fmm$n_items; p <- ncol(mm$design); fc <- (J + 1L):p
  A <- mm$parameters$alpha
  if (.fmm_by_class(mm)) {
    ref <- which(apply(A[, fc, drop = FALSE] == 0, 1L, all))[1L]
    if (!is.na(ref) && ref != mm$fmm$reference) {
      mm$fmm$reference <- ref
      mm$sn_ties$grids <- .fmm_grids(mm, ref)
    }
    return(mm)
  }
  a1 <- A[1L, fc]
  if (all(a1 == 0)) return(mm)
  shift <- as.vector(mm$design[, fc, drop = FALSE] %*% a1)
  A[, fc] <- sweep(A[, fc, drop = FALSE], 2, a1)
  A[, seq_len(J)] <- sweep(A[, seq_len(J), drop = FALSE], 2, shift, "+")
  mm$parameters$alpha <- A
  mm
}

# ------------------------------------------------------------------------------
# Reporting
# ------------------------------------------------------------------------------

# What the fitted model reports, named: the loadings, the intercepts, the
# factor means and (co)variances by class, the residual variances.
.fmm_report <- function(mm, spec) {
  K <- mm$n_components; J <- mm$fmm$n_items; items <- spec$items
  fn <- spec$factor_names; Fn <- length(fn)
  rn <- paste0("Class ", seq_len(K))
  A  <- mm$parameters$alpha
  lam <- if (.fmm_by_class(mm)) {
    stats::setNames(lapply(mm$parameters$lambda, function(L) {
      L <- matrix(L, J, Fn); dimnames(L) <- list(items, fn); L }), rn)
  } else {
    L <- mm$design[, J + seq_len(Fn), drop = FALSE]
    dimnames(L) <- list(items, fn); L
  }
  psi <- lapply(mm$parameters$psi, function(P) { dimnames(P) <- list(fn, fn); P })
  names(psi) <- rn
  list(items = items, factor_names = fn, factors = spec$factors,
       intercepts_equal = spec$intercepts_equal,
       factor_variances_equal = spec$factor_variances_equal,
       loadings_equal = !isFALSE(spec$loadings_equal),
       reference = mm$fmm$reference %||% 1L,
       variances_equal = spec$variances_equal,
       loadings = lam,
       intercepts = matrix(A[, seq_len(J)], K, dimnames = list(rn, items)),
       factor_means = matrix(A[, J + seq_len(Fn)], K, dimnames = list(rn, fn)),
       factor_covariances = psi,
       residual_variances = matrix(mm$parameters$theta, K,
                                   dimnames = list(rn, items)),
       class_means = .sn_fitted(mm))
}

# What was constrained, in words, for print(): Kim, Wang & Hsu (2025) found
# that two in five published factor mixtures do not say.
.fmm_label <- function(fr) {
  nf <- length(fr$factor_names)
  c(sprintf("%d factor%s (%s); first indicator of each loads 1",
            nf, if (nf == 1L) "" else "s",
            paste(sprintf("%s: %s", fr$factor_names,
                          vapply(fr$factors, function(j)
                            paste(fr$items[j], collapse = " "), "")),
                  collapse = "; ")),
    paste0(.fmm_lam_words(fr), "; ", if (fr$intercepts_equal)
      sprintf("intercepts equal across classes; factor means free, Class %d at 0",
              fr$reference %||% 1L)
      else "intercepts class-varying, factor means 0",
      "; factor ", if (nf > 1L) "covariances " else "variances ",
      if (fr$factor_variances_equal) "equal" else "class-varying",
      "; residual variances ",
      if (fr$variances_equal) "equal" else "class-varying"))
}

.fmm_lam_words <- function(fr)
  if (isFALSE(fr$loadings_equal)) "loadings class-varying" else
    "loadings equal across classes"

# One sentence for report_methods().
.fmm_sentence <- function(fr) {
  nf <- length(fr$factor_names)
  sprintf(paste0("Within each class, the indicators followed a confirmatory ",
                 "factor model with %d %s (%s), the first indicator of each ",
                 "factor loading 1, %s, %s, %s and %s."),
          nf, if (nf == 1L) "factor" else "correlated factors",
          paste(sprintf("%s: %s", fr$factor_names,
                        vapply(fr$factors, function(j)
                          paste(fr$items[j], collapse = ", "), "")),
                collapse = "; "),
          if (isFALSE(fr$loadings_equal)) "class-specific loadings"
          else "loadings held equal across classes",
          if (fr$intercepts_equal)
            sprintf("item intercepts held equal and the classes differing in their factor means (Class %d the reference at 0)",
                    fr$reference %||% 1L)
          else "class-specific item intercepts and factor means fixed at 0",
          if (fr$factor_variances_equal)
            sprintf("factor %s equal across classes", if (nf > 1L) "covariances" else "variances")
          else sprintf("class-specific factor %s", if (nf > 1L) "covariances" else "variances"),
          if (fr$variances_equal) "residual variances equal across classes"
          else "class-specific residual variances")
}

# measurement_estimates()'s rows (.measurement_rows(), R/measurement_se.R),
# built with its `rows()` helper: each block K rows per column, class fastest.
.fmm_measurement_rows <- function(emis, K, block, rows) {
  p  <- emis$parameters
  J  <- emis$fmm$n_items
  Fn <- ncol(emis$design) - J
  nm <- rownames(emis$design) %||% paste0("Cont_", seq_len(J))
  fn <- colnames(emis$design)[J + seq_len(Fn)] %||% paste0("F", seq_len(Fn))
  lam <- emis$design[, J + seq_len(Fn), drop = FALSE]
  on  <- which(lam != 0 | emis$fmm$lambda_free, arr.ind = TRUE)
  on  <- on[order(on[, 2L], on[, 1L]), , drop = FALSE]
  lm  <- if (.fmm_by_class(emis))
    matrix(t(vapply(emis$parameters$lambda, function(L) L[on], numeric(nrow(on)))), K)
  else matrix(rep(lam[on], each = K), K)
  out <- list()
  out$lam <- rows(lm, "loading",
                  sprintf("%s by %s", fn[on[, 2L]], nm[on[, 1L]]))
  out$nu  <- rows(p$alpha[, seq_len(J), drop = FALSE], "intercept", nm)
  out$fm  <- rows(p$alpha[, J + seq_len(Fn), drop = FALSE], "factor_mean", fn)
  out$fv  <- rows(matrix(t(vapply(p$psi, diag, numeric(Fn))), K), "factor_variance", fn)
  if (Fn > 1L) {
    lt <- which(lower.tri(diag(Fn)), arr.ind = TRUE)
    out$fc <- rows(matrix(t(vapply(p$psi, function(P) P[lt], numeric(nrow(lt)))), K),
                   "factor_covariance", sprintf("%s with %s", fn[lt[, 2L]], fn[lt[, 1L]]))
  }
  out$th <- rows(p$theta, "residual_variance", nm)
  do.call(rbind, unname(out))
}

# measurement_summary()'s printout of a factor mixture.
.fmm_print_summary <- function(fr) {
  pm <- function(M, title, digits = 3) {
    cat("\n", title, "\n", sep = "")
    print(round(M, digits))
  }
  K <- nrow(fr$intercepts)
  lab <- .fmm_label(fr)
  cat(lab[1L], "\n", lab[2L], "\n", sep = "")
  if (is.list(fr$loadings)) {
    cat("\nLOADINGS (class-varying)\n")
    for (k in names(fr$loadings)) { cat(k, "\n"); print(round(fr$loadings[[k]], 3)) }
  } else pm(fr$loadings, "LOADINGS (equal across classes)")
  pm(fr$intercepts, sprintf("ITEM INTERCEPTS (%s)",
                            if (fr$intercepts_equal) "equal across classes"
                            else "class-varying"))
  if (fr$intercepts_equal)
    pm(fr$factor_means, sprintf("FACTOR MEANS (Class %d the reference at 0)",
                                fr$reference %||% 1L))
  nf <- length(fr$factor_names)
  if (nf == 1L) {
    pm(matrix(vapply(fr$factor_covariances, function(P) P[1L], 1), K,
              dimnames = list(names(fr$factor_covariances), fr$factor_names)),
       sprintf("FACTOR VARIANCE (%s)", if (fr$factor_variances_equal)
         "equal across classes" else "class-varying"))
  } else {
    cat(sprintf("\nFACTOR COVARIANCES (%s)\n", if (fr$factor_variances_equal)
      "equal across classes" else "class-varying"))
    ks <- if (fr$factor_variances_equal) 1L else seq_len(K)
    for (k in ks) {
      if (!fr$factor_variances_equal) cat(names(fr$factor_covariances)[k], "\n")
      print(round(fr$factor_covariances[[k]], 3))
    }
  }
  pm(fr$residual_variances, sprintf("RESIDUAL VARIANCES (%s)",
                                    if (fr$variances_equal) "equal across classes"
                                    else "class-varying"))
  M <- fr$class_means; dimnames(M) <- dimnames(fr$intercepts)
  pm(M, "IMPLIED CLASS MEANS OF THE INDICATORS")
  cat("\nStandard errors: measurement_estimates().\n")
  invisible(NULL)
}

# The engine arguments that rebuild a fitted factor mixture, for the routes
# that refit a model from its object rather than from fit_mixture()'s
# arguments. NULL for any other model.
.fmm_refit_args <- function(mm) {
  if (!.is_fmm(mm)) return(NULL)
  list(design = mm$design, random_effects = mm$r_cols,
       psi = .sn_psi_type(mm), residual = "occasion",
       residual_equal = isTRUE(mm$theta_equal), theta_prior = TRUE,
       factor_spec = list(lambda_free = mm$fmm$lambda_free,
                          intercepts_equal = mm$fmm$intercepts_equal,
                          loadings_equal = !isFALSE(mm$fmm$loadings_equal)))
}
