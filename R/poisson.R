# ==============================================================================
# S3 Poisson Models (Count Data)
# ==============================================================================

#' Constructor for Poisson (count) models
#'
#' @description
#' Sets up the initial state and class structure for count emission models, in
#' which each item is Poisson-distributed within class with its own rate.
#'
#' @param n_components Integer. The number of latent classes/components to estimate.
#' @param type Character. The specific distribution type, "poisson" or the
#'   missing-data variant "poisson_nan".
#' @param ... Additional arguments passed to the method.
#'
#' @return A list object of class \code{c(type, "emission")} containing the model state.
#' @export
poisson_model <- function(n_components, type = "poisson", ...) {
  state <- list(
    n_components = n_components,
    parameters = list()
  )
  class(state) <- c(type, "emission")
  return(state)
}

# ------------------------------------------------------------------------------
# 1. Poisson (Count) S3 Methods
# ------------------------------------------------------------------------------

# Starting rates are the item marginal means multiplied by a random factor in
# [0.5, 1.5]. Counts have no natural scale — an item may average 0.3 events or
# 300 — so a scale-free draw like the Bernoulli model's runif(0.25, 0.75) would
# start every class in the wrong place for all but one item. Perturbing the
# observed marginal keeps the starting values on the data's own scale while
# still separating the classes enough for EM to move them apart.
# The gamma prior's pseudo-events per item, a / K wherever the item has a
# positive mean and none where it is all zeros (its kernel log lambda -
# lambda / m has no centre there).
.poisson_prior_events <- function(a, marginal)
  ifelse(is.finite(marginal) & marginal > 0, a, 0)

#' @exportS3Method
init_params.poisson <- function(model_state, X, resp, random_state = NULL, ...) {
  if (!is.null(random_state)) set.seed(random_state)
  K <- model_state$n_components
  # On a pattern table (.collapse_patterns(), R/em_core.R) each row stands for
  # `row_counts` cases, so the means are the full rows' means.
  rc <- model_state$row_counts
  marginal <- if (is.null(rc)) colMeans(X, na.rm = TRUE) else {
    ok <- !is.na(X)
    colSums(replace(X, !ok, 0) * rc) / colSums(ok * rc)
  }
  # An item that is all-missing or entirely zero would otherwise seed a rate of
  # zero, which is an absorbing state: the M-step can never move it away.
  marginal[!is.finite(marginal) | marginal <= 0] <- 1e-2
  model_state$parameters$rates <-
    matrix(runif(K * ncol(X), 0.5, 1.5), nrow = K) *
    matrix(marginal, nrow = K, ncol = ncol(X), byrow = TRUE)
  # A constrained fit starts on its constraint surface (R/constraints.R).
  .constraints_enforce(model_state)
}

# The weighted-mean update is the Poisson M-step, with a conservative gamma
# prior on each rate: (alpha / K) [log lambda - lambda / m], m the item's
# marginal mean, i.e. alpha / K pseudo-events at the observed rate, whatever
# the item's scale (the form fit_lcga() uses). In weighted-mean terms
# that is alpha / K events in the numerator over alpha / (K m) cases in the
# denominator. Without it a class that empties out during EM drives a rate to
# exactly zero, and dpois(x, 0) is -Inf for any x > 0 -- an absorbing state
# that no later iteration can leave. An item that is all zeros (m = 0) gets
# no prior.
#' @exportS3Method
m_step.poisson <- function(model_state, X, resp, weights = NULL, alpha = NULL,
                           prior_scale = 1, ...) {
  alpha <- alpha %||% .bayes_alpha(model_state, "poisson")
  if (!is.null(weights)) {
    resp <- sweep(resp, 1, weights, "*")
    marginal <- colSums(sweep(X, 1, weights, "*"), na.rm = TRUE) / sum(weights)
  } else {
    marginal <- colMeans(X, na.rm = TRUE)
  }
  marginal[!is.finite(marginal)] <- 0
  # A centre fixed from outside this fit's data (.group_prior_centre()).
  marginal <- model_state$prior_marginals$m %||% marginal

  K         <- model_state$n_components
  prior_ev  <- .poisson_prior_events(prior_scale * alpha / K, marginal)

  num      <- sweep(t(resp) %*% X, 2, prior_ev, "+")
  den      <- outer(colSums(resp), prior_ev / pmax(marginal, 1e-300), "+")
  rates    <- .poisson_constrained_rates(model_state, num, den)

  model_state$parameters$rates <- pmax(rates, 1e-10)
  return(model_state)
}

# The rate update num / den, or under a constraint table (R/constraints.R) a
# tie's pooled ratio sum(num) / sum(den) over its cells and a fixed cell's
# value: the exact maximiser of the tied cells' Poisson terms, each member's
# gamma pseudo-counts included, as a tie keeps one prior term per class.
.poisson_constrained_rates <- function(model_state, num, den) {
  g <- model_state$constraints$grids$rates
  if (is.null(g)) num / den else .constraints_pool(num, den, g)
}

# Each case's sum of log(x!) over its observed counts: a constant of the data,
# the same at every E-step of every start, and on large data most of the
# E-step's cost when recomputed (lgamma() is slow). Kept the way the one-hot
# tables are (.one_hot_memo(), R/categorical.R).
.poisson_log_factorials <- function(X)
  .one_hot_memo("poisson_lfact", X, NULL, NULL, function() {
    X0 <- X
    X0[is.na(X0)] <- 0
    rowSums(lgamma(X0 + 1))
  })

# The data's own matrices for the count families' updates and likelihoods,
# unnamed: `O` the observed cells, `Z` the observed zeros, `N` the observed
# non-zero counts (all 0/1), `X0` the counts with a missing cell at 0, and
# each item's number of observed cells `n_obs` and sum `sum_x`. Functions of
# the data alone, so built once per data and kept as the one-hot tables are
# (.one_hot_memo()); rebuilding them and copying their names at every step
# was over half of a small zero-inflated fit.
.count_data <- function(X)
  .one_hot_memo("count_data", X, NULL, NULL, function() {
    obs <- !is.na(X)
    X0  <- unname(replace(X, !obs, 0))
    O   <- unname(obs + 0)
    list(O = O, Z = unname((obs & X0 == 0) + 0), N = (X0 != 0) + 0, X0 = X0,
         n_obs = colSums(O), sum_x = colSums(X0))
  })

#' @exportS3Method
log_likelihood.poisson <- function(model_state, X, ...) {
  lam <- model_state$parameters$rates
  out <- X %*% t(log(lam)) - rep(rowSums(lam), each = nrow(X)) -
         .poisson_log_factorials(X)
  dimnames(out) <- NULL
  return(out)
}

#' @exportS3Method
n_parameters.poisson <- function(model_state, ...) {
  g <- model_state$constraints$grids$rates
  if (!is.null(g)) return(g$n_slot)
  return(length(model_state$parameters$rates))
}

# ------------------------------------------------------------------------------
# 2. Poisson NaN (Count with Missing Data, FIML) S3 Methods
# ------------------------------------------------------------------------------

#' @exportS3Method init_params poisson_nan
init_params.poisson_nan <- init_params.poisson
#' @exportS3Method n_parameters poisson_nan
n_parameters.poisson_nan <- n_parameters.poisson

#' @exportS3Method
m_step.poisson_nan <- function(model_state, X, resp, weights = NULL, alpha = NULL,
                               prior_scale = 1, ...) {
  alpha <- alpha %||% .bayes_alpha(model_state, "poisson")
  if (!is.null(weights)) resp <- resp * weights

  K         <- model_state$n_components
  prior_a   <- prior_scale * alpha / K

  # Each item is updated over the cases that observed it, so a missing cell
  # informs neither the numerator nor the effective count for that item: it
  # sits at 0 in `X0` and `O` (.count_data()), so every class and item is
  # two cross-products.
  cd   <- .count_data(X)
  marg <- if (is.null(weights)) cd$sum_x / pmax(cd$n_obs, 1) else
    colSums(cd$X0 * weights) / colSums(cd$O * weights)
  ev   <- .poisson_prior_events(prior_a, marg)
  num  <- crossprod(resp, cd$X0) + rep(ev, each = K)
  den  <- crossprod(resp, cd$O) + rep(ev / pmax(marg, 1e-300), each = K)
  # Item never observed: hold at the init_params floor.
  none <- cd$n_obs == 0
  num[, none] <- 1e-2; den[, none] <- 1
  dimnames(num) <- dimnames(den) <- list(NULL, colnames(X))
  rates <- .poisson_constrained_rates(model_state, num, den)
  model_state$parameters$rates <- pmax(rates, 1e-10)
  return(model_state)
}

#' @exportS3Method
log_likelihood.poisson_nan <- function(model_state, X, ...) {
  lam <- model_state$parameters$rates
  cd  <- .count_data(X)
  out <- cd$X0 %*% t(log(lam)) - cd$O %*% t(lam) - .poisson_log_factorials(X)
  dimnames(out) <- NULL
  return(out)
}

# ------------------------------------------------------------------------------
# 3. Zero-inflated Poisson (Count with Excess Zeros) S3 Methods
# ------------------------------------------------------------------------------
#
# Each item, within each class, has a rate `rates` for the cases at risk and a
# probability `inflation` that a case is not at risk at all and records a
# structural zero. One implementation serves both `zip` and `zip_nan`: an
# unobserved cell drops out of every sum, which is a no-op on complete data.

#' @exportS3Method
init_params.zip <- function(model_state, X, resp, random_state = NULL, ...) {
  model_state <- init_params.poisson(model_state, X, resp, random_state)
  # Seed every class at the item's excess zeros -- the observed share of
  # zeros beyond what a Poisson at the item mean would produce -- kept off
  # 0 and 1 and spread by the same random factor as the rates.
  K  <- model_state$n_components
  # On a pattern table (.collapse_patterns(), R/em_core.R) each row counts as
  # `row_counts` cases, so these are the full rows' shares.
  rc <- model_state$row_counts
  wmean <- function(M) if (is.null(rc)) colMeans(M, na.rm = TRUE) else {
    ok <- !is.na(M); colSums(replace(M, !ok, 0) * rc) / colSums(ok * rc)
  }
  m  <- wmean(X)
  m[!is.finite(m)] <- 0
  p0  <- exp(-m)
  exc <- (wmean(X == 0) - p0) / pmax(1 - p0, 1e-10)
  exc[!is.finite(exc)] <- 0
  exc <- pmin(pmax(exc, 0.05), 0.6)
  model_state$parameters$inflation <-
    matrix(runif(K * ncol(X), 0.5, 1.5), nrow = K) *
    matrix(exc, nrow = K, ncol = ncol(X), byrow = TRUE)
  # A constrained fit starts on its constraint surface (R/constraints.R).
  .constraints_enforce(model_state)
}

# Inner E-step and closed-form M-step. z is the chance that an observed zero is
# structural, given the class and the current parameters; the rate is a
# weighted mean over the share 1 - z of each record that is at risk, under the
# Poisson model's gamma prior centred on the item mean, and the inflation is
# the posterior-weighted mean of z.
#' @exportS3Method
m_step.zip <- function(model_state, X, resp, weights = NULL, alpha = NULL,
                       prior_scale = 1, ...) {
  alpha <- alpha %||% .bayes_alpha(model_state, "poisson")
  if (!is.null(weights)) resp <- resp * weights
  K   <- model_state$n_components
  cd  <- .count_data(X)
  marg <- if (is.null(weights)) cd$sum_x / pmax(cd$n_obs, 1e-12) else
    colSums(cd$X0 * weights) / pmax(colSums(cd$O * weights), 1e-12)
  prior_ev  <- .poisson_prior_events(prior_scale * alpha / K, marg)

  lam <- model_state$parameters$rates
  pz  <- model_state$parameters$inflation
  # Each update is a ratio, numerator over denominator (data plus the rate's
  # pseudo-counts); under a constraint table (R/constraints.R) a tie takes
  # the ratio of its cells' sums and a fixed cell its value, the exact
  # maximiser of the tied cells' expected complete-data terms, so each
  # iteration still climbs.
  # A case's chance that an observed zero is structural depends on its class
  # and item only, W[k, j] = pi / (pi + (1 - pi) exp(-lambda)), so each
  # class's sums are its weighted counts of observed answers, observed zeros
  # and counts: three cross-products for every class at once.
  # The data matrices are unnamed (.count_data()), so these are too: no
  # names to copy or strip on every step.
  resp <- unname(resp)
  W  <- unname(pz / (pz + (1 - pz) * exp(-lam)))
  RO <- crossprod(resp, cd$O)
  RZ <- crossprod(resp, cd$Z) * W
  nl <- crossprod(resp, cd$X0) + rep(prior_ev, each = K)
  dl <- RO - RZ + rep(prior_ev / pmax(marg, 1e-300), each = K)
  nz <- RZ
  dz <- RO
  dz[dz < 1e-300] <- 1e-300
  gr  <- model_state$constraints$grids
  lam <- if (is.null(gr$rates)) nl / dl else .constraints_pool(nl, dl, gr$rates)
  pz  <- if (is.null(gr$inflation)) nz / dz else
    .constraints_pool(nz, dz, gr$inflation)
  lam[lam < 1e-10] <- 1e-10
  pz[pz < 0] <- 0
  pz[pz > 1 - 1e-10] <- 1 - 1e-10
  # The items' names, as the Poisson M-step's `t(resp) %*% X` carries them;
  # without them measurement_estimates() labelled the items "Count_j".
  dimnames(lam) <- dimnames(pz) <- list(NULL, colnames(X))
  model_state$parameters$rates     <- lam
  model_state$parameters$inflation <- pz
  model_state
}

#' @exportS3Method
log_likelihood.zip <- function(model_state, X, ...) {
  lam <- model_state$parameters$rates
  pz  <- model_state$parameters$inflation
  cd  <- .count_data(X)
  # Per class the case's sum over items is linear in three indicator
  # matrices: an observed zero adds log(pi + (1 - pi) exp(-lambda)), an
  # observed count x > 0 adds log(1 - pi) - lambda + x log(lambda) -
  # log(x!). So every class at once is three matrix products and one
  # class-free row sum. A rate of 0 or an inflation of 1 makes a term
  # infinite, and 0 * Inf has no value in a product: those fits take the
  # cell-by-cell form below, which never evaluates the branch it does not use.
  A <- log(pz + (1 - pz) * exp(-lam))
  B <- log1p(-pz) - lam
  C <- log(lam)
  if (all(is.finite(A)) && all(is.finite(B)) && all(is.finite(C)))
    return(unname(cd$Z %*% t(A) + cd$N %*% t(B) + cd$X0 %*% t(C) -
                    .poisson_log_factorials(X)))
  obs <- cd$O > 0
  X0  <- cd$X0
  zer <- X0 == 0
  out <- vapply(seq_len(model_state$n_components), function(k) {
    L  <- matrix(lam[k, ], nrow(X), ncol(X), byrow = TRUE)
    P  <- matrix(pz[k, ],  nrow(X), ncol(X), byrow = TRUE)
    ll <- ifelse(zer, log(P + (1 - P) * exp(-L)),
                 log1p(-P) + X0 * log(L) - L - lgamma(X0 + 1))
    rowSums(ll * obs)
  }, numeric(nrow(X)))
  matrix(out, nrow = nrow(X))
}

#' @exportS3Method
n_parameters.zip <- function(model_state, ...) {
  g <- model_state$constraints$grids
  (g$rates$n_slot %||% length(model_state$parameters$rates)) +
    (g$inflation$n_slot %||% length(model_state$parameters$inflation))
}

#' @exportS3Method init_params zip_nan
init_params.zip_nan <- init_params.zip
#' @exportS3Method m_step zip_nan
m_step.zip_nan <- m_step.zip
#' @exportS3Method log_likelihood zip_nan
log_likelihood.zip_nan <- log_likelihood.zip
#' @exportS3Method n_parameters zip_nan
n_parameters.zip_nan <- n_parameters.zip

# ------------------------------------------------------------------------------
# 4. Negative binomial (Overdispersed Count) S3 Methods
# ------------------------------------------------------------------------------
#
# NB2: each item, within each class, has a mean `rates`; the item's
# `overdispersion` alpha, variance = mean + alpha mean^2, is shared by the
# classes (stored K x items with equal rows, so class sorting needs no special
# case). One implementation serves `negbin` and `negbin_nan`.

#' @exportS3Method
init_params.negbin <- function(model_state, X, resp, random_state = NULL, ...) {
  model_state <- init_params.poisson(model_state, X, resp, random_state)
  # The item's moment estimate (var - mean) / mean^2, kept off the Poisson
  # boundary, from which the one-dimensional search could still leave. On a
  # pattern table (.collapse_patterns(), R/em_core.R) each row counts as
  # `row_counts` cases, so these are the full rows' mean and variance.
  rc <- model_state$row_counts
  if (is.null(rc)) {
    m <- pmax(colMeans(X, na.rm = TRUE), 1e-2)
    v <- apply(X, 2, stats::var, na.rm = TRUE)
  } else {
    ok <- !is.na(X); X0 <- replace(X, !ok, 0)
    nn <- colSums(ok * rc)
    mu <- colSums(X0 * rc) / nn
    v  <- colSums(ok * rc * sweep(X0, 2, mu)^2) / (nn - 1)
    m  <- pmax(mu, 1e-2)
  }
  a0 <- (v - m) / m^2
  a0[!is.finite(a0)] <- 0.05
  a0 <- pmin(pmax(a0, 0.05), 10)
  model_state$parameters$overdispersion <-
    matrix(a0, nrow = model_state$n_components, ncol = ncol(X), byrow = TRUE)
  model_state
}

# ECM. The mean of an item in a class, at fixed alpha and under the Poisson
# model's gamma prior (a / K) [log mu - mu / m], solves
#   (Sx - R mu) / (mu (1 + alpha mu)) + p (m - mu) / mu = 0,  p = a / (K m),
# a quadratic with one positive root; with no prior it is the weighted mean,
# whatever alpha. Then each item's alpha, pooled over the classes.
#' @exportS3Method
m_step.negbin <- function(model_state, X, resp, weights = NULL, alpha = NULL,
                          prior_scale = 1, ...) {
  alpha <- alpha %||% .bayes_alpha(model_state, "poisson")
  if (!is.null(weights)) resp <- resp * weights
  K   <- model_state$n_components
  obs <- !is.na(X)
  X0  <- replace(X, !obs, 0)
  marg <- colSums(X0 * (if (is.null(weights)) 1 else weights)) /
    pmax(colSums(obs * (if (is.null(weights)) 1 else weights)), 1e-12)
  # A centre fixed from outside this fit's data (.group_prior_centre()).
  marg <- model_state$prior_marginals$m %||% marg
  od <- model_state$parameters$overdispersion
  # Per item: the prior's weight in pseudo-cases, a / (K m).
  p  <- matrix(.poisson_prior_events(prior_scale * alpha / K, marg) /
                 pmax(marg, 1e-300), K, ncol(X), byrow = TRUE)

  Sx <- t(resp) %*% X0                       # K x J
  R  <- t(resp) %*% obs
  M  <- matrix(marg, K, ncol(X), byrow = TRUE)
  A  <- p * od
  B  <- R + p - p * od * M
  C  <- Sx + p * M
  lam <- 2 * C / (B + sqrt(B^2 + 4 * A * C))
  lam[!is.finite(lam)] <- 1e-10
  lam <- pmax(lam, 1e-10)
  # Fixed and tied rates (R/constraints.R).
  g <- model_state$constraints$grids$rates
  if (!is.null(g)) lam <- .negbin_constrained_rates(lam, g, Sx, R, p, M, od)

  for (j in seq_len(ncol(X))) {
    o <- obs[, j]
    od[, j] <- .nb_alpha_fit_classes(X0[o, j], resp[o, , drop = FALSE], lam[, j]) %||%
      .nb_alpha_fit(rep(X0[o, j], K), rep(lam[, j], each = sum(o)),
                    as.vector(resp[o, , drop = FALSE]))
  }
  model_state$parameters$rates          <- lam
  model_state$parameters$overdispersion <- od
  model_state
}

# The constrained rate update of the ECM step above. A tie's rate solves the
# sum over its cells of each cell's stationarity condition, multiplied through
# by mu:
#   sum_cells [ (Sx - R mu) / (1 + alpha_j mu) + p_j (m_j - mu) ] = 0,
# which falls strictly in mu (its derivative is a sum of negative terms), so
# it has one positive root; the cells may sit on different items, each with
# its own alpha and prior. A fixed cell takes its value.
.negbin_constrained_rates <- function(lam, g, Sx, R, p, M, od) {
  ok <- !is.na(g$tie)
  for (t in unique(g$tie[ok])) {
    cl <- which(g$tie == t)
    f  <- function(mu) sum((Sx[cl] - R[cl] * mu) / (1 + od[cl] * mu) +
                             p[cl] * (M[cl] - mu))
    lo <- 1e-10
    hi <- max(lam[cl], 1e-8)
    while (f(hi) > 0) hi <- hi * 2
    lam[cl] <- if (f(lo) <= 0) lo else
      stats::uniroot(f, c(lo, hi), tol = 1e-12)$root
  }
  fx <- !is.na(g$fixed)
  lam[fx] <- g$fixed[fx]
  lam
}

# The dispersion's M-step for one item at fixed class means: the same
# one-dimensional search as .nb_alpha_fit() on the same interval, over the
# part of the weighted log-likelihood that moves with alpha. With r = 1 / alpha
# and a whole count y,
#   log f(y) = sum_{j < y} log1p(j / r) - (r + y) log1p(mu / r) + y log mu
#              - lgamma(y + 1),
# so the first term depends on the count alone and is pooled over the cases
# with that count (one cumulative sum an evaluation), and the second over the
# cases of a class, which share one mean: each evaluation costs the largest
# count plus K, not the n K densities .nb_alpha_fit() evaluates. NULL for
# counts that are not whole or too large for the cumulative sum, which take
# .nb_alpha_fit().
.nb_alpha_fit_classes <- function(y, resp, mu) {
  if (!length(y)) return(NULL)
  my <- max(y)
  if (any(y != round(y)) || my > 1e5) return(NULL)
  Wy <- as.vector(rowsum(rowSums(resp), y, reorder = TRUE))
  yu <- sort(unique(y))
  Wk <- colSums(resp)
  Yk <- colSums(resp * y)
  j  <- seq_len(my) - 1
  f <- function(la) {
    r <- exp(-la)
    sum(Wy * c(0, cumsum(log1p(j / r)))[yu + 1]) - sum((Wk * r + Yk) * log1p(mu / r))
  }
  exp(stats::optimize(f, c(log(1e-8), log(1e4)), maximum = TRUE,
                      tol = 1e-10)$maximum)
}

#' @exportS3Method
log_likelihood.negbin <- function(model_state, X, ...) {
  lam <- model_state$parameters$rates
  od  <- model_state$parameters$overdispersion
  obs <- !is.na(X)
  X0  <- replace(X, !obs, 0)
  # Whole counts read their densities off one table per item and class
  # (.lcga_nb_log_eps(), R/lcga.R), the same values cell by cell.
  if (all(X0 == round(X0))) {
    out <- .lcga_nb_log_eps(X0, obs, t(lam), od)
    if (!is.null(out)) return(out)
  }
  out <- vapply(seq_len(model_state$n_components), function(k) {
    ll <- .nb_log_dens(X0, matrix(lam[k, ], nrow(X), ncol(X), byrow = TRUE),
                       matrix(od[k, ], nrow(X), ncol(X), byrow = TRUE))
    rowSums(ll * obs)
  }, numeric(nrow(X)))
  matrix(out, nrow = nrow(X))
}

#' @exportS3Method
n_parameters.negbin <- function(model_state, ...)
  (model_state$constraints$grids$rates$n_slot %||%
     length(model_state$parameters$rates)) +
  ncol(model_state$parameters$overdispersion)

#' @exportS3Method init_params negbin_nan
init_params.negbin_nan <- init_params.negbin
#' @exportS3Method m_step negbin_nan
m_step.negbin_nan <- m_step.negbin
#' @exportS3Method log_likelihood negbin_nan
log_likelihood.negbin_nan <- log_likelihood.negbin
#' @exportS3Method n_parameters negbin_nan
n_parameters.negbin_nan <- n_parameters.negbin
