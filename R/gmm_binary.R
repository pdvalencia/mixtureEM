# ==============================================================================
# Growth mixture model for a binary outcome
# ==============================================================================
#
# One binary outcome observed at T occasions. Within class k a case's log-odds
# at occasion t is
#
#     eta_it = Lambda_t alpha_k + Lambda_r,t L_k z_i,      z_i ~ N(0, I),
#
# so the random growth factors are b_i = L_k z_i with covariance
# Psi_k = L_k L_k'. This is the latent class growth model of R/lcga.R plus
# random growth factors, as R/structured_normal.R has them for a continuous
# outcome. There the random effects integrate out in closed form; on the logit
# scale they do not, so the class likelihood
#
#     p(y_i | k) = integral prod_t p(y_it | eta_it) phi(z; 0, I) dz
#
# is evaluated by a product Gauss-Hermite rule in the q standardised random
# effects z (.gauss_hermite(), R/quadrature.R).
#
# The rule is the same for every case. With every case on the same nodes the
# linear predictor is one Q x T matrix per class and the log-likelihood of
# every response pattern is two matrix products, which is what makes the
# model affordable. With two or more random effects the rule is laid along
# Psi_k's principal axes, with each axis given nodes in proportion to the
# spread of log-odds it carries (.bg_rule()): a wide, nearly singular Psi is
# a likelihood that is sharp along one direction and flat along the other,
# and a square grid in z spends its nodes on the flat one. With one random
# effect the rule is Q nodes on z. Where the random effects are wide the rule
# is still an approximation, and a fit whose variance runs wide enough can
# find a maximum of the rule's own error rather than of the likelihood
# (RECORDS.md, "Part 54 E1 (W11)", "Part 54 E1.3"). fit_gmm() therefore
# rescores every fit on a finer rule and warns when the two disagree.
#
# An adaptive rule is available (`adaptive = TRUE`; Liu & Pierce, 1994;
# Pinheiro & Bates, 1995): for each pattern and class the nodes u are moved
# to z = m + S u, with m and S S' the posterior mean and covariance of z for
# that pattern at the previous iteration, and each weight is multiplied by
# phi(z) |S| / phi(u), which leaves the rule exact for the same polynomials.
# On binary outcomes over five occasions it was no more accurate at 15 nodes
# than the shared rule at 30, and several times slower, since each pattern
# then has nodes of its own; it is kept for the constructor, not offered by
# fit_gmm(). With one node there is nothing to adapt, the rule puts every
# case at z = 0, and the model is exactly the latent class growth model.
#
# The parameters are alpha_k and the lower-triangular L_k, not Psi_k itself.
# With z as the missing data, its density has no parameters, and L_k enters
# the linear predictor exactly as a regression coefficient on Lambda_r z does,
# so each M-step is a logistic regression on the (pattern, node, occasion)
# cells, with the nodes' posterior weights as case weights (Bock & Aitkin,
# 1981). A Psi_k on the edge of the positive semi-definite cone (a variance at
# zero, a correlation of one) is an ordinary point, L_k with a zero on its
# diagonal. An update of Psi from the nodes' posterior second moments cannot
# leave such an edge once it gets there: with the nodes on a line, so is every
# moment computed from them.
#
# The response is binary, so a case is its pattern of answers and of observed
# occasions, and there are at most 3^T distinct ones however large n is. Every
# quantity below is computed per pattern and expanded to cases only at the end.

#' Constructor for binary growth mixture models
#'
#' @description
#' Sets up the emission state for a growth mixture model of a binary outcome:
#' each class follows its own polynomial trajectory on the logit scale, and
#' cases vary about it through normally distributed random growth factors that
#' are integrated out by Gauss-Hermite quadrature.
#'
#' @param n_components Integer. The number of latent classes to estimate.
#' @param design Numeric matrix with one row per occasion and one column per
#'   growth factor, as built by the polynomial in the time scores.
#' @param random_effects Which growth factors vary within a class:
#'   `"intercept_slope"`, `"intercept"` or `"all"`.
#' @param psi `"equal"`, `"variances"` or `"free"`, as in [`fit_gmm()`].
#' @param n_quadrature The density of the quadrature rule: the number of
#'   nodes per random effect on the standard rule, and with two or more random
#'   effects on the principal-axis rule (`principal`), two thirds of this many
#'   nodes per unit of log-odds standard deviation along each axis, at least
#'   a tenth of it, and at most `n_quadrature^q` nodes in all.
#' @param adaptive Logical. Keep the standard normal's nodes for every
#'   response pattern (`FALSE`, the default) or centre them on each pattern's
#'   posterior.
#' @param principal Logical. With two or more random effects, lay the rule
#'   along each class's principal axes of the random effects (`TRUE`, the
#'   default, when `adaptive` is `FALSE`) or keep `n_quadrature` nodes on
#'   each standardised random effect.
#' @param start_pool Optional list of `n_components` x `ncol(design)`
#'   trajectory matrices that half the random starts are drawn around;
#'   `NULL` draws every start from the pooled trajectory and the observed
#'   response patterns.
#' @param growth_covariates Optional numeric matrix of case-level covariates,
#'   one row per case, on which every growth factor is regressed within each
#'   class: a case's log-odds at occasion t become
#'   \eqn{\Lambda_t (\alpha_k + \Gamma_k x_i) + \Lambda_{r,t} L_k z_i}.
#' @param growth_covariates_equal Logical. Hold \eqn{\Gamma_k} equal across
#'   classes (`TRUE`, the default) or estimate one per class.
#' @param psi_fixed Optional list of one q x q matrix per class holding the
#'   growth-factor variances and covariances fixed at a value (`NA` where
#'   free), as [`fit_gmm()`]'s `fix` builds it. With a binary outcome a
#'   variance can be fixed at zero, the first random effect's variance at any
#'   value, and its covariances with the others.
#' @param ... Additional arguments, ignored.
#'
#' @return A list object of class \code{c("binary_growth", "emission")}.
#' @export
binary_growth_model <- function(n_components, design,
                                random_effects = "intercept_slope",
                                psi = "equal", n_quadrature = 30,
                                adaptive = FALSE, principal = TRUE,
                                start_pool = NULL, growth_covariates = NULL,
                                growth_covariates_equal = TRUE,
                                psi_fixed = NULL, ...) {
  p <- ncol(design)
  if (!psi %in% c("equal", "variances", "free"))
    stop("Unknown `psi` specification: ", psi, call. = FALSE)
  if (!is.null(growth_covariates)) {
    growth_covariates <- as.matrix(growth_covariates)
    if (!is.numeric(growth_covariates))
      stop("`growth_covariates` must be numeric.", call. = FALSE)
    if (anyNA(growth_covariates))
      stop("`growth_covariates` must be complete; see fit_gmm() for why.",
           call. = FALSE)
    if (ncol(growth_covariates) == 0L) growth_covariates <- NULL
  }
  r_cols <- switch(
    random_effects,
    intercept       = 1L,
    intercept_slope = seq_len(min(2L, p)),
    all             = seq_len(p),
    stop("Unknown `random_effects` specification for a binary outcome: ",
         random_effects, call. = FALSE))
  q <- length(r_cols)
  # Class-specific variances with shared covariances are written below in a
  # parameterisation that exists for two random effects; with three or more
  # there is no simple one, and the two other forms remain.
  if (identical(psi, "variances") && q > 2L)
    stop(paste0("psi = \"variances\" with a binary outcome is available for ",
                "at most two random effects. Use psi = \"equal\" or ",
                "\"free\", or random_effects = \"intercept_slope\"."),
         call. = FALSE)
  gr <- .bg_grid(rep(as.integer(n_quadrature), q))

  state <- list(
    n_components   = n_components,
    design         = design,
    r_cols         = r_cols,
    random_effects = random_effects,
    psi_type       = psi,
    # Fixed values make the classes' matrices differ even where the free
    # elements are shared, as in R/structured_normal.R.
    psi_equal      = identical(psi, "equal") && is.null(psi_fixed),
    psi_fixed      = psi_fixed,
    xmat           = growth_covariates,
    gamma_equal    = isTRUE(growth_covariates_equal),
    n_quadrature   = as.integer(n_quadrature),
    adaptive       = isTRUE(adaptive) && n_quadrature > 1L,
    principal      = isTRUE(principal) && !isTRUE(adaptive) && q >= 2L &&
                       n_quadrature > 1L,
    nodes          = gr$U,
    log_node_w     = gr$lw,
    # The principal-axis rule each class is integrated on, held fixed while
    # the finish runs (.qn_unpack_binary_growth()); NULL otherwise, and the
    # rule is then built from the parameters themselves (.bg_std_nodes()).
    node_rule      = NULL,
    chol_index     = which(lower.tri(diag(q), diag = TRUE), arr.ind = TRUE),
    # The binomial family supplies the prior of R/lcga.R (.lcga_prior_rows()),
    # which this emission shares: it is a prior on each class's trajectory,
    # placed where a case with no random deviation sits.
    fam            = .wglm_family("binomial"),
    parameters     = list(),
    # Per class, the centre and scale of each pattern's nodes, keyed
    # by the pattern; NULL until the first M-step, and for a pattern the fit
    # never saw, which then gets the standard nodes.
    node_centres   = NULL,
    # The random effects make EM slow on this model, as on the continuous one
    # (R/structured_normal.R); it is accelerated (.em_squarem(), R/em_core.R)
    # and the finish takes it the rest of the way.
    em_max_iter    = 5000L,
    em_tol         = .bg_em_tol,
    em_squarem     = TRUE,
    em_finish_after = .bg_finish_after,
    qn_curvature   = .bg_qn_curvature,
    # Trajectories that seed half the random starts (init_params()).
    start_pool     = start_pool,
    # The occasions the trajectory's edge is placed on (.bg_anchor()).
    edge_map       = .bg_anchor(design)
  )
  class(state) <- c("binary_growth", "emission")
  .bg_attach_fixed(state)
}

# EM is stopped a little before the shared rule (.em_tol_unpolished) and the
# finish takes the winner the rest of the way. Every start runs to that rule:
# the basin of a class whose curve is close to a step climbs slowly and pulls
# ahead late, so a first pass that ranks the starts early -- after 30
# iterations, or at a loose rule of 1e-3 -- set aside the starts that reached
# the maximum on two stress sets (RECORDS.md, "Part 54 E1 (W11)"); stopped at
# 1e-3 itself, the finish can stop short along such a class's ridge.
.bg_em_tol <- list(abs = 1e-5, rel = 1e-12)

#
# A start that has not met that rule after 500 iterations is handed to the
# finish (R/qn_finish.R) there, and competes on where the finish takes it
# (fit_single_init(), R/em_core.R). On 50,000 cases half of a 50-start search
# was still climbing at EM's ceiling of 5000 iterations, along the ridge where
# a class trades its size against its level, and those starts held two thirds
# of the search's time; the shorter stops the 1e-3 rule made lost the maximum
# because it ranked unfinished starts. A start that converges by the rule
# leaves as it did.
#
# Along that ridge the exact curvature is not negative definite, so the
# finish's default schedule (two tries, then BHHH alone) crawls as EM does:
# 500 BHHH iterations gained 0.1-4 units and left the gradient at 70-270. The
# modified Newton step there (the exact curvature with its eigenvalues taken
# by size; Nocedal & Wright, 2006, sec. 3.4), rebuilt every 20 iterations,
# took each of 13 such starts to a maximum in 40-410 iterations, nine of them
# to the search's best (RECORDS.md, "Part 54 E1.4: every start finished").
.bg_finish_after <- 500L
.bg_qn_curvature <- list(after = 20L, hessians = 25L, modified = TRUE)

# ------------------------------------------------------------------------------
# The trajectory's edge
# ------------------------------------------------------------------------------
#
# A class whose answers follow its curve without exception (every case
# answering 1 early and 0 late, say) has no finite maximum: the likelihood
# keeps rising as its curve steepens towards a step. The curve is therefore
# held inside an edge, and the edge is on the class's log-odds at the
# occasions, not on its coefficients. A class that answers 1 until the last
# occasion needs an intercept of |S| times the time of the switch: a maximum
# with I = 76.8, S = -12.6 over time scores 0-6 switches at t = 6.1, and the
# same slope with I held at 25 switches at t = 2, which cost that solution
# 9.4 units of log-likelihood. On the same solutions the log-odds at the
# first and last occasions never needed to pass the edge by more than
# a few thousandths of a unit (RECORDS.md, "Part 54 E1.2b").
#
# The edge is placed at the p occasions spread evenly over the design's rows
# (first and last for a linear curve, where a straight line takes its
# extremes), so the log-odds there are an invertible linear map of the p
# coefficients, eta = A alpha. Beyond them a curve of higher degree can pass
# the edge between the anchors; the edge's job is to stop the walk towards
# infinity, which bounding the curve at p points does. With repeated time
# scores the anchors may not determine the curve, and the edge goes back on
# the coefficients.
#
# At the edge's value the probability is 1 in double precision
# (plogis(37) == 1), so the objective cannot tell the edge from the limit:
# a curve walked further gains less than the log-likelihood's own rounding.
.bg_edge <- 37

.bg_anchor <- function(design) {
  p <- ncol(design)
  at <- unique(round(seq(1, nrow(design), length.out = p)))
  A <- if (length(at) == p) design[at, , drop = FALSE]
  if (is.null(A) || rcond(A) < 1e-8) A <- diag(1, p)
  list(A = A, Ainv = solve(A))
}

# The trajectories `coefs` (K x p) with each class's log-odds at the anchors
# held inside the edge; a class already inside is returned as it is.
.bg_clamp <- function(ms, coefs) {
  em <- ms$edge_map %||% .bg_anchor(ms$design)
  eta <- coefs %*% t(em$A)
  out <- rowSums(abs(eta) > .bg_edge) > 0
  if (any(out))
    coefs[out, ] <- pmin(pmax(eta[out, , drop = FALSE], -.bg_edge), .bg_edge) %*%
      t(em$Ainv)
  coefs
}

# ------------------------------------------------------------------------------
# The covariance parameters
# ------------------------------------------------------------------------------
#
# The free vector `v` and the K lower-triangular factors it describes, with the
# Jacobian of each factor's lower elements (in .chol_index order) in `v`:
#
#   equal      one factor, shared by every class: v is its lower elements;
#   free       one factor per class, one after the other;
#   variances  q = 2 only: L_k = [a_k, 0; c / a_k, d_k], so that Psi_k has
#              variances a_k^2 and c^2 / a_k^2 + d_k^2 and the covariance c,
#              the same in every class; v = (a_1..a_K, d_1..d_K, c). With one
#              random effect there is no covariance, and this is `free`.
.bg_psi_type <- function(ms) {
  if (identical(ms$psi_type, "variances") && length(ms$r_cols) == 1L) "free"
  else ms$psi_type
}

.bg_n_psi <- function(ms) {
  if (!is.null(ms$psi_cells)) return(max(0L, ms$psi_cells$slot))
  K <- ms$n_components; nl <- nrow(ms$chol_index)
  switch(.bg_psi_type(ms), equal = nl, free = K * nl, variances = 2L * K + 1L)
}

# Fixed values (`psi_fixed`, Psi's own elements by class) as cells of the
# factors L_k. Psi_k = L_k L_k', so a fixed element of Psi is a fixed cell of
# L_k where the triangle makes it one: a variance at zero is a row of zeros
# (the factor does not vary, and neither do its covariances), the first
# factor's variance v is L_k[1, 1] = sqrt(v), and its covariance c with factor
# j is L_k[j, 1] = c / L_k[1, 1], which is a fixed cell when c is zero or the
# first variance is fixed too. Anything else has no cell of its own and is
# refused. `slot` (K x cells, in .chol_index order) numbers each free cell's
# coordinate of the free vector, 0 where the cell is fixed at `val`: under
# psi = "free" every class's free cells are their own coordinates, under
# "equal" a cell is one coordinate shared by the classes where it is free.
.bg_attach_fixed <- function(ms) {
  ms$psi_cells <- NULL
  F <- ms$psi_fixed
  if (is.null(F)) return(ms)
  K <- ms$n_components; li <- ms$chol_index; nl <- nrow(li)
  q <- length(ms$r_cols); nm <- colnames(ms$design)[ms$r_cols]
  if (identical(.bg_psi_type(ms), "variances"))
    stop(paste0("`fix` with a binary outcome is available with psi = ",
                "\"equal\" or \"free\"."), call. = FALSE)
  fixed <- matrix(FALSE, K, nl); val <- matrix(0, K, nl)
  for (k in seq_len(K)) {
    Fk <- F[[k]]; Lf <- matrix(NA_real_, q, q)
    zero <- which(vapply(seq_len(q), function(j) isTRUE(Fk[j, j] == 0), NA))
    for (j in zero) Lf[j, seq_len(j)] <- 0
    if (!is.na(Fk[1L, 1L]) && Fk[1L, 1L] > 0) Lf[1L, 1L] <- sqrt(Fk[1L, 1L])
    for (j in setdiff(seq_len(q)[-1L], zero)) {
      if (is.na(Fk[j, 1L])) next
      if (Fk[j, 1L] == 0) Lf[j, 1L] <- 0
      else if (!is.na(Lf[1L, 1L]) && Lf[1L, 1L] > 0)
        Lf[j, 1L] <- Fk[j, 1L] / Lf[1L, 1L]
      else stop(sprintf(paste0(
        "With a binary outcome a nonzero covariance of %s with %s can be ",
        "fixed only together with the variance of %s (class %d)."),
        nm[1L], nm[j], nm[1L], k), call. = FALSE)
    }
    # Every fixed element of Psi must now be implied by the fixed cells.
    for (i in seq_len(q)) for (j in seq_len(i)) {
      if (is.na(Fk[i, j])) next
      ok <- i %in% zero || j %in% zero || (i == 1L && j == 1L) ||
        (j == 1L && !is.na(Lf[i, 1L]))
      if (!ok)
        stop(sprintf(paste0(
          "With a binary outcome `fix` can hold a growth-factor variance at ",
          "zero, the variance of %s at any value, and the covariances of %s; ",
          "%s in class %d is none of these."), nm[1L], nm[1L],
          if (i == j) paste("the variance of", nm[i])
          else paste("the covariance of", nm[j], "with", nm[i]), k),
          call. = FALSE)
    }
    fixed[k, ] <- !is.na(Lf[li]); val[k, ] <- ifelse(fixed[k, ], Lf[li], 0)
  }
  slot <- matrix(0L, K, nl)
  if (identical(.bg_psi_type(ms), "equal")) {
    used <- which(colSums(!fixed) > 0)
    for (l in seq_along(used)) slot[!fixed[, used[l]], used[l]] <- l
  } else {
    free <- which(t(!fixed))                 # class by class, cells in order
    st <- t(slot); st[free] <- seq_along(free); slot <- t(st)
  }
  ms$psi_cells <- list(slot = slot, val = val, fixed = fixed)
  ms
}

.bg_psi_map <- function(ms, v) {
  K <- ms$n_components; li <- ms$chol_index; nl <- nrow(li)
  q <- length(ms$r_cols); nv <- length(v)
  fill <- function(l) { L <- matrix(0, q, q); L[li] <- l; L }
  out <- list(L = vector("list", K), J = vector("list", K))
  pc <- ms$psi_cells
  if (!is.null(pc)) {
    for (k in seq_len(K)) {
      s <- pc$slot[k, ]; f <- s > 0L
      l <- pc$val[k, ]; l[f] <- v[s[f]]
      J <- matrix(0, nl, nv); J[cbind(which(f), s[f])] <- 1
      out$L[[k]] <- fill(l); out$J[[k]] <- J
    }
    return(out)
  }
  for (k in seq_len(K)) {
    switch(.bg_psi_type(ms),
      equal = { l <- v; J <- diag(1, nl) },
      free  = { at <- (k - 1L) * nl + seq_len(nl)
                l <- v[at]; J <- matrix(0, nl, nv); J[, at] <- diag(1, nl) },
      variances = {
        a <- v[k]; d <- v[K + k]; cc <- v[nv]
        l <- c(a, cc / a, d)
        J <- matrix(0, 3L, nv)
        J[1L, k] <- 1
        J[2L, k] <- -cc / a^2; J[2L, nv] <- 1 / a
        J[3L, K + k] <- 1
      })
    out$L[[k]] <- fill(l); out$J[[k]] <- J
  }
  out
}

# The free vector that reproduces the given factors (the inverse of the map).
.bg_psi_unmap <- function(ms, L) {
  li <- ms$chol_index
  pc <- ms$psi_cells
  if (!is.null(pc)) {
    v <- numeric(max(0L, pc$slot))
    for (k in rev(seq_along(L))) {          # the first class where free wins
      s <- pc$slot[k, ]; f <- s > 0L
      v[s[f]] <- L[[k]][li][f]
    }
    return(v)
  }
  switch(.bg_psi_type(ms),
    equal = L[[1L]][li],
    free  = unlist(lapply(L, function(M) M[li])),
    variances = c(vapply(L, function(M) M[1L, 1L], 0),
                  vapply(L, function(M) M[2L, 2L], 0),
                  L[[1L]][2L, 1L] * L[[1L]][1L, 1L]))
}

# Write `v` into the state, with the factors and Psi_k = L_k L_k' it implies.
.bg_set_psi <- function(ms, v) {
  mp <- .bg_psi_map(ms, v)
  ms$parameters$psi_par <- v
  ms$parameters$chol    <- mp$L
  ms$parameters$psi     <- lapply(mp$L, tcrossprod)
  ms
}

# ------------------------------------------------------------------------------
# The quadrature rule
# ------------------------------------------------------------------------------

# The product Gauss-Hermite rule with Qv[a] nodes on axis a: nodes `U` and
# their log weights `lw`. Its corners carry products of tail weights: at 30
# nodes in two dimensions, 408 of the 900 weigh under 1e-14 and 2e-13
# together, so dropping them moves no log-likelihood and halves the work.
# The rules are kept by their node counts, since the principal-axis rule asks
# for one at every E-step.
.bg_grid_cache <- new.env(parent = emptyenv())
.bg_grid <- function(Qv) {
  key <- paste(Qv, collapse = "x")
  if (!is.null(.bg_grid_cache[[key]])) return(.bg_grid_cache[[key]])
  g  <- lapply(Qv, .gauss_hermite)
  U  <- unname(as.matrix(expand.grid(lapply(g, `[[`, "z"))))
  lw <- unname(rowSums(log(as.matrix(expand.grid(lapply(g, `[[`, "w"))))))
  keep <- lw > log(1e-14) | length(lw) == 1L
  .bg_grid_cache[[key]] <- list(U = U[keep, , drop = FALSE], lw = lw[keep])
}

# The principal-axis rule for a class with covariance factor L. With the
# singular value decomposition L = U S W', the random effects are
# b = L z = U S u for u = W' z, and since W is orthogonal u is standard
# normal as z is: the nodes z = W u carry the standard weights. Along axis a,
# u moves the log-odds at occasion t by S_a Lambda_r,t U_a, and the rule gives
# that axis nodes in proportion to the largest such spread, sigma_a:
# Q_a = 2 Q sigma_a / 3 (20 per unit at the default Q = 30), at least Q / 10
# and at most 10 Q, within the standard rule's budget of Q^q nodes: where the
# counts would pass it, every axis is scaled down by the same factor. The
# short axis of a Psi with a correlation near one carries almost no spread
# and gets the minimum, which on those sets was as accurate as 10 nodes
# there, and the long axis gets the rest of the budget.
#
# On the E1.3 stress sets (RECORDS.md, "Part 54 E1.3: the principal-axis
# rule") this rule sat within 0.004 of the integral's limit at each set's
# maximum-likelihood solution and within 0.012 at the nearly singular points
# the standard rule's search had climbed to, where 30 x 30 nodes on z were
# 1.5 units off and 150 x 150 were still 0.04 off: there the likelihood along
# the long axis changes over less than a tenth of a standard deviation of u.
# Without the budget the search's starts, which pass through wide Psi on
# their way, used a median of 1282 nodes against the standard rule's 492 and
# doubled the fit's time, for 0.004 at those solutions.
# Computing W from L, rather than rotating by L^-1 times Psi's eigenvectors
# (the same matrix), keeps the rule defined at a singular Psi, and the sign
# of a singular vector does not matter, since the rule is symmetric.
.bg_rule <- function(ms, L) {
  Q  <- ms$n_quadrature
  sv <- svd(L)
  Lr <- ms$design[, ms$r_cols, drop = FALSE]
  sg <- sv$d * apply(abs(Lr %*% sv$u), 2L, max)
  lo <- ceiling(Q / 10)
  raw <- pmin(pmax(2 * Q * sg / 3, lo), 10L * Q)
  B  <- Q^length(sg)
  Qv <- ceiling(raw)
  if (prod(Qv) > B) {
    Qv <- pmax(ceiling(raw * (B / prod(raw))^(1 / length(raw))), lo)
    Qv[1L] <- max(lo, floor(B / prod(Qv[-1L])))
  }
  gr <- .bg_grid(as.integer(Qv))
  list(Z = gr$U %*% t(sv$v), lw = gr$lw, counts = as.integer(Qv))
}

# Class k's shared nodes `Z` (Q x q) and their log weights `lw`: the
# standard rule, the rule held in the state (`node_rule`), or the
# principal-axis rule built from the class's current factor.
.bg_std_nodes <- function(ms, k) {
  if (!isTRUE(ms$principal))
    return(list(Z = ms$nodes, lw = ms$log_node_w))
  ms$node_rule[[k]] %||% .bg_rule(ms, ms$parameters$chol[[k]])
}

# Every class's principal-axis rule at the current parameters, built once
# where the classes share one factor.
.bg_rules <- function(ms) {
  K <- ms$n_components
  if (isTRUE(ms$psi_equal))
    return(rep(list(.bg_rule(ms, ms$parameters$chol[[1L]])), K))
  lapply(seq_len(K), function(k) .bg_rule(ms, ms$parameters$chol[[k]]))
}

# ------------------------------------------------------------------------------
# The variance prior
# ------------------------------------------------------------------------------
#
# A class whose cases answer almost constantly (all 0, or all 1) says little
# about how widely its log-odds vary: once its curve is far from zero, a
# wider spread leaves its answers as constant as before, and the likelihood
# keeps rising slowly as a variance grows. Under class-specific variances such
# a class's intercept or slope variance ran to 35-319 on five of seven stress
# sets where it was 0.05-4 (RECORDS.md, "Part 54 E1.4v: the variance prior").
# With the prior the largest error in any class's variance fell from a median
# of 6.9 to 2.1 over the seven, and on four sets with a shared Psi each
# estimate came closer to the generating one. The `variances` Bayes constant
# therefore carries to the random effects the prior it puts on the variances
# of continuous indicators (m_step.gaussian_diag()): per class and random
# effect j,
#
#     -(alpha / 2K) [log psi_kjj + s0_j / psi_kjj],
#
# the truncated inverse-Wishart kernel, here on each variance and not on the
# covariance, so a correlation of one stays an ordinary point. It is centred
# on s0_j = 1 / max_t Lambda_r,tj^2, a variance that moves the log-odds by one
# unit at the occasion where the random effect weighs most (the starting
# scale, init_params()). It falls without bound as a variance grows and as it
# collapses, and is alpha / K pseudo-observations, negligible against a class
# with real information; alpha = 0 is plain maximum likelihood.
#
# Its value, and with `deriv` its gradient and negative curvature in the
# factor's lower elements (in .chol_index order), for one class's factor L.
.bg_var_prior <- function(ms, L, deriv = FALSE, k = 1L) {
  a <- .bayes_alpha(ms, "variances")
  if (!(a > 0)) return(list(value = 0))
  K  <- ms$n_components
  Lr <- ms$design[, ms$r_cols, drop = FALSE]
  s0 <- unname(1 / pmax(apply(Lr^2, 2L, max), 1e-8))
  li <- ms$chol_index; nl <- nrow(li)
  # A variance the user fixed is not estimated, and carries no prior.
  use <- rep(TRUE, nrow(L))
  if (!is.null(ms$psi_cells)) {
    dg <- li[, 1L] == li[, 2L]
    use[li[dg, 1L]] <- !ms$psi_cells$fixed[k, dg]
  }
  ps <- ifelse(use, pmax(rowSums(L^2), 1e-300), 1)
  c0 <- a / (2 * K)
  val <- -c0 * sum((log(ps) + s0 / ps)[use])
  if (!deriv) return(list(value = val))
  d1 <- ifelse(use, -c0 * (1 / ps - s0 / ps^2), 0)            # d / d psi_jj
  d2 <- ifelse(use, -c0 * (-1 / ps^2 + 2 * s0 / ps^3), 0)     # d2 / d psi_jj^2
  r  <- li[, 1L]; cc <- li[, 2L]
  Lv <- L[li]
  if (!is.null(ms$psi_cells)) Lv[ms$psi_cells$fixed[k, ]] <- 0
  g  <- 2 * d1[r] * Lv
  H  <- matrix(0, nl, nl)
  for (l in seq_len(nl)) for (m in seq_len(nl)) if (r[l] == r[m])
    H[l, m] <- -(4 * d2[r[l]] * Lv[l] * Lv[m] +
                   if (cc[l] == cc[m]) 2 * d1[r[l]] else 0)
  list(value = val, g = g, H = H)
}

# The prior over every class, as the M-step adds it (one term per class,
# whether or not the classes share their factor).
.bg_var_log_prior <- function(ms)
  sum(vapply(seq_len(ms$n_components), function(k)
    .bg_var_prior(ms, ms$parameters$chol[[k]], k = k)$value, 0))

# ------------------------------------------------------------------------------
# Likelihood
# ------------------------------------------------------------------------------

# Cases grouped by their answers and observed occasions: `idx` maps each case
# to its pattern, `key` names the pattern, `Y0` holds the answers with
# unobserved occasions at 0 and `O` marks the observed ones (both P x T).
#
# Each row is read as a number in base 3 (0, 1, unobserved), which is exact
# for T up to about 33 occasions. The grouping depends on the data alone, and
# every E-step, M-step and finish evaluation asks for it again, so the last
# one is kept and reused when the same data come back.
.bg_pattern_cache <- new.env(parent = emptyenv())
.bg_patterns <- function(X) {
  if (identical(X, .bg_pattern_cache$X)) return(.bg_pattern_cache$pat)
  O   <- !is.na(X)
  key <- as.vector(ifelse(O, X, 2) %*% 3^(seq_len(ncol(X)) - 1L))
  first <- !duplicated(key)
  idx <- match(key, key[first])
  Y0  <- replace(X, !O, 0)[first, , drop = FALSE]
  pat <- list(idx = idx, key = key[first], Y0 = Y0,
              O = O[first, , drop = FALSE] * 1)
  .bg_pattern_cache$X   <- X
  .bg_pattern_cache$pat <- pat
  pat
}

# The units the likelihood is computed on. Without growth covariates they are
# the response patterns (.bg_patterns()). With them a case's curve is moved by
# its own covariates, so two cases share a unit only when they share both
# their answers and their covariate values: `Xu` holds each unit's covariates,
# and `key` names the unit by both.
.bg_unit_cache <- new.env(parent = emptyenv())
.bg_units <- function(ms, X) {
  xm <- ms$xmat
  if (is.null(xm)) return(.bg_patterns(X))
  if (identical(X, .bg_unit_cache$X) && identical(xm, .bg_unit_cache$xm))
    return(.bg_unit_cache$pat)
  if (nrow(xm) != nrow(X))
    stop(sprintf(paste0("The growth covariates have %d rows and the data %d; ",
                        "they must describe the same cases."),
                 nrow(xm), nrow(X)), call. = FALSE)
  pt  <- .bg_patterns(X)
  key <- do.call(paste, c(list(pt$idx), unname(as.data.frame(xm)), sep = "|"))
  first <- !duplicated(key)
  idx <- match(key, key[first])
  at  <- pt$idx[first]
  pat <- list(idx = idx, key = key[first], Y0 = pt$Y0[at, , drop = FALSE],
              O = pt$O[at, , drop = FALSE], Xu = xm[first, , drop = FALSE])
  .bg_unit_cache$X <- X; .bg_unit_cache$xm <- xm; .bg_unit_cache$pat <- pat
  pat
}

# Each unit's shift of class k's log-odds by its covariates,
# Lambda Gamma_k x_u (P x T); NULL without covariates.
.bg_offset <- function(ms, k, pat) {
  if (is.null(pat$Xu)) return(NULL)
  tcrossprod(pat$Xu %*% t(ms$parameters$gamma[[k]]), ms$design)
}

# The node-wise log-likelihood (P x Q) of units with their own offsets `off`
# (P x T) on shared nodes whose log-odds are `E` (Q x T), occasion by
# occasion over the units observed there.
.bg_offset_lp <- function(E, off, pat) {
  lp <- matrix(0, nrow(off), nrow(E))
  for (t in seq_len(ncol(E))) {
    ok <- pat$O[, t] > 0
    if (!any(ok)) next
    # log P(y | eta) = log plogis(+-eta), one compiled pass.
    s <- 2 * pat$Y0[ok, t] - 1
    v <- stats::plogis(s * outer(off[ok, t], E[, t], "+"), log.p = TRUE)
    if (all(ok)) lp <- lp + v else lp[ok, ] <- lp[ok, , drop = FALSE] + v
  }
  lp
}

# log(1 + exp(x)) without overflow.
.bg_log1pexp <- function(x) pmax(x, 0) + log1p(exp(-abs(x)))


# Class k's nodes for every pattern: `Z`, (P Q) x q with the pattern varying
# fastest, and `lw`, their log weights, P x Q. The standard rule's where the
# state holds no centre for a pattern.
.bg_nodes <- function(ms, k, pat) {
  U <- ms$nodes; P <- nrow(pat$Y0); Q <- nrow(U); q <- ncol(U)
  lw <- matrix(ms$log_node_w, P, Q, byrow = TRUE)
  ad <- ms$node_centres
  at <- if (isTRUE(ms$adaptive) && !is.null(ad)) match(pat$key, ad$key)
        else rep(NA_integer_, P)
  if (all(is.na(at)))
    return(list(Z = U[rep(seq_len(Q), each = P), , drop = FALSE], lw = lw))
  m  <- matrix(0, P, q); Sv <- matrix(as.vector(diag(q)), P, q * q, byrow = TRUE)
  ok <- !is.na(at)
  m[ok, ]  <- ad$m[[k]][at[ok], , drop = FALSE]
  Sv[ok, ] <- ad$S[[k]][at[ok], , drop = FALSE]
  Ur <- U[rep(seq_len(Q), each = P), , drop = FALSE]
  pr <- rep(seq_len(P), Q)
  Z  <- m[pr, , drop = FALSE]
  for (a in seq_len(q)) for (b in seq_len(a))
    Z[, a] <- Z[, a] + Sv[pr, (b - 1L) * q + a] * Ur[, b]
  logdet <- rowSums(log(abs(Sv[, (seq_len(q) - 1L) * q + seq_len(q), drop = FALSE])))
  lw <- lw + matrix(-0.5 * rowSums(Z^2) + 0.5 * rowSums(Ur^2), P, Q) + logdet
  list(Z = Z, lw = lw)
}

# Linear predictor of class k at its nodes, (P Q) x T.
.bg_eta_at <- function(ms, k, Z) {
  Lr <- ms$design[, ms$r_cols, drop = FALSE]
  B  <- Z %*% t(ms$parameters$chol[[k]])
  sweep(B %*% t(Lr), 2L, as.vector(ms$design %*% ms$parameters$coefs[k, ]), "+")
}

# Node-wise log-likelihood, P x nq, of cells E ((P nq) x T, pattern fastest).
.bg_node_lp <- function(E, pat, nq) {
  P  <- nrow(pat$Y0); pr <- rep(seq_len(P), nq)
  matrix(rowSums(pat$Y0[pr, , drop = FALSE] * E -
                   pat$O[pr, , drop = FALSE] * .bg_log1pexp(E)), P)
}

# Per-pattern nodes are held as (P Q) rows with the pattern varying fastest,
# so a run of consecutive nodes is one contiguous block of rows holding every
# pattern once per node. Every sum over cells is a sum over such blocks, and
# taking them a block at a time keeps the (P Q) x T cell matrices (80 MB each
# for 20,000 cases at 100 nodes and five occasions, and the E-step and the
# M-step each needed several) down to about 2^21 cells.
.bg_node_blocks <- function(P, Q, Tn,
                            cells = getOption("mixtureEM.bg_block_cells", 2^21)) {
  b <- max(1L, min(Q, as.integer(cells %/% max(1, P * Tn))))
  split(seq_len(Q), ceiling(seq_len(Q) / b))
}
.bg_block_rows <- function(P, nb) as.vector(outer(seq_len(P), (nb - 1L) * P, "+"))

# Class k's log-odds on one block of per-pattern nodes, offsets included.
.bg_block_eta <- function(ms, k, Z, off, P, nb) {
  E <- .bg_eta_at(ms, k, Z[.bg_block_rows(P, nb), , drop = FALSE])
  if (!is.null(off)) E <- E + off[rep(seq_len(P), length(nb)), , drop = FALSE]
  E
}

# Whether class k's nodes are the standard ones for every pattern, in which
# case every pattern shares one Q x T linear predictor and the log-likelihood
# of all of them is two matrix products (.bg_class_lp()).
.bg_fixed_nodes <- function(ms, pat)
  !isTRUE(ms$adaptive) || is.null(ms$node_centres) ||
    !any(pat$key %in% ms$node_centres$key)

# Class k's nodes and node-wise log of weight times likelihood (P x Q), by
# the shared-node route where the nodes are the standard ones: `Z` is then
# Q x q and `E` Q x T, and otherwise `Z` is (P Q) x q and `E` is not kept.
.bg_class_lp <- function(ms, k, pat) {
  if (.bg_fixed_nodes(ms, pat)) {
    nd <- .bg_std_nodes(ms, k)
    E  <- .bg_eta_at(ms, k, nd$Z)
    off <- .bg_offset(ms, k, pat)
    if (!is.null(off))
      return(list(Z = nd$Z, E = E, fixed = TRUE, off = off, lw = nd$lw,
                  lp = sweep(.bg_offset_lp(E, off, pat), 2L, nd$lw, "+")))
    lp <- pat$Y0 %*% t(E) - pat$O %*% t(.bg_log1pexp(E))
    return(list(Z = nd$Z, E = E, fixed = TRUE,
                lp = sweep(lp, 2L, nd$lw, "+")))
  }
  # Per-pattern nodes: the log-odds are rebuilt from Z block by block
  # wherever they are needed, never held whole.
  nd <- .bg_nodes(ms, k, pat)
  off <- .bg_offset(ms, k, pat)
  P  <- nrow(pat$Y0); lp <- nd$lw
  for (nb in .bg_node_blocks(P, ncol(lp), nrow(ms$design)))
    lp[, nb] <- lp[, nb] + .bg_node_lp(.bg_block_eta(ms, k, nd$Z, off, P, nb),
                                       pat, length(nb))
  list(Z = nd$Z, fixed = FALSE, off = off, lw = nd$lw, lp = lp)
}

# Every class's .bg_class_lp() with its row sums done once: `ll`, each
# pattern's log-likelihood, and `H`, the posterior weight of each node, from
# the one exponential both need. The E-step asks for these and the M-step
# asks again at the same parameters, so the last result is kept and returned
# while the parameters, the nodes' centres and the data are what they were;
# that was a third of an iteration's time.
.bg_lp_cache <- new.env(parent = emptyenv())
.bg_class_lps <- function(ms, pat) {
  key <- list(ms$parameters$coefs, ms$parameters$psi_par, ms$node_centres,
              ms$nodes, ms$adaptive, ms$principal, ms$node_rule,
              ms$n_quadrature, pat$key, pat$O, ms$parameters$gamma,
              ms$psi_cells)
  if (identical(key, .bg_lp_cache$key)) return(.bg_lp_cache$val)
  val <- lapply(seq_len(ms$n_components), function(k) {
    cl <- .bg_class_lp(ms, k, pat)
    M  <- cl$lp
    m  <- M[cbind(seq_len(nrow(M)), max.col(M, ties.method = "first"))]
    W  <- exp(M - m)
    sw <- rowSums(W)
    cl$ll <- m + log(sw)
    cl$H  <- W / sw
    cl
  })
  .bg_lp_cache$key <- key
  .bg_lp_cache$val <- val
  val
}

# Pattern-by-class log-likelihood (P x K).
.bg_pattern_ll <- function(ms, pat)
  vapply(.bg_class_lps(ms, pat), `[[`, numeric(nrow(pat$Y0)), "ll")

#' @exportS3Method
log_likelihood.binary_growth <- function(model_state, X, ...) {
  pat <- .bg_units(model_state, X)
  .bg_pattern_ll(model_state, pat)[pat$idx, , drop = FALSE]
}

#' @exportS3Method
n_parameters.binary_growth <- function(model_state, ...)
  length(model_state$parameters$coefs) + length(.bg_gamma_par(model_state)) +
    .bg_n_psi(model_state)

# The growth-factor regressions as a free vector: Gamma (p x m) by column,
# once when the classes share it and class after class otherwise; empty
# without covariates.
.bg_gamma_par <- function(ms) {
  G <- ms$parameters$gamma
  if (is.null(ms$xmat) || is.null(G)) return(numeric(0))
  if (isTRUE(ms$gamma_equal)) as.vector(G[[1L]]) else unlist(lapply(G, as.vector))
}

.bg_set_gamma <- function(ms, g) {
  if (is.null(ms$xmat)) return(ms)
  K <- ms$n_components; p <- ncol(ms$design); m <- ncol(ms$xmat)
  ms$parameters$gamma <- if (isTRUE(ms$gamma_equal))
    rep(list(matrix(g, p, m)), K)
  else lapply(seq_len(K), function(k) matrix(g[(k - 1L) * p * m + seq_len(p * m)], p, m))
  ms
}

# Class k's coordinates of that vector.
.bg_gamma_index <- function(ms, k) {
  pm <- ncol(ms$design) * ncol(ms$xmat)
  (if (isTRUE(ms$gamma_equal)) 0L else (k - 1L) * pm) + seq_len(pm)
}

# Starting values. A class whose curve is close to a step (cases that answer 1
# until some occasion and 0 after it, or always 1 in a sample that mostly
# answers 0) sits far from the pooled trajectory on the logit scale, and its
# basin is narrow: perturbing the pooled curve, as init_params.lcga() does,
# almost never lands in it, and with two such classes in one solution, never
# (RECORDS.md, "Part 54 E1.2"). So half the starts take the latent class
# growth model's trajectories at the same number of classes (`start_pool`,
# .bg_start_pool()), which hold such classes when the data have them, jittered
# by 0.5 on the logit scale; the other half perturb the pooled trajectory by
# one unit along every shape (.lcga_start_basis(), as init_params.lcga() does)
# and then, with probability one half per class, replace the class by a curve
# through one observed response pattern, chosen uniformly among the distinct
# patterns so that rare ones are drawn as often as common ones: +-A on the
# logit scale where the pattern answers 1 or 0, A uniform on (2, 10), fitted by
# least squares on its observed occasions. Psi starts diagonal, each random
# effect moving the log-odds by about one unit at the occasion where it weighs
# most. A start has no centres yet, and uses the standard nodes.
#' @exportS3Method
init_params.binary_growth <- function(model_state, X, resp, random_state = NULL,
                                      ...) {
  if (!is.null(random_state)) set.seed(random_state)
  K   <- model_state$n_components
  D   <- model_state$design
  pool <- model_state$start_pool
  if (length(pool) && stats::runif(1) < 0.5) {
    C0 <- pool[[sample.int(length(pool), 1L)]]
    coefs <- C0 + matrix(stats::rnorm(length(C0), 0, 0.5), nrow(C0))
  } else {
    lng <- .lcga_long(model_state, X)
    # On the pattern table each row stands for its count of cases
    # (`row_counts`, set where fit_mixture() collapsed the data).
    rc  <- model_state$row_counts
    rc  <- if (length(rc) == nrow(X)) rep(rc, ncol(X)) else 1
    pooled <- .wglm_fit(lng$D, lng$y, as.numeric(lng$observed) * rc, model_state$fam)
    eta0 <- as.vector(D %*% pooled$coefficients)
    coefs <- matrix(0, K, ncol(D))
    Qd <- .lcga_start_basis(D)
    for (k in seq_len(K))
      coefs[k, ] <- qr.solve(D, eta0 + as.vector(Qd %*% stats::rnorm(ncol(D))))
    pat <- .bg_patterns(X)
    for (k in seq_len(K)) {
      if (stats::runif(1) >= 0.5) next
      i <- sample.int(nrow(pat$Y0), 1L)
      o <- pat$O[i, ] > 0
      if (sum(o) < ncol(D)) next
      A <- stats::runif(1, 2, 10)
      coefs[k, ] <- qr.solve(D[o, , drop = FALSE], ifelse(pat$Y0[i, o] > 0, A, -A))
    }
  }
  coefs <- .bg_clamp(model_state, coefs)
  Lr <- D[, model_state$r_cols, drop = FALSE]
  L0 <- diag(1 / sqrt(pmax(apply(Lr^2, 2L, max), 1e-8)), ncol(Lr))
  model_state$parameters$coefs <- coefs
  # The covariates start with no effect: the starts above are curves at x = 0.
  if (!is.null(model_state$xmat))
    model_state$parameters$gamma <- rep(list(matrix(0, ncol(D),
                                                    ncol(model_state$xmat))), K)
  model_state$node_centres <- NULL
  model_state$node_rule    <- NULL
  .bg_set_psi(model_state, .bg_psi_unmap(model_state, rep(list(L0), K)))
}

# ------------------------------------------------------------------------------
# M-step
# ------------------------------------------------------------------------------

# The cells' summaries one class contributes, for weights `Wy` (posterior
# weight times answer) and `Wo` (times observed), (P Q) x T at the nodes `Z`:
# its value, and the gradient and curvature of the expected complete-data
# log-likelihood in (alpha_k, L_k's lower elements). A column of the cell
# design is Lambda_t (alpha) or Lambda_r,t[a] z[b] (element (a, b) of L), so
# every sum it needs is a time-by-time sum of the residual or the curvature
# times 1, z_b or z_b z_d, taken once over the cells.
#
# Per-pattern nodes (adaptive) come as `G`, each cell's posterior weight
# ((P Q) cells, pattern fastest), instead of `Wy` and `Wo`: the cells are
# then taken a block of nodes at a time (.bg_node_blocks()), their weights
# and log-odds built for that block only.
.bg_cell_derivs <- function(ms, k, Z, Wy, Wo, deriv = TRUE, pat = NULL,
                            G = NULL, v0 = NULL) {
  # `v0`: the value at these parameters, kept from the E-step.
  if (!deriv && !is.null(v0)) return(list(value = v0))
  D  <- ms$design; Lr <- D[, ms$r_cols, drop = FALSE]
  li <- ms$chol_index; p <- ncol(D)
  # Column j: its time profile and which z it multiplies (0 for none).
  prof <- cbind(D, Lr[, li[, 1L], drop = FALSE])
  zix  <- c(rep(0L, p), li[, 2L])
  # Cells of units with growth covariates carry their unit's offset, and its
  # covariates join [1, z] as the columns the regressions multiply.
  q  <- ncol(Z)
  xc <- !is.null(G) && !is.null(pat$Xu)
  if (xc) {
    m    <- ncol(pat$Xu)
    prof <- cbind(prof, D[, rep(seq_len(p), m), drop = FALSE])
    zix  <- c(zix, q + rep(seq_len(m), each = p))
    q    <- q + m
  }
  # The time-by-time sums: Z1 = [1, z] against the residual, and every
  # product of two of its columns against the curvature, added up over the
  # blocks.
  pq  <- which(upper.tri(diag(q + 1L), diag = TRUE), arr.ind = TRUE)
  val <- 0; M1 <- 0; M2 <- 0
  pass <- function(E, Wy, Wo, Z1) {
    if (is.null(v0)) val <<- val + sum(Wy * E - Wo * .bg_log1pexp(E))
    if (!deriv) return(invisible())
    mu <- stats::plogis(E)
    M1 <<- M1 + crossprod(Z1, Wy - Wo * mu)                  # (q + 1) x T
    M2 <<- M2 + crossprod(Z1[, pq[, 1L], drop = FALSE] * Z1[, pq[, 2L], drop = FALSE],
                          Wo * mu * (1 - mu))
  }
  if (is.null(G)) {
    pass(.bg_eta_at(ms, k, Z), Wy, Wo, cbind(1, Z))
  } else {
    P   <- nrow(pat$Y0)
    off <- .bg_offset(ms, k, pat)
    for (nb in .bg_node_blocks(P, length(G) %/% P, nrow(D))) {
      rows <- .bg_block_rows(P, nb)
      pr   <- rep(seq_len(P), length(nb))
      g    <- G[rows]
      Z1   <- cbind(1, Z[rows, , drop = FALSE])
      if (xc) Z1 <- cbind(Z1, pat$Xu[pr, , drop = FALSE])
      pass(.bg_block_eta(ms, k, Z, off, P, nb),
           g * pat$Y0[pr, , drop = FALSE], g * pat$O[pr, , drop = FALSE], Z1)
    }
  }
  if (!is.null(v0)) val <- v0
  if (!deriv) return(list(value = val))
  nj <- ncol(prof)
  slot <- matrix(0L, q + 1L, q + 1L)
  slot[pq] <- seq_len(nrow(pq)); slot[pq[, 2:1, drop = FALSE]] <- seq_len(nrow(pq))
  zi <- zix + 1L
  g <- rowSums(t(prof) * M1[zi, , drop = FALSE])
  H <- matrix(0, nj, nj)
  for (j in seq_len(nj)) for (l in seq_len(j))
    H[j, l] <- H[l, j] <- sum(prof[, j] * prof[, l] * M2[slot[zi[j], zi[l]], ])
  list(value = val, g = g, H = H)
}

# The same summaries for units with their own covariates (.bg_units()), on
# shared nodes `Z` (Q x q) with posterior weights `G` (P x Q, node weight
# times class weight): the value, and the gradient and curvature in
# (alpha_k, L_k's lower elements, Gamma_k by column). A unit's log-odds at
# occasion t and node q are off_ut + E_qt, so nothing sums over units before
# the logistic function is applied, and each occasion is one P x Q pass.
# Every parameter column is a time profile times one of [1, z] times one of
# [1, x], and never z and x at once, so each pair needs one of three sums of
# the curvature: over z products (Czz), over x products (Cxx), or one of each
# (Cxz), all taken with matrix products.
.bg_unit_derivs <- function(ms, k, Z, G, pat, deriv = TRUE, v0 = NULL) {
  E   <- .bg_eta_at(ms, k, Z)
  off <- .bg_offset(ms, k, pat)
  Tn  <- ncol(E); q <- ncol(Z); m <- ncol(pat$Xu)
  val <- 0
  if (deriv) {
    Z1 <- cbind(1, Z); X1 <- cbind(1, pat$Xu)
    zpq <- which(upper.tri(diag(q + 1L), diag = TRUE), arr.ind = TRUE)
    xpq <- which(upper.tri(diag(m + 1L), diag = TRUE), arr.ind = TRUE)
    Zp <- Z1[, zpq[, 1L], drop = FALSE] * Z1[, zpq[, 2L], drop = FALSE]
    Xp <- X1[, xpq[, 1L], drop = FALSE] * X1[, xpq[, 2L], drop = FALSE]
    M1  <- array(0, c(m + 1L, q + 1L, Tn)); Cxz <- M1
    Czz <- matrix(0, nrow(zpq), Tn); Cxx <- matrix(0, nrow(xpq), Tn)
  }
  for (t in seq_len(Tn)) {
    ok <- pat$O[, t] > 0
    if (!any(ok)) next
    eta <- outer(off[ok, t], E[, t], "+")
    Gt  <- G[ok, , drop = FALSE]
    y   <- pat$Y0[ok, t]
    if (is.null(v0))
      val <- val + sum(Gt * stats::plogis((2 * y - 1) * eta, log.p = TRUE))
    if (!deriv) next
    mu <- stats::plogis(eta)
    Rt <- Gt * (y - mu)
    Ct <- Gt * mu * (1 - mu)
    Xo <- X1[ok, , drop = FALSE]
    M1[, , t]  <- crossprod(Xo, Rt %*% Z1)
    Cxz[, , t] <- crossprod(Xo, Ct %*% Z1)
    Czz[, t]   <- crossprod(Zp, colSums(Ct))
    Cxx[, t]   <- crossprod(Xp[ok, , drop = FALSE], rowSums(Ct))
  }
  if (!is.null(v0)) val <- v0
  if (!deriv) return(list(value = val))
  D  <- ms$design; Lr <- D[, ms$r_cols, drop = FALSE]
  li <- ms$chol_index; p <- ncol(D); nl <- nrow(li)
  prof <- cbind(D, Lr[, li[, 1L], drop = FALSE], D[, rep(seq_len(p), m), drop = FALSE])
  zi <- c(rep(0L, p), li[, 2L], rep(0L, p * m)) + 1L
  xi <- c(rep(0L, p + nl), rep(seq_len(m), each = p)) + 1L
  zslot <- matrix(0L, q + 1L, q + 1L)
  zslot[zpq] <- seq_len(nrow(zpq)); zslot[zpq[, 2:1, drop = FALSE]] <- seq_len(nrow(zpq))
  xslot <- matrix(0L, m + 1L, m + 1L)
  xslot[xpq] <- seq_len(nrow(xpq)); xslot[xpq[, 2:1, drop = FALSE]] <- seq_len(nrow(xpq))
  nj <- ncol(prof)
  g <- vapply(seq_len(nj), function(j) sum(prof[, j] * M1[xi[j], zi[j], ]), 0)
  H <- matrix(0, nj, nj)
  for (j in seq_len(nj)) for (l in seq_len(j)) {
    s <- if (xi[j] == 1L && xi[l] == 1L) Czz[zslot[zi[j], zi[l]], ]
         else if (zi[j] == 1L && zi[l] == 1L) Cxx[xslot[xi[j], xi[l]], ]
         else if (xi[j] > 1L) Cxz[xi[j], zi[l], ]
         else Cxz[xi[l], zi[j], ]
    H[j, l] <- H[l, j] <- sum(prof[, j] * prof[, l] * s)
  }
  list(value = val, g = g, H = H)
}

# The objective over all classes in (alpha, v), with each class's cells
# (`cells[[k]]`: nodes Z and weights Wy, Wo) and the prior's pseudo-rows `pr`
# (.lcga_prior_rows()) on each class's trajectory; with `deriv`, the gradient
# and curvature, exact in (alpha, L) and carried to v through the map's
# Jacobian (Gauss-Newton where the map is not linear).
.bg_q <- function(ms, cells, pr, deriv = FALSE, pat = NULL, at_cells = FALSE) {
  K  <- ms$n_components; p <- ncol(ms$design)
  nl <- nrow(ms$chol_index); nv <- length(ms$parameters$psi_par)
  ng <- length(.bg_gamma_par(ms)); nt <- K * p + ng + nv
  mp <- if (deriv) .bg_psi_map(ms, ms$parameters$psi_par)
  val <- 0
  if (deriv) { g <- numeric(nt); H <- matrix(0, nt, nt) }
  for (k in seq_len(K)) {
    a  <- ms$parameters$coefs[k, ]
    ck <- cells[[k]]
    # `at_cells`: these are the parameters the cells were built at, so the
    # value kept with them holds.
    d  <- if (isTRUE(ck$unit)) .bg_unit_derivs(ms, k, ck$Z, ck$G, pat, deriv,
                                               if (at_cells) ck$v0)
          else .bg_cell_derivs(ms, k, ck$Z, ck$Wy, ck$Wo, deriv, pat, ck$G,
                               if (at_cells) ck$v0)
    vp <- .bg_var_prior(ms, ms$parameters$chol[[k]], deriv, k = k)
    val <- val + d$value + vp$value
    ep <- if (length(pr$y)) as.vector(pr$D %*% a)
    if (length(pr$y)) val <- val + sum(pr$w * (pr$y * ep - .bg_log1pexp(ep)))
    if (!deriv) next
    gk <- d$g; Hk <- d$H
    ia <- seq_len(p); il <- p + seq_len(nl)
    if (!is.null(vp$g)) {
      gk[il] <- gk[il] + vp$g
      Hk[il, il] <- Hk[il, il] + vp$H
    }
    if (length(pr$y)) {
      m <- stats::plogis(ep)
      gk[ia] <- gk[ia] + crossprod(pr$D, pr$w * (pr$y - m))
      Hk[ia, ia] <- Hk[ia, ia] + crossprod(pr$D, pr$w * m * (1 - m) * pr$D)
    }
    J  <- mp$J[[k]]
    # coefs is packed by column (as.vector()), so class k's coefficient j is
    # coordinate (j - 1) K + k. The regressions follow, then v; a shared
    # regression's coordinates collect every class's contribution.
    ak <- (ia - 1L) * K + k; iv <- K * p + ng + seq_len(nv)
    g[ak] <- gk[ia]
    g[iv] <- g[iv] + crossprod(J, gk[il])
    H[ak, ak] <- Hk[ia, ia]
    H[ak, iv] <- Hk[ia, il, drop = FALSE] %*% J
    H[iv, ak] <- t(H[ak, iv])
    H[iv, iv] <- H[iv, iv] + crossprod(J, Hk[il, il, drop = FALSE] %*% J)
    if (ng) {
      ig <- p + nl + seq_len(length(gk) - p - nl)
      gg <- K * p + .bg_gamma_index(ms, k)
      g[gg] <- g[gg] + gk[ig]
      H[gg, gg] <- H[gg, gg] + Hk[ig, ig]
      H[ak, gg] <- H[ak, gg] + Hk[ia, ig]
      H[gg, ak] <- t(H[ak, gg])
      Hgv <- Hk[ig, il, drop = FALSE] %*% J
      H[gg, iv] <- H[gg, iv] + Hgv
      H[iv, gg] <- t(H[gg, iv])
    }
  }
  if (!deriv) return(val)
  list(value = val, g = g, H = H)
}

# Each pattern's posterior mean and covariance of z in one class, from its
# node weights `Hp` (P x Q) at nodes `Z`: the centres the next E-step's rule
# is built on, with S the lower Cholesky factor of the covariance, flattened
# by column. The covariance is that of z given the answers, whose prior is the
# identity, so it is positive definite away from rounding; a pattern where it
# is not keeps the standard scale.
.bg_centres <- function(Hp, Z, q) {
  P <- nrow(Hp); Q <- ncol(Hp); pr <- rep(seq_len(P), Q)
  h <- as.vector(Hp)
  m <- vapply(seq_len(q), function(a) rowsum(h * Z[, a], pr, reorder = TRUE)[, 1L],
              numeric(P))
  m <- matrix(m, P, q)
  S <- matrix(as.vector(diag(q)), P, q * q, byrow = TRUE)
  # One or two random effects: the factor in closed form, every pattern at
  # once (with growth covariates there is one per case).
  if (q <= 2L) {
    mom <- function(a, b) rowsum(h * Z[, a] * Z[, b], pr, reorder = TRUE)[, 1L] -
      m[, a] * m[, b]
    c11 <- mom(1L, 1L)
    if (q == 1L) {
      ok <- is.finite(c11) & c11 > 1e-12
      S[ok, 1L] <- sqrt(c11[ok])
      return(list(m = m, S = S))
    }
    c21 <- mom(2L, 1L); c22 <- mom(2L, 2L)
    l11 <- sqrt(pmax(c11, 0)); l21 <- c21 / l11
    l22 <- sqrt(pmax(c22 - l21^2, 0))
    ok <- is.finite(l11 + l21 + l22) & l11 > 1e-6 & l22 > 1e-6
    S[ok, ] <- cbind(l11, l21, 0, l22)[ok, , drop = FALSE]
    return(list(m = m, S = S))
  }
  for (i in seq_len(P)) {
    w  <- h[pr == i]; zi <- Z[pr == i, , drop = FALSE]
    Ci <- crossprod(zi, w * zi) - tcrossprod(m[i, ])
    ch <- tryCatch(t(chol((Ci + t(Ci)) / 2)), error = function(e) NULL)
    if (!is.null(ch) && all(is.finite(ch)) && min(diag(ch)) > 1e-6)
      S[i, ] <- as.vector(ch)
  }
  list(m = m, S = S)
}

#' @exportS3Method
m_step.binary_growth <- function(model_state, X, resp, weights = NULL, ...) {
  if (!is.null(weights)) resp <- sweep(resp, 1, weights, "*")
  ms  <- model_state
  K   <- ms$n_components; p <- ncol(ms$design); q <- length(ms$r_cols)
  # The edge holds whatever brought the state here, an accelerated step
  # (.em_squarem()) included, not only this M-step's own moves.
  ms$parameters$coefs <- .bg_clamp(ms, ms$parameters$coefs)
  pat <- .bg_units(ms, X)
  P   <- nrow(pat$Y0)
  R   <- rowsum(resp, pat$idx, reorder = TRUE)   # P x K, patterns in order
  pr  <- .lcga_prior_rows(ms, .lcga_marginal(X, weights))

  # The posterior over each class's nodes, at the parameters (and the centres)
  # the E-step used; the nodes stay where they are for the whole M-step.
  cells <- vector("list", K)
  adapt <- list(key = pat$key, m = vector("list", K), S = vector("list", K))
  cls <- .bg_class_lps(ms, pat)
  for (k in seq_len(K)) {
    cl <- cls[[k]]
    Hp <- cl$H                                            # P x Q
    # Shared nodes: each node's cells summed over the patterns first.
    cells[[k]] <- if (!is.null(cl$off) && cl$fixed) {
      # Units with their own covariates keep their own cells. The objective
      # at these parameters is the E-step's node-wise log-likelihood without
      # the node weights, weighted by G: kept, so the curvature's pass needs
      # no logarithms.
      G <- Hp * R[, k]
      list(Z = cl$Z, G = G, unit = TRUE,
           v0 = sum(G * sweep(cl$lp, 2L, cl$lw)))
    } else if (cl$fixed) {
      G <- Hp * R[, k]
      list(Z = cl$Z, Wy = crossprod(G, pat$Y0), Wo = crossprod(G, pat$O))
    } else {
      # Per-pattern nodes: each cell's weight, the answers joined a block
      # at a time where the cells are summed (.bg_cell_derivs()).
      G <- as.vector(Hp * R[, k])
      list(Z = cl$Z, G = G, v0 = sum(G * as.vector(cl$lp - cl$lw)))
    }
    if (isTRUE(ms$adaptive)) {
      Zc <- if (cl$fixed) ms$nodes[rep(seq_len(nrow(ms$nodes)), each = P), , drop = FALSE]
            else cl$Z
      ce <- .bg_centres(Hp, Zc, q)
      adapt$m[[k]] <- ce$m; adapt$S[[k]] <- ce$S
    }
  }

  # One Newton step with step halving, a generalised EM step: the objective
  # is concave in (alpha, L), and under `variances`, where the map to L bends,
  # halving keeps the step an ascent. Iterating the M-step to its maximum gave
  # the same fits at a third more cost: the acceleration and the finish do the
  # rest (RECORDS.md, "Part 54 E1 (W11)").
  ng  <- length(.bg_gamma_par(ms))
  get <- function(s) c(as.vector(s$parameters$coefs), .bg_gamma_par(s),
                       s$parameters$psi_par)
  # The trajectory is held inside its edge (.bg_clamp()): a class whose
  # curve is close to a step would otherwise be walked off towards infinity
  # by EM itself.
  put <- function(s, th) {
    s$parameters$coefs[] <- .bg_clamp(s, matrix(th[seq_len(K * p)], K))
    s <- .bg_set_gamma(s, th[K * p + seq_len(ng)])
    .bg_set_psi(s, th[-seq_len(K * p + ng)])
  }
  cur <- .bg_q(ms, cells, pr, deriv = TRUE, pat = pat, at_cells = TRUE)
  n_newton <- 1L
  for (it in seq_len(n_newton)) {
    step <- tryCatch(solve(cur$H + diag(1e-8, nrow(cur$H)), cur$g),
                     error = function(e) NULL)
    if (is.null(step) || !all(is.finite(step))) break
    th <- get(ms); s <- 1; moved <- FALSE
    repeat {
      cand <- put(ms, th + s * step)
      f1 <- .bg_q(cand, cells, pr, pat = pat)
      if (is.finite(f1) && f1 >= cur$value - 1e-12) { moved <- TRUE; break }
      s <- s / 2
      if (s < 1e-6) break
    }
    if (!moved) break
    ms  <- cand
    if (max(abs(s * step)) < 1e-8 || it == n_newton) break
    cur <- .bg_q(ms, cells, pr, deriv = TRUE, pat = pat)
  }
  # The next E-step builds its rule on the posterior just used, or on the
  # new parameters' principal axes.
  if (isTRUE(ms$adaptive)) ms$node_centres <- adapt
  ms$node_rule <- NULL
  ms
}

# The class trajectory on the probability scale, K x T: at the class mean of
# the growth factors (the default) and averaged over the random effects
# (`marginal`, the proportion of the class expected to answer 1), on the
# standard nodes, since this average belongs to no response pattern.
#
# With growth covariates both are taken at the covariates' sample means, the
# class's curve for a case at the centre of the data.
.bg_fitted <- function(mm, marginal = FALSE) {
  K <- mm$n_components
  if (!is.null(mm$xmat)) {
    xb <- colMeans(mm$xmat)
    for (k in seq_len(K))
      mm$parameters$coefs[k, ] <- mm$parameters$coefs[k, ] +
        as.vector(mm$parameters$gamma[[k]] %*% xb)
  }
  if (!marginal)
    return(t(stats::plogis(mm$design %*% t(mm$parameters$coefs))))
  t(vapply(seq_len(K), function(k) {
    nd <- .bg_std_nodes(mm, k)
    as.vector(crossprod(stats::plogis(.bg_eta_at(mm, k, nd$Z)), exp(nd$lw)))
  }, numeric(nrow(mm$design))))
}

# ------------------------------------------------------------------------------
# Packing for the finish and the standard errors (R/qn_pack.R)
# ------------------------------------------------------------------------------

# Each class's log-odds at the edge's anchors (.bg_anchor()), then the
# covariance's free vector `v`. The reported growth means, and Psi, are
# carried to by the delta method. The nodes' centres are not parameters: they
# stay where EM left them, and the principal-axis rule stays the one built at
# the point the finish starts from (.qn_unpack_binary_growth()), which makes
# the finish's objective one fixed rule and its scores exact for it.
#
# The trajectory is packed by its log-odds rather than its coefficients so
# that the finish holds a class at the edge EM holds it at, occasion by
# occasion: a class whose curve is close to a step is held at the occasion
# where it reaches the edge, and moves freely at the one where it does not.
# Tagged `logodds`, the finish takes such a class along its climb towards the
# edge (.qn_wall_hit(), R/qn_finish.R), which EM makes at a crawl.
.qn_pack_binary_growth <- function(ms) {
  em <- ms$edge_map %||% .bg_anchor(ms$design)
  gp <- .bg_gamma_par(ms)
  .qn_join(c(list(.qn_part(ms$parameters$coefs %*% t(em$A), "logodds")),
             if (length(gp)) list(.qn_part(gp, "free")),
             list(.qn_part(ms$parameters$psi_par, "free"))))
}

# Each case's score in that packed order, for the finish's analytic route
# (R/qn_scores.R): by Fisher's identity, sum_k r_ik times the node-posterior
# average of "observed minus expected" times the cell design, per pattern, with
# L_k's columns carried to v through the map's Jacobian.
.qn_bg_scores <- function(ms, X, R) {
  K   <- ms$n_components; p <- ncol(ms$design)
  pat <- .bg_units(ms, X); P <- nrow(pat$Y0)
  D   <- ms$design; Lr <- D[, ms$r_cols, drop = FALSE]
  li  <- ms$chol_index; nl <- nrow(li); nv <- length(ms$parameters$psi_par)
  ng  <- length(.bg_gamma_par(ms)); m <- if (ng) ncol(ms$xmat) else 0L
  prof <- cbind(D, Lr[, li[, 1L], drop = FALSE])
  zix  <- c(rep(0L, p), li[, 2L])
  mp  <- .bg_psi_map(ms, ms$parameters$psi_par)
  em  <- ms$edge_map %||% .bg_anchor(D)
  S   <- matrix(0, nrow(X), K * p + ng + nv)
  cls <- .bg_class_lps(ms, pat)
  for (k in seq_len(K)) {
    cl <- cls[[k]]
    Hm <- cl$H                                            # P x Q
    unit <- !is.null(cl$off) && cl$fixed
    mu <- if (!unit && cl$fixed) stats::plogis(cl$E)
    Sp <- if (unit) {
      # Units with their own offsets: occasion by occasion, sum_q H_uq
      # [1, z_q] (y_ut - mu_uqt), then times the column's time profile and,
      # for a regression, the unit's covariate.
      Z1 <- cbind(1, cl$Z); X1 <- cbind(1, pat$Xu)
      pr2 <- cbind(prof, D[, rep(seq_len(p), m), drop = FALSE])
      zi2 <- c(zix, rep(0L, p * m)) + 1L
      xi2 <- c(rep(0L, p + nl), rep(seq_len(m), each = p)) + 1L
      out <- matrix(0, P, ncol(pr2))
      for (t in seq_len(nrow(D))) {
        ok <- pat$O[, t] > 0
        if (!any(ok)) next
        mu_t <-stats::plogis(outer(cl$off[ok, t], cl$E[, t], "+"))
        A <- (Hm[ok, , drop = FALSE] * (pat$Y0[ok, t] - mu_t)) %*% Z1
        out[ok, ] <- out[ok, , drop = FALSE] +
          A[, zi2, drop = FALSE] * X1[ok, xi2, drop = FALSE] *
          rep(pr2[t, ], each = sum(ok))
      }
      out
    } else if (cl$fixed) {
      # sum_q H_pq z_q (y_pt - mu_qt), observed cells only.
      vapply(seq_len(p + nl), function(j) {
        z <- if (zix[j] == 0L) rep(1, nrow(cl$Z)) else cl$Z[, zix[j]]
        as.vector((pat$O * (pat$Y0 * as.vector(Hm %*% z) -
                              Hm %*% (z * mu))) %*% prof[, j])
      }, numeric(P))
    } else {
      # Per-pattern nodes, a block of nodes at a time (.bg_node_blocks()).
      Sa <- matrix(0, P, p + nl)
      for (nb in .bg_node_blocks(P, ncol(Hm), nrow(D))) {
        rows <- .bg_block_rows(P, nb)
        pr   <- rep(seq_len(P), length(nb))
        mu   <- stats::plogis(.bg_block_eta(ms, k, cl$Z, cl$off, P, nb))
        Rc   <- as.vector(Hm[, nb]) * pat$O[pr, , drop = FALSE] *
          (pat$Y0[pr, , drop = FALSE] - mu)               # (P nb) x T
        Sa <- Sa + matrix(vapply(seq_len(p + nl), function(j) {
          z <- if (zix[j] == 0L) 1 else cl$Z[rows, zix[j]]
          as.vector(rowsum((z * Rc) %*% prof[, j], pr, reorder = TRUE))
        }, numeric(P)), P)
      }
      # With growth covariates (adaptive nodes), each regression's column is
      # the intercept's or slope's times the unit's covariate.
      if (ng) cbind(matrix(Sa, P), Sa[, rep(seq_len(p), m), drop = FALSE] *
                      pat$Xu[, rep(seq_len(m), each = p), drop = FALSE])
      else Sa
    }
    # The trajectory's columns carried to the anchors' log-odds, alpha = A^-1 eta.
    Sp <- matrix(Sp, P)
    Sp[, seq_len(p)] <- Sp[, seq_len(p), drop = FALSE] %*% em$Ainv
    Sk <- Sp[pat$idx, , drop = FALSE] * R[, k]
    S[, (seq_len(p) - 1L) * K + k] <- Sk[, seq_len(p)]
    iv <- K * p + ng + seq_len(nv)
    S[, iv] <- S[, iv] + Sk[, p + seq_len(nl), drop = FALSE] %*% mp$J[[k]]
    if (ng) {
      gg <- K * p + .bg_gamma_index(ms, k)
      S[, gg] <- S[, gg] + Sk[, p + nl + seq_len(p * m), drop = FALSE]
    }
  }
  S
}

.qn_unpack_binary_growth <- function(ms, par) {
  n  <- length(ms$parameters$coefs)
  ng <- length(.bg_gamma_par(ms))
  em <- ms$edge_map %||% .bg_anchor(ms$design)
  if (isTRUE(ms$principal) && is.null(ms$node_rule)) ms$node_rule <- .bg_rules(ms)
  ms$parameters$coefs[] <- matrix(par[seq_len(n)], ms$n_components) %*% t(em$Ainv)
  ms <- .bg_set_gamma(ms, par[n + seq_len(ng)])
  .bg_set_psi(ms, par[-seq_len(n + ng)])
}

# ------------------------------------------------------------------------------
# fit_gmm(family = "binomial")
# ------------------------------------------------------------------------------

.fit_gmm_binary <- function(prep, n_classes, degree, random_effects, psi,
                            time_scores, n_quadrature, predictors,
                            growth_covariates = NULL,
                            growth_covariates_equal = TRUE, fix = NULL, ...) {
  n_quadrature <- suppressWarnings(as.integer(n_quadrature))
  if (length(n_quadrature) != 1L || is.na(n_quadrature) || n_quadrature < 1L)
    stop("`n_quadrature` must be a single whole number of at least 1.",
         call. = FALSE)
  .lcga_check_outcome(prep$X, "binomial")
  design <- .lcga_design(time_scores, degree)
  r_cols <- switch(random_effects, intercept = 1L,
                   intercept_slope = seq_len(min(2L, ncol(design))),
                   all = seq_len(ncol(design)), integer(0))
  psi_fixed <- .gmm_psi_fixed(fix, colnames(design)[r_cols], n_classes)

  pool <- .bg_start_pool(prep$X, n_classes, design, ...)

  # With growth covariates no two cases share their curve, so each case is
  # integrated on nodes of its own whatever the rule; the rule then costs
  # its node count once per case, and nodes centred on each case's own
  # posterior (the adaptive rule, Pinheiro & Bates, 1995) reach the
  # integral with far fewer of them where the random effects are moderate:
  # a third of `n_quadrature` per random effect (10 at the default) put the
  # log-likelihood of 20,000 cases with growth-factor variances near 1
  # within 0.0004 of its limit, at a fifth of the shared principal-axis
  # rule's cost (RECORDS.md, "0.8-9 row 11.4 graded"). Where a random effect
  # is wide on the logit scale a case's posterior is far from normal (five
  # answers of 0 say only that the intercept is low), and the adaptive rule
  # needs as many nodes as the shared one: with an intercept variance of 10
  # it was 0.23 off at 10 nodes and needed 30. So the search runs on the
  # adaptive rule, and when its winner disagrees with the shared rule at
  # `n_quadrature` (.bg_quadrature_check()) by more than the check's
  # tolerance, the winner is continued on the shared rule, which then has
  # the last word; the continuation starts next to its maximum.
  adaptive <- !is.null(growth_covariates) && n_quadrature > 1L
  run <- function(adaptive, refine = NULL, nodes = NULL) {
    dots <- list(...)
    if (!is.null(refine)) { dots$n_init <- NULL; dots$refine_from <- refine }
    do.call(fit_mixture, c(list(
      indicators     = prep$X,
      n_classes      = n_classes,
      measurement    = "binary_growth",
      predictors     = predictors,
      design         = design,
      random_effects = random_effects,
      psi            = psi,
      n_quadrature   = if (adaptive) nodes else n_quadrature,
      adaptive       = adaptive,
      start_pool     = if (is.null(refine)) pool,
      growth_covariates       = growth_covariates,
      growth_covariates_equal = growth_covariates_equal,
      psi_fixed      = psi_fixed), dots))
  }
  # A continuation keeps the search's record (its starts and how many reached
  # the winner): it ran one start itself.
  carry <- function(fit, search) {
    keep <- c("start_lls", "n_starts", "n_replicated", "n_requested",
              "kdel_ll", "kdel_best", "kdel_disagrees")
    for (nm in keep) {
      if (!is.null(search[[nm]])) fit[[nm]] <- search[[nm]]
      if (!is.null(search$metrics[[nm]])) fit$metrics[[nm]] <- search$metrics[[nm]]
    }
    fit
  }
  # The starts are compared on a coarser adaptive rule, seven tenths of the
  # nodes per random effect (7 at the default), and only the winner is
  # continued on the full one. Each start costs the same number of EM
  # iterations on either rule, and on 20,000 cases a start took 421 s at 7
  # nodes against about 1,400 s at 10, while the 7-node log-likelihood sat
  # within 0.007 of the limit, a hundredth of the gap between distinct
  # maxima there; the continuation then needs a few iterations (RECORDS.md,
  # "0.8-9 row 11.4: the search on a coarser rule").
  nq_polish <- max(5L, as.integer(ceiling(n_quadrature / 3)))
  nq_search <- max(5L, as.integer(ceiling(0.7 * nq_polish)))
  if (adaptive && nq_search < nq_polish) {
    search <- run(TRUE, nodes = nq_search)
    fit <- carry(run(TRUE, refine = search, nodes = nq_polish), search)
    fit$adaptive_search <- list(nodes = nq_search,
                                log_likelihood = as.numeric(search$metrics$ll))
  } else fit <- run(adaptive, nodes = nq_polish)
  if (adaptive) {
    qa <- .bg_quadrature_check(fit, shared = n_quadrature)
    if (!is.null(qa) && is.finite(qa$difference) &&
        abs(qa$difference) > .bg_quadrature_tol) {
      search <- fit
      fit <- carry(run(FALSE, refine = search), search)
      fit$adaptive_search <- c(search$adaptive_search,
                               list(polished_log_likelihood = as.numeric(search$metrics$ll),
                                    rule_difference = qa$difference))
    }
  }

  mm <- fit$mm
  gx <- mm$xmat
  fit$growth <- list(
    model          = "gmm",
    family         = "binomial",
    degree         = degree,
    random_effects = random_effects,
    time_scores    = time_scores,
    time_labels    = prep$time_labels,
    design         = design,
    factor_names   = colnames(design),
    means          = mm$parameters$coefs,
    coefficients   = if (is.null(gx)) NULL else
      .gmm_name_coefficients(mm, colnames(growth_covariates)),
    covariate_names = colnames(growth_covariates),
    covariate_equal = !is.null(gx) && isTRUE(mm$gamma_equal),
    covariate_means = if (is.null(gx)) NULL else colMeans(gx),
    fix            = .gmm_fix_table(mm),
    fitted         = .bg_fitted(mm, marginal = TRUE),
    fitted_at_mean = .bg_fitted(mm),
    psi            = mm$parameters$psi[seq_len(if (mm$psi_equal) 1L else
                                                 n_classes)],
    psi_equal      = mm$psi_equal,
    psi_type       = mm$psi_type,
    random_names   = colnames(design)[mm$r_cols],
    n_quadrature   = n_quadrature,
    wave_missing   = prep$wave_missing
  )
  fit$growth$psi_edge <- .bg_psi_edge(mm)
  fit$growth$quadrature_check <- .bg_quadrature_check(fit)
  qc <- fit$growth$quadrature_check
  if (!is.null(qc) && is.finite(qc$difference) &&
      abs(qc$difference) > .bg_quadrature_tol)
    warning(sprintf(paste0(
      "The log-likelihood moves by %.3f when the random effects are ",
      "integrated on a finer rule, so at this solution the integral is not ",
      "accurate enough to compare models on (a random effect with a ",
      "variance of %.1f on the logit scale is wide for the rule). Refit with ",
      "n_quadrature = %d or more."),
      qc$difference, qc$max_variance,
      if (isTRUE(mm$adaptive)) n_quadrature + 15L else qc$nodes),
      call. = FALSE)
  .check_replication(fit)
  class(fit) <- c("gmm", class(fit))
  fit
}

# Classes whose growth factors vary along fewer directions than there are
# random effects: a variance at zero, or two factors correlated at +-1. Psi
# is estimated through its Cholesky factor, so it cannot leave its range,
# but it can reach the edge, and with answers of 0 and 1 it often does: a
# slope's spread is weakly identified by five binary answers, and on a
# simulated set whose true correlation was -0.24 the maximum sat at -1.000.
# Such a point is a valid maximum, so it is a note in the printout
# (.print_gmm_boundary_note()), not a warning; it tells a user comparing
# models that a smaller one (the variance dropped or held at zero) may
# describe the class as well. Factors fixed at a zero variance are not
# judged.
.bg_psi_edge <- function(mm, tol = 1e-6) {
  q <- length(mm$r_cols)
  if (!q) return(character(0))
  nm   <- colnames(mm$design)[mm$r_cols] %||% paste0("factor ", seq_len(q))
  rows <- if (isTRUE(mm$psi_equal)) 1L else length(mm$parameters$psi)
  out  <- character(0)
  for (k in seq_len(rows)) {
    P   <- mm$parameters$psi[[k]]
    F   <- if (is.null(mm$psi_fixed)) NULL else mm$psi_fixed[[k]]
    act <- seq_len(q)
    if (!is.null(F)) act <- act[!(is.finite(diag(F)) & diag(F) == 0)]
    if (is.null(P) || !length(act)) next
    P  <- P[act, act, drop = FALSE]; nk <- nm[act]
    ev <- eigen(P, symmetric = TRUE, only.values = TRUE)$values
    if (min(ev) > tol * max(1, max(ev))) next
    where <- if (rows == 1L) "the growth factors" else
      sprintf("class %d's growth factors", k)
    d <- diag(P)
    detail <- if (min(d) <= tol * max(1, max(d)))
      sprintf("the %s variance is %.2g", nk[which.min(d)], min(d))
    else if (length(act) == 2L)
      sprintf("the %s-%s correlation is %.3f", nk[1L], nk[2L],
              P[1L, 2L] / sqrt(P[1L, 1L] * P[2L, 2L]))
    else sprintf("smallest eigenvalue %.2g", min(ev))
    out <- c(out, sprintf("%s have no spread in one direction (%s)", where, detail))
  }
  out
}

# The latent class growth model at the same number of classes, whose
# trajectories seed half the starts (init_params.binary_growth()): fitted to
# the same cases with the same weights, priors and seed, on at most 20 starts.
# A fit that continues another (`refine_from`, `start_from`) draws no starts,
# and a search of one start gets none.
.bg_start_pool <- function(X, n_classes, design, ...) {
  a <- list(...)
  n_init <- a$n_init %||% 20L
  if (!is.null(a$refine_from) || !is.null(a$start_from) || n_init < 2L)
    return(NULL)
  a <- a[intersect(names(a), c("random_state", "n_cores", "bayes_constants",
                               "smoothing", "weights", "weight_type"))]
  a$n_init <- min(as.integer(n_init), 20L)
  lc <- tryCatch(suppressWarnings(suppressMessages(do.call(fit_mixture, c(list(
    indicators = X, n_classes = n_classes, measurement = "lcga",
    design = design, family = "binomial"), a)))), error = function(e) NULL)
  if (is.null(lc)) NULL else list(lc$mm$parameters$coefs)
}

# The fitted log-likelihood rescored on the rule of n_quadrature + 10 (10
# more nodes per random effect, or a third more along each principal axis), at
# the same parameters. The difference is what the rule's error is worth at
# this solution; NULL for one node, which is a different model rather than a
# rough integral.
.bg_quadrature_tol <- 0.01
.bg_quadrature_check <- function(fit, shared = NULL) {
  mm <- fit$mm
  if (mm$n_quadrature <= 1L) return(NULL)
  # An adaptive rule is rescored on the shared principal-axis rule (at
  # `shared` nodes, or 40), which has nothing to adapt and so checks the
  # centring as well.
  ad <- isTRUE(mm$adaptive)
  Q2 <- if (!is.null(shared)) as.integer(shared) else
    if (ad) max(40L, mm$n_quadrature + 10L) else mm$n_quadrature + 10L
  fine <- binary_growth_model(mm$n_components, mm$design, mm$random_effects,
                              mm$psi_type, n_quadrature = Q2,
                              principal = ad || isTRUE(mm$principal),
                              growth_covariates = mm$xmat,
                              growth_covariates_equal = mm$gamma_equal,
                              psi_fixed = mm$psi_fixed)
  fine$parameters <- mm$parameters
  ll <- function(m) {
    L <- sweep(log_likelihood(m, fit$data), 2L,
               log(pmax(fit$weights, 1e-300)), "+")
    sum(fit$sample_weights * logsumexp(L, MARGIN = 1))
  }
  # Only the measurement part is rescored, so a one-step model with an
  # outcome or predictors compares like with like.
  list(nodes = Q2, difference = ll(fine) - ll(mm),
       max_variance = max(vapply(mm$parameters$psi, function(P) max(diag(P)), 0)))
}
