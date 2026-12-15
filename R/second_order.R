# ==============================================================================
# Second-order growth mixtures (fit_gmm(second_order = ))
# ==============================================================================
#
# Several outcomes measured at the same occasions, with growth described one
# level up. Within class k
#
#     y   = nu + Lambda1 eta1 + e,           e    ~ N(0, Theta)
#     eta1 = kappa + Gamma eta2 + zeta,      zeta ~ N(0, Psi1)
#     eta2 ~ N(alpha_k, Psi2_k)
#
# so the class is multivariate normal with
#
#     mu_k    = nu + Lambda1 (kappa + Gamma alpha_k)
#     Sigma_k = Lambda1 (Gamma Psi2_k Gamma' + Psi1) Lambda1' + Theta.
#
# Two arrangements are the ones in use (Wickrama, Lee, O'Neal & Lorenz 2022,
# ch. 9; Hancock, Kuo & Lawrence 2001; McArdle 1988):
#
#   "curve_of_factors"  eta1 holds one factor per occasion, measured by the
#                       outcomes at that occasion (the first outcome its
#                       marker: loading 1, intercept 0; every other outcome's
#                       loading and intercept the same at every occasion), and
#                       eta2 is the growth curve of those factors: Gamma is
#                       the polynomial in the time scores, kappa = 0, Psi1 the
#                       occasion-specific residual variances of the factors.
#   "factor_of_curves"  eta1 holds each outcome's own growth factors (Lambda1
#                       the per-outcome polynomial, nu = 0), and eta2 the
#                       growth factors they share: growth factor c of outcome
#                       d loads gamma_d on shared factor c (gamma = 1 for the
#                       first outcome, and one gamma per outcome for all of
#                       its growth factors), with intercepts kappa (0 for the
#                       first outcome) and residual covariances Psi1 among each
#                       outcome's own growth factors.
#
# The model is the structured-normal emission (R/structured_normal.R) with
# design [I | Lambda1], the first-order factors as its random effects and
# Psi_k = Gamma Psi2_k Gamma' + Psi1 as their covariance: the likelihood, the
# E-step, full-information missing data, predict() and simulate() are the
# emission's own. What is new here is the parametrisation: the M-step climbs
# the expected complete-data log-likelihood in the second-order parameters
# (as R/factor_mixture.R climbs it in the loadings), and the packing behind
# the Newton finish and the standard errors is those parameters.
#
# The class moments are products of the parameters' matrices, so their
# derivatives are written out (.sog_jacobians()), and checked against a
# complex step (Squire & Trapp 1998), which needs none written.

.sog_types <- c("curve_of_factors", "factor_of_curves")

# ------------------------------------------------------------------------------
# Specification
# ------------------------------------------------------------------------------

# The specification from fit_gmm()'s arguments. `poly` is the occasions-by-
# growth-factors polynomial (.lcga_design()), J the number of outcomes, the
# rows of the data are occasion-major ((t - 1) J + j). `r2` the second-order
# growth factors that vary within a class, `psi` how their covariance is
# shared ("equal", "variances", "free").
.sog_spec <- function(type, poly, item_names, J, r2, psi) {
  Tn <- nrow(poly); m2 <- ncol(poly); Jt <- J * Tn
  row <- function(t, j) (t - 1L) * J + j
  if (type == "curve_of_factors") {
    m1 <- Tn
    L1f <- matrix(0, Jt, m1); L1p <- matrix(0L, Jt, m1)
    nuf <- numeric(Jt); nup <- integer(Jt)
    for (t in seq_len(Tn)) for (j in seq_len(J)) {
      if (j == 1L) L1f[row(t, j), t] <- 1 else L1p[row(t, j), t] <- j - 1L
      if (j > 1L) nup[row(t, j)] <- j - 1L
    }
    kapf <- numeric(m1); kapp <- integer(m1)
    Gf <- poly; Gp <- matrix(0L, m1, m2)
    p1 <- cbind(seq_len(m1), seq_len(m1))
    f1 <- paste0("F", seq_len(Tn))
    n_lam <- J - 1L; n_nu <- J - 1L; n_kap <- 0L; n_gam <- 0L
  } else {
    m1 <- J * m2
    L1f <- .gmm_design(poly, item_names, J); L1p <- matrix(0L, Jt, m1)
    nuf <- numeric(Jt); nup <- integer(Jt)
    kapf <- numeric(m1); kapp <- integer(m1)
    Gf <- matrix(0, m1, m2); Gp <- matrix(0L, m1, m2)
    for (j in seq_len(J)) for (c in seq_len(m2)) {
      f <- (j - 1L) * m2 + c
      if (j == 1L) Gf[f, c] <- 1 else {
        Gp[f, c] <- j - 1L
        kapp[f] <- (j - 2L) * m2 + c
      }
    }
    # Each outcome's own growth factors covary with each other.
    p1 <- do.call(rbind, lapply(seq_len(J), function(j) {
      ix <- (j - 1L) * m2 + seq_len(m2)
      li <- which(lower.tri(diag(m2), diag = TRUE), arr.ind = TRUE)
      cbind(ix[li[, 1L]], ix[li[, 2L]])
    }))
    f1 <- colnames(L1f)
    n_lam <- 0L; n_nu <- 0L; n_kap <- (J - 1L) * m2; n_gam <- J - 1L
  }
  li2 <- if (length(r2)) {
    li <- which(lower.tri(diag(length(r2)), diag = TRUE), arr.ind = TRUE)
    cbind(r2[li[, 1L]], r2[li[, 2L]])
  } else matrix(0L, 0, 2)
  list(type = type, J = J, Tn = Tn, Jt = Jt, m1 = m1, m2 = m2,
       item_names = item_names, factor1 = f1, factor2 = colnames(poly),
       poly = poly, L1f = L1f, L1p = L1p, nuf = nuf, nup = nup,
       kapf = kapf, kapp = kapp, Gf = Gf, Gp = Gp, p1 = p1, li2 = li2,
       r2 = r2, psi = psi,
       # The residual variances: column r reads slot thp[r] (log standard
       # deviation), or is fixed at the variance thf[r] where thp[r] is 0.
       thp = seq_len(Jt), thf = rep(NA_real_, Jt), n_theta = Jt,
       n = c(lam = n_lam, nu = n_nu, kap = n_kap, gam = n_gam))
}

# ------------------------------------------------------------------------------
# The constraint table on a second-order model
# ------------------------------------------------------------------------------

# fit_gmm(second_order = , constraints = ): rows naming one outcome at one
# occasion (a column of the data) and its intercept, its loading on the
# occasion factor, or its residual variance. The model's own definition puts
# every cell in a default group: an outcome's intercept and loading are one
# parameter at every occasion (the marker's fixed at 0 and 1), each column's
# residual variance its own. A row with `label` moves its cell out of that
# group and into the label's, so one labelled row frees a cell, and rows
# sharing a label hold their cells equal; a row with `value` fixes the cell.
# A label states which cells share one parameter, nothing more. Wickrama et
# al. (2022, ch. 9) free the first occasion's intercept of one outcome from
# the others (partial scalar invariance) and hold three residual variances
# equal in their modified model; both are rows here. Every one of these
# parameters is shared by the classes, so a row names no class.
.sog_constraint_params <- c("intercept", "loading", "variance")

.sog_constraints <- function(sp, cons, columns) {
  if (!is.data.frame(cons))
    stop(paste0("`constraints` must be a data frame with one row per ",
                "constrained cell: columns `parameter` (\"intercept\", ",
                "\"loading\" or \"variance\"), `item` (a column of the data, ",
                "such as \"ANX@T1\"), and `value` (a fixed number) or `label` ",
                "(rows sharing a label are held equal)."), call. = FALSE)
  fc <- identical(sp$type, "factor_of_curves")
  miss <- setdiff(c("parameter", "item"), names(cons))
  if (length(miss))
    stop(sprintf("`constraints` needs the column%s %s.",
                 if (length(miss) > 1L) "s" else "",
                 paste(sQuote(miss, FALSE), collapse = " and ")), call. = FALSE)
  n <- nrow(cons)
  val <- if ("value" %in% names(cons)) suppressWarnings(as.numeric(cons$value))
         else rep(NA_real_, n)
  lab <- if ("label" %in% names(cons)) as.character(cons$label) else rep(NA_character_, n)
  lab[!is.na(lab) & !nzchar(trimws(lab))] <- NA_character_
  if ("class" %in% names(cons) && any(!is.na(cons$class) &
                                     !as.character(cons$class) %in% c("all", "")))
    stop(paste0("The intercepts, loadings and residual variances of a ",
                "second-order model are shared by every class, so a row of ",
                "`constraints` names no class; leave `class` out or NA."),
         call. = FALSE)
  par <- as.character(cons$parameter)
  ok <- if (fc) c("variance", "factor_covariance") else .sog_constraint_params
  bad <- unique(par[!par %in% ok])
  if (length(bad))
    stop(sprintf(paste0("`constraints` names the parameter %s; on a %s a row ",
                        "is %s."),
                 paste(sQuote(bad, FALSE), collapse = ", "),
                 if (fc) "factor of curves" else "curve of factors",
                 if (fc) paste0("\"variance\" (a column's residual variance) ",
                                "or \"factor_covariance\" (an outcome's own ",
                                "growth factors' residual covariance, fixed at 0)")
                 else "\"intercept\", \"loading\" or \"variance\" (the residual variance)"),
         call. = FALSE)
  # On a factor of curves a "factor_covariance" row names an outcome, and
  # fixes the residual covariance among that outcome's own growth factors at
  # zero (they then covary only through the shared second-order factors).
  fcov <- par == "factor_covariance"
  if (any(fcov)) {
    o <- match(as.character(cons$item[fcov]), sp$item_names)
    if (anyNA(o))
      stop(sprintf(paste0("A \"factor_covariance\" row names an outcome (%s), ",
                          "not %s."), paste(sp$item_names, collapse = ", "),
                   sQuote(cons$item[fcov][is.na(o)][1L], FALSE)), call. = FALSE)
    if (any(is.na(val[fcov]) | val[fcov] != 0) || any(!is.na(lab[fcov])))
      stop(paste0("A \"factor_covariance\" row fixes the covariance at ",
                  "`value = 0`; it takes no other value and no `label`."),
           call. = FALSE)
    if (anyDuplicated(o))
      stop("`constraints` names an outcome's factor covariance more than once.",
           call. = FALSE)
    own <- (sp$p1[, 1L] - 1L) %/% sp$m2 + 1L
    sp$p1 <- sp$p1[sp$p1[, 1L] == sp$p1[, 2L] | !own %in% o, , drop = FALSE]
  }
  r <- match(as.character(cons$item), columns)
  r[fcov] <- 0L
  if (anyNA(r))
    stop(sprintf(paste0("`constraints` names %s, which is not a column of the ",
                        "data; a row names one outcome at one occasion, as ",
                        "%s."),
                 paste(sQuote(unique(cons$item[is.na(r)]), FALSE), collapse = ", "),
                 paste(utils::head(columns, 3L), collapse = ", ")), call. = FALSE)
  both <- !is.na(val) & !is.na(lab); none <- is.na(val) & is.na(lab)
  if (any(both | none))
    stop(paste0("Each row of `constraints` takes either a `value` (fixed) or a ",
                "`label` (held equal to the rows sharing it), not both or ",
                "neither."), call. = FALSE)
  key <- paste(par, ifelse(fcov, as.character(cons$item), r))
  if (anyDuplicated(key))
    stop(sprintf("`constraints` names %s more than once.",
                 paste(par[duplicated(key)][1L], cons$item[duplicated(key)][1L])),
         call. = FALSE)
  for (l in unique(lab[!is.na(lab)]))
    if (length(unique(par[lab %in% l])) > 1L)
      stop(sprintf(paste0("The label %s joins an %s with a different kind of ",
                          "parameter; a label holds equal cells of one kind."),
                   sQuote(l, FALSE), par[lab %in% l][1L]), call. = FALSE)
  if (any(par == "variance" & !is.na(val) & val < 0))
    stop("A residual variance in `constraints` is fixed at zero or above.",
         call. = FALSE)
  J <- sp$J
  occ <- (seq_len(sp$Jt) - 1L) %/% J + 1L
  # The cells of one kind: their slot (0 fixed), fixed value, and the
  # user's rows applied, then the slots renumbered in cell order (so a table
  # that only restates the defaults leaves the parameter vector as it was).
  regroup <- function(slot, fixed, kind) {
    keys <- ifelse(slot > 0L, paste0("d", slot), NA_character_)
    i <- which(par == kind)
    keys[r[i]] <- ifelse(is.na(lab[i]), NA_character_, paste0("u", lab[i]))
    fixed[r[i][!is.na(val[i])]] <- val[i][!is.na(val[i])]
    u <- unique(keys[!is.na(keys)])
    list(slot = ifelse(is.na(keys), 0L, match(keys, u)), fixed = fixed, n = length(u))
  }
  if (!fc) {
    nu <- regroup(sp$nup, sp$nuf, "intercept")
    sp$nup <- as.integer(nu$slot); sp$nuf <- ifelse(sp$nup > 0L, 0, nu$fixed)
    ix <- cbind(seq_len(sp$Jt), occ)
    la <- regroup(sp$L1p[ix], sp$L1f[ix], "loading")
    sp$L1p[ix] <- as.integer(la$slot); sp$L1f[ix] <- ifelse(la$slot > 0L, 0, la$fixed)
    sp$n[["nu"]] <- nu$n; sp$n[["lam"]] <- la$n
  }
  th <- regroup(sp$thp, sp$thf, "variance")
  sp$thp <- as.integer(th$slot); sp$thf <- ifelse(th$slot > 0L, NA_real_, th$fixed)
  sp$n_theta <- th$n
  sp$constraints <- data.frame(parameter = par,
                               item = ifelse(fcov, as.character(cons$item), columns[pmax(r, 1L)]),
                               value = val, label = lab, stringsAsFactors = FALSE)
  sp
}

# Where each block of the parameter vector sits, for K classes: the shared
# loadings, intercepts, factor intercepts and second-order loadings, the class
# growth means (class by class), Psi2's slots (shared or by class as `psi`
# says), Psi1's slots, the residual log standard deviations and the free
# residual covariances (`P` of them).
.sog_layout <- function(sp, K, P) {
  n2 <- nrow(sp$li2)
  dg <- if (n2) sp$li2[, 1L] == sp$li2[, 2L] else logical(0)
  by_class <- switch(sp$psi, equal = rep(FALSE, n2), free = rep(TRUE, n2),
                     variances = dg)
  ps2 <- matrix(0L, K, n2); at <- 0L
  for (s in seq_len(n2)) {
    if (by_class[s]) { ps2[, s] <- at + seq_len(K); at <- at + K }
    else { ps2[, s] <- at + 1L; at <- at + 1L }
  }
  sz <- c(sp$n, alpha = K * sp$m2, psi2 = at, psi1 = nrow(sp$p1),
          theta = sp$n_theta %||% sp$Jt, cov = P)
  off <- c(0L, cumsum(sz))[seq_along(sz)]
  names(off) <- names(sz)
  list(size = sz, off = off, ps2 = ps2, n = sum(sz),
       kind = rep(c("free", if (isTRUE(sp$theta_nat)) "variance" else "scale", "free"),
                  c(sum(sz) - sz[["theta"]] - P, sz[["theta"]], P)))
}

# The residual variances are climbed as log standard deviations, which keeps
# them positive, until one of them comes within `.sog_theta_edge` of the
# variance of its column. From then on the fit carries them as variances
# (`theta_nat`), free of sign: the likelihood needs only every class's
# covariance of the outcomes positive definite, and its maximum can put a
# residual variance a little below zero (a Heywood case). Every line search
# already refuses a point where some class's covariance (or a pattern of
# observed columns' block of it) is not positive definite, so that is the
# only limit left. A fit whose residual variances stay away from zero never
# switches and moves exactly as before.
.sog_theta_edge <- 0.01
.sog_to_natural <- function(ms, X) {
  sp <- ms$sog
  if (isTRUE(sp$theta_nat) || is.null(ms$parameters$theta)) return(ms)
  th <- ms$parameters$theta[1L, ]
  free <- if (is.null(sp$thp)) rep(TRUE, sp$Jt) else sp$thp > 0L
  if (!any(free)) return(ms)
  vv <- apply(X[, seq_len(sp$Jt), drop = FALSE], 2, stats::var, na.rm = TRUE)
  vv[!is.finite(vv) | vv <= 0] <- 1
  if (!any(th[free] < .sog_theta_edge * vv[free])) return(ms)
  lay <- .sog_lay(ms)
  u <- .sog_get(ms, lay)
  i <- lay$off[["theta"]] + seq_len(lay$size[["theta"]])
  u[i] <- exp(2 * u[i])
  ms$sog$theta_nat <- TRUE
  .sog_set(ms, u, .sog_lay(ms))
}

# The model's matrices at `u` (real or complex): nu, Lambda1, kappa, Gamma,
# Psi1, Theta, and each class's alpha and Psi2.
.sog_parts <- function(sp, lay, u, K, pairs) {
  z <- u[1L] * 0
  g <- function(b) u[lay$off[[b]] + seq_len(lay$size[[b]])]
  ul <- g("lam"); un <- g("nu"); uk <- g("kap"); ug <- g("gam")
  L1 <- sp$L1f + z; ix <- sp$L1p > 0L; L1[ix] <- ul[sp$L1p[ix]]
  nu <- sp$nuf + z; ix <- sp$nup > 0L; nu[ix] <- un[sp$nup[ix]]
  ka <- sp$kapf + z; ix <- sp$kapp > 0L; ka[ix] <- uk[sp$kapp[ix]]
  G  <- sp$Gf + z; ix <- sp$Gp > 0L; G[ix] <- ug[sp$Gp[ix]]
  P1 <- matrix(z, sp$m1, sp$m1)
  v1 <- g("psi1")
  P1[sp$p1] <- v1; P1[sp$p1[, 2:1, drop = FALSE]] <- v1
  tv <- if (isTRUE(sp$theta_nat)) g("theta") else exp(2 * g("theta"))
  if (is.null(sp$thp)) Th <- diag(tv, sp$Jt) + z
  else {
    tc <- rep(z, sp$Jt); ix <- sp$thp > 0L
    tc[ix] <- tv[sp$thp[ix]]; tc[!ix] <- sp$thf[!ix]
    Th <- diag(tc, sp$Jt) + z
  }
  if (!is.null(pairs) && nrow(pairs)) {
    cv <- g("cov"); Th[pairs] <- cv; Th[pairs[, 2:1, drop = FALSE]] <- cv
  }
  A  <- matrix(g("alpha"), K, sp$m2, byrow = TRUE)
  v2 <- u[lay$off[["psi2"]] + seq_len(lay$size[["psi2"]])]
  P2 <- lapply(seq_len(K), function(k) {
    M <- matrix(z, sp$m2, sp$m2)
    if (nrow(sp$li2)) {
      M[sp$li2] <- v2[lay$ps2[k, ]]
      M[sp$li2[, 2:1, drop = FALSE]] <- v2[lay$ps2[k, ]]
    }
    M
  })
  list(nu = nu, L1 = L1, kappa = ka, G = G, P1 = P1, Th = Th, A = A, P2 = P2)
}

# Each class's mean and covariance from the parts.
.sog_moments <- function(pt, k) {
  m   <- pt$kappa + as.vector(pt$G %*% pt$A[k, ])
  Phi <- pt$G %*% pt$P2[[k]] %*% t(pt$G) + pt$P1
  list(mu = pt$nu + as.vector(pt$L1 %*% m), m = m, Phi = Phi,
       Sig = pt$L1 %*% Phi %*% t(pt$L1) + pt$Th)
}

# ------------------------------------------------------------------------------
# The emission state
# ------------------------------------------------------------------------------

# Attach the specification to a freshly built emission (structured_normal_model()).
.sog_state <- function(state, sog_spec) {
  sp <- sog_spec
  if (ncol(state$design) != sp$Jt + sp$m1 ||
      !identical(as.integer(state$r_cols), sp$Jt + seq_len(sp$m1)))
    stop("A second-order growth model's design is [I | Lambda1] with the ",
         "first-order factors random.", call. = FALSE)
  state$sog <- sp
  # The factor mixture's search (R/factor_mixture.R): every start for 20 EM
  # iterations, the best fifth to convergence, the leaders finished by
  # Newton-type steps on the analytic scores. Where the exact curvature at a
  # point is not negative definite (EM stopped on a saddle or a ridge: two
  # classes nearly alike, say), the finish takes the modified Newton step
  # (Nocedal & Wright, 2006, sec. 3.4) rather than discarding the curvature.
  # Discarded, it was rebuilt at every one of the 500 iterations allowed while
  # first-order steps of 1/30000 crawled nowhere: 600 s on one start that the
  # modified step finishes, at the same value, in 4 curvatures. At most 50
  # are built: near a maximum with a class almost flat in some direction the
  # modified step cannot bring the gradient under the finish's bar either,
  # and would build one at every iteration in the same way.
  # With class-specific growth variances a class can close onto a pile of
  # tied scores, and such spikes lead the short pass: the staged search then
  # refills its survivors until enough admissible ones stand (fit_em()).
  state$em_stage1 <- list(iter = 20L, frac = 0.2, min_keep = 4L,
                          refill = if (!identical(sp$psi, "equal") && length(sp$r2))
                                     "until_kept")
  state$em_squarem <- NULL
  state$em_finish_after <- NULL
  # The finish also stops once ten iterations together gain less than one EM
  # iteration may when EM declares convergence (`stall`, .qn_finish()): at a
  # maximum with a class nearly flat in one direction the gradient's
  # max-norm falls a few percent an iteration while the objective has
  # stopped moving, and the finish otherwise ran its 500 iterations for a
  # gain of 1e-5 to 1e-4 in all.
  state$qn_curvature <- list(analytic = TRUE, em_finish_after = 50L,
                             start_maxit = 25L, after = 1L, hessians = 50L,
                             refresh = TRUE, radius = 4, modified = TRUE,
                             stall = c(list(iter = 10L), .em_tol_unpolished))
  state
}

.sog_lay <- function(ms)
  .sog_layout(ms$sog, ms$n_components, NROW(ms$theta_pairs))

# Write the parameters at `u` into the state: the emission's own (design,
# alpha, psi, theta, theta_cov), which the likelihood reads, and the second-
# order ones, which the M-step and the reports read.
.sog_set <- function(ms, u, lay = .sog_lay(ms)) {
  sp <- ms$sog; K <- ms$n_components
  pt <- .sog_parts(sp, lay, u, K, ms$theta_pairs)
  ms$design[, sp$Jt + seq_len(sp$m1)] <- pt$L1
  A <- matrix(0, K, sp$Jt + sp$m1); P <- vector("list", K)
  for (k in seq_len(K)) {
    mo <- .sog_moments(pt, k)
    A[k, ] <- c(pt$nu, mo$m)
    P[[k]] <- (mo$Phi + t(mo$Phi)) / 2
  }
  ms$parameters$alpha <- A
  ms$parameters$psi <- P
  ms$parameters$gamma <- rep(list(matrix(0, sp$Jt + sp$m1, 0)), K)
  ms$parameters$theta <- matrix(diag(pt$Th), K, sp$Jt, byrow = TRUE)
  if (!is.null(ms$theta_pairs))
    ms$parameters$theta_cov <- matrix(pt$Th[ms$theta_pairs], K,
                                      nrow(ms$theta_pairs), byrow = TRUE)
  sh <- c("lam", "nu", "kap", "gam", "psi1", "theta", "cov")
  ms$parameters$sog_shared <- unlist(lapply(sh, function(b)
    u[lay$off[[b]] + seq_len(lay$size[[b]])]))
  ms$parameters$sog_alpha <- pt$A
  ms$parameters$sog_psi <- pt$P2
  ms
}

# The parameter vector of a state (the inverse of .sog_set()).
.sog_get <- function(ms, lay = .sog_lay(ms)) {
  sp <- ms$sog; K <- ms$n_components
  u <- numeric(lay$n)
  sh <- c("lam", "nu", "kap", "gam", "psi1", "theta", "cov")
  v <- ms$parameters$sog_shared; at <- 0L
  for (b in sh) {
    n <- lay$size[[b]]
    u[lay$off[[b]] + seq_len(n)] <- v[at + seq_len(n)]
    at <- at + n
  }
  u[lay$off[["alpha"]] + seq_len(K * sp$m2)] <- as.vector(t(ms$parameters$sog_alpha))
  for (k in rev(seq_len(K))) if (nrow(sp$li2))
    u[lay$off[["psi2"]] + lay$ps2[k, ]] <- ms$parameters$sog_psi[[k]][sp$li2]
  u
}

# ------------------------------------------------------------------------------
# Derivatives of the class moments
# ------------------------------------------------------------------------------

# Every class's mean and covariance at `u`, with their Jacobians in `u`:
# Jm[[k]] (Jt x n) and JS[[k]] (Jt^2 x n, vec of Sigma_k). The moments are
# products of the parts,
#
#   mu_k = nu + L1 m_k,         m_k   = kappa + G a_k,
#   S_k  = L1 Phi_k L1' + Th,   Phi_k = G Psi2_k G' + Psi1,
#
# and every parameter enters one part linearly (a residual variance through
# exp(2u) until the fit carries it as itself), so each column is a product of
# matrices the moments already need. A finish's curvature differences these
# Jacobians twice per parameter; taken by complex step they were 80% of a
# second-order fit's time. The complex-step form, .sog_jacobians_cs(), is kept
# as the check the tests run against this one.
.sog_jacobians <- function(ms, u, lay = .sog_lay(ms)) {
  sp <- ms$sog; K <- ms$n_components; Jt <- sp$Jt; n <- lay$n
  pt <- .sog_parts(sp, lay, u, K, ms$theta_pairs)
  mo <- lapply(seq_len(K), function(k) .sog_moments(pt, k))
  L <- pt$L1; G <- pt$G
  off <- lay$off
  cell <- function(r, c) (c - 1L) * Jt + r
  # Shared blocks that do not depend on the class's own Phi or m: their
  # columns are the same in every class.
  Jm0 <- matrix(0, Jt, n); JS0 <- matrix(0, Jt * Jt, n)
  ix <- which(sp$nup > 0L)
  for (r in ix) { i <- off[["nu"]] + sp$nup[r]; Jm0[r, i] <- Jm0[r, i] + 1 }
  ix <- which(sp$kapp > 0L)
  for (c in ix) { i <- off[["kap"]] + sp$kapp[c]; Jm0[, i] <- Jm0[, i] + L[, c] }
  p1 <- sp$p1
  for (s in seq_len(nrow(p1))) {
    r <- p1[s, 1L]; c <- p1[s, 2L]; i <- off[["psi1"]] + s
    D <- if (r == c) tcrossprod(L[, r]) else
      tcrossprod(L[, r], L[, c]) + tcrossprod(L[, c], L[, r])
    JS0[, i] <- JS0[, i] + as.vector(D)
  }
  th_i <- off[["theta"]] + seq_len(lay$size[["theta"]])
  if (length(th_i)) {
    slot <- if (is.null(sp$thp)) seq_len(Jt) else sp$thp
    d <- if (isTRUE(sp$theta_nat)) rep(1, length(th_i)) else 2 * exp(2 * u[th_i])
    for (r in which(slot > 0L)) {
      i <- off[["theta"]] + slot[r]
      JS0[cell(r, r), i] <- JS0[cell(r, r), i] + d[slot[r]]
    }
  }
  pairs <- ms$theta_pairs
  if (!is.null(pairs) && nrow(pairs)) for (s in seq_len(nrow(pairs))) {
    r <- pairs[s, 1L]; c <- pairs[s, 2L]; i <- off[["cov"]] + s
    JS0[cell(r, c), i] <- JS0[cell(r, c), i] + 1
    JS0[cell(c, r), i] <- JS0[cell(c, r), i] + 1
  }
  lam <- which(sp$L1p > 0L, arr.ind = TRUE)
  gam <- which(sp$Gp > 0L, arr.ind = TRUE)
  li2 <- sp$li2
  Jm <- JS <- vector("list", K)
  for (k in seq_len(K)) {
    Jmk <- Jm0; JSk <- JS0
    m <- mo[[k]]$m; Phi <- mo[[k]]$Phi; a <- pt$A[k, ]
    PL <- Phi %*% t(L)
    for (e in seq_len(nrow(lam))) {
      r <- lam[e, 1L]; c <- lam[e, 2L]; i <- off[["lam"]] + sp$L1p[r, c]
      Jmk[r, i] <- Jmk[r, i] + m[c]
      D <- matrix(0, Jt, Jt); D[r, ] <- PL[c, ]
      JSk[, i] <- JSk[, i] + as.vector(D + t(D))
    }
    if (nrow(gam)) {
      P2Gt <- pt$P2[[k]] %*% t(G)
      for (e in seq_len(nrow(gam))) {
        r <- gam[e, 1L]; c <- gam[e, 2L]; i <- off[["gam"]] + sp$Gp[r, c]
        Jmk[, i] <- Jmk[, i] + L[, r] * a[c]
        LP <- tcrossprod(L[, r], L %*% P2Gt[c, ])
        JSk[, i] <- JSk[, i] + as.vector(LP + t(LP))
      }
    }
    LGam <- L %*% G
    for (j in seq_len(sp$m2))
      Jmk[, off[["alpha"]] + (k - 1L) * sp$m2 + j] <- LGam[, j]
    for (s in seq_len(nrow(li2))) {
      r <- li2[s, 1L]; c <- li2[s, 2L]; i <- off[["psi2"]] + lay$ps2[k, s]
      D <- if (r == c) tcrossprod(LGam[, r]) else
        tcrossprod(LGam[, r], LGam[, c]) + tcrossprod(LGam[, c], LGam[, r])
      JSk[, i] <- JSk[, i] + as.vector(D)
    }
    Jm[[k]] <- Jmk; JS[[k]] <- JSk
  }
  list(mo = mo, Jm = Jm, JS = JS)
}

# The same Jacobians by complex step (Squire & Trapp 1998): exact to rounding,
# one evaluation of the moments per parameter. The check on .sog_jacobians().
.sog_jacobians_cs <- function(ms, u, lay = .sog_lay(ms)) {
  sp <- ms$sog; K <- ms$n_components; Jt <- sp$Jt
  pt <- .sog_parts(sp, lay, u, K, ms$theta_pairs)
  mo <- lapply(seq_len(K), function(k) .sog_moments(pt, k))
  Jm <- rep(list(matrix(0, Jt, lay$n)), K)
  JS <- rep(list(matrix(0, Jt * Jt, lay$n)), K)
  h  <- 1e-30
  for (i in seq_len(lay$n)) {
    uc <- complex(real = u, imaginary = 0)
    uc[i] <- complex(real = u[i], imaginary = h)
    pc <- .sog_parts(sp, lay, uc, K, ms$theta_pairs)
    # A class reads its own growth means and Psi2 slots and every shared block.
    ks <- if (i > lay$off[["alpha"]] && i <= lay$off[["alpha"]] + lay$size[["alpha"]])
      (i - lay$off[["alpha"]] - 1L) %/% sp$m2 + 1L
    else if (i > lay$off[["psi2"]] && i <= lay$off[["psi2"]] + lay$size[["psi2"]])
      which(rowSums(lay$ps2 == i - lay$off[["psi2"]]) > 0)
    else seq_len(K)
    for (k in ks) {
      mc <- .sog_moments(pc, k)
      Jm[[k]][, i] <- Im(mc$mu) / h
      JS[[k]][, i] <- as.vector(Im(mc$Sig)) / h
    }
  }
  list(mo = mo, Jm = Jm, JS = JS)
}

# ------------------------------------------------------------------------------
# M-step
# ------------------------------------------------------------------------------

# Q, the expected complete-data log-likelihood of the class moments (the
# filled-in moments of .sn_complete_moments()), and with `deriv` its gradient
# and Fisher information in `u`, as .fmm_q() takes them:
#
#   Q_k  = -(n log|Sigma| + tr(Sigma^-1 S)) / 2,  S about mu
#   dQ_k = Jm' n Sigma^-1 r + JS' vec(Sigma^-1 S Sigma^-1 - n Sigma^-1) / 2
#   I_k  = n Jm' Sigma^-1 Jm + n JS' (Sigma^-1 x Sigma^-1) JS / 2.
#
# NULL where some Sigma_k is not positive definite.
.sog_q <- function(ms, u, lay, cm, live, deriv = FALSE) {
  sp <- ms$sog; K <- ms$n_components
  if (deriv) {
    jb <- .sog_jacobians(ms, u, lay)
    mo <- jb$mo
    g <- numeric(lay$n); I <- matrix(0, lay$n, lay$n)
  } else {
    pt <- .sog_parts(sp, lay, u, K, ms$theta_pairs)
    mo <- lapply(seq_len(K), function(k) .sog_moments(pt, k))
  }
  val <- 0
  for (k in live) {
    Sig <- (mo[[k]]$Sig + t(mo[[k]]$Sig)) / 2; mu <- mo[[k]]$mu
    ch  <- tryCatch(chol(Sig), error = function(e) NULL)
    if (is.null(ch)) return(NULL)
    if (isTRUE(sp$theta_nat) && !.sn_pd_margin(Sig)) return(NULL)
    Si  <- chol2inv(ch)
    n   <- cm$n[k]; yb <- cm$yb[, k]
    S   <- cm$M2[[k]] - n * (outer(yb, mu) + outer(mu, yb) - outer(mu, mu))
    val <- val - 0.5 * (n * 2 * sum(log(diag(ch))) + sum(Si * S))
    if (!deriv) next
    Jm <- jb$Jm[[k]]; JS <- jb$JS[[k]]
    act <- which(colSums(Jm != 0) > 0 | colSums(JS != 0) > 0)
    if (!length(act)) next
    Jm <- Jm[, act, drop = FALSE]; JS <- JS[, act, drop = FALSE]
    SiS <- Si %*% S %*% Si
    g[act] <- g[act] + n * as.vector(crossprod(Jm, Si %*% (yb - mu))) +
      0.5 * as.vector(crossprod(JS, as.vector(SiS - n * Si)))
    KS <- kronecker(Si, Si) %*% JS
    I[act, act] <- I[act, act] + n * crossprod(Jm, Si %*% Jm) +
      0.5 * n * crossprod(JS, KS)
  }
  if (!deriv) return(val)
  list(value = val, g = g, I = I)
}

# The generalised M-step: one Fisher-scoring step on Q, halved until Q rises;
# the state moves only if Q does, so EM stays monotone.
.sog_m_step <- function(ms, X, resp, weights = NULL) {
  ms <- .sog_to_natural(ms, X)
  pats <- .sn_patterns(X)
  cm <- .sn_complete_moments(ms, X, resp, pats, shared = FALSE, means = FALSE)
  if (is.null(cm)) return(ms)
  live <- which(cm$n > 1e-8)
  if (!length(live)) return(ms)
  lay <- .sog_lay(ms)
  u <- .sog_get(ms, lay)
  e <- .sog_q(ms, u, lay, cm, live, deriv = TRUE)
  if (is.null(e)) return(ms)
  dead <- diag(e$I) <= 1e-12
  I <- e$I; gr <- e$g
  if (any(dead)) { I[dead, ] <- 0; I[, dead] <- 0; diag(I)[dead] <- 1; gr[dead] <- 0 }
  step <- tryCatch(solve(I, gr), error = function(err) NULL)
  if (is.null(step) || !all(is.finite(step))) return(ms)
  if (sum(gr * step) < 1e-10) return(ms)
  t <- 1
  repeat {
    fn <- .sog_q(ms, u + t * step, lay, cm, live)
    if (!is.null(fn) && fn > e$value) break
    t <- t / 2
    if (t < 1e-4) return(ms)
  }
  .sog_set(ms, u + t * step, lay)
}

# ------------------------------------------------------------------------------
# Starting values
# ------------------------------------------------------------------------------

# Curve of factors: the outcomes' loadings and intercepts from their
# regressions on the first outcome at the same occasion, pooled over the
# occasions; the occasion factors scored as the loading-weighted mean of the
# outcomes; then the growth of those scores as the growth model's own start
# (.sn_case_factors()): K random cases' growth factors as the class means,
# half their sampling-corrected covariance as Psi2.
# Factor of curves: each outcome's own growth factors per case; the second-
# order loadings from the covariances of each outcome's intercepts with the
# first outcome's; then the same.
.sog_init <- function(ms, X, random_state = NULL) {
  if (!is.null(random_state)) set.seed(random_state)
  ms$sog$theta_nat <- NULL
  sp <- ms$sog; K <- ms$n_components; J <- sp$J; Tn <- sp$Tn
  lay <- .sog_lay(ms)
  u <- numeric(lay$n)
  put <- function(b, v) u[lay$off[[b]] + seq_along(v)] <<- v
  vv <- apply(X, 2, stats::var, na.rm = TRUE)
  vv[!is.finite(vv) | vv <= 0] <- 1
  if (sp$type == "curve_of_factors") {
    # Each loading and intercept slot pools the cells that read it (one
    # outcome at every occasion, unless `constraints` regrouped them): the
    # cells against the marker at the same occasion.
    occ <- (seq_len(sp$Jt) - 1L) %/% J + 1L
    mk  <- (occ - 1L) * J + 1L
    lp  <- sp$L1p[cbind(seq_len(sp$Jt), occ)]
    stack <- function(rows) {
      x <- unlist(lapply(rows, function(r) X[, mk[r]]))
      y <- unlist(lapply(rows, function(r) X[, r]))
      ok <- is.finite(x) & is.finite(y)
      list(x = x[ok], y = y[ok], row = rep(rows, each = nrow(X))[ok])
    }
    lam <- numeric(sp$n[["lam"]])
    for (s in seq_along(lam)) {
      d <- stack(which(lp == s))
      b <- stats::cov(d$x, d$y) / max(stats::var(d$x), 1e-8)
      # The regression's slope is attenuated by the marker's own error;
      # half again of the way to the ratio of standard deviations.
      b <- (b + sign(b) * stats::sd(d$y) / max(stats::sd(d$x), 1e-8)) / 2
      if (!is.finite(b) || abs(b) < 0.05) b <- 1
      lam[s] <- b
    }
    lr <- sp$L1f[cbind(seq_len(sp$Jt), occ)]
    lr[lp > 0L] <- lam[lp[lp > 0L]]
    nu <- numeric(sp$n[["nu"]])
    for (s in seq_along(nu)) {
      d <- stack(which(sp$nup == s))
      nu[s] <- mean(d$y) - mean(lr[d$row] * d$x)
      if (!is.finite(nu[s])) nu[s] <- 0
    }
    put("lam", lam); put("nu", nu)
    nr <- sp$nuf; nr[sp$nup > 0L] <- nu[sp$nup[sp$nup > 0L]]
    W <- sapply(seq_len(Tn), function(t) {
      rows <- (t - 1L) * J + seq_len(J)
      rows <- rows[abs(lr[rows]) >= 0.05]
      Y <- X[, rows, drop = FALSE]
      Z <- sweep(sweep(Y, 2, nr[rows]), 2, lr[rows], "/")
      rowMeans(Z, na.rm = TRUE)
    })
    W[!is.finite(W)] <- NA
    cf <- .sn_case_factors(sp$poly, W)
    fac <- cf$fac
    wv <- apply(W, 2, stats::var, na.rm = TRUE)
    put("psi1", pmax(wv * 0.3, 1e-3))
    th <- numeric(sp$Jt)
    for (r in seq_len(sp$Jt))
      th[r] <- max(vv[r] - lr[r]^2 * wv[occ[r]] * 0.7, 0.2 * vv[r])
    lt <- 0.5 * log(th)
    put("theta", vapply(seq_len(sp$n_theta %||% sp$Jt), function(s)
      mean(lt[sp$thp == s]), numeric(1)))
  } else {
    cf <- .sn_case_factors(sp$L1f, X)
    fac <- cf$fac                                            # n x m1
    m2 <- sp$m2
    ok <- stats::complete.cases(fac)
    if (sum(ok) < 3L) { ok <- rep(TRUE, nrow(fac)); fac[is.na(fac)] <- 0 }
    F1 <- fac[ok, , drop = FALSE]
    gam <- numeric(J - 1L); kap <- numeric((J - 1L) * m2)
    for (j in 2:J) {
      b <- stats::cov(F1[, 1L], F1[, (j - 1L) * m2 + 1L]) / max(stats::var(F1[, 1L]), 1e-8)
      if (!is.finite(b) || abs(b) < 0.05) b <- 1
      gam[j - 1L] <- b
      for (c in seq_len(m2))
        kap[(j - 2L) * m2 + c] <- mean(F1[, (j - 1L) * m2 + c]) - b * mean(F1[, c])
    }
    put("gam", gam); put("kap", kap)
    fv <- apply(F1, 2, stats::var)
    p1 <- numeric(nrow(sp$p1))
    dg <- sp$p1[, 1L] == sp$p1[, 2L]
    p1[dg] <- pmax(fv[sp$p1[dg, 1L]] * 0.25, 1e-4)
    put("psi1", p1)
    put("theta", rep(0.5 * log(max(cf$theta0, 1e-3)), sp$Jt))
    fac <- fac[, seq_len(m2), drop = FALSE]       # the first outcome's own
  }
  okc <- which(stats::complete.cases(fac))
  pooled <- if (length(okc)) colMeans(fac[okc, , drop = FALSE]) else numeric(sp$m2)
  # Half the starts, at random, place the class growth means instead at the
  # pooled mean plus a uniform draw within two standard deviations of the
  # cases' growth factors. A case's own factors are drawn mostly from the
  # largest class, so a small class whose growth sits in a tail is rarely
  # seeded that way; a class placed out in the tail collects the cases there
  # and grows from them.
  if (stats::runif(1) < 0.5 && length(okc) > 1L) {
    sdf <- apply(fac[okc, , drop = FALSE], 2, stats::sd)
    A <- t(vapply(seq_len(K), function(k)
      pooled + sdf * stats::runif(sp$m2, -2, 2), numeric(sp$m2)))
  } else {
    seeds <- if (length(okc) >= K) sample(okc, K) else rep(NA_integer_, K)
    A <- t(vapply(seq_len(K), function(k)
      if (!is.na(seeds[k])) fac[seeds[k], ] else pooled, numeric(sp$m2)))
  }
  put("alpha", as.vector(t(A)))
  if (nrow(sp$li2)) {
    S <- if (length(okc) > sp$m2) stats::cov(fac[okc, , drop = FALSE]) else diag(1, sp$m2)
    S <- .sn_psi_pd(S / 4)
    v <- S[sp$li2]
    for (k in seq_len(K)) u[lay$off[["psi2"]] + lay$ps2[k, ]] <- v
  }
  .sog_set(ms, u, lay)
}

# ------------------------------------------------------------------------------
# Packing, scores and the parameter count
# ------------------------------------------------------------------------------

.sog_pack <- function(ms) {
  lay <- .sog_lay(ms)
  list(par = .sog_get(ms, lay), kind = lay$kind)
}

.sog_unpack <- function(ms, par) .sog_set(ms, par)

# Class k's score rows for the cases of one pattern of observed columns O,
# on the coordinates the class reads (`act`): with a = Sigma_O^-1 (y_O - mu_O)
# the log-density moves by a' dmu_O + (a' dSigma_O a - tr(Sigma_O^-1
# dSigma_O)) / 2. Each dSigma is symmetric, so the quadratic forms take the
# upper triangle of a a' only, an off-diagonal cell counted twice. NULL where
# Sigma_O is not positive definite.
.sog_rows <- function(jb, k, X, pat, Jt, act) {
  cols <- pat$cols; rows <- pat$rows
  Sig <- (jb$mo[[k]]$Sig + t(jb$mo[[k]]$Sig)) / 2
  ch <- .sn_chol(Sig[cols, cols, drop = FALSE])
  if (is.null(ch)) return(NULL)
  Si <- chol2inv(ch)
  A  <- .sn_resid(X, jb$mo[[k]]$mu, rows, cols, pat$Y) %*% Si
  o  <- length(cols)
  ut <- which(upper.tri(diag(o), diag = TRUE), arr.ind = TRUE)
  cell <- cols[ut[, 1L]] + (cols[ut[, 2L]] - 1L) * Jt
  JSo <- jb$JS[[k]][cell, act, drop = FALSE] * (2 - (ut[, 1L] == ut[, 2L]))
  tr <- as.vector(crossprod(Si[ut], JSo))
  G <- A %*% jb$Jm[[k]][cols, act, drop = FALSE]
  for (b in split(seq_along(rows), ceiling(seq_along(rows) / 5000))) {
    Ab <- A[b, , drop = FALSE]
    G[b, ] <- G[b, ] + 0.5 * sweep(
      (Ab[, ut[, 1L], drop = FALSE] * Ab[, ut[, 2L], drop = FALSE]) %*% JSo, 2, tr)
  }
  list(G = G, Si = Si, A = A)
}

# The coordinates class k reads: its own growth means and Psi2 slots and
# every shared block.
.sog_active <- function(jb, k)
  which(colSums(jb$Jm[[k]] != 0) > 0 | colSums(jb$JS[[k]] != 0) > 0)

# Each case's score in the packed parameters, at posteriors R.
.sog_scores <- function(ms, X, R) {
  X <- as.matrix(X); n <- nrow(X); K <- ms$n_components
  lay <- .sog_lay(ms); Jt <- ms$sog$Jt
  jb <- .sog_jacobians(ms, .sog_get(ms, lay), lay)
  S <- matrix(0, n, lay$n)
  for (k in seq_len(K)) {
    act <- .sog_active(jb, k)
    for (pat in .sn_patterns(X)) {
      if (!length(pat$cols)) next
      r <- .sog_rows(jb, k, X, pat, Jt, act)
      if (is.null(r)) next
      S[pat$rows, act] <- S[pat$rows, act] + R[pat$rows, k] * r$G
    }
  }
  S
}

# The observed information's Hessian and the score matrix in one pass over
# the data, in .qn_sn_hessian()'s contract (R/qn_scores.R): the packed
# coordinates and then the class-size logits (or a class regression's
# coordinates, `sm_rows` and `sm_curv`). By Louis's identity,
#
#   d2 l_i = sum_k r_ik (d2 l_ik + g_ik g_ik') - s_i s_i'.
#
# The g_ik g_ik' part takes each class's own score rows (.sog_rows()). The
# d2 l_ik part, summed over a pattern's cases with weights r_ik w_i, depends
# on the data only through the pattern's weighted count, total and cross-
# product, so its gradient is cheap at any point and it is differenced there
# (the moments' own derivatives exact, .sog_jacobians()), with no further pass
# over the cases.
.sog_hessian <- function(ms, X, R, w, weights, sm_rows = NULL, sm_curv = NULL) {
  X <- as.matrix(X); K <- ms$n_components
  lay <- .sog_lay(ms); Jt <- ms$sog$Jt; np <- lay$n
  reg <- !is.null(sm_rows)
  nt <- np + if (reg) ncol(sm_rows[[1L]]) else K - 1L
  iw <- np + seq_len(nt - np)
  u <- .sog_get(ms, lay)
  jb <- .sog_jacobians(ms, u, lay)
  pats <- .sn_patterns(X)
  H <- matrix(0, nt, nt); S <- matrix(0, nrow(X), nt)
  stats <- list()
  for (k in seq_len(K)) {
    act <- .sog_active(jb, k)
    rk <- R[, k] * w
    if (!reg) { ek <- -weights[-K]; if (k < K) ek[k] <- ek[k] + 1 }
    for (pat in pats) {
      cols <- pat$cols; rows <- pat$rows
      if (!length(cols)) next
      rw <- rk[rows]; N <- sum(rw)
      Y <- pat$Y %||% X[rows, cols, drop = FALSE]
      stats[[length(stats) + 1L]] <- list(k = k, cols = cols, N = N,
                                         s1 = colSums(rw * Y), S2 = crossprod(Y, rw * Y))
      r <- .sog_rows(jb, k, X, pat, Jt, act)
      if (is.null(r)) return(NULL)
      G <- r$G
      H[act, act] <- H[act, act] + crossprod(G, rw * G)
      if (reg) {
        Ek <- sm_rows[[k]][rows, , drop = FALSE]
        GE <- crossprod(G, rw * Ek)
        H[act, iw] <- H[act, iw] + GE
        H[iw, act] <- H[iw, act] + t(GE)
        H[iw, iw] <- H[iw, iw] + crossprod(Ek, rw * Ek)
        S[rows, iw] <- S[rows, iw] + R[rows, k] * Ek
      } else {
        cw <- colSums(rw * G)
        H[act, iw] <- H[act, iw] + outer(cw, ek)
        H[iw, act] <- H[iw, act] + outer(ek, cw)
        H[iw, iw] <- H[iw, iw] + N * tcrossprod(ek)
      }
      S[rows, act] <- S[rows, act] + R[rows, k] * G
    }
  }
  # The classes' own curvature: central differences of the summed gradient.
  grad <- function(x) {
    j <- .sog_jacobians(ms, x, lay)
    g <- numeric(np)
    for (st in stats) {
      k <- st$k; cols <- st$cols
      Sig <- j$mo[[k]]$Sig[cols, cols, drop = FALSE]; Sig <- (Sig + t(Sig)) / 2
      ch <- tryCatch(chol(Sig), error = function(e) NULL)
      if (is.null(ch)) return(NULL)
      Si <- chol2inv(ch); mu <- j$mo[[k]]$mu[cols]
      C <- st$S2 - outer(st$s1, mu) - outer(mu, st$s1) + st$N * outer(mu, mu)
      cell <- as.vector(outer(cols, (cols - 1L) * Jt, "+"))
      g <- g + as.vector(crossprod(j$Jm[[k]][cols, , drop = FALSE],
                                   Si %*% (st$s1 - st$N * mu))) +
        0.5 * as.vector(crossprod(j$JS[[k]][cell, , drop = FALSE],
                                  as.vector(Si %*% C %*% Si - st$N * Si)))
    }
    g
  }
  # Near the edge of the parameter space a step can leave some Sigma_O not
  # positive definite: the step is shrunk, then taken on one side, and where
  # neither side has a value the column is the classes' expected curvature,
  # minus their Fisher information on the moments (.sog_fisher()), which
  # always exists.
  h <- 1e-5 * pmax(1, abs(u))
  g0 <- NULL
  D2 <- matrix(0, np, np)
  for (a in seq_len(np)) {
    col <- NULL
    for (s in c(1, 1e-2)) {
      ha <- h[a] * s
      up <- u; up[a] <- up[a] + ha; dn <- u; dn[a] <- dn[a] - ha
      gp <- grad(up); gm <- grad(dn)
      if (!is.null(gp) && !is.null(gm)) { col <- (gp - gm) / (2 * ha); break }
      if (is.null(g0)) g0 <- grad(u)
      if (is.null(g0)) break
      if (!is.null(gp)) { col <- (gp - g0) / ha; break }
      if (!is.null(gm)) { col <- (g0 - gm) / ha; break }
    }
    if (is.null(col)) {
      fi <- .sog_fisher(ms, jb, stats, np)
      if (is.null(fi)) return(NULL)
      col <- -fi[, a]
    }
    D2[, a] <- col
  }
  H[seq_len(np), seq_len(np)] <- H[seq_len(np), seq_len(np)] + (D2 + t(D2)) / 2
  if (reg) {
    H[iw, iw] <- H[iw, iw] + sm_curv
  } else {
    S[, iw] <- sweep(R[, -K, drop = FALSE], 2, weights[-K], "-")
    pw <- weights[-K]
    H[iw, iw] <- H[iw, iw] - sum(w) * (diag(pw, K - 1L) - tcrossprod(pw))
  }
  list(H = H - crossprod(S, w * S), S = S)
}

# The classes' Fisher information on the moments at the current point, summed
# over the patterns' weighted counts (`stats` from .sog_hessian()):
# N Jm' Sigma^-1 Jm + N JS' (Sigma^-1 x Sigma^-1) JS / 2 on the observed
# columns. NULL where some Sigma_O is not positive definite.
.sog_fisher <- function(ms, jb, stats, np) {
  Jt <- ms$sog$Jt
  I <- matrix(0, np, np)
  for (st in stats) {
    k <- st$k; cols <- st$cols
    Sig <- jb$mo[[k]]$Sig[cols, cols, drop = FALSE]; Sig <- (Sig + t(Sig)) / 2
    ch <- tryCatch(chol(Sig), error = function(e) NULL)
    if (is.null(ch)) return(NULL)
    Si <- chol2inv(ch)
    cell <- as.vector(outer(cols, (cols - 1L) * Jt, "+"))
    Jm <- jb$Jm[[k]][cols, , drop = FALSE]; JS <- jb$JS[[k]][cell, , drop = FALSE]
    I <- I + st$N * crossprod(Jm, Si %*% Jm) +
      0.5 * st$N * crossprod(JS, kronecker(Si, Si) %*% JS)
  }
  I
}

.sog_n_parameters <- function(ms) .sog_lay(ms)$n

# ------------------------------------------------------------------------------
# fit_gmm(second_order = )
# ------------------------------------------------------------------------------

# Check the arguments, fit, and attach the report. Called by fit_gmm() once
# the data are prepared (`prep`, .prepare_longitudinal()).
.fit_gmm_second_order <- function(prep, type, n_classes, degree, time_scores,
                                  random_effects, random_named, psi, residual,
                                  residual_equal, residual_covariances,
                                  predictors, growth_predictors, fix,
                                  constraints = NULL, ...) {
  if (!is.character(type) || length(type) != 1L || !type %in% .sog_types)
    stop(paste0("`second_order` must be \"curve_of_factors\" (a factor at each ",
                "occasion, measured by the outcomes, and growth in those ",
                "factors) or \"factor_of_curves\" (a growth curve for each ",
                "outcome, and growth factors they share)."), call. = FALSE)
  J <- prep$n_items; Tn <- prep$n_times
  if (J < 2L)
    stop(paste0("A second-order growth model needs several outcomes measured at ",
                "the same occasions; with one outcome, fit the growth model ",
                "itself."), call. = FALSE)
  if (random_named)
    stop(paste0("With `second_order`, `random_effects` takes a keyword (\"none\", ",
                "\"intercept\", \"intercept_slope\", \"all\"), which picks the ",
                "shared growth factors that vary within a class."), call. = FALSE)
  if (!is.null(growth_predictors) || !is.null(fix))
    stop("`growth_predictors` and `fix` are not available yet with `second_order`.",
         call. = FALSE)
  if (!identical(residual, "occasion") || !isTRUE(residual_equal))
    stop(paste0("With `second_order` the residual variances are one per outcome ",
                "and occasion, held equal across classes: use residual = ",
                "\"occasion\" and residual_equal = TRUE."), call. = FALSE)
  poly <- .lcga_design(time_scores, degree)
  m2 <- ncol(poly)
  r2 <- switch(random_effects, none = integer(0), intercept = 1L,
               intercept_slope = seq_len(min(2L, m2)), all = seq_len(m2))
  if (identical(type, "curve_of_factors") && Tn < m2 + 1L)
    stop(sprintf(paste0("A degree-%d curve of the occasion factors needs at ",
                        "least %d occasions."), degree, m2 + 1L), call. = FALSE)
  pairs <- .gmm_residual_pairs(residual_covariances, colnames(prep$X),
                               prep$item_names, prep$time_labels)
  sp <- .sog_spec(type, poly, prep$item_names, J, r2, psi)
  if (identical(type, "curve_of_factors"))
    sp$factor1 <- paste0("factor@", prep$time_labels)
  if (!is.null(constraints))
    sp <- .sog_constraints(sp, constraints, colnames(prep$X))
  Jt <- sp$Jt
  design <- cbind(diag(Jt), sp$L1f)
  dimnames(design) <- list(colnames(prep$X), c(colnames(prep$X), sp$factor1))
  fit <- fit_mixture(
    indicators     = prep$X,
    n_classes      = n_classes,
    measurement    = "structured_normal",
    predictors     = predictors,
    design         = design,
    random_effects = Jt + seq_len(sp$m1),
    psi            = "free",
    residual       = "occasion",
    residual_equal = TRUE,
    theta_pairs    = pairs,
    sog_spec       = sp,
    ...
  )
  mm <- fit$mm
  fit$growth <- list(
    model          = "gmm",
    family         = "gaussian",
    degree         = degree,
    random_effects = random_effects,
    time_scores    = time_scores,
    time_labels    = prep$time_labels,
    n_items        = J,
    items          = prep$item_names,
    columns        = colnames(prep$X),
    design         = design,
    factor_names   = sp$factor2,
    random_names   = sp$factor2[r2],
    psi_type       = psi,
    psi_equal      = identical(psi, "equal"),
    residual_equal = TRUE,
    residual_pairs = pairs,
    fitted         = .sn_fitted(mm),
    second_order   = .sog_report(mm, colnames(prep$X)),
    wave_missing   = prep$wave_missing
  )
  # A class-specific covariance can close onto a pile of tied scores (a
  # scale's floor at one item and occasion): the one-score condition, or a
  # restart still sliding there when its iterations ran out, both of which
  # the search sets aside (fit_em(), .em_state_degenerate()). A fit reaches
  # here with one only when every start ended that way.
  hits <- tryCatch(.one_score_cells(mm, fit$data, exp(fit$log_resp),
                                    fit$sample_weights),
                   error = function(e) NULL)
  slide <- if (is.null(hits) && !isTRUE(fit$converged))
    tryCatch(.one_score_sog_sliding(mm, fit$data, fit$sample_weights),
             error = function(e) NULL)
  fit$growth$boundary <- c(
    if (!is.null(hits)) sprintf(
      "class %d sits on a single value of %s (%.0f%% of the class at %s)",
      hits$class, colnames(prep$X)[hits$col], 100 * hits$share,
      format(hits$value)),
    if (!is.null(slide)) sprintf(
      paste0("class %d is closing along %s, where its spread is %.2f%% of ",
             "the data's, and had not converged"),
      slide$class, slide$direction, 100 * slide$ratio))
  if (length(fit$growth$boundary))
    warning(.gmm_boundary_message(fit$growth$boundary, mm,
                                  isTRUE(fit$metrics$all_degenerate)),
            call. = FALSE)
  th <- mm$parameters$theta[1L, ]
  free <- if (is.null(mm$sog$thp)) rep(TRUE, Jt) else mm$sog$thp > 0L
  neg <- which(free & th < 0)
  if (length(neg))
    warning(.sn_theta_negative_message(colnames(prep$X)[neg], th[neg]),
            call. = FALSE)
  fit$growth$inadmissible <- .sog_inadmissible(mm)
  if (length(fit$growth$inadmissible) && !length(fit$growth$boundary))
    warning(paste0(.warn_list(fit$growth$inadmissible, 2L,
                              "fit$growth$inadmissible", cap = TRUE),
                   ". The fit is a valid maximum, but a variance below zero ",
                   "has no reading as a variance. Fewer classes, or fewer ",
                   "random or class-specific variances (random_effects, psi), ",
                   "are usually what the data support. See ?variance_warnings."),
            call. = FALSE)
  .check_replication(fit)
  class(fit) <- c("gmm", class(fit))
  fit
}

# Which estimated covariance matrices are outside the positive semi-definite
# cone, as words for the warning.
.sog_inadmissible <- function(mm) {
  sp <- mm$sog; K <- mm$n_components
  neg <- function(M) length(M) && min(eigen((M + t(M)) / 2, symmetric = TRUE,
                                            only.values = TRUE)$values) < -1e-8
  out <- character(0)
  if (length(sp$r2)) {
    bad <- which(vapply(mm$parameters$sog_psi, function(P)
      neg(P[sp$r2, sp$r2, drop = FALSE]), NA))
    if (length(bad))
      out <- c(out, sprintf(paste0("The covariance of the shared growth factors ",
                                   "in %s is not positive semi-definite"),
                            if (identical(sp$psi, "equal")) "every class" else
                              paste("class", paste(bad, collapse = ", "))))
  }
  lay <- .sog_lay(mm)
  pt <- .sog_parts(sp, lay, .sog_get(mm, lay), K, mm$theta_pairs)
  if (neg(pt$P1))
    out <- c(out, if (identical(sp$type, "curve_of_factors"))
      "The residual variances of the occasion factors include one below zero" else
        "The residual covariance of the outcomes' own growth factors is not positive semi-definite")
  out
}

# The second-order parameters as K-row matrices, one per kind, named: what
# print(), measurement_summary() and growth_estimates() report.
.sog_report <- function(mm, columns) {
  sp <- mm$sog; K <- mm$n_components
  lay <- .sog_lay(mm)
  pt <- .sog_parts(sp, lay, .sog_get(mm, lay), K, mm$theta_pairs)
  rep_k <- function(v, nm) matrix(v, K, length(v), byrow = TRUE,
                                  dimnames = list(NULL, nm))
  out <- list(type = sp$type)
  if (identical(sp$type, "curve_of_factors")) {
    # A cell that `constraints` regrouped is reported at every occasion, so
    # each column's value can be read; otherwise one value per outcome.
    cn <- sp$constraints
    by_col <- function(kind) !is.null(cn) && any(cn$parameter == kind)
    occ <- (seq_len(sp$Jt) - 1L) %/% sp$J + 1L
    out$loading <- if (by_col("loading"))
      rep_k(pt$L1[cbind(seq_len(sp$Jt), occ)], columns)
    else rep_k(pt$L1[seq_len(sp$J), 1L], sp$item_names)
    out$intercept <- if (by_col("intercept")) rep_k(pt$nu, columns)
    else rep_k(pt$nu[seq_len(sp$J)], sp$item_names)
    if (!is.null(cn)) out$constraints <- cn
  } else {
    out$loading <- rep_k(pt$G[(seq_len(sp$J) - 1L) * sp$m2 + 1L, 1L], sp$item_names)
    out$intercept <- rep_k(pt$kappa, sp$factor1)
  }
  A <- pt$A; colnames(A) <- sp$factor2
  out$means <- A
  nm <- sp$factor2
  if (length(sp$r2)) {
    li <- sp$li2
    lab <- ifelse(li[, 1L] == li[, 2L], nm[li[, 1L]],
                  paste(nm[li[, 2L]], nm[li[, 1L]], sep = " with "))
    V <- t(vapply(pt$P2, function(P) P[li], numeric(nrow(li))))
    V <- matrix(V, K, dimnames = list(NULL, lab))
    dg <- li[, 1L] == li[, 2L]
    out$psi2_var <- V[, dg, drop = FALSE]
    if (any(!dg)) out$psi2_cov <- V[, !dg, drop = FALSE]
  }
  f1 <- sp$factor1; li <- sp$p1
  dg <- li[, 1L] == li[, 2L]
  v1 <- pt$P1[li]
  out$psi1_var <- rep_k(v1[dg], f1[li[dg, 1L]])
  if (any(!dg)) out$psi1_cov <- rep_k(v1[!dg], paste(f1[li[!dg, 2L]], f1[li[!dg, 1L]],
                                                     sep = " with "))
  out$residual_variance <- rep_k(diag(pt$Th), columns)
  if (!is.null(mm$theta_pairs))
    out$residual_covariance <- rep_k(pt$Th[mm$theta_pairs],
      paste(columns[mm$theta_pairs[, 1L]], columns[mm$theta_pairs[, 2L]], sep = " with "))
  out
}

# The report as the growth table's blocks (.growth_blocks(), R/gmm.R).
.sog_blocks <- function(g, add) {
  so <- g$second_order
  cf <- identical(so$type, "curve_of_factors")
  cn <- so$constraints
  said <- function(kind) {
    if (is.null(cn) || !any(cn$parameter == kind)) return("")
    r <- cn[cn$parameter == kind, , drop = FALSE]
    fx <- r$item[!is.na(r$value)]
    lb <- split(r$item[is.na(r$value)], r$label[is.na(r$value)])
    paste0("; ", paste(c(
      if (length(fx)) paste(paste(fx, collapse = ", "), "fixed"),
      vapply(lb, function(v) if (length(v) == 1L)
        paste(v, "estimated apart") else paste(paste(v, collapse = ", "), "held equal"),
        character(1))), collapse = "; "))
  }
  if (cf) {
    add(if (identical(said("loading"), ""))
          "LOADINGS ON THE OCCASION FACTORS (equal at every occasion and in every class)"
        else sprintf(paste0("LOADINGS ON THE OCCASION FACTORS (each outcome's equal ",
                            "at every occasion and in every class%s)"), said("loading")),
        "loading", so$loading)
    add(if (identical(said("intercept"), ""))
          "INTERCEPTS OF THE OUTCOMES (equal at every occasion and in every class)"
        else sprintf(paste0("INTERCEPTS OF THE OUTCOMES (each outcome's equal at ",
                            "every occasion and in every class%s)"), said("intercept")),
        "intercept", so$intercept)
  } else {
    add("SECOND-ORDER LOADINGS (each outcome's growth factors on the shared ones)",
        "loading", so$loading)
    add("INTERCEPTS OF EACH OUTCOME'S GROWTH FACTORS (held equal across classes)",
        "intercept", so$intercept)
  }
  add("SHARED GROWTH FACTOR MEANS", "growth_mean", so$means)
  if (!is.null(so$psi2_var))
    add(sprintf("SHARED GROWTH FACTOR VARIANCES%s",
                if (identical(g$psi_type, "equal")) " (held equal across classes)" else ""),
        "growth_variance", so$psi2_var)
  if (!is.null(so$psi2_cov))
    add(sprintf("SHARED GROWTH FACTOR COVARIANCES%s",
                if (identical(g$psi_type, "free")) "" else " (held equal across classes)"),
        "growth_covariance", so$psi2_cov)
  add(if (cf) "RESIDUAL VARIANCES OF THE OCCASION FACTORS (held equal across classes)"
      else "RESIDUAL VARIANCES OF EACH OUTCOME'S GROWTH FACTORS (held equal across classes)",
      "factor_residual_variance", so$psi1_var)
  if (!is.null(so$psi1_cov))
    add("RESIDUAL COVARIANCES OF EACH OUTCOME'S GROWTH FACTORS (held equal across classes)",
        "factor_residual_covariance", so$psi1_cov)
  add(sprintf("RESIDUAL VARIANCE (held equal across classes%s)", said("variance")),
      "residual_variance", so$residual_variance)
  if (!is.null(so$residual_covariance))
    add("RESIDUAL COVARIANCE (held equal across classes)", "residual_covariance",
        so$residual_covariance)
  ft <- g$fitted
  colnames(ft) <- g$columns
  add("FITTED TRAJECTORY", "fitted", ft)
}

# print.gmm()'s header lines for a second-order model.
.sog_print_header <- function(g) {
  if (identical(g$second_order$type, "curve_of_factors")) {
    cat("Second order       : curve of factors -- one factor per occasion,\n")
    cat(sprintf("                     measured by %s (%s sets its scale),\n",
                paste(g$items, collapse = ", "), g$items[1L]))
    cat("                     and growth in those factors\n")
  } else {
    cat("Second order       : factor of curves -- a growth curve for each of\n")
    cat(sprintf("                     %s, and growth factors they share\n",
                paste(g$items, collapse = ", ")))
    cat(sprintf("                     (%s sets their scale)\n", g$items[1L]))
  }
}
