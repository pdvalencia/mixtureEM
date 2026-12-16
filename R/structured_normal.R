# ==============================================================================
# Structured multivariate-normal emission
# ==============================================================================
#
# A class's implied distribution over the T repeated measures is multivariate
# normal with a *structured* covariance:
#
#     y_i | c_i = k  ~  N( Lambda (alpha_k + Gamma_k x_i) ,
#                          Lambda_r Psi_k Lambda_r' + Theta_k )
#
# where Lambda is the fixed T x p growth design (1, t, t^2, ...), Lambda_r is the
# subset of its columns carrying a random effect, Psi_k is the q x q covariance
# of those random effects and Theta_k is a diagonal matrix of residual
# variances. Gamma_k regresses the growth factors on case-level covariates
# x_i, and is absent (m = 0) in the unconditional model,
# where alpha_k is simply the vector of growth-factor means.
#
# The crucial fact, and the reason this is worth building: for a *continuous*
# outcome the random effects integrate out in closed form. There is no numerical
# integration anywhere below. The mixture E-step is untouched — it still asks
# each class for a per-case log density — and the M-step works on expected
# sufficient statistics obtained from the conditional distribution of the random
# effects given the data, which is itself normal.
#
# One emission therefore covers a family of models usually presented as quite
# different specifications:
#
#   q = 0                        latent class growth analysis, continuous
#                                (Theta free per occasion and/or per class)
#   q = 1, intercept only        random-intercept growth mixture model
#   q = 2, intercept and slope   the standard growth mixture model
#
# and the same component is what a factor mixture model will need later, with
# Lambda estimated rather than fixed.
#
# Constraints carried in the state rather than in the parameters:
#
#   r_cols                  which columns of Lambda are random (possibly none)
#   psi_type                "equal", "variances" or "free": Psi held equal
#                           across classes (the usual default), class-specific
#                           variances with the covariances held equal, or free
#   psi_equal               psi_type == "equal", kept for the readers that only
#                           ask whether Psi is one matrix
#   theta_equal             Theta held equal across classes (the usual default)
#   theta_shared_occasions  one residual variance for all occasions, rather
#                           than one per occasion
#   gamma_equal             the growth-factor regressions held equal across
#                           classes (the usual default)
#   psi_fixed               NULL, or one q x q matrix per class holding the Psi
#                           elements the user fixed (NA where free). A fixed
#                           state sets psi_equal to FALSE, since its classes no
#                           longer share one matrix, and keeps psi_type, which
#                           still says how the free elements are shared
#
# Parameters are always stored per class, including where a constraint makes the
# classes share a value; the constraint is imposed in the M-step and counted in
# n_parameters(). Keeping the storage rectangular means everything downstream —
# sorting, printing, plotting, the BLRT generator — sees one layout.

# ------------------------------------------------------------------------------
# Constructor
# ------------------------------------------------------------------------------

#' Constructor for structured multivariate-normal emissions
#'
#' @description
#' Sets up the emission state for a growth mixture model: each class follows its
#' own polynomial trajectory in the growth-factor means, and cases vary about
#' their class's trajectory through random effects with a class-specific or
#' class-common covariance.
#'
#' @param n_components Integer. The number of latent classes to estimate.
#' @param design Numeric matrix with one row per occasion and one column per
#'   growth coefficient, as built by the polynomial in the time scores.
#' @param random_effects Which growth factors vary within a class: `"none"`,
#'   `"intercept"`, `"intercept_slope"`, or `"all"`; or the columns of
#'   `design` that do, as integers.
#' @param psi Whether the growth-factor covariance is held `"equal"` across
#'   classes, has class-specific `"variances"` with the covariances held equal,
#'   or is estimated `"free"`ly in each.
#' @param residual Whether residual variances are `"occasion"`-specific or
#'   `"constant"` across occasions.
#' @param residual_equal Logical. Hold the residual variances equal across
#'   classes.
#' @param growth_covariates Optional numeric matrix of case-level covariates,
#'   one row per case and one column per covariate, regressing the growth
#'   factors on external variables. Must be row-aligned with the outcome matrix
#'   the emission is fitted to, and complete.
#' @param growth_covariates_equal Logical. Hold those regressions equal across
#'   classes.
#' @param psi_fixed Optional list of one matrix per class, the size of
#'   \eqn{\Psi}, holding the values fixed in that class and `NA` where the
#'   element is estimated. Built by [`fit_gmm()`] from its `fix` argument.
#' @param theta_pairs Optional two-column integer matrix, one row per pair of
#'   columns of the outcome whose residuals covary, each pair once. The
#'   residual covariance is then \eqn{\Theta} with those cells free, shared by
#'   the classes or not as `residual_equal` says. Built by [`fit_gmm()`] from
#'   its `residual_covariances` argument.
#' @param theta_cov_equal Logical or `NULL`. Hold the free residual
#'   covariances equal across classes; `NULL` follows `residual_equal`. Set
#'   apart from it by [`fit_mixture()`]'s `covariances_equal`.
#' @param theta_prior Logical. Put the variance prior on each class's
#'   covariance matrix, centred on each column's own variance (see Details of
#'   [`fit_mixture()`]'s `residual_covariances`). Set by `fit_mixture()` for a
#'   latent profile model with residual covariances and by [`fit_gmm()`] for
#'   one outcome.
#' @param theta_prior_resid Logical. Put the variance prior on the residual
#'   variances alone, centred on the pooled variance of every observed score,
#'   usually with `prior_scale` one over the number of occasions.
#' @param factor_spec Set by `fit_mixture()` for a factor mixture
#'   (its `factors` argument): `lambda_free`, an indicators-by-factors logical
#'   matrix of the loadings estimated (the design's factor columns hold the
#'   fixed ones), and `intercepts_equal`.
#' @param sog_spec Set by [`fit_gmm()`] for a second-order growth model (its
#'   `second_order` argument): the first-order loadings, intercepts and
#'   second-order loadings, fixed and estimated, and how the shared growth
#'   factors' covariance is held across classes.
#' @param ties,prior_s2,prior_scale Set by `fit_mixture()` for a
#'   multiple-group latent profile model with residual covariances, fitted on
#'   the group-padded data: `ties` holds label matrices (the shapes of the
#'   class means, variances and free covariances) whose equal labels are held
#'   equal; `prior_s2` the items' variances the covariance prior is centred
#'   on; `prior_scale` the share of the prior each group carries.
#' @param group_padded Logical, or the number of indicators in each group's
#'   block of columns. Set by `fit_mixture()` on that group-padded data: the
#'   covariance update takes one Newton step per EM iteration instead of
#'   solving it, and, given the number of indicators, takes each group's
#'   moments from that group's own cases only.
#' @param ... Additional arguments, ignored.
#'
#' @return A list object of class \code{c("structured_normal", "emission")}.
#' @export
structured_normal_model <- function(n_components, design,
                                    random_effects = "intercept_slope",
                                    psi = "equal",
                                    residual = "occasion",
                                    residual_equal = TRUE,
                                    growth_covariates = NULL,
                                    growth_covariates_equal = TRUE,
                                    psi_fixed = NULL, theta_pairs = NULL,
                                    theta_cov_equal = NULL,
                                    theta_prior = FALSE,
                                    theta_prior_resid = FALSE,
                                    ties = NULL, prior_s2 = NULL,
                                    prior_scale = 1,
                                    group_padded = FALSE,
                                    factor_spec = NULL,
                                    sog_spec = NULL,
                                    ...) {
  p <- ncol(design)
  if (!psi %in% c("equal", "variances", "free"))
    stop("Unknown `psi` specification: ", psi, call. = FALSE)
  r_cols <- if (is.numeric(random_effects)) {
    if (anyNA(random_effects) || any(random_effects < 1 | random_effects > p))
      stop("`random_effects` columns must lie in the design.", call. = FALSE)
    sort(unique(as.integer(random_effects)))
  } else switch(
    random_effects,
    none            = integer(0),
    intercept       = 1L,
    intercept_slope = seq_len(min(2L, p)),
    all             = seq_len(p),
    stop("Unknown `random_effects` specification: ", random_effects,
         call. = FALSE))
  if (!is.null(theta_pairs)) {
    theta_pairs <- matrix(as.integer(theta_pairs), ncol = 2L)
    theta_pairs <- cbind(pmin(theta_pairs[, 1L], theta_pairs[, 2L]),
                         pmax(theta_pairs[, 1L], theta_pairs[, 2L]))
    if (!nrow(theta_pairs)) theta_pairs <- NULL
    else if (any(theta_pairs < 1L | theta_pairs > nrow(design)) ||
             any(theta_pairs[, 1L] == theta_pairs[, 2L]) ||
             anyDuplicated(theta_pairs))
      stop("`theta_pairs` must name distinct pairs of distinct occasions.",
           call. = FALSE)
    if (!is.null(theta_pairs) && identical(residual, "constant"))
      stop("Residual covariances need residual = \"occasion\".", call. = FALSE)
  }
  plain <- is.null(theta_pairs)

  if (!is.null(growth_covariates)) {
    growth_covariates <- as.matrix(growth_covariates)
    if (!is.numeric(growth_covariates))
      stop("`growth_covariates` must be numeric.", call. = FALSE)
    if (anyNA(growth_covariates))
      stop("`growth_covariates` must be complete; see fit_gmm() for why.",
           call. = FALSE)
    if (ncol(growth_covariates) == 0L) growth_covariates <- NULL
  }
  # A growth model with free residual covariances whose EM nothing
  # accelerates: something by class, a fixed cell or growth covariates
  # (SQUAREM below covers only the model with everything shared).
  pairs_slow <- !plain && length(r_cols) > 0L &&
    !(identical(psi, "equal") && is.null(psi_fixed) && isTRUE(residual_equal) &&
        (is.null(theta_cov_equal) || isTRUE(theta_cov_equal)) &&
        is.null(growth_covariates))

  state <- list(
    n_components           = n_components,
    design                 = design,
    r_cols                 = r_cols,
    random_effects         = random_effects,
    psi_type               = psi,
    psi_equal              = identical(psi, "equal") && is.null(psi_fixed),
    psi_fixed              = psi_fixed,
    theta_pairs            = theta_pairs,
    theta_shared_occasions = identical(residual, "constant"),
    theta_equal            = isTRUE(residual_equal),
    # The free residual covariances' own class equality (Masyn's Types 3 and 4
    # and the two mixed settings): by default the variances' one.
    theta_cov_equal        = if (is.null(theta_cov_equal))
      isTRUE(residual_equal) else isTRUE(theta_cov_equal),
    # The latent profile model's variance prior, carried to the class's
    # covariance matrix (.sn_theta_prior()); a growth model of one outcome
    # carries the same. With `theta_prior_resid` it sits on the residual
    # variances alone, centred on the pooled variance of every observed
    # record (.sn_prior_centre()), and the random effects' variances carry
    # none.
    theta_prior            = isTRUE(theta_prior) || isTRUE(theta_prior_resid),
    theta_prior_resid      = isTRUE(theta_prior_resid),

    # The covariate matrix lives in the emission state rather than being passed
    # to each method, because the E-step contract hands an emission nothing but
    # the outcome matrix. It is therefore the caller's job to keep it aligned
    # with the rows of X; fit_gmm() does that, including across the empty-row
    # deletion fit_mixture_internal() performs.
    xmat                   = growth_covariates,
    gamma_equal            = isTRUE(growth_covariates_equal),
    parameters             = list(),

    # No `em_tol`: refine_lbfgs() does not cover this emission, so
    # fit_single_init() applies the tighter unpolished stopping rule for us.
    #
    # EM with random effects converges slowly, and measurably so: on a
    # benchmark dataset (n = 500, four occasions) the median start needs ~660
    # iterations to reach the shared abs = 1e-4 rule, and with Psi and Theta
    # free across classes most starts were still climbing at the package
    # default ceiling of 1000. Reported estimates from a run that stopped
    # mid-climb are not the maximum-likelihood ones, so the ceiling is raised
    # here rather than left to the user to discover from a warning.
    em_max_iter            = 5000L,

    # Raising the ceiling alone would make a 30-restart fit cost 150,000
    # iterations, nearly all of them spent climbing hills that lose. A two-stage
    # search costs a twentieth of that and converges only the starts that
    # matter; see fit_em().
    #
    # It is enabled only where it was measured to be free. With Psi and Theta
    # held equal across classes, a 20-iteration first stage ranks the start that
    # wins *first* out of 30 on a growth-mixture benchmark, so the staged
    # search returns the same optimum as running everything to convergence,
    # six times faster. With
    # them free across classes it ranks that start *last* — and lengthening the
    # first stage to 50, 100 or 200 iterations makes it 27th, then 30th, then
    # 30th. The ranking is anti-correlated there rather than merely noisy,
    # because the winning basin is the slow one creeping along the ridge towards
    # the boundary where a variance would go negative, and slow early progress
    # is exactly what a short first stage penalises. No first-stage length fixes
    # that, so the class-free model runs every start to convergence instead:
    # -3221.290 against the -3223.379 a staged search settles for.
    #
    # The model with free residual covariances (several outcomes) whose EM
    # nothing accelerates (`pairs_slow`: something by class, a fixed cell or
    # growth covariates) stages its search the same way, and there the short
    # pass ranks well: each start is handed to the Newton finish after 50 EM
    # iterations anyway, so a slow early climb is not penalised twice. On
    # twelve simulated stress sets of three outcomes over five waves (Psi
    # and Theta by class, pairs by class or shared, growth covariates shared
    # and by class, a class with Psi fixed at zero, 3% and 5% classes, K = 4,
    # n = 350 to 30,000, whole-wave and item-level missingness) the staged
    # search reports the same maximum and estimates as running every start
    # through, wherever that maximum is admissible, at 50 starts and at 20
    # under three seeds; 2-7x faster. On three weakly separated sets both
    # searches report an unreplicated tiny class with a negative or
    # not-positive-definite variance block, warned either way (RECORDS.md,
    # "0.8-9 E2.2: the staged search").
    em_stage1              = if ((plain && identical(psi, "equal") &&
                                  isTRUE(residual_equal)) || pairs_slow)
      list(iter = 20L, frac = 0.2, min_keep = 4L) else NULL,
    # EM crawls along the growth covariance here, 200 to 1,300 iterations per
    # surviving start at n = 30,000, so it is accelerated (.em_squarem(),
    # R/em_core.R) for the model where that was checked on simulated stress
    # sets (weak separation, a 5% class, a slope variance at the boundary,
    # dropout, four classes, unequal spacing): the same maximum and
    # parameters as plain EM to 1e-8, and as many replicated starts or more.
    # Only that model -- a random intercept and slope, Psi and Theta shared
    # by the classes, Theta by occasion, no growth covariates and no class
    # regression; the class-varying model is the ridge case above. And the
    # model with free residual covariances (several outcomes, Psi and Theta
    # shared): on eight simulated stress sets of three outcomes (whole-wave
    # and item-level missingness, weak separation, 4.5% and 8.2% classes,
    # negative residual covariances, K = 2 and 4, n = 30,000) the same
    # maximum and parameters as plain EM to 1e-7, as many replicated starts,
    # and the 30,000-case fit 1.5x faster (RECORDS.md, "Part 54 E2.1").
    em_squarem             = if ((plain &&
                                  identical(random_effects, "intercept_slope") ||
                                  !plain) &&
                                 identical(psi, "equal") && is.null(psi_fixed) &&
                                 isTRUE(residual_equal) &&
                                 (is.null(theta_cov_equal) ||
                                    isTRUE(theta_cov_equal)) &&
                                 identical(residual, "occasion") &&
                                 is.null(growth_covariates)) "unconditional",
    # With Psi free by class the same crawl runs to 2,000-4,600 iterations a
    # start, and SQUAREM there jumps to points where a class's Sigma is nearly
    # singular (on five of seven simulated stress sets it reported a spike
    # 9-35 units above every other start, Psi outside the cone). So a start
    # still climbing after 300 iterations is handed to the Newton-type finish
    # (fit_single_init(), R/em_core.R), as the binary growth mixture's are
    # after 500. On those sets and one of 30,000 cases (RECORDS.md, "Part 74
    # row 14: the hand-over graded") every estimate is plain EM's on seven of
    # the eight; on the n = 400 set the search reports a higher maximum than
    # the one plain EM stopped near; 214 replicated starts over the eight sets
    # against 192, and the 30,000-case fit 7x faster. Handed over at 100 or
    # 50 instead, one set moved to a different maximum. Psi with only its
    # variances by class takes the same hand-over (below).
    em_finish_after        = if (plain && psi %in% c("free", "variances") &&
                                 is.null(psi_fixed) &&
                                 isTRUE(residual_equal) &&
                                 is.null(growth_covariates)) 300L,
    # Where nothing else is estimated alongside (no class regression, no
    # outcome, not a two-step's held measurement model), the finish has the
    # model's exact curvature in closed form (.qn_sn_hessian(),
    # R/qn_scores.R), one pass over the data, and takes Newton steps on it from
    # its first iteration wherever it is negative definite, rebuilt at every
    # point; BHHH steps elsewhere, up to 4 units per coordinate. With that, a
    # start is handed over after 50 EM iterations instead of 300, and its
    # finish is cut off after 25 iterations: Newton reaches a maximum in five
    # to eight, and a start still short of one by then is in a basin that
    # loses (the leading starts are finished again in full, .qn_finish_search()).
    # On the eight stress sets above and one more of 1,000 cases, every
    # estimate is the 300-iteration schedule's on seven; on the 5%-class set
    # the search reports a higher maximum, its small class's intercept
    # variance further below zero; the 30,000-case fit 2x faster and the
    # 1,000-case one 4x. Newton settles each start on the maximum nearest it,
    # so fewer starts reach the reported one: 183 replicated over the eight
    # sets against 214 (40 iterations: 191, 60: 194, each slower)
    # (RECORDS.md, "Part 74 row 14: the closed-form Newton finish").
    #
    # Psi with its variances by class and its covariances shared ("variances")
    # crawls the same way, and takes the same schedule with the finish cut off
    # after 12 iterations. On eight simulated stress sets (weak separation, a
    # 5% class, a slope variance near zero, dropout and missing occasions,
    # unequal spacing, n = 400 and n = 30,000) every search reports the
    # maximum plain EM reports, 18-50x faster; on the n = 400 set plain EM
    # and this schedule stop at the same point, a proper solution; the
    # likelihood rises above it only as a class of six cases closes onto a
    # singular implied covariance, a spike rather than a maximum. On two more
    # sets of 450 cases one search moves to a higher maximum, its 4.5% class's
    # slope variance below zero, warned. 94 replicated starts over the eight
    # sets against 152: a start cut off sooner counts as unreplicated though
    # it was climbing the same hill, and the leading starts are finished
    # again in full. The 30,000-case fit 234 s -> 12.5 s, with 25 iterations
    # 16.8 s (RECORDS.md, "0.8-A36 graded").
    qn_curvature           = if (plain && psi %in% c("free", "variances") &&
                                 is.null(psi_fixed) &&
                                 isTRUE(residual_equal) &&
                                 is.null(growth_covariates))
      list(analytic = TRUE, em_finish_after = 50L,
           start_maxit = if (identical(psi, "variances")) 12L else 25L,
           after = 1L, hessians = 500L, refresh = TRUE, radius = 4)
    # A latent profile model with residual covariances (fit_mixture()'s
    # `residual_covariances`) finishes its leading starts the same way, with
    # the covariance prior's curvature added (.sn_theta_prior_gh()). The
    # generic finish rebuilt an n x p score matrix at every point and was 92%
    # of a 30,000-case Type 4 fit (RECORDS.md, "0.8-A23 slice 1").
    else if (isTRUE(theta_prior) && !isTRUE(theta_prior_resid) &&
             !length(r_cols) && is.null(growth_covariates))
      list(analytic = TRUE, after = 1L, hessians = 500L, refresh = TRUE,
           radius = 4)
    # And so does a growth model with free residual covariances (several
    # outcomes), whatever is shared by the classes and with growth
    # covariates: its generic finish differenced the scores, 2p passes over
    # every pattern of missingness per Hessian, and was 98% of a start on a
    # set with 280 patterns (RECORDS.md, "0.8-9 E2.2"). Where nothing
    # accelerates its EM (anything by class, a fixed cell, growth covariates)
    # a start still climbing after 50 iterations is handed to that finish
    # as above: a losing start crawled 650 EM iterations, 25x a winning one.
    else if (!plain && length(r_cols))
      c(list(analytic = TRUE, after = 1L, hessians = 500L, refresh = TRUE,
             radius = 4),
        if (pairs_slow) list(em_finish_after = 50L, start_maxit = 25L)),
    # Its M-step takes one Newton step on Q (a generalised EM step: Q still
    # rises, by step halving) instead of solving it, a third faster a start
    # for the same EM iterations and maxima (RECORDS.md, "0.8-9 E2.2"). So
    # does a multiple-group profile model with residual covariances, on
    # seven simulated stress sets (groups of unequal size, weak separation,
    # a 7% class, MAR and MCAR gaps, n = 400 to 30,000) to the same maxima
    # and estimates as solving Q. Not each group's own fit for the warm
    # start: there the single step moved which maximum a group's fit
    # reached, and on the weakly separated set the search then found its
    # best maximum half as often (RECORDS.md, "0.8-A23 group speed: the warm
    # start and the covariance step").
    cov_newton_maxit       = if (pairs_slow || isTRUE(group_padded) ||
                                 is.numeric(group_padded)) 1L
  )
  # The group-padded data's block width (.sn_complete_moments_blocks()).
  if (is.numeric(group_padded) && length(group_padded) == 1L &&
      group_padded >= 1 && nrow(design) %% group_padded == 0)
    state$group_J <- as.integer(group_padded)
  # And it searches in two stages, every start for 20 iterations and the best
  # fifth to convergence: on the eight stress sets the same maximum and
  # estimates as running every start through (and as handing starts to the
  # finish after 50 iterations), the 30,000-case Type 4 fit 3x faster
  # (RECORDS.md, "0.8-A23 slice 1").
  if (isTRUE(theta_prior) && !isTRUE(theta_prior_resid) && !length(r_cols))
    state$em_stage1 <- list(iter = 20L, frac = 0.2, min_keep = 4L)  # A multiple-group profile model fitted as one emission on the group-padded
  # data (.lpa_cov_group_setup(), R/lpa_covariances.R): the covariance prior
  # centred on every group's data (`prior_s2`) at 1 / G of its strength
  # (`prior_scale`), and the cells held equal across groups (`ties`: label
  # matrices of alpha, theta and theta_cov's shapes, R/sn_constraints.R).
  state$theta_prior_s2    <- prior_s2
  state$theta_prior_scale <- prior_scale
  class(state) <- c("structured_normal", "emission")
  if (!is.null(ties) && any(vapply(ties, function(L) any(!is.na(L)), logical(1))))
    state$sn_ties <- list(grids = .sn_cons_grids(state, list(), ties))
  # A factor mixture (fit_mixture(factors = ), R/factor_mixture.R): the
  # factors' columns of the design are estimated loadings.
  if (!is.null(factor_spec)) state <- .fmm_state(state, factor_spec)
  # A second-order growth model (fit_gmm(second_order = ),
  # R/second_order.R): the first-order factors' means and covariance follow
  # the second-order growth.
  if (!is.null(sog_spec)) state <- .sog_state(state, sog_spec)
  state
}

# ------------------------------------------------------------------------------
# Internals
# ------------------------------------------------------------------------------

# Cases grouped by which occasions they observe.
#
# Every quantity this emission needs — the marginal covariance to invert, the
# conditional mean and variance of the random effects, the design used in the
# growth-mean update — depends on the case only through its set of observed
# occasions. Grouping first means one Cholesky per (class, pattern) instead of
# one per (class, case), which is what makes FIML here no more expensive than
# complete data when attrition is monotone (T + 1 patterns, not n).
#
# The grouping is a function of the data alone and every E- and M-step asks
# for it, so the last one is kept (.one_hot_memo(), R/categorical.R): building
# the key was a third of a growth mixture's time at n = 30,000. Data above 1e7
# cells are not kept, so a very large fit does not leave its matrix pinned.
.sn_patterns <- function(X) {
  if (length(X) > 1e7) return(.sn_patterns_build(X))
  .one_hot_memo("sn_patterns", X, NULL, NULL, function() .sn_patterns_build(X))
}

.sn_patterns_build <- function(X) {
  obs <- !is.na(X)
  key <- do.call(paste0, as.data.frame(obs + 0L))
  ukey <- unique(key)
  lapply(ukey, function(k) {
    rows <- which(key == k)
    cols <- which(obs[rows[1L], ])
    # The pattern's own block of the data, cut out once: every E- and M-step
    # reads it, and cutting it from X each time was most of their cost.
    Y <- X[rows, cols, drop = FALSE]
    # And `W`: every case's squares and cross-products of its observed
    # occasions, one column per cell of the upper triangle (`ut`), then the
    # occasions themselves, all about the pattern's own means `cm` so that no
    # quadratic form below is a small difference of large sums. A quadratic
    # form in the data is then one product with W, for every class at once:
    # the log-density's, and the moment M-step's weighted totals.
    ut <- which(upper.tri(diag(length(cols)), diag = TRUE), arr.ind = TRUE)
    cm <- colMeans(Y)
    Yc <- Y - rep(cm, each = length(rows))
    W  <- cbind(Yc[, ut[, 1L], drop = FALSE] * Yc[, ut[, 2L], drop = FALSE], Yc)
    list(rows = rows, cols = cols, Y = Y, W = W, ut = ut, cm = cm, key = k)
  })
}

# Sigma_k = Lambda_r Psi_k Lambda_r' + Theta_k, the marginal covariance of a
# class's repeated measures.
.sn_sigma <- function(ms, k) {
  S <- .sn_theta_matrix(ms, k)
  if (length(ms$r_cols)) {
    Lr <- .sn_design(ms, k)[, ms$r_cols, drop = FALSE]
    S  <- S + Lr %*% ms$parameters$psi[[k]] %*% t(Lr)
  }
  (S + t(S)) / 2
}

# Theta_k as a matrix: the residual variances on the diagonal and, where the
# state carries `theta_pairs`, the free residual covariances in their cells.
.sn_theta_matrix <- function(ms, k,
                             theta = ms$parameters$theta[k, ],
                             cov = ms$parameters$theta_cov[k, ]) {
  S <- diag(theta, nrow = length(theta))
  pr <- ms$theta_pairs
  if (!is.null(pr)) {
    S[pr] <- cov
    S[pr[, 2:1, drop = FALSE]] <- cov
  }
  S
}

# Cholesky factor, with a ridge as a last resort.
#
# Theta is floored strictly above zero and Psi is a sum of outer products, so
# Sigma is positive definite by construction and this normally returns on the
# first try. The ridge exists so that a numerically borderline class degrades
# into a slightly over-dispersed one rather than aborting the whole fit.
# Whether the free residual covariances are shared by the classes. A state
# built before the flag existed follows its variances.
.sn_cov_equal <- function(ms)
  if (is.null(ms$theta_cov_equal)) isTRUE(ms$theta_equal) else
    isTRUE(ms$theta_cov_equal)

# The variance prior of the latent profile model (m_step.gaussian_diag(),
# R/gaussian.R) carried to a full residual covariance matrix: alpha / K
# pseudo-cases per class, at the items' observed marginal variances and zero
# covariance -- a truncated inverse-Wishart, without the -((K + 1) / 2) log|Sigma|
# normalising term, so that alpha = 0 is plain maximum likelihood. On a
# diagonal matrix it is the diagonal model's prior exactly, so a model with no
# free covariance reproduces gaussian_diag; on a full one it bounds the
# likelihood a class with free variances and covariances would otherwise
# climb without limit, onto a flat direction of its data. NULL when the state
# does not ask for it or the constant is zero.
.sn_theta_prior <- function(ms, X, weights) {
  if (!isTRUE(ms$theta_prior)) return(NULL)
  a <- .bayes_alpha(ms, "variances")
  if (!(a > 0)) return(NULL)
  list(c = a / ms$n_components * (ms$theta_prior_scale %||% 1),
       s2 = ms$theta_prior_s2 %||% ms$prior_marginals$s2 %||%
         .sn_prior_centre(ms, X, weights))
}

# The centre the variance prior is put at when nothing fixes it from outside:
# each item's own variance for a profile model; for a growth model's residual
# variances (`theta_prior_resid`) the pooled variance of every observed record,
# the one variance of the outcome in long format.
.sn_prior_centre <- function(ms, X, weights = NULL)
  if (isTRUE(ms$theta_prior_resid)) .pooled_var(X, weights) else
    .marginal_var(X, weights)

# The matrix the variance prior is priced on: the class's whole covariance for
# a profile model, its residual part alone for a growth model.
.sn_prior_sigma <- function(ms, k)
  if (isTRUE(ms$theta_prior_resid)) .sn_theta_matrix(ms, k) else
    .sn_sigma(ms, k)

# Its log-prior kernel at the state's parameters (no normalising constant).
.sn_theta_log_prior <- function(ms, s2) {
  if (!isTRUE(ms$theta_prior)) return(0)
  a <- .bayes_alpha(ms, "variances") * (ms$theta_prior_scale %||% 1)
  if (!(a > 0)) return(0)
  s2 <- ms$theta_prior_s2 %||% s2
  K <- ms$n_components
  val <- 0
  for (k in seq_len(K)) {
    S  <- .sn_prior_sigma(ms, k)
    ch <- tryCatch(chol(S), error = function(e) NULL)
    if (is.null(ch)) return(-Inf)
    val <- val - 0.5 * (a / K) *
      (2 * sum(log(diag(ch))) + sum(diag(chol2inv(ch)) * s2))
  }
  val
}

# Its gradient and Hessian over .qn_pack_sn()'s coordinates, for the finish
# (.qn_flat_prior_gh(), .qn_sn_hessian_hook(), R/qn_*.R). Per class, with
# Si = Sigma^-1, D = diag(s2), c = alpha / K and H = c (Si D Si - Si) / 2, a
# coordinate moving Sigma by D_a has gradient tr(H D_a), and two of them
#
#   c tr(Si D_a Si D_b) / 2 - c tr(Si D_a Si D_b Si D) + [a = b] tr(H D_aa)
#
# -- the normal Hessian of .qn_sn_hessian() with c pseudo-cases whose cross-
# product is c D about the class mean, so with no mean terms. A log standard
# deviation moves Sigma by 2 theta_t e_t e_t' (and by 4 theta_t e_t e_t' in its
# own second derivative), a residual covariance by e_s e_t' + e_t e_s'.
# Coordinates a constraint shares collect every class's terms. NULL when the
# state carries no prior.
.sn_theta_prior_gh_full <- function(ms, s2) {
  if (!isTRUE(ms$theta_prior)) return(NULL)
  a <- .bayes_alpha(ms, "variances") * (ms$theta_prior_scale %||% 1)
  s2 <- ms$theta_prior_s2 %||% s2
  np <- length(.qn_pack_sn_full(ms)$par)
  g <- numeric(np); H <- matrix(0, np, np)
  if (!(a > 0)) return(list(g = g, H = H))
  # A factor mixture's Sigma moves with its loadings and Psi as well, which
  # this walk does not cover: NULL, so the finish differences the prior.
  if (!is.null(ms$fmm)) return(NULL)
  K <- ms$n_components; c <- a / K
  Tn <- nrow(ms$design); D <- diag(s2, Tn)
  lo <- .qn_sn_layout(ms); pr <- ms$theta_pairs
  one_col <- length(lo$th$cols) == 1L
  for (k in seq_len(K)) {
    # A prior on the residual matrix alone (`theta_prior_resid`) is priced
    # there and moves with the residual coordinates only; a prior on the
    # whole Sigma moves with Psi's too (below).
    Sig <- .sn_prior_sigma(ms, k)
    ch  <- tryCatch(chol(Sig), error = function(e) NULL)
    if (is.null(ch)) return(NULL)
    Si <- chol2inv(ch)
    th <- ms$parameters$theta[k, ]
    # A variance carried as itself (`theta_nat`) moves Sigma by e_t e_t'.
    d1 <- if (isTRUE(ms$theta_nat)) rep(1, Tn) else 2 * th
    d2 <- if (isTRUE(ms$theta_nat)) rep(0, Tn) else 4 * th
    tr <- if (lo$nr == 1L) 1L else k
    id <- integer(0); Dl <- list(); D2 <- list()
    if (one_col) {
      id <- lo$off_th + tr; Dl <- list(diag(d1, Tn)); D2 <- list(diag(d2, Tn))
    } else for (t in seq_len(Tn)) {
      E <- matrix(0, Tn, Tn); E[t, t] <- 1
      id <- c(id, lo$off_th + (t - 1L) * lo$nr + tr)
      Dl[[length(Dl) + 1L]] <- d1[t] * E
      D2[[length(Dl)]] <- d2[t] * E
    }
    if (!is.null(pr)) for (j in seq_len(nrow(pr))) {
      E <- matrix(0, Tn, Tn); E[pr[j, 1L], pr[j, 2L]] <- E[pr[j, 2L], pr[j, 1L]] <- 1
      id <- c(id, lo$off_pc + (j - 1L) * lo$ncr + (if (lo$ncr == 1L) 1L else k))
      Dl[[length(Dl) + 1L]] <- E
      D2[[length(Dl)]] <- matrix(0, Tn, Tn)
    }
    # A growth model whose prior is on the whole Sigma: its Psi coordinates
    # move Sigma too, linearly, by D_b as .qn_sn_hessian_full() builds it.
    if (length(ms$r_cols) && !isTRUE(ms$theta_prior_resid)) {
      Lr <- ms$design[, ms$r_cols, drop = FALSE]
      pc <- lo$psi_col(k)
      for (j in which(!is.na(pc))) {
        a1 <- lo$li[j, 1L]; b1 <- lo$li[j, 2L]
        id <- c(id, lo$off_psi + pc[j])
        Dl[[length(Dl) + 1L]] <- lo$fl[j] *
          (tcrossprod(Lr[, a1], Lr[, b1]) + tcrossprod(Lr[, b1], Lr[, a1]))
        D2[[length(Dl)]] <- matrix(0, Tn, Tn)
      }
    }
    Hk  <- c * (Si %*% D %*% Si - Si) / 2
    # Every pair of directions at once: with the directions stacked as the
    # columns of vec(D_a), sum(X * t(Y)) is vec(X)' vec(Y') and the transpose
    # of a vec is a fixed permutation of its cells (`tp`).
    nd <- length(Dl)
    V  <- matrix(unlist(Dl), Tn * Tn, nd)
    SD <- matrix(Si %*% matrix(V, Tn), Tn * Tn, nd)
    SDD <- matrix(0, Tn * Tn, nd)
    SiD <- Si %*% D
    for (j in seq_len(nd)) SDD[, j] <- matrix(SD[, j], Tn) %*% SiD
    tp <- as.vector(t(matrix(seq_len(Tn * Tn), Tn)))
    M  <- c / 2 * crossprod(SD, SD[tp, , drop = FALSE]) -
      c * crossprod(SD, SDD[tp, , drop = FALSE])
    M[lower.tri(M)] <- t(M)[lower.tri(M)]
    diag(M) <- diag(M) + crossprod(matrix(unlist(D2), Tn * Tn, nd), as.vector(Hk))[, 1L]
    gk <- crossprod(V, as.vector(Hk))[, 1L]
    if (!anyDuplicated(id)) {
      g[id] <- g[id] + gk
      H[id, id] <- H[id, id] + M
    } else {
      A <- matrix(0, nd, np); A[cbind(seq_len(nd), id)] <- 1
      g <- g + as.vector(crossprod(A, gk))
      H <- H + crossprod(A, M %*% A)
    }
  }
  list(g = g, H = H)
}

.sn_chol <- function(S) {
  ch <- tryCatch(chol(S), error = function(e) NULL)
  if (!is.null(ch)) return(ch)
  d <- mean(diag(S))
  for (eps in c(1e-8, 1e-6, 1e-4, 1e-2)) {
    ch <- tryCatch(chol(S + diag(eps * d, nrow(S))), error = function(e) NULL)
    if (!is.null(ch)) return(ch)
  }
  NULL
}

# Each (class, pattern) cell's factor of Sigma_k[cols, cols] and its inverse,
# exactly as .sn_chol() and chol2inv() give them: `f[[k]][[j]]` is list(ch, P)
# for pattern j of `pats`, or NULL where the pattern observes nothing or
# .sn_chol() finds no factor. The cost on many patterns of missingness was
# never the factorisations (a 5 x 5 one takes half a microsecond) but the
# call overhead around each: .sn_chol()'s own tryCatch() was 7.4 of its 7.9
# microseconds. So a class's cells are factored in one sweep under one
# handler, and only a class where some block fails is swept again cell by
# cell through .sn_chol(), with its ridge. The E-step, the M-step after it
# and the finish's curvature at the same point read the same cells, so the
# last few sweeps are kept, keyed by the classes' Sigma and the patterns'
# observed sets. Data above 1e7 cells are not kept, as in .sn_patterns().
.sn_factor_cache <- new.env(parent = emptyenv())

.sn_factors <- function(Sig, pats, X) {
  if (length(X) > 1e7) return(.sn_factors_build(Sig, pats))
  keys <- vapply(pats, `[[`, "", "key")
  hits <- .sn_factor_cache$hits
  for (i in seq_along(hits)) {
    h <- hits[[i]]
    if (identical(h$Sig, Sig) && identical(h$keys, keys)) {
      if (i > 1L) .sn_factor_cache$hits <- c(hits[i], hits[-i])
      return(h$f)
    }
  }
  f <- .sn_factors_build(Sig, pats)
  .sn_factor_cache$hits <- c(list(list(Sig = Sig, keys = keys, f = f)),
                             hits)[seq_len(min(length(hits) + 1L, 4L))]
  f
}

.sn_factors_build <- function(Sig, pats) {
  lapply(Sig, function(S) {
    out <- tryCatch(lapply(pats, function(pt) {
      if (!length(pt$cols)) return(NULL)
      ch <- chol(S[pt$cols, pt$cols, drop = FALSE])
      list(ch = ch, P = chol2inv(ch))
    }), error = function(e) NULL)
    if (!is.null(out)) return(out)
    lapply(pats, function(pt) {
      if (!length(pt$cols)) return(NULL)
      ch <- .sn_chol(S[pt$cols, pt$cols, drop = FALSE])
      if (is.null(ch)) NULL else list(ch = ch, P = chol2inv(ch))
    })
  })
}

# Where each class's p x (1 + m) coefficient block sits in the joint system,
# as a p x (1 + m) matrix of global indices in vec order.
#
# The intercepts alpha_1..alpha_K come first, one p-block per class, and the
# shared Gamma follows as a single p*m block that every class points into. That
# pointing is the constraint: a class contributes to the same equations the
# others do, which is what makes the solution the constrained MLE rather than an
# average of unconstrained ones.
.sn_coef_index <- function(K, p, m) {
  lapply(seq_len(K), function(k) {
    I <- matrix(0L, p, m + 1L)
    I[, 1L] <- (k - 1L) * p + seq_len(p)
    I[, -1L] <- K * p + seq_len(p * m)
    I
  })
}

# Smallest residual variance allowed. Same role as the 1e-6 floor the diagonal
# Gaussian emission applies: a class that fitted its members exactly would
# otherwise claim infinite density and swallow the sample.
.sn_theta_floor <- 1e-6

# Residual variances that may cross zero. A growth model's EM keeps each
# residual variance positive (its update is a sum of squares, and the finish
# packs it as a log standard deviation), but the likelihood needs only every
# class's Sigma positive definite, and its maximum can put a residual variance
# a little below zero (a Heywood case). Once a free residual variance comes
# within `.sog_theta_edge` of its column's variance the state carries
# `theta_nat`: from then on the M-step is the edge step (.sn_cov_step()) with
# the variances on their own scale, the finish packs them as they are
# (`free`), and every line search refuses a point where some class's Sigma is
# not positive definite (log_likelihood() scores it NaN). A fit whose residual
# variances stay away from zero never switches and moves exactly as before.
# Not on the profile route without random effects or residual covariances,
# where Sigma is diagonal and a variance below zero is never admissible.
.sn_to_natural <- function(ms, X) {
  if (isTRUE(ms$theta_nat) || (!length(ms$r_cols) && is.null(ms$theta_pairs)) ||
      is.null(ms$parameters$theta))
    return(ms)
  Tn <- nrow(ms$design)
  th <- ms$parameters$theta
  cg <- .sn_cons(ms)
  free <- if (is.null(cg)) matrix(TRUE, nrow(th), ncol(th)) else !is.na(cg$theta$slot)
  vv <- apply(X[, seq_len(Tn), drop = FALSE], 2, stats::var, na.rm = TRUE)
  vv[!is.finite(vv) | vv <= 0] <- 1
  low <- sweep(th, 2, .sog_theta_edge * vv, "<")
  if (!any(free & low)) return(ms)
  ms$theta_nat <- TRUE
  ms
}

# Whether Sigma stays at least `.sn_theta_floor` inside the positive definite
# cone (its smallest eigenvalue at or above the floor). On the log scale a
# residual variance never fell below the floor, which kept every class's
# Sigma that far inside; once the variances may cross zero the same margin is
# asked of Sigma itself. Without it a class that closes onto cases tied at
# one value (the one-score condition, R/one_score.R) drove its Sigma to
# exact singularity, where the likelihood does not exist.
.sn_pd_margin <- function(S, m = .sn_theta_floor)
  !is.null(tryCatch(chol((S + t(S)) / 2 - diag(m, nrow(S))),
                    error = function(e) NULL))

# The warning for residual variances estimated below zero, which a fit whose
# residual variances may cross zero (R/second_order.R, `.sog_to_natural()`)
# can report: the columns, their values, and what to do about them. `items`:
# the outcomes are a factor mixture's items rather than occasions, so the
# second remedy ties the item's residual variance to other items'.
.sn_theta_negative_message <- function(cols, values, items = FALSE,
                                       growth = FALSE) {
  what <- .warn_list(sprintf("%s (%s)", cols, format(signif(values, 2))), 2L,
                     "the residual variances")
  paste0(if (length(cols) == 1L) "The residual variance of " else
           "The residual variances of ", what,
         if (length(cols) == 1L) " is" else " are", " estimated below zero. The fit is ",
         "valid, but this is no readable variance. To fix it at zero: a ",
         if (growth) "`fix` row parameter = \"residual_variance\", item = \"" else
           "`constraints` row parameter = \"variance\", item = \"",
         sub(" in class [0-9]+$", "", cols[1L]), "\", value = 0; or tie it to ",
         if (items) "a similar item's" else "the same outcome at other occasions",
         " with a shared `label`. See ?variance_warnings.")
}

# Symmetrise Psi and clip its eigenvalues at zero.
#
# The M-step update is a weighted sum of outer products plus a posterior
# variance, so it is positive semi-definite in exact arithmetic; this removes
# the asymmetry and the small negative eigenvalues that accumulate in floating
# point. A tiny positive floor rather than zero, because a growth factor whose
# variance reaches exactly zero can never leave — it contributes nothing to the
# conditional mean of the random effects, so no later iteration can revive it.
.sn_psi_pd <- function(P) {
  if (!length(P)) return(P)
  P <- (P + t(P)) / 2
  ev <- eigen(P, symmetric = TRUE)
  if (min(ev$values) < 1e-8) {
    ev$values <- pmax(ev$values, 1e-8)
    P <- ev$vectors %*% diag(ev$values, nrow(P)) %*% t(ev$vectors)
    P <- (P + t(P)) / 2
  }
  P
}

# Which Psi form a state carries. A state built before `psi_type` existed knew
# only the two forms `psi_equal` distinguishes.
.sn_psi_type <- function(ms)
  ms$psi_type %||% (if (isTRUE(ms$psi_equal)) "equal" else "free")

# The Psi update under psi = "variances": class-specific variances, one set of
# covariances shared by every class.
#
# The Psi part of the expected complete-data log-likelihood is
#
#     Q(Psi) = -1/2 sum_k n_k [ log|Psi_k| + tr(Psi_k^{-1} S_k) ],
#
# with S_k = psi_num_k / n_k the class's expected cross-product of the random
# effects. Free across classes it is maximised by Psi_k = S_k and held equal by
# the pooled S; with only the covariances shared there is no closed form, so the
# maximum is found numerically. Its gradient is n_k/2 (Psi^-1 S Psi^-1 - Psi^-1),
# taken element by element on each class's diagonal and summed over classes for
# the shared off-diagonal. The variances are searched on the log scale, and a
# point where some Psi_k is not positive definite scores as infinitely bad, so
# the update stays inside the cone: log|Psi_k| is a barrier there. The result is
# taken only if Q rises from where the iteration came in, which is what keeps EM
# monotone (a generalised EM step).
.sn_psi_variances <- function(psi_num, psi_den, psi_old) {
  K <- length(psi_old); q <- nrow(psi_old[[1L]])
  live <- psi_den > 1e-8
  if (!any(live)) return(psi_old)
  S  <- lapply(seq_len(K), function(k)
    if (live[k]) psi_num[[k]] / psi_den[k] else psi_old[[k]])
  lt <- which(lower.tri(diag(q)), arr.ind = TRUE)
  nc <- nrow(lt)

  build <- function(v) {
    D <- matrix(exp(v[seq_len(K * q)]), K, q)
    C <- v[K * q + seq_len(nc)]
    lapply(seq_len(K), function(k) {
      P <- diag(D[k, ], q)
      P[lt] <- C; P[lt[, 2:1, drop = FALSE]] <- C
      P
    })
  }
  negQ <- function(v) {
    out <- 0
    P <- build(v)
    for (k in which(live)) {
      ch <- tryCatch(chol(P[[k]]), error = function(e) NULL)
      if (is.null(ch)) return(1e100)
      out <- out + 0.5 * psi_den[k] *
        (2 * sum(log(diag(ch))) + sum(diag(chol2inv(ch) %*% S[[k]])))
    }
    out
  }
  grad <- function(v) {
    P <- build(v)
    gd <- matrix(0, K, q); gc <- numeric(nc)
    for (k in which(live)) {
      Pi <- tryCatch(chol2inv(chol(P[[k]])), error = function(e) NULL)
      if (is.null(Pi)) return(rep(0, length(v)))
      G <- 0.5 * psi_den[k] * (Pi %*% S[[k]] %*% Pi - Pi)
      gd[k, ] <- diag(G) * diag(P[[k]])
      gc <- gc + 2 * G[lt]
    }
    -c(as.vector(gd), gc)
  }

  P0 <- lapply(psi_old, function(P) (P + t(P)) / 2)
  v0 <- c(as.vector(t(vapply(P0, function(P) log(pmax(diag(P), 1e-8)),
                             numeric(q)))),
          Reduce(`+`, lapply(seq_len(K), function(k)
            psi_den[k] * P0[[k]][lt])) / sum(psi_den))
  f0 <- negQ(v0)
  if (f0 < 1e100) {
    nw <- .sn_psi_variances_newton(S, psi_den, live, build(v0), lt)
    if (!is.null(nw)) return(nw)
  }
  res <- tryCatch(stats::optim(v0, negQ, grad, method = "BFGS",
                               control = list(maxit = 100L, reltol = 1e-12)),
                  error = function(e) NULL)
  if (is.null(res) || !is.finite(res$value) || res$value >= f0 ||
      res$value >= 1e100) {
    # The entry point itself may not carry the structure yet (a start, or a
    # state the finish moved outside the cone); fall back to it projected.
    return(if (is.finite(f0) && f0 < 1e100) build(v0) else psi_old)
  }
  build(res$par)
}

# The same maximum by Newton's method, which is what .sn_psi_variances() tries
# first. Q is a sum over classes of -n_k/2 (log|Psi_k| + tr(Psi_k^-1 S_k)), and
# moving Psi_k along a symmetric direction E changes it at rate tr(G_k E) with
# G_k = n_k/2 (Psi_k^-1 S_k Psi_k^-1 - Psi_k^-1), at curvature
#
#   n_k/2 [tr(Psi^-1 E Psi^-1 E') - 2 tr(Psi^-1 E Psi^-1 S Psi^-1 E')]
#
# along E and E'. The coordinates are each class's variances and the shared
# covariances, on their own scale (a variance's direction is a unit on its
# diagonal cell, a covariance's a unit on both off-diagonal cells). EM hands
# over a point next to the maximum after its first few iterations, so one to
# three steps reach it, against the dozens of function calls a general
# optimiser spends. Each step is halved until Q rises and every Psi_k stays
# positive definite, so the update keeps EM monotone and inside the cone, as the
# general search does. NULL where the curvature is not negative definite or no
# step rises within `maxit`; the caller then runs the general search.
.sn_psi_variances_newton <- function(S, psi_den, live, P_start, lt, maxit = 30L) {
  K <- length(S); q <- nrow(S[[1L]]); nc <- nrow(lt); nd <- K * q
  # Basis directions of one class's Psi, vectorised as the columns of Dm: q
  # variances, then nc covariances. With them the gradient is Dm' vec(G) and
  # the curvature n/2 Dm' (Pi x Pi - A x Pi - Pi x A) Dm, x the Kronecker
  # product, since tr(X E Y E') = vec(E)' (Y' x X) vec(E').
  Dm <- matrix(0, q * q, q + nc)
  Dm[cbind((seq_len(q) - 1L) * q + seq_len(q), seq_len(q))] <- 1
  Dm[cbind((lt[, 2L] - 1L) * q + lt[, 1L], q + seq_len(nc))] <- 1
  Dm[cbind((lt[, 1L] - 1L) * q + lt[, 2L], q + seq_len(nc))] <- 1
  idx <- function(k) c((seq_len(q) - 1L) * K + k, nd + seq_len(nc))
  build <- function(th) lapply(seq_len(K), function(k) {
    P <- diag(th[(seq_len(q) - 1L) * K + k], q)
    P[lt] <- th[nd + seq_len(nc)]; P[lt[, 2:1, drop = FALSE]] <- th[nd + seq_len(nc)]
    P
  })
  # Q, its gradient and curvature at th; NULL outside the cone.
  eval_at <- function(th, deriv) {
    P <- build(th); f <- 0
    g <- numeric(nd + nc); H <- matrix(0, nd + nc, nd + nc)
    for (k in which(live)) {
      ch <- tryCatch(chol(P[[k]]), error = function(e) NULL)
      if (is.null(ch)) return(NULL)
      Pi <- chol2inv(ch); n <- psi_den[k]
      f <- f - 0.5 * n * (2 * sum(log(diag(ch))) + sum(Pi * S[[k]]))
      if (!deriv) next
      A  <- Pi %*% S[[k]] %*% Pi
      ii <- idx(k)
      g[ii] <- g[ii] + 0.5 * n * crossprod(Dm, as.vector(A - Pi))
      H[ii, ii] <- H[ii, ii] + 0.5 * n *
        crossprod(Dm, (kronecker(Pi, Pi - A) - kronecker(A, Pi)) %*% Dm)
    }
    list(f = f, g = g, H = H)
  }
  th <- c(as.vector(t(vapply(P_start, diag, numeric(q)))), P_start[[1L]][lt])
  # Only the live classes' variances and the covariances move.
  act <- c(as.vector(outer(which(live), (seq_len(q) - 1L) * K, `+`)), nd + seq_len(nc))
  cur <- eval_at(th, TRUE)
  if (is.null(cur)) return(NULL)
  for (it in seq_len(maxit)) {
    Hn <- -cur$H[act, act, drop = FALSE]
    ch <- tryCatch(chol(Hn), error = function(e) NULL)
    d <- if (!is.null(ch)) backsolve(ch, forwardsolve(t(ch), cur$g[act])) else {
      # Away from the maximum the curvature can point the wrong way along
      # some direction; its eigenvalues are then taken by size (a modified
      # Newton step), which still points uphill.
      ev <- eigen((Hn + t(Hn)) / 2, symmetric = TRUE)
      lam <- pmax(abs(ev$values), 1e-8 * max(abs(ev$values)))
      if (!all(is.finite(lam)) || max(lam) <= 0) return(NULL)
      ev$vectors %*% (crossprod(ev$vectors, cur$g[act]) / lam)
    }
    dec <- sum(cur$g[act] * d)
    if (dec <= 1e-14 * (abs(cur$f) + 1)) return(build(th))
    s <- 1; nxt <- NULL
    for (h in 1:30) {
      t1 <- th; t1[act] <- th[act] + s * d
      v <- eval_at(t1, FALSE)
      if (!is.null(v) && v$f >= cur$f) { nxt <- t1; break }
      s <- s / 2
    }
    if (is.null(nxt)) return(NULL)
    th <- nxt; cur <- eval_at(th, TRUE)
  }
  NULL
}

# Fixed Psi elements (fit_gmm(fix = )).
#
# Every class's lower triangle is laid out as a K x nl table of slots. A slot
# either reads a free parameter -- shared across classes the way psi_type says:
# all of them under "equal", the covariances under "variances", none under
# "free" -- or holds the value the user fixed. Under "equal" a free element is
# therefore shared by exactly the classes where it is free, so a class that
# fixes its slope variance at zero keeps the intercept variance of the others.
# A growth factor whose variance is fixed at zero (its covariances must be too;
# fit_gmm() checks) is not random in that class at all: it drops out of the
# class's Psi, which is the "active" block every Psi computation uses.
.sn_psi_slots <- function(ms) {
  K  <- as.integer(ms$n_components); q <- length(ms$r_cols)
  li <- which(lower.tri(diag(q), diag = TRUE), arr.ind = TRUE)
  nl <- nrow(li); dg <- li[, 1L] == li[, 2L]
  key <- t(vapply(seq_len(K), function(k) switch(.sn_psi_type(ms),
    equal = seq_len(nl),
    free  = (k - 1L) * nl + seq_len(nl),
    variances = { v <- integer(nl)
                  v[dg]  <- (k - 1L) * q + li[dg, 1L]
                  v[!dg] <- K * q + seq_len(sum(!dg)); v }), integer(nl)))
  key <- matrix(key, K, nl)
  fixed <- matrix(NA_real_, K, nl)
  if (!is.null(ms$psi_fixed))
    for (k in seq_len(K)) fixed[k, ] <- ms$psi_fixed[[k]][li]
  key[!is.na(fixed)] <- NA_integer_
  # Renumbered only when something is fixed, so an ordinary state keeps the
  # layout (and the arithmetic) it always had.
  id <- if (all(is.na(fixed))) key else
    matrix(match(key, unique(as.vector(t(key))[!is.na(as.vector(t(key)))])),
           K, nl)
  active <- lapply(seq_len(K), function(k)
    which(!(dg & !is.na(fixed[k, ]) & fixed[k, ] == 0)[dg]))
  list(li = li, dg = dg, id = id, fixed = fixed, n = max(0L, id, na.rm = TRUE),
       active = active)
}

# The K matrices a vector of free values describes, `scale` multiplying each
# slot (the finish's units; 1 on the natural scale).
.sn_psi_build <- function(sl, v, scale = 1) {
  # No random effect (a latent profile model with residual covariances): K
  # empty matrices, which every reader multiplies by an empty Lambda_r.
  if (!nrow(sl$li)) return(rep(list(matrix(0, 0, 0)), nrow(sl$id)))
  q <- max(sl$li); scale <- rep_len(scale, nrow(sl$li))
  lapply(seq_len(nrow(sl$id)), function(k) {
    x <- v[sl$id[k, ]] * scale
    f <- is.na(sl$id[k, ]); x[f] <- sl$fixed[k, f]
    P <- matrix(0, q, q); P[sl$li] <- x
    P + t(P) - diag(diag(P), q)
  })
}

# Pin the fixed elements (starting values, and after anything that moved them).
.sn_psi_apply_fixed <- function(ms) {
  if (is.null(ms$psi_fixed) || !length(ms$r_cols)) return(ms)
  for (k in seq_along(ms$parameters$psi)) {
    P <- ms$parameters$psi[[k]]; F <- ms$psi_fixed[[k]]
    P[!is.na(F)] <- F[!is.na(F)]
    ms$parameters$psi[[k]] <- P
  }
  ms
}

# The Psi update with fixed elements: the Q of .sn_psi_variances() over each
# class's active block, maximised in the free slots (variances on the log
# scale) and kept only if Q rises, so EM stays monotone.
.sn_psi_constrained <- function(psi_num, psi_den, psi_old, sl) {
  K <- length(psi_old)
  live <- psi_den > 1e-8
  if (!any(live) || sl$n == 0L) return(psi_old)
  S <- lapply(seq_len(K), function(k)
    if (live[k]) psi_num[[k]] / psi_den[k] else psi_old[[k]])
  li <- sl$li; dg <- sl$dg
  is_var <- vapply(seq_len(sl$n), function(i)
    any(dg[col(sl$id)[which(sl$id == i)]]), logical(1))
  to_nat <- function(v) { v[is_var] <- exp(v[is_var]); v }

  negQ <- function(v) {
    P <- .sn_psi_build(sl, to_nat(v)); out <- 0
    for (k in which(live)) {
      a <- sl$active[[k]]; if (!length(a)) next
      ch <- tryCatch(chol(P[[k]][a, a, drop = FALSE]), error = function(e) NULL)
      if (is.null(ch)) return(1e100)
      out <- out + 0.5 * psi_den[k] * (2 * sum(log(diag(ch))) +
        sum(chol2inv(ch) * S[[k]][a, a, drop = FALSE]))
    }
    out
  }
  grad <- function(v) {
    w <- to_nat(v); P <- .sn_psi_build(sl, w); g <- numeric(sl$n)
    for (k in which(live)) {
      a <- sl$active[[k]]; if (!length(a)) next
      Pi <- tryCatch(chol2inv(chol(P[[k]][a, a, drop = FALSE])),
                     error = function(e) NULL)
      if (is.null(Pi)) return(rep(0, sl$n))
      G <- matrix(0, nrow(P[[k]]), ncol(P[[k]]))
      G[a, a] <- 0.5 * psi_den[k] *
        (Pi %*% S[[k]][a, a, drop = FALSE] %*% Pi - Pi)
      gk <- G[li] * ifelse(dg, 1, 2)
      ok <- !is.na(sl$id[k, ])
      for (j in which(ok)) g[sl$id[k, j]] <- g[sl$id[k, j]] + gk[j]
    }
    g[is_var] <- g[is_var] * w[is_var]
    -g
  }

  v0 <- numeric(sl$n); cnt <- numeric(sl$n)
  for (k in seq_len(K)) {
    x <- ((psi_old[[k]] + t(psi_old[[k]])) / 2)[li]
    ok <- !is.na(sl$id[k, ])
    for (j in which(ok)) {
      v0[sl$id[k, j]] <- v0[sl$id[k, j]] + x[j]; cnt[sl$id[k, j]] <- cnt[sl$id[k, j]] + 1
    }
  }
  v0 <- v0 / pmax(cnt, 1)
  v0[is_var] <- log(pmax(v0[is_var], 1e-8))
  f0 <- negQ(v0)
  res <- tryCatch(stats::optim(v0, negQ, grad, method = "BFGS",
                               control = list(maxit = 100L, reltol = 1e-12)),
                  error = function(e) NULL)
  if (is.null(res) || !is.finite(res$value) || res$value >= f0 ||
      res$value >= 1e100)
    return(if (is.finite(f0) && f0 < 1e100) .sn_psi_build(sl, to_nat(v0))
           else psi_old)
  .sn_psi_build(sl, to_nat(res$par))
}

# The edge of the cone, and the M-step that crosses it.
#
# The Psi updates above treat each case's growth factors as missing data, and a
# covariance estimated from imputed factors is a sum of outer products: it can
# approach the edge of the positive semi-definite cone but never cross it. The
# likelihood itself only needs every Sigma_k positive definite, and its maximum
# can lie past that edge -- a small class whose growth factors vary less than
# their residuals allow, estimated with a negative variance. EM started in such
# a basin crawls along the edge and stops there, well below the maximum.
#
# At the edge the M-step therefore treats only the class as missing. Given the
# posteriors, the expected complete-data log-likelihood in the mean and
# covariance parameters is
#
#     Q = -1/2 sum_k sum_P [ n_kP log|Sigma_kP| + tr(Sigma_kP^{-1} S_kP) ],
#
# with S_kP the class-weighted cross-product of the residuals of the occasions
# pattern P observes. The growth coefficients maximise it in closed form at the
# current Sigma (generalised least squares); Psi and Theta are then climbed
# together by a short BFGS run, Psi as an ordinary symmetric matrix and Theta on
# the log scale, with a point where some Sigma_k is not positive definite scored
# as infinitely bad. The run is kept only if Q rises. Both this step and the one
# above are generalised EM steps for the same likelihood, so EM stays monotone
# whichever runs; inside the cone the closed-form update is kept because it is
# cheaper and leaves every fit there exactly as it was.
#
# "At the edge" is read in the units the Newton finish packs Psi in
# (.qn_sn_psi_unit()), so that a growth factor's variance is measured against
# the residual variance it competes with rather than against its own size.
.sn_edge_ratio <- 1e-3
.sn_psi_at_edge <- function(ms) {
  if (!length(ms$r_cols)) return(FALSE)
  U <- .qn_sn_psi_unit(ms)
  # A factor fixed at zero variance is not on the edge; it is not random.
  act <- if (is.null(ms$psi_fixed)) NULL else .sn_psi_slots(ms)$active
  any(vapply(seq_along(ms$parameters$psi), function(k) {
    P <- ms$parameters$psi[[k]]
    a <- if (is.null(act)) seq_len(nrow(P)) else act[[k]]
    if (!length(a)) return(Inf)
    S <- (((P + t(P)) / 2) / U)[a, a, drop = FALSE]
    # A single random effect's eigenvalue is its own scaled variance.
    if (length(S) == 1L) S[1L] else
      min(eigen(S, symmetric = TRUE, only.values = TRUE)$values)
  }, numeric(1)) < .sn_edge_ratio)
}

# Solve the growth-coefficient normal equations, with the class-equality
# constraint on Gamma. A class that has emptied out, or whose remaining cases
# cannot identify the trajectory, keeps the coefficients it came in with rather
# than producing NaNs that would poison the E-step for every other class.
# Without covariates that is a per-class decision because the systems are
# separate; with a shared Gamma they are not, so the empty class's block is
# dropped from the joint system instead and the rest is solved without it.
.sn_solve_coef <- function(model_state, A_k, rhs_k, den) {
  K <- model_state$n_components; p <- ncol(model_state$design)
  m <- .sn_m(model_state); d <- m + 1L
  # Fixed and tied growth means (a growth mixture's `fix`, R/gmm.R).
  cg <- .sn_cons(model_state)
  if (m == 0L && !is.null(cg))
    return(.sn_cons_solve_coef(model_state, A_k, rhs_k, den, cg$alpha))
  alpha <- model_state$parameters$alpha
  gamma <- model_state$parameters$gamma
  if (m == 0L || !model_state$gamma_equal) {
    for (k in seq_len(K)) {
      sol <- tryCatch(solve(A_k[[k]], rhs_k[[k]]), error = function(e) NULL)
      if (!is.null(sol) && all(is.finite(sol))) {
        Bk <- matrix(sol, p, d)
        alpha[k, ] <- Bk[, 1L]
        if (m > 0L) gamma[[k]] <- Bk[, -1L, drop = FALSE]
      }
    }
  } else {
    n_free <- K * p + p * m
    idx    <- .sn_coef_index(K, p, m)
    A   <- matrix(0, n_free, n_free)
    rhs <- numeric(n_free)
    for (k in seq_len(K)) {
      ii <- idx[[k]]
      A[ii, ii] <- A[ii, ii] + A_k[[k]]
      rhs[ii]   <- rhs[ii] + rhs_k[[k]]
    }
    active <- setdiff(seq_len(n_free),
                      unlist(lapply(which(den <= 1e-8),
                                    function(k) (k - 1L) * p + seq_len(p))))
    sub <- tryCatch(solve(A[active, active, drop = FALSE], rhs[active]),
                    error = function(e) NULL)
    if (!is.null(sub) && all(is.finite(sub))) {
      sol <- rep(NA_real_, n_free)
      sol[active] <- sub
      for (k in seq_len(K)) {
        Bk <- matrix(sol[idx[[k]]], p, d)
        if (!all(is.finite(Bk))) next
        alpha[k, ] <- Bk[, 1L]
        gamma[[k]] <- Bk[, -1L, drop = FALSE]
      }
    }
  }
  list(alpha = alpha, gamma = gamma)
}

# The M-step at the edge (see above). `resp` already carries any case weights.
#
# `prior` (.sn_theta_prior()) adds the variance prior to Q: c pseudo-cases per
# class with cross-product c diag(s2) about the class mean, one more entry in
# each class's list of cross-products, so Q gains
# (c log|Sigma_k| + tr(Sigma_k^-1 c diag(s2))) / 2 per class -- minus the
# log-prior .em_flat_family_log_prior() prices -- and is climbed as before.
.sn_cov_step <- function(model_state, X, resp, pats, impute = FALSE,
                         prior = NULL) {
  K  <- model_state$n_components
  L  <- model_state$design
  Tn <- nrow(L); p <- ncol(L)
  Lr <- L[, model_state$r_cols, drop = FALSE]; q <- ncol(Lr)
  d  <- .sn_m(model_state) + 1L
  Z  <- .sn_z(model_state, nrow(X))

  # With Psi and Theta shared by the classes every class has the same Sigma,
  # so each pattern's factor is taken once, and below the classes' residual
  # cross-products are pooled into one term of Q: the same value and
  # gradient, from a K-th of the work.
  # Fixed and tied cells (R/sn_constraints.R) give each class its own Sigma
  # in general, and their means take a pooled update.
  cg <- .sn_cons(model_state)
  shared <- isTRUE(model_state$psi_equal) && isTRUE(model_state$theta_equal) &&
    (is.null(model_state$theta_pairs) || .sn_cov_equal(model_state)) &&
    is.null(cg)
  LSi_at <- list()

  # On group-padded data each group's block takes its own cases' moments
  # (.sn_complete_moments_blocks()) and is one term of Q.
  blk <- impute && d == 1L && !is.null(model_state$group_J) && !q &&
    p == Tn && isTRUE(all(L == diag(Tn)))
  if (impute && (d == 1L || is.null(cg))) {
    cm <- if (blk) .sn_complete_moments_blocks(model_state, resp, pats, shared)
          else if (d == 1L) .sn_complete_moments(model_state, X, resp, pats, shared)
          else .sn_complete_moments_x(model_state, resp, pats, shared, Z)
    if (!is.null(cm) && !is.null(cg))
      cm <- .sn_cons_alpha_step(model_state, cm, cg$alpha)
    else if (!is.null(cm) && blk)
      cm <- .sn_blocks_S(cm, t(cm$yb))
    if (is.null(cm)) return(NULL)
    den <- cm$n
    live <- which(den > 1e-8)
    model_state$parameters$alpha <- cm$alpha
    if (d > 1L) model_state$parameters$gamma <- cm$gamma
    SS <- lapply(seq_len(K), function(k) {
      if (!(k %in% live)) return(NULL)
      if (!blk) return(list(list(cols = seq_len(Tn), n = cm$n[k], S = cm$S[[k]])))
      lapply(seq_along(cm$blocks), function(g) {
        b <- cm$blocks[[g]]
        list(cols = b, n = cm$nb[k, g], S = cm$S[[k]][b, b, drop = FALSE])
      })
    })
  } else {
  # ---- Growth coefficients by generalised least squares at the current Sigma
  A_k   <- lapply(seq_len(K), function(k) matrix(0, p * d, p * d))
  rhs_k <- lapply(seq_len(K), function(k) numeric(p * d))
  den   <- numeric(K)
  for (k in seq_len(K)) {
    Sig <- .sn_sigma(model_state, k)
    for (j in seq_along(pats)) {
      pat <- pats[[j]]
      cols <- pat$cols; rows <- pat$rows
      if (!length(cols)) next
      LSi <- if (shared && k > 1L) LSi_at[[j]] else {
        ch <- .sn_chol(Sig[cols, cols, drop = FALSE])
        if (is.null(ch)) return(NULL)
        crossprod(L[cols, , drop = FALSE], chol2inv(ch))           # p x |cols|
      }
      if (shared && k == 1L) LSi_at[[j]] <- LSi
      wk  <- resp[rows, k]
      Zp  <- Z[rows, , drop = FALSE]
      ZwZ <- crossprod(Zp, wk * Zp); LSL <- LSi %*% L[cols, , drop = FALSE]
      A_k[[k]]   <- A_k[[k]] + if (d == 1L) ZwZ[1L] * LSL else kronecker(ZwZ, LSL)
      rhs_k[[k]] <- rhs_k[[k]] +
        as.vector(LSi %*% crossprod(pat$Y, wk * Zp))
      den[k] <- den[k] + sum(wk)
    }
  }
  co <- .sn_solve_coef(model_state, A_k, rhs_k, den)
  model_state$parameters$alpha <- co$alpha
  model_state$parameters$gamma <- co$gamma

  # ---- Residual cross-products at the new coefficients
  live <- which(den > 1e-8)
  SS <- lapply(seq_len(K), function(k) {
    mu <- .sn_mu(model_state, k)
    lapply(pats, function(pat) {
      if (!length(pat$cols) || !(k %in% live)) return(NULL)
      wk <- resp[pat$rows, k]
      R  <- .sn_resid(X, mu, pat$rows, pat$cols, pat$Y)
      list(cols = pat$cols, n = sum(wk), S = crossprod(R, wk * R))
    })
  })
  }
  # A growth model's prior (`theta_prior_resid`) is priced on Theta alone,
  # below; a profile model's is one more cross-product on Sigma.
  resid_prior <- !is.null(prior) && isTRUE(model_state$theta_prior_resid)
  if (!is.null(prior) && !resid_prior)
    for (k in live)
      SS[[k]] <- c(SS[[k]], if (blk) {
        # Block by block too: Sigma_k is block diagonal, so the prior's
        # log-determinant and trace are the blocks' sums.
        s2 <- rep_len(prior$s2, Tn)
        lapply(cm$blocks, function(b)
          list(cols = b, n = prior$c, S = diag(prior$c * s2[b], length(b))))
      } else list(list(cols = seq_len(Tn), n = prior$c,
                       S = diag(prior$c * prior$s2, Tn))))
  # The classes Q is evaluated over: under a shared Sigma one pooled term,
  # carried in class 1's slot (its Psi and Theta are every class's).
  qk <- live
  if (shared && length(live)) {
    SS[[1L]] <- lapply(seq_along(SS[[live[1L]]]), function(j) {
      parts <- lapply(live, function(k) SS[[k]][[j]])
      if (is.null(parts[[1L]])) return(NULL)
      list(cols = parts[[1L]]$cols, n = sum(vapply(parts, `[[`, 0, "n")),
           S = Reduce(`+`, lapply(parts, `[[`, "S")))
    })
    qk <- 1L
  }

  # ---- Where each class's Psi and Theta read their values in the vector
  sl  <- .sn_psi_slots(model_state)
  li  <- sl$li; dg <- sl$dg
  npsi <- sl$n
  pid <- function(k) sl$id[k, ]
  te <- isTRUE(model_state$theta_equal)
  so <- isTRUE(model_state$theta_shared_occasions)
  tid <- function(k)
    if (te && so) rep(1L, Tn) else if (te) seq_len(Tn) else
      if (so) rep(k, Tn) else (k - 1L) * Tn + seq_len(Tn)
  U <- .qn_sn_psi_unit(model_state)
  Ul <- U[li]
  # Residual covariances, on their own scale, after the variances: one set
  # shared by the classes under residual_equal, one per class otherwise.
  pr  <- model_state$theta_pairs
  npr <- if (is.null(pr)) 0L else nrow(pr)
  ce  <- .sn_cov_equal(model_state)
  nth <- if (te && so) 1L else if (te) Tn else if (so) K else K * Tn
  cid <- function(k) npsi + nth + (if (ce) 0L else (k - 1L) * npr) + seq_len(npr)
  nv  <- npsi + nth + npr * (if (ce) 1L else K)
  # With fixed and tied cells each class's variances and covariances read
  # the constraint grids' coordinates instead: NA for a fixed cell, which
  # keeps its value, and one coordinate for a tie.
  thf <- matrix(NA_real_, K, Tn); cvf <- matrix(NA_real_, K, npr)
  if (!is.null(cg)) {
    nth <- cg$theta$n_slot
    tid <- function(k) cg$theta$slot[k, ]
    cid <- function(k) npsi + nth + cg$theta_cov$slot[k, ]
    thf <- cg$theta$fixed; cvf <- cg$theta_cov$fixed
    nv  <- npsi + nth + cg$theta_cov$n_slot
  }
  pick <- function(v, idx, fx, f = identity) {
    ok <- !is.na(idx); fx[ok] <- f(v[idx[ok]]); fx
  }
  # The residual variances on the log scale, or as they are once they may
  # cross zero (.sn_to_natural()).
  nat <- isTRUE(model_state$theta_nat)
  tf  <- if (nat) identity else exp

  build <- function(v) {
    psi <- .sn_psi_build(sl, v, Ul)
    th <- t(vapply(seq_len(K), function(k) pick(v, npsi + tid(k), thf[k, ], tf),
                   numeric(Tn)))
    cv <- if (npr) t(vapply(seq_len(K), function(k) pick(v, cid(k), cvf[k, ]),
                            numeric(npr)))
    list(psi = psi, theta = matrix(th, K, Tn),
         theta_cov = if (npr) matrix(cv, K, npr))
  }
  # The residual prior's pseudo-cases per evaluated class: under a shared
  # Sigma class 1's slot carries every live class's.
  pc <- if (resid_prior) prior$c * (if (shared) length(live) else 1) else 0
  # Value and the derivative of Q in each class's Sigma, in one pass.
  evalQ <- function(v, want_grad) {
    b <- build(v)
    if (!nat && any(b$theta < .sn_theta_floor)) return(NULL)
    out <- 0; H <- vector("list", K); HT <- vector("list", K)
    for (k in qk) {
      # A profile model has no random effect, and Sigma is Theta.
      Sig <- .sn_theta_matrix(model_state, k, b$theta[k, ], b$theta_cov[k, ])
      if (q) Sig <- Lr %*% b$psi[[k]] %*% t(Lr) + Sig
      if (is.null(tryCatch(chol(Sig), error = function(e) NULL))) return(NULL)
      if (nat && !.sn_pd_margin(Sig)) return(NULL)
      Hk <- matrix(0, Tn, Tn)
      for (s in SS[[k]]) {
        if (is.null(s)) next
        ch <- tryCatch(chol(Sig[s$cols, s$cols, drop = FALSE]),
                       error = function(e) NULL)
        if (is.null(ch)) return(NULL)
        Si  <- chol2inv(ch)
        out <- out + 0.5 * (s$n * 2 * sum(log(diag(ch))) + sum(Si * s$S))
        if (want_grad)
          Hk[s$cols, s$cols] <- Hk[s$cols, s$cols] +
            0.5 * (Si %*% s$S %*% Si - s$n * Si)
      }
      if (resid_prior) {
        thk <- b$theta[k, ]
        out <- out + 0.5 * pc * sum(log(thk) + prior$s2 / thk)
        if (want_grad)
          HT[[k]] <- 0.5 * pc * (prior$s2 / thk^2 - 1 / thk)
      }
      H[[k]] <- Hk
    }
    list(value = out, H = H, HT = HT, b = b)
  }
  negQ <- function(v) {
    e <- evalQ(v, FALSE)
    if (is.null(e)) 1e100 else e$value
  }
  grad <- function(v) {
    e <- evalQ(v, TRUE)
    g <- numeric(length(v))
    if (is.null(e)) return(g)
    for (k in qk) {
      dP <- crossprod(Lr, e$H[[k]] %*% Lr)
      gp <- dP[li] * ifelse(dg, 1, 2) * Ul
      ip <- pid(k)
      for (j in which(!is.na(ip))) g[ip[j]] <- g[ip[j]] + gp[j]
      it <- npsi + tid(k)
      gt <- (diag(e$H[[k]]) + (e$HT[[k]] %||% 0)) *
        (if (nat) 1 else e$b$theta[k, ])
      g <- .sn_add_at(g, it, gt)
      if (npr) g <- .sn_add_at(g, cid(k), 2 * e$H[[k]][pr])
    }
    -g
  }

  # Start from the current values, averaged where a constraint shares them.
  v0  <- numeric(nv)
  cnt <- numeric(length(v0))
  th  <- model_state$parameters$theta
  for (k in seq_len(K)) {
    P  <- model_state$parameters$psi[[k]]
    ip <- pid(k); it <- npsi + tid(k)
    ok <- !is.na(ip); x <- ((P + t(P)) / 2)[li] / Ul
    v0[ip[ok]] <- v0[ip[ok]] + x[ok]; cnt[ip[ok]] <- cnt[ip[ok]] + 1
    v0  <- .sn_add_at(v0, it, if (nat) th[k, ] else log(pmax(th[k, ], .sn_theta_floor)))
    cnt <- .sn_add_at(cnt, it, rep(1, Tn))
    if (npr) {
      ic <- cid(k)
      v0  <- .sn_add_at(v0, ic, model_state$parameters$theta_cov[k, ])
      cnt <- .sn_add_at(cnt, ic, rep(1, npr))
    }
  }
  v0 <- v0 / pmax(cnt, 1)
  f0 <- negQ(v0)
  if (f0 >= 1e100) return(NULL)
  # Every pair inside each block free, nothing else structured: Q is then the
  # normal log-likelihood of each block's filled-in cross-products, maximised
  # by their pooled average (Anderson, 2003, sec. 3.2), so no search is needed.
  if (npr && impute && !q && is.null(cg) && !nat && !resid_prior && !so &&
      te == ce) {
    vc <- .sn_cov_closed(v0, SS, qk, te, pr, Tn, npsi, tid, cid)
    if (!is.null(vc)) {
      fc <- negQ(vc)
      if (fc <= f0) {
        b <- build(vc)
        model_state$parameters$psi   <- b$psi
        model_state$parameters$theta <- b$theta
        model_state$parameters$theta_cov <- b$theta_cov
        return(model_state)
      }
    }
  }
  # Under free residual covariances (the filled-in step, one cross-product
  # per class) Q is climbed by Newton's method (.sn_cov_newton()), which
  # reaches the maximum BFGS reaches, to 1e-9, in two or three steps where
  # BFGS took a hundred evaluations; BFGS remains the fallback.
  vf <- if (npr && impute) .sn_cov_newton(v0, f0, negQ, build, SS, qk,
                                          model_state, Lr, li, dg, Ul, pid,
                                          npsi, tid, cid)
  res <- if (!is.null(vf)) list(par = vf$par, value = vf$value) else
    tryCatch(stats::optim(v0, negQ, grad, method = "BFGS",
                          control = list(maxit = 100L, reltol = 1e-12)),
             error = function(e) NULL)
  b <- build(if (!is.null(res) && is.finite(res$value) && res$value < f0)
    res$par else v0)
  model_state$parameters$psi   <- b$psi
  model_state$parameters$theta <- b$theta
  if (npr) model_state$parameters$theta_cov <- b$theta_cov
  model_state
}

# .sn_cov_step()'s maximum when each class's Sigma is a free matrix inside
# every block its cross-products cover (`SS[[k]]`: one entry per block, the
# prior's among them) and zero between blocks. Q's term for a block is
# (n log|Sigma_b| + tr(Sigma_b^-1 S_b)) / 2 summed over its entries, maximised
# at Sigma_b = sum S / sum n; with the variances and covariances held equal
# across classes (`eq`) the classes' entries are pooled first. Returns the
# vector .sn_cov_step() climbs (log variances, covariances), or NULL when a
# freed pair crosses two blocks, a block has a pair that is not freed, or an
# average is not positive definite.
.sn_cov_closed <- function(v0, SS, qk, eq, pr, Tn, npsi, tid, cid) {
  # `qk` holds the live classes, or class 1 alone carrying the pooled terms.
  ks <- if (eq) list(qk) else as.list(qk)
  if (!length(qk)) return(NULL)
  v <- v0
  for (kk in ks) {
    ents <- unlist(lapply(kk, function(k) SS[[k]]), recursive = FALSE)
    ents <- Filter(Negate(is.null), ents)
    if (!length(ents)) return(NULL)
    keys <- vapply(ents, function(s) paste(s$cols, collapse = ","), "")
    Sig  <- matrix(0, Tn, Tn)
    seen <- integer(0); npair <- 0L
    for (key in unique(keys)) {
      grp <- ents[keys == key]
      cs  <- grp[[1L]]$cols
      if (any(cs %in% seen)) return(NULL)
      seen <- c(seen, cs)
      n  <- sum(vapply(grp, `[[`, 0, "n"))
      if (!(n > 0)) return(NULL)
      Sb <- Reduce(`+`, lapply(grp, `[[`, "S")) / n
      Sb <- (Sb + t(Sb)) / 2
      if (is.null(.sn_chol(Sb))) return(NULL)
      Sig[cs, cs] <- Sb
      npair <- npair + sum(pr[, 1L] %in% cs & pr[, 2L] %in% cs)
      if (sum(pr[, 1L] %in% cs & pr[, 2L] %in% cs) !=
          length(cs) * (length(cs) - 1L) / 2) return(NULL)
    }
    if (npair != nrow(pr)) return(NULL)
    th <- diag(Sig)
    if (any(!seen %in% seq_len(Tn)) || length(seen) != Tn ||
        any(th < .sn_theta_floor)) return(NULL)
    for (k in kk) {
      v[npsi + tid(k)] <- log(th)
      v[cid(k)] <- Sig[pr]
    }
  }
  v
}

# Newton's method on .sn_cov_step()'s Q, over the same vector `v` (Psi slots
# in the finish's units, log residual variances, residual covariances). Each
# coordinate a moves Sigma_k by D_a: Ul (l_a l_b' + l_b l_a') for a Psi slot
# (l_a l_a' on the diagonal), theta_t e_t e_t' for a log variance and
# e_s e_t' + e_t e_s' for a covariance. With W = Sigma^-1 S Sigma^-1 and
# Si = Sigma^-1, summed over the classes Q is evaluated on,
#
#   dQ/da         tr((W - n Si) D_a) / 2
#   -d2Q/da db    tr(W D_a Si D_b) - n tr(Si D_a Si D_b) / 2
#                 - [a = b, a log variance] tr((W - n Si) D_a) / 2
#
# and n tr(Si D_a Si D_b) / 2 is the expected information, the curvature
# where S = n Sigma. Scoring with the expected information alone crawled where
# the class's model fits its data poorly (18-50 steps per M-step in a losing
# basin, RECORDS.md "Part 54 E2.1"); the exact curvature takes two. It is used
# wherever it is positive definite, the expected information elsewhere, and
# the step is halved until Q rises. Returns the point and -Q there, or NULL
# (the caller then runs BFGS) when neither can be solved or no step rises.
.sn_cov_newton_maxit <- 50L

.sn_cov_newton <- function(v0, f0, negQ, build, SS, qk, ms, Lr, li, dg, Ul,
                            pid, npsi, tid, cid) {
  Tn <- nrow(Lr); nv <- length(v0)
  pr <- ms$theta_pairs
  cell <- function(s, t) { M <- matrix(0, Tn, Tn); M[s, t] <- M[t, s] <- 1; M }
  # The fixed directions (Psi slots, covariances) of each class, as columns of
  # vec(D), with the coordinate each one adds to.
  fixed_dirs <- lapply(seq_len(ms$n_components), function(k) {
    if (!k %in% qk) return(NULL)
    ip <- pid(k); D <- list(); id <- integer(0)
    for (j in which(!is.na(ip))) {
      M <- tcrossprod(Lr[, li[j, 1L]], Lr[, li[j, 2L]])
      D[[length(D) + 1L]] <- Ul[j] * (if (dg[j]) M else M + t(M))
      id <- c(id, ip[j])
    }
    # A covariance held at a fixed value (R/sn_constraints.R) is no direction.
    if (!is.null(pr)) for (j in which(!is.na(cid(k)))) {
      D[[length(D) + 1L]] <- cell(pr[j, 1L], pr[j, 2L])
      id <- c(id, cid(k)[j])
    }
    list(V = if (length(D)) matrix(unlist(D), Tn * Tn) else matrix(0, Tn * Tn, 0L),
         id = id)
  })
  # The transposing permutation of an m x m block's cells, by block size.
  ms_ <- unique(unlist(lapply(SS, function(sk)
    vapply(Filter(Negate(is.null), sk), function(s) length(s$cols), 0L))))
  tps <- stats::setNames(lapply(ms_, function(m)
    as.vector(t(matrix(seq_len(m * m), m)))), as.character(ms_))
  # `expected = FALSE` leaves out the expected information, which is needed
  # only where the exact curvature is not positive definite.
  info <- function(v, expected = FALSE) {
    b <- build(v)
    g <- numeric(nv); I <- H <- matrix(0, nv, nv)
    for (k in qk) {
      it <- npsi + tid(k)
      kt <- which(!is.na(it))
      Vt <- matrix(0, Tn * Tn, length(kt))
      Vt[cbind((kt - 1L) * Tn + kt, seq_along(kt))] <-
        if (isTRUE(ms$theta_nat)) 1 else b$theta[k, kt]
      V  <- cbind(fixed_dirs[[k]]$V, Vt)
      id <- c(fixed_dirs[[k]]$id, it[kt])
      # Directions sharing a coordinate add up: A sums them. Where no two
      # share one, the blocks are added in place.
      dup <- anyDuplicated(id) > 0L
      A  <- if (dup) {
        A <- matrix(0, length(id), nv); A[cbind(seq_along(id), id)] <- 1; A
      }
      Sig <- .sn_theta_matrix(ms, k, b$theta[k, ], b$theta_cov[k, ])
      if (ncol(Lr)) Sig <- Lr %*% b$psi[[k]] %*% t(Lr) + Sig
      for (s in SS[[k]]) {
        if (is.null(s)) next
        cs <- s$cols; m <- length(cs)
        ch <- tryCatch(chol(Sig[cs, cs, drop = FALSE]), error = function(e) NULL)
        if (is.null(ch)) return(NULL)
        Si <- chol2inv(ch)
        cc <- as.vector(outer(cs, (cs - 1L) * Tn, "+"))
        Vs <- V[cc, , drop = FALSE]
        W  <- Si %*% s$S %*% Si
        ga <- 0.5 * as.vector(crossprod(Vs, as.vector(W - s$n * Si)))
        # tr(X D_a Si D_b) = vec(X D_a)' vec(D_b Si), and D_b Si is the
        # transpose of Si D_b: every product from the stacked [D_1 D_2 ...].
        Dw <- matrix(Vs, m)
        SD <- matrix(Si %*% Dw, m * m)
        tp <- tps[[as.character(m)]]
        Ia <- 0.5 * s$n * crossprod(SD, SD[tp, , drop = FALSE])
        Tw <- crossprod(matrix(W %*% Dw, m * m), SD[tp, , drop = FALSE])
        Ha <- (Tw + t(Tw)) / 2 - Ia
        # A log variance's second derivative: Sigma moves by D_a again.
        lv <- seq_along(kt) + length(fixed_dirs[[k]]$id)
        if (!isTRUE(ms$theta_nat)) diag(Ha)[lv] <- diag(Ha)[lv] - ga[lv]
        if (dup) {
          g <- g + as.vector(crossprod(A, ga))
          if (expected) I <- I + crossprod(A, Ia %*% A)
          H <- H + crossprod(A, Ha %*% A)
        } else {
          g[id] <- g[id] + ga
          if (expected) I[id, id] <- I[id, id] + Ia
          H[id, id] <- H[id, id] + Ha
        }
      }
    }
    list(g = g, I = I, H = H)
  }
  v <- v0; f <- f0
  for (iter in seq_len(ms$cov_newton_maxit %||% .sn_cov_newton_maxit)) {
    e <- info(v)
    if (is.null(e)) return(NULL)
    # Newton on the exact curvature where it is positive definite; scoring
    # elsewhere.
    ch <- tryCatch(chol((e$H + t(e$H)) / 2), error = function(err) NULL)
    if (is.null(ch)) {
      e <- info(v, expected = TRUE)
      if (is.null(e)) return(NULL)
    }
    step <- if (!is.null(ch)) backsolve(ch, forwardsolve(t(ch), e$g)) else
      tryCatch(solve(e$I, e$g), error = function(err) NULL)
    if (is.null(step) || !all(is.finite(step))) return(NULL)
    dec <- sum(e$g * step)
    if (dec < 1e-10) break
    t <- 1
    repeat {
      fn <- negQ(v + t * step)
      if (fn < f) break
      t <- t / 2
      if (t < 1e-4) break
    }
    if (!(fn < f)) break
    v <- v + t * step; f <- fn
  }
  if (iter == 1L && f >= f0 && dec >= 1e-10) return(NULL)
  list(par = v, value = f)
}

# The complete-data moments behind the generalised step when the missing
# outcomes are treated as missing data as well (Dempster, Laird & Rubin,
# 1977; Little & Rubin, 2002, ch. 11): each case's unobserved occasions are
# replaced by their conditional mean given its observed ones under the current
# state, and the conditional covariance is added back, so that each class
# has one T x T cross-product matrix whatever the pattern of missingness. The
# growth-factor means then take their complete-data update, generalised least
# squares on the class's mean filled-in profile at the current Sigma, and the
# class's residual cross-products follow at those means. A pattern observing
# everything contributes exactly what it did before. Without growth-factor
# covariates only. NULL when a Sigma cannot be factored.
.sn_complete_moments <- function(model_state, X, resp, pats, shared,
                                 means = TRUE) {
  K  <- model_state$n_components
  L  <- model_state$design
  Tn <- nrow(L)
  n  <- numeric(K); ysum <- matrix(0, Tn, K)
  # Each class's cross-products as one column of cells, vec order.
  M2 <- matrix(0, Tn * Tn, K)
  Sig <- lapply(seq_len(K), function(k)
    if (shared && k > 1L) NULL else .sn_sigma(model_state, k))
  # A filled-in case is linear in its observed occasions, y_m = c + B y_o, so
  # the class's totals need the pattern's data only through its weighted
  # totals s1 = sum w y_o and S2 = sum w y_o y_o', taken for every class at
  # once from the pattern's centred squares (`W`) and moved back
  # (.sn_pattern_totals()).
  mus <- lapply(seq_len(K), function(k) .sn_mu(model_state, k))
  for (pat in pats) {
    cols <- pat$cols; rows <- pat$rows
    if (!length(cols)) next
    RS <- if (length(rows) == nrow(resp)) resp else resp[rows, , drop = FALSE]
    sw_all <- colSums(RS)
    tot <- .sn_pattern_totals(pat, crossprod(pat$W, RS), sw_all)
    mis <- seq_len(Tn)[-cols]
    n <- n + sw_all
    ysum[cols, ] <- ysum[cols, ] + tot$s1
    oo <- .sn_cells(cols, cols, Tn)
    M2[oo, ] <- M2[oo, ] + tot$S2
    if (!length(mis)) next
    mo <- .sn_cells(mis, cols, Tn); om <- .sn_cells(cols, mis, Tn)
    mm <- .sn_cells(mis, mis, Tn)
    fill <- NULL
    for (k in seq_len(K)) {
      sw <- sw_all[k]
      s1 <- tot$s1[, k]
      S2 <- matrix(tot$S2[, k], length(cols))
      # The regression of the missing occasions on the observed ones and
      # its residual covariance: once per pattern under a shared Sigma.
      if (is.null(fill) || !shared) {
        S  <- Sig[[if (shared) 1L else k]]
        ch <- .sn_chol(S[cols, cols, drop = FALSE])
        if (is.null(ch)) return(NULL)
        B  <- S[mis, cols, drop = FALSE] %*% chol2inv(ch)       # |mis| x |cols|
        fill <- list(B = B, C = S[mis, mis, drop = FALSE] -
                       B %*% S[cols, mis, drop = FALSE])
      }
      B  <- fill$B; C <- fill$C
      mu <- mus[[k]]
      cc <- mu[mis] - as.vector(B %*% mu[cols])
      Bs <- as.vector(B %*% s1)
      MO <- tcrossprod(cc, s1) + B %*% S2                      # sum w y_m y_o'
      ysum[mis, k] <- ysum[mis, k] + sw * cc + Bs
      M2[mo, k] <- M2[mo, k] + as.vector(MO)
      M2[om, k] <- M2[om, k] + as.vector(t(MO))
      M2[mm, k] <- M2[mm, k] + as.vector(sw * (tcrossprod(cc) + C) +
        tcrossprod(cc, Bs) + tcrossprod(Bs, cc) + B %*% S2 %*% t(B))
    }
  }
  M2 <- lapply(seq_len(K), function(k) matrix(M2[, k], Tn))
  alpha <- model_state$parameters$alpha
  Sm <- vector("list", K)
  # A factor mixture climbs its means with everything else
  # (.fmm_m_step(), R/factor_mixture.R) and needs only the moments.
  if (!means)
    return(list(n = n, yb = sweep(ysum, 2, pmax(n, 1e-300), "/"), M2 = M2))
  for (k in seq_len(K)) {
    if (n[k] <= 1e-8) next
    S  <- Sig[[if (shared) 1L else k]]
    ch <- .sn_chol(S)
    if (is.null(ch)) return(NULL)
    P  <- chol2inv(ch)
    yb <- ysum[, k] / n[k]
    alpha[k, ] <- solve(crossprod(L, P %*% L), crossprod(L, P %*% yb))
    m  <- as.vector(L %*% alpha[k, ])
    Sm[[k]] <- M2[[k]] - n[k] * (outer(yb, m) + outer(m, yb) - outer(m, m))
  }
  # The class means' filled-in profiles and raw cross-products travel too, for
  # a constrained mean update (.sn_cons_alpha_step(), R/sn_constraints.R).
  list(n = n, alpha = alpha, S = Sm,
       yb = sweep(ysum, 2, pmax(n, 1e-300), "/"), M2 = M2)
}

# The same moments on the group-padded data of a multiple-group profile model
# (.lpa_cov_group_setup(), R/lpa_covariances.R), where a case observes only
# its own group's block of J columns and every Sigma_k is block diagonal by
# group. The other groups' blocks are no part of that case's likelihood, so
# they are not filled in: filled in, each would enter its group's update as a
# case sitting exactly at the current values, carrying no information but
# holding the update back, so that a group's block moved only about n_g / n
# of the way to its update at every iteration. Here each group's block takes
# its moments from its own cases (with any items missing inside the block
# filled in as above), one J x J cross-product per class and group. The
# penalised likelihood and its maxima are the same; EM reaches them in fewer
# iterations, each cheaper. Returns, beside the class totals `n`, the sizes
# `nb` (classes x groups) and the block-diagonal `M2`; `yb` is each block's
# own mean profile (the current means where a class has no case in a group).
.sn_complete_moments_blocks <- function(model_state, resp, pats, shared) {
  K  <- model_state$n_components
  Tn <- nrow(model_state$design)
  J  <- model_state$group_J; G <- Tn %/% J
  nb <- matrix(0, K, G)
  ysum <- matrix(0, Tn, K)
  # Each class's cross-products as one column of cells, vec order.
  M2 <- matrix(0, Tn * Tn, K)
  Sig <- lapply(seq_len(K), function(k)
    if (shared && k > 1L) NULL else .sn_sigma(model_state, k))
  mus <- lapply(seq_len(K), function(k) .sn_mu(model_state, k))
  for (pat in pats) {
    cols <- pat$cols; rows <- pat$rows
    if (!length(cols)) next
    g  <- (cols[1L] - 1L) %/% J + 1L
    bc <- (g - 1L) * J + seq_len(J)
    RS <- if (length(rows) == nrow(resp)) resp else resp[rows, , drop = FALSE]
    sw_all <- colSums(RS)
    tot <- .sn_pattern_totals(pat, crossprod(pat$W, RS), sw_all)
    mis <- bc[!bc %in% cols]
    nb[, g] <- nb[, g] + sw_all
    ysum[cols, ] <- ysum[cols, ] + tot$s1
    oo <- .sn_cells(cols, cols, Tn)
    M2[oo, ] <- M2[oo, ] + tot$S2
    if (!length(mis)) next
    mo <- .sn_cells(mis, cols, Tn); om <- .sn_cells(cols, mis, Tn)
    mm <- .sn_cells(mis, mis, Tn)
    fill <- NULL
    for (k in seq_len(K)) {
      sw  <- sw_all[k]
      if (!(sw > 0)) next
      s1 <- tot$s1[, k]
      S2 <- matrix(tot$S2[, k], length(cols))
      if (is.null(fill) || !shared) {
        S  <- Sig[[if (shared) 1L else k]]
        ch <- .sn_chol(S[cols, cols, drop = FALSE])
        if (is.null(ch)) return(NULL)
        B  <- S[mis, cols, drop = FALSE] %*% chol2inv(ch)
        fill <- list(B = B, C = S[mis, mis, drop = FALSE] -
                       B %*% S[cols, mis, drop = FALSE])
      }
      B  <- fill$B; C <- fill$C
      mu <- mus[[k]]
      cc <- mu[mis] - as.vector(B %*% mu[cols])
      Bs <- as.vector(B %*% s1)
      MO <- tcrossprod(cc, s1) + B %*% S2
      ysum[mis, k] <- ysum[mis, k] + sw * cc + Bs
      M2[mo, k] <- M2[mo, k] + as.vector(MO)
      M2[om, k] <- M2[om, k] + as.vector(t(MO))
      M2[mm, k] <- M2[mm, k] + as.vector(sw * (tcrossprod(cc) + C) +
        tcrossprod(cc, Bs) + tcrossprod(Bs, cc) + B %*% S2 %*% t(B))
    }
  }
  # Each column's weight: its group's size in the class.
  w  <- nb[, rep(seq_len(G), each = J), drop = FALSE]          # K x Tn
  yb <- t(ysum) / pmax(w, 1e-300)
  for (k in seq_len(K)) {
    empty <- w[k, ] <= 1e-8
    if (any(empty)) yb[k, empty] <- mus[[k]][empty]
  }
  list(n = rowSums(nb), nb = nb, colw = t(w), yb = t(yb),
       M2 = lapply(seq_len(K), function(k) matrix(M2[, k], Tn)),
       blocks = lapply(seq_len(G), function(g) (g - 1L) * J + seq_len(J)))
}

# A pattern's class-weighted totals for every class at once, from its centred
# data's products with the posteriors (`Mw` = W' resp, .sn_patterns_build())
# moved back to the raw scale: `s1` (o x K) the weighted sums of the observed
# occasions, `S2` (o^2 x K, vec order) their weighted cross-products,
# S2 = A + cm s1c' + s1c cm' + sw cm cm' with A the centred squares.
.sn_pattern_totals <- function(pat, Mw, sw_all) {
  o <- length(pat$cols); ut <- pat$ut; nu <- nrow(ut); cm <- pat$cm
  map <- matrix(0L, o, o)
  map[ut] <- map[ut[, 2:1, drop = FALSE]] <- seq_len(nu)
  ri <- rep.int(seq_len(o), o); cj <- rep(seq_len(o), each = o)
  S1c <- Mw[nu + seq_len(o), , drop = FALSE]
  S2  <- Mw[as.vector(map), , drop = FALSE] + cm[ri] * S1c[cj, , drop = FALSE] +
    S1c[ri, , drop = FALSE] * cm[cj] + outer(cm[ri] * cm[cj], sw_all)
  list(s1 = S1c + outer(cm, sw_all), S2 = S2)
}

# The vec positions of the cells [r, c] of a Tn x Tn matrix.
.sn_cells <- function(r, c, Tn) as.vector(outer(r, (c - 1L) * Tn, "+"))

# The blocks' centred cross-products about the class means `alpha` (the
# design is the identity on the padded data), one entry of Q per group.
.sn_blocks_S <- function(cm, alpha) {
  K <- nrow(alpha)
  cm$S <- lapply(seq_len(K), function(k) {
    m  <- alpha[k, ]; yb <- cm$yb[, k]; w <- cm$colw[, k]
    cm$M2[[k]] - sqrt(outer(w, w)) * (outer(yb, m) + outer(m, yb) - outer(m, m))
  })
  cm$alpha <- alpha
  cm
}

# The same filled-in step with covariates on the growth factors, where each
# case has its own mean, Lambda B_k z_i with z_i = (1, x_i). A filled-in case is
# still linear in what is observed, y_m = C_m z_i + F y_o with
# C_m = (Lambda_m - F Lambda_o) B_k, so the class's totals need each pattern's
# data only through sum w z z', sum w y_o z' and sum w y_o y_o'. The
# coefficients then take their generalised least-squares update at the current
# Sigma, (sum w z z' (x) Lambda' P Lambda) vec(B) = vec(Lambda' P sum w y z'),
# with the class-equality of Gamma imposed by .sn_solve_coef(), and the
# residual cross-products follow at the new coefficients. With no covariates
# it is .sn_complete_moments().
.sn_complete_moments_x <- function(model_state, resp, pats, shared, Z) {
  K  <- model_state$n_components
  L  <- model_state$design
  Tn <- nrow(L); p <- ncol(L); d <- ncol(Z)
  n  <- numeric(K)
  ZZ <- rep(list(matrix(0, d, d)), K)
  Yz <- rep(list(matrix(0, Tn, d)), K)
  M2 <- rep(list(matrix(0, Tn, Tn)), K)
  Sig <- lapply(seq_len(K), function(k)
    if (shared && k > 1L) NULL else .sn_sigma(model_state, k))
  Bc <- lapply(seq_len(K), function(k)
    cbind(model_state$parameters$alpha[k, ], model_state$parameters$gamma[[k]]))
  for (pat in pats) {
    cols <- pat$cols; rows <- pat$rows
    if (!length(cols)) next
    RS <- if (length(rows) == nrow(resp)) resp else resp[rows, , drop = FALSE]
    Zp <- Z[rows, , drop = FALSE]; Y <- pat$Y
    mis <- seq_len(Tn)[-cols]
    fill <- NULL
    for (k in seq_len(K)) {
      wk  <- RS[, k]
      sw  <- sum(wk)
      if (sw <= 0) next
      wZ  <- wk * Zp
      ZwZ <- crossprod(Zp, wZ)
      Yzo <- crossprod(Y, wZ)                                 # |cols| x d
      S2  <- crossprod(Y, wk * Y)
      n[k] <- n[k] + sw
      ZZ[[k]] <- ZZ[[k]] + ZwZ
      Yz[[k]][cols, ] <- Yz[[k]][cols, ] + Yzo
      M2[[k]][cols, cols] <- M2[[k]][cols, cols] + S2
      if (length(mis)) {
        if (is.null(fill) || !shared) {
          S  <- Sig[[if (shared) 1L else k]]
          ch <- .sn_chol(S[cols, cols, drop = FALSE])
          if (is.null(ch)) return(NULL)
          F  <- S[mis, cols, drop = FALSE] %*% chol2inv(ch)   # |mis| x |cols|
          fill <- list(F = F, C = S[mis, mis, drop = FALSE] -
                         F %*% S[cols, mis, drop = FALSE])
        }
        F  <- fill$F
        Cm <- (L[mis, , drop = FALSE] - F %*% L[cols, , drop = FALSE]) %*% Bc[[k]]
        FY <- F %*% Yzo                                       # |mis| x d
        Yz[[k]][mis, ] <- Yz[[k]][mis, ] + Cm %*% ZwZ + FY
        MO <- tcrossprod(Cm, Yzo) + F %*% S2                  # sum w y_m y_o'
        M2[[k]][mis, cols] <- M2[[k]][mis, cols] + MO
        M2[[k]][cols, mis] <- M2[[k]][cols, mis] + t(MO)
        CY <- tcrossprod(Cm, FY)
        M2[[k]][mis, mis] <- M2[[k]][mis, mis] + Cm %*% tcrossprod(ZwZ, Cm) +
          CY + t(CY) + F %*% tcrossprod(S2, F) + sw * fill$C
      }
    }
  }
  A_k <- rhs_k <- vector("list", K)
  for (k in seq_len(K)) {
    A_k[[k]] <- matrix(0, p * d, p * d); rhs_k[[k]] <- numeric(p * d)
    if (n[k] <= 1e-8) next
    ch <- .sn_chol(Sig[[if (shared) 1L else k]])
    if (is.null(ch)) return(NULL)
    PL <- chol2inv(ch) %*% L
    A_k[[k]]   <- kronecker(ZZ[[k]], crossprod(L, PL))
    rhs_k[[k]] <- as.vector(crossprod(PL, Yz[[k]]))
  }
  co <- .sn_solve_coef(model_state, A_k, rhs_k, n)
  Sm <- vector("list", K)
  for (k in seq_len(K)) {
    if (n[k] <= 1e-8) next
    LB <- L %*% cbind(co$alpha[k, ], co$gamma[[k]])          # T x d
    YB <- tcrossprod(Yz[[k]], LB)
    Sm[[k]] <- M2[[k]] - YB - t(YB) + LB %*% tcrossprod(ZZ[[k]], LB)
  }
  list(n = n, alpha = co$alpha, gamma = co$gamma, S = Sm)
}

# Number of growth-factor covariates (zero for the unconditional model).
.sn_m <- function(ms) if (is.null(ms$xmat)) 0L else ncol(ms$xmat)

# Covariates with the leading column of ones: the design of the growth-factor
# regression, n x (1 + m). A one-column matrix of ones when there are none, so
# that alpha is simply the intercept of a regression on nothing.
.sn_z <- function(ms, n) if (is.null(ms$xmat)) matrix(1, n, 1L) else
  cbind(1, ms$xmat)

# A class's mean trajectory. Without covariates this is the T-vector Lambda
# alpha_k and every case shares it; with them it is one row per case,
# Lambda (alpha_k + Gamma_k x_i). The two shapes are kept distinct rather than
# always returning the n x T matrix because the unconditional model is the
# common one and would otherwise pay n times the memory and arithmetic for a
# quantity that does not vary.
.sn_mu <- function(ms, k) {
  a <- ms$parameters$alpha[k, ]
  D <- .sn_design(ms, k)
  if (is.null(ms$xmat)) return(as.vector(D %*% a))
  B <- cbind(a, ms$parameters$gamma[[k]])            # p x (1 + m)
  tcrossprod(.sn_z(ms, nrow(ms$xmat)) %*% t(B), D)
}

# Class k's design: the shared one, or with a factor mixture's loadings by
# class (R/factor_mixture.R) in its factor columns.
.sn_design <- function(ms, k) {
  lam <- ms$parameters[["lambda"]]
  if (is.null(lam)) return(ms$design)
  D <- ms$design
  D[, ms$r_cols] <- lam[[k]]
  D
}

# Residuals of the rows and columns a missingness pattern selects, against
# whichever of the two mean shapes the model has. The shared mean is recycled
# down the columns, the subtraction sweep(MARGIN = 2) does, without its aperm()
# copy.
.sn_resid <- function(X, mu, rows, cols, Y = X[rows, cols, drop = FALSE]) {
  if (is.matrix(mu)) Y - mu[rows, cols, drop = FALSE] else
    Y - rep(mu[cols], each = nrow(Y))
}

# Fitted trajectory on the outcome scale: K x T, what the plot draws and print()
# reports. The random effects have mean zero within a class, so the class mean
# curve is Lambda alpha_k regardless of Psi.
#
# With covariates there is no single class curve -- every case has its own -- so
# the reported one is evaluated at the sample mean of the covariates. That is
# the adjusted trajectory: the curve of a case at the average of x, not the
# average curve of the class, which would also carry the class's own covariate
# composition and so confound the trajectory with who is in the class.
.sn_fitted <- function(ms) {
  A <- ms$parameters$alpha
  if (!is.null(ms$xmat)) {
    p    <- ncol(ms$design)
    xbar <- colMeans(ms$xmat)
    shift <- vapply(ms$parameters$gamma, function(G) as.vector(G %*% xbar),
                    numeric(p))
    A <- A + t(matrix(shift, nrow = p))
  }
  if (!is.null(ms$parameters[["lambda"]]))
    return(t(vapply(seq_len(nrow(A)), function(k)
      as.vector(.sn_design(ms, k) %*% A[k, ]), numeric(nrow(ms$design)))))
  t(ms$design %*% t(A))
}

# ------------------------------------------------------------------------------
# Initialisation
# ------------------------------------------------------------------------------

# Per-case ordinary least squares growth factors, used to place the starting
# values on the data's own scale.
#
# Returns the factor estimates (NA for a case observing fewer occasions than
# there are coefficients) along with the pooled within-case residual variance,
# which is a much better starting Theta than any constant would be.
.sn_case_factors <- function(design, X) {
  n <- nrow(X); p <- ncol(design)
  fac <- matrix(NA_real_, n, p)
  ss <- 0; df <- 0

  for (pat in .sn_patterns(X)) {
    cols <- pat$cols; rows <- pat$rows
    if (length(cols) < p) next
    Lp <- design[cols, , drop = FALSE]
    Yp <- X[rows, cols, drop = FALSE]
    B  <- tryCatch(t(qr.solve(Lp, t(Yp))), error = function(e) NULL)
    if (is.null(B)) next
    fac[rows, ] <- B
    if (length(cols) > p) {
      resid <- Yp - B %*% t(Lp)
      ss <- ss + sum(resid^2)
      df <- df + length(rows) * (length(cols) - p)
    }
  }

  theta0 <- if (df > 0) ss / df else stats::var(as.vector(X), na.rm = TRUE) / 2
  list(fac = fac, theta0 = max(theta0, 1e-3))
}

# Starting values: a random case's own growth curve per class.
#
# The package seeds a Gaussian mixture by picking K rows of X as the starting
# means; the analogue here is to pick K cases and take their fitted growth
# factors, which puts every class on a trajectory the data actually contain and
# is scale-free in the way a fixed perturbation is not. Psi starts at the
# between-case covariance of those factor estimates with the sampling
# contribution removed, which is the classical method-of-moments estimate.
#' @exportS3Method
init_params.structured_normal <- function(model_state, X, resp,
                                          random_state = NULL, ...) {
  if (!is.null(model_state$fmm))
    return(.fmm_init(model_state, X, random_state))
  if (!is.null(model_state$sog))
    return(.sog_init(model_state, X, random_state))
  if (!is.null(random_state)) set.seed(random_state)

  K  <- model_state$n_components
  L  <- model_state$design
  Tn <- nrow(L); p <- ncol(L)
  q  <- length(model_state$r_cols)

  m      <- .sn_m(model_state)
  cf     <- .sn_case_factors(L, X)
  fac    <- cf$fac
  theta0 <- cf$theta0
  ok     <- which(stats::complete.cases(fac))

  # With covariates on the growth factors, start Gamma at the pooled regression
  # of the case-level OLS factors on x and work from then on with the residuals.
  # Two reasons, both about starting where the model will end up: alpha is now
  # an intercept rather than a mean, so seeding it from a raw case factor would
  # place it off by Gamma x_i; and the between-case spread that seeds Psi is the
  # spread of the *residualised* factors, since whatever x explains is no longer
  # random variation within a class.
  gamma0 <- matrix(0, p, m)
  if (m > 0L && length(ok) > m + 1L) {
    Zok <- cbind(1, model_state$xmat[ok, , drop = FALSE])
    B   <- tryCatch(qr.solve(Zok, fac[ok, , drop = FALSE]),
                    error = function(e) NULL)          # (1 + m) x p
    if (!is.null(B) && all(is.finite(B))) {
      gamma0 <- t(B[-1L, , drop = FALSE])              # p x m
      fac    <- fac - model_state$xmat %*% t(gamma0)
    }
  }

  pooled <- if (length(ok)) colMeans(fac[ok, , drop = FALSE]) else
    qr.solve(L, colMeans(X, na.rm = TRUE))
  spread <- if (length(ok) > 1L)
    apply(fac[ok, , drop = FALSE], 2, stats::sd) else rep(1, p)
  spread[!is.finite(spread) | spread <= 0] <- 1

  alpha <- matrix(0, K, p)
  seeds <- if (length(ok) >= K) sample(ok, K) else rep(NA_integer_, K)
  for (k in seq_len(K)) {
    alpha[k, ] <- if (!is.na(seeds[k])) fac[seeds[k], ] else
      pooled + stats::rnorm(p, 0, spread)
  }

  # Between-case covariance of the OLS factors overstates Psi by the sampling
  # variance of the estimates themselves, theta * (L'L)^{-1}; subtracting it is
  # the standard moment correction. Halved as a starting value because starting
  # too small converges up more gracefully than starting too large converges
  # down (an over-large Psi flattens the responsibilities in the first E-step).
  psi0 <- diag(0, q)
  if (q > 0) {
    S <- if (length(ok) > p) stats::cov(fac[ok, , drop = FALSE]) else
      diag(spread^2, p)
    S <- S - theta0 * tryCatch(solve(crossprod(L)),
                               error = function(e) diag(0, p))
    psi0 <- .sn_psi_pd(S[model_state$r_cols, model_state$r_cols,
                         drop = FALSE] / 2)
  }

  model_state$parameters$alpha <- alpha
  model_state$parameters$gamma <- rep(list(gamma0), K)
  model_state$parameters$psi   <- rep(list(psi0), K)
  model_state$parameters$theta <- matrix(theta0, K, Tn)
  if (!is.null(model_state$theta_pairs))
    model_state$parameters$theta_cov <-
      matrix(0, K, nrow(model_state$theta_pairs))
  # Fixed and tied cells (R/sn_constraints.R) hold from the first E-step.
  .sn_cons_enforce(.sn_psi_apply_fixed(model_state))
}

# ------------------------------------------------------------------------------
# Likelihood
# ------------------------------------------------------------------------------

#' @exportS3Method
log_likelihood.structured_normal <- function(model_state, X, ...) {
  n <- nrow(X)
  K <- model_state$n_components
  L <- model_state$design

  pats    <- .sn_patterns(X)
  log_eps <- matrix(0, n, K)

  Sig <- lapply(seq_len(K), function(k) .sn_sigma(model_state, k))
  mu  <- lapply(seq_len(K), function(k) .sn_mu(model_state, k))
  # A Psi outside the positive semi-definite cone is a legitimate estimate so
  # long as Sigma_k stays positive definite; once it does not, there is no
  # likelihood at all. Only the Newton finish can put Psi there (EM's update
  # is a sum of outer products), and NaN is what makes the finish's line
  # search refuse the step, where .sn_chol()'s ridge would quietly score a
  # point that does not exist.
  # `full[k] <<- list(.)`, not `full[[k]] <<- .`: assigning NULL through `[[`
  # deletes the slot, which shifted the later classes' factors down one and,
  # for the last class, left nothing to read.
  full <- vector("list", K)
  # The same holds once the residual variances may cross zero (`theta_nat`,
  # .sn_to_natural()), with the floor they had on the log scale kept as a
  # margin (.sn_pd_margin()).
  nat <- isTRUE(model_state$theta_nat) || isTRUE(model_state$sog$theta_nat)
  live <- vapply(seq_len(K), function(k) {
    neg_th <- nat || any(model_state$parameters$theta[k, ] < 0)
    if (!length(model_state$r_cols) && !neg_th) return(TRUE)
    full[k] <<- list(tryCatch(chol(Sig[[k]]), error = function(e) NULL))
    # Half the steps' margin, so that a point a step accepted on the line
    # is not refused here for rounding (the two build Sigma differently).
    if (neg_th) return(!is.null(full[[k]]) &&
                         .sn_pd_margin(Sig[[k]], .sn_theta_floor / 2))
    if (!is.null(full[[k]])) return(TRUE)
    !(neg_th || (length(model_state$r_cols) &&
        min(eigen(model_state$parameters$psi[[k]], symmetric = TRUE,
                  only.values = TRUE)$values) < 0))
  }, logical(1))
  log_eps[, !live] <- NaN
  # Each cell's factor and inverse, kept for the M-step and the finish's
  # curvature at the same point (.sn_factors()).
  fac <- .sn_factors(Sig, pats, X)

  for (j in seq_along(pats)) {
    pat <- pats[[j]]
    cols <- pat$cols; rows <- pat$rows
    # A case observing nothing contributes a flat likelihood, which is what
    # keeps it in the sample with its class probabilities equal to the
    # marginal ones rather than dropping it.
    if (!length(cols)) next
    o <- length(cols)

    if (is.null(model_state$xmat)) {
      # Every case of the pattern shares each class's mean, so with yc the
      # data about the pattern's means, d = mu - cm and P = Sigma^-1,
      # (y - mu)' P (y - mu) = yc' P yc - 2 d' P yc + d' P d: a fixed linear
      # combination of the columns of W (the off-diagonal cells of P count
      # twice) plus a constant, and so one product over the pattern's data for
      # every class at once.
      ut  <- pat$ut
      off <- ifelse(ut[, 1L] == ut[, 2L], 1, 2)
      cf <- list(); cst <- numeric(0); ks <- integer(0)
      for (k in which(live)) {
        fc <- fac[[k]][[j]]
        if (is.null(fc)) { log_eps[rows, k] <- -1e10; next }
        ch  <- fc$ch
        P   <- fc$P
        d   <- mu[[k]][cols] - pat$cm
        Pd  <- as.vector(P %*% d)
        cf  <- c(cf, list(c(P[ut] * off, -2 * Pd)))
        cst <- c(cst, -0.5 * (o * log(2 * pi) + 2 * sum(log(diag(ch))) +
                                sum(d * Pd)))
        ks  <- c(ks, k)
      }
      if (!length(ks)) next
      # Halving the coefficients is exact, and saves a pass over the result;
      # a pattern holding every case and class is the whole matrix.
      Q <- pat$W %*% (-0.5 * do.call(cbind, cf)) + rep(cst, each = length(rows))
      if (length(rows) == n && length(ks) == K) log_eps <- Q
      else log_eps[rows, ks] <- Q
      next
    }

    for (k in which(live)) {
      ch <- fac[[k]][[j]]$ch
      if (is.null(ch)) { log_eps[rows, k] <- -1e10; next }

      R <- .sn_resid(X, mu[[k]], rows, cols, pat$Y)
      z <- backsolve(ch, t(R), transpose = TRUE)          # |cols| x n_rows
      log_eps[rows, k] <- -0.5 * (length(cols) * log(2 * pi) +
                                    2 * sum(log(diag(ch))) + colSums(z^2))
    }
  }
  log_eps
}

# ------------------------------------------------------------------------------
# M-step
# ------------------------------------------------------------------------------
#
# Two passes over the (class, pattern) grid.
#
# Pass 1 computes, for every case, the conditional mean b_ik and variance V of
# its random effects given its own data and a hypothetical class membership,
#
#     b_ik = Psi_k Lambda_r' Sigma_k^{-1} (y_i - Lambda alpha_k)
#     V_kP = Psi_k - Psi_k Lambda_r' Sigma_k^{-1} Lambda_r Psi_k
#
# and accumulates from them the growth-mean normal equations and the Psi update.
# Note that V depends on the missingness pattern but not on the case, which is
# what makes the pattern grouping exact rather than an approximation.
#
# Pass 2 recomputes the residuals at the *new* growth means and updates Theta.
# Splitting the two is a conditional maximisation step (ECM): alpha is maximised
# given the old Theta and Theta given the new alpha, which is monotone in the
# Q-function just as a joint maximisation would be, and avoids the fixed-point
# iteration that solving them simultaneously would require.
#
# Covariates on the growth factors change only the first of the two normal
# equations, and only in its bookkeeping. Writing B_k = [alpha_k, Gamma_k] and
# z_i = (1, x_i), the mean of case i in class k is Lambda B_k z_i =
# (z_i' kron Lambda) vec(B_k), so the weighted least-squares system in vec(B_k)
# accumulates
#
#     A   += (sum_i w_ik z_i z_i')  kron  (Lambda_P' W_P Lambda_P)
#     rhs += vec( Lambda_P' W_P (sum_i w_ik r_i z_i') )
#
# which is the unconditional system exactly when z_i = 1. The one thing that is
# genuinely new is the *constraint*: with Gamma held equal across classes but
# alpha free -- the conventional default -- the K systems no
# longer separate, so they are assembled into one system of K p + p m equations
# by scattering each class's block into a shared index map. With Gamma free
# across classes, or absent, the system is block diagonal again and each class
# is solved on its own exactly as it was before covariates existed.
#' @exportS3Method
m_step.structured_normal <- function(model_state, X, resp, weights = NULL, ...) {
  if (!is.null(weights)) resp <- sweep(resp, 1, weights, "*")
  if (!is.null(model_state$fmm))
    return(.fmm_m_step(model_state, X, resp, weights))
  if (!is.null(model_state$sog))
    return(.sog_m_step(model_state, X, resp, weights))

  K  <- model_state$n_components
  L  <- model_state$design
  Tn <- nrow(L); p <- ncol(L)
  q  <- length(model_state$r_cols)
  Lr <- if (q) L[, model_state$r_cols, drop = FALSE] else NULL

  m  <- .sn_m(model_state)
  d  <- m + 1L
  Z  <- .sn_z(model_state, nrow(X))

  model_state <- .sn_to_natural(model_state, X)
  pats  <- .sn_patterns(X)
  prior <- .sn_theta_prior(model_state, X, weights)

  # Free residual covariances have no closed-form update: the update below
  # takes Theta from the diagonal of the expected residual cross-products,
  # and with a pattern of free cells that is not decomposable (two waves
  # linked by two lag covariances already close a four-cycle) there is no
  # closed form at all. So the generalised step below maximises the expected
  # complete-data log-likelihood over Psi and Theta directly; a step that
  # cannot be taken leaves the state where it was, which keeps EM monotone.
  # The missing occasions are filled in first (.sn_complete_moments()), so
  # that step works on one T x T matrix per class rather than one per
  # pattern of missingness: on stress sets with 9 and 264 patterns it reached
  # the same maximum in as many iterations, 1.3x and 4x faster.
  if (!is.null(model_state$theta_pairs))
    return(.sn_cov_step(model_state, X, resp, pats, impute = TRUE,
                        prior = prior) %||% model_state)

  # At or past the edge of the cone the update below cannot move Psi outward,
  # nor take a residual variance below zero once they may cross it: its
  # Theta is a sum of squares.
  if (isTRUE(model_state$theta_nat))
    return(.sn_cov_step(model_state, X, resp, pats, prior = prior) %||%
             model_state)
  if (q && .sn_psi_at_edge(model_state)) {
    out <- .sn_cov_step(model_state, X, resp, pats, prior = prior)
    if (!is.null(out)) return(out)
  }

  alpha <- model_state$parameters$alpha
  gamma <- model_state$parameters$gamma
  psi   <- model_state$parameters$psi
  theta <- model_state$parameters$theta

  # Without growth covariates every case of a missingness pattern shares its
  # mean, so both passes run on each pattern's class-weighted totals
  # (`mom`); with them, on the cases.
  moments <- m == 0L
  mom   <- lapply(seq_len(K), function(k) vector("list", length(pats)))
  # Posterior means of the random effects, kept for the second pass: one
  # n x q matrix per class.
  bhat  <- if (!moments) lapply(seq_len(K), function(k) matrix(0, nrow(X), q))
  # Posterior variances, one q x q matrix per (class, pattern).
  vhat  <- vector("list", K)

  # On the moment path each pattern's class-weighted totals for every class
  # at once: one product of the pattern's data, and of its squares, with its
  # rows of `resp`, where a product per class read the data K times.
  # The totals are taken about the pattern's means (`W`) and moved back.
  pm <- if (moments) lapply(pats, function(pt) {
    if (!length(pt$cols)) return(NULL)
    RS <- if (length(pt$rows) == nrow(resp)) resp else resp[pt$rows, , drop = FALSE]
    list(M = crossprod(pt$W, RS), sw = colSums(RS))
  })

  psi_num <- lapply(seq_len(K), function(k) matrix(0, q, q))
  psi_den <- numeric(K)
  alpha_new <- alpha
  gamma_new <- gamma

  # Per-class blocks of the growth-coefficient system, in vec(B_k) order.
  A_k   <- lapply(seq_len(K), function(k) matrix(0, p * d, p * d))
  rhs_k <- lapply(seq_len(K), function(k) numeric(p * d))

  # ---- Pass 1: random-effect posteriors, growth coefficients, Psi ------------
  # Each cell's inverse is the E-step's, kept at this point (.sn_factors()).
  fac <- .sn_factors(lapply(seq_len(K), function(k) .sn_sigma(model_state, k)),
                     pats, X)
  # And what each pattern's cells need that no class changes, built once per
  # pattern rather than once per (class, pattern) cell: the design's rows, the
  # identity, the means' outer product and where the upper triangle's
  # cross-products land in the full matrix (`i1`, and mirrored, `i2`).
  mpre <- lapply(pats, function(pt) {
    cols <- pt$cols; o <- length(cols)
    if (!o) return(NULL)
    i1 <- (pt$ut[, 2L] - 1L) * o + pt$ut[, 1L]
    i2 <- (pt$ut[, 1L] - 1L) * o + pt$ut[, 2L]
    list(LP = L[cols, , drop = FALSE], LrP = if (q) Lr[cols, , drop = FALSE],
         I = diag(o), ccm = tcrossprod(pt$cm), i1 = i1, i2 = i2,
         nu = nrow(pt$ut), Z0 = matrix(0, o, o))
  })
  for (k in seq_len(K)) {
    vhat[[k]] <- vector("list", length(pats))
    mu  <- .sn_mu(model_state, k)
    th  <- theta[k, ]

    for (ip in seq_along(pats)) {
      cols <- pats[[ip]]$cols; rows <- pats[[ip]]$rows
      if (!length(cols)) next

      wk <- if (!moments) resp[rows, k]
      sw <- if (moments) pm[[ip]]$sw[k] else sum(wk)

      fc <- fac[[k]][[ip]]
      if (is.null(fc)) next
      Sinv <- fc$P

      mp   <- mpre[[ip]]
      LP   <- mp$LP
      Winv <- 1 / th[cols]
      LWL  <- crossprod(LP * Winv, LP)                 # p x p

      if (moments) {
        # Every case of the pattern shares G, V and the mean, so the pass
        # needs the data only through its class-weighted totals: with
        # r_i = y_i - mu the posterior mean is G r_i, sum_i w_i B_i B_i' is
        # G C2 G', and sum_i w_i (y_i - Lambda_r B_i) is s1 - H c1 for
        # H = Lambda_r G. One pass over the pattern's rows, not ten.
        mo <- mu[cols]
        cm <- pats[[ip]]$cm
        Mk <- pm[[ip]]$M[, k]; nu <- mp$nu
        s1c <- Mk[nu + seq_along(cols)]
        S2 <- mp$Z0
        S2[mp$i1] <- S2[mp$i2] <- Mk[seq_len(nu)]
        S2 <- S2 + tcrossprod(cm, s1c) + tcrossprod(s1c, cm) + sw * mp$ccm
        s1 <- s1c + sw * cm
        c1 <- s1 - sw * mo
        if (q) {
          LrP <- mp$LrP
          G   <- tcrossprod(psi[[k]], LrP) %*% Sinv    # q x |cols|
          V   <- psi[[k]] - G %*% LrP %*% psi[[k]]
          C2  <- S2 - tcrossprod(s1, mo) - tcrossprod(mo, s1) + sw * tcrossprod(mo)
          psi_num[[k]] <- psi_num[[k]] + G %*% tcrossprod(C2, G) + sw * V
          H   <- LrP %*% G                             # |cols| x |cols|
          res_sum <- s1 - as.vector(H %*% c1)
        } else {
          V <- NULL; H <- matrix(0, length(cols), length(cols)); res_sum <- s1
        }
        mom[[k]][[ip]] <- list(s1 = s1, S2 = S2, H = H, mo = mo, sw = sw)
        # Assigned only when there is one: NULL into a list slot deletes it.
        if (q) vhat[[k]][[ip]] <- V
        psi_den[k] <- psi_den[k] + sw
        A_k[[k]]   <- A_k[[k]] + sw * LWL
        rhs_k[[k]] <- rhs_k[[k]] + as.vector(crossprod(LP * Winv, res_sum))
        next
      }

      R  <- .sn_resid(X, mu, rows, cols, pats[[ip]]$Y)

      if (q) {
        LrP <- mp$LrP
        G   <- tcrossprod(psi[[k]], LrP) %*% Sinv      # q x |cols|
        B   <- tcrossprod(R, G)                        # n_rows x q
        V   <- psi[[k]] - G %*% LrP %*% psi[[k]]
        vhat[[k]][[ip]] <- V
        bhat[[k]][rows, ] <- B
        psi_num[[k]] <- psi_num[[k]] + crossprod(B, wk * B) + sw * V
        adj <- tcrossprod(B, LrP)                      # random part, removed
      } else {
        adj <- 0
      }
      psi_den[k] <- psi_den[k] + sw

      # Growth-coefficient normal equations, weighted by the inverse residual
      # variance of the occasions this pattern observes.
      Zp   <- Z[rows, , drop = FALSE]                  # n_rows x d
      Res  <- pats[[ip]]$Y - adj

      A_k[[k]]   <- A_k[[k]] + kronecker(crossprod(Zp, wk * Zp), LWL)
      rhs_k[[k]] <- rhs_k[[k]] +
        as.vector(crossprod(LP * Winv, crossprod(Res, wk * Zp)))
    }
  }

  # ---- Solve for alpha (and Gamma), with the class-equality constraint -------
  co <- .sn_solve_coef(model_state, A_k, rhs_k, psi_den)
  alpha_new <- co$alpha
  gamma_new <- co$gamma

  # ---- Psi, with the class-equality constraint imposed by pooling ------------
  if (q) {
    if (!is.null(model_state$psi_fixed)) {
      psi <- .sn_psi_constrained(psi_num, psi_den, psi,
                                 .sn_psi_slots(model_state))
    } else if (model_state$psi_equal) {
      num <- Reduce(`+`, psi_num)
      den <- sum(psi_den)
      shared <- .sn_psi_pd(if (den > 1e-8) num / den else psi[[1L]])
      psi <- rep(list(shared), K)
    } else if (identical(.sn_psi_type(model_state), "variances") && q > 1L) {
      psi <- .sn_psi_variances(psi_num, psi_den, psi)
    } else {
      for (k in seq_len(K))
        if (psi_den[k] > 1e-8)
          psi[[k]] <- .sn_psi_pd(psi_num[[k]] / psi_den[k])
    }
  }

  # ---- Pass 2: residual variances at the new growth means --------------------
  th_num <- matrix(0, K, Tn)
  th_den <- matrix(0, K, Tn)

  updated <- model_state
  updated$parameters$alpha <- alpha_new
  updated$parameters$gamma <- gamma_new

  for (k in seq_len(K)) {
    mu <- .sn_mu(updated, k)
    for (ip in seq_along(pats)) {
      cols <- pats[[ip]]$cols; rows <- pats[[ip]]$rows
      if (!length(cols)) next

      if (moments) {
        mm <- mom[[k]][[ip]]
        # A pattern pass 1 could not factor carries no random-effect term,
        # as on the case-level path.
        if (is.null(mm)) {
          wk <- resp[rows, k]
          E  <- .sn_resid(X, mu, rows, cols, pats[[ip]]$Y)
          th_num[k, cols] <- th_num[k, cols] + colSums(wk * E^2)
          th_den[k, cols] <- th_den[k, cols] + sum(wk)
          next
        }
        # E_i = y_i - mu_new - H (y_i - mu_old) = P y_i + c with P = I - H,
        # so sum_i w_i E_i^2 is the diagonal of P S2 P' + 2 (P s1) c' + sw c c'.
        P  <- mpre[[ip]]$I - mm$H
        cc <- as.vector(mm$H %*% mm$mo) - mu[cols]
        Ps <- as.vector(P %*% mm$s1)
        ee <- rowSums((P %*% mm$S2) * P) + 2 * Ps * cc + mm$sw * cc^2
        V  <- if (q) vhat[[k]][[ip]]
        corr <- if (!is.null(V)) {
          LrP <- mpre[[ip]]$LrP
          rowSums((LrP %*% V) * LrP)
        } else 0
        th_num[k, cols] <- th_num[k, cols] + ee + mm$sw * corr
        th_den[k, cols] <- th_den[k, cols] + mm$sw
        next
      }
      wk <- resp[rows, k]
      sw <- sum(wk)
      E  <- .sn_resid(X, mu, rows, cols, pats[[ip]]$Y)

      corr <- 0
      if (q) {
        LrP <- Lr[cols, , drop = FALSE]
        E   <- E - tcrossprod(bhat[[k]][rows, , drop = FALSE], LrP)
        V   <- vhat[[k]][[ip]]
        # The residual carries the uncertainty in the random effect as well as
        # the squared point residual: E[(y - Lambda_r u)^2] = e^2 + Lambda_r V
        # Lambda_r' on the diagonal. Omitting it is the classic mistake that
        # makes Theta collapse towards zero.
        if (!is.null(V)) corr <- rowSums((LrP %*% V) * LrP)
      }

      th_num[k, cols] <- th_num[k, cols] + colSums(wk * E^2) + sw * corr
      th_den[k, cols] <- th_den[k, cols] + sw
    }
  }

  # The variance prior (.sn_theta_prior()): c pseudo-cases per class at the
  # marginal variance, before any pooling, as .pool_variances_over_classes()
  # adds them (R/gaussian.R).
  if (!is.null(prior)) {
    th_num <- th_num + prior$c * rep(prior$s2, each = K)
    th_den <- th_den + prior$c
  }

  if (model_state$theta_shared_occasions) {
    th_num[] <- rowSums(th_num)
    th_den[] <- rowSums(th_den)
  }
  if (model_state$theta_equal) {
    th_num[] <- rep(colSums(th_num), each = K)
    th_den[] <- rep(colSums(th_den), each = K)
  }

  # Fixed and tied residual variances (a growth mixture's `fix`): Q is a sum
  # of one term per cell, so a tie takes the pooled ratio of its cells and a
  # fixed cell its value, each the exact constrained maximiser.
  gt <- .sn_cons(model_state)$theta
  if (!is.null(gt)) {
    tl <- !is.na(gt$tie)
    if (any(tl)) {
      th_num[tl] <- stats::ave(th_num[tl], gt$tie[tl], FUN = sum)
      th_den[tl] <- stats::ave(th_den[tl], gt$tie[tl], FUN = sum)
    }
  }
  keep  <- th_den > 1e-8
  theta[keep] <- pmax(th_num[keep] / th_den[keep], .sn_theta_floor)
  if (!is.null(gt) && any(!is.na(gt$fixed)))
    theta[!is.na(gt$fixed)] <- gt$fixed[!is.na(gt$fixed)]

  model_state$parameters$alpha <- alpha_new
  model_state$parameters$gamma <- gamma_new
  model_state$parameters$psi   <- psi
  model_state$parameters$theta <- theta
  model_state
}

# ------------------------------------------------------------------------------
# Free parameters
# ------------------------------------------------------------------------------

#' @exportS3Method
n_parameters.structured_normal <- function(model_state, ...) {
  if (!is.null(model_state$sog)) return(.sog_n_parameters(model_state))
  K  <- model_state$n_components
  p  <- ncol(model_state$design)
  Tn <- nrow(model_state$design)
  q  <- length(model_state$r_cols)
  m  <- .sn_m(model_state)

  n_psi   <- if (!is.null(model_state$psi_fixed) && q)
    .sn_psi_slots(model_state)$n else switch(.sn_psi_type(model_state),
    equal     = q * (q + 1L) / 2L,
    variances = K * q + q * (q - 1L) / 2L,
    q * (q + 1L) / 2L * K)
  n_theta <- (if (model_state$theta_shared_occasions) 1L else Tn) *
    (if (model_state$theta_equal) 1L else K)
  n_gamma <- p * m * (if (model_state$gamma_equal) 1L else K)
  n_pairs <- if (is.null(model_state$theta_pairs)) 0L else
    nrow(model_state$theta_pairs) * (if (.sn_cov_equal(model_state)) 1L else K)

  # A fixed cell is no parameter and a tie is one (R/sn_constraints.R).
  n_lam   <- .fmm_n_loadings(model_state)
  gs <- .sn_cons(model_state)
  # A factor mixture's loadings are a grid of their own there.
  if (!is.null(gs)) return(.sn_cons_n(gs) + n_gamma + n_psi +
                             if (is.null(gs$lambda)) n_lam else 0L)

  K * p + n_gamma + n_psi + n_theta + n_pairs + n_lam
}
