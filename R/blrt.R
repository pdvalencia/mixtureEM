# ==============================================================================
# Bootstrap Likelihood Ratio Test (BLRT) - DYNAMIC MEASUREMENT
# ==============================================================================

# ------------------------------------------------------------------------------
# HELPER: Dynamically generate synthetic data from a fitted measurement model
# (Uses "Duck Typing" to perfectly handle any S3 class name)
# ------------------------------------------------------------------------------
generate_synthetic_data <- function(mm, classes, N) {
  # A time-block model is a column-partitioned model just like `nested`: each
  # occasion's sub-model generates its own block and the blocks are laid out
  # time-major, which reproduces the original column order exactly.
  #
  # Deliberately NOT widened to also cover `group_blocks`: unlike time blocks,
  # a group-blocks row is structurally missing everywhere but its own group's
  # block, and this generator has no group label to reproduce that pattern, so
  # naively generating fully-observed data for every group would not resemble
  # the real design the null distribution is supposed to approximate. A
  # `group_blocks` model falls through to the `stop()` below until that's
  # built; use `blrt()`/`compare_mixtures()` on the pooled (non-grouped) data
  # to choose the number of classes, as Collins & Lanza do (sec. 5.7.1),
  # before fitting the multiple-group model.
  if (inherits(mm, c("nested", "time_blocks"))) {
    res <- list()
    for (name in names(mm$models)) {
      res[[name]] <- generate_synthetic_data(mm$models[[name]], classes, N)
    }
    return(do.call(cbind, res))
  }

  is_cont   <- !is.null(mm$parameters$means)
  is_poly   <- !is.null(mm$max_val)
  is_bin    <- !is.null(mm$parameters$pis) && is.null(mm$max_val)
  is_count  <- !is.null(mm$parameters$rates)
  is_growth <- !is.null(mm$parameters$coefs)
  is_gmm    <- !is.null(mm$parameters$alpha)

  # A growth mixture model draws a whole T-vector at once rather than one value
  # per occasion independently: the within-class random effects are exactly what
  # makes a case's occasions correlated, so generating them occasion by occasion
  # would produce a null distribution for a model nobody fitted. The class's
  # implied covariance is the structured Sigma, and a multivariate normal draw
  # from it is a Cholesky factor times a standard normal vector.
  if (is_gmm) {
    Tn    <- nrow(mm$design)
    X_gen <- matrix(0, nrow = N, ncol = Tn)
    chols <- lapply(seq_len(mm$n_components),
                    function(k) .sn_chol(.sn_sigma(mm, k)))

    # With covariates on the growth factors the class mean is a case-level
    # quantity, so the replicate is generated *conditional on the observed x* --
    # the covariates are exogenous and are not resampled, which is what makes
    # the null distribution the one for the model that was fitted. That requires
    # the replicate to have as many cases as the original.
    has_x <- !is.null(mm$xmat)
    if (has_x && N != nrow(mm$xmat))
      stop(sprintf(
        paste0("A growth mixture model with covariates on the growth factors ",
               "generates replicates conditional on the observed covariates, ",
               "so a replicate must have one case per original case (%d ",
               "requested, %d available)."), N, nrow(mm$xmat)), call. = FALSE)
    mu <- if (has_x) lapply(seq_len(mm$n_components), function(k) .sn_mu(mm, k))
          else NULL
    fitted <- if (has_x) NULL else .sn_fitted(mm)      # K x T

    for (i in seq_len(N)) {
      k   <- classes[i]
      m_i <- if (has_x) mu[[k]][i, ] else fitted[k, ]
      X_gen[i, ] <- m_i + as.vector(crossprod(chols[[k]], rnorm(Tn)))
    }
    return(X_gen)
  }

  # A binary growth mixture (R/gmm_binary.R) draws each case's random effects
  # first, b = L_k z, and its answers given them: drawn occasion by occasion
  # from the class curve alone, as the LCGA branch below would, the replicate
  # would come from the model with no random effects.
  if (inherits(mm, "binary_growth")) {
    D  <- mm$design; Lr <- D[, mm$r_cols, drop = FALSE]
    X_gen <- matrix(0, nrow = N, ncol = nrow(D))
    for (i in seq_len(N)) {
      k   <- classes[i]
      b   <- mm$parameters$chol[[k]] %*% stats::rnorm(length(mm$r_cols))
      eta <- as.vector(D %*% mm$parameters$coefs[k, ] + Lr %*% b)
      X_gen[i, ] <- stats::rbinom(length(eta), 1L, stats::plogis(eta))
    }
    return(X_gen)
  }

  # A growth model's class parameters are coefficients rather than one value per
  # column, so the trajectory has to be evaluated before anything can be drawn;
  # after that it generates exactly like the flat model of the same family, one
  # draw per occasion. Class enumeration matters more here than almost anywhere
  # else in the package — how many trajectory groups there are is usually the
  # research question — so the BLRT has to reach this model.
  if (is_growth) {
    mu <- .lcga_fitted(mm)                    # K x T on the response scale
    Tn <- ncol(mu)
    if (isTRUE(mm$fam$has_inflation)) pz <- .lcga_inflation(mm)
    X_gen <- matrix(0, nrow = N, ncol = Tn)
    for (i in seq_len(N)) {
      m_i <- mu[classes[i], ]
      X_gen[i, ] <- switch(
        mm$fam$name,
        binomial = rbinom(Tn, 1, prob = m_i),
        poisson  = rpois(Tn, lambda = m_i),
        zip      = rpois(Tn, lambda = m_i) * (runif(Tn) >= pz[classes[i], ]),
        negbin   = stats::rnbinom(Tn, mu = m_i, size = 1 / pmax(
          mm$parameters$overdispersion[classes[i], ], 1e-12)))
    }
    return(X_gen)

  } else if (is_count) {
    rates <- mm$parameters$rates
    D     <- ncol(rates)
    X_gen <- matrix(0L, nrow = N, ncol = D)
    pz    <- mm$parameters$inflation      # zero-inflated items only
    for (i in 1:N) {
      X_gen[i, ] <- rpois(D, lambda = rates[classes[i], ])
      if (!is.null(pz)) X_gen[i, runif(D) < pz[classes[i], ]] <- 0L
      if (!is.null(mm$parameters$overdispersion))
        X_gen[i, ] <- stats::rnbinom(D, mu = rates[classes[i], ], size = 1 / pmax(
          mm$parameters$overdispersion[classes[i], ], 1e-12))
    }
    return(X_gen)

  } else if (is_cont) {
    D <- ncol(mm$parameters$means)
    X_gen <- matrix(0, nrow = N, ncol = D)
    for (i in 1:N) {
      vars <- if (!is.null(mm$parameters$covariances)) mm$parameters$covariances[classes[i], ] else rep(1, D)
      X_gen[i, ] <- rnorm(D, mean = mm$parameters$means[classes[i], ], sd = sqrt(vars))
    }
    return(X_gen)

  } else if (is_poly) {
    D <- ncol(mm$parameters$pis)
    M <- mm$max_val
    n_items <- D / M
    X_gen <- matrix(0L, nrow = N, ncol = n_items)
    for (i in 1:N) {
      probs <- matrix(mm$parameters$pis[classes[i], ], nrow = n_items, ncol = M, byrow = TRUE)
      for (j in 1:n_items) {
        X_gen[i, j] <- sample(1:M, 1, prob = probs[j, ])
      }
    }
    return(X_gen)

  } else if (is_bin) {
    D <- ncol(mm$parameters$pis)
    X_gen <- matrix(0, nrow = N, ncol = D)
    for (i in 1:N) {
      X_gen[i, ] <- rbinom(D, 1, prob = mm$parameters$pis[classes[i], ])
    }
    return(X_gen)

  } else {
    stop(sprintf("Unsupported measurement model parameters. S3 Class: %s", paste(class(mm), collapse=", ")))
  }
}

# The descriptor and engine arguments that reproduce a fitted growth model at a
# different number of classes.
#
# Everything here is already on the fitted object; the only thing missing was a
# door. Building it by hand meant calling .lcga_design(), which is internal, and
# knowing which of the emission's fields are engine arguments -- so in practice
# the BLRT was unreachable for the models whose class enumeration is most often
# the research question.
#
# The covariates on the growth factors come across too. They are exogenous and
# are not resampled (see generate_synthetic_data()), so a replicate has one case
# per original case, which is what the BLRT does anyway.
.blrt_growth_spec <- function(fit) {
  if (!inherits(fit, c("gmm", "lcga")))
    stop(sprintf(
      paste0("`from_fit` takes a model fitted by fit_gmm() or fit_lcga(); ",
             "this is a %s. For every other model the specification is the ",
             "`measurement` argument, which blrt() already takes."),
      paste(class(fit), collapse = "/")), call. = FALSE)

  g <- fit$growth
  if (is.null(fit$data))
    stop("`from_fit` needs the fitted model's data, which this object does ",
         "not carry.", call. = FALSE)

  if (!is.null(g$fix))
    stop(paste0("blrt() cannot bootstrap a growth mixture with fixed values: ",
                "they name classes, and the model with one class fewer has no ",
                "rule for which class keeps them. Compare the fits with ",
                "vlmr_test() or BIC instead."), call. = FALSE)

  binary <- identical(g$family, "binomial") && inherits(fit, "gmm")
  args <- if (inherits(fit, "lcga"))
    list(design = g$design, family = g$family,
         dispersion_structure = g$dispersion %||% "occasion",
         inflation_design = g$inflation_design)
  else if (binary)
    list(design = g$design, random_effects = g$random_effects,
         psi = g$psi_type, n_quadrature = g$n_quadrature)
  else
    list(design                  = g$design,
         random_effects          = g$random_effects,
         psi                     = g$psi_type %||%
                                   (if (isTRUE(g$psi_equal)) "equal" else "free"),
         residual                = if (isTRUE(g$residual_constant)) "constant"
                                   else "occasion",
         residual_equal          = isTRUE(g$residual_equal),
         theta_pairs             = g$residual_pairs,
         growth_covariates       = fit$mm$xmat,
         growth_covariates_equal = isTRUE(g$covariate_equal))

  # The fit's own prior strengths, so the bootstrap refits the model the
  # user fitted (a plain-ML fit stays plain ML); anything passed to blrt()
  # explicitly still wins.
  if (!is.null(fit$bayes_constants))
    args$bayes_constants <- fit$bayes_constants

  list(indicators  = fit$data,
       measurement = if (inherits(fit, "lcga")) "lcga" else
                     if (binary) "binary_growth" else "structured_normal",
       args        = args)
}

# ------------------------------------------------------------------------------
# MAIN BLRT FUNCTION
# ------------------------------------------------------------------------------

#' Bootstrap Likelihood Ratio Test (BLRT) for Class Enumeration
#'
#' @description
#' Tests whether a model with more classes fits significantly better than one
#' with fewer, using a parametric bootstrap to approximate the null
#' distribution of the likelihood-ratio statistic. This avoids the known
#' violation of standard chi-squared regularity conditions in mixture models,
#' where the null places a parameter on the boundary of the parameter space.
#'
#' Both \code{blrt()} and \code{calc_blrt()} fit the smaller- and larger-class
#' models on the observed data, compute the observed likelihood-ratio
#' statistic, then generate \code{n_reps} synthetic datasets under the smaller
#' model to build the reference distribution. \code{blrt()} is the preferred
#' name; \code{calc_blrt()} is retained for backward compatibility.
#'
#' A growth model is specified by a design matrix in time and a covariance
#' structure rather than by a measurement string, which is more than a
#' \code{measurement =} argument can carry. Pass the fitted model itself with
#' \code{from_fit =} instead: the data, the time design, the random effects and
#' the covariance constraints are all read off it, so the null and alternative
#' models differ from the fit in the number of classes and in nothing else.
#' That is the condition the test requires: likelihood-ratio tests "compare
#' models that differ only in the number of classes ... but are not appropriate
#' for comparing models that allow for different types of between-class
#' differences" (Ram & Grimm, 2009, p. 571). Passing the fit guarantees it by
#' construction.
#'
#' @param indicators Matrix or data frame of measurement items. (\code{X} is
#'   accepted as a deprecated alias.) Not needed when \code{from_fit} is given.
#' @param from_fit A model fitted by \code{\link{fit_gmm}} or
#'   \code{\link{fit_lcga}}, whose data and specification are used for both
#'   models and every replicate. \code{k_small} and \code{k_large} still say
#'   which class counts to compare; everything else comes from the fit.
#' @param k_small Number of classes in the smaller (null) model.
#' @param k_large Number of classes in the larger (alternative) model. Must be
#'   strictly greater than \code{k_small}.
#' @param measurement Measurement specification, as in \code{\link{fit_mixture}}
#'   (a single type string or a named list for mixed-type indicators). Required,
#'   except when \code{from_fit} is supplied, which reads the specification off
#'   the fitted model.
#' @param n_reps Number of bootstrap replications. Default \code{100},
#'   following Dziak et al. (2014) and the general advice in Davison and
#'   Hinkley (1997, p. 143) that the number of replicates be at least 99. It is
#'   a floor rather than a target: the attainable p-values are
#'   \eqn{1/(B+1), 2/(B+1), \ldots}, so a decision that turns on the third
#'   decimal needs \code{n_reps = 999}, which recovers about 0.95 of the power
#'   of the full test where 99 draws recover about 0.83 (and only about 0.60 at
#'   \eqn{\alpha = .01}). See \code{vignette("estimation")}.
#' @param n_init_base Random restarts when fitting the observed-data models.
#'   Default \code{20}, as elsewhere in the package. Not used when \code{fits}
#'   is given.
#' @param fits Optional: the observed-data fits as \code{list(small, large)},
#'   models with \code{k_small} and \code{k_large} classes already fitted to
#'   these data with the specification the bootstrap uses (the one
#'   \code{from_fit}, or \code{measurement} and \code{...}, give). They are
#'   used as they are instead of being refitted with \code{n_init_base}
#'   restarts. Besides saving those two searches, this keeps the observed
#'   statistic at the maxima you have already found: a refit with fewer
#'   restarts than the original search can stop the larger model at a poorer
#'   local maximum and understate the statistic. With \code{fits} and a growth
#'   model, \code{from_fit} defaults to \code{fits[[1]]}.
#' @param n_init_boot Random restarts for the alternative model on each
#'   bootstrap replicate (the null model's replicate fit is seeded from the
#'   observed-data null fit's own parameters and runs no random restarts at
#'   all -- the replicate was generated from that null, so its own parameters
#'   are already the best available start; see
#'   \code{vignette("estimation")}). \code{blrt()} gives the alternative
#'   \code{2 * n_init_boot} restarts, spending on it what the null no longer
#'   needs. Default \code{10} (so \code{20} restarts per replicate on the
#'   alternative). This is a compute compromise rather than a recommended
#'   value: this is where the cost of the test lives. Dziak et al. (2014) used
#'   50 and note that too few restarts under the alternative can make the
#'   likelihood ratio come out negative. \code{blrt()} counts the draws more
#'   than 0.01 below zero (a smaller shortfall is two fits stopping a hair
#'   short of one shared maximum) and warns when there are any; if it does,
#'   raise this to \code{50}.
#' @param n_cores Positive integer. Number of processes to spread the bootstrap
#'   replicates over. Default \code{1} (sequential). This is the most expensive
#'   operation in the package -- at the defaults it is over two thousand model
#'   fits -- and the replicates are independent, so the wait falls roughly in
#'   proportion to the cores given.
#'
#'   Each replicate draws from its own seed, fixed before any fitting begins, so
#'   the null distribution and the p-value are the same whatever \code{n_cores}
#'   is set to. Progress messages are printed only when \code{n_cores = 1},
#'   since a worker cannot report into this session.
#'
#'   \code{options(mixtureEM.n_cores = )} sets the default for a whole
#'   session; an argument given here overrides it.
#' @param verbose Logical; print progress while bootstrapping. Default
#'   \code{TRUE}.
#' @param ... Additional arguments passed to the fitting engine. For
#'   continuous items these include `variances_equal` (default `TRUE`, as in
#'   [fit_mixture()], or the value the `fits` were estimated with) and
#'   `residual_covariances` / `covariances_equal`, and `factors` /
#'   `intercepts_equal` / `factor_variances_equal` / `loadings_equal` for a
#'   factor mixture, which
#'   [fit_mixture()] documents. With `fits` from a factor mixture the
#'   replicates are fitted as that factor mixture.
#' @param X Deprecated alias for \code{indicators}.
#' @param k With a comparison from [`compare_mixtures()`] or
#'   [`compare_longitudinal()`] as the first argument: the larger K of each
#'   pair to test (`k = 3:4` tests 2 vs 3 and 3 vs 4). `NULL`, the default,
#'   tests every pair.
#' @section A finished class-enumeration sweep:
#' `blrt(x)` with a comparison from [`compare_mixtures()`] or
#' [`compare_longitudinal()`] as `x` returns the same comparison with its
#' `BLRT_p` column filled, exactly as the sweep's `blrt = TRUE` would have:
#' each pair is bootstrapped on the sweep's own fits (never refitted), row K
#' holds K - 1 against K, and the pair ending at K is drawn from seed
#' `random_state + K` (`random_state`, default `1`, passed in `...`). `k`
#' restricts it to some pairs; rows outside `k` keep what they had, so the
#' column can be filled a few pairs at a time. The usual `n_reps`,
#' `n_init_boot`, `n_cores` and `verbose` apply.
#'
#' @return An object of class \code{blrt_test}: a list with \code{p_value},
#'   \code{obs_diff} (the observed \eqn{2\,\Delta\ell} statistic),
#'   \code{null_dist} (the bootstrap null distribution), \code{n_negative} (how
#'   many draws produced a statistic more than 0.01 below zero), the
#'   compared class counts, \code{scaled} (whether the draws were rescaled for a survey design) and
#'   \code{scaling_factor} (the design effect used, \code{NA} when not).
#'   It has \code{print} and \code{plot} methods.
#'
#' @section Sampling weights and survey designs:
#' With sampling weights, \code{strata} or \code{cluster} passed through
#' \code{...}, the observed statistic is a pseudo-likelihood ratio, which the
#' design inflates relative to a simple random sample of the same size. The
#' bootstrap replicates are still drawn and fitted as simple random samples
#' (resampling the design itself is not available), and each replicate
#' statistic is multiplied by the null model's generalized design effect
#' \eqn{c_0 = \mathrm{tr}(A^{-1}B)/p}, the scaling factor of Satorra and
#' Bentler (1988) and Asparouhov (2005) computed from the \code{k_small} fit's
#' information matrix \eqn{A} and its design-based score covariance \eqn{B}.
#' \code{null_dist} is returned on that rescaled scale.
#'
#' The null model's factor is used rather than the alternative's, or the
#' two-model difference factor that \code{\link{lr_test}} uses, because the
#' replicates are generated from the null and, when the null is true, the
#' alternative's extra class is noise that makes its factor unstable. In a
#' simulation of a two-class model under informative weights, with and without
#' clustering, the rescaled null came within about 10\% of the true null
#' distribution of the weighted statistic at its 95th percentile, where the
#' unscaled one was about 35\% short; the corrected test is therefore still
#' slightly liberal. Frequency weights (\code{weight_type = "frequency"}) are
#' not rescaled. A model for which the design effect cannot be computed (a
#' structural model with no unconstrained packing, among others) is refused.
#'
#' @examples
#' \dontrun{
#' set.seed(1)
#' X <- matrix(rbinom(500, 1, 0.5), nrow = 100)
#' res <- blrt(X, k_small = 2, k_large = 3, measurement = "binary", n_reps = 50)
#' res                 # clean printed summary
#' plot(res)           # null distribution with the observed statistic marked
#' res$p_value
#' }
#'
#' @references
#' Asparouhov, T. (2005). Sampling weights in latent variable modeling.
#' \emph{Structural Equation Modeling}, \emph{12}(3), 411-434.
#' \doi{10.1207/s15328007sem1203_4}
#'
#' Davison, A. C., & Hinkley, D. V. (1997). \emph{Bootstrap Methods and Their
#' Application} (ch. 4). Cambridge University Press.
#'
#' Dziak, J. J., Lanza, S. T., & Tan, X. (2014). Effect size, statistical power
#' and sample size requirements for the bootstrap likelihood ratio test in
#' latent class analysis. \emph{Structural Equation Modeling}, \emph{21}(4),
#' 534-552. \doi{10.1080/10705511.2014.919819}
#'
#' McLachlan, G. J. (1987). On bootstrapping the likelihood ratio test statistic
#' for the number of components in a normal mixture. \emph{Applied Statistics},
#' \emph{36}(3), 318-324. \doi{10.2307/2347790}
#'
#' Satorra, A., & Bentler, P. M. (1988). Scaling corrections for chi-square
#' statistics in covariance structure analysis. \emph{Proceedings of the
#' Business and Economic Statistics Section of the American Statistical
#' Association}, 308-313.
#'
#' Ram, N., & Grimm, K. J. (2009). Growth mixture modeling: A method for
#' identifying differences in longitudinal change among unobserved groups.
#' \emph{International Journal of Behavioral Development}, \emph{33}(6),
#' 565-576. \doi{10.1177/0165025409343765}
#'
#' Nylund, K. L., Asparouhov, T., & Muthen, B. O. (2007). Deciding on the number
#' of classes in latent class analysis and growth mixture modeling: A Monte
#' Carlo simulation study. \emph{Structural Equation Modeling}, \emph{14}(4),
#' 535-569. \doi{10.1080/10705510701575396}
#'
#' @export
blrt <- function(indicators, k_small, k_large, measurement,
                 n_reps = 100, n_init_base = 20, n_init_boot = 10,
                 n_cores = .default_n_cores(),
                 verbose = TRUE, ..., from_fit = NULL, X = NULL,
                 fits = NULL, k = NULL) {

  # A finished sweep: the BLRT column for its pairs, on its own fits.
  if (!missing(indicators) && inherits(indicators, "mixture_comparison"))
    return(.blrt_comparison(indicators, k = k, n_reps = n_reps,
                            n_init_boot = n_init_boot, n_cores = n_cores,
                            verbose = verbose, ...))

  if (!is.null(fits)) {
    fits <- .blrt_check_fits(fits, k_small, k_large)
    .warn_duplicate_test(fits[[1L]], fits[[2L]])
    if (is.null(from_fit) && inherits(fits[[1L]], c("gmm", "lcga")))
      from_fit <- fits[[1L]]
  }

  # A constraint table names its classes, and nothing says which of them keep
  # their constraints in the model with a class fewer (R/constraints.R).
  if (!is.null(list(...)$constraints) ||
      any(vapply(c(fits, list(from_fit)), function(f)
        is.list(f) && !is.null(f$mm$constraints), logical(1))))
    stop("blrt() cannot bootstrap a model with a constraint table: there is ",
         "no rule for which classes keep the constraints with one class ",
         "fewer. Compare constrained models by BIC, or by lr_test() for ",
         "nested constraint tables at the same number of classes.",
         call. = FALSE)

  supplied            <- !missing(indicators)
  measurement_missing <- missing(measurement)
  if (!is.null(X) && !supplied) {
    indicators <- X
    supplied   <- TRUE
  }

  if (k_small >= k_large)
    stop(sprintf(
      "k_large (%d) must be strictly greater than k_small (%d) for the BLRT.",
      k_large, k_small), call. = FALSE)

  # A growth model's specification arrives as an object rather than a string.
  # The engine arguments are prepended to `...` rather than appended so that
  # anything the caller passes explicitly still wins.
  extra <- list(...)
  if (!is.null(from_fit)) {
    spec        <- .blrt_growth_spec(from_fit)
    if (!supplied) indicators <- spec$indicators
    measurement <- spec$measurement
    extra       <- utils::modifyList(spec$args, extra)
  }

  # `from_fit` reads the descriptor off the fitted object above, so the argument
  # is only required on the path that has nothing else to read it from.
  if (measurement_missing && is.null(from_fit)) .require_measurement(indicators)

  # Resolve single-type or mixed-type measurement once, so the observed fits and
  # every bootstrap replicate share the same indicators and descriptor.
  mm          <- .normalize_measurement(measurement, indicators)
  Xd          <- mm$indicators
  measurement <- mm$descriptor
  # The replicates are fitted over the observed data's response space, so a
  # draw that misses an item's top category still has it.
  extra       <- c(.categorical_engine_args(mm, extra), extra)
  # The class variances of continuous items are held equal or not as the
  # fits in hand were, and otherwise by fit_mixture()'s default (equal).
  # Left unset, the engine's own default (class-varying) applied, so the
  # replicates were fitted under a different model from the observed fits
  # and from the sweep's.
  if (is.null(extra$variances_equal) && is.null(from_fit))
    extra$variances_equal <- if (!is.null(fits))
      isTRUE(fits[[2L]]$mm$variances_equal) else
      is.character(measurement) && length(measurement) == 1L &&
        measurement %in% c("continuous", "continuous_nan",
                           "gaussian_diag", "gaussian_diag_nan")
  # Residual covariances, named in `...` or carried by fits already in hand,
  # reach the engine in the form fit_mixture() gives them (R/lpa_covariances.R);
  # otherwise the replicates would be fitted without them.
  # A factor mixture the same way (R/factor_mixture.R).
  if (any(!vapply(extra[.fmm_arg_names], is.null, NA))) {
    fm          <- .fmm_dots(extra, measurement, Xd)
    extra       <- fm$dots
    measurement <- fm$measurement
  } else if (!is.null(fits) && .is_fmm(fits[[2L]]$mm)) {
    extra <- utils::modifyList(extra, .fmm_refit_args(fits[[2L]]$mm))
    extra$variances_equal <- FALSE
    measurement <- "structured_normal"
  } else if (!is.null(extra$residual_covariances) ||
             !is.null(extra$covariances_equal)) {
    rc          <- .lpa_cov_dots(extra, measurement, Xd)
    extra       <- rc$dots
    measurement <- rc$measurement
  } else if (!is.null(fits) && .is_lpa_cov(fits[[2L]]$mm)) {
    extra <- utils::modifyList(extra, .lpa_cov_refit_args(fits[[2L]]$mm))
    extra$variances_equal <- FALSE
    measurement <- "structured_normal"
  }

  # One place that calls the engine, so the observed fits and the replicates
  # cannot drift apart in what they were given.
  fit_engine <- function(data, k, ..., args = extra)
    do.call(fit_mixture_internal,
            c(list(X = data, n_components = k, measurement = measurement),
              list(...), args))

  if (verbose)
    message(sprintf("BLRT: comparing %d vs %d classes with %d bootstrap draws...",
                    k_small, k_large, n_reps))

  # The two observed fits run before the replicate loop and are the only fits
  # here with a restart budget worth spreading, so they get the caller's cores.
  null_model <- fits[[1L]] %||%
    fit_engine(Xd, k_small, n_init = n_init_base, n_cores = n_cores)
  alt_model  <- fits[[2L]] %||%
    fit_engine(Xd, k_large, n_init = n_init_base, n_cores = n_cores)
  if (!is.null(fits) && any(vapply(fits, function(f)
    !is.null(f$data) && NROW(f$data) != NROW(Xd), logical(1))))
    stop("`fits` must be fitted to the data the bootstrap is drawn for: ",
         "their number of cases differs from it.", call. = FALSE)

  # The bootstrap null below is drawn i.i.d. -- no weights, no clustering --
  # while a weighted or design-based observed fit's statistic is a
  # pseudo-likelihood ratio that the design inflates. The replicates are
  # therefore fitted as the simple random samples they are, and each
  # replicate statistic is multiplied by the null model's generalized design
  # effect c0 = tr(A^-1 B) / p (Satorra & Bentler, 1988; Asparouhov, 2005),
  # which puts the reference distribution on the observed statistic's scale.
  # c0 rather than the alternative's c1 or the difference factor `lr_test()`
  # uses: the replicates are drawn from the null, and under the null the
  # alternative's extra class is noise, so c1 and the difference factor
  # inherit its instability. Where c0 cannot be computed the test is refused,
  # since a bootstrap p-value from the wrong null is not a weaker answer, it
  # is a different question.
  scaling_factor <- NA_real_
  rep_extra      <- extra
  if (.needs_scaling_correction(.nested_fit_info(null_model)) ||
      .needs_scaling_correction(.nested_fit_info(alt_model))) {
    pieces <- .scaling_pieces(.nested_fit_info(null_model))
    if (is.null(pieces) || !is.finite(pieces$c) || pieces$c <= 0)
      stop(paste(
        "blrt() was fit under sampling weights or a complex survey design, so",
        "the observed statistic is a pseudo-likelihood-ratio and the i.i.d.",
        "bootstrap null has to be rescaled by the null model's design effect.",
        "That design effect cannot be computed for this model (a",
        "constrained group structure, or a family with no unconstrained",
        "packing) -- refit without",
        "`weights`/`strata`/`cluster`, or treat this as a diagnostic rather",
        "than a calibrated test."), call. = FALSE)
    scaling_factor <- pieces$c
    rep_extra[c("weights", "weight_type", "strata", "cluster")] <- NULL
  }

  obs_diff  <- 2 * (alt_model$metrics$ll - null_model$metrics$ll)
  N         <- nrow(Xd)
  # A frequency-weighted row stands for that many cases, so the null sample
  # has sum(weights) of them, and a synthetic row is one case: the weights
  # describe the observed rows and do not travel to the replicate fits.
  if (identical(extra$weight_type, "frequency") && !is.null(extra$weights)) {
    N <- as.integer(round(sum(extra$weights)))
    rep_extra[c("weights", "weight_type")] <- NULL
  }

  # One seed per replicate, all drawn here before any fitting starts.
  #
  # A replicate is now a self-contained function of its seed: the seed fixes the
  # class draw, the synthetic data built from it, and the starting values of the
  # two fits. That is what makes the null distribution independent of `n_cores`,
  # so a p-value obtained on eight cores is the p-value obtained on one.
  #
  # It also means the draws no longer share one running stream, in which each
  # replicate depended on how many random numbers the previous replicate's fits
  # happened to consume. The null distribution from a given seed therefore
  # differs from the one this function produced before; it is the same estimator
  # with a different set of draws, and the difference is Monte Carlo error.
  seeds <- sample.int(.Machine$integer.max, n_reps)

  one_rep <- function(i) {
    set.seed(seeds[i])
    classes <- sample(seq_len(k_small), size = N, replace = TRUE,
                      prob = null_model$weights)
    X_gen   <- generate_synthetic_data(null_model$mm, classes, N)

    # refine = FALSE: replicates only need the likelihood ratio, not polished
    # estimates, which makes each draw far cheaper without affecting the p-value.
    # `n_cores = 1L` is not the caller's value and must not be: this body is
    # itself what the workers are running, so a fit that spread its restarts
    # again would nest one cluster inside another.
    #
    # The null replicate is seeded from the observed-data null fit's own
    # parameters and runs no random restarts at all -- the same `warm_start`
    # device `refine_from` uses (`.mixture_refine_warm_start()`). The replicate
    # was generated from that null, so a re-search of it can only find the
    # same basin. What that frees up goes to the alternative, which is the side
    # that can actually land in a wrong basin: it gets twice the restarts a
    # single currency (n_init_boot) used to spend on each side.
    m_null_gen <- fit_engine(X_gen, k_small, n_init = 0L, refine = FALSE,
                             n_cores = 1L,
                             warm_start = .mixture_refine_warm_start(null_model),
                             args = rep_extra)
    m_alt_gen  <- fit_engine(X_gen, k_large, n_init = 2L * n_init_boot,
                             refine = FALSE, n_cores = 1L, args = rep_extra)

    2 * (m_alt_gen$metrics$ll - m_null_gen$metrics$ll)
  }

  # Progress is reported only on the sequential path: a worker's messages do not
  # reach this session, and a count that stops at zero is worse than none.
  if (n_cores > 1L) {
    null_dist <- unlist(.par_lapply(seq_len(n_reps), one_rep, n_cores = n_cores))
  } else {
    null_dist <- numeric(n_reps)
    for (i in seq_len(n_reps)) {
      null_dist[i] <- one_rep(i)
      if (verbose && (i %% max(1L, n_reps %/% 10L) == 0L))
        message(sprintf("  %d / %d draws complete", i, n_reps))
    }
  }
  # A negative draw is a search failure whatever the scale, so it is counted
  # before the design rescaling. A wrong basin costs units of LR; a draw a few
  # thousandths below zero is the two replicate fits stopping a hair short of
  # one shared maximum (unpolished, or a prior that pulls the larger model's
  # likelihood just under the nested one's), which no extra start repairs.
  n_negative <- sum(null_dist < -.blrt_negative_tol)
  if (is.finite(scaling_factor)) null_dist <- null_dist * scaling_factor
  p_val <- (sum(null_dist >= obs_diff) + 1) / (n_reps + 1)

  .blrt_check_granularity(p_val, n_reps)
  .blrt_check_negative(n_negative, n_reps, k_small, k_large)

  result <- list(
    p_value    = p_val,
    obs_diff   = obs_diff,
    null_dist  = null_dist,
    k_small    = k_small,
    k_large    = k_large,
    n_reps     = n_reps,
    n_negative = n_negative,
    ll_small   = null_model$metrics$ll,
    ll_large   = alt_model$metrics$ll,
    scaled         = is.finite(scaling_factor),
    scaling_factor = scaling_factor
  )
  class(result) <- c("blrt_test", "list")
  result
}

# `fits` as blrt() takes it: two fitted models, with k_small and k_large
# classes, in that order.
.blrt_check_fits <- function(fits, k_small, k_large) {
  ok <- is.list(fits) && !is.data.frame(fits) && length(fits) == 2L &&
    all(vapply(fits, function(f) is.list(f) && !is.null(f$n_components),
               logical(1)))
  if (!ok)
    stop("`fits` takes a list of two fitted models: the k_small-class fit, ",
         "then the k_large-class fit.", call. = FALSE)
  k <- vapply(fits, function(f) as.integer(f$n_components), integer(1))
  if (!identical(k, as.integer(c(k_small, k_large))))
    stop(sprintf(paste0("`fits` has %d and %d classes, but k_small and ",
                        "k_large are %d and %d."), k[1L], k[2L], k_small,
                 k_large), call. = FALSE)
  fits
}

# A Monte Carlo p-value can only take the values 1/(B+1), 2/(B+1), ..., 1, so at
# 100 draws it moves in steps of about 0.01 and cannot separate .04 from .06.
# The granularity only matters where the decision turns on it, which is within
# one step of the conventional level.
#
# Silent from 999 draws upward, where the remedy would be the number already in
# use: a warning whose advice is "do what you did" is noise.
.blrt_check_granularity <- function(p_val, n_reps) {
  if (n_reps >= 999L) return(invisible(NULL))
  if (abs(p_val - 0.05) > 1 / (n_reps + 1)) return(invisible(NULL))
  warning(sprintf(paste0(
    "The bootstrap p-value (%.4f) is within one Monte Carlo step of .05, and ",
    "with %d draws the attainable p-values are 1/%d, 2/%d, ... - the test ",
    "cannot tell .04 from .06 here. Refit with `n_reps = 999`, which recovers ",
    "about 0.95 of the power of the full test where 99 draws recover about ",
    "0.83."),
    p_val, n_reps, n_reps + 1L, n_reps + 1L), call. = FALSE)
  invisible(NULL)
}

# A replicate whose k-class fit lands below the (k-1)-class model nested inside
# it is not a feature of the null distribution; it is a search that stopped
# short on the larger model. The statistic is biased downward on that draw, and
# the p-value with it.
.blrt_negative_tol <- 0.01

.blrt_check_negative <- function(n_negative, n_reps, k_small, k_large) {
  if (n_negative <= 0L) return(invisible(NULL))
  warning(sprintf(paste0(
    "%d of %d bootstrap draws produced a negative likelihood-ratio statistic, ",
    "which means the %d-class replicate fitted worse than the %d-class model ",
    "nested inside it. That is a local maximum in the replicate search rather ",
    "than a null distribution: refit with `n_init_boot = 50`. Until then the ",
    "p-value is biased and should not be reported."),
    n_negative, n_reps, k_large, k_small), call. = FALSE)
  invisible(NULL)
}

#' @rdname blrt
#' @export
calc_blrt <- function(X, k_small, k_large, measurement = "binary",
                      n_reps = 100, n_init_base = 20, n_init_boot = 10,
                      verbose = TRUE, ...) {
  blrt(indicators = X, k_small = k_small, k_large = k_large,
       measurement = measurement, n_reps = n_reps,
       n_init_base = n_init_base, n_init_boot = n_init_boot,
       verbose = verbose, ...)
}

#' @export
print.blrt_test <- function(x, ...) {
  decision <- if (x$p_value < 0.05)
    sprintf("the %d-class model fits significantly better", x$k_large)
  else
    sprintf("no significant improvement over the %d-class model", x$k_small)

  p_fmt <- if (x$p_value < 0.001) "< .001" else sprintf("= %.3f", x$p_value)

  cat("=========================================================\n")
  cat("       BOOTSTRAP LIKELIHOOD RATIO TEST (BLRT)            \n")
  cat("=========================================================\n")
  cat(sprintf("  Comparison       : %d vs %d classes\n", x$k_small, x$k_large))
  cat(sprintf("  Log-Likelihoods  : %.2f (%d-class) -> %.2f (%d-class)\n",
              x$ll_small, x$k_small, x$ll_large, x$k_large))
  cat(sprintf("  LR statistic     : %.2f\n", x$obs_diff))
  cat(sprintf("  Bootstrap draws  : %d\n", x$n_reps))
  if (isTRUE(x$scaled))
    cat(sprintf("  Design effect    : %.3f (draws rescaled by it)\n",
                x$scaling_factor))
  # Only when there are any: on a clean run this line would be a zero the reader
  # has to interpret.
  if (isTRUE(x$n_negative > 0L))
    cat(sprintf("  Negative draws   : %d (replicate search too shallow)\n",
                x$n_negative))
  cat("---------------------------------------------------------\n")
  cat(sprintf("  Bootstrap p      : p %s\n", p_fmt))
  cat(sprintf("  Conclusion       : %s.\n", decision))
  cat("=========================================================\n")
  invisible(x)
}

#' @importFrom graphics hist abline legend
#' @export
plot.blrt_test <- function(x, ...) {
  hist(x$null_dist,
       breaks = "FD",
       main   = sprintf("BLRT null distribution (%d vs %d classes)",
                        x$k_small, x$k_large),
       xlab   = "2 * (LL_large - LL_small) under the null",
       col    = "grey85", border = "white",
       xlim   = range(c(x$null_dist, x$obs_diff)))
  abline(v = x$obs_diff, col = "red", lwd = 2)
  legend("topright",
         legend = c(sprintf("Observed = %.2f", x$obs_diff),
                    sprintf("p %s", if (x$p_value < 0.001) "< .001"
                            else sprintf("= %.3f", x$p_value))),
         bty = "n")
  invisible(x)
}
