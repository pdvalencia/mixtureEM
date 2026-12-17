# ==============================================================================
# Bootstrap Likelihood Ratio Test (BLRT) - DYNAMIC MEASUREMENT
# ==============================================================================

# ------------------------------------------------------------------------------
# HELPER: Dynamically generate synthetic data from a fitted measurement model
# (Uses "Duck Typing" to perfectly handle any S3 class name)
# ------------------------------------------------------------------------------
generate_synthetic_data <- function(mm, classes, N) {
  # Linked categorical items (R/categorical_associations.R): each component
  # drawn from its class's joint table.
  if (inherits(mm, "cat_assoc")) return(.ca_draw(mm, classes[seq_len(N)]))
  # Located classes (R/located.R).
  if (inherits(mm, "located")) return(.loc_draw(mm, classes[seq_len(N)]))
  # A mixture regression (R/mixture_regression.R): new outcome values on the
  # fitted rows, carried to the refits as the person index's `mr_spec`.
  if (inherits(mm, "mixreg")) return(.mr_draw(mm, classes[seq_len(N)]))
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
    # Growth covariates, as for the continuous model above: conditional on
    # the observed x, so one replicate case per original case.
    has_x <- !is.null(mm$xmat)
    if (has_x && N != nrow(mm$xmat))
      stop(sprintf(
        paste0("A growth mixture model with covariates on the growth factors ",
               "generates replicates conditional on the observed covariates, ",
               "so a replicate must have one case per original case (%d ",
               "requested, %d available)."), N, nrow(mm$xmat)), call. = FALSE)
    for (i in seq_len(N)) {
      k   <- classes[i]
      b   <- mm$parameters$chol[[k]] %*% stats::rnorm(length(mm$r_cols))
      a   <- mm$parameters$coefs[k, ]
      if (has_x) a <- a + as.vector(mm$parameters$gamma[[k]] %*% mm$xmat[i, ])
      eta <- as.vector(D %*% a + Lr %*% b)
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

# The same for a fit_mixture() or fit_rmlca() model: the descriptor it stored
# (`measurement_descriptor`, which the bootstrap standard errors refit from
# too) and the engine arguments its emission carries.
.blrt_mixture_spec <- function(fit) {
  if (is.null(fit$data) || is.null(fit$measurement_descriptor))
    stop("`from_fit` needs the fitted model's data and measurement ",
         "specification, which this object does not carry. Refit it with ",
         "the current version.", call. = FALSE)
  refuse <- function(what, how)
    stop(sprintf("blrt(from_fit = ) cannot rebuild %s; %s", what, how),
         call. = FALSE)
  if (!is.null(fit$group_info))
    refuse("a multiple-group model", paste0(
      "the bootstrap draws one sample, not one per group. Compare the ",
      "numbers of classes by BIC or vlmr_test()."))
  if (!is.null(fit$sm) && inherits(fit$sm, "covariate") &&
      identical(as.integer(fit$n_steps %||% 1L), 1L))
    refuse("a model with class predictors fitted in one step", paste0(
      "the number of classes is chosen on the measurement model alone. Fit ",
      "it without predictors (or with n_steps = 3) and bootstrap that."))
  if (!is.null(fit$dif) || !is.null(fit$predictors_items))
    refuse("a model with direct effects on the items", paste0(
      "choose the number of classes without them, then add them."))
  if (.is_lpa_cov(fit$mm) || .is_fmm(fit$mm))
    refuse("a model with residual covariances or factors", paste0(
      "give the specification instead: blrt(indicators, k_small, k_large, ",
      "measurement = \"continuous\", residual_covariances = ...)."))
  # Residual associations: the replicates and the two observed fits carry
  # the fit's pairs (.ca_refit_args(), through .refit_cat_args() below).
  .blrt_ca_check(fit$mm, refuse)
  mm   <- fit$mm
  args <- c(.refit_cat_args(mm),
            list(variances_equal = .mm_variances_equal(mm),
                 bayes_constants = fit$bayes_constants))
  # A repeated-measures model is fitted through the occasion layout, whose
  # shape is on its emission (R/rmlca.R).
  if (identical(fit$measurement_descriptor, "time_blocks"))
    args <- c(args, list(n_items = mm$n_items, n_times = mm$n_times,
                         sub_model = mm$sub_model,
                         invariant_items = mm$invariant_items,
                         status_groups = mm$status_groups,
                         # The block holds none of these; its occasions'
                         # sub-models do (R/time_blocks.R), and without them
                         # a draw that misses a category refits a smaller
                         # response space.
                         max_val = mm$max_val %||% mm$models[[1L]]$max_val,
                         cats = mm$cats %||% mm$models[[1L]]$cats))
  # A mixed fit stores its descriptor resolved, one block per type as
  # `list(model, n_columns)` over the regrouped `fit$data`; blrt() normalises
  # the user's form, a type per block naming its columns.
  meas <- fit$measurement_descriptor
  if (is.list(meas) && all(vapply(meas, function(b)
    is.list(b) && !is.null(b$model) && !is.null(b$n_columns), logical(1)))) {
    n   <- vapply(meas, function(b) as.integer(b$n_columns), integer(1))
    end <- cumsum(n)
    meas <- stats::setNames(lapply(seq_along(meas), function(i)
      (end[i] - n[i] + 1L):end[i]),
      vapply(meas, function(b) b$model, character(1)))
  }
  list(indicators = fit$data, measurement = meas,
       args = Filter(Negate(is.null), args))
}

# The same for a fit_mixture_regression() model: its person index and the
# long rows its emission carries. Class predictors are part of a mixture
# regression's model, so a fit with them is refused as any one-step class
# regression is; add them after choosing the number of classes.
.blrt_mixreg_spec <- function(fit) {
  if (inherits(fit$sm, "covariate") && identical(as.integer(fit$n_steps %||% 1L), 1L))
    stop(paste0("blrt(from_fit = ) cannot rebuild a mixture regression with class ",
                "predictors: the number of classes is chosen without them. Fit it ",
                "without `predictors`, bootstrap that, then add them with ",
                "add_covariates()."), call. = FALSE)
  if (is.null(fit$data) || is.null(fit$mm$spec))
    stop("`from_fit` needs the fitted model's data; refit it with the current version.",
         call. = FALSE)
  # The spec as fit_mixture_regression() built it: what mixreg_model() adds
  # (moments, plans, category layout) is rebuilt from it on every fit.
  args <- list(mr_spec = fit$mm$spec, n_steps = 1L,
               bayes_constants = fit$bayes_constants,
               weights = fit$sample_weights, weight_type = fit$weight_type)
  list(indicators = fit$data, measurement = "mixreg",
       args = Filter(Negate(is.null), args))
}

# What a residual-association model must not carry to be bootstrapped at
# another number of classes: groups (the bootstrap draws one sample) and a
# mixed measurement (the specification form refuses it too); a constraint
# table is refused for every family at the top of blrt(). `refuse(what, how)`
# raises the error.
.blrt_ca_check <- function(mm, refuse) {
  nested_ca <- inherits(mm, "nested") &&
    any(vapply(mm$models, .is_cat_assoc, logical(1)))
  if (nested_ca)
    refuse("a mixed model with residual associations", paste0(
      "choose the number of classes on the categorical block alone, or by ",
      "BIC and vlmr_test()."))
  if (!.is_cat_assoc(mm)) return(invisible())
  if (!is.null(mm$ca_group))
    refuse("a multiple-group model", paste0(
      "the bootstrap draws one sample, not one per group. Compare the ",
      "numbers of classes by BIC or vlmr_test()."))
  invisible()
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
      paste0("`from_fit` takes a model fitted by fit_mixture(), ",
             "fit_rmlca(), fit_gmm() or fit_lcga(); this is a %s."),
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
         psi = g$psi_type, n_quadrature = fit$mm$n_quadrature,
         adaptive = isTRUE(fit$mm$adaptive),
         growth_covariates = fit$mm$xmat,
         growth_covariates_equal = isTRUE(g$covariate_equal))
  else
    list(design                  = g$design,
         random_effects          = g$random_effects,
         psi                     = g$psi_type %||%
                                   (if (isTRUE(g$psi_equal)) "equal" else "free"),
         residual                = if (isTRUE(g$residual_constant)) "constant"
                                   else "occasion",
         residual_equal          = isTRUE(g$residual_equal),
         theta_pairs             = g$residual_pairs,
         theta_cov_equal         = if (!is.null(g$residual_pairs))
                                     .sn_cov_equal(fit$mm),
         theta_prior             = isTRUE(fit$mm$theta_prior),
         theta_prior_resid       = isTRUE(fit$mm$theta_prior_resid),
         prior_scale             = fit$mm$theta_prior_scale %||% 1,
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
#' Does a model with one more class fit better than chance alone would
#' explain? `blrt()` compares a model with `k_small` classes against one with
#' `k_large` classes and returns a p-value. A small p-value says the larger
#' model's gain in fit is more than the smaller model would produce by
#' chance, which is evidence for the extra class.
#'
#' An ordinary chi-squared test cannot give that p-value, because the smaller
#' model sits on the edge of the larger one (a class of size zero) and the
#' usual theory does not hold there. The bootstrap gets round this by
#' simulating many data sets from the smaller model, fitting both models to
#' each, and checking how often chance alone produces a gain as large as the
#' one observed (McLachlan, 1987; Nylund et al., 2007).
#'
#' @details
#' There are three ways to call it.
#'
#' * **On a finished class sweep**: `blrt(cmp)` with `cmp` from
#'   [compare_mixtures()] or [compare_longitudinal()] tests each pair of
#'   neighbouring rows on the sweep's own fits; `k` picks the pairs.
#'   `compare_mixtures(..., blrt = TRUE)` does the same during the sweep.
#' * **On the data**: `blrt(X, k_small = 2, k_large = 3, measurement = )` fits
#'   both models and then bootstraps.
#' * **On a fitted model**: `blrt(from_fit = fit, k_small = , k_large = )`
#'   reads the data and the whole specification off the fit. This is the way
#'   to test a growth model, and it is the safest way for any other: see
#'   "Testing a fitted model".
#'
#' The test is the slowest thing the package does: at the defaults it is over
#' two thousand model fits. `n_cores` spreads the draws over processes, and
#' the sequential stopping rule ("How many draws are run") skips most of the
#' work on pairs that are clearly not significant.
#'
#' `calc_blrt()` is an older name for `blrt()`, kept so that existing code
#' still runs.
#'
#' @section Testing a fitted model:
#' A growth model is specified by a design matrix in time and a covariance
#' structure rather than by a measurement string, which is more than a
#' `measurement =` argument can carry. Pass the fitted model itself with
#' `from_fit =` instead: the data, the time design, the random effects and the
#' covariance constraints are all read off it, so the null and alternative
#' models differ from the fit in the number of classes and in nothing else.
#' That is the condition the test requires: likelihood-ratio tests "compare
#' models that differ only in the number of classes ... but are not
#' appropriate for comparing models that allow for different types of
#' between-class differences" (Ram & Grimm, 2009, p. 571). Passing the fit
#' guarantees it by construction.
#'
#' `from_fit` takes a model from [fit_mixture()], [fit_rmlca()], [fit_gmm()],
#' [fit_lcga()] or [fit_mixture_regression()]. Its item types, equal or
#' class-specific variances, prior strengths and `residual_associations` are
#' used for both models and for every replicate. It is not available for a
#' multiple-group fit, one with class predictors fitted in one step or direct
#' effects on the items, one with a constraint table, a mixed measurement with
#' residual associations, or one with residual covariances or factors (give
#' their specification through `measurement` and `...` instead).
#'
#' For a mixture regression each replicate keeps every person's rows and
#' predictors and draws new outcome values in the cells the fit observed, so
#' the missing values and, for person-period data, each person's rows at risk
#' are those of the data. A fit with class `predictors` is refused: choose the
#' number of classes without them.
#'
#' @section Reusing fits you already have:
#' `fits = list(small, large)` hands over models with `k_small` and `k_large`
#' classes already fitted to these data with the specification the bootstrap
#' uses (the one `from_fit`, or `measurement` and `...`, give). They are used
#' as they are instead of being refitted with `n_init_base` starts. Besides
#' saving those two searches, this keeps the observed statistic at the maxima
#' you have already found: a refit with fewer starts than the original search
#' can stop the larger model at a poorer local maximum and understate the
#' statistic. With `fits` and a growth model, `from_fit` defaults to
#' `fits[[1]]`; so it does for any other model when neither `indicators` nor
#' `measurement` is given.
#'
#' @section How many draws and starts to use:
#' `n_reps = 100` follows Dziak et al. (2014) and the general advice in
#' Davison and Hinkley (1997, p. 143) that the number of replicates be at
#' least 99. It is a floor rather than a target: the attainable p-values are
#' \eqn{1/(B+1), 2/(B+1), \ldots}{1/(B+1), 2/(B+1), ...}, so a decision that
#' turns on the third decimal needs `n_reps = 999`, which recovers about 0.95
#' of the power of the full test where 99 draws recover about 0.83 (and only
#' about 0.60 at \eqn{\alpha = .01}{alpha = .01}). See
#' `vignette("estimation")`.
#'
#' On each replicate the null model is started from the observed null fit's
#' own parameters and runs no random starts at all: the replicate was
#' generated from that null, so its parameters are already the best available
#' start. The alternative model gets `2 * n_init_boot` random starts,
#' spending on it what the null no longer needs, plus one start from the
#' observed alternative fit's own parameters; both replicate fits are taken
#' to the maximum, as the observed fits are. The default `n_init_boot = 10`
#' (20 starts per replicate) is a compute compromise rather than a
#' recommended value: this is where the cost of the test lives. Dziak et al.
#' (2014) used 50 and note that too few starts under the alternative can make
#' the likelihood ratio come out negative. `blrt()` counts the draws more than
#' 0.01 below zero (a smaller shortfall is two fits stopping a hair short of
#' one shared maximum) and warns when there are any; if it does, raise
#' `n_init_boot` to `50`.
#'
#' Each replicate draws from its own seed, fixed before any fitting begins,
#' so the null distribution and the p-value are the same whatever `n_cores`
#' is set to. Progress messages are printed only when `n_cores = 1`, since a
#' worker cannot report into this session.
#'
#' @section How many draws are run:
#' `n_reps` is the most the test draws. The draws are taken in order and stop
#' as soon as \eqn{h = \lceil .05 \times}{h = ceiling(.05 x} `n_reps`\eqn{\rceil}{)}
#' of them (5 of 100) reach the observed statistic: from there no remaining
#' draw could bring the p-value below .05. The p-value is then \eqn{h/L}{h/L}
#' for the \eqn{L}{L} draws run, the sequential Monte Carlo p-value of Besag
#' and Clifford (1991), which is exact. The conclusion is always the one all
#' `n_reps` draws would give, and a significant result always uses all of
#' them, so its p-value is the fixed-count one too. What is saved is the cost
#' of the pairs that are clearly not significant, typically the comparisons
#' past the number of classes the data support; a stopped pair's p-value is
#' coarse (5 out of 12 draws prints as .417), which is all a non-significant
#' result needs. Set `sequential = FALSE` for the whole null distribution.
#'
#' A draw is a difference of two maxima, and a search can stop short of the
#' larger one, which makes the draw too small and the p-value with it. Before
#' a significant result is returned, the draws that would have to cross the
#' observed statistic to undo it (\eqn{c}{c} of them, the fewest that would
#' lift the p-value to .05) are searched again with four times the starts,
#' nearest the statistic first, since a search that fell short by a little is
#' the plausible failure. When one of them crosses, the next nearest are
#' searched too. The p-value counts every draw that crossed; a warning says
#' so, because it means the replicate search at this `n_init_boot` misses
#' maxima that decide the test. Re-searching costs at most \eqn{c}{c} extra
#' fits (5 at 100 draws) unless draws cross.
#'
#' @param indicators Matrix or data frame of measurement items, or a
#'   comparison from [compare_mixtures()] or [compare_longitudinal()] to test
#'   its pairs. Not needed when `from_fit` is given.
#' @param from_fit Optional fitted model whose data and specification are used
#'   for both models and every replicate; `k_small` and `k_large` still say
#'   which class counts to compare. See "Testing a fitted model".
#' @param k_small Number of classes in the smaller (null) model.
#' @param k_large Number of classes in the larger (alternative) model, more
#'   than `k_small`.
#' @param measurement Measurement model, as in [fit_mixture()]. Required
#'   unless `from_fit` or `fits` supplies it.
#' @param n_reps The most bootstrap draws to run. Default `100`; use `999`
#'   when the decision turns on the third decimal. See "How many draws and
#'   starts to use".
#' @param n_init_base Random starts for fitting the two models to the
#'   observed data. Default `20`, as in [fit_mixture()]. Not used when `fits`
#'   is given.
#' @param fits Optional `list(small, large)` of models already fitted to these
#'   data, used instead of refitting them. See "Reusing fits you already
#'   have".
#' @param n_init_boot Random starts for the larger model on each replicate,
#'   doubled internally. Default `10`; raise it to `50` if a warning reports
#'   negative draws. See "How many draws and starts to use".
#' @param n_cores Number of processes to spread the draws over. Default `1`,
#'   or `options(mixtureEM.n_cores = )` where set; an argument given here
#'   overrides it. The answer does not depend on it.
#' @param verbose Logical; print progress while bootstrapping. Default
#'   `TRUE`.
#' @param ... Further arguments for the fitting engine, which [fit_mixture()]
#'   documents. For continuous items these include `variances_equal`
#'   (default `TRUE`, or the value the `fits` were estimated with),
#'   `residual_covariances` / `covariances_equal`, and `factors` /
#'   `intercepts_equal` / `factor_variances_equal` / `loadings_equal` for a
#'   factor mixture. With `fits` from a factor mixture the replicates are
#'   fitted as that factor mixture.
#' @param X Older name for `indicators`.
#' @param k With a comparison as the first argument: the larger K of each
#'   pair to test (`k = 3:4` tests 2 vs 3 and 3 vs 4). `NULL`, the default,
#'   tests every pair.
#' @param sequential Logical; stop drawing once the test cannot reach
#'   \eqn{p < .05}{p < .05}. Default `TRUE`. See "How many draws are run".
#'
#' @return An object of class `blrt_test`: a list with `p_value`, `obs_diff`
#'   (the observed \eqn{2\,\Delta\ell}{2 * (LL_large - LL_small)} statistic),
#'   `null_dist` (the bootstrap null distribution), `n_negative` (how many
#'   draws produced a statistic more than 0.01 below zero), `n_researched` and
#'   `n_crossed` (how many draws were searched again before a significant
#'   result was returned, and how many of them reached the observed statistic
#'   only then), `n_reps` (the draws run), `n_reps_max` (the most that could
#'   have been), `stopped_early`, the compared class counts, `scaled` (whether
#'   the draws were rescaled for a survey design) and `scaling_factor` (the
#'   design effect used, `NA` when not). It has `print` and `plot` methods.
#'   Called on a comparison, it returns the comparison with a `BLRT_p` column
#'   added.
#'
#' @section Sampling weights and survey designs:
#' With sampling weights, `strata` or `cluster` passed through `...`, the
#' observed statistic is a pseudo-likelihood ratio, which the design inflates
#' relative to a simple random sample of the same size. The bootstrap
#' replicates are still drawn and fitted as simple random samples (resampling
#' the design itself is not available), and each replicate statistic is
#' multiplied by the null model's generalized design effect
#' \eqn{c_0 = \mathrm{tr}(A^{-1}B)/p}{c0 = tr(A^-1 B) / p}, the scaling factor
#' of Satorra and Bentler (1988) and Asparouhov (2005) computed from the
#' `k_small` fit's information matrix \eqn{A}{A} and its design-based score
#' covariance \eqn{B}{B}. `null_dist` is returned on that rescaled scale.
#'
#' The null model's factor is used rather than the alternative's, or the
#' two-model difference factor that [lr_test()] uses, because the replicates
#' are generated from the null and, when the null is true, the alternative's
#' extra class is noise that makes its factor unstable. In a simulation of a
#' two-class model under informative weights, with and without clustering,
#' the rescaled null came within about 10% of the true null distribution of
#' the weighted statistic at its 95th percentile, where the unscaled one was
#' about 35% short; the corrected test is therefore still slightly liberal.
#' Frequency weights (`weight_type = "frequency"`) are not rescaled. A model
#' for which the design effect cannot be computed (a multiple-group fit with
#' a constrained group structure, among others) is refused, with a message
#' that says so.
#'
#' @examples
#' \dontrun{
#' set.seed(1)
#' X <- matrix(rbinom(500, 1, 0.5), nrow = 100)
#'
#' # The usual route: sweep the number of classes, then test the pairs.
#' cmp <- compare_mixtures(X, k_range = 1:3, measurement = "binary")
#' cmp <- blrt(cmp)          # adds a BLRT_p column: 1 vs 2, then 2 vs 3
#' cmp
#'
#' # One pair on its own, reusing the sweep's fits, with the draws plotted.
#' res <- blrt(fits = list(cmp$models$K1, cmp$models$K2),
#'             k_small = 1, k_large = 2)
#' res
#' plot(res)                 # the observed statistic against the draws
#' }
#'
#' @references
#' Asparouhov, T. (2005). Sampling weights in latent variable modeling.
#' \emph{Structural Equation Modeling}, \emph{12}(3), 411-434.
#' \doi{10.1207/s15328007sem1203_4}
#'
#' Besag, J., & Clifford, P. (1991). Sequential Monte Carlo p-values.
#' \emph{Biometrika}, \emph{78}(2), 301-304. \doi{10.1093/biomet/78.2.301}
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
                 fits = NULL, k = NULL, sequential = TRUE) {

  # Evaluated here, in the caller's session. `n_init_boot` is read only inside
  # the draws, which run on workers: left as a promise, `n_init_boot = b` with
  # `b` a variable of the caller's was looked up on each worker, where it does
  # not exist, and every draw failed.
  force(n_reps); force(n_init_base); force(n_init_boot); force(n_cores)
  force(sequential)

  # A finished sweep: the BLRT column for its pairs, on its own fits.
  if (!missing(indicators) && inherits(indicators, "mixture_comparison"))
    return(.blrt_comparison(indicators, k = k, n_reps = n_reps,
                            n_init_boot = n_init_boot, n_cores = n_cores,
                            verbose = verbose, sequential = sequential, ...))

  if (!is.null(fits)) {
    fits <- .blrt_check_fits(fits, k_small, k_large)
    .warn_duplicate_test(fits[[1L]], fits[[2L]])
    if (is.null(from_fit) && (inherits(fits[[1L]], c("gmm", "lcga")) ||
        (missing(measurement) && missing(indicators) && is.null(X) &&
         inherits(fits[[1L]], "mixture_model"))))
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
  if (length(extra$status_groups) ||
      (!is.null(from_fit) && length(from_fit$mm$status_groups)))
    stop("blrt() cannot test a model with some classes held equal across ",
         "occasions: the tie names classes, so the model with one class ",
         "fewer is not defined. Choose the number of classes without the ",
         "tie, then add it.", call. = FALSE)
  if (!is.null(from_fit)) {
    spec        <- if (inherits(from_fit, "mixture_regression"))
      .blrt_mixreg_spec(from_fit) else if (inherits(from_fit, "mixture_model") &&
                       !inherits(from_fit, c("gmm", "lcga")))
      .blrt_mixture_spec(from_fit) else .blrt_growth_spec(from_fit)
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
      .mm_variances_equal(fits[[2L]]$mm) else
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
  } else if (!is.null(extra$residual_associations) ||
             !is.null(extra$associations_equal)) {
    ca          <- .ca_dots(extra, measurement, Xd)
    extra       <- ca$dots
    measurement <- ca$measurement
  } else if (!is.null(fits) && (.is_cat_assoc(fits[[2L]]$mm) ||
             (inherits(fits[[2L]]$mm, "nested") &&
              any(vapply(fits[[2L]]$mm$models, .is_cat_assoc, logical(1)))))) {
    # The pairs the fits in hand were fitted with.
    .blrt_ca_check(fits[[2L]]$mm, function(what, how)
      stop(sprintf("blrt(fits = ) cannot bootstrap %s; %s", what, how),
           call. = FALSE))
    extra <- utils::modifyList(extra, .ca_refit_args(fits[[2L]]$mm))
    measurement <- "cat_assoc"
  } else if (!is.null(fits) && .is_lpa_cov(fits[[2L]]$mm)) {
    extra <- utils::modifyList(extra, .lpa_cov_refit_args(fits[[2L]]$mm))
    extra$variances_equal <- FALSE
    measurement <- "structured_normal"
  }

  # One place that calls the engine, so the observed fits and the replicates
  # cannot drift apart in what they were given.
  # A mixture regression's replicate carries its outcomes with the person
  # index (.mr_draw()), and they replace the observed ones for that fit.
  fit_engine <- function(data, k, ..., args = extra) {
    sp <- attr(data, "mr_spec")
    if (!is.null(sp)) {
      args$mr_spec <- sp
      attr(data, "mr_spec") <- NULL
    }
    do.call(fit_mixture_internal,
            c(list(X = data, n_components = k, measurement = measurement),
              list(...), args))
  }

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

  # Each draw refits the smaller model to data simulated from it, which is
  # exactly one draw of absolute_fit()'s bootstrap for that model. Its fit
  # statistics cost one pass over the draw's pattern table, so they are kept
  # (`$fit_draws`) for absolute_fit(<comparison>, k = , bootstrap = TRUE) to
  # reuse. Only where the two bootstraps draw the same thing: complete
  # categorical data, no weights (the draws here carry no missing values,
  # while absolute_fit() gives each simulated case the real case's gaps).
  collect_fit <- !anyNA(Xd) && !is.finite(scaling_factor) &&
    is.null(extra$weights) &&
    !is.null(tryCatch(suppressMessages(.absolute_fit_stats(null_model)),
                      error = function(e) NULL))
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

  # A draw's synthetic data, from its own seed: the first pass and a
  # re-search (below) see the same sample.
  rep_data <- function(i) {
    set.seed(seeds[i])
    classes <- sample(seq_len(k_small), size = N, replace = TRUE,
                      prob = null_model$weights)
    generate_synthetic_data(null_model$mm, classes, N)
  }

  one_rep <- function(i) {
    X_gen <- rep_data(i)

    # Both replicate fits are taken to the maximum, as the observed fits are.
    # The statistic is a difference of two maxima, and EM stopped at its
    # tolerance is not one: under the null the larger model's extra class
    # barely moves the likelihood, the surface is flat, and EM halts short of
    # a statistic whose true value is a few hundredths. Unfinished, a draw
    # could even come out below zero with no wrong basin anywhere.
    # `n_cores = 1L` is not the caller's value and must not be: this body is
    # itself what the workers are running, so a fit that spread its restarts
    # again would nest one cluster inside another.
    #
    # The null replicate is seeded from the observed-data null fit's own
    # parameters and runs no random restarts at all -- the same `warm_start`
    # device `refine_from` uses (`.mixture_refine_warm_start()`). The replicate
    # was generated from that null, so a re-search of it can only find the
    # same basin. The alternative is seeded the same way from the observed
    # larger fit, as one start alongside `2 * n_init_boot` random ones: a
    # start that is already a solution of the larger model, and that competes
    # on log-likelihood like the rest.
    m_null_gen <- fit_engine(X_gen, k_small, n_init = 0L, n_cores = 1L,
                             warm_start = .mixture_refine_warm_start(null_model),
                             args = rep_extra)
    m_alt_gen  <- fit_engine(X_gen, k_large, n_init = 2L * n_init_boot,
                             n_cores = 1L,
                             warm_start = .mixture_refine_warm_start(alt_model),
                             args = rep_extra)

    fs <- if (collect_fit) tryCatch({
      st <- suppressMessages(.absolute_fit_stats(m_null_gen))
      c(st$g2, st$x2, st$cressie_read, st$dissimilarity)
    }, error = function(e) NULL)
    if (length(fs) != 4L) fs <- rep(NA_real_, 4L)
    c(stat    = 2 * (m_alt_gen$metrics$ll - m_null_gen$metrics$ll),
      ll_null = m_null_gen$metrics$ll,
      fit_g2 = fs[1L], fit_x2 = fs[2L], fit_cr = fs[3L], fit_di = fs[4L])
  }

  # The re-search of draw i: three times as many restarts again, all of them
  # new (their own seed, a fixed transform of the draw's), on the same data,
  # against the null fit the first pass already made. With the first pass's
  # starts, the draw has then been searched from four times the usual number,
  # with nothing run twice. One draw per worker, as in the first pass:
  # spreading one draw's restarts over the cores instead was slower (the
  # finish of its survivors runs on one core either way).
  deep_rep <- function(i, ll_null) {
    X_gen <- rep_data(i)
    set.seed(bitwXor(seeds[i], 1540483477L))
    m_alt <- fit_engine(X_gen, k_large, n_init = 6L * n_init_boot,
                        n_cores = 1L, args = rep_extra)
    2 * (m_alt$metrics$ll - ll_null)
  }

  # The draws run in index order, a batch at a time, and stop as soon as the
  # answer is settled as not significant (Besag & Clifford, 1991): once
  # `n_stop` draws reach the observed statistic, the p-value of all `n_reps`
  # draws could not fall below .05 whatever the rest gave, and the p-value
  # reported is n_stop / L for the L draws run, which is exact. The
  # conclusion is always the one all `n_reps` draws would give, and so is the
  # p-value whenever the test is significant. Each draw is a function of its
  # own seed and the stop is read in index order, so the result does not
  # depend on `n_cores` or the batch size. A significant result is never cut
  # short: telling p < .05 apart from p = .05 takes the draws.
  sf     <- if (is.finite(scaling_factor)) scaling_factor else 1
  n_stop <- if (isTRUE(sequential)) .blrt_stop_count(n_reps) else NA_integer_
  draws  <- vector("list", n_reps)
  done   <- 0L
  # Progress is reported only on the one-core path: a worker's messages do not
  # reach this session, and a count that stops at zero is worse than none.
  reached <- logical(0)
  while (done < n_reps) {
    batch <- .blrt_batch_size(sum(reached), done, n_reps, n_stop, n_cores)
    idx <- seq.int(done + 1L, min(n_reps, done + batch))
    draws[idx] <- if (n_cores > 1L)
      .par_lapply(idx, one_rep, n_cores = n_cores) else lapply(idx, one_rep)
    if (verbose && n_cores <= 1L &&
        any(idx %% max(1L, n_reps %/% 10L) == 0L))
      message(sprintf("  %d / %d draws complete", max(idx), n_reps))
    done <- max(idx)
    reached <- vapply(draws[seq_len(done)], `[[`, numeric(1), "stat") * sf >=
      obs_diff
    if (!is.na(n_stop) && sum(reached) >= n_stop) break
  }
  stat       <- vapply(draws[seq_len(done)], `[[`, numeric(1), "stat")
  ll_null    <- vapply(draws[seq_len(done)], `[[`, numeric(1), "ll_null")
  settled    <- .blrt_settle(stat * sf, obs_diff, n_reps, n_stop)

  # A draw whose larger fit fell short of its maximum is too small, and only
  # that direction exists, so a shortfall can only make the p-value too
  # small. It matters only to a significant result, and only through the
  # draws closest below the observed statistic: undoing p < .05 takes
  # `need` of them to cross it, and the nearest are the only plausible ones.
  # Those `need` draws are searched again from three times as many new
  # restarts (same data; the better of the two searches kept), and again
  # for the next nearest whenever one crosses. Which draws are short cannot
  # be read off the first search: on the flat surface the null gives the
  # larger model, whether a second start reproduced the best solution
  # neither finds the short draws nor clears the sound ones, so every draw
  # below the statistic is a candidate, nearest first.
  need_of <- function(settled)
    if (settled$stopped || settled$p >= .blrt_alpha) 0L else
      .blrt_crossings_to_undo(settled$n_reached, n_reps)
  n_researched <- 0L
  n_crossed    <- 0L
  checked      <- rep(FALSE, length(stat))
  repeat {
    need <- need_of(settled)
    cand <- which(stat * sf < obs_diff & !checked)
    if (need <= 0L || !length(cand)) break
    cand <- utils::head(cand[order(stat[cand], decreasing = TRUE)], need)
    if (verbose)
      message(sprintf("  Searching the %d draws nearest the statistic again",
                      length(cand)))
    deep <- .par_lapply(cand, function(i) deep_rep(i, ll_null[i]),
                        n_cores = n_cores)
    new_stat <- pmax(stat[cand], unlist(deep))
    crossed  <- sum(new_stat * sf >= obs_diff)
    stat[cand]    <- new_stat
    checked[cand] <- TRUE
    n_researched  <- n_researched + length(cand)
    n_crossed     <- n_crossed + crossed
    settled <- .blrt_settle(stat * sf, obs_diff, n_reps, n_stop)
    if (!crossed) break
  }
  used       <- seq_len(settled$n_used)
  stat       <- stat[used]
  fit_draws  <- if (collect_fit) {
    fd <- do.call(rbind, lapply(draws[used], function(d)
      unname(d[c("fit_g2", "fit_x2", "fit_cr", "fit_di")])))
    fd <- fd[stats::complete.cases(fd), , drop = FALSE]
    stats::setNames(as.data.frame(fd),
                    c("g2", "x2", "cressie_read", "dissimilarity"))
  }
  # A negative draw is a search failure whatever the scale, so it is counted
  # before the design rescaling.
  n_negative <- sum(stat < -.blrt_negative_tol)
  null_dist  <- stat * sf
  p_val      <- settled$p
  if (verbose && settled$stopped)
    message(sprintf(paste0("  Stopped after %d of %d draws: %d already reach ",
                           "the statistic, so p cannot fall below .05."),
                    settled$n_used, n_reps, n_stop))

  .blrt_check_granularity(p_val, settled$n_used)
  .blrt_check_crossed(n_crossed, n_researched, k_small, k_large, n_init_boot)

  result <- list(
    p_value    = p_val,
    obs_diff   = obs_diff,
    null_dist  = null_dist,
    k_small    = k_small,
    k_large    = k_large,
    n_reps     = settled$n_used,
    n_reps_max = as.integer(n_reps),
    stopped_early = settled$stopped,
    n_negative = n_negative,
    n_researched = n_researched,
    n_crossed  = n_crossed,
    ll_small   = null_model$metrics$ll,
    ll_large   = alt_model$metrics$ll,
    scaled         = is.finite(scaling_factor),
    scaling_factor = scaling_factor,
    fit_draws      = fit_draws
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

# A draw is a difference of two maxima; a search that stops short of the
# larger one understates it.
.blrt_negative_tol <- 0.01

# The level the printed conclusion, the early stop and the re-search all read.
.blrt_alpha <- 0.05

# How many draws at or above the observed statistic settle a run of `n_reps`
# as not significant: the smallest count h with h / n_reps >= .05. Stopped
# there after L <= n_reps draws, the p-value h / L is at least .05, and a run
# that never gets there has at most h - 1, the same conclusion all `n_reps`
# draws give. NA when even no draw reaching the statistic could not give
# p < .05, so there is nothing to stop for.
.blrt_stop_count <- function(n_reps, alpha = .blrt_alpha) {
  if (1 / (n_reps + 1) >= alpha) return(NA_integer_)
  as.integer(ceiling(alpha * n_reps - 1e-9))
}

# How many more draws reaching the observed statistic would lift a
# fixed-count p-value, (reached + 1) / (n_reps + 1), to .05 or above.
.blrt_crossings_to_undo <- function(n_reached, n_reps, alpha = .blrt_alpha)
  max(0L, as.integer(ceiling(alpha * (n_reps + 1) - 1 - 1e-9)) - n_reached)

# How many draws to send out before looking again for the stop. Only speed
# turns on it: the stop is read in draw order and the draws past it are
# dropped, so the answer is the same at any size. Each look waits for the
# slowest draw of the batch while the other workers idle, so a look is worth
# taking only when a stop is near. The size is half the draws a stop is
# expected to take at the rate seen so far (smoothed), in whole rounds of
# the workers, two rounds at least. With no stop to look for, one batch.
.blrt_batch_size <- function(reached, done, n_reps, n_stop, n_cores) {
  left <- as.integer(n_reps - done)
  if (n_cores <= 1L) return(1L)  # one look per draw costs nothing here
  if (is.na(n_stop)) return(left)
  expected <- (n_stop - reached) * (done + 2) / (reached + 1)
  size <- n_cores * max(2, ceiling(expected / 2 / n_cores))
  as.integer(min(left, size))
}

# The p-value of a run (Besag & Clifford, 1991): with `n_stop` reached at
# draw L, n_stop / L over the first L draws; otherwise the fixed-count
# (reached + 1) / (n_reps + 1) over all of them.
.blrt_settle <- function(stat, obs_diff, n_reps, n_stop) {
  reached <- cumsum(stat >= obs_diff)
  L <- if (is.na(n_stop)) NA_integer_ else match(n_stop, reached)
  if (!is.na(L))
    return(list(p = n_stop / L, n_used = L, n_reached = n_stop,
                stopped = TRUE))
  list(p = (reached[length(stat)] + 1) / (n_reps + 1), n_used = length(stat),
       n_reached = reached[length(stat)], stopped = FALSE)
}

# A deeper search lifted draws over the observed statistic: the p-value
# counts them, but the replicate search at this `n_init_boot` misses maxima
# that decide the test, and the draws not searched again may too.
.blrt_check_crossed <- function(n_crossed, n_researched, k_small, k_large,
                                n_init_boot) {
  if (n_crossed <= 0L) return(invisible(NULL))
  warning(sprintf(paste0(
    "In the %d vs %d class BLRT, %d of the %d draws searched again with ",
    "4x the restarts reached the observed statistic only then. The p-value ",
    "counts them, but the search at `n_init_boot = %d` misses maxima that ",
    "decide this test; rerun with a larger one before reporting it."),
    k_small, k_large, n_crossed, n_researched, n_init_boot), call. = FALSE)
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
  if (isTRUE(x$stopped_early))
    cat(sprintf("  Bootstrap draws  : %d of %d (stopped: p >= .05 settled)\n",
                x$n_reps, x$n_reps_max))
  else
    cat(sprintf("  Bootstrap draws  : %d\n", x$n_reps))
  if (isTRUE(x$scaled))
    cat(sprintf("  Design effect    : %.3f (draws rescaled by it)\n",
                x$scaling_factor))
  # Only when there are any: on a clean run this line would be a zero the reader
  # has to interpret.
  if (isTRUE(x$n_crossed > 0L))
    cat(sprintf("  Deeper search    : %d of %d draws crossed the statistic\n",
                x$n_crossed, x$n_researched))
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
