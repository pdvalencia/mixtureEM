# ==============================================================================
# Growth Mixture Modeling (GMM)
# ==============================================================================
#
# The user-facing layer over the structured multivariate-normal emission in
# R/structured_normal.R. A growth mixture model is a latent class growth model
# plus within-class random effects: classes still differ in the shape of their
# average trajectory, but cases are no longer assumed to sit exactly on their
# class's curve. That is the whole difference, and it is usually a large one -
# in benchmark runs the two random effects are worth ~474 log-likelihood
# units for two parameters.
#
# Everything else the package offers applies unchanged, because the mixture
# E-step never learns that the emission has an internal structure: model
# selection, the bootstrap likelihood-ratio test, predictors of class
# membership, distal outcomes, survey designs, and FIML for missing occasions.

# Whether the covariance structure asked for can be told apart from the data.
#
# A class supplies T(T+1)/2 distinct covariance elements. The structured model
# spends q(q+1)/2 of them on the growth-factor covariance and one per free
# residual variance; asking for more than the data contain gives an unidentified
# model that will still "converge", to an arbitrary point on a flat ridge. The
# check is cheap and the failure it prevents is silent, which is the argument
# for making it an error rather than a warning.
.gmm_check_identified <- function(times, q, theta_shared_occasions,
                                  n_pairs = 0L) {
  available <- times * (times + 1L) / 2L
  spent <- q * (q + 1L) / 2L + (if (theta_shared_occasions) 1L else times) +
    n_pairs
  if (spent > available)
    stop(sprintf(
      paste0("The covariance structure asked for is not identified: %d ",
             "parameters (%d for the growth factors, %d residual variance%s%s) ",
             "from the %d distinct covariance elements %d occasions supply. ",
             "Use fewer random effects, or residual = \"constant\"."),
      spent, q * (q + 1L) / 2L,
      if (theta_shared_occasions) 1L else times,
      if (theta_shared_occasions) "" else "s",
      if (n_pairs) sprintf(", %d residual covariances", n_pairs) else "",
      available, times), call. = FALSE)
  invisible(NULL)
}

# The design of several outcomes measured at the same occasions, each with its
# own growth curve: one block of the polynomial per outcome, its rows in the
# data's time-major order (every outcome at the first occasion, then every
# outcome at the second, ...), its columns one outcome's growth factors after
# another, named "<factor>_<outcome>". One outcome keeps the plain polynomial.
.gmm_design <- function(poly, item_names, J) {
  if (J == 1L) return(poly)
  Tn <- nrow(poly); p <- ncol(poly)
  D  <- matrix(0, Tn * J, p * J)
  for (t in seq_len(Tn)) for (j in seq_len(J))
    D[(t - 1L) * J + j, (j - 1L) * p + seq_len(p)] <- poly[t, ]
  colnames(D) <- as.vector(outer(colnames(poly), item_names, paste, sep = "_"))
  D
}

# Which columns of the design carry a random effect. A keyword applies to every
# outcome alike; growth-factor names pick the random ones one by one, which is
# how a factor that varies for one outcome and not another is written.
.gmm_random_cols <- function(random_effects, named, poly, design, J) {
  if (named) {
    idx <- match(random_effects, colnames(design))
    if (anyNA(idx))
      stop(sprintf(paste0("`random_effects` names %s, which %s not a growth ",
                          "factor here (%s)."),
                   paste(sQuote(random_effects[is.na(idx)], FALSE),
                         collapse = ", "),
                   if (sum(is.na(idx)) == 1L) "is" else "are",
                   paste(colnames(design), collapse = ", ")), call. = FALSE)
    return(sort(unique(idx)))
  }
  base <- structured_normal_model(1L, poly,
                                  random_effects = random_effects)$r_cols
  as.vector(outer(base, (seq_len(J) - 1L) * ncol(poly), "+"))
}

# `residual_covariances` as pairs of data columns, or NULL. "occasion" frees
# the covariance of every two outcomes measured at the same occasion; a pair of
# column names ("DEP@T3", "DEP@T4"), or one string "DEP@T3 with DEP@T4", frees
# that one cell. Columns are named "<outcome>@<occasion>", as the fitted data
# are (colnames(fit$data)).
.gmm_residual_pairs <- function(spec, columns, item_names, time_labels) {
  if (is.null(spec) || identical(spec, "none")) return(NULL)
  # Two column names with no " with " are one pair, as the help shows it;
  # read element by element they were two one-name entries, each refused.
  if (is.character(spec))
    spec <- if (length(spec) == 2L && !any(spec == "occasion") &&
                !any(grepl(" with ", spec, fixed = TRUE))) list(spec)
            else as.list(spec)
  if (!is.list(spec))
    stop(paste0("`residual_covariances` must be \"occasion\", pairs of column ",
                "names such as c(\"DEP@T3\", \"DEP@T4\"), or a list of those."),
         call. = FALSE)
  J <- length(item_names); Tn <- length(time_labels)
  out <- list()
  for (s in spec) {
    s <- as.character(s)
    if (identical(s, "occasion")) {
      if (J < 2L)
        stop(paste0("residual_covariances = \"occasion\" needs several ",
                    "outcomes per occasion; this model has one."),
             call. = FALSE)
      for (t in seq_len(Tn)) {
        cols <- (t - 1L) * J + seq_len(J)
        cb <- utils::combn(cols, 2L)
        out[[length(out) + 1L]] <- t(cb)
      }
      next
    }
    if (length(s) == 1L) s <- trimws(strsplit(s, " with ", fixed = TRUE)[[1L]])
    ij <- match(s, columns)
    if (length(s) != 2L || anyNA(ij) || ij[1L] == ij[2L])
      stop(sprintf(paste0("`residual_covariances` names %s; write a pair as ",
                          "two of the data's columns (%s, ...)."),
                   paste(sQuote(s, FALSE), collapse = " and "),
                   paste(utils::head(columns, 3L), collapse = ", ")),
           call. = FALSE)
    out[[length(out) + 1L]] <- matrix(ij, 1L)
  }
  P <- do.call(rbind, out)
  P <- cbind(pmin(P[, 1L], P[, 2L]), pmax(P[, 1L], P[, 2L]))
  P[!duplicated(P), , drop = FALSE]
}

# The residual covariances as a K x pairs matrix named "<col> with <col>", or
# NULL when the model has none.
.gmm_residual_cov_table <- function(mm, columns) {
  pr <- mm$theta_pairs
  if (is.null(pr)) return(NULL)
  out <- mm$parameters$theta_cov
  colnames(out) <- paste(columns[pr[, 1L]], columns[pr[, 2L]], sep = " with ")
  out
}

# A residual covariance matrix outside the positive semi-definite cone. As for
# Psi, the likelihood depends on Theta only through each class's Sigma, which
# the fit keeps positive definite, so the point is a valid maximum; the free
# residual covariances are what can carry Theta outside, and the warning names
# the smallest eigenvalue.
.gmm_theta_inadmissible <- function(mm) {
  if (is.null(mm$theta_pairs)) return(character(0))
  rows <- if (isTRUE(mm$theta_equal) && .sn_cov_equal(mm)) 1L else
    mm$n_components
  out <- character(0)
  for (k in seq_len(rows)) {
    # A residual variance below zero has its own warning
    # (.gmm_theta_negative()).
    if (any(mm$parameters$theta[k, ] < 0)) next
    ev <- min(eigen(.sn_theta_matrix(mm, k), symmetric = TRUE,
                    only.values = TRUE)$values)
    if (ev < -1e-8)
      out <- c(out, sprintf("%sthe residual covariance has a negative eigenvalue (%.4g)",
                            if (rows == 1L) "" else sprintf("in class %d ", k),
                            ev))
  }
  out
}

# The residual variances estimated below zero (.sn_to_natural(),
# R/structured_normal.R), as column names (with the class where they are
# estimated by class) and values.
.gmm_theta_negative <- function(mm, columns) {
  th <- mm$parameters$theta
  rows <- if (isTRUE(mm$theta_equal)) 1L else nrow(th)
  cols <- if (isTRUE(mm$theta_shared_occasions)) 1L else seq_len(ncol(th))
  cg <- .sn_cons(mm)
  out <- list(cols = character(0), values = numeric(0))
  for (k in seq_len(rows)) for (t in cols) {
    if (!(th[k, t] < 0) || (!is.null(cg) && is.na(cg$theta$slot[k, t]))) next
    nm <- if (isTRUE(mm$theta_shared_occasions)) "every occasion" else columns[t]
    out$cols <- c(out$cols, if (rows == 1L) nm else sprintf("%s in class %d", nm, k))
    out$values <- c(out$values, th[k, t])
  }
  out
}

.gmm_theta_inadmissible_message <- function(lines) {
  paste0("The residual covariance is not positive definite: ",
         .warn_list(lines, 2L, "fit$growth$theta_inadmissible"),
         ". The fit is a valid maximum, but these cannot all be read as ",
         "covariances; usually a residual correlation is near +/-1 or not ",
         "needed. Compare the fit without it on BIC. See ?variance_warnings.")
}

# Covariates on the growth factors, checked and put on the emission's terms.
#
# Two things are settled here rather than deeper down. First the covariates are
# required to be complete: a case missing x has no model-implied mean at all, so
# unlike a missing occasion -- which the multivariate normal integrates out
# exactly -- there is nothing to condition on. Listwise deletion is the usual
# treatment elsewhere; this package refuses instead, because deleting them here would leave
# `weights`, `strata` and `cluster` (which arrive through `...`) pointing at the
# wrong rows, and a silent misalignment of a survey design is a far worse
# outcome than an error the user resolves with complete.cases().
#
# Second, the rows are put in the frame the emission will see. The emission
# holds the covariate matrix in its own state, so it must line up with the X
# that fit_mixture_internal() actually estimates on -- and that function deletes
# cases with no observed occasion before building the emission. Deleting the
# same rows here keeps the two aligned; the deletion is reported there, as it
# already is for every other model.
.gmm_growth_covariates <- function(value, expr, X, retain = NULL) {
  if (is.null(value)) return(NULL)

  gx <- prepare_covariates(.as_named_covariates(value, expr, "growth predictor"))
  if (!is.matrix(gx)) gx <- as.matrix(gx)

  if (nrow(gx) != nrow(X))
    stop(sprintf(
      "`growth_predictors` must have one row per case (%d given, %d needed).",
      nrow(gx), nrow(X)), call. = FALSE)

  if (anyNA(gx)) {
    bad <- which(!stats::complete.cases(gx))
    stop(sprintf(
      paste0("`growth_predictors` must be complete, but %d case%s missing on ",
             "at least one: %s. A covariate on the growth factors is what the ",
             "class mean is built from, so a case missing it has no fitted ",
             "trajectory; missing occasions are handled by FIML, missing ",
             "covariates are not. Drop or impute those cases first."),
      length(bad), if (length(bad) == 1L) " is" else "s are",
      .abbreviate_indices(bad)), call. = FALSE)
  }

  # Subsetting drops the terms and levels prepare_covariates() recorded,
  # which predict() reads to rebuild a factor's dummies from new data.
  drop <- .empty_rows(X, retain)
  if (length(drop)) {
    terms  <- attr(gx, "covariate_terms")
    levels <- attr(gx, "covariate_levels")
    gx <- gx[-drop, , drop = FALSE]
    attr(gx, "covariate_terms")  <- terms
    attr(gx, "covariate_levels") <- levels
  }
  gx
}

# The cases fit_mixture_internal() keeps for a one-step distal outcome, read
# from the arguments fit_gmm() passes on, so the covariate rows above stay
# aligned with them. An outcome named as a column of `data` is looked up there.
.gmm_distal_retained <- function(dots, X) {
  outcome <- dots$outcome
  if (is.character(outcome) && length(outcome) == 1L && !is.null(dots$data))
    outcome <- dots$data[[outcome]]
  # fit_mixture() makes an outcome fit three-step unless told otherwise.
  .distal_retained(outcome, dots$n_steps %||% 3L, nrow(X))
}

# Growth factor by covariate, one matrix per class, for the fitted object.
.gmm_name_coefficients <- function(mm, cov_names) {
  out <- lapply(mm$parameters$gamma, function(G) {
    dimnames(G) <- list(colnames(mm$design), cov_names)
    G
  })
  if (isTRUE(mm$gamma_equal)) out[1L] else out
}

#' Growth Mixture Modeling
#'
#' @description
#' Fits class-specific growth curves to a continuous outcome measured
#' repeatedly, allowing cases to vary about their own class's trajectory through
#' random growth factors. This is the growth mixture model of Muthen & Shedden
#' (1999) and, with `random_effects = "none"`, latent
#' class growth analysis for a continuous outcome.
#'
#' The model is
#' \deqn{y_i \mid c_i = k \sim N(\Lambda (\alpha_k + \Gamma_k x_i),\; \Lambda_r \Psi_k \Lambda_r' + \Theta_k),}
#' where \eqn{\Lambda} is the polynomial design in time, \eqn{\alpha_k} the
#' growth-factor means of class \eqn{k}, \eqn{\Psi_k} the covariance of the
#' growth factors that are allowed to vary within a class, and \eqn{\Theta_k}
#' the residual covariance: diagonal, the residual variances, unless
#' `residual_covariances` frees some of its cells. Because the outcome is
#' continuous the random effects integrate out in closed form, so no numerical
#' integration is involved and the estimator is the ordinary EM algorithm the
#' rest of the package uses.
#'
#' **Several outcomes.** Give several outcomes measured at the same occasions
#' (depression, anxiety and hostility at each wave, say) and each gets its own
#' growth curve, fitted jointly: \eqn{\Lambda} is then one polynomial block per
#' outcome, the classes are defined by all the curves at once, and the growth
#' factors of every outcome share one covariance \eqn{\Psi}, so a case's
#' starting level on one outcome can go with its rate of change on another.
#' This is the multivariate, or parallel-process, growth mixture model
#' (Wickrama et al., 2022, ch. 9). The growth factors are named
#' `"<factor>_<outcome>"` (`"intercept_DEP"`, `"linear_DEP"`, ...), and the
#' outcomes take their names from the columns. Residuals of two outcomes
#' measured at the same occasion usually share occasion-specific influences,
#' which `residual_covariances = "occasion"` lets them carry. Everything else
#' works as it does for one outcome: `psi` and `residual_equal` let the
#' growth-factor covariance and the residual variances differ by class,
#' `covariances_equal` does the same for the residual covariances,
#' `growth_predictors` regress every outcome's growth factors on covariates,
#' and `fix` holds named growth-factor (co)variances, such as `"linear_DEP"`
#' or `"intercept_DEP with intercept_ANX"`, at a value in one class.
#'
#' **A binary outcome.** With `family = "binomial"` the outcome is 0/1 and the
#' trajectory is a curve in its log-odds,
#' \deqn{\mathrm{logit}\,P(y_{it} = 1 \mid c_i = k, b_i) = \Lambda_t (\alpha_k + b_i), \qquad b_i \sim N(0, \Psi_k),}
#' so cases in a class differ in where their log-odds start and how fast they
#' change, about the class's own curve. There is no residual variance (on the
#' logit scale it is fixed by the distribution), and the random effects no
#' longer integrate out in closed form: the class likelihood is evaluated by
#' Gauss-Hermite quadrature over the random effects, laid along each class's
#' principal axes of the random effects (see `n_quadrature`), and maximised
#' by EM with the random effects as missing data (Bock & Aitkin, 1981). With `random_effects = "none"` this is
#' [`fit_lcga()`]`(family = "binomial")`, which is the model to use. The
#' reported trajectory is the probability averaged over the random effects --
#' the share of the class expected to answer 1 at each occasion, which is what
#' the observed class means estimate -- and `fit$growth$fitted_at_mean` holds
#' the probability at the class's mean growth factors, which is lower than the
#' average where it is above one half and higher where it is below.
#' `growth_predictors` enter the log-odds as \eqn{\Lambda_t (\alpha_k +
#' \Gamma_k x_i + b_i)}, so each case is integrated about its own curve, and
#' both trajectories are then reported at the covariates' sample means.
#'
#' A class whose cases answer exactly as its curve predicts, every one of them
#' (all 1 early and all 0 late, say), has no finite maximum: its curve keeps
#' steepening towards a step. Its log-odds are then held within 37 in absolute
#' value at the curve's anchor occasions (the first and last for a straight
#' line), where the probability is already 1 to machine precision, as a
#' response probability run to 0 or 1 is held in a latent class model, and
#' such a class's estimates describe a near-deterministic group rather than a
#' precise curve. Because the hold is on the curve's ends, a class that jumps
#' from all 0 to all 1 between two occasions cannot jump sharply: with time
#' scores 0 to 6 and the jump right after the first occasion, its probability
#' one occasion after the jump stops near .985 where the data say 1. That stop
#' is a boundary of the model, not a failure to converge: the likelihood keeps
#' rising, by ever smaller amounts, as the curve steepens without limit, and
#' the slope of such a class has no finite standard error.
#'
#' \eqn{\Gamma_k} is present only when `growth_predictors` are supplied, and is
#' the within-class growth-factor regression: covariates shift a case's own growth factors *within* its
#' class, answering "who, in this trajectory group, starts higher or grows
#' faster?". It is a different question from `predictors`, which is `c ON x` and
#' asks who is *in* the group; the two can be asked together, and are then
#' estimated in one pass with `n_steps = 1`. With covariates
#' present \eqn{\alpha_k} is the growth-factor *intercept* rather than its mean,
#' and the reported trajectory is evaluated at the sample mean of the
#' covariates.
#'
#' Applied papers usually name a growth mixture model by what the classes are
#' allowed to differ in, and Ram and Grimm (2009, pp. 569-570) give the three
#' levels. *Means* — classes differ in mean change only — is `psi = "equal"`,
#' the default here. *Means + Covs* — classes also differ in how much
#' interindividual variation there is within them — is `psi = "free"`, or
#' `psi = "variances"` when only the growth-factor variances differ and their
#' covariances are held equal; the
#' residual variances are a separate switch, `residual_equal = FALSE`, and
#' should not be merged with it. *Means + Covs + Pattern*, where classes differ
#' in the shape of change as well, would need class-specific time scores;
#' `fit_gmm()` builds one design for every class, so that level is not
#' available.
#'
#' Two cautions worth carrying into any such analysis. Classes will be found
#' whether or not there are groups to find: a skewed or otherwise non-normal
#' outcome can be fitted by extra classes that are not subgroups of anyone (Jung
#' & Wickrama, 2008, p. 305; Lee et al., 2023, p. 652, both citing Bauer &
#' Curran, 2003). And as Ram and Grimm put it (p. 574), "groups and differences
#' among groups will be found; but whether they represent true processes that
#' generated the data is unknown" — the remedies they name are replication on
#' new data and checking that class membership relates to other measured
#' variables in the ways theory predicts.
#'
#' The likelihood of a mixture of normals is unbounded: it grows without limit
#' as a class's covariance \eqn{\Sigma_k} becomes singular on cases that share
#' the same values (Kiefer & Wolfowitz, 1956; Day, 1969). An outcome with many
#' tied scores, such as a scale with a floor, lets a class sit on the tied cases
#' with no spread left, and a start that ends there outscores every meaningful
#' solution while describing the ties rather than a subgroup. The search
#' therefore counts such a start as one that did not converge and reports the
#' best of the others (McLachlan & Peel, 2000, ch. 3); the print method says
#' how many were set aside. A start is set aside when a class whose variances
#' are its own -- `psi` or the residual variances free by class -- has more
#' than 90% of itself on one value of an occasion. That is the rule every model
#' in the package applies to its own variances, so a latent profile model, a
#' latent transition model and a growth model call the same solution
#' degenerate. Only when every start ends that way is such a point reported,
#' with a warning.
#'
#' Contrast [`fit_lcga()`], which fixes the growth-factor variances at zero, so
#' every case in a class sits on that class's curve up to occasion-level noise.
#' LCGA is the more parsimonious model and, in criminology especially, often the
#' preferred one; GMM is the more realistic and is what developmental psychology
#' and epidemiology usually publish. The two are nested, so the choice can be
#' made on BIC.
#'
#' @param indicators The repeated outcome. Either a wide matrix or data frame
#'   with one column per occasion, a three-dimensional array with dimensions n
#'   by 1 by times, or a long data frame together with `id` and `time`. For
#'   several outcomes (see Details), a wide matrix with one column per outcome
#'   and occasion, ordered as `layout` says (`"time_major"`: every outcome at
#'   the first occasion, then every outcome at the second, ...), named like
#'   `"dep_1"`, `"anx_1"`, ... so the outcomes are named `"dep"` and `"anx"`;
#'   an n by outcomes by times array; or a long data frame with one column per
#'   outcome.
#' @param n_classes Integer. Number of trajectory classes.
#' @param times Integer. Number of occasions. Required for wide input; inferred
#'   otherwise.
#' @param degree Degree of the polynomial in time: `1` for a linear trajectory
#'   (intercept and slope), `2` for a quadratic, and so on. Each degree needs
#'   occasions to identify it — with three time points a linear pattern can be
#'   modelled, with four a quadratic as well, and with five a cubic (Berlin et
#'   al., 2014, p. 191). Asking for more than the occasions support is an error
#'   rather than a warning.
#' @param random_effects Which growth factors vary within a class:
#'   * `"intercept_slope"` (default) — both the intercept and the linear slope,
#'     the standard growth mixture model. Cases in a class differ both in where
#'     they start and in how fast they change.
#'   * `"intercept"` — the intercept only. Cases in a class start at different
#'     levels but change in parallel.
#'   * `"none"` — no random effects, which is latent class growth analysis
#'     (LCGA): LCGA is a GMM with no within-class variation in the growth
#'     factors. `fit_lcga(family = "gaussian")` returns this fit, and with
#'     `family = "binomial"` this returns `fit_lcga(family = "binomial")`'s.
#'   * `"all"` — every growth factor, including a quadratic or higher term.
#'
#'   With several outcomes a keyword applies to each outcome's curve. Or name
#'   the random growth factors one by one, as
#'   `c("intercept_DEP", "linear_DEP", "intercept_ANX")`: a factor left out
#'   has no variance and no covariances, so every case in a class shares it,
#'   which is how a slope that does not vary is written.
#' @param psi How the growth-factor covariance \eqn{\Psi} may differ across
#'   classes: held `"equal"` (the default); class-specific `"variances"` with
#'   the covariances between growth factors held equal; or estimated `"free"`ly
#'   in each class. `"variances"` sits between the other two, and with a single
#'   random effect it is the same model as `"free"`.
#'
#'   \eqn{\Psi} is estimated without bounds. The likelihood depends on it only
#'   through each class's covariance of the repeated measures,
#'   \eqn{\Sigma_k = \Lambda \Psi_k \Lambda' + \Theta_k}, so the maximum can lie
#'   at a \eqn{\Psi} with a negative variance or a correlation beyond
#'   \eqn{\pm 1} while every \eqn{\Sigma_k} remains positive definite. Such a fit
#'   is reported as estimated, with every parameter counted, and a warning
#'   names the class and the value; its log-likelihood and BIC are valid, but
#'   the value itself is not a variance or a correlation. Under `"equal"` or
#'   `"variances"` it usually means the classes' covariances differ (try
#'   `"free"`); under `"free"`, that a variance is truly zero.
#'   Equality is the better default in practice as well as by convention: it is
#'   what BIC typically selects, and a class-specific \eqn{\Psi} is
#'   where growth mixture models most often produce a negative variance.
#'
#'   It is not free, though, and the cost runs the other way. Simulation work
#'   reported by Lee et al. (2023, p. 651) finds that equality restrictions on
#'   the growth-factor variances and covariances "could result in the
#'   over-extraction of latent classes and biased parameter estimates" — the
#'   within-class heterogeneity the constraint refuses to let differ between
#'   classes has to go somewhere, and an extra class is where it goes. So
#'   `psi = "equal"` buys stability and bounds the likelihood, and it can buy an
#'   extra class that is an artefact of the constraint. Where the number of
#'   classes is itself the finding, fit both and report which was used.
#'
#'   This pulls against the collapsed-variance warning, which fires more often
#'   under `psi = "free"`. That is not a contradiction: they are the two sides
#'   of one trade-off between a model flexible enough to be realistic and one
#'   constrained enough to be estimable.
#' @param residual Whether the residual variances are `"occasion"`-specific (the
#'   default) or `"constant"` across occasions.
#' @param residual_equal Logical. Hold the residual variances equal across
#'   classes (the conventional default).
#'
#'   Under the default priors (`bayes_constants`, see [fit_mixture()]) a
#'   single outcome's covariance over the occasions carries the variance
#'   prior: each class gains `variances / K` pseudo-cases, each occasion
#'   centred on that occasion's own observed variance (the penalty of Chen,
#'   Tan and Zhang, 2008, as on [fit_mixture()]'s continuous items, applied
#'   to the whole covariance the growth factors and residuals imply). It
#'   keeps a class's covariance from collapsing onto its few cases. With
#'   `bayes_constants = list(variances = 0)` the fit is plain ML.
#' @param residual_covariances Residual covariances to estimate: `NULL` (the
#'   default) for none; `"occasion"` for every
#'   pair of outcomes measured at the same occasion; a pair of data columns,
#'   as `c("DEP@T3", "DEP@T4")` or `"DEP@T3 with DEP@T4"`, for one cell, such
#'   as an outcome's residuals at two adjacent occasions; or a list of these.
#'   Columns are named `"<outcome>@<occasion>"`, as `colnames(fit$data)` shows
#'   them. Needs `residual = "occasion"`. The likelihood depends on the
#'   residual covariance only through each class's covariance of the repeated
#'   measures, which the fit keeps positive definite; if the residual
#'   covariance itself is not, a warning says so.
#' @param covariances_equal Logical or `NULL`. Hold the residual covariances
#'   named by `residual_covariances` equal across classes (`TRUE`) or let each
#'   class have its own (`FALSE`). `NULL`, the default, follows
#'   `residual_equal`, so the residual variances and covariances are shared or
#'   class-specific together; set it to share one and not the other.
#' @param time_scores Numeric values of time used in the polynomial, one per
#'   occasion. Defaults to `0, 1, ..., times - 1`, which makes the intercept
#'   growth factor the level at the first occasion. Supply the actual
#'   measurement times when the occasions are unequally spaced.
#' @param layout For wide input with a three-dimensional array or several
#'   columns per occasion, whether columns run `"time_major"` or `"item_major"`.
#' @param id,time For long input, the case and occasion identifiers, given
#'   either as column names or as vectors.
#' @param item For long input, the column holding the outcome.
#' @param time_labels Optional display labels for the occasions.
#' @param predictors Optional predictors of class membership (`c ON x`), passed
#'   to [`fit_mixture()`]'s three-step machinery.
#' @param growth_predictors Optional covariates regressing the growth factors
#'   themselves (`i s ON x`): a vector, matrix or data frame with one row per
#'   case, factors dummy-coded. These enter the measurement model rather than
#'   the structural one, so they are estimated jointly with the trajectories in
#'   a single pass regardless of `n_steps`. They must be complete: a case
#'   missing a covariate has no model-implied mean, and unlike a missing
#'   occasion there is nothing here to integrate it out, so remove or impute
#'   those cases first.
#' @param growth_predictors_equal Logical. Hold the growth-factor regressions
#'   equal across classes (the conventional default). Set `FALSE` to let each class have its
#'   own, which asks whether a covariate matters differently in different
#'   trajectory groups.
#' @param fix Optional data frame of parameters to hold at a given value or
#'   equal to each other, one row per parameter, in the names
#'   [`growth_estimates()`] prints: columns `parameter`, `item`, `class`, and
#'   `value` or `label`.
#'
#'   `"growth_mean"` rows name a growth factor (`item = "linear"`) in a class;
#'   `"residual_variance"` rows name an occasion as printed (`"T3"`, or the
#'   column with several outcomes). Either takes a `value` (fixed there) or
#'   a `label`: rows sharing a label are one parameter, so two rows labelled
#'   `"s"` for classes 1 and 2 give those classes one slope mean, and
#'   residual variances labelled alike are equal across those occasions. A
#'   row with `class` missing (or no `class` column) stands for every class.
#'   While the residual variances are shared by the classes
#'   (`residual_equal = TRUE`) their rows name no class. These rows keep the
#'   classes in the numbering the table gives them rather than ordering them
#'   by size, need `residual = "occasion"` for residual variances, and are not
#'   available with `growth_predictors` or `family = "binomial"`.
#'
#'   `"growth_variance"` and `"growth_covariance"` rows (a growth factor, or
#'   a pair such as `"intercept with linear"`) take a `value` in a class.
#'   Fixing every variance of one class at zero
#'   makes it a class with no variation around its own trajectory beside
#'   classes that have some (a partially constrained growth mixture); a
#'   variance fixed at zero needs its covariances fixed at zero too. Elements
#'   not fixed follow `psi`, so under `"equal"` a free element is shared by the
#'   classes where it is free. Classes are numbered by size after fitting, as
#'   always, and the fixed values move with their class; `fit$growth$fix`
#'   shows where they ended. Fixed values have no standard error, and
#'   [`blrt()`] refuses such a fit.
#' @param second_order `NULL` (the default) for a growth model of the
#'   outcomes themselves, or, with several outcomes measured at the same
#'   occasions, a second-order growth mixture:
#'   * `"curve_of_factors"`: a factor at each occasion, measured by the
#'     outcomes, and the classes' growth in those factors. The first outcome
#'     sets the factor's scale (loading 1, intercept 0); every other
#'     outcome's loading and intercept are the same at every occasion, so the
#'     factor means the same thing at each one. Each occasion factor has its
#'     own residual variance.
#'   * `"factor_of_curves"`: a growth curve for each outcome, and growth
#'     factors the outcomes share. Each outcome's intercept and slope load on
#'     the shared intercept and slope with one loading per outcome (1 for the
#'     first), have their own intercepts (0 for the first outcome) and covary
#'     with each other within the outcome.
#'
#'   The shared growth factors' means differ by class; `psi` says how their
#'   covariance is held across classes (`"variances"` frees only the
#'   variances by class), and `random_effects` which of them vary within a
#'   class (`"none"` gives the latent class growth version). Everything else
#'   is shared by the classes. `residual_covariances` frees residual
#'   covariances between the data's columns as usual. Class predictors work
#'   as for any growth mixture: `predictors` with `n_steps = 1` in one step,
#'   or [add_covariates()] and [add_outcome()] on the fitted model in three.
#'
#'   With `"curve_of_factors"`, `constraints` (passed on through `...`)
#'   regroups single cells: a data frame with one row per cell, columns
#'   `parameter` (`"intercept"`, `"loading"` or `"variance"`, the residual
#'   variance), `item` (a column of the data, such as `"ANX@T1"`), and either
#'   `value` (the cell is fixed there) or `label`. A labelled cell leaves its
#'   default group (its outcome's one intercept or loading, or its column's
#'   own variance) and joins the cells with the same label: one labelled row
#'   frees a single occasion's intercept (partial invariance), three rows
#'   with one label hold three residual variances equal. The rows name no
#'   class, since these parameters are shared by every class; cells that were
#'   regrouped are then reported at every occasion.
#'
#'   With `"factor_of_curves"`, `constraints` takes `"variance"` rows as
#'   above, and `"factor_covariance"` rows naming an outcome (such as
#'   `item = "ANX"`) with `value = 0`: that outcome's own intercept and slope
#'   then covary only through the shared growth factors, the model with no
#'   pairwise covariance among each outcome's growth factors.
#'
#'   Not available yet with
#'   `growth_predictors`, `fix`, `residual_equal = FALSE`,
#'   `residual = "constant"` or `family = "binomial"`. See Hancock, Kuo and
#'   Lawrence (2001) and Wickrama, Lee, O'Neal and Lorenz (2022, ch. 9).
#' @param family Required. Distribution of the outcome given class and random
#'   effects: `"gaussian"` for a continuous outcome, `"binomial"` for a
#'   binary one in `{0, 1}`, modelled on the logit scale (see Details). There
#'   is no default: the outcome's distribution is the model's most
#'   consequential choice.
#'   `residual` and `residual_equal` apply to the continuous outcome only.
#'   With a binary outcome `growth_predictors` shift each case's log-odds
#'   trajectory by \eqn{\Lambda \Gamma_k x_i} and need random effects, and
#'   `fix` can hold a growth-factor variance at zero (with its covariances),
#'   the intercept's variance at any value and its covariances, under
#'   `psi = "equal"` or `"free"`.
#' @param n_quadrature `family = "binomial"` only: the density of the
#'   Gauss-Hermite rule over the random effects. With one random effect it is
#'   the number of nodes. With two or more, the rule is laid along each
#'   class's principal axes of the random effects, and each axis gets
#'   `2 * n_quadrature / 3` nodes per unit of the log-odds standard deviation
#'   it carries (at least `n_quadrature / 10`), scaled down where needed to
#'   keep within `n_quadrature^q` nodes for q random effects. A nearly
#'   singular growth-factor covariance, wide along one axis and narrow along
#'   the other, then gets its nodes where the likelihood needs them. The
#'   default, 30, puts the log-likelihood within about 0.003 of its limit at
#'   growth-factor variances up to 6 on the logit scale, and usually within
#'   0.0005. Every
#'   fit is rescored at `n_quadrature + 10` (`fit$growth$quadrature_check`),
#'   and a warning says so when the two differ by more than 0.01, which
#'   happens when a variance is much wider than that; refit with a larger
#'   `n_quadrature` then.
#' @param ... Further arguments passed to [`fit_mixture()`], such as `outcome`
#'   and its companions, `n_init`, `random_state`, `weights`, `strata` or
#'   `cluster`.
#' @param indicator Old name of `indicators`; still accepted.
#'
#' @return An object of class `c("gmm", "mixture_model")`. In addition to the
#'   usual fields it carries `$growth`, holding the design matrix, time scores,
#'   the per-class growth-factor means, the fitted class trajectories, the
#'   growth-factor covariance of each class, the residual variances and, when
#'   `growth_predictors` were given, `$growth$coefficients`: one
#'   growth-factor-by-covariate matrix per class.
#'
#' @references
#' Bock, R. D., & Aitkin, M. (1981). Marginal maximum likelihood estimation of
#' item parameters: Application of an EM algorithm. *Psychometrika*, *46*(4),
#' 443-459. \doi{10.1007/BF02293801}
#'
#' Muthen, B., & Shedden, K. (1999). Finite mixture modeling with mixture
#' outcomes using the EM algorithm. *Biometrics*, *55*(2), 463-469.
#'
#' Berlin, K. S., Parra, G. R., & Williams, N. A. (2014). An introduction to
#' latent variable mixture modeling (part 2): Longitudinal latent class growth
#' analysis and growth mixture models. *Journal of Pediatric Psychology*,
#' *39*(2), 188-203. \doi{10.1093/jpepsy/jst085}
#'
#' Day, N. E. (1969). Estimating the components of a mixture of normal
#' distributions. *Biometrika*, *56*(3), 463-474.
#'
#' Hancock, G. R., Kuo, W.-L., & Lawrence, F. R. (2001). An illustration of
#' second-order latent growth models. *Structural Equation Modeling*, *8*(3),
#' 470-489. \doi{10.1207/S15328007SEM0803_7}
#'
#' Kiefer, J., & Wolfowitz, J. (1956). Consistency of the maximum likelihood
#' estimator in the presence of infinitely many incidental parameters. *The
#' Annals of Mathematical Statistics*, *27*(4), 887-906.
#'
#' McLachlan, G. J., & Peel, D. (2000). *Finite Mixture Models*. Wiley.
#'
#' Jung, T., & Wickrama, K. A. S. (2008). An introduction to latent class growth
#' analysis and growth mixture modeling. *Social and Personality Psychology
#' Compass*, *2*(1), 302-317. \doi{10.1111/j.1751-9004.2007.00054.x}
#'
#' Lee, T. K., Wickrama, K. A. S., & O'Neal, C. W. (2023). An introduction to
#' growth mixture models (GMM). In *International Encyclopedia of Education*
#' (4th ed., Vol. 14, pp. 646-655). Elsevier.
#' \doi{10.1016/B978-0-12-818630-5.10076-4}
#'
#' Ram, N., & Grimm, K. J. (2009). Growth mixture modeling: A method for
#' identifying differences in longitudinal change among unobserved groups.
#' *International Journal of Behavioral Development*, *33*(6), 565-576.
#' \doi{10.1177/0165025409343765}
#'
#' Wickrama, K. A. S., Lee, T. K., O'Neal, C. W., & Lorenz, F. O. (2022).
#' *Higher-order growth curves and mixture modeling with Mplus: A practical
#' guide* (2nd ed.). Routledge. \doi{10.4324/9781003158769}
#'
#' @seealso [`fit_lcga()`] for the no-random-effects version and
#'   [`fit_rmlca()`] for trajectory classes with no growth curve at all.
#'
#' @examples
#' \donttest{
#' set.seed(1)
#' n <- 400
#' cls <- rbinom(n, 1, 0.5)
#' icept <- ifelse(cls == 1, 3, 1) + rnorm(n, 0, 1)
#' slope <- ifelse(cls == 1, 1.0, 0.2) + rnorm(n, 0, 0.4)
#' y <- outer(icept, rep(1, 4)) + outer(slope, 0:3) + matrix(rnorm(n * 4, 0, 0.7), n, 4)
#' fit <- fit_gmm(y, times = 4, n_classes = 2, family = "gaussian",
#'                n_init = 10, random_state = 1)
#' fit
#' }
#' @export
fit_gmm <- function(indicators,
                    n_classes = 2,
                    times = NULL,
                    degree = 1,
                    random_effects = c("intercept_slope", "intercept", "none",
                                       "all"),
                    psi = c("equal", "variances", "free"),
                    residual = c("occasion", "constant"),
                    residual_equal = TRUE,
                    residual_covariances = NULL,
                    covariances_equal = NULL,
                    time_scores = NULL,
                    layout = c("time_major", "item_major"),
                    id = NULL, time = NULL, item = NULL,
                    time_labels = NULL,
                    predictors = NULL,
                    growth_predictors = NULL,
                    growth_predictors_equal = TRUE,
                    fix = NULL,
                    second_order = NULL,
                    family = c("gaussian", "binomial"),
                    n_quadrature = 30,
                    ...,
                    indicator = NULL) {
  indicator <- .arg_alias(indicators, indicator, !missing(indicators),
                          "indicators", "indicator")

  growth_predictors_expr <- substitute(growth_predictors)
  .refuse_wrapper_dots("fit_gmm", names(match.call(expand.dots = FALSE)$...))
  .warn_unknown_wrapper_dots("fit_gmm", names(match.call(expand.dots = FALSE)$...),
                             names(formals(sys.function())))
  residual_given <-!missing(residual) || !missing(residual_equal) ||
    !is.null(residual_covariances) || !is.null(covariances_equal)
  # As in fit_lcga(): the outcome's distribution is never assumed.
  if (missing(family))
    stop(paste0("`family` is required: \"gaussian\" (continuous outcome) or ",
                "\"binomial\" (0/1 outcome)."), call. = FALSE)
  family         <- match.arg(family)
  # A character vector naming growth factors picks the random ones directly;
  # a single keyword picks them by position, for every outcome alike.
  random_named   <- !missing(random_effects) && is.character(random_effects) &&
    !(length(random_effects) == 1L &&
        random_effects %in% c("intercept_slope", "intercept", "none", "all"))
  if (!random_named) random_effects <- match.arg(random_effects)
  psi            <- match.arg(psi)
  residual       <- match.arg(residual)
  layout         <- match.arg(layout)

  prep <- .prepare_longitudinal(indicator, times = times, items = item,
                                layout = layout, id = id, time = time,
                                time_labels = time_labels)

  J  <- prep$n_items
  Tn <- prep$n_times
  if (is.null(time_scores)) time_scores <- seq.int(0L, Tn - 1L)
  if (length(time_scores) != Tn)
    stop(sprintf("`time_scores` must have one value per occasion (%d given, %d needed).",
                 length(time_scores), Tn), call. = FALSE)

  degree <- as.integer(degree)
  if (is.na(degree) || degree < 0L)
    stop("`degree` must be a non-negative integer.", call. = FALSE)
  if (degree + 1L >= Tn)
    stop(sprintf(
      paste0("A degree-%d trajectory needs at least %d occasions but %d were ",
             "given. With degree + 1 = %d coefficients per class the curve ",
             "would reproduce the occasion means exactly."),
      degree, degree + 2L, Tn, degree + 1L), call. = FALSE)

  if (!is.null(covariances_equal) &&
      (!is.logical(covariances_equal) || length(covariances_equal) != 1L ||
       is.na(covariances_equal)))
    stop("`covariances_equal` must be TRUE, FALSE or NULL.", call. = FALSE)
  if (!is.null(second_order)) {
    if (!is.null(covariances_equal))
      stop("`covariances_equal` is not available with `second_order`.",
           call. = FALSE)
    if (identical(family, "binomial"))
      stop(paste0("`second_order` is available for family = \"gaussian\" ",
                  "only."), call. = FALSE)
    .lcga_check_outcome(prep$X, "gaussian")
    if (!is.null(predictors))
      predictors <- .as_named_covariates(predictors, substitute(predictors),
                                         "predictor")
    fit <- .fit_gmm_second_order(prep, second_order, n_classes, degree,
                                 time_scores, random_effects, random_named,
                                 psi, residual, residual_equal,
                                 residual_covariances, predictors,
                                 growth_predictors, fix, ...)
    fit$call <- match.call()
    return(fit)
  }

  if (identical(family, "binomial")) {
    if (.gmm_fix_has_cells(fix))
      stop(paste0("`fix` holds growth_mean or residual_variance rows, which are ",
                  "available for family = \"gaussian\" only; a binary outcome ",
                  "takes growth_variance and growth_covariance rows."),
           call. = FALSE)
    if (residual_given)
      stop(paste0("A binary outcome has no residual variance to specify: on ",
                  "the logit scale it is fixed by the distribution. Drop ",
                  "`residual` and `residual_equal`."), call. = FALSE)
    if (J != 1L || random_named)
      stop(paste0("A binary growth mixture model takes one repeated outcome ",
                  "and a `random_effects` keyword; several outcomes are ",
                  "available for family = \"gaussian\" only."), call. = FALSE)
    # With no random effects a binary growth mixture model is the binary
    # latent class growth model, so it is fitted as one: both doors return
    # the same fit.
    if (identical(random_effects, "none")) {
      if (!is.null(growth_predictors) || !is.null(fix))
        stop(paste0("`growth_predictors` and `fix` with a binary outcome need ",
                    "random effects: random_effects = \"none\" has no growth-",
                    "factor variances to fix, and regressions of its growth ",
                    "factors are not available yet."), call. = FALSE)
      mc <- match.call()
      mc[[1L]] <- fit_lcga
      mc$random_effects <- NULL
      mc$psi <- NULL
      mc$n_quadrature <- NULL
      fit <- eval(mc, parent.frame())
      fit$call <- match.call()
      return(fit)
    }
    fit <- .fit_gmm_binary(prep, n_classes, degree, random_effects, psi,
                           time_scores, n_quadrature,
                           if (is.null(predictors)) NULL else
                             .as_named_covariates(predictors,
                                                  substitute(predictors),
                                                  "predictor"),
                           growth_covariates = .gmm_growth_covariates(
                             growth_predictors, growth_predictors_expr, prep$X,
                             .gmm_distal_retained(list(...), prep$X)),
                           growth_covariates_equal = growth_predictors_equal,
                           fix = fix, ...)
    fit$call <- match.call()
    return(fit)
  }

  .lcga_check_outcome(prep$X, "gaussian")

  poly   <- .lcga_design(time_scores, degree)
  design <- .gmm_design(poly, prep$item_names, J)
  r_cols <- .gmm_random_cols(random_effects, random_named, poly, design, J)
  pairs  <- .gmm_residual_pairs(residual_covariances, colnames(prep$X),
                                prep$item_names, prep$time_labels)
  if (!is.null(covariances_equal) && is.null(pairs))
    stop(paste0("`covariances_equal` says how the residual covariances are ",
                "shared, so it needs `residual_covariances`."), call. = FALSE)
  if (!is.null(pairs) && identical(residual, "constant"))
    stop(paste0("Residual covariances need a residual variance per occasion: ",
                "use residual = \"occasion\"."), call. = FALSE)
  q <- length(r_cols)
  .gmm_check_identified(Tn * J, q, identical(residual, "constant"),
                        NROW(pairs))
  # `constraints`, the table's name on fit_mixture(), is `fix`'s other name.
  cons_dots <- list(...)$constraints
  if (!is.null(cons_dots)) {
    if (!is.null(fix))
      stop(paste0("Give every fixed value and equality as a row of `fix`; ",
                  "`constraints` is its other name, so use one of them."),
           call. = FALSE)
    fix <- cons_dots
  }
  sf <- .gmm_split_fix(fix, colnames(design), colnames(prep$X), n_classes,
                       residual_equal, residual,
                       if (J == 1L) prep$time_labels)
  psi_fixed <- .gmm_psi_fixed(sf$psi, colnames(design)[r_cols], n_classes)
  if (!is.null(sf$cons) && !is.null(growth_predictors))
    stop(paste0("`fix` rows on growth means or residual variances are not ",
                "available with `growth_predictors` yet."), call. = FALSE)

  if (!is.null(predictors))
    predictors <- .as_named_covariates(predictors, substitute(predictors),
                                       "predictor")

  gx <- .gmm_growth_covariates(growth_predictors, growth_predictors_expr,
                               prep$X, .gmm_distal_retained(list(...), prep$X))

  # `...` without `constraints`, which reaches fit_mixture() as the table.
  fit_mixture_cons <- function(..., constraints = NULL)
    fit_mixture(..., constraints = sf$cons)
  fit <- fit_mixture_cons(
    indicators              = prep$X,
    n_classes               = n_classes,
    measurement             = "structured_normal",
    predictors              = predictors,
    design                  = design,
    random_effects          = if (random_named || J > 1L) r_cols else
                                random_effects,
    psi                     = psi,
    residual                = residual,
    residual_equal          = residual_equal,
    growth_covariates       = gx,
    growth_covariates_equal = growth_predictors_equal,
    psi_fixed               = psi_fixed,
    theta_pairs             = pairs,
    theta_cov_equal         = covariances_equal,
    # The variance prior of one outcome: variances / K pseudo-cases per class
    # on the class's whole covariance over the occasions, centred on each
    # occasion's own variance (.sn_theta_prior()).
    theta_prior             = J == 1L && is.null(pairs),
    ...
  )

  mm <- fit$mm
  fit$growth <- list(
    model             = "gmm",
    family            = "gaussian",
    degree            = degree,
    random_effects    = if (random_named || J > 1L) r_cols else
                          random_effects,
    time_scores       = time_scores,
    time_labels       = prep$time_labels,
    n_items           = J,
    items             = if (J > 1L) prep$item_names,
    columns           = if (J > 1L) colnames(prep$X),
    design            = design,
    factor_names      = colnames(design),
    means             = mm$parameters$alpha,
    coefficients      = if (is.null(gx)) NULL else
      .gmm_name_coefficients(mm, colnames(gx)),
    covariate_names   = colnames(gx),
    covariate_equal   = isTRUE(mm$gamma_equal),
    covariate_means   = if (is.null(gx)) NULL else colMeans(mm$xmat),
    fitted            = .sn_fitted(mm),
    psi               = mm$parameters$psi[seq_len(if (mm$psi_equal) 1L else
                                                    n_classes)],
    psi_equal         = mm$psi_equal,
    psi_type          = .sn_psi_type(mm),
    residual_variance = mm$parameters$theta,
    residual_equal    = mm$theta_equal,
    residual_constant = mm$theta_shared_occasions,
    residual_pairs    = pairs,
    residual_covariance = .gmm_residual_cov_table(mm, colnames(prep$X)),
    random_names      = colnames(design)[mm$r_cols],
    fix               = .gmm_fix_table(mm),
    wave_missing      = prep$wave_missing
  )
  bd <- .gmm_boundary(mm, fit$data, fit$sample_weights, post = exp(fit$log_resp))
  # A spike (no real maximum) is a collapse; growth factors with no variance
  # left over healthy residual variances are a real maximum, the latent class
  # growth model one variance heavier, and only a note (user, 2026-11-23).
  ok <- attr(bd, "bounded") %||% rep(FALSE, length(bd))
  fit$growth$boundary <- as.character(bd)[!ok]
  fit$growth$psi_zero <- as.character(bd)[ok]
  if (length(fit$growth$boundary))
    warning(.gmm_boundary_message(fit$growth$boundary, mm,
                                  isTRUE(fit$metrics$all_degenerate)),
            call. = FALSE)
  else if (length(fit$growth$psi_zero))
    warning(.gmm_psi_zero_message(fit$growth$psi_zero), call. = FALSE)
  fit$growth$inadmissible <- .gmm_inadmissible(mm)
  if (length(fit$growth$inadmissible))
    warning(.gmm_inadmissible_message(fit$growth$inadmissible, mm),
            call. = FALSE)
  neg <- .gmm_theta_negative(mm, colnames(prep$X))
  if (length(neg$cols))
    warning(.sn_theta_negative_message(neg$cols, neg$values, growth = TRUE),
            call. = FALSE)
  fit$growth$theta_inadmissible <- .gmm_theta_inadmissible(mm)
  if (length(fit$growth$theta_inadmissible))
    warning(.gmm_theta_inadmissible_message(fit$growth$theta_inadmissible),
            call. = FALSE)

  # Issued here rather than in fit_mixture(), which returned before the boundary
  # flag above existed: the two warnings give opposite advice about n_init, so
  # the one that reads the flag has to run after it is set.
  .check_replication(fit)

  class(fit) <- c("gmm", class(fit))
  fit$call <- match.call()
  fit
}

# `fix` as one matrix of fixed values per class (NA where free), or NULL.
#
# The rows are rows of the parameter table measurement_estimates() prints --
# `parameter`, `item`, `class` -- with the value to hold, so a user writes a
# fixed value in the same words the fit reports it in. Only the growth-factor
# variances and covariances can be fixed. A variance fixed at zero makes the
# factor non-random in that class, and a covariance with something that does
# not vary is zero by definition, so a free covariance on it is refused rather
# than estimated as a parameter the likelihood cannot see.
.gmm_psi_fixed <- function(fix, names, n_classes) {
  if (is.null(fix)) return(NULL)
  if (!is.data.frame(fix) ||
      !all(c("parameter", "item", "class", "value") %in% names(fix)))
    stop(paste0("`fix` must be a data frame with columns `parameter`, `item`, ",
                "`class` and `value`, one row per fixed value, named as ",
                "measurement_estimates() names them."), call. = FALSE)
  if (!nrow(fix)) return(NULL)
  if (length(n_classes) != 1L)
    stop("`fix` names classes, so it needs a single `n_classes`.", call. = FALSE)
  if (!length(names))
    stop(paste0("`fix` can only fix growth-factor variances and covariances, ",
                "and with random_effects = \"none\" there are none."),
         call. = FALSE)
  K <- as.integer(n_classes); q <- length(names)
  par <- as.character(fix$parameter); item <- as.character(fix$item)
  cls <- fix$class; val <- fix$value
  bad <- setdiff(unique(par), c("growth_variance", "growth_covariance"))
  if (length(bad))
    stop(sprintf(paste0("`fix` holds growth_mean, growth_variance, ",
                        "growth_covariance and residual_variance rows; got %s."),
                 paste(sQuote(bad, FALSE), collapse = ", ")), call. = FALSE)
  if (!is.numeric(cls) || anyNA(cls) || any(cls != round(cls)) ||
      any(cls < 1 | cls > K))
    stop(sprintf("`fix$class` must be class numbers between 1 and %d.", K),
         call. = FALSE)
  if (!is.numeric(val) || any(!is.finite(val)))
    stop("`fix$value` must be finite numbers.", call. = FALSE)

  out <- rep(list(matrix(NA_real_, q, q)), K)
  for (r in seq_len(nrow(fix))) {
    if (par[r] == "growth_variance") {
      i <- j <- match(item[r], names)
      if (is.na(i))
        stop(sprintf(paste0("`fix` names a variance of %s, which is not a ",
                            "random growth factor here (%s)."),
                     sQuote(item[r], FALSE), paste(names, collapse = ", ")),
             call. = FALSE)
      if (val[r] < 0)
        stop(sprintf("A fixed variance cannot be negative (%s in class %d).",
                     item[r], cls[r]), call. = FALSE)
    } else {
      ab <- trimws(strsplit(item[r], " with ", fixed = TRUE)[[1L]])
      ij <- match(ab, names)
      if (length(ab) != 2L || anyNA(ij) || ij[1L] == ij[2L])
        stop(sprintf(paste0("`fix` names a covariance %s; write it as ",
                            "\"<factor> with <factor>\" using %s."),
                     sQuote(item[r], FALSE), paste(names, collapse = ", ")),
             call. = FALSE)
      i <- ij[1L]; j <- ij[2L]
    }
    k <- cls[r]
    if (!is.na(out[[k]][i, j]))
      stop(sprintf("`fix` holds %s in class %d twice.", item[r], k),
           call. = FALSE)
    out[[k]][i, j] <- out[[k]][j, i] <- val[r]
  }
  for (k in seq_len(K)) for (i in seq_len(q)) {
    if (!isTRUE(out[[k]][i, i] == 0)) next
    open <- setdiff(which(is.na(out[[k]][i, ]) | out[[k]][i, ] != 0), i)
    if (length(open))
      stop(sprintf(paste0("The %s variance is fixed at zero in class %d, so ",
                          "its covariance with %s must be fixed at zero too ",
                          "(add a growth_covariance row with value 0)."),
                   names[i], k, paste(names[open], collapse = " and ")),
           call. = FALSE)
  }
  out
}

# Whether `fix` has rows the constraint table carries (growth means, residual
# variances) rather than Psi's own fixed values.
.gmm_fix_has_cells <- function(fix)
  is.data.frame(fix) && "parameter" %in% names(fix) &&
  any(as.character(fix$parameter) %in% c("growth_mean", "residual_variance"))

# Split `fix` in two. Growth-factor variances and covariances stay rows for
# .gmm_psi_fixed(). Growth means and residual variances become the table the
# structured-normal emission reads (R/constraints.R, R/sn_constraints.R):
# parameter "mean" naming a growth factor, "variance" naming a column of the
# data. A row with a `value` fixes the cell; rows sharing a `label` are held
# equal, across classes (a slope shared by two classes) or across occasions
# (a residual variance the same at several). A row with no `class` stands
# for every class. Residual variances held equal across the classes
# (`residual_equal = TRUE`) are one parameter per occasion, so their rows
# name no class.
.gmm_split_fix <- function(fix, factor_names, columns, n_classes,
                           residual_equal, residual, time_labels = NULL) {
  if (!.gmm_fix_has_cells(fix)) return(list(psi = fix, cons = NULL))
  if (length(n_classes) != 1L)
    stop("`fix` names classes, so it needs a single `n_classes`.", call. = FALSE)
  K <- as.integer(n_classes)
  par  <- as.character(fix$parameter)
  cell <- par %in% c("growth_mean", "residual_variance")
  rows <- fix[cell, , drop = FALSE]
  n <- nrow(rows)
  col <- function(nm, default) if (nm %in% names(rows)) rows[[nm]] else rep(default, n)
  if (!"item" %in% names(rows))
    stop("`fix` needs an `item` column: the growth factor or the data column.",
         call. = FALSE)
  value <- suppressWarnings(as.numeric(col("value", NA_real_)))
  label <- as.character(col("label", NA_character_))
  label[!is.na(label) & !nzchar(label)] <- NA_character_
  cls   <- col("class", NA_integer_)
  rv    <- par[cell] == "residual_variance"
  # A residual variance is named as growth_estimates() prints it: the time
  # label with one outcome, the column with several.
  item  <- as.character(rows$item)
  if (any(rv) && !is.null(time_labels)) {
    at <- match(item, time_labels)
    item[rv & !is.na(at)] <- columns[at[rv & !is.na(at)]]
  }
  if (any(is.na(value) == is.na(label)))
    stop(paste0("Each growth_mean or residual_variance row of `fix` takes a ",
                "`value` (to fix it) or a `label` (to hold it equal to the ",
                "rows with that label), not both."), call. = FALSE)
  if (any(rv) && identical(residual, "constant"))
    stop(paste0("With residual = \"constant\" there is one residual variance ",
                "for every occasion; fix or tie it per occasion with ",
                "residual = \"occasion\"."), call. = FALSE)
  if (any(rv & !is.na(cls)) && isTRUE(residual_equal))
    stop(paste0("The residual variances are shared by the classes ",
                "(`residual_equal = TRUE`), so a residual_variance row names no ",
                "class: leave `class` NA, or set residual_equal = FALSE."),
         call. = FALSE)
  ok <- is.na(cls) | (suppressWarnings(as.numeric(cls)) %in% seq_len(K))
  if (!all(ok))
    stop(sprintf("`fix$class` must be class numbers between 1 and %d, or NA for every class.",
                 K), call. = FALSE)
  each <- ifelse(is.na(cls), K, 1L)
  idx  <- rep(seq_len(n), each)
  cl   <- unlist(lapply(seq_len(n), function(i)
    if (is.na(cls[i])) seq_len(K) else as.integer(cls[i])))
  cn <- data.frame(parameter = ifelse(rv, "variance", "mean")[idx],
                   item = item[idx], class = cl,
                   value = value[idx], label = label[idx],
                   stringsAsFactors = FALSE)
  attr(cn, "growth_factors") <- factor_names
  psi <- if (any(!cell)) fix[!cell, , drop = FALSE]
  list(psi = psi, cons = cn)
}

# The fixed values of a fitted state, as `fix` rows under the classes' final
# (size-sorted) numbers; NULL when nothing is fixed.
.gmm_fix_table <- function(mm) {
  if (is.null(mm$psi_fixed)) return(NULL)
  nm <- colnames(mm$design)[mm$r_cols]
  rows <- list()
  for (k in seq_along(mm$psi_fixed)) {
    F <- mm$psi_fixed[[k]]
    for (j in seq_len(ncol(F))) for (i in j:nrow(F)) if (!is.na(F[i, j]))
      rows[[length(rows) + 1L]] <- data.frame(
        parameter = if (i == j) "growth_variance" else "growth_covariance",
        item = if (i == j) nm[i] else paste(nm[j], "with", nm[i]),
        class = k, value = F[i, j], stringsAsFactors = FALSE)
  }
  do.call(rbind, rows)
}

# Variance parameters that have collapsed relative to the data, not merely to
# the numerical floor.
#
# A growth mixture model whose covariance structure the data do not support does
# not fail; it produces a variance that wants to be negative. An unconstrained
# optimiser would let it go negative. This package floors instead, which keeps the
# likelihood a likelihood, but a floored estimate is the same diagnosis and
# would otherwise be reported as though it were an ordinary small variance.
#
# Two kinds of line. A class sitting on one value of an occasion its own
# dispersion governs is the unbounded-likelihood spike, judged by the package's
# one definition of a collapsed fit (.one_score_cells(), R/one_score.R) -- the
# same test the search uses to set such a start aside, so a fit carries one only
# when every start ended on one. A residual variance pinned at the estimation
# floor is a constraint binding, not a spike: the optimum wants it negative
# (an estimator without the floor lets it go there), and the fit is reported
# at the floor. Both make this fit's BIC incomparable, and both are named.
#
# For Psi the share is taken on the random effects' *contribution to the
# implied variance of the outcome*, max_t diag(Lambda_r Psi_k Lambda_r')_t /
# s2_t, not on Psi's own entries. Psi's entries are on the growth factors'
# scale, which for a slope is the outcome's scale divided by time squared, so a
# bare comparison would flag every slope variance ever estimated. The
# eigenvalue *ratio* is not usable either: it is 0.004 on a collapsed Psi and
# 0.004 on a healthy one.
#
# The share is taken over the whole of Psi_k, per class, rather than per growth
# factor. A slope variance going to zero under a healthy intercept variance is
# not a degeneracy: it is the random_effects = "intercept" model, which this
# package offers and which is a reportable finding. What is reported is the
# whole of Psi_k going to zero -- that class is an LCGA class.
.gmm_boundary <- function(mm, X = NULL, weights = NULL, threshold = 0.01,
                          post = NULL) {
  msg <- character(0)
  # per finding: is the likelihood bounded there (a real maximum on the edge
  # of the parameter space) rather than a spike?
  bounded <- logical(0)

  s2 <- .gmm_marginal(mm, X, weights)
  Tn <- nrow(mm$design)

  hits <- if (is.null(s2) || is.null(post)) NULL else
    tryCatch(.one_score_cells(mm, X, post, weights), error = function(e) NULL)
  if (!is.null(hits)) for (i in seq_len(nrow(hits))) {
    msg <- c(msg, sprintf(
      "class %d sits on a single value at occasion %d (%.0f%% of the class at %s)",
      hits$class[i], hits$col[i], 100 * hits$share[i], format(hits$value[i])))
    bounded <- c(bounded, FALSE)
  }

  theta      <- mm$parameters$theta
  theta_rows <- if (isTRUE(mm$theta_equal)) 1L else nrow(theta)
  shared_t <- isTRUE(mm$theta_shared_occasions)
  occasions <- if (shared_t) 1L else seq_len(Tn)
  for (k in seq_len(theta_rows)) {
    for (t in occasions) {
      v <- theta[k, t]
      # A fit whose residual variances may cross zero is not held at a floor.
      if (v > .sn_theta_floor * 10 || isTRUE(mm$theta_nat)) next
      where <- paste0(
        if (theta_rows == 1L) "" else sprintf("in class %d ", k),
        if (shared_t) "(constant over occasions)" else sprintf("at occasion %d", t))
      msg <- c(msg, sprintf("residual variance %s at the estimation floor (%.3g)",
                            where, v))
      bounded <- c(bounded, FALSE)
    }
  }

  if (length(mm$r_cols)) {
    psi_rows <- if (isTRUE(mm$psi_equal)) 1L else length(mm$parameters$psi)
    act <- if (is.null(mm$psi_fixed)) NULL else .sn_psi_slots(mm)$active
    for (k in seq_len(psi_rows)) {
      P <- mm$parameters$psi[[k]]
      if (is.null(P) || !length(P)) next
      Lr <- mm$design[, mm$r_cols, drop = FALSE]
      # A variance the user fixed at zero is a choice, not a collapse: only the
      # factors still random in the class are judged, and a class with none
      # left is the LCGA class it was asked to be.
      if (!is.null(act)) {
        if (!length(act[[k]])) next
        P  <- P[act[[k]], act[[k]], drop = FALSE]
        Lr <- Lr[, act[[k]], drop = FALSE]
      }
      # A Psi outside the cone is a valid likelihood maximum, reported by
      # .gmm_inadmissible() instead; this warning's "BIC is inflated" is wrong
      # for it.
      if (.gmm_psi_outside(P)) next
      implied  <- diag(Lr %*% P %*% t(Lr))
      singular <- min(eigen(P, symmetric = TRUE, only.values = TRUE)$values) <=
        1e-7
      share <- if (is.null(s2)) NA_real_ else max(implied / s2)
      if (!singular && !(is.finite(share) && share < threshold)) next
      where <- if (psi_rows == 1L) "the growth factors"
               else sprintf("the growth factors in class %d", k)
      detail <- if (is.finite(share))
        sprintf(" (at most %s of the outcome's variance)", .gmm_pct(share))
      else ""
      msg <- c(msg, sprintf("no within-class variation left in %s%s", where, detail))
      bounded <- c(bounded, .gmm_psi_zero_bounded(
        mm, if (psi_rows == 1L) seq_along(mm$parameters$psi) else k, s2, threshold))
    }
  }
  attr(msg, "bounded") <- bounded
  msg
}

# Whether growth factors with no variance left leave the likelihood bounded:
# the class's covariance of the outcomes, Lambda Psi Lambda' + Theta, keeps
# at least `threshold` of the outcomes' variance in every direction, so the
# residual variances hold it away from singular. Then the fit is a real
# maximum on the edge of the parameter space -- the latent class growth
# model with the same classes, one variance heavier -- and its BIC compares
# as usual. When the covariance itself is closing (a residual variance
# shrinking with the growth factors') the likelihood spikes, and the finding
# stays a collapse. Without the data's variances there is nothing to judge
# against, and the finding stays a collapse too.
.gmm_psi_zero_bounded <- function(mm, classes, s2, threshold) {
  if (is.null(s2)) return(FALSE)
  d <- 1 / sqrt(s2)
  ok <- vapply(classes, function(k) {
    S <- tryCatch({
      P  <- mm$parameters$psi[[min(k, length(mm$parameters$psi))]]
      Lr <- mm$design[, mm$r_cols, drop = FALSE]
      .sn_theta_matrix(mm, min(k, nrow(mm$parameters$theta))) + Lr %*% P %*% t(Lr)
    }, error = function(e) NULL)
    if (is.null(S) || any(!is.finite(S)) || nrow(S) != length(d)) return(FALSE)
    min(eigen(S * outer(d, d), symmetric = TRUE, only.values = TRUE)$values) >=
      threshold
  }, NA)
  all(ok)
}

# Observed variance of each occasion, or NULL when the data are not available.
#
# Wrapped rather than inlined because a caller that hands over a matrix of the
# wrong width -- a mis-shaped fit, or an internal call made before the data are
# resolved -- should fall back to the floor tests rather than compare a variance
# with an unrelated column's.
.gmm_marginal <- function(mm, X, weights = NULL) {
  if (is.null(X) || !is.matrix(X) || ncol(X) != nrow(mm$design)) return(NULL)
  if (!is.null(weights) && length(weights) != nrow(X)) weights <- NULL
  s2 <- .marginal_var(X, weights)
  if (any(!is.finite(s2)) || any(s2 <= 0)) return(NULL)
  s2
}

# A ratio as a percentage, at a precision that survives three orders of
# magnitude: "0.08%" says what "0%" would hide.
.gmm_pct <- function(ratio) {
  pct <- 100 * ratio
  sprintf("%s%%", format(signif(pct, 2), scientific = FALSE, trim = TRUE))
}

# The warning text. Two things it must do that naming the parameter does not.
#
# It must say that BIC cannot be compared across a degenerate fit and a clean
# one, because a collapsed variance *wins* on BIC -- on the reference data the
# degenerate solution beat every admissible model in the set by 40 points -- so
# a user following ordinary model-selection practice is led straight to it.
#
# And it must say that raising n_init is the wrong response. This is not a
# convergence failure: on that same fit the spike was found by 1 start in 50 and
# the clean solution by 21 in 30, so more starts means more chances to find the
# spike. `.check_gaussian_degeneracy()` already says this for the latent profile
# case, for the same reason, and the two warnings are meant to read as one
# family.
#
# The remedies are named in order of how much structure they impose, and only
# when they are not already in force -- advice a user has already taken reads as
# noise and buries the advice they have not.
#
# `all_degenerate` is the one case where more starts is the right advice: the
# search sets a start that ends on a singular class covariance aside
# (fit_em()), so a fit reaches this message with such a point only when every
# start ended on one, and a larger search can turn up an admissible solution.
.gmm_boundary_message <- function(lines, mm = NULL, all_degenerate = FALSE) {
  fixes <- character(0)
  if (is.null(mm) || !isTRUE(mm$psi_equal)) fixes <- c(fixes, "psi = \"equal\"")
  if (is.null(mm) || !isTRUE(mm$theta_equal))
    fixes <- c(fixes, "residual_equal = TRUE")
  fixes <- c(fixes, "fewer classes")
  paste0(.warn_list(lines, 1L, "fit$growth$boundary", cap = TRUE), ". ",
         "Its variances are not interpretable and its BIC is not comparable. ",
         if (all_degenerate)
           "Every start ended this way: try more starts (n_init). Other ways out: "
         else "More starts will not help. Ways out: ",
         paste(fixes, collapse = ", "), ". See ?variance_warnings.")
}

# Growth factors with no variance left over healthy residual variances: the
# fit is the latent class growth model on the edge of this one, a real
# maximum whose BIC compares as usual. Says so, names the model to fit
# instead, and keeps the "not estimates" caution short.
.gmm_psi_zero_message <- function(lines) {
  paste0(.warn_list(lines, 1L, "fit$growth$psi_zero", cap = TRUE), ". ",
         "So the fit is the latent class growth model and its BIC compares ",
         "as usual (the zero variances are not estimates); ",
         "random_effects = \"none\" fits it directly. See ?variance_warnings.")
}

# The first `show` entries of a warning's list of findings, and how many more
# there are and where the whole list is kept. A warning names what happened and
# the remedy in a few hundred characters (R cuts any condition message at
# getOption("warning.length"), 1000 bytes by default, and RStudio shows the cut
# text), so a long list is shortened here rather than allowed to push the
# remedy past the cut; ?variance_warnings carries the explanation.
.warn_list <- function(x, show, where, cap = FALSE) {
  x <- as.character(x)
  # A long finding is cut at a word, never inside one, and says it was cut.
  long <- nchar(x) > 140L
  x[long] <- paste0(sub("\\s+\\S*$", "", substr(x[long], 1L, 137L)), "...")
  out <- paste(utils::head(x, show), collapse = "; ")
  if (length(x) > show)
    out <- sprintf("%s (and %d more in %s)", out, length(x) - show, where)
  if (cap) paste0(toupper(substr(out, 1L, 1L)), substr(out, 2L, nchar(out)))
  else out
}

#' Warnings about variances in growth and factor mixture models
#'
#' @description
#' The warnings [`fit_gmm()`] and factor mixture fits give about variances are
#' kept short, so that the console never cuts them off. This page is the long
#' form: what each one means, why it happens and what to do about it.
#'
#' @section A class has collapsed:
#' The likelihood of a mixture of normal distributions has no upper bound: a
#' class that shrinks onto a few cases with the same score (a scale's floor, a
#' pile of tied answers) can make its own variance as small as it likes, and
#' its likelihood grows without limit as it does. Such a solution scores better
#' than any meaningful one while describing a handful of near-identical cases
#' rather than a subgroup. The warning names the class and where it sits
#' ("sits on a single value of ...", or "is closing along ...", the direction
#' in the data along which its spread is vanishing). Its variances and their
#' standard errors are not valid, and its BIC must not be compared with a
#' clean fit's, since the spike inflates it.
#'
#' The search sets aside any start that ends this way, so a fit reports a
#' collapsed class only when every start collapsed, or when the collapse is the
#' maximum itself. In the first case more starts (`n_init`) can find an
#' admissible solution; in the second they cannot, and the remedies are the
#' constraints that keep a class from shrinking alone: one growth-factor
#' covariance for all classes (`psi = "equal"`), residual variances held equal
#' across classes (`residual_equal = TRUE`), fewer random effects, or fewer
#' classes.
#'
#' @section Growth factors with no variance left:
#' A class whose growth factors have no variation left, while its residual
#' variances stay healthy, has not collapsed: its likelihood is bounded, and
#' the fit is a real maximum on the edge of the model, the latent class growth
#' model with the same classes (one variance heavier). Its BIC compares with
#' other fits as usual, so it stays a candidate for the best number of classes
#' in [`compare_longitudinal()`] and the other sweeps. The warning names the
#' growth factors and how little of the outcome's variance they still carry;
#' the zero variances themselves are not estimates. `random_effects = "none"`
#' (or [`fit_lcga()`]) fits that model directly. Only when the class's whole
#' covariance closes too (a residual variance shrinking with the growth
#' factors') is the finding a collapse, as above.
#'
#' @section A residual variance below zero:
#' The likelihood needs only each class's covariance of the outcomes to be
#' positive definite, not each piece it is built from, so a residual variance
#' may be estimated below zero while the fit stays a valid maximum. A variance
#' below zero has no reading as a variance, though; it usually means the
#' outcome is measured with almost no error beyond what the model explains.
#' Two common remedies, each a row of `fix`: fix it at zero
#' (`parameter = "residual_variance"`, the occasion as `item`, `value = 0`),
#' or hold it equal to the same outcome's residual variance at other
#' occasions by giving those rows a shared `label`. Compare the result on BIC.
#'
#' @section A growth-factor covariance outside its range:
#' The same holds for the growth factors: the likelihood depends on their
#' covariance only through each class's covariance of the outcomes, so a
#' negative variance or a correlation beyond +/-1 can be a valid maximum. The
#' log-likelihood, BIC and the other estimates are reported as estimated, with
#' no bound applied and no parameter dropped from the count; only the
#' impossible value itself should not be read. A negative variance is
#' consistent with one that is truly zero, and the model without that random
#' effect is the matching one; the warning names it. A correlation beyond
#' +/-1 between two factors whose variances are positive says they vary
#' together, so a model with one random effect fewer may fit as well. Under a
#' covariance held equal across classes either can also mean the classes'
#' covariances differ, which `psi = "free"` estimates.
#'
#' @section Binary growth factors at the edge of their range:
#' With `family = "binomial"` the growth-factor covariance is estimated in a
#' form that cannot leave its range, but it can reach the edge: a variance at
#' zero, or two growth factors correlated at exactly +1 or -1. A class there
#' varies along fewer directions than the model gives it. Five or so answers
#' of 0 and 1 say little about how much people differ in their slopes, so this
#' is common and need not mean anything is wrong: it is a valid maximum, and
#' the printout notes it rather than warning. It does mean the class's
#' covariance is held at a boundary, so a smaller model (the variance dropped,
#' `random_effects = "intercept"`, or held at zero in that class with `fix`)
#' may fit as well; compare the two on BIC.
#'
#' @section A residual covariance that is not positive definite:
#' Residual covariances requested through `residual_covariances` can together
#' leave the residual covariance outside the positive definite range while
#' every class's covariance of the outcomes stays inside it. It usually means a
#' residual correlation is close to +/-1 or that a covariance is not needed;
#' compare the fit without it on BIC.
#'
#' @seealso [`fit_gmm()`], [`fit_lcga()`]
#' @name variance_warnings
NULL

# Whether a growth-factor covariance matrix has left the positive semi-definite
# cone by more than rounding. The tolerance is relative to Psi's own scale,
# because a slope variance is small by construction (outcome units per time
# unit squared).
.gmm_psi_outside <- function(P) {
  if (!length(P)) return(FALSE)
  ev <- eigen((P + t(P)) / 2, symmetric = TRUE, only.values = TRUE)$values
  min(ev) < -1e-8 * max(1, abs(ev))
}

# What makes a Psi inadmissible, in words: each negative variance, and each
# correlation beyond +/-1, per class. A Psi can leave the cone with neither
# (three or more factors), in which case the smallest eigenvalue is named.
#
# Such a fit is still a maximum of a genuine likelihood: the model's likelihood
# depends on Psi only through Sigma_k = Lambda Psi_k Lambda' + Theta_k, and
# every Sigma_k is positive definite at it (the fit refuses any step that makes
# one not). That is the case this report exists for, and it is why its message
# differs from the collapsed-variance one: nothing here inflates BIC.
.gmm_inadmissible <- function(mm) {
  if (!length(mm$r_cols)) return(character(0))
  nm   <- colnames(mm$design)[mm$r_cols] %||%
    paste0("factor ", seq_along(mm$r_cols))
  rows <- if (isTRUE(mm$psi_equal)) 1L else length(mm$parameters$psi)
  out  <- character(0)
  for (k in seq_len(rows)) {
    P <- mm$parameters$psi[[k]]
    if (!.gmm_psi_outside(P)) next
    where <- if (rows == 1L) "" else sprintf("in class %d ", k)
    q <- nrow(P); found <- character(0)
    for (j in seq_len(q)) if (P[j, j] < 0)
      found <- c(found, sprintf("%sthe %s variance is %.4g", where, nm[j],
                                P[j, j]))
    for (i in seq_len(q)) for (j in seq_len(q)) if (i < j &&
        P[i, i] > 0 && P[j, j] > 0) {
      r <- P[i, j] / sqrt(P[i, i] * P[j, j])
      if (abs(r) > 1)
        found <- c(found, sprintf("%sthe %s-%s correlation is %.3f", where,
                                  nm[i], nm[j], r))
    }
    if (!length(found))
      found <- sprintf("%sthe growth-factor covariance has a negative eigenvalue (%.4g)",
                       where, min(eigen(P, symmetric = TRUE,
                                        only.values = TRUE)$values))
    out <- c(out, found)
  }
  out
}

# The remedy follows what left the cone and under which Psi form. A negative
# variance is what a variance that is truly zero looks like when it is
# estimated with sampling noise on both sides of zero, and the matching model
# drops that random effect: the message names the random set that is left
# once every factor with a negative variance in any class is dropped (one
# random set serves every class), "none" when nothing is left. That is never
# the model being fitted, which still has them. A correlation beyond +/-1
# with both variances positive is a different reading: the two factors vary
# together, so the data support one direction fewer. Under a Psi held equal
# across classes, or with its covariances held equal, the impossible value
# can instead be the constraint showing: the classes' covariances differ,
# one shared value cannot fit them all, and freeing it by class removes it.
# The remedies are model choices, so the message names them and leaves the
# choice to BIC and to the theory.
.gmm_inadmissible_message <- function(lines, mm) {
  nm <- colnames(mm$design)[mm$r_cols] %||%
    paste0("factor ", seq_along(mm$r_cols))
  neg <- unique(unlist(lapply(mm$parameters$psi, function(P)
    nm[seq_len(nrow(P))][diag(P) < 0])))
  keep <- setdiff(nm, neg)
  re <- if (!length(keep)) "\"none\"" else if (length(keep) == 1L)
    sprintf("\"%s\"", keep) else
    sprintf("c(%s)", paste0("\"", keep, "\"", collapse = ", "))
  fix <- c(
    if (length(neg))
      sprintf("A negative variance reads as zero: try random_effects = %s.", re),
    if (any(grepl("correlation is", lines, fixed = TRUE)))
      paste0("A correlation beyond +/-1 means two factors vary together; ",
             "one random effect fewer may fit as well."),
    if (!identical(.sn_psi_type(mm), "free") && isTRUE(mm$n_components > 1L))
      "Classes may differ in it: try psi = \"free\".")
  if (!length(fix))
    fix <- "The growth factors are nearly collinear; try fewer random effects."
  paste0("The growth-factor covariance is outside its usual range: ",
         .warn_list(lines, 2L, "fit$growth$inadmissible"),
         ". The fit is a valid maximum, but ",
         if (length(lines) == 1L) "this value cannot be read as it stands. "
         else "these values cannot be read as they stand. ",
         paste(fix, collapse = " "), " See ?variance_warnings.")
}

# Repeat the flag in print(). Someone opening a saved fit months later should
# still see that its variances collapsed; the warning at fit time is gone by
# then. `.print_degenerate_note()` (R/gaussian_boundary.R) is the model.
.print_gmm_boundary_note <- function(x) {
  bad <- x$growth$inadmissible
  if (length(bad)) {
    cat("\nNOTE - growth-factor covariance outside its usual range:\n")
    for (line in bad) cat("  ", line, "\n", sep = "")
    if (!length(x$growth$boundary))
      cat("  The fit is a valid likelihood maximum. See ?fit_gmm.\n")
  }
  edge <- x$growth$psi_edge
  if (length(edge)) {
    cat("\nNOTE - growth factors at the edge of their range:\n")
    for (line in edge) cat("  ", line, "\n", sep = "")
    cat("  The fit is a valid maximum; a model without that variation may fit\n")
    cat("  as well (compare on BIC). See ?variance_warnings.\n")
  }
  zero <- x$growth$psi_zero
  if (length(zero)) {
    cat("\nNOTE - growth factors with no variance left:\n")
    for (line in zero) cat("  ", line, "\n", sep = "")
    cat("  The fit is the latent class growth model with the same classes, a valid\n")
    cat("  maximum whose BIC compares as usual (random_effects = \"none\" fits it\n")
    cat("  directly). The zero variances are not estimates. See ?variance_warnings.\n")
  }
  lines <- x$growth$boundary
  if (!length(lines)) return(invisible(NULL))
  cat("\nWARNING - collapsed variance:\n")
  for (line in lines) cat("  ", line, "\n", sep = "")
  cat("  These estimates are not interpretable, and this fit's BIC cannot be\n")
  cat("  compared with a clean one's. See ?fit_gmm for what to do.\n")
  invisible(NULL)
}

# ------------------------------------------------------------------------------
# Observed data on a trajectory plot
# ------------------------------------------------------------------------------

# The signature LCGA/GMM figure is the estimated curves *with the data behind
# them*: without it the reader has no way to tell a class that describes a real
# subgroup from one that has split a single cloud in half. Shared by
# plot.lcga() and plot.gmm() because the two figures differ only in what the
# curve is fitted to.
#
#   "means" draws each class's observed mean at each occasion, over the cases
#           modally assigned to it. The comparison it invites is the right one
#           for a trajectory model: does the fitted curve pass through the
#           observed means of the people the model says belong to that class?
#   "cases" draws individual observed trajectories, thinly and translucently.
#           Honest about within-class spread, which is exactly what a GMM
#           models and an LCGA assumes away, and unreadable above a few hundred
#           cases, hence not the default.
.growth_observed <- function(x, kind) {
  if (identical(kind, "none")) return(NULL)
  Y <- x$data
  if (is.null(Y) || !is.matrix(Y) || ncol(Y) != length(x$growth$time_scores))
    return(NULL)
  list(Y = Y, modal = max.col(exp(x$log_resp)), kind = kind)
}

.growth_draw_observed <- function(obs, time_scores, cols) {
  if (is.null(obs)) return(invisible(NULL))
  if (identical(obs$kind, "cases")) {
    for (k in sort(unique(obs$modal))) {
      Yk <- obs$Y[obs$modal == k, , drop = FALSE]
      graphics::matlines(time_scores, t(Yk), lty = 1, lwd = 0.5,
                         col = grDevices::adjustcolor(cols[k], alpha.f = 0.12))
    }
  } else {
    for (k in sort(unique(obs$modal))) {
      Yk <- obs$Y[obs$modal == k, , drop = FALSE]
      graphics::lines(time_scores, colMeans(Yk, na.rm = TRUE), lty = 3, lwd = 2,
                      col = cols[k])
      graphics::points(time_scores, colMeans(Yk, na.rm = TRUE), pch = 1, cex = 1.2,
                       col = cols[k])
    }
  }
  invisible(NULL)
}

# Range that has to fit in the panel: the fitted curves, plus whatever of the
# observed data is being drawn on top of them.
.growth_observed_range <- function(obs) {
  if (is.null(obs)) return(NULL)
  if (identical(obs$kind, "cases")) return(range(obs$Y, na.rm = TRUE))
  means <- vapply(sort(unique(obs$modal)),
                  function(k) range(colMeans(obs$Y[obs$modal == k, , drop = FALSE],
                                             na.rm = TRUE)),
                  numeric(2))
  range(means, na.rm = TRUE)
}

#' Trajectory Plot for a Growth Mixture Model
#'
#' @description
#' Draws the estimated mean trajectory of each class, with the observed data of
#' the cases assigned to it behind the curves.
#'
#' @param x An object returned by [`fit_gmm()`].
#' @param observed What of the observed data to draw: `"means"` (the observed
#'   mean at each occasion among cases modally assigned to the class, dotted),
#'   `"cases"` (individual trajectories, translucent) or `"none"`.
#' @param main Plot title.
#' @param class_labels Optional class labels for the legend.
#' @param colors Optional colour vector, recycled across classes.
#' @param ... Ignored.
#' @return `x`, invisibly.
#' @importFrom graphics matplot matlines lines points axis legend
#' @importFrom grDevices adjustcolor
#' @export
plot.gmm <- function(x, observed = c("means", "cases", "none"), main = NULL,
                     class_labels = NULL, colors = NULL, ...) {
  observed <- match.arg(observed)
  g  <- x$growth
  K  <- x$n_components
  ft <- g$fitted

  cols   <- if (is.null(colors)) rep(.okabe_ito, length.out = K) else
    rep(colors, length.out = K)
  shapes <- rep(15:20, length.out = K)
  base   <- if (is.null(class_labels)) paste("Class", seq_len(K)) else class_labels
  labels <- .class_plot_labels(base, x$weights)

  binary <- identical(g$family, "binomial")
  J <- g$n_items %||% 1L
  if (J > 1L) {
    op <- graphics::par(mfrow = grDevices::n2mfrow(J))
    on.exit(graphics::par(op))
  }
  for (j in seq_len(J)) {
    xj <- x
    if (J > 1L && !is.null(x$data))
      xj$data <- .gmm_item_cols(x$data, g, j)
    obs <- .growth_observed(xj, observed)
    ftj <- .gmm_item_cols(ft, g, j)
    rng <- range(c(ftj, .growth_observed_range(obs)), na.rm = TRUE)
    pad <- if (diff(rng) > 0) 0.05 * diff(rng) else max(abs(rng[1]), 1) * 0.05
    # A probability panel is the full 0-1 range, as for a binary LCGA.
    ylim <- if (binary) c(0, 1) else rng + c(-pad, pad)

    matplot(g$time_scores, t(ftj), type = "n", ylim = ylim, xaxt = "n",
            las = 1, bty = "l", xlab = "Occasion",
            ylab = if (binary) "Probability" else "Mean",
            main = if (J > 1L) g$items[j] else
              main %||% "Estimated class trajectories")
    .growth_draw_observed(obs, g$time_scores, cols)
    matlines(g$time_scores, t(ftj), type = "b", pch = shapes, lty = 1,
             lwd = 2.5, col = cols)
    axis(1, at = g$time_scores, labels = g$time_labels)
    legend("topleft", legend = labels, col = cols, pch = shapes, lty = 1,
           lwd = 2, bty = "n", cex = 0.85)
  }

  invisible(x)
}

# The columns of one outcome, in occasion order, from a matrix laid out like
# the fitted data (time-major); the whole matrix when there is one outcome.
.gmm_item_cols <- function(mat, g, j) {
  J <- g$n_items %||% 1L
  if (J == 1L) return(mat)
  mat[, seq(j, by = J, length.out = length(g$time_scores)), drop = FALSE]
}

#' Print a Fitted Growth Mixture Model
#'
#' @param x An object returned by [`fit_gmm()`].
#' @param ... Passed to the next method.
#' @return `x`, invisibly.
#' @export
print.gmm <- function(x, ...) {
  g <- x$growth
  K <- x$n_components
  shape <- c("intercept only", "linear", "quadratic", "cubic")[
    min(g$degree + 1L, 4L)]

  cat("\n")
  cat("=========================================================\n")
  cat("             GROWTH MIXTURE MODEL\n")
  cat("=========================================================\n")
  cat(sprintf("Occasions          : %d (time scores %s)\n",
              length(g$time_scores),
              paste(format(g$time_scores, trim = TRUE), collapse = ", ")))
  if (!is.null(g$second_order)) .sog_print_header(g)
  else if (isTRUE(g$n_items > 1L))
    cat(sprintf("Outcomes           : %s, one growth curve each\n",
                paste(g$items, collapse = ", ")))
  cat(sprintf("Trajectory         : %s%s\n", shape,
              if (identical(g$family, "binomial")) ", logit link" else ""))
  if (identical(g$family, "binomial"))
    cat(sprintf("Integration        : Gauss-Hermite, n_quadrature = %d%s\n",
                g$n_quadrature,
                if (length(g$random_names) >= 2L) " (principal axes)" else ""))
  cat(sprintf("Random effects     : %s\n",
              if (!length(g$random_names)) "none (latent class growth analysis)"
              else paste(g$random_names, collapse = ", ")))
  if (any(g$wave_missing))
    cat(sprintf("Wave attrition     : %d case-occasions unobserved\n",
                sum(g$wave_missing)))

  if (!is.null(g$second_order)) {
    for (b in .growth_blocks(x))
      if (!identical(b$parameter, "fitted"))
        .growth_print_block(b$title, b$mat, K)
    .print_gmm_boundary_note(x)
    return(NextMethod())
  }

  cat(sprintf("\nGROWTH FACTOR %s\n",
              if (is.null(g$coefficients)) "MEANS" else "INTERCEPTS"))
  mu <- g$means
  dimnames(mu) <- list(paste("Class", seq_len(K)), g$factor_names)
  print(round(mu, 3))

  if (!is.null(g$coefficients)) {
    cat(sprintf("\nGROWTH FACTORS ON COVARIATES%s\n",
                if (g$covariate_equal) " (held equal across classes)" else ""))
    for (i in seq_along(g$coefficients)) {
      if (!g$covariate_equal) cat(sprintf("  Class %d\n", i))
      print(round(g$coefficients[[i]], 3))
    }
  }

  if (length(g$random_names)) {
    cat(sprintf("\nGROWTH FACTOR (CO)VARIANCE%s\n",
                if (!is.null(g$fix)) " (some values fixed; see fit$growth$fix)" else
                if (g$psi_equal) " (held equal across classes)" else
                if (identical(g$psi_type, "variances"))
                  " (covariances held equal across classes)" else ""))
    for (i in seq_along(g$psi)) {
      P <- g$psi[[i]]
      dimnames(P) <- list(g$random_names, g$random_names)
      if (!g$psi_equal) cat(sprintf("  Class %d\n", i))
      print(round(P, 3))
    }
  }

  if (!is.null(g$residual_variance)) {
    cat(sprintf("\nRESIDUAL VARIANCE%s\n",
                if (g$residual_equal) " (held equal across classes)" else ""))
    rv <- g$residual_variance[seq_len(if (g$residual_equal) 1L else K), ,
                              drop = FALSE]
    dimnames(rv) <- list(
      if (g$residual_equal) "Variance" else paste("Class", seq_len(nrow(rv))),
      if (ncol(rv) == length(g$columns)) g$columns else g$time_labels)
    print(round(rv, 3))
  }

  if (!is.null(g$residual_covariance)) {
    cat("\nRESIDUAL COVARIANCE (held equal across classes)\n")
    rc <- g$residual_covariance[1L, ]
    print(round(data.frame(covariance = rc, row.names = names(rc)), 3))
  }

  cat(sprintf("\nFITTED TRAJECTORY (%s)\n",
              if (identical(g$family, "binomial"))
                "probability, averaged over the random effects" else
              if (is.null(g$coefficients)) "mean" else
                "at the mean of the covariates"))
  for (j in seq_len(g$n_items %||% 1L)) {
    ft <- .gmm_item_cols(g$fitted, g, j)
    if (isTRUE(g$n_items > 1L)) cat(sprintf("  %s\n", g$items[j]))
    dimnames(ft) <- list(paste("Class", seq_len(K)), g$time_labels)
    print(round(ft, 3))
  }

  .print_gmm_boundary_note(x)

  NextMethod()
}

# ------------------------------------------------------------------------------
# The growth parameters as a table
# ------------------------------------------------------------------------------

# One printed block: a K x J matrix with the classes across the top, in the
# layout measurement_summary.default() uses for item parameters, so a growth
# model's table reads like every other model's.
.growth_print_block <- function(title, mat, K) {
  cat(sprintf("\n%s\n", title))
  disp    <- .shorten_labels(colnames(mat), width = 30L)
  label_w <- max(20L, max(nchar(disp)))
  cat(sprintf("%-*s", label_w, "Parameter"))
  for (k in seq_len(K)) cat(sprintf(" | Class %d", k))
  cat("\n")
  cat(paste0(rep("-", label_w + K * 10), collapse = ""), "\n")
  for (j in seq_len(ncol(mat))) {
    cat(sprintf("%-*s", label_w, disp[j]))
    for (k in seq_len(K)) cat(sprintf(" | %7.3f", mat[k, j]))
    cat("\n")
  }
  .cat_label_legend(disp, indent = "")
  invisible(NULL)
}

# Long-format rows for one block, in the schema measurement_summary() returns.
.growth_rows <- function(mat, parameter, K) {
  J <- ncol(mat)
  data.frame(block     = rep(NA_character_, K * J),
             parameter = rep(parameter, K * J),
             item      = rep(colnames(mat), each = K),
             category  = rep(NA_integer_, K * J),
             class     = rep(seq_len(K), times = J),
             estimate  = as.vector(mat),
             # Carried so the growth table has the same columns as every other
             # measurement table, and always NA: a growth factor mean or a
             # residual variance is not a quantity any column of the data has a
             # sample marginal for.
             overall   = rep(NA_real_, K * J),
             stringsAsFactors = FALSE)
}

# A constrained parameter is repeated across the classes rather than reported
# once. The alternative -- one row with class = NA -- would make the table
# unjoinable to class_sizes() or to the posterior, which is most of what a tidy
# table is for, and would quietly drop the parameter out of any per-class
# summary a user writes. The constraint is stated in the printed heading
# instead, exactly as print.gmm() states it.
.growth_expand <- function(mat, K) {
  if (nrow(mat) == K) return(mat)
  out <- matrix(rep(mat[1L, ], each = K), nrow = K,
                dimnames = list(NULL, colnames(mat)))
  out
}

# Every measurement parameter of a growth model, as one K-by-parameter matrix
# per family, in print order.
.growth_blocks <- function(x) {
  g <- x$growth
  K <- x$n_components
  out <- list()

  add <- function(title, parameter, mat) {
    if (is.null(mat) || !length(mat)) return(invisible(NULL))
    out[[length(out) + 1L]] <<- list(title = title, parameter = parameter,
                                     mat = .growth_expand(mat, K))
  }

  # A second-order growth model (R/second_order.R) has blocks of its own.
  if (!is.null(g$second_order)) {
    .sog_blocks(g, add)
    return(out)
  }

  if (identical(g$model, "lcga")) {
    means <- g$coefficients
    colnames(means) <- colnames(g$design)
    add(sprintf("GROWTH COEFFICIENTS (%s scale)",
                if (identical(g$family, "gaussian")) "response" else "link"),
        "growth_mean", means)
  } else {
    means <- g$means
    colnames(means) <- g$factor_names
    add(if (is.null(g$coefficients)) "GROWTH FACTOR MEANS"
        else "GROWTH FACTOR INTERCEPTS", "growth_mean", means)

    # The covariate regressions are measurement parameters here -- they enter
    # the emission, not the structural model -- so a table that left them out
    # would be missing estimated parameters on exactly the models where the
    # growth means are no longer means.
    if (!is.null(g$coefficients)) {
      cf <- lapply(g$coefficients, function(B) {
        v <- as.vector(B)
        names(v) <- as.vector(outer(rownames(B), colnames(B),
                                    function(a, b) paste(a, "ON", b)))
        v
      })
      M <- do.call(rbind, cf)
      colnames(M) <- names(cf[[1L]])
      add(sprintf("GROWTH FACTORS ON COVARIATES%s",
                  if (g$covariate_equal) " (held equal across classes)" else ""),
          "growth_regression", M)
    }

    if (length(g$random_names)) {
      nm  <- g$random_names
      q   <- length(nm)
      idx <- which(upper.tri(diag(q), diag = TRUE), arr.ind = TRUE)
      lab <- ifelse(idx[, 1] == idx[, 2], nm[idx[, 1]],
                    paste(nm[idx[, 1]], nm[idx[, 2]], sep = " with "))
      V <- do.call(rbind, lapply(g$psi, function(P) P[idx]))
      colnames(V) <- lab
      diag_cols <- idx[, 1] == idx[, 2]
      add(sprintf("GROWTH FACTOR VARIANCES%s",
                  if (g$psi_equal) " (held equal across classes)" else ""),
          "growth_variance", V[, diag_cols, drop = FALSE])
      if (any(!diag_cols))
        add(sprintf("GROWTH FACTOR COVARIANCES%s",
                    if (g$psi_equal || identical(g$psi_type, "variances"))
                      " (held equal across classes)" else ""),
            "growth_covariance", V[, !diag_cols, drop = FALSE])
    }
  }

  rv <- g$residual_variance
  if (!is.null(rv)) {
    if (!is.matrix(rv)) rv <- matrix(rv, ncol = 1L)
    lab <- g$columns %||% g$time_labels
    colnames(rv) <- if (ncol(rv) == length(lab)) lab else "Variance"
    add(sprintf("RESIDUAL VARIANCE%s",
                if (isTRUE(g$residual_equal)) " (held equal across classes)"
                else ""),
        "residual_variance", rv)
  }

  if (!is.null(g$residual_covariance))
    add("RESIDUAL COVARIANCE (held equal across classes)",
        "residual_covariance", g$residual_covariance)

  if (!is.null(g$inflation)) {
    gi <- g$inflation
    colnames(gi) <- colnames(g$inflation_design) %||% "intercept"
    add("ZERO-INFLATION LOGIT (structural zero)", "inflation_logit", gi)
  }

  # NB2 alpha, repeated across the classes (or occasions) that share it.
  if (!is.null(g$overdispersion)) {
    od <- g$overdispersion
    if (identical(g$dispersion, "class")) {
      od <- od[, 1L, drop = FALSE]
      colnames(od) <- "alpha"
      add("OVERDISPERSION (alpha, per class)", "overdispersion", od)
    } else {
      colnames(od) <- g$time_labels
      add("OVERDISPERSION (alpha, held equal across classes)",
          "overdispersion", od)
    }
  }

  ft <- g$fitted
  colnames(ft) <- if (isTRUE(g$n_items > 1L)) g$columns else g$time_labels
  add("FITTED TRAJECTORY", "fitted", ft)

  out
}

#' @rdname measurement_summary
#' @export
measurement_summary.gmm <- function(object, ...) {
  K <- object$n_components
  cat("=========================================================\n")
  cat("             MEASUREMENT MODEL PARAMETERS                \n")
  cat("=========================================================\n")

  blocks <- .growth_blocks(object)
  for (b in blocks) .growth_print_block(b$title, b$mat, K)

  if (!is.null(object$missing_data) && isTRUE(object$missing_data$any_missing)) {
    md <- object$missing_data
    cat(sprintf(paste0("\nMissing data: %d of %d cells (%.1f%%) across %d ",
                       "occasion%s, handled via %s.\n"),
                md$n_missing, md$n_cells, 100 * md$prop_missing,
                md$n_items_affected, if (md$n_items_affected == 1L) "" else "s",
                md$handled_by))
  }
  .print_gmm_boundary_note(object)
  cat("=========================================================\n")

  invisible(do.call(rbind, lapply(blocks, function(b)
    .growth_rows(b$mat, b$parameter, K))))
}

#' @rdname measurement_summary
#' @export
measurement_summary.lcga <- measurement_summary.gmm
