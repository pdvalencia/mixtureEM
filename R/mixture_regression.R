# Mixture regression on long data: latent classes of people that differ in
# how predictors relate to one or more outcomes, with any number of rows per
# person (repeated measures, person-period rows, individually varying ages).
#
# The emission (`mixreg`) sees one row of `X` per person -- the person's index
# -- and keeps the long rows itself. Within a class, a person's rows and
# outcomes are independent given the predictors, so a person's class-specific
# log-likelihood is the sum of the row log-densities of every observed outcome
# value. Each outcome is a generalised linear model whose coefficients are
# either class-specific (`by_class`) or shared by all classes (`shared`).

# ------------------------------------------------------------------------------
# User-facing function
# ------------------------------------------------------------------------------

#' Fit a Mixture Regression Model on Long Data
#'
#' @description
#' Finds latent classes of people who differ in how predictors relate to an
#' outcome: "for whom does the treatment work?", "which groups age along
#' different curves?". Each person can contribute any number of rows (repeated
#' measures, one row per period at risk, measurements at each person's own
#' ages), and each row can carry its own predictor values. Several outcomes
#' can be modelled at once on the same rows, each with its own family.
#'
#' @details
#' **The model.** Every person belongs to one of `n_classes` unobserved
#' classes. Within class \eqn{k}, each outcome follows a generalised linear
#' model whose linear predictor is
#' \deqn{\eta_{k} = x_{b}^\top \beta_{k} + x_{s}^\top \gamma,}{eta_k = x_b' beta_k + x_s' gamma,}
#' where \eqn{x_b} are the terms of `by_class` (their coefficients differ
#' between classes) and \eqn{x_s} the terms of `shared` (one coefficient for
#' everyone). Given the class, a person's rows and outcomes are independent,
#' so all the dependence between a person's rows is carried by the class
#' (DeSarbo & Cron, 1988; Wedel & DeSarbo, 1995). Class membership can depend
#' on person-level `predictors` through a multinomial logistic regression.
#'
#' **Specifying an outcome.** `outcomes` is a named list with one entry per
#' outcome column of `data`. Each entry is a list with
#' * `family`: `"gaussian"` (continuous), `"binomial"` (0/1), `"poisson"`
#'   or `"negbin"` (counts; the negative binomial lets the variance exceed the
#'   mean), `"nominal"` (unordered categories; each category's log-odds
#'   against the first has its own coefficients), `"ordinal"` (ordered
#'   categories, cumulative logit: \eqn{P(y \le j) = \mathrm{logit}^{-1}(\tau_j
#'   - \eta)}{P(y <= j) = invlogit(tau_j - eta)}, one slope per term and \eqn{J - 1} thresholds) or
#'   `"ordinal_adjacent"` (ordered categories, adjacent-category logit:
#'   \eqn{\log P(y = j + 1) / P(y = j) = \alpha_j + (s_{j+1} - s_j)\eta}{log P(y = j + 1) / P(y = j) = alpha_j + (s_(j+1) - s_j) eta},
#'   with \eqn{s_j} the category scores, see `scores`). For the two ordinal
#'   families the intercept becomes the thresholds (or steps), class specific
#'   when it is in `by_class`;
#' * `by_class`: a one-sided formula of the terms whose effects differ between
#'   classes. It includes a class-specific intercept unless written
#'   `~ 0 + ...`. Default `~ 1`: the classes differ in level only;
#' * `shared`: a one-sided formula of the terms whose effect is the same in
#'   every class (default none);
#' * `variance` (gaussian only): `"by_class"` (default), one residual
#'   variance per class, or `"shared"`;
#' * `dispersion` (negbin only): `"by_class"` (default) or `"shared"`, the
#'   overdispersion \eqn{\alpha} in \eqn{\mathrm{Var}(y) = \mu + \alpha\mu^2}{Var(y) = mu + alpha mu^2};
#' * `scores` (`"ordinal_adjacent"` only): `"codes"` (default) steps each
#'   effect by the distance between the category codes, so on codes 1, 2, 3,
#'   5, 8 an effect moves the odds of 8 against 5 three times as much as those
#'   of 2 against 1; `"position"` steps it by one between neighbouring
#'   categories whatever their codes. The two agree on codes 1, 2, ..., J
#'   (and on a factor, whose categories are stepped by their codes only when
#'   every label is a number).
#'
#' Formula terms are ordinary R model terms, so `I(age^2)`, factors and
#' `splines::bs(age, df = 4)` work as they do in [stats::glm()].
#'
#' @section Splines:
#' A B-spline in age, `splines::bs(age, ...)`, lets each class
#' follow a smooth curve of any shape. `bs(age, df = 4)` places its inner
#' knots (where the pieces of the curve join) at quantiles of `age`;
#' `bs(age, knots = equal_knots(age, 1))` places them at equal distances
#' between the youngest and the oldest age observed, the outer knots. The
#' printout states every spline's degree and knots, and the knots are kept
#' with the fit, so [predict()] on new data and [plot()] use the same curve.
#'
#' @section Two common recipes:
#' A discrete-time survival model with latent classes
#' (Muthén & Masyn, 2005) is a `"binomial"` outcome on person-period rows: one
#' row per period a person is at risk, the event indicator 0 until the period
#' it happens (1), and no rows after it. Growth at individually varying ages
#' is a `by_class` formula in age on rows that carry each person's own age.
#'
#' @section Missing data:
#' A missing outcome value drops that value only; the
#' person's other rows and outcomes stay. Rows with a missing predictor are
#' dropped, and people with no observed outcome value at all are dropped, each
#' with a count in a message. Class `predictors` and `weights` must be the
#' same on all of a person's rows.
#'
#' @section Priors:
#' As in [fit_mixture()], the default estimates are penalised by
#' weak priors that keep a class from collapsing onto a single value
#' (`bayes_constants`): a residual variance is kept away from zero
#' (`variances`), a class-specific probability or rate is shrunk slightly
#' towards the pooled one (`categorical` for binary and categorical
#' outcomes, `poisson` for counts), and class sizes away from zero (`latent`).
#' `bayes_constants = list(latent = 0, categorical = 0, poisson = 0,
#' variances = 0)` gives plain maximum likelihood.
#'
#' @param data A data frame in long format: one row per person and occasion.
#' @param outcomes A named list, one entry per outcome column; see Details.
#' @param n_classes Number of latent classes. Default `2`.
#' @param id Name of the column identifying people. `NULL` means one row per
#'   person.
#' @param predictors Optional one-sided formula, or character vector of column
#'   names, of person-level predictors of class membership.
#' @param weights Optional name of a column of case weights (constant within
#'   a person).
#' @param n_init Number of random starts. Default `20`.
#' @param max_iter Maximum EM iterations per start. Default `1000`.
#' @param random_state Seed for the random starts; `NULL` (the default)
#'   draws from the session's random number state.
#' @param bayes_constants Prior strengths; see Details and [fit_mixture()].
#' @param n_cores Number of processes to spread the random starts over.
#'   Default `1`, or `options(mixtureEM.n_cores = )` where set.
#' @param ... Further arguments passed to [fit_mixture()] (for example
#'   `weight_type`, `strata`, `cluster`).
#'
#' @return A fitted model of class `c("mixture_regression", "mixture_model")`.
#'   [measurement_estimates()] gives every coefficient with its standard
#'   error; [class_sizes()], [class_assignments()], [add_outcome()] and
#'   [add_covariates()] work as on any mixture model fit, with one row per
#'   person. [predict.mixture_regression()] classifies new people or gives
#'   each class's predicted outcome on new rows, and
#'   [plot.mixture_regression()] draws each class's curve.
#'
#' @references
#' DeSarbo, W. S., & Cron, W. L. (1988). A maximum likelihood methodology for
#' clusterwise linear regression. \emph{Journal of Classification}, \emph{5},
#' 249-282. \doi{10.1007/BF01897167}
#'
#' Muthén, B., & Masyn, K. (2005). Discrete-time survival mixture analysis.
#' \emph{Journal of Educational and Behavioral Statistics}, \emph{30}(1),
#' 27-58. \doi{10.3102/10769986030001027}
#'
#' Wedel, M., & DeSarbo, W. S. (1995). A mixture likelihood approach for
#' generalized linear models. \emph{Journal of Classification}, \emph{12},
#' 21-55. \doi{10.1007/BF01202266}
#'
#' @examples
#' set.seed(1)
#' n <- 300
#' d <- data.frame(id = rep(1:n, each = 4), age = rep(0:3, n))
#' cl <- rep(sample(1:2, n, TRUE), each = 4)
#' d$y <- c(0, 2)[cl] + c(0.2, -0.5)[cl] * d$age + rnorm(nrow(d), 0, 0.7)
#' fit <- fit_mixture_regression(
#'   d, id = "id", n_classes = 2, n_init = 5,
#'   outcomes = list(y = list(family = "gaussian", by_class = ~ age)))
#' fit
#' measurement_estimates(fit)
#' @export
fit_mixture_regression <- function(data, outcomes, n_classes = 2, id = NULL,
                                   predictors = NULL, weights = NULL,
                                   n_init = 20, max_iter = 1000,
                                   random_state = NULL,
                                   bayes_constants = NULL,
                                   n_cores = .default_n_cores(), ...) {
  .refuse_wrapper_dots("fit_mixture_regression",
                       names(match.call(expand.dots = FALSE)$...))
  .warn_unknown_wrapper_dots("fit_mixture_regression",
                             names(match.call(expand.dots = FALSE)$...),
                             names(formals(sys.function())))
  if (!is.data.frame(data))
    stop("`data` must be a data frame in long format (one row per person ",
         "and occasion).", call. = FALSE)
  prep <- .mr_prepare(data, outcomes, id, predictors, weights)
  # the evaluation cache (.mr_cache_put()) holds the rows it was taken on
  on.exit(rm(list = ls(.mr_cache, all.names = TRUE), envir = .mr_cache), add = TRUE)

  fit <- fit_mixture(
    indicators      = prep$X,
    n_classes       = n_classes,
    measurement     = "mixreg",
    predictors      = prep$Z,
    # Class predictors enter the model itself (one step), as a class
    # regression in a mixture regression always has; the stepwise estimators
    # are add_covariates() on a fit without them.
    n_steps         = 1L,
    weights         = prep$w,
    n_init          = n_init,
    max_iter        = max_iter,
    random_state    = random_state,
    bayes_constants = bayes_constants,
    n_cores         = n_cores,
    mr_spec         = prep$spec,
    ...
  )
  fit$regression <- list(outcomes = names(prep$spec$out),
                         families = vapply(prep$spec$out, `[[`, "", "family"),
                         n_rows = prep$n_rows, n_persons = prep$n_persons,
                         dropped = prep$dropped, id = id, ids = prep$ids,
                         zdesign = prep$zdesign, designs = prep$designs,
                         predictor_summary = prep$predictor_summary,
                         splines = .mr_splines(prep$designs))
  # A person with a missing outcome value on any of their rows is incomplete
  # (that value alone is left out of the likelihood). The engine's data
  # matrix holds one row number per person and no gaps, so the count the
  # printouts report is set here.
  fit$missing_data$n_incomplete <- length(unique(unlist(lapply(prep$spec$out,
    function(s) prep$spec$pid[!s$obs]))))
  class(fit) <- c("mixture_regression", class(fit))
  fit$call <- match.call()
  ra <- .mr_runaway(fit$mm, exp(fit$log_resp))
  fit$regression$runaway <- ra
  if (nrow(ra))
    warning(sprintf(paste0(
      "Class %s's coefficients for `%s` are not all finite: the class's ",
      "probability or rate is near 0 on most of its rows (for a hazard, no ",
      "events in early periods). %d of them get no standard error; fewer ",
      "classes or fewer terms usually removes this."),
      ra$class[1], ra$outcome[1], ra$n_lost[1]), call. = FALSE)
  fit
}

#' Equally Spaced Spline Knots
#'
#' The `n` inner knots that divide the observed range of `x` into `n + 1`
#' equal parts, for [splines::bs()]'s `knots` argument. `bs(age, df = )`
#' places its knots at quantiles of `age` instead; with equally spaced knots
#' each piece of the curve covers the same span of ages, which is easier to
#' report. The knots are computed once, on the fitted data, and kept with the
#' fit, so [predict()] on new data uses the same curve.
#'
#' @param x A numeric vector (missing values are ignored).
#' @param n Number of inner knots.
#' @return A numeric vector of length `n`.
#' @examples
#' equal_knots(c(18, 20, 36), 2)   # 24, 30
#' # in a formula:
#' # by_class = ~ splines::bs(age, knots = equal_knots(age, 1))
#' @export
equal_knots <- function(x, n = 1) {
  if (!is.numeric(x)) stop("`x` must be numeric.", call. = FALSE)
  if (!is.numeric(n) || length(n) != 1L || n < 0 || n != round(n))
    stop("`n` must be a whole number of knots.", call. = FALSE)
  r <- range(x, na.rm = TRUE)
  if (n == 0) return(numeric(0))
  r[1L] + (r[2L] - r[1L]) * seq_len(n) / (n + 1)
}

# ------------------------------------------------------------------------------
# Input preparation
# ------------------------------------------------------------------------------

.mr_families <- c("gaussian", "binomial", "poisson", "negbin", "nominal",
                  "ordinal", "ordinal_adjacent")

.mr_prepare <- function(data, outcomes, id, predictors, weights) {
  if (!is.list(outcomes) || !length(outcomes) || is.null(names(outcomes)) ||
      any(!nzchar(names(outcomes))))
    stop("`outcomes` must be a named list, one entry per outcome column, e.g. ",
         "list(y = list(family = \"gaussian\", by_class = ~ age)).",
         call. = FALSE)
  miss <- setdiff(names(outcomes), names(data))
  if (length(miss))
    stop(sprintf("Outcome column(s) not found in `data`: %s.",
                 paste(miss, collapse = ", ")), call. = FALSE)
  if (!is.null(id) && !(is.character(id) && length(id) == 1L && id %in% names(data)))
    stop("`id` must be the name of the column identifying people.", call. = FALSE)

  N0 <- nrow(data)
  # Each outcome's design matrices, on every row; rows with a missing
  # predictor in any outcome's formulas are dropped below.
  specs <- lapply(names(outcomes), function(o) .mr_outcome_spec(o, outcomes[[o]], data))
  names(specs) <- names(outcomes)
  bad_x <- Reduce(`|`, lapply(specs, function(s) !s$x_ok))
  pid_all <- if (is.null(id)) seq_len(N0) else match(data[[id]], unique(data[[id]]))
  if (anyNA(pid_all))
    stop("`id` has missing values.", call. = FALSE)
  keep <- !bad_x
  any_y <- Reduce(`|`, lapply(specs, function(s) !is.na(s$y)))
  # A person with no observed outcome value contributes nothing.
  has_y <- tapply(any_y & keep, pid_all, any)
  keep <- keep & has_y[pid_all]
  dropped <- c(rows_missing_predictor = sum(bad_x),
               persons_no_outcome = sum(!has_y))

  pid_kept <- pid_all[keep]
  persons  <- unique(pid_kept)
  pid      <- match(pid_kept, persons)
  n        <- length(persons)
  if (n < 2L) stop("Fewer than two people have observed outcomes.", call. = FALSE)
  first <- match(seq_len(n), pid)       # each person's first kept row
  dk <- data[keep, , drop = FALSE]

  # Person-level class predictors and weights: one value per person.
  person_col <- function(v, what) {
    v <- v[keep]
    vf <- v[first]
    differs <- !is.na(v) & (is.na(vf[pid]) | v != vf[pid])
    if (any(differs))
      stop(sprintf(paste0("%s must be the same on all of a person's rows; ",
                          "it varies within %d people."), what,
                   length(unique(pid[differs]))), call. = FALSE)
    vf
  }
  Z <- NULL
  zdesign <- NULL
  if (!is.null(predictors)) {
    pn <- if (inherits(predictors, "formula")) all.vars(predictors) else predictors
    if (!is.character(pn) || !all(pn %in% names(data)))
      stop("`predictors` must be a one-sided formula or column names of `data`.",
           call. = FALSE)
    Z <- as.data.frame(lapply(stats::setNames(pn, pn), function(v)
      person_col(data[[v]], sprintf("Class predictor `%s`", v))),
      check.names = FALSE)
    zdesign <- list(vars = pn)
    if (inherits(predictors, "formula")) {
      mf <- stats::model.frame(predictors, Z, na.action = stats::na.pass)
      tt <- attr(mf, "terms")
      zdesign$terms <- tt
      zdesign$xlev  <- stats::.getXlevels(tt, mf)
      Z  <- .mr_z_matrix(zdesign, mf)
    }
  }
  w <- NULL
  if (!is.null(weights)) {
    if (!(is.character(weights) && length(weights) == 1L && weights %in% names(data)))
      stop("`weights` must be the name of a column of case weights.", call. = FALSE)
    w <- person_col(data[[weights]], "The weight")
  }

  # The formulas' terms stay on the fit (fit$regression$designs), not in the
  # emission's spec, which travels to every worker: a formula's environment
  # can hold anything.
  designs <- lapply(specs, function(s)
    c(s$design, list(family = s$family, levels = s$levels, labels = s$labels)))
  out <- lapply(specs, function(s) {
    s$design <- NULL
    s$y  <- s$y[keep]
    s$Xb <- s$Xb[keep, , drop = FALSE]
    s$Xs <- s$Xs[keep, , drop = FALSE]
    s$obs <- !is.na(s$y)
    s$x_ok <- NULL
    s
  })
  if (any(dropped > 0))
    message(sprintf(paste0("%d row(s) dropped for a missing predictor; ",
                           "%d person(s) dropped with no observed outcome."),
                    dropped[1], dropped[2]))
  spec <- list(out = out, pid = pid, n_persons = n, n_rows = sum(keep))
  X <- matrix(as.numeric(seq_len(n)), ncol = 1L, dimnames = list(NULL, "person"))
  # What the class-curve plot needs of each predictor: a numeric one's range
  # and mean over the fitted rows, a factor's levels.
  pv <- unique(unlist(lapply(designs, function(dz)
    c(all.vars(stats::delete.response(dz$by_class$terms)),
      all.vars(stats::delete.response(dz$shared$terms))))))
  pv <- intersect(pv, names(dk))
  psum <- lapply(stats::setNames(pv, pv), function(v) {
    x <- dk[[v]]
    if (is.numeric(x)) list(range = range(x, na.rm = TRUE), mean = mean(x, na.rm = TRUE))
    else list(levels = if (is.factor(x)) levels(x) else sort(unique(as.character(x))))
  })
  list(X = X, Z = Z, w = w, spec = spec, n_rows = sum(keep), n_persons = n,
       dropped = dropped, designs = designs, zdesign = zdesign, predictor_summary = psum,
       ids = if (is.null(id)) persons else unique(data[[id]])[persons])
}

# The class predictors' design from a person-level model frame.
.mr_z_matrix <- function(zd, mf) {
  Z <- stats::model.matrix(zd$terms, mf)
  as.data.frame(Z[, colnames(Z) != "(Intercept)", drop = FALSE], check.names = FALSE)
}

.mr_outcome_spec <- function(o, s, data) {
  if (!is.list(s) || is.null(s$family))
    stop(sprintf(paste0("Outcome `%s`: give a list with at least `family`, e.g. ",
                        "list(family = \"gaussian\", by_class = ~ age)."), o),
         call. = FALSE)
  fam <- s$family
  if (!(is.character(fam) && length(fam) == 1L && fam %in% .mr_families))
    stop(sprintf("Outcome `%s`: `family` must be one of %s.", o,
                 paste0("\"", .mr_families, "\"", collapse = ", ")), call. = FALSE)
  extra <- setdiff(names(s), c("family", "by_class", "shared", "variance",
                               "dispersion", "scores"))
  if (length(extra))
    stop(sprintf(paste0("Outcome `%s`: unknown entr%s %s; the entries are ",
                        "family, by_class, shared, variance, dispersion and ",
                        "scores."), o,
                 if (length(extra) > 1L) "ies" else "y",
                 paste0("`", extra, "`", collapse = ", ")), call. = FALSE)
  bc <- s$by_class %||% ~ 1
  sh <- s$shared %||% ~ 0
  for (f in list(bc, sh))
    if (!inherits(f, "formula") || length(f) != 2L)
      stop(sprintf("Outcome `%s`: `by_class` and `shared` must be one-sided formulas.", o),
           call. = FALSE)
  if (o %in% c(all.vars(bc), all.vars(sh)))
    stop(sprintf("Outcome `%s` appears on the right-hand side of its own formula.", o),
         call. = FALSE)
  # Each formula's terms keep their data-dependent pieces (a spline's knots,
  # a polynomial's coefficients, a factor's levels; `predvars`), so new data
  # are coded exactly as the fitted data were (.mr_new_design(), predict()).
  mm_of <- function(f) {
    mf <- stats::model.frame(f, data, na.action = stats::na.pass)
    tt <- attr(mf, "terms")
    list(X = stats::model.matrix(tt, mf), terms = tt,
         xlev = stats::.getXlevels(tt, mf))
  }
  db <- mm_of(bc)
  ds <- mm_of(sh)
  Xb <- db$X
  Xs <- ds$X
  if ("(Intercept)" %in% colnames(Xb))
    Xs <- Xs[, colnames(Xs) != "(Intercept)", drop = FALSE]
  both <- intersect(colnames(Xb), colnames(Xs))
  if (length(both))
    stop(sprintf("Outcome `%s`: `%s` is in both `by_class` and `shared`.", o, both[1]),
         call. = FALSE)
  if (!ncol(Xb))
    stop(sprintf(paste0("Outcome `%s` has no class-specific term, so the classes ",
                        "would not differ on it. Keep the intercept in `by_class`."), o),
         call. = FALSE)
  y <- data[[o]]
  if (is.logical(y)) y <- as.numeric(y)
  catf <- fam %in% c("nominal", "ordinal", "ordinal_adjacent")
  levels <- labels <- NULL
  if (catf && (is.factor(y) || is.character(y))) {
    f <- if (is.factor(y)) y else factor(y)
    levels <- levels(f)[levels(f) %in% as.character(f)]
    y <- match(as.character(f), levels)
    labels <- levels
    levels <- seq_along(levels)
  }
  if (!is.numeric(y))
    stop(sprintf("Outcome `%s` must be numeric.", o), call. = FALSE)
  yo <- y[!is.na(y)]
  if (catf) {
    if (is.null(levels)) {
      if (any(abs(yo - round(yo)) > 1e-8))
        stop(sprintf(paste0("Outcome `%s`: family \"%s\" needs whole-number ",
                            "category codes or a factor."), o, fam), call. = FALSE)
      levels <- sort(unique(yo))
    }
    if (length(levels) < 2L)
      stop(sprintf("Outcome `%s` has fewer than two observed categories.", o),
           call. = FALSE)
  }
  if (fam == "binomial" && !all(yo %in% c(0, 1)))
    stop(sprintf("Outcome `%s`: family \"binomial\" needs 0/1 values.", o), call. = FALSE)
  if (fam %in% c("poisson", "negbin") && any(yo < 0 | abs(yo - round(yo)) > 1e-8))
    stop(sprintf("Outcome `%s`: family \"%s\" needs non-negative whole numbers.", o, fam),
         call. = FALSE)
  variance <- s$variance %||% "by_class"
  if (!variance %in% c("by_class", "shared"))
    stop(sprintf("Outcome `%s`: `variance` must be \"by_class\" or \"shared\".", o),
         call. = FALSE)
  dispersion <- s$dispersion %||% "by_class"
  if (!dispersion %in% c("by_class", "shared"))
    stop(sprintf("Outcome `%s`: `dispersion` must be \"by_class\" or \"shared\".", o),
         call. = FALSE)
  scores <- s$scores %||% "codes"
  if (!(is.character(scores) && length(scores) == 1L &&
        scores %in% c("codes", "position")))
    stop(sprintf("Outcome `%s`: `scores` must be \"codes\" or \"position\".", o),
         call. = FALSE)
  if (!is.null(s$scores) && fam != "ordinal_adjacent")
    stop(sprintf(paste0("Outcome `%s`: `scores` belongs to family ",
                        "\"ordinal_adjacent\"."), o), call. = FALSE)
  # The category scores the adjacent-category logit steps by: the codes, or a
  # factor's labels when every one is a number; else the positions.
  cat_scores <- if (fam == "ordinal_adjacent") {
    sc <- if (scores == "codes")
      suppressWarnings(as.numeric(labels %||% levels)) else NA
    if (anyNA(sc)) as.numeric(seq_along(levels)) else sc
  }
  if (fam %in% c("ordinal", "ordinal_adjacent") &&
      !"(Intercept)" %in% c(colnames(Xb), colnames(Xs)))
    stop(sprintf(paste0("Outcome `%s`: an ordinal outcome needs an intercept ",
                        "(its thresholds) in `by_class` or `shared`."), o),
         call. = FALSE)
  x_ok <- stats::complete.cases(Xb) & stats::complete.cases(Xs)
  list(family = fam, y = as.numeric(y), Xb = Xb, Xs = Xs, levels = levels,
       labels = labels, cat_scores = cat_scores,
       var_shared = fam == "gaussian" && identical(variance, "shared"),
       disp_shared = fam == "negbin" && identical(dispersion, "shared"),
       x_ok = x_ok,
       design = list(by_class = db[c("terms", "xlev")], shared = ds[c("terms", "xlev")],
                     drop_shared_intercept = "(Intercept)" %in% colnames(Xb)))
}

# One outcome's design on new data, from the terms the fit recorded: the same
# columns, spline knots and factor levels. A level the fit never saw is an
# error (model.frame()'s), not a silent re-coding.
.mr_new_design <- function(dz, data) {
  mk <- function(p) {
    mf <- stats::model.frame(p$terms, data, xlev = p$xlev, na.action = stats::na.pass)
    stats::model.matrix(p$terms, mf)
  }
  Xb <- mk(dz$by_class)
  Xs <- mk(dz$shared)
  if (dz$drop_shared_intercept) Xs <- Xs[, colnames(Xs) != "(Intercept)", drop = FALSE]
  list(Xb = Xb, Xs = Xs,
       x_ok = stats::complete.cases(Xb) & stats::complete.cases(Xs))
}

# The B-spline terms of a fit's formulas, with their degree and knots, read
# off the recorded terms: one row per spline term.
.mr_splines <- function(designs) {
  rows <- list()
  for (o in names(designs)) for (part in c("by_class", "shared")) {
    tt <- designs[[o]][[part]]$terms
    pv <- attr(tt, "predvars")
    if (is.null(pv)) next
    for (cl in as.list(pv)[-1L]) {
      if (!is.call(cl)) next
      fn <- cl[[1L]]
      fname <- if (is.call(fn)) as.character(fn[[3L]]) else as.character(fn)
      if (!fname %in% c("bs", "ns")) next
      a <- as.list(cl)
      rows[[length(rows) + 1L]] <- data.frame(
        outcome = o, part = part, term = paste(deparse(cl[[2L]]), collapse = ""),
        type = fname, degree = if (fname == "bs") as.integer(a$degree %||% 3L) else 3L,
        knots = paste(signif(eval(a$knots %||% numeric(0)), 6), collapse = ", "),
        boundary = paste(signif(eval(a$Boundary.knots), 6), collapse = ", "),
        stringsAsFactors = FALSE)
    }
  }
  if (!length(rows)) return(NULL)
  do.call(rbind, rows)
}

# ------------------------------------------------------------------------------
# The emission
# ------------------------------------------------------------------------------

#' Mixture Regression Emission
#'
#' The measurement model behind [fit_mixture_regression()]. Not normally
#' called directly.
#'
#' @param n_components Number of classes.
#' @param mr_spec The prepared long data (internal).
#' @param ... Ignored.
#' @return A list of class `c("mixreg", "emission")`.
#' @keywords internal
#' @export
mixreg_model <- function(n_components, mr_spec, ...) {
  # Pooled moments of each outcome, which the priors are centred on.
  for (o in names(mr_spec$out)) {
    s <- mr_spec$out[[o]]
    yo <- s$y[s$obs]
    mr_spec$out[[o]]$m  <- mean(yo)
    mr_spec$out[[o]]$s2 <- mean((yo - mean(yo))^2)
    mr_spec$out[[o]]$plan <- .mr_agg_plan(mr_spec$pid[s$obs], mr_spec$n_persons)
    mr_spec$out[[o]]$pshare <- .mr_point_share(s)
    mr_spec$out[[o]]$pts <- .mr_points(s)
    if (s$family %in% .mr_cat_families) {
      mr_spec$out[[o]] <- .mr_cat_layout(mr_spec$out[[o]])
      # pooled category shares, which the prior and the starts are centred on
      mr_spec$out[[o]]$m <- tabulate(mr_spec$out[[o]]$yi, mr_spec$out[[o]]$J) /
        length(yo)
    } else {
      mr_spec$out[[o]]$bnames <- colnames(s$Xb)
      mr_spec$out[[o]]$gnames <- colnames(s$Xs)
    }
    if (s$family == "gaussian")
      mr_spec$out[[o]]$mom <- .mr_moments(mr_spec$out[[o]], mr_spec$n_persons)
  }
  state <- list(n_components = n_components, spec = mr_spec,
                # EM hands each start to the Newton-type finish after 50
                # iterations; the scores are analytic (.qn_mixreg_scores()).
                # On the weakly separated A41 set S6, 132 s -> 13 s at the
                # same maximum and more starts replicated (RECORDS "0.8-A41
                # slice 1").
                em_finish_after = 50L,
                # The two-stage search (every start 20 iterations, the best
                # fifth, at least four, run on): on A41 sets S1-S6 the same
                # maximum everywhere, S3 64 s -> 19 s and S6 31 s -> 10 s.
                # SQUAREM was measured too and is off: it helped S1 and S4
                # a little and cost 15% on the 50,000-person S7, where EM
                # needs 14 iterations (RECORDS "0.8-A41 answer sheet and
                # slice 1 graded").
                em_stage1 = list(iter = 20L, frac = 0.2, min_keep = 4L),
                parameters = list())
  class(state) <- c("mixreg", "emission")
  state
}

# A person-by-column matrix of sums over each person's rows.
.mr_person_sum <- function(M, pid, n) {
  out <- matrix(0, n, ncol(M))
  s <- rowsum(M, pid, reorder = TRUE)
  out[as.integer(rownames(s)), ] <- s
  out
}

# The same sum through a plan built once per outcome: a person's rows are
# numbered 1, 2, ... in order, and slot s holds every person's s-th row, so
# the sum is one indexed addition per slot rather than a grouping pass. Five
# times faster than rowsum() on 250,000 rows of five per person (A41 set S7:
# 4 ms against 21 ms a call). A person with very many rows would make the
# slots many, so past 64 slots the plan falls back to rowsum().
.mr_agg_plan <- function(pid, n) {
  slot <- stats::ave(pid, pid, FUN = seq_along)
  if (!length(slot) || max(slot) > 64L) return(list(pid = pid, n = n))
  list(n = n, slots = lapply(seq_len(max(slot)), function(j) {
    r <- which(slot == j)
    list(p = pid[r], r = r)
  }))
}
.mr_agg <- function(M, plan) {
  if (is.null(plan$slots)) return(.mr_person_sum(M, plan$pid, plan$n))
  out <- matrix(0, plan$n, ncol(M))
  for (sl in plan$slots)
    out[sl$p, ] <- out[sl$p, ] + M[sl$r, , drop = FALSE]
  out
}

# A Gaussian outcome's per-person moment matrices. Everything the fit needs
# from such an outcome -- each class's residual sum of squares, the weighted
# least-squares cross-products and the scores -- is a quadratic form in
# W_i = sum over person i's observed rows of z z', z = (by-class terms, shared
# terms, y), so it is computed from the n small matrices instead of from every
# row. This is exact, not an approximation; only the order of the arithmetic
# changes. Columns other than the intercept are centred on their pooled means
# first (z = T z~, T = I + mu e0'), so the residual sums of squares do not lose
# digits by cancellation; a coefficient vector c maps as c~ = T'c. Used when
# the matrices are no larger than the rows they replace (q at most twice the
# mean rows per person; one row per person stays on rows) and fit in memory.
# On the 50,000-person A41 set S7 (5 rows a person, q 4) every E- and M-step
# and score pass falls from ~0.1 s to a few ms (RECORDS "0.8-A41 speed").
.mr_moments <- function(s, n) {
  if (isFALSE(getOption("mixtureEM.mr_moments", TRUE))) return(NULL)
  ob <- s$obs
  Z <- cbind(s$Xb[ob, , drop = FALSE], s$Xs[ob, , drop = FALSE], s$y[ob])
  q <- ncol(Z)
  if (!nrow(Z) || q > 2 * nrow(Z) / n || n * q * q > 5e7) return(NULL)
  j0 <- match("(Intercept)", colnames(s$Xb))
  mu <- numeric(q)
  if (!is.na(j0)) {
    mu <- colMeans(Z); mu[j0] <- 0
    Z <- Z - rep(mu, each = nrow(Z))
  }
  P <- Z[, rep(seq_len(q), times = q), drop = FALSE] *
       Z[, rep(seq_len(q), each = q), drop = FALSE]
  list(W = .mr_agg(P, s$plan), n = .mr_agg(matrix(1, nrow(Z), 1L), s$plan)[, 1L],
       q = q, j0 = j0, mu = mu, pb = ncol(s$Xb), ps = ncol(s$Xs))
}

# Each class's c~ = T'c, c = (-beta_k, -gamma, 1), as a q x K matrix.
.mr_mom_coef <- function(mo, par) {
  K <- nrow(par$beta)
  C <- rbind(-t(par$beta), matrix(-par$gamma, mo$ps, K), rep(1, K))
  if (!is.na(mo$j0)) C[mo$j0, ] <- C[mo$j0, ] + colSums(mo$mu * C)
  C
}

# Each person's residual sum of squares in each class, n x K.
.mr_mom_rss <- function(mo, Ct) {
  CC <- vapply(seq_len(ncol(Ct)), function(k) as.vector(tcrossprod(Ct[, k])),
               numeric(mo$q * mo$q))
  pmax(mo$W %*% matrix(CC, ncol = ncol(Ct)), 0)
}

# Person-by-class log-densities of a Gaussian outcome from its moments.
.mr_mom_logdens <- function(mo, par) {
  Q <- .mr_mom_rss(mo, .mr_mom_coef(mo, par))
  v <- rep(par$sigma2, each = nrow(Q))
  -0.5 * (mo$n * log(2 * pi * v) + Q / v)
}

# The Gaussian M-step from the moments: the same weighted least-squares step
# and closed-form variances as .mr_fit_outcome(), with Rp the person-level
# class weights.
.mr_fit_gauss_mom <- function(mm, s, par, Rp) {
  K <- mm$n_components
  mo <- s$mom
  q <- mo$q; pb <- mo$pb; ps <- mo$ps
  A <- crossprod(mo$W, Rp)                         # q^2 x K, centred coordinates
  Tm <- diag(q)
  if (!is.na(mo$j0)) Tm[, mo$j0] <- Tm[, mo$j0] + mo$mu
  xb <- seq_len(pb); xs <- pb + seq_len(ps)
  ib <- function(k) (k - 1L) * pb + seq_len(pb)
  is <- K * pb + seq_len(ps)
  p <- K * pb + ps
  H <- matrix(0, p, p); rhs <- numeric(p)
  for (k in seq_len(K)) {
    Ak <- Tm %*% matrix(A[, k], q) %*% t(Tm) / par$sigma2[k]
    H[ib(k), ib(k)] <- Ak[xb, xb]
    rhs[ib(k)] <- Ak[xb, q]
    if (ps) {
      H[ib(k), is] <- Ak[xb, xs]
      H[is, ib(k)] <- Ak[xs, xb]
      H[is, is] <- H[is, is] + Ak[xs, xs]
      rhs[is] <- rhs[is] + Ak[xs, q]
    }
  }
  theta <- c(as.vector(t(par$beta)), par$gamma)
  d <- tryCatch(solve(H + diag(1e-10 * max(1, max(abs(diag(H)))), p),
                      rhs - H %*% theta), error = function(e) NULL)
  if (!is.null(d) && all(is.finite(d))) theta <- theta + as.vector(d)
  par$beta[] <- matrix(theta[seq_len(K * pb)], K, pb, byrow = TRUE)
  if (ps) par$gamma[] <- theta[is]

  a  <- .bayes_alpha(mm, "variances")
  Ct <- .mr_mom_coef(mo, par)
  rss <- vapply(seq_len(K), function(k)
    max(drop(crossprod(Ct[, k], matrix(A[, k], q) %*% Ct[, k])), 0), numeric(1))
  nk <- colSums(Rp * mo$n)
  v <- if (s$var_shared) rep((sum(rss) + a * s$s2) / (sum(nk) + a), K)
       else (rss + (a / K) * s$s2) / (nk + a / K)
  par$sigma2 <- pmax(v, 1e-10 * max(s$s2, 1e-12))
  par
}

# Per-person score sums of a Gaussian outcome from the moments, laid out as
# .qn_mixreg_scores() aggregates them: class k's block [u Xb, u Xs, variance
# term], u = (y - eta) / sigma2_k.
.mr_mom_scores <- function(mo, par) {
  K <- nrow(par$beta)
  q <- mo$q; pb <- mo$pb; ps <- mo$ps
  Ct <- .mr_mom_coef(mo, par)
  wd <- pb + ps + 1L
  out <- matrix(0, nrow(mo$W), K * wd)
  for (k in seq_len(K)) {
    V <- mo$W %*% kronecker(Ct[, k, drop = FALSE], diag(q))   # W~_i c~, n x q
    Q <- pmax(as.vector(V %*% Ct[, k]), 0)
    # W_i c = T (W~_i c~): add mu times the intercept entry
    Wc <- if (is.na(mo$j0)) V[, seq_len(pb + ps), drop = FALSE] else
      V[, seq_len(pb + ps), drop = FALSE] +
        outer(V[, mo$j0], mo$mu[seq_len(pb + ps)])
    c0 <- (k - 1L) * wd
    out[, c0 + seq_len(pb + ps)] <- Wc / par$sigma2[k]
    out[, c0 + wd] <- Q / par$sigma2[k] - mo$n
  }
  out
}

.mr_eta <- function(s, par, k)
  as.vector(s$Xb %*% par$beta[k, ]) +
    (if (ncol(s$Xs)) as.vector(s$Xs %*% par$gamma) else 0)

# Every class's linear predictor on the observed rows, N_obs x K, from one
# matrix product per design.
.mr_eta_obs <- function(s, par) {
  E <- s$Xb[s$obs, , drop = FALSE] %*% t(par$beta)
  if (ncol(s$Xs)) E <- E + as.vector(s$Xs[s$obs, , drop = FALSE] %*% par$gamma)
  E
}

# Row log-densities of one outcome, observed rows only, N_obs x K.
.mr_row_logdens <- function(s, par, K) {
  y <- s$y[s$obs]
  pt <- .mr_pts(s)
  if (!is.null(pt)) {
    E <- .mr_eta_pts(pt, par)
    B <- if (s$family == "binomial") .log1pexp(E) else exp(E)
    L <- y * E[pt$g, , drop = FALSE] - B[pt$g, , drop = FALSE]
    return(if (s$family == "poisson") L - lgamma(y + 1) else L)
  }
  E <- .mr_eta_obs(s, par)
  switch(s$family,
    gaussian = {
      v <- rep(par$sigma2, each = length(y))
      -0.5 * (log(2 * pi * v) + (y - E)^2 / v)
    },
    binomial = y * E - .log1pexp(E),
    poisson  = y * E - exp(E) - lgamma(y + 1),
    negbin   = vapply(seq_len(K), function(k)
      .nb_log_dens(y, exp(E[, k]), par$alpha[k]), numeric(length(y))))
}

.log1pexp <- function(x) {
  out <- log1p(exp(pmin(x, 35)))
  big <- x > 35
  out[big] <- x[big]
  out
}

#' @exportS3Method
log_likelihood.mixreg <- function(model_state, X, ...) {
  sp <- model_state$spec
  K  <- model_state$n_components
  L  <- matrix(0, sp$n_persons, K)
  for (o in names(sp$out)) {
    s <- sp$out[[o]]
    if (!any(s$obs)) next
    L <- L + if (!is.null(s$mom))
      .mr_mom_logdens(s$mom, model_state$parameters$out[[o]]) else
      if (s$family %in% .mr_cat_families)
      .mr_agg(.mr_cache_get(model_state, o)$ll %||%
                .mr_cat_logdens(s, model_state$parameters$out[[o]], K), s$plan) else
      .mr_agg(matrix(.mr_row_logdens(s, model_state$parameters$out[[o]], K),
                     ncol = K), s$plan)
  }
  L[as.integer(X[, 1L]), , drop = FALSE]
}

# The residual variances (gaussian) or dispersions (negbin) an outcome has.
.mr_n_extra <- function(s, K)
  switch(s$family,
         gaussian = if (s$var_shared) 1L else K,
         negbin   = if (s$disp_shared) 1L else K,
         0L)

#' @exportS3Method
n_parameters.mixreg <- function(model_state, ...) {
  K <- model_state$n_components
  sum(vapply(model_state$spec$out, function(s)
    K * length(s$bnames) + length(s$gnames) + .mr_n_extra(s, K), numeric(1)))
}

# Each class's prior pseudo-observation weight on the observed rows of a
# binomial, count or categorical outcome, one value per observed row (or 0
# when the prior is off). A class gains alpha / K pseudo-cases at the pooled
# mean m, spread evenly over the outcome's distinct design points (the
# distinct rows of its design among the observed rows), each point's share
# split evenly over the rows on it. This is the latent class growth prior of
# .lcga_prior_rows(), whose design points are the occasions observed at
# least once, so the two fit one model to one answer. With a continuous
# predictor every row is its own point and carries alpha / (K N); where rows
# share a point in unequal numbers (missing occasions, a hazard's risk set
# thinning after each event) a point is not weighted by how many rows happen
# to fall on it, so the prior does not lean towards the ages or periods
# that happen to be observed most often (RECORDS "A15: the prior sits on
# design points"). A count's weight is further divided by m (the gamma prior
# adding alpha / K events at the pooled rate).
.mr_prior_weight <- function(mm, s) {
  cnt <- s$family %in% c("poisson", "negbin")
  a <- if (s$family == "gaussian") 0 else if (cnt) .bayes_alpha(mm, "poisson")
       else .bayes_alpha(mm, "categorical")
  U <- sum(s$obs)
  if (a <= 0 || U == 0L || (cnt && s$m[1L] <= 0)) return(0)
  sh <- s$pshare
  if (length(sh) != U) sh <- .mr_point_share(s)
  c0 <- (a / mm$n_components) * sh
  if (cnt) c0 / s$m else c0
}

# Each observed row's share of its outcome's design points, 1 / (P r): P the
# number of distinct design rows among the observed rows, r the number of
# observed rows on this row's point. The shares sum to one.
.mr_point_share <- function(s) {
  g <- .mr_point_index(s)
  if (!length(g)) return(numeric(0))
  P <- max(g)
  1 / (P * tabulate(g, P)[g])
}

# Each observed row's design point, numbered 1, 2, ... in order of first
# appearance: rows with the same by-class and shared terms share a point.
.mr_point_index <- function(s) {
  D <- cbind(s$Xb[s$obs, , drop = FALSE], s$Xs[s$obs, , drop = FALSE])
  if (!nrow(D)) return(integer(0))
  key <- if (ncol(D)) do.call(paste, c(lapply(seq_len(ncol(D)), function(j)
    sprintf("%.15g", D[, j])), sep = "|")) else rep("", nrow(D))
  match(key, unique(key))
}

# A binomial or Poisson outcome whose observed rows fall on few design points
# (a hazard's periods, a grid of occasions) is fitted on the points: its
# log-likelihood in a class is sum_j (Y_j eta_j - W_j b(eta_j)), with W_j the
# class weight on point j's rows and Y_j their weighted outcome sum, so the
# M-step's Newton iterations and the per-row densities need one evaluation
# per point instead of one per row. This is exact; only the order of the
# arithmetic changes. Used when there are at most half as many points as
# rows. On the A15 hazard set P4 (39,782 rows, 10 points) the M-step's share
# of the fit fell from 80% to a few percent (RECORDS "Mixture regression on
# design points").
.mr_points <- function(s) {
  if (isFALSE(getOption("mixtureEM.mr_points", TRUE)) ||
      !s$family %in% c("binomial", "poisson")) return(NULL)
  U <- sum(s$obs)
  if (U < 2L) return(NULL)
  g <- .mr_point_index(s)
  P <- max(g)
  if (P > U / 2) return(NULL)
  first <- match(seq_len(P), g)
  list(g = g, P = P,
       Xb = s$Xb[s$obs, , drop = FALSE][first, , drop = FALSE],
       Xs = s$Xs[s$obs, , drop = FALSE][first, , drop = FALSE])
}

# The outcome's design points, or NULL when it has none or they were built
# on other rows than the spec now holds (new data, a redrawn sample).
.mr_pts <- function(s) {
  p <- s$pts
  if (is.null(p) || length(p$g) != sum(s$obs)) NULL else p
}

# Per-row prior weights (.mr_prior_weight()) summed onto the design points.
.mr_point_weight <- function(cp, p) {
  if (length(cp) == 1L) cp * tabulate(p$g, p$P)
  else as.vector(rowsum(cp, p$g, reorder = TRUE))
}

# A design-point linear predictor, P x K.
.mr_eta_pts <- function(p, par) {
  E <- p$Xb %*% t(par$beta)
  if (ncol(p$Xs)) E <- E + as.vector(p$Xs %*% par$gamma)
  E
}

# The log-prior of the measurement part (class sizes are priced by the core).
.mr_log_prior <- function(mm) {
  K <- mm$n_components
  val <- 0
  for (o in names(mm$spec$out)) {
    s <- mm$spec$out[[o]]
    par <- mm$parameters$out[[o]]
    if (s$family == "gaussian") {
      a <- .bayes_alpha(mm, "variances")
      if (a > 0) {
        v <- rep_len(par$sigma2, K)
        val <- val - 0.5 * (a / K) * sum(log(v) + s$s2 / v)
      }
      next
    }
    cp <- .mr_prior_weight(mm, s)
    if (!any(cp > 0)) next
    if (s$family %in% .mr_cat_families) {
      ch <- .mr_cache_get(mm, o)
      if (!is.null(ch)) { val <- val + ch$lp; next }
      for (k in seq_len(K))
        val <- val + sum(cp * .mr_cat_prior_eval(s$family, .mr_cat_E(s, par, k),
                                                 s$m, 0L)$ll)
      next
    }
    pt <- .mr_pts(s)
    if (!is.null(pt)) {
      E <- .mr_eta_pts(pt, par)
      cpp <- .mr_point_weight(cp, pt)
      val <- val + sum(cpp * if (s$family == "binomial")
        s$m * E - .log1pexp(E) else s$m * E - exp(E))
      next
    }
    for (k in seq_len(K)) {
      eta <- .mr_eta(s, par, k)[s$obs]
      val <- val + sum(cp * if (s$family == "binomial")
        s$m * eta - .log1pexp(eta) else s$m * eta - exp(eta))
    }
  }
  val
}

# The measurement prior's gradient and the diagonal of its curvature in
# .qn_pack_mixreg()'s order (the analytic gradient the finish climbs with and
# the standard errors difference, .qn_mm_prior_builder(), R/qn_scores.R).
# Per class, the pseudo-rows' terms are those of .mr_log_prior(): a
# categorical outcome's through the same maps as its M-step, a binomial or
# count outcome's cp (m - mu) on its design, and a Gaussian outcome's
# variance prior on the log-sd scale. A dispersion has no prior.
.mr_prior_gh <- function(mm) {
  K <- mm$n_components
  g <- h <- list()
  for (o in names(mm$spec$out)) {
    s <- mm$spec$out[[o]]; par <- mm$parameters$out[[o]]
    nb <- length(s$bnames); ng <- length(s$gnames)
    gb <- hb <- matrix(0, K, nb); gs <- hs <- numeric(ng)
    cp <- .mr_prior_weight(mm, s)
    if (any(cp > 0)) for (k in seq_len(K)) {
      if (s$family %in% .mr_cat_families) {
        e <- .mr_cat_prior_eval(s$family, .mr_cat_E(s, par, k), s$m, 2L)
        gh <- if (s$family == "ordinal")
          .mr_cat_gh_tri(s, cp * e$G, cp * e$Hd, cp * e$Ho, nb + ng)
        else .mr_cat_gh(s, cp * e$G, cp * e$H, nb + ng)
        gk <- gh$g; hk <- diag(gh$H)
      } else {
        ob <- s$obs
        pt <- .mr_pts(s)
        if (!is.null(pt)) {
          Xb <- pt$Xb; Xs <- pt$Xs; c0 <- .mr_point_weight(cp, pt)
        } else {
          Xb <- s$Xb[ob, , drop = FALSE]; Xs <- s$Xs[ob, , drop = FALSE]; c0 <- cp
        }
        eta <- as.vector(Xb %*% par$beta[k, ]) +
          if (ncol(Xs)) as.vector(Xs %*% par$gamma) else 0
        mu <- if (s$family == "binomial") stats::plogis(eta) else exp(eta)
        u <- c0 * (s$m - mu)
        v <- c0 * if (s$family == "binomial") mu * (1 - mu) else mu
        gk <- c(crossprod(Xb, u), crossprod(Xs, u))
        hk <- -c(colSums(v * Xb^2), colSums(v * Xs^2))
      }
      gb[k, ] <- gk[seq_len(nb)]; hb[k, ] <- hk[seq_len(nb)]
      gs <- gs + gk[nb + seq_len(ng)]; hs <- hs + hk[nb + seq_len(ng)]
    }
    g <- c(g, list(as.vector(gb), gs)); h <- c(h, list(as.vector(hb), hs))
    if (s$family == "gaussian") {
      a <- .bayes_alpha(mm, "variances")
      v <- if (s$var_shared) par$sigma2[1L] else rep_len(par$sigma2, K)
      wt <- if (s$var_shared) a else a / K
      g <- c(g, list(-wt * (1 - s$s2 / v))); h <- c(h, list(-2 * wt * s$s2 / v))
    }
    if (s$family == "negbin") {
      n0 <- if (s$disp_shared) 1L else K
      g <- c(g, list(numeric(n0))); h <- c(h, list(numeric(n0)))
    }
  }
  list(g = unlist(g), h = unlist(h))
}

#' @exportS3Method
init_params.mixreg <- function(model_state, X, resp, random_state = NULL, ...) {
  if (!is.null(random_state)) set.seed(random_state)
  K  <- model_state$n_components
  n  <- nrow(X)
  sp <- model_state$spec
  # Starting point for the M-step's Newton iterations: the pooled level on the
  # link scale, nothing else.
  model_state$parameters$out <- lapply(sp$out, function(s) {
    if (s$family %in% .mr_cat_families) return(.mr_cat_start(s, K))
    link0 <- switch(s$family, gaussian = s$m, negbin = log(max(s$m, 0.01)),
                    binomial = stats::qlogis(min(max(s$m, 0.01), 0.99)),
                    poisson = log(max(s$m, 0.01)))
    beta <- matrix(0, K, ncol(s$Xb), dimnames = list(NULL, colnames(s$Xb)))
    if ("(Intercept)" %in% colnames(s$Xb)) beta[, "(Intercept)"] <- link0
    list(beta = beta, gamma = stats::setNames(numeric(ncol(s$Xs)), colnames(s$Xs)),
         sigma2 = if (s$family == "gaussian") rep(max(s$s2, 1e-6), K),
         # moment start for the dispersion: Var = m + alpha m^2
         alpha = if (s$family == "negbin")
           rep(min(max((s$s2 - s$m) / max(s$m, 0.01)^2, 0.05), 10), K))
  })
  # A random hard partition of the people, then one M-step from it.
  cl <- sample.int(K, n, replace = TRUE)
  R  <- matrix(0, n, K)
  R[cbind(seq_len(n), cl)] <- 1
  model_state <- m_step(model_state, X, R)
  model_state
}

#' @exportS3Method
m_step.mixreg <- function(model_state, X, resp, weights = NULL, ...) {
  sp <- model_state$spec
  K  <- model_state$n_components
  Rw <- if (is.null(weights)) resp else resp * weights
  idx <- as.integer(X[, 1L])
  Rp <- if (length(idx) == sp$n_persons && !is.unsorted(idx) && idx[1L] == 1L &&
            idx[length(idx)] == sp$n_persons) Rw
        else .mr_person_sum(Rw, idx, sp$n_persons)
  for (o in names(sp$out))
    model_state$parameters$out[[o]] <- if (!is.null(sp$out[[o]]$mom))
      .mr_fit_gauss_mom(model_state, sp$out[[o]], model_state$parameters$out[[o]], Rp) else
      if (sp$out[[o]]$family %in% .mr_cat_families)
      .mr_fit_cat(model_state, sp$out[[o]], model_state$parameters$out[[o]],
                  Rp[sp$pid, , drop = FALSE], o) else
      .mr_fit_outcome(model_state, sp$out[[o]], model_state$parameters$out[[o]],
                      Rp[sp$pid, , drop = FALSE])
  model_state
}

# One outcome's M-step: Newton on the class-weighted GLM with class-specific
# and shared coefficients solved jointly, then the residual variances in
# closed form. For a Gaussian outcome the coefficient step is exact at the
# current variances (one weighted least-squares solve), so this is an ECM
# step; a negative binomial one takes one step. Binomial and Poisson
# outcomes have their own M-step, .mr_fit_glm().
.mr_fit_outcome <- function(mm, s, par, Rr) {
  if (s$family %in% c("binomial", "poisson")) return(.mr_fit_glm(mm, s, par, Rr))
  K  <- mm$n_components
  ob <- s$obs
  y  <- s$y[ob]
  Xb <- s$Xb[ob, , drop = FALSE]
  Xs <- s$Xs[ob, , drop = FALSE]
  R  <- Rr[ob, , drop = FALSE]
  pb <- ncol(Xb); ps <- ncol(Xs)
  cp <- .mr_prior_weight(mm, s)
  gauss <- s$family == "gaussian"
  theta <- c(as.vector(t(par$beta)), par$gamma)    # class blocks, then shared
  ib <- function(k) (k - 1L) * pb + seq_len(pb)
  is <- K * pb + seq_len(ps)

  obj <- function(th) {
    v <- 0
    for (k in seq_len(K)) {
      eta <- as.vector(Xb %*% th[ib(k)]) + if (ps) as.vector(Xs %*% th[is]) else 0
      v <- v + switch(s$family,
        gaussian = -0.5 * sum(R[, k] * (y - eta)^2) / par$sigma2[k],
        negbin   = {
          a <- par$alpha[k]
          sum(R[, k] * (if (a > 1e-12) y * eta - (y + 1 / a) * log1p(a * exp(eta))
                        else y * eta - exp(eta))) +
            sum(cp * (s$m * eta - exp(eta)))
        })
    }
    v
  }
  # A negative binomial outcome takes one Newton step per EM iteration, a
  # generalised EM step as .mr_fit_cat()'s: on A41 set S11 the same maximum
  # in half the time of iterating to convergence (its dispersion is updated
  # below at the new rates either way).
  for (it in 1L) {
    p <- length(theta)
    g <- numeric(p); H <- matrix(0, p, p)
    for (k in seq_len(K)) {
      eta <- as.vector(Xb %*% theta[ib(k)]) + if (ps) as.vector(Xs %*% theta[is]) else 0
      if (gauss) {
        u <- R[, k] * (y - eta) / par$sigma2[k]
        v <- R[, k] / par$sigma2[k]
      } else {
        mu <- exp(eta)
        dn <- 1 + par$alpha[k] * mu
        u <- R[, k] * (y - mu) / dn + cp * (s$m - mu)
        v <- R[, k] * mu / dn + cp * mu
      }
      g[ib(k)] <- crossprod(Xb, u)
      H[ib(k), ib(k)] <- crossprod(Xb, v * Xb)
      if (ps) {
        g[is] <- g[is] + crossprod(Xs, u)
        Hbs <- crossprod(Xb, v * Xs)
        H[ib(k), is] <- Hbs
        H[is, ib(k)] <- t(Hbs)
        H[is, is] <- H[is, is] + crossprod(Xs, v * Xs)
      }
    }
    # A tiny ridge keeps an emptied class (no weight left) solvable; it moves
    # nothing where the information is positive.
    d <- tryCatch(solve(H + diag(1e-10 * max(1, max(abs(diag(H)))), p), g),
                  error = function(e) NULL)
    if (is.null(d) || any(!is.finite(d))) break
    if (gauss) { theta <- theta + d; break }
    f0 <- obj(theta); step <- 1
    repeat {
      cand <- theta + step * d
      f1 <- obj(cand)
      if (is.finite(f1) && f1 >= f0 - 1e-12) break
      step <- step / 2
      if (step < 1e-8) { cand <- theta; break }
    }
    theta <- cand
    if (max(abs(step * d)) < 1e-9) break
  }
  par$beta[] <- matrix(theta[seq_len(K * pb)], K, pb, byrow = TRUE)
  if (ps) par$gamma[] <- theta[is]

  if (gauss) {
    a  <- .bayes_alpha(mm, "variances")
    rss <- nk <- numeric(K)
    for (k in seq_len(K)) {
      eta <- as.vector(Xb %*% par$beta[k, ]) + if (ps) as.vector(Xs %*% par$gamma) else 0
      rss[k] <- sum(R[, k] * (y - eta)^2)
      nk[k]  <- sum(R[, k])
    }
    v <- if (s$var_shared) rep((sum(rss) + a * s$s2) / (sum(nk) + a), K)
         else (rss + (a / K) * s$s2) / (nk + a / K)
    par$sigma2 <- pmax(v, 1e-10 * max(s$s2, 1e-12))
  }
  if (s$family == "negbin") {
    # the dispersion by a one-dimensional search at the new rates
    Mu <- vapply(seq_len(K), function(k) exp(as.vector(Xb %*% par$beta[k, ]) +
      if (ps) as.vector(Xs %*% par$gamma) else 0), numeric(length(y)))
    Mu <- matrix(Mu, ncol = K)
    par$alpha <- if (s$disp_shared)
      rep(.mr_nb_alpha_fit(rep(y, K), as.vector(Mu), as.vector(R)), K)
    else vapply(seq_len(K), function(k) .mr_nb_alpha_fit(y, Mu[, k], R[, k]), numeric(1))
  }
  par
}

# The M-step of a binomial or Poisson outcome: Newton iterated to convergence
# on the class-weighted GLM, b(eta) = log(1 + e^eta) or e^eta, with the
# prior's pseudo-cases at the pooled mean m. It runs on the outcome's design
# points when it has them (.mr_points(): W the class weights summed per
# point, Y the weighted outcome sums) and on its rows otherwise (W = R,
# Y = R y): the objective, gradient and curvature are the same sums either
# way. Without shared terms the classes do not share a parameter, so each
# class is solved on its own, its line search evaluating that class alone.
.mr_fit_glm <- function(mm, s, par, Rr) {
  K  <- mm$n_components
  ob <- s$obs
  y  <- s$y[ob]
  R  <- Rr[ob, , drop = FALSE]
  cp <- .mr_prior_weight(mm, s)
  pt <- .mr_pts(s)
  if (!is.null(pt)) {
    A  <- rowsum(cbind(R, R * y), pt$g, reorder = TRUE)
    W  <- A[, seq_len(K), drop = FALSE]
    Y  <- A[, K + seq_len(K), drop = FALSE]
    cv <- .mr_point_weight(cp, pt)
    Xb <- pt$Xb; Xs <- pt$Xs
  } else {
    W  <- R; Y <- R * y; cv <- cp
    Xb <- s$Xb[ob, , drop = FALSE]; Xs <- s$Xs[ob, , drop = FALSE]
  }
  bin <- s$family == "binomial"
  m   <- s$m
  pri <- any(cv > 0)
  pb <- ncol(Xb); ps <- ncol(Xs)
  # class k's objective at its linear predictor
  fk <- function(k, eta) {
    b <- if (bin) .log1pexp(eta) else exp(eta)
    sum(Y[, k] * eta - W[, k] * b) + if (pri) sum(cv * (m * eta - b)) else 0
  }
  # class k's working score u and weight v: gradient X'u, curvature X'(v X)
  uv <- function(k, eta) {
    mu <- if (bin) stats::plogis(eta) else exp(eta)
    vm <- if (bin) mu * (1 - mu) else mu
    list(u = Y[, k] - W[, k] * mu + if (pri) cv * (m - mu) else 0,
         v = (W[, k] + cv) * vm)
  }
  # A tiny ridge keeps an emptied class (no weight left) solvable; it moves
  # nothing where the information is positive.
  solve_r <- function(H, g)
    tryCatch(solve(H + diag(1e-10 * max(1, max(abs(diag(H)))), length(g)), g),
             error = function(e) NULL)
  gam <- if (ps) par$gamma else numeric(0)
  sh  <- if (ps) as.vector(Xs %*% gam) else 0

  if (!ps) {
    for (k in seq_len(K)) {
      th  <- par$beta[k, ]
      eta <- as.vector(Xb %*% th)
      f0  <- fk(k, eta)
      for (it in seq_len(50L)) {
        q <- uv(k, eta)
        d <- solve_r(crossprod(Xb, q$v * Xb), as.vector(crossprod(Xb, q$u)))
        if (is.null(d) || any(!is.finite(d))) break
        step <- 1
        repeat {
          cand <- th + step * d
          ec <- as.vector(Xb %*% cand)
          f1 <- fk(k, ec)
          if (is.finite(f1) && f1 >= f0 - 1e-12) break
          step <- step / 2
          if (step < 1e-8) { cand <- th; ec <- eta; f1 <- f0; break }
        }
        th <- cand; eta <- ec; f0 <- f1
        if (max(abs(step * d)) < 1e-9) break
      }
      par$beta[k, ] <- th
    }
    return(par)
  }

  # Shared terms tie the classes: one joint Newton step over every class's
  # block and the shared block.
  theta <- c(as.vector(t(par$beta)), gam)
  ib <- function(k) (k - 1L) * pb + seq_len(pb)
  is <- K * pb + seq_len(ps)
  etas <- function(th) {
    sh <- as.vector(Xs %*% th[is])
    lapply(seq_len(K), function(k) as.vector(Xb %*% th[ib(k)]) + sh)
  }
  obj <- function(E) sum(vapply(seq_len(K), function(k) fk(k, E[[k]]), 0))
  E  <- etas(theta)
  f0 <- obj(E)
  p  <- length(theta)
  for (it in seq_len(50L)) {
    g <- numeric(p); H <- matrix(0, p, p)
    for (k in seq_len(K)) {
      q <- uv(k, E[[k]])
      g[ib(k)] <- crossprod(Xb, q$u)
      H[ib(k), ib(k)] <- crossprod(Xb, q$v * Xb)
      g[is] <- g[is] + crossprod(Xs, q$u)
      Hbs <- crossprod(Xb, q$v * Xs)
      H[ib(k), is] <- Hbs
      H[is, ib(k)] <- t(Hbs)
      H[is, is] <- H[is, is] + crossprod(Xs, q$v * Xs)
    }
    d <- solve_r(H, g)
    if (is.null(d) || any(!is.finite(d))) break
    step <- 1
    repeat {
      cand <- theta + step * d
      Ec <- etas(cand)
      f1 <- obj(Ec)
      if (is.finite(f1) && f1 >= f0 - 1e-12) break
      step <- step / 2
      if (step < 1e-8) { cand <- theta; Ec <- E; f1 <- f0; break }
    }
    theta <- cand; E <- Ec; f0 <- f1
    if (max(abs(step * d)) < 1e-9) break
  }
  par$beta[] <- matrix(theta[seq_len(K * pb)], K, pb, byrow = TRUE)
  par$gamma[] <- theta[is]
  par
}

# A parametric bootstrap replicate (blrt()): each person's outcomes drawn
# afresh from their class `classes[i]` on the rows and in the cells the fit
# observed, the predictors held as they are. Keeping the observed cells keeps
# the missing-data pattern, and for person-period data each person's rows at
# risk. Returns the person index carrying the new spec as `mr_spec`.
.mr_draw <- function(mm, classes) {
  sp <- mm$spec
  K <- mm$n_components
  if (length(classes) != sp$n_persons)
    stop(sprintf(paste0("A mixture regression's replicate has one person per fitted ",
                        "person (%d requested, %d fitted)."), length(classes),
                 sp$n_persons), call. = FALSE)
  for (o in names(sp$out)) {
    s <- sp$out[[o]]; par <- mm$parameters$out[[o]]
    ob <- which(s$obs)
    kr <- classes[sp$pid[ob]]
    y <- s$y
    t <- s
    t$x_ok <- s$obs
    if (s$family %in% .mr_cat_families) {
      P <- .mr_class_means(t, par, K)
      for (k in seq_len(K)) {
        r <- ob[kr == k]
        if (!length(r)) next
        Pk <- P[[k]][r, , drop = FALSE]
        u <- stats::runif(length(r))
        j <- 1L + rowSums(u > t(apply(Pk, 1L, cumsum))[, -ncol(Pk), drop = FALSE])
        y[r] <- s$levels[j]
      }
    } else {
      M <- .mr_class_means(t, par, K)[cbind(ob, kr)]
      y[ob] <- switch(s$family,
        gaussian = M + stats::rnorm(length(ob)) * sqrt(par$sigma2[kr]),
        binomial = stats::rbinom(length(ob), 1L, M),
        poisson  = stats::rpois(length(ob), M),
        negbin   = stats::rnbinom(length(ob), mu = M, size = 1 / pmax(par$alpha[kr], 1e-12)))
    }
    s$y <- y
    # the moments, plans and category layout are rebuilt by mixreg_model()
    s$mom <- NULL
    sp$out[[o]] <- s
  }
  X <- matrix(as.numeric(seq_len(sp$n_persons)), ncol = 1L,
              dimnames = list(NULL, "person"))
  attr(X, "mr_spec") <- sp
  X
}

# Class re-ordering (sort_model_classes()).
.mr_permute <- function(mm, ord) {
  for (o in names(mm$parameters$out)) {
    p <- mm$parameters$out[[o]]
    p$beta <- p$beta[ord, , drop = FALSE]
    if (!is.null(p$sigma2)) p$sigma2 <- p$sigma2[ord]
    if (!is.null(p$alpha)) p$alpha <- p$alpha[ord]
    mm$parameters$out[[o]] <- p
  }
  mm
}

# ------------------------------------------------------------------------------
# Packing for the Newton-type finish and the standard errors
# ------------------------------------------------------------------------------
# Per outcome: the class-specific coefficients (class fastest), the shared
# coefficients, then the residual standard deviations as logs (one per class,
# or one when shared), or a negative binomial's dispersions as logs.

.qn_pack_mixreg <- function(ms) {
  parts <- list()
  for (o in names(ms$spec$out)) {
    s <- ms$spec$out[[o]]; p <- ms$parameters$out[[o]]
    parts <- c(parts, list(.qn_part(as.vector(p$beta), "free")))
    if (length(p$gamma)) parts <- c(parts, list(.qn_part(p$gamma, "free")))
    if (s$family == "gaussian")
      parts <- c(parts, list(.qn_part(0.5 * log(if (s$var_shared) p$sigma2[1L]
                                                else p$sigma2), "scale")))
    # A dispersion may go to the Poisson boundary, which is not a collapse,
    # so it is not a `scale` coordinate.
    if (s$family == "negbin")
      parts <- c(parts, list(.qn_part(log(pmax(if (s$disp_shared) p$alpha[1L]
                                               else p$alpha, 1e-10)), "free")))
  }
  .qn_join(parts)
}

.qn_unpack_mixreg <- function(ms, par) {
  K <- ms$n_components
  pos <- 0L
  take <- function(n) { v <- par[pos + seq_len(n)]; pos <<- pos + n; v }
  for (o in names(ms$spec$out)) {
    s <- ms$spec$out[[o]]; p <- ms$parameters$out[[o]]
    p$beta[] <- take(length(p$beta))
    if (length(p$gamma)) p$gamma[] <- take(length(p$gamma))
    if (s$family == "gaussian")
      p$sigma2 <- rep_len(exp(2 * take(if (s$var_shared) 1L else K)), K)
    if (s$family == "negbin")
      p$alpha <- rep_len(exp(take(if (s$disp_shared) 1L else K)), K)
    ms$parameters$out[[o]] <- p
  }
  ms
}

# Case scores in the packing's order: for each coordinate, the posterior-
# weighted sum over the person's rows of the row score in each class.
.qn_mixreg_scores <- function(ms, X, R) {
  sp <- ms$spec
  K  <- ms$n_components
  idx <- as.integer(X[, 1L])
  cols <- list()
  for (o in names(sp$out)) {
    s <- sp$out[[o]]; p <- ms$parameters$out[[o]]
    ob <- s$obs
    y <- s$y[ob]; Xb <- s$Xb[ob, , drop = FALSE]; Xs <- s$Xs[ob, , drop = FALSE]
    pb <- length(s$bnames); ps <- length(s$gnames)
    g <- s$family %in% c("gaussian", "negbin")   # a variance or dispersion term
    # Every class's row scores side by side, summed per person in one pass:
    # class k's block is [u_k Xb, u_k Xs, variance or dispersion term].
    wd <- pb + ps + g
    if (!is.null(s$mom)) {
      A <- .mr_mom_scores(s$mom, p)[idx, , drop = FALSE]
    } else {
      M <- matrix(0, length(y), K * wd)
      pt <- .mr_pts(s)
      Ep <- if (!is.null(pt)) .mr_eta_pts(pt, p)
      for (k in seq_len(K)) {
        c0 <- (k - 1L) * wd
        if (s$family %in% .mr_cat_families) {
          M[, c0 + seq_len(pb + ps)] <- .mr_cat_row_scores(s, p, k)
          next
        }
        eta <- if (!is.null(Ep)) Ep[pt$g, k] else as.vector(Xb %*% p$beta[k, ]) +
          if (ps) as.vector(Xs %*% p$gamma) else 0
        u <- switch(s$family, gaussian = (y - eta) / p$sigma2[k],
                    binomial = y - stats::plogis(eta), poisson = y - exp(eta),
                    negbin = (y - exp(eta)) / (1 + p$alpha[k] * exp(eta)))
        M[, c0 + seq_len(pb)] <- u * Xb
        if (ps) M[, c0 + pb + seq_len(ps)] <- u * Xs
        if (s$family == "gaussian") M[, c0 + wd] <- (y - eta)^2 / p$sigma2[k] - 1
        if (s$family == "negbin")
          M[, c0 + wd] <- .mr_nb_dlogalpha(y, exp(eta), p$alpha[k])
      }
      A <- .mr_agg(M, s$plan)[idx, , drop = FALSE]
    }
    # beta packed as.vector(K x pb): class fastest within each term
    B <- matrix(0, length(idx), K * pb)
    for (j in seq_len(pb)) for (k in seq_len(K))
      B[, (j - 1L) * K + k] <- R[, k] * A[, (k - 1L) * wd + j]
    cols <- c(cols, list(B))
    if (ps) {
      Ss <- 0
      for (k in seq_len(K))
        Ss <- Ss + R[, k] * A[, (k - 1L) * wd + pb + seq_len(ps), drop = FALSE]
      cols <- c(cols, list(Ss))
    }
    if (g) {
      Sv <- R * A[, (seq_len(K) - 1L) * wd + wd, drop = FALSE]
      shared <- if (s$family == "gaussian") s$var_shared else s$disp_shared
      cols <- c(cols, list(if (shared) matrix(rowSums(Sv)) else Sv))
    }
  }
  do.call(cbind, cols)
}

# The case scores and observed information of a mixture regression whose
# outcomes are all categorical, in closed form at the packed point: one
# evaluation per class instead of the 2p score passes of differencing the
# gradient (A41 set S12: 50,000 people, 17 parameters). NULL where it does not
# apply, and the caller differences.
#
# The observed information of sum_i log sum_k pi_ik f_ik is
#
#   - sum_i sum_k r_ik H_ik - sum_i (sum_k r_ik u_ik u_ik' - ubar_i ubar_i'),
#
# with u_ik the score of log(pi_ik f_ik) in every parameter, H_ik its Hessian
# and ubar_i = sum_k r_ik u_ik the case score. The class-k parts of u and H
# in the outcome's coefficients are those of the M-step (.mr_cat_gh(),
# .mr_cat_gh_tri()) at the posterior weights; for the class sizes or the
# class regression, u_ik is the score at a posterior putting the case in
# class k (as .gmm_closed_information() does) and the curvature is the
# multinomial logit's, which does not depend on the posteriors.
.mr_closed_information <- function(pr, X, w) {
  st <- pr$unpack(pr$par)
  mm <- st$mm
  if (!inherits(mm, "mixreg") || length(st$frozen) ||
      !all(vapply(mm$spec$out, function(s) s$family %in% .mr_cat_families, logical(1))))
    return(NULL)
  lay <- pr$lay
  K <- st$n_components
  reg <- isTRUE(lay$has_sm)
  if (reg && (!isTRUE(lay$sm_probs) || !inherits(st$sm, "covariate") ||
              !is.null(lay$idx$weights)))
    return(NULL)
  if (!reg && is.null(lay$idx$weights)) return(NULL)
  im <- lay$idx$mm
  io <- if (reg) lay$idx$sm else lay$idx$weights
  p <- length(pr$par)
  if (!identical(c(im, io), seq_len(p))) return(NULL)
  e <- .qn_mixture_estep(st, lay, X, if (reg) pr$Yp)
  R <- e$R; n <- nrow(R)
  sp <- mm$spec
  idx <- as.integer(X[, 1L])
  Wp <- .mr_person_sum(w * R, idx, sp$n_persons)   # each person's w r_ik
  pm <- length(im)
  U <- rep(list(matrix(0, n, pm)), K)
  Hm <- matrix(0, pm, pm)
  off <- 0L
  for (o in names(sp$out)) {
    s <- sp$out[[o]]; par <- st$mm$parameters$out[[o]]
    nb <- length(s$bnames); ng <- length(s$gnames); np <- nb + ng
    Wr <- Wp[sp$pid[s$obs], , drop = FALSE]
    for (k in seq_len(K)) {
      ev <- .mr_cat_eval_k(s, par, k, 2L)
      if (s$family == "ordinal") ev <- .mr_ord_dense(ev, s$ix)
      cols <- off + c((seq_len(nb) - 1L) * K + k, K * nb + seq_len(ng))
      U[[k]][, cols] <- .mr_agg(.mr_cat_scores_G(s, ev$G, np), s$plan)[idx, , drop = FALSE]
      gh <- if (s$family == "ordinal")
        .mr_cat_gh_tri(s, Wr[, k] * ev$G, Wr[, k] * ev$Hd, Wr[, k] * ev$Ho, np)
      else .mr_cat_gh(s, Wr[, k] * ev$G, Wr[, k] * ev$H, np)
      Hm[cols, cols] <- Hm[cols, cols] + gh$H
    }
    off <- off + K * nb + ng
  }
  if (off != pm) return(NULL)
  if (reg) {
    Uo <- lapply(seq_len(K), function(k) {
      Rk <- matrix(0, n, K); Rk[, k] <- 1
      .qn_sm_scores(st$sm, pr$Yp, Rk)
    })
    if (ncol(Uo[[1L]]) != length(io)) return(NULL)
    gs <- function(x) colSums(w * .qn_sm_scores(pr$unpack(x)$sm, pr$Yp, R))
    h  <- 1e-4 * pmax(1, abs(pr$par[io]))
    Ho <- vapply(seq_along(io), function(j) {
      a <- pr$par; a[io[j]] <- a[io[j]] + h[j]
      b <- pr$par; b[io[j]] <- b[io[j]] - h[j]
      (gs(a) - gs(b)) / (2 * h[j])
    }, numeric(length(io)))
    Ho <- matrix(Ho, length(io))
  } else {
    q <- st$weights[-K]
    Uo <- lapply(seq_len(K), function(k)
      matrix(rep(as.numeric(seq_len(K - 1L) == k) - q, each = n), n))
    Ho <- -sum(w) * (diag(q, K - 1L) - tcrossprod(q))
  }
  S <- 0; V <- 0
  for (k in seq_len(K)) {
    Uk <- cbind(U[[k]], Uo[[k]])
    S <- S + R[, k] * Uk
    V <- V + crossprod(sqrt(w * R[, k]) * Uk)
  }
  Hc <- matrix(0, p, p)
  Hc[im, im] <- Hm
  Hc[io, io] <- (Ho + t(Ho)) / 2
  info <- -(Hc + V - crossprod(sqrt(w) * S))
  dimnames(S) <- NULL
  list(S = S, info = (info + t(info)) / 2)
}

# The log-prior's curvature at `par` in closed form, in the shape
# .reported_prior_hessian() (R/gmm_se.R) returns: the full matrix `H` and the
# gradient `fd` the meat's variance term reads. Differencing the analytic
# gradient costs 2p prior passes over every row in every class (A41 set S12:
# 28 s of a 40 s standard-error step). The measurement part is block by
# block in .qn_pack_mixreg()'s order (the pseudo-rows' Hessian through the
# M-step's maps, a Gaussian variance prior on the log-sd scale, none on a
# dispersion); the class sizes' Dirichlet term is -a (diag(q) - q q') in the
# logits; the class regression's term is differenced over its own
# coordinates, a sum over the covariate rows only. NULL where it does not
# apply, and the caller differences.
.mr_reported_prior_hessian <- function(st, pr, X, par) {
  if (!inherits(st$mm, "mixreg")) return(NULL)
  cur <- pr$unpack(par)
  mm <- cur$mm
  lay <- pr$lay
  K <- cur$n_components
  p <- length(par)
  pg <- tryCatch(.qn_mixture_prior_grad(st, lay, X, pr$Yp, pr$wt), error = function(e) NULL)
  if (is.null(pg)) return(NULL)
  g0 <- tryCatch(pg(cur, par)$g, error = function(e) NULL)
  if (length(g0) != p || !all(is.finite(g0))) return(NULL)
  H <- matrix(0, p, p)
  im <- lay$idx$mm
  Hm <- matrix(0, length(im), length(im))
  off <- 0L
  for (o in names(mm$spec$out)) {
    s <- mm$spec$out[[o]]; prm <- mm$parameters$out[[o]]
    nb <- length(s$bnames); ng <- length(s$gnames); np <- nb + ng
    cp <- .mr_prior_weight(mm, s)
    if (any(cp > 0)) for (k in seq_len(K)) {
      cols <- off + c((seq_len(nb) - 1L) * K + k, K * nb + seq_len(ng))
      if (s$family %in% .mr_cat_families) {
        e <- .mr_cat_prior_eval(s$family, .mr_cat_E(s, prm, k), s$m, 2L)
        Hk <- if (s$family == "ordinal")
          .mr_cat_gh_tri(s, cp * e$G, cp * e$Hd, cp * e$Ho, np)$H
        else .mr_cat_gh(s, cp * e$G, cp * e$H, np)$H
      } else {
        ob <- s$obs
        eta <- .mr_eta(s, prm, k)[ob]
        mu <- if (s$family == "binomial") stats::plogis(eta) else exp(eta)
        v <- cp * if (s$family == "binomial") mu * (1 - mu) else mu
        D <- cbind(s$Xb[ob, , drop = FALSE], s$Xs[ob, , drop = FALSE])
        Hk <- -crossprod(D, v * D)
      }
      Hm[cols, cols] <- Hm[cols, cols] + Hk
    }
    off <- off + K * nb + ng
    if (s$family == "gaussian") {
      a <- .bayes_alpha(mm, "variances")
      v <- if (s$var_shared) prm$sigma2[1L] else rep_len(prm$sigma2, K)
      wt <- if (s$var_shared) a else a / K
      nv <- length(v)
      Hm[off + seq_len(nv), off + seq_len(nv)] <- diag(-2 * wt * s$s2 / v, nv)
      off <- off + nv
    }
    if (s$family == "negbin") off <- off + if (s$disp_shared) 1L else K
  }
  if (off != length(im)) return(NULL)
  H[im, im] <- Hm
  iw <- lay$idx$weights
  if (!is.null(iw)) {
    a <- .bayes_alpha(mm, "latent")
    q <- cur$weights[-K]
    if (length(iw) != K - 1L) return(NULL)
    H[iw, iw] <- if (a > 0) -a * (diag(q, K - 1L) - tcrossprod(q)) else 0
  }
  if (isTRUE(lay$has_sm)) {
    is <- lay$idx$sm
    smf <- .qn_sm_prior_builder(cur$sm, pr$Yp, pr$wt)
    gs <- function(x) smf(pr$unpack(x)$sm)$g
    if (length(gs(par)) != length(is)) return(NULL)
    h <- 1e-5 * pmax(1, abs(par[is]))
    Hs <- vapply(seq_along(is), function(j) {
      a <- par; a[is[j]] <- a[is[j]] + h[j]
      b <- par; b[is[j]] <- b[is[j]] - h[j]
      (gs(a) - gs(b)) / (2 * h[j])
    }, numeric(length(is)))
    H[is, is] <- (Hs + t(Hs)) / 2
  }
  covered <- c(im, iw, if (isTRUE(lay$has_sm)) lay$idx$sm)
  if (!identical(sort(covered), seq_len(p))) return(NULL)
  list(H = H, fd = g0)
}

# A class whose binomial or count coefficients have no finite maximum: the
# class puts its probability (or rate) at 0 on most of its rows -- a hazard
# class with no events in the early periods -- so the coefficients run off
# along a direction the data cannot pin down. Detected on the class's own
# information for that outcome, X' diag(r mu (1 - mu)) X (r mu for a count),
# scaled to a unit diagonal: a runaway class has a smallest eigenvalue near
# 1e-9, a well-estimated one far above 1e-6 even with correlated terms
# (A41 stress set S3: 6e-9 against 0.30). How small the eigenvalue gets
# depends on how far the fit ran along the ridge before it stopped (S13's
# class stopped at an intercept of -27 with 2e-5), so a direction is also
# lost when the data cannot pin it down: moving the class's coefficients
# along it until the linear predictor changes by 10 logits on some of the
# class's rows costs less than 0.5 in the class's posterior-weighted
# log-likelihood of that outcome (a likelihood ratio of 1, the data's
# one-standard-error interval is wider than 10 logits). As EM's bound gives
# LL(new) - LL(old) >= Q(new) - Q(old), the full likelihood loses even less.
# On S13 the runaway direction costs 0.26, the next 301; the weakest
# identified class (13 effective events) 4.4. Returns one row per flagged
# (outcome, class), with `n_lost`, the number of such directions.
.mr_runaway <- function(mm, R) {
  sp <- mm$spec
  K <- mm$n_components
  out <- data.frame(outcome = character(), class = integer(), n_lost = integer())
  Rr <- R[sp$pid, , drop = FALSE]
  for (o in names(sp$out)) {
    s <- sp$out[[o]]
    if (!s$family %in% c("binomial", "poisson", "negbin")) next
    p <- mm$parameters$out[[o]]
    Xb <- s$Xb[s$obs, , drop = FALSE]
    for (k in seq_len(K)) {
      eta <- .mr_eta(s, p, k)[s$obs]
      mu <- if (s$family == "binomial") stats::plogis(eta) else exp(eta)
      v <- Rr[s$obs, k] * switch(s$family, binomial = mu * (1 - mu),
                                 negbin = mu / (1 + p$alpha[k] * mu), mu)
      I <- crossprod(Xb, v * Xb)
      d <- sqrt(diag(I))
      nd <- if (any(!is.finite(d) | d <= 0)) ncol(Xb) else
        .mr_lost_directions(I, d, Xb, eta, Rr[s$obs, k], s, p$alpha[k])
      if (nd > 0L) out[nrow(out) + 1L, ] <- list(o, k, nd)
    }
  }
  out
}

# How many of a class's directions the data do not pin down (.mr_runaway()):
# from the smallest scaled-information eigenvalue up, each one below 1e-6 or
# whose 10-logit move costs less than 0.5 in the class's weighted
# log-likelihood; the count stops at the first identified direction.
.mr_lost_directions <- function(I, d, Xb, eta, w, s, alpha) {
  y <- s$y[s$obs]
  q <- function(e) sum(w * switch(s$family,
    binomial = y * e - log1p(exp(e)),
    poisson  = y * e - exp(e),
    negbin   = y * e - (y + 1 / alpha) * log1p(alpha * exp(e))))
  ev <- eigen(I / outer(d, d), symmetric = TRUE)
  act <- w > .01
  if (!any(act)) act <- rep(TRUE, length(w))
  q0 <- q(eta)
  n <- 0L
  for (j in rev(seq_along(ev$values))) {
    lost <- ev$values[j] < 1e-6
    if (!lost) {
      du <- drop(Xb %*% (ev$vectors[, j] / d))
      m <- max(abs(du[act]))
      lost <- is.finite(m) && m > 0 &&
        max(q(eta + du * (10 / m)), q(eta - du * (10 / m))) > q0 - 0.5
    }
    if (!lost) break
    n <- n + 1L
  }
  n
}

# The same, as a mask over the finish's packed coordinates (.qn_pack_mixreg()
# order): the last `n_lost` of a flagged class's class-specific coefficients
# for that outcome are held where the fit stopped and get no standard error,
# the rule latent class growth uses (.lcga_runaway()). Holding the whole
# block instead also holds the directions the data do identify (a hazard
# class's late periods), and the other classes' standard errors then come
# out too small: on S3, 0.19 against 0.25-0.26 for the intercept.
.mr_runaway_mask <- function(pr, fit) {
  out <- rep(FALSE, length(pr$par))
  mm <- pr$unpack(pr$par)$mm
  if (!inherits(mm, "mixreg") || is.null(fit$log_resp)) return(out)
  ra <- .mr_runaway(mm, exp(fit$log_resp))
  if (!nrow(ra)) return(out)
  K <- mm$n_components
  pos <- 0L
  for (o in names(mm$spec$out)) {
    s <- mm$spec$out[[o]]
    pb <- length(s$bnames)
    for (r in which(ra$outcome == o)) {
      j <- seq.int(pb - ra$n_lost[r] + 1L, pb)
      out[pr$lay$idx$mm[pos + (j - 1L) * K + ra$class[r]]] <- TRUE
    }
    pos <- pos + K * length(s$bnames) + length(s$gnames) + .mr_n_extra(s, K)
  }
  out
}

# ------------------------------------------------------------------------------
# Reporting
# ------------------------------------------------------------------------------

# Every reported parameter, in one table: coefficients per class (a shared
# coefficient repeated across the classes), residual variances, then the class
# sizes as logits and a one-step class regression.
.mr_reported <- function(fit, st, logits) {
  mm <- st$mm
  K  <- fit$n_components
  rows <- list()
  for (o in names(mm$spec$out)) {
    s <- mm$spec$out[[o]]; p <- mm$parameters$out[[o]]
    B <- p$beta
    rows[[length(rows) + 1L]] <- data.frame(
      parameter = "coefficient", item = paste0(o, ": ", rep(s$bnames, each = K)),
      class = rep(seq_len(K), ncol(B)), estimate = as.vector(B),
      stringsAsFactors = FALSE)
    if (length(p$gamma))
      rows[[length(rows) + 1L]] <- data.frame(
        parameter = "coefficient", item = paste0(o, ": ", rep(s$gnames, each = K)),
        class = rep(seq_len(K), length(p$gamma)), estimate = rep(p$gamma, each = K),
        stringsAsFactors = FALSE)
    if (s$family == "negbin")
      rows[[length(rows) + 1L]] <- data.frame(
        parameter = "dispersion", item = o, class = seq_len(K),
        estimate = p$alpha, stringsAsFactors = FALSE)
    if (s$family == "gaussian")
      rows[[length(rows) + 1L]] <- data.frame(
        parameter = "residual_variance", item = o, class = seq_len(K),
        estimate = p$sigma2, stringsAsFactors = FALSE)
  }
  tab <- do.call(rbind, rows)
  if (logits && K > 1L) {
    w <- pmax(st$weights, 1e-300)
    tab <- rbind(tab, data.frame(parameter = "class_logit",
                                 item = sprintf("log(p%d/p%d)", seq_len(K - 1L), K),
                                 class = seq_len(K - 1L),
                                 estimate = log(w[-K] / w[K]),
                                 stringsAsFactors = FALSE))
  }
  rbind(tab, .gmm_outcome_rows(fit, st))
}

.mr_estimates <- function(fit, se) {
  se <- .route_design_se(se, .fit_has_design(fit))
  v <- .reported_vcov(fit, .mr_reported, "mixture regression",
                      drop_walls = TRUE, prior = TRUE, se = se)
  V <- v[[se]]
  out <- v$table
  est <- out$estimate
  s <- if (is.null(V)) rep(NA_real_, length(est)) else sqrt(pmax(diag(V), 0))
  s[!is.na(s) & s < 1e-12 * pmax(1, abs(est))] <- NA_real_
  out$se <- s
  out$z <- est / s
  out$p_value <- 2 * stats::pnorm(-abs(out$z))
  rownames(out) <- NULL
  attr(out, "vcov") <- V
  out
}

#' @export
print.mixture_regression <- function(x, ...) {
  K <- x$n_components
  r <- x$regression
  cat(sprintf("Mixture regression: %d classes, %d people, %d rows\n", K,
              r$n_persons, r$n_rows))
  cat(sprintf("Outcomes: %s\n", paste(sprintf("%s (%s)", r$outcomes, r$families),
                                       collapse = ", ")))
  # After add_covariates()/add_outcome() the fit's metrics are the step-3
  # model's; the mixture regression's own are kept as step 1's.
  m <- x$step1_metrics %||% x$metrics
  cat(sprintf("Log-likelihood %.3f, %d parameters, BIC %.2f\n",
              m$ll, as.integer(m$n_params), m$bic))
  cat("Class sizes:", paste(sprintf("%.3f", x$weights), collapse = " "), "\n")
  sp <- r$splines
  if (!is.null(sp)) for (i in seq_len(nrow(sp)))
    cat(sprintf("Spline %s(%s) for %s: degree %d, inner knots %s; boundary %s\n",
                sp$type[i], sp$term[i], sp$outcome[i], sp$degree[i],
                if (nzchar(sp$knots[i])) sp$knots[i] else "none", sp$boundary[i]))
  cat("\n")
  for (o in names(x$mm$spec$out)) {
    s <- x$mm$spec$out[[o]]; p <- x$mm$parameters$out[[o]]
    B <- t(p$beta)
    rownames(B) <- s$bnames
    if (length(p$gamma)) B <- rbind(B, matrix(p$gamma, length(p$gamma), K,
                                         dimnames = list(paste(s$gnames, "(shared)"), NULL)))
    if (s$family == "gaussian") B <- rbind(B, `residual variance` = p$sigma2)
    if (s$family == "negbin") B <- rbind(B, dispersion = p$alpha)
    colnames(B) <- paste0("class ", seq_len(K))
    cat(sprintf("%s (%s%s):\n", o, s$family,
                switch(s$family, binomial = ", log-odds", poisson = , negbin = ", log rate",
                       nominal = ", log-odds against the first category",
                       ordinal = ", cumulative logit: P(y <= j) = plogis(threshold j - x'b)",
                       ordinal_adjacent = if (!is.null(s$cat_scores) &&
                         any(diff(s$cat_scores) != 1))
                         ", adjacent-category logit, steps by the category codes"
                       else ", adjacent-category logit", "")))
    print(round(B, 4))
    cat("\n")
  }
  cat("Standard errors: measurement_estimates(fit).\n")
  if (!is.null(x$sm) && !identical(as.integer(x$n_steps), 1L))
    cat("The step-3 model added on the classes: summary(fit).\n")
  invisible(x)
}

#' @export
measurement_summary.mixture_regression <- function(object, ...)
  measurement_estimates(object, ...)

# ------------------------------------------------------------------------------
# New data: predict() and the class curves
# ------------------------------------------------------------------------------

# New long data laid out as the fitted emission reads them: the people (in
# order of first appearance), each outcome's rows coded by the fit's terms
# and categories, and the person-level class predictors. Rows with a missing
# predictor and missing outcome values drop out of a person's likelihood; a
# person with no observed outcome value keeps the prior.
.mr_new_cases <- function(object, newdata) {
  r <- object$regression
  if (is.null(r$designs))
    stop("This fit predates predict() for mixture regressions; refit it.", call. = FALSE)
  newdata <- as.data.frame(newdata)
  id <- r$id
  if (!is.null(id) && !id %in% names(newdata))
    stop(sprintf("`newdata` needs the id column `%s`.", id), call. = FALSE)
  ids <- if (is.null(id)) seq_len(nrow(newdata)) else newdata[[id]]
  if (anyNA(ids)) stop("The id column of `newdata` has missing values.", call. = FALSE)
  persons <- unique(ids)
  pid <- match(ids, persons)
  n <- length(persons)
  out <- list()
  for (o in names(r$designs)) {
    dz <- r$designs[[o]]
    nd <- .mr_new_design(dz, newdata)
    y <- if (o %in% names(newdata)) newdata[[o]] else rep(NA_real_, nrow(newdata))
    if (is.logical(y)) y <- as.numeric(y)
    if (dz$family %in% .mr_cat_families) {
      key <- if (!is.null(dz$labels)) dz$labels else as.character(dz$levels)
      yy <- as.character(y)
      bad <- !is.na(yy) & !yy %in% key
      if (any(bad))
        stop(sprintf("Outcome `%s` in `newdata` has categor%s the fit never saw: %s.", o,
                     if (length(unique(yy[bad])) > 1L) "ies" else "y",
                     paste(utils::head(unique(yy[bad]), 3), collapse = ", ")), call. = FALSE)
      y <- if (!is.null(dz$labels)) match(yy, key) else as.numeric(yy)
    } else if (!is.numeric(y)) {
      stop(sprintf("Outcome `%s` in `newdata` must be numeric.", o), call. = FALSE)
    }
    s <- object$mm$spec$out[[o]]
    Xb <- nd$Xb; Xs <- nd$Xs
    Xb[!nd$x_ok, ] <- 0; Xs[!nd$x_ok, ] <- 0
    s$y <- as.numeric(y); s$Xb <- Xb; s$Xs <- Xs
    s$obs <- !is.na(s$y) & nd$x_ok
    s$x_ok <- nd$x_ok
    s$mom <- NULL
    s$pts <- NULL
    s$plan <- .mr_agg_plan(pid[s$obs], n)
    if (dz$family %in% .mr_cat_families) {
      m <- s$m
      s <- .mr_cat_layout(s)
      s$m <- m
    }
    out[[o]] <- s
  }
  first <- match(seq_len(n), pid)
  list(spec = list(out = out, pid = pid, n_persons = n, n_rows = nrow(newdata)),
       persons = persons, pid = pid, first = first, newdata = newdata)
}

# The class-membership regression's design for the new people, or NULL.
.mr_new_Y <- function(object, nc) {
  if (!inherits(object$sm, "covariate")) return(NULL)
  zd <- object$regression$zdesign
  pf <- nc$newdata[nc$first, , drop = FALSE]
  if (is.null(zd)) return(.predict_covariates(object, pf))
  miss <- setdiff(zd$vars, names(pf))
  if (length(miss))
    stop(sprintf("`newdata` needs the class predictor%s %s.", if (length(miss) > 1L) "s" else "",
                 paste0("`", miss, "`", collapse = ", ")), call. = FALSE)
  Z <- if (is.null(zd$terms)) pf[zd$vars] else
    .mr_z_matrix(zd, stats::model.frame(zd$terms, pf, xlev = zd$xlev,
                                        na.action = stats::na.pass))
  as.matrix(Z)
}

# Each person's posterior class probabilities on new data (n x K), NA where a
# class predictor is missing.
.mr_new_posterior <- function(object, nc) {
  K <- object$n_components
  ms <- object
  ms$mm$spec <- nc$spec
  Y <- .mr_new_Y(object, nc)
  if (is.null(Y)) ms$sm <- NULL
  n <- nc$spec$n_persons
  ok <- if (is.null(Y)) rep(TRUE, n) else stats::complete.cases(Y)
  P <- matrix(NA_real_, n, K, dimnames = list(NULL, paste("Class", seq_len(K))))
  if (any(ok)) {
    X <- matrix(as.numeric(which(ok)), ncol = 1L)
    P[ok, ] <- exp(e_step(ms, X, if (is.null(Y)) NULL else Y[ok, , drop = FALSE])$log_resp)
  }
  if (any(!ok))
    warning(sprintf("%d person%s with a missing class predictor cannot be scored and %s NA.",
                    sum(!ok), if (sum(!ok) == 1L) "" else "s",
                    if (sum(!ok) == 1L) "gets" else "get"), call. = FALSE)
  P
}

# Each class's predicted value on every row of one outcome: the mean on the
# outcome's scale (a probability for a binomial outcome), or for a
# categorical outcome the probability of each category (a list of N x J
# matrices, one per class). NA on rows with a missing predictor.
.mr_class_means <- function(s, par, K) {
  ok <- s$x_ok %||% rep(TRUE, nrow(s$Xb))
  N <- nrow(s$Xb)
  if (s$family %in% .mr_cat_families) {
    t <- s
    t$obs <- ok; t$y <- rep(s$levels[1L], N)
    t <- .mr_cat_layout(t)
    return(lapply(seq_len(K), function(k) {
      E <- .mr_cat_E(t, par, k)
      P <- if (s$family == "ordinal") {
        Fm <- cbind(stats::plogis(E), 1)
        Fm - cbind(0, Fm[, -ncol(Fm), drop = FALSE])
      } else {
        Ee <- cbind(0, E); Ee <- exp(Ee - apply(Ee, 1L, max)); Ee / rowSums(Ee)
      }
      out <- matrix(NA_real_, N, s$J, dimnames = list(NULL, s$labels %||% as.character(s$levels)))
      out[ok, ] <- P
      out
    }))
  }
  M <- vapply(seq_len(K), function(k) {
    eta <- .mr_eta(s, par, k)
    v <- switch(s$family, gaussian = eta, binomial = stats::plogis(eta), exp(eta))
    v[!ok] <- NA_real_
    v
  }, numeric(N))
  matrix(M, N, K, dimnames = list(NULL, paste("Class", seq_len(K))))
}

#' Predict from a Mixture Regression on New Long Data
#'
#' Classifies new people from their own rows, or gives each class's predicted
#' outcome on every row, with every parameter of the fit held fixed.
#'
#' @details
#' `newdata` is long data in the fit's layout: the id column, the outcome
#' columns (any of them may be missing or absent) and every predictor the
#' formulas use. The formulas are re-applied with the knots, polynomial
#' coefficients and factor levels of the fit, so a spline means the same curve
#' on new data; a category or factor level the fit never saw is an error.
#'
#' A person's posterior is their class-specific likelihood over their own
#' observed outcome values times their prior class probability (the class
#' sizes, or the class-membership regression at their class predictors),
#' normalised over classes. Missing outcome values and rows with a missing
#' predictor drop out of that likelihood; a person with none observed gets the
#' prior. On the estimation data the posterior is [class_assignments()]'s.
#'
#' @param object A [fit_mixture_regression()] fit.
#' @param newdata Long data frame, as described in Details.
#' @param type `"modal"` (each person's most probable class), `"posterior"`
#'   (one row per person, one column per class), `"both"` (a data frame with
#'   the id, the modal class, its probability and the posteriors), or
#'   `"response"`: for every row of `newdata` and every outcome, each class's
#'   predicted value (the mean, or a binomial outcome's probability of 1) and
#'   their average over the person's posterior. For a categorical outcome the
#'   values are the probabilities of each category, one column per class and
#'   category.
#' @param ... Unused.
#'
#' @return For `"modal"` and `"posterior"`, one entry or row per person in the
#'   order they first appear in `newdata`, named by id. For `"response"`, a
#'   named list with one data frame per outcome, one row per row of `newdata`.
#' @examples
#' set.seed(1)
#' n <- 300
#' d <- data.frame(id = rep(1:n, each = 4), age = rep(0:3, n))
#' cl <- rep(sample(1:2, n, TRUE), each = 4)
#' d$y <- c(0, 2)[cl] + c(0.2, -0.5)[cl] * d$age + rnorm(nrow(d), 0, 0.7)
#' fit <- fit_mixture_regression(
#'   d[d$id <= 250, ], id = "id", n_classes = 2, n_init = 5,
#'   outcomes = list(y = list(family = "gaussian", by_class = ~ age)))
#' head(predict(fit, d[d$id > 250, ], type = "both"))
#' head(predict(fit, d[d$id > 250, ], type = "response")$y)
#' @export
predict.mixture_regression <- function(object, newdata,
                                       type = c("modal", "posterior", "both", "response"),
                                       ...) {
  type <- match.arg(type)
  if (missing(newdata) || is.null(newdata))
    stop("`newdata` is required; for the estimation sample use class_assignments().",
         call. = FALSE)
  nc <- .mr_new_cases(object, newdata)
  P <- .mr_new_posterior(object, nc)
  rownames(P) <- as.character(nc$persons)
  if (type == "posterior") return(P)
  ok <- stats::complete.cases(P)
  modal <- rep(NA_integer_, nrow(P))
  modal[ok] <- max.col(P[ok, , drop = FALSE], ties.method = "first")
  if (type == "modal") return(stats::setNames(modal, rownames(P)))
  if (type == "both")
    return(data.frame(id = nc$persons, class = modal,
                      probability = P[cbind(seq_len(nrow(P)), modal)],
                      P, row.names = NULL, check.names = FALSE))
  K <- object$n_components
  Pr <- P[nc$pid, , drop = FALSE]
  idv <- nc$persons[nc$pid]
  lapply(stats::setNames(names(nc$spec$out), names(nc$spec$out)), function(o) {
    s <- nc$spec$out[[o]]
    M <- .mr_class_means(s, object$mm$parameters$out[[o]], K)
    if (is.list(M)) {
      avg <- Reduce(`+`, lapply(seq_len(K), function(k) Pr[, k] * M[[k]]))
      cols <- do.call(cbind, lapply(seq_len(K), function(k) {
        x <- M[[k]]; colnames(x) <- paste0("class ", k, ": ", colnames(x)); x }))
      colnames(avg) <- paste0("expected: ", colnames(avg))
      return(data.frame(id = idv, cols, avg, check.names = FALSE))
    }
    colnames(M) <- paste("class", seq_len(K))
    data.frame(id = idv, M, expected = rowSums(Pr * M), check.names = FALSE)
  })
}

#' Plot a Mixture Regression's Class Curves
#'
#' Draws each class's predicted outcome against one predictor, the figure a
#' mixture regression is usually read from.
#'
#' @param x A [fit_mixture_regression()] fit.
#' @param x_var The predictor on the horizontal axis (a column the formulas
#'   use). Default: the first predictor of the first outcome's `by_class`.
#' @param outcome Which outcome to draw (default the first).
#' @param category For a categorical outcome, the category whose probability
#'   is drawn (default the last).
#' @param at A named list of values for the other predictors; those not given
#'   are held at their mean over the fitted rows (a factor at its first
#'   level).
#' @param n_points Points along the curve.
#' @param main,xlab,ylab,col,lwd,... Passed to the base graphics calls.
#' @return Invisibly, the data frame of plotted values (the predictor and one
#'   column per class).
#' @export
plot.mixture_regression <- function(x, x_var = NULL, outcome = NULL, category = NULL,
                                    at = list(), n_points = 101, main = NULL,
                                    xlab = NULL, ylab = NULL, col = NULL, lwd = 2, ...) {
  r <- x$regression
  if (is.null(r$designs))
    stop("This fit predates the class-curve plot; refit it.", call. = FALSE)
  outcome <- outcome %||% names(r$designs)[1L]
  if (!outcome %in% names(r$designs))
    stop(sprintf("`outcome` must be one of %s.", paste(names(r$designs), collapse = ", ")),
         call. = FALSE)
  dz <- r$designs[[outcome]]
  vars <- unique(c(all.vars(stats::delete.response(dz$by_class$terms)),
                   all.vars(stats::delete.response(dz$shared$terms))))
  if (!length(vars))
    stop(sprintf("Outcome `%s` has no predictors to draw a curve over.", outcome), call. = FALSE)
  x_var <- x_var %||% vars[1L]
  if (!x_var %in% vars)
    stop(sprintf("`x_var` must be a predictor of `%s`: %s.", outcome,
                 paste(vars, collapse = ", ")), call. = FALSE)
  src <- r$predictor_summary
  if (is.null(src) || !all(vars %in% names(src)))
    stop("The fit does not carry its predictors' values; refit it.", call. = FALSE)
  if (is.null(src[[x_var]]$range))
    stop(sprintf("`x_var` must be a numeric predictor; `%s` is not.", x_var), call. = FALSE)
  rng <- src[[x_var]]$range
  g <- data.frame(seq(rng[1L], rng[2L], length.out = n_points))
  names(g) <- x_var
  for (v in setdiff(vars, x_var)) {
    sv <- src[[v]]
    val <- at[[v]] %||% (if (!is.null(sv$mean)) sv$mean else sv$levels[1L])
    g[[v]] <- if (!is.null(sv$levels)) factor(val, levels = sv$levels) else val
  }
  K <- x$n_components
  s <- x$mm$spec$out[[outcome]]
  nd <- .mr_new_design(dz, g)
  s$Xb <- nd$Xb; s$Xs <- nd$Xs; s$x_ok <- nd$x_ok
  M <- .mr_class_means(s, x$mm$parameters$out[[outcome]], K)
  if (is.list(M)) {
    labs <- colnames(M[[1L]])
    category <- category %||% labs[length(labs)]
    j <- match(as.character(category), labs)
    if (is.na(j)) stop(sprintf("`category` must be one of %s.", paste(labs, collapse = ", ")),
                       call. = FALSE)
    M <- vapply(M, function(m) m[, j], numeric(n_points))
    ylab <- ylab %||% sprintf("P(%s = %s)", outcome, labs[j])
  }
  M <- matrix(M, n_points, K)
  col <- col %||% grDevices::hcl.colors(max(K, 2L), "Dark 3")[seq_len(K)]
  ylab <- ylab %||% switch(s$family, binomial = sprintf("P(%s = 1)", outcome),
                           poisson = , negbin = sprintf("Expected %s", outcome), outcome)
  graphics::matplot(g[[x_var]], M, type = "l", lty = 1, lwd = lwd, col = col,
                    xlab = xlab %||% x_var, ylab = ylab,
                    main = main %||% sprintf("%s by class", outcome), ...)
  graphics::legend("topleft", legend = sprintf("Class %d (%.0f%%)", seq_len(K),
                                               100 * x$weights),
                   col = col, lwd = lwd, bty = "n")
  out <- data.frame(g[[x_var]], M)
  names(out) <- c(x_var, paste("class", seq_len(K)))
  invisible(out)
}
