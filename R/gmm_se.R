# ------------------------------------------------------------------------------
# Standard errors for a growth mixture model's parameters
# ------------------------------------------------------------------------------

#' Growth Mixture Parameter Estimates with Standard Errors
#'
#' @description
#' Returns every parameter of a [`fit_gmm()`] fit -- the growth-factor means
#' (intercepts, when there are `growth_predictors`), the growth-factor
#' regressions, the growth-factor variances and covariances, the residual
#' variances, the fitted trajectory and the class-size logits -- with a
#' standard error, a z statistic and a two-sided p-value. For a [`fit_lcga()`]
#' fit it returns the growth coefficients of each class (on the link scale:
#' logits for `"binomial"`, log rates for `"poisson"`), the residual variance
#' (`"gaussian"` only), the fitted trajectory on the response scale and the
#' class-size logits.
#'
#' @details
#' The standard errors are computed from the log-likelihood of the fitted model
#' itself, by differentiating it with respect to the parameters the fit
#' estimated, and are then carried to the reported scale by the delta method.
#' Three estimators are offered:
#'
#' * `"robust"` (the default) is the sandwich \eqn{H^{-1} B H^{-1}}, where
#'   \eqn{H} is the observed information (minus the matrix of second
#'   derivatives of the log-likelihood) and \eqn{B} the sum over cases of the
#'   outer product of each case's score (White, 1982). It stays a valid
#'   variance when the within-class normal model is only approximately right,
#'   which for a growth mixture is the usual situation: the classes are partly a
#'   device for describing a non-normal distribution of trajectories (Bauer &
#'   Curran, 2003).
#' * `"hessian"` is \eqn{H^{-1}}, the inverse observed information, the
#'   textbook maximum-likelihood variance when the model is correct.
#' * `"opg"` is \eqn{B^{-1}}, the inverse outer product of the case scores,
#'   which estimates the same quantity as `"hessian"` under a correct model
#'   from first derivatives alone.
#'
#' When the model is right the three agree in large samples; a marked gap
#' between `"robust"` and the other two is a sign of misspecification.
#' With sample `weights` every case's contribution is weighted, and with a
#' `cluster` variable the scores are summed within clusters before \eqn{B} is
#' formed. `"hessian"` assumes simple random sampling, so under a survey
#' design (sampling weights that are not all equal, strata or clusters) it is
#' replaced by the design-based `"robust"`, with a message.
#'
#' Constrained parameters are repeated across the classes they are shared by,
#' with the same standard error, as in [`measurement_summary()`].
#'
#' The estimates maximise the log-likelihood plus the prior that keeps them
#' off the edge of the parameter space (`bayes_constants` in [`fit_gmm()`] and
#' [`fit_lcga()`]), so the information is that sum's, as in
#' [`measurement_estimates()`]: the prior's curvature is added to \eqn{H},
#' and to \eqn{B} on each parameter's natural scale, so that `"robust"`
#' reduces to `"hessian"` when the model holds. Where the likelihood alone is
#' nearly flat -- a binomial trajectory class whose probabilities sit close
#' to 0 or 1 -- this is what keeps the standard errors finite. With
#' `bayes_constants = 0` these are the textbook likelihood estimators.
#'
#' A growth-factor covariance matrix outside the positive semi-definite cone
#' still gets standard errors (see `psi` in [`fit_gmm()`]); the point is a
#' maximum of the likelihood like any other. A probability estimated at 0 or 1
#' (on the logit scale, a value run out to the estimation limit) is held fixed
#' where it stopped: its standard error is `NA`, it enters a Wald test as a
#' constant, and the other standard errors are computed without it. Where the
#' information matrix is otherwise singular -- a parameter the data do not
#' identify -- the standard errors are `NA` and a warning says so.
#'
#' The class-size logits are \eqn{\log(\pi_k / \pi_K)}. When the class sizes
#' are modelled by `predictors` in one step (`n_steps = 1`), the class
#' regression takes their place: for each class \eqn{k < K} and each term
#' (the intercept and every predictor), the coefficient of
#' \eqn{\log(\pi_k(x) / \pi_K(x))}, so the last class is the reference. Any
#' other reference is a difference of these rows, and its standard error
#' follows from the attached covariance matrix. A categorical `outcome` fitted
#' in one step is reported as each class's log-odds of every category against
#' the lowest one, with the categories numbered from 1 in increasing order
#' (item `"outcome=2"` is the second-lowest value); for a binary outcome that
#' is the class's logit of the higher value. Under `n_steps = 3` the standard errors here are those of the
#' step-1 model, which is where the growth parameters are estimated, and the
#' structural model is reported by the function that fitted it.
#'
#' @param fit A model returned by [`fit_gmm()`] or [`fit_lcga()`].
#' @param se Which standard-error estimator: `"robust"` (default), `"hessian"`
#'   or `"opg"`. See Details.
#'
#' @return A data frame with one row per parameter and class: `parameter`
#'   (`"growth_mean"`, `"growth_regression"`, `"growth_variance"`,
#'   `"growth_covariance"`, `"residual_variance"`, `"fitted"`,
#'   `"class_logit"`, `"class_regression"` for `predictors` fitted in one
#'   step, or, for an `outcome` fitted in one step, `"outcome_mean"` and
#'   `"outcome_variance"` (continuous) or `"outcome_logit"` (categorical)),
#'   `item`, `class`, `estimate`, `se`, `z` and `p_value`.
#'   The covariance matrix of the reported parameters is attached as the
#'   attribute `"vcov"`.
#'
#' @references
#' White, H. (1982). Maximum likelihood estimation of misspecified models.
#' *Econometrica*, *50*(1), 1-25. \doi{10.2307/1912526}
#'
#' Louis, T. A. (1982). Finding the observed information matrix when using the
#' EM algorithm. *Journal of the Royal Statistical Society: Series B*, *44*(2),
#' 226-233. \doi{10.1111/j.2517-6161.1982.tb01203.x}
#'
#' Bauer, D. J., & Curran, P. J. (2003). Distributional assumptions of growth
#' mixture models: Implications for overextraction of latent trajectory
#' classes. *Psychological Methods*, *8*(3), 338-363.
#' \doi{10.1037/1082-989X.8.3.338}
#'
#' @seealso [`fit_gmm()`], [`fit_lcga()`], [`measurement_summary()`].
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
#' growth_estimates(fit)
#' }
#' @export
growth_estimates <- function(fit, se = c("robust", "hessian", "opg")) {
  se <- match.arg(se)
  if (!inherits(fit, c("gmm", "lcga")) ||
      !isTRUE(fit$growth$model %in% c("gmm", "lcga")))
    stop("`fit` must be a growth model from fit_gmm() or fit_lcga().",
         call. = FALSE)
  se <- .route_design_se(se, .fit_has_design(fit))
  v <- .gmm_vcov(fit, se)
  V <- v[[se]]
  est <- v$table$estimate
  s   <- if (is.null(V)) rep(NA_real_, length(est)) else sqrt(pmax(diag(V), 0))
  # A parameter with no sampling variance (a fixed value) has no z.
  s[!is.na(s) & s < 1e-12 * pmax(1, abs(est))] <- NA_real_
  out <- v$table
  out$se      <- s
  out$z       <- est / s
  out$p_value <- 2 * stats::pnorm(-abs(out$z))
  rownames(out) <- NULL
  attr(out, "vcov") <- V
  out
}

# The growth parameters as reported, from a model state: the rows of
# measurement_summary.gmm()'s table, then the class-size logits, then a
# one-step continuous outcome's means and variances.
.gmm_reported <- function(fit, st, logits) {
  rbind(.gmm_reported_growth(fit, st, logits), .gmm_outcome_rows(fit, st))
}

# A shared variance is repeated across the classes, as any shared parameter is.
# A categorical outcome is reported as each class's log-odds of every category
# against the lowest one, and the class regression of `predictors` as each
# class's coefficients against the last class.
.gmm_outcome_rows <- function(fit, st) {
  sm <- st$sm
  if (is.null(sm) || !identical(as.integer(fit$n_steps), 1L)) return(NULL)
  K  <- fit$n_components
  if (inherits(sm, "covariate")) {
    B <- sm$parameters$beta
    if (K < 2L || is.null(B)) return(NULL)
    D <- sweep(B[-K, , drop = FALSE], 2L, B[K, ])
    terms <- sm$parameters$terms %||% colnames(B)
    return(data.frame(parameter = "class_regression",
                      item = rep(terms, each = K - 1L),
                      class = rep(seq_len(K - 1L), ncol(B)),
                      estimate = as.vector(D), stringsAsFactors = FALSE))
  }
  nm <- colnames(fit$Y)[1L] %||% "outcome"
  if (inherits(sm, "distal_pooled")) {
    B <- sm$parameters$beta_pooled[, seq_len(K), drop = FALSE]
    # Categories are numbered from 1, the lowest value, as the fit codes them.
    return(data.frame(parameter = "outcome_logit",
                      item = rep(sprintf("%s=%d", nm, seq_len(nrow(B)) + 1L), K),
                      class = rep(seq_len(K), each = nrow(B)),
                      estimate = as.vector(B), stringsAsFactors = FALSE))
  }
  if (!inherits(sm, "distal_continuous")) return(NULL)
  data.frame(parameter = rep(c("outcome_mean", "outcome_variance"), each = K),
             item = nm, class = rep(seq_len(K), 2L),
             estimate = c(sm$parameters$means[, 1L], sm$parameters$covariances[, 1L]),
             stringsAsFactors = FALSE)
}

.gmm_reported_growth <- function(fit, st, logits) {
  g  <- fit$growth
  mm <- st$mm
  K  <- fit$n_components
  if (identical(g$model, "lcga")) {
    g$coefficients <- mm$parameters$coefs
    g$fitted <- .lcga_fitted(mm)
    if (identical(g$family, "zip"))
      g$inflation <- mm$parameters$inflation
    if (identical(g$family, "negbin"))
      g$overdispersion <- mm$parameters$overdispersion
    return(.growth_reported_table(g, K, st, logits))
  }
  if (inherits(mm, "binary_growth")) {
    g$means  <- mm$parameters$coefs
    if (!is.null(g$coefficients))
      g$coefficients <- .gmm_name_coefficients(mm, g$covariate_names)
    g$psi    <- mm$parameters$psi[seq_len(if (isTRUE(mm$psi_equal)) 1L else K)]
    g$fitted <- .bg_fitted(mm, marginal = TRUE)
    return(.growth_reported_table(g, K, st, logits))
  }
  if (!is.null(mm$sog)) {
    g$second_order <- .sog_report(mm, colnames(fit$data))
    g$fitted <- .sn_fitted(mm)
    return(.growth_reported_table(g, K, st, logits))
  }
  g$means <- mm$parameters$alpha
  if (!is.null(g$coefficients))
    g$coefficients <- .gmm_name_coefficients(mm, g$covariate_names)
  g$psi <- mm$parameters$psi[seq_len(if (isTRUE(mm$psi_equal)) 1L else K)]
  g$residual_variance <- mm$parameters$theta
  if (!is.null(mm$theta_pairs))
    g$residual_covariance <- .gmm_residual_cov_table(mm, colnames(fit$data))
  g$fitted <- .sn_fitted(mm)
  .growth_reported_table(g, K, st, logits)
}

.growth_reported_table <- function(g, K, st, logits) {
  blocks <- .growth_blocks(list(growth = g, n_components = K))
  tab <- do.call(rbind, lapply(blocks, function(b)
    .growth_rows(b$mat, b$parameter, K)))
  tab <- tab[, c("parameter", "item", "class", "estimate")]
  if (logits && K > 1L) {
    w <- pmax(st$weights, 1e-300)
    tab <- rbind(tab, data.frame(parameter = "class_logit",
                                 item = sprintf("log(p%d/p%d)", seq_len(K - 1L), K),
                                 class = seq_len(K - 1L),
                                 estimate = log(w[-K] / w[K]),
                                 stringsAsFactors = FALSE))
  }
  tab
}

# The three covariance matrices of the reported parameters. A probability run
# to the finish's wall (a class whose outcome never takes some value) is held
# where it stopped, as measurement_estimates() holds it, rather than making
# every other standard error NA.
.gmm_vcov <- function(fit, se = NULL) .reported_vcov(fit, .gmm_reported, "growth model",
                                          drop_walls = TRUE, prior = TRUE, se = se)

# The same three matrices for any fit .qn_mixture_problem() can pack, with
# `reported(fit, st, logits)` naming the parameters as they are reported and
# `what` naming the model in the messages.
#
# The parameters are the ones the finish works on (.qn_pack_sn(), R/qn_pack.R,
# and its siblings): Psi as its elements, so a matrix outside the cone is an
# ordinary point, standard deviations and rates as logs, probabilities as
# logits. The scores are central differences of each case's log-likelihood
# (.qn_fd_scores(), one-sided where the other side has no likelihood), the
# observed information a central difference of their sum, and the delta method
# carries all three to the reported scale.
.reported_vcov <- function(fit, reported, what, drop_walls = FALSE,
                           prior = FALSE, se = NULL) {
  one_step <- !is.null(fit$sm) && identical(as.integer(fit$n_steps), 1L)
  st <- fit
  st$frozen <- NULL
  if (!one_step) st$sm <- NULL
  Y  <- if (one_step) fit$Y else NULL
  # A one-step fit with missing predictors integrated out has its own
  # objective (R/fiml_predictors.R); the ordinary packing would complete them.
  fiml <- one_step && .fiml_onestep_fit(fit)
  pr <- if (fiml) .fiml_onestep_problem(fit) else
    .qn_mixture_problem(st, fit$data, Y)
  if (is.null(pr))
    stop("This ", what, " has no parameter packing to differentiate.",
         call. = FALSE)
  par <- pr$par
  p   <- length(par)
  n   <- nrow(fit$data)
  w   <- if (is.null(pr$w)) rep(1, n) else pr$w
  idx <- seq_len(p)

  # The covariance pieces in the packed coordinates are kept for the last
  # point asked about, so the second request for the same fit -- a one-step
  # class regression's standard errors are built while fitting, and
  # measurement_estimates() asks for the whole set again -- costs one
  # E-step instead of 2p score passes (A41 set S7: 6.3 s a request). The key
  # is everything the pieces depend on, the log-likelihood at the point
  # included, so a different fit never matches.
  # A FIML one-step problem (R/fiml_predictors.R) has no case
  # log-likelihood to key on and is not kept.
  key <- if (!is.function(pr$case_ll)) NULL else
    list(par = par, kind = pr$kind, w = w, prior = prior,
              drop = drop_walls, fiml = fiml, mm = class(st$mm),
              sm = class(st$sm), n = n, ll = sum(w * pr$case_ll(par)),
              design = isTRUE(fit$has_survey_design), strata = fit$strata,
              cluster = fit$cluster)
  hit <- !is.null(key) && identical(.rv_cache$key, key)
  pc <- if (hit) .rv_cache$val else {
    v <- .reported_vcov_core(fit, st, pr, par, p, n, w, idx, fiml, prior,
                             drop_walls, what)
    .rv_cache$key <- key
    .rv_cache$val <- v
    v
  }
  h <- pc$h; Hi <- pc$Hi; Bi <- pc$Bi; meat <- pc$meat
  # A caller that names its estimator is told about that one on every
  # request; one that does not is told once per point, as before.
  if (!is.null(se) || !hit) .warn_singular_information(what, Hi, Bi, se)

  logits <- !is.null(pr$lay$idx$weights)
  rep_at <- function(x) reported(fit, pr$unpack(x), logits)$estimate
  tab <- reported(fit, pr$unpack(par), logits)
  J <- vapply(idx, function(j) {
    a <- par; a[j] <- a[j] + h[j]
    b <- par; b[j] <- b[j] - h[j]
    (rep_at(a) - rep_at(b)) / (2 * h[j])
  }, numeric(nrow(tab)))
  J <- matrix(J, nrow(tab))
  map <- function(V) if (is.null(V)) NULL else J %*% V %*% t(J)

  list(table   = tab,
       hessian = map(Hi),
       opg     = map(Bi),
       robust  = if (is.null(Hi)) NULL else map(Hi %*% meat %*% Hi))
}

.rv_cache <- new.env(parent = emptyenv())

# Observed information on a logit below which .reported_vcov_core() holds it
# as fixed (drop_walls): a coordinate this flat would have a standard error
# above 10^4 on the logit scale, i.e. none.
.rv_flat_logit_info <- 1e-8

# The packed-coordinate covariance pieces of .reported_vcov(): the step sizes
# `h`, the inverse information `Hi`, the inverse outer-product `Bi` and the
# sandwich's meat.
.reported_vcov_core <- function(fit, st, pr, par, p, n, w, idx, fiml, prior,
                                drop_walls, what) {
  h <- 1e-4 * pmax(1, abs(par))
  # A growth mixture with nothing estimated alongside has its scores and
  # observed information in closed form (.qn_sn_hessian(), R/qn_scores.R), one
  # pass over the data; differencing the differenced scores below costs 4p^2
  # passes, minutes on a model of several outcomes.
  # A mixture regression on categorical outcomes likewise
  # (.mr_closed_information(), R/mixture_regression.R).
  cf <- if (fiml) NULL else
    .gmm_closed_information(pr, fit$data, w) %||% .mr_closed_information(pr, fit$data, w)
  if (!is.null(cf)) {
    S <- cf$S
    info <- cf$info
  } else {
    # Analytic case scores (R/qn_scores.R) wherever every block has them, one
    # E-step a point, so the observed information is 2p passes rather than
    # the 4p^2 of differencing differenced scores; central differences of the
    # case log-likelihood for the rest.
    an <- if (fiml) function(x) list(S = pr$scores(x)) else
      function(x) .qn_mixture_scores(pr$unpack(x), pr$lay, fit$data, pr$Yp)
    a0 <- an(par)
    hs <- NULL
    if (!is.null(a0)) {
      S <- a0$S
      grad <- function(x) colSums(w * an(x)$S)
    } else {
      S <- .qn_fd_scores(pr$case_ll, par, idx)
      grad <- function(x) colSums(w * .qn_fd_scores(pr$case_ll, x, idx, hs))
    }
    col <- function(j) {
      a <- par; a[j] <- a[j] + h[j]
      b <- par; b[j] <- b[j] - h[j]
      (grad(a) - grad(b)) / (2 * h[j])
    }
    # The 2p score passes are independent, and on a large sample they are
    # most of the variance's time (n = 30,000, p = 46: 92 passes, 7 s on one
    # core), so with workers (`rv_n_cores` on the fit, set while a fit
    # attaches its one-step variances) they are dealt out one batch of
    # columns per worker, in turn, as .lta_penalised_hessian() does. Every
    # column is the same arithmetic wherever it runs, so the matrix is the
    # sequential one. A small sample stays sequential: there the pool costs
    # more than it saves.
    nc <- min(suppressWarnings(as.integer(fit[["rv_n_cores"]] %||% 1L))[1L], p)
    H <- if (isTRUE(nc > 1L) && n * p >= 1e5) {
      chunks <- split(idx, (idx - 1L) %% nc)
      cols <- .par_lapply(chunks, function(js) lapply(js, col), n_cores = nc)
      Hc <- do.call(cbind, unlist(cols, recursive = FALSE))
      Hc[, order(unlist(chunks, use.names = FALSE)), drop = FALSE]
    } else vapply(idx, col, numeric(p))
    # A coordinate whose step was a sizeable fraction of its own standard
    # error (a slope on a covariate in large units) is differenced again at
    # a step sized to that error (.fd_refine_steps(), R/utils.R).
    # Differenced scores carry steps of their own, a tenth of the Hessian's,
    # so there every gradient changes and all of it is taken again.
    h <- .fd_refine_loop(h,
      info = function() pmax(abs(diag(H)), colSums(w * S^2)),
      redo = function(hn, r) {
        h <<- hn
        if (is.null(a0)) {
          hs <<- hn / 10
          S  <<- .qn_fd_scores(pr$case_ll, par, idx, hs)
          H  <<- vapply(idx, col, numeric(p))
        } else for (j in r) H[, j] <<- col(j)
      })
    info <- -(H + t(H)) / 2
  }
  # The same steps for the reported table's Jacobian below.
  if (!is.null(cf)) h <- .fd_refine_loop(h, function() diag(info), function(hn, r) NULL)

  # A survey design takes the linearisation meat every other clustered
  # sandwich in the package uses (compute_survey_B()): PSU score totals within
  # strata, with the finite-G factor C/(C - 1). Without one the meat is the
  # plain case-level sum, as before.
  meat <- if (isTRUE(fit$has_survey_design) && length(fit$cluster) == n &&
              length(fit$strata) == n)
    compute_survey_B(w * S, fit$strata, fit$cluster)
  else crossprod(w * S)
  opg  <- crossprod(sqrt(w) * S)

  # With `prior`, the variances are the penalised objective's, the rule the
  # class regression and the LTA follow: the estimate maximises likelihood
  # plus log-prior, so the bread is that sum's observed information, and the
  # prior's curvature also enters the meat, so that robust reduces to hessian
  # when the model holds. In the meat the curvature is taken on each
  # parameter's natural scale -- logits, log rates, and for a variance the
  # precision 1/v, where the variance prior's curvature does not depend on
  # the data -- and carried back linearly. On the log-sd packing that is the
  # observed curvature less twice the prior's gradient on each `scale`
  # coordinate; on a variance carried as itself (`variance`, a residual
  # variance free of sign), less twice the gradient over the variance. Both
  # give c / (2 v^2) for a prior -c/2 (log v + s2/v), so the robust variances
  # do not depend on which packing the fit ended in. Logits and log rates are
  # natural already.
  if (prior && is.finite(pr$prior(par))) {
    hp  <- 1e-4 * pmax(1, abs(par))
    # The prior's curvature from its analytic gradient where every block has
    # one (.reported_prior_hessian() below), 2p gradient evaluations; else by
    # differences of the prior itself. There the class regression's prior is
    # a sum over the covariate rows and moves with its own coordinates alone:
    # differenced over those, the rest of the prior over everything (p^2
    # evaluations of a cheap term instead of an expensive one; the sum is the
    # same matrix).
    ph <- if (fiml) NULL else
      .mr_reported_prior_hessian(st, pr, fit$data, par) %||%
      .reported_prior_hessian(st, pr, fit$data, par)
    is <- pr$lay$idx$sm
    Ipo <- if (!is.null(ph)) -ph$H
    else if (!is.null(pr$prior_sm) && length(is)) {
      H <- .step1_fd_hessian(pr$prior_em, par, step = 1e-4)
      H[is, is] <- H[is, is] + .step1_fd_hessian(function(v) {
        a <- par; a[is] <- v; pr$prior_sm(a) }, par[is], step = 1e-4)
      -H
    } else -.step1_fd_hessian(pr$prior, par, step = 1e-4)
    Ipo <- (Ipo + t(Ipo)) / 2
    Ipn <- Ipo
    pg <- function(j) if (!is.null(ph)) ph$fd[j] else {
      a <- par; a[j] <- a[j] + hp[j]
      b <- par; b[j] <- b[j] - hp[j]
      (pr$prior(a) - pr$prior(b)) / (2 * hp[j])
    }
    for (j in which(pr$kind == "scale")) Ipn[j, j] <- Ipn[j, j] - 2 * pg(j)
    for (j in which(pr$kind == "variance"))
      Ipn[j, j] <- Ipn[j, j] - 2 * pg(j) / par[j]
    info <- info + Ipo
    meat <- meat + Ipn
    opg  <- opg + Ipn
  }

  # With `drop_walls`, a coordinate past the finish's wall (a probability run
  # to 0 or 1) is held where it stopped, as a fixed value: the likelihood is
  # flat along it, so leaving it in makes the whole information singular and
  # takes every other standard error down with it. It gets a zero row and
  # column, i.e. no sampling variance.
  # A logit the data carry no information about is held the same way: in a
  # class where a categorical outcome's reference category has probability
  # ~0, its other logits are all measured from nothing, and one may stop
  # inside the wall (-12 against a wall of 25) with the likelihood flat
  # along it all the same.
  # So is a coordinate whose curvature is not a finite number: a threshold
  # run to the edge, where a category's probability has underflowed to
  # ~1e-300 and its score overflows; it is at the wall in all but name.
  # Those with a non-finite diagonal go first; then, while a non-finite entry
  # remains, the coordinate carrying the most of them.
  bad_fin <- !is.finite(diag(info)) | !is.finite(diag(opg)) |
    !is.finite(diag(meat))
  fin <- is.finite(info) & is.finite(opg)
  repeat {
    nb <- rowSums(!fin[!bad_fin, !bad_fin, drop = FALSE])
    if (!length(nb) || all(nb == 0L)) break
    bad_fin[which(!bad_fin)[which.max(nb)]] <- TRUE
  }
  # Their rows and columns carry no information into the products below
  # (0 times an overflowed entry would be NaN everywhere).
  if (drop_walls && any(bad_fin)) {
    info[bad_fin, ] <- info[, bad_fin] <- 0
    opg[bad_fin, ]  <- opg[, bad_fin]  <- 0
    meat[bad_fin, ] <- meat[, bad_fin] <- 0
  }
  keep <- if (drop_walls) !.qn_wall_hit(par, pr$kind) & !.lcga_runaway(pr, sum(w)) &
            !.mr_runaway_mask(pr, fit) &
            !(pr$kind == "logit" & abs(diag(info)) < .rv_flat_logit_info) &
            !bad_fin
          else rep(TRUE, p)
  # Judged and inverted on a unit diagonal and scaled back, so that whether
  # the information counts as singular does not depend on a covariate's units
  # (.pinv_scaled(), R/utils.R).
  inv <- function(M) {
    M <- M[keep, keep, drop = FALSE]
    s <- sqrt(abs(diag(M)))
    s[!is.finite(s) | s == 0] <- 1
    e <- eigen(M / outer(s, s), symmetric = TRUE)
    if (min(e$values) <= 1e-8 * max(abs(e$values))) return(NULL)
    out <- matrix(0, p, p)
    out[keep, keep] <- (e$vectors %*% (t(e$vectors) / e$values)) / outer(s, s)
    out
  }
  list(h = h, Hi = inv(info), Bi = inv(opg), meat = meat)
}

# The warning for a singular information, about the matrix the requested
# standard errors are built on: the observed information for "hessian" and
# "robust", the outer product of the scores for "opg"; either, where the
# caller names none. The two can disagree. At a maximum where a growth-factor
# covariance is on its edge (its Cholesky diagonal at zero) every case's score
# along that coordinate is zero, so the outer product has no information
# there while the curvature does, and a fit asking for Hessian standard errors
# was told they were missing when every one of them was there.
.warn_singular_information <- function(what, Hi, Bi, se = NULL) {
  bad <- if (is.null(se)) is.null(Hi) || is.null(Bi)
         else if (identical(se, "opg")) is.null(Bi) else is.null(Hi)
  if (bad)
    warning(paste0(
      "The information matrix of this ", what, " is singular, so some ",
      "parameter is not identified by the data and its standard error is ",
      "reported as NA. A class with almost no cases, or a variance at the ",
      "edge of what the model allows, is the usual reason."), call. = FALSE)
  invisible(bad)
}

# The log-prior's curvature at `par` by central differences of its analytic
# gradient (.qn_mixture_prior_grad(), R/qn_scores.R, the gradient the finish
# climbs with): 2p gradient evaluations, where differencing the log-prior
# itself takes 2p(p + 1), each of which reprices every item (a 30,000-case
# binary latent class model: 31 s of standard errors for a 0.3 s fit). Used
# only where that gradient is the prior's: it must cover every packed
# coordinate and agree with central differences of the log-prior at `par`;
# anything else returns NULL and the caller differences the log-prior. Also
# returns those differences (`fd`), which the meat's variance term reads.
.reported_prior_hessian <- function(st, pr, X, par) {
  pg <- tryCatch(.qn_mixture_prior_grad(st, pr$lay, X, pr$Yp, pr$wt),
                 error = function(e) NULL)
  if (is.null(pg)) return(NULL)
  p  <- length(par)
  gr <- function(x) {
    g <- tryCatch(pg(pr$unpack(x), x)$g, error = function(e) NULL)
    if (length(g) == p && all(is.finite(g))) g
  }
  g0 <- gr(par)
  if (is.null(g0)) return(NULL)
  h  <- 1e-4 * pmax(1, abs(par))
  fd <- vapply(seq_len(p), function(j) {
    a <- par; a[j] <- a[j] + h[j]
    b <- par; b[j] <- b[j] - h[j]
    (pr$prior(a) - pr$prior(b)) / (2 * h[j])
  }, numeric(1))
  if (!all(is.finite(fd)) || any(abs(fd - g0) > 1e-5 * pmax(1, abs(g0))))
    return(NULL)
  hg <- 1e-5 * pmax(1, abs(par))
  H  <- matrix(NA_real_, p, p)
  for (j in seq_len(p)) {
    e  <- numeric(p); e[j] <- hg[j]
    ga <- gr(par + e); gb <- gr(par - e)
    if (is.null(ga) || is.null(gb)) return(NULL)
    H[, j] <- (ga - gb) / (2 * hg[j])
  }
  list(H = (H + t(H)) / 2, fd = fd)
}

# A binomial trajectory class can run off along a ridge: a class that
# answers 0 early and 1 late fits better the sharper its switch, so its
# coefficients grow without bound. They are packed "free", so .qn_wall_hit()
# cannot see the run, yet the likelihood is flat along it and the whole
# information is singular. A class's coefficients are identified only by the
# occasions where its fitted probability is not at 0 or 1: where the class's
# expected size times p(1 - p), the information one occasion carries about
# its log-odds, is at least 0.1 of a case. (On a 30,000-case set a 0.6% class
# at log-odds 9.6 carried 0.012, and left the information singular; a 200-case
# class at p = 0.996 carries 0.8 and keeps its standard errors.) With r such
# occasions and p > r coefficients, the p - r highest-order ones are held where they stopped,
# as a probability at the wall is, and the lower-order ones stay free (with
# one informative occasion the intercept is estimated and the slope held).
# The other classes keep their standard errors; the held ones are NA.
.lcga_runaway <- function(pr, n) {
  out <- rep(FALSE, length(pr$par))
  mm  <- pr$unpack(pr$par)$mm
  if (!inherits(mm, "lcga") || !identical(mm$family, "binomial"))
    return(out)
  C    <- mm$parameters$coefs
  P    <- stats::plogis(mm$design %*% t(C))
  nk   <- pr$unpack(pr$par)$weights * n
  r    <- colSums(sweep(P * (1 - P), 2, nk, "*") >= 0.1)
  cell <- matrix(seq_along(C), nrow(C))
  for (k in which(r < ncol(C)))
    out[pr$lay$idx$mm[cell[k, (r[k] + 1L):ncol(C)]]] <- TRUE
  out
}

# The case scores and observed information of a growth mixture fitted alone,
# in closed form at the packed point, or NULL where .qn_sn_hessian() does not
# cover the model (growth covariates, or a distal outcome estimated with it)
# and the caller differences instead.
#
# A class regression estimated with it (one-step class predictors) is
# covered: each class's score rows on the regression are the covariate
# scores at a posterior that puts every case in that class, which keeps
# .qn_sm_scores()'s packing whatever it is, and the regression's own
# curvature is the derivative of its weighted score sum at the fitted
# posteriors, 2m passes over the predictors alone (m coefficients), never
# over the indicators.
.gmm_closed_information <- function(pr, X, w) {
  st <- pr$unpack(pr$par)
  if (!inherits(st$mm, "structured_normal")) return(NULL)
  reg <- pr$lay$has_sm
  if (reg) {
    if (!isTRUE(pr$lay$sm_probs) || !inherits(st$sm, "covariate") ||
        !is.null(pr$lay$idx$weights))
      return(NULL)
  } else if (is.null(pr$lay$idx$weights)) return(NULL)
  e <- .qn_mixture_estep(st, pr$lay, X, if (reg) pr$Yp)
  sm_rows <- sm_curv <- NULL
  if (reg) {
    K  <- st$n_components; n <- nrow(e$R)
    is <- pr$lay$idx$sm
    sm_rows <- lapply(seq_len(K), function(k) {
      Rk <- matrix(0, n, K); Rk[, k] <- 1
      .qn_sm_scores(st$sm, pr$Yp, Rk)
    })
    if (ncol(sm_rows[[1L]]) != length(is) ||
        !identical(is, max(pr$lay$idx$mm) + seq_along(is)))
      return(NULL)
    gs <- function(x) colSums(w * .qn_sm_scores(pr$unpack(x)$sm, pr$Yp, e$R))
    h  <- 1e-4 * pmax(1, abs(pr$par[is]))
    sm_curv <- vapply(seq_along(is), function(j) {
      a <- pr$par; a[is[j]] <- a[is[j]] + h[j]
      b <- pr$par; b[is[j]] <- b[is[j]] - h[j]
      (gs(a) - gs(b)) / (2 * h[j])
    }, numeric(length(is)))
    sm_curv <- (sm_curv + t(sm_curv)) / 2
  }
  hs <- .qn_sn_hessian(st$mm, X, e$R, w, st$weights, sm_rows, sm_curv)
  if (is.null(hs) || ncol(hs$H) != length(pr$par)) return(NULL)
  list(S = hs$S, info = -(hs$H + t(hs$H)) / 2)
}
