# ------------------------------------------------------------------------------
# Linking separately fitted mixture models by the bias-adjusted three-step.
# ------------------------------------------------------------------------------
#
# The question this answers: a latent class model at one occasion and a growth
# mixture model at a later one (or any two mixture models, of any family and
# any number of classes), and does membership in the first predict membership
# in the second? Each model is step 1 on its own. Step 2 classifies every case
# under each model and forms that model's classification-error table. Step 3
# regresses the later latent class on the earlier one, with the error tables
# held fixed, exactly as the three-step fit_lta() does for one model repeated
# over occasions.
#
# WHY THIS IS NOT fit_lta(n_steps = 3). That function's step 3 is itself a
# fit_lta() call, and a latent transition model has one number of statuses at
# every occasion: its forward-backward recursion, its packing and its
# transition regressions are all built on a K x K matrix. Here the matrices are
# K_t x K_{t+1}. Padding the smaller side with statuses nobody can enter would
# need structural zeros in the transitions, which a transition regression on
# covariates cannot hold. Step 3 has only the structural parameters left once
# the error tables are fixed, a dozen or so, so it is maximised directly.
#
# THE PARAMETERISATION, last class the reference throughout. The first
# occasion's class is a multinomial logit on `predictors_initial`. Each later
# occasion's class is a multinomial logit on dummies for the previous
# occasion's class (last class the reference) and on `predictors_transition`,
# one slope per destination shared by every origin. With no covariates and two
# occasions that is the saturated model for the K_1 x K_2 table. With
# `association = "none"` the origin dummies are left out, so each occasion's
# class depends on its covariates only: the model nested in the first, which
# lr_test() compares it against.

#' Link separately fitted mixture models by the three-step
#'
#' Relates the latent classes of two or more mixture models fitted on the same
#' cases -- for example a latent class analysis of early attitudes and a growth
#' mixture model of later achievement -- with the bias-adjusted three-step
#' estimator. Each fitted model is step 1. Step 2 assigns every case to its
#' most likely class under each model and tabulates how often that assignment
#' misses the true class. Step 3 fits a multinomial logistic regression of each
#' occasion's latent class on the previous occasion's, holding those error
#' tables fixed, so the classification error does not attenuate the
#' association (Vermunt, 2010; Bakk, Tekle & Vermunt, 2013; Asparouhov &
#' Muthén, 2014).
#'
#' The models may differ in family and in number of classes. Occasion 1's
#' class is regressed on `predictors_initial`; each later occasion's class on
#' the previous occasion's class and on `predictors_transition`, with one slope
#' per destination class shared by every origin class. The last class is the
#' reference throughout.
#'
#' **Are the two classifications related at all?** Fit the link twice, with
#' `association = "free"` and `"none"`, and compare them with [lr_test()]:
#' `lr_test(none, free)`. The `"none"` model keeps every occasion's class
#' sizes (and covariate effects) but lets no class depend on the previous one.
#'
#' **Survey data.** Pass `strata` and `cluster` (and sampling `weights`), or
#' fit every model with the same design and leave them out: the link then
#' takes the design from the models. Under a design, or with sampling
#' weights, the standard errors are a sandwich that sums each case's
#' contribution within its cluster, and [lr_test()] applies the
#' scaling correction a weighted likelihood needs.
#'
#' **New cases.** [predict()][predict.linked_model] classifies new cases
#' under every model and then by the link; [report_methods()] writes the
#' methods paragraph.
#'
#' @param models A list of two or more fitted models (from [fit_mixture()],
#'   [fit_gmm()] or similar), in occasion order, each fitted on the same cases
#'   in the same row order. Names, if given, label the occasions.
#' @param predictors_initial,predictors_transition Optional covariates for the
#'   first occasion's class and for the later occasions' classes: a numeric
#'   vector, matrix or data frame with one row per case.
#' @param correction `"ML"` (default) holds the classification error fixed in
#'   step 3; `"none"` treats the assigned classes as the true ones, the naive
#'   classify-analyse baseline.
#' @param weights Optional case weights: frequency counts unless
#'   `weight_type = "sampling"` or a survey design is given.
#' @param n_init Number of starting points for step 3; the first is all
#'   coefficients zero, the rest random.
#' @param random_state Optional seed for the random starts.
#' @param se `"corrected"` (default) adds to the step-3 variance the
#'   uncertainty of each model's step-1 estimates, carried through its
#'   classification-error table (Bakk, Oberski & Vermunt, 2014). The models
#'   are fitted separately, so their step-1 estimates enter as independent
#'   blocks. `"hessian"` treats the error tables as known. A model whose
#'   step-1 estimates cannot be perturbed one by one (see [covariate_se] for
#'   the families that can) or that carries a structural model of its own
#'   cannot be corrected; the standard errors are then the `"hessian"` ones,
#'   with a warning. With `correction = "none"` there is no error table to
#'   correct and `se` is ignored. `FALSE` skips the standard errors.
#' @param association `"free"` (default) regresses each later class on the
#'   previous one; `"none"` leaves that out, the model of no relation.
#' @param weight_type `"frequency"` or `"sampling"`. Default: the models' own
#'   type when the weights are taken from them, `"sampling"` when `strata` or
#'   `cluster` is given, `"frequency"` otherwise. Sampling weights are
#'   rescaled to sum to the number of cases.
#' @param strata,cluster Optional survey design, one value per case: the
#'   stratum and the primary sampling unit.
#' @param standard_errors Old way to skip the standard errors
#'   (`standard_errors = FALSE` is `se = FALSE`); still accepted.
#'
#' @return An object of class `linked_model` with the step-3 log-likelihood
#'   (`loglik`), the number of parameters, BIC, the coefficients and their
#'   covariance matrix, the implied initial class proportions (`initial`) and
#'   transition probabilities (`transitions`, one K_t x K_(t+1) matrix per pair
#'   of occasions, averaged over cases), each occasion's posterior class
#'   probabilities given the assigned classes (`posterior`), the
#'   classification-error tables (rows the assigned class, columns the true
#'   class), the modal assignments and the covariates as step 3 read them
#'   (`predictors`). With a covariate in both `predictors_initial` and
#'   `predictors_transition`, [mediation_effects()]`(link, exposure = )`
#'   splits its effect on the second model's classes into the part carried by
#'   the first model's classes and the rest.
#'
#' @references
#' Vermunt, J. K. (2010). Latent class modeling with covariates: Two improved
#' three-step approaches. *Political Analysis*, 18(4), 450-469.
#'
#' Bakk, Z., Oberski, D. L., & Vermunt, J. K. (2014). Relating latent class
#' assignments to external variables: Standard errors for correct inference.
#' *Political Analysis*, 22(4), 520-540.
#'
#' Bakk, Z., Tekle, F. B., & Vermunt, J. K. (2013). Estimating the association
#' between latent class membership and external variables using bias-adjusted
#' three-step approaches. *Sociological Methodology*, 43(1), 272-311.
#'
#' Asparouhov, T., & Muthén, B. (2014). Auxiliary variables in mixture
#' modeling: Three-step approaches using Mplus. *Structural Equation
#' Modeling*, 21(3), 329-341.
#'
#' Nylund-Gibson, K., Grimm, R., Quirk, M., & Furlong, M. (2014). A latent
#' transition mixture model using the three-step specification. *Structural
#' Equation Modeling*, 21(3), 439-454.
#'
#' @examples
#' \donttest{
#' set.seed(1)
#' n  <- 400
#' s1 <- sample(1:3, n, replace = TRUE)
#' s2 <- ifelse(runif(n) < c(0.8, 0.5, 0.2)[s1], 1, 2)
#' X1 <- sapply(1:5, function(j) rbinom(n, 1, c(0.9, 0.5, 0.1)[s1]))
#' X2 <- sapply(1:4, function(j) rnorm(n, c(0, 3)[s2]))
#' a <- fit_mixture(X1, n_classes = 3, measurement = "binary", n_init = 5)
#' b <- fit_mixture(X2, n_classes = 2, measurement = "continuous", n_init = 5)
#' link <- link_models(list(early = a, late = b))
#' link
#' # Are the two classifications related?
#' none <- link_models(list(early = a, late = b), association = "none")
#' lr_test(none, link)
#' }
#' @export
link_models <- function(models,
                        predictors_initial    = NULL,
                        predictors_transition = NULL,
                        correction            = c("ML", "none"),
                        weights               = NULL,
                        n_init                = 10,
                        random_state          = NULL,
                        se                    = c("corrected", "hessian"),
                        association           = c("free", "none"),
                        weight_type           = NULL,
                        strata                = NULL,
                        cluster               = NULL,
                        standard_errors       = NULL) {
  init_expr   <- substitute(predictors_initial)
  trans_expr  <- substitute(predictors_transition)
  call        <- match.call()
  correction  <- match.arg(correction)
  # `se = FALSE` skips them; `standard_errors` is its old, logical form.
  if (!is.null(standard_errors)) {
    if (!isTRUE(standard_errors) && !identical(standard_errors, FALSE))
      stop("`standard_errors` must be TRUE or FALSE.", call. = FALSE)
    if (!missing(se) && !identical(se, FALSE) && !standard_errors)
      stop("`standard_errors` is the old name of `se = FALSE`; give one of ",
           "them.", call. = FALSE)
  }
  standard_errors <- !identical(se, FALSE) && !identical(standard_errors, FALSE)
  se          <- if (standard_errors) match.arg(se) else "corrected"
  association <- match.arg(association)
  if (!is.list(models) || inherits(models, "mixture_model") || length(models) < 2L)
    stop("`models` must be a list of at least two fitted models, one per ",
         "occasion.", call. = FALSE)
  if (any(vapply(models, inherits, TRUE, "lta_model")))
    stop("`models` must be cross-sectional mixture models; a latent ",
         "transition model is linked over its occasions by ",
         "`fit_lta(n_steps = 3)`.", call. = FALSE)

  post <- lapply(models, class_assignments, type = "posterior")
  n <- nrow(post[[1L]])
  if (any(vapply(post, nrow, 1L) != n))
    stop("The models were fitted on different numbers of cases. Fit every ",
         "model on the same cases, in the same row order.", call. = FALSE)
  des     <- .link_design(models, weights, weight_type, strata, cluster, n)
  weights <- des$weights

  labels <- names(models)
  if (is.null(labels) || any(!nzchar(labels)))
    labels <- paste("Time", seq_along(models))

  # Step 2, the rule the three-step fit_lta() uses: modal assignment, one
  # table per model, rows the assigned class and columns the true one.
  W <- vapply(post, max.col, integer(n), ties.method = "first")
  D <- lapply(post, function(p) {
    d <- .classification_error(p, assignment = "modal", weights = weights)$D
    if (correction == "none") d[] <- diag(ncol(p))
    d
  })

  # A bare vector is named after the expression the user passed for it.
  prep <- function(x, label, expr) {
    if (is.null(x)) return(NULL)
    .lta_design(x, n, label, expr)[, -1L, drop = FALSE]
  }
  Zd <- prep(predictors_initial, "predictors_initial", init_expr)
  Zt <- prep(predictors_transition, "predictors_transition", trans_expr)
  fit <- .link_step3(W, D, Zd, Zt,
                     weights, n_init = n_init, random_state = random_state,
                     standard_errors = standard_errors, labels = labels,
                     association = association)
  score_with <- fit$score_with
  fit$score_with <- NULL

  # Each case's step-3 score, for the sandwich and for lr_test()'s scaling.
  S3 <- .meat_weights(weights, des$weight_type) *
    fit$scores$G[fit$scores$grp, , drop = FALSE]
  meat <- function(S) .score_meat(S, des$strata, des$cluster, des$survey,
                                  n = .meat_n(weights, des$weight_type))
  label3 <- if (des$survey) "survey-linearized sandwich" else "robust sandwich"

  fit$se_method <- NULL
  if (!is.null(fit$vcov)) {
    B_inv <- fit$vcov
    fit$se_method <- "Inverse observed information of step 3 (classification error known)"
    if (des$sandwich) {
      fit$vcov <- B_inv %*% meat(S3) %*% B_inv
      fit$se_method <- sprintf("Step-3 %s (classification error known)", label3)
    }
    if (correction == "ML" && se == "corrected") {
      pieces <- .link_step1_term(models, W, weights, fit$classification_error,
                                 B_inv, score_with,
                                 design = des$sandwich)
      if (is.null(pieces)) {
        warning("The step-1 correction is not available for at least one ",
                "of these models (its family, or a structural model of its ",
                "own); the standard errors treat the classification error as ",
                "known (se = \"hessian\"). See ?link_models.", call. = FALSE)
      } else {
        fit$vcov <- .link_corrected_vcov(fit$vcov, B_inv, pieces, meat,
                                         des$sandwich)
        fit$se_method <- if (des$sandwich)
          sprintf(paste("Bakk-Oberski-Vermunt corrected: step 3's %s plus",
                        "each model's step-1 uncertainty"), label3)
        else
          paste("Bakk-Oberski-Vermunt corrected: step 3's inverse",
                "observed information plus each model's step-1",
                "uncertainty")
      }
    }
    dimnames(fit$vcov) <- dimnames(B_inv)
    fit$se <- sqrt(pmax(diag(fit$vcov), 0))
  }
  fit$correction        <- correction
  fit$association       <- association
  fit$weights           <- weights
  fit$weight_type       <- des$weight_type
  fit$strata            <- des$strata
  fit$cluster           <- des$cluster
  fit$has_survey_design <- des$survey
  fit$call              <- call
  fit$random_state      <- random_state
  fit$n_init            <- n_init
  fit$se_type           <- if (correction == "ML") se else "hessian"
  # The covariates as step 3 read them (missing values completed), kept for
  # mediation_effects(), which evaluates the class probabilities at them.
  fit$predictors        <- list(initial = Zd, transition = Zt)
  fit$models            <- models
  fit
}

# Where the weights and the design come from, and what the variance must do
# with them. Explicit arguments win; with none given, a design (or sampling
# weights) that every model shares is inherited, and models that disagree are
# refused, since one step 3 cannot be weighted two ways. `sandwich` is TRUE
# under a design or sampling weights other than all ones: the step-3
# likelihood is then a pseudo-likelihood and its Hessian alone is not the
# variance. `survey` is TRUE when strata or clusters were declared.
.link_design <- function(models, weights, weight_type, strata, cluster, n) {
  own <- is.null(weights) && is.null(strata) && is.null(cluster)
  if (own) {
    carries <- vapply(models, function(m)
      isTRUE(m$has_survey_design) ||
        (!is.null(m$sample_weights) && any(m$sample_weights != 1)), TRUE)
    if (any(carries)) {
      m1 <- models[[which(carries)[1L]]]
      same <- vapply(models, function(m)
        isTRUE(all.equal(m$sample_weights, m1$sample_weights)) &&
          identical(m$weight_type %||% "sampling", m1$weight_type %||% "sampling") &&
          isTRUE(m$has_survey_design) == isTRUE(m1$has_survey_design) &&
          (!isTRUE(m1$has_survey_design) ||
             (identical(as.vector(m$strata), as.vector(m1$strata)) &&
                identical(as.vector(m$cluster), as.vector(m1$cluster)))), TRUE)
      if (!all(same))
        stop("The models were fitted with different weights or survey designs. ",
             "Fit them with the same ones, or pass `weights`, `strata` and ",
             "`cluster` to link_models().", call. = FALSE)
      weights     <- m1$sample_weights
      weight_type <- weight_type %||% (m1$weight_type %||% "sampling")
      if (isTRUE(m1$has_survey_design)) {
        strata  <- m1$strata
        cluster <- m1$cluster
      }
    }
  }
  survey <- !is.null(strata) || !is.null(cluster)
  weight_type <- match.arg(weight_type %||% if (survey) "sampling" else "frequency",
                           c("frequency", "sampling"))
  if (is.null(weights)) weights <- rep(1, n)
  if (length(weights) != n || any(!is.finite(weights)) || any(weights < 0))
    stop("`weights` must be one non-negative number per case.", call. = FALSE)
  for (a in c("strata", "cluster")) {
    v <- get(a)
    if (!is.null(v) && (length(v) != n || anyNA(v)))
      stop(sprintf("`%s` must have one non-missing value per case.", a),
           call. = FALSE)
  }
  if (weight_type == "sampling") weights <- weights * n / sum(weights)
  if (survey) {
    if (is.null(strata))  strata  <- rep(1L, n)
    if (is.null(cluster)) cluster <- seq_len(n)
  }
  list(weights = weights, weight_type = weight_type,
       strata = if (survey) strata, cluster = if (survey) cluster,
       survey = survey,
       sandwich = survey || (weight_type == "sampling" && any(weights != 1)))
}

# The step-1 pieces of the corrected variance, one list per model: C_t =
# d(total step-3 score) / d theta1_t' (Bakk, Oberski & Vermunt, 2014, eq. 17),
# the model's step-1 inverse information D1_t, and, under a design, its
# weighted case scores S1_t and its prior's curvature Hp1_t. Moving model t's
# step-1 estimates moves its posteriors and so its error table, with the modal
# classes held where step 2 put them; the other tables stay at `D0`, the ones
# step 3 used. `B_inv` is (-H3)^-1; `score_with(Dlist)` is the total step-3
# score at the estimates. NULL when a model has no step-1 packing
# (.step1_pack()) or a structural model of its own.
.link_step1_term <- function(models, W, weights, D0, B_inv, score_with,
                             design = FALSE) {
  out <- vector("list", length(models))
  for (t in seq_along(models)) {
    m  <- models[[t]]
    X  <- m$data
    if (!is.null(m$sm) || is.null(X)) return(NULL)
    th1 <- .step1_pack(m)
    if (is.null(th1) || !length(th1)) return(NULL)
    p1 <- length(th1)
    h1 <- .step1_fd_step * pmax(1, abs(th1))
    score_of <- function(v) {
      ms <- .step1_unpack(m, v)
      r  <- exp(e_step(ms, X, NULL)$log_resp)
      Dl <- D0
      Dl[[t]] <- .classification_error(r, assignment = "modal",
                                       weights = weights, assigned = W[, t])$D
      score_with(Dl)
    }
    C <- vapply(seq_len(p1), function(j) {
      a <- th1; a[j] <- a[j] + h1[j]
      b <- th1; b[j] <- b[j] - h1[j]
      (score_of(a) - score_of(b)) / (2 * h1[j])
    }, numeric(nrow(B_inv)))
    dim(C) <- c(nrow(B_inv), p1)
    S1 <- .step1_case_scores(m, X, th1, weights)
    d1 <- .step1_variance(m, X, th1, S1, weights,
                          if (p1 <= .step1_hessian_max) "hessian" else "outer")
    out[[t]] <- list(C = C, D1 = d1$V, S1 = S1,
                     Hp1 = if (design) .step1_prior_hessian(m, X, th1))
  }
  out
}

# The curvature of a step-1 model's log-prior at theta1, zero where the model
# carries no prior (or one that cannot be priced). The prior reads no cases,
# so it is the part of the penalised information a sandwich's meat lacks.
.step1_prior_hessian <- function(m, X, th1) {
  m0 <- tryCatch(.em_prior_marginals(m, X), error = function(e) NULL)
  lp <- function(v) tryCatch(
    .em_log_prior(.step1_unpack(m, v), X, marginals = m0),
    error = function(e) NA_real_)
  if (!is.finite(lp(th1))) return(matrix(0, length(th1), length(th1)))
  .step1_fd_hessian(lp, th1)
}

# The corrected variance. Without a sandwich: step 3's inverse information
# plus sum_t J_t D1_t J_t', J_t = B_inv C_t, the models' step-1 covariances
# independent blocks (they are separate fits). Under a design or sampling
# weights: step 3's sandwich `V3` plus the same sum with each D1_t replaced by
# that model's own design sandwich, D1_t (B1_t - Hp1_t) D1_t -- each step's
# uncertainty measured the way its own estimator's is.
.link_corrected_vcov <- function(V3, B_inv, pieces, meat, sandwich) {
  V <- V3
  for (p in pieces) {
    D1 <- p$D1
    if (sandwich) D1 <- D1 %*% (meat(p$S1) - p$Hp1) %*% D1
    J <- B_inv %*% p$C
    V <- V + J %*% D1 %*% t(J)
  }
  (V + t(V)) / 2
}

# The pieces of step 3's likelihood for a set of rows: the log error tables
# indexed by each row's assigned classes, and the initial and transition
# logits. Shared by the fit (on the collapsed rows) and by predict() (on new
# cases), so the two cannot drift apart. `K` the classes per occasion, `D`
# the error tables, `W` the assigned classes, `Zd`/`Zt` the covariates
# without an intercept (or NULL); `free` FALSE drops the origin dummies.
.link_eval <- function(K, D, W, Zd, Zt, free = TRUE) {
  Tn <- length(K)
  P  <- nrow(W)
  nd <- if (is.null(Zd)) 0L else ncol(Zd)
  nt <- if (is.null(Zt)) 0L else ncol(Zt)
  Zd1 <- cbind(matrix(1, P, 1L), Zd)
  logD <- lapply(seq_len(Tn), function(t)
    log(pmax(D[[t]], 1e-300))[W[, t], , drop = FALSE])
  no <- if (free) 1L else 0L
  dims <- c(list(c(K[1L] - 1L, 1L + nd)),
            lapply(seq_len(Tn - 1L), function(t)
              c(K[t + 1L] - 1L, 1L + no * (K[t] - 1L) + nt)))
  len  <- vapply(dims, prod, 1)
  end  <- cumsum(len)
  block <- function(par, b) matrix(par[(end[b] - len[b] + 1):end[b]], dims[[b]][1L])
  # Row-wise log-sum-exp for the few columns a class table has, with the
  # column loop in R and the row sum in .rowSums(): logsumexp()'s general
  # form spent a third of a fit's time in rowSums()'s argument checks.
  lse <- function(x) {
    nc <- ncol(x)
    m  <- x[, 1L]
    for (j in seq_len(nc)[-1L]) m <- pmax(m, x[, j])
    fin <- is.finite(m)
    m[!fin] <- 0
    out <- m + log(.rowSums(exp(x - m), length(m), nc))
    out
  }
  log_softmax0 <- function(eta) {
    eta <- cbind(eta, 0)
    eta - lse(eta)
  }
  log_init <- function(par) log_softmax0(Zd1 %*% t(block(par, 1L)))
  log_tau  <- function(par, t, k) {
    B   <- block(par, t + 1L)
    Kt  <- K[t]
    eta <- matrix(B[, 1L], P, nrow(B), byrow = TRUE)
    if (free && k < Kt) eta <- eta + matrix(B[, 1L + k], P, nrow(B), byrow = TRUE)
    if (nt) eta <- eta + Zt %*% t(B[, 1L + no * (Kt - 1L) + seq_len(nt), drop = FALSE])
    log_softmax0(eta)
  }
  rmax <- function(x) {
    m <- x[, 1L]
    for (j in seq_len(ncol(x))[-1L]) m <- pmax(m, x[, j])
    m[!is.finite(m)] <- 0
    m
  }
  # Every origin's transition probabilities at transition t, a list of K_t
  # P x K_(t+1) matrices: the intercept and covariate part is shared by the
  # origins and built once, and the softmax is taken on probabilities with
  # each row scaled by its largest logit.
  tau_all <- function(par, t) {
    B    <- block(par, t + 1L)
    Kt   <- K[t]
    Kn1  <- nrow(B)
    base <- matrix(B[, 1L], P, Kn1, byrow = TRUE)
    if (nt) base <- base + Zt %*% t(B[, 1L + no * (Kt - 1L) + seq_len(nt), drop = FALSE])
    lapply(seq_len(Kt), function(k) {
      eta <- if (free && k < Kt) base + rep(B[, 1L + k], each = P) else base
      m <- pmax(rmax(eta), 0)
      e <- exp(cbind(eta, 0) - m)
      e / .rowSums(e, P, Kn1 + 1L)
    })
  }
  # Forward recursion over the occasions: la[[t]][i, s] is the log of the
  # joint probability of the assignments up to t and true class s at t. The
  # sum over the previous class is taken on probabilities, each row scaled by
  # its largest term first, so nothing underflows.
  forward <- function(par, lD = logD) {
    la <- list(log_init(par) + lD[[1L]])
    for (t in seq_len(Tn - 1L)) {
      m <- rmax(la[[t]])
      A <- exp(la[[t]] - m)
      tau <- tau_all(par, t)
      S <- 0
      for (k in seq_len(K[t])) S <- S + A[, k] * tau[[k]]
      la[[t + 1L]] <- log(S) + m + lD[[t + 1L]]
    }
    la
  }
  ll_pattern <- function(par, lD = logD) lse(forward(par, lD)[[Tn]])
  backward <- function(par, lD) {
    lb <- vector("list", Tn)
    lb[[Tn]] <- matrix(0, P, K[Tn])
    for (t in rev(seq_len(Tn - 1L))) {
      nx <- lb[[t + 1L]] + lD[[t + 1L]]
      m  <- rmax(nx)
      E  <- exp(nx - m)
      tau <- tau_all(par, t)
      lb[[t]] <- vapply(seq_len(K[t]), function(k)
        log(.rowSums(tau[[k]] * E, P, K[t + 1L])) + m, numeric(P))
      dim(lb[[t]]) <- c(P, K[t])
    }
    lb
  }
  # Each occasion's posterior of the true class given every assigned class
  # and the covariates: forward times backward over the chain.
  posterior <- function(par) {
    la  <- forward(par)
    lb  <- backward(par, logD)
    tot <- lse(la[[Tn]])
    lapply(seq_len(Tn), function(t) exp(la[[t]] + lb[[t]] - tot))
  }
  # Each row's score, P x npar, in closed form: a multinomial logit's score
  # is (posterior - fitted) times the regressor, with the posterior of the
  # occasion's class for the initial block and of the (origin, destination)
  # pair for a transition block. One forward-backward pass; the step-1
  # correction differences this over every step-1 parameter, which by
  # finite differences of the likelihood cost forty seconds on 1,500 cases
  # with a covariate.
  scores <- function(par, lD = logD) {
    la  <- forward(par, lD)
    lb  <- backward(par, lD)
    tot <- lse(la[[Tn]])
    G   <- matrix(0, P, sum(len))
    K1  <- K[1L]
    r1  <- (exp(la[[1L]] + lb[[1L]] - tot) - exp(log_init(par)))[, -K1, drop = FALSE]
    for (c in seq_len(1L + nd))
      G[, (c - 1L) * (K1 - 1L) + seq_len(K1 - 1L)] <- r1 * Zd1[, c]
    for (t in seq_len(Tn - 1L)) {
      Kt  <- K[t]; Kn <- K[t + 1L]
      off <- end[t + 1L] - len[t + 1L]
      col <- function(j) off + (j - 1L) * (Kn - 1L) + seq_len(Kn - 1L)
      nx  <- lb[[t + 1L]] + lD[[t + 1L]]
      tau <- tau_all(par, t)
      for (k in seq_len(Kt)) {
        xi <- exp(la[[t]][, k] + nx - tot) * tau[[k]]
        r  <- (xi - .rowSums(xi, P, Kn) * tau[[k]])[, -Kn, drop = FALSE]
        G[, col(1L)] <- G[, col(1L)] + r
        if (free && k < Kt) G[, col(1L + k)] <- G[, col(1L + k)] + r
        for (c in seq_len(nt)) {
          j <- 1L + no * (Kt - 1L) + c
          G[, col(j)] <- G[, col(j)] + r * Zt[, c]
        }
      }
    }
    G
  }
  list(npar = sum(len), log_init = log_init, log_tau = log_tau,
       ll_pattern = ll_pattern, posterior = posterior, scores = scores,
       logD = logD, nd = nd, nt = nt)
}

# Step 3 on the assigned classes. `W` is n x T (modal classes), `D` a list of
# the T error tables (rows assigned, columns true), `Zd` / `Zt` the covariate
# matrices without an intercept, or NULL. Separate from link_models() so that
# a step 1 and step 2 obtained elsewhere can be handed in directly.
.link_step3 <- function(W, D, Zd = NULL, Zt = NULL, weights = NULL,
                        n_init = 10, random_state = NULL,
                        standard_errors = TRUE, labels = NULL,
                        association = "free") {
  W  <- as.matrix(W)
  n  <- nrow(W)
  Tn <- ncol(W)
  K  <- vapply(D, ncol, 1L)
  free <- identical(association, "free")
  if (is.null(weights)) weights <- rep(1, n)
  if (is.null(labels)) labels <- paste("Time", seq_len(Tn))
  nd <- if (is.null(Zd)) 0L else ncol(Zd)
  nt <- if (is.null(Zt)) 0L else ncol(Zt)
  cov_names <- function(Z, nz) if (nz)
    colnames(Z) %||% paste0("x", seq_len(nz)) else character(0)

  # The likelihood reads a case only through its assigned classes and its
  # covariate values, so cases that agree on both are one row with the summed
  # weight: exact, and a few dozen rows instead of the sample.
  key  <- do.call(paste, c(as.data.frame(cbind(W, Zd, Zt)), sep = "\r"))
  grp  <- match(key, unique(key))
  keep <- match(seq_len(max(grp)), grp)
  w    <- as.vector(rowsum(weights, grp))
  ev   <- .link_eval(K, D, W[keep, , drop = FALSE],
                     if (nd) Zd[keep, , drop = FALSE],
                     if (nt) Zt[keep, , drop = FALSE], free = free)
  ll <- function(par, lD = ev$logD) {
    v <- sum(w * ev$ll_pattern(par, lD))
    if (is.finite(v)) v else -1e300
  }

  # The closed-form gradient (.link_eval()'s scores, one row per distinct
  # pattern, per unit weight).
  grad <- function(par, lD = ev$logD) colSums(w * ev$scores(par, lD))

  # Each start climbs by BHHH: the curvature is the weighted outer product of
  # the rows' scores, which the gradient has already formed, so a step costs
  # one score pass and a likelihood or two. Step halving keeps every step
  # uphill. On 40,000 distinct rows (two covariates) it reaches the maximum
  # from every start in 6-7 steps, under a second each; a general
  # quasi-Newton search took 7-21 s per start and from the all-zero start
  # stopped 23 log-likelihood units short.
  bhhh <- function(par, maxit = 1000L) {
    f <- ll(par)
    for (it in seq_len(maxit)) {
      G <- ev$scores(par)
      G[!is.finite(G)] <- 0
      g <- colSums(w * G)
      B <- crossprod(G * sqrt(w))
      step <- tryCatch(solve(B + diag(1e-8 * max(1, max(diag(B))), length(par)), g),
                       error = function(e) g)
      a <- 1
      repeat {
        cand <- par + a * step
        fc <- ll(cand)
        if (fc >= f) break
        a <- a / 2
        if (a < 1e-6) break
      }
      if (a < 1e-6) break
      df <- fc - f
      par <- cand; f <- fc
      if (df < 1e-12 * (abs(f) + 1)) break
    }
    list(par = par, value = f)
  }

  npar <- ev$npar
  if (!is.null(random_state)) set.seed(random_state)
  starts <- c(list(numeric(npar)),
              lapply(seq_len(max(0L, n_init - 1L)), function(i) stats::rnorm(npar)))
  runs <- lapply(starts, bhhh)
  lls  <- vapply(runs, `[[`, 0, "value")
  best <- runs[[which.max(lls)]]$par

  # A few Newton steps on the closed-form gradient (its Hessian by central
  # differences of it) take the climb's stopping point to the maximum;
  # accepted only while they raise the log-likelihood.
  hess <- function(par) {
    H <- vapply(seq_along(par), function(j) {
      h <- 1e-5 * max(1, abs(par[j]))
      e <- replace(numeric(length(par)), j, h)
      (grad(par + e) - grad(par - e)) / (2 * h)
    }, numeric(length(par)))
    dim(H) <- c(length(par), length(par))
    (H + t(H)) / 2
  }
  # The curvature barely moves over steps this small, so it is formed once
  # for the steps, and again at the end (where the standard errors read it)
  # only if the steps moved the estimates by more than 1e-6.
  H <- hess(best)
  moved <- 0
  for (it in 1:5) {
    step <- tryCatch(solve(H, grad(best)), error = function(e) NULL)
    if (is.null(step)) break
    cand <- best - step
    if (ll(cand) < ll(best)) break
    best <- cand
    moved <- moved + max(abs(step))
    if (max(abs(step)) < 1e-10) break
  }
  if (moved > 1e-6) H <- hess(best)
  loglik <- ll(best)

  # Names in the model's own terms: the destination class, then what it is
  # regressed on.
  cls <- function(t, k) sprintf("%s Class %d", labels[t], k)
  nm <- c(as.vector(outer(seq_len(K[1L] - 1L), c("(Intercept)", cov_names(Zd, nd)),
                          function(k, v) paste(cls(1L, k), "~", v))))
  for (t in seq_len(Tn - 1L)) {
    rhs <- c("(Intercept)", if (free && K[t] > 1L) cls(t, seq_len(K[t] - 1L)),
             cov_names(Zt, nt))
    nm <- c(nm, as.vector(outer(seq_len(K[t + 1L] - 1L), rhs,
                                function(k, v) paste(cls(t + 1L, k), "~", v))))
  }
  names(best) <- nm

  # Each distinct row's score per unit weight: what the sandwich and
  # lr_test()'s scaling expand back to the cases.
  G <- ev$scores(best)

  vc <- NULL
  if (standard_errors) {
    vc <- tryCatch(solve(-H), error = function(e) NULL)
    if (!is.null(vc)) dimnames(vc) <- list(nm, nm)
  }

  # Average implied proportions and transition probabilities over the cases.
  avg <- function(M) colSums(M * w) / sum(w)
  initial <- avg(exp(ev$log_init(best)))
  names(initial) <- cls(1L, seq_len(K[1L]))
  transitions <- lapply(seq_len(Tn - 1L), function(t) {
    M <- t(vapply(seq_len(K[t]), function(k) avg(exp(ev$log_tau(best, t, k))),
                  numeric(K[t + 1L])))
    dimnames(M) <- list(cls(t, seq_len(K[t])), cls(t + 1L, seq_len(K[t + 1L])))
    M
  })
  names(transitions) <- paste(labels[-Tn], "->", labels[-1L])
  pp <- ev$posterior(best)
  posterior <- lapply(seq_len(Tn), function(t) {
    M <- pp[[t]][grp, , drop = FALSE]
    dimnames(M) <- list(NULL, paste("Class", seq_len(K[t])))
    M
  })
  names(posterior) <- labels

  structure(list(
    loglik               = loglik,
    n_parameters         = npar,
    n_obs                = sum(weights),
    n_cases              = n,
    bic                  = -2 * loglik + npar * log(sum(weights)),
    coefficients         = best,
    vcov                 = vc,
    se                   = if (is.null(vc)) NULL else sqrt(pmax(diag(vc), 0)),
    initial              = initial,
    transitions          = transitions,
    posterior            = posterior,
    classification_error = D,
    modal                = W,
    n_classes            = K,
    labels               = labels,
    n_predictors         = c(initial = nd, transition = nt),
    predictor_names      = list(initial = cov_names(Zd, nd),
                                transition = cov_names(Zt, nt)),
    start_loglik         = lls,
    hessian              = H,
    scores               = list(G = G, grp = grp),
    # The total step-3 score at the estimates with other error tables in place
    # of `D`: what the step-1 term of the corrected variance differences.
    score_with           = function(Dl) grad(best, lapply(seq_len(Tn), function(t)
      log(pmax(Dl[[t]], 1e-300))[W[keep, t], , drop = FALSE]))),
    class = "linked_model")
}

#' Classify new cases under a three-step link
#'
#' Assigns each new case to its most likely class under every linked model
#' (each model's own [predict()][predict.mixture_model]), then uses the link to
#' turn those assignments into each occasion's probability of the true class:
#' the step-3 posterior, which reads every occasion's assignment and the
#' estimated relation between them. On the estimation sample it reproduces
#' the fit's own `posterior`.
#'
#' @param object A fit from [link_models()].
#' @param newdata A list with one element per linked model, in the order (or
#'   with the names) the models were linked in, each holding that model's
#'   indicators for the new cases as its own `predict()` method expects. Every
#'   element has the same cases in the same row order.
#' @param predictors_initial,predictors_transition The new cases' covariates,
#'   required when the link was fitted with them.
#' @param type `"modal"` (default) the most probable class at each occasion,
#'   `"posterior"` the probabilities, `"both"` a data frame of the two.
#' @param ... Unused.
#'
#' @return A list with one element per occasion, each in the format
#'   [class_assignments()] returns for that `type`; `NA` for a case some
#'   model cannot classify.
#'
#' @examples
#' \donttest{
#' set.seed(1)
#' n  <- 400
#' s1 <- sample(1:2, n, replace = TRUE)
#' s2 <- ifelse(runif(n) < c(0.8, 0.2)[s1], 1, 2)
#' X1 <- sapply(1:5, function(j) rbinom(n, 1, c(0.85, 0.15)[s1]))
#' X2 <- sapply(1:5, function(j) rbinom(n, 1, c(0.85, 0.15)[s2]))
#' a <- fit_mixture(X1[1:300, ], n_classes = 2, measurement = "binary", n_init = 5)
#' b <- fit_mixture(X2[1:300, ], n_classes = 2, measurement = "binary", n_init = 5)
#' link <- link_models(list(early = a, late = b))
#' predict(link, list(X1[301:400, ], X2[301:400, ]), type = "posterior")
#' }
#' @export
predict.linked_model <- function(object, newdata, predictors_initial = NULL,
                                 predictors_transition = NULL,
                                 type = c("modal", "posterior", "both"), ...) {
  type <- match.arg(type)
  if (missing(newdata) || is.null(newdata))
    stop("`newdata` is required; for the estimation sample use ",
         "`object$posterior`.", call. = FALSE)
  Tn <- length(object$n_classes)
  if (!is.list(newdata) || is.data.frame(newdata) || length(newdata) != Tn)
    stop(sprintf(paste("`newdata` must be a list with one element per linked",
                       "model (%d), each that model's indicators."), Tn),
         call. = FALSE)
  if (!is.null(names(newdata)) && all(object$labels %in% names(newdata)))
    newdata <- newdata[object$labels]
  W <- vapply(seq_len(Tn), function(t)
    as.integer(predict(object$models[[t]], newdata[[t]], type = "modal")),
    integer(NROW(newdata[[1L]])))
  if (!is.matrix(W)) W <- matrix(W, ncol = Tn)
  n <- nrow(W)
  need <- object$n_predictors %||% c(initial = 0L, transition = 0L)
  prep <- function(x, label, k) {
    if (k == 0L) {
      if (!is.null(x))
        stop(sprintf("The link was fitted without `%s`.", label), call. = FALSE)
      return(NULL)
    }
    if (is.null(x))
      stop(sprintf("The link was fitted with `%s`; supply it for the new cases.",
                   label), call. = FALSE)
    Z <- .lta_design(x, n, label)[, -1L, drop = FALSE]
    if (ncol(Z) != k)
      stop(sprintf("`%s` has %d column(s); the link was fitted with %d.",
                   label, ncol(Z), k), call. = FALSE)
    Z
  }
  Zd <- prep(predictors_initial, "predictors_initial", need[["initial"]])
  Zt <- prep(predictors_transition, "predictors_transition", need[["transition"]])
  ok <- stats::complete.cases(W) &
    (if (is.null(Zd)) TRUE else stats::complete.cases(Zd)) &
    (if (is.null(Zt)) TRUE else stats::complete.cases(Zt))
  K <- object$n_classes
  post <- lapply(seq_len(Tn), function(t)
    matrix(NA_real_, n, K[t], dimnames = list(NULL, paste("Class", seq_len(K[t])))))
  if (any(ok)) {
    ev <- .link_eval(K, object$classification_error, W[ok, , drop = FALSE],
                     if (!is.null(Zd)) Zd[ok, , drop = FALSE],
                     if (!is.null(Zt)) Zt[ok, , drop = FALSE],
                     free = !identical(object$association, "none"))
    pp <- ev$posterior(unname(object$coefficients))
    for (t in seq_len(Tn)) post[[t]][ok, ] <- pp[[t]]
  }
  out <- lapply(post, function(p) {
    cls  <- rep(NA_integer_, n)
    prob <- rep(NA_real_, n)
    cls[ok]  <- max.col(p[ok, , drop = FALSE], ties.method = "first")
    prob[ok] <- p[cbind(which(ok), cls[ok])]
    switch(type,
           posterior = p,
           modal     = cls,
           both      = data.frame(class = cls, probability = prob, p,
                                  check.names = FALSE))
  })
  names(out) <- object$labels
  out
}

#' @export
print.linked_model <- function(x, digits = 3, ...) {
  cat(sprintf("Three-step link of %d mixture models (%s); classes %s\n",
              length(x$n_classes), paste(x$labels, collapse = ", "),
              paste(x$n_classes, collapse = " -> ")))
  if (identical(x$association, "none"))
    cat("No association: each class depends on its covariates only\n")
  # Every model was fitted to the same cases (checked when linking), so one
  # count describes every step (?missing_data).
  if (!is.null(x$n_cases))
    cat(sprintf("Cases: %d, the same in every model%s\n", x$n_cases,
                if (isTRUE(x$has_survey_design)) "; survey design" else ""))
  cat(sprintf("Log-likelihood %.3f, %d parameters, BIC %.3f\n\n",
              x$loglik, x$n_parameters, x$bic))
  tab <- cbind(Estimate = x$coefficients,
               SE = if (is.null(x$se)) NA_real_ else x$se)
  print(round(tab, digits))
  cat("\nTransition probabilities (averaged over cases):\n")
  for (nm in names(x$transitions)) {
    cat(nm, "\n")
    print(round(x$transitions[[nm]], digits))
  }
  if (!is.null(x$se_method)) cat("\nStandard errors:", x$se_method, "\n")
  invisible(x)
}

#' @export
coef.linked_model <- function(object, ...) object$coefficients

#' @export
vcov.linked_model <- function(object, ...) object$vcov

#' @export
logLik.linked_model <- function(object, ...)
  structure(object$loglik, df = object$n_parameters, nobs = object$n_obs,
            class = "logLik")
