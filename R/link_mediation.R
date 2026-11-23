# ------------------------------------------------------------------------------
# mediation_effects() on a link_models() fit: a covariate x that predicts the
# first model's class (the mediator, C1) and the second model's class (the
# outcome, C2), and the part of its effect on C2 that runs through C1.
# ------------------------------------------------------------------------------
#
# The link's step 3 is P(C1 = m | x) (the initial logit) and P(C2 = j | C1 =
# m, x) (the transition logit, one x slope per destination shared by every
# origin). With Q_j(a, b) = sum_m P(C1 = m | x_b) P(C2 = j | m, x_a), the C2
# model set at exposure x_a and the C1 classes at x_b, the five contrasts are
# those of the class-as-mediator helper (R/class_mediation.R), one set per C2
# class. Each C2 class is a probability, so the effects on the classes sum to
# zero. Other covariates are held at their step-3 means or averaged over the
# cases (with the link's weights). Delta method over every step-3
# coefficient on vcov(link), whatever `se` the link used.

.link_effects_table <- function(fit, exposure, values, level, scale, covariates_at) {
  K  <- fit$n_classes
  if (length(K) != 2L)
    stop(paste0("The effects through a latent mediator need exactly two linked ",
                "models (the mediator's, then the outcome's); this link has ",
                length(K), "."), call. = FALSE)
  if (identical(fit$association, "none"))
    stop(paste0("This link has association = \"none\", so the second model's ",
                "classes do not depend on the first's and nothing runs through ",
                "them. Fit it with association = \"free\"."), call. = FALSE)
  Zd <- fit$predictors$initial
  Zt <- fit$predictors$transition
  if (is.null(fit$predictors) && (fit$n_predictors[["initial"]] %||% 0L) > 0L)
    stop("This link was fitted by an older version of the package; refit it.",
         call. = FALSE)
  if (is.null(Zd) || !(exposure %in% colnames(Zd)))
    stop(sprintf(paste0("`%s` is not in `predictors_initial`, so it does not move ",
                        "anyone between the first model's classes. Link the ",
                        "models with `%s` in predictors_initial (and in ",
                        "predictors_transition for a direct effect)."),
                 exposure, exposure), call. = FALSE)
  V <- fit$vcov
  if (is.null(V))
    stop("This link has no covariance matrix (standard_errors = FALSE), so the ",
         "effects have no standard errors.", call. = FALSE)

  w  <- fit$weights %||% rep(1, nrow(Zd))
  xs <- Zd[w > 0, exposure]
  if (is.null(values)) {
    u <- sort(unique(xs))
    values <- if (length(u) == 2L) u else
      c(stats::weighted.mean(xs, w[w > 0]),
        stats::weighted.mean(xs, w[w > 0]) + stats::sd(xs))
  }
  if (!is.numeric(values) || length(values) != 2L || anyNA(values))
    stop("`values` must be two numbers: the exposure's reference and target values.",
         call. = FALSE)

  # The rows the probabilities are evaluated at: the weighted means, or every
  # case with positive weight (then averaged with the weights).
  rows <- function(Z) {
    if (is.null(Z)) return(NULL)
    Z <- Z[w > 0, , drop = FALSE]
    if (covariates_at == "means")
      matrix(colSums(Z * w[w > 0]) / sum(w[w > 0]), 1L, dimnames = list(NULL, colnames(Z)))
    else Z
  }
  Rd <- rows(Zd); Rt <- rows(Zt)
  wr <- if (covariates_at == "means") 1 else w[w > 0] / sum(w[w > 0])
  set_x <- function(R, v) {
    if (!is.null(R) && exposure %in% colnames(R)) R[, exposure] <- v
    R
  }
  P  <- nrow(Rd)
  W0 <- matrix(1L, P, 2L)                    # error tables are not read here
  ev <- lapply(values, function(v)
    .link_eval(K, fit$classification_error, W0, set_x(Rd, v), set_x(Rt, v)))
  K1 <- K[1L]; K2 <- K[2L]
  probs <- function(th, a, b) {              # Q_j(a, b) for every C2 class j
    pm <- exp(ev[[b]]$log_init(th))          # P x K1
    Q  <- 0
    for (m in seq_len(K1)) Q <- Q + pm[, m] * exp(ev[[a]]$log_tau(th, 1L, m))
    colSums(wr * Q)
  }
  eff <- function(th) {
    q11 <- probs(th, 2L, 2L); q00 <- probs(th, 1L, 1L)
    q10 <- probs(th, 2L, 1L); q01 <- probs(th, 1L, 2L)
    num <- rbind(q11, q10, q11, q11, q01)
    den <- rbind(q00, q00, q10, q01, q00)
    as.vector(switch(scale, difference = num - den, ratio = num / den,
                     odds_ratio = (num / (1 - num)) / (den / (1 - den))))
  }
  th  <- unname(fit$coefficients)
  est <- eff(th)
  h   <- 1e-6 * pmax(1, abs(th))
  J   <- vapply(seq_along(th), function(i) {
    e <- replace(numeric(length(th)), i, h[i])
    (eff(th + e) - eff(th - e)) / (2 * h[i])
  }, numeric(length(est)))
  J   <- matrix(J, length(est))
  se  <- sqrt(pmax(diag(J %*% V %*% t(J)), 0))
  zc  <- stats::qnorm(1 - (1 - level) / 2)
  is_ratio <- scale != "difference"
  zs  <- if (is_ratio) log(est) / (se / est) else est / se
  labs <- sprintf("%s Class %d", fit$labels[2L], seq_len(K2))
  fmt <- function(v) format(signif(v, 4))
  res <- data.frame(
    outcome    = rep(labs, each = 5L),
    comparison = sprintf("%s %s vs %s", exposure, fmt(values[2L]), fmt(values[1L])),
    effect     = rep(c("TE", "PNDE", "TNIE", "TNDE", "PNIE"), K2),
    estimate   = est, se = se, z = zs, p = 2 * stats::pnorm(-abs(zs)),
    lower      = if (is_ratio) exp(log(est) - zc * se / est) else est - zc * se,
    upper      = if (is_ratio) exp(log(est) + zc * se / est) else est + zc * se,
    stringsAsFactors = FALSE)
  attr(res, "level") <- level
  attr(res, "exposure") <- exposure
  attr(res, "values") <- values
  attr(res, "mediator") <- sprintf("%s's classes", fit$labels[1L])
  attr(res, "link") <- fit$labels
  attr(res, "direct") <- !is.null(Zt) && exposure %in% colnames(Zt)
  attr(res, "scale") <- stats::setNames(rep(scale, K2), labs)
  attr(res, "covariates_at") <- covariates_at
  attr(res, "binary") <- c(mediator = FALSE, stats::setNames(rep(FALSE, K2), labs))
  class(res) <- c("mediation_effects", "data.frame")
  res
}
