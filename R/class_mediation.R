# ==============================================================================
# The class as the mediator: effects of an exposure x on the distal outcomes
# through class membership (x -> C -> Y), for mediation_effects(exposure = ).
# ==============================================================================
#
# The fit is add_outcome(predictors = x, covariates = x, ...): a class
# regression P(k | x, w) and, per outcome, a class-specific model E[Y | k, x,
# w]. With Q(a, b) = E_w sum_k P(k | x_b, w) E[Y | k, x_a, w], the outcome
# model at exposure x_a and the class distribution at x_b,
#
#   TE = Q(1, 1) - Q(0, 0)     PNDE = Q(1, 0) - Q(0, 0)    TNIE = Q(1, 1) - Q(1, 0)
#                              TNDE = Q(1, 1) - Q(0, 1)    PNIE = Q(0, 1) - Q(0, 0)
#
# (Robins & Greenland, 1992; Pearl, 2001; VanderWeele, 2015), the class
# playing the mediator's part (Muthén & Asparouhov, 2015). Both pieces are
# read off the fitted blocks themselves, so any class regression and any
# continuous or categorical outcome block the joint step 3 fits is covered.
# Standard errors: the delta method on `vcov_joint`, over the packed
# parameters of the class regression and of every outcome block.
# ==============================================================================

# Column ranges of each block of a nested step-3 model in fit$Y.
.cm_block_cols <- function(sm) {
  nco  <- vapply(names(sm$models), function(nm)
    as.integer(sm$columns_per_model[[nm]]), 1L)
  last <- cumsum(nco)
  stats::setNames(lapply(seq_along(nco), function(j) (last[j] - nco[j] + 1L):last[j]),
                  names(sm$models))
}

# Class-specific expected outcome(s) of one outcome block at the rows of X
# (the block's own columns, outcome first): a list over classes of n x L
# matrices (L = 1 for a continuous outcome, the categories otherwise).
.cm_outcome_means <- function(m, X) {
  K <- m$n_components
  Z <- if (ncol(X) > 1L) complete_covariates(X[, -1, drop = FALSE])
       else matrix(0, nrow(X), 0L)
  n <- nrow(X)
  if (inherits(m, "distal_continuous_pooled")) {
    th  <- as.vector(m$parameters$beta_pooled)
    mod <- m$moderated
    pooled <- setdiff(seq_len(ncol(Z)), mod)
    return(lapply(seq_len(K), function(k) {
      mu <- rep(th[k], n)
      if (length(pooled)) mu <- mu + drop(Z[, pooled, drop = FALSE] %*%
                                            th[K + seq_along(pooled)])
      for (j in seq_along(mod))
        mu <- mu + Z[, mod[j]] * th[K + length(pooled) + (j - 1L) * K + k]
      matrix(mu, n, 1L)
    }))
  }
  if (inherits(m, "distal_regression")) {
    M <- m$max_val
    D <- dim(m$parameters$betas)[3]
    Zi <- cbind(1, Z)
    return(lapply(seq_len(K), function(k) {
      b <- m$parameters$betas[k, , ]
      if (!is.matrix(b)) b <- matrix(b, nrow = M - 1L, ncol = D)
      distal_forward(Zi, b)
    }))
  }
  if (inherits(m, "distal_continuous")) {
    mu <- as.vector(m$parameters$means)
    return(lapply(seq_len(K), function(k) matrix(mu[k], n, 1L)))
  }
  NULL
}

.cm_effects_table <- function(fit, exposure, values, level, scale, covariates_at) {
  sm <- fit$sm
  nested <- inherits(sm, "nested")
  cols <- if (nested) .cm_block_cols(sm)
  Ycn  <- colnames(fit$Y)
  jp <- if (nested) which(vapply(sm$models, inherits, logical(1), "covariate"))
  if (!nested || length(jp) != 1L || !(exposure %in% Ycn[cols[[jp]]]))
    stop(sprintf(paste0("`%s` is not a predictor of class membership in this fit, so ",
                        "the classes cannot carry its effect. Fit add_outcome(..., ",
                        "predictors = %s, covariates = %s)."), exposure, exposure,
                 exposure), call. = FALSE)
  jo <- setdiff(seq_along(sm$models), jp)
  means0 <- lapply(jo, function(j) .cm_outcome_means(sm$models[[j]],
                                                     fit$Y[1L, cols[[j]], drop = FALSE]))
  if (!length(jo) || any(vapply(means0, is.null, logical(1))))
    stop("`exposure` covers continuous and categorical distal outcomes only.",
         call. = FALSE)
  V <- sm$parameters$vcov_joint
  if (is.null(V))
    stop("This fit kept no joint covariance, so the effects have no standard errors.",
         call. = FALSE)

  # The step-3 sample, its covariates completed as the fit completed them.
  Yc <- complete_structural_covariates(sm, fit$Y)
  keep <- fit$struct_keep %||% rep(TRUE, nrow(Yc))
  w <- (fit$sample_weights %||% rep(1, nrow(Yc))) * keep
  ex <- which(Ycn == exposure)
  xs <- Yc[w > 0, ex[1L]]
  if (is.null(values)) {
    u <- sort(unique(xs[!is.na(xs)]))
    values <- if (length(u) == 2L) u else
      c(stats::weighted.mean(xs, w[w > 0]),
        stats::weighted.mean(xs, w[w > 0]) + stats::sd(xs))
  }
  if (!is.numeric(values) || length(values) != 2L || anyNA(values))
    stop("`values` must be two numbers: the exposure's reference and target values.",
         call. = FALSE)
  if (covariates_at == "means") {
    R <- matrix(colSums(Yc[w > 0, , drop = FALSE] * w[w > 0]) / sum(w), 1L)
    colnames(R) <- Ycn; wr <- 1
  } else {
    R <- Yc[w > 0, , drop = FALSE]; wr <- w[w > 0] / sum(w)
  }
  at <- function(v) { Rv <- R; Rv[, ex] <- v; Rv }
  Rx <- list(at(values[1L]), at(values[2L]))

  # Outcome rows of the table: a continuous outcome once; a binary one its
  # second category; a categorical one with more categories each category.
  onames <- Ycn[vapply(jo, function(j) cols[[j]][1L], 1L)]
  L  <- vapply(means0, function(mm) ncol(mm[[1L]]), 1L)
  pick <- lapply(L, function(l) if (l == 1L) 1L else if (l == 2L) 2L else seq_len(l))
  labs <- unlist(lapply(seq_along(jo), function(i)
    if (L[i] == 1L) onames[i] else sprintf("%s = %d", onames[i], pick[[i]])))
  is_cat <- unlist(lapply(seq_along(jo), function(i) rep(L[i] > 1L, length(pick[[i]]))))

  blocks <- c(jp, jo)
  idx <- lapply(blocks, function(j)
    grep(paste0("^", names(sm$models)[j], "\\["), rownames(V)))
  th  <- unlist(lapply(blocks, function(j) .nested_block_pack(sm$models[[j]])))
  lens <- lengths(idx)
  Vb  <- V[unlist(idx), unlist(idx), drop = FALSE]
  sc  <- ifelse(is_cat, scale, "difference")
  eff <- function(t) {
    ends <- cumsum(lens); starts <- ends - lens + 1L
    mods <- lapply(seq_along(blocks), function(i)
      .nested_block_unpack(sm$models[[blocks[i]]], t[starts[i]:ends[i]]))
    pk <- lapply(Rx, function(Rv)
      exp(log_likelihood(mods[[1L]], Rv[, cols[[jp]], drop = FALSE])))  # rows x K
    out <- numeric(0); ii <- 0L
    for (i in seq_along(jo)) {
      Ey <- lapply(Rx, function(Rv) .cm_outcome_means(mods[[i + 1L]],
                                                      Rv[, cols[[jo[i]]], drop = FALSE]))
      for (cc in pick[[i]]) {
        ii <- ii + 1L
        Q <- function(a, b) sum(wr * Reduce(`+`, lapply(seq_along(Ey[[a]]), function(k)
          pk[[b]][, k] * Ey[[a]][[k]][, cc])))
        q11 <- Q(2, 2); q00 <- Q(1, 1); q10 <- Q(2, 1); q01 <- Q(1, 2)
        num <- c(q11, q10, q11, q11, q01)
        den <- c(q00, q00, q10, q01, q00)
        out <- c(out, switch(sc[ii], difference = num - den, ratio = num / den,
                             odds_ratio = (num / (1 - num)) / (den / (1 - den))))
      }
    }
    out
  }
  est <- eff(th)
  h   <- 1e-6 * pmax(1, abs(th))
  J   <- vapply(seq_along(th), function(i) {
    e <- replace(numeric(length(th)), i, h[i])
    (eff(th + e) - eff(th - e)) / (2 * h[i])
  }, numeric(length(est)))
  J   <- matrix(J, length(est))
  se  <- sqrt(pmax(diag(J %*% Vb %*% t(J)), 0))
  zc  <- stats::qnorm(1 - (1 - level) / 2)
  is_ratio <- rep(sc != "difference", each = 5L)
  zs  <- ifelse(is_ratio, log(est) / (se / est), est / se)
  fmt <- function(v) format(signif(v, 4))
  res <- data.frame(
    outcome    = rep(labs, each = 5L),
    comparison = sprintf("%s %s vs %s", exposure, fmt(values[2L]), fmt(values[1L])),
    effect     = rep(c("TE", "PNDE", "TNIE", "TNDE", "PNIE"), length(labs)),
    estimate   = est, se = se, z = zs, p = 2 * stats::pnorm(-abs(zs)),
    lower      = ifelse(is_ratio, exp(log(est) - zc * se / est), est - zc * se),
    upper      = ifelse(is_ratio, exp(log(est) + zc * se / est), est + zc * se),
    stringsAsFactors = FALSE)
  attr(res, "level") <- level
  attr(res, "exposure") <- exposure
  attr(res, "values") <- values
  attr(res, "mediator") <- "class membership"
  attr(res, "scale") <- stats::setNames(sc, labs)
  attr(res, "covariates_at") <- covariates_at
  attr(res, "binary") <- c(mediator = FALSE, stats::setNames(is_cat, labs))
  class(res) <- c("mediation_effects", "data.frame")
  res
}
