# ==============================================================================
# Separation in the class-membership regression
# ==============================================================================
#
# When a covariate value occurs in one class only (complete or quasi-complete
# separation; Albert & Anderson, 1984), the multinomial logit of the classes
# on the covariates has no finite maximum along some combination of its
# coefficients: the fit keeps improving as they run off, the optimiser stops
# wherever it stops, and the covariance there is meaningless. Under BCH the
# case-clustered sandwich collapses to zero along that direction and the
# coefficient prints as highly significant.
#
# The check reads the expected information of the logit at the estimate,
#   I = sum_i w_i (diag(p_i) - p_i p_i') (x) z_i z_i',
# over the non-reference classes, with every covariate scaled to unit spread
# so that its units cannot matter, divided by the total weight. A direction
# whose eigenvalue is below 1e-6 is one the data no longer inform: every case
# it moves has a fitted probability within about e^-14 of 0 or 1. The
# coefficients loading on it (|loading| > 0.1) get NA variances and one
# warning names their covariates. A large coefficient with a finite maximum
# (a logit of -7 that still moves a few hundred cases) carries information
# well above the cut and is left alone; so are fits whose prior holds the
# coefficients finite, as long as the data still inform them.
#
# References
#   Albert, A., & Anderson, J. A. (1984). On the existence of maximum
#     likelihood estimates in logistic regression models. Biometrika, 71(1),
#     1-10.

.separation_tol <- 1e-6

# The class regressions of a structural model with their own columns of Y:
# a lone `covariate` model, or the covariate blocks of a nested one.
.class_reg_parts <- function(sm, Y) {
  if (is.null(sm) || is.null(Y)) return(list())
  if (inherits(sm, "nested")) {
    out <- list(); start <- 1L
    for (nm in names(sm$models)) {
      n <- sm$columns_per_model[[nm]]
      if (inherits(sm$models[[nm]], "covariate"))
        out[[nm]] <- list(sm = sm$models[[nm]],
                          Y = Y[, start:(start + n - 1L), drop = FALSE])
      start <- start + n
    }
    return(out)
  }
  if (inherits(sm, "covariate")) list(sm = list(sm = sm, Y = Y)) else list()
}

# Positions (in the K x D layout of V_robust, (k - 1) * D + j) of the
# coefficients that load on a direction without information; integer(0)
# when there is none or the layout is not the plain multinomial one.
.class_reg_separated <- function(sm, Y, w = NULL, tol = .separation_tol) {
  beta <- sm$parameters[["beta"]]
  if (is.null(beta) || !is.null(sm$target) || !is.null(sm$covariate_target))
    return(integer(0))
  K <- nrow(beta); D <- ncol(beta)
  anchor <- which(apply(beta, 1, function(r) all(r == 0)))
  if (K < 2L || length(anchor) != 1L) return(integer(0))
  Z <- tryCatch(.covariate_design(sm, Y), error = function(e) NULL)
  if (is.null(Z) || ncol(Z) != D) return(integer(0))
  if (is.null(w)) w <- rep(1, nrow(Z))
  ok <- is.finite(w) & w > 0 & apply(Z, 1, function(r) all(is.finite(r)))
  Z <- Z[ok, , drop = FALSE]; w <- w[ok]
  if (!nrow(Z)) return(integer(0))
  sc <- sqrt(colSums(w * sweep(Z, 2, colSums(w * Z) / sum(w))^2) / sum(w))
  sc[!is.finite(sc) | sc < 1e-12] <- 1
  Zs <- sweep(Z, 2, sc, "/")
  eta <- Z %*% t(beta)
  P <- exp(eta - apply(eta, 1, max)); P <- P / rowSums(P)
  free <- setdiff(seq_len(K), anchor); m <- length(free)
  I <- matrix(0, m * D, m * D)
  for (a in seq_len(m)) for (b in a:m) {
    v <- w * P[, free[a]] * ((a == b) - P[, free[b]])
    blk <- crossprod(Zs, Zs * v)
    I[(a - 1L) * D + seq_len(D), (b - 1L) * D + seq_len(D)] <- blk
    I[(b - 1L) * D + seq_len(D), (a - 1L) * D + seq_len(D)] <- t(blk)
  }
  I <- I / sum(w)
  e <- eigen(I, symmetric = TRUE)
  small <- which(e$values < tol)
  if (!length(small)) return(integer(0))
  hit <- which(apply(abs(e$vectors[, small, drop = FALSE]), 1, max) > 0.1)
  a <- (hit - 1L) %/% D + 1L; j <- (hit - 1L) %% D + 1L
  sort((free[a] - 1L) * D + j)
}

# Flag every class regression of a fitted state: NA variances at the
# separated coefficients, their covariates in `parameters$separated`, and one
# warning. Called once the structural model is final (.finalize_model_state()).
.flag_class_reg_separation <- function(model_state, Y) {
  sm <- model_state$sm
  parts <- .class_reg_parts(sm, Y)
  if (!length(parts)) return(model_state)
  w <- model_state$sample_weights %||% rep(1, nrow(Y))
  if (!is.null(model_state$struct_keep)) w <- w * model_state$struct_keep
  named <- character(0)
  for (nm in names(parts)) {
    p <- parts[[nm]]
    idx <- .class_reg_separated(p$sm, p$Y, w)
    if (!length(idx)) next
    D <- ncol(p$sm$parameters$beta)
    cols <- unique((idx - 1L) %% D + 1L)
    terms <- colnames(p$sm$parameters$beta) %||% c("(Intercept)", colnames(p$Y))
    terms <- terms[cols]
    terms <- terms[!terms %in% c("(Intercept)", "Intercept")]
    p$sm$parameters$separated <- terms
    V <- p$sm$parameters[["V_robust"]]
    if (!is.null(V)) {
      V[idx, ] <- NA_real_; V[, idx] <- NA_real_
      p$sm$parameters$V_robust <- V
    }
    if (inherits(sm, "nested")) model_state$sm$models[[nm]] <- p$sm
    else model_state$sm <- p$sm
    named <- c(named, if (length(terms)) terms else "the intercept")
  }
  if (length(named))
    warning(sprintf(paste0(
      "The class regression has no finite estimate along %s: a value of it ",
      "occurs in one class only (separation), so the fit improves without ",
      "limit and those standard errors are NA. Merging sparse categories or ",
      "dropping the covariate usually removes this."),
      paste0("`", unique(named), "`", collapse = ", ")), call. = FALSE)
  model_state
}
