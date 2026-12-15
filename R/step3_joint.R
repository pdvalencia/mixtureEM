# ==============================================================================
# Standard errors for a joint step-3 model: class predictors and one or more
# distal outcomes held in one nested structural model.
#
# Every block of such a model shares one likelihood -- the class probabilities
# P(k | z) enter every case's contribution alongside each outcome's density --
# so the single-block variance formulas elsewhere do not apply: the covariance
# between a class-regression coefficient and an outcome mean is not zero, and
# dropping it misstates both. The variance here is taken over the whole free
# parameter vector at once, from the step-3 log-likelihood itself,
#
#   l(theta) = sum_i w_i sum_a A1[i, a] log sum_k P(k | z_i) prod_d f_d(y_id | k, z_i) C[k, a],
#
# with the classification-error matrix C and the assigned-class variable A1
# held fixed at their step-1 values (Vermunt, 2010; Bakk, Oberski & Vermunt,
# 2014). The Hessian and the per-case scores are taken by central differences;
# the parameter vector is short (tens of entries) and each evaluation is one
# pass over an n x K matrix, so this is cheap, and a closed form for every
# pairing of blocks would be a great deal of code to keep in step.
#
# Under the BCH correction there is no C matrix: A1 holds the BCH weights d_ik
# and the objective is the weighted log-likelihood
#
#   l(theta) = sum_i w_i sum_k d_ik log [P(k | z_i) prod_d f_d(y_id | k, z_i)],
#
# which is a sum of separate terms and so is maximised by the M-step alone. Its
# variance is always the sandwich with the scores summed per case: the weights
# are not frequencies (many are negative), so the inverse Hessian credits each
# case with a full observation in every class it touches, and the K records of
# one case share its outcome and covariates, so the case is the independent unit.
# Step 1 reaches this objective through the weights alone, so its uncertainty
# is carried by the same first-order term as under ML, with the weights rebuilt
# from the perturbed posteriors in place of the classification table. A lone
# BCH block (a distal outcome without predictors, or class predictors alone) is
# the one-block case of the same objective and takes the same variance.
# ==============================================================================

# Which blocks of a nested structural model this file can pack. A block of any
# other kind has a per-class parameter layout with no cross-class covariance
# slot for the result to be written back to.
.nested_packable <- function(m) {
  inherits(m, c("covariate", "distal_continuous", "distal_continuous_pooled",
                "distal_pooled", "distal_regression", "mediation_path"))
}

# The anchor row of a covariate block's coefficient matrix: the one held at
# zero. A fresh fit puts it last; a re-sorted one may have moved it, so it is
# found rather than assumed.
.covariate_anchor <- function(beta) {
  zero <- which(rowSums(abs(beta)) == 0)
  if (length(zero)) zero[length(zero)] else nrow(beta)
}

# A binomial (target vs the rest) class regression packs only its free
# coefficients (.covariate_layout(), R/covariate.R), centred on its reference
# class: `keep` indexes them in the class-major K*D vector. NULL for a block
# without a target, which packs every non-anchor row as before.
.nested_cov_target <- function(m) {
  if (!inherits(m, "covariate") || is.null(m$target)) return(NULL)
  B   <- m$parameters$beta
  lay <- .covariate_layout(m, nrow(B), ncol(B))
  if (is.null(lay$target)) NULL else lay
}

# The free parameters of one block, as a list of (name, value) pieces in a fixed
# order, and the inverse. Variances are packed on their natural scale, which is
# the scale their standard errors are reported on.
.nested_block_pack <- function(m) {
  p <- m$parameters
  if (!is.null(lay <- .nested_cov_target(m)))
    return(as.vector(t(sweep(p$beta, 2, p$beta[lay$ref, ], "-")))[lay$keep])
  if (inherits(m, "covariate")) {
    free <- setdiff(seq_len(nrow(p$beta)), .covariate_anchor(p$beta))
    return(as.vector(t(p$beta[free, , drop = FALSE])))
  }
  if (inherits(m, "mediation_path")) return(.mp_pack(m))
  if (inherits(m, "distal_continuous_pooled")) {
    v <- if (identical(m$variances, "class_specific")) as.vector(p$covariances)
         else p$covariances[1L, 1L]
    return(c(as.vector(p$beta_pooled), v))
  }
  if (inherits(m, "distal_continuous")) {
    v <- if (identical(m$variances, "equal")) p$covariances[1L, 1L]
         else as.vector(p$covariances)
    return(c(as.vector(p$means), v))
  }
  # distal_regression (class-specific slopes): class by class, and within a
  # class category by category, each category's intercept then its slopes --
  # .distal_reader_order(), the layout its per-class `hessians` are read in.
  if (inherits(m, "distal_regression"))
    return(as.vector(p$betas)[.distal_reader_order(m)])
  # distal_pooled and distal_categorical: row-major, the order the Hessian and
  # .outcome_contrast_parts() index it in.
  as.vector(t(p$beta_pooled))
}

# What each element of .nested_block_pack()'s vector is, in its order, for
# the wall and flat-logit rules of .reported_vcov() (R/gmm_se.R): a
# categorical outcome's class intercepts are logits, as .qn_pack_sm() marks
# them; everything else is a free coefficient or a variance.
.nested_block_kind <- function(m) {
  p <- m$parameters
  n <- length(.nested_block_pack(m))
  if (inherits(m, "distal_regression") && length(p$betas))
    return(ifelse(as.vector(slice.index(p$betas, 3L) == 1L)[.distal_reader_order(m)],
                  "logit", "free"))
  if (inherits(m, "distal_pooled") && !inherits(m, "distal_continuous_pooled") &&
      length(p$beta_pooled))
    return(ifelse(as.vector(t(col(p$beta_pooled) <= m$n_components)),
                  "logit", "free"))
  rep("free", n)
}

# The Hessian of a categorical outcome's Dirichlet prior (.qn_sm_prior(),
# R/distal_cat_prior.R), with or without covariates, over the block's packed
# coefficients: .nested_block_pack() stores them in .distal_reader_order(),
# so the as.vector() Hessian is permuted to it. `Y` the block's columns
# (outcome, then its covariates), `w` the case weights. Zero without the
# prior.
.nested_cat_prior_hessian <- function(m, Y, w = NULL) {
  n <- length(if (inherits(m, "distal_pooled")) m$parameters$beta_pooled else
    m$parameters$betas)
  s <- .distal_cat_prior_setup(m, Y, w)
  if (is.null(s)) return(matrix(0, n, n))
  o <- .distal_reader_order(m)
  .distal_cat_prior_derivs(m, s)$H[o, o, drop = FALSE]
}

.nested_block_unpack <- function(m, par) {
  if (inherits(m, "mediation_path")) return(.mp_unpack(m, par))
  p <- m$parameters
  if (!is.null(lay <- .nested_cov_target(m))) {
    v <- numeric(length(p$beta)); v[lay$keep] <- par
    p$beta[] <- matrix(v, nrow(p$beta), ncol(p$beta), byrow = TRUE)
  } else if (inherits(m, "covariate")) {
    free <- setdiff(seq_len(nrow(p$beta)), .covariate_anchor(p$beta))
    p$beta[free, ] <- matrix(par, length(free), ncol(p$beta), byrow = TRUE)
  } else if (inherits(m, "distal_continuous_pooled")) {
    L <- length(p$beta_pooled)
    p$beta_pooled[] <- par[seq_len(L)]
    p$covariances[] <- par[-seq_len(L)]
  } else if (inherits(m, "distal_continuous")) {
    K <- length(p$means)
    p$means[]       <- par[seq_len(K)]
    p$covariances[] <- par[-seq_len(K)]
  } else if (inherits(m, "distal_regression")) {
    v <- as.vector(p$betas)
    v[.distal_reader_order(m)] <- par
    p$betas[] <- v
  } else {
    p$beta_pooled[] <- matrix(par, nrow(p$beta_pooled), ncol(p$beta_pooled),
                              byrow = TRUE)
  }
  m$parameters <- p
  m
}

# Per-case step-3 log-likelihood at `par`, the quantity the Hessian and the
# scores are taken of. `lens` splits `par` across the blocks in model order.
.nested_ll_case <- function(sm, Y, A1, Cn, par, lens) {
  ends <- cumsum(lens)
  for (j in seq_along(sm$models))
    sm$models[[j]] <- .nested_block_unpack(
      sm$models[[j]], par[(ends[j] - lens[j] + 1L):ends[j]])
  log_sm <- log_likelihood(if (inherits(sm, "nested")) sm else sm$models[[1L]], Y)
  if (is.null(Cn)) return(rowSums(A1 * log_sm))
  lsh    <- .row_max(log_sm)
  Z      <- .cn_mult(exp(log_sm - lsh), Cn)
  rowSums(A1 * log(pmax(Z, 1e-300))) + lsh
}

# Derivatives of the per-case step-3 log-likelihood at `theta` (packed,
# `lens` long per block), taken through its structure. The blocks add on the
# log scale, L_ik = sum_b l_b(y_i | k; theta_b), and
#
#   ML:  ll_i = sum_a A_ia log sum_k exp(L_ik) C_ka,   BCH: ll_i = sum_k A_ik L_ik.
#
# Each block's l_b is differentiated by central differences in its own
# parameters only, since no other parameter enters it: first derivatives
# g_ik and, for the Hessian, second derivatives within the block, contracted
# at once with the case-class weights they multiply. The mixture over classes
# and the classification table are then exact:
#
#   score_i = sum_a A_ia s_ia,  s_ia = sum_k P_iak g_ik,  P_iak = exp(L_ik) C_ka / Z_ia,
#   H = sum_i w_i sum_a A_ia [sum_k P_iak (h_ik + g_ik g_ik') - s_ia s_ia'],
#
# where under BCH P_iak = 1[k = a] and the outer products cancel. The steps
# `h` are those of a difference over the whole model; the gain is that an
# evaluation costs one block rather than every block and the mixture, so a
# model of p parameters takes O(sum_b p_b^2) block evaluations instead of
# O(p^2) evaluations of the whole model. Returns `score(A, Cv)` (n x p) and
# `hessian(A, Cv, w)` (p x p, the weighted total).
.nested_derivs <- function(sm, Y, theta, lens, h, lone = FALSE) {
  nb     <- length(sm$models)
  ends   <- cumsum(lens)
  starts <- ends - lens + 1L
  cols <- if (lone) list(seq_len(ncol(Y))) else {
    nco  <- vapply(names(sm$models), function(nm)
      as.integer(sm$columns_per_model[[nm]]), 1L)
    last <- cumsum(nco)
    lapply(seq_len(nb), function(j) (last[j] - nco[j] + 1L):last[j])
  }
  Yb <- lapply(cols, function(cc) Y[, cc, drop = FALSE])
  blk_ll <- function(j, par)
    log_likelihood(.nested_block_unpack(sm$models[[j]], par), Yb[[j]])
  th_b <- lapply(seq_len(nb), function(j) theta[starts[j]:ends[j]])

  L <- 0
  for (j in seq_len(nb)) L <- L + blk_ll(j, th_b[[j]])
  n <- nrow(L); K <- ncol(L); p <- length(theta)
  G <- array(0, c(n, K, p))
  # A block with exact first derivatives (the mediation block, .mp_grad())
  # supplies them; the others are differenced.
  exact <- vapply(sm$models, inherits, logical(1), "mediation_path")
  prep  <- lapply(seq_len(nb), function(j)
    if (exact[j]) .mp_prep(sm$models[[j]], Yb[[j]]))
  blk_grad <- function(j, par, W = NULL)
    .mp_grad(.nested_block_unpack(sm$models[[j]], par), Yb[[j]], prep[[j]], W)
  for (j in seq_len(nb)) {
    if (exact[j]) {
      G[, , starts[j]:ends[j]] <- blk_grad(j, th_b[[j]])
      next
    }
    for (q in seq_len(lens[j])) {
      i <- starts[j] + q - 1L
      e <- replace(numeric(lens[j]), q, h[i])
      G[, , i] <- (blk_ll(j, th_b[[j]] + e) - blk_ll(j, th_b[[j]] - e)) / (2 * h[i])
    }
  }
  Gk  <- lapply(seq_len(K), function(k) matrix(G[, k, ], n, p))
  lsh <- .row_max(L)
  E   <- exp(L - lsh)
  # P_a for every column a of the table, n x K each. A table per group
  # (.cn_grouped(), R/step3_variance.R) gives each row its own group's column.
  post <- function(Cv) {
    Z <- pmax(.cn_mult(E, Cv), 1e-300)
    if (.cn_is_grouped(Cv))
      return(lapply(seq_len(ncol(Cv$tabs[[1L]])), function(a) {
        col <- do.call(rbind, lapply(Cv$tabs, function(t) t[, a]))
        E * col[Cv$g, , drop = FALSE] / Z[, a]
      }))
    lapply(seq_len(ncol(Cv)), function(a)
      E * matrix(Cv[, a], n, K, byrow = TRUE) / Z[, a])
  }
  comb <- function(W) {            # sum_k W[, k] * g_ik, n x p
    s <- 0
    for (k in seq_len(K)) s <- s + W[, k] * Gk[[k]]
    s
  }
  score <- function(A, Cv) {
    if (is.null(Cv)) return(comb(A))
    P <- post(Cv)
    s <- 0
    for (a in seq_along(P)) s <- s + A[, a] * comb(P[[a]])
    s
  }
  hessian <- function(A, Cv, w) {
    P <- if (!is.null(Cv)) post(Cv)
    U <- if (is.null(Cv)) A else Reduce(`+`, lapply(seq_along(P), function(a)
      A[, a] * P[[a]]))
    WU <- w * U
    H  <- matrix(0, p, p)
    # Exact first derivatives: the block's rows of the contracted second
    # derivative are differences of them, 2 p_b evaluations in all; the
    # symmetrisation at the end averages the two triangles.
    for (j in which(exact)) {
      idx <- starts[j]:ends[j]
      for (q in seq_len(lens[j])) {
        iq <- starts[j] + q - 1L
        eq <- replace(numeric(lens[j]), q, h[iq])
        H[iq, idx] <- (blk_grad(j, th_b[[j]] + eq, WU) -
                         blk_grad(j, th_b[[j]] - eq, WU)) / (2 * h[iq])
      }
    }
    for (j in which(!exact)) for (q in seq_len(lens[j])) for (r in q:lens[j]) {
      iq <- starts[j] + q - 1L; ir <- starts[j] + r - 1L
      eq <- replace(numeric(lens[j]), q, h[iq])
      er <- replace(numeric(lens[j]), r, h[ir])
      t0 <- th_b[[j]]
      f  <- (blk_ll(j, t0 + eq + er) - blk_ll(j, t0 + eq - er) -
               blk_ll(j, t0 - eq + er) + blk_ll(j, t0 - eq - er)) /
        (4 * h[iq] * h[ir])
      H[iq, ir] <- H[ir, iq] <- sum(WU * f)
    }
    if (!is.null(Cv)) {
      for (k in seq_len(K)) H <- H + crossprod(Gk[[k]], Gk[[k]] * WU[, k])
      for (a in seq_along(P)) {
        s <- comb(P[[a]])
        H <- H - crossprod(s, s * (w * A[, a]))
      }
    }
    (H + t(H)) / 2
  }
  list(score = score, hessian = hessian)
}

# The prior's curvature on a joint model's packed vector (blocks in model
# order, `lens` long each): the latent prior of a class regression block,
# the Dirichlet prior of a categorical outcome without covariates and a
# continuous outcome's variance prior, the priors the blocks' M-steps fit
# with. Zero elsewhere.
.nested_prior_hessian <- function(sm, Y, w, lens, lone = FALSE) {
  n_par <- sum(lens)
  Hp    <- matrix(0, n_par, n_par)
  ends  <- cumsum(lens)
  first <- 1L
  for (j in seq_along(sm$models)) {
    m  <- sm$models[[j]]
    nc <- if (lone) ncol(Y) else sm$columns_per_model[[names(sm$models)[j]]]
    if (inherits(m, "covariate")) {
      B    <- m$parameters$beta
      lay  <- .nested_cov_target(m)
      a    <- if (is.null(lay)) .covariate_anchor(B) else lay$ref
      nonref <- setdiff(seq_len(nrow(B)), a)
      Bord <- sweep(B[c(nonref, a), , drop = FALSE], 2, B[a, ], "-")
      Zm   <- .covariate_design(m, Y[, first:(first + nc - 1L), drop = FALSE])
      idx  <- (ends[j] - lens[j] + 1L):ends[j]
      Hpj  <- .covariate_prior_derivs(Bord, Zm, .bayes_alpha(m, "latent"),
                                      w)$hessian
      # A target model's packed vector is the free subset of Bord's layout.
      if (!is.null(lay)) {
        D   <- ncol(B)
        pos <- match(lay$keep, as.vector(t(outer((nonref - 1L) * D,
                                                 seq_len(D), "+"))))
        Hpj <- Hpj[pos, pos, drop = FALSE]
      }
      Hp[idx, idx] <- Hpj
    } else if (inherits(m, c("distal_pooled", "distal_regression"))) {
      # A categorical outcome is fitted with its Dirichlet prior
      # (m_step.distal_pooled(), m_step.distal_regression()), so its
      # curvature joins the bread too, as for a lone categorical outcome
      # (.step3_cat_prior_hessian(), R/corrections.R).
      idx <- (ends[j] - lens[j] + 1L):ends[j]
      Hp[idx, idx] <- .nested_cat_prior_hessian(
        m, Y[, first:(first + nc - 1L), drop = FALSE], w)
    } else if ((inherits(m, "distal_continuous") && nc == 1L) ||
               inherits(m, "distal_continuous_pooled")) {
      # A continuous outcome's variance prior (m_step.distal_continuous()),
      # -(a / 2K) sum_k (log v_k + s^2 / v_k), on the natural-scale variances
      # .nested_block_pack() carries last (after the means, or after the
      # coefficients with covariates): curvature (a / 2K) (1 / v^2 - 2 s^2 /
      # v^3) each, a for a shared variance. s^2 is the outcome's, column 1.
      a <- .bayes_alpha(m, "variances")
      if (a > 0) {
        K  <- m$n_components
        eq <- if (inherits(m, "distal_continuous_pooled"))
          !identical(m$variances, "class_specific") else
          identical(m$variances, "equal")
        v  <- m$parameters$covariances[, 1L]
        if (eq) v <- v[1L]
        ak <- if (eq) a else a / K
        s2 <- .distal_prior_s2(Y[, first, drop = FALSE], w)
        iv <- ends[j] - length(v) + seq_along(v)
        Hp[cbind(iv, iv)] <- (ak / 2) * (1 / v^2 - 2 * s2 / v^3)
      }
    }
    first <- first + nc
  }
  Hp
}

# Compute the joint covariance and write each block's share back where that
# block's own readers look for it: V_robust on the covariate block (K*D layout,
# zeros on the anchor), cov_theta/ses/var_ses on a pooled continuous outcome,
# Sigma_mu/ses on a plain continuous one, and the Hessian slot on a categorical
# one, which downstream code inverts. The whole matrix is kept on the nested
# model as `vcov_joint`, for contrasts that cross blocks.
#
# se: "hessian" is the inverse observed information of the step-3
# log-likelihood; "robust" is the sandwich around it; "corrected" adds to the
# sandwich the second variance component of Bakk, Oberski & Vermunt (2014, eq.
# 17), J D1 J', the uncertainty carried over from step 1 through the
# classification table (`.nested_step1_term()`). With `Cn = NULL` (BCH) the
# base is the sandwich whatever `se` says, and "corrected" adds the same term
# through the BCH weights; `bch_assign` is then the assigned-class variable
# the weights were built from. `w1` weighs step 1 and the table or BCH weights
# built from it, and is `w` except where cases missing a class predictor are
# listwise deleted, which weigh zero in `w` only.
.attach_nested_step3_vcov <- function(model_state, Y, A1, Cn, w, se,
                                      strata = NULL, cluster = NULL,
                                      X = NULL, assignment = "proportional",
                                      bch_assign = NULL, w1 = w) {
  sm   <- model_state$sm
  lone <- !inherits(sm, "nested")
  if (lone) sm <- list(models = stats::setNames(list(sm), class(sm)[1L]))
  if (!all(vapply(sm$models, .nested_packable, logical(1)))) {
    return(model_state)
  }

  pieces <- lapply(sm$models, .nested_block_pack)
  lens   <- lengths(pieces)
  theta  <- unlist(pieces, use.names = FALSE)
  n_par  <- length(theta)
  h      <- 1e-4 * pmax(1, abs(theta))

  # Scores and Hessian through the blocks (.nested_derivs()): each block's
  # class-specific log-density is differentiated on its own, the mixture over
  # classes and the classification table by the chain rule.
  dv <- .nested_derivs(sm, Y, theta, lens, h, lone)
  score_at <- function(A = A1, Cv = Cn) dv$score(A, Cv)
  S <- score_at()
  H <- dv$hessian(A1, Cn, w)
  # Steps too coarse for a coordinate's own standard error (a slope on a
  # covariate in large units) are resized and everything differenced again
  # (.fd_refine_steps(), R/utils.R).
  h <- .fd_refine_loop(h,
    info = function() pmax(abs(diag(H)), colSums(w * S^2)),
    redo = function(hn, r) {
      dv <<- .nested_derivs(sm, Y, theta, lens, hn, lone)
      S  <<- score_at()
      H  <<- dv$hessian(A1, Cn, w)
    })

  # A covariate block is fitted with the latent prior, so the joint estimate
  # maximises the step-3 log-likelihood plus that prior: its curvature joins the
  # bread and is taken once out of the meat, as for a lone class regression
  # (the note above .step3_scores(), R/step3_variance.R). The block's free rows
  # are packed in their natural order with the anchor dropped
  # (.nested_block_pack()), which is the helper's order once the anchor is
  # moved last.
  Hp <- .nested_prior_hessian(sm, Y, w, lens, lone)
  H <- H + Hp

  # Inverted on a unit diagonal (.pinv_scaled()), so that a covariate's units
  # cannot decide which directions count as singular.
  B_inv <- .pinv_scaled(-H)
  if (identical(se, "hessian") && !is.null(Cn)) {
    V      <- B_inv
    method <- "Inverse observed information of the step-3 log-likelihood (joint model)"
  } else {
    # Frequency weights enter the meat as sqrt(w) (.meat_weights()).
    wtype  <- model_state$weight_type %||% "sampling"
    wm     <- .meat_weights(w, wtype)
    meat   <- (if (is.null(strata)) crossprod(S * wm)
               else .score_meat(S * wm, strata, cluster,
                                isTRUE(model_state$has_survey_design),
                                n = .meat_n(w, wtype))) - Hp
    V      <- B_inv %*% meat %*% B_inv
    method <- if (is.null(Cn))
      paste0("Case-clustered sandwich of the BCH-weighted step-3 ",
             "log-likelihood", if (lone) "" else " (joint model)",
             "; step-1 uncertainty not propagated")
    else paste("Step-3 sandwich of the joint model; step-1 uncertainty",
               "not propagated")
    if (identical(se, "corrected") && !is.null(X) &&
        (!is.null(Cn) || !is.null(bch_assign))) {
      corr <- .nested_step1_term(model_state, X, A1, w1, assignment, B_inv,
                                 function(A, Cv) colSums(w * score_at(A, Cv)),
                                 bch_assign = bch_assign)
      if (is.null(corr)) {
        .warn_step1_unavailable(model_state$mm)
      } else {
        V      <- V + corr$V
        method <- sprintf(paste("Bakk-Oberski-Vermunt corrected (%s%s step 3,",
                                "%s step 1)%s"),
                          if (lone) "" else "joint model; ",
                          if (is.null(Cn)) "BCH case-clustered sandwich"
                          else "robust",
                          corr$method,
                          if (isTRUE(corr$fallback))
                            "; step-1 Hessian was not positive definite" else "")
      }
    }
  }

  .nested_write_vcov(model_state, sm, V, lens, Y, w, method, lone)
}

# Write a joint step 3's covariance `V` (over the blocks' packed vectors in
# model order, `lens` long each) back where each block's readers look for it,
# with `method` its label. `rows` (optional) replaces the class regression's
# design for the effect-size inputs (.nested_effect_size_inputs()).
.nested_write_vcov <- function(model_state, sm, V, lens, Y, w, method,
                               lone = FALSE, rows = NULL) {
  names(lens) <- names(sm$models)
  lab <- unlist(lapply(names(sm$models), function(nm)
    paste0(nm, "[", seq_len(lens[[nm]]), "]")), use.names = FALSE)
  dimnames(V) <- list(lab, lab)
  sm$parameters$vcov_joint <- V
  sm$parameters$V_method   <- method

  ends <- cumsum(lens)
  for (j in seq_along(sm$models)) {
    m   <- sm$models[[j]]
    idx <- (ends[j] - lens[j] + 1L):ends[j]
    Vj  <- V[idx, idx, drop = FALSE]
    dimnames(Vj) <- NULL
    if (inherits(m, "covariate")) {
      beta <- m$parameters$beta
      K <- nrow(beta); D <- ncol(beta)
      lay  <- .nested_cov_target(m)
      free <- setdiff(seq_len(K), .covariate_anchor(beta))
      pos  <- if (!is.null(lay)) lay$keep
              else as.vector(t(outer((free - 1L) * D, seq_len(D), "+")))
      Vf   <- matrix(0, K * D, K * D)
      Vf[pos, pos] <- Vj
      m$parameters$V_robust <- Vf
      m$parameters$V_method <- method
    } else if (inherits(m, "distal_continuous_pooled")) {
      L <- length(m$parameters$beta_pooled)
      m$parameters$cov_theta <- Vj[seq_len(L), seq_len(L), drop = FALSE]
      m$parameters$ses       <- matrix(sqrt(pmax(diag(Vj)[seq_len(L)], 0)),
                                       nrow = 1)
      m$parameters$var_ses   <- sqrt(pmax(diag(Vj)[-seq_len(L)], 0))
    } else if (inherits(m, "distal_continuous")) {
      K <- length(m$parameters$means)
      m$parameters$Sigma_mu <- Vj[seq_len(K), seq_len(K), drop = FALSE]
      m$parameters$ses      <- matrix(sqrt(pmax(diag(Vj)[seq_len(K)], 0)),
                                      ncol = 1)
      # The variances are taken with the signed weights, where the weighted
      # log-likelihood peaks, so their rows of V are their variance too.
      m$parameters$var_ses <- rep_len(sqrt(pmax(diag(Vj)[-seq_len(K)], 0)), K)
    } else if (inherits(m, "mediation_path")) {
      # The block's own share, in .mp_pack()'s order; the effects
      # (mediation_effects()) also read its covariance with the class
      # regression from `vcov_joint`.
      m$parameters$vcov <- Vj
      m$parameters$ses  <- sqrt(pmax(diag(Vj), 0))
    } else if (inherits(m, "distal_regression")) {
      # Each class's block, as a lone outcome stores it, and the whole block
      # with the covariance between classes (`V_outcome`, read by the test that
      # a covariate's slopes are equal across classes).
      m$parameters$V_outcome <- Vj
      b  <- dim(m$parameters$betas)
      nk <- b[2L] * b[3L]
      for (k in seq_len(b[1L])) {
        ik <- (k - 1L) * nk + seq_len(nk)
        m$parameters$hessians[[k]] <- -.pinv_scaled(Vj[ik, ik, drop = FALSE])
      }
    } else {
      m$parameters$hessian <- -.pinv_scaled(Vj)
    }
    sm$models[[j]] <- m
  }
  if (!lone) sm <- .nested_effect_size_inputs(sm, Y, V, lens, w, rows)

  if (lone) {
    sm <- sm$models[[1L]]
    sm$parameters$V_method <- method
  }
  model_state$sm <- sm
  model_state
}

# The step-1 term of the corrected variance for a joint ML step 3,
# J D1 J' with J = (-H3)^{-1} C and C = d(total step-3 score)/d theta1', as in
# `.step3_covariate_vcov()` but over the joint vector. Moving theta1 moves the
# posteriors and with them the classification table; under proportional
# assignment it moves the assignment weights too. Under modal assignment the
# assignments are held where step 2 put them, since a small change to the
# posteriors must not carry a case across a boundary. `total_score(A, Cv)` is
# the summed step-3 score at the step-3 estimates for assignment `A` and table
# `Cv`. Under BCH (`bch_assign` given) the table is replaced by the BCH weights
# rebuilt from the moved posteriors, with `Cv = NULL`; a modal `bch_assign` is
# held fixed for the same reason. Returns NULL when the measurement model has
# no unconstrained packing.
.nested_step1_term <- function(model_state, X, A1, w, assignment, B_inv,
                               total_score, bch_assign = NULL) {
  th1 <- .step1_pack(model_state)
  if (is.null(th1) || !length(th1)) return(NULL)
  p1 <- length(th1)
  h1 <- .step1_fd_step * pmax(1, abs(th1))

  # Step 1's posteriors include its own class regression where it had one (a
  # multiple-group fit's, on the group: .step1_e()), and the table is rebuilt
  # per group where step 3 used one per group.
  g <- model_state$step3_cn_groups
  # A latent transition model moves the posteriors analytically, to first
  # order along each coordinate (.lta_frozen_resp_path(), R/lta_stepwise.R):
  # the score below reads theta1 only through them.
  rpath <- .lta_frozen_resp_path(model_state, X, th1)
  score_of <- function(v) {
    r <- if (is.null(rpath)) exp(.step1_e(.step1_unpack(model_state, v), X)$log_resp)
         else rpath(v - th1)
    score_r(r)
  }
  score_r <- function(r) {
    if (!is.null(bch_assign)) {
      A <- if (identical(assignment, "modal")) bch_assign else r
      return(total_score(.bch_weights(r, A, w, g), NULL))
    }
    A  <- if (identical(assignment, "modal")) A1 else r
    Cv <- if (!is.null(g)) .cn_grouped(r, A, w, g)
          else sweep(t(r * w) %*% A, 1, colSums(r * w), "/")
    total_score(A, Cv)
  }
  Cmat <- vapply(seq_len(p1), function(m) {
    a <- th1; a[m] <- a[m] + h1[m]
    b <- th1; b[m] <- b[m] - h1[m]
    (score_of(a) - score_of(b)) / (2 * h1[m])
  }, numeric(nrow(B_inv)))
  dim(Cmat) <- c(nrow(B_inv), p1)

  d1_method <- if (p1 <= .step1_hessian_max) "hessian" else "outer"
  if (d1_method == "outer")
    message(sprintf(paste("Step-1 variance for the corrected standard errors",
                          "uses the outer-product estimator: the measurement",
                          "model has %d parameters (limit %d for the numerical",
                          "Hessian)."), p1, .step1_hessian_max))
  S1 <- .step1_case_scores(model_state, X, th1, w)
  d1 <- .step1_variance(model_state, X, th1, S1, w, d1_method)
  # Under a design or sampling weights step 1 is measured as step 3 is
  # (.step1_design_vcov(), R/step3_variance.R): the design is the fit's, one
  # entry per row of `X`.
  survey <- isTRUE(model_state$has_survey_design) &&
    length(model_state$strata) == nrow(X) &&
    length(model_state$cluster) == nrow(X)
  D1s <- if (!isTRUE(model_state$has_survey_design) || survey)
    .step1_design_vcov(model_state, X, th1, S1, w, d1$V, model_state$strata,
                       model_state$cluster, survey)
  D1 <- if (is.null(D1s)) d1$V else D1s

  J <- B_inv %*% Cmat
  list(V = J %*% D1 %*% t(J),
       method = if (is.null(D1s)) d1$method
                else if (survey) "survey-linearized" else "robust",
       fallback = d1$fallback)
}

# The effect sizes' inputs for each continuous outcome of a joint step 3 with
# class predictors (outcome_contrasts(effect_size = TRUE)): the class sizes,
# means and variances, and their covariance. With predictors the class size is
# no longer one parameter but each case's own probability P(k | z_i), so the
# size that LTB-omega weighs the classes by is the sample's average of them,
#
#   pi_k = sum_i w_i P(k | z_i) / sum_i w_i,
#
# over the cases step 3 analysed (a case dropped for a missing predictor
# weighs zero). Its covariance comes from the joint one by the delta method,
# d pi_k / d beta_jd = sum_i w_i P_ik (1[k = j] - P_ij) z_id / sum_i w_i over
# the free rows j of the class regression; the means and variances are carried
# as they are. Stored as `pk_step3` and `V_pmv`, the slots a lone outcome's
# step 3 fills. Needs exactly one class regression; an outcome regressed on
# covariates of its own (`distal_continuous_pooled`) has no single class mean
# and gets nothing.
.nested_effect_size_inputs <- function(sm, Y, V, lens, w, rows = NULL) {
  cov_j <- which(vapply(sm$models, inherits, logical(1), "covariate"))
  if (length(cov_j) != 1L) return(sm)
  ends  <- cumsum(lens)
  idx_of <- function(j) (ends[j] - lens[j] + 1L):ends[j]
  cols  <- sm$columns_per_model
  first <- cumsum(c(1L, unlist(cols[names(sm$models)], use.names = FALSE)))
  m  <- sm$models[[cov_j]]
  B  <- m$parameters$beta
  K  <- nrow(B); D <- ncol(B)
  sw <- sum(w)
  # With missing predictors integrated out (.fiml_nested_step3()), P(k | z_i)
  # is averaged over the case's expanded rows (its missing values' nodes and
  # cells), each row weighted by its posterior share of the case: `rows`
  # carries the rows' design, and their weights times the case weight.
  if (is.null(rows)) {
    Z  <- .covariate_design(m, Y[, first[cov_j]:(first[cov_j + 1L] - 1L),
                                 drop = FALSE])
  } else {
    Z <- rows$Dm; w <- rows$w
  }
  eta <- Z %*% t(B)
  P  <- exp(eta - .row_max(eta)); P <- P / rowSums(P)
  pk <- colSums(w * P) / sw
  # Columns in .nested_block_pack()'s order: the class-major K*D vector
  # centred on the anchor, row-major over the free rows -- or, for a target
  # class regression, centred on its reference class and cut to its free
  # coefficients (`keep`, .covariate_layout(), R/covariate.R).
  lay  <- .nested_cov_target(m)
  anc  <- if (!is.null(lay)) lay$ref else .covariate_anchor(B)
  free <- setdiff(seq_len(K), anc)
  Jf <- matrix(0, K, K * D)
  for (jr in free) for (k in seq_len(K)) {
    g <- w * P[, k] * ((k == jr) - P[, jr])
    Jf[k, (jr - 1L) * D + seq_len(D)] <- colSums(g * Z) / sw
  }
  Jb <- Jf[, if (!is.null(lay)) lay$keep
             else as.vector(t(outer((free - 1L) * D, seq_len(D), "+"))),
           drop = FALSE]
  for (j in seq_along(sm$models)) {
    o <- sm$models[[j]]
    if (!inherits(o, "distal_continuous") ||
        inherits(o, "distal_continuous_pooled") || ncol(o$parameters$means) != 1L)
      next
    io <- idx_of(j)
    nv <- length(io) - K
    J  <- matrix(0, 3L * K, ncol(V))
    J[seq_len(K), idx_of(cov_j)] <- Jb
    J[K + seq_len(K), io[seq_len(K)]] <- diag(K)
    J[2L * K + seq_len(K), io[K + seq_len(nv)]] <-
      if (nv == 1L) matrix(1, K, 1L) else diag(K)
    Vp <- J %*% V %*% t(J)
    dimnames(Vp) <- NULL
    o$parameters$pk_step3 <- pk
    o$parameters$V_pmv    <- Vp
    sm$models[[j]] <- o
  }
  sm
}
