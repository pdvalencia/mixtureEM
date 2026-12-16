# The observed information of a latent transition model by Louis's (1982)
# identity, in place of differencing the score 2p times:
#
#   observed information = E[complete-data information | y]
#                          - Var[complete-data score | y],
#
# per case, summed under the case weights. The complete data are the items
# and the status path (x_1, ..., x_T). Both terms need the forward-backward
# posterior once:
#
# * Every block of the complete-data score is linear in the path indicators,
#   so the score a case would have on path a is .lta_score_matrix() with the
#   posterior replaced by that path's indicators (`fb =`), and the variance is
#   the path-posterior-weighted spread of those K^T scores around their mean,
#   which is the case's observed score. A path's posterior is the chain's:
#   P(x_1 | y) times P(x_t, x_t+1 | y) / P(x_t | y) along it.
# * The complete-data log-likelihood splits into the initial-status
#   regression, one transition regression per origin and the items, each a
#   multinomial or binary logit, so its information is block-diagonal and in
#   closed form: sum_i a_i (diag p_i - p_i p_i') (x) z_i z_i' for a logit with
#   probabilities p_i and design row z_i, where a_i is the case weight times
#   the posterior probability that the case is in the block's origin status
#   (1 for the initial status), and sum_i a_i rho (1 - rho) for a binary item.
#
# The covered models: one class, no random intercept, binary items, an
# initial-status and transition model with or without covariates (by origin
# or common, a target model's fixed coefficients dropped), at most 64 paths.
# Everything else keeps the differenced score (.lta_penalised_hessian()).
# The two agree to the differencing error, about 1e-7 relative.

.lta_louis_supported <- function(state) {
  if ((state$n_classes %||% 1L) != 1L || !is.null(state$ri) ||
      isTRUE(state$mm_fixed) || !is.null(state$mm$distal) ||
      !is.null(state$logB_fixed) || !is.null(state$dif))
    return(FALSE)
  if (state$n_statuses^state$n_times > 64) return(FALSE)
  layout <- .lta_par_layout(state)
  kinds <- vapply(layout, `[[`, "", "kind")
  all(kinds %in% c("delta", "delta_beta", "tau", "tau_beta", "rho"))
}

# d/dtheta of the summed score (the log-likelihood's Hessian, `Hd`), or NULL
# where the model is not covered.
.lta_louis_hessian <- function(state, X) {
  if (!.lta_louis_supported(state)) return(NULL)
  K  <- state$n_statuses
  Tn <- state$n_times
  n  <- nrow(X)
  w  <- state$weights_vec
  tables <- list(delta = .lta_log_delta(state, FALSE),
                 tau = .lta_log_tau(state, FALSE))
  logB <- .lta_clamp_last(.lta_emission_loglik(state$mm, X), state)
  fb <- .lta_forward_backward(logB, tables$delta, tables$tau, w,
                              keep_pairwise = TRUE)
  p  <- length(.lta_par_pack(state, .lta_par_layout(state)))

  # The variance of the complete-data score, path by path.
  paths <- as.matrix(expand.grid(rep(list(seq_len(K)), Tn)))
  V <- matrix(0, p, p)
  S <- matrix(0, n, p)
  for (a in seq_len(nrow(paths))) {
    x <- paths[a, ]
    pr <- fb$gamma[[1L]][, x[1L]]
    for (tt in seq_len(Tn - 1L)) {
      g <- fb$gamma[[tt]][, x[tt]]
      pr <- pr * ifelse(g > 0, fb$pairwise[[tt]][[x[tt]]][, x[tt + 1L]] /
                          pmax(g, 1e-300), 0)
    }
    if (!any(pr > 0)) next
    ind <- lapply(seq_len(Tn), function(tt) {
      m <- matrix(0, n, K); m[, x[tt]] <- 1; m
    })
    pw <- lapply(seq_len(Tn - 1L), function(tt) lapply(seq_len(K), function(k) {
      m <- matrix(0, n, K); if (k == x[tt]) m[, x[tt + 1L]] <- 1; m
    }))
    s <- .lta_score_matrix(state, X, tables = tables,
                           fb = list(gamma = ind, pairwise = pw,
                                     ll = rep(0, n)))$S
    V <- V + crossprod(s * sqrt(w * pr))
    S <- S + pr * s
  }
  V <- V - crossprod(S * sqrt(w))

  H <- V - .lta_complete_information(state, X, fb, tables, w)
  H <- (H + t(H)) / 2
  dimnames(H) <- NULL   # as the differenced matrix: unnamed
  H
}

# E[complete-data information | y], block-diagonal in the packing order.
.lta_complete_information <- function(state, X, fb, tables, w) {
  K   <- state$n_statuses
  Tn  <- state$n_times
  J   <- state$n_items
  gam <- fb$gamma
  layout <- .lta_par_layout(state)
  perm_r <- .lta_reg_perm(state)
  # sum_i a_i (diag p_i - p_i p_i')[fr, fr] (x) z_i z_i', categories slow and
  # design columns fast, as by_design() lays out the score.
  mnl <- function(P, Z, a, fr) {
    D <- ncol(Z); m <- length(fr)
    I <- matrix(0, m * D, m * D)
    for (u in seq_len(m)) for (v in u:m) {
      pu <- P[, fr[u]]
      c_uv <- if (u == v) pu * (1 - pu) else -pu * P[, fr[v]]
      blk <- crossprod(Z, (a * c_uv) * Z)
      iu <- (u - 1L) * D + seq_len(D); iv <- (v - 1L) * D + seq_len(D)
      I[iu, iv] <- blk
      if (u != v) I[iv, iu] <- t(blk)
    }
    I
  }
  sub <- function(I, fr) if (is.null(fr)) I else I[fr, fr, drop = FALSE]
  idx_mats <- if (isTRUE(state$tau_homogeneous)) 1L else seq_len(Tn - 1L)
  occ <- function(i_mat) if (isTRUE(state$tau_homogeneous)) seq_len(Tn - 1L) else i_mat
  lt <- .lta_prob(tables$tau)

  out <- lapply(layout, function(b) switch(b$kind,
    delta_beta = {
      fd <- .lta_delta_keep(state); fd <- fd[-length(fd)]
      if (!is.null(perm_r)) fd <- perm_r[-length(perm_r)]
      sub(mnl(.lta_prob(tables$delta), state$Z_delta, w, fd),
          .lta_block_free(state, "delta_beta"))
    },
    delta = {
      fd <- .lta_delta_keep(state); fd <- fd[-length(fd)]
      d <- state$delta[fd]
      sum(w) * (diag(d, length(d)) - tcrossprod(d))
    },
    tau_beta = {
      fr <- .lta_tau_keep(state, b[["i_mat"]])
      if (!is.null(perm_r)) fr <- fr[perm_r]
      fr <- fr[-length(fr)]
      I <- 0
      if (!is.null(b[["k"]])) {
        for (tt in occ(b[["i_mat"]]))
          I <- I + mnl(lt[[tt]][[b[["k"]]]], state$Z_tau, w * gam[[tt]][, b[["k"]]], fr)
      } else {
        for (tt in occ(b[["i_mat"]])) for (k in .lta_tau_origin_keep(state, b[["i_mat"]]))
          I <- I + mnl(lt[[tt]][[k]], .lta_tau_design(state, k, tt),
                       w * gam[[tt]][, k], fr)
      }
      sub(I, .lta_block_free(state, "tau_beta"))
    },
    tau = {
      free <- b[["allowed"]][-length(b[["allowed"]])]
      tr <- state$tau[[b[["i_mat"]]]][b[["k"]], free]
      a <- sum(vapply(occ(b[["i_mat"]]), function(tt) sum(w * gam[[tt]][, b[["k"]]]), 0))
      a * (diag(tr, length(tr)) - tcrossprod(tr))
    },
    rho = {
      jl <- .lta_block_col(b)
      v <- numeric(K)
      for (tt in b[["grp"]]) {
        xj <- X[, .time_block_cols(tt, J)[b[["j"]]]]
        rho <- .lta_block_sub(state, tt, b)$parameters$pis[, jl]
        v <- v + as.vector(crossprod(w * !is.na(xj), gam[[tt]])) * rho * (1 - rho)
      }
      diag(v[b[["ks"]]], length(b[["ks"]]))
    }))
  len <- vapply(out, NCOL, integer(1))
  I <- matrix(0, sum(len), sum(len))
  end <- cumsum(len)
  for (i in seq_along(out)) {
    r <- end[i] - len[i] + seq_len(len[i])
    I[r, r] <- out[[i]]
  }
  I
}
