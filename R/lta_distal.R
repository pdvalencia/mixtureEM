# ==============================================================================
# A distal outcome on the last occasion of the three-step latent transition
# model.
# ==============================================================================
#
# Step 3 of the three-step (R/lta_threestep.R) models the assigned statuses
# W_1..W_T as indicators of the true ones with a known classification error.
# A distal outcome measured after the last occasion adds one factor to that
# occasion's emission,
#
#   P(W_T | S_T) * prod_p f(Y_p | S_T),
#
# where each Y_p is either Gaussian with a status-specific mean and variance or
# binary with a status-specific probability. The factor is estimated jointly
# with the structural model, the ML correction of Vermunt (2010) with the
# outcome as one more term of step 3's likelihood: it moves the posterior of S_T and
# with it the transitions, so fitting the two one after the other would give a
# different answer.
#
# The outcome is carried as extra trailing columns of the data matrix the
# recursion reads, and its parameters on the measurement model as `mm$distal`.
# That puts it everywhere an emission is formed -- the E-step, the case
# log-likelihood behind the Hessian, the posteriors a fit reports -- and keeps
# it row-aligned with the data through every subset the variance code takes,
# without a second argument threaded through each of them. The assigned-status
# emission stays frozen; only the outcome's parameters move in the M-step.
#
# Modal assignment only. Under proportional assignment step 3's rows are
# status combinations with no case of their own, so there is nothing for a
# case's outcome to attach to.
#
# The one-step mixture model (`fit_lta(n_classes > 1, distal_on = "chain")`)
# hangs the same outcome on the latent class above the chain instead -- the
# person's type of change -- or, with `distal_on = "both"`, on the pair
# (class, last status). `mm$distal$on` says which; "last" (or absent) is the
# three-step's S_T. The parameter tables then have one row per class, or one
# per (class c, status k) at row (c - 1) * K + k, and everything below that
# reads a row count reads it off the table. For "chain" the outcome adds
# log f(y | c) to class c's term before the class posterior is formed; for
# "both" it enters class c's own emission at the last occasion, so each
# class's chain sees its own outcome factor there. Being part of a one-step
# likelihood whose items carry the package's priors, the outcome carries the
# matching ones: a variance prior of `bayes_constants$variances` pseudo-cases
# and a probability prior of `bayes_constants$categorical`, each spread over
# the table's rows and centred on the outcome's observed marginal, exactly
# as m_step.gaussian_diag() and m_step.bernoulli() treat an item.

# The user's outcome -> a numeric matrix plus a type per column. A column is
# binary when its observed values are 0/1 (or logical, or a two-level factor,
# coded 1 for the second level); anything else numeric is Gaussian.
.lta_distal_prepare <- function(distal, n) {
  if (is.null(distal)) return(NULL)
  if (is.vector(distal) || is.factor(distal)) distal <- data.frame(distal)
  distal <- as.data.frame(distal)
  if (nrow(distal) != n)
    stop(sprintf(paste0(
      "`distal` has %d rows and the indicators have %d. It must hold one row ",
      "per case, in the same order."), nrow(distal), n), call. = FALSE)
  if (ncol(distal) < 1L)
    stop("`distal` has no columns.", call. = FALSE)
  nm <- names(distal)
  if (is.null(nm) || any(!nzchar(nm))) nm <- paste0("distal", seq_len(ncol(distal)))

  type <- character(ncol(distal))
  Y <- matrix(NA_real_, n, ncol(distal), dimnames = list(NULL, nm))
  for (p in seq_len(ncol(distal))) {
    v <- distal[[p]]
    if (is.factor(v) || is.character(v)) {
      v <- factor(v)
      if (nlevels(v) != 2L)
        stop(sprintf(paste0(
          "Distal outcome `%s` is categorical with %d categories; only ",
          "binary and continuous outcomes are supported."), nm[p], nlevels(v)),
          call. = FALSE)
      Y[, p] <- as.integer(v) - 1L
      type[p] <- "binary"
    } else if (is.logical(v) || is.numeric(v)) {
      v <- as.numeric(v)
      obs <- v[!is.na(v)]
      if (length(obs) < 2L)
        stop(sprintf("Distal outcome `%s` has fewer than two observed values.",
                     nm[p]), call. = FALSE)
      Y[, p] <- v
      type[p] <- if (all(obs %in% c(0, 1))) "binary" else "gaussian"
    } else {
      stop(sprintf("Distal outcome `%s` must be numeric, logical or a factor.",
                   nm[p]), call. = FALSE)
    }
  }
  list(Y = Y, type = type, names = nm)
}

# Starting values: the outcome's moments within each assigned status at the
# last occasion. The classification error is small wherever the three-step is
# worth running, so these sit close to the answer, and EM does the rest.
.lta_distal_init <- function(d, assigned, w, K) {
  P  <- length(d$type)
  mu <- v <- pr <- matrix(NA_real_, K, P, dimnames = list(NULL, d$names))
  for (p in seq_len(P)) {
    y  <- d$Y[, p]
    ok <- !is.na(y)
    tot_m <- stats::weighted.mean(y[ok], w[ok])
    tot_v <- sum(w[ok] * (y[ok] - tot_m)^2) / sum(w[ok])
    for (k in seq_len(K)) {
      i <- ok & assigned == k
      m <- if (any(i)) stats::weighted.mean(y[i], w[i]) else tot_m
      if (d$type[p] == "gaussian") {
        mu[k, p] <- m
        s2 <- if (sum(i) > 1L) sum(w[i] * (y[i] - m)^2) / sum(w[i]) else tot_v
        v[k, p]  <- max(s2, 1e-3 * tot_v)
      } else {
        pr[k, p] <- min(max(m, 0.01), 0.99)
      }
    }
  }
  out <- list(type = d$type, names = d$names, mean = mu, var = v, prob = pr,
              variances = d$variances %||% "free")
  if (.lta_distal_equal(out))
    for (p in which(d$type == "gaussian")) {
      # The pooled within-status variance: the weighted mean of the rows'.
      y <- d$Y[, p]; ok <- !is.na(y) & !is.na(assigned)
      m <- out$mean[assigned[ok], p]
      out$var[, p] <- max(sum(w[ok] * (y[ok] - m)^2) / sum(w[ok]), 1e-8)
    }
  out
}

# One variance shared by every row of a Gaussian outcome's table
# (`fit_lta(distal_variances = "equal")`), or one per row (the default). Under
# "equal" `var[, p]` holds the same value in every row, the M-step pools the
# rows' sums of squares, and the packed vector carries one log standard
# deviation per outcome instead of one per row.
.lta_distal_equal <- function(dist) identical(dist$variances, "equal")

# The user's `distal_variances` as the three-step reads it off its call.
.lta_distal_variances_arg <- function(cl, env) {
  v <- if (is.null(cl$distal_variances)) NULL else eval(cl$distal_variances, env)
  v %||% "free"
}

# Starting values for an outcome on the chain class (`on` "chain" or
# "both", `R` rows). Nothing assigns a case to a class before the first
# E-step, so each restart draws its own means around the outcome's mean
# (half a standard deviation apart on average) and probabilities around its
# rate, with the total variance in every row; restarts then differ in where
# the outcome first pulls the classes, which is what a search needs.
.lta_distal_init_chain <- function(d, w, R, on) {
  P  <- length(d$type)
  mu <- v <- pr <- matrix(NA_real_, R, P, dimnames = list(NULL, d$names))
  for (p in seq_len(P)) {
    y  <- d$Y[, p]
    ok <- !is.na(y)
    m  <- stats::weighted.mean(y[ok], w[ok])
    s2 <- sum(w[ok] * (y[ok] - m)^2) / sum(w[ok])
    if (d$type[p] == "gaussian") {
      mu[, p] <- m
      v[, p]  <- max(s2, 1e-8)
    } else {
      pr[, p] <- min(max(m, 0.01), 0.99)
    }
  }
  list(type = d$type, names = d$names, mean = mu, var = v, prob = pr, on = on)
}

# A restart's draw of the chain outcome's means and probabilities.
.lta_distal_jitter <- function(dist, X, mm) {
  Y <- X[, .lta_distal_cols(mm), drop = FALSE]
  R <- .lta_distal_rows(dist)
  for (p in seq_along(dist$type)) {
    y <- Y[, p]; y <- y[!is.na(y)]
    if (dist$type[p] == "gaussian") {
      dist$mean[, p] <- mean(y) + stats::sd(y) * stats::rnorm(R, 0, 0.5)
      dist$var[, p]  <- max(stats::var(y), 1e-8)
    } else {
      dist$prob[, p] <- pmin(pmax(mean(y) + stats::runif(R, -0.15, 0.15),
                                  0.02), 0.98)
    }
  }
  dist
}

# Where the outcome hangs: "none", "last", "chain" or "both".
.lta_distal_on <- function(state) {
  d <- state$mm$distal
  if (is.null(d)) "none" else d$on %||% "last"
}
.lta_distal_chain <- function(state)
  .lta_distal_on(state) %in% c("chain", "both")

.lta_distal_rows <- function(dist)
  nrow(if (is.null(dist$mean)) dist$prob else dist$mean)

# The outcome's n x R log-density for a chain outcome, read once per E-step;
# NULL for anything else, so the callers below are no-ops on every other fit.
.lta_distal_terms <- function(state, X) {
  if (!.lta_distal_chain(state)) return(NULL)
  list(on = state$mm$distal$on,
       L  = .lta_distal_loglik(state$mm$distal,
                               X[, .lta_distal_cols(state$mm), drop = FALSE]))
}

# Class c's emissions: under "both" the outcome's (c, k) columns join the
# last occasion.
.lta_distal_logB <- function(logB, dt, c, K) {
  if (is.null(dt) || dt$on != "both") return(logB)
  Tn <- length(logB)
  logB[[Tn]] <- logB[[Tn]] + dt$L[, (c - 1L) * K + seq_len(K), drop = FALSE]
  logB
}

# The n x C class terms: under "chain" the outcome's log-density by class.
.lta_distal_lp <- function(lp, dt) {
  if (is.null(dt) || dt$on != "chain") return(lp)
  lp + dt$L
}

# The posterior weights the outcome's M-step reads: the class posterior, or
# the joint (class, last status) posterior.
.lta_distal_weights <- function(state, E) {
  on <- .lta_distal_on(state)
  C  <- state$n_classes
  Tn <- state$n_times
  if (on == "chain") return(E$post)
  if (on == "both")
    return(do.call(cbind, lapply(seq_len(C), function(c)
      E$es[[c]]$gamma[[Tn]] * E$post[, c])))
  .lta_mixed_gamma(E, Tn, C)[[Tn]]
}

# The outcome's prior constants, zero for the three-step's outcome, which
# step 3 fits without one.
.lta_distal_prior <- function(state) {
  if (!.lta_distal_chain(state)) return(c(variances = 0, categorical = 0))
  c(variances   = .bayes_alpha(state, "variances"),
    categorical = .bayes_alpha(state, "categorical"))
}

# The log of that prior at the current outcome parameters, in the same
# kernel form .lta_log_prior() uses for the items (no normalising constant).
.lta_distal_log_prior <- function(state, X) {
  if (!.lta_distal_chain(state)) return(0)
  dist <- state$mm$distal
  a    <- .lta_distal_prior(state)
  R    <- .lta_distal_rows(dist)
  Y    <- X[, .lta_distal_cols(state$mm), drop = FALSE]
  w    <- state$weights_vec
  val  <- 0
  for (p in seq_along(dist$type)) {
    mo <- .lta_distal_marginal(Y[, p], w)
    if (dist$type[p] == "gaussian") {
      if (a[["variances"]] > 0)
        val <- val - (a[["variances"]] / (2 * R)) *
          sum(log(dist$var[, p]) + mo$s2 / dist$var[, p])
    } else if (a[["categorical"]] > 0) {
      pr  <- pmin(pmax(dist$prob[, p], 1e-300), 1 - 1e-300)
      val <- val + (a[["categorical"]] / R) *
        sum(mo$m * log(pr) + (1 - mo$m) * log1p(-pr))
    }
  }
  val
}

# Weighted mean and variance (divisor the weight total) of the observed
# outcome: the prior's centre.
.lta_distal_marginal <- function(y, w) {
  ok <- !is.na(y)
  m  <- sum(w[ok] * y[ok]) / sum(w[ok])
  list(m = m, s2 = sum(w[ok] * (y[ok] - m)^2) / sum(w[ok]))
}

# The outcome's columns in the data matrix: everything after the indicators.
.lta_distal_cols <- function(mm) mm$n_items * mm$n_times + seq_along(mm$distal$type)

# n x K log-density of the outcome given each status. A missing value
# contributes nothing, which is FIML on the outcome.
.lta_distal_loglik <- function(dist, Y) {
  K   <- nrow(if (is.null(dist$mean)) dist$prob else dist$mean)
  out <- matrix(0, nrow(Y), K)
  for (p in seq_along(dist$type)) {
    y  <- Y[, p]
    ok <- !is.na(y)
    for (k in seq_len(K)) {
      out[ok, k] <- out[ok, k] + if (dist$type[p] == "gaussian")
        stats::dnorm(y[ok], dist$mean[k, p], sqrt(dist$var[k, p]), log = TRUE)
      else
        stats::dbinom(y[ok], 1L, dist$prob[k, p], log = TRUE)
    }
  }
  out
}

# Weighted maximum likelihood given the posteriors `g` (n x rows). The
# three-step's outcome has no prior (`prior` zero): a status-specific variance
# can in principle collapse onto one case, so it is floored at a millionth of
# the outcome's total variance, far below anything a real solution reports.
# A chain outcome passes .lta_distal_prior()'s constants, spread over the
# rows and centred on the observed marginal (see the header).
.lta_distal_mstep <- function(dist, Y, g, w,
                              prior = c(variances = 0, categorical = 0)) {
  Rn <- ncol(g)
  for (p in seq_along(dist$type)) {
    y  <- Y[, p]
    ok <- !is.na(y)
    R  <- g[ok, , drop = FALSE] * w[ok]
    nk <- colSums(R)
    mo <- .lta_distal_marginal(y, w)
    if (dist$type[p] == "gaussian") {
      m  <- as.vector(crossprod(R, y[ok])) / pmax(nk, 1e-300)
      a  <- prior[["variances"]] / Rn
      dist$mean[, p] <- m
      ss <- colSums(R * outer(y[ok], m, "-")^2)
      dist$var[, p]  <- if (.lta_distal_equal(dist))
        max((sum(ss) + prior[["variances"]] * mo$s2) /
              max(sum(nk) + prior[["variances"]], 1e-300), 1e-6 * mo$s2)
      else
        pmax((ss + a * mo$s2) / pmax(nk + a, 1e-300), 1e-6 * mo$s2)
    } else {
      a <- prior[["categorical"]] / Rn
      m <- (as.vector(crossprod(R, y[ok])) + a * mo$m) / pmax(nk + a, 1e-300)
      dist$prob[, p] <- pmin(pmax(m, 1e-10), 1 - 1e-10)
    }
  }
  dist
}

.lta_distal_n_params <- function(dist) {
  if (is.null(dist)) return(0L)
  K <- .lta_distal_rows(dist)
  v <- if (.lta_distal_equal(dist)) 1L else K
  as.integer(sum(ifelse(dist$type == "gaussian", K + v, K)))
}

# The outcome's blocks in .lta_par_layout()'s vector: per outcome, the K means
# then the K log standard deviations, or the K logits of P(Y = 1); K is the
# table's row count (statuses, classes, or class x status pairs).
.lta_distal_layout <- function(dist, K = .lta_distal_rows(dist)) {
  K <- .lta_distal_rows(dist)
  out <- list()
  for (p in seq_along(dist$type)) {
    if (dist$type[p] == "gaussian") {
      out[[length(out) + 1L]] <- list(kind = "distal_mu", p = p, len = K)
      out[[length(out) + 1L]] <- list(kind = "distal_log_sd", p = p,
                                      len = if (.lta_distal_equal(dist)) 1L else K)
    } else {
      out[[length(out) + 1L]] <- list(kind = "distal_logit", p = p, len = K)
    }
  }
  out
}

# What each row of the outcome's tables is: a last-occasion status (the
# three-step), a class above the chain, or a (class, last status) pair.
.lta_distal_ids <- function(fit) {
  dist <- fit$mm$distal
  R    <- .lta_distal_rows(dist)
  K    <- fit$n_statuses
  switch(dist$on %||% "last",
         chain = data.frame(class = seq_len(R)),
         both  = data.frame(class  = rep(seq_len(R %/% K), each = K),
                            status = rep(seq_len(K), R %/% K)),
         path  = data.frame(path = dist$labels %||% as.character(seq_len(R))),
         data.frame(status = seq_len(R)))
}

# The per-status (per-class) table a user reads, from the fitted outcome and
# the rows of the covariance its blocks occupy. Standard errors on the
# variance and the probability are carried from the packed scale by the
# delta method.
.lta_distal_table <- function(fit) {
  dist <- fit$mm$distal
  K    <- .lta_distal_rows(dist)
  ids  <- .lta_distal_ids(fit)
  lay  <- .lta_par_layout(fit)
  len  <- vapply(lay, function(b) as.integer(b$len), integer(1))
  beg  <- cumsum(len) - len
  V    <- fit$se$vcov
  se_of <- function(kind, p) {
    i <- which(vapply(lay, function(b)
      identical(b$kind, kind) && identical(b$p, p), logical(1)))
    if (is.null(V) || length(i) != 1L || nrow(V) < beg[i] + len[i])
      return(rep(NA_real_, K))
    # A shared variance's one entry is every row's.
    rep_len(sqrt(pmax(diag(V)[beg[i] + seq_len(len[i])], 0)), K)
  }
  row_of <- function(p, parameter, estimate, se)
    cbind(data.frame(outcome = rep(dist$names[p], K)), ids,
          data.frame(parameter = parameter, estimate = estimate, se = se))
  rows <- list()
  for (p in seq_along(dist$type)) {
    if (dist$type[p] == "gaussian") {
      rows[[length(rows) + 1L]] <- row_of(p, "mean", dist$mean[, p],
                                          se_of("distal_mu", p))
      rows[[length(rows) + 1L]] <- row_of(p, "variance", dist$var[, p],
        2 * dist$var[, p] * se_of("distal_log_sd", p))
    } else {
      pr <- dist$prob[, p]
      rows[[length(rows) + 1L]] <- row_of(p, "P(Y = 1)", pr,
        pr * (1 - pr) * se_of("distal_logit", p))
    }
  }
  out <- do.call(rbind, rows)
  rownames(out) <- NULL
  out
}

# Status-vs-status (class-vs-class, or pair-vs-pair under "both", rows
# numbered (c - 1) * K + k) contrasts on one outcome, for outcome_contrasts(): the
# difference in means for a Gaussian outcome, in log odds of Y = 1 for a
# binary one, with the covariance the fit carries.
.lta_distal_contrast_parts <- function(fit, outcome = NULL) {
  dist <- fit$mm$distal
  if (is.null(dist))
    stop("This latent transition model has no distal outcome. Fit one with ",
         "`fit_lta(..., distal = ...)`.", call. = FALSE)
  p <- if (is.null(outcome)) 1L else if (is.character(outcome))
    match(outcome, dist$names) else as.integer(outcome)
  if (length(p) != 1L || is.na(p) || p < 1L || p > length(dist$type))
    stop("`outcome` must name one of the distal outcomes: ",
         paste(dist$names, collapse = ", "), ".", call. = FALSE)
  if (is.null(fit$se$vcov))
    stop("The fit carries no covariance matrix; refit with ",
         "`se = TRUE`.", call. = FALSE)
  K    <- .lta_distal_rows(dist)
  lay  <- .lta_par_layout(fit)
  len  <- vapply(lay, function(b) as.integer(b$len), integer(1))
  beg  <- cumsum(len) - len
  kind <- if (dist$type[p] == "gaussian") "distal_mu" else "distal_logit"
  i    <- which(vapply(lay, function(b)
    identical(b$kind, kind) && identical(b$p, p), logical(1)))
  cols <- beg[i] + seq_len(K)
  theta <- if (dist$type[p] == "gaussian") dist$mean[, p] else
    stats::qlogis(dist$prob[, p])
  list(type   = if (dist$type[p] == "gaussian") "continuous" else "categorical",
       n      = K,
       method = fit$se$method %||% "observed information",
       label  = dist$names[p],
       parts  = list(list(category = if (dist$type[p] == "gaussian")
                            NA_integer_ else 1L,
                          theta = theta,
                          V = fit$se$vcov[cols, cols, drop = FALSE],
                          index = seq_len(K))))
}

# ------------------------------------------------------------------------------
# The outcome under the BCH step 3
# ------------------------------------------------------------------------------
#
# The BCH step 3 (R/lta_threestep.R) spreads each case over the status paths
# by its path weights b_ig, some negative, and maximises
#
#   sum_i sum_g b_ig [log P(path g | z_i) + log f(y_i | cell(g))],
#
# where cell(g) is the path's last status (`on = "last"`) or the path itself
# (`on = "path"`, one mean per sequence of statuses; Asparouhov & Muthen,
# 2021, sec. 8.3). The two terms share no parameter, so the outcome's part is
# maximised on its own: each cell's weight is the sum of the weights of the
# paths that end in it, and the estimates are that cell's weighted moments --
# mean and variance for a Gaussian outcome, the proportion for a binary one.
# A case missing the outcome drops out of this term only. The weights are not
# changed by the outcome (the classes stay where the measurement model put
# them), which is the point of the method.
#
# `distal` is .lta_distal_prepare()'s list plus `on`; `case_w` the n x K^T
# path weights; `grid` the paths, occasion 1 fastest. Returns the parameter
# table in the form the ML outcome uses, its weighted log-likelihood, and for
# the sandwich the per-case scores and the Hessian on the packed scale of
# .lta_distal_layout(): K means then K log standard deviations, or K logits.
.lta_bch_distal_fit <- function(distal, case_w, grid, Tn) {
  on  <- distal$on %||% "last"
  equal <- .lta_distal_equal(distal)
  G   <- nrow(grid)
  map <- if (on == "path") seq_len(G) else grid[, Tn]
  R   <- max(map)
  M   <- matrix(0, G, R)
  M[cbind(seq_len(G), map)] <- 1
  Wr  <- case_w %*% M
  n   <- nrow(Wr)
  P   <- length(distal$type)
  mu <- v <- pr <- matrix(NA_real_, R, P, dimnames = list(NULL, distal$names))
  S  <- list(); Hb <- list(); nm <- character(0); ll <- 0
  lab <- if (on == "path") apply(grid, 1L, paste, collapse = "-") else
    as.character(seq_len(R))
  bad <- function(what, variance = FALSE)
    stop(sprintf(paste0(
      "The BCH-weighted outcome model has no interior maximum on these data: ",
      "%s. Use %s`correction = \"ML\"`%s."), what,
      if (variance && !equal)
        "`distal_variances = \"equal\"` (one variance for every cell), " else "",
      if (on == "path") ", or `distal_on = \"last\"`" else ""), call. = FALSE)
  for (p in seq_len(P)) {
    y  <- distal$Y[, p]
    ok <- !is.na(y)
    W  <- Wr * ok
    yo <- ifelse(ok, y, 0)
    nk <- colSums(W)
    if (any(nk <= 0))
      bad(sprintf("a %s of `%s` carries no positive total weight",
                  if (on == "path") "status path" else "status", distal$names[p]))
    m <- as.vector(crossprod(W, yo)) / nk
    if (distal$type[p] == "gaussian") {
      r  <- outer(yo, m, "-") * ok
      ss <- colSums(W * r^2)
      # One shared variance: the cells' sums of squares pooled over their
      # total weight, so a cell with a negative sum no longer decides it.
      s2 <- if (equal) rep(sum(ss) / sum(nk), R) else ss / nk
      if (any(s2 <= 0))
        bad(sprintf(if (equal) "the pooled weighted variance of `%s` is not positive"
                    else "the weighted variance of `%s` is not positive in every cell",
                    distal$names[p]), variance = TRUE)
      mu[, p] <- m; v[, p] <- s2
      z  <- sweep(r^2, 2L, s2, "/")
      ll <- ll + sum(W * (-0.5 * log(2 * pi) - 0.5 * log(rep(s2, each = n)) -
                            0.5 * z))
      # d/dmu = (y - mu) / s2; d/dlog sd = (y - mu)^2 / s2 - 1, summed over
      # the cells when the variance is shared.
      S[[length(S) + 1L]] <- W * sweep(r, 2L, s2, "/")
      Sv <- W * (z - 1) * ok
      S[[length(S) + 1L]] <- if (equal) matrix(rowSums(Sv)) else Sv
      Hm <- -nk / s2
      Hs <- -2 * colSums(W * z)
      Hc <- -2 * colSums(W * sweep(r, 2L, s2, "/"))
      Hb[[length(Hb) + 1L]] <- if (equal)
        rbind(cbind(diag(Hm, R), Hc), c(Hc, sum(Hs)))
      else
        rbind(cbind(diag(Hm, R), diag(Hc, R)), cbind(diag(Hc, R), diag(Hs, R)))
      nm <- c(nm, paste0(distal$names[p], " mean [", lab, "]"),
              if (equal) paste0(distal$names[p], " log sd") else
                paste0(distal$names[p], " log sd [", lab, "]"))
    } else {
      if (any(m <= 0 | m >= 1))
        bad(sprintf("the weighted proportion of `%s` is outside (0, 1) in some cell",
                    distal$names[p]))
      pr[, p] <- m
      ll <- ll + sum(W * (outer(yo, log(m)) + outer(1 - yo, log1p(-m))))
      S[[length(S) + 1L]] <- W * outer(yo, m, "-") * ok
      Hb[[length(Hb) + 1L]] <- diag(-nk * m * (1 - m), R)
      nm <- c(nm, paste0(distal$names[p], " logit [", lab, "]"))
    }
  }
  dist <- list(type = distal$type, names = distal$names, mean = mu, var = v,
               prob = pr, on = on, bch = TRUE,
               variances = if (equal) "equal" else "free",
               labels = if (on == "path") lab)
  list(dist = dist, loglik = ll, S = do.call(cbind, S),
       H = Reduce(.block_diag, Hb), names = nm)
}

# Two square matrices on the diagonal of one.
.block_diag <- function(A, B) {
  a <- nrow(A); b <- nrow(B)
  out <- matrix(0, a + b, a + b)
  out[seq_len(a), seq_len(a)] <- A
  out[a + seq_len(b), a + seq_len(b)] <- B
  out
}
