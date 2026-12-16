# Two-level and longitudinal bivariate residuals of a mixture regression on
# long data (bivariate_residuals() on a fit_mixture_regression() fit with an
# `id`). Five statistics per outcome, each a lower-bound estimate of the fit
# improvement per extra parameter if the dependence it targets were modelled:
#
#   Case   people differ beyond their class (the id as a nominal predictor)
#   Pairs  two records of one person are alike beyond their class
#   Time   the occasion (record position) shifts the outcome beyond the model
#   Lag1   records one position apart are alike beyond their class
#   Lag2   records two positions apart are alike beyond their class
#
# Case and Pairs weight each person's classes by the posterior; Time and the
# lags by the prior (the class sizes, or the class regression at the person's
# predictors), since they ask about the outcome's trajectory, which the
# posterior would partly absorb. A categorical outcome uses Pearson tables
# (Nagelkerke, Oberski & Vermunt, 2016, for the two-level pair); an ordinal
# one first smooths each observed table to a one-parameter ordinal association
# per column (or one for a table of the outcome against itself), so the
# statistic counts one extra parameter where a nominal one counts M - 1;
# continuous and
# count outcomes use moments of the residuals. Record position counts every
# fitted row of a person, missing outcome values included.

# The five statistics for every outcome of `object`, a data frame with one row
# per outcome.
.mr_bivariate_residuals <- function(object) {
  r <- object$regression
  if (is.null(r$id)) {
    message("Two-level and longitudinal residuals need repeated rows per ",
            "person: refit with `id = `.")
    return(NULL)
  }
  if (!is.null(object$sample_weights) && any(object$sample_weights != 1)) {
    message("Two-level and longitudinal residuals are not available with ",
            "sampling weights.")
    return(NULL)
  }
  mm <- object$mm
  sp <- mm$spec
  K <- object$n_components
  post <- exp(object$log_resp)
  # The prior class probabilities: the posterior with each person's own
  # likelihood divided out.
  L <- log_likelihood(mm, matrix(as.numeric(seq_len(sp$n_persons)), ncol = 1L))
  lp <- object$log_resp - L
  lp <- lp - apply(lp, 1L, max)
  prior <- exp(lp) / rowSums(exp(lp))
  pid <- sp$pid
  pos <- stats::ave(seq_along(pid), pid, FUN = seq_along)
  # People in the data, including any dropped for having no observed outcome.
  n_people <- sp$n_persons + unname(r$dropped[["persons_no_outcome"]] %||% 0)
  rows <- lapply(stats::setNames(r$outcomes, r$outcomes), function(o) {
    s <- sp$out[[o]]
    mu <- .mr_class_means(s, mm$parameters$out[[o]], K)
    if (s$family %in% c("ordinal", "ordinal_adjacent"))
      return(.mr_long_bvr_cat(match(s$y, s$levels), mu, pid, pos, post, prior,
                              n_people, scores = .mr_ordinal_scores(s$levels)))
    if (s$family == "binomial")
      return(.mr_long_bvr_cat(as.integer(s$y) + 1L,
                              lapply(seq_len(K), function(k) cbind(1 - mu[, k], mu[, k])),
                              pid, pos, post, prior, n_people))
    if (is.list(mu))
      return(.mr_long_bvr_cat(match(s$y, s$levels), mu, pid, pos, post, prior, n_people))
    .mr_long_bvr_num(s, mu, pid, pos, post, prior, n_people)
  })
  out <- as.data.frame(do.call(rbind, rows))
  rownames(out) <- r$outcomes
  attr(out, "families") <- r$families
  attr(out, "n_people") <- n_people
  class(out) <- c("bivariate_residuals_long", "data.frame")
  out
}

#' @export
print.bivariate_residuals_long <- function(x, digits = 4, ...) {
  cat("Two-level and longitudinal residuals (per outcome)\n")
  m <- as.matrix(as.data.frame(unclass(x)))
  rownames(m) <- rownames(x)
  f <- formatC(m, format = "f", digits = digits)
  f[is.na(m)] <- "-"
  print(noquote(f), right = TRUE)
  cat("Case/Pairs: people alike beyond their class. Time: the occasion",
      "shifts the outcome.\nLag1/Lag2: neighbouring records alike.",
      "A common flag: above 3.84.\n")
  invisible(x)
}

# Iterative proportional fitting of E to the row and column totals of n,
# stopped once the row totals hold to 1e-12 after a column scaling.
.mr_ipf <- function(E, n, it = 1000L) {
  rn <- rowSums(n); cn <- colSums(n)
  for (i in seq_len(it)) {
    E <- E * (rn / pmax(rowSums(E), 1e-300))
    E <- E * rep(cn / pmax(colSums(E), 1e-300), each = nrow(E))
    if (max(abs(rowSums(E) - rn)) <= 1e-12 * max(1, sum(rn))) break
  }
  E
}

.mr_x2 <- function(n, E) {
  k <- E > 0
  sum((n[k] - E[k])^2 / E[k])
}

# Within-person pairs of observed rows: all of them (lag = NULL), or those
# `lag` positions apart.
.mr_row_pairs <- function(pid, pos, ob, lag = NULL) {
  if (is.null(lag)) {
    gs <- split(which(ob), pid[ob])
    gs <- gs[lengths(gs) > 1L]
    cms <- lapply(gs, function(g) {
      cm <- utils::combn(length(g), 2L)
      rbind(g[cm[1L, ]], g[cm[2L, ]])
    })
    return(list(a = as.integer(unlist(lapply(cms, function(m) m[1L, ]), use.names = FALSE)),
                b = as.integer(unlist(lapply(cms, function(m) m[2L, ]), use.names = FALSE))))
  }
  n <- length(pid)
  if (n <= lag) return(list(a = integer(0), b = integer(0)))
  a <- seq_len(n - lag); b <- a + lag
  k <- pid[a] == pid[b] & ob[a] & ob[b] & (pos[b] - pos[a] == lag)
  list(a = a[k], b = b[k])
}

# The category scores of an ordinal outcome: its codes when they are numbers,
# else 1..M.
.mr_ordinal_scores <- function(levels) {
  sc <- suppressWarnings(as.numeric(levels))
  if (anyNA(sc)) seq_along(levels) else sc
}

# The observed table `n` (rows the outcome's categories) smoothed to an
# ordinal association that keeps n's margins: with `col_scores` NULL one
# parameter per column (linear-by-nominal), else one for the table
# (linear-by-linear, the outcome against itself). Ten cycles from the
# expected table `E`, each one Newton step per parameter and then a column and
# a row scaling. The fixed number of cycles is part of the definition: on a
# sparse table (a person whose records all sit in one extreme category) the
# association has no finite maximum, and the statistic stays finite only
# because the climb is cut.
.mr_ordinal_smooth <- function(n, E, sc, col_scores = NULL) {
  mu <- E
  rn <- rowSums(n); cn <- colSums(n)
  x <- if (is.null(col_scores)) NULL else outer(sc, col_scores)
  for (i in seq_len(10L)) {
    if (is.null(x)) {
      h <- colSums(sc^2 * mu)
      st <- ifelse(h > 1e-300, colSums(sc * (n - mu)) / pmax(h, 1e-300), 0)
      mu <- mu * exp(outer(sc, st))
    } else {
      h <- sum(x^2 * mu)
      if (h > 1e-300) mu <- mu * exp(x * sum(x * (n - mu)) / h)
    }
    mu <- mu * rep(cn / pmax(colSums(mu), 1e-300), each = nrow(mu))
    mu <- mu * (rn / pmax(rowSums(mu), 1e-300))
  }
  mu
}

# Categorical outcome: Pearson tables. `y` holds category numbers 1..M (NA
# where missing), `P` each class's M probabilities per row. With `scores` the
# outcome is ordinal: each observed table is smoothed first, and every
# statistic counts one association parameter per column of the table (one for
# the outcome against itself).
.mr_long_bvr_cat <- function(y, P, pid, pos, post, prior, n_people,
                             scores = NULL) {
  K <- length(P)
  M <- ncol(P[[1L]])
  ob <- !is.na(y)
  ordinal <- !is.null(scores)
  if (ordinal) {
    sc <- scores - mean(scores[y[ob]])
  }
  Y1 <- function(r) {
    o <- matrix(0, length(r), M)
    o[cbind(seq_along(r), y[r])] <- 1
    o
  }
  Wq <- post[pid, , drop = FALSE]
  Wp <- prior[pid, , drop = FALSE]
  wsum <- function(W, r) Reduce(`+`, lapply(seq_len(K), function(k)
    W[r, k] * P[[k]][r, , drop = FALSE]))
  out <- c(Case = NA_real_, Pairs = NA_real_, Time = NA_real_,
           Lag1 = NA_real_, Lag2 = NA_real_)

  # Case: the person as a nominal predictor, posterior weights.
  r <- which(ob)
  g <- factor(pid[r], levels = unique(pid[r]))
  n <- rowsum(Y1(r), g, reorder = FALSE)
  E <- rowsum(wsum(Wq, r), g, reorder = FALSE)
  out["Case"] <- if (ordinal) {
    n <- t(n); E <- .mr_ipf(t(E), n)
    .mr_x2(.mr_ordinal_smooth(n, E, sc), E) / (n_people - 1)
  } else .mr_x2(n, E) / ((M - 1) * (n_people - 1))

  # Pairs: every within-person pair, symmetric table, posterior weights.
  pr <- .mr_row_pairs(pid, pos, ob)
  if (length(pr$a)) {
    n <- crossprod(Y1(pr$a), Y1(pr$b))
    E <- Reduce(`+`, lapply(seq_len(K), function(k)
      crossprod(Wq[pr$a, k] * P[[k]][pr$a, , drop = FALSE], P[[k]][pr$b, , drop = FALSE])))
    n <- (n + t(n)) / 2; E <- (E + t(E)) / 2
    E <- .mr_ipf(E, n)
    if (ordinal) {
      n <- .mr_ordinal_smooth(n, E, sc, sc)
      n <- (n + t(n)) / 2
    }
    up <- upper.tri(n)
    n[up] <- 2 * n[up]; E[up] <- 2 * E[up]
    keep <- upper.tri(n, diag = TRUE)
    out["Pairs"] <- .mr_x2(n[keep], E[keep]) /
      (if (ordinal) 1 else M * (M - 1) / 2) /
      mean(tabulate(pid[ob])[unique(pid[ob])])
  }

  # Time: record position as a nominal predictor, prior weights.
  T <- max(pos[ob])
  if (T > 1L) {
    n <- E <- matrix(0, M, T)
    for (t in seq_len(T)) {
      r <- which(ob & pos == t)
      if (!length(r)) next
      n[, t] <- colSums(Y1(r))
      E[, t] <- colSums(wsum(Wp, r))
    }
    E <- .mr_ipf(E, n)
    out["Time"] <- if (ordinal)
      .mr_x2(.mr_ordinal_smooth(n, E, sc), E) / (T - 1)
    else .mr_x2(n, E) / ((M - 1) * (T - 1))
  }

  # Lags: records lag positions apart, prior weights.
  for (lag in 1:2) {
    pr <- .mr_row_pairs(pid, pos, ob, lag)
    if (!length(pr$a)) next
    n <- crossprod(Y1(pr$a), Y1(pr$b))
    E <- Reduce(`+`, lapply(seq_len(K), function(k)
      crossprod(Wp[pr$a, k] * P[[k]][pr$a, , drop = FALSE], P[[k]][pr$b, , drop = FALSE])))
    E <- .mr_ipf(E, n)
    out[sprintf("Lag%d", lag)] <- if (ordinal)
      .mr_x2(.mr_ordinal_smooth(n, E, sc, sc), E) / (length(pr$a) / n_people)
    else .mr_x2(n, E) / ((M - 1)^2 * length(pr$a) / n_people)
  }
  out
}

# Continuous or count outcome: moments of the residuals. `mu` holds each
# class's mean on every row.
.mr_long_bvr_num <- function(s, mu, pid, pos, post, prior, n_people) {
  y <- s$y
  ob <- !is.na(y)
  yo <- y[ob]
  vy <- mean((yo - mean(yo))^2)
  Wq <- post[pid, , drop = FALSE]
  Wp <- prior[pid, , drop = FALSE]
  out <- c(Case = NA_real_, Pairs = NA_real_, Time = NA_real_,
           Lag1 = NA_real_, Lag2 = NA_real_)

  # Case: the variance of the people's mean residuals (posterior weights),
  # scaled by the outcome's variance.
  e <- (y - rowSums(Wq * mu))[ob]
  g <- pid[ob]
  out["Case"] <- sum(rowsum(e, g)^2 / rowsum(rep(1, length(e)), g)) /
    vy / (n_people - 1)

  # Time: the variance of the occasions' mean residuals (prior weights, centred
  # on the overall mean residual), scaled by the variance of the outcome over
  # T occasions for each person observed at the first one, an occasion with no
  # value counting as zero. On data where everyone observed at the first
  # occasion has all T, that is the outcome's variance.
  T <- max(pos[ob])
  if (T > 1L) {
    e <- (y - rowSums(Wp * mu))[ob]
    e <- e - mean(e)
    tt <- pos[ob]
    A <- sum(rowsum(e, tt)^2 / as.vector(table(tt))) / (T - 1)
    S <- T * sum(ob & pos == 1L)
    vt <- sum(yo^2) / S - (sum(yo) / S)^2
    out["Time"] <- A / vt
  }

  # The squared difference between the observed and the model-implied
  # covariance of a set of pairs, listed in both orders; returns it with the
  # pairs' own variance.
  dcov <- function(a, b, W) {
    A <- c(a, b); B <- c(b, a)
    ya <- y[A]; yb <- y[B]
    m <- mean(ya)
    vo <- mean((ya - m)^2)
    Wa <- W[A, , drop = FALSE]
    ea <- rowSums(Wa * mu[A, , drop = FALSE])
    eab <- rowSums(Wa * mu[A, , drop = FALSE] * mu[B, , drop = FALSE])
    c(d = mean((ya - m) * (yb - m)) - (mean(eab) - mean(ea)^2), v = vo)
  }

  # Pairs: every within-person pair, posterior weights. A continuous outcome's
  # difference is put on the scale of the outcome's variance; a count's is not.
  pr <- .mr_row_pairs(pid, pos, ob)
  if (length(pr$a)) {
    dv <- dcov(pr$a, pr$b, Wq)
    sc <- if (s$family == "gaussian") vy^2 else 1
    out["Pairs"] <- length(pr$a) * dv[["d"]]^2 * sc / dv[["v"]]^4 /
      (sum(ob) / n_people)
  }

  # Lags: the correlation difference over records lag positions apart, prior
  # weights, times the number of people.
  for (lag in 1:2) {
    pr <- .mr_row_pairs(pid, pos, ob, lag)
    if (!length(pr$a)) next
    dv <- dcov(pr$a, pr$b, Wp)
    out[sprintf("Lag%d", lag)] <- n_people * (dv[["d"]] / dv[["v"]])^2
  }
  out
}
