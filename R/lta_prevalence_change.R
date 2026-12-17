# ==============================================================================
# Did the status shares change between occasions?
# ==============================================================================

#' Test Whether Latent Status Shares Change Between Occasions
#'
#' @description
#' Did the share of the sample in each status change between occasions?
#' After a latent transition model, the share of the sample in each status at
#' each occasion is a smooth function of the initial-status and transition
#' parameters. `prevalence_change()` gives the change in each status's share
#' between two occasions, with a standard error, a confidence interval and a
#' z test, and a Wald test of whether any share changed at all. With
#' `to = "all"` it compares every later occasion with `from` at once: the
#' test of marginal homogeneity at the latent level (Hagenaars, 1986).
#'
#' @details
#' The shares are those [`status_prevalences()`] reports (`type = "model"`):
#' the initial-status distribution carried through the transition matrices,
#' averaged over the cases' covariate values in a model with predictors and
#' over the latent classes in a mixture. Their covariance comes from the
#' fit's own covariance matrix by the delta method, the gradient taken by
#' central differences, so a two-step or three-step fit carries its own
#' step-one correction into the test and a robust or survey covariance its
#' own sandwich. The Wald statistic uses the first `K - 1` changes of each
#' comparison: the shares add to one, so the last change is minus the sum of
#' the others and adds nothing.
#'
#' A change in "status 2's share" means something only if status 2 is the
#' same status at both occasions, so the function needs the item parameters
#' held equal across occasions. It refuses a fit with
#' `measurement_invariance = "none"` and says which items or statuses are
#' free under partial invariance. It also refuses a fit with a different
#' number of statuses at each occasion.
#'
#' @param fit An object returned by [`fit_lta()`] with standard errors.
#' @param from,to Occasions to compare, by number or label. `to` defaults to
#'   the last occasion; `to = "all"` compares every other occasion with
#'   `from`.
#' @param class Optional latent class, for a model fitted with
#'   `n_classes` > 1 or `mover_stayer = TRUE`: that class's chain instead of
#'   the whole sample's.
#' @param level Confidence level of the intervals. Default `0.95`.
#'
#' @return A data frame of class `"prevalence_change"`, one row per status
#'   and later occasion: `occasion`, `status`, `share_from`, `share_to`,
#'   `change`, `se`, `lower`, `upper`, `z`, `p`. The Wald test is the
#'   `"test"` attribute, a list with `statistic`, `df` and `p_value`.
#'
#' @references
#' Hagenaars, J. A. (1986). Symmetry, quasi-symmetry, and marginal
#' homogeneity on the latent level. *Social Science Research*, *15*(1),
#' 1-20. \doi{10.1016/0049-089X(86)90001-6}
#'
#' Collins, L. M., & Lanza, S. T. (2010). *Latent class and latent
#' transition analysis*. Wiley, ch. 5 (measurement invariance across
#' occasions).
#'
#' @seealso [`status_prevalences()`], [`transition_matrix()`],
#'   [`derived_estimates()`].
#'
#' @examples
#' \donttest{
#' set.seed(1)
#' n <- 600
#' s1 <- sample(1:2, n, TRUE, c(0.6, 0.4))
#' s2 <- ifelse(runif(n) < 0.8, s1, 3L - s1)
#' s2[s1 == 1 & runif(n) < 0.15] <- 2L
#' items <- function(s) sapply(1:4, function(j)
#'   rbinom(n, 1, ifelse(s == 1, 0.85, 0.15)))
#' Y <- cbind(items(s1), items(s2))
#' fit <- fit_lta(Y, n_statuses = 2, times = 2, measurement = "binary",
#'                n_init = 5, random_state = 1)
#' prevalence_change(fit)
#' }
#' @export
prevalence_change <- function(fit, from = 1, to = NULL, class = NULL,
                              level = 0.95) {
  if (!inherits(fit, "lta_model"))
    stop("`fit` must be a fitted latent transition model (`fit_lta()`).",
         call. = FALSE)
  P0 <- status_prevalences(fit, type = "model", class = class)
  Tn <- nrow(P0); K <- ncol(P0)
  occ <- rownames(P0) %||% paste0("T", seq_len(Tn))
  if (Tn < 2L)
    stop("There is only one occasion, so there is no change to test.",
         call. = FALSE)
  Ks <- fit$n_statuses_by_occasion
  if (!is.null(Ks) && length(unique(Ks)) > 1L)
    stop("The occasions have different numbers of statuses (",
         .lta_k_words(Ks), "), so a status's share cannot be followed from ",
         "one occasion to another.", call. = FALSE)
  note <- .pc_invariance_note(fit)

  pick <- function(x, what) {
    i <- if (is.character(x)) match(x, occ) else as.integer(x)
    if (length(i) != 1L || is.na(i) || i < 1L || i > Tn)
      stop("`", what, "` must be one occasion: a number from 1 to ", Tn,
           " or one of ", paste(occ, collapse = ", "), ".", call. = FALSE)
    i
  }
  from <- pick(from, "from")
  to <- if (is.null(to)) Tn else if (identical(to, "all")) setdiff(seq_len(Tn), from)
        else pick(to, "to")
  if (any(to == from))
    stop("`from` and `to` are the same occasion.", call. = FALSE)
  if (!is.numeric(level) || length(level) != 1L || level <= 0 || level >= 1)
    stop("`level` must be one number between 0 and 1.", call. = FALSE)

  V <- fit$se$vcov
  if (is.null(V))
    stop("The fit carries no covariance matrix; refit with ",
         "`se = TRUE`.", call. = FALSE)
  layout <- tryCatch(.lta_par_layout(fit), error = function(e) NULL)
  par <- if (!is.null(layout)) .lta_par_pack(fit, layout)
  if (is.null(par) || nrow(V) != length(par))
    stop("The standard errors of this model are not on its parameter ",
         "vector, so the change cannot be tested.", call. = FALSE)

  shares <- function(v) {
    st <- .lta_par_unpack(v, fit, layout)
    P <- .lta_prevalences(st)
    if (!is.null(class)) attr(P, "by_class")[[class]] else
      .lta_bare_prevalences(P)
  }
  # The map must give back the shares the fit reports before its gradient
  # means anything.
  Pf <- shares(par)
  if (max(abs(as.vector(Pf) - as.vector(P0)), na.rm = TRUE) > 1e-6)
    stop("This model's status shares are not a function of its packed ",
         "parameters alone, so the change cannot be tested.", call. = FALSE)

  # Contrasts: (occasion t, status k) change = P[t, k] - P[from, k].
  grid <- expand.grid(k = seq_len(K), t = to)
  cfun <- function(v) {
    P <- shares(v)
    P[cbind(grid$t, grid$k)] - P[from, grid$k]
  }
  est <- cfun(par)
  G <- vapply(seq_along(par), function(i) {
    h <- 1e-5 * max(1, abs(par[i]))
    e <- numeric(length(par)); e[i] <- h
    (cfun(par + e) - cfun(par - e)) / (2 * h)
  }, numeric(length(est)))
  G <- matrix(G, nrow = length(est))
  S <- G %*% V %*% t(G)
  S <- (S + t(S)) / 2
  se <- sqrt(pmax(diag(S), 0))
  zq <- stats::qnorm(1 - (1 - level) / 2)
  z  <- ifelse(se > 0, est / se, NA_real_)

  # Wald: the first K - 1 changes of each comparison.
  use <- grid$k < K
  Su <- S[use, use, drop = FALSE]
  Si <- tryCatch(solve(Su), error = function(e) .pinv_scaled(Su))
  W  <- as.numeric(t(est[use]) %*% Si %*% est[use])
  df <- sum(use)
  test <- list(statistic = W, df = df,
               p_value = stats::pchisq(W, df, lower.tail = FALSE))

  out <- data.frame(occasion = occ[grid$t], status = grid$k,
                    share_from = P0[from, grid$k],
                    share_to = P0[cbind(grid$t, grid$k)],
                    change = est, se = se,
                    lower = est - zq * se, upper = est + zq * se,
                    z = z, p = 2 * stats::pnorm(-abs(z)),
                    stringsAsFactors = FALSE)
  rownames(out) <- NULL
  structure(out, class = c("prevalence_change", "data.frame"),
            test = test, from = occ[from], level = level, note = note,
            method = fit$se$method %||% "Observed information",
            class_label = if (!is.null(class)) paste("Class", class))
}

# Refuse a fit whose statuses mean different things at different occasions;
# name what is free under partial invariance, NULL when everything is held.
.pc_invariance_note <- function(fit) {
  lg <- fit$longitudinal
  mi <- lg$time_invariance %||% "full"
  if (identical(mi, "full")) return(NULL)
  free_items <- setdiff(seq_len(lg$n_items %||% fit$n_items),
                        .lta_invariant_items(fit))
  if (identical(mi, "none") && is.null(lg$constraints) &&
      is.null(lg$invariant_statuses))
    stop("The item parameters are free across occasions ",
         "(`measurement_invariance = \"none\"`), so a status need not be the ",
         "same status at each occasion and the change in its share has no ",
         "clear meaning. Refit with `measurement_invariance = \"full\"` or ",
         "\"partial\".", call. = FALSE)
  nm <- lg$item_names %||% paste0("item ", seq_len(lg$n_items))
  bits <- character(0)
  if (!is.null(lg$invariant_statuses))
    bits <- c(bits, sprintf("only status%s %s held equal across occasions",
                            if (length(lg$invariant_statuses) > 1L) "es" else "",
                            paste(lg$invariant_statuses, collapse = ", ")))
  else if (length(free_items))
    bits <- c(bits, sprintf("%s free across occasions",
                            paste(nm[free_items], collapse = ", ")))
  if (!is.null(lg$constraints))
    bits <- c(bits, "item equalities set by `constraints`")
  if (!length(bits)) return(NULL)
  paste0("Partial invariance: ", paste(bits, collapse = "; "),
         ". The shares compare statuses defined by what is held equal.")
}

#' @export
print.prevalence_change <- function(x, digits = 1, ...) {
  test <- attr(x, "test")
  lev <- round(100 * attr(x, "level"))
  pct <- function(v) formatC(100 * v, format = "f", digits = digits)
  pv  <- function(p) if (is.na(p)) "NA" else if (p < 0.001) "< 0.001" else
    sprintf("= %.3f", p)
  hdr <- sprintf("Change in status shares from %s%s", attr(x, "from"),
                 if (!is.null(attr(x, "class_label")))
                   paste0(", ", attr(x, "class_label")) else "")
  cat(hdr, "\n", sep = "")
  for (i in seq_len(nrow(x))) {
    cat(sprintf("  Status %d: %s%% at %s, %s%% at %s, change %s points (%d%% CI %s to %s), p %s\n",
                x$status[i], pct(x$share_from[i]), attr(x, "from"),
                pct(x$share_to[i]), x$occasion[i], pct(x$change[i]), lev,
                pct(x$lower[i]), pct(x$upper[i]), pv(x$p[i])))
  }
  cat(sprintf("Any change: Wald chi-square %.2f on %d df, p %s\n",
              test$statistic, test$df, pv(test$p_value)))
  cat(sprintf("Standard errors: %s, by the delta method.\n", attr(x, "method")))
  if (!is.null(attr(x, "note"))) cat(attr(x, "note"), "\n", sep = "")
  invisible(x)
}
