# ==============================================================================
# Residual associations in fit_joint_classes() (0.8-A37)
# ==============================================================================
#
# Two latent class variables X (the `x` items) and Y (the `y` items) are a
# latent transition model over two occasions (R/joint_classes.R), and a link
# between items is fitted by the transition model's residual-association
# route (R/lta_associations.R): every one of the K x K cells (x, y) is a path,
# each linked set one table given the cell, and the likelihood the exact sum
# over the cells. The items sit in the stacked layout (each occasion carries
# every item, the other variable's missing), so an `x` item is one column at
# occasion 1 and a `y` item one column at occasion 2, and any pair of items,
# within one variable or across the two, is a pair of columns.
#
# Two forms of link:
#   "a with b"  symmetric: one loglinear table, log P(a, b | x, y) =
#               tau_a[x](a) + tau_b[y](b) + g a b - log Z(x, y)
#               (Hagenaars 1988's direct effect with no direction);
#   "a -> b"    directed: P(a | x) P(b | a, y), b's logit taking a as a
#               predictor, so a's distribution given x does not depend on y.
# Within one variable the two forms are the same model (a's marginal given
# the class is free either way), so a direction is taken only across.

# The pairs on the stacked wide columns: an `x` item i is column i, a `y`
# item j (item Ja + j of the J) is column J + Ja + j.
.joint_ca_pairs <- function(spec, xn, yn) {
  items <- c(xn, yn); Ja <- length(xn); J <- length(items)
  bad <- function(what)
    stop(sprintf(paste0(
      "`residual_associations` names %s. Give pairs of item names: ",
      "c(\"%s\", \"%s\") or \"%s with %s\" (symmetric), \"%s -> %s\" ",
      "(%s given %s), or a list of these."), what, xn[1L], yn[1L], xn[1L],
      yn[1L], xn[1L], yn[1L], yn[1L], xn[1L]), call. = FALSE)
  if (is.character(spec) && length(spec) == 2L &&
      !any(grepl("->|<-|\\swith\\s", spec)))
    spec <- list(spec)
  if (is.character(spec)) spec <- as.list(spec)
  if (!is.list(spec) || !length(spec)) bad("nothing usable")
  a <- b <- integer(0); dir <- logical(0); disp <- character(0)
  for (s in spec) {
    s <- trimws(as.character(s)); directed <- FALSE
    if (length(s) == 1L) {
      if (grepl("->", s, fixed = TRUE)) {
        s <- trimws(strsplit(s, "->", fixed = TRUE)[[1L]]); directed <- TRUE
      } else if (grepl("<-", s, fixed = TRUE)) {
        s <- rev(trimws(strsplit(s, "<-", fixed = TRUE)[[1L]])); directed <- TRUE
      } else s <- trimws(strsplit(s, "\\s+with\\s+", perl = TRUE)[[1L]])
    }
    if (length(s) != 2L) bad(paste(sQuote(s, FALSE), collapse = ", "))
    ij <- match(s, items)
    if (anyNA(ij)) bad(paste(sQuote(s[is.na(ij)], FALSE), collapse = " and "))
    if (ij[1L] == ij[2L]) bad(sprintf("%s with itself", sQuote(s[1L], FALSE)))
    if (directed && (ij[1L] <= Ja) == (ij[2L] <= Ja))
      stop(sprintf(paste0(
        "\"%s -> %s\" links two items of the same latent variable, where a ",
        "direction makes no difference to the model; give it as \"%s with ",
        "%s\"."), s[1L], s[2L], s[1L], s[2L]), call. = FALSE)
    col <- ifelse(ij <= Ja, ij, J + ij)
    a <- c(a, col[1L]); b <- c(b, col[2L]); dir <- c(dir, directed)
    disp <- c(disp, sprintf("%s %s %s", s[1L], if (directed) "->" else "with",
                            s[2L]))
  }
  key <- paste(pmin(a, b), pmax(a, b))
  if (anyDuplicated(key))
    stop("`residual_associations` names the same pair twice.", call. = FALSE)
  # A directed link's table is the pair alone: its items join no other link.
  for (r in which(dir)) {
    others <- c(a[-r], b[-r])
    if (any(c(a[r], b[r]) %in% others))
      stop(sprintf(paste0(
        "%s: an item in a directed link cannot be in another link yet. ",
        "Make the links symmetric (\"with\") or drop one."), disp[r]),
        call. = FALSE)
  }
  structure(data.frame(a = a, b = b, label = sprintf("r%d", seq_along(a)),
                       display = disp, dir = dir, stringsAsFactors = FALSE),
            class = c("lta_ca_pairs", "data.frame"))
}

# The fit: fit_lta() on the stacked layout with the pairs handed over, then
# read as two latent variables.
.joint_ca_fit <- function(A, S, K, meas, spec, smoothing, bayes_constants,
                          n_init, random_state, n_cores, standard_errors,
                          dots) {
  xn <- colnames(A) %||% sprintf("ca_item%d", seq_len(ncol(A)))
  yn <- colnames(S) %||% sprintf("cs_item%d", seq_len(ncol(S)))
  if (anyDuplicated(c(xn, yn)))
    stop("`residual_associations` names items, so the items of `x_items` ",
         "and `y_items` need names unique across the two.", call. = FALSE)
  pairs <- .joint_ca_pairs(spec, xn, yn)
  na <- function(M) matrix(NA_real_, nrow(M), ncol(M))
  X <- cbind(A, na(S), na(A), S)
  colnames(X) <- NULL
  fit <- do.call(fit_lta, c(list(
    X, n_statuses = K, times = 2, measurement = meas,
    measurement_invariance = "full", item_names = c(xn, yn),
    residual_associations = pairs, smoothing = smoothing,
    bayes_constants = bayes_constants, n_init = n_init,
    random_state = random_state, n_cores = n_cores,
    standard_errors = standard_errors), dots))
  .joint_assoc_object(fit, K, xn, yn, A, S)
}

.joint_assoc_object <- function(fit, K, xn, yn, A, S) {
  J  <- length(xn) + length(yn)
  lx <- paste0("X#", seq_len(K)); ly <- paste0("Y#", seq_len(K))
  P  <- fit$initial * fit$transitions[[1L]]
  dimnames(P) <- list(lx, ly)
  relabel <- function(tabs, lab) lapply(tabs, function(m) {
    rownames(m) <- lab
    m
  })
  fit$joint <- P
  fit$conditional <- P / rowSums(P)
  fit$n_x <- fit$n_y <- K
  fit$item_names_x <- xn; fit$item_names_y <- yn
  fit$item_probs <- list(x = relabel(fit$item_probs[[1L]][xn], lx),
                         y = relabel(fit$item_probs[[2L]][yn], ly))
  fit$posterior <- list(x = `colnames<-`(fit$posterior[[1L]], lx),
                        y = `colnames<-`(fit$posterior[[2L]], ly))
  fit$data <- cbind(A, S)
  # The stacked layout's blank half is not missing data.
  fit$missing_data$n_incomplete <- sum(!stats::complete.cases(fit$data))
  fit$col_levels <- fit$col_levels[seq_len(J)]
  fit$associations$first_link <- NULL
  fit$associations$n_links <- NULL
  class(fit) <- c("joint_assoc", class(fit))
  fit
}

#' @rdname lta_assoc-methods
#' @export
print.joint_assoc <- function(x, digits = 3, ...) {
  m <- x$metrics
  cat("\n=========================================================\n")
  cat("  TWO LATENT CLASS VARIABLES WITH RESIDUAL ASSOCIATIONS\n")
  cat("=========================================================\n")
  cat(sprintf("Classes            : %d (x) and %d (y)\n", x$n_x, x$n_y))
  cat(sprintf("Items              : %d (x) and %d (y), %s\n",
              length(x$item_names_x), length(x$item_names_y), x$measurement))
  cat(sprintf("Observations       : %s", format(m$n)))
  if (x$missing_data$n_incomplete > 0)
    cat(sprintf(" (%s with missing items, carried by FIML)",
                format(x$missing_data$n_incomplete)))
  cat("\n")
  cat(sprintf("Converged          : %s\n", x$converged))
  cat("---------------------------------------------------------\n")
  cat(sprintf("  Log-likelihood : %.4f\n", m$ll))
  cat(sprintf("  Parameters     : %d\n", m$n_params))
  cat(sprintf("  AIC / BIC      : %.2f / %.2f\n", m$aic, m$bic))
  cat(sprintf("  Best LL found  : %d of %d finished starts\n",
              m$n_replicated, m$n_finished))
  cat("---------------------------------------------------------\n")
  cat("Joint class probabilities P(x, y):\n")
  print(round(x$joint, 4))
  .lta_ca_print_assoc(x$associations, digits,
                      "same in every pair of classes")
  cat("=========================================================\n")
  cat("Type summary(model) for P(y | x) and the item probabilities.\n")
  invisible(x)
}

#' @rdname lta_assoc-methods
#' @export
summary.joint_assoc <- function(object, digits = 3, ...) {
  print(object, digits = digits)
  cat("\nP(y | x) (rows: x classes):\n")
  print(round(object$conditional, digits))
  for (v in c("x", "y")) {
    cat(sprintf("\nItem response probabilities given the %s class", v),
        "(a linked item's averaged over the other variable's classes):\n")
    ip <- object$item_probs[[v]]
    if (object$scale == "binary") {
      tab <- vapply(ip, function(p) p[, 2L], numeric(nrow(ip[[1L]])))
      tab <- matrix(tab, nrow(ip[[1L]]),
                    dimnames = list(rownames(ip[[1L]]), names(ip)))
      cat("  P(item = 1):\n")
      print(round(tab, digits))
    } else for (j in names(ip)) {
      cat(sprintf("  %s:\n", j)); print(round(ip[[j]], digits))
    }
  }
  invisible(object)
}
