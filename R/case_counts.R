# ==============================================================================
# How many cases each step of a fit used, and why the others were left out
#
# A stepwise fit analyses two samples: step 1 every case with at least one
# observed indicator, the structural step only the cases its own variables
# allow. A reader writing up the analysis needs both numbers and the reason for
# the gap, so the counts are taken once, at fitting time, and every printer
# reads them from the fit (print(), summary(), report_methods()). The meaning
# of each word in the lines ("incomplete", "listwise", "no outcome", "kept")
# is in ?missing_data.
# ==============================================================================

# Step-1 counts. `missing_data` carries them for fits made since 0.8.0; a fit
# saved earlier falls back to its data matrix, which is exact except under
# group-varying blocks, whose padding is not missingness (R/group_blocks.R).
.step1_counts <- function(fit) {
  md <- fit$missing_data
  n  <- if (!is.null(fit$data)) nrow(fit$data) else
    (md$n_input_rows %||% NA_integer_) - (md$n_empty_rows %||% 0L)
  inc <- md$n_incomplete
  if (is.null(inc) && !is.null(fit$data) && is.null(md$group_blocks))
    inc <- sum(!stats::complete.cases(fit$data))
  list(n          = as.integer(n),
       n_empty    = as.integer(md$n_empty_rows %||% 0L),
       n_input    = as.integer(md$n_input_rows %||% n),
       incomplete = as.integer(inc %||% 0L),
       listwise   = as.integer(md$n_listwise %||% 0L),
       mean_fill  = as.integer(md$n_mean_filled %||% 0L))
}

# Rows of the structural data with a missing outcome value (a covariate's
# missing value is not one: .structural_covariate_cols()).
.rows_missing_outcome <- function(engine, Y) {
  Y <- as.matrix(Y)
  if (is.null(engine)) return(rep(FALSE, nrow(Y)))
  out_cols <- setdiff(seq_len(ncol(Y)),
                      .structural_covariate_cols(engine, Y) %||% integer(0))
  if (is.character(engine) && engine %in% c("covariate", "predict_class"))
    out_cols <- integer(0)
  if (!length(out_cols)) return(rep(FALSE, nrow(Y)))
  rowSums(is.na(Y[, out_cols, drop = FALSE])) > 0L
}

# Step-2/3 counts, one row per structural block. `engine` is the structural
# descriptor (a string, or a nested model's block list), `Y` the structural
# data on the step-1 rows, `struct_keep` the listwise mask (NULL keeps all).
#
# A case with no observed outcome has no outcome term, so it drops out of the
# outcome estimates on every route. The ML step 3 keeps it all the same, for
# the class sizes (its classification term; RECORDS "O5"), and the line says
# "kept"; BCH, the uncorrected step 3 and the two-step leave it out.
.step3_counts <- function(engine, Y, struct_keep, n_steps, correction,
                          missing_predictors = "listwise") {
  if (is.null(Y) || is.null(engine) || n_steps == 1L) return(NULL)
  Y    <- as.matrix(Y)
  n    <- nrow(Y)
  keep <- struct_keep %||% rep(TRUE, n)
  covc <- .structural_covariate_cols(engine, Y) %||% integer(0)
  ml   <- n_steps == 3L && identical(correction, "ML")
  blocks <- if (is.list(engine)) engine
            else list(main = list(model = engine, n_columns = ncol(Y)))
  if (is.null(names(blocks))) names(blocks) <- paste0("block", seq_along(blocks))
  class_reg <- c("covariate", "predict_class")
  n_out <- sum(!vapply(blocks, function(b) b$model %in% class_reg, logical(1)))

  start <- 0L; j_out <- 0L
  rows <- lapply(names(blocks), function(nm) {
    b   <- blocks[[nm]]
    idx <- start + seq_len(b$n_columns)
    start <<- start + b$n_columns
    is_class <- b$model %in% class_reg
    my_cov   <- intersect(idx, covc)
    out_cols <- setdiff(idx, covc)
    filled <- if (identical(missing_predictors, "mean") && length(my_cov))
      sum(!stats::complete.cases(Y[, my_cov, drop = FALSE])) else 0L
    fiml <- if (identical(missing_predictors, "fiml") && length(my_cov))
      sum(!stats::complete.cases(Y[, my_cov, drop = FALSE])) else 0L
    # A mediation block keeps a case missing the mediator or an outcome (but
    # not all of them) by full-information ML (R/mediation_path.R).
    if (identical(b$model, "mediation_path")) {
      nobs <- rowSums(!is.na(Y[, out_cols, drop = FALSE]))
      fiml <- fiml + sum(keep & nobs > 0L & nobs < length(out_cols))
    }
    no_out <- if (is_class || !length(out_cols)) 0L else
      sum(keep & rowSums(!is.na(Y[, out_cols, drop = FALSE])) == 0L)
    label <- if (length(blocks) == 1L) "" else if (is_class) "class" else {
      j_out <<- j_out + 1L
      if (n_out == 1L) "outcome" else paste0("outcome", j_out)
    }
    data.frame(block = nm, label = label, n = sum(keep) - if (ml) 0L else no_out,
               of = n, listwise = sum(!keep), mean_fill = filled,
               fiml = fiml, no_outcome = no_out, kept = ml && no_out > 0L,
               stringsAsFactors = FALSE)
  })
  out <- do.call(rbind, rows)
  rownames(out) <- NULL
  attr(out, "step") <- if (n_steps == 2L) 2L else 3L
  out
}

# An LTA's structural step: the status model (initial-status and transition
# covariates) as one block, and the three-step's distal outcome as a second.
# `miss` flags the cases missing a covariate the step reads, `keep` is the
# listwise mask (NULL keeps all), `distal` the outcome on step 1's rows. The
# distal's step 3 keeps an outcome-missing case for the status model unless
# it is the BCH one.
.lta_step_counts <- function(n, miss, keep, missing_predictors, step,
                             distal = NULL, correction = "ML") {
  keep <- keep %||% rep(TRUE, n)
  fill <- if (identical(missing_predictors, "mean") && length(miss))
    sum(miss) else 0L
  rows <- list(data.frame(block = "statuses", label = "", n = sum(keep),
                          of = n, listwise = sum(!keep), mean_fill = fill,
                          no_outcome = 0L, kept = FALSE,
                          stringsAsFactors = FALSE))
  if (!is.null(distal)) {
    d <- as.matrix(as.data.frame(distal))
    if (nrow(d) == n) {
      no_out <- sum(keep & rowSums(!is.na(d)) == 0L)
      kept   <- !identical(correction, "BCH") && no_out > 0L
      rows[[1L]]$label <- "statuses"
      rows[[2L]] <- data.frame(block = "distal", label = "outcome",
                               n = sum(keep) - if (kept) 0L else no_out,
                               of = n, listwise = sum(!keep), mean_fill = 0L,
                               no_outcome = no_out, kept = kept,
                               stringsAsFactors = FALSE)
    }
  }
  out <- do.call(rbind, rows)
  attr(out, "step") <- as.integer(step)
  out
}

# The ML step 3 re-estimates the class sizes (RECORDS "O5"); they are printed
# beside step 1's. Averaged over the cases the structural model used.
.step3_sizes <- function(fit) {
  if (!identical(as.integer(fit$n_steps %||% 1L), 3L) ||
      !identical(fit$correction, "ML") || is.null(fit$log_resp)) return(NULL)
  keep <- fit$struct_keep %||% rep(TRUE, nrow(fit$log_resp))
  w    <- (fit$sample_weights %||% rep(1, length(keep))) * keep
  if (!sum(w)) return(NULL)
  as.numeric(colSums(exp(fit$log_resp) * w) / sum(w))
}

# Store both at the end of a stepwise fit (after any class sorting, so the
# step-3 sizes are in the printed order).
.attach_step3_counts <- function(fit, engine, Y, missing_predictors) {
  fit$step3_counts <- .step3_counts(engine, Y, fit$struct_keep,
                                    as.integer(fit$n_steps %||% 1L),
                                    fit$correction, missing_predictors)
  if (!is.null(fit$step3_counts))
    attr(fit$step3_counts, "sizes") <- .step3_sizes(fit)
  fit
}

# "600 (40 incomplete, FIML)", "540 of 600 (60 listwise)", "600 (complete)".
# "of N" is dropped when the whole line would cross the 57-character rule; N
# is on the Observations line above it.
.count_value <- function(n, of, reasons, label_width = 21L) {
  reasons <- reasons[nzchar(reasons)]
  tail <- if (length(reasons)) paste(reasons, collapse = ", ") else "complete"
  long <- if (n < of) sprintf("%d of %d (%s)", n, of, tail)
          else sprintf("%d (%s)", n, tail)
  if (label_width + nchar(long) > 57L) sprintf("%d (%s)", n, tail) else long
}

.step1_line <- function(c1) {
  reasons <- c(if (c1$listwise > 0L) sprintf("%d listwise", c1$listwise),
               if (c1$mean_fill > 0L) sprintf("%d mean-filled", c1$mean_fill),
               if (c1$incomplete > 0L) sprintf("%d incomplete, FIML", c1$incomplete))
  .count_value(c1$n, c1$n + c1$listwise, reasons)
}

# One "Step 3 n" line per block, as label/value pairs.
.step3_lines <- function(counts) {
  if (is.null(counts) || !nrow(counts)) return(NULL)
  step <- attr(counts, "step") %||% 3L
  lab  <- ifelse(nzchar(counts$label),
                 sprintf("Step %d n, %s", step, counts$label),
                 sprintf("Step %d n", step))
  val <- vapply(seq_len(nrow(counts)), function(i) {
    r <- counts[i, ]
    .count_value(r$n, r$of, c(
      if (r$listwise > 0L) sprintf("%d listwise", r$listwise),
      if (r$mean_fill > 0L) sprintf("%d mean-filled", r$mean_fill),
      if (isTRUE(r$fiml > 0L)) sprintf("%d incomplete, FIML", r$fiml),
      if (r$no_outcome > 0L)
        sprintf(if (r$kept) "%d no outcome, kept" else "%d no outcome",
                r$no_outcome)))
  }, character(1))
  list(label = lab, value = val)
}

# The names of an outcome block's covariates, for summary()'s slope tables:
# the last `D` columns of that block's structural data (the outcome comes
# first, then its covariates). `block` is the block's name in a nested model
# ("distal", "distal2", ...). A summary view of one outcome of several carries
# its own block's column names (`.outcome_block_names`, set where the view
# is built). Falls back to
# Z1, Z2, ... only when the data carry no usable names.
.outcome_cov_names <- function(object, D, block = "distal") {
  if (D <= 0L) return(character(0))
  nm <- if (!is.null(object$.outcome_block_names))
    utils::tail(object$.outcome_block_names, D)
  if (is.null(nm) && !is.null(object$Y)) {
    cn  <- colnames(as.matrix(object$Y))
    cpm <- object$sm$columns_per_model
    if (!is.null(cn)) {
      cols <- if (inherits(object$sm, "nested") && !is.null(cpm) &&
                  block %in% names(cpm)) {
        pos <- match(block, names(cpm))
        sum(cpm[seq_len(pos - 1L)]) + seq_len(cpm[[pos]])
      } else seq_along(cn)
      nm <- utils::tail(cn[cols], D)
    }
  }
  if (length(nm) == D && !anyNA(nm) && all(nzchar(nm))) nm
  else paste0("Z", seq_len(D))
}

# A joint model's summary shows one outcome at a time (summary.mixture_model's
# view); its counts are cut to the blocks in that view.
.subset_step3_counts <- function(counts, blocks) {
  if (is.null(counts)) return(NULL)
  out <- counts[counts$block %in% blocks, , drop = FALSE]
  attr(out, "step")  <- attr(counts, "step")
  attr(out, "sizes") <- attr(counts, "sizes")
  out
}

# summary()'s form: the same lines plus one pointer to the help page that
# explains them, and the counts returned for code that wants the numbers.
.summary_case_counts <- function(x, s1 = x) {
  c1 <- .step1_counts(s1)
  cat(sprintf("Step 1 n           : %s\n", .step1_line(c1)))
  s3 <- .step3_lines(x$step3_counts)
  if (!is.null(s3))
    for (i in seq_along(s3$label))
      cat(sprintf("%-19s: %s\n", s3$label[i], s3$value[i]))
  cat("(What these counts mean: ?missing_data)\n")
  invisible(list(step1 = c1, step3 = x$step3_counts))
}

# The header block: the step-1 line, the cases removed before step 1, and one
# line per structural block, in the header's 19-character label column.
.print_case_counts <- function(x, s1 = x) {
  c1 <- .step1_counts(s1)
  if (c1$n_empty > 0L)
    cat(sprintf("Cases Removed      : %d (no observed indicator)\n", c1$n_empty))
  cat(sprintf("Observations       : %s\n", .step1_line(c1)))
  s3 <- .step3_lines(x$step3_counts)
  if (!is.null(s3))
    for (i in seq_along(s3$label))
      cat(sprintf("%-19s: %s\n", s3$label[i], s3$value[i]))
  invisible(NULL)
}
