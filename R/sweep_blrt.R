# ==============================================================================
# The BLRT as a column of a class-enumeration sweep
# ==============================================================================
#
# compare_mixtures(blrt = TRUE) and compare_longitudinal(blrt = TRUE) add a
# `BLRT_p` column, and blrt(cmp) adds it to a sweep already in hand. Each pair
# bootstraps the sweep's own two fits through blrt(fits = ), never a refit, so
# the observed statistic is always twice the gap in the table's LL column. Row
# K holds K - 1 against K and the first row is NA (.sweep_pairwise(),
# R/vlmr.R), as for the VLMR columns. Pairs the bootstrap cannot run are found
# before the first draw and come back NA with a reason.

# The settings of the bootstrap, filled with blrt()'s own defaults.
.blrt_sweep_control <- function(reps, control) {
  if (!is.numeric(reps) || length(reps) != 1L || !is.finite(reps) ||
      reps < 1 || reps != round(reps))
    stop("`blrt_reps` must be a whole number of bootstrap draws, such as 100.",
         call. = FALSE)
  if (!is.list(control))
    stop("`blrt_control` takes a list, such as list(n_init_boot = 10).",
         call. = FALSE)
  bad <- setdiff(names(control), c("n_init_boot", "random_state", "sequential"))
  if (length(bad))
    stop(sprintf(paste0("`blrt_control` takes `n_init_boot`, `random_state` ",
                        "and `sequential`; not %s."),
                 paste(sprintf("`%s`", bad), collapse = ", ")), call. = FALSE)
  list(reps = as.integer(reps), n_init_boot = control$n_init_boot %||% 10L,
       random_state = control$random_state %||% 1L,
       sequential = !isFALSE(control$sequential))
}

# `n_init_boot` named at the top level of a sweep, as blrt() takes it, is the
# bootstrap's setting: it used to fall into `...`, reach the fitting function
# and be dropped there, so the draws ran on the default while the call read as
# if they had not.
.sweep_n_init_boot <- function(n_init_boot, blrt, control) {
  if (is.null(n_init_boot)) return(control)
  if (is.list(control) && !is.null(control$n_init_boot))
    stop("`n_init_boot` is given twice, on its own and in `blrt_control`; ",
         "give it once.", call. = FALSE)
  if (!isTRUE(blrt))
    warning("`n_init_boot` sets the bootstrap's restarts and does nothing ",
            "without `blrt = TRUE`.", call. = FALSE)
  if (is.list(control)) control$n_init_boot <- n_init_boot
  control
}

# Why one pair cannot be bootstrapped, or NULL. Every check reads the fits
# alone, so the whole table's refusals are known before any draw.
.blrt_pair_refusal <- function(f0, f1) {
  if (is.null(f0) || is.null(f1)) return("a model is missing from the sweep")
  if (inherits(f1, "lta_model") || inherits(f0, "lta_model"))
    return("the bootstrap does not cover latent transition models yet")
  if (inherits(f1, "rmlca") || inherits(f0, "rmlca") ||
      inherits(f1$mm, "time_blocks"))
    return("the bootstrap does not cover repeated-measures models yet")
  if (!is.null(f1$sm) || !is.null(f0$sm))
    return(paste("the fits carry class predictors, and the bootstrap draws",
                 "from a model without them"))
  if (!is.null(f1$mm$constraints) || !is.null(f0$mm$constraints))
    return("a constraint table names classes the smaller model does not have")
  if (!is.null(f1$growth$fix) || !is.null(f0$growth$fix))
    return("fixed values name classes the smaller model does not have")
  if (!is.null(.duplicate_classes(f1)))
    return(sprintf(paste("the %d-class fit holds a copied or empty class",
                         "(see ?duplicate_classes)"), f1$n_components))
  if (.has_design(f0$strata, f0$cluster, f0$sample_weights,
                  f0$weight_type %||% "sampling") &&
      is.null(tryCatch(.scaling_pieces(.nested_fit_info(f0)),
                       error = function(e) NULL)))
    return("the design effect of the smaller model cannot be computed")
  # The draws are made from the smaller model; one tiny draw says whether its
  # family can be drawn from at all.
  ok <- tryCatch({
    set.seed(1L)
    generate_synthetic_data(f0$mm, sample(seq_len(max(1L, f0$n_components)), 2L,
                                          TRUE), 2L)
    TRUE
  }, error = function(e) FALSE)
  if (!ok) return("the bootstrap cannot draw data from this measurement model")
  NULL
}

# The arguments of blrt() for one pair of the sweep's fits.
.blrt_pair_args <- function(f0, f1, spec, ctl, n_cores) {
  base <- list(k_small = f0$n_components, k_large = f1$n_components,
               fits = list(f0, f1), n_reps = ctl$reps,
               n_init_boot = ctl$n_init_boot, n_cores = n_cores,
               verbose = FALSE, sequential = ctl$sequential)
  if (inherits(f0, c("gmm", "lcga"))) return(base)
  dots <- spec$dots
  # The replicates are fitted as the observed models were: under the same
  # prior, and without the search settings blrt() sets itself.
  dots[intersect(names(dots), c("random_state", "n_init", "n_cores", "verbose",
                                "refine_from", "start_from", "se"))] <- NULL
  if (is.null(dots$bayes_constants) && !is.null(f1$bayes_constants))
    dots$bayes_constants <- f1$bayes_constants
  c(base, list(indicators = spec$indicators, measurement = spec$measurement),
    dots)
}

# Runs the bootstrap over the table's pairs (all of them, or the rows whose K
# is in `k`), and returns `out` with `BLRT_p` and the `$blrt` detail filled.
# Rows outside `k` keep whatever an earlier run left in them.
.sweep_blrt <- function(out, spec, reps = 100L, control = list(),
                        n_cores = .default_n_cores(), k = NULL,
                        verbose = TRUE) {
  ctl  <- .blrt_sweep_control(reps, control)
  tab  <- out$fit_table
  unit <- attr(out, "unit") %||% "classes"
  rows <- if (is.null(k)) seq_len(nrow(tab)) else which(tab$Classes %in% k)
  rows <- setdiff(rows, 1L)
  if (is.null(tab$BLRT_p)) tab$BLRT_p <- NA_real_
  detail <- out$blrt %||% stats::setNames(vector("list", nrow(tab)),
                                          paste0("K", tab$Classes))
  if (!length(rows)) {
    out$fit_table <- tab
    out$blrt <- detail
    return(out)
  }

  # Refusals first, all at once.
  pair <- function(i) list(out$models[[paste0("K", tab$Classes[i - 1L])]],
                           out$models[[paste0("K", tab$Classes[i])]])
  why <- lapply(rows, function(i) { p <- pair(i); .blrt_pair_refusal(p[[1]], p[[2]]) })
  refused <- rows[!vapply(why, is.null, NA)]
  if (length(refused)) {
    for (j in which(rows %in% refused)) {
      i <- rows[j]
      tab$BLRT_p[i] <- NA_real_
      detail[i] <- list(list(reason = why[[j]]))
    }
    warning(sprintf("BLRT not run for %s: %s.",
      paste(sprintf("%d vs %d", tab$Classes[refused - 1L], tab$Classes[refused]),
            collapse = ", "),
      paste(unique(unlist(why)), collapse = "; ")), call. = FALSE)
  }
  todo <- setdiff(rows, refused)
  if (!length(todo)) {
    out$fit_table <- tab
    out$blrt <- detail
    return(out)
  }

  if (verbose)
    message(sprintf("BLRT: %d comparison%s x %d draws on %d core%s.",
                    length(todo), if (length(todo) == 1L) "" else "s",
                    ctl$reps, n_cores, if (n_cores == 1L) "" else "s"))
  # A pair's seed is fixed by the larger model's K, so a row can be
  # reproduced on its own: set.seed(random_state + K) and blrt(fits = ).
  done <- integer(0)
  started <- proc.time()[["elapsed"]]
  interrupted <- FALSE
  # blrt()'s own warnings (a p-value near .05, negative draws) are raised
  # after the loop, each starting with the model whose row it belongs to.
  held <- new.env(parent = emptyenv()); held$w <- list()
  on.exit(.sweep_reraise(held, if (unit == "statuses") "status" else "class"),
          add = TRUE)
  for (i in todo) {
    p <- pair(i)
    k1 <- tab$Classes[i]
    res <- tryCatch({
      set.seed(ctl$random_state + k1)
      .sweep_collect(do.call(blrt, .blrt_pair_args(p[[1]], p[[2]], spec, ctl,
                                                   n_cores)), k1, held)
    }, interrupt = function(e) { interrupted <<- TRUE; NULL },
       error = function(e) list(reason = conditionMessage(e)))
    if (interrupted) break
    detail[i] <- list(res)
    if (!is.null(res$reason)) {
      message(sprintf("BLRT not computed for %d vs %d %s: %s",
                      tab$Classes[i - 1L], k1, unit, res$reason))
      next
    }
    tab$BLRT_p[i] <- res$p_value
    done <- c(done, i)
    if (verbose) {
      el   <- proc.time()[["elapsed"]] - started
      left <- length(todo) - length(done)
      message(sprintf("  %d vs %d %s: p %s (%s%s)", tab$Classes[i - 1L], k1,
        unit, .blrt_p_format(res$p_value, ctl$reps),
        .format_secs(el / length(done)),
        if (left) sprintf(" each; about %s left",
                          .format_secs(left * el / length(done))) else ""))
    }
  }
  if (interrupted)
    message(sprintf(paste0("Interrupted: BLRT kept for %s; the other pairs ",
                           "are NA. blrt(x, k = ) runs the rest."),
                    if (length(done)) paste(sprintf("K = %d", tab$Classes[done]),
                                            collapse = ", ") else "no pair"))
  out$fit_table <- tab
  out$blrt <- detail
  out
}

# A Monte Carlo p-value with no draw at or above the observed statistic is
# 1/(B+1) by construction, which reads as a number the test did not measure:
# it is printed as "< 1/B" instead.
.blrt_p_format <- function(p, reps, digits = 3) {
  ifelse(is.na(p), "",
    ifelse(abs(p * (reps + 1) - 1) < 1e-8,
           paste0("< ", formatC(1 / reps, format = "f", digits = digits)),
           formatC(p, format = "f", digits = digits)))
}

.format_secs <- function(s) {
  if (!is.finite(s)) return("?")
  if (s < 90) sprintf("%.0f s", s) else sprintf("%.1f min", s / 60)
}

# The draws per comparison, read off the detail list (NULL when no pair ran).
.blrt_reps_used <- function(x) {
  r <- unlist(lapply(x$blrt, function(e) e$n_reps_max %||% e$n_reps))
  if (length(r)) max(r) else NULL
}

# blrt(x) on a comparison already in hand.
.blrt_comparison <- function(x, k = NULL, n_reps = 100, n_init_boot = 10,
                             n_cores = .default_n_cores(), verbose = TRUE,
                             random_state = 1L, sequential = TRUE, ...) {
  spec <- attr(x, "blrt_spec")
  if (is.character(x$fit_table$Classes))
    stop("The BLRT tests K - 1 against K; a comparison of status counts per ",
         "occasion has no such pairs.", call. = FALSE)
  if (is.null(spec))
    stop("This comparison does not carry what the bootstrap needs; it was ",
         "made by an older version. Run the sweep again with `blrt = TRUE`.",
         call. = FALSE)
  if (!is.null(k) && !all(k %in% x$fit_table$Classes[-1L]))
    stop(sprintf(paste0("`k` names the larger model of each pair, one of %s."),
                 paste(x$fit_table$Classes[-1L], collapse = ", ")),
         call. = FALSE)
  .sweep_blrt(x, spec, n_reps,
              list(n_init_boot = n_init_boot, random_state = random_state,
                   sequential = sequential),
              n_cores, k = k, verbose = verbose)
}
