# ==============================================================================
# Bootstrap p-values for absolute_fit()
# ==============================================================================
#
# The chi-square p-values absolute_fit() prints need expected cell counts that
# a latent class table almost never has: ten binary items give 1,024 cells, and
# a few hundred cases leave most of them empty. The statistic's reference
# distribution is then simulated from the fitted model instead (Langeheine,
# Pannekoek & van de Pol, 1996): draw a data set of the same size from the
# fitted estimates, fit the same model to it, compute the statistics, and
# repeat. The p-value is the share of draws at least as large as the observed
# statistic. It needs no degrees of freedom, so the df problems that boundary
# estimates and empty cells cause do not arise either.
#
# Three things are held fixed between the observed fit and every draw:
#
#  * the specification: the same measurement model, constraint table, groups
#    and prior strengths, fitted through the same engine call;
#  * the missing values: each simulated case is given the observed case's own
#    pattern of missing answers, so the replicate's statistic is computed on a
#    table of the same shape as the observed one (see "Bootstrap p-values" in
#    ?absolute_fit; a simulation of true models with missing answers
#    rejected at the nominal rate this way and not with complete draws);
#  * the sample size, case for case.
#
# A draw is a function of its own seed only, drawn before any fitting, so the
# p-value does not depend on `n_cores`.

# Default control values for `bootstrap_control`.
.af_boot_defaults <- function()
  list(n_init = 0L, n_cores = .default_n_cores(), seed = NULL, verbose = TRUE,
       refine = FALSE)

# The model-implied table, as something to draw cases from: one row of mixing
# weights (a class, or for a latent transition model a status path) and, per
# data column, a class-by-category probability matrix with the category codes
# the data use. NULL when absolute_fit() itself would not apply.
.af_sim_spec <- function(object) {
  info <- .nested_fit_info(object)
  X    <- info$data
  if (inherits(object, "lta_model")) {
    items <- .fit_item_probs(info$mm, ncol(X), colnames(X))
    if (is.null(items)) return(NULL)
    flat  <- .lta_flat_mixture(object, items)
    items <- flat$items
    gamma <- flat$gamma
  } else {
    # A multiple-group fit's items come out block by block, one block per
    # group, in the padded layout its data has; the padding is put back by
    # the missingness mask, so one class per case and every block drawn is
    # the right model (the group's own block is the only one kept).
    items <- .categorical_item_probs(info$mm)
    gamma <- .marginal_class_weights(object)
  }
  if (is.null(items) || is.null(gamma) || length(items) != ncol(X))
    return(NULL)
  list(items = items, gamma = as.numeric(gamma), mask = is.na(X),
       col_names = colnames(X))
}

# One simulated data set of `n` cases from a simulation spec; `rows` says
# which observed case each simulated one stands in for, and so whose missing
# values it is given.
.af_draw <- function(spec, rows) {
  n   <- length(rows)
  cls <- sample.int(length(spec$gamma), n, replace = TRUE, prob = spec$gamma)
  X   <- matrix(NA_real_, n, length(spec$items))
  for (j in seq_along(spec$items)) {
    it <- spec$items[[j]]
    # Inverse-CDF draw from each case's own class row.
    cum <- it$probs[cls, , drop = FALSE]
    for (m in seq_len(ncol(cum))[-1L]) cum[, m] <- cum[, m] + cum[, m - 1L]
    u   <- stats::runif(n) * cum[, ncol(cum)]
    X[, j] <- it$categories[1L + rowSums(u > cum[, -ncol(cum), drop = FALSE])]
  }
  X[spec$mask[rows, , drop = FALSE]] <- NA
  colnames(X) <- spec$col_names
  X
}

# Collapse identical rows to one row with a frequency weight. A replicate is
# fitted on its distinct response patterns, which is the same likelihood as
# the case-level one and makes the cost depend on the number of patterns, not
# on n.
.af_compress <- function(X) {
  key <- .row_codes(X)
  first <- !duplicated(key)
  list(X = X[first, , drop = FALSE],
       w = as.numeric(tabulate(match(key, key[first]), sum(first))),
       first = which(first))
}

# The function that refits the fitted model's own specification to a
# replicate data set, warm-started from the fitted estimates beside `n_init`
# random starts. Built once, in this session, so a worker receives values and
# not expressions to look up.
.af_refitter <- function(object, n_init, env = parent.frame(),
                         refine = TRUE) {
  if (inherits(object, "lta_model"))
    return(.af_refitter_lta(object, n_init, env, refine))
  mm   <- object$mm
  args <- list(n_components = object$n_components,
               order_by_size = FALSE, refine = refine,
               bayes_constants = object$bayes_constants,
               variances_equal = .mm_variances_equal(mm),
               se = "hessian", n_cores = 1L)
  if (inherits(mm, c("time_blocks", "group_blocks"))) {
    sub <- mm$models[[1L]]
    common <- list(n_items = mm$n_items, sub_model = mm$sub_model,
                   invariant_items = mm$invariant_items,
                   invariant_params = mm$invariant_params %||% character(0),
                   max_val = sub$max_val, cats = sub$cats)
    if (inherits(mm, "group_blocks")) {
      args <- c(args, list(measurement = "group_blocks",
                           n_groups = mm$n_blocks), common)
    } else {
      args <- c(args, list(measurement = "time_blocks",
                           n_times = mm$n_times,
                           status_groups = mm$status_groups), common)
    }
  } else {
    args <- c(args, list(measurement = object$measurement_descriptor),
              .refit_cat_args(mm))
  }
  args <- Filter(Negate(is.null), args)
  # The warm start reads the measurement model, the class weights and the
  # structural model only; the rest of the fit (its data above all) would be
  # shipped to every worker with this function for nothing.
  warm <- .mixture_refine_warm_start(list(mm = object$mm,
                                          weights = object$weights,
                                          sm = object$sm))
  group_info <- object$group_info
  force(n_init)
  object <- mm <- sub <- env <- NULL
  # `group` is each row's group, which a multiple-group fit's scoring reads
  # alongside the data (the padding says the same thing, but the slices are
  # cut by the factor).
  function(X, w, seed, group = NULL) {
    fit <- do.call(fit_mixture_internal, c(list(
      X = X, weights = w, weight_type = "frequency", n_init = n_init,
      random_state = seed, warm_start = warm), args))
    if (!is.null(group_info)) {
      fit$group_info <- group_info
      fit$group_info$factor <- group
    }
    fit
  }
}

# The same for a latent transition model, through fit_lta() itself: there is
# no engine below the wrapper, and `.extra_starts` already seeds one start from
# a fitted model beside the random ones.
#
# The specification is read off the fit's own call, with every argument
# evaluated once here, in the frame absolute_fit() was called from. The data
# arguments are replaced by the replicate, which is in the wide layout the fit
# stores (`object$data`, one column per item and occasion, occasion-major), so
# a fit first given long data is refitted from the same wide matrix.
.af_refitter_lta <- function(object, n_init, env, refine = TRUE) {
  args <- as.list(object$call)[-1L]
  drop <- c("indicators", "id", "time", "items", "layout", "times",
            "weights", "weight_type", "strata", "cluster", "n_init",
            "n_cores", "refine_from", "random_state", "se", "standard_errors",
            "refine")
  args <- args[setdiff(names(args), drop)]
  vals <- tryCatch(lapply(args, eval, envir = env), error = function(e) NULL)
  if (is.null(vals))
    stop("the latent transition model's arguments could not be found from ",
         "here; call absolute_fit() where fit_lta() was called.",
         call. = FALSE)
  vals$times <- object$n_times
  # A fit made before `measurement` was required may lean on its old default.
  if (is.null(vals$measurement)) vals$measurement <- "binary"
  donor <- object
  force(n_init)
  # With no random starts asked for, the replicate is continued from the
  # fitted model alone (`refine_from`), as the mixture refitter does with its
  # warm start; `fit_lta()` would otherwise draw one random start beside the
  # donor's even at `n_init = 0`, and fit both.
  start <- if (n_init > 0L)
    list(n_init = n_init, .extra_starts = list(donor)) else
    list(refine_from = donor)
  function(X, w, seed, group = NULL) {
    suppressWarnings(suppressMessages(do.call(fit_lta, c(list(
      indicators = X, n_cores = 1L, random_state = seed,
      se = FALSE, refine = refine), start, vals))))
  }
}

# Why a bootstrap cannot be run on this fit, or NULL when it can.
.af_boot_refusal <- function(object, info) {
  if (isTRUE(info$has_survey_design) ||
      (!identical(info$weight_type, "frequency") &&
       any(abs((info$weights %||% 1) - 1) > 1e-12)))
    return(paste0("the fit uses sampling weights or a survey design, and the ",
                  "bootstrap draws simple random samples from the model, ",
                  "which is not the distribution of a weighted statistic."))
  if (inherits(object, "mixture_model") &&
      (!is.null(object$dif) || !is.null(object$predictors_items)))
    return("the fit has direct effects of covariates on items.")
  if (inherits(object, "lta_model") &&
      (!is.null(object$ri) || !identical(as.integer(object$n_steps %||% 1L), 1L)))
    return(paste0("a latent transition model with a random intercept or ",
                  "fitted in steps is not covered."))
  NULL
}

# The bootstrap itself: `obs` is absolute_fit()'s result on `object`.
.af_bootstrap <- function(object, obs, reps, ctl, env = parent.frame(),
                          reuse = NULL) {
  ctl  <- utils::modifyList(.af_boot_defaults(), ctl %||% list())
  reps <- as.integer(reps)
  if (length(reps) != 1L || is.na(reps) || reps < 1L)
    stop("`reps` must be a positive whole number.", call. = FALSE)
  info <- .nested_fit_info(object)
  why  <- .af_boot_refusal(object, info)
  if (!is.null(why)) {
    message("No bootstrap p-values: ", why)
    return(obs)
  }
  spec <- .af_sim_spec(object)
  if (is.null(spec)) {
    message("No bootstrap p-values: the model-implied table cannot be ",
            "simulated for this fit.")
    return(obs)
  }
  refit <- tryCatch(.af_refitter(object, as.integer(ctl$n_init), env,
                                 refine = isTRUE(ctl$refine)),
                    error = function(e) e)
  if (inherits(refit, "error")) {
    message("No bootstrap p-values: ", conditionMessage(refit))
    return(obs)
  }
  # A latent transition fit collapses its own data to response patterns.
  compress <- !inherits(object, "lta_model")
  gfac <- object$group_info$factor

  # A frequency-weighted row stands for that many cases, each simulated on its
  # own and given that row's missing values.
  n    <- nrow(info$data)
  rows <- if (identical(info$weight_type, "frequency"))
    rep.int(seq_len(n), as.integer(round(info$weights))) else seq_len(n)

  if (!is.null(ctl$seed)) {
    if (!exists(".Random.seed", envir = .GlobalEnv, inherits = FALSE))
      stats::runif(1)
    saved <- get(".Random.seed", envir = .GlobalEnv)
    on.exit(assign(".Random.seed", saved, envir = .GlobalEnv), add = TRUE)
    set.seed(ctl$seed)
  }
  # Draws a BLRT already made for this model count toward `reps`; only the
  # rest are drawn here.
  reuse <- if (is.null(reuse) || !nrow(reuse)) NULL else
    as.matrix(reuse[seq_len(min(nrow(reuse), reps)), , drop = FALSE])
  n_reused <- if (is.null(reuse)) 0L else nrow(reuse)
  own   <- reps - n_reused
  seeds <- sample.int(.Machine$integer.max, max(own, 1L))

  run_chunk <- .af_chunk_fun(spec, rows, refit, seeds, compress, gfac)

  n_cores <- max(1L, as.integer(ctl$n_cores))
  verbose <- isTRUE(ctl$verbose)
  if (verbose && own > 0L)
    message(sprintf("Bootstrap of absolute fit: %d draws on %d core%s%s.",
                    own, n_cores, if (n_cores == 1L) "" else "s",
                    if (n_reused) sprintf(" (%d more reused from the BLRT)",
                                          n_reused) else ""))
  draws   <- matrix(NA_real_, 0L, 4L)
  # A worker is sent a run of draws at a time, not one: each piece carries the
  # simulation spec and the refitting function with it.
  batch   <- max(20L, 8L * n_cores)
  started <- proc.time()[["elapsed"]]
  interrupted <- FALSE
  done <- 0L
  while (done < own) {
    idx <- seq.int(done + 1L, min(own, done + batch))
    pieces <- split(idx, cut(seq_along(idx), min(length(idx), 2L * n_cores),
                             labels = FALSE))
    res <- tryCatch(.par_lapply(pieces, run_chunk, n_cores = n_cores),
                    interrupt = function(e) { interrupted <<- TRUE; NULL })
    if (interrupted) break
    draws <- rbind(draws, do.call(rbind, res))
    done  <- max(idx)
    if (verbose && done < own && done == min(own, batch)) {
      el <- proc.time()[["elapsed"]] - started
      message(sprintf("  about %s left", .format_secs(el / done * (own - done))))
    }
  }
  out <- .af_attach(obs, rbind(reuse, draws), reps, interrupted)
  out$boot$n_reused <- n_reused
  out
}

# The model with `k` classes out of a comparison, with the fit-statistic draws
# its BLRT pair (k against k + 1) left behind, if any.
.af_from_comparison <- function(x, k) {
  ks <- x$fit_table$Classes
  if (is.null(k) || length(k) != 1L || is.character(ks) || !k %in% ks)
    stop(sprintf("`k` names the model to assess, one of %s.",
                 paste(ks, collapse = ", ")), call. = FALSE)
  fit <- x$models[[paste0("K", k)]]
  if (is.null(fit))
    stop(sprintf("The comparison does not keep the %d-class fit.", k),
         call. = FALSE)
  list(fit = fit, reuse = x$blrt[[paste0("K", k + 1L)]]$fit_draws)
}

# The function a worker runs: draws `ids` (positions in `seeds`), one row of
# statistics each. Built here rather than inside .af_bootstrap() so that what
# travels to a worker is these arguments and nothing else from that frame.
.af_chunk_fun <- function(spec, rows, refit, seeds, compress, gfac) {
  force(spec); force(rows); force(refit); force(seeds); force(compress)
  force(gfac)
  one <- function(i) {
    set.seed(seeds[i])
    Xr  <- .af_draw(spec, rows)
    cw  <- if (compress) .af_compress(Xr) else list(X = Xr, w = NULL)
    grp <- if (is.null(gfac)) NULL else
      gfac[rows][cw$first %||% seq_along(rows)]
    fit <- tryCatch(refit(cw$X, cw$w, seeds[i], grp), error = function(e) NULL)
    if (is.null(fit)) return(rep(NA_real_, 4L))
    st <- tryCatch(suppressMessages(.absolute_fit_stats(fit)),
                   error = function(e) NULL)
    if (is.null(st)) return(rep(NA_real_, 4L))
    c(st$g2, st$x2, st$cressie_read, st$dissimilarity %||% NA_real_)
  }
  function(ids) matrix(unlist(lapply(ids, one)), ncol = 4L, byrow = TRUE)
}

# The p-values from the draws in hand. Failed draws (a replicate the engine
# could not fit) are dropped and counted.
.af_attach <- function(obs, draws, reps, interrupted = FALSE) {
  ok <- stats::complete.cases(draws)
  d  <- draws[ok, , drop = FALSE]
  B  <- nrow(d)
  p_of <- function(col, stat)
    if (B == 0L || !is.finite(stat)) NA_real_ else
      (1 + sum(d[, col] >= stat - 1e-10 * max(1, abs(stat)))) / (B + 1)
  obs$boot <- list(
    p_value = p_of(1L, obs$g2), p_value_x2 = p_of(2L, obs$x2),
    p_value_cressie_read = p_of(3L, obs$cressie_read),
    # With missing data the dissimilarity index compares the model with the
    # observed partition directly, so it carries the MCAR assumption too
    # (its draws keep each case's gaps but not their dependence on the
    # answers); it gets no p-value there.
    p_value_dissimilarity = if (isTRUE(obs$mar)) NA_real_ else
      p_of(4L, obs$dissimilarity %||% NA_real_),
    draws = stats::setNames(as.data.frame(d),
                            c("g2", "x2", "cressie_read", "dissimilarity")),
    n_draws = B, n_failed = sum(!ok), n_requested = as.integer(reps),
    interrupted = isTRUE(interrupted))
  if (interrupted)
    message(sprintf("Interrupted: bootstrap p-values from the %d draws done.",
                    B))
  obs
}
