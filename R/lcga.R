# ==============================================================================
# Latent Class Growth Analysis (LCGA)
# ==============================================================================
#
# One outcome observed at T occasions. Each class carries its own fixed-effect
# growth curve - a polynomial in time on the link scale - and there are no
# within-class random effects, so conditional on class the occasions are
# independent and the likelihood factorises exactly as in an ordinary latent
# class model. This is Nagin's group-based trajectory model: a growth curve
# with no growth-factor variances.
#
# Parameterisation. A class is K x p coefficients on the design matrix
#
#     Lambda = [1, t, t^2, ...]      (T x p, p = degree + 1)
#
# so the class trajectory on the link scale is Lambda %*% beta_k. The
# threshold parameterisation writes the same model with a threshold held equal
# across classes and the intercept growth factor fixed at zero in the last
# class; that is a reparameterisation of free per-class intercepts, not a
# restriction, and both forms have p*K free growth parameters. Estimates
# translate as
#
#     intercept_k = mean(I)_k - threshold,     slope_k = mean(S)_k

# Polynomial design matrix in the time scores.
#
# Raw rather than orthogonal polynomials: an applied reader expects the
# intercept to be the fitted value at time zero and the linear coefficient to be
# change per unit of time, which is the conventional reporting scale.
.lcga_design <- function(time_scores, degree) {
  design <- outer(time_scores, seq.int(0L, degree), "^")
  colnames(design) <- c("intercept", "linear", "quadratic", "cubic",
                        paste0("degree", seq_len(max(degree, 4L))))[
                          seq_len(degree + 1L)]
  design
}

#' Constructor for latent class growth models
#'
#' @description
#' Sets up the emission state for a latent class growth model, in which each
#' class follows its own fixed-effect polynomial trajectory over the occasions
#' and there is no within-class random effect.
#'
#' @param n_components Integer. The number of latent classes to estimate.
#' @param design Numeric matrix with one row per occasion and one column per
#'   growth coefficient, as built by the polynomial in the time scores.
#' @param family Character. `"binomial"`, `"poisson"`, `"zip"` or `"negbin"`.
#'   A continuous outcome's LCGA is a growth mixture model with no random
#'   effects ([`fit_gmm()`] with `random_effects = "none"`).
#' @param dispersion_structure Character. For `family = "negbin"`, whether the
#'   overdispersion is one value per occasion shared by the classes
#'   (`"occasion"`) or one per class constant over occasions (`"class"`).
#'   Ignored by the other families.
#' @param inflation_design For `family = "zip"`, the design of the
#'   zero-inflation logit, one row per occasion. `NULL`, the default, is a
#'   single constant column. Ignored by the other families.
#' @param ... Additional arguments, ignored.
#'
#' @return A list object of class \code{c("lcga", "emission")}.
#' @export
lcga_model <- function(n_components, design, family = "binomial",
                       dispersion_structure = "occasion",
                       inflation_design = NULL, ...) {
  if (identical(family, "gaussian"))
    stop(paste0("A continuous LCGA is fitted by fit_gmm(random_effects = ",
                "\"none\"), or fit_lcga(family = \"gaussian\"), which calls it."),
         call. = FALSE)
  state <- list(
    n_components = n_components,
    design       = design,
    family       = family,
    fam          = .wglm_family(family),
    # The zero-inflation logit's own design, one row per occasion: a constant
    # unless fit_lcga() passes a polynomial, so by default each class has one
    # probability of a structural zero at every occasion.
    inflation_design = if (identical(family, "zip"))
      inflation_design %||%
        matrix(1, nrow(design), 1L, dimnames = list(NULL, "intercept")),
    # Which cells of the K x T overdispersion matrix share one free value.
    dispersion_structure = if (identical(family, "negbin"))
      match.arg(dispersion_structure, c("occasion", "class")),
    # No accelerated EM (.em_squarem(), R/em_core.R): on the binomial and
    # Poisson stress sets it reached the same maxima but replicated fewer
    # starts where a class sits near probability 0 or 1, along the flat ridge
    # such a class has.
    # A zero-inflated start still climbing after 50 EM iterations is handed to
    # the Newton-type finish (fit_single_init(), R/em_core.R), which has this
    # family's scores in closed form (R/qn_scores.R): EM crawls here, ~700
    # iterations a start on a weakly separated set. On simulated sets with
    # weak separation, a 1% and a 5% class, a class with almost no structural
    # zeros, dropout, four classes, unequal spacing and 30,000 cases, every
    # log-likelihood is plain EM's and every estimate within 3e-5 of it (the
    # largest where plain EM had stopped short); replicated starts are equal
    # or higher, 5 -> 50 of 50 on the weakest set; each fit 1.1-6.3x faster
    # (RECORDS.md, "Part 74 row 12: analytic ZIP scores and the hand-over").
    em_finish_after = if (identical(family, "zip")) 50L,
    parameters   = list()
    # No `em_tol` here: refine_lbfgs() does not cover this emission, and
    # fit_single_init() gives every unpolished emission the tighter stopping
    # rule automatically. On a published benchmark the package default stopped 0.09
    # short of the maximum with the linear coefficient 6% out; the shared rule
    # lands within 0.011. See `.em_tol_unpolished` in R/em_core.R.
  )
  class(state) <- c("lcga", "emission")
  state
}

# The occasion-stacked ("long") view of the n x T outcome matrix, which is what
# the weighted GLM consumes: element (i, t) of X sits at row (t - 1) * n + i, so
# the design row for that element is row t of Lambda and a case's responsibility
# repeats across the T occasions. Built once per M-step rather than per class.
.lcga_long <- function(model_state, X) {
  n  <- nrow(X)
  Tn <- ncol(X)
  list(
    n = n, Tn = Tn,
    y = as.vector(X),
    D = model_state$design[rep(seq_len(Tn), each = n), , drop = FALSE],
    observed = !is.na(as.vector(X))
  )
}

# What the priors are centred on, pooled over every observed record: the mean
# response `m` and its variance `s2` (divisor N, not N - 1), plus `occ`, the
# occasions observed at least once, which are the design points the binomial
# and Poisson pseudo-rows sit on. Weighted when a survey design is in play, for
# the same reason refine_lbfgs() weights its Bernoulli marginal: the same data
# supplied as weighted patterns and as expanded rows must give one answer.
.lcga_marginal <- function(X, weights = NULL) {
  obs <- !is.na(X)
  w   <- if (is.null(weights)) obs * 1 else obs * weights
  X0  <- replace(X, !obs, 0)
  sw  <- max(sum(w), 1e-12)
  m   <- sum(X0 * w) / sw
  list(m = m, s2 = sum(w * (X0 - m)^2 * obs) / sw, occ = colSums(obs) > 0)
}

# The binomial and Poisson priors as GLM pseudo-rows: one row per observed
# occasion, holding the pooled mean m. A binomial row of weight alpha / (K U)
# adds (alpha / (K U)) [m log mu + (1 - m) log(1 - mu)] to a class's objective,
# the Dirichlet prior of Galindo-Garre & Vermunt (2006) spread evenly over the U
# design points, so a class gains alpha / K pseudo-cases in all, whatever the
# number of occasions. A Poisson row of weight alpha / (K U m) adds
# (alpha / (K U)) [log lambda - lambda / m], the gamma prior that adds alpha / K
# events to each class at the pooled rate. A constant of zero switches either
# prior off.
.lcga_prior_rows <- function(mm, cen) {
  D <- mm$design[cen$occ, , drop = FALSE]
  U <- nrow(D)
  # A zero-inflated or overdispersed count carries the Poisson prior on its
  # rate.
  count <- mm$fam$name %in% c("poisson", "zip", "negbin")
  a <- switch(mm$fam$name,
              binomial = .bayes_alpha(mm, "categorical"),
              poisson  = , zip = , negbin = .bayes_alpha(mm, "poisson"),
              0)
  if (a <= 0 || U == 0L || (count && cen$m <= 0))
    return(list(D = D[0L, , drop = FALSE], y = numeric(0), w = numeric(0)))
  w <- a / (mm$n_components * U)
  if (count) w <- w / cen$m
  list(D = D, y = rep(cen$m, U), w = rep(w, U))
}

# An orthonormal basis of the occasion design, each column scaled to a root
# mean square of one over the occasions, so that a standard normal weight on
# a column moves the linear predictor by one unit along that shape.
.lcga_start_basis <- function(design)
  qr.Q(qr(design)) * sqrt(nrow(design))

# Starting values: the pooled trajectory, perturbed once per class.
#
# A pooled GLM puts every class on the data's own scale, which matters because
# nothing else here is scale-free - a count outcome averaging 0.3 events and one
# averaging 300 need different starting coefficients. The perturbation is added
# to the fitted linear predictor at each occasion and then projected back onto
# the design, so a class starts on a smooth polynomial rather than a jagged one,
# and both level and shape are perturbed.
#
# The perturbation scale is one unit on the link scale, where logits and log
# rates are absolute, and it is one unit along every shape the design can
# draw: a random combination of the design's orthonormal columns, each scaled
# to move the linear predictor by one unit in root mean square over the
# occasions (.lcga_start_basis()). Drawing one unit of noise per occasion and
# projecting it onto the design instead keeps only p of the T draws, so each
# shape moves by sqrt(p / T) units: on five occasions a linear slope moved by
# about 0.3 per occasion, and a class that starts high and falls away fast (a
# log-rate slope of -1.3 against a pooled slope of 0) was four standard
# deviations from every start. Fifty such starts never reached it; the shapes
# perturbed at full scale reach it on about one start in five (RECORDS.md,
# "0.8-8: the search misses at an equal start budget").
#' @exportS3Method
init_params.lcga <- function(model_state, X, resp, random_state = NULL, ...) {
  if (!is.null(random_state)) set.seed(random_state)

  K   <- model_state$n_components
  fam <- model_state$fam
  lng <- .lcga_long(model_state, X)
  p   <- ncol(model_state$design)
  # On the pattern table each row stands for its count of cases
  # (`row_counts`, set where fit_mixture() collapsed the data), so every
  # pooled quantity below counts it that often.
  rc  <- model_state$row_counts
  rc  <- if (length(rc) == nrow(X)) rep(rc, ncol(X)) else rep(1, length(lng$y))

  pooled <- .wglm_fit(lng$D, lng$y, as.numeric(lng$observed) * rc, fam)
  eta0   <- as.vector(model_state$design %*% pooled$coefficients)

  coefs <- matrix(0, nrow = K, ncol = p)
  Qd <- .lcga_start_basis(model_state$design)
  for (k in seq_len(K)) {
    eta_k <- eta0 + as.vector(Qd %*% stats::rnorm(p, 0, 1))
    coefs[k, ] <- qr.solve(model_state$design, eta_k)
  }

  model_state$parameters$coefs      <- coefs
  model_state$parameters$dispersion <- rep(pooled$dispersion, K)

  # The inflation starts at the zeros the pooled Poisson cannot explain: the
  # observed share of zeros less the Poisson's own, as a share of the cases
  # that are not Poisson zeros, kept off 0 and 1 and perturbed per class.
  yo <- lng$y[lng$observed]
  wo <- rc[lng$observed]
  if (isTRUE(fam$has_inflation)) {
    p0  <- exp(-stats::weighted.mean(yo, wo))
    exc <- (stats::weighted.mean(yo == 0, wo) - p0) / (1 - p0)
    g0  <- stats::qlogis(min(max(exc, 0.05), 0.95))
    q   <- ncol(model_state$inflation_design)
    model_state$parameters$inflation <-
      cbind(g0 + stats::rnorm(K), matrix(0, K, q - 1L))
  }

  # The overdispersion starts at the pooled moment estimate (var - mean) /
  # mean^2, which the mixture of class means inflates; kept off the Poisson
  # boundary, from which the one-dimensional search could still leave.
  if (isTRUE(fam$has_overdispersion)) {
    mo <- stats::weighted.mean(yo, wo)
    m  <- max(mo, 1e-2)
    v  <- sum(wo * (yo - mo)^2) / (sum(wo) - 1)
    a0 <- min(max((v - m) / m^2, 0.05), 10)
    model_state$parameters$overdispersion <- matrix(a0, K, lng$Tn)
  }
  model_state
}

# M-step: one posterior-weighted GLM per class, with each family's prior taken
# from its own `bayes_constants` entry: `categorical` for binomial, `poisson`
# for the count families (both as pseudo-rows, .lcga_prior_rows()).
#' @exportS3Method
m_step.lcga <- function(model_state, X, resp, weights = NULL, ...) {
  if (!is.null(weights)) resp <- sweep(resp, 1, weights, "*")

  K   <- model_state$n_components
  fam <- model_state$fam
  if (fam$name %in% c("binomial", "poisson", "zip"))
    return(.lcga_count_m_step(model_state, X, resp, weights))
  # What is left is the negative binomial: ECM. Each class's rate at the
  # current alpha, then alpha at the new rates once every class has moved. The
  # rate's kernel y eta - (y + 1/alpha) log(1 + alpha mu) is linear in the
  # response, and every record at an occasion shares that occasion's alpha
  # and design row, so the rate is fitted to each occasion's total weight and
  # weighted mean, as the other families' are. The prior rows are Poisson
  # rows (alpha 0), so the count prior is the Poisson family's.
  prior <- .lcga_prior_rows(model_state, .lcga_marginal(X, weights))
  Tn    <- ncol(X)
  coefs <- model_state$parameters$coefs
  od    <- model_state$parameters$overdispersion
  obs   <- !is.na(X)
  W     <- crossprod(obs * 1, resp)                 # T x K weight by occasion
  S     <- crossprod(replace(X, !obs, 0), resp)     # T x K weighted sums
  D     <- model_state$design

  for (k in seq_len(K))
    coefs[k, ] <- .nb_rate_fit(D     = rbind(D, prior$D),
                               y     = c(S[, k] / W[, k], prior$y),
                               w     = c(W[, k], prior$w),
                               alpha = c(od[k, ], rep(0, length(prior$y))),
                               start = coefs[k, ])

  # One alpha per occasion pools that occasion's records over the classes; one
  # per class pools the class's records over the occasions. Either way the
  # objective reaches the records only through each class's total weight on
  # each count at each occasion, so those totals are what is passed on.
  MU  <- exp(D %*% t(coefs))                              # T x K
  tot <- lapply(seq_len(Tn), function(t) {
    o <- obs[, t]
    g <- rowsum(resp[o, , drop = FALSE], X[o, t])
    list(y = as.numeric(rownames(g)), w = g)
  })
  if (identical(model_state$dispersion_structure, "class")) {
    for (k in seq_len(K))
      od[k, ] <- .nb_alpha_fit(
        unlist(lapply(tot, `[[`, "y")),
        unlist(lapply(seq_len(Tn), function(t)
          rep(MU[t, k], length(tot[[t]]$y)))),
        unlist(lapply(tot, function(g) g$w[, k])))
  } else {
    for (t in seq_len(Tn))
      od[, t] <- .nb_alpha_fit(rep(tot[[t]]$y, K),
                               rep(MU[t, ], each = length(tot[[t]]$y)),
                               as.vector(tot[[t]]$w))
  }

  model_state$parameters$coefs      <- coefs
  model_state$parameters$dispersion <- rep(1, K)
  model_state$parameters$overdispersion <- od
  model_state
}

# The binomial, Poisson and zero-inflated Poisson M-step of m_step.lcga(), on
# the occasion sums: a class's weighted log-likelihood depends on the data only through its total weight W and
# weighted response sum S at each occasion, two T x K cross-products for all
# the classes at once. The prior's pseudo-rows (.lcga_prior_rows()) sit on the
# observed occasions with response m, so they add their weight to W and
# weight x m to S there. Each class is then solved by Newton on T rows
# (.lcga_count_newton()), with .wglm_fit() on the same rows when Newton cannot
# proceed.
#
# Zero inflation keeps the inner E-step of the per-record form: the share z
# of a zero that is structural depends only on its class and occasion, so with
# Z0 the weight on observed zeros at each occasion the rate is fitted on
# weight W - z Z0 (a count's events are all Poisson) and the inflation logit is
# a binomial with z Z0 successes in W trials, on the inflation design's rows.
.lcga_count_m_step <- function(model_state, X, resp, weights = NULL) {
  K   <- model_state$n_components
  fam <- model_state$fam
  D   <- model_state$design
  cen   <- .lcga_marginal(X, weights)
  prior <- .lcga_prior_rows(model_state, cen)

  obs <- !is.na(X)
  X0  <- replace(X, !obs, 0)
  W   <- crossprod(obs * 1, resp)                   # T x K weight by occasion
  S   <- crossprod(X0, resp)                        # T x K weighted sums
  Wp  <- matrix(0, nrow(W), K)                      # the prior's share of W
  if (length(prior$w)) {
    occ <- which(cen$occ)
    Wp[occ, ] <- prior$w
    S[occ, ] <- S[occ, ] + prior$w * prior$y
  }

  coefs <- model_state$parameters$coefs
  infl  <- model_state$parameters$inflation
  zip   <- isTRUE(fam$has_inflation)
  if (zip) {
    Z0 <- crossprod((obs & X == 0) * 1, resp)       # T x K weight on zeros
    Z0[is.na(Z0)] <- 0
    Dz <- model_state$inflation_design
  }
  for (k in seq_len(K)) {
    Wk <- W[, k]
    if (!any(is.finite(Wk) & Wk > 0)) next
    if (zip) {
      pi_k <- stats::plogis(as.vector(Dz %*% infl[k, ]))
      mu_k <- exp(as.vector(D %*% coefs[k, ]))
      z    <- pi_k / (pi_k + (1 - pi_k) * exp(-mu_k))
      zk   <- z * Z0[, k]
      g    <- .lcga_count_newton(Dz, zk, Wk, "binomial", infl[k, ])
      if (is.null(g)) {
        ok <- Wk > 0
        g  <- .wglm_fit(Dz[ok, , drop = FALSE], zk[ok] / Wk[ok], Wk[ok],
                        .wglm_family("binomial"), start = infl[k, ])$coefficients
      }
      infl[k, ] <- g
      Wk <- Wk - zk
    }
    Wk <- Wk + Wp[, k]
    beta <- .lcga_count_newton(D, S[, k], Wk, if (zip) "poisson" else fam$name,
                               coefs[k, ])
    if (is.null(beta)) {
      ok   <- Wk > 0
      beta <- .wglm_fit(D[ok, , drop = FALSE], S[ok, k] / Wk[ok], Wk[ok],
                        fam, start = coefs[k, ])$coefficients
    }
    coefs[k, ] <- beta
  }
  model_state$parameters$coefs      <- coefs
  model_state$parameters$dispersion <- rep(1, K)
  model_state$parameters$inflation  <- infl
  model_state
}

# The NB2 log density summed over a case's observed occasions, n x K, for all
# the classes at once. Every case at occasion t in class k shares one mean mu
# and one alpha a, and a whole count y enters only through
#   log f(y) = sum_{j < y} [log1p(a j) - log1p(a mu)] + y log mu - log y!
#              - log1p(a mu) / a,
# lgamma(y + 1/a) - lgamma(1/a) being written as the product it is for a whole
# y, which stays accurate as a falls towards the Poisson boundary (below 1e-12
# the Poisson density itself, as .nb_log_dens()). So each (occasion, class)
# needs one table over 0..max(y), and the cases read their cells off it: the
# same value as .nb_log_dens() cell by cell, to rounding, without its search
# for distinct cells, which was most of an NB fit's time. NULL where the
# largest count would make the tables larger than the data, for the
# cell-by-cell path.
.lcga_nb_log_eps <- function(X0, obs, mu, alpha) {
  n  <- nrow(X0); Tn <- ncol(X0); K <- ncol(mu)
  X0 <- round(X0)
  ym <- max(X0)
  if (ym > max(1e4, n)) return(NULL)
  y   <- 0:ym
  lf  <- lgamma(y + 1)
  nt  <- Tn * (ym + 1)
  # A missing cell reads the table's last slot, which is 0.
  idx <- X0 + 1 + rep((seq_len(Tn) - 1) * (ym + 1), each = n)
  idx[!obs] <- nt + 1
  out <- matrix(0, n, K)
  for (k in seq_len(K)) {
    tab <- numeric(nt + 1)
    for (t in seq_len(Tn)) {
      m <- mu[t, k]; a <- alpha[k, t]
      v <- if (a < 1e-12) y * log(m) - lf - m else {
        l1 <- log1p(a * m)
        c(0, cumsum(log1p(a * (seq_len(ym) - 1)) - l1)) + y * log(m) - lf - l1 / a
      }
      tab[(t - 1) * (ym + 1) + y + 1] <- v
    }
    out[, k] <- rowSums(matrix(tab[idx], n, Tn))
  }
  out
}

# The probability of a structural zero, K x T.
.lcga_inflation <- function(mm)
  t(stats::plogis(mm$inflation_design %*% t(mm$parameters$inflation)))

#' @exportS3Method
log_likelihood.lcga <- function(model_state, X, ...) {
  n   <- nrow(X)
  Tn  <- ncol(X)
  K   <- model_state$n_components
  fam <- model_state$fam

  eta <- model_state$design %*% t(model_state$parameters$coefs)   # T x K
  log_eps <- matrix(0, nrow = n, ncol = K)

  todo <- seq_len(K)
  # Binomial, Poisson and zero-inflated Poisson the same way: a case's sum
  # over its observed occasions is a few matrix products for all the classes,
  # y'log mu + (o - y)'log(1 - mu), or y'log mu - o'mu less the case's own
  # log y! terms (the zero-inflated split below).
  # The binomial keeps its two terms apart rather than writing y'(log mu -
  # log(1 - mu)) + o'log(1 - mu): near mu = 1 that difference is a large
  # number minus itself, and the rounding it leaves is what the numerical
  # Hessian of the standard errors then differentiates. A class with a term
  # that is not finite takes the cell-by-cell path below, whose guard
  # handles it.
  if (fam$name %in% c("binomial", "poisson", "zip", "negbin")) {
    obs <- !is.na(X)
    X0  <- replace(X, !obs, 0)
    mu  <- fam$linkinv(eta)
    if (fam$name == "negbin") {
      log_eps <- .lcga_nb_log_eps(X0, obs, pmax(mu, 1e-15),
                                  model_state$parameters$overdispersion)
      if (is.null(log_eps)) log_eps <- matrix(Inf, n, K)
    } else if (fam$name == "binomial") {
      mu <- pmin(pmax(mu, 1e-15), 1 - 1e-15)
      log_eps <- X0 %*% log(mu) + (obs - X0) %*% log1p(-mu)
    } else if (fam$name == "poisson") {
      mu <- pmax(mu, 1e-15)
      log_eps <- X0 %*% log(mu) - obs %*% mu - rowSums(lgamma(X0 + 1))
    } else {
      # Zero-inflated: a positive count is log(1 - pi) plus its Poisson term,
      # a zero log(pi + (1 - pi) e^-mu), with pi held off 0 and 1 as below.
      mu  <- pmax(mu, 1e-15)
      pz  <- t(pmin(pmax(.lcga_inflation(model_state), 1e-15), 1 - 1e-15))
      pos <- obs & X0 > 0
      log_eps <- X0 %*% log(mu) + pos %*% (log1p(-pz) - mu) -
        rowSums(lgamma(X0 + 1)) + (obs & X0 == 0) %*% log(pz + (1 - pz) * exp(-mu))
    }
    todo <- which(colSums(!is.finite(log_eps)) > 0)
    if (!length(todo)) return(unname(log_eps))
    log_eps[, todo] <- 0
  }
  # Held off 0 and 1 for the same reason as a binomial mean: a class whose
  # inflation reached 1 would otherwise give a positive count the -Inf that the
  # FIML guard below zeroes, and so claim a perfect fit to data it excludes.
  if (isTRUE(fam$has_inflation))
    pi <- pmin(pmax(.lcga_inflation(model_state), 1e-15), 1 - 1e-15)

  for (k in todo) {
    mu <- fam$linkinv(eta[, k])
    if (fam$name == "binomial") mu <- pmin(pmax(mu, 1e-15), 1 - 1e-15)
    if (fam$name %in% c("poisson", "zip", "negbin")) mu <- pmax(mu, 1e-15)
    as_cells <- function(v) matrix(v, nrow = n, ncol = Tn, byrow = TRUE)
    ll <- if (isTRUE(fam$has_inflation))
      fam$log_dens(X, as_cells(mu), 1, as_cells(pi[k, ]))
    else if (isTRUE(fam$has_overdispersion))
      fam$log_dens(X, as_cells(mu), 1,
                   as_cells(model_state$parameters$overdispersion[k, ]))
    else fam$log_dens(X, as_cells(mu), model_state$parameters$dispersion[k])
    # FIML: an unobserved occasion drops out of the case's sum. Also guards the
    # -Inf a saturated class would contribute at a probability pinned to 0 or 1.
    ll[!is.finite(ll)] <- 0
    log_eps[, k] <- rowSums(ll)
  }
  log_eps
}

#' @exportS3Method
n_parameters.lcga <- function(model_state, ...) {
  np <- length(model_state$parameters$coefs)
  np + length(model_state$parameters$inflation) + .lcga_n_overdispersion(model_state)
}

# The free overdispersion values: one per occasion or one per class.
.lcga_n_overdispersion <- function(mm) {
  od <- mm$parameters$overdispersion
  if (is.null(od)) return(0L)
  if (identical(mm$dispersion_structure, "class")) nrow(od) else ncol(od)
}

# What each family will accept as an outcome.
#
# Checked here rather than left to the M-step because the failure a wrong family
# produces downstream is uninformative: glm.fit() reports "y values must be 0 <=
# y <= 1" for a binomial fit, and a Poisson fit of non-integer data simply
# returns a quasi-likelihood answer with no complaint at all. Only the values
# actually observed are checked; a missing occasion is missing, not invalid.
.lcga_check_outcome <- function(X, family) {
  vals <- X[!is.na(X)]
  if (!length(vals)) return(invisible(NULL))

  if (family == "binomial" && !all(vals %in% c(0, 1)))
    stop('family = "binomial" requires outcome values in {0, 1}.', call. = FALSE)

  if (family %in% c("poisson", "zip", "negbin")) {
    if (any(vals < 0))
      stop(sprintf('family = "%s" requires non-negative counts, but negative ',
                   family), 'values are present.', call. = FALSE)
    # Counts read from a text file arrive as doubles, so what matters is that a
    # value is a whole number, not that it is stored as an integer.
    if (any(abs(vals - round(vals)) > 1e-8))
      stop(sprintf('family = "%s" requires whole-number counts, but fractional ',
                   family),
           'values are present. For a continuous outcome use ',
           'family = "gaussian".', call. = FALSE)
  }

  if (family == "gaussian" && !all(is.finite(vals)))
    stop('family = "gaussian" requires finite outcome values; Inf or NaN are ',
         'present. Code unobserved occasions as NA, which FIML handles.',
         call. = FALSE)

  invisible(NULL)
}

# Fitted trajectory on the response scale: K x T, the quantity a trajectory plot
# draws and print() reports.
.lcga_fitted <- function(mm) {
  eta <- mm$design %*% t(mm$parameters$coefs)     # T x K
  t(mm$fam$linkinv(eta))
}

# ------------------------------------------------------------------------------
# User wrapper
# ------------------------------------------------------------------------------

#' Latent Class Growth Analysis
#'
#' @description
#' Finds groups of cases that follow different curves over time on a
#' repeated outcome, with every case in a group following its group's curve
#' (no variation around it). This is latent class growth analysis, Nagin's
#' group-based trajectory modelling (Nagin, 2005). The outcome can be
#' binary, continuous or a count (`family`).
#'
#' Because no case varies around its class's curve, the occasions are
#' independent given the class, so everything the package offers for a
#' latent class model applies unchanged: model selection, the bootstrap
#' likelihood-ratio test, predictors of class membership, distal outcomes,
#' survey designs and full-information estimation with missing occasions.
#'
#' @section The model:
#' Each class's trajectory is a polynomial in time on the link scale,
#' \deqn{g(E[y_{it} \mid c_i = k]) = \beta_{k0} + \beta_{k1} t + \beta_{k2} t^2 + \dots,}{g(E[y_it | c_i = k]) = b_k0 + b_k1 t + b_k2 t^2 + ...,}
#' with the logit link for a binary outcome, the identity for a continuous
#' one and the log for counts. [`fit_rmlca()`] also finds trajectory classes
#' but leaves each occasion's response free instead of tying it to a smooth
#' curve; LCGA is the more parsimonious model and the one that extrapolates.
#' [`fit_gmm()`] lets cases vary around their class's curve.
#'
#' @section Counting classes when nobody varies within a class:
#' In an LCGA the information criteria can keep improving as classes are
#' added, because the within-class variation the model leaves out has to be
#' absorbed somewhere, and more classes is where it goes. Berlin et al.
#' (2014, p. 196) met this in their own analysis, "increasing the number of
#' latent classes resulted in increasingly better (i.e., smaller) AICs, BICs,
#' and SSA-BICs, without any detriment to entropy", and read it as a
#' symptom: "this is probably a poorly specified model ... The assumption of
#' zero variance within classes (as modeled here) is not likely tenable and
#' might account for each successive model ... seeming to improve the fit."
#' So before reading a BIC that keeps falling as evidence for many classes,
#' fit a [`fit_gmm()`] at the same number of classes and compare.
#'
#' That is not an argument against the model. Where cases within a class
#' really are alike, LCGAs "often allow for more straightforward
#' interpretations" (Ram & Grimm, 2009, p. 574), and the constraint "may be
#' particularly helpful when working with smaller sample sizes or when more
#' complex models fail due to nonconvergence, out of range estimates, or
#' other statistical problems, or as an initial modeling step prior to
#' specifying a GMM model" (Berlin et al., 2014, p. 191), which is also how
#' Jung and Wickrama (2008, p. 304) recommend starting.
#'
#' @section Count outcomes:
#' `"poisson"` models the trajectory of the event rate. A Poisson count's
#' variance equals its mean, so counts that spread more, or have more zeros
#' than the rate implies, can only be absorbed by extra classes. Two
#' families address that; where it applies, compare them with `"poisson"`
#' before reading the number of classes.
#'
#' `"zip"`, the zero-inflated Poisson, gives a zero two sources: a
#' structural zero, from a case not at risk of the event at that occasion,
#' and a Poisson zero, from a case at risk that had no event (Lambert, 1992;
#' Nagin & Land, 1993, call the first intermittency). Each class has its own
#' trajectory in the at-risk rate and its own probability of a structural
#' zero, constant over occasions or, with `inflation_degree = 1`, changing
#' linearly in time on the logit scale. Higher degrees are not offered: a
#' structural zero and a Poisson zero look alike at every occasion, so the
#' inflation curve is the weakest-identified part of the model.
#'
#' `"negbin"`, the negative binomial in its NB2 form, has variance
#' \eqn{\mu + \alpha \mu^2}{mu + alpha mu^2} (Cameron & Trivedi, 2013, ch.
#' 3), so \eqn{\alpha = 0}{alpha = 0} is the Poisson. Each class has its own
#' trajectory in the mean count, and `dispersion` says how \eqn{\alpha}{alpha}
#' is shared.
#'
#' @param indicators The repeated outcome: a wide matrix or data frame with
#'   one column per occasion, an n by 1 by times array, or a long data frame
#'   with `id` and `time`. Binary and count families take one outcome (for
#'   trajectory classes over several items, see [`fit_rmlca()`]); with
#'   `family = "gaussian"` several outcomes are allowed, as in [`fit_gmm()`].
#' @param n_classes Number of trajectory classes.
#' @param times Number of occasions. Required for wide input; read from the
#'   data otherwise.
#' @param degree Degree of the polynomial in time: `1` for a straight line
#'   (intercept and slope), `2` for a quadratic, and so on. It must leave one
#'   occasion spare, so three occasions support a line, four a quadratic and
#'   five a cubic (Berlin et al., 2014, p. 191).
#' @param family Required: the outcome's distribution, which also sets the
#'   scale the trajectory is a polynomial on. There is no default, because
#'   the outcome's distribution is the model's most consequential choice.
#'   * `"binomial"`: a 0/1 outcome; the trajectory is a curve in the
#'     log-odds of the event.
#'   * `"gaussian"`: a continuous outcome; the trajectory is a curve in the
#'     mean, with one residual variance per occasion shared by the classes.
#'     This is [`fit_gmm()`] with `random_effects = "none"`, which returns
#'     the fit; its `residual` and `residual_equal` pass through `...`.
#'   * `"poisson"`: a count (whole and non-negative); the trajectory is a
#'     curve in the log of the event rate.
#'   * `"zip"`: a zero-inflated count. See "Count outcomes".
#'   * `"negbin"`: an overdispersed count. See "Count outcomes".
#' @param dispersion `family = "negbin"` only: `"occasion"` (the default)
#'   estimates one \eqn{\alpha}{alpha} per occasion, shared by the classes;
#'   `"class"` one per class, constant over occasions.
#' @param inflation_degree `family = "zip"` only: `0` (the default) holds
#'   each class's probability of a structural zero constant over occasions;
#'   `1` lets it rise or fall linearly in time on the logit scale, which is
#'   how a share of cases that stop or start being at risk with age is
#'   written (Nagin & Land, 1993). It uses the same `time_scores`.
#' @param time_scores The value of time at each occasion. Defaults to
#'   `0, 1, ..., times - 1`, which makes the intercept the fitted value at
#'   the first occasion. Give the actual measurement times when the
#'   occasions are unequally spaced.
#' @param layout For wide input with a three-dimensional array or several
#'   columns per occasion, whether columns run `"time_major"` or
#'   `"item_major"`.
#' @param id,time For long input, the case and occasion identifiers, as
#'   column names or vectors.
#' @param item For long input, the column holding the outcome.
#' @param time_labels Optional display labels for the occasions.
#' @param predictors Optional predictors of class membership, as in
#'   [`fit_mixture()`].
#' @param ... Further arguments passed to [`fit_mixture()`], such as `outcome`
#'   and its companions, `n_init`, `random_state`, `weights`, `strata` or
#'   `cluster`.
#' @param indicator Old name of `indicators`; still accepted.
#'
#' @return An object of class `c("lcga", "mixture_model")`, or for
#'   `family = "gaussian"` the [`fit_gmm()`] fit (class
#'   `c("gmm", "mixture_model")`). Read the trajectories with
#'   [`growth_estimates()`] and `plot()`. The fit also carries `$growth`:
#'   the design matrix, time scores, family, each class's coefficients and
#'   fitted trajectory, and by family:
#'   - `"zip"`: `inflation`, each class's inflation logits, and
#'     `inflation_probability`, the probability of a structural zero (one
#'     per class, or a classes-by-occasions matrix with
#'     `inflation_degree = 1`). The fitted trajectory is the at-risk rate;
#'     the expected count is that rate times one minus the inflation
#'     probability.
#'   - `"negbin"`: `overdispersion`, the classes-by-occasions matrix of
#'     \eqn{\alpha}{alpha} (repeated where it is shared), and `dispersion`,
#'     how it is shared.
#'
#' @seealso [`growth_estimates()`] for the coefficients with standard errors,
#'   [`fit_rmlca()`] for unconstrained trajectory classes and
#'   [`fit_lta()`] for a model in which class membership itself changes.
#'
#' @examples
#' \donttest{
#' # Simulated data: a 0/1 outcome at four occasions in two groups, one
#' # whose chance of the event climbs steeply and one that stays low.
#' set.seed(1)
#' n <- 400
#' cls <- rbinom(n, 1, 0.5)
#' eta <- outer(ifelse(cls == 1, 0.0, -0.8), rep(1, 4)) +
#'   outer(ifelse(cls == 1, 1.1, -0.1), 0:3)
#' y <- matrix(rbinom(n * 4, 1, plogis(eta)), n, 4)
#' fit <- fit_lcga(y, times = 4, n_classes = 2, family = "binomial",
#'                 n_init = 5, random_state = 1)
#' fit
#' growth_estimates(fit)   # intercepts and slopes in log-odds, then the
#'                         # fitted probability at each occasion
#' }
#' @references
#' Nagin, D. S. (2005). \emph{Group-Based Modeling of Development}. Harvard
#' University Press.
#'
#' Nagin, D. S. (1999). Analyzing developmental trajectories: A semiparametric,
#' group-based approach. \emph{Psychological Methods}, \emph{4}(2), 139-157.
#' \doi{10.1037/1082-989X.4.2.139}
#'
#' Nagin, D. S., & Odgers, C. L. (2010). Group-based trajectory modeling in
#' clinical research. \emph{Annual Review of Clinical Psychology}, \emph{6},
#' 109-138. \doi{10.1146/annurev.clinpsy.121208.131413}
#'
#' Berlin, K. S., Parra, G. R., & Williams, N. A. (2014). An introduction to
#' latent variable mixture modeling (part 2): Longitudinal latent class growth
#' analysis and growth mixture models. \emph{Journal of Pediatric Psychology},
#' \emph{39}(2), 188-203. \doi{10.1093/jpepsy/jst085}
#'
#' Jung, T., & Wickrama, K. A. S. (2008). An introduction to latent class growth
#' analysis and growth mixture modeling. \emph{Social and Personality Psychology
#' Compass}, \emph{2}(1), 302-317. \doi{10.1111/j.1751-9004.2007.00054.x}
#'
#' Lee, T. K., Wickrama, K. A. S., & O'Neal, C. W. (2023). An introduction to
#' growth mixture models (GMM). In \emph{International Encyclopedia of
#' Education} (4th ed., Vol. 14, pp. 646-655). Elsevier.
#' \doi{10.1016/B978-0-12-818630-5.10076-4}
#'
#' Cameron, A. C., & Trivedi, P. K. (2013). \emph{Regression analysis of
#' count data} (2nd ed.). Cambridge University Press.
#' \doi{10.1017/CBO9781139013567}
#'
#' Lambert, D. (1992). Zero-inflated Poisson regression, with an application
#' to defects in manufacturing. \emph{Technometrics}, \emph{34}(1), 1-14.
#' \doi{10.2307/1269547}
#'
#' Nagin, D. S., & Land, K. C. (1993). Age, criminal careers, and population
#' heterogeneity: Specification and estimation of a nonparametric, mixed
#' Poisson model. \emph{Criminology}, \emph{31}(3), 327-362.
#' \doi{10.1111/j.1745-9125.1993.tb01133.x}
#'
#' Ram, N., & Grimm, K. J. (2009). Growth mixture modeling: A method for
#' identifying differences in longitudinal change among unobserved groups.
#' \emph{International Journal of Behavioral Development}, \emph{33}(6),
#' 565-576. \doi{10.1177/0165025409343765}
#' @export
fit_lcga <- function(indicators,
                     n_classes = 2,
                     times = NULL,
                     degree = 1,
                     family = c("binomial", "gaussian", "poisson", "zip",
                                "negbin"),  # required: see the check below
                     dispersion = c("occasion", "class"),
                     inflation_degree = 0,
                     time_scores = NULL,
                     layout = c("time_major", "item_major"),
                     id = NULL, time = NULL, item = NULL,
                     time_labels = NULL,
                     predictors = NULL,
                     ...,
                     indicator = NULL) {
  indicator <- .arg_alias(indicators, indicator, !missing(indicators),
                          "indicators", "indicator")

  .refuse_wrapper_dots("fit_lcga", names(match.call(expand.dots = FALSE)$...))
  .warn_unknown_wrapper_dots("fit_lcga", names(match.call(expand.dots = FALSE)$...),
                             names(formals(sys.function())))
  # The outcome's distribution is the model's most consequential choice and
  # no default is right for most data, so it is never assumed.
  if (missing(family))
    stop(paste0("`family` is required: \"binomial\" (0/1 outcome), ",
                "\"gaussian\" (continuous), \"poisson\", \"zip\" or \"negbin\" ",
                "(counts)."), call. = FALSE)
  family <- match.arg(family)
  dispersion_given <- !missing(dispersion)
  dispersion <- match.arg(dispersion)
  layout <- match.arg(layout)

  # A continuous LCGA is a growth mixture model whose growth factors do not
  # vary within a class, so it is fitted as one: fit_gmm(random_effects =
  # "none"), with occasion-specific residual variances held equal across
  # classes. Both doors return the same fit.
  if (family == "gaussian") {
    if (dispersion_given || inflation_degree != 0)
      stop(paste0("`dispersion` and `inflation_degree` are for count ",
                  "families. A continuous LCGA's residual variances are set ",
                  "by fit_gmm()'s `residual` and `residual_equal`, passed ",
                  "through `...`."), call. = FALSE)
    mc <- match.call()
    mc[[1L]] <- fit_gmm      # the object, so it resolves unattached too
    mc$random_effects <- "none"
    fit <- eval(mc, parent.frame())
    fit$call <- match.call()
    return(fit)
  }

  prep <- .prepare_longitudinal(indicator, times = times, items = item,
                                layout = layout, id = id, time = time,
                                time_labels = time_labels)

  if (prep$n_items != 1L)
    stop(sprintf(
      paste0("LCGA models one repeated outcome, but %d were found at each of ",
             "the %d occasions. Select a single variable, or use fit_rmlca() ",
             "for trajectory classes over several indicators."),
      prep$n_items, prep$n_times), call. = FALSE)

  Tn <- prep$n_times
  if (is.null(time_scores)) time_scores <- seq.int(0L, Tn - 1L)
  if (length(time_scores) != Tn)
    stop(sprintf("`time_scores` must have one value per occasion (%d given, %d needed).",
                 length(time_scores), Tn), call. = FALSE)

  degree <- as.integer(degree)
  if (is.na(degree) || degree < 0L)
    stop("`degree` must be a non-negative integer.", call. = FALSE)
  # p = degree + 1 coefficients from T occasions. Allowing p == T would fit the
  # occasion means exactly, making the growth constraint vacuous and the model
  # an unconstrained RMLCA in disguise; requiring one spare occasion keeps the
  # trajectory a restriction that can be tested.
  if (degree + 1L >= Tn)
    stop(sprintf(
      paste0("A degree-%d trajectory needs at least %d occasions but %d were ",
             "given. With degree + 1 = %d coefficients per class the curve ",
             "would reproduce the occasion means exactly."),
      degree, degree + 2L, Tn, degree + 1L), call. = FALSE)

  inflation_degree <- as.integer(inflation_degree)
  if (length(inflation_degree) != 1L || is.na(inflation_degree) ||
      !inflation_degree %in% 0:1)
    stop("`inflation_degree` must be 0 (constant) or 1 (linear in time).",
         call. = FALSE)
  if (inflation_degree > 0L && family != "zip")
    stop('`inflation_degree` applies to family = "zip" only.', call. = FALSE)
  # The same spare occasion as the trajectory: one inflation value per occasion
  # would leave nothing for the rate and the inflation to be told apart by.
  if (inflation_degree + 1L >= Tn)
    stop(sprintf(
      "A linear inflation logit needs at least 3 occasions but %d were given.",
      Tn), call. = FALSE)

  .lcga_check_outcome(prep$X, family)

  design <- .lcga_design(time_scores, degree)
  inflation_design <- if (family == "zip")
    .lcga_design(time_scores, inflation_degree)

  if (!is.null(predictors))
    predictors <- .as_named_covariates(predictors, substitute(predictors),
                                       "predictor")

  fit <- fit_mixture(
    indicators  = prep$X,
    n_classes   = n_classes,
    measurement = "lcga",
    predictors  = predictors,
    design      = design,
    family      = family,
    dispersion_structure = dispersion,
    inflation_design = inflation_design,
    ...
  )

  fit$growth <- list(
    model       = "lcga",
    family      = family,
    degree      = degree,
    time_scores = time_scores,
    time_labels = prep$time_labels,
    design      = design,
    coefficients = fit$mm$parameters$coefs,
    fitted      = .lcga_fitted(fit$mm),
    wave_missing = prep$wave_missing
  )
  if (family == "zip") {
    fit$growth$inflation_degree <- inflation_degree
    fit$growth$inflation_design <- inflation_design
    fit$growth$inflation <- fit$mm$parameters$inflation
    # One probability per class when it is constant; K x T when it moves.
    fit$growth$inflation_probability <- if (inflation_degree == 0L)
      .lcga_inflation(fit$mm)[, 1L] else .lcga_inflation(fit$mm)
  }
  if (family == "negbin") {
    fit$growth$overdispersion <- fit$mm$parameters$overdispersion
    fit$growth$dispersion     <- dispersion
  }
  class(fit) <- c("lcga", class(fit))
  fit$call <- match.call()
  fit
}

#' Trajectory Plot for a Latent Class Growth Model
#'
#' @description
#' Draws the estimated trajectory of each class on the response scale, with the
#' occasions on the x-axis — the figure an LCGA is read from, since the classes
#' *are* the trajectories — and the observed data of the cases assigned to each
#' class behind them.
#'
#' @param x An object returned by [`fit_lcga()`].
#' @param observed What of the observed data to draw: `"means"` (the observed
#'   mean at each occasion among cases modally assigned to the class, dotted),
#'   `"cases"` (individual trajectories, translucent — informative for a
#'   continuous or count outcome, much less so for a binary one) or `"none"`.
#' @param main Plot title.
#' @param class_labels Optional class labels for the legend.
#' @param colors Optional colour vector, recycled across classes.
#' @param ... Ignored.
#' @return `x`, invisibly.
#' @importFrom graphics matplot matlines axis legend
#' @export
plot.lcga <- function(x, observed = c("means", "cases", "none"), main = NULL,
                      class_labels = NULL, colors = NULL, ...) {
  observed <- match.arg(observed)
  g  <- x$growth
  K  <- x$n_components
  ft <- g$fitted

  cols   <- if (is.null(colors)) rep(.okabe_ito, length.out = K)
            else rep(colors, length.out = K)
  shapes <- rep(15:20, length.out = K)
  base   <- if (is.null(class_labels)) paste("Class", seq_len(K)) else class_labels
  labels <- .class_plot_labels(base, x$weights)

  obs  <- .growth_observed(x, observed)
  orng <- .growth_observed_range(obs)

  # A probability panel is always the full 0-1 range, so classes stay comparable
  # across figures. A rate is anchored at zero, because how close a class sits to
  # "no events" is the thing being read. A mean is anchored at nothing: forcing
  # zero in would squash every curve into a corner of an outcome measured around,
  # say, 100, which is why a continuous LCGA is drawn by plot.gmm().
  ylim <- switch(g$family,
                 binomial = c(0, 1),
                 poisson  = , zip = , negbin = range(c(0, ft, orng), na.rm = TRUE))

  matplot(g$time_scores, t(ft), type = "n", ylim = ylim, xaxt = "n", las = 1,
          bty = "l", xlab = "Occasion", ylab = x$mm$fam$scale_label,
          main = main %||% "Estimated class trajectories")
  .growth_draw_observed(obs, g$time_scores, cols)
  matlines(g$time_scores, t(ft), type = "b", pch = shapes, lty = 1, lwd = 2.5,
           col = cols)
  axis(1, at = g$time_scores, labels = g$time_labels)
  legend("topleft", legend = labels, col = cols, pch = shapes, lty = 1,
         lwd = 2, bty = "n", cex = 0.85)

  invisible(x)
}

#' Print a Fitted Latent Class Growth Model
#'
#' @description
#' Prints the design (occasions and time scores, the trajectory's shape and
#' link), each class's growth coefficients on the link scale, the fitted
#' trajectory on the response scale and, for a zero-inflated count, the
#' probability of a structural zero, then the usual mixture printout: fit
#' criteria, entropy and class sizes. [`growth_estimates()`] gives the same
#' estimates with standard errors.
#'
#' @param x An object returned by [`fit_lcga()`].
#' @param ... Passed to the next method.
#' @return `x`, invisibly.
#' @export
print.lcga <- function(x, ...) {
  g <- x$growth
  shape <- c("intercept only", "linear", "quadratic", "cubic")[
    min(g$degree + 1L, 4L)]
  cat("\n")
  cat("=========================================================\n")
  cat("           LATENT CLASS GROWTH ANALYSIS\n")
  cat("=========================================================\n")
  cat(sprintf("Occasions          : %d (time scores %s)\n",
              length(g$time_scores),
              paste(format(g$time_scores, trim = TRUE), collapse = ", ")))
  cat(sprintf("Trajectory         : %s, %s link\n", shape,
              switch(g$family, binomial = "logit", poisson = , zip = , negbin = "log")))
  if (any(g$wave_missing))
    cat(sprintf("Wave attrition     : %d case-occasions unobserved\n",
                sum(g$wave_missing)))

  cat("\nGROWTH COEFFICIENTS (link scale)\n")
  co <- g$coefficients
  dimnames(co) <- list(paste("Class", seq_len(nrow(co))), colnames(g$design))
  print(round(co, 3))

  cat(sprintf("\nFITTED TRAJECTORY (%s)\n", tolower(x$mm$fam$scale_label)))
  ft <- g$fitted
  dimnames(ft) <- list(paste("Class", seq_len(nrow(ft))), g$time_labels)
  print(round(ft, 3))

  if (!is.null(g$inflation_probability)) {
    ip <- g$inflation_probability
    if (is.matrix(ip)) {
      cat("\nZERO INFLATION (probability of a structural zero, by occasion)\n")
      dimnames(ip) <- list(paste("Class", seq_len(nrow(ip))), g$time_labels)
    } else {
      cat("\nZERO INFLATION (probability of a structural zero, constant over occasions)\n")
      ip <- matrix(ip, nrow = 1,
                   dimnames = list("Probability", paste("Class", seq_along(ip))))
    }
    print(round(ip, 3))
  }

  if (!is.null(g$overdispersion)) {
    od <- g$overdispersion
    if (identical(g$dispersion, "class")) {
      cat("
OVERDISPERSION (alpha, variance = mean + alpha mean^2; per class)
")
      od <- matrix(od[, 1L], nrow = 1,
                   dimnames = list("Alpha", paste("Class", seq_len(nrow(od)))))
    } else {
      cat("
OVERDISPERSION (alpha, variance = mean + alpha mean^2; per occasion, shared by the classes)
")
      od <- matrix(od[1L, ], nrow = 1, dimnames = list("Alpha", g$time_labels))
    }
    print(round(od, 3))
  }

  NextMethod()
}
