# ==============================================================================
# Newton-type finish after EM
# ==============================================================================
#
# EM climbs quickly while the classes are sorting themselves out and then slows
# to a crawl, and it crawls hardest exactly where categorical models most often
# end up: an optimum with some response probabilities at 0 or 1. The logits of
# those cells head to infinity, the likelihood is nearly flat along them, and
# the fraction of missing information that governs EM's rate approaches one in
# the directions coupled to them. On a four-class binary LCA with a class
# membership regression (N = 1373) the EM increment was still about 2e-6 per
# iteration two thousand iterations past the point where the classes had
# settled, and EM needed 45,000 iterations to meet an absolute rule of 1e-12.
#
# A stopping rule on the change in the log-likelihood cannot tell that crawl
# from convergence. The package's rule stops once a step gains less than
# `abs = 1e-6` or a relative 1e-8, which at |LL| ~ 4000 is ~4e-5 a step, and on
# the benchmark fits that left the reported optimum 0.002-0.019 below the
# maximum: enough to move a classification table by 2e-3 and a three-step
# estimate built on it by a few hundredths (internal/RECORDS.md, "Ridge
# convergence diagnosis").
#
# The remedy is the standard one: let EM find the basin, then finish with a
# Newton-type method, whose rate does not depend on the missing information,
# and judge convergence on the gradient rather than on the size of the last
# step. Here that is BHHH (Berndt, Hall, Hall and Hausman, 1974): Newton steps
# with the curvature taken as the outer product of the case-level scores, on
# the model's own packed parameter vector (the unconstrained packing
# R/step3_variance.R and R/lta_core.R already use for standard errors), on the
# same penalised objective EM climbs.
#
# The two details that decide whether the finish lands where EM would have:
#
#   * The curvature must be the data's. Near these optima some directions carry
#     almost no information at all, and a small interior maximum can sit on
#     one of them: a class-by-item logit at -9 with a standard error of 249,
#     worth 1e-5 of log-likelihood over the boundary. BFGS starts from an
#     identity curvature, and its line search carried such a coordinate from
#     -7 to -107 in one step, past the maximum and onto the boundary, where the
#     gradient vanishes and nothing brings it back; long EM runs, and Newton on
#     the observed information, both stop at -9. The outer product of scores is
#     the empirical information, costs no more than the gradient, and makes
#     the step along such a direction as small as the data say it should be.
#     The scores come from one E-step wherever the model's families have them
#     (R/qn_scores.R, every fit_mixture() model but the growth models; the LTA
#     score blocks for fit_lta()), and from central differences, at 2p
#     passes over the data, otherwise.
#   * Steps are also capped at one unit in any coordinate, and a coordinate
#     that crosses |15| is taken to be heading for the boundary: it is sent to
#     |25| (a probability of 1e-11, the box R/lta_core.R's polish uses) and held
#     there. At |25| its remaining contribution is below 1e-8 of log-likelihood
#     at any sample size fitted here, and a free coordinate there only makes
#     the curvature singular. Only probabilities and rates have such a
#     boundary; the coordinates of a continuous or count model are tagged by
#     kind (.qn_wall_hit()) and a mean or a variance is never walled.
#
# Measured from each fit's own EM winner, the finish reaches the fully
# converged maximum -- the one long EM runs reach -- on every benchmark fit, in
# seconds rather than the tens of thousands of iterations EM would need
# (RECORDS.md, same entry).
#
# The crawl is not a categorical peculiarity. A Gaussian growth mixture with
# missing waves stopped 0.017 short under the same rule, its growth means off
# in the second decimal, and continuous, count, mixed, outcome and
# multiple-group fits all sat short of the maximum by amounts that moved
# reported parameters in the third or fourth decimal (RECORDS.md, "Part 53").
# So the finish covers every model the package fits: each measurement and
# structural model describes its own parameters (R/qn_pack.R), and a model
# left to its own optimiser would be named in .qn_refused with the reason.

# Past this, on the logit scale, a coordinate is sent to `.qn_edge` and held.
.qn_wall <- 15
.qn_edge <- 25

# The largest change any coordinate may take in one step.
.qn_radius <- 1

# The iterations stop when every free gradient component is below `gtol_stop`
# per unit of case weight, when every step along the search direction would
# lower the objective, or at `maxit`. The rule is on the gradient, not on the gain:
# BHHH converges linearly, and near the maximum its steps gain less than the
# objective's own rounding (1e-12 at |LL| = 1e4, often exactly 0) while the
# parameters are still moving. A rule on the gain at 1e-15 of the
# objective stopped a three-step LTA with its estimates 1e-7 from the maximum,
# and one iteration's difference in where it stopped moved them by that much
# between a data set and the same data with every case duplicated; on the
# gradient the two agree to 1e-11. Relative to the case weight, so that
# duplication, which doubles the gradient, stops at the same point (the step
# is already invariant to it, the outer product doubling with the gradient).
# With an analytic gradient the rule is 1e-12; a central-difference gradient
# is only good to ~1e-7 at |LL| ~ 4000, so it gets 1e-9 (1.4e-6 at N = 1373).
.qn_gtol_stop    <- 1e-12
.qn_gtol_stop_fd <- 1e-9

# A fit whose finish ends with every free gradient component below this, per
# unit of case weight, is reported as converged, whether or not EM met its own
# rule first: EM's iteration cap is a statement about EM, not about where the
# fit ended up.
.qn_gtol <- 1e-6

# When BHHH crawls, the finish switches to the exact curvature. BHHH converges
# linearly, at a rate set by how well the outer product of scores stands in for
# the objective's curvature. On most fits that is well, and the finish ends in
# ten to fifty iterations. Along a flat ridge it is not. A five-class, four-group
# model with every item free by group (256 parameters) shrank its gradient by a
# factor of 0.999 per BHHH iteration, stopped at the iteration cap 0.0015 below
# its maximum, and had spent 330 s getting there. Its exact Hessian was negative
# definite from where the finish started, and ten Newton steps on it reached
# the maximum (RECORDS.md, "Part 57 graded").
#
# So a finish still running at iteration `.qn_newton_after` builds the Hessian
# by differencing the analytic gradient (2p gradient passes) and takes Newton
# steps on it. It keeps that curvature for as long as each step is taken at
# full length and gains at least `.qn_newton_keep` of what the quadratic model
# predicts. Otherwise it goes back to BHHH, and tries once more no sooner than
# `.qn_newton_after` iterations later, `.qn_newton_hessians` Hessians in all.
# A Hessian that is not negative definite is not used. The switch is made only
# when the scores are analytic: with differenced scores, a differenced gradient
# is too rough to difference again. Everything a Newton step does besides
# choosing its direction -- the radius, the line search, the wall -- is the
# BHHH step's. A finish that converges before iteration 100 never reaches the
# switch and is unchanged. On 160 simulated data sets over thirteen model
# families, the finishes that ran past 100 BHHH iterations held 87% of the
# finish time and every shortfall above 1e-10. On those, the switch cut the
# time 2.9-fold at the median and left no finish more than 1e-6 from its
# maximum, where BHHH alone had left some 5e-4 short; none was slower by more
# than 20% and a second (RECORDS.md, "Part 58 round 3").
#
# An emission may set its own schedule by carrying `qn_curvature` (`after`,
# `hessians`, and `modified`, which takes the modified Newton step where the
# exact curvature is not negative definite instead of setting it aside). The
# binary growth mixture does (R/gmm_binary.R). The continuous growth mixture
# with free class covariances (R/structured_normal.R) carries the curvature
# itself (`information`, built in closed form from one pass over the data rather
# than by 2p differenced gradients, .qn_sn_hessian_hook()), and with it
# `refresh`, which rebuilds the curvature at every point a Newton step reaches
# instead of keeping the first, and `radius`, its own cap on a step. `rearm`
# tries the curvature again that many iterations after a coordinate is walled
# and sets it aside when a step gains half again what it predicts (a
# coordinate still running to its wall); the multiple-group two-step's step 2
# runs it (.qn_twostep_curvature). Every other model runs the schedule above.
.qn_newton_after    <- 100L
.qn_newton_hessians <- 2L
.qn_newton_keep     <- 0.1

# The schedule of a multiple-group two-step's step 2 (.qn_finish_mixture_once()):
# the exact curvature from iteration 3, and again one iteration after each
# coordinate reaches the wall (`rearm`, .qn_finish()). Graded on eight
# simulated sets (RECORDS.md, "The group two-step with an outcome: the Newton
# finish"). Iteration 3 since that curvature is in closed form: on those
# sets a continuous outcome's finish took 4 iterations against 7-11 from
# iteration 10, at the same or a higher log-likelihood on every set; from
# iteration 1 one set stopped 8e-6 short (RECORDS.md, "The group two-step
# with an outcome: closed-form step-2 information").
.qn_twostep_curvature <- list(after = 3L, rearm = 1L)

# The finish's iteration budget. A finish that spends it without converging
# was crawling a ridge from too far off, and the LTA search hands it back to
# EM (fit_lta()).
.qn_maxit <- 500L

# EM iterations a two-step's step 2 runs before the finish takes over. Its
# measurement model is held fixed and it has one start, step 1's own solution,
# so EM is only walking it into the structural maximum the finish would reach
# anyway, at ~0.3 s an iteration on the ENPOL joint models: 31 iterations there
# against a finish of nine. Handed over after five, the finish reaches the
# same maximum (RECORDS.md, "Part 74 row 19, second pass").
.lta_twostep_em_iter <- 5L

# The same hand-over for a multiple-group fit's two-step with an outcome
# (R/stepwise.R), after which .qn_twostep_curvature finishes it. Thirty, not
# five: from five the finish ran 18-30 iterations on the small sets against
# 4-7 from EM's own end, and on 30,000 cases the step took 12.0 s from
# thirty against 15.1 s from EM's end (90 iterations), at the same maximum
# (RECORDS.md, "The group two-step with an outcome: the Newton finish").
.group_twostep_em_iter <- 30L

.qn_fd_grad <- function(f, par) {
  h <- 1e-5 * pmax(1, abs(par))
  vapply(seq_along(par), function(i) {
    a <- par; a[i] <- a[i] + h[i]
    b <- par; b[i] <- b[i] - h[i]
    (f(a) - f(b)) / (2 * h[i])
  }, numeric(1))
}

# The same central differences, returning the diagonal second differences
# too: the points are the ones the gradient already evaluates, so the
# curvature costs one more evaluation in all.
.qn_fd_grad2 <- function(f, par) {
  h  <- 1e-5 * pmax(1, abs(par))
  f0 <- f(par)
  r  <- vapply(seq_along(par), function(i) {
    a <- par; a[i] <- a[i] + h[i]
    b <- par; b[i] <- b[i] - h[i]
    fa <- f(a); fb <- f(b)
    c((fa - fb) / (2 * h[i]), (fa - 2 * f0 + fb) / h[i]^2)
  }, numeric(2))
  list(g = r[1L, ], h = r[2L, ])
}

# Case-level scores of `case_ll` by central differences, for the coordinates
# `idx` only: an n x length(idx) matrix.
#
# A point may sit next to where the model stops existing -- a growth mixture
# whose Psi is outside the PSD cone, a hair from where some Sigma_k stops being
# positive definite, reads NaN past it (log_likelihood.structured_normal()).
# A difference that crosses there is taken one-sided from the side that
# exists, and a coordinate with neither side scores 0, so the step does not
# move it.
.qn_fd_scores <- function(case_ll, par, idx, h = NULL) {
  if (is.null(h)) h <- 1e-5 * pmax(1, abs(par[idx]))
  l0 <- NULL
  S <- vapply(seq_along(idx), function(m) {
    a <- par; a[idx[m]] <- a[idx[m]] + h[m]
    b <- par; b[idx[m]] <- b[idx[m]] - h[m]
    la <- case_ll(a); lb <- case_ll(b)
    oka <- all(is.finite(la)); okb <- all(is.finite(lb))
    if (oka && okb) return((la - lb) / (2 * h[m]))
    if (is.null(l0)) l0 <<- case_ll(par)
    if (oka) (la - l0) / h[m] else if (okb) (l0 - lb) / h[m] else
      numeric(length(l0))
  }, numeric(length(case_ll(par))))
  matrix(S, ncol = length(idx))
}

# What each coordinate of a packed vector is, which decides whether the wall
# applies to it:
#
#   logit    a log-ratio of probabilities (response probabilities, class
#            sizes, class-membership and categorical-outcome coefficients),
#            whose boundary is at either infinity;
#   log_pos  the log of a rate that can reach zero (a Poisson rate), whose
#            boundary is at minus infinity only;
#   scale    the log of a standard deviation, or of a Cholesky diagonal. Its
#            boundary is a degenerate optimum, not a cell at 0 or 1, and it is
#            never walled: a finish that shrinks one is refused instead (see
#            .qn_scale_collapsed());
#   logodds  a log-odds the model itself holds inside an edge of its own
#            (`.bg_edge`, the binary growth trajectory at its anchor
#            occasions, R/gmm_binary.R). The finish moves it freely up to
#            that edge, never past it, and holds it once there: a class
#            whose curve is close to a step climbs along such a coordinate
#            with every other parameter moving with it, which EM does at a
#            crawl and a held coordinate stops altogether. Anywhere else (the
#            standard errors) it is walled as a logit is;
#   variance a residual variance carried as itself once it may cross zero
#            (`theta_nat`, .sn_to_natural()). Moved and never walled exactly
#            as `free`; the tag exists for the robust standard errors, whose
#            meat takes the variance prior's curvature on the precision scale
#            (.reported_vcov_core(), R/gmm_se.R);
#   free     anything else -- a mean, a growth coefficient, a regression slope.
#
# A packing that says nothing is all `logit`, which is what every coordinate of
# the categorical fits the finish was first built for is.
#
# `reach` moves a logit's wall outwards, coordinate by coordinate: a
# threshold that a random intercept shifts by up to `reach` across the nodes
# that carry mass is still inside the data at |15 + reach| (.qn_lta_ri_reach()),
# and only past that is it heading for a boundary at every node. Zero
# everywhere else.
.qn_wall_hit <- function(x, kind, finish = FALSE, reach = 0) {
  lo <- kind == "logodds"
  ((kind == "logit" | (lo & !finish)) & abs(x) - reach > .qn_wall) |
    (lo & finish & abs(x) >= .bg_edge) | (kind == "log_pos" & x < -.qn_wall)
}

# Where a held coordinate is sent, and the projection of a step onto the
# logodds coordinates' edge.
.qn_edge_of <- function(kind, reach = 0)
  ifelse(kind == "logodds", .bg_edge, .qn_edge + reach)
.qn_project <- function(x, kind) {
  lo <- kind == "logodds"
  if (any(lo)) x[lo] <- pmin(pmax(x[lo], -.bg_edge), .bg_edge)
  x
}

# The largest fall in a `scale` coordinate the finish may make: log(10), a
# variance divided by 100. The finish starts at a converged EM solution, and a
# genuine move from there is a small correction; a standard deviation falling
# by an order of magnitude is the likelihood's spike at a collapsed variance,
# which EM had been kept out of. The same 1% ratio .gaussian_boundary()
# (R/gaussian_boundary.R) reads as collapse.
.qn_scale_drop <- log(10)

.qn_scale_collapsed <- function(par0, par, kind) {
  s <- which(kind == "scale")
  length(s) > 0L && any(par[s] < par0[s] - .qn_scale_drop)
}

# The same refusal for a growth mixture, whose Psi is packed as its elements
# (tagged `free`, since they may go negative) and so escapes the rule above. A
# class whose Sigma_k = Lambda Psi_k Lambda' + Theta_k loses 99% of its
# smallest eigenvalue is heading for the spike, not crossing the PSD cone:
# with priors off, a class of cases sharing one first-wave score, a residual
# variance at its floor and an intercept variance at zero gained 7 units of
# log-likelihood that way, with its gradient at 3e6 (RECORDS.md, Part 54 A2).
.qn_sigma_collapsed <- function(mm0, mm1) {
  if (!inherits(mm0, "structured_normal") || !length(mm0$r_cols)) return(FALSE)
  ev <- function(mm, k) min(eigen(.sn_sigma(mm, k), symmetric = TRUE,
                                  only.values = TRUE)$values)
  any(vapply(seq_len(mm0$n_components), function(k)
    ev(mm1, k) < exp(-2 * .qn_scale_drop) * ev(mm0, k), logical(1)))
}

# The finish. `case_ll(par)` is the per-row log-likelihood, `w` the row
# weights, `prior(par)` the log-prior (0 when there is none), and
# `scores(par, idx)` the unweighted per-row scores for the coordinates `idx`
# (central differences of `case_ll` when not supplied). `kind` tags each
# coordinate (see .qn_wall_hit()); `fixed` names coordinates that are held
# where they are -- the measurement block of a two-step or three-step fit.
# `prior_grad(par)`, when supplied, returns the prior's gradient `g` and
# diagonal second derivatives `h` over every coordinate; central differences
# of `prior` otherwise. Returns NULL when nothing is free or the start is not finite, so every
# caller can fall back to the EM solution.
.qn_finish <- function(case_ll, w, par0, prior = function(p) 0,
                       scores = NULL, gtol_stop = .qn_gtol_stop,
                       maxit = .qn_maxit, kind = NULL, fixed = integer(0),
                       prior_grad = NULL, curvature = NULL, reach = NULL) {
  analytic <- !is.null(scores)
  newton_after <- curvature$after %||% .qn_newton_after
  newton_hess  <- curvature$hessians %||% .qn_newton_hessians
  modified     <- isTRUE(curvature$modified)
  refresh      <- isTRUE(curvature$refresh)
  radius       <- curvature$radius %||% .qn_radius
  rearm        <- curvature$rearm
  if (is.null(scores)) {
    # Differenced scores, at steps sized once, at the start, to each
    # coordinate's own standard error where 1e-5 is over a tenth of one (a
    # slope on a covariate in large units; .fd_refine_loop(), R/utils.R).
    # Elsewhere the steps are the usual relative ones.
    i0 <- seq_along(par0)
    S0 <- .qn_fd_scores(case_ll, par0, i0)
    hs <- .fd_refine_loop(1e-5 * pmax(1, abs(par0)),
                          info = function() colSums(w * S0^2),
                          redo = function(hn, r) S0 <<- .qn_fd_scores(case_ll, par0, i0, hn))
    sized <- hs < 1e-5 * pmax(1, abs(par0))
    scores <- if (!any(sized)) function(p, idx) .qn_fd_scores(case_ll, p, idx)
    else function(p, idx) .qn_fd_scores(case_ll, p, idx,
      ifelse(sized[idx], hs[idx], 1e-5 * pmax(1, abs(p[idx]))))
  }
  kind   <- kind %||% rep("logit", length(par0))
  reach  <- reach %||% numeric(length(par0))
  value  <- function(p) {
    v <- sum(w * case_ll(p)) + prior(p)
    if (is.finite(v)) v else -Inf
  }
  x  <- par0
  fx <- value(x)
  if (!is.finite(fx)) return(NULL)
  sw <- sum(w)
  free <- setdiff(which(is.finite(x) & !.qn_wall_hit(x, kind, TRUE, reach)),
                  fixed)
  if (!length(free)) return(NULL)

  # Coordinates already past the wall go to the edge, if that does not cost.
  to_edge <- function(x, fx, idx) {
    e <- x
    e[idx] <- sign(x[idx]) * .qn_edge_of(kind[idx], reach[idx])
    fe <- value(e)
    if (fe >= fx) list(x = e, fx = fe) else list(x = x, fx = fx)
  }
  held <- setdiff(seq_along(x), c(free, fixed))
  if (length(held)) { r <- to_edge(x, fx, held); x <- r$x; fx <- r$fx }

  # The gradient at any point, for differencing into the exact curvature.
  grad_at <- function(p) {
    gp <- if (is.null(prior_grad)) {
      fr <- function(v) { q <- p; q[free] <- v; prior(q) }
      .qn_fd_grad2(fr, p[free])$g
    } else prior_grad(p)$g[free]
    colSums(scores(p, free) * w) + gp
  }
  H <- NULL; H_free <- NULL
  n_hess <- 0L; next_hess <- newton_after

  # `curvature$stall`, where an emission carries it, also stops the finish
  # once its last `stall$iter` iterations together gained less than one EM
  # iteration may gain when EM declares convergence (`stall$abs`, or
  # `stall$rel` of the objective, the larger): the objective has stopped
  # moving by EM's own standard, whatever the gradient's max-norm says. A
  # second-order growth mixture asks for it. At a maximum with a class nearly
  # flat in one direction, that norm is set by the coordinates along the flat
  # direction and falls by a few percent an iteration, while each iteration
  # still gains just more than the rounding and so never trips the rule
  # below: the book K 4 finish ran 451 iterations and 1454 s to gain 8.8e-5
  # in all, 7.1e-5 of it in its first 12 (RECORDS.md, "Second-order fits on
  # floor data: where the book CV time went").
  stall <- curvature$stall
  fx_at <- numeric(0)
  it <- 0L
  g  <- NULL
  best_g <- Inf
  stale  <- 0L
  a_last <- 1
  repeat {
    it <- it + 1L
    S  <- scores(x, free)
    gp <- if (is.null(prior_grad)) {
      fr <- function(v) { p <- x; p[free] <- v; prior(p) }
      .qn_fd_grad2(fr, x[free])
    } else {
      a <- prior_grad(x)
      list(g = a$g[free], h = a$h[free])
    }
    g  <- colSums(S * w) + gp$g
    # A score that is not a number (a cell whose probability has reached
    # exactly 0 or 1 at a constrained point) gives no direction to step in:
    # the finish stops at the point it has, which is never worse than where
    # it started.
    if (!all(is.finite(g))) break
    if (max(abs(g)) < gtol_stop * sw || it > maxit) break
    # Ten steps in a row that gained no more than the rounding and left the
    # gradient no smaller: the point is as good as the arithmetic allows. A
    # measurable gain resets the count, since the max-norm of the gradient is
    # not monotone along the way (a cell reaching the wall reshapes it).
    if (max(abs(g)) < best_g) { best_g <- max(abs(g)); stale <- 0L }
    else if ((stale <- stale + 1L) >= 10L) break
    if (!is.null(stall)) {
      fx_at[it] <- fx
      if (it > stall$iter &&
          fx - fx_at[it - stall$iter] < max(stall$abs, stall$rel * abs(fx))) break
    }

    # The curvature is the data's outer product of scores plus the prior's
    # own, which the scores know nothing about. Most priors here are a few
    # pseudo-observations and add little, but the variance prior's curvature
    # in a log standard deviation grows as s^2 / sigma^2, and a class variance
    # far below the item's marginal -- a ceiling effect -- is where it
    # decides the direction: without it the step points along the data's
    # curvature alone, the line search rejects it, and the finish stalls with
    # the gradient far from zero (a free-variance profile model, RECORDS.md,
    # Part 53). Its diagonal, from the differences above, is enough: every
    # measurement prior is separable across parameters. With the priors off
    # it is exactly zero and the step is unchanged.
    #
    # Past `.qn_newton_after` iterations the curvature is the exact one instead
    # (see `.qn_newton_after` above), once it has been found to be negative
    # definite, or, where the emission asks for it (`curvature$modified`),
    # whatever its sign; the eigenvalue floor, the radius and everything after
    # are the same for both.
    if (is.null(H) && analytic && n_hess < newton_hess &&
        it >= next_hess) {
      n_hess <- n_hess + 1L
      info <- curvature[["information"]]
      Hn <- if (is.function(info)) info(x, free)
      if (is.null(Hn)) {
        # Steps of 1e-5, or a hundredth of a standard error by the scores'
        # own information where 1e-5 is over a tenth of one (a slope on a
        # covariate in large units; .fd_refine_steps(), R/utils.R).
        hn <- .fd_refine_steps(rep(1e-5, length(free)), colSums(S^2 * w))
        Hn <- vapply(seq_along(free), function(i) {
          e <- rep(0, length(x)); e[free[i]] <- hn[i]
          (grad_at(x + e) - grad_at(x - e)) / (2 * hn[i])
        }, numeric(length(free)))
        Hn <- -(Hn + t(Hn)) / 2
      }
      lam_n <- if (all(is.finite(Hn)))
        eigen(Hn, symmetric = TRUE, only.values = TRUE)$values
      if (!is.null(lam_n) && min(lam_n) > 0) {
        H <- Hn; H_free <- free
      } else if (!is.null(lam_n) && modified) {
        ev <- eigen(Hn, symmetric = TRUE)
        # The modified Newton step (Nocedal & Wright, 2006, sec. 3.4): the
        # exact curvature with each eigenvalue replaced by its size, so the
        # step is an ascent direction that still follows the surface's shape.
        lv <- pmax(abs(ev$values), 1e-8 * max(abs(ev$values)))
        H <- ev$vectors %*% (lv * t(ev$vectors)); H_free <- free
      } else {
        next_hess <- it + newton_after
      }
    }
    newton <- !is.null(H)
    if (newton) {
      keep <- match(free, H_free)
      B <- H[keep, keep, drop = FALSE]
    } else {
      B <- crossprod(S * sqrt(w))
      diag(B) <- diag(B) + pmax(-gp$h, 0)
    }
    # A coordinate whose curvature is over a million times the median (a
    # slope on a covariate in large units) is scaled down to that bound
    # before solving and back after, so that it does not set the eigenvalue
    # floor below and push every ordinary direction under it. Only those:
    # a nearly flat coordinate (a class running off along a ridge) keeps
    # the floor's damping, without which its step takes the whole radius
    # and the climb stalls. An ordinary fit's step is unchanged.
    db <- abs(diag(B))
    cap <- 1e6 * stats::median(db[db > 0])
    sb <- rep(1, length(db))
    big <- is.finite(db) & is.finite(cap) & db > cap
    sb[big] <- sqrt(db[big] / cap)
    if (!all(is.finite(B))) break
    e  <- eigen(B / outer(sb, sb), symmetric = TRUE)
    lam <- pmax(e$values, 1e-10 * max(e$values, 1e-300))
    d  <- as.vector(e$vectors %*% (crossprod(e$vectors, g / sb) / lam)) / sb
    big <- max(abs(d))
    if (big > radius) d <- d * radius / big

    # A step is judged on its gain summed case by case, not on the difference
    # of two totals. Near the maximum a Newton step along a coordinate with a
    # large curvature -- a Gaussian mean in a big class -- gains ~1e-15, below
    # the rounding of a total of |LL| ~ 1e4 (~2e-12), and differencing the
    # totals then reads it as a loss as often as a gain: the line search halves
    # it to nothing and the iterations stall there with the gradient stuck
    # (RECORDS.md, Part 53: a Gaussian LTA). The per-case differences are small
    # numbers whose sum keeps that gain. Even that sum is exact only to the
    # rounding of its terms, ~eps * sum(w |l_i|), and at the last few Newton
    # steps the true gain is that small: a step within it is taken, since it
    # can cost no more than that, and the gradient is what then says whether
    # the finish is still getting anywhere (below). Without the allowance a
    # three-step fit and the same fit on duplicated data stopped at gradients
    # 1e-8 and 5e-7, their estimates 7e-9 apart.
    lx <- case_ll(x)
    px <- prior(x)
    noise <- 4 * .Machine$double.eps * (sum(w * abs(lx)) + abs(px))
    # The step taken is the longest of 1, 1/2, 1/4, ... that is accepted. A
    # BHHH step's search starts from twice the last accepted length and climbs
    # while it is accepted, or halves until it is: the same length the search
    # down from 1 finds wherever every length below an accepted one is accepted
    # too, in two or three trials rather than the six or eight it takes from 1
    # along a curved ridge, where the accepted length sits at 1/64 to 1/256 for
    # hundreds of iterations (RECORDS.md, "The LTA finish on a flat ridge"). A
    # Newton step is tried whole first, as before.
    try_at <- function(a) {
      xn <- x
      xn[free] <- x[free] + a * d
      xn <- .qn_project(xn, kind)
      ln <- case_ll(xn)
      pn <- prior(xn)
      list(a = a, xn = xn, gain = sum(w * (ln - lx)) + (pn - px),
           fn = sum(w * ln) + pn)
    }
    ok <- function(s) is.finite(s$fn) && is.finite(s$gain) && s$gain >= -noise
    s <- try_at(if (newton) 1 else min(1, 2 * a_last))
    if (ok(s)) {
      while (s$a < 1) {
        u <- try_at(2 * s$a)
        if (!ok(u)) break
        s <- u
      }
    } else repeat {
      if (s$a / 2 < 1e-10) { s$a <- s$a / 2; break }
      s <- try_at(s$a / 2)
      if (ok(s)) break
    }
    a <- s$a; xn <- s$xn; gain <- s$gain; fn <- s$fn
    a_last <- if (a < 1e-10) 1 else a
    if (is.finite(gain) && gain > noise) stale <- 0L
    # The exact curvature is kept while its steps are taken whole and gain
    # what its quadratic model says they should.
    # Under `rearm`, a step that gains well over what the model says (half
    # again) is also set aside: some coordinate is still running to its wall,
    # where the kept curvature overstates the surface's and shrinks each step
    # along it, and BHHH's full-radius steps take it there instead.
    if (newton && (a < 1 || !is.finite(gain) ||
                   gain < .qn_newton_keep * 0.5 * sum(g * d) ||
                   (!is.null(rearm) && gain > 1.5 * 0.5 * sum(g * d) &&
                      gain > noise))) {
      H <- NULL
      next_hess <- it + newton_after
    } else if (newton && refresh) {
      # A curvature cheap enough to rebuild is rebuilt at the new point.
      H <- NULL
      next_hess <- it + 1L
    }
    # A step that no longer moves any coordinate beyond its last few digits
    # leaves the point where it is, and so would every step after it -- unless
    # it was a Newton step, and BHHH now takes over.
    if (a < 1e-10 ||
        max(abs(xn - x)) <= 1e-14 * max(1, max(abs(x[free])))) {
      if (newton && is.null(H)) next
      break
    }

    hit <- free[.qn_wall_hit(xn[free], kind[free], TRUE, reach[free])]
    if (length(hit)) {
      r <- to_edge(xn, fn, hit); xn <- r$x; fn <- r$fx
      free <- setdiff(free, hit)
      if (!length(free)) { x <- xn; fx <- fn; break }
      # `rearm`: the exact curvature is tried again this many iterations
      # after a coordinate is walled, with one more Hessian allowed. Before
      # the wall, the coordinate running to it makes the curvature nearly
      # singular along it; once it is held the rest is an ordinary interior
      # maximum.
      if (!is.null(rearm) && analytic) {
        H <- NULL
        next_hess   <- it + rearm
        newton_hess <- max(newton_hess, n_hess + 1L)
      }
    }
    x  <- xn
    fx <- fn
  }
  # A walled coordinate is at a maximum only if the objective rises toward
  # the wall there (the Karush-Kuhn-Tucker condition at a bound): a gradient
  # pointing back inside says the edge is not the maximum along it, and a
  # point that stops there has not converged, whatever the free gradient
  # says. The free coordinates alone used to decide the flag, so a cell
  # walled where the data wanted an interior value reported convergence
  # (OPEN-ITEMS "The finish's `converged` flag ignores walled coordinates").
  walled <- setdiff(seq_along(x), c(free, fixed))
  walled <- walled[is.finite(x[walled]) & x[walled] != 0]
  wall_pull <- 0
  if (length(walled)) {
    gw <- tryCatch({
      gp_w <- if (is.null(prior_grad)) {
        fr <- function(v) { p <- x; p[walled] <- v; prior(p) }
        .qn_fd_grad2(fr, x[walled])$g
      } else prior_grad(x)$g[walled]
      colSums(scores(x, walled) * w) + gp_w
    }, error = function(e) rep(0, length(walled)))
    inward <- -sign(x[walled]) * gw
    wall_pull <- max(0, inward[is.finite(inward)])
  }
  list(par = x, value = fx,
       max_gradient = if (length(free)) max(abs(g)) else 0,
       converged = (!length(free) || max(abs(g)) < .qn_gtol * sw) &&
         wall_pull < .qn_gtol * sw,
       wall_gradient = wall_pull,
       iterations = it, n_held = length(x) - length(free),
       n_walled = length(x) - length(free) - length(fixed),
       n_hessian = n_hess)
}

# Which of several EM solutions to finish. The restart that EM ranked first is
# not always the one with the highest maximum: restarts are stopped at
# different points of their crawl, so two basins within a few hundredths of
# each other can swap order once both are finished. Candidates within `band`
# of the best are finished in rank order, at most `max_finish` of them, and one
# is skipped when it is the same solution as one already taken. "Same" is read
# off the per-case log-likelihoods, which do not depend on how the classes are
# labelled: on the benchmark that calibrated this, restarts converging to one
# maximum differed by at most 0.006 per case before finishing, and the nearest
# distinct maximum by 0.02 (RECORDS.md, "Ridge convergence diagnosis").
.qn_pick <- function(scores, signatures, weights, band = 0.05,
                     max_finish = 3L, same = .qn_same) {
  ord  <- order(scores, decreasing = TRUE)
  ord  <- ord[scores[ord] >= scores[ord[1L]] - band]
  keep <- integer(0)
  for (i in ord) {
    if (length(keep) >= max_finish) break
    dup <- any(vapply(keep, function(j)
      .qn_same_solution(signatures[[i]], signatures[[j]], weights, same),
      logical(1)))
    if (!dup) keep <- c(keep, i)
  }
  keep
}

# Two solutions are the same when their per-case log-likelihoods differ by less
# than `.qn_same` per case, weighted. See .qn_pick() for the calibration.
.qn_same <- 0.01
.qn_same_solution <- function(a, b, weights, same = .qn_same)
  sum(weights * abs(a - b)) / sum(weights) < same

# How many of a search's restarts found the reported solution. EM stops each
# restart somewhere on its crawl, and the finish then takes the winner on to
# the maximum, so restarts on that one peak end hundredths of a unit apart and
# below the value reported: compared on their scores they read as different
# solutions ("replicated 1 of 101" on a peak two of them reached). The per-case
# signature does not move that much on the crawl. Restarts on one peak sat
# within 0.0094 per case of the finished maximum, and the nearest other peak at
# 0.034 or more, on five data sets (RECORDS.md, "Part 60 W0").
#
# A restart also counts when it matches `origin`, the EM end point the winner
# was finished from. That is the same peak by construction, and it is the only
# match available when the finish has to leave EM's parameter space to reach
# the maximum: a growth mixture whose Psi maximum lies outside the PSD cone,
# which EM can only approach. There EM stops at the cone's edge and the finish
# moves every case by 0.05 on average (RECORDS.md, Part 54 A2), five times the
# same-solution band, so against the finished winner alone every search read
# "found by 0 of 50".
#
# NULL when any restart carries no signature of the winner's length, so the
# caller can fall back to comparing scores.
.qn_n_replicated <- function(signatures, winner, weights, origin = NULL) {
  n <- length(winner)
  if (!n || length(weights) != n ||
      !all(vapply(signatures, length, integer(1)) == n)) return(NULL)
  if (length(origin) != n) origin <- NULL
  sum(vapply(signatures, function(s)
    .qn_same_solution(s, winner, weights) ||
      (!is.null(origin) && .qn_same_solution(s, origin, weights)),
    logical(1)))
}

# ------------------------------------------------------------------------------
# What the finish does not reach, and why
# ------------------------------------------------------------------------------

# Every model the package fits is either taken to the maximum by the finish or
# named here with the reason it is not. The coverage test reads this list, so
# a class that is neither packable nor listed fails it. Empty since the last
# entry, the ordinal random intercept, was finished (.qn_lta_ri_finished()).
.qn_refused <- character(0)

# ------------------------------------------------------------------------------
# fit_mixture()
# ------------------------------------------------------------------------------

# The packed vector of a fit and how to read it back: the measurement model,
# then the pooled class sizes unless the structural model supplies the class
# probabilities itself, then the structural model. NULL where any part has no
# packing (R/qn_pack.R).
.qn_mixture_layout <- function(model_state, Y) {
  has_sm   <- !is.null(Y) && !is.null(model_state$sm)
  sm_probs <- has_sm && .supplies_class_probs(model_state$sm)
  K  <- model_state$n_components
  pm <- .qn_pack_mm(model_state$mm)
  if (is.null(pm)) return(NULL)
  parts <- list(mm = pm)
  if (!sm_probs) {
    wts <- pmax(model_state$weights, 1e-12)
    parts$weights <- .qn_part(log(wts[-K] / wts[K]), "logit")
  }
  if (has_sm) {
    ps <- .qn_pack_sm(model_state$sm)
    if (is.null(ps)) return(NULL)
    parts$sm <- ps
  }
  len <- vapply(parts, .qn_len, integer(1))
  end <- cumsum(len)
  idx <- Map(function(e, l) seq_len(l) + e - l, end, len)
  pk  <- .qn_join(parts)
  list(par = pk$par, kind = pk$kind, idx = idx, has_sm = has_sm,
       sm_probs = sm_probs)
}

.qn_mixture_unpack <- function(model_state, lay, par) {
  st <- model_state
  # A frozen block is carried over as it is, not rebuilt from its packing,
  # whose round trip is exact only to the last bit.
  frozen <- model_state$frozen
  if (!"mm" %in% frozen) st$mm <- .qn_unpack_mm(st$mm, par[lay$idx$mm])
  if (!is.null(lay$idx$weights) && !"weights" %in% frozen) {
    lr <- c(par[lay$idx$weights], 0)
    lr <- lr - max(lr)
    st$weights <- exp(lr) / sum(exp(lr))
  }
  if (lay$has_sm) st$sm <- .qn_unpack_sm(st$sm, par[lay$idx$sm])
  st
}

.qn_mixture_supported <- function(model_state, Y) {
  # One class has nothing to finish where EM's M-step is the exact maximum.
  # A growth model's is not: EM's growth-factor covariance is an average of
  # posterior second moments and cannot leave the positive semi-definite
  # cone, so a one-class fit whose maximum lies outside it (an implied
  # correlation above one, a negative variance) stops short of it, while the
  # same model with more classes is finished there.
  (model_state$n_components >= 2L ||
     inherits(model_state$mm, c("structured_normal", "binary_growth"))) &&
    !is.null(.qn_mixture_layout(model_state, Y))
}

# The Dirichlet prior the covariate M-step writes as pseudo-rows (.fit_mnl(),
# R/covariate.R): alpha / (K * U0) of a case in every class at every distinct
# covariate pattern. .em_log_prior() leaves the class probabilities to the
# structural model when it supplies them, so the term is priced here.
.qn_covariate_prior <- function(sm, Y, w = NULL) {
  alpha <- .bayes_alpha(sm, "latent")
  if (!(alpha > 0)) return(function(sm) 0)
  Z  <- complete_covariates(as.matrix(Y))
  if (!is.null(w) && any(w <= 0)) Z <- Z[w > 0, , drop = FALSE]
  Zm <- unique(if (isTRUE(sm$intercept)) cbind(1, Z) else Z)
  K  <- sm$n_components
  D  <- ncol(Zm)
  wt <- alpha / (K * nrow(Zm))
  # On a continuous covariate every row is its own pattern, so this is a
  # softmax over the whole sample, and EM prices it at every iteration. The
  # generalised-EM M-step has just computed the same probabilities over the
  # same rows at the same coefficients (.fit_mnl(), `newton = "one"`) and
  # keeps them, so they are read rather than recomputed where the rows and
  # coefficients match exactly; the build is the M-step's own arithmetic.
  function(sm) {
    B <- sm$parameters$beta
    P <- if (length(dim(B)) == 2L && all(dim(B) == c(K, D)) &&
             all(B[K, ] == 0)) {
      pars <- as.vector(t(B[-K, , drop = FALSE]))
      .one_hot_memo(paste0("mnl_prob_", D), Zm, pars, NULL, function()
        softmax_rows(Zm %*% t(rbind(matrix(pars, K - 1, D, byrow = TRUE), 0))))
    } else softmax_rows(Zm %*% t(B))
    wt * sum(log(pmax(P, 1e-300)))
  }
}

# The objective the finish climbs, as functions of the packed vector: the
# per-case log-likelihood and the log-prior EM's own M-steps add.
.qn_mixture_problem <- function(model_state, X, Y) {
  lay <- .qn_mixture_layout(model_state, Y)
  if (is.null(lay)) return(NULL)
  Yp <- if (lay$has_sm) Y else NULL
  w  <- model_state$sample_weights
  wt <- if (!is.null(w) && length(w) == nrow(X) && any(w != 1)) w else NULL

  # A frozen block (the two-step estimator's measurement model and pooled
  # sizes, R/stepwise.R) stays exactly where it is.
  frozen <- model_state$frozen
  fixed  <- c(if ("mm" %in% frozen) lay$idx$mm,
              if ("weights" %in% frozen) lay$idx$weights)
  # .qn_mixture_unpack() carries a frozen measurement model over unchanged,
  # so its log-density is one matrix for the whole finish (a fifth of each
  # evaluation on 30,000 cases).
  if ("mm" %in% frozen) {
    ll0 <- model_state$mm_ll_frozen
    lay$mm_ll <- if (!is.null(ll0) && nrow(ll0) == NROW(X)) ll0 else
      log_likelihood(model_state$mm, X)
  }

  unpack <- function(par) .qn_mixture_unpack(model_state, lay, par)
  marg   <- tryCatch(.em_prior_marginals(model_state, X), error = function(e) NULL)
  smp    <- if (lay$has_sm) .qn_sm_prior(model_state$sm, Y, wt) else
    function(sm) 0
  case_ll <- function(par)
    logsumexp(.qn_mixture_logdens(unpack(par), lay, X, Yp), MARGIN = 1)
  prior <- function(par) {
    st <- unpack(par)
    lp <- .em_log_prior(st, X, Yp, marg)
    if (is.na(lp)) NA_real_ else lp + smp(st$sm)
  }
  # The two terms apart: the class regression's prior is a sum over the
  # covariate rows and moves with the regression's coordinates alone, so a
  # caller differencing the prior differences it over those only.
  prior_em <- function(par) .em_log_prior(unpack(par), X, Yp, marg)
  prior_sm <- if (lay$has_sm) function(par) smp(unpack(par)$sm)
  list(lay = lay, par = lay$par, kind = lay$kind, fixed = fixed, w = w,
       wt = wt, Yp = Yp, unpack = unpack, case_ll = case_ll, prior = prior,
       prior_em = prior_em, prior_sm = prior_sm,
       value = function(par) sum(w * case_ll(par)) + prior(par))
}

# An emission whose quadrature rule follows its own parameters (the binary
# growth mixture's principal-axis rule, R/gmm_binary.R) is finished on the
# rule built where the finish starts, which keeps the objective one fixed
# rule and the scores exact for it. Once the finish has moved, that rule is
# no longer the one its end point would be integrated on: it is released
# (`node_rule`, NULL outside a finish), and where the rule rebuilt at the end
# point moves the log-likelihood by 1e-4 or more, the finish runs again from
# there on that rule, at most four rounds in all. On a 30,000-case stress set
# (RECORDS.md, "Part 54 E1.3: the principal-axis rule") the rule kept from
# the start left the reported fit's quadrature check (R/gmm_binary.R) at
# -0.82, and the rounds took it to -0.11. The state returned carries no rule
# of its own, so its log-likelihood is the one its parameters give.
.qn_finish_mixture <- function(model_state, X, Y, maxit = 500L) {
  fin <- .qn_finish_mixture_once(model_state, X, Y, maxit)
  if (is.null(fin) || is.null(fin$mm$node_rule)) return(fin)
  w <- fin$sample_weights %||% 1
  release <- function(st) {
    st$mm$node_rule <- NULL
    e <- e_step(st, X, if (.qn_mixture_layout(st, Y)$has_sm) Y)
    st$log_resp <- e$log_resp; st$lower_bound <- e$log_prob_norm
    st
  }
  for (r in 1:3) {
    rel <- release(fin)
    moved <- abs(sum(w * (rel$lower_bound - fin$lower_bound)))
    fin <- rel
    if (!is.finite(moved) || moved < 1e-4) return(fin)
    nxt <- .qn_finish_mixture_once(fin, X, Y, maxit)
    if (is.null(nxt)) return(fin)
    fin <- nxt
  }
  release(fin)
}

.qn_finish_mixture_once <- function(model_state, X, Y, maxit = 500L) {
  pr <- .qn_mixture_problem(model_state, X, Y)
  if (is.null(pr)) return(NULL)
  lay <- pr$lay; par0 <- pr$par; Yp <- pr$Yp; wt <- pr$wt
  if (is.na(pr$prior(par0))) return(NULL)
  start <- pr$value(par0)
  if (!is.finite(start)) return(NULL)
  # Analytic scores (R/qn_scores.R) wherever every block has them, from the
  # same E-step as the case log-likelihood: the finish asks for both at one
  # point, so that pass is cached, and the scores are built only when asked
  # for, not at every trial point of the line search. Central differences for
  # the rest -- latent class growth other than the zero-inflated Poisson.
  s0 <- .qn_mixture_scores(pr$unpack(par0), lay, X, Yp)
  if (!is.null(s0)) {
    cache <- NULL
    at <- function(p) {
      if (is.null(cache) || !identical(cache$p, p)) {
        st <- pr$unpack(p)
        e  <- .qn_mixture_estep(st, lay, X, Yp)
        cache <<- list(p = p, st = st, ll = e$ll, R = e$R, S = NULL)
      }
      cache
    }
    case_ll <- function(p) at(p)$ll
    scores  <- function(p, idx) {
      if (is.null(at(p)$S))
        cache$S <<- .qn_mixture_score_matrix(cache$st, lay, X, Yp, cache$R)
      cache$S[, idx, drop = FALSE]
    }
  } else {
    case_ll <- pr$case_ll
    scores  <- NULL
  }
  # The prior's gradient likewise, where every block has one: differencing it
  # re-derives the data marginals 2p + 1 times an iteration.
  # An emission without an analytic prior gradient (a factor mixture's
  # covariance prior) has its own term differenced over its own coordinates;
  # the class sizes and the class regression keep theirs. Differencing the
  # whole prior instead re-evaluates the class regression's prior, a sum over
  # every covariate row, 2p times an iteration: on a 30,000-case factor
  # mixture with one predictor that was most of the finish.
  im <- lay$idx$mm
  mm_fd <- function(p) {
    h  <- 1e-4 * pmax(1, abs(p[im]))
    f0 <- pr$prior_em(p)
    fd <- vapply(seq_along(im), function(j) {
      a <- p; a[im[j]] <- a[im[j]] + h[j]
      b <- p; b[im[j]] <- b[im[j]] - h[j]
      c(pr$prior_em(a), pr$prior_em(b))
    }, numeric(2))
    list(g = (fd[1L, ] - fd[2L, ]) / (2 * h), h = (fd[1L, ] - 2 * f0 + fd[2L, ]) / h^2)
  }
  pg <- .qn_mixture_prior_grad(model_state, lay, X, Y, wt,
                               mm_fd = if (.is_fmm(model_state$mm)) mm_fd)
  if (!is.null(pg) && is.null(pg(pr$unpack(par0), par0))) pg <- NULL
  prior_grad <- if (!is.null(pg)) function(p) pg(pr$unpack(p), p)
  # A prior that is zero everywhere (every constant at zero: plain maximum
  # likelihood) has nothing to difference. Zero at the start and at two
  # points off it is that case; any prior with a positive constant is a sum
  # of pseudo-counts times log-probabilities and is never zero.
  if (is.null(prior_grad) &&
      all(vapply(list(par0, par0 + 0.3, par0 - 0.2), function(p)
        isTRUE(pr$prior(p) == 0), logical(1)))) {
    zero <- numeric(length(par0))
    prior_grad <- function(p) list(g = zero, h = zero)
  }
  # The stopping rule stays the differenced route's, which is the rule every
  # mixture target was graded at (RECORDS.md, "Part 53 graded"): the tighter
  # analytic rule took m_free (group prevalence, p = 76) from 33 iterations to
  # 340 for 2e-8 of log-likelihood (RECORDS.md, Part 56).
  # Where the emission asks for its closed-form curvature, the pass that builds
  # it gives the scores too, and both are cached at the point.
  # Where it does not apply, the finish runs the default schedule.
  curvature <- model_state$mm$qn_curvature
  # The multiple-group two-step with an outcome climbs a dozen structural
  # coordinates with the measurement held. BHHH crawled there: a categorical
  # outcome's logits that run to the wall leave the rest as an ordinary
  # interior maximum, which BHHH took ninety iterations to close (101 in all
  # on 30,000 cases, against 16 with this schedule, to the same point).
  # Its curvature is the closed form over the structural coordinates
  # (.qn_frozen_sm_information(), R/qn_scores.R) at the point's cached
  # posteriors, plus the prior's, differenced from its analytic gradient
  # over the free coordinates: no E-step per coordinate, where differencing
  # the gradient took two each (2p passes of E-step and scores a Hessian).
  if (is.null(curvature) && "mm" %in% model_state$frozen &&
      inherits(model_state$sm, "nested")) {
    curvature <- .qn_twostep_curvature
    if (!is.null(s0) && !is.null(prior_grad) && lay$has_sm)
      curvature[["information"]] <- function(p, free) {
        c0 <- at(p)
        is <- lay$idx$sm
        if (!all(free %in% is)) return(NULL)
        wn <- rep_len(pr$w %||% 1, length(c0$ll))
        ci <- .qn_frozen_sm_information(c0$st$sm, Yp, c0$R, wn)
        if (is.null(ci) || nrow(ci$H) != length(is)) return(NULL)
        H <- matrix(0, length(p), length(p))
        H[is, is] <- ci$H
        h <- .fd_refine_steps(rep(1e-5, length(free)),
                              colSums(wn * ci$S[, match(free, is), drop = FALSE]^2))
        Hp <- vapply(seq_along(free), function(i) {
          a <- p; a[free[i]] <- a[free[i]] + h[i]
          b <- p; b[free[i]] <- b[free[i]] - h[i]
          (prior_grad(a)$g[free] - prior_grad(b)$g[free]) / (2 * h[i])
        }, numeric(length(free)))
        I <- -(H[free, free, drop = FALSE] + matrix(Hp, length(free)))
        (I + t(I)) / 2
      }
  }
  hook <- if (isTRUE(curvature$analytic) && !is.null(s0))
    .qn_sn_hessian_hook(model_state, lay, X, pr, prior_grad)
  if (isTRUE(curvature$analytic) && is.null(hook)) curvature <- NULL
  if (!is.null(hook)) {
    # The closed-form pass has no answer where some class's covariance of an
    # observed pattern is not positive definite (a step of the climb can land
    # there); the scores are then differenced, and the curvature too
    # (`information` returns NULL, and .qn_finish() differences the gradient).
    scores <- function(p, idx) {
      if (is.null(at(p)$S) && !isTRUE(cache$S_failed)) {
        hs <- hook$pass(cache)
        if (is.null(hs$S)) cache$S_failed <<- TRUE
        else { cache$S <<- hs$S; cache$H <<- hs$H }
      }
      if (isTRUE(cache$S_failed)) return(.qn_fd_scores(case_ll, p, idx))
      cache$S[, idx, drop = FALSE]
    }
    curvature[["information"]] <- function(p, free) {
      scores(p, 1L)
      hook$info(cache, free)
    }
  }
  res <- .qn_finish(case_ll, pr$w, par0, pr$prior, scores,
                    gtol_stop = .qn_gtol_stop_fd, maxit = maxit, kind = lay$kind,
                    fixed = pr$fixed, prior_grad = prior_grad,
                    curvature = curvature)
  if (is.null(res) || res$value <= start) return(NULL)
  if (.qn_scale_collapsed(par0, res$par, lay$kind)) return(NULL)

  st <- pr$unpack(res$par)
  st$mm$qn_psi_unit <- NULL
  if (.qn_sigma_collapsed(model_state$mm, st$mm)) return(NULL)
  e  <- e_step(st, X, Yp)
  # An outcome model keeps quantities its M-step derives from the estimates
  # (standard errors, the information matrix, the Wald covariance). One M-step
  # at the finished posteriors rebuilds them there: the point is stationary,
  # so the estimates themselves stay put to within the M-step's own tolerance.
  if (lay$has_sm && !lay$sm_probs) {
    resp  <- exp(e$log_resp)
    st$sm <- if (is.null(wt)) m_step(st$sm, Y, resp) else
      m_step(st$sm, Y, resp, weights = wt)
    e <- e_step(st, X, Yp)
  } else if (lay$has_sm && inherits(st$sm, "nested")) {
    # The class regression beside an outcome supplies the class probabilities,
    # so only the outcome blocks get the rebuilding M-step; the regression's
    # own would refit it at the posteriors and move it off the finished point.
    resp <- exp(e$log_resp)
    cols <- .nested_sm_cols(st$sm)
    for (j in seq_along(st$sm$models)) {
      m <- st$sm$models[[j]]
      if (inherits(m, c("covariate", "group_prevalence"))) next
      Yj <- Y[, cols[[j]], drop = FALSE]
      st$sm$models[[j]] <- if (is.null(wt)) m_step(m, Yj, resp) else
        m_step(m, Yj, resp, weights = wt)
    }
    e <- e_step(st, X, Yp)
  }
  st$log_resp    <- e$log_resp
  st$lower_bound <- e$log_prob_norm
  st$converged   <- isTRUE(model_state$converged) || res$converged
  st$qn_finish <- list(iterations = res$iterations, n_held = res$n_held,
                       max_gradient = res$max_gradient, converged = res$converged,
                       gain = res$value - start)
  st
}

# The growth mixture's closed-form curvature (.qn_sn_hessian(), R/qn_scores.R),
# for an emission that asks for it (`qn_curvature$analytic`, R/structured_normal.R)
# where it applies: nothing estimated alongside the growth model -- no
# structural model, no block held fixed. Returns the emission's
# `qn_curvature`, or NULL.
.qn_closed_curvature <- function(model_state, Y) {
  cv <- model_state$mm$qn_curvature
  if (!isTRUE(cv$analytic) || !inherits(model_state$mm, "structured_normal") ||
      (!is.null(Y) && !is.null(model_state$sm)) || length(model_state$frozen))
    return(NULL)
  cv
}

# That curvature as the finish asks for it: `pass(c0)` takes the cached E-step
# at a point to the Hessian and score matrix there, and `info(c0, free)` the
# information over the free coordinates, the prior's included. The growth
# mixture has no measurement prior (.qn_flat_prior_gh()), so the prior is the
# class sizes' alone, alpha / K sum_k log pi_k, whose curvature in the logits
# is -alpha (diag(pi) - pi pi'). NULL wherever it does not apply, and the
# finish then runs its default schedule.
.qn_sn_hessian_hook <- function(model_state, lay, X, pr, prior_grad) {
  if (is.null(.qn_closed_curvature(model_state, if (lay$has_sm) pr$Yp)) ||
      is.null(prior_grad) || is.null(lay$idx$weights))
    return(NULL)
  w  <- rep_len(pr$w %||% 1, nrow(as.matrix(X)))
  al <- .bayes_alpha(model_state$mm, "latent")
  iw <- lay$idx$weights
  # A latent profile model's covariance prior (.sn_theta_prior_gh()) is not
  # separable across its variances and covariances, so its whole Hessian is
  # added, over the emission's coordinates.
  s2 <- if (isTRUE(model_state$mm$theta_prior))
    tryCatch(.em_prior_marginals(model_state, X)$s2, error = function(e) NULL)
  if (isTRUE(model_state$mm$theta_prior) && is.null(s2)) return(NULL)
  im <- lay$idx$mm
  list(
    pass = function(c0) .qn_sn_hessian(c0$st$mm, X, c0$R, w, c0$st$weights),
    info = function(c0, free) {
      H <- c0$H
      if (is.null(H)) return(NULL)
      if (!is.null(s2)) {
        tp <- .sn_theta_prior_gh(c0$st$mm, s2)
        if (is.null(tp)) return(NULL)
        H[im, im] <- H[im, im] + tp$H
      }
      if (al > 0) {
        q <- c0$st$weights[-c0$st$n_components]
        H[iw, iw] <- H[iw, iw] - al * (diag(q, length(q)) - tcrossprod(q))
      }
      I <- -H[free, free, drop = FALSE]
      (I + t(I)) / 2
    })
}

# Finish the leading EM solutions of a multi-start search and return the best.
# `states` are the fitted restarts, `score` the objective the search ranked
# them on (fit_em()'s ll_of()).
.qn_finish_search <- function(states, score, X, Y) {
  states <- Filter(Negate(is.null), states)
  if (!length(states) || !.qn_mixture_supported(states[[1]], Y)) return(NULL)
  scores <- vapply(states, score, numeric(1))
  pick <- .qn_pick(scores, lapply(states, `[[`, "lower_bound"),
                   states[[1]]$sample_weights)
  best <- NULL; best_score <- -Inf
  for (i in pick) {
    st <- .qn_finish_mixture(states[[i]], X, Y) %||% states[[i]]
    st$qn_origin <- states[[i]]$lower_bound
    s  <- score(st)
    if (s > best_score) { best <- st; best_score <- s }
  }
  best
}

# ------------------------------------------------------------------------------
# fit_lta()
# ------------------------------------------------------------------------------

# Every latent transition model. Two routes to the scores:
#
#   * analytic, from .lta_score_matrix(), wherever its blocks describe the
#     whole packed vector: binary, ordinal and Gaussian items, a mixed block
#     of those, and a fixed emission (the three-step's step 3), whose vector
#     is the structural block alone -- one forward-backward pass per
#     iteration;
#   * central differences of .lta_ll_case() for the rest: nominal and count
#     items, a mixed block holding one, and a step-3 outcome the score blocks
#     do not cover.
#
# A measurement model held at its step-1 estimate (the two-step's step 2) is
# packed with the rest and its coordinates are `fixed`; the model itself is
# carried over untouched, since the packing's round trip is exact only to the
# last bit.
.qn_lta_analytic_families <- c("bernoulli", "bernoulli_nan", "ordinal",
                               "ordinal_nan", "multinoulli", "multinoulli_nan",
                               "gaussian_diag", "gaussian_diag_nan",
                               "gaussian_unit", "gaussian_unit_nan",
                               # Residual covariances (R/lta_covariances.R):
                               # .lta_score_matrix()'s "sn" blocks.
                               "structured_normal")

.qn_lta_measurement_fixed <- function(state)
  isTRUE(state$mm_fixed) || "mm" %in% state$frozen

.qn_lta_analytic <- function(state) {
  .lta_scores_supported(state, shared_ok = TRUE) &&
    (isTRUE(state$mm_fixed) ||
       all(.lta_item_families(state) %in% .qn_lta_analytic_families))
}

# A freely loading random intercept is finished on binary and ordinal items.
# Its survivors then run EM to the ordinary rule rather than 1e-11, and skip
# the L-BFGS polish (fit_lta()): the finish lands where the long EM run lands,
# from the same states, in a fraction of the time, measured on seven binary
# benchmark fits (Part 55). Ordinal items waited for the wall to read their
# first thresholds against the factor's shift (.qn_lta_block_reach()); with
# it they land at or above the long EM run (RECORDS.md, "E3"). The analytic
# scores cover every coordinate of the random intercept -- the loadings, the
# node masses, the factor regression -- and nothing else may stand in for
# them: the finite-difference route packs the measurement model without the
# factor.
.qn_lta_ri_finished <- function(state) {
  !is.null(state$ri) &&
    class(state$mm$models[[1]])[1] %in% c("bernoulli", "bernoulli_nan",
                                          "ordinal", "ordinal_nan") &&
    .qn_lta_analytic(state)
}

.qn_lta_supported <- function(state) {
  # Not taught an outcome on the chain class: EM alone climbs that model.
  if (.lta_distal_chain(state)) return(FALSE)
  if (!is.null(state$ri) && .lta_ri_loading_free(state))
    return(.qn_lta_ri_finished(state))
  if (.qn_lta_analytic(state)) return(TRUE)
  if (!is.null(state$ri)) return(FALSE)
  # A tie on some statuses is finished through .lta_par_layout() when the
  # analytic route covers it and left as EM produced it otherwise; the cell
  # packing of the blocks (.qn_pack_blocks_cells()) is graded for the
  # repeated-measures model only.
  if (length(state$mm$status_groups) || !is.null(state$mm$fixed_cells))
    return(.qn_lta_measurement_fixed(state))
  .qn_lta_measurement_fixed(state) || !is.null(.qn_pack_mm(state$mm))
}

# What each block of .lta_par_layout()'s vector is (see .qn_wall_hit()).
# Everything the finish covered before Gaussian items reached it stays a
# logit, so those fits finish exactly as they did. A random intercept's
# loadings, its item-bias shifts and its regression on covariates are
# coefficients with no boundary to head for, so they are never walled.
.qn_lta_block_kind <- function(kind)
  switch(kind, mu = , distal_mu = , lambda = , dif = , ri_beta = "free",
         log_sd = , distal_log_sd = "scale", "logit")

# The packed vector of an LTA state, reduced to the parameters it actually
# has. The transition-free model (`tau_independent`) ties every origin row of
# an occasion's matrix to one vector; with a plain `tau` the ordinary packing
# describes those rows one by one, so they are packed with the flag off and
# mapped back onto one free vector per occasion -- the reduction
# .lta_threestep_vcov() uses for the same model. With a transition regression
# the origin-free design already has one row per occasion and packs as it is.
# `structural_only` packs the structural blocks (and a step-3 distal outcome)
# alone, which is .lta_par_layout()'s own reading of a fixed emission.
.qn_lta_reduction <- function(state, structural_only = FALSE) {
  shared <- isTRUE(state$tau_independent) && is.null(state$tau_beta)
  st <- state
  if (shared) st$tau_independent <- FALSE
  lay_state <- st
  if (structural_only) lay_state$mm_fixed <- TRUE
  lay  <- .lta_par_layout(lay_state)
  full <- .lta_par_pack(st, lay)
  len  <- vapply(lay, function(b) as.integer(b$len), integer(1))
  if (sum(len) != length(full)) return(NULL)
  beg  <- cumsum(len) - len
  src  <- integer(length(full))
  n_red <- 0L
  first <- list()
  for (i in seq_along(lay)) {
    b    <- lay[[i]]
    cols <- beg[i] + seq_len(len[i])
    # One shared vector per occasion within each latent class above the
    # chain (the higher-order model, fit_higher_order()); never across them.
    key  <- if (shared && identical(b$kind, "tau"))
      paste0("tau", b$c %||% 1L, "_", b$i_mat)
    if (!is.null(key) && !is.null(first[[key]])) {
      src[cols] <- first[[key]]
    } else {
      src[cols] <- n_red + seq_len(len[i])
      n_red <- n_red + len[i]
      if (!is.null(key)) first[[key]] <- src[cols]
    }
  }
  r0 <- full[match(seq_len(n_red), src)]
  if (max(abs(r0[src] - full), 0) > 1e-8) return(NULL)
  # A structured-normal block (residual covariances) carries its own kinds:
  # means and covariances free, log standard deviations a scale.
  kind_full <- unlist(lapply(lay, function(b)
    if (identical(b$kind, "sn")) .qn_pack_sn(st$mm$models[[b$grp[1L]]])$kind
    else rep(.qn_lta_block_kind(b$kind), b$len)), use.names = FALSE)
  reach_full <- unlist(lapply(lay, function(b) .qn_lta_block_reach(st, b)))
  first <- match(seq_len(n_red), src)
  list(state = st, layout = lay, src = src, r0 = r0, shared = shared,
       kind = kind_full[first], reach = reach_full[first])
}

# How far a random intercept moves each coordinate of a block, for the wall
# (.qn_wall_hit()). An ordinal item's first threshold is read against the
# factor's shift `L_j' d_q` at every node: with a loading of 4.6 a threshold of
# 13 is an ordinary interior value (RECORDS.md, "E3"), and walled at 15 it was
# held short of the maximum. The remaining thresholds of an item are log gaps
# between thresholds, which the shift does not move, and a binary item's
# `alpha` keeps the wall at 15 as Part 55 measured it.
.qn_lta_block_reach <- function(state, b) {
  if (!identical(b$kind, "theta") || is.null(state$ri))
    return(numeric(b$len))
  K <- state$n_statuses
  c(rep(.qn_lta_ri_reach(state$ri, b$j), K), numeric(b$len - K))
}

# The largest shift item j's loading gives its logit at a node carrying any
# mass. A node below 1e-8 of the mass contributes less than that share of the
# log-likelihood whatever its logit, as the finish's edge does (|25|).
.qn_lta_ri_reach <- function(ri, j) {
  live <- ri$mass > 1e-8
  max(abs(ri$Dnode[live, , drop = FALSE] %*% ri$L[j, ]), 0)
}

# The objective's prior. A fixed emission's measurement term is a constant, so
# a step-3 fit carries the structural term alone; everything else is
# .lta_log_prior()'s.
.qn_lta_prior <- function(state, X, alpha, marginals) {
  if (isTRUE(state$mm_fixed)) return(.lta_log_prior_dt(state, alpha))
  .lta_log_prior(state, X, alpha, marginals)
}

# The prior's gradient and diagonal curvature in the reduced vector, from
# .lta_penalty(), so the finish need not difference the prior 2p times an
# iteration. Shared rows fold onto their one free coordinate as the scores do;
# no term couples two of them, so the curvature folds the same way. The
# curvature is the diagonal the differenced route takes too (.qn_fd_grad2()),
# an ordinal item's thresholds included, whose cross terms the BHHH step never
# reads. NULL where the formula and the objective's own prior (.qn_lta_prior())
# disagree at the start -- the finish then differences the prior as before.
.qn_lta_prior_grad <- function(red, unpack, X, alpha, r0, prior,
                               fixed = integer(0)) {
  pg <- function(r) {
    pen <- .lta_penalty(unpack(r), X, red$layout, alpha)
    if (length(pen$gradient) != length(red$src) || anyNA(pen$curvature))
      return(NULL)
    list(g = as.vector(rowsum(pen$gradient, red$src)),
         h = as.vector(rowsum(pen$curvature, red$src)))
  }
  a <- pg(r0)
  if (is.null(a)) return(NULL)
  # Checked on the free coordinates only: a held block is restored on every
  # unpack, so the differenced prior is flat along it by construction.
  free <- setdiff(seq_along(r0), fixed)
  fd <- .qn_fd_grad2(function(v) { r <- r0; r[free] <- v; prior(r) }, r0[free])$g
  if (max(abs(a$g[free] - fd)) > 1e-5 * (1 + max(abs(fd)))) return(NULL)
  pg
}

# The finish's two passes over the data -- the per-row log-likelihood at every
# point the line search tries, the score matrix once an iteration -- on one row
# per distinct (responses, covariates) pattern, carrying the summed weights.
# Both are sums over cases that merely repeat for identical rows, so the
# objective, its gradient and the BHHH curvature are those of the full sample:
# the path is the same, to the rounding of the sums. The search itself never
# collapses these fits (.lta_collapse() refuses covariates, DIF and ordinal
# items, to keep their starts where they are); the finish has no starts, so it
# can. The ENPOL joint models have 15,347 such rows in 60,785 (RECORDS.md, "The
# LTA finish on a flat ridge"). The key is the responses plus every per-case
# design column; the posteriors (`gamma`, `ri$pq`) are functions of that key,
# so taking the representative row's is exact. NULL where the rows are
# per-case for a reason the key does not see (a survey design, groups), or
# where too few rows repeat to repay the bookkeeping.
.qn_lta_pattern_rows <- function(state, X) {
  if (isTRUE(state$has_survey_design) || !is.null(state$group_info) ||
      !is.null(state$mm$distal)) return(NULL)
  pat  <- .pattern_index(X, cbind(state$Z_delta, state$Z_tau, state$Z_ri,
                                  state$dif$Z))
  rows <- which(pat$rep_row)
  if (length(rows) > 0.9 * nrow(X)) return(NULL)
  w   <- as.vector(rowsum(state$weights_vec, pat$idx))
  # Only a field still on the full sample is cut, so a state shrunk once comes
  # through a second time unchanged.
  n   <- nrow(X)
  sub <- function(m) if (NROW(m) != n) m else if (is.null(dim(m))) m[rows] else
    m[rows, , drop = FALSE]
  list(X = X[rows, , drop = FALSE], w = w, shrink = function(st) {
    st$weights_vec <- w
    for (nm in c("Z_delta", "Z_tau", "Z_ri", "strata", "cluster", "ll_case"))
      if (!is.null(st[[nm]])) st[[nm]] <- sub(st[[nm]])
    if (!is.null(st$gamma)) st$gamma <- lapply(st$gamma, sub)
    if (!is.null(st$ri$pq)) st$ri$pq <- sub(st$ri$pq)
    if (!is.null(st$dif)) {
      st$dif$Z   <- sub(st$dif$Z)
      st$dif$pat <- sub(st$dif$pat)
      st$dif$rows <- lapply(seq_len(st$dif$P), function(p) which(st$dif$pat == p))
    }
    st
  })
}

.qn_finish_lta <- function(state, X, alpha, marginals) {
  frozen <- "mm" %in% state$frozen
  red <- if (.qn_lta_analytic(state)) .qn_lta_reduction(state) else NULL
  # The analytic route needs the score blocks to describe every coordinate.
  if (!is.null(red)) {
    sc0 <- .lta_score_matrix(state, X, shared_ok = TRUE)
    if (is.null(sc0) || ncol(sc0$S) != length(red$src)) red <- NULL
  }
  analytic <- !is.null(red)
  if (!analytic) red <- .qn_lta_reduction(state, structural_only = TRUE)
  if (is.null(red)) return(NULL)
  mm_free <- !analytic && !.qn_lta_measurement_fixed(state)
  if (mm_free && (length(state$mm$status_groups) ||
                  !is.null(state$mm$fixed_cells))) return(NULL)
  pm <- if (mm_free) .qn_pack_mm(state$mm) else NULL
  if (mm_free && is.null(pm)) return(NULL)
  n_red <- length(red$r0)
  r0    <- c(red$r0, pm$par)
  kind  <- c(red$kind, pm$kind)
  reach <- c(red$reach, numeric(length(pm$par)))
  fixed <- if (analytic && frozen)
    unique(red$src[.lta_par_split(red$layout)$measurement]) else integer(0)
  w <- state$weights_vec

  keep <- function(st) {
    if (frozen) {
      st$mm$models <- state$mm$models
      if (!is.null(state$ri)) st$ri <- state$ri
    }
    st
  }
  with_mm <- function(r) {
    st <- red$state
    if (mm_free) st$mm <- .qn_unpack_mm(st$mm, r[-seq_len(n_red)])
    st
  }
  # Every pass below reads a point's coefficients and never a covariate model's
  # case-averaged tables (.lta_par_unpack()'s `average`), which cost as much as
  # the forward pass on 30,000 cases; only the state handed back is averaged.
  unpack <- function(r, average = TRUE) {
    st <- .lta_par_unpack(r[seq_len(n_red)][red$src], with_mm(r), red$layout,
                          average = average)
    if (red$shared) st$tau_independent <- TRUE
    keep(st)
  }
  X_prior <- X; unpack_prior <- function(r) unpack(r, average = FALSE)
  if (analytic) {
    # The scores are asked for once an iteration, at the accepted point; the
    # per-row log-likelihood at every point the line search tries, five a
    # step on a flat ridge, where a forward pass costs 0.06 s against the
    # score pass's 0.16 (RECORDS.md, "The LTA finish on a flat ridge"). So
    # each is computed on its own, and the last of each is cached. Every
    # log-likelihood the finish compares comes from the forward pass alone,
    # so a step's gain never differences two routes to the same number.
    at_st <- function(r) keep(.lta_par_unpack(r[red$src], red$state, red$layout,
                                              average = FALSE))
    # Every pass of the finish -- log-likelihood, scores, prior -- runs on the
    # pattern table, unpacking straight onto it (a covariate model's per-case
    # transition tables are most of an unpack's cost). The prior reads the data
    # only through weighted sums, so it is the same there. Kept only if the
    # table reproduces the full sample's log-likelihood and prior at the start;
    # the fit handed back is rebuilt on the full sample below.
    pr <- .qn_lta_pattern_rows(state, X)
    if (!is.null(pr)) {
      red_rows <- pr$shrink(red$state)
      at_rows  <- function(r) pr$shrink(keep(.lta_par_unpack(r[red$src], red_rows,
                                                             red$layout, average = FALSE)))
      unpack_rows <- function(r) {
        st <- .lta_par_unpack(r[red$src], red_rows, red$layout, average = FALSE)
        if (red$shared) st$tau_independent <- TRUE
        pr$shrink(keep(st))
      }
      same <- function(a, b) isTRUE(abs(a - b) <= 1e-8 * (1 + abs(a)))
      if (same(sum(w * .lta_ll_case_state(at_st(r0), X)),
               sum(pr$w * .lta_ll_case_state(at_rows(r0), pr$X))) &&
          same(.qn_lta_prior(unpack(r0), X, alpha, marginals),
               .qn_lta_prior(unpack_rows(r0), pr$X, alpha, marginals))) {
        w <- pr$w; X_prior <- pr$X; unpack_prior <- unpack_rows; at_st <- at_rows
      } else pr <- NULL
    }
    X_rows <- if (is.null(pr)) X else pr$X
    # A frozen measurement model gives every point the same emission tables, so
    # they are built once and every pass reads them (`logB_fixed`): on the ENPOL
    # joint models they were a fifth of each pass. Kept only where moving every
    # free coordinate leaves them identical -- a step-3 distal outcome, say, is
    # emission and estimated.
    if (frozen) {
      lb <- function(st) if (is.null(st$ri)) .lta_emission_loglik(st$mm, X_rows) else
        .lta_ri_logB(st, X_rows)
      r1 <- r0; mv <- setdiff(seq_along(r0), fixed); r1[mv] <- r1[mv] + 0.01
      lb0 <- lb(at_st(r0))
      if (identical(lb0, lb(at_st(r1)))) {
        at_lb <- at_st
        at_st <- function(r) { st <- at_lb(r); st$logB_fixed <- lb0; st }
      }
    }
    cache <- NULL; ll_cache <- NULL
    case_ll <- function(r) {
      if (!is.null(ll_cache) && identical(ll_cache$r, r)) return(ll_cache$ll)
      ll_cache <<- list(r = r, ll = .lta_ll_case_state(at_st(r), X_rows))
      ll_cache$ll
    }
    scores <- function(r, idx) {
      if (is.null(cache) || !identical(cache$r, r)) {
        # A frozen measurement model's columns are `fixed`, never read: they
        # come back as zeros rather than computed.
        sc <- .lta_score_matrix(at_st(r), X_rows, shared_ok = TRUE,
                                measurement = !frozen)
        # Shared rows fold onto their one free vector; with none to fold,
        # the fold would only copy the n x p matrix twice.
        cache <<- list(r = r, S = if (!is.null(sc)) {
          if (identical(as.integer(red$src), seq_len(ncol(sc$S)))) sc$S else
            t(rowsum(t(sc$S), red$src))
        })
      }
      cache$S[, idx, drop = FALSE]
    }
    gtol    <- .qn_gtol_stop
  } else {
    case_ll <- function(r)
      .lta_ll_case(with_mm(r), X, r[seq_len(n_red)][red$src], red$layout)
    scores  <- NULL
    gtol    <- .qn_gtol_stop_fd
  }
  # A prior that is zero at every parameter value (plain maximum likelihood:
  # .lta_prior_is_zero()) is zero at every point the finish tries, and so are
  # its gradient and curvature; each evaluation otherwise unpacks the state.
  zero_prior <- .lta_prior_is_zero(state, alpha)
  prior <- if (zero_prior) function(r) 0 else
    function(r) .qn_lta_prior(unpack_prior(r), X_prior, alpha, marginals)
  if (is.na(prior(r0))) return(NULL)
  start <- sum(w * case_ll(r0)) + prior(r0)
  if (!is.finite(start)) return(NULL)
  prior_grad <- if (zero_prior) {
    zero <- numeric(length(r0))
    function(r) list(g = zero, h = zero)
  } else if (analytic) .qn_lta_prior_grad(red, unpack_prior, X_prior, alpha,
                                          r0, prior, fixed)
  res <- .qn_finish(case_ll, w, r0, prior, scores, gtol_stop = gtol, kind = kind,
                    fixed = fixed, prior_grad = prior_grad, reach = reach)
  if (is.null(res) || res$value <= start) return(NULL)
  if (.qn_scale_collapsed(r0, res$par, kind)) return(NULL)

  # New parameters need their own E-step before anything reads a posterior off
  # them; `max_iter = 0` runs exactly that and no EM iteration.
  out <- .lta_em(unpack(res$par), X, max_iter = 0L, alpha = alpha)
  out$converged <- isTRUE(state$converged) || res$converged
  out$n_iter    <- state$n_iter
  out$refined_lbfgs <- state$refined_lbfgs
  out$qn_finish <- list(iterations = res$iterations, n_held = res$n_held,
                        n_walled = res$n_walled,
                        max_gradient = res$max_gradient, converged = res$converged,
                        gain = res$value - start)
  out
}
