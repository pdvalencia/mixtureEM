# ==============================================================================
# Standard errors for step-three covariate models
# ==============================================================================
#
# A three-step latent class analysis relates class membership to covariates in a
# model whose "data" — the posterior class assignments and, under the ML
# adjustment, the classification table built from them — are themselves
# estimates from step one. Two things follow, and the package used to ignore
# both:
#
#   1. The Hessian `m_step.covariate()` stores is the curvature of the
#      *Q function*, the expected complete-data log-likelihood. Under the ML
#      adjustment the marginal step-three log-likelihood is less curved than
#      that (Louis, 1982), so inverting the Q Hessian understates the variance.
#      And with proportional assignment each case contributes K weighted
#      records, so even the correct information matrix has to be sandwiched to
#      account for the duplication (Vermunt, 2010; Bakk, Oberski & Vermunt,
#      2014). Robust standard errors are the standard treatment for exactly
#      this reason.
#
#   2. Holding step one fixed treats estimated quantities as known. The variance
#      of the third-step estimates therefore carries a second component, the
#      variance propagated from step one (Gong & Samaniego, 1981; Oberski &
#      Satorra, 2013; Bakk, Oberski & Vermunt, 2014).
#
# Writing theta1 for the step-one parameters, theta3 for the multinomial-logit
# coefficients, and L3 for the third-step log-likelihood, this file computes
#
#     D3* = D3 + J D1 J' ,      J = (-H3)^{-1} C ,   C = d^2 L3 / d theta3 d theta1'
#
# with H3 the marginal (not Q-function) Hessian of L3, D3 = (-H3)^{-1} M (-H3)^{-1}
# the sandwich whose meat M aggregates the case-level scores (PSU-level under a
# survey design), and D1 the sampling variance of the step-one estimates (its
# own design sandwich under a design or sampling weights,
# .step1_design_vcov()). This is
# the *first-order* corrected estimator of Bakk, Oberski & Vermunt (2014, eq. 17)
# — the one their simulation recommends, being both better behaved than the
# uncorrected variance and much cheaper than the second-order form of their
# eq. 18, whose extra term vanishes asymptotically (Parke, 1986).
#
# References
#   Bakk, Z., Oberski, D. L., & Vermunt, J. K. (2014). Relating latent class
#     assignments to external variables: Standard errors for correct inference.
#     Political Analysis, 22(4), 520-540.
#   Vermunt, J. K. (2010). Latent class modeling with covariates: Two improved
#     three-step approaches. Political Analysis, 18, 450-469.

#' Standard Errors for Covariate Effects in Three-Step Models
#'
#' @description
#' Relating latent class membership to covariates in two or three steps makes
#' the third step's "data" — the posterior class assignments, and under the ML
#' adjustment the classification table built from them — estimates rather than
#' observations. Ignoring that gives confidence intervals which are too narrow.
#' The \code{se} argument of \code{\link{fit_mixture}} selects among three
#' estimators of the covariate covariance matrix.
#'
#' @details
#' \describe{
#'   \item{\code{"corrected"} (default)}{The first-order corrected estimator of
#'     Bakk et al. (2014, eq. 17),
#'     \eqn{D_3^* = D_3 + J D_1 J'}, where \eqn{D_3} is the step-3 sandwich
#'     below, \eqn{D_1} the sampling variance of the step-1 measurement model,
#'     and \eqn{J = (-H_3)^{-1} \partial^2 L_3 / \partial\theta_3
#'     \partial\theta_1'} the implicit derivative of the step-3 estimates with
#'     respect to the step-1 parameters. This is the estimator their simulation
#'     recommends; the second-order form of their eq. 18 adds a term that
#'     vanishes asymptotically. \eqn{D_1} needs the step-1 model in an
#'     unconstrained parameterisation, which exists for binary, categorical,
#'     count and continuous indicators, alone, mixed, in time blocks, by
#'     group, or with item DIF, and for a growth mixture model or an LCGA as
#'     step 1. A growth step 1 is put on the scale its estimation works on
#'     (growth-factor means, covariance elements, log residual standard
#'     deviations); the corrected variance does not depend on that choice,
#'     because \eqn{J} and \eqn{D_1} change by the same Jacobian.
#'     Under a survey design or sampling weights, step 1's estimates come
#'     from a pseudo-likelihood just as step 3's do, so \eqn{D_1} is measured
#'     the same way: step 1's own design sandwich
#'     \eqn{D_1 (B_1 - H_{p1}) D_1}, with \eqn{B_1} the PSU-level outer
#'     product of the step-1 scores and \eqn{H_{p1}} its prior's curvature.
#'     The inverse information alone would treat every case as an
#'     independent draw and miss the clustering.}
#'   \item{\code{"robust"}}{The step-3 sandwich only,
#'     \eqn{D_3 = (-H_3)^{-1} (M - H_p) (-H_3)^{-1}}, with \eqn{H_3} the
#'     Hessian of the penalised step-3 log-likelihood, \eqn{H_p} the prior's
#'     share of it (see below), and \eqn{M} the outer product of the case-level
#'     scores (PSU-level within strata when a survey design is attached).
#'     Proportional assignment gives each case \eqn{K} weighted records, so
#'     this sandwich is needed even before any step-1 uncertainty is
#'     considered.}
#'   \item{\code{"hessian"}}{\eqn{(-H_3)^{-1}} alone. Provided for
#'     completeness; it ignores the record duplication and is not
#'     recommended.}
#' }
#'
#' \strong{The priors.} The class regression is fitted with the Dirichlet
#' prior \code{bayes_constants$latent} (\eqn{\alpha / K} pseudo-cases per
#' class, spread over the unique covariate patterns), and step 1 with its own
#' priors, so both estimates maximise a penalised log-likelihood, and every
#' variance above is that objective's: \eqn{H_3}, the derivative in \eqn{J}
#' and the step-1 information behind \eqn{D_1} all include the prior's
#' curvature, and \eqn{H_p} is subtracted once from the middle of the
#' sandwich. When the model holds, \eqn{M} estimates \eqn{-H_3 + H_p}, so
#' \code{"robust"} and \code{"hessian"} agree. The prior's share is
#' \eqn{O(1/n)}: in a simulation from a fitted three-class model it changed no
#' coverage at n = 300 or more, and at n = 150 brought the standard errors
#' closer to the empirical spread of the estimates. With
#' \code{bayes_constants = list(latent = 0)} the step-3 variances are those of
#' the plain likelihood.
#'
#' None of these is the Hessian the package reported previously, which came from
#' the M-step and measured the curvature of the \emph{Q function} rather than of
#' the step-3 log-likelihood, and so was smaller still.
#'
#' \code{"corrected"} is the statistically right answer and is the default for
#' that reason. \code{"robust"} is the step-3 sandwich alone, the estimator
#' of an analysis that treats the assigned classes as given; use
#' \code{se = "robust"} when that is the analysis being reported. Under the
#' default the intervals are wider, and the difference is a difference in
#' estimator — the corrected form carries step-1 uncertainty that the
#' sandwich alone omits.
#'
#' Under \code{correction = "BCH"} there is no classification table: step 3 is
#' fitted to the BCH-weighted log-likelihood, and \code{"corrected"} is its
#' sandwich clustered on the case plus \eqn{J D_1 J'}, with step 1 reaching
#' step 3 through the BCH weights rebuilt from the moved posteriors. The other
#' two settings report the case-clustered sandwich alone: the Hessian of the
#' weighted fit counts each case fully in every class and is too narrow.
#'
#' How much this matters depends almost entirely on how well separated the
#' classes are. A 250-replication coverage study on the design of Bakk et al.
#' (\code{data-raw/covariate_se_simulation.R} in the package sources) gives, for
#' a nominal 95 percent interval, ranged over six covariate coefficients:
#'
#' \tabular{lllll}{
#'   \strong{design} \tab \strong{entropy R2} \tab \strong{Q Hessian}
#'     \tab \strong{robust} \tab \strong{corrected} \cr
#'   n = 500, rho = .80  \tab .64 \tab .54 - .88 \tab .83 - .98 \tab .92 - .98 \cr
#'   n = 500, rho = .90  \tab .88 \tab .87 - .94 \tab .94 - .98 \tab .94 - .98 \cr
#'   n = 2000, rho = .90 \tab .88 \tab .87 - .95 \tab .94 - .97 \tab .94 - .97
#' }
#'
#' where the first column is the estimator this package reported before the
#' three above existed. With poorly separated classes the correction is the
#' difference between an interval that covers and one that does not, and it bites
#' hardest on the largest effects. Once entropy R-squared reaches about .90 the
#' corrected and robust estimators agree to the third decimal, which matches Bakk
#' et al.'s finding that above n = 2000 with entropy over .90 no correction is
#' needed.
#'
#' A caveat the same study makes visible: at low separation the three-step
#' \emph{point} estimates are themselves biased (Bakk et al., discussion), because
#' step 1 underestimates the classification error. No variance estimator repairs
#' that. A covariate coefficient from a model with entropy below about .60 should
#' be treated with suspicion however wide its interval.
#'
#' \code{summary()}, \code{\link{confint.mixture_model}} and
#' \code{\link{analytical_wald_test}} all print the name of the estimator that
#' produced the numbers they show.
#'
#' @section The two-step estimator:
#' A two-step fit (\code{n_steps = 2}, or \code{steps = 2} in
#' \code{\link{add_covariates}}) has no assigned classes and no classification
#' table: the class-prediction coefficients maximise the joint log-likelihood
#' with the measurement parameters held at their step-1 estimate. The same
#' three \code{se} values select among the pseudo-maximum-likelihood estimators
#' of Gong and Samaniego (1981) as written for this case by Bakk and Kuha
#' (2018, eq. 5):
#' \describe{
#'   \item{\code{"corrected"} (default)}{\eqn{V = V_2 + V_1}, where
#'     \eqn{V_2 = I_{22}^{-1}} is the inverse observed information of the joint
#'     log-likelihood in the structural parameters (with the latent prior's
#'     curvature, as above), and
#'     \eqn{V_1 = I_{22}^{-1} I_{12}' \Sigma_{11} I_{12} I_{22}^{-1}} carries the
#'     sampling variance \eqn{\Sigma_{11}} of the step-1 measurement parameters
#'     through the cross-information \eqn{I_{12}}. Both blocks of the
#'     information matrix are differenced numerically from the joint
#'     log-likelihood; \eqn{\Sigma_{11}} is the step-1 observed information
#'     inverted, or the outer product of the step-1 scores above 100
#'     measurement parameters.}
#'   \item{\code{"robust"}}{The sandwich \eqn{V_2 (M - H_p) V_2} with \eqn{M} the outer
#'     product of the case-level scores of the joint log-likelihood (PSU-level
#'     within strata under a survey design), without the step-1 term.}
#'   \item{\code{"hessian"}}{\eqn{V_2} alone: what an analysis that treats the
#'     step-1 estimate as known would report.}
#' }
#' The step-1 term is not small when the classes are poorly separated. Bakk
#' and Kuha (2018, Table 2) put the step-2-only standard error at 40 to 60
#' percent of the whole at entropy R-squared near 0.36, 73 to 88 percent near
#' 0.65 and 98 to 99 percent near 0.90, with the 95 percent intervals of the
#' step-2-only estimator covering 77 to 86 percent at the lowest separation.
#' Under a survey design \code{"corrected"} uses the model-based \eqn{V_2},
#' not the linearised one; \code{"robust"} is the design-based choice there.
#'
#' @section Scope:
#' The corrected and robust estimators cover a covariate (class-prediction)
#' structural model estimated with \code{n_steps = 3} and
#' \code{correction = "none"} or \code{"ML"}, and with \code{n_steps = 2}.
#' Class predictors fitted together with distal outcomes
#' (\code{add_outcome(predictors = )}, \code{correction = "ML"}) are covered
#' too: the step-1 term is taken over the whole joint parameter vector, so the
#' outcome parameters carry it as well. Under modal assignment the derivative
#' holds each case's assigned class fixed and moves only the classification
#' table built from it. \code{correction = "BCH"} (not recommended for
#' covariates) reports the case-clustered sandwich of its weighted fit, with
#' the step-1 term added under \code{"corrected"}. Two cases fall back to the
#' uncorrected Hessian, and say so in the printed output:
#' \code{n_steps = 1}, where measurement and structural parameters are
#' estimated jointly and no carry-over correction applies; and a two-step fit
#' whose structural model is a distal outcome rather than class predictors.
#' The step-1 term additionally requires a measurement model whose parameters
#' this package can put on an unconstrained scale — binary, polytomous,
#' Gaussian, count, mixed, and repeated-measures models qualify, and growth
#' models (\code{fit_gmm()}, \code{fit_lcga()}) qualify for both the
#' three-step and the two-step term.
#'
#' @references
#' Bakk, Z., Oberski, D. L., & Vermunt, J. K. (2014). Relating latent class
#' assignments to external variables: Standard errors for correct inference.
#' \emph{Political Analysis}, \emph{22}(4), 520-540. \doi{10.1093/pan/mpu003}
#'
#' Vermunt, J. K. (2010). Latent class modeling with covariates: Two improved
#' three-step approaches. \emph{Political Analysis}, \emph{18}(4), 450-469.
#'
#' Gong, G., & Samaniego, F. J. (1981). Pseudo maximum likelihood estimation:
#' Theory and applications. \emph{The Annals of Statistics}, \emph{9}(4), 861-869.
#'
#' Bakk, Z., & Kuha, J. (2018). Two-step estimation of models between latent
#' classes and external variables. \emph{Psychometrika}, \emph{83}(4), 871-892.
#' \doi{10.1007/s11336-017-9592-7}
#'
#' @seealso \code{\link{fit_mixture}}, \code{\link{bootstrap_covariates}},
#'   \code{\link{confint.mixture_model}}, \code{\link{analytical_wald_test}}
#'
#' @name covariate_se
NULL

# ------------------------------------------------------------------------------
# 1. The step-three likelihood, its score and its Hessian
# ------------------------------------------------------------------------------
#
# Under the ML adjustment the third-step log-likelihood is
#
#     L3 = sum_i w_i sum_k r_ik log Z_ik ,   Z_ik = sum_j p_j(z_i) C_jk
#
# where r is the matrix of step-one posteriors, C_jk = P(assigned k | true j) is
# the row-normalised classification table, and p_j(z_i) the multinomial logit.
# Writing
#
#     A_ij     = sum_k r_ik C_jk / Z_ik           W_ij = p_ij A_ij
#     B_i(j,l) = sum_k r_ik C_jk C_lk / Z_ik^2
#
# the score and Hessian in the free coefficients (class K anchored at zero) are
#
#     s_i(beta_j) = w_i z_i (W_ij - p_ij)
#     H3[j,l]     = sum_i w_i z_i z_i' [ 1{j=l} (W_ij - p_ij)
#                                        + p_ij p_il (1 - B_i(j,l)) ] .
#
# W sums to one across j, so the score is the ordinary multinomial-logit score
# with W in place of an observed outcome — which is why the EM in `fit_ml()`
# converges to a root of it. With C = I (no adjustment for classification error)
# W collapses to r, B_i(j,l) to 1{j=l} r_ij / p_ij^2, and both expressions
# collapse to the ordinary weighted multinomial logit, which is why the
# unadjusted three-step path shares this code.

.step3_pieces <- function(beta, Zmat, resp1, Cn) {
  P <- softmax_rows(Zmat %*% t(beta))
  if (is.null(Cn)) {
    # Unadjusted: no classification-error correction. Skipping the (numerically
    # awkward) division by P keeps small class probabilities harmless.
    return(list(P = P, W = resp1, Zk = P, Cn = NULL))
  }
  Zk <- pmax(.cn_mult(P, Cn), 1e-300)
  list(P = P, W = P * .cn_tmult(resp1 / Zk, Cn), Zk = Zk, Cn = Cn)
}

# ------------------------------------------------------------------------------
# A classification table per group of cases
# ------------------------------------------------------------------------------
#
# When step 1 lets a covariate act on the items directly (`predictors_items`),
# how often a case of class t is assigned to class s depends on that
# covariate's value, so the correction needs one table per value, P(W = s | X =
# t, Z = z) (Vermunt & Magidson, 2021; Clouth, Pauws & Vermunt, 2023). The
# table `Cn` is then a list of class "cn_grouped": `tabs`, one row-normalised
# K x K table per group, and `g`, the group of every row. A plain matrix is the
# one table every row shares, and every helper below reduces to the matrix
# product it replaces, so that path is untouched.
.cn_is_grouped <- function(Cn) inherits(Cn, "cn_grouped")

# The grouped table built from step-1 posteriors `resp`, assigned classes `A`
# and step-1 weights `w`, as fit_ml() builds the one table, group by group.
.cn_grouped <- function(resp, A, w, g) {
  G <- max(g)
  tabs <- lapply(seq_len(G), function(h) {
    r <- g == h
    rw <- resp[r, , drop = FALSE] * w[r]
    sweep(t(rw) %*% A[r, , drop = FALSE], 1, colSums(rw), "/")
  })
  structure(list(tabs = tabs, g = as.integer(g)), class = "cn_grouped")
}

# P %*% Cn, row by row through each row's own table.
.cn_mult <- function(P, Cn) {
  if (!.cn_is_grouped(Cn)) return(P %*% Cn)
  out <- matrix(0, nrow(P), ncol(Cn$tabs[[1L]]))
  for (h in seq_along(Cn$tabs)) {
    r <- which(Cn$g == h)
    if (length(r)) out[r, ] <- P[r, , drop = FALSE] %*% Cn$tabs[[h]]
  }
  out
}

# R %*% t(Cn), row by row.
.cn_tmult <- function(R, Cn) {
  if (!.cn_is_grouped(Cn)) return(R %*% t(Cn))
  out <- matrix(0, nrow(R), nrow(Cn$tabs[[1L]]))
  for (h in seq_along(Cn$tabs)) {
    r <- which(Cn$g == h)
    if (length(r)) out[r, ] <- R[r, , drop = FALSE] %*% t(Cn$tabs[[h]])
  }
  out
}

# sum_s RZ2[i, s] Cn[j, s] Cn[l, s] for every row i (the Hessian's B term).
.cn_bjl <- function(RZ2, Cn, j, l) {
  if (!.cn_is_grouped(Cn)) return(as.vector(RZ2 %*% (Cn[j, ] * Cn[l, ])))
  out <- numeric(nrow(RZ2))
  for (h in seq_along(Cn$tabs)) {
    r <- which(Cn$g == h)
    if (length(r))
      out[r] <- RZ2[r, , drop = FALSE] %*% (Cn$tabs[[h]][j, ] * Cn$tabs[[h]][l, ])
  }
  out
}

# The same classes reordered in every table.
.cn_perm <- function(Cn, perm) {
  if (!.cn_is_grouped(Cn)) return(Cn[perm, perm, drop = FALSE])
  Cn$tabs <- lapply(Cn$tabs, function(t) t[perm, perm, drop = FALSE])
  Cn
}

# The rows `idx` of a grouped table (a subset or a collapse of the cases).
.cn_rows <- function(Cn, idx) {
  if (!.cn_is_grouped(Cn)) return(Cn)
  Cn$g <- Cn$g[idx]
  Cn
}

# The scores and the Hessian below run over the observed rows only. The
# step-3 multinomial logit is fitted with a prior — bayes_constants$latent
# written as fractional pseudo-rows, one per class per unique covariate pattern
# (see .fit_mnl() in R/covariate.R) — so the estimate maximises a penalised
# objective, and its variance is that objective's: the prior's curvature
# (.covariate_prior_hessian() below) joins the data's in the bread, and is
# subtracted once from the meat,
#
#   V = Ht^-1 (B - Hp) Ht^-1,   Ht = H + Hp.
#
# When the model holds, B estimates -H, the middle becomes -Ht and V reduces to
# -Ht^-1, the inverse information of the penalised objective, which is what
# se = "hessian" reports; leaving Hp out of both places instead reduces to the
# inverse information of a likelihood the estimate does not maximise. The
# difference is O(1/n). In simulation from a fitted three-class model (300
# replications per size) the two forms were indistinguishable at n = 300 and
# 734, and at n = 150 this one tracked the empirical standard deviation of the
# estimates about twice as closely (mean |SE/SD - 1| 0.05 against 0.10) at
# equal coverage.

# n x ((K-1)*D) matrix of case-level scores, blocked by class.
.step3_scores <- function(pieces, Zmat, w, K) {
  do.call(cbind, lapply(seq_len(K - 1L), function(j)
    sweep(Zmat, 1, w * (pieces$W[, j] - pieces$P[, j]), "*")))
}

# ((K-1)*D)^2 Hessian of the marginal step-three log-likelihood.
.step3_hessian <- function(pieces, Zmat, w, resp1, K) {
  D <- ncol(Zmat)
  H <- matrix(0, (K - 1L) * D, (K - 1L) * D)
  RZ2 <- if (is.null(pieces$Cn)) NULL else resp1 / pieces$Zk^2

  for (j in seq_len(K - 1L)) {
    for (l in j:(K - 1L)) {
      if (is.null(pieces$Cn)) {
        # B_i(j,l) = 1{j=l} r_ij / p_ij^2, so p_ij p_il (1 - B) is
        # p_ij p_il - 1{j=l} r_ij, and the diagonal term cancels r out entirely.
        coef <- w * (pieces$P[, j] * pieces$P[, l] -
                       if (j == l) pieces$P[, j] else 0)
      } else {
        Bjl  <- .cn_bjl(RZ2, pieces$Cn, j, l)
        coef <- w * ((if (j == l) pieces$W[, j] - pieces$P[, j] else 0) +
                       pieces$P[, j] * pieces$P[, l] * (1 - Bjl))
      }
      blk <- t(Zmat) %*% sweep(Zmat, 1, coef, "*")
      H[((j - 1L) * D + 1L):(j * D), ((l - 1L) * D + 1L):(l * D)] <- blk
      if (l != j)
        H[((l - 1L) * D + 1L):(l * D), ((j - 1L) * D + 1L):(j * D)] <- t(blk)
    }
  }
  H
}

# Gradient and Hessian of the latent prior .fit_mnl() fits the class regression
# with, (alpha / (K U0)) sum_u sum_k log p_uk over the U0 unique rows of Zmat,
# with respect to the free coefficients in the class-major order every reader
# here uses (.step3_hessian(), .step1_pack_sm(), .nested_block_pack()): rows
# 1..K-1 of `beta`, row K the anchor. Because sum_k p_uk = 1, the gradient in
# class j is (alpha / (K U0)) sum_u (1 - K p_uj) z_u and the Hessian block
# (j, l) is -(alpha / U0) sum_u (1{j = l} p_uj - p_uj p_ul) z_u z_u'. Both are
# zero at alpha = 0, the unpenalised fit.
.covariate_prior_derivs <- function(beta, Zmat, alpha, w = NULL) {
  # Rows of weight zero (cases listwise deleted for a missing predictor) are
  # not data and place no prior row, as in .fit_mnl().
  if (!is.null(w) && any(w <= 0)) Zmat <- Zmat[w > 0, , drop = FALSE]
  K <- nrow(beta)
  D <- ncol(Zmat)
  p <- (K - 1L) * D
  if (!(alpha > 0) || p == 0L)
    return(list(gradient = numeric(p), hessian = matrix(0, p, p)))
  U  <- unique(Zmat)
  U0 <- nrow(U)
  P  <- softmax_rows(U %*% t(beta))
  g  <- (alpha / (K * U0)) * as.vector(t(U) %*% (1 - K * P[, seq_len(K - 1L),
                                                           drop = FALSE]))
  # t(U) %*% G is D x (K-1); class-major order reads it column by column.
  H <- matrix(0, p, p)
  for (j in seq_len(K - 1L)) {
    for (l in j:(K - 1L)) {
      coef <- -(alpha / U0) *
        ((if (j == l) P[, j] else 0) - P[, j] * P[, l])
      blk <- t(U) %*% sweep(U, 1, coef, "*")
      H[((j - 1L) * D + 1L):(j * D), ((l - 1L) * D + 1L):(l * D)] <- blk
      if (l != j)
        H[((l - 1L) * D + 1L):(l * D), ((j - 1L) * D + 1L):(j * D)] <- t(blk)
    }
  }
  list(gradient = g, hessian = H)
}

# Newton steps on the penalised step-3 objective of a lone covariate model,
#   sum_i w_i sum_k A1_ik log (P_i Cn)_k  +  the latent prior,
# from wherever fit_ml()'s EM loop stopped. EM's relative-change rule stops it
# while the gradient is still of order 1e-2, and each of its M-steps is itself a
# BFGS run to a relative tolerance, so the coefficients sit some 1e-4 from the
# maximum. Newton converges quadratically from there in two or three steps, on
# the closed-form gradient and Hessian the variance code already computes, so
# the point estimate and its variance refer to the same maximum. A step that
# does not increase the objective is halved; one that never does leaves `beta`
# where EM put it.
.step3_newton_polish <- function(beta, Zmat, A1, Cn, w, alpha, lay = NULL,
                                 max_iter = 20L, tol = 1e-10) {
  K <- nrow(beta)
  D <- ncol(Zmat)
  if (K < 2L || D < 1L || is.null(Cn)) return(beta)
  # A binomial (target vs the rest) model: Newton runs on its free
  # coefficients only, with its reference class swapped into last place
  # (.covariate_perm(), R/covariate.R) and the fixed slopes held at zero.
  pm <- if (!is.null(lay)) .covariate_perm(lay, K, D)
  if (isTRUE(pm$active)) {
    beta <- beta[pm$perm, , drop = FALSE]
    beta <- sweep(beta, 2, beta[K, ], "-")
    A1   <- A1[, pm$perm, drop = FALSE]
    Cn   <- .cn_perm(Cn, pm$perm)
    kp   <- pm$kp
  } else kp <- seq_len((K - 1L) * D)
  U  <- unique(if (any(w <= 0)) Zmat[w > 0, , drop = FALSE] else Zmat)
  U0 <- nrow(U)
  as_beta <- function(p) {
    v <- numeric((K - 1L) * D); v[kp] <- p
    rbind(matrix(v, K - 1L, D, byrow = TRUE), 0)
  }
  back <- function(b) if (isTRUE(pm$active)) b[pm$perm, , drop = FALSE] else b
  obj <- function(b) {
    P  <- softmax_rows(Zmat %*% t(b))
    ll <- sum(w * rowSums(A1 * log(pmax(.cn_mult(P, Cn), 1e-300))))
    if (alpha > 0)
      ll <- ll + (alpha / (K * U0)) * sum(log(softmax_rows(U %*% t(b))))
    ll
  }
  par <- as.vector(t(beta[seq_len(K - 1L), , drop = FALSE]))[kp]
  cur <- obj(beta)
  for (it in seq_len(max_iter)) {
    b      <- as_beta(par)
    pieces <- .step3_pieces(b, Zmat, A1, Cn)
    pr     <- .covariate_prior_derivs(b, Zmat, alpha, w)
    g      <- (colSums(.step3_scores(pieces, Zmat, w, K)) + pr$gradient)[kp]
    H      <- (.step3_hessian(pieces, Zmat, w, A1, K) + pr$hessian)[kp, kp,
                                                                  drop = FALSE]
    step   <- tryCatch(solve(-H, g), error = function(e) NULL)
    if (is.null(step) || !all(is.finite(step))) break
    t <- 1
    repeat {
      new <- obj(as_beta(par + t * step))
      if (is.finite(new) && new >= cur) break
      t <- t / 2
      if (t < 1e-4) return(back(as_beta(par)))
    }
    par <- par + t * step
    cur <- new
    if (max(abs(t * step)) < tol) break
  }
  back(as_beta(par))
}

# The classification table P(assigned = k | true = j) under proportional
# assignment, row-normalised, as in `fit_ml()`.
.step3_classification_table <- function(resp1, w) {
  sweep(t(resp1 * w) %*% resp1, 1, colSums(resp1 * w), "/")
}

# ------------------------------------------------------------------------------
# 2. Packing the step-one parameters
# ------------------------------------------------------------------------------
#
# The correction differentiates the third-step score with respect to the
# measurement-model parameters, which therefore need an unconstrained vector
# representation: logits for probabilities, logs for rates and standard
# deviations, means as they are, and class weights as log-ratios against the
# last class. Anything without a representation here returns NULL, and the
# caller falls back to the uncorrected robust variance rather than guessing.
#
# `items` selects a subset of indicators, which is what lets a `blocks` model
# pack a parameter held equal across occasions exactly once.

.step1_n_items <- function(emis) {
  p <- emis$parameters
  m <- p$pis %||% p$means %||% p$rates
  if (is.null(m)) return(NA_integer_)
  if (!is.null(emis$max_val)) ncol(m) %/% emis$max_val else ncol(m)
}

.step1_families <- c("bernoulli", "multinoulli", "poisson",
                     "gaussian_unit", "gaussian_diag")

# The family name with any missing-data suffix removed: the `_nan` variants
# differ only in how the likelihood masks unobserved cells, never in what the
# parameters are, so they pack identically.
.step1_family <- function(emis) sub("_nan$", "", class(emis)[1])

.step1_pack_sub <- function(emis, items = NULL) {
  fam <- .step1_family(emis)
  p   <- emis$parameters
  # Growth and other structured emissions carry parameters this scheme has no
  # unconstrained representation for; they return NULL so the caller can fall
  # back to the uncorrected sandwich instead of guessing.
  if (!fam %in% .step1_families || is.na(.step1_n_items(emis))) return(NULL)
  if (is.null(items)) items <- seq_len(.step1_n_items(emis))
  if (!length(items)) return(numeric(0))
  cols <- .item_param_cols(emis, items)
  # A constrained model's coordinates (R/constraints.R).
  g    <- .constraints_pack_grids(emis, items)

  switch(fam,
    bernoulli = if (!is.null(g))
      .constraints_pack(qlogis(pmin(pmax(p$pis, 1e-10), 1 - 1e-10)), g$pis) else
      qlogis(pmin(pmax(as.vector(p$pis[, cols, drop = FALSE]),
                                 1e-10), 1 - 1e-10)),
    poisson   = if (!is.null(g))
      .constraints_pack(log(pmax(p$rates, 1e-12)), g$rates) else
      log(pmax(as.vector(p$rates[, cols, drop = FALSE]), 1e-12)),
    gaussian_unit = as.vector(p$means[, cols, drop = FALSE]),
    gaussian_diag = {
      # Under `variances_equal` the K rows of `covariances` hold one shared
      # parameter per item, not K free ones. Packing all K hands the numerical
      # Hessian in .step1_variance() K - 1 directions per item that the fit was
      # never free to move along, and is therefore not stationary in — which
      # made -H indefinite and forced the outer-product fallback on every
      # constrained model. Same accounting as n_parameters.gaussian_diag(),
      # which already divides this block by K. A constraint table packs both
      # blocks on its own coordinates, `variances_equal` included.
      if (!is.null(g))
        return(c(.constraints_pack(p$means, g$means),
                 .constraints_pack(0.5 * log(pmax(p$covariances, 1e-12)),
                                   g$covariances)))
      v <- if (isTRUE(emis$variances_equal))
             p$covariances[1L, cols, drop = TRUE]
           else
             as.vector(p$covariances[, cols, drop = FALSE])
      c(as.vector(p$means[, cols, drop = FALSE]), 0.5 * log(pmax(v, 1e-12)))
    },
    multinoulli = if (!is.null(g)) .oc_pack(emis) else {
      # Each item over its own categories, anchored on its own last one. The
      # padding above an item's count is fixed at 0 and is not a parameter;
      # anchoring on it would put every log-ratio at +27.
      unlist(lapply(items, function(j) {
        Pj <- pmax(p$pis[, .multinoulli_item_cols(emis, j), drop = FALSE], 1e-12)
        Mj <- ncol(Pj)
        as.vector(log(Pj[, -Mj, drop = FALSE] / Pj[, Mj]))
      }), use.names = FALSE)
    },
    NULL)
}

.step1_unpack_sub <- function(emis, par, items = NULL) {
  fam <- .step1_family(emis)
  if (!fam %in% .step1_families || is.na(.step1_n_items(emis))) return(emis)
  if (is.null(items)) items <- seq_len(.step1_n_items(emis))
  if (!length(items)) return(emis)
  cols <- .item_param_cols(emis, items)
  K    <- emis$n_components
  nc   <- length(cols)

  g    <- .constraints_pack_grids(emis, items)

  if (fam == "bernoulli" && !is.null(g)) {
    emis$parameters$pis <- .constraints_unpack(par, g$pis, emis$parameters$pis,
                                               stats::plogis)
  } else if (fam == "gaussian_diag" && !is.null(g)) {
    nm <- g$means$n_slot
    emis$parameters$means <- .constraints_unpack(
      par[seq_len(nm)], g$means, emis$parameters$means, identity)
    emis$parameters$covariances <- .constraints_unpack(
      par[nm + seq_len(g$covariances$n_slot)], g$covariances,
      emis$parameters$covariances, function(x) exp(2 * x))
  } else if (fam == "poisson" && !is.null(g)) {
    emis$parameters$rates <- .constraints_unpack(par, g$rates,
                                                 emis$parameters$rates, exp)
  } else if (fam == "bernoulli") {
    emis$parameters$pis[, cols] <- matrix(plogis(par), K, nc)
  } else if (fam == "poisson") {
    emis$parameters$rates[, cols] <- matrix(exp(par), K, nc)
  } else if (fam == "gaussian_unit") {
    emis$parameters$means[, cols] <- matrix(par, K, nc)
  } else if (fam == "gaussian_diag") {
    emis$parameters$means[, cols] <- matrix(par[seq_len(K * nc)], K, nc)
    vp <- par[(K * nc + 1L):length(par)]
    emis$parameters$covariances[, cols] <-
      if (isTRUE(emis$variances_equal))
        matrix(exp(2 * vp), K, nc, byrow = TRUE)   # one row, recycled to all K
      else
        matrix(exp(2 * vp), K, nc)
  } else if (fam == "multinoulli" && !is.null(g)) {
    emis <- .oc_unpack(emis, par)
  } else if (fam == "multinoulli") {
    at <- 0L
    for (j in items) {
      cj  <- .multinoulli_item_cols(emis, j)
      per <- K * (length(cj) - 1L)
      L   <- cbind(matrix(par[at + seq_len(per)], K, length(cj) - 1L), 0)
      emis$parameters$pis[, cj] <- softmax_rows(L)
      at  <- at + per
    }
  }
  emis
}

# Which items each block of a `blocks` model contributes freely: block one
# carries every item, later blocks only the ones not held equal across blocks.
.blocks_free_items <- function(mm) {
  lapply(seq_len(mm$n_blocks), function(b)
    if (b == 1L) seq_len(mm$n_items) else
      setdiff(seq_len(mm$n_items), mm$invariant_items))
}

# The growth families have no items to pack one by one; they borrow the
# packing the Newton-type finish uses (R/qn_pack.R). The step-1 term
# J D1 J' is unchanged by a smooth one-to-one change of parameterisation (J
# and D1 transform by the same Jacobian), so any such packing gives the same
# corrected variance. The Psi unit that packing divides by is read from the
# state an unpack starts from, which here is always the fitted step 1.
# Categorical items with residual associations (`cat_assoc`) take the same
# route: each linked set's loglinear terms are already unconstrained there,
# and so do located classes (R/located.R): intercepts, slopes, log sds, and a
# mixture regression (R/mixture_regression.R): coefficients, log sds and log
# dispersions.
.step1_growth_families <- c("structured_normal", "lcga", "binary_growth",
                            "cat_assoc", "located", "mixreg")

# Pack an emission (measurement model) — NULL when the family is unsupported.
.step1_pack_mm <- function(mm) {
  if (inherits(mm, "bernoulli_dif")) return(.dif_pack(mm))
  if (inherits(mm, "ordinal_dif")) return(.ordinal_dif_pack(mm))
  if (.step1_family(mm) %in% .step1_growth_families)
    return(.qn_pack_flat(mm)$par)
  if (inherits(mm, "blocks")) {
    # Fixed cells (R/lta_fixed.R) are not packed here yet.
    if (!is.null(mm$fixed_cells)) return(NULL)
    # Classes tied for some cells only: every block whole, the tied cells
    # folded onto one coordinate (.blocks_cell_map(), R/time_blocks.R).
    if (length(mm$status_groups)) {
      map  <- .blocks_cell_map(mm)
      full <- lapply(mm$models, .step1_pack_sub, items = seq_len(mm$n_items))
      if (is.null(map) || any(vapply(full, is.null, logical(1)))) return(NULL)
      full <- unlist(full, use.names = FALSE)
      if (length(full) != length(map$rep)) return(NULL)
      return(full[map$first])
    }
    free  <- .blocks_free_items(mm)
    parts <- lapply(seq_along(mm$models),
                    function(b) .step1_pack_sub(mm$models[[b]], free[[b]]))
    if (any(vapply(parts, is.null, logical(1)))) return(NULL)
    return(unlist(parts, use.names = FALSE))
  }
  if (inherits(mm, "nested")) {
    parts <- lapply(mm$models, .step1_pack_sub)
    if (any(vapply(parts, is.null, logical(1)))) return(NULL)
    return(unlist(parts, use.names = FALSE))
  }
  .step1_pack_sub(mm)
}

# The length of each part an unpack splits its vector into: a block's, a
# nested model's sub-model's, or the whole measurement model's. A property of
# the model's shape, never of its values, so .step1_keep_lens() stores it on
# the measurement model before a run of unpacks on one shape and this reads it
# back; without it each part is packed to be measured. On a threshold model
# with groups that packing was 0.7 of an unpack's 1.05 ms, and the step-one
# curvature unpacks some 400 times.
.step1_part_lens <- function(mm) {
  l <- attr(mm, "step1_lens")
  if (!is.null(l)) return(l)
  if (inherits(mm, "blocks") && !length(mm$status_groups) &&
      !inherits(mm, c("bernoulli_dif", "ordinal_dif")) &&
      !.step1_family(mm) %in% .step1_growth_families) {
    free <- .blocks_free_items(mm)
    return(vapply(seq_along(mm$models), function(b)
      length(.step1_pack_sub(mm$models[[b]], free[[b]])), integer(1)))
  }
  if (inherits(mm, "nested") && !inherits(mm, "blocks") &&
      !inherits(mm, c("bernoulli_dif", "ordinal_dif")) &&
      !.step1_family(mm) %in% .step1_growth_families)
    return(vapply(mm$models, function(m) length(.step1_pack_sub(m)), integer(1)))
  length(.step1_pack_mm(mm))
}

# The measurement model's whole packed length, from the stored part lengths
# where there are some.
.step1_mm_len <- function(mm) {
  l <- attr(mm, "step1_lens")
  if (is.null(l)) length(.step1_pack_mm(mm)) else sum(l)
}

# The model state with its measurement model's part lengths stored
# (.step1_part_lens()), for a run of unpacks that changes values only. Only a
# model that packs whole: one that does not is never unpacked.
.step1_keep_lens <- function(model_state) {
  mm <- model_state$mm
  if (is.null(mm) || inherits(mm, "lta_frozen")) return(model_state)
  attr(mm, "step1_lens") <- NULL
  if (is.null(.step1_pack_mm(mm))) return(model_state)
  attr(mm, "step1_lens") <- .step1_part_lens(mm)
  model_state$mm <- mm
  model_state
}

.step1_unpack_mm <- function(mm, par) {
  if (inherits(mm, "bernoulli_dif")) return(.dif_unpack(mm, par))
  if (inherits(mm, "ordinal_dif")) return(.ordinal_dif_unpack(mm, par))
  if (.step1_family(mm) %in% .step1_growth_families)
    return(.qn_unpack_flat(mm, par))
  if (inherits(mm, "blocks")) {
    if (length(mm$status_groups)) {
      map  <- .blocks_cell_map(mm)
      full <- par[map$rep]
      at   <- 0L
      for (b in seq_along(mm$models)) {
        n <- map$n_block[b]
        mm$models[[b]] <- .step1_unpack_sub(mm$models[[b]], full[at + seq_len(n)],
                                            seq_len(mm$n_items))
        at <- at + n
      }
      return(mm)
    }
    free <- .blocks_free_items(mm)
    lens <- .step1_part_lens(mm)
    at   <- 0L
    for (b in seq_along(mm$models)) {
      n <- lens[[b]]
      mm$models[[b]] <- .step1_unpack_sub(mm$models[[b]],
                                          par[at + seq_len(n)], free[[b]])
      at <- at + n
    }
    # Items held equal across blocks are carried by block one alone.
    if (length(mm$invariant_items) && mm$n_blocks > 1L)
      for (b in 2:mm$n_blocks)
        mm$models[[b]] <- .copy_item_params(mm$models[[b]], mm$models[[1]],
                                            mm$invariant_items)
    return(mm)
  }
  if (inherits(mm, "nested")) {
    lens <- .step1_part_lens(mm)
    at <- 0L
    for (nm in names(mm$models)) {
      n <- lens[[nm]]
      mm$models[[nm]] <- .step1_unpack_sub(mm$models[[nm]], par[at + seq_len(n)])
      at <- at + n
    }
    return(mm)
  }
  .step1_unpack_sub(mm, par)
}

# Full step-one parameter vector: the measurement model followed by the K-1
# free class weights on the log-ratio scale.
.step1_pack <- function(model_state) {
  # A mixture LTA's chain classes (R/lta_stepwise.R): its whole packed vector,
  # class weights included.
  if (inherits(model_state$mm, "lta_frozen")) return(model_state$mm$par)
  pm <- .step1_pack_mm(model_state$mm)
  if (is.null(pm)) return(NULL)
  # A step 1 whose classes were regressed on its direct-effect covariates
  # (.step1_classreg(), R/add_structural.R): that regression's coefficients
  # stand in for the class-size logits.
  if (!is.null(model_state$step1_sm))
    return(c(pm, .step1_pack_sm(model_state$step1_sm)))
  wts <- pmax(model_state$weights, 1e-12)
  c(pm, log(wts[-length(wts)] / wts[length(wts)]))
}

.step1_unpack <- function(model_state, par) {
  if (inherits(model_state$mm, "lta_frozen"))
    return(.lta_frozen_unpack(model_state, par))
  if (!is.null(model_state$step1_sm)) {
    nm <- .step1_mm_len(model_state$mm)
    model_state$mm <- .step1_unpack_mm(model_state$mm, par[seq_len(nm)])
    model_state$step1_sm <- .step1_unpack_sm(model_state$step1_sm,
                                             par[seq_along(par) > nm])
    return(model_state)
  }
  K  <- model_state$n_components
  nm <- length(par) - (K - 1L)
  model_state$mm <- .step1_unpack_mm(model_state$mm, par[seq_len(nm)])
  lr <- c(par[nm + seq_len(K - 1L)], 0)
  lr <- lr - max(lr)
  model_state$weights <- exp(lr) / sum(exp(lr))
  model_state
}

# Step 1's E-step: the measurement model with the class sizes, or with step
# 1's own class regression where it had one (`step1_sm`, on `step1_Y`).
.step1_e <- function(model_state, X) {
  if (is.null(model_state$step1_sm)) {
    model_state$sm <- NULL
    return(e_step(model_state, X, NULL))
  }
  model_state$sm <- model_state$step1_sm
  e_step(model_state, X, model_state$step1_Y)
}

# ------------------------------------------------------------------------------
# Structural-block packing, for a fit whose structural model supplies class
# probabilities directly (`covariate`; see .supplies_class_probs() in
# R/em_core.R) rather than through the pooled `weights` above.
#
# `.step1_pack()`/`.step1_unpack()` above are also called with `sm` present
# (from `.step3_covariate_vcov()`'s Bakk-Oberski-Vermunt correction), and
# there the omission of `sm` is deliberate: "step one" in that formula means
# the measurement-only fit BOV's derivation is stated for, with the step-three
# regression's uncertainty added separately. Extending them to include `sm`
# would silently change that unrelated, already-correct calculation. The
# functions below are additive instead: `.joint_pack()`/`.joint_unpack()`/
# `.joint_ll_case()` are the ones R/vlmr.R calls, and they fall through to the
# plain step-one functions whenever `sm` is absent or does not supply class
# probabilities, so a plain LCA/LPA fit packs exactly as before.
# ------------------------------------------------------------------------------

# Only the "covariate" family has an unconstrained representation here: its
# K x D beta matrix, with the anchor class's row pinned at zero, is already
# unconstrained on the free K-1 rows -- no transform needed, unlike the
# emission families in .step1_pack_sub(). `group_prevalence` parameterises a
# constrained simplex per group instead (R/group_prevalence.R) and has no such
# representation, so it returns NULL here exactly as an unsupported emission
# family does, and the caller falls back to Option A.
.step1_pack_sm <- function(sm) {
  if (!inherits(sm, "covariate")) return(NULL)
  beta <- sm$parameters$beta
  K <- nrow(beta)
  if (K < 2L) return(numeric(0))
  # The softmax is invariant to adding a constant vector to every row of
  # beta, so recentring on row K first makes it exactly zero -- the
  # convention .step1_unpack_sm() assumes -- regardless of which row
  # sort_model_classes() actually left as the all-zero anchor.
  # A binomial (target vs the rest) model packs its free coefficients only,
  # against its own reference class (.covariate_layout(), R/covariate.R);
  # without a target that is row K and every coefficient, as always.
  lay <- .covariate_layout(sm, K, ncol(beta))
  if (lay$ref != K || length(lay$fixed)) {
    beta <- sweep(beta, 2, beta[lay$ref, ], "-")
    return(as.vector(t(beta))[lay$keep])
  }
  beta <- sweep(beta, 2, beta[K, ], "-")
  as.vector(t(beta[seq_len(K - 1L), , drop = FALSE]))
}

.step1_unpack_sm <- function(sm, par) {
  if (!inherits(sm, "covariate")) return(sm)
  beta <- sm$parameters$beta
  K <- nrow(beta); D <- ncol(beta)
  if (K < 2L) return(sm)
  lay <- .covariate_layout(sm, K, D)
  if (lay$ref != K || length(lay$fixed)) {
    v <- numeric(K * D); v[lay$keep] <- par
    sm$parameters$beta <- matrix(v, K, D, byrow = TRUE,
                                 dimnames = dimnames(beta))
    return(sm)
  }
  B <- matrix(par, K - 1L, D, byrow = TRUE)
  sm$parameters$beta <- rbind(B, 0)
  sm
}

# The measurement block followed by the structural block, when `sm` is active;
# otherwise identical to `.step1_pack()`. Returns NULL wherever the extension
# does not reach: `sm`'s family is not packable (`.step1_pack_sm()` above), the
# fit's own structural data was not retained (`model_state$Y`, absent on a fit
# from before this was added), or the fit is a third-step one (`n_steps == 3`)
# -- a step-3 fit's `mm` and `sm` were not estimated under one shared E-step,
# so packing them together would reconstruct a model whose likelihood was never
# the objective anything was optimised against. A two-step fit (`n_steps == 2`)
# is admitted: its `sm` maximises exactly this joint likelihood, with `mm` held
# at the step-1 estimate, and R/twostep_variance.R differentiates the packed
# vector along both blocks for the pseudo-maximum-likelihood variance.
# `lr_test()` refuses the third-step case earlier and more specifically
# (`.is_step3_conditional()`, R/lta_methods.R); this is a second, independent
# guard for any other caller of `.joint_pack()`, chiefly the VLMR K-vs-K+1
# comparison (R/vlmr.R), which has the identical hole for the identical reason.
.joint_pack <- function(model_state) {
  sm <- model_state$sm
  if (is.null(sm) || !.supplies_class_probs(sm)) return(.step1_pack(model_state))
  pm <- .step1_pack_mm(model_state$mm)
  if (is.null(pm)) return(NULL)
  if (!isTRUE(model_state$n_steps %in% c(1, 2)) || is.null(model_state$Y))
    return(NULL)
  ps <- .step1_pack_sm(sm)
  if (is.null(ps)) return(NULL)
  c(pm, ps)
}

.joint_unpack <- function(model_state, par) {
  sm <- model_state$sm
  if (is.null(sm) || !.supplies_class_probs(sm))
    return(.step1_unpack(model_state, par))
  nm <- .step1_mm_len(model_state$mm)
  model_state$mm <- .step1_unpack_mm(model_state$mm, par[seq_len(nm)])
  model_state$sm <- .step1_unpack_sm(sm, par[seq_along(par) > nm])
  model_state
}

# Case-level log-likelihood at an arbitrary joint theta1, mm and sm together.
# Falls through to `.step1_ll_case()` (which reads `model_state$weights`
# instead) whenever `sm` is absent or inactive.
.joint_ll_case <- function(model_state, X, par) {
  sm <- model_state$sm
  if (is.null(sm) || !.supplies_class_probs(sm))
    return(.step1_ll_case(model_state, X, par))
  ms <- .joint_unpack(model_state, par)
  logsumexp(log_likelihood(ms$mm, X) + log_likelihood(ms$sm, model_state$Y),
            MARGIN = 1)
}

# ------------------------------------------------------------------------------
# 3. The corrected variance
# ------------------------------------------------------------------------------

# Sampling variance of the step-one estimates.
#
# `hessian` inverts the numerical observed information of the step-one
# log-likelihood — the textbook estimator. It
# costs O(p^2) likelihood evaluations, so for a large measurement model
# `outer` is used instead: the inverse outer product of the case-level scores
# (BHHH), which needs only the first derivatives that
# have already been computed. Bakk, Oberski & Vermunt (2014, Table 3) cross the
# two choices with everything else and find the difference immaterial.
#
# Returns a list of `V` and the `method` actually used, which is not always the
# one asked for: see the fallback below.
.step1_variance <- function(model_state, X, par, scores, w, method) {
  # `scores` carry w (.step1_case_scores()); a frequency weight's meat takes
  # sqrt(w) instead (.meat_weights()) and counts cases rather than rows.
  wtype   <- model_state$weight_type %||% "sampling"
  outer_v <- function()
    .pinv_scaled(.score_meat(scores * (.meat_weights(w, wtype) / pmax(w, 1e-300)),
                     n = .meat_n(w, wtype)))
  if (method == "outer")
    return(list(V = outer_v(), method = "outer", fallback = FALSE))

  # A latent transition model presented as a frozen measurement model
  # (R/lta_stepwise.R) already carries this matrix: its own model-based
  # covariance is the inverse curvature of the same penalised objective on
  # the same packing, at the same point. Differencing it again costs p^2
  # passes, each a forward-backward per quadrature node under a random
  # intercept (minutes at p = 30).
  V_lta <- .lta_frozen_vcov(model_state, par)
  if (!is.null(V_lta))
    return(list(V = V_lta, method = "hessian", fallback = FALSE))

  # Step 1 maximised the log-likelihood plus its prior (.em_log_prior()), so
  # its information is that sum's curvature. The prior's centre (the item
  # marginals) is a property of the data, held fixed while theta1 moves. A
  # model the prior cannot be priced for (NA) keeps the likelihood alone.
  # The sum runs over the distinct response patterns where the step-one model
  # is a plain categorical one (.step1_patterns()): the same sum, grouped, for
  # the 2p^2 evaluations the Hessian needs. The prior keeps the full data.
  # Every evaluation below unpacks a vector on this one model's shape.
  model_state <- .step1_keep_lens(model_state)
  cp <- .step1_patterns(model_state, X, w)
  Xh <- if (is.null(cp)) X else cp$X
  wh <- if (is.null(cp)) w else cp$w
  mh <- if (is.null(cp)) model_state else cp$ms
  ll <- function(v) sum(wh * .step1_ll_case(mh, Xh, v))
  m0 <- tryCatch(.em_prior_marginals(model_state, X), error = function(e) NULL)
  # With a step-1 class regression its latent prior replaces the class
  # sizes' (whose term is then a constant: the sizes do not move with v).
  sm_lp <- if (!is.null(model_state$step1_sm))
    .qn_sm_prior(model_state$step1_sm, model_state$step1_Y)
  lp_on <- function(Xp, wp) function(v) tryCatch({
    ms <- .step1_unpack(model_state, v)
    if (!is.null(wp)) ms$sample_weights <- wp
    .em_log_prior(ms, Xp, marginals = m0) +
      (if (is.null(sm_lp)) 0 else sm_lp(ms$step1_sm))
  }, error = function(e) NA_real_)
  lp <- lp_on(X, NULL)
  lp0 <- lp(par)
  prior_on <- is.finite(lp0)
  # The prior reads the data through weighted item marginals only, which the
  # pattern table keeps; some families (a multiple-group model's blocks)
  # rebuild them from the data at every call, so price it on the patterns
  # where that gives the same value at `par`.
  if (prior_on && !is.null(cp)) {
    lpc <- lp_on(cp$X, cp$w)
    if (isTRUE(abs(lpc(par) - lp0) <= 1e-10 * (1 + abs(lp0)))) lp <- lpc
  }
  # A second-order growth model has the likelihood's curvature in closed
  # form; only the prior, which reads no cases, is differenced then.
  H <- .step1_closed_hessian(model_state, X, par, w)
  if (is.null(H)) {
    if (prior_on) ll <- local({ f <- ll; function(v) f(v) + lp(v) })
    H <- .step1_grad_hessian(mh, X, par, Xh, wh, prior_on, ll)
    if (is.null(H)) H <- .step1_fd_hessian(ll, par)
  } else if (prior_on) {
    H <- H + .step1_fd_hessian(lp, par)
  }

  V1 <- .pinv_scaled(-H)
  V1 <- (V1 + t(V1)) / 2
  ev <- eigen(V1, symmetric = TRUE, only.values = TRUE)$values
  if (!all(is.finite(ev)) || min(ev) < -1e-8 * max(1, max(ev))) {
    # Bakk, Oberski & Vermunt (2014, p. 527) define the corrected variance as a
    # sum of two positive-definite terms, so an indefinite step-one variance
    # breaks that guarantee. Fall back to the outer-product estimator, which is
    # positive semi-definite by construction; their Table 3 finds the two
    # choices immaterial, so the fallback costs nothing statistical.
    #
    # The `variances_equal` packing gap that used to trigger this routinely was
    # fixed in .step1_pack_sub(); reaching here is now a genuine signal about the
    # geometry of the fit rather than an artefact of the representation.
    return(list(V = outer_v(), method = "outer", fallback = TRUE))
  }
  list(V = V1, method = "hessian", fallback = FALSE)
}

# Step 1's share of a corrected variance under a survey design or sampling
# weights. Step 3's own variance is then a sandwich over the primary sampling
# units, and step 1's estimates are a pseudo-likelihood's too, so their
# variance is measured the same way: the model's own design sandwich
# D1 (B1 - Hp1) D1, with D1 the inverse penalised information from
# .step1_variance(), B1 the design meat of the step-1 case scores `S1`
# (which carry `w`), and Hp1 the curvature of step 1's prior, the part of the
# penalised information no case contributes. The inverse information alone
# treats every case as an independent draw and so ignores the clustering
# (DECISIONS "0.8-A10"). NULL when there is neither a design nor sampling
# weights other than one: the inverse information stands.
.step1_design_vcov <- function(model_state, X, th1, S1, w, D1, strata, cluster,
                               survey) {
  wtype <- model_state$weight_type %||% "sampling"
  if (!isTRUE(survey) && !(identical(wtype, "sampling") && any(w != 1)))
    return(NULL)
  # A latent transition model as step 1 (the stand-in of R/lta_stepwise.R)
  # takes its prior's curvature from the fit, on the stand-in's packing; a
  # fit that does not carry it keeps its model-based covariance.
  Hp1 <- if (inherits(model_state$mm, "lta_frozen"))
    .lta_frozen_prior_hessian(model_state, th1)
  else .step1_prior_hessian(model_state, X, th1)
  if (is.null(Hp1)) return(NULL)
  S  <- S1 * (.meat_weights(w, wtype) / pmax(w, 1e-300))
  B1 <- .score_meat(S, strata, cluster, isTRUE(survey), n = .meat_n(w, wtype))
  V  <- D1 %*% (B1 - Hp1) %*% D1
  (V + t(V)) / 2
}

# The curvature of a step-1 model's log-prior at theta1, zero where the model
# carries no prior (or one that cannot be priced). The prior reads no cases,
# so it is the part of the penalised information a sandwich's meat lacks.
# A step-1 class regression's latent prior is part of it, as in
# .step1_variance().
.step1_prior_hessian <- function(m, X, th1) {
  m0 <- tryCatch(.em_prior_marginals(m, X), error = function(e) NULL)
  sm_lp <- if (!is.null(m$step1_sm)) .qn_sm_prior(m$step1_sm, m$step1_Y)
  lp <- function(v) tryCatch({
    ms <- .step1_unpack(m, v)
    .em_log_prior(ms, X, marginals = m0) +
      (if (is.null(sm_lp)) 0 else sm_lp(ms$step1_sm))
  }, error = function(e) NA_real_)
  if (!is.finite(lp(th1))) return(matrix(0, length(th1), length(th1)))
  .step1_fd_hessian(lp, th1)
}

# The step-one objective's curvature by central differences of its analytic
# gradient: 2p gradient passes where .step1_fd_hessian() takes 2p(p + 1)
# evaluations of the whole likelihood (on a 56-parameter nominal model, 3.2 of
# a corrected step three's 5.2 seconds). The scores and the prior's gradient
# are the finish's (.qn_mixture_scores(), .qn_mixture_prior_grad(),
# R/qn_scores.R), on the finish's packing; the chain rule carries them to the
# step-one packing, through the Jacobian of the map from one packing to the
# other, which reads no data. Used only where every block has those
# derivatives and the result agrees with central differences of `obj` (the
# objective .step1_variance() would difference) at `par`; NULL otherwise,
# and the caller differences `obj` as before.
.step1_grad_hessian <- function(model_state, X, par, Xh, wh, prior_on, obj) {
  # A step 1 with its own class regression (`step1_sm`, a multiple-group
  # model's classes on the group) is the finish's model with that regression
  # as its structural block, on `step1_Y`'s rows (the patterns' where the
  # caller grouped them); both packings carry it as .step1_pack_sm() does.
  s1   <- !is.null(model_state$step1_sm)
  Yh   <- if (s1) model_state$step1_Y
  sync <- function(st) { if (s1) st$sm <- st$step1_sm; st }
  ms <- model_state
  ms$sm <- NULL; ms$frozen <- NULL
  ms <- sync(.step1_unpack(ms, par))
  lay <- tryCatch(.qn_mixture_layout(ms, Yh), error = function(e) NULL)
  if (is.null(lay) || (s1 && !isTRUE(lay$sm_probs))) return(NULL)
  p  <- length(par)
  q_of <- function(v) .qn_mixture_layout(sync(.step1_unpack(ms, v)), Yh)$par
  if (length(tryCatch(q_of(par), error = function(e) NULL)) != length(lay$par))
    return(NULL)
  pg <- if (prior_on) tryCatch(.qn_mixture_prior_grad(ms, lay, X, Yh, NULL),
                               error = function(e) NULL)
  if (prior_on && is.null(pg)) return(NULL)
  nq <- length(lay$par)
  hs <- 1e-6 * pmax(1, abs(par))
  # A coordinate past the wall may sit on the unpacking's clamp (an item
  # probability held at 1 - 1e-10, logit 23.03), where the map is flat
  # outward: it is differenced inward, one-sided, here and below. Without
  # this the map failed the linearity check and its Jacobian was rebuilt at
  # every point, which made this route slower than the one it replaces.
  # Its round trip through a probability 1e-10 from 1 keeps only ~6 digits
  # of the logit, so it takes a step of a hundredth of its size, along which
  # the map is still exactly linear.
  inw <- ifelse(abs(par) > .qn_wall, -sign(par), 0)
  hs[inw != 0] <- 1e-2 * abs(par[inw != 0])
  jac <- function(v) matrix(vapply(seq_len(p), function(j) {
    if (inw[j] != 0) {
      a <- v; a[j] <- a[j] + inw[j] * hs[j]
      return((q_of(a) - q_of(v)) / (inw[j] * hs[j]))
    }
    a <- v; a[j] <- a[j] + hs[j]
    b <- v; b[j] <- b[j] - hs[j]
    (q_of(a) - q_of(b)) / (2 * hs[j])
  }, numeric(nq)), nq)
  # Between most families' two packings the map is linear (logits against
  # another reference category, a log variance against a log standard
  # deviation), so its Jacobian is one matrix; checked along a step of 0.05
  # in every coordinate (inward past the wall), else rebuilt at each point.
  J0 <- jac(par)
  d  <- 0.05 * pmax(1, abs(par)) * rep_len(c(1, -1, 0.5), p)
  d[inw != 0] <- inw[inw != 0] * abs(d[inw != 0])
  Jd  <- as.vector(J0 %*% d)
  tol <- ifelse(abs(lay$par) > .qn_wall, 1e-4 * (1 + abs(Jd)),
                1e-7 * (1 + max(abs(Jd))))
  lin <- isTRUE(all(abs(q_of(par + d) - q_of(par) - Jd) <= tol))
  grad <- function(v) {
    st <- sync(.step1_unpack(ms, v))
    sc <- tryCatch(.qn_mixture_scores(st, lay, Xh, Yh), error = function(e) NULL)
    if (is.null(sc)) return(NULL)
    gq <- colSums(wh * sc$S)
    if (prior_on) {
      # q_of(v), from the state already unpacked at v.
      a <- pg(st, .qn_mixture_layout(st, Yh)$par)
      if (is.null(a)) return(NULL)
      gq <- gq + a$g
    }
    if (length(gq) != nq) return(NULL)
    # At `par` itself the Jacobian is J0, built there just above.
    g <- as.vector(crossprod(if (lin || identical(v, par)) J0 else jac(v), gq))
    if (all(is.finite(g))) g
  }
  g0 <- grad(par)
  if (is.null(g0)) return(NULL)
  h  <- .step1_fd_step * pmax(1, abs(par))
  f0 <- obj(par)
  fd <- vapply(seq_len(p), function(j) {
    a <- par; a[j] <- a[j] + h[j]
    b <- par; b[j] <- b[j] - h[j]
    (obj(a) - obj(b)) / (2 * h[j])
  }, numeric(1))
  if (!all(is.finite(fd)) ||
      max(abs(g0 - fd)) > 1e-5 * (1 + max(abs(fd))) + 1e-9 * abs(f0))
    return(NULL)
  if (!lin) {
    Hq <- .step1_hessian_at_stationary(ms, lay, Xh, wh, prior_on, pg, J0, p, Yh)
    if (!is.null(Hq)) return(Hq)
  }
  H <- matrix(NA_real_, p, p)
  for (j in seq_len(p)) {
    e  <- numeric(p); e[j] <- h[j]
    if (inw[j] != 0) {
      ga <- grad(par + inw[j] * e)
      if (is.null(ga)) return(NULL)
      H[, j] <- (ga - g0) / (inw[j] * h[j])
      next
    }
    ga <- grad(par + e); gb <- grad(par - e)
    if (is.null(ga) || is.null(gb)) return(NULL)
    H[, j] <- (ga - gb) / (2 * h[j])
  }
  (H + t(H)) / 2
}

# The step-one curvature where the map between the two packings is not
# linear. The objective is F(q(theta)), so its Hessian is
#   J' H_q J + sum_m g_q,m d2 q_m / d theta^2,
# J the map's Jacobian and g_q, H_q the gradient and Hessian in the finish's
# packing. At a maximum g_q is zero wherever J is square and invertible (the
# gradient in theta, J' g_q, is zero), so the second term vanishes and the
# curvature is the finish packing's, carried over by J once: 2 nq passes of
# the analytic scores. Differencing theta's gradient instead rebuilds the
# Jacobian at each of its 2p points (4 p^2 packings; on a threshold model with
# groups, p = 47, most of a fit's time). Used only where J is square and well
# conditioned and g_q is zero to the finish's own standard, so the term left
# out is below the differencing error; NULL otherwise.
.step1_hessian_at_stationary <- function(ms, lay, Xh, wh, prior_on, pg, J0, p,
                                         Yh = NULL) {
  nq <- length(lay$par)
  if (nq != p || !is.finite(rc <- rcond(J0)) || rc < 1e-10) return(NULL)
  gradq <- function(q) {
    st <- .qn_mixture_unpack(ms, lay, q)
    sc <- tryCatch(.qn_mixture_scores(st, lay, Xh, Yh), error = function(e) NULL)
    if (is.null(sc)) return(NULL)
    g <- colSums(wh * sc$S)
    if (prior_on) {
      a <- pg(st, q)
      if (is.null(a)) return(NULL)
      g <- g + a$g
    }
    if (length(g) == nq && all(is.finite(g))) g
  }
  q0 <- lay$par
  g0 <- gradq(q0)
  if (is.null(g0)) return(NULL)
  hq  <- .step1_fd_step * pmax(1, abs(q0))
  inw <- ifelse(abs(q0) > .qn_wall, -sign(q0), 0)
  Hq  <- matrix(NA_real_, nq, nq)
  for (j in seq_len(nq)) {
    e <- numeric(nq); e[j] <- hq[j]
    if (inw[j] != 0) {
      ga <- gradq(q0 + inw[j] * e)
      if (is.null(ga)) return(NULL)
      Hq[, j] <- (ga - g0) / (inw[j] * hq[j])
      next
    }
    ga <- gradq(q0 + e); gb <- gradq(q0 - e)
    if (is.null(ga) || is.null(gb)) return(NULL)
    Hq[, j] <- (ga - gb) / (2 * hq[j])
  }
  Hq <- (Hq + t(Hq)) / 2
  if (max(abs(g0)) > .step1_stationary_tol * max(1, abs(diag(Hq)))) return(NULL)
  H <- crossprod(J0, Hq %*% J0)
  (H + t(H)) / 2
}

.step1_stationary_tol <- 1e-6

# The step-one data as distinct response patterns with their summed weights,
# where the measurement model is one of the plain categorical families (whose
# case log-likelihood is a function of the response pattern alone, as in
# .collapse_patterns(), R/em_core.R) and fewer than half the rows are
# distinct. NULL otherwise, and the caller keeps the rows. On 30,000 binary
# cases with 64 patterns the step-three Hessian took 4.5 of a covariate step
# three's 6.4 seconds over the rows.
#
# A binary or ordinal model with direct effects on the items (`_dif`) reads
# each case's covariate pattern as well, and a step 1 with its own class
# regression reads that regression's row (`step1_Y`): the key then includes
# them (.step1_row_key()), and `ms` is the model state restricted to the
# representative rows (.step1_rows()), which is what must be evaluated on
# `X`. For the plain families `ms` is `model_state` itself.
.step1_patterns <- function(model_state, X, w) {
  categorical <- c("bernoulli", "bernoulli_nan", "multinoulli",
                   "multinoulli_nan", "ordinal", "ordinal_nan", "cat_assoc",
                   "bernoulli_dif", "ordinal_dif")
  mm <- model_state$mm
  # A multiple-group model's blocks (one per group, R/group_blocks.R) of
  # those families: a case's likelihood is still a function of its row.
  cat_blocks <- inherits(mm, "blocks") && length(mm$models) &&
    all(vapply(mm$models, function(m) class(m)[1] %in% categorical, TRUE))
  if (!(class(mm)[1] %in% categorical || cat_blocks) || length(w) != nrow(X))
    return(NULL)
  pat <- .pattern_index(X, .step1_row_key(model_state))
  if (sum(pat$rep_row) > nrow(X) / 2) return(NULL)
  list(X = X[pat$rep_row, , drop = FALSE], w = as.vector(rowsum(w, pat$idx)),
       ms = .step1_rows(model_state, which(pat$rep_row)))
}

# What besides the responses a case's step-1 likelihood reads: its covariate
# pattern under direct effects on the items, its row of step 1's own class
# regression. NULL for a plain measurement model.
.step1_row_key <- function(model_state) {
  key <- cbind(if (.is_dif(model_state$mm)) model_state$mm$dif$Z,
               if (!is.null(model_state$step1_sm)) as.matrix(model_state$step1_Y))
  if (is.null(key) || !ncol(key)) NULL else key
}

# The model state on the rows `idx` of the step-1 data: the direct-effect
# covariates' rows (.dif_rows(), R/categorical_dif.R) and step 1's class
# regression's rows. Unchanged for a plain measurement model.
.step1_rows <- function(model_state, idx) {
  if (.is_dif(model_state$mm)) model_state$mm <- .dif_rows(model_state$mm, idx)
  if (!is.null(model_state$step1_sm))
    model_state$step1_Y <- model_state$step1_Y[idx, , drop = FALSE]
  model_state
}

# Symmetric numerical Hessian of a scalar function of the step-one parameter
# vector, by the four-point central second difference on the relative step
# `.fd_hessian_step`. Kept in one place because .step1_variance() and the VLMR
# test (R/vlmr.R) need the same matrix: the former negates and inverts it, the
# latter passes it on as Vuong's `A`.
.step1_fd_hessian <- function(ll, par, step = .fd_hessian_step, h = NULL,
                              round = 1L) {
  p <- length(par)
  if (is.null(h)) h <- step * pmax(1, abs(par))
  H <- matrix(0, p, p)
  for (a in seq_len(p)) {
    for (b in a:p) {
      ea <- numeric(p); ea[a] <- h[a]
      eb <- numeric(p); eb[b] <- h[b]
      H[a, b] <- H[b, a] <-
        (ll(par + ea + eb) - ll(par + ea - eb) -
           ll(par - ea + eb) + ll(par - ea - eb)) / (4 * h[a] * h[b])
    }
  }
  # Steps too coarse for a coordinate's own standard error are resized and
  # the whole matrix differenced again, until they settle (.fd_refine_steps(),
  # R/utils.R).
  if (round < 5L) {
    hr <- .fd_refine_steps(h, -diag(H))
    if (length(attr(hr, "refined")))
      return(.step1_fd_hessian(ll, par, h = as.vector(hr), round = round + 1L))
  }
  H
}

# The step-one log-likelihood's curvature in closed form, where the model has
# one: a second-order growth mixture (.sog_hessian(), R/second_order.R, which
# packs the parameters as .step1_pack() does, class sizes as log-ratios to the
# last class). One pass over the response patterns replaces the 2 p^2
# evaluations of the whole likelihood that .step1_fd_hessian() needs: 19 of a
# corrected step three's 20 seconds on 900 cases with missing items. NULL
# elsewhere, and the caller differences.
.step1_closed_hessian <- function(model_state, X, par, w) {
  if (is.null(model_state$mm$sog) || length(w) != nrow(X)) return(NULL)
  ms <- .step1_unpack(model_state, par)
  L  <- sweep(log_likelihood(ms$mm, X), 2, log(pmax(ms$weights, 1e-300)), "+")
  R  <- exp(L - logsumexp(L, MARGIN = 1))
  out <- tryCatch(.qn_sn_hessian(ms$mm, X, R, w, ms$weights),
                  error = function(e) NULL)
  if (is.null(out) || !identical(dim(out$H), c(length(par), length(par))))
    return(NULL)
  out$H
}

# Case-level step-one log-likelihood at an arbitrary theta1.
.step1_ll_case <- function(model_state, X, par) {
  ms <- .step1_unpack(model_state, par)
  if (!is.null(ms$step1_sm))
    return(logsumexp(log_likelihood(ms$mm, X) +
                       log_likelihood(ms$step1_sm, ms$step1_Y), MARGIN = 1))
  logsumexp(sweep(log_likelihood(ms$mm, X), 2,
                  log(pmax(ms$weights, 1e-300)), "+"), MARGIN = 1)
}

# Case-level step-one scores, by central differences of the case-level
# log-likelihood: p1 pairs of evaluations for the whole n x p1 matrix. Shared
# by the step-three correction above and the two-step variance
# (R/twostep_variance.R), both of which hand the matrix to .step1_variance().
.step1_case_scores <- function(model_state, X, th1, w) {
  p1 <- length(th1)
  # A latent transition model's scores in closed form, at the point it was
  # packed at (.lta_frozen_case_scores(), R/lta_stepwise.R).
  if (inherits(model_state$mm, "lta_frozen") && length(w) == nrow(X) &&
      length(model_state$mm$par) == p1 &&
      max(abs(model_state$mm$par - th1)) <= 1e-12) {
    # `X` is the stand-in's column of case indices, so a row subset reads
    # the matching rows.
    S1 <- .lta_frozen_case_scores(model_state)
    if (!is.null(S1)) return(w * S1[X[, 1L], , drop = FALSE])
  }
  # A second-order growth model's scores in closed form (.sog_scores(),
  # R/second_order.R), then the class-size logits' r_ik - pi_k.
  if (!is.null(model_state$mm$sog) && length(w) == nrow(X)) {
    ms <- .step1_unpack(model_state, th1)
    L  <- sweep(log_likelihood(ms$mm, X), 2, log(pmax(ms$weights, 1e-300)), "+")
    R  <- exp(L - logsumexp(L, MARGIN = 1))
    K  <- ms$n_components
    S1 <- tryCatch(cbind(.sog_scores(ms$mm, X, R),
                         sweep(R[, -K, drop = FALSE], 2, ms$weights[-K], "-")),
                   error = function(e) NULL)
    if (!is.null(S1) && ncol(S1) == p1 && all(is.finite(S1))) return(w * S1)
  }
  h1 <- .step1_fd_step * pmax(1, abs(th1))
  S1 <- vapply(seq_len(p1), function(m) {
    a <- th1; a[m] <- a[m] + h1[m]
    b <- th1; b[m] <- b[m] - h1[m]
    w * (.step1_ll_case(model_state, X, a) -
           .step1_ll_case(model_state, X, b)) / (2 * h1[m])
  }, numeric(nrow(X)))
  dim(S1) <- c(nrow(X), p1)
  S1
}

#' @keywords internal
#' @noRd
#
# Variance-covariance matrix of a step-three covariate model.
#
# @param model_state Fitted mixture model whose `mm` is the frozen step-one
#   measurement model and whose `sm` is the covariate model.
# @param X Indicator matrix the measurement model was fitted to.
# @param Zmat Step-three design matrix, intercept column included.
# @param resp1 n x K step-one posterior probabilities.
# @param Cn Row-normalised classification table, or NULL for an unadjusted
#   (`correction = "none"`) third step.
# @param w Case weights of the step-3 regression.
# @param se One of "corrected", "robust", "hessian".
# @param w1 Case weights of step 1 and of the classification table. It differs
#   from `w` only when cases missing a predictor are listwise deleted: they
#   still count in step 1 and in the table, and weigh zero in step 3.
#
# @return A list with `V` (the K*D square covariance matrix, the anchored class
#   padded with zeros) and `method`, a label naming the estimator used.
.step3_covariate_vcov <- function(model_state, X, Zmat, resp1, Cn, w,
                                  se = "corrected",
                                  assignment = "proportional", w1 = w) {
  K <- model_state$n_components
  D <- ncol(Zmat)
  sm <- model_state$sm
  # The free parameters are classes 1..K-1, class K being the anchor .fit_mnl()
  # pins at zero. Every caller runs before sort_model_classes(), which is what
  # keeps the anchor in the last row and lets pad() put the zero block there.
  beta <- sm$parameters$beta
  if (K < 2L || D < 1L)
    return(list(V = matrix(0, K * D, K * D), method = "None (no free parameters)"))

  # A binomial (target vs the rest) model: its reference class is swapped into
  # last place and every piece below is taken over its free coefficients `kp`
  # only; pad() puts the result back in the original K*D layout, zero on the
  # reference class and on the fixed slopes (.covariate_perm(), R/covariate.R).
  pm <- .covariate_perm(.covariate_layout(sm, K, D), K, D)
  kp <- pm$kp
  resp1_0 <- resp1
  if (pm$active) {
    beta  <- beta[pm$perm, , drop = FALSE]
    beta  <- sweep(beta, 2, beta[K, ], "-")
    resp1 <- resp1[, pm$perm, drop = FALSE]
    if (!is.null(Cn)) Cn <- .cn_perm(Cn, pm$perm)
  }
  pad <- function(V) {
    out <- matrix(0, K * D, K * D)
    if (length(kp)) out[kp, kp] <- V
    if (pm$active) out <- out[pm$pidx, pm$pidx, drop = FALSE]
    out
  }

  pieces <- .step3_pieces(beta, Zmat, resp1, Cn)
  # The penalised objective's curvature: the data's plus the prior's (see the
  # note above .step3_scores()). Every estimator below inverts this, including
  # the sensitivity J of the corrected one, since the step-1 parameters move
  # the estimate through the same penalised score equations.
  Hp     <- .covariate_prior_derivs(beta, Zmat, .bayes_alpha(sm, "latent"),
                                    w)$hessian[kp, kp, drop = FALSE]
  H3     <- .step3_hessian(pieces, Zmat, w, resp1, K)[kp, kp, drop = FALSE] + Hp
  H3_inv <- .pinv_scaled(-H3)

  if (identical(se, "hessian"))
    return(list(V = pad(H3_inv), method = "Observed information (step 3 only)"))

  # --- D3: sandwich over case-level (or PSU-level) scores ---------------------
  # Frequency weights enter the meat as sqrt(w) (.meat_weights()).
  wtype  <- model_state$weight_type %||% "sampling"
  S      <- .step3_scores(pieces, Zmat, .meat_weights(w, wtype), K)[, kp,
                                                                  drop = FALSE]
  survey <- isTRUE(model_state$sm$has_survey_design) &&
    length(model_state$sm$strata) == nrow(Zmat) &&
    length(model_state$sm$cluster) == nrow(Zmat)

  D3 <- H3_inv %*% (.score_meat(S, model_state$sm$strata,
                                model_state$sm$cluster, survey,
                                n = .meat_n(w, wtype)) - Hp) %*%
    H3_inv
  label_D3 <- if (isTRUE(model_state$sm$has_survey_design))
    "survey-linearized" else "robust"

  if (!identical(se, "corrected"))
    return(list(V = pad(D3),
                method = sprintf("Step-3 sandwich (%s)", label_D3)))

  # --- The step-one uncertainty term ------------------------------------------
  th1 <- .step1_pack(model_state)
  if (is.null(th1) || !length(th1))
    return(list(V = pad(D3),
                method = sprintf(paste("Step-3 sandwich (%s); step-1 correction",
                                       "unavailable for this measurement model"),
                                 label_D3),
                step1_unavailable = TRUE))

  p1 <- length(th1)
  h1 <- .step1_fd_step * pmax(1, abs(th1))
  # The differencing below unpacks ~4 p1 vectors on this one model's shape.
  model_state <- .step1_keep_lens(model_state)

  # Total step-three score as a function of theta1, at theta3 held fixed. The
  # posteriors and the classification table move with theta1, and so does the
  # assignment under proportional assignment. A modal assignment is held where
  # step 2 put it (`resp1` is then the one-hot A1): only the table built from
  # it moves, which is the function `fit_ml()` actually maximised. Without a
  # table (`correction = "none"`) nothing then moves, and the step-1 term is
  # zero: the assigned classes are data to the uncorrected step 3.
  modal <- identical(assignment, "modal")

  # Cases that share a response pattern and a design row (and, under modal
  # assignment, an assigned class) are interchangeable here: step 1's E-step
  # reads the pattern, step 3's score the design row, and step 1's case score
  # is the case's weight times its pattern's. Where step 1 is a plain
  # categorical model (.step1_patterns()), the differencing below runs on one
  # row per such cell, weighted, with no approximation. Where step 1 also
  # reads a covariate row (direct effects on the items, its own class
  # regression: .step1_row_key()) that row joins the key, and the model state
  # is restricted to the representative rows (.step1_rows()); a table per
  # group is read through its group, which the key determines.
  Xs <- X; Zs <- Zmat; As <- resp1_0; ws <- w; w1s <- w1; pat <- NULL
  ms_s <- model_state; Cs <- Cn
  if (length(w1) == nrow(X) && !is.null(.step1_patterns(model_state, X, w1))) {
    key <- .step1_row_key(model_state)
    pat <- .pattern_index(X, key)
    ci  <- .pattern_index(X, cbind(key, Zmat, if (modal)
      max.col(resp1_0, ties.method = "first")))
    if (sum(ci$rep_row) <= nrow(X) / 2) {
      Xs  <- X[ci$rep_row, , drop = FALSE]
      Zs  <- Zmat[ci$rep_row, , drop = FALSE]
      As  <- resp1_0[ci$rep_row, , drop = FALSE]
      ws  <- as.vector(rowsum(w, ci$idx))
      w1s <- as.vector(rowsum(w1, ci$idx))
      ms_s <- .step1_rows(model_state, which(ci$rep_row))
      Cs  <- .cn_rows(Cn, which(ci$rep_row))
    }
  }
  # A latent transition model moves the posteriors analytically
  # (.lta_frozen_resp_path(), R/lta_stepwise.R); its rows are never reduced.
  rpath <- if (is.null(pat) && identical(Xs, X))
    .lta_frozen_resp_path(model_state, X, th1)
  s3_of <- function(v) {
    r <- if (!is.null(rpath)) rpath(v - th1) else {
      ms <- .step1_unpack(ms_s, v)
      ms$sm <- NULL
      exp(.step1_e(ms, Xs)$log_resp)
    }
    A  <- if (modal) As else r
    Cv <- if (is.null(Cn)) NULL
          else if (.cn_is_grouped(Cn)) .cn_grouped(r, A, w1s, Cs$g)
          else sweep(t(r * w1s) %*% A, 1, colSums(r * w1s), "/")
    if (pm$active) {
      A <- A[, pm$perm, drop = FALSE]
      if (!is.null(Cv)) Cv <- .cn_perm(Cv, pm$perm)
    }
    colSums(.step3_scores(.step3_pieces(beta, Zs, A, Cv), Zs, ws, K))[kp]
  }

  Cmat <- vapply(seq_len(p1), function(m) {
    a <- th1; a[m] <- a[m] + h1[m]
    b <- th1; b[m] <- b[m] - h1[m]
    (s3_of(a) - s3_of(b)) / (2 * h1[m])
  }, numeric(length(kp)))
  dim(Cmat) <- c(length(kp), p1)

  S1 <- if (is.null(pat)) .step1_case_scores(model_state, X, th1, w1) else
    w1 * .step1_case_scores(.step1_rows(model_state, which(pat$rep_row)),
                            X[pat$rep_row, , drop = FALSE], th1,
                            rep(1, sum(pat$rep_row)))[pat$idx, , drop = FALSE]

  d1_method <- if (p1 <= .step1_hessian_max) "hessian" else "outer"
  if (d1_method == "outer")
    message(sprintf(paste("Step-1 variance for the corrected standard errors",
                          "uses the outer-product estimator: the measurement",
                          "model has %d parameters (limit %d for the numerical",
                          "Hessian)."), p1, .step1_hessian_max))
  d1 <- .step1_variance(model_state, X, th1, S1, w1, d1_method)
  D1 <- d1$V
  # Under a design or sampling weights step 1 is measured as step 3 is.
  D1s <- .step1_design_vcov(model_state, X, th1, S1, w1, D1,
                            model_state$sm$strata, model_state$sm$cluster,
                            survey)
  if (!is.null(D1s)) D1 <- D1s

  J  <- H3_inv %*% Cmat
  V  <- D3 + J %*% D1 %*% t(J)

  list(V = pad(V),
       method = sprintf("Bakk-Oberski-Vermunt corrected (%s step 3, %s step 1)%s",
                        label_D3, if (is.null(D1s)) d1$method else label_D3,
                        if (isTRUE(d1$fallback))
                          "; step-1 Hessian was not positive definite" else ""))
}

# Above this many step-one parameters the numerical Hessian's O(p^2) likelihood
# evaluations stop being worth their cost and the outer-product estimator is
# used instead. 100 parameters is ~20,000 evaluations, a few seconds on a
# typical model; the estimators are asymptotically equivalent either way.
.step1_hessian_max <- 100L

# Relative steps for the finite differences taken with respect to the step-one
# parameters. They live on logit/log/identity scales, so each step is scaled by
# max(1, |theta|) to stay meaningful for an item probability pushed far out on
# the logit scale.
#
# A first difference (a score) rounds to about eps * |ll| / h, where ll is one
# case's log-likelihood, so 1e-5 is safe for it. A second difference of the
# whole-sample log-likelihood rounds to about eps * |LL| / h^2, and |LL| grows
# with n: at 1e-5 and |LL| ~ 1e4 that is ~0.02 per element, which moved
# standard errors by up to 1.3% on a latent transition step 1 and by 2.7% on
# the inverse of VLMR's A. Every second difference therefore uses 2e-4: across
# binary, continuous (raw and standardised scale, mean 100 with sd 2 among
# them), DIF and latent transition fits with |LL| from 1e3 to 4e5, steps from
# 1e-4 to 5e-4 agree to 1e-4 in every standard error, and 2e-4 is the most
# accurate step against a Richardson extrapolation wherever that is defined.
.step1_fd_step   <- 1e-5
.fd_hessian_step <- 2e-4

# Design matrix a covariate model builds from Y, kept in one place so that the
# variance code and `m_step.covariate()` cannot drift apart.
.covariate_design <- function(sm, Y) {
  Z <- complete_covariates(as.matrix(Y))
  if (isTRUE(sm$intercept)) cbind(1, Z) else Z
}

# Compute and attach the step-three variance to a covariate sub-model. Shared by
# the ML-adjusted path in `fit_ml()` and the unadjusted path in
# `fit_mixture_internal()`; `Cn = NULL` selects the latter.
.attach_step3_covariate_vcov <- function(model_state, X, Y, resp1, Cn, w,
                                         se = "corrected",
                                         assignment = "proportional",
                                         w1 = w) {
  if (!inherits(model_state$sm, "covariate")) return(model_state)
  if (identical(se, "none")) return(model_state)

  Zmat <- .covariate_design(model_state$sm, Y)
  res  <- tryCatch(
    .step3_covariate_vcov(model_state, X, Zmat, resp1, Cn, w, se = se,
                          assignment = assignment, w1 = w1),
    error = function(e) {
      warning(sprintf(
        "Step-3 covariate standard errors fell back to the Q-function Hessian: %s",
        conditionMessage(e)), call. = FALSE)
      NULL
    })
  if (is.null(res)) return(model_state)
  if (identical(se, "corrected") && isTRUE(res$step1_unavailable))
    .warn_step1_unavailable(model_state$mm)

  model_state$sm$parameters$V_robust <- res$V
  model_state$sm$parameters$V_method <- res$method
  model_state
}

# `se = "corrected"` asked for step 1's uncertainty and the measurement model
# has no packing to carry it (`.step1_families`), so what is reported is the
# estimator `se = "robust"` names. That substitution is said at fit time, not
# left to the one line of summary() that labels it.
.warn_step1_unavailable <- function(mm, reported = "the step-3 sandwich",
                                     instead = "robust") {
  warning(sprintf(paste(
    "The corrected standard errors are not available for a %s measurement",
    "model: the covariate standard errors reported are %s, which omits the",
    "uncertainty in step 1's estimates and so is too narrow when the classes",
    "are poorly separated. Set `se = \"%s\"` to request that estimator",
    "explicitly. See ?covariate_se."),
    if (inherits(mm, "mixreg")) "mixture regression" else
      sprintf("`%s`", class(mm)[1]), reported, instead), call. = FALSE)
}
