#' Direct and Indirect Effects of the Classes Through a Mediator
#'
#' @description
#' For a model fitted with [add_outcome()]`(mediators = )`, splits the
#' difference that belonging to one class rather than another makes to each
#' distal outcome into the part carried by the mediator (the indirect effect)
#' and the rest (the direct effect), with delta-method standard errors.
#'
#' @details
#' Write \eqn{\mu_j = a_j + g'\bar z} for the mean mediator in class \eqn{j}
#' at the covariate means \eqn{\bar z} of the step-3 sample, \eqn{c_j} for the
#' outcome's intercept in class \eqn{j} and \eqn{b_j} for its slope on the
#' mediator (one value for every class unless `mediator_slopes =
#' "class_specific"`). Comparing class \eqn{k} with the reference class
#' \eqn{r}, the counterfactual effects (Robins & Greenland, 1992; Pearl,
#' 2001; VanderWeele, 2015) are, for a linear outcome and mediator,
#' \describe{
#'   \item{TE}{total effect, \eqn{c_k - c_r + b_k\mu_k - b_r\mu_r};}
#'   \item{PNDE}{pure natural direct effect, \eqn{c_k - c_r + (b_k - b_r)\mu_r}:
#'     the change if the class changed but the mediator stayed at the level
#'     typical of the reference class;}
#'   \item{TNIE}{total natural indirect effect, \eqn{b_k(\mu_k - \mu_r)}: the
#'     change from moving the mediator alone, in class \eqn{k};}
#'   \item{TNDE}{total natural direct effect, \eqn{c_k - c_r + (b_k - b_r)\mu_k};}
#'   \item{PNIE}{pure natural indirect effect, \eqn{b_r(\mu_k - \mu_r)}.}
#' }
#' TE = PNDE + TNIE = TNDE + PNIE. With one slope shared by the classes the
#' two direct effects are equal (\eqn{c_k - c_r}) and so are the two indirect
#' ones (\eqn{b(a_k - a_r)}), the familiar product of coefficients; with
#' class-specific slopes the class also changes how the mediator acts, and
#' the decomposition depends on which class's slope is used (Muthén &
#' Asparouhov, 2015). Because the model is linear, the effects at the
#' covariate means equal the effects averaged over the sample.
#'
#' **Binary mediator or outcome.** Every effect is a contrast of two
#' counterfactual means, \eqn{Q(k, r) = E[Y(k, M(r))]}: the mean outcome
#' under class \eqn{k}'s outcome model with the mediator distributed as in
#' class \eqn{r} (Pearl, 2001; Muthén, 2011; VanderWeele, 2015):
#' \deqn{Q(k, r) = \sum_{m = 0, 1} P(M = m \mid r, z)\, E[Y \mid k, m, z]}
#' for a binary mediator, and the same integral over the normal mediator of
#' class \eqn{r} for a continuous one (40-point Gauss-Hermite quadrature when
#' the outcome is binary; exact otherwise), where \eqn{E[Y \mid k, m, z]} is
#' a probability for a binary outcome. Then TE = \eqn{Q(k,k) - Q(r,r)}, PNDE
#' = \eqn{Q(k,r) - Q(r,r)}, TNIE = \eqn{Q(k,k) - Q(k,r)}, TNDE =
#' \eqn{Q(k,k) - Q(r,k)} and PNIE = \eqn{Q(r,k) - Q(r,r)}; with a linear
#' mediator and outcome these are exactly the formulas above. A binary
#' outcome's effects are risk differences by default; `scale = "ratio"` gives
#' risk ratios and `"odds_ratio"` odds ratios, which multiply (TE = PNDE
#' \eqn{\times} TNIE) rather than add (Hammerton et al., 2024). Their
#' intervals are formed on the log scale.
#'
#' **Covariates.** When anything is binary the model is not linear in the
#' covariates, so the effect at the covariate means (`covariates_at =
#' "means"`, the default) and the average of every case's effect
#' (`covariates_at = "average"`, over the step-3 sample, with its weights)
#' differ. The first is the effect for a case with average covariates; the
#' second is the effect in the population the sample represents.
#'
#' The standard errors are the delta method on the step-3 covariance of
#' every path at once (the class sizes, the mediator's and the outcomes'
#' equations), so they carry the covariance between the class-to-mediator
#' and mediator-to-outcome paths, and, under `se = "corrected"`, step 1's
#' uncertainty. They rest on the usual assumptions of mediation analysis:
#' no unmeasured confounding of the class-outcome, class-mediator and
#' mediator-outcome relations given the covariates. With a latent class as
#' the exposure the class is not randomised, so the covariates should
#' include what drives both the mediator and the outcome.
#'
#' @param fit A model returned by [add_outcome()] with `mediators`.
#' @param reference The class the others are compared with. Default 1.
#' @param level Confidence level of the intervals. Default 0.95.
#' @param scale For a binary outcome: `"difference"` (default; risk
#'   differences), `"ratio"` (risk ratios) or `"odds_ratio"`. A continuous
#'   outcome's effects are always differences.
#' @param covariates_at `"means"` (default) evaluates the effects at the
#'   covariate means of the step-3 sample; `"average"` averages every case's
#'   effect over that sample. The two agree when the mediator and the outcome
#'   are continuous.
#'
#' @return A data frame with one row per outcome, comparison and effect:
#'   `outcome`, `comparison`, `effect`, `estimate`, `se`, `z`, `p`, `lower`,
#'   `upper`. For a ratio, `z` and `p` test a ratio of 1 on the log scale.
#'
#' @references
#' Robins, J. M., & Greenland, S. (1992). Identifiability and
#' exchangeability for direct and indirect effects. \emph{Epidemiology},
#' \emph{3}(2), 143–155. \doi{10.1097/00001648-199203000-00013}
#'
#' Pearl, J. (2001). Direct and indirect effects. In \emph{Proceedings of
#' the Seventeenth Conference on Uncertainty in Artificial Intelligence}
#' (pp. 411–420). Morgan Kaufmann.
#'
#' VanderWeele, T. J. (2015). \emph{Explanation in causal inference: Methods
#' for mediation and interaction}. Oxford University Press.
#'
#' Muthén, B. (2011). Applications of causally defined direct and indirect
#' effects in mediation analysis using SEM in Mplus. Technical report.
#'
#' Hammerton, G., Heron, J., Lewis, K., Tilling, K., & Vansteelandt, S.
#' (2024). Counterfactual mediation analysis with a latent class exposure.
#' \emph{Multivariate Behavioral Research}, \emph{59}(4), 818–840.
#' \doi{10.1080/00273171.2024.2335394}
#'
#' Muthén, B., & Asparouhov, T. (2015). Causal effects in mediation
#' modeling: An introduction with applications to latent variables.
#' \emph{Structural Equation Modeling}, \emph{22}(1), 12–23.
#' \doi{10.1080/10705511.2014.935843}
#'
#' @seealso [add_outcome()] (argument `mediators`).
#'
#' @examples
#' set.seed(2)
#' n  <- 400
#' cl <- rbinom(n, 1, 0.5) + 1
#' items <- sapply(1:5, function(j) rbinom(n, 1, c(0.8, 0.2)[cl]))
#' m  <- c(0, 1)[cl] + rnorm(n)
#' y  <- 0.3 * (cl == 2) + 0.5 * m + rnorm(n)
#' fit <- fit_mixture(items, n_classes = 2, measurement = "binary")
#' med <- add_outcome(fit, y, mediators = m)
#' mediation_effects(med)
#'
#' @export
mediation_effects <- function(fit, reference = 1, level = 0.95,
                              scale = c("difference", "ratio", "odds_ratio"),
                              covariates_at = c("means", "average")) {
  scale <- match.arg(scale)
  covariates_at <- match.arg(covariates_at)
  sm <- fit$sm
  j  <- if (inherits(sm, "nested"))
    which(vapply(sm$models, inherits, logical(1), "mediation_path")) else integer(0)
  if (!length(j))
    stop(paste0("`fit` has no mediator. Fit one with ",
                "add_outcome(fit, outcome, mediators = ...)."), call. = FALSE)
  mp <- sm$models[[j]]
  K  <- mp$n_components
  reference <- as.integer(reference)
  if (length(reference) != 1L || is.na(reference) || reference < 1L || reference > K)
    stop(sprintf("`reference` must be one class number between 1 and %d.", K),
         call. = FALSE)
  if (!is.numeric(level) || length(level) != 1L || level <= 0 || level >= 1)
    stop("`level` must be one number between 0 and 1.", call. = FALSE)
  V <- sm$parameters$vcov_joint
  if (is.null(V))
    stop("This fit kept no joint covariance, so the effects have no standard errors.",
         call. = FALSE)
  idx <- grep(paste0("^", names(sm$models)[j], "\\["), rownames(V))
  Vb  <- V[idx, idx, drop = FALSE]
  th  <- .mp_pack(mp)
  D   <- mp$n_outcomes
  types <- mp$types %||% rep("gaussian", D + 1L)
  mbin <- types[1L] == "binary"; ybin <- types[-1L] == "binary"
  out_names <- mp$names$outcomes %||% paste0("Y", seq_len(D))
  others <- setdiff(seq_len(K), reference)
  if (covariates_at == "means") {
    Zr <- matrix(mp$zbar %||% numeric(0), 1L); wr <- 1
  } else {
    Zr <- mp$zsample$Z %||% matrix(mp$zbar %||% numeric(0), 1L)
    wr <- mp$zsample$w %||% 1
    wr <- rep_len(wr, nrow(Zr)) / sum(rep_len(wr, nrow(Zr)))
  }
  sc <- ifelse(ybin, scale, "difference")
  enames <- c("TE", "PNDE", "TNIE", "TNDE", "PNIE")

  eff <- function(t) {
    p <- .mp_unpack(mp, t)$parameters
    r <- reference
    unlist(lapply(seq_len(D), function(jj) {
      Q <- function(a, b) sum(wr * .med_Q(p, mbin, ybin[jj], jj, a, b, Zr))
      unlist(lapply(others, function(k) {
        qkk <- Q(k, k); qrr <- Q(r, r); qkr <- Q(k, r); qrk <- Q(r, k)
        num <- c(qkk, qkr, qkk, qkk, qrk)
        den <- c(qrr, qrr, qkr, qrk, qrr)
        switch(sc[jj], difference = num - den, ratio = num / den,
               odds_ratio = (num / (1 - num)) / (den / (1 - den)))
      }))
    }))
  }
  est <- eff(th)
  h   <- 1e-6 * pmax(1, abs(th))
  J   <- vapply(seq_along(th), function(i) {
    e <- replace(numeric(length(th)), i, h[i])
    (eff(th + e) - eff(th - e)) / (2 * h[i])
  }, numeric(length(est)))
  J   <- matrix(J, length(est))
  se  <- sqrt(pmax(diag(J %*% Vb %*% t(J)), 0))
  zc  <- stats::qnorm(1 - (1 - level) / 2)
  n_o <- length(others)
  is_ratio <- rep(sc != "difference", each = 5L * n_o)
  zs  <- ifelse(is_ratio, log(est) / (se / est), est / se)
  lo  <- ifelse(is_ratio, exp(log(est) - zc * se / est), est - zc * se)
  hi  <- ifelse(is_ratio, exp(log(est) + zc * se / est), est + zc * se)
  res <- data.frame(
    outcome    = rep(out_names, each = 5L * n_o),
    comparison = rep(rep(sprintf("Class %d vs %d", others, reference), each = 5L), D),
    effect     = rep(enames, n_o * D),
    estimate   = est, se = se, z = zs,
    p          = 2 * stats::pnorm(-abs(zs)),
    lower      = lo, upper = hi,
    stringsAsFactors = FALSE)
  attr(res, "level") <- level
  attr(res, "mediator") <- mp$names$mediator
  attr(res, "zbar") <- mp$zbar %||% numeric(0)
  attr(res, "scale") <- stats::setNames(sc, out_names)
  attr(res, "covariates_at") <- covariates_at
  attr(res, "binary") <- c(mediator = mbin, stats::setNames(ybin, out_names))
  class(res) <- c("mediation_effects", "data.frame")
  res
}

# Q(k, r) = E[Y_j(k, M(r))] for each row of `Zr`: outcome model of class k,
# mediator distributed as in class r, at those covariates.
.med_Q <- function(p, mbin, ybin, j, k, r, Zr) {
  q  <- ncol(Zr)
  zg <- if (q) drop(Zr %*% p$g) else rep(0, nrow(Zr))
  dz <- if (q) drop(Zr %*% p$dz[, j]) else 0
  mu <- p$a[r] + zg
  Ey <- function(mv) {
    eta <- p$cint[k, j] + p$b[k, j] * mv + dz
    if (ybin) stats::plogis(eta) else eta
  }
  if (mbin) return((1 - stats::plogis(mu)) * Ey(0) + stats::plogis(mu) * Ey(1))
  if (!ybin) return(Ey(mu))
  gh <- .mg_gh(40L)
  out <- 0
  for (i in seq_along(gh$x)) out <- out + gh$w[i] * Ey(mu + sqrt(p$vm) * gh$x[i])
  out
}

#' @export
print.mediation_effects <- function(x, digits = 3, ...) {
  at <- if (identical(attr(x, "covariates_at"), "average"))
    "averaged over the sample's covariates" else "covariates at their means"
  cat(sprintf("Effects of class membership through %s (counterfactual; %s)\n",
              attr(x, "mediator") %||% "the mediator", at))
  sc <- attr(x, "scale")
  bin <- attr(x, "binary")
  if (length(bin) && any(bin[-1L])) {
    lab <- c(difference = "risk differences", ratio = "risk ratios",
             odds_ratio = "odds ratios")
    cat(sprintf("Binary outcome%s (%s): %s.\n", if (sum(bin[-1L]) > 1L) "s" else "",
                paste(names(bin)[-1L][bin[-1L]], collapse = ", "),
                lab[sc[bin[-1L]][1L]]))
  }
  y <- as.data.frame(unclass(x), stringsAsFactors = FALSE)
  num <- c("estimate", "se", "z", "lower", "upper")
  y[num] <- lapply(y[num], round, digits)
  y$p <- format.pval(y$p, digits = 2, eps = 1e-4)
  names(y)[names(y) %in% c("lower", "upper")] <-
    sprintf(c("%g%% lower", "%g%% upper"), 100 * (attr(x, "level") %||% 0.95))
  print(y, row.names = FALSE)
  if (length(sc) && any(sc != "difference"))
    cat("Ratios: TE = PNDE x TNIE = TNDE x PNIE; differences add. See ?mediation_effects.\n")
  else cat("TE = PNDE + TNIE = TNDE + PNIE. See ?mediation_effects.\n")
  invisible(x)
}
