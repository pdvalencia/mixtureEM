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
#'
#' @return A data frame with one row per outcome, comparison and effect:
#'   `outcome`, `comparison`, `effect`, `estimate`, `se`, `z`, `p`, `lower`,
#'   `upper`.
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
mediation_effects <- function(fit, reference = 1, level = 0.95) {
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
  zbar <- mp$zbar %||% numeric(0)
  D   <- mp$n_outcomes
  out_names <- mp$names$outcomes %||% paste0("Y", seq_len(D))
  others <- setdiff(seq_len(K), reference)

  eff <- function(t) {
    p  <- .mp_unpack(mp, t)$parameters
    mu <- p$a + if (length(zbar)) sum(p$g * zbar) else 0
    r  <- reference
    unlist(lapply(seq_len(D), function(jj) unlist(lapply(others, function(k) {
      cc <- p$cint[, jj]; b <- p$b[, jj]
      pnde <- cc[k] - cc[r] + (b[k] - b[r]) * mu[r]
      tnie <- b[k] * (mu[k] - mu[r])
      tnde <- cc[k] - cc[r] + (b[k] - b[r]) * mu[k]
      pnie <- b[r] * (mu[k] - mu[r])
      c(pnde + tnie, pnde, tnie, tnde, pnie)
    }))))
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
  res <- data.frame(
    outcome    = rep(out_names, each = 5L * n_o),
    comparison = rep(rep(sprintf("Class %d vs %d", others, reference), each = 5L), D),
    effect     = rep(c("TE", "PNDE", "TNIE", "TNDE", "PNIE"), n_o * D),
    estimate   = est, se = se, z = est / se,
    p          = 2 * stats::pnorm(-abs(est / se)),
    lower      = est - zc * se, upper = est + zc * se,
    stringsAsFactors = FALSE)
  attr(res, "level") <- level
  attr(res, "mediator") <- mp$names$mediator
  attr(res, "zbar") <- zbar
  class(res) <- c("mediation_effects", "data.frame")
  res
}

#' @export
print.mediation_effects <- function(x, digits = 3, ...) {
  cat(sprintf(paste0("Effects of class membership through %s (counterfactual; ",
                     "covariates at their means)\n"),
              attr(x, "mediator") %||% "the mediator"))
  y <- as.data.frame(unclass(x), stringsAsFactors = FALSE)
  num <- c("estimate", "se", "z", "lower", "upper")
  y[num] <- lapply(y[num], round, digits)
  y$p <- format.pval(y$p, digits = 2, eps = 1e-4)
  names(y)[names(y) %in% c("lower", "upper")] <-
    sprintf(c("%g%% lower", "%g%% upper"), 100 * (attr(x, "level") %||% 0.95))
  print(y, row.names = FALSE)
  cat("TE = PNDE + TNIE = TNDE + PNIE. See ?mediation_effects.\n")
  invisible(x)
}
