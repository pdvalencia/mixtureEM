#' Direct and Indirect Effects of the Classes Through a Mediator
#'
#' @description
#' How much of the difference between two classes in an outcome runs through
#' a mediator? For a model fitted with [add_outcome()]`(mediators = )`, this
#' splits the difference that belonging to one class rather than another
#' makes to each distal outcome into the part carried by the mediator (the
#' indirect effect) and the rest (the direct effect), with delta-method
#' standard errors.
#'
#' With `exposure`, for a model fitted with [add_outcome()]`(predictors = x,
#' covariates = x)`, the class is the mediator instead: the effect of `x`
#' on each outcome is split into the part that runs through changing which
#' class people are in and the part that does not.
#'
#' @section The five effects:
#' Write \eqn{\mu_j = a_j + g'\bar z}{mu_j = a_j + g' zbar} for the mean
#' mediator in class \eqn{j} at the covariate means \eqn{\bar z}{zbar} of
#' the step-3 sample, \eqn{c_j} for the outcome's intercept in class
#' \eqn{j} and \eqn{b_j} for its slope on the mediator (one value for every
#' class unless `mediator_slopes = "class_specific"`). Comparing class
#' \eqn{k} with the reference class \eqn{r}, the counterfactual effects
#' (Robins & Greenland, 1992; Pearl, 2001; VanderWeele, 2015) are, for a
#' linear outcome and mediator,
#' \describe{
#'   \item{TE}{total effect,
#'     \eqn{c_k - c_r + b_k\mu_k - b_r\mu_r}{c_k - c_r + b_k mu_k - b_r mu_r};}
#'   \item{PNDE}{pure natural direct effect,
#'     \eqn{c_k - c_r + (b_k - b_r)\mu_r}{c_k - c_r + (b_k - b_r) mu_r}:
#'     the change if the class changed but the mediator stayed at the level
#'     typical of the reference class;}
#'   \item{TNIE}{total natural indirect effect,
#'     \eqn{b_k(\mu_k - \mu_r)}{b_k (mu_k - mu_r)}: the change from moving
#'     the mediator alone, in class \eqn{k};}
#'   \item{TNDE}{total natural direct effect,
#'     \eqn{c_k - c_r + (b_k - b_r)\mu_k}{c_k - c_r + (b_k - b_r) mu_k};}
#'   \item{PNIE}{pure natural indirect effect,
#'     \eqn{b_r(\mu_k - \mu_r)}{b_r (mu_k - mu_r)}.}
#' }
#' TE = PNDE + TNIE = TNDE + PNIE. With one slope shared by the classes the
#' two direct effects are equal (\eqn{c_k - c_r}) and so are the two indirect
#' ones (\eqn{b(a_k - a_r)}{b (a_k - a_r)}), the familiar product of
#' coefficients. With class-specific slopes the class also changes how the
#' mediator acts, and the decomposition depends on which class's slope is
#' used (Muthén & Asparouhov, 2015). Because the model is linear, the effects
#' at the covariate means equal the effects averaged over the sample.
#'
#' @section A binary mediator or outcome:
#' Every effect is a contrast of two counterfactual means,
#' \eqn{Q(k, r) = E[Y(k, M(r))]}{Q(k, r) = E[Y(k, M(r))]}: the mean outcome
#' under class \eqn{k}'s outcome model with the mediator distributed as in
#' class \eqn{r} (Pearl, 2001; Muthén, 2011; VanderWeele, 2015):
#' \deqn{Q(k, r) = \sum_{m = 0, 1} P(M = m \mid r, z)\, E[Y \mid k, m,
#' z]}{Q(k, r) = sum over m = 0, 1 of P(M = m | r, z) E[Y | k, m, z]}
#' for a binary mediator, and the same integral over the normal mediator of
#' class \eqn{r} for a continuous one (40-point Gauss-Hermite quadrature when
#' the outcome is binary; exact otherwise). For a binary outcome
#' \eqn{E[Y \mid k, m, z]}{E[Y | k, m, z]} is a probability. Then
#' TE = Q(k,k) - Q(r,r), PNDE = Q(k,r) - Q(r,r), TNIE = Q(k,k) - Q(k,r),
#' TNDE = Q(k,k) - Q(r,k) and PNIE = Q(r,k) - Q(r,r); with a linear mediator
#' and outcome these are exactly the formulas above.
#'
#' A binary outcome's effects are risk differences by default;
#' `scale = "ratio"` gives risk ratios and `"odds_ratio"` odds ratios, which
#' multiply (TE = PNDE x TNIE) rather than add (Hammerton et al., 2024).
#' Their intervals are formed on the log scale.
#'
#' @section Covariates, at their means or averaged:
#' When anything is binary the model is not linear in the covariates, so the
#' effect at the covariate means (`covariates_at = "means"`, the default) and
#' the average of every case's effect (`covariates_at = "average"`, over the
#' step-3 sample, with its weights) differ. The first is the effect for a
#' case with average covariates; the second is the effect in the population
#' the sample represents.
#'
#' @section Several mediators:
#' With continuous mediators \eqn{M_1, \ldots, M_P}{M_1, ..., M_P} the five
#' effects use all the mediators at once (TNIE is the change from moving
#' every mediator to class \eqn{k}'s level, in class \eqn{k}), and the rows
#' `IND(...)` split TNIE into parts that add up to it, each with its own
#' standard error. Both splits below come from the same fitted model: they
#' answer different questions about it. Each part uses class \eqn{k}'s
#' slopes, so the parts add up to TNIE.
#' \describe{
#'   \item{`structure = "parallel"`}{One part per mediator,
#'     \eqn{b_{kp}(\mu_{pk} - \mu_{pr})}{b_kp (mu_pk - mu_pr)}: the
#'     outcome's slope on that mediator times how far the class moves it.}
#'   \item{`structure = "serial"`}{The mediators form a chain in the order
#'     given, each regressed on the earlier ones
#'     (\eqn{M_2 = a^*_{2k} + h_{21} M_1 + \ldots}{M_2 = a*_2k + h_21 M_1 + ...}).
#'     A path such as class -> \eqn{M_1} -> \eqn{M_2} -> Y contributes
#'     \eqn{(a^*_{1k} - a^*_{1r})\, h_{21}\, b_{k2}}{(a*_1k - a*_1r) h_21 b_k2},
#'     the product of the coefficients along it (Hayes, 2018), and the
#'     chain's slopes \eqn{h} are printed with their standard errors.}
#' }
#' A binary outcome's five effects are contrasts of Q(k, r) as above, where
#' its linear predictor \eqn{b_k'M} is normal under class \eqn{r}'s
#' mediators, so Q(k, r) is one 40-point Gauss-Hermite integral. Its TNIE is
#' not split by mediator: through a logistic link the parts do not add up to
#' it on any scale. The serial slopes are still printed.
#'
#' With a binary mediator \eqn{B} among them, \eqn{\mu_{Bk}}{mu_Bk} is its
#' probability of 1 in class \eqn{k} (at the covariate means, or averaged
#' over the sample), and Q(k, r) averages over \eqn{B}'s values under class
#' \eqn{r}, the continuous mediators normal given \eqn{B}. A continuous
#' outcome stays linear in the mediators, so `"parallel"` splits TNIE by
#' mediator as above,
#' \eqn{\mathrm{IND}(B) = b_{kB}(\mu_{Bk} - \mu_{Br})}{IND(B) = b_kB (mu_Bk - mu_Br)}
#' included. `"serial"` takes one binary mediator at the head of the chain
#' (list it first in [add_outcome()]): the path class -> \eqn{B} -> \eqn{M}
#' -> Y is \eqn{(\mu_{Bk} - \mu_{Br})\, h\, b_{kM}}{(mu_Bk - mu_Br) h b_kM},
#' with \eqn{h} the slope of \eqn{M} on \eqn{B} within a class. With two or
#' more binary mediators only `"parallel"` applies: the second one's
#' probability moves with the first by an amount that differs between
#' classes, so the paths would not add up.
#'
#' @section The class as the mediator:
#' With `exposure = "x"` the exposure is a variable `x` that predicts class
#' membership (`predictors`) and also enters the outcome model
#' (`covariates`, usually with `slopes = "class_specific"`), and the class
#' carries part of its effect: `x` moves people between classes, and the
#' classes differ in their outcomes. Write
#' \eqn{Q(a, b) = \sum_k P(k \mid x_b)\, E[Y \mid k, x_a]}{Q(a, b) = sum_k
#' P(k | x_b) E[Y | k, x_a]} for the mean outcome when the outcome model is
#' set at exposure value \eqn{x_a} and the class sizes at \eqn{x_b}.
#' Comparing \eqn{x_1} with \eqn{x_0}, TE = Q(1,1) - Q(0,0),
#' PNDE = Q(1,0) - Q(0,0) (the classes kept as they are at \eqn{x_0}),
#' TNIE = Q(1,1) - Q(1,0) (only the classes move), TNDE = Q(1,1) - Q(0,1)
#' and PNIE = Q(0,1) - Q(0,0) (Muthén & Asparouhov, 2015; VanderWeele,
#' 2015). For a
#' categorical outcome \eqn{E[Y \mid k, x]}{E[Y | k, x]} is the probability
#' of a category: the second one for a binary outcome, each one otherwise.
#' Other predictors and covariates are held at their step-3 means
#' (`covariates_at = "means"`) or averaged over (`"average"`).
#'
#' The causal reading needs the classes to be measured after the exposure.
#' With a randomised exposure and classes measured before it, the
#' class-specific slopes are the effects of interest instead (see "The class
#' as a mediator" in [add_outcome()]).
#'
#' @section A latent mediator and a latent outcome:
#' For a fit from [link_models()] of two models with a covariate `x` in both
#' `predictors_initial` and `predictors_transition`, the first model's
#' classes are the mediator and the second model's classes the outcome: `x`
#' changes which class of the first model people are in, which changes their
#' chances of each class of the second, and `x` can also act on the second
#' directly. Write
#' \eqn{Q_j(a, b) = \sum_m P(C_1 = m \mid x_b)\, P(C_2 = j \mid C_1 = m,
#' x_a)}{Q_j(a, b) = sum_m P(C1 = m | x_b) P(C2 = j | C1 = m, x_a)} for the
#' probability of class \eqn{j} of the second model when its own regression
#' is set at \eqn{x_a} and the first model's classes at \eqn{x_b}. The five
#' effects are the contrasts above, one set per class \eqn{j}, on the
#' probability scale (`scale = "ratio"` or `"odds_ratio"` for the others);
#' TNIE is the change in that probability from moving people between the
#' first model's classes alone. Because the probabilities of the second
#' model's classes sum to one, each effect sums to zero over them.
#'
#' Without `x` in `predictors_transition` the model has no direct path and
#' the direct effects are zero. Other covariates are held at their step-3
#' means or averaged over the cases, with the link's weights. The link has
#' to be `association = "free"`; three or more linked models are not
#' covered.
#'
#' @section Standard errors and assumptions:
#' The standard errors are the delta method on the step-3 covariance of
#' every path at once (the class sizes, the mediator's and the outcomes'
#' equations), so they carry the covariance between the class-to-mediator
#' and mediator-to-outcome paths and, under `se = "corrected"`, step 1's
#' uncertainty (see [covariate_se]).
#'
#' The effects rest on the usual assumptions of mediation analysis: no
#' unmeasured confounding of the class-outcome, class-mediator and
#' mediator-outcome relations given the covariates. With a latent class as
#' the exposure the class is not randomised, so the covariates should
#' include what drives both the mediator and the outcome.
#'
#' @param fit A model returned by [add_outcome()] with `mediators` (or with
#'   `predictors` and `covariates`, for `exposure`), or a fit from
#'   [link_models()] of two models (see "A latent mediator and a latent
#'   outcome"). On a link the standard errors follow the link's own `se`.
#' @param reference The class the others are compared with. Default 1.
#' @param level Confidence level of the intervals. Default 0.95.
#' @param scale For a binary outcome: `"difference"` (default; risk
#'   differences), `"ratio"` (risk ratios) or `"odds_ratio"`. A continuous
#'   outcome's effects are always differences.
#' @param covariates_at `"means"` (default) evaluates the effects at the
#'   covariate means of the step-3 sample; `"average"` averages every case's
#'   effect over that sample. The two agree when the mediator and the outcome
#'   are continuous.
#' @param structure With several mediators, how the indirect effect is
#'   split: `"parallel"` (default), one part per mediator, or `"serial"`, one
#'   part per path along the chain in the order the mediators were given to
#'   [add_outcome()]. The fitted model is the same either way; see "Several
#'   mediators".
#'
#' @param exposure For the class as the mediator: the name of the predictor
#'   of class membership whose effect the classes carry (it must also be a
#'   covariate of the outcome for a direct effect). Required on a
#'   [link_models()] fit, where it names a covariate in
#'   `predictors_initial`. `reference` and `structure` do not apply. See "The
#'   class as the mediator".
#' @param values With `exposure`: its reference and target values, two
#'   numbers. Default: a binary exposure's two values, otherwise its mean and
#'   one standard deviation above it in the step-3 sample.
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
#' Hayes, A. F. (2018). \emph{Introduction to mediation, moderation, and
#' conditional process analysis} (2nd ed.). Guilford Press.
#'
#' Muthén, B., & Asparouhov, T. (2015). Causal effects in mediation
#' modeling: An introduction with applications to latent variables.
#' \emph{Structural Equation Modeling}, \emph{22}(1), 12–23.
#' \doi{10.1080/10705511.2014.935843}
#'
#' @seealso [add_outcome()] (argument `mediators`), [link_models()].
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
                              covariates_at = c("means", "average"),
                              structure = c("parallel", "serial"),
                              exposure = NULL, values = NULL) {
  scale <- match.arg(scale)
  covariates_at <- match.arg(covariates_at)
  structure <- match.arg(structure)
  if (!is.numeric(level) || length(level) != 1L || level <= 0 || level >= 1)
    stop("`level` must be one number between 0 and 1.", call. = FALSE)
  if (inherits(fit, "linked_model")) {
    if (!is.character(exposure) || length(exposure) != 1L)
      stop(paste0("On a link_models() fit, name the `exposure`: a covariate in ",
                  "predictors_initial (and predictors_transition) whose effect ",
                  "on the second model's classes is split."), call. = FALSE)
    return(.link_effects_table(fit, exposure, values, level, scale, covariates_at))
  }
  sm <- fit$sm
  j  <- if (inherits(sm, "nested"))
    which(vapply(sm$models, inherits, logical(1), "mediation_path")) else integer(0)
  if (!is.null(exposure)) {
    if (length(j))
      stop(paste0("`exposure` is for the class as the mediator; this fit has ",
                  "a mediator of its own (drop `exposure`)."), call. = FALSE)
    if (!is.character(exposure) || length(exposure) != 1L)
      stop("`exposure` must be the name of one predictor.", call. = FALSE)
    return(.cm_effects_table(fit, exposure, values, level, scale, covariates_at))
  }
  if (!length(j))
    stop(paste0("`fit` has no mediator. Fit one with ",
                "add_outcome(fit, outcome, mediators = ...), or name the ",
                "`exposure` whose effect the classes carry."), call. = FALSE)
  mp <- sm$models[[j]]
  K  <- mp$n_components
  reference <- as.integer(reference)
  if (length(reference) != 1L || is.na(reference) || reference < 1L || reference > K)
    stop(sprintf("`reference` must be one class number between 1 and %d.", K),
         call. = FALSE)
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
  if (inherits(mp, "mediation_mglm"))
    return(.mx_effects_table(mp, th, Vb, reference, level, structure, scale, Zr, wr,
                             out_names, covariates_at))
  if (inherits(mp, "mediation_multi")) {
    if (structure == "serial" && mp$n_mediators < 2L)
      stop("`structure = \"serial\"` needs several mediators.", call. = FALSE)
    if (structure == "serial" && .mm_classvar(mp))
      stop(paste0("`structure = \"serial\"` reads the mediators' residual covariance, ",
                  "which differs by class under `variances = \"class_specific\"`; ",
                  "use \"parallel\"."), call. = FALSE)
    return(.mm_effects_table(mp, th, Vb, reference, level, structure, Zr, wr,
                             out_names, covariates_at))
  }
  if (structure == "serial")
    stop("`structure = \"serial\"` needs several mediators.", call. = FALSE)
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

# mediation_effects() for several continuous mediators (R/mediation_multi.R):
# the five contrasts plus the indirect effect split by mediator or by path,
# and, for a serial chain, each mediator's slopes on the earlier ones.
.mm_effects_table <- function(mp, th, Vb, reference, level, structure, Zr, wr,
                              out_names, covariates_at) {
  K <- mp$n_components; D <- mp$n_outcomes
  mn <- mp$names$mediator %||% paste0("M", seq_len(mp$n_mediators))
  lab <- .mm_effect_names(mn, structure)
  wr <- rep_len(wr, max(nrow(Zr), 1L)); wr <- wr / sum(wr)
  eff <- function(t) .mm_effects(.mp_unpack(mp, t)$parameters, reference,
                                 structure, Zr, wr, mn)
  est <- eff(th)
  h   <- 1e-6 * pmax(1, abs(th))
  J   <- vapply(seq_along(th), function(i) {
    e <- replace(numeric(length(th)), i, h[i])
    (eff(th + e) - eff(th - e)) / (2 * h[i])
  }, numeric(length(est)))
  J   <- matrix(J, length(est))
  se  <- sqrt(pmax(diag(J %*% Vb %*% t(J)), 0))
  zc  <- stats::qnorm(1 - (1 - level) / 2)
  others <- setdiff(seq_len(K), reference)
  enames <- c("TE", "PNDE", "TNIE", "TNDE", "PNIE", lab$ind)
  ne <- length(enames); n_o <- length(others)
  i_eff <- seq_len(ne * n_o * D)
  mk <- function(i) data.frame(estimate = est[i], se = se[i], z = est[i] / se[i],
                               p = 2 * stats::pnorm(-abs(est[i] / se[i])),
                               lower = est[i] - zc * se[i], upper = est[i] + zc * se[i])
  res <- cbind(data.frame(
    outcome    = rep(out_names, each = ne * n_o),
    comparison = rep(rep(sprintf("Class %d vs %d", others, reference), each = ne), D),
    effect     = rep(enames, n_o * D), stringsAsFactors = FALSE), mk(i_eff))
  if (length(lab$h))
    attr(res, "serial_slopes") <- cbind(data.frame(path = lab$h, stringsAsFactors = FALSE),
                                        mk(length(i_eff) + seq_along(lab$h)))
  attr(res, "level") <- level
  attr(res, "mediator") <- paste(mn, collapse = ", ")
  attr(res, "structure") <- structure
  attr(res, "zbar") <- mp$zbar %||% numeric(0)
  attr(res, "scale") <- stats::setNames(rep("difference", D), out_names)
  attr(res, "covariates_at") <- covariates_at
  attr(res, "binary") <- c(mediator = FALSE, stats::setNames(rep(FALSE, D), out_names))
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
  lk <- attr(x, "link")
  if (!is.null(lk)) {
    cat(sprintf("Effects of %s on %s's classes through %s's classes (counterfactual; %s)\n",
                attr(x, "exposure"), lk[2L], lk[1L], at))
    cat(sprintf("Each row is the probability of one %s class; %s.%s\n", lk[2L],
                c(difference = "differences in probability", ratio = "risk ratios",
                  odds_ratio = "odds ratios")[[attr(x, "scale")[[1L]]]],
                if (isTRUE(attr(x, "direct"))) "" else
                  sprintf(" %s is not in predictors_transition: no direct effect.",
                          attr(x, "exposure"))))
  } else if (!is.null(attr(x, "exposure")))
    cat(sprintf("Effects of %s through class membership (counterfactual; %s)\n",
                attr(x, "exposure"), at))
  else cat(sprintf("Effects of class membership through %s (counterfactual; %s)\n",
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
  if (any(startsWith(x$effect, "IND(")))
    cat(sprintf("The IND rows split TNIE by %s.\n",
                if (identical(attr(x, "structure"), "serial"))
                  "path along the chain of mediators, in the order given"
                else "mediator"))
  sl <- attr(x, "serial_slopes")
  if (!is.null(sl)) {
    cat("Serial chain, each mediator on the earlier ones (shared by the classes):\n")
    for (i in seq_len(nrow(sl)))
      cat(sprintf("  %s: %.*f (SE %.*f, p %s)\n", sl$path[i], digits, sl$estimate[i],
                  digits, sl$se[i], format.pval(sl$p[i], digits = 2, eps = 1e-4)))
  }
  invisible(x)
}
