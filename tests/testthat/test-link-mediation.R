# mediation_effects(<linked_model>, exposure = ): x -> C1 -> C2, the first
# model's classes carrying part of x's effect on the second model's classes.

lm_fixture <- function(n = 600, seed = 7) {
  set.seed(seed)
  x  <- rbinom(n, 1, .5)
  w  <- rnorm(n)
  c1 <- 1 + rbinom(n, 1, plogis(-.3 + 1.1 * x + .4 * w))
  c2 <- 1 + rbinom(n, 1, plogis(-1 + 1.8 * (c1 == 2) + .6 * x - .3 * w))
  U1 <- sapply(1:6, function(j) rbinom(n, 1, c(.85, .15)[c1]))
  U2 <- sapply(1:6, function(j) rbinom(n, 1, c(.85, .15)[c2]))
  fit <- function(U) suppressWarnings(fit_mixture(U, n_classes = 2, measurement = "binary",
                                                  n_init = 3, random_state = 1))
  list(a = fit(U1), b = fit(U2), x = x, w = w)
}

softmax_rows <- function(eta) { e <- exp(eta - apply(eta, 1, max)); e / rowSums(e) }

# The five contrasts by hand from the link's coefficients (last class the
# reference), covariate rows Z with weights wr.
hand_effects <- function(link, Zi, Zt, wr, x0, x1) {
  cf <- coef(link); lab <- link$labels; K <- link$n_classes
  get <- function(t, k, v) cf[[sprintf("%s Class %d ~ %s", lab[t], k, v)]]
  vi <- c("(Intercept)", colnames(Zi)); vt <- colnames(Zt)
  pm <- function(Z) {
    eta <- sapply(seq_len(K[1] - 1), function(k)
      cbind(1, Z) %*% vapply(vi, function(v) get(1, k, v), 0))
    softmax_rows(cbind(matrix(eta, nrow(Z)), 0))
  }
  tr <- function(Z, m) {
    eta <- sapply(seq_len(K[2] - 1), function(j)
      get(2, j, "(Intercept)") + (if (m < K[1]) get(2, j, sprintf("%s Class %d", lab[1], m)) else 0) +
        Z %*% vapply(vt, function(v) get(2, j, v), 0))
    softmax_rows(cbind(matrix(eta, nrow(Z)), 0))
  }
  setx <- function(Z, v) { if ("x" %in% colnames(Z)) Z[, "x"] <- v; Z }
  Q <- function(a, b) {
    xa <- c(x0, x1)[a]; xb <- c(x0, x1)[b]
    P <- pm(setx(Zi, xb)); out <- 0
    for (m in seq_len(K[1])) out <- out + P[, m] * tr(setx(Zt, xa), m)
    colSums(wr * out)
  }
  q11 <- Q(2, 2); q00 <- Q(1, 1); q10 <- Q(2, 1); q01 <- Q(1, 2)
  as.vector(rbind(q11 - q00, q10 - q00, q11 - q10, q11 - q01, q01 - q00))
}

test_that("the latent-mediator effects are the counterfactual contrasts", {
  d <- lm_fixture()
  Z <- data.frame(x = d$x, w = d$w)
  link <- link_models(list(early = d$a, late = d$b), predictors_initial = Z,
                      predictors_transition = Z, random_state = 1)
  e <- mediation_effects(link, exposure = "x")
  expect_equal(attr(e, "values"), c(0, 1))
  expect_equal(unique(e$outcome), c("late Class 1", "late Class 2"))
  Zm <- matrix(colMeans(as.matrix(Z)), 1, dimnames = list(NULL, c("x", "w")))
  expect_equal(e$estimate, hand_effects(link, Zm, Zm, 1, 0, 1), tolerance = 1e-10)
  # each effect sums to zero over the second model's classes; TE splits
  expect_equal(as.vector(tapply(e$estimate, e$effect, sum)), rep(0, 5), tolerance = 1e-12)
  te <- e$estimate[e$effect == "TE"]
  expect_equal(te, e$estimate[e$effect == "PNDE"] + e$estimate[e$effect == "TNIE"])
  expect_equal(te, e$estimate[e$effect == "TNDE"] + e$estimate[e$effect == "PNIE"])
  expect_true(all(is.finite(e$se) & e$se > 0))
  expect_output(print(e), "Effects of x on late's classes through early's classes")

  # averaged over the cases
  ea <- mediation_effects(link, exposure = "x", covariates_at = "average")
  Za <- as.matrix(Z)
  expect_equal(ea$estimate, hand_effects(link, Za, Za, rep(1 / nrow(Za), nrow(Za)), 0, 1),
               tolerance = 1e-10)

  # the standard errors follow the link's own covariance
  lh <- link_models(list(early = d$a, late = d$b), predictors_initial = Z,
                    predictors_transition = Z, random_state = 1, se = "hessian")
  eh <- mediation_effects(lh, exposure = "x")
  expect_equal(eh$estimate, e$estimate, tolerance = 1e-8)
  expect_true(all(eh$se <= e$se + 1e-10))

  # ratios multiply
  er <- mediation_effects(link, exposure = "x", scale = "ratio")
  expect_equal(er$estimate[er$effect == "TE"],
               er$estimate[er$effect == "PNDE"] * er$estimate[er$effect == "TNIE"])
})

test_that("without x in the transition there is no direct effect", {
  d <- lm_fixture()
  link <- link_models(list(d$a, d$b), predictors_initial = data.frame(x = d$x),
                      predictors_transition = data.frame(w = d$w), random_state = 1)
  e <- mediation_effects(link, exposure = "x")
  expect_equal(e$estimate[e$effect %in% c("PNDE", "TNDE")], rep(0, 4))
  expect_equal(e$estimate[e$effect == "TE"], e$estimate[e$effect == "TNIE"])
  expect_output(print(e), "no direct effect")
})

test_that("links the effects do not cover are refused", {
  d <- lm_fixture()
  Z <- data.frame(x = d$x)
  expect_error(mediation_effects(link_models(list(d$a, d$b), predictors_transition = Z,
                                             random_state = 1), exposure = "x"),
               "not in `predictors_initial`")
  expect_error(mediation_effects(link_models(list(d$a, d$b), predictors_initial = Z,
                                             predictors_transition = Z,
                                             association = "none", random_state = 1),
                                 exposure = "x"),
               "association = \"none\"")
  expect_error(mediation_effects(link_models(list(d$a, d$b, d$a), predictors_initial = Z,
                                             random_state = 1), exposure = "x"),
               "exactly two linked models")
  l2 <- link_models(list(d$a, d$b), predictors_initial = Z, random_state = 1)
  expect_error(mediation_effects(l2), "name the `exposure`")
})
