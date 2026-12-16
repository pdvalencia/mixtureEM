# The step-1 term of a corrected step-3 variance, rebuilt by brute force for a
# fit with priors off: Sigma1 is minus the inverse of a central-difference
# Hessian of the step-1 log-likelihood in the packed coordinates (a fixed cell
# is no coordinate, a tie is one), J the central-difference derivative of the
# step-3 class-regression coefficients in those coordinates, refitting step 3
# from the moved step 1's posteriors. Returns the largest gap between
# J Sigma1 J' and V(corrected) - V(robust), the size of that difference, and
# the round trip of the packing (the log-likelihood at pack(fit) less logLik).
.step1_term_fd <- function(fit, x, h = 1e-4, hj = 1e-5) {
  q  <- function(e) suppressWarnings(suppressMessages(e))
  th <- .step1_pack(fit); p <- length(th)
  ll <- function(v) sum(.step1_ll_case(fit, fit$data, v))
  H  <- matrix(0, p, p)
  for (i in seq_len(p)) for (j in i:p) {
    ei <- replace(numeric(p), i, h); ej <- replace(numeric(p), j, h)
    H[i, j] <- H[j, i] <- (ll(th + ei + ej) - ll(th + ei - ej) -
                             ll(th - ei + ej) + ll(th - ei - ej)) / (4 * h * h)
  }
  b3 <- function(v) {
    ms <- .step1_unpack(fit, v)
    e  <- .step1_e(ms, ms$data)
    ms$log_resp <- e$log_resp; ms$lower_bound <- e$log_prob_norm
    B <- q(add_covariates(ms, x, correction = "ML", se = "robust"))$sm$parameters$beta
    as.vector(t(B[-nrow(B), , drop = FALSE]))
  }
  J  <- vapply(seq_len(p), function(i) {
    e <- replace(numeric(p), i, hj); (b3(th + e) - b3(th - e)) / (2 * hj)
  }, numeric(length(b3(th))))
  r0 <- q(add_covariates(fit, x, correction = "ML", se = "robust"))$sm$parameters
  rc <- q(add_covariates(fit, x, correction = "ML", se = "corrected"))$sm$parameters
  keep <- seq_len(nrow(J))
  dV <- (rc$V_robust - r0$V_robust)[keep, keep]
  list(gap = max(abs(dV - J %*% solve(-H) %*% t(J))), size = max(abs(dV)),
       round_trip = ll(th) - as.numeric(logLik(fit)), n_par = p)
}
