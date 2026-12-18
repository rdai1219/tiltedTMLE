# Targeting steps on the [0, 1] outcome scale. Each engine starts from the initial
# estimates `nu` (see fit_nuisance()) and returns the estimate `psi`, its influence
# curve `IC`, the targeted outcome regression `Q` and the tilting weights.
#
#   target_fixed()     prespecified h: one update of Q (Fang and He, 2026)
#   target_internal()  h = eta(g): Q and g updated in turn (Fang, 2026, Algorithm 1)
#   target_external()  h = eta(s): Q and s updated in turn (Fang, 2026, Algorithm 2)
#
# The outcome regression is updated as in tmle(), by a logistic fluctuation with one
# clever covariate per treatment arm, w / P(A = a, Delta = 1 | W); w is the tilting
# weight.

target <- function(dat, nu) {
  switch(dat$setting,
         fixed = target_fixed(dat, nu),
         internal = target_internal(dat, nu),
         external = target_external(dat, nu))
}

target_fixed <- function(dat, nu) {
  Y <- dat$Ystar
  A <- dat$A
  Delta <- dat$Delta
  h <- dat$h
  ip <- inverse_probs(nu$g1W, nu$pDelta1, dat$gbound[1])
  Q0 <- nu$Q
  Q <- update_Q(Y, A, Delta, Q0, h, ip)$Q
  psi <- tilted_effect(Q, h)
  list(psi = psi, Q = Q, weights = h, iter = 1L, converged = TRUE,
       IC = influence_curve(Y, A, Delta, Q, ip, psi, w = h),
       benchmarks = benchmarks(Y, A, Delta, Q0, ip, w = h))
}

target_internal <- function(dat, nu) {
  Y <- dat$Ystar
  A <- dat$A
  Delta <- dat$Delta
  eta <- dat$tilt$eta
  eta.dot <- dat$tilt$eta.dot
  gb <- open_bounds(dat$gbound)
  g1 <- bound(nu$g1W, gb)
  Q <- nu$Q
  ic <- function(Q, g1, psi) {
    e <- eta(g1)
    influence_curve(Y, A, Delta, Q, inverse_probs(g1, nu$pDelta1, gb[1]), psi,
                    w = e, u = eta.dot(g1), indicator = A, p = g1)
  }
  bench <- benchmarks(Y, A, Delta, Q, inverse_probs(g1, nu$pDelta1, gb[1]), w = eta(g1),
                      ic = function(psi) ic(Q, g1, psi))

  psi <- tilted_effect(Q, eta(g1))
  converged <- FALSE
  for (iter in seq_len(dat$max.iter)) {
    # (a) outcome regression, clever covariates eta(g) / P(A = a, Delta = 1 | W)
    upd <- update_Q(Y, A, Delta, Q, eta(g1), inverse_probs(g1, nu$pDelta1, gb[1]), dat$Qb)
    Q <- upd$Q
    # (b) propensity score, clever covariate eta'(g) {Q(1, W) - Q(0, W) - psi}
    H <- eta.dot(g1) * (Q[, 2] - Q[, 1] - psi)
    eps <- fluctuate(A, H, stats::qlogis(g1))
    g1 <- bound(stats::plogis(stats::qlogis(g1) + eps * H), gb)
    # (c) plug-in estimate, and stop once the influence curve equation is solved
    psi <- tilted_effect(Q, eta(g1))
    IC <- ic(Q, g1, psi)
    if (isTRUE(abs(mean(IC)) < dat$tol) || isTRUE(max(abs(c(upd$eps, eps))) < dat$tol)) {
      converged <- TRUE
      break
    }
  }
  if (!converged) warn_convergence(dat$max.iter)
  list(psi = psi, Q = Q, g1W = g1, weights = eta(g1), iter = iter, converged = converged,
       IC = IC, benchmarks = bench)
}

# Q and g are estimated in the internal study and predicted for every subject; the
# estimand averages over the internal subjects (D = 1). g and the missingness mechanism
# are not updated.
target_external <- function(dat, nu) {
  Y <- dat$Ystar
  A <- dat$A
  Delta <- dat$Delta
  D <- dat$D
  eta <- dat$tilt$eta
  eta.dot <- dat$tilt$eta.dot
  sb <- open_bounds(dat$sbound)
  ip <- inverse_probs(nu$g1W, nu$pDelta1, dat$gbound[1])
  s1 <- bound(nu$s1W, sb)
  Q <- nu$Q
  ic <- function(Q, s1, psi) {
    e <- eta(s1)
    influence_curve(Y, A, Delta, Q, ip, psi, w = e, v = s1 * e,
                    u = e + s1 * eta.dot(s1), indicator = D, p = s1, D = D)
  }
  bench <- benchmarks(Y, A, Delta, Q, ip, w = D * eta(s1), ic = function(psi) ic(Q, s1, psi))

  psi <- tilted_effect(Q, D * eta(s1))
  converged <- FALSE
  for (iter in seq_len(dat$max.iter)) {
    # (a) outcome regression, fit on the internal subjects, updated for everyone
    upd <- update_Q(Y, A, Delta, Q, eta(s1), ip, dat$Qb)
    Q <- upd$Q
    # (b) selection score, clever covariate {eta(s) + s eta'(s)} {Q(1, W) - Q(0, W) - psi}
    H <- (eta(s1) + s1 * eta.dot(s1)) * (Q[, 2] - Q[, 1] - psi)
    eps <- fluctuate(D, H, stats::qlogis(s1))
    s1 <- bound(stats::plogis(stats::qlogis(s1) + eps * H), sb)
    # (c) plug-in estimate over the internal subjects, and stopping rule
    psi <- tilted_effect(Q, D * eta(s1))
    IC <- ic(Q, s1, psi)
    if (isTRUE(abs(mean(IC)) < dat$tol) || isTRUE(max(abs(c(upd$eps, eps))) < dat$tol)) {
      converged <- TRUE
      break
    }
  }
  if (!converged) warn_convergence(dat$max.iter)
  list(psi = psi, Q = Q, s1W = s1, weights = ifelse(D == 1, eta(s1), NA_real_), iter = iter,
       converged = converged, IC = IC, benchmarks = bench)
}

# ---- Shared pieces ------------------------------------------------------------

# Weighted average of the conditional effect Q(1, W) - Q(0, W)
tilted_effect <- function(Q, w) sum(w * (Q[, 2] - Q[, 1])) / sum(w)

# 1 / P(A = a, Delta = 1 | W) for a = 0, 1, with the probability bounded below by lb,
# as in tmle()
inverse_probs <- function(g1, pDelta1, lb) {
  lb <- max(lb, 1e-8)
  cbind(1 / pmax((1 - g1) * pDelta1[, 1], lb), 1 / pmax(g1 * pDelta1[, 2], lb))
}

# Keep fitted probabilities strictly inside (0, 1) so that their logits are finite
open_bounds <- function(b) c(max(b[1], 1e-8), min(b[2], 1 - 1e-8))

# One logistic fluctuation of Q = (Q(0, W), Q(1, W)), fit on the observed outcomes with
# the clever covariates w / P(A = 0, Delta = 1 | W) and w / P(A = 1, Delta = 1 | W).
# `Qb` keeps the update away from 0 and 1 (needed when targeting iterates).
update_Q <- function(Y, A, Delta, Q, w, ip, Qb = NULL) {
  H0 <- w * ip[, 1]
  H1 <- w * ip[, 2]
  QA <- ifelse(A == 1, Q[, 2], Q[, 1])
  eps <- fluctuate(Y, cbind((1 - A) * H0, A * H1), stats::qlogis(QA), which(Delta == 1))
  Q <- cbind(Q0W = stats::plogis(stats::qlogis(Q[, 1]) + eps[1] * H0),
             Q1W = stats::plogis(stats::qlogis(Q[, 2]) + eps[2] * H1))
  if (!is.null(Qb)) Q <- bound(Q, Qb)
  list(Q = Q, eps = eps)
}

# Coefficients of the clever covariate(s) H in a logistic regression of y with offset
# `off` and no intercept, fit on `rows`; a coefficient that cannot be estimated is 0
fluctuate <- function(y, H, off, rows = seq_along(y)) {
  H <- as.matrix(H)[rows, , drop = FALSE]
  eps <- numeric(ncol(H))
  use <- colSums(abs(H)) > 0
  if (!any(use)) return(eps)
  fit <- tryCatch(suppressWarnings(stats::glm.fit(H[, use, drop = FALSE], y[rows], offset = off[rows],
                                                  family = stats::quasibinomial(), intercept = FALSE)),
                  error = function(e) NULL)
  if (!is.null(fit)) {
    b <- fit$coefficients
    b[!is.finite(b)] <- 0
    eps[use] <- b
  }
  eps
}

# Efficient influence curve of a tilted effect psi, the sum of
#   w Delta {A / P(A = 1, Delta = 1 | W) - (1 - A) / P(A = 0, Delta = 1 | W)} {Y - Q(A, W)}
#   v {Q(1, W) - Q(0, W) - psi}
#   u {Q(1, W) - Q(0, W) - psi} (indicator - p)
# divided by mean(D w). The last term accounts for estimating a tilt that depends on
# p = P(indicator = 1 | W): the propensity score (indicator A) or the selection score
# (indicator D).
influence_curve <- function(Y, A, Delta, Q, ip, psi, w, v = w, u = 0, indicator = 0, p = 0, D = 1) {
  QA <- ifelse(A == 1, Q[, 2], Q[, 1])
  tau <- Q[, 2] - Q[, 1] - psi
  (Delta * w * (A * ip[, 2] - (1 - A) * ip[, 1]) * (Y - QA) + v * tau + u * tau * (indicator - p)) /
    mean(D * w)
}

# Untargeted estimates from the initial fits, for comparison: plug-in, inverse
# probability weighting (weights normalized within each arm) and the one-step estimate
# (plug-in plus the mean influence curve). w is the tilting weight, zero outside the
# study sample.
benchmarks <- function(Y, A, Delta, Q, ip, w, ic = NULL) {
  plugin <- tilted_effect(Q, w)
  w1 <- w * Delta * A * ip[, 2]
  w0 <- w * Delta * (1 - A) * ip[, 1]
  ipw <- sum(w1 * Y) / sum(w1) - sum(w0 * Y) / sum(w0)
  IC <- if (is.null(ic)) influence_curve(Y, A, Delta, Q, ip, plugin, w = w) else ic(plugin)
  c(plugin = plugin, IPW = ipw, AIPW = plugin + mean(IC))
}

warn_convergence <- function(max.iter) {
  warning("Targeting did not converge in ", max.iter, " iterations; consider a larger ",
          "`max.iter` or `tol`.", call. = FALSE)
}
