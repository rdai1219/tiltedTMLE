## Simulated data for the tests, with the true value of each estimand.

## Single study, binary outcome (Fang, 2026, Sec. 4.1). The outcome regression is not
## a main-terms model, so consistency relies on the correct propensity score model
## A ~ X1 + X2 + X3.
sim_internal <- function(n) {
  W <- data.frame(X1 = stats::rnorm(n), X2 = stats::rnorm(n), X3 = stats::rbinom(n, 1, 0.5))
  g <- g_internal(W)
  A <- stats::rbinom(n, 1, g)
  Y <- stats::rbinom(n, 1, Q_internal(A, W))
  list(Y = Y, A = A, W = W)
}
g_internal <- function(W) stats::plogis(0.8 * W$X1 - 0.6 * W$X2 + 0.6 * W$X3)
Q_internal <- function(A, W) {
  stats::plogis(-0.4 + 0.7 * W$X1 - 0.5 * W$X2 + 0.6 * W$X3 + A * (-0.2 + g_internal(W)))
}
truth_internal <- function(eta, M = 2e5) {
  W <- withr::with_seed(11, data.frame(X1 = stats::rnorm(M), X2 = stats::rnorm(M),
                                       X3 = stats::rbinom(M, 1, 0.5)))
  h <- eta(g_internal(W))
  sum(h * (Q_internal(1, W) - Q_internal(0, W))) / sum(h)
}

## Internal study plus external sample, pooled: Y and A are NA for external subjects.
## Each subject is internal with probability s(W). The outcome regression is not a
## main-terms model, so consistency relies on the propensity and selection score models
## A ~ X1 + X2 and D ~ X1 + X2 + X3.
sim_external <- function(N) {
  W <- data.frame(X1 = stats::rnorm(N), X2 = stats::rnorm(N), X3 = stats::rbinom(N, 1, 0.5))
  D <- stats::rbinom(N, 1, s_external(W))
  int <- D == 1
  Y <- A <- rep(NA_integer_, N)
  A[int] <- stats::rbinom(sum(int), 1, stats::plogis(-0.2 + 0.4 * W$X1[int] - 0.3 * W$X2[int]))
  Y[int] <- stats::rbinom(sum(int), 1, Q_external(A[int], W[int, ]))
  list(Y = Y, A = A, W = W, D = D)
}
s_external <- function(W) stats::plogis(0.2 + 0.6 * W$X1 - 0.5 * W$X2 + 0.4 * W$X3)
Q_external <- function(A, W) {
  stats::plogis(-0.4 + 0.7 * W$X1 - 0.4 * W$X2 + 0.5 * W$X3 + A * (0.2 + 1.2 * (1 - s_external(W))))
}
truth_external <- function(eta, M = 2e5) {
  W <- withr::with_seed(12, data.frame(X1 = stats::rnorm(M), X2 = stats::rnorm(M),
                                       X3 = stats::rbinom(M, 1, 0.5)))
  s <- s_external(W)
  w <- s * eta(s)
  sum(w * (Q_external(1, W) - Q_external(0, W))) / sum(w)
}

## Single study, continuous outcome with a linear outcome regression
sim_continuous <- function(n) {
  W <- data.frame(X1 = stats::rnorm(n), X2 = stats::rnorm(n))
  A <- stats::rbinom(n, 1, g_continuous(W))
  Y <- 1 + W$X1 - 0.5 * W$X2 + A * (1 + 0.5 * W$X1) + stats::rnorm(n)
  list(Y = Y, A = A, W = W)
}
g_continuous <- function(W) stats::plogis(0.5 * W$X1 - 0.4 * W$X2)
truth_continuous <- function(eta, M = 2e5) {
  W <- withr::with_seed(13, data.frame(X1 = stats::rnorm(M), X2 = stats::rnorm(M)))
  h <- eta(g_continuous(W))
  sum(h * (1 + 0.5 * W$X1)) / sum(h)
}

## Single study, binary outcome missing at random given A and X1; correct models are
## Y ~ A + X1 + X2, A ~ X1 and Delta ~ A + X1
sim_missing <- function(n, missing = TRUE) {
  W <- data.frame(X1 = stats::rnorm(n), X2 = stats::rnorm(n))
  A <- stats::rbinom(n, 1, stats::plogis(0.5 * W$X1))
  Y <- stats::rbinom(n, 1, Q_missing(A, W))
  if (missing) Y[stats::rbinom(n, 1, stats::plogis(0.8 + 1.0 * W$X1 - 0.6 * A)) == 0] <- NA
  list(Y = Y, A = A, W = W)
}
Q_missing <- function(A, W) stats::plogis(-0.3 + 0.5 * A + 0.8 * W$X1 - 0.4 * W$X2)
truth_missing <- function(eta, M = 2e5) {
  W <- withr::with_seed(14, data.frame(X1 = stats::rnorm(M), X2 = stats::rnorm(M)))
  h <- eta(stats::plogis(0.5 * W$X1))
  sum(h * (Q_missing(1, W) - Q_missing(0, W))) / sum(h)
}

## |estimate - truth| in standard errors
z_score <- function(fit, truth) abs(fit$estimates$psi - truth) / sqrt(fit$estimates$var.psi)
