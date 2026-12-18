# Quick check after installing tiltedTMLE: the three estimators on simulated data, and
# tTMLE_h(h = 1) against tmle::tmle(). Not part of the package build (.Rbuildignore).
library(tiltedTMLE)
set.seed(2027)

N <- 2000
W <- data.frame(X1 = rnorm(N), X2 = rnorm(N), X3 = rbinom(N, 1, 0.5))
D <- rbinom(N, 1, plogis(0.2 + 0.6 * W$X1 - 0.5 * W$X2 + 0.4 * W$X3))
A <- rbinom(N, 1, plogis(0.4 * W$X1 - 0.3 * W$X2))
Y <- rbinom(N, 1, plogis(-0.4 + 0.7 * W$X1 + A * (0.3 + 0.5 * W$X1)))
A[D == 0] <- NA
Y[D == 0] <- NA
int <- D == 1
Qf <- "Y ~ A * (X1 + X2 + X3)"

cat("tTMLE_in()\n")
for (e in c("ATE", "ATT", "ATC", "ATO")) {
  fit <- tTMLE_in(Y[int], A[int], W[int, ], h = e, family = "binomial",
                  Qform = Qf, gform = "A ~ X1 + X2")
  cat(sprintf("  %-5s %.4f (SE %.4f), %d iteration(s)\n", e, fit$estimates$psi,
              sqrt(fit$estimates$var.psi), fit$iter))
}

cat("tTMLE_ex()\n")
for (e in c("ATE-I", "ATE-E", "ATE-O")) {
  fit <- tTMLE_ex(Y, A, W, D, h = e, family = "binomial", Qform = Qf,
                  gform = "A ~ X1 + X2", sform = "D ~ X1 + X2 + X3")
  cat(sprintf("  %-5s %.4f (SE %.4f), %d iteration(s)\n", e, fit$estimates$psi,
              sqrt(fit$estimates$var.psi), fit$iter))
}

cat("tTMLE_h(h = 1) and tmle::tmle()\n")
ours <- tTMLE_h(Y[int], A[int], W[int, ], h = rep(1, sum(int)), family = "binomial",
                cvQinit = FALSE, Qform = Qf, gform = "A ~ X1 + X2")
print(ours$estimates[c("psi", "var.psi", "CI")])
if (requireNamespace("tmle", quietly = TRUE)) {
  ref <- tmle::tmle(Y[int], A[int], W[int, ], family = "binomial", cvQinit = FALSE,
                    Qform = Qf, gform = "A ~ X1 + X2")
  print(ref$estimates$ATE[c("psi", "var.psi", "CI")])
}
