## tTMLE_ex(): tilting functions of the selection score, pooled internal and external data

fit_ex <- function(d, h, ..., cvQinit = FALSE, Qform = "Y ~ A * (X1 + X2 + X3)",
                   gform = "A ~ X1 + X2", sform = "D ~ X1 + X2 + X3") {
  tTMLE_ex(d$Y, d$A, d$W, d$D, h = h, family = "binomial", cvQinit = cvQinit,
           Qform = Qform, gform = gform, sform = sform, ...)
}

set.seed(201)
d_ex <- sim_external(4000)

test_that("the named estimands are close to the truth", {
  for (nm in c("ATE-I", "ATE-E", "ATE-O")) {
    fit <- fit_ex(d_ex, nm)
    expect_lt(z_score(fit, truth_external(TILTS$external[[nm]]$eta)), 4, label = nm)
    expect_true(fit$converged, label = nm)
    # levels off slightly above 0 by design (second stopping rule), so relative to the SE
    expect_lt(abs(mean(fit$IC)) / sqrt(fit$estimates$var.psi), 0.1, label = nm)
  }
})

test_that("ATE-I equals the ATE of tTMLE_in() in the internal study", {
  int <- d_ex$D == 1
  ex <- fit_ex(d_ex, "ATE-I")
  inn <- tTMLE_in(d_ex$Y[int], d_ex$A[int], d_ex$W[int, ], h = "ATE", family = "binomial",
                  cvQinit = FALSE, Qform = "Y ~ A * (X1 + X2 + X3)", gform = "A ~ X1 + X2")
  expect_equal(ex$estimates$psi, inn$estimates$psi, tolerance = 1e-6)
  expect_equal(ex$estimates$var.psi, inn$estimates$var.psi, tolerance = 0.01)
})

test_that("a function eta gives the same fit as the named estimand", {
  ref <- fit_ex(d_ex, "ATE-O")
  fit <- fit_ex(d_ex, function(s) 1 - s, h.dot = function(s) rep(-1, length(s)))
  expect_equal(fit$estimates$psi, ref$estimates$psi)
  expect_equal(fit$estimand, "user-defined")
})

test_that("outcome and treatment of external subjects are ignored", {
  d2 <- d_ex
  d2$Y[d_ex$D == 0] <- 1
  d2$A[d_ex$D == 0] <- 0
  expect_equal(fit_ex(d2, "ATE-E")$estimates$psi, fit_ex(d_ex, "ATE-E")$estimates$psi)
})

test_that("the result describes both samples", {
  fit <- fit_ex(d_ex, "ATE-E")
  N <- length(d_ex$D)
  lb <- 5 / sqrt(N) / log(N)
  expect_equal(fit$setting, "external")
  expect_equal(c(fit$n, fit$m), c(sum(d_ex$D), sum(1 - d_ex$D)))
  expect_length(fit$IC, N)
  expect_equal(dim(fit$Qstar), c(N, 2))
  expect_true(all(is.na(fit$h[d_ex$D == 0])) && all(fit$h[d_ex$D == 1] > 0))
  expect_equal(fit$sbound, c(lb, 1 - lb))
  expect_true(all(fit$s$s1W.star >= lb & fit$s$s1W.star <= 1 - lb))
  expect_equal(fit$s$type, "glm, user-supplied model")
  expect_null(fit$g$g1W.star)                              # g is not targeted here
  expect_named(fit$benchmarks, c("plugin", "IPW", "AIPW"))
})

test_that("sample indicator and internal data are checked", {
  expect_error(tTMLE_ex(d_ex$Y, d_ex$A, d_ex$W, rep(1, length(d_ex$D)), gform = "A ~ X1"),
               "internal \\(1\\) and external \\(0\\)")
  D_na <- d_ex$D
  D_na[1] <- NA
  expect_error(fit_ex(list(Y = d_ex$Y, A = d_ex$A, W = d_ex$W, D = D_na), "ATE-I"), "`D` must be 0 or 1")
  A_bad <- d_ex$A
  A_bad[which(d_ex$D == 1)[1]] <- NA
  expect_error(fit_ex(list(Y = d_ex$Y, A = A_bad, W = d_ex$W, D = d_ex$D), "ATE-I"), "internal subjects")
  expect_error(fit_ex(d_ex, "ATT"), "must be one of")
  expect_error(fit_ex(d_ex, "ATE-O", sform = "A ~ X1"), "response in `sform` must be D")
})
