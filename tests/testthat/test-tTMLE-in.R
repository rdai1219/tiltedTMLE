## tTMLE_in(): tilting functions of the propensity score

fit_in <- function(d, h, cvQinit = FALSE, ...) {
  tTMLE_in(d$Y, d$A, d$W, h = h, family = "binomial", cvQinit = cvQinit,
           Qform = "Y ~ A * (X1 + X2 + X3)", gform = "A ~ X1 + X2 + X3", ...)
}

set.seed(101)
d_in <- sim_internal(3000)

test_that("the named estimands are close to the truth and solve the influence curve equation", {
  for (nm in c("ATE", "ATT", "ATC", "ATO")) {
    fit <- fit_in(d_in, nm)
    expect_lt(z_score(fit, truth_internal(TILTS$internal[[nm]]$eta)), 4, label = nm)
    expect_true(fit$converged, label = nm)
    expect_lt(abs(mean(fit$IC)), 1e-4, label = nm)
  }
})

test_that("a function eta gives the same fit as the named estimand", {
  ref <- fit_in(d_in, "ATO")
  exact <- fit_in(d_in, function(g) g * (1 - g), h.dot = function(g) 1 - 2 * g)
  numeric <- fit_in(d_in, function(g) g * (1 - g))
  expect_equal(exact$estimates$psi, ref$estimates$psi)
  expect_equal(numeric$estimates$psi, ref$estimates$psi, tolerance = 1e-6)
  expect_equal(exact$estimand, "user-defined")
  expect_equal(ref$estimand, "ATO")
  expect_equal(fit_in(d_in, "ato")$estimates$psi, ref$estimates$psi)    # names are not case sensitive
})

test_that("the ATE needs a single targeting step and agrees with tTMLE_h(h = 1)", {
  set.seed(102)
  d <- sim_missing(1000, missing = FALSE)     # propensity scores away from the bounds
  args <- list(family = "binomial", Qform = "Y ~ A + X1 + X2", gform = "A ~ X1", cvQinit = FALSE)
  fit <- do.call(tTMLE_in, c(list(d$Y, d$A, d$W, h = "ATE"), args))
  fit_h <- do.call(tTMLE_h, c(list(d$Y, d$A, d$W, h = rep(1, 1000)), args))
  expect_lte(fit$iter, 2)
  expect_equal(fit$estimates$psi, fit_h$estimates$psi, tolerance = 1e-6)
  expect_equal(fit$estimates$var.psi, fit_h$estimates$var.psi, tolerance = 1e-6)
})

test_that("the result has the documented components", {
  fit <- fit_in(d_in, "ATT")
  n <- length(d_in$Y)
  expect_s3_class(fit, "tTMLE")
  expect_named(fit$estimates, c("psi", "var.psi", "CI", "pvalue"))
  expect_equal(fit$setting, "internal")
  expect_equal(dim(fit$Qstar), c(n, 2))
  expect_equal(colnames(fit$Qstar), c("Q0W", "Q1W"))
  expect_equal(colnames(fit$Qinit$Q), c("Q0W", "Q1W"))
  expect_named(fit$benchmarks, c("plugin", "IPW", "AIPW"))
  expect_equal(fit$h, fit$g$g1W.star)                       # ATT: h(W) = g(W)
  expect_length(fit$IC, n)
  expect_equal(fit$Qinit$type, "glm, user-supplied model")
  expect_equal(fit$g$type, "glm, user-supplied model")
  expect_equal(fit$g.Delta$type, "No missing outcomes")
  expect_equal(fit$n, n)
  expect_equal(fit$call[[1]], quote(tTMLE_in))
})

test_that("propensity score bounds follow tmle()", {
  n <- length(d_in$Y)
  lb <- 5 / sqrt(n) / log(n)
  fit <- fit_in(d_in, "ATT")
  expect_equal(fit$gbound, c(lb, 1 - lb))
  expect_true(all(fit$g$g1W.star >= lb & fit$g$g1W.star <= 1 - lb))
  expect_equal(fit_in(d_in, "ATT", gbound = 0.05)$gbound, c(0.05, 0.95))
  expect_equal(fit_in(d_in, "ATT", gbound = c(0.9, 0.02))$gbound, c(0.02, 0.9))
})

test_that("inference uses the influence curve and alpha.sig", {
  fit <- fit_in(d_in, "ATO", alpha.sig = 0.1)
  e <- fit$estimates
  expect_equal(e$var.psi, stats::var(fit$IC) / length(fit$IC))
  expect_equal(e$CI, e$psi + c(-1, 1) * stats::qnorm(0.95) * sqrt(e$var.psi))
  expect_equal(e$pvalue, 2 * stats::pnorm(-abs(e$psi) / sqrt(e$var.psi)))
})

test_that("supplied initial estimates reproduce the regression fits", {
  fit <- fit_in(d_in, "ATT")
  fit_s <- tTMLE_in(d_in$Y, d_in$A, d_in$W, h = "ATT", family = "binomial",
                    Q = fit$Qinit$Q, g1W = fit$g$g1W)
  expect_equal(fit_s$estimates$psi, fit$estimates$psi)
  expect_equal(fit_s$Qinit$type, "user-supplied values")
  expect_equal(fit_s$g$type, "user-supplied values")
})

test_that("cross-validated initial fits differ by fold but give a similar estimate", {
  set.seed(103)
  fit_cv <- fit_in(d_in, "ATT", cvQinit = TRUE)
  expect_equal(fit_cv$Qinit$type, "cv-glm, user-supplied model")
  expect_lt(abs(fit_cv$estimates$psi - fit_in(d_in, "ATT")$estimates$psi), 0.01)
})

test_that("invalid tilting functions are refused with a pointer to the right function", {
  expect_error(fit_in(d_in, rep(1, length(d_in$Y))), "tTMLE_h")
  expect_error(fit_in(d_in, "ATE-E"), "must be one of")
  expect_error(fit_in(d_in, function(g) g - 0.5), "non-negative")
  expect_error(fit_in(d_in, function(g) 1 / (g - 0.5)), "non-negative|not finite")
})

test_that("a targeting step that does not converge gives a warning", {
  expect_warning(fit <- fit_in(d_in, "ATO", max.iter = 1, tol = 1e-12), "did not converge")
  expect_false(fit$converged)
  expect_equal(fit$iter, 1)
})
