## Continuous outcomes (family = "gaussian") and missing outcomes

set.seed(401)
d_c <- sim_continuous(1500)
fit_c <- function(Y, ...) {
  tTMLE_in(Y, d_c$A, d_c$W, h = "ATT", cvQinit = FALSE, Qform = "Y ~ A * (X1 + X2)",
           gform = "A ~ X1 + X2", ...)
}

test_that("continuous outcome: close to the truth, bounds as in tmle()", {
  fit <- fit_c(d_c$Y)
  expect_lt(z_score(fit, truth_continuous(function(g) g)), 4)
  r <- range(d_c$Y)
  expect_equal(fit$Qbounds, r + 0.01 * c(-abs(r[1]), abs(r[2])))
  expect_equal(fit$family, "gaussian")
  expect_true(all(fit$Qstar >= r[1] & fit$Qstar <= r[2]))   # mapped back to the outcome scale
})

test_that("continuous outcome: estimates follow a linear change of the outcome scale", {
  fit1 <- fit_c(d_c$Y)
  fit2 <- fit_c(10 + 5 * d_c$Y)
  expect_equal(fit2$estimates$psi, 5 * fit1$estimates$psi)
  expect_equal(fit2$estimates$var.psi, 25 * fit1$estimates$var.psi)
  expect_equal(fit2$benchmarks, 5 * fit1$benchmarks)
})

test_that("Qbounds truncate the outcome; wider bounds change nothing", {
  ref <- fit_c(d_c$Y)$estimates$psi
  expect_equal(fit_c(d_c$Y, Qbounds = range(d_c$Y) + c(-10, 10))$estimates$psi, ref)
  narrow <- fit_c(d_c$Y, Qbounds = stats::quantile(d_c$Y, c(0.1, 0.9)))$estimates$psi
  expect_gt(abs(narrow - ref), 1e-4)
  expect_error(fit_c(d_c$Y, Qbounds = 1), "Qbounds")
})

test_that("family = \"binomial\" needs an outcome in [0, 1]; a constant outcome is an error", {
  expect_error(fit_c(d_c$Y, family = "binomial"), "\\[0, 1\\]")
  expect_error(fit_c(rep(1, length(d_c$Y))), "constant")
})

set.seed(402)
d_m <- sim_missing(3000)
fit_m <- function(Y, ...) {
  tTMLE_in(Y, d_m$A, d_m$W, h = "ATT", family = "binomial", cvQinit = FALSE,
           Qform = "Y ~ A + X1 + X2", gform = "A ~ X1", g.Deltaform = "Delta ~ A + X1", ...)
}

test_that("missing outcomes: close to the truth; NA in Y and Delta = 0 give the same fit", {
  fit <- fit_m(d_m$Y)
  expect_lt(z_score(fit, truth_missing(function(g) g)), 4)
  expect_equal(fit$g.Delta$type, "glm, user-supplied model")
  expect_equal(dim(fit$g.Delta$pDelta1), c(3000, 2))
  Y0 <- d_m$Y
  Y0[is.na(Y0)] <- 0
  fit0 <- fit_m(Y0, Delta = as.integer(!is.na(d_m$Y)))
  expect_equal(fit0$estimates$psi, fit$estimates$psi)
  n_obs <- sum(!is.na(d_m$Y))
  expect_equal(fit$gbound[1], 5 / sqrt(n_obs) / log(n_obs))   # tmle() uses the observed outcomes
})

test_that("missing outcomes: a supplied missingness mechanism is used as given", {
  fit <- fit_m(d_m$Y)
  fit_s <- fit_m(d_m$Y, pDelta1 = fit$g.Delta$pDelta1)
  expect_equal(fit_s$estimates$psi, fit$estimates$psi)
  expect_equal(fit_s$g.Delta$type, "user-supplied values")
  expect_error(fit_m(d_m$Y, pDelta1 = rep(1, 3000)), "pDelta1")
})

test_that("missing outcomes in every setting", {
  set.seed(403)
  d <- sim_external(3000)
  int <- which(d$D == 1)
  d$Y[int[stats::rbinom(length(int), 1, 0.2) == 1]] <- NA
  fit <- tTMLE_ex(d$Y, d$A, d$W, d$D, h = "ATE-O", family = "binomial", cvQinit = FALSE,
                  Qform = "Y ~ A * (X1 + X2 + X3)", gform = "A ~ X1 + X2",
                  sform = "D ~ X1 + X2 + X3", g.Deltaform = "Delta ~ A + X1")
  expect_lt(z_score(fit, truth_external(TILTS$external[["ATE-O"]]$eta)), 4)
  fit_h <- tTMLE_h(d_m$Y, d_m$A, d_m$W, h = rep(1, 3000), family = "binomial",
                   Qform = "Y ~ A + X1 + X2", gform = "A ~ X1", g.Deltaform = "Delta ~ A + X1")
  expect_lt(z_score(fit_h, truth_missing(function(g) rep(1, length(g)))), 4)
})
