## Bootstrap inference (B > 1)

set.seed(501)
d_b <- sim_missing(600, missing = FALSE)
fit_b <- function(h = "ATO", ...) {
  tTMLE_in(d_b$Y, d_b$A, d_b$W, h = h, family = "binomial", cvQinit = FALSE,
           Qform = "Y ~ A + X1 + X2", gform = "A ~ X1", ...)
}

test_that("B = 1 gives no bootstrap; B > 1 adds the bootstrap variance and interval", {
  fit1 <- fit_b()
  expect_null(fit1$estimates$bs.var)
  expect_null(fit1$bootstrap)
  fit <- fit_b(B = 30)
  expect_length(fit$bootstrap$psi, 30)
  expect_false(fit$bootstrap$refit)
  expect_gt(fit$estimates$bs.var, 0)
  expect_length(fit$estimates$bs.CI.twosided, 2)
  expect_lt(fit$estimates$bs.CI.twosided[1], fit$estimates$bs.CI.twosided[2])
  expect_equal(fit$estimates$psi, fit1$estimates$psi)        # the estimate itself is unchanged
  expect_equal(fit$estimates$bs.var, stats::var(fit$bootstrap$psi))
})

test_that("the targeted bootstrap variance is close to the influence curve variance", {
  set.seed(502)
  fit <- tTMLE_h(d_b$Y, d_b$A, d_b$W, h = rep(1, 600), family = "binomial", cvQinit = FALSE,
                 Qform = "Y ~ A + X1 + X2", gform = "A ~ X1", B = 200)
  ratio <- fit$estimates$bs.var / fit$estimates$var.psi
  expect_gt(ratio, 0.5)
  expect_lt(ratio, 2)
})

test_that("the full-refit bootstrap runs in each setting and is reproducible with a seed", {
  skip_on_cran()
  set.seed(7)
  b1 <- fit_b(B = 15, B.refit = TRUE)
  set.seed(7)
  b2 <- fit_b(B = 15, B.refit = TRUE)
  expect_true(b1$bootstrap$refit)
  expect_equal(b1$bootstrap$psi, b2$bootstrap$psi)
  expect_true(all(is.finite(b1$bootstrap$psi)))

  set.seed(503)
  d <- sim_external(1500)
  fit <- tTMLE_ex(d$Y, d$A, d$W, d$D, h = "ATE-E", family = "binomial",
                  Qform = "Y ~ A * (X1 + X2 + X3)", gform = "A ~ X1 + X2",
                  sform = "D ~ X1 + X2 + X3", B = 15, B.refit = TRUE)
  expect_true(is.finite(fit$estimates$bs.var))
  fit_t <- tTMLE_ex(d$Y, d$A, d$W, d$D, h = "ATE-E", family = "binomial",
                    Qform = "Y ~ A * (X1 + X2 + X3)", gform = "A ~ X1 + X2",
                    sform = "D ~ X1 + X2 + X3", B = 15)
  expect_true(is.finite(fit_t$estimates$bs.var))

  fit_h <- tTMLE_h(d_b$Y, d_b$A, d_b$W, h = function(W) as.numeric(W$X1 > 0), family = "binomial",
                   Qform = "Y ~ A + X1 + X2", gform = "A ~ X1", B = 15, B.refit = TRUE)
  expect_true(is.finite(fit_h$estimates$bs.var))
})
