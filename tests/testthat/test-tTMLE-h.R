## tTMLE_h(): prespecified tilting functions

set.seed(301)
d_h <- sim_internal(3000)
fit_h <- function(h, d = d_h, ...) {
  tTMLE_h(d$Y, d$A, d$W, h = h, family = "binomial", cvQinit = FALSE,
          Qform = "Y ~ A * (X1 + X2 + X3)", gform = "A ~ X1 + X2 + X3", ...)
}

test_that("h = 1 estimates the ATE with one targeting step", {
  fit <- fit_h(rep(1, 3000))
  expect_lt(z_score(fit, truth_internal(function(g) rep(1, length(g)))), 4)
  expect_equal(fit$iter, 1L)
  expect_true(fit$converged)
  expect_equal(fit$estimand, "prespecified h")
  expect_equal(fit$setting, "fixed")
  expect_lt(abs(mean(fit$IC)), 1e-4)
})

test_that("a function of the covariates equals the vector of weights it returns", {
  older <- function(W) as.numeric(W$X1 > 0)
  fit_f <- fit_h(older)
  fit_v <- fit_h(older(d_h$W))
  expect_equal(fit_f$estimates$psi, fit_v$estimates$psi)
  expect_equal(fit_f$h, older(d_h$W))
  # weights are scale free
  expect_equal(fit_h(3 * older(d_h$W))$estimates$psi, fit_v$estimates$psi)
})

test_that("the tilting weights are checked", {
  expect_error(fit_h("ATT"), "tTMLE_in\\(\\) or tTMLE_ex\\(\\)")
  expect_error(fit_h(rep(-1, 3000)), "non-negative")
  expect_error(fit_h(rep(1, 10)), "one finite, non-negative weight per subject")
  expect_error(fit_h(function(W) W$X1), "non-negative")
  expect_error(tTMLE_h(d_h$Y, d_h$A, d_h$W), "Missing required argument: `h`")
})

test_that("h = 1 reproduces tmle::tmle() for binary, continuous and missing outcomes", {
  skip_on_cran()
  skip_if_not_installed("tmle")
  set.seed(302)
  n <- 800
  W <- data.frame(W1 = stats::rnorm(n), W2 = stats::rbinom(n, 1, 0.5))
  A <- stats::rbinom(n, 1, stats::plogis(0.3 * W$W1 - 0.4 * W$W2))
  Yb <- stats::rbinom(n, 1, stats::plogis(-0.5 + 0.7 * A + 0.5 * W$W1 + 0.3 * W$W2))
  Yc <- 2 + A + W$W1 + stats::rnorm(n)
  Delta <- stats::rbinom(n, 1, stats::plogis(1 + 0.5 * W$W1))
  Ym <- ifelse(Delta == 1, Yc, NA)
  same_as_tmle <- function(Y, family, ...) {
    ours <- tTMLE_h(Y, A, W, h = rep(1, n), family = family, cvQinit = FALSE,
                    Qform = "Y ~ A + W1 + W2", gform = "A ~ W1 + W2", ...)$estimates
    ref <- suppressWarnings(tmle::tmle(Y, A, W, family = family, cvQinit = FALSE,
                                       Qform = "Y ~ A + W1 + W2", gform = "A ~ W1 + W2",
                                       ...))$estimates$ATE
    expect_equal(ours$psi, ref$psi, tolerance = 1e-7)
    expect_equal(ours$var.psi, ref$var.psi, tolerance = 1e-7)
    expect_equal(ours$CI, ref$CI, tolerance = 1e-7)
  }
  same_as_tmle(Yb, "binomial")
  same_as_tmle(Yc, "gaussian")
  same_as_tmle(Ym, "gaussian", Delta = Delta, g.Deltaform = "Delta ~ A + W1")
})
