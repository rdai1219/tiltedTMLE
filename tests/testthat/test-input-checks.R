## Input checks give specific messages

set.seed(701)
d_i <- sim_missing(200, missing = FALSE)
n_i <- length(d_i$Y)
run_h <- function(..., Y = d_i$Y, A = d_i$A, W = d_i$W, family = "binomial",
                  Qform = "Y ~ A + X1 + X2", gform = "A ~ X1") {
  tTMLE_h(Y, A, W, h = rep(1, length(Y)), family = family, cvQinit = FALSE,
          Qform = Qform, gform = gform, ...)
}

test_that("data checks", {
  expect_error(tTMLE_in(d_i$Y, d_i$A), "Missing required argument: `W`")
  expect_error(tTMLE_ex(d_i$Y, d_i$A, d_i$W), "Missing required argument: `D`")
  expect_error(tTMLE_h(d_i$Y), "Missing required arguments: `A`, `W`, `h`")
  expect_error(run_h(Y = d_i$Y[-1]), "one entry")
  expect_error(run_h(A = d_i$A + 1), "`A` must be 0 or 1")
  W_na <- d_i$W
  W_na$X1[1] <- NA
  expect_error(run_h(W = W_na), "add_missing_indicators")
  W_res <- d_i$W
  names(W_res)[2] <- "Delta"
  expect_error(run_h(W = W_res), "must not be named")
  Y_na <- d_i$Y
  Y_na[1] <- NA
  expect_error(run_h(Y = Y_na, Delta = rep(1, n_i)), "observed \\(not NA\\) wherever `Delta` = 1")
  expect_error(run_h(Delta = as.numeric(d_i$A == 1)), "No observed outcomes in treatment arm A = 0")
  expect_error(run_h(Y = as.character(d_i$Y)), "must be numeric")
})

test_that("factor and logical inputs are converted", {
  ref <- run_h()$estimates$psi
  expect_equal(run_h(A = factor(d_i$A))$estimates$psi, ref)
  expect_equal(run_h(Y = d_i$Y == 1)$estimates$psi, ref)
})

test_that("unnamed covariates are named as in tmle()", {
  fit <- tTMLE_h(d_i$Y, d_i$A, unname(as.matrix(d_i$W)), h = rep(1, n_i), family = "binomial",
                 cvQinit = FALSE, Qform = "Y ~ A + W1 + W2", gform = "A ~ W1")
  expect_equal(fit$estimates$psi, run_h()$estimates$psi)
  fit1 <- tTMLE_h(d_i$Y, d_i$A, d_i$W$X1, h = rep(1, n_i), family = "binomial", cvQinit = FALSE,
                  Qform = "Y ~ A + W", gform = "A ~ W")
  expect_true(is.finite(fit1$estimates$psi))
})

test_that("formulas are checked", {
  expect_error(run_h(Qform = "A ~ X1"), "response in `Qform` must be Y")
  expect_error(run_h(gform = "A ~ X9"), "unknown variable")
  expect_error(run_h(g.Deltaform = "Delta ~ Y"), "unknown variable")
  expect_error(run_h(Qform = "~ A"), "two-sided")
  expect_equal(run_h(Qform = "Y ~ .", gform = "A ~ .")$Qinit$type, "glm, user-supplied model")
})

test_that("settings are checked", {
  expect_error(run_h(gbound = -0.1), "gbound")
  expect_error(run_h(gbound = c(0.2, 0.2)), "gbound")
  expect_error(run_h(gbound = "a"), "gbound")
  expect_error(run_h(alpha = 0.3), "alpha")
  expect_error(run_h(alpha.sig = 1), "alpha.sig")
  expect_error(run_h(V.Q = 1), "V.Q")
  expect_error(run_h(B = 0), "`B`")
  expect_error(run_h(family = "poisson"), "family")
  expect_error(run_h(Q = matrix(0.5, n_i, 3)), "`Q` must be")
  expect_error(run_h(g1W = rep(1.2, n_i)), "g1W")
  expect_error(tTMLE_in(d_i$Y, d_i$A, d_i$W, gform = "A ~ X1", Qform = "Y ~ A", max.iter = 0),
               "max.iter")
  expect_error(tTMLE_in(d_i$Y, d_i$A, d_i$W, gform = "A ~ X1", Qform = "Y ~ A", tol = 0), "tol")
})

test_that("family can be given as in glm()", {
  ref <- run_h()$estimates$psi
  expect_equal(run_h(family = stats::binomial)$estimates$psi, ref)
  expect_equal(run_h(family = stats::binomial())$estimates$psi, ref)
})
