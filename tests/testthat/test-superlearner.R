## Super learner estimation of the nuisance functions

set.seed(601)
d_sl <- sim_missing(400)
lib <- c("SL.glm", "SL.mean")

test_that("super learner fits, with the cross-validated outcome regression of tmle()", {
  skip_on_cran()
  fit <- tTMLE_in(d_sl$Y, d_sl$A, d_sl$W, h = "ATT", family = "binomial",
                  Q.SL.library = lib, g.SL.library = lib, g.Delta.SL.library = lib,
                  V.Q = 3, V.g = 3, V.Delta = 3)
  expect_equal(fit$Qinit$type, "cv-SuperLearner, ensemble")
  expect_equal(fit$g$type, "SuperLearner, ensemble")
  expect_equal(fit$g.Delta$type, "SuperLearner, ensemble")
  expect_length(fit$Qinit$coef, 2)
  expect_true(is.finite(fit$estimates$psi))
  expect_false(anyNA(fit$Qinit$Q))
})

test_that("the discrete super learner selects one algorithm", {
  skip_on_cran()
  fit <- tTMLE_in(d_sl$Y, d_sl$A, d_sl$W, h = "ATT", family = "binomial", cvQinit = FALSE,
                  Q.SL.library = lib, g.SL.library = lib, g.Delta.SL.library = lib,
                  V.Q = 3, V.g = 3, V.Delta = 3,
                  Q.discreteSL = TRUE, g.discreteSL = TRUE, g.Delta.discreteSL = TRUE)
  expect_match(fit$Qinit$type, "^SuperLearner, discrete, selected SL\\.")
  expect_match(fit$g$type, "^SuperLearner, discrete, selected SL\\.")
  expect_true(is.finite(fit$estimates$psi))
  fit_cv <- tTMLE_in(d_sl$Y, d_sl$A, d_sl$W, h = "ATT", family = "binomial",
                     Q.SL.library = lib, gform = "A ~ X1", g.Deltaform = "Delta ~ A + X1",
                     V.Q = 3, Q.discreteSL = TRUE)
  expect_match(fit_cv$Qinit$type, "^cv-SuperLearner, discrete")
})

test_that("a super learner that fails falls back to main-terms regression", {
  expect_warning(fit <- tTMLE_h(d_sl$Y, d_sl$A, d_sl$W, h = rep(1, 400), family = "binomial",
                                Q.SL.library = "SL.not_a_learner", gform = "A ~ X1",
                                g.Deltaform = "Delta ~ A + X1"),
                 "Super learner failed")
  expect_equal(fit$Qinit$type, "cv-glm, main terms model")
  expect_true(is.finite(fit$estimates$psi))
})

test_that("library helpers", {
  expect_equal(expand_library(c("SL.glm", "SL.mean")), list(c("SL.glm", "All"), c("SL.mean", "All")))
  expect_equal(expand_library(list(c("SL.glm", "screen.a", "screen.b"), "SL.mean")),
               list(c("SL.glm", "screen.a"), c("SL.glm", "screen.b"), c("SL.mean", "All")))
  expect_equal(usable_learners(list(c("SL.glm", "screen.corP"))), list(c("SL.glm", "screen.corP")))
  skip_if(requireNamespace(LEARNER_PACKAGES[["SL.bartMachine"]], quietly = TRUE))
  expect_message(kept <- usable_learners(c("SL.glm", "SL.bartMachine")), "not installed")
  expect_equal(kept, "SL.glm")
})

test_that("folds are assigned as in tmle()", {
  folds <- withr::with_seed(1, make_folds(23, 5))
  expect_setequal(folds, 1:5)
  expect_true(all(table(folds) %in% 4:5))
  perm <- withr::with_seed(1, sample(1:23))
  expect_equal(folds[perm], rep_len(1:5, 23))
})
