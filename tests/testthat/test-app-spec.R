## Tests for the app's settings step: build_analysis_spec() and the fixed-h weight column.
## Synthetic data only.

prep_for <- function(setting, missing_Y = FALSE, with_h = FALSE) {
  set.seed(31)
  n <- 120
  df <- data.frame(y = sample(c("No", "Yes"), n, TRUE), a = sample(c("C", "T"), n, TRUE),
                   x1 = rnorm(n), x2 = rnorm(n), w = runif(n, 0.5, 2))
  if (missing_Y) df$y[1:8] <- NA
  if (setting == "external") {
    df$src <- rep(c("trial", "ext"), each = n / 2)
    df$y[df$src == "ext"] <- NA; df$a[df$src == "ext"] <- NA
  }
  prepare_analysis_data(df, setting, "y", "a", c("x1", "x2"), "Yes", "T",
                        d = if (setting == "external") "src", d_one = if (setting == "external") "trial",
                        h = if (with_h || setting == "fixed") "w")
}

test_that("fixed-h weight column: required, validated, only for the fixed setting", {
  df0 <- data.frame(y = c("No", "Yes", "No", "Yes"), a = c("C", "T", "C", "T"), x = 1:4)
  expect_error(prepare_analysis_data(df0, "fixed", "y", "a", "x", "Yes", "T"), "choose the column that holds the tilting weights")
  p1 <- prep_for("fixed"); expect_equal(length(p1$h), 120); expect_true(all(p1$h > 0))
  expect_named(p1$summary$h, c("min", "mean", "max", "ess"))
  expect_lte(p1$summary$h$ess, 120)
  expect_null(prep_for("internal", with_h = TRUE)$h)          # ignored outside fixed
  df <- data.frame(y = c("No", "Yes", "No", "Yes"), a = c("C", "T", "C", "T"), x = 1:4, w = c(1, -1, 1, 1))
  expect_error(prepare_analysis_data(df, "fixed", "y", "a", "x", "Yes", "T", h = "w"), "no negative")
  df$w <- c("a", "b", "c", "d")
  expect_error(prepare_analysis_data(df, "fixed", "y", "a", "x", "Yes", "T", h = "w"), "must be numeric")
})

test_that("estimand_choices() lists the right estimands per method", {
  expect_equal(unname(estimand_choices("internal")), c("ATE", "ATT", "ATC", "ATO", "custom"))
  expect_equal(unname(estimand_choices("external")), c("ATE-I", "ATE-E", "ATE-O", "custom"))
  expect_equal(unname(estimand_choices("fixed")), "fixed")
})

test_that("internal plan: arguments of tTMLE_in(), and the plan really runs", {
  p <- prep_for("internal")
  s <- build_analysis_spec(p, list(estimand = "ATT", g_lower = 0.05))
  expect_equal(s$fun, "tTMLE_in")
  expect_equal(s$args$gbound, 0.05)
  expect_equal(s$args$Qform, "Y ~ A * (x1 + x2)")
  expect_equal(s$args$gform, "A ~ x1 + x2")
  expect_equal(s$args$family, "binomial")
  expect_equal(s$args$alpha.sig, 0.05)
  expect_true(any(grepl("ATT", s$description)))
  out <- do.call(tTMLE_in, c(list(p$Y, p$A, p$W, h = "ATT"), s$args))
  expect_true(is.finite(out$estimates$psi))
  expect_equal(out$gbound, c(0.05, 0.95))
})

test_that("external plan includes the selection model and runs", {
  p <- prep_for("external")
  s <- build_analysis_spec(p, list(estimand = "ATE-O", s_lower = 0.05))
  expect_equal(s$fun, "tTMLE_ex")
  expect_equal(s$args$sbound, 0.05)
  expect_equal(s$args$sform, "D ~ x1 + x2")
  expect_true(any(grepl("Selection model", s$description)))
  out <- do.call(tTMLE_ex, c(list(p$Y, p$A, p$W, p$D, h = "ATE-O"), s$args))
  expect_true(is.finite(out$estimates$psi))
})

test_that("fixed plan runs; the bootstrap settings are kept in the plan", {
  p <- prep_for("fixed")
  s <- build_analysis_spec(p, list())
  expect_equal(s$fun, "tTMLE_h")
  expect_null(s$args$max.iter)
  out <- do.call(tTMLE_h, c(list(p$Y, p$A, p$W, h = p$h), s$args))
  expect_true(is.finite(out$estimates$psi))
  s2 <- build_analysis_spec(p, list(bootstrap = TRUE, n_boot = 50, boot_refit = FALSE))
  expect_equal(s2$bootstrap, list(on = TRUE, n_boot = 50, refit = FALSE))
  expect_true(any(grepl("50 resamples, nuisance models held fixed", s2$description)))
})

test_that("missing outcomes add the missing-outcome model to the plan", {
  p <- prep_for("internal", missing_Y = TRUE)
  s <- build_analysis_spec(p, list(estimand = "ATE"))
  expect_equal(s$args$g.Deltaform, "Delta ~ A + x1 + x2")
  expect_true(any(grepl("Missing-outcome model", s$description)))
  out <- do.call(tTMLE_in, c(list(p$Y, p$A, p$W, h = "ATE"), s$args))
  expect_true(is.finite(out$estimates$psi))
  ## no missing outcomes: no missingness model
  s0 <- build_analysis_spec(prep_for("internal"), list())
  expect_null(s0$args$g.Deltaform)
  expect_false(any(grepl("Missing-outcome model", s0$description)))
})

test_that("SuperLearner choices map to arguments and are validated", {
  p <- prep_for("internal")
  s <- build_analysis_spec(p, list(Q_method = "SL", Q_library = c("SL.glm", "SL.mean")))
  expect_equal(s$args$Q.SL.library, c("SL.glm", "SL.mean"))
  expect_null(s$args$Qform)
  expect_true(any(grepl("SuperLearner \\(glm, mean\\)", s$description)))
  expect_error(build_analysis_spec(p, list(Q_method = "SL", Q_library = character())), "at least one")
  expect_error(build_analysis_spec(p, list(Q_method = "SL", Q_library = "SL.nope")), "Unknown learner")
  expect_error(build_analysis_spec(p, list(Q_method = "nope")), "Unknown model choice")
})

test_that("invalid settings give readable errors", {
  p <- prep_for("internal")
  expect_error(build_analysis_spec(p, list(estimand = "ATE-O")), "not available")
  expect_error(build_analysis_spec(p, list(g_lower = 0.6)), "lower bound")
  expect_error(build_analysis_spec(p, list(conf_level = 1.2)), "Confidence level")
  expect_error(build_analysis_spec(p, list(bootstrap = TRUE, n_boot = 5)), "between 20 and 5000")
  expect_error(build_analysis_spec(p, list(max_iter = 0)), "at least 1")
  expect_error(build_analysis_spec(p, list(tol = 0)), "positive")
})

test_that("hints appear for ATT and ATE-E without the full-refit bootstrap", {
  p <- prep_for("internal")
  expect_true(any(grepl("full-refit bootstrap", build_analysis_spec(p, list(estimand = "ATT"))$warnings)))
  expect_length(build_analysis_spec(p, list(estimand = "ATT", bootstrap = TRUE))$warnings, 0)
  expect_true(any(grepl("full-refit", build_analysis_spec(p, list(estimand = "ATT", bootstrap = TRUE,
                                                                   boot_refit = FALSE))$warnings)))
  expect_length(build_analysis_spec(p, list(estimand = "ATE"))$warnings, 0)
  pe <- prep_for("external")
  expect_true(any(grepl("ATE-E", build_analysis_spec(pe, list(estimand = "ATE-E"))$warnings)))
})
