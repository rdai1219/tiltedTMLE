## print() and summary()

set.seed(801)
d_p <- sim_missing(300)

test_that("print() shows the estimate, interval and bootstrap interval", {
  fit <- tTMLE_in(d_p$Y, d_p$A, d_p$W, h = "ATT", family = "binomial", B = 20,
                  Qform = "Y ~ A + X1 + X2", gform = "A ~ X1", g.Deltaform = "Delta ~ A + X1")
  out <- utils::capture.output(res <- print(fit))
  expect_identical(res, fit)
  expect_true(any(grepl("ATT: average treatment effect on the treated", out)))
  expect_true(any(grepl("Parameter Estimate", out)))
  expect_true(any(grepl("95% Conf Interval", out)))
  expect_true(any(grepl("quantile-based", out)))

  s <- summary(fit)
  expect_s3_class(s, "summary.tTMLE")
  expect_equal(rownames(s$table), c("TMLE", "TMLE, bootstrap"))
  expect_equal(s$table$Estimate[1], fit$estimates$psi)
  expect_equal(s$table$Std.Error[2], sqrt(fit$estimates$bs.var))
  expect_equal(names(s$models), c("Q", "g", "Delta"))
  out2 <- utils::capture.output(print(s))
  expect_true(any(grepl("Untargeted estimates", out2)))
  expect_true(any(grepl("Missingness", out2)))
  expect_true(any(grepl("Propensity score bounds", out2)))
  expect_true(any(grepl("Bootstrap: 20 samples", out2)))
})

test_that("labels describe each kind of tilting function", {
  expect_match(describe_estimand(list(estimand = "ATE-E", setting = "external")), "external population")
  expect_match(describe_estimand(list(estimand = "user-defined", setting = "internal")), "propensity score")
  expect_match(describe_estimand(list(estimand = "user-defined", setting = "external")), "selection score")
  expect_match(describe_estimand(list(estimand = "prespecified h", setting = "fixed")), "prespecified")
  expect_equal(format_pvalue(1e-20, 4), "<2e-16")
})
