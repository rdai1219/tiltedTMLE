## The app must start from an installed package. Shiny loads inst/app/R/ into an
## environment whose parent is the global environment, and this test does the same.

test_that("app modules find the internal helpers and build their UI", {
  skip_if_not_installed("shiny")
  skip_if_not_installed("bslib")
  app_dir <- system.file("app", package = "tiltedTMLE")
  env <- new.env(parent = globalenv())          # same set-up as shiny::runApp()
  shiny::loadSupport(app_dir, renv = env, globalrenv = NULL)

  for (nm in c("SL_PRESETS", "prepare_analysis_data", "build_analysis_spec", "run_in_background")) {
    expect_true(exists(nm, envir = env, inherits = FALSE), info = nm)
  }
  expect_no_error(env$mod_data_ui("data"))
  expect_no_error(env$mod_data_output_ui("data"))
  expect_no_error(env$mod_settings_ui("settings"))
  expect_no_error(env$mod_settings_output_ui("settings"))
  expect_no_error(env$mod_run_ui("run"))
  expect_no_error(env$mod_results_ui("results"))
})
