# Make the package's internal helpers visible to the app's module code.
#
# Shiny sources every file in this R/ folder into one environment (whose parent is
# the global environment) before running app.R, and the module functions defined
# here look up names in that environment. The helpers below are internal to
# tiltedTMLE (not exported), so they are copied into the same environment.
# (This file name starts with "00-" so it is loaded first.)
#
# Note: under devtools::load_all() every internal object is visible anyway, so a
# missing name here only shows up when the package is installed normally; see
# tests/testthat/test-app-launch.R.

for (nm in c("prepare_analysis_data", "binary_levels", "build_analysis_spec", "estimand_choices",
             "SL_PRESETS", "run_in_background", "est_row",
             "results_table", "diagnostics_table", "plot_overlap", "plot_weights", "plot_estimators",
             "summary_text", "reproduction_script", "render_report", "make_tilt", "plot_tilt")) {
  assign(nm, get(nm, envir = asNamespace("tiltedTMLE")))
}
rm(nm)
