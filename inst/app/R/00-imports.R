# Shiny sources the files in this folder into one environment whose parent is the
# global environment, so the modules cannot see unexported package objects. Copy
# the internal helpers they use into that environment. Under devtools::load_all()
# all internals are visible anyway, so tests/testthat/test-app-launch.R checks this.

for (nm in c("prepare_analysis_data", "binary_levels", "build_analysis_spec", "estimand_choices",
             "SL_PRESETS", "run_in_background", "est_row",
             "results_table", "diagnostics_table", "plot_overlap", "plot_weights", "plot_estimators",
             "summary_text", "reproduction_script", "render_report", "make_tilt", "plot_tilt")) {
  assign(nm, get(nm, envir = asNamespace("tiltedTMLE")))
}
rm(nm)
