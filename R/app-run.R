# Run step of the Shiny app.
#
# The app runs an analysis in two stages, each in a background R process:
#   stage 1  run_analysis_main():      the main fit: estimates, standard errors, intervals
#                                      and diagnostics. Shown to the user immediately.
#   stage 2  run_analysis_bootstrap(): the bootstrap (only if requested); added when finished.
# Both take the prepared data (prepare_analysis_data()) and the plan (build_analysis_spec()),
# keep everything in memory, and return either a result bundle or a "run_error" object.
# Both start from the plan's random seed, so the bootstrap stage reproduces the main fit.

# ---- helpers ----

# Wald interval from an estimate and a standard error at the chosen confidence level
wald_ci <- function(est, se, conf_level) {
  z <- stats::qnorm(1 - (1 - conf_level) / 2)
  c(est - z * se, est + z * se)
}

# One row of the estimates table
est_row <- function(name, est, se = NA_real_, ci = c(NA_real_, NA_real_), note = "") {
  data.frame(Estimator = name, Estimate = est, SE = se, `CI lower` = ci[1], `CI upper` = ci[2],
             Note = note, check.names = FALSE, stringsAsFactors = FALSE)
}

# Arguments of the estimator call: the data, the tilting function and the plan's settings.
# A custom tilting function is rebuilt from its text, so no function crosses to the worker.
call_args <- function(prepared, spec) {
  data <- list(Y = prepared$Y, A = prepared$A, W = prepared$W)
  if (spec$method == "external") data$D <- prepared$D
  tilt <- if (spec$method == "fixed") {
    list(h = prepared$h)
  } else if (spec$estimand == "custom") {
    t <- make_tilt(spec$custom$eta, spec$custom$deta, spec$custom$var)
    list(h = t$eta, h.dot = t$eta_dot)
  } else {
    list(h = spec$estimand)
  }
  c(data, tilt, spec$args)
}

# Names of the functions on the call stack (no arguments, so no data), used to show where an
# error happened. Wrapper functions are left out.
call_chain <- function() {
  nm <- vapply(sys.calls(), function(cl) paste(deparse(cl[[1]], nlines = 1), collapse = ""), "")
  nm <- nm[!nm %in% c("withCallingHandlers", "tryCatch", "tryCatchList", "tryCatchOne", "doTryCatch", "do.call", "eval", "eval.parent")]
  utils::tail(unique(nm), 8)
}

# Turn a caught error into a run_error object: message, the failing call and the call chain
run_error_from <- function(e, chain) {
  structure(list(message = conditionMessage(e),
                 call = if (is.null(conditionCall(e))) NA_character_ else paste(deparse(conditionCall(e), nlines = 1), collapse = ""),
                 where = chain),
            class = "run_error")
}

# Run expr; collect its warnings (as text) instead of printing them
with_warnings <- function(expr) {
  w <- character()
  value <- withCallingHandlers(expr, warning = function(cond) {
    w <<- c(w, conditionMessage(cond)); invokeRestart("muffleWarning")
  })
  list(value = value, warnings = unique(w))
}

# Run `stage` with error capture: returns its value, or a run_error with the call chain
capture_run <- function(stage) {
  chain <- NULL
  tryCatch(withCallingHandlers(stage(), error = function(e) chain <<- call_chain()),
           error = function(e) run_error_from(e, chain))
}

# ---- stage 1: the main fit ----

run_analysis_main <- function(prepared, spec) {
  capture_run(function() {
    t0 <- Sys.time()
    fit <- with_warnings(fit_main(prepared, spec))
    bundle <- fit$value
    bundle$warnings <- fit$warnings
    bundle$seconds <- as.numeric(difftime(Sys.time(), t0, units = "secs"))
    bundle$spec_description <- spec$description
    bundle$package_version <- as.character(utils::packageVersion("tiltedTMLE"))
    bundle$r_version <- R.version.string
    bundle
  })
}

# The estimator call; builds the estimates table and the diagnostics the results step needs
# (propensity scores, tilting weights, influence curve). Raw data are not kept.
fit_main <- function(prepared, spec) {
  if (!is.na(spec$seed)) set.seed(spec$seed)
  fit <- do.call(spec$fun, call_args(prepared, spec))
  e <- fit$estimates
  b <- fit$benchmarks
  tab <- rbind(
    est_row("TMLE", e$psi, sqrt(e$var.psi), e$CI, "influence curve based interval"),
    est_row("One-step (AIPW)", b[["AIPW"]], note = "benchmark, not targeted"),
    est_row("IPW", b[["IPW"]], note = "benchmark, not targeted"),
    est_row("Plug-in", b[["plugin"]], note = "benchmark, not targeted"))

  study <- if (spec$method == "external") prepared$D == 1 else rep(TRUE, length(prepared$A))
  g1W <- if (is.null(fit$g$g1W.star)) fit$g$g1W else fit$g$g1W.star
  diagnostics <- list(A = prepared$A[study], g1W = g1W[study], h = fit$h[study], IC = fit$IC,
                      pi0W = fit$g.Delta$pDelta1[, "A0"], pi1W = fit$g.Delta$pDelta1[, "A1"])
  if (spec$method == "external") {
    diagnostics$D <- prepared$D
    diagnostics$s1W <- fit$s$s1W.star
    diagnostics$s1W_initial <- fit$s$s1W
  }
  list(method = spec$method, estimand = spec$estimand, conf_level = spec$conf_level, table = tab,
       converged = if (spec$method == "fixed") NA else fit$converged, iterations = fit$iter,
       diagnostics = diagnostics, bounds = list(g = fit$gbound, s = fit$sbound),
       n_analysis = prepared$summary$n_analysis,
       n_missing_outcomes = prepared$summary$n_outcome_missing)
}

# ---- stage 2: the bootstrap ----

# Returns list(se, CI_normal, CI_percentile, estimates, n_failed, refit, ...) or a run_error
run_analysis_bootstrap <- function(prepared, spec) {
  capture_run(function() {
    t0 <- Sys.time()
    if (!is.na(spec$seed)) set.seed(spec$seed)
    args <- c(call_args(prepared, spec), list(B = spec$bootstrap$n_boot, B.refit = spec$bootstrap$refit))
    b <- with_warnings(do.call(spec$fun, args))
    e <- b$value$estimates
    if (is.null(e$bs.var)) stop("The bootstrap failed: fewer than two resamples gave an estimate.", call. = FALSE)
    se <- sqrt(e$bs.var)
    psi <- b$value$bootstrap$psi
    list(se = se, CI_normal = wald_ci(e$psi, se, spec$conf_level), CI_percentile = e$bs.CI.twosided,
         estimates = psi, n_failed = sum(is.na(psi)), refit = spec$bootstrap$refit,
         warnings = b$warnings, seconds = as.numeric(difftime(Sys.time(), t0, units = "secs")),
         n_boot = spec$bootstrap$n_boot, seed = spec$seed)
  })
}

# ---- background execution ----

# Start `kind` ("main" or "bootstrap") in a separate R process and return a future.
# The worker loads the same tiltedTMLE as the calling session: from the source folder
# when the session uses pkgload::load_all() (development), otherwise the installed copy.
run_in_background <- function(kind = c("main", "bootstrap"), prepared, spec,
                              pkg_path = getNamespaceInfo(asNamespace("tiltedTMLE"), "path")) {
  kind <- match.arg(kind)
  future::future({
    if (file.exists(file.path(pkg_path, "DESCRIPTION")) && !dir.exists(file.path(pkg_path, "Meta"))) {
      pkgload::load_all(pkg_path, quiet = TRUE)
    } else {
      loadNamespace("tiltedTMLE")
    }
    # Look the function up in the loaded namespace (avoids `:::` inside the package)
    fun <- get(if (kind == "main") "run_analysis_main" else "run_analysis_bootstrap",
               envir = asNamespace("tiltedTMLE"))
    fun(prepared, spec)
  }, seed = NULL)   # the run sets its own seed; seed = TRUE would switch the worker to
                    # L'Ecuyer-CMRG and the numbers would no longer match set.seed() in R
}
