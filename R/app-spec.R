# Settings step of the Shiny app. build_analysis_spec() checks the user's choices and
# returns an analysis plan: the estimator to call (tTMLE_h(), tTMLE_in() or tTMLE_ex()),
# its settings, a short description and any warnings. The data and the tilting
# function are added when the plan runs (see call_args() in R/app-run.R).

# Learners the app offers for SuperLearner, and the R package each one needs
SL_PRESETS <- c(SL.glm = NA, SL.mean = NA, SL.glmnet = "glmnet",
                SL.ranger = "ranger", SL.earth = "earth", SL.xgboost = "xgboost")

# Estimands each method offers (names = what the user sees)
estimand_choices <- function(setting) {
  switch(setting,
    fixed    = c("Tilted ATE with your weights h(x)" = "fixed"),
    internal = c("ATE" = "ATE", "ATT (treated)" = "ATT", "ATC (controls)" = "ATC", "ATO (overlap)" = "ATO",
                 "Custom: your own eta(g)" = "custom"),
    external = c("ATE-I (internal population)" = "ATE-I", "ATE-E (external population)" = "ATE-E",
                 "ATE-O (overlap population)" = "ATE-O", "Custom: your own eta(s)" = "custom"))
}

# Check a nuisance model choice: "glm", or "SL" with at least one learner whose package is
# installed. Returns the learners.
check_learner <- function(method, library, label) {
  if (method == "glm") return("SL.glm")
  if (method != "SL") stop("Unknown model choice for ", label, ": ", method, call. = FALSE)
  if (length(library) == 0) stop("Choose at least one SuperLearner learner for ", label, ".", call. = FALSE)
  bad <- setdiff(library, names(SL_PRESETS))
  if (length(bad) > 0) stop("Unknown learner(s) for ", label, ": ", paste(bad, collapse = ", "), call. = FALSE)
  need <- stats::na.omit(unname(SL_PRESETS[library]))
  not_installed <- need[!vapply(need, requireNamespace, logical(1), quietly = TRUE)]
  if (length(not_installed) > 0) {
    stop("Learner package(s) not installed for ", label, ": ", paste(not_installed, collapse = ", "), call. = FALSE)
  }
  library
}

# One lower truncation bound l, giving bounds (l, 1 - l); l = 0 means no truncation
check_lower_bound <- function(l, label) {
  if (length(l) != 1 || is.na(l) || l < 0 || l >= 0.5) {
    stop(label, " lower bound must be a number from 0 (no truncation) up to, but not including, 0.5.", call. = FALSE)
  }
  l
}

# glm formulas for the nuisance models: treatment-covariate interactions for the outcome
# regression, main terms for the others
glm_formulas <- function(covariates) {
  terms <- paste(covariates, collapse = " + ")
  list(Q = paste0("Y ~ A * (", terms, ")"), g = paste("A ~", terms), s = paste("D ~", terms),
       Delta = paste("Delta ~ A +", terms))
}

# prepared   output of prepare_analysis_data()
# settings   named list of the user's choices (see the defaults below)
# Returns an analysis plan; stops with a readable message on invalid settings.
build_analysis_spec <- function(prepared, settings = list()) {
  defaults <- list(
    estimand = NULL, custom_eta = "g*(1-g)", custom_deta = "",
    Q_method = "glm", Q_library = c("SL.glm", "SL.glmnet"),
    g_method = "glm", g_library = c("SL.glm", "SL.glmnet"),
    s_method = "glm", s_library = c("SL.glm", "SL.glmnet"),
    pi_method = "glm", pi_library = c("SL.glm", "SL.glmnet"),
    g_lower = 0.025, s_lower = 0.025,
    bootstrap = FALSE, n_boot = 200, boot_refit = TRUE, seed = NA, conf_level = 0.95,
    max_iter = 50, tol = 1e-6)
  st <- utils::modifyList(defaults, settings)
  method <- prepared$setting
  external <- method == "external"
  has_missing_Y <- prepared$summary$n_outcome_missing > 0
  warnings <- character()

  # ---- estimand ----
  valid <- unname(estimand_choices(method))
  if (is.null(st$estimand)) st$estimand <- valid[1]
  if (!(st$estimand %in% valid)) {
    stop("Estimand '", st$estimand, "' is not available for the ", method, " method.", call. = FALSE)
  }
  custom <- NULL
  if (st$estimand == "custom") {
    var <- if (method == "internal") "g" else "s"     # eta is a function of g or of s
    tilt <- make_tilt(st$custom_eta, st$custom_deta, var = var)
    custom <- list(eta = tilt$eta_text, deta = st$custom_deta, var = var,
                   deta_used = tilt$deta_text, deta_auto = tilt$deta_auto)
  }

  # ---- nuisance models and bounds ----
  Q_lib <- check_learner(st$Q_method, st$Q_library, "the outcome model")
  g_lib <- check_learner(st$g_method, st$g_library, "the treatment model")
  s_lib <- if (external) check_learner(st$s_method, st$s_library, "the selection model")
  pi_lib <- if (has_missing_Y) check_learner(st$pi_method, st$pi_library, "the missing-outcome model")
  g_lower <- check_lower_bound(st$g_lower, "Treatment propensity")
  s_lower <- if (external) check_lower_bound(st$s_lower, "Selection propensity")

  # ---- inference and iteration controls ----
  if (!is.numeric(st$conf_level) || st$conf_level <= 0.5 || st$conf_level >= 0.999) {
    stop("Confidence level must be between 0.5 and 0.999.", call. = FALSE)
  }
  if (isTRUE(st$bootstrap) && (is.na(st$n_boot) || st$n_boot < 20 || st$n_boot > 5000)) {
    stop("Number of bootstrap resamples must be between 20 and 5000.", call. = FALSE)
  }
  if (is.na(st$max_iter) || st$max_iter < 1) stop("Maximum iterations must be at least 1.", call. = FALSE)
  if (is.na(st$tol) || st$tol <= 0) stop("Tolerance must be positive.", call. = FALSE)

  # ---- arguments of the estimator (names as in tTMLE_in() and friends) ----
  f <- glm_formulas(names(prepared$W))
  args <- list(family = "binomial", gbound = g_lower, alpha.sig = 1 - st$conf_level)
  if (st$Q_method == "glm") args$Qform <- f$Q else args$Q.SL.library <- Q_lib
  if (st$g_method == "glm") args$gform <- f$g else args$g.SL.library <- g_lib
  if (external) {
    if (st$s_method == "glm") args$sform <- f$s else args$s.SL.library <- s_lib
    args$sbound <- s_lower
  }
  if (has_missing_Y) {
    if (st$pi_method == "glm") args$g.Deltaform <- f$Delta else args$g.Delta.SL.library <- pi_lib
  }
  if (method != "fixed") {
    args$max.iter <- st$max_iter
    args$tol <- st$tol
  }

  # ---- warnings the user should see before running ----
  uses_SL <- any(c(st$Q_method, st$g_method, if (external) st$s_method,
                   if (has_missing_Y) st$pi_method) == "SL")
  if (uses_SL && isTRUE(st$bootstrap) && isTRUE(st$boot_refit) && st$n_boot > 100) {
    warnings <- c(warnings, "SuperLearner with a large full-refit bootstrap can take a long time.")
  }
  if (st$estimand %in% c("ATT", "ATE-E") && !(isTRUE(st$bootstrap) && isTRUE(st$boot_refit))) {
    warnings <- c(warnings, paste0("For the ", st$estimand, ", influence curve based intervals can be ",
                                   "too narrow in moderate samples; consider the full-refit bootstrap."))
  }

  # ---- plain-language description ----
  model_txt <- function(m, lib) if (m == "glm") "glm" else paste0("SuperLearner (", paste(sub("^SL\\.", "", lib), collapse = ", "), ")")
  bound_txt <- function(l) if (l == 0) "no truncation" else paste0("truncated at ", l, " / ", 1 - l)
  lines <- c(
    paste0("Method: ", method, "; estimand: ", if (method == "fixed") "tilted ATE with your weights h(x)"
           else if (!is.null(custom)) "custom tilting function" else st$estimand),
    if (!is.null(custom)) paste0("Tilting function: eta(", custom$var, ") = ", custom$eta, "; derivative = ",
                                 custom$deta_used, if (custom$deta_auto) " (computed automatically)"),
    paste0("Outcome model: ", model_txt(st$Q_method, Q_lib), " (cross-validated)"),
    paste0("Treatment model: ", model_txt(st$g_method, g_lib), " (", bound_txt(g_lower), ")"),
    if (external) paste0("Selection model: ", model_txt(st$s_method, s_lib), " (", bound_txt(s_lower), ")"),
    if (has_missing_Y) paste0("Missing-outcome model: ", model_txt(st$pi_method, pi_lib)),
    paste0("Confidence level: ", format(100 * st$conf_level), "%; bootstrap: ",
           if (isTRUE(st$bootstrap)) paste0(st$n_boot, " resamples, nuisance models ",
                                             if (isTRUE(st$boot_refit)) "refit" else "held fixed")
           else "off (influence curve based intervals only)"),
    paste0("Random seed: ", if (is.na(st$seed)) "chosen when the analysis runs" else st$seed))

  list(method = method, estimand = st$estimand,
       fun = c(fixed = "tTMLE_h", internal = "tTMLE_in", external = "tTMLE_ex")[[method]],
       args = args, custom = custom,
       bootstrap = list(on = isTRUE(st$bootstrap), n_boot = st$n_boot, refit = isTRUE(st$boot_refit)),
       seed = st$seed, conf_level = st$conf_level, description = lines, warnings = warnings)
}
