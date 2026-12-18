#' Print and summarize a tilted TMLE fit
#'
#' `print()` shows the estimate, its influence curve based variance, p-value and
#' confidence interval, in the layout of the \pkg{tmle} package, and the bootstrap
#' quantile interval when there is one. `summary()` adds the untargeted benchmark
#' estimates, the nuisance models, the bounds and the targeting details.
#'
#' @param x,object An object of class `"tTMLE"`, from [tTMLE_in()], [tTMLE_ex()] or
#'   [tTMLE_h()].
#' @param digits Number of significant digits to print.
#' @param ... Not used.
#'
#' @return `print()` returns `x` invisibly. `summary()` returns an object of class
#'   `"summary.tTMLE"`; its `table` holds the estimate, standard error, confidence
#'   interval and p-value, with a second row for the bootstrap when `B > 1`.
#' @examples
#' set.seed(1)
#' n <- 300
#' W <- data.frame(W1 = rnorm(n))
#' A <- rbinom(n, 1, plogis(0.4 * W$W1))
#' Y <- rbinom(n, 1, plogis(-0.3 + 0.6 * A + 0.4 * W$W1))
#' fit <- tTMLE_in(Y, A, W, h = "ATO", family = "binomial",
#'                 Qform = "Y ~ A * W1", gform = "A ~ W1")
#' print(fit)
#' summary(fit)
#' @name tTMLE-methods
NULL

#' @rdname tTMLE-methods
#' @export
print.tTMLE <- function(x, digits = 5, ...) {
  e <- x$estimates
  interval <- function(ci) paste0("(", signif(ci[1], digits), ", ", signif(ci[2], digits), ")")
  cat(" ", describe_estimand(x), "\n", sep = "")
  cat("   Parameter Estimate: ", signif(e$psi, digits), "\n", sep = "")
  cat("   Estimated Variance: ", signif(e$var.psi, digits), "\n", sep = "")
  cat("              p-value: ", format_pvalue(e$pvalue, digits), "\n", sep = "")
  cat("    ", format(100 * (1 - x$alpha.sig)), "% Conf Interval: ", interval(e$CI), "\n", sep = "")
  if (!is.null(e$bs.CI.twosided)) {
    cat("       quantile-based: ", interval(e$bs.CI.twosided), "\n", sep = "")
  }
  if (!isTRUE(x$converged)) cat("   Warning: targeting did not converge\n")
  invisible(x)
}

#' @rdname tTMLE-methods
#' @export
summary.tTMLE <- function(object, ...) {
  e <- object$estimates
  table <- data.frame(Estimate = e$psi, Std.Error = sqrt(e$var.psi), CI.lower = e$CI[1],
                      CI.upper = e$CI[2], p.value = e$pvalue, row.names = "TMLE")
  if (!is.null(e$bs.var)) {
    table <- rbind(table, data.frame(Estimate = e$psi, Std.Error = sqrt(e$bs.var),
                                     CI.lower = e$bs.CI.twosided[1], CI.upper = e$bs.CI.twosided[2],
                                     p.value = NA, row.names = "TMLE, bootstrap"))
  }
  # [[ ]] for the elements that only some fits have: `$` would partially match
  # (object$s returns object$setting when there is no s)
  models <- c(Q = object$Qinit$type, g = object$g$type, s = object[["s"]]$type,
              Delta = object$g.Delta$type)
  h <- object$h[!is.na(object$h)]
  structure(list(
    call = object$call, label = describe_estimand(object), setting = object$setting,
    table = table, benchmarks = object$benchmarks, models = models, n = object$n,
    m = object[["m"]], family = object$family, Qbounds = object$Qbounds,
    gbound = object$gbound, sbound = object[["sbound"]], iter = object$iter,
    converged = object$converged, ess = sum(h)^2 / sum(h^2),
    bootstrap = object[["bootstrap"]], alpha.sig = object$alpha.sig),
    class = "summary.tTMLE")
}

#' @rdname tTMLE-methods
#' @export
print.summary.tTMLE <- function(x, digits = 4, ...) {
  pair <- function(b) paste0("(", signif(b[1], digits), ", ", signif(b[2], digits), ")")
  cat("Call:\n")
  print(x$call)
  cat("\n", x$label, "\n", sep = "")
  cat("Subjects: ", x$n, if (!is.null(x$m)) paste0(" internal, ", x$m, " external"), "\n", sep = "")
  cat("Outcome: family = \"", x$family, "\"", if (x$family == "gaussian")
      paste0(", Qbounds = ", pair(x$Qbounds)), "\n", sep = "")
  cat("\nEstimates (", format(100 * (1 - x$alpha.sig)), "% confidence intervals):\n", sep = "")
  print(signif(x$table, digits))
  if (!is.null(x$bootstrap)) {
    psi <- x$bootstrap$psi
    cat("Bootstrap: ", length(psi), " samples", if (any(is.na(psi)))
        paste0(" (", sum(is.na(psi)), " failed)"), ", nuisance models ",
        if (x$bootstrap$refit) "refit" else "held fixed", "\n", sep = "")
  }
  cat("\nUntargeted estimates:\n")
  print(signif(x$benchmarks, digits))
  cat("\nNuisance models:\n")
  labels <- c(Q = "Outcome regression", g = "Propensity score", s = "Selection score",
              Delta = "Missingness")
  for (nm in names(x$models)) cat("  ", format(labels[[nm]], width = 18), " ", x$models[[nm]], "\n", sep = "")
  cat("\nPropensity score bounds: ", pair(x$gbound), "\n", sep = "")
  if (!is.null(x$sbound)) cat("Selection score bounds:  ", pair(x$sbound), "\n", sep = "")
  cat("Effective sample size of the tilting weights: ", round(x$ess, 1), "\n", sep = "")
  if (x$setting == "fixed") {
    cat("Targeting: one step (prespecified h)\n")
  } else {
    cat("Targeting iterations: ", x$iter, if (isTRUE(x$converged)) " (converged)" else
        " (did not converge)", "\n", sep = "")
  }
  invisible(x)
}

# One-line description of the estimand
describe_estimand <- function(x) {
  named <- c(ATE = "average treatment effect",
             ATT = "average treatment effect on the treated",
             ATC = "average treatment effect on the controls",
             ATO = "average treatment effect in the overlap population",
             "ATE-I" = "average treatment effect in the internal population",
             "ATE-E" = "average treatment effect in the external population",
             "ATE-O" = "average treatment effect in the overlap population")
  if (x$estimand %in% names(named)) return(paste0(x$estimand, ": ", named[[x$estimand]]))
  switch(x$setting,
         fixed = "Tilted average treatment effect, prespecified tilting function",
         internal = "Tilted average treatment effect, user-defined function of the propensity score",
         external = "Tilted average treatment effect, user-defined function of the selection score")
}

format_pvalue <- function(p, digits) {
  if (is.na(p)) return("NA")
  if (p < 2e-16) "<2e-16" else format(signif(p, digits))
}
