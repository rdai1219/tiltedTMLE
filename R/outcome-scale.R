# Continuous outcomes (Fang and He, 2026, Sec. 3.3.2; Gruber and van der Laan, 2012).
# Y is rescaled to [0, 1] with bounds [a, b] and the TMLE is computed on that scale
# with quasi-binomial working models. Estimates, standard errors and confidence
# limits are then multiplied by (b - a); the shift a cancels because tau is a
# difference of means. Binary outcomes have bounds c(0, 1) and are not rescaled.

# TRUE if every observed value of Y is 0 or 1
is_binary_outcome <- function(Y) all(Y[!is.na(Y)] %in% c(0, 1))

# NULL gives c(0, 1) for a binary outcome and the observed range otherwise
outcome_bounds <- function(Y, Ybounds = NULL) {
  y <- Y[!is.na(Y)]
  if (is.null(Ybounds)) {
    Ybounds <- if (is_binary_outcome(y)) c(0, 1) else range(y)
  }
  if (length(Ybounds) != 2 || !all(is.finite(Ybounds)) || Ybounds[1] >= Ybounds[2]) {
    stop("`Ybounds` must be a length-2 vector of finite values with lower < upper ",
         "(a constant outcome cannot be analysed).", call. = FALSE)
  }
  if (any(y < Ybounds[1] | y > Ybounds[2])) {
    stop("All observed `Y` values must lie within `Ybounds` = [",
         Ybounds[1], ", ", Ybounds[2], "].", call. = FALSE)
  }
  Ybounds
}

rescale_outcome <- function(Y, Ybounds) (Y - Ybounds[1]) / (Ybounds[2] - Ybounds[1])

# Map estimates, standard errors and confidence limits back to the original scale.
# The fitted nuisance objects stay on the [0, 1] scale.
unscale_results <- function(out, Ybounds) {
  k <- Ybounds[2] - Ybounds[1]
  fields <- c("MLE", "IPW", "AIPW", "AIPW_se", "TMLE", "TMLE_se", "TMLE_CI",
              "Bootstrap_SE", "Bootstrap_CI_normal", "Bootstrap_CI_percentile")
  for (f in intersect(fields, names(out))) out[[f]] <- k * out[[f]]
  out$Ybounds <- Ybounds
  out
}
