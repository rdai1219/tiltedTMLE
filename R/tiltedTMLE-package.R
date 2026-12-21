#' tiltedTMLE: Targeted Maximum Likelihood Estimation of Tilted Average Treatment Effects
#'
#' A tilted average treatment effect averages the conditional treatment effect over a
#' target population defined by a tilting function \eqn{h},
#' \deqn{\tau_h = E[h(W)\{Q(1, W) - Q(0, W)\}] / E\{h(W)\},}
#' with \eqn{Q(a, W) = E(Y \mid A = a, W)}. The package provides targeted maximum
#' likelihood estimators for three kinds of tilting function, with arguments that follow
#' the `tmle()` function of the \pkg{tmle} package:
#' \describe{
#'   \item{[tTMLE_in()]}{\eqn{h} is a function of the propensity score: the average
#'     treatment effect (ATE), the effect on the treated (ATT), on the controls (ATC), in
#'     the overlap population (ATO), or a user-defined function (Fang, 2026).}
#'   \item{[tTMLE_ex()]}{\eqn{h} is a function of the selection score that relates an
#'     internal study to an external sample with covariates only: the effect in the
#'     internal (ATE-I), external (ATE-E) or overlap (ATE-O) population, or a
#'     user-defined function (Fang, 2026).}
#'   \item{[tTMLE_h()]}{\eqn{h} is prespecified: a vector of weights or a function of the
#'     covariates (Fang and He, 2026).}
#' }
#' The three functions return an object of class `"tTMLE"` with [print()][tTMLE-methods]
#' and [summary()][tTMLE-methods] methods. Outcomes may be binary or continuous and
#' missing at random. [add_missing_indicators()] prepares covariates with missing values,
#' and [run_app()] starts a Shiny application.
#'
#' @references
#' Fang, Y. (2026). Targeted learning for tilted average treatment effects.
#' *Statistics in Biopharmaceutical Research*.
#'
#' Fang, Y. and He, W. (2026). Targeted learning for externally controlled trials and
#' beyond. arXiv:2611.28421, <https://arxiv.org/abs/2611.28421>.
#'
#' Gruber, S. and van der Laan, M. J. (2012). tmle: An R package for targeted maximum
#' likelihood estimation. *Journal of Statistical Software*, 51(13), 1--35.
#'
#' @keywords internal
"_PACKAGE"
