#' Tilted TMLE when the tilting function depends on the propensity score
#'
#' `tTMLE_in()` estimates an internally tilted average treatment effect
#' \deqn{\tau_h = \frac{E[h(W)\{Q(1, W) - Q(0, W)\}]}{E\{h(W)\}}, \qquad
#'   h(W) = \eta\{g(W)\},}
#' where \eqn{Q(a, W) = E(Y \mid A = a, W)} is the outcome regression and
#' \eqn{g(W) = P(A = 1 \mid W)} is the propensity score. The function \eqn{\eta}
#' defines the target population: \eqn{\eta(g) = 1} gives the average treatment
#' effect (ATE), \eqn{\eta(g) = g} the effect on the treated (ATT),
#' \eqn{\eta(g) = 1 - g} the effect on the controls (ATC) and
#' \eqn{\eta(g) = g(1 - g)} the effect in the overlap population (ATO). Because
#' \eqn{h} depends on \eqn{g}, the outcome regression and the propensity score are
#' updated in turn until the efficient influence curve equation is solved, and the
#' standard error accounts for the estimation of \eqn{h} (Fang, 2026).
#'
#' The arguments and their defaults follow the `tmle()` function of the \pkg{tmle}
#' package (Gruber and van der Laan, 2012). Each nuisance function is estimated with
#' [SuperLearner::SuperLearner()], with [stats::glm()] when a regression formula is
#' given (`Qform`, `gform`, `g.Deltaform`), or supplied directly (`Q`, `g1W`,
#' `pDelta1`). Three features of `tmle()` are not offered: covariate screening for
#' the propensity score (`prescreenW.g`), because removing covariates from \eqn{g}
#' changes the target population of a tilted effect; a linear fluctuation; and
#' clustered or weighted observations (`id`, `obsWeights`). The default libraries
#' replace the BART learners of `tmle()` by `"SL.gam"`.
#'
#' @section Outcomes:
#' With `family = "gaussian"` (default) the outcome is treated as continuous and
#' bounded. It is truncated to `Qbounds` and rescaled to \eqn{[0, 1]} by its observed
#' range; the initial outcome regression is a linear regression or a gaussian super
#' learner on that scale, with predictions kept in \eqn{[1 - \alpha, \alpha]}; the
#' targeting steps use a logistic fluctuation (Gruber and van der Laan, 2010); and the
#' estimate, influence curve and intervals are mapped back to the outcome scale. With
#' `family = "binomial"` the outcome must lie in \eqn{[0, 1]}, usually 0/1, the
#' initial regression is a logistic regression or a binomial super learner, and the
#' confidence interval is kept within \eqn{[-1, 1]}.
#'
#' @section Missing outcomes:
#' Outcomes may be missing at random given `A` and `W`. Set `Delta = 0` for a missing
#' outcome (the default does this wherever `Y` is `NA`). The outcome regression is fit
#' on the observed outcomes, the missingness mechanism
#' \eqn{P(\Delta = 1 \mid A, W)} is estimated (or supplied as `pDelta1`), and the
#' clever covariates use \eqn{1 / P(A = a, \Delta = 1 \mid W)}, with
#' \eqn{P(A = a, \Delta = 1 \mid W)} bounded below by the lower bound in `gbound`.
#'
#' @section Bootstrap:
#' With `B > 1`, the estimate is recomputed on `B` bootstrap samples, giving the
#' bootstrap variance `bs.var` and the quantile interval `bs.CI.twosided`. By default,
#' as in `tmle()`, the initial estimates of the nuisance functions are held fixed and
#' only the targeting is repeated. With `B.refit = TRUE` every nuisance model is refit
#' on each bootstrap sample, so the bootstrap also reflects their estimation; this is
#' slower, especially with super learner.
#'
#' @param Y Outcome, continuous or binary. May be `NA` where `Delta = 0`.
#' @param A Binary treatment indicator, 1 for treatment and 0 for control.
#' @param W Vector, matrix or data frame of baseline covariates, without missing values
#'   (see [add_missing_indicators()]). Unnamed columns are named `W1`, `W2`, ...
#' @param h The tilting function: `"ATE"`, `"ATT"`, `"ATC"` or `"ATO"`, or a function
#'   \eqn{\eta} of the propensity score that returns non-negative weights, such as
#'   `function(g) g * (1 - g)`.
#' @param h.dot Optional derivative of a user-supplied \eqn{\eta}; when `NULL` it is
#'   computed numerically. Ignored for a named estimand.
#' @param Delta Indicator that the outcome is observed (1) or missing (0). Defaults to
#'   1 wherever `Y` is not `NA`.
#' @param Q Optional \eqn{n \times 2} matrix of initial values for the outcome
#'   regression, with columns \eqn{E(Y \mid A = 0, W)} and \eqn{E(Y \mid A = 1, W)}.
#' @param Qform Optional regression formula for \eqn{E(Y \mid A, W)} for [stats::glm()],
#'   such as `"Y ~ A + W1 + W2"`; `"Y ~ ."` gives a main-terms model. Overrides
#'   `Q.SL.library`.
#' @param Qbounds Bounds on the outcome and on the initial outcome regression for
#'   `family = "gaussian"`. Defaults to the range of the observed outcomes, widened by
#'   1% of the minimum and maximum. Ignored when `family = "binomial"`.
#' @param Q.SL.library Prediction algorithms for super learner estimation of the
#'   outcome regression.
#' @param cvQinit Logical. If `TRUE` (default), the initial outcome regression is
#'   cross-validated: each observation is predicted by a fit that does not use it, with
#'   `V.Q` folds.
#' @param g1W Optional vector of propensity scores \eqn{P(A = 1 \mid W)}.
#' @param gform Optional regression formula for the propensity score, such as
#'   `"A ~ W1 + W2"`. Overrides `g.SL.library`.
#' @param gbound Bounds for the propensity score: a lower bound \eqn{l}, giving
#'   \eqn{(l, 1 - l)}, or a vector `c(lower, upper)`. Defaults to
#'   \eqn{l = 5 / \{\sqrt{n} \log(n)\}}, with \eqn{n} the number of observed outcomes.
#' @param pDelta1 Optional \eqn{n \times 2} matrix of the probabilities that the outcome
#'   is observed, \eqn{P(\Delta = 1 \mid A = 0, W)} and \eqn{P(\Delta = 1 \mid A = 1, W)}.
#' @param g.Deltaform Optional regression formula for the missingness mechanism, such as
#'   `"Delta ~ A + W1"`. Overrides `g.Delta.SL.library`.
#' @param g.SL.library,g.Delta.SL.library Prediction algorithms for super learner
#'   estimation of the propensity score and of the missingness mechanism.
#' @param family `"gaussian"` (default) or `"binomial"`; see the Outcomes section.
#' @param alpha Predictions of the rescaled initial outcome regression are kept in
#'   \eqn{[1 - \alpha, \alpha]}.
#' @param V.Q,V.g,V.Delta Numbers of cross-validation folds for super learner estimation
#'   of the outcome regression (also used by `cvQinit`), the propensity score and the
#'   missingness mechanism.
#' @param verbose Logical; if `TRUE`, report progress.
#' @param Q.discreteSL,g.discreteSL,g.Delta.discreteSL Logical; if `TRUE`, use the
#'   discrete super learner, the single algorithm with the smallest cross-validated
#'   risk, instead of the ensemble.
#' @param alpha.sig Significance level: confidence intervals have coverage
#'   \eqn{1 - \alpha_{sig}}.
#' @param B Number of bootstrap samples. `B = 1` (default) gives influence curve based
#'   inference only; see the Bootstrap section.
#' @param B.refit Logical. With `B > 1`, refit the nuisance models on each bootstrap
#'   sample (`TRUE`) or hold the initial estimates fixed (`FALSE`, default).
#' @param max.iter,tol Maximum number of targeting iterations, and the tolerance:
#'   targeting stops when the mean of the efficient influence curve, or every
#'   fluctuation coefficient, is below `tol` in absolute value.
#'
#' @return An object of class `"tTMLE"`, a list with components
#' \item{estimates}{List with `psi` (estimate), `var.psi` (influence curve based
#'   variance), `CI` (confidence interval), `pvalue` (two-sided p-value for
#'   \eqn{\tau_h = 0}) and, when `B > 1`, `bs.var` and `bs.CI.twosided`.}
#' \item{estimand}{Name of the estimand, such as `"ATT"`, or `"user-defined"` or
#'   `"prespecified h"`.}
#' \item{setting}{`"internal"`, `"external"` or `"fixed"`.}
#' \item{benchmarks}{Initial, untargeted estimates for comparison: the plug-in
#'   (substitution) estimate `plugin`, the inverse probability weighted estimate `IPW`
#'   (weights normalized within each arm) and the one-step estimate `AIPW`.}
#' \item{Qinit}{Initial outcome regression: `Q`, a matrix with columns `Q0W` and `Q1W`
#'   on the outcome scale; `type`, the estimation method; and `coef`, the regression
#'   coefficients or super learner weights.}
#' \item{Qstar}{Targeted outcome regression, with columns `Q0W` and `Q1W`.}
#' \item{g}{Propensity score: `g1W` (initial estimate), `g1W.star` (after targeting,
#'   `tTMLE_in()` only), `type` and `coef`.}
#' \item{g.Delta}{Missingness mechanism: `pDelta1`, a matrix with columns `A0` and
#'   `A1`, `type` and `coef`.}
#' \item{h}{Tilting weights \eqn{h(W_i)} at the final estimates (`NA` for external
#'   subjects in `tTMLE_ex()`).}
#' \item{IC}{Estimated efficient influence curve.}
#' \item{iter,converged}{Number of targeting iterations and whether the stopping rule
#'   was met.}
#' \item{bootstrap}{When `B > 1`: `psi`, the bootstrap estimates (`NA` where a
#'   bootstrap sample failed), and `refit`.}
#' \item{gbound,Qbounds,family,alpha.sig}{Settings used.}
#' \item{n}{Number of subjects (in `tTMLE_ex()`, internal subjects; `m` is the number
#'   of external subjects).}
#' \item{call}{The matched call.}
#'
#' @references
#' Fang, Y. (2026). Targeted learning for tilted average treatment effects.
#' *Statistics in Biopharmaceutical Research*.
#'
#' Gruber, S. and van der Laan, M. J. (2010). A targeted maximum likelihood estimator
#' of a causal effect on a bounded continuous outcome. *The International Journal of
#' Biostatistics*, 6(1), Article 26.
#'
#' Gruber, S. and van der Laan, M. J. (2012). tmle: An R package for targeted maximum
#' likelihood estimation. *Journal of Statistical Software*, 51(13), 1--35.
#'
#' @seealso [tTMLE_ex()] for a tilting function of the selection score, [tTMLE_h()] for
#'   a prespecified tilting function, [summary.tTMLE()].
#' @examples
#' set.seed(1)
#' n <- 500
#' W <- data.frame(W1 = rnorm(n), W2 = rbinom(n, 1, 0.5))
#' A <- rbinom(n, 1, plogis(0.4 * W$W1 - 0.5 * W$W2))
#' Y <- rbinom(n, 1, plogis(-0.5 + (0.6 + 0.4 * W$W1) * A + 0.5 * W$W1))
#'
#' fit <- tTMLE_in(Y, A, W, h = "ATT", family = "binomial",
#'                 Qform = "Y ~ A * (W1 + W2)", gform = "A ~ W1 + W2")
#' fit
#' summary(fit)
#'
#' # A user-defined tilting function: entropy weights
#' entropy <- function(g) -g * log(g) - (1 - g) * log(1 - g)
#' tTMLE_in(Y, A, W, h = entropy, family = "binomial",
#'          Qform = "Y ~ A * (W1 + W2)", gform = "A ~ W1 + W2")
#' @export
tTMLE_in <- function(Y, A, W, h = "ATE", h.dot = NULL, Delta = as.integer(!is.na(Y)),
                     Q = NULL, Qform = NULL, Qbounds = NULL,
                     Q.SL.library = c("SL.glm", "SL.gam", "SL.glmnet"), cvQinit = TRUE,
                     g1W = NULL, gform = NULL, gbound = NULL,
                     pDelta1 = NULL, g.Deltaform = NULL,
                     g.SL.library = c("SL.glm", "SL.gam", "SL.glmnet"),
                     g.Delta.SL.library = c("SL.glm", "SL.gam", "SL.glmnet"),
                     family = "gaussian", alpha = 0.9995,
                     V.Q = 10, V.g = 10, V.Delta = 10, verbose = FALSE,
                     Q.discreteSL = FALSE, g.discreteSL = FALSE, g.Delta.discreteSL = FALSE,
                     alpha.sig = 0.05, B = 1, B.refit = FALSE, max.iter = 50, tol = 1e-6) {
  run_tTMLE("internal", as.list(environment()), match.call())
}

#' Tilted TMLE when the tilting function depends on the selection score
#'
#' `tTMLE_ex()` combines an internal study, with covariates, treatment and outcome, and
#' an external sample with covariates only, to estimate a tilted average treatment
#' effect in the internal study population,
#' \deqn{\tau_h = \frac{E[h(W)\{Q(1, W) - Q(0, W)\} \mid D = 1]}{E\{h(W) \mid D = 1\}},
#'   \qquad h(W) = \eta\{s(W)\},}
#' where \eqn{D} indicates the internal study, \eqn{s(W) = P(D = 1 \mid W)} is the
#' selection score and \eqn{Q(a, W) = E(Y \mid A = a, W, D = 1)}. With
#' \eqn{\eta(s) = 1} this is the average treatment effect in the internal population
#' (ATE-I), with \eqn{\eta(s) = (1 - s)/s} in the external population (ATE-E) and with
#' \eqn{\eta(s) = 1 - s} in the overlap of the two (ATE-O). The outcome regression and
#' the propensity score are estimated in the internal study and the selection score in
#' the pooled data; the outcome regression and the selection score are then updated in
#' turn (Fang, 2026). A causal interpretation outside the internal study requires that
#' the conditional treatment effect given `W` is the same in both populations.
#'
#' The data are pooled, as in `tmle()`: `Y`, `A`, `W` and `D` have one entry per subject
#' in either sample. `Y` and `A` are ignored for external subjects (`D = 0`) and may be
#' `NA` there. Other arguments are as in [tTMLE_in()].
#'
#' @inheritParams tTMLE_in
#' @inheritSection tTMLE_in Outcomes
#' @inheritSection tTMLE_in Missing outcomes
#' @inheritSection tTMLE_in Bootstrap
#' @param Y Outcome, one entry per subject; used for internal subjects only.
#' @param A Binary treatment indicator, one entry per subject; used for internal
#'   subjects only.
#' @param W Covariates of all subjects in both samples.
#' @param D Sample indicator: 1 for the internal study and 0 for the external sample.
#' @param h The tilting function: `"ATE-I"`, `"ATE-E"` or `"ATE-O"`, or a function
#'   \eqn{\eta} of the selection score that returns non-negative weights.
#' @param Delta Indicator that the outcome of an internal subject is observed (1) or
#'   missing (0). Defaults to 1 wherever `Y` is not `NA`; ignored for external subjects.
#' @param Q Optional \eqn{N \times 2} matrix of outcome regression values
#'   \eqn{E(Y \mid A = 0, W, D = 1)} and \eqn{E(Y \mid A = 1, W, D = 1)} for every
#'   subject, including the external ones.
#' @param g1W Optional vector of propensity scores \eqn{P(A = 1 \mid W, D = 1)} for every
#'   subject, including the external ones.
#' @param gbound Bounds for the propensity score, as in [tTMLE_in()]; the default lower
#'   bound uses the number of observed outcomes in the internal study.
#' @param s1W Optional vector of selection scores \eqn{P(D = 1 \mid W)}.
#' @param sform Optional regression formula for the selection score, such as
#'   `"D ~ W1 + W2"`. Overrides `s.SL.library`.
#' @param sbound Bounds for the selection score, as for `gbound`; the default lower
#'   bound uses the pooled sample size.
#' @param pDelta1 Optional \eqn{N \times 2} matrix of
#'   \eqn{P(\Delta = 1 \mid A = 0, W, D = 1)} and \eqn{P(\Delta = 1 \mid A = 1, W, D = 1)}
#'   for every subject.
#' @param s.SL.library Prediction algorithms for super learner estimation of the
#'   selection score.
#' @param V.s Number of cross-validation folds for super learner estimation of the
#'   selection score.
#' @param s.discreteSL Logical; use the discrete super learner for the selection score.
#' @param B Number of bootstrap samples. Internal and external subjects are resampled
#'   separately. See the Bootstrap section of [tTMLE_in()].
#'
#' @return An object of class `"tTMLE"`, as described in [tTMLE_in()], with in addition
#'   `s`, the selection score (`s1W`, initial estimate; `s1W.star`, after targeting;
#'   `type`; `coef`), `sbound` and `m`, the number of external subjects.
#'
#' @references
#' Fang, Y. (2026). Targeted learning for tilted average treatment effects.
#' *Statistics in Biopharmaceutical Research*.
#'
#' @seealso [tTMLE_in()], [tTMLE_h()], [summary.tTMLE()].
#' @examples
#' set.seed(1)
#' n <- 400; m <- 600
#' W <- data.frame(W1 = c(rnorm(n, 0.4), rnorm(m, -0.4)), W2 = rnorm(n + m))
#' D <- rep(c(1, 0), c(n, m))
#' W1 <- W$W1[1:n]
#' A <- rbinom(n, 1, plogis(0.3 * W1))
#' Y <- rbinom(n, 1, plogis(-0.3 + (0.5 + 0.5 * W1) * A + 0.4 * W1))
#' # Y and A are not used for the external subjects
#' Y <- c(Y, rep(NA, m))
#' A <- c(A, rep(NA, m))
#'
#' fit <- tTMLE_ex(Y, A, W, D, h = "ATE-E", family = "binomial",
#'                 Qform = "Y ~ A * (W1 + W2)", gform = "A ~ W1 + W2",
#'                 sform = "D ~ W1 + W2")
#' fit
#' @export
tTMLE_ex <- function(Y, A, W, D, h = "ATE-I", h.dot = NULL, Delta = as.integer(!is.na(Y)),
                     Q = NULL, Qform = NULL, Qbounds = NULL,
                     Q.SL.library = c("SL.glm", "SL.gam", "SL.glmnet"), cvQinit = TRUE,
                     g1W = NULL, gform = NULL, gbound = NULL,
                     s1W = NULL, sform = NULL, sbound = NULL,
                     pDelta1 = NULL, g.Deltaform = NULL,
                     g.SL.library = c("SL.glm", "SL.gam", "SL.glmnet"),
                     s.SL.library = c("SL.glm", "SL.gam", "SL.glmnet"),
                     g.Delta.SL.library = c("SL.glm", "SL.gam", "SL.glmnet"),
                     family = "gaussian", alpha = 0.9995,
                     V.Q = 10, V.g = 10, V.s = 10, V.Delta = 10, verbose = FALSE,
                     Q.discreteSL = FALSE, g.discreteSL = FALSE, s.discreteSL = FALSE,
                     g.Delta.discreteSL = FALSE,
                     alpha.sig = 0.05, B = 1, B.refit = FALSE, max.iter = 50, tol = 1e-6) {
  run_tTMLE("external", as.list(environment()), match.call())
}

#' Tilted TMLE with a prespecified tilting function
#'
#' `tTMLE_h()` estimates the tilted average treatment effect
#' \deqn{\tau_h = \frac{E[h(W)\{Q(1, W) - Q(0, W)\}]}{E\{h(W)\}}}
#' for a known tilting function \eqn{h}, with a single targeting step (Fang and He,
#' 2026). Use it when \eqn{h} is fixed in advance, for example by the protocol: a
#' subgroup indicator, or weights that depend on age. With \eqn{h = 1} the estimate is
#' the average treatment effect of `tmle()`. When \eqn{h} depends on the propensity
#' score, as for the effect on the treated, use [tTMLE_in()]: the standard error of
#' `tTMLE_h()` treats \eqn{h} as known. Other arguments are as in [tTMLE_in()].
#'
#' @inheritParams tTMLE_in
#' @inheritSection tTMLE_in Outcomes
#' @inheritSection tTMLE_in Missing outcomes
#' @inheritSection tTMLE_in Bootstrap
#' @param h The tilting function: a numeric vector of non-negative weights
#'   \eqn{h(W_i)}, one per observation, or a function of the covariate data frame `W`
#'   that returns such a vector, such as `function(W) as.numeric(W$age >= 65)`.
#'
#' @return An object of class `"tTMLE"`, as described in [tTMLE_in()].
#'
#' @references
#' Fang, Y. and He, W. (2026). Targeted learning for externally controlled trials and
#' beyond. arXiv:2611.28421, <https://arxiv.org/abs/2611.28421>.
#'
#' @seealso [tTMLE_in()], [tTMLE_ex()], [summary.tTMLE()].
#' @examples
#' set.seed(1)
#' n <- 500
#' W <- data.frame(age = runif(n, 40, 80), W2 = rnorm(n))
#' A <- rbinom(n, 1, plogis(0.02 * (W$age - 60) + 0.3 * W$W2))
#' Y <- 10 + (1 + 0.05 * (W$age - 60)) * A + 0.1 * W$age + W$W2 + rnorm(n)
#'
#' # Average treatment effect in subjects aged 65 or over
#' tTMLE_h(Y, A, W, h = function(W) as.numeric(W$age >= 65),
#'         Qform = "Y ~ A * (age + W2)", gform = "A ~ age + W2")
#' @export
tTMLE_h <- function(Y, A, W, h, Delta = as.integer(!is.na(Y)),
                    Q = NULL, Qform = NULL, Qbounds = NULL,
                    Q.SL.library = c("SL.glm", "SL.gam", "SL.glmnet"), cvQinit = TRUE,
                    g1W = NULL, gform = NULL, gbound = NULL,
                    pDelta1 = NULL, g.Deltaform = NULL,
                    g.SL.library = c("SL.glm", "SL.gam", "SL.glmnet"),
                    g.Delta.SL.library = c("SL.glm", "SL.gam", "SL.glmnet"),
                    family = "gaussian", alpha = 0.9995,
                    V.Q = 10, V.g = 10, V.Delta = 10, verbose = FALSE,
                    Q.discreteSL = FALSE, g.discreteSL = FALSE, g.Delta.discreteSL = FALSE,
                    alpha.sig = 0.05, B = 1, B.refit = FALSE) {
  run_tTMLE("fixed", as.list(environment()), match.call())
}
