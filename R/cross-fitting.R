# Cross-fitting (Zheng and van der Laan, 2011; Chernozhukov et al., 2018). With
# cv_folds = V > 1, each nuisance model is fit on V - 1 folds and predicts the
# held-out fold, so that flexible learners cannot overfit the data used for the
# targeting step and the EIF-based standard error. Folds are stratified by
# treatment and, in the external setting, by internal/external membership.

# cv_folds = 1 means no cross-fitting
check_cv_folds <- function(cv_folds, n) {
  if (length(cv_folds) != 1 || !is.numeric(cv_folds) || is.na(cv_folds) ||
      cv_folds != round(cv_folds) || cv_folds < 1 || cv_folds > n) {
    stop("`cv_folds` must be a whole number between 1 (no cross-fitting) and the ",
         "number of rows.", call. = FALSE)
  }
  invisible(TRUE)
}

# Assign rows to V folds, balanced within each level of `strata`
make_folds <- function(strata, V) {
  folds <- integer(length(strata))
  for (s in unique(strata)) {
    rows <- which(strata == s)
    folds[rows] <- sample(rep_len(seq_len(V), length(rows)))
  }
  folds
}

# For each fold, fit_fun(train) fits on the other folds and pred_fun(fit, test)
# predicts the held-out rows. Returns the stacked predictions and the fits.
cross_predict <- function(folds, fit_fun, pred_fun) {
  V <- max(folds)
  fits <- vector("list", V)
  pred <- NULL
  for (v in seq_len(V)) {
    test <- which(folds == v)
    train <- which(folds != v)
    fits[[v]] <- fit_fun(train)
    p <- as.matrix(pred_fun(fits[[v]], test))
    if (is.null(pred)) pred <- matrix(NA_real_, length(folds), ncol(p))
    pred[test, ] <- p
  }
  list(pred = pred, fits = fits)
}

# Cross-fitted Q, g and pi for the fixed-h and internally tilted estimators;
# each `fit` element holds the V per-fold models
crossfit_nuisance_internal <- function(Y, A, W, folds,
                                       Q_method, Qform, Q_SL.library, Q_args,
                                       g_method, gform, g_SL.library, gbounds, g_args,
                                       pi_method, piform, pi_SL.library, pibounds, pi_args) {
  # Outcome regression, fit on the observed outcomes of the training folds
  Qcv <- cross_predict(folds,
    fit_fun = function(tr) {
      fit_Q_observed(Y[tr], A[tr], W[tr, , drop = FALSE], method = Q_method, Qform = Qform,
                     SL.library = Q_SL.library, Q_args = Q_args)$fit
    },
    pred_fun = function(fit, te) {
      cbind(predict_Qhat(fit, 1, W[te, , drop = FALSE]), predict_Qhat(fit, 0, W[te, , drop = FALSE]))
    })
  Q1W <- Qcv$pred[, 1]
  Q0W <- Qcv$pred[, 2]
  Qfit <- list(QAW = A * Q1W + (1 - A) * Q0W, Q1W = Q1W, Q0W = Q0W,
               fit = Qcv$fits, method = Q_method)

  # Treatment propensity score g
  gcv <- cross_predict(folds,
    fit_fun = function(tr) {
      do.call(fit_g, c(list(A[tr], W[tr, , drop = FALSE], method = g_method, gform = gform,
                            SL.library = g_SL.library, gbounds = gbounds), g_args))$fit
    },
    pred_fun = function(fit, te) predict_ghat(fit, W[te, , drop = FALSE]))
  g1W <- clamp_bounds(gcv$pred[, 1], gbounds)
  gfit <- list(g1W = g1W, g0W = 1 - g1W, fit = gcv$fits, method = g_method)

  # Missingness propensity, only if some outcomes are missing
  pifit <- NULL
  if (anyNA(Y)) {
    Delta <- as.integer(!is.na(Y))
    picv <- cross_predict(folds,
      fit_fun = function(tr) {
        do.call(fit_pi, c(list(Delta[tr], A[tr], W[tr, , drop = FALSE], method = pi_method,
                               piform = piform, SL.library = pi_SL.library,
                               pibounds = pibounds), pi_args))$fit
      },
      pred_fun = function(fit, te) {
        cbind(predict_Qhat(fit, 1, W[te, , drop = FALSE], Qbounds = c(0, 1)),
              predict_Qhat(fit, 0, W[te, , drop = FALSE], Qbounds = c(0, 1)))
      })
    pi1W <- clamp_bounds(picv$pred[, 1], pibounds)
    pi0W <- clamp_bounds(picv$pred[, 2], pibounds)
    pifit <- list(pi1W = pi1W, pi0W = pi0W, piAW = A * pi1W + (1 - A) * pi0W,
                  fit = picv$fits, method = pi_method)
  }

  list(Qfit = Qfit, gfit = gfit, pifit = pifit)
}

# Cross-fitted Q, g, s and pi for the externally tilted estimator. Folds cover
# the pooled rows; Q, g and pi are fit on the internal training rows and s on all
# training rows.
crossfit_nuisance_external <- function(Y, A, D, Ws, Wg, folds,
                                       Q_method, Qform, Q_SL.library, Q_args,
                                       g_method, gform, g_SL.library, gbounds, g_args,
                                       s_method, sform, s_SL.library, sbounds, s_args,
                                       pi_method, piform, pi_SL.library, pibounds, pi_args) {
  idx1 <- which(D == 1)
  Wg_all <- Ws[, names(Wg), drop = FALSE]
  # Positions of the internal rows of `rows` within Y, A and Wg
  internal_pos <- function(rows) match(intersect(rows, idx1), idx1)

  # Outcome regression, fit on internal training rows with an observed outcome
  Qcv <- cross_predict(folds,
    fit_fun = function(tr) {
      p <- internal_pos(tr)
      fit_Q_observed(Y[p], A[p], Ws[idx1[p], , drop = FALSE], method = Q_method, Qform = Qform,
                     SL.library = Q_SL.library, Q_args = Q_args)$fit
    },
    pred_fun = function(fit, te) {
      cbind(predict_Qhat(fit, 1, Ws[te, , drop = FALSE]), predict_Qhat(fit, 0, Ws[te, , drop = FALSE]))
    })
  Q1W <- Qcv$pred[, 1]
  Q0W <- Qcv$pred[, 2]
  Qfit <- list(QAW = A * Q1W[idx1] + (1 - A) * Q0W[idx1], Q1W = Q1W, Q0W = Q0W,
               fit = Qcv$fits, method = Q_method)

  # Treatment propensity, fit on internal training rows
  gcv <- cross_predict(folds,
    fit_fun = function(tr) {
      p <- internal_pos(tr)
      do.call(fit_g, c(list(A[p], Wg[p, , drop = FALSE], method = g_method, gform = gform,
                            SL.library = g_SL.library, gbounds = gbounds), g_args))$fit
    },
    pred_fun = function(fit, te) predict_ghat(fit, Wg_all[te, , drop = FALSE]))
  g1W_all <- clamp_bounds(gcv$pred[, 1], gbounds)
  gfit <- list(g1W = g1W_all[idx1], g0W = 1 - g1W_all[idx1], fit = gcv$fits, method = g_method)

  # Selection propensity, fit on all training rows
  scv <- cross_predict(folds,
    fit_fun = function(tr) {
      do.call(fit_g, c(list(D[tr], Ws[tr, , drop = FALSE], method = s_method, gform = sform,
                            SL.library = s_SL.library, gbounds = sbounds), s_args))$fit
    },
    pred_fun = function(fit, te) predict_ghat(fit, Ws[te, , drop = FALSE]))
  s1W <- clamp_bounds(scv$pred[, 1], sbounds)
  sfit <- list(g1W = s1W, g0W = 1 - s1W, fit = scv$fits, method = s_method)

  # Missingness propensity, fit on internal training rows
  pifit <- NULL
  if (anyNA(Y)) {
    Delta <- as.integer(!is.na(Y))
    picv <- cross_predict(folds,
      fit_fun = function(tr) {
        p <- internal_pos(tr)
        do.call(fit_pi, c(list(Delta[p], A[p], Ws[idx1[p], , drop = FALSE], method = pi_method,
                               piform = piform, SL.library = pi_SL.library,
                               pibounds = pibounds), pi_args))$fit
      },
      pred_fun = function(fit, te) {
        cbind(predict_Qhat(fit, 1, Ws[te, , drop = FALSE], Qbounds = c(0, 1)),
              predict_Qhat(fit, 0, Ws[te, , drop = FALSE], Qbounds = c(0, 1)))
      })
    pi1W_all <- clamp_bounds(picv$pred[, 1], pibounds)
    pi0W_all <- clamp_bounds(picv$pred[, 2], pibounds)
    pifit <- list(pi1W = pi1W_all[idx1], pi0W = pi0W_all[idx1],
                  piAW = A * pi1W_all[idx1] + (1 - A) * pi0W_all[idx1],
                  pi1W_all = pi1W_all, pi0W_all = pi0W_all,
                  fit = picv$fits, method = pi_method)
  }

  list(Qfit = Qfit, gfit = gfit, sfit = sfit, pifit = pifit, g1W_all = g1W_all)
}
