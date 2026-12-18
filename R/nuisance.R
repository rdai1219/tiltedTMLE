# Initial estimates of the nuisance functions: the outcome regression Q, the propensity
# score g, the selection score s (tTMLE_ex() only) and the missingness mechanism. As in
# tmle(), each one is supplied by the user, fit by glm() from a formula, or fit by super
# learner. Q is returned on the [0, 1] outcome scale as a matrix (Q(0, W), Q(1, W)).

fit_nuisance <- function(dat) {
  N <- length(dat$Ystar)
  study <- which(dat$D == 1)

  vmsg(dat$verbose, "Estimating the outcome regression")
  Q <- estimate_Q(dat)

  vmsg(dat$verbose, "Estimating the propensity score")
  g <- estimate_prob(data.frame(A = dat$A, dat$W, check.names = FALSE), dat$W, study,
                     dat$g1W, dat$gform, dat$g.SL.library, dat$V.g, dat$g.discreteSL)

  s <- NULL
  if (dat$setting == "external") {
    vmsg(dat$verbose, "Estimating the selection score")
    s <- estimate_prob(data.frame(D = dat$D, dat$W, check.names = FALSE), dat$W, seq_len(N),
                       dat$s1W, dat$sform, dat$s.SL.library, dat$V.s, dat$s.discreteSL)
  }

  if (!is.null(dat$pDelta1)) {
    pD <- list(p = dat$pDelta1, type = "user-supplied values", coef = NA)
  } else if (all(dat$Delta[study] == 1)) {
    pD <- list(p = matrix(1, N, 2), type = "No missing outcomes", coef = NA)
  } else {
    vmsg(dat$verbose, "Estimating the missingness mechanism")
    X <- data.frame(A = dat$A, dat$W, check.names = FALSE)
    newX <- rbind(data.frame(A = 0, dat$W, check.names = FALSE),
                  data.frame(A = 1, dat$W, check.names = FALSE))
    pD <- estimate_prob(data.frame(Delta = dat$Delta, X, check.names = FALSE), newX, study,
                        NULL, dat$g.Deltaform, dat$g.Delta.SL.library, dat$V.Delta,
                        dat$g.Delta.discreteSL)
    pD$p <- matrix(pD$p, N, 2)
  }
  colnames(pD$p) <- c("A0", "A1")

  list(Q = Q$Q, g1W = g$p, s1W = s$p, pDelta1 = pD$p,
       models = list(Q = Q[c("type", "coef")], g = g[c("type", "coef")],
                     s = s[c("type", "coef")], g.Delta = pD[c("type", "coef")]))
}

# Rows `id` of the initial estimates (for the bootstrap)
subset_nuisance <- function(nu, id) {
  nu$Q <- nu$Q[id, , drop = FALSE]
  nu$g1W <- nu$g1W[id]
  nu$pDelta1 <- nu$pDelta1[id, , drop = FALSE]
  if (!is.null(nu$s1W)) nu$s1W <- nu$s1W[id]
  nu
}

# ---- Outcome regression -----------------------------------------------------

# Fit on the observed outcomes of the study sample, predicted at A = 0 and A = 1 for
# every subject, and kept within [1 - alpha, alpha]. With cvQinit, each subject is
# predicted by fits that leave out its fold, as in tmle().
estimate_Q <- function(dat) {
  if (!is.null(dat$Q)) {
    return(list(Q = bound(dat$Q, dat$Qb), type = "user-supplied values", coef = NA))
  }
  N <- length(dat$Ystar)
  fit_rows <- which(dat$Delta == 1)
  d <- data.frame(Y = dat$Ystar, A = dat$A, dat$W, check.names = FALSE)
  newX <- rbind(data.frame(A = 0, dat$W, check.names = FALSE),
                data.frame(A = 1, dat$W, check.names = FALSE))
  folds <- if (dat$cvQinit) make_folds(N, dat$V.Q) else NULL
  family <- if (dat$family == "binomial") stats::binomial() else stats::gaussian()

  res <- NULL
  if (is.null(dat$Qform)) {
    res <- Q_superlearner(d, newX, fit_rows, folds, family, dat)
    if (is.null(res)) {
      warning("Super learner failed for the outcome regression; a main-terms regression ",
              "is used instead.", call. = FALSE)
    }
  }
  if (is.null(res)) {
    res <- Q_glm(if (is.null(dat$Qform)) Y ~ . else dat$Qform, d, newX, fit_rows, folds, family)
    res$type <- paste0(if (res$cv) "cv-", "glm, ",
                       if (is.null(dat$Qform)) "main terms model" else "user-supplied model")
  }
  res$Q <- bound(res$Q, dat$Qb)
  colnames(res$Q) <- c("Q0W", "Q1W")
  res
}

Q_glm <- function(form, d, newX, fit_rows, folds, family) {
  N <- nrow(d)
  fit <- function(rows) suppressWarnings(stats::glm(form, data = d[rows, , drop = FALSE], family = family))
  predict_at <- function(m, rows) {
    matrix(stats::predict(m, newdata = newX[c(rows, N + rows), , drop = FALSE], type = "response"),
           ncol = 2)
  }
  full_fit <- function() {
    m <- fit(fit_rows)
    list(Q = predict_at(m, seq_len(N)), coef = stats::coef(m), cv = FALSE)
  }
  if (is.null(folds)) return(full_fit())
  Q <- tryCatch({
    Q <- matrix(NA_real_, N, 2)
    for (v in seq_len(max(folds))) {
      test <- which(folds == v)
      if (length(test) > 0) Q[test, ] <- predict_at(fit(setdiff(fit_rows, test)), test)
    }
    Q
  }, error = function(e) NULL)
  if (is.null(Q)) {
    # for example, a factor level that is missing from a training fold
    warning("The cross-validated outcome regression failed; the fit on all observations ",
            "is used instead.", call. = FALSE)
    return(full_fit())
  }
  list(Q = Q, coef = NA, cv = TRUE)
}

# The full-data super learner gives the weights (or, with discreteSL, the selected
# algorithm). With cvQinit, the retained algorithms are refit without each fold and
# their fold predictions combined with these weights, as in tmle().
Q_superlearner <- function(d, newX, fit_rows, folds, family, dat) {
  N <- nrow(d)
  X <- d[, -1, drop = FALSE]
  lib <- usable_learners(dat$Q.SL.library)
  sl <- super_learner(d$Y[fit_rows], X[fit_rows, , drop = FALSE], newX, family, lib, dat$V.Q)
  if (is.null(sl)) return(NULL)
  if (dat$Q.discreteSL) {
    keep <- which.min(sl$cvRisk)
    w <- 1
    type <- paste("SuperLearner, discrete, selected", sl$libraryNames[keep])
  } else {
    keep <- which(sl$coef > 0)
    w <- sl$coef[keep]
    type <- "SuperLearner, ensemble"
  }
  if (is.null(folds)) {
    pred <- as.matrix(sl$library.predict[, keep, drop = FALSE]) %*% w
  } else {
    type <- paste0("cv-", type)
    algorithms <- expand_library(lib)[keep]
    pred <- rep(NA_real_, 2 * N)
    for (v in seq_len(max(folds))) {
      test <- which(folds == v)
      if (length(test) == 0) next
      train <- setdiff(fit_rows, test)
      rows <- c(test, N + test)
      sl_v <- super_learner(d$Y[train], X[train, , drop = FALSE], newX[rows, , drop = FALSE],
                            family, algorithms, dat$V.Q)
      if (is.null(sl_v)) return(NULL)
      pred[rows] <- as.matrix(sl_v$library.predict) %*% w
    }
  }
  if (anyNA(pred)) return(NULL)
  list(Q = matrix(pred, N, 2), type = type, coef = sl$coef)
}

# ---- Probabilities: propensity score, selection score, missingness ------------

# d holds the 0/1 response (first column) and the predictors; fit on `fit_rows`, predict
# at newX. As in tmle(), a failed super learner falls back to main-terms logistic
# regression.
estimate_prob <- function(d, newX, fit_rows, supplied, form, SL.library, V, discreteSL) {
  if (!is.null(supplied)) return(list(p = supplied, type = "user-supplied values", coef = NA))
  y <- d[[1]][fit_rows]
  if (length(unique(y)) == 1) {
    return(list(p = rep(y[1], nrow(newX)), type = "no variation in the response", coef = NA))
  }
  type <- "glm, user-supplied model"
  if (is.null(form)) {
    sl <- super_learner(y, d[fit_rows, -1, drop = FALSE], newX, stats::binomial(), SL.library, V)
    if (!is.null(sl)) {
      best <- which.min(sl$cvRisk)
      p <- if (discreteSL) sl$library.predict[, best] else sl$SL.predict
      type <- if (discreteSL) paste("SuperLearner, discrete, selected", sl$libraryNames[best])
              else "SuperLearner, ensemble"
      return(list(p = as.numeric(p), type = type, coef = sl$coef))
    }
    warning("Super learner failed for the model of ", names(d)[1], "; a main-terms logistic ",
            "regression is used instead.", call. = FALSE)
    form <- stats::as.formula(paste(names(d)[1], "~ ."))
    type <- "glm, main terms model"
  }
  m <- suppressWarnings(stats::glm(form, data = d[fit_rows, , drop = FALSE], family = stats::binomial()))
  list(p = as.numeric(stats::predict(m, newdata = newX, type = "response")), type = type,
       coef = stats::coef(m))
}

# ---- Super learner helpers --------------------------------------------------

# SuperLearner() with its learners looked up in its own namespace (user-written learners
# in the global environment are still found); NULL if it fails
super_learner <- function(Y, X, newX, family, SL.library, V) {
  tryCatch(suppressWarnings(SuperLearner::SuperLearner(
    Y = Y, X = X, newX = newX, family = family, SL.library = usable_learners(SL.library),
    cvControl = list(V = as.integer(V)), control = list(saveFitLibrary = FALSE),
    env = asNamespace("SuperLearner"))),
    error = function(e) NULL)
}

# Packages needed by common learners
LEARNER_PACKAGES <- c(SL.gam = "gam", SL.glmnet = "glmnet", SL.ranger = "ranger",
                      SL.xgboost = "xgboost", SL.earth = "earth", SL.randomForest = "randomForest",
                      SL.nnet = "nnet", SL.ksvm = "kernlab", SL.svm = "e1071", SL.gbm = "gbm",
                      SL.bartMachine = "bartMachine", SL.polymars = "polspline")

# Learners whose package is not installed are left out, with a message
usable_learners <- function(lib) {
  if (!is.character(lib)) return(lib)
  pkg <- unname(LEARNER_PACKAGES[lib])
  ok <- vapply(pkg, function(p) is.na(p) || requireNamespace(p, quietly = TRUE), logical(1))
  if (!all(ok)) {
    message("Learners left out because their package is not installed: ",
            paste(lib[!ok], collapse = ", "))
  }
  if (any(ok)) lib[ok] else "SL.glm"
}

# The algorithms of a library as c(learner, screen) pairs, in the order of SuperLearner()
expand_library <- function(lib) {
  if (is.character(lib)) return(lapply(lib, function(l) c(l, "All")))
  unlist(lapply(lib, function(x) {
    if (length(x) == 1) list(c(x, "All")) else lapply(x[-1], function(s) c(x[1], s))
  }), recursive = FALSE)
}

# V folds of (nearly) equal size, assigned as in tmle()
make_folds <- function(n, V) {
  folds <- integer(n)
  folds[sample.int(n)] <- rep_len(seq_len(V), n)
  folds
}

vmsg <- function(verbose, ...) if (verbose) message(...)
