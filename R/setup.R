# Input checks and data preparation for tTMLE_in(), tTMLE_ex() and tTMLE_h().
# prepare_data() turns the arguments into one object `dat`: the data, one element or row
# per subject, and the settings. Everything later works from `dat`.

prepare_data <- function(setting, a) {
  family <- check_family(a$family)
  check_settings(a, setting)
  W <- as_covariates(a$W)
  N <- nrow(W)
  external <- setting == "external"
  D <- if (external) check_D(to_number(a$D), N) else rep(1L, N)
  Y <- if (is.logical(a$Y)) as.numeric(a$Y) else a$Y
  A <- to_number(a$A)
  Delta <- to_number(a$Delta)
  if (length(Y) != N || length(A) != N || length(Delta) != N) {
    stop(if (external) "`Y`, `A`, `W`, `D` and `Delta` must have one entry (row) per subject in the pooled data."
         else "`Y`, `A`, `W` and `Delta` must have one entry (row) per subject.", call. = FALSE)
  }

  # Treatment, outcome and missingness are used in the study sample (D = 1) only
  study <- D == 1
  check_binary(A[study], if (external) "A (internal subjects)" else "A")
  check_binary(Delta[study], if (external) "Delta (internal subjects)" else "Delta")
  A <- ifelse(study, A, 0L)
  Delta <- ifelse(study, Delta, 0L)
  obs <- which(Delta == 1)
  y <- Y[obs]
  if (!(is.numeric(y) || is.logical(y)) || !all(is.finite(y))) {
    stop("`Y` must be numeric and observed (not NA) wherever `Delta` = 1.", call. = FALSE)
  }
  for (arm in 0:1) {
    if (!any(A[obs] == arm)) stop("No observed outcomes in treatment arm A = ", arm, ".", call. = FALSE)
  }

  # Outcome on the [0, 1] scale, as in tmle(); 0 is a placeholder for missing outcomes
  scale <- outcome_scale(y, family, a$Qbounds)
  Ystar <- numeric(N)
  Ystar[obs] <- (bound(y, scale$Qbounds) - scale$ab[1]) / diff(scale$ab)

  dat <- list(
    setting = setting, Ystar = Ystar, A = A, W = W, D = D, Delta = Delta,
    family = family, Qbounds = scale$Qbounds, ab = scale$ab, Qb = c(1 - a$alpha, a$alpha),
    gbound = resolve_bound(a$gbound, length(obs), "gbound"),
    Q = supplied_Q(a$Q, N, scale),
    g1W = supplied_prob(a$g1W, N, 1, "g1W"),
    pDelta1 = supplied_prob(a$pDelta1, N, 2, "pDelta1"),
    Qform = model_formula(a$Qform, "Y", c("A", names(W)), "Qform"),
    gform = model_formula(a$gform, "A", names(W), "gform"),
    g.Deltaform = model_formula(a$g.Deltaform, "Delta", c("A", names(W)), "g.Deltaform"),
    Q.SL.library = a$Q.SL.library, g.SL.library = a$g.SL.library,
    g.Delta.SL.library = a$g.Delta.SL.library,
    Q.discreteSL = isTRUE(a$Q.discreteSL), g.discreteSL = isTRUE(a$g.discreteSL),
    g.Delta.discreteSL = isTRUE(a$g.Delta.discreteSL),
    cvQinit = isTRUE(a$cvQinit), V.Q = a$V.Q, V.g = a$V.g, V.Delta = a$V.Delta,
    alpha.sig = a$alpha.sig, B = a$B, B.refit = isTRUE(a$B.refit),
    max.iter = a$max.iter, tol = a$tol, verbose = isTRUE(a$verbose))

  if (setting == "fixed") {
    dat$h <- resolve_h(a$h, W)
  } else {
    dat$tilt <- resolve_tilt(a$h, a$h.dot, setting)
  }
  if (external) {
    dat$sbound <- resolve_bound(a$sbound, N, "sbound")
    dat$s1W <- supplied_prob(a$s1W, N, 1, "s1W")
    dat$sform <- model_formula(a$sform, "D", names(W), "sform")
    dat$s.SL.library <- a$s.SL.library
    dat$s.discreteSL <- isTRUE(a$s.discreteSL)
    dat$V.s <- a$V.s
  }
  dat
}

# Variables of `dat` with one element (or row) per subject; a bootstrap sample takes
# these rows
ROW_FIELDS <- c("Ystar", "A", "W", "D", "Delta", "h", "Q", "g1W", "s1W", "pDelta1")

subset_rows <- function(dat, id) {
  for (f in intersect(ROW_FIELDS, names(dat))) {
    x <- dat[[f]]
    dat[[f]] <- if (is.matrix(x) || is.data.frame(x)) x[id, , drop = FALSE] else x[id]
  }
  dat$verbose <- FALSE
  dat
}

# ---- Checks -----------------------------------------------------------------

check_family <- function(family) {
  if (is.function(family)) family <- family()
  if (inherits(family, "family")) family <- family$family
  if (!is.character(family) || length(family) != 1 || !family %in% c("gaussian", "binomial")) {
    stop("`family` must be \"gaussian\" or \"binomial\".", call. = FALSE)
  }
  family
}

check_settings <- function(a, setting) {
  is_count <- function(x, lo) is.numeric(x) && length(x) == 1 && !is.na(x) && x == round(x) && x >= lo
  folds <- c("V.Q", "V.g", "V.Delta", if (setting == "external") "V.s")
  for (v in folds) {
    if (!is_count(a[[v]], 2)) stop("`", v, "` must be a whole number of at least 2.", call. = FALSE)
  }
  if (!is_count(a$B, 1)) stop("`B` must be a whole number of at least 1.", call. = FALSE)
  if (setting != "fixed") {
    if (!is_count(a$max.iter, 1)) stop("`max.iter` must be a whole number of at least 1.", call. = FALSE)
    if (!is.numeric(a$tol) || length(a$tol) != 1 || is.na(a$tol) || a$tol <= 0) {
      stop("`tol` must be a positive number.", call. = FALSE)
    }
  }
  if (!is.numeric(a$alpha) || length(a$alpha) != 1 || is.na(a$alpha) || a$alpha <= 0.5 || a$alpha >= 1) {
    stop("`alpha` must be a number between 0.5 and 1.", call. = FALSE)
  }
  if (!is.numeric(a$alpha.sig) || length(a$alpha.sig) != 1 || is.na(a$alpha.sig) ||
      a$alpha.sig <= 0 || a$alpha.sig >= 1) {
    stop("`alpha.sig` must be a number between 0 and 1.", call. = FALSE)
  }
  invisible(TRUE)
}

# Factors such as factor(c(0, 1)) and logicals become numbers
to_number <- function(x) {
  if (is.factor(x)) x <- as.character(x)
  suppressWarnings(as.numeric(x))
}

check_binary <- function(x, name) {
  if (anyNA(x) || !all(x %in% c(0, 1))) {
    stop("`", name, "` must be 0 or 1, with no missing values.", call. = FALSE)
  }
  invisible(TRUE)
}

check_D <- function(D, N) {
  if (length(D) != N) {
    stop("`D` must have one entry per subject (row of `W`).", call. = FALSE)
  }
  check_binary(D, "D")
  if (!all(c(0, 1) %in% D)) {
    stop("`D` must contain internal (1) and external (0) subjects.", call. = FALSE)
  }
  as.integer(D)
}

# Covariates as a data frame. As in tmle(), unnamed columns are named W1, W2, ... (W for a
# single column); character columns become factors.
as_covariates <- function(W) {
  nm <- colnames(W)
  W <- as.data.frame(W)
  if (is.null(nm)) names(W) <- if (ncol(W) == 1) "W" else paste0("W", seq_len(ncol(W)))
  W[] <- lapply(W, function(x) if (is.character(x)) factor(x) else x)
  if (ncol(W) == 0 || nrow(W) == 0) stop("`W` must contain at least one covariate.", call. = FALSE)
  if (anyNA(W)) {
    stop("`W` must not contain missing values; see add_missing_indicators().", call. = FALSE)
  }
  reserved <- intersect(names(W), c("Y", "A", "D", "Delta"))
  if (length(reserved) > 0) {
    stop("Covariates must not be named Y, A, D or Delta (found: ",
         paste(reserved, collapse = ", "), ").", call. = FALSE)
  }
  if (anyDuplicated(names(W))) stop("Covariate names must be unique.", call. = FALSE)
  W
}

# A regression formula for glm(), checked against the variables it may use
model_formula <- function(f, response, allowed, name) {
  if (is.null(f)) return(NULL)
  f <- tryCatch(stats::as.formula(f), error = function(e) NULL)
  if (is.null(f) || length(f) != 3) {
    stop("`", name, "` must be a two-sided regression formula, such as \"", response,
         " ~ ...\".", call. = FALSE)
  }
  if (!identical(all.vars(f[[2]]), response)) {
    stop("The response in `", name, "` must be ", response, ".", call. = FALSE)
  }
  unknown <- setdiff(all.vars(f[[3]]), c(allowed, "."))
  if (length(unknown) > 0) {
    stop("`", name, "` uses unknown variable(s): ", paste(unknown, collapse = ", "), ".",
         call. = FALSE)
  }
  f
}

# ---- Outcome scale ----------------------------------------------------------

# Bounds and rescaling of the outcome, as in tmle(). The observed outcomes y are
# truncated to Qbounds and mapped to [0, 1] by their range ab.
outcome_scale <- function(y, family, Qbounds) {
  if (family == "binomial") {
    if (any(y < 0 | y > 1)) {
      stop("With family = \"binomial\" the outcome must lie in [0, 1].", call. = FALSE)
    }
    Qbounds <- c(0, 1)
  } else if (is.null(Qbounds)) {
    Qbounds <- range(y) + 0.01 * c(-abs(min(y)), abs(max(y)))
  } else {
    if (!is.numeric(Qbounds) || length(Qbounds) != 2 || !all(is.finite(Qbounds)) ||
        Qbounds[1] == Qbounds[2]) {
      stop("`Qbounds` must be a vector c(lower, upper) of two different numbers.", call. = FALSE)
    }
    Qbounds <- sort(Qbounds)
  }
  ab <- range(bound(y, Qbounds))
  if (ab[1] == ab[2]) {
    stop("The observed outcome is constant, so there is no effect to estimate.", call. = FALSE)
  }
  list(Qbounds = Qbounds, ab = ab)
}

bound <- function(x, b) pmin(pmax(x, b[1]), b[2])

# A lower bound l gives c(l, 1 - l); NULL gives l = 5 / sqrt(n) / log(n), as in tmle()
resolve_bound <- function(b, n, name) {
  default <- is.null(b)
  if (default) b <- 5 / sqrt(n) / log(n)
  if (!is.numeric(b) || !length(b) %in% 1:2 || anyNA(b)) {
    stop("`", name, "` must be a lower bound or a vector c(lower, upper).", call. = FALSE)
  }
  if (length(b) == 1) b <- c(b, 1 - b)
  b <- sort(b)
  if (b[1] < 0 || b[2] > 1 || b[1] >= b[2]) {
    stop("`", name, "` must give bounds with 0 <= lower < upper <= 1", if (default)
         " (the default is too wide for so few observations; supply it)", ".", call. = FALSE)
  }
  b
}

# ---- Supplied nuisance values -----------------------------------------------

# Initial outcome regression supplied on the outcome scale, mapped to [0, 1]
supplied_Q <- function(Q, N, scale) {
  if (is.null(Q)) return(NULL)
  Q <- as.matrix(Q)
  if (!is.numeric(Q) || nrow(Q) != N || ncol(Q) != 2 || !all(is.finite(Q))) {
    stop("`Q` must be a numeric matrix with one row per subject and two columns, ",
         "E(Y | A = 0, W) and E(Y | A = 1, W).", call. = FALSE)
  }
  (bound(Q, scale$Qbounds) - scale$ab[1]) / diff(scale$ab)
}

supplied_prob <- function(p, N, cols, name) {
  if (is.null(p)) return(NULL)
  p <- if (cols == 1) as.numeric(p) else as.matrix(p)
  ok <- is.numeric(p) && NROW(p) == N && NCOL(p) == cols && !anyNA(p) && all(p >= 0 & p <= 1)
  if (!ok) {
    stop("`", name, "` must contain probabilities, with ",
         if (cols == 1) "one value" else "one row of two values", " per subject.", call. = FALSE)
  }
  p
}

# ---- Tilting functions ------------------------------------------------------

# Named estimands: eta as a function of the propensity score g (internal) or of the
# selection score s (external), and its derivative
TILTS <- list(
  internal = list(
    ATE = list(eta = function(p) rep(1, length(p)), eta.dot = function(p) rep(0, length(p))),
    ATT = list(eta = function(p) p, eta.dot = function(p) rep(1, length(p))),
    ATC = list(eta = function(p) 1 - p, eta.dot = function(p) rep(-1, length(p))),
    ATO = list(eta = function(p) p * (1 - p), eta.dot = function(p) 1 - 2 * p)),
  external = list(
    "ATE-I" = list(eta = function(p) rep(1, length(p)), eta.dot = function(p) rep(0, length(p))),
    "ATE-E" = list(eta = function(p) (1 - p) / p, eta.dot = function(p) -1 / p^2),
    "ATE-O" = list(eta = function(p) 1 - p, eta.dot = function(p) rep(-1, length(p)))))

resolve_tilt <- function(h, h.dot, setting) {
  presets <- TILTS[[setting]]
  if (is.character(h) && length(h) == 1 && toupper(h) %in% names(presets)) {
    return(c(presets[[toupper(h)]], name = toupper(h)))
  }
  if (is.numeric(h)) {
    stop("A vector of weights is a prespecified tilting function: use tTMLE_h().", call. = FALSE)
  }
  score <- if (setting == "internal") "propensity score" else "selection score"
  if (!is.function(h)) {
    stop("`h` must be one of ", paste0("\"", names(presets), "\"", collapse = ", "),
         ", or a function of the ", score, ".", call. = FALSE)
  }
  eta <- vectorised(h)
  eta.dot <- if (is.null(h.dot)) numeric_derivative(eta) else vectorised(h.dot)
  grid <- seq(0.01, 0.99, by = 0.01)
  e <- suppressWarnings(eta(grid))
  d <- suppressWarnings(eta.dot(grid))
  if (length(e) != length(grid) || !all(is.finite(e)) || any(e < 0) || all(e == 0)) {
    stop("`h` must return finite, non-negative weights, not all zero, for a ", score,
         " in (0, 1).", call. = FALSE)
  }
  if (length(d) != length(grid) || !all(is.finite(d))) {
    stop("The derivative of `h` is not finite for a ", score, " in (0, 1); supply `h.dot`.",
         call. = FALSE)
  }
  list(eta = eta, eta.dot = eta.dot, name = "user-defined")
}

# A function that returns one value per element of its argument
vectorised <- function(f) {
  force(f)
  function(p) {
    v <- f(p)
    if (length(v) == 1) rep(v, length(p)) else v
  }
}

numeric_derivative <- function(f) {
  force(f)
  function(p) {
    lo <- pmax(p - 1e-6, 1e-12)
    hi <- pmin(p + 1e-6, 1 - 1e-12)
    (f(hi) - f(lo)) / (hi - lo)
  }
}

# Prespecified tilting weights: a vector, or a function of the covariates
resolve_h <- function(h, W) {
  if (is.character(h)) {
    stop("tTMLE_h() needs prespecified weights. For a named estimand such as \"", h[1],
         "\", use tTMLE_in() or tTMLE_ex().", call. = FALSE)
  }
  if (is.function(h)) h <- h(W)
  if (is.logical(h)) h <- as.numeric(h)
  if (!is.numeric(h) || length(h) != nrow(W) || !all(is.finite(h)) || any(h < 0) || sum(h) <= 0) {
    stop("`h` must give one finite, non-negative weight per subject, with a positive sum.",
         call. = FALSE)
  }
  as.numeric(h)
}
