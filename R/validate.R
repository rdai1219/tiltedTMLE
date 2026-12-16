# Input checks for the raw-data entry points, with specific error messages

# x must be a 0/1 vector with no NA.
check_binary <- function(x, name) {
  if (anyNA(x) || !all(x %in% c(0, 1))) {
    stop("`", name, "` must be a 0/1 vector with no missing values.", call. = FALSE)
  }
  invisible(TRUE)
}

# Y may be binary or continuous; NA marks a missing outcome when allowed.
# Its range is checked against Ybounds in outcome_bounds().
check_outcome <- function(Y, allow_missing = FALSE) {
  ok <- (is.numeric(Y) || is.logical(Y)) && all(is.finite(Y[!is.na(Y)])) &&
    (allow_missing || !anyNA(Y))
  if (!ok) {
    stop("`Y` must be a numeric vector (0/1 or continuous) of finite values",
         if (allow_missing) " (NA marks a missing outcome)." else " with no missing values.",
         call. = FALSE)
  }
  invisible(TRUE)
}

# Bounds must satisfy 0 <= lo < hi <= 1.
check_bounds <- function(b, name) {
  if (length(b) != 2 || anyNA(b) || b[1] < 0 || b[2] > 1 || b[1] >= b[2]) {
    stop("`", name, "` must be a length-2 vector with 0 <= lower < upper <= 1.",
         call. = FALSE)
  }
  invisible(TRUE)
}

# Checks for the fixed-h and internally tilted estimators
check_inputs <- function(Y, A, W, gbounds, allow_missing_Y = FALSE) {
  W <- as.data.frame(W)
  if (length(Y) != length(A) || length(Y) != nrow(W)) {
    stop("`Y`, `A` and `W` must have the same number of rows (got ",
         length(Y), ", ", length(A), ", ", nrow(W), ").", call. = FALSE)
  }
  check_binary(A, "A")
  check_outcome(Y, allow_missing_Y)
  for (a in 0:1) {
    if (!any(!is.na(Y) & A == a)) {
      stop("No observed outcomes in treatment arm A = ", a, ".", call. = FALSE)
    }
  }
  if (anyNA(W)) stop("`W` must not contain missing values. Fill them in first with add_missing_indicators().", call. = FALSE)
  check_bounds(gbounds, "gbounds")
  invisible(TRUE)
}

# Checks for the externally tilted estimator; Y and A are internal-only,
# D and Ws are pooled
check_inputs_external <- function(Y, A, D, Ws, Wg, gbounds, sbounds, allow_missing_Y = FALSE) {
  check_binary(A, "A")
  check_binary(D, "D")
  Ws <- as.data.frame(Ws)
  n <- sum(D == 1)
  if (length(Y) != n || length(A) != n) {
    stop("`Y` and `A` must be internal-only: length sum(D == 1) = ", n,
         " (got ", length(Y), " and ", length(A), ").", call. = FALSE)
  }
  check_outcome(Y, allow_missing_Y)
  for (a in 0:1) {
    if (!any(!is.na(Y) & A == a)) {
      stop("No observed outcomes in treatment arm A = ", a, ".", call. = FALSE)
    }
  }
  if (nrow(Ws) != length(D)) {
    stop("`Ws` must have one row per entry of `D` (got ", nrow(Ws),
         " rows, length(D) = ", length(D), ").", call. = FALSE)
  }
  if (anyNA(Ws)) stop("`Ws` must not contain missing values. Fill them in first with add_missing_indicators().", call. = FALSE)
  if (!is.null(Wg)) {
    Wg <- as.data.frame(Wg)
    if (nrow(Wg) != n) {
      stop("`Wg` must be internal-only: ", n, " rows (got ", nrow(Wg), ").", call. = FALSE)
    }
    if (!all(names(Wg) %in% names(Ws))) {
      stop("All column names of `Wg` must also be columns of `Ws`.", call. = FALSE)
    }
    if (anyNA(Wg)) stop("`Wg` must not contain missing values. Fill them in first with add_missing_indicators().", call. = FALSE)
  }
  check_bounds(gbounds, "gbounds")
  check_bounds(sbounds, "sbounds")
  invisible(TRUE)
}
