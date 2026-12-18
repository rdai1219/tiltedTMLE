# The common path of tTMLE_in(), tTMLE_ex() and tTMLE_h():
#   prepare_data() -> fit_nuisance() -> target() -> new_tTMLE() [-> bootstrap()]

run_tTMLE <- function(setting, args, call) {
  required <- c("Y", "A", "W", switch(setting, external = "D", fixed = "h"))
  absent <- setdiff(required, names(call))
  if (length(absent) > 0) {
    stop("Missing required argument", if (length(absent) > 1) "s", ": ",
         paste0("`", absent, "`", collapse = ", "), ".", call. = FALSE)
  }
  dat <- prepare_data(setting, args)
  nu <- fit_nuisance(dat)
  vmsg(dat$verbose, "Targeting")
  res <- target(dat, nu)
  if (!is.finite(res$psi) || !all(is.finite(res$IC))) {
    stop("The estimate is not finite. Check the tilting function near 0 and 1, or use ",
         "narrower bounds (`gbound`, `sbound`).", call. = FALSE)
  }
  out <- new_tTMLE(dat, nu, res, call)
  if (dat$B > 1) {
    vmsg(dat$verbose, "Bootstrapping (B = ", dat$B, ")")
    out <- add_bootstrap(out, bootstrap(dat, nu), dat$B.refit)
  }
  out
}

# Estimates on B bootstrap samples, on the outcome scale; NA where a sample fails. The
# initial estimates are held fixed (refit = FALSE, the targeted bootstrap of tmle()) or
# refit on each sample. External and internal subjects are resampled separately.
bootstrap <- function(dat, nu) {
  strata <- split(seq_along(dat$D), dat$D)
  psi <- vapply(seq_len(dat$B), function(b) {
    id <- unlist(lapply(strata, function(i) i[sample.int(length(i), replace = TRUE)]),
                 use.names = FALSE)
    db <- subset_rows(dat, id)
    tryCatch(suppressWarnings(suppressMessages(
      if (dat$B.refit) target(db, fit_nuisance(db))$psi else target(db, subset_nuisance(nu, id))$psi)),
      error = function(e) NA_real_)
  }, numeric(1))
  psi * diff(dat$ab)
}

# A "tTMLE" object: estimates and influence curve mapped back to the outcome scale
new_tTMLE <- function(dat, nu, res, call) {
  k <- diff(dat$ab)
  psi <- k * res$psi
  IC <- k * res$IC
  var.psi <- stats::var(IC) / length(IC)
  CI <- psi + c(-1, 1) * stats::qnorm(1 - dat$alpha.sig / 2) * sqrt(var.psi)
  if (dat$family == "binomial") CI <- bound(CI, c(-1, 1))
  to_outcome_scale <- function(Q) dat$ab[1] + k * Q

  out <- list(
    estimates = list(psi = psi, var.psi = var.psi, CI = CI,
                     pvalue = 2 * stats::pnorm(-abs(psi) / sqrt(var.psi))),
    estimand = switch(dat$setting, fixed = "prespecified h", dat$tilt$name),
    setting = dat$setting,
    benchmarks = k * res$benchmarks,
    Qinit = c(list(Q = to_outcome_scale(nu$Q)), nu$models$Q),
    Qstar = to_outcome_scale(res$Q),
    g = c(list(g1W = nu$g1W), if (!is.null(res$g1W)) list(g1W.star = res$g1W), nu$models$g),
    g.Delta = c(list(pDelta1 = nu$pDelta1), nu$models$g.Delta),
    h = res$weights,
    IC = IC,
    iter = res$iter,
    converged = res$converged,
    gbound = dat$gbound,
    Qbounds = dat$Qbounds,
    family = dat$family,
    alpha.sig = dat$alpha.sig,
    n = sum(dat$D == 1),
    call = call)
  if (dat$setting == "external") {
    out$s <- c(list(s1W = nu$s1W, s1W.star = res$s1W), nu$models$s)
    out$sbound <- dat$sbound
    out$m <- sum(dat$D == 0)
  }
  class(out) <- "tTMLE"
  out
}

add_bootstrap <- function(out, psi, refit) {
  ok <- is.finite(psi)
  if (sum(ok) < 2) {
    warning("Fewer than two bootstrap samples gave an estimate; no bootstrap results.",
            call. = FALSE)
    return(out)
  }
  a <- out$alpha.sig
  out$estimates$bs.var <- stats::var(psi[ok])
  out$estimates$bs.CI.twosided <- unname(stats::quantile(psi[ok], c(a / 2, 1 - a / 2)))
  out$bootstrap <- list(psi = psi, refit = refit)
  if (!all(ok)) {
    warning(sum(!ok), " of ", length(psi), " bootstrap samples failed and were left out.",
            call. = FALSE)
  }
  out
}
