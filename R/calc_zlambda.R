#' Thermocline depth from Schmidt-stability moments
#'
#' For every profile in a time series, computes Schmidt stability, the first
#' and second centered depth moments (\eqn{M_1}, \eqn{M_2}), their ratio
#' \eqn{\lambda = M_2/M_1} and the thermocline depth
#' \deqn{z_\lambda = H \frac{(b_L+2)(b_L+3)\lambda/H + 2}{(b_L+2)^2}}
#' (Eq. 41 of the manuscript), using \eqn{b_L} from
#' \code{\link{fit_hypsography}}. For comparison, rLakeAnalyzer's thermocline
#' depth, center of buoyancy and metalimnion top/bottom are added.
#'
#' Profiles are linearly interpolated onto the basin grid; above the shallowest
#' and below the deepest sensor the measured value is held constant. Sensors
#' deeper than the hypsography are ignored.
#'
#' @param wtr Data frame in rLakeAnalyzer format: a \code{datetime} column
#'   followed by temperature columns named \code{wtr_<depth>}.
#' @param hyps A \code{schmidt_hyps} object from \code{\link{fit_hypsography}}.
#' @param strat_dT Minimum surface-bottom temperature difference (deg C) for a
#'   profile to count as stratified.
#' @param min_surface_T Minimum surface temperature (deg C); excludes inverse
#'   winter stratification.
#' @param max_inversion_share Maximum share of Schmidt stability contributed by
#'   statically unstable (inverted) layers. Profiles above this share are
#'   flagged (\code{inversion = TRUE}) because the derivation assumes
#'   \eqn{\partial\rho/\partial z \ge 0}.
#' @param min_depths Minimum number of valid sensors per profile.
#' @param seasonal Passed to \code{rLakeAnalyzer::thermo.depth} and
#'   \code{rLakeAnalyzer::meta.depths}.
#'
#' @return A data frame of class \code{schmidt_zlambda} with one row per
#'   profile: \code{datetime}, \code{Ws} (J m-2), \code{M1}, \code{M2},
#'   \code{lambda}, \code{three_lambda_H}, \code{z_lambda} (from \eqn{b_L}),
#'   \code{z_lambda_pl} (same equation with \eqn{b} from the power-law log-log
#'   fit of the hypsography; \code{NA} if that fit is not possible),
#'   \code{thermo_depth},
#'   \code{center_buoyancy}, \code{meta_top}, \code{meta_bottom},
#'   \code{inversion_share}, \code{coverage}, and the logical flags
#'   \code{stratified}, \code{inversion}, \code{in_bounds} and \code{valid}
#'   (stratified and not inverted). The hypsography fit and the profiles are
#'   stored as attributes for \code{\link{plot_profiles}}.
#'
#' @examples
#' data(hyps_powerlaw); data(wtr_powerlaw)
#' fit <- fit_hypsography(hyps_powerlaw$depth, hyps_powerlaw$area, lake = "Power-law lake")
#' res <- calc_zlambda(wtr_powerlaw, fit)
#' head(res)
#' @export
calc_zlambda <- function(wtr, hyps, strat_dT = 1, min_surface_T = 4,
                         max_inversion_share = 0.1, min_depths = 4,
                         seasonal = TRUE) {
  if (!inherits(hyps, "schmidt_hyps")) stop("'hyps' must come from fit_hypsography().")
  if (!"datetime" %in% names(wtr)) stop("'wtr' needs a 'datetime' column (rLakeAnalyzer format).")

  if (!inherits(wtr$datetime, c("POSIXct", "Date"))) {
    wtr$datetime <- as.POSIXct(as.character(wtr$datetime), tz = "UTC")
  }

  grid   <- hyps$grid
  H      <- hyps$H
  b_L    <- unname(hyps$b["b_L"])
  b_pl   <- unname(hyps$b["b_loglog"])          # power-law (log-log) fit; may be NA
  pc     <- hyps$coefs
  tcols  <- setdiff(names(wtr), "datetime")
  depths <- suppressWarnings(as.numeric(sub("^.*_", "", tcols)))   # wtr_<depth>
  if (any(is.na(depths))) stop("Temperature columns must be named 'wtr_<depth>'.")
  bth    <- hyps$hypsography

  Wm   <- as.matrix(wtr[, tcols, drop = FALSE])
  storage.mode(Wm) <- "double"
  rows <- vector("list", nrow(wtr))
  prof <- vector("list", nrow(wtr))
  for (i in seq_len(nrow(wtr))) {
    w  <- Wm[i, ]
    ok <- is.finite(w) & depths <= H + 1e-9
    if (sum(ok) < min_depths) next
    d <- depths[ok]; w <- w[ok]
    o <- order(d); d <- d[o]; w <- w[o]

    rho   <- water.density(w)
    rho_z <- approx(d, rho, xout = grid$z, rule = 2)$y
    m     <- .moments(rho_z, grid)

    td <- .as_scalar(tryCatch(thermo.depth(w, d, seasonal = seasonal), error = function(e) NA))
    cb <- .as_scalar(tryCatch(center.buoyancy(w, d), error = function(e) NA))
    md <- tryCatch(suppressWarnings(as.numeric(unlist(meta.depths(w, d, seasonal = seasonal)))),
                   error = function(e) c(NA, NA))
    if (length(md) < 2) md <- c(NA_real_, NA_real_)

    inv_share  <- .inversion_share(rho_z, grid)
    stratified <- (w[1] - w[length(w)]) >= strat_dT & w[1] > min_surface_T
    three_l_H  <- 3 * m$lambda / H

    rows[[i]] <- data.frame(
      datetime = wtr$datetime[i],
      Ws = m$Ws, M1 = m$M1, M2 = m$M2, lambda = m$lambda,
      three_lambda_H = three_l_H,
      z_lambda = .z_lambda(m$lambda, H, b_L),
      z_lambda_pl = if (is.finite(b_pl)) .z_lambda(m$lambda, H, b_pl) else NA_real_,
      thermo_depth = td, center_buoyancy = cb,
      meta_top = md[1], meta_bottom = md[2],
      inversion_share = inv_share,
      coverage = (max(d) - min(d)) / H,
      stratified = stratified,
      inversion = is.finite(inv_share) && inv_share > max_inversion_share,
      in_bounds = is.finite(three_l_H) && three_l_H > pc["alpha"] && three_l_H < pc["upper"]
    )
    prof[[i]] <- data.frame(datetime = wtr$datetime[i], depth = d, wtr = w, rho = rho)
  }

  out <- do.call(rbind, rows)
  if (is.null(out)) stop("No profile had enough valid sensors.")
  out$valid <- out$stratified & !out$inversion
  rownames(out) <- NULL
  attr(out, "hyps") <- hyps
  attr(out, "profiles") <- do.call(rbind, prof)
  attr(out, "lake") <- hyps$lake
  class(out) <- c("schmidt_zlambda", "data.frame")
  out
}

#' @export
print.schmidt_zlambda <- function(x, ...) {
  cat(sprintf("SchmidtR z_lambda results: %s (%d profiles, %d valid; b_L = %.2f)\n",
              attr(x, "lake"), nrow(x), sum(x$valid, na.rm = TRUE),
              attr(x, "hyps")$b["b_L"]))
  y <- x; class(y) <- "data.frame"
  attr(y, "hyps") <- NULL; attr(y, "profiles") <- NULL; attr(y, "lake") <- NULL
  print(utils::head(y, 6))
  if (nrow(y) > 6) cat("...\n")
  invisible(x)
}

#' @export
summary.schmidt_zlambda <- function(object, ...) {
  v <- object[object$valid, , drop = FALSE]
  fit <- function(est, ref) {
    ok <- is.finite(ref) & is.finite(est)
    if (sum(ok) < 3) return(c(n = sum(ok), r2 = NA, bias = NA, rmse = NA))
    c(n = sum(ok),
      r2 = summary(lm(est[ok] ~ ref[ok]))$r.squared,
      bias = mean(est[ok] - ref[ok]),
      rmse = sqrt(mean((est[ok] - ref[ok])^2)))
  }
  out <- rbind(`z_lambda (b_L) vs center of buoyancy` = fit(v$z_lambda, v$center_buoyancy),
               `z_lambda (b_L) vs thermocline depth`  = fit(v$z_lambda, v$thermo_depth))
  if (any(is.finite(v$z_lambda_pl))) {
    out <- rbind(out,
      `z_lambda (power law b) vs center of buoyancy` = fit(v$z_lambda_pl, v$center_buoyancy),
      `z_lambda (power law b) vs thermocline depth`  = fit(v$z_lambda_pl, v$thermo_depth))
  }
  cat(sprintf("%s: %d valid of %d profiles\n", attr(object, "lake"), nrow(v), nrow(object)))
  print(round(out, 3))
  invisible(out)
}

#' @export
plot.schmidt_zlambda <- function(x, ...) plot_profiles(x, ...)
