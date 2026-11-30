#' Higher-order centered depth moments of the density profile
#'
#' Computes the centered depth moments of the density anomaly up to order
#' \code{order} for every profile,
#' \deqn{M_k = \frac{g}{\hat\rho V} \int_0^H (\rho - \hat\rho)(z - z_v)^k A\,dz,}
#' where \eqn{M_1} is Schmidt stability divided by mean depth and mean density
#' (manuscript Eq. 11) and \eqn{M_2} is the second moment (Eq. 12). It also
#' returns the ratios of each moment to the first one, \eqn{M_k / M_1}, which
#' have units of m^(k-1); \eqn{M_2/M_1} is \eqn{\lambda}.
#'
#' Profiles are interpolated onto the basin grid as in \code{\link{calc_zlambda}}.
#'
#' @param wtr Data frame in rLakeAnalyzer format: a \code{datetime} column
#'   followed by temperature columns named \code{wtr_<depth>}.
#' @param hyps A \code{schmidt_hyps} object from \code{\link{fit_hypsography}}.
#' @param order Highest moment order (integer >= 1).
#' @param min_depths Minimum number of valid sensors per profile.
#'
#' @return A list with two data frames:
#'   \describe{
#'     \item{moments}{\code{datetime}, \code{M1} ... \code{M<order>}
#'       (units m^(k+1) s^-2).}
#'     \item{ratios}{\code{datetime}, \code{M2_M1} ... \code{M<order>_M1}
#'       (units m^(k-1)).}
#'   }
#' @examples
#' data(hyps_powerlaw); data(wtr_powerlaw)
#' fit <- fit_hypsography(hyps_powerlaw$depth, hyps_powerlaw$area)
#' mom <- calc_moments(wtr_powerlaw[1:24, ], fit, order = 5)
#' head(mom$moments)
#' head(mom$ratios)
#' @export
calc_moments <- function(wtr, hyps, order = 4, min_depths = 4) {
  if (!inherits(hyps, "schmidt_hyps")) stop("'hyps' must come from fit_hypsography().")
  if (!"datetime" %in% names(wtr)) stop("'wtr' needs a 'datetime' column (rLakeAnalyzer format).")
  order <- as.integer(order)
  if (is.na(order) || order < 1) stop("'order' must be an integer >= 1.")

  if (!inherits(wtr$datetime, c("POSIXct", "Date"))) {
    wtr$datetime <- as.POSIXct(as.character(wtr$datetime), tz = "UTC")
  }

  grid  <- hyps$grid
  z <- grid$z; A <- grid$A; V <- grid$V; z_v <- grid$z_v; H <- hyps$H
  tcols <- setdiff(names(wtr), "datetime")
  depths <- suppressWarnings(as.numeric(sub("^.*_", "", tcols)))
  if (any(is.na(depths))) stop("Temperature columns must be named 'wtr_<depth>'.")
  Wm <- as.matrix(wtr[, tcols, drop = FALSE]); storage.mode(Wm) <- "double"

  # (z - z_v)^k for k = 1..order on the grid
  zk <- outer(z - z_v, seq_len(order), `^`)

  M  <- matrix(NA_real_, nrow(wtr), order)
  for (i in seq_len(nrow(wtr))) {
    w  <- Wm[i, ]
    ok <- is.finite(w) & depths <= H + 1e-9
    if (sum(ok) < min_depths) next
    d <- depths[ok]; w <- w[ok]; o <- order(d)
    rho_z   <- approx(d[o], water.density(w[o]), xout = z, rule = 2)$y
    rho_hat <- .trapz(z, rho_z * A) / V
    anom    <- (rho_z - rho_hat) * A
    M[i, ]  <- .g / rho_hat * apply(zk, 2, function(f) .trapz(z, anom * f)) / V
  }

  moments <- data.frame(datetime = wtr$datetime, M)
  names(moments) <- c("datetime", paste0("M", seq_len(order)))

  ratios <- data.frame(datetime = wtr$datetime)
  if (order >= 2) {
    r <- M[, -1, drop = FALSE] / M[, 1]
    ratios <- data.frame(datetime = wtr$datetime, r)
    names(ratios) <- c("datetime", paste0("M", 2:order, "_M1"))
  }

  list(moments = moments, ratios = ratios)
}
