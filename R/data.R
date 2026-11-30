#' Hypsography of a dummy power-law lake
#'
#' Paraboloid basin following \eqn{A(z) = A_0 (1 - z/H)^1} with
#' \eqn{A_0 = 10^6} m^2 and \eqn{H = 20} m.
#'
#' @format A data frame with 21 rows: \code{depth} (m) and \code{area} (m^2).
#' @source Synthetic, see \code{data-raw/make_dummy_data.R}.
"hyps_powerlaw"

#' Hypsography of a dummy lake that does not follow a power law
#'
#' Wide shelf down to about 8 m, followed by a steep deep hole to 20 m.
#'
#' @format A data frame with 21 rows: \code{depth} (m) and \code{area} (m^2).
#' @source Synthetic, see \code{data-raw/make_dummy_data.R}.
"hyps_nonpowerlaw"

#' Hourly water temperature profiles of the dummy power-law lake
#'
#' Hourly profiles for 1-31 July 2024 in rLakeAnalyzer format. The thermocline
#' (tanh-shaped, about 1 m half-width) deepens from about 5 to 9 m with a
#' 1.5-day internal wave; the surface warms each afternoon (diurnal
#' thermocline); every fifth night has a near-surface inversion; on 10-11 July
#' the sensor at 12 m reads 0.4 deg C too warm. Sensor noise: 0.02 deg C.
#'
#' @format A data frame with 744 rows: \code{datetime} (UTC; stored as text,
#'   converted by \code{\link{calc_zlambda}}) and temperature columns
#'   \code{wtr_<depth>} (deg C) for depths 0, 0.5, 1, 1.5, 2, 3, ..., 20 m.
#' @source Synthetic, see \code{data-raw/make_dummy_data.R}.
"wtr_powerlaw"

#' Hourly water temperature profiles of the dummy non-power-law lake
#'
#' As \code{\link{wtr_powerlaw}}, with the thermocline deepening from about
#' 4 to 8 m.
#'
#' @format A data frame with 744 rows, see \code{\link{wtr_powerlaw}}.
#' @source Synthetic, see \code{data-raw/make_dummy_data.R}.
"wtr_nonpowerlaw"
