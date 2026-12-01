#' Hypsography of Lake Ravn
#'
#' Hypsographic curve of Lake Ravn (Denmark), maximum depth 32 m, surface area
#' about 1.7 km^2, in 1 m steps.
#'
#' @format A data frame with 33 rows: \code{depth} (m) and \code{area} (m^2).
#' @source Measured hypsography of Lake Ravn.
"hyps_lakeravn"

#' Hourly water temperature profiles of Lake Ravn
#'
#' Hourly temperature profiles from 1 to 31 August 2026 in
#' rLakeAnalyzer format, 18 sensors between 0.72 and 32.32 m. The deepest
#' sensor lies below the deepest hypsography point (32 m) and is ignored by
#' \code{\link{calc_zlambda}}.
#'
#' @format A data frame with 744 rows: \code{datetime} (UTC; stored as text,
#'   converted by \code{\link{calc_zlambda}}) and temperature columns
#'   \code{wtr_<depth>} (deg C).
#' @source Measured buoy data of Lake Ravn (31 July - 18 October 2026),
#'   reduced to August 2026.
"wtr_lakeravn"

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
