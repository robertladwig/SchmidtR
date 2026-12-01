#' Time series of z_lambda, center of buoyancy and thermocline depth
#'
#' Plots \eqn{z_\lambda} together with rLakeAnalyzer's center of buoyancy and
#' thermocline depth over time. The metalimnion (rLakeAnalyzer::meta.depths)
#' is shown as a grey band, drawn as one rectangle per time step so that gaps
#' in the record stay empty. Several lakes are shown as panels.
#'
#' @param x A \code{schmidt_zlambda} object from \code{\link{calc_zlambda}}, or
#'   a list of such objects.
#' @param only_valid Use only stratified, non-inverted profiles.
#' @param period Optional length-2 vector (POSIXct, Date or character) to
#'   restrict the time window.
#' @param best_year If \code{TRUE}, show only the calendar year with the most
#'   (valid) profiles for each lake.
#' @param ncol Number of panel columns.
#' @param show_powerlaw Also draw \code{z_lambda_pl}, the thermocline depth
#'   computed with \eqn{b} from the power-law (log-log) hypsography fit.
#' @param ... Unused.
#' @return A ggplot object.
#' @examples
#' data(hyps_powerlaw); data(wtr_powerlaw)
#' fit <- fit_hypsography(hyps_powerlaw$depth, hyps_powerlaw$area, lake = "Power-law lake")
#' res <- calc_zlambda(wtr_powerlaw, fit)
#' plot_timeseries(res)
#' @export
plot_timeseries <- function(x, only_valid = TRUE, period = NULL,
                            best_year = FALSE, ncol = 2,
                            show_powerlaw = FALSE, ...) {
  if (...length() > 0)
    warning("Unused argument(s) ignored: ", paste(names(list(...)), collapse = ", "))
  sty <- .metric_style(show_powerlaw)
  if (inherits(x, "schmidt_zlambda")) x <- list(x)
  if (!all(vapply(x, inherits, logical(1), "schmidt_zlambda")))
    stop("'x' must be a schmidt_zlambda object or a list of them.")

  ts <- list()
  for (res in x) {
    lk <- attr(res, "lake")
    d <- data.frame(lake = lk, datetime = as.POSIXct(res$datetime),
                    z_lambda = res$z_lambda,
                    z_lambda_pl = if (is.null(res$z_lambda_pl)) NA_real_ else res$z_lambda_pl,
                    thermo_depth = res$thermo_depth,
                    center_buoyancy = res$center_buoyancy,
                    meta_top = res$meta_top, meta_bottom = res$meta_bottom,
                    valid = res$valid)
    if (only_valid) d <- d[d$valid, , drop = FALSE]
    if (!is.null(period)) {
      p <- as.POSIXct(period, tz = attr(d$datetime, "tzone"))
      d <- d[d$datetime >= p[1] & d$datetime <= p[2], , drop = FALSE]
    }
    if (best_year && nrow(d) > 0) {
      yr <- format(d$datetime, "%Y")
      d <- d[yr == names(which.max(table(yr))), , drop = FALSE]
    }
    if (nrow(d) == 0) next
    d <- d[order(d$datetime), ]
    # half time step for the metalimnion rectangles
    dt <- if (nrow(d) > 1) stats::median(diff(as.numeric(d$datetime))) else 86400
    d$xmin <- d$datetime - dt / 2
    d$xmax <- d$datetime + dt / 2
    ts[[length(ts) + 1]] <- d
  }
  ts <- do.call(rbind, ts)
  if (is.null(ts)) stop("No profiles to plot.")

  long <- do.call(rbind, lapply(sty$breaks, function(mt)
    data.frame(lake = ts$lake, datetime = ts$datetime, metric = mt, depth = ts[[mt]])))
  band <- ts[is.finite(ts$meta_top) & is.finite(ts$meta_bottom), ]

  ggplot() +
    geom_rect(data = band, aes(xmin = xmin, xmax = xmax, ymin = meta_top,
                               ymax = meta_bottom, fill = "metalimnion"), alpha = 0.25) +
    geom_line(data = long, aes(datetime, depth, colour = metric), na.rm = TRUE) +
    scale_fill_manual(values = c(metalimnion = "grey50"), name = NULL) +
    scale_colour_manual(name = NULL, breaks = sty$breaks, labels = sty$labels,
                        values = sty$colours) +
    scale_y_reverse() +
    facet_wrap(~ lake, scales = "free", ncol = ncol) +
    labs(x = NULL, y = "Depth (m)") +
    theme_minimal()
}
