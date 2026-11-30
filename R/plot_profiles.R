#' Density profiles with z_lambda, center of buoyancy and thermocline depth
#'
#' Draws a "waterfall" of density profiles: each profile is shown as density
#' anomaly relative to its surface value and shifted to the right in time.
#' Markers show \eqn{z_\lambda}, rLakeAnalyzer's center of buoyancy and
#' thermocline depth on each profile; the thick grey part of each profile is the
#' metalimnion (rLakeAnalyzer::meta.depths). Several lakes are shown as rows.
#'
#' @param x A \code{schmidt_zlambda} object from \code{\link{calc_zlambda}}, or
#'   a list of such objects (one row per lake).
#' @param n_profiles Number of profiles per lake, evenly spaced in time.
#' @param only_valid Use only stratified, non-inverted profiles.
#' @param shift_factor Horizontal offset between profiles as a fraction of the
#'   largest surface-bottom density difference of the lake.
#' @param date_format Format of the profile labels.
#' @param ... Unused.
#' @return A ggplot object.
#' @examples
#' data(hyps_powerlaw); data(wtr_powerlaw)
#' fit <- fit_hypsography(hyps_powerlaw$depth, hyps_powerlaw$area, lake = "Power-law lake")
#' res <- calc_zlambda(wtr_powerlaw, fit)
#' plot_profiles(res, n_profiles = 15)
#' @export
plot_profiles <- function(x, n_profiles = 20, only_valid = TRUE,
                          shift_factor = 0.3, date_format = "%b %d", ...) {
  if (inherits(x, "schmidt_zlambda")) x <- list(x)
  if (!all(vapply(x, inherits, logical(1), "schmidt_zlambda")))
    stop("'x' must be a schmidt_zlambda object or a list of them.")

  fine <- list(); marks <- list(); dates <- list()
  for (res in x) {
    lk <- attr(res, "lake"); H <- attr(res, "hyps")$H
    pr <- attr(res, "profiles")
    sel <- if (only_valid) res[res$valid, , drop = FALSE] else res
    sel <- sel[order(sel$datetime), , drop = FALSE]
    if (nrow(sel) == 0) next
    k <- unique(round(seq(1, nrow(sel), length.out = min(nrow(sel), n_profiles))))
    sel <- sel[k, , drop = FALSE]

    f_l <- list()
    for (j in seq_len(nrow(sel))) {
      p  <- pr[pr$datetime == sel$datetime[j], , drop = FALSE]
      zz <- seq(min(p$depth), max(p$depth), length.out = 200)
      rr <- approx(p$depth, p$rho, xout = zz)$y
      f_l[[j]] <- data.frame(lake = lk, idx = j, depth = zz, rho_anom = rr - rr[1],
                             meta_top = sel$meta_top[j], meta_bottom = sel$meta_bottom[j])
    }
    f <- do.call(rbind, f_l)
    shift <- shift_factor * max(f$rho_anom, na.rm = TRUE)
    f$x <- f$rho_anom + (f$idx - 1) * shift
    f$in_meta <- is.finite(f$meta_top) & is.finite(f$meta_bottom) &
      f$depth >= f$meta_top & f$depth <= f$meta_bottom
    fine[[lk]] <- f

    m_l <- list()
    for (j in seq_len(nrow(sel))) {
      fj <- f[f$idx == j, ]
      for (mt in c("z_lambda", "center_buoyancy", "thermo_depth")) {
        zv <- sel[[mt]][j]
        if (is.finite(zv)) m_l[[length(m_l) + 1]] <- data.frame(
          lake = lk, idx = j, metric = mt, z = zv,
          x = approx(fj$depth, fj$x, xout = zv, rule = 2)$y)
      }
    }
    marks[[lk]] <- do.call(rbind, m_l)
    dates[[lk]] <- data.frame(lake = lk, x = (seq_len(nrow(sel)) - 1) * shift,
                              y = -0.04 * H, label = format(sel$datetime, date_format))
  }
  fine <- do.call(rbind, fine); marks <- do.call(rbind, marks); dates <- do.call(rbind, dates)
  if (is.null(fine)) stop("No profiles to plot.")

  brk <- c("center_buoyancy", "thermo_depth", "z_lambda")
  labs_m <- c("center of buoyancy", "thermocline depth", expression(z[lambda]))

  ggplot() +
    geom_path(data = fine[fine$in_meta, ],
              aes(x, depth, group = idx, linewidth = "metalimnion"),
              colour = "grey70", lineend = "round") +
    geom_path(data = fine, aes(x, depth, group = idx), colour = "grey20", linewidth = 0.3) +
    geom_point(data = marks, aes(x, z, colour = metric, shape = metric), size = 2) +
    geom_text(data = dates, aes(x, y, label = label),
              hjust = 0.5, vjust = 0, size = 2, colour = "grey40") +
    scale_y_reverse() +
    scale_linewidth_manual(values = c(metalimnion = 2.5), name = NULL) +
    scale_colour_manual(name = NULL, breaks = brk, labels = labs_m,
                        values = c(center_buoyancy = "#D55E00",
                                   thermo_depth = "#009E73", z_lambda = "#0072B2")) +
    scale_shape_manual(name = NULL, breaks = brk, labels = labs_m,
                       values = c(center_buoyancy = 8, thermo_depth = 3, z_lambda = 18)) +
    facet_wrap(~ lake, ncol = 1, scales = "free") +
    labs(x = expression("Density anomaly to surface (kg m"^-3 * "), profiles offset in time"),
         y = "Depth (m)") +
    theme_minimal() +
    theme(axis.text.x = element_blank(), panel.grid.minor = element_blank())
}
