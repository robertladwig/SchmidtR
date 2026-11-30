#' Fit the basin shape parameter b from a hypsographic curve
#'
#' Estimates how closely a lake basin follows a power law,
#' \eqn{A(z) = A_0 (1 - z/H)^b}, and derives the effective shape parameter
#' \eqn{b_L} used to convert the moment ratio \eqn{\lambda = M_2/M_1} into a
#' thermocline depth (\code{\link{calc_zlambda}}).
#'
#' Four estimates of \eqn{b} are reported:
#' \describe{
#'   \item{b_loglog}{slope of \eqn{\log A} against \eqn{\log(1 - z/H)}
#'     (classic power-law fit; the bottom point \eqn{z = H} is excluded).}
#'   \item{b_zhat}{from the mean depth, \eqn{\hat z / H = 1/(b+1)}.}
#'   \item{b_zv}{from the centre of volume, \eqn{z_v / H = 1/(b+2)}.}
#'   \item{b_L}{calibrated with synthetic two-layer profiles: a density jump is
#'     placed at depths \eqn{n = 0.02 \ldots 0.98\,H}, \eqn{3\lambda/H} is
#'     computed with the lake's hypsography, and \eqn{b_L} is the value for which
#'     \eqn{3\lambda/H = \alpha_b + \beta_b n} (Eq. 39 of the manuscript) best
#'     fits these synthetic ratios (least squares). This is the value used for
#'     \eqn{z_\lambda}.}
#' }
#'
#' @param depth Numeric vector of depths (m, 0 = surface, increasing downward).
#' @param area Numeric vector of areas (m^2) at \code{depth}.
#' @param lake Optional lake name used in printing and plots.
#' @param n_grid Number of vertical grid points for the integrals.
#' @param n_range Range of relative depths of the synthetic density jumps.
#' @param n_steps Number of synthetic two-layer profiles.
#' @param b_interval Search interval for \eqn{b_L}.
#'
#' @return An object of class \code{schmidt_hyps} with elements
#'   \code{lake}, \code{hypsography}, \code{H}, \code{zhat}, \code{z_v},
#'   \code{b} (named vector of the four estimates), \code{r2_loglog},
#'   \code{coefs} (\eqn{\alpha_b}, \eqn{\beta_b}, upper bound, \eqn{n_0} for
#'   \eqn{b_L}), \code{step_curve} (synthetic \eqn{3\lambda/H} and fitted line),
#'   \code{fit_error} (RMSE and maximum error of the power-law line expressed as
#'   depth error in m), \code{class} and the internal \code{grid}.
#'
#' @examples
#' data(hyps_powerlaw)
#' fit <- fit_hypsography(hyps_powerlaw$depth, hyps_powerlaw$area, lake = "Power-law lake")
#' fit
#' summary(fit)
#' plot(fit)
#' @export
fit_hypsography <- function(depth, area, lake = NULL, n_grid = 2000,
                            n_range = c(0.02, 0.98), n_steps = 97,
                            b_interval = c(-0.9, 10)) {
  ok <- is.finite(depth) & is.finite(area)
  depth <- depth[ok]; area <- area[ok]
  if (length(depth) < 2) stop("At least two hypsography points are needed.")
  o <- order(depth); depth <- depth[o]; area <- area[o]
  if (min(depth) > 0) warning("Hypsography does not start at 0 m; surface area is extrapolated.")

  grid <- .basin_grid(depth, area, n_grid)
  H <- grid$H

  # (a) classic log-log power-law fit
  keep <- depth < H & area > 0
  b_loglog <- NA_real_; r2_loglog <- NA_real_
  if (sum(keep) >= 3 && stats::sd(log(area[keep])) > 0) {
    f <- lm(log(area[keep]) ~ log(1 - depth[keep] / H))
    b_loglog  <- unname(coef(f)[2])
    r2_loglog <- summary(f)$r.squared
  }

  # (b) synthetic two-layer calibration of b_L (no kernels needed)
  n_seq <- seq(n_range[1], n_range[2], length.out = n_steps)
  L <- vapply(n_seq, function(n) {
    rho_z <- 1000 + (grid$z > n * H)            # density jump of 1 kg m-3
    3 * .moments(rho_z, grid)$lambda / H
  }, numeric(1))

  sse <- function(bb) {
    pc <- .power_law_coefs(bb)
    mean((L - pc["alpha"] - pc["beta"] * n_seq)^2)
  }
  b_L <- optimize(sse, b_interval)$minimum
  pc  <- .power_law_coefs(b_L)
  L_fit <- unname(pc["alpha"] + pc["beta"] * n_seq)

  # error of the power-law line, expressed as depth error (m)
  depth_err <- (L - L_fit) / pc["beta"] * H

  b <- c(b_loglog = b_loglog, b_zhat = H / grid$zhat - 1,
         b_zv = H / grid$z_v - 2, b_L = b_L)
  spread <- diff(range(b, na.rm = TRUE))
  maxdev <- max(abs(L - L_fit))
  cls <- if (!is.na(r2_loglog) && r2_loglog >= 0.95 && spread <= 0.3 && maxdev <= 0.05) {
    "power law"
  } else if (maxdev <= 0.05) {
    "effective power law (lambda-n relation linear, area curve not)"
  } else {
    "not power law"
  }

  structure(list(
    lake = if (is.null(lake)) "lake" else lake,
    hypsography = data.frame(depth = depth, area = area),
    H = H, zhat = grid$zhat, z_v = grid$z_v,
    b = b, r2_loglog = r2_loglog,
    coefs = pc,
    bounds_lambda_H = unname(c(pc["alpha"], pc["upper"]) / 3),
    step_curve = data.frame(n = n_seq, L = L, L_fit = L_fit),
    fit_error = c(rmse_m = sqrt(mean(depth_err^2)), max_m = max(abs(depth_err))),
    class = cls,
    grid = grid
  ), class = "schmidt_hyps")
}

#' @export
print.schmidt_hyps <- function(x, ...) {
  cat("SchmidtR hypsography fit:", x$lake, "\n")
  cat(sprintf("  Max. depth H = %.2f m, mean depth = %.2f m, centre of volume z_v = %.2f m\n",
              x$H, x$zhat, x$z_v))
  cat(sprintf("  b (power-law log-log fit) = %s%s\n",
              ifelse(is.na(x$b["b_loglog"]), "n/a", sprintf("%.2f", x$b["b_loglog"])),
              ifelse(is.na(x$r2_loglog), "", sprintf("  (R2 = %.3f)", x$r2_loglog))))
  cat(sprintf("  b from mean depth = %.2f, b from centre of volume = %.2f\n",
              x$b["b_zhat"], x$b["b_zv"]))
  cat(sprintf("  b_L (linear lambda-n law, used for z_lambda) = %.2f\n", x$b["b_L"]))
  cat(sprintf("  3*lambda/H = %.3f + %.3f n;  lambda/H in [%.3f, %.3f];  lambda = 0 at n0 = %.3f\n",
              x$coefs["alpha"], x$coefs["beta"], x$bounds_lambda_H[1],
              x$bounds_lambda_H[2], x$coefs["n0"]))
  cat(sprintf("  Power-law line error as depth: RMSE = %.3f m, max = %.3f m\n",
              x$fit_error["rmse_m"], x$fit_error["max_m"]))
  cat("  Classification:", x$class, "\n")
  invisible(x)
}

#' @export
summary.schmidt_hyps <- function(object, ...) {
  out <- data.frame(
    lake = object$lake, H = object$H, zhat = object$zhat, z_v = object$z_v,
    b_loglog = unname(object$b["b_loglog"]), r2_loglog = object$r2_loglog,
    b_zhat = unname(object$b["b_zhat"]), b_zv = unname(object$b["b_zv"]),
    b_L = unname(object$b["b_L"]),
    alpha = unname(object$coefs["alpha"]), beta = unname(object$coefs["beta"]),
    lambda_H_min = object$bounds_lambda_H[1], lambda_H_max = object$bounds_lambda_H[2],
    n0 = unname(object$coefs["n0"]),
    rmse_depth_m = unname(object$fit_error["rmse_m"]),
    max_depth_err_m = unname(object$fit_error["max_m"]),
    class = object$class, stringsAsFactors = FALSE)
  class(out) <- c("summary.schmidt_hyps", "data.frame")
  out
}

#' @export
print.summary.schmidt_hyps <- function(x, ...) {
  y <- x; class(y) <- "data.frame"
  print(format(y, digits = 3), row.names = FALSE)
  invisible(x)
}

#' Plot a hypsography fit
#'
#' Two panels: the log-log hypsographic curve with the power-law fit, and the
#' synthetic two-layer \eqn{3\lambda/H} against \eqn{n} with the fitted
#' linear law for \eqn{b_L}.
#'
#' @param x A \code{schmidt_hyps} object from \code{\link{fit_hypsography}}.
#' @param ... Unused.
#' @return A ggplot object.
#' @export
plot.schmidt_hyps <- function(x, ...) {
  h <- x$hypsography
  keep <- h$depth < x$H & h$area > 0
  p1 <- data.frame(panel = "log A vs log(1 - z/H)",
                   x = log(1 - h$depth[keep] / x$H), y = log(h$area[keep]))
  p2 <- data.frame(panel = "3 lambda/H vs n (synthetic two-layer)",
                   x = x$step_curve$n, y = x$step_curve$L, L_fit = x$step_curve$L_fit)
  lab <- sprintf("%s\nb (power law) = %s, b_L (linear) = %.2f\nlambda/H in [%.2f, %.2f]",
                 x$lake,
                 ifelse(is.na(x$b["b_loglog"]), "n/a", sprintf("%.2f", x$b["b_loglog"])),
                 x$b["b_L"], x$bounds_lambda_H[1], x$bounds_lambda_H[2])

  g <- ggplot() +
    geom_point(data = p1, aes(x, y)) +
    geom_line(data = p2, aes(x, y, colour = "synthetic two-layer")) +
    geom_line(data = p2, aes(x, L_fit, colour = "linear law (b_L)"), linetype = 2) +
    facet_wrap(~ panel, scales = "free") +
    scale_colour_manual(values = c("synthetic two-layer" = "black",
                                   "linear law (b_L)" = "#D55E00"), name = NULL) +
    labs(x = NULL, y = NULL, title = lab) +
    theme_minimal() + theme(legend.position = "bottom")
  if (nrow(p1) >= 2) {
    g <- g + geom_smooth(data = p1, aes(x, y), method = "lm", formula = y ~ x,
                         se = FALSE, colour = "#0072B2")
  }
  g
}
