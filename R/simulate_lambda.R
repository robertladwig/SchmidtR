#' Simulate moments and the lambda-n relationship for power-law basins
#'
#' Random three-layer density profiles (linear metalimnion of thickness
#' \eqn{d} centred at \eqn{n}) are placed in power-law basins
#' \eqn{A(z) = A_0 (1 - z/H)^b}. For each profile the first and second
#' centered depth moments (\eqn{M_1}, \eqn{M_2}) and the scaled moment ratio
#' \eqn{3\lambda/H} are computed. The result shows how \eqn{M_1} and \eqn{M_2}
#' depend on thermocline position and basin shape, and how closely the exact
#' two-layer relation \eqn{3\lambda/H = \alpha_b + \beta_b n} (Eq. 39) holds
#' for thick metalimnia.
#'
#' @param b Numeric vector of basin shape parameters.
#' @param n_iter Number of random profiles per value of \code{b}.
#' @param d_max Maximum relative metalimnion thickness; \eqn{d} is drawn from
#'   \eqn{U(0, d_{max})} and \eqn{n} from \eqn{U(d/2, 1 - d/2)}.
#' @param H Maximum depth (m) used for \eqn{M_1} and \eqn{M_2}
#'   (\eqn{3\lambda/H} does not depend on it).
#' @param delta_rho Surface-bottom density difference (kg m-3) used for
#'   \eqn{M_1} and \eqn{M_2} (\eqn{3\lambda/H} does not depend on it).
#' @param n_grid Number of vertical grid points.
#' @param add_exact Add the exact two-layer lines (dashed) to the lambda plot.
#' @param seed Optional random seed.
#'
#' @return An object of class \code{schmidt_sim}: a list with \code{data}
#'   (one row per simulated profile: \code{b}, \code{n_mid}, \code{thickness},
#'   \code{M1}, \code{M2}, \code{three_lambda_H}), \code{fits} (linear fit of
#'   \eqn{3\lambda/H} on \eqn{n} per \code{b}: intercept, slope, R^2, range and
#'   the exact two-layer coefficients), \code{plot} (\eqn{3\lambda/H} against
#'   \eqn{n}) and \code{plot_moments} (\eqn{M_1} and \eqn{M_2} against \eqn{n},
#'   \eqn{M_2} on the secondary axis).
#' @examples
#' sim <- simulate_lambda(n_iter = 300, seed = 1)
#' sim
#' plot(sim)                     # 3 lambda / H vs n
#' plot(sim, which = "moments")  # M1 and M2 vs n
#' @export
simulate_lambda <- function(b = c(0.5, 1, 1.5, 2), n_iter = 1500, d_max = 0.5,
                            H = 1, delta_rho = 1, n_grid = 400,
                            add_exact = TRUE, seed = NULL) {
  if (!is.null(seed)) set.seed(seed)
  zz <- seq(0, H, length.out = n_grid)

  res <- list()
  for (bb in b) {
    grid <- .basin_grid(zz, (1 - zz / H)^bb, n_grid)
    d <- runif(n_iter, 0, d_max)
    n <- runif(n_iter, d / 2, 1 - d / 2)
    mm <- vapply(seq_len(n_iter), function(i) {
      n1 <- (n[i] - d[i] / 2) * H
      rho_z <- 1000 + delta_rho * pmin(pmax((grid$z - n1) / max(d[i] * H, 1e-9), 0), 1)
      m <- .moments(rho_z, grid)
      c(m$M1, m$M2, 3 * m$lambda / H)
    }, numeric(3))
    res[[length(res) + 1]] <- data.frame(b = bb, n_mid = n, thickness = d,
                                         M1 = mm[1, ], M2 = mm[2, ],
                                         three_lambda_H = mm[3, ])
  }
  df <- do.call(rbind, res)
  df$b_lab <- factor(paste0("b = ", df$b), levels = paste0("b = ", b))

  fits <- do.call(rbind, lapply(split(df, df$b), function(s) {
    m <- lm(three_lambda_H ~ n_mid, data = s)
    pc <- .power_law_coefs(s$b[1])
    data.frame(b = s$b[1], intercept = unname(coef(m)[1]), slope = unname(coef(m)[2]),
               r2 = summary(m)$r.squared,
               min = min(s$three_lambda_H), max = max(s$three_lambda_H),
               alpha_exact = unname(pc["alpha"]), beta_exact = unname(pc["beta"]))
  }))
  rownames(fits) <- NULL
  fits$b_lab <- factor(paste0("b = ", fits$b), levels = levels(df$b_lab))
  fits$label <- sprintf("y = %.2f %+.2fx\nR² = %.2f", fits$intercept, fits$slope, fits$r2)
  fits$y <- max(df$three_lambda_H) - (seq_len(nrow(fits)) - 1) * 0.12 * diff(range(df$three_lambda_H))

  cols <- c("#1010F7", "#D95B18", "#E3A918", "darkgreen", "purple", "grey40")
  cols <- setNames(rep(cols, length.out = length(b)), levels(df$b_lab))

  # ---- plot 1: 3 lambda / H vs n (Hypsography_lambda) ----
  g <- ggplot(df, aes(n_mid, three_lambda_H, colour = b_lab)) +
    geom_point(alpha = 0.4, size = 0.8) +
    geom_smooth(method = "lm", formula = y ~ x, se = FALSE, linewidth = 1) +
    geom_text(data = fits, aes(x = 0.02, y = y, label = label, colour = b_lab),
              hjust = 0, vjust = 1, size = 3, show.legend = FALSE) +
    scale_colour_manual(values = cols, name = NULL) +
    labs(x = expression(n ~ "(-)"), y = expression(frac(3 * lambda, H) ~ "(-)")) +
    theme_minimal() + theme(legend.position = "right")
  if (add_exact) {
    ex <- do.call(rbind, lapply(seq_along(b), function(i) {
      pc <- .power_law_coefs(b[i])
      data.frame(b_lab = levels(df$b_lab)[i], n_mid = c(0, 1),
                 three_lambda_H = unname(pc["alpha"] + pc["beta"] * c(0, 1)))
    }))
    ex$b_lab <- factor(ex$b_lab, levels = levels(df$b_lab))
    g <- g + geom_line(data = ex, aes(n_mid, three_lambda_H, colour = b_lab),
                       linetype = 2, linewidth = 0.5)
  }

  # ---- plot 2: M1 and M2 vs n (Hypsography_M2M1), M2 on secondary axis ----
  sf <- max(abs(df$M1), na.rm = TRUE) / max(abs(df$M2), na.rm = TRUE)
  g2 <- ggplot(df) +
    geom_point(aes(n_mid, M1, colour = b_lab, shape = "M[1]"), alpha = 0.4, size = 0.8) +
    geom_point(aes(n_mid, M2 * sf, colour = b_lab, shape = "M[2]"), alpha = 0.4, size = 0.8) +
    geom_hline(yintercept = 0, linetype = "dashed") +
    scale_y_continuous(name = expression(M[1] ~ (m^2 ~ s^-2)),
                       sec.axis = sec_axis(~ . / sf, name = expression(M[2] ~ (m^3 ~ s^-2)))) +
    scale_colour_manual(values = cols, name = NULL) +
    scale_shape_manual(values = c("M[1]" = 16, "M[2]" = 17), name = NULL,
                       labels = c(expression(M[1]), expression(M[2]))) +
    labs(x = expression(n ~ "(-)")) +
    theme_minimal() + theme(legend.position = "bottom")

  structure(list(data = df, fits = fits[, c("b", "intercept", "slope", "r2", "min",
                                            "max", "alpha_exact", "beta_exact")],
                 plot = g, plot_moments = g2), class = "schmidt_sim")
}

#' @export
print.schmidt_sim <- function(x, ...) {
  cat("SchmidtR simulation of 3*lambda/H vs n (dashed lines in plot: exact two-layer law)\n")
  print(format(x$fits, digits = 3), row.names = FALSE)
  invisible(x)
}

#' Plot a lambda simulation
#'
#' @param x A \code{schmidt_sim} object from \code{\link{simulate_lambda}}.
#' @param which \code{"lambda"} for \eqn{3\lambda/H} against \eqn{n}, or
#'   \code{"moments"} for \eqn{M_1} and \eqn{M_2} against \eqn{n}.
#' @param ... Unused.
#' @return A ggplot object.
#' @export
plot.schmidt_sim <- function(x, which = c("lambda", "moments"), ...) {
  which <- match.arg(which)
  if (which == "lambda") x$plot else x$plot_moments
}
