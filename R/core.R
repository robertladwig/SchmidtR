#' @import ggplot2
#' @importFrom rLakeAnalyzer water.density thermo.depth center.buoyancy meta.depths
#' @importFrom stats approx lm coef optimize runif setNames median
#' @importFrom utils head tail
NULL

# ---------------------------------------------------------------------------
# Internal helpers shared by all exported functions
# ---------------------------------------------------------------------------

.g <- 9.81

# trapezoidal integral of y over x
.trapz <- function(x, y) sum(diff(x) * (head(y, -1) + tail(y, -1)) / 2)

# integral from each grid point down to the bottom (used for the inversion share)
.cumtrapz_to_bottom <- function(x, y) {
  seg <- diff(x) * (head(y, -1) + tail(y, -1)) / 2
  c(rev(cumsum(rev(seg))), 0)
}

# coerce rLakeAnalyzer output (matrix, list, NULL, vector) to one number
.as_scalar <- function(x) {
  x <- suppressWarnings(as.numeric(unlist(x)))
  if (length(x) == 0) NA_real_ else x[1]
}

# intercept, slope, bounds and zero crossing of the power-law relation
# 3 lambda / H = alpha_b + beta_b n   (manuscript Eq. 39)
.power_law_coefs <- function(b) {
  c(alpha = -6 / ((b + 2) * (b + 3)),
    beta  = 3 * (b + 2) / (b + 3),
    upper = 3 * (b^2 + 4 * b + 2) / ((b + 2) * (b + 3)),
    n0    = 2 / (b + 2)^2)
}

# z_lambda from lambda (manuscript Eq. 41)
.z_lambda <- function(lambda, H, b) {
  H * ((b + 2) * (b + 3) * lambda / H + 2) / (b + 2)^2
}

# basin geometry on a regular depth grid
.basin_grid <- function(depth, area, n_grid = 2000) {
  o <- order(depth); depth <- depth[o]; area <- area[o]
  H  <- max(depth)
  z  <- seq(0, H, length.out = n_grid)
  A  <- approx(depth, area, xout = z, rule = 2)$y
  V  <- .trapz(z, A)
  z_v <- .trapz(z, z * A) / V
  Phi1 <- .cumtrapz_to_bottom(z, (z - z_v) * A)
  list(z = z, A = A, A0 = A[1], V = V, H = H, zhat = V / A[1], z_v = z_v,
       Phi1 = Phi1)
}

# moments of a density profile given on the basin grid (manuscript Eqs. 9-13)
.moments <- function(rho_z, grid) {
  z <- grid$z; A <- grid$A; V <- grid$V; z_v <- grid$z_v
  rho_hat <- .trapz(z, rho_z * A) / V
  C1 <- .trapz(z, (rho_z - rho_hat) * (z - z_v)   * A) / V
  C2 <- .trapz(z, (rho_z - rho_hat) * (z - z_v)^2 * A) / V
  list(rho_hat = rho_hat,
       Ws      = .g * grid$zhat * C1,
       M1      = .g * C1 / rho_hat,
       M2      = .g * C2 / rho_hat,
       lambda  = C2 / C1)
}

# share of Schmidt stability contributed by statically unstable layers
.inversion_share <- function(rho_z, grid) {
  w <- diff(rho_z) * (head(grid$Phi1, -1) + tail(grid$Phi1, -1)) / 2
  if (sum(abs(w)) == 0) return(NA_real_)
  sum(pmax(-w, 0)) / sum(abs(w))
}

# breaks, labels, colours and shapes of the depth metrics in the plots
.metric_style <- function(show_powerlaw = FALSE) {
  brk  <- c("center_buoyancy", "thermo_depth", "z_lambda")
  labs <- c("center of buoyancy", "thermocline depth", "z[lambda]")
  col  <- c(center_buoyancy = "#D55E00", thermo_depth = "#009E73", z_lambda = "#0072B2")
  shp  <- c(center_buoyancy = 8, thermo_depth = 3, z_lambda = 18)
  if (show_powerlaw) {
    brk  <- c(brk, "z_lambda_pl")
    labs <- c(labs, "z[lambda]~(power~law~b)")
    col  <- c(col, z_lambda_pl = "#CC79A7")
    shp  <- c(shp, z_lambda_pl = 17)
  }
  labs <- parse(text = sub("^(center of buoyancy|thermocline depth)$", "'\\1'", labs))
  list(breaks = brk, labels = labs, colours = col, shapes = shp)
}

# names used in ggplot2 aesthetics (avoid R CMD check notes)
utils::globalVariables(c(
  "x", "y", "n", "L", "L_fit", "panel", "label", "depth", "rho_anom", "metric",
  "z", "date_id", "lake", "in_meta", "b", "n_mid", "three_lambda_H", "curve",
  "datetime", "idx", "shift", "meta_top", "meta_bottom", "logx", "logA",
  "b_lab", "thickness", "M1", "M2", "xmin", "xmax"
))
