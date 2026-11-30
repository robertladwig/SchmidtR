# Generates the dummy datasets in data/.
# The shipped .rda files were produced with an equivalent script (same design,
# different random number generator); re-running this script gives comparable,
# not identical, values. Run from the package root:
#   source("data-raw/make_dummy_data.R")

set.seed(2024)

# ---- hypsographies ------------------------------------------------------------
depth <- 0:20

# (i) power-law basin: paraboloid, A = A0 (1 - z/H)^1
hyps_powerlaw <- data.frame(depth = depth, area = 1e6 * (1 - depth / 20)^1)

# (ii) non-power-law basin: wide shelf down to ~8 m, then a steep deep hole
kd <- c(0, 2, 4, 6, 8, 9, 10, 12, 14, 16, 18, 20)
ka <- c(1e6, 0.97e6, 0.94e6, 0.90e6, 0.85e6, 0.55e6, 0.25e6, 0.18e6, 0.12e6,
        0.07e6, 0.03e6, 0)
hyps_nonpowerlaw <- data.frame(depth = depth, area = approx(kd, ka, xout = depth)$y)

# ---- hourly temperature profiles, 1-31 July ------------------------------------
datetime <- seq(as.POSIXct("2024-07-01 00:00", tz = "UTC"),
                as.POSIXct("2024-07-31 23:00", tz = "UTC"), by = "hour")
sens <- c(0, 0.5, 1, 1.5, 2, 3:20)

make_wtr <- function(h0, h1) {
  tt   <- seq_along(datetime) / 24 - 1 / 24                     # days
  h    <- h0 + (h1 - h0) * tt / 31 + 0.3 * sin(2 * pi * tt / 1.5) # thermocline + internal wave
  Tepi <- 21 + 1.5 * sin(2 * pi * tt / 31)
  hour <- as.integer(format(datetime, "%H"))
  day  <- as.integer(format(datetime, "%d"))
  diur <- 1.5 * pmax(sin(2 * pi * (hour - 8) / 24), 0)           # afternoon surface warming
  m <- t(vapply(seq_along(datetime), function(i) {
    Thyp <- 9.5 - 0.05 * sens
    T <- Thyp + (Tepi[i] - Thyp) * 0.5 * (1 - tanh((sens - h[i]) / 1.0))
    T <- T + diur[i] * exp(-sens / 0.8) + rnorm(length(sens), 0, 0.02)
    if (day[i] %% 5 == 0 && hour[i] >= 2 && hour[i] <= 5)        # night-time surface inversion
      T <- T - 1.0 * exp(-sens / 0.4)
    if (day[i] %in% 10:11) T[sens == 12] <- T[sens == 12] + 0.4  # faulty sensor at 12 m
    round(T, 3)
  }, numeric(length(sens))))
  df <- data.frame(datetime = datetime, m)
  names(df) <- c("datetime", sprintf("wtr_%.1f", sens))
  df
}

wtr_powerlaw    <- make_wtr(5, 9)
wtr_nonpowerlaw <- make_wtr(4, 8)

save(hyps_powerlaw,    file = "data/hyps_powerlaw.rda",    compress = "xz")
save(hyps_nonpowerlaw, file = "data/hyps_nonpowerlaw.rda", compress = "xz")
save(wtr_powerlaw,     file = "data/wtr_powerlaw.rda",     compress = "xz")
save(wtr_nonpowerlaw,  file = "data/wtr_nonpowerlaw.rda",  compress = "xz")
