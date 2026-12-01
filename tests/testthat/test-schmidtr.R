test_that("b_L recovers the exponent of a power-law basin", {
  fit <- fit_hypsography(hyps_powerlaw$depth, hyps_powerlaw$area)
  expect_s3_class(fit, "schmidt_hyps")
  expect_equal(unname(fit$b["b_L"]), 1, tolerance = 0.02)
  expect_equal(unname(fit$b["b_loglog"]), 1, tolerance = 0.02)
  expect_equal(fit$class, "power law")
})

test_that("non-power-law basin is classified as such", {
  fit <- fit_hypsography(hyps_nonpowerlaw$depth, hyps_nonpowerlaw$area)
  expect_false(fit$class == "power law")
})

test_that("z_lambda equals the interface depth for a two-layer profile", {
  fit <- fit_hypsography(hyps_powerlaw$depth, hyps_powerlaw$area)
  d <- seq(0, 20, by = 0.05)
  temp <- ifelse(d < 6, 20, 10)
  wtr <- data.frame(datetime = as.POSIXct("2024-07-01", tz = "UTC"), t(temp))
  names(wtr) <- c("datetime", sprintf("wtr_%.2f", d))
  res <- calc_zlambda(wtr, fit)
  expect_equal(res$z_lambda, 6, tolerance = 0.05)
  expect_true(res$in_bounds)
})

test_that("calc_zlambda runs on the dummy data and respects the bounds", {
  fit <- fit_hypsography(hyps_powerlaw$depth, hyps_powerlaw$area)
  res <- calc_zlambda(wtr_powerlaw[1:48, ], fit)
  expect_s3_class(res, "schmidt_zlambda")
  expect_equal(nrow(res), 48)
  expect_true(all(res$in_bounds[res$valid]))
  expect_true(all(res$z_lambda > 0 & res$z_lambda < fit$H))
})

test_that("simulate_lambda returns one row per simulated profile", {
  sim <- simulate_lambda(b = c(1, 2), n_iter = 50, seed = 1)
  expect_equal(nrow(sim$data), 100)
  expect_equal(nrow(sim$fits), 2)
  expect_s3_class(sim$plot, "ggplot")
  expect_s3_class(plot(sim, which = "moments"), "ggplot")
  expect_true(all(c("M1", "M2") %in% names(sim$data)))
})

test_that("calc_moments agrees with calc_zlambda and returns ratios", {
  fit <- fit_hypsography(hyps_powerlaw$depth, hyps_powerlaw$area)
  w   <- wtr_powerlaw[1:24, ]
  mom <- calc_moments(w, fit, order = 5)
  res <- calc_zlambda(w, fit)
  expect_named(mom, c("moments", "ratios"))
  expect_equal(names(mom$moments), c("datetime", paste0("M", 1:5)))
  expect_equal(names(mom$ratios),  c("datetime", paste0("M", 2:5, "_M1")))
  expect_equal(mom$moments$M1, res$M1, tolerance = 1e-8)
  expect_equal(mom$moments$M2, res$M2, tolerance = 1e-8)
  expect_equal(mom$ratios$M2_M1, res$lambda, tolerance = 1e-8)
})

test_that("Lake Ravn: z_lambda from b_L and from the power-law b", {
  fit <- fit_hypsography(hyps_lakeravn$depth, hyps_lakeravn$area, lake = "Lake Ravn")
  res <- calc_zlambda(wtr_lakeravn[1:48, ], fit)
  expect_true(all(c("z_lambda", "z_lambda_pl") %in% names(res)))
  expect_true(all(is.finite(res$z_lambda_pl)))
  expect_s3_class(plot_timeseries(res, show_powerlaw = TRUE), "ggplot")
  expect_s3_class(plot_profiles(res, n_profiles = 5, show_powerlaw = TRUE), "ggplot")
})

test_that("plot_timeseries returns a ggplot", {
  fit <- fit_hypsography(hyps_powerlaw$depth, hyps_powerlaw$area, lake = "PL")
  res <- calc_zlambda(wtr_powerlaw[1:72, ], fit)
  expect_s3_class(plot_timeseries(res), "ggplot")
})

test_that("plot_profiles returns a ggplot", {
  fit <- fit_hypsography(hyps_powerlaw$depth, hyps_powerlaw$area, lake = "PL")
  res <- calc_zlambda(wtr_powerlaw[1:72, ], fit)
  expect_s3_class(plot_profiles(res, n_profiles = 5), "ggplot")
  expect_s3_class(plot_profiles(res, n_profiles = 5, variable = "temperature"), "ggplot")
})
