# SchmidtR
:busts_in_silhouette: Robert Ladwig  
📎: [Ladwig, Dörnemann & Kirillin, A moment-based inference of lake thermocline depth](https://github.com/robertladwig/GLM_workshop)  
:email:: [rladwig@ecos.au.dk](mailto:rladwig@ecos.au.dk)

SchmidtR is a R-package to calculate the energy-weighted thermocline depth and the energy budget based on the Schmidt stability concept.

Schmidt stability is proportional to the first centered depth moment of a lake's density profile. The ratio of the second to the first moment, λ = M₂/M₁, is a length scale that locates the density gradient. For a power-law basin, A(z) = A₀(1 − z/H)^b, it converts exactly into a thermocline depth for a two-layer profile:

z_λ = H · [(b+2)(b+3)·λ/H + 2] / (b+2)²

SchmidtR estimates the basin shape parameter, computes z_λ for time series of temperature profiles, and compares it with thermocline depth, center of buoyancy and metalimnion extent from [rLakeAnalyzer](https://CRAN.R-project.org/package=rLakeAnalyzer).

## Installation

```r
# install.packages("devtools")
devtools::install_local("path/to/SchmidtR") # local installation
devtools::install_github('https://github.com/robertladwig/SchmidtR')  # from github
library(SchmidtR)
```

## Functions

| Function | Purpose |
|---|---|
| `fit_hypsography()` | Fit b from the hypsographic curve (log-log power law, mean depth, centre of volume) and the effective b_L from synthetic two-layer profiles; `print()`, `summary()`, `plot()` |
| `calc_zlambda()` | Schmidt stability, M₁, M₂, λ and z_λ for every profile, plus rLakeAnalyzer thermocline depth, center of buoyancy and metalimnion top/bottom, with quality flags; `summary()` |
| `calc_moments()` | Centered depth moments M₁ … Mₙ of the density profile up to a user-defined order, and their ratios Mₖ/M₁ |
| `plot_profiles()` | Density profiles offset in time with z_λ, center of buoyancy, thermocline depth and metalimnion (one row per lake) |
| `plot_timeseries()` | Time series of z_λ, center of buoyancy and thermocline depth with the metalimnion as a grey band |
| `simulate_lambda()` | Random three-layer profiles in power-law basins: 3λ/H and M₁, M₂ against thermocline position n |

## Step-by-step workflow

### Step 1: load the package and the dummy data

```r
library(SchmidtR)

head(hyps_powerlaw)      # depth (m), area (m²) of a 20 m paraboloid lake
wtr_powerlaw[1:3, 1:6]   # hourly temperature, rLakeAnalyzer format: datetime + wtr_<depth>
```

### Step 2: characterise the basin

`fit_hypsography()` estimates the basin shape parameter four ways and calibrates b_L, the value used to convert λ into a depth.

```r
fit <- fit_hypsography(hyps_powerlaw$depth, hyps_powerlaw$area, lake = "Power-law lake")
fit            # b estimates, linear law 3λ/H = α_b + β_b n, bounds, classification
plot(fit)      # log-log hypsography and synthetic two-layer λ–n relation
```

For this lake all estimates give b ≈ 1 and the classification is "power law".

### Step 3: one profile

Take a single profile, here 15 July at noon, and run it through `calc_zlambda()`:

```r
one <- wtr_powerlaw[349, ]   # 15 July 2024, 12:00 (row 349)
one$datetime
res_one <- calc_zlambda(one, fit)

res_one[, c("Ws", "M1", "M2", "lambda", "three_lambda_H")]
res_one[, c("z_lambda", "center_buoyancy", "thermo_depth", "meta_top", "meta_bottom")]
res_one[, c("stratified", "inversion_share", "in_bounds", "valid")]
```

What the columns mean:

* `Ws`: Schmidt stability (J m⁻², about 370 here). `M1` = Ws / (mean depth × mean density).
* `M2` = Second moment.
* `lambda` = M₂/M₁ (m) and `three_lambda_H` = 3λ/H (about 0.20).
* `z_lambda`: thermocline depth from λ and b_L (about 6.3 m). The thermocline in this profile sits between 6 and 7 m.
* `center_buoyancy` is shallower here (about 5.2 m) because of the afternoon warming at the surface; `thermo_depth` and the metalimnion come from rLakeAnalyzer.
* `valid` is `TRUE`: the profile is stratified and has no relevant density inversion.

Plot the single profile with its three depth estimates:

```r
plot_profiles(res_one, n_profiles = 1)
```

### Step 4: the full time series

```r
res <- calc_zlambda(wtr_powerlaw, fit)
res                     # 744 hourly profiles
summary(res)            # R², bias and RMSE of z_λ against center of buoyancy and thermocline depth

plot_timeseries(res)                   # z_λ, center of buoyancy, thermocline depth, metalimnion band
plot_profiles(res, n_profiles = 20)    # density profiles offset in time
plot_profiles(res, n_profiles = 20, variable = "temperature")   # same, as temperature
```

### Step 5: compare with a lake that is not a power-law basin

```r
fit_npl <- fit_hypsography(hyps_nonpowerlaw$depth, hyps_nonpowerlaw$area,
                           lake = "Non-power-law lake")
fit_npl                  # b estimates disagree; classification "not power law"
res_npl <- calc_zlambda(wtr_nonpowerlaw, fit_npl)

plot_timeseries(list(res, res_npl))
plot_profiles(list(res, res_npl), n_profiles = 20)
```

For the non-power-law lake, z_λ still follows the thermocline. The `fit_error` element of `fit_npl` shows how far the linear λ–n law is from this basin's exact relation, expressed as a depth error in metres.

### Step 6: theory check by simulation

```r
sim <- simulate_lambda(b = c(0.5, 1, 1.5, 2), n_iter = 1500, seed = 42)
sim                            # fitted vs exact coefficients per b
plot(sim)                      # 3λ/H against n (dashed: exact two-layer law)
plot(sim, which = "moments")   # M₁ and M₂ against n
```

### Step 7: higher-order moments

`calc_moments()` extends the hierarchy to any order n:
Mₖ = g/(ρ̂V) ∫ (ρ − ρ̂)(z − z_v)ᵏ A dz, in m^(k+1) s⁻². The ratios Mₖ/M₁ have units of m^(k−1); M₂/M₁ is λ.

```r
mom <- calc_moments(wtr_powerlaw, fit, order = 5)
head(mom$moments)   # datetime, M1 ... M5
head(mom$ratios)    # datetime, M2_M1 ... M5_M1
```

### Step 8: a real lake, Lake Ravn

`hyps_lakeravn` and `wtr_lakeravn` hold the hypsography and hourly profiles (1–31 August 2026, 18 sensors) of Lake Ravn in rLakeAnalyzer format.

```r
fit_ravn <- fit_hypsography(hyps_lakeravn$depth, hyps_lakeravn$area, lake = "Lake Ravn")
fit_ravn
res_ravn <- calc_zlambda(wtr_lakeravn, fit_ravn)

# z_lambda (from b_L) and z_lambda_pl (from the power-law log-log b)
head(res_ravn[, c("datetime", "z_lambda", "z_lambda_pl", "center_buoyancy", "thermo_depth")])
summary(res_ravn)

plot_timeseries(res_ravn, show_powerlaw = TRUE)
plot_profiles(res_ravn, n_profiles = 20, show_powerlaw = TRUE)
```

`calc_zlambda()` always returns both estimates: `z_lambda`, computed with b_L, and `z_lambda_pl`, computed with b from the power-law fit of the hypsography. `show_powerlaw = TRUE` adds `z_lambda_pl` to the plots.

Expected values (from an equivalent Python calculation):

| | Lake Ravn |
|---|---|
| H, mean depth, centre of volume | 32 m, 16.3 m, 10.8 m |
| b (power law, log-log) | 1.10 (R² 0.985) |
| b from mean depth / centre of volume | 0.96 / 0.97 |
| b_L | 0.91 |
| Classification | power law |
| Valid profiles | 744 of 744 |
| z_λ (b_L) | 8.4–10.1 m |
| z_λ (power-law b) | 7.4–9.2 m |
| z_λ (b_L) vs center of buoyancy | R² 0.65, bias +0.32 m, RMSE 0.62 m |
| z_λ (power-law b) vs center of buoyancy | R² 0.65, bias −0.61 m, RMSE 0.82 m |

In August the thermocline deepens only slowly (about 9 to 10 m), so the R² is lower than over a full season; the hourly variability is mainly short-term (internal waves and daily heating). With the power-law b, z_λ is systematically about 0.9 m shallower than with b_L.

## Input format

Temperature data follow rLakeAnalyzer: a `datetime` column plus one column per sensor named `wtr_<depth>` (e.g. `wtr_0.5`). Hypsography is given as vectors of depth (m, 0 = surface) and area (m²).

## Quality flags in `calc_zlambda()`

* `stratified`: surface − bottom temperature ≥ `strat_dT` (default 1 °C) and surface temperature > `min_surface_T` (default 4 °C).
* `inversion`: share of noise of Schmidt stability contributed by unstable layers > `max_inversion_share` (default 0.1). The theory assumes ∂ρ/∂z ≥ 0.
* `in_bounds`: 3λ/H lies within the theoretical range for b_L.
* `valid`: stratified and not inverted.

## Dummy data

`hyps_powerlaw`, `hyps_nonpowerlaw`, `wtr_powerlaw`, `wtr_nonpowerlaw`: two synthetic 20 m lakes with hourly profiles for July 2024 (deepening thermocline, internal wave, afternoon surface warming, night-time surface inversions every fifth night, a faulty sensor at 12 m on 10–11 July). See `data-raw/make_dummy_data.R`.

`hyps_lakeravn`, `wtr_lakeravn`: measured hypsography and hourly temperature profiles of Lake Ravn for August 2026.


