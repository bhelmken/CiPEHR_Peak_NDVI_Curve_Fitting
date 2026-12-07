#############################################    Ben Helmken Fall 2026   ##############################################
#########################################    Fitting and Gap filling Peak NDVI   #########################################
 
# load libraries
library(dplyr)
library(tidyr)
library(purrr)
library(ggplot2)
library(lubridate)
library(tibble)

# reset environment
rm(list=ls())

# Avoid masking important library commands
library(conflicted)
conflicts_prefer(
  dplyr::select, 
  dplyr::filter, 
  dplyr::mutate, 
  dplyr::arrange, 
  dplyr::summarise,
  dplyr::summarize,
  dplyr::count, 
  dplyr::rename, 
  lubridate::yday
)

## GOAL: Fit curves to estimate peak ndvi in a standardized way for each year
## in years with too few data, gap fill using adjacent year's to estimate parameters

##############################################   Directories    ################################################################

dir <- "/Volumes/shared/CEFNS/BIO/ECOSS/Schuur Lab/2020 New_Shared_Files"
localDir <- "/Users/benhelmken/Desktop"

##############################################   Import Data    ################################################################

ndvi_all <- read.csv(file.path(dir, "DATA/CiPEHR & DryPEHR/NDVI/2026/EML_AK_CiPEHR_NDVI_2009_2026.csv")) |> 
  mutate(date = as.Date(date)) |> 
  ## NOTE
  ## For 2013 there are 8 duplicates, first duplicate ndvi matches original excel sheet,
  ## For 2019 there is 1 duplicate,  first duplicate ndvi matches original excel sheet,
  #
  # deleting 9 second duplicates for analysis, not a long-term solution...
  dplyr::distinct(dplyr::across(dplyr::all_of(c("year", "fence", "SW", "WW", "plot", "date"))), .keep_all = TRUE)

####################### Gap Fill ######################################################################
# Visualize Raw Data
ndvi_curves <- ggplot(ndvi_all, aes(x = date, y = ndvi, color = treatment)) +
  geom_point(alpha = 0.7) +
  facet_wrap(~ year, scales = "free_x") +
  labs(
    x = "Date",
    y = "NDVI",
    color = "Treatment",
    title = "NDVI by Treatment and Year") +
  theme_bw()
ndvi_curves

## MISSING DATA
# 2009 - One week of data in September, unusable and unfillable
# 2012 - missing July-September, with one date in late September
# 2016 - 3 weeks in June due to calibration error, not an issue for determining peak
# 2019 - 9 weeks sampled, only small subset of plots, peak captured but likely over estimated
# 2022 - 4 weeks sampled, all plots each week, peak likely not captured, under estimated
# All other years have sufficient data but many are sampled differently 
# some years, all 48 plots were sampled each week, some years 24 were one week and the other half the next

## GOAL: 
# Determine standardized fitted peak peak ndvi values and gap fill when needed to compare peak greenness across years

## Process:
# Number code dates 1-365 to allow for regression fitting
# Do not gap fill 4_6 or 4_7 when they are flooded (2016 onward), when they become flooded they no longer follow a parabola.
# Use adjacent years, to determine a best fit parabola ax^2 + bx + c shape for each plot in a year
# Fit the coefficient "a" using all data in a year, allow "b" and "c" to change with the year/plot to allow for 
# weather/conditions across years and plots within a year

# Determine the fitted peak ndvi value and date for each plot
# By end each plot (except flooded ones) should have a fitted peak value, "a" coefficient, and R^2 for the fit
# Carry out gap fill diagnostics to visualize how different fitted/filled peaks are from observed peaks

## NOTE: using fitted peaks instead of observed peaks accounts for differences in sampling frequency across the time series
# fitted peaks are not comparable to observed peaks because the nature of least squares regression fitting method results in underestimated observed peak
# CAN compare gap filled peaks to fitted peaks across years, CANNOT COMPARE gap filled peaks to observed peaks across years

############################################################################
# Fitting NDVI peaks by plot x year + gap-fill workflow
#
# HOW THIS PART OF THE SCRIPT IS ORGANISED (run top to bottom the first time)
#   Part A  Settings and prep           bad years, flooded plots, season, min points
#   Part B  Fit the well-sampled years  builds data frame peaks_good with fitted peaks
#   Part C  Diagnostics for those fits  judge the fitted peaks before any gap filling
#   Part D  Gap-fill workflow           functions defined once, reused for every year
#   Part E  Fill years                  one short block per year (2022 and 2012 are below)
#   Part F  Save
#
# THE DATA FRAMES
#   ndvi_all      every visit (raw data plus doy, doy_c, plot_id)
#   peaks_good    ndvi_all rows of the well-sampled years + the peak columns below
#   filled_years  the single-year gap-filled data frames committed so far
#   ndvi_peaks    peaks_good + filled_years = the final full data frame
#
# PEAK COLUMNS (repeated on every visit of a plot-year)
#   obs_peak, obs_peak_date                 highest measured ndvi of the plot-year
#   fit_peak, fit_peak_date, fit_peak_doy   vertex of that plot-year's parabola
#   obs_minus_fit                           obs_peak - fit_peak (positive = observed above fitted)
#   r2, fit_a                               R^2 and curvature of the parabola
#   fit_flag                                why a fit is odd or missing ("fit estimated from donors", "imputed from reference plots", "insufficient", "flooded")
#   peak_gapfilled                              TRUE where fit_peak came from the gap-fill workflow
#   Flooded plots (exclude_ids, from exclude_from on): not fitted, gapsfilled FALSE.
#
# THE MODEL (unchanged)
#   ndvi = a*x^2 + b*x + c, with x = DOY - 200; peak = vertex of the parabola
#   Well-sampled year : ONE curvature "a" per year from all its plots, then b and c for each plot
#   Gap fill          : "a" from ALL plots and dates in the donor years, then b and c fit to each
#                       target-year plot by least squares
#
# SAFE TO RE-RUN
#   Every function below returns a result and changes nothing, except commit_year(), which
#   replaces the year it is given. Re-run any block in any order:
#     - Parts A-C only rebuild peaks_good; gap-filled years kept in filled_years are re-attached
#       to ndvi_peaks automatically (if you changed a setting, re-run the Part E blocks too).
#     - Filling a new year never needs Part B again.
############################################################################


# =========================================== PART A: SETTINGS AND PREP ===============================================================

# ---- A1. Settings -------------------------------------------------------------
bad_years    <- c(2009, 2012, 2019, 2022)  # NOT sufficiently sampled (see MISSING DATA above);
# every other year in the data is fitted in Part B
exclude_ids  <- c("4_6", "4_7")                  # flooded plots: not fitted from "exclude_from" on,
exclude_from <- 2016                             # fit_peak is left NA
season       <- c(121, 304)                      # May 1 - Oct 31 (DOY): fitted vertices outside window flagged, curves drawn across it
min_points   <- 4                                # fewest visits needed to fit a plot-year
center_doy   <- 200                              # DOY is centered on this so the quadratic is well scaled
default_periods <- list(early = 2011:2013, during = 2020:2022, after = 2023:2025)  # for hold-out tests

# ---- A2. Prep ------------------------------------------------------------------
# Check for duplicates
ndvi_all |> count(year, fence, plot, date) |> filter(n > 1) 

ndvi_all <- ndvi_all |>
  distinct(year, fence, plot, date, .keep_all = TRUE) |>      # remove duplicates
  mutate(doy = yday(date), doy_c = doy - center_doy,
         plot_id = paste(fence, plot, sep = "_"))
  
  good_years <- setdiff(sort(unique(ndvi_all$year)), bad_years)

# How well was each year sampled? Use this to decide what belongs in bad_years.
sampling_summary <- ndvi_all |> filter(!is.na(ndvi)) |>
  group_by(year, plot_id) |>
  summarise(visits = n(), first_doy = min(doy), last_doy = max(doy), .groups = "drop") |>
  group_by(year) |>
  summarise(n_plots = n(), median_visits = median(visits), min_visits = min(visits),
            first_doy = min(first_doy), last_doy = max(last_doy), .groups = "drop") |>
  mutate(status = if_else(year %in% good_years, "good", "bad"))
print(sampling_summary, n = Inf)




# ==================================== PART B: FIT THE WELL-SAMPLED YEARS =========================================

# ---- B1. Fitting functions (same method as before) ----------------------------
drop_flooded <- function(df) filter(df, !(plot_id %in% exclude_ids & year >= exclude_from))

# Shared curvature a: within each plot-year remove its own intercept and slope,
# then regress what is left of ndvi on what is left of doy^2.
estimate_a <- function(d) {
  d <- d |> group_by(plot_id, year) |> filter(n() >= min_points) |> ungroup()
  if (nrow(d) == 0) return(NA_real_)
  d <- d |> group_by(plot_id, year) |>
    mutate(y_r  = resid(lm(ndvi ~ doy_c)),
           x2_r = resid(lm(I(doy_c^2) ~ doy_c))) |> ungroup()
  sum(d$x2_r * d$y_r) / sum(d$x2_r^2)
}

# One plot-year: fit b and c with curvature a fixed; return peak, vertex date, R^2
fit_plot_year <- function(df, a) {
  out <- tibble(fit_a = a, fit_peak = NA_real_, fit_peak_doy = NA_real_,
                r2 = NA_real_, fit_flag = NA_character_)
  if (nrow(df) < min_points || n_distinct(df$doy) < 3)
    return(mutate(out, fit_flag = "too few points"))
  if (!is.finite(a) || a >= 0)
    return(mutate(out, fit_flag = "curvature not concave-down"))
  
  m  <- lm(ndvi ~ doy_c + offset(a * doy_c^2), data = df)
  b  <- unname(coef(m)["doy_c"]); c0 <- unname(coef(m)["(Intercept)"])
  fit_vals <- c0 + b * df$doy_c + a * df$doy_c^2
  doy_peak <- -b / (2 * a) + center_doy
  mutate(out,
         fit_peak     = c0 - b^2 / (4 * a),
         fit_peak_doy = doy_peak,
         r2           = 1 - sum((df$ndvi - fit_vals)^2) / sum((df$ndvi - mean(df$ndvi))^2),
         fit_flag     = if (doy_peak < season[1] || doy_peak > season[2]) "vertex outside season"
         else NA_character_)
}

# Well-sampled years: each year gets its own a, then every plot in it gets its own b and c
fit_all_years <- function(data, years) {
  map_dfr(years, \(y) {
    d <- data |> filter(year == y, !is.na(ndvi)) |> drop_flooded()
    a <- estimate_a(d)
    d |> group_by(plot_id) |>
      group_modify(\(.x, .y) fit_plot_year(.x, a)) |> ungroup() |>
      mutate(year = as.integer(y), .before = 1)
  })
}

# Gap fill: a from ALL plots and dates in donor_years, fit onto every plot of target_year.
# Returns one row per plot: year, plot_id, fit_a, fit_peak, fit_peak_doy, r2, fit_flag
donor_flag <- "fit estimated with adjacent years"

gap_fill <- function(data, target_year, donor_years) {
  donors <- data |> filter(!is.na(ndvi), year %in% donor_years) |> drop_flooded()
  a <- estimate_a(donors)
  if (!is.finite(a) || a >= 0) stop("donor curvature is not concave-down: check donor_years")
  data |> filter(!is.na(ndvi), year == target_year) |> drop_flooded() |>
    group_by(plot_id) |>
    group_modify(\(.x, .y) fit_plot_year(.x, a)) |> ungroup() |>
    mutate(year = as.integer(target_year), .before = 1,
           # label successful fits keeping any existing warning
           fit_flag = case_when(is.na(fit_peak) ~ fit_flag,
                                is.na(fit_flag) ~ donor_flag,
                                TRUE            ~ paste(donor_flag, fit_flag, sep = "; ")))
}


# ---- B2. Turn a fit table into a data frame with all the peak columns ----------
# Highest measured ndvi (and its date) of every plot-year in `data`
observed_peaks <- function(data) {
  data |> filter(!is.na(ndvi)) |> group_by(year, plot_id) |>
    summarise(obs_peak = max(ndvi), obs_peak_date = date[which.max(ndvi)], .groups = "drop")
}

# Visit rows of `years` + observed peak + fitted peak columns.
#   fit_tbl      one row per plot-year: year, plot_id, fit_a, fit_peak, fit_peak_doy, r2, fit_flag
#   peak_gapfill TRUE for the gap-fill workflow, FALSE for the well-sampled years
build_peak_df <- function(data, fit_tbl, years, peak_gapfill) {
  need <- c("year", "plot_id", "fit_a", "fit_peak", "fit_peak_doy", "r2", "fit_flag")
  stopifnot("fit table is missing columns" = all(need %in% names(fit_tbl)),
            "fit table has duplicate plot-years" = !anyDuplicated(fit_tbl[c("year", "plot_id")]))
  data |>
    filter(year %in% years) |>
    left_join(observed_peaks(data), by = c("year", "plot_id")) |>
    left_join(select(fit_tbl, all_of(need)), by = c("year", "plot_id")) |>
    mutate(
      peak_gapfill  = .env$peak_gapfill & !is.na(fit_peak),
      # flooded plots are not fitted: fit_peak stays NA, their observed peak is kept in obs_peak
      fit_flag      = if_else(plot_id %in% exclude_ids & year >= exclude_from,
                              "seasonaly flooded plot: not fitted", fit_flag),
      fit_peak_date = make_date(year, 1, 1) + round(fit_peak_doy) - 1,
      obs_minus_fit = obs_peak - fit_peak) |>
    relocate(obs_peak, obs_peak_date, fit_peak, fit_peak_date, fit_peak_doy, obs_minus_fit,
             r2, fit_a, fit_flag, peak_gapfill, .after = ndvi)
}

# Full data frame = well-sampled years + gap-filled years
assemble_peaks <- function(good_df, filled_df) {
  bind_rows(good_df, filled_df) |> arrange(year, date, fence, plot)
}

# ---- B3. Fit the well-sampled years (run once) ----------------------------------
fit_tbl_good <- fit_all_years(ndvi_all, good_years)
peaks_good   <- build_peak_df(ndvi_all, fit_tbl_good, years = good_years, peak_gapfill = FALSE)

fit_tbl_good |> distinct(year, fit_a)       # curvature by year (should be similar)
count(fit_tbl_good, fit_flag, sort = TRUE)  # odd or unfittable plot-years

# gap-filled years are kept here so re-running this part never loses them
if (!exists("filled_years")) filled_years <- peaks_good[0, ]
ndvi_peaks <- assemble_peaks(peaks_good, filled_years)



# ================================== PART C: DIAGNOSTICS FOR THE FITTED YEARS =======================================

# ---- C1. Plot helpers (each takes a one-row-per-plot-year table `pts`) ----------
make_peak_pts <- function(df) {
  distinct(df, year, plot_id, treatment, obs_peak, obs_peak_date, fit_peak, fit_peak_date,
           fit_peak_doy, fit_a, obs_minus_fit, r2, fit_flag, peak_gapfill)
}

# Weekly NDVI by year (faint dots) with each plot-year's peak on top (circles; triangles = gap-filled)
plot_peaks_ts <- function(pts, peak_col = "fit_peak", date_col = "fit_peak_date", years = NULL,
                          title = "Weekly NDVI + fitted peaks (triangles = gap-filled)") {
  pk <- filter(pts, !is.na(.data[[peak_col]]), !is.na(.data[[date_col]]))
  if (!is.null(years)) pk <- filter(pk, year %in% years)
  wk <- filter(ndvi_all, !is.na(ndvi), year %in% unique(pk$year))
  ggplot() +
    geom_point(data = wk, aes(date, ndvi, color = treatment), alpha = 0.3, size = 0.8) +
    geom_point(data = pk, aes(.data[[date_col]], .data[[peak_col]], fill = treatment, shape = peak_gapfill),
               color = "black", size = 2.4) +
    scale_shape_manual(values = c(`FALSE` = 21, `TRUE` = 24), name = "Gap-filled") +
    facet_wrap(~ year, scales = "free_x") +
    labs(x = "Date", y = "NDVI", color = "Treatment", fill = "Treatment", title = title) +
    theme_bw()
}

# Observed vs fitted peak, 1:1 line (fitted plot-years only; flooded plots have no fit_peak and drop out)
plot_11 <- function(pts, years = NULL) {
  d <- filter(pts, !is.na(fit_a), !is.na(fit_peak), !is.na(obs_peak))
  if (!is.null(years)) d <- filter(d, year %in% years)
  ggplot(d, aes(obs_peak, fit_peak, color = peak_gapfill)) +
    geom_abline(slope = 1, intercept = 0, linetype = 2) +
    geom_point(alpha = 0.8) + coord_equal() + facet_wrap(~ year) +
    scale_color_manual(values = c(`FALSE` = "grey30", `TRUE` = "red"), name = "Gap-filled") +
    labs(x = "Observed peak NDVI", y = "Fitted peak NDVI",
         title = "Observed vs fitted peaks (dashed = 1:1)") +
    theme_bw()
}

# R^2 and curvature "a" for every fitted plot-year, by year
plot_fit_quality <- function(pts) {
  d <- pts |> filter(!is.na(fit_a), !is.na(r2)) |>
    select(year, plot_id, peak_gapfill, `R-squared` = r2, `curvature a` = fit_a) |>
    pivot_longer(c(`R-squared`, `curvature a`), names_to = "metric", values_to = "value")
  ggplot(d, aes(factor(year), value, color = peak_gapfill)) +
    geom_jitter(width = 0.15, alpha = 0.6) +
    scale_color_manual(values = c(`FALSE` = "grey30", `TRUE` = "red"), name = "Gap-filled") +
    facet_wrap(~ metric, ncol = 1, scales = "free_y") +
    labs(x = "Year", y = NULL, title = "Fit quality by year") +
    theme_bw()
}

# Parabolas over the data for chosen plot-years. sel = any data frame with year and plot_id.
# donor_years (optional, one target year only) draws the donor years' points in grey.
plot_fits <- function(pts, sel, donor_years = NULL) {
  sel  <- sel |> distinct(year, plot_id) |> mutate(lab = paste0(plot_id, " (", year, ")"))
  info <- pts |> inner_join(sel, by = c("year", "plot_id")) |>
    filter(!is.na(fit_a), !is.na(fit_peak_doy))
  curves <- info |> select(lab, fit_a, fit_peak_doy, fit_peak) |>
    crossing(doy = season[1]:season[2]) |>
    mutate(ndvi = fit_a * (doy - fit_peak_doy)^2 + fit_peak)
  dat <- ndvi_all |> filter(!is.na(ndvi)) |> inner_join(sel, by = c("year", "plot_id"))
  g <- ggplot()
  if (!is.null(donor_years) && n_distinct(sel$year) == 1) {
    don <- ndvi_all |> filter(!is.na(ndvi), year %in% donor_years) |>
      inner_join(distinct(sel, plot_id, lab), by = "plot_id")
    g <- g + geom_point(data = don, aes(doy, ndvi), color = "grey70", size = 0.8)
  }
  g + geom_point(data = dat, aes(doy, ndvi), color = "black") +
    geom_line(data = curves, aes(doy, ndvi), color = "red") +
    facet_wrap(~ lab) +
    labs(x = "DOY", y = "NDVI",
         title = "Black = that year's visits, grey = donor years, red = fitted parabola") +
    theme_bw()
}

# Fitted peaks by year, all plots (boxes), triangles = gap-filled
plot_peaks_by_year <- function(pts) {
  ggplot(filter(pts, !is.na(fit_peak)), aes(factor(year), fit_peak)) +
    geom_boxplot(outlier.shape = NA, fill = NA, color = "grey40") +
    geom_jitter(aes(color = treatment, shape = peak_gapfill), width = 0.15, alpha = 0.7, size = 1.8) +
    scale_shape_manual(values = c(`FALSE` = 16, `TRUE` = 17), name = "Gap-filled") +
    labs(x = "Year", y = "Fitted peak NDVI", color = "Treatment",
         title = "Fitted peaks by year (triangles = gap-filled)") +
    theme_bw()
}

# ---- C2. Look at the well-sampled years ----------------------------------------
pts_good <- make_peak_pts(peaks_good)
plot_peaks_ts(pts_good)                                   # weekly data + fitted peaks, every good year
plot_peaks_ts(pts_good, "obs_peak", "obs_peak_date",
              title = "Weekly NDVI + observed peaks")      # same, observed peaks
plot_11(pts_good)                                         # observed vs fitted: what a normal gap looks like
plot_fit_quality(pts_good)                                # R^2 and curvature by year
plot_fits(pts_good, slice_min(filter(pts_good, !is.na(r2)), r2, n = 12, with_ties = FALSE))  # 12 worst fits


# =========================== PART D: GAP-FILL WORKFLOW ===========================================
# WHAT THE WORKFLOW DOES, IN ORDER  gap_fill_workflow(target_year, donor_years, ...)
#   1. Checks the years.
#   2. Fits: method() trains on donor_years (default gap_fill(): curvature a from all plots and
#      dates in the donor years) and fits that a to each target-year plot.
#   3. Builds the SINGLE-YEAR data frame (same columns as ndvi_peaks) - this is what it returns.
#   4. Diagnostics: counts and flags, weekly data + filled peaks, 1:1 plot, parabolas of flagged
#      plots, and the filled year next to the well-sampled years.
#   5. Hold-out test (holdout = TRUE): each held-out good year is thinned to the target year's
#      visit dates and gap-filled with the same method; its peaks are compared with that year's
#      full-data fitted peaks. Two donor schemes: "period" (other good years of the held-out year's
#      period, taken from `periods`) and "wide" (all other good years).
#        err_fill       filled peak - fitted peak from the full data (bias and RMSE)
#        err_naive      thinned observed max - fitted peak from the full data (do-nothing baseline)
#        obs_minus_fill full-data observed max - filled peak
#      The hold-out table is kept on the result: attr(res, "holdout").
#   Then commit_year(res) adds the year to the full data frame.
#
# A DIFFERENT METHOD FOR A DIFFERENT YEAR: write
#   my_method <- function(data, target_year, donor_years) { ... }
# returning one row per plot with year, plot_id, fit_a, fit_peak, fit_peak_doy, r2, fit_flag,
# then gap_fill_workflow(..., method = my_method). Nothing else changes.



## Preparing for hold out test
# Keep the visit closest to each target-year sampling DOY for every plot
subsample_to_doys <- function(df, doys, tol = 4) {
  df |> filter(!is.na(ndvi)) |> group_by(plot_id) |>
    group_modify(\(.x, .y) {
      idx <- map_int(doys, \(d) {
        i <- which.min(abs(.x$doy - d))
        if (length(i) == 1 && abs(.x$doy[i] - d) <= tol) i else NA_integer_
      })
      .x[unique(idx[!is.na(idx)]), ]
    }) |> ungroup()
}

holdout_test <- function(target_year, periods = default_periods, test_years = NULL,
                         method = gap_fill, tol = 4) {
  doys <- ndvi_all |> filter(year == target_year, !is.na(ndvi)) |> distinct(doy) |> pull(doy)
  if (is.null(test_years)) test_years <- intersect(unlist(periods), good_years)
  test_years <- setdiff(intersect(test_years, good_years), target_year)
  period_of  <- function(y) {
    p <- names(periods)[map_lgl(periods, \(x) y %in% x)]
    if (length(p) > 0) p[1] else NA_character_
  }
  schemes <- list(
    period = function(y) setdiff(intersect(unlist(periods[map_lgl(periods, \(x) y %in% x)]), good_years), y),
    wide   = function(y) setdiff(good_years, y))
  truth_all <- make_peak_pts(peaks_good) |>
    distinct(year, plot_id, obs_peak, full_fit_peak = fit_peak)
  
  imap_dfr(schemes, \(f, nm) map_dfr(test_years, \(y) {
    donors <- f(y)
    if (length(donors) == 0) return(NULL)
    thin  <- subsample_to_doys(filter(ndvi_all, year == y), doys, tol)
    test  <- bind_rows(filter(ndvi_all, year %in% donors), thin)
    truth <- truth_all |> filter(year == y) |> select(-year)
    res <- tryCatch(method(test, y, donors), error = function(e) {
      warning("hold-out ", y, " (", nm, "): ", conditionMessage(e)); NULL })
    if (is.null(res)) return(NULL)
    res |>
      select(plot_id, year, fill_peak = fit_peak, fill_flag = fit_flag) |>
      left_join(summarise(group_by(thin, plot_id), thin_obs_peak = max(ndvi)), by = "plot_id") |>
      left_join(truth, by = "plot_id") |>
      mutate(scheme = nm, period = period_of(y), n_donors = length(donors),
             err_fill       = fill_peak - full_fit_peak,
             err_naive      = thin_obs_peak - full_fit_peak,
             obs_minus_fill = obs_peak - fill_peak)
  }))
}

holdout_summary <- function(val) {
  ok   <- filter(val, !is.na(fill_peak), !is.na(full_fit_peak))
  smry <- function(g) summarise(g, n = n(), bias_fill = mean(err_fill),
                                rmse_fill = sqrt(mean(err_fill^2)), rmse_naive = sqrt(mean(err_naive^2)),
                                obs_minus_fill = mean(obs_minus_fill, na.rm = TRUE), .groups = "drop")
  list(overall = smry(group_by(ok, scheme)),
       by_year = smry(group_by(ok, scheme, period, year)))
}

plot_holdout <- function(val) {
  ggplot(filter(val, !is.na(fill_peak), !is.na(full_fit_peak)), aes(full_fit_peak, fill_peak)) +
    geom_abline(slope = 1, intercept = 0, linetype = 2) + geom_point(alpha = 0.7) +
    facet_grid(scheme ~ year) +
    labs(x = "Fitted peak from the year's full data", y = "Gap-filled peak (thinned data)",
         title = "Hold-out test of the gap fill") +
    theme_bw()
}

gap_fill_workflow <- function(target_year, donor_years, periods = default_periods,
                              test_years = NULL, holdout = TRUE, method = gap_fill) {
  # 1. checks
  stopifnot("target_year has no rows in ndvi_all" = target_year %in% ndvi_all$year,
            "every donor year must be in ndvi_all" = all(donor_years %in% ndvi_all$year))
  if (target_year %in% good_years)
    stop(target_year, " is a well-sampled year and already has fitted peaks (Part B). ",
         "Add it to bad_years and re-run Parts A-B only if you really want to gap-fill it.")
  if (!all(donor_years %in% good_years))
    warning("donor_years not in good_years: ", paste(setdiff(donor_years, good_years), collapse = ", "))
  
  # 2. fit, 3. single-year data frame
  fill_tbl <- method(ndvi_all, target_year, donor_years)
  stopifnot("the method returned no rows" = nrow(fill_tbl) > 0)
  year_df <- build_peak_df(ndvi_all, fill_tbl, years = target_year, peak_gapfill = TRUE)
  pts     <- make_peak_pts(year_df)
  filled  <- filter(pts, peak_gapfill)
  
  # 4. diagnostics
  cat("\n=== Gap fill of", target_year, "from donor years", paste(donor_years, collapse = ", "), "===\n")
  print(count(pts, peak_gapfill, fit_flag))
  good_a <- peaks_good |> distinct(year, fit_a) |> filter(!is.na(fit_a)) |> pull(fit_a)
  cat("Donor curvature a:", signif(unique(na.omit(fill_tbl$fit_a)), 3))
  if (length(good_a) > 0) cat("  | well-sampled years' a range:", signif(range(good_a), 3))
  cat("\n", sum(filled$obs_minus_fit > 0, na.rm = TRUE), "of", nrow(filled),
      "filled plots have an observed peak above the filled peak\n")
  print(plot_peaks_ts(pts, title = paste(target_year, "weekly NDVI + fitted peaks")))
  print(plot_11(pts))
  problem <- filter(filled, !is.na(fit_flag), fit_flag != donor_flag)   # flagged beyond the donor label
  sel <- head(filter(if (nrow(problem) > 0) problem else filled, !is.na(fit_peak)), 12)
  if (nrow(sel) > 0) print(plot_fits(pts, sel, donor_years))
  print(plot_peaks_by_year(bind_rows(make_peak_pts(peaks_good), pts)))
  
  # 5. hold-out test
  if (holdout) {
    val <- holdout_test(target_year, periods, test_years, method)
    if (nrow(val) > 0) {
      hs <- holdout_summary(val)
      cat("\nHold-out test (good years thinned to ", target_year, "'s visit dates):\n", sep = "")
      print(hs$overall)
      print(hs$by_year, n = Inf)
      print(plot_holdout(val))
    }
    attr(year_df, "holdout") <- val
  }
  year_df
}

# Add a single-year data frame to the full data frame (re-committing a year replaces it)
commit_year <- function(year_df) {
  y <- unique(year_df$year)
  stopifnot("year_df must hold exactly one year" = length(y) == 1,
            "year_df columns differ from ndvi_peaks" = setequal(names(year_df), names(peaks_good)))
  if (y %in% peaks_good$year) stop(y, " is a well-sampled year; it is already in ndvi_peaks.")
  filled_years <<- bind_rows(filter(filled_years, year != y), year_df)
  ndvi_peaks   <<- assemble_peaks(peaks_good, filled_years)
  message("Year ", y, " committed. ndvi_peaks now holds years: ",
          paste(sort(unique(ndvi_peaks$year)), collapse = ", "))
  invisible(ndvi_peaks)
}

# =========================== FILL FROM A REFERENCE SUBSET OF PLOTS (2019) ====================
# WHEN TO USE: a year where only a SUBSET of plots was sampled through the season, so most plots have no
# data of their own (2019: 11 usable plots, 8 warming / 3 control, no plots in fences 1-2). The date-based
# gap_fill() cannot help: there is nothing to fit for the unmeasured plots.
#
# WHAT IT DOES (method "delta_add", chosen as best method)
#   1. Reference plots = plots with >= ref_min_visits visits in target_year (flooded plots dropped).
#      They are fitted like any other plot (fixed curvature a, own b and c) -> own fit_peak / fit_peak_doy.
#   2. In each donor year (well-sampled), every plot's fitted value minus the mean of the SAME reference
#      plots' fitted values that year = the plot's offset from the reference mean. Offsets are averaged
#      over the donor years.
#   3. Unmeasured plot = target-year reference mean + its average offset. Done separately for fit_peak
#      and fit_peak_doy. No curve is fitted for these plots: fit_a and r2 are NA.
#   4. Plots with no visits at all in target_year get ONE placeholder row (ndvi = NA, date = NA) so they
#      exist in the visit-level data frame and carry their imputed peak.
#
# FLAGS  (use them for analysis with and without the imputed plots)
#   peak_gapfill = TRUE  for every plot with a fit_peak (reference plots AND imputed plots)
#   fit_flag     = "imputed from reference plots"   the unmeasured, imputed plots
#                  NA (or the usual fit flag)       reference plots (own fit)
#                  "not imputed: no donor values"   plot missing in every donor year
#   Flooded plots (exclude_ids): handled by build_peak_df() as always (not fitted, observed peak kept).
#
# Returns a single-year data frame for commit_year(), like gap_fill_workflow().
imputed_flag <- "imputed from reference plots"

fill_from_reference <- function(target_year, donor_years, ref_min_visits = 6,
                                a_source = c("own", "donors")) {
  a_source <- match.arg(a_source)   # "own": a from the reference plots; "donors": a from the donor years
  
  # 1. checks
  stopifnot("target_year has no rows in ndvi_all" = target_year %in% ndvi_all$year,
            "every donor year must be a well-sampled year" = all(donor_years %in% good_years))
  if (target_year %in% good_years)
    stop(target_year, " is a well-sampled year and already has fitted peaks (Part B).")
  
  # 2. plots (flooded plots are never reference or imputed plots)
  plot_info <- ndvi_all |> group_by(plot_id) |>
    summarise(fence = dplyr::first(fence), plot = dplyr::first(plot), SW = dplyr::first(SW),
              WW = dplyr::first(WW), treatment = dplyr::first(treatment), .groups = "drop")
  flooded_ids <- if (target_year >= exclude_from) exclude_ids else character(0)
  all_ids     <- setdiff(plot_info$plot_id, flooded_ids)
  
  # 3. fit the reference plots
  d_tgt <- ndvi_all |> filter(year == target_year, !is.na(ndvi), plot_id %in% all_ids)
  cand  <- d_tgt |> count(plot_id) |> filter(n >= ref_min_visits) |> pull(plot_id)
  a_own <- estimate_a(filter(d_tgt, plot_id %in% cand))
  a_don <- estimate_a(drop_flooded(filter(ndvi_all, !is.na(ndvi), year %in% donor_years)))
  a     <- if (a_source == "own") a_own else a_don
  
  fit_ref <- d_tgt |> filter(plot_id %in% cand) |>
    group_by(plot_id) |>
    group_modify(\(.x, .y) fit_plot_year(.x, a)) |> ungroup() |>
    mutate(year = as.integer(target_year), .before = 1)
  ref_ids <- fit_ref |> filter(!is.na(fit_peak)) |> pull(plot_id)   # reference plots that fitted
  stopifnot("fewer than 3 reference plots could be fitted" = length(ref_ids) >= 3)
  
  # 4. offsets from the donor years -> imputed value for every plot
  don <- peaks_good |>
    filter(year %in% donor_years, plot_id %in% all_ids, !is.na(fit_peak)) |>
    distinct(year, plot_id, fit_peak, fit_peak_doy)
  
  impute_one <- function(value) {   # value = "fit_peak" or "fit_peak_doy"
    ref_mean_t <- mean(fit_ref[[value]][fit_ref$plot_id %in% ref_ids])
    offsets <- don |> group_by(year) |>
      mutate(rel = .data[[value]] - mean(.data[[value]][plot_id %in% ref_ids])) |>
      ungroup() |> group_by(plot_id) |>
      summarise(rel = mean(rel), .groups = "drop")
    tibble(plot_id = all_ids) |> left_join(offsets, by = "plot_id") |>
      transmute(plot_id, est = ref_mean_t + rel)
  }
  
  # 5. fit table in the format build_peak_df() expects (one row per non-flooded plot)
  fill_tbl <- tibble(plot_id = all_ids) |>
    left_join(rename(impute_one("fit_peak"),     imp_peak = est), by = "plot_id") |>
    left_join(rename(impute_one("fit_peak_doy"), imp_doy  = est), by = "plot_id") |>
    left_join(select(fit_ref, plot_id, own_peak = fit_peak, own_doy = fit_peak_doy,
                     own_r2 = r2, own_flag = fit_flag), by = "plot_id") |>
    mutate(is_ref = plot_id %in% ref_ids) |>
    transmute(year = as.integer(target_year), plot_id,
              fit_a        = if_else(is_ref, a, NA_real_),
              fit_peak     = if_else(is_ref, own_peak, imp_peak),
              fit_peak_doy = if_else(is_ref, own_doy, imp_doy),
              r2           = if_else(is_ref, own_r2, NA_real_),
              fit_flag     = case_when(is_ref ~ own_flag,
                                       !is.na(imp_peak) ~ imputed_flag,
                                       TRUE ~ "not imputed: no donor values"))
  
  # 6. placeholder rows for plots with no visit at all in target_year
  has_rows  <- ndvi_all |> filter(year == target_year) |> distinct(plot_id) |> pull(plot_id)
  new_rows  <- plot_info |> filter(!(plot_id %in% has_rows)) |>
    mutate(year = as.integer(target_year), ndvi = NA_real_)
  if ("ndvi_note" %in% names(ndvi_all) && is.character(ndvi_all$ndvi_note))
    new_rows <- mutate(new_rows, ndvi_note = "no visits this year: row added to carry the imputed peak")
  data_t  <- bind_rows(ndvi_all, new_rows)
  
  # 7. single-year data frame (same columns as ndvi_peaks)
  year_df <- build_peak_df(data_t, fill_tbl, years = target_year, peak_gapfill = TRUE)
  pts     <- make_peak_pts(year_df)
  
  # 8. diagnostics
  cat("\n=== Reference-plot fill of", target_year, "from donor years",
      paste(donor_years, collapse = ", "), "===\n")
  cat(length(ref_ids), "reference plots fitted;", sum(pts$fit_flag %in% imputed_flag, na.rm = TRUE),
      "plots imputed;", new_rows |> nrow(), "placeholder rows added\n")
  cat("Curvature a: reference plots", signif(a_own, 3), "| donor years", signif(a_don, 3),
      "| used:", a_source, "\n")
  print(count(pts, peak_gapfill, fit_flag))
  
  pts |> filter(!is.na(fit_peak)) |>
    group_by(treatment, imputed = fit_flag %in% imputed_flag) |>
    summarise(n = n(), mean_peak = mean(fit_peak), sd_peak = sd(fit_peak),
              mean_vdoy = mean(fit_peak_doy), .groups = "drop") |> print()
  
  cmp <- bind_rows(filter(make_peak_pts(peaks_good), year %in% donor_years), pts) |>
    filter(!is.na(fit_peak)) |>
    mutate(source = case_when(year != target_year ~ "donor year (fitted)",
                              fit_flag %in% imputed_flag ~ "imputed",
                              TRUE ~ "reference plot (fitted)"))
  print(ggplot(cmp, aes(factor(year), fit_peak, color = source)) +
          geom_jitter(width = 0.15, alpha = 0.8) +
          facet_wrap(~ treatment) +
          labs(x = "Year", y = "Fitted peak NDVI", color = NULL,
               title = paste(target_year, "imputed vs reference vs donor-year fitted peaks")) +
          theme_bw())
  
  attr(year_df, "ref_ids") <- ref_ids
  year_df
}


# =========================== PART E: FILL YEARS ==============================
# ---- 2022 (donors 2020, 2021) --------------------------------------------------
res_2022 <- gap_fill_workflow(target_year = 2022, donor_years = c(2020, 2021))
commit_year(res_2022)

# ---- 2012 (donors 2011, 2013) --------------------------------------------------
res_2012 <- gap_fill_workflow(target_year = 2012, donor_years = c(2011, 2013))
commit_year(res_2012)



# ---- 2019 (reference-plot fill; donors 2018, 2020) -------------------------------
# Different method from 2012/2022: only ~11 plots were sampled all year, so the other plots are
# imputed from those reference plots (see PART D2 and the NOTES at the bottom of this script).
res_2019 <- fill_from_reference(target_year = 2019, donor_years = c(2018, 2020))
commit_year(res_2019)
# Sensitivity run: 4 donors (symmetric around 2019, better site mean, less spread). Re-committing
# replaces the 2-donor version, so save the results you want to compare before running it.
# res_2019_k4 <- fill_from_reference(target_year = 2019, donor_years = c(2017, 2018, 2020, 2021))


# ---- Next year to fill: copy a block, change the years --------------------------


# ---- Add 2009 back (not fitted: too few visits) --------------------------------
# 2009 is in bad_years and isn't gap-filled, so its visits are kept with the observed
# peak only: fitted columns are NA and peak_gapfill is FALSE. An empty fit table
# reuses build_peak_df(), so the columns match ndvi_peaks exactly.
empty_fit <- tibble(year = integer(), plot_id = character(), fit_a = double(),
                    fit_peak = double(), fit_peak_doy = double(), r2 = double(),
                    fit_flag = character())

peaks_2009 <- build_peak_df(ndvi_all, empty_fit, years = 2009, peak_gapfill = FALSE) |>
  mutate(fit_flag = "not fitted: insufficient sampling")

commit_year(peaks_2009)   # re-running replaces 2009 rather than duplicating it

# ---- Check the full data frame -------------------------------------------------
pts_all <- make_peak_pts(ndvi_peaks)
pts_all |> filter(peak_gapfill | year %in% bad_years) |> count(year, peak_gapfill, fit_flag)
plot_peaks_ts(pts_all)       # every year in ndvi_peaks, gap-filled years as triangles
plot_11(pts_all)
plot_peaks_by_year(pts_all)

# =========================== PART F: CHECK AND SAVE ====================================

# Check state of ndvi_peaks
message("ndvi_all: ", nrow(ndvi_all), " rows | ndvi_peaks: ", nrow(ndvi_peaks), " rows")
setdiff(unique(ndvi_all$year), unique(ndvi_peaks$year))   # years still missing (should be empty)

colnames(ndvi_peaks)
ndvi_peaks_save <- ndvi_peaks |> 
  select(year, date, doy, fence, plot, plot_id, SW, WW, treatment, ndvi, obs_peak, obs_peak_date, fit_peak, fit_peak_date, fit_peak_doy, 
         obs_minus_fit, r2, fit_a, fit_flag, peak_gapfill, flooded, flooded_gapfill, ndvi_note, ndvi_note_floodreprocess, 
         ndvi_note_floodgapfill)

## Save data
write.csv(ndvi_peaks_save,
          file.path(dir, "DATA/CiPEHR & DryPEHR/NDVI/Programs and files for interannual analysis/Permafrost_Recovery_2026_BH/ndvi_peaks_gapfilled.csv"),
          row.names = FALSE)

write.csv(ndvi_peaks_save,
          file.path(dir, "DATA/CiPEHR & DryPEHR/NDVI/Programs and files for interannual analysis/Fitting_and_Gapfilling_2026_BH/ndvi_peaks_gapfilled.csv"),
          row.names = FALSE)

############################################################################################################
# NOTES AND CAVEATS ON THE THREE GAP-FILLED YEARS (2012, 2019, 2022)      written with claude Nov 2026
############################################################################################################
#
# APPLIES TO ALL THREE
#  - Fitted and gap-filled peaks are LOWER than observed peaks by construction (least squares passes
#    through the middle of the data). Compare fitted/gap-filled peaks with fitted peaks across years;
#    never with observed peaks. obs_peak is kept in the data only as a reference.
#  - A gap-filled plot-year carries less information than a fully sampled one. peak_gapfill = TRUE marks
#    them. Treat results that depend on a single gap-filled year with care, and re-run the analysis
#    without the gap-filled years as a sensitivity check (filter on peak_gapfill, or on year).
#  - Hold-out tests (thin a well-sampled year to the target year's visit dates, gap-fill, compare with the
#    full-data fitted peak) are in attr(res_2012, "holdout") and attr(res_2022, "holdout"). They are
#    averages over test years; a single filled year can be off by more than the average error.
#  - Years not used as donors for the curvature "a" are not affected by gap filling at all.
#
#
# 2012  (missing July-September; one late-September date)   donors 2011, 2013
#  - Every plot has the early-season visits, so each plot gets its own b and c, but the peak itself
#    was never observed: the vertex is extrapolated from the rising limb with the donor curvature a.
#    The single late-September visit is the only information on the declining limb.
#  - The fit is only as good as the assumption that 2012 had the same curvature as 2011 and 2013.
#  - 2013 is a donor AND had duplicate rows (script keeps the first copy; the duplicate counts in the
#    header comment, 8 in 2013, do not match the 2013 read-me notes, 7 dates / 14 rows). If the
#    duplicate handling for 2013 changes, re-run the whole script: 2013's fits and the 2012 curvature
#    both depend on it.
#
#
# 2022  (4 weekly visits, all plots; one plot has only 3)   donors 2020, 2021
#  - With 4 visits and two free parameters per plot (b and c), only two residual degrees of freedom
#    remain per plot: individual plot fits are noisy, and the vertex can be badly placed if the 4 dates
#    sit on one side of the peak. Look at fit_flag ("vertex outside season") and plot_fits().
#  - The plot with 3 visits is below min_points (4): it has fit_flag "too few points" and NO fitted
#    peak in 2022 (45 fitted plots instead of 46, since 4_6 and 4_7 are not fitted from 2016 on). The
#    mixed model handles the missing plot-year.
#  - 2021 was an unusually high year (site mean fitted peak about 0.93 vs 0.78 in 2020), so the pooled
#    2020/2021 curvature mixes two very different years. If the observed peaks sit above the filled peaks
#    for most plots, 2022 is probably still under-estimated (see the count printed by the workflow).
#
#
# 2019  (9 dates, but only ~12 plots sampled all year)      reference-plot fill, donors 2018, 2020
#  - The sampled subset was meant to be stratified but is not: 11 usable plots (3 in the Control/Air
#    group: 2 Control + 1 Air; 8 in the Soil/AirSoil group), none in fences 1-2, 4 of 11 in fence 4.
#    Plot 4_7 was sampled but is flooded, so it is not a reference plot. Raw 2019 observed peaks (and
#    any 2019 mean built from obs_peak) are NOT representative of the site: do not use them.
#  - Method: reference plots are fitted (a from the 2019 reference plots, -6.05e-05, vs -5.64e-05 from
#    2018 + 2020); the other plots = 2019 reference mean + their average offset from the reference mean
#    in 2018 and 2020 (additive). Fitted peak and vertex DOY only; no curves, fit_a and r2 are NA for
#    imputed plots. Plots with no 2019 visit have a placeholder row (ndvi NA, date NA).
#  - Checks that led to this (ndvi_2019_reference_checks.R): composition bias of the 12-plot mean is small
#    (mean +0.005 NDVI, SD 0.009) but DRIFTS; plot offsets persist between neighbouring years (r about
#    0.6-0.7) and fade over longer gaps; hold-out with 2 donors: site-mean RMSE 0.010 (4 donors: 0.007),
#    Warming - Control contrast RMSE 0.009 (naive 12-plot mean: 0.029), imputed spread 0.9 of the real
#    spread, imputed-vs-real correlation about 0.75, plot-level RMSE about 0.03 NDVI (vertex DOY about
#    3.7 days). Hold-out years often had donors on one side only; 2019 has 2018 and 2020 on both sides.
#  - USE: the 2019 site mean, the spread, and the Warming - Control difference. DO NOT interpret single
#    imputed plots, or single imputed plot vertex DOYs (use means).
#  - THE IMPUTED PLOTS ARE NOT INDEPENDENT OBSERVATIONS. They are functions of ~11 plots and the donor
#    years. Including them in the mixed model overstates the 2019 sample size (SEs too small), and the
#    2019 treatment contrast partly inherits the 2018/2020 relationships (circular). Always report
#    results with and without them (fit_flag == "imputed from reference plots"). In the analysis script,
#    after the Organize block:
#       include_imputed <- TRUE      # FALSE = 2019 reference plots only
#       ndvi_peaks_an <- ndvi_peaks_an |>
#         filter(include_imputed | !(fit_flag %in% "imputed from reference plots"))
#  - 2019 is not in any of the three periods of the period model (early 2011-13, during 2020-22, after
#    2023-25); it only affects the full time-series model and figure.
#  - The 2019 fitted peaks are about 0.03-0.05 higher than the same plots in 2018 and 2020. This is not a
#    composition effect (same plots) and the curvature is similar, so it is most likely a real 2019 effect.
#  - Placeholder rows (ndvi NA, date NA) are in ndvi_peaks_gapfilled.csv. Filter !is.na(ndvi) before using
#    the file for anything other than peaks.
#  - Sensitivity: re-run with donor_years = c(2017, 2018, 2020, 2021) (commented in Part E).

