Read Me Notes for Peak NDVI Fitting and Gap Filling
Ben Helmken with Claude
November 17, 2026 
Goal: Get one standardized peak NDVI value (and peak date) for every plot in every year, so peak greenness can be compared across the whole time series. We can’t just take the highest weekly value, because the sampling schema changed between 2009 and 2026 (all 48 plots every week in some years, half of the plots each week in others) and a few years have large gaps. The highest measured value depends on how often a plot was visited, so we fit a peak instead. This is done in the R script “NDVI_PeakFitting_PeakGapfilling_2026_BH.R”.

shared/CEFNS/BIO/ECOSS/Schuur Lab/2020 New_Shared_Files/DATA/CiPEHR & DryPEHR/NDVI/Programs and files for interannual analysis/Fitting_and_Gapfilling_2026_BH/NDVI_PeakFitting_PeakGapfilling_2026_BH.R


How: For each plot in each year, we fit a parabola to the weekly NDVI by day of year (centered on day 200). The curvature, “a”, is estimated once per year from all plots in that year. “b” and “c” are fit separately for each plot, so peak height and timing can differ between plots and years. The peak (fit_peak) is the top of the parabola. We also keep the highest observed value (obs_peak) and the R² of every fit.
Years that were not sampled often enough to catch the peak (2012 and 2022) are gap filled. “a” is taken from all plots and dates in neighboring well-sampled years, called donor years (2011 and 2013 for 2012, 2020 and 2021 for 2022), and then “b” and “c” are fit to each plot using that year’s own data. A hold-out test checks the method: a well-sampled year is thinned to the sampling dates of the year being filled, gap filled and compared with its own full-data fitted peak.

2019 is filled differently. In 2012 and 2022 every plot was visited, just not often enough. In 2019 only 12 plots were sampled all year (3 Control or Air plots and 9 Soil or AirSoil plots, none in fences 1 and 2), so the other plots have no data to fit, and the highest weekly values from those 12 plots are not representative of the site. Additionally, we cannot use 4_7 as a donor plot because of its irregularity as a flooded plot. We use the other 11 plots as a reference set. They are fit like any other plot (their own “a”, “b” and “c”). For every other plot, we look at 2018 and 2020 and calculate how far that plot’s fitted peak was from the average fitted peak of the same 11 plots, average the two years, and add that offset to the 2019 average of the 11 plots. Peak date is done the same way. The result is a fitted peak and peak date for every non-flooded plot in 2019, so we can get a mean, a variance and a Warming minus Control difference. No curves are fit for the imputed plots, so their fit_a and r2 rows are NA.
We checked this before using it. The average of the 11 plots is only slightly off from the all-plot average in well-sampled years (about +0.005 NDVI), but that bias changes over time, and the 11-plot Warming minus Control difference was off by up to 0.04. Plots trends are most similar in neighboring years, so offsets from 2018 and 2020 carry real information that we can use to adjust 2019. In a hold-out test (pretend a good year had only these 11 plots and rebuild the rest from the nearest 2 years), the error of the Warming minus Control difference fell to 0.009 NDVI, the imputed plots had about 90% of the real spread, and the imputed values followed the real ones with a correlation of about 0.75.

 
IMPORTANT: fitted peaks are lower than observed peaks on average. Compare fitted and gap-filled peaks with each other across years, never with observed peaks. 
(although we did compare fitted peaks with flooded plot’s observed peaks because we just want to show that flooded plots are much lower)


Steps to run the script:
1.	Part A, settings: bad years, flooded plots, season and minimum points. Check the sampling summary table that prints.
2.	Part B: fits all well-sampled years. Run once.
3.	Part C: diagnostic figures for the fitted years. Look at these before gap filling.
4.	Part D: defines the gap-filling functions. Part D2 defines fill_from_reference(), used for 2019.
5.	Part E: fills 2022 and 2012 with gap_fill_workflow(), and 2019 with fill_from_reference(). Each is followed by commit_year() if the diagnostics (and the hold-out test, for 2012 and 2022) look good.
6.	Part F: check that no year is missing, then save the CSV.


To fill another year in the future:
A year where all plots were visited but too few times (like 2012 and 2022):
res_XXXX <- gap_fill_workflow(target_year = XXXX, donor_years = c(YYYY, ZZZZ))
commit_year(res_XXXX)
A year where only some plots were sampled (like 2019):
res_2019 <- fill_from_reference(target_year = 2019, donor_years = c(2018, 2020))
commit_year(res_2019)
Choose well-sampled donor years, ideally next to the target year and, for 2019, on both sides of it. Look at the figures (and the hold-out table) before running commit_year(). Running a year again replaces it, so different donor years can be tried. For 2019, a second run with donor_years = c(2017, 2018, 2020, 2021) is a good sensitivity check (it gives a slightly better site mean and less spread). Re-run Part F afterwards to save.

 
Notes on sampling by year:
•	2009: one week of data in September, unusable. Only observed peaks, not fitted or gap filled.
•	2012: missing July to September (one date in late September). Gap filled from 2011 and 2013.
•	2016: 3 weeks in June missing (calibration error). Not an issue for the peak, so fitted directly.
•	2019: 9 weeks sampled, but only 11 usable plots (mostly warming). Observed peaks are not representative of the site. Filled from the 11 reference plots using 2018 and 2020 (see How).
•	2022: 4 weeks sampled, all plots each week (except 1 week which was missing a single plot). Peak likely not captured. Gap filled from 2020 and 2021.
•	All other years have sufficient data, although the sampling pattern differs between years.
Notes on 2019 (read before analyzing): The imputed plots are not independent observations. They are calculated from 11 plots and two donor years, so including them in the mixed model makes the 2019 sample size look bigger than it is and the standard errors too small. The 2019 Warming minus Control difference also partly inherits the 2018 and 2020 relationships. Run the analysis with and without the imputed plots (fit_flag = “imputed from reference plots”). Use the 2019 mean, spread and Warming minus Control difference, but do not interpret individual imputed plots (plot-level error is about 0.03 NDVI and about 4 days for peak date). Do not use 2019 observed peaks. The 2019 fitted peaks are about 0.03 to 0.05 higher than the same plots in 2018 and 2020, which looks like a real 2019 effect and not a result of which plots were sampled. 
Notes on flooded plots 4_6 and 4_7: From 2016 on these plots are flooded and no longer follow a parabola. They are left out of all fits, including the pooled curvature, so their fit_peak is NA. Their observed peak stays in obs_peak. See the Read Me Notes for Addressing Vaporized Flooded 4_6 and 4_7 plots for how their weekly NDVI values were re-processed and gap filled.
Notes on duplicates: The data sheet has duplicated plot-dates in 2013 and 2019. When the data are read in, the script keeps the first copy and drops the others. This is not a long-term solution; see the notes on duplicates in the flooded-plots Read Me.
Main output columns:
•	obs_peak, obs_peak_date: highest measured NDVI of the plot-year and its date
•	fit_peak, fit_peak_date, fit_peak_doy: top of the fitted parabola
•	obs_minus_fit: obs_peak minus fit_peak
•	r2, fit_a: R² and curvature of the fit
•	fit_flag: why a fit is odd or missing (NA when there is nothing to report). “imputed from reference plots” marks the 2019 plots that were not measured and were built from the reference plots.
•	peak_gapfill: TRUE where fit_peak was gap filled (in 2019 this includes the 11 reference plots and the imputed plots). (flooded_gapfill is different: it marks weekly values gap filled for the flooded plots.)
 
Files: Input is NDVI/2026/EML_AK_CiPEHR_NDVI_2009_2026.csv. Output is ndvi_peaks_gapfilled.csv, saved in NDVI/Programs and files for interannual analysis/Permafrost_Recovery_2026_BH. In 2019, plots with no visits have one placeholder row (ndvi and date are NA) to carry their imputed peak, so filter out rows where ndvi is NA before using the file for anything other than peaks.
<img width="468" height="656" alt="image" src="https://github.com/user-attachments/assets/cf3e5aea-47e8-4080-9696-34d723f27c0e" />
