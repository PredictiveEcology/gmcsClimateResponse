# gmcsClimateResponse 0.2.0

- each year's climate is the trailing mean of `climateWindow` years (from gmcsDataPrep), via LandR.CS's
  `windowClimate()`, as Biomass_core uses it; historical windows are those within `historicalYears`. Requires LandR.CS
  >= 2.1.0.9004. Without `climateWindow`, single years (as before)

# gmcsClimateResponse 0.1.0

- per-pixelGroup predictions are no longer kept or saved (they were ~10 GB for one study area, and a single climate
  year on a fixed forest is not of interest on its own). Each climate is reduced to biomass-weighted species means as
  soon as it is predicted; ratios and differences against the normal and the historical mean are still taken per
  pixelGroup first. New output `gmcsClimateBySpecies` (CSV) replaces `gmcsClimatePredictions`
- climates are predicted in parallel by forking (`parallel::mclapply`); new parameter `cores` (default: half the
  available cores, at most 8). Falls back to one at a time on Windows and inside RStudio/Positron. A progress message
  is printed for each climate

# gmcsClimateResponse 0.0.1

- initial version
