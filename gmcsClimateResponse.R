defineModule(sim, list(
  name = "gmcsClimateResponse",
  description = paste("The climate response of a fixed forest: the GMCS growth and mortality models' predictions for",
                      "the initial cohorts (cohorts held fixed: no succession, ageing or disturbance) under every",
                      "projected climate year, every historical year and the climate normal. Separates the models'",
                      "response to climate from stand dynamics, and estimates the Jensen gap: the bias from",
                      "comparing against the prediction at the normal (as calculateClimateEffect() does) rather than",
                      "the mean prediction over the historical years. Uses LandR.CS's covariate and prediction",
                      "functions, so its predictions are those Biomass_core would make for the same cohorts."),
  keywords = c("LandR", "LandR.CS", "GMCS", "climate sensitivity", "Jensen's inequality"),
  authors = c(person(c("Ian", "MS"), "Eddy", email = "ian.eddy@nrcan-rncan.gc.ca", role = c("aut", "cre"))),
  childModules = character(0),
  version = list(gmcsClimateResponse = "0.2.0"),
  timeframe = as.POSIXlt(c(NA, NA)),
  timeunit = "year",
  citation = list(),
  documentation = list("README.md"),
  ## needs the fitted models and the climate rasters; replaces Biomass_core (it does not simulate)
  loadOrder = list(after = c("gmcsDataPrep", "canClimateData", "Biomass_borealDataPrep")),
  reqdPkgs = list("SpaDES.core (>= 2.0.3)", "data.table", "ggplot2", "parallel", "parallelly", "terra",
                  "ianmseddy/LandR.CS@development (>= 2.1.0.9004)"),
  parameters = bindrows(
    defineParameter("projectedYears", "numeric", NA, NA, NA,
                    desc = "Projected climate years to predict. NA: start(sim) to end(sim)."),
    defineParameter("historicalYears", "numeric", 1991:2020, NA, NA,
                    desc = paste("Historical climate years to predict, for the Jensen gap; they should be the years",
                                 "the normal is made of (canClimateData's normal period).")),
    defineParameter("gmcsMinAge", "numeric", 21, 0, NA,
                    desc = "Cohorts younger than this are not modelled; should match Biomass_core's `gmcsMinAge`."),
    defineParameter(".runName", "character", NA_character_, NA, NA,
                    desc = "Name of the run, recorded in the tables and figure subtitles."),
    defineParameter(".studyAreaName", "character", NA_character_, NA, NA,
                    desc = "Name of the study area, recorded in the tables and figure subtitles."),
    defineParameter("minPrevalence", "numeric", 5, 0, 100,
                    desc = paste("Species on fewer than this % of forested pixels are left out of the figures (their",
                                 "biomass-weighted averages are noisy). They stay in the tables.")),
    defineParameter("cores", "integer", NA_integer_, 1L, NA,
                    desc = paste("Number of climate years predicted in parallel, by forking (`parallel::mclapply`).",
                                 "NA (default): half the available cores, at most 8. Each worker holds a copy of the",
                                 "pixelGroup x species predictions, so lower it if memory runs short. Forking is not",
                                 "used on Windows or inside RStudio/Positron; there climates are predicted one at a",
                                 "time.")),
    defineParameter(".useCache", "logical", FALSE, NA, NA, desc = "Cache the predictions?")
  ),
  inputObjects = bindrows(
    expectsInput("cohortData", "data.table", "Initial cohorts (Biomass_borealDataPrep); held fixed."),
    expectsInput("pixelGroupMap", "SpatRaster", "pixelGroups of `cohortData`."),
    expectsInput("gcsModel", "list", "Fitted growth model (gmcsDataPrep)."),
    expectsInput("mcsModel", "list", "Fitted mortality model (gmcsDataPrep)."),
    expectsInput("climateVariablesForGMCS", "character", "The models' climate variables (as for gmcsDataPrep)."),
    expectsInput("climateWindow", "integer",
                 paste("Years of climate averaged (a trailing window) for each prediction, from gmcsDataPrep, as Biomass_core",
                       "uses it (via LandR.CS). Projected years need the `climateWindow - 1` years before them; historical",
                       "windows are those that fit within `historicalYears`. If absent, single years (1).")),
    expectsInput("projectedClimateRasters", "list",
                 "Annual climate (canClimateData), one SpatRaster per variable, layers `year<YYYY>`, for projectedYears."),
    expectsInput("historicalClimateRasters", "list",
                 paste("canClimateData's historical rasters: the normals (`<var>_normal`) and, for the Jensen gap,",
                       "annual layers (`<var>`, layers `year<YYYY>`) for historicalYears."))
  ),
  outputObjects = bindrows(
    createsOutput("gmcsClimateBySpecies", "data.table",
                  paste("Biomass-weighted mean growth and mortality (g/m2/yr) by climate (`normal`, `historical_<year>`,",
                        "`projected_<year>`) and species (and all species), for the ensemble and for each",
                        "cross-validation fold model (`growth_f<k>`, `mortality_f<k>`). Per-pixelGroup predictions are",
                        "not kept: a single climate year on a fixed forest is not of interest on its own. Saved as a CSV.")),
    createsOutput("gmcsJensen", "data.table",
                  paste("By species (and all species): the prediction at the normal, the mean over the historical",
                        "years, and the Jensen gap (growth %, mortality g/m2/yr). Saved as a CSV.")),
    createsOutput("gmcsResponseByYear", "data.table",
                  paste("By species and projected year: predictions relative to the normal and to the historical mean,",
                        "for the ensemble and each fold (`_f<k>`), with the spread across folds as a grouped",
                        "jackknife (`_se`, and `_lo`/`_hi` = ensemble -/+ 1.96 SE): uncertainty in the mean",
                        "response from the PSP sample, not a prediction interval for single stands. Saved as a CSV."))
  )
))

doEvent.gmcsClimateResponse <- function(sim, eventTime, eventType) {
  switch(eventType,
         init = {
           sim <- climateResponseInit(sim)
         },
         warning(noEventWarning(sim)))
  invisible(sim)
}

climateResponseInit <- function(sim) {
  vars <- unname(sim$climateVariablesForGMCS)
  window <- if (is.null(sim$climateWindow)) 1L else as.integer(sim$climateWindow)
  projYears <- P(sim)$projectedYears
  if (all(is.na(projYears))) projYears <- seq(start(sim), end(sim))
  projAvail <- as.integer(sub("year", "", names(sim$projectedClimateRasters[[vars[1]]])))
  missingProj <- setdiff(projYears, projAvail)
  if (length(missingProj)) {
    warning("gmcsClimateResponse: no projected climate for ", paste(range(missingProj), collapse = "-"),
            "; those years are skipped", call. = FALSE)
    projYears <- intersect(projYears, projAvail)
  }
  ## each year's climate as Biomass_core gets it: the trailing mean of `window` years (LandR.CS::windowClimate)
  climates <- setNames(lapply(projYears, function(y) windowClimate(sim$projectedClimateRasters, vars, y, window)),
                       paste0("projected_", projYears))

  histYears <- P(sim)$historicalYears
  hasHist <- all(vars %in% names(sim$historicalClimateRasters))
  if (hasHist) {
    histAvail <- as.integer(sub("year", "", names(sim$historicalClimateRasters[[vars[1]]])))
    histYears <- intersect(histYears, histAvail)
    ## windows must lie within the historical years (the normal's years), so the first `window - 1` years are dropped
    histYears <- histYears[(histYears - window + 1L) >= min(histYears)]
  }
  if (!hasHist || !length(histYears)) {
    warning("gmcsClimateResponse: no historical annual climate in `historicalClimateRasters`; the Jensen gap ",
            "is not estimated. Add the historical years to `climateVariables`.", call. = FALSE)
  } else {
    climates <- c(climates, setNames(lapply(histYears, function(y) windowClimate(sim$historicalClimateRasters, vars, y,
                                                                               window)),
                                     paste0("historical_", histYears)))
  }
  message("gmcsClimateResponse: climate window ", window, " year(s)")
  message("gmcsClimateResponse: predicting ", length(climates), " climates (plus the normal) for ",
          nrow(sim$cohortData), " fixed cohorts")

  preds <- predictClimates(
    cohortData = sim$cohortData, pixelGroupMap = sim$pixelGroupMap, climates = climates,
    normals = sim$historicalClimateRasters, climateVariables = sim$climateVariablesForGMCS,
    gcsModel = sim$gcsModel, mcsModel = sim$mcsModel, gmcsMinAge = P(sim)$gmcsMinAge,
    cores = if (is.na(P(sim)$cores)) .defaultCores() else as.integer(P(sim)$cores))
  summ <- summariseClimateResponse(preds)
  meta <- function(d) d[, `:=`(runName = P(sim)$.runName, studyAreaName = P(sim)$.studyAreaName)][]
  sim$gmcsClimateBySpecies <- meta(data.table::copy(preds))
  sim$gmcsJensen <- meta(summ$jensen)
  sim$gmcsResponseByYear <- meta(summ$byYear)

  dir.create(outputPath(sim), showWarnings = FALSE, recursive = TRUE)
  data.table::fwrite(sim$gmcsClimateBySpecies, file.path(outputPath(sim), "gmcsClimateBySpecies.csv"))
  data.table::fwrite(sim$gmcsJensen, file.path(outputPath(sim), "gmcsJensen.csv"))
  data.table::fwrite(sim$gmcsResponseByYear, file.path(outputPath(sim), "gmcsResponseByYear.csv"))
  plotClimateResponse(sim$gmcsResponseByYear, sim$gmcsJensen, figurePath(sim),
                      caption = paste0("Run: ", P(sim)$.runName, " | Study area: ", P(sim)$.studyAreaName,
                                       " | cohorts fixed at ", start(sim)),
                      prevalence = speciesPrevalence(sim$cohortData, sim$pixelGroupMap),
                      minPrevalence = P(sim)$minPrevalence)
  invisible(sim)
}
