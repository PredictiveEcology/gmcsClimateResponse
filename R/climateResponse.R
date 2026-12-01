## Climate response of a fixed forest: the growth and mortality models' predictions for one set of
## cohorts under many climates. Every step that turns climate and cohorts into predictions is LandR.CS's
## (climateCovariates(), normalCovariates(), cohortCovariates(), getModelPred()), as in Biomass_core's
## calculateClimateEffect(), so changes there apply here too. Only the looping over climates and the
## summaries are here.

#' Raw predictions for one set of cohorts under many climates
#'
#' @param cohortData LandR `cohortData`.
#' @param pixelGroupMap `SpatRaster` of pixelGroups.
#' @param climates named list; each element a `SpatRaster` with one layer per climate variable (named as the
#'   variables), on the grid of `pixelGroupMap`. Names identify the climates in the output (e.g.
#'   `"projected_2030"`, `"historical_1995"`).
#' @param normals the climate normals, as canClimateData's `historicalClimateRasters` (`<var>_normal`).
#' @param climateVariables the models' variables (`climateVariablesForGMCS`).
#' @param gcsModel,mcsModel fitted growth and mortality models (gmcsDataPrep).
#' @param gmcsMinAge cohorts younger than this are not modelled (as in Biomass_core).
#' @return a `data.table` with `climate` (names of `climates`, plus `"normal"`), `pixelGroup`,
#'   `speciesCode`, `speciesB` (species biomass in the pixelGroup), `growth` (g/m2/yr) and `mortality` (g/m2/yr,
#'   floored at 0 as in calculateClimateEffect()).
#' @importFrom LandR.CS climateCovariates normalCovariates cohortCovariates getModelPred
#' @keywords internal
predictClimates <- function(cohortData, pixelGroupMap, climates, normals, climateVariables,
                            gcsModel, mcsModel, gmcsMinAge) {
  if (is.null(names(climates)) || anyDuplicated(names(climates)) || "normal" %in% names(climates))
    stop("`climates` must be uniquely named, and not 'normal'")
  ## the cohorts, as calculateClimateEffect() prepares them; the same for every climate
  cd <- cohortCovariates(cohortData, gmcsMinAge)
  cd <- cd[, .(biomass = sum(B)), .(pixelGroup, speciesCode, logAge, standBiomass)]
  covs <- c(list(normal = normalCovariates(normals, climateVariables, pixelGroupMap)),
            lapply(climates, climateCovariates, normals = normals, climateVariables = climateVariables,
                   pixelGroupMap = pixelGroupMap))
  out <- data.table::rbindlist(lapply(names(covs), function(nm) {
    g <- getModelPred(cohortData = cd, climateCovariates = covs[[nm]], gmcsModel = gcsModel, stat = "growth")
    m <- getModelPred(cohortData = cd, climateCovariates = covs[[nm]], gmcsModel = mcsModel, stat = "mortality")
    gm <- g[m, on = c("pixelGroup", "speciesCode")]
    gm[, climate := nm]
    gm
  }))
  out[mortality < 0, mortality := 0]
  sp <- cd[, .(pixelGroup, speciesCode, speciesB = biomass)]
  out <- sp[out, on = c("pixelGroup", "speciesCode")]
  data.table::setcolorder(out, c("climate", "pixelGroup", "speciesCode", "speciesB", "growth", "mortality"))
  out[]
}

#' Climate response summaries
#'
#' For each species (and all species together), biomass-weighted across pixelGroups:
#' * `normal`: the prediction at the climate normal (what calculateClimateEffect() compares against);
#' * `historicalMean`: the mean of the predictions over the historical years;
#' * the Jensen gap, `historicalMean` relative to `normal`: growth as a % (100 = none), mortality as a
#'   difference (g/m2/yr; 0 = none). It is the bias from comparing against the prediction at the mean
#'   climate rather than the mean prediction over the climates that make it up;
#' * for each projected year, the prediction relative to the normal (as calculateClimateEffect() does) and
#'   relative to the historical mean (removing the Jensen gap).
#'
#' @param preds output of `predictClimates()`.
#' @param historicalPrefix,projectedPrefix prefixes of the climate names; the rest is the year.
#' @return a list of `data.table`s: `jensen` (one row per species) and `byYear` (one row per species and
#'   projected year).
#' @keywords internal
summariseClimateResponse <- function(preds, historicalPrefix = "historical_", projectedPrefix = "projected_") {
  p <- data.table::copy(preds)
  p[, type := data.table::fcase(climate == "normal", "normal",
                                startsWith(climate, historicalPrefix), "historical",
                                startsWith(climate, projectedPrefix), "projected",
                                default = "other")]
  p[, year := suppressWarnings(as.integer(sub("^[^0-9]*", "", climate)))]
  ## per pixelGroup and species: the normal and the historical mean, the two references
  ref <- p[type %in% c("normal", "historical"),
           .(growth = mean(growth), mortality = mean(mortality), speciesB = speciesB[1]),
           by = .(type, pixelGroup, speciesCode)]
  ref <- data.table::dcast(ref, pixelGroup + speciesCode + speciesB ~ type, value.var = c("growth", "mortality"))
  allSp <- function(d, cols, by = NULL) {
    rbind(d[, lapply(.SD, stats::weighted.mean, w = speciesB), .SDcols = cols, by = c("speciesCode", by)],
          d[, lapply(.SD, stats::weighted.mean, w = speciesB), .SDcols = cols, by = by][, speciesCode := "All species"],
          use.names = TRUE)
  }
  hasHist <- "growth_historical" %in% names(ref)
  if (!hasHist) ref[, `:=`(growth_historical = NA_real_, mortality_historical = NA_real_)]
  jensen <- allSp(ref, c("growth_normal", "growth_historical", "mortality_normal", "mortality_historical"))
  jensen[, `:=`(jensenGrowthPct = 100 * growth_historical / growth_normal,
                jensenMortality = mortality_historical - mortality_normal)]
  proj <- p[type == "projected"][ref, on = c("pixelGroup", "speciesCode"), nomatch = 0]
  byYear <- allSp(proj, c("growth", "mortality", "growth_normal", "growth_historical",
                          "mortality_normal", "mortality_historical"), by = "year")
  byYear[, `:=`(growthVsNormalPct = 100 * growth / growth_normal,
                growthVsHistoricalPct = 100 * growth / growth_historical,
                mortalityVsNormal = mortality - mortality_normal,
                mortalityVsHistorical = mortality - mortality_historical)]
  data.table::setorder(byYear, speciesCode, year)
  list(jensen = jensen[], byYear = byYear[])
}

#' The climate of one year as a SpatRaster of the climate variables
#'
#' @param rasters canClimateData-style list of `SpatRaster`s, one per variable, layers named `year<YYYY>`.
#' @param vars variables.
#' @param year the year.
#' @return a `SpatRaster`, one layer per variable, named as the variables.
#' @keywords internal
yearClimate <- function(rasters, vars, year) {
  lay <- paste0("year", year)
  missing <- vars[!vapply(rasters[vars], function(r) !is.null(r) && lay %in% names(r), logical(1))]
  if (length(missing)) stop("no ", lay, " layer for: ", paste(missing, collapse = ", "))
  out <- terra::rast(lapply(rasters[vars], function(r) r[[lay]]))
  names(out) <- vars
  out
}
