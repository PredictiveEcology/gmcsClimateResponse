## Climate response of a fixed forest: the growth and mortality models' predictions for one set of
## cohorts under many climates. Every step that turns climate and cohorts into predictions is LandR.CS's
## (climateCovariates(), normalCovariates(), cohortCovariates(), getModelPred()), as in Biomass_core's
## calculateClimateEffect(), so changes there apply here too. Only the looping over climates and the
## summaries are here.

#' Species-level predictions for one set of cohorts under many climates
#'
#' Each climate is predicted for every pixelGroup and species, then immediately reduced to the
#' biomass-weighted mean per species (and for all species): per-pixelGroup predictions are never kept, as they
#' would be very large and a single climate year on a fixed forest says little on its own. Two references are
#' kept per pixelGroup and species, the prediction at the normal and the mean over the historical years, so the
#' summaries can compare each projected year with either.
#'
#' @param cohortData LandR `cohortData`.
#' @param pixelGroupMap `SpatRaster` of pixelGroups.
#' @param climates named list; each element a `SpatRaster` with one layer per climate variable (named as the
#'   variables), on the grid of `pixelGroupMap`. Names are `"historical_<year>"` or `"projected_<year>"`.
#' @param normals the climate normals, as canClimateData's `historicalClimateRasters` (`<var>_normal`).
#' @param climateVariables the models' variables (`climateVariablesForGMCS`).
#' @param gcsModel,mcsModel fitted growth and mortality models (gmcsDataPrep).
#' @param gmcsMinAge cohorts younger than this are not modelled (as in Biomass_core).
#' @param cores number of climates predicted in parallel (`parallel::mclapply`, if `.canFork()`).
#' @return a `data.table`, one row per climate (`normal`, `historical_<year>`, `projected_<year>`) and species
#'   (including `"All species"`), with the biomass-weighted mean `growth` and `mortality` (g/m2/yr; mortality
#'   floored at 0, as in calculateClimateEffect()). Its attribute `references` holds, per species, the
#'   weighted mean of the per-pixelGroup ratios and differences against the two references (see
#'   `summariseClimateResponse()`).
#' @importFrom LandR.CS climateCovariates normalCovariates cohortCovariates getModelPred windowClimate
#' @keywords internal
predictClimates <- function(cohortData, pixelGroupMap, climates, normals, climateVariables,
                            gcsModel, mcsModel, gmcsMinAge, cores = 1L) {
  if (is.null(names(climates)) || anyDuplicated(names(climates)) || "normal" %in% names(climates))
    stop("`climates` must be uniquely named, and not 'normal'")
  ## the cohorts, as calculateClimateEffect() prepares them; the same for every climate
  cd <- cohortCovariates(cohortData, gmcsMinAge)
  cd <- cd[, .(biomass = sum(B)), .(pixelGroup, speciesCode, logAge, standBiomass)]
  w <- cd[, .(pixelGroup, speciesCode, speciesB = biomass)]
  ## per pixelGroup and species predictions for one climate (covariates built from its rasters)
  predictOne <- function(covs) {
    g <- getModelPred(cohortData = cd, climateCovariates = covs, gmcsModel = gcsModel, stat = "growth")
    m <- getModelPred(cohortData = cd, climateCovariates = covs, gmcsModel = mcsModel, stat = "mortality")
    out <- w[g[m, on = c("pixelGroup", "speciesCode")], on = c("pixelGroup", "speciesCode")]
    out[mortality < 0, mortality := 0]
    out
  }
  ## the two references, kept per pixelGroup and species
  message("gmcsClimateResponse: predicting the normal")
  ref <- predictOne(normalCovariates(normals, climateVariables, pixelGroupMap))
  data.table::setnames(ref, c("growth", "mortality"), c("growth_normal", "mortality_normal"))
  hist <- names(climates)[startsWith(names(climates), "historical_")]
  proj <- setdiff(names(climates), hist)
  ## covariates (pixelGroup means) for every climate, computed sequentially before forking: forked workers then
  ## only see data.tables, never terra/GDAL objects, which are not fork-safe (workers died with 8 cores)
  message("gmcsClimateResponse: computing climate covariates for ", length(climates), " climates")
  covs <- lapply(climates, climateCovariates, normals = normals, climateVariables = climateVariables,
                 pixelGroupMap = pixelGroupMap)
  rm(climates)
  run <- function(nms, fun) {
    one <- function(i) {
      nm <- nms[i]
      p <- predictOne(covs[[nm]])
      message("gmcsClimateResponse: ", nm, " (", i, "/", length(nms), ")")
      fun(p, nm)
    }
    if (.canFork(cores)) {
      parallel::mclapply(seq_along(nms), one, mc.cores = cores, mc.preschedule = FALSE)
    } else {
      lapply(seq_along(nms), one)
    }
  }
  ## historical years: accumulate the per-pixelGroup sums for the historical mean, and the species means
  histRes <- run(hist, function(p, nm) list(p = p[, .(pixelGroup, speciesCode, growth, mortality)],
                                             sp = .speciesMeans(p, nm)))
  .stopIfErrors(histRes)
  if (length(hist)) {
    hm <- data.table::rbindlist(lapply(histRes, `[[`, "p"))[
      , .(growth_historical = mean(growth), mortality_historical = mean(mortality)), by = .(pixelGroup, speciesCode)]
    ref <- hm[ref, on = c("pixelGroup", "speciesCode")]
  } else {
    ref[, `:=`(growth_historical = NA_real_, mortality_historical = NA_real_)]
  }
  ## projected years: compared with both references per pixelGroup, then reduced to species means
  projRes <- run(proj, function(p, nm) {
    p <- ref[p, on = c("pixelGroup", "speciesCode", "speciesB")]
    p[, `:=`(growthVsNormalPct = 100 * growth / growth_normal,
             growthVsHistoricalPct = 100 * growth / growth_historical,
             mortalityVsNormal = mortality - mortality_normal,
             mortalityVsHistorical = mortality - mortality_historical)]
    .speciesMeans(p, nm, extra = c("growthVsNormalPct", "growthVsHistoricalPct",
                                   "mortalityVsNormal", "mortalityVsHistorical"))
  })
  .stopIfErrors(projRes)
  out <- data.table::rbindlist(c(list(.speciesMeans(ref, "normal", cols = c(growth = "growth_normal",
                                                                             mortality = "mortality_normal"))),
                                 lapply(histRes, `[[`, "sp"), projRes), use.names = TRUE, fill = TRUE)
  data.table::setattr(out, "references",
                      .speciesMeans(ref, "references", extra = c("growth_normal", "growth_historical",
                                                                 "mortality_normal", "mortality_historical"),
                                    cols = character()))
  out[]
}

## biomass-weighted species (and all-species) means of a per-pixelGroup prediction table
.speciesMeans <- function(p, climate, extra = character(), cols = c(growth = "growth", mortality = "mortality")) {
  vars <- c(cols, stats::setNames(extra, extra))
  f <- function(d) d[, lapply(stats::setNames(vars, names(vars)), function(v) stats::weighted.mean(get(v), speciesB))]
  out <- rbind(p[, f(.SD), by = speciesCode][, speciesCode := as.character(speciesCode)],
               f(p)[, speciesCode := "All species"], use.names = TRUE)
  out[, climate := climate]
  data.table::setcolorder(out, c("climate", "speciesCode"))
  out
}

## mclapply returns errors as values, and NULL for workers that died (e.g. killed or segfaulted): stop on either
.stopIfErrors <- function(res) {
  dead <- vapply(res, is.null, logical(1))
  if (any(dead)) stop("gmcsClimateResponse: ", sum(dead), " of ", length(res),
                      " parallel predictions did not deliver results (worker died); try fewer `cores`")
  err <- vapply(res, inherits, logical(1), what = "try-error")
  if (any(err)) stop("gmcsClimateResponse: prediction failed: ", as.character(res[[which(err)[1]]]))
}

#' Whether climates can be predicted in parallel by forking
#'
#' Forking (`parallel::mclapply`) is not available on Windows, and is unsafe inside RStudio or Positron
#' (forked GUI sessions can crash); there, and with one core, climates are predicted one at a time.
#'
#' @param cores number of cores requested.
#' @return `TRUE` or `FALSE`.
#' @keywords internal
.canFork <- function(cores) {
  ok <- cores > 1 && .Platform$OS.type == "unix" &&
    !nzchar(Sys.getenv("RSTUDIO")) && !nzchar(Sys.getenv("POSITRON"))
  if (cores > 1 && !ok)
    message("gmcsClimateResponse: predicting climates one at a time (no forking here); run with Rscript ",
            "on Linux or macOS to use ", cores, " cores")
  ok
}

#' Default number of cores for predicting climates
#'
#' Half the cores available (`parallelly::availableCores()`, which respects `mc.cores` and job-scheduler limits),
#' at most 8: each worker holds a copy of the pixelGroup x species predictions, so memory, not cores, is usually
#' the limit.
#'
#' @return an integer >= 1.
#' @keywords internal
.defaultCores <- function() {
  max(1L, min(8L, as.integer(parallelly::availableCores() %/% 2)))
}

#' Climate response summaries
#'
#' From `predictClimates()`, by species (and all species), biomass-weighted across pixelGroups:
#' * `jensen`: the prediction at the climate normal (what calculateClimateEffect() compares against), the mean
#'   of the predictions over the historical years, and the Jensen gap between them: growth as a % (100 = none),
#'   mortality as a difference (g/m2/yr; 0 = none). It is the bias from comparing against the prediction at
#'   the mean climate rather than the mean prediction over the climates that make it up.
#' * `byYear`: for each projected year, the prediction relative to the normal (as calculateClimateEffect() does)
#'   and relative to the historical mean (removing the Jensen gap). Ratios and differences are taken per
#'   pixelGroup and species, then averaged, as Biomass_core applies them per cohort.
#'
#' @param preds output of `predictClimates()`.
#' @return a list of `data.table`s, `jensen` and `byYear`.
#' @keywords internal
summariseClimateResponse <- function(preds) {
  r <- data.table::copy(attr(preds, "references"))
  r[, `:=`(jensenGrowthPct = 100 * growth_historical / growth_normal,
           jensenMortality = mortality_historical - mortality_normal)]
  r[, climate := NULL]
  byYear <- preds[startsWith(climate, "projected_")]
  byYear[, year := as.integer(sub("^projected_", "", climate))]
  byYear[, climate := NULL]
  data.table::setcolorder(byYear, c("speciesCode", "year"))
  data.table::setorder(byYear, speciesCode, year)
  ## mortality as a % of the reference: the ratio of the species means (not the mean of per-pixelGroup ratios,
  ## which pixelGroups with reference mortality near 0 would dominate)
  ref <- preds[climate == "normal", .(speciesCode, mortality_normal = mortality)]
  ref <- r[, .(speciesCode, mortality_historical)][ref, on = "speciesCode"]
  byYear <- ref[byYear, on = "speciesCode"]
  byYear[, `:=`(mortalityVsNormalPct = 100 * mortality / mortality_normal,
                mortalityVsHistoricalPct = 100 * mortality / mortality_historical)]
  byYear[, c("mortality_normal", "mortality_historical") := NULL]
  list(jensen = r[], byYear = byYear[])
}

#' Share of forested pixels on which each species occurs
#'
#' @param cohortData,pixelGroupMap the (fixed) initial cohorts and their map.
#' @return a `data.table` of `speciesCode` and `pctPixels` (% of pixels with any pixelGroup).
#' @keywords internal
speciesPrevalence <- function(cohortData, pixelGroupMap) {
  pg <- data.table::as.data.table(terra::freq(pixelGroupMap))[, .(pixelGroup = value, nPix = count)]
  pg <- pg[pixelGroup > 0]
  sp <- unique(data.table::as.data.table(cohortData)[B > 0, .(pixelGroup, speciesCode)])
  out <- pg[sp, on = "pixelGroup", nomatch = NULL][, .(pctPixels = 100 * sum(nPix) / sum(pg$nPix)),
                                                     by = .(speciesCode = as.character(speciesCode))]
  out[]
}
