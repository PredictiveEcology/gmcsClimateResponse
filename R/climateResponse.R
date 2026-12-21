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
  ## insect covariates fitted by gmcsDataPrep (e.g. `baMPB`, MPB-killed basal area): predictions assume no insects
  cd <- addInsectCovariates(cd, c(gcsModel, mcsModel))
  ## one prediction per cross-validation fold model (`growth_f<k>`, `mortality_f<k>`), for the spread across
  ## folds; the ensemble is rebuilt from them as getModelPred() combines folds (mean on the model's scale: log
  ## for growth, so a geometric mean; arithmetic for mortality), so it is unchanged
  gF <- paste0("growth_f", seq_along(gcsModel))
  mF <- paste0("mortality_f", seq_along(mcsModel))
  foldCols <- c(gF, mF)
  allCols <- c("growth", "mortality", foldCols)
  keys <- c("pixelGroup", "speciesCode")
  foldPreds <- function(covs, model, stat) {
    out <- NULL
    for (k in seq_along(model)) {
      ## getModelPred() reads the fitted columns from `Fold1`, so each fold is passed under that name
      pk <- getModelPred(cohortData = cd, climateCovariates = covs, gmcsModel = stats::setNames(model[k], "Fold1"),
                         stat = stat)
      data.table::setnames(pk, stat, paste0(stat, "_f", k))
      out <- if (is.null(out)) pk else out[pk, on = keys]
    }
    out
  }
  ## per pixelGroup and species predictions for one climate (covariates built from its rasters)
  predictOne <- function(covs) {
    g <- foldPreds(covs, gcsModel, "growth")
    g[, growth := exp(rowMeans(log(as.matrix(.SD)))), .SDcols = gF]
    m <- foldPreds(covs, mcsModel, "mortality")
    m[, mortality := rowMeans(as.matrix(.SD)), .SDcols = mF]
    out <- w[g[m, on = keys], on = keys]
    ## floored at 0 as in calculateClimateEffect(): the ensemble after averaging, and each fold
    out[mortality < 0, mortality := 0]
    for (j in mF) data.table::set(out, which(out[[j]] < 0), j, 0)
    data.table::setcolorder(out, c(keys, "speciesB", allCols))
    out
  }
  sfx <- function(d, s) data.table::setnames(d, allCols, paste0(allCols, s))
  ## the two references, kept per pixelGroup and species
  message("gmcsClimateResponse: predicting the normal")
  ref <- predictOne(normalCovariates(normals, climateVariables, pixelGroupMap))
  sfx(ref, "_normal")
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
  spCols <- stats::setNames(allCols, allCols)
  ## historical years: accumulate the per-pixelGroup sums for the historical mean, and the species means
  histRes <- run(hist, function(p, nm) list(p = p[, c(keys, allCols), with = FALSE],
                                             sp = .speciesMeans(p, nm, cols = spCols)))
  .stopIfErrors(histRes)
  if (length(hist)) {
    hm <- data.table::rbindlist(lapply(histRes, `[[`, "p"))[, lapply(.SD, mean), by = keys, .SDcols = allCols]
    sfx(hm, "_historical")
    ref <- hm[ref, on = keys]
  } else {
    ref[, (paste0(allCols, "_historical")) := NA_real_]
  }
  ## projected years: compared with both references per pixelGroup, then reduced to species means. Growth
  ## ratios are per pixelGroup, for the ensemble and for each fold against its own references (each fold model
  ## is a complete model)
  projRes <- run(proj, function(p, nm) {
    p <- ref[p, on = c(keys, "speciesB")]
    p[, `:=`(mortalityVsNormal = mortality - mortality_normal,
             mortalityVsHistorical = mortality - mortality_historical)]
    gCols <- c("growth", gF)
    nmN <- c("growthVsNormalPct", paste0("growthVsNormalPct_f", seq_along(gF)))
    nmH <- c("growthVsHistoricalPct", paste0("growthVsHistoricalPct_f", seq_along(gF)))
    for (i in seq_along(gCols)) {
      data.table::set(p, j = nmN[i], value = 100 * p[[gCols[i]]] / p[[paste0(gCols[i], "_normal")]])
      data.table::set(p, j = nmH[i], value = 100 * p[[gCols[i]]] / p[[paste0(gCols[i], "_historical")]])
    }
    .speciesMeans(p, nm, cols = spCols, extra = c(nmN, nmH, "mortalityVsNormal", "mortalityVsHistorical"))
  })
  .stopIfErrors(projRes)
  out <- data.table::rbindlist(c(list(.speciesMeans(ref, "normal", cols = stats::setNames(paste0(allCols, "_normal"),
                                                                                          allCols))),
                                 lapply(histRes, `[[`, "sp"), projRes), use.names = TRUE, fill = TRUE)
  data.table::setattr(out, "references",
                      .speciesMeans(ref, "references", extra = c(paste0(allCols, "_normal"),
                                                                 paste0(allCols, "_historical")),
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
  ## which pixelGroups with reference mortality near 0 would dominate); for the ensemble and each fold
  mCols <- grep("^mortality(_f[0-9]+)?$", names(byYear), value = TRUE)
  refN <- preds[climate == "normal", c("speciesCode", mCols), with = FALSE]
  refH <- r[, c("speciesCode", paste0(mCols, "_historical")), with = FALSE]
  byYear <- refH[refN[byYear, on = "speciesCode"], on = "speciesCode"]
  for (mc in mCols) {
    sfxF <- sub("^mortality", "", mc)
    data.table::set(byYear, j = paste0("mortalityVsNormalPct", sfxF), value = 100 * byYear[[paste0("i.", mc)]] / byYear[[mc]])
    data.table::set(byYear, j = paste0("mortalityVsHistoricalPct", sfxF),
                    value = 100 * byYear[[paste0("i.", mc)]] / byYear[[paste0(mc, "_historical")]])
  }
  byYear[, c(mCols, paste0(mCols, "_historical")) := NULL]
  data.table::setnames(byYear, paste0("i.", mCols), mCols)
  ## spread across the cross-validation fold models: each fold's model is refitted without one fold of plots, so
  ## the folds are a grouped jackknife. The jackknife SE, sqrt((g - 1) / g * sum((x_k - mean(x))^2)), inflates the
  ## raw fold spread for the folds' shared training plots. `_lo`/`_hi` = ensemble -/+ 1.96 SE: an approximate 95%
  ## interval for the mean response given the PSP sample, not a prediction interval for single stands.
  for (v in c("growthVsNormalPct", "growthVsHistoricalPct", "mortalityVsNormalPct", "mortalityVsHistoricalPct")) {
    fc <- grep(paste0("^", v, "_f[0-9]+$"), names(byYear), value = TRUE)
    if (length(fc) < 2) next
    x <- as.matrix(byYear[, ..fc])
    g <- ncol(x)
    se <- sqrt((g - 1) / g * rowSums((x - rowMeans(x))^2))
    data.table::set(byYear, j = paste0(v, "_se"), value = se)
    data.table::set(byYear, j = paste0(v, "_lo"), value = byYear[[v]] - 1.96 * se)
    data.table::set(byYear, j = paste0(v, "_hi"), value = byYear[[v]] + 1.96 * se)
  }
  ## per-fold columns are kept in `byYear` (and gmcsClimateBySpecies) for other summaries
  r[, (grep("_f[0-9]+_(normal|historical)$", names(r), value = TRUE)) := NULL]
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

#' Add the insect covariates the models were fitted with, as zeroes
#'
#' gmcsDataPrep can fit the models with insect covariates (`baMPB`: basal area killed by mountain pine beetle,
#' m2/ha/yr). The climate response is for a forest without insect outbreaks, so they are 0 for every cohort.
#' Only covariates the models were fitted with are added (`getModelPred()` would also fill them with 0, but
#' silently).
#'
#' @param cd cohort covariates (one row per pixelGroup and species).
#' @param models list of fold models (each with `valData`, whose column names are the fitted covariates).
#' @return `cd`, with the insect covariates added.
#' @keywords internal
addInsectCovariates <- function(cd, models) {
  fitted <- unique(unlist(lapply(models, function(m) names(m$valData))))
  for (v in intersect(c("baMPB", "SBW"), fitted)) data.table::set(cd, j = v, value = 0)
  cd
}
