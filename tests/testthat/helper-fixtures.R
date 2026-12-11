## Fixtures mirror LandR.CS's tests: plain lm models stand in for the xgboost folds (only predict() and
## valData's column names are used), so the tests need neither xgboost nor real climate data.
testRaster <- function(vals) {
  r <- terra::rast(nrows = 4, ncols = 4, xmin = 0, xmax = 4, ymin = 0, ymax = 4)
  terra::values(r) <- vals
  r
}
testPixelGroupMap <- function() testRaster(c(rep(1L, 6), rep(2L, 6), rep(NA_integer_, 4)))

## a model of the anomaly only, so a climate's effect is known exactly:
##   prediction = intercept + slope * MATanomaly (+ curvature * MATanomaly^2 via a squared column)
testFold <- function(intercept = 5, slope = 1, curvature = 0) {
  trn <- data.frame(MATanomaly = seq(-3, 3, by = 0.5))
  trn$y <- intercept + slope * trn$MATanomaly + curvature * trn$MATanomaly^2
  mod <- if (curvature == 0) stats::lm(y ~ MATanomaly, data = trn) else stats::lm(y ~ poly(MATanomaly, 2, raw = TRUE), data = trn)
  valData <- data.frame(MATanomaly = 0, obs = 0, pred = 0, resid = 0)
  list(mod = mod, valData = valData)
}
testModel <- function(...) list(Fold1 = testFold(...), Fold2 = testFold(...))
## folds that disagree: the same model with a different slope per fold (for the fold spread)
testModelFolds <- function(intercept = 5, slopes = c(0.5, 1, 1.5)) {
  stats::setNames(lapply(slopes, function(s) testFold(intercept = intercept, slope = s)),
                  paste0("Fold", seq_along(slopes)))
}

testCohortData <- function() {
  data.table::data.table(pixelGroup = c(1L, 1L, 2L, 2L),
                         speciesCode = factor(c("Pice_mar", "Pinu_ban", "Pice_mar", "Pinu_ban")),
                         age = c(50L, 80L, 60L, 20L), B = c(100, 200, 150, 50),
                         mortality = c(1, 2, 3, 4), maxANPP = c(5, 6, 7, 8))
}
testNormals <- function() list(MAT_normal = testRaster(rep(2, 16)))
## one climate: MAT = normal + shift everywhere
testClimate <- function(shift) { r <- testRaster(rep(2 + shift, 16)); names(r) <- "MAT"; r }
testVars <- c(MATanomaly = "MAT")
