test_that("predictClimates: one row per climate and species (plus all species), no per-pixelGroup rows", {
  out <- predictClimates(testCohortData(), testPixelGroupMap(),
                         climates = list(historical_1991 = testClimate(0), projected_2050 = testClimate(1)),
                         normals = testNormals(), climateVariables = testVars,
                         gcsModel = testModel(), mcsModel = testModel(), gmcsMinAge = 30)
  expect_setequal(unique(out$climate), c("normal", "historical_1991", "projected_2050"))
  expect_setequal(unique(out$speciesCode), c("Pice_mar", "Pinu_ban", "All species"))
  expect_equal(nrow(out), 3L * 3L)
  expect_false("pixelGroup" %in% names(out))
})

test_that("predictClimates follows the model: growth is back-transformed, anomaly drives the change", {
  out <- predictClimates(testCohortData(), testPixelGroupMap(),
                         climates = list(projected_2050 = testClimate(1)), normals = testNormals(),
                         climateVariables = testVars, gcsModel = testModel(intercept = 2, slope = 0.5),
                         mcsModel = testModel(intercept = 5, slope = 2), gmcsMinAge = 30)
  a <- out[speciesCode == "All species"]
  expect_equal(a[climate == "normal", growth], exp(2))
  expect_equal(a[climate == "projected_2050", growth], exp(2.5))
  expect_equal(a[climate == "normal", mortality], 5)
  expect_equal(a[climate == "projected_2050", mortality], 7)
})

test_that("predictClimates matches calculateClimateEffect for the same climate", {
  cd <- testCohortData()
  g <- testModel(intercept = 2, slope = 0.3); m <- testModel(intercept = 10, slope = 3)
  cce <- list(climateVariablesForGMCS = testVars, currentClimateRasters = testClimate(1.5),
              historicalClimateRasters = testNormals(), gcsModel = g, mcsModel = m)
  ref <- LandR.CS::calculateClimateEffect(cd, testPixelGroupMap(), cce, gmcsGrowthLimits = c(0, 1e6),
                                          gmcsMinAge = 30, time = 2050)
  r <- unique(ref[!is.na(pred_currentGrowth), .(pixelGroup, speciesCode, B, pred_currentGrowth, pred_historicalGrowth,
                                                 pred_currentMortality, pred_historicalMortality)])
  ## the same per-pixelGroup predictions, biomass-weighted by species
  r <- r[, .(speciesB = sum(B), cg = pred_currentGrowth[1], hg = pred_historicalGrowth[1],
             cm = pred_currentMortality[1], hm = pred_historicalMortality[1]), by = .(pixelGroup, speciesCode)]
  wm <- r[, .(cg = weighted.mean(cg, speciesB), hg = weighted.mean(hg, speciesB),
              cm = weighted.mean(cm, speciesB), hm = weighted.mean(hm, speciesB)), by = speciesCode]
  out <- predictClimates(cd, testPixelGroupMap(), list(projected_2050 = testClimate(1.5)), testNormals(), testVars,
                         g, m, gmcsMinAge = 30)
  for (sp in as.character(wm$speciesCode)) {
    expect_equal(out[climate == "projected_2050" & speciesCode == sp, growth], wm[speciesCode == sp, cg])
    expect_equal(out[climate == "normal" & speciesCode == sp, growth], wm[speciesCode == sp, hg])
    expect_equal(out[climate == "projected_2050" & speciesCode == sp, mortality], wm[speciesCode == sp, cm])
    expect_equal(out[climate == "normal" & speciesCode == sp, mortality], wm[speciesCode == sp, hm])
  }
})

test_that("summaries: no Jensen gap for a linear response, a gap for a curved one", {
  hist <- setNames(lapply(c(-2, -1, 0, 1, 2), testClimate), paste0("historical_", 1991:1995))
  lin <- predictClimates(testCohortData(), testPixelGroupMap(), hist, testNormals(), testVars,
                         gcsModel = testModel(intercept = 1, slope = 0), mcsModel = testModel(intercept = 5, slope = 1),
                         gmcsMinAge = 30)
  sLin <- summariseClimateResponse(lin)$jensen
  expect_equal(sLin[speciesCode == "All species", jensenMortality], 0)
  expect_equal(sLin[speciesCode == "All species", jensenGrowthPct], 100)

  ## mortality = 5 + MATanomaly^2: mean over anomalies -2..2 is 5 + 2, so the gap is +2
  curved <- predictClimates(testCohortData(), testPixelGroupMap(), hist, testNormals(), testVars,
                            gcsModel = testModel(intercept = 1, slope = 0),
                            mcsModel = testModel(intercept = 5, slope = 0, curvature = 1), gmcsMinAge = 30)
  sCur <- summariseClimateResponse(curved)$jensen
  expect_equal(sCur[speciesCode == "All species", jensenMortality], 2)
  expect_true(all(sCur$jensenMortality > 0))
})

test_that("summaries: projected years relative to the normal and to the historical mean", {
  cl <- c(setNames(lapply(c(-1, 1), testClimate), c("historical_1991", "historical_1992")),
          list(projected_2050 = testClimate(2)))
  p <- predictClimates(testCohortData(), testPixelGroupMap(), cl, testNormals(), testVars,
                       gcsModel = testModel(intercept = 0, slope = 0.1),
                       mcsModel = testModel(intercept = 5, slope = 0, curvature = 1), gmcsMinAge = 30)
  b <- summariseClimateResponse(p)$byYear[speciesCode == "All species"]
  expect_equal(b$year, 2050L)
  expect_equal(b$growthVsNormalPct, 100 * exp(0.2))
  expect_equal(b$mortalityVsNormal, 4)        # 5 + 2^2 vs 5
  expect_equal(b$mortalityVsNormalPct, 100 * 9 / 5)  # ratio of means: 9 vs 5
  expect_equal(b$mortalityVsHistorical, 3)    # vs mean(5 + 1, 5 + 1)
})

test_that("parallel and sequential predictions agree", {
  withr::local_envvar(RSTUDIO = "", POSITRON = "")
  cl <- c(setNames(lapply(c(-1, 0, 1), testClimate), paste0("historical_", 1991:1993)),
          setNames(lapply(c(0.5, 1, 2), testClimate), paste0("projected_", 2050:2052)))
  args <- list(testCohortData(), testPixelGroupMap(), cl, testNormals(), testVars,
               gcsModel = testModel(intercept = 0, slope = 0.1),
               mcsModel = testModel(intercept = 5, slope = 0, curvature = 1), gmcsMinAge = 30)
  one <- do.call(predictClimates, c(args, cores = 1L))
  two <- do.call(predictClimates, c(args, cores = 2L))
  data.table::setkey(one, climate, speciesCode); data.table::setkey(two, climate, speciesCode)
  expect_equal(one, two, ignore_attr = TRUE)
  expect_equal(attr(one, "references"), attr(two, "references"))
})

test_that("dead parallel workers (NULL results) are an error, not silently dropped", {
  expect_error(.stopIfErrors(list(1, NULL, 2)), "1 of 3 parallel predictions did not deliver")
  expect_silent(.stopIfErrors(list(1, 2)))
})

test_that("predictClimates rejects unnamed or reserved climate names", {
  expect_error(predictClimates(testCohortData(), testPixelGroupMap(), list(testClimate(0)), testNormals(), testVars,
                               testModel(), testModel(), 30), "uniquely named")
  expect_error(predictClimates(testCohortData(), testPixelGroupMap(), list(normal = testClimate(0)), testNormals(),
                               testVars, testModel(), testModel(), 30), "not 'normal'")
})

test_that("figures are written", {
  cl <- c(setNames(lapply(c(-1, 1), testClimate), c("historical_1991", "historical_1992")),
          setNames(lapply(c(0.5, 1, 2), testClimate), paste0("projected_", 2050:2052)))
  p <- predictClimates(testCohortData(), testPixelGroupMap(), cl, testNormals(), testVars,
                       gcsModel = testModel(intercept = 0, slope = 0.1),
                       mcsModel = testModel(intercept = 5, slope = 0, curvature = 1), gmcsMinAge = 30)
  s <- summariseClimateResponse(p)
  td <- withr::local_tempdir()
  f <- plotClimateResponse(s$byYear, s$jensen, td, caption = "test")
  expect_true(all(file.exists(f)))
})

test_that("predictClimates works on initial cohorts without a mortality column (as from Biomass_borealDataPrep)", {
  cd <- testCohortData()[, .(pixelGroup, speciesCode, age, B)]
  out <- predictClimates(cd, testPixelGroupMap(), list(projected_2050 = testClimate(1)), testNormals(), testVars,
                         testModel(), testModel(), gmcsMinAge = 30)
  ref <- predictClimates(testCohortData(), testPixelGroupMap(), list(projected_2050 = testClimate(1)), testNormals(),
                         testVars, testModel(), testModel(), gmcsMinAge = 30)
  expect_equal(out, ref)
})

test_that("forking is only used where it is safe, and the default core count is bounded", {
  withr::local_envvar(RSTUDIO = "", POSITRON = "")
  expect_false(suppressMessages(.canFork(1L)))
  if (.Platform$OS.type == "unix") expect_true(.canFork(2L))
  withr::local_envvar(POSITRON = "1")
  expect_message(expect_false(.canFork(4L)), "one at a time")
  expect_true(.defaultCores() >= 1L && .defaultCores() <= 8L)
})

test_that("fold spread: ensemble as getModelPred(), per-fold columns, jackknife interval", {
  cl <- c(setNames(lapply(c(-1, 1), testClimate), c("historical_1991", "historical_1992")),
          list(projected_2050 = testClimate(2)))
  g <- testModelFolds(intercept = 1, slopes = c(0.1, 0.2, 0.3))
  m <- testModelFolds(intercept = 10, slopes = c(1, 2, 3))
  p <- predictClimates(testCohortData(), testPixelGroupMap(), cl, testNormals(), testVars,
                       gcsModel = g, mcsModel = m, gmcsMinAge = 30)
  a <- p[climate == "projected_2050" & speciesCode == "All species"]
  ## the ensemble is unchanged: getModelPred() on all folds (log-scale mean for growth)
  expect_equal(a$growth, exp(1 + 0.2 * 2))
  expect_equal(a$mortality, 10 + 2 * 2)
  expect_equal(c(a$growth_f1, a$growth_f2, a$growth_f3), exp(1 + c(0.1, 0.2, 0.3) * 2))
  expect_equal(c(a$mortality_f1, a$mortality_f3), 10 + c(1, 3) * 2)

  b <- summariseClimateResponse(p)$byYear[speciesCode == "All species"]
  ## mortality % of normal per fold: (10 + 2s) / 10
  x <- 100 * (10 + c(1, 2, 3) * 2) / 10
  se <- sqrt(2 / 3 * sum((x - mean(x))^2))
  expect_equal(b$mortalityVsNormalPct, 140)
  expect_equal(b$mortalityVsNormalPct_se, se)
  expect_equal(c(b$mortalityVsNormalPct_lo, b$mortalityVsNormalPct_hi), 140 + c(-1, 1) * 1.96 * se)
  ## growth % of normal per fold: exp(2s) * 100
  xg <- 100 * exp(c(0.1, 0.2, 0.3) * 2)
  expect_equal(b$growthVsNormalPct_se, sqrt(2 / 3 * sum((xg - mean(xg))^2)))
  expect_true(all(b$growthVsNormalPct_lo < b$growthVsNormalPct & b$growthVsNormalPct < b$growthVsNormalPct_hi))

  td <- withr::local_tempdir()
  f <- plotClimateResponse(summariseClimateResponse(p)$byYear, NULL, td)
  expect_true(all(file.exists(f)))
})
