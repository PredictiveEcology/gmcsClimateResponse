test_that("predictClimates: one row per climate, pixelGroup and modelled species", {
  out <- predictClimates(testCohortData(), testPixelGroupMap(),
                         climates = list(historical_1991 = testClimate(0), projected_2050 = testClimate(1)),
                         normals = testNormals(), climateVariables = testVars,
                         gcsModel = testModel(), mcsModel = testModel(), gmcsMinAge = 30)
  expect_setequal(unique(out$climate), c("normal", "historical_1991", "projected_2050"))
  ## the age-20 cohort is below gmcsMinAge, as in calculateClimateEffect()
  expect_equal(nrow(out), 3L * 3L)
  expect_false(any(out$pixelGroup == 2 & out$speciesCode == "Pinu_ban"))
})

test_that("predictClimates follows the model: growth is back-transformed, anomaly drives the change", {
  out <- predictClimates(testCohortData(), testPixelGroupMap(),
                         climates = list(projected_2050 = testClimate(1)), normals = testNormals(),
                         climateVariables = testVars, gcsModel = testModel(intercept = 2, slope = 0.5),
                         mcsModel = testModel(intercept = 5, slope = 2), gmcsMinAge = 30)
  expect_equal(unique(out[climate == "normal", growth]), exp(2))
  expect_equal(unique(out[climate == "projected_2050", growth]), exp(2.5))
  expect_equal(unique(out[climate == "normal", mortality]), 5)
  expect_equal(unique(out[climate == "projected_2050", mortality]), 7)
})

test_that("predictClimates matches calculateClimateEffect for the same climate", {
  cd <- testCohortData()
  g <- testModel(intercept = 2, slope = 0.3); m <- testModel(intercept = 10, slope = 3)
  cce <- list(climateVariablesForGMCS = testVars, currentClimateRasters = testClimate(1.5),
              historicalClimateRasters = testNormals(), gcsModel = g, mcsModel = m)
  ref <- LandR.CS::calculateClimateEffect(cd, testPixelGroupMap(), cce, gmcsGrowthLimits = c(0, 1e6),
                                          gmcsMinAge = 30, time = 2050)
  out <- predictClimates(cd, testPixelGroupMap(), list(projected_2050 = testClimate(1.5)), testNormals(), testVars,
                         g, m, gmcsMinAge = 30)
  w <- data.table::dcast(out, pixelGroup + speciesCode ~ climate, value.var = c("growth", "mortality"))
  r <- unique(ref[!is.na(pred_currentGrowth), .(pixelGroup, speciesCode, pred_currentGrowth, pred_historicalGrowth,
                                                 pred_currentMortality, pred_historicalMortality)])
  j <- w[r, on = c("pixelGroup", "speciesCode")]
  expect_equal(j$growth_projected_2050, j$pred_currentGrowth)
  expect_equal(j$growth_normal, j$pred_historicalGrowth)
  expect_equal(j$mortality_projected_2050, j$pred_currentMortality)
  expect_equal(j$mortality_normal, j$pred_historicalMortality)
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
  expect_equal(b$mortalityVsHistorical, 3)    # vs mean(5 + 1, 5 + 1)
})

test_that("yearClimate picks one year's layers and fails clearly if absent", {
  r <- c(testRaster(rep(1, 16)), testRaster(rep(2, 16))); names(r) <- c("year2020", "year2021")
  out <- yearClimate(list(MAT = r, CMI = r), c("MAT", "CMI"), 2021)
  expect_named(out, c("MAT", "CMI"))
  expect_equal(unique(terra::values(out[["MAT"]], mat = FALSE)), 2)
  expect_error(yearClimate(list(MAT = r), "MAT", 2030), "year2030")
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
