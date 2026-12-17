test_that("addInsectCovariates: zero baMPB only when the models were fitted with it", {
  cd <- data.table::data.table(pixelGroup = 1:2, speciesCode = "Pinu_con")
  m <- list(Fold1 = list(valData = data.frame(MAT = 0, baMPB = 0, obs = 0)))
  out <- addInsectCovariates(data.table::copy(cd), m)
  expect_equal(out$baMPB, c(0, 0))
  m0 <- list(Fold1 = list(valData = data.frame(MAT = 0, obs = 0)))
  expect_false("baMPB" %in% names(addInsectCovariates(data.table::copy(cd), m0)))
})
