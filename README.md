# gmcsClimateResponse

The climate response of a fixed forest. The GMCS growth and mortality models (gmcsDataPrep) predict for the
initial cohorts (Biomass_borealDataPrep), held fixed (no succession, ageing or disturbance), under:

- every projected climate year (e.g. 2020-2060),
- every historical year that makes up the climate normal (1991-2020), and
- the climate normal.

This separates the models' response to climate from stand dynamics, which a Biomass_core run mixes with
ageing. Comparing the mean of the historical-year predictions with the prediction at the normal estimates
the **Jensen gap**: Biomass_core (via LandR.CS's `calculateClimateEffect()`) measures every climate effect
against the prediction at the normal, which differs from the mean prediction over the years making up the
normal when the models are non-linear.

All covariate building and prediction use LandR.CS's exported functions (`cohortCovariates()`,
`climateCovariates()`, `normalCovariates()`, `getModelPred()`), the same ones `calculateClimateEffect()` uses,
so the predictions are those Biomass_core would make for the same cohorts and climate (a test checks this).

## Outputs (in `outputPath(sim)`)

- `gmcsClimateBySpecies.csv`: biomass-weighted mean growth and mortality by climate (normal, each historical and
  projected year) and species. Per-pixelGroup predictions are not saved: they are very large, and one climate year on a
  fixed forest is not ecologically meaningful on its own.
- `gmcsJensen.csv`: by species, the prediction at the normal, the historical mean and the Jensen gap.
- `gmcsResponseByYear.csv`: by species and projected year, predictions relative to the normal and to the
  historical mean.
- `figures/climateResponse_growth.png`, `figures/climateResponse_mortality.png`.

## Use

Run instead of Biomass_core, after gmcsDataPrep, canClimateData and Biomass_borealDataPrep. canClimateData
must provide the projected years and the historical annual years (1991-2020) as well as the normals.

Tests (no SpaDES needed): `Rscript -e 'library(testthat); library(data.table); library(LandR.CS);
for (f in list.files("R", full.names = TRUE)) source(f); test_dir("tests/testthat")'`
