# spatialmllab 0.1.1

* Tests no longer depend on bit-exact decimal parsing, which differs on platforms without
  long double (macOS arm64).
* `cross_validate()`, `aoa_train()`, `cv_nnd()` and `nnd_diagnostics()` stop with an error
  when the fold set does not have one entry per sample (before, folds built for another
  table ran and gave wrong metrics).
* `ols_fit()`, `gwr_fit()`, `mgwr_fit()` and `aoa_train()` refuse a categorical level count
  below the highest code plus one (before, the top codes silently got all-zero dummies).
* Missing values in `y` or `X` stop the fit with an error naming the first such row, and
  `predict()` names the covariates missing from `newdata`.
* Coordinates that look like longitude and latitude in degrees give a warning.
* `gwr_fit()` warns when an adaptive bandwidth exceeds the number of samples.
* Documented that the golden-section bandwidth search, like PySAL mgwr, does not score the
  bounds of its interval, and that block folds depend on the seed only through ties.
* The reference values are shipped in `inst/extdata/reference_values`; the example manifest
  uses neutral key names in its `software` block (older key names are still read).

# spatialmllab 0.1.0

* First version: validation designs (random, blocks, hexagons, clusters, buffered LOO,
  kNNDM), nearest-neighbour distance diagnostics, semivariogram fit, OLS, GWR, MGWR,
  cross-validation metrics, Moran's I, dissimilarity index and area of applicability, and a
  reader for JSON run manifests (schema 1).
* The test suite reproduces the `reference_v1` reference values.
