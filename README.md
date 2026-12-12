# spatialmllab

spatialmllab is the analytical core of the QGIS plugin
[02SpatialML](https://gitlab.com/geophilo1/zero2spatialml) (`zero2spatialml`) in base R. It
covers the steps of a predictive-mapping study that decide whether a map can be trusted:

- validation designs: random k-fold, square and hexagonal blocks, coordinate clusters,
  buffered leave-one-out and kNNDM (`make_folds()`);
- nearest-neighbour distance diagnostics of a design against the prediction task, with the
  Wasserstein-1 distance (`nnd_diagnostics()`, `wasserstein1()`);
- the empirical semivariogram and a Cressie weighted least squares fit (`fit_variogram()`);
- OLS, geographically weighted regression and multiscale GWR (`ols_fit()`, `gwr_fit()`,
  `mgwr_fit()`);
- cross-validation on a fixed design, pooled metrics and Moran's I of residuals
  (`cross_validate()`, `cv_metrics()`, `moran_i()`);
- the dissimilarity index and area of applicability (`aoa_train()`);
- the plugin's JSON run manifest and NumPy sample table (`read_manifest()`, `read_npz()`).

The package imports only base R (`stats`, `utils`, `tools`). `sf` points and `terra` rasters
are accepted when those packages are installed. The test suite reproduces the plugin's
reference study (`tests/fixtures/reference_v1` of the plugin) to $10^{-9}$ relative.

## Installation

```r
# from GitLab
install.packages("remotes")
remotes::install_gitlab("geophilo1/spatialmllab")
```

## Usage

```r
library(spatialmllab)

s <- reference_samples()                   # 400 samples of the plugin's demo landscape
xy <- s[, c("x", "y")]
pred <- reference_prediction_xy()          # 20 000 prediction cells

# validation designs and how well each mimics the prediction task
folds <- list(
  random = make_folds(xy, "random", k = 5),
  blocks = make_folds(xy, "blocks", k = 5, size = 2000),
  knndm  = make_folds(xy, "knndm", k = 5, pred_xy = pred)
)
nnd_diagnostics(xy, pred, folds)$W          # metres; smaller is closer to the task

# OLS baseline cross-validated on each design
sapply(folds, function(f) {
  cross_validate("ols", s[, paste0("c", 1:5)], s$target, xy, f,
                 cat = c(c4 = 4), permutations = 0)$metrics$rmse
})

# GWR with the bandwidth chosen on AICc, and the area of applicability
g <- gwr_fit(s[, c("c1", "c2")], s$target, xy)
a <- aoa_train(s[, paste0("c", 1:5)], folds = folds$knndm, cat = c(c4 = 4))
```

The vignette `vignette("spatialmllab")` walks through the whole study.

## Methods

The design is judged by the Wasserstein-1 distance between the distribution of distances
from prediction locations to their nearest sample, $\hat{G}_{ij}$, and the distribution of
distances from held-out samples to their nearest training sample, $\hat{G}^{*}_{j}$:

$$
W = \int_0^{\infty} \left|\hat{G}_{ij}(d) - \hat{G}^{*}_{j}(d)\right|\,\mathrm{d}d .
$$

GWR estimates local coefficients with an adaptive bisquare kernel,

$$
\hat{\beta}(u_i) = (X^\top W_i X)^{-1} X^\top W_i y,\qquad
w_{ij} = \left(1 - (d_{ij}/d_{k})^2\right)^2 \mathbf{1}[d_{ij} < d_{k}] ,
$$

and selects the bandwidth by golden-section search on

$$
\mathrm{AIC_c} = 2n\ln\hat{\sigma} + n\ln 2\pi + n\,\frac{n + \operatorname{tr}S}{n - 2 - \operatorname{tr}S} .
$$

The area of applicability is the set of points whose dissimilarity index stays below the
outlier bound of the cross-validated training indices:

$$
\mathrm{DI}(x) = \frac{\min_i d(x, x_i)}{\bar{d}},\qquad
\text{AOA} = \{x : \mathrm{DI}(x) \le Q_3 + 1.5\,\mathrm{IQR}\} .
$$

## Agreement with the plugin

| Quantity | Reference | Agreement |
|---|---|---|
| kNNDM fold vector | `folds.csv` | identical |
| $W$ of four designs | `metrics.json` | $< 10^{-9}$ relative |
| CV nearest-neighbour distances | spatialcv 0.1.1 (`parity.json`) | $< 10^{-9}$ m |
| GWR coefficients, AICc, $\operatorname{tr}S$, $\hat\sigma^2$ (80 neighbours) | `gwr_coefficients.csv`, `metrics.json` | $< 10^{-9}$ relative |
| GWR fixed Gaussian (1000 m) | GeoStats Lab `calculate_gwr` | $< 10^{-8}$ relative |
| OLS CV metrics on 2 km blocks | `metrics.json` | $< 10^{-9}$ relative |
| semivariogram fit | `metrics.json`, spatialcv 0.1.1 | $< 10^{-9}$ relative |
| sample table SHA-256 | `metrics.json` | identical |
| GWR bandwidth search, MGWR, AOA, VIF, metrics | plugin engines (`data-raw/`) | $10^{-6}$ to $10^{-12}$ |

Random, block and cluster fold labels use R's random number generator and differ from the
plugin's for the same seed; block membership does not.

## Citation

```r
citation("spatialmllab")
```

## Contributing

Bug reports, questions and merge requests are welcome; see [CONTRIBUTING.md](https://gitlab.com/geophilo1/spatialmllab/-/blob/main/CONTRIBUTING.md).
The project follows a [Code of Conduct](https://gitlab.com/geophilo1/spatialmllab/-/blob/main/CODE_OF_CONDUCT.md).

## Licence

GPL (>= 2); the full text is in [LICENSE](https://gitlab.com/geophilo1/spatialmllab/-/blob/main/LICENSE).
