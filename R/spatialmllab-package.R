# SPDX-License-Identifier: GPL-2.0-or-later

#' spatialmllab: spatial validation, GWR and area of applicability
#'
#' The analytical core of the QGIS plugin 02SpatialML (`zero2spatialml`) in base R:
#' validation designs ([make_folds()]), nearest-neighbour distance diagnostics
#' ([nnd_diagnostics()], [wasserstein1()]), semivariograms ([fit_variogram()]), OLS
#' ([ols_fit()]), GWR ([gwr_fit()]) and MGWR ([mgwr_fit()]), cross-validation
#' ([cross_validate()], [cv_metrics()], [moran_i()]), the dissimilarity index and area of
#' applicability ([aoa_train()]) and the plugin's run manifest ([read_manifest()]).
#' The test suite reproduces the plugin's reference values ([reference_samples()]).
#'
#' @keywords internal
#' @importFrom stats predict
"_PACKAGE"
