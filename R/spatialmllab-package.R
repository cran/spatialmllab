# SPDX-License-Identifier: GPL-2.0-or-later

#' spatialmllab: spatial validation, GWR and area of applicability
#'
#' Spatial validation, local regression and area of applicability in base R:
#' validation designs ([make_folds()]), nearest-neighbour distance diagnostics
#' ([nnd_diagnostics()], [wasserstein1()]), semivariograms ([fit_variogram()]), OLS
#' ([ols_fit()]), GWR ([gwr_fit()]) and MGWR ([mgwr_fit()]), cross-validation
#' ([cross_validate()], [cv_metrics()], [moran_i()]), the dissimilarity index and area of
#' applicability ([aoa_train()]) and JSON run manifests ([read_manifest()]).
#' The test suite reproduces the bundled reference study ([reference_samples()]), checked
#' against reference values from an independent Python implementation.
#'
#' @keywords internal
#' @importFrom stats predict
"_PACKAGE"
