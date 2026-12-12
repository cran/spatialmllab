# SPDX-License-Identifier: GPL-2.0-or-later
# The reference_v1 study of the QGIS plugin zero2spatialml (shipped in inst/extdata).

ref_file <- function(...) {
  path <- system.file("extdata", ..., package = "spatialmllab")
  if (!nzchar(path)) stop("Reference file not found: ", file.path(...), call. = FALSE)
  path
}

#' The reference sample table
#'
#' The 400 samples of the plugin's demo landscape (seed 7): a synthetic 12 km x 12 km
#' landscape on a 50 m grid in EPSG:32635 whose target follows the planted truth
#' \deqn{y = 2 + 3\sin(\pi c_2) + \left(1 + \tfrac{2u}{L}\right) c_1 + 1.5\,\mathbf{1}[c_4 = 2] + \varepsilon_s + \varepsilon}
#' with samples drawn in eight clusters across the western two thirds. `c4` is categorical and
#' stored as the integer codes `0..3` of its sorted levels, as in the plugin.
#'
#' @return A data frame with columns `fid`, `x`, `y`, `target`, `c1` to `c5`.
#' @examples
#' head(reference_samples())
#' @export
reference_samples <- function() {
  utils::read.csv(ref_file("reference_v1", "samples.csv"))
}

#' The reference fold vectors
#'
#' Fold vectors of the reference study written by the plugin (`random`, `blocks_2000`,
#' `cluster`, `knndm`; seed 42, \eqn{k = 5}), converted to `1..k`.
#'
#' @return A named list of `sml_folds` objects.
#' @examples
#' lengths(lapply(reference_folds(), test_ids_of))
#' @export
reference_folds <- function() {
  f <- utils::read.csv(ref_file("reference_v1", "folds.csv"))
  s <- reference_samples()
  out <- lapply(names(f)[-1L], function(nm) {
    fs <- as_folds(f[[nm]], sub("_.*$", "", nm), zero_based = TRUE)
    fs$xy <- as_xy(s[, c("x", "y")])
    if (nm == "blocks_2000") fs$size <- 2000
    fs
  })
  stats::setNames(out, names(f)[-1L])
}

#' Test fold ids of a design
#'
#' @param folds An `sml_folds` object.
#' @return Sorted integer vector of the fold ids that are tested.
#' @examples
#' test_ids_of(reference_folds()$random)
#' @export
test_ids_of <- function(folds) test_ids(folds)

#' Prediction locations of the reference study
#'
#' Cell centres of the 240 x 240 demo grid (50 m cells, \eqn{x_{min} = 500000},
#' \eqn{y_{max} = 4262000}): every cell is valid, and 20 000 cells are picked at evenly spaced
#' positions of the row-major cell order, as the plugin's `CovariateStack.valid_cells` does.
#'
#' @param max_points Number of locations (20 000 in the plugin).
#' @return A two-column matrix of coordinates.
#' @examples
#' dim(reference_prediction_xy())
#' @export
reference_prediction_xy <- function(max_points = 20000L) {
  grid_xy(x_min = 500000, y_max = 4262000, cell = 50, cols = 240L, rows = 240L,
          max_points = max_points)
}

#' Regular subsample of raster cell centres
#'
#' The rule the plugin uses to pick prediction locations from a covariate grid: a stride is
#' chosen so that at most four times `max_points` cells remain, and when more than
#' `max_points` remain, cells at the evenly spaced positions
#' \eqn{\lfloor i\,(m-1)/(\text{max\_points}-1) \rfloor} of the row-major order are kept. All
#' cells are taken as valid.
#'
#' @param x_min,y_max Grid corner (west edge, north edge).
#' @param cell Cell size.
#' @param cols,rows Grid dimensions.
#' @param max_points Maximum number of locations.
#' @return A two-column matrix of cell-centre coordinates.
#' @examples
#' grid_xy(0, 100, 10, 10, 10, max_points = 20)
#' @export
grid_xy <- function(x_min, y_max, cell, cols, rows, max_points = 20000L) {
  stride <- 1L
  while ((rows %/% stride) * (cols %/% stride) > max_points * 4) stride <- stride + 1L
  rr <- seq.int(stride %/% 2L, rows - 1L, by = stride)
  cc <- seq.int(stride %/% 2L, cols - 1L, by = stride)
  r <- rep(rr, each = length(cc))
  c <- rep(cc, times = length(rr))
  m <- length(r)
  if (m > max_points) {
    pick <- floor(seq(0, m - 1, length.out = max_points)) + 1
    r <- r[pick]
    c <- c[pick]
  }
  cbind(x = x_min + (c + 0.5) * cell, y = y_max - (r + 0.5) * cell)
}

#' Prediction locations from a raster
#'
#' Cell centres of a `terra::SpatRaster` whose cells are valid in every layer, subsampled with
#' the rule of [grid_xy()] (a regular stride, then evenly spaced positions of the row-major
#' order of the valid cells). Needs the terra package.
#'
#' @param r A `SpatRaster`.
#' @param max_points Maximum number of locations.
#' @return A two-column matrix of coordinates.
#' @examples
#' \donttest{
#' if (requireNamespace("terra", quietly = TRUE)) {
#'   r <- terra::rast(nrows = 20, ncols = 20, xmin = 0, xmax = 1000, ymin = 0, ymax = 1000,
#'                    vals = 1)
#'   dim(raster_prediction_xy(r, 50))
#' }
#' }
#' @export
raster_prediction_xy <- function(r, max_points = 20000L) {
  if (!requireNamespace("terra", quietly = TRUE)) {
    stop("raster_prediction_xy() needs the terra package.", call. = FALSE)
  }
  rows <- terra::nrow(r)
  cols <- terra::ncol(r)
  stride <- 1L
  while ((rows %/% stride) * (cols %/% stride) > max_points * 4) stride <- stride + 1L
  rr <- seq.int(stride %/% 2L, rows - 1L, by = stride)
  cc <- seq.int(stride %/% 2L, cols - 1L, by = stride)
  cell <- terra::cellFromRowCol(r, rep(rr, each = length(cc)) + 1L, rep(cc, times = length(rr)) + 1L)
  v <- as.matrix(terra::extract(r, cell))
  cell <- cell[stats::complete.cases(v)]
  if (length(cell) > max_points) cell <- cell[floor(seq(0, length(cell) - 1, length.out = max_points)) + 1]
  xy <- terra::xyFromCell(r, cell)
  colnames(xy) <- c("x", "y")
  xy
}
