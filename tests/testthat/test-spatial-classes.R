test_that("sf points are accepted as coordinates", {
  skip_if_not_installed("sf")
  pts <- sf::st_as_sf(samples[1:50, ], coords = c("x", "y"), crs = 32635)
  f1 <- make_folds(pts, "blocks", k = 3, size = 1000)
  f2 <- make_folds(sxy[1:50, ], "blocks", k = 3, size = 1000)
  expect_identical(f1$fold, f2$fold)
})

test_that("raster_prediction_xy follows the reference grid rule", {
  skip_if_not_installed("terra")
  r <- terra::rast(nrows = 240, ncols = 240, xmin = 500000, xmax = 512000, ymin = 4250000,
                   ymax = 4262000, vals = 1)
  expect_equal(unname(raster_prediction_xy(r)), unname(reference_prediction_xy()))
})
