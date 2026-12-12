test_that("metrics.json transcription equals the shipped file", {
  skip_if_not_installed("jsonlite")
  m <- jsonlite::fromJSON(system.file("extdata", "reference_v1", "metrics.json",
                                      package = "spatialmllab"))
  expect_identical(unlist(m$W[names(ref_metrics$W)]), ref_metrics$W)
  expect_identical(m$gwr$aicc, ref_metrics$gwr$aicc)
  expect_identical(m$gwr$tr_S, ref_metrics$gwr$tr_S)
  expect_identical(m$gwr$sigma2, ref_metrics$gwr$sigma2)
  expect_identical(m$ols_blocks_2000[names(ref_metrics$ols_blocks_2000)], ref_metrics$ols_blocks_2000)
  expect_identical(m$table_sha256, ref_metrics$table_sha256)
  expect_identical(m$variogram_target$range, ref_metrics$variogram$range)
  expect_identical(m$variogram_target$sill, ref_metrics$variogram$sill)
})

test_that("the sample table hash equals the plugin's", {
  skip_if(getRversion() < "4.5.0")
  expect_identical(table_sha256(sX, samples$target, sxy), ref_metrics$table_sha256)
})

test_that("the prediction grid rule gives 20 000 locations", {
  p <- reference_prediction_xy()
  expect_equal(nrow(p), ref_metrics$n_prediction_points)
  expect_equal(p[1, ], c(x = 500025, y = 4261975))
  expect_equal(p[nrow(p), ], c(x = 511975, y = 4250025))
  expect_equal(nrow(grid_xy(0, 100, 10, 10, 10, max_points = 20)), 20L)
  expect_equal(nrow(grid_xy(0, 100, 10, 10, 10)), 100L)
})

test_that("W of every reference design equals metrics.json (1e-9 relative)", {
  d <- nnd_diagnostics(sxy, reference_prediction_xy(), reference_folds())
  for (nm in names(ref_metrics$W)) {
    expect_lt(rel_err(d$W[[nm]], ref_metrics$W[[nm]]), 1e-9)
  }
  expect_lt(rel_err(d$W_sample, pv("W_prediction", "sample")), 1e-9)
})

test_that("CV nearest-neighbour distances equal spatialcv 0.1.1 (1e-9 m)", {
  par <- ref_csv("plugin_values", "parity_cv_nnd.csv")
  f <- reference_folds()
  for (nm in names(f)) {
    expect_lt(max(abs(cv_nnd(sxy, f[[nm]]) - par[[nm]])), 1e-9)
  }
})

test_that("nearest-neighbour distances of samples and prediction cells equal the plugin's", {
  nd <- ref_csv("plugin_values", "nnd.csv")
  d <- nnd_diagnostics(sxy, reference_prediction_xy(), reference_folds()$random)
  expect_lt(max(abs(d$sample - nd$sample)), 1e-9)
  expect_lt(max(abs(d$prediction[1:400] - nd$prediction_head)), 1e-9)
})
