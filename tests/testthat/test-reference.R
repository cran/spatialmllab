# Decimal numbers are parsed with long double accumulation; where R has none (macOS arm64,
# noLD builds) R literals and read.csv() can be one ulp off, so numbers are compared with a
# tolerance of a few ulp and the byte-level hash only where long double is wider than double.
has_wide_ld <- isTRUE(.Machine$sizeof.longdouble > 8)

test_that("metrics.json transcription equals the shipped file", {
  skip_if_not_installed("jsonlite")
  m <- jsonlite::fromJSON(system.file("extdata", "reference_v1", "metrics.json",
                                      package = "spatialmllab"))
  tol <- 1e-14
  expect_equal(unlist(m$W[names(ref_metrics$W)]), ref_metrics$W, tolerance = tol)
  expect_equal(m$gwr$aicc, ref_metrics$gwr$aicc, tolerance = tol)
  expect_equal(m$gwr$tr_S, ref_metrics$gwr$tr_S, tolerance = tol)
  expect_equal(m$gwr$sigma2, ref_metrics$gwr$sigma2, tolerance = tol)
  expect_equal(m$ols_blocks_2000[names(ref_metrics$ols_blocks_2000)], ref_metrics$ols_blocks_2000,
               tolerance = tol)
  expect_identical(m$table_sha256, ref_metrics$table_sha256)
  expect_equal(m$variogram_target$range, ref_metrics$variogram$range, tolerance = tol)
  expect_equal(m$variogram_target$sill, ref_metrics$variogram$sill, tolerance = tol)
})

test_that("the sample table hash equals the reference", {
  skip_if(getRversion() < "4.5.0")
  skip_if_not(has_wide_ld, "decimal parsing without long double can differ by one ulp")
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
  par <- ref_csv("reference_values", "parity_cv_nnd.csv")
  f <- reference_folds()
  for (nm in names(f)) {
    expect_lt(max(abs(cv_nnd(sxy, f[[nm]]) - par[[nm]])), 1e-9)
  }
})

test_that("nearest-neighbour distances of samples and prediction cells equal the reference", {
  nd <- ref_csv("reference_values", "nnd.csv")
  d <- nnd_diagnostics(sxy, reference_prediction_xy(), reference_folds()$random)
  expect_lt(max(abs(d$sample - nd$sample)), 1e-9)
  expect_lt(max(abs(d$prediction[1:400] - nd$prediction_head)), 1e-9)
})
