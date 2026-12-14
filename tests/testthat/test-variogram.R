test_that("empirical variogram equals spatialcv 0.1.1 (lags, gamma, pair counts)", {
  e <- variogram_empirical(sxy, samples$target)
  par <- ref_csv("reference_values", "parity_variogram.csv")
  expect_lt(rel_err(e$lag, par$lag), 1e-9)
  expect_lt(rel_err(e$gamma, par$gamma), 1e-9)
  expect_identical(e$npairs, as.numeric(par$count))
})

test_that("variogram fit reproduces metrics.json and both reference model fits", {
  v <- fit_variogram(sxy, samples$target)
  expect_identical(v$model, ref_metrics$variogram$model)
  expect_equal(v$nugget, ref_metrics$variogram$nugget)
  expect_lt(rel_err(v$sill, ref_metrics$variogram$sill), 1e-9)
  expect_lt(rel_err(v$range, ref_metrics$variogram$range), 1e-9)
  for (m in c("spherical", "exponential")) {
    f <- fit_variogram(sxy, samples$target, models = m)
    g <- paste0("variogram_", m)
    expect_lt(rel_err(f$sill, pv(g, "sill")), 1e-9)
    expect_lt(rel_err(f$a, pv(g, "a")), 1e-9)
    expect_lt(rel_err(f$wss, pv(g, "wss")), 1e-9)
  }
  expect_output(print(v), "spherical")
  expect_equal(variogram_model("exponential", 0, 0.5, 1, 100), 0.5)
  expect_error(variogram_model("cubic", 1, 0, 1, 1), "Unknown")
  expect_error(variogram_empirical(sxy[1:5, ], 1:5), "ten samples")
})
