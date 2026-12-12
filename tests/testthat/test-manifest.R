mpath <- system.file("extdata", "manifest", "reference_run.json", package = "spatialmllab")

test_that("read_npz reads the plugin's savez layout", {
  z <- read_npz(sub("json$", "table.npz", mpath))
  expect_setequal(names(z), c("X", "y", "xy", "fids"))
  expect_equal(dim(z$X), c(400L, 5L))
  expect_equal(z$X[, 1], samples$c1)
  expect_equal(z$xy[, 2], samples$y)
  expect_identical(as.integer(z$fids), samples$fid)
})

test_that("read_manifest returns the table, folds and a matching hash", {
  skip_if_not_installed("jsonlite")
  m <- read_manifest(mpath)
  expect_s3_class(m, "sml_manifest")
  if (getRversion() >= "4.5.0") expect_true(m$hash_ok)
  expect_identical(m$folds$knndm$fold, reference_folds()$knndm$fold)
  expect_identical(m$cat, c(c4 = 4L))
  cv <- cross_validate("ols", m$table[, m$data$table$names], m$table$target,
                       m$table[, c("x", "y")], m$folds$blocks_2000, cat = m$cat,
                       permutations = 0)
  saved <- m$data$cv[["ols|blocks_2000"]]$metrics
  for (k in c("rmse", "mae", "r2", "bias", "ccc")) {
    expect_lt(rel_err(cv$metrics[[k]], saved[[k]]), 1e-9)
  }
  expect_output(print(m), "sml_manifest")
})
