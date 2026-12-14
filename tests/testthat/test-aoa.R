test_that("AOA with unit weights and no folds equals the reference", {
  a <- aoa_train(sX, cat = c(c4 = 4))
  ref <- ref_csv("reference_values", "aoa_unit_nofolds.csv")
  expect_lt(rel_err(a$d_bar, pv("aoa_unit_nofolds", "d_bar")), 1e-12)
  expect_lt(rel_err(a$threshold, pv("aoa_unit_nofolds", "threshold")), 1e-12)
  expect_lt(rel_err(a$train_di, ref$train_di), 1e-12)
})

test_that("weighted AOA on the blocks_2000 design equals the reference", {
  w <- c(c1 = 1, c2 = 0.6, c3 = 0.3, c4 = 0.2, c5 = 0)
  a <- aoa_train(sX, w, reference_folds()$blocks_2000, cat = c(c4 = 4))
  ref <- ref_csv("reference_values", "aoa_weighted_blocks.csv")
  expect_lt(rel_err(a$d_bar, pv("aoa_weighted_blocks", "d_bar")), 1e-12)
  expect_lt(rel_err(a$threshold, pv("aoa_weighted_blocks", "threshold")), 1e-12)
  expect_lt(rel_err(a$train_di, ref$train_di), 1e-12)
  nd <- sX[1:25, ]
  nd[, 1:3] <- nd[, 1:3] + 0.5
  p <- predict(a, nd)
  expect_lt(rel_err(p$DI, ref$new_di[1:25]), 1e-12)
  expect_identical(p$AOA, p$DI <= a$threshold)
  nd[1, 1] <- NA
  expect_true(is.na(predict(a, nd)$DI[1]))
  expect_output(print(a), "sml_aoa")
})

test_that("AOA with buffered LOO and weight checks", {
  s <- samples[1:100, ]
  a <- aoa_train(s[, c("c1", "c2")], folds = make_folds(s[, c("x", "y")], "bloo", radius = 200))
  expect_true(all(is.finite(a$train_di)))
  expect_error(aoa_train(sX, c(0, 0, 0, 0, 0)), "zero")
  expect_error(aoa_train(sX, c(1, 1)), "do not match")
  expect_equal(aoa_threshold(c(0.1, 0.2, 0.25, 0.3, 0.9)), 0.45)
})

test_that("AOA refuses fold sets of another length and missing columns", {
  f <- make_folds(sxy[1:100, ], "random", k = 5)
  expect_error(aoa_train(sX, cat = c(c4 = 4), folds = f), "100 entries but the data have 400 rows")
  a <- aoa_train(sX[, 1:3])
  expect_error(predict(a, sX[1:3, 1:2]), "lacks the covariate used in the fit: c3")
})
