test_that("classification metrics equal the reference", {
  yc <- c(0, 1, 2, 2, 1, 0, 0, 2, 1, 1, 2, 0)
  pc <- c(0, 2, 2, 2, 1, 0, 1, 2, 1, 0, 2, 0)
  P <- matrix(0.1, 12, 3)
  P[cbind(1:12, pc + 1)] <- 0.8
  m <- cv_metrics(yc, pc, "classification", P, 3)
  for (k in names(m)) expect_lt(rel_err(m[[k]], pv("classification", k)), 1e-12)
})

test_that("regression metrics on a small case", {
  m <- cv_metrics(c(1, 2, 3, 4), c(1, 2, 3, 4))
  expect_equal(m$rmse, 0)
  expect_equal(m$ccc, 1)
  expect_equal(cv_metrics(c(1, NA), c(NA, 2)), list())
})

test_that("Moran's I and its permutation p-value", {
  r <- moran_i(samples$target, sxy, permutations = 99, seed = 1)
  expect_gt(r$I, 0.3)
  expect_equal(r$p, 0.01)
  expect_null(moran_i(1:5, cbind(1:5, 1:5) * 1000)$I)
})
