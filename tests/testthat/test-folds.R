test_that("kNNDM reproduces the reference fold vector exactly", {
  f <- make_folds(sxy, "knndm", k = 5, pred_xy = reference_prediction_xy())
  expect_identical(f$fold, reference_folds()$knndm$fold)
  expect_lt(rel_err(f$W, pv("knndm", "W")), 1e-9)
  expect_match(f$note, "Ward clusters merged into 5 folds")
})

test_that("square blocks give the reference block membership", {
  f <- make_folds(sxy, "blocks", k = 5, size = 2000)
  expect_equal(length(unique(f$blocks)), pv("blocks", "n_blocks_2000"))
  expect_equal(length(unique(make_folds(sxy, "blocks", 5, size = 1000)$blocks)),
               pv("blocks", "n_blocks_1000"))
  # every block of the reference blocks_2000 folds lies in one fold
  ref <- reference_folds()$blocks_2000$fold
  expect_true(all(tapply(ref, f$blocks, function(v) length(unique(v))) == 1L))
  expect_equal(sort(unique(f$fold)), 1:5)
})

test_that("hexagonal block ids equal the reference", {
  hx <- ref_csv("reference_values", "hex_1500.csv")
  f <- make_folds(sxy, "hex", k = 5, size = 1500)
  key <- hx$q * 1000003 + hx$r
  expect_equal(length(unique(f$blocks)), pv("hex", "n_blocks_1500"))
  expect_identical(f$blocks, match(key, sort(unique(key))))
})

test_that("random and cluster designs are balanced, seeded and leave the RNG alone", {
  set.seed(1)
  before <- .Random.seed
  r1 <- make_folds(sxy, "random", k = 5, seed = 3)
  expect_identical(.Random.seed, before)
  r2 <- make_folds(sxy, "random", k = 5, seed = 3)
  expect_identical(r1$fold, r2$fold)
  expect_equal(as.vector(table(r1$fold)), rep(80L, 5))
  cl <- make_folds(sxy, "cluster", k = 5)
  expect_equal(sort(unique(cl$fold)), 1:5)
  expect_identical(cl$fold[1], 1L)
})

test_that("buffered LOO removes the buffer from the training set", {
  f <- make_folds(sxy, "bloo", radius = 500)
  expect_equal(f$k, 400L)
  d <- sqrt((sxy$x - sxy$x[1])^2 + (sxy$y - sxy$y[1])^2)
  expect_identical(train_rows(f, 1), d > 500)
  w <- wasserstein1(cv_nnd(sxy, f), nnd_diagnostics(sxy, reference_prediction_xy(), f)$prediction)
  expect_lt(rel_err(w, pv("bloo", "W_500")), 1e-9)
})

test_that("invalid input is refused", {
  expect_error(make_folds(sxy[1:2, ], "random"), "at least three")
  expect_error(make_folds(sxy, "blocks", size = -1), "positive block size")
  expect_error(make_folds(sxy, "blocks", k = 50, size = 5000), "blocks hold samples")
  expect_error(make_folds(sxy, "bloo"), "radius")
  expect_error(make_folds(sxy, "knndm"), "prediction locations")
  expect_error(make_folds(sxy, "random", k = 1), "between 2")
  expect_error(make_folds(1:3, "random"), "two-column")
})

test_that("as_folds converts zero-based ids", {
  f <- as_folds(c(0, 1, -1, 2), zero_based = TRUE)
  expect_identical(f$fold, c(1L, 2L, 0L, 3L))
  expect_identical(test_ids_of(f), 1:3)
  expect_output(print(f), "sml_folds")
})

test_that("wasserstein1 handles simple cases", {
  expect_equal(wasserstein1(c(1, 2, 3), c(2, 3, 4)), 1)
  expect_equal(wasserstein1(0, 5), 5)
  expect_true(is.na(wasserstein1(numeric(0), 1)))
})

test_that("block folds do not depend on the seed when block counts differ", {
  a <- make_folds(sxy, "blocks", k = 5, size = 2000, seed = 1)
  b <- make_folds(sxy, "blocks", k = 5, size = 2000, seed = 99)
  expect_identical(a$fold, b$fold)
})

test_that("coordinates in degrees give a warning, projected ones do not", {
  deg <- cbind((sxy$x - 500000) / 1e5 + 27, (sxy$y - 4252000) / 1e5 + 38.4)
  expect_warning(make_folds(deg, "random"), "longitude and latitude")
  expect_no_warning(make_folds(sxy, "random"))
  expect_no_warning(make_folds(sxy - 500000, "random"))
  n_warn <- 0L
  withCallingHandlers(
    nnd_diagnostics(deg, deg[1:20, ], as_folds(reference_folds()$blocks_2000$fold)),
    warning = function(w) {
      n_warn <<- n_warn + 1L
      invokeRestart("muffleWarning")
    })
  expect_identical(n_warn, 1L)
})

test_that("fold sets of another length are refused", {
  f <- make_folds(sxy[1:100, ], "random", k = 5)
  expect_error(cv_nnd(sxy, f), "100 entries but the data have 400 rows")
  expect_error(nnd_diagnostics(sxy, NULL, list(a = f)), "100 entries")
})
