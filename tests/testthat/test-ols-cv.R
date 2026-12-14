test_that("OLS fit equals the reference (coefficients, SE, AICc, VIF, interval)", {
  o <- ols_fit(sX, samples$target, cat = c(c4 = 4))
  ref <- ref_csv("reference_values", "ols_fit.csv")
  expect_identical(names(o$coefficients), ref$term)
  expect_lt(rel_err(o$coefficients, ref$beta), 1e-10)
  expect_lt(rel_err(o$se, ref$se), 1e-10)
  for (k in c("rss", "s2", "r2", "adj_r2", "aicc")) expect_lt(rel_err(o[[k]], pv("ols", k)), 1e-10)
  expect_lt(rel_err(o$vif, scalars$value[scalars$group == "ols_vif"]), 1e-10)
  iv <- ref_csv("reference_values", "ols_interval.csv")
  p <- predict(o, sX[1:5, ], interval = TRUE)
  expect_lt(rel_err(p$lower, iv$lower), 1e-9)
  expect_lt(rel_err(p$upper, iv$upper), 1e-9)
  expect_output(print(o), "sml_ols")
})

test_that("OLS CV on blocks_2000 reproduces metrics.json (1e-9)", {
  cv <- cross_validate("ols", sX, samples$target, sxy, reference_folds()$blocks_2000,
                       cat = c(c4 = 4), permutations = 0)
  for (k in names(ref_metrics$ols_blocks_2000)) {
    expect_lt(rel_err(cv$metrics[[k]], ref_metrics$ols_blocks_2000[[k]]), 1e-9)
  }
  expect_output(print(cv), "blocks")
})

test_that("OLS CV on every reference design and residual Moran's I equal the reference", {
  f <- reference_folds()
  for (nm in names(f)) {
    cv <- cross_validate("ols", sX, samples$target, sxy, f[[nm]], cat = c(c4 = 4),
                         permutations = 0)
    for (k in c("rmse", "mae", "r2", "bias", "ccc")) {
      expect_lt(rel_err(cv$metrics[[k]], pv(paste0("ols_cv_", nm), k)), 1e-9)
    }
    expect_lt(rel_err(cv$moran_i, pv(paste0("ols_cv_", nm), "moran_i")), 1e-9)
  }
})

test_that("CV with GWR, a custom model and buffered LOO", {
  s <- samples[1:120, ]
  xy <- s[, c("x", "y")]
  f <- make_folds(xy, "blocks", k = 3, size = 1500)
  g <- cross_validate("gwr", s[, c("c1", "c2")], s$target, xy, f, bandwidth = 50,
                      permutations = 19)
  expect_true(all(is.finite(g$yhat)))
  expect_true(g$moran_p > 0 && g$moran_p <= 1)
  mean_model <- function(X, y, xy) function(Xn, xyn) rep(mean(y), nrow(Xn))
  b <- cross_validate(mean_model, s[, "c1", drop = FALSE], s$target, xy,
                      make_folds(xy, "bloo", radius = 300), permutations = 0)
  expect_true(all(is.finite(b$yhat)))
  expect_error(cross_validate("svm", s[, "c1", drop = FALSE], s$target, xy, f), "Unknown model")
})

test_that("design matrix and collinearity checks", {
  A <- design_matrix(samples[1:6, c("c1", "c4")], cat = c(c4 = 4))
  expect_identical(colnames(A), c("intercept", "c1", "c4=1", "c4=2", "c4=3"))
  expect_identical(attr(A, "source"), c(0L, 1L, 2L, 2L, 2L))
  expect_error(design_matrix(samples[, "c1", drop = FALSE], cat = c(zz = 2)), "Unknown categorical")
  X <- cbind(a = samples$c1, b = 2 * samples$c1)
  expect_error(ols_fit(X, samples$target), "collinear")
})

test_that("cross-validation refuses fold sets of another length", {
  f <- make_folds(sxy[1:100, ], "random", k = 5)
  expect_error(cross_validate("ols", sX, samples$target, sxy, f, cat = c(c4 = 4), permutations = 0),
               "100 entries but the data have 400 rows")
  expect_error(cross_validate("ols", sX, samples$target[1:399], sxy, reference_folds()$random,
                              cat = c(c4 = 4), permutations = 0), "399 values")
})

test_that("cross-validation warns once for coordinates in degrees", {
  deg <- cbind((sxy$x - 500000) / 1e5 + 27, (sxy$y - 4252000) / 1e5 + 38.4)
  n_warn <- 0L
  withCallingHandlers(
    cross_validate("gwr", sX[, c("c1", "c2")], samples$target, deg, reference_folds()$blocks_2000,
                   bandwidth = 80, permutations = 0),
    warning = function(w) {
      n_warn <<- n_warn + 1L
      invokeRestart("muffleWarning")
    })
  expect_identical(n_warn, 1L)
})

test_that("categorical level counts below the highest code plus one are refused", {
  expect_error(ols_fit(sX, samples$target, cat = c(c4 = 3)),
               "c4 has codes up to 3 but `cat` gives 3 levels")
  X <- sX
  X$c4[1] <- 1.5
  expect_error(ols_fit(X, samples$target, cat = c(c4 = 4)), "integer codes")
  expect_error(gwr_fit(sX[, c("c1", "c4")], samples$target, sxy, cat = c(c4 = 2), bandwidth = 80),
               "set its level count to at least 4")
})

test_that("missing values and missing columns give clear errors", {
  y <- samples$target
  y[c(3, 7)] <- NA
  expect_error(ols_fit(sX, y, cat = c(c4 = 4)), "2 missing or non-finite values (first at row 3)",
               fixed = TRUE)
  expect_error(ols_fit(sX, y[-1], cat = c(c4 = 4)), "399 values")
  X <- sX
  X$c1[5] <- NA
  expect_error(ols_fit(X, samples$target, cat = c(c4 = 4)), "missing values (first at row 5)",
               fixed = TRUE)
  m <- ols_fit(sX, samples$target, cat = c(c4 = 4))
  expect_error(predict(m, sX[1:3, c("c1", "c2", "c4")]), "lacks the covariates used in the fit: c3, c5")
})
