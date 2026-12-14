g80 <- gwr_fit(samples[, c("c1", "c2")], samples$target, sxy, bandwidth = 80)

test_that("GWR at 80 neighbours reproduces gwr_coefficients.csv and metrics.json (1e-9)", {
  ref <- ref_csv("reference_v1", "gwr_coefficients.csv")
  expect_lt(rel_err(g80$params, as.matrix(ref[, -1])), 1e-9)
  expect_lt(rel_err(g80$aicc, ref_metrics$gwr$aicc), 1e-9)
  expect_lt(rel_err(g80$tr_S, ref_metrics$gwr$tr_S), 1e-9)
  expect_lt(rel_err(g80$sigma2, ref_metrics$gwr$sigma2), 1e-9)
})

test_that("GWR diagnostics equal the reference", {
  d <- ref_csv("reference_values", "gwr80_diagnostics.csv")
  expect_lt(rel_err(g80$S, d$S), 1e-9)
  expect_lt(rel_err(g80$bse, as.matrix(d[, c("bse_intercept", "bse_c1", "bse_c2")])), 1e-9)
  expect_lt(rel_err(g80$local_r2, d$local_r2), 1e-9)
  expect_lt(rel_err(g80$cond, d$cond), 1e-9)
  expect_lt(rel_err(g80$r2, pv("gwr80", "r2")), 1e-9)
  expect_lt(rel_err(g80$adj_alpha, pv("gwr80", "adj_alpha")), 1e-9)
  expect_lt(rel_err(g80$critical_t, pv("gwr80", "critical_t")), 1e-9)
})

test_that("GWR coefficients and predictions at new locations", {
  at <- ref_csv("reference_values", "gwr80_coefficients_at.csv")
  expect_lt(rel_err(gwr_coefficients_at(g80, at[, c("x", "y")]), as.matrix(at[, 3:5])), 1e-9)
  p <- predict(g80, samples[1:4, c("c1", "c2")], sxy[1:4, ])
  b <- gwr_coefficients_at(g80, sxy[1:4, ])
  expect_equal(p, b[, 1] + b[, 2] * samples$c1[1:4] + b[, 3] * samples$c2[1:4])
  expect_output(print(g80), "bisquare")
})

test_that("fixed Gaussian GWR equals GeoStats Lab (parity file, 1e-8)", {
  gg <- gwr_fit(samples[, c("c1", "c2")], samples$target, sxy, kernel = "gaussian",
                bandwidth = 1000)
  ref <- ref_csv("reference_v1", "parity_geostats_gwr_gaussian.csv")
  expect_lt(rel_err(gg$params, as.matrix(ref[, -1])), 1e-8)
  expect_lt(rel_err(gg$aicc, 1707.3060364632843), 1e-9)
  expect_lt(rel_err(gg$tr_S, 12.835923307355133), 1e-9)
})

test_that("adaptive bisquare is within 1e-4 of GeoStats Lab (kernel edge differs by 1e-7 d_k)", {
  ref <- ref_csv("reference_v1", "parity_geostats_gwr.csv")
  e <- rel_err(g80$params, as.matrix(ref[, -1]))
  expect_lt(e, 1e-4)
  expect_gt(e, 0)
})

test_that("bandwidth search equals the reference golden section (AICc, CV, Gaussian)", {
  a <- gwr_fit(samples[, c("c1", "c2")], samples$target, sxy)
  expect_equal(a$bw, pv("gwr_select_AICc", "bandwidth"))
  expect_lt(rel_err(a$aicc, pv("gwr_select_AICc", "aicc")), 1e-9)
  cv <- gwr_fit(samples[, c("c1", "c2")], samples$target, sxy, criterion = "CV")
  expect_equal(cv$bw, pv("gwr_select_CV", "bandwidth"))
  ga <- gwr_fit(samples[, c("c1", "c2")], samples$target, sxy, kernel = "gaussian")
  expect_equal(ga$bw, pv("gwr_select_gaussian", "bandwidth"))
  expect_lt(rel_err(ga$aicc, pv("gwr_select_gaussian", "aicc")), 1e-8)
})

test_that("golden section and kernel helpers", {
  expect_equal(golden_section(0, 10, function(h) (h - 3.3)^2)$bw, 3.3)
  D <- as.matrix(stats::dist(cbind(1:5, 0)))
  W <- gwr_weights(D, 3, "bisquare")
  expect_equal(unname(W[1, 4:5]), c(0, 0))
  expect_equal(unname(diag(W)), rep(1, 5))
  expect_equal(gwr_weights(D, 1, "gaussian")[1, 2], exp(-0.5))
  expect_equal(aicc_gwr(1, 5, 4), Inf)
  expect_error(gwr_fit(samples[1:3, c("c1", "c2")], samples$target[1:3], sxy[1:3, ], bandwidth = 3),
               "more samples")
})

test_that("GWR checks the bandwidth, the response and the coordinates", {
  s <- samples[1:120, ]
  xy <- s[, c("x", "y")]
  expect_warning(g <- gwr_fit(s[, c("c1", "c2")], s$target, xy, bandwidth = 500),
                 "exceeds the number of samples")
  expect_equal(g$params, gwr_fit(s[, c("c1", "c2")], s$target, xy, bandwidth = 120)$params)
  expect_no_warning(gwr_fit(s[, c("c1", "c2")], s$target, xy, kernel = "gaussian", bandwidth = 500))
  y <- s$target
  y[2] <- NA
  expect_error(gwr_fit(s[, c("c1", "c2")], y, xy, bandwidth = 80), "missing or non-finite")
  expect_error(gwr_fit(s[, c("c1", "c2")], s$target, xy[1:100, ], bandwidth = 80), "100 rows")
  expect_error(predict(g80, samples[1:3, "c1", drop = FALSE], sxy[1:3, ]), "c2")
})

test_that("the golden section does not score the bounds (PySAL mgwr parity)", {
  # The score falls towards the lower bound 46: the search stops one step inside it.
  a <- gwr_fit(samples[, c("c1", "c2")], samples$target, sxy)
  expect_false(46 %in% a$trace$bw)
  expect_equal(a$bw, 47)
  expect_lt(gwr_fit(samples[, c("c1", "c2")], samples$target, sxy, bandwidth = 46)$aicc, a$aicc)
})
