test_that("MGWR on 150 samples reproduces the reference (bandwidths, ENP, AICc, coefficients, SE)", {
  s <- samples[1:150, ]
  m <- mgwr_fit(s[, c("c1", "c2")], s$target, s[, c("x", "y")])
  expect_equal(m$init_bw, pv("mgwr150", "init_bw"))
  expect_equal(unname(m$bws), c(pv("mgwr150", "bw_intercept"), pv("mgwr150", "bw_c1"),
                                pv("mgwr150", "bw_c2")))
  expect_equal(m$iterations, as.integer(pv("mgwr150", "iterations")))
  expect_lt(rel_err(m$enp, c(pv("mgwr150", "enp_intercept"), pv("mgwr150", "enp_c1"),
                             pv("mgwr150", "enp_c2"))), 1e-8)
  expect_lt(rel_err(m$aicc, pv("mgwr150", "aicc")), 1e-9)
  ref <- ref_csv("reference_values", "mgwr150_params.csv")
  expect_lt(rel_err(m$params, as.matrix(ref[, 2:4])), 1e-8)
  expect_lt(rel_err(m$bse, as.matrix(ref[, 5:7])), 1e-6)
  pr <- ref_csv("reference_values", "mgwr150_predict.csv")
  expect_lt(rel_err(predict(m, pr[, c("c1", "c2")], pr[, c("x", "y")]), pr$pred), 1e-8)
  expect_output(print(m), "sml_mgwr")
})

test_that("MGWR on the full reference table reproduces the reference", {
  skip_on_cran()
  m <- mgwr_fit(samples[, c("c1", "c2")], samples$target, sxy)
  expect_equal(unname(m$bws), c(pv("mgwr", "bw_intercept"), pv("mgwr", "bw_c1"),
                                pv("mgwr", "bw_c2")))
  expect_lt(rel_err(m$enp, c(pv("mgwr", "enp_intercept"), pv("mgwr", "enp_c1"),
                             pv("mgwr", "enp_c2"))), 1e-8)
  expect_lt(rel_err(m$aicc, pv("mgwr", "aicc")), 1e-9)
  ref <- ref_csv("reference_values", "mgwr_params.csv")
  expect_lt(rel_err(m$params, as.matrix(ref[, 2:4])), 1e-8)
})
