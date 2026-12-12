# Reference values: reference_v1 (written by the plugin's tools/make_reference.py and
# tools/make_parity.py) and plugin_values (written by data-raw/make_plugin_values.py from the
# plugin's numpy engines).
ref_csv <- function(...) {
  utils::read.csv(system.file("extdata", ..., package = "spatialmllab"))
}
scalars <- ref_csv("plugin_values", "scalars.csv")
pv <- function(group, key) {
  v <- scalars$value[scalars$group == group & scalars$key == key]
  if (length(v) != 1L) stop("no plugin value ", group, "/", key)
  v
}
# metrics.json of reference_v1, transcribed (a test checks it against the file)
ref_metrics <- list(
  W = c(blocks_2000 = 1499.5393905063083, cluster = 819.8499526965472,
        knndm = 856.4093683028756, random = 2112.194607189683),
  gwr = list(aicc = 1611.6308017087442, bandwidth = 80, sigma2 = 3.0823633740375027,
             tr_S = 21.911017830605882),
  ols_blocks_2000 = list(bias = 0.6931669982114959, ccc = 0.03206902359498509,
                         mae = 2.461248867177792, r2 = -0.6222307797227107,
                         rmse = 2.973211881692776),
  table_sha256 = "58d8d9bf6438476d0850d1ac74086f361463abd0814074ea1af174d160b31268",
  variogram = list(model = "spherical", nugget = 0, range = 702.492324400245,
                   sill = 5.720578904770167),
  n_prediction_points = 20000L
)
rel_err <- function(a, b) {
  max(abs(as.numeric(a) - as.numeric(b)) / pmax(1, abs(as.numeric(b))))
}
samples <- reference_samples()
sxy <- samples[, c("x", "y")]
sX <- samples[, paste0("c", 1:5)]
