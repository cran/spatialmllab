## ----setup, include = FALSE---------------------------------------------------
knitr::opts_chunk$set(collapse = TRUE, comment = "#>", fig.width = 6, fig.height = 4)

## -----------------------------------------------------------------------------
library(spatialmllab)

## -----------------------------------------------------------------------------
s <- reference_samples()
xy <- s[, c("x", "y")]
X <- s[, paste0("c", 1:5)]
pred <- reference_prediction_xy()
plot(pred, pch = ".", col = "grey80", asp = 1, xlab = "x (m)", ylab = "y (m)")
points(xy, pch = 16, cex = 0.5)

## -----------------------------------------------------------------------------
v <- fit_variogram(xy, s$target)
v
plot(v$empirical$lag, v$empirical$gamma, pch = 16, xlab = "lag (m)", ylab = "semivariance")
h <- seq(0, max(v$empirical$lag), length.out = 200)
lines(h, variogram_model(v$model, h, v$nugget, v$sill - v$nugget, v$a))

## -----------------------------------------------------------------------------
folds <- reference_folds()
knn <- make_folds(xy, "knndm", k = 5, pred_xy = pred)
identical(knn$fold, folds$knndm$fold)
knn$note

## -----------------------------------------------------------------------------
d <- nnd_diagnostics(xy, pred, folds)
round(d$W, 1)
plot(stats::ecdf(d$prediction), do.points = FALSE, lwd = 2, xlim = c(0, 4000),
     main = "", xlab = "nearest-neighbour distance (m)", ylab = "ECDF")
cols <- c(random = "#1b9e77", blocks_2000 = "#d95f02", cluster = "#7570b3", knndm = "#e7298a")
for (nm in names(cols)) {
  lines(stats::ecdf(d$cv[[nm]]), do.points = FALSE, col = cols[[nm]])
}
legend("bottomright", c("prediction", names(cols)), col = c("black", cols), lwd = c(2, 1, 1, 1, 1),
       bty = "n")

## -----------------------------------------------------------------------------
res <- sapply(folds, function(f) {
  cv <- cross_validate("ols", X, s$target, xy, f, cat = c(c4 = 4), permutations = 0)
  unlist(cv$metrics)
})
round(res, 3)

## -----------------------------------------------------------------------------
g80 <- gwr_fit(s[, c("c1", "c2")], s$target, xy, bandwidth = 80)
g80
g <- gwr_fit(s[, c("c1", "c2")], s$target, xy)
c(bandwidth = g$bw, AICc = g$aicc)

## -----------------------------------------------------------------------------
plot(s$x, g$params[, "c1"], pch = 16, cex = 0.6, xlab = "x (m)", ylab = "local coefficient of c1")

## -----------------------------------------------------------------------------
a <- aoa_train(X, weights = c(c1 = 1, c2 = 0.6, c3 = 0.3, c4 = 0.2, c5 = 0),
               folds = folds$blocks_2000, cat = c(c4 = 4))
a
east <- X[1:10, ]
east$c3 <- east$c3 + 8 * sd(X$c3)
cbind(inside = predict(a, X[1:10, ]), shifted = predict(a, east))

## ----eval = requireNamespace("jsonlite", quietly = TRUE)----------------------
m <- read_manifest(system.file("extdata", "manifest", "reference_run.json",
                               package = "spatialmllab"))
m

