# SPDX-License-Identifier: GPL-2.0-or-later
# Metrics on pooled held-out predictions and Moran's I of residuals (port of core/validate.py).

#' Metrics on pooled held-out predictions
#'
#' Regression: RMSE, MAE, \eqn{R^2 = 1 - \mathrm{SSE}/\mathrm{SST}}, bias
#' \eqn{= \overline{\hat{y} - y}} and Lin's (1989) concordance correlation
#' \deqn{\rho_c = \frac{2 s_{xy}}{s_x^2 + s_y^2 + (\bar{x} - \bar{y})^2}}
#' with \eqn{1/n} moments. Classification (classes coded `0..C-1`): accuracy, balanced accuracy
#' (mean recall over the classes present in `y`), Cohen's kappa, macro F1 (over the classes
#' present in `y` or predicted), and with `proba` the log loss (probabilities clipped to
#' \eqn{[10^{-15}, 1 - 10^{-15}]}) and the multi-class Brier score.
#'
#' @param y Observed values (or class codes).
#' @param yhat Predicted values (or class codes).
#' @param task `"regression"` or `"classification"`.
#' @param proba Matrix of class probabilities (classification only), or `NULL`.
#' @param n_classes Number of classes (classification); default from the data.
#' @return A named list of metrics. Pairs with a non-finite value are dropped first.
#' @references
#' Lin, L. I.-K. (1989). A concordance correlation coefficient to evaluate reproducibility.
#' Biometrics, 45(1), 255-268.
#' @examples
#' cv_metrics(c(1, 2, 3, 4), c(1.1, 1.9, 3.2, 3.7))
#' @export
cv_metrics <- function(y, yhat, task = c("regression", "classification"), proba = NULL,
                       n_classes = NULL) {
  task <- match.arg(task)
  y <- as.numeric(y)
  yhat <- as.numeric(yhat)
  ok <- is.finite(y) & is.finite(yhat)
  y <- y[ok]
  yhat <- yhat[ok]
  if (!length(y)) return(list())
  if (task == "regression") {
    e <- yhat - y
    sst <- sum((y - mean(y))^2)
    mx <- mean(yhat)
    my <- mean(y)
    sxy <- mean((yhat - mx) * (y - my))
    den <- mean((yhat - mx)^2) + mean((y - my)^2) + (mx - my)^2
    return(list(rmse = sqrt(mean(e^2)), mae = mean(abs(e)),
                r2 = if (sst > 0) 1 - sum(e^2) / sst else NA_real_, bias = mean(e),
                ccc = if (den > 0) 2 * sxy / den else NA_real_))
  }
  yi <- as.integer(y)
  pi <- as.integer(yhat)
  C <- if (is.null(n_classes)) max(yi, pi) + 1L else as.integer(n_classes)
  cm <- table(factor(yi, levels = 0:(C - 1L)), factor(pi, levels = 0:(C - 1L)))
  cm <- matrix(as.numeric(cm), C, C)
  n <- sum(cm)
  acc <- sum(diag(cm)) / n
  present <- rowSums(cm) > 0
  recall <- diag(cm)[present] / rowSums(cm)[present]
  pe <- sum(colSums(cm) * rowSums(cm)) / n^2
  used <- present | colSums(cm) > 0
  f1 <- vapply(which(used), function(c) {
    tp <- cm[c, c]
    prec <- if (sum(cm[, c]) > 0) tp / sum(cm[, c]) else 0
    rec <- if (sum(cm[c, ]) > 0) tp / sum(cm[c, ]) else 0
    if (prec + rec > 0) 2 * prec * rec / (prec + rec) else 0
  }, numeric(1))
  out <- list(accuracy = acc, balanced_accuracy = mean(recall),
              kappa = if (pe < 1) (acc - pe) / (1 - pe) else NA_real_, macro_f1 = mean(f1))
  if (!is.null(proba)) {
    P <- as.matrix(proba)[ok, , drop = FALSE]
    Pc <- pmin(pmax(P, 1e-15), 1 - 1e-15)
    out$log_loss <- -mean(log(Pc[cbind(seq_along(yi), yi + 1L)]))
    onehot <- matrix(0, nrow(P), ncol(P))
    onehot[cbind(seq_along(yi), yi + 1L)] <- 1
    out$brier <- mean(rowSums((P - onehot)^2))
  }
  out
}

#' Moran's I of residuals on k nearest neighbours
#'
#' \deqn{I = \frac{n}{S_0}\,\frac{\sum_i \sum_j w_{ij} z_i z_j}{\sum_i z_i^2}}
#' with row-standardised weights on the `k` nearest neighbours (\eqn{S_0 = n}),
#' \eqn{z = e - \bar{e}}, and a one-sided permutation p-value
#' \eqn{(1 + \#\{I_{perm} \ge I\}) / (R + 1)}. Neighbour ties are broken by the lower index.
#' The permutations use R's generator, so the p-value differs from that of the Python reference implementation while `I` is
#' identical.
#'
#' @param values Residuals.
#' @param xy Coordinates.
#' @param k Number of neighbours.
#' @param permutations Number of permutations (0 for none).
#' @param seed Integer seed.
#' @return A list with `I` and `p` (`NULL` entries when there are too few values).
#' @references
#' Moran, P. A. P. (1950). Notes on continuous stochastic phenomena. Biometrika, 37(1/2), 17-23.
#' @examples
#' s <- reference_samples()
#' moran_i(s$target - mean(s$target), s[, c("x", "y")], permutations = 99)
#' @export
moran_i <- function(values, xy, k = 8L, permutations = 999L, seed = 42L) {
  v <- as.numeric(values)
  xy <- as_xy(xy)
  ok <- is.finite(v)
  v <- v[ok]
  xy <- xy[ok, , drop = FALSE]
  n <- length(v)
  if (n < k + 2L) return(list(I = NULL, p = NULL))
  cxy <- shift_origin(xy)
  D <- cross_dist(cxy, cxy)
  nb <- t(apply(D, 1L, function(r) order(r, method = "radix")[seq_len(k + 1L)]))
  self_first <- nb[, 1L] == seq_len(n)
  nb <- t(vapply(seq_len(n), function(i) {
    r <- nb[i, ]
    if (self_first[i]) r[-1L] else r[r != i][seq_len(k)]
  }, integer(k)))
  z <- v - mean(v)
  denom <- sum(z * z)
  if (denom <= 0) return(list(I = NULL, p = NULL))
  lag_of <- function(zz) rowMeans(matrix(zz[nb], n, k))
  I_obs <- sum(z * lag_of(z)) / denom
  p <- NULL
  if (permutations > 0) {
    count <- with_seed(seed, {
      cnt <- 0L
      for (r in seq_len(permutations)) {
        zp <- z[sample.int(n)]
        if (sum(zp * lag_of(zp)) / denom >= I_obs) cnt <- cnt + 1L
      }
      cnt
    })
    p <- (count + 1) / (permutations + 1)
  }
  list(I = I_obs, p = p)
}
