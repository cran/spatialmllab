# SPDX-License-Identifier: GPL-2.0-or-later
# Nearest-neighbour distance diagnostics of a validation design (port of core/nnd.py).

#' Wasserstein-1 distance between two empirical distributions
#'
#' \deqn{W = \int_0^{\infty} \left|\hat{G}_{a}(d) - \hat{G}_{b}(d)\right|\,\mathrm{d}d}
#' computed exactly on the merged sorted values.
#'
#' @param a,b Numeric vectors (non-finite values are dropped).
#' @return The distance, in the unit of the inputs; `NA` when either input is empty.
#' @examples
#' wasserstein1(c(1, 2, 3), c(2, 3, 4))
#' @export
wasserstein1 <- function(a, b) {
  a <- sort(a[is.finite(a)])
  b <- sort(b[is.finite(b)])
  if (!length(a) || !length(b)) return(NA_real_)
  allv <- sort(c(a, b), method = "radix")
  deltas <- diff(allv)
  head <- allv[-length(allv)]
  fa <- findInterval(head, a) / length(a)
  fb <- findInterval(head, b) / length(b)
  sum(abs(fa - fb) * deltas)
}

#' Nearest-neighbour distance distributions of a validation design
#'
#' Three empirical distributions of nearest-neighbour distances (Milà et al. 2022):
#' \eqn{G_j} (sample to nearest other sample), \eqn{G_{ij}} (prediction location to nearest
#' sample, the prediction task) and \eqn{G^{*}_{j}} (CV test sample to nearest training
#' sample of its fold, one per design). A design mimics the prediction task when
#' \eqn{G^{*}_{j}} is close to \eqn{G_{ij}}; the distance used is the Wasserstein-1 distance
#' (Linnenbrink et al. 2024), in metres.
#'
#' @param xy Sample coordinates (two-column matrix).
#' @param pred_xy Prediction locations (two-column matrix) or `NULL`.
#' @param folds One `sml_folds` object or a named list of them.
#' @return A list with `sample` (\eqn{G_j}), `prediction` (\eqn{G_{ij}}), `cv` (named list of
#'   \eqn{G^{*}_{j}} per design, `NA` for untested samples), `W` (named numeric vector) and
#'   `W_sample` (\eqn{W(G_j, G_{ij})}).
#' @references
#' Milà, C., Mateu, J., Pebesma, E., & Meyer, H. (2022). Nearest neighbour distance matching
#' leave-one-out cross-validation for map validation. Methods in Ecology and Evolution, 13(6),
#' 1304-1316.
#' @examples
#' s <- reference_samples()
#' f <- reference_folds()
#' d <- nnd_diagnostics(s[, c("x", "y")], reference_prediction_xy(), f)
#' round(d$W)
#' @export
nnd_diagnostics <- function(xy, pred_xy, folds) {
  geographic_once(nnd_run(xy, pred_xy, folds))
}

nnd_run <- function(xy, pred_xy, folds) {
  xy <- as_xy(xy)
  sets <- if (inherits(folds, "sml_folds")) stats::setNames(list(folds), folds$scheme) else folds
  for (fs in sets) check_folds(fs, nrow(xy))
  origin <- c(min(xy[, 1L]), min(xy[, 2L]))
  cxy <- shift_origin(xy, origin)
  gj <- nearest_other(cxy)
  gij <- if (is.null(pred_xy) || NROW(pred_xy) == 0L) numeric(0) else
    nearest_distance(cxy, shift_origin(as_xy(pred_xy, "pred_xy"), origin))
  cv <- lapply(sets, function(fs) cv_nnd(xy, fs))
  W <- vapply(cv, function(d) if (length(gij)) wasserstein1(d, gij) else NA_real_, numeric(1))
  list(sample = gj, prediction = gij, cv = cv, W = W,
       W_sample = if (length(gij)) wasserstein1(gj, gij) else NA_real_)
}

#' CV nearest-neighbour distances of one design
#'
#' Distance from every tested sample to the nearest sample in its training set.
#'
#' @param xy Sample coordinates.
#' @param folds An `sml_folds` object.
#' @return Numeric vector (`NA` for samples never tested).
#' @examples
#' s <- reference_samples()
#' summary(cv_nnd(s[, c("x", "y")], reference_folds()$blocks_2000))
#' @export
cv_nnd <- function(xy, folds) {
  cxy <- shift_origin(as_xy(xy))
  n <- nrow(cxy)
  check_folds(folds, n)
  if (folds$scheme == "bloo") {
    out <- rep(NA_real_, n)
    for (i in seq_len(n)) {
      d <- sqrt((cxy[, 1L] - cxy[i, 1L])^2 + (cxy[, 2L] - cxy[i, 2L])^2)
      d <- d[d > folds$radius]
      if (length(d)) out[i] <- min(d)
    }
    return(out)
  }
  cv_nnd_kfold(cxy, folds$fold)
}
