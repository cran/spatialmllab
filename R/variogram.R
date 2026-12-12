# SPDX-License-Identifier: GPL-2.0-or-later
# Empirical semivariogram and model fit (port of core/variogram.py).

#' Empirical semivariogram
#'
#' Matheron (1963) estimator
#' \deqn{\hat{\gamma}(h) = \frac{1}{2N(h)} \sum_{\lVert s_i - s_j \rVert \in h} \left(z_i - z_j\right)^2}
#' on `n_lags` equal-width distance bins up to half the largest pairwise distance; the lag
#' reported is the mean pair distance in the bin. Bins without pairs are dropped.
#'
#' @param xy Sample coordinates.
#' @param z Values (non-finite values are dropped with their location).
#' @param n_lags Number of distance bins.
#' @param max_dist Largest distance; default half the largest pairwise distance.
#' @return A data frame with `lag`, `gamma`, `npairs`; attribute `max_dist`.
#' @examples
#' s <- reference_samples()
#' variogram_empirical(s[, c("x", "y")], s$target)
#' @export
variogram_empirical <- function(xy, z, n_lags = 15L, max_dist = NULL) {
  xy <- as_xy(xy)
  ok <- is.finite(z)
  xy <- shift_origin(xy[ok, , drop = FALSE])
  z <- z[ok]
  n <- length(z)
  if (n < 10L) stop("The variogram needs at least ten samples.", call. = FALSE)
  if (n > 3000L) {
    stop("More than 3000 samples: pass a subsample (the plugin draws one with NumPy).", call. = FALSE)
  }
  iu <- which(upper.tri(diag(n)), arr.ind = TRUE)
  iu <- iu[order(iu[, 1L], iu[, 2L]), , drop = FALSE]
  d <- sqrt((xy[iu[, 1L], 1L] - xy[iu[, 2L], 1L])^2 + (xy[iu[, 1L], 2L] - xy[iu[, 2L], 2L])^2)
  sq <- (z[iu[, 1L]] - z[iu[, 2L]])^2
  if (is.null(max_dist)) max_dist <- max(d) / 2
  if (!(max_dist > 0)) stop("All samples share one location; no variogram can be computed.", call. = FALSE)
  width <- max_dist / n_lags
  b <- floor(d / width)
  keep <- b < n_lags
  b <- b[keep] + 1L
  d <- d[keep]
  sq <- sq[keep]
  npairs <- tabulate(b, nbins = n_lags)
  sumd <- vapply(seq_len(n_lags), function(i) sum(d[b == i]), numeric(1))
  sums <- vapply(seq_len(n_lags), function(i) sum(sq[b == i]), numeric(1))
  m <- npairs > 0
  out <- data.frame(lag = sumd[m] / npairs[m], gamma = sums[m] / (2 * npairs[m]),
                    npairs = as.numeric(npairs[m]))
  attr(out, "max_dist") <- max_dist
  out
}

#' Semivariogram model
#'
#' Spherical \eqn{\gamma(h) = c_0 + c\,(1.5\,r - 0.5\,r^3)}, \eqn{r = \min(h/a, 1)}, or
#' exponential \eqn{\gamma(h) = c_0 + c\,(1 - e^{-h/a})}.
#'
#' @param model `"spherical"` or `"exponential"`.
#' @param h Distances.
#' @param c0 Nugget.
#' @param c Partial sill.
#' @param a Range parameter.
#' @return Semivariances at `h`.
#' @examples
#' variogram_model("spherical", c(0, 350, 700, 1000), 0, 5.7, 702)
#' @export
variogram_model <- function(model, h, c0, c, a) {
  if (model == "spherical") {
    r <- pmin(h / a, 1)
    return(c0 + c * (1.5 * r - 0.5 * r^3))
  }
  if (model == "exponential") return(c0 + c * (1 - exp(-h / a)))
  stop("Unknown variogram model '", model, "'.", call. = FALSE)
}

# Weighted least squares of a model with the range fixed: unweighted design via scaled lstsq.
fit_given_a <- function(model, h, g, N, a) {
  basis <- variogram_model(model, h, 0, 1, a)
  w <- N / pmax(g, 1e-300)^2
  c0 <- 0
  c <- 0
  for (pass in 1:5) {
    sw <- sqrt(w)
    A <- cbind(sw, basis * sw)
    sol <- qr.coef(qr(A), g * sw)
    sol[is.na(sol)] <- 0
    c0 <- sol[1L]
    c <- sol[2L]
    if (c0 < 0) {
      c0 <- 0
      c <- sum(w * basis * g) / max(sum(w * basis * basis), 1e-300)
    }
    if (c < 0) {
      c <- 0
      c0 <- sum(w * g) / sum(w)
    }
    fit <- c0 + c * basis
    w <- N / pmax(fit, 1e-12 * max(max(g), 1e-300))^2
  }
  fit <- c0 + c * basis
  wss <- sum(N * (g / pmax(fit, 1e-300) - 1)^2)
  c(wss = wss, c0 = unname(c0), c = unname(c))
}

fit_variogram_model <- function(model, h, g, N, max_dist) {
  lo <- max(min(h) * 0.25, max_dist * 1e-3)
  hi <- max_dist * (if (model == "spherical") 2 else 1.5)
  grid <- exp(seq(log(lo), log(hi), length.out = 60L))
  scores <- vapply(grid, function(a) fit_given_a(model, h, g, N, a)[["wss"]], numeric(1))
  i <- which.min(scores)
  a_lo <- grid[max(i - 1L, 1L)]
  a_hi <- grid[min(i + 1L, length(grid))]
  phi <- (sqrt(5) - 1) / 2
  x1 <- a_hi - phi * (a_hi - a_lo)
  x2 <- a_lo + phi * (a_hi - a_lo)
  f1 <- fit_given_a(model, h, g, N, x1)[["wss"]]
  f2 <- fit_given_a(model, h, g, N, x2)[["wss"]]
  for (it in 1:60) {
    if (f1 <= f2) {
      a_hi <- x2
      x2 <- x1
      f2 <- f1
      x1 <- a_hi - phi * (a_hi - a_lo)
      f1 <- fit_given_a(model, h, g, N, x1)[["wss"]]
    } else {
      a_lo <- x1
      x1 <- x2
      f1 <- f2
      x2 <- a_lo + phi * (a_hi - a_lo)
      f2 <- fit_given_a(model, h, g, N, x2)[["wss"]]
    }
    if (a_hi - a_lo < 1e-6 * max(a_hi, 1)) break
  }
  a_mid <- (a_lo + a_hi) / 2
  w_mid <- fit_given_a(model, h, g, N, a_mid)[["wss"]]
  # min over (wss, a) pairs as Python's min() on tuples: ties broken by the smaller range
  if (scores[i] < w_mid || (scores[i] == w_mid && grid[i] <= a_mid)) {
    wss <- scores[i]
    a <- grid[i]
  } else {
    wss <- w_mid
    a <- a_mid
  }
  r <- fit_given_a(model, h, g, N, a)
  list(wss = wss, c0 = r[["c0"]], c = r[["c"]], a = a)
}

#' Fit a semivariogram model
#'
#' Spherical and exponential models with nugget are fitted by the weighted least squares of
#' Cressie (1985),
#' \deqn{\min_{\theta} \sum_k N(h_k)\left(\frac{\hat{\gamma}(h_k)}{\gamma(h_k;\theta)} - 1\right)^2,}
#' with weights \eqn{N_k / \gamma(h_k;\theta)^2} updated from the model: for each trial range
#' the nugget and partial sill solve a non-negative weighted linear problem (five reweighting
#' passes); the range is searched on a 60-point log grid and refined by golden section. The
#' model with the smaller weighted residual is kept. The practical range is \eqn{a}
#' (spherical) or \eqn{3a} (exponential); it is a common default for the block size and the
#' buffered LOO radius (Roberts et al. 2017).
#'
#' @inheritParams variogram_empirical
#' @param values Values at the samples.
#' @param models Candidate models.
#' @return An object of class `sml_variogram`: a list with `empirical` (data frame), `model`,
#'   `nugget`, `sill` (total sill), `range` (practical range), `a` and `wss`.
#' @references
#' Cressie, N. (1985). Fitting variogram models by weighted least squares. Mathematical
#' Geology, 17(5), 563-586.
#' @examples
#' s <- reference_samples()
#' v <- fit_variogram(s[, c("x", "y")], s$target)
#' v$range
#' @export
fit_variogram <- function(xy, values, n_lags = 15L, max_dist = NULL,
                          models = c("spherical", "exponential")) {
  e <- variogram_empirical(xy, values, n_lags, max_dist)
  if (nrow(e) < 3L) stop("Too few distance classes hold sample pairs to fit a variogram.", call. = FALSE)
  best <- NULL
  for (model in models) {
    r <- fit_variogram_model(model, e$lag, e$gamma, e$npairs, attr(e, "max_dist"))
    if (is.null(best) || r$wss < best$wss) best <- c(r, model = model)
  }
  structure(list(empirical = e, model = best$model, nugget = best$c0, sill = best$c0 + best$c,
                 range = if (best$model == "spherical") best$a else 3 * best$a, a = best$a,
                 wss = best$wss), class = "sml_variogram")
}

#' @export
print.sml_variogram <- function(x, ...) {
  cat(sprintf("<sml_variogram> %s, nugget %.4g, sill %.4g, practical range %.1f\n",
              x$model, x$nugget, x$sill, x$range))
  invisible(x)
}
