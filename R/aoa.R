# SPDX-License-Identifier: GPL-2.0-or-later
# Dissimilarity index and area of applicability (port of core/aoa.py).

expand_cat <- function(X, levels_of) {
  cols <- list()
  for (j in seq_len(ncol(X))) {
    L <- levels_of[j]
    if (!is.na(L)) {
      for (lev in 0:(L - 1L)) cols[[length(cols) + 1L]] <- as.numeric(X[, j] == lev)
    } else {
      cols[[length(cols) + 1L]] <- X[, j]
    }
  }
  do.call(cbind, cols)
}

#' Training dissimilarity index and area of applicability
#'
#' Covariates are centred and scaled by the training mean and standard deviation
#' (\eqn{n - 1}) and multiplied by their weights (negative weights set to 0); a categorical
#' covariate enters as one dummy column per level carrying the covariate's weight. With
#' \eqn{d(\cdot,\cdot)} the Euclidean distance in that space and \eqn{\bar{d}} the mean
#' distance between training rows,
#' \deqn{\mathrm{DI}(x) = \frac{\min_i d(x, x_i)}{\bar{d}},\qquad \text{AOA} = \{x : \mathrm{DI}(x) \le Q_3 + 1.5\,\mathrm{IQR}\}}
#' (Meyer & Pebesma 2021). The training DI of row \eqn{i} uses only the rows of its CV training
#' set (other folds; buffered LOO: outside the buffer); the threshold is
#' \eqn{\min(Q_3 + 1.5\,\mathrm{IQR}, \max \mathrm{DI}_{train})} with type-7 quantiles.
#'
#' @param X Training covariates (matrix or data frame).
#' @param weights Covariate weights (named or positional; `NULL` = all 1), for example
#'   permutation importances.
#' @param folds An `sml_folds` object built on the same rows as `X` (one fold entry per row), or
#'   `NULL` (then the nearest other training row is used).
#' @param cat Named level counts of categorical covariates (codes `0..L-1`).
#' @return An object of class `sml_aoa` with `d_bar`, `train_di`, `threshold` and the scaling.
#' @references
#' Meyer, H., & Pebesma, E. (2021). Predicting into unknown space? Estimating the area of
#' applicability of spatial prediction models. Methods in Ecology and Evolution, 12(9),
#' 1620-1633.
#' @examples
#' s <- reference_samples()
#' a <- aoa_train(s[, paste0("c", 1:5)], cat = c(c4 = 4), folds = reference_folds()$blocks_2000)
#' a$threshold
#' @export
aoa_train <- function(X, weights = NULL, folds = NULL, cat = NULL) {
  X <- as.matrix(X)
  storage.mode(X) <- "double"
  check_covariates(X)
  check_cat_codes(X, cat)
  if (!is.null(folds)) check_folds(folds, nrow(X))
  names <- colnames(X)
  p <- ncol(X)
  if (is.null(weights)) {
    w <- rep(1, p)
  } else if (!is.null(names(weights))) {
    w <- as.numeric(weights[names])
    w[is.na(w)] <- 0
  } else {
    w <- as.numeric(weights)
  }
  if (length(w) != p) stop("The AOA weights do not match the covariates.", call. = FALSE)
  w[!is.finite(w) | w < 0] <- 0
  if (sum(w) == 0) stop("All covariate weights are zero; the AOA cannot weight the covariates.",
                        call. = FALSE)
  levels_of <- cat_levels(cat, names)
  E <- expand_cat(X, levels_of)
  mu <- colMeans(E)
  sd <- apply(E, 2L, stats::sd)
  we <- rep(w, ifelse(is.na(levels_of), 1L, levels_of))
  keep_sd <- ifelse(sd > 0, sd, 1)
  we <- ifelse(sd > 0, we, 0)
  Tm <- sweep(sweep(sweep(E, 2L, mu, "-"), 2L, keep_sd, "/"), 2L, we, "*")
  n <- nrow(Tm)
  if (n > 4000L) stop("More than 4000 training rows: pass a subsample.", call. = FALSE)
  DT <- cross_dist(Tm, Tm)
  d_bar <- sum(DT) / (n * (n - 1))
  if (!(d_bar > 0)) stop("All training samples are identical in covariate space.", call. = FALSE)
  tdi <- rep(NA_real_, n)
  if (is.null(folds)) {
    diag(DT) <- Inf
    tdi <- apply(DT, 1L, min) / d_bar
  } else if (folds$scheme == "bloo") {
    for (i in seq_len(n)) {
      m <- train_rows(folds, i)
      m[i] <- FALSE
      if (any(m)) tdi[i] <- min(DT[i, m]) / d_bar
    }
  } else {
    for (f in test_ids(folds)) {
      test <- folds$fold == f
      train <- train_rows(folds, f) & !test
      if (any(train)) tdi[test] <- apply(DT[test, train, drop = FALSE], 1L, min) / d_bar
    }
    untested <- !is.finite(tdi)
    if (any(untested)) {
      D2 <- DT
      diag(D2) <- Inf
      tdi[untested] <- apply(D2[untested, , drop = FALSE], 1L, min) / d_bar
    }
  }
  structure(list(names = names, mean = mu, sd = keep_sd, weights = we, levels = levels_of,
                 train = Tm, d_bar = d_bar, train_di = tdi, threshold = aoa_threshold(tdi),
                 covariate_weights = stats::setNames(w, names)),
            class = "sml_aoa")
}

#' AOA threshold of training dissimilarity indices
#'
#' \eqn{\min(Q_3 + 1.5\,\mathrm{IQR}, \max \mathrm{DI})} with type-7 quantiles.
#'
#' @param train_di Training DI values (non-finite values are dropped).
#' @return The threshold.
#' @examples
#' aoa_threshold(c(0.1, 0.2, 0.25, 0.3, 0.9))
#' @export
aoa_threshold <- function(train_di) {
  t <- train_di[is.finite(train_di)]
  q <- stats::quantile(t, c(0.25, 0.75), names = FALSE, type = 7)
  min(q[2L] + 1.5 * (q[2L] - q[1L]), max(t))
}

#' Dissimilarity index and AOA of new data
#'
#' @param object An `sml_aoa` model.
#' @param newdata Covariates (same columns as the training data).
#' @param ... Unused.
#' @return A data frame with `DI` and `AOA` (logical); rows with missing covariates get `NA`.
#' @examples
#' s <- reference_samples()
#' a <- aoa_train(s[, paste0("c", 1:5)], cat = c(c4 = 4))
#' nd <- s[1:3, paste0("c", 1:5)]
#' nd$c3 <- nd$c3 + 8
#' predict(a, nd)
#' @export
predict.sml_aoa <- function(object, newdata, ...) {
  X <- newdata_columns(newdata, object$names)
  storage.mode(X) <- "double"
  di <- rep(NA_real_, nrow(X))
  ok <- stats::complete.cases(X)
  if (any(ok)) {
    E <- expand_cat(X[ok, , drop = FALSE], object$levels)
    Tn <- sweep(sweep(sweep(E, 2L, object$mean, "-"), 2L, object$sd, "/"), 2L, object$weights, "*")
    di[ok] <- nearest_distance(object$train, Tn) / object$d_bar
  }
  data.frame(DI = di, AOA = is.finite(di) & di <= object$threshold)
}

#' @export
print.sml_aoa <- function(x, ...) {
  cat(sprintf("<sml_aoa> %d training rows, d_bar = %.4f, threshold = %.4f\n",
              nrow(x$train), x$d_bar, x$threshold))
  invisible(x)
}
