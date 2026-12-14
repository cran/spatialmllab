# SPDX-License-Identifier: GPL-2.0-or-later
# Cross-validation on a fixed design (the outer loop of core/validate.py, no tuning).

#' Cross-validation on a fixed validation design
#'
#' Fits the model on the training rows of every test fold and predicts the held-out rows; the
#' metrics are computed on the pooled held-out predictions (see [cv_metrics()]) and Moran's I
#' of the held-out residuals is added (see [moran_i()]). The same fold vector gives the same
#' predictions as the Python reference implementation for the deterministic models (OLS, GWR at a fixed bandwidth).
#'
#' @param model `"ols"`, `"gwr"`, or a function `function(X, y, xy)` returning a function
#'   `function(X, xy)` that predicts.
#' @param X Covariates (matrix or data frame).
#' @param y Response.
#' @param xy Coordinates.
#' @param folds An `sml_folds` object (any scheme, including buffered LOO) built on the same
#'   samples: one fold entry per row of `X`, otherwise an error is raised.
#' @param cat Named level counts of categorical covariates.
#' @param ... Passed to [gwr_fit()] for `model = "gwr"` (for example `bandwidth`).
#' @param permutations Permutations for the Moran's I p-value (0 for none).
#' @return An object of class `sml_cv`: a list with `yhat`, `metrics`, `moran_i`, `moran_p`
#'   and `fold`.
#' @examples
#' s <- reference_samples()
#' f <- reference_folds()$blocks_2000
#' cv <- cross_validate("ols", s[, paste0("c", 1:5)], s$target, s[, c("x", "y")], f,
#'                      cat = c(c4 = 4), permutations = 0)
#' unlist(cv$metrics)
#' @export
cross_validate <- function(model, X, y, xy, folds, cat = NULL, ..., permutations = 999L) {
  geographic_once(cv_run(model, X, y, xy, folds, cat, ..., permutations = permutations))
}

cv_run <- function(model, X, y, xy, folds, cat, ..., permutations) {
  X <- as.data.frame(X)
  n <- nrow(X)
  y <- check_response(y, n)
  xy <- as_xy(xy)
  if (nrow(xy) != n) {
    stop("`xy` has ", nrow(xy), " rows but the covariates have ", n, " rows.", call. = FALSE)
  }
  check_folds(folds, n)
  fitter <- if (is.function(model)) model else switch(
    model,
    ols = function(X, y, xy) {
      m <- ols_fit(X, y, cat)
      function(Xn, xyn) predict(m, Xn)
    },
    gwr = function(X, y, xy) {
      m <- gwr_fit(X, y, xy, cat = cat, ...)
      function(Xn, xyn) predict(m, Xn, xyn)
    },
    stop("Unknown model '", model, "'.", call. = FALSE))
  yhat <- rep(NA_real_, n)
  ids <- if (folds$scheme == "bloo") seq_len(n) else test_ids(folds)
  if (folds$scheme == "bloo" && is.null(folds$xy)) folds$xy <- xy
  for (f in ids) {
    test <- if (folds$scheme == "bloo") seq_len(n) == f else folds$fold == f
    train <- train_rows(folds, f) & !test
    if (sum(train) < 3L) next
    pred <- fitter(X[train, , drop = FALSE], y[train], xy[train, , drop = FALSE])
    yhat[test] <- pred(X[test, , drop = FALSE], xy[test, , drop = FALSE])
  }
  mi <- moran_i(y - yhat, xy, permutations = permutations)
  structure(list(yhat = yhat, metrics = cv_metrics(y, yhat), moran_i = mi$I, moran_p = mi$p,
                 fold = folds$fold, scheme = folds$scheme),
            class = "sml_cv")
}

#' @export
print.sml_cv <- function(x, ...) {
  m <- x$metrics
  cat(sprintf("<sml_cv> %s design: RMSE %.4f, MAE %.4f, R2 %.4f, bias %.4f, CCC %.4f\n",
              x$scheme, m$rmse, m$mae, m$r2, m$bias, m$ccc))
  invisible(x)
}
