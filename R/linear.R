# SPDX-License-Identifier: GPL-2.0-or-later
# Design matrix, ordinary least squares and the GWR form of AICc (port of core/linear.py).

#' Design matrix with one-hot categorical columns
#'
#' Categorical covariates hold integer codes `0..L-1`; they enter as one column per level
#' `1..L-1` (the first level is the reference). An unseen code (`-1`) gets all-zero dummies.
#'
#' @param X Numeric matrix or data frame of covariates.
#' @param cat Named or positional integer vector: number of levels of each categorical column
#'   (names are matched to the column names of `X`), or `NULL`.
#' @param intercept Whether to add an intercept column.
#' @return A numeric matrix with attributes `labels` and `source` (index of the covariate each
#'   column comes from, `0` for the intercept).
#' @examples
#' s <- reference_samples()
#' head(design_matrix(s[, c("c1", "c4")], cat = c(c4 = 4)))
#' @export
design_matrix <- function(X, cat = NULL, intercept = TRUE) {
  X <- as.matrix(X)
  storage.mode(X) <- "double"
  names <- colnames(X)
  if (is.null(names)) names <- paste0("x", seq_len(ncol(X)) - 1L)
  levels_of <- cat_levels(cat, names)
  cols <- list()
  labels <- character(0)
  source <- integer(0)
  if (intercept) {
    cols[[1L]] <- rep(1, nrow(X))
    labels <- "intercept"
    source <- 0L
  }
  for (j in seq_len(ncol(X))) {
    L <- levels_of[j]
    if (!is.na(L)) {
      for (lev in seq_len(L - 1L)) {
        cols[[length(cols) + 1L]] <- as.numeric(X[, j] == lev)
        labels <- c(labels, paste0(names[j], "=", lev))
        source <- c(source, j)
      }
    } else {
      cols[[length(cols) + 1L]] <- X[, j]
      labels <- c(labels, names[j])
      source <- c(source, j)
    }
  }
  A <- if (length(cols)) do.call(cbind, cols) else matrix(0, nrow(X), 0L)
  colnames(A) <- labels
  attr(A, "labels") <- labels
  attr(A, "source") <- source
  A
}

cat_levels <- function(cat, names) {
  out <- rep(NA_integer_, length(names))
  if (is.null(cat) || !length(cat)) return(out)
  if (!is.null(names(cat))) {
    idx <- match(names(cat), names)
    if (anyNA(idx)) stop("Unknown categorical covariate: ", names(cat)[is.na(idx)][1L], call. = FALSE)
  } else {
    stop("`cat` must be a named vector of level counts.", call. = FALSE)
  }
  out[idx] <- as.integer(cat)
  out
}

# Training data: every categorical code must have a level, i.e. the level count is at least the
# highest code plus one (otherwise the top codes silently share the reference level's dummies).
check_cat_codes <- function(X, cat) {
  if (is.null(cat) || !length(cat)) return(invisible(NULL))
  X <- as.matrix(X)
  names <- colnames(X)
  if (is.null(names)) names <- paste0("x", seq_len(ncol(X)) - 1L)
  levels_of <- cat_levels(cat, names)
  for (j in which(!is.na(levels_of))) {
    v <- suppressWarnings(as.numeric(X[, j]))
    v <- v[is.finite(v)]
    if (!length(v)) next
    if (any(v != round(v)) || min(v) < 0) {
      stop("Categorical covariate ", names[j], " must hold integer codes 0 to L - 1.", call. = FALSE)
    }
    if (max(v) >= levels_of[j]) {
      stop("Categorical covariate ", names[j], " has codes up to ", max(v), " but `cat` gives ",
           levels_of[j], " levels; set its level count to at least ", max(v) + 1, ".",
           call. = FALSE)
    }
  }
  invisible(NULL)
}

#' AICc in the form used for GWR
#'
#' \deqn{\mathrm{AIC_c} = 2n\ln\hat{\sigma} + n\ln 2\pi + n\,\frac{n + \operatorname{tr}S}{n - 2 - \operatorname{tr}S},\qquad \hat{\sigma}^2 = \mathrm{RSS}/n}
#' (Hurvich, Simonoff & Tsai 1998; Fotheringham et al. 2002, eq. 2.33). With
#' \eqn{\operatorname{tr}S = k} it is the AICc of an OLS fit.
#'
#' @param rss Residual sum of squares.
#' @param n Number of observations.
#' @param trs Trace of the hat matrix.
#' @return The AICc, or `Inf` when \eqn{n - 2 - \operatorname{tr}S \le 0}.
#' @examples
#' aicc_gwr(1817.4, 400, 8)
#' @export
aicc_gwr <- function(rss, n, trs) {
  if (n - 2 - trs <= 0 || rss <= 0) return(Inf)
  sigma <- sqrt(rss / n)
  2 * n * log(sigma) + n * log(2 * pi) + n * (n + trs) / (n - 2 - trs)
}

#' Ordinary least squares with diagnostics
#'
#' \deqn{\hat{\beta} = (X^\top X)^{-1} X^\top y,\qquad \hat{y}_0 \pm t_{1-\alpha/2,\,n-k}\, s\sqrt{1 + x_0^\top (X^\top X)^{-1} x_0}}
#' solved through the QR decomposition; \eqn{s^2 = \mathrm{RSS}/(n-k)}; adjusted
#' \eqn{R^2 = 1 - (1 - R^2)(n-1)/(n-k)}; AICc in the GWR form with \eqn{\operatorname{tr}S = k};
#' \eqn{\mathrm{VIF}_j = 1/(1 - R_j^2)}.
#'
#' @param X Covariates (matrix or data frame).
#' @param y Response (no missing values).
#' @param cat Named level counts of categorical covariates (see [design_matrix()]); a count
#'   below the highest code plus one is an error.
#' @return An object of class `sml_ols`.
#' @examples
#' s <- reference_samples()
#' m <- ols_fit(s[, paste0("c", 1:5)], s$target, cat = c(c4 = 4))
#' m$coefficients
#' @export
ols_fit <- function(X, y, cat = NULL) {
  check_cat_codes(X, cat)
  A <- check_covariates(design_matrix(X, cat, TRUE))
  n <- nrow(A)
  y <- check_response(y, n)
  k <- ncol(A)
  if (n <= k + 1L) stop("OLS needs more samples (", n, ") than coefficients plus one (", k + 1L, ").",
                        call. = FALSE)
  q <- qr(A, LAPACK = FALSE)
  R <- qr.R(q)
  d <- abs(diag(R))
  if (q$rank < k || min(d) <= 1e-10 * max(d, 1e-300)) {
    stop("The covariates are collinear (the design matrix is rank deficient); remove a duplicated ",
         "or constant covariate.", call. = FALSE)
  }
  beta <- qr.coef(q, y)
  Rinv <- backsolve(R, diag(k))
  xtx_inv <- Rinv %*% t(Rinv)
  piv <- q$pivot
  xtx_inv[piv, piv] <- xtx_inv
  beta <- as.numeric(beta)
  res <- y - drop(A %*% beta)
  rss <- sum(res^2)
  s2 <- rss / (n - k)
  sst <- sum((y - mean(y))^2)
  r2 <- if (sst > 0) 1 - rss / sst else NA_real_
  se <- sqrt(diag(xtx_inv) * s2)
  structure(list(coefficients = stats::setNames(beta, colnames(A)), se = stats::setNames(se, colnames(A)),
                 t = stats::setNames(beta / ifelse(se > 0, se, NA_real_), colnames(A)),
                 xtx_inv = xtx_inv, n = n, k = k, df = n - k, rss = rss, s2 = s2, r2 = r2,
                 adj_r2 = if (sst > 0) 1 - (1 - r2) * (n - 1) / (n - k) else NA_real_,
                 aicc = aicc_gwr(rss, n, k), vif = vif(A), residuals = res,
                 fitted = y - res, cat = cat, names = colnames(as.matrix(X))),
            class = "sml_ols")
}

#' Variance inflation factors
#'
#' @param A Design matrix with an intercept in the first column (as from [design_matrix()]).
#' @return Named numeric vector, one value per non-intercept column.
#' @examples
#' s <- reference_samples()
#' vif(design_matrix(s[, c("c1", "c2", "c3")]))
#' @export
vif <- function(A) {
  labs <- colnames(A)
  has_icpt <- length(labs) && labs[1L] == "intercept"
  start <- if (has_icpt) 2L else 1L
  out <- numeric(0)
  for (j in seq.int(start, ncol(A))) {
    others <- A[, -j, drop = FALSE]
    if (!has_icpt) others <- cbind(1, others)
    yj <- A[, j]
    res <- stats::lm.fit(others, yj)$residuals
    sst <- sum((yj - mean(yj))^2)
    r2 <- if (sst > 0) 1 - sum(res^2) / sst else 1
    out[labs[j]] <- if (r2 < 1 - 1e-12) 1 / (1 - r2) else Inf
  }
  out
}

#' Predictions and intervals of an OLS fit
#'
#' @param object An `sml_ols` fit.
#' @param newdata Covariates with the columns used in the fit.
#' @param interval Whether to return the prediction interval.
#' @param level Interval level.
#' @param ... Unused.
#' @return Numeric vector, or a data frame with `fit`, `lower`, `upper`.
#' @examples
#' s <- reference_samples()
#' m <- ols_fit(s[, paste0("c", 1:5)], s$target, cat = c(c4 = 4))
#' predict(m, s[1:3, paste0("c", 1:5)], interval = TRUE)
#' @export
predict.sml_ols <- function(object, newdata, interval = FALSE, level = 0.9, ...) {
  A <- design_matrix(newdata_columns(newdata, object$names), object$cat, TRUE)
  fit <-unname(drop(A %*% object$coefficients))
  if (!interval) return(fit)
  tq <- stats::qt(1 - (1 - level) / 2, object$df)
  lev <- rowSums((A %*% object$xtx_inv) * A)
  half <- tq * sqrt(object$s2) * sqrt(1 + lev)
  data.frame(fit = fit, lower = fit - half, upper = fit + half)
}

#' @export
print.sml_ols <- function(x, ...) {
  cat(sprintf("<sml_ols> n = %d, k = %d, R2 = %.4f, AICc = %.3f\n", x$n, x$k, x$r2, x$aicc))
  print(cbind(estimate = x$coefficients, se = x$se, t = x$t))
  invisible(x)
}
