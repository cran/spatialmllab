# SPDX-License-Identifier: GPL-2.0-or-later
# Geographically weighted regression (port of core/gwr.py, class GWR).

gwr_kernels <- c("bisquare", "gaussian")
golden_delta <- 0.38197

#' GWR kernel weights
#'
#' Adaptive bisquare \eqn{w = (1 - (d/d_k)^2)^2} for \eqn{d < d_k}, else 0, where \eqn{d_k} is
#' the distance to the \eqn{k}-th nearest sample counting the sample itself, times 1.0000001
#' (as PySAL mgwr); fixed Gaussian \eqn{w = \exp(-\tfrac12 (d/b)^2)}.
#'
#' @param D Distance matrix (rows: regression points, columns: samples).
#' @param bw Number of neighbours (bisquare) or bandwidth in metres (Gaussian).
#' @param kernel `"bisquare"` or `"gaussian"`.
#' @return Weight matrix of the shape of `D`.
#' @examples
#' D <- as.matrix(dist(cbind(1:5, 0)))
#' gwr_weights(D, 3, "bisquare")
#' @export
gwr_weights <- function(D, bw, kernel = gwr_kernels) {
  kernel <- match.arg(kernel)
  if (kernel == "bisquare") {
    k <- max(1L, min(as.integer(round(bw)), ncol(D)))
    dk <- apply(D, 1L, function(r) sort.int(r, partial = k)[k]) * 1.0000001
    z <- D / ifelse(dk > 0, dk, 1e-300)
    W <- (1 - z^2)^2
    W[D >= dk] <- 0
    return(W)
  }
  exp(-0.5 * (D / bw)^2)
}

# One GWR pass at the training locations.
gwr_pass <- function(A, y, D, bw, kernel, full = FALSE) {
  n <- nrow(A)
  k <- ncol(A)
  W <- gwr_weights(D, bw, kernel)
  params <- matrix(NA_real_, n, k)
  S <- rep(NA_real_, n)
  if (full) {
    bse <- matrix(NA_real_, n, k)
    cond <- rep(NA_real_, n)
  }
  for (i in seq_len(n)) {
    w <- W[i, ]
    Aw <- A * w
    M <- crossprod(Aw, A)
    inv <- tryCatch(solve(M), error = function(e) NULL)
    if (is.null(inv) || any(!is.finite(inv))) next
    b <- inv %*% crossprod(Aw, y)
    params[i, ] <- b
    S[i] <- drop(A[i, ] %*% inv %*% A[i, ]) * w[i]
    if (full) {
      M2 <- crossprod(Aw * w, A)
      cct <- inv %*% M2 %*% inv
      bse[i, ] <- sqrt(pmax(diag(cct), 0))
      ev <- eigen(M, symmetric = TRUE, only.values = TRUE)$values
      cond[i] <- sqrt(max(ev) / min(ev))
    }
  }
  predy <- rowSums(A * params)
  out <- list(params = params, S = S, predy = predy, resid = y - predy, W = W)
  if (full) {
    out$bse_unit <- bse
    out$cond <- cond
  }
  out
}

gwr_score <- function(A, y, D, bw, kernel, criterion = "AICc") {
  r <- gwr_pass(A, y, D, bw, kernel)
  if (any(!is.finite(r$S))) return(Inf)
  n <- nrow(A)
  if (criterion == "AICc") return(aicc_gwr(sum(r$resid^2), n, sum(r$S)))
  den <- 1 - r$S
  if (any(den <= 0)) return(Inf)
  mean((r$resid / den)^2)
}

#' Golden-section search of PySAL mgwr
#'
#' The search used for GWR and MGWR bandwidths (`sel_bw.golden_section` of PySAL mgwr):
#' \eqn{\delta = 0.38197}, integer steps for adaptive kernels, stop when two scores differ by
#' less than `tol`; scores are cached. As in PySAL mgwr, the bounds `a` and `c` themselves are
#' never scored: the first trial values lie inside the interval, so when the score keeps falling
#' towards a bound the search stops at the last interior value next to it. This is kept for
#' parity with PySAL mgwr; when `trace` ends next to a bound, compare the score at the bound
#' directly.
#'
#' @param a,c Search bounds.
#' @param fun Score function of one bandwidth (lower is better).
#' @param tol Score tolerance.
#' @param max_iter Maximum number of iterations.
#' @param int_score Round the trial bandwidths to whole numbers.
#' @return A list with `bw` (rounded to two decimals), `score` and `trace` (data frame).
#' @examples
#' golden_section(0, 10, function(h) (h - 3.3)^2)$bw
#' @export
golden_section <- function(a, c, fun, tol = 1e-6, max_iter = 200L, int_score = FALSE) {
  b <- a + golden_delta * abs(c - a)
  d <- c - golden_delta * abs(c - a)
  cache <- new.env(parent = emptyenv())
  score <- function(h) {
    key <- format(h, digits = 17)
    if (!exists(key, envir = cache, inherits = FALSE)) assign(key, fun(h), envir = cache)
    get(key, envir = cache, inherits = FALSE)
  }
  diff <- 1e9
  iters <- 0L
  opt_val <- b
  opt_score <- Inf
  tr_val <- numeric(0)
  tr_score <- numeric(0)
  while (abs(diff) > tol && iters < max_iter) {
    iters <- iters + 1L
    if (int_score) {
      b <- round(b)
      d <- round(d)
    }
    score_b <- score(b)
    score_d <- score(d)
    if (score_b <= score_d) {
      opt_val <- b
      opt_score <- score_b
      c <- d
      d <- b
      b <- a + golden_delta * abs(c - a)
    } else {
      opt_val <- d
      opt_score <- score_d
      a <- b
      b <- d
      d <- c - golden_delta * abs(c - a)
    }
    tr_val <- c(tr_val, opt_val)
    tr_score <- c(tr_score, opt_score)
    dd <- score_b - score_d
    diff <- if (is.finite(dd)) dd else if (identical(score_b, score_d)) 0 else 1
  }
  list(bw = round(opt_val, 2), score = opt_score, trace = data.frame(bw = tr_val, score = tr_score))
}

gwr_bounds <- function(cxy, kernel, n_vars) {
  n <- nrow(cxy)
  if (kernel == "bisquare") return(c(min(40 + 2 * n_vars, n), n))
  smp <- if (n <= 3000L) cxy else cxy[floor(seq(0, n - 1, length.out = 3000L)) + 1, , drop = FALSE]
  D <- cross_dist(smp, smp)
  off <- D[row(D) != col(D)]
  c(min(off) / 2, max(off) * 2)
}

#' Geographically weighted regression
#'
#' \deqn{\hat{\beta}(u_i) = (X^\top W_i X)^{-1} X^\top W_i y,\qquad w_{ij} = \left(1 - (d_{ij}/d_{k})^2\right)^2 \mathbf{1}[d_{ij} < d_{k}]}
#' (Brunsdon, Fotheringham & Charlton 1996). Hat diagonal
#' \eqn{S_{ii} = x_i^\top (X^\top W_i X)^{-1} x_i\, w_{ii}}; AICc in the GWR form (see
#' [aicc_gwr()]); CV score \eqn{\frac1n\sum_i (e_i/(1 - S_{ii}))^2}. Without a bandwidth the
#' golden-section search of PySAL mgwr is run on AICc or CV (bounds \eqn{40 + 2k} to \eqn{n}
#' neighbours for the adaptive kernel; half the smallest to twice the largest pairwise
#' distance for the fixed kernel); as in PySAL mgwr the bounds themselves are not scored (see
#' [golden_section()]). Local standard errors from
#' \eqn{C_i C_i^\top \hat{\sigma}^2}, \eqn{C_i = (X^\top W_i X)^{-1} X^\top W_i},
#' \eqn{\hat{\sigma}^2 = \mathrm{RSS}/(n - \operatorname{tr}S)}; the adjusted significance level
#' \eqn{\xi = \alpha k / \operatorname{tr}S} of da Silva & Fotheringham (2016) with the critical
#' \eqn{t} at \eqn{n - \operatorname{tr}S} degrees of freedom; local
#' \eqn{R^2_i = 1 - \sum_j w_{ij} e_j^2 / \sum_j w_{ij} (y_j - \bar{y}_i)^2}; condition number
#' of \eqn{W_i^{1/2} X}.
#'
#' @param X Covariates (matrix or data frame); an intercept is added.
#' @param y Response.
#' @param xy Sample coordinates (projected, metres).
#' @param kernel `"bisquare"` (adaptive, `bandwidth` = neighbours) or `"gaussian"` (fixed,
#'   `bandwidth` in metres).
#' @param bandwidth Bandwidth, or `NULL` to search it. An adaptive bandwidth larger than the
#'   number of samples gives a warning and acts as `bandwidth = n`.
#' @param criterion `"AICc"` or `"CV"` for the search.
#' @param cat Named level counts of categorical covariates.
#' @param alpha Significance level for the adjusted critical \eqn{t}.
#' @return An object of class `sml_gwr` with `params`, `bse`, `tvalues`, `S`, `tr_S`, `rss`,
#'   `sigma2`, `aicc`, `r2`, `local_r2`, `cond`, `adj_alpha`, `critical_t`, `bw` and `trace`.
#' @references
#' Brunsdon, C., Fotheringham, A. S., & Charlton, M. E. (1996). Geographically weighted
#' regression: a method for exploring spatial nonstationarity. Geographical Analysis, 28(4),
#' 281-298.
#'
#' da Silva, A. R., & Fotheringham, A. S. (2016). The multiple testing issue in geographically
#' weighted regression. Geographical Analysis, 48(3), 233-247.
#' @examples
#' s <- reference_samples()
#' g <- gwr_fit(s[, c("c1", "c2")], s$target, s[, c("x", "y")], bandwidth = 80)
#' c(AICc = g$aicc, trS = g$tr_S)
#' @export
gwr_fit <- function(X, y, xy, kernel = gwr_kernels, bandwidth = NULL, criterion = c("AICc", "CV"),
                    cat = NULL, alpha = 0.05) {
  kernel <- match.arg(kernel)
  criterion <- match.arg(criterion)
  check_cat_codes(X, cat)
  A <- check_covariates(design_matrix(X, cat, TRUE))
  n <- nrow(A)
  k <- ncol(A)
  y <- check_response(y, n)
  xy <- as_xy(xy)
  if (nrow(xy) != n) {
    stop("`xy` has ", nrow(xy), " rows but the covariates have ", n, " rows.", call. = FALSE)
  }
  if (n > 20000L) stop("GWR is limited to 20 000 samples.", call. = FALSE)
  if (n <= k + 2L) stop("GWR needs more samples than coefficients plus two.", call. = FALSE)
  if (!is.null(bandwidth) && kernel == "bisquare" && bandwidth > n) {
    warning("The bandwidth (", format(bandwidth), " neighbours) exceeds the number of samples (",
            n, "); the adaptive kernel uses all samples, as with bandwidth = ", n, ".",
            call. = FALSE)
  }
  origin <- c(min(xy[, 1L]), min(xy[, 2L]))
  cxy <- shift_origin(xy, origin)
  D <- cross_dist(cxy, cxy)
  if (is.null(bandwidth)) {
    bounds <- gwr_bounds(cxy, kernel, k)
    gs <- golden_section(bounds[1L], bounds[2L], function(h) gwr_score(A, y, D, h, kernel, criterion),
                         int_score = (kernel == "bisquare"))
    bw <- if (kernel == "bisquare") round(gs$bw) else gs$bw
    trace <- gs$trace
  } else {
    bw <- as.numeric(bandwidth)
    trace <- data.frame(bw = numeric(0), score = numeric(0))
  }
  r <- gwr_pass(A, y, D, bw, kernel, full = TRUE)
  if (any(!is.finite(r$params))) {
    stop("GWR failed at some locations (local design matrix singular); use a larger bandwidth or ",
         "fewer covariates.", call. = FALSE)
  }
  colnames(r$params) <- colnames(A)
  tr_S <- sum(r$S)
  rss <- sum(r$resid^2)
  sigma2 <- rss / (n - tr_S)
  bse <- r$bse_unit * sqrt(sigma2)
  colnames(bse) <- colnames(A)
  sst <- sum((y - mean(y))^2)
  W <- r$W
  ybar <- drop(W %*% y) / rowSums(W)
  tss <- rowSums(W * (matrix(y, n, n, byrow = TRUE) - ybar)^2)
  rssw <- drop(W %*% (r$resid^2))
  adj_alpha <- alpha * k / tr_S
  structure(list(params = r$params, bse = bse, tvalues = r$params / ifelse(bse > 0, bse, NA_real_),
                 S = r$S, tr_S = tr_S, predy = r$predy, resid = r$resid, rss = rss, sigma2 = sigma2,
                 aicc = aicc_gwr(rss, n, tr_S), r2 = if (sst > 0) 1 - rss / sst else NA_real_,
                 local_r2 = 1 - rssw / ifelse(tss > 0, tss, NA_real_), cond = r$cond,
                 adj_alpha = adj_alpha, critical_t = stats::qt(1 - adj_alpha / 2, n - tr_S),
                 bw = bw, kernel = kernel, criterion = criterion, trace = trace, n = n, k = k,
                 A = A, y = y, cxy = cxy, origin = origin, cat = cat,
                 names = colnames(as.matrix(X))),
            class = "sml_gwr")
}

#' Local GWR coefficients at new locations
#'
#' Uses the same kernel on the training samples (adaptive: the \eqn{k}-th nearest training
#' sample of the new location).
#'
#' @param object An `sml_gwr` fit.
#' @param xy New locations (two-column matrix).
#' @return Matrix of local coefficients, one row per location.
#' @examples
#' s <- reference_samples()
#' g <- gwr_fit(s[, c("c1", "c2")], s$target, s[, c("x", "y")], bandwidth = 80)
#' gwr_coefficients_at(g, reference_prediction_xy()[1:3, ])
#' @export
gwr_coefficients_at <- function(object, xy) {
  c0 <- shift_origin(as_xy(xy), object$origin)
  W <- gwr_weights(cross_dist(c0, object$cxy), object$bw, object$kernel)
  out <- matrix(NA_real_, nrow(c0), object$k, dimnames = list(NULL, colnames(object$A)))
  for (i in seq_len(nrow(c0))) {
    Aw <- object$A * W[i, ]
    inv <- tryCatch(solve(crossprod(Aw, object$A)), error = function(e) NULL)
    if (!is.null(inv)) out[i, ] <- inv %*% crossprod(Aw, object$y)
  }
  out
}

#' Predictions of a GWR fit
#'
#' @param object An `sml_gwr` fit.
#' @param newdata Covariates at the new locations.
#' @param xy New locations.
#' @param ... Unused.
#' @return Numeric vector.
#' @examples
#' s <- reference_samples()
#' g <- gwr_fit(s[, c("c1", "c2")], s$target, s[, c("x", "y")], bandwidth = 80)
#' predict(g, s[1:3, c("c1", "c2")], s[1:3, c("x", "y")])
#' @export
predict.sml_gwr <- function(object, newdata, xy, ...) {
  A <- design_matrix(newdata_columns(newdata, object$names), object$cat, TRUE)
  unname(rowSums(A * gwr_coefficients_at(object, xy)))
}

#' @export
print.sml_gwr <- function(x, ...) {
  cat(sprintf("<sml_gwr> %s kernel, bandwidth %s, n = %d, tr(S) = %.3f, AICc = %.3f, R2 = %.4f\n",
              x$kernel, format(x$bw), x$n, x$tr_S, x$aicc, x$r2))
  invisible(x)
}
