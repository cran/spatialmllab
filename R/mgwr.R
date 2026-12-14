# SPDX-License-Identifier: GPL-2.0-or-later
# Multiscale GWR (port of core/gwr.py, class MGWR).

uni_pass <- function(x, r, W) {
  num <- drop(W %*% (x * r))
  den <- drop(W %*% (x * x))
  beta <- ifelse(den > 0, num / ifelse(den > 0, den, 1), NA_real_)
  S <- diag(W) * x * x / ifelse(den > 0, den, NA_real_)
  list(beta = beta, S = S)
}

#' Multiscale geographically weighted regression
#'
#' \deqn{y_i = \sum_{j=0}^{k} \beta_{b_j j}(u_i)\, x_{ij} + \varepsilon_i}
#' (Fotheringham, Yang & Kang 2017; Oshan et al. 2019). Covariates (except the intercept) and
#' the response are standardised with the population standard deviation; back-fitting starts
#' from the GWR solution at the AICc bandwidth; for each term the partial residual is regressed
#' on that term alone by a univariate GWR whose bandwidth is chosen by golden section on its
#' AICc; convergence when the score of change
#' \eqn{\mathrm{SOC} = \sqrt{\frac{\sum (f_{new} - f)^2 / n}{\sum_i (\sum_j f_{new,ij})^2}} < 10^{-5}}
#' or after `max_iter` iterations; a term whose bandwidth repeats five times is frozen.
#' Covariate-specific effective numbers of parameters \eqn{\mathrm{ENP}_j = \operatorname{tr}(R_j)}
#' and standard errors come from the operator \eqn{R_j} of Yu et al. (2020), iterated with the
#' final bandwidths until no entry moves by more than \eqn{10^{-6}} of the largest entry of
#' \eqn{\sum_j R_j}; adjusted significance level \eqn{\alpha / \mathrm{ENP}_j}.
#'
#' Only the adaptive bisquare kernel is supported here.
#'
#' @inheritParams gwr_fit
#' @param tol Convergence tolerance of the score of change.
#' @param max_iter Maximum number of back-fitting iterations.
#' @param inference Whether to compute the operator, ENP, standard errors and AICc (memory
#'   \eqn{O(k n^2)}).
#' @return An object of class `sml_mgwr` with `params` (standardised scale), `bws`, `init_bw`,
#'   `enp`, `tr_S`, `aicc`, `bse`, `tvalues`, `adj_alpha`, `critical_t`, `iterations`,
#'   `converged` and `soc`.
#' @references
#' Fotheringham, A. S., Yang, W., & Kang, W. (2017). Multiscale geographically weighted
#' regression (MGWR). Annals of the American Association of Geographers, 107(6), 1247-1265.
#'
#' Yu, H., Fotheringham, A. S., Li, Z., Oshan, T., Kang, W., & Wolf, L. J. (2020). Inference
#' in multiscale geographically weighted regression. Geographical Analysis, 52(1), 87-106.
#' @examples
#' \donttest{
#' s <- reference_samples()[1:150, ]
#' m <- mgwr_fit(s[, c("c1", "c2")], s$target, s[, c("x", "y")], max_iter = 20)
#' m$bws
#' }
#' @export
mgwr_fit <- function(X, y, xy, cat = NULL, tol = 1e-5, max_iter = 200L, alpha = 0.05,
                     inference = TRUE) {
  kernel <- "bisquare"
  check_cat_codes(X, cat)
  A <- check_covariates(design_matrix(X, cat, TRUE))
  n <- nrow(A)
  k <- ncol(A)
  y <- check_response(y, n)
  if (n > 10000L) stop("MGWR is limited to 10 000 samples.", call. = FALSE)
  pop_sd <- function(v) sqrt(mean((v - mean(v))^2))
  x_mean <- colMeans(A[, -1L, drop = FALSE])
  x_sd <- apply(A[, -1L, drop = FALSE], 2L, pop_sd)
  if (any(x_sd == 0)) stop("A covariate is constant; MGWR needs varying covariates.", call. = FALSE)
  y_mean <- mean(y)
  y_sd <- pop_sd(y)
  Z <- A
  Z[, -1L] <- sweep(sweep(A[, -1L, drop = FALSE], 2L, x_mean, "-"), 2L, x_sd, "/")
  ys <- (y - y_mean) / y_sd
  xy <- as_xy(xy)
  if (nrow(xy) != n) {
    stop("`xy` has ", nrow(xy), " rows but the covariates have ", n, " rows.", call. = FALSE)
  }
  origin <- c(min(xy[, 1L]), min(xy[, 2L]))
  cxy <- shift_origin(xy, origin)
  D <- cross_dist(cxy, cxy)
  b0 <-gwr_bounds(cxy, kernel, k)
  init <- golden_section(b0[1L], b0[2L], function(h) gwr_score(Z, ys, D, h, kernel, "AICc"),
                         int_score = TRUE)
  init_bw <- round(init$bw)
  g <- gwr_pass(Z, ys, D, init_bw, kernel)
  params <- g$params
  XB <- Z * params
  err <- ys - rowSums(XB)
  b1 <- gwr_bounds(cxy, kernel, 1L)
  bws <- rep(NA_real_, k)
  history <- vector("list", k)
  frozen <- rep(FALSE, k)
  soc <- numeric(0)
  it <- 0L
  wcache <- new.env(parent = emptyenv())
  weights_of <- function(h) {
    key <- format(h, digits = 17)
    if (!exists(key, envir = wcache, inherits = FALSE)) assign(key, gwr_weights(D, h, kernel), envir = wcache)
    get(key, envir = wcache, inherits = FALSE)
  }
  for (it in seq_len(max_iter)) {
    new_XB <- XB
    for (j in seq_len(k)) {
      x <- Z[, j]
      r <- XB[, j] + err
      if (frozen[j]) {
        bw <- bws[j]
      } else {
        score <- function(h) {
          u <- uni_pass(x, r, weights_of(h))
          if (any(!is.finite(u$S))) return(Inf)
          e <- r - x * u$beta
          aicc_gwr(sum(e * e), n, sum(u$S))
        }
        bw <- round(golden_section(b1[1L], b1[2L], score, int_score = TRUE)$bw)
      }
      u <- uni_pass(x, r, weights_of(bw))
      params[, j] <- u$beta
      new_XB[, j] <- x * u$beta
      err <- r - new_XB[, j]
      bws[j] <- bw
      history[[j]] <- c(history[[j]], bw)
      hj <- history[[j]]
      if (length(hj) >= 5L && length(unique(utils::tail(hj, 5L))) == 1L) frozen[j] <- TRUE
    }
    num <- sum((new_XB - XB)^2) / n
    den <- sum(rowSums(new_XB)^2)
    s <- if (den > 0) sqrt(num / den) else 0
    XB <- new_XB
    soc <- c(soc, s)
    if (s < tol) break
  }
  colnames(params) <- colnames(A)
  names(bws) <- colnames(A)
  resid <- ys - rowSums(XB)
  out <- list(params = params, bws = bws, init_bw = init_bw, iterations = it,
              converged = length(soc) > 0 && utils::tail(soc, 1L) < tol, soc = soc,
              partial = XB + err, predy_std = rowSums(XB), resid_std = resid, rss = sum(resid^2),
              n = n, k = k, Z = Z, ys = ys, cxy = cxy, origin = origin, x_mean = x_mean,
              x_sd = x_sd, y_mean = y_mean, y_sd = y_sd, cat = cat, names = colnames(as.matrix(X)),
              enp = NULL, tr_S = NULL, aicc = NULL, bse = NULL, max_iter = max_iter)
  if (inference) out <- c(out[setdiff(names(out), c("enp", "tr_S", "aicc", "bse"))],
                          mgwr_operator(out, D, init_bw, weights_of, alpha))
  structure(out, class = "sml_mgwr")
}

mgwr_operator <- function(fit, D, init_bw, weights_of, alpha) {
  n <- fit$n
  k <- fit$k
  Z <- fit$Z
  Aj <- lapply(seq_len(k), function(j) {
    W <- weights_of(fit$bws[j])
    x <- Z[, j]
    den <- drop(W %*% (x * x))
    (x * W * matrix(x, n, n, byrow = TRUE)) / den
  })
  W0 <- weights_of(init_bw)
  R <- lapply(seq_len(k), function(j) matrix(0, n, n))
  for (i in seq_len(n)) {
    Zw <- Z * W0[i, ]
    Ci <- solve(crossprod(Zw, Z)) %*% t(Zw)
    for (j in seq_len(k)) R[[j]][i, ] <- Z[i, j] * Ci[j, ]
  }
  eye <- diag(n)
  total <- Reduce(`+`, R)
  for (it in seq_len(fit$max_iter)) {
    delta <- 0
    for (j in seq_len(k)) {
      new <- Aj[[j]] %*% (eye - (total - R[[j]]))
      delta <- max(delta, max(abs(new - R[[j]])))
      total <- total + new - R[[j]]
      R[[j]] <- new
    }
    if (delta < 1e-6 * max(max(abs(total)), 1e-300)) break
  }
  enp <- vapply(R, function(m) sum(diag(m)), numeric(1))
  names(enp) <- colnames(fit$params)
  tr_S <- sum(enp)
  sigma2 <- fit$rss / (n - tr_S)
  bse <- vapply(seq_len(k), function(j) sqrt(rowSums((R[[j]] / Z[, j])^2) * sigma2), numeric(n))
  colnames(bse) <- colnames(fit$params)
  adj_alpha <- alpha / pmax(enp, 1)
  list(enp = enp, tr_S = tr_S, sigma2 = sigma2, bse = bse,
       tvalues = fit$params / ifelse(bse > 0, bse, NA_real_), aicc = aicc_gwr(fit$rss, n, tr_S),
       adj_alpha = adj_alpha, critical_t = stats::qt(1 - adj_alpha / 2, n - tr_S),
       operator_iterations = it)
}

#' Local MGWR coefficients at new locations
#'
#' Each term's local regression of its final partial residual is evaluated at the new
#' location with the term's bandwidth (standardised scale).
#'
#' @param object An `sml_mgwr` fit.
#' @param xy New locations.
#' @return Matrix of local coefficients.
#' @examples
#' \donttest{
#' s <- reference_samples()[1:150, ]
#' m <- mgwr_fit(s[, c("c1", "c2")], s$target, s[, c("x", "y")], max_iter = 20, inference = FALSE)
#' mgwr_coefficients_at(m, s[1:2, c("x", "y")])
#' }
#' @export
mgwr_coefficients_at <- function(object, xy) {
  c0 <- shift_origin(as_xy(xy), object$origin)
  D <- cross_dist(c0, object$cxy)
  out <- matrix(NA_real_, nrow(c0), object$k, dimnames = list(NULL, colnames(object$params)))
  for (j in seq_len(object$k)) {
    x <- object$Z[, j]
    W <- gwr_weights(D, object$bws[j], "bisquare")
    den <- drop(W %*% (x * x))
    out[, j] <- ifelse(den > 0, drop(W %*% (x * object$partial[, j])) / ifelse(den > 0, den, 1), NA_real_)
  }
  out
}

#' Predictions of an MGWR fit
#'
#' @param object An `sml_mgwr` fit.
#' @param newdata Covariates at the new locations.
#' @param xy New locations.
#' @param ... Unused.
#' @return Numeric vector on the scale of the response.
#' @examples
#' \donttest{
#' s <- reference_samples()[1:150, ]
#' m <- mgwr_fit(s[, c("c1", "c2")], s$target, s[, c("x", "y")], max_iter = 20, inference = FALSE)
#' predict(m, s[1:2, c("c1", "c2")], s[1:2, c("x", "y")])
#' }
#' @export
predict.sml_mgwr <- function(object, newdata, xy, ...) {
  A <- design_matrix(newdata_columns(newdata, object$names), object$cat, TRUE)
  Z <- A
  Z[, -1L] <- sweep(sweep(A[, -1L, drop = FALSE], 2L, object$x_mean, "-"), 2L, object$x_sd, "/")
  unname(object$y_mean + object$y_sd * rowSums(Z * mgwr_coefficients_at(object, xy)))
}

#' @export
print.sml_mgwr <- function(x, ...) {
  cat(sprintf("<sml_mgwr> n = %d, %d iterations%s\n", x$n, x$iterations,
              if (x$converged) "" else " (not converged)"))
  print(rbind(bandwidth = x$bws, ENP = if (is.null(x$enp)) NA else x$enp))
  invisible(x)
}
