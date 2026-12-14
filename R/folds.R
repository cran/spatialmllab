# SPDX-License-Identifier: GPL-2.0-or-later
# Validation designs for spatial prediction.

fold_schemes <- c("random", "blocks", "hex", "cluster", "bloo", "knndm")

fold_labels <- c(random = "Random k-fold", blocks = "Spatial blocks", hex = "Hexagonal blocks",
                 cluster = "Coordinate clusters", bloo = "Buffered leave-one-out", knndm = "kNNDM")

#' Validation designs for spatial cross-validation
#'
#' Assigns every sample to a test fold. All schemes work on coordinates shifted by their
#' minimum, so a translation of the samples gives the same folds.
#'
#' \describe{
#'   \item{`random`}{a seeded permutation dealt round-robin into `k` folds.}
#'   \item{`blocks`}{square blocks of side `size` anchored at the sample extent minimum;
#'     blocks are shuffled with the seed, sorted by sample count (largest first, stable) and
#'     each goes to the fold with the fewest samples so far (Roberts et al. 2017; Valavi et
#'     al. 2019). The seed only orders blocks that hold the same number of samples, so when the
#'     block counts differ the folds are the same for every seed; to vary the assignment, vary
#'     `size`.}
#'   \item{`hex`}{pointy-top hexagons with the area of a `size` x `size` square, same balance.}
#'   \item{`cluster`}{k-means++ on the coordinates, one fold per cluster (Brenning 2012).}
#'   \item{`bloo`}{buffered leave-one-out: sample \eqn{i} is tested alone and every sample
#'     within `radius` of it is removed from its training set (Le Rest et al. 2014).}
#'   \item{`knndm`}{k-fold nearest-neighbour distance matching (Linnenbrink et al. 2024):
#'     Ward clustering of the coordinates is cut at \eqn{q} clusters for \eqn{q} on a 100-point
#'     log grid from \eqn{k} to \eqn{n - 2}; clusters are ordered along the first principal axis
#'     of their centroids, clusters holding at least \eqn{n/k} samples get a fold of their own
#'     and the rest are dealt round-robin to the remaining folds; the cut whose CV
#'     nearest-neighbour distance distribution has the smallest Wasserstein-1 distance to the
#'     prediction-to-sample distribution is kept (folds larger than half the samples are not
#'     allowed). When a one-sided Kolmogorov-Smirnov test does not show that samples are closer
#'     to each other than prediction locations are to samples (\eqn{p \ge 0.05}), the random
#'     k-fold design is returned. The kNNDM assignment involves no random draw, so it equals
#'     the reference assignment exactly.}
#' }
#'
#' The random, block and cluster designs use R's random number generator, so their fold
#' labels differ from those of the Python reference implementation (which uses NumPy's PCG64) for the same seed; the block
#' membership and the kNNDM folds do not depend on the generator. The caller's random number
#' stream is left unchanged.
#'
#' @param xy Two-column matrix or data frame of projected coordinates (metres); coordinates that
#'   look like longitude and latitude give a warning.
#' @param scheme One of `"random"`, `"blocks"`, `"hex"`, `"cluster"`, `"bloo"`, `"knndm"`.
#' @param k Number of folds (ignored by `"bloo"`).
#' @param size Block side in metres (`"blocks"`, `"hex"`).
#' @param radius Buffer radius in metres (`"bloo"`).
#' @param pred_xy Prediction locations (`"knndm"`), a two-column matrix.
#' @param seed Integer seed (block designs: only breaks ties between blocks of equal size).
#' @return An object of class `sml_folds`: a list with `scheme`, `k`, `fold` (integer fold of
#'   every sample, `1..k`; `0` marks a sample never tested), `size`, `radius`, `seed`, `note`,
#'   `W` (kNNDM only), `blocks` (block id of every sample for the block schemes) and `xy`.
#' @references
#' Linnenbrink, J., Milà, C., Ludwig, M., & Meyer, H. (2024). kNNDM CV: k-fold
#' nearest-neighbour distance matching cross-validation for map accuracy estimation.
#' Geoscientific Model Development, 17, 5897-5912.
#'
#' Roberts, D. R., et al. (2017). Cross-validation strategies for data with temporal, spatial,
#' hierarchical, or phylogenetic structure. Ecography, 40(8), 913-929.
#' @examples
#' xy <- reference_samples()[, c("x", "y")]
#' f <- make_folds(xy, "blocks", k = 5, size = 2000)
#' table(f$fold)
#' @export
make_folds <- function(xy, scheme = fold_schemes, k = 5L, size = NULL, radius = NULL,
                       pred_xy = NULL, seed = 42L) {
  scheme <- match.arg(scheme)
  xy <- as_xy(xy)
  n <- nrow(xy)
  if (n < 3L) stop("Cross-validation needs at least three samples.", call. = FALSE)
  k <- check_count(k, "k", 1L)
  if (scheme != "bloo" && (k < 2L || k > n)) {
    stop("`k` must be between 2 and the number of samples (", n, ").", call. = FALSE)
  }
  origin <- c(min(xy[, 1L]), min(xy[, 2L]))
  cxy <- shift_origin(xy, origin)
  blocks <- NULL
  W <- NULL
  note <- unname(fold_labels[scheme])
  if (scheme == "random") {
    fold <- with_seed(seed, random_kfold(n, k))
  } else if (scheme %in% c("blocks", "hex")) {
    if (is.null(size) || !is.finite(size) || size <= 0) {
      stop("Spatial blocks need a positive block size in metres.", call. = FALSE)
    }
    ids <- if (scheme == "blocks") square_block_ids(cxy, size) else hex_block_ids(cxy, size)
    key <- ids$col * 1000003 + ids$row
    uniq <- sort(unique(key))
    if (length(uniq) < k) {
      stop("Only ", length(uniq), " blocks hold samples; use a smaller block size or fewer folds.",
           call. = FALSE)
    }
    blocks <- match(key, uniq)
    fold <- with_seed(seed, balance_blocks(blocks, k))
    note <- sprintf("%s of %.0f m, %d blocks in %d folds", fold_labels[scheme], size, length(uniq), k)
  } else if (scheme == "cluster") {
    fold <- with_seed(seed, kmeanspp(cxy, k))
    note <- sprintf("k-means++ clusters of the coordinates, k = %d", k)
  } else if (scheme == "bloo") {
    if (is.null(radius) || !is.finite(radius) || radius < 0) {
      stop("Buffered leave-one-out needs a buffer radius in metres.", call. = FALSE)
    }
    return(new_folds("bloo", n, seq_len(n), NULL, as.numeric(radius), seed,
                     sprintf("Buffered LOO, radius %.0f m", radius), NULL, NULL, xy))
  } else {
    if (is.null(pred_xy) || NROW(pred_xy) == 0L) {
      stop("kNNDM needs prediction locations (`pred_xy`).", call. = FALSE)
    }
    pred <- shift_origin(as_xy(pred_xy, "pred_xy"), origin)
    res <- with_seed(seed, knndm_assign(cxy, pred, k))
    fold <- res$fold
    W <- res$W
    note <- res$note
  }
  new_folds(scheme, k, as.integer(fold), size, radius, seed, note, W, blocks, xy)
}

new_folds <- function(scheme, k, fold, size, radius, seed, note, W, blocks, xy) {
  structure(list(scheme = scheme, k = as.integer(k), fold = as.integer(fold), size = size,
                 radius = radius, seed = seed, note = note, W = W, blocks = blocks, xy = xy),
            class = "sml_folds")
}

#' Fold sets from a fold vector
#'
#' Wraps an existing fold assignment (for example one read from a run manifest or from
#' the reference fixture) as an `sml_folds` object.
#'
#' @param fold Integer fold of every sample. With `zero_based = TRUE` the manifest convention is
#'   assumed (`0..k-1`, `-1` = never tested) and converted to `1..k`, `0` = never tested.
#' @param scheme Scheme name recorded with the folds.
#' @param xy Sample coordinates (required for `"bloo"`).
#' @param radius Buffer radius for `"bloo"`.
#' @param zero_based Whether `fold` uses the manifest's zero-based ids.
#' @return An `sml_folds` object.
#' @examples
#' as_folds(c(0, 1, 2, 0, 1, 2), "random", zero_based = TRUE)$fold
#' @export
as_folds <- function(fold, scheme = "custom", xy = NULL, radius = NULL, zero_based = FALSE) {
  fold <- as.integer(fold)
  if (zero_based) fold <- ifelse(fold < 0L, 0L, fold + 1L)
  if (identical(scheme, "bloo") && (is.null(xy) || is.null(radius))) {
    stop("Buffered LOO folds need the sample coordinates and the radius.", call. = FALSE)
  }
  k <- if (identical(scheme, "bloo")) length(fold) else length(unique(fold[fold > 0L]))
  new_folds(scheme, k, fold, NULL, radius, NA_integer_, "", NULL, NULL,
            if (is.null(xy)) NULL else as_xy(xy))
}

#' @export
print.sml_folds <- function(x, ...) {
  cat("<sml_folds> ", x$scheme, ", k = ", x$k, ", n = ", length(x$fold), "\n", sep = "")
  if (nzchar(x$note)) cat(x$note, "\n", sep = "")
  if (x$scheme != "bloo") print(table(fold = x$fold))
  invisible(x)
}

#' Training rows of one test fold
#'
#' @param folds An `sml_folds` object.
#' @param f Test fold id (for buffered LOO: the index of the tested sample).
#' @return Logical vector, `TRUE` for the rows used to train when fold `f` is tested.
#'   Rows of fold `f` itself are always `FALSE`.
#' @examples
#' f <- make_folds(reference_samples()[, c("x", "y")], "bloo", radius = 500)
#' sum(train_rows(f, 1))
#' @export
train_rows <- function(folds, f) {
  if (folds$scheme == "bloo") {
    xy <- shift_origin(folds$xy)
    d <- sqrt((xy[, 1L] - xy[f, 1L])^2 + (xy[, 2L] - xy[f, 2L])^2)
    return(d > folds$radius)
  }
  folds$fold != f
}

test_ids <- function(folds) sort(unique(folds$fold[folds$fold > 0L]))

# ── scheme helpers ───────────────────────────────────────────────────────────
random_kfold <- function(n, k) {
  fold <- integer(n)
  fold[sample.int(n)] <- (seq_len(n) - 1L) %% k + 1L
  fold
}

square_block_ids <- function(cxy, size) {
  list(col = floor(cxy[, 1L] / size), row = floor(cxy[, 2L] / size))
}

# Axial coordinates of pointy-top hexagons whose area equals size^2 (cube rounding).
hex_block_ids <- function(cxy, size) {
  s <- hex_side(size)
  q <- (sqrt(3) / 3 * cxy[, 1L] - cxy[, 2L] / 3) / s
  r <- (2 / 3 * cxy[, 2L]) / s
  x <- q
  z <- r
  y <- -x - z
  rx <- round(x)
  ry <- round(y)
  rz <- round(z)
  dx <- abs(rx - x)
  dy <- abs(ry - y)
  dz <- abs(rz - z)
  fx <- dx > dy & dx > dz
  fz <- !fx & !(dy > dz)
  rx <- ifelse(fx, -ry - rz, rx)
  rz <- ifelse(fz, -rx - ry, rz)
  list(col = rx, row = rz, side = s)
}

hex_side <- function(size) size / sqrt(1.5 * sqrt(3))

# Greedy balance: blocks shuffled, sorted by count (largest first, stable), each to the emptiest fold.
balance_blocks <- function(block, k) {
  counts <- tabulate(block)
  nb <- length(counts)
  ord <- sample.int(nb)
  ord <- ord[order(-counts[ord])]
  load <- numeric(k)
  assign <- integer(nb)
  for (b in ord) {
    f <- which.min(load)
    assign[b] <- f
    load[f] <- load[f] + counts[b]
  }
  assign[block]
}

# k-means++ seeding (Arthur & Vassilvitskii 2007) and Lloyd iterations; labels by first appearance.
kmeanspp <- function(cxy, k, max_iter = 300L) {
  n <- nrow(cxy)
  centres <- matrix(0, k, 2L)
  centres[1L, ] <- cxy[sample.int(n, 1L), ]
  d2 <- colSums((t(cxy) - centres[1L, ])^2)
  for (j in seq_len(k)[-1L]) {
    tot <- sum(d2)
    i <- if (tot > 0) sample.int(n, 1L, prob = d2 / tot) else sample.int(n, 1L)
    centres[j, ] <- cxy[i, ]
    d2 <- pmin(d2, colSums((t(cxy) - cxy[i, ])^2))
  }
  label <- rep(-1L, n)
  for (it in seq_len(max_iter)) {
    dist <- cross_dist(cxy, centres)
    new <- max.col(-dist, ties.method = "first")
    if (identical(new, label)) break
    label <- new
    for (j in seq_len(k)) {
      m <- label == j
      if (any(m)) centres[j, ] <- colMeans(cxy[m, , drop = FALSE])
    }
  }
  match(label, unique(label))
}

# One-sided two-sample Kolmogorov-Smirnov test (H1: F_x above F_y), asymptotic p-value.
ks_greater_p <- function(x, y) {
  x <- sort(x)
  y <- sort(y)
  allv <- c(x, y)
  fx <- findInterval(allv, x) / length(x)
  fy <- findInterval(allv, y) / length(y)
  dplus <- max(fx - fy)
  m <- length(x)
  n <- length(y)
  min(1, exp(-2 * m * n / (m + n) * dplus * dplus))
}

cv_nnd_kfold <- function(cxy, fold) {
  out <- rep(NA_real_, nrow(cxy))
  for (f in sort(unique(fold[fold > 0L]))) {
    test <- fold == f
    if (any(!test)) {
      out[test] <- nearest_distance(cxy[!test, , drop = FALSE], cxy[test, , drop = FALSE])
    }
  }
  out
}

knndm_assign <- function(cxy, pred, k, maxp = 0.5) {
  n <- nrow(cxy)
  gj <- nearest_other(cxy)
  gij <- nearest_distance(cxy, pred)
  if (ks_greater_p(gj, gij) >= 0.05) {
    fold <- random_kfold(n, k)
    return(list(fold = fold, W = wasserstein1(cv_nnd_kfold(cxy, fold), gij),
                note = "random k-fold returned: G_ij is not larger than G_j"))
  }
  tree <- stats::hclust(stats::dist(cxy), method = "ward.D2")
  grid <- unique(as.integer(round(exp(seq(log(k), log(max(k, n - 2L)), length.out = 100L)))))
  centre <- colMeans(cxy)
  pc <- svd(sweep(cxy, 2L, centre, "-"), nu = 0L, nv = 1L)$v[, 1L]
  if (pc[which.max(abs(pc))] < 0) pc <- -pc
  best_w <- Inf
  best_fold <- NULL
  best_q <- NA_integer_
  for (q in grid) {
    lab <- stats::cutree(tree, k = q)
    counts <- tabulate(lab, nbins = q)
    cent <- cbind(tapply(cxy[, 1L], lab, mean), tapply(cxy[, 2L], lab, mean))
    score <- drop(sweep(cent, 2L, centre, "-") %*% pc)
    ord <- order(score, method = "radix")
    clust_k <- rep(0L, q)
    nxt <- 1L
    for (j in ord) {
      if (counts[j] >= n / k && nxt <= k) {
        clust_k[j] <- nxt
        nxt <- nxt + 1L
      }
    }
    rest <- setdiff(seq_len(k), clust_k[clust_k > 0L])
    pos <- 0L
    for (j in ord) {
      if (clust_k[j] == 0L) {
        clust_k[j] <- if (length(rest)) {
          rest[pos %% length(rest) + 1L]
        } else {
          which.min(tabulate(clust_k[clust_k > 0L], nbins = k))
        }
        pos <- pos + 1L
      }
    }
    fold <- clust_k[lab]
    if (any(tabulate(fold, nbins = k) / n > maxp)) next
    W <- wasserstein1(cv_nnd_kfold(cxy, fold), gij)
    if (W < best_w - 1e-12) {
      best_w <- W
      best_fold <- fold
      best_q <- q
    }
  }
  if (is.null(best_fold)) {
    stop("kNNDM found no admissible fold assignment (a fold would hold more than half the samples).",
         call. = FALSE)
  }
  list(fold = best_fold, W = best_w,
       note = sprintf("kNNDM: %d Ward clusters merged into %d folds, W = %.1f m", best_q, k, best_w))
}
