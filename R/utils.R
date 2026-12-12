# SPDX-License-Identifier: GPL-2.0-or-later
# Internal helpers: coordinate checks, distances, nearest neighbours, seeded random draws.

as_xy <- function(xy, what = "xy") {
  if (inherits(xy, c("sf", "sfc"))) {
    if (!requireNamespace("sf", quietly = TRUE)) stop("Reading sf points needs the sf package.", call. = FALSE)
    xy <- sf::st_coordinates(xy)[, 1:2, drop = FALSE]
  }
  if (is.data.frame(xy)) xy <- as.matrix(xy)
  if (is.null(dim(xy)) && length(xy) == 2L) xy <- matrix(xy, nrow = 1L)
  if (!is.matrix(xy) || ncol(xy) != 2L) {
    stop("`", what, "` must be a two-column matrix or data frame of projected coordinates.",
         call. = FALSE)
  }
  storage.mode(xy) <- "double"
  if (anyNA(xy)) stop("`", what, "` contains missing coordinates.", call. = FALSE)
  unname(xy)
}

shift_origin <- function(xy, origin = NULL) {
  if (is.null(origin)) origin <- c(min(xy[, 1L]), min(xy[, 2L]))
  sweep(xy, 2L, origin, "-")
}

# Euclidean distances between the rows of a (m x p) and b (n x p): an m x n matrix.
cross_dist <- function(a, b) {
  d2 <- matrix(0, nrow(a), nrow(b))
  for (j in seq_len(ncol(a))) {
    diff <- outer(a[, j], b[, j], "-")
    d2 <- d2 + diff * diff
  }
  sqrt(d2)
}

# Distance from every row of `query` to its nearest row of `ref` (exact, chunked).
nearest_distance <- function(ref, query, chunk = NULL) {
  ref <- as.matrix(ref)
  query <- as.matrix(query)
  m <- nrow(query)
  out <- numeric(m)
  if (m == 0L) return(out)
  if (is.null(chunk)) chunk <- max(1L, as.integer(4e6 %/% max(nrow(ref), 1L)))
  starts <- seq.int(1L, m, by = chunk)
  for (s in starts) {
    e <- min(m, s + chunk - 1L)
    d <- cross_dist(query[s:e, , drop = FALSE], ref)
    out[s:e] <- apply(d, 1L, min)
  }
  out
}

# Distance from each row to its nearest other row.
nearest_other <- function(xy) {
  n <- nrow(xy)
  if (n < 2L) return(rep(NA_real_, n))
  d <- cross_dist(xy, xy)
  diag(d) <- Inf
  apply(d, 1L, min)
}

# Evaluate `expr` with the given seed and restore the caller's random number stream.
with_seed <- function(seed, expr) {
  had <- exists(".Random.seed", envir = globalenv(), inherits = FALSE)
  if (had) old <- get(".Random.seed", envir = globalenv(), inherits = FALSE)
  on.exit({
    if (had) {
      assign(".Random.seed", old, envir = globalenv())
    } else if (exists(".Random.seed", envir = globalenv(), inherits = FALSE)) {
      rm(".Random.seed", envir = globalenv())
    }
  })
  set.seed(seed)
  expr
}

check_count <- function(x, what, lower = 1L) {
  if (length(x) != 1L || !is.finite(x) || x < lower || x != round(x)) {
    stop("`", what, "` must be a whole number of at least ", lower, ".", call. = FALSE)
  }
  as.integer(x)
}
