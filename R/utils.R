# SPDX-License-Identifier: GPL-2.0-or-later
# Internal helpers: input checks, distances, nearest neighbours, seeded random draws.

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
  if (looks_geographic(xy)) {
    warning(structure(class = c("sml_geographic_warning", "warning", "condition"), list(
      message = paste0("`", what, "` looks like longitude and latitude in degrees; distances, ",
                       "block sizes and bandwidths are taken in coordinate units, so project to ",
                       "a metric CRS first."),
      call = NULL)))
  }
  unname(xy)
}

# Degrees: every x within +-180, every y within +-90 and an extent of at most 30 units on both axes
# (a regional study in lon/lat). Projected coordinates in metres almost never fit this box.
looks_geographic <- function(xy) {
  if (nrow(xy) < 2L) return(FALSE)
  rx <- range(xy[, 1L])
  ry <- range(xy[, 2L])
  max(abs(rx)) <= 180 && max(abs(ry)) <= 90 && diff(rx) <= 30 && diff(ry) <= 30 &&
    (diff(rx) > 0 || diff(ry) > 0)
}

# Evaluate `expr` and let at most one coordinate-unit warning through (functions that check the
# same coordinates several times, such as cross_validate(), warn once).
geographic_once <- function(expr) {
  seen <- FALSE
  withCallingHandlers(expr, sml_geographic_warning = function(w) {
    if (seen) invokeRestart("muffleWarning")
    seen <<- TRUE
  })
}

# The fold vector must have one entry per sample of the data it is used with.
check_folds <- function(folds, n) {
  if (!inherits(folds, "sml_folds")) {
    stop("`folds` must be an `sml_folds` object (see make_folds() and as_folds()).", call. = FALSE)
  }
  if (length(folds$fold) != n) {
    stop("The fold set has ", length(folds$fold), " entries but the data have ", n,
         " rows; build the folds from the same samples.", call. = FALSE)
  }
  invisible(folds)
}

# Response: numeric, one value per row of the design matrix, no missing values.
check_response <- function(y, n) {
  y <- as.numeric(y)
  if (length(y) != n) {
    stop("`y` has ", length(y), " values but the covariates have ", n, " rows.", call. = FALSE)
  }
  bad <- which(!is.finite(y))
  if (length(bad)) {
    stop("`y` has ", length(bad), " missing or non-finite value", if (length(bad) > 1L) "s",
         " (first at row ", bad[1L], "); remove these rows before fitting.", call. = FALSE)
  }
  y
}

# Covariates of a fit: no missing values (prediction keeps its own NA handling).
check_covariates <- function(A) {
  bad <- which(!stats::complete.cases(A))
  if (length(bad)) {
    stop("`X` has ", length(bad), " row", if (length(bad) > 1L) "s", " with missing values ",
         "(first at row ", bad[1L], "); remove these rows before fitting.", call. = FALSE)
  }
  invisible(A)
}

# Columns of `newdata` used by a fitted model, selected by name.
newdata_columns <- function(newdata, names) {
  X <- as.matrix(newdata)
  if (is.null(names)) return(X)
  miss <- setdiff(names, colnames(X))
  if (length(miss)) {
    stop("`newdata` lacks the covariate", if (length(miss) > 1L) "s", " used in the fit: ",
         paste(miss, collapse = ", "), ".", call. = FALSE)
  }
  X[, names, drop = FALSE]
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
