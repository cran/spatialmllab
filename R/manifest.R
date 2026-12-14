# SPDX-License-Identifier: GPL-2.0-or-later
# Reading a JSON run manifest (schema 1) and its .table.npz.

#' SHA-256 of a sample table
#'
#' The hash a run manifest records for a sample table: SHA-256 of the little-endian float64 bytes
#' of `X` (row-major), `y` and `xy` (row-major), concatenated. Needs R 4.5.0 or later
#' (`tools::sha256sum()`).
#'
#' @param X Covariate matrix as stored in the sample table (categorical columns as codes).
#' @param y Response.
#' @param xy Coordinates.
#' @return Hexadecimal string.
#' @examples
#' if (getRversion() >= "4.5.0") {
#'   s <- reference_samples()
#'   table_sha256(s[, paste0("c", 1:5)], s$target, s[, c("x", "y")])
#' }
#' @export
table_sha256 <- function(X, y, xy) {
  if (getRversion() < "4.5.0") stop("table_sha256() needs R 4.5.0 or later.", call. = FALSE)
  rows <- function(m) as.numeric(t(as.matrix(m)))
  bytes <- writeBin(c(rows(X), as.numeric(y), rows(xy)), raw(), size = 8L, endian = "little")
  unname(tools::sha256sum(bytes = bytes))
}

#' Read a NumPy .npy or .npz file
#'
#' A minimal reader for arrays written with `numpy.savez` (uncompressed):
#' little-endian `float64`, `float32`, `int64`, `int32` and `bool`, C or Fortran order, up to
#' two dimensions.
#'
#' @param path Path of a `.npz` or `.npy` file.
#' @return For `.npz` a named list of arrays; for `.npy` one vector or matrix.
#' @examples
#' p <- system.file("extdata", "manifest", "reference_run.table.npz", package = "spatialmllab")
#' str(read_npz(p))
#' @export
read_npz <- function(path) {
  if (grepl("\\.npy$", path, ignore.case = TRUE)) return(read_npy(path))
  dir <- tempfile("npz")
  dir.create(dir)
  on.exit(unlink(dir, recursive = TRUE), add = TRUE)
  files <- utils::unzip(path, exdir = dir)
  out <- lapply(files, read_npy)
  stats::setNames(out, sub("\\.npy$", "", basename(files)))
}

read_npy <- function(path) {
  con <- file(path, "rb")
  on.exit(close(con), add = TRUE)
  magic <- readBin(con, "raw", 6L)
  if (!identical(magic, as.raw(c(0x93, 0x4e, 0x55, 0x4d, 0x50, 0x59)))) {
    stop("Not a .npy file: ", path, call. = FALSE)
  }
  ver <- as.integer(readBin(con, "raw", 2L))
  hlen <- if (ver[1L] == 1L) readBin(con, "integer", 1L, size = 2L, signed = FALSE, endian = "little") else
    readBin(con, "integer", 1L, size = 4L, endian = "little")
  header <- rawToChar(readBin(con, "raw", hlen))
  descr <- sub(".*'descr': *'([^']+)'.*", "\\1", header)
  fortran <- grepl("'fortran_order': *True", header)
  shape_txt <- sub(".*'shape': *\\(([^)]*)\\).*", "\\1", header)
  shape <- as.integer(strsplit(gsub(" ", "", shape_txt), ",")[[1L]])
  shape <- shape[!is.na(shape)]
  count <- if (length(shape)) prod(shape) else 1L
  endian <- if (substr(descr, 1L, 1L) == ">") "big" else "little"
  type <- substr(descr, 2L, nchar(descr))
  values <- switch(type,
    f8 = readBin(con, "double", count, size = 8L, endian = endian),
    f4 = readBin(con, "double", count, size = 4L, endian = endian),
    i8 = readBin(con, "integer", count, size = 8L, endian = endian),
    i4 = readBin(con, "integer", count, size = 4L, endian = endian),
    b1 = as.logical(readBin(con, "integer", count, size = 1L)),
    "?" = as.logical(readBin(con, "integer", count, size = 1L)),
    stop("Unsupported .npy dtype '", descr, "'.", call. = FALSE))
  if (length(shape) == 2L) {
    values <- if (fortran) matrix(values, shape[1L], shape[2L]) else
      matrix(values, shape[1L], shape[2L], byrow = TRUE)
  } else if (length(shape) > 2L) {
    stop("Arrays with more than two dimensions are not supported.", call. = FALSE)
  }
  values
}

#' Read a run manifest
#'
#' Reads a JSON run manifest (schema 1) and, when present, the
#' sample table stored beside it (`<name>.table.npz`). The table hash is checked against the
#' manifest (R 4.5.0 or later) and every fold set is converted to an `sml_folds` object, so a
#' study can be re-run in R with the same validation designs. Needs the jsonlite package.
#'
#' The `software` block records the versions of the writing application; its keys are free-form
#' and kept as read, so schema 1 manifests written with other or older key names are accepted.
#'
#' @param path Path of the manifest `.json`.
#' @param table Whether to read the sample table.
#' @return A list of class `sml_manifest` with the parsed manifest (`data`), `folds` (named
#'   list of `sml_folds`), `table` (data frame with `fid`, `x`, `y`, `target` and the
#'   covariates, or `NULL`), `cat` (named level counts) and `hash_ok`.
#' @examples
#' if (requireNamespace("jsonlite", quietly = TRUE)) {
#'   p <- system.file("extdata", "manifest", "reference_run.json", package = "spatialmllab")
#'   m <- read_manifest(p)
#'   names(m$folds)
#' }
#' @export
read_manifest <- function(path, table = TRUE) {
  if (!requireNamespace("jsonlite", quietly = TRUE)) {
    stop("read_manifest() needs the jsonlite package.", call. = FALSE)
  }
  d <- jsonlite::fromJSON(path, simplifyVector = TRUE, simplifyDataFrame = FALSE,
                          simplifyMatrix = FALSE)
  if (!identical(as.integer(d$schema), 1L)) {
    stop("Unsupported manifest schema ", format(d$schema), " (expected 1).", call. = FALSE)
  }
  tab <- NULL
  hash_ok <- NA
  names_ <- unlist(d$table$names)
  cat <- vapply(unlist(d$table$categorical), function(c) length(d$table$cat_levels[[c]]), integer(1))
  if (table && !is.null(d$table$file)) {
    npz <- file.path(dirname(path), d$table$file)
    if (!file.exists(npz)) stop("The sample table file of the manifest is missing.", call. = FALSE)
    z <- read_npz(npz)
    X <- if (is.matrix(z$X)) z$X else matrix(z$X, ncol = length(names_))
    xy <- z$xy
    if (getRversion() >= "4.5.0") hash_ok <- identical(table_sha256(X, z$y, xy), d$table$sha256)
    colnames(X) <- names_
    tab <- data.frame(fid = z$fids, x = xy[, 1L], y = xy[, 2L], target = z$y, X, check.names = FALSE)
  }
  xy_tab <- if (is.null(tab)) NULL else as.matrix(tab[, c("x", "y")])
  folds <- lapply(d$foldsets, function(fs) {
    out <- as_folds(unlist(fs$fold), fs$scheme, xy = xy_tab, radius = fs$radius, zero_based = TRUE)
    out$size <- fs$size
    out$seed <- fs$seed
    out$note <- if (is.null(fs$note)) "" else fs$note
    out$W <- fs$W
    out
  })
  structure(list(data = d, folds = folds, table = tab, cat = cat, hash_ok = hash_ok),
            class = "sml_manifest")
}

#' @export
print.sml_manifest <- function(x, ...) {
  cat(sprintf("<sml_manifest> schema %s, %s task, n = %s, %d fold sets, %d CV results\n",
              x$data$schema, x$data$table$task, x$data$table$n, length(x$folds), length(x$data$cv)))
  if (!is.na(x$hash_ok)) cat("table hash ", if (x$hash_ok) "matches" else "DIFFERS", "\n", sep = "")
  invisible(x)
}
