#' Circular focal weight matrix
#'
#' Builds the weight matrix that `terra::focal()` needs in order to aggregate
#' over a **disc** of a given radius, rather than over a square window.
#'
#' A cell is included when its centre lies within `radius_m` of the centre of
#' the window. That is the same rule `terra::extract()` applies to the circular
#' polygons produced by `sf::st_buffer()`, so a scale chosen with
#' [estimate_SoE_correlations()] or [select_shared_scale()] is realised on the
#' raster over exactly the geometry it was chosen on.
#'
#' One caveat: a focal window is centred on the **cell**, while a buffer is
#' centred on the **point**. The two sets of cells are identical only where the
#' point falls on a cell centre; otherwise they differ by the sub-cell offset,
#' which is the ordinary discretisation of any raster predictor and is small
#' relative to the scales these windows are used at.
#'
#' Included cells get weight 1 and excluded cells get `NA`, which `terra::focal()`
#' drops from the window. With `fun = "mean"` the result is the mean over the
#' disc and with `fun = "sum"` it is the sum over the disc.
#'
#' @param r A SpatRaster whose resolution sets the cell size.
#' @param radius_m Numeric. Disc radius in map units (typically metres).
#'
#' @return A square numeric matrix of 1s and `NA`s with an odd number of rows.
#' @keywords internal
circular_weights <- function(r, radius_m) {

  if (!inherits(r, "SpatRaster")) {
    stop("r must be a terra SpatRaster.")
  }
  if (!is.numeric(radius_m) || length(radius_m) != 1L ||
      !is.finite(radius_m) || radius_m <= 0) {
    stop("radius_m must be a single positive finite number.")
  }

  res_m <- terra::res(r)
  if (!isTRUE(all.equal(res_m[1], res_m[2]))) {
    stop("Circular focal windows need square cells; this raster is ",
         signif(res_m[1], 4), " x ", signif(res_m[2], 4), ". ",
         "Resample, or use window = \"square\".")
  }
  res_m <- res_m[1]

  k <- floor(radius_m / res_m)
  if (k < 1) {
    stop("Radius (", radius_m, " m) is smaller than one cell (",
         round(res_m, 2), " m), so the disc contains only the focal cell. ",
         "Treat this scale as 'point'.")
  }

  off <- (-k:k) * res_m
  d   <- sqrt(outer(off^2, off^2, "+"))

  w <- matrix(NA_real_, nrow = 2L * k + 1L, ncol = 2L * k + 1L)
  w[d <= radius_m] <- 1
  w
}
