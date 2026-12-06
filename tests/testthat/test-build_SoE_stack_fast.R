test_that("a circular focal mean equals the buffer mean it was chosen on", {
  skip_if_not_installed("sf")

  set.seed(1)
  r <- terra::rast(nrows = 120, ncols = 120, xmin = 0, xmax = 1200,
                   ymin = 0, ymax = 1200, crs = "EPSG:32636")
  terra::values(r) <- stats::runif(terra::ncell(r))
  names(r) <- "x"

  # the focal disc is centred on the cell, the buffer on the point, so they
  # can only agree where the point sits at a cell centre: res is 10 m and
  # xmin is 0, so centres are at 5, 15, 25, ...
  pts <- sf::st_as_sf(
    data.frame(x = c(405, 605, 805), y = c(405, 655, 505), y_resp = c(1, 0, 1)),
    coords = c("x", "y"), crs = 32636
  )

  radius <- 72

  # (a) what a selector measures: the mean inside a circular buffer
  buf <- terra::vect(sf::st_buffer(pts, dist = radius))
  by_buffer <- terra::extract(r, buf, fun = "mean", na.rm = TRUE, ID = FALSE)[, 1]

  # (b) what the builder realises
  st <- build_SoE_stack_fast(
    r, SoE_table = radius, scale_type = "radius", window = "circle",
    fun_by_pred = c(x = "mean"), quiet = TRUE
  )
  by_focal <- terra::extract(st, terra::vect(pts), ID = FALSE)[, 1]

  expect_equal(by_focal, by_buffer, tolerance = 1e-8)
})

test_that("the square window is the thing that did not match", {
  set.seed(2)
  r <- terra::rast(nrows = 120, ncols = 120, xmin = 0, xmax = 1200,
                   ymin = 0, ymax = 1200, crs = "EPSG:32636")
  terra::values(r) <- stats::runif(terra::ncell(r))
  names(r) <- "x"

  circ <- build_SoE_stack_fast(r, 70, window = "circle",
                               fun_by_pred = c(x = "mean"), quiet = TRUE)
  sq   <- build_SoE_stack_fast(r, 70, window = "square",
                               fun_by_pred = c(x = "mean"), quiet = TRUE)
  expect_false(isTRUE(all.equal(terra::values(circ), terra::values(sq))))
})

test_that("a single scale is applied to every predictor", {
  r <- terra::rast(nrows = 60, ncols = 60, xmin = 0, xmax = 600,
                   ymin = 0, ymax = 600, crs = "EPSG:32636")
  terra::values(r) <- seq_len(terra::ncell(r))
  s <- c(r, r * 2)
  names(s) <- c("a", "b")

  out <- build_SoE_stack_fast(s, 50, fun_by_pred = c(a = "mean", b = "mean"),
                              quiet = TRUE)
  expect_equal(names(out), c("a", "b"))
  expect_equal(terra::nlyr(out), 2L)
})
