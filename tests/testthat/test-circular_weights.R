test_that("circular_weights keeps the cells a buffer would keep", {
  r <- terra::rast(nrows = 41, ncols = 41, xmin = 0, xmax = 410,
                   ymin = 0, ymax = 410, crs = "EPSG:32636")
  terra::values(r) <- 1

  w <- circular_weights(r, radius_m = 50)

  expect_equal(nrow(w), ncol(w))
  expect_true(nrow(w) %% 2 == 1)
  # a disc of radius 50 m on 10 m cells: centres within 50 m of the centre
  expect_equal(nrow(w), 11L)
  expect_equal(sum(!is.na(w)), 81L)
  # the matrix is symmetric and the centre is always in
  expect_equal(w, t(w))
  expect_equal(w[6, 6], 1)
  # the corners are out: 50 * sqrt(2) = 70.7 m away
  expect_true(is.na(w[1, 1]))
  # and the area is close to pi r^2 / cell area
  expect_lt(abs(sum(!is.na(w)) - pi * 50^2 / 100), 15)
})

test_that("circular_weights refuses impossible windows", {
  r <- terra::rast(nrows = 10, ncols = 10, xmin = 0, xmax = 100,
                   ymin = 0, ymax = 100, crs = "EPSG:32636")
  terra::values(r) <- 1
  expect_error(circular_weights(r, 5), "smaller than one cell")
  expect_error(circular_weights(r, -1), "positive")
})
