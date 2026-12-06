test_that("select_shared_scale finds the scale the response was built at", {
  set.seed(42)
  r <- terra::rast(nrows = 150, ncols = 150, xmin = 0, xmax = 1500,
                   ymin = 0, ymax = 1500, crs = "EPSG:32636")
  terra::values(r) <- stats::runif(terra::ncell(r))
  names(r) <- "x"
  # a second predictor that is pure noise
  r2 <- r; terra::values(r2) <- stats::runif(terra::ncell(r2))
  names(r2) <- "noise"
  st <- c(r, r2)

  # response generated from the 100 m smoothed surface
  smooth100 <- build_SoE_stack_fast(r, 100, fun_by_pred = c(x = "mean"),
                                    quiet = TRUE)
  pts <- sf::st_as_sf(
    data.frame(x = stats::runif(80, 200, 1300), y = stats::runif(80, 200, 1300)),
    coords = c("x", "y"), crs = 32636
  )
  pts$y_resp <- terra::extract(smooth100, terra::vect(pts), ID = FALSE)[, 1]

  res <- select_shared_scale(
    st, pts, "y_resp", scales_m = c(20, 50, 100, 200),
    fun_by_pred = c(x = "mean", noise = "mean"),
    criterion = "correlation", include_point = TRUE, quiet = TRUE
  )

  expect_s3_class(res, "shared_scale")
  expect_true(res$best_scale %in% c(50, 100, 200))
  expect_equal(nrow(res$scores), 5L)
  expect_true(all(c("scale", "score", "n_complete") %in% names(res$scores)))
  # the noise predictor should score near zero at every scale
  nz <- res$per_predictor[res$per_predictor$predictor == "noise", ]
  expect_lt(max(abs(nz$correlation), na.rm = TRUE), 0.45)
})

test_that("cv_auc needs a binary response and accepts supplied folds", {
  skip_if_not_installed("glmnet")
  set.seed(7)
  r <- terra::rast(nrows = 100, ncols = 100, xmin = 0, xmax = 1000,
                   ymin = 0, ymax = 1000, crs = "EPSG:32636")
  terra::values(r) <- stats::runif(terra::ncell(r))
  names(r) <- "x"

  pts <- sf::st_as_sf(
    data.frame(x = stats::runif(60, 150, 850), y = stats::runif(60, 150, 850)),
    coords = c("x", "y"), crs = 32636
  )
  v <- terra::extract(r, terra::vect(pts), ID = FALSE)[, 1]
  pts$pa <- as.integer(v > stats::median(v))
  pts$cont <- v

  expect_error(
    select_shared_scale(r, pts, "cont", c(50, 100), fun_by_pred = c(x = "mean"),
                        criterion = "cv_auc", quiet = TRUE),
    "binary"
  )

  # one predictor: glmnet needs two columns, so this takes the unpenalised path
  res1 <- select_shared_scale(
    r, pts, "pa", scales_m = c(50, 100), fun_by_pred = c(x = "mean"),
    criterion = "cv_auc", folds = rep_len(1:4, nrow(pts)),
    include_point = TRUE, quiet = TRUE
  )
  expect_s3_class(res1, "shared_scale")
  expect_true(all(res1$scores$score >= 0 & res1$scores$score <= 1, na.rm = TRUE))
  expect_null(res1$per_predictor)
  # the response is the native cell value thresholded, so "point" should win
  expect_equal(res1$best_scale, "point")

  # two predictors: the penalised path
  r2 <- r; terra::values(r2) <- stats::runif(terra::ncell(r2))
  names(r2) <- "noise"
  res2 <- select_shared_scale(
    c(r, r2), pts, "pa", scales_m = c(50, 100),
    fun_by_pred = c(x = "mean", noise = "mean"),
    criterion = "cv_auc", folds = rep_len(1:4, nrow(pts)),
    include_point = TRUE, quiet = TRUE
  )
  expect_true(all(res2$scores$score >= 0 & res2$scores$score <= 1, na.rm = TRUE))
  expect_equal(nrow(res2$scores), 3L)
})

test_that("auc_rank matches a hand-worked case", {
  expect_equal(auc_rank(c(1, 1, 0, 0), c(4, 3, 2, 1)), 1)
  # ranks 1,2,3,4: the only concordant pair is (3 > 2)
  expect_equal(auc_rank(c(1, 0, 1, 0), c(1, 2, 3, 4)), 0.25)
  expect_true(is.na(auc_rank(c(1, 1), c(1, 2))))
})
