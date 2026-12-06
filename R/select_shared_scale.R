#' Select one scale for the whole predictor stack
#'
#' [estimate_SoE_correlations()] gives every predictor its own scale of effect.
#' This function does the other thing: it scores a set of candidate scales with
#' **every predictor held at the same scale**, and returns the single scale that
#' scores best, together with the whole profile.
#'
#' Why you would want it. A scale of effect per predictor is an extra parameter
#' per predictor, estimated from the same points that fit the model. At survey
#' sample sizes those estimates are unstable, and a stack built on one shared
#' scale is cheap to select (one pass over the candidate scales, rather than one
#' pass per predictor) and hard to beat. Whether that holds for your data is an
#' empirical question, which is the point of having both functions: run them
#' both, build both stacks, and compare them under the same cross-validation.
#'
#' Two criteria are available.
#' \describe{
#'   \item{`"correlation"`}{The mean absolute correlation between the response
#'     and the predictors at that scale. No model is fitted, so it is fast, and
#'     it is the shared-scale analogue of [estimate_SoE_correlations()].}
#'   \item{`"cv_auc"`}{Cross-validated AUC of an L1-penalised logistic
#'     regression of a binary response on all predictors at that scale. This
#'     scores a scale by what it does to the model that will use it, rather than
#'     by a univariate association, and it is the criterion we would reach for
#'     first. Needs the `glmnet` package.}
#' }
#'
#' **Use spatial folds.** With `criterion = "cv_auc"` and `folds = NULL` the
#' folds are random, which flatters wide scales: smoothing makes neighbouring
#' cells alike, so a randomly held-out point tends to sit next to a training
#' point that is now nearly identical to it. Pass your own fold vector --
#' `blockCV::cv_spatial()` is one way to get one -- whenever the points are
#' spatially structured, which they almost always are.
#'
#' @param predictors SpatRaster. Predictor stack with named layers.
#' @param points_sf sf object with POINT geometry.
#' @param response_col Character. Column in `points_sf` holding the response.
#'   For `criterion = "cv_auc"` it must be binary (0/1), for example presences
#'   and background points stacked into one layer.
#' @param scales_m Numeric vector of candidate buffer radii (map units).
#' @param fun_by_pred Named character vector mapping predictors to aggregation
#'   functions (`"mean"` or `"sum"`). Must include all predictors.
#' @param criterion Character. `"correlation"` (default) or `"cv_auc"`.
#' @param method Character. Correlation method, used when
#'   `criterion = "correlation"`. Default `"spearman"`.
#' @param include_point Logical. Also score the native cell value (`"point"`).
#' @param folds Optional integer vector, one fold per row of `points_sf`, used
#'   when `criterion = "cv_auc"`. Supply spatially blocked folds if you have
#'   them. If `NULL`, `k` random folds are used and a message says so.
#' @param k Integer. Number of random folds when `folds` is `NULL`.
#' @param alpha,lambda Passed to `glmnet::glmnet()`. The defaults are an L1
#'   penalty (`alpha = 1`) at `lambda = 1 / n_train`.
#' @param seed Optional integer seed for the random folds.
#' @param quiet Logical. If FALSE, prints progress messages.
#'
#' @return An object of class `shared_scale`: a list with
#'   \describe{
#'     \item{`best_scale`}{The winning scale: a number, or `"point"`.}
#'     \item{`scores`}{data.frame of `scale`, `score` and `n_complete`.}
#'     \item{`per_predictor`}{Per-predictor correlations at each scale, for
#'       `criterion = "correlation"`; `NULL` otherwise.}
#'     \item{`criterion`, `call`}{What was scored, and how.}
#'   }
#'   Feed `best_scale` straight to [build_SoE_stack_fast()] to realise the
#'   stack at that one scale.
#'
#' @seealso [estimate_SoE_correlations()] for one scale per predictor.
#' @export
select_shared_scale <- function(
    predictors,
    points_sf,
    response_col,
    scales_m,
    fun_by_pred,
    criterion = c("correlation", "cv_auc"),
    method = "spearman",
    include_point = TRUE,
    folds = NULL,
    k = 5L,
    alpha = 1,
    lambda = NULL,
    seed = NULL,
    quiet = FALSE
) {

  criterion <- match.arg(criterion)

  # ---- validation (kept deliberately parallel to estimate_SoE_correlations) --
  if (!inherits(predictors, "SpatRaster")) {
    stop("predictors must be a terra SpatRaster.")
  }
  pred_names <- names(predictors)
  if (is.null(pred_names) || any(pred_names == "")) {
    stop("predictors must have named layers.")
  }
  if (!inherits(points_sf, "sf")) {
    stop("points_sf must be an sf object.")
  }
  if (!all(sf::st_geometry_type(points_sf) %in% c("POINT", "MULTIPOINT"))) {
    stop("points_sf must contain POINT geometries.")
  }
  if (!(response_col %in% names(points_sf))) {
    stop("response_col not found in points_sf.")
  }
  if (!is.numeric(scales_m) || length(scales_m) < 1) {
    stop("scales_m must be a numeric vector of length >= 1.")
  }
  if (any(!is.finite(scales_m)) || any(scales_m <= 0)) {
    stop("scales_m must contain finite, positive values.")
  }
  if (missing(fun_by_pred) || is.null(fun_by_pred) ||
      !is.character(fun_by_pred) || is.null(names(fun_by_pred))) {
    stop("You must supply 'fun_by_pred', a named character vector mapping ",
         "predictor names to aggregation functions.")
  }
  bad_funs <- setdiff(unique(fun_by_pred), c("mean", "sum"))
  if (length(bad_funs) > 0) {
    stop("Unsupported aggregation functions: ", paste(bad_funs, collapse = ", "))
  }
  missing_fun <- setdiff(pred_names, names(fun_by_pred))
  if (length(missing_fun) > 0) {
    stop("Missing aggregation functions for predictors: ",
         paste(missing_fun, collapse = ", "))
  }

  y_all <- points_sf[[response_col]]
  ok <- is.finite(y_all)
  if (sum(ok) < 3) {
    stop("Need at least 3 finite response values.")
  }
  pts <- points_sf[ok, , drop = FALSE]
  y   <- y_all[ok]
  if (!is.null(folds)) {
    if (length(folds) != length(y_all)) {
      stop("folds must have one entry per row of points_sf.")
    }
    folds <- folds[ok]
  }

  if (criterion == "cv_auc") {
    if (!requireNamespace("glmnet", quietly = TRUE)) {
      stop("criterion = \"cv_auc\" needs the glmnet package.")
    }
    if (!all(y %in% c(0, 1))) {
      stop("criterion = \"cv_auc\" needs a binary 0/1 response in '",
           response_col, "'. Stack presences (1) and background (0) into one ",
           "column, or use criterion = \"correlation\".")
    }
    if (length(unique(y)) < 2L) {
      stop("The response has only one class.")
    }
    if (is.null(folds)) {
      if (!quiet) {
        message("No folds supplied: using ", k, " random folds. Random folds ",
                "favour wide scales on spatially structured data; pass ",
                "spatially blocked folds if you can.")
      }
      if (!is.null(seed)) set.seed(seed)
      folds <- sample(rep_len(seq_len(k), length(y)))
    }
    folds <- as.integer(as.factor(folds))
  }

  pts_vect <- terra::vect(pts)

  # ---- predictor matrix at one scale ---------------------------------------
  extract_at <- function(scale) {
    if (identical(scale, "point")) {
      v <- terra::extract(predictors, pts_vect, ID = FALSE)
    } else {
      buf <- terra::vect(sf::st_buffer(pts, dist = scale))
      # one extract per aggregation rule, so "mean" and "sum" predictors can be
      # mixed in a single stack
      v <- as.data.frame(matrix(NA_real_, nrow = nrow(pts),
                                ncol = length(pred_names)))
      names(v) <- pred_names
      for (fn in unique(fun_by_pred[pred_names])) {
        who <- pred_names[fun_by_pred[pred_names] == fn]
        ex  <- terra::extract(predictors[[who]], buf, fun = fn, na.rm = TRUE,
                              ID = FALSE)
        v[, who] <- ex
      }
    }
    as.matrix(v[, pred_names, drop = FALSE])
  }

  score_correlation <- function(X) {
    rho <- vapply(seq_len(ncol(X)), function(j) {
      keep <- is.finite(X[, j]) & is.finite(y)
      if (sum(keep) < 3L || length(unique(X[keep, j])) < 2L) return(NA_real_)
      suppressWarnings(stats::cor(X[keep, j], y[keep], method = method))
    }, numeric(1))
    names(rho) <- colnames(X)
    list(score = mean(abs(rho), na.rm = TRUE), per_predictor = rho,
         n_complete = sum(stats::complete.cases(X)))
  }

  last_error <- NULL
  score_cv_auc <- function(X) {
    keep <- stats::complete.cases(X) & is.finite(y)
    Xk <- X[keep, , drop = FALSE]; yk <- y[keep]; fk <- folds[keep]
    a <- numeric(0)
    for (u in sort(unique(fk))) {
      tr <- fk != u; te <- fk == u
      if (sum(yk[tr] == 1) < 2L || length(unique(yk[te])) < 2L) next
      mu <- colMeans(Xk[tr, , drop = FALSE])
      sdv <- apply(Xk[tr, , drop = FALSE], 2, stats::sd)
      sdv[!is.finite(sdv) | sdv == 0] <- 1
      ztr <- scale(Xk[tr, , drop = FALSE], center = mu, scale = sdv)
      zte <- scale(Xk[te, , drop = FALSE], center = mu, scale = sdv)

      if (ncol(ztr) < 2L) {
        # glmnet needs two or more columns; with one predictor there is
        # nothing for a penalty to select between, so fit it unpenalised.
        d  <- data.frame(.y = yk[tr], v = as.numeric(ztr))
        # a good scale often separates the classes completely; the AUC is
        # computed from ranks, so the separation warning carries no information
        fit <- suppressWarnings(
          try(stats::glm(.y ~ v, data = d, family = stats::binomial()),
              silent = TRUE))
        if (inherits(fit, "try-error")) { last_error <<- fit; next }
        pr <- try(as.numeric(stats::predict(
          fit, newdata = data.frame(v = as.numeric(zte)), type = "link")),
          silent = TRUE)
      } else {
        lam <- if (is.null(lambda)) 1 / nrow(ztr) else lambda
        fit <- try(glmnet::glmnet(ztr, yk[tr], family = "binomial",
                                  alpha = alpha,
                                  lambda = lam * 10^seq(2, 0, length.out = 20),
                                  standardize = FALSE), silent = TRUE)
        if (inherits(fit, "try-error")) { last_error <<- fit; next }
        pr <- try(as.numeric(stats::predict(fit, newx = zte, s = lam,
                                            type = "link")), silent = TRUE)
      }
      if (inherits(pr, "try-error")) { last_error <<- pr; next }
      a <- c(a, auc_rank(yk[te], pr))
    }
    list(score = if (length(a)) mean(a, na.rm = TRUE) else NA_real_,
         per_predictor = NULL, n_complete = sum(keep))
  }

  scorer <- if (criterion == "correlation") score_correlation else score_cv_auc

  cand <- as.list(sort(unique(scales_m)))
  if (isTRUE(include_point)) cand <- c(list("point"), cand)

  rows <- list(); per_pred <- list()
  for (sc in cand) {
    if (!quiet) message("Scale: ", if (identical(sc, "point")) "point" else sc)
    res <- scorer(extract_at(sc))
    rows[[length(rows) + 1L]] <- data.frame(
      scale = if (identical(sc, "point")) "point" else as.character(sc),
      score = res$score, n_complete = res$n_complete,
      stringsAsFactors = FALSE
    )
    if (!is.null(res$per_predictor)) {
      per_pred[[length(per_pred) + 1L]] <- data.frame(
        scale = if (identical(sc, "point")) "point" else as.character(sc),
        predictor = names(res$per_predictor),
        correlation = as.numeric(res$per_predictor),
        stringsAsFactors = FALSE
      )
    }
  }

  scores <- do.call(rbind, rows)
  if (all(is.na(scores$score))) {
    stop("No candidate scale could be scored. ",
         if (!is.null(last_error))
           paste0("The last model fit failed with: ",
                  conditionMessage(attr(last_error, "condition"))) else
           "Check the response and the predictor extraction.")
  }
  best <- scores$scale[which.max(scores$score)]
  best_scale <- if (identical(best, "point")) "point" else as.numeric(best)

  out <- list(
    best_scale    = best_scale,
    scores        = scores,
    per_predictor = if (length(per_pred)) do.call(rbind, per_pred) else NULL,
    criterion     = criterion,
    call          = match.call()
  )
  class(out) <- "shared_scale"
  out
}

#' @export
print.shared_scale <- function(x, ...) {
  cat("Shared scale of effect\n")
  cat("  criterion : ", x$criterion, "\n", sep = "")
  cat("  candidates: ", nrow(x$scores), "\n", sep = "")
  cat("  best scale: ", if (is.character(x$best_scale)) x$best_scale else
    paste0(x$best_scale, " m"), "\n", sep = "")
  s <- x$scores[order(-x$scores$score), , drop = FALSE]
  n <- min(5L, nrow(s))
  cat("  top ", n, ":\n", sep = "")
  print(utils::head(s, n), row.names = FALSE)
  invisible(x)
}

#' Area under the ROC curve, from ranks
#'
#' @param obs Numeric 0/1 vector of observed classes.
#' @param pred Numeric vector of predictions, any monotone scale.
#' @return The AUC, or `NA_real_` if one class is missing.
#' @keywords internal
auc_rank <- function(obs, pred) {
  ok <- is.finite(pred) & is.finite(obs)
  obs <- obs[ok]; pred <- pred[ok]
  np <- sum(obs == 1); nn <- sum(obs == 0)
  if (np == 0L || nn == 0L) return(NA_real_)
  r <- rank(pred)
  (sum(r[obs == 1]) - np * (np + 1) / 2) / (np * nn)
}
