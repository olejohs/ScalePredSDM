# ScalePredSDM

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.24973251.svg)](https://doi.org/10.5281/zenodo.24973251)

Generate, evaluate and assemble **scale-of-effect** predictors for fine-scale
species distribution models.

Environmental predictors rarely act on a species at the resolution they happen
to be mapped at. A fish may respond to the rugosity of the metre of reef it is
sitting on, or to how much reef there is within fifty metres of it, and those
are different layers built from the same raster. ScalePredSDM chooses the
neighbourhood each predictor is summarised over, then builds the stack at that
choice, so the scale is a stated and testable part of the model rather than an
accident of the data source.

## What it does

| | |
|---|---|
| `estimate_SoE_correlations()` | One scale per predictor, chosen by the strength of its association with the response across candidate buffer radii. |
| `select_shared_scale()` | **One scale for the whole stack**, chosen by mean absolute correlation or by cross-validated AUC of an L1-penalised logistic model. |
| `build_SoE_stack_fast()` | Realises either choice on the raster with `terra::focal()`, over a **circular** window by default. |

Having both selectors is deliberate. A scale per predictor is an extra
parameter per predictor, estimated from the same points that fit the model, and
at survey sample sizes those estimates are noisy. One shared scale is cheaper
to select and often harder to beat. Which wins on your data is an empirical
question -- build both stacks and compare them under the same cross-validation.

## Installation

```r
# install.packages("remotes")
remotes::install_github("olejohs/ScalePredSDM")
```

## Usage

```r
library(ScalePredSDM)

fun_by_pred <- c(depth = "mean", slope = "mean", reef = "sum")
scales_m    <- c(5, 10, 25, 50, 100, 200)

# (a) one scale per predictor
soe <- estimate_SoE_correlations(
  predictors   = preds,          # SpatRaster, named layers
  points_sf    = surveys,        # sf POINTs
  response_col = "abundance",
  scales_m     = scales_m,
  fun_by_pred  = fun_by_pred
)
stack_soe <- build_SoE_stack_fast(preds, soe$SoE_table, fun_by_pred = fun_by_pred)

# (b) one scale for the whole stack, scored the way the model will be scored
shared <- select_shared_scale(
  predictors   = preds,
  points_sf    = pa_points,      # presences (1) and background (0)
  response_col = "pa",
  scales_m     = scales_m,
  fun_by_pred  = fun_by_pred,
  criterion    = "cv_auc",
  folds        = blocked_folds   # pass spatial folds -- see below
)
shared$best_scale
stack_shared <- build_SoE_stack_fast(preds, shared$best_scale,
                                     fun_by_pred = fun_by_pred)
```

### Use spatially blocked folds

With `criterion = "cv_auc"` and no `folds`, the folds are random, and random
folds flatter wide scales: smoothing makes neighbouring cells alike, so a
randomly held-out point tends to sit beside a training point that is now nearly
a copy of it. Pass your own fold vector -- `blockCV::cv_spatial()` is one way
to get one -- whenever the points are spatially structured.

### Scales are radii, and windows are circular

Both selectors measure a scale over a circular `sf::st_buffer()`, and since
0.2.0 `build_SoE_stack_fast()` realises it over a disc of the same radius.
Before 0.2.0 the builder used a square window of side 2r, which covers 4/pi --
about 27 per cent -- more area, and read incoming scales as diameters by
default. Stacks built with 0.1.0 are smoothed more than their nominal scale
implies; rebuild them. `window = "square"` and `scale_type = "diameter"`
recover the old behaviour. See `NEWS.md`.

## Citation

```r
citation("ScalePredSDM")
```

The package is the software behind a benchmark of these two selection
strategies under positional error in fine-scale reef-fish SDMs. The data and
code for that benchmark, including a script that reproduces its results, are
archived at <https://doi.org/10.5281/zenodo.24972328>.

## License

MIT. See `LICENSE`.
