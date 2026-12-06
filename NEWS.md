# ScalePredSDM 0.2.0

## Focal windows are circular

`build_SoE_stack_fast()` now aggregates over a **disc** by default
(`window = "circle"`), matching the circular `sf::st_buffer()` geometry that
`estimate_SoE_correlations()` uses to choose a scale.

Before this release the selector measured a scale over a circle of radius r
while the builder realised it as a square window of side 2r. The square covers
4/pi -- about 27% -- more area than the circle and reaches r * sqrt(2) into the
corners, so a scale chosen on one geometry was applied on another. Stacks built
with 0.1.0 are smoothed more than their nominal scale implies; rebuild them.
The old behaviour is still reachable with `window = "square"`.

## Breaking: `scale_type` now defaults to "radius"

`estimate_SoE_correlations()` and `select_shared_scale()` report scales as
buffer **radii**. `build_SoE_stack_fast()` used to interpret them as diameters
by default, halving every scale piped from a selector into the builder. The
default is now `"radius"`, so the two agree; pass `scale_type = "diameter"` for
the old reading.

## One scale for the whole stack

* New `select_shared_scale()` scores candidate scales with every predictor held
  at the same scale and returns the best one, by mean absolute correlation
  (`criterion = "correlation"`) or by cross-validated AUC of an L1-penalised
  logistic regression (`criterion = "cv_auc"`, needs `glmnet`). It accepts a
  user-supplied fold vector, so spatially blocked folds can be passed in.
* `build_SoE_stack_fast()` accepts a single scale instead of a table, applying
  it to every predictor, so a shared scale can be realised in one call.

Having both selectors is the point: a scale per predictor is an extra parameter
per predictor estimated from the same points that fit the model, and whether it
earns its keep against one shared scale is a question to settle on your own data
under the same cross-validation.

## Other

* `circular_weights()` (internal) builds the disc weight matrix.
* Added a test suite covering the disc geometry, the selector agreement and the
  shared-scale search.
* Added `inst/CITATION` and `CITATION.cff`.

# ScalePredSDM 0.1.0

* First release: `estimate_SoE_correlations()` and `build_SoE_stack_fast()`.
