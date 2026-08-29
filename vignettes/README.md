# Vignette for `combss`

The package vignette in [`combss.Rmd`](combss.Rmd) demonstrates:

- exact fixed-`k` selection for Gaussian, binomial, and multinomial models;
- the distinction between `lambda_selection` and `lambda_refit`;
- final ridge or explicitly unpenalised selected-support fitting;
- prediction from stored model state without retraining; and
- leakage-free nested model-size selection with `combss_cv()`.

The recommended predictive workflow is:

```r
fit <- combss(
  x, y,
  family = "gaussian",
  k = 5,
  lambda_refit = NULL,
  refit_rule = "lambda.1se",
  seed = 42
)

prediction <- predict(fit, newx)
```

When `k` is unknown, use outer CV. Feature selection is rerun within each
outer training fold, and any final-ridge tuning remains inside that fold:

```r
fit <- combss_cv(
  x, y,
  family = "gaussian",
  k_grid = 1:10,
  n_folds = 5,
  selection_rule = "1se",
  lambda_refit = NULL,
  refit_rule = "lambda.1se",
  seed = 42
)
```
