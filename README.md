# combss

R implementation of **COMBSS** (Continuous Optimisation for Best Subset
Selection) for generalised linear models.

COMBSS reformulates the NP-hard discrete subset selection problem as a
continuous optimisation over the hypercube `[0, 1]^p`, solved via a
Frank-Wolfe homotopy algorithm. The inner ridge problem is solved with
[`glmnet`](https://glmnet.stanford.edu/). Supports linear (Gaussian),
binary logistic, and multinomial logistic regression.

## Installation

From GitHub:

```r
# install.packages("remotes")
remotes::install_github("benoit-liquet/combss")
```

## Quick start

### Linear regression

```r
library(combss)
set.seed(1)
n <- 200; p <- 30
beta <- c(3, 2, 1.5, 1, 0.5, rep(0, p - 5))
x <- matrix(rnorm(n * p), n, p)
y <- as.numeric(x %*% beta + rnorm(n) * 0.5)
```

```r
fit <- combss(x, y, family = "gaussian", k = 5,
              lambda_refit = NULL, refit_rule = "lambda.1se",
              seed = 42)
fit$subset
fit$lambda_refit
predict(fit, x[1:5, ])
```

Use `q` without `k` to inspect a selection path only:

```r
path <- combss(x, y, family = "gaussian", q = 10)
summary(path)
```

Path-only objects intentionally have no final model and cannot predict.

`family = "linear"` is accepted as an alias for `"gaussian"`.

### Binary logistic regression

```r
ybin <- factor(ifelse(x %*% beta > 0, "case", "control"))
fit_bin <- combss(x, ybin, family = "binomial", k = 5,
                  lambda_refit = 0.05)
class_pred <- predict(fit_bin, x[1:5, ])
prob <- predict(fit_bin, x[1:5, ], type = "prob")
```

### Multinomial logistic regression

```r
ymulti <- cut(as.numeric(x %*% beta),
              breaks = c(-Inf, -1, 1, Inf),
              labels = c("low", "mid", "high"))
fit_multi <- combss(x, ymulti, family = "multinomial", k = 10,
                    lambda_refit = NULL, refit_rule = "lambda.1se")
```

### Leakage-free model-size selection

```r
fit_cv <- combss_cv(
  x, y, family = "gaussian",
  k_grid = 1:10, n_folds = 5,
  selection_rule = "1se",
  lambda_refit = NULL, refit_rule = "lambda.1se",
  seed = 42
)
fit_cv$best_k
fit_cv$outer_cv_results
```

Feature selection is rerun inside every outer training fold. If
`lambda_refit = NULL`, final ridge tuning is nested inside that training fold.

The two penalties have separate jobs:

- `lambda_selection` regularises only the COMBSS inner optimisation; sparsity
  is controlled by `k`. `lam_ridge` is a deprecated alias.
- `lambda_refit` regularises the final predictive model. Use a number exactly,
  zero for an unpenalised fit, or `NULL` for training-only tuning.

## Methods

- `print(fit)`, `summary(fit)`
- `coef(fit, k)` — selected feature indices for subset size `k`
- `predict(fit, newx, type)` — predict from the stored final model without refitting

## References

- Moka, Liquet, Zhu & Muller (2024).
  [COMBSS: best subset selection via continuous optimization](https://link.springer.com/article/10.1007/s11222-024-10387-8).
  *Statistics and Computing*.
- Mathur, Liquet, Muller & Moka (2026).
  [Parsimonious Subset Selection for Generalized Linear Models with Biomedical Applications](https://arxiv.org/abs/2603.21952).
  *arXiv preprint*.

## Authors

- [Sarat Moka](https://github.com/saratmoka) 
- [Anant Mathur](https://anantmathur44.github.io/)
- [Benoit Liquet](https://benoit-liquet.github.io/) (maintainer)

## See also

- Python implementation: [`combss` on PyPI](https://pypi.org/project/combss/)
  ([source](https://github.com/saratmoka/combss))

## License

GPL-3
