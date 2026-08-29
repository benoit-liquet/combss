#' Best subset selection for generalised linear models via continuous
#' optimisation (COMBSS).
#'
#' Reformulates the NP-hard discrete subset selection problem as a continuous
#' optimisation over the hypercube `[0, 1]^p`, solved via a Frank-Wolfe
#' homotopy algorithm. The inner ridge problem is solved with `glmnet`. For
#' each requested total model size `k`, COMBSS returns the selected feature
#' set. A fixed `k` creates a stored final predictive model; validation data
#' can instead choose `k` by MSE (Gaussian) or accuracy (classification).
#'
#' @param x Numeric design matrix `(n, p)` without an intercept column.
#' @param y Response. Numeric for `family = "gaussian"`; `{0, 1}` (or two-level
#'   factor) for `family = "binomial"`; factor or integer in `{1, ..., C}` for
#'   `family = "multinomial"`.
#' @param family One of `"gaussian"` (alias: `"linear"`), `"binomial"`,
#'   `"multinomial"`.
#' @param q Maximum subset size. Defaults to `min(n, p)`.
#' @param x_val,y_val Optional validation data. When provided, the best `k`
#'   is selected from refitted candidate models by the family metric.
#' @param lambda_selection Ridge penalty inside the COMBSS inner solver.
#'   Default `0`. This does not control sparsity; subset size `k` does.
#' @param lam_ridge Deprecated alias for `lambda_selection`.
#' @param Niter Homotopy schedule length. The algorithm performs exactly
#'   `2 * Niter` Frank-Wolfe updates per requested model size. Default `25`.
#' @param alpha Frank-Wolfe step size. Default `0.01`.
#' @param scale Column-normalise `x` before the algorithm. Default `TRUE`.
#' @param mandatory Optional integer vector of 1-indexed columns of `x` that
#'   must be included in every model. These count toward the total `k`.
#' @param verbose Print progress. Default `FALSE`.
#' @param k Optional exact total model size. If supplied, only this size is
#'   selected and a final model is fitted unless `refit = "none"`.
#' @param refit Final-model mode: `"ridge"` (default), its alias
#'   `"ridge_cv"`, or `"none"` for selection only.
#' @param lambda_refit Final-model ridge penalty. A non-negative number is
#'   used exactly, zero requests an unpenalised fit, and `NULL` tunes it using
#'   training-only cross-validation.
#' @param refit_rule Either `"lambda.min"` (default) or `"lambda.1se"`.
#' @param refit_measure Inner-CV measure. Defaults to `"mse"` for Gaussian
#'   and `"class"` for classification; `"deviance"` is also supported.
#' @param refit_lambda_grid Optional non-negative penalty grid.
#' @param refit_n_folds Number of training-only refit folds. Default `10`.
#' @param seed Optional random seed for refit folds.
#' @param standardize_refit Standardize selected predictors within each final
#'   fit. Default `TRUE`.
#'
#' @return An object of class `"combss"`, a list with elements:
#'   - `family`: one of `"gaussian"`, `"binomial"`, `"multinomial"`
#'   - `subset_list`, `subset_sizes`: evaluated 1-indexed supports and sizes
#'   - `subset`, `best_k`: chosen support and total size for fixed-k or
#'     validation-selected fits
#'   - `mse` / `accuracy`: validation metric for the best subset
#'     (requires validation data)
#'   - `lambda_selection`: inner selection penalty
#'   - `lambda_refit`, `final_model`, `coef_`, `intercept_`: stored final
#'     predictive state when a final model was fitted
#'
#' @references
#' Moka, S., Liquet, B., Zhu, H. and Muller, S. (2024).
#' COMBSS: best subset selection via continuous optimization.
#' *Statistics and Computing*. \doi{10.1007/s11222-024-10387-8}
#'
#' Mathur, A., Liquet, B., Muller, S. and Moka, S. (2026).
#' Parsimonious Subset Selection for Generalized Linear Models with
#' Biomedical Applications. \href{https://arxiv.org/abs/2603.21952}{arXiv:2603.21952}.
#'
#' @examples
#' set.seed(1)
#' n <- 40; p <- 6
#' beta <- c(3, 2, rep(0, p - 2))
#' x <- matrix(rnorm(n * p), n, p)
#' y <- as.numeric(x %*% beta + rnorm(n) * 0.5)
#' fit <- combss(x, y, family = "gaussian", k = 2,
#'               Niter = 1, lambda_refit = 0.1)
#' predict(fit, x[1:3, ])
#'
#' @export
combss <- function(x, y,
                   family = c("gaussian", "binomial", "multinomial"),
                   q = NULL,
                   x_val = NULL, y_val = NULL,
                   lambda_selection = NULL,
                   lam_ridge = NULL,
                   Niter = 25,
                   alpha = 0.01,
                   scale = TRUE,
                   mandatory = NULL,
                   verbose = FALSE,
                   k = NULL,
                   refit = "ridge",
                   lambda_refit = NULL,
                   refit_rule = "lambda.min",
                   refit_measure = NULL,
                   refit_lambda_grid = NULL,
                   refit_n_folds = 10L,
                   seed = NULL,
                   standardize_refit = TRUE) {

  family <- resolve_family(family)
  lambda_selection <- resolve_selection_penalty(
    lambda_selection = lambda_selection,
    lam_ridge = lam_ridge
  )
  x <- as.matrix(x)
  storage.mode(x) <- "double"
  n <- nrow(x); p <- ncol(x)
  sizes <- resolve_model_sizes(n, p, q, k, mandatory)
  q <- sizes$q
  k <- sizes$k
  support_sizes <- sizes$sizes
  mand_idx <- sizes$mandatory
  sel_idx <- setdiff(seq_len(p), mand_idx)

  response <- prepare_combss_response(y, family)
  y <- response$y
  classes <- response$classes
  if (family == "gaussian") {
    solve_inner <- solve_inner_gaussian
  } else if (family == "binomial") {
    solve_inner <- solve_inner_binomial
  } else {
    solve_inner <- solve_inner_multinomial
  }

  if (length(Niter) != 1L || !is.numeric(Niter) || !is.finite(Niter) ||
      Niter != as.integer(Niter) || Niter < 1L) {
    stop("`Niter` must be a positive integer.", call. = FALSE)
  }
  Niter <- as.integer(Niter)
  p_sel <- length(sel_idx)

  X_run <- if (scale) scale_design_matrix(x)$X_scaled else x
  requires_relaxation <- any(support_sizes > length(mand_idx))
  cal <- NULL
  if (requires_relaxation) {
    cal <- calibrate_penalty_schedule(
      X_run[, sel_idx, drop = FALSE], n, family
    )
    if (verbose) {
      message(sprintf(
        paste0("Calibration: nu_max=%.4f | delta_conc=%.6f | ",
               "delta_min=%.8f | delta_max=%.6f"),
        cal$nu_max, cal$delta_conc, cal$delta_min, cal$delta_max
      ))
    }
  }

  subset_list <- vector("list", length(support_sizes))
  n_iters <- integer(length(support_sizes))
  for (size_index in seq_along(support_sizes)) {
    model_size <- support_sizes[size_index]
    if (model_size == length(mand_idx)) {
      subset_list[[size_index]] <- mand_idx
      next
    }
    k_relax <- model_size - length(mand_idx)
    t_init <- rep(k_relax / p_sel, p_sel)
    res <- fw_loop(t_init, k_relax, X_run, y,
                   cal$delta_min, cal$delta_max,
                   Niter, alpha, lambda_selection,
                   mand_idx, sel_idx, solve_inner)
    subset_list[[size_index]] <- res$selected
    n_iters[size_index] <- 2L * Niter
    if (verbose) {
      message(sprintf("  k = %2d  selected: %s",
                      model_size, paste(res$selected, collapse = ",")))
    }
  }

  out <- list(
    family       = family,
    subset_list  = subset_list,
    subset       = NULL,
    lambda_selection = lambda_selection,
    lam_ridge    = lambda_selection,
    q            = q,
    fixed_k      = k,
    subset_sizes = support_sizes,
    n_iters      = n_iters,
    n            = n,
    p            = p,
    feature_names = colnames(x),
    lambda_refit = NULL,
    lambda_refit_min = NULL,
    lambda_refit_1se = NULL,
    refit_rule = NULL,
    refit_measure = NULL,
    coef_ = NULL,
    intercept_ = NULL,
    classes_ = NULL,
    final_model = NULL,
    final_model_ = NULL,
    cv_results = NULL,
    preprocessing = NULL,
    refit = NULL,
    refit_results_by_k = NULL
  )
  out[[if (family == "gaussian") "mse" else "accuracy"]] <- NULL

  out <- finalize_combss_refit(
    out,
    x,
    y,
    classes,
    fixed_k = k,
    x_val = x_val,
    y_val = y_val,
    refit = refit,
    lambda_refit = lambda_refit,
    refit_rule = refit_rule,
    refit_measure = refit_measure,
    refit_lambda_grid = refit_lambda_grid,
    refit_n_folds = refit_n_folds,
    seed = seed,
    standardize = standardize_refit
  )

  class(out) <- "combss"
  out
}
