#' Select COMBSS model size with leakage-free nested cross-validation.
#'
#' Feature selection is rerun independently on every outer training fold.
#' The selected-support ridge penalty is either fixed by `lambda_refit` or
#' tuned using only that outer training fold. The held-out fold is used once
#' for scoring. After `k` is chosen, COMBSS selection and final refitting are
#' rerun on all observations.
#'
#' Supplying the deprecated `lambda_grid` argument invokes the earlier
#' full-data-selection LOOCV routine and emits a warning.
#'
#' @param x Numeric design matrix `(n, p)` without an intercept column.
#' @param y Response (numeric, binary, or factor according to `family`).
#' @param family One of `"gaussian"` (alias `"linear"`), `"binomial"`, or
#'   `"multinomial"`.
#' @param q Largest candidate subset size when `k_grid` is `NULL`.
#' @param lambda_grid Deprecated selection-penalty grid. When supplied, runs
#'   the legacy full-data-selection routine for compatibility.
#' @param Niter Number of COMBSS homotopy iterations.
#' @param verbose Print outer-fold progress.
#' @param k_grid Candidate total model sizes. Defaults to `1:q`, starting at
#'   the number of mandatory predictors when needed.
#' @param n_folds Number of outer folds. Classification folds are stratified.
#' @param selection_rule Either `"min"` or `"1se"`; the latter chooses the
#'   smallest `k` within one standard error of the minimum.
#' @param cv_measure Outer metric: `"mse"`, `"class"`, or `"deviance"` as
#'   appropriate for the family.
#' @param lambda_selection Ridge penalty used only inside COMBSS selection.
#' @param mandatory Optional 1-indexed predictors required in every model.
#' @param alpha,scale COMBSS selection controls.
#' @param refit Final model mode. Nested CV requires `"ridge"` or `"ridge_cv"`.
#' @param lambda_refit Exact final-model penalty, or `NULL` for training-only
#'   tuning within each outer fold.
#' @param refit_rule,refit_measure,refit_lambda_grid,refit_n_folds Controls for
#'   inner selected-support penalty tuning.
#' @param seed Optional random seed for outer and inner folds.
#' @param standardize_refit Standardize selected predictors within each fit.
#'
#' @return A final object of class `"combss"`. In addition to the ordinary
#'   fitted fields it contains `outer_cv_results`, `outer_fold_results`,
#'   `selection_rule`, `cv_measure`, and `outer_n_folds`.
#' @export
combss_cv <- function(x, y,
                      family = c("gaussian", "binomial", "multinomial"),
                      q = NULL,
                      lambda_grid = NULL,
                      Niter = 25,
                      verbose = FALSE,
                      k_grid = NULL,
                      n_folds = 5L,
                      selection_rule = "min",
                      cv_measure = NULL,
                      lambda_selection = NULL,
                      mandatory = NULL,
                      alpha = 0.01,
                      scale = TRUE,
                      refit = "ridge",
                      lambda_refit = NULL,
                      refit_rule = "lambda.min",
                      refit_measure = NULL,
                      refit_lambda_grid = NULL,
                      refit_n_folds = 10L,
                      seed = NULL,
                      standardize_refit = TRUE) {
  family <- resolve_family(family)
  if (!is.null(lambda_grid)) {
    warning(
      paste0("`lambda_grid` invokes the deprecated CV routine that selects ",
             "features on the full data. Omit it and use `k_grid` for ",
             "leakage-free model-size selection."),
      call. = FALSE
    )
    if (is.null(q)) stop("Legacy `lambda_grid` mode requires `q`.", call. = FALSE)
    return(combss_cv_legacy(
      x, y, family, q, lambda_grid, Niter, verbose
    ))
  }
  if (!refit %in% c("ridge", "ridge_cv")) {
    stop("Nested CV requires `refit = \"ridge\"` or `\"ridge_cv\"`.",
         call. = FALSE)
  }
  if (length(selection_rule) != 1L ||
      !selection_rule %in% c("min", "1se")) {
    stop("`selection_rule` must be \"min\" or \"1se\".", call. = FALSE)
  }

  feature_names <- colnames(x)
  x <- as.matrix(x)
  storage.mode(x) <- "double"
  n <- nrow(x); p <- ncol(x)
  response <- prepare_combss_response(y, family)
  mandatory_count <- length(unique(if (is.null(mandatory)) integer(0) else mandatory))

  if (is.null(k_grid)) {
    size_defaults <- resolve_model_sizes(
      n, p, q = q, k = NULL, mandatory = mandatory
    )
    q <- size_defaults$q
    k_grid <- size_defaults$sizes
  }
  if (!is.numeric(k_grid) || !length(k_grid) || any(!is.finite(k_grid)) ||
      any(k_grid != as.integer(k_grid))) {
    stop("`k_grid` must contain integer model sizes.", call. = FALSE)
  }
  k_grid <- sort(unique(as.integer(k_grid)))
  size_check <- resolve_model_sizes(
    n, p, q = max(k_grid), k = NULL, mandatory = mandatory
  )
  if (any(k_grid < max(1L, length(size_check$mandatory)))) {
    stop("Every `k_grid` value must include all mandatory predictors.",
         call. = FALSE)
  }
  if (!is.null(q) && q < max(k_grid)) {
    stop("`q` cannot be smaller than the largest `k_grid` value.",
         call. = FALSE)
  }

  if (is.null(cv_measure)) {
    cv_measure <- if (family == "gaussian") "mse" else "class"
  }
  allowed <- if (family == "gaussian") c("mse", "deviance") else
    c("class", "deviance")
  if (length(cv_measure) != 1L || !cv_measure %in% allowed) {
    stop(sprintf("`cv_measure` must be one of %s for %s.",
                 paste(sprintf("\"%s\"", allowed), collapse = ", "), family),
         call. = FALSE)
  }

  fold_id <- make_refit_fold_id(response$y, family, n_folds, seed)
  folds <- sort(unique(fold_id))
  minimum_training_size <- min(vapply(
    folds, function(fold) sum(fold_id != fold), integer(1)
  ))
  if (max(k_grid) > min(minimum_training_size, p)) {
    stop("The largest `k_grid` value exceeds an outer training-fold size.",
         call. = FALSE)
  }

  fold_results <- vector("list", length(folds) * length(k_grid))
  row_index <- 0L
  for (fold_position in seq_along(folds)) {
    valid <- fold_id == folds[fold_position]
    x_train <- x[!valid, , drop = FALSE]
    x_valid <- x[valid, , drop = FALSE]
    y_train_raw <- y[!valid]
    fold_response <- prepare_combss_response(y_train_raw, family)

    path <- combss(
      x_train,
      y_train_raw,
      family = family,
      q = max(k_grid),
      lambda_selection = lambda_selection,
      Niter = Niter,
      alpha = alpha,
      scale = scale,
      mandatory = mandatory,
      verbose = FALSE,
      refit = "none"
    )
    support_by_size <- stats::setNames(path$subset_list, path$subset_sizes)

    for (model_size in k_grid) {
      inner_seed <- if (is.null(seed)) NULL else as.integer(seed) + fold_position
      fitted <- fit_selected_support(
        x_train,
        fold_response$y,
        support_by_size[[as.character(model_size)]],
        family,
        classes = fold_response$classes,
        lambda_refit = lambda_refit,
        refit_rule = refit_rule,
        refit_measure = refit_measure,
        refit_lambda_grid = refit_lambda_grid,
        refit_n_folds = refit_n_folds,
        seed = inner_seed,
        standardize = standardize_refit
      )
      error <- refit_fold_error(
        fitted$final_model,
        x_valid[, fitted$support, drop = FALSE],
        response$y[valid],
        family,
        cv_measure
      )
      row_index <- row_index + 1L
      fold_results[[row_index]] <- data.frame(
        fold = fold_position,
        k = model_size,
        error = error,
        score = if (cv_measure == "class") 1 - error else -error,
        lambda_refit = fitted$lambda_refit,
        n_train = sum(!valid),
        n_valid = sum(valid)
      )
      fold_results[[row_index]]$selected <- I(list(fitted$support))
    }
    if (verbose) {
      message(sprintf("Completed outer fold %d/%d", fold_position, length(folds)))
    }
  }
  fold_results <- do.call(rbind, fold_results)

  summary_rows <- lapply(k_grid, function(model_size) {
    errors <- fold_results$error[fold_results$k == model_size]
    std_error <- if (length(errors) > 1L) stats::sd(errors) else 0
    data.frame(
      k = model_size,
      mean_error = mean(errors),
      std_error = std_error,
      se = std_error / sqrt(length(errors)),
      n_folds = length(errors)
    )
  })
  cv_results <- do.call(rbind, summary_rows)
  min_index <- which.min(cv_results$mean_error)
  if (selection_rule == "min") {
    best_k <- cv_results$k[min_index]
  } else {
    threshold <- cv_results$mean_error[min_index] + cv_results$se[min_index]
    best_k <- min(cv_results$k[cv_results$mean_error <= threshold])
  }

  if (!is.null(feature_names)) colnames(x) <- feature_names
  final_fit <- combss(
    x,
    y,
    family = family,
    q = max(k_grid),
    lambda_selection = lambda_selection,
    Niter = Niter,
    alpha = alpha,
    scale = scale,
    mandatory = mandatory,
    verbose = FALSE,
    k = best_k,
    refit = refit,
    lambda_refit = lambda_refit,
    refit_rule = refit_rule,
    refit_measure = refit_measure,
    refit_lambda_grid = refit_lambda_grid,
    refit_n_folds = refit_n_folds,
    seed = seed,
    standardize_refit = standardize_refit
  )
  final_fit$outer_cv_results <- cv_results
  final_fit$outer_fold_results <- fold_results
  final_fit$selection_rule <- selection_rule
  final_fit$cv_measure <- cv_measure
  final_fit$outer_n_folds <- length(folds)
  final_fit
}

combss_cv_legacy <- function(x, y, family, q, lambda_grid,
                             Niter, verbose) {
  x <- as.matrix(x)
  results <- list()
  best_lambda_per_k <- rep(NA_real_, q)
  best_metric_per_k <- rep(NA_real_, q)

  for (lam in lambda_grid) {
    if (verbose) message(sprintf("lambda = %g", lam))
    fit <- combss(
      x, y, family = family, q = q,
      lambda_selection = lam, Niter = Niter,
      verbose = FALSE, refit = "none"
    )
    for (position in seq_along(fit$subset_list)) {
      model_size <- fit$subset_sizes[position]
      idx <- fit$subset_list[[position]]
      metric_k <- loocv_metric(x, y, idx, family)
      results[[length(results) + 1L]] <- data.frame(
        lambda = lam, k = model_size, loocv_metric = metric_k
      )
      better <- if (family == "gaussian") {
        is.na(best_metric_per_k[model_size]) ||
          metric_k < best_metric_per_k[model_size]
      } else {
        is.na(best_metric_per_k[model_size]) ||
          metric_k > best_metric_per_k[model_size]
      }
      if (better) {
        best_lambda_per_k[model_size] <- lam
        best_metric_per_k[model_size] <- metric_k
      }
    }
  }

  results <- do.call(rbind, results)
  aggregate_metric <- stats::aggregate(
    results$loocv_metric,
    by = list(lambda = results$lambda),
    FUN = mean
  )
  best_lambda <- if (family == "gaussian") {
    aggregate_metric$lambda[which.min(aggregate_metric$x)]
  } else {
    aggregate_metric$lambda[which.max(aggregate_metric$x)]
  }
  list(
    best_lambda = best_lambda,
    best_lambda_per_k = best_lambda_per_k,
    results = results
  )
}

# Legacy fixed-support LOOCV metric. Selection is not rerun inside the folds.
loocv_metric <- function(x, y, idx, family) {
  n <- nrow(x)
  if (length(idx) == 0) {
    if (family == "gaussian") return(mean((y - mean(y))^2))
    return(mean(as.character(y) == names(which.max(table(y)))))
  }

  X_sub <- cbind(1, x[, idx, drop = FALSE])
  if (family == "gaussian") {
    XtX <- crossprod(X_sub)
    H <- X_sub %*% solve(XtX + diag(1e-8, ncol(XtX))) %*% t(X_sub)
    yhat <- as.numeric(H %*% as.numeric(y))
    h_diag <- pmin(diag(H), 1 - 1e-8)
    error <- (as.numeric(y) - yhat) / (1 - h_diag)
    return(mean(error^2))
  }

  accuracy <- 0
  for (i in seq_len(n)) {
    pred_i <- refit_predict(
      x[-i, , drop = FALSE], y[-i],
      x[i, , drop = FALSE], idx, family
    )
    if (family == "binomial") {
      accuracy <- accuracy + (pred_i == as.numeric(y[i]))
    } else {
      accuracy <- accuracy + (pred_i == as.character(y[i]))
    }
  }
  accuracy / n
}
