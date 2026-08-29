#' @export
print.combss <- function(x, ...) {
  cat("COMBSS fit\n")
  cat("  family:    ", x$family, "\n", sep = "")
  cat("  n, p:      ", x$n, ", ", x$p, "\n", sep = "")
  cat("  q:         ", x$q, "\n", sep = "")
  cat("  lambda_selection: ", x$lambda_selection, "\n", sep = "")
  if (!is.null(x$lambda_refit))
    cat("  lambda_refit:     ", signif(x$lambda_refit, 5), "\n", sep = "")
  if (!is.null(x$subset)) {
    cat("  best k:    ", x$best_k, "\n", sep = "")
    if (!is.null(x$mse))
      cat("  mse:       ", signif(x$mse, 5), "\n", sep = "")
    if (!is.null(x$accuracy))
      cat("  accuracy:  ", signif(x$accuracy, 5), "\n", sep = "")
    cat("  subset:    ", paste(x$subset, collapse = ", "), "\n", sep = "")
  } else {
    cat("  (selection path only; no final predictive model)\n")
  }
  invisible(x)
}

#' @export
summary.combss <- function(object, ...) {
  print(object)
  cat("\nSubset path:\n")
  sizes <- if (!is.null(object$subset_sizes)) object$subset_sizes else
    seq_along(object$subset_list)
  for (position in seq_along(object$subset_list)) {
    feats <- object$subset_list[[position]]
    line <- sprintf("  k=%2d  features: %s", sizes[position],
                    paste(feats, collapse = ","))
    if (!is.null(object$mse_path))
      line <- paste0(line, sprintf("  mse=%.4f", object$mse_path[position]))
    if (!is.null(object$accuracy_path))
      line <- paste0(line, sprintf("  acc=%.4f", object$accuracy_path[position]))
    cat(line, "\n")
  }
  invisible(object)
}

#' Extract the subset of selected feature indices.
#'
#' @param object A `combss` object.
#' @param k Subset size to return. Defaults to the best `k` if validation
#'   data was used, else the largest `k` evaluated.
#' @param ... Unused.
#' @return Integer vector of selected column indices (1-indexed).
#' @examples
#' set.seed(1)
#' x <- matrix(rnorm(100 * 20), 100, 20)
#' y <- as.numeric(x[, 1] + x[, 2] + rnorm(100) * 0.1)
#' fit <- combss(x, y, family = "gaussian", q = 5)
#' coef(fit, k = 2)
#' @export
coef.combss <- function(object, k = NULL, ...) {
  if (is.null(k)) {
    k <- if (!is.null(object$best_k)) object$best_k else
      object$subset_sizes[length(object$subset_sizes)]
  }
  position <- match(k, object$subset_sizes)
  if (is.na(position)) {
    stop("The requested `k` was not evaluated by this fit.", call. = FALSE)
  }
  object$subset_list[[position]]
}

#' Predict from a `combss` fit.
#'
#' Uses the final selected-support model stored by [combss()]. Prediction never
#' refits the model or uses `newx` to choose a penalty.
#'
#' @param object A `combss` object.
#' @param newx Numeric matrix of new observations.
#' @param x_train,y_train Deprecated and ignored. Retained temporarily for
#'   source compatibility with the earlier prediction interface.
#' @param k Subset size to use. Defaults to the best `k` selected at fit time.
#' @param type Prediction type. Defaults to `"response"` for Gaussian models
#'   and `"class"` for classification models. `"prob"` returns probabilities
#'   for binomial and multinomial fits.
#' @param ... Unused.
#' @return A prediction vector or probability matrix.
#' @examples
#' set.seed(1)
#' x <- matrix(rnorm(100 * 20), 100, 20)
#' y <- as.numeric(x[, 1] + x[, 2] + rnorm(100) * 0.1)
#' fit <- combss(x, y, family = "gaussian", k = 2, lambda_refit = 0.1)
#' newx <- matrix(rnorm(5 * 20), 5, 20)
#' predict(fit, newx = newx)
#' @export
predict.combss <- function(object, newx, x_train = NULL, y_train = NULL,
                           k = NULL, type = NULL, ...) {
  if (!is.null(x_train) || !is.null(y_train)) {
    warning(
      paste0("`x_train` and `y_train` are deprecated and ignored; ",
             "prediction uses the stored final model."),
      call. = FALSE
    )
  }
  if (is.null(object$final_model)) {
    stop(
      paste0("This COMBSS fit has no final predictive model. Fit with a fixed ",
             "`k` or validation data and use `refit = \"ridge\"`."),
      call. = FALSE
    )
  }
  if (is.null(k)) {
    k <- object$best_k
  }
  if (is.null(k)) {
    stop("This COMBSS fit has no selected model size to predict with.",
         call. = FALSE)
  }
  position <- match(k, object$subset_sizes)
  if (is.na(position)) {
    stop("The requested `k` was not evaluated by this fit.", call. = FALSE)
  }

  fitted <- if (!is.null(object$refit_results_by_k[[as.character(k)]])) {
    object$refit_results_by_k[[as.character(k)]]$final_model
  } else if (identical(as.integer(k), as.integer(object$best_k))) {
    object$final_model
  } else {
    NULL
  }
  if (is.null(fitted)) {
    stop("No stored final model is available for the requested `k`.",
         call. = FALSE)
  }

  if (!is.null(object$feature_names)) {
    if (is.null(colnames(newx)) ||
        !identical(as.character(colnames(newx)),
                   as.character(object$feature_names))) {
      stop(
        "Prediction columns must exactly match the training columns and their order.",
        call. = FALSE
      )
    }
  }
  newx <- as.matrix(newx)
  storage.mode(newx) <- "double"
  if (ncol(newx) != object$p) {
    stop(sprintf("`newx` has %d columns; the fitted model expects %d.",
                 ncol(newx), object$p), call. = FALSE)
  }

  if (is.null(type)) {
    type <- if (object$family == "gaussian") "response" else "class"
  }
  if (length(type) != 1L || is.na(type) ||
      !type %in% c("response", "class", "prob")) {
    stop("`type` must be \"response\", \"class\", or \"prob\".",
         call. = FALSE)
  }
  if (object$family == "gaussian" && type != "response") {
    stop("Gaussian COMBSS models only support `type = \"response\"`.",
         call. = FALSE)
  }
  predict_combss_refit(
    fitted,
    newx[, object$subset_list[[position]], drop = FALSE],
    type = type
  )
}
