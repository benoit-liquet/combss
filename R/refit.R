# Final selected-support model fitting and training-only ridge tuning.

default_refit_measure <- function(family) {
  if (family == "gaussian") "mse" else "class"
}

default_refit_lambda_grid <- function() {
  unique(c(0, exp(seq(log(1e-4), log(10), length.out = 12L))))
}

validate_refit_options <- function(refit, lambda_refit, refit_rule,
                                   refit_measure, family) {
  if (identical(refit, "ridge_cv")) refit <- "ridge"
  if (length(refit) != 1L || !refit %in% c("ridge", "none")) {
    stop("`refit` must be \"ridge\", \"ridge_cv\", or \"none\".",
         call. = FALSE)
  }
  if (length(refit_rule) != 1L ||
      !refit_rule %in% c("lambda.min", "lambda.1se")) {
    stop("`refit_rule` must be \"lambda.min\" or \"lambda.1se\".",
         call. = FALSE)
  }
  if (is.null(refit_measure)) refit_measure <- default_refit_measure(family)
  allowed <- if (family == "gaussian") c("mse", "deviance") else
    c("class", "deviance")
  if (length(refit_measure) != 1L || !refit_measure %in% allowed) {
    stop(sprintf("`refit_measure` must be one of %s for %s.",
                 paste(sprintf("\"%s\"", allowed), collapse = ", "), family),
         call. = FALSE)
  }
  if (!is.null(lambda_refit) &&
      (length(lambda_refit) != 1L || !is.numeric(lambda_refit) ||
       !is.finite(lambda_refit) || lambda_refit < 0)) {
    stop("`lambda_refit` must be one non-negative number or NULL.",
         call. = FALSE)
  }
  list(
    refit = refit,
    lambda_refit = if (is.null(lambda_refit)) NULL else as.numeric(lambda_refit),
    refit_rule = refit_rule,
    refit_measure = refit_measure
  )
}

prepare_combss_response <- function(y, family) {
  if (anyNA(y)) stop("`y` cannot contain missing values.", call. = FALSE)
  if (family == "gaussian") {
    return(list(y = as.numeric(y), classes = NULL))
  }

  classes <- if (is.factor(y)) levels(droplevels(y)) else sort(unique(y))
  minimum_classes <- if (family == "binomial") 2L else 3L
  if (length(classes) != minimum_classes && family == "binomial") {
    stop("Binomial responses must contain exactly two classes.", call. = FALSE)
  }
  if (family == "multinomial" && length(classes) < minimum_classes) {
    stop("Multinomial responses must contain at least three classes.", call. = FALSE)
  }

  if (family == "binomial") {
    encoded <- match(as.character(y), as.character(classes)) - 1L
    return(list(y = as.numeric(encoded), classes = classes))
  }
  list(
    y = factor(as.character(y), levels = as.character(classes)),
    classes = classes
  )
}

fit_refit_preprocessing <- function(x, standardize) {
  p <- ncol(x)
  if (!standardize) {
    return(list(
      x = x,
      preprocessing = list(
        standardize = FALSE,
        mean = rep(0, p),
        scale = rep(1, p)
      )
    ))
  }
  means <- colMeans(x)
  scales <- sqrt(colMeans(sweep(x, 2L, means, "-")^2))
  scales[!is.finite(scales) | scales == 0] <- 1
  list(
    x = sweep(sweep(x, 2L, means, "-"), 2L, scales, "/"),
    preprocessing = list(
      standardize = TRUE,
      mean = means,
      scale = scales
    )
  )
}

raw_refit_coefficients <- function(coef_scaled, intercept_scaled,
                                   preprocessing) {
  scales <- preprocessing$scale
  means <- preprocessing$mean
  if (is.matrix(coef_scaled)) {
    coef_raw <- sweep(coef_scaled, 2L, scales, "/")
    intercept_raw <- as.numeric(intercept_scaled - coef_raw %*% means)
  } else {
    coef_raw <- as.numeric(coef_scaled) / scales
    intercept_raw <- as.numeric(intercept_scaled - sum(coef_raw * means))
  }
  list(coef = coef_raw, intercept = intercept_raw)
}

fit_refit_model <- function(x, y, family, lambda_refit,
                            classes = NULL, standardize = TRUE) {
  x <- as.matrix(x)
  storage.mode(x) <- "double"
  if (ncol(x) < 1L) {
    stop("The selected support must contain at least one predictor.",
         call. = FALSE)
  }
  prep <- fit_refit_preprocessing(x, standardize)
  x_fit <- prep$x
  p <- ncol(x_fit)

  if (lambda_refit > 0) {
    padded <- p == 1L
    x_backend <- if (padded) cbind(x_fit, .combss_padding = 0) else x_fit
    fit <- glmnet::glmnet(
      x = x_backend,
      y = y,
      family = family,
      alpha = 0,
      lambda = lambda_refit,
      intercept = TRUE,
      standardize = FALSE,
      type.multinomial = if (family == "multinomial") "grouped" else "ungrouped",
      thresh = 1e-10,
      maxit = 1e6
    )
    cf <- stats::coef(fit, s = lambda_refit)
    if (family == "multinomial") {
      coef_all <- do.call(rbind, lapply(cf, function(value) as.numeric(value)))
      coef_scaled <- coef_all[, 1L + seq_len(p), drop = FALSE]
      intercept_scaled <- coef_all[, 1L]
      rownames(coef_scaled) <- names(cf)
    } else {
      coef_all <- as.numeric(cf)
      coef_scaled <- coef_all[1L + seq_len(p)]
      intercept_scaled <- coef_all[1L]
    }
    backend <- fit
  } else if (family == "gaussian") {
    fit <- stats::lm.fit(cbind("(Intercept)" = 1, x_fit), as.numeric(y))
    coef_all <- fit$coefficients
    coef_all[is.na(coef_all)] <- 0
    intercept_scaled <- coef_all[1L]
    coef_scaled <- coef_all[-1L]
    backend <- fit
  } else if (family == "binomial") {
    fit <- stats::glm.fit(
      cbind("(Intercept)" = 1, x_fit),
      as.numeric(y),
      family = stats::binomial()
    )
    coef_all <- fit$coefficients
    coef_all[is.na(coef_all)] <- 0
    intercept_scaled <- coef_all[1L]
    coef_scaled <- coef_all[-1L]
    backend <- fit
  } else {
    predictor_names <- paste0("x", seq_len(p))
    data <- data.frame(.response = y, x_fit, check.names = FALSE)
    names(data)[-1L] <- predictor_names
    fit <- nnet::multinom(
      .response ~ .,
      data = data,
      trace = FALSE,
      MaxNWts = max(1000L, 2L * (p + 1L) * length(levels(y)))
    )
    cf <- stats::coef(fit)
    if (is.null(dim(cf))) cf <- matrix(cf, nrow = 1L)
    class_names <- levels(y)
    coef_scaled <- matrix(0, nrow = length(class_names), ncol = p,
                          dimnames = list(class_names, NULL))
    intercept_scaled <- stats::setNames(rep(0, length(class_names)), class_names)
    fitted_names <- rownames(cf)
    coef_scaled[fitted_names, ] <- cf[, -1L, drop = FALSE]
    intercept_scaled[fitted_names] <- cf[, 1L]
    backend <- fit
  }

  raw <- raw_refit_coefficients(
    coef_scaled,
    intercept_scaled,
    prep$preprocessing
  )
  if (family == "multinomial") {
    rownames(raw$coef) <- rownames(coef_scaled)
    names(raw$intercept) <- rownames(coef_scaled)
  }

  structure(list(
    family = family,
    lambda = as.numeric(lambda_refit),
    coef = raw$coef,
    intercept = raw$intercept,
    classes = classes,
    preprocessing = prep$preprocessing,
    backend_model = backend
  ), class = "combss_refit")
}

predict_combss_refit <- function(object, newx,
                                 type = c("class", "response", "prob")) {
  type <- match.arg(type)
  newx <- as.matrix(newx)
  storage.mode(newx) <- "double"
  if (ncol(newx) != if (is.matrix(object$coef)) ncol(object$coef) else
      length(object$coef)) {
    stop("`newx` does not have the selected model's predictor count.",
         call. = FALSE)
  }

  if (object$family == "gaussian") {
    return(as.numeric(object$intercept + newx %*% object$coef))
  }
  if (object$family == "binomial") {
    probability <- stats::plogis(
      as.numeric(object$intercept + newx %*% object$coef)
    )
    if (type %in% c("response", "prob")) return(probability)
    return(object$classes[1L + as.integer(probability >= 0.5)])
  }

  logits <- sweep(newx %*% t(object$coef), 2L, object$intercept, "+")
  logits <- sweep(logits, 1L, apply(logits, 1L, max), "-")
  probabilities <- exp(logits)
  probabilities <- probabilities / rowSums(probabilities)
  colnames(probabilities) <- as.character(object$classes)
  if (type %in% c("response", "prob")) return(probabilities)
  object$classes[max.col(probabilities, ties.method = "first")]
}

make_refit_fold_id <- function(y, family, nfolds, seed = NULL) {
  if (length(nfolds) != 1L || !is.numeric(nfolds) || !is.finite(nfolds) ||
      nfolds < 2L || nfolds != as.integer(nfolds)) {
    stop("`refit_n_folds` must be an integer of at least 2.", call. = FALSE)
  }
  if (!is.null(seed)) {
    if (length(seed) != 1L || !is.numeric(seed) || !is.finite(seed)) {
      stop("`seed` must be one finite number or NULL.", call. = FALSE)
    }
    had_seed <- exists(".Random.seed", envir = .GlobalEnv, inherits = FALSE)
    if (had_seed) old_seed <- get(".Random.seed", envir = .GlobalEnv)
    on.exit({
      if (had_seed) {
        assign(".Random.seed", old_seed, envir = .GlobalEnv)
      } else if (exists(".Random.seed", envir = .GlobalEnv, inherits = FALSE)) {
        rm(".Random.seed", envir = .GlobalEnv)
      }
    }, add = TRUE)
    set.seed(seed)
  }

  if (family == "gaussian") {
    nfolds <- min(as.integer(nfolds), length(y))
    if (nfolds < 2L) stop("At least two observations are needed for refit CV.")
    return(sample(rep(seq_len(nfolds), length.out = length(y))))
  }

  groups <- split(seq_along(y), as.character(y))
  nfolds <- min(as.integer(nfolds), min(lengths(groups)))
  if (nfolds < 2L) {
    stop("Every class needs at least two observations for refit CV.",
         call. = FALSE)
  }
  fold_id <- integer(length(y))
  for (indices in groups) {
    fold_id[sample(indices)] <- rep(seq_len(nfolds), length.out = length(indices))
  }
  fold_id
}

refit_fold_error <- function(fitted, x_valid, y_valid, family, measure) {
  if (family == "gaussian") {
    pred <- predict_combss_refit(fitted, x_valid, type = "response")
    return(mean((as.numeric(y_valid) - pred)^2))
  }
  if (measure == "class") {
    pred <- predict_combss_refit(fitted, x_valid, type = "class")
    truth <- if (family == "binomial") {
      fitted$classes[1L + as.integer(y_valid)]
    } else {
      y_valid
    }
    return(mean(as.character(pred) != as.character(truth)))
  }

  epsilon <- 1e-15
  if (family == "binomial") {
    probability <- predict_combss_refit(fitted, x_valid, type = "prob")
    probability <- pmin(pmax(probability, epsilon), 1 - epsilon)
    return(-mean(y_valid * log(probability) +
                 (1 - y_valid) * log(1 - probability)))
  }
  probability <- predict_combss_refit(fitted, x_valid, type = "prob")
  truth <- match(as.character(y_valid), colnames(probability))
  -mean(log(pmax(probability[cbind(seq_along(truth), truth)], epsilon)))
}

tune_refit_lambda <- function(x, y, family, classes = NULL,
                              refit_rule = "lambda.min",
                              refit_measure = NULL,
                              lambda_grid = NULL,
                              nfolds = 10L,
                              seed = NULL,
                              standardize = TRUE) {
  grid <- if (is.null(lambda_grid)) default_refit_lambda_grid() else lambda_grid
  if (!is.numeric(grid) || !length(grid) || any(!is.finite(grid)) || any(grid < 0)) {
    stop("`refit_lambda_grid` must contain non-negative finite numbers.",
         call. = FALSE)
  }
  grid <- sort(unique(as.numeric(grid)))
  measure <- if (is.null(refit_measure)) default_refit_measure(family) else
    refit_measure
  fold_id <- make_refit_fold_id(y, family, nfolds, seed)
  folds <- sort(unique(fold_id))
  fold_errors <- matrix(NA_real_, nrow = length(grid), ncol = length(folds))

  for (lambda_index in seq_along(grid)) {
    for (fold_index in seq_along(folds)) {
      valid <- fold_id == folds[fold_index]
      fitted <- fit_refit_model(
        x[!valid, , drop = FALSE],
        y[!valid],
        family,
        grid[lambda_index],
        classes = classes,
        standardize = standardize
      )
      fold_errors[lambda_index, fold_index] <- refit_fold_error(
        fitted,
        x[valid, , drop = FALSE],
        y[valid],
        family,
        measure
      )
    }
  }

  mean_error <- rowMeans(fold_errors)
  std_error <- apply(fold_errors, 1L, stats::sd)
  std_error[is.na(std_error)] <- 0
  se <- std_error / sqrt(ncol(fold_errors))
  min_index <- which.min(mean_error)
  lambda_min <- grid[min_index]
  threshold <- mean_error[min_index] + se[min_index]
  lambda_1se <- max(grid[mean_error <= threshold])
  selected <- if (refit_rule == "lambda.min") lambda_min else lambda_1se
  cv_results <- data.frame(
    lambda = grid,
    mean_error = mean_error,
    std_error = std_error,
    se = se,
    n_folds = ncol(fold_errors)
  )
  cv_results$fold_errors <- I(split(fold_errors, row(fold_errors)))

  list(
    lambda_refit = selected,
    lambda_refit_min = lambda_min,
    lambda_refit_1se = lambda_1se,
    cv_results = cv_results
  )
}

fit_selected_support <- function(x, y, support, family, classes = NULL,
                                 lambda_refit = NULL,
                                 refit_rule = "lambda.min",
                                 refit_measure = NULL,
                                 refit_lambda_grid = NULL,
                                 refit_n_folds = 10L,
                                 seed = NULL,
                                 standardize = TRUE) {
  x_selected <- x[, support, drop = FALSE]
  if (is.null(lambda_refit)) {
    tuning <- tune_refit_lambda(
      x_selected, y, family,
      classes = classes,
      refit_rule = refit_rule,
      refit_measure = refit_measure,
      lambda_grid = refit_lambda_grid,
      nfolds = refit_n_folds,
      seed = seed,
      standardize = standardize
    )
  } else {
    tuning <- list(
      lambda_refit = lambda_refit,
      lambda_refit_min = NULL,
      lambda_refit_1se = NULL,
      cv_results = NULL
    )
  }
  final_model <- fit_refit_model(
    x_selected,
    y,
    family,
    tuning$lambda_refit,
    classes = classes,
    standardize = standardize
  )
  c(tuning, list(
    support = as.integer(support),
    final_model = final_model,
    coef_selected = final_model$coef,
    intercept = final_model$intercept,
    classes = final_model$classes,
    preprocessing = final_model$preprocessing
  ))
}

expand_refit_coefficients <- function(coef_selected, support, p, family,
                                      feature_names = NULL) {
  if (family == "multinomial") {
    full <- matrix(0, nrow = nrow(coef_selected), ncol = p)
    full[, support] <- coef_selected
    rownames(full) <- rownames(coef_selected)
    colnames(full) <- feature_names
    return(full)
  }
  full <- numeric(p)
  full[support] <- coef_selected
  names(full) <- feature_names
  full
}

apply_refit_result <- function(object, fitted) {
  object$final_model <- fitted$final_model
  object$final_model_ <- fitted$final_model
  object$coef_ <- expand_refit_coefficients(
    fitted$coef_selected,
    fitted$support,
    object$p,
    object$family,
    object$feature_names
  )
  object$intercept_ <- fitted$intercept
  object$classes_ <- fitted$classes
  object$preprocessing <- fitted$preprocessing
  object$lambda_refit <- fitted$lambda_refit
  object$lambda_refit_min <- fitted$lambda_refit_min
  object$lambda_refit_1se <- fitted$lambda_refit_1se
  object$cv_results <- fitted$cv_results
  object
}

finalize_combss_refit <- function(object, x, y, classes,
                                  fixed_k = NULL,
                                  x_val = NULL, y_val = NULL,
                                  refit = "ridge",
                                  lambda_refit = NULL,
                                  refit_rule = "lambda.min",
                                  refit_measure = NULL,
                                  refit_lambda_grid = NULL,
                                  refit_n_folds = 10L,
                                  seed = NULL,
                                  standardize = TRUE) {
  options <- validate_refit_options(
    refit, lambda_refit, refit_rule, refit_measure, object$family
  )
  object$refit <- options$refit
  object$refit_rule <- options$refit_rule
  object$refit_measure <- options$refit_measure
  object$refit_results_by_k <- NULL

  has_validation <- !is.null(x_val) || !is.null(y_val)
  if (has_validation && (is.null(x_val) || is.null(y_val))) {
    stop("`x_val` and `y_val` must be supplied together.", call. = FALSE)
  }
  if (has_validation) {
    x_val <- as.matrix(x_val)
    storage.mode(x_val) <- "double"
    if (ncol(x_val) != object$p) {
      stop("`x_val` must have the same number of columns as `x`.",
           call. = FALSE)
    }
  }

  if (!is.null(fixed_k)) {
    candidate_indices <- match(fixed_k, object$subset_sizes)
  } else if (has_validation) {
    candidate_indices <- seq_along(object$subset_list)
  } else {
    return(object)
  }

  if (options$refit == "none") {
    if (is.null(fixed_k) && has_validation) {
      stop("Validation-based k selection requires a final refit model.",
           call. = FALSE)
    }
    chosen <- candidate_indices[1L]
    object$subset <- object$subset_list[[chosen]]
    object$best_k <- object$subset_sizes[chosen]
    return(object)
  }

  fitted_models <- vector("list", length(candidate_indices))
  metric <- if (has_validation) numeric(length(candidate_indices)) else NULL
  for (candidate in seq_along(candidate_indices)) {
    index <- candidate_indices[candidate]
    support <- object$subset_list[[index]]
    fitted_models[[candidate]] <- fit_selected_support(
      x, y, support, object$family,
      classes = classes,
      lambda_refit = options$lambda_refit,
      refit_rule = options$refit_rule,
      refit_measure = options$refit_measure,
      refit_lambda_grid = refit_lambda_grid,
      refit_n_folds = refit_n_folds,
      seed = seed,
      standardize = standardize
    )

    if (has_validation) {
      pred <- predict_combss_refit(
        fitted_models[[candidate]]$final_model,
        x_val[, support, drop = FALSE],
        type = "class"
      )
      if (object$family == "gaussian") {
        metric[candidate] <- mean((as.numeric(y_val) - pred)^2)
      } else {
        metric[candidate] <- mean(as.character(y_val) == as.character(pred))
      }
    }
  }

  local_best <- if (!has_validation || object$family == "gaussian") {
    if (has_validation) which.min(metric) else 1L
  } else {
    which.max(metric)
  }
  chosen_index <- candidate_indices[local_best]
  object$subset <- object$subset_list[[chosen_index]]
  object$best_k <- object$subset_sizes[chosen_index]
  if (has_validation && object$family == "gaussian") {
    object$mse <- metric[local_best]
    object$mse_path <- metric
  } else if (has_validation) {
    object$accuracy <- metric[local_best]
    object$accuracy_path <- metric
  }

  names(fitted_models) <- as.character(object$subset_sizes[candidate_indices])
  object$refit_results_by_k <- fitted_models
  apply_refit_result(object, fitted_models[[local_best]])
}
