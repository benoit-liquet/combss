make_linear_data <- function(n = 200, p = 30, k_true = 5, seed = 1) {
  set.seed(seed)
  beta <- c(c(3, 2, 1.5, 1, 0.5)[seq_len(k_true)], rep(0, p - k_true))
  x <- matrix(rnorm(n * p), n, p)
  y <- as.numeric(x %*% beta + rnorm(n) * 0.5)
  list(x = x, y = y, beta = beta, n = n, p = p)
}

test_that("gaussian FW recovers the active features at k = k_true", {
  d <- make_linear_data()
  fit <- combss(d$x, d$y, family = "gaussian", q = 10, verbose = FALSE)
  expect_s3_class(fit, "combss")
  expect_length(fit$subset_list, 10)
  expect_setequal(fit$subset_list[[5]], 1:5)
})

test_that("'linear' is an alias for 'gaussian'", {
  d <- make_linear_data()
  f1 <- combss(d$x, d$y, family = "gaussian", q = 5, verbose = FALSE)
  f2 <- combss(d$x, d$y, family = "linear",   q = 5, verbose = FALSE)
  expect_identical(f1$subset_list, f2$subset_list)
  expect_equal(f1$family, "gaussian")
  expect_equal(f2$family, "gaussian")
})

test_that("validation data selects the best k and stores the metric", {
  d <- make_linear_data()
  itr <- 1:140; iva <- 141:200
  fit <- combss(d$x[itr, ], d$y[itr],
                x_val = d$x[iva, ], y_val = d$y[iva],
                family = "gaussian", q = 10, verbose = FALSE)
  expect_false(is.null(fit$subset))
  expect_false(is.null(fit$mse))
  expect_length(fit$mse_path, 10)
  expect_equal(which.min(fit$mse_path), fit$best_k)
})

test_that("binomial FW separates labels in a clean simulation", {
  d <- make_linear_data()
  ybin <- as.numeric(plogis(d$x %*% d$beta) > 0.5)
  fit <- combss(d$x, ybin, family = "binomial", q = 8, verbose = FALSE)
  expect_s3_class(fit, "combss")
  expect_setequal(intersect(fit$subset_list[[5]], 1:5), 1:5)
})

test_that("multinomial FW recovers active features", {
  d <- make_linear_data()
  ymulti <- cut(as.numeric(d$x %*% d$beta),
                breaks = c(-Inf, -1, 1, Inf),
                labels = c("a", "b", "c"))
  fit <- combss(d$x, ymulti, family = "multinomial", q = 8, verbose = FALSE)
  expect_s3_class(fit, "combss")
  expect_true(length(fit$subset_list[[8]]) == 8)
})

test_that("coef() returns the chosen subset", {
  d <- make_linear_data()
  fit <- combss(d$x, d$y, family = "gaussian", q = 5, verbose = FALSE)
  expect_setequal(coef(fit, k = 3), 1:3)
})

test_that("invalid family is rejected", {
  d <- make_linear_data()
  expect_error(combss(d$x, d$y, family = "poisson", q = 3),
               "must be one of")
})

test_that("lambda_selection defaults to zero", {
  d <- make_linear_data(n = 30, p = 5)
  fit <- combss(d$x, d$y, family = "gaussian", q = 1,
                Niter = 1, verbose = FALSE)
  expect_equal(fit$lambda_selection, 0)
  expect_equal(fit$lam_ridge, 0)
})

test_that("lam_ridge remains a deprecated alias", {
  d <- make_linear_data(n = 30, p = 5)
  fit <- expect_warning(
    combss(d$x, d$y, family = "gaussian", q = 1,
           lam_ridge = 0.2, Niter = 1, verbose = FALSE),
    "deprecated"
  )
  expect_equal(fit$lambda_selection, 0.2)
})

test_that("conflicting selection penalty names are rejected", {
  d <- make_linear_data(n = 30, p = 5)
  expect_warning(
    expect_error(
      combss(d$x, d$y, family = "gaussian", q = 1,
             lambda_selection = 0.1, lam_ridge = 0.2,
             Niter = 1, verbose = FALSE),
      "must agree"
    ),
    "deprecated"
  )
})

test_that("fixed k stores the exact ridge refit and full coefficients", {
  d <- make_linear_data(n = 50, p = 6)
  fit <- combss(
    d$x, d$y, family = "gaussian", k = 2,
    lambda_refit = 0.1, Niter = 1, verbose = FALSE
  )
  expect_equal(fit$best_k, 2)
  expect_length(fit$subset_list, 1)
  expect_equal(fit$subset_sizes, 2)
  expect_length(fit$subset, 2)
  expect_length(fit$coef_, 6)
  expect_equal(fit$lambda_refit, 0.1)
  expect_false(is.null(fit$final_model))
  expect_setequal(coef(fit, k = 2), fit$subset)
})

test_that("refit CV records lambda.min and lambda.1se", {
  d <- make_linear_data(n = 45, p = 5)
  fit <- combss(
    d$x, d$y, family = "gaussian", k = 2,
    refit_rule = "lambda.1se",
    refit_lambda_grid = c(0, 0.01, 0.1, 1),
    refit_n_folds = 3, seed = 7,
    Niter = 1, verbose = FALSE
  )
  expect_equal(fit$lambda_refit, fit$lambda_refit_1se)
  expect_gte(fit$lambda_refit_1se, fit$lambda_refit_min)
  expect_named(fit$cv_results, c(
    "lambda", "mean_error", "std_error", "se", "n_folds", "fold_errors"
  ))
})

test_that("mandatory predictors count toward total model size", {
  d <- make_linear_data(n = 40, p = 6)
  fit <- combss(
    d$x, d$y, family = "gaussian", q = 3,
    mandatory = c(1, 3), refit = "none",
    Niter = 1, verbose = FALSE
  )
  expect_equal(fit$subset_sizes, c(2, 3))
  expect_setequal(fit$subset_list[[1]], c(1, 3))
  expect_true(all(vapply(fit$subset_list, length, integer(1)) ==
                  fit$subset_sizes))
})

test_that("predict uses stored state and supports classification probabilities", {
  d <- make_linear_data(n = 60, p = 6)
  y <- factor(ifelse(d$x[, 1] > 0, "case", "control"))
  fit <- combss(
    d$x, y, family = "binomial", k = 2,
    lambda_refit = 0.1, Niter = 1, verbose = FALSE
  )
  pred <- predict(fit, d$x[1:5, , drop = FALSE])
  prob <- predict(fit, d$x[1:5, , drop = FALSE], type = "prob")
  expect_length(pred, 5)
  expect_length(prob, 5)
  expect_true(all(prob >= 0 & prob <= 1))
})

test_that("predict rejects selection-only fits and wrong schemas", {
  d <- make_linear_data(n = 40, p = 5)
  path <- combss(
    d$x, d$y, family = "gaussian", q = 2,
    Niter = 1, verbose = FALSE
  )
  expect_error(predict(path, d$x[1:2, , drop = FALSE]),
               "no final predictive model")

  fit <- combss(
    d$x, d$y, family = "gaussian", k = 2,
    lambda_refit = 0.1, Niter = 1, verbose = FALSE
  )
  expect_error(predict(fit, d$x[1:2, -1, drop = FALSE]), "expects 5")
})

test_that("named prediction columns must keep their training order", {
  d <- make_linear_data(n = 40, p = 5)
  colnames(d$x) <- letters[1:5]
  fit <- combss(
    d$x, d$y, family = "gaussian", k = 2,
    lambda_refit = 0.1, Niter = 1, verbose = FALSE
  )
  expect_error(
    predict(fit, d$x[1:2, c(2, 1, 3, 4, 5), drop = FALSE]),
    "exactly match"
  )
})

test_that("nested CV performs selection within outer training folds", {
  d <- make_linear_data(n = 36, p = 5)
  fit <- combss_cv(
    d$x, d$y,
    family = "gaussian",
    k_grid = c(1, 2),
    n_folds = 3,
    selection_rule = "1se",
    Niter = 1,
    lambda_refit = 0,
    seed = 9,
    verbose = FALSE
  )
  expect_s3_class(fit, "combss")
  expect_true(fit$best_k %in% c(1, 2))
  expect_equal(nrow(fit$outer_fold_results), 6)
  expect_true(all(fit$outer_fold_results$n_train < nrow(d$x)))
  expect_equal(fit$outer_cv_results$k, c(1, 2))
  expect_false(is.null(fit$final_model))
})

test_that("legacy lambda-grid CV is retained with a leakage warning", {
  d <- make_linear_data(n = 20, p = 5)
  legacy <- expect_warning(
    combss_cv(
      d$x, d$y,
      family = "gaussian",
      q = 1,
      lambda_grid = 0,
      Niter = 1,
      verbose = FALSE
    ),
    "deprecated"
  )
  expect_equal(legacy$best_lambda, 0)
  expect_equal(nrow(legacy$results), 1)
})
