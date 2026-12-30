## The priors as a recipe in R, draw_coefficients_from_prior(): each prior is
## what its name says, and brms samples the same prior

## k = 3 predictors correlated 0.6
correlated_three <- matrix(0.6, 3, 3)
diag(correlated_three) <- 1

## the largest difference between two distributions, 0 to 1; `reference` is a
## second sample or the name of a distribution function
distance <- function(draws, reference, ...) {
  suppressWarnings(ks.test(draws, reference, ...)$statistic)
}

test_that("R-squared is Beta(k/2, 1), Beta(1/2, 1) or flat, for any number of predictors", {
  withr::local_seed(1)
  for (covariance in list(matrix(1), correlated_three, diag(10))) {
    shapes <- c(
      joint_partial_r = ncol(covariance) / 2,
      flat_r = 1 / 2,
      flat_r_squared = 1
    )
    for (prior in names(shapes)) {
      draws <- draw_coefficients_from_prior(50000, covariance, prior = prior)
      f_squared <- rowSums((draws %*% covariance) * draws)
      expect_lt(
        distance(f_squared / (1 + f_squared), "pbeta", shapes[[prior]], 1),
        0.01
      )
    }
  }
})

test_that("each partial correlation is flat from -1 to 1", {
  withr::local_seed(2)
  expect_flat <- function(covariance, prior) {
    partial_r <- attr(
      draw_coefficients_from_prior(50000, covariance, prior = prior),
      "partial_r"
    )
    expect_equal(dim(partial_r), c(50000, ncol(covariance)))
    for (column in seq_len(ncol(covariance))) {
      expect_lt(distance(partial_r[, column], "punif", -1, 1), 0.01)
    }
  }
  for (prior in c("independent_partial_r", "joint_partial_r")) {
    expect_flat(correlated_three, prior)
  }
  ## with one predictor, flat_r is the same prior as these two
  for (prior in c("independent_partial_r", "joint_partial_r", "flat_r")) {
    expect_flat(matrix(1), prior)
  }
})

test_that("the partial correlations are unlinked for independent, linked for joint", {
  withr::local_seed(12)
  independent <- attr(
    draw_coefficients_from_prior(
      1e5,
      correlated_three,
      prior = "independent_partial_r"
    ),
    "partial_r"
  )
  joint <- attr(
    draw_coefficients_from_prior(
      1e5,
      correlated_three,
      prior = "joint_partial_r"
    ),
    "partial_r"
  )
  ## the size of one effect says nothing about the size of another, or it does
  expect_lt(abs(cor(abs(independent[, 1]), abs(independent[, 2]))), 0.02)
  expect_gt(cor(abs(joint[, 1]), abs(joint[, 2])), 0.05)
})

## The partial correlation of y and x_j given the other predictors, read
## from the inverse of the covariance matrix of (y, x1 ... xk):
## -P[y, j] / sqrt(P[y, y] * P[j, j]). This checks the conversion
## b_j = rho_j / (s_j sqrt(1 - rho_j^2)) against a definition that does not use
## it.
textbook_partial_r <- function(b, predictor_covariance) {
  ## covariance of (y, x1 ... xk) with sigma = 1: Var(y) = b' Sigma b + 1
  with_y <- drop(predictor_covariance %*% b)
  covariance <- rbind(
    c(sum(b * with_y) + 1, with_y),
    cbind(with_y, predictor_covariance)
  )
  precision <- solve(covariance)
  unname(-precision[1, -1] / sqrt(precision[1, 1] * diag(precision)[-1]))
}

test_that("partial_r and R_squared belong to the coefficients, by the textbook definitions", {
  withr::local_seed(16)
  for (prior in all_priors) {
    draws <- draw_coefficients_from_prior(5, correlated_three, prior = prior)
    for (draw in 1:5) {
      b <- draws[draw, ]
      expect_equal(
        attr(draws, "partial_r")[draw, ],
        textbook_partial_r(b, correlated_three),
        tolerance = 1e-8
      )
      explained <- drop(b %*% correlated_three %*% b)
      expect_equal(attr(draws, "R_squared")[draw], explained / (explained + 1))
    }
  }
})

test_that("the default is joint_partial_r, and an unknown prior is refused", {
  withr::local_seed(1)
  by_default <- draw_coefficients_from_prior(10, diag(2))
  withr::local_seed(1)
  explicit <- draw_coefficients_from_prior(
    10,
    diag(2),
    prior = "joint_partial_r"
  )
  expect_equal(by_default, explicit)
  expect_error(
    draw_coefficients_from_prior(10, diag(2), prior = "uniform_correlations"),
    "should be one of"
  )
})

test_that("a matrix that is not a covariance is refused, with every prior", {
  # its correlations are each possible, but not together
  impossible <- matrix(c(1, 0.9, 0.9, 0.9, 1, -0.9, 0.9, -0.9, 1), 3)
  # in units that make the difference small next to the variance
  asymmetric <- matrix(c(1e8, 0, 1e3, 1), 2)
  wrong <- list(
    "symmetric" = matrix(c(1, 0, 0.9, 1), 2),
    "symmetric" = asymmetric,
    "positive definite" = impossible,
    "positive definite" = matrix(1, 2, 2),
    "larger than 0" = diag(c(1, -1)),
    "larger than 0" = diag(c(1, 0)),
    "missing or infinite" = matrix(c(1, NA, NA, 1), 2),
    "missing or infinite" = diag(c(1, Inf)),
    "square matrix" = matrix(1, 2, 3),
    "square matrix" = matrix("1"),
    "square matrix" = matrix(0, 0, 0),
    "matrix(variance)" = 2
  )
  for (prior in all_priors) {
    for (i in seq_along(wrong)) {
      expect_error(
        draw_coefficients_from_prior(10, wrong[[i]], prior = prior),
        names(wrong)[i],
        fixed = TRUE
      )
    }
  }
})

test_that("predictors in very different units, or almost the same, are accepted", {
  different_units <- diag(c(1e-3, 1e3)) %*%
    (diag(2) + 0.5) %*%
    diag(c(1e-3, 1e3))
  almost_the_same <- matrix(c(1, 1 - 1e-6, 1 - 1e-6, 1), 2)
  rounded <- diag(2) + matrix(c(0, 1e-14, 0, 0), 2)
  for (covariance in list(different_units, almost_the_same, rounded)) {
    expect_no_error(draw_coefficients_from_prior(10, covariance))
  }
})

test_that("the draws have the names of the predictors", {
  covariance <- matrix(c(4, 1, 1, 1), 2)
  named <- covariance
  dimnames(named) <- list(c("wt", "hp"), c("wt", "hp"))
  for (prior in all_priors) {
    draw <- function(covariance) {
      withr::local_seed(1)
      draw_coefficients_from_prior(5, covariance, prior)
    }
    draws <- draw(named)
    expect_identical(colnames(draws), c("wt", "hp"))
    expect_identical(colnames(attr(draws, "partial_r")), c("wt", "hp"))
    expect_null(colnames(draw(covariance)))
    expect_equal(draws, draw(covariance), ignore_attr = TRUE)
  }
})

test_that("number_of_draws must be one whole number", {
  for (wrong in list(2.5, -1, NA_real_, Inf, c(10, 20), "10", NULL)) {
    expect_error(draw_coefficients_from_prior(wrong, diag(2)), "whole number")
  }
  expect_equal(dim(draw_coefficients_from_prior(1, diag(2))), c(1, 2))
})

test_that("a rounding difference in the covariance gives the same draws", {
  # as between two processors. With equal variances and correlations,
  # eigenvectors would turn completely
  rounding <- matrix(c(0, 1, -2, 1, 0, 3, -2, 3, 0), 3) * 1e-15
  for (prior in all_priors) {
    withr::local_seed(4)
    draws <- draw_coefficients_from_prior(5, diag(3), prior = prior)
    withr::local_seed(4)
    again <- draw_coefficients_from_prior(5, diag(3) + rounding, prior = prior)
    expect_equal(again, draws, tolerance = 1e-10)
  }
})

test_that("brms, sampling the prior only, gives the draws of the recipe", {
  skip_without_cmdstan()
  skip_if_cores_limited()
  withr::local_seed(15)
  ## three predictors, because with two joint_partial_r and flat_r_squared are
  ## the same prior. They are correlated, the second on a scale 100 times larger
  predictors <- matrix(rnorm(200 * 3), 200) %*% chol(correlated_three)
  predictors[, 2] <- 100 * predictors[, 2] + 7
  data <- data.frame(y = rnorm(200), predictors)
  covariance <- crossprod(scale(predictors, scale = FALSE)) / 200
  for (prior in all_priors) {
    fit <- brms::brm(
      y ~ X1 + X2 + X3,
      data = data,
      prior = flatcor_prior(prior),
      stanvars = stanvars_for(prior),
      sample_prior = "only",
      backend = "cmdstanr",
      chains = 4,
      cores = 4,
      iter = 3500,
      warmup = 1000,
      seed = 1,
      refresh = 0,
      silent = 2
    )
    ## the coefficients in units of the noise, as the recipe draws them
    draws <- as.data.frame(fit)
    scaled_b <- as.matrix(draws[, c("b_X1", "b_X2", "b_X3")]) / draws$sigma
    f_squared <- rowSums((scaled_b %*% covariance) * scaled_b)
    recipe <- draw_coefficients_from_prior(1e5, covariance, prior = prior)
    ## the sampler's draws are autocorrelated, so the distance is allowed some
    ## room
    for (j in 1:3) {
      expect_lt(distance(scaled_b[, j], recipe[, j]), 0.05)
    }
    expect_lt(
      distance(f_squared / (1 + f_squared), attr(recipe, "R_squared")),
      0.05
    )
    ## the partial correlations that the fit reports belong to its coefficients
    for (draw in 1:5) {
      expect_equal(
        unlist(draws[draw, paste0("partial_r[", 1:3, "]")]),
        textbook_partial_r(scaled_b[draw, ], covariance),
        tolerance = 1e-4,
        ignore_attr = TRUE
      )
    }
  }
})
