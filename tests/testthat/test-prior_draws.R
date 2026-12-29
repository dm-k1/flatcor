## The priors as a recipe in R, draw_coefficients_from_prior(): each prior is what
## its name says, and brms samples the same prior

all_priors <- c(
  "independent_partial_r",
  "joint_partial_r",
  "flat_r",
  "flat_r_squared"
)

## k = 3 predictors correlated 0.6
correlated_three <- matrix(0.6, 3, 3)
diag(correlated_three) <- 1

## the largest difference between two distributions, 0 to 1; `reference` is a
## second sample or the name of a distribution function
distance <- function(draws, reference, ...) {
  suppressWarnings(ks.test(draws, reference, ...)$statistic)
}

test_that("R-squared is Beta(k/2, 1), Beta(1/2, 1) or flat, for any number of predictors", {
  set.seed(1)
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
  set.seed(2)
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
  set.seed(12)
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

test_that("partial_r is each coefficient's partial correlation, by the textbook definition", {
  ## The partial correlation of y and x_j given the other predictors, read
  ## from the inverse of the covariance matrix of (y, x1 ... xk):
  ## -P[y, j] / sqrt(P[y, y] * P[j, j]). This checks the conversion
  ## b_j = rho_j / (s_j sqrt(1 - rho_j^2)) against a definition that does not use it.
  set.seed(16)
  for (prior in all_priors) {
    draws <- draw_coefficients_from_prior(5, correlated_three, prior = prior)
    for (draw in 1:5) {
      b <- draws[draw, ]
      ## covariance of (y, x1 ... xk) with sigma = 1: Var(y) = b' Sigma b + 1
      covariance <- rbind(
        c(sum(b * (correlated_three %*% b)) + 1, b %*% correlated_three),
        cbind(correlated_three %*% b, correlated_three)
      )
      precision <- solve(covariance)
      textbook <- -precision[1, -1] /
        sqrt(precision[1, 1] * diag(precision)[-1])
      expect_equal(attr(draws, "partial_r")[draw, ], textbook, tolerance = 1e-8)
    }
  }
})

test_that("R_squared is the R-squared that the coefficients give", {
  set.seed(3)
  for (prior in all_priors) {
    draws <- draw_coefficients_from_prior(5, correlated_three, prior = prior)
    for (draw in 1:5) {
      explained <- drop(draws[draw, ] %*% correlated_three %*% draws[draw, ])
      expect_equal(attr(draws, "R_squared")[draw], explained / (explained + 1))
    }
  }
})

test_that("the default is joint_partial_r, and an unknown prior is refused", {
  set.seed(1)
  by_default <- draw_coefficients_from_prior(10, diag(2))
  set.seed(1)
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

test_that("a rounding difference in the covariance gives the same draws", {
  # as between two processors. With equal variances and correlations, eigenvectors
  # would turn completely
  rounding <- matrix(c(0, 1, -2, 1, 0, 3, -2, 3, 0), 3) * 1e-15
  for (prior in all_priors) {
    set.seed(4)
    draws <- draw_coefficients_from_prior(5, diag(3), prior = prior)
    set.seed(4)
    again <- draw_coefficients_from_prior(5, diag(3) + rounding, prior = prior)
    expect_equal(again, draws, tolerance = 1e-10)
  }
})

test_that("brms, sampling the prior only, gives the draws of the recipe", {
  skip_without_cmdstan()
  skip_if_cores_limited()
  set.seed(15)
  ## correlated predictors, the second on a scale 100 times larger
  predictors <- matrix(rnorm(200 * 2), 200) %*%
    chol(matrix(c(1, 0.6, 0.6, 1), 2))
  predictors[, 2] <- 100 * predictors[, 2] + 7
  data <- data.frame(y = rnorm(200), x1 = predictors[, 1], x2 = predictors[, 2])
  covariance <- crossprod(scale(predictors, scale = FALSE)) / 200
  for (prior in all_priors) {
    stanvars <- if (prior == "independent_partial_r") {
      flatcor_stanvars_independent()
    } else {
      flatcor_stanvars_r_squared()
    }
    fit <- brms::brm(
      y ~ x1 + x2,
      data = data,
      prior = flatcor_prior(prior),
      stanvars = stanvars,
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
    scaled_b <- as.matrix(draws[, c("b_x1", "b_x2")]) / draws$sigma
    f_squared <- rowSums((scaled_b %*% covariance) * scaled_b)
    recipe <- draw_coefficients_from_prior(1e5, covariance, prior = prior)
    ## the sampler's draws are autocorrelated, so the distance is allowed some room
    expect_lt(distance(scaled_b[, 1], recipe[, 1]), 0.05)
    expect_lt(distance(scaled_b[, 2], recipe[, 2]), 0.05)
    expect_lt(
      distance(f_squared / (1 + f_squared), attr(recipe, "R_squared")),
      0.05
    )
  }
})
