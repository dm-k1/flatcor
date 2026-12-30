## The Bayes factors the priors give in brms, against independent references
## (helper-references.R). The marginal likelihoods come from
## brms::bridge_sampler(), as in brms::bayes_factor(). The models are fitted
## with rstan: bridge sampling goes through rstan, so a fit from cmdstanr would
## be compiled a second time.

example_data <- local({
  withr::local_seed(42)
  correlations <- matrix(0.4, 3, 3)
  diag(correlations) <- 1
  predictors <- matrix(rnorm(40 * 3), 40) %*% chol(correlations)
  data <- data.frame(
    x1 = predictors[, 1],
    x2 = predictors[, 2],
    x3 = predictors[, 3]
  )
  data$y <- 0.4 * data$x1 + 0.2 * data$x2 + rnorm(40)
  data
})

## The references assume a flat prior on the intercept and 1/sigma on sigma,
## which is what reference_priors() gives
fit_model <- function(formula, prior = "joint_partial_r") {
  flatcor_brm(
    formula,
    example_data,
    prior,
    other_priors = reference_priors(),
    backend = "rstan",
    chains = 4,
    iter = 6000,
    warmup = 1000,
    seed = 1,
    refresh = 0,
    silent = 2
  )
}

log_marginal_likelihood <- function(fit) {
  withr::local_seed(1)
  bridge <- brms::bridge_sampler(fit, silent = TRUE)
  list(value = bridge$logml, error = bridgesampling::error_measures(bridge)$cv)
}

## an estimate agrees with a reference within its Monte Carlo error: 5 times
## bridgesampling's approximate error (which can be optimistic), and at least
## 0.02 on the log scale
expect_within_error <- function(estimate, reference, error) {
  expect_lt(abs(estimate - reference), max(5 * error, 0.02))
}

test_that("the Bayes factor of each prior matches its reference", {
  skip_without_rstan()
  without_predictors <- log_marginal_likelihood(fit_model(y ~ 1))
  expect_bayes_factor <- function(prior, formula, reference) {
    estimate <- log_marginal_likelihood(fit_model(formula, prior))
    expect_within_error(
      estimate$value - without_predictors$value,
      reference,
      sqrt(estimate$error^2 + without_predictors$error^2)
    )
  }
  r_squared <- function(formula) summary(lm(formula, example_data))$r.squared
  n <- nrow(example_data)

  ## three predictors, so that the shapes of the priors, k/2, 1/2 and 1, differ
  three <- y ~ x1 + x2 + x3
  expect_bayes_factor(
    "joint_partial_r",
    three,
    log_bayes_factor_by_g_mixture(r_squared(three), n, 3, 3 / 2)
  )
  expect_bayes_factor(
    "flat_r",
    three,
    log_bayes_factor_flat_r_by_directions(r_squared(three), n, 3)
  )
  expect_bayes_factor(
    "flat_r_squared",
    three,
    log_bayes_factor_by_g_mixture(r_squared(three), n, 3, 1)
  )

  expect_bayes_factor(
    "independent_partial_r",
    y ~ x1 + x2,
    with(example_data, log_bayes_factor_independent_two(y, x1, x2))
  )

  ## one predictor has Stan code of its own, and there these two are the same
  ## prior
  one <- y ~ x1
  flat_r_one <- log_bayes_factor_flat_r_by_directions(r_squared(one), n, 1)
  expect_bayes_factor("flat_r", one, flat_r_one)
  expect_bayes_factor("independent_partial_r", one, flat_r_one)
})
