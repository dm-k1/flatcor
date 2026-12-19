## The Bayes factors the priors give in brms, against independent references
## (helper-references.R). The marginal likelihoods come from brms::bridge_sampler(),
## as in brms::bayes_factor(). The models are fitted with rstan: bridge sampling
## goes through rstan, so a fit from cmdstanr would be compiled a second time.

example_data <- local({
  set.seed(42)
  correlations <- matrix(0.4, 3, 3)
  diag(correlations) <- 1
  predictors <- matrix(rnorm(40 * 3), 40) %*% chol(correlations)
  data <- data.frame(x1 = predictors[, 1], x2 = predictors[, 2], x3 = predictors[, 3])
  data$y <- 0.4 * data$x1 + 0.2 * data$x2 + rnorm(40)
  data
})

## The references assume a flat prior on the intercept and 1/sigma on sigma
reference_priors <- brms::set_prior("", class = "Intercept") +
  brms::set_prior("", class = "sigma") +
  brms::set_prior("target += -log(sigma)", check = FALSE)

sample_model <- function(formula, ...) {
  brms::brm(formula, data = example_data, ..., backend = "rstan", chains = 4, iter = 6000,
            warmup = 1000, seed = 1, refresh = 0, silent = 2,
            save_pars = brms::save_pars(all = TRUE))
}
fit_without_predictors <- function() sample_model(y ~ 1, prior = reference_priors)
fit_with_prior <- function(formula, prior) {
  stanvars <- if (prior == "independent_partial_r") flatcor_stanvars_independent() else
    flatcor_stanvars_r_squared()
  sample_model(formula, prior = flatcor_prior(prior) + reference_priors, stanvars = stanvars)
}

log_marginal_likelihood <- function(fit) {
  set.seed(1)
  bridge <- brms::bridge_sampler(fit, silent = TRUE)
  list(value = bridge$logml, error = bridgesampling::error_measures(bridge)$cv)
}

## an estimate agrees with a reference within its Monte Carlo error: 5 times
## bridgesampling's approximate error (which can be optimistic), and at least
## 0.02 on the log scale
expect_within_error <- function(estimate, reference, error) {
  expect_lt(abs(estimate - reference), max(5 * error, 0.02))
}

test_that("the Bayes factor of each R-squared prior matches its reference", {
  skip_without_rstan()
  n <- nrow(example_data)
  r_squared <- summary(lm(y ~ x1 + x2 + x3, example_data))$r.squared
  ## three predictors, so that the shapes of the priors, k/2, 1/2 and 1, differ
  references <- c(
    joint_partial_r = log_bayes_factor_by_g_mixture(r_squared, n, 3, 3 / 2),
    flat_r          = log_bayes_factor_flat_r_by_directions(r_squared, n, 3),
    flat_r_squared  = log_bayes_factor_by_g_mixture(r_squared, n, 3, 1)
  )
  without_predictors <- log_marginal_likelihood(fit_without_predictors())
  for (prior in names(references)) {
    estimate <- log_marginal_likelihood(fit_with_prior(y ~ x1 + x2 + x3, prior))
    expect_within_error(estimate$value - without_predictors$value, references[[prior]],
                        sqrt(estimate$error^2 + without_predictors$error^2))
  }
})

test_that("with one predictor, independent_partial_r gives the marginal likelihood of flat_r", {
  skip_without_rstan()
  independent <- log_marginal_likelihood(fit_with_prior(y ~ x1, "independent_partial_r"))
  flat <- log_marginal_likelihood(fit_with_prior(y ~ x1, "flat_r"))
  expect_within_error(independent$value, flat$value, sqrt(independent$error^2 + flat$error^2))
})
