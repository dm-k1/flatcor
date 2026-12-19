## =====================================================================
##  Example: flatcor on one dataset, start to finish
##  Estimation, then Bayes factors for model comparisons, with the four
##  priors side by side: independent_partial_r, joint_partial_r (the default),
##  flat_r and flat_r_squared. The models are fitted with brms.
##  The validation: https://github.com/dm-k1/flatcor-simulation-studies
## =====================================================================
library(brms)
library(flatcor)   # install once: remotes::install_github("dm-k1/flatcor")

## ---- 1. Data ---------------------------------------------------------
## Three correlated predictors (x1 and x2 matter, x3 doesn't) and one
## unrelated extra predictor x4 for a non-nested comparison.
set.seed(42)
sample_size <- 60
predictor_correlations <- matrix(0.4, nrow = 3, ncol = 3)
diag(predictor_correlations) <- 1
predictor_values <- matrix(rnorm(sample_size * 3), sample_size) %*% chol(predictor_correlations)
my_data <- data.frame(x1 = predictor_values[, 1],
                      x2 = predictor_values[, 2],
                      x3 = predictor_values[, 3])
my_data$y  <- 0.3 * my_data$x1 + 0.2 * my_data$x2 + rnorm(sample_size)
my_data$x4 <- rnorm(sample_size)

## ---- 2. Estimation ---------------------------------------------------
## iter and save_pars are for the Bayes factors of section 3; for estimation
## alone brm()'s defaults do
fit_model <- function(formula, prior) {
  ## a model without predictors has no partial correlations, so no flatcor prior
  has_predictors <- length(attr(terms(formula), "term.labels")) > 0
  stanvars <- if (prior == "independent_partial_r") {
    flatcor_stanvars_independent()
  } else {
    flatcor_stanvars_r_squared()
  }
  brm(formula, data = my_data, backend = "cmdstanr", seed = 1, refresh = 0,
      prior = if (has_predictors) flatcor_prior(prior),
      stanvars = if (has_predictors) stanvars,
      iter = 11000, warmup = 1000, save_pars = save_pars(all = TRUE))
}
## The same model with each prior
priors <- c("independent_partial_r", "joint_partial_r", "flat_r", "flat_r_squared")
full_models <- lapply(setNames(priors, priors), function(prior) {
  fit_model(y ~ x1 + x2 + x3, prior)
})
full <- full_models$joint_partial_r
full                                      # estimates, intervals, Rhat, ESS
posterior_summary(full, variable = "partial_r")   # the partial correlations
loo(full)                                 # leave-one-out cross-validation
pp_check(full)                            # posterior predictive check
mcmc_plot(full, type = "trace")           # trace plots

## The four priors side by side: at n = 60 with three predictors each prior
## pulls the estimates toward zero, by a different amount
sapply(full_models, function(fit) fixef(fit)[c("x1", "x2", "x3"), "Estimate"])

## ---- 3. Comparing models ------------------------------------------
## add_criterion() estimates a model's marginal likelihood by bridge sampling
## and keeps it, and bayes_factor() compares any two models
full_models <- lapply(full_models, add_criterion, "marglik", silent = TRUE)
full <- full_models$joint_partial_r
# evidence for x1
bayes_factor(full, fit_model(y ~ x2 + x3, "joint_partial_r"))
# non-nested
bayes_factor(full, fit_model(y ~ x4, "joint_partial_r"))
# against the intercept-only model
bayes_factor(full, fit_model(y ~ 1, "joint_partial_r"))

## Evidence for each predictor under each prior: the model with it against
## the model without it
without <- list(x1 = y ~ x2 + x3, x2 = y ~ x1 + x3, x3 = y ~ x1 + x2)
priors_by_predictor <- sapply(priors, function(prior) {
  sapply(without, function(formula) {
    bayes_factor(full_models[[prior]], fit_model(formula, prior))$bf
  })
})
priors_by_predictor   # BF10 per predictor (rows) and prior (columns)

## The Monte Carlo error of the log marginal likelihood, approximated
bridgesampling::error_measures(bridge_sampler(full))

## ---- 4. Comparison with the default (JZS / JASP) --------------------
## Optional; needs the BayesFactor package
if (requireNamespace("BayesFactor", quietly = TRUE)) {
  default_bf_x1 <- BayesFactor::lmBF(y ~ x1 + x2 + x3, data = my_data) /
    BayesFactor::lmBF(y ~ x2 + x3, data = my_data)
  print(default_bf_x1)
}
