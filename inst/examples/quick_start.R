## The examples of flatcor's README (README.Rmd reads this file in), run by
## the package's checks (.github/workflows/check.yml) on every push.
library(flatcor)

## two models with the same prior, fitted with brms
library(brms)
fit_a <- flatcor_brm(mpg ~ wt + hp, data = mtcars, prior = "flat_r",
                     iter = 11000, warmup = 1000, backend = "cmdstanr", seed = 1)
fit_b <- flatcor_brm(mpg ~ wt, data = mtcars, prior = "flat_r",
                     iter = 11000, warmup = 1000, backend = "cmdstanr", seed = 1)

## the Bayes factor between them
bayes_factor(fit_a, fit_b)

## estimation: the coefficients, and each one's partial correlation
fit_a
posterior_summary(fit_a, variable = "partial_r")
loo(fit_a)
pp_check(fit_a)
