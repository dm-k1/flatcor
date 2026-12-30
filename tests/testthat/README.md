# flatcor's tests

Each test file is named after the file in `R/` it tests. The sections below are
in the order to read them: first the priors' Stan code, then their draws, their
Bayes factors in brms, the wrapper, and the partial correlations of a fit.

The four priors are `independent_partial_r`, `joint_partial_r` (the default),
`flat_r` and `flat_r_squared`.

## Where the tests run

| GitHub CI job | What it runs |
|---|---|
| `R-CMD-check` | R CMD check on Linux, Windows, Mac and the previous R, without the tests that fit a model (`helper-skips.R`). |
| `tests` | Every test, with CmdStan and rstan, and the coverage for Codecov. |

## Helpers

- `helper-priors.R` has the names of the four priors and the stanvars that go
  with each.
- `helper-references.R` gives references for the Bayes factor that share
  no code with the package. The prior is written as a mixture of g-priors
  and integrated with `integrate()`. `flat_r` uses a direction form, which
  is more precise when k is large. `independent_partial_r` with two predictors is
  averaged over a grid of both partial correlations.
- `helper-skips.R` decides when the tests that fit a model skip themselves.

## 1. `test-priors.R`: the Stan code for brms

Nothing is compiled or sampled here: Stan only checks the code.

| # | Test |
|---|---|
| 1.1 | every prior is valid Stan code with the stanvars that go with it |
| 1.2 | with the wrong stanvars, Stan's error names the function the prior needs |
| 1.3 | stanvars without flatcor_prior() do not compile, and the error says so |
| 1.4 | reference_priors() is a flat intercept and 1/sigma, and nothing else |
| 1.5 | joint_partial_r is the default, and an unknown prior is refused |
| 1.6 | flatcor_stanvars() gives the stanvars that go with the prior |

## 2. `test-prior_draws.R`: the priors are what their names say

These use the recipe in R, `draw_coefficients_from_prior()`.

| # | Test |
|---|---|
| 2.1 | R-squared is Beta(k/2, 1), Beta(1/2, 1) or flat, for any number of predictors |
| 2.2 | each partial correlation is flat from -1 to 1 |
| 2.3 | the partial correlations are unlinked for independent, linked for joint |
| 2.4 | partial_r and R_squared belong to the coefficients, by the textbook definitions |
| 2.5 | the default is joint_partial_r, and an unknown prior is refused |
| 2.6 | a matrix that is not a covariance is refused, with every prior |
| 2.7 | predictors in very different units, or almost the same, are accepted |
| 2.8 | the draws have the names of the predictors |
| 2.9 | number_of_draws must be one whole number |
| 2.10 | a rounding difference in the covariance gives the same draws |
| 2.11 | brms, sampling the prior only, gives the draws of the recipe |

The textbook partial correlation comes from the precision matrix of (y, x). Test
2.11 links the recipe to the Stan code, for all four priors. It has three
predictors: with two, `joint_partial_r` and `flat_r_squared` are the same prior.

## 3. `test-priors_bayes_factor.R`: the priors' Bayes factors in brms

A wrong constant in the Stan code of a prior leaves the posterior as it is and
changes only the Bayes factor, so only these tests would find it. The marginal
likelihoods come from `brms::bridge_sampler()`, as in `brms::bayes_factor()`.

| # | Test |
|---|---|
| 3.1 | the Bayes factor of each prior matches its reference |

The priors on R-squared are tested with three predictors, where their shapes
differ, and `independent_partial_r` with two. One predictor has Stan code of its
own, and there `independent_partial_r` and `flat_r` are the same prior.

## 4. `test-brm.R`: the wrapper around `brms::brm()`

Nothing is compiled or sampled here. The Bayes factor tests
fit their models with the wrapper.

| # | Test |
|---|---|
| 4.1 | flatcor_brm() gives brms the prior and the stanvars that go with it |
| 4.2 | flatcor_brm() leaves the prior out of a model without predictors |
| 4.3 | reference_priors() is the default, with and without predictors |
| 4.4 | by default the Stan code does not change with the data |
| 4.5 | other_priors replaces the whole default, and NULL gives brms's defaults |
| 4.6 | a model that is not a linear regression is refused |
| 4.7 | a fit that is there already is not given back as another prior |
| 4.8 | update() refuses the same models as flatcor_brm() |
| 4.9 | update() gives the model that flatcor_brm() gives |
| 4.10 | update() does not give back a fit with another prior from a file |
| 4.11 | an outcome without noise is refused |
| 4.12 | a prior in the wrong argument is refused |
| 4.13 | a predictor without a part of its own is refused |
| 4.14 | ordinary terms are accepted |
| 4.15 | save_pars and other arguments go to brm() |

## 5. `test-partial_correlations.R`: the partial correlations of a fit

One short fit, with CmdStan.

| # | Test |
|---|---|
| 5.1 | each predictor gets its own partial correlation |
| 5.2 | a fit without partial correlations is refused |
