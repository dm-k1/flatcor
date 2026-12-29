# flatcor's tests

Each test file is named after the file in `R/` it tests. The sections below are
in the order to read them: first the priors' Stan code, then their draws, their
Bayes factors in brms, and the wrapper.

The four priors are `independent_partial_r`, `joint_partial_r` (the default),
`flat_r` and `flat_r_squared`.

## Where the tests run

| GitHub CI job | What it runs |
|---|---|
| `R-CMD-check` | R CMD check on Linux, Windows, Mac and the previous R, without the tests that fit a model (`helper-skips.R`). |
| `tests` | Every test, with CmdStan and rstan, and the coverage for Codecov. |

## Helpers

- `helper-references.R` gives references for the Bayes factor that share
  no code with the package. The prior is written as a mixture of g-priors
  and integrated with `integrate()`. `flat_r` uses a direction form, which
  is more precise when k is large.
- `helper-skips.R` decides when the tests that fit a model skip themselves.

## 1. `test-priors.R`: the Stan code for brms

Nothing is compiled or sampled here: Stan only checks the code.

| # | Test |
|---|---|
| 1.1 | every prior is valid Stan code with the stanvars that go with it |
| 1.2 | with the wrong stanvars, Stan's error names the function the prior needs |
| 1.3 | stanvars without flatcor_prior() do not compile, and the error says so |
| 1.4 | joint_partial_r is the default, and an unknown prior is refused |

## 2. `test-prior_draws.R`: the priors are what their names say

These use the recipe in R, `draw_coefficients_from_prior()`.

| # | Test |
|---|---|
| 2.1 | R-squared is Beta(k/2, 1), Beta(1/2, 1) or flat, for any number of predictors |
| 2.2 | each partial correlation is flat from -1 to 1 |
| 2.3 | the partial correlations are unlinked for independent, linked for joint |
| 2.4 | partial_r is each coefficient's partial correlation, by the textbook definition |
| 2.5 | R_squared is the R-squared that the coefficients give |
| 2.6 | the default is joint_partial_r, and an unknown prior is refused |
| 2.7 | a rounding difference in the covariance gives the same draws |
| 2.8 | brms, sampling the prior only, gives the draws of the recipe |

Test 2.4 takes the textbook partial correlation from the precision matrix of
(y, x). Test 2.8 links the recipe to the Stan code, for all four priors.

## 3. `test-priors_bayes_factor.R`: the priors' Bayes factors in brms

A wrong constant in the Stan code of a prior leaves the posterior as it is and
changes only the Bayes factor, so only these tests would find it. The marginal
likelihoods come from `brms::bridge_sampler()`, as in `brms::bayes_factor()`.

| # | Test |
|---|---|
| 3.1 | the Bayes factor of each R-squared prior matches its reference (not `independent_partial_r`, see below) |
| 3.2 | with one predictor, independent_partial_r gives the marginal likelihood of flat_r |

`independent_partial_r` has no closed-form R-squared for k > 1, so its Bayes
factor has no independent reference there (3.1). Its correctness rests on
four checks together:

- The Stan prior equals the recipe (2.8).
- The recipe equals the textbook partial correlation (2.4).
- Bridge sampling is the same code for every prior (3.1 for the others).
- With one predictor its marginal likelihood equals that of `flat_r` (3.2).

## 4. `test-brm.R`: the wrapper around `brms::brm()`

Nothing is compiled or sampled here. The Bayes factor tests
fit their models with the wrapper.

| # | Test |
|---|---|
| 4.1 | flatcor_brm() gives brms the prior and the stanvars that go with it |
| 4.2 | flatcor_brm() leaves the prior out of a model without predictors |
| 4.3 | the default is a flat intercept and 1/sigma, with and without predictors |
| 4.4 | by default the Stan code does not change with the data |
| 4.5 | other_priors replaces the whole default, and NULL gives brms's defaults |
