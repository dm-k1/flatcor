<!-- README.md is made from README.Rmd: edit README.Rmd or
     inst/examples/quick_start.R, then install the package
     (for its citation) and run knitr::knit("README.Rmd") -->

# flatcor

<!-- badges: start -->
[![CI](https://github.com/dm-k1/flatcor/actions/workflows/ci.yaml/badge.svg)](https://github.com/dm-k1/flatcor/actions/workflows/ci.yaml)
[![Full check](https://github.com/dm-k1/flatcor/actions/workflows/R-CMD-check.yaml/badge.svg?branch=main)](https://github.com/dm-k1/flatcor/actions/workflows/R-CMD-check.yaml)
[![Codecov test coverage](https://codecov.io/gh/dm-k1/flatcor/graph/badge.svg)](https://app.codecov.io/gh/dm-k1/flatcor)
[![Lifecycle: experimental](https://img.shields.io/badge/lifecycle-experimental-orange.svg)](https://lifecycle.r-lib.org/articles/stages.html#experimental)
<!-- badges: end -->

flatcor adds four default priors for linear regression to
[brms](https://paulbuerkner.com/brms/). Use them to estimate effects, or to
compare models with a Bayes factor, when you have no earlier results to base a
prior on.

> This is a personal, experimental package, written for my own research.
> Anything in it can change without notice, so I don't recommend it for your own
> work yet.

The priors extend Jeffreys' flat correlation to several predictors. With one
predictor, the natural objective prior is flat on the correlation. With several,
not every correlation-based quantity can be flat at once, so the package offers
four priors. One gives each partial correlation its own flat prior; the other
three are one family, *R*² ~ Beta(*a*, 1) with a uniform direction:

| `prior =`                    | *R*² prior    | Kept flat as predictors are added                          |
| ------------------------------ | ---------------- | ---------------------------------------------------------- |
| `"independent_partial_r"`  | whatever the partial correlations imply | each partial correlation, on its own (not linked to the others) |
| `"joint_partial_r"` (default) | Beta(*k*/2, 1) | each partial correlation (LKJ(1); `stan_lm` with η = 1) |
| `"flat_r"`                   | Beta(½, 1)      | the multiple correlation *R*                             |
| `"flat_r_squared"`           | Beta(1, 1)       | *R*²                                                    |

brms fits the model and gives the Bayes factor between any two linear models, by
bridge sampling. The default is joint flat partial r. The validation of the
priors side by side is in
[dm-k1/flatcor-simulation-studies](https://github.com/dm-k1/flatcor-simulation-studies).
A paper with the argument for them is in preparation.

## Installation

From GitHub:

```r
# install.packages("pak")
pak::pak("dm-k1/flatcor")
```

brms needs Stan. It comes with rstan. The examples below sample with
[cmdstanr](https://mc-stan.org/cmdstanr/), which needs CmdStan installed; leave
out `backend = "cmdstanr"` to use rstan.

## Example

`flatcor_brm()` is `brms::brm()` with one of the four priors. It gives an
ordinary brms fit, so everything brms does with a fit works:


``` r
library(flatcor)

## two models with the same prior, fitted with brms
library(brms)
fit_a <- flatcor_brm(
  mpg ~ wt + hp,
  data = mtcars,
  prior = "flat_r",
  iter = 11000,
  warmup = 1000,
  backend = "cmdstanr",
  seed = 1
)
fit_b <- flatcor_brm(
  mpg ~ wt,
  data = mtcars,
  prior = "flat_r",
  iter = 11000,
  warmup = 1000,
  backend = "cmdstanr",
  seed = 1
)

## the Bayes factor between them
bayes_factor(fit_a, fit_b)

## estimation: the coefficients, and each one's partial correlation
fit_a
partial_correlations(fit_a)
loo(fit_a)
pp_check(fit_a)
```

The intercept gets a flat prior and sigma gets 1/sigma, as in the BayesFactor
package. `other_priors` replaces both; `other_priors = NULL` gives brms's own
defaults. Other arguments go to `brm()`.

A Bayes factor is an estimate with a Monte Carlo error.
`bridgesampling::error_measures(bridge_sampler(fit_a))` approximates it for one
model. That error can be optimistic; running again with other seeds shows the
spread directly. Following the bridgesampling authors, give each model ten times
the draws used for estimation. Models up to about 90 predictors stay within the
sizes they have shown it to work for.

A worked example on one dataset, start to finish:
`system.file("examples", "example.R", package = "flatcor")`.

`draw_coefficients_from_prior()` draws coefficients from the same priors in R,
without Stan, for example to plot a prior or to simulate from it.

### With `brm()` itself

`flatcor_brm()` fills in two arguments of `brm()`, the priors and the Stan code
that goes with them:

```r
brm(mpg ~ wt + hp, data = mtcars,
    prior = flatcor_prior("flat_r") + reference_priors(),
    stanvars = flatcor_stanvars("flat_r"))
```

Give both the same prior. `brm()` does not check whether the model is a linear
regression with only ordinary predictors, `flatcor_brm()` does.
`reference_priors()` is the flat intercept and 1/sigma; without it `brm()` uses
its own defaults. A model without predictors takes only
`prior = reference_priors()`.

## What it does not do

- It is only for linear regression with one outcome and ordinary predictors: no
  group-level effects, smooths or non-linear formulas, and no other family than
  `gaussian()`.
- The model needs an intercept, and more observations than it has predictors.
- It does not use what you already know about an effect. For that, give `brm()`
  a prior of your own.

## Citation


``` r
citation("flatcor")
```

```
To cite package 'flatcor' in publications use:

  Kloppenburg D (2026). _flatcor: Objective Bayes for Linear Regression
  with Flat Correlations_. R package version 0.6.0.9000,
  <https://github.com/dm-k1/flatcor>.

A BibTeX entry for LaTeX users is

  @Manual{,
    title = {flatcor: Objective Bayes for Linear Regression with Flat Correlations},
    author = {D.M. Kloppenburg},
    year = {2026},
    note = {R package version 0.6.0.9000},
    url = {https://github.com/dm-k1/flatcor},
  }
```

## AI statement

I used Claude (Claude Code) to help write, test and review the code and the
documentation. I checked and tested every change before it was merged.
