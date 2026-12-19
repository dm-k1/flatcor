<!-- README.md is made from README.Rmd: edit README.Rmd or
     inst/examples/quick_start.R, then run knitr::knit("README.Rmd") -->

# flatcor

Objective Bayes factors and estimation for linear regression, with priors
that extend Jeffreys' flat correlation to several predictors.

With one predictor, the natural objective prior is flat on the correlation.
With several, not every correlation-based quantity can be flat at once, so
the package offers four priors. One gives each partial correlation its own flat
prior; the other three are one family, *R*² ~ Beta(*a*, 1) with a uniform direction:

| `prior =`                    | *R*² prior    | Kept flat as predictors are added                          |
| ------------------------------ | ---------------- | ---------------------------------------------------------- |
| `"independent_partial_r"`  | whatever the partial correlations imply | each partial correlation, on its own (not linked to the others) |
| `"joint_partial_r"` (default) | Beta(*k*/2, 1) | each partial correlation (LKJ(1); `stan_lm` with η = 1) |
| `"flat_r"`                   | Beta(½, 1)      | the multiple correlation *R*                             |
| `"flat_r_squared"`           | Beta(1, 1)       | *R*²                                                    |

The priors plug into [brms](https://paulbuerkner.com/brms/), which fits the model
and gives the Bayes factor between any two linear models, by bridge sampling. The
default is joint flat partial r. The validation of the priors side by side
is in [dm-k1/flatcor-simulation-studies](https://github.com/dm-k1/flatcor-simulation-studies).
A paper with the argument for them is in preparation.

## Install

```r
remotes::install_github("dm-k1/flatcor")
```

brms needs Stan. It comes with rstan. The examples below sample with
[cmdstanr](https://mc-stan.org/cmdstanr/), which needs CmdStan installed; leave out
`backend = "cmdstanr"` to use rstan.

## Use with brms

`brms::brm()` takes the prior and the stanvars that go with it:

```r
brm(mpg ~ wt + hp, data = mtcars,
    prior = flatcor_prior("flat_r"), stanvars = flatcor_stanvars_r_squared())
```

The stanvars follow from what the prior is put on:

| `stanvars =`                       | The prior is on                                                  | `flatcor_prior()`                                     |
| ---------------------------------- | ---------------------------------------------------------------- | ----------------------------------------------------- |
| `flatcor_stanvars_independent()` | each partial correlation, on its own                             | `"independent_partial_r"`                           |
| `flatcor_stanvars_r_squared()`   | *R*², which is then divided over the predictors in a uniform direction | `"joint_partial_r"`, `"flat_r"`, `"flat_r_squared"` |

So `flatcor_stanvars_r_squared()` is not only for `"flat_r_squared"`: the three
priors differ in the shape of the prior on *R*², and `flatcor_prior()` sets that
shape. With the wrong stanvars the model does not compile, and the error names
the right ones, for example `needs_flatcor_stanvars_r_squared`.

A model without predictors has no partial correlations, so it takes neither:

```r
brm(mpg ~ 1, data = mtcars)
```

### Bayes factors

`brms::bayes_factor()` compares two fits (see the example under [Use](#use)). It
compiles each model again with rstan. For many comparisons, for example in a
simulation, `bayes_factor_fits()` from [dmk](https://github.com/dm-k1/dmk)
avoids that: copy it with `usethis::use_standalone("dm-k1/dmk", "bayes-factor")`.

## Use


``` r
library(flatcor)

## two models with the same prior, fitted with brms
library(brms)
fit_a <- brm(mpg ~ wt + hp, data = mtcars, backend = "cmdstanr", seed = 1,
             prior = flatcor_prior("flat_r"), stanvars = flatcor_stanvars_r_squared(),
             iter = 11000, warmup = 1000, save_pars = save_pars(all = TRUE))
fit_b <- brm(mpg ~ wt, data = mtcars, backend = "cmdstanr", seed = 1,
             prior = flatcor_prior("flat_r"), stanvars = flatcor_stanvars_r_squared(),
             iter = 11000, warmup = 1000, save_pars = save_pars(all = TRUE))

## the Bayes factor between them
bayes_factor(fit_a, fit_b)

## estimation: the coefficients, and each one's partial correlation
fit_a
posterior_summary(fit_a, variable = "partial_r")
loo(fit_a)
pp_check(fit_a)
```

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

## Tests

```r
devtools::test()
```

## License

MIT, D.M. Kloppenburg.
