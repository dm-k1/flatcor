# flatcor (development version)

- The README starts with what the package does, and says what it does not do.

# flatcor 0.6.0

- Breaking change: `flatcor_brm()` stops with a model that its priors are not made
  for. These models ran, but with a prior that was not the one asked for, or
  without a proper posterior:
  - another family or link, group-level effects, smooths and other special terms;
  - `weights()`, `trunc()`, `cens()` or `mi()` next to the outcome;
  - no intercept;
  - a predictor that is a combination of the others;
  - an outcome without noise: it is constant, or the predictors explain it
    completely.
- Breaking change: `update()` of a fit from `flatcor_brm()` stops with the same
  models, and when it would add predictors to a model without any. For this the
  fit has the class `flatcor_fit` on top of `brmsfit`.
- Breaking change: `flatcor_brm()` and `update()` stop when `fit` or `file` would
  give back a fit with another flatcor prior than the one asked for.
- Breaking change: `draw_coefficients_from_prior()` stops when
  `predictor_covariance` is not a covariance matrix or `number_of_draws` is not a
  whole number. An asymmetric matrix gave wrong draws without an error, and an
  impossible one could give `NaN`. Correct input gives the same draws as before.
- New: `partial_correlations()` gives the partial correlations of a fit, with the
  names of the predictors.
- New: `flatcor_stanvars("flat_r")` gives the stanvars that go with a prior, for use
  with `brms::brm()`. The two functions it chooses from still work.
- `draw_coefficients_from_prior()` gives its draws the column names of
  `predictor_covariance`.
- Clearer errors for a prior in the wrong argument, several outcomes, a non-linear
  formula and terms that need `data2`.

# flatcor 0.5.0

- flatcor is now a plug-in for brms. `flatcor_prior()` gives `brms::brm()` the
  prior, and `flatcor_stanvars_independent()` or `flatcor_stanvars_r_squared()`
  the Stan code that goes with it. `flatcor_brm()` is `brms::brm()` with both
  filled in.
- `flatcor_brm()` now gives the intercept a flat prior and sigma 1/sigma by
  default, instead of brms's defaults. The new function `reference_priors()`
  returns these two priors, for use with `brms::brm()`. Estimates and Bayes
  factors change slightly, most in small samples. `other_priors = NULL` gives
  the old behaviour back. `sample_prior = "only"` now needs proper
  `other_priors`, because the default is improper.
- flatcor's own Stan model is removed, with everything built on it:
  `fit_regression()` and its print, `loo()` and `pp_check()` methods,
  `compile_stan_model()`, `flatcor_model()`, `flatcor_density()`,
  `flatcor_stan_file()` and `flatcor_stan_data()`. Use `flatcor_brm()` and the
  methods of brms fits.
- `prior_labels()` is removed.
- `bayes_factor_models()` is removed. Fit the models with `flatcor_brm()` and
  compare them with `brms::bayes_factor()`.
- `draw_coefficients_from_prior()` no longer gives a message when it uses the
  default prior. Its draws have the attributes `partial_r` and `R_squared`;
  `f_squared` and `direction` are removed.
- `draw_coefficients_from_prior()` gives the same draws for a seed on every
  computer, up to rounding. For three of the priors they could have another
  sign, depending on the processor. A seed now gives other draws than before.
  flatcor no longer needs MASS.
- The prior `"flat_partial_r"` is renamed `"joint_partial_r"` (no alias:
  `"flat_partial_r"` is now an unknown prior). It is one prior over all valid
  correlation matrices of the outcome and predictors; each partial
  correlation is flat on its own, but they are linked. The default is
  `"joint_partial_r"`.
- New prior `"independent_partial_r"`: each predictor's partial correlation
  with the outcome gets its own flat prior on (-1, 1), not linked to the
  others (joint density 2^-k). R-squared is then whatever they imply. With
  one predictor it is the same as `"joint_partial_r"` and `"flat_r"`.
  `draw_coefficients_from_prior()` supports it, and now also attaches
  `partial_r` (each coefficient's partial correlation) for all priors.

# flatcor 0.4.0

- Everything flatcor computes comes out; nothing that would be there without
  its wrappers goes missing because of them.
  - `bayes_factor_models()` returns `$models$a` and `$models$b`: each model's
    log marginal likelihood and its own error, bridge sampling's method,
    iterations and error measures, the sampler's diagnostics per chain
    (divergent transitions, maximum tree depth hits, E-BFMI, step size, mean
    leapfrog steps, seconds of warmup and sampling), a summary of every Stan
    variable (mean, median, sd, mad, quantiles, R-hat, bulk and tail ESS),
    the seconds of sampling and bridge sampling, the seed and n. The seed
    used comes out as `$seed`, also when it was drawn. `keep_fits = TRUE`
    adds the Stan fits (read into memory), bridge sampling's objects and the
    data Stan got. The Bayes factor itself is unchanged.
  - `fit_regression()` adds `$fit` (the backend's fit with every Stan
    variable, such as R, f and the direction), `$sampler`, `$seconds`,
    `$seed`, `$backend` and `$stan_data`.
  - `draw_coefficients_from_prior()` attaches the drawn `R_squared`,
    `f_squared` and `direction` to its matrix as attributes.
  - With cmdstanr, each fit's CSV files and data file are deleted once the
    fit is read into memory; they used to stay in R's temporary folder until
    the session ended, which filled the disk of long-running sessions. Draws
    and results are unchanged. `$output_files()` now names files that are
    gone, so `$cmdstan_diagnose()` and `$cmdstan_summary()` no longer work
    on a flatcor fit.

# flatcor 0.3.0

One Stan model now does everything, for all three priors: the posterior, and
the Bayes factor between two models. No Bayes factor is computed by a formula
of the package's own any more.

- The model and its log density are public and built once.
  - `flatcor_model()` is the Stan model for sampling and `flatcor_density()`
    is the model's log density for the Bayes factors. Both are built once and
    kept as files in a cache folder (flatcor's user cache folder,
    `options(flatcor.cache = )` or `cache =`, with a folder per flatcor
    version), so every later R session or process finds them. A simulation
    can build them before its workers start; a lock keeps simultaneous builds
    apart. `fit_regression()` takes `model =`, and `bayes_factor_models()`
    takes `model =` and `density =`; without them the functions build their
    own. `compile_stan_model()` stays as a wrapper of `flatcor_model()`.
  - With cmdstanr, bridge sampling takes the log density from BridgeStan (the
    bridgestan R package, from r-multiverse; the first build also downloads
    BridgeStan's C++ sources to `~/.bridgestan`) instead of cmdstanr's model
    methods, which had to be built again in every R session (about 45 s).
    With rstan, bridge sampling still takes the log density from rstan's fit.
    The Bayes factors are identical to those from the model methods.
  - `flatcor_stan_file()` and `flatcor_stan_data()` show what Stan is given.
- `bayes_factor_models(formula_a, formula_b, data)` takes the two models as
  formulas, like `fit_regression()`, instead of fitted model objects: nothing
  was ever taken from those but the predictors and outcome. Both models use
  the rows with no missing value in any variable of either formula.
- `seed` now makes a Bayes factor fully reproducible: it seeds Stan and also
  R's random numbers that bridge sampling uses. Without `seed`, the seed is
  drawn from R's random numbers, so `set.seed()` beforehand does the same.
- The Stan model draws `log_lik` and `y_rep` (N numbers per draw each) only
  for `fit_regression()`, which needs them for `loo()` and `pp_check()`; a
  Bayes factor fit skips them (data `per_observation`). At n = 5000 with the
  default draws they took about 4.5 GB on disk and 3.2 GB in memory per
  model, enough to crash a worker.
- No more "proposal rejected" messages from Stan. A long trajectory now and
  then overshoots into a region of practically zero probability, where R
  rounded to 1 (an infinite f) or sigma to 0 or infinity, and a density
  function stopped with an error that Stan printed before rejecting the
  proposal. Such proposals now get log density -infinity instead, which
  Stan rejects the same way without a message: the draws and divergent
  transitions are identical to before, bit for bit.
- A Bayes factor no longer fails after flatcor is reloaded in the same R
  session ("Model methods cannot be used with a pre-compiled Stan
  executable"): the version of the model with methods is compiled afresh
  once per loaded package.
- The README's examples live in `inst/examples/quick_start.R`, which
  `README.Rmd` reads in; the help pages' examples run whenever CmdStan is
  installed (no longer `\dontrun`). The checks run both on every push.
- The default backend is cmdstanr only when CmdStan itself is installed;
  with just the cmdstanr R package it is rstan (before, fitting stopped with
  "CmdStan path has not been set yet").
- rstan and cmdstanr cannot both be used for Bayes factors in one R session;
  the help says so, and the tests run rstan in its own R process.
- `bayes_factor_models()` fits each model with the chosen prior and estimates
  its marginal likelihood by bridge sampling (bridgesampling, now imported);
  the Bayes factor is their ratio. It returns a `flatcor_bayes_factor` with
  the Bayes factor, its log, bridgesampling's approximate error of the log,
  both log marginal likelihoods and each fit's divergent transitions. By
  default each model gets 4 chains of 10,000 draws (ten times those for
  estimation, as the bridgesampling authors advise for testing); `seed`,
  `method = "warp3"` and the sampler settings can be set. It needs Stan
  (cmdstanr or rstan).
- A model with no predictors (`y ~ 1`) is the intercept-only model: the
  Stan model now accepts K = 0.
- The Stan model keeps every normalising constant (`target +=` throughout, the
  2a of R's density and the constant of the direction's density), as bridge
  sampling needs.
- Removed `log_bayes_factor_vs_intercept_only()` and the likelihood ratio code
  behind it: it went wrong with many predictors (about 90 or more), at
  near-perfect fits with few observations and at very strong evidence.
- Removed the support curves (`support_per_partial_correlation()`,
  `support_per_partial_r_squared()`, `support_regions()`): they use no prior,
  and ran on the same likelihood ratio code.
- The compiled Stan model is kept in a folder per flatcor version, so an
  executable from another version is never reused. Bayes factors need the
  model's log density as well, which cmdstanr can only provide in the R
  session that compiled the model: that version was compiled once per session,
  into the session's temporary folder. (From 0.3 on, BridgeStan provides the
  log density instead; see above.)
- The help pages and the package description no longer say that the
  validation recommends flat partial r: the validation is being redone, and
  the default stays flat partial r.
- `stats::dt()` and other unused functions are no longer imported; ggplot2 is
  no longer suggested.

# flatcor 0.2.0

flatcor now does two things, the same way for all three priors: the Bayes
factor between two models, and the posterior.

- Removed `log_bayes_factor_conditional()`, the conditional test of one
  coefficient or term. It is a Bayes factor of one model only under flat
  partial r (it equals the Savage–Dickey ratio of the full model); under flat
  R and flat R-squared it is not, so it cannot be the test for all three.
- Removed `bayes_factor_per_term()`. The evidence for a term is the model with
  it against the model without it: `bayes_factor_models(full, reduced)`.
- The support curves (`support_per_partial_correlation()`,
  `support_per_partial_r_squared()`, `support_regions()`) stay. They use no
  prior, so they are the same under all three priors; their help pages no
  longer refer to the conditional test.
- One route computes the whole-model Bayes factor for all three priors: the
  likelihood ratio of the model's columns against none, averaged over
  R-squared ~ Beta(a, 1) by `integrate()` over log f, centred on the peak (as
  BayesFactor computes its regression Bayes factor over log g). Only a
  differs between the priors. It replaces three prior-specific closed forms,
  which had grid errors of up to 3e-5 (flat R) and 5e-4 (flat R-squared at
  n = 10^6); against adaptive integration of flat partial r's g-prior form
  the new route is within 2e-7 on 174 settings. It is slower: about 0.2 s
  per Bayes factor with more than one predictor (10 ms with one).
- The likelihood ratio behind the support curves and the Bayes factors moved
  to `R/likelihood.R`. Its inner integral now starts at zero and uses
  Simpson's rule, which keeps it smooth with one residual degree of freedom
  (within 6e-8 of the exact hypergeometric series), and `besselI()` is only
  called where its value is used (it is slow at large arguments).

# flatcor 0.1.2

- `log_bayes_factor_conditional()` with `prior = "flat_r"` or
  `"flat_r_squared"` stopped with an error when the partial correlation was
  so near 1 that every effect on its grid exceeded f = 100 (for example
  r = .99999 with n = 1000). It now works.
- With few residual degrees of freedom (n - k < 10) and a partial correlation
  near 1, the conditional test's grid missed the broad tail of the likelihood
  ratio, an error of up to 0.02 on the log scale. It now adds a wide grid,
  as the whole-model test already did; the error is below about 3e-4.
- `bayes_factor_models()` and `bayes_factor_per_term()` stop with a clear
  message for a model without an intercept (before, `bayes_factor_models()`
  dropped the first predictor and returned a wrong Bayes factor).
- `bayes_factor_per_term(test = "joint")` works with a tibble.
- `pp_check()` no longer fails when `ndraws` exceeds the number of draws.

# flatcor 0.1.1

- With one predictor, the Stan model now samples the size of R on (0, 1) and
  marginalises its sign (the likelihood averaged over both signs; the sign is
  drawn in generated quantities). Before, it sampled a signed R on (-1, 1),
  and under `flat_r_squared` the density |R| vanishes at R = 0: the sampler
  then had to cross a zero of the density whenever the sign changed, which
  gave divergent transitions. The prior and the posterior are unchanged (the
  same distributions); `R`, `f` and `b` are now generated quantities, and the
  sampled parameters are `R_magnitude` and, with several predictors, `z`.
- `log_bayes_factor_vs_intercept_only()` documents its precision at
  astronomical evidence (a relative error of about 5e-7 when the log Bayes
  factor is about 5.8 million).
- Comments and help pages point to the reorganised validation repository
  (https://github.com/dm-k1/flatcor-simulation-studies).

# flatcor 0.1.0

- First release: the three priors (flat partial r, flat R, flat R-squared),
  Bayes factors between linear models, the conditional test per term, and
  estimation with Stan.
