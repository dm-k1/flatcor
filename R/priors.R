## =====================================================================
##  Four flat-correlation priors for brms
## =====================================================================
## brms puts its priors on coefficients. These four are about correlations.
## The help page below says what each of them is, ?flatcor_prior.
##
## There are two ways to make partial correlations, each with its own Stan code:
##
##   flatcor_stanvars_independent()   for independent_partial_r: each partial
##                                    correlation has its own flat prior
##   flatcor_stanvars_r_squared()     for joint_partial_r, flat_r and
##                                    flat_r_squared: a prior on R-squared,
##                                    which is then divided over the predictors.
##                                    They differ only in the shape of that
##                                    prior
##
## Both add the same conversion to brms's coefficients, to_b().
## flatcor_prior("flat_r") chooses the prior, flatcor_stanvars("flat_r") the
## Stan code. If the stanvars don't go with it,
## the model does not compile and the error names the function it needs.
##
## Both ways give partial_f = partial_r / sqrt(1 - partial_r^2), which is
## Cohen's f of one predictor, with its sign. Then b = sigma * partial_f /
## residual_sd, where residual_sd is the part of a predictor the others don't
## explain. Stan computes it from the predictors brms passes on, so a prior
## needs no data.
##
## The intercept and sigma have priors of their own, reference_priors(): a flat
## intercept and 1/sigma. flatcor_brm() uses them by default; brms::brm() uses
## its own defaults unless they are added. A model without predictors needs only
## these.

#' Flat-correlation priors for brms
#'
#' Give [brms::brm()] a prior and the stanvars that go with it.
#' `flatcor_prior()` is where you choose the prior, and `flatcor_stanvars()`
#' gives the Stan code for the same prior. It is one of two:
#'   - `flatcor_stanvars_independent()` for `"independent_partial_r"`, where
#'     each partial correlation has its own prior;
#'   - `flatcor_stanvars_r_squared()` for the other three, which are all a prior
#'     on R-squared. They differ in its shape.
#'
#' With the wrong one the model does not compile, and the error names the one
#' you need. The model has to be a linear regression with an intercept
#' (`family = gaussian()`) and only ordinary predictors. [brms::brm()] does not
#' check that: with another model it can run, with another prior than the one
#' asked for. [flatcor_brm()] does check it.
#'
#' `flatcor_prior()` is only about the predictors. In [brms::brm()] the
#' intercept and sigma keep brms's own priors, unless you add
#' [reference_priors()], the default of [flatcor_brm()], or a
#' [brms::set_prior()] of your own. A model without predictors (`y ~ 1`) has no
#' correlations, so it needs none of these functions, only the same priors on
#' the intercept and sigma.
#'
#' Besides the coefficients, the fit has the partial correlations, `partial_r`.
#' [partial_correlations()] gives them with the names of the predictors.
#' Stan makes them from `independent_partial_r`, or from `R_raw` and
#' `direction`.
#'
#' @param prior One of these, for k predictors:
#'   - `"joint_partial_r"`, the default: every valid correlation matrix of the
#'     outcome and the predictors equally likely. Each partial correlation is
#'     flat on (-1, 1) for any k, but linked to the others. R-squared ~
#'     Beta(k/2, 1), as `stan_lm()` in rstanarm with eta = 1.
#'   - `"independent_partial_r"`: each partial correlation flat on (-1, 1), not
#'     linked to the others. R-squared is whatever they imply.
#'   - `"flat_r"`: the multiple correlation R flat on (0, 1) for any k.
#'     R-squared ~ Beta(1/2, 1).
#'   - `"flat_r_squared"`: R-squared flat on (0, 1) for any k, Beta(1, 1).
#'
#'   All but `"independent_partial_r"` divide R-squared over the predictors in a
#'   uniform direction, so without a preference.
#' @return `flatcor_prior()` gives a brms prior, the others the Stan code that
#'   goes with it.
#' @family flat-correlation priors
#' @examples
#' \dontrun{
#' brms::brm(mpg ~ wt + hp, data = mtcars,
#'           prior = flatcor_prior("flat_r") + reference_priors(),
#'           stanvars = flatcor_stanvars("flat_r"))
#'
#' # with another prior on sigma, and brms's own on the intercept
#' brms::brm(mpg ~ wt + hp, data = mtcars,
#'           prior = flatcor_prior("flat_r") +
#'             brms::set_prior("exponential(1)", class = "sigma"),
#'           stanvars = flatcor_stanvars("flat_r"))
#' }
#' @export
flatcor_prior <- function(
  prior = c(
    "joint_partial_r",
    "independent_partial_r",
    "flat_r",
    "flat_r_squared"
  )
) {
  prior <- match.arg(prior)
  ## 0.5 * Kc and not Kc / 2.0: brms shortens that to Kc/2, which Stan rounds
  ## down
  partial_f <- switch(
    prior,
    independent_partial_r = "from_each(independent_partial_r)",
    joint_partial_r = "from_total(0.5 * Kc, R_raw, direction, root, residual_sd)",
    flat_r = "from_total(0.5, R_raw, direction, root, residual_sd)",
    flat_r_squared = "from_total(1, R_raw, direction, root, residual_sd)"
  )
  ## Equal to 1. It comes first, so with the wrong stanvars Stan's error is
  ## about this name
  stanvars <- if (prior == "independent_partial_r") {
    "independent"
  } else {
    "r_squared"
  }
  b <- paste0(
    "to_b(needs_flatcor_stanvars_",
    stanvars,
    "() * ",
    partial_f,
    ", residual_sd, sigma)"
  )
  brms::set_prior(paste0("constant(", b, ", broadcast = FALSE)"), class = "b")
}


## ---- The intercept and sigma ------------------------------------------

#' The priors on the intercept and sigma
#'
#' A flat prior on the intercept and 1/sigma on sigma, the default of
#' [flatcor_brm()]. Add them to [flatcor_prior()] when you call [brms::brm()]
#' yourself, and use them alone for a model without predictors.
#'
#' These are the priors that Jeffreys-Zellner-Siow Bayes factors have built in,
#' as in the BayesFactor package, and the ones flatcor is validated with. Only
#' the prior on the predictors then differs between the methods. They also put
#' no numbers from the data into the Stan code, which brms's defaults can do.
#'
#' Both priors are improper: they do not integrate to 1. A Bayes factor is still
#' defined if both models have them, because the unknown constant is then the
#' same in both and cancels. So give every model in a comparison the same
#' priors. Sampling from the prior (`sample_prior = "only"`) needs proper priors
#' instead.
#'
#' @return A brms prior.
#' @family flat-correlation priors
#' @examples
#' reference_priors()
#' \dontrun{
#' fit <- brms::brm(mpg ~ wt + hp, data = mtcars,
#'                  prior = flatcor_prior("flat_r") + reference_priors(),
#'                  stanvars = flatcor_stanvars("flat_r"),
#'                  save_pars = brms::save_pars(all = TRUE))
#' fit_without_predictors <- brms::brm(mpg ~ 1, data = mtcars,
#'                                     prior = reference_priors(),
#'                                     save_pars = brms::save_pars(all = TRUE))
#' brms::bayes_factor(fit, fit_without_predictors)
#' }
#' @export
reference_priors <- function() {
  ## the empty prior on sigma removes brms's default; the last line is 1/sigma
  brms::set_prior("", class = "Intercept") +
    brms::set_prior("", class = "sigma") +
    brms::set_prior("target += -log(sigma)", check = FALSE)
}


## ---- The two ways to make partial correlations ------------------------

#' @rdname flatcor_prior
#' @export
flatcor_stanvars <- function(
  prior = c(
    "joint_partial_r",
    "independent_partial_r",
    "flat_r",
    "flat_r_squared"
  )
) {
  prior <- match.arg(prior)
  if (prior == "independent_partial_r") {
    flatcor_stanvars_independent()
  } else {
    flatcor_stanvars_r_squared()
  }
}

## Every partial correlation is a parameter, flat on (-1, 1)
#' @rdname flatcor_prior
#' @export
flatcor_stanvars_independent <- function() {
  conversion_stanvars() +
    brms::stanvar(
      block = "functions",
      scode = "
  real needs_flatcor_stanvars_independent() { return 1; }
  vector from_each(vector independent_partial_r) {
    return independent_partial_r ./ sqrt(1 - square(independent_partial_r));
  }"
    ) +
    brms::stanvar(
      block = "parameters",
      scode = "
  vector<lower=-1, upper=1>[Kc] independent_partial_r;"
    ) +
    brms::stanvar(
      block = "model",
      scode = "
  target += -Kc * log2();  // density 1/2 for each"
    )
}

## R-squared ~ Beta(shape, 1), split over the predictors in a uniform direction.
## R_raw is flat, and R = R_raw^(1 / (2 * shape)) then has the right
## distribution. Only where `direction` points matters; its length is thrown
## away. Its density keeps the length near 1, because at 0 there is no
## direction, which gives divergent transitions.
## With one predictor the direction is only a sign, so R_raw itself gets the
## sign. `direction` then does nothing. It still has one element, because
## brms::bayes_factor() cannot handle a parameter without elements.
#' @rdname flatcor_prior
#' @export
flatcor_stanvars_r_squared <- function() {
  conversion_stanvars() +
    brms::stanvar(
      block = "functions",
      scode = "
  real needs_flatcor_stanvars_r_squared() { return 1; }
  vector from_total(real shape, real R_raw, vector direction, matrix root, vector residual_sd) {
    int K = rows(residual_sd);
    real R = (R_raw < 0 ? -1 : 1) * pow(abs(R_raw), 1 / (2 * shape));
    vector[K] unit_direction = rep_vector(1, K);
    if (K > 1) unit_direction = inv(norm2(direction)) * direction;
    return R / sqrt(1 - square(R)) * residual_sd .* (root * unit_direction);
  }
  real length_density(real r, real rc, array[] real theta, array[] real x_r, array[] int K) {
    return exp((K[1] - 1) * log(r) - 0.5 * square((r - 1) / 0.1));
  }"
    ) +
    brms::stanvar(
      block = "tdata",
      position = "end",
      scode = "
  // what makes the density of direction integrate to 1: sphere surface times length
  real log_direction_constant = log2() + Kc / 2.0 * log(pi()) - lgamma(Kc / 2.0)
    + log(integrate_1d(length_density, 0, positive_infinity(), {0.0}, {0.0}, {Kc}, 1e-10));"
    ) +
    brms::stanvar(
      block = "parameters",
      scode = "
  real<lower=(Kc > 1 ? 0 : -1), upper=1> R_raw;
  vector[Kc] direction;  // only where it points matters; its length is thrown away"
    ) +
    brms::stanvar(
      block = "model",
      scode = "
  if (Kc > 1) target += -0.5 * square((norm2(direction) - 1) / 0.1) - log_direction_constant;
  else target += -log2() + std_normal_lpdf(direction);  // R_raw flat on (-1, 1), direction unused"
    )
}


## ---- The conversion ---------------------------------------------------

## From partial_f to b, and from b back to the partial correlations for the
## user. root * root' is the inverse covariance of the predictors; residual_sd
## is 1 / sqrt of its diagonal.
## `b = 1 * b` changes nothing if brms got flatcor_prior(). It does not compile
## if it didn't, because b is then a parameter of its own and the prior would
## silently do nothing.
## It comes first in both stanvars, so that a model without predictors stops at
## `root`, where the comment says what to do.
## Neither this code nor from_total() divides a vector or matrix by a number:
## rstan 2.39 does not compile that on Linux (stan-dev/rstan issue 1204).
conversion_stanvars <- function() {
  brms::stanvar(
    block = "functions",
    scode = "
  vector to_b(vector partial_f, vector residual_sd, real sigma) {
    return sigma * partial_f ./ residual_sd;
  }"
  ) +
    brms::stanvar(
      block = "tdata",
      position = "end",
      scode = "
  // An error on the next line? A model without predictors needs no stanvars
  matrix[Kc, Kc] root = sqrt(N) * inverse(qr_thin_R(Xc));
  vector[Kc] residual_sd;
  for (j in 1:Kc) residual_sd[j] = 1 / norm2(root[j]);"
    ) +
    brms::stanvar(
      block = "tparameters",
      position = "end",
      scode = "
  // An error on the next line? Then brm() also needs prior = flatcor_prior(...)
  b = 1 * b;"
    ) +
    brms::stanvar(
      block = "genquant",
      scode = "
  vector[Kc] partial_f = b .* residual_sd / sigma;
  vector[Kc] partial_r = partial_f ./ sqrt(1 + square(partial_f));"
    )
}
