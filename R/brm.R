#' Fit a brms regression with a flat-correlation prior
#'
#' [brms::brm()] with the prior of [flatcor_prior()] and the stanvars that go
#' with it. A model without predictors (`y ~ 1`) has no correlations, so there
#' the flat-correlation prior is left out.
#'
#' The result is an ordinary brms fit. `update(fit, newdata = )` fits the same
#' model to other data without compiling it again.
#'
#' @param formula,data The model and its data, as in [brms::brm()]. The model has
#'   to be a linear regression with an intercept.
#' @inheritParams flatcor_prior
#' @param other_priors Priors for the intercept and sigma, from
#'   [brms::set_prior()]. By default they are brms's own.
#' @param save_pars Which parameters to keep. The default keeps all of them, which
#'   [brms::bayes_factor()] needs.
#' @param ... Anything else for [brms::brm()], such as `iter`, `cores` or `backend`.
#' @return A `brmsfit`.
#' @examples
#' \dontrun{
#' fit <- flatcor_brm(mpg ~ wt + hp, data = mtcars, prior = "flat_r")
#' fit_without_hp <- flatcor_brm(mpg ~ wt, data = mtcars, prior = "flat_r")
#' brms::bayes_factor(fit, fit_without_hp)
#' }
#' @export
flatcor_brm <- function(formula, data,
                        prior = c("joint_partial_r", "independent_partial_r",
                                  "flat_r", "flat_r_squared"),
                        other_priors = NULL,
                        save_pars = brms::save_pars(all = TRUE), ...) {
  prior <- match.arg(prior)
  has_predictors <- "b" %in% brms::default_prior(formula, data = data)$class
  if (has_predictors) {
    all_priors <- c(flatcor_prior(prior), other_priors)
    stanvars <- switch(prior,
      independent_partial_r = flatcor_stanvars_independent(),
      flatcor_stanvars_r_squared()
    )
  } else {
    all_priors <- other_priors
    stanvars <- NULL
  }
  brms::brm(formula, data = data, prior = all_priors, stanvars = stanvars,
            save_pars = save_pars, ...)
}
