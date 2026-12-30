#' flatcor: objective Bayes for linear regression with flat correlations
#'
#' Define what's possible, not what you expect. With one predictor, Jeffreys'
#' flat correlation is the only choice; with several, not everything can stay
#' flat. So there are four priors, side by side: `"joint_partial_r"` (the
#' default), `"independent_partial_r"`, `"flat_r"` and `"flat_r_squared"`.
#' [flatcor_prior()] says what each of them is.
#'
#' [flatcor_brm()] fits a model with one of them in brms, and
#' [partial_correlations()] gives the partial correlations of that fit.
#' [flatcor_prior()] and [flatcor_stanvars()] give the priors to [brms::brm()]
#' directly.
#' [draw_coefficients_from_prior()] draws from the same priors in R, without
#' Stan. The validation of the priors is at
#' \url{https://github.com/dm-k1/flatcor-simulation-studies}.
#'
#' @importFrom stats rnorm runif
#' @keywords internal
"_PACKAGE"
