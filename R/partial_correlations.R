#' The partial correlation of each predictor
#'
#' The partial correlations of the outcome with each predictor, with the names
#' of the predictors. In the fit itself they are `partial_r[1]`, `partial_r[2]`
#' and so on, in the order of [brms::fixef()].
#'
#' @param fit A fit from [flatcor_brm()], or from [brms::brm()] with
#'   [flatcor_prior()].
#' @param summary With `FALSE` all posterior draws instead of a summary.
#' @param robust With `TRUE` the median and the median absolute deviation
#'   instead of the mean and the standard deviation.
#' @param probs The quantiles in the summary.
#' @return As [brms::fixef()]: a matrix with a row per predictor and the columns
#'   `Estimate`, `Est.Error` and the quantiles. With `summary = FALSE` a matrix
#'   with a row per draw and a column per predictor.
#' @family flat-correlation priors
#' @examples
#' \dontrun{
#' fit <- flatcor_brm(mpg ~ wt + hp, data = mtcars, prior = "flat_r")
#' partial_correlations(fit)
#' hist(partial_correlations(fit, summary = FALSE)[, "wt"])
#' }
#' @export
partial_correlations <- function(
  fit,
  summary = TRUE,
  robust = FALSE,
  probs = c(0.025, 0.975)
) {
  if (!brms::is.brmsfit(fit) || !"partial_r[1]" %in% brms::variables(fit)) {
    stop(
      "`fit` must be a model with predictors, from flatcor_brm() or with ",
      "flatcor_prior().",
      call. = FALSE
    )
  }
  draws <- as.matrix(fit, variable = "partial_r")
  # the same order as in the Stan code, which leaves out the intercept
  colnames(draws) <- setdiff(colnames(brms::standata(fit)$X), "Intercept")
  if (summary) {
    brms::posterior_summary(draws, probs = probs, robust = robust)
  } else {
    draws
  }
}
