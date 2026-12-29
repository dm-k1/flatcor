#' Draw regression coefficients from a flat-correlation prior
#'
#' Draws from the priors of [flatcor_prior()] directly in R, without Stan or
#' data. Use it to see what a prior implies, or to simulate from it.
#'
#' The coefficients are in units of the residual standard deviation (sigma = 1).
#'
#' `"joint_partial_r"`, `"flat_r"` and `"flat_r_squared"` draw
#' R-squared ~ Beta(a, 1), with a = k/2, 1/2 and 1 for k predictors. It is divided
#' over the predictors in a direction that is uniform in explained variance.
#'
#' `"independent_partial_r"` draws each partial correlation from Uniform(-1, 1).
#' The R-squared this implies depends on the predictor covariance.
#'
#' @param number_of_draws Number of draws.
#' @param predictor_covariance Covariance matrix of the predictors.
#' @inheritParams flatcor_prior
#' @return A matrix with a row per draw and a column per predictor. Attribute
#'   `"partial_r"` is a matrix of the same size with the partial correlations,
#'   and `"R_squared"` a vector with the R-squared of each draw.
#' @family flat-correlation priors
#' @examples
#' draws <- draw_coefficients_from_prior(1000, diag(3), prior = "flat_r")
#' hist(sqrt(attr(draws, "R_squared")))
#' hist(attr(draws, "partial_r")[, 1])
#' @export
draw_coefficients_from_prior <- function(
  number_of_draws,
  predictor_covariance,
  prior = c(
    "joint_partial_r",
    "independent_partial_r",
    "flat_r",
    "flat_r_squared"
  )
) {
  prior <- match.arg(prior)
  k <- ncol(predictor_covariance)
  coefficients <- switch(
    prior,
    independent_partial_r = draw_from_each(
      number_of_draws,
      predictor_covariance
    ),
    joint_partial_r = draw_from_total(
      number_of_draws,
      predictor_covariance,
      shape = k / 2
    ),
    flat_r = draw_from_total(
      number_of_draws,
      predictor_covariance,
      shape = 1 / 2
    ),
    flat_r_squared = draw_from_total(
      number_of_draws,
      predictor_covariance,
      shape = 1
    )
  )
  partial_f <- sweep(coefficients, 2, residual_sd(predictor_covariance), "*")
  f_squared <- explained_variance(coefficients, predictor_covariance)
  structure(
    coefficients,
    partial_r = partial_f / sqrt(1 + partial_f^2),
    R_squared = f_squared / (1 + f_squared)
  )
}

## Each partial correlation flat, on its own
draw_from_each <- function(number_of_draws, predictor_covariance) {
  k <- ncol(predictor_covariance)
  partial_r <- matrix(runif(number_of_draws * k, min = -1, max = 1), ncol = k)
  partial_f <- partial_r / sqrt(1 - partial_r^2)
  sweep(partial_f, 2, residual_sd(predictor_covariance), "/")
}

## R-squared ~ Beta(shape, 1), divided over the predictors in a uniform direction
draw_from_total <- function(number_of_draws, predictor_covariance, shape) {
  k <- ncol(predictor_covariance)
  r_squared <- runif(number_of_draws)^(1 / shape)
  # normal draws with covariance solve(predictor_covariance). With Cholesky and not
  # eigenvectors: their signs, and so the draws of a seed, can differ per computer
  independent <- matrix(rnorm(number_of_draws * k), ncol = k)
  direction <- t(backsolve(chol(predictor_covariance), t(independent)))
  f_squared <- r_squared / (1 - r_squared)
  direction *
    sqrt(f_squared / explained_variance(direction, predictor_covariance))
}

## The part of each predictor that the others don't explain
residual_sd <- function(predictor_covariance) {
  1 / sqrt(diag(solve(predictor_covariance)))
}

## b' Sigma b for each row of coefficients; with sigma = 1 this is Cohen's f-squared
explained_variance <- function(coefficients, predictor_covariance) {
  rowSums((coefficients %*% predictor_covariance) * coefficients)
}
