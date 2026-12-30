#' Fit a brms regression with a flat-correlation prior
#'
#' [brms::brm()] with the prior of [flatcor_prior()] and the stanvars that go
#' with it. A model without predictors (`y ~ 1`) has no correlations, so there
#' the flat-correlation prior is left out. The priors on the intercept and sigma
#' stay, so that the two models of a Bayes factor share them.
#'
#' The result is a brms fit, so everything brms does with a fit works, and
#' [partial_correlations()] gives the partial correlation of each predictor.
#' `update(fit, newdata = )` fits the same model to other data without compiling
#' it again. `update()` refuses the same models as `flatcor_brm()`, also for a
#' fit that was saved, but only when flatcor is loaded: use `library(flatcor)`
#' first.
#'
#' @param formula,data The model and its data, as in [brms::brm()]. The model
#'   has to be a linear regression with an intercept: `family = gaussian()`, and
#'   only ordinary predictors, so no group-level effects, smooths, `weights()`,
#'   `se()` or other special terms. No predictor can be a combination of the
#'   others, and the predictors cannot explain the outcome completely.
#' @inheritParams flatcor_prior
#' @param other_priors Priors for the intercept and sigma. The default,
#'   [reference_priors()], is a flat intercept and 1/sigma. Your own, from
#'   [brms::set_prior()], replace both: with only a prior on sigma, the
#'   intercept gets brms's default. `NULL` gives brms's defaults for both. brms
#'   makes those from the data, and `update(fit, newdata = )` keeps the ones
#'   made from the first data. The default of `other_priors` is improper, so
#'   `sample_prior = "only"` needs proper ones.
#' @param save_pars Which parameters to keep. The default keeps all of them,
#'   which [brms::bayes_factor()] needs.
#' @param ... Anything else for [brms::brm()], such as `iter`, `cores` or
#'   `backend`. Not `fit`: brms then ignores the prior. With `file`, brms
#'   gives back the fit in that file. flatcor stops when that one has another
#'   flatcor prior, but does not notice another formula, other data or other
#'   `other_priors`: use `file_refit = "on_change"` for that.
#' @return A `brmsfit`, which also has the class `flatcor_fit`.
#' @family flat-correlation priors
#' @examples
#' \dontrun{
#' fit <- flatcor_brm(mpg ~ wt + hp, data = mtcars, prior = "flat_r")
#' partial_correlations(fit)
#'
#' # a Bayes factor needs about ten times the draws of an estimate
#' fit <- flatcor_brm(mpg ~ wt + hp, data = mtcars, prior = "flat_r",
#'                    iter = 11000, warmup = 1000)
#' fit_without_hp <- flatcor_brm(mpg ~ wt, data = mtcars, prior = "flat_r",
#'                               iter = 11000, warmup = 1000)
#' brms::bayes_factor(fit, fit_without_hp)
#' }
#' @export
flatcor_brm <- function(
  formula,
  data,
  prior = c(
    "joint_partial_r",
    "independent_partial_r",
    "flat_r",
    "flat_r_squared"
  ),
  other_priors = reference_priors(),
  save_pars = brms::save_pars(all = TRUE),
  ...
) {
  check_prior_names(prior, other_priors)
  prior <- match.arg(prior)
  arguments <- arguments_for_brm(...)
  check_formula(formula)
  check_family(formula, arguments$family)
  check_no_earlier_fit(arguments$fit)
  parameters <- parameter_classes(formula, data)
  prior_only <- identical(arguments$sample_prior, "only")
  check_model(formula, data, parameters, prior_only)
  has_predictors <- "b" %in% parameters
  if (has_predictors) {
    all_priors <- c(flatcor_prior(prior), other_priors)
    stanvars <- flatcor_stanvars(prior)
  } else {
    all_priors <- other_priors
    stanvars <- NULL
  }
  fit <- brms::brm(
    formula,
    data = data,
    prior = all_priors,
    stanvars = stanvars,
    save_pars = save_pars,
    ...
  )
  if (has_predictors) {
    check_prior_of_fit(fit, flatcor_prior(prior))
  }
  as_flatcor_fit(fit)
}

## Still a brmsfit, with an update() of its own
as_flatcor_fit <- function(fit) {
  class(fit) <- unique(c("flatcor_fit", class(fit)))
  fit
}

## brms's update() keeps the prior and the Stan code for any new model, so the
## new model needs the same checks. brms makes the fit itself
#' @importFrom stats update
#' @export
# brms calls it `formula.` too
# nolint next: object_name_linter.
update.flatcor_fit <- function(object, formula., newdata = NULL, ...) {
  arguments <- list(...)
  family <- arguments$family
  if (!is.null(family)) {
    check_family(y ~ 1, family)
  }
  formula <- object$formula
  if (!missing(formula.) && !is.null(formula.)) {
    check_family(formula., family)
    formula <- update(formula, brms::brmsformula(formula.))
  }
  check_formula(formula)
  data <- if (is.null(newdata)) object$data else newdata
  parameters <- parameter_classes(formula, data)
  sample_prior <- arguments$sample_prior
  if (is.null(sample_prior)) {
    sample_prior <- attr(object$prior, "sample_prior")
  }
  check_model(formula, data, parameters, identical(sample_prior, "only"))
  had_predictors <- "b" %in% object$prior$class
  if (("b" %in% parameters) != had_predictors) {
    stop(
      "update() cannot go from a model without predictors to one with ",
      "predictors, or back. Use flatcor_brm() for the new model.",
      call. = FALSE
    )
  }
  fit <- NextMethod()
  if (had_predictors) {
    # as in brms, a new prior on the slopes goes before the one of the fit
    priors <- rbind(arguments$prior, object$prior)
    check_prior_of_fit(fit, priors[priors$class == "b", ][1, ])
  }
  as_flatcor_fit(fit)
}

## What is in `...`, under the names brm() gives it: it also accepts a shortened
## name, or none
arguments_for_brm <- function(...) {
  filled_in <- list(
    formula = NULL,
    data = NULL,
    prior = NULL,
    stanvars = NULL,
    save_pars = NULL
  )
  as.list(match.call(brms::brm, as.call(c(quote(brm), filled_in, list(...)))))
}

## In brm() `prior` is an object, here it is a name
check_prior_names <- function(prior, other_priors) {
  if (brms::is.brmsprior(prior)) {
    stop(
      "`prior` is the name of one of flatcor's priors, such as \"flat_r\". ",
      "Priors for the intercept and sigma go in `other_priors`.",
      call. = FALSE
    )
  }
  if ("b" %in% other_priors$class) {
    stop(
      "`other_priors` is for the intercept and sigma. The predictors get their ",
      "prior from `prior`.",
      call. = FALSE
    )
  }
}

## The classes of parameters that brms gives this model, such as "b" and "sigma"
parameter_classes <- function(formula, data) {
  unique(brms::default_prior(formula, data = data)$class)
}

check_model <- function(formula, data, parameters, prior_only) {
  check_only_ordinary_terms(formula, parameters)
  for_stan <- brms::standata(formula, data = data)
  if ("b" %in% parameters) {
    check_no_combinations(for_stan$X)
  }
  if (!prior_only) {
    offset <- if (is.null(for_stan$offsets)) 0 else for_stan$offsets
    check_outcome(as.vector(for_stan$Y) - as.vector(offset), for_stan$X)
  }
}

## With these models the Stan code compiles too, but the coefficients then have
## another prior than the one that was asked for

## These need a check of their own: brms stops at some of them, but with an
## error about something else
check_formula <- function(formula) {
  outcome <- if (inherits(formula, "formula")) formula else formula$formula
  if (
    brms::is.mvbrmsformula(formula) || "mvbind" %in% all.names(outcome[[2]])
  ) {
    stop("flatcor's priors are for one outcome at a time.", call. = FALSE)
  }
  if (isTRUE(attr(brms::brmsformula(formula)$formula, "nl"))) {
    stop(
      "flatcor's priors are for linear regression, not for a non-linear ",
      "formula (nl = TRUE).",
      call. = FALSE
    )
  }
  correlated <- brms::brmsterms(formula)$dpars$mu$ac
  if (!is.null(correlated)) {
    stop_special_terms(attr(stats::terms(correlated), "term.labels"))
  }
}

## As in brms, the family in the formula goes before the one of brm()
check_family <- function(formula, family) {
  family_in_formula <- brms::brmsformula(formula)$family
  if (!is.null(family_in_formula)) {
    family <- family_in_formula
  }
  if (is.null(family)) {
    return(invisible())
  }
  family <- brms::brmsformula(y ~ 1, family = family)$family
  if (family$family != "gaussian" || family$link != "identity") {
    stop(
      "flatcor's priors are for linear regression, family = gaussian(), not ",
      family$family,
      "(link = \"",
      family$link,
      "\").",
      call. = FALSE
    )
  }
}

## What stands next to the outcome, such as weights(), has no class of its own.
## residual_sd then does not belong to the data as the model sees them, or, with
## se(), sigma is 0. subset() only chooses rows.
check_only_ordinary_terms <- function(formula, parameters) {
  special <- setdiff(parameters, c("b", "Intercept", "sigma"))
  beside_outcome <- setdiff(names(brms::brmsterms(formula)$adforms), "subset")
  if (length(beside_outcome) > 0) {
    special <- c(special, paste0(beside_outcome, "()"))
  }
  if (length(special) > 0) {
    stop_special_terms(special)
  }
  if (!"Intercept" %in% parameters) {
    stop(
      "The model needs an intercept that brms can centre: write y ~ x, ",
      "without 0 or -1.",
      call. = FALSE
    )
  }
}

stop_special_terms <- function(special) {
  stop(
    "flatcor's priors are for linear regression with only ordinary ",
    "predictors, not with group-level effects, smooths or other special ",
    "terms. This model also has: ",
    paste(special, collapse = ", "),
    ".",
    call. = FALSE
  )
}

## Then a predictor has no part of its own, and so no partial correlation
check_no_combinations <- function(design) {
  predictors <- design[, colnames(design) != "Intercept", drop = FALSE]
  centred <- scale(predictors, scale = FALSE)
  if (qr(centred)$rank < ncol(centred)) {
    stop(
      "A predictor is constant or a combination of the others, or there are ",
      "too few observations for this many predictors.",
      call. = FALSE
    )
  }
}

## Without noise there is no proper posterior: sigma goes to 0, and the chains
## never agree. A few observations always fit exactly. The priors on R-squared
## can still be used then, up to two observations more than predictors.
check_outcome <- function(outcome, design) {
  centred <- outcome - mean(outcome)
  spread <- sqrt(sum(centred^2))
  constant <- spread <= 1e-12 * sqrt(sum(outcome^2))
  noise <- sqrt(sum(qr.resid(qr(design), centred)^2))
  enough_observations <- length(outcome) - ncol(design) >= 2
  explained <- enough_observations && noise <= 1e-9 * spread
  if (constant || explained) {
    stop(
      "The outcome has no noise: it is constant, or the predictors explain it ",
      "completely. Then sigma cannot be estimated.",
      call. = FALSE
    )
  }
}

## brm() then takes the model and the data of that fit, and ignores the prior
check_no_earlier_fit <- function(fit) {
  if (brms::is.brmsfit(fit)) {
    stop(
      "With `fit`, brm() ignores the prior and the data. Use ",
      "update(fit, newdata = ) for the same model with other data.",
      call. = FALSE
    )
  }
}

## With `file`, brm() gives back the fit in that file, whatever its prior is
check_prior_of_fit <- function(fit, asked) {
  if (!asked$prior %in% fit$prior$prior) {
    stop(
      "The fit in `file` has another prior than the one asked for. Use another ",
      "file, or file_refit = \"on_change\".",
      call. = FALSE
    )
  }
}
