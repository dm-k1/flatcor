## flatcor_brm(), the wrapper around brms::brm(). With empty = TRUE brms writes the
## Stan code without compiling or sampling. The Bayes factor
## tests fit their models with the wrapper

stan_code <- function(...) {
  fit <- flatcor_brm(..., data = mtcars, empty = TRUE)
  as.character(brms::stancode(fit))
}

test_that("flatcor_brm() gives brms the prior and the stanvars that go with it", {
  sigma_prior <- brms::set_prior("exponential(1)", class = "sigma")
  for (prior in c(
    "joint_partial_r",
    "independent_partial_r",
    "flat_r",
    "flat_r_squared"
  )) {
    stanvars <- if (prior == "independent_partial_r") {
      flatcor_stanvars_independent()
    } else {
      flatcor_stanvars_r_squared()
    }
    by_hand <- brms::make_stancode(
      mpg ~ wt + hp,
      data = mtcars,
      stanvars = stanvars,
      prior = flatcor_prior(prior) + sigma_prior
    )
    expect_identical(
      stan_code(mpg ~ wt + hp, prior = prior, other_priors = sigma_prior),
      as.character(by_hand)
    )
  }
  expect_identical(
    stan_code(mpg ~ wt),
    stan_code(mpg ~ wt, prior = "joint_partial_r")
  )
})

test_that("flatcor_brm() leaves the prior out of a model without predictors", {
  sigma_prior <- brms::set_prior("exponential(1)", class = "sigma")
  by_hand <- brms::make_stancode(mpg ~ 1, data = mtcars, prior = sigma_prior)
  expect_identical(
    stan_code(mpg ~ 1, other_priors = sigma_prior),
    as.character(by_hand)
  )
})
