## flatcor_brm(), the wrapper around brms::brm(). With empty = TRUE brms writes the
## Stan code without compiling or sampling. The Bayes factor
## tests fit their models with the wrapper

stan_code <- function(..., data = mtcars) {
  fit <- flatcor_brm(..., data = data, empty = TRUE)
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

test_that("the default is a flat intercept and 1/sigma, with and without predictors", {
  flat_and_one_over_sigma <- brms::set_prior("", class = "Intercept") +
    brms::set_prior("", class = "sigma") +
    brms::set_prior("target += -log(sigma)", check = FALSE)
  with_predictors <- brms::make_stancode(
    mpg ~ wt + hp,
    data = mtcars,
    prior = flatcor_prior("flat_r") + flat_and_one_over_sigma,
    stanvars = flatcor_stanvars_r_squared()
  )
  expect_identical(
    stan_code(mpg ~ wt + hp, prior = "flat_r"),
    as.character(with_predictors)
  )
  without_predictors <- brms::make_stancode(
    mpg ~ 1,
    data = mtcars,
    prior = flat_and_one_over_sigma
  )
  expect_identical(stan_code(mpg ~ 1), as.character(without_predictors))
  ## 1/sigma is there, and nothing else on the intercept or sigma
  for (code in list(stan_code(mpg ~ wt + hp), stan_code(mpg ~ 1))) {
    expect_match(code, "target += -log(sigma);", fixed = TRUE)
    expect_no_match(code, "lprior \\+= .*(Intercept|sigma) \\|")
  }
})

test_that("by default the Stan code does not change with the data", {
  other_data <- transform(mtcars, mpg = 100 * mpg + 7, wt = 10 * wt)[1:20, ]
  for (formula in list(mpg ~ wt + hp, mpg ~ 1)) {
    expect_identical(
      stan_code(formula, data = other_data),
      stan_code(formula)
    )
    ## brms's defaults do change with these data, so the test can fail
    expect_false(identical(
      stan_code(formula, data = other_data, other_priors = NULL),
      stan_code(formula, other_priors = NULL)
    ))
  }
})

test_that("other_priors replaces the whole default, and NULL gives brms's defaults", {
  with_predictors <- brms::make_stancode(
    mpg ~ wt + hp,
    data = mtcars,
    prior = flatcor_prior("flat_r"),
    stanvars = flatcor_stanvars_r_squared()
  )
  expect_identical(
    stan_code(mpg ~ wt + hp, prior = "flat_r", other_priors = NULL),
    as.character(with_predictors)
  )
  expect_identical(
    stan_code(mpg ~ 1, other_priors = NULL),
    as.character(brms::make_stancode(mpg ~ 1, data = mtcars))
  )
  ## with only a prior on sigma, the intercept gets brms's default
  only_sigma <- stan_code(
    mpg ~ wt,
    other_priors = brms::set_prior("exponential(1)", class = "sigma")
  )
  expect_match(only_sigma, "student_t_lpdf(Intercept |", fixed = TRUE)
  expect_no_match(only_sigma, "-log(sigma)", fixed = TRUE)
})
