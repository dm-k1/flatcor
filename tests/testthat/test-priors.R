## flatcor_prior() and the stanvars (R/priors.R). These only check the Stan code
## that brms writes; nothing is compiled or sampled

## The error Stan gives for a regression with this prior and these stanvars
stan_error <- function(formula, ...) {
  code <- brms::make_stancode(formula, data = mtcars, ...)
  message <- tryCatch(
    {
      rstan::stanc(model_code = code)
      ""
    },
    error = conditionMessage
  )
  paste(message, collapse = "\n")
}

test_that("every prior is valid Stan code with the stanvars that go with it", {
  skip_if_not_installed("rstan")
  expect_identical(
    stan_error(
      mpg ~ wt + hp,
      prior = flatcor_prior("independent_partial_r"),
      stanvars = flatcor_stanvars_independent()
    ),
    ""
  )
  for (prior in c("joint_partial_r", "flat_r", "flat_r_squared")) {
    expect_identical(
      stan_error(
        mpg ~ wt + hp,
        prior = flatcor_prior(prior),
        stanvars = flatcor_stanvars_r_squared()
      ),
      ""
    )
  }
})

test_that("with the wrong stanvars, Stan's error names the function the prior needs", {
  skip_if_not_installed("rstan")
  expect_match(
    stan_error(
      mpg ~ wt,
      prior = flatcor_prior("flat_r"),
      stanvars = flatcor_stanvars_independent()
    ),
    "needs_flatcor_stanvars_r_squared"
  )
  expect_match(
    stan_error(
      mpg ~ wt,
      prior = flatcor_prior("independent_partial_r"),
      stanvars = flatcor_stanvars_r_squared()
    ),
    "needs_flatcor_stanvars_independent"
  )
})

test_that("stanvars without flatcor_prior() do not compile, and the error says so", {
  skip_if_not_installed("rstan")
  for (stanvars in list(
    flatcor_stanvars_independent(),
    flatcor_stanvars_r_squared()
  )) {
    expect_match(
      stan_error(mpg ~ wt, stanvars = stanvars),
      "prior = flatcor_prior",
      fixed = TRUE
    )
  }
})

test_that("joint_partial_r is the default, and an unknown prior is refused", {
  expect_equal(flatcor_prior(), flatcor_prior("joint_partial_r"))
  expect_error(flatcor_prior("flat_partial_r"), "should be one of")
})
