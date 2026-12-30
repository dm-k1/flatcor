## flatcor_brm(), the wrapper around brms::brm(). With empty = TRUE brms writes
## the Stan code without compiling or sampling. The Bayes factor
## tests fit their models with the wrapper

stan_code <- function(..., data = mtcars) {
  fit <- flatcor_brm(..., data = data, empty = TRUE)
  as.character(brms::stancode(fit))
}

test_that("flatcor_brm() gives brms the prior and the stanvars that go with it", {
  sigma_prior <- brms::set_prior("exponential(1)", class = "sigma")
  for (prior in all_priors) {
    by_hand <- brms::make_stancode(
      mpg ~ wt + hp,
      data = mtcars,
      stanvars = stanvars_for(prior),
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

test_that("reference_priors() is the default, with and without predictors", {
  for (formula in list(mpg ~ wt + hp, mpg ~ 1)) {
    code <- stan_code(formula)
    expect_identical(
      code,
      stan_code(formula, other_priors = reference_priors())
    )
    expect_match(code, "target += -log(sigma);", fixed = TRUE)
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

test_that("a model that is not a linear regression is refused", {
  data <- transform(mtcars, gears = factor(gear), cylinders = ordered(cyl))
  refused <- function(formula, message, ...) {
    expect_error(
      flatcor_brm(formula, data, ..., empty = TRUE),
      message,
      fixed = TRUE
    )
  }
  refused(mpg ~ wt, "not student", family = brms::student())
  refused(mpg ~ wt, "not lognormal", family = "lognormal")
  refused(mpg ~ wt, "not gaussian(link = \"log\")", family = gaussian("log"))
  refused(brms::bf(mpg ~ wt, family = brms::student()), "not student")
  # brm() also takes a shortened name, or no name at all
  refused(mpg ~ wt, "not student", fam = brms::student())
  expect_error(
    flatcor_brm(
      mpg ~ wt,
      data,
      "flat_r",
      reference_priors(),
      NULL,
      brms::student(),
      empty = TRUE
    ),
    "not student"
  )
  # as in brms, the family in the formula goes first
  refused(
    brms::bf(mpg ~ wt, family = brms::student()),
    "not student",
    family = gaussian()
  )
  refused(mpg ~ wt + (1 | gears), "also has: sd.")
  refused(mpg ~ 1 + (1 | gears), "also has: sd.")
  refused(mpg ~ wt + mo(cylinders), "also has: simo.")
  refused(mpg ~ wt + s(hp), "also has: sds.")
  refused(mpg ~ wt + ar(p = 1), "also has: ar(p = 1).")
  identity <- diag(32)
  refused(
    mpg ~ wt + fcor(identity),
    "also has: fcor(identity).",
    data2 = list(identity = identity)
  )
  refused(brms::bf(mpg ~ a * wt, a ~ 1, nl = TRUE), "not for a non-linear")
  both <- brms::bf(mpg ~ wt) + brms::bf(qsec ~ wt) + brms::set_rescor(FALSE)
  refused(both, "for one outcome")
  refused(brms::mvbind(mpg, qsec) ~ wt, "for one outcome")
  refused(mvbind(mpg, qsec) ~ wt, "for one outcome")
  # with brms's own priors, this one compiled and gave slopes of 0
  refused(mpg | se(wt) ~ hp, "also has: se().", other_priors = NULL)
  # these ran, with a partial_r that is not the one of the data
  refused(mpg | weights(carb) ~ wt, "also has: weights().")
  refused(mpg | trunc(lb = 5) ~ wt, "also has: trunc().")
  refused(mpg | cens(vs) ~ wt, "also has: cens().")
  refused(mpg | mi() ~ wt, "also has: mi().")
  for (formula in list(mpg ~ 0, mpg ~ 0 + wt, mpg ~ 0 + Intercept + wt)) {
    refused(formula, "needs an intercept", other_priors = NULL)
  }
})

test_that("a fit that is there already is not given back as another prior", {
  joint <- flatcor_brm(mpg ~ wt + hp, mtcars, empty = TRUE)
  expect_error(
    flatcor_brm(mpg ~ wt + hp, mtcars, prior = "flat_r", fit = joint),
    "update(fit, newdata = )",
    fixed = TRUE
  )
  file <- withr::local_tempfile(fileext = ".rds")
  saveRDS(joint, file)
  expect_error(
    flatcor_brm(mpg ~ wt + hp, mtcars, prior = "flat_r", file = file),
    "The fit in `file` has another prior",
    fixed = TRUE
  )
  for (prior in all_priors) {
    fit <- flatcor_brm(mpg ~ wt + hp, mtcars, prior = prior, empty = TRUE)
    saveRDS(fit, file)
    expect_s3_class(
      flatcor_brm(mpg ~ wt + hp, mtcars, prior = prior, file = file),
      "brmsfit"
    )
  }
})

## brm() without sampling, from update(). Another algorithm, because brms would
## look for the settings of the old draws, which these fits do not have
update_without_sampling <- function(...) {
  update(..., recompile = TRUE, algorithm = "meanfield", empty = TRUE)
}

test_that("update() refuses the same models as flatcor_brm()", {
  fit <- flatcor_brm(mpg ~ wt + hp, mtcars, prior = "flat_r", empty = TRUE)
  refused <- function(message, ..., fit. = fit) {
    expect_error(
      update_without_sampling(fit., ..., newdata = mtcars),
      message,
      fixed = TRUE
    )
  }
  refused("also has: sd.", . ~ . + (1 | cyl))
  refused("also has: weights().", mpg | weights(carb) ~ .)
  refused("needs an intercept", . ~ 0 + .)
  refused("not student", family = brms::student())
  refused("not student", brms::bf(. ~ ., family = brms::student()))
  refused("a combination of the others", . ~ . + I(wt + hp))
  expect_error(
    update_without_sampling(fit, newdata = transform(mtcars, hp = 2 * wt)),
    "a combination of the others"
  )
  # the prior would be left out, or the Stan code would not compile
  without_predictors <- flatcor_brm(mpg ~ 1, mtcars, empty = TRUE)
  refused("cannot go from", . ~ wt, fit. = without_predictors)
  refused("cannot go from", . ~ 1)
})

test_that("update() gives the model that flatcor_brm() gives", {
  code <- function(fit) as.character(brms::stancode(fit))
  fit <- flatcor_brm(mpg ~ wt + hp, mtcars, prior = "flat_r", empty = TRUE)
  other_data <- update_without_sampling(fit, newdata = mtcars[1:20, ])
  expect_s3_class(other_data, c("flatcor_fit", "brmsfit"), exact = TRUE)
  expect_equal(nrow(other_data$data), 20)
  expect_identical(code(other_data), code(fit))
  without_predictors <- flatcor_brm(mpg ~ 1, mtcars, empty = TRUE)
  expect_identical(
    code(update_without_sampling(without_predictors, newdata = mtcars[1:20, ])),
    code(without_predictors)
  )
  fewer <- update_without_sampling(fit, . ~ . - hp)
  expect_identical(code(fewer), stan_code(mpg ~ wt, prior = "flat_r"))
  # an update of an update is checked too
  expect_error(
    update_without_sampling(fewer, . ~ . + (1 | cyl), newdata = mtcars),
    "also has: sd."
  )
})

test_that("update() does not give back a fit with another prior from a file", {
  joint <- flatcor_brm(mpg ~ wt, mtcars, empty = TRUE)
  flat_r <- flatcor_brm(mpg ~ wt, mtcars, prior = "flat_r", empty = TRUE)
  file <- withr::local_tempfile(fileext = ".rds")
  saveRDS(joint, file)
  expect_error(
    update_without_sampling(flat_r, newdata = mtcars[1:20, ], file = file),
    "The fit in `file` has another prior",
    fixed = TRUE
  )
  expect_s3_class(update_without_sampling(joint, file = file), "flatcor_fit")
  # a new prior on the slopes goes before the one that the fit had
  expect_s3_class(
    update_without_sampling(
      flat_r,
      prior = flatcor_prior("joint_partial_r"),
      file = file
    ),
    "flatcor_fit"
  )
})

test_that("an outcome without noise is refused", {
  data <- transform(
    mtcars,
    same = 0.1 + 0.2,
    explained = 1e6 + 0.1 * wt - hp / 3,
    nearly = 1e6 + 0.1 * wt - hp / 3 + 1e-4 * qsec
  )
  refused <- function(formula, data, ...) {
    expect_error(
      flatcor_brm(formula, data, ..., empty = TRUE),
      "The outcome has no noise"
    )
  }
  refused(same ~ wt, data)
  refused(same ~ 1, data)
  # however few observations there are
  refused(same ~ wt + hp, data[1:4, ])
  refused(I(0 * mpg) ~ wt, data)
  refused(explained ~ wt + hp, data)
  refused(explained ~ hp + offset(0.1 * wt), data)
  # three more observations than predictors, the smallest that is refused
  refused(explained ~ wt + hp, data[1:5, ])
  expect_no_error(flatcor_brm(explained ~ wt + hp, data[1:4, ], empty = TRUE))
  expect_no_error(flatcor_brm(explained ~ wt, data, empty = TRUE))
  expect_no_error(flatcor_brm(nearly ~ wt + hp, data, empty = TRUE))

  fit <- flatcor_brm(mpg ~ wt, data, empty = TRUE)
  expect_error(
    update_without_sampling(fit, newdata = transform(data, mpg = 2 * wt)),
    "The outcome has no noise"
  )

  # when only the prior is sampled, the outcome does not count
  proper <- brms::set_prior("normal(0, 1)", class = "Intercept") +
    brms::set_prior("exponential(1)", class = "sigma")
  prior_only <- flatcor_brm(
    same ~ wt,
    data,
    other_priors = proper,
    sample_prior = "only",
    empty = TRUE
  )
  expect_s3_class(prior_only, "flatcor_fit")
  expect_s3_class(
    update_without_sampling(prior_only, newdata = data[1:20, ]),
    "flatcor_fit"
  )
})

test_that("a prior in the wrong argument is refused", {
  expect_error(
    flatcor_brm(mpg ~ wt, mtcars, prior = flatcor_prior("flat_r")),
    "such as \"flat_r\"",
    fixed = TRUE
  )
  expect_error(
    flatcor_brm(
      mpg ~ wt + hp,
      mtcars,
      other_priors = brms::set_prior("normal(0, 1)", class = "b", coef = "wt")
    ),
    "for the intercept and sigma",
    fixed = TRUE
  )
})

test_that("a predictor without a part of its own is refused", {
  data <- transform(mtcars, sum = wt + hp, year = 1e6 + seq_along(mpg), one = 1)
  for (formula in list(mpg ~ wt + hp + sum, mpg ~ one)) {
    expect_error(
      flatcor_brm(formula, data, empty = TRUE),
      "a combination of the others"
    )
  }
  expect_error(
    flatcor_brm(mpg ~ wt + hp + qsec, data[1:3, ], empty = TRUE),
    "too few observations"
  )
  # one observation more than predictors is enough
  expect_no_error(flatcor_brm(mpg ~ wt + hp + qsec, data[1:4, ], empty = TRUE))
  # a large mean is no reason to refuse a predictor
  expect_no_error(flatcor_brm(mpg ~ year, data, empty = TRUE))
})

test_that("ordinary terms are accepted", {
  data <- transform(mtcars, gears = factor(gear))
  for (formula in list(
    mpg ~ wt * hp + gears,
    log(mpg) ~ poly(hp, 2) + offset(wt),
    brms::bf(mpg ~ wt, family = gaussian()),
    mpg | subset(cyl > 4) ~ wt
  )) {
    expect_no_error(flatcor_brm(formula, data, empty = TRUE))
  }
  expect_no_error(flatcor_brm(
    mpg ~ wt,
    data,
    family = "gaussian",
    empty = TRUE
  ))
})

test_that("save_pars and other arguments go to brm()", {
  fit <- flatcor_brm(mpg ~ wt, mtcars, algorithm = "meanfield", empty = TRUE)
  expect_identical(fit$algorithm, "meanfield")
  expect_true(fit$save_pars$all)
  fit <- flatcor_brm(mpg ~ wt, mtcars, save_pars = NULL, empty = TRUE)
  expect_false(fit$save_pars$all)
})
