## partial_correlations(), on one short fit

test_that("each predictor gets its own partial correlation", {
  skip_without_cmdstan()
  # x2 has another scale and sign than x1, and a factor has two columns
  withr::local_seed(1)
  data <- data.frame(x1 = rnorm(60), group = gl(3, 20))
  data$x2 <- 10 * (0.5 * data$x1 + rnorm(60))
  data$y <- data$x1 - 0.05 * data$x2 + rnorm(60)
  fit <- flatcor_brm(
    y ~ x2 + group + x1,
    data,
    prior = "flat_r",
    backend = "cmdstanr",
    chains = 1,
    iter = 1000,
    seed = 1,
    refresh = 0,
    silent = 2
  )
  names <- c("x2", "group2", "group3", "x1")
  draws <- partial_correlations(fit, summary = FALSE)
  expect_identical(dim(draws), c(500L, 4L))
  expect_identical(colnames(draws), names)

  # from the slopes, and what lm() leaves of each predictor
  predictors <- model.matrix(y ~ x2 + group + x1, data)[, -1]
  posterior <- as.data.frame(fit)
  for (name in names) {
    others <- predictors[, setdiff(names, name)]
    unexplained <- sqrt(mean(residuals(lm(predictors[, name] ~ others))^2))
    f <- posterior[[paste0("b_", name)]] * unexplained / posterior$sigma
    expect_equal(unname(draws[, name]), f / sqrt(1 + f^2), tolerance = 1e-4)
  }

  summary <- partial_correlations(fit)
  expect_identical(
    dimnames(summary),
    list(names, c("Estimate", "Est.Error", "Q2.5", "Q97.5"))
  )
  expect_equal(summary[, "Estimate"], colMeans(draws))
  robust <- partial_correlations(fit, robust = TRUE, probs = 0.1)
  expect_equal(robust[, "Estimate"], apply(draws, 2, median))
  expect_equal(robust[, "Q10"], apply(draws, 2, quantile, 0.1, names = FALSE))

  # a real update, without compiling again
  shorter <- update(fit, newdata = data[1:50, ], refresh = 0, silent = 2)
  expect_s3_class(shorter, c("flatcor_fit", "brmsfit"), exact = TRUE)
  expect_equal(nrow(shorter$data), 50)
  expect_identical(rownames(partial_correlations(shorter)), names)
})

test_that("a fit without partial correlations is refused", {
  without_predictors <- flatcor_brm(mpg ~ 1, mtcars, empty = TRUE)
  expect_error(partial_correlations(without_predictors), "with predictors")
  expect_error(partial_correlations(lm(mpg ~ wt, mtcars)), "with predictors")
})
