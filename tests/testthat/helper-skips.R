## When the tests that fit a model skip themselves

## CmdStan itself, not only the cmdstanr package
skip_without_cmdstan <- function() {
  skip_on_cran()
  skip_if_not_installed("cmdstanr")
  skip_if(
    is.null(cmdstanr::cmdstan_version(error_on_NA = FALSE)),
    "needs CmdStan"
  )
}

## The Bayes factor tests take minutes, so not on CRAN
skip_without_rstan <- function() {
  skip_on_cran()
  skip_if_not_installed("rstan")
}

## 4 chains run in parallel, more than R CMD check allows
skip_if_cores_limited <- function() {
  limit <- toupper(Sys.getenv("_R_CHECK_LIMIT_CORES_"))
  skip_if(
    nzchar(limit) && limit != "FALSE",
    "R CMD check allows 2 cores; 4 chains run at once"
  )
}
