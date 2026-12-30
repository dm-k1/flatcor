## The four priors, and the stanvars that go with each

all_priors <- c(
  "independent_partial_r",
  "joint_partial_r",
  "flat_r",
  "flat_r_squared"
)

stanvars_for <- function(prior) {
  if (prior == "independent_partial_r") {
    flatcor_stanvars_independent()
  } else {
    flatcor_stanvars_r_squared()
  }
}
