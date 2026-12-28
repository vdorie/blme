context("profiling and confidence intervals")

source(system.file("common", "lmmData.R", package = "blme"))

test_that("profiles are the same as lme4's without priors", {
  formula <- y ~ x.1 + (1 | g.1)
  fit  <- suppressMessages(blmer(formula, testData, cov.prior = NULL))
  fit0 <- suppressMessages(lmer(formula, testData))
  ## profiles can warn on their own for data this small
  ci  <- suppressWarnings(confint(fit,  "x.1", quiet = TRUE))
  ci0 <- suppressWarnings(confint(fit0, "x.1", quiet = TRUE))
  expect_equal(ci, ci0, tolerance = 1e-3)
})

test_that("profiling with priors is an error or a warning", {
  data("sleepstudy", package = "lme4", envir = environment())
  fit <- blmer(Reaction ~ Days + (1 | Subject), sleepstudy)
  expect_error(confint(fit, quiet = TRUE), "unable to profile a model with priors")
  
  ## little enough influence for lme4 to go ahead
  set.seed(200)
  df <- data.frame(g = gl(200, 4), x = rnorm(800))
  df$y <- rnorm(200)[df$g] + rnorm(800)
  fit <- blmer(y ~ x + (1 | g), df)
  expect_warning(ci <- confint(fit, "x", quiet = TRUE), "ignores priors")
  expect_equal(dim(ci), c(1L, 2L))
  
  expect_true(all(is.finite(confint(fit, "x", method = "Wald"))))
})
