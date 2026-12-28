library(blme)
source(system.file("common", "lmmData.R", package = "blme"))
lme4Version <- packageVersion("lme4")
control <- lmerControl(optimizer = "Nelder_Mead")
control$optCtrl <- list(maxfun = 1L)
control$checkConv <- NULL

test_that("blmer finds prior options specified as variables in global env", {
  g1_rate <- 0.5
  cov.prior <- "g.1 ~ gamma(rate = g1_rate)"
  expect_is(
    suppressWarnings(blmer(y ~ x.1 + x.2 + (1 | g.1), testData, cov.prior = cov.prior, control = control)),
    "blmerMod"
  )

  expect_is(
    suppressWarnings(blmer(y ~ x.1 + x.2 + (1 | g.1), testData, cov.prior = g.1 ~ gamma(rate = g1_rate), control = control)),
    "blmerMod"
  )
})

test_that("blmer finds prior options when fit in a function", {
  fit_fn <- function() {
    g1_rate <- 0.5
    cov.prior <- "g.1 ~ gamma(rate = g1_rate)"
    blmer(y ~ x.1 + x.2 + (1 | g.1), testData, cov.prior = cov.prior, control = control)
  }
  expect_is(suppressWarnings(fit_fn()), "blmerMod")

  fit_fn <- function() {
    g1_rate <- 0.5
    blmer(y ~ x.1 + x.2 + (1 | g.1), testData, cov.prior = g.1 ~ gamma(rate = g1_rate), control = control)
  }
  expect_is(suppressWarnings(fit_fn()), "blmerMod")

  g1_rate <- 0.5
  fit_fn <- function() {
    blmer(y ~ x.1 + x.2 + (1 | g.1), testData, cov.prior = g.1 ~ gamma(rate = g1_rate), control = control)
  }
  expect_is(suppressWarnings(fit_fn()), "blmerMod")
})

# test thanks to Jacob Grytzka
test_that("blmer finds prior options when fit in a function, horseshoe prior specifically", {
  skip_if_not_installed("expint")
  fit_fn <- function() {
    pen <- 5
    blmer(Sepal.Length ~ Sepal.Width + Petal.Length + Petal.Width + (1|Species),
          data = iris, REML = FALSE,
          fixef.prior = horseshoe(mean = 1e-5,
                                  global.shrinkage = pen,
                                  common.scale = TRUE)
    )
  }
  expect_is(suppressWarnings(fit_fn()), "blmerMod")

  pen <- 5
  fit_fn <- function() {
    blmer(Sepal.Length ~ Sepal.Width + Petal.Length + Petal.Width + (1|Species),
          data = iris, REML = FALSE,
          fixef.prior = horseshoe(mean = 1e-5,
                                  global.shrinkage = pen,
                                  common.scale = TRUE)
    )
  }
  expect_is(suppressWarnings(fit_fn()), "blmerMod")
})


## compares deviance functions instead of fits, as they depend on the priors but are cheap
getPriors <- function(fit) environment(fit)$priors
fitCov   <- function(p) blmer(y ~ x.1 + x.2 + (1 + x.1 | g.1), testData, cov.prior = p, devFunOnly = TRUE)
fitFixef <- function(p) blmer(y ~ x.1 + x.2 + (1 | g.1), testData, cov.prior = NULL, fixef.prior = p, devFunOnly = TRUE)
fitResid <- function(p) blmer(y ~ x.1 + x.2 + (1 | g.1), testData, cov.prior = NULL, resid.prior = p, devFunOnly = TRUE)
fitDots  <- function(...) blmer(y ~ x.1 + x.2 + (1 + x.1 | g.1), testData, ..., devFunOnly = TRUE)

test_that("priors given as calls can be passed through function arguments", {
  expected <- getPriors(blmer(y ~ x.1 + x.2 + (1 + x.1 | g.1), testData,
                              cov.prior = wishart(df = 5), devFunOnly = TRUE))
  expect_equal(expected$covPriors[[1L]]@df, 5)
  
  expect_equal(getPriors(fitCov(wishart(df = 5))), expected)
  expect_equal(getPriors(fitCov("wishart(df = 5)")), expected)
  expect_equal(getPriors(fitCov(quote(wishart(df = 5)))), expected)
  expect_equal(getPriors(fitCov(g.1 ~ wishart(df = 5))), expected)
  expect_equal(getPriors(fitCov(list(g.1 ~ wishart(df = 5)))), expected)
  expect_equal(getPriors(fitDots(cov.prior = wishart(df = 5))), expected)
  
  ## more than one level
  outer <- function(q) fitCov(q)
  expect_equal(getPriors(outer(wishart(df = 5))), expected)
  outer <- function(...) fitDots(...)
  expect_equal(getPriors(outer(cov.prior = wishart(df = 5))), expected)
  outer <- function(q) fitDots(cov.prior = q)
  expect_equal(getPriors(outer(wishart(df = 5))), expected)
  outer <- function(q) { inner <- function() fitCov(q); inner() }
  expect_equal(getPriors(outer(wishart(df = 5))), expected)
  outer <- function(q = wishart(df = 5)) fitCov(q)
  expect_equal(getPriors(outer()), expected)
  
  expect_null(getPriors(fitCov(NULL))$covPriors[[1L]])
  expect_equal(getPriors(fitCov(wishart)), getPriors(fitCov("wishart")))
  
  expected <- getPriors(blmer(y ~ x.1 + x.2 + (1 | g.1), testData, cov.prior = NULL,
                              fixef.prior = normal(sd = 10), devFunOnly = TRUE))
  expect_is(expected$fixefPrior, "bmerNormalDist")
  expect_equal(getPriors(fitFixef(normal(sd = 10))), expected)
  expect_equal(getPriors(fitFixef("normal(sd = 10)")), expected)
  
  ## has the same name as a base function
  expected <- getPriors(blmer(y ~ x.1 + x.2 + (1 | g.1), testData, cov.prior = NULL,
                              resid.prior = gamma(shape = 2.5, rate = 1), devFunOnly = TRUE))
  expect_is(expected$residPrior, "bmerGammaDist")
  expect_equal(getPriors(fitResid(gamma(shape = 2.5, rate = 1))), expected)
  expect_equal(getPriors(fitResid("gamma(shape = 2.5, rate = 1)")), expected)
})

test_that("priors passed through functions use variables from where they were written", {
  k <- 50
  fitWithLocal <- function(p) { k <- 100; fitCov(p) }
  caller <- function() { k <- 5; fitWithLocal(wishart(df = k)) }
  expect_equal(getPriors(caller())$covPriors[[1L]]@df, 5)
  caller <- function() { k <- 5; fitWithLocal(g.1 ~ wishart(df = k)) }
  expect_equal(getPriors(caller())$covPriors[[1L]]@df, 5)
  caller <- function(d) fitCov(wishart(df = d))
  expect_equal(sapply(5:6, function(d) getPriors(caller(d))$covPriors[[1L]]@df), 5:6)
})

test_that("arguments that have been changed use their new value", {
  refitter <- function(p) { p <- "wishart(df = 6)"; fitCov(p) }
  expect_equal(getPriors(refitter(wishart(df = 5)))$covPriors[[1L]]@df, 6)
  refitter <- function(p) {
    p <- quote(wishart(df = 6))
    blmer(y ~ x.1 + x.2 + (1 + x.1 | g.1), testData, cov.prior = p, devFunOnly = TRUE)
  }
  expect_equal(getPriors(refitter(wishart(df = 5)))$covPriors[[1L]]@df, 6)
  
  makePrior <- function(df) paste0("wishart(df = ", df, ")")
  expect_equal(getPriors(fitCov(makePrior(6)))$covPriors[[1L]]@df, 6)
})

test_that("priors that can't be followed raise an informative error", {
  factory <- function(p) function() fitCov(p)
  expect_error(factory(wishart(df = 5))(), "strings or quoted")
  expect_error(fitCov(notAPrior), "unable to evaluate")
  expect_error(blmer(y ~ x.1 + (1 | g.1), testData, cov.prior = notAPrior), "unrecognized ranef covariance")
})

test_that("bglmer priors can be passed through function arguments", {
  source(system.file("common", "glmmData.R", package = "blme"), local = TRUE)
  fitGLMM <- function(...) bglmer(y ~ x.1 + x.2 + (1 | g), testData, binomial, ..., devFunOnly = TRUE)
  priors <- getPriors(fitGLMM(cov.prior = gamma(shape = 3, rate = 1), fixef.prior = normal(sd = 2)))
  expect_equal(priors$covPriors[[1L]]@shape, 3)
  expect_equal(priors$fixefPrior@R.cov.inv, diag(1 / 2, 3L))
})

test_that("bglmer covariance priors can use the number of groups", {
  source(system.file("common", "glmmData.R", package = "blme"), local = TRUE)
  for (cov.prior in c("gamma(shape = n.grps / 2)", "gamma(shape = j.k / 2)")) {
    devfun <- bglmer(y ~ x.1 + x.2 + (1 | g), testData, binomial, cov.prior = cov.prior, devFunOnly = TRUE)
    expect_equal(getPriors(devfun)$covPriors[[1L]]@shape, nlevels(testData$g) / 2)
  }
})

test_that("bglmer passes priors on to blmer for gaussian families", {
  fitGaussian <- function(...)
    suppressWarnings(bglmer(y ~ x.1 + x.2 + (1 | g.1), testData, family = gaussian, ..., devFunOnly = TRUE))
  
  priors <- getPriors(fitGaussian(cov.prior = NULL, fixef.prior = normal(sd = 2)))
  expect_null(priors$covPriors[[1L]])
  expect_equal(priors$fixefPrior@R.cov.inv, diag(1 / 2, 3L))
  
  ## through a variable, and with the default
  caller <- function() { k <- 5; fitGaussian(cov.prior = wishart(df = k)) }
  expect_equal(getPriors(caller())$covPriors[[1L]]@df, 5)
  expect_is(getPriors(fitGaussian())$covPriors[[1L]], "bmerWishartDist")
  expect_warning(bglmer(y ~ x.1 + (1 | g.1), testData, family = gaussian, devFunOnly = TRUE), "deprecated")
})
