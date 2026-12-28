context("sdcor covariance prior")

source(system.file("common", "lmmData.R", package = "blme"))
control <- lmerControl(optimizer = "bobyqa", calc.derivs = FALSE)
fitPrior <- function(formula, cov.prior, ...)
  suppressMessages(blmer(formula, testData, cov.prior = cov.prior, control = control, ...))

expect_same_fit <- function(x, y, penalty = TRUE, tolerance = 1e-3) {
  getCovariance <- function(fit) unlist(lapply(VarCorr(fit), function(v) v[seq_along(v)]), use.names = FALSE)
  expect_equal(getCovariance(x), getCovariance(y), tolerance = tolerance)
  expect_equal(sigma(x), sigma(y), tolerance = tolerance)
  expect_equal(fixef(x), fixef(y), tolerance = tolerance)
  if (penalty) expect_equal(x@devcomp$cmp[["penalty"]], y@devcomp$cmp[["penalty"]], tolerance = tolerance)
}

test_that("sdcor matches gamma and invgamma for a single coefficient", {
  formula <- y ~ x.1 + x.2 + (1 | g.1)
  expect_same_fit(fitPrior(formula, sdcor(gamma(3, 2))), fitPrior(formula, gamma(3, 2)))
  expect_same_fit(fitPrior(formula, sdcor(invgamma)), fitPrior(formula, invgamma))
  expect_same_fit(fitPrior(formula, sdcor(gamma(3, 0.5), common.scale = FALSE)),
                  fitPrior(formula, gamma(3, 0.5, common.scale = FALSE)))
  expect_same_fit(fitPrior(formula, sdcor(gamma(3, 0.5, "var"), common.scale = FALSE)),
                  fitPrior(formula, gamma(3, 0.5, posterior.scale = "var", common.scale = FALSE)))
})

test_that("sdcor defaults match the default wishart for unstructured covariances", {
  ## differ by the normalizing constant of the correlation prior
  formula <- y ~ x.1 + x.2 + (1 + x.1 | g.1)
  expect_same_fit(fitPrior(formula, sdcor), fitPrior(formula, wishart), penalty = FALSE)
  formula <- y ~ x.1 + x.2 + (1 + x.1 + x.2 | g.1)
  expect_same_fit(fitPrior(formula, sdcor), fitPrior(formula, wishart), penalty = FALSE, tolerance = 5e-3)
})

test_that("beta and lkj priors agree when there is one correlation", {
  formula <- y ~ x.1 + x.2 + (1 + x.1 | g.1)
  expect_same_fit(fitPrior(formula, sdcor(cor = lkj(3))), fitPrior(formula, sdcor(cor = beta(3, 3))))
})

test_that("correlation priors are normalized", {
  corDensity <- function(prior, rho)
    exp(-0.5 * (blme:::getCorConstantTerm(prior) + sapply(rho, function(rho.i)
      blme:::getCorPolynomialTerm(prior, chol(matrix(c(1, rho.i, rho.i, 1), 2L)), c(1, 1)))))
  rho <- c(-0.3, 0, 0.4, 0.9)
  
  prior <- new("bmerBetaCorDist", shape1 = 2.3, shape2 = 1.4, lower = -0.5, upper = 1)
  expect_equal(corDensity(prior, rho), dbeta((rho + 0.5) / 1.5, 2.3, 1.4) / 1.5)
  prior <- new("bmerLKJCorDist", shape = 2.3, level.dim = 2L)
  expect_equal(corDensity(prior, rho), dbeta((rho + 1) / 2, 2.3, 2.3) / 2)
  ## uniform over 3 x 3 correlation matrices, which have volume pi^2 / 2
  prior <- new("bmerLKJCorDist", shape = 1, level.dim = 3L)
  expect_equal(blme:::getCorConstantTerm(prior), 2 * log(pi^2 / 2))
})

test_that("components can be flat or variables", {
  formula <- y ~ x.1 + x.2 + (1 + x.1 | g.1)
  getPrior <- function(cov.prior)
    environment(blmer(formula, testData, cov.prior = cov.prior, devFunOnly = TRUE))$priors$covPriors[[1L]]
  
  expect_null(getPrior(sdcor(sd = NULL, cor = NULL)))
  expect_null(getPrior(sdcor(cor = NULL))@cor)
  expect_null(getPrior(sdcor(sd = flat))@sd)
  
  fromComponents <- function(sdPrior, corShape) getPrior(sdcor(sd = sdPrior, cor = lkj(corShape)))
  caller <- function() { k <- 3; fromComponents(gamma(k, 1), k + 1) }
  prior <- caller()
  expect_equal(prior@sd@shape, 3)
  expect_equal(prior@cor@shape, 4)
  
  expect_match(toString(prior), "sd = gamma(shape = 3", fixed = TRUE)
  expect_match(toString(prior), "cor = lkj(shape = 4)", fixed = TRUE)
})

test_that("sdcor raises appropriate errors", {
  fit <- blmer(y ~ x.1 + (1 + x.1 + x.2 | g.1), testData, cov.prior = NULL, control = control)
  parsePrior <- blme:::parsePrior
  expect_error(parsePrior(fit, sdcor(cor = beta)), "single correlation")
  expect_error(parsePrior(fit, sdcor(sd = wishart)), "unrecognized distribution for sd")
  expect_error(parsePrior(fit, sdcor(cor = normal)), "unrecognized distribution for cor")
  expect_error(parsePrior(fit, sdcor(sd = gamma(-1))), "must be positive")
  expect_error(parsePrior(fit, sdcor(cor = lkj(0))), "must be positive")
  expect_error(parsePrior(fit, sdcor(notAParam = 1)))
})

test_that("bglmer fits with sdcor priors", {
  source(system.file("common", "glmmData.R", package = "blme"), local = TRUE)
  fitGLMM <- function(cov.prior)
    suppressWarnings(bglmer(y ~ x.1 + x.2 + (1 | g), testData, binomial, cov.prior = cov.prior))
  expect_same_fit(fitGLMM(sdcor(gamma(3, 2))), fitGLMM(gamma(3, 2)))
  expect_same_fit(fitGLMM(sdcor(invgamma)), fitGLMM(invgamma))
})
