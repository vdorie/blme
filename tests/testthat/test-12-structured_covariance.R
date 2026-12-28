context("structured covariance terms from lme4 >= 2.0.0")

skip_if(packageVersion("lme4") < "2.0.0")

## four measurements with autoregressive effects within groups, each replicated
getStructuredData <- function() {
  set.seed(5, "Mersenne-Twister", "Inversion")
  J <- 40L; K <- 4L; R <- 5L
  b <- t(chol(1.44 * 0.6^abs(outer(seq_len(K), seq_len(K), "-")))) %*% matrix(rnorm(J * K), K)
  df <- data.frame(t = gl(K, R, J * K * R), g = gl(J, K * R))
  df$x.1 <- rnorm(nrow(df))
  df$x.2 <- rnorm(nrow(df))
  eta <- 0.3 + 0.5 * df$x.1 + rep(b, each = R)
  df$y <- eta + rnorm(nrow(df))
  df$z <- rbinom(nrow(df), 1L, plogis(eta))
  df
}
testData <- getStructuredData()

getCovariance <- function(fit) lapply(VarCorr(fit), function(v) matrix(v, nrow(v)))
expect_same_fit <- function(x, y, tolerance = 1e-3) {
  expect_equal(getCovariance(x), getCovariance(y), tolerance = tolerance, check.attributes = FALSE)
  expect_equal(fixef(x), fixef(y), tolerance = tolerance)
  expect_equal(as.numeric(logLik(x)), as.numeric(logLik(y)), tolerance = 1e-5)
}

test_that("structures that are reparameterizations of unstructured covariances give the same fits", {
  for (cov.prior in c("wishart", "invwishart(df = 5, scale = 0.5)", "wishart(scale = 4, common.scale = FALSE)")) {
    fit <- blmer(y ~ x.1 + (1 + x.2 | g), testData, cov.prior = cov.prior)
    expect_same_fit(blmer(y ~ x.1 + us(1 + x.2 | g), testData, cov.prior = cov.prior), fit)
    expect_same_fit(blmer(y ~ x.1 + cs(1 + x.2 | g), testData, cov.prior = cov.prior), fit)
    expect_same_fit(blmer(y ~ x.1 + ar1(1 + x.2 | g, hom = FALSE), testData, cov.prior = cov.prior), fit)
  }
  
  penalty <- function(Sigma) -0.1 * sum(diag(Sigma))
  expect_same_fit(blmer(y ~ x.1 + cs(1 + x.2 | g), testData, cov.prior = custom(penalty, scale = "log")),
                  blmer(y ~ x.1 + (1 + x.2 | g), testData, cov.prior = custom(penalty, scale = "log")))
  
  fit <- bglmer(z ~ x.1 + (1 + x.2 | g), testData, binomial, fixef.prior = normal)
  expect_same_fit(bglmer(z ~ x.1 + cs(1 + x.2 | g), testData, binomial, fixef.prior = normal), fit)
})

test_that("default prior for diag matches independent terms", {
  fit.d <- blmer(y ~ x.1 + diag(1 + x.2 | g), testData)
  fit.s <- blmer(y ~ x.1 + (1 + x.2 || g), testData)
  expect_equal(fit.d@theta, fit.s@theta, tolerance = 1e-3)
  expect_equal(as.numeric(logLik(fit.d)), as.numeric(logLik(fit.s)), tolerance = 1e-6)
})

test_that("structured fits without priors match lme4", {
  expect_same_fit(blmer(y ~ x.1 + ar1(0 + t | g), testData, cov.prior = NULL),
                  lmer(y ~ x.1 + ar1(0 + t | g), testData))
  expect_same_fit(bglmer(z ~ x.1 + ar1(0 + t | g), testData, binomial, cov.prior = NULL),
                  glmer(z ~ x.1 + ar1(0 + t | g), testData, binomial))
})

test_that("structured fits are at the penalized optimum", {
  for (term in c("ar1(0 + t | g)", "cs(0 + t | g, hom = TRUE)", "cs(0 + t | g)", "diag(0 + t | g, hom = TRUE)")) {
    formula <- as.formula(paste("y ~ x.1 +", term))
    fit <- blmer(formula, testData, cov.prior = wishart(df = 8))
    
    lmod <- lFormula(formula, testData)
    devfun <- do.call(mkLmerDevfun, lmod)
    ## log-density of a Wishart with infinite scale, up to constants
    objective <- function(par) {
      dev <- devfun(par)
      Lambdat <- as.matrix(environment(devfun)$pp$Lambdat[1:4, 1:4])
      dev - (8 - 4 - 1) * determinant(crossprod(Lambdat))$modulus[[1L]]
    }
    opt <- optim(lmod$reTrms$par, objective, method = "L-BFGS-B",
                 lower = lmod$reTrms$lower + 1e-6, upper = lmod$reTrms$upper - 1e-6,
                 control = list(factr = 10))
    expect_equal(unname(getME(fit, "par")), opt$par, tolerance = 1e-3)
    expect_equal(objective(getME(fit, "par")), opt$value, tolerance = 1e-7)
  }
})

test_that("structured fits keep their structure and can be refit", {
  for (cov.type in c("ar1", "cs", "diag")) {
    formula <- as.formula(paste0("y ~ x.1 + ", cov.type, "(0 + t | g)"))
    fit <- blmer(formula, testData)
    expect_is(attr(fit, "reCovs")[[1L]], paste0("Covariance.", cov.type))
    expect_output(print(fit), "wishart")
    
    expect_same_fit(refit(fit), fit)
    expect_same_fit(refitML(fit), blmer(formula, testData, REML = FALSE))
    
    newData <- testData
    set.seed(2)
    newData$y <- simulate(fit)[[1L]]
    expect_same_fit(refit(fit, newData$y), blmer(formula, newData))
  }
  
  fit <- bglmer(z ~ x.1 + ar1(0 + t | g), testData, binomial, fixef.prior = normal)
  expect_is(attr(fit, "reCovs")[[1L]], "Covariance.ar1")
  expect_same_fit(refit(fit), fit)
})

test_that("starting values are for the structure's parameters", {
  fit <- blmer(y ~ x.1 + ar1(0 + t | g), testData)
  ## second is on the boundary, where the prior is infinite
  for (start in list(c(1, 0.3), c(1, 1)))
    expect_same_fit(blmer(y ~ x.1 + ar1(0 + t | g), testData, start = start), fit)
  
  fit <- bglmer(z ~ x.1 + ar1(0 + t | g), testData, binomial)
  for (start in list(list(par = c(1, 0.3)), list(theta = c(1, 1))))
    expect_same_fit(bglmer(z ~ x.1 + ar1(0 + t | g), testData, binomial, start = start), fit)
})

test_that("compound symmetry is defined when the correlation goes to 1", {
  set.seed(3)
  testData$y <- rep(rnorm(40), each = 20) + rnorm(800, sd = 0.3)
  fit <- suppressMessages(suppressWarnings(
    blmer(y ~ x.1 + cs(0 + t | g), testData, cov.prior = NULL, fixef.prior = normal)))
  expect_true(all(is.finite(fixef(fit))))
  expect_gt(getME(fit, "par")[[5L]], 0.95)
  expect_true(all(is.finite(fixef(suppressMessages(suppressWarnings(refit(fit)))))))
})

test_that("sdcor priors apply to the parameters of the structure", {
  for (term in c("ar1(0 + t | g)", "cs(0 + t | g, hom = TRUE)", "cs(0 + t | g)")) {
    formula <- as.formula(paste("y ~ x.1 +", term))
    fit <- blmer(formula, testData, cov.prior = sdcor(gamma(3, 0.5), beta(2, 3)))
    
    lmod <- lFormula(formula, testData)
    devfun <- do.call(mkLmerDevfun, lmod)
    numPar <- length(lmod$reTrms$par)
    lower <- lmod$reTrms$lower
    penalty <- function(par) {
      corWidth <- 1 - lower[numPar]
      -2 * sum(dgamma(par[-numPar], 3, 0.5, log = TRUE)) -
        2 * (dbeta((par[numPar] - lower[numPar]) / corWidth, 2, 3, log = TRUE) - log(corWidth))
    }
    objective <- function(par) devfun(par) + penalty(par)
    opt <- optim(lmod$reTrms$par, objective, method = "L-BFGS-B",
                 lower = lower + 1e-6, upper = lmod$reTrms$upper - 1e-6, control = list(factr = 10))
    par <- unname(getME(fit, "par"))
    expect_equal(par, opt$par, tolerance = 1e-3)
    expect_equal(fit@devcomp$cmp[["penalty"]], penalty(par), tolerance = 1e-6)
    expect_same_fit(refit(fit), fit)
  }
  
  expect_same_fit(blmer(y ~ x.1 + cs(1 + x.2 | g), testData, cov.prior = sdcor(cor = beta(4, 2))),
                  blmer(y ~ x.1 + (1 + x.2 | g), testData, cov.prior = sdcor(cor = beta(4, 2))))
  expect_same_fit(blmer(y ~ x.1 + diag(1 + x.2 | g), testData, cov.prior = sdcor),
                  blmer(y ~ x.1 + diag(1 + x.2 | g), testData, cov.prior = wishart))
})

test_that("structures with several correlations are supported", {
  ## only in development versions of lme4 as of 2.1-0
  skip_if(is.null(methods::getClassDef("Covariance.toep", asNamespace("lme4"))))
  
  formula <- y ~ x.1 + toep(0 + t | g)
  expect_error(blmer(formula, testData, cov.prior = sdcor(cor = beta)), "single correlation")
  
  lmod <- lFormula(formula, testData)
  devfun <- do.call(mkLmerDevfun, lmod)
  objective <- function(par, exponent) {
    dev <- devfun(par)
    Lambdat <- as.matrix(environment(devfun)$pp$Lambdat[1:4, 1:4])
    dev - 2 * exponent(crossprod(Lambdat))
  }
  exponents <- list(
    wishart = function(Sigma) 0.75 * log(det(Sigma)),
    "sdcor(gamma(3, 0.5), lkj(2))" = function(Sigma)
      sum(dgamma(sqrt(diag(Sigma)), 3, 0.5, log = TRUE)) + log(det(cov2cor(Sigma)))
  )
  for (cov.prior in names(exponents)) {
    fit <- blmer(formula, testData, cov.prior = cov.prior)
    opt <- optim(lmod$reTrms$par, objective, method = "L-BFGS-B", exponent = exponents[[cov.prior]],
                 lower = lmod$reTrms$lower + 1e-6, upper = lmod$reTrms$upper - 1e-6, control = list(factr = 10))
    expect_equal(unname(getME(fit, "par")), opt$par, tolerance = 2e-3)
    expect_same_fit(refit(fit), fit)
  }
})
