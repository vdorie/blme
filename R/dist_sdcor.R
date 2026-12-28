## Priors on the standard deviations and correlations of a covariance matrix,
## instead of on the matrix as a whole.
##
## The same prior applies independently to every distinct standard deviation; a
## homogeneous covariance structure only has one. A prior on correlations is
## either a beta distribution, when there is a single correlation, or an LKJ
## distribution over the entire correlation matrix.

setClass("bmerBetaCorDist",
         representation(shape1 = "numeric",
                        shape2 = "numeric",
                        lower  = "numeric",
                        upper  = "numeric"))

setClass("bmerLKJCorDist",
         representation(shape = "numeric",
                        level.dim = "integer"))

setClass("bmerSdCorDist",
         representation(sd    = "ANY", ## bmerGammaDist, bmerInvGammaDist, or NULL
                        cor   = "ANY", ## bmerBetaCorDist, bmerLKJCorDist, or NULL
                        numSd = "integer"),
         contains = "bmerDist")

## density is over the correlation itself, which is a beta random variable that
## has been stretched to cover (lower, upper)
getCorConstantTerm <- function(object) {
  if (is(object, "bmerBetaCorDist")) {
    a <- object@shape1; b <- object@shape2
    return(2 * (lbeta(a, b) + (a + b - 1) * log(object@upper - object@lower)))
  }
  if (is(object, "bmerLKJCorDist")) {
    ## Lewandowski, Kurowicka, and Joe (2009), equation 16
    k <- seq_len(object@level.dim - 1L)
    m <- object@level.dim - k
    eta <- object@shape
    return(2 * sum((2 * (eta - 1) + m) * m * log(2) + m * lbeta(eta + (m - 1) / 2, eta + (m - 1) / 2)))
  }
  0
}

getCorPolynomialTerm <- function(object, Lambda.t, sd) {
  if (is.null(object)) return(0)
  
  ## finite when on the boundary, to not derail the optimizers
  safeLog <- function(x) log(pmax(x, .Machine$double.xmin))
  
  if (is(object, "bmerLKJCorDist"))
    return(-2 * (object@shape - 1) * 2 * sum(safeLog(diag(Lambda.t) / sd)))
  
  rho <- sum(Lambda.t[,1L] * Lambda.t[,2L]) / (sd[1L] * sd[2L])
  ## 1 - rho^2 is available without cancellation
  oneMinusRhoSq <- (Lambda.t[2L,2L] / sd[2L])^2
  toUpper <- if (rho > 0) oneMinusRhoSq / (1 + rho) else 1 - rho
  toLower <- if (object@lower == -1 && rho < 0) oneMinusRhoSq / (1 - rho) else rho - object@lower
  
  -2 * ((object@shape1 - 1) * safeLog(toLower) + (object@shape2 - 1) * safeLog(toUpper))
}

setMethod("getDFAdjustment", "bmerSdCorDist",
  function(object) if (is.null(object@sd)) 0 else object@numSd * getDFAdjustment(object@sd))

setMethod("getConstantTerm", "bmerSdCorDist",
  function(object) {
    sdTerm <- if (is.null(object@sd)) 0 else object@numSd * getConstantTerm(object@sd)
    sdTerm + getCorConstantTerm(object@cor)
  })

setMethod("getExponentialSigmaPower", "bmerSdCorDist",
  function(object) if (is.null(object@sd)) 0 else getExponentialSigmaPower(object@sd))

setMethod("getExponentialTerm", "bmerSdCorDist",
  function(object, Lambda.t) {
    if (is.null(object@sd)) return(c(0, 0))
    
    sd <- sqrt(colSums(Lambda.t^2))[seq_len(object@numSd)]
    terms <- vapply(sd, function(sd.i) getExponentialTerm(object@sd, sd.i), numeric(2L))
    c(terms[1L, 1L], sum(terms[2L,]))
  })

setMethod("getPolynomialTerm", "bmerSdCorDist",
  function(object, Lambda.t) {
    sd <- sqrt(colSums(Lambda.t^2))
    sdTerm <- if (is.null(object@sd)) 0 else sum(getPolynomialTerm(object@sd, sd[seq_len(object@numSd)]))
    sdTerm + getCorPolynomialTerm(object@cor, Lambda.t, sd)
  })

toString.bmerSdCorDist <- function(x, digits = getOption("digits"), ...) {
  corString <-
    if (is(x@cor, "bmerBetaCorDist")) {
      paste0("beta(shape1 = ", round(x@cor@shape1, digits), ", shape2 = ", round(x@cor@shape2, digits), ")")
    } else if (is(x@cor, "bmerLKJCorDist")) {
      paste0("lkj(shape = ", round(x@cor@shape, digits), ")")
    }
  paste0("sdcor(",
         paste0(c(if (!is.null(x@sd)) paste0("sd = ", toString(x@sd, digits, FALSE)),
                  if (!is.null(x@cor)) paste0("cor = ", corString),
                  paste0("common.scale = ", x@commonScale)), collapse = ", "),
         ")")
}

## Creates the prior from unevaluated expressions for its components.
##
## evalEnv is where variables used in the expressions are looked up, and
## defnEnv has the data-specific ones, e.g. level.dim. A cor of NULL is flat, as
## opposed to when hasCor is FALSE which uses a default for the structure.
createSdCorDist <- function(sd, cor, hasCor, common.scale, evalEnv, defnEnv, isLMM, level.dim, covStructure) {
  evaluateComponent <- function(prior, distributions, name) {
    prior <- resolvePrior(prior, evalEnv, names(distributions))
    if (is.null(prior$expr)) return(NULL)
    distributionName <- getDistributionName(prior$expr)
    if (distributionName %not_in% names(distributions))
      stop("unrecognized distribution for ", name, " of sdcor prior: '", distributionName, "'")
    
    distributions <- lapply(distributions, function(distribution) { environment(distribution) <- defnEnv; distribution })
    eval(symbolToCall(prior$expr), list2env(distributions, parent = prior$env))
  }
  
  ## the same as when used for a single coefficient, where their own defaults
  ## differ from those for the residual variance
  gammaPrior    <- residualVarianceGammaPrior
  invgammaPrior <- residualVarianceInvGammaPrior
  formals(gammaPrior)    <- alist(shape = 2.5, rate = 0, posterior.scale = "sd")
  formals(invgammaPrior) <-
    if (isLMM) formals(function(shape = 0.001, scale = shape + 0.05, posterior.scale = "var") NULL)
    else       formals(function(shape = 0.5,   scale = 10^2,         posterior.scale = "sd")  NULL)
  
  sdPrior <- evaluateComponent(sd, list(flat = function() NULL, gamma = gammaPrior, invgamma = invgammaPrior), "sd")
  if (!is.null(sdPrior)) sdPrior@commonScale <- common.scale
  
  corPrior <- NULL
  if (level.dim > 1L && covStructure$type != "diag") {
    ## other structures, e.g. toep in development versions of lme4, have more
    hasSingleCor <- level.dim == 2L || covStructure$type %in% c("cs", "ar1")
    if (!hasCor) cor <- if (hasSingleCor && covStructure$type != "us") quote(beta) else quote(lkj)
    
    lower <- if (covStructure$type == "cs") -1 / (level.dim - 1) else -1
    corPrior <- evaluateComponent(cor, list(
      flat = function() NULL,
      beta = function(shape1 = 1.75, shape2 = 1.75) {
        matchedCall <- match.call()
        if (!is.null(matchedCall$shape1)) shape1 <- eval_with_enclosure(shape1)
        if (!is.null(matchedCall$shape2)) shape2 <- eval_with_enclosure(shape2)
        
        if (shape1 <= 0 || shape2 <= 0) stop("beta prior shapes must be positive")
        new("bmerBetaCorDist", shape1 = shape1, shape2 = shape2, lower = -1, upper = 1)
      },
      lkj = function(shape = 1.75) {
        matchedCall <- match.call()
        if (!is.null(matchedCall$shape)) shape <- eval_with_enclosure(shape)
        
        if (shape <= 0) stop("lkj prior shape must be positive")
        new("bmerLKJCorDist", shape = shape)
      }), "cor")
    
    if (is(corPrior, "bmerBetaCorDist")) {
      if (!hasSingleCor)
        stop("beta prior requires a single correlation; use lkj for covariances that have more than one")
      corPrior@lower <- lower
    } else if (is(corPrior, "bmerLKJCorDist")) {
      corPrior@level.dim <- as.integer(level.dim)
    }
  }
  
  if (is.null(sdPrior) && is.null(corPrior)) return(NULL)
  
  new("bmerSdCorDist", commonScale = common.scale, sd = sdPrior, cor = corPrior,
      numSd = if (covStructure$isHomogeneous) 1L else as.integer(level.dim))
}
