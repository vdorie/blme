## "control" refers to how optimization should proceed, i.e. which parameters
## need numeric and which can be profiled out

## hack this as on "common scale" is really inconvenient here
getResidPriorDFAdjustment <- function(residPrior)
{
  if (is(residPrior, "bmerGammaDist")) {
    return(-(residPrior@shape - 1.0) * if (residPrior@posteriorScale == 'sd') 1 else 2)
  } else if (is(residPrior, "bmerInvGammaDist")) {
    return( (residPrior@shape + 1.0) * if (residPrior@posteriorScale == 'sd') 1 else 2)
  }
  0
}

## lower triangle - 0 for diagonal, Inf for column
getThetaLowerBoundsForDimension <- function(d) {
  if (d == 1L) return(0)
  c(0, rep(-Inf, d - 1L), getThetaLowerBoundsForDimension(d - 1L))
}

## Inf everywhere
getThetaUpperBoundsForDimension <- function(d) {
  if (d == 1L) return(Inf)
  rep(Inf, (d * (d + 1L)) %/% 2L)
}

## covariance priors have infinite deviance when the covariance is singular,
## which derails the optimizers if they step onto the boundary, so stay off of
## it for any factor with a prior. The boundary is where a diagonal element
## or standard deviation is 0, or where the correlation of a structured
## covariance is at one of its limits. For compound symmetry with more than two
## coefficients, theta is itself 0 / 0 at those limits, prior or not.
getThetaBounds <- function(ranefStructure, covPriors) {
  hasPrior <- vapply(seq_len(ranefStructure$numFactors), function(i)
    i <= length(covPriors) && is(covPriors[[i]], "bmerDist"), logical(1L))
  hasPrior    <- rep(hasPrior, ranefStructure$numCovParametersPerFactor)
  isUndefined <- rep(ranefStructure$undefinedOnBoundary, ranefStructure$numCovParametersPerFactor)
  
  lower <- ranefStructure$lower
  upper <- ranefStructure$upper
  offset <- sqrt(.Machine$double.eps)
  
  ## without a prior, standard deviations of 0 are fine
  moveLower <- is.finite(lower) & (hasPrior | (isUndefined & lower != 0))
  moveUpper <- is.finite(upper) & (hasPrior | isUndefined)
  lower[moveLower] <- lower[moveLower] + offset
  upper[moveUpper] <- upper[moveUpper] - offset
  
  list(lower = lower, upper = upper)
}

## type and whether or not there is a single standard deviation for each term;
## before lme4 2.0.0 reCovs is NULL and everything is unstructured
getCovStructures <- function(reCovs, numFactors) {
  if (is.null(reCovs))
    return(rep(list(list(type = "us", isHomogeneous = FALSE)), numFactors))
  
  lapply(reCovs, function(reCov) list(
    type = sub("^Covariance\\.", "", class(reCov)[1L]),
    isHomogeneous = !is(reCov, "Covariance.us") && reCov@hom
  ))
}

## numCovParameters counts those that are optimized over, which for structured
## covariances is not the length of theta
getRanefStructure <- function(pred, resp, reTrms) {
  ranefStructure <- list(numRanefPerFactor = diff(reTrms$Gp),
                         numCoefPerFactor = as.integer(sapply(reTrms$cnms, length)),
                         numFactors = length(reTrms$cnms))
  ranefStructure$numGroupsPerFactor <- as.integer(ranefStructure$numRanefPerFactor / ranefStructure$numCoefPerFactor + 0.5)
  
  if (is.null(reTrms$reCovs)) {
    lower <- lapply(ranefStructure$numCoefPerFactor, getThetaLowerBoundsForDimension)
    upper <- lapply(ranefStructure$numCoefPerFactor, getThetaUpperBoundsForDimension)
    ranefStructure$undefinedOnBoundary <- rep(FALSE, ranefStructure$numFactors)
  } else {
    lme4Namespace <- getNamespace("lme4")
    lower <- lapply(reTrms$reCovs, get("getLower", lme4Namespace))
    upper <- lapply(reTrms$reCovs, get("getUpper", lme4Namespace))
    ranefStructure$undefinedOnBoundary <-
      vapply(reTrms$reCovs, is, logical(1L), "Covariance.cs") & ranefStructure$numCoefPerFactor > 2L
  }
  ranefStructure$covStructures <- getCovStructures(reTrms$reCovs, ranefStructure$numFactors)
  ranefStructure$numCovParametersPerFactor <- lengths(lower, use.names = FALSE)
  ranefStructure$numCovParameters <- sum(ranefStructure$numCovParametersPerFactor)
  ranefStructure$lower <- as.numeric(unlist(lower))
  ranefStructure$upper <- as.numeric(unlist(upper))
  
  ranefStructure
}

createBlmerControl <- function(pred, resp, priors)
{
  df <- 0 ## adjustment to polynomial (sigma.sq)^{-df/2}
  constant <- 0 ## normalizing constants and the like. On deviance (-2 log) scale

  numFactors <- length(priors$covPriors)
 
  df <- df + getDFAdjustment(priors$fixefPrior) + getResidPriorDFAdjustment(priors$residPrior)
  constant <- constant + getConstantTerm(priors$fixefPrior) + getConstantTerm(priors$residPrior)

  for (i in seq_len(numFactors)) {
    df <- df + getDFAdjustment(priors$covPrior[[i]])
    constant <- constant + getConstantTerm(priors$covPrior[[i]])
  }

  fixefOptimizationType <- getFixefOptimizationType(pred, resp, priors)
  sigmaOptimizationType <- getSigmaOptimizationType(resp, priors)
  
  namedList(df, constant, fixefOptimizationType, sigmaOptimizationType)
}

FIXEF_OPTIM_NA      <- "na"      ## no fixefs in model
FIXEF_OPTIM_NUMERIC <- "numeric" ## brute force by adding to numeric optimizer
FIXEF_OPTIM_LINEAR  <- "linear"  ## mle found by root of linear equation. or, don't worry about it
getFixefOptimizationType <- function(pred, resp, priors)
{
  if (length(pred$X) == 0) return(FIXEF_OPTIM_NA)
  
  if (!is(resp, "lmerResp")) return(FIXEF_OPTIM_NUMERIC)
  
  fixefPrior <- priors$fixefPrior
  
  if (isNumericFixefPrior(fixefPrior)) return(FIXEF_OPTIM_NUMERIC)

  FIXEF_OPTIM_LINEAR
}

## determines how to optimize over sigma
## possible values are:
SIGMA_OPTIM_NA           <- "na"                 ## doesn't apply
SIGMA_OPTIM_NUMERIC      <- "numeric"            ## brute force by adding to numeric optimizer
SIGMA_OPTIM_POINT        <- "point"              ## sigma is fixed to a particular value
SIGMA_OPTIM_SQ_LINEAR    <- "sigma.sq.linear"    ## sigma.sq.hat is root to linear equation
SIGMA_OPTIM_SQ_QUADRATIC <- "sigma.sq.quadratic" ## sigma.sq.hat is root to quadratic equation
SIGMA_OPTIM_QUADRATIC    <- "sigma.quadratic"    ## sigma.hat is root to quadratic equation

getSigmaOptimizationType <- function(resp, priors)
{
  if (!is(resp, "lmerResp")) return(SIGMA_OPTIM_NA)
  
  fixefPrior <- priors$fixefPrior
  covPriors  <- priors$covPriors
  residPrior <- priors$residPrior

  if (is(residPrior, "bmerPointDist")) return(SIGMA_OPTIM_POINT)
  
  if (is(fixefPrior, "bmerNormalDist") && fixefPrior@commonScale == FALSE)
    return(SIGMA_OPTIM_NUMERIC)
  if (isNumericFixefPrior(fixefPrior) && fixefPrior@commonScale == TRUE)
    return(SIGMA_OPTIM_NUMERIC)
  
  exponentialTerms <- c()
  for (i in seq_along(covPriors)) {
    covPrior.i <- covPriors[[i]]

    if (is(covPrior.i, "bmerCustomDist") && covPrior.i@commonScale == FALSE) return(SIGMA_OPTIM_NUMERIC)
    
    exponentialTerm <- getExponentialSigmaPower(covPrior.i)
    if (exponentialTerm != 0) exponentialTerms <- union(exponentialTerms, exponentialTerm)
  }
  exponentialTerm <- getExponentialSigmaPower(residPrior)
  if (exponentialTerm != 0) exponentialTerms <- union(exponentialTerms, exponentialTerm)

  ## exp(-0.5 * sigma^-2 * stuff) always happens, so other terms are "extra"
  extraExponentialTerms <- setdiff(exponentialTerms, -2)
  
  if (length(extraExponentialTerms) == 0L) return(SIGMA_OPTIM_SQ_LINEAR)
  
  if (length(extraExponentialTerms) > 1L || !(extraExponentialTerms %in% c(-1, 2)))
    return(SIGMA_OPTIM_NUMERIC)

  if (extraExponentialTerms == -1) return(SIGMA_OPTIM_QUADRATIC)
  if (extraExponentialTerms ==  2) return(SIGMA_OPTIM_SQ_QUADRATIC)

  ## should be unreachable
  SIGMA_OPTIM_NUMERIC
}
