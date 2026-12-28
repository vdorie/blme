## Priors are specified as unevaluated expressions, since the names of the
## distributions aren't visible to the user. When blmer is called from another
## function, the argument it sees is only a variable (or a ..1, etc.) in that
## function. The functions below follow such a variable back to the expression
## that the user wrote and to the environment that they wrote it in.
##
## Everything is resolved to a "blmePriorSpec", an expression and the
## environment in which to look up any variables that it uses.
priorSpec <- function(expr, env)
  structure(list(expr = expr, env = env), class = "blmePriorSpec")

parsePriorString <- function(string) {
  string <- gsub("inverse.wishart", "invwishart", string)
  string <- gsub("inverse.gamma", "invgamma", string)
  parse(text = string)[[1L]]
}

isDistributionSymbol <- function(expr, distributions)
  is.symbol(expr) && as.character(expr) %in% distributions

isDotsSymbol <- function(expr)
  is.symbol(expr) && grepl("^\\.\\.[0-9]+$", as.character(expr))

## whether or not an expression is written in terms of the prior distributions,
## as opposed to being code that should be evaluated to obtain a prior
isPriorExpression <- function(expr, distributions) {
  if (is.symbol(expr)) return(isDistributionSymbol(expr, distributions))
  if (!is.call(expr) || !is.symbol(expr[[1L]])) return(FALSE)
  
  if (as.character(expr[[1L]]) == "list")
    return(all(vapply(as.list(expr)[-1L], function(element)
      is.null(element) || is.character(element) || is.symbol(element) ||
        isPriorExpression(element, distributions), logical(1L))))
  
  as.character(expr[[1L]]) %in% c("~", distributions)
}

## the environment that a variable is defined in, starting from env, or NULL
findDefiningEnv <- function(name, env) {
  while (!identical(env, emptyenv())) {
    if (exists(name, envir = env, inherits = FALSE)) return(env)
    env <- parent.env(env)
  }
  NULL
}

## If the symbol is an argument of a function that is still being evaluated,
## returns the expression that was supplied for it and the environment which that
## comes from. Arguments passed along by way of ... are followed to the call in
## which they were written. Returns NULL for anything else, including arguments
## which have been assigned to.
traceArgument <- function(symbol, env) {
  original <- NULL
  repeat {
    isDots <- isDotsSymbol(symbol)
    name <- as.character(symbol)
    if (!nzchar(name)) return(NULL)
    
    env <- findDefiningEnv(if (isDots) "..." else name, env)
    if (is.null(env)) return(NULL)
    
    dotsIndex <- if (isDots) as.integer(substring(name, 3L)) else NA_integer_
    
    if (is.null(original)) {
      ## what R has recorded for the argument, or its value if it was assigned
      original <-
        if (isDots) as.list(eval(quote(substitute(list(...))), env))[-1L][dotsIndex][[1L]]
        else eval(call("substitute", symbol), env)
      if (!is.language(original)) return(NULL)
    }
    
    ## eval can add further frames with the same environment, but only after
    ## that of the function itself
    frame <- Position(function(frame.i) identical(frame.i, env), sys.frames())
    if (is.na(frame)) return(NULL)
    fn <- sys.function(frame)
    formalName <- if (isDots) "..." else name
    if (!is.function(fn) || is.primitive(fn) || formalName %not_in% names(formals(fn))) return(NULL)
    
    parentEnv <- sys.frame(sys.parents()[frame])
    matchedCall <- match.call(fn, sys.call(frame), expand.dots = FALSE, envir = parentEnv)
    
    if (isDots) {
      if (dotsIndex > length(matchedCall[["..."]])) return(NULL)
      expr <- matchedCall[["..."]][[dotsIndex]]
    } else if (name %in% names(matchedCall)) {
      expr <- matchedCall[[name]]
    } else {
      ## defaults are evaluated within the function
      expr <- formals(fn)[[name]]
      parentEnv <- env
    }
    env <- parentEnv
    
    if (!isDotsSymbol(expr)) break
    symbol <- expr
  }
  
  if (!identical(expr, original)) return(NULL)
  list(expr = expr, env = env)
}

resolvePrior <- function(prior, env, distributions) {
  if (inherits(prior, "blmePriorSpec")) return(prior)
  
  if (is.character(prior)) prior <- parsePriorString(prior)
  
  ## can't just let 'em re-define "wishart", or use the built-in gamma
  if (!is.symbol(prior) || isDistributionSymbol(prior, distributions)) return(priorSpec(prior, env))
  
  argument <- traceArgument(prior, env)
  while (!is.null(argument)) {
    if (isPriorExpression(argument$expr, distributions)) return(priorSpec(argument$expr, argument$env))
    argument <- if (is.symbol(argument$expr)) traceArgument(argument$expr, argument$env) else NULL
  }
  
  ## not written as a prior, so use the value of the variable; if there isn't
  ## one, the name is left as is to be reported as an unrecognized distribution
  name <- as.character(prior)
  if (!isDotsSymbol(prior) && !exists(name, envir = env)) return(priorSpec(prior, env))
  
  value <- tryCatch(eval(prior, env), error = function(e)
    stop("unable to evaluate '", name, "' to obtain a prior: ", conditionMessage(e),
         "; priors can also be given as strings or quoted, e.g. \"wishart(df = 5)\" or quote(wishart(df = 5))",
         call. = FALSE))
  
  if (is.function(value)) return(priorSpec(prior, env))
  if (is.character(value)) value <- parsePriorString(value)
  
  priorSpec(value, env)
}

## name of the distribution for a prior that isn't a list or a formula
getDistributionName <- function(expr) {
  if (is.symbol(expr)) return(as.character(expr))
  if (length(expr) == 0L) return("")
  if (is.symbol(expr[[1L]])) as.character(expr[[1L]]) else deparse(expr[[1L]])[1L]
}

## turns 'wishart' into 'wishart()'
symbolToCall <- function(expr)
  if (is.symbol(expr)) call(as.character(expr)) else expr

evaluateFixefPrior <- function(fixefPrior, getEvalEnv, callingEnv) {
  fixefPrior <- resolvePrior(fixefPrior, callingEnv, fixefDistributions)
  if (is.null(fixefPrior$expr)) return(NULL)
  
  fixefDistributionName <- getDistributionName(fixefPrior$expr)
  if (fixefDistributionName %not_in% fixefDistributions)
    stop("unrecognized fixef distribution: '", fixefDistributionName, "'")
  
  eval(symbolToCall(fixefPrior$expr), envir = getEvalEnv(fixefPrior$env))
}

evaluateCovPriors <- function(covPriors, factorColumnNames, numGroupsPerFactor, defnEnv, getEvalEnv, callingEnv, covStructures) {
  numFactors <- length(factorColumnNames)
  factorNames <- names(factorColumnNames)
  result <- vector("list", numFactors)
  
  covPriors <- resolvePrior(covPriors, callingEnv, covDistributions)
  if (is.null(covPriors$expr)) return(result)
  
  priorsEnv <- covPriors$env
  covPriors <- covPriors$expr
  if (is.call(covPriors) && covPriors[[1L]] == "list") covPriors <- as.list(covPriors)[-1L]
  if (!is.list(covPriors)) covPriors <- list(covPriors)
  
  factorPriors <- vector("list", numFactors)
  defaultCovPrior <- NULL
  for (i in seq_along(covPriors)) {
    covPrior.i <- resolvePrior(covPriors[[i]], priorsEnv, covDistributions)
    covPrior.i$expr <- symbolToCall(covPrior.i$expr)
    
    if (is.formula(covPrior.i$expr)) {
      factorName <- as.character(covPrior.i$expr[[2L]])
      
      if (!(factorName %in% factorNames))
        stop("grouping factor '", factorName, "' for covariance prior not in model formula")
      
      ## for each grouping factor with the given name, store function call for later
      factorPrior <- resolvePrior(covPrior.i$expr[[3L]], covPrior.i$env, covDistributions)
      for (j in which(factorName == factorNames)) factorPriors[[j]] <- factorPrior
    } else {
      ## default
      if (!is.null(defaultCovPrior$expr)) warning("more than one default covariance prior specified, only using the last one")
      defaultCovPrior <- covPrior.i
    }
  }
  
  for (i in seq_len(numFactors)) {
    covPrior.i <- if (!is.null(factorPriors[[i]])) factorPriors[[i]] else defaultCovPrior
    if (is.null(covPrior.i$expr)) next
    
    covDistributionName <- getDistributionName(covPrior.i$expr)
    if (covDistributionName %not_in% covDistributions)
      stop("unrecognized ranef covariance distribution: '", covDistributionName, "'")
    
    defnEnv$q.k <- defnEnv$level.dim <- length(factorColumnNames[[i]])
    defnEnv$j.k <- defnEnv$n.grps <- numGroupsPerFactor[i]
    defnEnv$.covStructure <- covStructures[[i]]
    
    prior <- eval(symbolToCall(covPrior.i$expr), envir = getEvalEnv(covPrior.i$env))
    if (!is.null(prior)) result[[i]] <- prior
  }
  
  result
}

evaluateResidualPrior <- function(residPrior, getEvalEnv, callingEnv) {
  residPrior <- resolvePrior(residPrior, callingEnv, residDistributions)
  if (is.null(residPrior$expr)) return(NULL)
  
  residDistributionName <- getDistributionName(residPrior$expr)
  if (residDistributionName %not_in% residDistributions)
    stop("unrecognized residual variance distribution: '", residDistributionName, "'")
  
  eval(symbolToCall(residPrior$expr), envir = getEvalEnv(residPrior$env))
}

evaluatePriorArguments <- function(covPriors, fixefPrior, residPrior,
                                   dims, fixefNames, factorColumnNames, numGroupsPerFactor, callingEnv,
                                   covStructures = getCovStructures(NULL, length(factorColumnNames))) {
  result <- list()
  defnEnv <- new.env()
  
  defnEnv$p <- defnEnv$n.fixef <- dims[["p"]]
  defnEnv$n <- defnEnv$n.obs   <- dims[["n"]]
  defnEnv$.fixefNames <- fixefNames
  defnEnv$.isLMM <- isLMM <- dims[["GLMM"]] == 0L
  
  ## makes the names of distribution functions visible on top of the
  ## environment that a prior was written in
  distributions <- if (isLMM) lmmDistributions else glmmDistributions
  distributions <- lapply(distributions, function(distribution) { environment(distribution) <- defnEnv; distribution })
  getEvalEnv <- function(env) list2env(distributions, parent = env)
  
  result$fixefPrior <- evaluateFixefPrior(fixefPrior, getEvalEnv, callingEnv)
  if (isNumericFixefPrior(result$fixefPrior) && isLMM && dims[["REML"]] > 0L)
    stop("t/independent_ts/horseshoe distribution for fixed effects only supported when REML = FALSE")
  result$covPriors  <- evaluateCovPriors(covPriors, factorColumnNames, numGroupsPerFactor, defnEnv, getEvalEnv, callingEnv, covStructures)

  if (isLMM) {
    environment(residualVarianceGammaPrior) <- defnEnv
    environment(residualVarianceInvGammaPrior) <- defnEnv
    distributions$gamma    <- residualVarianceGammaPrior
    distributions$invgamma <- residualVarianceInvGammaPrior
    
    result$residPrior <- evaluateResidualPrior(residPrior, getEvalEnv, callingEnv)
  }
  
  result
}
