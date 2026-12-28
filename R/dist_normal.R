setClass("bmerNormalDist",
         representation(R.cov.inv = "matrix",
                        beta.0 = "numeric"),
         contains = "bmerDist")

## models saved by versions <= 1.0-8 have priors without a mean
getNormalMean <- function(object)
  if (.hasSlot(object, "beta.0")) object@beta.0 else numeric(nrow(object@R.cov.inv))

## Length 1 applies to all and length 2 is intercept and then slopes, unless
## named. Fixed effects that aren't named use the unnamed value, or 0.
expandNormalMean <- function(mean, fixefNames, p) {
  if (!is.numeric(mean) || any(!is.finite(mean))) stop("normal prior mean must be finite")
  
  isNamed <- names(mean) %not_in% "" & !is.na(names(mean))
  if (any(isNamed)) {
    meanNames <- names(mean)[isNamed]
    if (any(meanNames %not_in% fixefNames))
      stop("unrecognized fixed effects for normal prior mean: '",
           paste0(meanNames[meanNames %not_in% fixefNames], collapse = "', '"), "'")
    if (anyDuplicated(meanNames)) stop("fixed effects named more than once in normal prior mean")
    if (sum(!isNamed) > 1L) stop("normal prior mean can have at most one unnamed value when others are named")
    
    result <- rep_len(if (all(isNamed)) 0 else mean[!isNamed], p)
    result[match(meanNames, fixefNames)] <- mean[isNamed]
    return(as.numeric(result))
  }
  
  mean <- as.numeric(mean)
  if (length(mean) == 1L) return(rep_len(mean, p))
  if (length(mean) == 2L && p > 1L) return(c(mean[1L], rep_len(mean[2L], p - 1L)))
  if (length(mean) != p) stop("normal prior mean of improper length")
  mean
}

toString.bmerNormalDist <- function(x, digits = getOption("digits"), ...) {
  if (any(diag(x@R.cov.inv) == 0)) {
    cov <- diag(1 / diag(x@R.cov.inv)^2)
    sds <- sqrt(diag(cov))
    corrs <- matrix(0, nrow(cov), ncol(cov))
  } else {
    cov <- crossprod(solve(x@R.cov.inv))
    sds <- sqrt(diag(cov))
    corrs <- diag(1 / sds) %*% cov %*% diag(1 / sds)
  }
  
  sds <- round(sds, digits)
  corrs <- round(corrs[lower.tri(corrs)], digits)
  
  if (nrow(cov) > 2L) {
    covString <- paste0("sd = c(", paste0(round(sds[1L:2L], digits), collapse = ", "),
                        ", ...), corr = c(", round(corrs[1L], digits), " ...)")
  } else if (nrow(cov) == 2L) {
    covString <- paste0("sd = c(", paste0(round(sds[1L:2L], digits), collapse = ", "),
                        "), corr = ", round(corrs[1L], digits))
  } else {
    covString <- paste0("sd = ", round(sds[1L], digits))
  }
  
  beta.0 <- getNormalMean(x)
  meanString <- ""
  if (any(beta.0 != 0)) {
    beta.0 <- round(beta.0, digits)
    meanString <-
      if (length(beta.0) > 4L) paste0("mean = c(", toString(beta.0[seq_len(4L)]), ", ...), ")
      else if (length(beta.0) == 1L) paste0("mean = ", beta.0, ", ")
      else paste0("mean = c(", toString(beta.0), "), ")
  }
  
  paste0("normal(", meanString, covString, ", ",
         "common.scale = ", x@commonScale, ")")
}

setMethod("getDFAdjustment", "bmerNormalDist",
  function(object) {
    if (object@commonScale == TRUE) sum(diag(object@R.cov.inv) != 0) else 0
  }
)
setMethod("getConstantTerm", "bmerNormalDist",
  function(object) {
    R.cov.inv <- object@R.cov.inv
    if (any(diag(R.cov.inv) < 0)) return(NA)
    
    nonZeroes <- diag(R.cov.inv) != 0
    rank <- sum(nonZeroes)
    
    rank * log(2 * pi) - 2.0 * sum(log(diag(R.cov.inv)[nonZeroes]))
  }
)
setMethod("getExponentialSigmaPower", "bmerNormalDist",
  function(object) { if (object@commonScale == TRUE) -2 else 0 }
)
setMethod("getExponentialTerm", "bmerNormalDist",
  function(object, beta) {
    exponential <- tcrossprod(crossprod(beta - getNormalMean(object), object@R.cov.inv))[1]
    if (object@commonScale == TRUE) c(-2, exponential) else c(0, exponential)
  }
)
