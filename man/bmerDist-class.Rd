\docType{class}
\name{bmerDist-class}
\title{Bayesian Linear Mixed-Effects Model Prior Representations and bmer*Dist Methods}
% Classes
\alias{bmerDist}
\alias{bmerDist-class}
% Methods
\alias{print,bmerDist-method}
\alias{show,bmerDist-method}

\description{Objects created in the initialization step of a \pkg{blme}
  model that represent the type of prior being applied.}

\section{Objects from the Class}{Objects can be created by calls of the
  form \code{new("bmerPrior", ...)}  or, more commonly, as side effects of the
  \code{\link{blmer}} and \code{\link{bglmer}} functions.

  When using the main \code{blme} functions, the prior-related arguments can be
  passed what are essentially
  function calls with the distinction that they are delayed in evaluation
  until information about the model is available. At that time, the functions
  are \emph{defined} in a special environment and then \emph{evaluated} in an
  environment that directly inherits from the one in which the prior was written, usually
  that from which \code{blmer} or \code{bglmer} was called. This is reflected in some of the
  prototypes of various prior-creating functions which depend on parameters not
  available in the top-level environment.

  Finally, if the trailing parentheses are omitted from a \code{blmer}/\code{bglmer}
  prior argument, they are simply added as a form of \dQuote{syntactic sugar}.
}

\section{Prior Distributions}{
  This section lists the prototypes for the functions that are called to parse
  a prior during a model fit. The \code{common.scale} argument is only available for
  \code{blmer}.

  \strong{Fixed Effect Priors}

  \itemize{
    \item \code{normal(sd = c(10, 2.5), cov, common.scale = TRUE, mean = 0)}
    
    Applies a Gaussian prior to the fixed effects.

    The covariance hyperparameter can be specified either as a vector of standard
    deviations, using the \code{sd} argument, a vector of variances using the
    \code{cov} argument, or the entire variance/covariance matrix itself. When
    specifying standard deviations, a vector of length less than the number of fixed effects will
    have its tail repeated, while the first element is assumed to apply only
    to the intercept term. So in the default of \code{c(10, 2.5)}, the intercept
    receives a standard deviation of 10 and the various slopes are all given
    a standard deviation of 2.5.

    The \code{common.scale} argument specifies whether or not the
    prior is to be interpreted as being on the same scale as the residuals.
    To specify a prior in an absolute sense, set to \code{FALSE}. Argument
    is only applicable to linear mixed models.

    The \code{mean} argument can be of length 1, which is repeated for every fixed effect,
    length 2, which applies the first element to the intercept and repeats the second for all
    slopes, or have as many elements as there are fixed effects. Alternatively, elements can be
    named for the fixed effects that they apply to, with those not named having a mean of 0 or of
    the single unnamed element, if there is one. The mean is always on the scale of the
    coefficients and is not affected by \code{common.scale}.

    \item \code{t(df = 3, mean = 0, scale = c(10^2, 2.5^2), common.scale = TRUE)}
    
    The degrees of freedom - \code{df} argument - must be positive. If \code{mean} is
    of length 1, it is repeated for every fixed effect. Length 2 repeats just the second
    element for all slopes. Otherwise, the length must be equal to that of the number of
    fixed effects.
    
    If \code{scale} is of length 1, it is repeated along the diagonal for every
    component. Length 2 repeats just the second element for all slopes. Length equal
    to the number of fixed effects sees the vector simply turned into a diagonal matrix.
    Finally, it can be a full scale matrix, so long as it is positive definite.

    \code{t} priors for linear mixed models require that the fixed effects be added to
    set of parameters that are numerically optimized, and thus can substantially
    increase running time. In addition, when \code{common.scale} is \code{TRUE}, the
    residual variance must be numerically optimized as well. \code{normal} priors
    on the common scale can be fully profiled and do not suffer from this drawback.

    At present, \code{t} priors cannot be used with the \code{REML = TRUE} argument
    as that implies an integral without a closed form solution.

    \item \code{independent_ts(df = 3, mean = 0, scale = c(10^2, 2.5^2), common.scale = TRUE)}

    Applies independent, univariate t priors to each fixed effect, as opposed to the
    single multivariate distribution of the \code{t} prior. Under the multivariate
    prior, a large value for one coefficient weakens the shrinkage applied to all of the
    others; independent priors shrink each coefficient separately. See
    \cite{Gelman et al. (2008)} in the references.

    \code{df}, \code{mean}, and \code{scale} follow the same recycling rules as
    \code{mean} for the \code{t} prior: length 1 is repeated for every fixed effect,
    length 2 applies the first element to the intercept and repeats the second for all
    slopes, and otherwise the length must equal the number of fixed effects. Degrees of
    freedom must be positive. \code{scale} is on the variance scale and must be positive;
    infinite values impose a flat prior on that component.

    The same restrictions on numeric optimization and \code{REML} that apply to the
    \code{t} prior also apply here.

    \item \code{horseshoe(mean = 0, global.shrinkage = 2.5, common.scale = TRUE)}
    
    The horseshoe shrinkage prior is implemented similarly to the \code{t} prior, in
    that it requires adding the fixed effects to the parameter set for numeric optimization.
    
    \code{global.shrinkage}, also referred to as \eqn{\tau}, must be positive and
    is on the scale of a standard deviation. Local shrinkage parameters are treated as
    independent across all fixed effects and are integrated out. See
    \cite{Carvalho et al. (2009)} in the references.
  }

  \strong{Covariance Priors}

  \itemize{
    \item \code{gamma(shape = 2.5, rate = 0, common.scale = TRUE, posterior.scale = "sd")}

    Applicable only for univariate grouping factors. A
    rate of \code{0} or a shape of \code{0} imposes an improper prior. The
    posterior scale can be \code{"sd"} or \code{"var"} and determines the scale
    on which the prior is meant to be applied.

    \item \code{invgamma(shape = 0.001, scale = shape + 0.05, common.scale = TRUE, posterior.scale = "var")}

    For \code{bglmer}, the defaults are
    \code{invgamma(shape = 0.5, scale = 10^2, posterior.scale = "sd")}.
    Applicable only for univariate grouping factors. A
    scale of \code{0} or a shape of \code{0} imposes an improper prior. Options
    are as above.

   \item \code{wishart(df = level.dim + 2.5, scale = Inf, common.scale = TRUE, posterior.scale = "cov")}

   A scale of \code{Inf} or a shape of \code{0} imposes an improper prior. The behavior
   for singular matrices with only some infinite eigenvalues is undefined. Posterior scale
   can be \code{"cov"} or \code{"sqrt"},
   the latter of which applies to the unique matrix root that is also a valid covariance
   matrix.

   \item \code{invwishart(df = level.dim - 0.998, scale = diag(df + 0.1, level.dim),
                        common.scale = TRUE, posterior.scale = "cov")}

   For \code{bglmer}, the defaults are
   \code{invwishart(df = level.dim - 0.5, scale = diag(10^2 / (df + level.dim + 1), level.dim),
                    posterior.scale = "cov")}. A scale of \code{0} or a shape of \code{0} imposes an improper prior. The behavior
   for singular matrices with only some zero eigenvalues is undefined.

   \item \code{sdcor(sd = gamma, cor, common.scale = TRUE)}

   Applies independent priors to the standard deviations and to the correlations of a
   covariance matrix. Either can be \code{NULL} for a flat prior.

   \code{sd} is one of \code{gamma(shape = 2.5, rate = 0, posterior.scale = "sd")} or
   \code{invgamma}, which are as above but without \code{common.scale}. It applies to each distinct
   standard deviation, of which homogeneous covariance structures have only one.

   \code{cor} is one of:
   \itemize{
     \item \code{beta(shape1 = 1.75, shape2 = 1.75)} - for terms with a single correlation, namely
       \code{cs}, \code{ar1}, and any with two coefficients. The distribution is stretched to
       cover the values that the correlation can take, from -1 to 1 or, for \code{cs} with \eqn{d}
       coefficients, from \eqn{-1 / (d - 1)} to 1. Default for \code{cs} and \code{ar1}.
     \item \code{lkj(shape = 1.75)} - density proportional to the determinant of the correlation
       matrix raised to the power \code{shape - 1}. Default for unstructured terms, and any other
       with more than one correlation. With two
       coefficients it is equivalent to a \code{beta} with both shapes equal. For \code{cs} and
       \code{ar1} it is evaluated at the implied correlation matrix.
   }
   Shapes greater than 1 keep estimates away from correlations at their limits. \code{cor} is
   ignored for terms without correlations. For unstructured and heterogeneous \code{diag} terms, the
   defaults give the same estimates as the default \code{wishart} prior.

   \item \code{custom(fn, chol = FALSE, common.scale = TRUE, scale = "none")}

   Applies to the given function (\code{fn}). If \code{chol} is \code{TRUE}, \code{fn} is
   passed a \emph{right} factor of covariance matrix; \code{FALSE} results in the matrix being
   passed directly. \code{scale} can be \code{"none"}, \code{"log"}, or \code{"dev"} corresponding to
   \eqn{p(\Sigma)}, \eqn{\log p(\Sigma)}{log p(\Sigma)}, and \eqn{-2 \log p(\Sigma)}{-2 log p(\Sigma)}
   respectively.

   Since the prior may have an arbitrary form, setting \code{common.scale} to \code{FALSE}
   for a linear mixed model means that full profiling may no longer be possible. As such,
   that parameter is numerically optimized.
  }

  \strong{Residual Variance Priors}

  \itemize{
    \item \code{point(value = 1.0, posterior.scale = "sd")}
  
    Fixes the parameter to a specific value given as either an \code{"sd"} or a \code{"var"}.

    \item \code{gamma(shape = 0, rate = 0, posterior.scale = "var")}
    
    As above with different defaults.

    \item \code{invgamma(shape = 0, scale = 0, posterior.scale = "var")}

    As above with different defaults.
  }
}

\section{Evaluating Environment}{
  The variables that the defining environment have populated are:
  \itemize{
    \item \code{p} aliased to \code{n.fixef} - the number of fixed effects
    \item \code{n} aliased to \code{n.obs} - the number of observations
    \item \code{q.k} aliased to \code{level.dim} - for covariance priors, the dimension of the grouping factor/grouping level
    \item \code{j.k} aliased to \code{n.grps} - also for covariance priors, the number of groups that comprise a specific grouping factor
  }
}

\section{Methods}{
  \describe{
    \item{toString}{Pretty-prints the distribution and its parameters.}
  }
}

\references{
Carvalho, Carlos M., Nicholas G. Polson, and James G. Scott.
  "Handling Sparsity via the Horseshoe."
  AISTATS. Vol. 5. 2009.

Gelman, Andrew, Aleks Jakulin, Maria Grazia Pittau, and Yu-Sung Su.
  "A Weakly Informative Default Prior Distribution for Logistic and Other Regression Models."
  The Annals of Applied Statistics 2.4 (2008): 1360-1383.
  \doi{10.1214/08-AOAS191}

Lewandowski, Daniel, Dorota Kurowicka, and Harry Joe.
  "Generating Random Correlation Matrices Based on Vines and Extended Onion Method."
  Journal of Multivariate Analysis 100.9 (2009): 1989-2001.
  \doi{10.1016/j.jmva.2009.04.008}
}

\seealso{
  \code{\link{blmer}()} and \code{\link{bglmer}()},
  which produce these objects, and \code{\link{bmerMod-class}} objects which contain them.
}
\keyword{classes}
