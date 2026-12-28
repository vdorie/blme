\name{blme}
\alias{blmer}
\alias{bglmer}
\concept{GLMM}% << so it's found
\concept{NLMM}% << so it's found
\title{Fit Bayesian Linear and Generalized Linear Mixed-Effects Models}
\description{
  Maximum a posteriori estimation for linear and generalized
  linear mixed-effects models in a Bayesian setting. Built off of
  \code{\link[lme4]{lmer}}.
}
\usage{
blmer(formula, data = NULL, REML = TRUE,
      control = lmerControl(), start = NULL, verbose = 0L,
      subset, weights, na.action, offset, contrasts = NULL,
      devFunOnly = FALSE, cov.prior = wishart,
      fixef.prior = NULL, resid.prior = NULL, \dots)
bglmer(formula, data = NULL, family = gaussian,
       control = glmerControl(), start = NULL, verbose = 0L,
       nAGQ = 1L, subset, weights, na.action, offset,
       contrasts = NULL, mustart, etastart,
       devFunOnly = FALSE, cov.prior = wishart,
       fixef.prior = NULL, \dots)
}
\arguments{
  \item{cov.prior}{a BLME \link[=bmerDist-class]{prior} or list of priors with allowable
    distributions: \code{wishart}, \code{invwishart}, \code{gamma},
    \code{invgamma}, \code{sdcor}, \code{custom}, or \code{NULL}. Imposes a prior over the covariance of the random
    effects/modeled coefficients. Default is \code{wishart}. The \code{NULL} argument
    imposes flat priors over all relevant parameters.}
  \item{fixef.prior}{a BLME prior of family \code{normal}, \code{t}, \code{independent_ts},
    \code{horseshoe}, or \code{NULL}.
    Imposes a prior over the fixed effects/modeled coefficients.
    Default is \code{NULL}.}
  \item{resid.prior}{a BLME prior of family \code{gamma}, \code{invgamma}, \code{point}
    or \code{NULL}. Imposes a prior over the noise/residual variance, also known as common scale
    parameter or the conditional variance given the random effects.
    Default is \code{NULL}.}
  \item{start}{like the \code{start} arguments for \code{\link[lme4]{lmer}} and
    \code{\link[lme4]{glmer}} a numeric vector or named list. Unlike the aforementioned,
    list members of \code{fixef} and \code{sigma} are applicable to linear mixed models
    provided that numeric optimization is required for these parameters.}
  \item{formula, data, REML, family, control, verbose, nAGQ,
    mustart, etastart, devFunOnly, \dots}{model specification arguments as in \code{\link[lme4]{lmer}} and \code{\link[lme4]{glmer}};
    see there for details.}
  \item{subset, weights, na.action, offset, contrasts}{further model
    specification arguments as in \code{\link[stats]{lm}}; see there for
    details.}
}
\details{
  The bulk of the usage for \code{blmer} and \code{bglmer} closely
  follows the functions \code{\link[lme4]{lmer}} and
  \code{\link[lme4]{glmer}}. Those help pages provide a good overview of
  fitting linear and generalized linear mixed models. The primary
  distinction is that \code{blmer} and \code{bglmer} allow the user to
  do Bayesian inference or penalized maximum likelihood, with priors imposed on the different
  model components. For the specifics of any distribution listed below,
  see the \link[=bmerDist-class]{distributions} page.

  \strong{Covariance Prior}
  
  The \code{cov.prior} argument applies a prior over the
  covariance matrix of the random effects/modeled coefficients.
  As there is one covariance matrix for every named grouping factor -
  that is every element that appears to the right of a vertical bar
  ("|") in the model formula - it is possible to apply as many
  different priors as there are said factors.
  
  The general formats of an argument to \code{blmer} or \code{bglmer}
  for such a prior are of the form:

\itemize{
  \item \code{cov.prior = factor.name ~ covariance.distribution(option1 = value1, \dots)}
  \item \code{cov.prior = list(fc.nm ~ dist1, fc.nm ~ dist2, ..., default.distribution)}
}
  
  If the \dQuote{\code{factor.name ~}} construct is omitted, the prior
  is interpreted as a default and applied to all factors that
  lack specific priors of their own. Options are not required,
  but permit fine-tuning of the model.

  Supported distributions are \code{gamma}, \code{invgamma}, \code{wishart},
  \code{invwishart}, \code{sdcor}, \code{NULL}, and \code{custom}.

  The \code{common.scale} option, a logical, determines whether or
  not the prior applies to in the absolute-real world
  sense (value = \code{FALSE}), or if the prior is applied to the random effect
  covariance divided by the estimated residual variance (\code{TRUE}). As a practical matter,
  when false computation can be slower as the profiled common scale may
  no longer have a closed-form solution. As such, the default for all
  cases is \code{TRUE}.

  Other options are specified along with the specific distributions and
  defaults are explained in the blme \link[=bmerDist-class]{distributions} page.  

  The structured covariance terms of \pkg{lme4} version 2.0.0 and later -
  \code{us}, \code{diag}, \code{cs}, and \code{ar1} - can be used in model formulas.
  For these, \code{wishart}, \code{invwishart}, and \code{custom} priors are evaluated at the full
  covariance matrix that is implied by the structure's parameters. The default \code{wishart} prior
  applied to a \code{diag} term with separate variances is equivalent to fitting independent terms,
  each with their own default prior. \code{gamma} and \code{invgamma} priors remain limited to terms
  with a single coefficient.
  
  To instead place priors on the standard deviations and correlations themselves, use
  \code{sdcor}, for example \code{sdcor(sd = gamma(2.5, 0), cor = beta(2, 2))}. This is particularly
  relevant for homogeneous structures (\code{hom = TRUE}, the default for \code{ar1}), as a prior on
  the full matrix acts on their one standard deviation once for every coefficient.

  \strong{Fixed Effects Prior}
  
  Priors on the fixed effects, or unmodeled coefficients, are specified
  in a fashion similar to that of covariance priors. The general format is

\itemize{\item \code{fixef.prior = multivariate.distribution(options1 = value1, \dots)}}
  
  At present, the implemented multivariate distributions are \code{normal}, \code{t},
  \code{independent_ts}, \code{horseshoe}, and \code{NULL}. \code{t}, \code{independent_ts},
  and \code{horseshoe} priors cannot be used
  when \code{REML} is \code{TRUE}, as that integral does not have a closed form solution.

  \strong{Residual Variance Prior}

  The general format for a residual variance prior is the same as for a fixed
  effect prior. The supported distributions are \code{point}, \code{gamma},
  \code{invgamma}.

  \strong{Calling From Other Functions}

  Priors can be passed through the arguments of other functions, including by way of
  \code{\dots}, so that for \code{f <- function(p) blmer(y ~ x + (1 | g), cov.prior = p)}
  one can call \code{f(wishart(df = 5))}. Variables in a prior are looked up where the prior was
  written. As the names of the distributions only have meaning to \code{blmer} and \code{bglmer},
  this does not work if the intermediate function evaluates its argument or if it returns
  before the model is fit. In those cases use a string or a quoted call, for example
  \code{"wishart(df = 5)"} or \code{quote(wishart(df = 5))}. Variables in these are looked up from
  where \code{blmer} or \code{bglmer} is called.

}
\value{
  An object of class \code{"\linkS4class{bmerMod}"}, for which many methods
  are available. See there for details.
}
\seealso{
  \code{\link[lme4]{lmer}}, \code{\link[lme4]{glmer}},
  \code{\link[lme4:merMod-class]{merMod}} class, and \code{\link[stats]{lm}}.
}
\examples{
data("sleepstudy", package = "lme4")

### Examples using a covariance prior ##

# Here we are ignoring convergence warnings just to illustrate how the package
# is used: this is not a good idea in practice..
control <- lmerControl(check.conv.grad = "ignore")
(fm1 <- blmer(Reaction ~ Days + (0 + Days|Subject), sleepstudy,
              control = control,
              cov.prior = gamma))
(fm2 <- blmer(Reaction ~ Days + (0 + Days|Subject), sleepstudy,
              control = control,
              cov.prior = gamma(shape = 2, rate = 0.5, posterior.scale = 'sd')))
(fm3 <- blmer(Reaction ~ Days + (1 + Days|Subject), sleepstudy,
              control = control,
              cov.prior = wishart))
(fm4 <- blmer(Reaction ~ Days + (1 + Days|Subject), sleepstudy,
              control = control,
              cov.prior = invwishart(df = 5, scale = diag(0.5, 2))))

# Custom prior
penaltyFn <- function(sigma)
  dcauchy(sigma, 0, 10, log = TRUE)
(fm5 <- blmer(Reaction ~ Days + (0 + Days|Subject), sleepstudy,
              cov.prior = custom(penaltyFn, chol = TRUE, scale = "log")))


# Structured covariance
if (packageVersion("lme4") >= "2.0.0") {
  print(blmer(Reaction ~ Days + cs(1 + Days|Subject), sleepstudy,
              control = control,
              cov.prior = wishart))
  print(blmer(Reaction ~ Days + cs(1 + Days|Subject), sleepstudy,
              control = control,
              cov.prior = sdcor(sd = gamma(2.5, 0), cor = beta(2, 2))))
}

### Examples using a fixed effect prior ###
(fm6 <- blmer(Reaction ~ Days + (1 + Days|Subject), sleepstudy,
              cov.prior = NULL,
              fixef.prior = normal))
(fm7 <- blmer(Reaction ~ Days + (1 + Days|Subject), sleepstudy,
              cov.prior = NULL,
              fixef.prior = normal(cov = diag(0.5, 2), common.scale = FALSE)))

### Example using a residual variance prior ###
# This is the "eight schools" data set; the mode should be at the boundary
# of the space.

control <- lmerControl(check.conv.singular = "ignore",
                       check.nobs.vs.nRE   = "ignore",
                       check.nobs.vs.nlev  = "ignore")
y <- c(28, 8, -3, 7, -1, 1, 18, 12)
sigma <- c(15, 10, 16, 11, 9, 11, 10, 18)
g <- 1:8

(schools <- blmer(y ~ 1 + (1 | g), control = control, REML = FALSE,
                  resid.prior = point, cov.prior = NULL,
                  weights = 1 / sigma^2))
}
\keyword{models}
\keyword{methods}
