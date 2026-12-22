# Outcome regression for augmentation

Creates a function that estimates the outcome under each treatment. With
the default learner we fit a penalized regression including treatment,
covariates and their interactions and use `lambda.min`. Additive models
and boosted trees are fitted separately by treatment for Gaussian,
binomial and Poisson outcomes.

## Usage

``` r
create.augmentation.function(
  family,
  crossfit = TRUE,
  nfolds.crossfit = 10,
  cv.glmnet.args = NULL,
  scale = c("link", "response", "arm.means"),
  learner = NULL,
  foldid.crossfit = NULL,
  learner.args = list()
)
```

## Arguments

- family:

  One of gaussian, binomial, poisson or cox.

- crossfit:

  If `TRUE`, fit the model without each fold in turn and predict for the
  omitted observations.

- nfolds.crossfit:

  Number of folds for cross-fitting, at least two.

- cv.glmnet.args:

  Named arguments to
  [`cv.glmnet`](https://glmnet.stanford.edu/reference/cv.glmnet.html)
  for the default learner, e.g., `list(nfolds = 5)`. Each training
  sample must contain at least three tuning folds.

- scale:

  Average arm predictions on the link scale for a common canonical
  offset. For residual learning with squared error, angle or OWL loss
  use response-scale means. With Gaussian outcomes these coincide. For a
  linear correction to logistic or Poisson loss, specify `"arm.means"`
  to return a matrix of fitted means with columns named for the
  treatments. The helper uses deviance by default to tune the penalized
  regression.

- learner:

  Penalized regression (`NULL` or `"glmnet"`), a generalized additive
  model (`"gam"`), boosted trees (`"xgboost"`) or a user-specified
  fitting function.

- foldid.crossfit:

  Optional fold label for each observation. These labels determine the
  omitted sets for cross-fitting and supersede `nfolds.crossfit`. For
  tuning within each training sample, use `cv.glmnet.args$foldid` for
  penalized regression or `learner.args$foldid` for XGBoost.

- learner.args:

  Named list of controls for `"gam"` or `"xgboost"`, e.g.,
  `list(k = 4, linear = 1)` or
  `list(nrounds = c(25, 50, 100), nfolds = 3)`. See
  [`fit.nuisance`](https://jaredhuling.org/personalized/reference/fit.nuisance.md)
  for the available controls and the interface for user-specified
  models.

## Value

A function for the `augment.func` argument of
[`fit.subgroup`](https://jaredhuling.org/personalized/reference/fit.subgroup.md).

## Details

By default the returned function averages predictions equally across
treatments. For binary A-learning with squared, logistic or Poisson
loss,
[`fit.subgroup()`](https://jaredhuling.org/personalized/reference/fit.subgroup.md)
passes the second treatment probability as `pi.x`, which weights the
second prediction by this probability and the first by its complement.
With `scale = "arm.means"` the predictions are kept separate regardless
of `pi.x`. When `match.id` is supplied both outer and inner folds
respect groups. For predictions on a separate sample, call the returned
function with `newx` as an additional argument. The outcome model is
then fitted to all the training observations and evaluated at `newx`. If
supplied, `pi.x` refers to those rows. To reuse the fit, call
[`fit.nuisance`](https://jaredhuling.org/personalized/reference/fit.nuisance.md)
or extract `fit$nuisance$outcome` from a subgroup model.

## References

Chen S, Tian L, Cai T and Yu M (2017), Section 2.3 and Web Appendix B,
for efficiency augmentation.
[doi:10.1111/biom.12676](https://doi.org/10.1111/biom.12676) .

Chernozhukov, V., Chetverikov, D., Demirer, M., Duflo, E., Hansen, C.,
Newey, W., & Robins, J. (2018). Double/debiased machine learning for
treatment and structural parameters
[doi:10.1111/ectj.12097](https://doi.org/10.1111/ectj.12097) .

## See also

[`fit.subgroup`](https://jaredhuling.org/personalized/reference/fit.subgroup.md),
[`create.propensity.function`](https://jaredhuling.org/personalized/reference/create.propensity.function.md),
[linear_augmentation](https://jaredhuling.org/personalized/reference/linear_augmentation.md)
and
[method_angle_scalar](https://jaredhuling.org/personalized/reference/method_angle_scalar.md).

## Examples

``` r
library(personalized)

set.seed(123)
n.obs  <- 500
n.vars <- 15
x <- matrix(rnorm(n.obs * n.vars, sd = 3), n.obs, n.vars)


# simulate non-randomized treatment
xbetat   <- 0.5 + 0.5 * x[,7] - 0.5 * x[,9]
trt.prob <- exp(xbetat) / (1 + exp(xbetat))
trt01    <- rbinom(n.obs, 1, prob = trt.prob)

trt      <- 2 * trt01 - 1

# simulate response
# delta below drives treatment effect heterogeneity
delta <- 2 * (0.5 + x[,2] - x[,3] - x[,11] + x[,1] * x[,12] )
xbeta <- x[,1] + x[,11] - 2 * x[,12]^2 + x[,13] + 0.5 * x[,15] ^ 2
xbeta <- xbeta + delta * trt

# continuous outcomes
y <- drop(xbeta) + rnorm(n.obs, sd = 2)

aug.func <- create.augmentation.function(family = "gaussian",
                                         crossfit = TRUE,
                                         nfolds.crossfit = 10,
                                         cv.glmnet.args = list(type.measure = "mae",
                                                               nfolds = 5))

prop.func <- create.propensity.function(crossfit = TRUE,
                                        nfolds.crossfit = 10,
                                        cv.glmnet.args = list(type.measure = "auc",
                                                              nfolds = 5))
if (FALSE) { # \dontrun{
subgrp.model <- fit.subgroup(x = x, y = y,
                             trt = trt01,
                             propensity.func = prop.func,
                             augment.func = aug.func,
                             loss   = "sq_loss_lasso",
                             nfolds = 10)    # option for cv.glmnet (for ITR estimation)

summary(subgrp.model)
} # }
```
