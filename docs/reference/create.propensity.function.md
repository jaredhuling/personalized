# Propensity score estimation

Creates a function for estimating or supplying assignment probabilities.
The optional `newx` argument of the returned function gives predictions
from a model fitted to the full training sample.

## Usage

``` r
create.propensity.function(
  crossfit = TRUE,
  nfolds.crossfit = 10,
  cv.glmnet.args = NULL,
  learner = NULL,
  foldid.crossfit = NULL,
  probabilities = NULL,
  learner.args = list()
)
```

## Arguments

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

- learner:

  Penalized regression (`NULL` or `"glmnet"`), a generalized additive
  model (`"gam"`), boosted trees (`"xgboost"`) or a user-specified
  fitting function.

- foldid.crossfit:

  Optional fold label for each observation. These labels determine the
  omitted sets for cross-fitting and supersede `nfolds.crossfit`. For
  tuning within each training sample, use `cv.glmnet.args$foldid` for
  penalized regression or `learner.args$foldid` for XGBoost.

- probabilities:

  Known randomization probabilities. Supply a scalar for the second of
  two treatment levels or a vector named by treatment. These
  probabilities require no estimation or cross-fitting.

- learner.args:

  Named list of controls for `"gam"` or `"xgboost"`, e.g.,
  `list(k = 4, linear = 1)` or
  `list(nrounds = c(25, 50, 100), nfolds = 3)`. See
  [`fit.nuisance`](https://jaredhuling.org/personalized/reference/fit.nuisance.md)
  for the available controls and the interface for user-specified
  models.

## Value

A function returning probabilities for the second binary level or a
named matrix for more arms. Invalid probabilities raise an error. Pass
the function to the `propensity.func` argument of
[`fit.subgroup`](https://jaredhuling.org/personalized/reference/fit.subgroup.md).

## Details

By default we fit logistic regression for two treatments and multinomial
regression otherwise. We select the penalty that minimizes the
cross-validated deviance (`lambda.min`). Weighting depends on the values
of the probabilities as well as their order. A larger penalty shrinks
them toward the marginal proportions and can leave residual confounding.
With poor overlap, the selected penalty can give large weights and a
small effective sample size. We recommend examining covariate balance
and the effective sample sizes with
[`covariate.balance`](https://jaredhuling.org/personalized/reference/covariate.balance.md).
To reuse the fitted model, call
[`fit.nuisance`](https://jaredhuling.org/personalized/reference/fit.nuisance.md)
or extract `fit$nuisance$propensity` from a subgroup model.

## References

Chernozhukov, V., Chetverikov, D., Demirer, M., Duflo, E., Hansen, C.,
Newey, W., & Robins, J. (2018). Double/debiased machine learning for
treatment and structural parameters
[doi:10.1111/ectj.12097](https://doi.org/10.1111/ectj.12097) .

## See also

[`fit.subgroup`](https://jaredhuling.org/personalized/reference/fit.subgroup.md),
[`treatment.weights`](https://jaredhuling.org/personalized/reference/treatment.weights.md),
[method_weighting](https://jaredhuling.org/personalized/reference/method_weighting.md)
and
[method_a_learning](https://jaredhuling.org/personalized/reference/method_a_learning.md).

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
                                        cv.glmnet.args = list(type.measure = "mae",
                                                              nfolds = 5))

subgrp.model <- fit.subgroup(x = x, y = y,
                             trt = trt01,
                             propensity.func = prop.func,
                             augment.func = aug.func,
                             loss   = "sq_loss_lasso",
                             nfolds = 10)    # option for cv.glmnet (for ITR estimation)

summary(subgrp.model)
#> Target population  population 
#> family:    gaussian 
#> loss:      sq_loss_lasso 
#> method:    weighting 
#> cutpoint:  0 
#> augmentation 
#> function: augment.func 
#> propensity 
#> function:  propensity.func 
#> 
#> benefit score: f(x), 
#> Trt recom = 1*I(f(x)>c)+0*I(f(x)<=c) where c is 'cutpoint'
#> 
#> Average Outcomes:
#>                 Recommended 0      Recommended 1
#> Received 0    -8.008 (n = 88) -28.6389 (n = 113)
#> Received 1 -27.7336 (n = 125)  -2.3374 (n = 174)
#> 
#> Treatment effects conditional on subgroups:
#> Est of E[Y|T=0,Recom=0]-E[Y|T=/=0,Recom=0] 
#>                          19.7256 (n = 213) 
#> Est of E[Y|T=1,Recom=1]-E[Y|T=/=1,Recom=1] 
#>                          26.3015 (n = 287) 
#> 
#> These in-sample estimates can be optimistic. Use validate.subgroup() for resampling diagnostics.
#> 
#> ---------------------------------------------------
#> 
#> Benefit score quantiles (f(X) for 1 vs 0): 
#>      0%     25%     50%     75%    100% 
#> -40.484  -7.641   2.073  12.054  48.144 
#> 
#> ---------------------------------------------------
#> 
#> Summary of individual treatment effects: 
#> E[Y|T=1, X] - E[Y|T=0, X]
#> 
#>    Min. 1st Qu.  Median    Mean 3rd Qu.    Max. 
#> -80.967 -15.281   4.147   5.538  24.109  96.287 
#> Benefit score coefficients
#> 10 of 15 predictors selected
#>              1-vs-0
#> (Intercept)  2.8432
#> V2           2.4192
#> V3          -2.7975
#> V5          -0.3948
#> V6           1.2179
#> V8           1.6216
#> V9          -0.3475
#> V10          1.0777
#> V11         -1.0459
#> V13          1.7577
#> V15          1.3488
```
