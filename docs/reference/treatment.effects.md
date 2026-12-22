# Calculation of covariate-conditional treatment effects

Calculates covariate conditional treatment effects using estimated
benefit scores

## Usage

``` r
treatment.effects(x, ...)

# Default S3 method
treatment.effects(x, ...)

treat.effects(
  benefit.scores,
  loss = all_losses,
  method = c("weighting", "a_learning"),
  pi.x = NULL,
  ...,
  offset = 0
)

# S3 method for class 'subgroup_fitted'
treatment.effects(x, newx = NULL, ..., offset = NULL, pi.x = NULL)
```

## Arguments

- x:

  a fitted object from
  [`fit.subgroup()`](https://jaredhuling.org/personalized/reference/fit.subgroup.md)

- ...:

  Additional arguments for the fitted model method.

- benefit.scores:

  A vector or matrix of benefit scores.

- loss:

  The loss used to obtain the scores. See
  [personalized_methods](https://jaredhuling.org/personalized/reference/personalized_methods.md).

- method:

  The method used to obtain the scores, either `"weighting"` or
  `"a_learning"`.

- pi.x:

  For new patients with logistic or Poisson A-learning,
  `treatment.effects()` uses the fitted probability of the second
  treatment level. Supply this probability directly to override the fit
  or if the model is unavailable. The lower level function
  `treat.effects()` takes the probability of the comparison treatment,
  which depends on the choice of reference.

- offset:

  Common link offset for logistic or Poisson regression. For new
  patients, supply this quantity to override the fitted offset or if the
  model used to estimate the offset is unavailable.

- newx:

  Matrix of predictors for new patients in training order. With `newx`,
  we evaluate the propensity and augmentation models retained by
  [`fit.subgroup`](https://jaredhuling.org/personalized/reference/fit.subgroup.md)
  on the new covariates as needed. In A-learning a supplied `pi.x` also
  determines the weights used to average the fitted linear predictors
  when computing the offset. For
  [linear_augmentation](https://jaredhuling.org/personalized/reference/linear_augmentation.md)
  the offset is zero. The correction is used only in fitting. Omitting
  `newx` gives effects for the training observations using their stored
  offsets and assignment probabilities.

## Value

A list with the estimated conditional mean difference in `delta` for
squared error, logistic and Poisson losses. For outcome-weighted
logistic regression, `gamma` is the estimated ratio of mean shifted
rewards. This coincides with the ratio of mean outcomes only when the
rewards equal the outcomes. For binary Cox fits, `gamma` retains the
transformation exp(-score) for compatibility. An interpretation in terms
of survival requires additional assumptions. Unavailable effects are NA.

## Details

For two treatments, the mean difference under squared error is twice the
benefit score with
[method_weighting](https://jaredhuling.org/personalized/reference/method_weighting.md)
and the score itself with
[method_a_learning](https://jaredhuling.org/personalized/reference/method_a_learning.md).
With three or more treatments the squared error scores are already
differences from the reference. For logistic and Poisson losses, we
reconstruct the two linear predictors, add the common offset and apply
the inverse link before taking differences. See
[method_lasso](https://jaredhuling.org/personalized/reference/method_lasso.md),
[method_angle_glm](https://jaredhuling.org/personalized/reference/method_angle_glm.md),
[method_owl_logistic](https://jaredhuling.org/personalized/reference/method_owl_logistic.md)
and
[method_cox](https://jaredhuling.org/personalized/reference/method_cox.md)
for the interpretation of each contrast.

## References

Chen S, Tian L, Cai T and Yu M (2017), Section 2.
[doi:10.1111/biom.12676](https://doi.org/10.1111/biom.12676) .

## See also

[`fit.subgroup`](https://jaredhuling.org/personalized/reference/fit.subgroup.md)
for function which fits subgroup identification models.

[`print.individual_treatment_effects`](https://jaredhuling.org/personalized/reference/print.individual_treatment_effects.md)
for printing of objects returned by `treat.effects` or
`treatment.effects`

## Examples

``` r
library(personalized)

set.seed(123)
n.obs  <- 500
n.vars <- 25
x <- matrix(rnorm(n.obs * n.vars, sd = 3), n.obs, n.vars)


# simulate non-randomized treatment
xbetat   <- 0.5 + 0.5 * x[,21] - 0.5 * x[,11]
trt.prob <- exp(xbetat) / (1 + exp(xbetat))
trt01    <- rbinom(n.obs, 1, prob = trt.prob)

trt      <- 2 * trt01 - 1

# simulate response
delta <- 2 * (0.5 + x[,2] - x[,3] - x[,11] + x[,1] * x[,12])
xbeta <- x[,1] + x[,11] - 2 * x[,12]^2 + x[,13]
xbeta <- xbeta + delta * trt

# continuous outcomes
y <- drop(xbeta) + rnorm(n.obs, sd = 2)

# time-to-event outcomes
surv.time <- exp(-20 - xbeta + rnorm(n.obs, sd = 1))
cens.time <- exp(rnorm(n.obs, sd = 3))
y.time.to.event  <- pmin(surv.time, cens.time)
status           <- 1 * (surv.time <= cens.time)

# create function for fitting propensity score model
prop.func <- function(x, trt)
{
    # fit propensity score model
    propens.model <- cv.glmnet(y = trt,
                               x = x, family = "binomial")
    pi.x <- predict(propens.model, s = "lambda.min",
                    newx = x, type = "response")[,1]
    pi.x
}

subgrp.model <- fit.subgroup(x = x, y = y,
                             trt = trt01,
                             propensity.func = prop.func,
                             loss   = "sq_loss_lasso",
                             nfolds = 3)    # option for cv.glmnet

trt_eff <- treatment.effects(subgrp.model)
str(trt_eff)
#> List of 2
#>  $ delta: num [1:500] 0.533 15.571 1.365 10.705 20.995 ...
#>   ..- attr(*, "comparison.trts")= int 1
#>   ..- attr(*, "reference.trt")= int 0
#>   ..- attr(*, "trts")= int [1:2] 0 1
#>  $ gamma: num NA
#>  - attr(*, "class")= chr [1:2] "individual_treatment_effects" "list"
treatment.effects(subgrp.model, newx = x[1:3, , drop = FALSE])$delta
#> [1]  0.5330919 15.5705475  1.3649044
#> attr(,"comparison.trts")
#> [1] 1
#> attr(,"reference.trt")
#> [1] 0
#> attr(,"trts")
#> [1] 0 1

trt_eff
#> Summary of individual treatment effects: 
#> E[Y|T=1, X] - E[Y|T=0, X]
#> 
#>    Min. 1st Qu.  Median    Mean 3rd Qu.    Max. 
#> -25.661  -3.245   3.926   4.070  10.995  34.932 


library(survival)
subgrp.model.cox <- fit.subgroup(x = x, y = Surv(y.time.to.event, status),
                           trt = trt01,
                           propensity.func = prop.func,
                           loss   = "cox_loss_lasso",
                           nfolds = 3)              # option for cv.glmnet

trt_eff_c <- treatment.effects(subgrp.model.cox)
str(trt_eff_c)
#> List of 2
#>  $ delta: num NA
#>  $ gamma: num [1:500] 1.362 0.973 1.527 0.897 1.236 ...
#>   ..- attr(*, "comparison.trts")= int 1
#>   ..- attr(*, "reference.trt")= int 0
#>   ..- attr(*, "trts")= int [1:2] 0 1
#>   ..- attr(*, "scale")= chr "Cox score transform exp(-score), not a survival time ratio"
#>  - attr(*, "class")= chr [1:2] "individual_treatment_effects" "list"

trt_eff_c
#> Cox score transform exp(-score), not a survival time ratio 
#>    Min. 1st Qu.  Median    Mean 3rd Qu.    Max. 
#>  0.3656  0.8367  1.0695  1.1264  1.3357  2.6774 
```
