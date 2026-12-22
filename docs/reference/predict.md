# Prediction of benefit scores and treatment recommendations

Computes benefit scores or treatment recommendations for new
observations.

Function to obtain predictions for weighted ksvm objects

## Usage

``` r
# S3 method for class 'subgroup_fitted'
predict(
  object,
  newx,
  type = c("benefit.score", "trt.group", "terms"),
  cutpoint = object$threshold,
  ...
)

# S3 method for class 'wksvm'
predict(object, newx, type = c("class", "linear.predictor"), ...)
```

## Arguments

- object:

  A model fitted by
  [`fit.subgroup`](https://jaredhuling.org/personalized/reference/fit.subgroup.md)
  or, for `predict.wksvm()`, by
  [`weighted.ksvm`](https://jaredhuling.org/personalized/reference/weighted.ksvm.md).

- newx:

  Design matrix with the predictors in their original order.

- type:

  Use `"benefit.score"` for the estimated scores and `"trt.group"` for
  the recommended treatments. For additive models, `"terms"` gives the
  contribution of each covariate to the score. For `predict.wksvm()`,
  `"class"` returns the predicted class and `"linear.predictor"` returns
  the fitted decision function.

- cutpoint:

  Cutoff for recommending a comparison treatment in place of the
  reference treatment. The default uses the numeric cutoff stored at
  fitting. If we specify `"median"` or a percentile such as `"quant75"`
  in the prediction call, the cutoff is calculated from the scores for
  `newx`. The recommendation for a patient can then depend on the other
  patients in `newx`. See
  [`fit.subgroup`](https://jaredhuling.org/personalized/reference/fit.subgroup.md)
  for the direction of the comparison.

- ...:

  Unused.

## Value

A vector of treatment recommendations, a vector or matrix of scores, or
the contributions to an additive score. With `type = "terms"` the rows
correspond to patients and the columns to the treatment main effect
(`"(Intercept)"`) and the original covariates in order. For three or
more treatments the third dimension indexes comparisons with the
reference treatment. Summing over columns recovers the fitted scores.
Each covariate contribution has mean zero in the training sample. A
constant or screened out covariate contributes zero.

## Details

With two treatments and weighting, the squared error score is half the
estimated mean difference. With three or more treatments the squared
error scores are differences from the reference. Logistic and Poisson
score contributions are on the linear predictor scale. Use
[`treatment.effects`](https://jaredhuling.org/personalized/reference/treatment.effects.md)
for risk differences and differences in mean counts.

## See also

[personalized_methods](https://jaredhuling.org/personalized/reference/personalized_methods.md)
for the scale of the benefit scores,
[`fit.subgroup`](https://jaredhuling.org/personalized/reference/fit.subgroup.md)
and
[`treatment.effects`](https://jaredhuling.org/personalized/reference/treatment.effects.md).

[`weighted.ksvm`](https://jaredhuling.org/personalized/reference/weighted.ksvm.md)
for fitting `weighted.ksvm` objects

## Examples

``` r
library(personalized)

set.seed(123)
n.obs  <- 500
n.vars <- 15
x <- matrix(rnorm(n.obs * n.vars, sd = 3), n.obs, n.vars)


# simulate non-randomized treatment
xbetat   <- 0.5 + 0.5 * x[,11] - 0.5 * x[,3]
trt.prob <- exp(xbetat) / (1 + exp(xbetat))
trt01    <- rbinom(n.obs, 1, prob = trt.prob)

trt      <- 2 * trt01 - 1

# simulate response
delta <- 2 * (0.5 + x[,2] - x[,3] - x[,11] + x[,1] * x[,12])
xbeta <- x[,1] + x[,11] - 2 * x[,12]^2 + x[,13]
xbeta <- xbeta + delta * trt

# continuous outcomes
y <- drop(xbeta) + rnorm(n.obs, sd = 2)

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
                            nfolds = 3)              # option for cv.glmnet

subgrp.model$subgroup.trt.effects
#> $subgroup.effects
#> Est of E[Y|T=0,Recom=0]-E[Y|T=/=0,Recom=0] 
#>                                        NaN 
#> Est of E[Y|T=1,Recom=1]-E[Y|T=/=1,Recom=1] 
#>                                   5.028754 
#> 
#> $avg.outcomes
#>            Recommended 0 Recommended 1
#> Received 0           NaN     -23.06525
#> Received 1           NaN     -18.03650
#> 
#> $sample.sizes
#>            Recommended 0 Recommended 1
#> Received 0             0           218
#> Received 1             0           282
#> 
#> $overall.subgroup.effect
#> [1] 5.028754
#> 
benefit.scores <- predict(subgrp.model, newx = x, type = "benefit.score")

rec.trt.grp <- predict(subgrp.model, newx = x, type = "trt.group")
```
