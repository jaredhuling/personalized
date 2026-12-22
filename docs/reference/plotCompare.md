# Comparison of fitted and validated subgroup identification models

Compares outcome distributions or estimated mean outcomes across
subgroup identification models.

## Usage

``` r
plotCompare(
  ...,
  type = c("boxplot", "density", "interaction", "conditional"),
  avg.line = TRUE
)
```

## Arguments

- ...:

  Objects returned by
  [`fit.subgroup`](https://jaredhuling.org/personalized/reference/fit.subgroup.md)
  or
  [`validate.subgroup`](https://jaredhuling.org/personalized/reference/validate.subgroup.md).

- type:

  The `"boxplot"` and `"density"` options display individual outcomes
  for fitted models and estimated subgroup means across replications for
  validated models. The `"interaction"` plot compares mean outcomes by
  treatment received and treatment recommended.

  For `"conditional"`, all models must be of the same class. For fitted
  models, we plot the estimated mean outcome as a smooth function of the
  benefit score for each treatment. For validated models, we compare
  distributions of subgroup means across replications at each quantile
  cutoff.

- avg.line:

  If `TRUE`, lines indicate the group means in density plots.

## See also

[`plot.subgroup_fitted`](https://jaredhuling.org/personalized/reference/plot.md)
for the interpretation of the plots.

## Examples

``` r
library(personalized)

set.seed(123)
n.obs  <- 100
n.vars <- 15
x <- matrix(rnorm(n.obs * n.vars, sd = 3), n.obs, n.vars)


# simulate non-randomized treatment
xbetat   <- 0.5 + 0.5 * x[,1] - 0.5 * x[,4]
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


subgrp.model.o <- fit.subgroup(x = x, y = y,
                           trt = trt01,
                           propensity.func = prop.func,
                           loss   = "owl_logistic_flip_loss_lasso",
                           nfolds = 3)

plotCompare(subgrp.model, subgrp.model.o)

```
