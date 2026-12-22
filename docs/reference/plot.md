# Plots of fitted and validated subgroup identification models

Displays outcomes by treatment received and treatment recommended, or as
a function of the estimated benefit score.

## Usage

``` r
# S3 method for class 'subgroup_fitted'
plot(
  x,
  type = c("boxplot", "density", "interaction", "conditional"),
  avg.line = TRUE,
  ...
)

# S3 method for class 'subgroup_validated'
plot(
  x,
  type = c("boxplot", "density", "interaction", "conditional", "stability"),
  avg.line = TRUE,
  ...
)
```

## Arguments

- x:

  An object returned by
  [`fit.subgroup`](https://jaredhuling.org/personalized/reference/fit.subgroup.md)
  or
  [`validate.subgroup`](https://jaredhuling.org/personalized/reference/validate.subgroup.md).

- type:

  The `"boxplot"` and `"density"` options display the distribution of
  individual outcomes for a fitted model or of estimated subgroup means
  across replications for a validated model.

  The `"interaction"` plot displays the estimated mean outcome for each
  combination of treatment received and treatment recommended. With two
  treatments, crossing lines indicate that the estimated differences in
  means have opposite signs in the two subgroups. For a validated model,
  the bars extend one between-replication standard deviation above and
  below each mean.

  For a fitted model, `"conditional"` displays a smooth estimate of the
  mean outcome as a function of the benefit score for each treatment
  received. For a validated model, it displays the distribution of
  subgroup means across replications for each cutoff in
  `benefit.score.quantiles`.

  For a validated model with two treatments and coefficient estimates,
  `"stability"` displays the selection frequency of each covariate
  selected at least once and the median and range of its nonzero
  estimates.

- avg.line:

  If `TRUE`, lines indicate the group means in density plots.

- ...:

  Unused.

## See also

[`fit.subgroup`](https://jaredhuling.org/personalized/reference/fit.subgroup.md),
[`validate.subgroup`](https://jaredhuling.org/personalized/reference/validate.subgroup.md)
and
[`plotCompare`](https://jaredhuling.org/personalized/reference/plotCompare.md).

## Examples

``` r
library(personalized)

set.seed(123)
n.obs  <- 250
n.vars <- 15
x <- matrix(rnorm(n.obs * n.vars, sd = 3), n.obs, n.vars)


# simulate non-randomized treatment
xbetat   <- 0.5 + 0.5 * x[,11] - 0.5 * x[,13]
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
#>                                    6.09734 
#> Est of E[Y|T=1,Recom=1]-E[Y|T=/=1,Recom=1] 
#>                                   15.36869 
#> 
#> $avg.outcomes
#>            Recommended 0 Recommended 1
#> Received 0     -14.84435     -26.09056
#> Received 1     -20.94169     -10.72186
#> 
#> $sample.sizes
#>            Recommended 0 Recommended 1
#> Received 0            17            82
#> Received 1            84            67
#> 
#> $overall.subgroup.effect
#> [1] 11.86083
#> 

plot(subgrp.model)


plot(subgrp.model, type = "boxplot")


plot(subgrp.model, type = "interaction")


plot(subgrp.model, type = "conditional")
#> `geom_smooth()` using formula = 'y ~ s(x, bs = "cs")'


valmod <- validate.subgroup(subgrp.model, B = 3,
                          method = "training_test_replication",
                          benefit.score.quantiles = c(0.25, 0.5, 0.75),
                          train.fraction = 0.75)

plot(valmod)



plot(valmod, type = "interaction")


# Subgroup means at the 25th, 50th and 75th percentiles of the score
plot(valmod, type = "conditional")


# Covariate selection frequencies across replications
# plot(valmod, type = "stability")
```
