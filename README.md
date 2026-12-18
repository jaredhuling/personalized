[![version](http://www.r-pkg.org/badges/version/personalized)](https://cran.r-project.org/package=personalized)
[![R package checks](https://github.com/jaredhuling/personalized/actions/workflows/check.yaml/badge.svg)](https://github.com/jaredhuling/personalized/actions/workflows/check.yaml)
[![codecov](https://codecov.io/gh/jaredhuling/personalized/branch/master/graph/badge.svg)](https://app.codecov.io/gh/jaredhuling/personalized)
[![](http://cranlogs.r-pkg.org/badges/personalized)](https://cran.r-project.org/package=personalized)

<img src="man/figures/sticker.png" align="right" width="15%" height="15%" />

# Overview of `personalized`

The `personalized` package implements the subgroup identification
framework of [Chen et al. (2017)](https://doi.org/10.1111/biom.12676)
for randomized trials and observational studies. The aim is to identify
subgroups of patients who are expected to benefit from the same
treatment. Treatment effects can be estimated within these subgroups,
and the mean outcome under the resulting treatment rule can be compared
with that under an alternative rule.

<img src="man/figures/overview.png" alt="Estimation of benefit scores with fit.subgroup(), prediction of treatment recommendations, comparison of mean outcomes within subgroups and internal validation by resampling." width="100%" />

## Methods

See `?personalized_methods` for an index of the methods in
`fit.subgroup()`. Each loss has a help topic. For example,
`?sq_loss_group_angle` describes how the group lasso selects covariates
across treatments. The vignette
`vignette("methods", package = "personalized")` gives the loss
functions, the interpretation of the scores and references for each
method.

## Development version

With `augment.func = TRUE` in `fit.subgroup()`, the choice of loss
determines how we use the estimated outcome under each treatment. For
example, with `loss = "logistic_loss_lasso"` we use the fitted
probabilities to calculate a linear correction to the logistic loss. We
need these probabilities only when fitting the score. With a log odds
offset we also need the offset when estimating risk differences for new
patients. See `?linear_augmentation` and `?treatment.effects`.

For three or more treatments, `sq_loss_angle` fits the multivariate
regression of Qi, Liu, Fu and Liu (2020). The options
`sq_loss_rd_angle`, `logistic_loss_angle` and `poisson_loss_angle` use
simplex contrasts in a penalized regression for the observed response.
With `sq_loss_group_angle` we can select covariates jointly across
treatments in the scalar squared error regression.

For an independently evaluated rule in a randomized trial,
`policy.value()` estimates the mean outcome under the rule or the
difference in means under two rules. The default in `fit.subgroup()` is
population weighting. To estimate subgroup effects in the overlap
population, specify `target = "overlap"` and check
`fit$weight.diagnostics`.

Models saved with 0.2.8 lack the weights stored by 0.2.9. Rerun
`fit.subgroup()` before prediction or validation. See
[NEWS](https://github.com/jaredhuling/personalized/blob/HEAD/NEWS.md)
for changes to treatment recommendations and effect estimates.

## Documentation

- [Package website](https://jaredhuling.org/personalized/)
- [Examples of subgroup identification and
  validation](https://jaredhuling.org/personalized/articles/usage_of_the_personalized_package.html)
- [Function
  reference](https://jaredhuling.org/personalized/reference/index.html)

# Installation

The released version is available from CRAN.

``` r
install.packages("personalized")
```

The development version is available from GitHub.

``` r
devtools::install_github("jaredhuling/personalized")
```

For a local copy of the repository, use `R CMD INSTALL personalized`
from the parent directory.

# Example with two treatments

We use simulated data with a continuous outcome and two treatments,
`Ctrl` and `Trt`.

``` r
library(personalized)
```

## Propensity score estimation

The propensity function returns the estimated probability of receiving
`Trt` given the covariates.

``` r
prop.func <- function(x, trt)
{
    # fit propensity score model
    propens.model <- cv.glmnet(y = trt,
                               x = x, family = "binomial")
    pi.x <- predict(propens.model, s = "lambda.min",
                    newx = x, type = "response")[,1]
    pi.x
}
```

## Estimation of the benefit score

``` r
subgrp.model <- fit.subgroup(x = x, y = y,
                             trt = trt,
                             propensity.func = prop.func,
                             loss   = "sq_loss_lasso",
                             nfolds = 5)              # option for cv.glmnet
```

## Estimated subgroups and selected covariates

``` r
summary(subgrp.model)
```

    ## Target population  population
    ## family:    gaussian
    ## loss:      sq_loss_lasso
    ## method:    weighting
    ## cutpoint:  0
    ## propensity
    ## function:  propensity.func
    ##
    ## benefit score: f(x),
    ## Trt recom = Trt*I(f(x)>c)+Ctrl*I(f(x)<=c) where c is 'cutpoint'
    ##
    ## Average Outcomes:
    ##                Recommended Ctrl    Recommended Trt
    ## Received Ctrl -3.9319 (n = 109) -21.2055 (n = 122)
    ## Received Trt  -25.078 (n = 112)   -8.326 (n = 157)
    ##
    ## Treatment effects conditional on subgroups:
    ## Est of E[Y|T=Ctrl,Recom=Ctrl]-E[Y|T=/=Ctrl,Recom=Ctrl]
    ##                                      21.1461 (n = 221)
    ##     Est of E[Y|T=Trt,Recom=Trt]-E[Y|T=/=Trt,Recom=Trt]
    ##                                      12.8795 (n = 279)
    ##
    ## These in-sample estimates can be optimistic. Use validate.subgroup() for resampling diagnostics.
    ##
    ## ---------------------------------------------------
    ##
    ## Benefit score quantiles (f(X) for Trt vs Ctrl):
    ##      0%     25%     50%     75%    100%
    ## -9.2792 -1.8237  0.5011  2.5977  9.6376
    ##
    ## ---------------------------------------------------
    ##
    ## Summary of individual treatment effects:
    ## E[Y|T=Trt, X] - E[Y|T=Ctrl, X]
    ##
    ##     Min.  1st Qu.   Median     Mean  3rd Qu.     Max.
    ## -18.5583  -3.6474   1.0023   0.9507   5.1954  19.2753
    ## Benefit score coefficients
    ## 5 of 50 predictors selected
    ##             Trt-vs-Ctrl
    ## (Intercept)      0.5463
    ## V2               0.9827
    ## V11             -0.4356
    ## V17             -0.1532
    ## V32              0.0326
    ## V35              0.1007

## Validation by repeated training and test splits

``` r
val.model <- validate.subgroup(subgrp.model, B = 100,
                               method = "training_test_replication",
                               train.fraction = 0.75)
```

## Subgroup effect estimates

``` r
print(val.model, digits = 2, sample.pct = TRUE)
```

    ## Target population  population
    ## family:  gaussian
    ## loss:    sq_loss_lasso
    ## method:  weighting
    ##
    ## validation method:  training_test_replication
    ## cutpoint:           0
    ## replications:       100
    ##
    ## benefit score: f(x),
    ## Trt recom = Trt*I(f(x)>c)+Ctrl*I(f(x)<=c) where c is 'cutpoint'
    ##
    ## Average Test Set Outcomes:
    ##                                    Recommended Ctrl
    ## Received Ctrl -10.93 (resampling SD = 8.22, 20.09%)
    ## Received Trt  -15.55 (resampling SD = 6.49, 23.76%)
    ##                                    Recommended Trt
    ## Received Ctrl -17.12 (resampling SD = 6.6, 26.11%)
    ## Received Trt   -14.7 (resampling SD = 8.8, 30.04%)
    ##
    ## Treatment effects conditional on subgroups:
    ## Est of E[Y|T=Ctrl,Recom=Ctrl]-E[Y|T=/=Ctrl,Recom=Ctrl]
    ##                   4.62 (resampling SD = 12.93, 43.85%)
    ##     Est of E[Y|T=Trt,Recom=Trt]-E[Y|T=/=Trt,Recom=Trt]
    ##                   2.42 (resampling SD = 11.29, 56.15%)
    ##
    ## Est of
    ## E[Y|Trt received = Trt recom] - E[Y|Trt received =/= Trt recom]:
    ## 0.12 (resampling SD = 6.53)

The plot displays the distribution of the estimated mean outcomes across
test samples.

``` r
plot(val.model)
```

<img src="vignettes/vis_val-1.png" alt="" width="75%" style="display: block; margin: auto;" />

## Covariate distributions within subgroups

We display the covariates with unadjusted p-values below 0.05. Since
these covariates were used to estimate the subgroups, the comparisons
are descriptive.

``` r
summ <- summarize.subgroups(subgrp.model)
print(summ, p.value = 0.05)
```

    ##     Avg (recom Ctrl) Avg (recom Trt) Ctrl - Trt SE (recom Ctrl) SE (recom Trt)
    ## V2           -2.4161          1.9013     -4.317          0.1423         0.1298
    ## V11           1.1279         -0.7963      1.924          0.1914         0.1572
    ## V17           0.8053         -0.3715      1.177          0.2170         0.1736

## Function documentation

``` r
?fit.subgroup
?validate.subgroup
```
