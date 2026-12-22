# Validation of subgroup identification models

Estimates subgroup treatment effects by repeated sample splitting or
bootstrap bias correction.

## Usage

``` r
validate.subgroup(
  model,
  B = 50L,
  method = c("training_test_replication", "boot_bias_correction"),
  train.fraction = 0.75,
  benefit.score.quantiles = c(0.1666667, 0.3333333, 0.5, 0.6666667, 0.8333333),
  parallel = FALSE
)
```

## Arguments

- model:

  A model fitted by
  [`fit.subgroup`](https://jaredhuling.org/personalized/reference/fit.subgroup.md)
  with `retcall = TRUE`.

- B:

  Number of replications, an integer of at least two.

- method:

  With `"training_test_replication"`, we fit the model on each training
  sample and estimate subgroup effects on the corresponding test sample.
  With `"boot_bias_correction"`, we estimate and subtract the optimism
  in the original estimates using the bootstrap (Harrell et al., 1996).

- train.fraction:

  Proportion of observations or matched sets assigned to the training
  sample in each split. Applies only to `"training_test_replication"`.

- benefit.score.quantiles:

  Probabilities strictly between 0 and 1. We use the corresponding
  quantiles of the training sample benefit scores as additional cutoffs.
  For example, `0.5` gives the training sample median.

- parallel:

  If `TRUE`, replications run in parallel when a `foreach` backend is
  registered. This option also sets `parallel = FALSE` in the model
  fitting call to avoid nested parallelism.

## Value

An object of class `"subgroup_validated"`

- avg.results:

  Averages of the subgroup estimates across replications using the
  cutoff specified in
  [`fit.subgroup()`](https://jaredhuling.org/personalized/reference/fit.subgroup.md).

- se.results:

  Between-replication standard deviations for `avg.results`.

- boot.results:

  Results for each replication, including coefficient estimates when
  available.

- avg.quantile.results:

  Averages of the subgroup estimates for each quantile specified in
  `benefit.score.quantiles`.

- se.quantile.results:

  Between-replication standard deviations for `avg.quantile.results`.

- boot.results.quantiles:

  Results for each replication and quantile.

- valid.replicates:

  Number of finite estimates of each subgroup effect at the cutoff
  specified in
  [`fit.subgroup()`](https://jaredhuling.org/personalized/reference/fit.subgroup.md).

- target, weight.type:

  Target population and source of the weights.

- tau:

  Time horizon for restricted mean survival, when applicable.

- family:

  Outcome family.

- loss:

  Loss used to fit the benefit score.

- method:

  Method used for subgroup identification.

- n.trts:

  Number of treatment levels.

- trts:

  Treatment levels.

- comparison.trts:

  Treatment levels other than the reference.

- reference.trt:

  Reference treatment.

- larger.outcome.better:

  Whether larger outcomes are preferable.

- cutpoint:

  Benefit score cutoff value used for determining subgroups

- val.method:

  Method used for validation

- iterations:

  Number of replications used in the validation process

- nobs:

  Number of observations in `x` provided to
  [`fit.subgroup`](https://jaredhuling.org/personalized/reference/fit.subgroup.md)

- nvars:

  Number of variables in `x` provided to
  [`fit.subgroup`](https://jaredhuling.org/personalized/reference/fit.subgroup.md)

## Details

We estimate weighted means within combinations of treatment received and
treatment recommended. For each recommendation we compare patients who
received that treatment with patients who received any other treatment.
The overall contrast compares all patients who received the recommended
treatment with all patients who received another treatment. See
[`subgroup.effects`](https://jaredhuling.org/personalized/reference/subgroup.effects.md)
for the definitions and
[`policy.value`](https://jaredhuling.org/personalized/reference/policy.value.md)
for evaluation of a fixed treatment rule.

We estimate cutoffs in each training sample. For balancing weights,
[`fit.subgroup()`](https://jaredhuling.org/personalized/reference/fit.subgroup.md)
requires a weight function for validation. We compute the weights
separately in each training and test sample. For bootstrap bias
correction we recompute the weights in each bootstrap sample and retain
the original weights for the original sample. When weights depend on
sample characteristics, e.g., stratum frequencies, compute those
quantities within the function.

A bootstrap sample can include several copies of a patient. We assign
all copies to the same fold when selecting tuning parameters. Otherwise,
the validation error is computed in part on patients used for fitting,
which favors complex models and overstates the optimism. Functions that
accept `match.id` receive an identifier for the copies of each patient.
Some optimism can remain after the correction. In simulations with 300
patients and 50 covariates, repeated sample splitting had less bias.

For propensity score weighting we retain the original design weights for
observations in the evaluation sample. Both weight functions and
propensity score models must exclude outcomes. The standard deviations
describe variation across replications. They do not quantify sampling
uncertainty in the value of the estimated treatment rule. Empty cells
yield missing estimates.

## Worked example

Repeated sample splitting and bootstrap bias correction.
[`vignette("treatment_rule_evaluation", package = "personalized")`](https://jaredhuling.org/personalized/articles/treatment_rule_evaluation.md).

## References

Chen, S., Tian, L., Cai, T. and Yu, M. (2017), A general statistical
framework for subgroup identification and comparative treatment scoring.
Biometrics. [doi:10.1111/biom.12676](https://doi.org/10.1111/biom.12676)
.

Harrell, F. E., Lee, K. L., and Mark, D. B. (1996). Tutorial in
biostatistics multivariable prognostic models: issues in developing
models, evaluating assumptions and adequacy, and measuring and reducing
errors. Statistics in medicine, 15, 361-387.
<https://pubmed.ncbi.nlm.nih.gov/8668867/>

Huling, J.D. and Yu, M. (2021), Subgroup Identification Using the
personalized Package. Journal of Statistical Software 98(5), 1-60.
[doi:10.18637/jss.v098.i05](https://doi.org/10.18637/jss.v098.i05) .

## See also

[`fit.subgroup`](https://jaredhuling.org/personalized/reference/fit.subgroup.md),
[`plot.subgroup_validated`](https://jaredhuling.org/personalized/reference/plot.md)
and
[`print.subgroup_validated`](https://jaredhuling.org/personalized/reference/print.md).

## Examples

``` r
library(personalized)

set.seed(123)
n.obs  <- 500
n.vars <- 20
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
                             nfolds = 3)


x.test <- matrix(rnorm(10 * n.obs * n.vars, sd = 3), 10 * n.obs, n.vars)


# simulate non-randomized treatment
xbetat.test   <- 0.5 + 0.5 * x.test[,11] - 0.5 * x.test[,13]
trt.prob.test <- exp(xbetat.test) / (1 + exp(xbetat.test))
trt01.test    <- rbinom(10 * n.obs, 1, prob = trt.prob.test)

trt.test      <- 2 * trt01.test - 1

# simulate response
delta.test <- 2 * (0.5 + x.test[,2] - x.test[,3] - x.test[,11] + x.test[,1] * x.test[,12])
xbeta.test <- x.test[,1] + x.test[,11] - 2 * x.test[,12]^2 + x.test[,13]
xbeta.test <- xbeta.test + delta.test * trt.test

y.test <- drop(xbeta.test) + rnorm(10 * n.obs, sd = 2)

valmod <- validate.subgroup(subgrp.model, B = 2,
                            method = "training_test_replication",
                            train.fraction = 0.75)
valmod
#> Target population  population 
#> family:  gaussian 
#> loss:    sq_loss_lasso 
#> method:  weighting 
#> 
#> validation method:  training_test_replication 
#> cutpoint:           0 
#> replications:       2 
#> 
#> benefit score: f(x), 
#> Trt recom = 1*I(f(x)>c)+0*I(f(x)<=c) where c is 'cutpoint'
#> 
#> Average Test Set Outcomes:
#>                                          Recommended 0
#> Received 0   -24.6386 (resampling SD = 3.2025, n = 13)
#> Received 1 -17.5581 (resampling SD = 1.8924, n = 39.5)
#>                                          Recommended 1
#> Received 0 -23.1746 (resampling SD = 7.9863, n = 41.5)
#> Received 1   -12.5447 (resampling SD = 4.8997, n = 31)
#> 
#> Treatment effects conditional on subgroups:
#> Est of E[Y|T=0,Recom=0]-E[Y|T=/=0,Recom=0] 
#> -7.0805 (resampling SD = 5.0949, n = 52.5) 
#> Est of E[Y|T=1,Recom=1]-E[Y|T=/=1,Recom=1] 
#> 10.6299 (resampling SD = 3.0866, n = 72.5) 
#> 
#> Est of 
#> E[Y|Trt received = Trt recom] - E[Y|Trt received =/= Trt recom]:                               
#> 4.476 (resampling SD = 1.9268) 

print(valmod, which.quant = c(4, 5))
#> Target population  population 
#> family:  gaussian 
#> loss:    sq_loss_lasso 
#> method:  weighting 
#> 
#> validation method:  training_test_replication 
#> cutpoint:           Quant_67 
#> replications:       2 
#> 
#> benefit score: f(x), 
#> Trt recom = 1*I(f(x)>c)+0*I(f(x)<=c) where c is 'cutpoint'
#> 
#> Average Test Set Outcomes:
#>                                          Recommended 0
#> Received 0  -15.9328 (resampling SD = 11.4063, n = 27)
#> Received 1 -18.1015 (resampling SD = 2.7887, n = 57.5)
#>                                          Recommended 1
#> Received 0 -38.0655 (resampling SD = 6.0134, n = 27.5)
#> Received 1   -8.6786 (resampling SD = 10.3422, n = 13)
#> 
#> Treatment effects conditional on subgroups:
#>  Est of E[Y|T=0,Recom=0]-E[Y|T=/=0,Recom=0] 
#>   2.1687 (resampling SD = 14.195, n = 84.5) 
#>  Est of E[Y|T=1,Recom=1]-E[Y|T=/=1,Recom=1] 
#> 29.3868 (resampling SD = 16.3556, n = 40.5) 
#> 
#> Est of E[Y|Trt received = Trt recom] - E[Y|Trt received =/= Trt recom]:                                  
#> 10.3977 (resampling SD = 16.0615) 
#> 
#> <===============================================>
#> 
#> family:  gaussian 
#> loss:    sq_loss_lasso 
#> method:  weighting 
#> 
#> validation method:  training_test_replication 
#> cutpoint:           Quant_83 
#> replications:       2 
#> 
#> benefit score: f(x), 
#> Trt recom = 1*I(f(x)>c)+0*I(f(x)<=c) where c is 'cutpoint'
#> 
#> Average Test Set Outcomes:
#>                                          Recommended 0
#> Received 0    -20.6979 (resampling SD = 7.038, n = 39)
#> Received 1 -17.3629 (resampling SD = 1.9126, n = 65.5)
#>                                          Recommended 1
#> Received 0 -34.7671 (resampling SD = 3.4671, n = 15.5)
#> Received 1   -10.1797 (resampling SD = 21.9671, n = 5)
#> 
#> Treatment effects conditional on subgroups:
#> Est of E[Y|T=0,Recom=0]-E[Y|T=/=0,Recom=0] 
#> -3.335 (resampling SD = 8.9506, n = 104.5) 
#> Est of E[Y|T=1,Recom=1]-E[Y|T=/=1,Recom=1] 
#>   24.5873 (resampling SD = 18.5, n = 20.5) 
#> 
#> Est of E[Y|Trt received = Trt recom] - E[Y|Trt received =/= Trt recom]:                                 
#> 1.8934 (resampling SD = 11.5853) 
```
