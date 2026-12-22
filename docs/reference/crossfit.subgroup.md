# Cross-fitted predictions of benefit and treatment recommendations

Estimates the benefit score and recommended treatment for each patient
using the observations outside the patient's fold.

## Usage

``` r
crossfit.subgroup(model, nfolds = 5L, foldid = NULL)
```

## Arguments

- model:

  A
  [`fit.subgroup`](https://jaredhuling.org/personalized/reference/fit.subgroup.md)
  fit with `retcall = TRUE`.

- nfolds:

  Number of folds. With matched data we assign entire sets to folds and
  use at most one fold per set.

- foldid:

  Optional vector of fold labels, one per patient. These supersede
  `nfolds`. Each matched set must remain in a single fold.

## Value

A `subgroup_crossfit` list in the original observation order with the
treatments received in `trt.received` and components `foldid`
(consecutive integer labels), `benefit.scores`, `recommended.trts`,
`threshold` (the training cutoff), and `delta` (estimated conditional
mean differences when defined). The matrices `propensity` and
`outcome.mean` contain assignment probabilities and conditional means,
respectively, in treatment order. A component is `NULL` if unavailable,
e.g., for an outcome regression supplied as a function returning only
the common offset or for conditional mean predictions from a Cox model.

## Details

Cross-fitting the outcome model alone leaves the patient's outcome in
the estimation of the benefit score. The function `crossfit.subgroup()`
repeats the fitting procedure within each training sample, including
estimation of the propensity scores, outcome regression, selection of
tuning parameters and estimation of any quantile cutoff.

We use the data and fitting arguments in `model$call`. We subset any
prespecified folds for tuning and nuisance estimation to the training
observations. Each training sample must contain all treatments and
enough groups for each inner partition. Functions supplied by the user
should estimate all parameters using only the data passed to them.
Choose the model specification before cross-fitting.

For a rule fitted with balancing weights, supply a weight function to
[`fit.subgroup`](https://jaredhuling.org/personalized/reference/fit.subgroup.md).
We compute one set of weights per outer training sample. The same
weights apply across any inner folds used for outcome augmentation.
There are no predicted weights or assignment probabilities for the
omitted patients.

The predictions correspond to different rules across folds. Supplying
the complete object to
[`policy.value`](https://jaredhuling.org/personalized/reference/policy.value.md)
gives a point estimate based on the predictions for the omitted
observations.

## Worked example

Value of rules estimated on complementary folds.
[`vignette("treatment_rule_evaluation", package = "personalized")`](https://jaredhuling.org/personalized/articles/treatment_rule_evaluation.md).

## References

Chernozhukov et al. (2018), Section 3, for cross-fitting.
[doi:10.1111/ectj.12097](https://doi.org/10.1111/ectj.12097) .

## See also

[`fit.nuisance`](https://jaredhuling.org/personalized/reference/fit.nuisance.md),
[`validate.subgroup`](https://jaredhuling.org/personalized/reference/validate.subgroup.md),
[`treatment.effects`](https://jaredhuling.org/personalized/reference/treatment.effects.md).

## Examples

``` r
set.seed(16)
x <- matrix(rnorm(360), 120, 3)
trt <- rep(0:1, 60)
y <- x[, 1] * trt + rnorm(120)
design <- create.propensity.function(probabilities = 0.5)
fit <- fit.subgroup(x, y, trt, design, loss = "sq_loss_lasso", nfolds = 3)
cv <- crossfit.subgroup(fit, nfolds = 3)
head(cbind(cv$foldid, cv$delta, cv$recommended.trts))
#>      [,1]       [,2] [,3]
#> [1,]    2  1.4124639    1
#> [2,]    2 -0.5719385    0
#> [3,]    2  1.6808342    1
#> [4,]    1 -0.4014224    0
#> [5,]    1  0.5586213    1
#> [6,]    2 -0.7935744    0
```
