# Fitted propensity scores and treatment-specific outcome models

Estimates assignment probabilities or treatment-specific outcomes.
Training predictions and predictions for new observations use separate
fits when cross-fitting is enabled.

## Usage

``` r
fit.nuisance(learner, x, trt, y = NULL, match.id = NULL)

# S3 method for class 'nuisance_fitted'
predict(object, newx = NULL, type = NULL, ...)

# S3 method for class 'nuisance_fitted'
print(x, ...)
```

## Arguments

- learner:

  A function created by
  [`create.propensity.function`](https://jaredhuling.org/personalized/reference/create.propensity.function.md)
  or
  [`create.augmentation.function`](https://jaredhuling.org/personalized/reference/create.augmentation.function.md).

- x:

  Matrix of pretreatment covariates. For
  [`print()`](https://rdrr.io/r/base/print.html), a fitted nuisance
  model.

- trt:

  Treatment received. The order of the observed factor levels determines
  the column order. Other treatment values are sorted.

- y:

  Outcome vector or right-censored `Surv` response for an outcome model.
  For binary factors we code the second level as 1. Propensity score
  models use only `x` and `trt`.

- match.id:

  Optional identifier for each matched set. Members of each set remain
  together during cross-fitting and during tuning of penalized
  regression and XGBoost models.

- object:

  A fitted nuisance model.

- newx:

  Matrix of new covariates in training order. Omit to obtain the
  predictions used for estimation on the training sample.

- type:

  By default return probabilities or conditional means on the response
  scale. Use `"link"` for the outcome linear predictors. Cox models
  return log relative hazards and support only `"link"`.

- ...:

  Unused.

## Value

`fit.nuisance()` returns a `nuisance_fitted` object with the treatment
levels `trts`, `role`, `family`, `scale`, cross-fitting assignments
`foldid` (or `NULL`), training predictions `training` on the specified
scale and the full training fit `model`. With XGBoost tuning,
`tuning$full` gives the model label, candidate counts, validation losses
and selected counts for the full training fit. With cross-fitting,
`tuning$folds[[j]]` gives the corresponding results with fold `j`
excluded. Constant outcomes require no tuning.
[`predict()`](https://rdrr.io/r/stats/predict.html) returns a matrix
with one row per patient and one named column per treatment.

## Details

A nuisance model estimates a quantity used in fitting or evaluating the
treatment rule. For example, a logistic outcome regression estimates the
event probability under each treatment. We can average the corresponding
log odds to construct an offset, or use the probabilities separately
when evaluating a fixed rule in an independent randomized sample.

With cross-fitting, we fit and tune the nuisance model excluding each
fold in turn. We retain the predictions for the omitted observations. A
separate fit to all training observations supplies predictions for
`newx`. Passing the original covariates as `newx` therefore generally
gives different predictions from omitting `newx`. With
`crossfit = FALSE`, both use the same fit.

## Built-in models

By default, both functions use
[`cv.glmnet`](https://glmnet.stanford.edu/reference/cv.glmnet.html). The
outcome regression includes treatment, the covariates and their
interactions with treatment. With `learner = "gam"` or
`learner = "xgboost"`, we fit a separate regression within each
treatment group. The outcome family determines the conditional mean
model, with identity, logit and log links for Gaussian, binomial and
Poisson outcomes, respectively. Cox outcomes require the default learner
or a user-specified model.

Propensity models estimate the probability of the second treatment for
two treatments. For three or more treatments we fit a multinomial model
with one probability per treatment. The first treatment is the reference
for [`multinom`](https://rdrr.io/pkg/mgcv/man/multinom.html).

For `"gam"`, [`gam`](https://rdrr.io/pkg/mgcv/man/gam.html) estimates
smoothing parameters by restricted maximum likelihood. The controls in
`learner.args` are the cubic regression spline basis dimension `k`
(default 5, minimum 3) and `select` (default `TRUE`) for an additional
penalty on the null space of each smooth. Within each training sample, a
covariate with fewer than `k` distinct values enters linearly. To
include specific covariates as linear terms, supply their names or
column indices in `learner.args$linear`. For example,
`list(linear = c("age", "dose"))` specifies linear associations for age
and dose. Constant covariates are omitted.

For `"xgboost"`,
[`xgb.train`](https://rdrr.io/pkg/xgboost/man/xgb.train.html) fits
boosted trees. The controls and defaults are `nrounds = 100`,
`max_depth = 3`, `eta = 0.05`, `min_child_weight = 1`, `subsample = 1`,
`colsample_bytree = 1`, `lambda = 1`, `alpha = 0` and `nthread = 1`.
These settings apply to the nuisance model alone. The outcome family or
number of treatments determines the loss.

A single `nrounds` fixes the number of boosting iterations. A vector of
distinct positive integers specifies the candidates for
cross-validation, e.g., `list(nrounds = c(25, 50, 100), nfolds = 3)`.
The default is five tuning folds, limited by the number of independent
units. Alternatively, supply `foldid` in `learner.args` with one entry
per observation. Within each training sample we use only the
corresponding entries. Each model requires at least two tuning folds.
Each inner training sample must contain all classes for classification
and at least one positive count for Poisson regression.

We minimize the average validation loss over observations, using squared
error for Gaussian outcomes and negative log likelihood for the other
families, omitting terms independent of the prediction. Ties favor fewer
iterations. We select the number of iterations separately for each
treatment-specific outcome regression and refit each model to its
training sample. The omitted cross-fitting fold has no role in this
selection.

Both learners use dense matrices. If all patients receiving a treatment
in a training sample have the same outcome, its observed value estimates
the mean for that treatment. An event probability of zero or one or a
mean count of zero precludes a finite prediction on the link scale.

## User-specified models

The helper functions accept a custom `learner`. For each training
sample, the package calls it with named arguments `x`, `trt`, `y` for an
outcome model, and `match.id` if declared. It must return a function of
a new covariate matrix. The function returns a numeric matrix with one
column named for each treatment on the scale requested in the helper.
For a binary propensity model it can also return a vector of
probabilities for the second level. Any additional tuning and
preprocessing must use the supplied training rows only.

## Worked example

Cross-fitting, tuning and prediction for new patients.
[`vignette("efficiency_augmentation_personalized", package = "personalized")`](https://jaredhuling.org/personalized/articles/efficiency_augmentation_personalized.md).

## References

Chernozhukov et al. (2018), Section 3, for cross-fitting.
[doi:10.1111/ectj.12097](https://doi.org/10.1111/ectj.12097) .

Wood SN (2011). Fast stable restricted maximum likelihood and marginal
likelihood estimation of semiparametric generalized linear models.
[doi:10.1111/j.1467-9868.2010.00749.x](https://doi.org/10.1111/j.1467-9868.2010.00749.x)
.

Wood SN, Pya N and Saefken B (2016). Smoothing parameter and model
selection for general smooth models.
[doi:10.1080/01621459.2016.1180986](https://doi.org/10.1080/01621459.2016.1180986)
.

Chen T and Guestrin C (2016). XGBoost: A scalable tree boosting system.
[doi:10.1145/2939672.2939785](https://doi.org/10.1145/2939672.2939785) .

## See also

[`fit.subgroup`](https://jaredhuling.org/personalized/reference/fit.subgroup.md),
[`crossfit.subgroup`](https://jaredhuling.org/personalized/reference/crossfit.subgroup.md),
[`treatment.effects`](https://jaredhuling.org/personalized/reference/treatment.effects.md)
and
[`policy.value`](https://jaredhuling.org/personalized/reference/policy.value.md).

## Examples

``` r
set.seed(104)
x <- matrix(rnorm(360), 120, 3)
a <- rep(0:1, 60)
y <- rbinom(120, 1, plogis(x[, 1] * a))
outcome <- create.augmentation.function("binomial", nfolds.crossfit = 3,
                cv.glmnet.args = list(nfolds = 3))
model <- fit.nuisance(outcome, x, a, y)
head(predict(model))
#>              0         1
#> [1,] 0.5335902 0.5081623
#> [2,] 0.5335902 0.5791092
#> [3,] 0.5335902 0.5802660
#> [4,] 0.4625000 0.4625000
#> [5,] 0.6250000 0.6250000
#> [6,] 0.6250000 0.6250000
predict(model, matrix(c(0, 1, 0), nrow = 1))
#>              0         1
#> [1,] 0.5416667 0.5416667
```
