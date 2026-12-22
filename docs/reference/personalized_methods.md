# Methods for subgroup identification and treatment selection

The `method` argument of
[`fit.subgroup`](https://jaredhuling.org/personalized/reference/fit.subgroup.md)
specifies how we account for treatment assignment. We specify the loss
function, model for the benefit score and penalty separately or use the
full names below. For example,
`loss = "logistic", penalty = "group_lasso"` and
`loss = "logistic_loss_group_angle"` give the same fit for three or more
treatments. See
[`score.options`](https://jaredhuling.org/personalized/reference/score.options.md)
for the available combinations. For derivations and examples, see
[`vignette("methods", package = "personalized")`](https://jaredhuling.org/personalized/articles/methods.md).
Each loss name is also a help topic, e.g.,
[`?sq_loss_group_angle`](https://jaredhuling.org/personalized/reference/method_angle_scalar.md).

## Treatment assignment

- [method_weighting](https://jaredhuling.org/personalized/reference/method_weighting.md):

  Inverse probability weights, overlap weights and balancing weights for
  two or more treatments. `weighting`

- [method_a_learning](https://jaredhuling.org/personalized/reference/method_a_learning.md):

  Centering the treatment indicator for two treatments. `a_learning`

See
[`create.propensity.function`](https://jaredhuling.org/personalized/reference/create.propensity.function.md)
for propensity score estimation,
[`treatment.weights`](https://jaredhuling.org/personalized/reference/treatment.weights.md)
for weights and effective sample sizes,
[`create.balancing.function`](https://jaredhuling.org/personalized/reference/create.balancing.function.md)
for balancing weights,
[`covariate.balance`](https://jaredhuling.org/personalized/reference/covariate.balance.md)
for comparisons of covariate distributions, and
[`plotBalance`](https://jaredhuling.org/personalized/reference/plotBalance.md)
and
[`check.overlap`](https://jaredhuling.org/personalized/reference/check.overlap.md)
for graphical diagnostics.

## Models for the benefit score

- [method_lasso](https://jaredhuling.org/personalized/reference/method_lasso.md):

  Penalized linear benefit scores for continuous, binary and count
  outcomes. `sq_loss_lasso`, `logistic_loss_lasso`, `poisson_loss_lasso`

- [method_gam](https://jaredhuling.org/personalized/reference/method_gam.md):

  Generalized additive models for two or more treatments. The last three
  options use linear screening for two treatments. `sq_loss_gam`,
  `logistic_loss_gam`, `poisson_loss_gam`, `sq_loss_lasso_gam`,
  `logistic_loss_lasso_gam`, `poisson_loss_lasso_gam`

- [method_xgboost](https://jaredhuling.org/personalized/reference/method_xgboost.md):

  Gradient boosted trees for squared error, logistic and Poisson losses.
  `sq_loss_xgboost`, `logistic_loss_xgboost`, `poisson_loss_xgboost`

- [method_cox](https://jaredhuling.org/personalized/reference/method_cox.md):

  Penalized Cox regression for right-censored outcomes. `cox_loss_lasso`

- [method_custom](https://jaredhuling.org/personalized/reference/method_custom.md):

  User-specified loss functions and fitting procedures. `custom`

See
[`create.augmentation.function`](https://jaredhuling.org/personalized/reference/create.augmentation.function.md)
for the choice of scale for the outcome model.

## Outcome weighted learning

- [method_owl_logistic](https://jaredhuling.org/personalized/reference/method_owl_logistic.md):

  Weighted logistic classification with linear or additive scores.
  `owl_logistic_loss_lasso`, `owl_logistic_flip_loss_lasso`,
  `owl_logistic_loss_gam`, `owl_logistic_flip_loss_gam`,
  `owl_logistic_loss_lasso_gam`, `owl_logistic_flip_loss_lasso_gam`

- [method_owl_hinge](https://jaredhuling.org/personalized/reference/method_owl_hinge.md):

  Weighted support vector machines. `owl_hinge_loss`,
  `owl_hinge_flip_loss`

## Angle-based methods for three or more treatments

We estimate a score for each treatment and compare the scores with that
of a common reference treatment. The reference determines which
contrasts we report. The choice of reference does not affect the
estimated scores in the angle-based methods.

- [method_angle_multivariate](https://jaredhuling.org/personalized/reference/method_angle_multivariate.md):

  Multivariate squared error with a group lasso, group elastic net or
  ridge penalty. `sq_loss_angle`

- [method_angle_scalar](https://jaredhuling.org/personalized/reference/method_angle_scalar.md):

  Scalar squared error with a ridge, group lasso or group elastic net
  penalty. `sq_loss_rd_angle`, `sq_loss_group_angle`

- [method_angle_glm](https://jaredhuling.org/personalized/reference/method_angle_glm.md):

  Logistic and Poisson losses with ridge or group penalties.
  `logistic_loss_angle`, `poisson_loss_angle`,
  `logistic_loss_group_angle`, `poisson_loss_group_angle`

For three or more treatments we can also estimate [linear benefit
scores](https://jaredhuling.org/personalized/reference/method_lasso.md)
using modified covariates, fit a [Cox
model](https://jaredhuling.org/personalized/reference/method_cox.md) or
use [outcome weighted multinomial
classification](https://jaredhuling.org/personalized/reference/method_owl_logistic.md).

## Propensity scores and outcome regression

Set `augment.func = TRUE` to use the default outcome regression for the
selected loss. See
[linear_augmentation](https://jaredhuling.org/personalized/reference/linear_augmentation.md)
for logistic and Poisson losses and
[create.augmentation.function](https://jaredhuling.org/personalized/reference/create.augmentation.function.md)
for specifying the outcome regression.

[`fit.nuisance`](https://jaredhuling.org/personalized/reference/fit.nuisance.md)
estimates assignment probabilities or conditional means under each
treatment. By default,
[`fit.subgroup`](https://jaredhuling.org/personalized/reference/fit.subgroup.md)
retains these models when we use
[`create.propensity.function`](https://jaredhuling.org/personalized/reference/create.propensity.function.md)
and
[`create.augmentation.function`](https://jaredhuling.org/personalized/reference/create.augmentation.function.md).
For predictions from a rule estimated without each patient's fold, see
[`crossfit.subgroup`](https://jaredhuling.org/personalized/reference/crossfit.subgroup.md).

## Interpretation and evaluation

Use
[`predict.subgroup_fitted`](https://jaredhuling.org/personalized/reference/predict.md)
to obtain recommendations and
[`treatment.effects`](https://jaredhuling.org/personalized/reference/treatment.effects.md)
to convert scores to contrasts when available.
[`subgroup.effects`](https://jaredhuling.org/personalized/reference/subgroup.effects.md)
compares outcomes by treatment within each recommendation group.
[`subgroup.compare`](https://jaredhuling.org/personalized/reference/subgroup.compare.md)
estimates differences in the same treatment effect across prespecified
subgroups, including overlapping subgroups.
[`summarize.subgroups`](https://jaredhuling.org/personalized/reference/summarize.subgroups.md)
describes the patients in each subgroup.
[`validate.subgroup`](https://jaredhuling.org/personalized/reference/validate.subgroup.md)
assesses the fitting procedure by resampling.
[`policy.value`](https://jaredhuling.org/personalized/reference/policy.value.md)
estimates the mean outcome under a fixed rule or compares two rules in a
specified target population. For fixed rules it provides balance
diagnostics within recommendation groups and intervals for rule values
and differences. For cross-fitted rules it reports point estimates.
[`policy.compare`](https://jaredhuling.org/personalized/reference/policy.compare.md)
estimates differences in mean outcomes between several fixed rules and a
common reference and provides simultaneous confidence intervals.

## References

Huling JD and Yu M (2021). Subgroup identification using the
personalized package. Journal of Statistical Software, 98(5), 1-60.
[doi:10.18637/jss.v098.i05](https://doi.org/10.18637/jss.v098.i05) .

Chen S, Tian L, Cai T and Yu M (2017). A general statistical framework
for subgroup identification and comparative treatment scoring.
Biometrics, 73, 1199-1209.
[doi:10.1111/biom.12676](https://doi.org/10.1111/biom.12676) .

## See also

[fit.subgroup](https://jaredhuling.org/personalized/reference/fit.subgroup.md)

## Examples

``` r
# A randomized trial with three treatments
set.seed(721)
x <- matrix(rnorm(540), ncol = 3)
trt <- sample(1:3, nrow(x), replace = TRUE)
y <- x[, 1] + (trt - 2) * x[, 2] + rnorm(nrow(x))
fit <- fit.subgroup(x, y, trt, propensity.func = function(x, trt) 1/3,
                    loss = "sq_loss_group_angle", nfolds = 3)
head(treatment.effects(fit)$delta)
#>           2-vs-1     3-vs-1
#> [1,]  1.48854385  1.3359422
#> [2,]  0.01774321 -0.2281542
#> [3,]  3.10297451  3.9297941
#> [4,] -0.35221694 -0.4242095
#> [5,]  0.04351623 -0.4151832
#> [6,]  0.56541193  0.4121997
head(predict(fit, x, type = "trt.group"))
#> [1] 2 2 3 1 2 2
```
