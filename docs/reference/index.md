# Package index

## Estimation of benefit scores

- [`personalized`](https://jaredhuling.org/personalized/reference/personalized-package.md)
  [`personalized-package`](https://jaredhuling.org/personalized/reference/personalized-package.md)
  : Estimation of benefit scores and evaluation of treatment rules
- [`personalized_methods`](https://jaredhuling.org/personalized/reference/personalized_methods.md)
  : Methods for subgroup identification and treatment selection
- [`score.options()`](https://jaredhuling.org/personalized/reference/score.options.md)
  : Available benefit score models and penalties
- [`fit.subgroup()`](https://jaredhuling.org/personalized/reference/fit.subgroup.md)
  : Fitting subgroup identification models

## Prediction and interpretation

- [`predict(`*`<subgroup_fitted>`*`)`](https://jaredhuling.org/personalized/reference/predict.md)
  [`predict(`*`<wksvm>`*`)`](https://jaredhuling.org/personalized/reference/predict.md)
  : Prediction of benefit scores and treatment recommendations
- [`treatment.effects()`](https://jaredhuling.org/personalized/reference/treatment.effects.md)
  [`treat.effects()`](https://jaredhuling.org/personalized/reference/treatment.effects.md)
  : Calculation of covariate-conditional treatment effects
- [`summarize.subgroups()`](https://jaredhuling.org/personalized/reference/summarize.subgroups.md)
  : Summarizing covariates within estimated subgroups
- [`summary(`*`<subgroup_fitted>`*`)`](https://jaredhuling.org/personalized/reference/summary.md)
  [`summary(`*`<wksvm>`*`)`](https://jaredhuling.org/personalized/reference/summary.md)
  : Summary of results for fitted subgroup identification models
- [`print(`*`<subgroup_fitted>`*`)`](https://jaredhuling.org/personalized/reference/print.md)
  [`print(`*`<subgroup_validated>`*`)`](https://jaredhuling.org/personalized/reference/print.md)
  [`print(`*`<subgroup_summary>`*`)`](https://jaredhuling.org/personalized/reference/print.md)
  : Printing results for fitted subgroup identification models
- [`print(`*`<individual_treatment_effects>`*`)`](https://jaredhuling.org/personalized/reference/print.individual_treatment_effects.md)
  : Printing individualized treatment effects
- [`plot(`*`<subgroup_fitted>`*`)`](https://jaredhuling.org/personalized/reference/plot.md)
  [`plot(`*`<subgroup_validated>`*`)`](https://jaredhuling.org/personalized/reference/plot.md)
  : Plots of fitted and validated subgroup identification models
- [`plotCompare()`](https://jaredhuling.org/personalized/reference/plotCompare.md)
  : Comparison of fitted and validated subgroup identification models

## Propensity scores and outcome augmentation

- [`create.propensity.function()`](https://jaredhuling.org/personalized/reference/create.propensity.function.md)
  : Propensity score estimation
- [`check.overlap()`](https://jaredhuling.org/personalized/reference/check.overlap.md)
  : Check propensity score overlap
- [`create.augmentation.function()`](https://jaredhuling.org/personalized/reference/create.augmentation.function.md)
  : Outcome regression for augmentation
- [`fit.nuisance()`](https://jaredhuling.org/personalized/reference/fit.nuisance.md)
  [`predict(`*`<nuisance_fitted>`*`)`](https://jaredhuling.org/personalized/reference/fit.nuisance.md)
  [`print(`*`<nuisance_fitted>`*`)`](https://jaredhuling.org/personalized/reference/fit.nuisance.md)
  : Fitted propensity scores and treatment-specific outcome models
- [`linear_augmentation`](https://jaredhuling.org/personalized/reference/linear_augmentation.md)
  [`logistic_loss_augmented`](https://jaredhuling.org/personalized/reference/linear_augmentation.md)
  [`poisson_loss_augmented`](https://jaredhuling.org/personalized/reference/linear_augmentation.md)
  [`method_logistic_augmented`](https://jaredhuling.org/personalized/reference/linear_augmentation.md)
  [`method_poisson_augmented`](https://jaredhuling.org/personalized/reference/linear_augmentation.md)
  : Linear augmentation of logistic and Poisson losses

## Weighting and covariate balance

- [`treatment.weights()`](https://jaredhuling.org/personalized/reference/treatment.weights.md)
  : Inverse probability and generalized overlap weights
- [`create.balancing.function()`](https://jaredhuling.org/personalized/reference/create.balancing.function.md)
  : Balancing weights for two or more treatments
- [`covariate.balance()`](https://jaredhuling.org/personalized/reference/covariate.balance.md)
  : Covariate balance within and between treatment groups
- [`plotBalance()`](https://jaredhuling.org/personalized/reference/plotBalance.md)
  : Covariate balance and weight variability by treatment

## Subgroup effects and rule evaluation

- [`subgroup.effects()`](https://jaredhuling.org/personalized/reference/subgroup.effects.md)
  : Computes treatment effects within various subgroups
- [`subgroup.compare()`](https://jaredhuling.org/personalized/reference/subgroup.compare.md)
  : Differences in treatment effects across prespecified subgroups
- [`policy.value()`](https://jaredhuling.org/personalized/reference/policy.value.md)
  : Estimation of the value of a treatment rule
- [`policy.compare()`](https://jaredhuling.org/personalized/reference/policy.compare.md)
  : Comparison of treatment rules with a common reference

## Internal validation

- [`crossfit.subgroup()`](https://jaredhuling.org/personalized/reference/crossfit.subgroup.md)
  : Cross-fitted predictions of benefit and treatment recommendations
- [`validate.subgroup()`](https://jaredhuling.org/personalized/reference/validate.subgroup.md)
  : Validation of subgroup identification models

## Methods for treatment assignment

- [`method_weighting`](https://jaredhuling.org/personalized/reference/method_weighting.md)
  [`weighting`](https://jaredhuling.org/personalized/reference/method_weighting.md)
  : Weighting for a common target population
- [`method_a_learning`](https://jaredhuling.org/personalized/reference/method_a_learning.md)
  [`a_learning`](https://jaredhuling.org/personalized/reference/method_a_learning.md)
  : A-learning for two treatments

## Models and loss functions

- [`method_lasso`](https://jaredhuling.org/personalized/reference/method_lasso.md)
  [`sq_loss_lasso`](https://jaredhuling.org/personalized/reference/method_lasso.md)
  [`logistic_loss_lasso`](https://jaredhuling.org/personalized/reference/method_lasso.md)
  [`poisson_loss_lasso`](https://jaredhuling.org/personalized/reference/method_lasso.md)
  : Penalized linear benefit scores
- [`method_gam`](https://jaredhuling.org/personalized/reference/method_gam.md)
  [`sq_loss_gam`](https://jaredhuling.org/personalized/reference/method_gam.md)
  [`logistic_loss_gam`](https://jaredhuling.org/personalized/reference/method_gam.md)
  [`poisson_loss_gam`](https://jaredhuling.org/personalized/reference/method_gam.md)
  [`sq_loss_lasso_gam`](https://jaredhuling.org/personalized/reference/method_gam.md)
  [`logistic_loss_lasso_gam`](https://jaredhuling.org/personalized/reference/method_gam.md)
  [`poisson_loss_lasso_gam`](https://jaredhuling.org/personalized/reference/method_gam.md)
  : Additive benefit scores
- [`method_xgboost`](https://jaredhuling.org/personalized/reference/method_xgboost.md)
  [`sq_loss_xgboost`](https://jaredhuling.org/personalized/reference/method_xgboost.md)
  [`logistic_loss_xgboost`](https://jaredhuling.org/personalized/reference/method_xgboost.md)
  [`poisson_loss_xgboost`](https://jaredhuling.org/personalized/reference/method_xgboost.md)
  : Gradient boosted trees for the benefit score
- [`method_cox`](https://jaredhuling.org/personalized/reference/method_cox.md)
  [`cox_loss_lasso`](https://jaredhuling.org/personalized/reference/method_cox.md)
  : Penalized Cox regression for right-censored outcomes
- [`method_owl_logistic`](https://jaredhuling.org/personalized/reference/method_owl_logistic.md)
  [`owl_logistic_loss_lasso`](https://jaredhuling.org/personalized/reference/method_owl_logistic.md)
  [`owl_logistic_flip_loss_lasso`](https://jaredhuling.org/personalized/reference/method_owl_logistic.md)
  [`owl_logistic_loss_gam`](https://jaredhuling.org/personalized/reference/method_owl_logistic.md)
  [`owl_logistic_flip_loss_gam`](https://jaredhuling.org/personalized/reference/method_owl_logistic.md)
  [`owl_logistic_loss_lasso_gam`](https://jaredhuling.org/personalized/reference/method_owl_logistic.md)
  [`owl_logistic_flip_loss_lasso_gam`](https://jaredhuling.org/personalized/reference/method_owl_logistic.md)
  : Outcome weighted logistic regression
- [`method_owl_hinge`](https://jaredhuling.org/personalized/reference/method_owl_hinge.md)
  [`owl_hinge_loss`](https://jaredhuling.org/personalized/reference/method_owl_hinge.md)
  [`owl_hinge_flip_loss`](https://jaredhuling.org/personalized/reference/method_owl_hinge.md)
  : Outcome weighted support vector machines
- [`method_custom`](https://jaredhuling.org/personalized/reference/method_custom.md)
  [`custom`](https://jaredhuling.org/personalized/reference/method_custom.md)
  : User-specified loss functions for two treatments
- [`weighted.ksvm()`](https://jaredhuling.org/personalized/reference/weighted.ksvm.md)
  : Fit weighted kernel svm model.

## Angle-based scores for three or more treatments

- [`method_angle_multivariate`](https://jaredhuling.org/personalized/reference/method_angle_multivariate.md)
  [`sq_loss_angle`](https://jaredhuling.org/personalized/reference/method_angle_multivariate.md)
  : Angle-based multivariate least squares
- [`method_angle_scalar`](https://jaredhuling.org/personalized/reference/method_angle_scalar.md)
  [`sq_loss_rd_angle`](https://jaredhuling.org/personalized/reference/method_angle_scalar.md)
  [`sq_loss_group_angle`](https://jaredhuling.org/personalized/reference/method_angle_scalar.md)
  : Angle-based least squares for a scalar response
- [`method_angle_glm`](https://jaredhuling.org/personalized/reference/method_angle_glm.md)
  [`logistic_loss_angle`](https://jaredhuling.org/personalized/reference/method_angle_glm.md)
  [`poisson_loss_angle`](https://jaredhuling.org/personalized/reference/method_angle_glm.md)
  [`logistic_loss_group_angle`](https://jaredhuling.org/personalized/reference/method_angle_glm.md)
  [`poisson_loss_group_angle`](https://jaredhuling.org/personalized/reference/method_angle_glm.md)
  : Angle-based benefit scores for binary and count outcomes

## Data

- [`LaLonde`](https://jaredhuling.org/personalized/reference/LaLonde.md)
  : National Supported Work Study Data
