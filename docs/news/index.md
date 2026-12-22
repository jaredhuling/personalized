# Changelog

## personalized 0.3.0

### Changes affecting existing analyses

Models fitted with version 0.2.8 lack the analysis weights required by
[`predict()`](https://rdrr.io/r/stats/predict.html),
[`treatment.effects()`](https://jaredhuling.org/personalized/reference/treatment.effects.md)
and
[`validate.subgroup()`](https://jaredhuling.org/personalized/reference/validate.subgroup.md).
Refit these models with
[`fit.subgroup()`](https://jaredhuling.org/personalized/reference/fit.subgroup.md)
before using them in 0.3.0.

- For three or more treatments, modified covariates models now compare
  fitted scores with the reference score. Using zero in its place could
  favor a treatment with a poorer predicted outcome.
- XGBoost now applies observation weights when fitting each tree.
  Previously, only the cross-validation error was weighted.
- With two treatments, a propensity score matrix now yields the same
  weights as the vector of probabilities for the second treatment level.
  A-learning now uses the correct probability when the reference
  treatment is reversed.
- Centering covariate contributions over the training sample separates
  smooths from the treatment main effect in additive models. Refitting
  can change scores and recommendations.
- [`treatment.effects()`](https://jaredhuling.org/personalized/reference/treatment.effects.md)
  now includes fitted offsets when estimating risk differences and
  differences in mean counts.
- [`create.propensity.function()`](https://jaredhuling.org/personalized/reference/create.propensity.function.md)
  now selects the penalty that minimizes the cross-validated deviance.
  Version 0.2.8 used the AUC for two treatments and the larger penalty
  `lambda.1se`, which shrank the probabilities toward the marginal
  proportions and could leave residual confounding. With poor overlap
  the new default can give larger weights. We recommend examining
  `weight.diagnostics` in the fitted model.
- Bootstrap bias correction in
  [`validate.subgroup()`](https://jaredhuling.org/personalized/reference/validate.subgroup.md)
  now assigns all copies of a patient to the same fold when selecting
  tuning parameters. Previously, copies could appear in both the
  training and validation folds, which favored complex models and
  overstated the optimism.
- Validation now uses the training sample cutoff and keeps matched sets
  together. Only patients with positive weight contribute to the default
  horizon for restricted mean survival.

### Benefit score models and penalties

- [`fit.subgroup()`](https://jaredhuling.org/personalized/reference/fit.subgroup.md)
  accepts separate `loss`, `model` and `penalty` arguments.
  [`score.options()`](https://jaredhuling.org/personalized/reference/score.options.md)
  lists compatible combinations. Full loss names remain valid.
- For three or more treatments, angle-based models allow joint selection
  of covariates across contrasts. Scalar models support the group lasso
  and group elastic net for squared error, logistic and Poisson losses.
- `score.formula` allows nonlinear terms and interactions. Each spline
  forms one group. Scalar angle models allow group-specific penalty
  factors and within-group standardization.
- Additive models now accommodate three or more treatments with shared
  smoothing parameters across contrasts. `select = "all"` penalizes
  smooths and binary covariates.
  [`predict()`](https://rdrr.io/r/stats/predict.html) with
  `type = "terms"` gives each covariate’s contribution to the score.
- XGBoost now supports logistic and Poisson losses for two treatments.

### Propensity scores and outcome augmentation

- [`create.propensity.function()`](https://jaredhuling.org/personalized/reference/create.propensity.function.md)
  accepts known assignment probabilities and estimates multinomial
  propensity scores.
  [`fit.subgroup()`](https://jaredhuling.org/personalized/reference/fit.subgroup.md)
  supports generalized overlap weights.
- [`fit.nuisance()`](https://jaredhuling.org/personalized/reference/fit.nuisance.md)
  returns cross-fitted predictions and a model for new patients. Both
  nuisance model helpers accept prespecified folds and user-specified
  learners.
- Propensity scores and outcome means can be estimated with additive
  models or XGBoost. Additive models allow prespecified linear terms.
  Boosting iterations can be selected by cross-validation within each
  training sample.
- `augment.func = TRUE` selects augmentation by loss. For logistic and
  Poisson lasso, angle-based and XGBoost fits, treatment-specific
  predictions enter a linear correction to the loss.
- [`treatment.effects()`](https://jaredhuling.org/personalized/reference/treatment.effects.md)
  uses saved nuisance models as needed to estimate risk differences and
  differences in mean counts for new patients.

### Balancing weights and covariate balance

- [`create.balancing.function()`](https://jaredhuling.org/personalized/reference/create.balancing.function.md)
  estimates stable, entropy, energy and kernel balancing weights. Stable
  weights allow separate bounds on differences between treatments and
  differences from target means.
- [`fit.subgroup()`](https://jaredhuling.org/personalized/reference/fit.subgroup.md)
  normalizes balancing weights to have equal totals across treatments.
  Weights remain fixed across outcome regression folds. In repeated
  sample splitting, weights are estimated separately in each training
  and test sample.
- [`covariate.balance()`](https://jaredhuling.org/personalized/reference/covariate.balance.md)
  compares treatments with each other and with the target, overall or
  within recommendation groups. Diagnostics include balance of score
  terms, specified tolerances and achieved differences, energy distances
  and Gaussian kernel discrepancies.
- [`plotBalance()`](https://jaredhuling.org/personalized/reference/plotBalance.md)
  compares balance, effective sample sizes and weight concentration
  across treatments and weighting methods.

### Validation and inference

- [`crossfit.subgroup()`](https://jaredhuling.org/personalized/reference/crossfit.subgroup.md)
  estimates each patient’s score and recommendation with that patient’s
  fold excluded from fitting and tuning.
- [`subgroup.compare()`](https://jaredhuling.org/personalized/reference/subgroup.compare.md)
  estimates differences in treatment effects across prespecified
  subgroups and accounts for patients who belong to more than one
  subgroup.
- [`policy.value()`](https://jaredhuling.org/personalized/reference/policy.value.md)
  estimates mean outcomes under a rule or differences between rules in a
  population or subgroup. Options include cross-fitted nuisance models
  and balance assessment within recommendation groups using `cobalt`.
- For fixed rules,
  [`policy.value()`](https://jaredhuling.org/personalized/reference/policy.value.md)
  provides population confidence intervals and, with augmented balancing
  weights, intervals conditional on the observed covariates and
  treatments.
- [`policy.compare()`](https://jaredhuling.org/personalized/reference/policy.compare.md)
  compares several fixed rules with a common reference and provides
  simultaneous confidence intervals.
- [`policy.value()`](https://jaredhuling.org/personalized/reference/policy.value.md)
  and
  [`policy.compare()`](https://jaredhuling.org/personalized/reference/policy.compare.md)
  give a warning when a fitted rule is evaluated on its own training
  data.

### Computation and documentation

- Scalar angle models use less memory to construct treatment
  interactions. A compiled solver reduces fitting time for
  `sq_loss_group_angle`. Installation from source requires a C compiler
  and the libraries used by R.
- Stable weighting retries failed fits after rescaling covariates within
  the affected treatment group, retaining the specified tolerances.
- Entropy balancing works with versions 1 and 2 of `WeightIt`. Selection
  plots for validated models work with current versions of `ggplot2` and
  `plotly`.
- Cox models specify the Breslow method for tied event times, the method
  used in earlier versions. With `glmnet` 5 or later,
  `cox.ties = "efron"` selects the Efron method.
- [`?personalized`](https://jaredhuling.org/personalized/reference/personalized-package.md)
  lists the vignettes, including new guides to balancing weights and
  treatment rule evaluation. See
  [`?personalized_methods`](https://jaredhuling.org/personalized/reference/personalized_methods.md)
  for the index of losses, penalties and related help topics.

## personalized 0.2.8

- Fixes latest CRAN errors
- Updates compatibility with new xgboost
- Minor bug fixes, such as errors when outcome passed as 1-column matrix

## personalized 0.2.7

- Bug fix for GAM-based losses
- Replaces gbm implementation with xgboost using a custom loss function
- Adds vignette for estimation of flexible ITRs via xgboost

## personalized 0.2.6

- Various small improvements/bug fixes
- Added changes to reflect the incoming JSS publication related to this
  package
- The DOI in the CITATION is for a new JSS publication that will be
  registered after publication on CRAN.

## personalized 0.2.5

- Adds utilities for construction of augmentation functions and
  propensity score fitting functions
- Adds vignette for multi-category treatments and for usage of
  augmentation/propensity score utilities
- Various bug fixes

## personalized 0.2.4

- Added warning for use of Harrell’s procedure in high dimensions
- Changed default value for ‘train.fraction’ to 0.75 from 0.5 in
  ‘validate.subgroup’
- Minor improvements to plotting for ‘subgroup_validated’ objects

## personalized 0.2.3

- Fixes trt factor level reordering issue for plots

## personalized 0.2.2

- Fixes model printing error
- Improves subgroup.summarize() output

## personalized 0.2.1

- Fixes default argument bug for r-oldrel + windows

## personalized 0.2.0

- Simplified plot labeling
- Added clarifications to documentation
- Added customized loss function option
- Added options for count outcomes via Poisson negative log-likelihood
  as the loss
- Added treatment effect calculation based on estimated benefit scores
- Clarified/improved printing
- Improved numerical stability of weighted.ksvm

## personalized 0.1.5

- Added printing of subgroup_validated results for quantile cutoffs via
  the which.quant argument

## personalized 0.1.4

- Added plots of means within treatment groups as the benefit scores are
  varied
- Added quantile and median cutpoints as options
- Fixes subgroup effect calculation to account for weights

## personalized 0.1.3

- Added NSW Study dataset

## personalized 0.1.2

- Added requirement for latest version of glmnet. old versions throw
  error when efficiency augmentation used

## personalized 0.1.1

- Fixed minor bugs regarding multiple treatment options, match.id

- Added OWL-type losses: logistic and hinge surrogates (multiple
  treatment available for logistic surrogate)

- Added outcome flipping OWL-type losses: logistic and hinge surrogates

- Added augmentation option for non-continuous outcomes via offset

## personalized 0.1.0

- Added estimation functionality for multiple treatments

- Updated all plot and summary type functions to properly handle results
  for multiple treatments

- Aaron added plotting option for validation objects that allows the
  user to inspect the distribution of variable selections over the
  bootstrap or training/test resampling iterations

- Added more options to printing of validation objects

- Updated check.overlap() to handle multiple treatments

- Aaron added match.id argument to allow proper analysis of matched
  case-control datasets
