# personalized 0.2.9

## Corrections

* Stable weighting now retries failed fits after rescaling covariates within the affected treatment group. The specified balance tolerances are unchanged.
* Additive models now center each covariate contribution over the training sample. This separates the treatment main effect from the smooths. Refitting can change the estimated scores and recommendations.
* With three or more treatments, modified covariates models now compare fitted scores with the reference score. Using zero as the reference could lead to recommending an inferior treatment.
* XGBoost now uses observation weights to fit each tree. Previously, the weights affected only the cross-validation error.
* For two treatments, supplying a propensity score matrix now yields the same weights as supplying the probability of the second treatment. A-learning also uses the correct probability when the reference is reversed.
* Logistic and Poisson models now include the fitted offset when estimating risk differences and differences in mean counts.
* Validation uses the training sample cutoff and keeps matched sets together. The default horizon for restricted mean survival now uses only patients with positive weight.

Models saved with 0.2.8 lack the stored weights required by 0.2.9. Rerun `fit.subgroup()` before prediction, estimation of treatment effects or validation.

## New features

* `fit.subgroup()` accepts separate `loss`, `model` and `penalty` arguments. `score.options()` lists compatible combinations. Full loss names remain valid.
* Scalar angle models now allow group elastic net penalties, group-specific penalty factors and standardization within groups for squared error, logistic and Poisson losses.
* Additive benefit scores now accommodate three or more treatments with shared smoothing parameters across treatment contrasts. `select = "all"` penalizes both smooths and binary covariates.
* For additive models, `predict()` with `type = "terms"` gives the contribution of each covariate to the estimated benefit score.
* `create.balancing.function()` estimates energy, kernel, stable and entropy balancing weights. Stable weights allow separate bounds on differences between treatments and differences from the target mean.
* `fit.subgroup()` accepts balancing weights and gives each treatment equal total weight. Validation recomputes the weights separately in each training and test sample.
* `covariate.balance()` compares treatments with each other and with the target population. It reports specified bounds and achieved differences for stable and entropy weights. Options include balance of benefit score terms, comparisons within recommendation groups, energy distances and Gaussian kernel discrepancies.
* `plotBalance()` displays covariate balance and weight concentration by treatment and compares balance with effective sample size across weighting procedures.
* `treatment.effects()` now uses saved outcome and propensity models to estimate risk differences and differences in mean counts for new patients.
* `fit.nuisance()` returns cross-fitted predictions and a model for new patients. Both nuisance model helpers accept custom learners and prespecified folds.
* Propensity scores and treatment-specific outcome means can now be estimated with generalized additive models or XGBoost.
* Nuisance models now allow prespecified linear terms in additive models and cross-validation of the number of XGBoost iterations within each training sample.
* `create.propensity.function()` accepts known randomization probabilities.
* `crossfit.subgroup()` estimates each patient's benefit score and recommendation with that patient's fold excluded from fitting and tuning.
* Added a methods index (`?personalized_methods`) and help for each loss, e.g., `?sq_loss_group_angle`.
* Added angle-based benefit scores for three or more treatments. Group lasso penalties select terms jointly across treatment contrasts for squared error, logistic and Poisson losses.
* `score.formula` allows nonlinear terms and interactions in group lasso fits. Each spline enters the penalty as a single group.
* `augment.func = TRUE` selects outcome augmentation by loss. Logistic and Poisson lasso, angle and XGBoost fits use treatment-specific predictions to correct the loss.
* Added logistic and Poisson losses for XGBoost.
* Added multinomial propensity scores, overlap weights and effective sample sizes by treatment.
* `policy.value()` estimates mean outcomes and differences between rules in a population or subgroup. It supports cross-fitted propensity scores and outcome regressions.
* `subgroup.compare()` estimates differences in treatment effects across prespecified subgroups and accounts for patients who belong to more than one subgroup.
* `policy.compare()` estimates differences in mean outcomes between several fixed rules and a common reference, with simultaneous confidence intervals.
* `policy.value()` uses `cobalt` to assess balance within each recommendation group when `balance = TRUE`.
* For fixed rules, `policy.value()` offers population intervals and, with augmented balancing weights, intervals conditional on the observed covariates and treatments.

## Documentation

* Added guides to balancing weights and treatment rule evaluation. `?personalized` lists the vignettes and related functions.

## Performance

* Scalar angle losses use less memory to construct treatment interactions. The compiled solver for `sq_loss_group_angle` reduces fitting time by skipping unnecessary matrix products. Installing from source requires a C compiler and the libraries used by R.

# personalized 0.2.8

* Fixes latest CRAN errors
* Updates compatibility with new xgboost
* Minor bug fixes, such as errors when outcome passed as 1-column matrix

# personalized 0.2.7

* Bug fix for GAM-based losses
* Replaces gbm implementation with xgboost using a custom loss function
* Adds vignette for estimation of flexible ITRs via xgboost


# personalized 0.2.6

* Various small improvements/bug fixes
* Added changes to reflect the incoming JSS publication related to this package
* The DOI in the CITATION is for a new JSS publication that will be registered after
publication on CRAN.

# personalized 0.2.5

* Adds utilities for construction of augmentation functions and propensity score fitting functions
* Adds vignette for multi-category treatments and for usage of augmentation/propensity score utilities
* Various bug fixes

# personalized 0.2.4

* Added warning for use of Harrell's procedure in high dimensions
* Changed default value for 'train.fraction' to 0.75 from 0.5 in 'validate.subgroup'
* Minor improvements to plotting for 'subgroup_validated' objects

# personalized 0.2.3

* Fixes trt factor level reordering issue for plots

# personalized 0.2.2

* Fixes model printing error 
* Improves subgroup.summarize() output

# personalized 0.2.1

* Fixes default argument bug for r-oldrel + windows

# personalized 0.2.0

* Simplified plot labeling
* Added clarifications to documentation
* Added customized loss function option
* Added options for count outcomes via Poisson negative log-likelihood as the loss
* Added treatment effect calculation based on estimated benefit scores
* Clarified/improved printing
* Improved numerical stability of weighted.ksvm

# personalized 0.1.5

* Added printing of subgroup_validated results for quantile cutoffs via the which.quant argument

# personalized 0.1.4

* Added plots of means within treatment groups as the benefit scores are varied
* Added quantile and median cutpoints as options
* Fixes subgroup effect calculation to account for weights

# personalized 0.1.3

* Added NSW Study dataset

# personalized 0.1.2

* Added requirement for latest version of glmnet. old versions throw error when efficiency augmentation used

# personalized 0.1.1

* Fixed minor bugs regarding multiple treatment options, match.id

* Added OWL-type losses: logistic and hinge surrogates (multiple treatment available for logistic surrogate)

* Added outcome flipping OWL-type losses: logistic and hinge surrogates

* Added augmentation option for non-continuous outcomes via offset

# personalized 0.1.0

* Added estimation functionality for multiple treatments

* Updated all plot and summary type functions to properly handle results for multiple treatments

* Aaron added plotting option for validation objects that allows the user to inspect the distribution of variable selections over the bootstrap or training/test resampling iterations

* Added more options to printing of validation objects

* Updated check.overlap() to handle multiple treatments

* Aaron added match.id argument to allow proper analysis of matched case-control datasets
