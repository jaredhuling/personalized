# Estimation of benefit scores and evaluation of treatment rules

In a randomized trial or an observational study we can estimate which
treatment is preferable for patients with a given set of baseline
covariates. Patients with the same recommended treatment form a
subgroup. We can compare mean outcomes between treatments within each
subgroup or estimate the mean outcome under the rule in a specified
population.

## Estimation and prediction

[`score.options`](https://jaredhuling.org/personalized/reference/score.options.md)
lists the losses, models and penalties available for the number of
treatments and method of adjustment. See
[personalized_methods](https://jaredhuling.org/personalized/reference/personalized_methods.md)
for the interpretation of each score.
[`fit.subgroup`](https://jaredhuling.org/personalized/reference/fit.subgroup.md)
estimates the scores. For a fitted model `fit` and a matrix of
covariates `newx`,

- `predict(fit, newx)`:

  Estimated benefit scores.

- `treatment.effects(fit, newx = newx)`:

  Treatment contrasts on the outcome scale when available. With squared
  error loss and two treatments the mean difference is twice the score
  under weighting and equals the score under A-learning.

- `predict(fit, newx, type = "trt.group")`:

  Recommended treatments using the cutoff estimated or specified at
  fitting.

## Treatment assignment and augmentation

Use
[`create.propensity.function`](https://jaredhuling.org/personalized/reference/create.propensity.function.md)
for known assignment probabilities or propensity score estimation.
Alternatively,
[`create.balancing.function`](https://jaredhuling.org/personalized/reference/create.balancing.function.md)
estimates weights to balance covariate distributions. See
[`covariate.balance`](https://jaredhuling.org/personalized/reference/covariate.balance.md)
and
[`plotBalance`](https://jaredhuling.org/personalized/reference/plotBalance.md)
for assessment of balance and weight dispersion.
[`create.augmentation.function`](https://jaredhuling.org/personalized/reference/create.augmentation.function.md)
specifies the outcome regression for augmentation. See
[`fit.nuisance`](https://jaredhuling.org/personalized/reference/fit.nuisance.md)
for cross-fitted predictions and prediction for new patients.

## Subgroup effects and the value of a rule

[`subgroup.effects`](https://jaredhuling.org/personalized/reference/subgroup.effects.md)
compares the recommended treatment with the alternatives within each
subgroup.
[`subgroup.compare`](https://jaredhuling.org/personalized/reference/subgroup.compare.md)
estimates differences across subgroups for a common treatment contrast.
For a fixed rule,
[`policy.value`](https://jaredhuling.org/personalized/reference/policy.value.md)
estimates the mean outcome under the rule or a difference in means
between two rules.
[`policy.compare`](https://jaredhuling.org/personalized/reference/policy.compare.md)
compares several rules with a common reference. For independent
evaluation, the observations used to select and fit the rule are
excluded from the evaluation sample. For internal validation see
[`crossfit.subgroup`](https://jaredhuling.org/personalized/reference/crossfit.subgroup.md)
and
[`validate.subgroup`](https://jaredhuling.org/personalized/reference/validate.subgroup.md).

## Vignettes

- Estimation and evaluation in a randomized trial:

  [`vignette("usage_of_the_personalized_package", package = "personalized")`](https://jaredhuling.org/personalized/articles/usage_of_the_personalized_package.md)

- Estimands, loss functions and penalties:

  [`vignette("methods", package = "personalized")`](https://jaredhuling.org/personalized/articles/methods.md)

- Propensity scores, offsets and linear corrections:

  [`vignette("efficiency_augmentation_personalized", package = "personalized")`](https://jaredhuling.org/personalized/articles/efficiency_augmentation_personalized.md)

- Target populations, balance constraints and diagnostics:

  [`vignette("balancing_weights", package = "personalized")`](https://jaredhuling.org/personalized/articles/balancing_weights.md)

- Angle-based scores, group penalties and additive models:

  [`vignette("multicategory_treatments_with_personalized", package = "personalized")`](https://jaredhuling.org/personalized/articles/multicategory_treatments_with_personalized.md)

- Boosted trees for continuous, binary and count outcomes:

  [`vignette("fitting_itrs_with_xgboost", package = "personalized")`](https://jaredhuling.org/personalized/articles/fitting_itrs_with_xgboost.md)

- Subgroup effects, rule values, confidence intervals and validation:

  [`vignette("treatment_rule_evaluation", package = "personalized")`](https://jaredhuling.org/personalized/articles/treatment_rule_evaluation.md)

## References

Chen S, Tian L, Cai T and Yu M (2017). A general statistical framework
for subgroup identification and comparative treatment scoring.
Biometrics, 73, 1199-1209.
[doi:10.1111/biom.12676](https://doi.org/10.1111/biom.12676) .

Huling JD and Yu M (2021). Subgroup identification using the
personalized package. Journal of Statistical Software, 98(5), 1-60.
[doi:10.18637/jss.v098.i05](https://doi.org/10.18637/jss.v098.i05) .

## See also

[`predict.subgroup_fitted`](https://jaredhuling.org/personalized/reference/predict.md),
[`treatment.effects`](https://jaredhuling.org/personalized/reference/treatment.effects.md),
[`summarize.subgroups`](https://jaredhuling.org/personalized/reference/summarize.subgroups.md),
[`plotCompare`](https://jaredhuling.org/personalized/reference/plotCompare.md)

## Author

**Maintainer**: Jared Huling <jaredhuling@gmail.com>
([ORCID](https://orcid.org/0000-0003-0670-4845))

Other contributors:

- Aaron Potvien \[contributor\]

- Alexandros Karatzoglou \[copyright holder\]

- Alex Smola \[copyright holder\]
