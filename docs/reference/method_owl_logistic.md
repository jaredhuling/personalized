# Outcome weighted logistic regression

We use treatment as the class label and multiply the treatment weight by
a function of the outcome. The outcome can be continuous, binary or a
count. This approach is useful when we are primarily interested in which
treatment to recommend.

## Two treatments

Let \\R\\ be the outcome less the response-scale augmentation, if
supplied. The default class weight is proportional to \\R-\min_i R_i\\.
With `flip` we reverse the treatment label for patients with negative
residuals and use \\\|R\|\\. A large negative minimum can give patients
with small residuals considerable weight in the shifted fit.

## Choice of score

Use `owl_logistic_loss_lasso` for a linear score,
`owl_logistic_loss_gam` for an additive score or
`owl_logistic_loss_lasso_gam` for an additive score after linear
screening. The corresponding options for reversing labels are
`owl_logistic_flip_loss_lasso`, `owl_logistic_flip_loss_gam` and
`owl_logistic_flip_loss_lasso_gam`.

## Three or more treatments

Only `owl_logistic_loss_lasso` is available. We fit a weighted
multinomial model and compare the scores for all treatments. The model
uses treatment level order and ignores `reference.trt`.

## Interpretation

With shifted rewards the difference in class logits estimates the log
ratio of conditional mean shifted rewards under correct weighting and an
adequate model. Subtracting a common quantity preserves the ordering of
the means but changes their ratio. With reversed labels this ratio
interpretation no longer applies.

## References

Xu Y, Yu M, Zhao YQ, Li Q, Wang S and Shao J (2015). Regularized outcome
weighted subgroup identification for differential treatment effects.
[doi:10.1111/biom.12322](https://doi.org/10.1111/biom.12322) .

Chen S, Tian L, Cai T and Yu M (2017), p. 1203, for handling negative
outcomes. [doi:10.1111/biom.12676](https://doi.org/10.1111/biom.12676) .

## See also

[fit.subgroup](https://jaredhuling.org/personalized/reference/fit.subgroup.md),
[personalized_methods](https://jaredhuling.org/personalized/reference/personalized_methods.md),
[method_owl_hinge](https://jaredhuling.org/personalized/reference/method_owl_hinge.md),
[method_gam](https://jaredhuling.org/personalized/reference/method_gam.md),
[treatment.effects](https://jaredhuling.org/personalized/reference/treatment.effects.md)
