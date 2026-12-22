# Penalized linear benefit scores

We model the benefit score as a linear function of the covariates. The
lasso selects treatment-covariate interactions. A covariate can be
highly prognostic and have little bearing on the choice of treatment.

## Outcome and loss

Use `sq_loss_lasso` for squared error, `logistic_loss_lasso` for binary
outcomes and `poisson_loss_lasso` for counts. The corresponding inverse
links are the identity, inverse logit and exponential. For logistic and
Poisson losses, `augment.func = TRUE` specifies
[linear_augmentation](https://jaredhuling.org/personalized/reference/linear_augmentation.md).
In this case \\g=0\\ below. A function returning a common link
prediction supplies an offset \\g\\.

## Two treatments

With weighting the comparison and reference linear predictors are
\\g(x)+f(x)\\ and \\g(x)-f(x)\\, where \\g(x)\\ is the offset. With
A-learning they are \\g(x)+(1-p(x))f(x)\\ and \\g(x)-p(x)f(x)\\. Apply
the inverse link to each before taking their difference. For new
patients
[`treatment.effects`](https://jaredhuling.org/personalized/reference/treatment.effects.md)
evaluates the retained nuisance models to obtain the offset and, for
A-learning, the probability of treatment.

## Three or more treatments

We use weighting and constrain the treatment scores to sum to zero. We
report each score minus the reference score. The penalty is applied to
the free coefficient vectors. Changing the reference can thus change
which interactions we select. For selection across treatments see
[method_angle_scalar](https://jaredhuling.org/personalized/reference/method_angle_scalar.md).

## Tuning

With linear augmentation we penalize the slopes by the lasso and include
a ridge penalty on all coefficients. See
[linear_augmentation](https://jaredhuling.org/personalized/reference/linear_augmentation.md)
for the tuning parameters. In the absence of a linear correction we pass
`alpha`, `nfolds` and `foldid` to
[`cv.glmnet`](https://glmnet.stanford.edu/reference/cv.glmnet.html) and
leave the treatment main effects unpenalized. A linear model can miss
interactions for which the benefit varies nonlinearly with a covariate.

## References

Tian L, Alizadeh AA, Gentles AJ and Tibshirani R (2014). A simple method
for estimating interactions between a treatment and a large number of
covariates.
[doi:10.1080/01621459.2014.951443](https://doi.org/10.1080/01621459.2014.951443)
.

Chen S, Tian L, Cai T and Yu M (2017), Section 2 and Web Appendix G.
[doi:10.1111/biom.12676](https://doi.org/10.1111/biom.12676) .

Friedman J, Hastie T and Tibshirani R (2010). Regularization paths for
generalized linear models via coordinate descent.
[doi:10.18637/jss.v033.i01](https://doi.org/10.18637/jss.v033.i01) .

## See also

[fit.subgroup](https://jaredhuling.org/personalized/reference/fit.subgroup.md),
[personalized_methods](https://jaredhuling.org/personalized/reference/personalized_methods.md),
[method_gam](https://jaredhuling.org/personalized/reference/method_gam.md),
[method_xgboost](https://jaredhuling.org/personalized/reference/method_xgboost.md),
[treatment.effects](https://jaredhuling.org/personalized/reference/treatment.effects.md)
