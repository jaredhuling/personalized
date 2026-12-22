# Penalized Cox regression for right-censored outcomes

Use `loss = "cox_loss_lasso"` with a right-censored
[`Surv`](https://rdrr.io/pkg/survival/man/Surv.html) response. We
minimize the penalized negative Cox partial log likelihood with
treatment-modified covariates. We orient the score so that larger values
favor longer survival.

## Interpretation

Under the working proportional hazards model the fitted log hazard ratio
for the comparison treatment relative to the reference is minus twice
the reported score with binary weighting and minus the score with
A-learning. With three or more treatments we use weighting and report
negative differences in log relative hazards.

## Limitations

A hazard ratio alone does not determine a difference in survival
probabilities or mean survival times. The transformation `gamma`
returned for two treatments is retained for compatibility. For
comparisons in units of time use
[`subgroup.effects`](https://jaredhuling.org/personalized/reference/subgroup.effects.md)
with a common restriction time `tau`. Interpretation requires adequate
follow-up and appropriate assumptions on censoring.

## References

Tian L, Alizadeh AA, Gentles AJ and Tibshirani R (2014), for modified
covariates.
[doi:10.1080/01621459.2014.951443](https://doi.org/10.1080/01621459.2014.951443)
.

Simon N, Friedman J, Hastie T and Tibshirani R (2011). Regularization
paths for Cox's proportional hazards model via coordinate descent.
[doi:10.18637/jss.v039.i05](https://doi.org/10.18637/jss.v039.i05) .

## See also

[fit.subgroup](https://jaredhuling.org/personalized/reference/fit.subgroup.md),
[personalized_methods](https://jaredhuling.org/personalized/reference/personalized_methods.md),
[method_lasso](https://jaredhuling.org/personalized/reference/method_lasso.md),
[treatment.effects](https://jaredhuling.org/personalized/reference/treatment.effects.md),
[subgroup.effects](https://jaredhuling.org/personalized/reference/subgroup.effects.md)
