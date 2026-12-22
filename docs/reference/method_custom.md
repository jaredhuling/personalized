# User-specified loss functions for two treatments

Supply `fit.custom.loss` to
[`fit.subgroup`](https://jaredhuling.org/personalized/reference/fit.subgroup.md)
to fit a two-treatment model with weighting or A-learning. This allows
the user to specify the loss, penalty and procedure for tuning the
model.

## Fitting and prediction

The function must accept `x`, `y`, `weights` and a final `...`. The
design matrix supplied for fitting includes the modified treatment main
effect and interactions. Use the supplied observation weights. Return a
named list with elements `model` and `predict`, and optionally
`coefficients`. The prediction function receives the original
covariates. Include the treatment main effect when computing the benefit
score. See
[`fit.subgroup`](https://jaredhuling.org/personalized/reference/fit.subgroup.md)
for examples.

## Interpretation

Check the population minimizer of the proposed criterion. For example, a
derivative at zero that is nonlinear in the response may yield a rule
that compares means of a transformed outcome. The package does not infer
a transformation from a custom score to the conditional mean difference.

## References

Chen S, Tian L, Cai T and Yu M (2017), Section 2, for conditions on the
loss function.
[doi:10.1111/biom.12676](https://doi.org/10.1111/biom.12676) .

## See also

[fit.subgroup](https://jaredhuling.org/personalized/reference/fit.subgroup.md),
[personalized_methods](https://jaredhuling.org/personalized/reference/personalized_methods.md),
[method_weighting](https://jaredhuling.org/personalized/reference/method_weighting.md),
[method_a_learning](https://jaredhuling.org/personalized/reference/method_a_learning.md)
