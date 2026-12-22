# A-learning for two treatments

With `method = "a_learning"`, we multiply the benefit score by
\\A-p(x)\\, where \\A\\ indicates the comparison treatment and \\p(x)\\
is its conditional probability. Each patient has unit weight when
fitting the model.

## Interpretation

The two multipliers differ by one. With squared error loss the
population minimizer is the conditional mean difference. For logistic
and Poisson losses the score is a difference on the link scale. See
[`treatment.effects`](https://jaredhuling.org/personalized/reference/treatment.effects.md)
for the transformation to the outcome scale.

## Choice of method

Centering avoids large inverse probabilities in the fitting criterion.
When \\p(x)\\ is near 0 or 1 there is little information on the
treatment contrast. For squared error the conditional curvature is
\\p(x)(1-p(x))\\. The package uses inverse probability weights for
subgroup comparisons.

## Restrictions

Use weighting for three or more treatments, overlap or balancing weights
and outcome weighted learning. For binary treatments the propensity
function always returns the probability of the second level when its
output is a vector. The package accounts for the choice of reference.

## References

Lu W, Zhang HH and Zeng D (2013). Variable selection for optimal
treatment decision.
[doi:10.1177/0962280211428383](https://doi.org/10.1177/0962280211428383)
.

Chen S, Tian L, Cai T and Yu M (2017), Section 2.
[doi:10.1111/biom.12676](https://doi.org/10.1111/biom.12676) .

## See also

[fit.subgroup](https://jaredhuling.org/personalized/reference/fit.subgroup.md),
[personalized_methods](https://jaredhuling.org/personalized/reference/personalized_methods.md),
[method_weighting](https://jaredhuling.org/personalized/reference/method_weighting.md),
[create.augmentation.function](https://jaredhuling.org/personalized/reference/create.augmentation.function.md)
