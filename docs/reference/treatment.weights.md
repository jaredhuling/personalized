# Inverse probability and generalized overlap weights

Inverse probability and generalized overlap weights

## Usage

``` r
treatment.weights(trt, pi.x, target = c("population", "overlap"))
```

## Arguments

- trt:

  Observed treatments. Factor order is respected, otherwise levels are
  sorted.

- pi.x:

  Probabilities in treatment order, preferably a matrix with named
  columns. A binary scalar or vector gives the probability of the second
  arm. For more arms a vector gives observed-arm probabilities and only
  supports population weighting.

- target:

  Use the full population or tilt toward mutual overlap.

## Value

A list containing raw weights, the target and arm-specific diagnostics.
For overlap weighting, `target.weights` gives the relative mass of each
patient in the overlap population.

## Details

Population weights are 1 / p(A \| X). Overlap weights multiply these by
the reciprocal sum of inverse probabilities across arms. No
normalization by arm is applied. Effective sample size is the squared
sum of weights divided by their sum of squares. See
[`covariate.balance`](https://jaredhuling.org/personalized/reference/covariate.balance.md)
for comparisons of covariate means.

## References

Li F and Li F (2019). Propensity score weighting for causal inference
with multiple treatments.
[doi:10.1214/19-AOAS1282](https://doi.org/10.1214/19-AOAS1282) .

## See also

[method_weighting](https://jaredhuling.org/personalized/reference/method_weighting.md),
[`create.propensity.function`](https://jaredhuling.org/personalized/reference/create.propensity.function.md)
and
[`check.overlap`](https://jaredhuling.org/personalized/reference/check.overlap.md).

## Examples

``` r
treatment.weights(c(0, 1, 0, 1), c(.2, .3, .5, .8), "overlap")
#> $weights
#> [1] 0.2 0.7 0.5 0.2
#> 
#> $target
#> [1] "overlap"
#> 
#> $diagnostics
#>   treatment n total max      ess
#> 1         0 2   0.7 0.5 1.689655
#> 2         1 2   0.9 0.7 1.528302
#> 
#> $target.weights
#> [1] 0.16 0.21 0.25 0.16
#> 
```
