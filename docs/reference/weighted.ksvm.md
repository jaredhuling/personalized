# Fit weighted kernel svm model.

Fits weighted kernel SVM. To be used for OWL with hinge loss (but can be
used more generally)

## Usage

``` r
weighted.ksvm(
  y,
  x,
  weights,
  C = c(0.1, 0.5, 1, 2, 10),
  kernel = "rbfdot",
  kpar = "automatic",
  nfolds = 10,
  foldid = NULL,
  eps = 1e-08,
  ...
)
```

## Arguments

- y:

  The response vector (either a character vector, factor vector, or
  numeric vector with values in {-1, 1})

- x:

  The design matrix (not including intercept term)

- weights:

  vector of sample weights for weighted SVM

- C:

  cost of constraints violation, see
  [`ksvm`](https://rdrr.io/pkg/kernlab/man/ksvm.html)

- kernel:

  kernel function used for training and prediction. See
  [`ksvm`](https://rdrr.io/pkg/kernlab/man/ksvm.html) and
  [`kernels`](https://rdrr.io/pkg/kernlab/man/dots.html)

- kpar:

  list of hyperparameters for the kernel function. See
  [`ksvm`](https://rdrr.io/pkg/kernlab/man/ksvm.html)

- nfolds:

  number of cross validation folds for selecting value of C

- foldid:

  optional vector of values between 1 and nfolds specifying which fold
  each observation is in. If specified, it will override the `nfolds`
  argument.

- eps:

  penalty nugget parameter. Defaults to `1e-8`

- ...:

  extra arguments to be passed to
  [`ipop`](https://rdrr.io/pkg/kernlab/man/ipop.html) from the kernlab
  package

## Value

A fitted model including the candidate costs, `cv.status` for each fold
and cost, and the final solver `status`.

## Details

The weighted accuracy is normalized within each fold. If no candidate
converges in all folds the function issues a warning and returns
diagnostics for the attempted fits. Check the final optimization status
and the fold-specific results before interpreting the predictions.

## References

Zhao Y, Zeng D, Rush AJ and Kosorok MR (2012), Section 2.2, for outcome
weighted learning.
[doi:10.1080/01621459.2012.695674](https://doi.org/10.1080/01621459.2012.695674)
.

Karatzoglou A, Smola A, Hornik K and Zeileis A (2004), for the kernlab
implementation.
[doi:10.18637/jss.v011.i09](https://doi.org/10.18637/jss.v011.i09) .

## See also

[method_owl_hinge](https://jaredhuling.org/personalized/reference/method_owl_hinge.md)
and
[`predict.wksvm`](https://jaredhuling.org/personalized/reference/predict.md)
for predicting from fitted `weighted.ksvm` objects

## Examples

``` r
library(kernlab)
#> 
#> Attaching package: ‘kernlab’
#> The following object is masked from ‘package:ggplot2’:
#> 
#>     alpha

x <- matrix(rnorm(200 * 2), ncol = 2)

y <- 2 * (sin(x[,2]) ^ 2 * exp(-x[,2]) - 0.2 > rnorm(200, sd = 0.1)) - 1

weights <- runif(100, max = 1.5, min = 0.5)

wk <- weighted.ksvm(x = x[1:100,], y = y[1:100],
                    C = c(0.1, 0.5, 1, 2),
                    nfolds = 5,
                    weights = weights[1:100])

pr <- predict(wk, newx = x[101:200,])

mean(pr == y[101:200])
#> [1] 0.79
```
