# Printing individualized treatment effects

Prints results for estimated subgroup treatment effects

## Usage

``` r
# S3 method for class 'individual_treatment_effects'
print(x, digits = max(getOption("digits") - 3, 3), ...)
```

## Arguments

- x:

  a fitted object from either
  [`treat.effects`](https://jaredhuling.org/personalized/reference/treatment.effects.md)
  or
  [`treatment.effects`](https://jaredhuling.org/personalized/reference/treatment.effects.md)

- digits:

  minimal number of significant digits to print.

- ...:

  further arguments passed to or from
  [`print.default`](https://rdrr.io/r/base/print.default.html).
