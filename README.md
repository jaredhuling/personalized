[![version](http://www.r-pkg.org/badges/version/personalized)](https://cran.r-project.org/package=personalized)
[![R package
checks](https://github.com/jaredhuling/personalized/actions/workflows/check.yaml/badge.svg)](https://github.com/jaredhuling/personalized/actions/workflows/check.yaml)
[![codecov](https://codecov.io/gh/jaredhuling/personalized/branch/master/graph/badge.svg)](https://app.codecov.io/gh/jaredhuling/personalized)
[![CRAN downloads](http://cranlogs.r-pkg.org/badges/personalized)](https://cran.r-project.org/package=personalized)

<img src="man/figures/sticker.png" alt="personalized package logo" align="right" width="15%" height="15%" />

# Overview of `personalized`

The `personalized` package implements the subgroup identification
framework of [Chen et al. (2017)](https://doi.org/10.1111/biom.12676)
for randomized trials and observational studies. The aim is to identify
subgroups of patients who are expected to benefit from the same
treatment. Treatment effects can be estimated within these subgroups,
and the mean outcome under the resulting treatment rule can be compared
with that under an alternative rule.

<img src="man/figures/overview.png" alt="Estimation of benefit scores with fit.subgroup(), prediction of treatment recommendations, comparison of mean outcomes within subgroups and internal validation by resampling." width="100%" />

## Documentation

The [introductory
analysis](https://jaredhuling.org/personalized/articles/usage_of_the_personalized_package.html)
illustrates treatment selection in a trial in which the two treatments
have the same population mean outcome. For some patients the first
treatment is preferable and for others the second is preferable.

| Guide | Topics |
|:---|:---|
| [Methods index](https://jaredhuling.org/personalized/articles/methods.html#index) | Loss functions, compatible models and penalties, and interpretation of benefit scores |
| [Propensity scores and augmentation](https://jaredhuling.org/personalized/articles/efficiency_augmentation_personalized.html) | Cross-fitting, outcome regressions, offsets and linear corrections |
| [Balancing weights](https://jaredhuling.org/personalized/articles/balancing_weights.html) | Target populations, balance between treatments and within subgroups, effective sample size |
| [Three or more treatments](https://jaredhuling.org/personalized/articles/multicategory_treatments_with_personalized.html) | Angle-based scores, selection of effect modifiers across treatments and additive models |
| [Boosted trees](https://jaredhuling.org/personalized/articles/fitting_itrs_with_xgboost.html) | Nonlinear treatment effects for continuous, binary and count outcomes |
| [Evaluation of treatment rules](https://jaredhuling.org/personalized/articles/treatment_rule_evaluation.html) | Subgroup effects, differences between rules, confidence intervals and internal validation |

In R, `?personalized` gives an overview of the [function
reference](https://jaredhuling.org/personalized/reference/index.html).
Each loss has a help topic, e.g., `?sq_loss_group_angle`. See [Huling
and Yu (2021)](https://doi.org/10.18637/jss.v098.i05) for the original
implementation.

# Installation

The released version is available from CRAN.

``` r
install.packages("personalized")
```

The development version is available from GitHub.

``` r
devtools::install_github("jaredhuling/personalized")
```

For a local copy of the repository, `R CMD build personalized` followed
by installation of the resulting source archive includes the vignettes.
The development version includes methods added since the CRAN release.
Models saved with version 0.2.8 lack the weights used in 0.2.9. Rerun
`fit.subgroup()` before prediction or validation. See
[NEWS](https://github.com/jaredhuling/personalized/blob/HEAD/NEWS.md)
for changes to recommendations and effect estimates.

# Treatment selection in a randomized trial

In this example disease severity is prognostic under both treatments.
The treatment effect depends on a baseline marker. Treatment 1 is
preferable for patients with positive marker values and treatment 0 for
patients with negative values.

``` r
library(personalized)
set.seed(251)
n <- 1000
x <- cbind(marker = rnorm(n), severity = rnorm(n))
a <- rbinom(n, 1, 0.5)
y <- 5 + 3*x[, "severity"] + (2*a - 1)*x[, "marker"] + rnorm(n)
train <- 1:600
test <- 601:n
```

We use the first 600 patients to estimate a linear benefit score. The
randomization probability is known. With squared error loss,
`augment.func = TRUE` specifies a common outcome prediction for
augmentation.

``` r
fit <- fit.subgroup(x[train, ], y[train], a[train],
                    propensity.func = create.propensity.function(probabilities = 0.5),
                    loss = "squared", model = "linear", penalty = "lasso",
                    augment.func = TRUE)
```

The full loss name `loss = "sq_loss_lasso"` gives the same
specification. The available combinations depend on the number of
treatments and the method of adjustment. For example,
`score.options(n.trts = 3, loss = "squared")` lists the options for
three treatments.

For each of the remaining patients we estimate the difference in mean
outcomes under treatments 1 and 0. With weighting and squared error loss
this difference is twice the benefit score.

``` r
newx <- x[test, ]
head(data.frame(marker = newx[, "marker"],
                difference = treatment.effects(fit, newx = newx)$delta,
                recommended = predict(fit, newx, type = "trt.group")))
```

    ##       marker difference recommended
    ## 1  1.7570032   3.738574           1
    ## 2  1.1360606   2.225249           1
    ## 3  1.5769190   3.420564           1
    ## 4 -1.1706576  -2.596938           0
    ## 5 -1.4578473  -3.011943           0
    ## 6 -0.6865042  -1.322705           0

We estimate the gain in mean outcome from following the fitted rule
relative to assigning treatment 0 to all patients. The outcomes of these
400 patients were excluded from estimation of the rule.

``` r
gain <- policy.value(y[test], a[test], rule = fit, newx = newx,
                     pi.x = 0.5, comparator = 0)
round(c(gain = gain$estimate, gain$conf.int), 2)
```

    ##  gain lower upper
    ##  0.75  0.57  0.93
