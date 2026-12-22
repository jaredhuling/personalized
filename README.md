[![version](http://www.r-pkg.org/badges/version/personalized)](https://cran.r-project.org/package=personalized)
[![R package
checks](https://github.com/jaredhuling/personalized/actions/workflows/check.yaml/badge.svg)](https://github.com/jaredhuling/personalized/actions/workflows/check.yaml)
[![codecov](https://codecov.io/gh/jaredhuling/personalized/branch/master/graph/badge.svg)](https://app.codecov.io/gh/jaredhuling/personalized)
[![CRAN
downloads](http://cranlogs.r-pkg.org/badges/personalized)](https://cran.r-project.org/package=personalized)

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
Models fitted with version 0.2.8 lack the analysis weights required by
0.3.0. Refit these models with `fit.subgroup()` before prediction,
estimation of treatment effects or validation. See
[NEWS](https://github.com/jaredhuling/personalized/blob/HEAD/NEWS.md)
for changes to recommendations and effect estimates.

# Treatment selection in a randomized trial

We simulate a randomized trial of 1,000 patients in which the mean
outcome under either treatment is 5. Larger outcomes are preferable.
Disease severity is prognostic under both treatments. The conditional
mean difference between treatments 1 and 0 is twice the value of a
baseline marker. Thus, even though the average treatment effect is zero,
patients with positive marker values benefit from treatment 1 and those
with negative values benefit from treatment 0.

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

## Estimation of the benefit score

We use the first 600 patients to estimate a linear benefit score and
reserve the remaining 400 for independent evaluation. Each patient has
probability 0.5 of receiving treatment 1. We use these known
probabilities for weighting and a lasso penalty to select treatment
effect modifiers. With squared error loss, `augment.func = TRUE`
specifies an outcome regression for estimation of the component of the
mean outcome common to the two treatments.

``` r
fit <- fit.subgroup(x[train, ], y[train], a[train],
                    propensity.func = create.propensity.function(probabilities = 0.5),
                    loss = "squared", model = "linear", penalty = "lasso",
                    augment.func = TRUE)
summary(fit, digits = 2)
```

    ## Target population  population
    ## family:    gaussian
    ## loss:      sq_loss_lasso
    ## method:    weighting
    ## cutpoint:  0
    ## augmentation
    ## function: augment.func
    ## propensity
    ## function:  propensity.func
    ##
    ## benefit score: f(x),
    ## Trt recom = 1*I(f(x)>c)+0*I(f(x)<=c) where c is 'cutpoint'
    ##
    ## Average Outcomes:
    ##             Recommended 0  Recommended 1
    ## Received 0 6.06 (n = 151) 4.47 (n = 158)
    ## Received 1 4.16 (n = 140)  5.5 (n = 151)
    ##
    ## Treatment effects conditional on subgroups:
    ## Est of E[Y|T=0,Recom=0]-E[Y|T=/=0,Recom=0] Est of E[Y|T=1,Recom=1]-E[Y|T=/=1,Recom=1]
    ##                              1.9 (n = 291)                             1.03 (n = 309)
    ##
    ## These in-sample estimates can be optimistic. Use validate.subgroup() for resampling diagnostics.
    ##
    ## ---------------------------------------------------
    ##
    ## Benefit score quantiles (f(X) for 1 vs 0):
    ##     0%    25%    50%    75%   100%
    ## -3.506 -0.675  0.033  0.739  3.700
    ##
    ## ---------------------------------------------------
    ##
    ## Summary of individual treatment effects:
    ## E[Y|T=1, X] - E[Y|T=0, X]
    ##
    ##    Min. 1st Qu.  Median    Mean 3rd Qu.    Max.
    ##  -7.013  -1.349   0.066   0.042   1.478   7.401
    ## Benefit score coefficients
    ## 2 of 2 predictors selected
    ##             1-vs-0
    ## (Intercept)   0.03
    ## marker        1.06
    ## severity     -0.06

With weighting and squared error loss the estimated mean difference is
twice the fitted score. The estimated coefficient of the marker is 1.06.
Thus, for a one-unit increase in the marker, the estimated benefit of
treatment 1 increases by approximately 2.1 units, holding severity
fixed. The lasso also retains severity, although its estimated
contribution to the score is small.

The full name `loss = "sq_loss_lasso"` gives the same specification. The
available combinations of losses, models and penalties for this study
are given by `score.options(trt = a[train])`.

## Characteristics of the estimated subgroups

Patients with a positive fitted score are recommended treatment 1. The
remaining patients are recommended treatment 0. We compare the
distributions of the two baseline covariates across these subgroups.

``` r
print(summarize.subgroups(fit), p.value = 1, digits = 2)
```

    ##          Avg (recom 0) Avg (recom 1)  0 - 1 SE (recom 0) SE (recom 1)
    ## marker          -0.830        0.7674 -1.598        0.036        0.034
    ## severity         0.039        0.0099  0.029        0.058        0.056

The mean marker values differ appreciably between subgroups, whereas the
mean levels of severity are similar. Setting `p.value = 1` displays both
covariates. These comparisons are descriptive since the covariates were
used to define the subgroups.

## Internal validation by repeated sample splitting

The outcomes used to estimate the subgroup effects in `summary(fit)`
also contributed to identification of the subgroups. Consequently, the
estimated benefits of the recommended treatments can be optimistic. We
repeatedly split the 600 training patients into samples of 450 and 150.
At each split we refit the model on the first sample and estimate
subgroup effects on the second.

``` r
set.seed(252)
validation <- validate.subgroup(fit, method = "training_test_replication",
                                train.fraction = 0.75, B = 100)
print(validation, digits = 2, sample.pct = TRUE)
```

    ## Target population  population
    ## family:  gaussian
    ## loss:    sq_loss_lasso
    ## method:  weighting
    ##
    ## validation method:  training_test_replication
    ## cutpoint:           0
    ## replications:       100
    ##
    ## benefit score: f(x),
    ## Trt recom = 1*I(f(x)>c)+0*I(f(x)<=c) where c is 'cutpoint'
    ##
    ## Average Test Set Outcomes:
    ##                                  Recommended 0                       Recommended 1
    ## Received 0    6 (resampling SD = 0.47, 25.13%)  4.52 (resampling SD = 0.41, 26.9%)
    ## Received 1 4.06 (resampling SD = 0.52, 23.06%) 5.56 (resampling SD = 0.44, 24.91%)
    ##
    ## Treatment effects conditional on subgroups:
    ## Est of E[Y|T=0,Recom=0]-E[Y|T=/=0,Recom=0] Est of E[Y|T=1,Recom=1]-E[Y|T=/=1,Recom=1]
    ##        1.93 (resampling SD = 0.69, 48.19%)        1.04 (resampling SD = 0.58, 51.81%)
    ##
    ## Est of
    ## E[Y|Trt received = Trt recom] - E[Y|Trt received =/= Trt recom]:
    ## 1.47 (resampling SD = 0.44)

Within each subgroup we subtract the mean outcome under the alternative
treatment from the mean under the recommended treatment. Averaged over
the 100 test samples, the estimated advantages of treatments 0 and 1 in
their respective subgroups are 1.93 and 1.04. The resampling standard
deviations describe variation across splits.

``` r
plotCompare(fit, validation, type = "interaction") +
    facet_grid(~ Model, labeller = as_labeller(c(fit = "Training sample",
                                                 validation = "Repeated test samples"))) +
    scale_colour_manual(values = c("0" = "#BF370C", "1" = "#0056CE")) +
    labs(x = "Treatment recommended", y = "Mean outcome", colour = "Treatment received") +
    theme_minimal() +
    theme(legend.position = "bottom", panel.grid.major.x = element_blank())
```

<img src="man/figures/README-validation-plot-1.png" alt="Mean outcomes by treatment received within each recommendation group. In the training sample and across test samples, treatment 0 has the higher mean in subgroup 0 and treatment 1 has the higher mean in subgroup 1." width="100%" />

In both panels the lines cross since the treatment with the higher mean
outcome differs between subgroups. The overall contrast of 1.47 in the
validation output compares patients who received their recommended
treatment with those who received the alternative.

## Prediction for new patients

We apply the rule estimated from all 600 training patients to the 400
patients set aside at the outset. For the first six patients we report
the benefit score, the estimated mean difference for treatment 1
relative to treatment 0 and the treatment recommendation.

``` r
newx <- x[test, ]
score <- predict(fit, newx)
difference <- treatment.effects(fit, newx = newx)$delta
recommended <- predict(fit, newx, type = "trt.group")
round(head(data.frame(newx, score, difference, recommended)), 2)
```

    ##   marker severity score difference recommended
    ## 1   1.76     0.31  1.87       3.74           1
    ## 2   1.14     2.04  1.11       2.23           1
    ## 3   1.58    -0.23  1.71       3.42           1
    ## 4  -1.17     1.57 -1.30      -2.60           0
    ## 5  -1.46    -0.09 -1.51      -3.01           0
    ## 6  -0.69    -0.59 -0.66      -1.32           0

## Treatment effects in the independent sample

To compare treatment effects across subgroups we use the same order of
subtraction in both groups, treatment 1 minus treatment 0. For
augmentation we use the predicted mean outcomes under each treatment
from the outcome regression fitted in the training sample.

``` r
effects <- subgroup.compare(y[test], a[test], subgroups = factor(recommended),
                            treatment = 1, comparator = 0, reference = "0",
                            pi.x = 0.5, newx = newx,
                            outcome.mean = fit$nuisance$outcome)
print(effects$effects[c("subgroup", "n", "estimate", "lower", "upper")],
      digits = 3, row.names = FALSE)
```

    ##  subgroup   n estimate lower upper
    ##         0 196    -1.87 -2.21 -1.53
    ##         1 204     1.46  1.14  1.79

``` r
print(effects$comparisons[c("subgroup", "reference", "estimate", "lower", "upper")],
      digits = 3, row.names = FALSE)
```

    ##  subgroup reference estimate lower upper
    ##         1         0     3.33  2.86   3.8

The estimated effect of treatment 1 is -1.87 for patients recommended
treatment 0 and 1.46 for patients recommended treatment 1. The estimated
difference in treatment effects is 3.33. The last two columns give the
limits of the corresponding 95% confidence intervals.

## Mean outcome under the treatment rule

The value of a rule is the mean outcome if all patients were to receive
their recommended treatment. For this comparison the reference rule
assigns treatment 0 to all patients. By default `policy.value()` uses
the outcome regression retained in `fit` for augmentation.

``` r
gain <- policy.value(y[test], a[test], rule = fit, newx = newx,
                     pi.x = 0.5, comparator = 0)
round(c(gain$values, gain = gain$estimate, gain$conf.int), 2)
```

    ##       rule comparator       gain      lower      upper
    ##       6.02       5.27       0.75       0.57       0.93

The two rules agree for patients recommended treatment 0. The estimated
gain therefore equals the proportion recommended treatment 1 (204 of
400) times the estimated benefit of treatment 1 in that subgroup (1.46).
This gives an estimated improvement of 0.75 units in the population mean
outcome (95% confidence interval 0.57 to 0.93).
