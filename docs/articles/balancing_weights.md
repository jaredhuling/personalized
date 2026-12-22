# Balancing weights for estimation of treatment rules

In an observational study, the distribution of a pretreatment covariate
can differ appreciably across treatment groups. When the covariate is
prognostic, these differences can lead to apparent treatment effect
heterogeneity even in the absence of a treatment effect. The functions
of the covariates for which balance is most important depend in part on
the form of the [benefit
score](https://jaredhuling.org/personalized/articles/methods.html#score-balance).

We consider a study of three treatments in which treatment assignment
depends on a continuous marker and an indicator of prior therapy. Our
aim is to estimate the treatment rule that maximizes the mean outcome in
the study population. We assume consistency, no unmeasured confounding
given the two covariates and positive probability of each treatment
throughout the target population. In particular, balance on the measured
covariates provides no information about imbalance on unmeasured
prognostic factors.

## Target population and treatment comparisons

The `target.weights` specify the relative frequency of each covariate
profile in the target population. The `weights` specify how much each
patient contributes to the analysis of the treatment actually received.
For the study population, each patient has the same target weight, even
though the analysis weights generally differ.

``` r
library(personalized)
```

    ## Loading required package: glmnet

    ## Loading required package: Matrix

    ## Warning: package 'Matrix' was built under R version 4.5.2

    ## Loaded glmnet 4.1-10

    ## Loading required package: mgcv

    ## Loading required package: nlme

    ## This is mgcv 1.9-3. For overview type 'help("mgcv-package")'.

    ## Loading required package: ggplot2

    ## Warning: package 'ggplot2' was built under R version 4.5.2

``` r
set.seed(315)
n <- 360
x <- cbind(marker = runif(n, -1, 1), prior = rbinom(n, 1, 0.4))
z <- x[, "marker"]
b <- x[, "prior"]
odds <- cbind(1, exp(0.8*z - 0.4*b), exp(-0.6*z + 0.4*b))
a <- apply(odds, 1, function(p) sample(1:3, 1, prob = p))
table(a)
```

    ## a
    ##   1   2   3 
    ## 107  99 154

``` r
tapply(z, a, mean)
```

    ##           1           2           3 
    ## -0.05704486  0.26165661 -0.20258989

``` r
mean(z)
```

    ## [1] -0.03166288

Patients with higher marker values more often receive treatment 2. We
would like the mean marker value under each treatment to agree with its
mean in the full sample. We also impose a bound on the differences
between treatments in the means of the squared marker and its product
with prior therapy.

### Choice of weights

| Objective | Specification in [`create.balancing.function()`](https://jaredhuling.org/personalized/reference/create.balancing.function.md) | Considerations |
|:---|:---|:---|
| Balance of specified means with limited dispersion of the weights | `"stable"` | Separate constraints relative to a target and between treatment groups. With equal target weights and only target constraints, the effective sample size is maximized in each group. |
| Balance of specified means with minimal relative entropy | `"ebal"` | Exact or approximate balance relative to a target. Exact balance may be infeasible with many terms. |
| Balance of joint covariate distributions | `"energy"` | Energy distance from the full sample, with optional comparisons between treatments. The target weights must be equal. |
| Balance of joint distributions with a specified scale of similarity | `"kernel"` | Differences in kernel means relative to the target. The Gaussian bandwidth determines the extent to which pairs of patients with different covariates are considered similar. |

For energy and kernel balancing, `lambda` controls the penalty on weight
variability and `improved = TRUE` adds pairwise comparisons. Both
methods require storage proportional to the square of the sample size.
With stable and entropy balancing, `tol` specifies an upper bound on the
absolute difference from the target in units of the sample standard
deviation. A bound of 0.05 permits a difference of 0.10 between two
treatments. See the [weighting criteria and
references](https://jaredhuling.org/personalized/articles/methods.html#energy-and-entropy-balancing).

### Constraints relative to the target and between treatments

For stable weights we can specify `target` and `balance` separately. The
default tolerance is zero. Thus the two constraints in `target` require
exact agreement with the full sample up to numerical tolerance. For each
term in `balance`, the largest and smallest of the three weighted means
can differ by at most 0.05 sample standard deviations. The stable
weighting examples use the optional packages `optweight` and `osqp`.

``` r
w <- create.balancing.function("stable", target = ~ marker + prior,
                               balance = ~ I(marker^2) + marker:prior,
                               balance.tol = 0.05)
d <- covariate.balance(x, a, weights = w)
d$constraints$by.treatment[c("treatment", "variable", "target.mean",
                             "mean", "weighted.mean")]
```

    ##   treatment variable target.mean        mean weighted.mean
    ## 1         1   marker -0.03166288 -0.05704486   -0.03166288
    ## 2         1    prior  0.38888889  0.41121495    0.38888889
    ## 3         2   marker -0.03166288  0.26165661   -0.03166288
    ## 4         2    prior  0.38888889  0.34343434    0.38888889
    ## 5         3   marker -0.03166288 -0.20258989   -0.03166288
    ## 6         3    prior  0.38888889  0.40259740    0.38888889

``` r
d$constraints$pairwise[c("first", "second", "variable", "tol",
                         "achieved", "within.tol")]
```

    ##   first second     variable  tol    achieved within.tol
    ## 1     1      2  I(marker^2) 0.05 0.039746888       TRUE
    ## 2     1      2 marker:prior 0.05 0.050000000       TRUE
    ## 3     1      3  I(marker^2) 0.05 0.018060886       TRUE
    ## 4     1      3 marker:prior 0.05 0.006375108       TRUE
    ## 5     2      3  I(marker^2) 0.05 0.021686002       TRUE
    ## 6     2      3 marker:prior 0.05 0.043624892       TRUE

``` r
d$weight.diagnostics[c("treatment", "n", "ess")]
```

    ##   treatment   n       ess
    ## 1         1 107 105.72910
    ## 2         2  99  75.37717
    ## 3         3 154 139.99271

The column `achieved` gives the absolute standardized difference after
weighting. The effective sample size (`ess`) is the reciprocal of the
sum of squared weights after normalization to sum to one within
treatment. In treatment group 2 the patients with low marker values
receive relatively large weights. Consequently, the reduction in
effective sample size is greatest in this group.

### Comparison of weighting methods

To compare weighting methods, we specify the same functions for
assessment of balance. Here we assess the two covariates, their product
and the squared marker. The entropy weights impose exact balance on the
original covariates. The energy and kernel weights use distances based
on those two covariates and include comparisons between treatments. This
example also uses `WeightIt`.

``` r
spec <- list(stable = w,
             entropy = create.balancing.function("ebal"),
             energy = create.balancing.function("energy", improved = TRUE),
             kernel = create.balancing.function("kernel", improved = TRUE))
checks <- lapply(spec, function(fun)
    covariate.balance(x, a, weights = fun,
                      formula = ~ marker * prior + I(marker^2),
                      energy = TRUE, kernel = TRUE))
summarize.balance <- function(obj) {
    c(max.smd = max(abs(obj$by.treatment$weighted.smd)),
      energy = max(obj$energy$by.treatment$weighted.distance),
      kernel = max(obj$kernel$by.treatment$weighted.distance),
      min.ess = min(obj$weight.diagnostics$ess))
}
round(t(vapply(checks, summarize.balance, numeric(4))), 5)
```

    ##         max.smd  energy  kernel  min.ess
    ## stable  0.13433 0.01683 0.00222 75.37717
    ## entropy 0.09405 0.00962 0.00135 74.53314
    ## energy  0.00412 0.00259 0.00001 57.45177
    ## kernel  0.00049 0.00412 0.00003 72.13165

Each of the first three columns gives the largest discrepancy from the
target over the three treatments. For `max.smd` the maximum also extends
over the four functions. The last column gives the smallest effective
sample size among the treatment groups. The energy and kernel
discrepancies pertain to the joint distribution of the four functions.
Their scales differ, so comparisons across weighting methods are made
within a column. For example, the largest absolute standardized
difference for the stable weights is 0.13. The bound of 0.05 applies to
differences between treatments for the squared marker and the product,
whereas the table compares each treatment with the target.

## Balance of terms in the benefit score

Suppose the mean outcome under treatment 1 is \\4+B+Z^2\\, where \\B\\
indicates prior therapy and \\Z\\ denotes the marker. Relative to
treatment 1, the mean differences for treatments 2 and 3 are \\2Z-0.4\\
and \\-2Z-0.4\\, respectively. Treatment 1 is optimal for \\\|Z\|\leq
0.2\\, treatment 2 for \\Z\>0.2\\ and treatment 3 for \\Z\<-0.2\\.

We fit a [scalar angle-based
score](https://jaredhuling.org/personalized/articles/multicategory_treatments_with_personalized.html#angle-based-direct-learning)
allowing for nonlinear effects of the marker. The three spline basis
functions constitute one term for variable selection. The weight
function `w` is evaluated on the entire fitting sample. Only the
[outcome
regression](https://jaredhuling.org/personalized/articles/efficiency_augmentation_personalized.html#nuisance)
is cross-fitted for augmentation.

``` r
y <- 4 + b + z^2 + (a == 2)*(2*z - 0.4) -
    (a == 3)*(2*z + 0.4) + rnorm(n, sd = 0.5)
outcome <- create.augmentation.function("gaussian", nfolds.crossfit = 3,
                                         cv.glmnet.args = list(nfolds = 3))
fit <- fit.subgroup(x, y, a, weights = w, augment.func = outcome,
                    loss = "squared", model = "angle", penalty = "group_lasso",
                    score.formula = ~ splines::ns(marker, 3) + prior, nfolds = 3)
s <- covariate.balance(fit, score = TRUE)
s$terms$by.treatment
```

    ##   treatment                   term rank   distance weighted.distance
    ## 1         1 splines::ns(marker, 3)    3 0.09894783      1.011170e-01
    ## 2         2 splines::ns(marker, 3)    3 0.51941434      1.518574e-01
    ## 3         3 splines::ns(marker, 3)    3 0.29735993      1.132381e-01
    ## 4         1                  prior    1 0.04573359      3.589427e-15
    ## 5         2                  prior    1 0.09311088      3.213303e-15
    ## 6         3                  prior    1 0.02808106      2.911775e-15

With `score = TRUE`, the comparison pertains to the functions in
`score.formula`. For each term, `weighted.distance` is the largest
absolute standardized difference over linear combinations of its
columns. The value for prior therapy is zero up to rounding error. The
mean of the marker also agrees with its target, yet differences remain
for functions of the marker in the spline space. The constraints on the
marker and its square leave other functions of the marker unrestricted.
A bound on differences for individual columns also differs from a bound
on the [joint
comparison](https://jaredhuling.org/personalized/articles/methods.html#score-balance).

### Balance within recommendation groups

``` r
table(assigned = a, recommended = fit$recommended.trts)
```

    ##         recommended
    ## assigned  1  2  3
    ##        1 21 42 44
    ##        2 16 64 19
    ##        3 37 40 77

``` r
groups <- covariate.balance(fit, subgroup = "recommended")
groups[["2"]]$by.treatment[c("treatment", "variable", "target.mean",
                              "weighted.mean", "weighted.smd")]
```

    ##   treatment variable target.mean weighted.mean weighted.smd
    ## 1         1   marker   0.5562514     0.5214117 -0.141044009
    ## 2         1    prior   0.4109589     0.4325437  0.043720424
    ## 3         2   marker   0.5562514     0.4952292 -0.247040802
    ## 4         2    prior   0.4109589     0.4004483 -0.021289307
    ## 5         3   marker   0.5562514     0.5548393 -0.005716645
    ## 6         3    prior   0.4109589     0.4400912  0.059007922

Here the target consists of patients for whom the fitted rule recommends
treatment 2. Within this subgroup we compare the weighted mean of each
covariate for each treatment with the subgroup mean. We retain the
weights estimated in the full sample. Exact balance in the full sample
need not persist in this subgroup. Since subgroup membership depends on
the estimated rule, these comparisons describe the fitted model. For
evaluation of a fixed rule in a separate sample, see [balance among
patients receiving the recommended
treatment](https://jaredhuling.org/personalized/articles/treatment_rule_evaluation.html#policy-balance).

## Graphical assessment of balance

For each treatment,
[`plotBalance()`](https://jaredhuling.org/personalized/reference/plotBalance.md)
displays the absolute standardized differences from the target before
and after weighting. In the following example, the target is the full
sample. The proportions of patients with elevated blood pressure differ
between treatment groups. We weight each group to reproduce the overall
proportion and examine balance of age and the product of age and
elevated blood pressure.

``` r
x.bp <- cbind(age = c(42, 45, 53, 64, 50, 55, 39, 51, 58, 63, 67, 70),
              elevated = c(0, 0, 0, 0, 1, 1, 0, 0, 1, 1, 1, 1))
a.bp <- rep(0:1, each = 6)
w.bp <- 1 / ave(a.bp, a.bp, x.bp[, "elevated"], FUN = length)
d.bp <- covariate.balance(x.bp, a.bp, w.bp, formula = ~ age * elevated)
plotBalance(d.bp)
```

![After weighting the proportion with elevated blood pressure agrees
with the target in both treatments. Differences in the product of age
and elevated blood pressure remain in both
groups.](balancing_weights_files/figure-html/balance-plot-1.png)

With `comparison = "pairwise"` the differences compare the two treatment
groups directly. For a fitted score with several columns per term,
`plotBalance(fit, type = "terms")` gives the joint comparison for each
term. With many covariates, `top = 10` retains the ten with the largest
absolute differences after weighting across all panels. A reference line
at a specified tolerance pertains to the columns and comparisons used to
define that tolerance.

The effective sample size and the largest share of the total weight
describe different aspects of weight concentration. In the example, the
two patients with elevated blood pressure receiving treatment 0 each
account for one fourth of the weight in their group. The effective
sample size in that group is \\1/\\2(1/4)^2+4(1/8)^2\\=16/3\\.

``` r
plotBalance(d.bp, type = "ess")
plotBalance(d.bp, type = "max.weight")
```

## Balance and effective sample size

Suppose \\Y(0)=Y(1)=X\\. In each treatment group of 100 patients the
distribution of \\X\\ is symmetric about zero. Under treatment 0, 10%
have \\\|X\|=2\\ and 90% have \\\|X\|=1\\. Under treatment 1 these
proportions are 60% and 40%. Both groups have mean zero and the same
four covariate values. The means of \\X^2\\ are 1.3 and 2.8. With unit
weights the fitted squared error score \\f(x)=\hat\beta x\\ has slope

\\\hat\beta=\frac{2.8-1.3}{2.8+1.3}=\frac{15}{41}.\\

The fitted rule favors treatment 1 for positive \\X\\ and treatment 0
for negative \\X\\, although the treatments yield identical outcomes at
every \\X\\. Equating the weighted means of \\X^2\\ gives a slope of
zero.

``` r
values <- c(-2, -1, 1, 2)
z <- cbind(x = c(rep(values, c(5, 45, 45, 5)), rep(values, c(30, 20, 20, 30))))
a <- rep(0:1, each = 100)
moments <- ~ x + I(x^2)
covariate.balance(z, a, formula = moments)$pairwise
```

    ##   first second variable       sd    difference weighted.difference
    ## 1     0      1        x 1.435375 -6.938894e-17       -6.938894e-17
    ## 2     0      1   I(x^2) 1.434500 -1.500000e+00       -1.500000e+00
    ##             smd  weighted.smd
    ## 1 -4.834203e-17 -4.834203e-17
    ## 2 -1.045661e+00 -1.045661e+00

For each tolerance on \\X^2\\ we retain exact balance on \\X\\ and
compute stable weights. The effective sample size in treatment group
\\a\\ is \\1/\sum\_{i:A_i=a} u\_{ai}^2\\, where \\u\_{ai}\\ is the
normalized weight of patient \\i\\.

``` r
compare.balance <- function(delta) {
    w <- create.balancing.function("stable", formula = moments,
                                   tol = c(0, delta))
    covariate.balance(z, a, weights = w, formula = moments)
}
delta <- seq(0, 0.55, by = 0.025)
path <- setNames(lapply(delta, compare.balance), delta)
```

For each treatment, the horizontal coordinate is the largest absolute
standardized difference from the target among the columns in the
comparison. Since the two means of \\X\\ agree, this is the difference
for \\X^2\\. With `connect = TRUE` the points are joined in the order of
the supplied tolerances. For distinct weighting procedures, a named list
with the default `connect = FALSE` gives a separate panel for each
treatment.

``` r
plotBalance(path, type = "tradeoff", connect = TRUE)
```

![With exact balance of the first two moments, the effective sample
sizes are about 59 and 79. Both approach 100 as the permitted difference
increases.](balancing_weights_files/figure-html/balance-figure-1.png)

Exact balance requires increasing the proportion with \\\|X\|=2\\ from
10% to 35% under treatment 0 and decreasing it from 60% to 35% under
treatment 1. The first adjustment places 35% of the weight on ten
patients. The effective sample sizes are approximately 59 and 79,
respectively. Allowing larger differences increases both effective
sample sizes but reintroduces a nonzero slope. The example illustrates
the consequences of relaxing a particular constraint. The choice of
tolerance in an application also depends on which functions of the
covariates are prognostic.

### Agreement between treatment groups and agreement with the target

In the preceding example the slope is zero whenever the two weighted
means of \\X^2\\ agree. We can therefore retain the target mean of \\X\\
in each treatment group and require only that the weighted means of
\\X^2\\ agree between groups.

``` r
w <- create.balancing.function("stable", target = ~ x, balance = ~ I(x^2))
d <- covariate.balance(z, a, weights = w, formula = moments)
d$by.treatment[d$by.treatment$variable == "I(x^2)",
               c("treatment", "target.mean", "mean", "weighted.mean")]
```

    ##   treatment target.mean mean weighted.mean
    ## 2         0        2.05  1.3      1.709091
    ## 4         1        2.05  2.8      1.709091

``` r
d$weight.diagnostics[, c("treatment", "ess")]
```

    ##   treatment      ess
    ## 1         0 82.87671
    ## 2         1 64.47602

The common weighted mean of \\X^2\\ is now 1.71, compared with 2.05 in
the full sample. The effective sample size increases from 59 to 83 for
treatment 0 and decreases from 79 to 64 for treatment 1. Both
specifications give a slope of zero. If the individual treatment effect
depended on \\X^2\\, the two choices of weights could give different
estimates of the average treatment effect.

The `constraints` component of
[`covariate.balance()`](https://jaredhuling.org/personalized/reference/covariate.balance.md)
compares each requested bound with the absolute standardized difference
after weighting. The comparisons use the functions specified for
weighting even when we examine other functions in the main tables. For
example, to allow a difference of 0.05 sample standard deviations
between the means of \\X^2\\ while retaining exact agreement with the
target for \\X\\, we specify

``` r
w <- create.balancing.function("stable", target = ~ x,
                               balance = ~ I(x^2), balance.tol = 0.05)
d <- covariate.balance(z, a, weights = w)
d$constraints$pairwise[, c("variable", "tol", "achieved", "within.tol")]
```

    ##   variable  tol achieved within.tol
    ## 1   I(x^2) 0.05     0.05       TRUE

``` r
plotBalance(d, type = "constraints")
```

![Both treatment means of X agree with the target. The standardized
difference in the means of squared X falls from 1.05 to the specified
bound of
0.05.](balancing_weights_files/figure-html/balance-check-bounds-1.png)

The bounds apply to the sample used to estimate the weights. For a
fitted rule, `covariate.balance(fit)` uses the stored weights and
balance specifications. Comparisons within recommendation groups use the
subset of these weights in each group.

## A target population with specified covariate frequencies

Suppose a baseline measurement takes values \\-1\\, 0 and 1 with
probabilities 0.5, 0.3 and 0.2, respectively. Our target population has
equal proportions at each of these values. We give each patient a target
weight inversely proportional to the number of patients with the same
measurement. Within each treatment the analysis weight is inversely
proportional to the number of patients receiving that treatment with the
same measurement. This requires observations at every measurement level
for each treatment.

``` r
set.seed(591)
x.obs <- cbind(x = sample(-1:1, 1500, replace = TRUE, prob = c(.5, .3, .2)))
z <- x.obs[, 1]
a.obs <- rbinom(length(z), 1, 0.5 + 0.2 * z)
y.obs <- 5 - z + a.obs * (1 + 2*z) + rnorm(length(z))

balance <- function(x, trt) {
    1 / ave(rep(1, nrow(x)), x[, 1], trt, FUN = sum)
}

outcome.model <- create.augmentation.function("gaussian", nfolds.crossfit = 3,
                                               cv.glmnet.args = list(nfolds = 3))
```

We now use the observational sample to estimate a rule for the
population with equal mass at \\-1\\, 0 and 1. We compute both sets of
weights in the same function since the frequencies change from sample to
sample.

``` r
design <- function(x, trt) {
    n.x <- ave(rep(1, nrow(x)), x[, 1], FUN = sum)
    list(weights = balance(x, trt), target.weights = 1 / n.x)
}
set.seed(593)
weighted.fit <- fit.subgroup(x.obs, y.obs, a.obs, weights = design,
                             augment.func = outcome.model, nfolds = 3)
bal <- covariate.balance(weighted.fit)
bal$by.treatment
```

    ##   treatment   target.mean         mean weighted.mean variable        sd
    ## 1         0 -5.963112e-17 -0.506387921  1.762913e-16        x 0.7890791
    ## 2         1 -5.963112e-17 -0.007824726 -3.556183e-17        x 0.7890791
    ##     difference weighted.difference          smd weighted.smd
    ## 1 -0.506387921        2.359224e-16 -0.641745481 2.989845e-16
    ## 2 -0.007824726        2.406929e-17 -0.009916276 3.050301e-17

``` r
bal$pairwise
```

    ##   first second variable        sd difference weighted.difference        smd
    ## 1     0      1        x 0.7890791 -0.4985632        2.118531e-16 -0.6318292
    ##   weighted.smd
    ## 1 2.684815e-16

The target mean of \\X\\ is 0. The two weighted means agree with this
target up to rounding error. In this example, the construction of the
weights also ensures agreement of the proportions at all three values of
\\X\\. We can restrict the comparison to patients for whom the rule
recommends treatment 1.

``` r
by.group <- covariate.balance(weighted.fit, subgroup = "recommended")
by.group[["1"]]$by.treatment
```

    ##   treatment target.mean      mean weighted.mean variable        sd  difference
    ## 1         0         0.5 0.3281250           0.5        x 0.4931849 -0.17187500
    ## 2         1         0.5 0.4813084           0.5        x 0.4931849 -0.01869159
    ##   weighted.difference         smd weighted.smd
    ## 1        2.664535e-15 -0.34850009 5.402710e-15
    ## 2        4.496403e-15 -0.03789976 9.117073e-15

The target mean in the subgroup is \\1/2\\ since the fitted rule
recommends treatment 1 at 0 and 1. The [evaluation
example](https://jaredhuling.org/personalized/articles/treatment_rule_evaluation.html#value-balance)
illustrates how the mean gain under a fixed rule changes with the target
population.

For [validation by
resampling](https://jaredhuling.org/personalized/articles/treatment_rule_evaluation.html#validation),
the weight function is evaluated separately in each training and test
sample. Counts used to define either set of weights therefore need to be
calculated within the function. In
[`crossfit.subgroup()`](https://jaredhuling.org/personalized/reference/crossfit.subgroup.md)
the weights pertain to each outer training sample. The omitted patients
receive predictions of the score and treatment, with weights for
evaluation determined separately.
