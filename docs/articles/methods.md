# Methods for subgroup identification and treatment selection

The [index of methods](#index) lists the combinations of outcomes,
treatment comparisons, models and penalties available in
[`fit.subgroup()`](https://jaredhuling.org/personalized/reference/fit.subgroup.md).
We distinguish the [population quantity estimated by each score](#scale)
from the [transformation of a fitted score](#transformations) and the
[treatment recommendation](#prediction). The [introductory
example](https://jaredhuling.org/personalized/articles/usage_of_the_personalized_package.md)
illustrates these distinctions in a randomized trial.

## Treatment effects and treatment selection

With two treatments we can identify patients who benefit from treatment
by estimating the sign of the conditional average treatment effect. To
assess whether the expected benefit exceeds a clinically relevant
threshold, we also need to estimate its magnitude. Several methods in
`personalized` yield the same treatment recommendation in the population
but assign quite different numerical scores to a patient.

### Conditional mean outcomes and treatment effects

Let \\X\\ denote a vector of pretreatment covariates, \\A\\ the
treatment received and \\Y\\ the observed outcome. For each of the \\K\\
treatments in the set \\\mathcal A\\, let \\Y(a)\\ denote the outcome
that would be observed under treatment \\a\\. For patient \\i\\ in a
sample of size \\n\\ we observe \\(X_i,A_i,Y_i)\\. We write

\\\mu_a(x)=E\\Y(a)\mid X=x\\,\qquad \Delta\_{ar}(x)=\mu_a(x)-\mu_r(x),\\

where \\r\\ denotes the reference treatment. Thus \\\Delta\_{ar}(x)\\ is
the conditional average treatment effect of treatment \\a\\ relative to
\\r\\ among patients with \\X=x\\. For a binary outcome coded 0 and 1
this difference is a risk difference. For a count it is a difference in
expected counts. We consider [right-censored survival outcomes](#cox)
separately.

We assume that \\Y=Y(A)\\ (consistency), that treatment assignment is
independent of each \\Y(a)\\ given \\X\\ (conditional exchangeability)
and that each treatment has positive probability of assignment at the
covariate values of interest (positivity). Under these assumptions,
\\\mu_a(x)=E(Y\mid A=a,X=x)\\. In an observational study the second
assumption requires that we have measured a sufficient set of
confounders. Randomization ensures exchangeability when we account for
the variables used in the randomization.

An individualized treatment rule \\d\\ assigns a treatment \\d(x)\\ to a
patient with covariates \\x\\. When larger outcomes are preferable, an
optimal rule \\d^\*\\ assigns a treatment with the largest \\\mu_a(x)\\.
For two treatments we label the reference 0 and the comparison 1, and
write \\\Delta(x)=\Delta\_{10}(x)\\. A *benefit score* \\f(x)\\ with the
same sign as \\\Delta(x)\\ yields an optimal rule by assigning treatment
1 when \\f(x)\>0\\. Multiplying this score by a positive constant leaves
the rule unchanged. To estimate the magnitude of \\\Delta(x)\\ we also
need the [relation between the score and the mean difference](#scale).

We use the framework of [Chen et al. (2017, Section
2)](https://doi.org/10.1111/biom.12676). [Huling and Yu (2021, Sections
2 and 3)](https://doi.org/10.18637/jss.v098.i05) describe subgroup
identification and evaluation in `personalized`.

### Subgroup effects and the value of a rule

In this example, a baseline measurement \\X\\ takes the values \\-1\\, 0
and 1 with equal probability. The conditional mean outcomes under
treatments 0 and 1 are \\5-x\\ and \\6+x\\, respectively.

| \\x\\ | \\\mu_0(x)\\ | \\\mu_1(x)\\ | \\\Delta(x)\\ | \\d^\*(x)\\ | \\\mu\_{d^\*(x)}(x)\\ |
|:--:|:--:|:--:|:--:|:--:|:--:|
| \\-1\\ | 6 | 5 | \\-1\\ | 0 | 6 |
| 0 | 5 | 6 | 1 | 1 | 6 |
| 1 | 4 | 7 | 3 | 1 | 7 |

At \\x=1\\, the conditional average treatment effect is 3. The subgroup
for which we recommend treatment 1 also includes patients with \\x=0\\.
Consequently, the [average treatment effect in this
subgroup](#subgroups) is \\(1+3)/2=2\\. In the subgroup for which we
recommend treatment 0, the advantage of the recommended treatment is
\\6-5=1\\. The order of subtraction depends on the recommendation when
reporting subgroup effects.

The [value of a rule](#value) is the mean outcome we would observe if
all patients received the treatment recommended by the rule,

\\V(d)=E\\Y(d(X))\\=E\\\mu\_{d(X)}(X)\\.\\

In this population \\V(d^\*)=(6+6+7)/3=19/3\\. Assigning everyone to
treatment 0 yields a mean of 5. The gain from using \\d^\*\\ relative to
assigning treatment 0 to all patients is therefore \\4/3\\. This gain
depends on the prevalence of each subgroup and on the choice of
comparison rule.

In the table below, `fit` is the object returned by
[`fit.subgroup()`](https://jaredhuling.org/personalized/reference/fit.subgroup.md)
and `newx` contains a row of baseline covariates for each new patient.

| Quantity | Function or component |
|:---|:---|
| Estimated benefit score | `predict(fit, newx, type = "benefit.score")` |
| Estimated conditional mean difference, when available | `treatment.effects(fit, newx = newx)$delta` |
| Recommended treatment | `predict(fit, newx, type = "trt.group")` |
| Treatment probabilities and outcome means by treatment | [`fit.nuisance()`](#augmentation-model) |
| Estimation with balancing weights | [Normalization](#balancing), [stable, entropy, energy and kernel balancing](#energy-and-entropy-balancing) |
| Assessment of covariate balance | [Benefit score terms](#score-balance), [graphical comparisons](#balance-plots), [balance and effective sample size](#balance-precision), [recommendation groups](#balance-example) |
| Recommendations for patients omitted from fitting and tuning | [`crossfit.subgroup()`](#validation) |
| Estimated effects within subgroups defined by a rule | [`subgroup.effects()`](#subgroups) |
| Differences in treatment effects across prespecified subgroups | [`subgroup.compare()`](#subgroup-compare) |
| Subgroup estimates after refitting the rule in repeated samples | [`validate.subgroup()`](#validation) |
| Value of a fixed rule or difference in values | [`policy.value()`](#value) |
| Comparisons of fixed rules with a common reference | [`policy.compare()`](#policy-compare) |
| Value within a subgroup or in a specified target population | [Subgroup comparisons](#value-subgroup) and [balancing weights](#value-balance) |
| Covariate balance among patients who received the recommended treatment | [Balance within recommendation groups](#policy-balance) |
| Confidence intervals for fixed rules and comparisons between rules | [Inference for rule value](#policy-inference) |
| Mean outcome under rules fitted on the other folds | [`policy.value()` with cross-fitted rules](#value-crossfit) |

## Index of methods

In
[`fit.subgroup()`](https://jaredhuling.org/personalized/reference/fit.subgroup.md),
`method` specifies how we account for treatment assignment, `loss`
specifies the criterion for estimation and `model` specifies the form of
the benefit score. For example, for a binary outcome we can use
`loss = "logistic"` with either a linear score (`model = "linear"`) or a
sum of trees (`model = "xgboost"`). With `loss = "owl_logistic"` we
classify patients according to the treatment received, with weights that
depend on the outcome. In this case the outcome can be continuous.

We can also specify a fitting procedure by its full name in the first
column of the table. For example, `loss = "logistic_loss_lasso"` gives
the linear logistic fit with the default lasso penalty. The [choice of
penalty](#penalties) can change the fit even when the full name is the
same.

The last column indicates the quantity we can estimate from the fitted
score under the assumptions given for each method. A [mean
difference](#scale) may require a transformation of the fitted score. A
[reward ratio](#owl-logistic) compares the means of the shifted outcomes
used in fitting. A [hazard ratio](#cox) requires a proportional hazards
model. For methods labeled *Decision only*, we use the score to select a
treatment and estimate [effects within the resulting
subgroups](#subgroups) separately.

- *Numeric* includes continuous outcomes, binary outcomes coded 0 and 1,
  and counts.
- *2+* and *3+* indicate at least two and at least three treatments,
  respectively.
- *W* denotes [weighting](#weighting) and *A* denotes
  [A-learning](#a-learning). A-learning is available only for two
  treatments.

Outcome All Continuous Binary Count Survival User defined Treatments All
Two Three or more Method All Weighting A-learning Loss All squared
logistic poisson cox owl_logistic owl_hinge custom Model All linear svm
gam xgboost multivariate angle custom Penalty All lasso ridge
elastic_net group_lasso group_net Interpretation All Mean difference
Reward ratio Decision only Hazard ratio User defined Reset

| Full name | Outcome | Treatments | Method | Interpretation |
|:---|:---|:--:|:--:|:---|
| [`sq_loss_lasso`](#lasso) | Numeric | 2+ | W, A | Mean difference |
| [`logistic_loss_lasso`](#lasso) | Binary | 2+ | W, A | Mean difference |
| [`poisson_loss_lasso`](#lasso) | Count | 2+ | W, A | Mean difference |
| [`sq_loss_gam`](#gam) | Numeric | 2+ | W, A | Mean difference |
| [`logistic_loss_gam`](#gam) | Binary | 2+ | W, A | Mean difference |
| [`poisson_loss_gam`](#gam) | Count | 2+ | W, A | Mean difference |
| [`sq_loss_lasso_gam`](#gam) | Numeric | 2 | W, A | Mean difference |
| [`logistic_loss_lasso_gam`](#gam) | Binary | 2 | W, A | Mean difference |
| [`poisson_loss_lasso_gam`](#gam) | Count | 2 | W, A | Mean difference |
| [`sq_loss_xgboost`](#xgboost) | Numeric | 2 | W, A | Mean difference |
| [`logistic_loss_xgboost`](#xgboost) | Binary | 2 | W, A | Mean difference |
| [`poisson_loss_xgboost`](#xgboost) | Count | 2 | W, A | Mean difference |
| [`cox_loss_lasso`](#cox) | Survival | 2+ | W, A | Hazard ratio |
| [`owl_logistic_loss_lasso`](#owl-logistic) | Numeric | 2+ | W | Reward ratio |
| [`owl_logistic_flip_loss_lasso`](#owl-logistic) | Numeric | 2 | W | Decision only |
| [`owl_logistic_loss_gam`](#owl-logistic) | Numeric | 2 | W | Reward ratio |
| [`owl_logistic_flip_loss_gam`](#owl-logistic) | Numeric | 2 | W | Decision only |
| [`owl_logistic_loss_lasso_gam`](#owl-logistic) | Numeric | 2 | W | Reward ratio |
| [`owl_logistic_flip_loss_lasso_gam`](#owl-logistic) | Numeric | 2 | W | Decision only |
| [`owl_hinge_loss`](#owl-hinge) | Numeric | 2 | W | Decision only |
| [`owl_hinge_flip_loss`](#owl-hinge) | Numeric | 2 | W | Decision only |
| [`sq_loss_angle`](#angle-multivariate) | Numeric | 3+ | W | Mean difference |
| [`sq_loss_rd_angle`](#angle-scalar) | Numeric | 3+ | W | Mean difference |
| [`sq_loss_group_angle`](#angle-scalar) | Numeric | 3+ | W | Mean difference |
| [`logistic_loss_angle`](#angle-glm) | Binary | 3+ | W | Mean difference |
| [`logistic_loss_group_angle`](#angle-glm) | Binary | 3+ | W | Mean difference |
| [`poisson_loss_angle`](#angle-glm) | Count | 3+ | W | Mean difference |
| [`poisson_loss_group_angle`](#angle-glm) | Count | 3+ | W | Mean difference |
| [`custom`](#custom) | User defined | 2 | W, A | User defined |

The links in the first column lead to the fitting procedures. See also
[penalty choices](#penalties), [propensity score
specification](#propensity) and [outcome augmentation](#augmentation).
In R,
[`?personalized_methods`](https://jaredhuling.org/personalized/reference/personalized_methods.md)
gives the help index and each loss has a help topic, e.g.,
[`?sq_loss_group_angle`](https://jaredhuling.org/personalized/reference/method_angle_scalar.md).
For logistic and Poisson losses the choice of [linear
augmentation](#augmentation) applies to the lasso, angle-based methods
and boosted trees.

### Specification of the benefit score

The function
[`score.options()`](https://jaredhuling.org/personalized/reference/score.options.md)
lists the available combinations of losses, models and penalties. For
example, suppose that there are three treatments and we wish to use the
logistic loss. We can supply either the vector of treatment assignments
`trt` or the number of treatments `n.trts`.

``` r
fits <- score.options(n.trts = 3, loss = "logistic")
fits[c("model", "penalty", "id", "alpha")]
```

    ##    model     penalty                        id alpha
    ## 1 linear       lasso       logistic_loss_lasso   1.0
    ## 2 linear       ridge       logistic_loss_lasso   0.0
    ## 3 linear elastic_net       logistic_loss_lasso   0.5
    ## 4    gam                     logistic_loss_gam    NA
    ## 5  angle       ridge       logistic_loss_angle    NA
    ## 6  angle group_lasso logistic_loss_group_angle   1.0
    ## 7  angle   group_net logistic_loss_group_angle   0.5

The first three rows correspond to the same full name (`id`). With
`model = "linear"`, the lasso, ridge and elastic net penalties
correspond to `alpha = 1`, `alpha = 0` and `0 < alpha < 1`,
respectively. The default for `penalty = "elastic_net"` is
`alpha = 0.5`. For example,
`loss = "logistic", model = "linear", penalty = "ridge"` and
`loss = "logistic_loss_lasso", alpha = 0` specify the same fit. A
missing value of `alpha` indicates that the fitting procedure does not
use this mixing parameter.

Only the [scalar angle model](#angle-glm) allows a group lasso with
logistic loss. Thus `loss = "logistic", penalty = "group_lasso"`
suffices to identify the model. With squared error loss, two models
allow a group lasso.

``` r
fits <- score.options(n.trts = 3, loss = "squared", penalty = "group_lasso")
fits[c("model", "id")]
```

    ##          model                  id
    ## 1 multivariate       sq_loss_angle
    ## 2        angle sq_loss_group_angle

With `model = "angle"` we fit the [scalar model](#angle-scalar) to the
observed outcome. With `model = "multivariate"` we fit a [multivariate
model](#angle-multivariate) to a vector formed by multiplying the
outcome by the treatment coding vector. Both yield estimates of
conditional mean differences. The two criteria can give different fitted
scores, so the choice of model is required in this case. With
`score.formula` or `group`, the scalar model allows either the group
lasso or the group elastic net. For squared error,
`penalty = "group_net"` alone retains the multivariate fit. To specify
the scalar group elastic net, use
`model = "angle", penalty = "group_net"`.

### Models and penalties

A penalty limits the size or number of fitted coefficients. The tuning
parameter \\\lambda\\ determines the extent of penalization. With the
lasso, some coefficients may be estimated to be exactly zero. A ridge
penalty shrinks the estimates toward zero and generally retains all of
the covariates. With several treatments we can select the coefficients
for a covariate jointly using a [group lasso](#groups).

| Model for the benefit score | Default form of regularization |
|:---|:---|
| [Linear benefit scores](#lasso), [linear logistic classification](#owl-logistic) and [Cox regression](#cox) with `_lasso` | Lasso on individual coefficients. The `alpha` argument allows a mixture of lasso and ridge penalties. |
| Additive benefit scores for [two](#gam) or [three or more treatments](#angle-gam) | Smoothing penalties shared across treatment comparisons. Optional selection of smooths and binary covariates (`select`). Linear screening (`screen`) and additive classification are available for two treatments. |
| [Boosted trees](#xgboost) | Tree depth, learning rate and number of boosting iterations |
| [Multivariate squared error](#angle-multivariate) and [scalar squared error with `sq_loss_group_angle`](#angle-scalar) | Group lasso or group elastic net across treatments. The multivariate model also allows ridge regression. |
| [Scalar squared error with `sq_loss_rd_angle`](#angle-scalar) and [`logistic_loss_angle` and `poisson_loss_angle`](#angle-glm) | Ridge on treatment by covariate interactions. With linear augmentation of logistic or Poisson loss the penalty includes treatment main effects. |
| [Logistic and Poisson losses with `_group_angle`](#angle-glm) | Group lasso or group elastic net across treatments, with an additional ridge penalty on all coefficients |
| [Linear augmentation](#corrected-penalties) of logistic and Poisson losses with `_lasso` | Lasso on the slopes and ridge on all coefficients |
| [Support vector machines](#owl-hinge) | Penalty on the complexity of the decision function relative to the hinge loss |

We use cross-validation to select many of the tuning parameters. In
cross-validation we partition the data into folds, fit the model
omitting each fold in turn and evaluate the criterion on the omitted
observations. A small prediction error for the chosen loss need not
imply a large improvement in the value of the treatment rule. For
example, fitting a large treatment effect more accurately may have
little effect on treatment choice if the estimated sign remains the
same.

## Adjustment for treatment assignment

Write \\p_a(x)=P(A=a\mid X=x)\\ for the propensity score for treatment
\\a\\. For two treatments let \\p(x)=p_1(x)\\, so \\p_0(x)=1-p(x)\\. We
use \\w\\ for the weight in the fitting criterion and \\m_a\\ for the
factor multiplying the benefit score under treatment \\a\\. Both can
depend on \\x\\. For patient \\i\\ we denote these quantities by \\w_i\\
and \\m\_{A_i}(X_i)\\. The table gives the weights and multipliers we
use to [estimate the benefit score for two treatments](#scale) when the
propensity scores are known or estimated. We can also [specify balancing
weights directly](#balancing).

| `method` | Fitting weight \\w\\ | \\m_0\\ | \\m_1\\ | Squared error target for \\f(x)\\ |
|:---|:---|:---|:---|:---|
| `"weighting"` | \\b(x)/p_A(x)\\ | \\-1\\ | \\1\\ | \\\Delta(x)/2\\ |
| `"a_learning"` | \\1\\ | \\-p(x)\\ | \\1-p(x)\\ | \\\Delta(x)\\ |

Here \\b(x)\\ determines the population over which we average treatment
effects. It is 1 for the study population. The last column gives the
minimizer of the expected loss conditional on \\X=x\\ when we can choose
the score separately at each \\x\\, without a penalty. We refer to this
function as the *population score*. We write \\\widehat f\\ for the
fitted score. Restricting the form of \\f\\, penalization and sampling
variation can all cause \\\widehat f\\ to differ from the population
score.

### Inverse probability weighting

With inverse probability weighting, the probability of receiving
treatment \\a\\ cancels with the denominator of its weight. For example,
for any function \\H\\ of treatment and outcome with finite expectation,

\\E\left\\\frac{b(X)}{p_A(X)}H(A,Y)\mid X=x\right\\
=b(x)\sum\_{a\in\mathcal A}E\\H(a,Y)\mid A=a,X=x\\.\\

Thus each treatment contributes equally to the conditional expected
loss. For two treatments we multiply the benefit score by \\2A-1\\, as
in the modified covariates approach of [Tian et
al. (2014)](https://doi.org/10.1080/01621459.2014.951443). For more
treatments we use a separate [score for each treatment](#multiple).

With `target = "population"`, \\b(x)=1\\. If \\p_a(x)\\ is small, a few
patients receiving treatment \\a\\ can have considerable influence. With
`target = "overlap"` we give greater weight to covariate values at which
all treatments have appreciable probabilities of assignment. The
generalized overlap weights of [Li and Li
(2019)](https://doi.org/10.1214/19-AOAS1282) use

\\b(x)=\left\\\sum\_{a\in\mathcal A}\frac{1}{p_a(x)}\right\\^{-1}.\\

For two treatments the resulting weights are \\1-p(x)\\ for treatment 1
and \\p(x)\\ for treatment 0. Multiplying the conditional loss by a
common positive \\b(x)\\ leaves its minimizer at \\x\\ unchanged. When
we approximate the score by a linear function, for example, the fit
depends on which covariate values receive the most weight.

For any function \\u(X)\\, its mean in the target population is
\\E_b\\u(X)\\=E\\b(X)u(X)\\/E\\b(X)\\\\. Changing \\b\\ can therefore
change a [subgroup mean](#subgroups) even if we retain the same rule.

### Balancing weights

See [Balancing weights for estimation of treatment
rules](https://jaredhuling.org/personalized/articles/balancing_weights.md)
for the specification of the target population, balance constraints and
diagnostic plots.

We can choose weights for the patients receiving each treatment so that
their weighted covariate distribution approximates a common target
distribution. For example, the energy balancing weights of [Huling and
Mak (2024)](https://doi.org/10.1515/jci-2022-0029) minimize an energy
distance between covariate distributions. These weights account for
differences in the joint distribution of the covariates without
requiring a model for treatment assignment.

Let \\b_i\\ denote the mass assigned to patient \\i\\ in the target
population, up to a constant of proportionality. The target mean of a
function \\h\\ of the covariates is \\\sum_i b_i h(X_i)/\sum_i b_i\\.
With equal \\b_i\\ this is the sample mean. Let \\v_i\\ denote the
balancing weight for patient \\i\\ receiving treatment \\A_i\\. For each
treatment \\a\\ we would like

\\\frac{\sum\_{i:A_i=a}v_i h(X_i)}{\sum\_{i:A_i=a}v_i} \\ \simeq\\
\frac{\sum_i b_i h(X_i)}{\sum_i b_i}\\

for functions \\h\\ relevant to the treatment comparison. In
[`fit.subgroup()`](https://jaredhuling.org/personalized/reference/fit.subgroup.md)
we specify \\v_i\\ via `weights` and, for a target other than the full
sample, \\b_i\\ via `target.weights`. The weights \\v_i\\ must already
account for the choice of target. Multiplying them by \\b_i\\ a second
time generally changes the target.

#### Normalization within treatments

Multiplying all the \\v_i\\ for one treatment by a positive constant has
no effect on the weighted covariate means for that treatment. It can,
however, affect the fitted benefit score. For example, suppose that 75
patients receive treatment 0, 25 receive treatment 1 and all have
outcome 4. With unit weights, the squared error criterion for a constant
score \\f\\ is \\75(4+f)^2+25(4-f)^2\\. Its minimizer is \\-2\\ even
though the mean outcome is 4 for both treatments. Giving the treatments
equal total weight yields a score of 0.

For a sample of size \\n\\,
[`fit.subgroup()`](https://jaredhuling.org/personalized/reference/fit.subgroup.md)
uses the weights

\\w_i=\frac{n v_i}{\sum\_{j:A_j=A_i}v_j}.\\

Thus each treatment has total weight \\n\\. When the weights are
constant within each treatment, \\w_i=n/n\_{A_i}\\, where \\n_a\\ is the
number receiving treatment \\a\\. This agrees with inverse weighting by
the observed treatment proportions. For an individual loss \\L_i(f)\\
the resulting criterion, apart from any penalty, satisfies

\\\frac{1}{n}\sum_i w_i L_i(f) =\sum\_{a\in\mathcal
A}\frac{\sum\_{i:A_i=a}v_i L_i(f)}{\sum\_{i:A_i=a}v_i}.\\

If each weighted treatment group represents the target covariate
distribution, the corresponding population criterion averages the
treatment-specific conditional losses over the same distribution of
\\X\\. For example, under the [identification
assumptions](#conditional), the unrestricted squared error score for two
treatments is then \\\Delta(x)/2\\ on the support of the target.
Equality of the total weights alone gives no assurance of covariate
balance. Even exact balance of the means of the individual covariates
can leave differences in their joint distribution.

#### Assessment of covariate balance

The component `covariate.balance(fit)$by.treatment` gives the difference
between each treatment mean and the corresponding target mean before and
after weighting. The component `pairwise` gives differences between
treatments. The weighted means in two treatment groups may agree with
each other and both differ from the target mean. We standardize all
differences for a covariate by its unweighted sample standard deviation
among the patients included in the comparison. For a constant covariate
we report only the unstandardized differences. See the [example with a
discrete covariate](#balance-example).

For example, suppose two covariates each take the values \\-1\\ and
\\1\\ with equal frequency in each treatment group. In the first group
the two covariates always agree, and in the second they always differ.
All differences in covariate means are zero, although the two groups
have no covariate profiles in common. The difference in the mean of the
product of the two covariates is 2.

With `energy = TRUE` we compare the joint covariate distributions using
the empirical energy distance. Let \\u\\ and \\v\\ be vectors of masses
on the observed patients, each normalized to sum to one. Let \\D\_{ij}\\
be the Euclidean distance between the covariates for patients \\i\\ and
\\j\\ after dividing each nonconstant covariate by its sample standard
deviation. The energy distance \\-(u-v)^\top D(u-v)\\ is zero if and
only if the two empirical distributions agree. The distance matrix
requires storage proportional to the square of the sample size.

``` r
z <- cbind(x1 = c(-1, 1, -1, 1), x2 = c(-1, 1, 1, -1))
a <- c(0, 0, 1, 1)
covariate.balance(z, a, formula = ~ x1 * x2)$pairwise
```

    ##   first second variable       sd difference weighted.difference      smd
    ## 1     0      1       x1 1.154701          0                   0 0.000000
    ## 2     0      1       x2 1.154701          0                   0 0.000000
    ## 3     0      1    x1:x2 1.154701          2                   2 1.732051
    ##   weighted.smd
    ## 1     0.000000
    ## 2     0.000000
    ## 3     1.732051

``` r
covariate.balance(z, a, energy = TRUE)$energy$pairwise
```

    ##   first second distance weighted.distance
    ## 1     0      1 1.014612          1.014612

#### Covariate balance and estimation of the benefit score

Consider a benefit score \\f(x)=\beta^\top H(x)\\ for two treatments,
where \\H(x)\\ is a vector of functions of the covariates. Let \\P_a h\\
denote the weighted mean of \\h(X)\\ among patients receiving treatment
\\a\\, and let \\P_b h\\ denote the target mean. Under weighting with
squared error loss and no augmentation or penalty, the normal equations
are

\\\\P_1(HH^\top)+P_0(HH^\top)\\\beta=P_1(HY)-P_0(HY),\\

where \\P_a(HY)\\ denotes the weighted mean of the observed products.
Suppose \\\mu_0(x)=\mu_1(x)=m(x)\\. Conditional on the covariates and
treatment assignments, with weights determined by these variables, the
expectation of the right hand side is \\(P_1-P_0)(Hm)\\. For a constant
\\m\\, balance of the means of \\H\\ suffices to make this expectation
zero. For \\m(x)=\gamma^\top H(x)\\, differences in the means of
products of the components of \\H\\ also enter the estimating equations.

More generally, let the linear predictor under treatment \\a\\ be
\\\eta_a(x)=g(x)+H(x)^\top B v_a\\, where \\g\\ is a common offset,
\\B\\ is a matrix of coefficients and \\v_a\\ is the treatment sign or a
[simplex vertex](#angle-scalar). Write \\h\\ for the inverse link and
\\c\\ for a common linear [augmentation](#augmentation) term, with
\\c=0\\ in its absence. For fixed \\B\\, \\g\\ and \\c\\, the
conditional mean contribution to the gradient of the squared error,
logistic or Poisson loss is proportional to

\\G_a(x)=H(x)v_a^\top \\h(\eta_a(x))-\mu_a(x)+c(x)\\.\\

The difference between averaging these contributions over the weighted
treatment groups and over the target distribution is \\\sum_a
(P_a-P_b)G_a\\. Thus the functions for which balance matters depend on
the outcome means, the loss and the augmentation. With a nonlinear
inverse link, even agreement of the first two moments of \\H\\ generally
leaves differences in the means of \\G_a\\. These calculations pertain
to fixed functions. They do not account for the estimation of \\g\\,
\\c\\ or the rule from the same outcomes.

For \\K\\ treatments, consider squared error loss with a common, fixed
augmentation function \\g\\. Write \\m(x)=K^{-1}\sum_a\mu_a(x)\\ for the
average conditional mean. The contribution of \\m-g\\ to the right hand
side of the normal equations is

\\\sum\_{a=1}^K P_a\\H(m-g)\\v_a^\top.\\

For both [modified covariates](#modified-covariates) and [scalar
angle-based scores](#angle-scalar), the matrix with rows \\v_a^\top\\
has rank \\K-1\\ and its columns sum to zero. Thus this contribution
vanishes if and only if the \\K\\ weighted means of \\H(m-g)\\ agree.
For example, if \\H\\ consists of an intercept and linear terms and
\\m-g\\ is quadratic, balance of products through degree three suffices.
When \\g=m\\, the contribution is zero for any weights. The remaining
terms in the equations involve the treatment effects and products of the
components of \\H\\. If the benefit score model is misspecified, the
choice of weights can change the approximation to the treatment effects
even when \\g=m\\.

For a fitted model, `covariate.balance(fit, score = TRUE)` compares the
functions in \\H\\ before multiplication by treatment indicators or
coefficients. A spline term, for example, contributes several columns.
Replacing the basis by another basis for the same space can change each
column’s standardized difference. For a term with vector of mean
differences \\d\\ and unweighted sample covariance matrix \\S\\, the
largest absolute standardized difference over its linear combinations is

\\\sup\_{\alpha:\\\alpha^\top S\alpha\>0} \frac{\|\alpha^\top
d\|}{\sqrt{\alpha^\top S\alpha}} =\sqrt{d^\top S^+ d},\\

where \\S^+\\ denotes the Moore-Penrose inverse. This quantity depends
only on the span of the centered columns. For a single covariate it
reduces to the absolute standardized mean difference. The maximum is
taken over more directions for a term of higher rank. A common cutoff
across terms of different ranks can therefore be misleading.

``` r
bal <- covariate.balance(fit, score = TRUE)
bal$by.treatment          # Individual basis columns
bal$terms$by.treatment    # Each term relative to the target
bal$terms$pairwise        # Each term between treatments
```

The same comparisons are available for a prespecified `formula` or a set
of columns identified by `group`. With `subgroup = "recommended"` the
comparisons use the original basis and weights within each
[recommendation group](#balance-example). If the outcome was used to
select variables or define the groups, the resulting comparisons
describe the fitted rule.

#### Choice of balancing weights

**Balance relative to the target.** Let \\s_j\\ be the unweighted sample
standard deviation of \\H_j(X)\\. With `formula` and `tol` in
[`create.balancing.function()`](https://jaredhuling.org/personalized/reference/create.balancing.function.md),
stable and entropy balancing weights satisfy

\\\|P_a H_j-P_b H_j\|\leq \delta_j s_j\\

for every treatment \\a\\ and column \\j\\. The argument `tol` specifies
\\\delta_j\\ in units of \\s_j\\, including for binary covariates. Its
default value of zero requires exact balance up to numerical tolerance.
With `tol = 0.05`, two treatment means can differ by as much as 0.10
sample standard deviations. A separate tolerance for each column allows
exact balance on some functions and approximate balance on others.

For patients receiving treatment \\a\\, let
\\q_i=b_i/\sum\_{j:A_j=a}b_j\\. Write the normalized analysis weights as
\\q_i r_i\\, with \\r_i\geq 0\\ and \\\sum\_{i:A_i=a}q_i r_i=1\\. Among
weights satisfying the constraints, the methods differ in the measure of
dispersion minimized within each treatment.

| Method | Criterion | Interpretation |
|:---|:---|:---|
| `"stable"` | \\\sum_i q_i(r_i-1)^2\\ | Squared deviations of the adjustments from one. With equal \\b_i\\ this choice maximizes effective sample size. |
| `"ebal"` | \\\sum_i q_i r_i \log r_i\\ | Relative entropy of the analysis weights with respect to the target weights within treatment. |

See [Zubizarreta (2015)](https://doi.org/10.1080/01621459.2015.1023805),
[Hainmueller (2012)](https://doi.org/10.1093/pan/mpr025) and [Wang and
Zubizarreta (2020, Section 2)](https://doi.org/10.1093/biomet/asz050).
Additional constraints can increase weight variability or make the
problem infeasible. Exact entropy balancing uses
[WeightIt](https://ngreifer.github.io/WeightIt/reference/method_ebal.html).
Stable and approximate entropy balancing use
[optweight](https://ngreifer.github.io/optweight/reference/optweight.svy.html)
with `osqp` and `clarabel`, respectively.

**Balance between treatments.** For stable weights we can specify the
functions whose means should agree across treatments separately from
those whose means should agree with the target. For example,

``` r
weights <- create.balancing.function("stable",
    target = ~ x1 + x2 + x3,
    balance = ~ (x1 + x2 + x3)^2 + I(x1^2),
    balance.tol = 0.05)
```

requires the weighted mean of each covariate in each treatment group to
equal its target mean. For the three pairwise products and \\X_1^2\\,
the difference between the largest and smallest treatment means can be
at most 0.05 sample standard deviations. The means of these four terms
can differ from their target means.

For a column \\H_j\\ in `target` and a column \\L_l\\ in `balance` the
two sets of constraints are

\\\|P_a H_j-P_b H_j\|\leq \delta_j s_j,\qquad \max_a P_a L_l-\min_a P_a
L_l\leq \epsilon_l s(L_l),\\

where \\s(L_l)\\ is the unweighted sample standard deviation of \\L_l\\.
We specify \\\delta_j\\ via `target.tol` and \\\epsilon_l\\ via
`balance.tol`. Both default to zero. A column in both formulas must
satisfy both constraints. With just `target` and `target.tol` the
results agree with those for `formula` and `tol`.

When the constraints involve differences between treatments, we estimate
the weights jointly by minimizing

\\\sum_a\frac{1}{n_a}\sum\_{i:A_i=a}q_i(r_i-1)^2,\\

where \\n_a\\ counts patients receiving treatment \\a\\ with positive
target weight. For equal target weights \\q_i=1/n_a\\. The criterion
then differs from the sum of squared normalized weights by a constant.
Minimizing this sum can increase the effective sample size in one group
and decrease it in another, as in the [example with joint
constraints](https://jaredhuling.org/personalized/articles/balancing_weights.html#balance-between).

**Balance of distributions.** For normalized treatment masses \\u_a\\
and target masses \\u_b\\, energy and kernel balancing minimize a sum of
discrepancies between \\u_a\\ and \\u_b\\ with a quadratic penalty on
the weights. With `improved = TRUE` the criterion also includes a
discrepancy for each pair of treatments.

- [Energy balancing](https://doi.org/10.1515/jci-2022-0029) (`"energy"`)
  uses the energy distance defined above. The [WeightIt
  implementation](https://ngreifer.github.io/WeightIt/reference/method_energy.html)
  uses equal target masses in `personalized`.
- Kernel balancing (`"kernel"`) uses the squared maximum mean
  discrepancy \\(u_a-u_b)^\top K(u_a-u_b)\\ with Gaussian kernel
  \\K\_{ij}=\exp\\-D\_{ij}^2/(2h^2)\\\\. The penalty is \\\lambda\sum_a
  u_a^\top u_a\\. This criterion applies the quadratic formulation of
  [Kallus (2020, Definition 14 and Proposition
  15)](https://jmlr.org/papers/v21/19-120.html) to each treatment
  relative to a common target. Smaller bandwidths \\h\\ give less weight
  to similarities between patients far apart in covariate space. The
  default is the median positive distance. A numerical `bandwidth` in
  the weight function and the same value of `kernel` in
  [`covariate.balance()`](https://jaredhuling.org/personalized/reference/covariate.balance.md)
  specify a common bandwidth for estimation and assessment.

Both methods require `osqp` and storage proportional to the square of
the sample size. Increasing `lambda` gives greater weight to limiting
variability of the weights. The scales of the two penalties differ.
Neither criterion imposes a specified bound on differences in means.

We compute one set of weights from all covariates and treatment
assignments in the fitting sample. The outcomes play no role in this
calculation. We can [cross-fit an outcome
regression](#augmentation-model) for augmentation while holding these
weights fixed. A-learning and the correction at zero for logistic and
Poisson losses require assignment probabilities. With balancing weights
we can use the pilot correction for either loss.

#### Graphical assessment of balance

With
[`plotBalance()`](https://jaredhuling.org/personalized/reference/plotBalance.md)
we can display [standardized
differences](https://jaredhuling.org/personalized/articles/balancing_weights.html#balance-plots)
relative to the target or between treatments, [the specified bounds and
achieved
balance](https://jaredhuling.org/personalized/articles/balancing_weights.html#constraints)
and [differences for terms in the fitted
score](https://jaredhuling.org/personalized/articles/balancing_weights.html#score).
A bound on a difference between two means applies to the functions and
population used to define that constraint.

#### Balance and effective sample size

For treatment \\a\\ let \\u\_{ai}\\ denote the weights normalized to sum
to one within treatment. The effective sample size \\1/\sum\_{i:A_i=a}
u\_{ai}^2\\ equals the group size for uniform weights and decreases with
greater dispersion. In the [squared error
example](https://jaredhuling.org/personalized/articles/balancing_weights.html#balance-precision),
balance of second moments eliminates a spurious treatment interaction at
the expense of a reduction in effective sample size.

#### Agreement between treatments

With [joint
constraints](https://jaredhuling.org/personalized/articles/balancing_weights.html#balance-between),
two weighted treatment groups may agree on a common mean distinct from
the target mean. The resulting change in the estimate of a treatment
effect depends on the relation of that covariate to the treatment
effect.

### A-learning

With A-learning we center the treatment indicator by its conditional
mean. Because \\E\\A-p(X)\mid X\\=0\\, for any function \\g(X)\\ common
to both treatments,

\\E\big\[\\A-p(X)\\\\Y-g(X)\\\mid X=x\big\] =p(x)\\1-p(x)\\\Delta(x).\\

Dividing by \\E\[\\A-p(X)\\^2\mid X=x\]=p(x)\\1-p(x)\\\\ yields the
conditional least squares coefficient \\\Delta(x)\\. The small
denominator when \\p(x)\\ is near 0 or 1 reflects the limited
information about treatment comparisons in these regions. See [Lu, Zhang
and Zeng (2013)](https://doi.org/10.1177/0962280211428383) and [Chen et
al. (2017)](https://doi.org/10.1111/biom.12676).

A-learning uses unit weights to fit the score. To estimate subgroup
means after fitting, `personalized` uses inverse probability weights for
the study population. The overlap option requires
`method = "weighting"`.

### Specification of the propensity scores

In a randomized trial with equal allocation to two treatments we can
specify
`propensity.func = create.propensity.function(probabilities = 0.5)`. For
three or more treatments we name the probabilities by treatment level.
In an observational study the default learner in
[`create.propensity.function()`](https://jaredhuling.org/personalized/reference/create.propensity.function.md)
fits a penalized logistic or multinomial regression. By default it
predicts each patient’s probabilities using a model fitted without that
patient’s fold. It selects the penalty that minimizes the
cross-validated deviance, `lambda.min`. A larger penalty shrinks the
probabilities toward the marginal treatment proportions, which can leave
residual confounding. Omitting both `propensity.func` and `weights`
amounts to using the marginal treatment proportions, which generally do
not account for confounding.

The package orders treatments by their observed factor levels or, for
other types of variables, by their sorted values. The default reference
is the first level. For two treatments, a vector returned by
`propensity.func` gives the probability of the second level even if we
change `reference.trt`. In the formulas, \\p(x)\\ always denotes the
probability of the comparison treatment. For example, if the levels are
0 and 1 and the probability of level 1 is 0.7, we supply 0.7 even with
`reference.trt = 1`. The package then uses \\p(x)=0.3\\ for the
comparison with treatment 0. With three or more treatments a vector
gives the probabilities of the treatments received. A matrix with one
column named for each treatment can be used for either target population
and is required for overlap weighting with three or more treatments.

We can examine the distributions of the estimated probabilities with
[`check.overlap()`](https://jaredhuling.org/personalized/reference/check.overlap.md).
For treatment \\a\\, with analysis weights \\W_i=b(X_i)/p\_{A_i}(X_i)\\,
the effective sample size is \\(\sum\_{i:A_i=a} W_i)^2/\sum\_{i:A_i=a}
W_i^2\\. A small value relative to the number receiving treatment \\a\\
indicates that relatively few patients account for much of the total
weight. The component `fit$weight.diagnostics` reports these quantities.
We can also compute them directly with
[`treatment.weights()`](https://jaredhuling.org/personalized/reference/treatment.weights.md).
For comparisons of covariate means see [assessment of covariate
balance](#balancing).

[Return to the index](#index)

## Estimation of benefit scores for two treatments

### Interpretation of the benefit score

With two treatments, the sign of the benefit score \\f(x)\\ determines
which treatment we recommend at the default cutoff of zero. The
transformation from the score to the conditional mean difference
\\\Delta(x)\\ depends on the loss and the method of adjustment for
treatment assignment. For treatment \\a\\ we form the linear predictor

\\\eta_a(x)=g(x)+m_a(x)f(x).\\

Here \\g(x)\\ is an *offset*, a function held fixed when fitting \\f\\
and common to both treatments. It is zero in the absence of [outcome
augmentation](#augmentation). The inverse link \\h\\ maps a linear
predictor to the outcome scale. For example, with logistic loss \\h\\
maps log odds to a probability. We write the loss at a predictor value
\\v\\ as \\M(y,v)=q(v)-yv\\, omitting terms independent of \\v\\. In
each case \\h(v)=q'(v)\\.

| Loss | \\q(v)\\ | \\h(v)\\ | Interpretation of \\\Delta(x)\\ |
|:---|:---|:---|:---|
| Squared error | \\v^2/2\\ | \\v\\ | Difference in means |
| Logistic | \\\log\\1+\exp(v)\\\\ | \\1/\\1+\exp(-v)\\\\ | Difference in probabilities |
| Poisson | \\\exp(v)\\ | \\\exp(v)\\ | Difference in mean counts |

For a proposed score \\t\\ at \\x\\, define the difference on the
outcome scale by

\\D_x(t)=h\\g(x)+m_1(x)t\\-h\\g(x)+m_0(x)t\\.\\

We estimate \\f\\ by minimizing the sum of the weighted losses over
patients, possibly with a penalty. The corresponding population score
solves \\D_x\\f(x)\\=\Delta(x)\\ whenever the solution is finite. To see
this, the derivative of \\w M(Y,g+m_A t)\\ with respect to \\t\\ is \\w
m_A\\h(g+m_A t)-Y\\\\. Taking its expectation conditional on \\X=x\\
using the [weights and multipliers](#assignment) yields

\\ \begin{cases} b(x)\\D_x(t)-\Delta(x)\\ & \text{under weighting},\\
p(x)\\1-p(x)\\\\D_x(t)-\Delta(x)\\ & \text{under A-learning}.
\end{cases} \\

This calculation assumes correct assignment probabilities and a fixed
offset. For a logistic model a risk difference of exactly 1 or \\-1\\ is
a limiting case with no finite solution. Because \\D_x(0)=0\\ and
\\D_x(t)\\ increases with \\t\\, the population score has the same sign
as \\\Delta(x)\\. Moreover, the two quantities \\h(\eta_a)\\ can each
differ from \\\mu_a(x)\\ by the same amount and still yield the correct
difference. Consequently the contrast can be correctly specified even if
the two conditional means are misspecified.

#### Squared error loss

Here \\D_x(t)=(m_1-m_0)t\\. With weighting we estimate the mean
difference by \\2\widehat f(x)\\, and with A-learning we estimate it by
\\\widehat f(x)\\. The offset cancels from both expressions. At \\x=1\\
in the [example](#example), the two population scores are 1.5 and 3.

``` r
c(weighting = treat.effects(1.5, "sq_loss_lasso", "weighting")$delta,
  a_learning = treat.effects(3, "sq_loss_lasso", "a_learning")$delta)
```

    ##  weighting a_learning 
    ##          3          3

#### Logistic and Poisson losses

For a binary outcome, a score of 1 under weighting yields an estimated
risk difference of about 0.46 with \\g=0\\ and 0.10 with \\g=-3\\.

``` r
treat.effects(c(1, 1), "logistic_loss_lasso", offset = c(0, -3))$delta
```

    ## [1] 0.4621172 0.1012167

For counts, the estimated mean difference under weighting is
\\\exp(g)\\\exp(\widehat f)-\exp(-\widehat f)\\\\. Under A-learning it
is \\\exp(g)\[\exp\\(1-p)\widehat f\\-\exp(-p\widehat f)\]\\. In both
expressions the offset changes the magnitude of the contrast. When the
offset varies across patients, ranking patients by their scores can
yield a different ordering from ranking them by estimated benefit.
Interpreting \\(m_1-m_0)f\\ as the true log mean ratio requires that the
two linear predictors represent the treatment-specific log means. The
analogous qualification applies to log odds ratios with logistic loss.

For the training observations `treatment.effects(fit)$delta` uses the
stored offsets and probabilities. For new patients
`treatment.effects(fit, newx)$delta` evaluates the [fitted nuisance
models](#augmentation-model). If we used functions that returned only
training predictions or specified `keep.nuisance = FALSE`, we supply
`offset` when the model included a common offset. For logistic and
Poisson A-learning we also supply `pi.x`, the [probability of the second
treatment level](#propensity), if the propensity model is unavailable.
The lower level function
[`treat.effects()`](https://jaredhuling.org/personalized/reference/treatment.effects.md)
operates directly on scores and takes the probability of the comparison
treatment. A recommendation based on the sign requires only the score.

### Penalized linear scores

The options `sq_loss_lasso`, `logistic_loss_lasso` and
`poisson_loss_lasso` use \\f(x)=\beta_0+\sum\_{j=1}^P x_j\beta_j\\,
where \\P\\ is the number of columns of the covariate matrix. Because
\\f(x)\\ is multiplied by \\m_A\\ in the linear predictor, \\\beta_0\\
is a treatment main effect and the \\\beta_j\\ are treatment by
covariate interactions. In particular, a covariate with \\\beta_j=0\\
can still be strongly associated with the outcome through \\g(x)\\. With
a nonlinear inverse link, the mean difference may then vary with this
covariate even if the score does not.

We leave \\\beta_0\\ unpenalized. The elastic net penalty on the
remaining coefficients is proportional to

\\\lambda\left\\\alpha\sum\_{j=1}^P\|\beta_j\|+
\frac{1-\alpha}{2}\sum\_{j=1}^P\beta_j^2\right\\.\\

The default `alpha = 1` gives the lasso and `alpha = 0` gives ridge
regression. Except with [linear augmentation](#corrected-penalties), we
use `lambda.min`, the penalty minimizing cross-validation error in
[`glmnet`](https://doi.org/10.18637/jss.v033.i01). The argument `foldid`
specifies the fold for each patient.

We simulate a randomized trial from the [population above](#example),
with independent normal errors of variance 1. We fit the score using
weighting and squared error loss.

``` r
trial <- function(n) {
    x <- sample(-1:1, n, replace = TRUE)
    a <- rbinom(n, 1, 0.5)
    y <- 5 - x + a * (1 + 2*x) + rnorm(n)
    list(x = cbind(x = x), a = a, y = y)
}

set.seed(73)
train <- trial(1800)
fit <- with(train, fit.subgroup(x, y, a,
                                propensity.func = function(x, trt) 0.5,
                                method = "weighting", loss = "sq_loss_lasso"))
profiles <- cbind(x = -1:1)
est <- data.frame(x = profiles[, 1],
                  score = predict(fit, profiles),
                  delta = treatment.effects(fit, newx = profiles)$delta,
                  rule = predict(fit, profiles, type = "trt.group"))
round(est, 2)
```

    ##    x score delta rule
    ## 1 -1 -0.83 -1.65    0
    ## 2  0  0.31  0.61    1
    ## 3  1  1.44  2.87    1

The fitted mean differences are twice the fitted scores before rounding.
We obtain the same treatment recommendations as in the population table
even though the estimated differences deviate from \\-1\\, 1 and 3. We
use this fitted rule in the [independent evaluation](#subgroups). With
three or more treatments the same loss names use a [different coding of
treatment](#multiple).

### Generalized additive models

With `model = "gam"` and two treatments we model
\\f(x)=\beta_0+\sum\_{j=1}^P f_j(x_j)\\. The full names `sq_loss_gam`,
`logistic_loss_gam` and `poisson_loss_gam` also apply to [three or more
treatments](#angle-gam). The transformation to a [mean
difference](#scale) is the same as for a linear score. The additive
model allows the contribution of a continuous covariate to vary
nonlinearly with its value. It excludes interactions among the
covariates in the score unless we supply them as additional predictors.

We fit a smooth function for each continuous covariate and a linear term
for each binary covariate. A constant in any of the smooths could be
absorbed into \\\beta_0\\ without changing \\f(x)\\. We therefore impose
the constraint

\\\sum\_{i=1}^n f_j(X\_{ij})=0,\qquad j=1,\ldots,P,\\

before multiplying by the treatment indicator or its centered value.
Thus \\\beta_0\\ is the sample mean of the fitted scores, with equal
weight given to each patient in the training sample. We use the same
centering for new patients. The first column of
`predict(fit, newx, type = "terms")` gives \\\widehat\beta_0\\ and the
remaining columns give the estimated contributions of the covariates.
Their sum, including the constant, gives the fitted score.

We use [centered thin plate regression
splines](https://stat.ethz.ch/R-manual/R-devel/library/mgcv/html/te.html).
The argument `k` limits the dimension of each basis before centering.
For example, with `k = 6` and at least six distinct values of a
covariate, its smooth has five coefficients. A smoothing penalty limits
the curvature of the fitted function. The argument `method.gam`
specifies the smoothing parameter selection method in `mgcv`, e.g.,
`"REML"` for restricted maximum likelihood. See [Wood
(2004)](https://doi.org/10.1198/016214504000000980).

#### Selection of treatment effect modifiers

The usual smoothing penalty leaves a linear function of the covariate
unpenalized. Thus a large smoothing parameter can result in an
approximately linear contribution to the score. With `select = TRUE`, a
[second penalty](https://doi.org/10.1016/j.csda.2011.02.004) on the
unpenalized component allows the entire smooth to shrink toward zero.
This option leaves the coefficients of binary covariates unpenalized.

With `select = "all"`, we also apply a [quadratic
penalty](https://stat.ethz.ch/R-manual/R-devel/library/mgcv/html/gam.models.html)
\\\lambda_j \beta_j^2\\ to the coefficient \\\beta_j\\ of each binary
covariate \\j\\. We estimate a separate smoothing parameter
\\\lambda_j\\ for each such covariate. The treatment main effect
\\\beta_0\\ remains unpenalized. A fitted contribution can be negligible
even though the coefficient is nonzero.

With `screen = "lasso"` (the `_lasso_gam` options), we first select
covariates by fitting a linear score with a lasso penalty. Screening
reduces the number of smooth functions to estimate. It can also exclude
a covariate whose association with benefit is nonlinear. For example, if
treatment 1 is preferable at both extremes of a symmetrically
distributed covariate and treatment 0 is preferable near the middle, the
linear association may be negligible. When both `screen` and `select`
are specified, only covariates retained by the linear fit enter the
additive model.

For comparisons with and without screening, the argument `gamma` in
[`mgcv::gam()`](https://rdrr.io/pkg/mgcv/man/gam.html) also affects the
amount of smoothing. Its default in
[`fit.subgroup()`](https://jaredhuling.org/personalized/reference/fit.subgroup.md)
is 1 without screening and \\\sqrt{(p+1)/(s+1)}\\ with screening, where
\\p\\ is the number of candidate covariates and \\s\\ is the number of
smooths retained. Specifying `gamma = 1` in both fits holds this aspect
of the fitting criterion fixed.

### Gradient boosted trees

See the [comparison of linear and boosted tree
scores](https://jaredhuling.org/personalized/articles/fitting_itrs_with_xgboost.md)
for estimation of a nonlinear treatment effect.

With `sq_loss_xgboost`, `logistic_loss_xgboost` and
`poisson_loss_xgboost` we approximate \\f\\ by a sum of regression
trees. Splitting on one covariate after a split on another allows their
joint contribution to vary across regions of the covariate space. This
flexibility can make the contribution of a single covariate more
difficult to summarize than in an additive model.

Each successive tree uses the first and second derivatives of the loss
with respect to the current score. For a patient with linear predictor
\\\eta_A=g+m_A f\\ these are

\\w m_A\\h(\eta_A)-Y\\\qquad\text{and}\qquad w m_A^2 h'(\eta_A),\\

where \\h'\\ denotes the derivative of the [inverse link](#scale). Thus
the tree prediction estimates \\f(x)\\ and we use \\D_x\\\widehat
f(x)\\\\ to estimate \\\Delta(x)\\. With [linear
augmentation](#augmentation) of the logistic or Poisson loss we set
\\g=0\\ and replace \\Y\\ by \\Y-c(X)\\ in the first derivative. The
second derivative is unchanged. We re-estimate the outcome model in each
training sample and use the original outcomes to select the number of
trees.

The argument `params` specifies tree depth, learning rate and other
parameters held fixed during cross-validation. We select the number of
trees by minimizing the weighted root mean squared error, logistic loss
or Poisson loss on the validation folds. See [Chen and Guestrin
(2016)](https://doi.org/10.1145/2939672.2939785) and
[`vignette("fitting_itrs_with_xgboost", package = "personalized")`](https://jaredhuling.org/personalized/articles/fitting_itrs_with_xgboost.md).

[Return to the index](#index)

## Estimation of benefit scores for three or more treatments

The [three-treatment
example](https://jaredhuling.org/personalized/articles/multicategory_treatments_with_personalized.md)
compares methods of estimating reference contrasts, selection of terms
and additive treatment comparisons.

### Treatment scores and reference contrasts

For a patient with covariates \\x\\, we can rank \\K\geq 3\\ treatments
using the \\K-1\\ conditional mean differences
\\\Delta\_{ar}(x)=\mu_a(x)-\mu_r(x)\\ for \\a\ne r\\. Including zero for
the reference treatment \\r\\ gives the same ranking as comparing the
conditional means themselves.

We use weighting to estimate a score \\s_a(x)\\ for each treatment,
subject to \\\sum_a s_a(x)=0\\. Both the [modified covariates
approach](#modified-covariates) and [angle-based treatment
coding](#simplex) impose this constraint. The linear predictor under
treatment \\a\\ is \\g(x)+s_a(x)\\. The columns of `predict(fit, newx)`
are estimates of

\\C\_{ar}(x)=s_a(x)-s_r(x),\qquad a\ne r.\\

When larger outcomes are preferable, the default rule recommends the
treatment with the largest positive estimated contrast. If all estimated
contrasts are nonpositive, we recommend the reference treatment. With
squared error loss each column directly estimates a mean difference. The
factor of two in the [two-treatment weighting method](#scale) arises
because that method reports a single treatment score, whereas here we
report differences between treatment scores.

For example, with conditional means of 4, 7 and 10 under three
treatments, the centered means are \\-3\\, 0 and 3. With the second
treatment as reference the differences are \\-3\\ and 3. With the first
as reference they are 3 and 6. In either case the third treatment is
preferable.

For logistic and Poisson losses we first recover the centered scores
using \\s_r=-\sum\_{a\ne r}C\_{ar}/K\\ and \\s_a=s_r+C\_{ar}\\. Then
`treatment.effects(fit)$delta` applies the [inverse link](#scale) before
taking differences,

\\h(g+s_a)-h(g+s_r).\\

The population interpretation follows from minimizing the conditional
expected loss subject to \\\sum_a s_a=0\\. We can increase \\s_a\\ by
any small amount and decrease \\s_r\\ by the same amount without
violating the constraint. With correct weighting the derivative in this
direction is proportional to \\\\h(g+s_a)-\mu_a\\-\\h(g+s_r)-\mu_r\\.\\
At a finite unrestricted minimum this derivative is zero for each \\a\ne
r\\. Consequently the difference on the outcome scale equals
\\\Delta\_{ar}(x)\\. For squared error this also implies
\\s_a(x)=\mu_a(x)-\bar\mu(x)\\, where
\\\bar\mu(x)=K^{-1}\sum_a\mu_a(x)\\.

#### Modified covariates

For [linear benefit scores](#lasso) with squared error, logistic or
Poisson loss, we estimate a separate coefficient vector for each
nonreference treatment. For treatment \\a\ne r\\, the corresponding
block of covariates is \\(I\\A=a\\-I\\A=r\\)(1,X^\top)^\top\\, where
\\I\\ is the indicator function. This coding implies \\s_r=-\sum\_{a\ne
r}s_a\\. For example, if the free scores are 1 and \\-3\\, the reference
score is 2 and the two reported contrasts are \\-1\\ and \\-5\\. The
rule recommends the reference.

The lasso acts on the free coefficients individually. Thus a covariate
can be selected for only some of the free scores. Changing the reference
changes which coefficients are penalized and can change the fitted rule.

### Angle-based treatment coding

We can also represent the \\K\\ treatments by \\K\\ equally spaced
points \\v_a\\ on the unit sphere in \\\mathbb R^{K-1}\\. These points
are the vertices of a regular simplex. For three treatments they form an
equilateral triangle centered at the origin. Each vertex has length 1,
\\v_a^\top v_b=-1/(K-1)\\ for \\a\ne b\\, and \\\sum_a v_a=0\\.

For a vector \\F(x)\\ with \\K-1\\ components, the inner products
\\s_a(x)=v_a^\top F(x)\\ sum to zero. The largest inner product
corresponds to the smallest angle with \\F(x)\\ when \\F(x)\ne 0\\. We
can fit \\F\\ without specifying a reference and then report the
contrasts \\(v_a-v_r)^\top F(x)\\. Changing the reporting reference
alone leaves the relative ordering unchanged.

For squared error, let \\R=Y-g(X)\\ be the response after subtracting a
common prediction, with \\g=0\\ if omitted. The angle-based squared
error methods target the same [mean differences](#contrasts). They
differ in the response used to fit the model and in the penalty.

| `loss` | Response for patient \\i\\ | Fitted quantity | Default penalty |
|:---|:---|:---|:---|
| `sq_loss_angle` | Vector \\K R_i v\_{A_i}\\ | Vector \\G(X_i)\\ | Group lasso |
| `sq_loss_rd_angle` | Scalar \\R_i\\ | Scalar \\v\_{A_i}^\top F(X_i)\\ | Ridge |
| `sq_loss_group_angle` | Scalar \\R_i\\ | Scalar \\v\_{A_i}^\top F(X_i)\\ | Group lasso |
| `sq_loss_gam` | Scalar \\R_i\\ | Scalar \\v\_{A_i}^\top F(X_i)\\ | Smoothness of the additive components |

#### Grouping of coefficients by covariate

In a linear model \\F(x)=\beta_0+\sum\_{j=1}^P x_j\beta_j\\, each
coefficient vector has \\K-1\\ components. For example, with four
treatments and two covariates, age and baseline blood pressure, the
matrix of interaction coefficients has the form

\\\begin{pmatrix} \beta\_{\mathrm{age},1} & \beta\_{\mathrm{age},2} &
\beta\_{\mathrm{age},3}\\ \beta\_{\mathrm{BP},1} &
\beta\_{\mathrm{BP},2} & \beta\_{\mathrm{BP},3} \end{pmatrix}.\\

Each row is a group. The [group lasso penalty of Yuan and Lin
(2006)](https://doi.org/10.1111/j.1467-9868.2005.00532.x) is
proportional to \\\sum_j\\\beta_j\\\_2\\, the sum of the Euclidean
lengths of the rows. If the first row is zero, age drops out of all
treatment contrasts in the score. A retained row may still yield a zero
contrast for a particular pair of treatments. By default each column of
`x` defines a separate group.

Ridge regression penalizes the sum of the squared row lengths. It can be
useful if many covariates have small effects on the contrasts. For
squared error both penalties leave the treatment main effects
\\\beta_0\\ unpenalized and are unchanged by rotating the simplex. The
same grouping applies to the coefficient vectors in the multivariate
model for \\G\\.

#### Nonlinear benefit scores and interactions

In the three scalar fits with `_group_angle`, a group can contain
several columns. For example, with
`score.formula = ~ splines::ns(age, df = 3) * stage` we use a natural
cubic spline in age, a linear term for stage and their interaction. The
three spline basis functions for age form a single group. With four
treatments this group contains nine coefficients. The interaction is a
separate group and can be selected even if a main effect is excluded.

Let \\B_j\\ contain the rows of coefficients for term \\j\\. With the
group lasso the penalty is \\\lambda\sum_j\\B_j\\\_F\\, where
\\\\B_j\\\_F\\ is the square root of the sum of the squared coefficients
in the group. This penalty can exclude a curve from all comparisons. It
does not penalize the curvature of the fitted function. For a matrix of
prespecified predictors, the `group` argument assigns a label to each
column. For example, `group = c(1, 2, 2)` groups the last two columns,
as for indicators of two levels of a three-level covariate.

We construct the basis in each training sample and use the same knots
and boundary knots for prediction in the omitted fold. After fitting,
[`predict()`](https://rdrr.io/r/stats/predict.html) takes the original
covariates. The propensity score model, balancing weights and outcome
regression use the original covariates unless specified separately.

#### Group elastic net and standardization

When two covariates are highly correlated, several combinations of their
coefficients can yield similar fitted scores. With the [elastic
net](https://doi.org/10.1111/j.1467-9868.2005.00503.x), we also penalize
the sum of squared coefficients. For the scalar angle model we use

\\ P\_\lambda(B)=\lambda\sum_j f_j \left\\\alpha
s_j\\B_j\\\_F+\frac{1-\alpha}{2}\\B_j\\\_F^2\right\\. \\

The sum excludes the treatment main effects. With
`penalty = "group_net"` the default is \\\alpha=0.5\\. With the full
loss name, \\\alpha=1\\ by default, which gives the group lasso. We
specify \\\alpha\\ before selecting \\\lambda\\ by cross-validation.

The factor \\f_j\\ specifies the relative penalty for term \\j\\. For
example, with `group = c(1, 2, 2)` and `penalty.factor = c(0, 1)` we
retain the first covariate and select the last two columns jointly. By
default \\f_j=s_j=1\\. With `scale.groups = TRUE` we set
\\s_j=\sqrt{d_j}\\, where \\d_j\\ is the number of design columns for
term \\j\\. This increases the penalty on the norm of a spline with
several basis functions relative to that of a single linear term. The
quadratic component is unchanged.

The same curve can have different coefficient norms under two choices of
basis. Following [Simon and Tibshirani
(2012)](https://doi.org/10.5705/ss.2011.075), with
`standardize = "group"` we center and transform each group so that its
sample covariance matrix is the identity. For the resulting matrix
\\Z_j\\ of training values, \\Z_j^\top Z_j=(n-1)I\\. Thus

\\\\B_j\\\_F^2=\frac{1}{n-1}\sum\_{i=1}^n\\B_j^\top Z\_{ij}\\\_2^2,\\

where \\Z\_{ij}\\ is the transpose of row \\i\\ of \\Z_j\\. The penalty
depends on the fitted contribution of the term and is unchanged by a
nonsingular change of basis within the centered group. This requires
full column rank after centering within each training sample. The choice
of spline space, including its dimension and knots, can still affect the
fitted rule. See the [binary outcome
example](https://jaredhuling.org/personalized/articles/multicategory_treatments_with_personalized.html#penalties-by-term).

### Additive benefit scores for three or more treatments

Consider a baseline marker for which treatment 2 is preferable to
treatment 1 at intermediate values and treatment 1 is preferable at
either extreme. A linear contrast in the marker cannot represent both
changes in the preferred treatment. The comparison of treatment 3 with
treatment 1 may have a different form.

For `model = "gam"` we use the scalar [simplex representation](#simplex)
of [Qi et al. (2020, equations 16 and
18)](https://doi.org/10.1080/01621459.2018.1529597) with an additive
model for the treatment scores. Let \\b_j(x_j)\\ be a column vector of
centered basis functions for covariate \\j\\. A binary covariate has a
single basis function, \\x_j-\bar X_j\\. We estimate

\\F(x)=\beta_0+\sum\_{j=1}^P B_j^\top b_j(x_j), \qquad s_a(x)=v_a^\top
F(x),\\

where \\\beta_0\\ is a vector of \\K-1\\ constants and \\B_j\\ has one
column per simplex coordinate. The two centering constraints serve
different purposes. Since the vertices sum to zero, the scores sum to
zero across treatments for each patient. Since the basis functions have
mean zero in the training sample, each covariate contributes zero on
average to each fitted contrast.

#### Joint estimation across treatment comparisons

For observation \\i\\, write \\\eta_i=g(X_i)+s\_{A_i}(X_i)\\ and let
\\\ell(Y_i,\eta_i)\\ denote half the squared error, logistic loss or
Poisson loss. With weights \\w_i\\ we minimize, for fixed smoothing
parameters,

\\ \sum\_{i=1}^n w_i\ell(Y_i,\eta_i) +\frac{1}{2}\sum\_{j=1}^P\sum_m
\lambda\_{jm} \operatorname{tr}(B_j^\top S\_{jm} B_j). \\

For a smooth function, the first penalty matrix \\S\_{j1}\\ measures
curvature. With `select = TRUE` or `select = "all"` a second matrix
penalizes the linear component. For a binary covariate, `select = "all"`
gives a single penalty proportional to the sum of its squared
coefficients. The treatment main effects are unpenalized.

For each penalty we estimate one smoothing parameter \\\lambda\_{jm}\\
across the \\K-1\\ coordinates, using restricted maximum likelihood by
default. Thus the fitted curves can differ across treatment comparisons,
with the same degree of penalization for a given covariate. For any
orthogonal matrix \\Q\\, replacing \\v_a\\ by \\Q^\top v_a\\,
\\\beta_0\\ by \\Q^\top\beta_0\\ and \\B_j\\ by \\B_j Q\\ preserves both
the linear predictors and the traces in the criterion. Assigning
separate smoothing parameters to individual coordinates would generally
make the fit depend on the orientation of the simplex.

[Park et al. (2022)](https://doi.org/10.1093/biostatistics/kxaa032) also
consider joint selection of treatment-specific smooths for a covariate.
They use a constraint weighted by treatment assignment probabilities and
a penalty on the norm of each component function. Here we use equally
spaced treatment vertices and quadratic penalties. A contribution can be
small across all comparisons without being exactly zero. For exact
exclusion of a prespecified spline or interaction, see [group
penalties](#score-terms).

#### Interpretation of the fitted curves

For treatment \\a\\ compared with treatment \\r\\, the contribution of
covariate \\j\\ is \\b_j(x_j)^\top B_j(v_a-v_r)\\. The array returned by
`predict(fit, newx, type = "terms")` has a row per patient, a column for
the constant and each covariate, and a separate matrix for each
comparison. With squared error the columns sum to the estimated mean
difference. With logistic or Poisson loss the sum is a contrast on the
linear predictor scale. To obtain differences on the outcome scale, we
apply the [inverse link](#contrasts) to each treatment’s linear
predictor, including the common offset. These differences generally do
not have an additive decomposition.

The number of coefficients increases with \\K\\. For example, with four
treatments and a basis of dimension ten, a smooth has \\3(10-1)=27\\
coefficients after centering. Reducing `k` limits the number of
coefficients and can also limit the curvature that can be represented.
See the [three-treatment
example](https://jaredhuling.org/personalized/articles/multicategory_treatments_with_personalized.html#additive-comparisons)
for estimation and interpretation.

### Multivariate least squares

In `sq_loss_angle` we construct a vector of \\K-1\\ responses for each
patient, following [Qi et al. (2020, equations 10 to
14)](https://doi.org/10.1080/01621459.2018.1529597). We fit a linear
model for \\G\\ by minimizing a penalized version of

\\\sum\_{i=1}^n w_i\\K R_i v\_{A_i}-G(X_i)\\\_2^2,\\

where the squared norm sums the squared errors over the \\K-1\\
coordinates. With correct weights the conditional weighted mean \\E(w K
R v_A\mid X=x)/E(w\mid X=x)\\ is \\G(x)=\sum_a v_a\mu_a(x)\\ because the
terms involving \\g(x)\\ sum to zero. The simplex inner products give

\\s_a(x)=\frac{K-1}{K}v_a^\top G(x)=\mu_a(x)-\bar\mu(x).\\

The package applies this scaling before subtracting the reference score.
It fits the multivariate regression by `glmnet` with
`family = "mgaussian"` and a group lasso penalty by default. Even though
\\g(x)\\ cancels from the population score, subtracting a prediction of
a large common component of the outcome can substantially reduce the
variability of the vector response.

### Scalar least squares

In `sq_loss_rd_angle` and `sq_loss_group_angle` each patient contributes
a single residual for the treatment received. We minimize

\\\frac{1}{2\sum_i w_i}\sum_i w_i\\R_i-v\_{A_i}^\top
F(X_i)\\^2+P\_\lambda(\beta),\\

where \\P\_\lambda\\ is a ridge penalty for `sq_loss_rd_angle` and the
[group penalty](#group-net) for `sq_loss_group_angle`. See [Qi et
al. (2020, equation 16)](https://doi.org/10.1080/01621459.2018.1529597)
and [Meng and Qiao (2022, Section 3.2, equations 6 and
7)](https://doi.org/10.1214/22-EJS2025).

With correct weights, minimizing the conditional squared error subject
to the sum constraint centers the \\K\\ residual means \\\mu_a(x)-g(x)\\
about their average. The resulting \\s_a(x)=\mu_a(x)-\bar\mu(x)\\ yields
the same contrasts as multivariate least squares. There is a further
property of the scalar criterion. If \\g(x)=\bar\mu(x)\\, the
conditional residual means already sum to zero. Fitting each mean
exactly then minimizes the unrestricted criterion for any positive
weights depending only on \\A\\ and \\X\\. In an observational study
\\\bar\mu(x)\\ generally differs from \\E(Y\mid X=x)=\sum_a
p_a(x)\mu_a(x)\\. Neither argument removes the bias that can result from
a linear approximation or penalization.

For the scalar group lasso and group elastic net we select the penalty
by minimizing the weighted squared prediction error for the treatment
received across folds. By default we compare 30 logarithmically spaced
fractions from 1 to 0.01 of the smallest penalty that excludes all
groups with positive factors in each training fold. A single positive
`lambda` skips tuning. With `standardize = TRUE` we center and scale the
original covariates within each training fold. The default is `FALSE`.
If we use augmentation during tuning, `augment.func` must accept `newx`
so that we can fit the outcome model in each training fold and predict
in the omitted fold.

#### Population scores for three treatments

For the conditional means 4, 7 and 10, let the rows of `V` be the three
simplex vertices. In the multivariate regression we project \\G\\ onto
the vertices and rescale. In the scalar regression we solve for \\F\\
using the centered means.

``` r
mu <- c(4, 7, 10)
V <- rbind(c(1, 0), c(-1/2, sqrt(3)/2), c(-1/2, -sqrt(3)/2))
G <- crossprod(V, mu)
F <- qr.solve(V, mu - mean(mu))
scores <- cbind(multivariate = drop(2/3 * V %*% G), scalar = drop(V %*% F))
round(scores, 3)
```

    ##      multivariate scalar
    ## [1,]           -3     -3
    ## [2,]            0      0
    ## [3,]            3      3

``` r
stopifnot(max(abs(scores - (mu - mean(mu)))) < 1e-12)
```

The two estimates can differ in a sample. Each observation contributes
to the errors in both coordinates of \\G\\, whereas in the scalar
regression it contributes only through the projection of \\F\\ onto the
vertex for the treatment received.

### Logistic and Poisson losses

For binary and count outcomes we use the scalar predictor
\\g(x)+v_a^\top F(x)\\ for treatment \\a\\ and replace squared error by
[logistic or Poisson loss](#scale). The fitted score columns estimate
differences on the linear predictor scale. For a risk difference or a
difference in mean counts, `treatment.effects(fit)$delta` applies the
[transformation for centered scores](#contrasts). A nonzero common
offset enters that transformation.

With `logistic_loss_angle` and `poisson_loss_angle` we use a ridge
penalty on the interaction coefficients. The treatment main effects are
unpenalized unless we use [linear augmentation](#corrected-penalties).
Scaling each modified column separately would change the relative scales
of the simplex coordinates. We therefore leave these columns unscaled.
When units differ substantially, we can scale the original predictors
using the training sample and apply the same transformation to future
observations.

For joint selection of [terms across treatments](#score-terms),
`logistic_loss_group_angle` and `poisson_loss_group_angle` add the
penalty

\\P\_\lambda(B) + \frac{\rho}{2W}\\B\\\_F^2\\

to the weighted mean loss. Here \\B\\ includes the treatment main
effects, \\B_j\\ contains the coefficients of term \\j\\ alone and
\\W=\sum_i w_i\\. The [group penalty](#group-net) \\P\_\lambda(B)\\
controls selection. For the group lasso with logistic loss see [Meier,
van de Geer and Bühlmann
(2008)](https://doi.org/10.1111/j.1467-9868.2007.00627.x). The
additional quadratic penalty includes groups with zero penalty factors.
A value of \\\rho\>0\\ (`ridge = 1` by default) ensures a finite
solution even with [adjusted responses outside the support of the
outcome](#corrected-penalties). With `lambda = 0` only the quadratic
penalty remains.

We select \\\lambda\\ over the same fractions as for [scalar squared
error](#angle-scalar) using the weighted mean logistic or Poisson loss
for the treatments received. We use the original outcome in the
validation fold. A common offset enters the validation predictor,
whereas a linear correction enters only the training loss.

[Qi et al. (2020, equations 18 and
22)](https://doi.org/10.1080/01621459.2018.1529597) discuss logistic
simplex scoring. The common offset, ridge specification and Poisson
extension describe the implementation in `personalized`. See
[`vignette("multicategory_treatments_with_personalized", package = "personalized")`](https://jaredhuling.org/personalized/articles/multicategory_treatments_with_personalized.md)
for examples.

[Return to the index](#index)

## Outcome augmentation

The [guide to propensity scores and
augmentation](https://jaredhuling.org/personalized/articles/efficiency_augmentation_personalized.md)
illustrates estimation of the nuisance functions, cross-fitting and
prediction for new patients.

The argument `augment.func` specifies the outcome regression. With
`augment.func = TRUE` the loss determines both the family of the outcome
regression and how the predictions enter the estimation of the benefit
score. For example, to estimate conditional risk differences using the
lasso we can use

``` r
fit.subgroup(x, y, trt, loss = "logistic_loss_lasso", augment.func = TRUE)
```

Here we estimate each patient’s response probability under each
treatment and use the two probabilities to calculate a common
[correction to the logistic loss](#logistic-augmented). With
`poisson_loss_lasso` we use [predicted mean counts](#poisson-augmented)
in the corresponding calculation. The default `augment.func = NULL`
omits augmentation.

### Prognostic functions and offsets

Covariates associated with the outcome under all treatments may explain
little variation in treatment benefit. Subtracting their contribution
can reduce the variability of the estimated score. For example, in our
[trial](#example) the average of the two conditional means is 5.5 for
every \\x\\. Subtracting 5.5 leaves conditional means \\-(0.5+x)\\ and
\\0.5+x\\, which agree with the two signed scores under weighting. This
adjustment leaves the mean difference unchanged.

With squared error, fitting \\Y-g(X)\\ using predictor \\m_A f(X)\\ is
equivalent to fitting \\Y\\ using \\g(X)+m_A f(X)\\. This equivalence
generally fails for other losses. For example, with Poisson loss and
\\v=m_A f(X)\\, adding a log offset \\g\\ yields \\\exp(g)\exp(v)-Yv\\
up to a term independent of \\v\\. Subtracting \\c\\ from the response
yields \\\exp(v)-Yv+cv\\. Only the former changes the second derivative
with respect to \\v\\. Thus the two procedures can yield different
scores and different approximations to the conditional mean difference.

[Chen et al. (2017, Section 2.3 and Web Appendix
B)](https://doi.org/10.1111/biom.12676) study linear augmentation of the
loss and give an approximation for small treatment interactions. We use
this argument for [binary outcomes](#logistic-augmented) and
[counts](#poisson-augmented). The population interpretation of a score
fitted with a [link offset](#scale) alone does not imply that the offset
improves efficiency.

### Estimation of the augmentation function

By default
[`create.augmentation.function()`](https://jaredhuling.org/personalized/reference/create.augmentation.function.md)
fits a penalized outcome regression with treatment, covariates and their
interactions. We predict each patient’s outcome under each treatment
using `lambda.min`. The argument `scale` specifies the quantity to use
in
[`fit.subgroup()`](https://jaredhuling.org/personalized/reference/fit.subgroup.md).
The following table gives the scale selected by `augment.func = TRUE`.

| Procedure | `scale` | Use of the predictions |
|:---|:---|:---|
| Squared error, including angle-based methods | `"response"` | Subtract a common prediction from \\Y\\ |
| Outcome weighted learning | `"response"` | Form the reward \\Y-g(X)\\ |
| Logistic and Poisson losses with `_gam` or `_lasso_gam` | `"link"` | Add a common offset on the log odds or log mean scale |
| Logistic and Poisson losses with `_lasso`, `_angle` or `_xgboost` | `"arm.means"` | Estimate a common correction from the treatment-specific probabilities or mean counts |
| Cox regression | `"link"` | Include a common prognostic function in the log hazard |

For logistic and Poisson losses, supplying a function that returns one
value per patient specifies a common link offset. For example,
`augment.func = create.augmentation.function("binomial", scale = "link")`
specifies a log odds offset. A function that returns a matrix of
probabilities or mean counts with columns named for the treatment levels
specifies linear augmentation. With a package outcome regression we can
also specify `correction = "pilot"` or `"zero"` in
[`fit.subgroup()`](https://jaredhuling.org/personalized/reference/fit.subgroup.md)
to calculate the correction from its treatment-specific predictions.

The link is the transformation from the outcome mean to the linear
predictor, e.g., the logarithm for a Poisson model. For a common
prediction, the helper averages the predictions equally across
treatments under weighting. Under A-learning with squared error,
logistic or Poisson loss, it weights the predictions by the assignment
probabilities. For example, let \\\ell_a(x)\\ be the fitted log mean
under treatment \\a\\. The common Poisson offset is
\\(\ell_0+\ell_1)/2\\ with weighting and \\(1-p)\ell_0+p\ell_1\\ with
A-learning. When both fitted log means are correct, these choices allow
the two linear predictors to equal the two true log means
simultaneously. Averaging the log means and then exponentiating
generally differs from averaging the means.

By default the helper uses *cross-fitting*. For each patient we estimate
the outcome regression without the observations in that patient’s fold
and predict for the omitted fold. This separates each patient’s outcome
from estimation of that patient’s augmentation term. The outcome still
contributes to fitting the benefit score, so we need a separate
assessment of the treatment rule. With `match.id` we keep members of a
matched set together during resampling. See [Chernozhukov et
al. (2018)](https://doi.org/10.1111/ectj.12097) and
[`vignette("efficiency_augmentation_personalized", package = "personalized")`](https://jaredhuling.org/personalized/articles/efficiency_augmentation_personalized.md).

We refer to the propensity score model and the outcome regression as
*nuisance models*. The function
[`fit.nuisance()`](https://jaredhuling.org/personalized/reference/fit.nuisance.md)
fits either model separately. With
[`fit.subgroup()`](https://jaredhuling.org/personalized/reference/fit.subgroup.md),
the fitted models are available as `fit$nuisance$propensity` and
`fit$nuisance$outcome` when we use
[`create.propensity.function()`](https://jaredhuling.org/personalized/reference/create.propensity.function.md)
and
[`create.augmentation.function()`](https://jaredhuling.org/personalized/reference/create.augmentation.function.md),
respectively. The argument `learner` in either function specifies the
regression model. In addition to penalized regression (`"glmnet"`, the
default), the choices include [generalized additive
models](https://doi.org/10.1080/01621459.2016.1180986) (`"gam"`),
[boosted trees](https://doi.org/10.1145/2939672.2939785) (`"xgboost"`)
and user-specified fitting functions.

With additive models and boosted trees, we fit a separate outcome
regression within each treatment group. These models allow the entire
covariate association to differ by treatment, at the cost of estimating
each regression with fewer patients. For the propensity score we fit one
binary or multinomial model to all treatments. For example,
`create.propensity.function(learner = "gam")` and
`create.augmentation.function("poisson", learner = "xgboost", scale = "arm.means")`
specify an additive propensity model and boosted trees for the mean
counts. Either can be used with a linear benefit score. The argument
`learner.args` specifies the covariates with linear terms in additive
models (`linear`) or the candidate numbers of boosting iterations for
cross-validation (`nrounds`). See
[`?fit.nuisance`](https://jaredhuling.org/personalized/reference/fit.nuisance.md)
for the model controls.

For an uncensored outcome, `predict(fit$nuisance$outcome, newx)` gives a
matrix of estimated conditional means, one column per treatment. We
obtain these predictions from the outcome regression fitted to the
entire training sample. Omitting `newx` gives the predictions used in
fitting the benefit score, expressed on the outcome scale. Subtracting
two columns gives a second estimate of the same conditional mean
difference we obtain from [the benefit score](#scale). The two estimates
need not agree since we fit the models using different criteria.

### Linear augmentation of the logistic loss

For a binary outcome the estimand is a conditional risk difference. Let
\\u_a(x)\\ denote the fitted response probability under treatment \\a\\
and \\v_a(x)\\ the corresponding treatment score. For two treatments
\\v_a=m_a f(x)\\. For three or more treatments we use [centered
treatment scores](#simplex), so that \\\sum_a v_a(x)=0\\. Write
\\h(v)=1/\\1+\exp(-v)\\\\. With a correction \\c(x)\\ held fixed during
fitting, we minimize

\\ \sum_i w_i\left\[\log\\1+\exp(v\_{A_i}(X_i))\\
-\\Y_i-c(X_i)\\v\_{A_i}(X_i)\right\]+P. \\

For linear scores \\P\\ denotes the [penalty](#corrected-penalties) on
the coefficients. For [boosted trees](#xgboost) we use the derivatives
of the individual loss to fit successive trees. We estimate the risk
difference for treatment \\a\\ relative to treatment \\j\\ by
\\h(v_a)-h(v_j)\\. The correction is used only in fitting.

#### Two treatments

At a given covariate value, let \\p\\ be the probability of treatment 1.
With correct treatment probabilities, \\E(w_A m_A\mid X)=0\\. Thus,
adding \\cv_A\\ before weighting leaves the population objective
unchanged even if we restrict \\f\_\beta\\ to be linear. An
[offset](#offsets) changes the argument of \\h\\ and can change the best
linear approximation.

At a fixed score \\t\\, let \\e_a(t)=u_a-h(m_a t)\\. Substitution of the
fitted means into the conditional variance calculation of [Chen et
al. (2017, Web Appendix B)](https://doi.org/10.1111/biom.12676) gives

\\c_t=(1-p)e_1(t)+p e_0(t).\\

With `correction = "zero"` we evaluate this expression at \\t=0\\,
giving \\(1-p)u_1+p u_0-1/2\\. This approximation is motivated by small
interactions. With `correction = "pilot"`, the default, we first solve
\\h(m_1t)-h(m_0t)=u_1-u_0\\ separately for each patient. The two
residual means then agree. Under weighting, \\h(t)+h(-t)=1\\, so
\\c_t=(u_0+u_1-1)/2\\. Under A-learning the corresponding correction
solves \\(1-p)\mathrm{logit}(u_0-c)+p\\\mathrm{logit}(u_1-c)=0\\.

#### Three or more treatments

The same residual argument gives the pilot correction from \\\sum_a
\mathrm{logit}(u_a-c)=0\\. For a fitted risk difference of magnitude one
we use the limiting correction of zero. The correction at zero is

\\ c_0=\frac{\sum_a (u_a-1/2)/p_a}{\sum_a 1/p_a}, \\

where \\p_a\\ is the probability of receiving treatment \\a\\. To see
the reason for the inverse probabilities, consider the derivative with
respect to the vector of simplex coordinates. At zero its value is
\\v_A^\*\\1/2-Y+c\\/p_A\\, where \\v_a^\*\\ denotes the unit vertex for
treatment \\a\\. Its conditional mean is independent of \\c\\. Because
the vertices have unit length, minimizing the trace of its conditional
covariance amounts to minimizing \\\sum_a (1/2-\mu_a+c)^2/p_a\\.
Replacing the true conditional means \\\mu_a\\ by \\u_a\\ gives the
expression above. This extension requires all assignment probabilities.
The pilot under weighting can also be used with balancing weights.

The variance calculation concerns the estimating equation at a given
score with known assignment probabilities. The unrestricted pilot can
differ from the best linear approximation. Neither correction is
guaranteed to reduce the variability of an estimated risk difference
after fitting both nuisance regressions.

### Linear augmentation of the Poisson loss

For a count outcome the estimand is a conditional difference in mean
counts. With \\v_i=v\_{A_i}(X_i)\\ we minimize

\\\sum_i w_i\left\[\exp(v_i)-\\Y_i-c(X_i)\\v_i\right\] +P.\\

For two treatments \\v_a(x)=m_a(x)f(x)\\ and \\c(x)\\ is common to both
treatments. For either set of [weights and multipliers](#assignment),
\\E(wm_A\mid X=x)=0\\ under correct assignment probabilities.
Consequently the correction adds zero to the conditional expected
derivative for every proposed score. The population score satisfies

\\\exp\\m_1 f(x)\\-\exp\\m_0 f(x)\\=\Delta(x).\\

We estimate the difference by substituting the fitted score into this
expression. Thus the two outcome predictions enter only during fitting.
We need no offset for new patients. For A-learning we use the fitted or
supplied assignment probability to compute the multipliers.

#### Choice of the correction

At a fixed preliminary score \\t\\, the estimating function is the
derivative \\w m_A\\\exp(m_A t)-Y+c\\\\. Its conditional mean is
constant in \\c\\. With finite second moments, minimizing its
conditional variance is therefore equivalent to minimizing its
conditional second moment. Differentiating the latter with respect to
\\c\\ yields

\\c^\*(x;t)=\frac{E\[w^2m_A^2\\Y-\exp(m_A t)\\\mid X=x\]}{E(w^2m_A^2\mid
X=x)}.\\

Let \\u_a(x)\\ denote the predicted mean count under treatment \\a\\.
For both weighting and A-learning, substituting the assignment
probabilities and multipliers yields the estimate

\\\widehat c(x;t)=(1-p)\\u_1-\exp(m_1t)\\+p\\u_0-\exp(m_0t)\\.\\

The coefficient of the residual mean for treatment 1 is \\1-p\\ because
the variance involves the squared weights and multipliers. With
`correction = "zero"` we use \\t=0\\. With the default
`correction = "pilot"` we choose \\t\\ to solve
\\\exp(m_1t)-\exp(m_0t)=u_1-u_0\\, so the two residual means agree.

For three or more treatments the pilot correction satisfies \\\sum_a
\log(u_a-c)=0\\. Thus the adjusted means have geometric mean one. At
zero we use the same inverse probability weighted average as for the
logistic loss, with 1 in place of \\1/2\\. We estimate the difference in
means for treatments \\a\\ and \\j\\ by \\\exp(v_a)-\exp(v_j)\\.

### Penalties and tuning with linear augmentation

For logistic loss the adjusted response \\Y-c\\ can lie outside
\\\[0,1\]\\. For Poisson loss it can be negative. In either case the
loss for an individual observation can be unbounded below. For linear
scores a positive ridge penalty on all coefficients, including the
treatment main effects, ensures a finite minimizer.

Write \\W=\sum_i w_i\\, let \\\beta\\ contain all coefficients and let
\\S\\ index the slopes. For the lasso fits the default penalty on the
summed loss scale is

\\P=\frac{\rho}{2}\\\beta\\\_2^2+W\lambda\sum\_{j\in S}\|\beta_j\|.\\

The argument `ridge` specifies \\\rho\\ (default 1). By default we
divide each modified covariate by its weighted standard deviation before
applying the penalty. The argument `alpha` allows a mixture of lasso and
ridge penalties on the slopes as in the [elastic net](#lasso). For
`logistic_loss_angle` and `poisson_loss_angle` we use
\\P=\lambda\\\beta\\\_2^2/2\\ in the original units. The [group lasso
fits](#angle-glm) replace the sum of absolute slopes in the displayed
penalty by the sum of the group norms.

In each case we select \\\lambda\\ by cross-validation unless a single
value is supplied. We re-estimate the outcome regression in each
training sample and evaluate the original loss on the validation sample.
For the automatic lasso sequence we compare fractions of the smallest
penalty that sets all penalized slopes to zero in each training sample.
See
[`?linear_augmentation`](https://jaredhuling.org/personalized/reference/linear_augmentation.md)
for the tuning parameters and [boosted trees](#xgboost) for the tree
fitting criterion.

[Return to the index](#index)

## Outcome weighted learning

### Treatment choice by weighted classification

With outcome weighted learning we estimate the treatment rule by
classifying patients according to treatment received. We give greater
weight to correctly classifying patients with favorable outcomes. For a
fixed rule \\d\\ and the [assignment weights](#weighting)
\\w=b(X)/p_A(X)\\,

\\E\[w Y I\\A=d(X)\\\]=E\[b(X)\mu\_{d(X)}(X)\].\\

With \\b=1\\ the right hand side is the value of the rule. Subtracting a
common function \\g(X)\\ from \\Y\\ changes the right hand side by
\\-E\\b(X)g(X)\\\\ for every rule. Thus the same rule maximizes either
criterion. This observation allows us to use the residual \\R=Y-g(X)\\
as the reward. Without augmentation, \\R=Y\\.

For two treatments let \\T=2A-1\\. To use a classification procedure
with nonnegative weights, we construct a label \\D\\ equal to 1 or
\\-1\\ and a nonnegative reward weight \\B\\. We minimize a penalized
sum of terms \\w B L(D f(X))\\, where \\L\\ is a classification loss.
The product \\D f(X)\\ is the *margin*. A positive margin means that the
sign of the score agrees with the label.

| Option | Label \\D\\ | Reward weight \\B\\ |
|:---|:---|:---|
| Shift (default) | \\T\\ | \\R-\min_i R_i\\ |
| Flip (`_flip_`) | \\T\\ if \\R\geq 0\\ and \\-T\\ otherwise | \\\lvert R\rvert\\ |

With a shift, even a positive minimum is subtracted. A single large
negative residual can substantially change the relative weights. With a
flip, a negative reward contributes to the opposite class and a zero
reward has zero weight. See [Chen et al. (2017,
p. 1203)](https://doi.org/10.1111/biom.12676).

To relate the classification criterion to \\\Delta(x)\\, let \\Q\_+(x)\\
and \\Q\_-(x)\\ be the expected weights \\w B\\ contributed by the two
classes given \\X=x\\. For example, \\Q\_+(x)=E\\w B I(D=1)\mid X=x\\\\.
Their difference is \\E(w B D\mid X=x)\\. With a flip, \\BD=TR\\. With a
fixed common shift \\c\\, \\BD=T(R-c)\\. In either case correct
weighting gives

\\Q\_+(x)-Q\_-(x)=b(x)\Delta(x).\\

Thus choosing the class with the larger expected weight selects the
treatment with the larger conditional mean. For the shift calculation we
treat \\c\\ as fixed. The implementation uses the sample minimum, so the
numerical scores can depend on the sample through this minimum as well
as through model fitting.

### Logistic classification

The logistic classification loss is \\L(z)=\log\\1+\exp(-z)\\\\. At
\\x\\ the conditional risk, i.e., the expected weighted loss for a
proposed score \\t\\, is \\Q\_+(x)L(t)+Q\_-(x)L(-t)\\. If both expected
weights are positive, differentiation yields the population score
\\f(x)=\log\\Q\_+(x)/Q\_-(x)\\\\. Its sign agrees with the sign of
\\\Delta(x)\\.

With a fixed shift \\c\\, the ratio is

\\\exp\\f(x)\\=\frac{\mu_1(x)-g(x)-c}{\mu_0(x)-g(x)-c}.\\

For example, with conditional means 4 and 7 and no augmentation,
subtracting 2 changes the ratio from \\7/4\\ to \\5/2\\. The difference
remains 3. For the shifted logistic losses
`treatment.effects(fit)$gamma` estimates the ratio of the mean shifted
rewards. With flipped labels both treatments can contribute to either
class. The package provides the score for treatment selection and leaves
`gamma` and `delta` unavailable.

For two treatments we can use a [linear score](#lasso) with
`owl_logistic_loss_lasso`, an [additive score](#gam) with
`owl_logistic_loss_gam` or an additive score after variable selection
with `owl_logistic_loss_lasso_gam`. Each has a corresponding `_flip_`
option. See [Xu et al. (2015)](https://doi.org/10.1111/biom.12322).

With three or more treatments, `owl_logistic_loss_lasso` fits a weighted
multinomial logistic regression using shifted rewards. The population
class probabilities in the weighted sample are proportional to the mean
shifted rewards at \\x\\. The model returns all \\K\\ class scores. The
difference of two class scores estimates the log ratio of the
corresponding mean shifted rewards. For all outcome weighted learning
methods the first treatment level is the reference, regardless of
`reference.trt`. The multinomial fit reports `gamma` relative to this
level. With more than two classes there is no unique opposite class for
a negative reward.

### Hinge loss

With `owl_hinge_loss` and `owl_hinge_flip_loss` we use
\\L(z)=\max(0,1-z)\\. For \\-1\leq t\leq 1\\ the conditional risk has
slope \\Q\_-(x)-Q\_+(x)\\. If treatment 1 has the larger conditional
mean, the risk decreases up to \\t=1\\ and cannot decrease further. The
corresponding minimizer when treatment 0 is preferable is \\-1\\. Thus
the sign determines the recommendation, and the margin has no
interpretation in units of the outcome.

We fit a weighted support vector machine, following [Zhao et
al. (2012)](https://doi.org/10.1080/01621459.2012.695674). The kernel
determines the form of the decision boundary. The cost `C` determines
the penalty for errors relative to the complexity of the fitted
function. The function
[`weighted.ksvm()`](https://jaredhuling.org/personalized/reference/weighted.ksvm.md)
selects among candidate costs by cross-validation using weighted
classification accuracy. It uses the optimization routines in
[`kernlab`](https://doi.org/10.18637/jss.v011.i09). The components
`cv.status` and `status` of the underlying model give convergence
information. We assess the magnitude of treatment effects by comparing
outcomes [within subgroups](#subgroups).

[Return to the index](#index)

## Survival outcomes and user-defined losses

### Right-censored survival outcomes

Let \\U\\ be the event time and \\C\\ the censoring time. We observe
\\\min(U,C)\\ and the event indicator \\\delta=I(U\leq C)\\. The hazard
is the instantaneous event rate among patients who have remained event
free. With `cox_loss_lasso` we use a proportional hazards model, under
which the hazard at time \\t\\ for treatment \\a\\ is
\\\lambda_0(t)\exp\\\eta_a(x)\\\\, where \\\lambda_0(t)\\ is the
baseline hazard and \\\eta_a\\ is the log relative hazard predictor. The
hazard ratio for \\a\\ relative to \\r\\ is \\\exp(\eta_a-\eta_r)\\.
This interpretation requires a correctly specified model and appropriate
independent censoring given the modeled variables.

The package reverses the sign of the fitted treatment score so that
larger scores favor a lower hazard. For two treatments the model uses
\\\eta_a=g-m_a f\\ with the [multipliers](#assignment) for weighting or
A-learning. With more treatments we report \\f\_{ar}=-(\eta_a-\eta_r)\\.
The following transformations yield the fitted hazard ratios.

| Treatments and method    | Fitted hazard ratio relative to the reference |
|:-------------------------|:----------------------------------------------|
| Two, weighting           | \\\exp(-2f)\\                                 |
| Two, A-learning          | \\\exp(-f)\\                                  |
| Three or more, weighting | \\\exp(-f\_{ar})\\ for reported column \\a\\  |

For two treatments `treatment.effects(fit)$gamma` retains the
transformation \\\exp(-f)\\ for compatibility. Under weighting this is
the square root of the fitted hazard ratio. With three or more
treatments the package returns the scores without a `gamma`
transformation. To compare treatments in units of time we use
[restricted mean survival](#rmst).

We minimize a negative Cox partial log likelihood with a [lasso
penalty](#lasso). In the absence of ties, the unpenalized part is

\\-\sum\_{i:\delta_i=1}w_i\left\\\eta_i-\log\left(\sum\_{j\in\mathcal
R_i}w_j\exp(\eta_j)\right)\right\\,\\

where \\\eta_i=\eta\_{A_i}(X_i)\\ and \\\mathcal R_i\\ consists of
patients still under observation and event free just before the event
for patient \\i\\. Because the denominator involves the entire risk set,
the [derivation for squared error, logistic and Poisson losses](#scale)
does not establish the interpretation of a Cox score with an arbitrary
prognostic offset. See [Tian et
al. (2014)](https://doi.org/10.1080/01621459.2014.951443) and [Simon et
al. (2011)](https://doi.org/10.18637/jss.v039.i05).

### Custom losses

For two treatments the estimand depends on the loss supplied to
`fit.custom.loss`. Let \\M(y,v)\\ be differentiable in \\v\\ with
increasing derivative \\M_v(y,v)\\. With zero offset and correct
assignment probabilities, the derivative of the conditional expected
loss at a score of zero is proportional to

\\E\\M_v(Y,0)\mid A=1,X=x\\-E\\M_v(Y,0)\mid A=0,X=x\\.\\

In particular, if \\M_v(y,0)=-y\\ the derivative has the opposite sign
to \\\Delta(x)\\. A positive mean difference then favors a positive
score. If \\M_v(y,0)=-u(y)\\ for a nonlinear function \\u\\, the
comparison is between conditional means of \\u(Y)\\. Even an increasing
transformation can change the ordering of the two means. The magnitude
of the score depends on the entire loss. See [Chen et al. (2017, Section
2)](https://doi.org/10.1111/biom.12676).

The fitting function accepts `x`, `y`, `weights` and a final `...`. The
supplied design matrix already contains the treatment multiplier times
the intercept and covariates. We minimize the weighted loss and return a
list containing `model`, `predict` and, optionally, `coefficients`. The
prediction function receives the original covariates and returns the
benefit score including the treatment main effect. The package does not
supply an automatic effect transformation. See
[`?fit.subgroup`](https://jaredhuling.org/personalized/reference/fit.subgroup.md)
for examples.

[Return to the index](#index)

## Prediction and evaluation of treatment rules

### Score transformations

The following table summarizes the interpretation of
`predict(fit, newx)`. In each row \\f\\ denotes a fitted score. For two
treatments, \\D_x\\ gives the [difference on the outcome scale](#scale).
For three or more treatments we report [contrasts with the reference
score](#contrasts), except for multinomial classification.

| Fit | Reported score | Treatment comparison |
|:---|:---|:---|
| [Squared error, two treatments](#scale) | \\f\\ | `delta` is \\2f\\ under weighting and \\f\\ under A-learning |
| [Logistic or Poisson loss, two treatments](#scale) | \\f\\ | `delta` is \\D_x(f)\\. For new patients we use the saved models or supplied values for the offset and, with A-learning, the [second-level probability](#propensity). |
| [Squared error, logistic or Poisson loss, three or more treatments](#contrasts) | \\C\_{ar}\\ | `delta` is \\C\_{ar}\\ for squared error. For logistic and Poisson losses we transform the centered scores to the outcome scale before subtracting. |
| [Logistic classification with a shift](#owl-logistic) | Binary score or all class scores | `gamma` is the estimated ratio of mean shifted rewards relative to the first treatment |
| [Logistic classification with a flip or hinge loss](#rewards) | Classification score | The sign determines the recommendation at cutoff zero. No mean difference is available from the score alone. |
| [Cox regression](#cox) | Negative log hazard contrast, halved under binary weighting | `gamma` is \\\exp(-f)\\ for two treatments. See the [hazard ratio formulas](#cox). |
| [Custom loss](#custom) | User-specified score | The transformation depends on the loss. |

The components `delta` and `gamma` belong to the list returned by
[`treatment.effects()`](https://jaredhuling.org/personalized/reference/treatment.effects.md).
Unavailable transformations are recorded as `NA`. A difference in
outcomes within an estimated subgroup requires a separate calculation
even when the fitted scores have a mean difference interpretation.

### Treatment recommendations and score cutoffs

With two treatments the default rule recommends treatment 1 if the score
exceeds zero and treatment 0 otherwise. A nonzero `cutpoint` is in units
of the score. For example, to require an estimated mean difference
exceeding 2 under squared error loss, we use a cutoff of 1 with
weighting and 2 with A-learning. For logistic or Poisson loss a single
cutoff on the score need not correspond to a common minimum benefit
across patients. When the minimum benefit is specified on the outcome
scale we can apply it directly to
`treatment.effects(fit, newx = newx)$delta`.

With three or more treatments we compare the largest estimated contrast
to the cutoff. A tie with the cutoff favors the reference. Multinomial
outcome weighted learning uses the largest class score directly. When
smaller outcomes are preferable, `larger.outcome.better = FALSE`
reverses the comparisons.

A quantile cutoff such as `cutpoint = "quant75"` in
[`fit.subgroup()`](https://jaredhuling.org/personalized/reference/fit.subgroup.md)
is estimated on the training sample and stored as `fit$threshold`. By
default [`predict()`](https://rdrr.io/r/stats/predict.html) retains this
numeric cutoff. Specifying `"quant75"` again in
[`predict()`](https://rdrr.io/r/stats/predict.html) recalculates the
percentile among the new patients. The recommendation for an individual
patient can then depend on the other patients included in the prediction
call.

### Effects within subgroups defined by a treatment rule

The [evaluation
vignette](https://jaredhuling.org/personalized/articles/treatment_rule_evaluation.md)
compares the estimands for subgroup effects, differences across
subgroups and differences between treatment rules.

For a fixed rule \\d\\, e.g., the rule fitted in the [training
sample](#lasso), let \\M\_{aj}=E_b\\\mu_a(X)\mid d(X)=j\\\\ be the mean
outcome under treatment \\a\\ in the target population of patients for
whom we recommend treatment \\j\\. For a fully observed outcome, the
entry in row \\a\\ and column \\j\\ of `subgroup.effects()$avg.outcomes`
estimates \\M\_{aj}\\ by

\\\widehat M\_{aj}= \frac{\sum_i I\\d(X_i)=j,A_i=a\\W_iY_i} {\sum_i
I\\d(X_i)=j,A_i=a\\W_i},\qquad W_i=\frac{b(X_i)}{p\_{A_i}(X_i)}.\\

Rows index treatment received and columns index treatment recommended.
The denominator is the sum of the analysis weights in the cell. An empty
cell yields a missing estimate.

For two treatments, the subgroup effect among patients recommended
treatment 1 is \\M\_{11}-M\_{01}\\. In the group recommended treatment 0
the order reverses, yielding \\M\_{00}-M\_{10}\\. Thus a positive
subgroup effect favors the recommended treatment when larger outcomes
are preferable. We apply our fitted rule to an independent sample from
the same trial population.

``` r
set.seed(74)
test <- trial(3000)
score <- predict(fit, test$x)
rule <- predict(fit, test$x, type = "trt.group")
eff <- subgroup.effects(score, test$y, test$a, pi.x = 0.5,
                        cutpoint = fit$threshold)
round(eff$avg.outcomes, 2)
```

    ##            Recommended 0 Recommended 1
    ## Received 0           5.9          4.45
    ## Received 1           5.0          6.48

``` r
round(unname(eff$subgroup.effects), 2)
```

    ## [1] 0.90 2.04

``` r
round(eff$overall.subgroup.effect, 2)
```

    ## [1] 1.66

For patients recommended treatment 0 we subtract the second row from the
first, and for those recommended treatment 1 we subtract the first row
from the second. The two estimates correspond to the advantages of 1 and
2 in the [population example](#example). The overall contrast compares
patients who received their recommended treatment with patients who
received the other treatment. Its population counterpart is
\\(1+1+3)/3=5/3\\. This comparison differs from the gain of \\4/3\\ over
assigning everyone to treatment 0 because the two rules agree at
\\x=-1\\ in the latter comparison.

#### Comparisons with more than two treatments

For each recommendation \\j\\, the function subtracts the pooled
weighted mean among patients receiving any other treatment from the
diagonal entry. With correct assignment weights and a fixed rule, the
population contrast for fully observed outcomes is

\\M\_{jj}-\frac{1}{K-1}\sum\_{a\ne j}M\_{aj}.\\

Each alternative treatment contributes the same expected total weight
within the subgroup because its probability of receipt cancels in
\\W_i\\. The sample totals need not be equal, so the function pools the
observations before taking the mean. For a comparison with a specific
alternative we can subtract the corresponding rows of `avg.outcomes`
within the column of interest.

The overall contrast pools observations by agreement with the
recommendation. Under the same conditions it estimates

\\E_b\left\\\mu\_{d(X)}(X)-\frac{1}{K-1}\sum\_{a\ne
d(X)}\mu_a(X)\right\\.\\

Thus the comparator assigns equal probability to each of the other
treatments at a given \\x\\. For a comparison with a specified treatment
rule we can use [`policy.value()`](#value) in an independent randomized
sample.

#### Restricted mean survival

For a right-censored outcome we compare the expected time free of the
event up to a common horizon \\\tau\\. In cell \\(a,j)\\ the restricted
mean is the area under the survival curve up to \\\tau\\. We estimate it
by \\\int_0^\tau\widehat S\_{aj}(t)\\dt\\, where \\\widehat S\_{aj}\\ is
the weighted Kaplan-Meier estimate of the probability of remaining event
free through time \\t\\. For pooled comparisons the package fits the
survival curve on the pooled observations. The analysis weights address
treatment assignment. We also need independent censoring in the weighted
groups being compared and sufficient follow-up through \\\tau\\.

We can specify `tau` in advance to retain the same time horizon across
comparisons. Within each cell with positive total weight we find the
longest follow-up among patients with positive weight. The default
horizon is the minimum of these times. See [Chen and Tsiatis
(2001)](https://doi.org/10.1111/j.0006-341X.2001.01030.x) for
comparisons of restricted mean lifetimes.

### Estimation of the value of a treatment rule

In an independent randomized sample,
[`policy.value()`](https://jaredhuling.org/personalized/reference/policy.value.md)
estimates the population mean \\V(d)\\ for a fixed rule or the
difference \\V(d)-V(d_0)\\ for a prespecified comparison rule \\d_0\\.
We average the contributions

\\Z_i(d)=u\_{d(X_i)}(X_i)+
\frac{I\\A_i=d(X_i)\\}{p\_{A_i}(X_i)}\\Y_i-u\_{A_i}(X_i)\\.\\

Here \\u_a(x)\\ is a prediction of the mean outcome under treatment
\\a\\ obtained independently of the evaluation outcomes. With no
predictions we set \\u_a=0\\. With known randomization probabilities the
conditional expectation of the second term is
\\\mu\_{d(x)}(x)-u\_{d(x)}(x)\\. Thus both choices yield the same
expectation and accurate predictions can reduce variance. This use of an
outcome regression in evaluation is separate from [augmentation when
fitting a score](#augmentation). See [Dudík, Langford and Li (2011,
equation 1)](https://arxiv.org/abs/1103.4601).

For a difference in values we average the paired differences
\\Z_i(d)-Z_i(d_0)\\. The [evaluation
vignette](https://jaredhuling.org/personalized/articles/treatment_rule_evaluation.html#value)
illustrates the calculation with the rule estimated above and also
describes the use of `outcome.mean` in each function.

#### Value within a subgroup

For a prespecified subgroup with indicator \\S(X)\\ the estimand is
\\E\\\mu\_{d(X)}(X)-\mu\_{d_0(X)}(X)\mid S(X)=1\\\\. With assignment
probabilities,
[`policy.value()`](https://jaredhuling.org/personalized/reference/policy.value.md)
averages the paired differences over [subgroup
members](https://jaredhuling.org/personalized/articles/treatment_rule_evaluation.html#value-subgroup).

#### Differences in treatment effects across subgroups

With
[`subgroup.compare()`](https://jaredhuling.org/personalized/reference/subgroup.compare.md)
we estimate the same treatment contrast in each subgroup. For example,
if \\\Delta_g\\ is the mean of \\Y(1)-Y(0)\\ in subgroup \\g\\, the
comparison with reference subgroup \\r\\ estimates
\\\Delta_g-\Delta_r\\. The variance estimate accounts for patients in
[both
subgroups](https://jaredhuling.org/personalized/articles/treatment_rule_evaluation.html#subgroup-compare).

#### Treatment rules with a common reference

With
[`policy.compare()`](https://jaredhuling.org/personalized/reference/policy.compare.md)
we estimate \\V(d_j)-V(d_0)\\ for each prespecified rule \\d_j\\
relative to a common rule \\d_0\\ in the same population. The default
[simultaneous
intervals](https://jaredhuling.org/personalized/articles/treatment_rule_evaluation.html#policy-compare)
use a Bonferroni adjustment for the comparisons with the reference. The
same adjustment applies to differences across subgroups in
[`subgroup.compare()`](https://jaredhuling.org/personalized/reference/subgroup.compare.md).

#### Evaluation with balancing weights

With [balancing
weights](https://jaredhuling.org/personalized/articles/treatment_rule_evaluation.html#value-balance)
we average the predicted means under the rule over the target
population. For each recommendation we add the weighted mean residual
among patients who received the recommended treatment, multiplied by the
target proportion receiving that recommendation under the rule.

#### Balance within recommendation groups

For each recommendation, `balance = TRUE` in
[`policy.value()`](https://jaredhuling.org/personalized/reference/policy.value.md)
compares the weighted covariate distribution of patients receiving that
treatment with the [target distribution among all patients with that
recommendation](https://jaredhuling.org/personalized/articles/treatment_rule_evaluation.html#policy-balance).

#### Target weights and analysis weights

In the [example with a discrete
covariate](https://jaredhuling.org/personalized/articles/balancing_weights.html#balance-example),
the target proportions differ from the observed proportions. We compute
the target weights and the analysis weights in the same function so that
both reflect the frequencies in each sample.

### Inference for fixed rules

With known assignment probabilities and fixed outcome predictions, the
estimated variance of a difference in values is the sample variance of
the paired differences divided by the evaluation sample size. With
estimated assignment probabilities or balancing weights we need
[additional
conditions](https://jaredhuling.org/personalized/articles/treatment_rule_evaluation.html#policy-inference).
For balancing weights, conditional inference pertains to the observed
target distribution of covariates. Population inference also accounts
for sampling variation in this distribution.

### Value of cross-fitted rules

When we supply the result of
[`crossfit.subgroup()`](https://jaredhuling.org/personalized/reference/crossfit.subgroup.md)
to
[`policy.value()`](https://jaredhuling.org/personalized/reference/policy.value.md),
the estimate pertains to the [rules fitted on the training
folds](https://jaredhuling.org/personalized/articles/treatment_rule_evaluation.html#value-crossfit).
The training samples overlap. The standard error calculation for a fixed
rule does not apply.

### Validation by resampling

The training sample estimates in `fit$subgroup.trt.effects` can be
optimistic. With
[`validate.subgroup()`](https://jaredhuling.org/personalized/reference/validate.subgroup.md)
we estimate effects in repeated test samples or subtract a bootstrap
estimate of optimism. See [validation by
resampling](https://jaredhuling.org/personalized/articles/treatment_rule_evaluation.html#validation)
for the treatment of weights, cutoffs and replicates with empty
subgroups.

[Return to the index](#index)
