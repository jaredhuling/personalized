## ----trial--------------------------------------------------------------------
library(personalized)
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
                                method = "weighting", loss = "squared",
                                model = "linear", penalty = "lasso"))

set.seed(74)
test <- trial(3000)
score <- predict(fit, test$x)
rule <- predict(fit, test$x, type = "trt.group")
table(x = test$x[, 1], recommended = rule)


## ----subgroup-example---------------------------------------------------------
eff <- subgroup.effects(score, test$y, test$a, pi.x = 0.5,
                        cutpoint = fit$threshold)
round(eff$avg.outcomes, 2)
round(unname(eff$subgroup.effects), 2)
round(eff$overall.subgroup.effect, 2)


## ----independent-evaluation---------------------------------------------------
value <- policy.value(test$y, test$a, rule, pi.x = 0.5)
gain <- policy.value(test$y, test$a, rule, pi.x = 0.5, comparator = 0)
round(c(value = value$estimate, gain = gain$estimate), 2)
round(gain$conf.int, 2)


## ----subgroup-value-----------------------------------------------------------
set.seed(318)
outcome.model <- create.augmentation.function("gaussian", nfolds.crossfit = 3,
                                                cv.glmnet.args = list(nfolds = 3))
reg <- fit.nuisance(outcome.model, train$x, train$a, train$y)
subgroup.gain <- policy.value(test$y, test$a, rule = fit, newx = test$x,
                              pi.x = 0.5, outcome.mean = reg, comparator = 0,
                              subgroup = test$x[, 1] >= 0)
round(c(subgroup.gain$values, difference = subgroup.gain$estimate), 2)
round(subgroup.gain$conf.int, 2)
subgroup.gain$n


## ----subgroup-differences-----------------------------------------------------
groups <- list(lower = test$x[, 1] <= 0, upper = test$x[, 1] >= 0,
               overall = rep(TRUE, nrow(test$x)))
result <- subgroup.compare(test$y, test$a, groups, treatment = 1, comparator = 0,
                           reference = "lower", pi.x = 0.5,
                           outcome.mean = reg, newx = test$x)
result$effects
result$overlap
result$comparisons


## ----comparison-reference-----------------------------------------------------
rules <- list(control = 0, fitted = fit, treat.all = 1)
gains <- policy.compare(test$y, test$a, rules, reference = "control",
                        pi.x = 0.5, outcome.mean = reg, newx = test$x)
gains$comparisons
gains$vcov


## ----balancing-value----------------------------------------------------------
set.seed(591)
x.obs <- cbind(x = sample(-1:1, 1500, replace = TRUE, prob = c(.5, .3, .2)))
z <- x.obs[, 1]
a.obs <- rbinom(length(z), 1, 0.5 + 0.2 * z)
y.obs <- 5 - z + a.obs * (1 + 2*z) + rnorm(length(z))

balance <- function(x, trt) {
    1 / ave(rep(1, nrow(x)), x[, 1], trt, FUN = sum)
}
target <- 1 / ave(rep(1, length(z)), z, FUN = sum)
set.seed(595)
balanced <- policy.value(y.obs, a.obs, rule = fit, newx = x.obs,
                         weights = balance, target.weights = target,
                         outcome.mean = outcome.model, comparator = 0)
round(c(balanced$values, difference = balanced$estimate), 2)
balanced$diagnostics


## ----policy-balance-----------------------------------------------------------
if (requireNamespace("cobalt", quietly = TRUE)) {
    comparison <- policy.value(y.obs, a.obs, rule = fit, newx = x.obs,
                               weights = balance, target.weights = target,
                               comparator = 0, outcome.mean = NULL,
                               balance = list(stats = c("m", "ks")))
    tab <- comparison$balance$rule[["1"]]
    tab$Balance
}


## ----policy-observational-----------------------------------------------------
set.seed(594)
assignment <- create.propensity.function(nfolds.crossfit = 3,
                                         cv.glmnet.args = list(nfolds = 3))
obs.gain <- policy.value(y.obs, a.obs, rule = fit, newx = x.obs,
                         pi.x = assignment, outcome.mean = outcome.model,
                         comparator = 0, inference = "population")
round(c(gain = obs.gain$estimate, obs.gain$conf.int), 3)


## ----policy-conditional-------------------------------------------------------
set.seed(595)
equal.gain <- policy.value(y.obs, a.obs, rule = fit, newx = x.obs,
                           weights = balance, target.weights = target,
                           outcome.mean = outcome.model, comparator = 0,
                           inference = "conditional")
round(c(gain = equal.gain$estimate, equal.gain$conf.int), 3)


## ----equal-gain-check, include=FALSE------------------------------------------
stopifnot(isTRUE(all.equal(equal.gain$estimate, balanced$estimate)))


## ----policy-population--------------------------------------------------------
study.weights <- function(x, trt) {
    n.x <- ave(rep(1, nrow(x)), x[, 1], FUN = sum)
    n.x * balance(x, trt)
}
set.seed(595)
study.gain <- policy.value(y.obs, a.obs, rule = fit, newx = x.obs,
                           weights = study.weights, outcome.mean = outcome.model,
                           comparator = 0, inference = "population")
round(c(gain = study.gain$estimate, study.gain$conf.int), 3)
round(study.gain$variance.components, 5)


## ----crossfit-value-----------------------------------------------------------
set.seed(592)
cv.rule <- crossfit.subgroup(fit, nfolds = 3)
cv.gain <- policy.value(train$y, train$a, cv.rule, pi.x = 0.5,
                        outcome.mean = outcome.model, comparator = 0,
                        newx = train$x)
round(cv.gain$estimate, 2)
cv.gain$interval.unavailable


## ----validation---------------------------------------------------------------
set.seed(315)
split.fit <- validate.subgroup(fit, method = "training_test_replication",
                               train.fraction = 0.75, B = 10)
boot.fit <- validate.subgroup(fit, method = "boot_bias_correction", B = 10)
split.fit$valid.replicates
boot.fit$valid.replicates
