## ----trial--------------------------------------------------------------------
library(personalized)

trial <- function(n) {
    x <- cbind(marker = rnorm(n), severity = rnorm(n))
    a <- rbinom(n, 1, 0.5)
    y <- 5 + 3*x[, "severity"] + (2*a - 1)*x[, "marker"] + rnorm(n)
    list(x = x, y = y, a = a)
}

set.seed(251)
train <- trial(800)
test <- trial(2000)


## ----options------------------------------------------------------------------
options.sq <- score.options(trt = train$a, loss = "squared")
options.sq[c("model", "penalty", "screen", "id", "alpha")]


## ----fit----------------------------------------------------------------------
assignment <- create.propensity.function(probabilities = 0.5)
outcome <- create.augmentation.function("gaussian", nfolds.crossfit = 4,
                                         cv.glmnet.args = list(nfolds = 3))
fit <- fit.subgroup(train$x, train$y, train$a,
                    propensity.func = assignment, augment.func = outcome,
                    method = "weighting", loss = "squared",
                    model = "linear", penalty = "lasso", nfolds = 5)


## ----profiles-----------------------------------------------------------------
newx <- cbind(marker = c(-1, 0, 1), severity = 0)
pred <- data.frame(newx,
                   score = predict(fit, newx),
                   difference = treatment.effects(fit, newx = newx)$delta,
                   recommended = predict(fit, newx, type = "trt.group"))
round(pred, 2)


## ----threshold----------------------------------------------------------------
predict(fit, newx, type = "trt.group", cutpoint = 0.5)


## ----subgroup-----------------------------------------------------------------
score <- predict(fit, test$x)
rule <- predict(fit, test$x, type = "trt.group")
table(received = test$a, recommended = rule)
eff <- subgroup.effects(score, test$y, test$a, pi.x = 0.5,
                        cutpoint = fit$threshold)
round(eff$avg.outcomes, 2)
round(eff$subgroup.effects, 2)


## ----value--------------------------------------------------------------------
gain <- policy.value(test$y, test$a, rule = fit, newx = test$x,
                     pi.x = 0.5, comparator = 0)
round(gain$values, 2)
round(c(gain = gain$estimate, gain$conf.int), 2)


## ----validation, fig.alt="Mean outcomes by treatment received and recommended in the training sample and over repeated test samples."----
set.seed(252)
validation <- validate.subgroup(fit, method = "training_test_replication",
                                train.fraction = 0.75, B = 10)
plotCompare(fit, validation, type = "interaction")


## ----additive-----------------------------------------------------------------
gam.fit <- fit.subgroup(train$x, train$y, train$a,
                        propensity.func = assignment, augment.func = outcome,
                        loss = "squared", model = "gam", select = TRUE)
parts <- predict(gam.fit, newx, type = "terms")
round(cbind(parts, score = rowSums(parts)), 3)


## ----survival-----------------------------------------------------------------
set.seed(253)
rate <- exp(-(2*train$a - 1)*train$x[, "marker"]/2)
event <- rexp(nrow(train$x), rate)
censor <- rexp(length(event), 0.25)
y.time <- survival::Surv(pmin(event, censor), event <= censor)
cox.fit <- fit.subgroup(train$x, y.time, train$a, propensity.func = assignment,
                        loss = "cox_loss_lasso", tau = 2, nfolds = 5)
round(cox.fit$subgroup.trt.effects$avg.outcomes, 2)
