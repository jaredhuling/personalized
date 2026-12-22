## ----options, message=FALSE---------------------------------------------------
library(personalized)
trees <- score.options(n.trts = 2, model = "xgboost")
trees[c("loss", "id", "correction")]


## ----data---------------------------------------------------------------------
trial <- function(n) {
    x <- cbind(first = rnorm(n), second = rnorm(n))
    a <- rbinom(n, 1, 0.5)
    delta <- 0.5 + 2*x[, 1]*x[, 2]
    y <- 3 + rowSums(x) + (a - 0.5)*delta + rnorm(n)
    list(x = x, y = y, a = a, delta = delta)
}
set.seed(431)
train <- trial(1200)
test <- trial(2000)
assignment <- create.propensity.function(probabilities = 0.5)
outcome <- create.augmentation.function("gaussian", nfolds.crossfit = 3,
                                         cv.glmnet.args = list(nfolds = 3))


## ----linear-------------------------------------------------------------------
linear <- fit.subgroup(train$x, train$y, train$a, propensity.func = assignment,
                       augment.func = outcome, loss = "squared",
                       model = "linear", penalty = "lasso", nfolds = 3)


## ----boosted------------------------------------------------------------------
params <- list(max_depth = 3, eta = 0.05, nthread = 1)
boosted <- fit.subgroup(train$x, train$y, train$a, propensity.func = assignment,
                        augment.func = outcome, loss = "squared",
                        model = "xgboost", params = params, nfold = 3,
                        nrounds = 200, early_stopping_rounds = 15, verbose = 0)
boosted$best.iter


## ----contrasts, fig.alt="The true treatment effect decreases with the first marker when the second equals minus one and increases when the second equals one."----
grid <- expand.grid(first = seq(-1.8, 1.8, length.out = 101), second = c(-1, 1))
contrast <- function(fit) treatment.effects(fit, newx = as.matrix(grid))$delta
curves <- rbind(data.frame(grid, model = "Linear", effect = contrast(linear)),
                data.frame(grid, model = "Boosted trees", effect = contrast(boosted)))
ggplot(curves, aes(first, effect)) +
    geom_hline(yintercept = 0, colour = "grey70") +
    geom_line(aes(colour = model), linewidth = 0.9) +
    geom_line(data = grid, aes(y = 0.5 + 2*first*second), linetype = 2) +
    facet_wrap(~ second, labeller = label_both) +
    scale_colour_manual(values = c("Boosted trees" = "#0072B2", Linear = "#C54D00")) +
    labs(x = "First marker", y = "Mean difference", colour = NULL) +
    theme_bw() + theme(legend.position = "bottom")


## ----error--------------------------------------------------------------------
performance <- function(fit) {
    difference <- treatment.effects(fit, newx = test$x)$delta
    rule <- predict(fit, test$x, type = "trt.group")
    wrong <- rule != as.integer(test$delta > 0)
    c(rmse = sqrt(mean((difference - test$delta)^2)),
      error = mean(wrong), loss = mean(abs(test$delta)*wrong))
}
round(rbind(linear = performance(linear), trees = performance(boosted)), 3)


## ----comparison---------------------------------------------------------------
reg <- fit.nuisance(outcome, train$x, train$a, train$y)
rules <- list(treat.all = 1, linear = linear, trees = boosted)
comparison <- policy.compare(test$y, test$a, rules, reference = "treat.all",
                             newx = test$x, pi.x = 0.5, outcome.mean = reg)
comparison$comparisons


## ----logistic-trees-----------------------------------------------------------
set.seed(413)
event <- as.integer(train$y > 3)
binary <- fit.subgroup(train$x, event, train$a, propensity.func = assignment,
                       loss = "logistic", model = "xgboost", augment.func = TRUE,
                       params = params, nfold = 3, nrounds = 50,
                       early_stopping_rounds = 5, verbose = 0)
head(treatment.effects(binary, newx = test$x)$delta)


## ----count-trees--------------------------------------------------------------
log.mean <- 0.25 + (2*train$a - 1)*tanh(train$x[, 1]*train$x[, 2])
count <- rpois(length(log.mean), exp(log.mean))
poisson <- fit.subgroup(train$x, count, train$a, propensity.func = assignment,
                        loss = "poisson", model = "xgboost", augment.func = TRUE,
                        params = params, nfold = 3, nrounds = 50,
                        early_stopping_rounds = 5, verbose = 0)
head(treatment.effects(poisson, newx = test$x)$delta)
