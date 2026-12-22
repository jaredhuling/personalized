## ----options, message=FALSE---------------------------------------------------
library(personalized)
fits <- score.options(n.trts = 3, loss = "squared")
fits[c("model", "penalty", "id", "alpha")]


## ----sim_three_trt_data-------------------------------------------------------
set.seed(123)
n.obs  <- 250
n.vars <- 10
x <- matrix(rnorm(n.obs * n.vars, sd = 3), n.obs, n.vars)

# Treatment assignment under a multinomial logistic model
xbetat_1 <- 0.1 + 0.5 * x[,1]  - 0.25 * x[,5]
xbetat_2 <- 0.1 - 0.5 * x[,9] + 0.25 * x[,5]
trt.1.prob <- exp(xbetat_1) / (1 + exp(xbetat_1) + exp(xbetat_2))
trt.2.prob <- exp(xbetat_2) / (1 + exp(xbetat_1) + exp(xbetat_2))
trt.3.prob <- 1 - (trt.1.prob + trt.2.prob)

prob.mat <- cbind(trt.1.prob, trt.2.prob, trt.3.prob)
trt.mat <- apply(prob.mat, 1, function(rr) rmultinom(1, 1, prob = rr))
trt.num <- apply(trt.mat, 2, function(rr) which(rr == 1))
trt <- as.factor(paste0("Trt_", trt.num))

# simulate response

# conditional mean under treatment 1 minus the average across treatments
delta1 <- 2 * (0.5 + x[,2] - 2 * x[,3]  )
# conditional mean under treatment 2 minus the average across treatments
delta2 <- (0.5 + x[,6] - 2 * x[,5] )

# main covariate effects with nonlinearities
xbeta <- x[,1] + x[,9] - 2 * x[,4]^2 + x[,4] +
    0.5 * x[,5] ^ 2 + 2 * x[,2] - 3 * x[,5]

# create entire functional form of E(Y|T,X)
xbeta <- xbeta +
    delta1 * ((trt.num == 1) - (trt.num == 3) ) +
    delta2 * ((trt.num == 2) - (trt.num == 3) )

# Observed outcomes
y <- xbeta + rnorm(n.obs, sd = 2)



## ----display_mult_trt_vector--------------------------------------------------
trt[1:5]
table(trt)


## ----probabilities------------------------------------------------------------
ps <- create.propensity.function(nfolds.crossfit = 3,
                                  cv.glmnet.args = list(nfolds = 3))
assignment <- fit.nuisance(ps, x, trt)
p <- predict(assignment)
observed <- p[cbind(seq_len(nrow(p)), match(trt, colnames(p)))]
head(round(cbind(p, observed), 3))


## ----check_overlap_multitreat, fig.cap = "Propensity score overlap plot for multi-category treatment data."----
check.overlap(x = x, trt = trt, ps)


## ----fit_multi_trt_model------------------------------------------------------
set.seed(123)
subgrp.multi <- fit.subgroup(x = x, y = y,
    trt = trt, propensity.func = ps,
    reference.trt = "Trt_3",
    loss = "squared", model = "linear", penalty = "lasso",
    nfolds = 3)

pred <- predict(subgrp.multi, x)
head(round(cbind(pred, truth.1 = 2*delta1 + delta2,
                 truth.2 = delta1 + 2*delta2), 2))
table(received = trt, recommended = predict(subgrp.multi, x, type = "trt.group"))


## ----plot_multi_trt_model, warning=FALSE, message=FALSE, fig.width=5, fig.cap = "Individual outcome observations by treatment group and subgroup."----
pl <- plot(subgrp.multi)
pl + theme(axis.text.x = element_text(angle = 90, hjust = 1))


## ----validate_multi_trt_model, eval = TRUE------------------------------------
set.seed(123)
validation.multi <- validate.subgroup(subgrp.multi,
    B = 4,
    method = "training_test_replication",
    train.fraction = 0.5)

print(validation.multi, digits = 2, sample.pct = TRUE)


## ----plotcomparemultivalidated, warning=FALSE, message=FALSE, eval = TRUE, fig.width=5, fig.cap = "Validation results for multi-category treatment data."----
plv <- plot(validation.multi)
plv + theme(axis.text.x = element_text(angle = 90, hjust = 1))


## ----angle-learning-----------------------------------------------------------
set.seed(832)
angle <- fit.subgroup(x, y, trt, propensity.func = ps, loss = "sq_loss_angle",
                      nfolds = 3, target = "overlap")
angle$weight.diagnostics
head(predict(angle, x, type = "trt.group"))
head(treatment.effects(angle)$delta)


## ----rd-angle-----------------------------------------------------------------
g <- create.augmentation.function("gaussian", nfolds.crossfit = 3,
                                    cv.glmnet.args = list(nfolds = 3))
rd <- fit.subgroup(x, y, trt, propensity.func = ps, augment.func = g,
                   loss = "sq_loss_rd_angle", nfolds = 3, target = "overlap")
head(treatment.effects(rd)$delta)


## ----logistic-augmentation----------------------------------------------------
set.seed(812)
event <- as.integer(y > 0)
prob <- create.augmentation.function("binomial", scale = "arm.means",
                                      nfolds.crossfit = 3,
                                      cv.glmnet.args = list(nfolds = 3))
binary <- fit.subgroup(x, event, trt, propensity.func = ps,
                       loss = "logistic_loss_angle", augment.func = prob,
                       lambda = 1, target = "overlap")
head(treatment.effects(binary)$delta)


## ----group-angle--------------------------------------------------------------
set.seed(466)
group.fit <- fit.subgroup(x, y, trt, propensity.func = ps, augment.func = g,
                          loss = "squared", model = "angle",
                          penalty = "group_lasso", target = "overlap",
                          standardize = TRUE, nfolds = 3)
group.fit$model$lambda.min
beta <- group.fit$arm.coefficients[-1, , drop = FALSE]
beta[rowSums(abs(beta)) > 0, , drop = FALSE]


## ----nonlinear-group----------------------------------------------------------
set.seed(261)
rule <- fit.subgroup(x, event, trt, propensity.func = ps, target = "overlap",
                     loss = "logistic", penalty = "group_lasso", augment.func = prob,
                     score.formula = ~ V2 * V3 + splines::ns(V4, df = 3) + V5 + V6,
                     standardize = TRUE, nfolds = 3, nlambda = 10)
rule$model$lambda.min
table(rule$model$groups)
head(treatment.effects(rule, newx = x)$delta)


## ----penalties-by-term-fit----------------------------------------------------
terms <- unique(rule$model$groups)
factors <- setNames(rep(1, length(terms)), terms)
factors[c("V2", "V3")] <- 0
set.seed(261)
net <- fit.subgroup(x, event, trt, propensity.func = ps, target = "overlap",
                    loss = "logistic", model = "angle", penalty = "group_net",
                    alpha = 0.5, augment.func = prob, penalty.factor = factors,
                    score.formula = ~ V2 * V3 + splines::ns(V4, df = 3) + V5 + V6,
                    standardize = "group", nfolds = 3, nlambda = 10)
net$model$penalty.factor
net$arm.coefficients


## ----additive-data------------------------------------------------------------
set.seed(281)
n <- 360
u <- runif(n, -2, 2)
b <- rbinom(n, 1, 0.5)
covariates <- cbind(marker = u, prior = b)
a <- sample(rep(1:3, each = n / 3))
outcome <- 2 + u + (a == 2) * (1.5 - u^2) +
    (a == 3) * (0.9 * u + b - 0.5) + rnorm(n, sd = 0.6)
design <- create.propensity.function(probabilities = c("1" = 1/3, "2" = 1/3, "3" = 1/3))


## ----additive-fit-------------------------------------------------------------
additive <- fit.subgroup(covariates, outcome, a, propensity.func = design,
                         loss = "squared", model = "gam", k = 7,
                         select = "all", augment.func = TRUE)
patients <- cbind(marker = c(-2, 0, 2), prior = 0)
round(predict(additive, patients), 2)
predict(additive, patients, type = "trt.group")


## ----additive-contributions---------------------------------------------------
patient <- cbind(marker = 1, prior = 1)
parts <- predict(additive, patient, type = "terms")[1, , ]
round(rbind(parts, Total = colSums(parts)), 2)


## ----additive-curves, fig.height=4.2, fig.width=7.2, dpi=144, fig.alt="Estimated and true treatment differences by marker value and prior treatment. The preferred treatment changes from 1 to 2 to 3 as the marker increases."----
grid <- expand.grid(marker = seq(-2, 2, length.out = 121), prior = 0:1)
est <- predict(additive, as.matrix(grid))
curves <- rbind(
    data.frame(grid, comparison = "2 vs. 1", estimate = est[, 1],
               truth = 1.5 - grid$marker^2),
    data.frame(grid, comparison = "3 vs. 1", estimate = est[, 2],
               truth = 0.9 * grid$marker + grid$prior - 0.5)
)
curves$prior <- factor(curves$prior, labels = c("No prior treatment", "Prior treatment"))
ggplot(curves, aes(marker, colour = comparison)) +
    geom_hline(yintercept = 0, colour = "grey35") +
    geom_line(aes(y = truth, linetype = "True"), linewidth = 0.7) +
    geom_line(aes(y = estimate, linetype = "Estimated"), linewidth = 0.9) +
    facet_wrap(~ prior) +
    scale_colour_manual(values = c("#1065B3", "#C44A1B")) +
    scale_linetype_manual(values = c(Estimated = "solid", True = "dashed")) +
    labs(x = "Baseline marker", y = "Conditional mean difference",
         colour = NULL, linetype = NULL) +
    theme_minimal(base_size = 11) +
    theme(legend.position = "bottom", panel.grid.minor = element_blank())
