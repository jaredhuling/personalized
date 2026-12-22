test_that("entropy balancing recognizes the convergence codes of WeightIt 1 and 2", {
    # Version 1 stores the optim() result directly, version 2 within opt.out.
    first <- list(par = 0, convergence = 0L)
    second <- list(Z = 0, w = 1, opt.out = first)
    expect_true(ebal_converged(list(first, first), 2L))
    expect_true(ebal_converged(list(second, second), 2L))
    expect_false(ebal_converged(list(first), 2L))
    first$convergence <- second$opt.out$convergence <- 1L
    expect_false(ebal_converged(list(first, first), 2L))
    expect_false(ebal_converged(list(second, second), 2L))
    expect_false(ebal_converged(list(list(w = 1), list(w = 1)), 2L))
})

test_that("copies of a patient in a bootstrap sample share a tuning fold", {
    set.seed(311)
    n <- 60
    x <- matrix(rnorm(n * 4), n)
    a <- rep(0:1, n / 2)
    y <- x[, 1] + a * x[, 2] + rnorm(n)
    idx <- sample.int(n, replace = TRUE)
    split_copies <- function(id) any(tapply(id, idx, function(z) length(unique(z))) > 1L)
    half <- function(x, trt) 0.5
    # Every fitting function receives the identifier used to form the folds.
    record <- function(x, y, weights, match.id, ...)
        list(model = match.id, predict = function(x) x[, 1])
    fit <- fit.subgroup(x, y, a, propensity.func = half, fit.custom.loss = record)
    expect_null(fit$model)
    expect_identical(refit_subgroup(fit, idx)$model, factor(idx))
    expect_null(refit_subgroup(fit, 1:40)$model)

    means <- function(x, y, trt) cbind("0" = rep(.4, nrow(x)), "1" = .6)
    logistic <- function(...) fit.subgroup(x, as.numeric(y > 0), a, propensity.func = half,
        loss = "logistic_loss_lasso", augment.func = means, nlambda = 3, ...)
    expect_false(split_copies(refit_subgroup(logistic(nfolds = 5), idx)$model$foldid))

    # A prespecified partition already keeps the copies together.
    id <- rep(1:5, length.out = n)
    fit <- logistic(foldid = id)
    expect_warning(refit <- refit_subgroup(fit, idx), NA)
    expect_equal(refit$model$foldid, as.integer(factor(id[idx])))
})

test_that("propensity scores minimize the validation deviance", {
    set.seed(82)
    n <- 150
    x <- matrix(rnorm(n * 5), n)
    id <- rep(1:5, length.out = n)
    a <- rbinom(n, 1, plogis(x[, 1]))
    learner <- create.propensity.function(crossfit = FALSE, cv.glmnet.args = list(foldid = id))
    direct <- cv.glmnet(x, factor(a), family = "binomial", foldid = id)
    expect_equal(learner(x, a), as.numeric(predict(direct, x, s = "lambda.min", type = "response")))
    b <- rep(1:3, length.out = n)
    direct <- cv.glmnet(x, factor(b), family = "multinomial", foldid = id)
    expect_equal(unname(learner(x, b)), unname(predict(direct, x, s = "lambda.min", type = "response")[, , 1]))
})

test_that("evaluation on the training patients gives a warning", {
    set.seed(91)
    n <- 80
    x <- matrix(rnorm(n * 3), n)
    a <- rep(0:1, n / 2)
    y <- x[, 1] + a * x[, 2] + rnorm(n)
    fit <- fit.subgroup(x, y, a, propensity.func = function(x, trt) .5, loss = "sq_loss_lasso", nfolds = 3)
    expect_warning(value <- policy.value(y, a, fit, pi.x = .5, newx = x), "training")
    expect_true(is.finite(value$estimate))
    expect_warning(policy.value(y, a, 1, comparator = fit, pi.x = .5, newx = as.data.frame(x)), "training")
    expect_warning(policy.compare(y, a, list(fit = fit, none = 0), pi.x = .5, newx = x), "training")
    expect_warning(policy.value(y, a, fit, pi.x = .5, newx = x + 1), NA)
    expect_warning(policy.value(y, a, 1, pi.x = .5, newx = x), NA)
    expect_warning(policy.value(y, a, crossfit.subgroup(fit, 3), pi.x = .5, newx = x), NA)
})

test_that("Cox fits specify the method for tied event times", {
    skip_if_not("cox.ties" %in% names(formals(glmnet)))
    set.seed(44)
    n <- 90
    x <- matrix(rnorm(n * 3), n)
    a <- rep(0:1, n / 2)
    y <- Surv(ceiling(rexp(n) * 5), rep(c(1, 1, 0), n / 3))
    aug <- create.augmentation.function("cox", crossfit = FALSE, cv.glmnet.args = list(nfolds = 3))
    expect_silent(fit <- fit.subgroup(x, y, a, propensity.func = function(x, trt) .5,
                                      augment.func = aug, loss = "cox_loss_lasso", nfolds = 3))
    id <- rep(1:3, length.out = n)
    one <- function(...) fit.subgroup(x, y, a, propensity.func = function(x, trt) .5,
                                      loss = "cox_loss_lasso", foldid = id, lambda = c(.1, .01), ...)$benefit.scores
    expect_equal(one(), one(cox.ties = "breslow"))
    expect_false(isTRUE(all.equal(one(), one(cox.ties = "efron"))))
})

test_that("the selection plot is drawn without converting a ggplot", {
    set.seed(12)
    n <- 100
    x <- matrix(rnorm(n * 4), n, dimnames = list(NULL, paste0("x", 1:4)))
    a <- rep(0:1, n / 2)
    y <- x[, 1] + 2 * a * (x[, 2] - x[, 3]) + rnorm(n)
    fit <- fit.subgroup(x, y, a, propensity.func = function(x, trt) .5, loss = "sq_loss_lasso", nfolds = 3)
    v <- validate.subgroup(fit, B = 4)
    b <- plotly::plotly_build(plot(v, type = "stability"))$x
    cf <- v$boot.results$coefficients[c("x2", "x3"), ]
    bars <- Filter(function(z) z$type == "bar" && !is.null(z$base), b$data)
    label <- unlist(lapply(bars, `[[`, "hovertext"))
    low <- unlist(lapply(bars, `[[`, "base"))
    size <- unlist(lapply(bars, `[[`, "y"))
    for (nm in rownames(cf)) {
        i <- grep(paste0("Variable: ", nm, "<"), label, fixed = TRUE)
        expect_length(i, 1L)
        z <- cf[nm, cf[nm, ] != 0]
        expect_equal(c(low[i], low[i] + size[i]), range(z), ignore_attr = TRUE)
    }
})

test_that("prediction accepts fitted objects constructed by other packages", {
    # The personalized2part package supplies its own loss and no weights.
    set.seed(63)
    n <- 60
    x <- matrix(rnorm(n * 2), n)
    a <- rep(0:1, n / 2)
    y <- rexp(n)
    fit <- list(predict = function(x) exp(x[, 1]), var.names = c("V1", "V2"), n.trts = 2L,
                comparison.trts = 1, reference.trt = 0, trts = 0:1, trt.received = a,
                pi.x = rep(.5, n), y = y, larger.outcome.better = TRUE, cutpoint = 1,
                loss = "2part", family = "2part")
    rec <- personalized:::predict.subgroup_fitted(fit, newx = x, type = "trt.group", cutpoint = 1)
    expect_equal(as.numeric(rec), as.numeric(x[, 1] > 0))
    scores <- structure(fit$predict(x), comparison.trts = 1, reference.trt = 0, trts = 0:1)
    effects <- subgroup.effects(scores, y, a, fit$pi.x, 1, TRUE, reference.trt = 0)
    expect_equal(effects$avg.outcomes[2, 2], mean(y[a == 1 & x[, 1] > 0]))

    # Fits from earlier versions of this package still require refitting.
    for (loss in c("sq_loss_lasso", "logistic_loss_lasso_gam", "custom")) {
        fit$loss <- loss
        expect_error(personalized:::predict.subgroup_fitted(fit, newx = x), "refit")
    }
})
