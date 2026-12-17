test_that("balancing weights enter the loss once with equal arm totals", {
    set.seed(918)
    x <- cbind(id = 1:120, z = rnorm(120))
    a <- factor(rep(c("new", "usual"), c(40, 80)), levels = c("usual", "new"))
    y <- 3 + x[, "z"] * (a == "new") + rnorm(120)
    w <- rep(c(1, 2, 0, 3), 30)
    calls <- 0L
    balance <- function(x, trt) {
        calls <<- calls + 1L
        w[x[, "id"]]
    }
    aug <- create.augmentation.function("gaussian", nfolds.crossfit = 3,
                                        cv.glmnet.args = list(nfolds = 3))
    train <- function(w, y, ref = "usual") {
        set.seed(71)
        fit.subgroup(x, y, a, weights = w, reference.trt = ref,
                     augment.func = aug, nfolds = 3)
    }
    f <- train(balance, y)
    expect_equal(calls, 1L)
    expect_equal(f$weight.type, "balancing")
    expect_null(f$pi.x)
    expect_null(f$nuisance$propensity)
    expect_null(f$propensity.func)
    expect_equal(f$weights, 120 * w / ave(w, a, FUN = sum))
    expect_equal(f$weight.diagnostics$total, c(120, 120))
    expect_equal(f$weight.diagnostics$ess, as.numeric(tapply(w, a, function(z) sum(z)^2 / sum(z^2))))
    expect_equal(f$augmentation, rowMeans(predict(f$nuisance$outcome)))
    changed <- train(balance, y + 20 * as.numeric(a))
    expect_identical(f$weights, changed$weights)
    rescaled <- train(w * ifelse(a == "new", 9, 0.25), y)
    expect_equal(f$weights, rescaled$weights)
    expect_equal(f$benefit.scores, rescaled$benefit.scores)
    expect_equal(f$subgroup.trt.effects, rescaled$subgroup.trt.effects)
    expect_equal(f$recommended.trts, rescaled$recommended.trts)
    expect_equal(as.numeric(predict(train(w, y, "new"), x)), -as.numeric(predict(f, x)))
    expect_error(validate.subgroup(rescaled, B = 2), "function")
    expect_error(crossfit.subgroup(rescaled, nfolds = 3), "function")
})

test_that("diagnostics compare each arm with the target and every other arm", {
    x <- cbind(z = c(0, 1, 0, 1, 0, 1), constant = 7)
    a <- factor(rep(c("A", "C", "B"), each = 2), levels = c("B", "A", "C"))
    w <- c(1, 3, 0, 1, 1, 1)
    b <- c(1, 2, 1, 2, 1, 2)
    z <- covariate.balance(x, a, w, b)
    arm <- subset(z$by.treatment, variable == "z")
    pairs <- subset(z$pairwise, variable == "z")
    expect_equal(arm$treatment, levels(a))
    expect_equal(arm$target.mean, rep(2/3, 3))
    expect_equal(arm$weighted.mean, c(.5, .75, 1))
    expect_equal(arm$smd, rep((.5 - 2/3) / sd(x[, 1]), 3))
    expect_equal(arm$weighted.smd, (c(.5, .75, 1) - 2/3) / sd(x[, 1]))
    expect_equal(pairs$first, c("B", "B", "A"))
    expect_equal(pairs$second, c("A", "C", "C"))
    expect_equal(pairs$weighted.smd, c(-.25, -.5, -.25) / sd(x[, 1]))
    expect_true(all(is.na(z$by.treatment$weighted.smd[z$by.treatment$variable == "constant"])))
    part <- covariate.balance(x, a, w, b, subgroup = a != "C")
    expect_equal(part$target.mass, 2/3)
    expect_equal(part$weight.diagnostics$ess, c(2, 1.6, 0))
    expect_true(all(is.na(part$by.treatment$weighted.mean[part$by.treatment$treatment == "C"])))
    only <- covariate.balance(x, a, w, b, subgroup = x[, "z"] == 0)
    expect_true(all(is.na(only$pairwise$weighted.smd)))
    expect_equal(only$weight.diagnostics$ess[3], 0)
})

test_that("multi-arm design functions specify a target and need no propensity model", {
    set.seed(106)
    x <- cbind(z = rep(c(0, 1), 90), h = rnorm(180))
    a <- rep(1:3, 60)
    y <- x[, 2] * a + rnorm(180)
    calls <- 0
    design <- function(x, trt) {
        calls <<- calls + 1
        target <- 1 + x[, 1]
        list(weights = target / ave(target, x[, 1], trt, FUN = length), target.weights = target)
    }
    f <- fit.subgroup(x, y, a, weights = design, loss = "sq_loss_group_angle",
                      nlambda = 4, nfolds = 3)
    expect_equal(calls, 1)
    expect_equal(f$target, "specified")
    expect_equal(f$target.weights, 1 + x[, 1])
    info <- covariate.balance(f)
    expect_equal(calls, 1)
    expect_equal(info$weight.diagnostics, f$weight.diagnostics)
    expect_equal(info$by.treatment$weighted.difference[seq(1, 6, 2)], rep(0, 3), tolerance = 1e-12)
    expect_equal(f$weight.diagnostics$total, rep(nrow(x), 3))
    expect_equal(covariate.balance(f, subgroup = x[, 1] == 0)$target.mass, 1/3)
    expect_equal(dim(predict(f, x[1, , drop = FALSE])), c(1, 2))
    v <- policy.value(y, a, 2L, weights = design, newx = x)
    expect_equal(calls, 2)
    expect_equal(v$estimate, weighted.mean(y[a == 2], f$weights[a == 2]))
    cv <- crossfit.subgroup(f, nfolds = 3)
    expect_equal(calls, 5)
    expect_null(cv$propensity)
    expect_equal(dim(cv$benefit.scores), c(180L, 2L))
})

test_that("propensity designs retain the correct population for balance comparisons", {
    set.seed(4)
    x <- cbind(u = rnorm(120), z = rnorm(120))
    a <- rep(1:3, 40)
    y <- as.numeric(a) + rnorm(120)
    p <- cbind("3" = plogis(x[, 2]) * .6, "1" = .2, "2" = .8 - plogis(x[, 2]) * .6)
    fit <- fit.subgroup(x, y, a, function(x, trt) p, target = "overlap", nfolds = 3)
    h <- 1/rowSums(1/p)
    expect_equal(fit$target.weights, h)
    expect_equal(covariate.balance(fit), covariate.balance(x, a, fit$weights, h))
    set.seed(91)
    f <- fit.subgroup(x, y, a, nfolds = 3)
    set.seed(91)
    u <- fit.subgroup(x, y, a, weights = rep(1, 120), nfolds = 3)
    expect_equal(f$weights, u$weights)
    expect_equal(f$benefit.scores, u$benefit.scores)
    expect_equal(covariate.balance(f), covariate.balance(u))
})

test_that("splits rebalance the training and evaluation samples separately", {
    set.seed(728)
    x <- cbind(id = 1:120, z = rnorm(120))
    a <- rep(0:1, 60)
    y <- x[, 2] * a + rnorm(120)
    id <- rep(1:60, each = 2)
    b <- 1 + (1:120) / 120
    seen <- list()
    raw <- function(z, trt) (1 + z[, 1] / max(z[, 1]))^(trt + 1) + mean(z[, 2])^2
    design <- function(x, trt, target.weights, match.id) {
        seen[[length(seen) + 1L]] <<- list(rows = x[, 1], target = target.weights,
                                            sets = as.numeric(as.character(match.id)))
        raw(x, trt)
    }
    f <- fit.subgroup(x, y, a, weights = design, target.weights = b, match.id = id,
                      cutpoint = "median", nfolds = 3)
    expect_equal(length(seen), 1L)
    set.seed(228)
    v <- validate.subgroup(f, B = 2, train.fraction = .75)
    expect_equal(length(seen), 5L)
    for (j in c(2, 4)) {
        train <- seen[[j]]
        test <- seen[[j+1]]
        expect_equal(length(train$rows), 90)
        expect_equal(sort(c(train$rows, test$rows)), seq_len(120))
        expect_equal(intersect(train$sets, test$sets), numeric())
    }
    set.seed(84)
    boot <- validate.subgroup(f, B = 2, method = "boot")
    expect_equal(length(seen), 7L)
    for (j in 6:7) {
        expect_equal(length(seen[[j]]$rows), 120)
        expect_gt(anyDuplicated(seen[[j]]$rows), 0)
    }
    cv <- crossfit.subgroup(f, nfolds = 3)
    expect_equal(length(seen), 10L)
    for (j in 1:3) expect_equal(seen[[j+7]]$rows, which(cv$foldid != j))
    for (s in seen) {
        expect_equal(s$target, b[s$rows])
        expect_equal(s$sets, id[s$rows])
    }

    # Reproduce a validation comparison directly using the test design.
    set.seed(556)
    res <- validation_replicate(f, .75, .5, NULL, FALSE, NULL)
    idx <- seen[[11]]$rows
    test <- seen[[12]]$rows
    set.seed(556)
    sample.int(60, 45)
    train.fit <- refit_subgroup(f, idx)
    score <- predict(train.fit, x[test, , drop = FALSE])
    w <- raw(x[test, , drop = FALSE], a[test])
    w <- length(test) * w / ave(w, a[test], FUN = sum)
    direct <- subgroup.effects(score, y[test], a[test], weights = w, cutpoint = train.fit$threshold)
    expect_equal(res$effects[[1]], direct)
    old <- subgroup.effects(score, y[test], a[test], weights = f$weights[test],
                            cutpoint = train.fit$threshold)
    expect_false(isTRUE(all.equal(old$avg.outcomes, direct$avg.outcomes)))
})

test_that("balancing weights support canonical offsets and the Poisson pilot correction", {
    set.seed(919)
    x <- matrix(rnorm(360), 120)
    a <- rep(0:1, 60)
    y <- rpois(120, exp(.5 + .3*x[, 1] * a))
    w <- rep(c(1, 2, 4, 1), 30)
    aug <- create.augmentation.function("poisson", nfolds.crossfit = 3,
                                        cv.glmnet.args = list(nfolds = 3))
    f <- fit.subgroup(x, y, a, weights = w, loss = "poisson_loss_lasso",
                      reference.trt = 1, augment.func = aug, nfolds = 3)
    z <- x[1:4, ]
    b <- as.numeric(predict(f, z))
    g <- rowMeans(predict(f$nuisance$outcome, z, type = "link"))
    expect_equal(as.numeric(treatment.effects(f, z)$delta), exp(g+b) - exp(g-b))
    arm <- function(x, y, trt) cbind("0" = rep(1, nrow(x)), "1" = rep(2, nrow(x)))
    fit <- fit.subgroup(x, y, a, weights = w, loss = "poisson_loss_augmented", augment.func = arm)
    expect_equal(as.numeric(fit$linear.correction), rep(1.5 - sqrt(1.25), 120))
    expect_error(fit.subgroup(x, y, a, weights = w, loss = "poisson_loss_augmented",
                              correction = "zero", augment.func = arm), "probabilities")
})

test_that("invalid designs fail before fitting", {
    x <- matrix(1:48, 24)
    a <- rep(0:1, 12)
    y <- 1:24
    w <- rep(1, 24)
    expect_error(fit.subgroup(x, y, a, weights = a), "Zero total.*0")
    expect_error(fit.subgroup(x, y, a, weights = w, method = "a_learning"), "A-learning")
    expect_error(fit.subgroup(x, y, a, weights = w, target = "overlap"), "target.weights")
    expect_error(fit.subgroup(x, y, a, target.weights = w), "requires")
    expect_error(fit.subgroup(x, y, a, weights = w, propensity.func = function(x,trt) .4), "exactly one")
    expect_error(fit.subgroup(x, y, a, weights = create.propensity.function()), "nuisance")
    expect_error(fit.subgroup(x, y, a, weights = function(x, trt) list(w)), "weights vector")
    expect_error(fit.subgroup(x, y, a, weights = function(x, trt) list(weights = w, target.weights = w),
                              target.weights = w), "only once")
    for (bad in list(-w, matrix(w), w[-1], rep(0, 24), rep(NA_real_, 24), w * Inf)) {
        expect_error(fit.subgroup(x, y, a, weights = bad), "nonnegative")
        expect_error(fit.subgroup(x, y, a, weights = w, target.weights = bad), "nonnegative")
    }
    expect_error(covariate.balance(x, a, w, subgroup = w), "logical")
    expect_error(covariate.balance(x, a, w, target.weights = a, subgroup = a == 0), "zero target")
})

test_that("failed optimization is detected even when the solver returns finite weights", {
    x <- cbind(z = 1:30)
    a <- rep(0:1, 15)
    y <- sin(x[, 1])
    solve <- function(x, trt) {
        list(weights = rep(1, length(trt)), converged = length(trt) == 30L)
    }
    f <- fit.subgroup(x, y, a, weights = solve, nfolds = 3)
    expect_error(validate.subgroup(f, B = 2), "did not converge")
    expect_error(crossfit.subgroup(f, foldid = rep(1:3, each = 10)), "did not converge")
    failed <- function(x, trt) list(weights = rep(1, length(trt)), converged = NA)
    expect_error(fit.subgroup(x, y, a, weights = failed), "did not converge")
    expect_error(policy.value(y, a, 0, weights = failed, newx = x), "did not converge")
    expect_error(covariate.balance(x, a, failed), "did not converge")
})

test_that("only patients with positive weight determine the survival horizon", {
    a <- rep(0:1, each = 3)
    score <- c(-1, -1, 1, -1, 1, 1)
    y <- survival::Surv(c(4, 12, 1, 7, 8, 9), rep(0, 6))
    w <- c(1, 0, 0, 1, 1, 1)
    est <- subgroup.effects(score, y, a, weights = w)
    expect_equal(attr(est, "tau"), 4)
    expect_equal(est$avg.outcomes[1, 1], 4)
    expect_true(is.na(est$avg.outcomes[1, 2]))
    expect_equal(attr(subgroup.effects(score, y, a, weights = w, tau = 3), "tau"), 3)
    expect_error(subgroup.effects(score, y, a, weights = 0 * w), "Positive weight")
})
