test_that("probability columns, reference changes and overlap weights are consistent", {
    trt <- factor(c("z", "a", "z", "a"), levels = c("z", "a"))
    p <- c(.2, .3, .4, .6)
    P <- cbind(a = p, z = 1 - p)
    expect_equal(treatment.weights(trt, P)$weights, 1 / c(.8, .3, .6, .6))
    w <- treatment.weights(trt, P, "overlap")
    expect_equal(w$weights, c(.2, .7, .4, .4))
    expect_equal(w$diagnostics$ess[1], .6^2 / (.2^2 + .4^2))
    expect_equal(create.design.matrix.binary.trt(matrix(1, 4), p, trt, "a_learning", "a")[, 1],
                 as.numeric(trt == "z") - (1 - p))
    expect_error(treatment.weights(trt, p[-1]))
    expect_error(treatment.weights(trt, c(.4, .6, NA, .3)))
    expect_error(treatment.weights(trt, cbind(a = p, x = 1 - p)))
    expect_error(treatment.weights(trt, P / 2))
    expect_error(treatment.weights(1:3, .3, "overlap"))
    p3 <- rbind(c(.2, .2, .6), c(.3, .5, .2), c(.1, .7, .2))
    expect_equal(treatment.weights(1:3, p3, "overlap")$weights, 1 / (diag(p3) * rowSums(1 / p3)))
    plot <- check.overlap(matrix(1, 4), trt, function(x, trt) P)
    expect_equal(as.character(plot$data$Treatment_Received), paste(rep(trt, each = 2), "Group"))
    expect_equal(plot$data$prop.score, as.vector(t(P[, c("z", "a")])))
    tab <- subgroup.effects(c(1, -1, -1, 1), 1:4, trt, p, reference.trt = "a")
    expect_equal(unname(tab$sample.sizes), matrix(1, 2, 2))
    expect_equal(unname(tab$avg.outcomes), matrix(c(1, 4, 3, 2), 2))
})

test_that("canonical effects include the common link offset for each arm", {
    b <- c(-1, .7, 2)
    g <- c(-2, .5, 1)
    p <- c(.3, .5, .8)
    for (loss in c("logistic_loss_lasso", "poisson_loss_xgboost")) {
        h <- if (startsWith(loss, "logistic")) plogis else exp
        expect_equal(treat.effects(b, loss, offset = g)$delta, h(g + b) - h(g - b))
        expect_equal(treat.effects(b, loss, "a_learning", p, offset = g)$delta,
                     h(g + (1 - p) * b) - h(g - p * b))
        f <- cbind(b, -2 * b)
        expect_equal(treat.effects(f - b, loss, offset = g)$delta, h(g + f) - h(g + b))
    }
    expect_equal(treat.effects(c(-1000, 1000), "logistic_loss_gam")$delta, c(-1, 1))
    expect_equal(treat.effects(b, "sq_loss_lasso")$delta, 2 * b)
    expect_equal(treat.effects(b, "sq_loss_lasso", "a_learning")$delta, b)
})

test_that("each fitted multi-arm score compares with the constrained arm", {
    set.seed(45)
    x <- matrix(rnorm(240), 120, 2)
    a <- rep(1:3, 40)
    y <- c(1, -3, 2)[a]
    for (loss in c("sq_loss_lasso", "sq_loss_angle")) {
        fit <- fit.subgroup(x, y, a, loss = loss, reference.trt = 3, nfolds = 3)
        expect_true(all(fit$recommended.trts == 3))
        expect_equal(dim(predict(fit, x[1, , drop = FALSE])), c(1L, 2L))
        expect_equal(as.numeric(predict(fit, x[1, , drop = FALSE], "trt.group")), 3)
        expect_equal(as.numeric(treatment.effects(fit)$delta), as.numeric(fit$benefit.scores))
        expect_equal(as.numeric(colMeans(fit$benefit.scores)), c(-1, -5), tolerance = .05)
        expect_equal(unname(fit$subgroup.trt.effects$sample.sizes[, 3]), rep(40, 3))
    }
    V <- simplex_vertices(4)
    expect_equal(unname(tcrossprod(V)), (4 * diag(4) - 1) / 3)
    expect_equal(colSums(V), rep(0, 3), tolerance = 1e-12)
    expect_equal(recommend_treatment(matrix(c(2, -3, 1), 1), 1:3, 1, FALSE, 0), 2)
})

test_that("nuisance fits use every arm and exclude each held-out outcome", {
    set.seed(661)
    x <- matrix(rnorm(450), 150)
    a <- factor(rep(c("z", "m", "a"), 50), levels = c("z", "m", "a"))
    y <- rpois(150, c(1, 3, 10)[as.integer(a)])
    args <- list(nfolds = 3)
    for (cross in c(TRUE, FALSE)) {
        aug <- create.augmentation.function("poisson", cross, 3, args)
        g <- aug(x, y, a)
        expect_true(all(is.finite(g)))
        expect_equal(mean(g), mean(log(c(1, 3, 10))), tolerance = .25)
        prop <- create.propensity.function(cross, 3, args)(x, a)
        expect_equal(colnames(prop), levels(a))
        expect_equal(rowSums(prop), rep(1, 150))
    }
    aug <- create.augmentation.function("binomial", TRUE, 3, args)
    y <- as.numeric(y > 2)
    set.seed(102)
    test <- nuisance_folds(nrow(x), TRUE, 3)[[1]]
    set.seed(102)
    before <- aug(x, y, a)
    y[test] <- 1 - y[test]
    set.seed(102)
    after <- aug(x, y, a)
    expect_equal(before[test], after[test])
    expect_error(fit.subgroup(x, y, a, augment.func = aug), "response")
})

test_that("held-out policy scores retain covariance and treatment names", {
    a <- rep(1:3, 3)
    y <- c(1, 3, 2, 5, 6, 1, 4, 7, 8)
    P <- matrix(1/3, 9, 3, dimnames = list(NULL, c("2", "3", "1")))
    m <- P * 0
    m[, "1"] <- 3
    m[, "2"] <- 5
    d <- policy.value(y, a, 2, P, m, comparator = 1)
    score <- 2 + 3 * ((a == 2) * (y - 5) - (a == 1) * (y - 3))
    expect_equal(d$scores, score)
    expect_equal(d$estimate, mean(score))
    expect_equal(d$std.error, sd(score) / 3)
    expect_equal(unname(d$conf.int), mean(score) + c(-1, 1) * qnorm(.975) * sd(score) / 3)
    expect_error(policy.value(y, a, 4, P))
    expect_error(policy.value(y, a, a %% 3 + 1L, P))
    expect_true(is.na(policy.value(y, a, 1, P, comparator = 1)$std.error))
})

test_that("survival summaries use a common restricted mean horizon", {
    y <- survival::Surv(c(1, 4, 3, 5, 4, 6, 1, 2), rep(1, 8))
    result <- subgroup.effects(rep(c(-1, 1), each = 4), y, rep(0:1, each = 2, times = 2), .5, tau = 3)
    expect_equal(unname(result$avg.outcomes), matrix(c(2, 3, 3, 1.5), 2L))
    expect_equal(attr(result, "tau"), 3)
})
