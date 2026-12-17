test_that("linear logistic augmentation solves the weighted score equation", {
    set.seed(468)
    x <- matrix(rnorm(360), 120)
    a <- factor(rep(c("B", "A"), 60), levels = c("B", "A"))
    y <- rbinom(120, 1L, .4)
    prob <- function(x, trt) plogis(.5 * x[, 1] - .4)
    means <- function(x, y) cbind(A = plogis(x[, 2]), B = plogis(.7 - x[, 3]))
    p <- prob(x, a)
    u <- means(x, y)
    for (method in c("weighting", "a_learning")) for (correction in c("pilot", "zero")) {
        fit <- function(ref) fit.subgroup(x, y, a, prob, "logistic_loss_augmented", method,
            augment.func = means, reference.trt = ref, lambda = 2.3, correction = correction)
        f <- fit("B")
        g <- fit("A")
        b <- as.numeric(f$benefit.scores)
        adj <- f$linear.correction
        if (correction == "zero") {
            expect_equal(adj, (1 - p) * u[, "A"] + p * u[, "B"] - .5)
        } else if (method == "weighting") {
            expect_equal(adj, rowMeans(u) - .5)
        } else {
            expect_lt(max(abs((1 - p) * qlogis(u[, "B"] - adj) +
                              p * qlogis(u[, "A"] - adj))), 1e-10)
        }
        m <- if (method == "weighting") ifelse(a == "A", 1, -1) else (a == "A") - p
        w <- if (method == "weighting") 1 / ifelse(a == "A", p, 1 - p) else 1
        v <- m * b
        grad <- crossprod(cbind(1, x), w * m * (plogis(v) - y + adj)) + 2.3 * f$coefficients
        expect_lt(max(abs(grad)) / nrow(x), 1e-8)
        objective <- sum(w * (log1p(exp(v)) - (y - adj) * v)) + 2.3 * sum(f$coefficients^2) / 2
        expect_equal(f$model$objective, objective)
        delta <- if (method == "weighting") tanh(b / 2) else plogis((1 - p) * b) - plogis(-p * b)
        expect_equal(as.numeric(treatment.effects(f)$delta), delta)
        expect_equal(as.numeric(treatment.effects(g, x, pi.x = p)$delta), -delta)
        expect_equal(f$linear.correction, g$linear.correction)
        expect_identical(as.character(f$recommended.trts), as.character(g$recommended.trts))
        expect_identical(attr(f$recommended.trts, "reference.trt"), "B")
        expect_identical(attr(g$recommended.trts, "reference.trt"), "A")
        expect_null(f$augmentation)
        expect_error(treatment.effects(f, x, offset = 1), "offset")
        expect_output(summary(f), "correction")
    }
})

test_that("the multicategory corrections and predictions respect treatment labels", {
    set.seed(469)
    x <- matrix(rnorm(480), 160)
    y <- rbinom(160, 1, .3)
    a <- factor(rep(c("C", "D", "B", "A"), 40), levels = c("D", "B", "A", "C"))
    prob <- function(x, trt) {
        p <- cbind(A = .25, B = exp(x[, 1] / 2), C = .6, D = .8)
        p / rowSums(p)
    }
    means <- function(x, y) plogis(cbind(A = .6, D = x[, 1], C = x[, 2], B = .4 - x[, 3]))
    p <- prob(x, a)[, levels(a)]
    u <- means(x, y)[, levels(a)]
    for (correction in c("zero", "pilot")) {
        fit <- function(trt, ref, target = "population") {
            fit.subgroup(x, y, trt, prob, "logistic_loss_augmented", augment.func = means,
                         reference.trt = ref, correction = correction, target = target)
        }
        f <- fit(a, "D")
        g <- fit(relevel(a, "C"), "B")
        adj <- f$linear.correction
        if (correction == "zero") {
            expect_equal(adj, rowSums((u - .5) / p) / rowSums(1 / p))
        } else {
            expect_lt(max(abs(rowSums(qlogis(u - adj)))), 1e-10)
        }
        expect_equal(g$linear.correction, adj)
        expect_equal(g$arm.coefficients[, levels(a)], f$arm.coefficients, tolerance = 1e-7)
        expect_equal(as.character(g$recommended.trts), as.character(f$recommended.trts))
        for (h in list(f, fit(a, "D", "overlap"))) {
            z <- cbind(1, x)
            s <- z %*% h$arm.coefficients
            expect_lt(max(abs(rowSums(s))), 1e-10)
            idx <- cbind(seq_along(a), as.integer(a))
            contrast <- plogis(s[, -1]) - plogis(s[, 1])
            expect_equal(as.numeric(treatment.effects(h)$delta), as.numeric(contrast))
            expect_equal(as.numeric(treatment.effects(h, x[1, , drop = FALSE])$delta),
                         as.numeric(contrast[1, ]))
            w <- 1 / p[idx]
            if (h$target == "overlap") w <- w / rowSums(1 / p)
            residual <- w * (plogis(s[idx]) - y + adj)
            gradient <- crossprod(z, h$vertices[as.integer(a), ] * residual)
            expect_lt(max(abs(as.numeric(gradient) + h$coefficients)) / nrow(x), 1e-8)
        }
        expect_output(summary(f), "Centered arm coefficients")
    }
})

test_that("logistic corrections handle boundary probabilities and wide designs", {
    u <- rbind(c(0, 1, .7), c(1, 1, 1), c(0, 0, 0), c(0, .5, 1))
    expect_equal(arm_correction(u, NULL, "weighting", "binomial", "pilot"), c(0, .5, -.5, 0))
    expect_equal(arm_correction(u[, 1:2], rep(.15, 4), "a_learning", "binomial", "pilot")[1:3],
                 c(0, .5, -.5))
    rare <- matrix(c(1e-310, 1e-310, 1), 1L)
    expect_equal(arm_correction(u[1, , drop = FALSE], rare, "weighting", "binomial", "zero"), 0)
    set.seed(470)
    x <- matrix(rnorm(30 * 55), 30)
    trt <- rep(1:2, 15)
    y <- rep(0:1, 15)
    arm <- function(x, y) cbind("1" = .2 + .1 * y, "2" = .5 + .1 * y)
    f <- fit.subgroup(x, y, trt, loss = "logistic_loss_augmented", augment.func = arm)
    expect_lt(f$model$gradient, 1e-8)
    expect_gt(f$model$iterations, 0)
    # Substitute responses outside [0,1]. For a saturating predictor the
    # positive penalty counteracts the negative slope of the corrected loss.
    sat <- augmented_ridge(matrix(1, 4, 1), rep(1.5, 4), rep(1, 4), .001, 1e-8, 100,
                           "binomial")
    expect_equal(sat$beta, 2000, tolerance = 1e-6)
    expect_true(is.finite(sat$objective))
})

test_that("the outcome learner is cross-fitted, retained and refitted for validation", {
    set.seed(471)
    x <- matrix(rnorm(600), 200)
    a <- rep(0:1, 100)
    y <- factor(rbinom(200, 1, plogis(x[, 1])), labels = c("no", "yes"))
    fold <- rep(1:4, each = 50)
    learner <- function(x, y, trt) {
        u <- tapply(y, trt, mean)
        function(newx) matrix(u, nrow(newx), 2, byrow = TRUE, dimnames = list(NULL, names(u)))
    }
    g <- create.augmentation.function("binomial", scale = "arm.means",
                                      learner = learner, foldid.crossfit = fold)
    p <- create.propensity.function(probabilities = c("0" = .6, "1" = .4))
    fit <- fit.subgroup(x, y, a, p, "logistic_loss_augmented", "a_learning", augment.func = g)
    train <- fold > 1
    expected <- c("0" = mean(y[train & a == 0] == "yes"), "1" = mean(y[train & a == 1] == "yes"))
    expect_equal(predict(fit$nuisance$outcome)[1, ], expected)
    expect_equal(as.numeric(treatment.effects(fit, x)$delta),
                 as.numeric(treatment.effects(fit)$delta))
    cv <- crossfit.subgroup(fit, foldid = rep(1:5, each = 40))
    score <- as.numeric(cv$benefit.scores)
    expect_equal(as.numeric(cv$delta), plogis(.6 * score) - plogis(-.4 * score))
    expect_equal(dim(validate.subgroup(fit, B = 2)$boot.results$coefficients), c(4L, 2L))
    f <- fit.subgroup(x, y, a, loss = "logistic_loss_augmented", keep.nuisance = FALSE)
    expect_null(f$nuisance)
    expect_true(all(is.finite(treatment.effects(f, x)$delta)))
    expect_equal(f$call$loss, "logistic_loss_augmented")
})

test_that("balancing weights support only the logistic pilot and inputs are checked", {
    set.seed(472)
    x <- matrix(rnorm(180), 90)
    a <- rep(1:3, 30)
    y <- rep(c(0, 1), 45)
    arm <- function(x, y) matrix(.25, nrow(x), 3, dimnames = list(NULL, as.character(1:3)))
    w <- rep(1, 90)
    fit <- function(...) fit.subgroup(x, y, a, loss = "logistic_loss_augmented", ...)
    f <- fit(augment.func = arm, weights = w)
    expect_equal(f$linear.correction, rep(-.25, 90))
    expect_error(fit(augment.func = arm, weights = w, correction = "zero"), "assignment")
    expect_error(fit(augment.func = arm, propensity.func = function(x, trt) .3,
                     correction = "zero"), "all treatment probabilities")
    expect_error(fit(augment.func = function(x, y) arm(x, y) + 1), "probabilities")
    expect_error(fit(augment.func = function(x, y) arm(x, y)[, -1]), "named")
    expect_error(fit(augment.func = create.augmentation.function("binomial")), "arm.means")
    expect_error(fit(augment.func = arm, lambda = 0), "positive")
    expect_error(fit(augment.func = arm, lambda = c(1, 2)), "single")
    expect_error(fit(augment.func = arm, method = "a_learning"), "multiple treatments")
    expect_error(treat.effects(1, "logistic_loss_augmented", offset = 1), "zero offset")
})
