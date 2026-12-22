test_that("built-in learners use training folds and preserve treatment order", {
    set.seed(830)
    x <- cbind("x[1]" = rnorm(180), "binary x" = rep(0:1, each = 90), const = 1)
    a <- factor(rep(c("A", "B", "C"), 60), levels = c("C", "A", "B"))
    id <- rep(1:3, each = 60)
    y <- x[, 1]^2 + as.integer(a) + rnorm(180)
    for (learner in c("gam", "xgboost")) {
        args <- if (learner == "gam") list(k = 4L) else list(nrounds = 6L)
        outcome <- create.augmentation.function("gaussian", learner = learner, learner.args = args,
                                                foldid.crossfit = id, scale = "arm.means")
        m <- fit.nuisance(outcome, x, a, y, match.id = rep(1:60, each = 3))
        train <- id != 1
        manual <- outcome(x[train, ], y[train], a[train], newx = x[!train, ])
        expect_equal(predict(m)[!train, ], manual)
        expect_equal(outcome(x, y + 50 * (!train), a)[!train, ], manual)
        expect_identical(m$foldid, id)
        expect_identical(colnames(m$training), levels(a))
        expect_equal(predict(m, x[1, , drop = FALSE]),
                     predict(unserialize(serialize(m, NULL)), x[1:2, ])[1, , drop = FALSE])
        prop <- create.propensity.function(learner = learner, learner.args = args,
                                           foldid.crossfit = id)
        p <- fit.nuisance(prop, x, a)
        expect_equal(rowSums(predict(p)), rep(1, nrow(x)))
        expect_equal(predict(p)[!train, ], prop(x[train, ], a[train], newx = x[!train, ]))
        newp <- predict(p, x[1, , drop = FALSE])
        expect_identical(dim(newp), c(1L, 3L))
        expect_identical(colnames(newp), levels(a))
        expect_true(all(newp > 0 & newp < 1))
        expect_error(fit.nuisance(prop, x, a, match.id = rep(1:60, 3)), "single fold")
    }
})

test_that("link and response predictions use the same binary and count models", {
    set.seed(610)
    x <- cbind(z = rnorm(160))
    a <- rep(0:1, 80)
    event <- factor(rbinom(160, 1, plogis(.3 * x - .5 * a)), labels = c("no", "yes"))
    count <- rpois(160, exp(.3 * x + .2 * a))
    for (learner in c("gam", "xgboost")) {
        args <- if (learner == "gam") list(select = FALSE) else list(nrounds = 8)
        f <- create.propensity.function(FALSE, learner = learner, learner.args = args)
        p <- fit.nuisance(f, x, a)
        expect_equal(f(x, a), predict(p)[, "1"])
        for (fam in c("binomial", "poisson")) {
            y <- if (fam == "binomial") event else count
            fun <- function(scale) create.augmentation.function(fam, crossfit = FALSE, scale = scale,
                                                                 learner = learner, learner.args = args)
            m <- fit.nuisance(fun("link"), x, a, y)
            link <- predict(m, type = "link")
            mu <- if (fam == "binomial") plogis(link) else exp(link)
            expect_equal(predict(m), mu)
            expect_equal(fun("arm.means")(x, y, a), mu, tolerance = 1e-6)
            expect_equal(fun("response")(x, y, a, pi.x = .3), drop(mu %*% c(.7, .3)), tolerance = 1e-6)
            expect_equal(predict(m, x[1, , drop = FALSE]), mu[1, , drop = FALSE])
        }
    }
})

test_that("built-in learners work with corrected and offset benefit scores", {
    set.seed(870)
    x <- cbind(a = rnorm(180), b = rnorm(180))
    a <- rep(0:1, 90)
    y <- rbinom(180, 1, plogis(.3 * x[, 1] + a * x[, 2]))
    id <- rep(1:3, each = 60)
    p <- create.propensity.function(learner = "gam", foldid.crossfit = id)
    fit <- function(scale) fit.subgroup(x, y, a, p, loss = "logistic_loss_lasso",
        augment.func = create.augmentation.function("binomial", learner = "xgboost",
            learner.args = list(nrounds = 4), scale = scale, foldid.crossfit = id),
        nfolds = 3, nlambda = 4)
    offset <- fit("link")
    corrected <- fit("arm.means")
    expect_equal(offset$augmentation, rowMeans(predict(offset$nuisance$outcome, type = "link")))
    expect_equal(offset$pi.x, predict(offset$nuisance$propensity)[, 2L])
    expect_equal(corrected$linear.correction,
        arm_correction(predict(corrected$nuisance$outcome), corrected$pi.x,
                       "weighting", "binomial", "pilot"))
    expect_true(all(is.finite(treatment.effects(offset, x[1:3, ])$delta)))
})

test_that("learner controls and boundary means are explicit", {
    expect_error(create.propensity.function(learner = "wrong"), "learner")
    expect_error(create.propensity.function(learner = "gam", probabilities = .5), "Known")
    expect_error(create.propensity.function(learner = "gam", cv.glmnet.args = list(nfolds = 3)), "default")
    expect_error(create.augmentation.function("cox", learner = "xgboost"), "Cox")
    expect_error(create.propensity.function(learner.args = list(k = 5)), "learner.args")
    expect_error(create.propensity.function(learner = "gam", learner.args = list(k = 2)), "control")
    expect_error(create.propensity.function(learner = "xgboost", learner.args = list(nrounds = 2.5)), "control")
    expect_error(create.propensity.function(learner = "xgboost", learner.args = list(objective = "binary:logistic")), "named")
    expect_equal(attr(create.propensity.function(learner = "glmnet"), "nuisance"),
                 attr(create.propensity.function(), "nuisance"))
    a <- rep(0:1, 6)
    x <- cbind(z = 1:12)
    for (learner in c("gam", "xgboost")) {
        f <- create.augmentation.function("binomial", FALSE, learner = learner, scale = "arm.means")
        m <- fit.nuisance(f, x, a, a)
        expect_equal(predict(m), cbind("0" = rep(0, 12), "1" = rep(1, 12)))
        expect_error(predict(m, type = "link"), "Non-finite")
        f <- create.augmentation.function("poisson", FALSE, learner = learner)
        expect_error(f(x, a, a), "finite link")
    }
})
