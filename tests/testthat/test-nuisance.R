test_that("custom learners see only their training sets and yield reusable predictions", {
    x <- cbind(id = 1:36, z = rep(0:2, 12))
    a <- factor(rep(c("usual", "new", "third"), 12), levels = c("usual", "new", "third"))
    id <- rep(1:12, each = 3)
    fold <- rep(1:3, each = 12)
    y <- as.numeric(a) + id
    seen <- list()
    learner <- function(x, y, trt, match.id) {
        seen[[length(seen) + 1L]] <<- list(row = x[, 1], id = match.id)
        u <- tapply(y, trt, mean)
        function(newx) cbind(third = rep(u[[3]], nrow(newx)),
                             new = rep(u[[2]], nrow(newx)), usual = rep(u[[1]], nrow(newx)))
    }
    aug <- create.augmentation.function("gaussian", learner = learner, foldid.crossfit = fold)
    f <- fit.nuisance(aug, x, a, y, id)
    expect_identical(f$foldid, fold)
    expect_equal(length(seen), 4L)
    for (j in 1:3) {
        expect_equal(seen[[j]]$row, x[fold != j, 1])
        expect_false(any(seen[[j]]$id %in% id[fold == j]))
    }
    expect_equal(seen[[4]]$row, x[, 1])
    u <- predict(f)
    expect_identical(colnames(u), levels(a))
    expect_equal(unname(u[1, ]), 1:3 + mean(5:12))
    expect_equal(unname(predict(f, x[1, , drop = FALSE])), matrix(1:3 + 6.5, 1L))
    expect_equal(length(seen), 4L)
    expect_false(identical(predict(f, x), u))
    y[fold == 1] <- 1000
    f2 <- fit.nuisance(aug, x, a, y, id)
    expect_identical(predict(f2)[fold == 1, ], u[fold == 1, ])
    expect_error(predict(f, x[, 2:1]), "original order")
    expect_error(fit.nuisance(aug, x, a, y, rep(1:6, 6)), "match.id")
    expect_error(fit.nuisance(aug, x, a), "outcome")
})

test_that("propensity models preserve named arms, known probabilities and single rows", {
    set.seed(39)
    x <- matrix(rnorm(180), ncol = 1)
    a <- factor(rep(c("b","z","a"),60), levels = c("z","a","b"))
    fold <- rep(1:3, each = 60)
    g <- create.propensity.function(foldid.crossfit = fold, cv.glmnet.args = list(nfolds = 3))
    m <- fit.nuisance(g, x, a)
    expect_identical(colnames(predict(m)), levels(a))
    p <- predict(m, x[1, , drop = FALSE])
    expect_equal(dim(p), c(1L, 3L))
    expect_equal(sum(p), 1)
    expect_equal(p, predict(unserialize(serialize(m, NULL)), x[1, , drop = FALSE]))
    known <- create.propensity.function(probabilities = c(b = .5, z = .3, a = .2))
    f <- fit.nuisance(known, x, a)
    expect_identical(predict(f, x[1, , drop = FALSE])[1, ], c(z = .3, a = .2, b = .5))
    expect_equal(known(x, a), predict(f))
    expect_error(fit.nuisance(create.propensity.function(probabilities = .5), x, a), "Name")
    expect_error(fit.nuisance(create.propensity.function(probabilities = c(z=.3,a=.3,b=.3)), x, a), "sum")
    expect_error(predict(f, type = "link"), "response")
    expect_error(create.propensity.function(FALSE, foldid.crossfit = fold), "crossfit")
    expect_error(fit.nuisance(g, x, factor(fold)), "missing a treatment")
})

test_that("A-learning automatically predicts offsets and probabilities in level order", {
    set.seed(1058)
    x <- cbind(x = rnorm(240), z = rnorm(240))
    a <- factor(rep(c("z", "a"), 120), levels = c("z", "a"))
    y <- rbinom(240, 1, plogis(.5 + x[, 2] + (a == "a") * x[, 1]))
    z <- x[1:4, , drop = FALSE]
    fold <- rep(1:3, each = 80)
    args <- list(nfolds = 3)
    prop <- create.propensity.function(learner = function(x, trt) {
        function(newx) plogis(.6 * newx[, 1] - .5)
    }, foldid.crossfit = fold)
    aug <- create.augmentation.function("binomial", foldid.crossfit = fold, cv.glmnet.args = args)
    fit <- function(keep, ref) {
        set.seed(655)
        fit.subgroup(x, y, a, prop, "logistic_loss_lasso", "a_learning",
                     augment.func = aug, reference.trt = ref, keep.nuisance = keep, nfolds = 3)
    }
    for (ref in levels(a)) {
        m <- fit(TRUE, ref)
        plain <- fit(FALSE, ref)
        expect_identical(m$benefit.scores, plain$benefit.scores)
        expect_identical(m$augmentation, plain$augmentation)
        expect_null(plain$nuisance)
        expect_error(treatment.effects(plain, z), "common link")
        p <- predict(m$nuisance$propensity, z)[, 2]
        u <- predict(m$nuisance$outcome, z, type = "link")
        expect_equal(predict(m$nuisance$outcome, z), plogis(u))
        expect_equal(m$pi.x, predict(m$nuisance$propensity)[, 2])
        train <- predict(m$nuisance$outcome, type = "link")
        expect_equal(m$augmentation, train[,1] * (1 - m$pi.x) + train[,2] * m$pi.x)
        check <- function(p) {
            g <- (1-p)*u[,1]+p*u[,2]
            r <- if (ref == "z") p else 1-p
            b <- as.numeric(predict(m, z))
            plogis(g+(1-r)*b)-plogis(g-r*b)
        }
        expect_equal(as.numeric(treatment.effects(m, z)$delta), check(p))
        expect_equal(as.numeric(treatment.effects(m, z, pi.x = .8)$delta), check(.8))
        expect_equal(treatment.effects(m, z, offset = .7),
                     treatment.effects(plain, z, pi.x = p, offset = .7))
        expect_equal(as.numeric(treatment.effects(m, z[1, , drop = FALSE])$delta), check(p)[1])
        expect_equal(treatment.effects(unserialize(serialize(m, NULL)), z), treatment.effects(m, z))
    }
})

test_that("new arm means can be used in an independent policy comparison", {
    set.seed(458)
    x <- matrix(rnorm(540), 180, 3)
    a <- rep(1:3, 60)
    y <- rpois(180, exp(.2 * a + .3 * x[, 1]))
    g <- create.augmentation.function("poisson", FALSE, cv.glmnet.args = list(nfolds = 3))
    m <- fit.subgroup(x, y, a, loss = "poisson_loss_angle", reference.trt = 2L,
                      augment.func = g, nfolds = 3)
    z <- matrix(rnorm(36), 12, 3)
    u <- predict(m$nuisance$outcome, z)
    expect_equal(predict(m$nuisance$outcome, x, "link"), predict(m$nuisance$outcome, type = "link"))
    expect_equal(treatment.effects(m, z), treatment.effects(m, z, offset = rowMeans(log(u))))
    expect_equal(dim(treatment.effects(m, z[1, , drop = FALSE])$delta), c(1L, 2L))
    p <- matrix(1/3, 12, 3)
    y2 <- rpois(12, 2)
    a2 <- rep(1:3, 4)
    v <- policy.value(y2, a2, 2L, pi.x = p, outcome.mean = u)
    expect_equal(v$estimate, mean(u[,2] + (a2 == 2)*3*(y2-u[,2])))
})

test_that("linear augmentation keeps the arm means separate from the offset", {
    set.seed(343)
    x <- matrix(rnorm(240), 120)
    a <- rep(0:1, 60)
    y <- rpois(120, 3)
    u <- create.augmentation.function("poisson", scale = "arm.means", nfolds.crossfit = 3,
                                     cv.glmnet.args = list(nfolds = 3))
    m <- fit.subgroup(x, y, a, create.propensity.function(probabilities = .6),
                      "poisson_loss_augmented", "a_learning", augment.func = u)
    z <- x[1:3, ]
    expect_null(m$augmentation)
    expect_equal(colnames(predict(m$nuisance$outcome, z)), c("0", "1"))
    b <- as.numeric(predict(m, z))
    expect_equal(as.numeric(treatment.effects(m, z)$delta), exp(.4*b)-exp(-.6*b))
    expect_error(treatment.effects(m, z, offset = .5), "offset")
})


test_that("each outer fold excludes its outcomes from the entire fitting procedure", {
    set.seed(92)
    n <- 240
    x <- cbind(z = rnorm(n), q = rnorm(n))
    a <- factor(rep(c("B", "A"), n / 2), levels = c("B", "A"))
    y <- rbinom(n, 1, plogis(x[, 1] + x[, 2] * (a == "A")))
    outer <- rep(1:3, each = 80)
    inner <- rep(1:4, each = 2, length.out = n)
    tuning <- rep(1:5, each = 8, length.out = n)
    args <- list(foldid = tuning)
    prop <- create.propensity.function(foldid.crossfit = inner, cv.glmnet.args = args)
    aug <- create.augmentation.function("binomial", foldid.crossfit = inner, cv.glmnet.args = args)
    fit <- function(y) {
        fit.subgroup(x, y, a, prop, "logistic_loss_lasso", "a_learning",
                     augment.func = aug, reference.trt = "A", cutpoint = "median",
                     foldid = tuning, keep.nuisance = FALSE)
    }
    m <- fit(y)
    cv <- crossfit.subgroup(m, foldid = outer)
    expect_identical(cv$foldid, outer)
    for (j in 1:3) {
        hold <- which(outer == j)
        train <- which(outer != j)
        f <- refit_subgroup(m, train, TRUE)
        z <- x[hold, , drop = FALSE]
        expect_equal(cv$benefit.scores[hold], as.numeric(predict(f, z)))
        expect_equal(cv$threshold[hold], rep(median(f$benefit.scores), length(hold)))
        expect_equal(cv$recommended.trts[hold], as.character(predict(f, z, "trt.group")))
        expect_equal(cv$delta[hold], as.numeric(treatment.effects(f, z)$delta))
        expect_equal(cv$outcome.mean[hold, ], predict(f$nuisance$outcome, z))
        expect_equal(cv$propensity[hold, ], predict(f$nuisance$propensity, z))
    }
    held <- outer == 2L
    y[held] <- 1 - y[held]
    cv2 <- crossfit.subgroup(fit(y), foldid = outer)
    expect_identical(cv2$outcome.mean[held, ], cv$outcome.mean[held, ])
    expect_identical(cv2$delta[held], cv$delta[held])
    expect_identical(cv2$threshold[held], cv$threshold[held])
    expect_identical(cv2$recommended.trts[held], cv$recommended.trts[held])
    expect_false(identical(cv2$delta[!held], cv$delta[!held]))
    m$call <- NULL
    expect_error(crossfit.subgroup(m), "retcall")
})

test_that("matched sets, duplicate patients and treatment order survive refitting", {
    set.seed(122)
    x <- matrix(rnorm(360), 120, 3)
    a <- factor(rep(c("c","b","a"), 40), levels = c("b","a","c"))
    y <- rnorm(120) + x[, 1] * as.integer(a)
    id <- rep(1:40, each = 3)
    count <- 0
    learner <- function(x, y, trt) {
        count <<- count + 1
        u <- tapply(y, trt, mean)
        function(newx) matrix(rep(u, each = nrow(newx)), nrow(newx), dimnames = list(NULL, names(u)))
    }
    aug <- create.augmentation.function("gaussian", FALSE, learner = learner)
    f <- fit.subgroup(x, y, a, loss = "sq_loss_group_angle", match.id = id, reference.trt = "a",
                      augment.func = aug, nlambda = 4, nfolds = 3)
    expect_equal(count, 4)
    m <- crossfit.subgroup(f, nfolds = 4)
    expect_identical(colnames(m$outcome.mean), levels(a))
    expect_identical(colnames(m$propensity), levels(a))
    expect_identical(colnames(m$delta), c("b-vs-a", "c-vs-a"))
    expect_equal(m$delta, m$benefit.scores)
    expect_equal(as.character(m$recommended.trts), recommend_treatment(m$benefit.scores, levels(a), "a", TRUE, 0))
    expect_true(all(vapply(split(m$foldid, id), function(v) length(unique(v)) == 1, logical(1))))
    expect_error(crossfit.subgroup(f, foldid = rep(1:3, 40)), "match.id")
    idx <- c(1:90, 1:30)
    g <- create.augmentation.function("gaussian", nfolds.crossfit = 3, learner = learner)
    boot <- fit.nuisance(subset_nuisance(g, idx), x[idx, ], a[idx], y[idx])
    expect_identical(boot$foldid[1:30], boot$foldid[91:120])
    f$call$augment.func <- g
    grouped <- refit_subgroup(f, idx, TRUE)$nuisance$outcome
    expect_identical(grouped$foldid[1:30], grouped$foldid[91:120])
})

test_that("invalid learner predictions, responses and partitions are rejected", {
    x <- matrix(1:120, 60)
    a <- rep(0:1, 30)
    p <- function(x, trt) function(newx) rep(-.5, nrow(newx))
    g <- function(x, y, trt) function(newx) matrix(0, nrow(newx), 2)
    expect_error(fit.nuisance(create.propensity.function(FALSE, learner = p), x, a), "strictly")
    bad <- create.augmentation.function("binomial", FALSE, learner = g)
    expect_error(fit.nuisance(bad, x, a, a), "named by treatment")
    expect_error(fit.nuisance(bad, x, a, a + 2), "binary")
    expect_error(create.augmentation.function("gaussian", cv.glmnet.args = list(offset = a)), "offset")
    prop <- create.propensity.function(nfolds.crossfit = 2.5)
    expect_error(fit.nuisance(prop, x, a, match.id = rep(1:30, each = 2)), "integer")
    prop <- create.propensity.function(FALSE, cv.glmnet.args = list(foldid = rep(1:3, 20)))
    expect_error(fit.nuisance(prop, x, a, match.id = rep(1:30, each = 2)), "match.id")
})

test_that("outer predictions use training allocations and preserve callback results", {
    set.seed(120)
    x <- matrix(rnorm(360), 180)
    a <- rep(0:1, c(100, 80))
    id <- c(rep(1:3, c(40, 30, 30)), rep(1:3, c(20, 30, 30)))
    y <- rpois(180, exp(.15 * x[, 1] * a))
    m <- fit.subgroup(x, y, a, loss = "poisson_loss_lasso", method = "a_learning", nfolds = 3)
    cv <- crossfit.subgroup(m, foldid = id)
    expect_equal(unname(cv$propensity[1, 2]), mean(a[id != 1]))
    expect_equal(unname(cv$propensity[180, 2]), mean(a[id != 3]))
    expect_true(all(is.finite(cv$delta)))
    expect_null(cv$outcome.mean)
    legacy <- fit.subgroup(x, y, a, function(x, trt) .6, "poisson_loss_lasso", "a_learning",
                           augment.func = function(x, y) rep(log(mean(y)), nrow(x)), nfolds = 3)
    cv <- crossfit.subgroup(legacy, foldid = id)
    expect_null(cv$propensity)
    expect_null(cv$outcome.mean)
    expect_null(cv$delta)
    expect_true(all(cv$recommended.trts %in% 0:1))
})

test_that("Cox outcome predictions remain on the log hazard scale", {
    set.seed(91)
    x <- matrix(rnorm(360), 120)
    trt <- rep(1:3, 40)
    y <- survival::Surv(rexp(120), rbinom(120, 1, .8))
    g <- create.augmentation.function("cox", nfolds.crossfit = 3,
                                      cv.glmnet.args = list(nfolds = 3))
    f <- fit.nuisance(g, x, trt, y)
    expect_equal(dim(predict(f)), c(120L, 3L))
    expect_identical(predict(f), predict(f, type = "link"))
    expect_equal(dim(predict(f, x[1, , drop = FALSE])), c(1L, 3L))
    expect_error(predict(f, type = "response"), "link")
})
