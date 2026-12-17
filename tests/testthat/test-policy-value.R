test_that("a fitted rule uses saved means and the evaluation design in the specified subgroup", {
    set.seed(782)
    x <- matrix(rnorm(600), ncol = 3)
    a <- factor(rep(c("B", "A"), 100), levels = c("B", "A"))
    y <- rbinom(nrow(x), 1, plogis(x[, 1] + (a == "A") * x[, 2]))
    g <- create.augmentation.function("binomial", nfolds.crossfit = 3,
                                      cv.glmnet.args = list(nfolds = 3))
    fit <- fit.subgroup(x, y, a, create.propensity.function(probabilities = .7),
                        "logistic_loss_lasso", augment.func = g, nfolds = 3)
    z <- matrix(rnorm(180), ncol = 3)
    trt <- factor(rep(c("A", "B"), 30))
    event <- rbinom(60, 1, plogis(z[, 1] + (trt == "A") * z[, 2]))
    take <- z[, 3] > -.5
    p <- plogis(.35 * z[, 2])
    v <- policy.value(event, trt, fit, p, newx = z, comparator = "B", subgroup = take)
    d <- as.character(predict(fit, z, "trt.group"))
    u <- plogis(predict(fit$nuisance$outcome, z, type = "link"))
    m <- ifelse(d == "A", u[, "A"], u[, "B"])
    q <- ifelse(trt == "B", p, 1 - p)
    r <- m + (trt == d) * (event - m) / q
    c0 <- u[, "B"] + (trt == "B") * (event - u[, "B"]) / q
    diff <- (r - c0)[take]
    expect_equal(v$values, c(rule = mean(r[take]), comparator = mean(c0[take])))
    expect_equal(v$scores, diff)
    expect_equal(v$std.error, sd(diff) / sqrt(sum(take)))
    expect_equal(v$target.mass, mean(take))
    expect_equal(v$index, which(take))
    expect_true(v$augmented)
    expect_equal(policy.value(event, trt, d, p, fit$nuisance$outcome, "B", newx = z, subgroup = take), v)
    expect_null(v$interval.unavailable)
    expect_equal(policy.value(event, trt, fit, p, NULL, newx = z),
                 policy.value(event, trt, d, p))
    expect_error(policy.value(event, trt, fit, p), "newx")
    expect_error(policy.value(event, trt, fit, newx = z), "pi.x")
})

test_that("balancing weights use a common target and separate agreement denominators", {
    a <- factor(rep(c("r", "s", "t"), 4), levels = c("s", "t", "r"))
    y <- c(2, 9, 7, 5, 3, 1, 3, 0, 4, 10, 2, 8)
    d <- rep(c("s", "t", "s", "r"), each = 3)
    w <- c(3, 2, 4, 1, 5, 7, 1, 4, 3, 2, 3, 4)
    b <- c(1, 3, 4, 1, 1, 2, 1, 0, 3, 1, 0, 1)
    u <- cbind(t = y/4, s = y/3, r = y/2)
    v <- policy.value(y, a, d, weights = w, target.weights = b, outcome.mean = u, comparator = "r")
    # The two patients receiving the recommended s have weights 2 and 4.
    # Their residuals are 6 and 0. The three target masses are 12, 4 and 2.
    m <- c(u[1:3, "s"], u[4:6, "t"], u[7:9, "s"], u[10:12, "r"])
    first <- sum(b * m)/18 + (12 * 2 + 4 * .75 + 2 * 5)/18
    other <- sum(b * u[, "r"])/18 + (3 * 1 + 2.5 + 1.5 + 2 * 5)/7
    expect_equal(v$values, c(rule = first, comparator = other))
    expect_equal(v$estimate, first - other)
    expect_equal(v$estimate, mean(v$scores))
    expect_equal(v$agreements, c(rule = 4L, comparator = 4L))
    expect_equal(v$diagnostics$target.share[1:3], c(12, 4, 2)/18)
    expect_equal(v$diagnostics$weight.sum[1:3], c(6, 7, 2))
    expect_equal(v$diagnostics$effective.n[1:3], c(36/20, 1, 1))
    expect_true(all(is.na(c(v$std.error, v$conf.int))))
    expect_equal(v$interval.unavailable, "balancing weights")
    scaled <- policy.value(y, a, d, weights = w * c(20, .05, 3)[a],
                           target.weights = 2 * b, outcome.mean = u, comparator = "r")
    expect_equal(scaled$scores, v$scores)
    plain <- policy.value(y, a, d, weights = w, target.weights = b)
    expect_equal(plain$estimate, (12 * 3 + 4 * 1 + 2 * 10)/18)
    expect_equal(policy.value(rep(4, 12), a, d, weights = w)$estimate, 4)
    take <- seq_along(a) <= 9
    sub <- policy.value(y, a, d, weights = w, target.weights = b, subgroup = take)
    expect_equal(sub$target.mass, 16/18)
    expect_equal(sub$estimate, (12 * 3 + 4 * 1)/16)
})

test_that("the design uses all observations once and only the outcome regression uses folds", {
    x <- cbind(id = 1:60, z = rep(1:3, 20))
    a <- rep(0:1, 30)
    y <- x[, 1] + a
    id <- rep(1:3, each = 20)
    d <- as.integer(x[, 2] == 2)
    seen <- list()
    design <- function(x, trt) {
        seen[[length(seen) + 1L]] <<- x[, 1]
        1 + x[, 2] * trt
    }
    trained <- list()
    learner <- function(x, y, trt) {
        trained[[length(trained) + 1L]] <<- x[, 1]
        u <- tapply(y, trt, mean)
        function(newx) cbind("0" = rep(u[[1]], nrow(newx)), "1" = rep(u[[2]], nrow(newx)))
    }
    g <- create.augmentation.function("gaussian", learner = learner, foldid.crossfit = id)
    evaluate <- function(y) policy.value(y, a, d, outcome.mean = g, comparator = 0,
                                         newx = x, weights = design, subgroup = x[, 1] <= 45)
    v <- evaluate(y)
    expect_equal(seen, list(x[, 1]))
    expect_equal(trained, lapply(1:3, function(j) x[id != j, 1]))
    expect_true(v$augmented)
    expect_equal(v$n, 45)
    perturb <- id == 1 & d == 0 & a == 1
    y[perturb] <- y[perturb] + 100
    changed <- evaluate(y)
    expect_equal(seen, list(x[, 1], x[, 1]))
    expect_identical(v$diagnostics, changed$diagnostics)
    expect_identical(v$scores[1:20], changed$scores[1:20])
    expect_false(identical(v$scores[21:45], changed$scores[21:45]))
    trial <- policy.value(y, a, d, .5, outcome.mean = g, newx = x)
    expect_equal(trial$interval.unavailable, "cross-fitted outcome regression")
    expect_true(is.na(trial$std.error))
})

test_that("fold-specific rules are evaluated by observation with no independent trial interval", {
    set.seed(8123)
    x <- matrix(rnorm(360), 120, 3)
    a <- rep(0:1, 60)
    y <- x[, 2] + a * x[, 1] + rnorm(120)
    f <- fit.subgroup(x, y, a, create.propensity.function(probabilities = .5),
                      "sq_loss_lasso", nfolds = 3,
                      augment.func = create.augmentation.function("gaussian", nfolds.crossfit = 3,
                                          cv.glmnet.args = list(nfolds = 3)))
    cv <- crossfit.subgroup(f, foldid = rep(1:3, c(20, 40, 60)))
    v <- policy.value(y, a, cv, .5, comparator = 0)
    manual <- policy.value(y, a, cv$recommended.trts, .5, cv$outcome.mean, comparator = 0,
                           conf.level = NULL)
    expect_equal(v$scores, manual$scores)
    expect_equal(v$estimate, weighted.mean(tapply(v$scores, cv$foldid, mean), c(20, 40, 60)))
    expect_true(all(is.na(c(v$std.error, v$conf.int))))
    expect_equal(v$interval.unavailable, "cross-fitted rule")
    expect_equal(policy.value(y, a, cv, .5, comparator = cv)$estimate, 0)
    expect_error(policy.value(y, 1-a, cv, .5), "original order")
    expect_error(policy.value(y, a, cv, weights = rep(1, 120)), "fixed rule")
    cv2 <- cv
    cv2$foldid <- rev(cv$foldid)
    expect_error(policy.value(y, a, cv, .5, comparator = cv2), "same outer folds")
})

test_that("incompatible designs and unsupported recommendations are identified", {
    y <- 1:6
    a <- rep(0:1, 3)
    w <- rep(1, 6)
    d <- c(1, 0, 0, 0, 0, 0)
    expect_error(policy.value(y, a, d, .5, weights = w), "exactly one")
    expect_error(policy.value(y, a, d, .5, target.weights = w), "requires")
    expect_error(policy.value(y, a, d, weights = w), "recommended treatment 1")
    expect_error(policy.value(y, a, 0, weights = a), "positive agreement")
    expect_error(policy.value(y, a, d, weights = -w), "nonnegative")
    expect_error(policy.value(y, a, d, weights = w, target.weights = w[-1]), "target.weights")
    expect_error(policy.value(y, a, d, weights = w, subgroup = a), "logical subgroup")
    expect_error(policy.value(y, a, d, weights = w, target.weights = a, subgroup = a == 0), "zero target")
    expect_error(policy.value(y, a, 0, .5, outcome.mean = create.augmentation.function("gaussian", FALSE),
                              newx = cbind(a)), "crossfit")
    expect_true(is.na(policy.value(y, a, 0, .5, conf.level = NULL)$std.error))
    expect_true(is.na(policy.value(y, a, 0, .5, match.id = rep(1:3, each = 2))$std.error))
    expect_true(is.na(policy.value(y, a, 0, .5, subgroup = y == 1)$std.error))
})
