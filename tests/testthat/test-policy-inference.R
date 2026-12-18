test_that("cobalt compares each agreement group with its own fixed target", {
    skip_if_not_installed("cobalt")
    z <- c(-2, -1, 0, 1, 2, 3, 5, 6, 7)
    x <- cbind(z = z, b = as.numeric(z > 1))
    trt <- factor(c("B","B","A","A","B","B","A","A","A"), levels = c("B","A"))
    rec <- c(rep("B", 4), rep("A", 5))
    w <- c(4, 2, 2, 1, 2, 1, 0, 3, 1)
    b <- c(0, 1, 1, 2, 3, 1, 1, 1, 5)
    calls <- 0L
    design <- function(x, trt) {
        calls <<- calls + 1L
        list(weights = w, target.weights = b)
    }
    v <- policy.value(z, trt, rec, newx = x, weights = design, comparator = "A",
                      subgroup = z != 3, balance = list(stats = c("m", "ks")))
    expect_equal(calls, 1L)
    expect_named(v$balance$rule, c("B", "A"))
    expect_null(v$balance$comparator$B)
    for (nm in names(v$balance)) {
        for (arm in names(v$balance[[nm]])) {
            use <- (if (nm == "rule") rec else "A") == arm & z != 3
            if (!any(use)) next
            agree <- use & trt == arm
            tab <- v$balance[[nm]][[arm]]
            expect_s3_class(tab, "bal.tab")
            row <- tab$Balance["z", ]
            target <- weighted.mean(z[use], b[use])
            observed <- mean(z[agree])
            adjusted <- weighted.mean(z[agree], w[agree])
            expect_equal(row$M.0.Un, target)
            expect_equal(row$M.0.Adj, target)
            expect_equal(row$M.1.Un, observed)
            expect_equal(row$M.1.Adj, adjusted)
            expect_equal(row$Diff.Adj, (adjusted - target) / row$SD.0.Un)
            expect_true(is.finite(row$KS.Adj))
        }
    }
    same <- policy.value(z, trt, rec, weights = w, target.weights = b,
                         comparator = "A", subgroup = z != 3)
    expect_identical(v$scores, same$scores)
    expect_null(same$balance)
    expect_error(policy.value(z, trt, rec, weights = w, balance = TRUE), "newx")
    expect_error(policy.value(z, trt, rec, weights = w, balance = list(weights = w),
                              newx = x), "cobalt options")
})

test_that("equal overall means can mask imbalance within recommendations", {
    skip_if_not_installed("cobalt")
    a <- rep(0:1, each = 4)
    z <- c(-4,-3,3,4,-2,-1,1,2)
    d <- as.integer(z > 0)
    x <- cbind(z = z)
    expect_equal(covariate.balance(x, a)$pairwise$difference, 0)
    v <- policy.value(z, a, d, .5, newx = x, balance = TRUE)
    expect_equal(v$balance$rule[["0"]]$Balance$M.1.Adj, -3.5)
    expect_equal(v$balance$rule[["1"]]$Balance$M.0.Adj, 2.5)
    expect_equal(v$balance$rule[["1"]]$Balance$M.1.Adj, 1.5)
    missing <- policy.value(z, a, as.integer(z > 2), .5, newx = x, balance = TRUE)
    expect_null(missing$balance$rule[["1"]])
    expect_equal(missing$diagnostics$agreements[2], 0)
    no.mass <- policy.value(z, a, d, weights = rep(1, 8),
                            target.weights = 1-d, newx = x, balance = TRUE)
    expect_null(no.mass$balance$rule[["1"]])
})

test_that("a single agreement precludes only the corresponding balance table", {
    skip_if_not_installed("cobalt")
    y <- c(1, 2, 4, 5, 2, 3)
    a <- rep(0:1, 3)
    d <- c(0, 0, 1, 1, 1, 0)
    v <- policy.value(y, a, d, pi.x = 0.5, comparator = 0,
                      newx = cbind(z = 1:6), balance = TRUE)
    expect_identical(v$balance$rule, list("0" = NULL, "1" = NULL))
    expect_s3_class(v$balance$comparator[["0"]], "bal.tab")
    v$balance <- NULL
    ref <- policy.value(y, a, d, pi.x = 0.5, comparator = 0)
    ref$balance <- NULL
    expect_identical(v, ref)
})

test_that("balance requires two positive weights in each group", {
    skip_if_not_installed("cobalt")
    a <- rep(0:1, 3)
    d <- c(0, 1, 0, 0, 1, 1)
    for (type in c("analysis", "target")) {
        w <- b <- rep(1, 6)
        if (type == "analysis") w[3] <- 0 else b[c(3, 4)] <- 0
        v <- policy.value(1:6, a, d, weights = w, target.weights = b,
                          newx = cbind(z = 1:6), balance = TRUE)
        expect_equal(v$diagnostics$agreements, c(2, 2))
        expect_null(v$balance$rule[["0"]])
        expect_s3_class(v$balance$rule[["1"]], "bal.tab")
    }
})

test_that("estimated assignment probabilities share outcome folds and use paired scores", {
    x <- cbind(id = 1:72, z = rep(1:4, 18))
    a <- factor(rep(c("B", "C", "A"), 24), levels = c("C", "B", "A"))
    y <- sin(x[, 1]) + as.numeric(a)
    id <- rep(1:3, each = 24)
    keep <- x[, 2] < 4
    d <- c("C", "A", "B", "B")[x[, 2]]
    trains <- outcomes <- list()
    pfun <- function(x, trt) {
        trains[[length(trains) + 1L]] <<- x[, 1]
        p <- prop.table(table(trt))
        function(newx) matrix(as.numeric(p), nrow(newx), 3, byrow = TRUE,
                               dimnames = list(NULL, names(p)))[, c("B", "A", "C")]
    }
    ofun <- function(x, y, trt) {
        outcomes[[length(outcomes) + 1L]] <<- x[, 1]
        u <- tapply(y, trt, mean)
        function(newx) matrix(as.numeric(u), nrow(newx), 3, byrow = TRUE,
                               dimnames = list(NULL, names(u)))[, c("C", "A", "B")]
    }
    p <- create.propensity.function(learner = pfun, foldid.crossfit = id)
    m <- create.augmentation.function("gaussian", learner = ofun)
    evaluate <- function(y) policy.value(y, a, d, pi.x = p, outcome.mean = m, newx = x,
                                        comparator = "C", subgroup = keep, inference = "population")
    f <- evaluate(y)
    expect_identical(trains, outcomes)
    expect_equal(trains, lapply(1:3, function(j) which(id != j)))
    expect_equal(f$foldid, id)
    u <- sapply(levels(a), function(b) sapply(id, function(i) mean(y[id != i & a == b])))
    v <- u[cbind(1:72, match(d, colnames(u)))]
    score <- v + (a == d) * 3 * (y - v) - u[, "C"] - (a == "C") * 3 * (y - u[, "C"])
    expect_equal(f$scores, score[keep])
    expect_equal(f$std.error, sd(score[keep]) / sqrt(sum(keep)))
    expect_equal(f$residual.weights, 3 * ((a == d) - (a == "C"))[keep] / sum(keep))
    expect_null(f$interval.unavailable)
    y[id == 1 & a != d & a != "C"] <- 15
    other <- evaluate(y)
    expect_identical(f$scores[id[keep] == 1], other$scores[id[keep] == 1])
    expect_false(identical(f$scores[id[keep] != 1], other$scores[id[keep] != 1]))
    expect_true(is.na(policy.value(y, a, d, pi.x = p, newx = x, outcome.mean = m)$std.error))
    no.m <- policy.value(y, a, d, pi.x = p, newx = x, inference = "population")
    expect_equal(no.m$interval.unavailable, "outcome predictions required")
    expect_error(policy.value(y, a, d, pi.x = p, newx = x, outcome.mean =
        create.augmentation.function("gaussian", learner = ofun, foldid.crossfit = rep(1:3, 24))),
        "same outer folds")
    expect_error(policy.value(y, a, d, pi.x = create.propensity.function(FALSE), newx = x), "crossfit")
    expect_error(policy.value(y, a, d, pi.x = create.propensity.function(nfolds.crossfit = 3),
                              outcome.mean = m, newx = x), "nfolds.crossfit")
    fixed <- create.propensity.function(probabilities = c(A = .2, B = .3, C = .5))
    known <- matrix(c(.2, .3, .5), 72, 3, byrow = TRUE, dimnames = list(NULL, LETTERS[1:3]))
    expect_equal(policy.value(y, a, d, fixed), policy.value(y, a, d, known))
})

test_that("balancing weight variance uses signed residual coefficients and the specified target", {
    a <- rep(0:1, 12)
    x <- cbind(z = rep(1:4, each = 6))
    b <- 1 + x[, 1]
    d <- as.integer(x[, 1] >= 3)
    u <- cbind("1" = 1 + x[, 1], "0" = rep(2, 24))
    w <- 1 + (1:24) %% 5
    y <- sin(1:24) + a
    keep <- seq_along(a) > 2
    eval.rule <- function(method, comparator = 1, weights = w, m = u) {
        policy.value(y, a, d, weights = weights, target.weights = b, outcome.mean = m,
                     comparator = comparator, inference = method, subgroup = keep, conf.level = .9)
    }
    v <- eval.rule("population")
    cond <- eval.rule("conditional")
    q <- b * keep / sum(b[keep])
    coef <- numeric(24)
    for (j in 0:1) {
        use <- keep & a == j & d == j
        coef[use] <- sum(q[d == j]) * w[use] / sum(w[use])
    }
    coef <- coef - w * (a == 1 & keep) / sum(w[a == 1 & keep])
    residual <- y - ifelse(a == 1, u[, "1"], u[, "0"])
    delta <- ifelse(d == 1, 0, 1 - x[, 1])
    est <- sum(q * delta) + sum(coef * residual)
    noise <- sum((coef * residual)^2)
    covars <- sum(q^2 * (delta - est)^2)
    expect_equal(v$estimate, est)
    expect_equal(v$residual.weights, coef[keep])
    expect_equal(v$variance.components, c(residual = noise, covariates = covars))
    expect_equal(v$std.error, sqrt(noise + covars))
    expect_equal(unname(v$conf.int), est + c(-1, 1) * qnorm(.95) * sqrt(noise + covars))
    expect_equal(cond$std.error, sqrt(noise))
    expect_identical(cond$estimate, v$estimate)
    expect_equal(eval.rule("population", weights = w * (1 + 3 * a))$std.error, v$std.error)
    expect_equal(eval.rule("population", comparator = d)$interval.unavailable, "degenerate scores")
    expect_equal(eval.rule("conditional", m = NULL)$interval.unavailable, "outcome predictions required")
    expect_true(is.na(eval.rule("auto")$std.error))
    expect_error(policy.value(y, a, d, .5, inference = "conditional"), "balancing")
    design <- function(x, trt) list(weights = w, target.weights = b)
    v2 <- policy.value(y, a, d, weights = design, outcome.mean = u, newx = x,
                       inference = "population")
    expect_match(v2$interval.unavailable, "target weights returned")
    expect_true(is.finite(policy.value(y, a, d, weights = design, outcome.mean = u, newx = x,
                                      inference = "conditional")$std.error))
    w[a == 1] <- 0
    w[22] <- 1
    expect_match(eval.rule("conditional", weights = w)$interval.unavailable, "one positive")
})
